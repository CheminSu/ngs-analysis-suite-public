#!/usr/bin/env python3
"""
CNV/SV Population AF Annotation (ACMG/ClinGen 2020 aligned)

Inputs:
  --annotsv-tsv   AnnotSV output TSV
  --ensemble-bed  CNV ensemble BED
  --gnomad-sv     gnomAD-SV slim BED (bgzipped+tabixed)
  --tommo-jcnv    ToMMo JCNV BED (optional)
  --prefix        Output prefix

Outputs:
  cnv_ensemble_final.tsv          CNV Ensemble tab (BED + gnomAD/ToMMo AF + Priority)
  {prefix}_annotsv_pop_af.tsv     AnnotSV + gnomAD/ToMMo columns

ACMG-aligned columns added in this revision:
  ExactMatch_DGV / ExactMatch_gnomAD / ExactMatch_ToMMo  (>=95% reciprocal overlap)
  N_HI3_genes / N_TS3_genes / N_pLI_high_genes / N_OMIM_morbid
  Priority  (P1_Pathogenic / P2_LikelyP / P3_VUS / P4_LikelyBenign)

ACMG-aligned blacklist thresholds:
  AF_COMMON_THRESHOLD (default 0.01) — 1% is the ACMG/ClinGen "common" cutoff.
  AF_VERY_COMMON_THRESHOLD (default 0.05) — 5% is the "polymorphism" cutoff.
"""
import argparse
import csv
import gzip
import os
import statistics
import subprocess
import sys
import tempfile


def tommo_vcf_query(vcf_path, chrom, start, end):
    """Query ToMMo CNV VCF directly via tabix and compute correct CN frequencies.

    ToMMo BED columns (col 5/6) misrepresent CN2 (REF) and CN4 frequencies as
    "AF_DEL/AF_DUP". The truth is in the VCF INFO/SF field, indexed by ALT order:
        ALT=<CN1>,<CN2>,...,<CN5>;  SF=f1,f2,f3,f4,f5
    where CN1 = DEL, CN2 = REF (diploid), CN3..CN5 = DUP (one/two/three extra copies).

    Returns list of dicts (one per bin):
        {start, end, af_del, af_dup, sn (sample count)}.
    """
    if not vcf_path or not os.path.exists(vcf_path):
        return []
    region = f'{chrom}:{start}-{end}'
    try:
        res = subprocess.run(['tabix', vcf_path, region],
                             capture_output=True, text=True, timeout=60)
    except Exception as e:
        print(f"WARNING: tabix query failed for {region}: {e}", file=sys.stderr)
        return []
    is_sex_chrom = chrom in ('chrX', 'chrY', 'X', 'Y')
    out = []
    for line in res.stdout.splitlines():
        if not line or line.startswith('#'):
            continue
        cols = line.split('\t')
        if len(cols) < 8:
            continue
        try:
            bin_start = int(cols[1]) - 1   # ToMMo VCF is 1-based; BED is 0-based
            alt = cols[4]
            info = cols[7]
        except (ValueError, IndexError):
            continue
        # Parse ALT order to find CN1/CN3+ indices
        alt_alleles = alt.split(',')
        cn_to_idx = {}
        for i, a in enumerate(alt_alleles):
            a = a.strip()
            if a.startswith('<CN') and a.endswith('>'):
                try:
                    cn = int(a[3:-1])
                    cn_to_idx[cn] = i
                except ValueError:
                    pass
        # Parse INFO fields — keep total SF/SC and sex-stratified SF_XX/SF_XY/SC_XX/SC_XY
        bin_end = bin_start
        sf_list = []
        sc_list = []
        sf_xx = []
        sf_xy = []
        sc_xx = []
        sc_xy = []
        sn = 0
        sn_xx = 0
        sn_xy = 0
        for field in info.split(';'):
            if field.startswith('END='):
                try:
                    bin_end = int(field[4:])
                except ValueError:
                    pass
            elif field.startswith('SF=') and not field.startswith('SF_'):
                try:
                    sf_list = [float(v) for v in field[3:].split(',')]
                except ValueError:
                    pass
            elif field.startswith('SC=') and not field.startswith('SC_'):
                try:
                    sc_list = [int(v) for v in field[3:].split(',')]
                except ValueError:
                    pass
            elif field.startswith('SF_XX='):
                try:
                    sf_xx = [float(v) for v in field[6:].split(',')]
                except ValueError:
                    pass
            elif field.startswith('SF_XY='):
                try:
                    sf_xy = [float(v) for v in field[6:].split(',')]
                except ValueError:
                    pass
            elif field.startswith('SC_XX='):
                try:
                    sc_xx = [int(v) for v in field[6:].split(',')]
                except ValueError:
                    pass
            elif field.startswith('SC_XY='):
                try:
                    sc_xy = [int(v) for v in field[6:].split(',')]
                except ValueError:
                    pass
            elif field.startswith('SN=') and not field.startswith('SN_'):
                try:
                    sn = int(field[3:])
                except ValueError:
                    pass
            elif field.startswith('SN_XX='):
                try:
                    sn_xx = int(field[6:])
                except ValueError:
                    pass
            elif field.startswith('SN_XY='):
                try:
                    sn_xy = int(field[6:])
                except ValueError:
                    pass
        if not sf_list or not cn_to_idx:
            continue

        def _sf_at(sf, cn):
            idx = cn_to_idx.get(cn)
            if idx is None or idx >= len(sf):
                return 0.0
            return sf[idx]

        def _sc_at(sc, cn):
            idx = cn_to_idx.get(cn)
            if idx is None or idx >= len(sc):
                return 0
            return sc[idx]

        if chrom in ('chrX', 'X'):
            # chrX: females (XX) are the meaningful reference (males XY = CN1 by default).
            #   AF_DEL ← SF_XX[CN1]; SC_DEL ← SC_XX[CN1] (heterozygous DEL in females)
            #   AF_DUP ← SF_XX[CN3+]; SC_DUP ← SC_XX[CN3+]
            if sf_xx:
                af_del = _sf_at(sf_xx, 1)
                af_dup = sum(_sf_at(sf_xx, cn) for cn in (3, 4, 5))
                sc_del = _sc_at(sc_xx, 1)
                sc_dup = sum(_sc_at(sc_xx, cn) for cn in (3, 4, 5))
                pop_size = sn_xx
            else:
                af_del = _sf_at(sf_list, 1)
                af_dup = sum(_sf_at(sf_list, cn) for cn in (3, 4, 5))
                sc_del = _sc_at(sc_list, 1)
                sc_dup = sum(_sc_at(sc_list, cn) for cn in (3, 4, 5))
                pop_size = sn
        elif chrom in ('chrY', 'Y'):
            # chrY: Only XY males have it. CN0 = DEL (rarely reported), CN2+ = DUP.
            if sf_xy:
                af_del = _sf_at(sf_xy, 0)
                af_dup = sum(_sf_at(sf_xy, cn) for cn in (2, 3, 4, 5))
                sc_del = _sc_at(sc_xy, 0)
                sc_dup = sum(_sc_at(sc_xy, cn) for cn in (2, 3, 4, 5))
                pop_size = sn_xy
            else:
                af_del = 0.0
                af_dup = sum(_sf_at(sf_list, cn) for cn in (2, 3, 4, 5))
                sc_del = 0
                sc_dup = sum(_sc_at(sc_list, cn) for cn in (2, 3, 4, 5))
                pop_size = sn
        else:
            # Autosomes: AF_DEL = SF[CN1]; AF_DUP = SF[CN3..CN5]; same for SC
            af_del = _sf_at(sf_list, 1)
            af_dup = sum(_sf_at(sf_list, cn) for cn in (3, 4, 5))
            sc_del = _sc_at(sc_list, 1)
            sc_dup = sum(_sc_at(sc_list, cn) for cn in (3, 4, 5))
            pop_size = sn
        out.append({
            'start': bin_start, 'end': bin_end,
            'af_del': af_del, 'af_dup': af_dup,
            'sc_del': sc_del, 'sc_dup': sc_dup,
            'sn': sn, 'pop_size': pop_size,
            'is_sex_chrom': is_sex_chrom,
        })
    return out


def coverage_pct_by_type(query_bed_path, ref_bed_path, ref_type_col_idx,
                          patient_type_lookup):
    """Compute % of each patient CNV covered by SAME-TYPE entries in ref BED.

    Unifies the "match level" metric across heterogeneous population CNV DBs
    (event-based gnomAD/DGV vs bin-tiled ToMMo) by collapsing each match to
    "fraction of patient CNV explained by the population DB".

    Inputs:
        query_bed_path    : 4-col patient CNV BED (chrom, start, end, type)
        ref_bed_path      : population CNV BED with type column at index `ref_type_col_idx`
        ref_type_col_idx  : 0-based column index of SVTYPE in the reference (e.g. 3 for gnomAD)
        patient_type_lookup : dict (chrom, start, end) -> normalized "DEL"/"DUP"

    Returns:
        dict {(chrom, start, end): coverage_pct (0-100)}
    """
    if not (ref_bed_path and os.path.exists(ref_bed_path) and os.path.getsize(ref_bed_path) > 0):
        return {}
    out = {}
    try:
        cmd = ['bedtools', 'intersect', '-a', query_bed_path, '-b', ref_bed_path, '-wao']
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        for line in result.stdout.split('\n'):
            if not line:
                continue
            parts = line.split('\t')
            # query is 4 cols: chrom, start, end, type
            if len(parts) < 6:
                continue
            qc, qs, qe = parts[0], parts[1], parts[2]
            try:
                q_start = int(qs)
                q_end = int(qe)
                if q_end <= q_start:
                    continue
            except ValueError:
                continue
            key = (qc, qs, qe)
            ptype = patient_type_lookup.get(key, '')
            try:
                ov = int(parts[-1])  # last column = bp overlap (-wao adds 0 for no-overlap)
            except (ValueError, TypeError):
                continue
            if ov <= 0:
                # ensure key exists with 0 coverage (so all queries are accounted for)
                out.setdefault(key, 0)
                continue
            # Filter by ref SVTYPE (type-aware match)
            ref_type_raw = ''
            ref_offset = 4   # patient is 4 cols; ref starts at idx 4
            ref_idx = ref_offset + ref_type_col_idx
            if ref_idx < len(parts) - 1:   # exclude the trailing overlap column
                ref_type_raw = parts[ref_idx]
            ref_type_norm = ''
            r_up = ref_type_raw.upper() if ref_type_raw else ''
            if 'DEL' in r_up or 'LOSS' in r_up:
                ref_type_norm = 'DEL'
            elif 'DUP' in r_up or 'GAIN' in r_up:
                ref_type_norm = 'DUP'
            if ptype and ref_type_norm and ptype != ref_type_norm:
                continue
            out[key] = out.get(key, 0) + ov
        # Convert to coverage %
        for key in list(out.keys()):
            try:
                size = int(key[2]) - int(key[1])
                out[key] = min(100.0, out[key] / size * 100.0) if size > 0 else 0.0
            except ValueError:
                out[key] = 0.0
    except Exception as e:
        print(f"WARNING: coverage_pct_by_type failed: {e}", file=sys.stderr)
    return out


def bedtools_intersect(query_bed, ref_bed, min_ro=0.5, reciprocal=True):
    """Run bedtools intersect.
    reciprocal=True: -f min_ro -r (both sides need min_ro overlap fraction).
    reciprocal=False: -F min_ro on reference only (each ref interval must be 50% inside query).
                      Used for tiled bin references like JCNV (1kb bins).
    """
    hits = {}
    try:
        cmd = ['bedtools', 'intersect', '-a', query_bed, '-b', ref_bed, '-wa', '-wb']
        if reciprocal:
            cmd.extend(['-f', str(min_ro), '-r'])
        else:
            cmd.extend(['-F', str(min_ro)])
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        for line in result.stdout.strip().split('\n'):
            if not line:
                continue
            parts = line.split('\t')
            key = (parts[0], parts[1], parts[2])
            hits.setdefault(key, []).append(parts[4:])
    except Exception as e:
        print(f"WARNING: bedtools intersect failed: {e}", file=sys.stderr)
    return hits


def format_size(bp):
    if bp >= 1000000:
        return f"{bp/1000000:.1f} Mb"
    elif bp >= 1000:
        return f"{bp/1000:.1f} kb"
    return f"{bp} bp"


def main():
    parser = argparse.ArgumentParser(description='CNV/SV Population AF Annotation')
    parser.add_argument('--annotsv-tsv', required=True)
    parser.add_argument('--ensemble-bed', required=True)
    parser.add_argument('--gnomad-sv', default='')
    parser.add_argument('--tommo-jcnv', default='')
    parser.add_argument('--dgv-blacklist', default='', help='DGV common CNV BED (≥1% AF)')
    parser.add_argument('--encode-blacklist', default='', help='ENCODE blacklist BED (artifact regions)')
    parser.add_argument('--prefix', default='sample')
    parser.add_argument('--af-common', type=float, default=0.01,
                        help='ACMG "common" AF threshold (default 0.01 = 1%%)')
    parser.add_argument('--af-very-common', type=float, default=0.05,
                        help='ACMG "very common / polymorphism" AF threshold (default 0.05 = 5%%)')
    parser.add_argument('--large-single-caller-bp', type=int, default=10_000_000,
                        help='Single-caller CNVs >= this size (bp) are routed to P3 review '
                             '(Tier C) instead of P1/P2 — likely WES read-depth artifact unless '
                             'orthogonally confirmed (default 10000000 = 10 Mb)')
    parser.add_argument('--gcnv-qc', default='',
                        help='gCNV QC TSV (with is_outlier column). When the sample is a gCNV '
                             'outlier vs the reference panel, single-caller calls are unreliable '
                             'so the single-caller Tier-C size gate is tightened.')
    parser.add_argument('--outlier-single-caller-bp', type=int, default=3_000_000,
                        help='Tighter single-caller Tier-C size gate (bp) used when the sample is '
                             'a gCNV outlier (default 3000000 = 3 Mb)')
    parser.add_argument('--jsv1', default='',
                        help='JSV1 Japanese long-read WGS SV BED (bgzipped+tabixed, type-aware: '
                             'chrom,start,end,SVTYPE,AF,AC,AN,...). Optional JP population frequency source.')
    parser.add_argument('--kjpn83-sv', default='',
                        help='8.3KJPN-SV Japanese short-read WGS SV BED (~8,380 indiv, jMorp), same '
                             'slim layout as JSV1: chrom,start,end,SVTYPE,AF,AC,AN. Optional.')
    parser.add_argument('--target-bed', default='',
                        help='WES capture target BED — number_of_targets/number_of_exons = '
                             'count of capture intervals overlapping each CNV.')
    parser.add_argument('--cnvkit-cns', default='',
                        help='CNVkit .cnr/.cns (chrom,start,end,gene,log2,...) — fallback log2 source.')
    parser.add_argument('--gcnv-denoised-cr', default='',
                        help='gCNV denoised copy-ratio TSV (primary log2 source; per-target '
                             'LINEAR_COPY_RATIO, GATK 1-based) → mean-ratio→log2 per CNV.')
    parser.add_argument('--hpo', default='',
                        help='Comma-separated patient HPO terms (e.g. HP:0001250,HP:0001263). '
                             'CNVs overlapping genes linked to these terms get a phenotype_score '
                             'and a Tier-A priority boost.')
    parser.add_argument('--hpo-genemap', default='',
                        help='HPO genes_to_phenotype.txt (cols incl gene_symbol + HPO id). '
                             'Used with --hpo to build the phenotype-relevant gene set.')
    parser.add_argument('--snv-vcf', default='',
                        help='Sample SNV VCF (GT:AD) for BAF concordance. Het-SNP allele balance '
                             'inside each CNV is checked against the expected pattern '
                             '(DEL→LOH/imbalance, DUP→0.33/0.67 split).')
    parser.add_argument('--baf-min-het', type=int, default=5,
                        help='Minimum het SNPs in a CNV to evaluate BAF (else NA; default 5)')
    parser.add_argument('--exact-ro', type=float, default=0.95,
                        help='Reciprocal overlap fraction for exact-match flag (default 0.95)')
    parser.add_argument('--standard-ro', type=float, default=0.70,
                        help='Reciprocal overlap fraction for "standard match" tier (default 0.70)')
    parser.add_argument('--classifycnv-scoresheet', default='',
                        help='Optional ClassifyCNV Scoresheet.txt for ACMG_class lookup in Priority')
    parser.add_argument('--tommo-vcf', default='',
                        help='Original ToMMo CNV VCF for direct CN1/CN3+ frequency lookup '
                             '(strongly recommended — supersedes the misleading "typed" BED)')
    args = parser.parse_args()

    OUT_FINAL = "cnv_ensemble_final.tsv"
    OUT_ANNOTSV = f"{args.prefix}_cnv_ensemble_annotsv_pop_af.tsv"

    # Read ensemble BED
    bed_rows = []
    with open(args.ensemble_bed) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                bed_rows.append({
                    'chrom': parts[0], 'start': parts[1], 'end': parts[2],
                    'type': parts[3], 'n_callers': parts[4], 'callers': parts[5],
                    # col 7 (parts[6]) of cnv_ensemble_v2.bed is the consensus copy number
                    'cn': parts[6] if len(parts) > 6 else '',
                })
    print(f"Ensemble BED: {len(bed_rows)} CNVs")

    # ── number_of_targets / number_of_exons: capture intervals overlapping each CNV ──
    target_counts = {}
    if args.target_bed and os.path.exists(args.target_bed):
        try:
            qb = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
            for r in bed_rows:
                qb.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\n")
            qb.close()
            # -c counts B features overlapping each A interval
            out = subprocess.run(['bedtools', 'intersect', '-a', qb.name, '-b', args.target_bed, '-c'],
                                 capture_output=True, text=True)
            for ln in out.stdout.splitlines():
                c = ln.split('\t')
                if len(c) >= 4:
                    target_counts[(c[0], c[1], c[2])] = c[3]
            os.unlink(qb.name)
            print(f"  Target overlap computed for {len(target_counts)} CNVs")
        except Exception as e:
            print(f"  WARNING: target overlap failed: {e}", file=sys.stderr)

    # ── log2_ratio: mean log2 over the CNV from the gCNV denoised copy-ratio track ──
    # gCNV (primary caller) emits a per-target LINEAR_COPY_RATIO. We map those targets
    # onto each CNV (bedtools map, mean) and take log2 of the mean ratio. Coordinate care:
    # the denoised_cr is GATK 1-based, so START-1 is written for the 0-based BED.
    # Falls back to a CNVkit .cnr (per-bin log2) when no denoised_cr is supplied.
    log2_map = {}
    if args.gcnv_denoised_cr and os.path.exists(args.gcnv_denoised_cr):
        try:
            crbed = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
            with open(args.gcnv_denoised_cr) as cf:
                for ln in cf:
                    if ln.startswith('@') or ln.startswith('CONTIG'):
                        continue
                    p = ln.rstrip('\n').split('\t')
                    if len(p) >= 4:
                        try:
                            crbed.write(f"{p[0]}\t{int(p[1])-1}\t{p[2]}\t{p[3]}\n")
                        except ValueError:
                            pass
            crbed.close()
            qb2 = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
            for r in sorted(bed_rows, key=lambda x: (x['chrom'], int(x['start']))):
                qb2.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\n")
            qb2.close()
            subprocess.run(f"sort -k1,1 -k2,2n {crbed.name} -o {crbed.name}", shell=True)
            out = subprocess.run(['bedtools', 'map', '-a', qb2.name, '-b', crbed.name,
                                  '-c', '4', '-o', 'mean'], capture_output=True, text=True)
            import math
            for ln in out.stdout.splitlines():
                c = ln.split('\t')
                if len(c) >= 4 and c[3] not in ('.', ''):
                    try:
                        ratio = float(c[3])
                        log2_map[(c[0], c[1], c[2])] = f'{math.log2(max(ratio, 0.01)):.4f}'
                    except ValueError:
                        pass
            os.unlink(crbed.name); os.unlink(qb2.name)
            print(f"  log2 (gCNV denoised_cr) computed for {len(log2_map)} CNVs")
        except Exception as e:
            print(f"  WARNING: denoised_cr log2 failed: {e}", file=sys.stderr)
    elif args.cnvkit_cns and os.path.exists(args.cnvkit_cns):
        cnvkit_segs = []
        try:
            with open(args.cnvkit_cns) as cf:
                ch = cf.readline().rstrip('\n').split('\t')
                _li = ch.index('log2') if 'log2' in ch else 4
                for ln in cf:
                    p = ln.rstrip('\n').split('\t')
                    if len(p) > _li:
                        try:
                            cnvkit_segs.append((p[0], int(p[1]), int(p[2]), float(p[_li])))
                        except ValueError:
                            pass
        except Exception as e:
            print(f"  WARNING: CNVkit log2 parse failed: {e}", file=sys.stderr)
        for r in bed_rows:
            s, e = int(r['start']), int(r['end'])
            num = den = 0.0
            for (c, ss, ee, l2) in cnvkit_segs:
                if c != r['chrom']:
                    continue
                ov = min(e, ee) - max(s, ss)
                if ov > 0:
                    num += l2 * ov; den += ov
            if den > 0:
                log2_map[(r['chrom'], r['start'], r['end'])] = f'{num/den:.4f}'

    def _cnv_log2(chrom, start, end):
        return log2_map.get((chrom, start, end), '')

    # ── HPO phenotype gene set (Tier-A "phenotype match") ──
    # genes_to_phenotype.txt is already propagated up the HPO hierarchy, so a direct
    # match of the patient's terms captures genes whose phenotypes roll up to them.
    pheno_genes = set()
    patient_hpo = [h.strip() for h in args.hpo.split(',') if h.strip().startswith('HP:')]
    if patient_hpo and args.hpo_genemap and os.path.exists(args.hpo_genemap):
        hpset = set(patient_hpo)
        try:
            with open(args.hpo_genemap) as hf:
                hh = hf.readline().rstrip('\n').split('\t')
                gi = hh.index('gene_symbol') if 'gene_symbol' in hh else 1
                hi = hh.index('hpo_id') if 'hpo_id' in hh else 2
                for ln in hf:
                    p = ln.rstrip('\n').split('\t')
                    if len(p) > max(gi, hi) and p[hi] in hpset and p[gi]:
                        pheno_genes.add(p[gi].upper())
            print(f"  HPO phenotype gene set: {len(pheno_genes)} genes from {len(hpset)} term(s)")
        except Exception as e:
            print(f"  WARNING: HPO genemap load failed: {e}", file=sys.stderr)

    # ── BAF: het-SNP allele balance per CNV (concordance check) ──
    # Load het SNP B-allele frequencies once (chrom -> sorted [(pos, baf)]); then per CNV
    # bisect the region. WES is exome-only so het density is low — small CNVs report NA.
    import bisect as _bisect
    baf_by_chrom = {}
    if args.snv_vcf and os.path.exists(args.snv_vcf):
        try:
            opener = gzip.open if args.snv_vcf.endswith('.gz') else open
            with opener(args.snv_vcf, 'rt') as vf:
                for ln in vf:
                    if ln.startswith('#'):
                        continue
                    c = ln.rstrip('\n').split('\t')
                    if len(c) < 10 or len(c[3]) != 1 or len(c[4]) != 1:
                        continue  # SNVs only
                    fmt = c[8].split(':')
                    if 'AD' not in fmt or 'GT' not in fmt:
                        continue
                    smp = c[9].split(':')
                    gt = smp[fmt.index('GT')].replace('|', '/')
                    if gt not in ('0/1', '1/0'):
                        continue  # het only
                    try:
                        ad = smp[fmt.index('AD')].split(',')
                        ref_c, alt_c = int(ad[0]), int(ad[1])
                    except (ValueError, IndexError):
                        continue
                    tot = ref_c + alt_c
                    if tot < 10:
                        continue  # need depth for a reliable BAF
                    baf_by_chrom.setdefault(c[0], []).append((int(c[1]), alt_c / tot))
            for ch in baf_by_chrom:
                baf_by_chrom[ch].sort()
            print(f"  BAF het SNPs loaded: {sum(len(v) for v in baf_by_chrom.values())}")
        except Exception as e:
            print(f"  WARNING: BAF VCF load failed: {e}", file=sys.stderr)

    def _baf_stats(chrom, start, end, svtype):
        """Return (n_het, median|BAF-0.5|, concordance) for het SNPs inside the CNV."""
        arr = baf_by_chrom.get(chrom, [])
        if not arr:
            return ('', '', 'NA')
        lo = _bisect.bisect_left(arr, (int(start), -1))
        hi = _bisect.bisect_right(arr, (int(end), 2))
        devs = sorted(abs(b - 0.5) for _, b in arr[lo:hi])
        n = len(devs)
        if n < args.baf_min_het:
            return (str(n), '', 'NA')
        med = devs[n // 2] if n % 2 else (devs[n // 2 - 1] + devs[n // 2]) / 2
        t = _patient_type_norm(svtype)
        if t == 'DEL':       # copy loss → loss of heterozygosity / allelic imbalance
            conc = 'concordant' if med >= 0.15 else ('discordant' if med < 0.08 else 'weak')
        elif t == 'DUP':     # copy gain → BAF split toward 0.33/0.67
            conc = 'concordant' if med >= 0.10 else ('discordant' if med < 0.05 else 'weak')
        else:
            conc = 'NA'
        return (str(n), f'{med:.3f}', conc)

    # Query BED (include type so we can filter by-type later)
    query_bed = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
    for r in bed_rows:
        query_bed.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{r['type']}\n")
    query_bed.close()

    def _patient_type_norm(t):
        """Normalize patient CNV type to DEL/DUP (loss/gain agnostic)."""
        if not t:
            return ''
        u = t.upper()
        if 'DEL' in u or 'LOSS' in u:
            return 'DEL'
        if 'DUP' in u or 'GAIN' in u:
            return 'DUP'
        return ''

    # gnomAD-SV (type-aware: only count records matching patient SVTYPE)
    # gnomAD-SV BED columns (slim format): chrom, start, end, SVTYPE, AF, AC, AN, ...
    gnomad_hits = {}
    if args.gnomad_sv and os.path.exists(args.gnomad_sv) and os.path.getsize(args.gnomad_sv) > 0:
        print("Annotating with gnomAD-SV v4.1 (type-matched)...")
        raw = bedtools_intersect(query_bed.name, args.gnomad_sv, 0.5)
        for key, hit_list in raw.items():
            patient_type = _patient_type_norm(key[0])  # placeholder; replaced below
        # Re-iterate with type info from bed_rows
        type_map = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}
        for key, hit_list in raw.items():
            ptype = type_map.get(key, '')
            best_count = -1
            best = None
            for ref_cols in hit_list:
                if len(ref_cols) < 9:
                    continue
                ref_type = _patient_type_norm(ref_cols[3])
                if ptype and ref_type and ptype != ref_type:
                    continue  # type mismatch — skip
                try:
                    count = int(ref_cols[6] or 0) + int(ref_cols[7] or 0)
                    if count > best_count:
                        best_count = count
                        best = {'af': ref_cols[4], 'count': str(count)}
                except (ValueError, TypeError):
                    pass
            if best:
                gnomad_hits[key] = best
        print(f"  gnomAD-SV matches (type-matched): {len(gnomad_hits)}")

    # JSV1 — Japanese long-read WGS SV (222 individuals), type-matched reciprocal overlap.
    # Same slim BED layout as gnomAD-SV: chrom,start,end,SVTYPE,AF,AC,AN,...
    jsv1_hits = {}
    if args.jsv1 and os.path.exists(args.jsv1) and os.path.getsize(args.jsv1) > 0:
        print("Annotating with JSV1 (Japanese long-read WGS SV, type-matched)...")
        raw_j = bedtools_intersect(query_bed.name, args.jsv1, 0.5)
        _jtype_map = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}
        for key, hit_list in raw_j.items():
            ptype = _jtype_map.get(key, '')
            best_count = -1
            best = None
            for ref_cols in hit_list:
                if len(ref_cols) < 5:
                    continue
                ref_type = _patient_type_norm(ref_cols[3])
                if ptype and ref_type and ptype != ref_type:
                    continue  # type mismatch — skip
                try:
                    count = int(ref_cols[5] or 0) if len(ref_cols) > 5 else 0
                    if count > best_count:
                        best_count = count
                        best = {'af': ref_cols[4], 'count': str(count)}
                except (ValueError, TypeError):
                    pass
            if best:
                jsv1_hits[key] = best
        print(f"  JSV1 matches (type-matched): {len(jsv1_hits)}")

    # 8.3KJPN-SV — Japanese short-read WGS SV (~8,380 indiv, jMorp), type-matched RO.
    kjpn83_hits = {}
    if args.kjpn83_sv and os.path.exists(args.kjpn83_sv) and os.path.getsize(args.kjpn83_sv) > 0:
        print("Annotating with 8.3KJPN-SV (Japanese short-read WGS SV, type-matched)...")
        raw_k = bedtools_intersect(query_bed.name, args.kjpn83_sv, 0.5)
        _ktype_map = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}
        for key, hit_list in raw_k.items():
            ptype = _ktype_map.get(key, '')
            best_count = -1
            best = None
            for ref_cols in hit_list:
                if len(ref_cols) < 5:
                    continue
                ref_type = _patient_type_norm(ref_cols[3])
                if ptype and ref_type and ptype != ref_type:
                    continue
                try:
                    count = int(ref_cols[5] or 0) if len(ref_cols) > 5 else 0
                    if count > best_count:
                        best_count = count
                        best = {'af': ref_cols[4], 'count': str(count)}
                except (ValueError, TypeError):
                    pass
            if best:
                kjpn83_hits[key] = best
        print(f"  8.3KJPN-SV matches (type-matched): {len(kjpn83_hits)}")

    # ToMMo JCNV — prefer direct VCF lookup (correct CN1/CN3+ AF) when --tommo-vcf is supplied.
    # Falls back to the misleading "typed" BED only when VCF is unavailable.
    tommo_hits = {}
    type_map = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}
    use_vcf = bool(args.tommo_vcf and os.path.exists(args.tommo_vcf))
    if use_vcf:
        print("Annotating with ToMMo JCNV via direct VCF lookup (CN1=DEL, CN3..CN5=DUP)...")
        for r in bed_rows:
            key = (r['chrom'], r['start'], r['end'])
            ptype = type_map.get(key, '')
            try:
                bins = tommo_vcf_query(args.tommo_vcf, r['chrom'], int(r['start']), int(r['end']))
            except Exception as e:
                print(f"  WARNING: VCF query error for {r['chrom']}:{r['start']}-{r['end']}: {e}",
                      file=sys.stderr)
                continue
            if not bins:
                continue
            af_list = []
            af_max = 0.0
            sc_list = []   # carrier counts (per matched bin)
            pop_total = 0
            for b in bins:
                af_v = b['af_del'] if ptype == 'DEL' else b['af_dup'] if ptype == 'DUP' else max(b['af_del'], b['af_dup'])
                sc_v = b['sc_del'] if ptype == 'DEL' else b['sc_dup'] if ptype == 'DUP' else max(b['sc_del'], b['sc_dup'])
                af_list.append(af_v)
                sc_list.append(sc_v)
                af_max = max(af_max, af_v)
                pop_total = max(pop_total, b['pop_size'])
            if af_list:
                # Same-size carrier estimate: MIN of bin SC[CN1] across the entire CNV.
                # Why MIN: a person carrying a CNV of the same size must have CN!=2 across
                # ALL the bins (otherwise it is a smaller event). Minimum across bins is the
                # tightest lower bound on "people with same-size CNV".
                # We also expose the MEDIAN (typical bin) and MAX (any-bin) for context.
                sc_min = min(sc_list) if sc_list else 0
                sc_med = int(statistics.median(sc_list)) if sc_list else 0
                sc_max = max(sc_list) if sc_list else 0
                tommo_hits[key] = {
                    'af': round(statistics.median(af_list), 6),
                    'af_max': round(af_max, 6),
                    'bin_count': len(af_list),
                    'sc_min': sc_min,    # lower bound: same-size carriers
                    'sc_med': sc_med,    # typical bin
                    'sc_max': sc_max,    # any-bin overlap
                    'pop_total': pop_total,
                }
        print(f"  ToMMo VCF matches (type-matched): {len(tommo_hits)}")
    elif args.tommo_jcnv and os.path.exists(args.tommo_jcnv) and os.path.getsize(args.tommo_jcnv) > 0:
        # Legacy / fallback path. The old "typed" BED stores CN2 (REF) frequency in col5
        # which is NOT the deletion AF. We compensate by using (1 - col5) as a rough
        # "any CN!=2 allele frequency", but this is approximate.
        print("WARNING: --tommo-vcf not supplied; falling back to legacy BED with "
              "approximate AF_NonRef = 1 - col5", file=sys.stderr)
        raw = bedtools_intersect(query_bed.name, args.tommo_jcnv, 0.5, reciprocal=False)
        for key, hit_list in raw.items():
            af_list = []
            af_max = 0.0
            for ref_cols in hit_list:
                if len(ref_cols) < 5:
                    continue
                try:
                    cn2_freq = float(ref_cols[4])
                    af_val = max(0.0, 1.0 - cn2_freq)  # corrected interpretation
                    af_list.append(af_val)
                    af_max = max(af_max, af_val)
                except (ValueError, TypeError):
                    pass
            if af_list:
                tommo_hits[key] = {
                    'af': round(statistics.median(af_list), 6),
                    'af_max': round(af_max, 6),
                    'bin_count': len(af_list),
                }
        print(f"  ToMMo BED (fallback) matches: {len(tommo_hits)}")

    # DGV common CNV blacklist (type-aware: 50% reciprocal overlap + DGV subtype matches patient)
    dgv_hits = {}
    if args.dgv_blacklist and os.path.exists(args.dgv_blacklist) and os.path.getsize(args.dgv_blacklist) > 0:
        print("Annotating with DGV common CNV blacklist (type-matched)...")
        raw = bedtools_intersect(query_bed.name, args.dgv_blacklist, 0.5, reciprocal=True)
        type_map = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}
        for key, hit_list in raw.items():
            ptype = type_map.get(key, '')
            max_freq = 0.0
            sub_types = set()
            for ref_cols in hit_list:
                if len(ref_cols) < 5:
                    continue
                ref_type_raw = ref_cols[3] if len(ref_cols) >= 4 else ''  # e.g. DGV_Loss / DGV_Gain
                ref_type = _patient_type_norm(ref_type_raw)
                if ptype and ref_type and ptype != ref_type:
                    continue  # type mismatch
                try:
                    f_val = float(ref_cols[4])
                    if f_val > max_freq:
                        max_freq = f_val
                except (ValueError, TypeError):
                    pass
                sub_types.add(ref_type_raw)
            if max_freq > 0:
                dgv_hits[key] = {'freq': round(max_freq, 4), 'subtypes': '|'.join(sorted(sub_types))}
        print(f"  DGV common matches (type-matched): {len(dgv_hits)}")

    # ENCODE blacklist (any overlap)
    encode_hits = {}
    if args.encode_blacklist and os.path.exists(args.encode_blacklist) and os.path.getsize(args.encode_blacklist) > 0:
        print("Annotating with ENCODE blacklist...")
        raw = bedtools_intersect(query_bed.name, args.encode_blacklist, 0.0001, reciprocal=False)
        for key in raw:
            encode_hits[key] = True
        print(f"  ENCODE blacklist matches: {len(encode_hits)}")

    # ── B. Exact-match flags (>=95% reciprocal overlap) ──
    # A CNV with exact (or near-exact) overlap to a population CNV is almost
    # certainly the same event seen in the reference cohort and is unlikely to
    # be de novo.
    type_map_all = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}

    def _exact_match_set(ref_path, reciprocal=True):
        if not (ref_path and os.path.exists(ref_path) and os.path.getsize(ref_path) > 0):
            return set()
        raw = bedtools_intersect(query_bed.name, ref_path, args.exact_ro, reciprocal=reciprocal)
        out = set()
        for key, hit_list in raw.items():
            ptype = type_map_all.get(key, '')
            for ref_cols in hit_list:
                if len(ref_cols) < 4:
                    continue
                ref_type = _patient_type_norm(ref_cols[3])
                if ptype and ref_type and ptype != ref_type:
                    continue
                out.add(key)
                break
        return out

    # ── Match-tier: reciprocal overlap (event-to-event) for gnomAD/DGV ──
    # Coverage% (Σ bp overlap / CNV size) is also computed but reported as a
    # separate INFO column — it answers a different question ("how much of the
    # patient region is in DB?") vs MatchTier ("is there ONE matching DB event?").
    print(f"Computing MatchTier via reciprocal overlap (event-to-event): "
          f"Exact>={args.exact_ro:.0%}, Standard>={args.standard_ro:.0%}, Partial>=50%...")

    type_lookup = {(r['chrom'], r['start'], r['end']): _patient_type_norm(r['type']) for r in bed_rows}
    # Coverage% (informational, granularity-uniform across all 3 DBs)
    cov_gnomad = coverage_pct_by_type(query_bed.name, args.gnomad_sv, 3, type_lookup) if args.gnomad_sv else {}
    cov_dgv    = coverage_pct_by_type(query_bed.name, args.dgv_blacklist, 3, type_lookup) if args.dgv_blacklist else {}
    cov_tommo  = {}
    for r in bed_rows:
        key = (r['chrom'], r['start'], r['end'])
        t = tommo_hits.get(key)
        if not t:
            cov_tommo[key] = 0.0
            continue
        try:
            size = int(r['end']) - int(r['start'])
            if size <= 0:
                cov_tommo[key] = 0.0
                continue
            cov_tommo[key] = min(100.0, (int(t['bin_count']) * 1000.0 / size) * 100.0)
        except (ValueError, TypeError):
            cov_tommo[key] = 0.0

    # Reciprocal-overlap tier sets. Reuse the type-aware _exact_match_set helper
    # by calling it at three thresholds.
    def _ro_tier_set(ref_path, threshold):
        # Save & restore exact_ro to reuse the helper for each threshold.
        old = args.exact_ro
        args.exact_ro = threshold
        out = _exact_match_set(ref_path, reciprocal=True)
        args.exact_ro = old
        return out

    exact_gnomad   = _ro_tier_set(args.gnomad_sv,   args.exact_ro)    if args.gnomad_sv   else set()
    standard_gnomad = _ro_tier_set(args.gnomad_sv,   args.standard_ro) if args.gnomad_sv   else set()
    partial_gnomad  = set(gnomad_hits.keys())  # 50% RO already pre-computed
    exact_dgv      = _ro_tier_set(args.dgv_blacklist, args.exact_ro)    if args.dgv_blacklist else set()
    standard_dgv   = _ro_tier_set(args.dgv_blacklist, args.standard_ro) if args.dgv_blacklist else set()
    partial_dgv    = set(dgv_hits.keys())

    # ToMMo tier: use bin-coverage % since ToMMo has no event boundaries.
    def _classify_cov(cov_dict):
        ex, st, pa = set(), set(), set()
        for k, v in cov_dict.items():
            if v >= args.exact_ro * 100:
                ex.add(k); st.add(k); pa.add(k)
            elif v >= args.standard_ro * 100:
                st.add(k); pa.add(k)
            elif v >= 50.0:
                pa.add(k)
        return ex, st, pa
    exact_tommo, standard_tommo, partial_tommo = _classify_cov(cov_tommo)

    def _match_tier(key, exact_set, standard_set, partial_set):
        if key in exact_set:
            return 'Exact'
        if key in standard_set:
            return 'Standard'
        if key in partial_set:
            return 'Partial'
        return 'None'

    print(f"  gnomAD (event RO):  Exact={len(exact_gnomad)} Standard={len(standard_gnomad)} Partial={len(partial_gnomad)}")
    print(f"  ToMMo  (bin cov%):  Exact={len(exact_tommo)} Standard={len(standard_tommo)} Partial={len(partial_tommo)}")
    print(f"  DGV    (event RO):  Exact={len(exact_dgv)} Standard={len(standard_dgv)} Partial={len(partial_dgv)}")

    # ── Same-size carrier counts from gnomAD-SV (events with >= exact_ro reciprocal overlap) ──
    # gnomAD slim BED columns: chrom start end SVTYPE AF AC AN ...
    # Each matching event gives a population carrier count (AC). For a patient CNV,
    # we sum AC across SAME-TYPE events with >= 95% reciprocal overlap (i.e. "same size").
    print("Computing same-size carrier counts from gnomAD-SV (>= 95% RO, same SVTYPE)...")
    gnomad_same_size = {}
    if args.gnomad_sv and os.path.exists(args.gnomad_sv) and os.path.getsize(args.gnomad_sv) > 0:
        try:
            cmd = ['bedtools', 'intersect', '-a', query_bed.name, '-b', args.gnomad_sv,
                   '-f', str(args.exact_ro), '-r', '-wa', '-wb']
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            for line in res.stdout.split('\n'):
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) < 11:   # 4 query + 7 ref minimum
                    continue
                qkey = (parts[0], parts[1], parts[2])
                ptype = type_map.get(qkey, '')
                ref_type_raw = parts[7] if len(parts) > 7 else ''
                ref_type_norm = _patient_type_norm(ref_type_raw)
                if ptype and ref_type_norm and ptype != ref_type_norm:
                    continue
                try:
                    ac = int(parts[9])  # AC = allele count = (approx) carrier count for het
                    af = float(parts[8])
                except (ValueError, IndexError):
                    continue
                cur = gnomad_same_size.get(qkey, {'ac_sum': 0, 'af_max': 0.0, 'n_events': 0, 'an': 0})
                cur['ac_sum'] += ac
                cur['af_max'] = max(cur['af_max'], af)
                cur['n_events'] += 1
                try:
                    cur['an'] = max(cur['an'], int(parts[10]))
                except (ValueError, IndexError):
                    pass
                gnomad_same_size[qkey] = cur
        except Exception as e:
            print(f"  WARNING: gnomAD same-size carrier extraction failed: {e}", file=sys.stderr)
    print(f"  gnomAD same-size events found for {len(gnomad_same_size)} patient CNVs")

    os.unlink(query_bed.name)

    # ── C. Per-CNV dosage-sensitive gene counts from AnnotSV split rows ──
    # AnnotSV emits one "full" row per CNV and N "split" rows (one per overlapping
    # gene). HI/TS/GnomAD_pLI/OMIM_morbid columns are populated only on split rows.
    # We aggregate counts by (chrom, start, end) so every CNV gets a summary.
    annotsv_summary = {}     # key=(chrom, start, end) -> dict of counts + acmg
    annotsv_full_acmg = {}   # key -> ACMG_class from the "full" row
    if os.path.exists(args.annotsv_tsv) and os.path.getsize(args.annotsv_tsv) > 0:
        try:
            with open(args.annotsv_tsv, newline='') as fi:
                reader = csv.reader(fi, delimiter='\t')
                ann_header = next(reader, [])
                ah = {h: i for i, h in enumerate(ann_header)}
                ch_i = ah.get('SV_chrom')
                st_i = ah.get('SV_start')
                en_i = ah.get('SV_end')
                am_i = ah.get('Annotation_mode')
                hi_i = ah.get('HI')
                ts_i = ah.get('TS')
                pli_i = ah.get('GnomAD_pLI')
                morbid_i = ah.get('OMIM_morbid')
                gname_i = ah.get('Gene_name')
                acmg_i = ah.get('ACMG_class')
                gene_count_i = ah.get('Gene_count')

                def _to_int(v):
                    try:
                        return int(str(v).strip())
                    except (ValueError, TypeError):
                        return None

                def _to_float(v):
                    try:
                        return float(str(v).strip())
                    except (ValueError, TypeError):
                        return None

                # Build a lookup of bed_rows keys for matching, allowing chr-prefix
                # mismatch (AnnotSV strips "chr") and 1-based vs 0-based start.
                bed_keys = {(r['chrom'], r['start'], r['end']) for r in bed_rows}
                bed_alt_keys = {}
                for r in bed_rows:
                    canonical = (r['chrom'], r['start'], r['end'])
                    nochr = r['chrom'][3:] if r['chrom'].startswith('chr') else r['chrom']
                    try:
                        st_int = int(r['start'])
                        en_int = int(r['end'])
                    except ValueError:
                        continue
                    # Accept variants with no chr prefix and either 0- or 1-based start.
                    for chrom_v in (r['chrom'], nochr):
                        for start_v in (str(st_int), str(st_int + 1)):
                            bed_alt_keys[(chrom_v, start_v, str(en_int))] = canonical

                for row in reader:
                    if ch_i is None or st_i is None or en_i is None:
                        break
                    if max(ch_i, st_i, en_i) >= len(row):
                        continue
                    raw_key = (row[ch_i], row[st_i], row[en_i])
                    key = bed_alt_keys.get(raw_key, raw_key if raw_key in bed_keys else None)
                    if key is None:
                        # Try also stripping "chr" + adjusting start by ±1
                        ch = row[ch_i].replace('chr', '')
                        for ch_v in (row[ch_i], ch, f'chr{ch}'):
                            for st_off in (0, -1, 1):
                                try:
                                    cand = (ch_v, str(int(row[st_i]) + st_off), row[en_i])
                                except ValueError:
                                    continue
                                if cand in bed_alt_keys:
                                    key = bed_alt_keys[cand]
                                    break
                            if key:
                                break
                    if key is None:
                        continue
                    rec = annotsv_summary.setdefault(key, {
                        'N_HI3_genes': 0, 'N_TS3_genes': 0,
                        'N_pLI_high_genes': 0, 'N_OMIM_morbid': 0,
                        'HI3_genes': [], 'TS3_genes': [], 'all_genes': [],
                        'Gene_count_full': '',
                    })
                    mode = row[am_i] if am_i is not None and am_i < len(row) else ''
                    if mode == 'full':
                        if gene_count_i is not None and gene_count_i < len(row):
                            rec['Gene_count_full'] = row[gene_count_i]
                        if acmg_i is not None and acmg_i < len(row):
                            annotsv_full_acmg[key] = row[acmg_i]
                        continue
                    # split row — count gene-level dosage-sensitive evidence
                    gene = row[gname_i] if gname_i is not None and gname_i < len(row) else ''
                    if gene:
                        rec['all_genes'].append(gene)
                    if hi_i is not None and hi_i < len(row):
                        hi_v = _to_int(row[hi_i])
                        if hi_v == 3:
                            rec['N_HI3_genes'] += 1
                            if gene:
                                rec['HI3_genes'].append(gene)
                    if ts_i is not None and ts_i < len(row):
                        ts_v = _to_int(row[ts_i])
                        if ts_v == 3:
                            rec['N_TS3_genes'] += 1
                            if gene:
                                rec['TS3_genes'].append(gene)
                    if pli_i is not None and pli_i < len(row):
                        pli_v = _to_float(row[pli_i])
                        if pli_v is not None and pli_v >= 0.9:
                            rec['N_pLI_high_genes'] += 1
                    if morbid_i is not None and morbid_i < len(row):
                        if str(row[morbid_i]).strip() not in ('', '-'):
                            rec['N_OMIM_morbid'] += 1
            print(f"AnnotSV per-CNV summary: {len(annotsv_summary)} CNVs aggregated")
        except Exception as e:
            print(f"WARNING: AnnotSV per-CNV aggregation failed: {e}", file=sys.stderr)

    # Optional: read ClassifyCNV Scoresheet for per-CNV ACMG class
    classifycnv_class = {}
    if args.classifycnv_scoresheet and os.path.exists(args.classifycnv_scoresheet):
        try:
            with open(args.classifycnv_scoresheet) as fi:
                reader = csv.reader(fi, delimiter='\t')
                header = next(reader, [])
                ci = {h: i for i, h in enumerate(header)}
                for row in reader:
                    chrom = row[ci.get('Chromosome', 1)] if ci.get('Chromosome', 1) < len(row) else ''
                    start = row[ci.get('Start', 2)] if ci.get('Start', 2) < len(row) else ''
                    end = row[ci.get('End', 3)] if ci.get('End', 3) < len(row) else ''
                    cls = row[ci.get('Classification', 5)] if ci.get('Classification', 5) < len(row) else ''
                    score = row[ci.get('Total score', 6)] if ci.get('Total score', 6) < len(row) else ''
                    classifycnv_class[(chrom, start, end)] = (cls, score)
            print(f"ClassifyCNV Scoresheet: {len(classifycnv_class)} CNVs loaded")
        except Exception as e:
            print(f"WARNING: ClassifyCNV Scoresheet parse failed: {e}", file=sys.stderr)

    # ── ACMG-aligned helper: priority tier ──
    AF_COMMON = args.af_common
    AF_VERY_COMMON = args.af_very_common
    # Tier-C confidence gate: in WES read-depth, a single-caller event spanning this
    # many bp is almost always a GC/segmentation artifact (whole-arm coverage waves),
    # not a real CNV. Per the clinical framework large single-caller CNVs must be
    # orthogonally confirmed before pathogenic ranking — retain but route to review.
    LARGE_SINGLE_CALLER_BP = args.large_single_caller_bp

    # ── Sample-level gCNV outlier status ──
    # An outlier sample (gCNV vs the reference panel) has inflated read-depth noise, so
    # single-caller calls are even less trustworthy. When flagged, tighten the
    # single-caller Tier-C size gate (default 3 Mb instead of 10 Mb).
    SAMPLE_OUTLIER = False
    if args.gcnv_qc and os.path.exists(args.gcnv_qc):
        try:
            with open(args.gcnv_qc) as _qf:
                _qh = _qf.readline().rstrip('\n').split('\t')
                _oi = _qh.index('is_outlier') if 'is_outlier' in _qh else -1
                _line = _qf.readline().rstrip('\n').split('\t')
                if _oi >= 0 and _oi < len(_line):
                    SAMPLE_OUTLIER = _line[_oi].strip().upper() in ('YES', 'TRUE', '1')
        except (OSError, ValueError):
            pass
    SINGLE_CALLER_GATE_BP = args.outlier_single_caller_bp if SAMPLE_OUTLIER else LARGE_SINGLE_CALLER_BP
    if SAMPLE_OUTLIER:
        print(f"  gCNV outlier sample: single-caller Tier-C gate tightened to "
              f"{SINGLE_CALLER_GATE_BP/1e6:.0f} Mb")

    def _max_pop_af(*af_values):
        afs = []
        for v in af_values:
            try:
                if v == '' or v is None:
                    continue
                afs.append(float(v))
            except (ValueError, TypeError):
                continue
        return max(afs) if afs else None

    def _priority_tier(svtype, n_cal, size, max_af, exact_any, standard_or_better,
                       n_hi3, n_ts3, n_pli, n_morbid, acmg_class, encode, pheno_hit=False):
        """Return (priority_tag, rationale) following ACMG/ClinGen 2020 spirit.

        Decision order (HIGHER priority evidence wins):
          1. ClassifyCNV "Pathogenic" → P1
          2. Type-specific dosage-sensitive gene (HI=3 for DEL, TS=3 for DUP) → P1
             — overrides AF because ToMMo bin AFs are noisy and ACMG 2A/2C scoring
             treats established dosage-sensitive overlap as +1.0 regardless of AF.
          3. ClassifyCNV "Likely pathogenic" → P2
          4. pLI≥0.9 / OMIM_morbid + multi-caller + rare → P2
          5. ENCODE blacklist + no dosage evidence → P4
          6. Population AF ≥ very-common AND no dosage evidence → P4
          7. Exact population match (≥95%) + AF ≥ common AND no dosage evidence → P4
          8. Otherwise → P3
        """
        cls_lower = (acmg_class or '').lower()
        is_pathogenic_cls = 'pathogenic' in cls_lower and 'likely' not in cls_lower and 'benign' not in cls_lower
        is_likely_path = 'likely pathogenic' in cls_lower
        ds_hit = (svtype == 'DEL' and n_hi3 > 0) or (svtype == 'DUP' and n_ts3 > 0)
        has_path_evidence = ds_hit or n_pli > 0 or n_morbid > 0 or is_pathogenic_cls or is_likely_path

        # 0. Tier-C confidence gate (overrides ACMG-class promotion).
        #    A single-caller, very large WES read-depth event is almost always a
        #    GC/segmentation artifact (whole-arm waves). ClassifyCNV will still label
        #    it Pathogenic/LP because it spans many dosage-sensitive genes, but without
        #    a second caller or orthogonal support that ranking is not trustworthy.
        #    Retain the call (do not drop) but route to P3 review — matches the
        #    framework's Tier C "single caller / reference-cohort noise → 要レビュー".
        #    The size gate is tightened (SINGLE_CALLER_GATE_BP) for gCNV-outlier samples.
        if n_cal <= 1 and size >= SINGLE_CALLER_GATE_BP:
            return ('P3_VUS',
                    f'Tier_C:single_caller_large({size/1e6:.0f}Mb)_needs_orthogonal_confirm'
                    + ('+outlier_sample' if SAMPLE_OUTLIER else '')
                    + (f' [ClassifyCNV={acmg_class}]' if (is_pathogenic_cls or is_likely_path) else ''))

        # 1. ClassifyCNV Pathogenic always wins.
        if is_pathogenic_cls:
            return 'P1_Pathogenic', f'ClassifyCNV=Pathogenic{(" +HI/TS3" if ds_hit else "")}'
        # 2. Established dosage-sensitive gene + multi-caller — strongest gene-level evidence.
        if ds_hit and n_cal >= 2:
            tag = 'HI=3' if svtype == 'DEL' else 'TS=3'
            return 'P1_Pathogenic', f'{svtype}+{tag} (n_callers={n_cal})'
        # 3. ClassifyCNV Likely pathogenic.
        if is_likely_path:
            return 'P2_LikelyPathogenic', 'ClassifyCNV=LikelyPathogenic'
        # 4. pLI/OMIM_morbid + multi-caller + size + rare.
        if (n_pli > 0 or n_morbid > 0) and n_cal >= 2 and size >= 10000 and (max_af is None or max_af < AF_COMMON):
            evid = []
            if n_pli > 0:
                evid.append(f'pLI≥0.9×{n_pli}')
            if n_morbid > 0:
                evid.append(f'OMIM_morbid×{n_morbid}')
            return 'P2_LikelyPathogenic', '+'.join(evid) + '+rare'
        # 4b. Phenotype-matched FOCAL rare multi-caller CNV → P2 review (Tier B "HPOと整合").
        #     Conservative: only focal CNVs (<= PHENO_FOCAL_BP) qualify, so a broad HPO term
        #     matching one gene inside a whole-arm event does NOT inflate priority.
        PHENO_FOCAL_BP = 3_000_000
        if (pheno_hit and n_cal >= 2 and 10000 <= size <= PHENO_FOCAL_BP
                and (max_af is None or max_af < AF_COMMON)):
            return 'P2_LikelyPathogenic', 'HPO_phenotype_match(focal,rare,multi_caller)'
        # 5-7. Benign signals only count when there is NO pathogenic gene-level evidence.
        if not has_path_evidence:
            if encode:
                return 'P4_LikelyBenign', 'ENCODE_blacklist'
            if max_af is not None and max_af >= AF_VERY_COMMON:
                return 'P4_LikelyBenign', f'AF>={AF_VERY_COMMON}'
            # 3-tier hierarchy: Exact match + AF>=1% → benign; Standard match + AF>=1% → benign;
            # Partial match alone needs AF>=5% to call benign (above).
            if exact_any and max_af is not None and max_af >= AF_COMMON:
                return 'P4_LikelyBenign', f'exact_match+AF>={AF_COMMON}'
            if standard_or_better and max_af is not None and max_af >= AF_COMMON:
                return 'P4_LikelyBenign', f'standard_match+AF>={AF_COMMON}'
            if max_af is not None and max_af >= AF_COMMON:
                # Partial match + AF >= 1% — only call benign if AF is well above the cutoff
                if max_af >= 0.02:
                    return 'P4_LikelyBenign', f'partial_match+AF>={max_af:.2f}'
        # 8. Default — VUS.
        return 'P3_VUS', 'novel/rare, insufficient evidence'

    # Write cnv_ensemble_final.tsv
    # ToMMo_coverage_pct: percent of CNV length covered by ToMMo bins (corrects size-based underestimation)
    # ToMMo_AF_weighted: AF_median * coverage/100 (down-weights CNVs poorly covered by ToMMo)
    final_header = ['chrom', 'start', 'end', 'type', 'callers', 'n_callers',
                    'size_bp', 'size_display',
                    'copy_number', 'log2_ratio', 'number_of_targets', 'number_of_exons',
                    'gnomAD_SV_AF_sameType', 'gnomAD_SV_count_sameType',
                    'JSV1_AF_sameType', 'JSV1_count_sameType',
                    'KJPN83_SV_AF_sameType', 'KJPN83_SV_count_sameType',
                    'ToMMo_JCNV_AF_median_sameType', 'ToMMo_JCNV_AF_max_sameType',
                    'ToMMo_bin_count',
                    'ToMMo_coverage_pct', 'ToMMo_AF_weighted_sameType',
                    'DGV_common_freq_sameType', 'DGV_subtype', 'ENCODE_blacklist',
                    'BlacklistFilter', 'confidence',
                    # ── unified region coverage % (granularity-agnostic; informational) ──
                    'Coverage_gnomAD_pct', 'Coverage_DGV_pct',
                    # ── 3-tier matching: gnomAD/DGV = event-to-event RO; ToMMo = bin coverage % ──
                    'MatchTier_gnomAD', 'MatchTier_ToMMo', 'MatchTier_DGV',
                    # ── same-size population carriers (>=95% reciprocal overlap, same SVTYPE) ──
                    # "How many people in the general population have a DEL/DUP of approximately the same size?"
                    'gnomAD_SameSize_Carriers',     # sum of AC across >=95%RO events (gnomAD ~150k haplotypes)
                    'gnomAD_SameSize_AF_max',
                    'gnomAD_SameSize_NumEvents',
                    'ToMMo_SameSize_Carriers_min',  # min SC[CN1] across bins (LOWER bound, same-size carriers)
                    'ToMMo_SameSize_Carriers_med',  # median SC[CN1] across bins (typical)
                    'ToMMo_SameSize_PopSize',       # ToMMo cohort size (denominator) for context
                    # ── kept for backwards compat (Exact-only flags) ──
                    'ExactMatch_gnomAD', 'ExactMatch_ToMMo', 'ExactMatch_DGV',
                    'Max_Pop_AF', 'N_HI3_genes', 'N_TS3_genes',
                    'N_pLI_high_genes', 'N_OMIM_morbid',
                    'HI3_gene_names', 'TS3_gene_names',
                    'phenotype_score', 'phenotype_genes',
                    'BAF_n_het', 'BAF_median_dev', 'BAF_concordance',
                    'ACMG_class', 'ACMG_score', 'Priority', 'Priority_Reason']
    n_priority = {'P1_Pathogenic': 0, 'P2_LikelyPathogenic': 0, 'P3_VUS': 0, 'P4_LikelyBenign': 0}
    with open(OUT_FINAL, 'w') as f:
        f.write('\t'.join(final_header) + '\n')
        for r in bed_rows:
            key = (r['chrom'], r['start'], r['end'])
            size = int(r['end']) - int(r['start'])
            n_cal = int(r['n_callers'])
            conf = f'Very_High_{n_cal}of{n_cal}' if n_cal >= 3 else 'High_2of3' if n_cal == 2 else 'Single_caller'
            g = gnomad_hits.get(key, {})
            t = tommo_hits.get(key, {})
            t_af = t.get('af', '')
            t_bin = t.get('bin_count', '')
            # Coverage = bin_count * 1000bp / CNV_size * 100 (capped at 100%)
            cov_pct = ''
            af_weighted = ''
            if t_bin and size > 0:
                cov = min(100.0, (int(t_bin) * 1000.0 / size) * 100.0)
                cov_pct = f'{cov:.1f}'
                if t_af != '':
                    try:
                        af_weighted = f'{float(t_af) * (cov / 100.0):.6f}'
                    except (ValueError, TypeError):
                        pass
            dgv = dgv_hits.get(key, {})
            dgv_freq = str(dgv.get('freq', ''))
            dgv_sub = str(dgv.get('subtypes', ''))
            encode = 'YES' if encode_hits.get(key) else ''
            # ── ACMG-aligned blacklist filter ──
            #   FAIL_DGV    if DGV freq >= AF_COMMON (1%)
            #   FAIL_ENCODE if in ENCODE blacklist
            #   FAIL_TOMMO  if AF_weighted >= AF_COMMON (1%)
            #   FAIL_GNOMAD if gnomAD AF >= AF_COMMON (1%)
            bl_reasons = []
            dgv_freq_num = dgv.get('freq', 0)
            try:
                if dgv_freq_num >= AF_COMMON:
                    bl_reasons.append(f'DGV{dgv_freq_num:.3f}')
            except:
                pass
            if encode:
                bl_reasons.append('ENCODE')
            try:
                if af_weighted and float(af_weighted) >= AF_COMMON:
                    bl_reasons.append(f'ToMMo_w{float(af_weighted):.3f}')
            except:
                pass
            try:
                gnomad_af_num = float(g.get('af', '') or 0)
                if gnomad_af_num >= AF_COMMON:
                    bl_reasons.append(f'gnomAD{gnomad_af_num:.3f}')
            except:
                pass
            bl_filter = '|'.join(bl_reasons) if bl_reasons else 'PASS'

            # ── Exact-match flags ──
            em_g = 'YES' if key in exact_gnomad else ''
            em_t = 'YES' if key in exact_tommo else ''
            em_d = 'YES' if key in exact_dgv else ''
            exact_any = bool(em_g or em_t or em_d)

            # ── 3-tier match labels ──
            mt_g = _match_tier(key, exact_gnomad, standard_gnomad, partial_gnomad)
            mt_t = _match_tier(key, exact_tommo, standard_tommo, partial_tommo)
            mt_d = _match_tier(key, exact_dgv, standard_dgv, partial_dgv)
            standard_or_better = bool(
                key in standard_gnomad or key in standard_tommo or key in standard_dgv)

            # ── per-CNV gene-count summary from AnnotSV ──
            asum = annotsv_summary.get(key, {})
            n_hi3 = int(asum.get('N_HI3_genes', 0))
            n_ts3 = int(asum.get('N_TS3_genes', 0))
            n_pli = int(asum.get('N_pLI_high_genes', 0))
            n_morbid = int(asum.get('N_OMIM_morbid', 0))
            hi3_names = ';'.join(sorted(set(asum.get('HI3_genes', []))))
            ts3_names = ';'.join(sorted(set(asum.get('TS3_genes', []))))

            # ── HPO phenotype match: genes in this CNV linked to the patient's HPO terms ──
            _cnv_genes = {gname.upper() for gname in asum.get('all_genes', [])}
            _pheno_matched = sorted(_cnv_genes & pheno_genes) if pheno_genes else []
            phenotype_score = len(_pheno_matched)
            pheno_hit = phenotype_score > 0
            pheno_genes_str = ';'.join(_pheno_matched)

            # ── BAF concordance (het-SNP allele balance vs expected for the CNV type) ──
            _baf_n, _baf_dev, _baf_conc = _baf_stats(r['chrom'], r['start'], r['end'], r['type'])
            # Fold the BAF verdict into the confidence label (orthogonal read-depth check).
            if _baf_conc in ('concordant', 'discordant'):
                conf = f'{conf}|BAF_{_baf_conc}'

            # ── ACMG class (prefer ClassifyCNV Scoresheet, fall back to AnnotSV "full" row) ──
            ccnv = classifycnv_class.get(key, ('', ''))
            acmg_class = ccnv[0] or annotsv_full_acmg.get(key, '')
            acmg_score = ccnv[1] or ''

            # ── JSV1 (long-read) / 8.3KJPN-SV (short-read) JP hits for this CNV ──
            j = jsv1_hits.get(key, {})
            kj = kjpn83_hits.get(key, {})

            # ── Max population AF (across gnomAD / ToMMo_w / DGV / JSV1 / 8.3KJPN-SV) ──
            max_af_val = _max_pop_af(g.get('af', ''), af_weighted, dgv.get('freq', ''), j.get('af', ''), kj.get('af', ''))
            max_af_str = f'{max_af_val:.6f}' if max_af_val is not None else ''

            # ── Priority tier ──
            priority, reason = _priority_tier(
                r['type'], n_cal, size, max_af_val, exact_any, standard_or_better,
                n_hi3, n_ts3, n_pli, n_morbid, acmg_class, bool(encode), pheno_hit)
            n_priority[priority] = n_priority.get(priority, 0) + 1

            t_af_max = t.get('af_max', '')
            cov_g = cov_gnomad.get(key, 0.0)
            cov_d = cov_dgv.get(key, 0.0)
            # Same-size carrier counts
            gss = gnomad_same_size.get(key, {})
            gnomad_ss_carriers = gss.get('ac_sum', '')
            gnomad_ss_af_max = gss.get('af_max', '')
            gnomad_ss_nevents = gss.get('n_events', 0)
            tommo_ss_min = t.get('sc_min', '')
            tommo_ss_med = t.get('sc_med', '')
            tommo_ss_pop = t.get('pop_total', '')
            _tcount = target_counts.get((r['chrom'], r['start'], r['end']), '')
            row = [r['chrom'], r['start'], r['end'], r['type'], r['callers'], str(n_cal),
                   str(size), format_size(size),
                   r.get('cn', ''), _cnv_log2(r['chrom'], r['start'], r['end']), _tcount, _tcount,
                   g.get('af', ''), g.get('count', ''),
                   j.get('af', ''), j.get('count', ''),
                   kj.get('af', ''), kj.get('count', ''),
                   str(t_af), str(t_af_max), str(t_bin), cov_pct, af_weighted,
                   dgv_freq, dgv_sub, encode, bl_filter, conf,
                   f'{cov_g:.1f}', f'{cov_d:.1f}',
                   mt_g, mt_t, mt_d,
                   str(gnomad_ss_carriers) if gnomad_ss_carriers != '' else '',
                   f'{gnomad_ss_af_max:.6f}' if gnomad_ss_af_max != '' else '',
                   str(gnomad_ss_nevents) if gnomad_ss_nevents else '',
                   str(tommo_ss_min) if tommo_ss_min != '' else '',
                   str(tommo_ss_med) if tommo_ss_med != '' else '',
                   str(tommo_ss_pop) if tommo_ss_pop != '' else '',
                   em_g, em_t, em_d, max_af_str,
                   str(n_hi3), str(n_ts3), str(n_pli), str(n_morbid),
                   hi3_names, ts3_names,
                   str(phenotype_score), pheno_genes_str,
                   _baf_n, _baf_dev, _baf_conc,
                   acmg_class, acmg_score, priority, reason]
            f.write('\t'.join(row) + '\n')
    print(f"cnv_ensemble_final.tsv: {len(bed_rows)} rows")
    print(f"  Priority distribution: P1={n_priority.get('P1_Pathogenic',0)} "
          f"P2={n_priority.get('P2_LikelyPathogenic',0)} "
          f"P3={n_priority.get('P3_VUS',0)} "
          f"P4={n_priority.get('P4_LikelyBenign',0)}")

    # Write AnnotSV + pop AF
    header, rows = [], []
    with open(args.annotsv_tsv) as fi:
        reader = csv.reader(fi, delimiter='\t')
        header = next(reader, [])
        rows = list(reader)
    new_cols = ['gnomAD_SV_AF_sameType', 'gnomAD_SV_count_sameType',
                'ToMMo_JCNV_AF_median_sameType', 'ToMMo_bin_count',
                'ToMMo_coverage_pct', 'ToMMo_AF_weighted_sameType',
                'DGV_common_freq_sameType', 'DGV_subtype', 'ENCODE_blacklist', 'BlacklistFilter']
    ci = {h: i for i, h in enumerate(header)}
    ch_i = ci.get('SV_chrom', ci.get('chrom'))
    st_i = ci.get('SV_start', ci.get('start'))
    en_i = ci.get('SV_end', ci.get('end'))
    with open(OUT_ANNOTSV, 'w') as f:
        f.write('\t'.join(header + new_cols) + '\n')
        for row in rows:
            g_af = g_count = t_af = t_bin = cov_pct = af_w = ''
            dgv_freq = dgv_sub = encode = bl_filter = ''
            if ch_i is not None and st_i is not None and en_i is not None:
                key = (row[ch_i] if ch_i < len(row) else '',
                       row[st_i] if st_i < len(row) else '',
                       row[en_i] if en_i < len(row) else '')
                g = gnomad_hits.get(key, {})
                t = tommo_hits.get(key, {})
                dgv = dgv_hits.get(key, {})
                g_af, g_count = g.get('af', ''), g.get('count', '')
                t_af = str(t.get('af', ''))
                t_bin = str(t.get('bin_count', ''))
                dgv_freq = str(dgv.get('freq', ''))
                dgv_sub = str(dgv.get('subtypes', ''))
                encode = 'YES' if encode_hits.get(key) else ''
                # Compute coverage
                try:
                    sv_start = int(row[st_i])
                    sv_end = int(row[en_i])
                    size = sv_end - sv_start
                    if t_bin and size > 0:
                        cov = min(100.0, (int(t_bin) * 1000.0 / size) * 100.0)
                        cov_pct = f'{cov:.1f}'
                        if t_af != '':
                            af_w = f'{float(t_af) * (cov / 100.0):.6f}'
                except (ValueError, TypeError):
                    pass
                # Blacklist filter (ACMG-aligned: 1% threshold)
                bl_reasons = []
                try:
                    if dgv.get('freq', 0) >= AF_COMMON:
                        bl_reasons.append(f'DGV{dgv["freq"]:.3f}')
                except:
                    pass
                if encode:
                    bl_reasons.append('ENCODE')
                try:
                    if af_w and float(af_w) >= AF_COMMON:
                        bl_reasons.append(f'ToMMo_w{float(af_w):.3f}')
                except:
                    pass
                try:
                    if g_af and float(g_af) >= AF_COMMON:
                        bl_reasons.append(f'gnomAD{float(g_af):.3f}')
                except:
                    pass
                bl_filter = '|'.join(bl_reasons) if bl_reasons else 'PASS'
            f.write('\t'.join(row + [g_af, g_count, t_af, t_bin, cov_pct, af_w,
                                       dgv_freq, dgv_sub, encode, bl_filter]) + '\n')
    print(f"AnnotSV pop_af: {len(rows)} rows -> {OUT_ANNOTSV}")


if __name__ == '__main__':
    main()
