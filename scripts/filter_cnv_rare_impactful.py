#!/usr/bin/env python3
"""
filter_cnv_rare_impactful.py

CNV ensemble の最終TSVに対して、稀少 (gnomAD/ToMMo の同サイズ保因者なし) かつ
臨床的にインパクトのある (HI/TS gene を含む or 30+ genes) CNV を抽出する。

入力:
    --ensemble-tsv   cnv_ensemble_final.tsv (cnv_sv_population_af.py の出力)
    --annotsv-tsv    AnnotSV TSV (Gene_count を取得するため)
    --bam            BAM (optional, MAPQベースの artifact 判定用)

出力:
    --output-tsv     フィルタ後 TSV (元の列 + Gene_count + Risk列)
    --output-bed     同 BED

フィルタロジック:
    Keep if:
        gnomAD_SameSize_Carriers == 0
        AND ToMMo_SameSize_Carriers_min == 0
        AND ((N_HI3_genes > 0 OR N_TS3_genes > 0) OR Gene_count >= min_genes)

Artifact Risk Score:
    Region-based (AnnotSV由来):
        +3  HIGH_ARTIFACT region (HLA/IG/TCR/centromere)
        +2  SegDup at L/R breakpoint (each)
        +2  ENCODE blacklist at L/R (each)
        +2  Assembly gap at L/R (each)
        +1  Repeat at L/R (each)
        +1  Extreme GC <0.30 or >0.70 (each)
        +1  single-caller support
    MAPQ-based (BAM由来, optional):
        +3  MAPQ20-depth ratio < 0.1 vs flanking (内部全域 multi-mapping)
        +2  frac_MAPQ60 < 30%
        +1  mean MAPQ < 30 in CNV region
"""
import argparse
import csv
import os
import statistics
import subprocess
import sys


def parse_int(v, default=0):
    try:
        return int(v) if v not in ('', None) else default
    except (ValueError, TypeError):
        return default


# ───────────────────────────────────────────────────────────────────────────
# Known NAHR-mediated recurrent CNV regions (hg38)
# These are SegDup-mediated bona-fide syndromic CNVs. MAPQ at their
# breakpoints is necessarily low (paralogous LCRs flank the deletion),
# so we LOWER the MAPQ-artifact penalty when a CNV falls in one of these.
# Coordinates approximate; from DECIPHER + ClinGen + literature.
# ───────────────────────────────────────────────────────────────────────────
RECURRENT_NAHR_REGIONS = [
    # name, chrom, start, end, syndrome
    ('1q21.1',     'chr1',  144900000, 149800000, 'TAR / 1q21.1 del-dup syndrome'),
    ('3q29',       'chr3',  195700000, 197300000, '3q29 microdel/dup'),
    ('7q11.23',    'chr7',  72700000,  74200000,  'Williams-Beuren syndrome'),
    ('15q11-q13',  'chr15', 22500000,  28500000,  'PWS / AS / 15q11.2 BP1-BP2'),
    ('15q13.3',    'chr15', 30900000,  32500000,  '15q13.3 microdel'),
    ('16p13.11',   'chr16', 14900000,  16500000,  '16p13.11 microdel/dup'),
    ('16p11.2',    'chr16', 28800000,  30300000,  '16p11.2 microdel/dup (autism)'),
    ('17p11.2',    'chr17', 16700000,  20300000,  'Smith-Magenis / Potocki-Lupski'),
    ('17q11.2',    'chr17', 29100000,  30300000,  'NF1 microdel'),
    ('17q12',      'chr17', 34700000,  37800000,  'Renal cysts and diabetes / MODY5 (HNF1B)'),
    ('17q21.31',   'chr17', 45500000,  46500000,  'Koolen-de Vries (KANSL1)'),
    ('22q11.2',    'chr22', 18800000,  21500000,  'DiGeorge / VCFS'),
    ('22q13',      'chr22', 49000000,  51200000,  'Phelan-McDermid (SHANK3)'),
    ('Xp22',       'chrX',  6100000,   8200000,   'STS / X-linked ichthyosis'),
    ('Xp21',       'chrX',  31000000,  33500000,  'DMD / contiguous-gene'),
]


def in_recurrent_nahr_region(chrom, start, end):
    """Return list of (name, syndrome, overlap_pct) for NAHR-mediated regions."""
    out = []
    s, e = parse_int(start), parse_int(end)
    if e <= s:
        return out
    for name, c, rs, re_, syndrome in RECURRENT_NAHR_REGIONS:
        if c != chrom:
            continue
        ov_s = max(s, rs)
        ov_e = min(e, re_)
        if ov_e > ov_s:
            pct = (ov_e - ov_s) / (e - s) * 100
            if pct >= 50:  # CNV is ≥50% inside the recurrent region
                out.append((name, syndrome, pct))
    return out


# ───────────────────────────────────────────────────────────────────────────
# Mapping-artifact risk regions (hg38)
# Coordinates from UCSC + ENCODE; these regions are notoriously prone to
# read mismapping, paralog ambiguity, or assembly issues.
# ───────────────────────────────────────────────────────────────────────────
HIGH_ARTIFACT_REGIONS = [
    # name, chrom, start, end
    ('HLA',    'chr6',  28000000,  34000000),  # MHC class I/II/III, extreme paralog density
    ('IGH',    'chr14', 105000000, 107043718),  # immunoglobulin heavy chain locus
    ('IGL',    'chr22', 21000000,  23500000),   # immunoglobulin lambda
    ('IGK',    'chr2',  88500000,  91500000),   # immunoglobulin kappa
    ('TCR_AD', 'chr14', 21000000,  23000000),   # T-cell receptor alpha/delta
    ('TCR_B',  'chr7',  142000000, 142800000),  # T-cell receptor beta
    ('KIR',    'chr19', 54700000,  55400000),   # killer immunoglobulin-like receptor
    ('LRC',    'chr19', 54100000,  55400000),   # leukocyte receptor cluster
    ('PAR1',   'chrX',  10001,     2781479),    # pseudoautosomal region 1
    ('PAR2',   'chrX',  155701383, 156030895),  # pseudoautosomal region 2
    ('CEN_chr1', 'chr1', 121535434, 145535434),  # chr1 centromere/pericentromere
    ('NBPF',   'chr1',  144900000, 149800000),  # 1q21.1 NBPF cluster (extreme segdup)
    ('CHRY_HET', 'chrY', 10000000, 28000000),   # chrY heterochromatin
    ('OLF',    'chr11', 5500000,   6000000),    # olfactory receptor cluster
]


def in_high_artifact_region(chrom, start, end):
    """Return list of (name, overlap_pct) for HIGH_ARTIFACT_REGIONS overlapping CNV."""
    out = []
    s, e = parse_int(start), parse_int(end)
    if e <= s:
        return out
    for name, c, rs, re_ in HIGH_ARTIFACT_REGIONS:
        if c != chrom:
            continue
        ov_s = max(s, rs)
        ov_e = min(e, re_)
        if ov_e > ov_s:
            pct = (ov_e - ov_s) / (e - s) * 100
            if pct >= 10:  # at least 10% overlap to flag
                out.append((name, pct))
    return out


def load_annotsv_full(annotsv_path):
    """Load AnnotSV "full" rows keyed by (chrom_with_chr, start, end).

    Returns: {(chrom, start, end): row_dict}.
    Stores both BED-style (start) and AnnotSV-style (start+1) keys for robust lookup.
    """
    out = {}
    if not annotsv_path:
        return out
    with open(annotsv_path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for r in reader:
            if r.get('Annotation_mode') != 'full':
                continue
            chrom = r.get('SV_chrom', '')
            if chrom and not chrom.startswith('chr'):
                chrom = 'chr' + chrom
            s, e = r.get('SV_start', ''), r.get('SV_end', '')
            # AnnotSV is 1-based; BED is 0-based. Store both forms.
            for s_form in (s, str(parse_int(s) - 1)):
                out[(chrom, s_form, e)] = r
    return out


def lookup_annotsv(ann_map, chrom, start, end):
    """Try multiple key forms to find the AnnotSV full row."""
    for s in (start, str(parse_int(start) + 1), str(parse_int(start) - 1)):
        v = ann_map.get((chrom, s, end))
        if v is not None:
            return v
    return None


def get_gene_count(ann_row):
    if not ann_row:
        return 0
    try:
        return int(ann_row.get('Gene_count', '0') or '0')
    except ValueError:
        return 0


# ───────────────────────────────────────────────────────────────────────────
# MAPQ-based artifact metrics (BAM required)
# ───────────────────────────────────────────────────────────────────────────
def _samtools_count(bam, chrom, s, e, mapq_min=None):
    """Count primary alignments in region (excluding secondary/supplementary)."""
    s = max(0, s)
    cmd = ['samtools', 'view', '-c', '-F', '0x100', bam, f'{chrom}:{s}-{e}']
    if mapq_min is not None:
        cmd.insert(-1, '-q')
        cmd.insert(-1, str(mapq_min))
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        return int(out.stdout.strip() or '0')
    except (subprocess.TimeoutExpired, ValueError):
        return 0


def compute_mapq_metrics(bam, chrom, start, end):
    """Region MAPQ metrics + flanking comparison.

    Returns dict with:
        reads_per_kb, mapq20_per_kb, mapq60_per_kb,
        flank_reads_per_kb, flank_mapq20_per_kb,
        depth_ratio (CNV/flanking), mapq20_ratio, mapq60_frac.
        None on failure / no BAM.
    """
    if not bam or not os.path.exists(bam):
        return None
    try:
        s, e = parse_int(start), parse_int(end)
        if e <= s:
            return None
        size_kb = (e - s) / 1000.0

        n_total = _samtools_count(bam, chrom, s, e)
        n_q20   = _samtools_count(bam, chrom, s, e, 20)
        n_q60   = _samtools_count(bam, chrom, s, e, 60)
        reads_per_kb  = n_total / size_kb if size_kb > 0 else 0
        mapq20_per_kb = n_q20 / size_kb if size_kb > 0 else 0
        mapq60_per_kb = n_q60 / size_kb if size_kb > 0 else 0
        mapq60_frac = n_q60 / n_total if n_total > 0 else 0
        mapq20_frac = n_q20 / n_total if n_total > 0 else 0

        # Flanking: take half-CNV-size up & down, 1 kb away from breakpoint
        flank_size = max(5000, (e - s) // 2)
        # upstream
        u_e = max(0, s - 1000)
        u_s = max(0, u_e - flank_size)
        u_n = _samtools_count(bam, chrom, u_s, u_e)
        u_q20 = _samtools_count(bam, chrom, u_s, u_e, 20)
        u_kb = (u_e - u_s) / 1000.0 if u_e > u_s else 0
        # downstream
        d_s = e + 1000
        d_e = d_s + flank_size
        d_n = _samtools_count(bam, chrom, d_s, d_e)
        d_q20 = _samtools_count(bam, chrom, d_s, d_e, 20)
        d_kb = (d_e - d_s) / 1000.0

        flank_kb_total = u_kb + d_kb
        flank_n = u_n + d_n
        flank_q20 = u_q20 + d_q20
        flank_reads_per_kb  = flank_n  / flank_kb_total if flank_kb_total > 0 else 0
        flank_mapq20_per_kb = flank_q20 / flank_kb_total if flank_kb_total > 0 else 0

        depth_ratio  = reads_per_kb / flank_reads_per_kb if flank_reads_per_kb > 0 else None
        mapq20_ratio = mapq20_per_kb / flank_mapq20_per_kb if flank_mapq20_per_kb > 0 else None

        return {
            'reads_per_kb': round(reads_per_kb, 1),
            'mapq20_per_kb': round(mapq20_per_kb, 1),
            'mapq60_per_kb': round(mapq60_per_kb, 1),
            'mapq20_frac': round(mapq20_frac, 3),
            'mapq60_frac': round(mapq60_frac, 3),
            'flank_reads_per_kb': round(flank_reads_per_kb, 1),
            'flank_mapq20_per_kb': round(flank_mapq20_per_kb, 1),
            'depth_ratio': round(depth_ratio, 3) if depth_ratio is not None else None,
            'mapq20_ratio': round(mapq20_ratio, 3) if mapq20_ratio is not None else None,
        }
    except Exception as e:
        print(f"WARNING: MAPQ metrics failed for {chrom}:{start}-{end}: {e}", file=sys.stderr)
        return None


def compute_mapq_artifact_score(mq):
    """MAPQ-based artifact risk score and reasons.

    Logic:
      MAPQ20-depth ratio (CNV/flanking) is the core metric:
        Real DEL  → both reads_per_kb and mapq20_per_kb drop together
                    (ratio ~ 1.0 for both)
        Artifact  → reads_per_kb stays high but mapq20_per_kb drops
                    (depth_ratio ~ 1.0, mapq20_ratio < 0.3)
      Difference = paralog-derived multi-mapped reads filling the region.
    """
    if not mq:
        return 0, []
    score = 0
    reasons = []

    mr = mq.get('mapq20_ratio')
    dr = mq.get('depth_ratio')
    m60 = mq.get('mapq60_frac', 1.0)

    # Strong signal: MAPQ20-depth depleted vs flanking
    if mr is not None:
        if mr < 0.1:
            score += 3
            reasons.append(f'MAPQ20_ratio={mr:.2f}<<0.1 (multi-mapping)')
        elif mr < 0.3:
            score += 2
            reasons.append(f'MAPQ20_ratio={mr:.2f}<0.3')

    # Discordance: depth_ratio normal but mapq20_ratio low → classic artifact
    if dr is not None and mr is not None and dr > 0.7 and mr < 0.3:
        score += 2
        reasons.append(f'depth_ratio={dr:.2f}≈1 but MAPQ20↓ → likely paralog mapping')

    # Sanity check: if reads dominated by MAPQ < 60, suspicious
    if m60 < 0.3:
        score += 1
        reasons.append(f'%MAPQ60={m60*100:.0f}%<30%')

    return score, reasons


def compute_artifact_risk(ann_row, chrom, start, end, n_callers):
    """Compute mapping-artifact risk score and reasons.

    Returns (score, tier, reason_list).

    Components:
      +3  HIGH_ARTIFACT region overlap (HLA/IG/TCR/centromere etc, ≥10% overlap)
      +2  SegDup at left breakpoint
      +2  SegDup at right breakpoint
      +2  ENCODE blacklist at left breakpoint
      +2  ENCODE blacklist at right breakpoint
      +2  Assembly gap at left or right breakpoint
      +1  Repeat at left breakpoint (RepeatMasker class)
      +1  Repeat at right breakpoint
      +1  Extreme GC (<0.30 or >0.70) at left breakpoint
      +1  Extreme GC (<0.30 or >0.70) at right breakpoint
      +1  Single-caller support (n_callers == 1)

    Tiers: 0-1 LOW, 2-3 MEDIUM, 4+ HIGH
    """
    score = 0
    reasons = []

    # 1. Known difficult regions
    arts = in_high_artifact_region(chrom, start, end)
    if arts:
        score += 3
        reasons.append('high_artifact_region:' + ','.join(f'{n}({p:.0f}%)' for n, p in arts))

    if not ann_row:
        if n_callers == 1:
            score += 1
            reasons.append('single_caller')
        tier = 'LOW' if score <= 1 else ('MEDIUM' if score <= 3 else 'HIGH')
        return score, tier, reasons

    # 2. SegDup at breakpoints
    if ann_row.get('SegDup_left', '').strip() not in ('', '-', '.'):
        score += 2
        reasons.append('SegDup_left')
    if ann_row.get('SegDup_right', '').strip() not in ('', '-', '.'):
        score += 2
        reasons.append('SegDup_right')

    # 3. ENCODE blacklist
    if ann_row.get('ENCODE_blacklist_left', '').strip() not in ('', '-', '.'):
        score += 2
        reasons.append('ENCODE_BL_left')
    if ann_row.get('ENCODE_blacklist_right', '').strip() not in ('', '-', '.'):
        score += 2
        reasons.append('ENCODE_BL_right')

    # 4. Assembly gap
    if ann_row.get('Gap_left', '').strip() not in ('', '-', '.'):
        score += 2
        reasons.append('Gap_left')
    if ann_row.get('Gap_right', '').strip() not in ('', '-', '.'):
        score += 2
        reasons.append('Gap_right')

    # 5. Repeat at breakpoints
    if ann_row.get('Repeat_type_left', '').strip() not in ('', '-', '.'):
        score += 1
        reasons.append('Repeat_left')
    if ann_row.get('Repeat_type_right', '').strip() not in ('', '-', '.'):
        score += 1
        reasons.append('Repeat_right')

    # 6. Extreme GC
    def parse_gc(v):
        try:
            return float(v) if v not in ('', '-', '.') else None
        except (ValueError, TypeError):
            return None

    gc_l = parse_gc(ann_row.get('GC_content_left', ''))
    gc_r = parse_gc(ann_row.get('GC_content_right', ''))
    if gc_l is not None and (gc_l < 0.30 or gc_l > 0.70):
        score += 1
        reasons.append(f'GC_left={gc_l:.2f}')
    if gc_r is not None and (gc_r < 0.30 or gc_r > 0.70):
        score += 1
        reasons.append(f'GC_right={gc_r:.2f}')

    # 7. Single-caller penalty
    if n_callers == 1:
        score += 1
        reasons.append('single_caller')

    if score <= 1:
        tier = 'LOW'
    elif score <= 3:
        tier = 'MEDIUM'
    else:
        tier = 'HIGH'

    return score, tier, reasons


def is_keep(row, gene_count, min_genes=30):
    """Apply the rare + impactful filter.

    Returns (keep_bool, reason_str).
    """
    gn_c = parse_int(row.get('gnomAD_SameSize_Carriers'))
    tm_c = parse_int(row.get('ToMMo_SameSize_Carriers_min'))
    n_hi = parse_int(row.get('N_HI3_genes'))
    n_ts = parse_int(row.get('N_TS3_genes'))

    if gn_c > 0:
        return False, f'gnomAD_carriers={gn_c}'
    if tm_c > 0:
        return False, f'ToMMo_carriers={tm_c}'

    has_hi_ts = (n_hi > 0 or n_ts > 0)
    many_genes = gene_count >= min_genes

    if has_hi_ts and many_genes:
        return True, f'HI/TS+manyGenes(HI={n_hi},TS={n_ts},genes={gene_count})'
    if has_hi_ts:
        return True, f'HI/TS(HI={n_hi},TS={n_ts})'
    if many_genes:
        return True, f'manyGenes({gene_count})'
    return False, f'no_HI/TS_and_genes<{min_genes}'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ensemble-tsv', required=True,
                   help='cnv_ensemble_final.tsv path')
    p.add_argument('--annotsv-tsv', required=True,
                   help='AnnotSV TSV path (for Gene_count)')
    p.add_argument('--output-tsv', required=True,
                   help='Output filtered TSV')
    p.add_argument('--output-bed', default=None,
                   help='Optional output BED')
    p.add_argument('--min-genes', type=int, default=30,
                   help='Minimum gene count to keep without HI/TS (default 30)')
    p.add_argument('--bam', default=None,
                   help='BAM for MAPQ-based artifact assessment (optional)')
    args = p.parse_args()

    print(f"Loading AnnotSV full rows from {args.annotsv_tsv}", file=sys.stderr)
    ann_map = load_annotsv_full(args.annotsv_tsv)
    print(f"  {len(ann_map) // 2} CNVs in AnnotSV full rows (each stored under 2 key forms)",
          file=sys.stderr)

    with open(args.ensemble_tsv) as f:
        reader = csv.DictReader(f, delimiter='\t')
        rows = list(reader)
        headers = list(reader.fieldnames or [])

    print(f"Loaded {len(rows)} CNVs from ensemble", file=sys.stderr)

    # New columns in output (Gene_count + filter outcome + artifact risk)
    out_headers = headers + [
        'Gene_count', 'Filter_Decision', 'Filter_Reason',
        'Region_Risk_Score', 'MAPQ_Risk_Score',
        'Artifact_Risk_Score', 'Artifact_Risk_Tier', 'Artifact_Risk_Reasons',
        'MAPQ_depth_ratio', 'MAPQ20_ratio', 'pct_MAPQ60',
    ]

    bam = args.bam if args.bam and os.path.exists(args.bam) else None
    if bam:
        print(f"Computing MAPQ metrics from BAM: {bam}", file=sys.stderr)
    else:
        print("No BAM provided — skipping MAPQ-based artifact assessment", file=sys.stderr)

    keep_rows = []
    rejected = 0
    tier_counts = {'LOW': 0, 'MEDIUM': 0, 'HIGH': 0}
    for r in rows:
        ann_row = lookup_annotsv(ann_map, r['chrom'], r['start'], r['end'])
        gc = get_gene_count(ann_row)
        keep, reason = is_keep(r, gc, args.min_genes)
        n_callers = parse_int(r.get('n_callers'), 1)
        region_score, _, region_reasons = compute_artifact_risk(
            ann_row, r['chrom'], r['start'], r['end'], n_callers)

        # MAPQ-based score (only for KEEP candidates to save time)
        mq_metrics = None
        mapq_score = 0
        mapq_reasons = []
        if keep and bam:
            mq_metrics = compute_mapq_metrics(bam, r['chrom'], r['start'], r['end'])
            mapq_score, mapq_reasons = compute_mapq_artifact_score(mq_metrics)

        # Apply NAHR-region exemption: known SegDup-mediated recurrent CNV regions
        # have low MAPQ at breakpoints by design. Halve MAPQ score in these regions
        # and tag the syndrome name in the reasons.
        nahr = in_recurrent_nahr_region(r['chrom'], r['start'], r['end'])
        nahr_label = ''
        if nahr and mapq_score > 0:
            nahr_label = ('NAHR_recurrent_region:' +
                          ','.join(f'{n}({s})' for n, s, p in nahr))
            old_score = mapq_score
            mapq_score = max(0, mapq_score - 3)  # subtract up to 3 from MAPQ penalty
            mapq_reasons = [f'(NAHR-exempt: {old_score}→{mapq_score})'] + mapq_reasons
            mapq_reasons.append(nahr_label)

        total_score = region_score + mapq_score
        all_reasons = region_reasons + mapq_reasons

        if total_score <= 1:
            tier = 'LOW'
        elif total_score <= 3:
            tier = 'MEDIUM'
        elif total_score <= 6:
            tier = 'HIGH'
        else:
            tier = 'CRITICAL'  # very strong artifact signal

        r['Gene_count'] = str(gc)
        r['Filter_Decision'] = 'KEEP' if keep else 'REJECT'
        r['Filter_Reason'] = reason
        r['Region_Risk_Score'] = str(region_score)
        r['MAPQ_Risk_Score'] = str(mapq_score)
        r['Artifact_Risk_Score'] = str(total_score)
        r['Artifact_Risk_Tier'] = tier
        r['Artifact_Risk_Reasons'] = ';'.join(all_reasons) if all_reasons else 'none'
        if mq_metrics:
            r['MAPQ_depth_ratio'] = (str(mq_metrics['depth_ratio'])
                                       if mq_metrics['depth_ratio'] is not None else '')
            r['MAPQ20_ratio']     = (str(mq_metrics['mapq20_ratio'])
                                       if mq_metrics['mapq20_ratio'] is not None else '')
            r['pct_MAPQ60']       = f"{mq_metrics['mapq60_frac']*100:.1f}%"
        else:
            r['MAPQ_depth_ratio'] = ''
            r['MAPQ20_ratio']     = ''
            r['pct_MAPQ60']       = ''

        if keep:
            keep_rows.append(r)
            tier_counts[tier] = tier_counts.get(tier, 0) + 1
        else:
            rejected += 1

    # Sort kept rows: lowest artifact risk first, then by Priority, then size desc
    priority_order = {'P0_Critical': 0, 'P1_Pathogenic': 1, 'P2_LikelyPathogenic': 2,
                      'P3_VUS': 3, 'P4_LikelyBenign': 4, 'P5_Benign': 5}
    tier_rank = {'LOW': 0, 'MEDIUM': 1, 'HIGH': 2, 'CRITICAL': 3}
    keep_rows.sort(key=lambda x: (
        tier_rank.get(x['Artifact_Risk_Tier'], 9),
        priority_order.get(x.get('Priority', ''), 9),
        -parse_int(x.get('size_bp'))))

    with open(args.output_tsv, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=out_headers, delimiter='\t')
        writer.writeheader()
        for r in keep_rows:
            writer.writerow(r)

    if args.output_bed:
        with open(args.output_bed, 'w') as f:
            f.write('#chrom\tstart\tend\ttype\tpriority\tcallers\tn_genes\thi_ts\t'
                    'filter_reason\tartifact_tier\tartifact_score\tartifact_reasons\n')
            for r in keep_rows:
                f.write(f'{r["chrom"]}\t{r["start"]}\t{r["end"]}\t{r["type"]}\t'
                        f'{r.get("Priority","")}\t{r.get("callers","")}\t'
                        f'{r["Gene_count"]}\t'
                        f'{r.get("N_HI3_genes","0")}|{r.get("N_TS3_genes","0")}\t'
                        f'{r["Filter_Reason"]}\t'
                        f'{r["Artifact_Risk_Tier"]}\t{r["Artifact_Risk_Score"]}\t'
                        f'{r["Artifact_Risk_Reasons"]}\n')

    print(f"\n=== Filter summary ===", file=sys.stderr)
    print(f"  Input:    {len(rows)}", file=sys.stderr)
    print(f"  Rejected: {rejected}", file=sys.stderr)
    print(f"  Kept:     {len(keep_rows)}", file=sys.stderr)
    for t in ('LOW', 'MEDIUM', 'HIGH', 'CRITICAL'):
        if tier_counts.get(t, 0):
            label = {'LOW': '(信頼性高)', 'MEDIUM': '(IGV確認推奨)',
                     'HIGH': '(IGV必須)', 'CRITICAL': '(高確率 artifact)'}.get(t, '')
            print(f"    Artifact-risk {t:<8}: {tier_counts[t]:>3} {label}", file=sys.stderr)
    print(f"  Output:   {args.output_tsv}", file=sys.stderr)
    if args.output_bed:
        print(f"  BED:      {args.output_bed}", file=sys.stderr)

    return 0


if __name__ == '__main__':
    sys.exit(main())
