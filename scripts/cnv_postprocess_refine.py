#!/usr/bin/env python3
"""
cnv_postprocess_refine.py — apply the 2026-standard CNV refinements (A/B/C)
to an existing cnv_ensemble_final.tsv WITHOUT re-running the full annotation.

All inputs it needs (log2_ratio, BAF_n_het, n_callers, ACMG_class, HI3/TS3,
pLI/OMIM counts, number_of_targets) are already columns in the final TSV, so
this is a cheap, deterministic re-processing step. It shares its logic with the
pipeline annotation step through cnv_refine.py.

Outputs (in the same directory as the input, unless --outdir given):
  cnv_ensemble_final.refined.tsv   — full table with corrected copy_number,
                                     re-tiered Priority, and new columns:
                                     CN_caller_raw, CN_source, Zygosity,
                                     Hard_region, Confirmation_method
  cnv_clinical_candidates.tsv      — actionable shortlist (P1/P2) with the
                                     orthogonal confirmation recommendation and
                                     a Clinical_Tier (A_confirm / B_review).

Use --in-place to additionally overwrite the input (a .bak is kept).

Usage:
  python3 cnv_postprocess_refine.py --final cnv_ensemble_final.tsv \
      [--problematic-bed artifacts.bed] [--baf-min-het 5] [--in-place]
"""
import argparse
import os
import shutil
import statistics
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cnv_refine as cr


NEW_COLS = ['CN_caller_raw', 'CN_source', 'Zygosity',
            'mean_MAPQ', 'mean_depth', 'median_CR', 'Mappability_flag',
            'Hard_region', 'Confirmation_method']


def compute_region_mapq_depth(rows, bam, ch_i, st_i, en_i):
    """mean MAPQ + mean depth per CNV region via `samtools coverage`.
    Returns {(chrom,start,end): (mean_mapq, mean_depth)}."""
    out = {}
    for row in rows:
        chrom, s, e = row[ch_i], row[st_i], row[en_i]
        try:
            r = subprocess.run(
                ['samtools', 'coverage', '-r', f'{chrom}:{s}-{e}', bam],
                capture_output=True, text=True, timeout=120)
        except (subprocess.SubprocessError, OSError):
            continue
        data = [ln for ln in r.stdout.splitlines() if ln and not ln.startswith('#')]
        if not data:
            continue
        f = data[0].split('\t')
        if len(f) >= 9:
            try:
                out[(chrom, s, e)] = (float(f[8]), float(f[6]))  # meanmapq, meandepth
            except ValueError:
                pass
    return out


def load_denoised_cr(path):
    """Load gCNV denoised copy-ratio bins → {chrom:[(start,end,cr)]} sorted,
    plus auto-detected baselines and inferred sex.
    Returns (bins, auto_baseline, x_baseline, is_male)."""
    bins = {}
    autoval, xval = [], []
    if not path or not os.path.exists(path):
        return bins, None, None, None
    with open(path) as fh:
        for ln in fh:
            if ln.startswith('@') or ln.startswith('CONTIG'):
                continue
            c = ln.rstrip('\n').split('\t')
            if len(c) < 4:
                continue
            try:
                s, e, v = int(c[1]), int(c[2]), float(c[3])
            except ValueError:
                continue
            bins.setdefault(c[0], []).append((s, e, v))
            if c[0] not in ('chrX', 'chrY', 'chrM'):
                autoval.append(v)
            elif c[0] == 'chrX':
                xval.append(v)
    for ch in bins:
        bins[ch].sort()
    auto_baseline = statistics.median(autoval) if autoval else None
    x_baseline = statistics.median(xval) if xval else None
    is_male = None
    if auto_baseline and x_baseline is not None:
        is_male = x_baseline < 0.7 * auto_baseline
    return bins, auto_baseline, x_baseline, is_male


def region_median_cr(bins, chrom, start, end):
    arr = bins.get(chrom)
    if not arr:
        return None
    s, e = int(start), int(end)
    vals = [v for (bs, be, v) in arr if bs < e and be > s]
    return statistics.median(vals) if vals else None


def main():
    ap = argparse.ArgumentParser(description='Refine an existing cnv_ensemble_final.tsv (A/B/C)')
    ap.add_argument('--final', required=True, help='cnv_ensemble_final.tsv')
    ap.add_argument('--outdir', default='', help='output dir (default: same as --final)')
    ap.add_argument('--problematic-bed', default='', help='external artifact/problematic BED')
    ap.add_argument('--target-qc', default='', help='cnv_target_qc.tsv (per-target MAPQ0/CV) '
                    '→ unreliable ターゲットに過半が乗るコールを down-tier')
    ap.add_argument('--bam', default='', help='sample BAM → per-CNV mean MAPQ/depth '
                    '(low-mappability artifact filter)')
    ap.add_argument('--gcnv-denoised-cr', default='', help='gCNV denoised copy-ratio TSV '
                    '→ robust median-CR copy number (replaces caller CN_change)')
    ap.add_argument('--baf-min-het', type=int, default=5)
    ap.add_argument('--in-place', action='store_true',
                    help='also overwrite the input (keeps a .bak)')
    args = ap.parse_args()

    outdir = args.outdir or os.path.dirname(os.path.abspath(args.final))
    os.makedirs(outdir, exist_ok=True)
    extra = cr.load_problematic_bed(args.problematic_bed)
    if extra:
        print(f"  problematic-region intervals loaded: {len(extra)}")
    # per-target QC (mosdepth 2回由来): unreliable(多重マップ/低カバ/不安定)ターゲット
    qc_iv = cr.load_target_qc(args.target_qc)
    if qc_iv:
        print(f"  target_qc unreliable intervals loaded: {len(qc_iv)}")

    with open(args.final) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        rows = [ln.rstrip('\n').split('\t') for ln in fh if ln.strip()]
    # idempotency: if a previous refine already appended NEW_COLS, strip them so
    # re-running does not duplicate columns (copy_number etc. are recomputed).
    if any(c in header for c in NEW_COLS):
        keep = [i for i, h in enumerate(header) if h not in NEW_COLS]
        header = [header[i] for i in keep]
        rows = [[r[i] if i < len(r) else '' for i in keep] for r in rows]
    idx = {h: i for i, h in enumerate(header)}

    # mappability (mean MAPQ/depth from BAM) + robust median copy ratio
    mapq_depth = {}
    if args.bam and os.path.exists(args.bam):
        mapq_depth = compute_region_mapq_depth(
            rows, args.bam, idx['chrom'], idx['start'], idx['end'])
        print(f"  mean MAPQ/depth computed for {len(mapq_depth)} CNVs from BAM")
    cr_bins, cr_baseline, x_baseline, is_male = load_denoised_cr(args.gcnv_denoised_cr)
    if cr_baseline:
        sex = 'male' if is_male else 'female' if is_male is not None else 'unknown'
        print(f"  denoised-CR loaded; autosomal baseline = {cr_baseline:.3f}, "
              f"chrX baseline = {x_baseline:.3f}, inferred sex = {sex}")

    def _baseline_ploidy(chrom):
        """Sex-aware baseline + expected ploidy for a contig."""
        if chrom in ('chrX', 'chrY'):
            base = x_baseline if (x_baseline and chrom == 'chrX') else cr_baseline
            ploidy = 1 if is_male else 2
            # chrX female / chrX,Y baselines normalise to expected ploidy via base
            return (base if base else cr_baseline), ploidy
        return cr_baseline, 2

    def g(row, name, default=''):
        i = idx.get(name)
        return row[i] if (i is not None and i < len(row)) else default

    required = ['chrom', 'start', 'end', 'type', 'n_callers', 'copy_number',
                'Priority', 'Priority_Reason']
    missing = [c for c in required if c not in idx]
    if missing:
        sys.exit(f"ERROR: input missing required columns: {missing}")

    out_header = header + NEW_COLS
    refined = []
    n_cn_fixed = 0
    n_downtier = 0
    n_artifact = 0
    counts = {'P1_Pathogenic': 0, 'P2_LikelyPathogenic': 0, 'P3_VUS': 0, 'P4_LikelyBenign': 0}

    for row in rows:
        # pad short rows
        if len(row) < len(header):
            row = row + [''] * (len(header) - len(row))
        chrom, start, end = g(row, 'chrom'), g(row, 'start'), g(row, 'end')
        svtype = g(row, 'type')
        raw_cn = g(row, 'copy_number')
        log2 = g(row, 'log2_ratio')
        baf_n = g(row, 'BAF_n_het')
        n_cal = cr._to_int(g(row, 'n_callers'), 1) or 1
        n_targets = cr._to_int(g(row, 'number_of_targets'))
        n_hi3 = cr._to_int(g(row, 'N_HI3_genes'), 0) or 0
        n_ts3 = cr._to_int(g(row, 'N_TS3_genes'), 0) or 0
        n_pli = cr._to_int(g(row, 'N_pLI_high_genes'), 0) or 0
        n_morbid = cr._to_int(g(row, 'N_OMIM_morbid'), 0) or 0
        pheno_hit = (cr._to_int(g(row, 'phenotype_score'), 0) or 0) > 0
        size_bp = cr._to_int(g(row, 'size_bp'), 0) or 0
        priority = g(row, 'Priority')
        reason = g(row, 'Priority_Reason')

        # ── D. mappability + robust median copy ratio ──
        mq, dp = mapq_depth.get((chrom, start, end), (None, None))
        map_flag, is_artifact = cr.mappability_flag(mq)
        if is_artifact:
            n_artifact += 1
        med_cr = region_median_cr(cr_bins, chrom, start, end) if cr_bins else None
        base_use, ploidy_use = _baseline_ploidy(chrom)

        # ── A. CN re-estimation (prefer median-CR over caller CN_change) ──
        new_cn, cn_src, zyg = cr.reestimate_cn(
            svtype, raw_cn, log2, baf_n, baf_min_het=args.baf_min_het,
            median_cr=med_cr, baseline=base_use, ploidy=ploidy_use)
        if str(new_cn) != str(raw_cn):
            n_cn_fixed += 1
        row[idx['copy_number']] = str(new_cn)

        # ── B. mappability / hard-region / single-target down-tier ──
        t = cr._norm_type(svtype)
        ds_hit = (t == 'DEL' and n_hi3 > 0) or (t == 'DUP' and n_ts3 > 0)
        hard, hard_label = cr.is_hard_region(chrom, start, end, extra_intervals=extra)
        # per-target QC 重畳: unreliable ターゲットに過半が乗るなら hard 扱いで down-tier
        tqc_frac, tqc_flag, tqc_reason = cr.target_qc_flag(chrom, start, end, qc_iv)
        eff_hard = hard_label if hard else ''
        if tqc_flag:
            eff_hard = (eff_hard + '+' if eff_hard else '') + f'target_qc_unreliable:{tqc_reason}({tqc_frac:.0%})'
        new_priority, new_reason = cr.downtier_priority(
            priority, reason, n_cal, ds_hit, hard_label=eff_hard,
            n_targets=n_targets, pheno_hit=pheno_hit, n_pli=n_pli, n_morbid=n_morbid,
            mappability_artifact=is_artifact, mean_mapq=mq, zygosity=zyg)
        if new_priority != priority:
            n_downtier += 1
        row[idx['Priority']] = new_priority
        row[idx['Priority_Reason']] = new_reason
        counts[new_priority] = counts.get(new_priority, 0) + 1

        # ── C. confirmation recommendation ──
        conf_method = cr.confirmation_method(svtype, size_bp, n_targets)

        refined.append(row + [
            str(raw_cn), cn_src, zyg,
            f'{mq:.1f}' if mq is not None else '',
            f'{dp:.1f}' if dp is not None else '',
            f'{med_cr:.3f}' if med_cr is not None else '',
            map_flag, hard_label if hard else '', conf_method])

    # write refined full table
    refined_path = os.path.join(outdir, 'cnv_ensemble_final.refined.tsv')
    with open(refined_path, 'w') as f:
        f.write('\t'.join(out_header) + '\n')
        for row in refined:
            f.write('\t'.join(row) + '\n')

    # ── clinical candidate shortlist ──
    cand_cols = ['chrom', 'start', 'end', 'type', 'size_display', 'copy_number',
                 'Zygosity', 'callers', 'n_callers', 'mean_MAPQ', 'mean_depth',
                 'median_CR', 'Mappability_flag', 'BAF_concordance',
                 'HI3_gene_names', 'TS3_gene_names', 'N_OMIM_morbid', 'Max_Pop_AF',
                 'ACMG_class', 'Priority', 'Clinical_Tier', 'Confirmation_method',
                 'Priority_Reason']
    ridx = {h: i for i, h in enumerate(out_header)}

    def rg(row, name):
        i = ridx.get(name)
        return row[i] if (i is not None and i < len(row)) else ''

    candidates = []
    for row in refined:
        pri = rg(row, 'Priority')
        if pri not in ('P1_Pathogenic', 'P2_LikelyPathogenic'):
            continue
        n_cal = cr._to_int(rg(row, 'n_callers'), 1) or 1
        acmg = rg(row, 'ACMG_class').lower()
        acmg_plp = ('pathogenic' in acmg and 'benign' not in acmg)
        mappable = rg(row, 'Mappability_flag') in ('mappable', 'NA', '')
        # Tier A: confirmed-grade — multi-caller (>=3) AND ACMG P/LP AND mappable
        tier = 'A_confirm' if (n_cal >= 3 and acmg_plp and mappable) else 'B_review'
        candidates.append((row, tier))

    # sort: Tier A first, then P1 before P2, then more callers, then larger
    def _sortkey(item):
        row, tier = item
        return (0 if tier == 'A_confirm' else 1,
                0 if rg(row, 'Priority') == 'P1_Pathogenic' else 1,
                -(cr._to_int(rg(row, 'n_callers'), 0) or 0),
                -(cr._to_int(rg(row, 'size_bp'), 0) or 0))
    candidates.sort(key=_sortkey)

    cand_path = os.path.join(outdir, 'cnv_clinical_candidates.tsv')
    with open(cand_path, 'w') as f:
        f.write('\t'.join(cand_cols) + '\n')
        for row, tier in candidates:
            vals = []
            for c in cand_cols:
                if c == 'Clinical_Tier':
                    vals.append(tier)
                else:
                    vals.append(rg(row, c))
            f.write('\t'.join(vals) + '\n')

    # ── indeterminate shortlist: low-mappability over disease genes (cannot
    #    assess by WES read-depth → orthogonal confirmation required) ──
    indet_cols = ['chrom', 'start', 'end', 'type', 'size_display', 'callers',
                  'n_callers', 'mean_MAPQ', 'mean_depth', 'Mappability_flag',
                  'HI3_gene_names', 'TS3_gene_names', 'N_OMIM_morbid',
                  'N_pLI_high_genes', 'ACMG_class', 'Priority',
                  'Confirmation_method', 'Priority_Reason']
    indeterminate = [row for row in refined
                     if 'INDETERMINATE' in rg(row, 'Priority_Reason')]
    indet_path = os.path.join(outdir, 'cnv_indeterminate_orthogonal.tsv')
    with open(indet_path, 'w') as f:
        f.write('\t'.join(indet_cols) + '\n')
        for row in indeterminate:
            f.write('\t'.join(rg(row, c) for c in indet_cols) + '\n')

    n_a = sum(1 for _, t in candidates if t == 'A_confirm')
    print(f"Refined: {len(refined)} CNVs")
    print(f"  indeterminate (disease gene, low-mappability, confirm): {len(indeterminate)} "
          f"-> {indet_path}")
    print(f"  D. low-mappability artifacts flagged: {n_artifact}")
    print(f"  A. copy_number corrected: {n_cn_fixed}")
    print(f"  B. priority down-tiered : {n_downtier}")
    print(f"  Priority now: P1={counts.get('P1_Pathogenic',0)} "
          f"P2={counts.get('P2_LikelyPathogenic',0)} "
          f"P3={counts.get('P3_VUS',0)} P4={counts.get('P4_LikelyBenign',0)}")
    print(f"  C. clinical candidates  : {len(candidates)} "
          f"(Tier A confirm-grade={n_a}, Tier B review={len(candidates)-n_a})")
    print(f"  -> {refined_path}")
    print(f"  -> {cand_path}")

    if args.in_place:
        shutil.copy2(args.final, args.final + '.bak')
        shutil.copy2(refined_path, args.final)
        print(f"  in-place: {args.final} updated (.bak kept)")


if __name__ == '__main__':
    main()
