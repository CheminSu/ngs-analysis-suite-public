#!/usr/bin/env python3
"""
cnv_refine.py — shared CNV refinement logic (2026 standard, ACMG/ClinGen aligned)

Pure functions used by BOTH the pipeline annotation step (cnv_sv_population_af.py)
and the standalone re-processor (cnv_postprocess_refine.py), so the two paths
never drift apart.

It implements the three refinements requested after an internal audit:

  A. reestimate_cn()       — fix the DEL CN=0 over-call.
       WES read-depth callers (notably ClinCNV here: 150/166 calls = CN0) emit a
       homozygous-deletion CN by default. A true CN0 homozygous deletion CANNOT
       contain heterozygous SNVs and shows near-absent depth (log2 << -1). We
       re-derive integer CN from the depth log2 and apply the het-SNP biological
       constraint (het SNPs inside ⇒ CN ≥ 1).  Reference: ACMG/ClinGen 2020
       §manual review — "欠失領域内のSNVが見かけ上ホモ接合化していないか".

  B. hard-region / single-target down-tier — is_hard_region() + downtier_priority().
       MHC/HLA and other recurrent false-positive ("problematic") regions, and
       single-caller single-target events without dosage/phenotype support, are
       capped at P3 (kept, not dropped) unless they have strong orthogonal-grade
       support (3+ callers AND a type-matched dosage-sensitive gene).
       Reference: Hwang et al. 2026 (problematic-region masking improves all
       callers); Gordeeva et al. 2021 (low inter-tool concordance).

  C. confirmation_method() — per-CNV orthogonal confirmation recommendation
       following the ACMG/ClinGen reporting standard §5 confirmation table.

  D. mappability_flag() — flag low-mapping-quality (MAPQ≈0) regions.
       An internal audit showed most false DEL calls had mean MAPQ < 10
       (median 0.1): reads ARE present but multi-map (repeat/segdup), so the
       MAPQ-filtered read-depth track reads 0 and the caller mis-labels the
       region as a homozygous deletion. These are masked/down-tiered, not
       reported as real CNVs. Reference: ACMG/ClinGen 2020 §6 limits
       ("低mappability、反復配列、偽遺伝子"), Hwang et al. 2026 (problematic
       regions). exclude-but-record: kept in the table, routed to P4.
"""

# MAPQ thresholds for the empirical low-mappability filter
MAPQ_ARTIFACT = 10.0   # < this → unmappable, CNV call not trustworthy
MAPQ_SUSPECT = 30.0    # < this (but >= artifact) → reduced confidence

# ── hg38 recurrent false-positive / hard-to-call regions ────────────────────
# Coordinates are GRCh38. Kept deliberately small + well-justified; an external
# per-lab artifact blacklist (--problematic-bed) is merged on top of these.
HARD_REGIONS = [
    # MHC / HLA — extreme polymorphism + segmental duplication → recurrent FP CNVs
    ('chr6', 28_510_120, 33_480_577, 'MHC'),
    # KIR locus — highly polymorphic, paralogous
    ('chr19', 54_025_000, 55_084_000, 'KIR'),
    # Immunoglobulin heavy/kappa/lambda — V(D)J + paralogy
    ('chr14', 105_550_000, 106_880_000, 'IGH'),
    ('chr2', 88_850_000, 90_240_000, 'IGK'),
    ('chr22', 22_020_000, 22_930_000, 'IGL'),
]


def _to_int(v, default=None):
    try:
        return int(v)
    except (ValueError, TypeError):
        return default


def _to_float(v, default=None):
    try:
        if v == '' or v is None:
            return default
        return float(v)
    except (ValueError, TypeError):
        return default


def _norm_type(svtype):
    t = (svtype or '').upper()
    if t.startswith('DEL') or t == 'LOSS' or t == 'CN_LOSS':
        return 'DEL'
    if t.startswith('DUP') or t == 'GAIN' or t == 'CN_GAIN':
        return 'DUP'
    return t


# ── D. low-mappability flag ─────────────────────────────────────────────────
def mappability_flag(mean_mapq):
    """Classify a CNV region by its mean read mapping quality.
    Returns (flag, is_artifact). mean_mapq is None when unavailable → 'NA'."""
    mq = _to_float(mean_mapq)
    if mq is None:
        return ('NA', False)
    if mq < MAPQ_ARTIFACT:
        return ('low_mappability_artifact', True)
    if mq < MAPQ_SUSPECT:
        return ('low_mappability_suspect', False)
    return ('mappable', False)


def cn_from_copyratio(median_cr, baseline, ploidy=2):
    """Integer copy number from a robust (median) denoised copy-ratio over the
    CNV, normalised to the auto-detected diploid baseline (≈2 in this track).
    Returns int CN, or None if inputs are unusable."""
    cr = _to_float(median_cr)
    base = _to_float(baseline)
    if cr is None or not base:
        return None
    return int(round(cr / base * ploidy))


# ── A. copy-number re-estimation ────────────────────────────────────────────
def reestimate_cn(svtype, raw_cn, log2_str, baf_n, baf_min_het=5,
                  log2_hom_max=-2.0, median_cr=None, baseline=None,
                  ploidy=2):
    """Re-derive integer copy number from depth (log2) + het-SNP evidence.

    A homozygous deletion (CN0) is asserted ONLY when depth is near-absent
    (log2 <= log2_hom_max, i.e. <~25% of diploid) AND no heterozygous SNVs are
    detected inside the CNV (n_het < baf_min_het). Any other called DEL is
    treated as heterozygous (CN1). This corrects callers that default DEL→CN0.

    Returns (cn:int, source:str, zygosity:str).
      source ∈ {caller, log2, log2+BAF, BAF, default}
      zygosity ∈ {hom, het, gain, ''}
    """
    t = _norm_type(svtype)
    raw = _to_int(raw_cn)
    log2 = _to_float(log2_str)
    nhet = _to_int(baf_n, 0) or 0

    # Preferred depth source: robust median copy-ratio normalised to the diploid
    # baseline (the gCNV denoised CR track is ~2-centred). This replaces blind
    # trust in the caller's CN_change (ClinCNV defaults DEL→0).
    cr_cn = cn_from_copyratio(median_cr, baseline, ploidy) if (median_cr is not None and baseline) else None

    if t == 'DEL':
        het_present = nhet >= baf_min_het
        if cr_cn is not None:
            cn = max(0, min(cr_cn, ploidy))
            # ploidy-aware: a loss means cn < expected ploidy (so a normal male
            # chrX at cn=1, ploidy=1 is NOT a deletion → no_loss → refuted).
            if cn >= ploidy:
                zyg = 'no_loss'
            elif cn == 0:
                zyg = 'hom'
            else:
                zyg = 'het'
            if het_present and cn == 0:
                return 1, 'CR+BAF', 'het'
            return cn, 'CR', zyg
        very_low_depth = (log2 is not None and log2 <= log2_hom_max)
        # no usable log2 → fall back to the caller's CN0 claim only if it said 0
        no_log2_hom_claim = (log2 is None and raw == 0)
        het_present = nhet >= baf_min_het

        if het_present:
            # Biological hard constraint: het SNVs remain ⇒ not homozygous.
            return 1, ('log2+BAF' if log2 is not None else 'BAF'), 'het'
        if very_low_depth:
            return 0, 'log2', 'hom'
        if no_log2_hom_claim:
            # caller said CN0, no depth/BAF to refute → keep but flag as caller-only
            return 0, 'caller', 'hom'
        # called deletion with detectable depth and no het SNVs to force het:
        # most consistent with a heterozygous loss.
        return 1, ('log2' if log2 is not None else 'caller'), 'het'

    if t == 'DUP':
        # Depth is the arbiter: a called DUP whose robust median copy ratio is
        # ~2 (cn < 3) has NO actual copy gain — it is a segmentation/single-caller
        # artifact (e.g. whole-chromosome "DUP" with medCR≈2). Flag those so they
        # can be down-tiered. Cap real gains at 12 (constitutional germline);
        # higher medCR is almost always a segdup/satellite artifact bin.
        if cr_cn is not None:
            if cr_cn < 3:
                return max(2, cr_cn), 'CR', 'no_gain_by_depth'
            return min(cr_cn, 12), 'CR', 'gain'
        if raw is not None and raw >= 3:
            return min(raw, 12), 'caller', 'gain'
        return 3, 'default', 'gain'

    return (raw if raw is not None else 2), 'default', ''


# ── B. hard / problematic region detection + priority down-tier ─────────────
def _overlap(a0, a1, b0, b1):
    lo, hi = max(a0, b0), min(a1, b1)
    return max(0, hi - lo)


def is_hard_region(chrom, start, end, extra_intervals=None, min_frac=0.5):
    """Return (bool, label) if the CNV overlaps a built-in hard region or an
    external problematic interval by >= min_frac of the CNV length."""
    s, e = _to_int(start), _to_int(end)
    if s is None or e is None or e <= s:
        return (False, '')
    size = e - s
    regions = list(HARD_REGIONS)
    if extra_intervals:
        for iv in extra_intervals:
            # iv = (chrom, start, end, label?)
            regions.append((iv[0], iv[1], iv[2], iv[3] if len(iv) > 3 else 'blacklist'))
    for rc, rs, re_, label in regions:
        if rc != chrom:
            continue
        ov = _overlap(s, e, rs, re_)
        if ov > 0 and ov >= min_frac * size:
            return (True, label)
    return (False, '')


def downtier_priority(priority, reason, n_callers, ds_hit, hard_label='',
                      n_targets=None, pheno_hit=False, n_pli=0, n_morbid=0,
                      mappability_artifact=False, mean_mapq=None, zygosity=''):
    """Cap an over-confident priority when supporting evidence is weak.

    Rules (only ever LOWER priority, never raise):
      • low-mappability artifact (mean MAPQ < 10): the read-depth track is
        unreliable here (multi-mapping reads), so the call is almost certainly a
        repeat/segdup artifact. Route to P4 (exclude-but-record), regardless of
        ClassifyCNV — it scored the call as if the depth were real.
      • hard region (MHC/IG/KIR/blacklist): cap P1/P2 → P3 unless strong support
        (3+ callers AND type-matched dosage-sensitive gene). Reference Hwang 2026.
      • single-caller single-target with no dosage/pLI/OMIM/phenotype evidence:
        cap P1/P2 → P3 (focal single-exon single-caller calls are FP-prone).
    Returns (priority, reason).
    """
    strong_support = (n_callers >= 3 and ds_hit)
    has_gene_evidence = ds_hit or n_pli > 0 or n_morbid > 0 or pheno_hit

    # 0. Low-mappability artifact: the read-depth signal is unreliable here.
    #    BUT do not dismiss a call overlapping a dosage-sensitive / OMIM-morbid
    #    gene as benign — we cannot assess it by WES read-depth, not that it is
    #    absent. Route those to P3 "INDETERMINATE, needs orthogonal confirm"
    #    (MLPA/CMA); route gene-empty regions to P4.
    if mappability_artifact:
        mq = f'(meanMAPQ={float(mean_mapq):.1f})' if _to_float(mean_mapq) is not None else ''
        if has_gene_evidence:
            return ('P3_VUS',
                    f'{reason}|INDETERMINATE:low_mappability{mq}_disease_gene_needs_orthogonal(MLPA/CMA)')
        return ('P4_LikelyBenign',
                f'{reason}|EXCLUDE:low_mappability_artifact{mq}_unreliable_read_depth')

    # 0b. Depth refutes the call: a DEL with no copy loss, or a DUP with no copy
    #     gain, by the robust median copy ratio → segmentation/single-caller FP.
    if zygosity in ('no_loss', 'no_gain_by_depth'):
        return ('P4_LikelyBenign',
                f'{reason}|EXCLUDE:depth_refutes_call({zygosity})')

    if priority in ('P1_Pathogenic', 'P2_LikelyPathogenic'):
        if hard_label and not strong_support:
            return ('P3_VUS',
                    f'{reason}|down-tier:hard_region({hard_label})_needs_orthogonal_confirm')
        if (n_callers <= 1 and (n_targets is not None and n_targets <= 1)
                and not has_gene_evidence):
            return ('P3_VUS',
                    f'{reason}|down-tier:single_caller_single_target_no_gene_evidence')
    return (priority, reason)


# ── C. orthogonal confirmation recommendation (ACMG/ClinGen §5) ─────────────
def confirmation_method(svtype, size_bp, n_targets=None):
    """Recommend an orthogonal confirmation assay by CNV size / resolution,
    per the ACMG/ClinGen reporting standard confirmation table."""
    size = _to_int(size_bp, 0) or 0
    nt = _to_int(n_targets)
    if size >= 5_000_000:
        return 'CMA/SNP-array or low-pass GS (large/arm-level)'
    if size >= 1_000_000:
        return 'CMA / targeted array'
    if size >= 100_000:
        return 'MLPA / CMA'
    # focal single-/few-exon event
    if nt is not None and nt <= 3:
        return 'MLPA / qPCR / ddPCR (focal, few exons)'
    return 'MLPA / qPCR / ddPCR'


def load_problematic_bed(path):
    """Load an external problematic-region BED → list of (chrom,start,end,label)."""
    intervals = []
    if not path:
        return intervals
    try:
        opener = open
        if path.endswith('.gz'):
            import gzip
            opener = lambda p: gzip.open(p, 'rt')  # noqa: E731
        with opener(path) as fh:
            for ln in fh:
                if ln.startswith('#') or not ln.strip():
                    continue
                p = ln.rstrip('\n').split('\t')
                if len(p) < 3:
                    continue
                c, s, e = p[0], _to_int(p[1]), _to_int(p[2])
                if s is None or e is None:
                    continue
                label = p[3] if len(p) > 3 and p[3] else 'blacklist'
                intervals.append((c, s, e, label))
    except OSError:
        pass
    return intervals


def load_target_qc(path, flag_col='unreliable'):
    """cnv_target_qc.tsv → unreliable ターゲットの (chrom,start,end,reason) リスト。
    reason は multimap/lowcov/unstable のうち True のものを連結（segdup由来ノイズの標識）。"""
    out = []
    if not path:
        return out
    try:
        opener = open
        if path.endswith('.gz'):
            import gzip
            opener = lambda p: gzip.open(p, 'rt')  # noqa: E731
        idx = None
        with opener(path) as fh:
            for ln in fh:
                if not ln.strip():
                    continue
                p = ln.rstrip('\n').split('\t')
                if idx is None:
                    idx = {h: i for i, h in enumerate(p)}
                    continue

                def g(col):
                    return p[idx[col]] if col in idx and idx[col] < len(p) else ''
                if g(flag_col) != 'True':
                    continue
                c, s, e = g('chrom'), _to_int(g('start')), _to_int(g('end'))
                if s is None or e is None:
                    continue
                reasons = [r.replace('flag_', '') for r in
                           ('flag_multimap', 'flag_lowcov', 'flag_unstable') if g(r) == 'True']
                out.append((c, s, e, '+'.join(reasons) or 'unreliable'))
    except OSError:
        pass
    return out


def target_qc_flag(chrom, start, end, qc_intervals, min_frac=0.5):
    """CNV が unreliable ターゲットにどれだけ重なるか。
    Returns (unreliable_frac, flag, reason)。flag=True(既定: 過半が unreliable)なら down-tier 対象。"""
    if not qc_intervals or end <= start:
        return 0.0, False, ''
    total = end - start
    covered = 0
    reasons = set()
    for c, s, e, r in qc_intervals:
        if c != chrom:
            continue
        ov = _overlap(start, end, s, e)
        if ov > 0:
            covered += ov
            reasons.add(r)
    frac = covered / total if total else 0.0
    return frac, (frac >= min_frac), ('+'.join(sorted(reasons)) if reasons else '')
