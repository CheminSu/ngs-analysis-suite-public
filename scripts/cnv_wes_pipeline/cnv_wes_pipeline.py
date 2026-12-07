#!/usr/bin/env python3
"""WES read-depth CNV pipeline: target-level read counts → log2 copy ratio →
segments → copy-number calls → chromosome view.

Germline WES, autosome + chrX + chrY, no tumour-purity correction. Input is an
already-aggregated target-level read-count table (not BAM). The mathematics
follow the specification in README.md exactly.

Pipeline:
    counts → library-size normalization → reference-cohort expected counts →
    log2 ratio → GC (LOWESS) correction → robust z-score → CBS-style
    segmentation → copy-number conversion → quality score + FP filtering →
    chromosome view.
"""
from __future__ import annotations

import argparse
import logging
import math
import os
import json
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

try:
    from statsmodels.nonparametric.smoothers_lowess import lowess as _lowess
except Exception:  # pragma: no cover - statsmodels optional at import time
    _lowess = None

import cnv_annotate

logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')
log = logging.getLogger('cnv_wes')

# ── Constants (thresholds kept here, not hard-coded inside functions) ────────
EPS = 1.0          # log2-ratio pseudo-count
EPS_Z = 1e-6       # z-score denominator guard
MAD_FLOOR = 0.05   # floor on per-target MAD so z-scores don't explode on flat targets
DEL_THRESH = -0.35
DUP_THRESH = 0.25
MIN_TARGETS_SEG = 3
MERGE_MEAN_DIFF = 0.15
SMALL_REF_FALLBACK = 20
MIN_REFERENCE = 3            # below this a sample has no usable reference → loud failure
MIN_SIGNIFICANCE = 4.0       # per-sample-noise-adjusted z below which a DEL/DUP is an artefact

# ── WES read-depth CNV is unstable in repetitive / segdup / polymorphic regions.
# Rajagopalan, Murrell, Luo & Conlin, Genome Medicine 2020 (10.1186/s13073-020-0712-0):
# excluding low-mappability exons before calling removes ~4.5% of exons and the
# bulk of repetitive-region false positives — but ~0.6% of disease-gene exons are
# intractable by short reads, so a blanket filter silently blinds clinically vital
# genes (SMN1/SMN2, HBA1/HBA2, STRC, …). We therefore EXCLUDE-BUT-RECORD (never
# silently drop) and keep a clinical rescue list that is always surfaced for
# orthogonal confirmation (MLPA / array / long-read).
MAPPABILITY_EXCLUDE = 0.9    # exons below this are excluded from primary calling (ExomeDepth-style)
UNINFORMATIVE_DEPTH = 10     # cohort mean depth below which a target's ratio is meaningless
REGION_DOMINANT_FRAC = 0.5   # segment with > this fraction in segdup/polymorphic → HardFail
SINGLE_EXON_MIN_ABS_LOG2 = 0.5   # single-exon calls need a stronger |log2| to be reported at all
# ── 検体レベル QC (2026-09-05, ガイド §5「QC 不適合は陰性に含めない / 不適合なら結果を保留」) ──
# σ = 1.4826·MAD(denoised log2)。良好な検体はおおむね 0.14〜0.17。
SAMPLE_NOISE_WARN = 0.20   # これ以上は候補が膨らむ (表示で警告)
SAMPLE_NOISE_FAIL = 0.25   # これ以上は QC 不適合: High を全て ReviewRequired に降格 (自動採用しない)
MIN_SEX_REFERENCE = 3      # 同性の参照がこれ未満なら chrX/chrY の DEL/DUP は ReviewRequired (参照が成立しない)
# ── 中間値ゲート (2026-09-05): 多ターゲット区間の High は理論値 (CN1: log2 −1 / CN3: +0.58) に近いこと (ガイド §7) ──
# BML 13 検体の High/ReviewRequired 308 件中 218 件が DEL −0.35〜−0.6 / DUP +0.25〜+0.42 の中間値で、BAF 支持 2 件のみ。
# 正体は検体内の捕捉効率のうねり 。他 caller/OFF-PEAK 支持 0。
DEL_HIGH_MAX_LOG2 = -0.6   # DEL を High にする median log2 の上限 (CN ≈ 1.3 以下)
DUP_HIGH_MIN_LOG2 = 0.42   # DUP を High にする median log2 の下限 (CN ≈ 2.7 以上)
INTERMEDIATE_MIN_TARGETS = 3   # 2 ターゲット以下は既に LowConfidence。3 ターゲットの中間値 も自動採用しない

# Clinically important CNV genes that fall in segdup / homologous / pseudogene
# regions and must never become a silent blind spot. Overridable via
# --clinical-rescue-genes (a file of gene symbols, one per line / whitespace).
CLINICAL_CNV_RESCUE_GENES = {
    'SMN1', 'SMN2', 'HBA1', 'HBA2', 'HBA', 'STRC', 'PMS2', 'CYP21A2', 'NEB',
    'GBA', 'GBAP1', 'NCF1', 'CYP2D6', 'OPN1LW', 'OPN1MW', 'SBDS', 'IKBKG',
    'CFC1', 'PKD1', 'TTN', 'F8', 'NPHP1', 'CES1', 'HBB', 'HBD', 'CEL',
}

_CHR_ORDER = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
_CHR_RANK = {c: i for i, c in enumerate(_CHR_ORDER)}

# hg38 pseudo-autosomal regions (chrX coordinates; chrY PARs mirror these).
_PAR_X = [(10001, 2781479), (155701383, 156030895)]
_PAR_Y = [(10001, 2781479), (56887903, 57217415)]


# ════════════════════════════════════════════════════════════════════════════
# I/O
# ════════════════════════════════════════════════════════════════════════════
def _norm_chrom(c: str) -> str:
    """Unify '1' / 'chr1' / 'X' → 'chr1' / 'chrX'."""
    c = str(c).strip()
    if not c.lower().startswith('chr'):
        c = 'chr' + c
    return 'chr' + c[3:].upper() if c[3:].upper() in ('X', 'Y', 'M', 'MT') else c


def load_region_bed(path: Optional[str]) -> Dict[str, List[Tuple[int, int]]]:
    """Load a BED of difficult regions (segdup / polymorphic / low-complexity)
    into {chrom: [(start, end), ...]}. Returns {} when no path is given."""
    regions: Dict[str, List[Tuple[int, int]]] = {}
    if not path:
        return regions
    bed = pd.read_csv(path, sep='\t', header=None, comment='#',
                      usecols=[0, 1, 2], names=['chrom', 'start', 'end'])
    bed['chrom'] = bed['chrom'].map(_norm_chrom)
    for chrom, grp in bed.groupby('chrom'):
        regions[chrom] = sorted((int(s), int(e)) for s, e in zip(grp['start'], grp['end']))
    return regions


def _overlap_fraction(chrom: str, start: int, end: int,
                      regions: Dict[str, List[Tuple[int, int]]]) -> float:
    """Fraction of [start, end) covered by the union of `regions` on `chrom`."""
    span = max(end - start, 1)
    ivs = regions.get(chrom, [])
    covered, prev_e = 0, -1
    for s, e in ivs:
        s2, e2 = max(s, start), min(e, end)
        if e2 <= s2:
            continue
        s2 = max(s2, prev_e)            # avoid double-counting overlapping BED rows
        if e2 > s2:
            covered += e2 - s2
            prev_e = e2
    return min(1.0, covered / span)


def load_rescue_genes(path: Optional[str]) -> "frozenset[str]":
    """Clinical rescue gene symbols: built-in set, optionally extended/overridden
    by a whitespace/newline-delimited file."""
    if not path:
        return frozenset(CLINICAL_CNV_RESCUE_GENES)
    with open(path) as fh:
        extra = {tok.strip().upper() for line in fh for tok in line.split() if tok.strip()}
    return frozenset({g.upper() for g in CLINICAL_CNV_RESCUE_GENES} | extra)


def _gene_tokens(gene_field: str) -> "set[str]":
    """Split a gene annotation ('GENE_chr7_t1', 'SMN1;SMN2', 'HBA1,HBA2') into symbols."""
    if gene_field is None or (isinstance(gene_field, float) and pd.isna(gene_field)):
        return set()
    raw = str(gene_field).replace(',', ';').replace('|', ';').split(';')
    return {g.strip().upper() for g in raw if g.strip()}


def load_inputs(counts: str, target_annotation: str, sample_metadata: str,
                chrom_sizes: str) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Read the four input TSVs, normalise chrom names, validate columns."""
    # sample_id は必ず文字列で読む (検体名 099 が int 99 に化けて出力・照合が壊れる; 2026-09-06)
    cnt = pd.read_csv(counts, sep='\t', dtype={'sample_id': str, 'target_id': str}, low_memory=False)
    ann = pd.read_csv(target_annotation, sep='\t', dtype={'target_id': str})
    meta = pd.read_csv(sample_metadata, sep='\t', dtype={'sample_id': str})
    sizes = pd.read_csv(chrom_sizes, sep='\t')
    for need, df, name in [
        ({'sample_id', 'chrom', 'start', 'end', 'target_id', 'gene', 'raw_count'}, cnt, 'counts'),
        ({'chrom', 'start', 'end', 'target_id', 'gc', 'mappability', 'exon_length'}, ann, 'target_annotation'),
        ({'sample_id', 'batch', 'sex'}, meta, 'sample_metadata'),
        ({'chrom', 'size'}, sizes, 'chrom_sizes'),
    ]:
        missing = need - set(df.columns)
        if missing:
            raise ValueError(f'{name}: missing columns {sorted(missing)}')
    for df in (cnt, ann, sizes):
        df['chrom'] = df['chrom'].map(_norm_chrom)
    cnt['raw_count'] = pd.to_numeric(cnt['raw_count'], errors='coerce').fillna(0.0)
    if 'affected_status' not in meta.columns:
        meta['affected_status'] = 'unknown'
    log.info('Loaded %d count rows, %d targets, %d samples',
             len(cnt), ann['target_id'].nunique(), meta['sample_id'].nunique())
    return cnt, ann, meta, sizes


# ════════════════════════════════════════════════════════════════════════════
# Target QC + weights
# ════════════════════════════════════════════════════════════════════════════
def qc_targets(cnt: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    """Per-target QC: cohort mean depth, CV, weight, and a qc_flag string.

    weight_j = 1 / (1 + cohort_CV_j). qc_flag set when a target is unreliable
    (low depth / mappability / short exon / extreme GC / top-5% CV).
    """
    g = cnt.groupby('target_id')['raw_count']
    stat = pd.DataFrame({'mean_count': g.mean(), 'std_count': g.std(ddof=0)}).reset_index()
    stat['cohort_cv'] = stat['std_count'] / (stat['mean_count'] + EPS_Z)
    cv_p95 = stat['cohort_cv'].quantile(0.95)
    stat['weight'] = 1.0 / (1.0 + stat['cohort_cv'].fillna(0.0))
    tgt = ann.merge(stat, on='target_id', how='right')

    def _flags(r) -> str:
        f = []
        if r['mean_count'] < 20:
            f.append('low_depth')
        if pd.notna(r.get('mappability')) and r['mappability'] < 0.9:
            f.append('low_map')
        if pd.notna(r.get('exon_length')) and r['exon_length'] < 50:
            f.append('short_exon')
        if pd.notna(r.get('gc')) and (r['gc'] < 0.25 or r['gc'] > 0.75):
            f.append('extreme_gc')
        if pd.notna(r['cohort_cv']) and r['cohort_cv'] >= cv_p95:
            f.append('high_cv')
        return '|'.join(f)

    tgt['qc_flag'] = tgt.apply(_flags, axis=1)
    return tgt


# ════════════════════════════════════════════════════════════════════════════
# Normalization
# ════════════════════════════════════════════════════════════════════════════
def normalize_counts(cnt: pd.DataFrame) -> pd.DataFrame:
    """Library-size normalization: n_ij = c_ij / L_i × median_i(L_i)."""
    lib = cnt.groupby('sample_id')['raw_count'].sum().rename('L_i')
    med_L = float(np.median(lib.values)) if len(lib) else 1.0
    cnt = cnt.merge(lib, on='sample_id', how='left')
    cnt['norm_count'] = cnt['raw_count'] / (cnt['L_i'] + EPS_Z) * med_L
    return cnt


def build_reference(meta: pd.DataFrame,
                    panel_ids: "frozenset[str]" = frozenset()) -> Dict[str, List[str]]:
    """Ref(i): same-batch samples minus self (prefer unaffected); fall back to
    all batches when same-batch reference < SMALL_REF_FALLBACK.

    `panel_ids` are external panel-of-normals samples: they are ALWAYS added to
    every query sample's reference (and never become query samples themselves),
    which is what makes singleton / small-cohort runs possible.
    """
    ref: Dict[str, List[str]] = {}
    cohort = meta[~meta['sample_id'].isin(panel_ids)]
    all_ids = meta['sample_id'].tolist()  # includes panel
    panel_list = [p for p in all_ids if p in panel_ids]
    for _, row in cohort.iterrows():
        sid, batch = row['sample_id'], row['batch']
        same = cohort[(cohort['batch'] == batch) & (cohort['sample_id'] != sid)]
        unaff = same[same['affected_status'].astype(str).str.lower().isin(['unaffected', 'control', 'normal'])]
        pool = unaff if len(unaff) >= SMALL_REF_FALLBACK else same
        ids = list(dict.fromkeys(pool['sample_id'].tolist() + panel_list))  # always include panel
        if len(ids) < SMALL_REF_FALLBACK:
            ids = list(dict.fromkeys([s for s in all_ids if s != sid]))  # fall back to whole cohort + panel
        ref[sid] = ids
    return ref


def compute_log2_ratio(cnt: pd.DataFrame, ref: Dict[str, List[str]],
                       meta: Optional[pd.DataFrame] = None,
                       query_ids: Optional["frozenset[str]"] = None) -> pd.DataFrame:
    """Expected count e_ij = median over Ref(i); r_ij = log2((n+ε)/(e+ε));
    robust z computed against the per-target REFERENCE distribution (self
    excluded, sex-matched on sex chromosomes, MAD floored).

    Sex chromosomes use a SEX-MATCHED reference: in a mixed-sex cohort the chrX
    median sits between CN2 (female) and CN1 (male), so a normal male chrX would
    otherwise look like a deletion and a normal female like a duplication.

    `query_ids` are the samples that must have a usable reference; if any of them
    resolves to < MIN_REFERENCE reference samples we raise instead of silently
    emitting all-NaN log2 ratios (the singleton-without-panel failure mode).
    """
    piv = cnt.pivot_table(index='target_id', columns='sample_id',
                          values='norm_count', aggfunc='mean')
    samples = list(piv.columns)
    if query_ids is None:
        query_ids = frozenset(samples)
    sex_map = dict(zip(meta['sample_id'], meta['sex'].astype(str).str.lower())) if meta is not None else {}
    chrom_map = dict(zip(cnt['target_id'], cnt['chrom']))
    sex_targets = {t for t, c in chrom_map.items() if c in ('chrX', 'chrY')}
    sex_idx = piv.index.isin(sex_targets)

    expected, r_cols, z_cols = {}, {}, {}
    for sid in samples:
        ref_ids = [s for s in ref.get(sid, []) if s in piv.columns and s != sid]
        if not ref_ids:
            ref_ids = [s for s in samples if s != sid]
        if sid in query_ids and len(ref_ids) < MIN_REFERENCE:
            raise ValueError(
                f'sample {sid!r}: only {len(ref_ids)} reference sample(s) '
                f'(need ≥{MIN_REFERENCE}). For singletons / tiny cohorts supply a '
                f'panel of normals via --reference-counts and --reference-metadata.')
        same_sex = [s for s in ref_ids if sex_map.get(s) == sex_map.get(sid)] or ref_ids

        # ── expected count: autosome over full ref, sex chroms over sex-matched ref
        e_j = piv[ref_ids].median(axis=1)
        if sex_targets:
            e_sex = piv[same_sex].median(axis=1)
            e_j = e_j.copy()
            e_j[sex_idx] = e_sex[sex_idx]
        expected[sid] = e_j
        r = np.log2((piv[sid] + EPS) / (e_j + EPS))
        r_cols[sid] = r

    r_mat = pd.DataFrame(r_cols)  # index=target_id, cols=sample (incl. panel)
    # ── robust z per target against each sample's OWN reference distribution ──
    for sid in samples:
        ref_ids = [s for s in ref.get(sid, []) if s in r_mat.columns and s != sid] \
            or [s for s in samples if s != sid]
        same_sex = [s for s in ref_ids if sex_map.get(s) == sex_map.get(sid)] or ref_ids
        med_all = r_mat[ref_ids].median(axis=1)
        mad_all = r_mat[ref_ids].sub(med_all, axis=0).abs().median(axis=1).clip(lower=MAD_FLOOR)
        med_sx = r_mat[same_sex].median(axis=1)
        mad_sx = r_mat[same_sex].sub(med_sx, axis=0).abs().median(axis=1).clip(lower=MAD_FLOOR)
        z = (r_mat[sid] - med_all) / (1.4826 * mad_all + EPS_Z)
        if sex_targets:
            z_sx = (r_mat[sid] - med_sx) / (1.4826 * mad_sx + EPS_Z)
            z = z.copy()
            z[sex_idx] = z_sx[sex_idx]
        z_cols[sid] = z
    z_mat = pd.DataFrame(z_cols)

    e_long = pd.DataFrame(expected).reset_index().melt(
        id_vars='target_id', var_name='sample_id', value_name='expected_count')
    r_long = r_mat.reset_index().melt(id_vars='target_id', var_name='sample_id', value_name='log2_ratio_raw')
    z_long = z_mat.reset_index().melt(id_vars='target_id', var_name='sample_id', value_name='z_score')
    out = cnt.merge(e_long, on=['target_id', 'sample_id'], how='left')
    out = out.merge(r_long, on=['target_id', 'sample_id'], how='left')
    out = out.merge(z_long, on=['target_id', 'sample_id'], how='left')
    return out


def gc_correct_log2_ratio(df: pd.DataFrame) -> pd.DataFrame:
    """LOWESS-fit log2_ratio_raw ~ gc per sample; residual = corrected ratio."""
    df['log2_ratio_gc_corrected'] = df['log2_ratio_raw']
    if _lowess is None or 'gc' not in df.columns:
        log.warning('statsmodels LOWESS unavailable — skipping GC correction')
        return df
    for sid, idx in df.groupby('sample_id').groups.items():
        sub = df.loc[idx, ['gc', 'log2_ratio_raw']].dropna()
        if len(sub) < 50 or float(sub['gc'].std()) < 1e-4:
            continue                                  # too few points or constant GC → skip
        try:
            fit = _lowess(sub['log2_ratio_raw'].values, sub['gc'].values,
                          frac=0.3, return_sorted=True)
            pred = np.interp(df.loc[idx, 'gc'].values, fit[:, 0], fit[:, 1])
            df.loc[idx, 'log2_ratio_gc_corrected'] = df.loc[idx, 'log2_ratio_raw'].values - pred
        except Exception as ex:  # pragma: no cover
            log.warning('GC correction failed for %s: %s', sid, ex)
    return df


def svd_denoise(df: pd.DataFrame, k: int = 0, min_var_frac: float = 0.06,
                min_density: float = 0.20, spike_mult: float = 3.0,
                value_col: str = 'log2_ratio_gc_corrected') -> pd.DataFrame:
    """Remove systematic capture/batch bias by stripping the leading SYSTEMATIC
    principal components of the (target × sample) log2 matrix — CoNIFER (Krumm
    et al. Genome Res 2012) / XHMM (Fromer et al. AJHG 2012) denoising, made
    CNV-signal-aware.

    The classic methods assume cohorts large enough that real CNVs are negligible
    in the SVD. In small cohorts a sample-specific CNV can itself dominate a top
    component, so blindly stripping high-variance components destroys true signal.
    We therefore strip a component ONLY when it is BOTH high-variance AND DENSE —
    its sample-loading spreads across many samples (participation ratio PR/n >
    min_density), the signature of shared technical bias. A CNV-carrying component
    is sparse (PR/n ≈ 0) and is kept.

    k>0 forces removal of exactly k leading components (bypasses the density test).
    """
    piv = df.pivot_table(index='target_id', columns='sample_id', values=value_col, aggfunc='mean')
    n = piv.shape[1]
    if n < 6 or piv.shape[0] < 6:
        df['log2_ratio_denoised'] = df[value_col]
        return df
    M = piv.to_numpy(dtype=float)
    col_mean = np.nanmean(M, axis=0)
    M = np.where(np.isnan(M), col_mean, M)          # impute gaps with column mean
    center = M.mean(axis=1, keepdims=True)
    Mc = M - center
    try:
        U, S, Vt = np.linalg.svd(Mc, full_matrices=False)
    except np.linalg.LinAlgError:  # pragma: no cover
        df['log2_ratio_denoised'] = df[value_col]
        return df
    var_frac = (S ** 2) / max(float((S ** 2).sum()), 1e-12)
    noise_floor = float(np.median(var_frac))      # bulk (noise) variance level
    cap = min(len(S) - 1, max(1, n // 3))
    remove = np.zeros(len(S), dtype=bool)
    if k > 0:
        remove[:min(k, len(S) - 1)] = True
    else:
        for i in range(cap):
            v = Vt[i]
            pr = float((v @ v) ** 2 / max(np.sum(v ** 4), 1e-12))   # participation ratio
            dense = (pr / n) > min_density                          # spreads over samples
            spikes = var_frac[i] > max(min_var_frac, spike_mult * noise_floor)  # above noise bulk
            if dense and spikes:
                remove[i] = True
    n_remove = int(remove.sum())
    if n_remove > 0:
        S2 = np.where(remove, 0.0, S)
        Mc_denoised = (U * S2) @ Vt
    else:
        Mc_denoised = Mc
    denoised = pd.DataFrame(Mc_denoised + center, index=piv.index, columns=piv.columns)
    long = denoised.reset_index().melt(id_vars='target_id', var_name='sample_id',
                                       value_name='log2_ratio_denoised')
    log.info('SVD denoise: removed %d dense systematic component(s) from %d×%d log2 matrix',
             n_remove, piv.shape[0], n)
    return df.merge(long, on=['target_id', 'sample_id'], how='left')


# ════════════════════════════════════════════════════════════════════════════
# Sex-aware baseline + segmentation
# ════════════════════════════════════════════════════════════════════════════
def _in_par(chrom: str, start: int, end: int) -> bool:
    regs = _PAR_X if chrom == 'chrX' else (_PAR_Y if chrom == 'chrY' else [])
    mid = (start + end) / 2
    return any(s <= mid <= e for s, e in regs)


def infer_baseline_copy_number(sex: str, chrom: str, start: int, end: int) -> Optional[int]:
    """Baseline diploid CN. None → target should be excluded (e.g. chrY in female)."""
    sex = str(sex).strip().lower()
    if chrom not in ('chrX', 'chrY'):
        return 2
    if chrom == 'chrY':
        return 1 if sex in ('male', 'm') else None
    # chrX
    if sex in ('female', 'f'):
        return 2
    return 2 if _in_par(chrom, start, end) else 1  # male: PAR=2, non-PAR=1


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    """Lower weighted median; falls back to the plain median if weights sum ≤ 0."""
    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    if v.size == 0:
        return float('nan')
    order = np.argsort(v)
    v, w = v[order], w[order]
    cw = np.cumsum(w)
    if cw[-1] <= 0:
        return float(np.median(v))
    return float(v[np.searchsorted(cw, cw[-1] / 2.0)])


def _cbs_split(values: np.ndarray, threshold: float, min_seg: int) -> List[int]:
    """Recursive CBS-style binary split. Returns sorted breakpoints (indices
    where a new segment starts)."""
    n = len(values)
    breaks: List[int] = []

    def rec(a: int, b: int) -> None:
        if b - a < 2 * min_seg:
            return
        best_t, best_T = -1, 0.0
        for t in range(a + min_seg, b - min_seg + 1):
            left, right = values[a:t], values[t:b]
            ml, mr = left.mean(), right.mean()
            vl, vr = left.var(ddof=0), right.var(ddof=0)
            T = abs(ml - mr) / math.sqrt(vl / len(left) + vr / len(right) + EPS_Z)
            if T > best_T:
                best_T, best_t = T, t
        if best_t > 0 and best_T >= threshold:
            breaks.append(best_t)
            rec(a, best_t)
            rec(best_t, b)

    rec(0, n)
    return sorted(breaks)


def _prefilter_segmentation_targets(
        df: pd.DataFrame, meta: pd.DataFrame,
        mappability_thresh: float = MAPPABILITY_EXCLUDE,
        segdup: Optional[Dict[str, List[Tuple[int, int]]]] = None,
        rescue_genes: "frozenset[str]" = frozenset(),
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Split targets into (kept_for_segmentation, excluded) WITHOUT silently
    dropping anything. Excluded targets carry `exclusion_reason` and a
    `clinical_rescue` flag so the run can emit an explicit blind-spot report.

    Following Rajagopalan et al. (Genome Med 2020), low-mappability /
    segmental-duplication exons are excluded from primary calling to suppress
    repetitive-region false positives; but every exclusion is recorded, and
    clinical rescue genes are routed to a separate ReviewRequired assessment
    rather than becoming an invisible blind spot."""
    sex_map = dict(zip(meta['sample_id'], meta['sex']))
    segdup = segdup or {}
    reason = pd.Series('', index=df.index, dtype=object)

    if 'mappability' in df.columns:
        m = df['mappability'] < mappability_thresh
        reason[m] = reason[m].str.cat(['low_mappability'] * int(m.sum()), sep='|').str.lstrip('|')
    if 'mean_count' in df.columns:
        d = df['mean_count'] < UNINFORMATIVE_DEPTH
        reason[d] = reason[d].apply(lambda s: (s + '|uninformative_depth').lstrip('|'))
    if segdup:
        sd = df.apply(lambda r: _overlap_fraction(r['chrom'], int(r['start']), int(r['end']),
                                                  segdup) >= 0.5, axis=1)
        reason[sd] = reason[sd].apply(lambda s: (s + '|segdup').lstrip('|'))
    # sex-chromosome baseline == None (female chrY) → exclude
    sx = df['chrom'].isin(('chrX', 'chrY'))
    if sx.any():
        base = df[sx].apply(
            lambda r: infer_baseline_copy_number(sex_map.get(r['sample_id'], 'unknown'),
                                                 r['chrom'], r['start'], r['end']), axis=1)
        nan_idx = base.index[base.isna()]
        reason[nan_idx] = reason[nan_idx].apply(lambda s: (s + '|baseline_excluded').lstrip('|'))

    excluded_mask = reason.astype(bool)
    excluded = df[excluded_mask].copy()
    if not excluded.empty:
        excluded['exclusion_reason'] = reason[excluded_mask]
        excluded['clinical_rescue'] = excluded['gene'].apply(
            lambda g: bool(_gene_tokens(g) & set(rescue_genes)))
        n_resc = int(excluded['clinical_rescue'].sum())
        log.info('Segmentation pre-filter: excluded %d/%d targets (%d in clinical rescue genes → '
                 'ReviewRequired, orthogonal confirmation advised)',
                 len(excluded), len(df), n_resc)
    return df[~excluded_mask], excluded


def segment_log2_ratios(df: pd.DataFrame, meta: pd.DataFrame,
                        split_threshold: float = 3.0) -> pd.DataFrame:
    """Per (sample, chrom): order targets, CBS-split, merge adjacent segments
    whose mean differs by < MERGE_MEAN_DIFF. Segment-level log2 statistics are
    weighted by per-target weight = 1/(1+CV). Expects `df` to be already
    pre-filtered by _prefilter_segmentation_targets()."""
    sex_map = dict(zip(meta['sample_id'], meta['sex']))
    rows = []
    val_col = 'log2_ratio_denoised' if 'log2_ratio_denoised' in df.columns else 'log2_ratio_gc_corrected'
    has_w = 'weight' in df.columns
    for (sid, chrom), grp in df.groupby(['sample_id', 'chrom']):
        grp = grp.sort_values('start').reset_index(drop=True)
        vals = grp[val_col].fillna(0.0).to_numpy()
        wts = grp['weight'].fillna(0.0).to_numpy() if has_w else np.ones(len(vals))
        if len(vals) < MIN_TARGETS_SEG:
            continue
        breaks = _cbs_split(vals, split_threshold, MIN_TARGETS_SEG)
        bounds = [0] + breaks + [len(vals)]
        segs = [(bounds[i], bounds[i + 1]) for i in range(len(bounds) - 1)]
        # merge adjacent with close means
        merged: List[Tuple[int, int]] = []
        for a, b in segs:
            if merged and abs(vals[merged[-1][0]:merged[-1][1]].mean() - vals[a:b].mean()) < MERGE_MEAN_DIFF:
                merged[-1] = (merged[-1][0], b)
            else:
                merged.append((a, b))
        for a, b in merged:
            sub = grp.iloc[a:b]
            sv, sw = vals[a:b], wts[a:b]
            wsum = float(sw.sum())
            wmean = float(np.average(sv, weights=sw)) if wsum > 0 else float(np.mean(sv))
            wmed = _weighted_median(sv, sw)
            rows.append({
                'sample_id': sid, 'chrom': chrom,
                'start': int(sub['start'].min()), 'end': int(sub['end'].max()),
                'gene_list': ';'.join(sorted({str(x) for x in sub['gene'] if pd.notna(x)})),
                'n_targets': int(b - a),
                'mean_log2_ratio': wmean,
                'median_log2_ratio': wmed,
                'mad_log2_ratio': float(np.median(np.abs(sv - wmed))),
                'sex': sex_map.get(sid, 'unknown'),
                # QC fractions over the segment's targets
                'low_map_frac': float((sub['mappability'] < 0.9).mean()) if 'mappability' in sub else 0.0,
                'low_depth_frac': float((sub['mean_count'] < 20).mean()) if 'mean_count' in sub else 0.0,
                'high_cv_frac': float(sub['qc_flag'].astype(str).str.contains('high_cv').mean()),
                'mean_weight': float(sub['weight'].mean()) if 'weight' in sub else 1.0,
            })
    return pd.DataFrame(rows)


def assess_rescue_genes(excluded: pd.DataFrame, meta: pd.DataFrame,
                        rescue_genes: "frozenset[str]") -> pd.DataFrame:
    """Targeted, separate assessment of clinical rescue genes whose exons were
    excluded from primary segmentation. These NEVER reach 'High'; they are
    surfaced as ReviewRequired with needs_orthogonal_confirmation so a known
    blind-spot gene (SMN1, HBA1, STRC, …) is visible rather than silently lost."""
    cols = ['sample_id', 'chrom', 'start', 'end', 'gene_list', 'n_targets',
            'mean_log2_ratio', 'median_log2_ratio', 'mad_log2_ratio', 'sex',
            'low_map_frac', 'low_depth_frac', 'high_cv_frac', 'mean_weight', 'forced_review']
    if excluded is None or excluded.empty or 'clinical_rescue' not in excluded.columns:
        return pd.DataFrame(columns=cols)
    sex_map = dict(zip(meta['sample_id'], meta['sex']))
    val_col = 'log2_ratio_gc_corrected' if 'log2_ratio_gc_corrected' in excluded else 'log2_ratio_raw'
    resc = excluded[excluded['clinical_rescue']].copy()
    rows = []
    for sid, sub in resc.groupby('sample_id'):
        # one row per rescue gene symbol present in this sample's excluded targets
        sub = sub.assign(_genes=sub['gene'].apply(lambda g: _gene_tokens(g) & set(rescue_genes)))
        gene_set = set().union(*sub['_genes']) if len(sub) else set()
        for gene in sorted(gene_set):
            g = sub[sub['_genes'].apply(lambda s: gene in s)]
            sv = g[val_col].fillna(0.0).to_numpy()
            if sv.size == 0:
                continue
            med = float(np.median(sv))
            rows.append({
                'sample_id': sid, 'chrom': g['chrom'].iloc[0],
                'start': int(g['start'].min()), 'end': int(g['end'].max()),
                'gene_list': gene, 'n_targets': int(len(g)),
                'mean_log2_ratio': float(np.mean(sv)), 'median_log2_ratio': med,
                'mad_log2_ratio': float(np.median(np.abs(sv - med))),
                'sex': sex_map.get(sid, 'unknown'),
                'low_map_frac': float((g['mappability'] < 0.9).mean()) if 'mappability' in g else 1.0,
                'low_depth_frac': float((g['mean_count'] < 20).mean()) if 'mean_count' in g else 0.0,
                'high_cv_frac': float(g['qc_flag'].astype(str).str.contains('high_cv').mean()) if 'qc_flag' in g else 0.0,
                'mean_weight': float(g['weight'].mean()) if 'weight' in g else 1.0,
                'forced_review': True,
            })
    return pd.DataFrame(rows, columns=cols)


def annotate_segment_regions(seg: pd.DataFrame,
                             segdup: Dict[str, List[Tuple[int, int]]],
                             polymorphic: Dict[str, List[Tuple[int, int]]],
                             rescue_genes: "frozenset[str]") -> pd.DataFrame:
    """Add segdup_frac / polymorphic_frac / clinical_rescue per segment."""
    if seg.empty:
        for c in ('segdup_frac', 'polymorphic_frac', 'clinical_rescue'):
            seg[c] = [] if c != 'clinical_rescue' else []
        return seg
    seg = seg.copy()
    seg['segdup_frac'] = seg.apply(
        lambda r: _overlap_fraction(r['chrom'], int(r['start']), int(r['end']), segdup), axis=1)
    seg['polymorphic_frac'] = seg.apply(
        lambda r: _overlap_fraction(r['chrom'], int(r['start']), int(r['end']), polymorphic), axis=1)
    seg['clinical_rescue'] = seg['gene_list'].apply(
        lambda g: bool(_gene_tokens(g) & set(rescue_genes)))
    return seg


# ════════════════════════════════════════════════════════════════════════════
# CNV calling + scoring + filters
# ════════════════════════════════════════════════════════════════════════════
def call_cnvs(seg: pd.DataFrame) -> pd.DataFrame:
    """Assign cnv_type and copy number using the per-segment baseline CN."""
    def _row(r):
        base = infer_baseline_copy_number(r['sex'], r['chrom'], r['start'], r['end'])
        if base is None:
            return pd.Series({'cn_continuous': np.nan, 'cn_integer': np.nan, 'cnv_type': 'EXCLUDED'})
        cn_c = base * (2.0 ** r['median_log2_ratio'])
        cn_i = max(0, int(round(cn_c)))
        m = r['median_log2_ratio']
        t = 'DEL' if m <= DEL_THRESH else 'DUP' if m >= DUP_THRESH else 'NEUTRAL'
        # keep cn_integer consistent with the called type so we never emit
        # "DEL, CN=baseline" or "DUP, CN=baseline" near the log2 thresholds
        if t == 'DEL':
            cn_i = min(cn_i, base - 1)
        elif t == 'DUP':
            cn_i = max(cn_i, base + 1)
        else:
            cn_i = base
        cn_i = max(0, cn_i)
        return pd.Series({'cn_continuous': round(cn_c, 3), 'cn_integer': cn_i, 'cnv_type': t})

    seg = pd.concat([seg, seg.apply(_row, axis=1)], axis=1)
    return seg


def _batch_recurrence(seg: pd.DataFrame, meta: pd.DataFrame) -> pd.Series:
    """Fraction of same-batch samples carrying an overlapping (≥50%) same-type CNV."""
    batch_map = dict(zip(meta['sample_id'], meta['batch']))
    batch_samples = meta.groupby('batch')['sample_id'].apply(set).to_dict()
    seg = seg.copy()
    seg['_batch'] = seg['sample_id'].map(batch_map)
    rec = []
    for _, r in seg.iterrows():
        if r['cnv_type'] not in ('DEL', 'DUP'):
            rec.append(0.0)
            continue
        peers = batch_samples.get(r['_batch'], set())
        n_peers = max(len(peers) - 1, 1)
        carriers = 0
        cand = seg[(seg['_batch'] == r['_batch']) & (seg['chrom'] == r['chrom']) &
                   (seg['cnv_type'] == r['cnv_type']) & (seg['sample_id'] != r['sample_id'])]
        seen = set()
        for _, c in cand.iterrows():
            ov = min(r['end'], c['end']) - max(r['start'], c['start'])
            if ov <= 0:
                continue
            if ov / max(r['end'] - r['start'], 1) >= 0.5 and ov / max(c['end'] - c['start'], 1) >= 0.5:
                seen.add(c['sample_id'])
        carriers = len(seen)
        rec.append(carriers / n_peers)
    return pd.Series(rec, index=seg.index)


def _sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, x))))


def score_segments(seg: pd.DataFrame, meta: pd.DataFrame,
                   min_significance: float = MIN_SIGNIFICANCE) -> pd.DataFrame:
    """quality_score (0-100) + confidence + filter_reason + region flags +
    needs_orthogonal_confirmation.

    Confidence ladder (most→least severe):
      ReviewRequired — clinical rescue gene or forced rescue assessment: never
                       auto-trusted, always flagged for orthogonal confirmation.
      HardFail       — repetitive/segdup/polymorphic-dominated or recurrent
                       artefact (Rajagopalan 2020: most FP live here).
      LowConfidence  — single-exon / noisy / partially difficult.
      High           — clean, tractable region.
    """
    out_cols = ['batch_recurrence', 'quality_score', 'confidence',
                'filter_reason', 'needs_orthogonal_confirmation', 'region_flags']
    if seg.empty:
        for c in out_cols:
            seg[c] = []
        return seg
    seg = seg.copy()
    for c in ('segdup_frac', 'polymorphic_frac'):
        if c not in seg.columns:
            seg[c] = 0.0
    for c in ('clinical_rescue', 'forced_review'):
        if c not in seg.columns:
            seg[c] = False
        seg[c] = seg[c].where(seg[c].notna(), False).astype(bool)
    for c in ('segdup_frac', 'polymorphic_frac'):
        seg[c] = pd.to_numeric(seg[c], errors='coerce').fillna(0.0)
    seg['batch_recurrence'] = _batch_recurrence(seg, meta)
    if 'sample_noise' not in seg.columns:
        seg['sample_noise'] = np.nan
    if 'n_ref_same_sex' not in seg.columns:
        seg['n_ref_same_sex'] = 99

    def _signif(r) -> float:
        """Per-sample-noise-adjusted z of the segment shift: |Δlog2|·√n / σ_sample.
        Noisy samples raise σ → weak calls fail to reach significance (FP control)."""
        sn = r.get('sample_noise')
        if sn is None or pd.isna(sn) or sn <= 0:
            sn = max(float(r.get('mad_log2_ratio', 0) or 0) * 1.4826, 0.05)
        return abs(r['median_log2_ratio']) * math.sqrt(max(int(r['n_targets']), 1)) / sn

    seg['significance'] = seg.apply(_signif, axis=1)

    def _score(r) -> float:
        x = (1.5 * abs(r['median_log2_ratio'])
             + 0.3 * math.log1p(r['n_targets'])
             - 2.0 * r['mad_log2_ratio']
             - 1.5 * r['low_map_frac']
             - 1.5 * r['low_depth_frac']
             - 1.5 * float(r['segdup_frac'])
             - 1.0 * float(r['polymorphic_frac'])
             - 2.0 * r['batch_recurrence'])
        return round(100.0 * _sigmoid(x), 1)

    def _region_flags(r) -> str:
        f = []
        if float(r['segdup_frac']) >= REGION_DOMINANT_FRAC:
            f.append('segdup')
        if float(r['polymorphic_frac']) >= REGION_DOMINANT_FRAC:
            f.append('polymorphic_CNV')
        if r['low_map_frac'] > 0.3:
            f.append('low_mappability')
        if bool(r['clinical_rescue']):
            f.append('clinical_rescue_gene')
        if int(r['n_targets']) == 1:
            f.append('single_exon')
        return '|'.join(f)

    def _conf(r):
        is_cnv = r.get('cnv_type') in ('DEL', 'DUP')
        rescue = bool(r['clinical_rescue']) or bool(r['forced_review'])
        dominant = (float(r['segdup_frac']) >= REGION_DOMINANT_FRAC or
                    float(r['polymorphic_frac']) >= REGION_DOMINANT_FRAC)
        single = int(r['n_targets']) == 1
        # 1) rescue genes are never auto-trusted
        if is_cnv and rescue:
            why = 'forced_review' if r['forced_review'] else 'clinical_rescue_gene'
            return 'ReviewRequired', why + '|orthogonal_confirmation_advised', True
        # 2) repetitive/segdup/polymorphic-dominated or recurrent → HardFail
        hard = []
        if dominant:
            hard.append('segdup_or_polymorphic>0.5')
        if r['batch_recurrence'] > 0.2:
            hard.append('batch_recurrence>0.2')
        if r['low_map_frac'] > 0.5:
            hard.append('low_map>0.5')
        if is_cnv and single and abs(r['median_log2_ratio']) < SINGLE_EXON_MIN_ABS_LOG2:
            hard.append('weak_single_exon')
        if is_cnv and float(r.get('significance', 99)) < min_significance:
            hard.append('low_significance')           # noise-adjusted z below cutoff
        if hard:
            return 'HardFail', '|'.join(hard), is_cnv
        # 2b) 性染色体の同性参照数 (MIN_SEX_REFERENCE 未満なら参照が成立しない; 2026-09-05)
        #     例: 女性検体 × PoN 女性 1 検体 → chrX 全域が +0.1〜0.7 に浮き、chrX DUP が多数 High になることがある
        _sex_weak = ''
        if is_cnv and str(r.get('chrom', '')) in ('chrX', 'chrY'):
            try:
                _nss = int(r.get('n_ref_same_sex', 99))
            except (TypeError, ValueError):
                _nss = 99
            if _nss < MIN_SEX_REFERENCE:
                _sex_weak = f'sex_reference<{MIN_SEX_REFERENCE}(n={_nss})'
        # 3) LowConfidence flags
        low = []
        if r['n_targets'] < 3:
            low.append('n_targets<3')
        if r['mad_log2_ratio'] > 0.25:
            low.append('mad>0.25')
        if r['low_map_frac'] > 0.3:
            low.append('low_map>0.3')
        if r['low_depth_frac'] > 0.3:
            low.append('low_depth>0.3')
        if r['high_cv_frac'] > 0.4:
            low.append('high_cv>0.4')
        if r['batch_recurrence'] > 0.1:
            low.append('batch_recurrence>0.1')
        if single:
            low.append('single_exon')
        if low:
            return 'LowConfidence', '|'.join(low + ([_sex_weak] if _sex_weak else [])), (is_cnv and single)
        if _sex_weak:   # High 相当だが同性参照が不足 → 自動採用せず ReviewRequired
            return 'ReviewRequired', _sex_weak + '|orthogonal_confirmation_advised', True
        return 'High', 'PASS', False

    seg['quality_score'] = seg.apply(_score, axis=1)
    seg['region_flags'] = seg.apply(_region_flags, axis=1)
    conf = seg.apply(lambda r: pd.Series(_conf(r),
                     index=['confidence', 'filter_reason', 'needs_orthogonal_confirmation']), axis=1)
    seg = pd.concat([seg, conf], axis=1)
    return seg


# ════════════════════════════════════════════════════════════════════════════
# Plot
# ════════════════════════════════════════════════════════════════════════════
def _cumulative_offsets(sizes: pd.DataFrame) -> Tuple[Dict[str, int], int]:
    off, cum = {}, 0
    for c in _CHR_ORDER:
        row = sizes[sizes['chrom'] == c]
        if row.empty:
            continue
        off[c] = cum
        cum += int(row['size'].iloc[0])
    return off, cum


_DEL_COL, _DUP_COL = '#2166ac', '#b2182b'
_CONF_STYLE = {                                   # confidence → (linestyle, alpha, lw)
    'High':           ('-',  1.00, 3.2),
    'ReviewRequired': (':',  0.95, 3.0),
    'LowConfidence':  ('--', 0.80, 2.4),
    'HardFail':       ('--', 0.45, 1.8),
}


def plot_chromosome_view(bins: pd.DataFrame, seg: pd.DataFrame, sizes: pd.DataFrame,
                         sample_id: str, out_prefix: str,
                         baf: Optional[pd.DataFrame] = None) -> Optional[str]:
    """Publication-grade genome-wide CNV view (VizCNV-style): denoised log2-ratio
    scatter shaded by chromosome, segment calls coloured DEL/DUP and styled by
    confidence with gene/ACMG callouts, plus an optional B-allele-frequency panel
    revealing allelic imbalance / LOH under each call."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
    except Exception:  # pragma: no cover
        log.warning('matplotlib unavailable — skipping plot')
        return None
    off, total = _cumulative_offsets(sizes)
    b = bins[bins['sample_id'] == sample_id]
    s = seg[seg['sample_id'] == sample_id]
    val_col = 'log2_ratio_denoised' if 'log2_ratio_denoised' in b.columns else 'log2_ratio_gc_corrected'
    has_baf = baf is not None and not baf.empty and (baf['sample_id'] == sample_id).any()

    fig = plt.figure(figsize=(16, 6.2 if has_baf else 4.8))
    gs = fig.add_gridspec(2 if has_baf else 1, 1,
                          height_ratios=[3, 1] if has_baf else [1], hspace=0.08)
    ax = fig.add_subplot(gs[0])

    # chromosome bands + bottom labels
    for i, c in enumerate(_CHR_ORDER):
        if c not in off:
            continue
        size = int(sizes[sizes['chrom'] == c]['size'].iloc[0])
        ax.axvspan(off[c], off[c] + size, color='#eef2f6' if i % 2 else '#f8fafb', zorder=0)
        ax.text(off[c] + size / 2, -3.45, c.replace('chr', ''), fontsize=6.5,
                ha='center', va='top', color='#566573')

    # bins coloured by alternating chromosome shade (denoised log2)
    for i, c in enumerate(_CHR_ORDER):
        bc = b[b['chrom'] == c]
        if bc.empty:
            continue
        x = off[c] + (bc['start'] + bc['end']) / 2
        y = bc[val_col].clip(-3, 3)
        ax.scatter(x, y, s=4, c='#46627f' if i % 2 else '#7d93a8', alpha=0.40,
                   linewidths=0, zorder=1)

    # segment calls
    for _, r in s.iterrows():
        if r['chrom'] not in off or r['cnv_type'] not in ('DEL', 'DUP'):
            continue
        x0, x1 = off[r['chrom']] + r['start'], off[r['chrom']] + r['end']
        col = _DEL_COL if r['cnv_type'] == 'DEL' else _DUP_COL
        ls, alpha, lw = _CONF_STYLE.get(str(r.get('confidence')), ('-', 0.9, 2.6))
        y = float(r['median_log2_ratio'])
        ax.plot([x0, x1], [y, y], color=col, lw=lw, ls=ls, alpha=alpha,
                solid_capstyle='round', zorder=4)
        # callout for trustworthy / flagged calls
        if str(r.get('confidence')) in ('High', 'ReviewRequired'):
            tag = str(r.get('acmg_cnv_class', '') or '')
            if tag in ('', 'VUS', 'nan'):
                tag = str(r.get('dosage_genes') or '').split(';')[0] or \
                    str(r.get('gene_list') or '').split(';')[0][:10]
            cn = r.get('cn_integer')
            lab = f"{r['cnv_type']}{'·CN%d' % int(cn) if pd.notna(cn) else ''}" + (f"\n{tag}" if tag and tag != 'nan' else '')
            ax.annotate(lab, ((x0 + x1) / 2, y), textcoords='offset points',
                        xytext=(0, 11 if r['cnv_type'] == 'DUP' else -16),
                        ha='center', fontsize=6.0, color=col, fontweight='bold',
                        zorder=5)

    ax.axhline(0, color='#7f8c8d', lw=0.7, zorder=2)
    ax.axhline(DEL_THRESH, color=_DEL_COL, lw=0.6, ls=':', alpha=0.7, zorder=2)
    ax.axhline(DUP_THRESH, color=_DUP_COL, lw=0.6, ls=':', alpha=0.7, zorder=2)
    ax.set_ylim(-3.6, 3); ax.set_xlim(0, total)
    ax.set_xticks([]); ax.set_ylabel('log2 copy ratio', fontsize=9)
    for sp in ('top', 'right', 'bottom'):
        ax.spines[sp].set_visible(False)
    n_del = int((s['cnv_type'] == 'DEL').sum()); n_dup = int((s['cnv_type'] == 'DUP').sum())
    ax.set_title(f'{sample_id} — WES read-depth CNV  ({n_del} DEL · {n_dup} DUP'
                 + (', BAF-aware' if has_baf else '') + ')', fontsize=11, fontweight='bold')
    legend = [Line2D([0], [0], color=_DEL_COL, lw=3, label='deletion'),
              Line2D([0], [0], color=_DUP_COL, lw=3, label='duplication'),
              Line2D([0], [0], color='#555', lw=2.6, ls='-', label='High'),
              Line2D([0], [0], color='#555', lw=2.4, ls=':', label='ReviewRequired'),
              Line2D([0], [0], color='#555', lw=2.2, ls='--', label='Low/HardFail')]
    ax.legend(handles=legend, ncol=5, fontsize=7, loc='upper right',
              frameon=False, handlelength=1.6)

    # ── BAF panel ──
    if has_baf:
        axb = fig.add_subplot(gs[1], sharex=ax)
        bb = baf[baf['sample_id'] == sample_id]
        for i, c in enumerate(_CHR_ORDER):
            if c not in off:
                continue
            size = int(sizes[sizes['chrom'] == c]['size'].iloc[0])
            axb.axvspan(off[c], off[c] + size, color='#eef2f6' if i % 2 else '#f8fafb', zorder=0)
            bc = bb[bb['chrom'] == c]
            if not bc.empty:
                axb.scatter(off[c] + bc['pos'], bc['baf'], s=3, c='#566573',
                            alpha=0.35, linewidths=0, zorder=1)
        for _, r in s.iterrows():            # shade CNV segments under BAF
            if r['chrom'] in off and r['cnv_type'] in ('DEL', 'DUP'):
                col = _DEL_COL if r['cnv_type'] == 'DEL' else _DUP_COL
                axb.axvspan(off[r['chrom']] + r['start'], off[r['chrom']] + r['end'],
                            color=col, alpha=0.12, zorder=0)
        axb.axhline(0.5, color='#7f8c8d', lw=0.6)
        axb.set_ylim(0, 1); axb.set_ylabel('BAF', fontsize=9)
        axb.set_xticks([])
        for sp in ('top', 'right', 'bottom'):
            axb.spines[sp].set_visible(False)

    png = f'{out_prefix}.chromosome_view.png'
    fig.savefig(png, dpi=200, bbox_inches='tight')
    fig.savefig(f'{out_prefix}.chromosome_view.pdf', bbox_inches='tight')
    plt.close(fig)
    return png


# ════════════════════════════════════════════════════════════════════════════
# Driver
# ════════════════════════════════════════════════════════════════════════════
def _load_panel(reference_counts: Optional[str], reference_metadata: Optional[str],
                cnt_cols: List[str]) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame], "frozenset[str]"]:
    """Load an external panel-of-normals (counts + metadata) for singleton runs."""
    if not reference_counts or not reference_metadata:
        return None, None, frozenset()
    pcnt = pd.read_csv(reference_counts, sep='\t', dtype={'sample_id': str, 'target_id': str}, low_memory=False)
    pmeta = pd.read_csv(reference_metadata, sep='\t', dtype={'sample_id': str})
    miss_c = {'sample_id', 'chrom', 'start', 'end', 'target_id', 'raw_count'} - set(pcnt.columns)
    miss_m = {'sample_id', 'sex'} - set(pmeta.columns)
    if miss_c:
        raise ValueError(f'reference_counts: missing columns {sorted(miss_c)}')
    if miss_m:
        raise ValueError(f'reference_metadata: missing columns {sorted(miss_m)}')
    pcnt['chrom'] = pcnt['chrom'].map(_norm_chrom)
    if 'gene' not in pcnt.columns:
        pcnt['gene'] = '.'
    pcnt['raw_count'] = pd.to_numeric(pcnt['raw_count'], errors='coerce').fillna(0.0)
    if 'batch' not in pmeta.columns:
        pmeta['batch'] = '__PANEL__'
    if 'affected_status' not in pmeta.columns:
        pmeta['affected_status'] = 'control'
    panel_ids = frozenset(pmeta['sample_id'].astype(str))
    log.info('Loaded reference panel: %d normal samples', len(panel_ids))
    return pcnt[[c for c in cnt_cols if c in pcnt.columns]], pmeta, panel_ids


def apply_intermediate_cn_gate(seg: pd.DataFrame) -> pd.DataFrame:
    """多ターゲット (>= INTERMEDIATE_MIN_TARGETS) の High DEL/DUP で median log2 が理論値から遠い「中間値」を自動採用しない。
    BAF が支持 (DUP_supported / DEL_supported) → ReviewRequired (モザイク疑い)。支持なし → LowConfidence。
    ReviewRequired のものは理由に intermediate_cn を追記するだけ (レビュー対象のまま)。"""
    if seg.empty or 'median_log2_ratio' not in seg.columns:
        return seg
    seg = seg.copy()
    l2 = pd.to_numeric(seg['median_log2_ratio'], errors='coerce')
    nt = pd.to_numeric(seg.get('n_targets', 0), errors='coerce').fillna(0)
    mid = (((seg['cnv_type'] == 'DEL') & (l2 > DEL_HIGH_MAX_LOG2)) | ((seg['cnv_type'] == 'DUP') & (l2 < DUP_HIGH_MIN_LOG2))) & (nt >= INTERMEDIATE_MIN_TARGETS)
    tag = 'intermediate_cn(log2=' + l2.round(2).astype(str) + ';mosaic_or_normalization_wave)'
    baf_ok = seg['baf_supports_cnv'].astype(str).str.lower().eq('true') if 'baf_supports_cnv' in seg.columns else pd.Series(False, index=seg.index)
    hi = mid & (seg['confidence'] == 'High')
    to_rr = hi & baf_ok
    to_lc = hi & ~baf_ok
    seg.loc[to_rr, 'confidence'] = 'ReviewRequired'
    seg.loc[to_rr, 'filter_reason'] = tag[to_rr] + '|baf_supported(mosaic?)|orthogonal_confirmation_advised'
    seg.loc[to_lc, 'confidence'] = 'LowConfidence'
    seg.loc[to_lc, 'filter_reason'] = tag[to_lc]
    rr = mid & (seg['confidence'] == 'ReviewRequired') & ~to_rr
    seg.loc[rr, 'filter_reason'] = seg.loc[rr, 'filter_reason'].astype(str) + '|' + tag[rr]
    if 'needs_orthogonal_confirmation' in seg.columns:
        seg.loc[to_rr, 'needs_orthogonal_confirmation'] = True
    if hi.any():
        print(f'[INFO] intermediate-CN gate: High → ReviewRequired {int(to_rr.sum())} (BAF 支持) / LowConfidence {int(to_lc.sum())} '
              f'(DEL log2 > {DEL_HIGH_MAX_LOG2} or DUP log2 < {DUP_HIGH_MIN_LOG2}, n_targets >= {INTERMEDIATE_MIN_TARGETS})')
    return seg


def apply_sample_qc(seg: pd.DataFrame, noise_map: Dict[str, float],
                    warn: float = SAMPLE_NOISE_WARN, fail: float = SAMPLE_NOISE_FAIL) -> pd.DataFrame:
    """検体レベル QC (ガイド §5): σ >= fail → QC_FAIL: High を全て ReviewRequired に降格 (候補は残すが自動採用しない)。
    warn <= σ < fail → WARN (表示のみ)。列 sample_qc に状態を書く。"""
    if seg.empty:
        return seg

    def _status(sid):
        v = noise_map.get(sid, np.nan)
        if v is None or v != v:
            return 'NA'
        return (f'FAIL(noise={v:.3f})' if v >= fail else f'WARN(noise={v:.3f})' if v >= warn else f'OK(noise={v:.3f})')
    seg = seg.copy()
    seg['sample_qc'] = seg['sample_id'].map(_status)
    m = seg['sample_qc'].astype(str).str.startswith('FAIL') & (seg['confidence'] == 'High') & seg['cnv_type'].isin(['DEL', 'DUP'])
    if m.any():
        seg.loc[m, 'confidence'] = 'ReviewRequired'
        seg.loc[m, 'filter_reason'] = 'sample_qc_fail|' + seg.loc[m, 'sample_qc'].astype(str) + '|orthogonal_confirmation_advised'
        if 'needs_orthogonal_confirmation' in seg.columns:
            seg.loc[m, 'needs_orthogonal_confirmation'] = True
        print(f'[WARN] sample QC FAIL (noise >= {fail}): {int(m.sum())} High calls demoted to ReviewRequired '
              f'({", ".join(sorted(set(seg.loc[m, "sample_id"].astype(str))))})')
    return seg


def load_bait_check(path: Optional[str]) -> Optional[dict]:
    """cnv_bait_check.py の JSON (status / expected_kit / inferred_kit / message_ja) を読む。無ければ None。"""
    if not path or not os.path.exists(path):
        return None
    try:
        with open(path) as fh:
            d = json.load(fh)
        return d if isinstance(d, dict) and d.get('status') else None
    except Exception as e:  # noqa
        log.warning('bait check unreadable (%s): %s', path, e)
        return None


def apply_bait_check(seg: pd.DataFrame, bait: Optional[dict]) -> pd.DataFrame:
    """捕捉キットと参照 BED / PoN が合わない (status=FAIL) 場合、High の DEL/DUP を ReviewRequired に降格し
    filter_reason に bait_bed_mismatch を記す (2026-09-06)。キット固有領域が一斉に欠失に見えるため自動採用しない。
    WARN (推定不能) は列 bait_check に記すだけ。"""
    if seg.empty or not bait:
        return seg
    seg = seg.copy()
    st = str(bait.get('status', ''))
    seg['bait_check'] = f"{st}(expected={bait.get('expected_kit', '?')},inferred={bait.get('inferred_kit', '?')})"
    if st != 'FAIL':
        return seg
    m = (seg['confidence'] == 'High') & seg['cnv_type'].isin(['DEL', 'DUP'])
    if m.any():
        seg.loc[m, 'confidence'] = 'ReviewRequired'
        seg.loc[m, 'filter_reason'] = 'bait_bed_mismatch|orthogonal_confirmation_advised'
        if 'needs_orthogonal_confirmation' in seg.columns:
            seg.loc[m, 'needs_orthogonal_confirmation'] = True
    print(f'[WARN] bait/BED check FAIL (expected={bait.get("expected_kit")}, inferred={bait.get("inferred_kit")}): '
          f'{int(m.sum())} High calls demoted to ReviewRequired — {bait.get("message_ja", "")}')
    return seg


def split_query_panel(meta: pd.DataFrame, query_samples: Optional[str]):
    """--query-samples: counts.tsv に参照検体が同居している場合 (Nextflow の PREP_CNV_WES 出力)、指定した検体だけを
    解析対象 (query) とし、残りを panel-of-normals として扱う (2026-09-06)。
    それまで Nextflow 経路では PoN 25 検体も query 扱いになり、全検体の segment/plot/QC が出力されていた。
    戻り値: (meta, query_ids, panel_ids)。"""
    all_ids = frozenset(meta['sample_id'].astype(str))
    if not query_samples:
        return meta, all_ids, frozenset()
    qs = frozenset(x.strip() for x in str(query_samples).split(',') if x.strip())
    missing = qs - all_ids
    if missing:
        raise ValueError(f'--query-samples not in counts/metadata: {sorted(missing)}')
    panel = all_ids - qs
    meta = meta.copy()
    is_panel = meta['sample_id'].astype(str).isin(panel)
    if 'batch' in meta.columns:
        meta.loc[is_panel, 'batch'] = '__PANEL__'
    if 'affected_status' in meta.columns:
        meta.loc[is_panel, 'affected_status'] = 'control'
    log.info('query samples: %s | in-file panel-of-normals: %d samples', sorted(qs), len(panel))
    return meta, qs, frozenset(panel)


def run(counts: str, target_annotation: str, sample_metadata: str,
        chrom_sizes: str, outdir: str,
        reference_counts: Optional[str] = None,
        reference_metadata: Optional[str] = None,
        segdup_bed: Optional[str] = None,
        polymorphic_bed: Optional[str] = None,
        mappability_threshold: float = MAPPABILITY_EXCLUDE,
        clinical_rescue_genes: Optional[str] = None,
        strvctvre_bed: Optional[str] = None,
        cadd_sv_bed: Optional[str] = None,
        cnvoyant_bed: Optional[str] = None,
        baf_path: Optional[str] = None,
        verdicts_path: Optional[str] = None,
        ecole_calls_path: Optional[str] = None,
        pca_denoise: bool = True,
        pca_components: int = 0,
        min_significance: float = MIN_SIGNIFICANCE,
        query_samples: Optional[str] = None,
        clingen_dosage: Optional[str] = None,
        bait_check: Optional[str] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    os.makedirs(outdir, exist_ok=True)
    cnt, ann, meta, sizes = load_inputs(counts, target_annotation, sample_metadata, chrom_sizes)
    meta, query_ids, inline_panel_ids = split_query_panel(meta, query_samples)
    segdup = load_region_bed(segdup_bed)
    polymorphic = load_region_bed(polymorphic_bed)
    rescue_genes = load_rescue_genes(clinical_rescue_genes)

    # external panel-of-normals (enables singleton / tiny-cohort runs)
    pcnt, pmeta, panel_ids = _load_panel(reference_counts, reference_metadata, list(cnt.columns))
    panel_ids = frozenset(set(panel_ids) | set(inline_panel_ids))
    if pcnt is not None:
        cnt = pd.concat([cnt, pcnt], ignore_index=True)
        meta = pd.concat([meta, pmeta[[c for c in meta.columns if c in pmeta.columns]]],
                         ignore_index=True).drop_duplicates('sample_id', keep='first')

    tgt = qc_targets(cnt, ann)
    cnt = normalize_counts(cnt)
    ref = build_reference(meta, panel_ids=panel_ids)
    cnt = compute_log2_ratio(cnt, ref, meta, query_ids=query_ids)
    # attach target QC (mappability, gc, weight, mean_count, qc_flag)
    cnt = cnt.merge(tgt[['target_id', 'gc', 'mappability', 'exon_length',
                         'mean_count', 'cohort_cv', 'weight', 'qc_flag']],
                    on='target_id', how='left')
    cnt = gc_correct_log2_ratio(cnt)
    if pca_denoise:
        cnt = svd_denoise(cnt, k=pca_components)   # CoNIFER/XHMM systematic-bias removal

    # panel samples are reference-only — never emitted as calls
    if panel_ids:
        cnt = cnt[~cnt['sample_id'].isin(panel_ids)]

    bins_cols = ['sample_id', 'chrom', 'start', 'end', 'target_id', 'gene',
                 'raw_count', 'norm_count', 'expected_count', 'log2_ratio_raw',
                 'log2_ratio_gc_corrected', 'log2_ratio_denoised', 'z_score', 'weight', 'qc_flag']
    bins = cnt[[c for c in bins_cols if c in cnt.columns]].copy()
    bins.to_csv(os.path.join(outdir, 'normalized_bins.tsv'), sep='\t', index=False)

    # ── exclude-but-RECORD difficult targets (Rajagopalan 2020); rescue genes
    #    are routed to a separate ReviewRequired assessment, never silently lost
    kept, excluded = _prefilter_segmentation_targets(
        cnt, meta, mappability_thresh=mappability_threshold,
        segdup=segdup, rescue_genes=rescue_genes)
    excl_cols = ['sample_id', 'chrom', 'start', 'end', 'target_id', 'gene',
                 'mappability', 'mean_count', 'exclusion_reason', 'clinical_rescue']
    excl_out = excluded[[c for c in excl_cols if c in excluded.columns]].copy()
    excl_out.to_csv(os.path.join(outdir, 'excluded_targets.tsv'), sep='\t', index=False)

    seg = segment_log2_ratios(kept, meta)
    rescue_seg = assess_rescue_genes(excluded, meta, rescue_genes)
    if not rescue_seg.empty:
        seg = pd.concat([seg, rescue_seg], ignore_index=True)
    seg = call_cnvs(seg)
    seg = annotate_segment_regions(seg, segdup, polymorphic, rescue_genes)
    # 同性参照の数 (性染色体の参照が成立するか; 2026-09-05)
    _sex_map = dict(zip(meta['sample_id'].astype(str), meta['sex'].astype(str).str.lower()))
    _n_same = {}
    for _sid in query_ids:
        _refs = [x for x in ref.get(_sid, []) if x != _sid]
        _n_same[_sid] = sum(1 for x in _refs if _sex_map.get(x) == _sex_map.get(_sid) and _sex_map.get(_sid) in ('male', 'female'))
        if _n_same[_sid] < MIN_SEX_REFERENCE:
            print(f'[WARN] {_sid}: same-sex reference = {_n_same[_sid]} (< {MIN_SEX_REFERENCE}) → chrX/chrY DEL/DUP are ReviewRequired, not High')
    if not seg.empty:
        seg['n_ref_same_sex'] = seg['sample_id'].astype(str).map(_n_same).fillna(99).astype(int)
    # per-sample robust noise (σ = 1.4826·MAD of denoised log2) → significance gate
    _nv = 'log2_ratio_denoised' if 'log2_ratio_denoised' in cnt.columns else 'log2_ratio_gc_corrected'
    _noise = cnt.groupby('sample_id')[_nv].apply(
        lambda v: 1.4826 * float(np.median(np.abs(v - np.median(v)))) if len(v) else np.nan)
    if not seg.empty:
        seg['sample_noise'] = seg['sample_id'].map(_noise)
    seg = score_segments(seg, meta, min_significance=min_significance)
    # annotation / classification / confirmation layer (external tools optional)
    # 遺伝子スパン (捕捉領域ベース) → ACMG 2A「遺伝子全体を含む」判定に使う (2026-09-05)
    _tg_cols = [c for c in ('chrom', 'start', 'end', 'gene') if c in cnt.columns]
    gene_spans = (cnv_annotate.gene_spans_from_targets(cnt[_tg_cols].drop_duplicates())
                  if 'gene' in cnt.columns else None)
    seg = cnv_annotate.annotate_all(
        seg, strvctvre_bed=strvctvre_bed, cadd_sv_bed=cadd_sv_bed,
        cnvoyant_bed=cnvoyant_bed, baf_path=baf_path, verdicts_path=verdicts_path,
        ecole_calls_path=ecole_calls_path, gene_spans=gene_spans, clingen_dosage=clingen_dosage)
    # BAF が CN1 欠失と矛盾 (het SNP >=10 が 0.5 中心に残存) する High DEL は ReviewRequired に降格 (2026-09-05)
    if not seg.empty and 'baf_state' in seg.columns:
        _bc = (seg['baf_state'] == 'DEL_contradicted') & (seg['confidence'] == 'High')
        if _bc.any():
            seg.loc[_bc, 'confidence'] = 'ReviewRequired'
            seg.loc[_bc, 'filter_reason'] = 'baf_contradicts_DEL|orthogonal_confirmation_advised'
            seg.loc[_bc, 'needs_orthogonal_confirmation'] = True
            print(f'[INFO] BAF-contradicted High DEL demoted to ReviewRequired: {int(_bc.sum())}')
    # 中間値ゲート (ガイド §7: 理論値から遠い多ターゲット区間は確定しない; 2026-09-05)
    seg = apply_intermediate_cn_gate(seg)
    # 検体レベル QC: ノイズ σ で High を保留 (ガイド §5) + sample_qc.tsv (2026-09-05)
    seg = apply_sample_qc(seg, {str(k): float(v) for k, v in _noise.items()})
    # 捕捉キット / 参照 BED / PoN の整合 (cnv_bait_check.py の JSON; 2026-09-06): FAIL なら High を自動採用しない
    _bait = load_bait_check(bait_check)
    seg = apply_bait_check(seg, _bait)
    _qc_rows = []
    for _sid in sorted(query_ids):
        _v = float(_noise.get(_sid, np.nan)) if _sid in _noise.index else float('nan')
        _st = ('FAIL' if _v >= SAMPLE_NOISE_FAIL else 'WARN' if _v >= SAMPLE_NOISE_WARN else 'OK') if _v == _v else 'NA'
        _refs = [x for x in ref.get(_sid, []) if x != _sid]
        _note = []
        if _st == 'FAIL':
            _note.append(f'ノイズ σ={_v:.3f} >= {SAMPLE_NOISE_FAIL}: QC 不適合。High は全て ReviewRequired に降格 (候補が膨らむ。再調製または直交確認が必要)')
        elif _st == 'WARN':
            _note.append(f'ノイズ σ={_v:.3f} >= {SAMPLE_NOISE_WARN}: 候補が多めに出る。上位から直交確認')
        if _n_same.get(_sid, 99) < MIN_SEX_REFERENCE:
            _note.append(f'同性参照 {_n_same.get(_sid, 0)} 検体 (< {MIN_SEX_REFERENCE}): chrX/chrY の DEL/DUP は参照不成立のため ReviewRequired')
        if _bait:
            if _bait.get('status') == 'FAIL':
                _st = 'FAIL'
            elif _bait.get('status') == 'WARN' and _st == 'OK':
                _st = 'WARN'
            _note.append(f"bait/BED 点検 {_bait.get('status')}: {_bait.get('message_ja', '')}")
        _qc_rows.append(dict(sample_id=_sid, sex=_sex_map.get(_sid, 'unknown'), sample_noise=round(_v, 4) if _v == _v else '',
                             noise_warn=SAMPLE_NOISE_WARN, noise_fail=SAMPLE_NOISE_FAIL, n_reference=len(_refs),
                             n_ref_same_sex=_n_same.get(_sid, ''), qc_status=_st,
                             bait_check=(_bait.get('status', '') if _bait else ''),
                             expected_kit=(_bait.get('expected_kit', '') if _bait else ''),
                             inferred_kit=(_bait.get('inferred_kit', '') if _bait else ''),
                             note=' / '.join(_note)))
    pd.DataFrame(_qc_rows).to_csv(os.path.join(outdir, 'sample_qc.tsv'), sep='\t', index=False)
    seg_cols = ['sample_id', 'chrom', 'start', 'end', 'gene_list', 'n_targets',
                'mean_log2_ratio', 'median_log2_ratio', 'mad_log2_ratio',
                'cn_continuous', 'cn_integer', 'cnv_type', 'quality_score',
                'significance', 'confidence', 'filter_reason', 'segdup_frac', 'polymorphic_frac',
                'clinical_rescue', 'needs_orthogonal_confirmation', 'region_flags',
                'dosage_genes', 'acmg_cnv_score', 'acmg_cnv_class',
                'strvctvre', 'cadd_sv', 'cnvoyant',
                'n_het', 'baf_dev', 'baf_state', 'baf_supports_cnv',
                'confirm_prob', 'confirm_source', 'insilico_reject', 'intragenic_hom_dup',
                'sex', 'sample_noise', 'sample_qc', 'n_ref_same_sex', 'bait_check']
    seg_out = seg[[c for c in seg_cols if c in seg.columns]].copy()
    seg_out.to_csv(os.path.join(outdir, 'cnv_segments.tsv'), sep='\t', index=False)

    # blind-spot report: clinical rescue genes that need orthogonal confirmation
    if not seg_out.empty and 'needs_orthogonal_confirmation' in seg_out:
        blind = seg_out[(seg_out['needs_orthogonal_confirmation']) &
                        (seg_out['cnv_type'].isin(['DEL', 'DUP']))]
        blind.to_csv(os.path.join(outdir, 'orthogonal_confirmation.tsv'), sep='\t', index=False)

    baf_df = cnv_annotate.load_baf(baf_path) if baf_path else None
    for sid in sorted(query_ids):
        plot_chromosome_view(bins, seg, sizes, sid, os.path.join(outdir, str(sid)), baf=baf_df)

    n_del = int((seg_out['cnv_type'] == 'DEL').sum()) if not seg_out.empty else 0
    n_dup = int((seg_out['cnv_type'] == 'DUP').sum()) if not seg_out.empty else 0
    n_review = int((seg_out['confidence'] == 'ReviewRequired').sum()) if not seg_out.empty else 0
    log.info('Done: %d bins, %d segments (%d DEL, %d DUP, %d ReviewRequired), '
             '%d targets excluded-but-recorded → %s',
             len(bins), len(seg_out), n_del, n_dup, n_review, len(excluded), outdir)
    return bins, seg_out


def main() -> None:
    ap = argparse.ArgumentParser(description='WES read-depth CNV pipeline')
    ap.add_argument('--counts', required=True)
    ap.add_argument('--target-annotation', required=True)
    ap.add_argument('--sample-metadata', required=True)
    ap.add_argument('--chrom-sizes', required=True)
    ap.add_argument('--outdir', default='results')
    ap.add_argument('--reference-counts', default=None,
                    help='Panel-of-normals counts TSV (for singleton / tiny cohorts)')
    ap.add_argument('--reference-metadata', default=None,
                    help='Panel-of-normals metadata TSV (sample_id, sex[, batch, affected_status])')
    ap.add_argument('--segdup-bed', default=None,
                    help='Segmental-duplication BED (regions annotated/HardFailed)')
    ap.add_argument('--polymorphic-bed', default=None,
                    help='Common CNV / polymorphic BED, e.g. DGV gold or gnomAD-SV common')
    ap.add_argument('--mappability-threshold', type=float, default=MAPPABILITY_EXCLUDE,
                    help=f'Exclude exons below this mappability (default {MAPPABILITY_EXCLUDE})')
    ap.add_argument('--clinical-rescue-genes', default=None,
                    help='File of gene symbols to add to the built-in clinical rescue list')
    ap.add_argument('--strvctvre-bed', default=None, help='StrVCTVRE score BED4 (col4=score)')
    ap.add_argument('--cadd-sv-bed', default=None, help='CADD-SV score BED4')
    ap.add_argument('--cnvoyant-bed', default=None, help='CNVoyant score BED4')
    ap.add_argument('--baf', default=None,
                    help='Het-SNP BAF TSV (sample_id, chrom, pos, baf) for VizCNV-style support')
    ap.add_argument('--insilico-verdicts', default=None,
                    help='DECoNT / CNV-espresso verdict TSV (sample_id, chrom, start, end, verdict/prob)')
    ap.add_argument('--ecole-calls', default=None,
                    help='ECOLE per-exon output TSV (Mandiracioglu 2024); used as confirmation source')
    ap.add_argument('--no-pca-denoise', action='store_true',
                    help='Disable SVD/PCA systematic-bias removal (CoNIFER/XHMM-style)')
    ap.add_argument('--pca-components', type=int, default=0,
                    help='Remove exactly N principal components (0 = adaptive auto-select)')
    ap.add_argument('--min-significance', type=float, default=MIN_SIGNIFICANCE,
                    help=f'Per-sample-noise z gate for DEL/DUP (default {MIN_SIGNIFICANCE}); '
                         'higher = stricter (fewer FP)')
    ap.add_argument('--query-samples', default=None,
                    help='counts.tsv に参照検体が同居する場合、解析対象の検体 ID (カンマ区切り)。残りは panel-of-normals 扱い')
    ap.add_argument('--clingen-dosage', default=None,
                    help='ClinGen gene curation list TSV (GRCh38)。HI score 3 / TS score 3 の遺伝子を dosage 感受性集合に加える')
    ap.add_argument('--bait-check', default=None,
                    help='cnv_bait_check.py の JSON。status=FAIL (キット/BED/PoN 不一致) なら High を ReviewRequired に降格')
    args = ap.parse_args()
    run(args.counts, args.target_annotation, args.sample_metadata,
        args.chrom_sizes, args.outdir,
        reference_counts=args.reference_counts,
        reference_metadata=args.reference_metadata,
        segdup_bed=args.segdup_bed,
        polymorphic_bed=args.polymorphic_bed,
        mappability_threshold=args.mappability_threshold,
        clinical_rescue_genes=args.clinical_rescue_genes,
        strvctvre_bed=args.strvctvre_bed,
        cadd_sv_bed=args.cadd_sv_bed,
        cnvoyant_bed=args.cnvoyant_bed,
        baf_path=args.baf,
        query_samples=args.query_samples,
        clingen_dosage=args.clingen_dosage,
        bait_check=args.bait_check,
        verdicts_path=args.insilico_verdicts,
        ecole_calls_path=args.ecole_calls,
        pca_denoise=not args.no_pca_denoise,
        pca_components=args.pca_components,
        min_significance=args.min_significance)


if __name__ == '__main__':
    main()
