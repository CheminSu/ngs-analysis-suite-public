#!/usr/bin/env python3
"""Annotation / classification / confirmation layer for cnv_wes_pipeline.

Three capabilities, each able to ingest an external best-in-class tool's output
when available, with a transparent in-house fallback when it is not:

1. Pathogenicity & ACMG/ClinGen CNV classification
   - ingest StrVCTVRE / CADD-SV / CNVoyant scores (BED/TSV) by overlap
   - in-house simplified ACMG/ClinGen (Riggs et al. Genet Med 2020) point score
     from gene dosage (ClinGen HI/TS), size and established syndrome overlap.
     Defers to ClassifyCNV / AnnotSV for the production-grade classification.

2. B-allele-frequency (BAF) integration  (Du et al. VizCNV, Genome Med 2025)
   - het-SNP BAF per segment: DEL → heterozygosity loss / |BAF-0.5|↑,
     DUP → 1/3 : 2/3 split, copy-neutral LOH → neutral depth + het dropout.

3. In-silico confirmation / polishing
   - ingest DECoNT (Genome Res 2022) / CNV-espresso (NAR 2022) verdicts, or run
     a transparent second-pass re-scorer (depth separation + BAF concordance).
   - HMZDupFinder (NAR 2024): flag intragenic homozygous duplications (CN≥4).

This module is import-safe and has no side effects; the driver calls it after
score_segments(). All external inputs are optional.
"""
from __future__ import annotations

import logging
import math
import os
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

log = logging.getLogger('cnv_wes.annotate')

# ── ClinGen dosage-sensitivity gene sets (curated, overridable via file). These
#    are well-established haploinsufficient (HI, loss-intolerant) and
#    triplosensitive (TS, gain-intolerant) genes; not exhaustive.
HI_GENES = {
    'NSD1', 'NF1', 'PTEN', 'TP53', 'RUNX1', 'MECP2', 'CREBBP', 'EP300', 'EHMT1',
    'KANSL1', 'SHANK3', 'PAFAH1B1', 'YWHAE', 'TCF4', 'ARID1B', 'FOXG1', 'MBD5',
    'SOX2', 'CHD7', 'DMD', 'NIPBL', 'SMC1A', 'RAI1', 'TBX1', 'GATA3', 'PHIP',
    'ANKRD11', 'SATB2', 'AUTS2', 'FOXP1', 'POGZ', 'ADNP', 'SCN1A', 'STXBP1',
}
TS_GENES = {'MECP2', 'PLP1', 'PMP22', 'LMNB1', 'SNCA', 'APP', 'MMACHC', 'RAI1'}

_SIG_ORDER = ['Benign', 'Likely benign', 'VUS', 'Likely pathogenic', 'Pathogenic']


def _tokens(gene_field) -> "set[str]":
    if gene_field is None or (isinstance(gene_field, float) and pd.isna(gene_field)):
        return set()
    raw = str(gene_field).replace(',', ';').replace('|', ';').split(';')
    return {g.strip().upper() for g in raw if g.strip()}


def _norm_chrom(c: str) -> str:
    c = str(c).strip()
    if not c.lower().startswith('chr'):
        c = 'chr' + c
    return 'chr' + c[3:].upper() if c[3:].upper() in ('X', 'Y', 'M', 'MT') else c


def load_gene_set(path: Optional[str], default: "set[str]") -> "frozenset[str]":
    if not path:
        return frozenset(default)
    with open(path) as fh:
        extra = {t.strip().upper() for line in fh for t in line.split() if t.strip()}
    return frozenset({g.upper() for g in default} | extra)


def load_clingen_dosage(path: Optional[str], hi_min: int = 3, ts_min: int = 3) -> "Tuple[frozenset[str], frozenset[str]]":
    """ClinGen Dosage Sensitivity gene curation list (ClinGen_gene_curation_list_GRCh38.tsv) を読み、
    Haploinsufficiency Score ≥ hi_min の遺伝子集合と Triplosensitivity Score ≥ ts_min の遺伝子集合を返す。
    2026-09-06: 内蔵 HI_GENES は 34 遺伝子の抜粋で TSC2 等 (ClinGen HI=3) を含まず dosage_genes が空になっていた。
    ヘッダ行は '#' で始まり、列は 1=Gene Symbol / 5=Haploinsufficiency Score / 13=Triplosensitivity Score。
    スコア '3'/'2'/'1'/'0'/'30'/'40'/'Not yet evaluated' のうち数値 0–3 だけを判定に使う (30=AR, 40=dosage 非該当)。"""
    if not path or not os.path.exists(path):
        return frozenset(), frozenset()
    hi: "set[str]" = set()
    ts: "set[str]" = set()
    hi_col, ts_col = 4, 12
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                low = [x.strip().lstrip('#').lower() for x in f]
                if 'gene symbol' in low:
                    for i, h in enumerate(low):
                        if h == 'haploinsufficiency score':
                            hi_col = i
                        elif h == 'triplosensitivity score':
                            ts_col = i
                continue
            g = f[0].strip().upper()
            if not g:
                continue

            def _score(i: int) -> Optional[int]:
                if i >= len(f):
                    return None
                v = f[i].strip()
                return int(v) if v.isdigit() and 0 <= int(v) <= 3 else None
            h, t = _score(hi_col), _score(ts_col)
            if h is not None and h >= hi_min:
                hi.add(g)
            if t is not None and t >= ts_min:
                ts.add(g)
    return frozenset(hi), frozenset(ts)


# ════════════════════════════════════════════════════════════════════════════
# 1. External score ingestion + ACMG/ClinGen CNV classification
# ════════════════════════════════════════════════════════════════════════════
def load_score_bed(path: Optional[str]) -> Dict[str, List[Tuple[int, int, float]]]:
    """BED4+ where column 4 (0-based index 3) is a numeric score (StrVCTVRE,
    CADD-SV, CNVoyant). Returns {chrom: [(start, end, score), ...]}."""
    out: Dict[str, List[Tuple[int, int, float]]] = {}
    if not path:
        return out
    bed = pd.read_csv(path, sep='\t', header=None, comment='#')
    bed[0] = bed[0].map(_norm_chrom)
    for _, r in bed.iterrows():
        try:
            score = float(r[3])
        except (ValueError, KeyError, IndexError):
            continue
        out.setdefault(r[0], []).append((int(r[1]), int(r[2]), score))
    return out


def _max_overlapping_score(chrom: str, start: int, end: int,
                           regions: Dict[str, List[Tuple[int, int, float]]]) -> float:
    best = float('nan')
    for s, e, sc in regions.get(chrom, []):
        if min(end, e) > max(start, s):
            best = sc if math.isnan(best) else max(best, sc)
    return best


def annotate_external_scores(seg: pd.DataFrame,
                             strvctvre: Optional[Dict] = None,
                             cadd_sv: Optional[Dict] = None,
                             cnvoyant: Optional[Dict] = None) -> pd.DataFrame:
    """Attach max overlapping StrVCTVRE / CADD-SV / CNVoyant score per segment."""
    if seg.empty:
        for c in ('strvctvre', 'cadd_sv', 'cnvoyant'):
            seg[c] = []
        return seg
    seg = seg.copy()
    for col, reg in [('strvctvre', strvctvre), ('cadd_sv', cadd_sv), ('cnvoyant', cnvoyant)]:
        if reg:
            seg[col] = seg.apply(lambda r: _max_overlapping_score(
                r['chrom'], int(r['start']), int(r['end']), reg), axis=1)
        else:
            seg[col] = float('nan')
    return seg


def gene_spans_from_targets(targets: pd.DataFrame) -> Dict[str, tuple]:
    """target 単位の (chrom, start, end, gene[;gene]) から遺伝子ごとの (chrom, min start, max end) を作る
    (ACMG 2A の「遺伝子全体を含む」判定用; 捕捉領域ベースの近似)。"""
    spans: Dict[str, list] = {}
    if targets is None or targets.empty or 'gene' not in targets.columns:
        return {}
    for c, s, e, g in zip(targets['chrom'], targets['start'], targets['end'], targets['gene']):
        for tok in _tokens(g):
            cur = spans.get(tok)
            if cur is None:
                spans[tok] = [str(c), int(s), int(e)]
            elif cur[0] == str(c):
                cur[1] = min(cur[1], int(s)); cur[2] = max(cur[2], int(e))
    return {g: tuple(v) for g, v in spans.items()}


def acmg_cnv_classify(seg: pd.DataFrame,
                      hi_genes: "frozenset[str]" = frozenset(HI_GENES),
                      ts_genes: "frozenset[str]" = frozenset(TS_GENES),
                      gene_spans: Optional[Dict[str, tuple]] = None) -> pd.DataFrame:
    """Simplified ACMG/ClinGen (Riggs 2020) point score → 5-tier class.

    A transparent heuristic over the dominant signals — established
    dosage-sensitive gene, gene count, size, syndrome overlap, and any
    data-driven score (StrVCTVRE/CADD-SV) — NOT a replacement for ClassifyCNV.
    Loss uses HI genes; gain uses TS genes (per ClinGen dosage map).
    """
    if seg.empty:
        for c in ('dosage_genes', 'acmg_cnv_score', 'acmg_cnv_class'):
            seg[c] = []
        return seg
    seg = seg.copy()

    def _row(r):
        genes = _tokens(r.get('gene_list'))
        is_loss = r.get('cnv_type') == 'DEL'
        is_gain = r.get('cnv_type') == 'DUP'
        if not (is_loss or is_gain):
            return pd.Series({'dosage_genes': '', 'acmg_cnv_score': 0.0, 'acmg_cnv_class': 'VUS'})
        dosage = (genes & hi_genes) if is_loss else (genes & ts_genes)
        score = 0.0
        # Section 2 (Riggs 2020): 2A = established dosage-sensitive gene *fully contained* → 1.0.
        # 部分重複 (2C-2E 相当) はエクソン単位の判断が要るので、ここでは n_targets>=3 かつ
        # >=1 kb のときだけ 0.45 (VUS 帯) を与え、SNP プローブ数個だけの極小 DEL には点を与えない。
        # (2026-09-05: PTEN/NF1/TCF4 内の 0.1-0.4 kb 「Pathogenic」44 件が全て 1bp プローブ由来だった)
        n_tg = int(r.get('n_targets', 0) or 0)
        size = int(r.get('end', 0)) - int(r.get('start', 0))
        dosage_tagged = set()
        if dosage:
            full = set()
            for g in dosage:
                sp = (gene_spans or {}).get(g)
                if sp and str(sp[0]) == str(r.get('chrom')) and int(r.get('start', 0)) <= int(sp[1]) and int(r.get('end', 0)) >= int(sp[2]):
                    full.add(g)
                elif gene_spans is None and n_tg >= 3 and size >= 1000:
                    full.add(g)   # スパン情報なし (直接呼び出し): 従来どおり全体含有とみなす (極小/少数ターゲットは除く)
            # 2026-09-06: HI 遺伝子の「部分」欠失でも、複数エクソンにまたがり遺伝子スパンの 10% 以上を消す多ターゲット
            # 欠失は Riggs 2020 の 2C-1 (5' 側コード領域を含む) / 2D-4 (最終エクソン+他エクソン → NMD) / 2E (遺伝子内多エクソン,
            # PVS1 相当) に該当し 0.90 (Likely pathogenic 帯)。以前はこうした欠失が
            # 0.45=VUS に留まっていた。スパンの 10% 未満 (UTR / 1 エクソン級) は従来どおり 0.45。gain は据え置き。
            def _span_frac(g):
                sp = (gene_spans or {}).get(g)
                if not sp or str(sp[0]) != str(r.get('chrom')) or int(sp[2]) <= int(sp[1]):
                    return 0.0
                ov = min(int(r.get('end', 0)), int(sp[2])) - max(int(r.get('start', 0)), int(sp[1]))
                return max(0.0, ov) / (int(sp[2]) - int(sp[1]))
            if full:
                score += 1.0
                dosage_tagged |= full
                dosage_tagged |= {f'{g}(partial)' for g in dosage - full}
            elif n_tg >= 3 and size >= 1000:
                multi_exon = is_loss and gene_spans is not None and any(_span_frac(g) >= 0.10 for g in dosage)
                score += 0.90 if multi_exon else 0.45
                dosage_tagged |= {f'{g}(partial)' for g in dosage}
            else:
                dosage_tagged |= {f'{g}(probe-only)' for g in dosage}
        dosage = dosage_tagged
        # Section 3: number of protein-coding genes (loss thresholds, ClinGen)
        n_genes = max(len(genes), int(r.get('n_targets', 0)) and len(genes))
        if n_genes >= 35:
            score += 0.45
        elif n_genes >= 25:
            score += 0.30
        # established recurrent syndrome region
        if str(r.get('region_flags', '')).find('clinical_rescue_gene') >= 0:
            score += 0.15
        # data-driven pathogenicity score (StrVCTVRE ≥0.5 / CADD-SV high)
        sv = r.get('strvctvre')
        if isinstance(sv, (int, float)) and not pd.isna(sv) and sv >= 0.5:
            score += 0.30
        # repetitive / artefact context lowers confidence (benign-leaning)
        if float(r.get('segdup_frac', 0) or 0) >= 0.5 or float(r.get('polymorphic_frac', 0) or 0) >= 0.5:
            score -= 0.90
        score = round(score, 3)
        if score >= 0.99:
            cls = 'Pathogenic'
        elif score >= 0.90:
            cls = 'Likely pathogenic'
        elif score <= -0.99:
            cls = 'Benign'
        elif score <= -0.90:
            cls = 'Likely benign'
        else:
            cls = 'VUS'
        return pd.Series({'dosage_genes': ';'.join(sorted(dosage)),
                          'acmg_cnv_score': score, 'acmg_cnv_class': cls})

    return pd.concat([seg, seg.apply(_row, axis=1)], axis=1)


# ════════════════════════════════════════════════════════════════════════════
# 2. BAF integration  (VizCNV; Du et al. Genome Med 2025)
# ════════════════════════════════════════════════════════════════════════════
def load_baf(path: Optional[str]) -> Optional[pd.DataFrame]:
    """Het-SNP BAF table: columns sample_id, chrom, pos, baf (0-1)."""
    if not path:
        return None
    df = pd.read_csv(path, sep='\t', dtype={'sample_id': str})
    need = {'sample_id', 'chrom', 'pos', 'baf'}
    miss = need - set(df.columns)
    if miss:
        raise ValueError(f'baf: missing columns {sorted(miss)}')
    df['chrom'] = df['chrom'].map(_norm_chrom)
    df['baf'] = pd.to_numeric(df['baf'], errors='coerce')
    return df.dropna(subset=['baf'])


def annotate_baf(seg: pd.DataFrame, baf: Optional[pd.DataFrame],
                 het_lo: float = 0.15, het_hi: float = 0.85) -> pd.DataFrame:
    """Per-segment BAF support. For each segment:
       n_het            heterozygous SNPs (het_lo<baf<het_hi) inside the segment
       baf_dev          median |baf-0.5| over those het SNPs
       baf_state        DEL_supported / DUP_supported / DEL_contradicted / CNN-LOH / neutral / NA
       baf_supports_cnv whether BAF agrees with the depth-based cnv_type

    DEL (CN1): heterozygosity drops, surviving hets skew → high baf_dev.
    DUP (CN3): hets split to ~1/3 & ~2/3 → baf_dev ≈ 0.17 cluster.
    CNN-LOH : neutral depth (|log2|<0.2) but het dropout over a sizeable block.
    """
    cols = ['n_het', 'baf_dev', 'baf_state', 'baf_supports_cnv']
    if seg.empty or baf is None:
        for c in cols:
            seg[c] = [] if seg.empty else (np.nan if c != 'baf_supports_cnv' else False)
        if not seg.empty:
            seg['baf_state'] = 'NA'
        return seg
    seg = seg.copy()
    by_sample = {sid: g for sid, g in baf.groupby('sample_id')}

    def _row(r):
        g = by_sample.get(r['sample_id'])
        if g is None:
            return pd.Series({'n_het': 0, 'baf_dev': np.nan, 'baf_state': 'NA',
                              'baf_supports_cnv': False})
        m = g[(g['chrom'] == r['chrom']) & (g['pos'] >= r['start']) & (g['pos'] <= r['end'])]
        b = m['baf'].to_numpy()
        het = b[(b > het_lo) & (b < het_hi)]
        n_all, n_het = len(b), len(het)
        dev = float(np.median(np.abs(het - 0.5))) if n_het else np.nan
        t = r.get('cnv_type')
        # heterozygosity fraction
        het_frac = (n_het / n_all) if n_all else np.nan
        state, support = 'neutral', False
        if t == 'DEL':
            # loss → het dropout and/or strong skew
            if n_all >= 5 and (het_frac < 0.15 or (not np.isnan(dev) and dev > 0.25)):
                state, support = 'DEL_supported', True
            elif n_het >= 10 and not np.isnan(dev) and dev <= 0.15:
                # 区間内に 0.5 中心の het SNP が多数残る = 両アレルが存在 → CN1 欠失と矛盾
                # (2026-09-05: ノイズ検体の数百 kb 偽 DEL に het 100 個超が残っていた)
                state, support = 'DEL_contradicted', False
        elif t == 'DUP':
            # gain → hets cluster around 1/3 & 2/3 (|dev|≈0.17)
            if n_het >= 5 and 0.10 <= dev <= 0.25:
                state, support = 'DUP_supported', True
        else:
            # neutral depth but het dropout over a block → copy-neutral LOH
            if n_all >= 10 and het_frac < 0.10 and abs(r.get('median_log2_ratio', 0)) < 0.2:
                state, support = 'CNN-LOH', False
        return pd.Series({'n_het': int(n_het), 'baf_dev': dev,
                          'baf_state': state, 'baf_supports_cnv': bool(support)})

    return pd.concat([seg, seg.apply(_row, axis=1)], axis=1)


# ════════════════════════════════════════════════════════════════════════════
# 3. In-silico confirmation / polishing  (DECoNT, CNV-espresso, HMZDupFinder)
# ════════════════════════════════════════════════════════════════════════════
def load_external_verdicts(path: Optional[str]) -> Optional[pd.DataFrame]:
    """DECoNT / CNV-espresso verdict table: sample_id, chrom, start, end,
    and one of {verdict in keep/reject, prob in 0-1}."""
    if not path:
        return None
    df = pd.read_csv(path, sep='\t', dtype={'sample_id': str})
    if 'chrom' in df.columns:
        df['chrom'] = df['chrom'].map(_norm_chrom)
    return df


def _sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, x))))


def confirm_calls(seg: pd.DataFrame, external: Optional[pd.DataFrame] = None,
                  reject_below: float = 0.30, source_label: str = 'external') -> pd.DataFrame:
    """Second-pass confirmation. If `external` (DECoNT/CNV-espresso/ECOLE) is
    given, its verdict/prob is used by overlap match (confirm_source=source_label);
    otherwise a transparent in-house confirm_prob is computed from depth
    separation + BAF concordance. Adds confirm_prob, confirm_source, insilico_reject."""
    cols = ['confirm_prob', 'confirm_source', 'insilico_reject']
    if seg.empty:
        for c in cols:
            seg[c] = []
        return seg
    seg = seg.copy()

    def _external(r):
        if external is None or external.empty:
            return None
        cand = external
        if 'chrom' in cand.columns:
            cand = cand[cand['chrom'] == r['chrom']]
        if {'start', 'end'} <= set(cand.columns):
            ov = cand[(cand['start'] < r['end']) & (cand['end'] > r['start'])]
            if 'sample_id' in ov.columns:
                ov = ov[ov['sample_id'] == r['sample_id']]
            if not ov.empty:
                row = ov.iloc[0]
                if 'prob' in ov.columns and not pd.isna(row['prob']):
                    return float(row['prob'])
                if 'verdict' in ov.columns:
                    return 1.0 if str(row['verdict']).lower() in ('keep', 'pass', 'true', '1') else 0.0
        return None

    def _row(r):
        if r.get('cnv_type') not in ('DEL', 'DUP'):
            return pd.Series({'confirm_prob': np.nan, 'confirm_source': 'NA',
                              'insilico_reject': False})
        ext = _external(r)
        if ext is not None:
            return pd.Series({'confirm_prob': round(ext, 3), 'confirm_source': source_label,
                              'insilico_reject': bool(ext < reject_below)})
        # in-house transparent re-scorer (CNV-espresso-style second pass)
        baf_bonus = 0.8 if bool(r.get('baf_supports_cnv', False)) else 0.0
        x = (2.0 * abs(r.get('median_log2_ratio', 0))
             + 0.3 * math.log1p(r.get('n_targets', 0))
             - 2.5 * float(r.get('mad_log2_ratio', 0) or 0)
             - 1.5 * float(r.get('low_map_frac', 0) or 0)
             - 1.5 * float(r.get('segdup_frac', 0) or 0)
             - 2.0 * float(r.get('batch_recurrence', 0) or 0)
             + baf_bonus - 0.5)
        p = round(_sigmoid(x), 3)
        return pd.Series({'confirm_prob': p, 'confirm_source': 'insilico',
                          'insilico_reject': bool(p < reject_below)})

    return pd.concat([seg, seg.apply(_row, axis=1)], axis=1)


def flag_intragenic_homozygous_dup(seg: pd.DataFrame) -> pd.DataFrame:
    """HMZDupFinder (Du et al. NAR 2024): intragenic homozygous duplications
    (single gene, CN≥4) are easily missed and matter in recessive/consanguineous
    cases. Flags them for attention."""
    if seg.empty:
        seg['intragenic_hom_dup'] = []
        return seg
    seg = seg.copy()

    def _f(r):
        return bool(r.get('cnv_type') == 'DUP'
                    and len(_tokens(r.get('gene_list'))) == 1
                    and (r.get('cn_integer') is not None and not pd.isna(r.get('cn_integer'))
                         and int(r.get('cn_integer')) >= 4))
    seg['intragenic_hom_dup'] = seg.apply(_f, axis=1)
    return seg


# ════════════════════════════════════════════════════════════════════════════
# Driver entry — apply all annotation layers that have inputs
# ════════════════════════════════════════════════════════════════════════════
def load_ecole_verdicts(path: Optional[str]) -> Optional[pd.DataFrame]:
    """ECOLE per-exon output → pipeline verdict df (torch-free adapter)."""
    if not path:
        return None
    from ecole_cnv import load_ecole_calls   # torch-free path
    return load_ecole_calls(path)


def annotate_all(seg: pd.DataFrame,
                 strvctvre_bed: Optional[str] = None,
                 cadd_sv_bed: Optional[str] = None,
                 cnvoyant_bed: Optional[str] = None,
                 baf_path: Optional[str] = None,
                 verdicts_path: Optional[str] = None,
                 ecole_calls_path: Optional[str] = None,
                 hi_genes_path: Optional[str] = None,
                 ts_genes_path: Optional[str] = None,
                 gene_spans: Optional[Dict[str, tuple]] = None,
                 clingen_dosage: Optional[str] = None) -> pd.DataFrame:
    """Run the full annotation chain. All inputs optional; in-house fallbacks
    fill in when an external tool's output is absent. ECOLE predictions, when
    supplied, take precedence as the confirmation source.
    clingen_dosage: ClinGen gene curation list → HI=3 / TS=3 遺伝子を内蔵集合に加える (2026-09-06)。"""
    hi = load_gene_set(hi_genes_path, HI_GENES)
    ts = load_gene_set(ts_genes_path, TS_GENES)
    if clingen_dosage:
        c_hi, c_ts = load_clingen_dosage(clingen_dosage)
        if c_hi or c_ts:
            hi, ts = frozenset(hi | c_hi), frozenset(ts | c_ts)
            print(f'[annotate] ClinGen dosage: HI(3) {len(c_hi)} genes / TS(3) {len(c_ts)} genes → dosage sets HI {len(hi)} / TS {len(ts)}')
        else:
            print(f'[annotate] WARN ClinGen dosage list empty/unreadable: {clingen_dosage}')
    seg = annotate_external_scores(seg,
                                   strvctvre=load_score_bed(strvctvre_bed),
                                   cadd_sv=load_score_bed(cadd_sv_bed),
                                   cnvoyant=load_score_bed(cnvoyant_bed))
    seg = annotate_baf(seg, load_baf(baf_path))
    seg = acmg_cnv_classify(seg, hi_genes=hi, ts_genes=ts, gene_spans=gene_spans)
    ecole = load_ecole_verdicts(ecole_calls_path)
    if ecole is not None and not ecole.empty:
        seg = confirm_calls(seg, external=ecole, source_label='ecole')
    else:
        seg = confirm_calls(seg, external=load_external_verdicts(verdicts_path))
    seg = flag_intragenic_homozygous_dup(seg)
    return seg
