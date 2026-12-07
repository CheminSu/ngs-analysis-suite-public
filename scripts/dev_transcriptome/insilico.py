"""In-silico evidence layer with ClinGen SVI calibrated thresholds.

Missense (Pejaver et al. 2022, AJHG; ClinGen SVI recommendations):
  REVEL      PP3: ≥0.644 supporting / ≥0.773 moderate / ≥0.932 strong
             BP4: ≤0.183 supporting / ≤0.016 moderate(+)
  BayesDel_noAF PP3: ≥0.13 / ≥0.27 / ≥0.50     BP4: ≤ -0.18 / ≤ -0.36
  CADD phred PP3: ≥25.3 supporting / ≥28.1 moderate   BP4: ≤22.7 supporting
  AlphaMissense (calibrated by the SVI-style procedure, Bergquist 2025 / Pejaver framework):
             PP3: ≥0.792 supporting / ≥0.906 moderate / ≥0.990 strong   BP4: ≤0.169 supporting / ≤0.099 moderate
Splice: SpliceAI ΔS max ≥0.2 supporting, ≥0.5 moderate (ClinGen splicing SVI 2023); ≤0.1 BP4 supporting
LoF (PVS1 framework): NMD-predicted truncation in a disease-relevant transcript → very strong;
     NMD-escape / last-exon → moderate (unless known critical domain).

The layer returns an evidence tier (best over tools — a summary, not the ClinGen
"single tool" rule, which is left for the ACMG classification proper), the
predictor values that support it, and a 0–1 score used as V.
"""
from __future__ import annotations

TIER_SCORE = {'PVS1_very_strong': 1.0, 'PVS1_moderate': 0.7, 'PP3_strong': 1.0, 'PP3_moderate': 0.85,
              'PP3_supporting': 0.7, 'indeterminate': 0.45, 'BP4_supporting': 0.2, 'BP4_moderate': 0.1}
TIER_ORDER = ['PP3_strong', 'PP3_moderate', 'PP3_supporting', 'indeterminate', 'BP4_supporting', 'BP4_moderate']


def _tier(value, path, benign):
    """path: [(threshold, tier)] descending; benign: [(threshold, tier)] ascending (≤)."""
    if value is None:
        return None
    for thr, tier in path:
        if value >= thr:
            return tier
    for thr, tier in benign:
        if value <= thr:
            return tier
    return 'indeterminate'


def missense_tiers(revel=None, bayesdel=None, cadd=None, am=None):
    out = {}
    t = _tier(revel, [(0.932, 'PP3_strong'), (0.773, 'PP3_moderate'), (0.644, 'PP3_supporting')],
              [(0.016, 'BP4_moderate'), (0.183, 'BP4_supporting')])
    if t: out['REVEL'] = (t, revel)
    t = _tier(bayesdel, [(0.50, 'PP3_strong'), (0.27, 'PP3_moderate'), (0.13, 'PP3_supporting')],
              [(-0.36, 'BP4_moderate'), (-0.18, 'BP4_supporting')])
    if t: out['BayesDel'] = (t, bayesdel)
    t = _tier(cadd, [(28.1, 'PP3_moderate'), (25.3, 'PP3_supporting')], [(22.7, 'BP4_supporting')])
    if t: out['CADD'] = (t, cadd)
    t = _tier(am, [(0.990, 'PP3_strong'), (0.906, 'PP3_moderate'), (0.792, 'PP3_supporting')],
              [(0.099, 'BP4_moderate'), (0.169, 'BP4_supporting')])
    if t: out['AlphaMissense'] = (t, am)
    return out


def splice_tier(spliceai):
    if spliceai is None:
        return None
    if spliceai >= 0.5:
        return 'PP3_moderate'
    if spliceai >= 0.2:
        return 'PP3_supporting'
    if spliceai <= 0.1:
        return 'BP4_supporting'
    return 'indeterminate'


def summarize(consequence, nmd_status, revel=None, bayesdel=None, cadd=None, am=None, spliceai=None):
    """Return (tier, score, note)."""
    cons = consequence or ''
    lof = any(c in cons for c in ('stop_gained', 'frameshift_variant', 'splice_donor_variant',
                                  'splice_acceptor_variant', 'start_lost', 'transcript_ablation'))
    if lof:
        if nmd_status and nmd_status.startswith('NMD escape'):
            tier = 'PVS1_moderate'
            note = 'LoF, NMD 回避 (最終 exon / ≤50nt) → PVS1_moderate 相当'
        else:
            tier = 'PVS1_very_strong'
            note = 'LoF, NMD 予測 → PVS1 相当'
        if spliceai is not None and ('splice_donor' in cons or 'splice_acceptor' in cons) and spliceai < 0.2:
            tier = 'PP3_supporting'
            note = f'canonical splice だが SpliceAI={spliceai:.2f} <0.2 → 効果不確実'
        return tier, TIER_SCORE[tier], note
    tiers = {}
    if 'missense' in cons or 'inframe' in cons or 'protein_altering' in cons:
        tiers.update(missense_tiers(revel, bayesdel, cadd, am))
    st = splice_tier(spliceai)
    if st and (spliceai >= 0.2 or 'splice' in cons or 'intron' in cons or 'synonymous' in cons or 'UTR' in cons):
        tiers['SpliceAI'] = (st, spliceai)
    if not tiers:
        return 'indeterminate', TIER_SCORE['indeterminate'], 'in-silico 予測なし'
    # best (most pathogenic) tier over tools; benign only if no tool is supportive
    ranked = sorted(tiers.items(), key=lambda kv: TIER_ORDER.index(kv[1][0]))
    best_tier = ranked[0][1][0]
    supp = [f'{k} {v[1]:.3g}→{v[0].replace("PP3_", "").replace("BP4_", "B-")}' for k, v in ranked]
    return best_tier, TIER_SCORE[best_tier], '; '.join(supp)
