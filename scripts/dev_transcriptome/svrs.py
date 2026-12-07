#!/usr/bin/env python3
"""SVRS — Spatiotemporal Variant Relevance Score (100-point weighted additive model, PoC).

  A. Molecular impact (30)        AVI 0-10 · coding/protein consequence 0-5 · splicing 0-5 · regulatory/expression 0-5 · conservation/constraint 0-5
  B. Spatiotemporal relevance (30) tissue 0-6 · cell type 0-6 · developmental stage 0-8 · usage 0-10 (ONE metric by priority: exon PSI > transcript fraction)
  C. Phenotype (20)               HPO similarity 0-10 · onset concordance 0-5 · phenotypic specificity 0-5
  D. Disease mechanism (15)       inheritance 0-5 · molecular mechanism 0-5 · gene-disease validity 0-5
  E. Population / genetic context (5)  AF · segregation · phase
  SVRS = A + B + C + D + E

Rules (from the design):
  * few hard filters — high evidence = positive points, low evidence = small negative, NO DATA = neutral baseline (no penalty)
  * |positive weight| > |negative weight| (asymmetric): every sub-score has a neutral baseline (≈40 % of max);
    strong positive evidence reaches max; weak negative evidence goes down to ≈15 % of max, never 0
  * PREDICTED (AVI, SpliceAI, REVEL …) and OBSERVED (GTEx / BrainSpan / evodevo / scRNA) stay in different buckets (A vs B)
  * SVRS is a ranking tool; ACMG/AMP classification is separate and downstream

Ablation stages (each adds one evidence family on top of the previous):
  baseline        A(without AVI) + C(HPO/Exomiser/RankVar) + D + E            — conventional-like
  +alphagenome    A with AVI
  +tissue         + B.tissue
  +stage          + B.stage (pathogenic window)
  +isoform        + B.isoform + B.PSI
  +celltype       + B.celltype
  +onset          + C.onset                                                    = full SVRS
Blind variant (validation with the causal variant hidden): ClinVar / report Tier / Exomiser / RankVar removed.

Works on the row dicts produced by dev_aware_annotate (or its TSV) — no re-annotation needed.
"""
from __future__ import annotations

import argparse
import math
import os
import sys

import pandas as pd


def _f(x):
    try:
        if x is None or x == '' or (isinstance(x, float) and math.isnan(x)):
            return None
        return float(x)
    except (TypeError, ValueError):
        return None


def _s(x):
    return '' if x is None or (isinstance(x, float) and math.isnan(x)) else str(x)


def scaled(value, mx, neutral=0.4, floor=0.15):
    """Map a 0-1 evidence value to points in [floor*mx, mx]; None → neutral*mx (no data, no penalty)."""
    if value is None:
        return round(neutral * mx, 2)
    v = max(0.0, min(1.0, float(value)))
    return round((floor + (1.0 - floor) * v) * mx, 2)


# ───────────────────────── A. molecular impact (PREDICTED) ─────────────────────────
def score_A(r, use_avi=True, blind=False):
    cons = _s(r.get('consequence_primary'))
    tier = _s(r.get('insilico_tier'))
    # coding / protein consequence 0-5
    if 'PVS1_very_strong' in tier:
        coding = 5.0
    elif 'PVS1_moderate' in tier:
        coding = 3.5
    elif any(k in cons for k in ('missense', 'inframe', 'protein_altering', 'start_lost', 'stop_lost')):
        coding = {'PP3_strong': 5.0, 'PP3_moderate': 4.0, 'PP3_supporting': 3.0, 'indeterminate': 2.0,
                  'BP4_supporting': 1.0, 'BP4_moderate': 0.5}.get(tier, 2.0)
    elif 'synonymous' in cons or 'UTR' in cons or 'intron' in cons or 'stream' in cons:
        coding = 0.5
    else:
        coding = 1.0
    if _s(r.get('fetal_more_severe_than_MANE')) == 'YES' and _s(r.get('fetal_impact')) in ('HIGH', 'MODERATE'):
        coding = max(coding, 4.0 if _s(r.get('fetal_impact')) == 'HIGH' else 3.0)
    # splicing 0-5 (SpliceAI; AlphaGenome splice if available)
    sai = _f(r.get('SpliceAI'))
    ag_spl = _f(r.get('pred_ag_splice')) if use_avi else None
    if sai is None and ag_spl is None:
        splicing = 2.0 if ('splice' in cons) else 1.0
    else:
        best = max([x for x in (sai, ag_spl) if x is not None])
        splicing = 5.0 if best >= 0.5 else 4.0 if best >= 0.2 else 2.5 if best >= 0.1 else 0.5
    # regulatory / expression 0-5 (AlphaGenome expression / chromatin / polyA) — neutral without prediction
    ag_exp = max([x for x in (_f(r.get('pred_ag_expression')), _f(r.get('pred_ag_chromatin')), _f(r.get('pred_ag_polyA'))) if x is not None] or [None]) if use_avi else None
    regulatory = scaled(min(1.0, ag_exp) if ag_exp is not None else None, 5, neutral=0.3)
    # conservation / constraint 0-5 (CADD phred as conservation proxy; gene constraint from rationale is in D)
    cadd = _f(r.get('CADD'))
    conservation = scaled(None if cadd is None else min(1.0, cadd / 30.0), 5)
    # AVI 0-10 (calibrated AVI ∈ [0,1] expected). Without AlphaGenome: neutral baseline (no double counting)
    avi = _f(r.get('pred_AVI')) if use_avi else None
    avi_pts = scaled(None if avi is None else min(1.0, avi), 10, neutral=0.4)
    total = coding + splicing + regulatory + conservation + avi_pts
    # truncating variants: conservation / SpliceAI are often not computed for indels — a PVS1-level LoF must not
    # score below a strong missense because of missing predictor columns
    if 'PVS1_very_strong' in tier:
        total = max(total, 20.0)
    elif 'PVS1_moderate' in tier:
        total = max(total, 15.0)
    if _s(r.get('cohort_recurrent')):
        total = min(total, 6.0)           # recurrent in the cohort → alignment / reference artefact or common indel
    # ClinVar / population adjustments belong to E and are not applied here except blind masking of ClinVar-derived V
    if not blind:
        cv = _s(r.get('ClinVar')).lower()
        if 'pathogenic' in cv and 'conflicting' not in cv and 'benign' not in cv:
            total = max(total, 24.0)
        elif 'benign' in cv and 'pathogenic' not in cv:
            total = min(total, 8.0)
    return round(min(30.0, total), 2), {'A_avi': avi_pts, 'A_coding': coding, 'A_splicing': splicing, 'A_regulatory': regulatory, 'A_conservation': conservation}


# ───────────────────────── B. spatiotemporal relevance (OBSERVED) ─────────────────────────
def score_B(r, tissue=True, stage=True, isoform=True, celltype=True):
    T, C, D, I = _f(r.get('T_tissue')), _f(r.get('C_celltype')), _f(r.get('D_development')), _f(r.get('I_isoform'))
    psi = _f(r.get('exon_psi_gtex_relevant'))
    bs_f = _f(r.get('brainspan_exon_psi_fetal'))
    iso = _f(r.get('primary_tx_isoform_fraction_relevant'))
    # ONE usage metric per candidate, by fixed priority (svrs_mvp rule): BrainSpan exon PSI (window) > GTEx exon PSI proxy
    # > GTEx transcript fraction. PSI and isoform fraction are never added or multiplied together.
    usage, usage_metric = None, ''
    if isoform:
        if I is not None and _s(r.get('rationale')).find('BrainSpan exon PSI') >= 0:
            usage, usage_metric = I, 'exon_psi(BrainSpan,window)'
        elif psi is not None:
            usage, usage_metric = psi, 'exon_psi(GTEx,relevant tissue)'
        elif iso is not None:
            usage, usage_metric = iso, 'transcript_fraction(GTEx)'
        elif I is not None:
            usage, usage_metric = I, 'isoform(fallback)'
    parts = {
        'B_tissue': scaled(T if tissue else None, 6),
        'B_celltype': scaled(C if celltype else None, 6),
        'B_stage': scaled(D if stage else None, 8),
        'B_usage': scaled(usage, 10),
    }
    r['usage_metric_used'] = usage_metric
    # temporal concordance modifier on the stage bucket (asymmetric: 一致 +1, 遅延 −1)
    tc = _s(r.get('temporal_concordance'))
    if stage and tc.startswith('一致'):
        parts['B_stage'] = min(8.0, parts['B_stage'] + 1.0)
    elif stage and tc.startswith('遅延'):
        parts['B_stage'] = max(1.2, parts['B_stage'] - 1.0)
    return round(sum(parts.values()), 2), parts


# ───────────────────────── C. phenotype ─────────────────────────
def score_C(r, onset=True, blind=False):
    hs = _f(r.get('hpo_similarity'))
    ex = None if blind else _f(r.get('exomiser_pheno_score'))
    rv = None if blind else _f(r.get('rankvar_rank'))
    rv_s = None if rv is None else 1.0 / (1.0 + math.log(max(rv, 1.0)))
    sim_vals = [x for x in (hs, ex, rv_s) if x is not None]
    hpo_pts = scaled(max(sim_vals) if sim_vals else None, 10)
    onset_pts = scaled(_f(r.get('onset_match')) if onset else None, 5)
    # phenotypic specificity: patient HPO count & disease onset known & discovery categories present
    spec = 0.0
    if _s(r.get('disease_onset_stage_earliest')):
        spec += 0.4
    if hs is not None and hs >= 0.8:
        spec += 0.4
    if _s(r.get('discovery_categories')):
        spec += 0.2
    spec_pts = scaled(spec, 5)
    return round(hpo_pts + onset_pts + spec_pts, 2), {'C_hpo': hpo_pts, 'C_onset': onset_pts, 'C_specificity': spec_pts}


# ───────────────────────── D. disease mechanism ─────────────────────────
def score_D(r, blind=False):
    M = _f(r.get('M_mechanism'))
    G = _f(r.get('G_gene_disease'))
    zyg = _s(r.get('zygosity')).lower() or _s(r.get('GT'))
    moi = _s(r.get('MOI')).upper()
    inh = None
    if moi:
        if ('AR' in moi or 'XLR' in moi) and 'AD' not in moi:
            inh = 1.0 if (zyg.startswith('hom') or zyg in ('1/1', '1|1') or 'trans' in _s(r.get('phase_relation'))) else 0.4
        elif 'AD' in moi or 'XLD' in moi:
            inh = 1.0 if (zyg.startswith('het') or zyg in ('0/1', '0|1', '1|0')) else 0.7
        else:
            inh = 0.6
    inh_pts = scaled(inh, 5)
    mech_pts = scaled(M, 5)
    tier = _s(r.get('report_tier'))
    validity = G
    if not blind and tier.startswith('T1'):
        validity = 1.0
    val_pts = scaled(validity, 5)
    return round(inh_pts + mech_pts + val_pts, 2), {'D_inheritance': inh_pts, 'D_mechanism': mech_pts, 'D_validity': val_pts}


# ───────────────────────── E. population / genetic context ─────────────────────────
def score_E(r):
    af = _f(r.get('gnomAD_AF'))
    if af is None:
        af_pts = 2.0                      # absent from gnomAD → favourable but not certain
    elif af == 0:
        af_pts = 2.5
    elif af < 1e-4:
        af_pts = 2.0
    elif af < 1e-3:
        af_pts = 1.5
    elif af < 1e-2:
        af_pts = 0.8
    else:
        af_pts = 0.0
    coh = _s(r.get('cohort_recurrent'))
    if coh:
        af_pts = 0.0
    seg = 1.0 if 'trans' in _s(r.get('phase_relation')) else 0.5 if 'cis' in _s(r.get('phase_relation')) else 1.0
    phase_pts = seg * 1.0
    # segregation unavailable in singleton → neutral 1.5 of 1.5
    return round(min(5.0, af_pts + phase_pts + 1.5), 2), {'E_af': af_pts, 'E_phase': phase_pts, 'E_segregation': 1.5}


ABLATION = [
    ('svrs_baseline', dict(avi=False, tissue=False, stage=False, isoform=False, celltype=False, onset=False)),
    ('svrs_plus_alphagenome', dict(avi=True, tissue=False, stage=False, isoform=False, celltype=False, onset=False)),
    ('svrs_plus_tissue', dict(avi=True, tissue=True, stage=False, isoform=False, celltype=False, onset=False)),
    ('svrs_plus_stage', dict(avi=True, tissue=True, stage=True, isoform=False, celltype=False, onset=False)),
    ('svrs_plus_isoform', dict(avi=True, tissue=True, stage=True, isoform=True, celltype=False, onset=False)),
    ('svrs_plus_celltype', dict(avi=True, tissue=True, stage=True, isoform=True, celltype=True, onset=False)),
    ('svrs_full', dict(avi=True, tissue=True, stage=True, isoform=True, celltype=True, onset=True)),
]


def gate(r):
    """svrs_mvp rule: known inheritance/mechanism conflict or QC review → context bonus not applied; candidate kept."""
    reasons = []
    if 'DN/GOF → LoF では説明しにくい' in _s(r.get('mechanism_note')):
        reasons.append('conflict:mechanism')
    if _s(r.get('cohort_recurrent')):
        reasons.append('qc:cohort_recurrent')
    return reasons


def svrs(r, avi=True, tissue=True, stage=True, isoform=True, celltype=True, onset=True, blind=False):
    A, a = score_A(r, use_avi=avi, blind=blind)
    g = gate(r)
    if g:
        B, b = score_B(r, tissue=False, stage=False, isoform=False, celltype=False)   # neutral baselines only
    else:
        B, b = score_B(r, tissue=tissue, stage=stage, isoform=isoform, celltype=celltype)
    r['svrs_gate'] = ';'.join(g) if g else 'ok'
    C, c = score_C(r, onset=onset, blind=blind)
    D, d = score_D(r, blind=blind)
    E, e = score_E(r)
    return round(A + B + C + D + E, 2), {'SVRS_A_molecular': A, 'SVRS_B_spatiotemporal': B, 'SVRS_C_phenotype': C,
                                         'SVRS_D_mechanism': D, 'SVRS_E_population': E, **a, **b, **c, **d, **e}


def apply(rows):
    """Add SVRS columns (full + ablation + blind) and ranks to a list of row dicts (in place)."""
    for r in rows:
        if 'V_variant' not in r:
            continue
        total, parts = svrs(r)
        r['SVRS'] = total
        r.update(parts)
        for name, kw in ABLATION:
            r[name] = svrs(r, **kw)[0]
        r['SVRS_blind'] = svrs(r, blind=True)[0]
    scored = [r for r in rows if 'SVRS' in r]

    def conservative(col, rank_col):
        ordered = sorted(scored, key=lambda x: -x[col])
        i = 0
        while i < len(ordered):
            j = i + 1
            while j < len(ordered) and abs(ordered[j][col] - ordered[i][col]) < 1e-9:
                j += 1
            for r in ordered[i:j]:
                r[rank_col] = j            # worst rank within the tie (svrs_mvp benchmark policy)
            i = j
    conservative('SVRS', 'svrs_rank')
    conservative('SVRS_blind', 'svrs_blind_rank')
    for name, _ in ABLATION:
        conservative(name, name + '_rank')
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('tsv', help='<sample>_dev_aware_annotation.tsv (rewritten in place with SVRS columns; sorted by SVRS)')
    a = ap.parse_args()
    df = pd.read_csv(a.tsv, sep='\t', low_memory=False)
    rows = df.to_dict('records')
    apply(rows)
    out = pd.DataFrame(rows).sort_values(['SVRS', 'relevance_score'], ascending=False).reset_index(drop=True)
    out['mult_rank'] = out['relevance_score'].rank(ascending=False, method='first').astype('Int64')
    out['dev_rank'] = range(1, len(out) + 1)
    out.to_csv(a.tsv, sep='\t', index=False)
    print(f'{len(out)} rows scored; top: ' + ', '.join(f"{r.gene} {r.SVRS}" for r in out.head(5).itertuples()))


if __name__ == '__main__':
    main()
