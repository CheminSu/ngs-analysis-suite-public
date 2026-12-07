#!/usr/bin/env python3
"""Export one dev_aware_annotate run as an svrs_mvp input bundle (6 TSV + dataset/config + labels).

Bridges this pipeline's real reference layers (GTEx / BrainSpan / evodevo / VEP transcripts / patient
window) into the strict, provenance-first schema of svrs_mvp (~/デスクトップ/svrs_mvp), whose stated
largest gap is "shaping paediatric/developmental reference RNA into transcript/feature/tissue/stage keys".

  python export_mvp_bundle.py <base> --out <bundle_dir> [--assume-reviewed] [--case-id ID]

Mapping decisions (recorded in dataset.json):
  stage: fetal→mid_fetal (BrainSpan fetal donors are 8–26 pcw, dominated by 12–24), neonatal, infant, child,
         adolescent→child (MVP has no adolescent), adult; GTEx = adult (bulk)
  tissue_id: this pipeline's tissue groups (brain, kidney, …); cell_type_id: 'bulk'
  feature_id: <versioned transcript>:exon:<n> of the VEP EXON field (variant-containing exon)
  exon_psi: BrainSpan (exon RPKM / gene RPKM, coordinate-matched, reference_derived) and GTEx transcript-derived
            PSI proxy (reference_derived); transcript_fraction: GTEx RSEM (reference_derived)
  baseline_rank: integrated-report Ranking rank (contains AlphaMissense → baseline_contains_alpha_family=true);
                 candidates without a Ranking row get max_rank+1 (tie; recorded)
Labels (known_genes) are written to labels.tsv OUTSIDE the bundle directory, never into ranking inputs.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import resources as R  # noqa: E402

STAGE_MAP = {'fetal': 'mid_fetal', 'neonatal': 'neonatal', 'infant': 'infant', 'child': 'child', 'adolescent': 'child', 'adult': 'adult'}


def _s(x):
    return '' if x is None or (isinstance(x, float) and math.isnan(x)) else str(x)


def _f(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('base')
    ap.add_argument('--out', required=True)
    ap.add_argument('--case-id')
    ap.add_argument('--assume-reviewed', action='store_true', help='mark auto-inferred windows as reviewed (testing only)')
    ap.add_argument('--max-candidates', type=int, default=0)
    a = ap.parse_args()
    base = a.base
    summ = pd.read_csv(base + '.tsv', sep='\t', low_memory=False)
    tx = pd.read_csv(base + '.transcripts.tsv', sep='\t', low_memory=False)
    ctx = json.load(open(base + '.context.json'))
    xl = pd.ExcelFile(base + '.xlsx')
    dev = xl.parse('Developmental_Expression')
    tis = xl.parse('Tissue_Expression')
    versions = ctx.get('resources', {})
    counts = {}
    cp = os.path.join(R.RES_DIR, 'sample_counts.json')
    if os.path.exists(cp):
        counts = json.load(open(cp))
    case = a.case_id or ctx['sample']
    pctx = ctx.get('patient_context_used') or {}
    pcf = os.path.join(os.path.dirname(base), 'patient_context.json')
    if os.path.exists(pcf):
        try:
            pctx = {**json.load(open(pcf)), **pctx}
        except Exception:  # noqa: BLE001
            pass
    # VEP 115 here runs without --transcript_version → take versions from GENCODE v44 (same Ensembl lineage);
    # transcripts absent from v44 are exported unversioned-skipped (MVP refuses unversioned IDs)
    txv = R.load('gencode_v44_tx')
    ver = {} if txv is None else dict(zip(txv['transcript_id'], txv['transcript_version']))
    reviewed = bool(pctx.get('hpo_onset') or pctx.get('window') or pctx.get('onset')) or a.assume_reviewed
    os.makedirs(a.out, exist_ok=True)
    if a.max_candidates:
        summ = summ.head(a.max_candidates)

    # ── candidates ──
    conv = pd.to_numeric(summ.get('report_rank'), errors='coerce')
    fill = int(conv.max()) + 1 if conv.notna().any() else 1
    cands, cid_of = [], {}
    seen_var = set()
    for i, r in summ.iterrows():
        gsym = _s(r.get('gene')) or _s(r.get('gene_id'))
        if not gsym:
            continue                                   # MVP requires gene_symbol; unassigned variants are not candidates
        chrom = 'chrM' if str(r['chr']) in ('chrMT', 'MT', 'M') else str(r['chr'])
        vkey = (chrom, int(r['pos']), r['ref'], r['alt'])
        if vkey in seen_var:
            continue                                   # one candidate per exact variant (MVP: unique variant × gene × disease)
        seen_var.add(vkey)
        cid = f'{case}_V{i + 1:04d}'
        cid_of[r['variant']] = cid
        mnote = _s(r.get('mechanism_note'))
        M = _f(r.get('M_mechanism'))
        moi = _s(r.get('MOI')).upper()
        zyg = _s(r.get('zygosity')).lower() or _s(r.get('GT'))
        het = zyg.startswith('het') or zyg in ('0/1', '0|1', '1|0')
        if 'DN/GOF → LoF では説明しにくい' in mnote:
            mech = 'conflict'
        elif M is not None and M >= 0.7:
            mech = 'compatible'
        else:
            mech = 'unknown'
        if ('AR' in moi or 'XLR' in moi) and 'AD' not in moi and het and 'trans' not in _s(r.get('phase_relation')):
            inh = 'unknown'          # second hit undetected ≠ proven conflict
        elif moi:
            inh = 'compatible'
        else:
            inh = 'unknown'
        qc = 'review' if _s(r.get('cohort_recurrent')) else 'pass'
        cands.append({'candidate_id': cid, 'case_id': case, 'assembly': 'GRCh38', 'chrom': chrom, 'pos': int(r['pos']),
                      'ref': r['ref'], 'alt': r['alt'], 'gene_id': _s(r.get('gene_id')) or gsym, 'gene_symbol': gsym,
                      'disease_id': (_s(r.get('disease'))[:60] or 'UNSPECIFIED').replace('\t', ' ') or 'UNSPECIFIED',
                      'baseline_rank': int(conv.iloc[i]) if pd.notna(conv.iloc[i]) else fill,
                      'inheritance_status': inh, 'mechanism_status': mech, 'qc_status': qc})
    cdf = pd.DataFrame(cands)
    # MVP forbids duplicate variant × gene × disease hypotheses → make disease_id unique per candidate if needed
    dup = cdf.duplicated(subset=['chrom', 'pos', 'ref', 'alt', 'gene_id', 'disease_id'], keep=False)
    cdf.loc[dup, 'disease_id'] = cdf.loc[dup, 'disease_id'] + '_' + cdf.loc[dup, 'candidate_id']
    cdf['disease_id'] = cdf['disease_id'].str.replace(r'[^A-Za-z0-9_.:/+\-]', '_', regex=True)
    cdf.to_csv(os.path.join(a.out, 'candidates.tsv'), sep='\t', index=False)

    # ── annotations (per versioned transcript) ──
    ann = []
    vep_release = 'VEP115_GENCODE49'
    for _, t in tx.iterrows():
        cid = cid_of.get(t['variant'])
        if not cid:
            continue
        tv = _s(t.get('transcript_version'))
        if '.' not in tv:
            tv = ver.get(_s(t.get('transcript_id')), '')
        if not tv or '.' not in tv:
            continue
        ex = _s(t.get('exon'))
        feat = f'{tv}:exon:{ex.split("/")[0]}' if ex and '/' in ex else ''
        ann.append({'annotation_id': f'{cid}_{tv}', 'candidate_id': cid, 'transcript_id': tv, 'feature_id': feat,
                    'consequence': _s(t.get('consequence')), 'link_confidence': 1.0 if _s(t.get('primary')) == 'YES' else 0.7,
                    'source': 'VEP', 'release': vep_release})
    adf = pd.DataFrame(ann).drop_duplicates('annotation_id')
    adf.to_csv(os.path.join(a.out, 'annotations.tsv'), sep='\t', index=False)
    prim_tx = {r['variant']: r['primary_transcript'] for _, r in summ.iterrows()}
    prim_feat = {}
    for _, t in adf.iterrows():
        pass
    for _, t in tx.iterrows():
        if _s(t.get('primary')) == 'YES' and t['variant'] in cid_of:
            ex = _s(t.get('exon'))
            tv = _s(t.get('transcript_version'))
            if '.' not in tv:
                tv = ver.get(_s(t.get('transcript_id')), '')
            if not tv:
                continue
            prim_feat[t['variant']] = (tv, f'{tv}:exon:{ex.split("/")[0]}' if ex and '/' in ex else '')

    # ── phenotypes & windows ──
    ph = []
    for j, h in enumerate(ctx.get('hpo_detail', [])):
        onset = (pctx.get('hpo_onset') or {}).get(h['hpo_id'], '')
        ph.append({'phenotype_id': f'{case}_P{j + 1}', 'case_id': case, 'hpo_id': h['hpo_id'], 'present': 'true',
                   'onset_clock': 'hpo_onset' if onset else 'unknown', 'onset_value': onset, 'source': 'samplesheet/patient_context'})
    pdf = pd.DataFrame(ph, columns=['phenotype_id', 'case_id', 'hpo_id', 'present', 'onset_clock', 'onset_value', 'source'])
    pdf.to_csv(os.path.join(a.out, 'phenotypes.tsv'), sep='\t', index=False)
    win = []
    ww = ctx.get('bio_window_weights') or {}
    tissues = ctx.get('tissues') or []
    core = [s for s, w in ww.items() if w >= 1.0]
    stages = [STAGE_MAP[s] for s in core if s in STAGE_MAP]
    stages = list(dict.fromkeys(stages))
    n = len(tissues) * len(stages)
    for t in tissues:
        for s in stages:
            win.append({'window_id': f'{case}_{t}_{s}', 'case_id': case, 'tissue_id': t, 'cell_type_id': 'bulk', 'stage': s,
                        'weight': round(1.0 / n, 4) if n else 0, 'confidence': 1.0 if reviewed else 0.7,
                        'review_status': 'reviewed' if reviewed else 'unreviewed',
                        'phenotype_ids': ';'.join(pdf['phenotype_id']),
                        'rationale': 'HPO→organ system→tissue group; HPO→developmental window (context_window.py); ' + ('reviewed patient_context' if reviewed else 'AUTO-INFERRED, not reviewed')})
    wdf = pd.DataFrame(win, columns=['window_id', 'case_id', 'tissue_id', 'cell_type_id', 'stage', 'weight', 'confidence', 'review_status', 'phenotype_ids', 'rationale'])
    if len(wdf) and wdf['weight'].sum() > 1:
        wdf['weight'] = (wdf['weight'] / wdf['weight'].sum()).round(4)
        wdf.loc[wdf.index[-1], 'weight'] -= max(0.0, round(wdf['weight'].sum() - 1, 4))
    wdf.to_csv(os.path.join(a.out, 'windows.tsv'), sep='\t', index=False)

    # ── context (reference usage summaries) ──
    obs = []
    bs_n = counts.get('brainspan_donors_per_stage', {})
    gt_n = counts.get('gtex_rnaseq_samples_per_tissue', {})
    seen = set()
    def add(**kw):
        key = (kw['gene_id'], kw['transcript_id'], kw['feature_id'], kw['tissue_id'], kw['cell_type_id'], kw['stage'], kw['metric'], kw['source'], kw['release'])
        if key in seen:
            return
        seen.add(key)
        kw['observation_id'] = f'OBS{len(obs) + 1:06d}'
        obs.append(kw)
    gid_of = {r['variant']: (_s(r.get('gene_id')) or _s(r.get('gene'))) for _, r in summ.iterrows()}
    for _, d in dev.iterrows():
        v = d['variant']
        if v not in cid_of or d['source'] != 'BrainSpan' or 'exon PSI' not in _s(d['organ']):
            continue
        tv, feat = prim_feat.get(v, ('', ''))
        if not feat:
            continue
        for st_my, st_mvp in STAGE_MAP.items():
            val = _f(d.get(st_my))
            if val is None:
                continue
            add(assembly='GRCh38', gene_id=gid_of[v], transcript_id=tv, feature_id=feat, tissue_id='brain', cell_type_id='bulk',
                stage=st_mvp, metric='exon_psi', value=round(min(1.0, val), 4), evidence_class='reference_derived', assay='bulk_rna_seq',
                metric_method='exon_RPKM_over_gene_RPKM_coordinate_matched_hg19to38_liftover', n_samples=int(bs_n.get({'mid_fetal': 'mid_fetal'}.get(st_mvp, st_mvp), 0)),
                quality=1.0, source='BrainSpan', release=_s(versions.get('BrainSpan')))
    for _, t in tis.iterrows():
        v = t['variant']
        if v not in cid_of:
            continue
        tv, feat = prim_feat.get(v, ('', ''))
        g = t['tissue_group']
        n_s = int(sum(gt_n.get(c, 0) for c in R.TISSUE_GROUPS.get(g, {}).get('gtex', [])))
        psi = _f(t.get('variant_exon_psi_proxy'))
        if psi is not None:
            psi = min(1.0, psi)
        if psi is not None and feat:
            add(assembly='GRCh38', gene_id=gid_of[v], transcript_id=tv, feature_id=feat, tissue_id=g, cell_type_id='bulk', stage='adult',
                metric='exon_psi', value=round(psi, 4), evidence_class='reference_derived', assay='bulk_rna_seq',
                metric_method='sum_TPM_transcripts_containing_exon_over_sum_TPM_transcripts_spanning_locus_RSEM_GENCODEv26', n_samples=n_s,
                quality=1.0, source='GTEx', release=_s(versions.get('GTEx')))
        fr = _f(t.get('primary_tx_isoform_fraction'))
        if fr is not None:
            fr = min(1.0, fr)       # RSEM tx TPM can marginally exceed the summed gene TPM (rounding / PAR duplicates)
        if fr is not None and tv:
            add(assembly='GRCh38', gene_id=gid_of[v], transcript_id=tv, feature_id='', tissue_id=g, cell_type_id='bulk', stage='adult',
                metric='transcript_fraction', value=round(fr, 4), evidence_class='reference_derived', assay='bulk_rna_seq',
                metric_method='RSEM_transcript_TPM_over_gene_TPM_median_per_tissue', n_samples=n_s, quality=1.0, source='GTEx', release=_s(versions.get('GTEx')))
        tpm = _f(t.get('gene_tpm_gtex_mean'))
        if tpm is not None:
            add(assembly='GRCh38', gene_id=gid_of[v], transcript_id='', feature_id='', tissue_id=g, cell_type_id='bulk', stage='adult',
                metric='gene_tpm', value=round(tpm, 3), evidence_class='reference_observed', assay='bulk_rna_seq', metric_method='RNASeQC_median_TPM',
                n_samples=n_s, quality=1.0, source='GTEx', release=_s(versions.get('GTEx')))
    cols = ['observation_id', 'assembly', 'gene_id', 'transcript_id', 'feature_id', 'tissue_id', 'cell_type_id', 'stage', 'metric', 'value',
            'evidence_class', 'assay', 'metric_method', 'n_samples', 'quality', 'source', 'release']
    pd.DataFrame(obs, columns=cols).to_csv(os.path.join(a.out, 'context.tsv'), sep='\t', index=False)

    # ── predictions (AVI) ──
    preds = []
    for _, r in summ.iterrows():
        if r['variant'] not in cid_of:
            continue
        avi = _f(r.get('pred_AVI'))
        snv = len(r['ref']) == 1 and len(r['alt']) == 1
        preds.append({'prediction_id': f'PRED_{cid_of[r["variant"]]}', 'assembly': 'GRCh38', 'chrom': 'chrM' if str(r['chr']) in ('chrMT', 'MT', 'M') else str(r['chr']), 'pos': int(r['pos']), 'ref': r['ref'], 'alt': r['alt'],
                      'source': 'AlphaGenomeAtlas', 'release': 'ATLAS_2026-09' if avi is not None else 'NOT_QUERIED',
                      'score_name': 'AVI', 'raw_score': avi if avi is not None else '',
                      'status': 'ok' if avi is not None else ('not_queried' if snv else 'unsupported'), 'evidence_class': 'predicted', 'attribution_json': '{}'})
    pd.DataFrame(preds).to_csv(os.path.join(a.out, 'predictions.tsv'), sep='\t', index=False)

    json.dump({'schema_version': '0.1', 'dataset_kind': 'research',
               'baseline_source': 'ngs-analysis-suite singleton_v2 integrated report Ranking (includes AlphaMissense/REVEL/CADD/SpliceAI); missing rows tied at max+1',
               'baseline_contains_alpha_family': True, 'patient_windows_frozen_before_variant_review': not a.assume_reviewed and reviewed,
               'exported_from': base, 'stage_map': STAGE_MAP, 'note': 'Exported by export_mvp_bundle.py; windows auto-inferred unless patient_context reviewed'},
              open(os.path.join(a.out, 'dataset.json'), 'w'), indent=2, ensure_ascii=False)
    json.dump({'context_max_effective_rank_fold': 5.0, 'avi_max_effective_rank_fold': 2.0, 'min_samples': 3, 'min_quality': 0.5,
               'usage_metric_priority': ['exon_psi', 'transcript_fraction', 'junction_fraction'],
               'context_source_priority': ['BrainSpan', 'GTEx'],
               'parameter_status': 'UNTRAINED HEURISTIC. No validated weights, thresholds or diagnostic-yield claim.'},
              open(os.path.join(a.out, 'config.json'), 'w'), indent=2)
    kg = pctx.get('known_genes') or []
    # one causal candidate per known gene: the best-ranked variant of that gene (labels are NOT ranking inputs)
    lab = []
    for g in kg:
        sub = summ[summ['gene'] == g]
        if len(sub):
            best = sub.sort_values('dev_rank').iloc[0]
            lab.append({'case_id': case, 'diagnosis_id': f'{case}_DX_{g}', 'candidate_id': cid_of[best['variant']]})
    labp = os.path.join(os.path.dirname(a.out.rstrip('/')), os.path.basename(a.out.rstrip('/')) + '_labels.tsv')
    pd.DataFrame(lab, columns=['case_id', 'diagnosis_id', 'candidate_id']).to_csv(labp, sep='\t', index=False)
    print(f'bundle: {a.out} — candidates {len(cdf)}, annotations {len(adf)}, windows {len(wdf)} ({"reviewed" if reviewed else "unreviewed"}), context {len(obs)}, labels {len(lab)} → {labp}')


if __name__ == '__main__':
    main()
