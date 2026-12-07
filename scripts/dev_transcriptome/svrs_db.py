#!/usr/bin/env python3
"""Write one run's layers into a SQLite database (the concrete "annotation DB" of the SVRS design).

Schema (all tables keyed by sample / variant_id = chr:pos:ref>alt):
  patient(sample, sex, onset, bio_window, tissues, celltypes)                      — patient layer (variant-free)
  hpo_time(sample, hpo_id, hpo_name, onset_stage, window_stages, reason)          — time-tagged HPO
  variant_predicted(sample, variant_id, gene, consequence, insilico_tier, REVEL, AlphaMissense, CADD, SpliceAI,
                    BayesDel, pred_AVI, pred_ag_splice, pred_ag_expression, pred_ag_chromatin, fetal_consequence, …)
  variant_observed(sample, variant_id, gene_tpm_relevant, exon_psi_gtex, brainspan_psi_fetal/child/adult,
                    celltype_note, dev_profile, temporal_concordance, expression_peak, trajectory)
  transcript(sample, variant_id, transcript_id, consequence, exon, mane, appris, trifid, nmd, isoform_fraction, tx_tpm)
  context_atlas(sample, variant_id, gene, source, organ_or_tissue, stage, value, unit)   — long format gene × tissue × stage
  svrs(sample, variant_id, SVRS, A, B, C, D, E, sub-scores, ablation stages, blind, ranks, consistency)
  run(sample, generated, resources_json, formula)

  python svrs_db.py <base>   (→ <base>.sqlite)
"""
from __future__ import annotations

import json
import os
import sqlite3
import sys

import pandas as pd


def write_db(base):
    tsv, txt, ctxp, xlsx = base + '.tsv', base + '.transcripts.tsv', base + '.context.json', base + '.xlsx'
    summ = pd.read_csv(tsv, sep='\t', low_memory=False)
    ctx = json.load(open(ctxp))
    sample = ctx['sample']
    dbp = base + '.sqlite'
    if os.path.exists(dbp):
        os.remove(dbp)
    con = sqlite3.connect(dbp)
    summ = pd.concat([pd.DataFrame({'sample': [sample] * len(summ), 'variant_id': summ['variant'].values}), summ.reset_index(drop=True)], axis=1)
    pred_cols = ['sample', 'variant_id', 'gene', 'gene_id', 'consequence_primary', 'primary_transcript', 'insilico_tier', 'insilico_note',
                 'REVEL', 'AlphaMissense', 'CADD', 'SpliceAI', 'BayesDel_noAF', 'pred_AVI', 'pred_ag_splice', 'pred_ag_expression',
                 'pred_ag_chromatin', 'pred_ag_polyA', 'pred_ag_top', 'pred_ag_note', 'fetal_consequence', 'fetal_transcript',
                 'fetal_tx_category', 'fetal_more_severe_than_MANE', 'fetal_novel_isoform_exonic', 'nmd_status', 'ClinVar',
                 'gnomAD_AF', 'gnomAD_EAS_AF', 'ToMMo_AF', 'cohort_recurrent']
    obs_cols = ['sample', 'variant_id', 'gene', 'disease_relevant_tissues', 'gene_tpm_relevant_tissue_max', 'gene_tpm_top_tissue_group',
                'gene_tpm_top', 'hpa_relevant', 'primary_tx_tpm_relevant', 'primary_tx_isoform_fraction_relevant',
                'exon_psi_gtex_relevant', 'exon_psi_gtex_max', 'exon_psi_gtex_min', 'brainspan_exon_psi_fetal', 'brainspan_exon_psi_child',
                'brainspan_exon_psi_adult', 'dev_profile_relevant', 'dev_peak_stage_relevant', 'celltype_note', 'temporal_concordance',
                'expression_peak', 'trajectory', 'low_expression_flags', 'phased_GT', 'phase_relation']
    svrs_cols = ['sample', 'variant_id', 'gene', 'dev_rank', 'mult_rank', 'SVRS'] + [c for c in summ.columns if c.startswith('SVRS_') or c.startswith('svrs_')
                                                                                  or c in ('A_avi', 'A_coding', 'A_splicing', 'A_regulatory', 'A_conservation')
                                                                                  or c.startswith('B_') or c.startswith('C_') or c.startswith('D_') or c.startswith('E_')] \
        + ['V_variant', 'G_gene_disease', 'T_tissue', 'D_development', 'I_isoform', 'C_celltype', 'P_phenotype', 'M_mechanism',
           'block_MolecularImpact(PREDICTED)', 'block_Spatiotemporal(OBSERVED)', 'block_PhenotypeMechanism', 'relevance_score',
           'relevance_geomean', 'blind_score', 'blind_rank', 'consistency', 'discovery_categories', 'rationale']
    for name, cols in (('variant_predicted', pred_cols), ('variant_observed', obs_cols), ('svrs', svrs_cols)):
        keep = list(dict.fromkeys(c for c in cols if c in summ.columns))
        summ[keep].to_sql(name, con, index=False)
    pd.DataFrame([{'sample': sample, 'sex': '', 'onset': ctx.get('patient_stage', ''), 'bio_window': ctx.get('bio_window', ''),
                   'tissues': ','.join(ctx.get('tissues', [])), 'celltypes': ','.join(ctx.get('celltypes', []))}]).to_sql('patient', con, index=False)
    ht = []
    for d in ctx.get('bio_window_detail', []):
        ht.append({'sample': sample, 'hpo_id': d.get('hpo_id', ''), 'hpo_name': d.get('hpo_name', ''),
                   'onset_stage': (ctx.get('patient_context_used') or {}).get('hpo_onset', {}).get(d.get('hpo_id', ''), ''),
                   'window_stages': d.get('stages', ''), 'reason': d.get('reason', '')})
    pd.DataFrame(ht, columns=['sample', 'hpo_id', 'hpo_name', 'onset_stage', 'window_stages', 'reason']).to_sql('hpo_time', con, index=False)
    if os.path.exists(txt):
        tx = pd.read_csv(txt, sep='\t', low_memory=False)
        tx.insert(0, 'sample', sample)
        tx.rename(columns={'variant': 'variant_id'}).to_sql('transcript', con, index=False)
    if os.path.exists(xlsx):
        try:
            dev = pd.read_excel(xlsx, sheet_name='Developmental_Expression')
            long = dev.melt(id_vars=[c for c in ('variant', 'gene', 'source', 'organ', 'disease_relevant', 'unit') if c in dev.columns],
                            value_vars=[c for c in ('fetal', 'neonatal', 'infant', 'child', 'adolescent', 'adult') if c in dev.columns],
                            var_name='stage', value_name='value').dropna(subset=['value'])
            long.insert(0, 'sample', sample)
            long.rename(columns={'variant': 'variant_id', 'organ': 'organ_or_tissue'}).to_sql('context_atlas', con, index=False)
            ti = pd.read_excel(xlsx, sheet_name='Tissue_Expression')
            ti.insert(0, 'sample', sample)
            ti.rename(columns={'variant': 'variant_id'}).to_sql('tissue_expression', con, index=False)
        except Exception as e:  # noqa: BLE001
            print('xlsx sheets skipped:', e)
    pd.DataFrame([{'sample': sample, 'generated': ctx.get('generated', ''), 'resources_json': json.dumps(ctx.get('resources', {}), ensure_ascii=False),
                   'formula': ctx.get('score_formula', ''), 'layers': json.dumps(ctx.get('layers', {}), ensure_ascii=False)}]).to_sql('run', con, index=False)
    for t, k in (('variant_predicted', 'variant_id'), ('variant_observed', 'variant_id'), ('svrs', 'variant_id'), ('transcript', 'variant_id'),
                 ('context_atlas', 'variant_id'), ('hpo_time', 'hpo_id')):
        try:
            con.execute(f'CREATE INDEX idx_{t} ON {t}({k})')
        except sqlite3.OperationalError:
            pass
    con.commit()
    con.close()
    return dbp


if __name__ == '__main__':
    print(write_db(sys.argv[1]))
