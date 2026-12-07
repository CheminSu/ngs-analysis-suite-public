#!/usr/bin/env python3
"""Conventional vs development-aware ranking — the PoC primary endpoint.

For every sample with dev_transcriptome output, compare:
  conventional rank  = integrated report 'Ranking' sheet rank (Exomiser / RankVar ranks also reported)
  dev-aware rank     = dev_rank in <sample>_dev_aware_annotation.tsv

Outputs (in the cohort dir, or --out):
  cohort_ranking_comparison.tsv   one row per (sample, variant) with both ranks, Δrank, categories, known-gene flag
  cohort_ranking_summary.tsv      per sample: n, top-10 overlap, Spearman ρ, #rescued (conv >20 → dev ≤10),
                                  #demoted (conv ≤10 → dev >20), known gene ranks
  cohort_ranking_summary.md

Known/causal genes are read from patient_context.json ("known_genes": ["FBN1"]) or, as a
fallback, from the sample directory name (e.g. SAMPLE_1).
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re

import numpy as np
import pandas as pd


def find_outputs(cohort_dir):
    hits = []
    for d in sorted(os.listdir(cohort_dir)):
        full = os.path.join(cohort_dir, d)
        if not os.path.isdir(full):
            continue
        r = os.path.join(full, 'Result') if os.path.isdir(os.path.join(full, 'Result')) else full
        tsvs = glob.glob(os.path.join(r, 'dev_transcriptome', '*_dev_aware_annotation.tsv'))
        if tsvs:
            hits.append((d, r, tsvs[0]))
    return hits


def known_genes(d, r):
    pc = os.path.join(r, 'dev_transcriptome', 'patient_context.json')
    if os.path.exists(pc):
        try:
            kg = json.load(open(pc)).get('known_genes') or []
            if kg:
                return [g.strip() for g in kg if g.strip()]
        except Exception:  # noqa: BLE001
            pass
    m = re.findall(r'[A-Z][A-Z0-9]{2,}(?:-[A-Z0-9]+)?', d.replace('BMLWES', '').replace('IK', ''))
    return [g for g in m if not g.startswith('N7') and not g.startswith('BML')]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cohort_dir', nargs='?', default='/data/extradrive21/BML_WES_Singleton')
    ap.add_argument('--out')
    a = ap.parse_args()
    out = a.out or a.cohort_dir
    rows, summ = [], []
    for d, r, tsv in find_outputs(a.cohort_dir):
        df = pd.read_csv(tsv, sep='\t', low_memory=False)
        if 'dev_rank' not in df.columns:
            continue
        conv = pd.to_numeric(df.get('report_rank'), errors='coerce')
        n = len(df)
        # conventional order: report rank where present, else after all ranked ones (keep dev order among them)
        conv_full = conv.fillna(conv.max() + 1 if conv.notna().any() else n).values
        dev = df['dev_rank'].values
        kg = known_genes(d, r)
        top_conv = set(df.index[np.argsort(conv_full, kind='stable')[:10]])
        top_dev = set(df.index[:10])
        ranked = conv.notna()
        rho = float(pd.Series(dev[ranked]).corr(pd.Series(conv[ranked].values), method='spearman')) if ranked.sum() > 5 else float('nan')
        rescued = df[(conv > 20) & (df['dev_rank'] <= 10)]
        demoted = df[(conv <= 10) & (df['dev_rank'] > 20)]
        kg_rows = df[df['gene'].isin(kg)] if kg else df.iloc[0:0]
        for i, rr in df.iterrows():
            rows.append({'sample_dir': d, 'sample': os.path.basename(tsv).replace('_dev_aware_annotation.tsv', ''),
                         'gene': rr['gene'], 'variant': rr['variant'], 'consequence': rr['consequence_primary'],
                         'dev_rank': rr['dev_rank'], 'blind_rank': rr.get('blind_rank', ''), 'conventional_rank': conv.iloc[i] if pd.notna(conv.iloc[i]) else '',
                         'exomiser_pheno': rr.get('exomiser_pheno_score', ''), 'rankvar_rank': rr.get('rankvar_rank', ''),
                         'delta_rank(conv-dev)': (conv.iloc[i] - rr['dev_rank']) if pd.notna(conv.iloc[i]) else '',
                         'report_tier': rr.get('report_tier', ''), 'ClinVar': rr.get('ClinVar', ''),
                         'insilico_tier': rr.get('insilico_tier', ''), 'discovery_categories': rr.get('discovery_categories', ''),
                         'consistency': rr.get('consistency', ''), 'relevance_geomean': rr.get('relevance_geomean', ''),
                         'known_gene': 'YES' if rr['gene'] in kg else ''})
        summ.append({'sample_dir': d, 'n_variants': n, 'n_with_conventional_rank': int(ranked.sum()),
                     'top10_overlap': len(top_conv & top_dev), 'spearman_rho': round(rho, 3) if rho == rho else '',
                     'n_rescued(conv>20→dev≤10)': len(rescued), 'rescued_genes': ';'.join(rescued['gene'].astype(str).head(10)),
                     'n_demoted(conv≤10→dev>20)': len(demoted), 'demoted_genes': ';'.join(demoted['gene'].astype(str).head(10)),
                     'known_genes': ';'.join(kg),
                     'known_gene_ranks(dev/blind/conv)': ';'.join(f"{x.gene}:{int(x.dev_rank)}/{'' if pd.isna(getattr(x, 'blind_rank', float('nan'))) else int(x.blind_rank)}/{'' if pd.isna(conv.loc[x.Index]) else int(conv.loc[x.Index])}"
                                                            for x in kg_rows.itertuples()),
                     'n_high_consistency': int((df['consistency'] == '高整合').sum()),
                     'n_with_discovery_category': int(df['discovery_categories'].fillna('').astype(bool).sum()) if 'discovery_categories' in df else 0})
    comp = pd.DataFrame(rows)
    sm = pd.DataFrame(summ)
    comp.to_csv(os.path.join(out, 'cohort_ranking_comparison.tsv'), sep='\t', index=False)
    sm.to_csv(os.path.join(out, 'cohort_ranking_summary.tsv'), sep='\t', index=False)
    lines = ['# Conventional vs development-aware ranking', '',
             '| sample | n | top-10 overlap | Spearman ρ | rescued (conv>20→dev≤10) | demoted (conv≤10→dev>20) | known gene dev/blind/conv rank | 高整合 | category flagged |',
             '|---|---|---|---|---|---|---|---|---|']
    for r in sm.to_dict('records'):
        lines.append(f"| {r['sample_dir']} | {r['n_variants']} | {r['top10_overlap']}/10 | {r['spearman_rho']} | {r['n_rescued(conv>20→dev≤10)']} ({r['rescued_genes']}) | "
                     f"{r['n_demoted(conv≤10→dev>20)']} ({r['demoted_genes']}) | {r['known_gene_ranks(dev/blind/conv)']} | {r['n_high_consistency']} | {r['n_with_discovery_category']} |")
    with open(os.path.join(out, 'cohort_ranking_summary.md'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
