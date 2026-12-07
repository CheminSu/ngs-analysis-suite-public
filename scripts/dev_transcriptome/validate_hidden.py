#!/usr/bin/env python3
"""Validation on solved cases: hide the causal variant's labels and measure how each method ranks it.

For every sample with known_genes (patient_context.json "known_genes" or directory name), the
causal variant(s) = rows of that gene with the best rank. Metrics per method: Top-1/3/5/10 hit
rate, MRR, median rank, over samples. Methods = conventional (report Ranking), multiplicative
relevance, SVRS ablation stages (baseline … full) and SVRS blind (ClinVar/Tier/Exomiser/RankVar hidden).

  python validate_hidden.py [cohort_dir] [--out DIR]
  → validation_hidden_known.tsv / .md
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd

from compare_rankings import find_outputs, known_genes
from svrs import ABLATION


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cohort_dir', nargs='?', default='/data/extradrive21/BML_WES_Singleton')
    ap.add_argument('--out')
    a = ap.parse_args()
    out = a.out or a.cohort_dir
    methods = ['conventional', 'mult_rank', 'blind_rank'] + [n + '_rank' for n, _ in ABLATION] + ['svrs_blind_rank']
    per = []
    for d, r, tsv in find_outputs(a.cohort_dir):
        kg = known_genes(d, r)
        if not kg:
            continue
        df = pd.read_csv(tsv, sep='\t', low_memory=False)
        if 'SVRS' not in df.columns:
            continue
        df['conventional'] = pd.to_numeric(df.get('report_rank'), errors='coerce')
        sub = df[df['gene'].isin(kg)]
        if sub.empty:
            per.append({'sample': d, 'known_genes': ';'.join(kg), 'note': '候補集合に無し'})
            continue
        row = {'sample': d, 'known_genes': ';'.join(kg), 'n': len(df)}
        for m in methods:
            if m not in df.columns:
                row[m] = np.nan
                continue
            v = pd.to_numeric(sub[m], errors='coerce').min()
            row[m] = v
        per.append(row)
    pdf = pd.DataFrame(per)
    pdf.to_csv(os.path.join(out, 'validation_hidden_known.tsv'), sep='\t', index=False)
    lines = ['# Hidden-causal-variant validation (solved cases)', '',
             f'samples with known gene: {len(pdf)}', '',
             '| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR | median rank | n evaluable |', '|---|---|---|---|---|---|---|---|']
    for m in methods:
        if m not in pdf.columns:
            continue
        v = pd.to_numeric(pdf[m], errors='coerce').dropna()
        if v.empty:
            continue
        lines.append(f'| {m} | {(v <= 1).mean():.0%} | {(v <= 3).mean():.0%} | {(v <= 5).mean():.0%} | {(v <= 10).mean():.0%} | '
                     f'{(1 / v).mean():.3f} | {v.median():.0f} | {len(v)} |')
    lines += ['', '## per sample (rank of the best known-gene variant)', '',
              '| sample | genes | ' + ' | '.join(methods) + ' |', '|---|---|' + '---|' * len(methods)]
    for r in pdf.to_dict('records'):
        lines.append(f"| {r['sample']} | {r['known_genes']} | " + ' | '.join(
            '' if pd.isna(r.get(m, np.nan)) else f"{int(r[m])}" for m in methods) + ' |')
    with open(os.path.join(out, 'validation_hidden_known.md'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
