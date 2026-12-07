#!/usr/bin/env python3
"""Extract a Gene/Diplotype/Phenotype/Drugs summary TSV from a PharmCAT HTML
report. Fallback for when PharmCAT does not emit the structured .report.json
(some jar invocations produce HTML only), which otherwise leaves the pipeline's
pgx_summary.tsv empty even though the calls exist in the HTML.

Usage: pharmcat_html_summary.py <pharmcat_report.html> <out_summary.tsv>
"""
from __future__ import annotations

import re
import sys
import warnings

import pandas as pd

warnings.filterwarnings('ignore')

_GENE_RE = re.compile(r'^([A-Z][A-Z0-9]{1,9})\b')
_PHENO = [
    'Ultrarapid Metabolizer', 'Rapid Metabolizer', 'Likely Intermediate Metabolizer',
    'Likely Poor Metabolizer', 'Normal Metabolizer', 'Intermediate Metabolizer',
    'Poor Metabolizer', 'Normal Function', 'Possible Decreased Function',
    'Decreased Function', 'Increased Function', 'Poor Function', 'Indeterminate',
    'Uncertain Susceptibility', 'Malignant Hyperthermia Susceptibility',
    'ivacaftor non-responsive in CF patients', 'ivacaftor responsive in CF patients',
    'Favorable Response Genotype', 'Unfavorable Response Genotype',
]


def _clean_diplotype(blob: str) -> str:
    """First whitespace-delimited segment is the genotype/diplotype call."""
    parts = re.split(r'\s{2,}', blob.strip())
    dip = parts[0].strip() if parts else 'N/A'
    # star alleles: drop internal spaces (*1 / *2 → *1/*2)
    if re.match(r'^\*?\d', dip) or dip.startswith('*'):
        dip = re.sub(r'\s*/\s*', '/', dip).replace(' ', '')
    return dip or 'N/A'


def _phenotype(blob: str) -> str:
    for p in _PHENO:
        if p in blob:
            return p
    return 'N/A'


def extract(html_path: str) -> pd.DataFrame:
    tables = pd.read_html(html_path)
    cand = [t for t in tables
            if any(str(c) == 'Gene' for c in t.columns)
            and any('Phenotype' in str(c) for c in t.columns)]
    if not cand:
        return pd.DataFrame(columns=['Gene', 'Diplotype', 'Phenotype', 'Drugs'])
    t = cand[0]
    gcol = [c for c in t.columns if str(c) == 'Gene'][0]
    dcol = [c for c in t.columns if 'Phenotype' in str(c)][0]
    drug_col = [c for c in t.columns if str(c) == 'Drugs']
    rows, seen = [], set()
    for _, r in t.iterrows():
        m = _GENE_RE.match(str(r[gcol]).strip())
        if not m:
            continue
        gene = m.group(1)
        if gene in ('Genotype', 'Gene', 'Drugs', 'Genotypes') or gene in seen:
            continue
        blob = str(r[dcol])
        seen.add(gene)
        drugs = str(r[drug_col[0]]) if drug_col else ''
        drugs = re.sub(r'\s{2,}', ', ', drugs.strip()) if drugs and drugs != 'nan' else ''
        rows.append((gene, _clean_diplotype(blob), _phenotype(blob), drugs))
    return pd.DataFrame(rows, columns=['Gene', 'Diplotype', 'Phenotype', 'Drugs'])


def main() -> None:
    html_path, out_tsv = sys.argv[1], sys.argv[2]
    df = extract(html_path)
    df.to_csv(out_tsv, sep='\t', index=False)
    print(f'pharmcat_html_summary: {len(df)} genes → {out_tsv}')


if __name__ == '__main__':
    main()
