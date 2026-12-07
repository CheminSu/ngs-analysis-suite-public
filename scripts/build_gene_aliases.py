#!/usr/bin/env python3
"""Build a gene-symbol alias map so the curated -opathy ontology survives HGNC
renames. VEP annotates variants with the CURRENT symbol (e.g. MMUT), but the
curated gene lists may still use an older symbol (e.g. MUT) — the mismatch
silently drops the gene to the GO-auto layer instead of its curated concept.

For every gene in dbNSFP we gather all its symbols (current Gene_name +
Gene_old_names + Gene_other_names). If ANY of those symbols is in the curated
index, we emit `alias -> curated_symbol` rows for the others. The output is
restricted to curated genes, so the file stays small.

Output: scripts/data/gene_aliases.tsv  (alias<TAB>canonical)
Usage:  python3 build_gene_aliases.py [--dbnsfp-gene PATH]
"""
from __future__ import annotations
import argparse
import glob
import gzip
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from ontology.pathway_concept import _GENE_INDEX  # noqa: E402  (curated symbols)

_NGS_ROOT = os.path.abspath(os.path.join(_HERE, '..'))


def _find_dbnsfp(arg):
    if arg:
        return arg
    hits = sorted(glob.glob(os.path.join(_NGS_ROOT, '**', 'dbNSFP5.*_gene.gz'), recursive=True)
                  or glob.glob(os.path.join(_NGS_ROOT, '**', 'dbNSFP*_gene.gz'), recursive=True))
    return max(hits, key=lambda p: os.path.getsize(p)) if hits else None


def _split(v):
    if not v or v == '.':
        return []
    return [s.strip().upper() for s in v.replace(',', ';').split(';') if s.strip()]


def build(dbnsfp_path, out_path):
    curated = set(_GENE_INDEX)
    aliases = {}  # alias -> canonical (curated)
    n_rows = 0
    with gzip.open(dbnsfp_path, 'rt', encoding='utf-8', errors='replace') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        col = {n: i for i, n in enumerate(header)}
        i_name = col.get('Gene_name', 0)
        i_old = col.get('Gene_old_names')
        i_oth = col.get('Gene_other_names')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) <= i_name:
                continue
            cur = p[i_name].strip().upper()
            if not cur or cur == '.':
                continue
            n_rows += 1
            symbols = {cur}
            if i_old is not None and i_old < len(p):
                symbols.update(_split(p[i_old]))
            if i_oth is not None and i_oth < len(p):
                symbols.update(_split(p[i_oth]))
            # which of this gene's symbols is the curated one?
            hit = symbols & curated
            if not hit:
                continue
            canonical = sorted(hit)[0]  # the curated symbol
            for s in symbols:
                if s != canonical and s not in curated:
                    # don't overwrite a symbol that is itself curated for another gene
                    aliases.setdefault(s, canonical)

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w', encoding='utf-8') as out:
        out.write('alias\tcanonical\n')
        for a in sorted(aliases):
            out.write(f'{a}\t{aliases[a]}\n')
    print(f'  dbNSFP genes scanned : {n_rows}')
    print(f'  curated symbols      : {len(curated)}')
    print(f'  alias rows written   : {len(aliases)}  → {out_path}')
    # sanity highlight
    for probe in ('MMUT', 'MUT'):
        print(f'    {probe}: alias→{aliases.get(probe, "(none)")} curated={probe in curated}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dbnsfp-gene', default=None)
    ap.add_argument('--out', default=os.path.join(_HERE, 'data', 'gene_aliases.tsv'))
    args = ap.parse_args()
    db = _find_dbnsfp(args.dbnsfp_gene)
    if not db or not os.path.exists(db):
        raise SystemExit('dbNSFP gene file not found; pass --dbnsfp-gene PATH')
    print(f'  dbNSFP gene file: {db}')
    build(db, args.out)


if __name__ == '__main__':
    main()
