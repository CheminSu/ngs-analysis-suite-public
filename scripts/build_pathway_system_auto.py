#!/usr/bin/env python3
"""Build the auto-classification table: gene → system axis (病態軸), inferred
from Gene-Ontology annotation in dbNSFP's gene file (+ MitoCarta override).

This is the data-generation half of the two-tier ontology:
  * curated authority  → ontology/pathway_concept.py   (~1,150 genes, hand-checked)
  * auto extended layer → THIS script → data/pathway_system_auto.tsv (~10k genes, GO-derived)

The report pipeline loads the TSV and uses an auto axis ONLY when the gene has
no curated concept — every auto assignment is flagged with its source GO term
and confidence so it is never confused with a curated one.

Usage:
  python3 build_pathway_system_auto.py [--dbnsfp-gene PATH] [--mitocarta PATH] [--out PATH]

If paths are omitted the script searches the NGS tree for the dbNSFP5.3 gene
file and MitoCarta3.0 gene list.
"""
from __future__ import annotations
import argparse
import glob
import gzip
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from ontology.system_axis_crosswalk import classify_axes           # noqa: E402
from ontology.pathway_concept import SYSTEM_AXES, concepts_for_gene  # noqa: E402

_NGS_ROOT = os.path.abspath(os.path.join(_HERE, '..'))


def _find_first(patterns):
    for pat in patterns:
        hits = sorted(glob.glob(pat, recursive=True))
        if hits:
            # prefer the largest (a full file over a truncated/cached one)
            return max(hits, key=lambda p: os.path.getsize(p) if os.path.exists(p) else 0)
    return None


def _resolve_dbnsfp(arg):
    if arg:
        return arg
    return _find_first([
        os.path.join(_NGS_ROOT, '**', 'dbNSFP5.*_gene.gz'),
        os.path.join(_NGS_ROOT, '**', 'dbNSFP*_gene.gz'),
        os.path.join(_NGS_ROOT, '**', 'dbNSFP*gene*'),
    ])


def _resolve_mitocarta(arg):
    if arg:
        return arg
    return _find_first([
        os.path.join(_NGS_ROOT, '**', 'MitoCarta*_genes.txt'),
        os.path.join(_NGS_ROOT, '**', 'MitoCarta*genes*'),
    ])


def _open_maybe_gzip(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'r', encoding='utf-8', errors='replace')


def _load_mitocarta(path):
    genes = set()
    if not path or not os.path.exists(path):
        return genes
    with _open_maybe_gzip(path) as fh:
        for line in fh:
            g = line.strip().split('\t')[0].strip()
            if g and not g.lower().startswith(('symbol', 'gene', '#')):
                genes.add(g.upper())
    return genes


def build(dbnsfp_path, mitocarta_path, out_path):
    mito = _load_mitocarta(mitocarta_path)
    print(f'  MitoCarta genes: {len(mito)}')

    with _open_maybe_gzip(dbnsfp_path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        col = {name: i for i, name in enumerate(header)}
        # Required columns (dbNSFP gene schema).
        i_gene = col.get('Gene_name', 0)
        i_bp = col.get('GO_biological_process')
        i_cc = col.get('GO_cellular_component')
        i_mf = col.get('GO_molecular_function')
        i_pw = col.get('Pathway(ConsensusPathDB)')
        if i_bp is None or i_cc is None:
            raise SystemExit(f'dbNSFP gene file missing GO columns: {dbnsfp_path}')

        rows = []
        n_total = 0
        n_auto = 0
        seen = set()
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) <= max(i_gene, i_bp, i_cc, i_mf or 0, i_pw or 0):
                continue
            gene = parts[i_gene].strip().upper()
            if not gene or gene in seen or gene == '.':
                continue
            seen.add(gene)
            n_total += 1

            def _g(idx):
                if idx is None:
                    return ''
                v = parts[idx]
                return '' if v == '.' else v

            # Multi-source voting: GO (cc/bp/mf) + pathway names + MitoCarta.
            matches = classify_axes(_g(i_cc), _g(i_bp), _g(i_mf),
                                    pathway=_g(i_pw), mito=(gene in mito))
            if not matches:
                continue

            n_auto += 1
            keys = [m[0] for m in matches]
            labels = [SYSTEM_AXES[m[0]]['label'] for m in matches]
            sources = [f'{m[0]}:{m[1]}' for m in matches]
            # overall confidence = best of the matches
            conf = 'high' if any(m[2] == 'high' for m in matches) else (
                'medium' if any(m[2] == 'medium' for m in matches) else 'low')
            curated = bool(concepts_for_gene(gene))
            rows.append((gene, ' | '.join(labels), ' | '.join(keys),
                         ' | '.join(sources), conf, 'curated' if curated else 'auto_only'))

    rows.sort(key=lambda r: r[0])
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w', encoding='utf-8') as out:
        out.write('gene\tsystem_label\tsystem_key\tsource\tconfidence\tcurated_status\n')
        for r in rows:
            out.write('\t'.join(r) + '\n')

    n_curated_overlap = sum(1 for r in rows if r[5] == 'curated')
    print(f'  dbNSFP genes scanned: {n_total}')
    print(f'  auto-classified: {n_auto} ({100*n_auto/max(n_total,1):.0f}%)')
    print(f'    of which already curated: {n_curated_overlap}')
    print(f'    NEW genes the auto layer adds: {n_auto - n_curated_overlap}')
    print(f'  written: {out_path}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dbnsfp-gene', default=None)
    ap.add_argument('--mitocarta', default=None)
    ap.add_argument('--out', default=os.path.join(_HERE, 'data', 'pathway_system_auto.tsv'))
    args = ap.parse_args()

    dbnsfp = _resolve_dbnsfp(args.dbnsfp_gene)
    if not dbnsfp or not os.path.exists(dbnsfp):
        raise SystemExit('dbNSFP gene file not found; pass --dbnsfp-gene PATH')
    mitocarta = _resolve_mitocarta(args.mitocarta)
    print(f'  dbNSFP gene file: {dbnsfp}')
    print(f'  MitoCarta file:   {mitocarta or "(none)"}')
    build(dbnsfp, mitocarta, args.out)


if __name__ == '__main__':
    main()
