#!/usr/bin/env python3
"""Pivot HLA-LA bestguess (one row per allele/chromosome) into a per-locus
summary: Locus, Allele1, Allele2, Confidence (= min Q1 of the two alleles).

The HLA-LA R1_bestguess_G.txt lists two rows per locus (chromosome 1 and 2). The
previous module awk emitted those raw, giving two mislabelled rows per locus
(26 rows for 13 loci); this collapses them to one row per locus.

Usage: hla_summary_pivot.py <R1_bestguess_G.txt> <out_summary.tsv>
"""
import csv
import sys

LOCUS_ORDER = ['A', 'B', 'C', 'DRB1', 'DRB3', 'DRB4', 'DRB5',
               'DQA1', 'DQB1', 'DPA1', 'DPB1', 'E', 'F', 'G']


def main() -> None:
    res, out = sys.argv[1], sys.argv[2]
    rows, order = {}, []
    with open(res) as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader, None)  # header
        for row in reader:
            if len(row) < 6:
                continue
            loc, allele, q1 = row[0], row[2], row[3]
            if loc not in rows:
                rows[loc] = []
                order.append(loc)
            rows[loc].append((allele, q1))
    ordered = [l for l in LOCUS_ORDER if l in rows] + [l for l in order if l not in LOCUS_ORDER]
    with open(out, 'w') as o:
        o.write('Locus\tAllele1\tAllele2\tConfidence\n')
        for loc in ordered:
            a = rows[loc]
            a1 = 'HLA-' + a[0][0]
            a2 = 'HLA-' + a[1][0] if len(a) > 1 else ''
            try:
                conf = round(min(float(x[1]) for x in a), 3)
            except ValueError:
                conf = a[0][1]
            o.write(f'{loc}\t{a1}\t{a2}\t{conf}\n')


if __name__ == '__main__':
    main()
