#!/usr/bin/env python3
"""
Variant Filtering Script
Filter for pathogenic and G2P variants
"""

import sys
import csv
import argparse

def filter_pathogenic(input_tsv, output_tsv):
    """Filter pathogenic variants based on multiple criteria"""

    print(f"Filtering pathogenic variants from: {input_tsv}")

    pathogenic_count = 0

    with open(input_tsv, 'r', encoding='utf-8') as f_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            is_pathogenic = False

            # Criterion 1: REVEL >= 0.5
            revel_str = row.get('REVEL_score', '')
            if revel_str and revel_str != '.':
                try:
                    revel_scores = [float(x) for x in revel_str.replace('; ', ';').split(';')
                                   if x and x != '.']
                    if revel_scores and max(revel_scores) >= 0.5:
                        is_pathogenic = True
                except:
                    pass

            # Criterion 2: ClinVar Pathogenic
            clinvar_sig = row.get('ClinVar_CLNSIG', '') or row.get('clinvar_clnsig', '')
            if any(x in clinvar_sig.lower() for x in ['pathogenic', 'likely_pathogenic']):
                is_pathogenic = True

            # Criterion 3: Meta_vote >= 5/total
            meta_vote = row.get('Meta_vote', '')
            if '/' in meta_vote:
                try:
                    pathogenic_preds, total_preds = map(int, meta_vote.split('/'))
                    if total_preds >= 5 and pathogenic_preds >= 5:
                        is_pathogenic = True
                except:
                    pass

            # Criterion 4: Traffic_light = RED
            traffic = row.get('Traffic_light', '')
            if traffic == 'RED':
                is_pathogenic = True

            if is_pathogenic:
                writer.writerow(row)
                pathogenic_count += 1

    print(f"✅ Found {pathogenic_count} pathogenic variants")
    print(f"Output: {output_tsv}")
    return pathogenic_count

def filter_g2p(input_tsv, output_tsv):
    """Filter variants with G2P annotations"""

    print(f"Filtering G2P variants from: {input_tsv}")

    g2p_count = 0

    with open(input_tsv, 'r', encoding='utf-8') as f_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            g2p_complete = row.get('G2P_complete', '')
            if g2p_complete and g2p_complete != '.':
                writer.writerow(row)
                g2p_count += 1

    print(f"✅ Found {g2p_count} G2P-associated variants")
    print(f"Output: {output_tsv}")
    return g2p_count

def main():
    parser = argparse.ArgumentParser(description='Filter variants')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-t', '--type', required=True, choices=['pathogenic', 'g2p'],
                       help='Filter type: pathogenic or g2p')

    args = parser.parse_args()

    if args.type == 'pathogenic':
        count = filter_pathogenic(args.input, args.output)
    elif args.type == 'g2p':
        count = filter_g2p(args.input, args.output)

    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
