#!/usr/bin/env python3
"""
Filter variants where ALL AF fields <= threshold (exclude any AF > threshold)
全てのAF <= 閾値のバリアントのみ保持（どれか1つでもAF>閾値なら除外）
"""

import sys
import csv
import argparse

def filter_all_rare(input_tsv, output_tsv, af_threshold=0.01):
    """Keep only variants where ALL AF values <= threshold"""

    print(f"Filtering: Keep only variants with ALL AF <= {af_threshold}")
    print(f"Excluding: Any variant with at least one AF > {af_threshold}")
    print(f"Input: {input_tsv}")

    kept_count = 0
    excluded_count = 0

    with open(input_tsv, 'r', encoding='utf-8') as f_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            # Check multiple AF fields
            af_fields = ['gnomADe_AF', 'gnomADg_AF', 'AF', 'MAX_AF']

            has_high_af = False
            has_any_af = False

            for af_field in af_fields:
                af_str = row.get(af_field, '')
                if af_str and af_str != '.' and af_str != '':
                    has_any_af = True
                    try:
                        # Handle multiple values separated by semicolon
                        af_values = [float(x.strip()) for x in af_str.replace('; ', ';').split(';')
                                   if x and x != '.']
                        if af_values:
                            # Check if ANY value is > threshold
                            if any(af > af_threshold for af in af_values):
                                has_high_af = True
                                break
                    except:
                        pass

            # Keep only if:
            # 1. No AF data (could be novel/rare)
            # 2. OR all AFs <= threshold (no AF > threshold found)
            if not has_high_af:
                writer.writerow(row)
                kept_count += 1
            else:
                excluded_count += 1

    print(f"\n✅ Kept {kept_count} variants (ALL AF <= {af_threshold})")
    print(f"   Excluded {excluded_count} variants (at least one AF > {af_threshold})")
    print(f"   Output: {output_tsv}")

    return kept_count

def main():
    parser = argparse.ArgumentParser(
        description='Keep only variants where ALL AF fields <= threshold'
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-a', '--af', type=float, default=0.01,
                       help='AF threshold (default: 0.01)')

    args = parser.parse_args()

    count = filter_all_rare(args.input, args.output, args.af)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
