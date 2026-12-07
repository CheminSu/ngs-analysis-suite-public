#!/usr/bin/env python3
"""
Filter variants where ANY AF field < threshold
どれか1つでもAF < 閾値のバリアントを抽出
"""

import sys
import csv
import argparse

def filter_any_rare(input_tsv, output_tsv, af_threshold=0.01):
    """Filter variants where at least one AF < threshold"""

    print(f"Filtering variants with ANY AF < {af_threshold} from: {input_tsv}")

    filtered_count = 0

    with open(input_tsv, 'r', encoding='utf-8') as f_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            # Check multiple AF fields
            af_fields = ['gnomADe_AF', 'gnomADg_AF', 'AF', 'MAX_AF']

            has_rare_af = False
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
                            # Check if ANY value is < threshold
                            if any(af < af_threshold for af in af_values):
                                has_rare_af = True
                                break
                    except:
                        pass

            # Include if:
            # 1. Has at least one AF < threshold
            # 2. OR no AF data at all (could be novel/rare)
            if has_rare_af or not has_any_af:
                writer.writerow(row)
                filtered_count += 1

    print(f"\n✅ Found {filtered_count} variants with ANY AF < {af_threshold} (or no AF data)")
    print(f"Output: {output_tsv}")
    return filtered_count

def main():
    parser = argparse.ArgumentParser(
        description='Filter variants where ANY AF field < threshold'
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-a', '--af', type=float, default=0.01,
                       help='AF threshold (default: 0.01)')

    args = parser.parse_args()

    count = filter_any_rare(args.input, args.output, args.af)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
