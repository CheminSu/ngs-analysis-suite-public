#!/usr/bin/env python3
"""
Exclude rare variants (AF < 0.01) - Keep only common variants (AF >= 0.01)
AF < 0.01のバリアントを除外（AF >= 0.01のみ保持）
"""

import sys
import csv
import argparse

def exclude_rare_variants(input_tsv, output_tsv, af_threshold=0.01):
    """Exclude variants with ALL AF values < threshold (keep AF >= threshold)"""

    print(f"Excluding rare variants (AF < {af_threshold}) from: {input_tsv}")
    print(f"Keeping only variants with at least one AF >= {af_threshold}")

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

            max_af_found = 0.0
            has_af_data = False

            for af_field in af_fields:
                af_str = row.get(af_field, '')
                if af_str and af_str != '.' and af_str != '':
                    has_af_data = True
                    try:
                        # Handle multiple values separated by semicolon
                        af_values = [float(x.strip()) for x in af_str.replace('; ', ';').split(';')
                                   if x and x != '.']
                        if af_values:
                            max_af_found = max(max_af_found, max(af_values))
                    except:
                        pass

            # Keep variant if:
            # 1. Has AF data AND at least one AF >= threshold
            # 2. OR no AF data at all (unknown frequency)
            should_keep = False

            if not has_af_data:
                # No AF data - keep it (could be novel)
                should_keep = True
            elif max_af_found >= af_threshold:
                # At least one AF >= threshold - keep it
                should_keep = True
            else:
                # All AFs < threshold - exclude it
                should_keep = False

            if should_keep:
                writer.writerow(row)
                kept_count += 1
            else:
                excluded_count += 1

    print(f"\n✅ Kept {kept_count} variants (AF >= {af_threshold} or no AF data)")
    print(f"   Excluded {excluded_count} rare variants (AF < {af_threshold})")
    print(f"   Output: {output_tsv}")

    return kept_count

def main():
    parser = argparse.ArgumentParser(
        description='Exclude rare variants (keep only AF >= threshold)'
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-a', '--af', type=float, default=0.01,
                       help='AF threshold (default: 0.01)')

    args = parser.parse_args()

    count = exclude_rare_variants(args.input, args.output, args.af)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
