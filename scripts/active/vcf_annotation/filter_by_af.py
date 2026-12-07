#!/usr/bin/env python3
"""
Filter variants by allele frequency (AF < 0.01)
"""

import sys
import csv
import argparse

def filter_by_af(input_tsv, output_tsv, af_threshold=0.01):
    """Filter variants with AF < threshold"""

    print(f"Filtering variants with AF < {af_threshold} from: {input_tsv}")

    filtered_count = 0

    with open(input_tsv, 'r', encoding='utf-8') as f_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            # Check multiple AF fields
            af_fields = ['gnomADe_AF', 'gnomADg_AF', 'AF', 'MAX_AF']

            passes_filter = True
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
                            max_af = max(af_values)
                            if max_af >= af_threshold:
                                passes_filter = False
                                break
                    except:
                        pass

            # If no AF data, keep the variant
            if passes_filter:
                writer.writerow(row)
                filtered_count += 1

    print(f"✅ Found {filtered_count} variants with AF < {af_threshold}")
    print(f"Output: {output_tsv}")
    return filtered_count

def main():
    parser = argparse.ArgumentParser(description='Filter variants by AF')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-a', '--af', type=float, default=0.01,
                       help='AF threshold (default: 0.01)')

    args = parser.parse_args()

    count = filter_by_af(args.input, args.output, args.af)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
