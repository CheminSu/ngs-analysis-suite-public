#!/usr/bin/env python3
"""
Filter variants by allele frequency
Remove any variant with AF > threshold in ANY population database
"""

import sys
import csv
import argparse

def get_all_af_values(row):
    """Extract all AF values from all population databases"""
    af_fields = [
        # gnomAD exome
        'gnomADe_AF', 'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF',
        'gnomADe_EAS_AF', 'gnomADe_FIN_AF', 'gnomADe_MID_AF', 'gnomADe_NFE_AF',
        'gnomADe_REMAINING_AF', 'gnomADe_SAS_AF',
        # gnomAD genome
        'gnomADg_AF', 'gnomADg_AFR_AF', 'gnomADg_AMI_AF', 'gnomADg_AMR_AF',
        'gnomADg_ASJ_AF', 'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_MID_AF',
        'gnomADg_NFE_AF', 'gnomADg_REMAINING_AF', 'gnomADg_SAS_AF',
        # 1000 Genomes
        'AF', 'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF',
        # MAX_AF
        'MAX_AF',
    ]

    af_values = []
    for field in af_fields:
        value = row.get(field, '')
        if value and value != '.' and value != '':
            try:
                af = float(value)
                af_values.append(af)
            except ValueError:
                pass

    return af_values

def passes_af_filter(row, threshold):
    """Check if variant passes AF filter (all AFs < threshold)"""
    af_values = get_all_af_values(row)

    # If no AF data, keep the variant (unknown frequency)
    if not af_values:
        return True

    # If ANY AF >= threshold, filter out
    max_af = max(af_values)
    return max_af < threshold

def filter_by_af(input_tsv, output_tsv, af_threshold=0.01):
    """Filter variants keeping only those with all AFs < threshold"""

    print(f"Filtering variants with AF < {af_threshold} in ALL populations")
    print(f"Input:  {input_tsv}")
    print(f"Output: {output_tsv}")
    print()

    count_total = 0
    count_no_af = 0
    count_rare = 0
    count_common = 0

    with open(input_tsv) as f_in, open(output_tsv, 'w', newline='') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            count_total += 1

            # Progress indicator
            if count_total % 100000 == 0:
                print(f"Processed {count_total:,} variants... (kept {count_rare + count_no_af:,})")

            # Check AF filter
            af_values = get_all_af_values(row)

            if not af_values:
                # No AF data - keep variant
                count_no_af += 1
                writer.writerow(row)
            elif max(af_values) < af_threshold:
                # All AFs below threshold - keep variant
                count_rare += 1
                writer.writerow(row)
            else:
                # At least one AF >= threshold - filter out
                count_common += 1

    print()
    print("=" * 80)
    print("FILTERING SUMMARY")
    print("=" * 80)
    print(f"Total variants processed:     {count_total:,}")
    print(f"  - No AF data (kept):        {count_no_af:,} ({100*count_no_af/count_total:.1f}%)")
    print(f"  - Rare (AF < {af_threshold}, kept): {count_rare:,} ({100*count_rare/count_total:.1f}%)")
    print(f"  - Common (filtered out):    {count_common:,} ({100*count_common/count_total:.1f}%)")
    print()
    print(f"Total variants in output:     {count_no_af + count_rare:,}")
    print(f"Variants removed:             {count_common:,}")
    print()
    print(f"✅ Output saved to: {output_tsv}")
    print("=" * 80)

    return count_no_af + count_rare

def main():
    parser = argparse.ArgumentParser(
        description='Filter variants by allele frequency',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i input.tsv -o output.tsv
  %(prog)s -i input.tsv -o output.tsv -a 0.001

Notes:
  - Removes any variant with AF >= threshold in ANY population database
  - Checks gnomAD (exome & genome), 1000 Genomes, and MAX_AF fields
  - Keeps variants with no AF data (novel variants)
        """
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output filtered TSV file')
    parser.add_argument('-a', '--af-threshold', type=float, default=0.01,
                       help='Maximum allele frequency threshold (default: 0.01)')

    args = parser.parse_args()

    count = filter_by_af(args.input, args.output, args.af_threshold)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
