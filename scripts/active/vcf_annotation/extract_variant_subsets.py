#!/usr/bin/env python3
"""
Extract specific variant subsets from rare variants TSV
"""

import sys
import csv
import argparse

def get_all_af_fields():
    """List of all AF fields to check"""
    return [
        'gnomADe_AF', 'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF',
        'gnomADe_EAS_AF', 'gnomADe_FIN_AF', 'gnomADe_MID_AF', 'gnomADe_NFE_AF',
        'gnomADe_REMAINING_AF', 'gnomADe_SAS_AF',
        'gnomADg_AF', 'gnomADg_AFR_AF', 'gnomADg_AMI_AF', 'gnomADg_AMR_AF',
        'gnomADg_ASJ_AF', 'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_MID_AF',
        'gnomADg_NFE_AF', 'gnomADg_REMAINING_AF', 'gnomADg_SAS_AF',
        'AF', 'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF',
        'MAX_AF',
    ]

def has_no_af_data(row):
    """Check if variant has no AF data in any database"""
    af_fields = get_all_af_fields()

    for field in af_fields:
        value = row.get(field, '')
        if value and value != '.' and value != '':
            return False

    return True

def extract_high_moderate_impact(input_tsv, output_tsv):
    """Extract HIGH and MODERATE impact variants"""

    count = 0
    with open(input_tsv) as f_in, open(output_tsv, 'w', newline='') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            impact = row.get('IMPACT', '')
            if impact in ['HIGH', 'MODERATE']:
                writer.writerow(row)
                count += 1

    return count

def extract_compound_het(input_tsv, output_tsv):
    """Extract compound heterozygous variants (GT=1/2)"""

    count = 0
    with open(input_tsv) as f_in, open(output_tsv, 'w', newline='') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            gt = row.get('GT', '')
            if gt == '1/2' or gt == '2/1':
                writer.writerow(row)
                count += 1

    return count

def extract_homozygous_novel(input_tsv, output_tsv):
    """Extract homozygous variants with no AF data (novel variants)"""

    count = 0
    with open(input_tsv) as f_in, open(output_tsv, 'w', newline='') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            gt = row.get('GT', '')
            if gt == '1/1' and has_no_af_data(row):
                writer.writerow(row)
                count += 1

    return count

def main():
    parser = argparse.ArgumentParser(description='Extract variant subsets')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output-dir', required=True, help='Output directory')
    parser.add_argument('-p', '--prefix', default='20251107', help='Output file prefix')

    args = parser.parse_args()

    import os
    os.makedirs(args.output_dir, exist_ok=True)

    print("=" * 80)
    print("EXTRACTING VARIANT SUBSETS")
    print("=" * 80)
    print(f"Input: {args.input}")
    print(f"Output directory: {args.output_dir}")
    print()

    # 1. HIGH/MODERATE impact
    output1 = f"{args.output_dir}/{args.prefix}.HIGH_MODERATE_impact.tsv"
    print("1. Extracting HIGH and MODERATE impact variants...")
    count1 = extract_high_moderate_impact(args.input, output1)
    print(f"   ✅ {count1:,} variants saved to: {output1}")
    print()

    # 2. Compound heterozygous
    output2 = f"{args.output_dir}/{args.prefix}.compound_het.tsv"
    print("2. Extracting compound heterozygous (1/2) variants...")
    count2 = extract_compound_het(args.input, output2)
    print(f"   ✅ {count2:,} variants saved to: {output2}")
    print()

    # 3. Homozygous + no AF data (novel)
    output3 = f"{args.output_dir}/{args.prefix}.homozygous_novel.tsv"
    print("3. Extracting homozygous (1/1) variants with no AF data (novel)...")
    count3 = extract_homozygous_novel(args.input, output3)
    print(f"   ✅ {count3:,} variants saved to: {output3}")
    print()

    print("=" * 80)
    print("SUMMARY")
    print("=" * 80)
    print(f"HIGH/MODERATE impact:        {count1:,}")
    print(f"Compound heterozygous (1/2): {count2:,}")
    print(f"Homozygous novel (1/1 + no AF): {count3:,}")
    print(f"Total:                       {count1 + count2 + count3:,}")
    print("=" * 80)

if __name__ == '__main__':
    main()
