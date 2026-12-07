#!/usr/bin/env python3
"""
Extract High-Damage Variants from VEP-annotated VCF

Filters:
1. AlphaMissense > threshold (default 0.9) - likely pathogenic missense
2. SpliceAI > threshold (default 0.5) - significant splice impact
3. popEVE score - population-aware pathogenicity (default: likely_pathogenic or score > 0.5)
4. HGMD DM - Disease-causing mutations from HGMD Professional

Usage:
  python extract_high_damage_variants.py input.vcf.gz output_prefix [options]

Output files:
  - output_prefix_alphamissense.vcf
  - output_prefix_spliceai.vcf
  - output_prefix_popeve.vcf
  - output_prefix_hgmd_dm.vcf
"""

import sys
import gzip
import re
import argparse
from pathlib import Path

def parse_csq_header(header_line):
    """Parse VEP CSQ header to get field names"""
    match = re.search(r'Format: ([^"]+)', header_line)
    if match:
        return match.group(1).split('|')
    return []


def get_csq_value(csq_str, csq_fields, field_name):
    """Get value for a specific field from CSQ string (canonical transcript preferred)"""
    if not csq_str or not csq_fields or field_name not in csq_fields:
        return None

    field_idx = csq_fields.index(field_name)
    transcripts = csq_str.split(',')

    # Try canonical first
    canonical_idx = csq_fields.index('CANONICAL') if 'CANONICAL' in csq_fields else None

    for t in transcripts:
        parts = t.split('|')
        if canonical_idx and len(parts) > canonical_idx and parts[canonical_idx] == 'YES':
            if len(parts) > field_idx:
                val = parts[field_idx]
                if val and val != '.' and val != '':
                    return val

    # Fallback to first non-empty value
    for t in transcripts:
        parts = t.split('|')
        if len(parts) > field_idx:
            val = parts[field_idx]
            if val and val != '.' and val != '':
                return val

    return None


def get_max_spliceai(info_str, csq_str, csq_fields):
    """Get maximum SpliceAI score from INFO or CSQ"""
    max_score = 0.0

    # Check SpliceAI in INFO field
    spliceai_match = re.search(r'SpliceAI[^=]*=([^;]+)', info_str)
    if spliceai_match:
        parts = spliceai_match.group(1).split('|')
        for p in parts:
            try:
                score = float(p)
                max_score = max(max_score, score)
            except ValueError:
                pass

    # Check SpliceAI fields in CSQ
    spliceai_csq_fields = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                           'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']
    for field in spliceai_csq_fields:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            try:
                # Handle multiple values separated by &
                for v in val.split('&'):
                    if v and v != '.':
                        score = float(v)
                        max_score = max(max_score, score)
            except ValueError:
                pass

    return max_score


def get_alphamissense(csq_str, csq_fields):
    """Get AlphaMissense score"""
    am_fields = ['AlphaMissense_score', 'am_pathogenicity', 'AlphaMissense']

    for field in am_fields:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            try:
                # Handle multiple values
                for v in val.split('&'):
                    if v and v != '.':
                        return float(v)
            except ValueError:
                pass

    return 0.0


def get_popeve(csq_str, csq_fields):
    """Get popEVE score and prediction"""
    score = 0.0
    pred = ''

    # Get score
    score_val = get_csq_value(csq_str, csq_fields, 'popEVE_score')
    if score_val:
        try:
            for v in score_val.split('&'):
                if v and v != '.':
                    score = max(score, float(v))
        except ValueError:
            pass

    # Get prediction
    pred_val = get_csq_value(csq_str, csq_fields, 'popEVE_pred')
    if pred_val:
        pred = pred_val.lower()

    return score, pred


def get_hgmd_class(csq_str, csq_fields):
    """Get HGMD class - returns True if DM (Disease-causing Mutation)"""
    # Check multiple possible HGMD field names
    hgmd_fields = ['HGMD_CLASS', 'HGMDmut_CLASS', 'HGMD', 'hgmd_class']

    for field in hgmd_fields:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            # DM = Disease-causing Mutation
            # DM? = Probable disease-causing mutation
            val_upper = val.upper()
            if val_upper in ['DM', 'DM?', 'DM/DM?']:
                return True, val
            # Also check for DM in multiple values
            for v in val.split('&'):
                if v.upper() in ['DM', 'DM?']:
                    return True, v

    return False, ''


def process_vcf(input_vcf, output_prefix, am_threshold=0.9, spliceai_threshold=0.5,
                popeve_threshold=0.5, create_excel=False):
    """Process VCF and create filtered output files"""

    csq_fields = []
    header_lines = []

    am_variants = []
    spliceai_variants = []
    popeve_variants = []
    hgmd_dm_variants = []

    # Statistics
    stats = {
        'total': 0,
        'alphamissense': 0,
        'spliceai': 0,
        'popeve': 0,
        'hgmd_dm': 0
    }

    opener = gzip.open if str(input_vcf).endswith('.gz') else open
    mode = 'rt' if str(input_vcf).endswith('.gz') else 'r'

    print(f"Processing: {input_vcf}")
    print(f"Thresholds: AlphaMissense>{am_threshold}, SpliceAI>{spliceai_threshold}, popEVE>{popeve_threshold}")

    with opener(input_vcf, mode) as f:
        for line in f:
            line = line.rstrip('\n')

            # Parse CSQ header
            if line.startswith('##INFO=<ID=CSQ'):
                csq_fields = parse_csq_header(line)
                header_lines.append(line)
                continue

            # Store header lines
            if line.startswith('#'):
                header_lines.append(line)
                continue

            stats['total'] += 1

            # Parse variant
            fields = line.split('\t')
            if len(fields) < 8:
                continue

            info = fields[7]

            # Extract CSQ
            csq_match = re.search(r'CSQ=([^;]+)', info)
            csq_str = csq_match.group(1) if csq_match else ''

            # Check AlphaMissense
            am_score = get_alphamissense(csq_str, csq_fields)
            if am_score > am_threshold:
                am_variants.append(line)
                stats['alphamissense'] += 1

            # Check SpliceAI
            spliceai_score = get_max_spliceai(info, csq_str, csq_fields)
            if spliceai_score > spliceai_threshold:
                spliceai_variants.append(line)
                stats['spliceai'] += 1

            # Check popEVE
            popeve_score, popeve_pred = get_popeve(csq_str, csq_fields)
            if popeve_score > popeve_threshold or 'pathogenic' in popeve_pred:
                popeve_variants.append(line)
                stats['popeve'] += 1

            # Check HGMD DM
            is_hgmd_dm, hgmd_class = get_hgmd_class(csq_str, csq_fields)
            if is_hgmd_dm:
                hgmd_dm_variants.append(line)
                stats['hgmd_dm'] += 1

    # Write output files
    output_files = []

    # AlphaMissense
    am_output = f"{output_prefix}_alphamissense.vcf"
    with open(am_output, 'w') as f:
        for h in header_lines:
            f.write(h + '\n')
        for v in am_variants:
            f.write(v + '\n')
    output_files.append(am_output)

    # SpliceAI
    spliceai_output = f"{output_prefix}_spliceai.vcf"
    with open(spliceai_output, 'w') as f:
        for h in header_lines:
            f.write(h + '\n')
        for v in spliceai_variants:
            f.write(v + '\n')
    output_files.append(spliceai_output)

    # popEVE
    popeve_output = f"{output_prefix}_popeve.vcf"
    with open(popeve_output, 'w') as f:
        for h in header_lines:
            f.write(h + '\n')
        for v in popeve_variants:
            f.write(v + '\n')
    output_files.append(popeve_output)

    # HGMD DM
    hgmd_output = f"{output_prefix}_hgmd_dm.vcf"
    with open(hgmd_output, 'w') as f:
        for h in header_lines:
            f.write(h + '\n')
        for v in hgmd_dm_variants:
            f.write(v + '\n')
    output_files.append(hgmd_output)

    # Print statistics
    print(f"\nResults:")
    print(f"  Total variants processed: {stats['total']}")
    print(f"  AlphaMissense > {am_threshold}: {stats['alphamissense']} variants -> {am_output}")
    print(f"  SpliceAI > {spliceai_threshold}: {stats['spliceai']} variants -> {spliceai_output}")
    print(f"  popEVE pathogenic: {stats['popeve']} variants -> {popeve_output}")
    print(f"  HGMD DM: {stats['hgmd_dm']} variants -> {hgmd_output}")

    return output_files, stats


def main():
    parser = argparse.ArgumentParser(description='Extract high-damage variants from VEP VCF')
    parser.add_argument('input_vcf', help='Input VEP-annotated VCF file')
    parser.add_argument('output_prefix', help='Output prefix for filtered VCF files')
    parser.add_argument('--am-threshold', type=float, default=0.9,
                        help='AlphaMissense threshold (default: 0.9)')
    parser.add_argument('--spliceai-threshold', type=float, default=0.5,
                        help='SpliceAI threshold (default: 0.5)')
    parser.add_argument('--popeve-threshold', type=float, default=0.5,
                        help='popEVE score threshold (default: 0.5)')
    parser.add_argument('--excel', action='store_true',
                        help='Also create Excel output files')

    args = parser.parse_args()

    if not Path(args.input_vcf).exists():
        print(f"Error: Input file not found: {args.input_vcf}")
        sys.exit(1)

    output_files, stats = process_vcf(
        args.input_vcf,
        args.output_prefix,
        am_threshold=args.am_threshold,
        spliceai_threshold=args.spliceai_threshold,
        popeve_threshold=args.popeve_threshold,
        create_excel=args.excel
    )

    print("\nDone!")


if __name__ == '__main__':
    main()
