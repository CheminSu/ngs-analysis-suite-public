#!/usr/bin/env python3
"""
Extract ClinVar Pathogenic/Likely Pathogenic variants from VEP-annotated VCF.

Usage:
  python extract_clinvar_plp.py input.vcf.gz output.vcf.gz [--excel output.xlsx]

Searches for P/LP in:
  - VEP CSQ fields: CLIN_SIG, ClinVar_CLNSIG, clinvar_clnsig
  - INFO field: CLNSIG
"""

import sys
import gzip
import re
import argparse


def parse_csq_header(header_line):
    """Parse VEP CSQ header to get field names and indices"""
    match = re.search(r'Format: ([^"]+)', header_line)
    if match:
        fields = match.group(1).split('|')
        return {field: idx for idx, field in enumerate(fields)}
    return {}


def is_pathogenic(csq_parts, csq_fields, info_str):
    """Check if variant is Pathogenic or Likely Pathogenic"""
    # ClinVar fields to check in CSQ
    clinvar_field_names = ['CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig', 'CLNSIG']
    
    for field_name in clinvar_field_names:
        if field_name in csq_fields:
            idx = csq_fields[field_name]
            if idx < len(csq_parts):
                val = csq_parts[idx].lower()
                # Check for pathogenic, avoiding "conflicting" interpretations
                if ('pathogenic' in val or 'likely_pathogenic' in val) and 'conflicting' not in val:
                    return True
    
    # Also check INFO field for CLNSIG
    clnsig_match = re.search(r'CLNSIG=([^;]+)', info_str, re.IGNORECASE)
    if clnsig_match:
        val = clnsig_match.group(1).lower()
        if ('pathogenic' in val or 'likely_pathogenic' in val) and 'conflicting' not in val:
            return True
    
    return False


def has_plp_variant(info_str, csq_fields):
    """Check if any transcript annotation indicates P/LP"""
    # Extract CSQ from INFO
    csq_match = re.search(r'CSQ=([^;]+)', info_str)
    if not csq_match:
        # Check INFO field directly
        clnsig_match = re.search(r'CLNSIG=([^;]+)', info_str, re.IGNORECASE)
        if clnsig_match:
            val = clnsig_match.group(1).lower()
            return ('pathogenic' in val or 'likely_pathogenic' in val) and 'conflicting' not in val
        return False

    csq_str = csq_match.group(1)
    
    # Check all transcripts
    for transcript in csq_str.split(','):
        parts = transcript.split('|')
        if is_pathogenic(parts, csq_fields, info_str):
            return True
    
    return False


def extract_plp(input_path, output_path, excel_path=None):
    """Extract P/LP variants from VCF

    Note: Always outputs uncompressed VCF. Use bgzip externally for BGZF compression.
    """
    opener_in = gzip.open if str(input_path).endswith('.gz') else open
    # Always output uncompressed VCF (bgzip will be used externally for proper BGZF)
    output_uncompressed = str(output_path).replace('.gz', '') if str(output_path).endswith('.gz') else str(output_path)
    opener_out = open

    mode_in = 'rt' if str(input_path).endswith('.gz') else 'r'
    mode_out = 'w'

    csq_fields = {}
    total = 0
    plp_count = 0
    header_lines = []

    with opener_in(input_path, mode_in) as fin, opener_out(output_uncompressed, mode_out) as fout:
        for line in fin:
            # Parse header for CSQ fields
            if line.startswith('##INFO=<ID=CSQ'):
                csq_fields = parse_csq_header(line)
                header_lines.append(line)
                fout.write(line)
                continue

            # Write header lines
            if line.startswith('#'):
                header_lines.append(line)
                fout.write(line)
                continue

            # Process variant line
            total += 1
            fields = line.split('\t')
            if len(fields) < 8:
                continue

            info = fields[7]
            if has_plp_variant(info, csq_fields):
                fout.write(line)
                plp_count += 1

    print(f"ClinVar P/LP: {plp_count}/{total} variants extracted")
    
    # Generate Excel if requested
    if excel_path and plp_count > 0:
        try:
            import subprocess
            vcf_to_excel = '/home/user/NGS/scripts/vcf_to_excel.py'
            subprocess.run(['python', vcf_to_excel, output_path, excel_path], 
                         capture_output=True, check=True)
            print(f"Excel saved: {excel_path}")
        except Exception as e:
            print(f"Warning: Excel generation failed: {e}")
    
    return plp_count, total


def main():
    parser = argparse.ArgumentParser(description='Extract ClinVar P/LP variants from VEP VCF')
    parser.add_argument('input', help='Input VCF file (can be gzipped)')
    parser.add_argument('output', help='Output VCF file (can be gzipped)')
    parser.add_argument('--excel', help='Optional Excel output file')

    args = parser.parse_args()

    extract_plp(args.input, args.output, args.excel)


if __name__ == '__main__':
    main()
