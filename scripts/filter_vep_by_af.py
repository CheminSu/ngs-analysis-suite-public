#!/usr/bin/env python3
"""
Filter VEP-annotated VCF by allele frequency and other criteria.

Usage:
  python filter_vep_by_af.py input.vcf.gz output.vcf [--af-max 0.01] [--nhomalt-max 5] [--af-column MAX_AF]

AF Column Options (--af-column):
  - MAX_AF: VEP built-in MAX_AF (recommended, aggregates all sources)
  - gnomAD4_POPMAX: gnomAD4.1_joint_POPMAX_AF (dbNSFP)
  - gnomAD4_AF: gnomAD4.1_joint_AF (dbNSFP)
  - gnomAD_VEP: gnomADe_AF + gnomADg_AF (VEP standard)
  - ALL: Check all AF columns (most strict)

Filters on VEP/dbNSFP fields in CSQ:
  - MAX_AF (VEP built-in: maximum AF across all sources)
  - gnomAD4.1_joint_POPMAX_AF / gnomAD4.1_joint_AF
  - gnomAD4.1_joint_POPMAX_nhomalt
  - AllofUs_ALL_AF / AllofUs_POPMAX_AF
  - RegeneronME_ALL_AF
  - gnomADe_AF / gnomADg_AF (VEP standard)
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


def get_float_from_csq(csq_parts, field_idx):
    """Get float value from CSQ parts, return None if missing or invalid"""
    if field_idx is None or field_idx >= len(csq_parts):
        return None
    val = csq_parts[field_idx]
    if not val or val == '.' or val == '-':
        return None
    try:
        return float(val)
    except ValueError:
        return None


def get_int_from_csq(csq_parts, field_idx):
    """Get int value from CSQ parts, return None if missing or invalid"""
    if field_idx is None or field_idx >= len(csq_parts):
        return None
    val = csq_parts[field_idx]
    if not val or val == '.' or val == '-':
        return None
    try:
        return int(float(val))  # Handle "1.0" -> 1
    except ValueError:
        return None


def get_af_field_indices(csq_fields, af_column):
    """Get list of AF field indices based on selected column option"""
    indices = []

    if af_column == "MAX_AF":
        # VEP built-in MAX_AF only
        if 'MAX_AF' in csq_fields:
            indices.append(csq_fields['MAX_AF'])

    elif af_column == "gnomAD4_POPMAX":
        # gnomAD4.1 POPMAX AF only
        if 'gnomAD4.1_joint_POPMAX_AF' in csq_fields:
            indices.append(csq_fields['gnomAD4.1_joint_POPMAX_AF'])

    elif af_column == "gnomAD4_AF":
        # gnomAD4.1 overall AF only
        if 'gnomAD4.1_joint_AF' in csq_fields:
            indices.append(csq_fields['gnomAD4.1_joint_AF'])

    elif af_column == "gnomAD_VEP":
        # VEP standard gnomAD fields
        for field in ['gnomADe_AF', 'gnomADg_AF']:
            if field in csq_fields:
                indices.append(csq_fields[field])

    elif af_column == "ALL":
        # All available AF columns (most strict)
        for field in ['MAX_AF', 'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_AF',
                      'gnomADe_AF', 'gnomADg_AF', 'AllofUs_ALL_AF', 'AllofUs_POPMAX_AF',
                      'RegeneronME_ALL_AF']:
            if field in csq_fields:
                indices.append(csq_fields[field])

    return indices


def passes_filter(info_str, csq_fields, af_max, nhomalt_max, af_column):
    """Check if variant passes AF filter based on CSQ annotation"""
    # Extract CSQ from INFO
    csq_match = re.search(r'CSQ=([^;]+)', info_str)
    if not csq_match:
        return True  # No CSQ, pass by default

    csq_str = csq_match.group(1)

    # Get field indices based on selected AF column
    af_indices = get_af_field_indices(csq_fields, af_column)
    nhomalt_idx = csq_fields.get('gnomAD4.1_joint_POPMAX_nhomalt')

    # Check all transcripts - if ANY transcript has high AF, filter out
    overall_max_af = 0.0
    max_nhomalt = 0

    for transcript in csq_str.split(','):
        parts = transcript.split('|')

        # Check all selected AF fields
        for af_idx in af_indices:
            af_val = get_float_from_csq(parts, af_idx)
            if af_val is not None:
                overall_max_af = max(overall_max_af, af_val)

        # Check nhomalt
        nhomalt = get_int_from_csq(parts, nhomalt_idx)
        if nhomalt is not None:
            max_nhomalt = max(max_nhomalt, nhomalt)

    # Filter based on maximum AF across all transcripts and selected databases
    if overall_max_af > af_max:
        return False
    if max_nhomalt > nhomalt_max:
        return False

    return True


def filter_vcf(input_path, output_path, af_max=0.01, nhomalt_max=5, af_column="MAX_AF"):
    """Filter VCF file by AF criteria

    Note: Always outputs uncompressed VCF. Use bgzip externally for BGZF compression.
    """
    # Always output uncompressed VCF (bgzip will be used externally for proper BGZF)
    output_uncompressed = str(output_path).replace('.gz', '') if str(output_path).endswith('.gz') else str(output_path)

    # Use newline='' to prevent universal newline translation
    # This is critical because VEP can embed \r characters in header lines
    # which would otherwise be treated as line separators
    if str(input_path).endswith('.gz'):
        fin = gzip.open(input_path, 'rt', newline='', errors='replace')
    else:
        fin = open(input_path, 'r', newline='')

    fout = open(output_uncompressed, 'w', newline='')

    csq_fields = {}
    total = 0
    passed = 0

    try:
        for line in fin:
            # Parse header for CSQ fields
            if line.startswith('##INFO=<ID=CSQ'):
                csq_fields = parse_csq_header(line)
                fout.write(line)
                continue

            # Write header lines
            if line.startswith('#'):
                fout.write(line)
                continue

            # Process variant line
            total += 1
            fields = line.split('\t')
            if len(fields) < 8:
                fout.write(line)
                passed += 1
                continue

            info = fields[7]
            if passes_filter(info, csq_fields, af_max, nhomalt_max, af_column):
                fout.write(line)
                passed += 1
    finally:
        fin.close()
        fout.close()

    print(f"AF Filter (column={af_column}): {passed}/{total} variants passed (AF<={af_max}, nhomalt<={nhomalt_max})")
    return passed, total


def main():
    parser = argparse.ArgumentParser(description='Filter VEP VCF by allele frequency')
    parser.add_argument('input', help='Input VCF file (can be gzipped)')
    parser.add_argument('output', help='Output VCF file')
    parser.add_argument('--af-max', type=float, default=0.01,
                        help='Maximum allele frequency (default: 0.01)')
    parser.add_argument('--nhomalt-max', type=int, default=5,
                        help='Maximum number of homozygous alternate alleles (default: 5)')
    parser.add_argument('--af-column', type=str, default='MAX_AF',
                        choices=['MAX_AF', 'gnomAD4_POPMAX', 'gnomAD4_AF', 'gnomAD_VEP', 'ALL'],
                        help='AF column to use for filtering (default: MAX_AF)')

    args = parser.parse_args()

    filter_vcf(args.input, args.output, args.af_max, args.nhomalt_max, args.af_column)


if __name__ == '__main__':
    main()
