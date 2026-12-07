#!/usr/bin/env python3
"""
Filter VEP-annotated SpliceAI VCF files
Criteria: DS > 0.2 AND (AF < 0.01 OR AF is missing)
"""

import gzip
import re
import sys
import os

def get_max_spliceai_ds(info_field):
    """Extract max delta score from SpliceAI INFO field"""
    if 'SpliceAI=' not in info_field:
        return None

    match = re.search(r'SpliceAI=([^;]+)', info_field)
    if not match:
        return None

    max_ds = 0.0
    for ann in match.group(1).split(','):
        parts = ann.split('|')
        if len(parts) >= 6:
            try:
                # Format: ALLELE|GENE|DS_AG|DS_AL|DS_DG|DS_DL|...
                ds_ag = float(parts[2]) if parts[2] and parts[2] != '.' else 0
                ds_al = float(parts[3]) if parts[3] and parts[3] != '.' else 0
                ds_dg = float(parts[4]) if parts[4] and parts[4] != '.' else 0
                ds_dl = float(parts[5]) if parts[5] and parts[5] != '.' else 0
                ds_max = max(ds_ag, ds_al, ds_dg, ds_dl)
                if ds_max > max_ds:
                    max_ds = ds_max
            except (ValueError, IndexError):
                continue

    return max_ds

def check_af_in_csq(csq_string, header_fields):
    """Parse CSQ and extract gnomAD AF - return minimum AF found"""
    if not csq_string or not header_fields:
        return None

    min_af = float('inf')
    af_indices = []

    # Find AF-related indices in header
    for i, field in enumerate(header_fields):
        if 'AF' in field and ('gnomAD' in field or field in ['AF', 'MAX_AF', 'gnomADg_AF', 'gnomADe_AF']):
            af_indices.append((i, field))

    for transcript in csq_string.split(','):
        parts = transcript.split('|')
        for idx, field_name in af_indices:
            if idx < len(parts) and parts[idx] and parts[idx] != '.':
                try:
                    af = float(parts[idx])
                    if 0 <= af <= 1 and af < min_af:
                        min_af = af
                except ValueError:
                    continue

    return min_af if min_af != float('inf') else None

def filter_vcf(input_file, output_file, ds_threshold=0.2, af_threshold=0.01):
    """Filter VCF by SpliceAI DS and gnomAD AF"""

    total = 0
    passed = 0
    ds_only = 0
    af_only = 0
    csq_header_fields = []

    opener = gzip.open if input_file.endswith('.gz') else open
    mode = 'rt' if input_file.endswith('.gz') else 'r'

    print(f"Input: {input_file}")
    print(f"Output: {output_file}")
    print(f"Criteria: DS > {ds_threshold} AND AF < {af_threshold}")
    print()

    with opener(input_file, mode) as fin, open(output_file, 'w') as fout:
        for line in fin:
            if line.startswith('##'):
                # Parse CSQ format from header
                if 'ID=CSQ' in line:
                    format_match = re.search(r'Format: ([^"]+)', line)
                    if format_match:
                        csq_header_fields = format_match.group(1).split('|')
                        print(f"Found {len(csq_header_fields)} CSQ fields")
                        # Show AF fields
                        af_fields = [f for f in csq_header_fields if 'AF' in f]
                        print(f"AF fields: {af_fields[:10]}...")
                fout.write(line)
                continue
            elif line.startswith('#'):
                fout.write(line)
                continue

            # Skip empty lines
            line = line.strip()
            if not line:
                continue

            total += 1
            fields = line.split('\t')

            # Skip malformed lines
            if len(fields) < 8:
                continue

            info = fields[7]

            # Get max SpliceAI delta score
            max_ds = get_max_spliceai_ds(info)

            # Get gnomAD AF from CSQ
            csq_match = re.search(r'CSQ=([^;]+)', info)
            if csq_match and csq_header_fields:
                af = check_af_in_csq(csq_match.group(1), csq_header_fields)
            else:
                af = None

            # Apply filter: DS > threshold AND (AF < threshold OR AF is None/missing)
            ds_pass = max_ds is not None and max_ds > ds_threshold
            af_pass = af is None or af < af_threshold

            if ds_pass:
                ds_only += 1
            if af_pass:
                af_only += 1

            if ds_pass and af_pass:
                passed += 1
                fout.write(line + '\n')

            if total % 10000 == 0:
                print(f"  Processed: {total:,} | Passed: {passed:,}")

    print()
    print("=" * 60)
    print(f"Total variants: {total:,}")
    print(f"DS > {ds_threshold}: {ds_only:,}")
    print(f"AF < {af_threshold} (or missing): {af_only:,}")
    print(f"Passed both filters: {passed:,}")
    print(f"Filtered out: {total - passed:,}")
    print("=" * 60)

    return passed

def main():
    if len(sys.argv) < 3:
        print("Usage: filter_spliceai_vep.py <input.vcf.gz> <output.vcf> [ds_threshold] [af_threshold]")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2]
    ds_threshold = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2
    af_threshold = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01

    filter_vcf(input_file, output_file, ds_threshold, af_threshold)

if __name__ == '__main__':
    main()
