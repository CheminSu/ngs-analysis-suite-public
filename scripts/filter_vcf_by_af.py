#!/usr/bin/env python3
"""
Filter VCF by gnomAD AF < threshold (extracts from CSQ field)
"""

import sys
import gzip

def get_csq_field_index(header_line, field_name):
    """Get the index of a field in CSQ format"""
    # Extract format from ##INFO=<ID=CSQ,...,Description="...Format: field1|field2|..."
    if 'Format:' in header_line:
        format_str = header_line.split('Format:')[1].rstrip('">')
        fields = format_str.split('|')
        try:
            return fields.index(field_name)
        except ValueError:
            return -1
    return -1

def get_max_af_from_csq(csq_value, af_indices):
    """Get maximum AF from CSQ annotations"""
    max_af = 0.0
    has_af = False

    # CSQ can have multiple annotations separated by comma
    annotations = csq_value.split(',')
    for ann in annotations:
        fields = ann.split('|')
        for idx in af_indices:
            if idx >= 0 and idx < len(fields):
                af_str = fields[idx]
                if af_str and af_str != '.':
                    try:
                        af = float(af_str)
                        has_af = True
                        if af > max_af:
                            max_af = af
                    except ValueError:
                        pass

    return max_af if has_af else None

def main():
    if len(sys.argv) < 4:
        print(f"Usage: {sys.argv[0]} <input.vcf.gz> <output.vcf> <af_threshold>")
        sys.exit(1)

    input_vcf = sys.argv[1]
    output_vcf = sys.argv[2]
    af_threshold = float(sys.argv[3])

    # AF fields to check
    af_field_names = ['gnomADe_AF', 'gnomADg_AF', 'AF', 'MAX_AF']
    af_indices = []

    total = 0
    passed = 0

    opener = gzip.open if input_vcf.endswith('.gz') else open

    with opener(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
        for line in fin:
            if line.startswith('##INFO=<ID=CSQ'):
                # Get AF field indices from CSQ format
                for field_name in af_field_names:
                    idx = get_csq_field_index(line, field_name)
                    if idx >= 0:
                        af_indices.append(idx)
                        print(f"Found {field_name} at index {idx}")
                fout.write(line)
            elif line.startswith('#'):
                fout.write(line)
            else:
                total += 1
                # Get CSQ from INFO field
                fields = line.split('\t')
                info = fields[7]

                # Find CSQ value
                csq_value = None
                for info_field in info.split(';'):
                    if info_field.startswith('CSQ='):
                        csq_value = info_field[4:]
                        break

                if csq_value:
                    max_af = get_max_af_from_csq(csq_value, af_indices)
                    # Pass if no AF found or AF < threshold
                    if max_af is None or max_af < af_threshold:
                        fout.write(line)
                        passed += 1
                else:
                    # No CSQ, pass through
                    fout.write(line)
                    passed += 1

    print(f"Total variants: {total}")
    print(f"Passed AF < {af_threshold}: {passed}")
    print(f"Filtered: {total - passed}")

if __name__ == '__main__':
    main()
