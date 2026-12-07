#!/usr/bin/env python3
"""
Extract CFTR variants from VEP VCF with trio genotype information
"""
import sys
import gzip

def parse_format(format_str, sample_str):
    """Parse FORMAT and sample genotype"""
    fmt = format_str.split(':')
    vals = sample_str.split(':')
    data = dict(zip(fmt, vals))

    result = {
        'GT': data.get('GT', '.'),
        'DP': data.get('DP', '.'),
        'GQ': data.get('GQ', '.')
    }

    # Parse AD
    ad = data.get('AD', '.')
    if ad != '.':
        ad_vals = ad.split(',')
        ref_reads = ad_vals[0] if len(ad_vals) > 0 else '.'
        alt_reads = ad_vals[1] if len(ad_vals) > 1 else '.'
        result['REF'] = ref_reads
        result['ALT'] = alt_reads

        # Calculate VAF
        try:
            ref_r = int(ref_reads)
            alt_r = int(alt_reads)
            total = ref_r + alt_r
            if total > 0:
                result['VAF'] = f"{alt_r/total:.3f}"
            else:
                result['VAF'] = '.'
        except:
            result['VAF'] = '.'
    else:
        result['REF'] = '.'
        result['ALT'] = '.'
        result['VAF'] = '.'

    return result

def extract_csq_fields(vcf_file):
    """Extract CSQ field names from VCF header"""
    with gzip.open(vcf_file, 'rt') as f:
        for line in f:
            if line.startswith('##INFO=<ID=CSQ'):
                start = line.find('Format: ') + 8
                end = line.find('">')
                return line[start:end].split('|')
    return []

def main(vcf_file, output_file):
    csq_fields = extract_csq_fields(vcf_file)

    # Key CSQ fields to extract
    key_fields = ['SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
                  'CANONICAL', 'EXON', 'INTRON', 'SIFT_pred', 'PolyPhen',
                  'gnomADe_AF', 'gnomADg_AF', 'MAX_AF', 'CLIN_SIG',
                  'REVEL_score', 'CADD_phred', 'AlphaMissense_score', 'AlphaMissense_pred']

    with gzip.open(vcf_file, 'rt') as infile, open(output_file, 'w') as outfile:
        # Write header
        header = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
                  'Child_GT', 'Child_DP', 'Child_REF', 'Child_ALT', 'Child_VAF', 'Child_GQ',
                  'Parent1_GT', 'Parent1_DP', 'Parent1_REF', 'Parent1_ALT', 'Parent1_VAF', 'Parent1_GQ',
                  'Parent2_GT', 'Parent2_DP', 'Parent2_REF', 'Parent2_ALT', 'Parent2_VAF', 'Parent2_GQ']
        header.extend(key_fields)
        outfile.write('\t'.join(header) + '\n')

        samples_found = False
        for line in infile:
            if line.startswith('#CHROM'):
                # Get sample names
                fields = line.strip().split('\t')
                sample_names = fields[9:] if len(fields) >= 10 else []
                print(f"Samples: {sample_names}", file=sys.stderr)
                samples_found = True
                continue

            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            chrom, pos, vid, ref, alt, qual, filt, info, fmt = fields[:9]

            # Only process CFTR (chr7:117480025-117668665)
            if chrom != 'chr7':
                continue

            pos_int = int(pos)
            if not (117480025 <= pos_int <= 117668665):
                continue

            # Extract CSQ
            csq_data = {}
            for item in info.split(';'):
                if item.startswith('CSQ='):
                    csq_str = item[4:]
                    csq_annots = csq_str.split(',')

                    # Take first annotation
                    if csq_annots:
                        csq_vals = csq_annots[0].split('|')
                        csq_data = dict(zip(csq_fields, csq_vals))
                    break

            # Check if this is CFTR
            if csq_data.get('SYMBOL') != 'CFTR':
                continue

            # Parse genotypes
            samples = fields[9:12] if len(fields) >= 12 else []

            row = [chrom, pos, vid, ref, alt, qual, filt]

            # Add trio genotypes
            for i in range(3):
                if i < len(samples):
                    gt_data = parse_format(fmt, samples[i])
                    row.extend([gt_data['GT'], gt_data['DP'], gt_data['REF'],
                               gt_data['ALT'], gt_data['VAF'], gt_data['GQ']])
                else:
                    row.extend(['.', '.', '.', '.', '.', '.'])

            # Add CSQ fields
            for field in key_fields:
                row.append(csq_data.get(field, ''))

            outfile.write('\t'.join(row) + '\n')

    print(f"CFTR variants extracted to: {output_file}", file=sys.stderr)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: parse_cftr_with_trio.py <input_vcf.gz> <output.tsv>")
        sys.exit(1)

    main(sys.argv[1], sys.argv[2])
