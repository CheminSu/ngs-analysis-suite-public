#!/usr/bin/env python3
"""
Comprehensive VEP Result Parser for Trio Analysis
- Parse VEP annotated VCF files
- Extract pathogenic variants
- Filter by inheritance mode (de novo, recessive, dominant)
- Generate detailed clinical reports
"""

import sys
import gzip
import argparse
import csv
from collections import OrderedDict, defaultdict
from pathlib import Path


def open_vcf(vcf_file):
    """Open VCF file (compressed or uncompressed)"""
    if vcf_file.endswith('.gz'):
        return gzip.open(vcf_file, 'rt')
    return open(vcf_file, 'rt')


def extract_csq_format(vcf_file):
    """Extract CSQ field format from VCF header"""
    with open_vcf(vcf_file) as f:
        for line in f:
            if line.startswith('##INFO=<ID=CSQ'):
                format_start = line.find('Format: ') + 8
                format_end = line.find('">')
                return line[format_start:format_end].split('|')
    return []


def extract_sample_names(vcf_file):
    """Extract sample names from VCF header"""
    with open_vcf(vcf_file) as f:
        for line in f:
            if line.startswith('#CHROM'):
                fields = line.strip().split('\t')
                if len(fields) >= 10:
                    return fields[9:]  # All sample names
    return []


def parse_format_fields(format_str, sample_str):
    """Parse FORMAT and sample fields"""
    format_keys = format_str.split(':')
    sample_values = sample_str.split(':')

    format_dict = dict(zip(format_keys, sample_values))

    result = OrderedDict()
    result['GT'] = format_dict.get('GT', '.')
    result['DP'] = format_dict.get('DP', '.')
    result['GQ'] = format_dict.get('GQ', '.')

    # Parse AD (Allelic Depth)
    ad = format_dict.get('AD', '.')
    if ad != '.':
        ad_values = ad.split(',')
        result['REF_reads'] = ad_values[0] if len(ad_values) > 0 else '.'
        result['ALT_reads'] = ad_values[1] if len(ad_values) > 1 else '.'

        # Calculate VAF
        if result['REF_reads'] != '.' and result['ALT_reads'] != '.':
            try:
                ref_r = int(result['REF_reads'])
                alt_r = int(result['ALT_reads'])
                total = ref_r + alt_r
                if total > 0:
                    result['VAF'] = f"{alt_r / total:.3f}"
                else:
                    result['VAF'] = '.'
            except:
                result['VAF'] = '.'
        else:
            result['VAF'] = '.'
    else:
        result['REF_reads'] = '.'
        result['ALT_reads'] = '.'
        result['VAF'] = '.'

    result['PL'] = format_dict.get('PL', '.')
    result['PS'] = format_dict.get('PS', '.')

    return result


def get_max_af(csq_dict):
    """Get maximum allele frequency from gnomAD fields"""
    af_fields = [
        'gnomADe_AF', 'gnomADg_AF', 'MAX_AF',
        'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_EAS_AF', 'gnomADe_NFE_AF', 'gnomADe_SAS_AF',
        'gnomADg_AFR_AF', 'gnomADg_AMR_AF', 'gnomADg_EAS_AF', 'gnomADg_NFE_AF', 'gnomADg_SAS_AF',
    ]

    max_af = 0.0
    for field in af_fields:
        value = csq_dict.get(field, '')
        if value and value != '.':
            try:
                af = float(value)
                if af > max_af:
                    max_af = af
            except ValueError:
                pass

    return max_af


def is_pathogenic(csq_dict):
    """Check if variant is predicted pathogenic"""
    reasons = []

    # ClinVar pathogenic - try multiple field names
    clinvar = ''
    for field in ['ClinVar_CLNSIG', 'CLIN_SIG', 'clinvar_clnsig']:
        if field in csq_dict and csq_dict[field]:
            clinvar = csq_dict[field]
            break

    if 'athogenic' in clinvar or 'ikely_pathogenic' in clinvar:
        reasons.append('ClinVar')

    # REVEL >= 0.5
    revel = csq_dict.get('REVEL_score', '')
    if revel and revel != '.':
        try:
            if float(revel) >= 0.5:
                reasons.append(f'REVEL={revel}')
        except:
            pass

    # CADD >= 20
    cadd = csq_dict.get('CADD_phred', '')
    if cadd and cadd != '.':
        try:
            if float(cadd) >= 20:
                reasons.append(f'CADD={cadd}')
        except:
            pass

    # AlphaMissense
    am_pred = csq_dict.get('AlphaMissense_pred', '')
    if am_pred in ['pathogenic', 'likely_pathogenic']:
        reasons.append(f'AlphaMissense={am_pred}')

    # MetaSVM/MetaLR
    meta_svm = csq_dict.get('MetaSVM_pred', '')
    if meta_svm == 'D':
        reasons.append('MetaSVM=D')

    meta_lr = csq_dict.get('MetaLR_pred', '')
    if meta_lr == 'D':
        reasons.append('MetaLR=D')

    return len(reasons) > 0, '; '.join(reasons)


def get_impact_category(csq_dict):
    """Categorize variant impact"""
    consequence = csq_dict.get('Consequence', '')
    impact = csq_dict.get('IMPACT', '')

    high_impact = [
        'frameshift_variant', 'stop_gained', 'stop_lost', 'start_lost',
        'splice_acceptor_variant', 'splice_donor_variant',
        'transcript_ablation'
    ]

    moderate_impact = [
        'missense_variant', 'inframe_deletion', 'inframe_insertion',
        'protein_altering_variant'
    ]

    if any(h in consequence for h in high_impact):
        return 'HIGH'
    elif any(m in consequence for m in moderate_impact):
        return 'MODERATE'
    else:
        return impact if impact else 'LOW'


def determine_inheritance_mode(child_gt, parent1_gt, parent2_gt):
    """Determine inheritance mode from genotypes"""
    # Parse genotypes
    def parse_gt(gt):
        if gt == './.':
            return None
        parts = gt.replace('|', '/').split('/')
        if len(parts) == 2:
            return tuple(sorted([int(p) for p in parts if p != '.']))
        return None

    c_gt = parse_gt(child_gt)
    p1_gt = parse_gt(parent1_gt) if parent1_gt else None
    p2_gt = parse_gt(parent2_gt) if parent2_gt else None

    if not c_gt:
        return 'UNKNOWN'

    # De novo: child has variant, parents don't
    if c_gt and (0, 1) <= c_gt <= (1, 1):
        if p1_gt == (0, 0) and p2_gt == (0, 0):
            return 'DE_NOVO'

    # Homozygous recessive
    if c_gt == (1, 1):
        if p1_gt and p2_gt:
            if (0, 1) in [p1_gt, p2_gt] or p1_gt == (1, 1) or p2_gt == (1, 1):
                return 'RECESSIVE_HOM'

    # Compound heterozygous (need phase info)
    if c_gt == (0, 1):
        if p1_gt and p2_gt:
            if (0, 1) in [p1_gt, p2_gt]:
                return 'RECESSIVE_COMP_HET'

    # Dominant
    if c_gt in [(0, 1), (1, 1)]:
        if p1_gt and ((0, 1) in [p1_gt] or p1_gt == (1, 1)):
            return 'DOMINANT_PARENT1'
        if p2_gt and ((0, 1) in [p2_gt] or p2_gt == (1, 1)):
            return 'DOMINANT_PARENT2'

    return 'OTHER'


def parse_vep_vcf(vcf_file, output_tsv, af_threshold=0.01, pathogenic_only=False):
    """Parse VEP annotated VCF and convert to detailed TSV"""

    print(f"Parsing VEP VCF: {vcf_file}")

    csq_format = extract_csq_format(vcf_file)
    sample_names = extract_sample_names(vcf_file)

    if not csq_format:
        print("ERROR: Could not extract CSQ format")
        return False

    print(f"Found {len(csq_format)} CSQ fields")
    print(f"Samples: {', '.join(sample_names)}")

    # Determine sample roles (child, parent1, parent2)
    if len(sample_names) >= 3:
        child_idx = 0
        parent1_idx = 1
        parent2_idx = 2
        print(f"Trio: Child={sample_names[0]}, Parent1={sample_names[1]}, Parent2={sample_names[2]}")
    else:
        child_idx = 0
        parent1_idx = None
        parent2_idx = None
        print("Single sample analysis")

    # Define output columns
    basic_cols = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER']

    # Sample columns for trio
    if len(sample_names) >= 3:
        sample_cols = [
            'Child_GT', 'Child_DP', 'Child_REF', 'Child_ALT', 'Child_VAF', 'Child_GQ',
            'Parent1_GT', 'Parent1_DP', 'Parent1_REF', 'Parent1_ALT', 'Parent1_VAF', 'Parent1_GQ',
            'Parent2_GT', 'Parent2_DP', 'Parent2_REF', 'Parent2_ALT', 'Parent2_VAF', 'Parent2_GQ',
            'Inheritance_Mode'
        ]
    else:
        sample_cols = ['GT', 'DP', 'REF_reads', 'ALT_reads', 'VAF', 'GQ']

    # Key CSQ columns
    key_csq_cols = [
        'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
        'CANONICAL', 'EXON', 'INTRON',
        'REVEL_score', 'CADD_phred', 'AlphaMissense_score', 'AlphaMissense_pred',
        'SIFT_pred', 'PolyPhen',
        'gnomADe_AF', 'gnomADg_AF', 'MAX_AF',
        'ClinVar_CLNSIG', 'ClinVar_CLNDN',
        'G2P_complete', 'G2P_flag', 'G2P_gene_req'
    ]

    # Analysis columns
    analysis_cols = ['MAX_AF_CALCULATED', 'IMPACT_CATEGORY', 'PATHOGENIC_PREDICTION', 'FILTER_STATUS']

    all_columns = basic_cols + sample_cols + key_csq_cols + analysis_cols

    count_total = 0
    count_pathogenic = 0
    count_rare = 0
    count_output = 0

    with open_vcf(vcf_file) as vcf_in, open(output_tsv, 'w', newline='') as tsv_out:
        writer = csv.DictWriter(tsv_out, fieldnames=all_columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()

        for line in vcf_in:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            chrom, pos, vid, ref, alt, qual, filt, info = fields[:8]
            format_str = fields[8] if len(fields) > 8 else ''

            # Parse sample data
            samples_data = []
            for i in range(9, len(fields)):
                samples_data.append(parse_format_fields(format_str, fields[i]))

            # Extract CSQ
            csq_data = None
            for info_field in info.split(';'):
                if info_field.startswith('CSQ='):
                    csq_data = info_field[4:]
                    break

            if not csq_data:
                continue

            # Process each annotation
            for annotation in csq_data.split(','):
                count_total += 1

                csq_values = annotation.split('|')
                csq_dict = dict(zip(csq_format, csq_values))

                # Calculate metrics
                max_af = get_max_af(csq_dict)
                is_path, path_reason = is_pathogenic(csq_dict)
                impact_cat = get_impact_category(csq_dict)

                # Filter by AF
                if max_af >= af_threshold:
                    filter_status = f'Common_AF={max_af:.4f}'
                    if pathogenic_only:
                        continue
                else:
                    count_rare += 1
                    filter_status = 'RARE'

                # Filter by pathogenicity
                if pathogenic_only and not is_path:
                    continue

                if is_path:
                    count_pathogenic += 1
                    filter_status = 'PASS'

                # Build output row
                row = OrderedDict()

                # Basic VCF
                row['CHROM'] = chrom
                row['POS'] = pos
                row['ID'] = vid
                row['REF'] = ref
                row['ALT'] = alt
                row['QUAL'] = qual
                row['FILTER'] = filt

                # Sample data
                if len(sample_names) >= 3:
                    # Trio
                    child_data = samples_data[child_idx]
                    parent1_data = samples_data[parent1_idx] if parent1_idx < len(samples_data) else {}
                    parent2_data = samples_data[parent2_idx] if parent2_idx < len(samples_data) else {}

                    row['Child_GT'] = child_data.get('GT', '.')
                    row['Child_DP'] = child_data.get('DP', '.')
                    row['Child_REF'] = child_data.get('REF_reads', '.')
                    row['Child_ALT'] = child_data.get('ALT_reads', '.')
                    row['Child_VAF'] = child_data.get('VAF', '.')
                    row['Child_GQ'] = child_data.get('GQ', '.')

                    row['Parent1_GT'] = parent1_data.get('GT', '.')
                    row['Parent1_DP'] = parent1_data.get('DP', '.')
                    row['Parent1_REF'] = parent1_data.get('REF_reads', '.')
                    row['Parent1_ALT'] = parent1_data.get('ALT_reads', '.')
                    row['Parent1_VAF'] = parent1_data.get('VAF', '.')
                    row['Parent1_GQ'] = parent1_data.get('GQ', '.')

                    row['Parent2_GT'] = parent2_data.get('GT', '.')
                    row['Parent2_DP'] = parent2_data.get('DP', '.')
                    row['Parent2_REF'] = parent2_data.get('REF_reads', '.')
                    row['Parent2_ALT'] = parent2_data.get('ALT_reads', '.')
                    row['Parent2_VAF'] = parent2_data.get('VAF', '.')
                    row['Parent2_GQ'] = parent2_data.get('GQ', '.')

                    # Inheritance mode
                    inheritance = determine_inheritance_mode(
                        child_data.get('GT', '.'),
                        parent1_data.get('GT', '.'),
                        parent2_data.get('GT', '.')
                    )
                    row['Inheritance_Mode'] = inheritance
                else:
                    # Single sample
                    sample_data = samples_data[0]
                    row['GT'] = sample_data.get('GT', '.')
                    row['DP'] = sample_data.get('DP', '.')
                    row['REF_reads'] = sample_data.get('REF_reads', '.')
                    row['ALT_reads'] = sample_data.get('ALT_reads', '.')
                    row['VAF'] = sample_data.get('VAF', '.')
                    row['GQ'] = sample_data.get('GQ', '.')

                # CSQ data with field name mapping
                # Map VCF field names to output column names
                field_mapping = {
                    'ClinVar_CLNSIG': ['ClinVar_CLNSIG', 'CLIN_SIG', 'clinvar_clnsig'],
                    'ClinVar_CLNDN': ['ClinVar_CLNDN', 'CLIN_DN', 'clinvar_trait'],
                    'G2P_complete': ['G2P_complete'],
                    'G2P_flag': ['G2P_flag'],
                    'G2P_gene_req': ['G2P_gene_req']
                }

                for col in key_csq_cols:
                    value = ''
                    # Try multiple field names for ClinVar and G2P
                    if col in field_mapping:
                        for field_name in field_mapping[col]:
                            if field_name in csq_dict and csq_dict[field_name]:
                                value = csq_dict[field_name]
                                break
                    else:
                        value = csq_dict.get(col, '')

                    row[col] = value.replace('&', '; ') if value else ''

                # Analysis
                row['MAX_AF_CALCULATED'] = f"{max_af:.6f}" if max_af > 0 else "0"
                row['IMPACT_CATEGORY'] = impact_cat
                row['PATHOGENIC_PREDICTION'] = path_reason if is_path else ''
                row['FILTER_STATUS'] = filter_status

                writer.writerow(row)
                count_output += 1

    print(f"\n✅ Parsing complete:")
    print(f"  Total annotations:     {count_total:,}")
    print(f"  Rare variants:         {count_rare:,}")
    print(f"  Pathogenic:            {count_pathogenic:,}")
    print(f"  Output rows:           {count_output:,}")
    print(f"\nOutput: {output_tsv}")

    return True


def main():
    parser = argparse.ArgumentParser(
        description='Comprehensive VEP Result Parser for Trio Analysis',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i Pedigree1_joint_vep.vcf.gz -o variants.tsv
  %(prog)s -i Pedigree1_joint_vep.vcf.gz -o pathogenic.tsv --pathogenic-only
  %(prog)s -i Pedigree1_joint_vep.vcf.gz -o rare.tsv --af-threshold 0.001

Features:
  - Trio inheritance mode detection (de novo, recessive, dominant)
  - Pathogenicity prediction integration
  - Allele frequency filtering
  - Read depth and VAF calculation
        """
    )
    parser.add_argument('-i', '--input', required=True, help='Input VEP VCF file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-a', '--af-threshold', type=float, default=0.01,
                       help='Maximum allele frequency threshold (default: 0.01)')
    parser.add_argument('-p', '--pathogenic-only', action='store_true',
                       help='Output only pathogenic variants')

    args = parser.parse_args()

    success = parse_vep_vcf(args.input, args.output, args.af_threshold, args.pathogenic_only)
    sys.exit(0 if success else 1)


if __name__ == '__main__':
    main()
