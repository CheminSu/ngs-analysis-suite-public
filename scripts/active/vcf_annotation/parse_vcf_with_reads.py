#!/usr/bin/env python3
"""
Enhanced VCF to TSV Converter with Read Depth Information
- Parses all VCF fields including FORMAT/sample data
- Extracts read depth (AD, DP) for each variant
- Excel-friendly output with & -> ; conversion
"""

import sys
import gzip
import argparse
from collections import OrderedDict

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

def extract_sample_name(vcf_file):
    """Extract sample name from VCF header"""
    with open_vcf(vcf_file) as f:
        for line in f:
            if line.startswith('#CHROM'):
                fields = line.strip().split('\t')
                if len(fields) >= 10:
                    return fields[9]  # Sample name
    return "SAMPLE"

def reorganize_columns(basic_cols, sample_cols, csq_cols, mode='research'):
    """Reorganize columns by functional groups"""

    # Define CSQ column groups
    csq_groups = {
        'gene': ['SYMBOL', 'Gene', 'HGNC_ID', 'Feature', 'Feature_type', 'BIOTYPE',
                 'CANONICAL', 'MANE', 'MANE_SELECT', 'MANE_PLUS_CLINICAL',
                 'TSL', 'APPRIS', 'CCDS', 'SOURCE'],

        'variant': ['Consequence', 'IMPACT', 'VARIANT_CLASS', 'Allele',
                    'Existing_variation', 'rs_dbSNP', 'EXON', 'INTRON',
                    'DISTANCE', 'STRAND', 'FLAGS'],

        'hgvs': ['HGVSc', 'HGVSp', 'HGVSc_VEP', 'HGVSp_VEP',
                 'cDNA_position', 'CDS_position', 'Protein_position',
                 'Amino_acids', 'Codons', 'aaref', 'aaalt'],

        'research_scores': ['Meta_vote', 'Traffic_light'],

        'pathogenicity': ['REVEL_score', 'REVEL_rankscore',
                         'AlphaMissense_score', 'AlphaMissense_rankscore', 'AlphaMissense_pred',
                         'CADD_phred', 'CADD_raw', 'CADD_raw_rankscore'],

        'predictions': ['SIFT_score', 'SIFT_pred', 'SIFT_converted_rankscore',
                       'SIFT4G_score', 'SIFT4G_pred', 'SIFT4G_converted_rankscore',
                       'PolyPhen',
                       'MetaSVM_score', 'MetaSVM_pred', 'MetaSVM_rankscore',
                       'MetaLR_score', 'MetaLR_pred', 'MetaLR_rankscore',
                       'MetaRNN_score', 'MetaRNN_pred', 'MetaRNN_rankscore',
                       'M-CAP_score', 'M-CAP_pred', 'M-CAP_rankscore',
                       'Aloft_prob_Dominant', 'Aloft_prob_Recessive', 'Aloft_pred', 'Aloft_Confidence',
                       'PrimateAI_score', 'PrimateAI_pred',
                       'DANN_score', 'DANN_rankscore',
                       'MutationTaster_model', 'fathmm-XF_coding_pred'],

        'conservation': ['GERP++_RS', 'GERP++_RS_rankscore',
                        'phyloP100way_vertebrate', 'phyloP100way_vertebrate_rankscore',
                        'phastCons100way_vertebrate'],

        'frequency': ['gnomADe_AF', 'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF',
                     'gnomADe_EAS_AF', 'gnomADe_FIN_AF', 'gnomADe_MID_AF', 'gnomADe_NFE_AF',
                     'gnomADe_REMAINING_AF', 'gnomADe_SAS_AF',
                     'gnomADg_AF', 'gnomADg_AFR_AF', 'gnomADg_AMI_AF', 'gnomADg_AMR_AF',
                     'gnomADg_ASJ_AF', 'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_MID_AF',
                     'gnomADg_NFE_AF', 'gnomADg_REMAINING_AF', 'gnomADg_SAS_AF',
                     'AF', 'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF',
                     'MAX_AF', 'MAX_AF_POPS'],

        'clinical': ['ClinVar', 'ClinVar_CLNSIG', 'ClinVar_CLNREVSTAT', 'ClinVar_CLNDN',
                    'clinvar_id', 'clinvar_clnsig', 'clinvar_trait', 'clinvar_review', 'clinvar_hgvs',
                    'CLIN_SIG', 'SOMATIC', 'PHENO', 'PUBMED'],

        'g2p': ['G2P_complete', 'G2P_flag', 'G2P_gene_req', 'GENE_PHENO', 'GO'],

        'protein': ['ENSP', 'SWISSPROT', 'TREMBL', 'UNIPARC', 'UNIPROT_ISOFORM',
                   'DOMAINS', 'Interpro_domain', 'AlphaFold_link'],

        'expression': ['GTEx_V8_gene', 'GTEx_V8_tissue'],

        'regulatory': ['MOTIF_NAME', 'MOTIF_POS', 'HIGH_INF_POS', 'MOTIF_SCORE_CHANGE',
                      'TRANSCRIPTION_FACTORS', 'miRNA'],
    }

    # Build reorganized column list
    reorganized = []

    # 1. Basic VCF columns
    reorganized.extend(basic_cols)

    # 2. Sample/read depth columns
    reorganized.extend(sample_cols)

    # 3. CSQ columns in groups
    for group_name in ['gene', 'variant', 'hgvs', 'research_scores',
                       'pathogenicity', 'predictions', 'conservation', 'frequency',
                       'clinical', 'g2p', 'protein', 'expression', 'regulatory']:
        for col in csq_groups[group_name]:
            if col in csq_cols:
                reorganized.append(col)

    # 4. Add remaining CSQ columns not in groups (except ToMMo)
    for col in csq_cols:
        if col not in reorganized and 'ToMMo' not in col:
            reorganized.append(col)

    return reorganized

def parse_format_fields(format_str, sample_str):
    """Parse FORMAT and sample fields, extract read depth info"""
    format_keys = format_str.split(':')
    sample_values = sample_str.split(':')

    # Create dict
    format_dict = dict(zip(format_keys, sample_values))

    # Extract key fields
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
        # If multiple ALT alleles
        if len(ad_values) > 2:
            result['ALT_reads'] = ';'.join(ad_values[1:])
    else:
        result['REF_reads'] = '.'
        result['ALT_reads'] = '.'

    result['VAF'] = format_dict.get('VAF', '.')
    result['PL'] = format_dict.get('PL', '.')
    result['PS'] = format_dict.get('PS', '.')

    return result

def convert_vcf_to_tsv(vcf_file, output_tsv, mode='research'):
    """Convert VCF to reorganized TSV with read depth info"""

    print(f"Reading VCF: {vcf_file}")

    # Extract CSQ format and sample name
    csq_format = extract_csq_format(vcf_file)
    sample_name = extract_sample_name(vcf_file)

    if not csq_format:
        print("ERROR: Could not extract CSQ format from VCF")
        return False

    print(f"Found {len(csq_format)} CSQ fields")
    print(f"Sample name: {sample_name}")

    # Define column sets
    basic_cols = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER']
    sample_cols = ['GT', 'DP', 'REF_reads', 'ALT_reads', 'VAF', 'GQ', 'PL', 'PS']

    # Reorganize columns
    reorganized_columns = reorganize_columns(basic_cols, sample_cols, csq_format, mode)

    print(f"Reorganized to {len(reorganized_columns)} columns")
    print(f"Removed: ToMMo columns (if present)")

    # Convert VCF to TSV
    count = 0
    with open_vcf(vcf_file) as vcf_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as tsv_out:

        # Write header
        tsv_out.write('\t'.join(reorganized_columns) + '\n')

        for line in vcf_in:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            chrom, pos, vid, ref, alt, qual, filt, info = fields[:8]
            format_str = fields[8] if len(fields) > 8 else ''
            sample_str = fields[9] if len(fields) > 9 else ''

            # Parse FORMAT fields
            sample_data = parse_format_fields(format_str, sample_str)

            # Extract CSQ field
            csq_data = None
            for info_field in info.split(';'):
                if info_field.startswith('CSQ='):
                    csq_data = info_field[4:]
                    break

            if csq_data:
                # Process each annotation
                for annotation in csq_data.split(','):
                    csq_values = annotation.split('|')

                    # Replace & with semicolon for Excel compatibility
                    csq_values_clean = [v.replace('&', '; ') if v else '' for v in csq_values]

                    # Build row dict
                    row_dict = OrderedDict()

                    # Basic VCF fields
                    row_dict['CHROM'] = chrom
                    row_dict['POS'] = pos
                    row_dict['ID'] = vid
                    row_dict['REF'] = ref
                    row_dict['ALT'] = alt
                    row_dict['QUAL'] = qual
                    row_dict['FILTER'] = filt

                    # Sample fields
                    for key, value in sample_data.items():
                        row_dict[key] = value

                    # CSQ fields
                    for i, csq_field in enumerate(csq_format):
                        if i < len(csq_values_clean):
                            row_dict[csq_field] = csq_values_clean[i]
                        else:
                            row_dict[csq_field] = ''

                    # Write reorganized row
                    reorganized_row = [row_dict.get(col, '') for col in reorganized_columns]
                    tsv_out.write('\t'.join(reorganized_row) + '\n')
                    count += 1
            else:
                # No CSQ annotation - write basic info only
                row_dict = OrderedDict()
                row_dict['CHROM'] = chrom
                row_dict['POS'] = pos
                row_dict['ID'] = vid
                row_dict['REF'] = ref
                row_dict['ALT'] = alt
                row_dict['QUAL'] = qual
                row_dict['FILTER'] = filt

                for key, value in sample_data.items():
                    row_dict[key] = value

                reorganized_row = [row_dict.get(col, '') for col in reorganized_columns]
                tsv_out.write('\t'.join(reorganized_row) + '\n')
                count += 1

    print(f"\n✅ Converted {count} variant annotations to TSV")
    print(f"Output: {output_tsv}")
    return True

def main():
    parser = argparse.ArgumentParser(
        description='Convert VCF to TSV with read depth information',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i input.vcf.gz -o output.tsv
  %(prog)s -i input.vcf.gz -o output.tsv -m clinical

Features:
  - Parses VCF FORMAT fields (GT, DP, AD, GQ, VAF, PL, PS)
  - Splits AD into REF_reads and ALT_reads
  - Converts & to ; for Excel compatibility
  - Reorganizes columns by functional groups
        """
    )
    parser.add_argument('-i', '--input', required=True, help='Input VCF file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-m', '--mode', default='research', choices=['research', 'clinical'],
                       help='Mode: research or clinical (default: research)')

    args = parser.parse_args()

    success = convert_vcf_to_tsv(args.input, args.output, args.mode)
    sys.exit(0 if success else 1)

if __name__ == '__main__':
    main()
