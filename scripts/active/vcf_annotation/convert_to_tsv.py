#!/usr/bin/env python3
"""
VCF to TSV Converter with Column Reorganization
Excel-friendly output with & character conversion
"""

import sys
import csv
import gzip
import argparse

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

def reorganize_columns(original_columns, mode='research'):
    """Reorganize columns by functional groups"""

    # Define column groups
    groups = {
        'basic': ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER'],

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
    for group_name in ['basic', 'gene', 'variant', 'hgvs', 'research_scores',
                       'pathogenicity', 'predictions', 'conservation', 'frequency',
                       'clinical', 'g2p', 'protein', 'expression', 'regulatory']:
        for col in groups[group_name]:
            if col in original_columns:
                reorganized.append(col)

    # Add remaining columns not in groups (except ToMMo)
    for col in original_columns:
        if col not in reorganized and 'ToMMo' not in col:
            reorganized.append(col)

    return reorganized

def convert_vcf_to_tsv(vcf_file, output_tsv, mode='research'):
    """Convert VCF to reorganized TSV"""

    print(f"Reading VCF: {vcf_file}")

    # Extract CSQ format
    csq_format = extract_csq_format(vcf_file)
    if not csq_format:
        print("ERROR: Could not extract CSQ format from VCF")
        return False

    print(f"Found {len(csq_format)} CSQ fields")

    # Define all columns (basic + CSQ)
    all_columns = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER'] + csq_format

    # Reorganize columns
    reorganized_columns = reorganize_columns(all_columns, mode)

    print(f"Reorganized to {len(reorganized_columns)} columns")
    print(f"Removed: ToMMo columns (if present)")

    # Convert VCF to TSV
    count = 0
    with open_vcf(vcf_file) as vcf_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as tsv_out:

        # Write header
        tsv_out.write('\t'.join(reorganized_columns) + '\n')

        # Get CSQ field indices
        csq_start_idx = 7

        for line in vcf_in:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue

            chrom, pos, vid, ref, alt, qual, filt = fields[:7]
            info = fields[7]

            # Extract CSQ field
            csq_data = None
            for info_field in info.split(';'):
                if info_field.startswith('CSQ='):
                    csq_data = info_field[4:]
                    break

            if csq_data:
                for annotation in csq_data.split(','):
                    csq_values = annotation.split('|')

                    # Replace & with semicolon for Excel compatibility
                    csq_values_clean = [v.replace('&', '; ') if v else '' for v in csq_values]

                    # Build full row
                    full_row = [chrom, pos, vid, ref, alt, qual, filt] + csq_values_clean

                    # Create dictionary for reorganization
                    row_dict = dict(zip(all_columns, full_row))

                    # Write reorganized row
                    reorganized_row = [row_dict.get(col, '') for col in reorganized_columns]
                    tsv_out.write('\t'.join(reorganized_row) + '\n')
                    count += 1

    print(f"\n✅ Converted {count} variant annotations to TSV")
    print(f"Output: {output_tsv}")
    return True

def main():
    parser = argparse.ArgumentParser(description='Convert VCF to reorganized TSV')
    parser.add_argument('-i', '--input', required=True, help='Input VCF file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-m', '--mode', default='research', choices=['research', 'clinical'],
                       help='Mode: research or clinical')

    args = parser.parse_args()

    success = convert_vcf_to_tsv(args.input, args.output, args.mode)
    sys.exit(0 if success else 1)

if __name__ == '__main__':
    main()
