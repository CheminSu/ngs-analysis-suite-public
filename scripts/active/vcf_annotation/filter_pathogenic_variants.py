#!/usr/bin/env python3
"""
Filter pathogenic variants for skeletal disease analysis
- AF < 0.01 (rare variants)
- High in silico pathogenicity scores
- Skeletal disease genes only
"""

import sys
import csv
import argparse

def load_gene_list(gene_file):
    """Load gene list from file"""
    genes = set()
    with open(gene_file) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                genes.add(line)
    return genes

def get_max_af(row):
    """Get maximum allele frequency from gnomAD fields"""
    af_fields = [
        'gnomADe_AF', 'gnomADg_AF', 'MAX_AF',
        'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF',
        'gnomADe_EAS_AF', 'gnomADe_FIN_AF', 'gnomADe_NFE_AF', 'gnomADe_SAS_AF',
        'gnomADg_AFR_AF', 'gnomADg_AMR_AF', 'gnomADg_ASJ_AF',
        'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_NFE_AF', 'gnomADg_SAS_AF',
    ]

    max_af = 0.0
    for field in af_fields:
        value = row.get(field, '')
        if value and value != '.':
            try:
                af = float(value)
                if af > max_af:
                    max_af = af
            except ValueError:
                pass

    return max_af

def is_pathogenic_prediction(row):
    """Check if variant has high pathogenicity scores"""

    # REVEL score >= 0.5 (moderate to high pathogenicity)
    revel = row.get('REVEL_score', '')
    if revel and revel != '.':
        try:
            if float(revel) >= 0.5:
                return True, 'REVEL'
        except ValueError:
            pass

    # CADD phred >= 20 (top 1% deleterious)
    cadd = row.get('CADD_phred', '')
    if cadd and cadd != '.':
        try:
            if float(cadd) >= 20:
                return True, 'CADD'
        except ValueError:
            pass

    # AlphaMissense prediction = 'pathogenic' or 'likely_pathogenic'
    am_pred = row.get('AlphaMissense_pred', '')
    if am_pred in ['pathogenic', 'likely_pathogenic']:
        return True, 'AlphaMissense'

    # ClinVar pathogenic/likely pathogenic
    clinvar = row.get('ClinVar_CLNSIG', '')
    if clinvar and ('athogenic' in clinvar or 'ikely_pathogenic' in clinvar):
        return True, 'ClinVar'

    # MetaSVM/MetaLR damaging
    meta_svm = row.get('MetaSVM_pred', '')
    if meta_svm == 'D':
        return True, 'MetaSVM'

    meta_lr = row.get('MetaLR_pred', '')
    if meta_lr == 'D':
        return True, 'MetaLR'

    return False, None

def get_variant_impact(row):
    """Categorize variant impact"""
    consequence = row.get('Consequence', '')
    impact = row.get('IMPACT', '')

    # High impact variants
    high_impact = [
        'frameshift_variant', 'stop_gained', 'stop_lost', 'start_lost',
        'splice_acceptor_variant', 'splice_donor_variant',
        'transcript_ablation', 'transcript_amplification'
    ]

    # Moderate impact
    moderate_impact = [
        'missense_variant', 'inframe_deletion', 'inframe_insertion',
        'protein_altering_variant'
    ]

    if any(h in consequence for h in high_impact):
        return 'HIGH'
    elif any(m in consequence for m in moderate_impact):
        return 'MODERATE'
    else:
        return impact

def filter_variants(input_tsv, output_tsv, gene_list_file, af_threshold=0.01):
    """Filter variants based on criteria"""

    print(f"Loading gene list from: {gene_list_file}")
    target_genes = load_gene_list(gene_list_file)
    print(f"Loaded {len(target_genes)} target genes")

    print(f"\nFiltering variants:")
    print(f"  - AF < {af_threshold}")
    print(f"  - High in silico pathogenicity")
    print(f"  - Target genes only")

    count_total = 0
    count_gene_match = 0
    count_rare = 0
    count_pathogenic = 0
    count_output = 0

    with open(input_tsv) as f_in, open(output_tsv, 'w', newline='') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')

        # Add extra columns for analysis
        output_fields = reader.fieldnames + ['MAX_AF', 'IMPACT_CATEGORY', 'PATHOGENIC_SCORE', 'FILTER_REASON']
        writer = csv.DictWriter(f_out, fieldnames=output_fields, delimiter='\t')
        writer.writeheader()

        for row in reader:
            count_total += 1

            # Check gene
            gene = row.get('SYMBOL', '')
            if gene not in target_genes:
                continue
            count_gene_match += 1

            # Check AF
            max_af = get_max_af(row)
            row['MAX_AF'] = f"{max_af:.6f}" if max_af > 0 else "0"

            if max_af >= af_threshold:
                row['FILTER_REASON'] = f'Common_variant_AF={max_af:.4f}'
                continue
            count_rare += 1

            # Check pathogenicity
            is_pathogenic, score_type = is_pathogenic_prediction(row)
            if not is_pathogenic:
                row['FILTER_REASON'] = 'Low_pathogenicity'
                continue
            count_pathogenic += 1

            # Get impact category
            impact_cat = get_variant_impact(row)
            row['IMPACT_CATEGORY'] = impact_cat
            row['PATHOGENIC_SCORE'] = score_type
            row['FILTER_REASON'] = 'PASS'

            writer.writerow(row)
            count_output += 1

    print(f"\n✅ Filtering complete:")
    print(f"  Total variants:        {count_total:,}")
    print(f"  Target gene match:     {count_gene_match:,}")
    print(f"  Rare (AF < {af_threshold}):      {count_rare:,}")
    print(f"  Pathogenic:            {count_pathogenic:,}")
    print(f"  Output variants:       {count_output:,}")
    print(f"\nOutput: {output_tsv}")

    return count_output

def main():
    parser = argparse.ArgumentParser(
        description='Filter pathogenic variants for skeletal disease analysis',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output filtered TSV file')
    parser.add_argument('-g', '--genes', required=True, help='Gene list file')
    parser.add_argument('-a', '--af-threshold', type=float, default=0.01,
                       help='Maximum allele frequency threshold (default: 0.01)')

    args = parser.parse_args()

    count = filter_variants(args.input, args.output, args.genes, args.af_threshold)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
