#!/usr/bin/env python3
"""
Extract ACMG Secondary Findings (SF) v3.2
- Identify variants in ACMG SF v3.2 genes (81 genes)
- Filter for pathogenic/likely pathogenic variants
- Generate clinical report
"""

import sys
import csv
import argparse
from collections import defaultdict

# ACMG Secondary Findings v3.2 (2023) - 81 genes
ACMG_SF_GENES = {
    # Hereditary cancer predisposition
    'APC', 'BMPR1A', 'BRCA1', 'BRCA2', 'CDH1', 'EPCAM', 'MLH1', 'MSH2', 'MSH6',
    'MUTYH', 'NF2', 'PALB2', 'PMS2', 'PTEN', 'RB1', 'RET', 'SMAD4', 'STK11',
    'TP53', 'TSC1', 'TSC2', 'VHL', 'WT1',

    # Cardiovascular conditions
    'ACTA2', 'ACTC1', 'APOB', 'ATP7B', 'BAG3', 'BTD', 'COL3A1', 'DSC2', 'DSG2',
    'DSP', 'FBN1', 'GAA', 'GLA', 'HFE', 'HNF1A', 'KCNH2', 'KCNQ1', 'LDLR',
    'LMNA', 'MEN1', 'MYH11', 'MYH7', 'MYL2', 'MYL3', 'MYBPC3', 'MYLK', 'NF1',
    'OTC', 'PCSK9', 'PKP2', 'PLP1', 'PRKAG2', 'RBM20', 'RPE65', 'RYR1', 'RYR2',
    'SCN5A', 'SDHAF2', 'SDHB', 'SDHC', 'SDHD', 'SMAD3', 'TGFBR1', 'TGFBR2',
    'TMEM43', 'TNNI3', 'TNNT2', 'TPM1', 'TRDN', 'TTN', 'TTR',

    # Metabolic conditions
    'ATP7B', 'BTD', 'GAA', 'GLA', 'HFE', 'HNF1A', 'OTC', 'RPE65',

    # Other conditions
    'RYR1',  # Malignant hyperthermia
    'PLP1',  # Pelizaeus-Merzbacher disease
}

# ACMG SF categories
ACMG_CATEGORIES = {
    'Cancer': ['APC', 'BMPR1A', 'BRCA1', 'BRCA2', 'CDH1', 'EPCAM', 'MLH1', 'MSH2',
               'MSH6', 'MUTYH', 'NF2', 'PALB2', 'PMS2', 'PTEN', 'RB1', 'RET',
               'SMAD4', 'STK11', 'TP53', 'TSC1', 'TSC2', 'VHL', 'WT1', 'MEN1', 'NF1',
               'SDHAF2', 'SDHB', 'SDHC', 'SDHD'],

    'Cardiac': ['ACTA2', 'ACTC1', 'BAG3', 'DSC2', 'DSG2', 'DSP', 'FBN1', 'KCNH2',
                'KCNQ1', 'LMNA', 'MYH7', 'MYL2', 'MYL3', 'MYBPC3', 'MYLK', 'MYH11',
                'PKP2', 'PRKAG2', 'RBM20', 'RYR2', 'SCN5A', 'SMAD3', 'TGFBR1',
                'TGFBR2', 'TMEM43', 'TNNI3', 'TNNT2', 'TPM1', 'TRDN', 'TTN'],

    'Vascular': ['ACTA2', 'COL3A1', 'FBN1', 'MYH11', 'MYLK', 'SMAD3', 'TGFBR1', 'TGFBR2'],

    'Metabolic': ['APOB', 'ATP7B', 'BTD', 'GAA', 'GLA', 'HFE', 'HNF1A', 'LDLR',
                  'OTC', 'PCSK9', 'RPE65'],

    'Other': ['RYR1', 'PLP1', 'TTR'],
}


def is_acmg_sf_gene(gene):
    """Check if gene is in ACMG SF list"""
    return gene in ACMG_SF_GENES


def get_acmg_category(gene):
    """Get ACMG category for gene"""
    categories = []
    for category, genes in ACMG_CATEGORIES.items():
        if gene in genes:
            categories.append(category)
    return '; '.join(categories) if categories else 'Unknown'


def is_pathogenic_clinvar(clinvar_sig):
    """Check if ClinVar classification is pathogenic"""
    if not clinvar_sig or clinvar_sig == '.':
        return False

    pathogenic_terms = [
        'Pathogenic',
        'Likely_pathogenic',
        'Pathogenic/Likely_pathogenic'
    ]

    return any(term in clinvar_sig for term in pathogenic_terms)


def is_high_pathogenicity_score(row):
    """Check if variant has high pathogenicity scores"""
    # REVEL >= 0.75
    revel = row.get('REVEL_score', '')
    if revel and revel != '.':
        try:
            if float(revel) >= 0.75:
                return True, 'REVEL>=0.75'
        except:
            pass

    # CADD >= 25
    cadd = row.get('CADD_phred', '')
    if cadd and cadd != '.':
        try:
            if float(cadd) >= 25:
                return True, 'CADD>=25'
        except:
            pass

    # AlphaMissense pathogenic
    am_pred = row.get('AlphaMissense_pred', '')
    if am_pred == 'pathogenic':
        return True, 'AlphaMissense=pathogenic'

    return False, ''


def is_high_impact_variant(consequence):
    """Check if variant has HIGH IMPACT consequence"""
    high_impact = [
        'frameshift_variant',
        'stop_gained',
        'stop_lost',
        'start_lost',
        'splice_acceptor_variant',
        'splice_donor_variant',
        'transcript_ablation'
    ]
    return any(h in consequence for h in high_impact)


def extract_secondary_findings(input_tsv, output_dir, include_vus=False):
    """Extract ACMG Secondary Findings from parsed VEP TSV"""

    print(f"Extracting ACMG Secondary Findings from: {input_tsv}")
    print(f"Include VUS: {include_vus}")

    sf_pathogenic_file = f"{output_dir}/secondary_findings_pathogenic.tsv"
    sf_vus_file = f"{output_dir}/secondary_findings_vus.tsv"
    sf_all_file = f"{output_dir}/secondary_findings_all.tsv"
    summary_file = f"{output_dir}/secondary_findings_summary.txt"

    counts = {
        'total': 0,
        'acmg_genes': 0,
        'clinvar_pathogenic': 0,
        'high_score': 0,
        'high_impact': 0,
        'vus': 0
    }

    category_counts = defaultdict(int)
    gene_counts = defaultdict(int)

    with open(input_tsv) as f_in:
        reader = csv.DictReader(f_in, delimiter='\t')
        fieldnames = reader.fieldnames + ['ACMG_CATEGORY', 'SF_CLASSIFICATION']

        f_path = open(sf_pathogenic_file, 'w', newline='')
        f_vus = open(sf_vus_file, 'w', newline='')
        f_all = open(sf_all_file, 'w', newline='')

        w_path = csv.DictWriter(f_path, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        w_vus = csv.DictWriter(f_vus, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        w_all = csv.DictWriter(f_all, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')

        for writer in [w_path, w_vus, w_all]:
            writer.writeheader()

        for row in reader:
            counts['total'] += 1

            gene = row.get('SYMBOL', '')
            if not is_acmg_sf_gene(gene):
                continue

            counts['acmg_genes'] += 1
            category = get_acmg_category(gene)
            consequence = row.get('Consequence', '')
            clinvar = row.get('ClinVar_CLNSIG', '')

            # Add ACMG info
            row['ACMG_CATEGORY'] = category
            category_counts[category] += 1
            gene_counts[gene] += 1

            # Classify
            is_clinvar_path = is_pathogenic_clinvar(clinvar)
            has_high_score, score_reason = is_high_pathogenicity_score(row)
            is_high_impact = is_high_impact_variant(consequence)

            if is_clinvar_path:
                counts['clinvar_pathogenic'] += 1
                row['SF_CLASSIFICATION'] = 'ClinVar_Pathogenic'
                w_path.writerow(row)
                w_all.writerow(row)

            elif is_high_impact:
                counts['high_impact'] += 1
                row['SF_CLASSIFICATION'] = f'HIGH_IMPACT'
                w_path.writerow(row)
                w_all.writerow(row)

            elif has_high_score:
                counts['high_score'] += 1
                row['SF_CLASSIFICATION'] = f'High_Score_{score_reason}'
                if include_vus:
                    w_vus.writerow(row)
                w_all.writerow(row)

            else:
                counts['vus'] += 1
                row['SF_CLASSIFICATION'] = 'VUS'
                if include_vus:
                    w_vus.writerow(row)
                w_all.writerow(row)

        for f in [f_path, f_vus, f_all]:
            f.close()

    # Generate summary
    with open(summary_file, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("ACMG Secondary Findings v3.2 - Extraction Summary\n")
        f.write("=" * 80 + "\n")
        f.write(f"Input file: {input_tsv}\n")
        f.write(f"Output directory: {output_dir}\n")
        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Variant Counts\n")
        f.write("=" * 80 + "\n")
        f.write(f"Total variants screened:        {counts['total']:,}\n")
        f.write(f"ACMG SF gene variants:          {counts['acmg_genes']:,}\n")
        f.write(f"ClinVar pathogenic:             {counts['clinvar_pathogenic']:,}\n")
        f.write(f"HIGH IMPACT:                    {counts['high_impact']:,}\n")
        f.write(f"High pathogenicity score:       {counts['high_score']:,}\n")
        f.write(f"VUS:                            {counts['vus']:,}\n")
        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Category Distribution\n")
        f.write("=" * 80 + "\n")
        for category, count in sorted(category_counts.items(), key=lambda x: -x[1]):
            f.write(f"{category:<20} {count:>8}\n")
        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Top 20 Genes\n")
        f.write("=" * 80 + "\n")
        for gene, count in sorted(gene_counts.items(), key=lambda x: -x[1])[:20]:
            f.write(f"{gene:<10} {count:>8}\n")
        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Output Files\n")
        f.write("=" * 80 + "\n")
        f.write(f"Pathogenic/Likely pathogenic:  {sf_pathogenic_file}\n")
        f.write(f"VUS (high score):              {sf_vus_file}\n")
        f.write(f"All ACMG SF variants:          {sf_all_file}\n")
        f.write(f"Summary:                       {summary_file}\n")
        f.write("=" * 80 + "\n")

    print(f"\n✅ Secondary Findings extraction complete:")
    print(f"  Total variants:           {counts['total']:,}")
    print(f"  ACMG SF gene variants:    {counts['acmg_genes']:,}")
    print(f"  ClinVar pathogenic:       {counts['clinvar_pathogenic']:,}")
    print(f"  HIGH IMPACT:              {counts['high_impact']:,}")
    print(f"  High score:               {counts['high_score']:,}")
    print(f"  VUS:                      {counts['vus']:,}")
    print(f"\nSummary: {summary_file}")

    return counts


def main():
    parser = argparse.ArgumentParser(
        description='Extract ACMG Secondary Findings v3.2',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
ACMG Secondary Findings v3.2 (2023) includes 81 genes associated with:
  - Hereditary cancer predisposition
  - Cardiovascular conditions
  - Metabolic conditions
  - Other medically actionable conditions

Examples:
  %(prog)s -i Pedigree1_all_variants.tsv -o secondary_findings/
  %(prog)s -i Pedigree1_all_variants.tsv -o secondary_findings/ --include-vus

References:
  Miller et al. (2023) ACMG SF v3.2
  https://www.ncbi.nlm.nih.gov/clinvar/docs/acmg/
        """
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output-dir', required=True, help='Output directory')
    parser.add_argument('--include-vus', action='store_true',
                       help='Include VUS in output')

    args = parser.parse_args()

    import os
    os.makedirs(args.output_dir, exist_ok=True)

    counts = extract_secondary_findings(args.input, args.output_dir, args.include_vus)
    sys.exit(0)


if __name__ == '__main__':
    main()
