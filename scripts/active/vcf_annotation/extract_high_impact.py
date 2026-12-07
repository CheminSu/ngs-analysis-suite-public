#!/usr/bin/env python3
"""
Extract high-impact and high-scoring variants from parsed VEP TSV
- High IMPACT variants (frameshift, stop_gained, splice variants)
- High pathogenicity scores (REVEL >= 0.5, CADD >= 20, etc.)
- ClinVar pathogenic variants
- G2P gene matches
"""

import sys
import csv
import argparse
from collections import defaultdict


def is_high_impact_consequence(consequence):
    """Check if consequence is high impact"""
    high_impact = [
        'frameshift_variant',
        'stop_gained',
        'stop_lost',
        'start_lost',
        'splice_acceptor_variant',
        'splice_donor_variant',
        'transcript_ablation',
        'transcript_amplification'
    ]
    return any(h in consequence for h in high_impact)


def is_moderate_impact_consequence(consequence):
    """Check if consequence is moderate impact"""
    moderate_impact = [
        'missense_variant',
        'inframe_deletion',
        'inframe_insertion',
        'protein_altering_variant'
    ]
    return any(m in consequence for m in moderate_impact)


def calculate_pathogenicity_score(row):
    """Calculate pathogenicity score based on multiple predictors"""
    score = 0
    reasons = []

    # ClinVar (10 points)
    clinvar = row.get('ClinVar_CLNSIG', '')
    if 'Pathogenic' in clinvar or 'Likely_pathogenic' in clinvar:
        score += 10
        reasons.append('ClinVar_pathogenic')

    # REVEL >= 0.75 (8 points), >= 0.5 (5 points)
    revel = row.get('REVEL_score', '')
    if revel and revel != '.':
        try:
            revel_val = float(revel)
            if revel_val >= 0.75:
                score += 8
                reasons.append(f'REVEL={revel_val:.3f}')
            elif revel_val >= 0.5:
                score += 5
                reasons.append(f'REVEL={revel_val:.3f}')
        except:
            pass

    # CADD >= 30 (7 points), >= 20 (4 points)
    cadd = row.get('CADD_phred', '')
    if cadd and cadd != '.':
        try:
            cadd_val = float(cadd)
            if cadd_val >= 30:
                score += 7
                reasons.append(f'CADD={cadd_val:.1f}')
            elif cadd_val >= 20:
                score += 4
                reasons.append(f'CADD={cadd_val:.1f}')
        except:
            pass

    # AlphaMissense (6 points for pathogenic)
    am_pred = row.get('AlphaMissense_pred', '')
    if am_pred == 'pathogenic':
        score += 6
        reasons.append('AlphaMissense_pathogenic')
    elif am_pred == 'likely_pathogenic':
        score += 3
        reasons.append('AlphaMissense_likely_pathogenic')

    # MetaSVM/MetaLR (3 points each)
    meta_svm = row.get('MetaSVM_pred', '')
    if meta_svm == 'D':
        score += 3
        reasons.append('MetaSVM_D')

    meta_lr = row.get('MetaLR_pred', '')
    if meta_lr == 'D':
        score += 3
        reasons.append('MetaLR_D')

    # SIFT (2 points)
    sift = row.get('SIFT_pred', '')
    if sift in ['D', 'deleterious']:
        score += 2
        reasons.append('SIFT_deleterious')

    # PolyPhen (2 points)
    polyphen = row.get('PolyPhen', '')
    if 'probably_damaging' in polyphen:
        score += 2
        reasons.append('PolyPhen_damaging')

    return score, '; '.join(reasons)


def has_g2p_match(row):
    """Check if variant is in a G2P gene"""
    g2p = row.get('G2P_complete', '')
    return g2p and g2p != '.' and g2p != ''


def extract_high_impact(input_tsv, output_dir, min_pathogenicity_score=5):
    """Extract high impact variants and categorize them"""

    print(f"Extracting high-impact variants from: {input_tsv}")
    print(f"Minimum pathogenicity score: {min_pathogenicity_score}")

    # Output files
    high_impact_file = f"{output_dir}/high_impact_variants.tsv"
    high_score_file = f"{output_dir}/high_pathogenicity_score.tsv"
    clinvar_path_file = f"{output_dir}/clinvar_pathogenic.tsv"
    g2p_file = f"{output_dir}/g2p_gene_matches.tsv"
    top_candidates_file = f"{output_dir}/top_candidate_variants.tsv"

    counts = {
        'total': 0,
        'high_impact': 0,
        'high_score': 0,
        'clinvar_path': 0,
        'g2p_match': 0,
        'top_candidates': 0
    }

    # Gene statistics
    gene_stats = defaultdict(lambda: {'count': 0, 'max_score': 0})

    with open(input_tsv) as f_in:
        reader = csv.DictReader(f_in, delimiter='\t')
        fieldnames = reader.fieldnames + ['PATHOGENICITY_SCORE', 'PATH_REASONS']

        # Open all output files
        f_high_impact = open(high_impact_file, 'w', newline='')
        f_high_score = open(high_score_file, 'w', newline='')
        f_clinvar = open(clinvar_path_file, 'w', newline='')
        f_g2p = open(g2p_file, 'w', newline='')
        f_top = open(top_candidates_file, 'w', newline='')

        w_high_impact = csv.DictWriter(f_high_impact, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        w_high_score = csv.DictWriter(f_high_score, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        w_clinvar = csv.DictWriter(f_clinvar, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        w_g2p = csv.DictWriter(f_g2p, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
        w_top = csv.DictWriter(f_top, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')

        # Write headers
        for writer in [w_high_impact, w_high_score, w_clinvar, w_g2p, w_top]:
            writer.writeheader()

        for row in reader:
            counts['total'] += 1

            consequence = row.get('Consequence', '')
            impact = row.get('IMPACT', '')
            gene = row.get('SYMBOL', '')

            # Calculate pathogenicity score
            path_score, path_reasons = calculate_pathogenicity_score(row)
            row['PATHOGENICITY_SCORE'] = str(path_score)
            row['PATH_REASONS'] = path_reasons

            # Update gene statistics
            if gene and gene != '':
                gene_stats[gene]['count'] += 1
                if path_score > gene_stats[gene]['max_score']:
                    gene_stats[gene]['max_score'] = path_score

            # High IMPACT consequence
            if is_high_impact_consequence(consequence):
                counts['high_impact'] += 1
                w_high_impact.writerow(row)

            # High pathogenicity score
            if path_score >= min_pathogenicity_score:
                counts['high_score'] += 1
                w_high_score.writerow(row)

            # ClinVar pathogenic
            if 'athogenic' in row.get('ClinVar_CLNSIG', ''):
                counts['clinvar_path'] += 1
                w_clinvar.writerow(row)

            # G2P gene match
            if has_g2p_match(row):
                counts['g2p_match'] += 1
                w_g2p.writerow(row)

            # Top candidates (high impact OR high score >= 10)
            if is_high_impact_consequence(consequence) or path_score >= 10:
                counts['top_candidates'] += 1
                w_top.writerow(row)

        # Close files
        for f in [f_high_impact, f_high_score, f_clinvar, f_g2p, f_top]:
            f.close()

    # Generate summary
    summary_file = f"{output_dir}/extraction_summary.txt"
    with open(summary_file, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("High-Impact Variant Extraction Summary\n")
        f.write("=" * 80 + "\n")
        f.write(f"Input file: {input_tsv}\n")
        f.write(f"Output directory: {output_dir}\n")
        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Variant Counts\n")
        f.write("=" * 80 + "\n")
        f.write(f"Total variants:                {counts['total']:,}\n")
        f.write(f"High IMPACT consequences:      {counts['high_impact']:,}\n")
        f.write(f"High pathogenicity score:      {counts['high_score']:,}\n")
        f.write(f"ClinVar pathogenic:            {counts['clinvar_path']:,}\n")
        f.write(f"G2P gene matches:              {counts['g2p_match']:,}\n")
        f.write(f"Top candidate variants:        {counts['top_candidates']:,}\n")
        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Top 30 Genes by Variant Count\n")
        f.write("=" * 80 + "\n")
        f.write(f"{'Gene':<15} {'Count':>8} {'Max Score':>12}\n")
        f.write("-" * 80 + "\n")

        sorted_genes = sorted(gene_stats.items(), key=lambda x: x[1]['count'], reverse=True)
        for gene, stats in sorted_genes[:30]:
            f.write(f"{gene:<15} {stats['count']:>8} {stats['max_score']:>12}\n")

        f.write("\n")
        f.write("=" * 80 + "\n")
        f.write("Output Files\n")
        f.write("=" * 80 + "\n")
        f.write(f"High IMPACT:          {high_impact_file}\n")
        f.write(f"High pathogenicity:   {high_score_file}\n")
        f.write(f"ClinVar pathogenic:   {clinvar_path_file}\n")
        f.write(f"G2P matches:          {g2p_file}\n")
        f.write(f"Top candidates:       {top_candidates_file}\n")
        f.write(f"Summary:              {summary_file}\n")
        f.write("=" * 80 + "\n")

    print(f"\n✅ Extraction complete:")
    print(f"  Total variants:           {counts['total']:,}")
    print(f"  High IMPACT:              {counts['high_impact']:,}")
    print(f"  High pathogenicity:       {counts['high_score']:,}")
    print(f"  ClinVar pathogenic:       {counts['clinvar_path']:,}")
    print(f"  G2P matches:              {counts['g2p_match']:,}")
    print(f"  Top candidates:           {counts['top_candidates']:,}")
    print(f"\nSummary: {summary_file}")

    return counts


def main():
    parser = argparse.ArgumentParser(
        description='Extract high-impact variants from parsed VEP TSV',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i Pedigree1_de_novo.tsv -o high_impact_output/
  %(prog)s -i Pedigree1_recessive.tsv -o high_impact_output/ --min-score 8

Pathogenicity Scoring:
  ClinVar pathogenic:          10 points
  REVEL >= 0.75:                8 points
  CADD >= 30:                   7 points
  AlphaMissense pathogenic:     6 points
  REVEL >= 0.5:                 5 points
  CADD >= 20:                   4 points
  MetaSVM/MetaLR damaging:      3 points each
  SIFT deleterious:             2 points
  PolyPhen damaging:            2 points
        """
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output-dir', required=True, help='Output directory')
    parser.add_argument('-s', '--min-score', type=int, default=5,
                       help='Minimum pathogenicity score (default: 5)')

    args = parser.parse_args()

    import os
    os.makedirs(args.output_dir, exist_ok=True)

    counts = extract_high_impact(args.input, args.output_dir, args.min_score)
    sys.exit(0 if counts['top_candidates'] >= 0 else 1)


if __name__ == '__main__':
    main()
