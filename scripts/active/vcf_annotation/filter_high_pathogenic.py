#!/usr/bin/env python3
"""
Filter highly pathogenic variants using multiple criteria
"""

import sys
import csv
import argparse

def is_high_pathogenic(row):
    """Determine if variant is highly pathogenic based on multiple criteria"""

    score = 0
    reasons = []

    # Criterion 1: ClinVar Pathogenic/Likely Pathogenic (HIGHEST PRIORITY)
    clinvar_sig = row.get('ClinVar_CLNSIG', '') or row.get('clinvar_clnsig', '')
    if 'pathogenic' in clinvar_sig.lower() or 'likely_pathogenic' in clinvar_sig.lower():
        score += 10
        reasons.append(f"ClinVar:{clinvar_sig}")

    # Criterion 2: REVEL score >= 0.75 (very high pathogenicity)
    revel_str = row.get('REVEL_score', '')
    if revel_str and revel_str != '.':
        try:
            revel_scores = [float(x) for x in revel_str.replace('; ', ';').split(';')
                           if x and x != '.']
            if revel_scores:
                max_revel = max(revel_scores)
                if max_revel >= 0.75:
                    score += 5
                    reasons.append(f"REVEL:{max_revel:.3f}")
                elif max_revel >= 0.5:
                    score += 2
                    reasons.append(f"REVEL:{max_revel:.3f}")
        except:
            pass

    # Criterion 3: CADD phred >= 20 (top 1% deleterious)
    cadd_str = row.get('CADD_phred', '')
    if cadd_str and cadd_str != '.':
        try:
            cadd_scores = [float(x) for x in cadd_str.replace('; ', ';').split(';')
                          if x and x != '.']
            if cadd_scores:
                max_cadd = max(cadd_scores)
                if max_cadd >= 30:
                    score += 3
                    reasons.append(f"CADD:{max_cadd:.1f}")
                elif max_cadd >= 20:
                    score += 1
        except:
            pass

    # Criterion 4: AlphaMissense pathogenic
    am_pred = row.get('AlphaMissense_pred', '')
    if 'pathogenic' in am_pred.lower():
        score += 3
        reasons.append("AlphaMissense:pathogenic")

    # Criterion 5: HIGH or MODERATE IMPACT
    impact = row.get('IMPACT', '')
    consequence = row.get('Consequence', '')

    if impact == 'HIGH':
        score += 5
        reasons.append(f"IMPACT:HIGH({consequence})")
    elif impact == 'MODERATE':
        score += 2
        reasons.append(f"IMPACT:MODERATE({consequence})")

    # Criterion 6: Multiple damaging predictions
    damaging_count = 0

    sift_pred = row.get('SIFT_pred', '')
    if 'D' in sift_pred:  # Deleterious
        damaging_count += 1

    polyphen = row.get('PolyPhen', '')
    if 'probably_damaging' in polyphen.lower() or 'possibly_damaging' in polyphen.lower():
        damaging_count += 1

    metasvm = row.get('MetaSVM_pred', '')
    if 'D' in metasvm:
        damaging_count += 1

    metalr = row.get('MetaLR_pred', '')
    if 'D' in metalr:
        damaging_count += 1

    if damaging_count >= 3:
        score += 3
        reasons.append(f"Multi-pred:{damaging_count}/4")
    elif damaging_count >= 2:
        score += 1

    # Criterion 7: Rare variant (AF < 0.001 or not in population databases)
    af_fields = ['gnomADe_AF', 'gnomADg_AF', 'MAX_AF']
    max_af = 0
    has_af = False

    for af_field in af_fields:
        af_str = row.get(af_field, '')
        if af_str and af_str != '.' and af_str != '':
            has_af = True
            try:
                af_values = [float(x.strip()) for x in af_str.replace('; ', ';').split(';')
                           if x and x != '.']
                if af_values:
                    max_af = max(max_af, max(af_values))
            except:
                pass

    if not has_af or max_af < 0.001:
        score += 2
        if has_af:
            reasons.append(f"AF:{max_af:.6f}")
        else:
            reasons.append("AF:novel")

    # Criterion 8: G2P association
    g2p = row.get('G2P_complete', '')
    if g2p and g2p != '.':
        score += 3
        reasons.append("G2P")

    return score, reasons

def filter_high_pathogenic(input_tsv, output_tsv, min_score=5):
    """Filter highly pathogenic variants"""

    print(f"Filtering highly pathogenic variants (score >= {min_score}) from: {input_tsv}")

    filtered_count = 0
    variants_by_score = {}

    with open(input_tsv, 'r', encoding='utf-8') as f_in, \
         open(output_tsv, 'w', encoding='utf-8', newline='') as f_out:

        reader = csv.DictReader(f_in, delimiter='\t')

        # Add pathogenicity score column
        fieldnames = reader.fieldnames + ['Pathogenicity_Score', 'Pathogenicity_Reasons']
        writer = csv.DictWriter(f_out, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()

        for row in reader:
            score, reasons = is_high_pathogenic(row)

            if score >= min_score:
                row['Pathogenicity_Score'] = str(score)
                row['Pathogenicity_Reasons'] = '; '.join(reasons)
                writer.writerow(row)
                filtered_count += 1

                # Track score distribution
                if score not in variants_by_score:
                    variants_by_score[score] = 0
                variants_by_score[score] += 1

    print(f"\n✅ Found {filtered_count} highly pathogenic variants")
    print(f"\nScore distribution:")
    for score in sorted(variants_by_score.keys(), reverse=True):
        print(f"  Score {score:2d}: {variants_by_score[score]:5d} variants")

    print(f"\nOutput: {output_tsv}")
    return filtered_count

def main():
    parser = argparse.ArgumentParser(description='Filter highly pathogenic variants')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')
    parser.add_argument('-s', '--min-score', type=int, default=5,
                       help='Minimum pathogenicity score (default: 5)')

    args = parser.parse_args()

    count = filter_high_pathogenic(args.input, args.output, args.min_score)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
