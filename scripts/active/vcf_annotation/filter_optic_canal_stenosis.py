#!/usr/bin/env python3
"""
Filter variants associated with optic canal stenosis
視神経管狭窄症に関連するバリアントのフィルタリング
"""

import sys
import csv
import argparse
from collections import defaultdict

# Genes associated with optic canal stenosis
# 視神経管狭窄症に関連する遺伝子
OPTIC_CANAL_GENES = {
    # Craniofacial dysostosis (頭蓋顔面骨異形成症)
    'FGFR1': {
        'inheritance': ['AD'],
        'diseases': ['Pfeiffer syndrome', 'Craniosynostosis'],
        'mechanism': 'Craniosynostosis causing optic canal narrowing'
    },
    'FGFR2': {
        'inheritance': ['AD'],
        'diseases': ['Apert syndrome', 'Crouzon syndrome', 'Pfeiffer syndrome'],
        'mechanism': 'Craniosynostosis with midface hypoplasia'
    },
    'FGFR3': {
        'inheritance': ['AD'],
        'diseases': ['Crouzon syndrome with acanthosis nigricans', 'Achondroplasia'],
        'mechanism': 'Foramen magnum stenosis, skull base abnormalities'
    },
    'TWIST1': {
        'inheritance': ['AD'],
        'diseases': ['Saethre-Chotzen syndrome'],
        'mechanism': 'Craniosynostosis'
    },
    'TCF12': {
        'inheritance': ['AD'],
        'diseases': ['Craniosynostosis type 3'],
        'mechanism': 'Coronal craniosynostosis'
    },
    'EFNB1': {
        'inheritance': ['XL'],
        'diseases': ['Craniofrontonasal dysplasia'],
        'mechanism': 'Craniosynostosis with facial asymmetry'
    },

    # Osteopetrosis (大理石骨病) - Most common cause
    'CLCN7': {
        'inheritance': ['AD', 'AR'],
        'diseases': ['Osteopetrosis type 4 (AD)', 'Osteopetrosis type 2 (AR)'],
        'mechanism': 'Bone sclerosis causing foraminal stenosis - MOST COMMON'
    },
    'TCIRG1': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis type 1 (infantile malignant)'],
        'mechanism': 'Severe bone sclerosis, multiple cranial nerve compressions'
    },
    'OSTM1': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis with renal tubular acidosis'],
        'mechanism': 'Bone sclerosis with neurodegeneration'
    },
    'PLEKHM1': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis type 6'],
        'mechanism': 'Intermediate severe osteopetrosis'
    },
    'SNX10': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis type 8'],
        'mechanism': 'Malignant infantile osteopetrosis'
    },
    'TNFRSF11A': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis type 7'],
        'mechanism': 'RANK deficiency osteopetrosis'
    },
    'TNFSF11': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis type 2'],
        'mechanism': 'RANKL deficiency'
    },
    'CA2': {
        'inheritance': ['AR'],
        'diseases': ['Osteopetrosis with renal tubular acidosis'],
        'mechanism': 'Carbonic anhydrase II deficiency'
    },

    # Fibrous dysplasia (線維性骨異形成症)
    'GNAS': {
        'inheritance': ['Somatic mosaic'],
        'diseases': ['McCune-Albright syndrome', 'Fibrous dysplasia'],
        'mechanism': 'Fibro-osseous lesions of skull base'
    },

    # Paget disease of bone (パジェット病)
    'SQSTM1': {
        'inheritance': ['AD'],
        'diseases': ['Paget disease of bone 3'],
        'mechanism': 'Bone remodeling disorder affecting skull'
    },
    'TNFRSF11A': {  # Also in osteopetrosis
        'inheritance': ['AD'],
        'diseases': ['Paget disease of bone 5'],
        'mechanism': 'Abnormal osteoclast activity'
    },
    'VCP': {
        'inheritance': ['AD'],
        'diseases': ['Inclusion body myopathy with Paget disease'],
        'mechanism': 'Bone thickening with nerve compression'
    },

    # Osteogenesis imperfecta (骨形成不全症) - skull base abnormalities
    'COL1A1': {
        'inheritance': ['AD'],
        'diseases': ['Osteogenesis imperfecta type 1-4'],
        'mechanism': 'Basilar invagination, skull base deformity'
    },
    'COL1A2': {
        'inheritance': ['AD'],
        'diseases': ['Osteogenesis imperfecta'],
        'mechanism': 'Skull base abnormalities'
    },
    'IFITM5': {
        'inheritance': ['AD'],
        'diseases': ['Osteogenesis imperfecta type V'],
        'mechanism': 'Hyperplastic callus formation'
    },

    # Achondroplasia group (軟骨無形成症群)
    # 'FGFR3': {  # Already listed above
    #     'inheritance': ['AD'],
    #     'diseases': ['Achondroplasia'],
    #     'mechanism': 'Narrowed skull base foramina, foramen magnum stenosis'
    # },

    # Craniometaphyseal dysplasia (頭蓋骨幹端異形成症)
    'ANKH': {
        'inheritance': ['AD'],
        'diseases': ['Craniometaphyseal dysplasia'],
        'mechanism': 'Progressive skull hyperostosis with foraminal narrowing'
    },
    'GJA1': {
        'inheritance': ['AR'],
        'diseases': ['Craniometaphyseal dysplasia AR type'],
        'mechanism': 'Severe cranial sclerosis'
    },

    # Frontometaphyseal dysplasia
    'FLNA': {
        'inheritance': ['XL'],
        'diseases': ['Frontometaphyseal dysplasia', 'Otopalatodigital syndrome'],
        'mechanism': 'Skull hyperostosis'
    },

    # Caffey disease (カフェ病)
    'COL1A1': {  # Already listed
        'inheritance': ['AD'],
        'diseases': ['Caffey disease'],
        'mechanism': 'Infantile cortical hyperostosis'
    },

    # Van Buchem disease
    'SOST': {
        'inheritance': ['AR'],
        'diseases': ['Van Buchem disease', 'Sclerosteosis'],
        'mechanism': 'Cranial hyperostosis with nerve compression'
    },

    # Camurati-Engelmann disease (カムラティ・エンゲルマン病)
    'TGFB1': {
        'inheritance': ['AD'],
        'diseases': ['Camurati-Engelmann disease'],
        'mechanism': 'Progressive diaphyseal dysplasia with cranial involvement'
    },

    # Neurofibromatosis (神経線維腫症)
    'NF1': {
        'inheritance': ['AD'],
        'diseases': ['Neurofibromatosis type 1'],
        'mechanism': 'Sphenoid wing dysplasia, optic nerve glioma'
    },

    # Mucolipidosis (ムコリピドーシス)
    'GNPTAB': {
        'inheritance': ['AR'],
        'diseases': ['Mucolipidosis II/III'],
        'mechanism': 'Skeletal dysplasia with thickened bones'
    },

    # Mucopolysaccharidosis (ムコ多糖症)
    'IDS': {
        'inheritance': ['XL'],
        'diseases': ['Mucopolysaccharidosis type II (Hunter syndrome)'],
        'mechanism': 'GAG accumulation causing bone thickening'
    },
    'IDUA': {
        'inheritance': ['AR'],
        'diseases': ['Mucopolysaccharidosis type I (Hurler/Scheie)'],
        'mechanism': 'Progressive bone thickening'
    },

    # X-linked hypophosphatemia
    'PHEX': {
        'inheritance': ['XL'],
        'diseases': ['X-linked hypophosphatemia'],
        'mechanism': 'Craniosynostosis, skull thickening'
    },
}

def filter_optic_canal_variants(input_tsv, output_file):
    """Filter variants in genes associated with optic canal stenosis"""

    print(f"Filtering optic canal stenosis-related variants from: {input_tsv}")

    variants = []
    gene_variant_count = defaultdict(lambda: {
        'total': 0,
        'HIGH': 0,
        'MODERATE': 0,
        'HET': 0,
        'HOM': 0,
        'variants': []
    })

    with open(input_tsv, 'r', encoding='utf-8') as f_in:
        reader = csv.DictReader(f_in, delimiter='\t')
        fieldnames = reader.fieldnames

        for row in reader:
            gene_symbol = row.get('SYMBOL', '')

            if gene_symbol in OPTIC_CANAL_GENES:
                variants.append(row)

                impact = row.get('IMPACT', '')
                zyg = row.get('ZYG', '')

                gene_variant_count[gene_symbol]['total'] += 1
                if impact == 'HIGH':
                    gene_variant_count[gene_symbol]['HIGH'] += 1
                elif impact == 'MODERATE':
                    gene_variant_count[gene_symbol]['MODERATE'] += 1

                if zyg == 'HET':
                    gene_variant_count[gene_symbol]['HET'] += 1
                elif zyg == 'HOM':
                    gene_variant_count[gene_symbol]['HOM'] += 1

                # Store important variants
                if impact in ['HIGH', 'MODERATE']:
                    gene_variant_count[gene_symbol]['variants'].append({
                        'pos': f"{row['CHROM']}:{row['POS']}",
                        'change': f"{row['REF']}>{row['ALT']}",
                        'consequence': row['Consequence'],
                        'impact': impact,
                        'zyg': zyg
                    })

    # Write output
    with open(output_file, 'w', encoding='utf-8', newline='') as f_out:
        writer = csv.DictWriter(f_out, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        for row in variants:
            writer.writerow(row)

    print(f"\n✅ Found {len(variants)} variants in optic canal stenosis-related genes")
    print(f"   Output: {output_file}")

    # Summary by disease category
    print(f"\n📊 Variants by disease category:\n")

    categories = {
        'Craniosynostosis': ['FGFR1', 'FGFR2', 'FGFR3', 'TWIST1', 'TCF12', 'EFNB1'],
        'Osteopetrosis (大理石骨病)': ['CLCN7', 'TCIRG1', 'OSTM1', 'PLEKHM1', 'SNX10',
                                      'TNFRSF11A', 'TNFSF11', 'CA2'],
        'Fibrous Dysplasia': ['GNAS'],
        'Paget Disease': ['SQSTM1', 'VCP'],
        'Osteogenesis Imperfecta': ['COL1A1', 'COL1A2', 'IFITM5'],
        'Craniometaphyseal Dysplasia': ['ANKH', 'GJA1'],
        'Other Sclerosing Bone Disorders': ['SOST', 'TGFB1', 'FLNA'],
        'Neurofibromatosis': ['NF1'],
        'Storage Diseases': ['GNPTAB', 'IDS', 'IDUA'],
        'Hypophosphatemia': ['PHEX']
    }

    for category, genes in categories.items():
        cat_total = sum(gene_variant_count[g]['total'] for g in genes if g in gene_variant_count)
        if cat_total > 0:
            print(f"【{category}】")
            for gene in genes:
                if gene in gene_variant_count:
                    data = gene_variant_count[gene]
                    info = OPTIC_CANAL_GENES[gene]
                    inheritance = '/'.join(info['inheritance'])
                    print(f"  {gene:12s} ({inheritance:8s}): {data['total']:3d} variants "
                          f"(HIGH:{data['HIGH']}, MOD:{data['MODERATE']}, "
                          f"HET:{data['HET']}, HOM:{data['HOM']})")

                    # Show disease and mechanism
                    print(f"    Disease: {', '.join(info['diseases'])}")
                    print(f"    Mechanism: {info['mechanism']}")

                    # Show important variants
                    if data['variants']:
                        for var in data['variants'][:2]:
                            print(f"      → {var['pos']} {var['change']} ({var['zyg']}) - "
                                  f"{var['impact']}: {var['consequence']}")
                    print()

    # Highlight most clinically important findings
    print("\n⚠️  臨床的に最も重要な所見:\n")

    priority_genes = {
        'CLCN7': '最も一般的な視神経管狭窄の原因（大理石骨病）',
        'TCIRG1': '重症型大理石骨病（乳児悪性型）',
        'FGFR2': 'Crouzon症候群・Apert症候群',
        'FGFR3': '軟骨無形成症（foramen magnum狭窄）',
        'GNAS': 'McCune-Albright症候群（線維性骨異形成）',
        'NF1': '神経線維腫症1型（視神経膠腫）'
    }

    for gene, description in priority_genes.items():
        if gene in gene_variant_count and gene_variant_count[gene]['total'] > 0:
            data = gene_variant_count[gene]
            print(f"● {gene}: {description}")
            print(f"  総バリアント数: {data['total']} (HIGH/MODERATE: {data['HIGH']+data['MODERATE']})")
            if data['HOM'] > 0:
                print(f"  ⚠️  Homozygous variants: {data['HOM']}")
            print()

    return len(variants)

def main():
    parser = argparse.ArgumentParser(
        description='Filter variants associated with optic canal stenosis'
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output', required=True, help='Output TSV file')

    args = parser.parse_args()

    count = filter_optic_canal_variants(args.input, args.output)
    sys.exit(0 if count > 0 else 1)

if __name__ == '__main__':
    main()
