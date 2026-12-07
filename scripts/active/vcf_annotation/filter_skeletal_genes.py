#!/usr/bin/env python3
"""
Filter skeletal dysplasia related variants by inheritance pattern
"""

import sys
import csv
import argparse
from collections import defaultdict

# Major skeletal dysplasia genes and their inheritance patterns
SKELETAL_GENES = {
    # Collagen disorders
    'COL1A1': ['AD'],  # Osteogenesis imperfecta
    'COL1A2': ['AD'],  # Osteogenesis imperfecta
    'COL2A1': ['AD'],  # Spondyloepiphyseal dysplasia, Stickler syndrome
    'COL9A1': ['AD', 'AR'],  # Multiple epiphyseal dysplasia
    'COL9A2': ['AD', 'AR'],
    'COL9A3': ['AD', 'AR'],
    'COL10A1': ['AD'],  # Metaphyseal chondrodysplasia
    'COL11A1': ['AD'],  # Stickler syndrome
    'COL11A2': ['AD', 'AR'],  # Stickler syndrome, OSMED

    # FGFR-related
    'FGFR1': ['AD'],  # Pfeiffer syndrome
    'FGFR2': ['AD'],  # Apert, Crouzon syndrome
    'FGFR3': ['AD'],  # Achondroplasia, Hypochondroplasia, Thanatophoric dysplasia

    # Achondroplasia group
    'SHOX': ['AD'],  # Short stature
    'NPR2': ['AD', 'AR'],  # Acromesomelic dysplasia
    'ACAN': ['AD'],  # Short stature

    # Spondyloepiphyseal dysplasia
    'TRPV4': ['AD'],  # Brachyolmia, metatropic dysplasia
    'COMP': ['AD'],  # Pseudoachondroplasia, MED
    'MATN3': ['AD'],  # Multiple epiphyseal dysplasia

    # Metaphyseal dysplasia
    'RMRP': ['AR'],  # Cartilage-hair hypoplasia
    'SBDS': ['AR'],  # Shwachman-Diamond syndrome
    'MMP13': ['AD'],  # Metaphyseal dysplasia

    # Diastrophic dysplasia group
    'SLC26A2': ['AR'],  # Diastrophic dysplasia, achondrogenesis
    'DTDST': ['AR'],  # Same as SLC26A2

    # Osteogenesis imperfecta (additional)
    'IFITM5': ['AD'],  # OI type V
    'SERPINF1': ['AR'],  # OI type VI
    'CRTAP': ['AR'],  # OI type VII
    'P3H1': ['AR'],  # OI type VIII
    'PPIB': ['AR'],  # OI type IX
    'SERPINH1': ['AR'],  # OI type X
    'FKBP10': ['AR'],  # OI type XI
    'SP7': ['AR'],  # OI type XII
    'BMP1': ['AR'],  # OI type XIII
    'TMEM38B': ['AR'],  # OI type XIV
    'WNT1': ['AR', 'AD'],  # OI type XV
    'CREB3L1': ['AR'],  # OI type XVI
    'SPARC': ['AR'],  # OI type XVII
    'TENT5A': ['AR'],  # OI type XVIII
    'MBTPS2': ['XL'],  # OI type XIX
    'MESD': ['AR'],  # OI type XX

    # Achondrogenesis/Hypochondrogenesis
    'COL2A1': ['AD'],  # Already listed
    'TRIP11': ['AR'],  # Achondrogenesis type 1A

    # Spondylometaphyseal dysplasia
    'TRPV4': ['AD'],  # Already listed
    'PCYT1A': ['AR'],
    'GPX4': ['AR'],

    # Craniosynostosis
    'TWIST1': ['AD'],  # Saethre-Chotzen syndrome
    'MSX2': ['AD'],  # Craniosynostosis
    'EFNB1': ['XL'],  # Craniofrontonasal dysplasia

    # Short rib-polydactyly/Asphyxiating thoracic dysplasia
    'DYNC2H1': ['AR'],  # Short rib-polydactyly
    'IFT80': ['AR'],  # Jeune syndrome
    'WDR35': ['AR'],  # Cranioectodermal dysplasia
    'IFT140': ['AR'],  # Jeune syndrome
    'WDR19': ['AR'],  # Cranioectodermal dysplasia

    # Cleidocranial dysplasia
    'RUNX2': ['AD'],

    # Fibrodysplasia ossificans progressiva
    'ACVR1': ['AD'],

    # Progressive osseous heteroplasia
    'GNAS': ['AD'],

    # Campomelic dysplasia
    'SOX9': ['AD'],

    # Ellis-van Creveld syndrome
    'EVC': ['AR'],
    'EVC2': ['AR'],

    # Langer mesomelic dysplasia
    'SHOX': ['AR', 'AD'],  # Already listed

    # Robinow syndrome
    'ROR2': ['AR'],  # Recessive form
    'WNT5A': ['AD'],  # Dominant form
    'DVL1': ['AD'],
    'DVL3': ['AD'],

    # Larsen syndrome
    'FLNB': ['AD'],

    # Atelosteogenesis
    'FLNB': ['AD'],  # Already listed
    'SLC26A2': ['AR'],  # Already listed

    # Nail-patella syndrome
    'LMX1B': ['AD'],

    # Multiple epiphyseal dysplasia (additional)
    'SLC26A2': ['AR'],  # Already listed

    # Stuve-Wiedemann syndrome
    'LIFR': ['AR'],

    # Blomstrand chondrodysplasia
    'PTH1R': ['AR'],

    # Jansen metaphyseal chondrodysplasia
    'PTH1R': ['AD'],  # Different mutations

    # Schmid metaphyseal chondrodysplasia
    'COL10A1': ['AD'],  # Already listed

    # Kniest dysplasia
    'COL2A1': ['AD'],  # Already listed

    # Dyggve-Melchior-Clausen syndrome
    'DYMECLIN': ['AR'],

    # Desbuquois dysplasia
    'CANT1': ['AR'],
    'XYLT1': ['AR'],

    # Pseudoachondroplasia
    'COMP': ['AD'],  # Already listed

    # Brachydactyly
    'IHH': ['AD'],
    'BMPR1B': ['AD', 'AR'],
    'GDF5': ['AD', 'AR'],
    'NOG': ['AD'],
    'ROR2': ['AR', 'AD'],  # Already listed
}

def filter_skeletal_variants(input_tsv, output_prefix):
    """Filter skeletal dysplasia variants by inheritance pattern"""

    print(f"Filtering skeletal dysplasia variants from: {input_tsv}")

    ad_variants = []
    ar_variants = []
    gene_variant_count = defaultdict(lambda: defaultdict(list))

    with open(input_tsv, 'r', encoding='utf-8') as f_in:
        reader = csv.DictReader(f_in, delimiter='\t')
        fieldnames = reader.fieldnames

        for row in reader:
            gene_symbol = row.get('SYMBOL', '')

            if gene_symbol in SKELETAL_GENES:
                inheritance = SKELETAL_GENES[gene_symbol]

                # Store by gene and zygosity
                zyg = row.get('ZYG', '')
                gene_variant_count[gene_symbol][zyg].append(row)

                if 'AD' in inheritance:
                    ad_variants.append(row)
                if 'AR' in inheritance:
                    ar_variants.append(row)

    # Write AD variants
    ad_file = f"{output_prefix}.skeletal_AD.tsv"
    with open(ad_file, 'w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        for row in ad_variants:
            writer.writerow(row)

    print(f"\n✅ AD (Autosomal Dominant) variants: {len(ad_variants)}")
    print(f"   Output: {ad_file}")

    # Identify potential compound heterozygous AR variants
    ar_compound_variants = []
    ar_compound_genes = []

    for gene, zyg_variants in gene_variant_count.items():
        if 'AR' in SKELETAL_GENES.get(gene, []):
            het_count = len(zyg_variants.get('HET', []))
            hom_count = len(zyg_variants.get('HOM', []))

            # Compound heterozygous: 2+ HET variants in same gene
            if het_count >= 2:
                ar_compound_variants.extend(zyg_variants['HET'])
                ar_compound_genes.append((gene, het_count))

            # Also include homozygous AR variants
            if hom_count >= 1:
                ar_compound_variants.extend(zyg_variants['HOM'])

    # Write AR compound/homozygous variants
    ar_file = f"{output_prefix}.skeletal_AR_compound.tsv"
    with open(ar_file, 'w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        for row in ar_compound_variants:
            writer.writerow(row)

    print(f"\n✅ AR Compound Het/Homozygous variants: {len(ar_compound_variants)}")
    if ar_compound_genes:
        print("   Potential compound heterozygous genes:")
        for gene, count in ar_compound_genes:
            print(f"     - {gene}: {count} heterozygous variants")
    print(f"   Output: {ar_file}")

    # Summary by gene
    print(f"\n📊 Skeletal dysplasia variants by gene:")
    gene_summary = defaultdict(int)
    for gene, zyg_variants in gene_variant_count.items():
        total = sum(len(v) for v in zyg_variants.values())
        gene_summary[gene] = total

    for gene in sorted(gene_summary.keys(), key=lambda x: gene_summary[x], reverse=True):
        inheritance = '/'.join(SKELETAL_GENES[gene])
        print(f"   {gene:15s} ({inheritance:5s}): {gene_summary[gene]:3d} variants")

    return len(ad_variants), len(ar_compound_variants)

def main():
    parser = argparse.ArgumentParser(description='Filter skeletal dysplasia variants')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file')
    parser.add_argument('-o', '--output-prefix', required=True,
                       help='Output file prefix')

    args = parser.parse_args()

    ad_count, ar_count = filter_skeletal_variants(args.input, args.output_prefix)
    sys.exit(0 if (ad_count > 0 or ar_count > 0) else 1)

if __name__ == '__main__':
    main()
