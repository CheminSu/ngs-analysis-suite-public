#!/usr/bin/env python3
"""
Skeletal Disease Integrated Analysis Summary
Combines SNV/Indel, SV, and CNV results
"""

import sys
import csv
import gzip
import argparse
from collections import defaultdict, OrderedDict

def load_gene_list(gene_file):
    """Load gene list"""
    genes = set()
    with open(gene_file) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                genes.add(line)
    return genes

def load_pathogenic_variants(tsv_file):
    """Load filtered pathogenic variants"""
    variants = []
    with open(tsv_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            variants.append(row)
    return variants

def get_gene_coordinates(genes_file='/home/user/NGS/reference/gencode.v47.annotation.gtf.gz'):
    """Extract gene coordinates from GTF"""
    gene_coords = {}

    try:
        if genes_file.endswith('.gz'):
            f = gzip.open(genes_file, 'rt')
        else:
            f = open(genes_file, 'rt')

        for line in f:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 9 or fields[2] != 'gene':
                continue

            chrom = fields[0]
            start = int(fields[3])
            end = int(fields[4])
            info = fields[8]

            # Extract gene name
            gene_name = None
            for item in info.split(';'):
                if 'gene_name' in item:
                    gene_name = item.split('"')[1]
                    break

            if gene_name:
                gene_coords[gene_name] = {
                    'chrom': chrom,
                    'start': start,
                    'end': end
                }

        f.close()
    except FileNotFoundError:
        print("Warning: Gene annotation file not found")

    return gene_coords

def check_sv_in_genes(sv_vcf, target_genes, gene_coords):
    """Check if SVs overlap target genes"""
    sv_hits = []

    if sv_vcf.endswith('.gz'):
        f = gzip.open(sv_vcf, 'rt')
    else:
        f = open(sv_vcf, 'rt')

    for line in f:
        if line.startswith('#'):
            continue

        fields = line.strip().split('\t')
        if len(fields) < 8:
            continue

        chrom = fields[0]
        pos = int(fields[1])
        sv_id = fields[2]
        ref = fields[3]
        alt = fields[4]
        qual = fields[5]
        filt = fields[6]
        info = fields[7]
        fmt = fields[8] if len(fields) > 8 else ''
        sample = fields[9] if len(fields) > 9 else ''

        # Extract SV type
        sv_type = ''
        for item in info.split(';'):
            if item.startswith('SVTYPE='):
                sv_type = item.split('=')[1]
                break

        # Check overlap with target genes
        for gene, coords in gene_coords.items():
            if gene not in target_genes:
                continue

            if coords['chrom'] == chrom:
                if coords['start'] <= pos <= coords['end']:
                    sv_hits.append({
                        'gene': gene,
                        'chrom': chrom,
                        'pos': pos,
                        'sv_id': sv_id,
                        'sv_type': sv_type,
                        'ref': ref,
                        'alt': alt,
                        'qual': qual,
                        'filter': filt,
                        'genotype': sample.split(':')[0] if ':' in sample else '.'
                    })

    f.close()
    return sv_hits

def check_cnv_in_genes(cnv_file, target_genes, gene_coords):
    """Check CNV segments overlapping target genes"""
    cnv_hits = []

    with open(cnv_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            chrom = row['chromosome']
            start = int(row['start'])
            end = int(row['end'])
            log2 = float(row['log2'])

            # Only report significant CNVs (log2 > 0.3 or < -0.3)
            if abs(log2) < 0.3:
                continue

            # Check overlap with target genes
            for gene, coords in gene_coords.items():
                if gene not in target_genes:
                    continue

                if coords['chrom'] == chrom:
                    # Check for overlap
                    if not (end < coords['start'] or start > coords['end']):
                        cnv_type = 'DUP' if log2 > 0 else 'DEL'
                        cnv_hits.append({
                            'gene': gene,
                            'chrom': chrom,
                            'start': start,
                            'end': end,
                            'log2': log2,
                            'cnv_type': cnv_type,
                            'probes': row.get('probes', ''),
                            'depth': row.get('depth', '')
                        })

    return cnv_hits

def create_summary(output_file, pathogenic_vars, sv_hits, cnv_hits):
    """Create integrated summary report"""

    with open(output_file, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("SKELETAL DISEASE INTEGRATED ANALYSIS SUMMARY\n")
        f.write("Sample: 20251107\n")
        f.write("=" * 80 + "\n\n")

        # SNV/Indel section
        f.write("=" * 80 + "\n")
        f.write("1. PATHOGENIC SNVs/Indels (AF < 0.01, High Pathogenicity)\n")
        f.write("=" * 80 + "\n\n")

        if pathogenic_vars:
            f.write(f"Total: {len(pathogenic_vars)} variants\n\n")
            for i, var in enumerate(pathogenic_vars, 1):
                f.write(f"Variant #{i}:\n")
                f.write(f"  Gene:          {var['SYMBOL']}\n")
                f.write(f"  Position:      {var['CHROM']}:{var['POS']}\n")
                f.write(f"  Variant:       {var['REF']} > {var['ALT']}\n")
                f.write(f"  Genotype:      {var['GT']}\n")
                f.write(f"  Depth:         {var['DP']} (REF:{var['REF_reads']}, ALT:{var['ALT_reads']}, VAF:{var['VAF']})\n")
                f.write(f"  Consequence:   {var['Consequence']}\n")
                f.write(f"  Impact:        {var['IMPACT_CATEGORY']}\n")
                f.write(f"  HGVSc:         {var.get('HGVSc', '')}\n")
                f.write(f"  HGVSp:         {var.get('HGVSp', '')}\n")
                f.write(f"  REVEL:         {var.get('REVEL_score', '')}\n")
                f.write(f"  CADD:          {var.get('CADD_phred', '')}\n")
                f.write(f"  ClinVar:       {var.get('ClinVar_CLNSIG', '')}\n")
                f.write(f"  gnomAD AF:     {var['MAX_AF']}\n")
                f.write(f"  Score Type:    {var['PATHOGENIC_SCORE']}\n")
                f.write("\n")
        else:
            f.write("No pathogenic variants detected\n\n")

        # SV section
        f.write("=" * 80 + "\n")
        f.write("2. STRUCTURAL VARIANTS (Manta)\n")
        f.write("=" * 80 + "\n\n")

        if sv_hits:
            f.write(f"Total: {len(sv_hits)} SVs in target genes\n\n")
            for i, sv in enumerate(sv_hits, 1):
                f.write(f"SV #{i}:\n")
                f.write(f"  Gene:       {sv['gene']}\n")
                f.write(f"  Position:   {sv['chrom']}:{sv['pos']}\n")
                f.write(f"  SV Type:    {sv['sv_type']}\n")
                f.write(f"  SV ID:      {sv['sv_id']}\n")
                f.write(f"  Genotype:   {sv['genotype']}\n")
                f.write(f"  Quality:    {sv['qual']}\n")
                f.write(f"  Filter:     {sv['filter']}\n")
                f.write("\n")
        else:
            f.write("No SVs detected in target genes\n\n")

        # CNV section
        f.write("=" * 80 + "\n")
        f.write("3. COPY NUMBER VARIANTS (CNVkit)\n")
        f.write("=" * 80 + "\n\n")

        if cnv_hits:
            f.write(f"Total: {len(cnv_hits)} significant CNVs in target genes\n\n")
            for i, cnv in enumerate(cnv_hits, 1):
                f.write(f"CNV #{i}:\n")
                f.write(f"  Gene:       {cnv['gene']}\n")
                f.write(f"  Position:   {cnv['chrom']}:{cnv['start']}-{cnv['end']}\n")
                f.write(f"  Type:       {cnv['cnv_type']}\n")
                f.write(f"  Log2 Ratio: {cnv['log2']:.3f}\n")
                f.write(f"  Probes:     {cnv['probes']}\n")
                f.write(f"  Depth:      {cnv['depth']}\n")
                f.write("\n")
        else:
            f.write("No significant CNVs detected in target genes\n\n")

        # Summary
        f.write("=" * 80 + "\n")
        f.write("SUMMARY\n")
        f.write("=" * 80 + "\n\n")

        total_findings = len(pathogenic_vars) + len(sv_hits) + len(cnv_hits)
        f.write(f"Total findings: {total_findings}\n")
        f.write(f"  - Pathogenic SNVs/Indels: {len(pathogenic_vars)}\n")
        f.write(f"  - Structural Variants:    {len(sv_hits)}\n")
        f.write(f"  - Copy Number Variants:   {len(cnv_hits)}\n")
        f.write("\n")

        # Clinical interpretation
        f.write("CLINICAL INTERPRETATION:\n")
        f.write("-" * 80 + "\n")

        if pathogenic_vars:
            for var in pathogenic_vars:
                gene = var['SYMBOL']
                gt = var['GT']
                clinvar = var.get('ClinVar_CLNSIG', '')

                f.write(f"\n{gene}:\n")
                f.write(f"  - Genotype: {gt}\n")
                f.write(f"  - {var['Consequence']}\n")

                if 'GUSB' in gene:
                    f.write(f"  - Associated with: Mucopolysaccharidosis type VII (Sly syndrome)\n")
                    f.write(f"  - Inheritance: Autosomal recessive\n")
                    if gt == '0/1':
                        f.write(f"  - Note: Heterozygous carrier state (not affected)\n")

        if total_findings == 0:
            f.write("\nNo significant pathogenic variants detected in skeletal disease genes.\n")
            f.write("Consider:\n")
            f.write("  - Lowering filtering thresholds\n")
            f.write("  - Checking for intronic or regulatory variants\n")
            f.write("  - Reviewing non-coding regions\n")
            f.write("  - Expanding gene panel\n")

        f.write("\n" + "=" * 80 + "\n")

def main():
    parser = argparse.ArgumentParser(description='Create skeletal disease integrated summary')
    parser.add_argument('-g', '--genes', required=True, help='Gene list file')
    parser.add_argument('-v', '--variants', required=True, help='Filtered pathogenic variants TSV')
    parser.add_argument('-s', '--sv', help='Manta SV VCF file')
    parser.add_argument('-c', '--cnv', help='CNVkit segments file (.cns)')
    parser.add_argument('-o', '--output', required=True, help='Output summary file')
    parser.add_argument('--gtf', help='Gene annotation GTF file')

    args = parser.parse_args()

    print("Loading target genes...")
    target_genes = load_gene_list(args.genes)
    print(f"  {len(target_genes)} genes loaded")

    print("\nLoading pathogenic variants...")
    pathogenic_vars = load_pathogenic_variants(args.variants)
    print(f"  {len(pathogenic_vars)} variants loaded")

    print("\nLoading gene coordinates...")
    if args.gtf:
        gene_coords = get_gene_coordinates(args.gtf)
    else:
        gene_coords = get_gene_coordinates()
    print(f"  {len(gene_coords)} genes mapped")

    # Process SV
    sv_hits = []
    if args.sv:
        print("\nAnalyzing structural variants...")
        sv_hits = check_sv_in_genes(args.sv, target_genes, gene_coords)
        print(f"  {len(sv_hits)} SVs in target genes")

    # Process CNV
    cnv_hits = []
    if args.cnv:
        print("\nAnalyzing copy number variants...")
        cnv_hits = check_cnv_in_genes(args.cnv, target_genes, gene_coords)
        print(f"  {len(cnv_hits)} significant CNVs in target genes")

    print("\nGenerating summary report...")
    create_summary(args.output, pathogenic_vars, sv_hits, cnv_hits)
    print(f"\n✅ Summary saved to: {args.output}")

if __name__ == '__main__':
    main()
