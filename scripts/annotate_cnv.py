#!/usr/bin/env python3
"""
CNV Annotation Script
Annotates CNVkit/Manta VCF with gene information, OMIM, and constraint scores.
"""

import sys
import gzip
import re
from pathlib import Path
from collections import defaultdict

try:
    import pysam
except ImportError:
    print("Error: pysam not installed", file=sys.stderr)
    sys.exit(1)

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
except ImportError:
    print("Error: openpyxl not installed", file=sys.stderr)
    sys.exit(1)


# Color definitions
FILL_DEL = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")
FILL_DUP = PatternFill(start_color="CCFFCC", end_color="CCFFCC", fill_type="solid")
FILL_HEADER = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
FONT_HEADER = Font(color="FFFFFF", bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'), right=Side(style='thin'),
    top=Side(style='thin'), bottom=Side(style='thin')
)


def load_gene_bed(bed_path):
    """Load gene BED file (chrom, start, end, gene_symbol, strand)"""
    genes = defaultdict(list)

    if not Path(bed_path).exists():
        return genes

    opener = gzip.open if str(bed_path).endswith('.gz') else open
    with opener(bed_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                chrom = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                gene = parts[3]
                strand = parts[4] if len(parts) > 4 else '.'
                genes[chrom].append({
                    'start': start,
                    'end': end,
                    'gene': gene,
                    'strand': strand
                })

    # Sort by start position
    for chrom in genes:
        genes[chrom].sort(key=lambda x: x['start'])

    return genes


def load_omim(omim_path):
    """Load OMIM/HPO gene-disease mapping (genes_to_phenotype.txt format)"""
    omim = {}

    if not Path(omim_path).exists():
        return omim

    opener = gzip.open if str(omim_path).endswith('.gz') else open
    with opener(omim_path, 'rt') as f:
        for line in f:
            if line.startswith('#') or line.startswith('ncbi_gene_id'):
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                gene = parts[1]  # gene_symbol
                hpo_name = parts[3] if len(parts) > 3 else ''
                disease_id = parts[5] if len(parts) > 5 else ''

                if gene not in omim:
                    omim[gene] = {'diseases': [], 'hpo': []}

                if disease_id and disease_id not in omim[gene]['diseases']:
                    omim[gene]['diseases'].append(disease_id)
                if hpo_name and hpo_name not in omim[gene]['hpo']:
                    omim[gene]['hpo'].append(hpo_name)

    # Simplify to string format
    result = {}
    for gene, data in omim.items():
        diseases = '; '.join(data['diseases'][:3])  # Limit to 3 diseases
        result[gene] = {'disease': diseases, 'mim_id': ''}

    return result


def load_constraint(constraint_path):
    """Load gene constraint scores (pLI, LOEUF)"""
    constraint = {}

    if not Path(constraint_path).exists():
        return constraint

    opener = gzip.open if str(constraint_path).endswith('.gz') else open
    with opener(constraint_path, 'rt') as f:
        header = None
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if header is None:
                header = parts
                continue
            if len(parts) >= 2:
                gene = parts[0]
                pli = parts[1] if len(parts) > 1 else ''
                loeuf = parts[2] if len(parts) > 2 else ''
                constraint[gene] = {'pLI': pli, 'LOEUF': loeuf}

    return constraint


def find_overlapping_genes(chrom, start, end, genes_db):
    """Find all genes overlapping a CNV region"""
    overlapping = []

    if chrom not in genes_db:
        # Try with/without chr prefix
        alt_chrom = chrom.replace('chr', '') if chrom.startswith('chr') else f'chr{chrom}'
        if alt_chrom in genes_db:
            chrom = alt_chrom
        else:
            return overlapping

    for gene_info in genes_db[chrom]:
        gene_start = gene_info['start']
        gene_end = gene_info['end']

        # Check overlap
        if gene_start < end and gene_end > start:
            overlap_start = max(start, gene_start)
            overlap_end = min(end, gene_end)
            overlap_pct = (overlap_end - overlap_start) / (gene_end - gene_start) * 100

            overlapping.append({
                'gene': gene_info['gene'],
                'strand': gene_info['strand'],
                'gene_start': gene_start,
                'gene_end': gene_end,
                'overlap_pct': overlap_pct
            })

    return overlapping


def parse_cnv_vcf(vcf_path, genes_db, omim_db, constraint_db):
    """Parse CNV VCF and annotate with genes"""
    records = []

    vcf = pysam.VariantFile(str(vcf_path))
    samples = list(vcf.header.samples)

    for variant in vcf:
        chrom = variant.chrom
        pos = variant.pos

        # Get END position (use variant.stop which correctly parses END from INFO)
        end = variant.stop if variant.stop else pos

        # Get SV type
        svtype = variant.info.get('SVTYPE', 'CNV')
        if isinstance(svtype, tuple):
            svtype = svtype[0]

        # Get SV length
        svlen = variant.info.get('SVLEN', end - pos)
        if isinstance(svlen, tuple):
            svlen = svlen[0]
        svlen = abs(svlen) if svlen else end - pos

        # Get fold change
        fold_change = variant.info.get('FOLD_CHANGE', '')
        if isinstance(fold_change, tuple):
            fold_change = fold_change[0]

        fold_change_log = variant.info.get('FOLD_CHANGE_LOG', '')
        if isinstance(fold_change_log, tuple):
            fold_change_log = fold_change_log[0]

        # Get probes
        probes = variant.info.get('PROBES', '')
        if isinstance(probes, tuple):
            probes = probes[0]

        # Get copy number from sample
        cn = ''
        gt = ''
        for sample in samples:
            sample_data = variant.samples[sample]
            if 'CN' in sample_data:
                cn = sample_data['CN']
            if 'GT' in sample_data:
                gt = '/'.join(str(a) if a is not None else '.' for a in sample_data['GT'])

        # Find overlapping genes
        overlapping_genes = find_overlapping_genes(chrom, pos, end, genes_db)

        # Build gene list with annotations
        gene_list = []
        omim_list = []
        pli_list = []
        loeuf_list = []
        high_pli_genes = []

        for gene_info in overlapping_genes:
            gene = gene_info['gene']
            gene_list.append(f"{gene}({gene_info['overlap_pct']:.0f}%)")

            # OMIM
            if gene in omim_db:
                omim_list.append(f"{gene}:{omim_db[gene]['disease']}")

            # Constraint
            if gene in constraint_db:
                pli = constraint_db[gene].get('pLI', '')
                loeuf = constraint_db[gene].get('LOEUF', '')
                if pli:
                    pli_list.append(f"{gene}:{pli}")
                    try:
                        if float(pli) > 0.9:
                            high_pli_genes.append(gene)
                    except:
                        pass
                if loeuf:
                    loeuf_list.append(f"{gene}:{loeuf}")

        record = {
            'CHROM': chrom,
            'START': pos,
            'END': end,
            'SV_TYPE': svtype,
            'SV_LENGTH': svlen,
            'SV_LENGTH_KB': f"{svlen/1000:.1f}",
            'FOLD_CHANGE': f"{fold_change:.3f}" if fold_change else '',
            'LOG2_RATIO': f"{fold_change_log:.3f}" if fold_change_log else '',
            'COPY_NUMBER': cn,
            'PROBES': probes,
            'GENOTYPE': gt,
            'GENE_COUNT': len(overlapping_genes),
            'GENES': ', '.join(g['gene'] for g in overlapping_genes),
            'GENES_OVERLAP': '; '.join(gene_list),
            'OMIM_GENES': '; '.join(omim_list) if omim_list else '',
            'HIGH_PLI_GENES': ', '.join(high_pli_genes) if high_pli_genes else '',
            'PLI_SCORES': '; '.join(pli_list) if pli_list else '',
            'LOEUF_SCORES': '; '.join(loeuf_list) if loeuf_list else '',
            '_svtype': svtype,
        }

        records.append(record)

    vcf.close()
    return records, samples


def write_excel(records, output_path):
    """Write CNV records to Excel with formatting"""
    if not records:
        print("No CNVs to write")
        return

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "CNV_Annotated"

    # Column order
    columns = [
        'CHROM', 'START', 'END', 'SV_TYPE', 'SV_LENGTH_KB', 'COPY_NUMBER',
        'FOLD_CHANGE', 'LOG2_RATIO', 'PROBES', 'GENOTYPE',
        'GENE_COUNT', 'GENES', 'HIGH_PLI_GENES', 'OMIM_GENES',
        'PLI_SCORES', 'LOEUF_SCORES', 'GENES_OVERLAP'
    ]

    # Write header
    for col_idx, col in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col)
        cell.fill = FILL_HEADER
        cell.font = FONT_HEADER
        cell.border = THIN_BORDER
        cell.alignment = Alignment(horizontal='center')

    # Write data
    del_count = dup_count = 0

    for row_idx, rec in enumerate(records, 2):
        svtype = rec.get('_svtype', '')
        row_fill = FILL_DEL if svtype == 'DEL' else FILL_DUP if svtype == 'DUP' else None

        if svtype == 'DEL':
            del_count += 1
        elif svtype == 'DUP':
            dup_count += 1

        for col_idx, col in enumerate(columns, 1):
            val = rec.get(col, '')
            cell = ws.cell(row=row_idx, column=col_idx, value=val)
            cell.border = THIN_BORDER
            if row_fill:
                cell.fill = row_fill

    # Freeze header
    ws.freeze_panes = 'A2'

    # Set column widths
    widths = {
        'CHROM': 8, 'START': 12, 'END': 12, 'SV_TYPE': 8, 'SV_LENGTH_KB': 12,
        'COPY_NUMBER': 12, 'FOLD_CHANGE': 12, 'LOG2_RATIO': 12, 'PROBES': 8,
        'GENOTYPE': 10, 'GENE_COUNT': 12, 'GENES': 50, 'HIGH_PLI_GENES': 25,
        'OMIM_GENES': 40, 'PLI_SCORES': 30, 'LOEUF_SCORES': 30, 'GENES_OVERLAP': 60
    }

    for col_idx, col in enumerate(columns, 1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(col_idx)].width = widths.get(col, 15)

    wb.save(output_path)

    print(f"Saved: {output_path}")
    print(f"  Total CNVs: {len(records)}")
    print(f"  Deletions (red): {del_count}")
    print(f"  Duplications (green): {dup_count}")


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} input.vcf [output.xlsx]")
        print("\nAnnotates CNV VCF with gene information")
        sys.exit(1)

    input_vcf = sys.argv[1]
    output_xlsx = sys.argv[2] if len(sys.argv) > 2 else str(Path(input_vcf).stem) + '_annotated.xlsx'

    if not Path(input_vcf).exists():
        print(f"Error: File not found: {input_vcf}")
        sys.exit(1)

    # Reference data paths
    gene_bed = Path.home() / ".vep" / "genes_GRCh38.bed.gz"
    omim_file = Path.home() / ".vep" / "OMIM" / "genes_to_phenotype.txt"
    constraint_file = Path.home() / ".vep" / "gnomAD" / "constraint_scores.txt"

    print(f"Input: {input_vcf}")
    print(f"Output: {output_xlsx}")

    # Load reference data
    print("Loading gene database...")
    genes_db = load_gene_bed(gene_bed) if gene_bed.exists() else {}
    print(f"  Loaded {sum(len(v) for v in genes_db.values())} genes") if genes_db else print("  Gene BED not found, skipping gene annotation")

    print("Loading OMIM...")
    omim_db = load_omim(omim_file) if omim_file.exists() else {}
    print(f"  Loaded {len(omim_db)} OMIM entries") if omim_db else print("  OMIM file not found")

    print("Loading constraint scores...")
    constraint_db = load_constraint(constraint_file) if constraint_file.exists() else {}
    print(f"  Loaded {len(constraint_db)} constraint scores") if constraint_db else print("  Constraint file not found")

    # Parse and annotate CNVs
    print("Annotating CNVs...")
    records, samples = parse_cnv_vcf(input_vcf, genes_db, omim_db, constraint_db)

    # Write Excel
    write_excel(records, output_xlsx)


if __name__ == '__main__':
    main()
