#!/usr/bin/env python3
"""
CNVkit VCF to Excel Converter with Conditional Formatting

Highlights:
- Homozygous deletions (CN=0): Red background
- Large deletions (>1Mb): Orange background
- Large duplications (>1Mb): Light blue background
- High confidence CNVs (PROBES>=50): Bold text

Usage:
  python cnvkit_vcf_to_excel.py input.vcf output.xlsx
  python cnvkit_vcf_to_excel.py input.vcf  # output will be input.xlsx
"""

import sys
import re
import argparse
from pathlib import Path

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side, NamedStyle
    from openpyxl.utils import get_column_letter
    from openpyxl.formatting.rule import FormulaRule, CellIsRule
except ImportError:
    print("Error: openpyxl not installed. Run: pip install openpyxl")
    sys.exit(1)

# Color definitions
FILL_HOMO_DEL = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")    # Light Red (Homozygous DEL)
FILL_LARGE_DEL = PatternFill(start_color="FFE6CC", end_color="FFE6CC", fill_type="solid")   # Light Orange (Large DEL)
FILL_LARGE_DUP = PatternFill(start_color="CCE5FF", end_color="CCE5FF", fill_type="solid")   # Light Blue (Large DUP)
FILL_HIGH_AMP = PatternFill(start_color="E6CCFF", end_color="E6CCFF", fill_type="solid")    # Light Purple (High Amplification)
FILL_HEADER = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")      # Blue header
FONT_HEADER = Font(color="FFFFFF", bold=True)
FONT_HIGH_CONF = Font(bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'),
    right=Side(style='thin'),
    top=Side(style='thin'),
    bottom=Side(style='thin')
)

# Gene annotation file (optional - from UCSC refGene)
GENE_BED_FILE = "/home/user/NGS/work/reference/refGene_hg38.bed"


def load_gene_annotations(bed_file):
    """Load gene annotations from BED file for CNV gene lookup"""
    genes = {}
    if not Path(bed_file).exists():
        return genes

    try:
        with open(bed_file, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    chrom = parts[0]
                    start = int(parts[1])
                    end = int(parts[2])
                    gene = parts[3]

                    if chrom not in genes:
                        genes[chrom] = []
                    genes[chrom].append((start, end, gene))
    except Exception as e:
        print(f"Warning: Could not load gene annotations: {e}")

    return genes


def get_overlapping_genes(chrom, start, end, gene_data, max_genes=10):
    """Find genes overlapping with the CNV region"""
    if chrom not in gene_data:
        return ""

    overlapping = []
    for gene_start, gene_end, gene_name in gene_data[chrom]:
        # Check for overlap
        if start <= gene_end and end >= gene_start:
            if gene_name not in overlapping:
                overlapping.append(gene_name)

    if len(overlapping) > max_genes:
        return f"{','.join(overlapping[:max_genes])}... (+{len(overlapping)-max_genes} more)"
    return ','.join(overlapping)


def parse_info(info_str):
    """Parse INFO field into dictionary"""
    info_dict = {}
    for item in info_str.split(';'):
        if '=' in item:
            key, value = item.split('=', 1)
            info_dict[key] = value
        else:
            info_dict[item] = True
    return info_dict


def parse_format(format_str, sample_str):
    """Parse FORMAT and sample columns"""
    format_fields = format_str.split(':')
    sample_values = sample_str.split(':')

    result = {}
    for i, field in enumerate(format_fields):
        if i < len(sample_values):
            result[field] = sample_values[i]
        else:
            result[field] = '.'
    return result


def format_size(size_bp):
    """Format CNV size in human-readable format"""
    size = abs(size_bp)
    if size >= 1_000_000:
        return f"{size/1_000_000:.2f} Mb"
    elif size >= 1_000:
        return f"{size/1_000:.1f} kb"
    else:
        return f"{size} bp"


def interpret_copy_number(fold_change, svtype, gt):
    """Interpret copy number from fold change and genotype"""
    if gt == '1/1':
        if svtype == 'DEL':
            return 0  # Homozygous deletion
        elif svtype == 'DUP':
            return 4  # Homozygous duplication
    elif gt == '0/1':
        if svtype == 'DEL':
            return 1  # Heterozygous deletion
        elif svtype == 'DUP':
            return 3  # Heterozygous duplication

    # Estimate from fold change
    if fold_change:
        try:
            fc = float(fold_change)
            estimated_cn = round(fc * 2)
            return max(0, estimated_cn)
        except:
            pass

    return 2  # Normal


def get_clinical_significance(svtype, cn, size_bp):
    """Assess clinical significance of CNV"""
    size = abs(size_bp)

    if cn == 0:
        return "Homozygous Loss"
    elif svtype == 'DEL':
        if size >= 1_000_000:
            return "Large Deletion"
        elif size >= 100_000:
            return "Medium Deletion"
        else:
            return "Small Deletion"
    elif svtype == 'DUP':
        if cn >= 5:
            return "High Amplification"
        elif size >= 1_000_000:
            return "Large Duplication"
        elif size >= 100_000:
            return "Medium Duplication"
        else:
            return "Small Duplication"

    return ""


def parse_cnvkit_vcf(vcf_path, gene_data=None):
    """Parse CNVkit VCF file and return list of records"""
    records = []
    sample_name = ""

    with open(vcf_path, 'r') as f:
        for line in f:
            line = line.strip()

            if line.startswith('#CHROM'):
                parts = line.split('\t')
                if len(parts) > 9:
                    sample_name = parts[9]
                continue

            if line.startswith('#'):
                continue

            fields = line.split('\t')
            if len(fields) < 8:
                continue

            chrom, pos, vid, ref, alt, qual, filt, info = fields[:8]

            # Parse INFO
            info_dict = parse_info(info)

            # Parse FORMAT/Sample
            format_data = {}
            if len(fields) > 9:
                format_data = parse_format(fields[8], fields[9])

            # Extract key values
            svtype = info_dict.get('SVTYPE', '')
            end = int(info_dict.get('END', pos))
            svlen = int(info_dict.get('SVLEN', 0))
            fold_change = info_dict.get('FOLD_CHANGE', '')
            fold_change_log = info_dict.get('FOLD_CHANGE_LOG', '')
            probes = int(info_dict.get('PROBES', 0))

            # Get genotype info
            gt = format_data.get('GT', './.')
            gq = format_data.get('GQ', '')
            cn = format_data.get('CN', '')
            cnq = format_data.get('CNQ', '')

            # Calculate size
            start = int(pos)
            size_bp = abs(end - start) if end > start else abs(svlen)

            # Interpret copy number
            if cn and cn != '.':
                try:
                    estimated_cn = int(cn)
                except:
                    estimated_cn = interpret_copy_number(fold_change, svtype, gt)
            else:
                estimated_cn = interpret_copy_number(fold_change, svtype, gt)

            # Get clinical significance
            significance = get_clinical_significance(svtype, estimated_cn, size_bp)

            # Get overlapping genes
            genes = ""
            if gene_data:
                genes = get_overlapping_genes(chrom, start, end, gene_data)

            # Build record
            record = {
                'CHROM': chrom,
                'START': start,
                'END': end,
                'SIZE': size_bp,
                'SIZE_FORMATTED': format_size(size_bp),
                'TYPE': svtype,
                'GENOTYPE': gt,
                'COPY_NUMBER': estimated_cn,
                'FOLD_CHANGE': fold_change,
                'LOG2_RATIO': fold_change_log,
                'PROBES': probes,
                'GQ': gq,
                'SIGNIFICANCE': significance,
                'GENES': genes,
                'FILTER': filt if filt != '.' else 'PASS',
                # Internal fields for highlighting
                '_is_homo_del': estimated_cn == 0,
                '_is_large_del': svtype == 'DEL' and size_bp >= 1_000_000,
                '_is_large_dup': svtype == 'DUP' and size_bp >= 1_000_000,
                '_is_high_amp': estimated_cn >= 5,
                '_high_confidence': probes >= 50,
            }

            records.append(record)

    return records, sample_name


def write_excel(records, output_path, sample_name):
    """Write CNV records to Excel with conditional formatting"""

    if not records:
        print("Warning: No CNVs to write")
        return

    # Column order
    columns = [
        'CHROM', 'START', 'END', 'SIZE_FORMATTED', 'TYPE', 'GENOTYPE',
        'COPY_NUMBER', 'FOLD_CHANGE', 'LOG2_RATIO', 'PROBES', 'GQ',
        'SIGNIFICANCE', 'GENES', 'FILTER'
    ]

    # Column headers (human-readable)
    headers = {
        'CHROM': 'Chromosome',
        'START': 'Start',
        'END': 'End',
        'SIZE_FORMATTED': 'Size',
        'TYPE': 'Type',
        'GENOTYPE': 'Genotype',
        'COPY_NUMBER': 'Copy Number',
        'FOLD_CHANGE': 'Fold Change',
        'LOG2_RATIO': 'Log2 Ratio',
        'PROBES': 'Probes',
        'GQ': 'Genotype Quality',
        'SIGNIFICANCE': 'Clinical Significance',
        'GENES': 'Overlapping Genes',
        'FILTER': 'Filter'
    }

    # Create workbook
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = 'CNVs'

    # Write header
    for col_idx, col_name in enumerate(columns, 1):
        header_text = headers.get(col_name, col_name)
        cell = ws.cell(row=1, column=col_idx, value=header_text)
        cell.fill = FILL_HEADER
        cell.font = FONT_HEADER
        cell.alignment = Alignment(horizontal='center')
        cell.border = THIN_BORDER

    # Write data with conditional formatting
    for row_idx, record in enumerate(records, 2):
        # Determine row color priority
        row_fill = None
        if record.get('_is_homo_del', False):
            row_fill = FILL_HOMO_DEL
        elif record.get('_is_high_amp', False):
            row_fill = FILL_HIGH_AMP
        elif record.get('_is_large_del', False):
            row_fill = FILL_LARGE_DEL
        elif record.get('_is_large_dup', False):
            row_fill = FILL_LARGE_DUP

        high_conf = record.get('_high_confidence', False)

        for col_idx, col_name in enumerate(columns, 1):
            value = record.get(col_name, '')
            cell = ws.cell(row=row_idx, column=col_idx, value=value)
            cell.border = THIN_BORDER

            if row_fill:
                cell.fill = row_fill

            if high_conf:
                cell.font = FONT_HIGH_CONF

            # Number formatting for specific columns
            if col_name in ['START', 'END', 'PROBES']:
                cell.number_format = '#,##0'
            elif col_name == 'FOLD_CHANGE':
                try:
                    cell.value = float(value) if value else ''
                    cell.number_format = '0.000'
                except:
                    pass
            elif col_name == 'LOG2_RATIO':
                try:
                    cell.value = float(value) if value else ''
                    cell.number_format = '0.000'
                except:
                    pass

    # Adjust column widths
    column_widths = {
        'CHROM': 12,
        'START': 15,
        'END': 15,
        'SIZE_FORMATTED': 12,
        'TYPE': 8,
        'GENOTYPE': 10,
        'COPY_NUMBER': 12,
        'FOLD_CHANGE': 12,
        'LOG2_RATIO': 12,
        'PROBES': 10,
        'GQ': 15,
        'SIGNIFICANCE': 18,
        'GENES': 50,
        'FILTER': 10
    }

    for col_idx, col_name in enumerate(columns, 1):
        width = column_widths.get(col_name, 15)
        ws.column_dimensions[get_column_letter(col_idx)].width = width

    # Freeze header row
    ws.freeze_panes = 'A2'

    # Add auto-filter
    ws.auto_filter.ref = ws.dimensions

    # Create summary sheet
    ws_summary = wb.create_sheet(title='Summary')

    # Calculate statistics
    total_cnvs = len(records)
    del_count = sum(1 for r in records if r['TYPE'] == 'DEL')
    dup_count = sum(1 for r in records if r['TYPE'] == 'DUP')
    homo_del_count = sum(1 for r in records if r.get('_is_homo_del', False))
    large_del_count = sum(1 for r in records if r.get('_is_large_del', False))
    large_dup_count = sum(1 for r in records if r.get('_is_large_dup', False))
    high_conf_count = sum(1 for r in records if r.get('_high_confidence', False))

    summary_data = [
        ['CNVkit Analysis Summary', ''],
        ['Sample', sample_name],
        ['', ''],
        ['Total CNVs', total_cnvs],
        ['Deletions', del_count],
        ['Duplications', dup_count],
        ['', ''],
        ['Homozygous Deletions (CN=0)', homo_del_count],
        ['Large Deletions (>1Mb)', large_del_count],
        ['Large Duplications (>1Mb)', large_dup_count],
        ['High Confidence (>=50 probes)', high_conf_count],
        ['', ''],
        ['Color Legend', ''],
        ['Red', 'Homozygous Deletion (CN=0)'],
        ['Orange', 'Large Deletion (>1Mb)'],
        ['Light Blue', 'Large Duplication (>1Mb)'],
        ['Purple', 'High Amplification (CN>=5)'],
        ['Bold', 'High Confidence (>=50 probes)'],
    ]

    for row_idx, (label, value) in enumerate(summary_data, 1):
        ws_summary.cell(row=row_idx, column=1, value=label)
        ws_summary.cell(row=row_idx, column=2, value=value)

        # Style header
        if row_idx == 1:
            ws_summary.cell(row=row_idx, column=1).font = Font(bold=True, size=14)

        # Style color legend
        if label == 'Red':
            ws_summary.cell(row=row_idx, column=1).fill = FILL_HOMO_DEL
        elif label == 'Orange':
            ws_summary.cell(row=row_idx, column=1).fill = FILL_LARGE_DEL
        elif label == 'Light Blue':
            ws_summary.cell(row=row_idx, column=1).fill = FILL_LARGE_DUP
        elif label == 'Purple':
            ws_summary.cell(row=row_idx, column=1).fill = FILL_HIGH_AMP
        elif label == 'Bold':
            ws_summary.cell(row=row_idx, column=1).font = FONT_HIGH_CONF

    ws_summary.column_dimensions['A'].width = 35
    ws_summary.column_dimensions['B'].width = 30

    # Save
    wb.save(output_path)

    print(f"Saved: {output_path}")
    print(f"  Total CNVs: {total_cnvs}")
    print(f"  Deletions: {del_count}")
    print(f"  Duplications: {dup_count}")
    print(f"  Homozygous Deletions (red): {homo_del_count}")
    print(f"  Large Deletions >1Mb (orange): {large_del_count}")
    print(f"  Large Duplications >1Mb (blue): {large_dup_count}")
    print(f"  High Confidence >=50 probes (bold): {high_conf_count}")


def main():
    parser = argparse.ArgumentParser(
        description='Convert CNVkit VCF to Excel with conditional formatting'
    )
    parser.add_argument('input_vcf', help='Input CNVkit VCF file')
    parser.add_argument('output_xlsx', nargs='?', help='Output Excel file (optional)')
    parser.add_argument('--no-genes', action='store_true',
                        help='Skip gene annotation lookup')

    args = parser.parse_args()

    vcf_path = Path(args.input_vcf)
    if not vcf_path.exists():
        print(f"Error: VCF file not found: {vcf_path}")
        sys.exit(1)

    if args.output_xlsx:
        output_path = args.output_xlsx
    else:
        output_path = str(vcf_path).replace('.vcf.gz', '.xlsx').replace('.vcf', '.xlsx')

    # Load gene annotations
    gene_data = None
    if not args.no_genes:
        gene_data = load_gene_annotations(GENE_BED_FILE)
        if gene_data:
            total_genes = sum(len(v) for v in gene_data.values())
            print(f"Loaded {total_genes} gene annotations")

    print(f"Parsing: {vcf_path}")
    records, sample_name = parse_cnvkit_vcf(vcf_path, gene_data)

    if not records:
        print("Warning: No CNVs found in VCF")
        return

    write_excel(records, output_path, sample_name)


if __name__ == '__main__':
    main()
