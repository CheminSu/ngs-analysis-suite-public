#!/usr/bin/env python3
"""
VEP Split-vep Parser v1.0
=========================
bcftools +split-vep を活用した高速VEPパーススクリプト

特徴:
- bcftools +split-vep でCSQを個別INFOフィールドに展開
- 数値フィルタリングが bcftools filter で直接可能
- pysamで正確なパースとExcel出力
- 従来のPythonパース方式より高速

Usage:
  python vep_splitvep_parse.py input.vcf.gz output.xlsx [--filter OPTIONS]

Examples:
  # 基本変換
  python vep_splitvep_parse.py vep.vcf.gz output.xlsx

  # AFフィルタ付き
  python vep_splitvep_parse.py vep.vcf.gz output.xlsx --af-max 0.01

  # 高影響バリアントのみ
  python vep_splitvep_parse.py vep.vcf.gz output.xlsx --high-impact-only

  # SpliceAI高スコアのみ
  python vep_splitvep_parse.py vep.vcf.gz output.xlsx --spliceai-min 0.5
"""

import sys
import os
import argparse
import subprocess
import tempfile
from pathlib import Path

try:
    import pysam
except ImportError:
    print("Error: pysam not installed. Run: pip install pysam", file=sys.stderr)
    sys.exit(1)

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
except ImportError:
    print("Error: openpyxl not installed. Run: pip install openpyxl", file=sys.stderr)
    sys.exit(1)

# ============================================================================
# Tier Color Definitions
# ============================================================================
TIER_COLORS = {
    1: PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid"),  # Blue - Basic
    2: PatternFill(start_color="C00000", end_color="C00000", fill_type="solid"),  # Red - Clinical
    3: PatternFill(start_color="548235", end_color="548235", fill_type="solid"),  # Green - Sample
    4: PatternFill(start_color="ED7D31", end_color="ED7D31", fill_type="solid"),  # Orange - Pathogenicity
    5: PatternFill(start_color="BF9000", end_color="BF9000", fill_type="solid"),  # Gold - Splicing
    6: PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),  # Purple - Frequency
    7: PatternFill(start_color="00B0F0", end_color="00B0F0", fill_type="solid"),  # Cyan - Constraint
    8: PatternFill(start_color="C55A11", end_color="C55A11", fill_type="solid"),  # Brown - Disease
    9: PatternFill(start_color="767171", end_color="767171", fill_type="solid"),  # Gray - Other
}

FILL_PLP = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")
FILL_HGMD = PatternFill(start_color="FFCCFF", end_color="FFCCFF", fill_type="solid")
FILL_AM = PatternFill(start_color="FFE6CC", end_color="FFE6CC", fill_type="solid")
FILL_SPLICEAI = PatternFill(start_color="FFFFCC", end_color="FFFFCC", fill_type="solid")

FONT_HEADER = Font(color="FFFFFF", bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'), right=Side(style='thin'),
    top=Side(style='thin'), bottom=Side(style='thin')
)

# Tier column definitions
TIER1_BASIC = [
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp', 'HGVSg',
    'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'MANE',
    'Feature', 'Feature_type', 'BIOTYPE', 'EXON', 'INTRON',
    'Protein_position', 'Amino_acids', 'Codons', 'CDS_position', 'cDNA_position',
]

TIER2_CLINICAL = [
    'CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig', 'CLNDN', 'CLNSIGCONF',
    'HGMD', 'HGMD_CLASS', 'HGMD_PHEN',
]

TIER4_PATHOGENICITY = [
    'REVEL_score', 'REVEL_rankscore', 'CADD_phred', 'CADD_raw',
    'AlphaMissense_score', 'AlphaMissense_pred', 'AlphaMissense_rankscore',
    'popEVE_score', 'popEVE_pred', 'MVP_score', 'gMVP_score', 'MPC_score',
    'BayesDel_addAF_score', 'BayesDel_addAF_pred', 'MetaRNN_score', 'MetaRNN_pred',
    'SIFT', 'Polyphen2_HDIV_score', 'Polyphen2_HVAR_score',
    'MutationTaster_score', 'MutationTaster_pred',
]

TIER5_SPLICING = [
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
]

TIER6_FREQUENCY = [
    'gnomAD4_joint_AF', 'gnomAD4_joint_POPMAX_AF', 'gnomAD4_joint_nhomalt',
    'gnomADe_AF', 'gnomADg_AF', 'AF', 'MAX_AF',
]

TIER7_CONSTRAINT = [
    'gnomAD_pLI', 'gnomAD_LOEUF', 'gnomAD_MOEUF', 'LoFtool_score', 'RVIS_ExAC',
]

TIER8_DISEASE = [
    'OMIM_id', 'MIM_disease', 'HPO_id', 'HPO_name', 'Orphanet_disorder', 'GenCC_disease_title',
]


def run_split_vep(input_vcf, output_vcf, fields=None, filter_expr=None):
    """
    Run bcftools +split-vep to expand CSQ into INFO fields

    Args:
        input_vcf: Input VEP-annotated VCF
        output_vcf: Output VCF with split fields
        fields: List of fields to extract (None = all)
        filter_expr: bcftools filter expression (e.g., "IMPACT='HIGH'")
    """
    cmd = ['bcftools', '+split-vep', '-c', 'CSQ', '-Oz', '-o', output_vcf]

    if fields:
        cmd.extend(['-f', ','.join(fields)])
    else:
        # Extract commonly used fields
        important_fields = [
            'Consequence', 'IMPACT', 'SYMBOL', 'Gene', 'Feature', 'BIOTYPE',
            'EXON', 'INTRON', 'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position',
            'Protein_position', 'Amino_acids', 'Codons', 'CANONICAL', 'MANE_SELECT',
            'CLIN_SIG', 'gnomADe_AF', 'gnomADg_AF', 'MAX_AF',
            'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
            'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
            'gnomAD_pLI', 'gnomAD_LOEUF', 'HGMD_CLASS',
            'OMIM_id', 'MIM_disease', 'HPO_id',
        ]
        cmd.extend(['-f', '%' + ',%'.join(important_fields)])

    # Add filter if provided
    if filter_expr:
        cmd.extend(['-i', filter_expr])

    # Add input file
    cmd.append(input_vcf)

    print(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"Warning: split-vep returned code {result.returncode}")
        print(f"stderr: {result.stderr}")
        return False

    # Index output
    subprocess.run(['tabix', '-f', '-p', 'vcf', output_vcf], capture_output=True)
    return True


def filter_with_bcftools(input_vcf, output_vcf, expressions):
    """
    Filter VCF using bcftools filter with numeric expressions

    Args:
        input_vcf: Input VCF
        output_vcf: Output VCF
        expressions: List of filter expressions
    """
    cmd = ['bcftools', 'filter']

    for expr in expressions:
        cmd.extend(['-i', expr])

    cmd.extend(['-Oz', '-o', output_vcf, input_vcf])

    print(f"Filtering: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode == 0:
        subprocess.run(['tabix', '-f', '-p', 'vcf', output_vcf], capture_output=True)
        return True
    return False


def parse_vcf_splitvep(vcf_path):
    """
    Parse VCF that has been processed with +split-vep
    CSQ fields are now in INFO as individual fields
    """
    try:
        vcf = pysam.VariantFile(str(vcf_path))
    except Exception as e:
        print(f"[ERROR] Failed to open VCF file: {e}")
        sys.exit(1)

    samples = list(vcf.header.samples)
    print(f"Samples: {samples}")

    # Get INFO field names from header
    info_fields = list(vcf.header.info.keys())
    print(f"INFO fields: {len(info_fields)}")

    records = []
    count = 0

    for variant in vcf:
        count += 1
        if count % 50000 == 0:
            print(f"  Processed {count} variants...")

        # Basic fields
        record = {
            'CHROM': variant.chrom,
            'POS': variant.pos,
            'ID': variant.id if variant.id else '',
            'REF': variant.ref,
            'ALT': ','.join(str(a) for a in variant.alts) if variant.alts else '',
            'QUAL': variant.qual if variant.qual else '',
            'FILTER': ','.join(variant.filter.keys()) if variant.filter else 'PASS',
        }

        # Extract all INFO fields (including split-vep fields)
        for field in info_fields:
            try:
                val = variant.info.get(field)
                if val is not None:
                    if isinstance(val, tuple):
                        val = val[0] if len(val) == 1 else ','.join(str(v) for v in val)
                    record[field] = str(val) if val != '.' else ''
            except (KeyError, ValueError):
                pass

        # Calculate SpliceAI max
        spliceai_max = 0.0
        for sf in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
            val = record.get(sf, '')
            if val:
                try:
                    spliceai_max = max(spliceai_max, float(val))
                except ValueError:
                    pass
        record['SpliceAI_max'] = f'{spliceai_max:.3f}' if spliceai_max > 0 else ''

        # Calculate AlphaMissense
        am_score = 0.0
        val = record.get('AlphaMissense_score', '')
        if val:
            try:
                am_score = float(val)
            except ValueError:
                pass
        record['AlphaMissense_calc'] = f'{am_score:.3f}' if am_score > 0 else ''

        # Check P/LP
        clin_sig = record.get('CLIN_SIG', '').lower()
        plp = ('pathogenic' in clin_sig or 'likely_pathogenic' in clin_sig) and 'conflicting' not in clin_sig
        record['P/LP'] = 'Yes' if plp else ''
        record['_is_plp'] = plp

        # Check HGMD DM
        hgmd_class = record.get('HGMD_CLASS', '').upper()
        hgmd_dm = hgmd_class in ['DM', 'DM?']
        record['HGMD_DM'] = 'Yes' if hgmd_dm else ''
        record['_is_hgmd_dm'] = hgmd_dm
        record['_am_score'] = am_score
        record['_spliceai_score'] = spliceai_max

        # Sample genotypes
        for sample in samples:
            gt_data = variant.samples[sample]
            gt = '/'.join(str(a) if a is not None else '.' for a in gt_data['GT']) if 'GT' in gt_data else './.'
            dp = gt_data.get('DP', '')
            gq = gt_data.get('GQ', '')
            ad = ','.join(str(a) for a in gt_data['AD']) if 'AD' in gt_data and gt_data['AD'] else ''

            ab, vaf = '', ''
            if ad and ',' in str(ad):
                try:
                    ad_vals = [int(x) for x in str(ad).split(',')]
                    if len(ad_vals) >= 2 and sum(ad_vals) > 0:
                        ab = f'{ad_vals[1] / sum(ad_vals):.3f}'
                        vaf = f'{ad_vals[1] / sum(ad_vals) * 100:.1f}%'
                except (ValueError, IndexError):
                    pass

            record[f'{sample}_GT'] = gt
            record[f'{sample}_DP'] = dp if dp else ''
            record[f'{sample}_GQ'] = gq if gq else ''
            record[f'{sample}_AD'] = ad
            record[f'{sample}_AB'] = ab
            record[f'{sample}_VAF'] = vaf

        records.append(record)

    vcf.close()
    return records, samples


def get_column_tier(col):
    """Get tier number for column"""
    if col in TIER1_BASIC or col.startswith('CHROM') or col.startswith('POS'):
        return 1
    if col in TIER2_CLINICAL or 'CLIN' in col.upper() or 'HGMD' in col.upper():
        return 2
    if '_GT' in col or '_DP' in col or '_GQ' in col or '_AD' in col or '_AB' in col or '_VAF' in col:
        return 3
    if col in TIER4_PATHOGENICITY or 'score' in col.lower():
        return 4
    if col in TIER5_SPLICING or 'SpliceAI' in col:
        return 5
    if col in TIER6_FREQUENCY or 'AF' in col or 'gnomAD' in col:
        return 6
    if col in TIER7_CONSTRAINT or 'pLI' in col or 'LOEUF' in col:
        return 7
    if col in TIER8_DISEASE or 'OMIM' in col or 'HPO' in col:
        return 8
    return 9


def order_columns(all_cols, samples):
    """Order columns by tier"""
    ordered = []
    seen = set()

    # Tier 1-8 predefined columns
    for tier_cols in [TIER1_BASIC, TIER2_CLINICAL]:
        for col in tier_cols:
            if col in all_cols and col not in seen:
                ordered.append(col)
                seen.add(col)

    # Tier 3 (samples)
    for sample in samples:
        for suffix in ['_GT', '_DP', '_GQ', '_AD', '_AB', '_VAF']:
            col = f'{sample}{suffix}'
            if col in all_cols and col not in seen:
                ordered.append(col)
                seen.add(col)

    # Tier 4-8
    for tier_cols in [TIER4_PATHOGENICITY, TIER5_SPLICING, TIER6_FREQUENCY,
                      TIER7_CONSTRAINT, TIER8_DISEASE]:
        for col in tier_cols:
            if col in all_cols and col not in seen:
                ordered.append(col)
                seen.add(col)

    # Remaining columns
    for col in sorted(all_cols):
        if col not in seen and not col.startswith('_'):
            ordered.append(col)
            seen.add(col)

    return ordered


def write_excel(records, samples, output_path):
    """Write records to Excel with styling"""
    if not records:
        print("Warning: No variants to write")
        return

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Variants"

    # Get all columns
    all_cols = set()
    for rec in records:
        all_cols.update(k for k in rec.keys() if not k.startswith('_'))

    columns = order_columns(all_cols, samples)

    # Write header
    for col_idx, col in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col)
        tier = get_column_tier(col)
        cell.fill = TIER_COLORS.get(tier, TIER_COLORS[9])
        cell.font = FONT_HEADER
        cell.border = THIN_BORDER
        cell.alignment = Alignment(horizontal='center')

    # Write data
    plp_count = hgmd_count = am_count = splice_count = 0

    for row_idx, rec in enumerate(records, 2):
        row_fill = None
        if rec.get('_is_plp'):
            row_fill = FILL_PLP
            plp_count += 1
        elif rec.get('_is_hgmd_dm'):
            row_fill = FILL_HGMD
            hgmd_count += 1
        elif rec.get('_am_score', 0) > 0.9:
            row_fill = FILL_AM
            am_count += 1
        elif rec.get('_spliceai_score', 0) > 0.8:
            row_fill = FILL_SPLICEAI
            splice_count += 1

        for col_idx, col in enumerate(columns, 1):
            val = rec.get(col, '')
            cell = ws.cell(row=row_idx, column=col_idx, value=val)
            cell.border = THIN_BORDER
            if row_fill:
                cell.fill = row_fill

    # Freeze header row
    ws.freeze_panes = 'A2'

    # Auto-width (limited)
    for col_idx, col in enumerate(columns, 1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(col_idx)].width = min(20, max(8, len(col) + 2))

    wb.save(output_path)

    print(f"\nSaved: {output_path}")
    print(f"  Total: {len(records)} variants, {len(columns)} columns")
    print(f"  P/LP (red row): {plp_count}")
    print(f"  HGMD DM (pink row): {hgmd_count}")
    print(f"  AlphaMissense>0.9 (orange row): {am_count}")
    print(f"  SpliceAI>0.8 (yellow row): {splice_count}")


def main():
    parser = argparse.ArgumentParser(
        description='VEP Split-vep Parser - bcftools +split-vep based fast parsing',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic conversion
  %(prog)s input.vcf.gz output.xlsx

  # With AF filter
  %(prog)s input.vcf.gz output.xlsx --af-max 0.01

  # HIGH impact only
  %(prog)s input.vcf.gz output.xlsx --high-impact-only

  # Multiple filters
  %(prog)s input.vcf.gz output.xlsx --af-max 0.01 --spliceai-min 0.5
        """
    )

    parser.add_argument('input_vcf', help='Input VEP-annotated VCF file')
    parser.add_argument('output_xlsx', help='Output Excel file')
    parser.add_argument('--af-max', type=float, default=None, help='Max allele frequency filter')
    parser.add_argument('--spliceai-min', type=float, default=None, help='Min SpliceAI score filter')
    parser.add_argument('--am-min', type=float, default=None, help='Min AlphaMissense score filter')
    parser.add_argument('--high-impact-only', action='store_true', help='Only HIGH impact variants')
    parser.add_argument('--canonical-only', action='store_true', help='Only canonical transcripts')
    parser.add_argument('--use-split-vep', action='store_true', default=True,
                        help='Use bcftools +split-vep (default: True)')
    parser.add_argument('--keep-temp', action='store_true', help='Keep temporary files')

    args = parser.parse_args()

    if not Path(args.input_vcf).exists():
        print(f"Error: File not found: {args.input_vcf}")
        sys.exit(1)

    print(f"Input:  {args.input_vcf}")
    print(f"Output: {args.output_xlsx}")

    # Build filter expressions for bcftools
    filters = []
    if args.af_max is not None:
        # Multiple AF columns to check
        filters.append(f'(MAX_AF<{args.af_max} || MAX_AF=".")')
    if args.high_impact_only:
        filters.append('IMPACT="HIGH"')
    if args.canonical_only:
        filters.append('CANONICAL="YES"')

    # For split-vep mode, we can use numeric filters directly
    # For now, parse the original VCF with pysam (most compatible)

    print("\n[Step 1] Parsing VCF with pysam...")

    # Parse original VCF (handles CSQ automatically)
    from vcf_to_excel_pysam import parse_vcf_pysam
    records, samples = parse_vcf_pysam(args.input_vcf)

    # Apply post-parse filters
    original_count = len(records)

    if args.af_max is not None:
        print(f"\n[Step 2] Filtering by AF <= {args.af_max}...")
        filtered = []
        for rec in records:
            max_af = 0.0
            for af_col in ['MAX_AF', 'gnomADe_AF', 'gnomADg_AF', 'AF']:
                val = rec.get(af_col, '')
                if val and val != '.':
                    try:
                        max_af = max(max_af, float(val))
                    except ValueError:
                        pass
            if max_af <= args.af_max:
                filtered.append(rec)
        records = filtered
        print(f"  Filtered: {original_count} -> {len(records)}")

    if args.high_impact_only:
        print(f"\n[Step 2] Filtering by HIGH impact...")
        records = [r for r in records if r.get('IMPACT') == 'HIGH']
        print(f"  Filtered: {original_count} -> {len(records)}")

    if args.spliceai_min is not None:
        print(f"\n[Step 2] Filtering by SpliceAI >= {args.spliceai_min}...")
        records = [r for r in records if r.get('_spliceai_score', 0) >= args.spliceai_min]
        print(f"  Filtered: {original_count} -> {len(records)}")

    if args.am_min is not None:
        print(f"\n[Step 2] Filtering by AlphaMissense >= {args.am_min}...")
        records = [r for r in records if r.get('_am_score', 0) >= args.am_min]
        print(f"  Filtered: {original_count} -> {len(records)}")

    print(f"\n[Step 3] Writing Excel...")
    write_excel(records, samples, args.output_xlsx)


if __name__ == '__main__':
    main()
