#!/usr/bin/env python3
"""
Excel Column Re-generation Tool

Regenerates Excel from VEP-annotated VCF with user-selected columns.
Works in 3 modes:
  1. Interactive: Lists columns, lets user select interactively
  2. File-based: Reads column list from a file (--columns-file)
  3. Preset: Uses predefined column sets (--preset)

Usage:
  # Interactive mode: list columns, generate template, then regenerate
  python regenerate_excel.py input_vep.vcf.gz --list
  python regenerate_excel.py input_vep.vcf.gz --columns-file my_columns.txt -o output.xlsx

  # Quick preset modes
  python regenerate_excel.py input_vep.vcf.gz --preset minimal -o output.xlsx
  python regenerate_excel.py input_vep.vcf.gz --preset standard -o output.xlsx
  python regenerate_excel.py input_vep.vcf.gz --preset comprehensive -o output.xlsx

  # Inline column selection
  python regenerate_excel.py input_vep.vcf.gz --columns CHROM,POS,SYMBOL,Consequence,REVEL_score -o output.xlsx
"""

import sys
import os
import argparse
from pathlib import Path

# Add parent directory for imports
sys.path.insert(0, str(Path(__file__).resolve().parent))

from vcf_to_excel_pysam import (
    parse_vcf_pysam, write_excel, order_columns, get_column_tier,
    MINIMAL_COLUMNS, STANDARD_COLUMNS, SAMPLE_COLUMNS
)


TIER_NAMES = {
    1: 'Basic',
    2: 'Clinical',
    3: 'Sample',
    4: 'Prediction',
    5: 'Splicing',
    6: 'Frequency',
    7: 'Constraint',
    8: 'Disease',
    9: 'Other',
}


def scan_columns(vcf_path):
    """Scan VCF and return ordered list of available columns + samples."""
    records, samples = parse_vcf_pysam(vcf_path)
    all_cols = set()
    for rec in records:
        all_cols.update(k for k in rec.keys() if not k.startswith('_'))
    ordered = order_columns(all_cols, samples)
    return ordered, samples, records


def list_columns_by_tier(columns):
    """Group and display columns by tier."""
    tiers = {}
    for col in columns:
        tier = get_column_tier(col)
        tiers.setdefault(tier, []).append(col)

    print(f"\nAvailable columns: {len(columns)} total")
    print("=" * 70)
    for tier_num in sorted(tiers.keys()):
        tier_name = TIER_NAMES.get(tier_num, 'Other')
        cols = tiers[tier_num]
        print(f"\n--- Tier {tier_num}: {tier_name} ({len(cols)} columns) ---")
        for i, col in enumerate(cols, 1):
            print(f"  {col}")


def generate_column_template(columns, output_file, vcf_path):
    """Generate a column selection template file."""
    with open(output_file, 'w') as f:
        f.write(f"# Column selection template\n")
        f.write(f"# Source VCF: {vcf_path}\n")
        f.write(f"# Total available: {len(columns)} columns\n")
        f.write(f"#\n")
        f.write(f"# Instructions:\n")
        f.write(f"#   - Uncomment (remove leading #) to include a column\n")
        f.write(f"#   - Sample genotype columns (GT/DP/GQ/AD/AB/VAF) are always included\n")
        f.write(f"#   - Use with: python regenerate_excel.py input.vcf.gz --columns-file {output_file}\n")
        f.write(f"#\n\n")

        # Group by tier
        tiers = {}
        for col in columns:
            tier = get_column_tier(col)
            tiers.setdefault(tier, []).append(col)

        for tier_num in sorted(tiers.keys()):
            tier_name = TIER_NAMES.get(tier_num, 'Other')
            cols = tiers[tier_num]
            f.write(f"# === Tier {tier_num}: {tier_name} ({len(cols)} columns) ===\n")

            # Pre-select essential columns (uncommented)
            essential = {'CHROM', 'POS', 'REF', 'ALT', 'SYMBOL', 'Gene', 'Consequence',
                         'IMPACT', 'HGVSc', 'HGVSp', 'CLIN_SIG', 'clinvar_clnsig',
                         'HGMD_CLASS', 'REVEL_score', 'AlphaMissense_score', 'CADD_phred',
                         'gnomAD4.1_joint_AF', 'gnomAD_pLI', 'OMIM_id', 'MIM_disease'}

            for col in cols:
                # Skip sample columns (always included automatically)
                if any(col.endswith(f'_{suffix}') for suffix in SAMPLE_COLUMNS):
                    continue
                if col in essential:
                    f.write(f"{col}\n")
                else:
                    f.write(f"# {col}\n")
            f.write(f"\n")

    print(f"Column template saved to: {output_file}")
    print(f"  - Essential columns are pre-selected (uncommented)")
    print(f"  - Edit the file, then run:")
    print(f"    python regenerate_excel.py <input.vcf.gz> --columns-file {output_file} -o output.xlsx")


def read_columns_file(filepath):
    """Read column names from a file (one per line, # comments allowed)."""
    columns = []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                col = line.split('#')[0].strip().split()[0]
                if col:
                    columns.append(col)
    return columns


def main():
    parser = argparse.ArgumentParser(
        description='Regenerate Excel from VEP VCF with custom column selection',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Workflow:
  Step 1: List available columns and generate template
    python %(prog)s input_vep.vcf.gz --list

  Step 2: Edit the generated template file (uncomment desired columns)

  Step 3: Regenerate Excel with selected columns
    python %(prog)s input_vep.vcf.gz --columns-file columns_template.txt -o output.xlsx

Quick mode (use presets):
    python %(prog)s input_vep.vcf.gz --preset standard -o output.xlsx
"""
    )
    parser.add_argument('input_vcf', help='Input VEP-annotated VCF file')
    parser.add_argument('-o', '--output', help='Output Excel file (default: <input>_custom.xlsx)')
    parser.add_argument('--list', action='store_true',
                        help='List all available columns and generate a selection template')
    parser.add_argument('--columns-file', '-cf',
                        help='File with column names to include (one per line)')
    parser.add_argument('--columns', '-c',
                        help='Comma-separated column names to include')
    parser.add_argument('--preset', choices=['minimal', 'standard', 'comprehensive'],
                        help='Use a predefined column preset')
    parser.add_argument('--template-output', '-t',
                        help='Output path for column template (default: <input>_columns.txt)')

    args = parser.parse_args()

    if not Path(args.input_vcf).exists():
        print(f"Error: File not found: {args.input_vcf}")
        sys.exit(1)

    vcf_stem = Path(args.input_vcf).stem.replace('.vcf', '')

    # --list mode: scan and generate template
    if args.list:
        print(f"Scanning: {args.input_vcf}")
        columns, samples, records = scan_columns(args.input_vcf)
        list_columns_by_tier(columns)

        template_file = args.template_output or f"{vcf_stem}_columns.txt"
        generate_column_template(columns, template_file, args.input_vcf)
        sys.exit(0)

    # Determine columns to use
    custom_columns = None
    mode = 'comprehensive'  # default to comprehensive for regeneration

    if args.columns_file:
        if not Path(args.columns_file).exists():
            print(f"Error: Columns file not found: {args.columns_file}")
            sys.exit(1)
        custom_columns = read_columns_file(args.columns_file)
        if not custom_columns:
            print("Error: No columns found in file (all commented out?)")
            sys.exit(1)
        print(f"Using {len(custom_columns)} columns from: {args.columns_file}")
    elif args.columns:
        custom_columns = [c.strip() for c in args.columns.split(',') if c.strip()]
        print(f"Using {len(custom_columns)} inline columns")
    elif args.preset:
        mode = args.preset
        print(f"Using preset: {mode.upper()}")
    else:
        print("Error: Specify --columns-file, --columns, --preset, or --list")
        print("  Use --list to see available columns and generate a template")
        sys.exit(1)

    output_xlsx = args.output or f"{vcf_stem}_custom.xlsx"

    print(f"Input:  {args.input_vcf}")
    print(f"Output: {output_xlsx}")

    records, samples = parse_vcf_pysam(args.input_vcf)

    if custom_columns:
        # Validate columns exist
        all_cols = set()
        for rec in records:
            all_cols.update(k for k in rec.keys() if not k.startswith('_'))
        # Add sample columns
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                all_cols.add(f'{sample}_{suffix}')

        missing = [c for c in custom_columns if c not in all_cols]
        if missing:
            print(f"Warning: {len(missing)} columns not found in VCF (will be skipped):")
            for col in missing[:10]:
                print(f"  - {col}")
            if len(missing) > 10:
                print(f"  ... and {len(missing) - 10} more")
            custom_columns = [c for c in custom_columns if c in all_cols]

    write_excel(records, samples, output_xlsx, mode=mode, custom_columns=custom_columns)
    print(f"\nDone! Output: {output_xlsx}")


if __name__ == '__main__':
    main()
