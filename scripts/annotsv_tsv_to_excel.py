#!/usr/bin/env python3
"""
AnnotSV TSV to Excel Converter

Converts AnnotSV annotated TSV files to Excel format with formatting.

Usage:
  python annotsv_tsv_to_excel.py input.annotated.tsv output.xlsx
  python annotsv_tsv_to_excel.py input.annotated.tsv  # output will be input.xlsx
"""

import sys
import argparse
from pathlib import Path
import pandas as pd

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
    from openpyxl.formatting.rule import FormulaRule
except ImportError:
    print("Error: openpyxl not installed. Run: pip install openpyxl")
    sys.exit(1)

# Color definitions
FILL_HEADER = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
FONT_HEADER = Font(color="FFFFFF", bold=True)
FONT_NORMAL = Font(size=10)
THIN_BORDER = Border(
    left=Side(style='thin'),
    right=Side(style='thin'),
    top=Side(style='thin'),
    bottom=Side(style='thin')
)

def read_annotsv_tsv(tsv_file):
    """Read AnnotSV TSV file, handling errors in the file"""
    try:
        # Try to read as TSV
        df = pd.read_csv(tsv_file, sep='\t', comment='#', low_memory=False)
        return df
    except Exception as e:
        # If reading fails, check if it's just error messages
        with open(tsv_file, 'r') as f:
            first_lines = [f.readline() for _ in range(5)]
        
        # Check if file contains only error messages
        if any('error' in line.lower() or 'unknown' in line.lower() or 'chromosome' in line.lower() for line in first_lines):
            print(f"Warning: {tsv_file} appears to contain only error messages, not actual data")
            return None
        
        # If it's a real error, raise it
        raise e

def format_excel_sheet(ws, df):
    """Apply formatting to Excel worksheet"""
    # Header formatting
    for cell in ws[1]:
        cell.fill = FILL_HEADER
        cell.font = FONT_HEADER
        cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
        cell.border = THIN_BORDER
    
    # Auto-adjust column widths
    for idx, col in enumerate(df.columns, 1):
        max_length = max(
            df[col].astype(str).map(len).max(),
            len(str(col))
        )
        adjusted_width = min(max_length + 2, 50)
        ws.column_dimensions[get_column_letter(idx)].width = adjusted_width
    
    # Apply borders to all cells
    for row in ws.iter_rows(min_row=2, max_row=ws.max_row):
        for cell in row:
            cell.border = THIN_BORDER
            cell.font = FONT_NORMAL
    
    # Freeze header row
    ws.freeze_panes = 'A2'

def main():
    parser = argparse.ArgumentParser(description='Convert AnnotSV TSV to Excel')
    parser.add_argument('input_tsv', help='Input AnnotSV TSV file')
    parser.add_argument('output_xlsx', nargs='?', help='Output Excel file (optional)')
    
    args = parser.parse_args()
    
    input_path = Path(args.input_tsv)
    if not input_path.exists():
        print(f"Error: Input file not found: {input_path}")
        sys.exit(1)
    
    # Determine output file
    if args.output_xlsx:
        output_path = Path(args.output_xlsx)
    else:
        output_path = input_path.with_suffix('.xlsx')
    
    # Read TSV file
    print(f"Reading {input_path}...")
    df = read_annotsv_tsv(input_path)
    
    if df is None or len(df) == 0:
        print(f"Warning: No data found in {input_path}")
        # Create empty Excel file with header
        df = pd.DataFrame()
        df.to_excel(output_path, index=False)
        print(f"Created empty Excel file: {output_path}")
        return
    
    print(f"Found {len(df)} rows and {len(df.columns)} columns")
    
    # Write to Excel
    print(f"Writing to {output_path}...")
    with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='AnnotSV Results', index=False)
        
        # Get worksheet and apply formatting
        ws = writer.sheets['AnnotSV Results']
        format_excel_sheet(ws, df)
    
    print(f"✅ Successfully created: {output_path}")
    print(f"   Rows: {len(df)}, Columns: {len(df.columns)}")

if __name__ == '__main__':
    main()










