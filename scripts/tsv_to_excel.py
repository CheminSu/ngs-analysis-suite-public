#!/usr/bin/env python3
"""
TSV to Excel Converter
======================
汎用的なTSVファイルをExcel形式に変換するスクリプト

Usage:
    python tsv_to_excel.py input.tsv output.xlsx
    python tsv_to_excel.py input.tsv  # output will be input.xlsx
"""

import sys
import argparse
from pathlib import Path
import pandas as pd

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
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

def read_tsv(tsv_file):
    """Read TSV file"""
    try:
        df = pd.read_csv(tsv_file, sep='\t', low_memory=False, comment='#')
        return df
    except Exception as e:
        print(f"Error reading TSV file: {e}")
        sys.exit(1)

def write_excel(df, excel_file):
    """Write DataFrame to Excel with formatting"""
    try:
        with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
            df.to_excel(writer, sheet_name='Results', index=False)
            
            # Get the workbook and worksheet
            workbook = writer.book
            worksheet = writer.sheets['Results']
            
            # Format header row
            for col_num, column_title in enumerate(df.columns, 1):
                cell = worksheet.cell(row=1, column=col_num)
                cell.fill = FILL_HEADER
                cell.font = FONT_HEADER
                cell.alignment = Alignment(horizontal='center', vertical='center')
                cell.border = THIN_BORDER
                
                # Auto-adjust column width
                column_letter = get_column_letter(col_num)
                data_max = df[column_title].fillna('').astype(str).map(len).max() if len(df) > 0 else 0
                if pd.isna(data_max):
                    data_max = 0
                max_length = max(len(str(column_title)), int(data_max))
                adjusted_width = min(max_length + 2, 50)
                worksheet.column_dimensions[column_letter].width = adjusted_width
            
            # Format data rows
            for row_num in range(2, len(df) + 2):
                for col_num in range(1, len(df.columns) + 1):
                    cell = worksheet.cell(row=row_num, column=col_num)
                    cell.font = FONT_NORMAL
                    cell.border = THIN_BORDER
                    cell.alignment = Alignment(horizontal='left', vertical='center')
            
            # Freeze header row
            worksheet.freeze_panes = 'A2'
            
        print(f"Excel file created: {excel_file}")
        return True
    except Exception as e:
        print(f"Error writing Excel file: {e}")
        return False

def main():
    parser = argparse.ArgumentParser(description='Convert TSV to Excel')
    parser.add_argument('input_tsv', help='Input TSV file')
    parser.add_argument('output_xlsx', nargs='?', help='Output Excel file (optional)')
    
    args = parser.parse_args()
    
    input_path = Path(args.input_tsv)
    if not input_path.exists():
        print(f"Error: Input file not found: {args.input_tsv}")
        sys.exit(1)
    
    if args.output_xlsx:
        output_path = Path(args.output_xlsx)
    else:
        output_path = input_path.with_suffix('.xlsx')
    
    # Read TSV
    df = read_tsv(input_path)
    
    if len(df) == 0:
        print(f"Warning: TSV file is empty: {args.input_tsv}")
        # Create empty Excel file anyway
        df = pd.DataFrame()
    
    # Write Excel
    if write_excel(df, output_path):
        sys.exit(0)
    else:
        sys.exit(1)

if __name__ == '__main__':
    main()










