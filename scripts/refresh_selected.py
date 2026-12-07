#!/usr/bin/env python3
"""
Refresh Selected sheet in integrated clinical report.

Usage:
    python3 refresh_selected.py /path/to/integrated_clinical_report.xlsx

Opens the Excel file, reads Variant_Findings sheet, copies rows where
column A is not empty to the Selected sheet, then saves.
"""
import sys
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

HEADER_FILL = PatternFill(start_color="2C3E50", end_color="2C3E50", fill_type="solid")
HEADER_FONT = Font(name="Arial", size=11, bold=True, color="FFFFFF")
THIN_BORDER = Border(
    left=Side(style="thin"), right=Side(style="thin"),
    top=Side(style="thin"), bottom=Side(style="thin")
)
LIGHT_GRAY = PatternFill(start_color="F2F3F4", end_color="F2F3F4", fill_type="solid")


def refresh_selected(xlsx_path):
    wb = openpyxl.load_workbook(xlsx_path)

    if 'Variant_Findings' not in wb.sheetnames:
        print("Error: Variant_Findings sheet not found")
        sys.exit(1)

    ws_vf = wb['Variant_Findings']

    # Collect headers and selected rows
    headers = None
    selected_rows = []
    for row in ws_vf.iter_rows(min_row=1, values_only=True):
        vals = list(row)
        # Find first header row (column B = 'CHROM')
        if headers is None and len(vals) > 1 and vals[1] == 'CHROM':
            headers = vals[1:]  # skip column A (checkbox)
            continue
        # Skip additional header rows and section dividers
        if len(vals) > 1 and vals[1] == 'CHROM':
            continue
        # Skip rows where column A is the header text "✓" or "選択"
        if vals[0] in ('✓', '選択'):
            continue
        # Check if column A has any user-entered value (= selected)
        if vals[0] is not None and str(vals[0]).strip() != '':
            selected_rows.append(vals[1:])  # skip column A

    if headers is None:
        print("Error: Could not find header row in Variant_Findings")
        sys.exit(1)

    # Remove old Selected sheet if exists, create new one
    if 'Selected' in wb.sheetnames:
        del wb['Selected']
    ws_sel = wb.create_sheet("Selected")
    ws_sel.sheet_properties.tabColor = "27AE60"

    # Title
    ws_sel.cell(row=1, column=1, value="Selected Variants").font = Font(
        name="Arial", size=14, bold=True, color="27AE60")
    ws_sel.cell(row=2, column=1, value=(
        f"Variant_Findings シートで選択された {len(selected_rows)} 件のバリアント"
    )).font = Font(size=10, italic=True, color="7F8C8D")

    if not selected_rows:
        ws_sel.cell(row=4, column=1, value=(
            "← Variant_Findings シートの ✓ 列に何か入力して保存後、"
            "このスクリプトを再実行してください"
        )).font = Font(size=11, color="E74C3C")
        wb.save(xlsx_path)
        print(f"No selected rows found. Saved: {xlsx_path}")
        return

    # Write headers
    sel_row = 4
    for ci, h in enumerate(headers, 1):
        ws_sel.cell(row=sel_row, column=ci, value=h)
        ws_sel.cell(row=sel_row, column=ci).font = HEADER_FONT
        ws_sel.cell(row=sel_row, column=ci).fill = HEADER_FILL
        ws_sel.cell(row=sel_row, column=ci).border = THIN_BORDER
    sel_row += 1

    # Write selected data rows
    for i, data in enumerate(selected_rows):
        for ci, val in enumerate(data, 1):
            cell = ws_sel.cell(row=sel_row, column=ci, value=val)
            cell.border = THIN_BORDER
            if i % 2 == 1:
                cell.fill = LIGHT_GRAY
        sel_row += 1

    # Auto-width
    for ci in range(1, len(headers) + 1):
        max_len = len(str(headers[ci - 1])) if headers[ci - 1] else 5
        for r in range(5, min(sel_row, 25)):
            val = ws_sel.cell(row=r, column=ci).value
            if val:
                max_len = max(max_len, min(len(str(val)), 50))
        ws_sel.column_dimensions[get_column_letter(ci)].width = max_len + 3

    # Move Selected to second position (after SNV_Priority)
    idx = wb.sheetnames.index("Selected")
    wb.move_sheet("Selected", offset=-idx + 1)

    wb.save(xlsx_path)
    print(f"Selected sheet updated: {len(selected_rows)} variants → {xlsx_path}")


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <integrated_clinical_report.xlsx>")
        sys.exit(1)
    refresh_selected(sys.argv[1])
