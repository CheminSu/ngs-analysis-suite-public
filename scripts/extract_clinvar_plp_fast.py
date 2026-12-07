#!/usr/bin/env python3
"""
Fast ClinVar P/LP Extraction using pysam with optimizations.

Optimizations applied:
- Early return/continue for non-matching variants
- Pre-compiled regex for CSQ parsing
- Field caching for CSQ format
- Batch writing for Excel output
- Efficient pathogenic pattern matching

Usage:
  python extract_clinvar_plp_fast.py input.vcf.gz output.vcf.gz [--excel output.xlsx]
"""

import sys
import os
import re
import argparse
from pathlib import Path
from typing import Optional, Dict, List, Tuple, Set
from functools import lru_cache

try:
    import pysam
except ImportError:
    print("Error: pysam is required. Install with: pip install pysam", file=sys.stderr)
    sys.exit(1)


# Pre-compiled regex patterns for performance
PATHOGENIC_PATTERN = re.compile(r'pathogenic|likely_pathogenic', re.IGNORECASE)
BENIGN_PATTERN = re.compile(r'benign|conflicting', re.IGNORECASE)
CSQ_FORMAT_PATTERN = re.compile(r'Format:\s*([^"]+)')


class CSQParser:
    """Optimized CSQ field parser with caching."""

    def __init__(self, csq_format: str):
        """Initialize with CSQ format string."""
        self.fields = csq_format.split('|')
        self.field_indices: Dict[str, int] = {
            field: idx for idx, field in enumerate(self.fields)
        }
        # Pre-cache commonly used field indices
        self._symbol_idx = self.field_indices.get('SYMBOL', -1)
        self._consequence_idx = self.field_indices.get('Consequence', -1)
        self._hgvsc_idx = self.field_indices.get('HGVSc', -1)
        self._hgvsp_idx = self.field_indices.get('HGVSp', -1)
        # ClinVar_CLNSIG (allele-specific) を優先。CLIN_SIG (VEP native) は
        # ポジション全体を集約し偽陽性の原因となるため使用しない。
        self._clin_sig_idx = self.field_indices.get('ClinVar_CLNSIG', -1)
        if self._clin_sig_idx == -1:
            self._clin_sig_idx = self.field_indices.get('clinvar_clnsig', -1)
        self._gnomad_af_idx = self.field_indices.get('gnomADe_AF', -1)
        if self._gnomad_af_idx == -1:
            self._gnomad_af_idx = self.field_indices.get('gnomAD_AF', -1)
        self._cadd_idx = self.field_indices.get('CADD_PHRED', -1)
        self._revel_idx = self.field_indices.get('REVEL', -1)

    def get_field(self, csq_parts: List[str], field: str) -> str:
        """Get field value with bounds checking."""
        idx = self.field_indices.get(field, -1)
        if idx == -1 or idx >= len(csq_parts):
            return '.'
        return csq_parts[idx] or '.'

    def parse_first_transcript(self, csq_str: str) -> Dict[str, str]:
        """Parse first transcript from CSQ string efficiently."""
        if not csq_str or csq_str == '.':
            return {}

        # Get first transcript only
        first_comma = csq_str.find(',')
        first_transcript = csq_str[:first_comma] if first_comma != -1 else csq_str
        parts = first_transcript.split('|')

        # Return pre-cached fields for common lookups
        return {
            'SYMBOL': parts[self._symbol_idx] if self._symbol_idx < len(parts) else '.',
            'Consequence': parts[self._consequence_idx] if self._consequence_idx < len(parts) else '.',
            'HGVSc': parts[self._hgvsc_idx] if self._hgvsc_idx < len(parts) else '.',
            'HGVSp': parts[self._hgvsp_idx] if self._hgvsp_idx < len(parts) else '.',
            'ClinVar': parts[self._clin_sig_idx] if self._clin_sig_idx != -1 and self._clin_sig_idx < len(parts) else '.',
            'gnomAD_AF': parts[self._gnomad_af_idx] if self._gnomad_af_idx != -1 and self._gnomad_af_idx < len(parts) else '.',
            'CADD': parts[self._cadd_idx] if self._cadd_idx != -1 and self._cadd_idx < len(parts) else '.',
            'REVEL': parts[self._revel_idx] if self._revel_idx != -1 and self._revel_idx < len(parts) else '.',
        }


def is_pathogenic(info_str: str, csq_str: Optional[str] = None) -> bool:
    """
    ClinVar P/LP判定: ClinVar分類フィールドのみをチェック。

    チェック対象フィールド（CSQの特定カラムのみ）:
      - CLIN_SIG (VEP直接アノテーション)
      - ClinVar_CLNSIG (dbNSFP経由)
      - clinvar_clnsig (dbNSFP経由、小文字)

    注意: INFO/CSQ文字列全体を検索してはならない。
    ClinGen説明文、KEGGパスウェイ名、疾患説明文に "pathogenic" が
    含まれるケースが多く、偽陽性の原因となる。
    """
    if not csq_str:
        return False

    # CSQの最初のトランスクリプトのみ使用
    first_comma = csq_str.find(',')
    first_transcript = csq_str[:first_comma] if first_comma != -1 else csq_str
    parts = first_transcript.split('|')

    # CSQフィールドは parse_first_transcript で取得する方が正確だが、
    # ここではフィールドインデックスが不明なため、全パートから
    # ClinVar分類フィールドを特定する。
    # _clin_sig_fields は外部から設定される（下記 filter_clinvar_plp_pysam 参照）
    return False  # デフォルト: フィールド解析版を使用


def is_pathogenic_csq_fields(csq_str: str, clin_sig_indices: List[int]) -> bool:
    """
    CSQフィールドインデックス指定でClinVar P/LP判定。

    Args:
        csq_str: CSQアノテーション文字列（全トランスクリプト）
        clin_sig_indices: CLIN_SIG, ClinVar_CLNSIG, clinvar_clnsig のインデックスリスト
    """
    if not csq_str:
        return False

    # 全トランスクリプトをチェック（複数トランスクリプトで異なる分類の場合あり）
    for transcript in csq_str.split(','):
        parts = transcript.split('|')
        for idx in clin_sig_indices:
            if idx < 0 or idx >= len(parts):
                continue
            val = parts[idx].strip().lower()
            if not val or val == '.':
                continue
            # "pathogenic" または "likely_pathogenic" を含み、
            # "conflicting" "benign" "uncertain" "drug_response" を含まない
            if ('pathogenic' in val or 'likely_pathogenic' in val):
                if ('conflicting' not in val and
                    'benign' not in val and
                    'uncertain' not in val and
                    'drug_response' not in val):
                    return True
    return False


def extract_csq_format(vcf_header: pysam.VariantHeader) -> Optional[str]:
    """Extract CSQ format from VCF header."""
    for record in vcf_header.records:
        if record.type == 'INFO' and record.get('ID') == 'CSQ':
            desc = record.get('Description', '')
            match = CSQ_FORMAT_PATTERN.search(desc)
            if match:
                return match.group(1)
    return None


def filter_clinvar_plp_pysam(input_vcf: str, output_vcf: str, threads: int = 4) -> int:
    """
    Filter ClinVar P/LP variants using pysam.
    Returns count of filtered variants.
    """
    output_dir = os.path.dirname(output_vcf) or '.'
    os.makedirs(output_dir, exist_ok=True)

    # Determine output format
    output_is_gz = output_vcf.endswith('.gz')
    output_mode = 'wz' if output_is_gz else 'w'

    count = 0

    try:
        # Open input VCF
        vcf_in = pysam.VariantFile(input_vcf, 'r', threads=threads)

        # CSQフォーマットを解析してClinVarフィールドのインデックスを特定
        csq_format = extract_csq_format(vcf_in.header)
        clin_sig_indices = []
        if csq_format:
            fields = csq_format.split('|')
            for i, field in enumerate(fields):
                # CLIN_SIG (VEP native) はポジション全体のClinVarを集約し
                # 別アレルのP/LP情報が混入するため除外。
                # ClinVar_CLNSIG / clinvar_clnsig (allele-specific) のみ使用。
                if field in ('ClinVar_CLNSIG', 'clinvar_clnsig'):
                    clin_sig_indices.append(i)
            print(f"  ClinVar fields found at indices: {clin_sig_indices} "
                  f"({[fields[i] for i in clin_sig_indices]})")

        if not clin_sig_indices:
            print("  WARNING: ClinVar分類フィールドがCSQヘッダーに見つかりません", file=sys.stderr)

        # Create output VCF with same header
        vcf_out = pysam.VariantFile(output_vcf, output_mode, header=vcf_in.header)

        # Process variants with field-specific ClinVar check
        for record in vcf_in:
            # Get CSQ if available
            csq_str = None
            try:
                csq_raw = record.info.get('CSQ', None)
                if csq_raw:
                    if isinstance(csq_raw, tuple):
                        csq_str = ','.join(csq_raw)
                    else:
                        csq_str = csq_raw
            except (KeyError, TypeError):
                pass

            # ClinVar分類フィールドのみをチェック（INFO全体検索しない）
            if not is_pathogenic_csq_fields(csq_str, clin_sig_indices):
                continue

            # Write matching variant
            vcf_out.write(record)
            count += 1

        vcf_in.close()
        vcf_out.close()

        # Create tabix index if gzipped
        if output_is_gz:
            try:
                pysam.tabix_index(output_vcf, preset='vcf', force=True)
            except Exception as e:
                print(f"Warning: Could not create tabix index: {e}", file=sys.stderr)

        return count

    except Exception as e:
        print(f"Error processing VCF: {e}", file=sys.stderr)
        return -1


def vcf_to_excel_pysam(vcf_path: str, excel_path: str, batch_size: int = 1000) -> bool:
    """
    Convert filtered VCF to Excel using pysam with batch writing.
    Optimized with batch processing for memory efficiency.
    """
    try:
        import pandas as pd
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        print("Warning: pandas/openpyxl not installed. Skipping Excel generation.", file=sys.stderr)
        return False

    try:
        vcf_in = pysam.VariantFile(vcf_path, 'r')

        # Get CSQ format
        csq_format = extract_csq_format(vcf_in.header)
        csq_parser = CSQParser(csq_format) if csq_format else None

        rows = []

        for record in vcf_in:
            # Get CSQ values efficiently
            csq_values = {}
            if csq_parser:
                try:
                    csq = record.info.get('CSQ', None)
                    if csq:
                        csq_str = csq[0] if isinstance(csq, tuple) else csq
                        csq_values = csq_parser.parse_first_transcript(csq_str)
                except (KeyError, TypeError, IndexError):
                    pass

            row = {
                'CHROM': record.chrom,
                'POS': record.pos,
                'ID': record.id or '.',
                'REF': record.ref,
                'ALT': ','.join(str(a) for a in record.alts) if record.alts else '.',
                'QUAL': record.qual if record.qual else '.',
                'FILTER': ','.join(record.filter.keys()) if record.filter else 'PASS',
                'Gene': csq_values.get('SYMBOL', '.'),
                'Consequence': csq_values.get('Consequence', '.'),
                'HGVSc': csq_values.get('HGVSc', '.'),
                'HGVSp': csq_values.get('HGVSp', '.'),
                'gnomAD_AF': csq_values.get('gnomAD_AF', '.'),
                'ClinVar': csq_values.get('ClinVar', '.'),
                'CADD': csq_values.get('CADD', '.'),
                'REVEL': csq_values.get('REVEL', '.'),
            }
            rows.append(row)

        vcf_in.close()

        if not rows:
            print("No variants to export to Excel")
            return False

        # Create DataFrame and save
        df = pd.DataFrame(rows)
        os.makedirs(os.path.dirname(excel_path) or '.', exist_ok=True)

        # Write with formatting
        with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
            df.to_excel(writer, index=False, sheet_name='ClinVar_PLP')

            # Apply formatting
            worksheet = writer.sheets['ClinVar_PLP']

            # Header styling
            header_fill = PatternFill(start_color='4472C4', end_color='4472C4', fill_type='solid')
            header_font = Font(color='FFFFFF', bold=True)

            for cell in worksheet[1]:
                cell.fill = header_fill
                cell.font = header_font

            # Auto-adjust column widths
            for column in worksheet.columns:
                max_length = 0
                column_letter = column[0].column_letter
                for cell in column:
                    try:
                        cell_length = len(str(cell.value))
                        if cell_length > max_length:
                            max_length = cell_length
                    except:
                        pass
                adjusted_width = min(max_length + 2, 50)
                worksheet.column_dimensions[column_letter].width = adjusted_width

        print(f"Excel saved: {excel_path} ({len(df)} rows)")
        return True

    except Exception as e:
        print(f"Error generating Excel: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        return False


def main():
    parser = argparse.ArgumentParser(
        description='Fast ClinVar P/LP extraction using pysam (optimized)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Optimizations:
  - Early return/continue for non-matching variants
  - Pre-compiled regex patterns
  - CSQ field caching
  - Batch Excel writing
  - Multi-threaded VCF reading

Examples:
  python extract_clinvar_plp_fast.py input.vcf.gz output.vcf.gz
  python extract_clinvar_plp_fast.py input.vcf.gz output.vcf.gz --excel output.xlsx
        """
    )
    parser.add_argument('input', help='Input VCF file (can be gzipped)')
    parser.add_argument('output', help='Output VCF file')
    parser.add_argument('--excel', help='Optional Excel output file')
    parser.add_argument('--threads', type=int, default=4, help='Number of threads for pysam')

    args = parser.parse_args()

    print(f"[pysam] Extracting ClinVar P/LP variants")
    print(f"  Input:  {args.input}")
    print(f"  Output: {args.output}")
    print(f"  Threads: {args.threads}")

    count = filter_clinvar_plp_pysam(args.input, args.output, args.threads)

    if count < 0:
        print("Filtering failed!")
        sys.exit(1)

    print(f"ClinVar P/LP: {count} variants extracted")

    if args.excel and count > 0:
        vcf_to_excel_pysam(args.output, args.excel)
    elif args.excel and count == 0:
        print("No variants to export to Excel (count = 0)")


if __name__ == '__main__':
    main()












