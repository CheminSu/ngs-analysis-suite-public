#!/usr/bin/env python3
"""
mtDNA解析結果のExcel出力スクリプト

機能:
- heteroplasmy_summary.tsv → Excel変換
- mtdna_copy_number.tsv → Excel変換
- 各サンプルのannotated VCF → Excel変換
- 統合レポート作成

使い方:
  python generate_mtdna_excel_reports.py <results_dir>
  python generate_mtdna_excel_reports.py /path/to/results/SAMPLE
"""

import os
import sys
import subprocess
import pandas as pd
from datetime import datetime

def log(msg, level="INFO"):
    """ログ出力"""
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] [{level}] {msg}")

def run_command(cmd):
    """コマンド実行"""
    try:
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        return result.returncode == 0, result.stdout, result.stderr
    except Exception as e:
        return False, "", str(e)

def tsv_to_excel(tsv_path, excel_path, sheet_name="Data"):
    """TSVをExcelに変換"""
    try:
        df = pd.read_csv(tsv_path, sep='\t', low_memory=False, on_bad_lines='skip')
        if len(df) == 0:
            log(f"Empty TSV: {tsv_path}", "WARN")
            return False
        df.to_excel(excel_path, index=False, sheet_name=sheet_name[:31])
        log(f"Created Excel: {excel_path} ({len(df)} rows)")
        return True
    except Exception as e:
        log(f"Excel conversion failed: {e}", "ERROR")
        return False

def process_mtdna(results_dir):
    """mtDNA結果をExcel出力"""
    mtdna_dir = os.path.join(results_dir, "mtdna")

    if not os.path.isdir(mtdna_dir):
        log(f"mtDNA directory not found: {mtdna_dir}", "ERROR")
        return False

    log("=" * 60)
    log("Processing mtDNA results...")

    excel_dir = os.path.join(mtdna_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    # 1. heteroplasmy_summary.tsv → Excel
    hetero_tsv = os.path.join(mtdna_dir, "heteroplasmy_summary.tsv")
    if os.path.exists(hetero_tsv):
        excel_path = os.path.join(excel_dir, "mtdna_heteroplasmy_summary.xlsx")
        tsv_to_excel(hetero_tsv, excel_path, "Heteroplasmy")

    # 2. mtdna_copy_number.tsv → Excel
    cn_tsv = os.path.join(mtdna_dir, "mtdna_copy_number.tsv")
    if os.path.exists(cn_tsv):
        excel_path = os.path.join(excel_dir, "mtdna_copy_number.xlsx")
        tsv_to_excel(cn_tsv, excel_path, "CopyNumber")

    # 3. 各サンプルのannotated VCFを処理
    all_variants = []

    for f in os.listdir(mtdna_dir):
        if f.endswith('.mtdna.annotated.vcf.gz'):
            vcf_path = os.path.join(mtdna_dir, f)
            sample = f.replace('.mtdna.annotated.vcf.gz', '')

            # VCFからバリアント情報を抽出
            cmd = f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t[%GT\\t%AD\\t%AF]\\n' {vcf_path} 2>/dev/null"
            success, stdout, _ = run_command(cmd)

            if success and stdout.strip():
                for line in stdout.strip().split('\n'):
                    parts = line.split('\t')
                    if len(parts) >= 6:
                        variant = {
                            'Sample': sample,
                            'CHROM': parts[0],
                            'POS': parts[1],
                            'REF': parts[2],
                            'ALT': parts[3],
                            'QUAL': parts[4],
                            'FILTER': parts[5],
                        }
                        if len(parts) > 6:
                            variant['GT'] = parts[6]
                        if len(parts) > 7:
                            variant['AD'] = parts[7]
                        if len(parts) > 8:
                            variant['AF'] = parts[8]
                        all_variants.append(variant)

                # 個別サンプルExcel
                sample_variants = [v for v in all_variants if v['Sample'] == sample]
                if sample_variants:
                    df = pd.DataFrame(sample_variants)
                    excel_path = os.path.join(excel_dir, f"{sample}_mtdna_variants.xlsx")
                    df.to_excel(excel_path, index=False, sheet_name='mtDNA_Variants')
                    log(f"Created: {excel_path} ({len(df)} variants)")

    # 4. 全サンプル統合Excel
    if all_variants:
        df_all = pd.DataFrame(all_variants)
        excel_path = os.path.join(excel_dir, "mtdna_all_samples_variants.xlsx")
        df_all.to_excel(excel_path, index=False, sheet_name='All_Variants')
        log(f"Created combined: {excel_path} ({len(df_all)} total variants)")

    # 5. 統合レポート作成（複数シート）
    try:
        report_path = os.path.join(excel_dir, "mtdna_complete_report.xlsx")
        with pd.ExcelWriter(report_path, engine='openpyxl') as writer:
            # Heteroplasmy
            if os.path.exists(hetero_tsv):
                df_hetero = pd.read_csv(hetero_tsv, sep='\t')
                df_hetero.to_excel(writer, sheet_name='Heteroplasmy', index=False)
                log(f"  Added sheet: Heteroplasmy ({len(df_hetero)} rows)")

            # Copy Number
            if os.path.exists(cn_tsv):
                df_cn = pd.read_csv(cn_tsv, sep='\t')
                df_cn.to_excel(writer, sheet_name='CopyNumber', index=False)
                log(f"  Added sheet: CopyNumber ({len(df_cn)} rows)")

            # All Variants
            if all_variants:
                pd.DataFrame(all_variants).to_excel(writer, sheet_name='All_Variants', index=False)
                log(f"  Added sheet: All_Variants ({len(all_variants)} rows)")

            # Pathogenic candidates (Heteroplasmy > 10% and has MITOMAP annotation)
            if os.path.exists(hetero_tsv):
                df_hetero = pd.read_csv(hetero_tsv, sep='\t')
                if 'Heteroplasmy%' in df_hetero.columns and 'MITOMAP_Disease' in df_hetero.columns:
                    pathogenic = df_hetero[
                        (df_hetero['Heteroplasmy%'] > 10) &
                        (df_hetero['MITOMAP_Disease'] != '-') &
                        (df_hetero['MITOMAP_Disease'].notna())
                    ]
                    if len(pathogenic) > 0:
                        pathogenic.to_excel(writer, sheet_name='Pathogenic_Candidates', index=False)
                        log(f"  Added sheet: Pathogenic_Candidates ({len(pathogenic)} rows)")

        log(f"Created complete report: {report_path}")

    except Exception as e:
        log(f"Complete report creation failed: {e}", "WARN")

    log("mtDNA processing completed")
    return True

def main(results_dir):
    """メイン処理"""
    log("=" * 60)
    log(f"mtDNA Excel Report Generator")
    log(f"Results directory: {results_dir}")
    log("=" * 60)

    if not os.path.isdir(results_dir):
        log(f"Results directory not found: {results_dir}", "ERROR")
        sys.exit(1)

    process_mtdna(results_dir)

    log("=" * 60)
    log("mtDNA processing completed")
    log("=" * 60)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python generate_mtdna_excel_reports.py <results_dir>")
        print("Example: python generate_mtdna_excel_reports.py /path/to/results/SAMPLE")
        sys.exit(1)

    main(sys.argv[1])
