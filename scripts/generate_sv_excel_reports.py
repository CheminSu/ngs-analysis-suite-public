#!/usr/bin/env python3
"""
SV/CNV解析結果のExcel出力 + AnnotSVアノテーション統合スクリプト

対応ツール:
- Manta (SV検出)
- Delly (SV検出)
- Smoove (SV検出)
- SURVIVOR (SV統合)
- gCNV (GATK CNV)
- CNVkit (CNV検出)

使い方:
  python generate_sv_excel_reports.py <results_dir>
  python generate_sv_excel_reports.py /path/to/results/SAMPLE
"""

import os
import sys
import subprocess
import pandas as pd
from pathlib import Path
from datetime import datetime

# AnnotSV設定
ANNOTSV_DIR = "/home/user/NGS/tools/AnnotSV"
ANNOTSV_CMD = f"{ANNOTSV_DIR}/bin/AnnotSV"
GENOME_BUILD = "GRCh38"

# 環境変数設定
os.environ["ANNOTSV"] = ANNOTSV_DIR

def log(msg, level="INFO"):
    """ログ出力"""
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] [{level}] {msg}")

def run_command(cmd, capture=True):
    """コマンド実行"""
    try:
        result = subprocess.run(cmd, shell=True, capture_output=capture, text=True)
        return result.returncode == 0, result.stdout, result.stderr
    except Exception as e:
        return False, "", str(e)

def check_annotsv():
    """AnnotSVの存在確認"""
    return os.path.exists(ANNOTSV_CMD) and os.access(ANNOTSV_CMD, os.X_OK)

def run_annotsv(input_file, output_dir, output_name):
    """AnnotSVを実行"""
    if not check_annotsv():
        log("AnnotSV not found, skipping annotation", "WARN")
        return None

    os.makedirs(output_dir, exist_ok=True)
    base_name = output_name.replace('.tsv', '').replace('.annotated', '')

    # 入力ファイルのタイプを判定
    if input_file.endswith('.bed'):
        cmd = f"{ANNOTSV_CMD} -SVinputFile {input_file} -genomeBuild {GENOME_BUILD} -outputDir {output_dir} -outputFile {base_name} -svtBEDcol 4 2>/dev/null"
    else:
        cmd = f"{ANNOTSV_CMD} -SVinputFile {input_file} -genomeBuild {GENOME_BUILD} -outputDir {output_dir} -outputFile {base_name} 2>/dev/null"

    log(f"Running AnnotSV: {base_name}")
    success, stdout, stderr = run_command(cmd)

    # AnnotSV出力ファイルを探す
    possible_files = [
        os.path.join(output_dir, f"{base_name}.annotated.tsv"),
        os.path.join(output_dir, f"{base_name}.tsv"),
    ]

    for pf in possible_files:
        if os.path.exists(pf) and os.path.getsize(pf) > 0:
            return pf

    return None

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
        log(f"Excel conversion failed for {tsv_path}: {e}", "ERROR")
        return False

def vcf_to_dataframe(vcf_path):
    """VCFをDataFrameに変換"""
    try:
        cmd = f"bcftools query -f '%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\t%INFO/SVLEN\\t%ID\\t%QUAL\\t%FILTER\\n' {vcf_path} 2>/dev/null"
        success, stdout, _ = run_command(cmd)
        if not success or not stdout.strip():
            return None

        lines = stdout.strip().split('\n')
        data = [line.split('\t') for line in lines]
        df = pd.DataFrame(data, columns=['CHROM', 'POS', 'END', 'SVTYPE', 'SVLEN', 'ID', 'QUAL', 'FILTER'])
        return df
    except Exception as e:
        log(f"VCF parsing failed: {e}", "ERROR")
        return None

#===============================================================================
# Manta Excel出力
#===============================================================================
def process_manta(manta_dir):
    """Manta結果をExcel出力 + AnnotSV"""
    log("=" * 60)
    log("Processing Manta results...")

    excel_dir = os.path.join(manta_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    # 1. sv_summary.tsvをExcelに変換
    summary_tsv = os.path.join(manta_dir, "sv_summary.tsv")
    if os.path.exists(summary_tsv):
        excel_path = os.path.join(excel_dir, "manta_sv_summary.xlsx")
        tsv_to_excel(summary_tsv, excel_path, "Manta_Summary")

    # 2. 各サンプルのVCFを処理
    all_svs = []
    for sample_dir in os.listdir(manta_dir):
        sample_path = os.path.join(manta_dir, sample_dir)
        if not os.path.isdir(sample_path) or sample_dir in ['excel', 'results', 'run']:
            continue

        # diploidSV.vcf.gz を探す
        vcf_paths = [
            os.path.join(sample_path, "results", "diploidSV.vcf.gz"),
            os.path.join(sample_path, "results", "annotated", "diploidSV.filtered.vcf.gz"),
        ]

        for vcf_path in vcf_paths:
            if os.path.exists(vcf_path):
                # VCFをDataFrameに変換
                df = vcf_to_dataframe(vcf_path)
                if df is not None and len(df) > 0:
                    df['Sample'] = sample_dir
                    all_svs.append(df)

                    # 個別サンプルExcel
                    excel_path = os.path.join(excel_dir, f"{sample_dir}_manta_diploidSV.xlsx")
                    df.to_excel(excel_path, index=False, sheet_name='Manta_SV')
                    log(f"Created: {excel_path} ({len(df)} SVs)")

                # 既存AnnotSV結果を探す or 新規実行
                annotated_dir = os.path.join(sample_path, "results", "annotated")
                os.makedirs(annotated_dir, exist_ok=True)

                # 既存の*.annotated.tsvを探す
                existing_annotsv = None
                if os.path.isdir(annotated_dir):
                    for f in os.listdir(annotated_dir):
                        if f.endswith('.annotated.tsv') and os.path.getsize(os.path.join(annotated_dir, f)) > 500:
                            existing_annotsv = os.path.join(annotated_dir, f)
                            break

                if existing_annotsv:
                    excel_annotsv = os.path.join(excel_dir, f"{sample_dir}_manta_annotsv.xlsx")
                    tsv_to_excel(existing_annotsv, excel_annotsv, "Manta_AnnotSV")
                else:
                    annotsv_result = run_annotsv(vcf_path, annotated_dir, f"{sample_dir}_manta_annotsv")
                    if annotsv_result and os.path.exists(annotsv_result) and os.path.getsize(annotsv_result) > 500:
                        excel_annotsv = os.path.join(excel_dir, f"{sample_dir}_manta_annotsv.xlsx")
                        tsv_to_excel(annotsv_result, excel_annotsv, "Manta_AnnotSV")
                break

    # 3. 統合Excel
    if all_svs:
        combined_df = pd.concat(all_svs, ignore_index=True)
        excel_combined = os.path.join(excel_dir, "manta_all_samples_combined.xlsx")
        combined_df.to_excel(excel_combined, index=False, sheet_name='All_Samples')
        log(f"Created combined: {excel_combined} ({len(combined_df)} total SVs)")

    log("Manta processing completed")

#===============================================================================
# Delly Excel出力
#===============================================================================
def process_delly(delly_dir):
    """Delly結果をExcel出力 + AnnotSV"""
    log("=" * 60)
    log("Processing Delly results...")

    excel_dir = os.path.join(delly_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    # 1. sv_summary.tsvをExcelに変換
    summary_tsv = os.path.join(delly_dir, "sv_summary.tsv")
    if os.path.exists(summary_tsv):
        excel_path = os.path.join(excel_dir, "delly_sv_summary.xlsx")
        tsv_to_excel(summary_tsv, excel_path, "Delly_Summary")

    # 2. merged VCFを処理
    results_dir = os.path.join(delly_dir, "results")
    merged_vcf = os.path.join(results_dir, "delly_merged.vcf.gz")

    # BCFからVCFを作成
    if not os.path.exists(merged_vcf):
        merged_bcf = os.path.join(results_dir, "delly_merged.bcf")
        if os.path.exists(merged_bcf):
            log("Converting BCF to VCF...")
            run_command(f"bcftools view {merged_bcf} -O z -o {merged_vcf} && tabix -p vcf {merged_vcf}")

    if os.path.exists(merged_vcf):
        df = vcf_to_dataframe(merged_vcf)
        if df is not None and len(df) > 0:
            excel_path = os.path.join(excel_dir, "delly_merged_sv.xlsx")
            df.to_excel(excel_path, index=False, sheet_name='Delly_Merged')
            log(f"Created: {excel_path} ({len(df)} SVs)")

        # AnnotSV実行
        annotated_dir = os.path.join(delly_dir, "annotated")
        os.makedirs(annotated_dir, exist_ok=True)

        annotsv_result = run_annotsv(merged_vcf, annotated_dir, "delly_annotsv")
        if annotsv_result and os.path.exists(annotsv_result):
            excel_annotsv = os.path.join(excel_dir, "delly_annotsv.xlsx")
            tsv_to_excel(annotsv_result, excel_annotsv, "Delly_AnnotSV")

    # 3. genotyped VCFを処理
    genotyped_dir = os.path.join(delly_dir, "genotyped")
    if os.path.isdir(genotyped_dir):
        for vcf_file in os.listdir(genotyped_dir):
            if vcf_file.endswith('.vcf.gz'):
                vcf_path = os.path.join(genotyped_dir, vcf_file)
                sample = vcf_file.replace('.vcf.gz', '')
                df = vcf_to_dataframe(vcf_path)
                if df is not None and len(df) > 0:
                    df['Sample'] = sample
                    excel_path = os.path.join(excel_dir, f"{sample}_delly.xlsx")
                    df.to_excel(excel_path, index=False, sheet_name='Delly_SV')
                    log(f"Created: {excel_path} ({len(df)} SVs)")

    # 4. 既存annotated TSVをExcelに変換
    annotated_dir = os.path.join(delly_dir, "annotated")
    if os.path.isdir(annotated_dir):
        for tsv_file in os.listdir(annotated_dir):
            if tsv_file.endswith('.tsv') and not tsv_file.endswith('.tmp'):
                tsv_path = os.path.join(annotated_dir, tsv_file)
                excel_path = os.path.join(excel_dir, tsv_file.replace('.tsv', '.xlsx'))
                if not os.path.exists(excel_path):
                    tsv_to_excel(tsv_path, excel_path, "Delly_Annotated")

    log("Delly processing completed")

#===============================================================================
# Smoove Excel出力
#===============================================================================
def process_smoove(smoove_dir):
    """Smoove結果をExcel出力 + AnnotSV"""
    log("=" * 60)
    log("Processing Smoove results...")

    excel_dir = os.path.join(smoove_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    # 1. sv_summary.tsvをExcelに変換
    summary_tsv = os.path.join(smoove_dir, "sv_summary.tsv")
    if os.path.exists(summary_tsv):
        excel_path = os.path.join(excel_dir, "smoove_sv_summary.xlsx")
        tsv_to_excel(summary_tsv, excel_path, "Smoove_Summary")

    # 2. VCFファイルを検索
    vcf_found = False
    for search_dir in [os.path.join(smoove_dir, "genotyped"),
                       os.path.join(smoove_dir, "results"),
                       smoove_dir]:
        if not os.path.isdir(search_dir):
            continue
        for root, dirs, files in os.walk(search_dir):
            for f in files:
                if f.endswith('.vcf.gz') and ('smoove' in f.lower() or 'genotyped' in f.lower()):
                    vcf_path = os.path.join(root, f)
                    sample = f.replace('.vcf.gz', '').replace('-smoove.genotyped', '').replace('.genotyped', '')

                    df = vcf_to_dataframe(vcf_path)
                    if df is not None and len(df) > 0:
                        df['Sample'] = sample
                        excel_path = os.path.join(excel_dir, f"{sample}_smoove.xlsx")
                        df.to_excel(excel_path, index=False, sheet_name='Smoove_SV')
                        log(f"Created: {excel_path} ({len(df)} SVs)")
                        vcf_found = True

                    # AnnotSV実行
                    annotated_dir = os.path.join(smoove_dir, "annotated")
                    os.makedirs(annotated_dir, exist_ok=True)

                    annotsv_result = run_annotsv(vcf_path, annotated_dir, f"{sample}_smoove_annotsv")
                    if annotsv_result and os.path.exists(annotsv_result):
                        excel_annotsv = os.path.join(excel_dir, f"{sample}_smoove_annotsv.xlsx")
                        tsv_to_excel(annotsv_result, excel_annotsv, "Smoove_AnnotSV")

    if not vcf_found:
        log("No Smoove VCF files found", "WARN")

    log("Smoove processing completed")

#===============================================================================
# SURVIVOR Excel出力
#===============================================================================
def process_survivor(survivor_dir):
    """SURVIVOR結果をExcel出力 + AnnotSV"""
    log("=" * 60)
    log("Processing SURVIVOR results...")

    excel_dir = os.path.join(survivor_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    results_dir = os.path.join(survivor_dir, "results")
    if not os.path.isdir(results_dir):
        log("SURVIVOR results directory not found", "WARN")
        return

    # merged VCFを処理
    for vcf_file in os.listdir(results_dir):
        if vcf_file.endswith('.vcf.gz') and 'merged' in vcf_file:
            vcf_path = os.path.join(results_dir, vcf_file)
            sample = vcf_file.replace('_merged.vcf.gz', '').replace('.vcf.gz', '')

            df = vcf_to_dataframe(vcf_path)
            if df is not None and len(df) > 0:
                df['Sample'] = sample
                excel_path = os.path.join(excel_dir, f"{sample}_survivor_merged.xlsx")
                df.to_excel(excel_path, index=False, sheet_name='SURVIVOR_Merged')
                log(f"Created: {excel_path} ({len(df)} SVs)")

            # AnnotSV実行
            annotated_dir = os.path.join(results_dir, "annotated")
            os.makedirs(annotated_dir, exist_ok=True)

            annotsv_result = run_annotsv(vcf_path, annotated_dir, f"{sample}_survivor_annotsv")
            if annotsv_result and os.path.exists(annotsv_result):
                excel_annotsv = os.path.join(excel_dir, f"{sample}_survivor_annotsv.xlsx")
                tsv_to_excel(annotsv_result, excel_annotsv, "SURVIVOR_AnnotSV")

    # 既存annotated結果をExcelに
    annotated_dir = os.path.join(results_dir, "annotated")
    if os.path.isdir(annotated_dir):
        for tsv_file in os.listdir(annotated_dir):
            if tsv_file.endswith('.tsv'):
                tsv_path = os.path.join(annotated_dir, tsv_file)
                excel_path = os.path.join(excel_dir, tsv_file.replace('.tsv', '.xlsx'))
                if not os.path.exists(excel_path):
                    tsv_to_excel(tsv_path, excel_path, "SURVIVOR_Annotated")

    log("SURVIVOR processing completed")

#===============================================================================
# gCNV Excel出力
#===============================================================================
def process_gcnv(gcnv_dir):
    """gCNV結果をExcel出力 + AnnotSV"""
    log("=" * 60)
    log("Processing gCNV results...")

    excel_dir = os.path.join(gcnv_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    # segmentsディレクトリを処理
    segments_dir = os.path.join(gcnv_dir, "segments")
    unannotated_dir = os.path.join(segments_dir, "unannotated")
    annotated_dir = os.path.join(segments_dir, "annotated")

    # 1. unannotatedのVCFをExcelに変換 + AnnotSV
    if os.path.isdir(unannotated_dir):
        for vcf_file in os.listdir(unannotated_dir):
            if vcf_file.endswith('.vcf.gz') or vcf_file.endswith('.vcf'):
                vcf_path = os.path.join(unannotated_dir, vcf_file)
                sample = vcf_file.replace('.vcf.gz', '').replace('.vcf', '').replace('.segments', '')

                # CNV情報を抽出
                df = vcf_to_dataframe(vcf_path)
                if df is not None and len(df) > 0:
                    df['Sample'] = sample
                    excel_path = os.path.join(excel_dir, f"{sample}_gcnv.xlsx")
                    df.to_excel(excel_path, index=False, sheet_name='gCNV')
                    log(f"Created: {excel_path} ({len(df)} CNVs)")

                # AnnotSV実行
                os.makedirs(annotated_dir, exist_ok=True)
                annotsv_result = run_annotsv(vcf_path, annotated_dir, f"{sample}_gcnv_annotsv")
                if annotsv_result and os.path.exists(annotsv_result):
                    excel_annotsv = os.path.join(excel_dir, f"{sample}_gcnv_annotsv.xlsx")
                    tsv_to_excel(annotsv_result, excel_annotsv, "gCNV_AnnotSV")

    # 2. annotatedディレクトリのTSVをExcelに変換
    if os.path.isdir(annotated_dir):
        for tsv_file in os.listdir(annotated_dir):
            if tsv_file.endswith('.tsv'):
                tsv_path = os.path.join(annotated_dir, tsv_file)
                excel_path = os.path.join(excel_dir, tsv_file.replace('.tsv', '.xlsx'))
                if not os.path.exists(excel_path):
                    tsv_to_excel(tsv_path, excel_path, "gCNV_Annotated")

    # 3. callsディレクトリを処理
    calls_dir = os.path.join(gcnv_dir, "calls")
    if os.path.isdir(calls_dir):
        for call_file in os.listdir(calls_dir):
            if call_file.endswith('.tsv') or call_file.endswith('.seg'):
                call_path = os.path.join(calls_dir, call_file)
                sample = call_file.replace('.tsv', '').replace('.seg', '')
                excel_path = os.path.join(excel_dir, f"{sample}_gcnv_calls.xlsx")
                if not os.path.exists(excel_path):
                    try:
                        df = pd.read_csv(call_path, sep='\t', comment='@')
                        if len(df) > 0:
                            df.to_excel(excel_path, index=False, sheet_name='gCNV_Calls')
                            log(f"Created: {excel_path}")
                    except Exception:
                        pass

    log("gCNV processing completed")

#===============================================================================
# CNVkit Excel出力 (標準形式対応)
#===============================================================================

# 遺伝子アノテーションファイルパス
GENES_BED = "/home/user/NGS/tools/AnnotSV/share/AnnotSV/Annotations_Human/Genes/GRCh38/genes.ENSEMBL.sorted.bed"
GNOMAD_CONSTRAINT = "/home/user/NGS/tools/ensembl-vep/.vep/PluginData/gnomAD/gnomad.v4.1.constraint_metrics.tsv"
OMIM_GENES_FILE = "/home/user/NGS/tools/AnnotSV/share/AnnotSV/Annotations_Human/FtIncludedInSV/OMIM/GRCh38/omim.tsv"

def load_gene_annotations():
    """遺伝子アノテーションをロード"""
    genes_dict = {}  # {chr: [(start, end, gene_name), ...]}

    if not os.path.exists(GENES_BED):
        log(f"Genes BED not found: {GENES_BED}", "WARN")
        return genes_dict

    try:
        with open(GENES_BED, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 5:
                    chrom = parts[0]
                    if not chrom.startswith('chr'):
                        chrom = 'chr' + chrom
                    start = int(parts[1])
                    end = int(parts[2])
                    gene_name = parts[4]

                    if chrom not in genes_dict:
                        genes_dict[chrom] = []
                    genes_dict[chrom].append((start, end, gene_name))
    except Exception as e:
        log(f"Failed to load genes: {e}", "WARN")

    return genes_dict

def load_constraint_scores():
    """gnomAD constraintスコア(pLI, LOEUF)をロード"""
    constraint_dict = {}  # {gene_name: {'pLI': x, 'LOEUF': y}}

    if not os.path.exists(GNOMAD_CONSTRAINT):
        log(f"gnomAD constraint file not found: {GNOMAD_CONSTRAINT}", "WARN")
        return constraint_dict

    try:
        df = pd.read_csv(GNOMAD_CONSTRAINT, sep='\t', low_memory=False)
        for _, row in df.iterrows():
            gene = row.get('gene', '')
            if gene:
                pli = row.get('lof.pLI', row.get('lof_hc_lc.pLI', ''))
                loeuf = row.get('lof.oe_ci.upper', '')
                constraint_dict[gene] = {
                    'pLI': pli if pd.notna(pli) else '',
                    'LOEUF': loeuf if pd.notna(loeuf) else ''
                }
    except Exception as e:
        log(f"Failed to load constraint scores: {e}", "WARN")

    return constraint_dict

def load_omim_genes():
    """OMIM遺伝子リストをロード"""
    omim_genes = set()

    if os.path.exists(OMIM_GENES_FILE):
        try:
            df = pd.read_csv(OMIM_GENES_FILE, sep='\t', low_memory=False, on_bad_lines='skip')
            gene_col = None
            for col in df.columns:
                if 'gene' in col.lower():
                    gene_col = col
                    break
            if gene_col:
                omim_genes = set(df[gene_col].dropna().unique())
        except:
            pass

    # フォールバック: 簡易OMIMリスト
    if not omim_genes:
        # AnnotSVからOMIM遺伝子を探す
        for pattern in ["/home/user/NGS/tools/AnnotSV/share/AnnotSV/Annotations_Human/FtIncludedInSV/OMIM/*/*.tsv"]:
            import glob
            for f in glob.glob(pattern):
                try:
                    df = pd.read_csv(f, sep='\t', low_memory=False, on_bad_lines='skip')
                    for col in df.columns:
                        if 'gene' in col.lower():
                            omim_genes.update(df[col].dropna().unique())
                            break
                except:
                    pass

    return omim_genes

def find_overlapping_genes(chrom, start, end, genes_dict):
    """CNV領域とオーバーラップする遺伝子を検索"""
    overlapping = []

    if chrom not in genes_dict:
        # chrプレフィックスなしで再試行
        chrom_alt = chrom.replace('chr', '') if chrom.startswith('chr') else 'chr' + chrom
        if chrom_alt in genes_dict:
            chrom = chrom_alt
        else:
            return overlapping

    for gene_start, gene_end, gene_name in genes_dict.get(chrom, []):
        # オーバーラップ判定
        if start <= gene_end and end >= gene_start:
            if gene_name not in overlapping:
                overlapping.append(gene_name)

    return overlapping

def create_cnvkit_formatted_excel(cns_path, excel_path, sample_name):
    """CNVkit結果を標準形式のExcelに変換"""
    log(f"Creating formatted CNVkit Excel: {sample_name}")

    try:
        df = pd.read_csv(cns_path, sep='\t')
        if len(df) == 0:
            log(f"Empty CNS file: {cns_path}", "WARN")
            return False

        # アノテーションデータをロード
        genes_dict = load_gene_annotations()
        constraint_dict = load_constraint_scores()
        omim_genes = load_omim_genes()

        # 結果データを構築
        results = []
        for _, row in df.iterrows():
            chrom = str(row.get('chromosome', ''))
            start = int(row.get('start', 0))
            end = int(row.get('end', 0))
            log2 = row.get('log2', 0)
            cn = row.get('cn', 2)
            probes = row.get('probes', row.get('weight', 0))

            # SV_TYPE判定
            if cn > 2:
                sv_type = 'DUP'
                genotype = f'+{cn - 2}'
            elif cn < 2:
                sv_type = 'DEL'
                genotype = f'-{2 - cn}'
            else:
                sv_type = 'NEUTRAL'
                genotype = '0'

            # CNが異常な場合のみ出力
            if cn == 2:
                continue

            # 長さ計算
            sv_length_kb = round((end - start) / 1000, 2)

            # Fold change計算
            fold_change = round(2 ** log2, 3) if pd.notna(log2) else 1.0

            # 遺伝子オーバーラップ検索
            overlapping_genes = find_overlapping_genes(chrom, start, end, genes_dict)
            gene_count = len(overlapping_genes)

            # High pLI遺伝子 (pLI > 0.9)
            high_pli_genes = []
            pli_scores = []
            loeuf_scores = []
            omim_gene_list = []

            for gene in overlapping_genes:
                if gene in constraint_dict:
                    pli = constraint_dict[gene]['pLI']
                    loeuf = constraint_dict[gene]['LOEUF']

                    if pli and str(pli) != '':
                        try:
                            pli_val = float(pli)
                            pli_scores.append(f"{gene}:{pli_val:.4f}")
                            if pli_val > 0.9:
                                high_pli_genes.append(gene)
                        except:
                            pass

                    if loeuf and str(loeuf) != '':
                        try:
                            loeuf_val = float(loeuf)
                            loeuf_scores.append(f"{gene}:{loeuf_val:.4f}")
                        except:
                            pass

                if gene in omim_genes:
                    omim_gene_list.append(gene)

            results.append({
                'CHROM': chrom,
                'START': start,
                'END': end,
                'SV_TYPE': sv_type,
                'SV_LENGTH_KB': sv_length_kb,
                'COPY_NUMBER': cn,
                'FOLD_CHANGE': fold_change,
                'LOG2_RATIO': round(log2, 4) if pd.notna(log2) else '',
                'PROBES': int(probes) if pd.notna(probes) else '',
                'GENOTYPE': genotype,
                'GENE_COUNT': gene_count,
                'GENES': ';'.join(overlapping_genes[:50]) if overlapping_genes else '',  # 最大50遺伝子
                'HIGH_PLI_GENES': ';'.join(high_pli_genes) if high_pli_genes else '',
                'OMIM_GENES': ';'.join(omim_gene_list) if omim_gene_list else '',
                'PLI_SCORES': ';'.join(pli_scores[:20]) if pli_scores else '',
                'LOEUF_SCORES': ';'.join(loeuf_scores[:20]) if loeuf_scores else '',
                'GENES_OVERLAP': ';'.join(overlapping_genes) if overlapping_genes else ''
            })

        if not results:
            log(f"No CNV calls (all CN=2) in: {cns_path}", "WARN")
            return False

        result_df = pd.DataFrame(results)
        result_df.to_excel(excel_path, index=False, sheet_name='CNV_Annotated')
        log(f"Created formatted Excel: {excel_path} ({len(result_df)} CNVs)")
        return True

    except Exception as e:
        log(f"Failed to create formatted Excel: {e}", "ERROR")
        import traceback
        traceback.print_exc()
        return False

def process_cnvkit(cnvkit_dir):
    """CNVkit結果をExcel出力 + AnnotSV + 標準形式"""
    log("=" * 60)
    log("Processing CNVkit results...")

    excel_dir = os.path.join(cnvkit_dir, "excel")
    os.makedirs(excel_dir, exist_ok=True)

    # 1. 各種CNVkitファイルを処理
    # .cns (segments), .cnr (ratios), .call.cns, .bintest.cns など
    for root, dirs, files in os.walk(cnvkit_dir):
        # excelディレクトリはスキップ
        if 'excel' in root:
            continue

        for f in files:
            file_path = os.path.join(root, f)
            sample = f.split('.')[0]

            # .call.cns ファイル (標準形式で出力)
            if '.call.cns' in f and f.endswith('.cns'):
                try:
                    # 標準形式の整形Excel出力
                    formatted_excel = os.path.join(excel_dir, f"{sample}.call.annotated.xlsx")
                    if not os.path.exists(formatted_excel):
                        create_cnvkit_formatted_excel(file_path, formatted_excel, sample)
                except Exception as e:
                    log(f"Failed to create formatted Excel for {f}: {e}", "WARN")

            # .cns ファイル (segments) - 通常出力も維持
            elif f.endswith('.cns') and '.call.' not in f and '.bintest.' not in f:
                try:
                    df = pd.read_csv(file_path, sep='\t')
                    if len(df) > 0:
                        excel_path = os.path.join(excel_dir, f"{sample}.segments.xlsx")
                        if not os.path.exists(excel_path):
                            df.to_excel(excel_path, index=False, sheet_name='CNVkit_segments')
                            log(f"Created: {excel_path} ({len(df)} rows)")

                        # AnnotSV実行 (BED形式に変換)
                        if 'chromosome' in df.columns:
                            annotated_dir = os.path.join(cnvkit_dir, "annotated")
                            os.makedirs(annotated_dir, exist_ok=True)

                            # CNSをBEDに変換
                            bed_path = os.path.join(annotated_dir, f"{sample}.segments.bed")
                            bed_df = df[['chromosome', 'start', 'end']].copy()
                            if 'cn' in df.columns:
                                bed_df['cn'] = df['cn']
                                bed_df['svtype'] = df['cn'].apply(lambda x: 'DUP' if x > 2 else ('DEL' if x < 2 else 'NEUTRAL'))
                            else:
                                bed_df['cn'] = 2
                                bed_df['svtype'] = 'NEUTRAL'
                            bed_df.to_csv(bed_path, sep='\t', header=False, index=False)

                            annotsv_result = run_annotsv(bed_path, annotated_dir, f"{sample}_segments_annotsv")
                            if annotsv_result and os.path.exists(annotsv_result):
                                excel_annotsv = os.path.join(excel_dir, f"{sample}.segments.annotated.xlsx")
                                tsv_to_excel(annotsv_result, excel_annotsv, "CNVkit_AnnotSV")
                except Exception as e:
                    log(f"Failed to process {f}: {e}", "WARN")

            # .cnr ファイル (ratios)
            elif f.endswith('.cnr'):
                try:
                    df = pd.read_csv(file_path, sep='\t')
                    if len(df) > 0:
                        excel_path = os.path.join(excel_dir, f"{sample}.ratios.xlsx")
                        if not os.path.exists(excel_path):
                            df.to_excel(excel_path, index=False, sheet_name='CNVkit_ratios')
                            log(f"Created: {excel_path} ({len(df)} rows)")
                except Exception as e:
                    log(f"Failed to process {f}: {e}", "WARN")

            # .bintest.cns ファイル
            elif f.endswith('.bintest.cns'):
                try:
                    df = pd.read_csv(file_path, sep='\t')
                    if len(df) > 0:
                        excel_path = os.path.join(excel_dir, f"{sample}.bintest.xlsx")
                        if not os.path.exists(excel_path):
                            df.to_excel(excel_path, index=False, sheet_name='CNVkit_bintest')
                            log(f"Created: {excel_path} ({len(df)} rows)")
                except Exception as e:
                    log(f"Failed to process {f}: {e}", "WARN")

    # 2. 既存annotated TSVをExcelに変換
    annotated_dir = os.path.join(cnvkit_dir, "annotated")
    if os.path.isdir(annotated_dir):
        for tsv_file in os.listdir(annotated_dir):
            if tsv_file.endswith('.tsv'):
                tsv_path = os.path.join(annotated_dir, tsv_file)
                excel_path = os.path.join(excel_dir, tsv_file.replace('.tsv', '.xlsx'))
                if not os.path.exists(excel_path):
                    tsv_to_excel(tsv_path, excel_path, "CNVkit_Annotated")

    log("CNVkit processing completed")

#===============================================================================
# メイン処理
#===============================================================================
def main(results_dir):
    """メイン処理"""
    log("=" * 60)
    log(f"SV/CNV Excel Report Generator")
    log(f"Results directory: {results_dir}")
    log("=" * 60)

    if not os.path.isdir(results_dir):
        log(f"Results directory not found: {results_dir}", "ERROR")
        sys.exit(1)

    # 各ツールのディレクトリを処理
    tools = {
        'manta': process_manta,
        'delly': process_delly,
        'smoove': process_smoove,
        'survivor': process_survivor,
        'gcnv': process_gcnv,
        'cnvkit': process_cnvkit,
    }

    for tool_name, process_func in tools.items():
        tool_dir = os.path.join(results_dir, tool_name)
        if os.path.isdir(tool_dir):
            try:
                process_func(tool_dir)
            except Exception as e:
                log(f"{tool_name} processing failed: {e}", "ERROR")
                import traceback
                traceback.print_exc()
        else:
            log(f"{tool_name} directory not found, skipping", "WARN")

    log("=" * 60)
    log("All SV/CNV processing completed")
    log("=" * 60)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python generate_sv_excel_reports.py <results_dir>")
        print("Example: python generate_sv_excel_reports.py /path/to/results/SAMPLE")
        sys.exit(1)

    main(sys.argv[1])
