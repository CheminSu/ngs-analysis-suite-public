#!/bin/bash
###############################################################################
# run_integrated_mitochondrial_pipeline.sh
# 統合ミトコンドリア解析パイプライン
#
# 対応解析:
#   1. mtDNA解析（ミトコンドリアゲノム）
#      - Variant calling (点変異、Indel)
#      - Heteroplasmy detection (ヘテロプラスミー)
#      - Copy number estimation
#      - Haplogroup classification
#      - Large deletions/duplications
#      - MITOMAP annotation
#
#   2. 核ゲノムのミトコンドリア関連遺伝子解析
#      - MitoCarta/MitoMiner遺伝子フィルタリング
#      - OXPHOS遺伝子変異
#      - ミトコンドリア病関連遺伝子
#      - 代謝関連遺伝子
#
#   3. 統合解析
#      - mtDNA + 核ゲノムの統合
#      - 病原性変異の優先順位付け
#      - 臨床レポート生成
#
# 使い方:
#   ./run_integrated_mitochondrial_pipeline.sh -b <BAM> -v <VCF> -o <OUTDIR> [OPTIONS]
#
# 必須引数:
#   -b, --bam <file>        BAMファイル (mtDNA解析用)
#   -v, --vcf <file>        VCFファイル (核ゲノム、VEPアノテーション済み)
#   -o, --output <dir>      出力ディレクトリ
#
# オプション:
#   -r, --reference <file>  リファレンスゲノム (デフォルト: hg38)
#   -t, --threads <int>     スレッド数 (デフォルト: 4)
#   -m, --min-af <float>    最小allele frequency (デフォルト: 0.01)
#   --category <str>        遺伝子カテゴリ [all|oxphos|disease|metabolism] (デフォルト: all)
#   --skip-mtdna            mtDNA解析をスキップ
#   --skip-nuclear          核ゲノム解析をスキップ
#
###############################################################################

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"

# デフォルト設定
BAM_FILE=""
VCF_FILE=""
OUTPUT_DIR=""
REFERENCE="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
THREADS=4
MIN_AF=0.01
GENE_CATEGORY="all"
SKIP_MTDNA=false
SKIP_NUCLEAR=false

# ミトコンドリアデータベース
MITO_DB_DIR="${NGS_ROOT}/work/mitochondrial_databases"
MITO_GENE_LIST="${MITO_DB_DIR}/mitochondrial_genes_all.txt"

###############################################################################
# ヘルプメッセージ
###############################################################################
show_help() {
    cat << EOF
統合ミトコンドリア解析パイプライン

使い方:
  $0 -b <BAM> -v <VCF> -o <OUTDIR> [OPTIONS]

必須引数:
  -b, --bam <file>        BAMファイル (mtDNA解析用)
  -v, --vcf <file>        VCFファイル (核ゲノム、VEPアノテーション済み)
  -o, --output <dir>      出力ディレクトリ

オプション:
  -r, --reference <file>  リファレンスゲノム (デフォルト: hg38)
  -t, --threads <int>     スレッド数 (デフォルト: 4)
  -m, --min-af <float>    最小allele frequency (デフォルト: 0.01)
  --category <str>        遺伝子カテゴリ [all|oxphos|disease|metabolism] (デフォルト: all)
  --skip-mtdna            mtDNA解析をスキップ
  --skip-nuclear          核ゲノム解析をスキップ
  -h, --help              このヘルプを表示

例:
  # 統合解析（mtDNA + 核ゲノム）
  $0 -b sample.bam -v sample.vep.vcf.gz -o mito_results

  # mtDNA解析のみ
  $0 -b sample.bam -v sample.vep.vcf.gz -o mito_results --skip-nuclear

  # 核ゲノムのミトコンドリア遺伝子のみ（OXPHOS）
  $0 -b sample.bam -v sample.vep.vcf.gz -o mito_results --skip-mtdna --category oxphos
EOF
}

###############################################################################
# 引数解析
###############################################################################
while [[ $# -gt 0 ]]; do
    case $1 in
        -b|--bam)
            BAM_FILE="$2"
            shift 2
            ;;
        -v|--vcf)
            VCF_FILE="$2"
            shift 2
            ;;
        -o|--output)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -r|--reference)
            REFERENCE="$2"
            shift 2
            ;;
        -t|--threads)
            THREADS="$2"
            shift 2
            ;;
        -m|--min-af)
            MIN_AF="$2"
            shift 2
            ;;
        --category)
            GENE_CATEGORY="$2"
            shift 2
            ;;
        --skip-mtdna)
            SKIP_MTDNA=true
            shift
            ;;
        --skip-nuclear)
            SKIP_NUCLEAR=true
            shift
            ;;
        -h|--help)
            show_help
            exit 0
            ;;
        *)
            echo "エラー: 不明なオプション: $1"
            show_help
            exit 1
            ;;
    esac
done

# 必須パラメータチェック
if [ -z "$OUTPUT_DIR" ]; then
    echo "エラー: 出力ディレクトリを指定してください (-o)"
    show_help
    exit 1
fi

if [ "$SKIP_MTDNA" = false ] && [ -z "$BAM_FILE" ]; then
    echo "エラー: mtDNA解析にはBAMファイルが必要です (-b)"
    show_help
    exit 1
fi

if [ "$SKIP_NUCLEAR" = false ] && [ -z "$VCF_FILE" ]; then
    echo "エラー: 核ゲノム解析にはVCFファイルが必要です (-v)"
    show_help
    exit 1
fi

# 出力ディレクトリ作成
mkdir -p "${OUTPUT_DIR}"

# サンプル名を抽出
if [ -n "$BAM_FILE" ]; then
    SAMPLE=$(basename "$BAM_FILE" | sed 's/\.[^.]*$//')
elif [ -n "$VCF_FILE" ]; then
    SAMPLE=$(basename "$VCF_FILE" | sed 's/\.[^.]*$//')
fi

LOG_FILE="${OUTPUT_DIR}/${SAMPLE}_integrated_mitochondrial.log"

###############################################################################
# パイプライン開始
###############################################################################
echo "========================================================================" | tee "$LOG_FILE"
echo "統合ミトコンドリア解析パイプライン" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "サンプル: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTPUT_DIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# Phase 1: mtDNA解析
###############################################################################
if [ "$SKIP_MTDNA" = false ]; then
    echo "========================================================================" | tee -a "$LOG_FILE"
    echo "Phase 1: mtDNA解析" | tee -a "$LOG_FILE"
    echo "========================================================================" | tee -a "$LOG_FILE"
    echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"

    MTDNA_OUTDIR="${OUTPUT_DIR}/mtdna_analysis"
    mkdir -p "${MTDNA_OUTDIR}"

    # mtDNA解析パイプライン実行
    echo ">>> mtDNA解析パイプライン実行中..." | tee -a "$LOG_FILE"

    bash "${SCRIPT_DIR}/run_mitochondrial_pipeline.sh" \
        -i "$BAM_FILE" \
        -o "$MTDNA_OUTDIR" \
        -r "$REFERENCE" \
        -t "$THREADS" \
        -m "$MIN_AF" 2>&1 | tee -a "$LOG_FILE"

    echo "mtDNA解析完了" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"
fi

###############################################################################
# Phase 2: 核ゲノムのミトコンドリア関連遺伝子解析
###############################################################################
if [ "$SKIP_NUCLEAR" = false ]; then
    echo "========================================================================" | tee -a "$LOG_FILE"
    echo "Phase 2: 核ゲノムのミトコンドリア関連遺伝子解析" | tee -a "$LOG_FILE"
    echo "========================================================================" | tee -a "$LOG_FILE"
    echo "VCFファイル: ${VCF_FILE}" | tee -a "$LOG_FILE"
    echo "遺伝子カテゴリ: ${GENE_CATEGORY}" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"

    NUCLEAR_OUTDIR="${OUTPUT_DIR}/nuclear_mito_genes"
    mkdir -p "${NUCLEAR_OUTDIR}"

    # 遺伝子リストファイルを選択
    case "$GENE_CATEGORY" in
        all)
            GENE_LIST="${MITO_DB_DIR}/mitochondrial_genes_all.txt"
            ;;
        oxphos)
            GENE_LIST="${MITO_DB_DIR}/mitochondrial_genes_oxphos.txt"
            ;;
        disease)
            GENE_LIST="${MITO_DB_DIR}/mitochondrial_genes_disease.txt"
            ;;
        metabolism)
            GENE_LIST="${MITO_DB_DIR}/mitochondrial_genes_metabolism.txt"
            ;;
        *)
            echo "エラー: 不明な遺伝子カテゴリ: ${GENE_CATEGORY}" | tee -a "$LOG_FILE"
            exit 1
            ;;
    esac

    if [ ! -f "$GENE_LIST" ]; then
        echo "エラー: 遺伝子リストが見つかりません: ${GENE_LIST}" | tee -a "$LOG_FILE"
        exit 1
    fi

    echo ">>> ミトコンドリア関連変異フィルタリング中..." | tee -a "$LOG_FILE"

    # VCF/TSVの判定
    if [[ "$VCF_FILE" == *.vcf* ]]; then
        OUTPUT_FILE="${NUCLEAR_OUTDIR}/${SAMPLE}_mito_${GENE_CATEGORY}.vcf.gz"
    else
        OUTPUT_FILE="${NUCLEAR_OUTDIR}/${SAMPLE}_mito_${GENE_CATEGORY}.tsv.gz"
    fi

    python3 "${SCRIPT_DIR}/filter_mitochondrial_variants.py" \
        -i "$VCF_FILE" \
        -o "$OUTPUT_FILE" \
        -g "$GENE_LIST" 2>&1 | tee -a "$LOG_FILE"

    echo "核ゲノム解析完了" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"
fi

###############################################################################
# Phase 3: 統合解析とレポート生成
###############################################################################
echo "========================================================================" | tee -a "$LOG_FILE"
echo "Phase 3: 統合解析とレポート生成" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"

INTEGRATED_OUTDIR="${OUTPUT_DIR}/integrated_results"
mkdir -p "${INTEGRATED_OUTDIR}"

# 統合サマリー作成
SUMMARY_FILE="${INTEGRATED_OUTDIR}/${SAMPLE}_mitochondrial_summary.txt"

echo "# 統合ミトコンドリア解析サマリー" > "$SUMMARY_FILE"
echo "# サンプル: ${SAMPLE}" >> "$SUMMARY_FILE"
echo "# 解析日時: $(date)" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

# mtDNA解析結果
if [ "$SKIP_MTDNA" = false ] && [ -d "${OUTPUT_DIR}/mtdna_analysis" ]; then
    echo "## mtDNA解析結果" >> "$SUMMARY_FILE"
    echo "" >> "$SUMMARY_FILE"

    # mtDNA variant数
    if [ -f "${OUTPUT_DIR}/mtdna_analysis/variants/${SAMPLE}_mtdna.vcf.gz" ]; then
        MTDNA_VARIANTS=$(zgrep -v "^#" "${OUTPUT_DIR}/mtdna_analysis/variants/${SAMPLE}_mtdna.vcf.gz" | wc -l)
        echo "  mtDNA変異数: ${MTDNA_VARIANTS}" >> "$SUMMARY_FILE"
    fi

    # コピー数
    if [ -f "${OUTPUT_DIR}/mtdna_analysis/copy_number/${SAMPLE}_mtdna_copy_number.txt" ]; then
        COPY_NUMBER=$(tail -1 "${OUTPUT_DIR}/mtdna_analysis/copy_number/${SAMPLE}_mtdna_copy_number.txt" | awk '{print $NF}')
        echo "  mtDNAコピー数: ${COPY_NUMBER}" >> "$SUMMARY_FILE"
    fi

    # ハプログループ
    if [ -f "${OUTPUT_DIR}/mtdna_analysis/haplogroup/${SAMPLE}_haplogroup.txt" ]; then
        HAPLOGROUP=$(grep "Haplogroup" "${OUTPUT_DIR}/mtdna_analysis/haplogroup/${SAMPLE}_haplogroup.txt" | awk '{print $2}' | head -1)
        echo "  ハプログループ: ${HAPLOGROUP}" >> "$SUMMARY_FILE"
    fi

    echo "" >> "$SUMMARY_FILE"
fi

# 核ゲノムのミトコンドリア遺伝子解析結果
if [ "$SKIP_NUCLEAR" = false ] && [ -d "${OUTPUT_DIR}/nuclear_mito_genes" ]; then
    echo "## 核ゲノムのミトコンドリア関連遺伝子変異" >> "$SUMMARY_FILE"
    echo "" >> "$SUMMARY_FILE"
    echo "  遺伝子カテゴリ: ${GENE_CATEGORY}" >> "$SUMMARY_FILE"

    # 変異数カウント
    if [ -f "$OUTPUT_FILE" ]; then
        if [[ "$OUTPUT_FILE" == *.gz ]]; then
            NUCLEAR_VARIANTS=$(zgrep -v "^#" "$OUTPUT_FILE" | wc -l)
        else
            NUCLEAR_VARIANTS=$(grep -v "^#" "$OUTPUT_FILE" | wc -l)
        fi
        echo "  変異数: ${NUCLEAR_VARIANTS}" >> "$SUMMARY_FILE"
    fi

    echo "" >> "$SUMMARY_FILE"
fi

# 臨床的に重要な変異の抽出（病原性・おそらく病原性）
echo "## 臨床的に重要な変異" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

if [ "$SKIP_NUCLEAR" = false ] && [ -f "$OUTPUT_FILE" ]; then
    echo "  核ゲノムのミトコンドリア遺伝子:" >> "$SUMMARY_FILE"

    # ClinVar病原性変異を抽出
    if [[ "$OUTPUT_FILE" == *.gz ]]; then
        PATHOGENIC=$(zgrep -i "pathogenic\|likely_pathogenic" "$OUTPUT_FILE" | wc -l) || PATHOGENIC=0
    else
        PATHOGENIC=$(grep -i "pathogenic\|likely_pathogenic" "$OUTPUT_FILE" | wc -l) || PATHOGENIC=0
    fi
    echo "    病原性/おそらく病原性変異: ${PATHOGENIC}" >> "$SUMMARY_FILE"
fi

echo "" >> "$SUMMARY_FILE"
echo "## 出力ファイル" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

if [ "$SKIP_MTDNA" = false ]; then
    echo "  mtDNA解析:" >> "$SUMMARY_FILE"
    echo "    ${OUTPUT_DIR}/mtdna_analysis/" >> "$SUMMARY_FILE"
fi

if [ "$SKIP_NUCLEAR" = false ]; then
    echo "  核ゲノムのミトコンドリア遺伝子:" >> "$SUMMARY_FILE"
    echo "    ${OUTPUT_FILE}" >> "$SUMMARY_FILE"
fi

echo "" >> "$SUMMARY_FILE"

# サマリー表示
echo "" | tee -a "$LOG_FILE"
echo "=== 統合解析サマリー ===" | tee -a "$LOG_FILE"
cat "$SUMMARY_FILE" | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "統合ミトコンドリア解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTPUT_DIR}" | tee -a "$LOG_FILE"
echo "統合サマリー: ${SUMMARY_FILE}" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
