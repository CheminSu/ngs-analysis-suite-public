#!/bin/bash
###############################################################################
# run_smoove.sh
# Smoove (Lumpy wrapper) SV検出スクリプト
#
# Smooveは高速なSV検出ツール (Lumpyのラッパー)
# 対応SVタイプ:
#   - DEL (Deletion)
#   - DUP (Duplication)
#   - INV (Inversion)
#   - BND (Breakend/Translocation)
#
# 使い方:
#   ./run_smoove.sh <サンプル名> <BAMファイル> <リファレンス> [オプション]
#
# オプション:
#   --exclude <bed>     除外領域 (optional)
#   --threads <INT>     スレッド数 (デフォルト: 4)
#
# 出力:
#   - SV VCF
#   - SVサマリー (TSV)
#
###############################################################################

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"

###############################################################################
# パラメータ解析
###############################################################################

SAMPLE=""
BAM_FILE=""
REFERENCE=""
EXCLUDE_BED=""
THREADS=4

# 位置引数
if [ $# -ge 1 ]; then
    SAMPLE="$1"
    shift
fi

if [ $# -ge 1 ]; then
    BAM_FILE="$1"
    shift
fi

if [ $# -ge 1 ]; then
    REFERENCE="$1"
    shift
fi

# オプション引数
while [[ $# -gt 0 ]]; do
    case $1 in
        --exclude)
            EXCLUDE_BED="$2"
            shift 2
            ;;
        --threads)
            THREADS="$2"
            shift 2
            ;;
        *)
            echo "不明なオプション: $1"
            exit 1
            ;;
    esac
done

# 必須パラメータチェック
if [ -z "$SAMPLE" ] || [ -z "$BAM_FILE" ] || [ -z "$REFERENCE" ]; then
    echo "使い方: $0 <サンプル名> <BAMファイル> <リファレンス> [オプション]"
    echo ""
    echo "オプション:"
    echo "  --exclude <bed>"
    echo "  --threads <INT>"
    exit 1
fi

if [ ! -f "$BAM_FILE" ]; then
    echo "エラー: BAMファイルが見つかりません: $BAM_FILE"
    exit 1
fi

if [ ! -f "$REFERENCE" ]; then
    echo "エラー: リファレンスゲノムが見つかりません: $REFERENCE"
    exit 1
fi

# 出力ディレクトリ
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/sv/smoove"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_smoove.log"

echo "========================================================================" | tee "$LOG_FILE"
echo "Smoove SV検出: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "リファレンス: ${REFERENCE}" | tee -a "$LOG_FILE"
if [ -n "$EXCLUDE_BED" ]; then
    echo "除外領域: ${EXCLUDE_BED}" | tee -a "$LOG_FILE"
fi
echo "スレッド数: ${THREADS}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# Smoove環境をアクティベート
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate smoove_env

###############################################################################
# Smoove SV検出
###############################################################################

echo ">>> Smoove SV検出開始" | tee -a "$LOG_FILE"

# Smoove call
CMD="smoove call --outdir ${OUTDIR} --name ${SAMPLE} --fasta ${REFERENCE} --processes ${THREADS}"

if [ -n "$EXCLUDE_BED" ] && [ -f "$EXCLUDE_BED" ]; then
    CMD="${CMD} --exclude ${EXCLUDE_BED}"
fi

CMD="${CMD} --genotype ${BAM_FILE}"

echo "実行コマンド: ${CMD}" | tee -a "$LOG_FILE"
eval $CMD 2>&1 | tee -a "$LOG_FILE"

# 結果VCF
VCF_OUT="${OUTDIR}/${SAMPLE}-smoove.genotyped.vcf.gz"

if [ ! -f "$VCF_OUT" ]; then
    echo "エラー: Smoove VCFが生成されませんでした" | tee -a "$LOG_FILE"
    conda deactivate
    exit 1
fi

# 結果サマリー
echo "" | tee -a "$LOG_FILE"
echo ">>> SV検出結果" | tee -a "$LOG_FILE"

TOTAL_SV=$(bcftools view -H ${VCF_OUT} | wc -l)
echo "検出されたSV総数: ${TOTAL_SV}個" | tee -a "$LOG_FILE"

# SVタイプ別カウント
echo "" | tee -a "$LOG_FILE"
echo "SVタイプ別:" | tee -a "$LOG_FILE"
bcftools view -H ${VCF_OUT} | \
    awk '{print $8}' | grep -oP 'SVTYPE=[^;]+' | cut -d'=' -f2 | \
    sort | uniq -c | awk '{print "  "$2": "$1}' | tee -a "$LOG_FILE"

###############################################################################
# サマリー生成
###############################################################################

echo "" | tee -a "$LOG_FILE"
echo ">>> SVサマリー生成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_smoove_summary.tsv"

echo -e "SV_Type\tCount\tFile" > "$SUMMARY_FILE"

# SVタイプ別カウントをTSVに出力
bcftools view -H ${VCF_OUT} | \
    awk '{print $8}' | grep -oP 'SVTYPE=[^;]+' | cut -d'=' -f2 | \
    sort | uniq -c | \
    awk -v vcf="${VCF_OUT}" '{print $2"\t"$1"\t"vcf}' >> "$SUMMARY_FILE"

echo -e "Total\t${TOTAL_SV}\t${VCF_OUT}" >> "$SUMMARY_FILE"

echo "サマリー作成完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
column -t "$SUMMARY_FILE" | tee -a "$LOG_FILE"

conda deactivate

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "Smoove SV検出完了: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "次のステップ:" | tee -a "$LOG_FILE"
echo "  1. SV VCFのアノテーション" | tee -a "$LOG_FILE"
echo "  2. サマリー確認: ${SUMMARY_FILE}" | tee -a "$LOG_FILE"
echo "  3. 他ツール(Manta/Delly)との比較" | tee -a "$LOG_FILE"
