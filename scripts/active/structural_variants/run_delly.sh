#!/bin/bash
###############################################################################
# run_delly.sh
# Delly SV検出スクリプト
#
# Dellyは以下のSVタイプを検出:
#   - DEL (Deletion)
#   - DUP (Duplication)
#   - INV (Inversion)
#   - TRA (Translocation)
#   - INS (Insertion)
#
# 使い方:
#   ./run_delly.sh <サンプル名> <BAMファイル> <リファレンス> [オプション]
#
# オプション:
#   --sv-type [DEL|DUP|INV|TRA|INS|ALL]  検出するSVタイプ (デフォルト: ALL)
#   --exclude <bed>                       除外領域 (optional)
#   --threads <INT>                       スレッド数 (デフォルト: 4)
#
# 出力:
#   - SV VCF (各タイプごと)
#   - 統合VCF (ALLの場合)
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
SV_TYPE="ALL"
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
        --sv-type)
            SV_TYPE="$2"
            shift 2
            ;;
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
    echo "  --sv-type [DEL|DUP|INV|TRA|INS|ALL]"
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
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/sv/delly"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_delly.log"

echo "========================================================================" | tee "$LOG_FILE"
echo "Delly SV検出: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "リファレンス: ${REFERENCE}" | tee -a "$LOG_FILE"
echo "SVタイプ: ${SV_TYPE}" | tee -a "$LOG_FILE"
if [ -n "$EXCLUDE_BED" ]; then
    echo "除外領域: ${EXCLUDE_BED}" | tee -a "$LOG_FILE"
fi
echo "スレッド数: ${THREADS}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# Delly環境をアクティベート
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate delly_env

###############################################################################
# Delly SV検出
###############################################################################

SV_TYPES=()
if [ "$SV_TYPE" = "ALL" ]; then
    SV_TYPES=(DEL DUP INV TRA INS)
else
    SV_TYPES=($SV_TYPE)
fi

echo ">>> Delly SV検出開始" | tee -a "$LOG_FILE"

for TYPE in "${SV_TYPES[@]}"; do
    echo "" | tee -a "$LOG_FILE"
    echo ">>> ${TYPE} 検出中..." | tee -a "$LOG_FILE"

    BCF_OUT="${OUTDIR}/${SAMPLE}.${TYPE}.bcf"
    VCF_OUT="${OUTDIR}/${SAMPLE}.${TYPE}.vcf.gz"

    # Dellyコール
    CMD="delly call -t ${TYPE} -g ${REFERENCE} -o ${BCF_OUT}"

    if [ -n "$EXCLUDE_BED" ] && [ -f "$EXCLUDE_BED" ]; then
        CMD="${CMD} -x ${EXCLUDE_BED}"
    fi

    CMD="${CMD} ${BAM_FILE}"

    echo "  実行コマンド: ${CMD}" | tee -a "$LOG_FILE"
    eval $CMD 2>&1 | tee -a "$LOG_FILE"

    # BCF -> VCF変換
    echo "  BCF -> VCF変換中..." | tee -a "$LOG_FILE"
    bcftools view ${BCF_OUT} | bgzip -c > ${VCF_OUT}
    tabix -p vcf ${VCF_OUT}

    # 結果サマリー
    SV_COUNT=$(bcftools view -H ${VCF_OUT} | wc -l)
    echo "  検出された${TYPE}: ${SV_COUNT}個" | tee -a "$LOG_FILE"
done

###############################################################################
# 統合VCF作成 (ALLの場合)
###############################################################################

if [ "$SV_TYPE" = "ALL" ]; then
    echo "" | tee -a "$LOG_FILE"
    echo ">>> 統合VCF作成中..." | tee -a "$LOG_FILE"

    MERGED_VCF="${OUTDIR}/${SAMPLE}.merged.vcf.gz"

    # 各タイプのVCFをマージ
    VCF_LIST=()
    for TYPE in "${SV_TYPES[@]}"; do
        VCF_LIST+=("${OUTDIR}/${SAMPLE}.${TYPE}.vcf.gz")
    done

    bcftools concat -a -Oz -o ${MERGED_VCF} "${VCF_LIST[@]}" 2>&1 | tee -a "$LOG_FILE"
    tabix -p vcf ${MERGED_VCF}

    TOTAL_SV=$(bcftools view -H ${MERGED_VCF} | wc -l)
    echo "  統合VCF作成完了: ${TOTAL_SV}個のSV" | tee -a "$LOG_FILE"
fi

###############################################################################
# サマリー生成
###############################################################################

echo "" | tee -a "$LOG_FILE"
echo ">>> SVサマリー生成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_delly_summary.tsv"

echo -e "SV_Type\tCount\tFile" > "$SUMMARY_FILE"

for TYPE in "${SV_TYPES[@]}"; do
    VCF_FILE="${OUTDIR}/${SAMPLE}.${TYPE}.vcf.gz"
    if [ -f "$VCF_FILE" ]; then
        COUNT=$(bcftools view -H "$VCF_FILE" | wc -l)
        echo -e "${TYPE}\t${COUNT}\t${VCF_FILE}" >> "$SUMMARY_FILE"
    fi
done

if [ "$SV_TYPE" = "ALL" ] && [ -f "${OUTDIR}/${SAMPLE}.merged.vcf.gz" ]; then
    TOTAL=$(bcftools view -H "${OUTDIR}/${SAMPLE}.merged.vcf.gz" | wc -l)
    echo -e "Total\t${TOTAL}\t${OUTDIR}/${SAMPLE}.merged.vcf.gz" >> "$SUMMARY_FILE"
fi

echo "  サマリー作成完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
column -t "$SUMMARY_FILE" | tee -a "$LOG_FILE"

conda deactivate

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "Delly SV検出完了: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "次のステップ:" | tee -a "$LOG_FILE"
echo "  1. SV VCFのアノテーション" | tee -a "$LOG_FILE"
echo "  2. サマリー確認: ${SUMMARY_FILE}" | tee -a "$LOG_FILE"
