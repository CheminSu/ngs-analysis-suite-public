#!/bin/bash
###############################################################################
# ClinCNV解析 - Singleton (WGS/WES)
# 単一サンプルのGermline CNV検出
###############################################################################

set -eo pipefail

# 引数パース
usage() {
    echo "Usage: $0 [options]"
    echo ""
    echo "Options:"
    echo "  -b, --bam FILE       解析対象BAMファイル (必須)"
    echo "  -o, --output DIR     出力ディレクトリ (必須)"
    echo "  -t, --bed FILE       Target BEDファイル (WESモード、オプション)"
    echo "  -c, --control DIR    コントロールカバレッジディレクトリ (オプション)"
    echo "  -n, --threads NUM    スレッド数 (デフォルト: 4)"
    echo "  -w, --window SIZE    ウィンドウサイズ (デフォルト: 100000 for WGS)"
    echo "  -h, --help           このヘルプを表示"
    exit 1
}

# デフォルト値
THREADS=4
WINDOW_SIZE=100000
TARGET_BED=""
CONTROL_DIR=""
BAM_FILE=""
OUTPUT_DIR=""

# 引数パース
while [[ $# -gt 0 ]]; do
    case $1 in
        -b|--bam)
            BAM_FILE="$2"
            shift 2
            ;;
        -o|--output)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -t|--bed)
            TARGET_BED="$2"
            shift 2
            ;;
        -c|--control)
            CONTROL_DIR="$2"
            shift 2
            ;;
        -n|--threads)
            THREADS="$2"
            shift 2
            ;;
        -w|--window)
            WINDOW_SIZE="$2"
            shift 2
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown option: $1"
            usage
            ;;
    esac
done

# 必須パラメータチェック
if [ -z "${BAM_FILE}" ] || [ -z "${OUTPUT_DIR}" ]; then
    echo "Error: --bam and --output are required"
    usage
fi

# 設定
source ~/miniconda3/etc/profile.d/conda.sh
conda activate clincnv_r36

NGS_ROOT="/home/user/NGS"
REFERENCE="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
CLINCNV_DIR="${NGS_ROOT}/tools/clincnv"

# サンプル名を取得
SAMPLE_NAME=$(basename "${BAM_FILE}" .bam)

echo "========================================================================"
echo "ClinCNV解析 - Singleton Mode"
echo "========================================================================"
echo "開始時刻: $(date)"
echo "サンプル: ${SAMPLE_NAME}"
echo "BAMファイル: ${BAM_FILE}"
echo "出力ディレクトリ: ${OUTPUT_DIR}"
echo "スレッド数: ${THREADS}"
if [ -n "${TARGET_BED}" ]; then
    echo "モード: WES (Target BED: ${TARGET_BED})"
else
    echo "モード: WGS (ウィンドウサイズ: ${WINDOW_SIZE}bp)"
fi
echo ""

mkdir -p "${OUTPUT_DIR}"

# Step 1: BEDファイル準備
echo "[Step 1] BEDファイル準備"

if [ -n "${TARGET_BED}" ]; then
    # WESモード: 提供されたBEDを使用
    BED_FILE="${OUTPUT_DIR}/targets.bed"
    if [ ! -f "${BED_FILE}" ]; then
        echo "  Target BEDファイルをClinCNV形式に変換中..."
        awk 'BEGIN{OFS="\t"} {
            if ($1 !~ /^#/) {
                # GC含量は0.5で仮定（後で計算可能）
                gc = ($4 != "") ? $4 : 0.5
                name = ($5 != "") ? $5 : "region_"NR
                print $1, $2, $3, gc, name
            }
        }' "${TARGET_BED}" > "${BED_FILE}"
        echo "  ✓ 完了"
    else
        echo "  BEDファイルは既に存在します"
    fi
else
    # WGSモード: ゲノム全体をウィンドウで分割
    BED_FILE="${OUTPUT_DIR}/genome_windows.bed"
    if [ ! -f "${BED_FILE}" ]; then
        echo "  ${WINDOW_SIZE}bp ウィンドウBEDファイル作成中..."
        if command -v bedtools &> /dev/null; then
            bedtools makewindows -g "${REFERENCE}.fai" -w "${WINDOW_SIZE}" | \
                awk 'BEGIN{OFS="\t"} {
                    print $1, $2, $3, "0.5", "region_"NR
                }' > "${BED_FILE}"
        else
            # bedtoolsがない場合、awkで作成
            awk -v w="${WINDOW_SIZE}" 'BEGIN{OFS="\t"} {
                for(i=0; i<$2; i+=w) {
                    end = i+w
                    if(end > $2) end = $2
                    print $1, i, end, "0.5", "region_"NR"_"i
                }
            }' "${REFERENCE}.fai" > "${BED_FILE}"
        fi
        echo "  ✓ 完了"
    else
        echo "  BEDファイルは既に存在します"
    fi
fi

REGIONS=$(wc -l < "${BED_FILE}")
echo "  解析領域数: ${REGIONS}"
echo ""

# Step 2: カバレッジ計算
echo "[Step 2] カバレッジ計算"

SAMPLE_COV="${OUTPUT_DIR}/${SAMPLE_NAME}.cov"
if [ ! -f "${SAMPLE_COV}" ]; then
    if command -v mosdepth &> /dev/null; then
        # mosdepthを使用（高速）
        echo "  mosdepthでカバレッジ計算中..."
        MOSDEPTH_PREFIX="${OUTPUT_DIR}/${SAMPLE_NAME}"
        mosdepth -t "${THREADS}" -b "${BED_FILE}" "${MOSDEPTH_PREFIX}" "${BAM_FILE}"

        # ClinCNV形式に変換
        zcat "${MOSDEPTH_PREFIX}.regions.bed.gz" | \
            awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $5}' > "${SAMPLE_COV}"
        echo "  ✓ 完了"
    else
        # bedtools coverageを使用
        echo "  bedtoolsでカバレッジ計算中..."
        bedtools coverage -a "${BED_FILE}" -b "${BAM_FILE}" -mean > "${SAMPLE_COV}.tmp"
        awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $6}' "${SAMPLE_COV}.tmp" > "${SAMPLE_COV}"
        rm -f "${SAMPLE_COV}.tmp"
        echo "  ✓ 完了"
    fi
else
    echo "  カバレッジファイルは既に存在します"
fi

echo ""

# Step 3: ClinCNV用テーブル作成
echo "[Step 3] ClinCNV用カバレッジテーブル作成"

# Singletonモードでは、サンプル自身を「Tumor」として扱い、
# コントロールがある場合はそれを「Normal」として使用
SAMPLE_TABLE="${OUTPUT_DIR}/sample_coverage.tsv"

echo -e "CHR\tSTART\tEND\t${SAMPLE_NAME}" > "${SAMPLE_TABLE}"
cat "${SAMPLE_COV}" >> "${SAMPLE_TABLE}"
echo "  ✓ サンプルテーブル作成完了"

# コントロールテーブル作成
NORMAL_TABLE="${OUTPUT_DIR}/normal_coverage.tsv"
if [ -n "${CONTROL_DIR}" ] && [ -d "${CONTROL_DIR}" ]; then
    echo "  コントロールディレクトリからNormalテーブル作成中..."

    # 最初のファイルからヘッダー作成
    first_file=$(ls "${CONTROL_DIR}"/*.cov 2>/dev/null | head -1)
    if [ -n "${first_file}" ]; then
        # ヘッダー行作成
        header="CHR\tSTART\tEND"
        for cov_file in "${CONTROL_DIR}"/*.cov; do
            cov_name=$(basename "${cov_file}" .cov)
            header="${header}\t${cov_name}"
        done
        echo -e "${header}" > "${NORMAL_TABLE}"

        # データ結合
        paste <(awk 'BEGIN{OFS="\t"} {print $1, $2, $3}' "${first_file}") \
              <(for f in "${CONTROL_DIR}"/*.cov; do awk '{print $4}' "$f"; done | paste -) \
              >> "${NORMAL_TABLE}"

        echo "  ✓ コントロールテーブル作成完了"
    else
        echo "  警告: コントロールディレクトリにcovファイルがありません"
        CONTROL_DIR=""
    fi
else
    # コントロールなしの場合、サンプル自身をNormalとしても使用
    echo "  コントロールなし: サンプル自身をNormalとして使用"
    cp "${SAMPLE_TABLE}" "${NORMAL_TABLE}"
fi

echo ""

# Step 4: ClinCNV実行
echo "[Step 4] ClinCNV実行"

cd "${OUTPUT_DIR}"

# 結果ディレクトリ
RESULTS_DIR="${OUTPUT_DIR}/results"
mkdir -p "${RESULTS_DIR}"

# ClinCNV実行（Singletonモード）
if [ -n "${CONTROL_DIR}" ]; then
    # コントロールありの場合
    Rscript "${CLINCNV_DIR}/clinCNV.R" \
        --normal "${NORMAL_TABLE}" \
        --tumor "${SAMPLE_TABLE}" \
        --bed "${BED_FILE}" \
        --out "${RESULTS_DIR}/" \
        --colNum 4 \
        --scoreG 20 \
        --lengthG 2 \
        --maxNumGermCNVs 10000 \
        --numberOfThreads "${THREADS}" \
        --folderWithScript "${CLINCNV_DIR}" \
        --hg38
else
    # コントロールなしの場合（Germline onlyモード）
    Rscript "${CLINCNV_DIR}/clinCNV.R" \
        --normal "${SAMPLE_TABLE}" \
        --bed "${BED_FILE}" \
        --out "${RESULTS_DIR}/" \
        --colNum 4 \
        --scoreG 20 \
        --lengthG 2 \
        --maxNumGermCNVs 10000 \
        --numberOfThreads "${THREADS}" \
        --folderWithScript "${CLINCNV_DIR}" \
        --hg38
fi

if [ $? -eq 0 ]; then
    echo ""
    echo "========================================================================"
    echo "ClinCNV Singleton解析完了"
    echo "========================================================================"
    echo "終了時刻: $(date)"
    echo ""
    echo "結果ファイル:"
    ls -lh "${RESULTS_DIR}/" 2>/dev/null || echo "  結果ディレクトリが作成されませんでした"
else
    echo ""
    echo "========================================================================"
    echo "ClinCNV解析でエラーが発生しました"
    echo "========================================================================"
    exit 1
fi
