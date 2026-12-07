#!/bin/bash
set -euo pipefail

# VEPにOMIMとLOEUFを同時に追加するスクリプト
#
# 使用方法:
#   ./run_vep_with_omim_loeuf.sh <input_vcf> <output_prefix> [options]
#
# 引数:
#   input_vcf      入力VCFファイル (gzip圧縮可)
#   output_prefix  出力ファイル名のプレフィックス
#
# オプション:
#   --tsv-omim     OMIM TSV形式を使用（VEP実行後に後処理で追加）
#   --no-loeuf     LOEUFを追加しない
#   --no-omim      OMIMを追加しない

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"
USE_TSV_OMIM=false
USE_LOEUF=true
USE_OMIM=true

# オプションの解析
shift 2
while [[ $# -gt 0 ]]; do
    case $1 in
        --tsv-omim)
            USE_TSV_OMIM=true
            shift
            ;;
        --no-loeuf)
            USE_LOEUF=false
            shift
            ;;
        --no-omim)
            USE_OMIM=false
            shift
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done

BASE_DIR="/home/user/NGS"
VEP_CACHE="$HOME/.vep"
REFERENCE="${BASE_DIR}/reference.fa"
VEP_BIN="${BASE_DIR}/tools/ensembl-vep/vep"

# OMIMデータベース
OMIM_DIR="${BASE_DIR}/work/annotation/OMIM"
OMIM_VCF="${OMIM_DIR}/omim.vcf.gz"
OMIM_TSV="${OMIM_DIR}/omim_gene_disease.txt"

# LOEUFデータベース
GNOMAD_CONSTRAINT="$HOME/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv"

# 出力ファイル
OUTPUT_VCF="${OUTPUT_PREFIX}.vcf"
OUTPUT_VCF_GZ="${OUTPUT_PREFIX}.vcf.gz"
LOG_FILE="${OUTPUT_PREFIX}.vep.log"

echo "=========================================="
echo "VEP Annotation with OMIM and LOEUF"
echo "=========================================="
echo "Date: $(date)"
echo "Input VCF: ${INPUT_VCF}"
echo "Output Prefix: ${OUTPUT_PREFIX}"
echo ""

# 入力ファイルの確認
if [ ! -f "$INPUT_VCF" ]; then
    echo "❌ ERROR: Input VCF not found: ${INPUT_VCF}"
    exit 1
fi

# Conda環境のアクティベート
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate vep_full_env 2>/dev/null || conda activate vep_clean 2>/dev/null || true
fi

# プラグインとカスタムデータの構築
PLUGINS=""
CUSTOM_ARGS=""

# LOEUFプラグインの追加
if [ "$USE_LOEUF" = true ]; then
    if [ -f "$GNOMAD_CONSTRAINT" ]; then
        PLUGINS="$PLUGINS --plugin LOEUF,file=${GNOMAD_CONSTRAINT}"
        echo "✓ LOEUFプラグインを追加"
    else
        echo "⚠ LOEUFデータベースが見つかりません: ${GNOMAD_CONSTRAINT}"
        echo "  先に以下を実行してください:"
        echo "    bash ${BASE_DIR}/scripts/download_vep_plugin_data.sh"
        USE_LOEUF=false
    fi
fi

# OMIMカスタムデータの追加
if [ "$USE_OMIM" = true ]; then
    if [ "$USE_TSV_OMIM" = false ] && [ -f "$OMIM_VCF" ]; then
        CUSTOM_ARGS="$CUSTOM_ARGS --custom ${OMIM_VCF},OMIM,vcf,exact,0"
        echo "✓ OMIM VCFデータベースを追加"
    elif [ "$USE_TSV_OMIM" = true ] && [ -f "$OMIM_TSV" ]; then
        echo "✓ OMIM TSVデータベースを使用（VEP実行後に後処理で追加）"
    elif [ -f "$OMIM_TSV" ]; then
        echo "⚠ OMIM VCFが見つかりません。TSV形式を使用します（VEP実行後に後処理で追加）"
        USE_TSV_OMIM=true
    else
        echo "⚠ OMIMデータベースが見つかりません"
        echo "  先に以下を実行してください:"
        echo "    bash ${BASE_DIR}/scripts/setup_omim_database.sh"
        USE_OMIM=false
    fi
fi

echo ""
echo "Starting VEP annotation..."
echo ""

START_TIME=$(date +%s)

# VEPコマンドの構築
VEP_CMD=(
    "$VEP_BIN"
    "--input_file" "$INPUT_VCF"
    "--output_file" "$OUTPUT_VCF"
    "--vcf"
    "--compress_output" "bgzip"
    "--force_overwrite"
    "--cache" "--offline"
    "--assembly" "GRCh38"
    "--species" "homo_sapiens"
    "--dir_cache" "$VEP_CACHE"
    "--dir_plugins" "$HOME/.vep/Plugins"
    "--fasta" "$REFERENCE"
    "--everything"
    "--fork" "8"
    "--buffer_size" "5000"
)

# プラグインを追加
if [ -n "$PLUGINS" ]; then
    # PLUGINS文字列を配列に分割
    IFS=' ' read -ra PLUGIN_ARGS <<< "$PLUGINS"
    VEP_CMD+=("${PLUGIN_ARGS[@]}")
fi

# カスタムデータを追加
if [ -n "$CUSTOM_ARGS" ]; then
    IFS=' ' read -ra CUSTOM_ARRAY <<< "$CUSTOM_ARGS"
    VEP_CMD+=("${CUSTOM_ARRAY[@]}")
fi

# VEPコマンドを実行
echo "Running VEP command:" | tee "$LOG_FILE"
echo "${VEP_CMD[@]}" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

if "${VEP_CMD[@]}" 2>&1 | tee -a "$LOG_FILE"; then
    VEP_EXIT_CODE=0
else
    VEP_EXIT_CODE=${PIPESTATUS[0]}
fi

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

if [ $VEP_EXIT_CODE -eq 0 ]; then
    echo ""
    echo "✓ VEP completed successfully in ${ELAPSED} seconds ($((ELAPSED/60)) minutes)"
    
    # 出力ファイルの確認
    if [ -f "${OUTPUT_VCF}.gz" ]; then
        OUTPUT_VCF_GZ="${OUTPUT_VCF}.gz"
        echo "  Creating VCF index..."
        tabix -p vcf -f "$OUTPUT_VCF_GZ" 2>&1 | tee -a "$LOG_FILE"
        
        TOTAL_VARIANTS=$(bcftools view -H "$OUTPUT_VCF_GZ" 2>/dev/null | wc -l)
        FILE_SIZE=$(ls -lh "$OUTPUT_VCF_GZ" | awk '{print $5}')
        
        echo ""
        echo "=========================================="
        echo "Results:"
        echo "=========================================="
        echo "  Total variants: ${TOTAL_VARIANTS}"
        echo "  File size: ${FILE_SIZE}"
        echo "  Output: ${OUTPUT_VCF_GZ}"
        
        # OMIM TSV形式を使用する場合の後処理
        if [ "$USE_OMIM" = true ] && [ "$USE_TSV_OMIM" = true ] && [ -f "$OMIM_TSV" ]; then
            echo ""
            echo "Adding OMIM annotations from TSV database..."
            bash "${BASE_DIR}/scripts/add_omim_to_vep_output.sh" \
                "$OUTPUT_VCF_GZ" \
                "${OUTPUT_PREFIX}_with_omim" 2>&1 | tee -a "$LOG_FILE"
            
            if [ -f "${OUTPUT_PREFIX}_with_omim.vcf.gz" ]; then
                echo "  ✓ OMIM情報が追加されました: ${OUTPUT_PREFIX}_with_omim.vcf.gz"
                OUTPUT_VCF_GZ="${OUTPUT_PREFIX}_with_omim.vcf.gz"
            fi
        fi
        
        echo ""
        echo "=========================================="
        echo "Annotation Summary:"
        echo "=========================================="
        
        # LOEUF情報の確認
        if [ "$USE_LOEUF" = true ]; then
            LOEUF_COUNT=$(bcftools query -f '%INFO/LOEUF\n' "$OUTPUT_VCF_GZ" 2>/dev/null | grep -v "^\.$" | wc -l)
            echo "  LOEUF annotated variants: ${LOEUF_COUNT}"
        fi
        
        # OMIM情報の確認
        if [ "$USE_OMIM" = true ]; then
            OMIM_COUNT=$(bcftools query -f '%INFO/OMIM\n' "$OUTPUT_VCF_GZ" 2>/dev/null | grep -v "^\.$" | wc -l)
            if [ -z "$OMIM_COUNT" ]; then
                OMIM_COUNT=0
            fi
            echo "  OMIM annotated variants: ${OMIM_COUNT}"
        fi
        
        echo ""
        echo "  ✓ Complete!"
    else
        echo "  ❌ Output VCF file not found"
        exit 1
    fi
else
    echo ""
    echo "❌ VEP failed with exit code: $VEP_EXIT_CODE"
    echo "  Check log: ${LOG_FILE}"
    exit $VEP_EXIT_CODE
fi

exit 0


































































