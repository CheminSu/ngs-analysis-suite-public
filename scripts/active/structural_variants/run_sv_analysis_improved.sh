#!/bin/bash
###############################################################################
# run_sv_analysis_improved.sh
# SV（Structural Variant）解析統合スクリプト
#
# 対応ツール:
#   - Manta (Illumina公式、高精度)
#   - Delly (Deletion, Duplication, Inversion, Translocation対応)
#   - Smoove (Lumpy wrapper、高速)
#   - SURVIVOR (複数ツール結果の統合)
#
# 検出可能なSVタイプ:
#   - DEL: Deletion (欠失)
#   - DUP: Duplication (重複)
#   - INV: Inversion (逆位)
#   - INS: Insertion (挿入)
#   - BND: Breakend/Translocation (転座)
#
# 使い方:
#   ./run_sv_analysis_improved.sh <サンプル名> <BAMファイル> [オプション]
#
# オプション:
#   --tool [manta|delly|smoove|all]  使用するツール (デフォルト: manta)
#   --reference <reference.fa>        リファレンスゲノム
#   --min-size <INT>                  最小SVサイズ (デフォルト: 50)
#   --merge                           複数ツール結果をマージ (SURVIVOR使用)
#
# 出力:
#   - SVバリアント (VCF形式)
#   - SVサマリー (TSV)
#   - マージ済みSV (--merge指定時)
#
###############################################################################

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$(dirname "$SCRIPT_DIR")")")"

# 環境設定読み込み
if [ -f "${NGS_ROOT}/scripts/lib/structural_tools_env.sh" ]; then
    source "${NGS_ROOT}/scripts/lib/structural_tools_env.sh"
else
    echo "警告: 環境設定ファイルが見つかりません"
    TOOLS_DIR="${NGS_ROOT}/tools"
fi

###############################################################################
# パラメータ解析
###############################################################################

SAMPLE=""
BAM_FILE=""
TOOL="manta"
REFERENCE=""
MIN_SIZE=50
MERGE=false

# 位置引数
if [ $# -ge 1 ]; then
    SAMPLE="$1"
    shift
fi

if [ $# -ge 1 ]; then
    BAM_FILE="$1"
    shift
fi

# オプション引数
while [[ $# -gt 0 ]]; do
    case $1 in
        --tool)
            TOOL="$2"
            shift 2
            ;;
        --reference)
            REFERENCE="$2"
            shift 2
            ;;
        --min-size)
            MIN_SIZE="$2"
            shift 2
            ;;
        --merge)
            MERGE=true
            shift
            ;;
        *)
            echo "不明なオプション: $1"
            exit 1
            ;;
    esac
done

# 必須パラメータチェック
if [ -z "$SAMPLE" ] || [ -z "$BAM_FILE" ]; then
    echo "使い方: $0 <サンプル名> <BAMファイル> [オプション]"
    echo ""
    echo "オプション:"
    echo "  --tool [manta|delly|smoove|all]"
    echo "  --reference <reference.fa>"
    echo "  --min-size <INT>"
    echo "  --merge    # 複数ツール結果をマージ"
    exit 1
fi

if [ ! -f "$BAM_FILE" ]; then
    echo "エラー: BAMファイルが見つかりません: $BAM_FILE"
    exit 1
fi

# デフォルト設定
if [ -z "$REFERENCE" ]; then
    REFERENCE="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
fi

if [ ! -f "$REFERENCE" ]; then
    echo "エラー: リファレンスゲノムが見つかりません: $REFERENCE"
    exit 1
fi

# BAMインデックス確認
if [ ! -f "${BAM_FILE}.bai" ]; then
    echo "警告: BAMインデックスが見つかりません。作成します..."
    samtools index "$BAM_FILE"
fi

# 出力ディレクトリ
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/sv"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_sv_analysis.log"

echo "========================================================================" | tee "$LOG_FILE"
echo "SV解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "ツール: ${TOOL}" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "リファレンス: ${REFERENCE}" | tee -a "$LOG_FILE"
echo "最小SVサイズ: ${MIN_SIZE} bp" | tee -a "$LOG_FILE"
echo "マージ: ${MERGE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# VCFリスト（マージ用）
VCF_LIST=()

###############################################################################
# Manta解析
###############################################################################
run_manta() {
    echo ">>> Manta SV解析を実行中..." | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate manta_env

    MANTA_OUTDIR="${OUTDIR}/manta"
    MANTA_WORKDIR="${MANTA_OUTDIR}/work"
    mkdir -p "${MANTA_WORKDIR}"

    # Manta設定
    echo "  Manta設定中..." | tee -a "$LOG_FILE"
    configManta.py \
        --bam "$BAM_FILE" \
        --referenceFasta "$REFERENCE" \
        --runDir "${MANTA_WORKDIR}" 2>&1 | tee -a "$LOG_FILE"

    # Manta実行
    echo "  Manta実行中..." | tee -a "$LOG_FILE"
    "${MANTA_WORKDIR}/runWorkflow.py" \
        -j 8 2>&1 | tee -a "$LOG_FILE"

    # 結果コピー
    cp "${MANTA_WORKDIR}/results/variants/diploidSV.vcf.gz" \
        "${MANTA_OUTDIR}/${SAMPLE}.manta.sv.vcf.gz" 2>&1 | tee -a "$LOG_FILE"

    gunzip -c "${MANTA_OUTDIR}/${SAMPLE}.manta.sv.vcf.gz" > \
        "${MANTA_OUTDIR}/${SAMPLE}.manta.sv.vcf" 2>&1 | tee -a "$LOG_FILE"

    VCF_LIST+=("${MANTA_OUTDIR}/${SAMPLE}.manta.sv.vcf")

    echo "  Manta解析完了" | tee -a "$LOG_FILE"
    echo "  出力: ${MANTA_OUTDIR}/${SAMPLE}.manta.sv.vcf.gz" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# Delly解析
###############################################################################
run_delly() {
    echo ">>> Delly SV解析を実行中..." | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate ngs_advanced2

    if ! command -v delly &> /dev/null; then
        echo "  警告: Dellyがインストールされていません。スキップします。" | tee -a "$LOG_FILE"
        conda deactivate
        return
    fi

    DELLY_OUTDIR="${OUTDIR}/delly"
    mkdir -p "${DELLY_OUTDIR}"

    # Delly call (各SVタイプ)
    for SV_TYPE in DEL DUP INV INS BND; do
        echo "  Delly ${SV_TYPE} 検出中..." | tee -a "$LOG_FILE"
        delly call \
            -t "$SV_TYPE" \
            -g "$REFERENCE" \
            -o "${DELLY_OUTDIR}/${SAMPLE}.${SV_TYPE}.bcf" \
            "$BAM_FILE" 2>&1 | tee -a "$LOG_FILE"

        # BCF to VCF
        bcftools view "${DELLY_OUTDIR}/${SAMPLE}.${SV_TYPE}.bcf" > \
            "${DELLY_OUTDIR}/${SAMPLE}.${SV_TYPE}.vcf" 2>&1 | tee -a "$LOG_FILE"
    done

    # 全SVタイプをマージ
    echo "  Delly結果をマージ中..." | tee -a "$LOG_FILE"
    bcftools concat \
        "${DELLY_OUTDIR}/${SAMPLE}.DEL.vcf" \
        "${DELLY_OUTDIR}/${SAMPLE}.DUP.vcf" \
        "${DELLY_OUTDIR}/${SAMPLE}.INV.vcf" \
        "${DELLY_OUTDIR}/${SAMPLE}.INS.vcf" \
        "${DELLY_OUTDIR}/${SAMPLE}.BND.vcf" \
        | bcftools sort -o "${DELLY_OUTDIR}/${SAMPLE}.delly.sv.vcf" 2>&1 | tee -a "$LOG_FILE"

    VCF_LIST+=("${DELLY_OUTDIR}/${SAMPLE}.delly.sv.vcf")

    echo "  Delly解析完了" | tee -a "$LOG_FILE"
    echo "  出力: ${DELLY_OUTDIR}/${SAMPLE}.delly.sv.vcf" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# Smoove解析
###############################################################################
run_smoove() {
    echo ">>> Smoove SV解析を実行中..." | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate ngs_advanced2

    if ! command -v smoove &> /dev/null; then
        echo "  警告: Smooveがインストールされていません。スキップします。" | tee -a "$LOG_FILE"
        conda deactivate
        return
    fi

    SMOOVE_OUTDIR="${OUTDIR}/smoove"
    mkdir -p "${SMOOVE_OUTDIR}"

    # Smoove call
    echo "  Smoove実行中..." | tee -a "$LOG_FILE"
    smoove call \
        --outdir "${SMOOVE_OUTDIR}" \
        --name "${SAMPLE}" \
        --fasta "$REFERENCE" \
        "$BAM_FILE" 2>&1 | tee -a "$LOG_FILE"

    # VCF出力
    cp "${SMOOVE_OUTDIR}/${SAMPLE}-smoove.genotyped.vcf.gz" \
        "${SMOOVE_OUTDIR}/${SAMPLE}.smoove.sv.vcf.gz" 2>&1 | tee -a "$LOG_FILE"

    gunzip -c "${SMOOVE_OUTDIR}/${SAMPLE}.smoove.sv.vcf.gz" > \
        "${SMOOVE_OUTDIR}/${SAMPLE}.smoove.sv.vcf" 2>&1 | tee -a "$LOG_FILE"

    VCF_LIST+=("${SMOOVE_OUTDIR}/${SAMPLE}.smoove.sv.vcf")

    echo "  Smoove解析完了" | tee -a "$LOG_FILE"
    echo "  出力: ${SMOOVE_OUTDIR}/${SAMPLE}.smoove.sv.vcf.gz" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# SURVIVOR統合
###############################################################################
run_survivor_merge() {
    echo ">>> SURVIVOR: 複数ツール結果のマージ" | tee -a "$LOG_FILE"

    if [ ${#VCF_LIST[@]} -lt 2 ]; then
        echo "  警告: マージするVCFが2つ未満です。スキップします。" | tee -a "$LOG_FILE"
        return
    fi

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate ngs_advanced2

    if ! command -v SURVIVOR &> /dev/null; then
        echo "  警告: SURVIVORがインストールされていません。" | tee -a "$LOG_FILE"
        conda deactivate
        return
    fi

    SURVIVOR_OUTDIR="${OUTDIR}/merged"
    mkdir -p "${SURVIVOR_OUTDIR}"

    # VCFリストファイル作成
    VCF_LIST_FILE="${SURVIVOR_OUTDIR}/vcf_list.txt"
    printf '%s\n' "${VCF_LIST[@]}" > "$VCF_LIST_FILE"

    echo "  マージ対象VCF:" | tee -a "$LOG_FILE"
    cat "$VCF_LIST_FILE" | tee -a "$LOG_FILE"

    # SURVIVOR merge
    # パラメータ: max_distance(1000bp), min_support(2), type(1), strand(1), dist(0), min_size(50)
    echo "  SURVIVORマージ実行中..." | tee -a "$LOG_FILE"
    SURVIVOR merge \
        "$VCF_LIST_FILE" \
        1000 \
        2 \
        1 \
        1 \
        0 \
        ${MIN_SIZE} \
        "${SURVIVOR_OUTDIR}/${SAMPLE}.merged.sv.vcf" 2>&1 | tee -a "$LOG_FILE"

    # 統計情報
    echo "  マージ結果統計:" | tee -a "$LOG_FILE"
    grep -v "^#" "${SURVIVOR_OUTDIR}/${SAMPLE}.merged.sv.vcf" | \
        awk '{print $5}' | sort | uniq -c | tee -a "$LOG_FILE"

    echo "  SURVIVOR統合完了" | tee -a "$LOG_FILE"
    echo "  出力: ${SURVIVOR_OUTDIR}/${SAMPLE}.merged.sv.vcf" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# SVサマリー生成
###############################################################################
generate_sv_summary() {
    echo ">>> SVサマリー生成中..." | tee -a "$LOG_FILE"

    SUMMARY_FILE="${OUTDIR}/${SAMPLE}_sv_summary.tsv"

    echo -e "Tool\tSV_Type\tCount" > "$SUMMARY_FILE"

    for vcf in "${VCF_LIST[@]}"; do
        if [ -f "$vcf" ]; then
            tool_name=$(basename "$vcf" | cut -d'.' -f2)

            # SVタイプごとのカウント
            for sv_type in DEL DUP INV INS BND; do
                count=$(grep -v "^#" "$vcf" | grep "SVTYPE=${sv_type}" | wc -l || echo "0")
                echo -e "${tool_name}\t${sv_type}\t${count}" >> "$SUMMARY_FILE"
            done
        fi
    done

    echo "  SVサマリー生成完了: ${SUMMARY_FILE}" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"
    echo "  サマリー内容:" | tee -a "$LOG_FILE"
    column -t "$SUMMARY_FILE" | tee -a "$LOG_FILE"
}

###############################################################################
# メイン処理
###############################################################################

case "$TOOL" in
    manta)
        run_manta
        ;;
    delly)
        run_delly
        ;;
    smoove)
        run_smoove
        ;;
    all)
        run_manta
        run_delly
        run_smoove
        if [ "$MERGE" = true ]; then
            run_survivor_merge
        fi
        ;;
    *)
        echo "エラー: 不明なツール: $TOOL"
        echo "使用可能なツール: manta, delly, smoove, all"
        exit 1
        ;;
esac

# サマリー生成
generate_sv_summary

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "SV解析完了: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "次のステップ:" | tee -a "$LOG_FILE"
echo "  1. SV VCFのアノテーション: ${NGS_ROOT}/scripts/active/vcf_annotation/run_vep_research_improved.sh" | tee -a "$LOG_FILE"
echo "  2. サマリー確認: ${OUTDIR}/${SAMPLE}_sv_summary.tsv" | tee -a "$LOG_FILE"

if [ "$MERGE" = true ] && [ -f "${OUTDIR}/merged/${SAMPLE}.merged.sv.vcf" ]; then
    echo "  3. マージ済みSV: ${OUTDIR}/merged/${SAMPLE}.merged.sv.vcf" | tee -a "$LOG_FILE"
fi
