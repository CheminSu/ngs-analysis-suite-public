#!/bin/bash
###############################################################################
# 完全NGSパイプライン - 20251107サンプル
# FASTQ → BAM → DeepVariant → VEP → フィルタリング → ミトコンドリア → SV/CNV → リピート
###############################################################################

set -e

SAMPLE="20251107"
NGS_ROOT="/home/user/NGS"
RESULTS_DIR="${NGS_ROOT}/results"
REF="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# ツールパス
BWA="/home/user/miniconda3/envs/wes/bin/bwa-mem2"
SAMTOOLS="/home/user/miniconda3/envs/wes/bin/samtools"

echo "========================================================================="
echo "完全NGSパイプライン: ${SAMPLE}"
echo "========================================================================="
echo "開始時刻: $(date)"
echo ""

###############################################################################
# 1. FASTP（品質管理） - すでに完了
###############################################################################
echo ">>> 1. FASTP処理 - スキップ（完了済み）"
echo ""

###############################################################################
# 2. BWA-MEM2アライメント - すでに実行中
###############################################################################
echo ">>> 2. BWA-MEM2アライメント - 実行中を確認"
if [ ! -f "${RESULTS_DIR}/bam/${SAMPLE}.sam" ]; then
    echo "  SAMファイルが見つかりません。BWA-MEM2が実行中か確認してください。"
fi
echo ""

###############################################################################
# 3. SAM → BAM変換とソート（BWA-MEM2完了後）
###############################################################################
convert_sam_to_bam() {
    echo ">>> 3. SAM → BAM変換とソート"

    if [ -f "${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam" ]; then
        echo "  sorted BAMファイルは既に存在します: ${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"
        return
    fi

    echo "  SAMファイルからBAMに変換中..."
    ${SAMTOOLS} view -Sb "${RESULTS_DIR}/bam/${SAMPLE}.sam" | \
        ${SAMTOOLS} sort -@ 8 -o "${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam" -

    echo "  BAMインデックス作成中..."
    ${SAMTOOLS} index "${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"

    echo "  SAMファイルを削除（ディスク容量節約）..."
    rm -f "${RESULTS_DIR}/bam/${SAMPLE}.sam"

    echo "  BAM変換完了"
    echo ""
}

###############################################################################
# 4. DeepVariant（Variant Calling）
###############################################################################
run_deepvariant() {
    echo ">>> 4. DeepVariant実行"

    BAM_FILE="${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"
    VCF_OUT="${RESULTS_DIR}/vcf/${SAMPLE}.deepvariant.vcf.gz"
    GVCF_OUT="${RESULTS_DIR}/vcf/${SAMPLE}.deepvariant.g.vcf.gz"

    mkdir -p "${RESULTS_DIR}/vcf"

    if [ -f "$VCF_OUT" ]; then
        echo "  DeepVariant VCFは既に存在します: $VCF_OUT"
        return
    fi

    # 最適なシャード数の自動計算
    CPU_CORES=$(nproc)
    AVAILABLE_MEM_GB=$(free -g | awk '/^Mem:/ {print $7}')
    
    # DeepVariantの推奨設定:
    # - CPUコア数の66-83%を使用（オーバーヘッドを考慮）
    # - メモリ: 各シャードあたり約2-4GB必要
    # - WESの場合: エクソーム領域が小さいため、より多くのシャードが可能
    
    # CPUベースの計算（66-83%）
    CPU_BASED_SHARDS=$((CPU_CORES * 2 / 3))  # 66%
    MAX_CPU_SHARDS=$((CPU_CORES * 5 / 6))      # 83%
    
    # メモリベースの計算（各シャード4GBとして）
    MEM_BASED_SHARDS=$((AVAILABLE_MEM_GB / 4))
    
    # 最適なシャード数を決定（小さい方を採用、ただし最小8、最大24）
    OPTIMAL_SHARDS=$CPU_BASED_SHARDS
    if [ "$MEM_BASED_SHARDS" -lt "$OPTIMAL_SHARDS" ]; then
        OPTIMAL_SHARDS=$MEM_BASED_SHARDS
    fi
    
    # 範囲チェック（最小8、最大20 - GPU最適化）
    if [ "$OPTIMAL_SHARDS" -lt 8 ]; then
        OPTIMAL_SHARDS=8
    elif [ "$OPTIMAL_SHARDS" -gt 20 ]; then
        OPTIMAL_SHARDS=20
    fi
    
    echo "  システム情報:"
    echo "    CPUコア数: ${CPU_CORES}"
    echo "    利用可能メモリ: ${AVAILABLE_MEM_GB}GB"
    echo "    推奨シャード数: ${OPTIMAL_SHARDS}"
    echo "    (CPUベース: ${CPU_BASED_SHARDS}-${MAX_CPU_SHARDS}, メモリベース: ${MEM_BASED_SHARDS})"
    echo ""

    echo "  DeepVariant実行中（Docker GPU版、${OPTIMAL_SHARDS}シャード並列）..."

    # 中間ファイル・ログ用ディレクトリ作成
    mkdir -p "${RESULTS_DIR}/vcf/deepvariant_tmp"
    mkdir -p "${RESULTS_DIR}/vcf/deepvariant_logs"

    docker run --rm --gpus all \
        -v "${NGS_ROOT}:/input" \
        google/deepvariant:1.9.0-gpu \
        /opt/deepvariant/bin/run_deepvariant \
        --model_type=WES \
        --ref=/input/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta \
        --reads=/input/results/bam/${SAMPLE}.sorted.bam \
        --output_vcf=/input/results/vcf/${SAMPLE}.deepvariant.vcf.gz \
        --output_gvcf=/input/results/vcf/${SAMPLE}.deepvariant.g.vcf.gz \
        --num_shards=${OPTIMAL_SHARDS} \
        --intermediate_results_dir=/input/results/vcf/deepvariant_tmp \
        --logging_dir=/input/results/vcf/deepvariant_logs

    echo "  DeepVariant完了"
    echo ""
}

###############################################################################
# 5. VEPアノテーション（Clinical & Research）
###############################################################################
run_vep_annotation() {
    echo ">>> 5. VEPアノテーション"

    VCF_IN="${RESULTS_DIR}/vcf/${SAMPLE}.deepvariant.vcf.gz"

    # Clinical annotation
    echo "  VEP Clinical アノテーション実行中..."
    bash "${NGS_ROOT}/scripts/active/vcf_annotation/run_vep_clinical_improved.sh" \
        "$SAMPLE" "$VCF_IN"

    # Research annotation
    echo "  VEP Research アノテーション実行中..."
    bash "${NGS_ROOT}/scripts/active/vcf_annotation/run_vep_research_improved.sh" \
        "$SAMPLE" "$VCF_IN"

    echo "  VEPアノテーション完了"
    echo ""
}

###############################################################################
# 6. ミトコンドリア解析
###############################################################################
run_mitochondria() {
    echo ">>> 6. ミトコンドリア解析"

    BAM_FILE="${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"

    echo "  統合ミトコンドリアパイプライン実行中..."
    bash "${NGS_ROOT}/scripts/active/run_integrated_mitochondrial_pipeline.sh" \
        "$SAMPLE" "$BAM_FILE"

    echo "  ミトコンドリア解析完了"
    echo ""
}

###############################################################################
# 7. SV解析（Manta, Delly, Smoove, SURVIVOR統合）
###############################################################################
run_sv_analysis() {
    echo ">>> 7. SV（Structural Variant）解析"

    BAM_FILE="${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"

    echo "  統合SV解析実行中（全ツール + マージ）..."
    bash "${NGS_ROOT}/scripts/active/structural_variants/run_sv_analysis_improved.sh" \
        "$SAMPLE" "$BAM_FILE" --tool all --merge

    echo "  SV解析完了"
    echo ""
}

###############################################################################
# 8. CNV解析（CNVkit, GATK CNV, Excavator2, xHMM, clinCNV）
###############################################################################
run_cnv_analysis() {
    echo ">>> 8. CNV（Copy Number Variation）解析"

    BAM_FILE="${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"

    echo "  統合CNV解析実行中（全ツール）..."
    bash "${NGS_ROOT}/scripts/active/structural_variants/run_cnv_analysis.sh" \
        "$SAMPLE" "$BAM_FILE" --tool all --mode wes

    echo "  CNV解析完了"
    echo ""
}

###############################################################################
# 9. フェージング解析（WhatsHap）
###############################################################################
run_phasing() {
    echo ">>> 9. フェージング解析（WhatsHap）"

    BAM_FILE="${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"
    VCF_FILE="${RESULTS_DIR}/vcf/${SAMPLE}.deepvariant.vcf.gz"

    echo "  WhatsHapフェージング実行中..."
    bash "${NGS_ROOT}/scripts/active/structural_variants/run_phasing_analysis.sh" \
        "$SAMPLE" "$BAM_FILE" "$VCF_FILE"

    echo "  フェージング解析完了"
    echo ""
}

###############################################################################
# 10. リピート/ME解析（MEGAnE）
###############################################################################
run_repeat_me() {
    echo ">>> 10. リピート/ME解析（MEGAnE）"

    echo "  リピート/ME解析パイプライン実行中..."
    bash "${NGS_ROOT}/scripts/active/run_repeat_me_pipeline.sh" \
        "$SAMPLE"

    echo "  リピート/ME解析完了"
    echo ""
}

###############################################################################
# メイン実行フロー
###############################################################################

echo "========================================================================="
echo "パイプライン実行"
echo "========================================================================="

# BWA-MEM2が完了するまで待機
echo "BWA-MEM2の完了を待機中..."
# sorted.bamが既に存在する場合はスキップ
if [ -f "${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam" ]; then
    echo "  sorted BAMファイルが既に存在します。スキップします。"
else
    while [ ! -f "${RESULTS_DIR}/bam/${SAMPLE}.sam" ] || \
          pgrep -f "bwa-mem2.*${SAMPLE}" > /dev/null; do
        sleep 30
        echo "  まだ実行中..."
    done
fi

echo "BWA-MEM2が完了しました"
echo ""

# 以降のステップを順次実行
convert_sam_to_bam
run_deepvariant
run_vep_annotation
run_mitochondria
run_sv_analysis
run_cnv_analysis
run_phasing
run_repeat_me

echo "========================================================================="
echo "パイプライン完了: ${SAMPLE}"
echo "終了時刻: $(date)"
echo "========================================================================="
echo ""
echo "結果ディレクトリ: ${RESULTS_DIR}"
echo "  - BAM: ${RESULTS_DIR}/bam/"
echo "  - VCF: ${RESULTS_DIR}/vcf/"
echo "  - アノテーション: ${RESULTS_DIR}/annotation/"
echo "  - ミトコンドリア: ${RESULTS_DIR}/mitochondria/"
echo "  - SV: ${RESULTS_DIR}/sv/"
echo "  - CNV: ${RESULTS_DIR}/cnv/"
echo "  - フェージング: ${RESULTS_DIR}/phasing/"
echo "  - リピート: ${RESULTS_DIR}/repeat/"
echo ""
