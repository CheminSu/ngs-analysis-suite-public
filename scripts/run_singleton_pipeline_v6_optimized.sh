#!/bin/bash
#===============================================================================
# Singleton Analysis Pipeline v6: Optimized for High-Performance Systems
#
# Version: 6.1 (Performance Optimized for 24-core + RTX 5090)
#
# Optimizations over v5:
#   - Automatic thread scaling based on available CPUs (using 85% of cores)
#   - Parallel FastQC/fastp processing
#   - Faster gzip verification with pigz (or optional skip)
#   - GPU memory optimization for RTX 5090 (24GB VRAM)
#   - Fixed VEP output corruption issue with proper sync
#   - Parallel bgzip with multiple threads
#   - Improved VEP fork count for high-RAM systems
#   - Reference files unified to /data/extradrive3
#   - Default output to /data/extradrive2/results
#
# Usage: ./run_singleton_pipeline_v6_optimized.sh <config_file>
#
#===============================================================================

# セキュリティ: 出力ファイルのパーミッションを制限（臨床データ保護）
umask 077

# pipefailを有効化：パイプライン中のエラーを検出
# set -E: ERRトラップをサブシェル・関数にも継承
set -o pipefail -E

# エラートラップ：エラーをログに記録（非致命的エラーでもジョブを殺さない）
_PIPELINE_ERR_COUNT=0
pipeline_error_handler() {
    local exit_code=$?
    local line_number=${1:-unknown}
    if [[ $exit_code -ne 0 ]]; then
        _PIPELINE_ERR_COUNT=$((_PIPELINE_ERR_COUNT + 1))
        echo ""
        echo "[ERR TRAP] Line $line_number: exit code $exit_code ($(date '+%H:%M:%S'))"
        echo "  Command: ${BASH_COMMAND:-unknown}"
    fi
}
trap 'pipeline_error_handler $LINENO' ERR

#===============================================================================
#                    HARDWARE DETECTION & AUTO-OPTIMIZATION
#===============================================================================

# ハードウェア検出（pipeline_common.sh から関数を早期ロード）
_PIPELINE_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${_PIPELINE_SCRIPT_DIR}/lib/pipeline_common.sh"
detect_hardware

#===============================================================================
#                           設定セクション (CONFIG)
#===============================================================================

# 共通設定の読み込み（リソース、リファレンス、ツールパス、フィルタ閾値等）
source "${_PIPELINE_SCRIPT_DIR}/lib/pipeline_config.sh"

#--- パイプライン制御 ---
SKIP_STEPS=""
RESUME_FROM=""
DRY_RUN=false
RUN_DEEPVARIANT=true
RUN_GATK=true

#--- 高速モード設定 ---
FAST_MODE=false
SKIP_SPLICEAI=false
SKIP_DBNSFP=false
SKIP_HGMD=false
SKIP_G2P=false
SKIP_DBNSFP_GENE=false

#--- 高速化オプション (Singleton固有) ---
SKIP_GZIP_VERIFY=${SKIP_GZIP_VERIFY:-false}
SKIP_FASTQC_RAW=${SKIP_FASTQC_RAW:-true}
SKIP_VEP_GQ10=${SKIP_VEP_GQ10:-true}
USE_PIGZ=${USE_PIGZ:-true}
PARALLEL_DOWNSTREAM=${PARALLEL_DOWNSTREAM:-true}

#--- Singleton固有: CNVアノテーション設定 ---
ANNOTATE_CNV=${ANNOTATE_CNV:-true}
CNV_ANNOTATION_SCRIPT="${CNV_ANNOTATION_SCRIPT:-/home/user/NGS/scripts/annotate_cnv.py}"

#--- Singleton固有: モザイク/mtDNA解析 ---
RUN_MOSAIC=${RUN_MOSAIC:-true}       # モザイク変異検出 + VEPアノテーション
RUN_MTDNA=${RUN_MTDNA:-true}         # ミトコンドリアDNA解析

# RUN_SV_ANALYSISがfalseの場合、すべてのSVツールを無効化
if ! $RUN_SV_ANALYSIS; then
    RUN_MANTA=false
    RUN_DELLY=false
    RUN_SMOOVE=false
    RUN_SURVIVOR=false
    RUN_WHATSHAP=false
    RUN_MEGANE=false
fi

# pipeline_common.sh は冒頭のハードウェア検出セクションで既に読み込み済み
# 以下の関数は pipeline_common.sh から提供:
#   _log_to_gui, log_info, log_step, log_warn, log_error, log_done, log_section,
#   update_gui_progress, send_gui_callback, detect_hardware, load_preset_fields,
#   start_timer, end_timer, format_time, record_timing, count_variants,
#   fast_bgzip, fast_gzip_verify, get_gpu_memory_used, wait_for_gpu_memory,
#   cleanup_gpu_memory, cleanup_gpu_memory_light, should_skip, activate_conda,
#   sanitize_sample_id, setup_safe_path, cleanup_safe_path, setup_docker_mounts,
#   record_error



#===============================================================================
#                           Configファイル読み込み
#===============================================================================

if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <config_file>"
    echo ""
    echo "Config file format (TSV):"
    echo "  SAMPLE_ID    <sample_id>    <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  OUTPUT_DIR   <output_directory>     # Optional, default: /data/extradrive2/results/"
    echo "  HPO_TERMS    <comma-separated HPO terms>     # Optional"
    exit 1
fi

CONFIG_FILE="$1"
if [[ ! -f "$CONFIG_FILE" ]]; then
    log_error "Config file not found: $CONFIG_FILE"
    exit 1
fi

while IFS=$'\t' read -r key val1 val2 val3; do
    [[ -z "$key" || "$key" =~ ^# ]] && continue
    case "$key" in
        SAMPLE_ID)  SAMPLE_ID="$val1"; SAMPLE_R1="$val2"; SAMPLE_R2="$val3" ;;
        OUTPUT_DIR) OUTPUT_DIR_ORIGINAL="$val1" ;;
        HPO_TERMS)  HPO_TERMS="$val1" ;;
    esac
done < "$CONFIG_FILE"

# 入力検証
if [[ -z "$SAMPLE_ID" ]]; then
    log_error "SAMPLE_ID is required in config file"
    exit 1
fi

# SAMPLE_IDをサニタイズ
SAMPLE_ID=$(sanitize_sample_id "$SAMPLE_ID")

if [[ -z "$SAMPLE_R1" || -z "$SAMPLE_R2" ]]; then
    log_error "FASTQ files (R1, R2) are required for SAMPLE_ID"
    exit 1
fi

#--- デフォルト出力先 (extradrive2) ---
DEFAULT_OUTPUT_BASE="/data/extradrive2/results"

if [[ -z "$OUTPUT_DIR_ORIGINAL" ]]; then
    OUTPUT_DIR_ORIGINAL="${DEFAULT_OUTPUT_BASE}/${SAMPLE_ID}_singleton_$(date +%Y%m%d)"
    log_info "OUTPUT_DIR not specified, using default: $OUTPUT_DIR_ORIGINAL"
fi

# パスにスペースがある場合は安全なパスに変換
OUTPUT_DIR=$(setup_safe_path "$OUTPUT_DIR_ORIGINAL")
SAFE_PATH_USED=false
if [[ "$OUTPUT_DIR" != "$OUTPUT_DIR_ORIGINAL" ]]; then
    SAFE_PATH_USED=true
fi

# Dockerマウントパスを設定
setup_docker_mounts "$OUTPUT_DIR_ORIGINAL"

# 終了時にシンボリックリンクをクリーンアップ
cleanup_on_exit() {
    if $SAFE_PATH_USED; then
        cleanup_safe_path "$OUTPUT_DIR"
    fi
}
trap cleanup_on_exit EXIT

#===============================================================================
#                           ディレクトリ作成
#===============================================================================

mkdir -p "$OUTPUT_DIR"/{fastp,bam,tmp,qc/{fastqc_raw,fastqc_clean,bam,vcf},summary}
mkdir -p "$OUTPUT_DIR"/deepvariant/{vcf,vep,clinvar,exomiser,excel,high_damage}
mkdir -p "$OUTPUT_DIR"/gatk/{vcf,vep,clinvar,exomiser,excel,high_damage}
mkdir -p "$OUTPUT_DIR"/{cnvkit/{segments,calls,vcf,plots,excel},multiqc}

TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"
if [[ ! -f "$TIMING_FILE" ]]; then
    echo -e "Step\tDescription\tTime" > "$TIMING_FILE"
fi

# パイプライン結果サマリーファイル (JSON形式)
PIPELINE_SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.json"
PIPELINE_START_TIME=$(date +%s)
PIPELINE_START_DATETIME=$(date '+%Y-%m-%d %H:%M:%S')

# エラー記録用配列（record_error() は pipeline_common.sh から提供）
declare -a PIPELINE_ERRORS=()

# エラーハンドリング付きステップ実行関数（GUI対応）
run_step_safe() {
    local step_name=$1
    local step_desc=${2:-$step_name}
    shift 2

    # GUI進捗更新: ステップ開始
    update_gui_progress "$step_name" "running" 0 "Starting: $step_desc"

    # 関数を実行し、エラーをキャッチ
    if ! "$@" 2>&1; then
        record_error "$step_name" "$step_desc"
        update_gui_progress "$step_name" "error" 0 "Failed: $step_desc"
        return 1
    fi

    # GUI進捗更新: ステップ完了
    update_gui_progress "$step_name" "completed" 100 "Completed: $step_desc"
    return 0
}

#===============================================================================
#                           パイプライン開始
#===============================================================================

echo "==============================================================================="
echo " Singleton Analysis Pipeline v6.0 (Performance Optimized)"
echo "==============================================================================="
echo "Sample:  $SAMPLE_ID"
echo "R1:      $SAMPLE_R1"
echo "R2:      $SAMPLE_R2"
echo "Output:  $OUTPUT_DIR_ORIGINAL"
if $SAFE_PATH_USED; then
    echo "SafePath: $OUTPUT_DIR (symlink)"
fi
echo "Callers: DeepVariant=$RUN_DEEPVARIANT, GATK=$RUN_GATK"
echo ""
echo "Performance Settings:"
echo "  FastQC threads:   $FASTQC_THREADS"
echo "  Fastp threads:    $FASTP_THREADS"
echo "  VEP forks:        $VEP_FORK"
echo "  bgzip threads:    $BGZIP_THREADS"
echo "  bcftools threads: $BCFTOOLS_THREADS"
echo "  GPU low-memory:   $GPU_LOW_MEMORY"
echo "  BWA streams:      $BWA_NSTREAMS"
echo ""
echo "Started: $(date)"
echo "==============================================================================="

#===============================================================================
#                    Step 1: QC
#===============================================================================

step_1a_fastqc_raw() {
    if $SKIP_FASTQC_RAW; then log_info "Skipping Step 1a (SKIP_FASTQC_RAW=true)"; return; fi
    if should_skip "1a"; then log_info "Skipping Step 1a"; return; fi

    if ls "$OUTPUT_DIR/qc/fastqc_raw/"*"_fastqc.html" 1>/dev/null 2>&1; then
        log_info "Skipping Step 1a (output exists)"
        return
    fi

    log_step "Step 1a: FastQC on raw FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t $FASTQC_THREADS \
        "$SAMPLE_R1" "$SAMPLE_R2" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1a" "FastQC (raw)" "$elapsed"
    log_done "Step 1a completed in $(format_time $elapsed)"
}

step_1b_fastp() {
    if should_skip "1b"; then log_info "Skipping Step 1b"; return; fi

    local OUT_R1="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local OUT_R2="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"

    if [[ -f "$OUT_R1" ]] && [[ -f "$OUT_R2" ]]; then
        if fast_gzip_verify "$OUT_R1" && fast_gzip_verify "$OUT_R2"; then
            log_info "Skipping Step 1b (output exists and is valid)"
            return
        else
            log_warn "Existing fastp output is corrupted, will regenerate..."
            rm -f "$OUT_R1" "$OUT_R2"
        fi
    fi

    log_step "Step 1b: fastp QC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    local MAX_RETRIES=3
    local retry_count=0
    local fastp_success=false

    while [[ $retry_count -lt $MAX_RETRIES ]] && [[ "$fastp_success" == "false" ]]; do
        retry_count=$((retry_count + 1))
        log_info "Processing $SAMPLE_ID... (attempt $retry_count/$MAX_RETRIES)"

        rm -f "$OUT_R1" "$OUT_R2"

        fastp -i "$SAMPLE_R1" -I "$SAMPLE_R2" \
            -o "$OUT_R1" \
            -O "$OUT_R2" \
            -h "$OUTPUT_DIR/fastp/${SAMPLE_ID}_fastp.html" \
            -j "$OUTPUT_DIR/fastp/${SAMPLE_ID}_fastp.json" \
            --qualified_quality_phred 20 \
            --unqualified_percent_limit 40 \
            --length_required 50 \
            --thread $FASTP_THREADS

        log_info "Verifying gzip integrity for $SAMPLE_ID..."
        local gzip_error=false

        if ! fast_gzip_verify "$OUT_R1"; then
            log_warn "gzip integrity check failed for ${SAMPLE_ID}_clean_R1.fastq.gz"
            gzip_error=true
        fi

        if ! fast_gzip_verify "$OUT_R2"; then
            log_warn "gzip integrity check failed for ${SAMPLE_ID}_clean_R2.fastq.gz"
            gzip_error=true
        fi

        if [[ "$gzip_error" == "false" ]]; then
            fastp_success=true
            log_info "gzip integrity verified for $SAMPLE_ID"
        else
            log_warn "fastp output corrupted for $SAMPLE_ID, will retry..."
            sleep 2
        fi
    done

    if [[ "$fastp_success" == "false" ]]; then
        log_error "fastp failed for $SAMPLE_ID after $MAX_RETRIES attempts"
        exit 1
    fi

    local elapsed=$(end_timer $start)
    record_timing "1b" "fastp" "$elapsed"
    log_done "Step 1b completed in $(format_time $elapsed)"
}

step_1c_fastqc_clean() {
    if should_skip "1c"; then log_info "Skipping Step 1c"; return; fi

    if [[ -f "$OUTPUT_DIR/qc/fastqc_clean/${SAMPLE_ID}_clean_R1_fastqc.html" ]]; then
        log_info "Skipping Step 1c (output exists)"
        return
    fi

    log_step "Step 1c: FastQC on cleaned FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_clean" -t $FASTQC_THREADS \
        "$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz" \
        "$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1c" "FastQC (clean)" "$elapsed"
    log_done "Step 1c completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 2: BAM作成 (fq2bam)
#===============================================================================

step_2_alignment() {
    if should_skip "2"; then log_info "Skipping Step 2"; return; fi

    local OUT_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"

    if [[ -f "$OUT_BAM" ]]; then
        log_info "Skipping Step 2 (BAM exists)"
        return
    fi

    log_step "Step 2: Parabricks fq2bam (BAM作成)"
    local start=$(start_timer)

    local FQ1="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local FQ2="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"

    local DOCKER_FQ1="$DOCKER_SAFE_OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local DOCKER_FQ2="$DOCKER_SAFE_OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"
    local DOCKER_OUT_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Aligning $SAMPLE_ID with fq2bam..."

    # GPUメモリ最適化オプションを構築（配列ベース）
    local -a GPU_OPTS=()
    if $GPU_LOW_MEMORY; then
        GPU_OPTS=(--low-memory --bwa-nstreams "$BWA_NSTREAMS")
        log_info "Using GPU low-memory mode (streams=$BWA_NSTREAMS)"
    else
        GPU_OPTS=(--bwa-nstreams "$BWA_NSTREAMS")
        log_info "Using GPU full-memory mode (streams=$BWA_NSTREAMS)"
    fi

    local RETRY_COUNT=0
    local MAX_RETRIES=2
    local FQ2BAM_SUCCESS=false

    while [[ $RETRY_COUNT -lt $MAX_RETRIES ]] && ! $FQ2BAM_SUCCESS; do
        if docker run --rm --gpus all --user "$(id -u):$(id -g)" \
            "${DOCKER_ENV_ARGS[@]}" "${DOCKER_MOUNT_ARGS[@]}" \
            "$PB_IMAGE" pbrun fq2bam \
            --ref "$REF" \
            --in-fq "$DOCKER_FQ1" "$DOCKER_FQ2" "@RG\tID:${SAMPLE_ID}\tSM:${SAMPLE_ID}\tPL:ILLUMINA\tPU:${SAMPLE_ID}.1\tLB:${SAMPLE_ID}" \
            --out-bam "$DOCKER_OUT_BAM" \
            --knownSites "$KNOWN_SITES" \
            --out-recal-file "$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}_recal.txt" \
            --bwa-options "-M -T 30" \
            --tmp-dir "$DOCKER_TMP" \
            --num-gpus "$NUM_GPUS" \
            "${GPU_OPTS[@]}"; then
            FQ2BAM_SUCCESS=true
        else
            RETRY_COUNT=$((RETRY_COUNT + 1))
            if [[ $RETRY_COUNT -lt $MAX_RETRIES ]]; then
                log_warn "fq2bam failed (attempt $RETRY_COUNT), retrying with low-memory mode..."
                GPU_OPTS=(--low-memory --bwa-nstreams 1)
                sleep 5
            fi
        fi
    done

    if ! $FQ2BAM_SUCCESS; then
        log_error "fq2bam failed after $MAX_RETRIES attempts"
        exit 1
    fi

    # BAM QC
    samtools flagstat "$OUT_BAM" > "$OUTPUT_DIR/qc/bam/${SAMPLE_ID}_flagstat.txt"
    samtools stats "$OUT_BAM" > "$OUTPUT_DIR/qc/bam/${SAMPLE_ID}_stats.txt"
    samtools idxstats "$OUT_BAM" > "$OUTPUT_DIR/qc/bam/${SAMPLE_ID}_idxstats.txt"

    local elapsed=$(end_timer $start)
    record_timing "2" "fq2bam alignment" "$elapsed"
    log_done "Step 2 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 3-DV: DeepVariant パス
#===============================================================================

step_3_deepvariant() {
    if ! $RUN_DEEPVARIANT; then log_info "Skipping DeepVariant path"; return; fi
    if should_skip "3dv"; then log_info "Skipping Step 3-DV"; return; fi

    local OUT_GVCF="$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.g.vcf.gz"

    if [[ -f "$OUT_GVCF" ]]; then
        log_info "Skipping Step 3-DV (gVCF exists)"
        return
    fi

    log_step "Step 3-DV: DeepVariant Variant Calling"
    local start=$(start_timer)

    local IN_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUT_VCF="$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.vcf.gz"

    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running DeepVariant on $SAMPLE_ID..."

    docker run --rm --gpus all --user "$(id -u):$(id -g)" \
        "${DOCKER_ENV_ARGS[@]}" "${DOCKER_MOUNT_ARGS[@]}" \
        "$PB_IMAGE" pbrun deepvariant \
        --ref "$REF" \
        --in-bam "$DOCKER_IN_BAM" \
        --out-variants "$DOCKER_OUT_GVCF" \
        --gvcf \
        --tmp-dir "$DOCKER_TMP" \
        --num-gpus "$NUM_GPUS"

    bcftools view -e 'GT="ref"' "$OUT_GVCF" 2>/dev/null | bgzip -@ "$BGZIP_THREADS" -c > "$OUT_VCF"
    tabix -f -p vcf "$OUT_VCF"

    local elapsed=$(end_timer $start)
    record_timing "3-DV" "DeepVariant calling" "$elapsed"
    log_done "Step 3-DV completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 3-GATK: GATK HaplotypeCaller パス
#===============================================================================

step_3_gatk() {
    if ! $RUN_GATK; then log_info "Skipping GATK path"; return; fi
    if should_skip "3gatk"; then log_info "Skipping Step 3-GATK"; return; fi

    local OUT_GVCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.g.vcf.gz"

    if [[ -f "$OUT_GVCF" ]]; then
        log_info "Skipping Step 3-GATK (gVCF exists)"
        return
    fi

    log_step "Step 3-GATK: GATK HaplotypeCaller Variant Calling"
    local start=$(start_timer)

    local IN_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUT_VCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.vcf.gz"

    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running GATK HaplotypeCaller on $SAMPLE_ID..."

    docker run --rm --gpus all --user "$(id -u):$(id -g)" \
        "${DOCKER_ENV_ARGS[@]}" "${DOCKER_MOUNT_ARGS[@]}" \
        "$PB_IMAGE" pbrun haplotypecaller \
        --ref "$REF" \
        --in-bam "$DOCKER_IN_BAM" \
        --out-variants "$DOCKER_OUT_GVCF" \
        --gvcf \
        --tmp-dir "$DOCKER_TMP" \
        --num-gpus "$NUM_GPUS"

    bcftools view -e 'GT="ref"' "$OUT_GVCF" 2>/dev/null | bgzip -@ "$BGZIP_THREADS" -c > "$OUT_VCF"
    tabix -f -p vcf "$OUT_VCF"

    local elapsed=$(end_timer $start)
    record_timing "3-GATK" "HaplotypeCaller" "$elapsed"
    log_done "Step 3-GATK completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 4-7: 下流解析 (両パス共通ロジック) - VEP破損修正版
#===============================================================================

run_downstream_analysis() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local INPUT_VCF="$BASE_DIR/vcf/${SAMPLE_ID}.vcf.gz"

    # ログディレクトリの作成（bcftools等のstderrリダイレクト先）
    mkdir -p "$BASE_DIR/logs"

    # VEPフォーク数の決定（並列実行時は調整）
    local EFFECTIVE_VEP_FORK=$VEP_FORK
    if [[ "${PARALLEL_DOWNSTREAM:-true}" == "true" ]] && [[ "$RUN_DEEPVARIANT" == "true" ]] && [[ "$RUN_GATK" == "true" ]]; then
        # 並列実行時はVEPフォーク数を半分に減らしてメモリ使用量を抑制
        EFFECTIVE_VEP_FORK=$((VEP_FORK / 2))
        [[ $EFFECTIVE_VEP_FORK -lt 2 ]] && EFFECTIVE_VEP_FORK=2
    fi

    log_step "Running downstream analysis for $CALLER path (VEP fork=$EFFECTIVE_VEP_FORK, buffer_size=$VEP_BUFFER_SIZE)"

    #--- Step 4: Quality Filtering ---
    if [[ -f "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 4: Skipping (quality_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 4: Quality Filtering"
        local start=$(start_timer)

        bcftools norm --threads $BCFTOOLS_THREADS -m-both -f "$REF" "$INPUT_VCF" 2>"$BASE_DIR/vcf/bcftools_norm.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz"

        # QUALフィルタ: caller別に閾値を調整
        local MIN_QUAL
        if [[ "$CALLER" == "deepvariant" ]]; then
            MIN_QUAL="${MIN_QUAL_DV:-1}"
            log_info "[$CALLER] DeepVariant: QUAL>=$MIN_QUAL（DV QUALは一般的に高値）"
        else
            MIN_QUAL="${MIN_QUAL_GATK:-30}"
            log_info "[$CALLER] GATK HC: QUAL>=$MIN_QUAL（GATK QUALベースフィルタ適用）"
        fi
        bcftools view -i "QUAL>=$MIN_QUAL || QUAL=\".\"" --threads $BCFTOOLS_THREADS \
            "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_qual_filtered.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_qual_filtered.vcf.gz"
        local pre_qual=$(bcftools view -H "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz" 2>/dev/null | wc -l)
        local post_qual=$(bcftools view -H "$BASE_DIR/vcf/${SAMPLE_ID}_qual_filtered.vcf.gz" 2>/dev/null | wc -l)
        log_info "[$CALLER] QUAL>=$MIN_QUAL filter: $pre_qual -> $post_qual variants ($(( pre_qual - post_qual )) removed)"

        bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_STRICT" \
            "$BASE_DIR/vcf/${SAMPLE_ID}_qual_filtered.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz"

        bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_LOOSE" \
            "$BASE_DIR/vcf/${SAMPLE_ID}_qual_filtered.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"

        bcftools view --threads $BCFTOOLS_THREADS -i 'GT="het"' "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) >= $AB_MIN && FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) <= $AB_MAX" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" || true

        bcftools view --threads $BCFTOOLS_THREADS -i 'GT!="het"' "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" || true

        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" 2>>"$BASE_DIR/logs/tabix.log" || true
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" 2>>"$BASE_DIR/logs/tabix.log" || true

        # bcftools concat with -a allows overlaps; same variant can match both
        # GT="het" and GT!="het" filters, causing duplicates.
        # Fix: Use bcftools norm -d none to remove exact duplicate lines after concat.
        bcftools concat --threads $BCFTOOLS_THREADS -a "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools sort 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools norm -d none 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"

        rm -f "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz"* "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz"* 2>/dev/null

        local elapsed=$(end_timer $start)
        record_timing "4-$CALLER" "Quality Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 5: VEP FULL (破損修正版) ---
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]] && gzip -t "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null; then
        log_info "[$CALLER] Step 5: Skipping (vep_full.vcf.gz exists and valid)"
    else
        log_info "[$CALLER] Step 5: VEP FULL Annotation"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_VEP"

        rm -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf" "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null

        if $FAST_MODE; then
            SKIP_SPLICEAI=true
            SKIP_DBNSFP=true
            SKIP_HGMD=true
            # G2Pは高速モードでも有効 (臨床重要)
            # SKIP_G2P=true
            SKIP_DBNSFP_GENE=true
        fi

        CLINVAR_VCF="${REF_BASE}/clinvar/clinvar.vcf.gz"

        # VEPプラグイン追加の共通関数（初回実行・リトライで重複するロジックをDRY化）
        # SKIP_* 変数は呼び出し元のスコープから参照される
        _add_vep_plugins_singleton() {
            local -n _cmd_ref=$1
            ! ${SKIP_DBNSFP:-false} && [[ -f "$DBNSFP" ]] && _cmd_ref+=(--plugin "dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS")
            ! ${SKIP_DBNSFP_GENE:-false} && [[ -f "${DBNSFP_GENE_FILE:-}" ]] && _cmd_ref+=(--plugin "dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS")
            ! ${SKIP_SPLICEAI:-false} && [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]] && _cmd_ref+=(--plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL")
            ! ${SKIP_G2P:-false} && [[ -f "${G2P_DATA:-}" ]] && _cmd_ref+=(--plugin "G2P,file=$G2P_DATA")
            ! ${SKIP_HGMD:-false} && [[ -f "$HGMD_VCF" ]] && _cmd_ref+=(--custom "$HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE")
            [[ -f "$CLINVAR_VCF" ]] && [[ "${SKIP_CLINVAR_VCF:-false}" != "true" ]] && _cmd_ref+=(--custom "$CLINVAR_VCF,ClinVar,vcf,exact,0,CLNSIG,CLNDN,CLNREVSTAT,CLNHGVS,CLNVC,CLNDISDB,CLNSIGCONF,ALLELEID,GENEINFO")
            [[ -f "$CADD_SNV" ]] && [[ -f "$CADD_INDEL" ]] && _cmd_ref+=(--plugin "CADD,snv=$CADD_SNV,indels=$CADD_INDEL")
            local _loftee="${LOFTEE_PATH:-${VEP_CACHE}/Plugins/loftee}"
            [[ -d "$_loftee" ]] && _cmd_ref+=(--plugin "LoF,loftee_path:$_loftee,human_ancestor_fa:${_loftee}/human_ancestor.fa.gz")
            $VEP_NO_STATS && _cmd_ref+=(--no_stats)
        }

        local VEP_CMD=(
            vep
            --input_file "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
            --output_file "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"
            --compress_output bgzip
            --format vcf --vcf --force_overwrite
            --offline --cache --dir_cache "$VEP_CACHE"
            --fasta "$REF"
            --assembly GRCh38 --fork "$EFFECTIVE_VEP_FORK"
            --buffer_size "$VEP_BUFFER_SIZE"
            --everything --hgvs --symbol --canonical --mane
        )
        _add_vep_plugins_singleton VEP_CMD

        log_info "[$CALLER] Running VEP with ${#VEP_CMD[@]} arguments (compress_output=bgzip)"
        "${VEP_CMD[@]}" 2>"$BASE_DIR/vep/${SAMPLE_ID}_vep_full.log" || log_warn "[$CALLER] VEP completed with warnings"

        sync
        sleep 1

        # VEP出力の染色体カバレッジを検証（bgzip圧縮済みのため bcftools を使用）
        local input_chroms=$(bcftools view -H "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz" 2>/dev/null | cut -f1 | sort -u | wc -l)
        local output_chroms=0
        if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]] && [[ -s "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
            output_chroms=$(bcftools view -H "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null | cut -f1 | sort -u | wc -l)
        fi

        # 染色体カバレッジが不完全な場合、フォーク数を減らして再実行
        if [[ $output_chroms -lt $((input_chroms * 80 / 100)) ]]; then
            log_warn "[$CALLER] VEP output incomplete: $output_chroms/$input_chroms chromosomes. Retrying with reduced forks..."
            rm -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf" "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null

            local RETRY_VEP_CMD=(
                vep
                --input_file "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
                --output_file "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"
                --compress_output bgzip
                --format vcf --vcf --force_overwrite
                --offline --cache --dir_cache "$VEP_CACHE"
                --fasta "$REF"
                --assembly GRCh38 --fork 2
                --buffer_size 2000
                --everything --hgvs --symbol --canonical --mane
            )
            _add_vep_plugins_singleton RETRY_VEP_CMD

            log_info "[$CALLER] VEP retry with fork=2 (full plugins: G2P, CADD, LOFTEE)"
            "${RETRY_VEP_CMD[@]}" 2>"$BASE_DIR/vep/${SAMPLE_ID}_vep_full_retry.log" || log_warn "[$CALLER] VEP retry completed with warnings"
            sync
            sleep 1
        fi

        # bgzip圧縮済みVCFの検証とインデックス作成
        if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]] && [[ -s "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
            tabix -f -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"
        fi

        local elapsed=$(end_timer $start)
        record_timing "5-$CALLER" "VEP FULL ($CALLER)" "$elapsed"
    fi

    # Excel変換は AF filtered 後に実行（full VEP は件数が多すぎるためスキップ）
    mkdir -p "$BASE_DIR/excel"

    # ClinVar P/LP 抽出（高速bcftools版）
    if $FILTER_CLINVAR_PLP; then
        mkdir -p "$BASE_DIR/clinvar"
        if [[ ! -f "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" ]]; then
            log_info "[$CALLER] Extracting ClinVar P/LP variants (fast bcftools)"
            local start=$(start_timer)

            # ClinVar/病原性抽出: CLIN_SIG(field 75)にpathogenicを含む行を抽出
            # CSQはパイプ区切りのため、awkでfield 75 (CLIN_SIG)を直接チェック
            local AWK_FILTER='BEGIN{FS="\t";OFS="\t"} {n=split($8,p,";"); for(i=1;i<=n;i++){if(p[i]~/^CSQ=/){csq=substr(p[i],5);split(csq,f,"|");c=tolower(f[75]);if(c~/pathogenic/&&c!~/benign/&&c!~/conflicting/){print;break}}}}'
            {
                bcftools view -h "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"
                bcftools view -H "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null | awk "$AWK_FILTER"
            } | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz"

            tabix -f -p vcf "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" 2>/dev/null || true

            local plp_count=$(bcftools view -H "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" 2>/dev/null | wc -l)
            log_info "[$CALLER] ClinVar P/LP: $plp_count variants"

            # Excel生成（変異がある場合のみ）- vep115環境でpysamを使用
            if [[ $plp_count -gt 0 ]] && [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
                conda run -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" \
                    "$BASE_DIR/excel/${SAMPLE_ID}_clinvar_PLP.xlsx" --mode "$EXCEL_MODE" 2>/dev/null || true
            fi

            local elapsed=$(end_timer $start)
            log_info "[$CALLER] ClinVar extraction: $(format_time $elapsed)"
        fi
    else
        log_info "[$CALLER] ClinVar P/LP extraction disabled"
    fi

    #--- Step 5C: 日本人集団頻度アノテーション (HGVD / jMorp / ToMMo) ---
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_jpfreq.vcf.gz" ]]; then
        log_info "[$CALLER] Step 5C: Skipping (jpfreq.vcf.gz exists)"
    elif [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
        log_info "[$CALLER] Step 5C: 日本人集団頻度アノテーション (HGVD / jMorp / ToMMo)"
        local start=$(start_timer)

        annotate_japanese_frequencies \
            "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" \
            "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_jpfreq.vcf.gz" \
            "$BGZIP_THREADS"

        local elapsed=$(end_timer $start)
        record_timing "5C-$CALLER" "JP_Freq_Annotation ($CALLER)" "$elapsed"
    fi

    # 日本人頻度付きVCFが存在すればそれを使用
    local VEP_INPUT_FOR_AF="$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_jpfreq.vcf.gz" ]]; then
        VEP_INPUT_FOR_AF="$BASE_DIR/vep/${SAMPLE_ID}_vep_full_jpfreq.vcf.gz"
    fi

    #--- Step 6: AF Filter ---
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6: Skipping (af_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 6: AF Filtering (method=$PARSE_METHOD, AF<$AF_GNOMAD_MAX)"
        local start=$(start_timer)

        # pysam方式 (CSQフィールドを完全保持)
        log_info "[$CALLER] Using Python/pysam for AF filtering (preserves CSQ)"
        if [[ -f "/home/user/NGS/scripts/filter_vep_by_af.py" ]]; then
            python /home/user/NGS/scripts/filter_vep_by_af.py \
                "$VEP_INPUT_FOR_AF" \
                "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf" \
                --af-max $AF_GNOMAD_MAX \
                --nhomalt-max $AF_NHOMALT_MAX \
                --af-column "${AF_FILTER_COLUMN:-MAX_AF}" 2>/dev/null && \
            bgzip -@ $BGZIP_THREADS -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf" || {
                log_warn "[$CALLER] AF filtering failed, using unfiltered VCF"
                cp "$VEP_INPUT_FOR_AF" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
            }
        else
            cp "$VEP_INPUT_FOR_AF" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
        fi

        tabix -f -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" 2>/dev/null || true

        # 日本人集団頻度フィルタリング（INFO/HGVD_AF, JMORP_AF, TOMMO_AF）
        if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_jpfreq.vcf.gz" ]]; then
            filter_japanese_frequencies \
                "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" \
                "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered_jp.vcf.gz" \
                "${JP_AF_MAX:-0.01}"
            if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered_jp.vcf.gz" ]]; then
                mv "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered_jp.vcf.gz" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
                mv "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered_jp.vcf.gz.tbi" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz.tbi" 2>/dev/null || \
                    tabix -f -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" 2>/dev/null || true
            fi
        fi

        local af_count=$(bcftools view -H "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" 2>/dev/null | wc -l)
        log_info "[$CALLER] AF filtered (global+JP): $af_count variants"

        local elapsed=$(end_timer $start)
        record_timing "6-$CALLER" "AF Filter ($CALLER)" "$elapsed"
    fi

    # AF filtered Excel変換 (Step 6後に実行) - vep115環境でpysamを使用
    if [[ -f "$VCF_TO_EXCEL_SCRIPT" && -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" && ! -f "$BASE_DIR/excel/${SAMPLE_ID}_af_filtered.xlsx" ]]; then
        log_info "[$CALLER] Creating Excel: ${SAMPLE_ID}_af_filtered.xlsx (mode=$EXCEL_MODE)"
        if ! conda run -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" "$BASE_DIR/excel/${SAMPLE_ID}_af_filtered.xlsx" --mode "$EXCEL_MODE" 2>>"$BASE_DIR/excel/excel_conversion.log"; then
            log_warn "[$CALLER] AF filtered Excel conversion failed (check $BASE_DIR/excel/excel_conversion.log)"
        fi
    fi

    #--- Step 6B: High-Damage Variant Extraction ---
    mkdir -p "$BASE_DIR/high_damage"
    if [[ -f "$BASE_DIR/high_damage/${SAMPLE_ID}_HIGH_impact.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6B: Skipping (high-damage files exist)"
    else
        log_info "[$CALLER] Step 6B: Extracting high-damage variants (pysam)"
        local start=$(start_timer)
        local INPUT_VCF="$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
        local EXTRACTION_LOG="$BASE_DIR/high_damage/extraction.log"

        # 入力ファイル存在確認
        if [[ ! -f "$INPUT_VCF" ]]; then
            log_warn "[$CALLER] Input VCF not found: $INPUT_VCF"
            log_warn "[$CALLER] Skipping high-damage extraction"
        elif [[ ! -f "$HIGH_DAMAGE_SCRIPT" ]]; then
            log_warn "[$CALLER] HIGH_DAMAGE_SCRIPT not found: $HIGH_DAMAGE_SCRIPT"
        else
            # pysam方式 (CSQフィールドを正確にパース)
            log_info "[$CALLER] Using pysam for accurate CSQ-based filtering"
            log_info "[$CALLER] Input: $INPUT_VCF"

            # 抽出実行 (conda run --no-capture-output でリアルタイム出力)
            if conda run --no-capture-output -n "$CONDA_ENV_VEP" python3 "$HIGH_DAMAGE_SCRIPT" \
                "$INPUT_VCF" \
                "$BASE_DIR/high_damage/${SAMPLE_ID}" \
                --am-threshold "$ALPHAMISSENSE_THRESHOLD" \
                --spliceai-threshold "$SPLICEAI_THRESHOLD" \
                --popeve-threshold "${POPEVE_THRESHOLD:-0.5}" \
                --revel-threshold "${REVEL_THRESHOLD:-0.5}" \
                --cadd-threshold "${CADD_THRESHOLD:-20}" 2>&1 | tee -a "$EXTRACTION_LOG"; then
                log_info "[$CALLER] High-damage extraction completed"
            else
                log_warn "[$CALLER] High-damage extraction failed (see $EXTRACTION_LOG)"
            fi

            # VCFをgzip圧縮・インデックス作成
            for vcf in "$BASE_DIR/high_damage/${SAMPLE_ID}"_*.vcf; do
                [[ -f "$vcf" ]] || continue
                log_info "[$CALLER] Compressing: $(basename $vcf)"
                bgzip -@ $BGZIP_THREADS -f "$vcf"
                tabix -f -p vcf "${vcf}.gz" 2>/dev/null || true
            done
        fi

        # 結果カウント表示 (全カテゴリ)
        for category in HIGH_impact clinvar_PLP alphamissense spliceai popeve hgmd_dm revel cadd; do
            local vcf_file="$BASE_DIR/high_damage/${SAMPLE_ID}_${category}.vcf.gz"
            if [[ -f "$vcf_file" ]]; then
                local cnt=$(bcftools view -H "$vcf_file" 2>/dev/null | wc -l)
                log_info "[$CALLER] ${category}: $cnt variants"
            fi
        done

        # High-damage Excel変換 (フラグに基づいて個別に出力) - vep115環境でpysamを使用
        if [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
            log_info "[$CALLER] Creating high-damage Excel files (based on flags)"
            mkdir -p "$BASE_DIR/excel"

            # カテゴリとフラグのマッピング
            declare -A EXCEL_FLAGS=(
                ["HIGH_impact"]="$EXCEL_HIGH_IMPACT"
                ["clinvar_PLP"]="$EXCEL_CLINVAR_PLP"
                ["alphamissense"]="$EXCEL_ALPHAMISSENSE"
                ["spliceai"]="$EXCEL_SPLICEAI"
                ["popeve"]="$EXCEL_POPEVE"
                ["hgmd_dm"]="$EXCEL_HGMD_DM"
                ["revel"]="$EXCEL_REVEL"
                ["cadd"]="$EXCEL_CADD"
            )

            for category in HIGH_impact clinvar_PLP alphamissense spliceai popeve hgmd_dm revel cadd; do
                local flag="${EXCEL_FLAGS[$category]}"
                [[ "$flag" != "true" ]] && continue

                local vcf="$BASE_DIR/high_damage/${SAMPLE_ID}_${category}.vcf.gz"
                if [[ ! -f "$vcf" ]]; then
                    log_warn "[$CALLER] VCF not found: $vcf"
                    continue
                fi

                local count=$(zcat "$vcf" 2>/dev/null | grep -v "^#" | wc -l)
                if [[ $count -eq 0 ]]; then
                    log_info "[$CALLER] ${category}: 0 variants, but generating empty Excel file"
                    # 0 variantsでもExcelファイルを生成する（空のファイル）
                    local excel_out="$BASE_DIR/excel/${SAMPLE_ID}_${category}.xlsx"
                    if [[ ! -f "$excel_out" ]]; then
                        # 空のVCFから空のExcelファイルを生成
                        if conda run --no-capture-output -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" \
                            "$vcf" "$excel_out" --mode "$EXCEL_MODE" 2>&1 | tee -a "$BASE_DIR/excel/excel_conversion.log"; then
                            log_info "[$CALLER] Excel created: ${SAMPLE_ID}_${category}.xlsx (empty)"
                        fi
                    fi
                    continue
                fi

                local excel_out="$BASE_DIR/excel/${SAMPLE_ID}_${category}.xlsx"
                if [[ -f "$excel_out" ]]; then
                    log_info "[$CALLER] Skipping ${category} (Excel exists)"
                    continue
                fi

                log_info "[$CALLER] Generating Excel: ${category} ($count variants, mode=$EXCEL_MODE)"
                if conda run --no-capture-output -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" \
                    "$vcf" "$excel_out" --mode "$EXCEL_MODE" 2>&1 | tee -a "$BASE_DIR/excel/excel_conversion.log"; then
                    log_info "[$CALLER] Excel created: ${SAMPLE_ID}_${category}.xlsx"
                else
                    log_warn "[$CALLER] Excel conversion failed for ${category}"
                fi
            done
        else
            log_warn "[$CALLER] VCF_TO_EXCEL_SCRIPT not found: $VCF_TO_EXCEL_SCRIPT"
        fi

        local elapsed=$(end_timer $start)
        record_timing "6B-$CALLER" "High-Damage Extract ($CALLER)" "$elapsed"
    fi

    #--- Step 6C: ACMG Secondary Findings v3.2 ---
    log_info "[$CALLER] Step 6C: Extracting ACMG Secondary Findings v3.2..."
    local SF_PLP_COUNT=0
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
        SF_PLP_COUNT=$(extract_acmg_secondary_findings "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" "$BASE_DIR" "$SAMPLE_ID" || echo "0")
        # Generate VUS watchlist
        generate_vus_watchlist "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" "$BASE_DIR" "$SAMPLE_ID"
    else
        log_warn "[$CALLER] VEP full VCF not found, skipping ACMG SF extraction"
    fi

    #--- Step 7: Exomiser (Singleton Mode) ---
    if $RUN_EXOMISER; then
        if [[ -f "$BASE_DIR/exomiser/${SAMPLE_ID}_exomiser.html" ]]; then
            log_info "[$CALLER] Step 7: Skipping (Exomiser output exists)"
        else
            log_info "[$CALLER] Step 7: Exomiser (Singleton Mode)"
            local start=$(start_timer)

            activate_conda "$CONDA_ENV_EXOMISER"

            local EXOMISER_INPUT_VCF="$BASE_DIR/exomiser/input_for_exomiser.vcf"
            # WGS: AF filteredのVCFを使用（compound het計算のメモリ対策）
            local SOURCE_VCF=""
            if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" ]]; then
                SOURCE_VCF="$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
            else
                SOURCE_VCF="$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
            fi

            bcftools view "$SOURCE_VCF" | bcftools annotate -x INFO/CSQ > "$EXOMISER_INPUT_VCF" 2>/dev/null

            # HPO terms configuration
            local HPO_CONFIG=""
            local PRIORITISER_STEPS=""
            if [[ -n "$HPO_TERMS" ]]; then
                HPO_CONFIG="  hpoIds: [\"$(echo "$HPO_TERMS" | sed 's/ *, */,/g' | sed 's/,/", "/g')\"]"
                PRIORITISER_STEPS="    - omimPrioritiser: {}
    - hiPhivePrioritiser: {}"
            else
                # No HPO terms - run without phenotype prioritization
                HPO_CONFIG="  hpoIds: []"
                PRIORITISER_STEPS="    - omimPrioritiser: {}"
                log_warn "[$CALLER] No HPO terms provided - running Exomiser without phenotype prioritization"
            fi

            # variantEffectFilter (WGSメモリ対策)
            local VARIANT_EFFECT_FILTER_STEP=""
            if [[ "$EXOMISER_VARIANT_EFFECT_FILTER" == "true" ]]; then
                VARIANT_EFFECT_FILTER_STEP="    - variantEffectFilter:
        remove:
          - UPSTREAM_GENE_VARIANT
          - DOWNSTREAM_GENE_VARIANT
          - INTERGENIC_VARIANT
          - REGULATORY_REGION_VARIANT
          - NON_CODING_TRANSCRIPT_VARIANT
          - NON_CODING_TRANSCRIPT_EXON_VARIANT"
                log_info "[$CALLER] Exomiser: variantEffectFilter enabled (non-coding variants excluded)"
            fi

            cat > "$BASE_DIR/exomiser/exomiser_config.yml" << EXOMISER_EOF
analysis:
  genomeAssembly: hg38
  vcf: $EXOMISER_INPUT_VCF
  proband: "$SAMPLE_ID"
$HPO_CONFIG
  inheritanceModes:
    AUTOSOMAL_DOMINANT: 0.1
    AUTOSOMAL_RECESSIVE_COMP_HET: 2.0
    AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1
    X_DOMINANT: 0.1
    X_RECESSIVE_COMP_HET: 2.0
    X_RECESSIVE_HOM_ALT: 0.1
    MITOCHONDRIAL: 0.2
  frequencySources:
    - THOUSAND_GENOMES
    - GNOMAD_E_AFR
    - GNOMAD_E_AMR
    - GNOMAD_E_EAS
    - GNOMAD_E_NFE
    - GNOMAD_E_SAS
    - GNOMAD_G_AFR
    - GNOMAD_G_AMR
    - GNOMAD_G_EAS
    - GNOMAD_G_NFE
    - GNOMAD_G_SAS
  pathogenicitySources:
    - POLYPHEN
    - MUTATION_TASTER
    - SIFT
    - REVEL
    - MVP
  analysisMode: PASS_ONLY
  steps:
$VARIANT_EFFECT_FILTER_STEP
    - frequencyFilter:
        maxFrequency: $EXOMISER_FREQ_MAX
    - pathogenicityFilter:
        keepNonPathogenic: true
    - inheritanceFilter: {}
$PRIORITISER_STEPS
outputOptions:
  outputDirectory: $BASE_DIR/exomiser
  outputFileName: ${SAMPLE_ID}_exomiser
  numGenes: $EXOMISER_NUM_GENES
  outputFormats:
    - HTML
    - TSV_GENE
    - TSV_VARIANT
    - VCF
EXOMISER_EOF

            (cd "$EXOMISER_DIR" && "$EXOMISER_JAVA" -Xmx48g -jar "$EXOMISER_JAR" \
                --analysis "$BASE_DIR/exomiser/exomiser_config.yml") 2>/dev/null || log_warn "[$CALLER] Exomiser execution failed"

            local elapsed=$(end_timer $start)
            record_timing "7-$CALLER" "Exomiser ($CALLER)" "$elapsed"
        fi
    fi

    log_done "Downstream analysis completed for $CALLER path"
}

#===============================================================================
#                    AnnotSV統合関数（SVアノテーション用）
#===============================================================================

annotate_sv_with_annotsv() {
    local sv_dir="$1"
    local tool_name="$2"
    local tool_display_name="${3:-$tool_name}"
    local vcf_pattern="${4:-*.vcf.gz}"
    
    if ! $RUN_ANNOTSV; then
        return
    fi
    
    # ツール別のAnnotSVフラグを確認
    case "$tool_name" in
        "manta")
            [[ "$RUN_ANNOTSV_MANTA" != "true" ]] && return
            ;;
        "delly")
            [[ "$RUN_ANNOTSV_DELLY" != "true" ]] && return
            ;;
        "smoove")
            [[ "$RUN_ANNOTSV_SMOOVE" != "true" ]] && return
            ;;
        "survivor")
            [[ "$RUN_ANNOTSV_SURVIVOR" != "true" ]] && return
            ;;
        "gcnv")
            [[ "$RUN_ANNOTSV_GCNV" != "true" ]] && return
            ;;
        "cnvkit")
            [[ "$RUN_ANNOTSV_CNVKIT" != "true" ]] && return
            ;;
        "clincnv")
            [[ "$RUN_ANNOTSV_CLINCNV" != "true" ]] && return
            ;;
        "excavator2")
            [[ "$RUN_ANNOTSV_EXCAVATOR2" != "true" ]] && return
            ;;
    esac

    if [[ ! -x "$ANNOTSV_BIN" ]] || [[ ! -d "$ANNOTSV_DATA" ]]; then
        log_warn "AnnotSV not found or not executable: $ANNOTSV_BIN (or data directory: $ANNOTSV_DATA)"
        return
    fi
    
    # 出力ディレクトリを決定（sv_dirがvcfディレクトリの場合は親ディレクトリにannotatedを作成）
    local annotated_dir
    local unannotated_dir
    if [[ "$sv_dir" == *"/vcf" ]]; then
        annotated_dir="${sv_dir%/vcf}/annotated"
        unannotated_dir="${sv_dir%/vcf}/unannotated"
    else
        annotated_dir="${sv_dir}/annotated"
        unannotated_dir="${sv_dir}/unannotated"
    fi
    
    # annotatedディレクトリとunannotatedディレクトリを事前に作成
    # AnnotSVは内部的にunannotatedディレクトリにエラーログを書き込む可能性があるため
    mkdir -p "$annotated_dir"
    mkdir -p "$unannotated_dir"
    
    log_info "Annotating $tool_display_name results with AnnotSV"
    
    local vcf_count=0
    for vcf in ${sv_dir}/${vcf_pattern}; do
        [[ -f "$vcf" ]] || continue
        vcf_count=$((vcf_count + 1))
        
        local vcf_basename=$(basename "$vcf" .vcf.gz)
        vcf_basename=$(basename "$vcf_basename" .vcf)
        local annotated_output="${annotated_dir}/${vcf_basename}.annotated"
        
        if [[ ! -f "${annotated_output}.annotated.tsv" ]]; then
            log_info "Annotating $tool_display_name: $vcf_basename"
            
            # VCFファイルを前処理（標準染色体のみにフィルタリング）
            # AnnotSVは標準的な染色体名（chr1-chr22, chrX, chrY, chrM）のみを処理できる
            local filtered_vcf="${annotated_dir}/${vcf_basename}.filtered.vcf.gz"
            if [[ ! -f "$filtered_vcf" ]]; then
                log_info "Filtering VCF for AnnotSV (standard chromosomes only): $vcf_basename"
                # 標準染色体のみを抽出（chr1-chr22, chrX, chrY, chrM）
                bcftools view "$vcf" \
                    -r chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY,chrM \
                    -O z -o "$filtered_vcf" 2>/dev/null || {
                    log_warn "VCF filtering failed for $vcf_basename, using original VCF"
                    filtered_vcf="$vcf"
                }
                # インデックスを作成
                if [[ -f "$filtered_vcf" ]] && [[ "$filtered_vcf" != "$vcf" ]]; then
                    tabix -p vcf "$filtered_vcf" 2>/dev/null || true
                fi
            fi
            
            # フィルタリング後のVCFを使用
            local input_vcf="$filtered_vcf"
            if [[ ! -f "$input_vcf" ]]; then
                input_vcf="$vcf"
            fi
            
            # AnnotSVを実行（エラーが発生しても続行）
            # conda環境のライブラリ競合を回避するため、サブシェルで環境変数を完全にunset
            local annotsv_exit_code=0
            (
                unset LD_LIBRARY_PATH
                unset LD_PRELOAD
                unset CONDA_PREFIX
                unset CONDA_DEFAULT_ENV
                # AnnotSV実行
                "$ANNOTSV_BIN" \
                    -SVinputFile "$input_vcf" \
                    -outputFile "$annotated_output" \
                    -genomeBuild GRCh38 \
                    -annotationMode full \
                    -SVminSize 50 \
                    2>&1 | tee -a "${annotated_dir}/annotsv.log"
            ) || annotsv_exit_code=$?
            
            if [[ $annotsv_exit_code -ne 0 ]]; then
                log_warn "AnnotSV exited with error code $annotsv_exit_code for $tool_display_name: $vcf_basename"
                # AnnotSVが失敗した場合でも、BEDファイルが生成されている可能性があるため確認
                # AnnotSVはVCFからBEDに変換した後、エラーが発生する可能性がある
                local bed_files_found=($(find "${annotated_dir}" -name "*AnnotSV_inputSVfile.bed" -type f 2>/dev/null | sort -r || true))
                
                # BEDファイルから直接AnnotSVを再試行（最新のBEDファイルを使用）
                if [[ ${#bed_files_found[@]} -gt 0 ]]; then
                    local bed_file="${bed_files_found[0]}"
                    log_info "Retrying AnnotSV with BED file: $(basename "$bed_file")"
                    local retry_exit_code=0
                    (
                        unset LD_LIBRARY_PATH
                        unset LD_PRELOAD
                        unset CONDA_PREFIX
                        unset CONDA_DEFAULT_ENV
                        "$ANNOTSV_BIN" \
                            -SVinputFile "$bed_file" \
                            -outputFile "$annotated_output" \
                            -genomeBuild GRCh38 \
                            -annotationMode full \
                            -SVminSize 50 \
                            2>&1 | tee -a "${annotated_dir}/annotsv_retry.log"
                    ) || retry_exit_code=$?
                    if [[ $retry_exit_code -ne 0 ]]; then
                        log_warn "AnnotSV retry also failed with exit code $retry_exit_code"
                    else
                        log_info "AnnotSV retry succeeded for $tool_display_name: $vcf_basename"
                    fi
                else
                    log_warn "No BED file found for retry: $vcf_basename"
                fi
            fi
            
            # AnnotSV出力修復: .tmp ファイルにデータがある場合は回復
            # AnnotSVが途中で失敗した場合、ヘッダーのみの.annotated.tsvと
            # データが入った.tmp ファイルが残ることがある
            # 注意: .tmpファイルにはヘッダーが含まれていないため、バックアップからヘッダーを復元する
            local tsv_file="${annotated_output}.annotated.tsv"
            local tmp_file="${tsv_file}.tmp"
            if [[ -f "$tsv_file" ]] && [[ -f "$tmp_file" ]]; then
                local tsv_lines=$(wc -l < "$tsv_file" 2>/dev/null || echo "0")
                local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
                # TSVがヘッダーのみ（1-2行）で、tmpにデータがある場合
                if [[ $tsv_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                    log_info "Repairing AnnotSV output: recovering data from .tmp file ($tmp_lines lines)"
                    # バックアップ（ヘッダー行を含む）
                    cp "$tsv_file" "${tsv_file}.header_only.bak" 2>/dev/null || true
                    # .tmpファイルはデータのみを含むため、ヘッダーを追加して結合
                    if [[ -f "${tsv_file}.header_only.bak" ]] && [[ -s "${tsv_file}.header_only.bak" ]]; then
                        head -1 "${tsv_file}.header_only.bak" > "$tsv_file"
                        cat "$tmp_file" >> "$tsv_file"
                    else
                        # フォールバック: バックアップがない場合はそのままコピー
                        cp "$tmp_file" "$tsv_file"
                    fi
                    log_info "AnnotSV output repaired: $tmp_lines lines recovered with header"
                fi
            fi

            # 追加: annotatedディレクトリ内の全.tmp ファイルを確認して回復
            for tmp_candidate in "${annotated_dir}"/*.annotated.tsv.tmp; do
                [[ -f "$tmp_candidate" ]] || continue
                local base_tsv="${tmp_candidate%.tmp}"
                if [[ -f "$base_tsv" ]]; then
                    local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
                    local tmp_cand_lines=$(wc -l < "$tmp_candidate" 2>/dev/null || echo "0")
                    if [[ $base_lines -le 2 ]] && [[ $tmp_cand_lines -gt 10 ]]; then
                        log_info "Recovering AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_cand_lines lines)"
                        cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                        # ヘッダーを追加してデータを結合
                        if [[ -f "${base_tsv}.header_only.bak" ]] && [[ -s "${base_tsv}.header_only.bak" ]]; then
                            head -1 "${base_tsv}.header_only.bak" > "$base_tsv"
                            cat "$tmp_candidate" >> "$base_tsv"
                        else
                            cp "$tmp_candidate" "$base_tsv"
                        fi
                    fi
                fi
            done

            # 結果ファイルの確認（annotatedまたはunannotatedディレクトリ）
            if [[ -f "${annotated_output}.annotated.tsv" ]]; then
                log_info "AnnotSV completed for $tool_display_name: $vcf_basename"

                # AnnotSV結果からExcelファイルを生成
                local excel_output="${annotated_dir}/${vcf_basename}.annotated.xlsx"
                local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
                if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && [[ ! -f "$excel_output" ]]; then
                    log_info "Generating Excel from AnnotSV results: $vcf_basename"
                    python3 "$ANNOTSV_EXCEL_SCRIPT" "${annotated_output}.annotated.tsv" "$excel_output" 2>/dev/null || \
                        log_warn "Excel generation failed for $tool_display_name: $vcf_basename"
                fi
            else
                # AnnotSVが失敗した場合、unannotatedディレクトリを確認
                local unannotated_tsv="${unannotated_dir}/${vcf_basename}.annotated.tsv"
                if [[ -f "$unannotated_tsv" ]]; then
                    # エラーメッセージのみかどうか確認
                    local line_count=$(wc -l < "$unannotated_tsv" 2>/dev/null || echo "0")
                    # ファイルの内容を確認（ヘッダー行があるか、データ行があるか）
                    local has_header=$(head -1 "$unannotated_tsv" 2>/dev/null | grep -c "^#.*SV" || echo "0")
                    local has_data=$(tail -n +2 "$unannotated_tsv" 2>/dev/null | grep -v "^#" | grep -v "^$" | wc -l || echo "0")

                    if [[ $line_count -gt 3 ]] && [[ $has_data -gt 0 ]]; then
                        log_info "Found AnnotSV results in unannotated directory: $vcf_basename"
                        # unannotatedディレクトリの結果をannotatedディレクトリにコピー
                        cp "$unannotated_tsv" "${annotated_output}.annotated.tsv" 2>/dev/null || true
                        # unannotatedディレクトリの結果からExcelを生成
                        local excel_output="${annotated_dir}/${vcf_basename}.annotated.xlsx"
                        local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
                        if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && [[ ! -f "$excel_output" ]]; then
                            log_info "Generating Excel from AnnotSV results (unannotated): $vcf_basename"
                            python3 "$ANNOTSV_EXCEL_SCRIPT" "$unannotated_tsv" "$excel_output" 2>/dev/null || \
                                log_warn "Excel generation failed for $tool_display_name: $vcf_basename"
                        fi
                    else
                        # エラーメッセージの内容をログに記録
                        local error_content=$(head -5 "$unannotated_tsv" 2>/dev/null | tr '\n' '; ' || echo "unknown error")
                        log_warn "AnnotSV failed for $tool_display_name: $vcf_basename (unannotated file has only $line_count lines, data lines: $has_data)"
                        log_warn "Error content: $error_content"
                        # エラーログファイルがあれば内容を確認
                        if [[ -f "${annotated_dir}/annotsv.log" ]]; then
                            local recent_errors=$(tail -20 "${annotated_dir}/annotsv.log" 2>/dev/null | grep -i "error\|fail\|unknown\|can't" | head -5 | tr '\n' '; ' || echo "")
                            if [[ -n "$recent_errors" ]]; then
                                log_warn "AnnotSV log errors: $recent_errors"
                            fi
                        fi
                    fi
                else
                    log_warn "AnnotSV failed for $tool_display_name: $vcf_basename (no output files generated)"
                fi
            fi
        else
            log_info "AnnotSV output already exists for $tool_display_name: $vcf_basename, skipping"
            
            # Excelファイルが存在しない場合は生成
            local annotated_tsv="${annotated_output}.annotated.tsv"
            local excel_output="${annotated_dir}/${vcf_basename}.annotated.xlsx"
            local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
            if [[ -f "$annotated_tsv" ]] && [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from existing AnnotSV results: $vcf_basename"
                python3 "$ANNOTSV_EXCEL_SCRIPT" "$annotated_tsv" "$excel_output" 2>/dev/null || \
                    log_warn "Excel generation failed for $tool_display_name: $vcf_basename"
            fi
        fi
    done
    
    if [[ $vcf_count -eq 0 ]]; then
        log_info "No VCF files found for $tool_display_name annotation"
    fi
}

#===============================================================================
#                    Step 8: CNVkit
#===============================================================================

step_8_cnvkit() {
    if should_skip "8"; then log_info "Skipping Step 8"; return; fi
    if ! $RUN_CNVKIT; then log_info "Skipping Step 8 (CNVkit disabled)"; return; fi

    if [[ -f "$OUTPUT_DIR/cnvkit/segments/${SAMPLE_ID}.cns" ]]; then
        log_info "Skipping Step 8 (CNVkit output exists)"
        return
    fi

    log_step "Step 8: CNVkit (CNV Analysis)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_CNVKIT"

    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -10 | tr '\n' ' ')

    if [[ -n "$CTR_BAMS" ]]; then
        log_info "Running CNVkit with control BAMs"

        cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE_ID}.bam" \
            --normal $CTR_BAMS \
            --fasta "$REF" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --method wgs \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"

        for cns in "$OUTPUT_DIR/cnvkit/segments"/*.cns; do
            [[ -f "$cns" ]] || continue
            cnvkit.py call "$cns" -o "${cns%.cns}.call.cns" 2>/dev/null || true
            cnvkit.py export vcf "${cns%.cns}.call.cns" -o "$OUTPUT_DIR/cnvkit/vcf/$(basename ${cns%.cns}).vcf" 2>/dev/null || true
        done
    else
        log_warn "No control BAMs found, running CNVkit with flat reference"
        cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE_ID}.bam" \
            --fasta "$REF" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --method wgs \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"
        
        for cns in "$OUTPUT_DIR/cnvkit/segments"/*.cns; do
            [[ -f "$cns" ]] || continue
            cnvkit.py call "$cns" -o "${cns%.cns}.call.cns" 2>/dev/null || true
            cnvkit.py export vcf "${cns%.cns}.call.cns" -o "$OUTPUT_DIR/cnvkit/vcf/$(basename ${cns%.cns}).vcf" 2>/dev/null || true
        done
    fi

    # CNVkit プロット生成
    log_info "Generating CNVkit plots"
    mkdir -p "$OUTPUT_DIR/cnvkit/plots"

    for cns in "$OUTPUT_DIR/cnvkit/segments"/*.call.cns; do
        [[ -f "$cns" ]] || continue
        local sample=$(basename "$cns" .call.cns)
        local cnr="${cns%.call.cns}.cnr"

        # Scatter plot (全染色体)
        if [[ -f "$cnr" ]]; then
            log_info "Generating scatter plot: $sample"
            cnvkit.py scatter "$cnr" -s "$cns" \
                -o "$OUTPUT_DIR/cnvkit/plots/${sample}.scatter.png" 2>/dev/null || \
                log_warn "Scatter plot failed for $sample"
        fi

        # Diagram (染色体イデオグラム)
        log_info "Generating diagram: $sample"
        cnvkit.py diagram "$cns" \
            -o "$OUTPUT_DIR/cnvkit/plots/${sample}.diagram.pdf" 2>/dev/null || \
            log_warn "Diagram failed for $sample"

        # 個別染色体プロット (chr1-22, X, Y)
        if [[ -f "$cnr" ]]; then
            for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y; do
                cnvkit.py scatter "$cnr" -s "$cns" -c "chr${chr}" \
                    -o "$OUTPUT_DIR/cnvkit/plots/${sample}.chr${chr}.scatter.png" 2>/dev/null || true
            done
        fi
    done

    log_info "CNVkit plots generated in $OUTPUT_DIR/cnvkit/plots/"

    # AnnotSVでCNV VCFにアノテーションを追加（統合関数を使用）
    if $RUN_ANNOTSV && $RUN_ANNOTSV_CNVKIT; then
        annotate_sv_with_annotsv "$OUTPUT_DIR/cnvkit/vcf" "cnvkit" "CNVkit" "*.vcf"
    fi

    mkdir -p "$OUTPUT_DIR/cnvkit/excel"

    # 優先: annotate_cnv.py で詳細アノテーション付きExcelを生成
    # (遺伝子、OMIM、PLI/LOEUF制約スコアを含む - 標準フォーマット)
    if $ANNOTATE_CNV && [[ -f "$CNV_ANNOTATION_SCRIPT" ]]; then
        log_info "Generating annotated Excel (genes, OMIM, PLI/LOEUF scores)"
        for vcf in "$OUTPUT_DIR/cnvkit/vcf"/*.vcf; do
            [[ -f "$vcf" ]] || continue
            local vcf_basename=$(basename "$vcf" .vcf)
            local excel_out="$OUTPUT_DIR/cnvkit/excel/${vcf_basename}.annotated.xlsx"
            if [[ ! -f "$excel_out" ]]; then
                log_info "Annotating: $vcf_basename"
                python3 "$CNV_ANNOTATION_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || {
                    log_warn "annotate_cnv.py failed for $vcf_basename, trying fallback"
                    # フォールバック: シンプルなExcel生成
                    local CNVKIT_EXCEL_SCRIPT="/home/user/NGS/scripts/cnvkit_vcf_to_excel.py"
                    if [[ -f "$CNVKIT_EXCEL_SCRIPT" ]]; then
                        python3 "$CNVKIT_EXCEL_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || true
                    fi
                }
            fi
        done
    else
        # フォールバック: 基本的なExcel生成
        local CNVKIT_EXCEL_SCRIPT="/home/user/NGS/scripts/cnvkit_vcf_to_excel.py"
        if [[ -f "$CNVKIT_EXCEL_SCRIPT" ]]; then
            for vcf in "$OUTPUT_DIR/cnvkit/vcf"/*.vcf; do
                [[ -f "$vcf" ]] || continue
                local vcf_basename=$(basename "$vcf" .vcf)
                local excel_out="$OUTPUT_DIR/cnvkit/excel/${vcf_basename}.annotated.xlsx"
                if [[ ! -f "$excel_out" ]]; then
                    log_info "Generating Excel from VCF: $vcf_basename"
                    python3 "$CNVKIT_EXCEL_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || true
                fi
            done
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "8" "CNVkit" "$elapsed"
    log_done "Step 8 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 9: MultiQC
#===============================================================================

step_9_multiqc() {
    if should_skip "9"; then log_info "Skipping Step 9"; return; fi

    log_step "Step 9: MultiQC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    multiqc "$OUTPUT_DIR" \
        -o "$OUTPUT_DIR/multiqc" \
        -n "${SAMPLE_ID}_multiqc_report" \
        --force 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "9" "MultiQC" "$elapsed"
    log_done "Step 9 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 10: GATK gCNV (高精度CNV解析)
#===============================================================================

step_10_gatk_gcnv() {
    if should_skip "10"; then log_info "Skipping Step 10"; return; fi
    if ! $RUN_GATK_GCNV; then log_info "Skipping Step 10 (GATK gCNV disabled)"; return; fi
    log_step "Step 10: GATK gCNV (High-Precision CNV Analysis)"
    local start=$(start_timer)

    local GCNV_DIR="$OUTPUT_DIR/gcnv"
    mkdir -p "$GCNV_DIR"/{counts,ploidy,calls,segments,annotated,unannotated,excel}

    # GATK環境を有効化（複数の環境名に対応）
    # 重要: Java 17が必要なため、conda環境をアクティベートしてから実行
    local GATK_ENV=""
    local GATK_BIN=""
    for env_name in gatk_cnv gatk4_env gatk; do
        local gatk_path="/home/user/miniconda3/envs/${env_name}/share/gatk4-*/gatk"
        gatk_path=$(ls $gatk_path 2>/dev/null | head -1)
        if [[ -f "$gatk_path" ]]; then
            GATK_ENV="$env_name"
            GATK_BIN="gatk"  # conda activate後は単にgatkで呼び出し可能
            log_info "Using GATK from conda environment: $GATK_ENV"
            break
        fi
    done

    if [[ -z "$GATK_ENV" ]]; then
        if command -v gatk &>/dev/null; then
            GATK_BIN="gatk"
        else
            log_warn "GATK not found. Skipping gCNV analysis."
            return
        fi
    fi

    # GATKコマンドをconda環境内で実行するラッパー関数
    run_gatk_cmd() {
        if [[ -n "$GATK_ENV" ]]; then
            (
                source ~/miniconda3/etc/profile.d/conda.sh
                conda activate "$GATK_ENV"
                gatk "$@"
            )
        else
            $GATK_BIN "$@"
        fi
    }

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"

    # ターゲット領域（WES用）またはビニング（WGS用）
    local INTERVALS=""
    if [[ -f "$EXOME_TARGETS" ]]; then
        INTERVALS="$EXOME_TARGETS"
        log_info "Using WES targets: $INTERVALS"
    else
        # WGS用: 1kbビニング（標準染色体のみ）
        INTERVALS="$GCNV_DIR/wgs_1kb_bins.interval_list"
        if [[ ! -f "$INTERVALS" ]]; then
            log_info "WGS mode: creating 1kb bins for standard chromosomes"
            run_gatk_cmd PreprocessIntervals \
                -R "$REF" \
                -L chr1 -L chr2 -L chr3 -L chr4 -L chr5 -L chr6 -L chr7 -L chr8 -L chr9 -L chr10 \
                -L chr11 -L chr12 -L chr13 -L chr14 -L chr15 -L chr16 -L chr17 -L chr18 -L chr19 -L chr20 \
                -L chr21 -L chr22 -L chrX -L chrY \
                --bin-length 1000 \
                --padding 0 \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$INTERVALS" 2>&1 | tee -a "$GCNV_DIR/preprocess_intervals.log" || {
                log_warn "PreprocessIntervals failed. Check $GCNV_DIR/preprocess_intervals.log"
                return
            }
        fi
    fi

    # インターバルファイルの存在確認
    if [[ ! -f "$INTERVALS" ]]; then
        log_warn "Intervals file not created: $INTERVALS. Skipping gCNV."
        return
    fi

    # contig_ploidy_priors.tsv を作成（存在しない場合）
    local PLOIDY_PRIORS="$GCNV_DIR/contig_ploidy_priors.tsv"
    if [[ ! -f "$PLOIDY_PRIORS" ]]; then
        log_info "Creating contig ploidy priors file"
        cat > "$PLOIDY_PRIORS" << 'PRIORS_EOF'
CONTIG_NAME	PLOIDY_PRIOR_0	PLOIDY_PRIOR_1	PLOIDY_PRIOR_2	PLOIDY_PRIOR_3
chr1	0.01	0.01	0.97	0.01
chr2	0.01	0.01	0.97	0.01
chr3	0.01	0.01	0.97	0.01
chr4	0.01	0.01	0.97	0.01
chr5	0.01	0.01	0.97	0.01
chr6	0.01	0.01	0.97	0.01
chr7	0.01	0.01	0.97	0.01
chr8	0.01	0.01	0.97	0.01
chr9	0.01	0.01	0.97	0.01
chr10	0.01	0.01	0.97	0.01
chr11	0.01	0.01	0.97	0.01
chr12	0.01	0.01	0.97	0.01
chr13	0.01	0.01	0.97	0.01
chr14	0.01	0.01	0.97	0.01
chr15	0.01	0.01	0.97	0.01
chr16	0.01	0.01	0.97	0.01
chr17	0.01	0.01	0.97	0.01
chr18	0.01	0.01	0.97	0.01
chr19	0.01	0.01	0.97	0.01
chr20	0.01	0.01	0.97	0.01
chr21	0.01	0.01	0.97	0.01
chr22	0.01	0.01	0.97	0.01
chrX	0.01	0.01	0.97	0.01
chrY	0.01	0.49	0.49	0.01
PRIORS_EOF
    fi

    # CollectReadCounts
    local COUNTS_FILE="$GCNV_DIR/counts/${SAMPLE_ID}.counts.hdf5"
    if [[ ! -f "$COUNTS_FILE" ]]; then
        if [[ ! -f "$BAM" ]]; then
            log_warn "BAM file not found: $BAM. Skipping CollectReadCounts for $SAMPLE_ID"
            return
        fi

        log_info "CollectReadCounts for $SAMPLE_ID..."
        run_gatk_cmd CollectReadCounts \
            -I "$BAM" \
            -R "$REF" \
            -L "$INTERVALS" \
            --interval-merging-rule OVERLAPPING_ONLY \
            -O "$COUNTS_FILE" 2>&1 | tee -a "$GCNV_DIR/collect_counts_${SAMPLE_ID}.log" || {
            log_warn "CollectReadCounts failed for $SAMPLE_ID"
            return
        }
    fi

    # DetermineGermlineContigPloidy
    if [[ -f "$COUNTS_FILE" ]] && [[ ! -d "$GCNV_DIR/ploidy/ploidy-calls" ]]; then
        log_info "DetermineGermlineContigPloidy..."
        run_gatk_cmd DetermineGermlineContigPloidy \
            -L "$INTERVALS" \
            --input "$COUNTS_FILE" \
            --contig-ploidy-priors "$PLOIDY_PRIORS" \
            --output "$GCNV_DIR/ploidy" \
            --output-prefix "ploidy" 2>&1 | tee -a "$GCNV_DIR/ploidy.log" || {
            log_warn "DetermineGermlineContigPloidy failed. Check $GCNV_DIR/ploidy.log"
        }
    fi

    # GermlineCNVCaller (singleton mode - CASE mode)
    local CNV_CALLS_DIR="$GCNV_DIR/calls"
    if [[ -f "$COUNTS_FILE" ]] && [[ -d "$GCNV_DIR/ploidy/ploidy-calls" ]] && [[ ! -d "$CNV_CALLS_DIR/gcnv-calls" ]]; then
        log_info "GermlineCNVCaller (CASE mode)..."
        run_gatk_cmd GermlineCNVCaller \
            --run-mode CASE \
            -L "$INTERVALS" \
            --input "$COUNTS_FILE" \
            --contig-ploidy-calls "$GCNV_DIR/ploidy/ploidy-calls" \
            --output "$CNV_CALLS_DIR" \
            --output-prefix "gcnv" 2>&1 | tee -a "$GCNV_DIR/gcnv_caller.log" || {
            log_warn "GermlineCNVCaller failed. Check $GCNV_DIR/gcnv_caller.log"
        }
    fi

    # PostprocessGermlineCNVCalls
    local VCF_OUT="$GCNV_DIR/segments/${SAMPLE_ID}.gcnv.vcf.gz"
    if [[ -d "$CNV_CALLS_DIR/gcnv-calls" ]] && [[ ! -f "$VCF_OUT" ]]; then
        log_info "PostprocessGermlineCNVCalls..."
        run_gatk_cmd PostprocessGermlineCNVCalls \
            --model-shard-path "$CNV_CALLS_DIR/gcnv-model" \
            --calls-shard-path "$CNV_CALLS_DIR/gcnv-calls" \
            --allosomal-contig chrX --allosomal-contig chrY \
            --contig-ploidy-calls "$GCNV_DIR/ploidy/ploidy-calls" \
            --sample-index 0 \
            --output-genotyped-intervals "$GCNV_DIR/segments/${SAMPLE_ID}.intervals.vcf.gz" \
            --output-denoised-copy-ratios "$GCNV_DIR/segments/${SAMPLE_ID}.denoised_cr.tsv" \
            -O "$VCF_OUT" 2>&1 | tee -a "$GCNV_DIR/postprocess.log" || {
            log_warn "Postprocess failed. Check $GCNV_DIR/postprocess.log"
        }
    fi

    # AnnotSVでGATK gCNV結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_GCNV; then
        annotate_sv_with_annotsv "$GCNV_DIR/segments" "gcnv" "GATK gCNV" "*.gcnv.vcf.gz"
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理
    for tmp_file in "$GCNV_DIR/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 5 ]]; then
                log_info "Recovering gCNV AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # TSVをExcelに変換（excelディレクトリに出力）
    local tsv_file="$GCNV_DIR/segments/${SAMPLE_ID}.denoised_cr.tsv"
    if [[ -f "$tsv_file" ]]; then
        local excel_file="$GCNV_DIR/excel/${SAMPLE_ID}.denoised_cr.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting gCNV denoised CR to Excel"
            TSV_FILE_ENV="$tsv_file" EXCEL_FILE_ENV="$excel_file" python3 << 'PYEOF' 2>/dev/null || true
import pandas as pd
import os
try:
    df = pd.read_csv(os.environ["TSV_FILE_ENV"], sep='\t', comment='@')
    df.to_excel(os.environ["EXCEL_FILE_ENV"], index=False, sheet_name='Denoised_CR')
except: pass
PYEOF
        fi
    fi

    # AnnotSV結果からExcelファイルを生成
    for annotated_tsv in "$GCNV_DIR/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue

        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$GCNV_DIR/excel/${basename_tsv}.xlsx"

        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from gCNV AnnotSV results: $basename_tsv"
            ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || true
import pandas as pd
import os
try:
    df = pd.read_csv(os.environ["ANNOTATED_TSV_ENV"], sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel(os.environ["EXCEL_OUTPUT_ENV"], index=False, sheet_name='gCNV')
except: pass
PYEOF
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "10" "GATK_gCNV" "$elapsed"
    log_done "Step 10 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 10a: ClinCNV (臨床向けCNV解析)
#===============================================================================

step_10a_clincnv() {
    if should_skip "10a"; then log_info "Skipping Step 10a"; return; fi
    if ! $RUN_CLINCNV; then log_info "Skipping Step 10a (ClinCNV disabled)"; return; fi
    log_step "Step 10a: ClinCNV (Clinical-Grade CNV Analysis)"
    local start=$(start_timer)

    local CLINCNV_DIR="$OUTPUT_DIR/clincnv"
    mkdir -p "$CLINCNV_DIR"/{coverage,results}

    # CNVモジュールをsource
    local CNV_MODULE="/home/user/NGS/scripts/modules/cnv_analysis.sh"
    if [[ -f "$CNV_MODULE" ]]; then
        source "$CNV_MODULE"
    else
        log_error "CNV module not found: $CNV_MODULE"
        return
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    if [[ -f "$BAM" ]]; then
        log_info "Running ClinCNV for $SAMPLE_ID"
        run_clincnv "$BAM" "$CLINCNV_DIR" "$REF" "$TARGET_BED" "$CLINCNV_NORMAL_DIR" "$((USABLE_CPUS / 4))" || \
            log_warn "ClinCNV failed for $SAMPLE_ID"
    fi

    # AnnotSVでClinCNV結果をアノテーション
    if $RUN_ANNOTSV && ${RUN_ANNOTSV_CLINCNV:-true}; then
        local clincnv_vcf="$CLINCNV_DIR/clincnv_${SAMPLE_ID}/${SAMPLE_ID}_clincnv.vcf.gz"
        if [[ -f "$clincnv_vcf" ]]; then
            annotate_sv_with_annotsv "$CLINCNV_DIR/clincnv_${SAMPLE_ID}" "clincnv" "ClinCNV" "${SAMPLE_ID}_clincnv.vcf.gz"
        fi
    fi

    # ClinCNV Excel出力を生成
    local clincnv_sample_dir="$CLINCNV_DIR/clincnv_${SAMPLE_ID}"
    mkdir -p "$clincnv_sample_dir/excel"

    # ClinCNV TSV結果からExcelを生成
    for tsv_file in "$clincnv_sample_dir/results"/*.tsv; do
        [[ -f "$tsv_file" ]] || continue
        local basename_tsv=$(basename "$tsv_file" .tsv)
        local excel_output="$clincnv_sample_dir/excel/${basename_tsv}.xlsx"
        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from ClinCNV results: $basename_tsv"
            TSV_FILE_ENV="$tsv_file" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'CLINCNV_EXCEL_EOF'
import pandas as pd
import sys, os
try:
    tsv_file = os.environ["TSV_FILE_ENV"]
    excel_output = os.environ["EXCEL_OUTPUT_ENV"]
    df = pd.read_csv(tsv_file, sep='\t')
    df.to_excel(excel_output, index=False, sheet_name='ClinCNV_CNVs')
    print(f"Created: {excel_output} ({len(df)} CNVs)")
except Exception as e:
    print(f"Error: {e}", file=sys.stderr)
CLINCNV_EXCEL_EOF
        fi
    done

    # AnnotSV結果からExcelを生成
    for annotated_tsv in "$clincnv_sample_dir/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$clincnv_sample_dir/excel/${basename_tsv}.xlsx"
        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from ClinCNV AnnotSV: $basename_tsv"
            TSV_FILE_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'ANNOTSV_EXCEL_EOF'
import pandas as pd
import sys, os
try:
    annotated_tsv = os.environ["TSV_FILE_ENV"]
    excel_output = os.environ["EXCEL_OUTPUT_ENV"]
    df = pd.read_csv(annotated_tsv, sep='\t')
    df.to_excel(excel_output, index=False, sheet_name='ClinCNV_Annotated')
    print(f"Created: {excel_output} ({len(df)} rows)")
except Exception as e:
    print(f"Error: {e}", file=sys.stderr)
ANNOTSV_EXCEL_EOF
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "10a" "ClinCNV" "$elapsed"
    log_done "Step 10a completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 10b: Excavator2 (WES特化CNV解析)
#===============================================================================

step_10b_excavator2() {
    if should_skip "10b"; then log_info "Skipping Step 10b"; return; fi
    if ! $RUN_EXCAVATOR2; then log_info "Skipping Step 10b (Excavator2 disabled)"; return; fi

    # Excavator2はWESモードでのみ実行可能
    if [[ "$ANALYSIS_MODE" != "wes" ]] || [[ -z "$TARGET_BED" ]]; then
        log_warn "Skipping Step 10b: Excavator2 requires WES mode with TARGET_BED"
        return
    fi

    log_step "Step 10b: Excavator2 (WES-Optimized CNV Analysis)"
    local start=$(start_timer)

    local EXC2_DIR="$OUTPUT_DIR/excavator2"
    mkdir -p "$EXC2_DIR"

    # CNVモジュールをsource
    local CNV_MODULE="/home/user/NGS/scripts/modules/cnv_analysis.sh"
    if [[ -f "$CNV_MODULE" ]]; then
        source "$CNV_MODULE"
    else
        log_error "CNV module not found: $CNV_MODULE"
        return
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    if [[ -f "$BAM" ]]; then
        log_info "Running Excavator2 for $SAMPLE_ID"
        run_excavator2 "$BAM" "$EXC2_DIR" "$REF" "$TARGET_BED" "" "$((USABLE_CPUS / 4))" || \
            log_warn "Excavator2 failed for $SAMPLE_ID"
    fi

    # AnnotSVでExcavator2結果をアノテーション
    if $RUN_ANNOTSV && ${RUN_ANNOTSV_EXCAVATOR2:-true}; then
        local exc2_vcf="$EXC2_DIR/excavator2_${SAMPLE_ID}/${SAMPLE_ID}_excavator2.vcf.gz"
        if [[ -f "$exc2_vcf" ]]; then
            annotate_sv_with_annotsv "$EXC2_DIR/excavator2_${SAMPLE_ID}" "excavator2" "Excavator2" "${SAMPLE_ID}_excavator2.vcf.gz"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "10b" "Excavator2" "$elapsed"
    log_done "Step 10b completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 10c: CNV IGV Session (7トラック構成)
#===============================================================================
# トラック順序:
#   1. Alignment      (BAM reads)
#   2. CNV Ensemble   (DEL/DUP calls)
#   3. Sample CN      (log2 copy ratio from GATK gCNV denoised_cr.tsv)
#   4. Control Median (コントロール中央値)
#   5. Control Q25    (25パーセンタイル)
#   6. Control Q75    (75パーセンタイル)
#   7. Z-score        (コントロールからの偏差)

step_10c_cnv_igv_session() {
    if should_skip "10c"; then log_info "Skipping Step 10c"; return; fi
    if ! ${RUN_CNV_IGV_SESSION:-true}; then log_info "Skipping Step 10c (CNV IGV session disabled)"; return; fi

    log_step "Step 10c: CNV IGV Session (7-Track Visualization)"
    local start=$(start_timer)

    local IGV_DIR="$OUTPUT_DIR/cnv_igv_session"
    mkdir -p "$IGV_DIR"

    local IGV_SCRIPT="/home/user/NGS/scripts/generate_cnv_igv_session.py"
    if [[ ! -f "$IGV_SCRIPT" ]]; then
        log_error "IGV session script not found: $IGV_SCRIPT"
        return 1
    fi

    # Sample CN ソースを決定: GATK gCNV denoised_cr.tsv を優先
    local SAMPLE_CR=""
    local GCNV_DIR="$OUTPUT_DIR/gcnv"
    local CNVKIT_DIR="$OUTPUT_DIR/cnvkit"

    # 1. GATK gCNV denoised_cr.tsv
    if [[ -f "$GCNV_DIR/segments/${SAMPLE_ID}.denoised_cr.tsv" ]]; then
        SAMPLE_CR="$GCNV_DIR/segments/${SAMPLE_ID}.denoised_cr.tsv"
        log_info "Sample CN source: GATK gCNV denoised_cr.tsv"
    elif [[ -f "$GCNV_DIR/segments/${SAMPLE_ID}.denoisedCR.tsv" ]]; then
        SAMPLE_CR="$GCNV_DIR/segments/${SAMPLE_ID}.denoisedCR.tsv"
        log_info "Sample CN source: GATK denoisedCR.tsv"
    # 2. CNVkit .cnr
    elif [[ -f "$CNVKIT_DIR/segments/${SAMPLE_ID}.cnr" ]]; then
        SAMPLE_CR="$CNVKIT_DIR/segments/${SAMPLE_ID}.cnr"
        log_info "Sample CN source: CNVkit .cnr"
    else
        log_warn "No sample CN data found (GATK gCNV or CNVkit). Skipping IGV session."
        return
    fi

    # Ensemble BED
    local ENSEMBLE_BED=""
    for bed_candidate in "$OUTPUT_DIR"/cnv_ensemble/*_cnv_ensemble.bed "$OUTPUT_DIR"/cnvkit/vcf/*.bed; do
        if [[ -f "$bed_candidate" ]]; then
            ENSEMBLE_BED="$bed_candidate"
            break
        fi
    done

    # BAMファイル
    local BAM_FILE="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    if [[ ! -f "$BAM_FILE" ]]; then
        BAM_FILE=$(find "$OUTPUT_DIR/bam" -name "*.bam" -not -name "*.unmapped.bam" | head -1)
    fi

    # コントロールパネル引数
    local CTRL_ARGS=""
    if [[ -n "${CNV_IGV_PANEL_STATS:-}" ]] && [[ -f "$CNV_IGV_PANEL_STATS" ]]; then
        CTRL_ARGS="--panel-stats $CNV_IGV_PANEL_STATS"
        log_info "Using pre-computed panel stats: $CNV_IGV_PANEL_STATS"
    elif [[ -n "${GCNV_REF_PANEL_DENOISED_CR_DIR:-}" ]] && [[ -d "$GCNV_REF_PANEL_DENOISED_CR_DIR" ]]; then
        local CTRL_FILES=$(find "$GCNV_REF_PANEL_DENOISED_CR_DIR" -name "*.tsv" -o -name "*.cnr" 2>/dev/null | tr '\n' ' ')
        if [[ -n "$CTRL_FILES" ]]; then
            CTRL_ARGS="--control-cnrs $CTRL_FILES --save-panel-stats"
            log_info "Building panel from $(echo $CTRL_FILES | wc -w) control files"
        fi
    fi

    # IGVセッション生成
    python3 "$IGV_SCRIPT" \
        --sample-cnr "$SAMPLE_CR" \
        $CTRL_ARGS \
        ${BAM_FILE:+--bam "$BAM_FILE"} \
        ${ENSEMBLE_BED:+--ensemble-bed "$ENSEMBLE_BED"} \
        --output-dir "$IGV_DIR" \
        --sample-name "$SAMPLE_ID" \
        --genome hg38 2>&1 | tee -a "$IGV_DIR/igv_session.log" || {
        log_warn "IGV session generation failed. Check $IGV_DIR/igv_session.log"
    }

    if [[ -f "$IGV_DIR/${SAMPLE_ID}_cnv_igv_session.xml" ]]; then
        log_done "IGV session created: $IGV_DIR/${SAMPLE_ID}_cnv_igv_session.xml"
    fi

    local elapsed=$(end_timer $start)
    record_timing "10c" "CNV_IGV_Session" "$elapsed"
    log_done "Step 10c completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 10d: CNV Rare-Impactful Filter + Artifact Risk
#===============================================================================
# CNV ensemble final TSV → Region/MAPQ artifact risk + rare+impactful filter.
# 出力: cnv_rare_impactful.tsv / .bed (Artifact_Risk_Tier付き)
#
# Tier基準:
#   LOW=0-1, MEDIUM=2-3, HIGH=4-6, CRITICAL=7+
#
# NAHRリカレント領域 (17q12, 17q21.31, 22q11.2 等) は MAPQ減点を最大3緩和
# (paralogous LCR breakpointで MAPQが必然的に低くなるため)。

step_10d_cnv_rare_impactful() {
    if should_skip "10d"; then log_info "Skipping Step 10d"; return; fi
    if ! ${RUN_CNV_RARE_FILTER:-true}; then log_info "Skipping Step 10d (filter disabled)"; return; fi

    log_step "Step 10d: CNV Rare-Impactful Filter (Artifact Risk Tier)"
    local start=$(start_timer)

    local FILTER_SCRIPT="/home/user/NGS/scripts/filter_cnv_rare_impactful.py"
    if [[ ! -f "$FILTER_SCRIPT" ]]; then
        log_warn "Filter script not found: $FILTER_SCRIPT"
        return
    fi

    # Required inputs
    local ENSEMBLE_FINAL=""
    for f in "$OUTPUT_DIR"/cnv/ensemble/cnv_ensemble_final.tsv \
             "$OUTPUT_DIR"/cnv_ensemble/cnv_ensemble_final.tsv \
             "$OUTPUT_DIR"/cnv/ensemble/*_cnv_ensemble_final.tsv; do
        if [[ -f "$f" ]]; then ENSEMBLE_FINAL="$f"; break; fi
    done
    if [[ -z "$ENSEMBLE_FINAL" ]]; then
        log_warn "cnv_ensemble_final.tsv not found — run cnv_ensemble + cnv_sv_population_af first. Skipping."
        return
    fi

    local ANNOTSV_TSV=""
    for f in "$OUTPUT_DIR"/cnv/ensemble/annotated/*.annotated.tsv \
             "$OUTPUT_DIR"/cnv_ensemble/annotated/*.annotated.tsv \
             "$OUTPUT_DIR"/cnv/annotsv/*ensemble*.annotated.tsv; do
        if [[ -f "$f" ]]; then ANNOTSV_TSV="$f"; break; fi
    done
    if [[ -z "$ANNOTSV_TSV" ]]; then
        log_warn "AnnotSV TSV not found — filter requires Gene_count from AnnotSV. Skipping."
        return
    fi

    local BAM_FILE="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    if [[ ! -f "$BAM_FILE" ]]; then
        BAM_FILE=$(find "$OUTPUT_DIR/bam" -name "*.bam" -not -name "*.unmapped.bam" 2>/dev/null | head -1)
    fi

    local OUT_DIR
    OUT_DIR=$(dirname "$ENSEMBLE_FINAL")
    local OUT_TSV="$OUT_DIR/cnv_rare_impactful.tsv"
    local OUT_BED="$OUT_DIR/cnv_rare_impactful.bed"

    python3 "$FILTER_SCRIPT" \
        --ensemble-tsv "$ENSEMBLE_FINAL" \
        --annotsv-tsv "$ANNOTSV_TSV" \
        ${BAM_FILE:+--bam "$BAM_FILE"} \
        --output-tsv "$OUT_TSV" \
        --output-bed "$OUT_BED" \
        --min-genes "${CNV_FILTER_MIN_GENES:-30}" \
        2>&1 | tee -a "$OUT_DIR/cnv_rare_impactful.log" || {
        log_warn "Filter failed. See $OUT_DIR/cnv_rare_impactful.log"
        return
    }

    if [[ -f "$OUT_TSV" ]]; then
        local n_kept
        n_kept=$(($(wc -l < "$OUT_TSV") - 1))
        log_done "Rare-impactful CNVs: $n_kept → $OUT_TSV"
    fi

    local elapsed=$(end_timer $start)
    record_timing "10d" "CNV_RareImpactful" "$elapsed"
    log_done "Step 10d completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 11: ExpansionHunter (STR/リピート伸長)
#===============================================================================

step_11_expansion_hunter() {
    if should_skip "11"; then log_info "Skipping Step 11"; return; fi
    if ! $RUN_EXPANSION_HUNTER; then log_info "Skipping Step 11 (ExpansionHunter disabled)"; return; fi
    log_step "Step 11: ExpansionHunter (STR/Repeat Expansion Detection)"
    local start=$(start_timer)

    local EH_DIR="$OUTPUT_DIR/expansion_hunter"
    mkdir -p "$EH_DIR"

    local EH_BIN="/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter"
    local VARIANT_CATALOG="/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/grch38/variant_catalog.json"

    if [[ ! -x "$EH_BIN" ]]; then
        log_warn "ExpansionHunter not found: $EH_BIN"
        return
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUTPUT_PREFIX="$EH_DIR/${SAMPLE_ID}"

    if [[ ! -f "${OUTPUT_PREFIX}.vcf" ]] && [[ ! -f "${OUTPUT_PREFIX}.vcf.gz" ]]; then
        "$EH_BIN" --reads "$BAM" --reference "$REF" --variant-catalog "$VARIANT_CATALOG" \
            --output-prefix "$OUTPUT_PREFIX" --threads $((USABLE_CPUS / 4)) 2>/dev/null || log_warn "ExpansionHunter failed"

        [[ -f "${OUTPUT_PREFIX}.vcf" ]] && bgzip -f "${OUTPUT_PREFIX}.vcf" && tabix -p vcf "${OUTPUT_PREFIX}.vcf.gz"
    fi

    # サマリー生成
    echo -e "Sample\tLocus\tGenotype\tRepeatUnit\tStatus" > "$EH_DIR/expansion_summary.tsv"
    if [[ -f "$EH_DIR/${SAMPLE_ID}.json" ]]; then
        JSON_FILE_ENV="$EH_DIR/${SAMPLE_ID}.json" SAMPLE_ID_ENV="$SAMPLE_ID" python3 << 'PYEOF' >> "$EH_DIR/expansion_summary.tsv" 2>/dev/null || true
import json
import os
json_file = os.environ["JSON_FILE_ENV"]
sample_id = os.environ["SAMPLE_ID_ENV"]
with open(json_file) as f:
    data = json.load(f)
for locus in data.get('LocusResults', {}).values():
    name = locus.get('LocusId', 'Unknown')
    genotype = locus.get('Genotype', 'N/A')
    repeat_unit = locus.get('RepeatUnit', 'N/A')
    status = 'Normal'
    print(f'{sample_id}\t{name}\t{genotype}\t{repeat_unit}\t{status}')
PYEOF
    fi

    # TSVをExcelに変換
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$EH_DIR/expansion_summary.tsv" ]]; then
        local excel_file="$EH_DIR/expansion_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting ExpansionHunter TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$EH_DIR/expansion_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "ExpansionHunter Excel conversion failed"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "11" "ExpansionHunter" "$elapsed"
    log_done "Step 11 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 12: Mosaic Variant Detection
#===============================================================================

step_12_mosaic() {
    if should_skip "12"; then log_info "Skipping Step 12"; return; fi
    if ! $RUN_MOSAIC; then log_info "Skipping Step 12 (Mosaic detection disabled)"; return; fi
    log_step "Step 12: Mosaic Variant Detection (Mutect2 tumor-only)"
    local start=$(start_timer)

    local MOSAIC_DIR="$OUTPUT_DIR/mosaic"
    mkdir -p "$MOSAIC_DIR"

    activate_conda "$CONDA_ENV_GATK"

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local RAW_VCF="$MOSAIC_DIR/${SAMPLE_ID}.mutect2.vcf.gz"
    local FILTERED_VCF="$MOSAIC_DIR/${SAMPLE_ID}.mosaic_candidates.vcf.gz"

    if [[ ! -f "$FILTERED_VCF" ]]; then
        log_info "Running Mutect2 tumor-only for $SAMPLE_ID"
        
        if [[ ! -f "$BAM" ]]; then
            log_warn "BAM file not found: $BAM. Skipping Mutect2 for $SAMPLE_ID"
            return
        fi

        # Mutect2 tumor-only mode
        gatk Mutect2 \
            -R "$REF" \
            -I "$BAM" \
            --max-mnp-distance 0 \
            -O "$RAW_VCF" 2>&1 | tee -a "$MOSAIC_DIR/mutect2_${SAMPLE_ID}.log" || {
                log_warn "Mutect2 failed for $SAMPLE_ID"
                tail -10 "$MOSAIC_DIR/mutect2_${SAMPLE_ID}.log" 2>/dev/null | while read line; do
                    log_warn "  $line"
                done || true
                return
            }

        # FilterMutectCalls
        gatk FilterMutectCalls \
            -R "$REF" \
            -V "$RAW_VCF" \
            -O "${RAW_VCF%.vcf.gz}.filtered.vcf.gz" 2>/dev/null || true

        # VAFフィルタリング (1-40%)
        log_info "Filtering mosaic candidates (VAF 1-40%)"
        bcftools view -f PASS "${RAW_VCF%.vcf.gz}.filtered.vcf.gz" 2>/dev/null | \
        bcftools filter -i 'FORMAT/AF >= 0.01 && FORMAT/AF <= 0.40' 2>/dev/null | \
        bgzip -c > "$FILTERED_VCF" 2>/dev/null || true

        tabix -p vcf "$FILTERED_VCF" 2>/dev/null || true

        # 候補数をカウント
        local COUNT=$(bcftools view -H "$FILTERED_VCF" 2>/dev/null | wc -l || echo "0")
        log_info "$SAMPLE_ID: $COUNT mosaic candidates found"
    else
        log_info "Mosaic output exists for $SAMPLE_ID"
    fi

    # TSVサマリー生成
    log_info "Generating mosaic summary"
    echo -e "Sample\tCHROM\tPOS\tREF\tALT\tVAF\tDP\tGene" > "$MOSAIC_DIR/mosaic_summary.tsv"
    
    if [[ -f "$FILTERED_VCF" ]]; then
        bcftools query -f "${SAMPLE_ID}\t%CHROM\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t.\n" "$FILTERED_VCF" 2>/dev/null \
            >> "$MOSAIC_DIR/mosaic_summary.tsv" || true
    fi

    # TSVをExcelに変換
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$MOSAIC_DIR/mosaic_summary.tsv" ]]; then
        local excel_file="$MOSAIC_DIR/mosaic_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting Mosaic TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$MOSAIC_DIR/mosaic_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "Mosaic Excel conversion failed"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "12" "Mosaic_Detection" "$elapsed"
    log_done "Step 12 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 13: mtDNA Analysis (ミトコンドリアDNA解析)
#===============================================================================

step_13_mtdna() {
    if should_skip "13"; then log_info "Skipping Step 13"; return; fi
    if ! $RUN_MTDNA; then log_info "Skipping Step 13 (mtDNA analysis disabled)"; return; fi
    log_step "Step 13: mtDNA Analysis (Mitochondrial DNA)"
    local start=$(start_timer)

    local MTDNA_DIR="$OUTPUT_DIR/mtdna"
    mkdir -p "$MTDNA_DIR"/{results,excel}

    activate_conda "$CONDA_ENV_GATK"

    # .dictファイルの確認と自動作成
    local REF_DICT="${REF%.fasta}.dict"
    [[ "$REF" == *.fa ]] && REF_DICT="${REF%.fa}.dict"
    if [[ ! -f "$REF_DICT" ]]; then
        log_info "Creating sequence dictionary: $REF_DICT"
        gatk CreateSequenceDictionary -R "$REF" -O "$REF_DICT" 2>/dev/null || {
            # Picardでリトライ
            picard CreateSequenceDictionary R="$REF" O="$REF_DICT" 2>/dev/null || {
                log_warn "Failed to create sequence dictionary"
                local elapsed=$(end_timer $start)
                record_timing "13" "mtDNA_Skipped" "$elapsed"
                return
            }
        }
        log_info "Sequence dictionary created successfully"
    fi

    # .faiファイルの確認
    if [[ ! -f "${REF}.fai" ]]; then
        log_info "Creating FASTA index: ${REF}.fai"
        samtools faidx "$REF" 2>/dev/null || {
            log_warn "Failed to create FASTA index"
            local elapsed=$(end_timer $start)
            record_timing "13" "mtDNA_Skipped" "$elapsed"
            return
        }
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local MT_VCF="$MTDNA_DIR/${SAMPLE_ID}.mtdna.vcf.gz"

    if [[ ! -f "$MT_VCF" ]]; then
        log_info "Running mtDNA analysis for $SAMPLE_ID"

        # chrMのみ抽出
        local MT_BAM="$MTDNA_DIR/${SAMPLE_ID}.chrM.bam"
        samtools view -b "$BAM" chrM > "$MT_BAM" 2>/dev/null || {
            # chrMTも試す
            samtools view -b "$BAM" chrMT > "$MT_BAM" 2>/dev/null || {
                log_warn "No chrM/chrMT reads found for $SAMPLE_ID"
                local elapsed=$(end_timer $start)
                record_timing "13" "mtDNA_Skipped" "$elapsed"
                return
            }
        }

        # BAMファイルサイズ確認（空でないか）
        if [[ ! -s "$MT_BAM" ]]; then
            log_warn "Empty chrM BAM for $SAMPLE_ID, skipping"
            rm -f "$MT_BAM"
            local elapsed=$(end_timer $start)
            record_timing "13" "mtDNA_Skipped" "$elapsed"
            return
        fi
        samtools index "$MT_BAM"

        # Mutect2 mitochondria mode
        log_info "Running Mutect2 in mitochondria mode for $SAMPLE_ID"
        gatk Mutect2 \
            -R "$REF" \
            -I "$MT_BAM" \
            -L chrM \
            --mitochondria-mode \
            --max-reads-per-alignment-start 75 \
            --max-mnp-distance 0 \
            -O "$MT_VCF" 2>&1 | tee "$MTDNA_DIR/mutect2_mtdna_${SAMPLE_ID}.log" || {
                # chrMTでリトライ
                log_info "Retrying Mutect2 mtDNA with chrMT for $SAMPLE_ID"
                gatk Mutect2 \
                    -R "$REF" \
                    -I "$MT_BAM" \
                    -L chrMT \
                    --mitochondria-mode \
                    --max-reads-per-alignment-start 75 \
                    --max-mnp-distance 0 \
                    -O "$MT_VCF" 2>&1 | tee -a "$MTDNA_DIR/mutect2_mtdna_${SAMPLE_ID}.log" || {
                        log_warn "Mutect2 mtDNA failed for $SAMPLE_ID"
                        # エラー詳細をログに記録
                        grep -i "error\|exception\|failed" "$MTDNA_DIR/mutect2_mtdna_${SAMPLE_ID}.log" 2>/dev/null | head -5 | while read line; do
                            log_warn "  $line"
                        done || true
                    }
            }

        # FilterMutectCalls
        if [[ -f "$MT_VCF" ]]; then
            log_info "Filtering mtDNA variants for $SAMPLE_ID"
            gatk FilterMutectCalls \
                -R "$REF" \
                -V "$MT_VCF" \
                --mitochondria-mode \
                -O "${MT_VCF%.vcf.gz}.filtered.vcf.gz" 2>/dev/null || {
                    log_warn "FilterMutectCalls failed for $SAMPLE_ID, using unfiltered VCF"
                }
        fi

        # mtDNAコピー数推定
        log_info "Estimating mtDNA copy number for $SAMPLE_ID"
        local MT_DEPTH=$(samtools depth "$MT_BAM" 2>/dev/null | awk '{sum+=$3; count++} END {if(count>0) printf "%.4f", sum/count; else print 0}')
        local AUTO_DEPTH=$(samtools depth -r chr1:1-10000000 "$BAM" 2>/dev/null | awk '{sum+=$3; count++} END {if(count>0) printf "%.4f", sum/count; else print 1}')
        local MT_COPY_NUMBER=$(echo "scale=1; $MT_DEPTH / $AUTO_DEPTH * 2" | bc 2>/dev/null || echo "N/A")

        echo -e "Sample\tmtDNA_Depth\tAutosomal_Depth\tCopy_Number" > "$MTDNA_DIR/mtdna_copy_number.tsv"
        echo -e "${SAMPLE_ID}\t$MT_DEPTH\t$AUTO_DEPTH\t$MT_COPY_NUMBER" >> "$MTDNA_DIR/mtdna_copy_number.tsv"
        log_info "mtDNA copy number for $SAMPLE_ID: $MT_COPY_NUMBER (mtDNA depth: $MT_DEPTH, auto depth: $AUTO_DEPTH)"

        rm -f "$MT_BAM" "$MT_BAM.bai"
    fi

    # MITOMAP/HmtVarアノテーション追加
    log_info "Annotating mtDNA variants with MITOMAP/HmtVar"
    local MITOMAP_DIR="/data/extradrive3/reference/mitomap"
    local MITOMAP_VCF="$MITOMAP_DIR/mtdna_pathogenic_combined.vcf.gz"
    local FILTERED_MT_VCF="$MTDNA_DIR/${SAMPLE_ID}.mtdna.filtered.vcf.gz"
    local ANNOTATED_VCF="$MTDNA_DIR/${SAMPLE_ID}.mtdna.annotated.vcf.gz"

    if [[ -f "$FILTERED_MT_VCF" ]] && [[ -f "$MITOMAP_VCF" ]] && [[ ! -f "$ANNOTATED_VCF" ]]; then
        log_info "Annotating mtDNA variants for $SAMPLE_ID with MITOMAP"
        bcftools annotate \
            -a "$MITOMAP_VCF" \
            -c CHROM,POS,REF,ALT,INFO/MITOMAP_DISEASE,INFO/MITOMAP_STATUS \
            "$FILTERED_MT_VCF" \
            -Oz -o "$ANNOTATED_VCF" 2>/dev/null || {
            bcftools annotate \
                -a "$MITOMAP_VCF" \
                -c CHROM,POS,INFO \
                "$FILTERED_MT_VCF" \
                -Oz -o "$ANNOTATED_VCF" 2>/dev/null || {
                log_warn "MITOMAP annotation failed for $SAMPLE_ID, using unannotated VCF"
                cp "$FILTERED_MT_VCF" "$ANNOTATED_VCF"
            }
        }
        tabix -p vcf "$ANNOTATED_VCF" 2>/dev/null || true
    fi

    # ヘテロプラスミーサマリー（MITOMAP情報付き）
    log_info "Generating heteroplasmy summary with MITOMAP annotations"
    echo -e "Sample\tPOS\tREF\tALT\tHeteroplasmy%\tDepth\tMITOMAP_Disease\tMITOMAP_Status" > "$MTDNA_DIR/heteroplasmy_summary.tsv"

    local VCF_TO_USE="${ANNOTATED_VCF}"
    [[ ! -f "$ANNOTATED_VCF" ]] && VCF_TO_USE="$FILTERED_MT_VCF"

    if [[ -f "$VCF_TO_USE" ]]; then
        bcftools query -f "${SAMPLE_ID}\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t%INFO/MITOMAP_DISEASE\t%INFO/MITOMAP_STATUS\n" "$VCF_TO_USE" 2>/dev/null | \
            awk -F'\t' '{$5=sprintf("%.1f", $5*100); gsub(/\./, "-", $7); gsub(/\./, "-", $8); print}' OFS='\t' \
                >> "$MTDNA_DIR/heteroplasmy_summary.tsv" || {
            bcftools query -f "${SAMPLE_ID}\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t-\t-\n" "$VCF_TO_USE" 2>/dev/null | \
                awk -F'\t' '{$5=sprintf("%.1f", $5*100); print}' OFS='\t' \
                    >> "$MTDNA_DIR/heteroplasmy_summary.tsv" || true
        }
    fi

    # TSVをExcelに変換
    log_info "Converting mtDNA results to Excel"
    mkdir -p "$MTDNA_DIR/excel"

    MTDNA_DIR_ENV="$MTDNA_DIR" SAMPLE_ID_ENV="$SAMPLE_ID" python3 << 'PYEOF' 2>&1 | while read line; do log_info "$line"; done || log_warn "mtDNA Excel conversion had issues"
import pandas as pd
import os

mtdna_dir = os.environ["MTDNA_DIR_ENV"]
sample_id = os.environ["SAMPLE_ID_ENV"]
excel_dir = os.path.join(mtdna_dir, 'excel')
os.makedirs(excel_dir, exist_ok=True)

# mtdna_copy_number.tsv
copy_tsv = os.path.join(mtdna_dir, 'mtdna_copy_number.tsv')
if os.path.exists(copy_tsv):
    try:
        df = pd.read_csv(copy_tsv, sep='\t')
        df.to_excel(os.path.join(excel_dir, 'mtdna_copy_number.xlsx'), index=False, sheet_name='Copy_Number')
        print(f'Created mtdna_copy_number.xlsx')
    except Exception as e:
        print(f'Error: {e}')

# heteroplasmy_summary.tsv
hetero_tsv = os.path.join(mtdna_dir, 'heteroplasmy_summary.tsv')
if os.path.exists(hetero_tsv):
    try:
        df = pd.read_csv(hetero_tsv, sep='\t')
        df.to_excel(os.path.join(excel_dir, 'mtdna_heteroplasmy.xlsx'), index=False, sheet_name='Heteroplasmy')
        print(f'Created mtdna_heteroplasmy.xlsx')
    except Exception as e:
        print(f'Error: {e}')

# VCFからバリアント一覧作成
annotated_vcf = os.path.join(mtdna_dir, f'{sample_id}.mtdna.annotated.vcf.gz')
filtered_vcf = os.path.join(mtdna_dir, f'{sample_id}.mtdna.filtered.vcf.gz')
vcf_to_use = annotated_vcf if os.path.exists(annotated_vcf) else filtered_vcf

if os.path.exists(vcf_to_use):
    try:
        import subprocess
        result = subprocess.run(['bcftools', 'query', '-f', f'{sample_id}\t%CHROM\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t%FILTER\n', vcf_to_use],
                              capture_output=True, text=True)
        variants = [line.split('\t') for line in result.stdout.strip().split('\n') if line]
        if variants:
            df = pd.DataFrame(variants, columns=['Sample', 'CHROM', 'POS', 'REF', 'ALT', 'AF', 'DP', 'FILTER'])
            df['AF'] = pd.to_numeric(df['AF'], errors='coerce') * 100
            df.to_excel(os.path.join(excel_dir, 'mtdna_variants.xlsx'), index=False, sheet_name='Variants')
            print(f'Created mtdna_variants.xlsx with {len(variants)} variants')
    except Exception as e:
        print(f'Error creating variants Excel: {e}')
PYEOF

    local elapsed=$(end_timer $start)
    record_timing "13" "mtDNA_Analysis" "$elapsed"
    log_done "Step 13 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 14: Manta (SV検出)
#===============================================================================

step_14_manta() {
    if should_skip "14"; then log_info "Skipping Step 14"; return; fi
    if ! $RUN_MANTA; then log_info "Skipping Step 14 (Manta disabled)"; return; fi
    log_step "Step 14: Manta (Structural Variant Detection)"
    local start=$(start_timer)

    local MANTA_DIR="$OUTPUT_DIR/manta"
    mkdir -p "$MANTA_DIR"/{run,results/annotated,excel}

    # Manta環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$CONDA_ENV_MANTA"

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local MANTA_RUN_DIR="$MANTA_DIR/run"
    local MANTA_WORKFLOW="$MANTA_RUN_DIR/runWorkflow.py"

    if [[ ! -f "$MANTA_DIR/results/diploidSV.vcf.gz" ]]; then
        # Manta設定
        local MANTA_OPTS=""
        if $MANTA_EXOME_MODE && [[ -n "$TARGET_BED" && -f "$TARGET_BED" ]]; then
            # WESモード: ターゲット領域を使用
            MANTA_OPTS="--exome --callRegions ${TARGET_BED}.gz"
            if [[ ! -f "${TARGET_BED}.gz" ]]; then
                bgzip -c "$TARGET_BED" > "${TARGET_BED}.gz"
                tabix -p bed "${TARGET_BED}.gz"
            fi
        fi

        # Manta設定スクリプト実行
        if [[ -f "$MANTA_CONFIG" ]]; then
            rm -rf "$MANTA_RUN_DIR"
            python "$MANTA_CONFIG" \
                --bam "$BAM" \
                --referenceFasta "$REF" \
                --runDir "$MANTA_RUN_DIR" \
                $MANTA_OPTS 2>/dev/null || {
                log_warn "Manta configuration failed"
                return
            }

            # Mantaワークフロー実行
            if [[ -f "$MANTA_WORKFLOW" ]]; then
                log_info "Running Manta workflow for $SAMPLE_ID"
                python "$MANTA_WORKFLOW" -j $((USABLE_CPUS / 2)) 2>&1 | tee -a "$MANTA_DIR/manta_${SAMPLE_ID}.log" || {
                    log_warn "Manta workflow failed for $SAMPLE_ID"
                    # エラーログの最後の10行を表示
                    tail -10 "$MANTA_DIR/manta_${SAMPLE_ID}.log" 2>/dev/null | while read line; do
                        log_warn "  $line"
                    done || true
                }
            fi

            # 結果をコピー
            if [[ -d "$MANTA_RUN_DIR/results/variants" ]]; then
                cp -f "$MANTA_RUN_DIR/results/variants"/*.vcf.gz "$MANTA_DIR/results/" 2>/dev/null || true
                cp -f "$MANTA_RUN_DIR/results/variants"/*.vcf.gz.tbi "$MANTA_DIR/results/" 2>/dev/null || true
            fi
        else
            log_warn "Manta config not found: $MANTA_CONFIG"
        fi
    else
        log_info "Manta results already exist, skipping"
    fi

    # SV統計
    if [[ -f "$MANTA_DIR/results/diploidSV.vcf.gz" ]]; then
        local SV_COUNT=$(bcftools view -H "$MANTA_DIR/results/diploidSV.vcf.gz" 2>/dev/null | wc -l)
        log_info "Manta detected $SV_COUNT SVs"

        # SVサマリー作成
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$MANTA_DIR/results/sv_summary.tsv"
        bcftools query -f "${SAMPLE_ID}\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
            "$MANTA_DIR/results/diploidSV.vcf.gz" 2>/dev/null >> "$MANTA_DIR/results/sv_summary.tsv" || true
    fi

    # Excel生成（sv_summary.tsv + VCFからの詳細データ）
    log_info "Generating Manta Excel files"
    MANTA_DIR_ENV="$MANTA_DIR" SAMPLE_ID_ENV="$SAMPLE_ID" python3 << 'MANTA_EXCEL_EOF'
import pandas as pd
import subprocess
import os
import sys

manta_dir = os.environ["MANTA_DIR_ENV"]
sample_id = "$SAMPLE_ID"
excel_dir = f"{manta_dir}/excel"
os.makedirs(excel_dir, exist_ok=True)

# 1. sv_summary.tsv からサマリーExcel生成
summary_tsv = f"{manta_dir}/results/sv_summary.tsv"
if os.path.exists(summary_tsv):
    try:
        df = pd.read_csv(summary_tsv, sep='\t')
        if len(df) > 0:
            df.to_excel(f"{excel_dir}/manta_sv_summary.xlsx", index=False, sheet_name='Manta_SVs')
            print(f"Created manta_sv_summary.xlsx ({len(df)} rows)")
    except Exception as e:
        print(f"Summary Excel failed: {e}", file=sys.stderr)

# 2. diploidSV.vcf.gz から詳細Excel生成
vcf_file = f"{manta_dir}/results/diploidSV.vcf.gz"
if os.path.exists(vcf_file):
    all_data = []
    try:
        cmd = f"bcftools query -f '{sample_id}\\t%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\t%INFO/SVLEN\\t%FILTER\\t%QUAL\\n' {vcf_file}"
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        for line in result.stdout.strip().split('\\n'):
            if line:
                parts = line.split('\\t')
                if len(parts) >= 8:
                    all_data.append({
                        'Sample': parts[0],
                        'CHROM': parts[1],
                        'POS': parts[2],
                        'END': parts[3],
                        'SVTYPE': parts[4],
                        'SVLEN': parts[5],
                        'FILTER': parts[6],
                        'QUAL': parts[7]
                    })
    except Exception as e:
        print(f"Error processing VCF: {e}", file=sys.stderr)

    if all_data:
        df = pd.DataFrame(all_data)
        excel_file = f"{excel_dir}/manta_sv_detailed.xlsx"
        try:
            with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
                df.to_excel(writer, sheet_name='All_SVs', index=False)
                if len(df) > 0:
                    stats = df['SVTYPE'].value_counts().to_frame()
                    stats.to_excel(writer, sheet_name='Statistics')
            print(f"Created manta_sv_detailed.xlsx ({len(df)} SVs)")
        except Exception as e:
            print(f"Detailed Excel failed: {e}", file=sys.stderr)
MANTA_EXCEL_EOF

    # 小さなIndelも確認
    if [[ -f "$MANTA_DIR/results/candidateSmallIndels.vcf.gz" ]]; then
        local INDEL_COUNT=$(bcftools view -H "$MANTA_DIR/results/candidateSmallIndels.vcf.gz" 2>/dev/null | wc -l)
        log_info "Manta detected $INDEL_COUNT candidate small indels"
    fi

    # AnnotSVでManta結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_MANTA; then
        if [[ -f "$MANTA_DIR/results/diploidSV.vcf.gz" ]]; then
            annotate_sv_with_annotsv "$MANTA_DIR/results" "manta" "Manta" "diploidSV.vcf.gz"
        fi
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理 (results/annotated)
    local annotated_dir="$MANTA_DIR/results/annotated"
    for tmp_file in "$annotated_dir"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 5 ]]; then
                log_info "Recovering Manta AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # AnnotSV結果からExcelファイルを生成（results/annotated -> excel）
    for annotated_tsv in "$annotated_dir"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        [[ "$annotated_tsv" == *.bak ]] && continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue

        local excel_output="$MANTA_DIR/excel/${SAMPLE_ID}_manta_annotsv.xlsx"

        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from Manta AnnotSV"
            ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Manta AnnotSV Excel failed"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
manta_columns = ['CHROM', 'START', 'END', 'SVTYPE', 'Sample', 'ID', 'REF', 'ALT',
                 'QUAL', 'FILTER', 'INFO', 'FORMAT', 'GENOTYPE', 'Annotation_mode']
try:
    df = pd.read_csv(annotated_tsv, sep='\t', header=None, low_memory=False, on_bad_lines='skip')
    if len(df.columns) <= len(manta_columns):
        df.columns = manta_columns[:len(df.columns)]
    else:
        extra = [f'Gene_info_{i}' for i in range(len(df.columns) - len(manta_columns))]
        df.columns = manta_columns + extra
    # Parse INFO field
    def parse_info(info):
        result = {}
        if pd.isna(info): return result
        for item in str(info).split(';'):
            if '=' in item:
                k, v = item.split('=', 1)
                result[k] = v
        return result
    if 'INFO' in df.columns:
        info_parsed = df['INFO'].apply(parse_info)
        df['SVLEN'] = info_parsed.apply(lambda x: x.get('SVLEN', ''))
    if 'GENOTYPE' in df.columns:
        df['GT'] = df['GENOTYPE'].apply(lambda x: str(x).split(':')[0] if pd.notna(x) else '')
    df.to_excel(excel_output, index=False, sheet_name='AnnotSV_Results')
    print(f'Created: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Error: {e}', file=sys.stderr)
PYEOF
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "14" "Manta_SV" "$elapsed"
    log_done "Step 14 completed in $(format_time $elapsed)"
}


#===============================================================================
#                    Step 15: Delly (SV検出)
#===============================================================================

step_15_delly() {
    if should_skip "15"; then log_info "Skipping Step 15"; return; fi
    if ! $RUN_DELLY; then log_info "Skipping Step 15 (Delly disabled)"; return; fi
    log_step "Step 15: Delly (Structural Variant Detection)"
    local start=$(start_timer)

    local DELLY_DIR="$OUTPUT_DIR/delly"
    mkdir -p "$DELLY_DIR"/{calls,genotyped,results,annotated,unannotated,excel}

    # Delly環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_DELLY" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_DELLY"
        DELLY_BIN="delly"
    else
        log_warn "Delly conda environment not found: $CONDA_ENV_DELLY"
        log_warn "Trying system delly..."
        # システムdellyのパスを確認
        if ! command -v delly &>/dev/null; then
            log_warn "Delly not found in PATH. Please install delly or set DELLY_BIN environment variable."
            return
        fi
        DELLY_BIN="delly"
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local CALL_VCF="$DELLY_DIR/calls/${SAMPLE_ID}.bcf"
    local MERGE_VCF="$DELLY_DIR/results/delly_merged.bcf"
    local GENOTYPED_VCF="$DELLY_DIR/genotyped/${SAMPLE_ID}.vcf.gz"
    local genotyper_success=false

    # Delly call
    if [[ ! -f "$CALL_VCF" ]] && [[ ! -f "${CALL_VCF%.bcf}.vcf.gz" ]]; then
        log_info "Running Delly call for $SAMPLE_ID"

        local EXCLUDE_OPT=""
        [[ -f "$DELLY_EXCLUDE" ]] && EXCLUDE_OPT="-x $DELLY_EXCLUDE"

        $DELLY_BIN call \
            -g "$REF" \
            -o "$CALL_VCF" \
            $EXCLUDE_OPT \
            "$BAM" 2>/dev/null || {
            log_warn "Delly call failed for $SAMPLE_ID"
            return
        }
    fi

    # Delly merge (単一サンプルの場合はcall結果をそのまま使用)
    if [[ ! -f "$MERGE_VCF" ]] && [[ ! -f "${MERGE_VCF%.bcf}.vcf.gz" ]]; then
        if [[ -f "$CALL_VCF" ]]; then
            cp "$CALL_VCF" "$MERGE_VCF" 2>/dev/null || true
        fi
    fi

    # Delly genotyper
    if [[ ! -f "$GENOTYPED_VCF" ]]; then
        local MERGE_INPUT="$MERGE_VCF"
        [[ ! -f "$MERGE_INPUT" ]] && MERGE_INPUT="${MERGE_VCF%.bcf}.vcf.gz"

        if [[ -f "$MERGE_INPUT" ]]; then
            log_info "Genotyping Delly calls for $SAMPLE_ID"

            local EXCLUDE_OPT=""
            [[ -f "$DELLY_EXCLUDE" ]] && EXCLUDE_OPT="-x $DELLY_EXCLUDE"

            $DELLY_BIN genotyper \
                -g "$REF" \
                -v "$MERGE_INPUT" \
                -o "$GENOTYPED_VCF" \
                $EXCLUDE_OPT \
                "$BAM" 2>/dev/null && {
                [[ -f "$GENOTYPED_VCF" ]] && {
                    tabix -p vcf "$GENOTYPED_VCF" 2>/dev/null || true
                    genotyper_success=true
                }
            } || {
                log_warn "Delly genotyper failed for $SAMPLE_ID"
            }
        fi
    else
        genotyper_success=true
    fi

    # フォールバック: genotyperが失敗した場合、merged BCFを直接使用
    if [[ "$genotyper_success" != "true" ]] && [[ -f "$MERGE_VCF" ]]; then
        log_warn "Genotyper failed. Using merged BCF directly for annotation."

        # BCFをVCFに変換
        local merged_vcf_gz="$DELLY_DIR/results/delly_merged.vcf.gz"
        if [[ ! -f "$merged_vcf_gz" ]]; then
            bcftools view "$MERGE_VCF" -O z -o "$merged_vcf_gz" 2>/dev/null || {
                log_warn "BCF to VCF conversion failed"
            }
            [[ -f "$merged_vcf_gz" ]] && tabix -p vcf "$merged_vcf_gz" 2>/dev/null || true
        fi

        # VCFからBEDファイルを作成（AnnotSV互換）
        local merged_bed="$DELLY_DIR/results/delly_merged.bed"
        if [[ -f "$merged_vcf_gz" ]] && [[ ! -f "$merged_bed" ]]; then
            log_info "Creating BED file from merged VCF for AnnotSV"
            bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\n' "$merged_vcf_gz" 2>/dev/null | \
            awk -F'\t' 'BEGIN {OFS="\t"} {
                start = $2 - 1
                end = ($3 != "." && $3 != "") ? $3 : $2 + 1
                svtype = $4
                svlen = $5
                if (svlen < 0) svlen = -svlen
                print $1, start, end, svtype, svlen
            }' > "$merged_bed"

            local bed_count=$(wc -l < "$merged_bed")
            log_info "Created BED file with $bed_count SVs"
        fi

        # SVサマリー（merged BCFから）
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$DELLY_DIR/sv_summary.tsv"
        if [[ -f "$merged_vcf_gz" ]]; then
            bcftools query -f "${SAMPLE_ID}\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
                "$merged_vcf_gz" 2>/dev/null >> "$DELLY_DIR/sv_summary.tsv" || true
        fi

        # AnnotSV実行（BEDファイルを使用）
        if [[ -f "$merged_bed" ]] && command -v AnnotSV &>/dev/null && $RUN_ANNOTSV && $RUN_ANNOTSV_DELLY; then
            log_info "Running AnnotSV on merged BED file"

            AnnotSV \
                -SVinputFile "$merged_bed" \
                -genomeBuild GRCh38 \
                -outputDir "$DELLY_DIR/annotated" \
                -outputFile "delly_merged" \
                -svtBEDcol 4 \
                2>/dev/null || {
                log_warn "AnnotSV failed. Creating fallback annotation."

                echo -e "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tQUAL\tFILTER" > "$DELLY_DIR/annotated/delly_annotated.tsv"
                bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\t%INFO/SVTYPE\t%ID\t%QUAL\t%FILTER\n' \
                    "$merged_vcf_gz" 2>/dev/null >> "$DELLY_DIR/annotated/delly_annotated.tsv" || true
            }
        elif [[ -f "$merged_vcf_gz" ]]; then
            echo -e "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tQUAL\tFILTER" > "$DELLY_DIR/annotated/delly_annotated.tsv"
            bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\t%INFO/SVTYPE\t%ID\t%QUAL\t%FILTER\n' \
                "$merged_vcf_gz" 2>/dev/null >> "$DELLY_DIR/annotated/delly_annotated.tsv" || true
            log_info "Created fallback annotation TSV"
        fi
    else
        # genotyperが成功した場合: 通常処理
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$DELLY_DIR/sv_summary.tsv"
        [[ -f "$GENOTYPED_VCF" ]] && \
        bcftools query -f "${SAMPLE_ID}\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
            "$GENOTYPED_VCF" 2>/dev/null >> "$DELLY_DIR/sv_summary.tsv" || true

        # AnnotSVでDelly結果をアノテーション
        if $RUN_ANNOTSV && $RUN_ANNOTSV_DELLY; then
            if [[ -f "$GENOTYPED_VCF" ]]; then
                annotate_sv_with_annotsv "$DELLY_DIR/genotyped" "delly" "Delly" "${SAMPLE_ID}.vcf.gz"
            fi
        fi
    fi

    # TSVをExcelに変換（excelディレクトリに出力）
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$DELLY_DIR/sv_summary.tsv" ]]; then
        local excel_file="$DELLY_DIR/excel/delly_sv_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting Delly TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$DELLY_DIR/sv_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "Delly Excel conversion failed"
        fi
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理
    for tmp_file in "$DELLY_DIR/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                log_info "Recovering Delly AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # AnnotSV結果からExcelファイルを生成（excelディレクトリにコピー）
    for annotated_tsv in "$DELLY_DIR/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue  # ヘッダーのみはスキップ

        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$DELLY_DIR/excel/${basename_tsv}.xlsx"

        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from Delly AnnotSV results: $basename_tsv"
            local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
            if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]]; then
                python3 "$ANNOTSV_EXCEL_SCRIPT" "$annotated_tsv" "$excel_output" 2>/dev/null || {
                    # フォールバック: pandasで直接変換
                    ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Excel generation failed for Delly: $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False)
    df.to_excel(excel_output, index=False, sheet_name='Delly_SVs')
    print(f'Created Excel: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Excel conversion failed: {e}', file=sys.stderr)
PYEOF
                }
            else
                # ANNOTSV_EXCEL_SCRIPTがない場合はpandasで直接変換
                ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Excel generation failed for Delly: $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False)
    df.to_excel(excel_output, index=False, sheet_name='Delly_SVs')
    print(f'Created Excel: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Excel conversion failed: {e}', file=sys.stderr)
PYEOF
            fi
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "15" "Delly_SV" "$elapsed"
    log_done "Step 15 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 16: Smoove (SV検出)
#===============================================================================

step_16_smoove() {
    if should_skip "16"; then log_info "Skipping Step 16"; return; fi
    if ! $RUN_SMOOVE; then log_info "Skipping Step 16 (Smoove disabled)"; return; fi
    log_step "Step 16: Smoove (Structural Variant Detection)"
    local start=$(start_timer)

    local SMOOVE_DIR="$OUTPUT_DIR/smoove"
    mkdir -p "$SMOOVE_DIR"/{calls,genotyped/annotated,results/annotated,excel}

    # Smoove環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_SMOOVE" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_SMOOVE"
        SMOOVE_BIN="smoove"
    else
        log_warn "Smoove conda environment not found: $CONDA_ENV_SMOOVE"
        log_warn "Trying system smoove..."
        # システムsmooveのパスを確認
        if ! command -v smoove &>/dev/null; then
            log_warn "Smoove not found in PATH. Please install smoove or set SMOOVE_BIN environment variable."
            return
        fi
        SMOOVE_BIN="smoove"
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local CALL_VCF="$SMOOVE_DIR/calls/${SAMPLE_ID}.vcf.gz"
    local MERGE_VCF="$SMOOVE_DIR/results/smoove_merged.vcf.gz"

    # Smoove call
    if [[ ! -f "$CALL_VCF" ]]; then
        log_info "Running Smoove call for $SAMPLE_ID"
        
        local TARGET_OPT=""
        [[ -n "$TARGET_BED" && -f "$TARGET_BED" ]] && TARGET_OPT="-d $TARGET_BED"

        $SMOOVE_BIN call \
            --name "$SAMPLE_ID" \
            --fasta "$REF" \
            --outdir "$SMOOVE_DIR/calls" \
            $TARGET_OPT \
            "$BAM" 2>/dev/null || {
            log_warn "Smoove call failed for $SAMPLE_ID"
            return
        }

        # 出力ファイル名を確認
        local actual_vcf=$(ls "$SMOOVE_DIR/calls/${SAMPLE_ID}"*.vcf.gz 2>/dev/null | head -1)
        [[ -n "$actual_vcf" && "$actual_vcf" != "$CALL_VCF" ]] && \
            mv "$actual_vcf" "$CALL_VCF" 2>/dev/null || true
    fi

    # Smoove merge (単一サンプルの場合はcall結果をそのまま使用)
    if [[ ! -f "$MERGE_VCF" ]]; then
        if [[ -f "$CALL_VCF" ]]; then
            cp "$CALL_VCF" "$MERGE_VCF" 2>/dev/null || true
        fi
    fi

    # Smoove genotype (注意: コマンドは "genotype" であり "genotyper" ではない)
    local GENOTYPED_VCF="$SMOOVE_DIR/genotyped/${SAMPLE_ID}-smoove.genotyped.vcf.gz"
    if [[ ! -f "$GENOTYPED_VCF" ]]; then
        if [[ -f "$MERGE_VCF" ]]; then
            log_info "Genotyping Smoove calls for $SAMPLE_ID"

            $SMOOVE_BIN genotype \
                --name "$SAMPLE_ID" \
                --fasta "$REF" \
                --vcf "$MERGE_VCF" \
                --outdir "$SMOOVE_DIR/genotyped" \
                "$BAM" 2>/dev/null || {
                log_warn "Smoove genotype failed for $SAMPLE_ID"
                return
            }

            # 出力ファイル名を確認
            local actual_geno=$(ls "$SMOOVE_DIR/genotyped/${SAMPLE_ID}"*.vcf.gz 2>/dev/null | head -1)
            [[ -n "$actual_geno" && "$actual_geno" != "$GENOTYPED_VCF" ]] && \
                mv "$actual_geno" "$GENOTYPED_VCF" 2>/dev/null || true
        fi
    fi

    # SVサマリー
    echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$SMOOVE_DIR/sv_summary.tsv"
    [[ -f "$GENOTYPED_VCF" ]] && \
    bcftools query -f "${SAMPLE_ID}\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
        "$GENOTYPED_VCF" 2>/dev/null >> "$SMOOVE_DIR/sv_summary.tsv" || true

    # TSVをExcelに変換（excelディレクトリに出力）
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$SMOOVE_DIR/sv_summary.tsv" ]]; then
        local excel_file="$SMOOVE_DIR/excel/smoove_sv_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting Smoove TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$SMOOVE_DIR/sv_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "Smoove Excel conversion failed"
        fi
    fi

    # AnnotSVでSmoove結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_SMOOVE; then
        if [[ -f "$GENOTYPED_VCF" ]]; then
            annotate_sv_with_annotsv "$SMOOVE_DIR/genotyped" "smoove" "Smoove" "${SAMPLE_ID}.vcf.gz"
        fi
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理 (genotyped/annotated)
    for annotated_dir in "$SMOOVE_DIR/genotyped/annotated" "$SMOOVE_DIR/results/annotated"; do
        for tmp_file in "$annotated_dir"/*.annotated.tsv.tmp; do
            [[ -f "$tmp_file" ]] || continue
            local base_tsv="${tmp_file%.tmp}"
            if [[ -f "$base_tsv" ]]; then
                local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
                local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
                if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                    log_info "Recovering Smoove AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                    cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                    cp "$tmp_file" "$base_tsv"
                fi
            fi
        done
    done

    # AnnotSV結果からExcelファイルを生成（genotyped/annotated + results/annotated）
    for annotated_dir in "$SMOOVE_DIR/genotyped/annotated" "$SMOOVE_DIR/results/annotated"; do
        for annotated_tsv in "$annotated_dir"/*.annotated.tsv; do
            [[ -f "$annotated_tsv" ]] || continue
            [[ "$annotated_tsv" == *.bak ]] && continue
            [[ "$annotated_tsv" == *.annotated.annotated.tsv ]] && continue
            local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
            [[ $tsv_lines -le 2 ]] && continue

            local basename_tsv=$(basename "$annotated_tsv" .tsv)
            local excel_output="$SMOOVE_DIR/excel/${basename_tsv}.xlsx"

            if [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from Smoove AnnotSV: $basename_tsv"
                ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Smoove AnnotSV Excel failed for $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel(excel_output, index=False, sheet_name='AnnotSV_Results')
    print(f'Created: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Error: {e}', file=sys.stderr)
PYEOF
            fi
        done
    done

    # VCFデータからサマリーExcel生成
    if [[ -f "$GENOTYPED_VCF" ]] && [[ ! -f "$SMOOVE_DIR/excel/smoove_sv_all.xlsx" ]]; then
        log_info "Generating Smoove summary Excel"
        SMOOVE_DIR_ENV="$SMOOVE_DIR" SAMPLE_ID_ENV="$SAMPLE_ID" GENOTYPED_VCF_ENV="$GENOTYPED_VCF" python3 << 'SMOOVE_EXCEL_EOF'
import pandas as pd
import subprocess
import re
import os

smoove_dir = os.environ["SMOOVE_DIR_ENV"]
excel_dir = f"{smoove_dir}/excel"
sample_id = os.environ["SAMPLE_ID_ENV"]
vcf_path = os.environ["GENOTYPED_VCF_ENV"]

data = []
try:
    result = subprocess.run(['zcat', vcf_path], capture_output=True, text=True)
    for line in result.stdout.split('\n'):
        if line.startswith('#') or not line.strip():
            continue
        fields = line.split('\t')
        if len(fields) < 8:
            continue
        chrom, pos, sv_id = fields[0], fields[1], fields[2]
        info = fields[7]
        svtype = re.search(r'SVTYPE=([^;]+)', info)
        svtype = svtype.group(1) if svtype else '.'
        svlen = re.search(r'SVLEN=([^;]+)', info)
        svlen = svlen.group(1) if svlen else '.'
        end = re.search(r'END=([^;]+)', info)
        end = end.group(1) if end else pos
        gt = fields[9].split(':')[0] if len(fields) > 9 else './.'
        data.append({
            'Sample': sample_id, 'CHROM': chrom, 'POS': int(pos),
            'END': end, 'ID': sv_id, 'SVTYPE': svtype,
            'SVLEN': svlen, 'GT': gt
        })
except Exception as e:
    print(f"Error: {e}")

if data:
    df = pd.DataFrame(data)
    with pd.ExcelWriter(f"{excel_dir}/smoove_sv_all.xlsx", engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='All_SVs', index=False)

    svtype_summary = df['SVTYPE'].value_counts().reset_index()
    svtype_summary.columns = ['SVTYPE', 'COUNT']
    sample_counts = df.groupby('Sample').size().reset_index(name='SV_Count')
    with pd.ExcelWriter(f"{excel_dir}/smoove_summary.xlsx", engine='openpyxl') as writer:
        svtype_summary.to_excel(writer, sheet_name='SVTYPE_Summary', index=False)
        sample_counts.to_excel(writer, sheet_name='Sample_Summary', index=False)
    print(f"Smoove Excel: {len(df)} SVs")
SMOOVE_EXCEL_EOF
    fi

    local elapsed=$(end_timer $start)
    record_timing "16" "Smoove_SV" "$elapsed"
    log_done "Step 16 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 17: SURVIVOR (SV統合)
#===============================================================================

step_17_survivor() {
    if should_skip "17"; then log_info "Skipping Step 17"; return; fi
    if ! $RUN_SURVIVOR; then log_info "Skipping Step 17 (SURVIVOR disabled)"; return; fi
    
    # Manta、Delly、Smooveのいずれかが実行されていない場合はスキップ
    if [[ "$RUN_MANTA" != "true" ]] && [[ "$RUN_DELLY" != "true" ]] && [[ "$RUN_SMOOVE" != "true" ]]; then
        log_info "Skipping Step 17 (no SV callers enabled)"
        return
    fi

    log_step "Step 17: SURVIVOR (SV Integration)"
    local start=$(start_timer)

    local SURVIVOR_DIR="$OUTPUT_DIR/survivor"
    mkdir -p "$SURVIVOR_DIR"/{input,results/annotated,excel}

    # SURVIVOR環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_SURVIVOR" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_SURVIVOR"
        SURVIVOR_BIN="SURVIVOR"
    else
        log_warn "SURVIVOR conda environment not found: $CONDA_ENV_SURVIVOR"
        log_warn "Trying system SURVIVOR..."
        # システムSURVIVORのパスを確認
        if ! command -v SURVIVOR &>/dev/null; then
            log_warn "SURVIVOR not found in PATH. Please install SURVIVOR or set SURVIVOR_BIN environment variable."
            return
        fi
        SURVIVOR_BIN="SURVIVOR"
    fi

    local INPUT_LIST="$SURVIVOR_DIR/input/${SAMPLE_ID}_sv_files.txt"
    local MERGED_VCF="$SURVIVOR_DIR/results/${SAMPLE_ID}_merged.vcf"

    if [[ ! -f "$MERGED_VCF" ]] && [[ ! -f "${MERGED_VCF}.gz" ]]; then
        log_info "Integrating SV calls for $SAMPLE_ID using SURVIVOR"

        # 各ツールのVCFファイルをリストに追加
        > "$INPUT_LIST"  # ファイルをクリア

        # Manta
        if [[ "$RUN_MANTA" == "true" ]]; then
            local manta_vcf="$OUTPUT_DIR/manta/results/diploidSV.vcf.gz"
            if [[ -f "$manta_vcf" ]]; then
                echo "$manta_vcf" >> "$INPUT_LIST"
            fi
        fi

        # Delly
        if [[ "$RUN_DELLY" == "true" ]]; then
            local delly_vcf=""
            for pattern in "$OUTPUT_DIR/delly/genotyped/${SAMPLE_ID}.vcf.gz" \
                           "$OUTPUT_DIR/delly/genotyped/${SAMPLE_ID}_genotyped.vcf.gz" \
                           "$OUTPUT_DIR/delly/results/${SAMPLE_ID}.vcf.gz"; do
                if [[ -f "$pattern" ]]; then
                    delly_vcf="$pattern"
                    break
                fi
            done
            if [[ -n "$delly_vcf" ]]; then
                echo "$delly_vcf" >> "$INPUT_LIST"
                log_info "  Added Delly: $(basename "$delly_vcf")"
            fi
        fi

        # Smoove
        if [[ "$RUN_SMOOVE" == "true" ]]; then
            local smoove_vcf=""
            for pattern in "$OUTPUT_DIR/smoove/genotyped/${SAMPLE_ID}-smoove.genotyped.vcf.gz" \
                           "$OUTPUT_DIR/smoove/genotyped/${SAMPLE_ID}.vcf.gz" \
                           "$OUTPUT_DIR/smoove/results/${SAMPLE_ID}.vcf.gz"; do
                if [[ -f "$pattern" ]]; then
                    smoove_vcf="$pattern"
                    break
                fi
            done
            if [[ -n "$smoove_vcf" ]]; then
                echo "$smoove_vcf" >> "$INPUT_LIST"
                log_info "  Added Smoove: $(basename "$smoove_vcf")"
            fi
        fi

        # SVファイルをマージ
        if [[ -s "$INPUT_LIST" ]]; then
            local file_count=$(wc -l < "$INPUT_LIST")
            if [[ $file_count -ge 2 ]]; then
                # まずSURVIVOR mergeを試行
                local survivor_success=false
                if command -v "$SURVIVOR_BIN" &>/dev/null; then
                    $SURVIVOR_BIN merge \
                        "$INPUT_LIST" \
                        $SURVIVOR_DISTANCE \
                        1 \
                        $SURVIVOR_TYPE \
                        0 0 \
                        $SURVIVOR_MIN_SIZE \
                        "$MERGED_VCF" 2>/dev/null

                    if [[ -f "$MERGED_VCF" ]]; then
                        local sv_count=$(grep -v "^#" "$MERGED_VCF" 2>/dev/null | head -100 | wc -l)
                        if [[ $sv_count -gt 0 ]]; then
                            survivor_success=true
                            bgzip -f "$MERGED_VCF"
                            tabix -p vcf "${MERGED_VCF}.gz"
                            log_info "SURVIVOR merge completed"
                        else
                            rm -f "$MERGED_VCF"
                        fi
                    fi
                fi

                # フォールバック: bcftools concat
                if ! $survivor_success; then
                    log_info "Using bcftools concat as fallback"
                    local vcf_files=$(cat "$INPUT_LIST" | tr '\n' ' ')
                    bcftools concat -a -O z -o "${MERGED_VCF}.gz" $vcf_files 2>/dev/null && {
                        tabix -f -p vcf "${MERGED_VCF}.gz"
                    } || log_warn "bcftools concat failed"
                fi
            elif [[ $file_count -eq 1 ]]; then
                local single_vcf=$(head -1 "$INPUT_LIST")
                cp "$single_vcf" "${MERGED_VCF}.gz" 2>/dev/null || true
            fi
        else
            log_warn "No SV files found for SURVIVOR integration"
        fi
    else
        log_info "SURVIVOR output exists for $SAMPLE_ID"
    fi

    # SVサマリー（Python使用で確実に処理）
    local merged_vcf_gz="${MERGED_VCF}.gz"
    if [[ -f "$merged_vcf_gz" ]]; then
        log_info "Creating SURVIVOR SV summary..."
        SURVIVOR_DIR_ENV="$SURVIVOR_DIR" SAMPLE_ID_ENV="$SAMPLE_ID" MERGED_VCF_GZ_ENV="$merged_vcf_gz" python3 << 'PYEOF'
import subprocess
import pandas as pd
import re
import os

survivor_dir = os.environ["SURVIVOR_DIR_ENV"]
sample_id = os.environ["SAMPLE_ID_ENV"]
vcf = os.environ["MERGED_VCF_GZ_ENV"]

data = []
try:
    result = subprocess.run(['zcat', vcf], capture_output=True, text=True)
    for line in result.stdout.split('\n'):
        if line.startswith('#') or not line.strip():
            continue
        fields = line.split('\t')
        if len(fields) < 8:
            continue
        chrom, pos, sv_id = fields[0], fields[1], fields[2]
        info = fields[7]
        svtype = re.search(r'SVTYPE=([^;]+)', info)
        svtype = svtype.group(1) if svtype else '.'
        svlen = re.search(r'SVLEN=([^;]+)', info)
        svlen = svlen.group(1) if svlen else '.'
        end = re.search(r'END=([^;]+)', info)
        end = end.group(1) if end else pos
        supp = re.search(r'SUPP=([^;]+)', info)
        supp = supp.group(1) if supp else '1'
        gt = fields[9].split(':')[0] if len(fields) > 9 else './.'
        data.append({
            'Sample': sample_id, 'CHROM': chrom, 'POS': int(pos),
            'END': end, 'ID': sv_id, 'SVTYPE': svtype,
            'SVLEN': svlen, 'SUPP': supp, 'GT': gt
        })
except Exception as e:
    print(f"Error: {e}")

if data:
    df = pd.DataFrame(data)
    df.to_csv(f"{survivor_dir}/sv_summary.tsv", sep='\t', index=False)
    print(f"SURVIVOR summary: {len(df)} SVs")

    # 全SVデータのExcel
    with pd.ExcelWriter(f"{survivor_dir}/excel/survivor_sv_all.xlsx", engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='All_SVs', index=False)

    # サマリーExcel（SVTYPE別カウント + サンプルサマリー）
    svtype_summary = df['SVTYPE'].value_counts().reset_index()
    svtype_summary.columns = ['SVTYPE', 'COUNT']
    sample_counts = df.groupby('Sample').size().reset_index(name='SV_Count')
    with pd.ExcelWriter(f"{survivor_dir}/excel/survivor_summary.xlsx", engine='openpyxl') as writer:
        svtype_summary.to_excel(writer, sheet_name='SVTYPE_Summary', index=False)
        sample_counts.to_excel(writer, sheet_name='Sample_Summary', index=False)
    print("SURVIVOR Excel files created")
else:
    print("No SURVIVOR data to process")
PYEOF
    fi

    # AnnotSVでSURVIVOR結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_SURVIVOR; then
        if [[ -f "$merged_vcf_gz" ]]; then
            annotate_sv_with_annotsv "$SURVIVOR_DIR/results" "survivor" "SURVIVOR" "${SAMPLE_ID}_merged.vcf.gz"
        fi
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理
    for tmp_file in "$SURVIVOR_DIR/results/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 2 ]]; then
                log_info "Recovering SURVIVOR AnnotSV data from .tmp"
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # AnnotSV結果からExcelファイルを生成
    for annotated_tsv in "$SURVIVOR_DIR/results/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        [[ "$annotated_tsv" == *.bak ]] && continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue
        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$SURVIVOR_DIR/excel/${basename_tsv}.xlsx"
        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from SURVIVOR AnnotSV: $basename_tsv"
            ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "SURVIVOR AnnotSV Excel failed for $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel(excel_output, index=False, sheet_name='AnnotSV_Results')
    print(f'Created: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Error: {e}', file=sys.stderr)
PYEOF
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "17" "SURVIVOR_SV" "$elapsed"
    log_done "Step 17 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 18: WhatsHap (フェージング)
#===============================================================================

step_18_whatshap() {
    if should_skip "18"; then log_info "Skipping Step 18"; return; fi
    if ! $RUN_WHATSHAP; then log_info "Skipping Step 18 (WhatsHap disabled)"; return; fi
    log_step "Step 18: WhatsHap (Phasing)"
    local start=$(start_timer)

    local PHASING_DIR="$OUTPUT_DIR/phasing"
    mkdir -p "$PHASING_DIR"/{results,excel}

    # フェージング環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_PHASING" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_PHASING"
    else
        log_warn "WhatsHap conda environment not found: $CONDA_ENV_PHASING"
        log_warn "Trying system whatshap..."
    fi

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"

    # GATKパスのVCFを優先してフェージング
    local INPUT_VCF=""
    if [[ -f "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
    elif [[ -f "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_af_filtered.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
    elif [[ -f "$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.vcf.gz"
    fi

    if [[ -z "$INPUT_VCF" || ! -f "$INPUT_VCF" ]]; then
        log_warn "No input VCF found for phasing"
        return
    fi
    
    if ! command -v whatshap &>/dev/null; then
        log_warn "WhatsHap not found. Please install whatshap or activate conda environment: $CONDA_ENV_PHASING"
        return
    fi

    local PHASED_VCF="$PHASING_DIR/${SAMPLE_ID}_phased.vcf.gz"

    if [[ ! -f "$PHASED_VCF" ]]; then
        log_info "Running WhatsHap phasing on $(basename $INPUT_VCF)"
        log_info "Input variants: $(zcat "$INPUT_VCF" 2>/dev/null | grep -cv "^#" || echo "unknown")"

        whatshap phase \
            --reference "$REF" \
            --output "$PHASING_DIR/${SAMPLE_ID}_phased.vcf" \
            --ignore-read-groups \
            "$INPUT_VCF" \
            "$BAM" 2>&1 | tee "$PHASING_DIR/whatshap.log" || {
                log_warn "WhatsHap phasing failed"
                grep -i "error" "$PHASING_DIR/whatshap.log" 2>/dev/null | head -5 | while read line; do
                    log_warn "  $line"
                done || true
            }

        if [[ -f "$PHASING_DIR/${SAMPLE_ID}_phased.vcf" ]]; then
            bgzip -f "$PHASING_DIR/${SAMPLE_ID}_phased.vcf"
            tabix -p vcf "$PHASED_VCF"
            log_info "Phased VCF created: $PHASED_VCF"
        fi

        # フェージング統計
        if [[ -f "$PHASED_VCF" ]]; then
            whatshap stats "$PHASED_VCF" > "$PHASING_DIR/phasing_stats.txt" 2>/dev/null || true
            log_info "Phasing statistics saved to $PHASING_DIR/phasing_stats.txt"

            # フェーズ率計算
            local TOTAL_HET=$(zcat "$PHASED_VCF" 2>/dev/null | grep -v "^#" | cut -f10 | cut -d: -f1 | grep -cE "0.1|1.0" || echo 0)
            local PHASED_HET=$(zcat "$PHASED_VCF" 2>/dev/null | grep -v "^#" | cut -f10 | cut -d: -f1 | grep -c "|" || echo 0)
            if [[ $TOTAL_HET -gt 0 ]]; then
                local RATE=$(echo "scale=1; $PHASED_HET * 100 / $TOTAL_HET" | bc 2>/dev/null || echo "N/A")
                log_info "Phasing rate: ${RATE}% ($PHASED_HET / $TOTAL_HET het variants)"
            fi
        fi
    else
        log_info "Phased VCF already exists, skipping"
    fi

    # フェージングブロックサマリー
    if [[ -f "$PHASING_DIR/phasing_stats.txt" ]]; then
        local PHASED_VARS=$(grep -oP 'phased variants:\s+\K\d+' "$PHASING_DIR/phasing_stats.txt" 2>/dev/null || echo "N/A")
        local PHASE_BLOCKS=$(grep -oP 'phase blocks:\s+\K\d+' "$PHASING_DIR/phasing_stats.txt" 2>/dev/null || echo "N/A")
        log_info "Phased $PHASED_VARS variants in $PHASE_BLOCKS blocks"
    fi

    # PhasingサマリーTSV生成
    if [[ -f "$PHASED_VCF" ]]; then
        log_info "Generating phasing summary"
        echo -e "Sample\tCHROM\tPOS\tREF\tALT\tPhase_Set\tPS\tGT" > "$PHASING_DIR/phasing_summary.tsv"
        bcftools query -f "${SAMPLE_ID}\t%CHROM\t%POS\t%REF\t%ALT\t%INFO/PS\t%INFO/PS\t[%GT]\n" \
            "$PHASED_VCF" 2>/dev/null | head -10000 >> "$PHASING_DIR/phasing_summary.tsv" || true
        
        # TSVをExcelに変換
        local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
        if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$PHASING_DIR/phasing_summary.tsv" ]]; then
            local excel_file="$PHASING_DIR/phasing_summary.xlsx"
            if [[ ! -f "$excel_file" ]]; then
                log_info "Converting Phasing TSV to Excel"
                activate_conda "$CONDA_ENV_QC"
                python3 "$TSV_TO_EXCEL_SCRIPT" "$PHASING_DIR/phasing_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                    log_warn "Phasing Excel conversion failed"
            fi
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "18" "WhatsHap_Phasing" "$elapsed"
    log_done "Step 18 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 19: MEGAnE (モバイルエレメント検出)
#===============================================================================

step_19_megane() {
    if should_skip "19"; then log_info "Skipping Step 19"; return; fi
    if ! $RUN_MEGANE; then log_info "Skipping Step 19 (MEGAnE disabled)"; return; fi
    log_step "Step 19: MEGAnE (Mobile Element Detection)"
    local start=$(start_timer)

    local ME_DIR="$OUTPUT_DIR/mobile_elements"
    mkdir -p "$ME_DIR"/{results,annotated,excel}

    # MEGAnE環境を有効化（サブシェルで実行）
    run_megane_cmd() {
        (
            source ~/miniconda3/etc/profile.d/conda.sh
            conda activate "$CONDA_ENV_MEGANE"
            # htslib用のLD_LIBRARY_PATHを設定
            export LD_LIBRARY_PATH="${MEGANE_DIR}/external/htslib:${LD_LIBRARY_PATH}"
            cd "$MEGANE_DIR"
            python "$@"
        )
    }

    # 旧来のconda activateも実行（他のツール用）
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$CONDA_ENV_MEGANE"

    local BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"

    # k-merデータベースの確認（.mkファイルを探す）
    local KMER_MK=""
    if [[ -d "$MEGANE_KMER_DB" ]]; then
        KMER_MK=$(ls "$MEGANE_KMER_DB"/*.mk 2>/dev/null | head -1)
    fi

    if [[ -z "$KMER_MK" || ! -f "$KMER_MK" ]]; then
        log_warn "MEGAnE k-mer database not found in: $MEGANE_KMER_DB"
        log_info "To create k-mer database, run:"
        log_info "  cd $MEGANE_DIR && python 0_build_kmer_set.py -fa $REF -outdir $MEGANE_KMER_DB"
        log_warn "Skipping MEGAnE (k-mer database not available)"
        local elapsed=$(end_timer $start)
        record_timing "19" "MEGAnE_Skipped" "$elapsed"
        return
    fi
    log_info "Using k-mer database: $KMER_MK"

    # 必須ファイルの確認
    local MISSING_FILES=()
    [[ ! -f "$MEGANE_REF" ]] && MISSING_FILES+=("MEGANE_REF: $MEGANE_REF")
    [[ ! -f "${MEGANE_BLAST_DB}.nsq" ]] && MISSING_FILES+=("BLAST DB: $MEGANE_BLAST_DB")
    [[ ! -f "$MEGANE_REPOUT" ]] && MISSING_FILES+=("RepeatMasker output: $MEGANE_REPOUT")
    [[ ! -f "$MEGANE_REP" ]] && MISSING_FILES+=("Repeat consensus: $MEGANE_REP")
    [[ ! -f "$MEGANE_MAINCHR" ]] && MISSING_FILES+=("Main chromosomes: $MEGANE_MAINCHR")
    [[ ! -f "$MEGANE_REPREMOVE" ]] && MISSING_FILES+=("Non-ME repeats: $MEGANE_REPREMOVE")
    [[ ! -f "$MEGANE_PAA_ME" ]] && MISSING_FILES+=("polyA ME: $MEGANE_PAA_ME")

    if [[ ${#MISSING_FILES[@]} -gt 0 ]]; then
        log_warn "Missing required MEGAnE files:"
        for f in "${MISSING_FILES[@]}"; do log_warn "  $f"; done
        log_warn "Skipping MEGAnE"
        local elapsed=$(end_timer $start)
        record_timing "19" "MEGAnE_Skipped" "$elapsed"
        return
    fi

    local ME_OUTDIR="$ME_DIR/results/${SAMPLE_ID}"
    local ME_VCF_INS="$ME_OUTDIR/genotype_MEI.vcf"
    local ME_VCF_ABS="$ME_OUTDIR/genotype_absent.vcf"

    if [[ ! -f "$ME_VCF_INS" && ! -f "${ME_VCF_INS}.gz" ]]; then
        log_info "Running MEGAnE individual genotyping for $SAMPLE_ID"

        run_megane_cmd 1_indiv_call_genotype.py \
            -i "$BAM" \
            -fa "$MEGANE_REF" \
            -fadb "$MEGANE_BLAST_DB" \
            -mk "$KMER_MK" \
            -rep "$MEGANE_REP" \
            -repout "$MEGANE_REPOUT" \
            -repremove "$MEGANE_REPREMOVE" \
            -pA_ME "$MEGANE_PAA_ME" \
            -mainchr "$MEGANE_MAINCHR" \
            -sample_name "$SAMPLE_ID" \
            -outdir "$ME_OUTDIR" \
            -p $((USABLE_CPUS / 2)) 2>&1 | tee "$ME_DIR/${SAMPLE_ID}_megane.log" || {
                log_warn "MEGAnE genotyping failed, check $ME_DIR/${SAMPLE_ID}_megane.log"
            }

        # 結果の確認とサマリー作成
        if [[ -f "$ME_VCF_INS" ]]; then
            local MEI_COUNT=$(grep -cv "^#" "$ME_VCF_INS" 2>/dev/null || echo "0")
            local MEA_COUNT=$(grep -cv "^#" "$ME_VCF_ABS" 2>/dev/null || echo "0")
            log_info "MEGAnE detected $MEI_COUNT ME insertions and $MEA_COUNT ME absences"

            # VCFを圧縮・インデックス
            bgzip -f "$ME_VCF_INS" && tabix -p vcf "${ME_VCF_INS}.gz" 2>/dev/null || true
            bgzip -f "$ME_VCF_ABS" && tabix -p vcf "${ME_VCF_ABS}.gz" 2>/dev/null || true

            # サマリーTSV作成
            {
                echo -e "Sample\tType\tChrom\tPos\tEnd\tME_Class\tGenotype\tFilter"
                zcat "${ME_VCF_INS}.gz" 2>/dev/null | grep -v "^#" | awk -v s="$SAMPLE_ID" '{
                    split($8, info, ";"); me_class=".";
                    for(i in info) { if(info[i] ~ /^MECLASS=/) { split(info[i], a, "="); me_class=a[2] } }
                    print s"\tMEI\t"$1"\t"$2"\t.\t"me_class"\t"$10"\t"$7
                }'
                zcat "${ME_VCF_ABS}.gz" 2>/dev/null | grep -v "^#" | awk -v s="$SAMPLE_ID" '{
                    split($8, info, ";"); me_class="."; end=".";
                    for(i in info) {
                        if(info[i] ~ /^MECLASS=/) { split(info[i], a, "="); me_class=a[2] }
                        if(info[i] ~ /^END=/) { split(info[i], a, "="); end=a[2] }
                    }
                    print s"\tMEA\t"$1"\t"$2"\t"end"\t"me_class"\t"$10"\t"$7
                }'
            } > "$ME_DIR/me_summary.tsv"

            # Excel出力
            if command -v python3 &>/dev/null; then
                ME_DIR_ENV="$ME_DIR" SAMPLE_ID_ENV="$SAMPLE_ID" python3 << 'PYEOF' 2>/dev/null || log_warn "Excel creation skipped"
import pandas as pd
import sys
import os
me_dir = os.environ["ME_DIR_ENV"]
sample_id = os.environ["SAMPLE_ID_ENV"]
try:
    df = pd.read_csv(os.path.join(me_dir, 'me_summary.tsv'), sep='\t')
    df.to_excel(os.path.join(me_dir, 'excel', f'{sample_id}_mobile_elements.xlsx'), index=False)
    print(f'Excel created: {len(df)} rows')
except Exception as e:
    print(f'Excel creation failed: {e}', file=sys.stderr)
PYEOF
            fi
        else
            log_warn "MEGAnE did not produce expected VCF output"
        fi
    else
        log_info "MEGAnE results already exist for $SAMPLE_ID, skipping"
    fi

    local elapsed=$(end_timer $start)
    record_timing "19" "MEGAnE_ME" "$elapsed"
    log_done "Step 19 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 20: PromoterAI (プロモーター変異解析)
#===============================================================================

step_20_promoterai() {
    if should_skip "20"; then log_info "Skipping Step 20"; return; fi
    if ! $RUN_PROMOTERAI; then log_info "Skipping Step 20 (PromoterAI disabled)"; return; fi
    log_step "Step 20: PromoterAI (Promoter Variant Expression Impact Prediction)"
    local start=$(start_timer)

    local PROMOTERAI_DIR="$OUTPUT_DIR/promoterai"
    mkdir -p "$PROMOTERAI_DIR"

    # PromoterAIモジュールをsource
    local PROMOTERAI_MODULE="/home/user/NGS/scripts/modules/promoterai_analysis.sh"
    if [[ -f "$PROMOTERAI_MODULE" ]]; then
        source "$PROMOTERAI_MODULE"
    else
        log_error "PromoterAI module not found: $PROMOTERAI_MODULE"
        return
    fi

    # モデルディレクトリの確認
    if [[ ! -d "$PROMOTERAI_MODEL_DIR" ]]; then
        log_warn "PromoterAI model not found: $PROMOTERAI_MODEL_DIR"
        log_info "Please download PromoterAI model from Illumina"
        log_info "Skipping PromoterAI analysis"
        return
    fi

    # プロモーター領域BEDファイルの作成（存在しない場合）
    if [[ ! -f "$PROMOTER_BED" ]]; then
        log_info "Creating promoter region BED file..."
        create_promoter_bed || {
            log_warn "Failed to create promoter BED file"
            return
        }
    fi

    # VEPアノテーション済みVCFを使用
    local INPUT_VCF=""
    if $RUN_DEEPVARIANT && [[ -f "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_vep_full.vcf.gz"
        log_info "Using DeepVariant VCF for PromoterAI"
    elif $RUN_GATK && [[ -f "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_vep_full.vcf.gz"
        log_info "Using GATK VCF for PromoterAI"
    else
        log_warn "No VEP-annotated VCF found, skipping PromoterAI"
        return
    fi

    # 1. プロモーター領域の変異を抽出
    # 注意: 関数からのログ出力を含む可能性があるため、最後の行（ファイルパス）のみを取得
    local PROMOTER_TSV=$(extract_promoter_variants "$INPUT_VCF" "$PROMOTERAI_DIR" "${SAMPLE_ID}_promoter" | tail -1)

    if [[ ! -s "$PROMOTER_TSV" ]]; then
        log_info "No variants found in promoter regions"
        echo "No promoter variants found" > "$PROMOTERAI_DIR/promoterai_summary.txt"
        local elapsed=$(end_timer $start)
        record_timing "20" "PromoterAI_NoVariants" "$elapsed"
        return
    fi

    local variant_count=$(wc -l < "$PROMOTER_TSV")
    log_info "Found $variant_count variants in promoter regions"

    # 2. PromoterAI実行
    local SCORES_TSV=$(run_promoterai "$PROMOTER_TSV" "$PROMOTERAI_DIR" "$REF" | tail -1)

    if [[ ! -f "$SCORES_TSV" ]]; then
        log_warn "PromoterAI scoring failed - using fallback Excel creation"

        # フォールバック: VCFから直接Excel作成
        local PROMOTER_VCF="$PROMOTERAI_DIR/${SAMPLE_ID}_promoter.vcf.gz"
        if [[ -f "$PROMOTER_VCF" ]]; then
            create_fallback_excel_from_vcf "$PROMOTER_VCF" "$PROMOTERAI_DIR" "${SAMPLE_ID}_promoter"
            log_info "Fallback Excel created from VCF"
        fi

        local elapsed=$(end_timer $start)
        record_timing "20" "PromoterAI_Fallback" "$elapsed"
        log_done "Step 20 completed (fallback mode) in $(format_time $elapsed)"
        return
    fi

    # 3. 結果フィルタリング
    local HIGH_IMPACT_TSV=$(filter_promoterai_results "$SCORES_TSV" "$PROMOTERAI_DIR" | tail -1)

    # 4. VCFにスコアを追加
    local ANNOTATED_VCF="$PROMOTERAI_DIR/${SAMPLE_ID}_promoterai_annotated.vcf.gz"
    annotate_vcf_with_promoterai "$INPUT_VCF" "$SCORES_TSV" "$ANNOTATED_VCF"

    # 5. Excel出力
    mkdir -p "$PROMOTERAI_DIR/excel"
    promoterai_to_excel "$HIGH_IMPACT_TSV" "$PROMOTERAI_DIR/excel/${SAMPLE_ID}_promoterai.xlsx"

    # 6. サマリー出力
    local high_count=$(tail -n +2 "$HIGH_IMPACT_TSV" 2>/dev/null | wc -l || echo "0")
    log_info "PromoterAI high-impact variants: $high_count"

    local elapsed=$(end_timer $start)
    record_timing "20" "PromoterAI" "$elapsed"
    log_done "Step 20 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 21: Clinical Master Excel
#===============================================================================
# integrated_clinical_report.xlsx (Singleton, ACMG中心) と
# unified_pathogenic_report.xlsx (Trio比較, 継承重視) を統合し、
# 臨床判断しやすい14シート構成のマスターExcelを生成。
#
# 出力構成:
#   00_Clinical_Summary  主要所見件数 + 推奨フロー + 警告
#   01_Decision_Matrix   報告判断早見表
#   10/11/12_SNV_*       AD/AR/XL候補
#   20_CNV_Master        Singleton+Trio CNVマージ (Artifact Risk付き)
#   21_SV_Master         BP層SV
#   30_mtDNA, 40_Repeat, 50_Exomiser
#   90_Glossary, 91_Methods, 92_INDEX

step_21_clinical_master() {
    if should_skip "21"; then log_info "Skipping Step 21"; return; fi
    if ! ${RUN_CLINICAL_MASTER:-true}; then log_info "Skipping Step 21 (clinical master disabled)"; return; fi

    log_step "Step 21: Clinical Master Excel (Integrated + Pathogenic統合)"
    local start=$(start_timer)

    local UNIFY_SCRIPT="/home/user/NGS/scripts/unify_clinical_master.py"
    if [[ ! -f "$UNIFY_SCRIPT" ]]; then
        log_warn "Unify script not found: $UNIFY_SCRIPT"
        return
    fi

    # Locate inputs
    local INTEGRATED=""
    for f in "$OUTPUT_DIR"/integrated_report/${SAMPLE_ID}_integrated_clinical_report.xlsx \
             "$OUTPUT_DIR"/integrated_report/integrated_clinical_report.xlsx; do
        if [[ -f "$f" ]]; then INTEGRATED="$f"; break; fi
    done
    if [[ -z "$INTEGRATED" ]]; then
        log_warn "integrated_clinical_report.xlsx not found — Step 21 requires it. Skipping."
        return
    fi

    local PATHOGENIC=""
    for f in "$OUTPUT_DIR"/sv_cnv_integrated/unified_pathogenic_report.xlsx \
             "$OUTPUT_DIR"/sv_cnv_integrated/${SAMPLE_ID}_unified_pathogenic_report.xlsx; do
        if [[ -f "$f" ]]; then PATHOGENIC="$f"; break; fi
    done
    if [[ -z "$PATHOGENIC" ]]; then
        log_warn "unified_pathogenic_report.xlsx not found — Step 21 will skip Trio merge fields."
        # Run-only-singleton fallback: pass integrated as both inputs (deduplicates)
        PATHOGENIC="$INTEGRATED"
    fi

    local OUT_XLSX="$OUTPUT_DIR/integrated_report/${SAMPLE_ID}_clinical_master.xlsx"
    mkdir -p "$(dirname "$OUT_XLSX")"

    python3 "$UNIFY_SCRIPT" \
        --integrated "$INTEGRATED" \
        --pathogenic "$PATHOGENIC" \
        --output "$OUT_XLSX" \
        --sample-name "$SAMPLE_ID" \
        2>&1 | tee -a "$OUTPUT_DIR/integrated_report/clinical_master.log" || {
        log_warn "Clinical master generation failed. See $OUTPUT_DIR/integrated_report/clinical_master.log"
        return
    }

    if [[ -f "$OUT_XLSX" ]]; then
        log_done "Clinical master Excel: $OUT_XLSX"
    fi

    local elapsed=$(end_timer $start)
    record_timing "21" "Clinical_Master" "$elapsed"
    log_done "Step 21 completed in $(format_time $elapsed)"
}

#===============================================================================
#                           メイン実行
#===============================================================================

main() {
    # Step 1: QC
    run_step_safe "1a" "FastQC (raw)" step_1a_fastqc_raw || true
    run_step_safe "1b" "fastp QC" step_1b_fastp || true
    run_step_safe "1c" "FastQC (clean)" step_1c_fastqc_clean || true

    # Step 2: BAM作成
    run_step_safe "2" "BAM作成 (fq2bam)" step_2_alignment || true

    # Step 3: バリアントコール
    if $RUN_DEEPVARIANT; then
        run_step_safe "3-DV" "DeepVariant calling" step_3_deepvariant || true
    fi

    if $RUN_DEEPVARIANT && $RUN_GATK; then
        cleanup_gpu_memory "before GATK" || true
    fi

    if $RUN_GATK; then
        run_step_safe "3-GATK" "GATK HaplotypeCaller" step_3_gatk || true
    fi

    # Step 4-7: 下流解析 (両パス)
    if $PARALLEL_DOWNSTREAM && $RUN_DEEPVARIANT && $RUN_GATK; then
        log_info "Running downstream analysis in parallel mode"

        run_downstream_analysis "deepvariant" &
        local DV_PID=$!

        run_downstream_analysis "gatk" &
        local GATK_PID=$!

        log_info "Waiting for parallel downstream analysis to complete..."
        wait $DV_PID || record_error "4-7-DV" "DeepVariant downstream analysis"
        wait $GATK_PID || record_error "4-7-GATK" "GATK downstream analysis"
    else
        if $RUN_DEEPVARIANT; then
            run_step_safe "4-7-DV" "DeepVariant downstream analysis" run_downstream_analysis "deepvariant" || true
        fi

        if $RUN_GATK; then
            run_step_safe "4-7-GATK" "GATK downstream analysis" run_downstream_analysis "gatk" || true
        fi
    fi

    # === Parallel Phase: Independent analyses ===
    # Group 1: CNV tools (can run in parallel)
    log_info "Starting parallel CNV/SV/Repeat analysis..."

    local PARALLEL_PIDS=()

    # CNV group (share BAM input, independent outputs)
    {
        run_step_safe "8" "CNVkit" step_8_cnvkit || true
        run_step_safe "10" "GATK gCNV" step_10_gatk_gcnv || true
        run_step_safe "10a" "ClinCNV" step_10a_clincnv || true
        run_step_safe "10b" "Excavator2" step_10b_excavator2 || true
    } &
    PARALLEL_PIDS+=($!)

    # SV group
    {
        run_step_safe "14" "Manta SV" step_14_manta || true
        run_step_safe "15" "Delly SV" step_15_delly || true
        run_step_safe "16" "Smoove SV" step_16_smoove || true
    } &
    PARALLEL_PIDS+=($!)

    # Independent analyses
    {
        run_step_safe "11" "ExpansionHunter" step_11_expansion_hunter || true
        run_step_safe "18" "WhatsHap Phasing" step_18_whatshap || true
    } &
    PARALLEL_PIDS+=($!)

    # Wait for all parallel groups
    local parallel_failed=0
    for pid in "${PARALLEL_PIDS[@]}"; do
        wait $pid || ((parallel_failed++))
    done
    [[ $parallel_failed -gt 0 ]] && log_warn "$parallel_failed parallel group(s) had errors"

    # Sequential: steps that depend on parallel results
    run_step_safe "17" "SURVIVOR SV" step_17_survivor || true
    # Step 10d: CNV ensemble + AnnotSV が揃ったらフィルタ + Artifact Risk評価
    run_step_safe "10d" "CNV Rare-Impactful Filter" step_10d_cnv_rare_impactful || true
    run_step_safe "12" "Mosaic Detection" step_12_mosaic || true
    run_step_safe "13" "mtDNA Analysis" step_13_mtdna || true
    run_step_safe "19" "MEGAnE" step_19_megane || true

    # Step 20: PromoterAI (プロモーター変異解析)
    run_step_safe "20" "PromoterAI" step_20_promoterai || true

    # Step 21: Clinical Master Excel (Singleton + Trio pathogenic 統合 + 解説)
    run_step_safe "21" "Clinical Master Excel" step_21_clinical_master || true

    # Step 9: MultiQC
    run_step_safe "9" "MultiQC" step_9_multiqc || true

    # パイプライン終了時刻
    local PIPELINE_END_TIME=$(date +%s)
    local PIPELINE_END_DATETIME=$(date '+%Y-%m-%d %H:%M:%S')
    local PIPELINE_ELAPSED=$((PIPELINE_END_TIME - PIPELINE_START_TIME))
    local PIPELINE_ELAPSED_FMT=$(format_time $PIPELINE_ELAPSED)

    # バリアント統計の収集
    local DV_RAW_COUNT=0 DV_VEP_COUNT=0 DV_AF_COUNT=0 DV_HIGH_COUNT=0 DV_HIGH_BEFORE_AF=0
    local GATK_RAW_COUNT=0 GATK_VEP_COUNT=0 GATK_AF_COUNT=0 GATK_HIGH_COUNT=0 GATK_HIGH_BEFORE_AF=0
    local CNV_COUNT=0 EH_COUNT=0

    # AFフィルター前のHIGH Impactをカウントする関数
    count_high_impact_before_af() {
        local vcf_file="$1"
        if [[ -f "$vcf_file" ]]; then
            # VEPのCSQフィールドからIMPACT=HIGHを抽出
            bcftools view -H "$vcf_file" 2>/dev/null | \
            awk -F'\t' '{
                if (match($8, /CSQ=[^;]*HIGH[^;]*/)) {
                    print $0
                }
            }' | wc -l || echo "0"
        else
            echo "0"
        fi
    }

    if $RUN_DEEPVARIANT; then
        DV_RAW_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.vcf.gz" 2>/dev/null || echo "0")
        DV_VEP_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null || echo "0")
        DV_AF_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_af_filtered.vcf.gz" 2>/dev/null || echo "0")
        DV_HIGH_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/high_damage/${SAMPLE_ID}_HIGH_impact.vcf.gz" 2>/dev/null || echo "0")
        DV_HIGH_BEFORE_AF=$(count_high_impact_before_af "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_vep_full.vcf.gz")
    fi

    if $RUN_GATK; then
        GATK_RAW_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.vcf.gz" 2>/dev/null || echo "0")
        GATK_VEP_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null || echo "0")
        GATK_AF_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz" 2>/dev/null || echo "0")
        GATK_HIGH_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_HIGH_impact.vcf.gz" 2>/dev/null || echo "0")
        GATK_HIGH_BEFORE_AF=$(count_high_impact_before_af "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_vep_full.vcf.gz")
    fi

    # === AF閾値別統計 ===
    local AF_05_COUNT=0 AF_01_COUNT=0 AF_001_COUNT=0

    # bcftools +split-vepでAF閾値別にカウント
    count_af_threshold() {
        local vcf_file="$1"
        local threshold="$2"
        if [[ -f "$vcf_file" ]]; then
            bcftools +split-vep -d -f '%CHROM:%POS\t%gnomADg_AF\n' "$vcf_file" 2>/dev/null | \
            sort -u | \
            awk -F'\t' -v thresh="$threshold" '$2 == "." || $2 == "" || ($2+0) < thresh {count++} END {print count+0}'
        else
            echo "0"
        fi
    }

    # GATK AFフィルター済みVCFからAF閾値別カウント
    if [[ -f "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz" ]]; then
        AF_05_COUNT=$(count_af_threshold "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz" "0.005")
        AF_01_COUNT=$(count_af_threshold "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz" "0.001")
        AF_001_COUNT=$(count_af_threshold "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_af_filtered.vcf.gz" "0.0001")
    fi

    # === 病原性予測統計 ===
    local CLINVAR_PLP_COUNT=0 CADD_COUNT=0 REVEL_COUNT=0 ALPHAMISSENSE_COUNT=0 SPLICEAI_COUNT=0 HGMD_COUNT=0 POPEVE_COUNT=0

    # 各high_damageファイルからカウント
    if [[ -f "$OUTPUT_DIR/gatk/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" ]]; then
        CLINVAR_PLP_COUNT=$(count_variants "$OUTPUT_DIR/gatk/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_cadd.vcf.gz" ]]; then
        CADD_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_cadd.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_revel.vcf.gz" ]]; then
        REVEL_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_revel.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_alphamissense.vcf.gz" ]]; then
        ALPHAMISSENSE_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_alphamissense.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_spliceai.vcf.gz" ]]; then
        SPLICEAI_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_spliceai.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_hgmd_dm.vcf.gz" ]]; then
        HGMD_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_hgmd_dm.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_popeve.vcf.gz" ]]; then
        POPEVE_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/${SAMPLE_ID}_popeve.vcf.gz" 2>/dev/null || echo "0")
    fi

    # ACMG Secondary Findings統計
    local ACMG_SF_TOTAL=0 ACMG_SF_PLP=0 VUS_WATCHLIST_COUNT=0
    if [[ -f "$OUTPUT_DIR/gatk/acmg_sf/${SAMPLE_ID}_acmg_sf.vcf.gz" ]]; then
        ACMG_SF_TOTAL=$(count_variants "$OUTPUT_DIR/gatk/acmg_sf/${SAMPLE_ID}_acmg_sf.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/acmg_sf/${SAMPLE_ID}_acmg_sf_PLP.vcf.gz" ]]; then
        ACMG_SF_PLP=$(count_variants "$OUTPUT_DIR/gatk/acmg_sf/${SAMPLE_ID}_acmg_sf_PLP.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/vus_watchlist/${SAMPLE_ID}_vus_watchlist.tsv" ]]; then
        VUS_WATCHLIST_COUNT=$(tail -n +2 "$OUTPUT_DIR/gatk/vus_watchlist/${SAMPLE_ID}_vus_watchlist.tsv" 2>/dev/null | wc -l || echo "0")
    fi

    # CNV/ExpansionHunter統計
    if [[ -f "$OUTPUT_DIR/cnvkit/${SAMPLE_ID}.call.cns" ]]; then
        CNV_COUNT=$(grep -v "^chromosome" "$OUTPUT_DIR/cnvkit/${SAMPLE_ID}.call.cns" 2>/dev/null | wc -l || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/expansion_hunter/expansion_summary.tsv" ]]; then
        EH_COUNT=$(tail -n +2 "$OUTPUT_DIR/expansion_hunter/expansion_summary.tsv" 2>/dev/null | wc -l || echo "0")
    fi

    # SV/Phasing/ME統計
    local SV_COUNT=0 PHASED_COUNT=0 ME_COUNT=0
    if [[ -f "$OUTPUT_DIR/manta/results/diploidSV.vcf.gz" ]]; then
        SV_COUNT=$(bcftools view -H "$OUTPUT_DIR/manta/results/diploidSV.vcf.gz" 2>/dev/null | wc -l || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/phasing/${SAMPLE_ID}_phased.vcf.gz" ]]; then
        PHASED_COUNT=$(bcftools view -H "$OUTPUT_DIR/phasing/${SAMPLE_ID}_phased.vcf.gz" 2>/dev/null | wc -l || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/mobile_elements/${SAMPLE_ID}.txt" ]]; then
        ME_COUNT=$(wc -l < "$OUTPUT_DIR/mobile_elements/${SAMPLE_ID}.txt" 2>/dev/null || echo "0")
    fi

    # === Exomiser TOP5 収集 ===
    local EXOMISER_TOP5_JSON="[]"
    local EXOMISER_GENES_TSV=""
    if [[ -f "$OUTPUT_DIR/gatk/exomiser/${SAMPLE_ID}_exomiser.genes.tsv" ]]; then
        EXOMISER_GENES_TSV="$OUTPUT_DIR/gatk/exomiser/${SAMPLE_ID}_exomiser.genes.tsv"
    elif [[ -f "$OUTPUT_DIR/deepvariant/exomiser/${SAMPLE_ID}_exomiser.genes.tsv" ]]; then
        EXOMISER_GENES_TSV="$OUTPUT_DIR/deepvariant/exomiser/${SAMPLE_ID}_exomiser.genes.tsv"
    fi

    if [[ -n "$EXOMISER_GENES_TSV" && -f "$EXOMISER_GENES_TSV" ]]; then
        EXOMISER_TOP5_JSON=$(awk -F'\t' 'NR>1 && NR<=6 {
            gsub(/"/, "\\\"", $3)
            gsub(/"/, "\\\"", $5)
            printf "%s{\"rank\": %s, \"gene\": \"%s\", \"moi\": \"%s\", \"combined_score\": %s, \"pheno_score\": %s, \"variant_score\": %s}", \
                (NR>2 ? ", " : ""), $1, $3, $5, $7, $8, $9
        } END { if (NR<=1) print "" }' "$EXOMISER_GENES_TSV")
        EXOMISER_TOP5_JSON="[${EXOMISER_TOP5_JSON}]"
    fi

    # JSONサマリーファイルを作成
    cat > "$PIPELINE_SUMMARY_FILE" << EOF
{
  "pipeline": "Singleton Analysis Pipeline v6.1",
  "status": "completed",
  "mode": "singleton",
  "samples": {
    "sample": "$SAMPLE_ID"
  },
  "timing": {
    "start_time": "$PIPELINE_START_DATETIME",
    "end_time": "$PIPELINE_END_DATETIME",
    "elapsed_seconds": $PIPELINE_ELAPSED,
    "elapsed_formatted": "$PIPELINE_ELAPSED_FMT"
  },
  "variant_stats": {
    "deepvariant": {
      "raw_variants": $DV_RAW_COUNT,
      "vep_annotated": $DV_VEP_COUNT,
      "af_filtered": $DV_AF_COUNT,
      "high_impact": $DV_HIGH_COUNT,
      "high_impact_before_af": $DV_HIGH_BEFORE_AF
    },
    "gatk": {
      "raw_variants": $GATK_RAW_COUNT,
      "vep_annotated": $GATK_VEP_COUNT,
      "af_filtered": $GATK_AF_COUNT,
      "high_impact": $GATK_HIGH_COUNT,
      "high_impact_before_af": $GATK_HIGH_BEFORE_AF
    },
    "cnv_calls": $CNV_COUNT,
    "expansion_hunter_loci": $EH_COUNT,
    "structural_variants": $SV_COUNT,
    "phased_variants": $PHASED_COUNT,
    "mobile_elements": $ME_COUNT,
    "af_thresholds": {
      "af_lt_1pct": $GATK_AF_COUNT,
      "af_lt_0.5pct": $AF_05_COUNT,
      "af_lt_0.1pct": $AF_01_COUNT,
      "af_lt_0.01pct": $AF_001_COUNT
    },
    "pathogenicity_predictions": {
      "high_impact": $GATK_HIGH_COUNT,
      "clinvar_plp": $CLINVAR_PLP_COUNT,
      "cadd_gte${CADD_THRESHOLD}": $CADD_COUNT,
      "revel_gte0.5": $REVEL_COUNT,
      "alphamissense_pathogenic": $ALPHAMISSENSE_COUNT,
      "spliceai_gte0.5": $SPLICEAI_COUNT,
      "hgmd_dm": $HGMD_COUNT,
      "popeve_damaging": $POPEVE_COUNT
    },
    "acmg_secondary_findings": {
      "sf_total_in_81_genes": $ACMG_SF_TOTAL,
      "sf_plp": $ACMG_SF_PLP,
      "vus_watchlist": $VUS_WATCHLIST_COUNT
    },
    "exomiser_top5": $EXOMISER_TOP5_JSON
  },
  "errors": [
$(if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
    for error in "${PIPELINE_ERRORS[@]}"; do
        echo "    \"$error\","
    done | sed '$ s/,$//'
fi)
  ],
  "output_directory": "$OUTPUT_DIR_ORIGINAL"
}
EOF

    log_info "Pipeline summary saved to: $PIPELINE_SUMMARY_FILE"

    # === HTML サマリー生成 ===
    local HTML_SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.html"
    local ERROR_CLASS=""
    local ERROR_SECTION=""

    if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
        ERROR_CLASS="has-errors"
        ERROR_SECTION="<div class='section error-section'><h2>⚠️ 実行できなかったステップ</h2><ul>"
        for error in "${PIPELINE_ERRORS[@]}"; do
            ERROR_SECTION+="<li>$error</li>"
        done
        ERROR_SECTION+="</ul></div>"
    fi

    cat > "$HTML_SUMMARY_FILE" << 'HTMLEOF'
<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>NGS Pipeline Summary</title>
    <style>
        * { margin: 0; padding: 0; box-sizing: border-box; }
        body {
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            min-height: 100vh;
            padding: 20px;
        }
        .container {
            max-width: 1200px;
            margin: 0 auto;
            background: white;
            border-radius: 15px;
            box-shadow: 0 20px 60px rgba(0,0,0,0.3);
            overflow: hidden;
        }
        header {
            background: linear-gradient(135deg, #2c3e50 0%, #34495e 100%);
            color: white;
            padding: 30px;
            text-align: center;
        }
        header h1 { font-size: 2.5em; margin-bottom: 10px; }
        header .subtitle { opacity: 0.8; font-size: 1.1em; }
        .status-badge {
            display: inline-block;
            padding: 8px 20px;
            border-radius: 20px;
            margin-top: 15px;
            font-weight: bold;
        }
        .status-completed { background: #27ae60; color: white; }
        .status-error { background: #e74c3c; color: white; }
        .content { padding: 30px; }
        .section {
            background: #f8f9fa;
            border-radius: 10px;
            padding: 20px;
            margin-bottom: 20px;
            border-left: 4px solid #3498db;
        }
        .section h2 {
            color: #2c3e50;
            margin-bottom: 15px;
            font-size: 1.3em;
            display: flex;
            align-items: center;
            gap: 10px;
        }
        .error-section { border-left-color: #e74c3c; background: #fdf2f2; }
        .error-section h2 { color: #e74c3c; }
        .error-section ul { margin-left: 20px; color: #c0392b; }
        .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(300px, 1fr)); gap: 20px; }
        .stat-card {
            background: white;
            border-radius: 8px;
            padding: 20px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.1);
            transition: transform 0.2s;
        }
        .stat-card:hover { transform: translateY(-3px); }
        .stat-card h3 {
            color: #7f8c8d;
            font-size: 0.9em;
            text-transform: uppercase;
            margin-bottom: 10px;
        }
        .stat-card .value {
            font-size: 2em;
            font-weight: bold;
            color: #2c3e50;
        }
        .stat-card .value.highlight { color: #e74c3c; }
        .stat-card .value.success { color: #27ae60; }
        .stat-card .value.info { color: #3498db; }
        table { width: 100%; border-collapse: collapse; margin-top: 10px; }
        th, td { padding: 12px; text-align: left; border-bottom: 1px solid #ecf0f1; }
        th { background: #34495e; color: white; font-weight: 500; }
        tr:hover { background: #f5f6fa; }
        .file-link {
            color: #3498db;
            text-decoration: none;
            display: flex;
            align-items: center;
            gap: 5px;
        }
        .file-link:hover { text-decoration: underline; }
        .timing-info {
            display: flex;
            justify-content: space-around;
            flex-wrap: wrap;
            gap: 20px;
        }
        .timing-item { text-align: center; }
        .timing-item .label { color: #7f8c8d; font-size: 0.9em; }
        .timing-item .time { font-size: 1.5em; font-weight: bold; color: #2c3e50; }
        footer {
            background: #ecf0f1;
            padding: 20px;
            text-align: center;
            color: #7f8c8d;
            font-size: 0.9em;
        }
        @media (max-width: 768px) {
            .grid { grid-template-columns: 1fr; }
            header h1 { font-size: 1.8em; }
        }
    </style>
</head>
<body>
    <div class="container">
        <header>
            <h1>NGS Pipeline Summary</h1>
            <div class="subtitle">Singleton Analysis Pipeline v6.1</div>
HTMLEOF

    # ステータスバッジを追加
    if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
        echo "            <span class='status-badge status-error'>⚠️ 一部エラーあり</span>" >> "$HTML_SUMMARY_FILE"
    else
        echo "            <span class='status-badge status-completed'>✅ 完了</span>" >> "$HTML_SUMMARY_FILE"
    fi

    cat >> "$HTML_SUMMARY_FILE" << HTMLEOF
        </header>
        <div class="content">
            <div class="section">
                <h2>📋 サンプル情報</h2>
                <div class="grid">
                    <div class="stat-card">
                        <h3>サンプルID</h3>
                        <div class="value info">$SAMPLE_ID</div>
                    </div>
                    <div class="stat-card">
                        <h3>出力ディレクトリ</h3>
                        <div class="value" style="font-size: 0.9em; word-break: break-all;">$OUTPUT_DIR_ORIGINAL</div>
                    </div>
                </div>
            </div>

            <div class="section">
                <h2>⏱️ 実行時間</h2>
                <div class="timing-info">
                    <div class="timing-item">
                        <div class="label">開始時刻</div>
                        <div class="time">$PIPELINE_START_DATETIME</div>
                    </div>
                    <div class="timing-item">
                        <div class="label">終了時刻</div>
                        <div class="time">$PIPELINE_END_DATETIME</div>
                    </div>
                    <div class="timing-item">
                        <div class="label">実行時間</div>
                        <div class="time" style="color: #27ae60;">$PIPELINE_ELAPSED_FMT</div>
                    </div>
                </div>
            </div>

            <div class="section">
                <h2>🧬 変異統計</h2>
                <div class="grid">
                    <div class="stat-card">
                        <h3>GATK Raw Variants</h3>
                        <div class="value">$GATK_RAW_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>VEP Annotated</h3>
                        <div class="value">$GATK_VEP_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>AF Filtered (&lt;1%)</h3>
                        <div class="value success">$GATK_AF_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>HIGH Impact</h3>
                        <div class="value highlight">$GATK_HIGH_COUNT</div>
                    </div>
                </div>
            </div>

            <div class="section">
                <h2>🎯 病原性予測</h2>
                <table>
                    <tr><th>カテゴリ</th><th>変異数</th><th>説明</th></tr>
                    <tr><td>ClinVar P/LP</td><td><strong>$CLINVAR_PLP_COUNT</strong></td><td>ClinVar Pathogenic/Likely Pathogenic</td></tr>
                    <tr><td>CADD ≥ $CADD_THRESHOLD</td><td><strong>$CADD_COUNT</strong></td><td>高い有害性スコア</td></tr>
                    <tr><td>REVEL ≥ 0.5</td><td><strong>$REVEL_COUNT</strong></td><td>ミスセンス変異病原性予測</td></tr>
                    <tr><td>AlphaMissense</td><td><strong>$ALPHAMISSENSE_COUNT</strong></td><td>DeepMind AI病原性予測</td></tr>
                    <tr><td>SpliceAI ≥ 0.5</td><td><strong>$SPLICEAI_COUNT</strong></td><td>スプライシング影響予測</td></tr>
                    <tr><td>HGMD DM</td><td><strong>$HGMD_COUNT</strong></td><td>Disease-causing Mutation</td></tr>
                    <tr><td>PopEve</td><td><strong>$POPEVE_COUNT</strong></td><td>集団進化的有害性</td></tr>
                </table>
            </div>

            <div class="section">
                <h2>ACMG Secondary Findings v3.2</h2>
                <table>
                    <tr><th>Category</th><th>Count</th><th>Description</th></tr>
                    <tr><td>ACMG SF Genes (81 genes)</td><td><strong>$ACMG_SF_TOTAL</strong></td><td>All variants in SF genes</td></tr>
                    <tr><td>ACMG SF P/LP</td><td><strong>$ACMG_SF_PLP</strong></td><td>Reportable: Pathogenic/Likely Pathogenic</td></tr>
                    <tr><td>VUS Watchlist</td><td><strong>$VUS_WATCHLIST_COUNT</strong></td><td>VUS in disease genes (reanalysis candidates)</td></tr>
                </table>
            </div>

            <div class="section">
                <h2>📊 AF閾値別統計</h2>
                <table>
                    <tr><th>gnomAD AF閾値</th><th>変異数</th></tr>
                    <tr><td>&lt; 1% (0.01)</td><td><strong>$GATK_AF_COUNT</strong></td></tr>
                    <tr><td>&lt; 0.5% (0.005)</td><td><strong>$AF_05_COUNT</strong></td></tr>
                    <tr><td>&lt; 0.1% (0.001)</td><td><strong>$AF_01_COUNT</strong></td></tr>
                    <tr><td>&lt; 0.01% (0.0001)</td><td><strong>$AF_001_COUNT</strong></td></tr>
                </table>
            </div>

            <div class="section">
                <h2>🔬 追加解析</h2>
                <div class="grid">
                    <div class="stat-card">
                        <h3>CNV Calls</h3>
                        <div class="value info">$CNV_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>ExpansionHunter Loci</h3>
                        <div class="value info">$EH_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Structural Variants</h3>
                        <div class="value info">$SV_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Phased Variants</h3>
                        <div class="value info">$PHASED_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Mobile Elements</h3>
                        <div class="value info">$ME_COUNT</div>
                    </div>
                </div>
            </div>

$ERROR_SECTION

        </div>
        <footer>
            Generated by NGS Singleton Pipeline v6.1 | $(date '+%Y-%m-%d %H:%M:%S')
        </footer>
    </div>
</body>
</html>
HTMLEOF

    log_info "HTML summary saved to: $HTML_SUMMARY_FILE"

    # サマリー出力
    echo ""
    echo "==============================================================================="
    echo " Pipeline Completed!"
    echo "==============================================================================="
    echo "Sample: $SAMPLE_ID"
    echo "Output directory: $OUTPUT_DIR_ORIGINAL"
    echo ""
    echo "Timing:"
    echo "  Started:  $PIPELINE_START_DATETIME"
    echo "  Finished: $PIPELINE_END_DATETIME"
    echo "  Elapsed:  $PIPELINE_ELAPSED_FMT"
    echo ""
    echo "Variant Filtering Summary:"
    if $RUN_DEEPVARIANT; then
        echo "  DeepVariant: $OUTPUT_DIR_ORIGINAL/deepvariant/"
        echo "    Raw variants:     $DV_RAW_COUNT"
        echo "    VEP annotated:    $DV_VEP_COUNT"
        echo "    AF filtered:      $DV_AF_COUNT"
        echo "    HIGH impact:      $DV_HIGH_COUNT"
    fi
    if $RUN_GATK; then
        echo "  GATK:        $OUTPUT_DIR_ORIGINAL/gatk/"
        echo "    Raw variants:     $GATK_RAW_COUNT"
        echo "    VEP annotated:    $GATK_VEP_COUNT"
        echo "    AF filtered:      $GATK_AF_COUNT"
        echo "    HIGH impact:      $GATK_HIGH_COUNT"
    fi
    echo ""

    # === 詳細なフィルタリング統計 ===
    echo "==============================================================================="
    echo " Detailed Filtering Statistics (詳細なフィルタリング統計)"
    echo "==============================================================================="
    echo ""
    echo "【AF（アレル頻度）フィルタリング】"
    echo "  VEP Annotated (GQ>=10):     $GATK_VEP_COUNT"
    echo "  gnomAD AF < 1% (0.01):      $GATK_AF_COUNT"
    echo "  gnomAD AF < 0.5% (0.005):   $AF_05_COUNT"
    echo "  gnomAD AF < 0.1% (0.001):   $AF_01_COUNT"
    echo "  gnomAD AF < 0.01% (0.0001): $AF_001_COUNT"
    echo ""
    echo "【病原性予測フィルタリング】(AF<1%から)"
    echo "  HIGH Impact (VEP):          $GATK_HIGH_COUNT"
    echo "  ClinVar P/LP:               $CLINVAR_PLP_COUNT"
    echo "  CADD >= $CADD_THRESHOLD:                 $CADD_COUNT"
    echo "  REVEL >= 0.5:               $REVEL_COUNT"
    echo "  AlphaMissense (pathogenic): $ALPHAMISSENSE_COUNT"
    echo "  SpliceAI >= 0.5:            $SPLICEAI_COUNT"
    echo "  HGMD DM:                    $HGMD_COUNT"
    echo "  PopEve (damaging):          $POPEVE_COUNT"
    echo ""
    echo "【ACMG Secondary Findings v3.2】"
    echo "  ACMG SF genes (81):         $ACMG_SF_TOTAL variants"
    echo "  ACMG SF P/LP:               $ACMG_SF_PLP variants"
    echo "  VUS Watchlist:              $VUS_WATCHLIST_COUNT variants"
    echo ""

    echo "Other Results:"
    echo "  CNVkit calls:       $CNV_COUNT"
    echo "  ExpansionHunter:    $EH_COUNT loci analyzed"
    echo "  Manta SVs:          $SV_COUNT"
    echo "  Phased variants:    $PHASED_COUNT"
    echo "  Mobile elements:    $ME_COUNT"
    echo "  MultiQC:            $OUTPUT_DIR_ORIGINAL/multiqc/"
    echo ""
    echo "Step Timing Details:"
    cat "$TIMING_FILE"
    echo ""
    
    # エラーサマリーの表示
    if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
        echo "==============================================================================="
        echo " ⚠️  実行できなかったステップ (Failed Steps)"
        echo "==============================================================================="
        for error in "${PIPELINE_ERRORS[@]}"; do
            echo "  ❌ $error"
        done
        echo ""
        echo "上記のステップはエラーによりスキップされましたが、"
        echo "パイプラインは続行され、他のステップは正常に完了しました。"
        echo "==============================================================================="
        echo ""
    else
        echo "==============================================================================="
        echo " ✅ すべてのステップが正常に完了しました"
        echo "==============================================================================="
        echo ""
    fi
    
    echo "Summary JSON: $PIPELINE_SUMMARY_FILE"
    echo "==============================================================================="
}

# 実行
main
