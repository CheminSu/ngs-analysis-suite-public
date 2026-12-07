#!/usr/bin/env bash
###############################################################################
# Pipeline Utility Library
# Common functions for pipeline scripts (error handling, logging, performance)
#
# 注意: pipeline_common.sh と同時にsourceされる場合があるため、
#       全ての定義にガード条件を付与。pipeline_common.shが先にロードされている場合は
#       カラーコード・ログ関数の再定義をスキップする。
###############################################################################

# Color codes for output（readonly衝突防止ガード）
if [[ -z "${COLOR_RED:-}" ]]; then
    readonly COLOR_RED='\033[0;31m'
    readonly COLOR_GREEN='\033[0;32m'
    readonly COLOR_YELLOW='\033[1;33m'
    readonly COLOR_BLUE='\033[0;34m'
    readonly COLOR_RESET='\033[0m'
fi

# Log levels（readonly衝突防止ガード）
if [[ -z "${LOG_DEBUG+x}" ]]; then
    readonly LOG_DEBUG=0
    readonly LOG_INFO=1
    readonly LOG_WARN=2
    readonly LOG_ERROR=3
fi

# Current log level (can be overridden)
LOG_LEVEL_CURRENT=${LOG_LEVEL_CURRENT:-${LOG_INFO}}

# Current step tracking
CURRENT_STEP="${CURRENT_STEP:-unknown}"

###############################################################################
# Logging functions（pipeline_common.shのlog関数が存在する場合はスキップ）
###############################################################################

if ! declare -f log_info | grep -q '_log_to_gui' 2>/dev/null; then
    # pipeline_common.shのGUI対応版が未ロードの場合のみ定義

log_debug() {
    if [ ${LOG_LEVEL_CURRENT} -le ${LOG_DEBUG} ]; then
        echo -e "${COLOR_BLUE}[DEBUG]${COLOR_RESET} $*" >&2
        log_structured "DEBUG" "$CURRENT_STEP" "$*"
    fi
}

log_info() {
    if [ ${LOG_LEVEL_CURRENT} -le ${LOG_INFO} ]; then
        echo -e "${COLOR_GREEN}[INFO]${COLOR_RESET} $*" >&2
        log_structured "INFO" "$CURRENT_STEP" "$*"
    fi
}

log_warn() {
    if [ ${LOG_LEVEL_CURRENT} -le ${LOG_WARN} ]; then
        echo -e "${COLOR_YELLOW}[WARN]${COLOR_RESET} $*" >&2
        log_structured "WARN" "$CURRENT_STEP" "$*"
    fi
}

log_error() {
    if [ ${LOG_LEVEL_CURRENT} -le ${LOG_ERROR} ]; then
        echo -e "${COLOR_RED}[ERROR]${COLOR_RESET} $*" >&2
        log_structured "ERROR" "$CURRENT_STEP" "$*"
    fi
}

log_section() {
    echo "" >&2
    echo "==========================================" >&2
    echo "$*" >&2
    echo "==========================================" >&2
    log_structured "INFO" "$CURRENT_STEP" "SECTION: $*"
}

fi  # end of log function guard

# Structured logging (JSON format)
log_structured() {
    local level="$1"
    local step="$2"
    local message="$3"
    local timestamp=$(date -Iseconds)
    local sample="${SAMPLE:-unknown}"
    
    # JSON形式のログ（オプション）
    if [ -n "${JSON_LOG:-}" ] && [ -d "$(dirname "$JSON_LOG")" ]; then
        echo "{\"timestamp\":\"$timestamp\",\"level\":\"$level\",\"step\":\"$step\",\"message\":\"$message\",\"sample\":\"$sample\"}" >> "$JSON_LOG"
    fi
    
    # 人間可読ログ（常に記録）
    if [ -n "${LOG_FILE:-}" ]; then
        echo "[$timestamp] [$level] [$step] $message" >> "$LOG_FILE"
    fi
}

###############################################################################
# Error handling and retry
###############################################################################

# Run command with retry
run_with_retry() {
    local max_attempts="${MAX_RETRIES:-3}"
    local delay="${RETRY_DELAY:-30}"
    local attempt=1

    local exit_code=0
    while [ $attempt -le $max_attempts ]; do
        log_info "Attempt $attempt/$max_attempts: $*"

        "$@" && { log_info "Command succeeded on attempt $attempt"; return 0; }
        exit_code=$?

        if [ $attempt -lt $max_attempts ]; then
            log_warn "Attempt $attempt failed with exit code $exit_code. Retrying in ${delay}s..."
            sleep $delay
            attempt=$((attempt + 1))
        else
            log_error "Command failed after $max_attempts attempts: $*"
            return $exit_code
        fi
    done
}

# 二重クリーンアップ防止フラグ
_CLEANUP_IN_PROGRESS=false

# 内部クリーンアップ処理
_do_cleanup() {
    local exit_code=${1:-1}

    # 二重実行を防止
    if $_CLEANUP_IN_PROGRESS; then
        return
    fi
    _CLEANUP_IN_PROGRESS=true

    # trapを解除して再帰を防止
    trap - ERR EXIT INT TERM

    if [ $exit_code -ne 0 ]; then
        log_error "Pipeline failed at step: ${CURRENT_STEP}"
        log_error "Exit code: $exit_code"

        # エラーレポート生成
        if [ -n "${RESULTS_DIR:-}" ] && [ -n "${SAMPLE:-}" ]; then
            local error_report="${RESULTS_DIR}/logs/${SAMPLE}_error_report_$(date +%Y%m%d_%H%M%S).txt"
            {
                echo "Pipeline Error Report"
                echo "===================="
                echo "Sample: ${SAMPLE}"
                echo "Failed Step: ${CURRENT_STEP}"
                echo "Exit Code: $exit_code"
                echo "Timestamp: $(date -Iseconds)"
                echo ""
                echo "Last 50 lines of log:"
                echo "--------------------"
                tail -50 "${LOG_FILE:-/dev/null}" 2>/dev/null || echo "Log file not available"
            } > "$error_report"
            log_info "Error report saved: $error_report"
        fi
    fi

    exit $exit_code
}

# 正常終了時のクリーンアップ (EXIT trap)
cleanup_on_exit() {
    local exit_code=$?
    # 正常終了（exit_code=0）の場合はクリーンアップ不要
    if [[ $exit_code -eq 0 ]]; then
        return 0
    fi
    _do_cleanup $exit_code
}

# シグナル受信時のクリーンアップ (INT/TERM trap)
cleanup_on_signal() {
    _do_cleanup 130
}

# エラー時のクリーンアップ (ERR trap)
cleanup_on_error() {
    local exit_code=$?
    _do_cleanup $exit_code
}

# Setup error trap
setup_error_trap() {
    trap cleanup_on_exit EXIT
    trap cleanup_on_signal INT TERM
    trap cleanup_on_error ERR
}

###############################################################################
# Performance tracking
###############################################################################

# Track performance metrics
track_performance() {
    local step="$1"
    local start_time="$2"
    local end_time=$(date +%s)
    local elapsed=$((end_time - start_time))
    
    # リソース使用量取得（可能な場合）
    local cpu_usage="N/A"
    local mem_usage="N/A"
    local disk_usage="N/A"
    
    if command -v top &> /dev/null; then
        cpu_usage=$(top -bn1 | grep "Cpu(s)" | awk '{print $2}' | sed 's/%us,//' 2>/dev/null || echo "N/A")
    fi
    
    if command -v free &> /dev/null; then
        mem_usage=$(free | grep Mem | awk '{printf "%.2f", $3/$2 * 100.0}' 2>/dev/null || echo "N/A")
    fi
    
    if command -v df &> /dev/null && [ -n "${RESULTS_DIR:-}" ]; then
        disk_usage=$(df -h "${RESULTS_DIR}" | tail -1 | awk '{print $5}' | sed 's/%//' 2>/dev/null || echo "N/A")
    fi
    
    # パフォーマンスメトリクス記録
    if [ -n "${RESULTS_DIR:-}" ] && [ -n "${SAMPLE:-}" ]; then
        local perf_dir="${RESULTS_DIR}/performance"
        mkdir -p "$perf_dir"
        
        local perf_file="${perf_dir}/${SAMPLE}_${step}_performance.json"
        cat > "$perf_file" << EOF
{
  "step": "$step",
  "sample": "${SAMPLE:-unknown}",
  "elapsed_seconds": $elapsed,
  "elapsed_formatted": "$(format_time $elapsed)",
  "cpu_usage_percent": "$cpu_usage",
  "memory_usage_percent": "$mem_usage",
  "disk_usage_percent": "$disk_usage",
  "start_time": "$(date -d "@$start_time" -Iseconds 2>/dev/null || echo "N/A")",
  "end_time": "$(date -Iseconds)",
  "timestamp": "$(date -Iseconds)"
}
EOF
        log_info "Performance metrics saved: $perf_file"
    fi
    
    log_info "Step '$step' completed in $(format_time $elapsed)"
}

# Format time
format_time() {
    local elapsed=$1
    local hours=$((elapsed / 3600))
    local minutes=$(((elapsed % 3600) / 60))
    local seconds=$((elapsed % 60))
    
    if [ $hours -gt 0 ]; then
        echo "${hours}h ${minutes}m ${seconds}s"
    elif [ $minutes -gt 0 ]; then
        echo "${minutes}m ${seconds}s"
    else
        echo "${seconds}s"
    fi
}

# Start performance tracking
start_performance_tracking() {
    echo $(date +%s)
}

###############################################################################
# QC metrics collection
###############################################################################

# Collect QC metrics for a step
collect_qc_metrics() {
    local step="$1"
    local qc_dir="${RESULTS_DIR}/qc"
    mkdir -p "$qc_dir"
    
    case "$step" in
        "bam")
            collect_bam_qc_metrics "$qc_dir"
            ;;
        "deepvariant")
            collect_deepvariant_qc_metrics "$qc_dir"
            ;;
        "vep")
            collect_vep_qc_metrics "$qc_dir"
            ;;
        *)
            log_warn "QC metrics collection not implemented for step: $step"
            ;;
    esac
}

# Collect BAM QC metrics
collect_bam_qc_metrics() {
    local qc_dir="$1"
    local bam_file="${RESULTS_DIR}/bam/${SAMPLE}.sorted.bam"
    local metrics_file="${qc_dir}/${SAMPLE}_bam_metrics.json"
    
    if [ ! -f "$bam_file" ]; then
        log_warn "BAM file not found for QC: $bam_file"
        return 1
    fi
    
    log_info "Collecting BAM QC metrics..."
    
    # Basic statistics
    local total_reads=$(samtools view -c "$bam_file" 2>/dev/null || echo "0")
    local mapped_reads=$(samtools view -F 0x4 -c "$bam_file" 2>/dev/null || echo "0")
    local mapping_rate="0"
    
    if [ "$total_reads" -gt 0 ]; then
        mapping_rate=$(echo "scale=2; $mapped_reads * 100 / $total_reads" | bc 2>/dev/null || echo "0")
    fi
    
    # Mean coverage (if available)
    local mean_coverage="N/A"
    if command -v samtools &> /dev/null; then
        mean_coverage=$(samtools depth "$bam_file" 2>/dev/null | awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print "N/A"}' || echo "N/A")
    fi
    
    cat > "$metrics_file" << EOF
{
  "step": "bam",
  "sample": "${SAMPLE:-unknown}",
  "total_reads": $total_reads,
  "mapped_reads": $mapped_reads,
  "mapping_rate": $mapping_rate,
  "mean_coverage": "$mean_coverage",
  "timestamp": "$(date -Iseconds)"
}
EOF
    
    log_info "BAM QC metrics saved: $metrics_file"
}

# Collect DeepVariant QC metrics
collect_deepvariant_qc_metrics() {
    local qc_dir="$1"
    local vcf_file="${RESULTS_DIR}/vcf/${SAMPLE}.deepvariant.vcf.gz"
    local metrics_file="${qc_dir}/${SAMPLE}_deepvariant_metrics.json"
    
    if [ ! -f "$vcf_file" ]; then
        log_warn "VCF file not found for QC: $vcf_file"
        return 1
    fi
    
    log_info "Collecting DeepVariant QC metrics..."
    
    # Basic statistics
    local total_variants=0
    local snps=0
    local indels=0
    
    if command -v bcftools &> /dev/null; then
        total_variants=$(bcftools view -H "$vcf_file" 2>/dev/null | wc -l || echo "0")
        snps=$(bcftools view -v snps "$vcf_file" 2>/dev/null | grep -v "^#" | wc -l || echo "0")
        indels=$(bcftools view -v indels "$vcf_file" 2>/dev/null | grep -v "^#" | wc -l || echo "0")
    fi
    
    cat > "$metrics_file" << EOF
{
  "step": "deepvariant",
  "sample": "${SAMPLE:-unknown}",
  "total_variants": $total_variants,
  "snps": $snps,
  "indels": $indels,
  "timestamp": "$(date -Iseconds)"
}
EOF
    
    log_info "DeepVariant QC metrics saved: $metrics_file"
}

# Collect VEP QC metrics
collect_vep_qc_metrics() {
    local qc_dir="$1"
    local metrics_file="${qc_dir}/${SAMPLE}_vep_metrics.json"
    
    # VEP出力ファイルを探す
    local vep_output=""
    if [ -f "${RESULTS_DIR}/annotation/${SAMPLE}_vep_clinical.vcf.gz" ]; then
        vep_output="${RESULTS_DIR}/annotation/${SAMPLE}_vep_clinical.vcf.gz"
    elif [ -f "${RESULTS_DIR}/annotation/${SAMPLE}_vep_research.vcf.gz" ]; then
        vep_output="${RESULTS_DIR}/annotation/${SAMPLE}_vep_research.vcf.gz"
    fi
    
    if [ -z "$vep_output" ] || [ ! -f "$vep_output" ]; then
        log_warn "VEP output file not found for QC"
        return 1
    fi
    
    log_info "Collecting VEP QC metrics..."
    
    # Basic statistics
    local total_variants=0
    if command -v bcftools &> /dev/null; then
        total_variants=$(bcftools view -H "$vep_output" 2>/dev/null | wc -l || echo "0")
    fi
    
    cat > "$metrics_file" << EOF
{
  "step": "vep",
  "sample": "${SAMPLE:-unknown}",
  "total_variants": $total_variants,
  "timestamp": "$(date -Iseconds)"
}
EOF
    
    log_info "VEP QC metrics saved: $metrics_file"
}

###############################################################################
# Environment recording
###############################################################################

# Record environment and tool versions
record_environment() {
    local env_dir="${RESULTS_DIR}/environment"
    mkdir -p "$env_dir"
    
    local env_file="${env_dir}/${SAMPLE}_environment.json"
    
    log_info "Recording environment information..."
    
    # システム情報
    local os_info=$(uname -a 2>/dev/null || echo "N/A")
    local cpu_info="N/A"
    local mem_total=0
    
    if command -v lscpu &> /dev/null; then
        cpu_info=$(lscpu | grep "Model name" | cut -d: -f2 | xargs 2>/dev/null || echo "N/A")
    fi
    
    if command -v free &> /dev/null; then
        mem_total=$(free -g | grep Mem | awk '{print $2}' 2>/dev/null || echo "0")
    fi
    
    # ツールバージョン
    local deepvariant_version="N/A"
    local vep_version="N/A"
    local samtools_version="N/A"
    local bwa_version="N/A"
    
    # DeepVariant version (キャッシュ済みイメージのみ確認、未キャッシュ時はダウンロードしない)
    if command -v docker &> /dev/null; then
        local dv_image="${DEEPVARIANT_IMAGE:-google/deepvariant:1.9.0-gpu}"
        if docker image inspect "$dv_image" &>/dev/null; then
            deepvariant_version=$(docker run --rm "$dv_image" /opt/deepvariant/bin/run_deepvariant --version 2>&1 | head -1 || echo "N/A")
        else
            deepvariant_version="$dv_image (not cached)"
        fi
    fi
    
    # VEP version
    if command -v vep &> /dev/null; then
        vep_version=$(vep --version 2>&1 | head -1 || echo "N/A")
    fi
    
    # samtools version
    if command -v samtools &> /dev/null; then
        samtools_version=$(samtools --version | head -1 || echo "N/A")
    fi
    
    # BWA version
    if command -v bwa-mem2 &> /dev/null; then
        bwa_version=$(bwa-mem2 version 2>&1 | head -1 || echo "N/A")
    fi
    
    cat > "$env_file" << EOF
{
  "sample": "${SAMPLE:-unknown}",
  "pipeline_version": "1.0.0",
  "execution_date": "$(date -Iseconds)",
  "system": {
    "os": "$os_info",
    "cpu": "$cpu_info",
    "memory_gb": $mem_total,
    "cpu_cores": $(nproc 2>/dev/null || echo "N/A")
  },
  "tools": {
    "deepvariant": "$deepvariant_version",
    "vep": "$vep_version",
    "samtools": "$samtools_version",
    "bwa_mem2": "$bwa_version"
  },
  "reference": {
    "assembly": "${REF_ASSEMBLY:-GRCh38}",
    "file": "${REF:-N/A}"
  }
}
EOF
    
    log_info "Environment information saved: $env_file"
}

###############################################################################
# File validation
###############################################################################

# Check if file exists
check_file_exists() {
    local file="$1"
    local description="${2:-File}"
    
    if [ ! -f "$file" ]; then
        log_error "$description not found: $file"
        return 1
    fi
    log_debug "$description found: $file"
    return 0
}

# Validate BAM file
validate_bam() {
    local bam_file="$1"
    
    if [ ! -f "$bam_file" ]; then
        log_error "BAM file not found: $bam_file"
        return 1
    fi
    
    # BAM integrity check
    if command -v samtools &> /dev/null; then
        if ! samtools quickcheck "$bam_file" 2>/dev/null; then
            log_error "BAM file is corrupted: $bam_file"
            return 1
        fi
    fi
    
    # Index check
    if [ ! -f "${bam_file}.bai" ] && [ ! -f "${bam_file%.bam}.bai" ]; then
        log_warn "BAM index not found. Creating index..."
        samtools index "$bam_file" || {
            log_error "Failed to create BAM index"
            return 1
        }
    fi
    
    return 0
}

# Validate VCF file
validate_vcf() {
    local vcf_file="$1"
    
    if [ ! -f "$vcf_file" ]; then
        log_error "VCF file not found: $vcf_file"
        return 1
    fi
    
    # VCF integrity check
    if command -v bcftools &> /dev/null; then
        if ! bcftools view "$vcf_file" > /dev/null 2>&1; then
            log_error "VCF file is corrupted: $vcf_file"
            return 1
        fi
    fi
    
    return 0
}

###############################################################################
# Step tracking
###############################################################################

# Set current step
set_step() {
    CURRENT_STEP="$1"
    log_info "Starting step: $CURRENT_STEP"
}

###############################################################################
# Initialization
###############################################################################

# Initialize pipeline utilities
init_pipeline_utils() {
    # Setup logging
    if [ -n "${RESULTS_DIR:-}" ] && [ -n "${SAMPLE:-}" ]; then
        mkdir -p "${RESULTS_DIR}/logs"
        LOG_FILE="${RESULTS_DIR}/logs/pipeline_${SAMPLE}_$(date +%Y%m%d_%H%M%S).log"
        JSON_LOG="${RESULTS_DIR}/logs/pipeline_${SAMPLE}_$(date +%Y%m%d_%H%M%S).jsonl"
        
        log_info "Log file: $LOG_FILE"
    fi
    
    # Setup error trap
    setup_error_trap
    
    # Record environment
    record_environment
    
    log_info "Pipeline utilities initialized"
}


























