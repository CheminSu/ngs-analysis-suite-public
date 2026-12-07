#!/usr/bin/env bash
###############################################################################
# Pipeline Configuration
# Centralized configuration for complete pipeline
###############################################################################

# Basic settings
export SAMPLE="${SAMPLE:-sample}"
export NGS_ROOT="${NGS_ROOT:-/home/user/NGS}"
export RESULTS_DIR="${RESULTS_DIR:-${NGS_ROOT}/results}"

# Reference
export REF="${REF:-/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
export REF_ASSEMBLY="${REF_ASSEMBLY:-GRCh38}"

# Tool paths
export BWA="${BWA:-/home/user/miniconda3/envs/wes/bin/bwa-mem2}"
export SAMTOOLS="${SAMTOOLS:-/home/user/miniconda3/envs/wes/bin/samtools}"

# DeepVariant settings
export DEEPVARIANT_IMAGE="${DEEPVARIANT_IMAGE:-google/deepvariant:1.9.0-gpu}"
export DEEPVARIANT_MODEL_TYPE="${DEEPVARIANT_MODEL_TYPE:-WES}"
export DEEPVARIANT_MIN_SHARDS="${DEEPVARIANT_MIN_SHARDS:-8}"
export DEEPVARIANT_MAX_SHARDS="${DEEPVARIANT_MAX_SHARDS:-20}"

# Resource settings
export THREADS="${THREADS:-$(nproc)}"
export MAX_MEMORY_GB="${MAX_MEMORY_GB:-$(free -g | awk '/^Mem:/ {printf "%d", $2 * 0.8}')}"

# Retry settings
export MAX_RETRIES="${MAX_RETRIES:-3}"
export RETRY_DELAY="${RETRY_DELAY:-30}"

# Logging settings
export LOG_LEVEL="${LOG_LEVEL:-INFO}"  # DEBUG, INFO, WARN, ERROR
export LOG_DIR="${RESULTS_DIR}/logs"

# QC settings
export QC_DIR="${RESULTS_DIR}/qc"
export GENERATE_QC_REPORT="${GENERATE_QC_REPORT:-true}"

# Performance tracking
export TRACK_PERFORMANCE="${TRACK_PERFORMANCE:-true}"
export PERFORMANCE_DIR="${RESULTS_DIR}/performance"

# Function to validate configuration
validate_pipeline_config() {
    local errors=0

    # Check required directories
    if [ ! -d "$NGS_ROOT" ]; then
        echo "ERROR: NGS_ROOT directory not found: $NGS_ROOT" >&2
        errors=$((errors + 1))
    fi

    # Check reference file
    if [ ! -f "$REF" ]; then
        echo "ERROR: Reference genome not found: $REF" >&2
        errors=$((errors + 1))
    fi

    # Check required tools
    local required_tools=("docker" "samtools")
    for tool in "${required_tools[@]}"; do
        if ! command -v "$tool" &> /dev/null; then
            echo "ERROR: Required tool not found: $tool" >&2
            errors=$((errors + 1))
        fi
    done

    return $errors
}
# 後方互換: validate_config がまだ定義されていない場合のみエイリアス
if ! type validate_config &>/dev/null; then
    validate_config() { validate_pipeline_config "$@"; }
fi

# Function to print configuration summary
print_config_summary() {
    cat << EOF
Pipeline Configuration
======================
Sample:           $SAMPLE
NGS Root:         $NGS_ROOT
Results Dir:      $RESULTS_DIR
Reference:        $REF ($REF_ASSEMBLY)
Threads:          $THREADS
Max Memory:      ${MAX_MEMORY_GB}GB
DeepVariant:      $DEEPVARIANT_IMAGE ($DEEPVARIANT_MODEL_TYPE)
Max Retries:      $MAX_RETRIES
Retry Delay:      ${RETRY_DELAY}s
Log Level:        $LOG_LEVEL
EOF
}


























