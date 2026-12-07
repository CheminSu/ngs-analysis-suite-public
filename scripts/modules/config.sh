#!/bin/bash
#===============================================================================
# NGS Pipeline - Configuration Module
# 設定の読み込みと検証
#===============================================================================

# 設定ファイルのデフォルトパス
NGS_CONFIG_FILE="${NGS_CONFIG_FILE:-$HOME/.ngs_pipeline_config.sh}"

#===============================================================================
#                    デフォルト設定
#===============================================================================

# パス設定
export NGS_BASE_DIR="${NGS_BASE_DIR:-$HOME/NGS}"
export SCRIPTS_DIR="${SCRIPTS_DIR:-$NGS_BASE_DIR/scripts}"
export REFS_DIR="${REFS_DIR:-$NGS_BASE_DIR/refs}"
export RESULTS_DIR="${RESULTS_DIR:-$NGS_BASE_DIR/results}"

# リファレンスファイル
export REF="${REF:-$REFS_DIR/Homo_sapiens_assembly38.fasta}"
export KNOWN_SITES="${KNOWN_SITES:-$REFS_DIR/Homo_sapiens_assembly38.dbsnp138.vcf}"
export DBNSFP="${DBNSFP:-}"
export DBNSFP_GENE_FILE="${DBNSFP_GENE_FILE:-}"
export SPLICEAI_SNV="${SPLICEAI_SNV:-}"
export SPLICEAI_INDEL="${SPLICEAI_INDEL:-}"
export HGMD_VCF="${HGMD_VCF:-}"
export VEP_CACHE="${VEP_CACHE:-$HOME/.vep}"
export G2P_DATA="${G2P_DATA:-$HOME/.vep/G2P/G2P_Panels_All_fixed.csv}"

# Slivar
export SLIVAR_GNOMAD="${SLIVAR_GNOMAD:-}"
export SLIVAR_JS="${SLIVAR_JS:-}"

# コンテナ設定
export CONTAINER_RUNTIME="${CONTAINER_RUNTIME:-docker}"
export PB_IMAGE="${PB_IMAGE:-nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1}"
export GLNEXUS_IMAGE="${GLNEXUS_IMAGE:-ghcr.io/dnanexus-rnd/glnexus:v1.4.1}"
export DOCKER_MOUNT_PATHS_BASE="${DOCKER_MOUNT_PATHS_BASE:--v $HOME:$HOME -v /media:/media -v /tmp:/tmp}"

# Conda環境
export CONDA_ENV_QC="${CONDA_ENV_QC:-wes}"
export CONDA_ENV_VEP="${CONDA_ENV_VEP:-vep115}"
export CONDA_ENV_EXOMISER="${CONDA_ENV_EXOMISER:-exomiser}"
export CONDA_ENV_CNVKIT="${CONDA_ENV_CNVKIT:-CNVkit_env}"
export CONDA_ENV_SLIVAR="${CONDA_ENV_SLIVAR:-slivar_env}"
export CONDA_ENV_SV="${CONDA_ENV_SV:-sv_analysis}"
export CONDA_ENV_MEGANE="${CONDA_ENV_MEGANE:-megane}"

# ツールパス
export EXOMISER_DIR="${EXOMISER_DIR:-$HOME/tools/exomiser/exomiser-cli-14.0.2}"
export EXOMISER_JAR="${EXOMISER_JAR:-exomiser-cli-14.0.2.jar}"

# フィルタ閾値
export MIN_DP="${MIN_DP:-10}"
export GQ_STRICT="${GQ_STRICT:-20}"
export GQ_LOOSE="${GQ_LOOSE:-10}"
export AB_MIN="${AB_MIN:-0.25}"
export AB_MAX="${AB_MAX:-0.75}"
export AF_GNOMAD_MAX="${AF_GNOMAD_MAX:-0.01}"
export AF_NHOMALT_MAX="${AF_NHOMALT_MAX:-1}"
export SPLICEAI_THRESHOLD="${SPLICEAI_THRESHOLD:-0.5}"
export ALPHAMISSENSE_THRESHOLD="${ALPHAMISSENSE_THRESHOLD:-0.9}"

#===============================================================================
#                    ハードウェア検出
#===============================================================================

detect_hardware() {
    # CPU検出
    export TOTAL_CPUS=$(nproc)
    export USABLE_CPUS=$((TOTAL_CPUS * 85 / 100))
    [[ $USABLE_CPUS -lt 4 ]] && USABLE_CPUS=4

    # メモリ検出
    export TOTAL_RAM_GB=$(free -g | awk '/^Mem:/ {print $2}')

    # GPU検出
    export GPU_VRAM_MB=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "0")
    export GPU_COUNT=$(nvidia-smi -L 2>/dev/null | wc -l || echo "0")

    # スレッド数の自動設定
    export FASTQC_THREADS="${FASTQC_THREADS:-$((USABLE_CPUS * 2 / 3))}"
    export FASTP_THREADS="${FASTP_THREADS:-$((USABLE_CPUS / 2))}"
    export BGZIP_THREADS="${BGZIP_THREADS:-$((USABLE_CPUS / 2))}"
    export BCFTOOLS_THREADS="${BCFTOOLS_THREADS:-$((USABLE_CPUS / 3))}"
    export CNVKIT_THREADS="${CNVKIT_THREADS:-$((USABLE_CPUS / 2))}"

    # VEP fork数（メモリベース）
    if [[ -z "${VEP_FORK:-}" ]]; then
        if [[ $TOTAL_RAM_GB -ge 160 ]]; then
            export VEP_FORK=16
        elif [[ $TOTAL_RAM_GB -ge 128 ]]; then
            export VEP_FORK=12
        elif [[ $TOTAL_RAM_GB -ge 64 ]]; then
            export VEP_FORK=8
        else
            export VEP_FORK=4
        fi
    fi

    # GPU設定
    export NUM_GPUS="${NUM_GPUS:-1}"
    if [[ $GPU_VRAM_MB -ge 20000 ]]; then
        export GPU_LOW_MEMORY=false
        export BWA_NSTREAMS=2
    else
        export GPU_LOW_MEMORY=true
        export BWA_NSTREAMS=1
    fi
}

#===============================================================================
#                    設定の読み込み
#===============================================================================

load_config() {
    local config_file="${1:-$NGS_CONFIG_FILE}"

    if [[ -f "$config_file" ]]; then
        echo "[CONFIG] Loading configuration from: $config_file"
        source "$config_file"
        return 0
    else
        echo "[CONFIG] No configuration file found, using defaults"
        return 1
    fi
}

#===============================================================================
#                    設定の検証
#===============================================================================

validate_module_config() {
    local errors=0

    echo "[CONFIG] Validating configuration..."

    # 必須ファイルの確認
    if [[ ! -f "$REF" ]]; then
        echo "[ERROR] Reference genome not found: $REF"
        ((errors++))
    fi

    if [[ ! -d "$VEP_CACHE" ]]; then
        echo "[WARN] VEP cache not found: $VEP_CACHE"
    fi

    # Dockerの確認
    if [[ "$CONTAINER_RUNTIME" == "docker" ]]; then
        if ! command -v docker &>/dev/null; then
            echo "[ERROR] Docker not found in PATH"
            ((errors++))
        fi
    fi

    # GPU確認
    if [[ $GPU_COUNT -eq 0 ]]; then
        echo "[WARN] No GPU detected"
    fi

    if [[ $errors -gt 0 ]]; then
        echo "[CONFIG] Validation failed with $errors error(s)"
        return 1
    fi

    echo "[CONFIG] Validation passed"
    return 0
}

#===============================================================================
#                    設定の表示
#===============================================================================

print_config() {
    echo "==============================================================================="
    echo " NGS Pipeline Configuration"
    echo "==============================================================================="
    echo " Hardware:"
    echo "   CPUs: $TOTAL_CPUS cores (using $USABLE_CPUS)"
    echo "   RAM:  ${TOTAL_RAM_GB}GB"
    echo "   GPUs: $GPU_COUNT (VRAM: ${GPU_VRAM_MB}MB)"
    echo ""
    echo " Thread Allocation:"
    echo "   FastQC: $FASTQC_THREADS"
    echo "   fastp:  $FASTP_THREADS"
    echo "   VEP:    $VEP_FORK forks"
    echo "   bgzip:  $BGZIP_THREADS"
    echo ""
    echo " Paths:"
    echo "   Reference: $REF"
    echo "   VEP Cache: $VEP_CACHE"
    echo "==============================================================================="
}

# 自動初期化（既にメインスクリプトで検出済みの場合はスキップ）
if [[ -z "${TOTAL_CPUS:-}" ]]; then
    detect_hardware
fi
