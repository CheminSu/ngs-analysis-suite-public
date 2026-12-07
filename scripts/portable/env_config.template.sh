#!/bin/bash
#===============================================================================
# NGS Pipeline v4 - Environment Configuration Template
#===============================================================================
# このファイルをコピーして env_config.sh として保存し、
# 各環境に合わせて設定を変更してください。
#
# 使用方法:
#   1. cp env_config.template.sh env_config.sh
#   2. env_config.sh を編集して環境に合わせる
#   3. source env_config.sh でロード
#
# または:
#   ./setup.sh を実行して対話的に設定
#
#===============================================================================

#===============================================================================
#                           基本パス設定
#===============================================================================

# パイプラインのベースディレクトリ
export NGS_BASE_DIR="${NGS_BASE_DIR:-$HOME/NGS}"

# スクリプトディレクトリ
export NGS_SCRIPTS_DIR="${NGS_BASE_DIR}/scripts"

# 作業ディレクトリ
export NGS_WORK_DIR="${NGS_BASE_DIR}/work"

# 結果出力ディレクトリ（デフォルト）
export NGS_RESULTS_DIR="${NGS_BASE_DIR}/results"

# Configsディレクトリ
export NGS_CONFIGS_DIR="${NGS_BASE_DIR}/configs"

#===============================================================================
#                           リファレンスファイル
#===============================================================================

# リファレンスゲノム（hg38）
export REF_GENOME="${NGS_WORK_DIR}/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# Known sites for BQSR
export KNOWN_SITES="${NGS_WORK_DIR}/reference/Homo_sapiens_assembly38.dbsnp138.vcf"

# dbNSFP (VEP plugin)
export DBNSFP_DB="${DBNSFP_DB:-/data/extradrive2/NGS/reference/dbNSFP5.3.1a_grch38.gz}"

# SpliceAI scores
export SPLICEAI_SNV="${NGS_WORK_DIR}/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
export SPLICEAI_INDEL="${NGS_WORK_DIR}/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"

# HGMD (オプション - ライセンス必要)
export HGMD_VCF="${HGMD_VCF:-}"

# VEP Cache
export VEP_CACHE="${VEP_CACHE:-$HOME/.vep}"

# Slivar gnomAD
export SLIVAR_GNOMAD="${NGS_WORK_DIR}/slivar/gnomad.hg38.genomes.v3.zip"
export SLIVAR_JS="${NGS_WORK_DIR}/slivar/slivar-functions.js"

# コントロールBAM（CNVkit用）
export CTR_BAM_DIR="${CTR_BAM_DIR:-}"
export CTR_BAM_PATTERN="${CTR_BAM_PATTERN:-*.bam}"

#===============================================================================
#                           ツールパス
#===============================================================================

# Exomiser
export EXOMISER_DIR="${EXOMISER_DIR:-$HOME/tools/exomiser/exomiser-cli-14.0.2}"
export EXOMISER_JAR="${EXOMISER_JAR:-exomiser-cli-14.0.2.jar}"

#===============================================================================
#                           Conda環境名
#===============================================================================

export CONDA_ENV_QC="${CONDA_ENV_QC:-wes}"
export CONDA_ENV_VEP="${CONDA_ENV_VEP:-vep_clean}"
export CONDA_ENV_EXOMISER="${CONDA_ENV_EXOMISER:-exomiser}"
export CONDA_ENV_CNVKIT="${CONDA_ENV_CNVKIT:-cnvkit}"
export CONDA_ENV_SLIVAR="${CONDA_ENV_SLIVAR:-slivar_env}"

#===============================================================================
#                           Docker/Singularity設定
#===============================================================================

# コンテナランタイム: docker または singularity
export CONTAINER_RUNTIME="${CONTAINER_RUNTIME:-docker}"

# Parabricks
export PB_VERSION="${PB_VERSION:-4.6.0-1}"
export PB_IMAGE="${PB_IMAGE:-nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}}"

# GLnexus
export GLNEXUS_IMAGE="${GLNEXUS_IMAGE:-ghcr.io/dnanexus-rnd/glnexus:v1.4.1}"

# Dockerマウントパス（環境に合わせて変更）
export DOCKER_MOUNT_PATHS="${DOCKER_MOUNT_PATHS:--v $HOME:$HOME}"

# Singularity用イメージディレクトリ
export SINGULARITY_IMAGE_DIR="${SINGULARITY_IMAGE_DIR:-$HOME/singularity_images}"

#===============================================================================
#                           リソース設定
#===============================================================================

# 自動検出またはマニュアル設定

# CPU数（0=自動検出）
export NUM_CPUS="${NUM_CPUS:-0}"

# GPU数（0=GPUなし、-1=自動検出）
export NUM_GPUS="${NUM_GPUS:-1}"

# メモリ（GB、0=自動検出）
export MEMORY_GB="${MEMORY_GB:-0}"

# 自動検出関数
detect_resources() {
    # CPU
    if [[ "$NUM_CPUS" == "0" ]]; then
        NUM_CPUS=$(nproc 2>/dev/null || echo 4)
        export NUM_CPUS
    fi

    # Memory
    if [[ "$MEMORY_GB" == "0" ]]; then
        MEMORY_GB=$(free -g | awk '/^Mem:/{print $2}' 2>/dev/null || echo 16)
        export MEMORY_GB
    fi

    # GPU
    if [[ "$NUM_GPUS" == "-1" ]]; then
        if command -v nvidia-smi &>/dev/null; then
            NUM_GPUS=$(nvidia-smi -L 2>/dev/null | wc -l)
        else
            NUM_GPUS=0
        fi
        export NUM_GPUS
    fi
}

# リソースに基づくスレッド設定
set_thread_counts() {
    detect_resources

    # VEP Fork数（メモリに基づく）
    if [[ "$MEMORY_GB" -ge 64 ]]; then
        export VEP_FORK="${VEP_FORK:-4}"
    else
        export VEP_FORK="${VEP_FORK:-2}"
    fi

    # FastQC/fastp スレッド
    export FASTQC_THREADS="${FASTQC_THREADS:-$((NUM_CPUS / 2))}"
    export FASTP_THREADS="${FASTP_THREADS:-$((NUM_CPUS / 2))}"

    # CNVkit スレッド
    export CNVKIT_THREADS="${CNVKIT_THREADS:-$((NUM_CPUS / 4))}"

    # Parabricks GPU数
    if [[ "$NUM_GPUS" -gt 0 ]]; then
        export PB_NUM_GPUS="${PB_NUM_GPUS:-$NUM_GPUS}"
    else
        export PB_NUM_GPUS=0
    fi
}

#===============================================================================
#                           フィルタ閾値（デフォルト）
#===============================================================================

export MIN_DP="${MIN_DP:-10}"
export GQ_STRICT="${GQ_STRICT:-20}"
export GQ_LOOSE="${GQ_LOOSE:-10}"
export AB_MIN="${AB_MIN:-0.25}"
export AB_MAX="${AB_MAX:-0.75}"

export AF_GNOMAD_MAX="${AF_GNOMAD_MAX:-0.01}"
export AF_NHOMALT_MAX="${AF_NHOMALT_MAX:-1}"
export AF_REGENERON_MAX="${AF_REGENERON_MAX:-0.01}"

export SPLICEAI_THRESHOLD="${SPLICEAI_THRESHOLD:-0.7}"
export ALPHAMISSENSE_THRESHOLD="${ALPHAMISSENSE_THRESHOLD:-0.9}"

#===============================================================================
#                           Exomiser設定
#===============================================================================

export EXOMISER_FREQ_MAX="${EXOMISER_FREQ_MAX:-1.0}"
export EXOMISER_NUM_GENES="${EXOMISER_NUM_GENES:-50}"

#===============================================================================
#                           VEP dbNSFP フィールド
#===============================================================================

export VEP_DBNSFP_FIELDS="${VEP_DBNSFP_FIELDS:-REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,RegeneronME_ALL_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred}"

#===============================================================================
#                           クラスター/ジョブスケジューラ設定
#===============================================================================

# ジョブスケジューラ: none, slurm, pbs, sge
export JOB_SCHEDULER="${JOB_SCHEDULER:-none}"

# SLURM設定
export SLURM_PARTITION="${SLURM_PARTITION:-gpu}"
export SLURM_ACCOUNT="${SLURM_ACCOUNT:-}"
export SLURM_TIME="${SLURM_TIME:-24:00:00}"
export SLURM_MEM="${SLURM_MEM:-64G}"
export SLURM_GPUS="${SLURM_GPUS:-1}"

#===============================================================================
#                           初期化
#===============================================================================

# リソース自動検出を実行
set_thread_counts

# 設定の表示
show_config() {
    echo "==============================================================================="
    echo " NGS Pipeline v4 - Environment Configuration"
    echo "==============================================================================="
    echo ""
    echo "Base Directories:"
    echo "  NGS_BASE_DIR:     $NGS_BASE_DIR"
    echo "  NGS_SCRIPTS_DIR:  $NGS_SCRIPTS_DIR"
    echo "  NGS_RESULTS_DIR:  $NGS_RESULTS_DIR"
    echo ""
    echo "Reference Files:"
    echo "  REF_GENOME:       $REF_GENOME"
    echo "  VEP_CACHE:        $VEP_CACHE"
    echo "  DBNSFP_DB:        $DBNSFP_DB"
    echo ""
    echo "Resources:"
    echo "  CPUs:             $NUM_CPUS"
    echo "  GPUs:             $NUM_GPUS"
    echo "  Memory:           ${MEMORY_GB}GB"
    echo "  VEP Fork:         $VEP_FORK"
    echo ""
    echo "Container Runtime:  $CONTAINER_RUNTIME"
    echo "  Parabricks:       $PB_IMAGE"
    echo "  GLnexus:          $GLNEXUS_IMAGE"
    echo ""
    echo "Job Scheduler:      $JOB_SCHEDULER"
    echo "==============================================================================="
}

# 設定の検証
validate_config() {
    local errors=0

    echo "Validating configuration..."

    # リファレンスゲノム
    if [[ ! -f "$REF_GENOME" ]]; then
        echo "  [ERROR] Reference genome not found: $REF_GENOME"
        errors=$((errors + 1))
    else
        echo "  [OK] Reference genome"
    fi

    # VEP Cache
    if [[ ! -d "$VEP_CACHE" ]]; then
        echo "  [WARN] VEP cache not found: $VEP_CACHE"
    else
        echo "  [OK] VEP cache"
    fi

    # Docker/Singularity
    if [[ "$CONTAINER_RUNTIME" == "docker" ]]; then
        if ! command -v docker &>/dev/null; then
            echo "  [ERROR] Docker not found"
            errors=$((errors + 1))
        else
            echo "  [OK] Docker"
        fi
    elif [[ "$CONTAINER_RUNTIME" == "singularity" ]]; then
        if ! command -v singularity &>/dev/null; then
            echo "  [ERROR] Singularity not found"
            errors=$((errors + 1))
        else
            echo "  [OK] Singularity"
        fi
    fi

    # GPU
    if [[ "$NUM_GPUS" -gt 0 ]]; then
        if ! command -v nvidia-smi &>/dev/null; then
            echo "  [WARN] nvidia-smi not found, GPU may not be available"
        else
            echo "  [OK] NVIDIA GPU ($NUM_GPUS detected)"
        fi
    fi

    if [[ $errors -gt 0 ]]; then
        echo ""
        echo "Configuration has $errors error(s). Please fix before running pipeline."
        return 1
    else
        echo ""
        echo "Configuration validated successfully!"
        return 0
    fi
}

#===============================================================================
#                           エクスポート完了
#===============================================================================

echo "NGS Pipeline v4 environment loaded from: ${BASH_SOURCE[0]}"
