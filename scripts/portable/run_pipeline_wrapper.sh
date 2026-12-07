#!/bin/bash
#===============================================================================
# NGS Pipeline v4 - Portable Wrapper Script
#===============================================================================
# 環境設定を読み込んでパイプラインを実行するラッパースクリプト
#
# 使用方法:
#   ./run_pipeline_wrapper.sh trio <config_file>
#   ./run_pipeline_wrapper.sh singleton <config_file>
#
# 環境設定ファイルの場所:
#   1. $NGS_ENV_CONFIG (環境変数)
#   2. ~/.ngs_pipeline_env.sh
#   3. ./env_config.sh
#   4. $NGS_BASE_DIR/scripts/portable/env_config.sh
#
#===============================================================================

set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# カラー出力
log_info()  { echo -e "\033[34m[INFO]\033[0m $1"; }
log_error() { echo -e "\033[31m[ERROR]\033[0m $1"; }
log_warn()  { echo -e "\033[33m[WARN]\033[0m $1"; }

#===============================================================================
# 環境設定読み込み
#===============================================================================

load_environment() {
    local env_file=""

    # 環境設定ファイルを探す
    if [[ -n "$NGS_ENV_CONFIG" && -f "$NGS_ENV_CONFIG" ]]; then
        env_file="$NGS_ENV_CONFIG"
    elif [[ -f "$HOME/.ngs_pipeline_env.sh" ]]; then
        env_file="$HOME/.ngs_pipeline_env.sh"
    elif [[ -f "$SCRIPT_DIR/env_config.sh" ]]; then
        env_file="$SCRIPT_DIR/env_config.sh"
    elif [[ -n "$NGS_BASE_DIR" && -f "$NGS_BASE_DIR/scripts/portable/env_config.sh" ]]; then
        env_file="$NGS_BASE_DIR/scripts/portable/env_config.sh"
    fi

    if [[ -n "$env_file" ]]; then
        log_info "Loading environment from: $env_file"
        source "$env_file"
    else
        log_warn "No environment config found, using defaults"
        # デフォルト値を設定
        export NGS_BASE_DIR="${NGS_BASE_DIR:-$HOME/NGS}"
        export NGS_SCRIPTS_DIR="${NGS_BASE_DIR}/scripts"
    fi

    # JSON設定ファイルからの読み込み（GUIから保存された場合）
    local json_config="$HOME/.ngs_pipeline_config.json"
    if [[ -f "$json_config" ]]; then
        log_info "Loading GUI settings from: $json_config"
        load_json_config "$json_config"
    fi
}

load_json_config() {
    local json_file="$1"

    # jqが利用可能な場合
    if command -v jq &>/dev/null; then
        export REF_GENOME=$(jq -r '.ref_genome // empty' "$json_file")
        export VEP_CACHE=$(jq -r '.vep_cache // empty' "$json_file")
        export DBNSFP_DB=$(jq -r '.dbnsfp_db // empty' "$json_file")
        export NUM_GPUS=$(jq -r '.num_gpus // 1' "$json_file")
        export VEP_FORK=$(jq -r '.vep_fork // 2' "$json_file")
        export CONTAINER_RUNTIME=$(jq -r '.container_runtime // "docker"' "$json_file")
        export PB_IMAGE=$(jq -r '.pb_image // empty' "$json_file")

        # Conda環境
        export CONDA_ENV_QC=$(jq -r '.conda_env_qc // "wes"' "$json_file")
        export CONDA_ENV_VEP=$(jq -r '.conda_env_vep // "vep_clean"' "$json_file")
        export CONDA_ENV_EXOMISER=$(jq -r '.conda_env_exomiser // "exomiser"' "$json_file")
        export CONDA_ENV_CNVKIT=$(jq -r '.conda_env_cnvkit // "cnvkit"' "$json_file")
        export CONDA_ENV_SLIVAR=$(jq -r '.conda_env_slivar // "slivar_env"' "$json_file")

        # ジョブスケジューラ
        export JOB_SCHEDULER=$(jq -r '.job_scheduler // "none"' "$json_file")
    else
        # Pythonで読み込み
        python3 << EOF
import json
import os

with open('$json_file') as f:
    config = json.load(f)

for key, val in config.items():
    if val:
        env_key = key.upper()
        print(f"export {env_key}='{val}'")
EOF
    fi
}

#===============================================================================
# 実行モード判定
#===============================================================================

MODE="${1:-}"
CONFIG_FILE="${2:-}"

if [[ -z "$MODE" || -z "$CONFIG_FILE" ]]; then
    echo "Usage: $0 <mode> <config_file>"
    echo ""
    echo "Modes:"
    echo "  trio       Run Trio Analysis Pipeline v4"
    echo "  singleton  Run Singleton Analysis Pipeline v4"
    echo ""
    echo "Examples:"
    echo "  $0 trio /path/to/trio_config.txt"
    echo "  $0 singleton /path/to/sample_config.txt"
    echo ""
    echo "Environment:"
    echo "  NGS_ENV_CONFIG   Path to environment config file"
    echo "  NGS_BASE_DIR     Base directory for NGS pipeline"
    echo ""
    exit 1
fi

if [[ ! -f "$CONFIG_FILE" ]]; then
    log_error "Config file not found: $CONFIG_FILE"
    exit 1
fi

#===============================================================================
# 環境読み込み
#===============================================================================

load_environment

#===============================================================================
# パイプラインスクリプト選択
#===============================================================================

case "$MODE" in
    trio)
        PIPELINE_SCRIPT="${NGS_SCRIPTS_DIR}/run_trio_pipeline_v4.sh"
        ;;
    singleton)
        PIPELINE_SCRIPT="${NGS_SCRIPTS_DIR}/run_singleton_pipeline_v4.sh"
        ;;
    *)
        log_error "Unknown mode: $MODE"
        exit 1
        ;;
esac

if [[ ! -f "$PIPELINE_SCRIPT" ]]; then
    log_error "Pipeline script not found: $PIPELINE_SCRIPT"
    exit 1
fi

#===============================================================================
# ジョブスケジューラ対応
#===============================================================================

run_with_scheduler() {
    local script="$1"
    local config="$2"

    case "${JOB_SCHEDULER:-none}" in
        slurm)
            log_info "Submitting to SLURM..."
            sbatch \
                --partition="${SLURM_PARTITION:-gpu}" \
                ${SLURM_ACCOUNT:+--account="$SLURM_ACCOUNT"} \
                --time="${SLURM_TIME:-24:00:00}" \
                --mem="${SLURM_MEM:-64G}" \
                --gpus="${SLURM_GPUS:-1}" \
                --job-name="ngs_${MODE}" \
                --output="${NGS_BASE_DIR}/logs/slurm_%j.out" \
                --error="${NGS_BASE_DIR}/logs/slurm_%j.err" \
                --wrap="bash $script $config"
            ;;

        pbs)
            log_info "Submitting to PBS..."
            qsub \
                -l nodes=1:ppn=${NUM_CPUS:-8}:gpus=${NUM_GPUS:-1} \
                -l walltime=${PBS_WALLTIME:-24:00:00} \
                -l mem=${PBS_MEM:-64gb} \
                -N "ngs_${MODE}" \
                -o "${NGS_BASE_DIR}/logs/" \
                -e "${NGS_BASE_DIR}/logs/" \
                << EOF
#!/bin/bash
cd \$PBS_O_WORKDIR
bash $script $config
EOF
            ;;

        sge)
            log_info "Submitting to SGE..."
            qsub \
                -pe parallel ${NUM_CPUS:-8} \
                -l h_rt=${SGE_TIME:-24:00:00} \
                -l h_vmem=${SGE_MEM:-8G} \
                -N "ngs_${MODE}" \
                -o "${NGS_BASE_DIR}/logs/" \
                -e "${NGS_BASE_DIR}/logs/" \
                << EOF
#!/bin/bash
bash $script $config
EOF
            ;;

        none|*)
            log_info "Running locally..."
            bash "$script" "$config"
            ;;
    esac
}

#===============================================================================
# 実行
#===============================================================================

echo "==============================================================================="
echo " NGS Pipeline v4 - Portable Wrapper"
echo "==============================================================================="
echo "Mode:          $MODE"
echo "Config:        $CONFIG_FILE"
echo "Script:        $PIPELINE_SCRIPT"
echo "Scheduler:     ${JOB_SCHEDULER:-none}"
echo "Container:     ${CONTAINER_RUNTIME:-docker}"
echo "GPUs:          ${NUM_GPUS:-1}"
echo "==============================================================================="

mkdir -p "${NGS_BASE_DIR}/logs"

run_with_scheduler "$PIPELINE_SCRIPT" "$CONFIG_FILE"
