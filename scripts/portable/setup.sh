#!/bin/bash
#===============================================================================
# NGS Pipeline v4 - Setup Script
#===============================================================================
# 新しい環境でパイプラインをセットアップするためのスクリプト
#
# 使用方法:
#   ./setup.sh                    # 対話的セットアップ
#   ./setup.sh --auto             # 自動セットアップ（デフォルト値）
#   ./setup.sh --check            # 依存関係チェックのみ
#   ./setup.sh --download-refs    # リファレンスデータダウンロード
#
#===============================================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$(dirname "$SCRIPT_DIR")"

# カラー出力
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

log_info()  { echo -e "${BLUE}[INFO]${NC} $1"; }
log_ok()    { echo -e "${GREEN}[OK]${NC} $1"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC} $1"; }
log_error() { echo -e "${RED}[ERROR]${NC} $1"; }

#===============================================================================
# 依存関係チェック
#===============================================================================

check_dependencies() {
    echo ""
    echo "==============================================================================="
    echo " Checking Dependencies"
    echo "==============================================================================="
    echo ""

    local missing=0

    # 基本ツール
    echo "Basic tools:"
    for cmd in python3 bash bc gzip bgzip tabix; do
        if command -v $cmd &>/dev/null; then
            log_ok "$cmd: $(command -v $cmd)"
        else
            log_error "$cmd: NOT FOUND"
            missing=$((missing + 1))
        fi
    done

    echo ""
    echo "Bioinformatics tools:"

    # bcftools
    if command -v bcftools &>/dev/null; then
        log_ok "bcftools: $(bcftools --version | head -1)"
    else
        log_warn "bcftools: Not found (can be installed via conda)"
    fi

    # samtools
    if command -v samtools &>/dev/null; then
        log_ok "samtools: $(samtools --version | head -1)"
    else
        log_warn "samtools: Not found (can be installed via conda)"
    fi

    echo ""
    echo "Container runtime:"

    # Docker
    if command -v docker &>/dev/null; then
        log_ok "Docker: $(docker --version)"
    else
        log_warn "Docker: Not found"
    fi

    # Singularity
    if command -v singularity &>/dev/null; then
        log_ok "Singularity: $(singularity --version)"
    else
        log_warn "Singularity: Not found"
    fi

    echo ""
    echo "GPU support:"

    # NVIDIA
    if command -v nvidia-smi &>/dev/null; then
        local gpu_count=$(nvidia-smi -L 2>/dev/null | wc -l)
        log_ok "NVIDIA GPU: $gpu_count GPU(s) detected"
        nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null | head -2
    else
        log_warn "NVIDIA GPU: Not detected (nvidia-smi not found)"
    fi

    echo ""
    echo "Conda environments:"

    # Conda
    if command -v conda &>/dev/null; then
        log_ok "Conda: $(conda --version)"
        echo "  Available environments:"
        conda env list | grep -v "^#" | head -10
    else
        log_warn "Conda: Not found"
    fi

    echo ""
    echo "Python packages:"

    # PyQt5
    if python3 -c "from PyQt5.QtWidgets import QApplication" 2>/dev/null; then
        log_ok "PyQt5: Installed"
    else
        log_warn "PyQt5: Not found (pip install PyQt5)"
    fi

    echo ""

    if [[ $missing -gt 0 ]]; then
        log_error "$missing required tool(s) missing"
        return 1
    else
        log_ok "All required dependencies found"
        return 0
    fi
}

#===============================================================================
# システム情報表示
#===============================================================================

show_system_info() {
    echo ""
    echo "==============================================================================="
    echo " System Information"
    echo "==============================================================================="
    echo ""
    echo "OS:       $(uname -s) $(uname -r)"
    echo "Hostname: $(hostname)"
    echo "User:     $(whoami)"
    echo ""
    echo "CPU:      $(nproc) cores"
    echo "Memory:   $(free -h | awk '/^Mem:/{print $2}') total"
    echo "Disk:     $(df -h . | awk 'NR==2{print $4}') available"
    echo ""

    if command -v nvidia-smi &>/dev/null; then
        echo "GPU:"
        nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader 2>/dev/null
    fi
    echo ""
}

#===============================================================================
# 対話的設定
#===============================================================================

interactive_setup() {
    echo ""
    echo "==============================================================================="
    echo " NGS Pipeline v4 - Interactive Setup"
    echo "==============================================================================="
    echo ""

    # ベースディレクトリ
    read -p "Enter base directory for NGS pipeline [$HOME/NGS]: " ngs_base
    NGS_BASE_DIR="${ngs_base:-$HOME/NGS}"

    # リファレンスディレクトリ
    read -p "Enter reference genome directory [$NGS_BASE_DIR/work/reference]: " ref_dir
    REF_DIR="${ref_dir:-$NGS_BASE_DIR/work/reference}"

    # VEP Cache
    read -p "Enter VEP cache directory [$HOME/.vep]: " vep_cache
    VEP_CACHE="${vep_cache:-$HOME/.vep}"

    # GPU
    if command -v nvidia-smi &>/dev/null; then
        local detected_gpus=$(nvidia-smi -L 2>/dev/null | wc -l)
        read -p "Number of GPUs to use [$detected_gpus]: " num_gpus
        NUM_GPUS="${num_gpus:-$detected_gpus}"
    else
        NUM_GPUS=0
        log_warn "No GPU detected"
    fi

    # コンテナランタイム
    echo ""
    echo "Container runtime options:"
    echo "  1) Docker"
    echo "  2) Singularity"
    echo "  3) None (use local tools)"
    read -p "Select container runtime [1]: " container_choice
    case "$container_choice" in
        2) CONTAINER_RUNTIME="singularity" ;;
        3) CONTAINER_RUNTIME="none" ;;
        *) CONTAINER_RUNTIME="docker" ;;
    esac

    # ジョブスケジューラ
    echo ""
    echo "Job scheduler options:"
    echo "  1) None (run locally)"
    echo "  2) SLURM"
    echo "  3) PBS/Torque"
    echo "  4) SGE"
    read -p "Select job scheduler [1]: " scheduler_choice
    case "$scheduler_choice" in
        2) JOB_SCHEDULER="slurm" ;;
        3) JOB_SCHEDULER="pbs" ;;
        4) JOB_SCHEDULER="sge" ;;
        *) JOB_SCHEDULER="none" ;;
    esac

    # SLURM設定
    if [[ "$JOB_SCHEDULER" == "slurm" ]]; then
        read -p "SLURM partition [gpu]: " slurm_partition
        SLURM_PARTITION="${slurm_partition:-gpu}"

        read -p "SLURM account (leave empty if none): " slurm_account
        SLURM_ACCOUNT="$slurm_account"
    fi

    # 設定ファイル生成
    generate_config_file

    echo ""
    log_ok "Configuration saved to: $NGS_BASE_DIR/scripts/portable/env_config.sh"
}

#===============================================================================
# 設定ファイル生成
#===============================================================================

generate_config_file() {
    local config_file="$NGS_BASE_DIR/scripts/portable/env_config.sh"
    mkdir -p "$(dirname "$config_file")"

    cat > "$config_file" << EOF
#!/bin/bash
#===============================================================================
# NGS Pipeline v4 - Environment Configuration
# Generated: $(date)
# Host: $(hostname)
#===============================================================================

# Base directories
export NGS_BASE_DIR="$NGS_BASE_DIR"
export NGS_SCRIPTS_DIR="\${NGS_BASE_DIR}/scripts"
export NGS_WORK_DIR="\${NGS_BASE_DIR}/work"
export NGS_RESULTS_DIR="\${NGS_BASE_DIR}/results"

# Reference files
export REF_GENOME="$REF_DIR/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
export VEP_CACHE="$VEP_CACHE"
export DBNSFP_DB="${DBNSFP_DB:-}"
export SPLICEAI_SNV="\${NGS_WORK_DIR}/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
export SPLICEAI_INDEL="\${NGS_WORK_DIR}/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"

# Resources
export NUM_GPUS="$NUM_GPUS"
export NUM_CPUS="$(nproc)"
export MEMORY_GB="$(free -g | awk '/^Mem:/{print $2}')"

# Container runtime
export CONTAINER_RUNTIME="$CONTAINER_RUNTIME"
export PB_VERSION="4.6.0-1"
export PB_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:\${PB_VERSION}"
export GLNEXUS_IMAGE="ghcr.io/dnanexus-rnd/glnexus:v1.4.1"
export DOCKER_MOUNT_PATHS="-v \$HOME:\$HOME"

# Job scheduler
export JOB_SCHEDULER="$JOB_SCHEDULER"
EOF

    if [[ "$JOB_SCHEDULER" == "slurm" ]]; then
        cat >> "$config_file" << EOF
export SLURM_PARTITION="$SLURM_PARTITION"
export SLURM_ACCOUNT="$SLURM_ACCOUNT"
export SLURM_TIME="24:00:00"
export SLURM_MEM="64G"
export SLURM_GPUS="$NUM_GPUS"
EOF
    fi

    cat >> "$config_file" << 'EOF'

# Thread counts (auto-calculated)
export VEP_FORK=$((MEMORY_GB >= 64 ? 4 : 2))
export FASTQC_THREADS=$((NUM_CPUS / 2))
export FASTP_THREADS=$((NUM_CPUS / 2))
export CNVKIT_THREADS=$((NUM_CPUS / 4))

# Filter thresholds
export MIN_DP=10
export GQ_STRICT=20
export GQ_LOOSE=10
export AF_GNOMAD_MAX=0.01

# Conda environments (adjust names if different)
export CONDA_ENV_QC="wes"
export CONDA_ENV_VEP="vep_clean"
export CONDA_ENV_EXOMISER="exomiser"
export CONDA_ENV_CNVKIT="cnvkit"
export CONDA_ENV_SLIVAR="slivar_env"

# Source the template for additional functions
TEMPLATE_FILE="$(dirname "${BASH_SOURCE[0]}")/env_config.template.sh"
if [[ -f "$TEMPLATE_FILE" ]]; then
    # Import helper functions
    source <(grep -A100 "^show_config()" "$TEMPLATE_FILE")
    source <(grep -A100 "^validate_config()" "$TEMPLATE_FILE")
fi

echo "NGS Pipeline v4 environment loaded"
EOF

    chmod +x "$config_file"
}

#===============================================================================
# ディレクトリ構造作成
#===============================================================================

create_directory_structure() {
    local base_dir="${1:-$HOME/NGS}"

    echo ""
    log_info "Creating directory structure in $base_dir"

    mkdir -p "$base_dir"/{scripts/{gui,portable},work/{reference,spliceai,slivar},results,configs,raw_data,logs}

    log_ok "Directory structure created"

    echo ""
    echo "Directory structure:"
    echo "  $base_dir/"
    echo "  ├── scripts/         # Pipeline scripts"
    echo "  │   ├── gui/         # GUI application"
    echo "  │   └── portable/    # Environment configs"
    echo "  ├── work/"
    echo "  │   ├── reference/   # Reference genome"
    echo "  │   ├── spliceai/    # SpliceAI scores"
    echo "  │   └── slivar/      # Slivar data"
    echo "  ├── results/         # Pipeline output"
    echo "  ├── configs/         # Sample configs"
    echo "  ├── raw_data/        # Input FASTQ"
    echo "  └── logs/            # Log files"
}

#===============================================================================
# リファレンスダウンロード
#===============================================================================

download_references() {
    local ref_dir="${1:-$NGS_BASE_DIR/work/reference}"

    echo ""
    echo "==============================================================================="
    echo " Download Reference Data"
    echo "==============================================================================="
    echo ""
    echo "This will download the following (requires ~50GB):"
    echo "  1. hg38 reference genome (Broad bundle)"
    echo "  2. dbSNP 138"
    echo "  3. VEP cache"
    echo ""
    read -p "Continue? (y/n): " confirm
    [[ "$confirm" != "y" ]] && return

    mkdir -p "$ref_dir"

    # Reference genome
    echo ""
    log_info "Downloading reference genome..."
    if [[ ! -f "$ref_dir/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta" ]]; then
        echo "Download URL: https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/"
        echo "Files needed:"
        echo "  - Homo_sapiens_assembly38.fasta"
        echo "  - Homo_sapiens_assembly38.fasta.fai"
        echo "  - Homo_sapiens_assembly38.dict"
        echo "  - Homo_sapiens_assembly38.dbsnp138.vcf"
        echo ""
        log_warn "Please download manually from the Broad Institute"
    else
        log_ok "Reference genome already exists"
    fi

    # VEP Cache
    echo ""
    log_info "VEP cache setup..."
    if command -v vep &>/dev/null; then
        log_info "Running: vep_install -a cf -s homo_sapiens -y GRCh38"
        echo "This may take a while..."
    else
        log_warn "VEP not found. Install via conda: conda install -c bioconda ensembl-vep"
    fi

    echo ""
    log_ok "Reference download instructions provided"
}

#===============================================================================
# Conda環境セットアップ
#===============================================================================

setup_conda_environments() {
    echo ""
    echo "==============================================================================="
    echo " Setup Conda Environments"
    echo "==============================================================================="
    echo ""

    if ! command -v conda &>/dev/null; then
        log_error "Conda not found. Please install Miniconda first:"
        echo "  wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh"
        echo "  bash Miniconda3-latest-Linux-x86_64.sh"
        return 1
    fi

    # Environment YAMLファイル生成
    local env_dir="$SCRIPT_DIR/conda_envs"
    mkdir -p "$env_dir"

    # QC環境
    cat > "$env_dir/wes.yml" << 'EOF'
name: wes
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - python>=3.9
  - fastqc
  - fastp
  - multiqc
  - samtools
  - bcftools
  - htslib
  - tabix
EOF

    # VEP環境
    cat > "$env_dir/vep_clean.yml" << 'EOF'
name: vep_clean
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - python>=3.9
  - ensembl-vep>=110
  - perl
  - htslib
  - samtools
  - bcftools
EOF

    # CNVkit環境
    cat > "$env_dir/cnvkit.yml" << 'EOF'
name: cnvkit
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - python>=3.9
  - cnvkit
  - r-base
EOF

    log_ok "Conda environment YAML files created in $env_dir"
    echo ""
    echo "To create environments, run:"
    echo "  conda env create -f $env_dir/wes.yml"
    echo "  conda env create -f $env_dir/vep_clean.yml"
    echo "  conda env create -f $env_dir/cnvkit.yml"
}

#===============================================================================
# パイプラインファイルコピー
#===============================================================================

install_pipeline_files() {
    local target_dir="${1:-$HOME/NGS/scripts}"

    echo ""
    log_info "Installing pipeline files to $target_dir"

    mkdir -p "$target_dir"/{gui,portable}

    # スクリプトをコピー
    local source_dir="$(dirname "$(dirname "$SCRIPT_DIR")")"

    if [[ -d "$source_dir" ]]; then
        cp -v "$source_dir/run_trio_pipeline_v4.sh" "$target_dir/" 2>/dev/null || log_warn "Trio script not found"
        cp -v "$source_dir/run_singleton_pipeline_v4.sh" "$target_dir/" 2>/dev/null || log_warn "Singleton script not found"
        cp -rv "$source_dir/gui/"* "$target_dir/gui/" 2>/dev/null || log_warn "GUI files not found"
        cp -rv "$source_dir/portable/"* "$target_dir/portable/" 2>/dev/null || true

        chmod +x "$target_dir"/*.sh 2>/dev/null
        chmod +x "$target_dir/gui/"*.sh 2>/dev/null
        chmod +x "$target_dir/gui/"*.py 2>/dev/null

        log_ok "Pipeline files installed"
    else
        log_error "Source directory not found: $source_dir"
    fi
}

#===============================================================================
# メイン
#===============================================================================

main() {
    echo "==============================================================================="
    echo " NGS Pipeline v4 - Setup Script"
    echo "==============================================================================="

    case "${1:-}" in
        --check)
            check_dependencies
            ;;
        --auto)
            show_system_info
            check_dependencies
            NGS_BASE_DIR="${NGS_BASE_DIR:-$HOME/NGS}"
            create_directory_structure "$NGS_BASE_DIR"
            setup_conda_environments
            ;;
        --download-refs)
            download_references
            ;;
        --install)
            install_pipeline_files "${2:-$HOME/NGS/scripts}"
            ;;
        --help|-h)
            echo ""
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  (none)           Interactive setup"
            echo "  --check          Check dependencies only"
            echo "  --auto           Automatic setup with defaults"
            echo "  --download-refs  Download reference data"
            echo "  --install [DIR]  Install pipeline files"
            echo "  --help           Show this help"
            echo ""
            ;;
        *)
            show_system_info
            check_dependencies
            interactive_setup
            create_directory_structure "$NGS_BASE_DIR"
            setup_conda_environments
            ;;
    esac

    echo ""
    echo "==============================================================================="
    echo " Setup Complete"
    echo "==============================================================================="
    echo ""
    echo "Next steps:"
    echo "  1. Source the environment: source $NGS_BASE_DIR/scripts/portable/env_config.sh"
    echo "  2. Download reference data: $0 --download-refs"
    echo "  3. Create conda environments (see instructions above)"
    echo "  4. Launch GUI: $NGS_BASE_DIR/scripts/gui/launch_ngs_gui.sh"
    echo ""
}

main "$@"
