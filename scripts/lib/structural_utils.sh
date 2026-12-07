#!/bin/bash
###############################################################################
# structural_utils.sh
# Structural Variant Analysis Utilities
# 
# Provides validation and utility functions for SV/CNV analysis scripts
###############################################################################

# Load base utilities if available
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="$(dirname "$SCRIPT_DIR")/lib"

if [ -f "${LIB_DIR}/vep_utils.sh" ]; then
    # shellcheck disable=SC1091
    source "${LIB_DIR}/vep_utils.sh"
else
    # Fallback logging functions
    log_info() { echo "[INFO] $*"; }
    log_error() { echo "[ERROR] $*" >&2; }
    log_warn() { echo "[WARN] $*"; }
    log_section() { echo "========================================================================"; echo "$*"; echo "========================================================================"; }
fi

###############################################################################
# BAM File Validation
###############################################################################

validate_bam_file() {
    local bam_file="$1"
    local check_index="${2:-true}"
    
    if [ -z "$bam_file" ]; then
        log_error "BAMファイルパスが指定されていません"
        return 1
    fi
    
    # ファイル存在確認
    if [ ! -f "$bam_file" ]; then
        log_error "BAMファイルが見つかりません: $bam_file"
        return 1
    fi
    
    # BAMインデックス確認
    if [ "$check_index" = true ]; then
        if [ ! -f "${bam_file}.bai" ]; then
            log_warn "BAMインデックスが見つかりません。作成します..."
            if ! samtools index "$bam_file" 2>/dev/null; then
                log_error "BAMインデックス作成に失敗"
                return 1
            fi
        fi
    fi
    
    # BAMヘッダー確認
    if ! samtools view -H "$bam_file" > /dev/null 2>&1; then
        log_error "BAMファイルが破損しています: $bam_file"
        return 1
    fi
    
    # BAM形式確認
    if ! samtools quickcheck "$bam_file" 2>/dev/null; then
        log_error "BAMファイルの形式が不正です: $bam_file"
        return 1
    fi
    
    log_info "BAMファイル検証成功: $bam_file"
    return 0
}

###############################################################################
# Reference Genome Validation
###############################################################################

validate_reference_genome() {
    local ref_file="$1"
    
    if [ -z "$ref_file" ]; then
        log_error "リファレンスゲノムパスが指定されていません"
        return 1
    fi
    
    # ファイル存在確認
    if [ ! -f "$ref_file" ]; then
        log_error "リファレンスゲノムが見つかりません: $ref_file"
        return 1
    fi
    
    # FASTA形式確認
    if ! head -n 1 "$ref_file" | grep -q "^>"; then
        log_error "リファレンスゲノムがFASTA形式ではありません: $ref_file"
        return 1
    fi
    
    # FASTAインデックス確認
    if [ ! -f "${ref_file}.fai" ]; then
        log_warn "FASTAインデックスが見つかりません。作成します..."
        if ! samtools faidx "$ref_file" 2>/dev/null; then
            log_error "FASTAインデックス作成に失敗"
            return 1
        fi
    fi
    
    # 辞書ファイル確認（GATK用）
    local dict_file="${ref_file%.fasta}.dict"
    if [ ! -f "$dict_file" ] && [ ! -f "${ref_file%.fa}.dict" ]; then
        log_warn "GATK辞書ファイルが見つかりません（GATK CNVを使用する場合に必要）"
    fi
    
    log_info "リファレンスゲノム検証成功: $ref_file"
    return 0
}

###############################################################################
# SV Output Validation
###############################################################################

validate_sv_output() {
    local vcf_file="$1"
    local min_variants="${2:-0}"
    local tool_name="${3:-unknown}"
    
    if [ -z "$vcf_file" ]; then
        log_error "VCFファイルパスが指定されていません"
        return 1
    fi
    
    # ファイル存在確認
    if [ ! -f "$vcf_file" ]; then
        log_error "VCFファイルが見つかりません: $vcf_file"
        return 1
    fi
    
    # VCF形式確認（gzip圧縮の場合）
    if [[ "$vcf_file" == *.gz ]]; then
        if ! zcat "$vcf_file" 2>/dev/null | head -n 1 | grep -q "^#"; then
            log_error "VCFファイルが破損しています: $vcf_file"
            return 1
        fi
    else
        if ! head -n 1 "$vcf_file" | grep -q "^#"; then
            log_error "VCFファイルが破損しています: $vcf_file"
            return 1
        fi
    fi
    
    # bcftoolsで形式確認
    if command -v bcftools &> /dev/null; then
        if ! bcftools view -h "$vcf_file" > /dev/null 2>&1; then
            log_error "VCFファイルの形式が不正です: $vcf_file"
            return 1
        fi
        
        # バリアント数確認
        local variant_count
        variant_count=$(bcftools view -H "$vcf_file" 2>/dev/null | wc -l || echo "0")
        
        if [ "$variant_count" -lt "$min_variants" ]; then
            log_warn "${tool_name}: 検出されたSVが少なすぎます: $variant_count (最小: $min_variants)"
        else
            log_info "${tool_name}: $variant_count 個のSVを検出"
        fi
    fi
    
    log_info "SV出力検証成功: $vcf_file"
    return 0
}

###############################################################################
# CNV Output Validation
###############################################################################

validate_cnv_output() {
    local output_file="$1"
    local tool_name="${2:-unknown}"
    
    if [ -z "$output_file" ]; then
        log_error "CNV出力ファイルパスが指定されていません"
        return 1
    fi
    
    # ファイル存在確認
    if [ ! -f "$output_file" ]; then
        log_error "CNV出力ファイルが見つかりません: $output_file"
        return 1
    fi
    
    # ファイル形式に応じた検証
    if [[ "$output_file" == *.vcf.gz ]] || [[ "$output_file" == *.vcf ]]; then
        validate_sv_output "$output_file" 0 "$tool_name"
    elif [[ "$output_file" == *.cns ]] || [[ "$output_file" == *.cnr ]]; then
        # CNVkit形式の確認
        if ! head -n 1 "$output_file" | grep -q "chromosome\|chrom"; then
            log_warn "${tool_name}: CNVkit出力ファイルの形式が不明です"
        fi
    elif [[ "$output_file" == *.seg ]]; then
        # GATK CNV形式の確認
        if ! head -n 1 "$output_file" | grep -q "Sample\|Contig"; then
            log_warn "${tool_name}: GATK CNV出力ファイルの形式が不明です"
        fi
    fi
    
    log_info "CNV出力検証成功: $output_file"
    return 0
}

###############################################################################
# Resource Management
###############################################################################

get_optimal_thread_count() {
    local max_threads="${1:-8}"
    local available_threads
    
    if command -v nproc &> /dev/null; then
        available_threads=$(nproc)
    elif [ -f /proc/cpuinfo ]; then
        available_threads=$(grep -c processor /proc/cpuinfo)
    else
        available_threads=4
    fi
    
    if [ "$available_threads" -lt "$max_threads" ]; then
        echo "$available_threads"
    else
        echo "$max_threads"
    fi
}

get_available_memory_gb() {
    if command -v free &> /dev/null; then
        free -g | awk '/^Mem:/{print $7}'
    else
        echo "8"  # デフォルト値
    fi
}

check_disk_space_gb() {
    local required_gb="${1:-10}"
    local target_dir="${2:-.}"
    
    local available_gb
    available_gb=$(df -BG "$target_dir" | awk 'NR==2 {print $4}' | sed 's/G//')
    
    if [ -z "$available_gb" ] || [ "$available_gb" -lt "$required_gb" ]; then
        log_error "ディスク容量が不足しています: ${available_gb}GB (必要: ${required_gb}GB)"
        return 1
    fi
    
    log_info "ディスク容量確認: ${available_gb}GB 利用可能 (必要: ${required_gb}GB)"
    return 0
}

###############################################################################
# Conda Environment Management
###############################################################################

activate_conda_env() {
    local env_name="$1"
    
    if [ -z "$env_name" ]; then
        log_error "Conda環境名が指定されていません"
        return 1
    fi
    
    # Conda初期化
    if [ -z "$CONDA_DEFAULT_ENV" ]; then
        local conda_base
        conda_base=$(conda info --base 2>/dev/null)
        if [ -z "$conda_base" ]; then
            log_error "Condaが見つかりません"
            return 1
        fi
        
        if [ -f "${conda_base}/etc/profile.d/conda.sh" ]; then
            # shellcheck disable=SC1091
            source "${conda_base}/etc/profile.d/conda.sh"
        else
            log_error "Conda初期化スクリプトが見つかりません"
            return 1
        fi
    fi
    
    # 環境アクティベート
    if conda activate "$env_name" 2>/dev/null; then
        log_info "Conda環境アクティベート: $env_name"
        return 0
    else
        log_error "Conda環境のアクティベートに失敗: $env_name"
        return 1
    fi
}

deactivate_conda_env() {
    if [ -n "$CONDA_DEFAULT_ENV" ]; then
        conda deactivate 2>/dev/null
        log_info "Conda環境デアクティベート"
    fi
}

###############################################################################
# Tool Availability Check
###############################################################################

check_tool_available() {
    local tool_name="$1"
    local tool_command="${2:-$tool_name}"
    
    if command -v "$tool_command" &> /dev/null; then
        log_info "ツール確認: $tool_name が利用可能です"
        return 0
    else
        log_warn "ツール確認: $tool_name が見つかりません"
        return 1
    fi
}

###############################################################################
# SV Type Statistics
###############################################################################

get_sv_type_statistics() {
    local vcf_file="$1"
    local output_file="${2:-}"
    
    if [ -z "$vcf_file" ] || [ ! -f "$vcf_file" ]; then
        log_error "VCFファイルが指定されていないか、存在しません"
        return 1
    fi
    
    if ! command -v bcftools &> /dev/null; then
        log_error "bcftoolsが見つかりません"
        return 1
    fi
    
    # SVタイプ別統計
    local stats_output
    stats_output=$(bcftools view -H "$vcf_file" 2>/dev/null | \
        awk '{for(i=1;i<=NF;i++) if($i~/^SVTYPE=/){split($i,a,"="); print a[2]; break}}' | \
        sort | uniq -c | awk '{printf "  %s: %d\n", $2, $1}')
    
    if [ -n "$output_file" ]; then
        echo "$stats_output" > "$output_file"
        log_info "SVタイプ統計を保存: $output_file"
    else
        echo "$stats_output"
    fi
    
    return 0
}

###############################################################################
# Cleanup Function
###############################################################################

# pipeline_utils.shのcleanup_on_error()との名前衝突を回避
sv_cleanup_on_error() {
    local work_dir="${1:-}"
    local conda_env="${2:-}"

    log_warn "エラー発生によりクリーンアップを実行します"

    # Conda環境デアクティベート
    if [ -n "$conda_env" ]; then
        deactivate_conda_env
    fi

    return 0
}

###############################################################################
# Export functions
###############################################################################

export -f validate_bam_file
export -f validate_reference_genome
export -f validate_sv_output
export -f validate_cnv_output
export -f get_optimal_thread_count
export -f get_available_memory_gb
export -f check_disk_space_gb
export -f activate_conda_env
export -f deactivate_conda_env
export -f check_tool_available
export -f get_sv_type_statistics
export -f sv_cleanup_on_error



























