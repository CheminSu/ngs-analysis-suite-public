#!/usr/bin/env bash
###############################################################################
# VEP Utility Library
# Common functions for VEP pipeline scripts
###############################################################################

# Color codes for output（pipeline_utils.shと重複防止）
if [[ -z "${COLOR_RED:-}" ]]; then
    readonly COLOR_RED='\033[0;31m'
    readonly COLOR_GREEN='\033[0;32m'
    readonly COLOR_YELLOW='\033[1;33m'
    readonly COLOR_BLUE='\033[0;34m'
    readonly COLOR_RESET='\033[0m'
fi

# Log levels（pipeline_utils.shと重複防止）
if [[ -z "${LOG_DEBUG+x}" ]]; then
    readonly LOG_DEBUG=0
    readonly LOG_INFO=1
    readonly LOG_WARN=2
    readonly LOG_ERROR=3
fi

# Current log level (既存の設定を尊重)
LOG_LEVEL_CURRENT=${LOG_LEVEL_CURRENT:-${LOG_INFO:-1}}

###############################################################################
# Logging functions（pipeline_common.shのGUI対応版が存在する場合はスキップ）
###############################################################################

if ! declare -f log_info | grep -q '_log_to_gui' 2>/dev/null; then

log_debug() {
    [ ${LOG_LEVEL_CURRENT} -le ${LOG_DEBUG} ] && echo -e "${COLOR_BLUE}[DEBUG]${COLOR_RESET} $*" >&2
}

log_info() {
    [ ${LOG_LEVEL_CURRENT} -le ${LOG_INFO} ] && echo -e "${COLOR_GREEN}[INFO]${COLOR_RESET} $*" >&2
}

log_warn() {
    [ ${LOG_LEVEL_CURRENT} -le ${LOG_WARN} ] && echo -e "${COLOR_YELLOW}[WARN]${COLOR_RESET} $*" >&2
}

log_error() {
    [ ${LOG_LEVEL_CURRENT} -le ${LOG_ERROR} ] && echo -e "${COLOR_RED}[ERROR]${COLOR_RESET} $*" >&2
}

log_section() {
    echo "" >&2
    echo "==========================================" >&2
    echo "$*" >&2
    echo "==========================================" >&2
}

fi  # end of log function guard

###############################################################################
# File validation functions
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

# Check if file is readable
check_file_readable() {
    local file="$1"
    local description="${2:-File}"

    if [ ! -r "$file" ]; then
        log_error "$description not readable: $file"
        return 1
    fi
    return 0
}

# Check if file is indexed (for VCF/BAM)
check_file_indexed() {
    local file="$1"
    local index_extensions=(".tbi" ".csi" ".bai")

    for ext in "${index_extensions[@]}"; do
        if [ -f "${file}${ext}" ]; then
            log_debug "Index found: ${file}${ext}"
            return 0
        fi
    done

    log_warn "No index found for: $file"
    return 1
}

# Validate VCF file
validate_vcf() {
    local vcf_file="$1"

    check_file_exists "$vcf_file" "VCF file" || return 1
    check_file_readable "$vcf_file" "VCF file" || return 1

    # Check if it's actually a VCF (check header)
    local first_line
    if [[ "$vcf_file" =~ \.gz$ ]]; then
        first_line=$(zcat "$vcf_file" 2>/dev/null | head -1)
    else
        first_line=$(head -1 "$vcf_file" 2>/dev/null)
    fi

    if [[ ! "$first_line" =~ ^##fileformat=VCF ]]; then
        log_error "File does not appear to be a valid VCF: $vcf_file"
        return 1
    fi

    log_debug "VCF file validated: $vcf_file"
    return 0
}

###############################################################################
# Command validation functions
###############################################################################

# Check if command exists
check_command() {
    local cmd="$1"
    local description="${2:-$cmd}"

    if ! command -v "$cmd" &> /dev/null; then
        log_error "Command not found: $description"
        return 1
    fi
    log_debug "Command found: $cmd"
    return 0
}

# Check required commands
check_required_commands() {
    local commands=("$@")
    local missing=()

    for cmd in "${commands[@]}"; do
        if ! command -v "$cmd" &> /dev/null; then
            missing+=("$cmd")
        fi
    done

    if [ ${#missing[@]} -gt 0 ]; then
        log_error "Missing required commands: ${missing[*]}"
        return 1
    fi

    log_debug "All required commands found: ${commands[*]}"
    return 0
}

###############################################################################
# Dependency checking functions
###############################################################################

# Check VEP installation
check_vep_installation() {
    check_command "vep" "VEP" || return 1

    # Check VEP cache
    if [ ! -d "${HOME}/.vep" ]; then
        log_error "VEP cache directory not found: ${HOME}/.vep"
        return 1
    fi

    log_debug "VEP installation validated"
    return 0
}

# Check all dependencies for VEP pipeline
check_vep_dependencies() {
    local required_commands=("vep" "bcftools" "tabix" "bgzip" "python3")
    local errors=0

    log_section "Checking dependencies"

    # Check commands
    for cmd in "${required_commands[@]}"; do
        if ! check_command "$cmd"; then
            ((errors++))
        fi
    done

    # Check VEP installation
    if ! check_vep_installation; then
        ((errors++))
    fi

    # Check Python modules
    if ! python3 -c "import gzip, sys" 2>/dev/null; then
        log_error "Python3 is missing required modules"
        ((errors++))
    fi

    if [ $errors -gt 0 ]; then
        log_error "Dependency check failed with $errors errors"
        return 1
    fi

    log_info "All dependencies satisfied"
    return 0
}

###############################################################################
# File operation utilities
###############################################################################

# Create directory if it doesn't exist
ensure_directory() {
    local dir="$1"

    if [ ! -d "$dir" ]; then
        log_debug "Creating directory: $dir"
        mkdir -p "$dir" || {
            log_error "Failed to create directory: $dir"
            return 1
        }
    fi
    return 0
}

# Get absolute path
get_absolute_path() {
    local path="$1"

    if [ -e "$path" ]; then
        echo "$(cd "$(dirname "$path")" && pwd)/$(basename "$path")"
    else
        echo "$path"
    fi
}

# check_disk_space() は pipeline_common.sh で定義済み（DRY原則）
# pipeline_common.sh がsourceされていない環境用のフォールバック
if ! declare -f check_disk_space >/dev/null 2>&1; then
    check_disk_space() {
        local required_gb="$1"
        local directory="${2:-.}"
        local available_kb=$(df -k "$directory" | tail -1 | awk '{print $4}')
        local available_gb=$((available_kb / 1024 / 1024))
        if [ "$available_gb" -lt "$required_gb" ]; then
            log_error "Insufficient disk space. Required: ${required_gb}GB, Available: ${available_gb}GB"
            return 1
        fi
        log_debug "Disk space check passed: ${available_gb}GB available"
        return 0
    }
fi

###############################################################################
# Progress tracking
###############################################################################

# Display progress bar
progress_bar() {
    local current=$1
    local total=$2
    local width=50

    local percent=$((current * 100 / total))
    local filled=$((width * current / total))
    local empty=$((width - filled))

    local bar=""
    local i
    for ((i=0; i<filled; i++)); do bar+="="; done
    for ((i=0; i<empty; i++)); do bar+=" "; done

    printf "\r[%s] %d%%" "$bar" "$percent" >&2

    if [ "$current" -eq "$total" ]; then
        echo "" >&2
    fi
}

###############################################################################
# Error handling
###############################################################################

# Trap errors and cleanup
setup_error_trap() {
    local cleanup_func="$1"

    trap "$cleanup_func" ERR EXIT INT TERM
}

# Default cleanup function
default_cleanup() {
    local exit_code=$?

    if [ $exit_code -ne 0 ]; then
        log_error "Script failed with exit code: $exit_code"
    fi

    # Add any cleanup tasks here
    return $exit_code
}

###############################################################################
# Performance utilities
###############################################################################

# Get optimal number of CPU cores to use
get_optimal_fork_count() {
    local max_cores=$(nproc 2>/dev/null || echo 1)
    local optimal=$((max_cores > 4 ? 4 : max_cores))

    echo "$optimal"
}

# Measure execution time
time_execution() {
    local start_time=$1
    local end_time=$(date +%s)
    local elapsed=$((end_time - start_time))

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

###############################################################################
# VCF utilities
###############################################################################

# Count variants in VCF
count_vcf_variants() {
    local vcf_file="$1"

    if [[ "$vcf_file" =~ \.gz$ ]]; then
        zcat "$vcf_file" | grep -vc "^#"
    else
        grep -vc "^#" "$vcf_file"
    fi
}

# Index VCF file
index_vcf() {
    local vcf_file="$1"

    if [ ! -f "$vcf_file" ]; then
        log_error "VCF file not found: $vcf_file"
        return 1
    fi

    if [[ "$vcf_file" =~ \.gz$ ]]; then
        log_info "Indexing VCF: $vcf_file"
        tabix -p vcf "$vcf_file" || {
            log_error "Failed to index VCF: $vcf_file"
            return 1
        }
        log_info "VCF indexed successfully"
    else
        log_warn "VCF is not compressed, skipping indexing"
    fi

    return 0
}

###############################################################################
# Validation utilities
###############################################################################

# Validate pipeline output
validate_pipeline_output() {
    local output_vcf="$1"
    local expected_variants="${2:-0}"

    check_file_exists "$output_vcf" "Output VCF" || return 1

    # Count output variants
    local output_count=$(count_vcf_variants "$output_vcf" 2>/dev/null || echo 0)
    log_info "Output contains $output_count variants"

    # If expected count provided, validate
    if [ "$expected_variants" -gt 0 ]; then
        if [ "$output_count" -ne "$expected_variants" ]; then
            log_warn "Variant count mismatch. Expected: $expected_variants, Got: $output_count"
        fi
    fi

    return 0
}

###############################################################################
# Configuration helpers
###############################################################################

# Load configuration file
load_config() {
    local config_file="$1"

    if [ ! -f "$config_file" ]; then
        log_error "Configuration file not found: $config_file"
        return 1
    fi

    # Source the configuration
    # shellcheck disable=SC1090
    source "$config_file" || {
        log_error "Failed to load configuration: $config_file"
        return 1
    }

    log_debug "Configuration loaded: $config_file"
    return 0
}

###############################################################################
# String utilities
###############################################################################

# Convert string to uppercase
to_upper() {
    echo "$1" | tr '[:lower:]' '[:upper:]'
}

# Convert string to lowercase
to_lower() {
    echo "$1" | tr '[:upper:]' '[:lower:]'
}

# Trim whitespace
trim() {
    local var="$*"
    # Remove leading whitespace
    var="${var#"${var%%[![:space:]]*}"}"
    # Remove trailing whitespace
    var="${var%"${var##*[![:space:]]}"}"
    echo "$var"
}

###############################################################################
# VEP CSQフィールドインデックス取得
# VCFヘッダーの ##INFO=<ID=CSQ,...> Format: 行からフィールド位置を動的に取得する。
# VEPバージョンやプラグイン構成で位置が変わる問題を解消。
#
# 引数: vcf_file field_name [default_idx]
# 出力: フィールドの1-based index (見つからない場合はdefault_idx)
###############################################################################

_get_csq_field_index() {
    local vcf_file="$1"
    local field_name="$2"
    local default_idx="${3:-0}"

    local idx
    idx=$(bcftools view -h "$vcf_file" 2>/dev/null | \
        grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | \
        tr '|' '\n' | grep -n "^${field_name}$" | cut -d: -f1 | head -1)

    if [[ -n "$idx" ]]; then
        echo "$idx"
    else
        echo "$default_idx"
    fi
}

###############################################################################
# 日本人集団頻度アノテーション
# HGVD, jMorp, ToMMo の集団頻度を独立にVCFへ付与する。
# 各DBは排他的ではなく、利用可能な全DBを順次アノテーションする。
#
# HGVDフィールド名はVCFヘッダーから自動検出（AF / HGVD_AF / AF_HGVD）
# jMorpフィールド名も自動検出（AF / JMORP_AF / AF_JMORP）
# ToMMoフィールド名も自動検出（AF / TOMMO_AF / AF_TOMMO）
#
# 出力INFO: HGVD_AF, JMORP_AF, TOMMO_AF
#
# 依存変数: HGVD_VCF, JMORP_VCF, TOMMO_VCF (pipeline_config.sh)
###############################################################################

# VCFヘッダーからAFフィールド名を自動検出
_detect_af_field() {
    local vcf_file="$1"
    local preferred_names="$2"  # カンマ区切りの候補フィールド名

    IFS=',' read -ra candidates <<< "$preferred_names"
    for name in "${candidates[@]}"; do
        if bcftools view -h "$vcf_file" 2>/dev/null | grep -q "ID=${name},"; then
            echo "$name"
            return 0
        fi
    done
    # フォールバック: AFフィールドを検索
    local detected
    detected=$(bcftools view -h "$vcf_file" 2>/dev/null | grep '##INFO=<ID=' | grep -oP 'ID=\K[^,]*' | grep -iE '^AF$|_AF$|^AF_' | head -1)
    if [[ -n "$detected" ]]; then
        echo "$detected"
        return 0
    fi
    echo ""
    return 1
}

annotate_japanese_frequencies() {
    local input_vcf="$1"
    local output_vcf="$2"
    local threads="${3:-4}"

    log_info "日本人集団頻度アノテーション開始: $input_vcf"

    local current_vcf="$input_vcf"
    local tmp_vcf
    local annotated_dbs=()

    # --- HGVD アノテーション ---
    if [[ -n "${HGVD_VCF:-}" ]] && [[ -f "${HGVD_VCF:-}" ]]; then
        local hgvd_field
        hgvd_field=$(_detect_af_field "$HGVD_VCF" "HGVD_AF,AF_HGVD,AF")
        if [[ -n "$hgvd_field" ]]; then
            tmp_vcf="${output_vcf%.vcf*}_hgvd_tmp.vcf.gz"
            log_info "  HGVD v3.0 アノテーション (ソースフィールド: ${hgvd_field})"
            if [[ "$hgvd_field" == "HGVD_AF" ]]; then
                # フィールド名が一致: 直接アノテーション
                bcftools annotate \
                    -a "$HGVD_VCF" \
                    -c INFO/HGVD_AF \
                    --threads "$threads" \
                    -Oz -o "$tmp_vcf" \
                    "$current_vcf" 2>/dev/null
            else
                # フィールド名リネーム: ソースフィールドをHGVD_AFとして転写
                # bcftools annotate -c でソースフィールド名を指定し、
                # -h でターゲットヘッダーを追加する方式
                local hdr_file="${output_vcf%.vcf*}_hgvd_hdr.txt"
                echo '##INFO=<ID=HGVD_AF,Number=A,Type=Float,Description="HGVD v3.0 allele frequency">' > "$hdr_file"
                bcftools annotate \
                    -a "$HGVD_VCF" \
                    -h "$hdr_file" \
                    -c "INFO/HGVD_AF:=INFO/${hgvd_field}" \
                    --threads "$threads" \
                    -Oz -o "$tmp_vcf" \
                    "$current_vcf" 2>/dev/null || {
                    # bcftools < 1.12 フォールバック: 元フィールド名で転写後、HGVD_AFにリネーム
                    local fb_tmp="${output_vcf%.vcf*}_hgvd_fb_tmp.vcf.gz"
                    bcftools annotate \
                        -a "$HGVD_VCF" \
                        -c "INFO/${hgvd_field}" \
                        --threads "$threads" \
                        -Oz -o "$fb_tmp" \
                        "$current_vcf" 2>/dev/null
                    if [[ -f "$fb_tmp" ]] && [[ -s "$fb_tmp" ]]; then
                        # 元フィールド名(e.g. AF_HGVD, AF)をHGVD_AFとしてヘッダー追加+sedリネーム
                        # bcftools annotate -h でHGVD_AFヘッダーを追加し、
                        # +tag-rename pluginが無い場合はbcftools viewでパイプ処理
                        tabix -p vcf "$fb_tmp" 2>/dev/null
                        local rename_hdr="${output_vcf%.vcf*}_hgvd_rename_hdr.txt"
                        echo '##INFO=<ID=HGVD_AF,Number=A,Type=Float,Description="HGVD v3.0 allele frequency">' > "$rename_hdr"
                        bcftools view "$fb_tmp" 2>/dev/null | \
                            sed "s/;${hgvd_field}=/;HGVD_AF=/g; s/\t\(.*\)${hgvd_field}=/\t\1HGVD_AF=/g" | \
                            bcftools view -h - 2>/dev/null | grep -v "^##INFO=<ID=${hgvd_field}," > /dev/null 2>&1
                        # シンプル方式: sedでINFOフィールド名を直接置換
                        bcftools view "$fb_tmp" 2>/dev/null | \
                            sed "/^#/!s/\b${hgvd_field}=/HGVD_AF=/g" | \
                            bcftools view -Oz -o "$tmp_vcf" - 2>/dev/null
                        # HGVD_AFヘッダー定義を追加
                        if [[ -f "$tmp_vcf" ]] && [[ -s "$tmp_vcf" ]]; then
                            tabix -p vcf "$tmp_vcf" 2>/dev/null
                            local tmp_with_hdr="${output_vcf%.vcf*}_hgvd_whdr_tmp.vcf.gz"
                            bcftools annotate -h "$rename_hdr" \
                                -Oz -o "$tmp_with_hdr" "$tmp_vcf" 2>/dev/null && \
                                mv "$tmp_with_hdr" "$tmp_vcf" && \
                                tabix -p vcf "$tmp_vcf" 2>/dev/null
                        fi
                        rm -f "$rename_hdr" "$fb_tmp" "${fb_tmp}.tbi" 2>/dev/null
                    fi
                }
                rm -f "$hdr_file"
            fi
            if [[ -f "$tmp_vcf" ]] && [[ -s "$tmp_vcf" ]]; then
                tabix -p vcf "$tmp_vcf"
                current_vcf="$tmp_vcf"
                annotated_dbs+=("HGVD")
                log_info "  HGVD アノテーション完了"
            else
                log_warn "  HGVDアノテーション失敗（スキップ）"
            fi
        else
            log_warn "  HGVD VCFにAFフィールドが見つかりません（スキップ）"
        fi
    else
        log_info "  HGVD VCF未設定（スキップ）"
    fi

    # --- jMorp アノテーション（ToMMoと独立） ---
    if [[ -n "${JMORP_VCF:-}" ]] && [[ -f "${JMORP_VCF:-}" ]]; then
        local jmorp_field
        jmorp_field=$(_detect_af_field "$JMORP_VCF" "JMORP_AF,AF_JMORP,AF")
        if [[ -n "$jmorp_field" ]]; then
            tmp_vcf="${output_vcf%.vcf*}_jmorp_tmp.vcf.gz"
            log_info "  jMorp アノテーション (ソースフィールド: ${jmorp_field})"
            if [[ "$jmorp_field" == "JMORP_AF" ]]; then
                bcftools annotate \
                    -a "$JMORP_VCF" \
                    -c INFO/JMORP_AF \
                    --threads "$threads" \
                    -Oz -o "$tmp_vcf" \
                    "$current_vcf" 2>/dev/null
            else
                local hdr_file="${output_vcf%.vcf*}_jmorp_hdr.txt"
                echo '##INFO=<ID=JMORP_AF,Number=A,Type=Float,Description="jMorp allele frequency">' > "$hdr_file"
                bcftools annotate \
                    -a "$JMORP_VCF" \
                    -h "$hdr_file" \
                    -c "INFO/JMORP_AF:=INFO/${jmorp_field}" \
                    --threads "$threads" \
                    -Oz -o "$tmp_vcf" \
                    "$current_vcf" 2>/dev/null || {
                    # bcftools < 1.12 フォールバック: 元フィールド名で転写後、JMORP_AFにリネーム
                    local fb_tmp="${output_vcf%.vcf*}_jmorp_fb_tmp.vcf.gz"
                    bcftools annotate \
                        -a "$JMORP_VCF" \
                        -c "INFO/${jmorp_field}" \
                        --threads "$threads" \
                        -Oz -o "$fb_tmp" \
                        "$current_vcf" 2>/dev/null
                    if [[ -f "$fb_tmp" ]] && [[ -s "$fb_tmp" ]]; then
                        tabix -p vcf "$fb_tmp" 2>/dev/null
                        bcftools view "$fb_tmp" 2>/dev/null | \
                            sed "/^#/!s/\b${jmorp_field}=/JMORP_AF=/g" | \
                            bcftools view -Oz -o "$tmp_vcf" - 2>/dev/null
                        if [[ -f "$tmp_vcf" ]] && [[ -s "$tmp_vcf" ]]; then
                            tabix -p vcf "$tmp_vcf" 2>/dev/null
                            bcftools annotate -h "$hdr_file" \
                                -Oz -o "${tmp_vcf}.rn" "$tmp_vcf" 2>/dev/null && \
                                mv "${tmp_vcf}.rn" "$tmp_vcf" && \
                                tabix -p vcf "$tmp_vcf" 2>/dev/null
                        fi
                        rm -f "$fb_tmp" "${fb_tmp}.tbi" 2>/dev/null
                    fi
                }
                rm -f "$hdr_file"
            fi
            if [[ -f "$tmp_vcf" ]] && [[ -s "$tmp_vcf" ]]; then
                tabix -p vcf "$tmp_vcf"
                current_vcf="$tmp_vcf"
                annotated_dbs+=("jMorp")
                log_info "  jMorp アノテーション完了"
            else
                log_warn "  jMorpアノテーション失敗（スキップ）"
            fi
        else
            log_warn "  jMorp VCFにAFフィールドが見つかりません（スキップ）"
        fi
    else
        log_info "  jMorp VCF未設定（スキップ）"
    fi

    # --- ToMMo アノテーション（jMorpと独立） ---
    if [[ -n "${TOMMO_VCF:-}" ]] && [[ -f "${TOMMO_VCF:-}" ]]; then
        local tommo_field
        tommo_field=$(_detect_af_field "$TOMMO_VCF" "TOMMO_AF,AF_TOMMO,AF")
        if [[ -n "$tommo_field" ]]; then
            tmp_vcf="${output_vcf%.vcf*}_tommo_tmp.vcf.gz"
            log_info "  ToMMo 54KJPN アノテーション (ソースフィールド: ${tommo_field})"
            if [[ "$tommo_field" == "TOMMO_AF" ]]; then
                bcftools annotate \
                    -a "$TOMMO_VCF" \
                    -c INFO/TOMMO_AF \
                    --threads "$threads" \
                    -Oz -o "$tmp_vcf" \
                    "$current_vcf" 2>/dev/null
            else
                local hdr_file="${output_vcf%.vcf*}_tommo_hdr.txt"
                echo '##INFO=<ID=TOMMO_AF,Number=A,Type=Float,Description="ToMMo 54KJPN allele frequency">' > "$hdr_file"
                bcftools annotate \
                    -a "$TOMMO_VCF" \
                    -h "$hdr_file" \
                    -c "INFO/TOMMO_AF:=INFO/${tommo_field}" \
                    --threads "$threads" \
                    -Oz -o "$tmp_vcf" \
                    "$current_vcf" 2>/dev/null || {
                    # bcftools < 1.12 フォールバック: 元フィールド名で転写後、TOMMO_AFにリネーム
                    local fb_tmp="${output_vcf%.vcf*}_tommo_fb_tmp.vcf.gz"
                    bcftools annotate \
                        -a "$TOMMO_VCF" \
                        -c "INFO/${tommo_field}" \
                        --threads "$threads" \
                        -Oz -o "$fb_tmp" \
                        "$current_vcf" 2>/dev/null
                    if [[ -f "$fb_tmp" ]] && [[ -s "$fb_tmp" ]]; then
                        tabix -p vcf "$fb_tmp" 2>/dev/null
                        bcftools view "$fb_tmp" 2>/dev/null | \
                            sed "/^#/!s/\b${tommo_field}=/TOMMO_AF=/g" | \
                            bcftools view -Oz -o "$tmp_vcf" - 2>/dev/null
                        if [[ -f "$tmp_vcf" ]] && [[ -s "$tmp_vcf" ]]; then
                            tabix -p vcf "$tmp_vcf" 2>/dev/null
                            bcftools annotate -h "$hdr_file" \
                                -Oz -o "${tmp_vcf}.rn" "$tmp_vcf" 2>/dev/null && \
                                mv "${tmp_vcf}.rn" "$tmp_vcf" && \
                                tabix -p vcf "$tmp_vcf" 2>/dev/null
                        fi
                        rm -f "$fb_tmp" "${fb_tmp}.tbi" 2>/dev/null
                    fi
                }
                rm -f "$hdr_file"
            fi
            if [[ -f "$tmp_vcf" ]] && [[ -s "$tmp_vcf" ]]; then
                tabix -p vcf "$tmp_vcf"
                current_vcf="$tmp_vcf"
                annotated_dbs+=("ToMMo")
                log_info "  ToMMo アノテーション完了"
            else
                log_warn "  ToMMoアノテーション失敗（スキップ）"
            fi
        else
            log_warn "  ToMMo VCFにAFフィールドが見つかりません（スキップ）"
        fi
    else
        log_info "  ToMMo VCF未設定（スキップ）"
    fi

    # 最終出力
    if [[ "$current_vcf" != "$input_vcf" ]]; then
        mv "$current_vcf" "$output_vcf"
        [[ -f "${current_vcf}.tbi" ]] && mv "${current_vcf}.tbi" "${output_vcf}.tbi"
        # 中間ファイルのクリーンアップ
        rm -f "${output_vcf%.vcf*}_hgvd_tmp.vcf.gz"* 2>/dev/null || true
        rm -f "${output_vcf%.vcf*}_jmorp_tmp.vcf.gz"* 2>/dev/null || true
        rm -f "${output_vcf%.vcf*}_tommo_tmp.vcf.gz"* 2>/dev/null || true
        log_info "日本人集団頻度アノテーション完了: ${annotated_dbs[*]} → $output_vcf"
    else
        cp "$input_vcf" "$output_vcf"
        [[ -f "${input_vcf}.tbi" ]] && cp "${input_vcf}.tbi" "${output_vcf}.tbi"
        log_info "日本人集団DB未使用: 入力VCFをそのまま出力"
    fi
}

###############################################################################
# 日本人集団頻度フィルタリング
# INFO/HGVD_AF, INFO/JMORP_AF, INFO/TOMMO_AF の値でフィルタリング。
# 指定閾値を超えるバリアントを除外する。
#
# 引数: input_vcf output_vcf [jp_af_max (default: 0.01)]
###############################################################################

filter_japanese_frequencies() {
    local input_vcf="$1"
    local output_vcf="$2"
    local jp_af_max="${3:-${JP_AF_MAX:-0.01}}"

    log_info "日本人集団頻度フィルタリング開始 (閾値: ${jp_af_max})"

    if [[ ! -f "$input_vcf" ]]; then
        log_warn "入力VCFが見つかりません: $input_vcf"
        return 1
    fi

    # bcftools viewで日本人AF > 閾値のバリアントを除外
    # HGVD_AF, JMORP_AF, TOMMO_AF のいずれかが閾値超過 → 除外
    local filter_expr=""
    filter_expr="INFO/HGVD_AF > ${jp_af_max} || INFO/JMORP_AF > ${jp_af_max} || INFO/TOMMO_AF > ${jp_af_max}"

    local pre_count post_count
    pre_count=$(bcftools view -H "$input_vcf" 2>/dev/null | wc -l)

    bcftools view -e "$filter_expr" \
        -Oz -o "$output_vcf" \
        "$input_vcf" 2>/dev/null && \
    tabix -p vcf "$output_vcf" 2>/dev/null || {
        log_warn "日本人頻度フィルタリング失敗（元VCFを使用）"
        cp "$input_vcf" "$output_vcf"
        [[ -f "${input_vcf}.tbi" ]] && cp "${input_vcf}.tbi" "${output_vcf}.tbi"
        return 0
    }

    post_count=$(bcftools view -H "$output_vcf" 2>/dev/null | wc -l)
    local removed=$((pre_count - post_count))
    log_info "日本人頻度フィルタリング完了: ${pre_count} → ${post_count} (${removed}バリアント除外)"
}

###############################################################################
# フェーズ考慮型compound het検証
# WhatsHapフェージング結果を使用して、compound het候補ペアが
# トランス配置（異なるハプロタイプ上: 0|1 vs 1|0）であることを確認する。
#
# slivar compound-hets VCFからペアを抽出し、各ペアのGT情報を
# phased VCFと照合して TRANS/CIS/UNPHASED を判定する。
#
# 出力: TSV形式（GENE, CHROM1, POS1, GT1, CHROM2, POS2, GT2, PHASE_STATUS）
###############################################################################

validate_phased_compound_het() {
    local comphet_vcf="$1"
    local phased_vcf="$2"
    local output_tsv="$3"
    local proband_id="${4:-}"

    log_info "フェーズ考慮型compound het検証開始"

    if [[ ! -f "$comphet_vcf" ]]; then
        log_warn "Compound het VCFが見つかりません: $comphet_vcf"
        return 0
    fi

    if [[ ! -f "$phased_vcf" ]]; then
        log_warn "フェーズ済みVCFが見つかりません: $phased_vcf"
        # フェージング情報なし: 全てUNPHASEDとして出力
        echo -e "GENE\tCHROM\tPOS\tREF\tALT\tGT_PHASED\tHAPLOTYPE\tPHASE_STATUS" > "$output_tsv"
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$comphet_vcf" 2>/dev/null | \
            while IFS=$'\t' read -r chrom pos ref alt; do
                echo -e ".\t${chrom}\t${pos}\t${ref}\t${alt}\t.\t.\tUNPHASED"
            done >> "$output_tsv"
        return 0
    fi

    # Proband サンプルインデックスを特定
    local sample_idx=0
    if [[ -n "$proband_id" ]]; then
        local samples
        samples=$(bcftools query -l "$phased_vcf" 2>/dev/null)
        local idx=0
        while IFS= read -r s; do
            if [[ "$s" == "$proband_id" ]]; then
                sample_idx=$idx
                break
            fi
            idx=$((idx + 1))
        done <<< "$samples"
    fi

    echo -e "GENE\tCHROM\tPOS\tREF\tALT\tGT_PHASED\tHAPLOTYPE\tPHASE_STATUS\tPAIR_ID" > "$output_tsv"

    # CSQからSYMBOLフィールド位置を動的に取得（VEPバージョン非依存）
    local symbol_idx
    symbol_idx=$(_get_csq_field_index "$comphet_vcf" "SYMBOL" "4")
    log_info "CSQ SYMBOL位置: ${symbol_idx} (VCFヘッダーから動的取得)"

    # 全バリアントをTSVに出力 → awkで遺伝子グルーピングとtrans/cis判定
    # (bash while readの連続行仮定を廃止、遺伝子名でのグルーピング方式に変更)
    local tmp_variants="${output_tsv}.tmp"

    # バッチ方式: phased VCFから全GT情報を一括取得し、一時ファイルに保存
    # ループ内で毎回bcftools queryを呼ぶのではなく、事前に全位置のGTを取得
    local phased_gt_file="${output_tsv}.phased_gt"
    if [[ -n "$proband_id" ]]; then
        bcftools query -s "$proband_id" -f '%CHROM\t%POS\t[%GT]\n' "$phased_vcf" 2>/dev/null \
            > "$phased_gt_file"
    else
        bcftools query -f '%CHROM\t%POS\t[%GT]\n' "$phased_vcf" 2>/dev/null \
            > "$phased_gt_file"
    fi

    # compound het VCFから全バリアント情報を取得し、awkでphased GTと結合
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ\n' "$comphet_vcf" 2>/dev/null | \
    awk -F'\t' -v OFS='\t' -v sym_idx="$symbol_idx" -v gt_file="$phased_gt_file" '
    BEGIN {
        # phased GT情報を連想配列に読み込み (CHROM:POS -> GT)
        while ((getline line < gt_file) > 0) {
            split(line, f, "\t")
            key = f[1] ":" f[2]
            gt_map[key] = f[3]
        }
        close(gt_file)
    }
    {
        chrom = $1; pos = $2; ref = $3; alt = $4; csq = $5

        # CSQからSYMBOLを動的位置で抽出（最初のトランスクリプト）
        split(csq, transcripts, ",")
        split(transcripts[1], fields, "|")
        gene = fields[sym_idx]
        if (gene == "") gene = "."

        # phased GTを連想配列から参照
        key = chrom ":" pos
        gt_info = (key in gt_map) ? gt_map[key] : "."

        # ハプロタイプ判定: 0|1->HAP_B, 1|0->HAP_A, unphased->UNKNOWN
        haplotype = "UNKNOWN"
        if (gt_info == "0|1") haplotype = "HAP_B"
        else if (gt_info == "1|0") haplotype = "HAP_A"

        print gene, chrom, pos, ref, alt, gt_info, haplotype
    }
    ' > "$tmp_variants"

    rm -f "$phased_gt_file"

    # 遺伝子名でグルーピングしてペア判定 (同一遺伝子内の全組み合わせ N choose 2)
    # awkで同一遺伝子のバリアントを配列に蓄積し、遺伝子が変わったタイミングで全ペアを生成
    local pair_id=0
    sort -t$'\t' -k1,1 -k2,2V -k3,3n "$tmp_variants" | \
    awk -F'\t' -v OFS='\t' '
    function flush_gene(    i, j, hap_i, hap_j, status, pid) {
        if (count < 2) { count = 0; return }
        for (i = 1; i <= count; i++) {
            for (j = i + 1; j <= count; j++) {
                pair_id++
                hap_i = hap_arr[i]
                hap_j = hap_arr[j]
                status = "UNPHASED"
                if (hap_i != "UNKNOWN" && hap_j != "UNKNOWN") {
                    if (hap_i != hap_j) { status = "TRANS" }
                    else { status = "CIS" }
                }
                print lines[i], status, pair_id
                print lines[j], status, pair_id
            }
        }
        count = 0
    }
    BEGIN { pair_id = 0; count = 0; cur_gene = "" }
    {
        gene = $1
        if (gene != cur_gene) {
            flush_gene()
            cur_gene = gene
        }
        if (gene == "." || gene == "") { next }
        count++
        lines[count] = $0
        hap_arr[count] = $7
    }
    END { flush_gene() }
    ' >> "$output_tsv"
    pair_id=$(awk -F'\t' '{print $NF}' "$output_tsv" | sort -n | tail -1)
    pair_id=${pair_id:-0}

    rm -f "$tmp_variants"

    # 統計出力
    local trans_count cis_count unphased_count total_pairs
    trans_count=$(grep -c "TRANS" "$output_tsv" 2>/dev/null || echo "0")
    cis_count=$(grep -c $'\tCIS\t' "$output_tsv" 2>/dev/null || echo "0")
    unphased_count=$(grep -c "UNPHASED" "$output_tsv" 2>/dev/null || echo "0")
    total_pairs=$((pair_id))

    # TRANS（真のcompound het）のみ: 合計/2 = ペア数
    trans_count=$((trans_count / 2))
    cis_count=$((cis_count / 2))
    unphased_count=$((unphased_count / 2))

    log_info "フェーズ検証完了: ${total_pairs}ペア中 TRANS=${trans_count} CIS=${cis_count} UNPHASED=${unphased_count}"
    log_info "  TRANS = 真のcompound het（異なるハプロタイプ）"
    log_info "  CIS = 偽のcompound het（同一ハプロタイプ）→ 除外推奨"
}
