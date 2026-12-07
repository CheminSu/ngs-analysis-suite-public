#!/bin/bash
#===============================================================================
# NGS Pipeline - Utility Functions Module
# 共通ユーティリティ関数
#===============================================================================

#===============================================================================
#                    ログ関数
#===============================================================================

log_info()  { echo -e "\033[34m[INFO]\033[0m $1"; }
log_step()  { echo -e "\n\033[32m=== $1 ===\033[0m"; }
log_warn()  { echo -e "\033[33m[WARN]\033[0m $1"; }
log_error() { echo -e "\033[31m[ERROR]\033[0m $1"; }
log_done()  { echo -e "\033[32m[DONE]\033[0m $1"; }
log_debug() { [[ "${DEBUG:-false}" == "true" ]] && echo -e "\033[90m[DEBUG]\033[0m $1"; }

#===============================================================================
#                    タイマー関数
#===============================================================================

start_timer() { date +%s; }
end_timer() { local start=$1; echo $(($(date +%s) - start)); }

format_time() {
    local secs=$1
    printf "%02d:%02d:%02d" $((secs/3600)) $(((secs%3600)/60)) $((secs%60))
}

# タイミング記録
TIMING_FILE=""
record_timing() {
    local step=$1 desc=$2 secs=$3
    [[ -n "$TIMING_FILE" ]] && echo -e "${step}\t${desc}\t$(format_time $secs)" >> "$TIMING_FILE"
}

#===============================================================================
#                    バリアントカウント
#===============================================================================

count_variants() {
    local vcf="$1"
    bcftools view -H "$vcf" 2>/dev/null | wc -l
}

#===============================================================================
#                    サンプルIDサニタイズ
#===============================================================================

sanitize_sample_id() {
    local input="$1"

    # 全角を半角に変換
    local output=$(echo "$input" | sed 'y/０１２３４５６７８９ＡＢＣＤＥＦＧＨＩＪＫＬＭＮＯＰＱＲＳＴＵＶＷＸＹＺａｂｃｄｅｆｇｈｉｊｋｌｍｎｏｐｑｒｓｔｕｖｗｘｙｚ/0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz/')

    # スペースをアンダースコアに
    output=$(echo "$output" | tr ' ' '_')

    # 許可文字以外を除去
    output=$(echo "$output" | sed 's/[^a-zA-Z0-9_.-]//g')

    if [[ "$input" != "$output" ]]; then
        log_warn "Sample ID sanitized: '$input' -> '$output'" >&2
    fi

    echo "$output"
}

#===============================================================================
#                    パス処理
#===============================================================================

# スペースを含むパスの安全な処理
setup_safe_path() {
    local original_path="$1"

    if [[ "$original_path" != *" "* ]]; then
        echo "$original_path"
        return 0
    fi

    log_warn "Path contains spaces: $original_path" >&2
    log_info "Creating symlink with safe path..." >&2

    local safe_name=$(basename "$original_path" | tr ' ' '_')
    local safe_path="/tmp/ngs_pipeline_${safe_name}_$$"

    rm -f "$safe_path" 2>/dev/null || true
    mkdir -p "$original_path"
    ln -s "$original_path" "$safe_path"

    log_info "Safe path created: $safe_path -> $original_path" >&2
    echo "$safe_path"
}

cleanup_safe_path() {
    local safe_path="$1"
    if [[ "$safe_path" == /tmp/ngs_pipeline_* ]]; then
        rm -f "$safe_path" 2>/dev/null || true
    fi
}

#===============================================================================
#                    Dockerマウント設定
#===============================================================================

setup_docker_mounts() {
    local original_path="$1"
    local base_mounts="${DOCKER_MOUNT_PATHS_BASE:--v $HOME:$HOME}"

    if [[ "$original_path" != *" "* ]]; then
        export DOCKER_MOUNT_PATHS="$base_mounts"
        export DOCKER_SAFE_OUTPUT_DIR="$original_path"
        return
    fi

    local safe_name=$(basename "$original_path" | tr ' ' '_' | tr -cd 'a-zA-Z0-9_.-')
    export DOCKER_SAFE_OUTPUT_DIR="/mnt/ngs_output_${safe_name}"
    export DOCKER_MOUNT_PATHS="$base_mounts -v \"$original_path\":\"$DOCKER_SAFE_OUTPUT_DIR\""

    log_info "Docker mount configured: '$original_path' -> '$DOCKER_SAFE_OUTPUT_DIR'"
}

#===============================================================================
#                    Conda環境
#===============================================================================

activate_conda() {
    local env_name=$1
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$env_name"
    log_info "Activated conda environment: $env_name"
}

#===============================================================================
#                    ステップスキップ判定
#===============================================================================

should_skip() {
    local step=$1

    # RESUME_FROMによるスキップ
    if [[ -n "$RESUME_FROM" ]]; then
        local step_num="${step%%[a-zA-Z]*}"
        local resume_num="${RESUME_FROM%%[a-zA-Z]*}"
        if [[ "$step_num" =~ ^[0-9]+$ && "$resume_num" =~ ^[0-9]+$ ]]; then
            (( step_num < resume_num )) && return 0
        fi
    fi

    # SKIP_STEPSによるスキップ
    [[ ",$SKIP_STEPS," == *",$step,"* ]] && return 0

    return 1
}

#===============================================================================
#                    GPU メモリ管理
#===============================================================================

get_gpu_memory_used() {
    nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "0"
}

wait_for_gpu_memory() {
    local max_wait=${1:-60}
    local target_mb=${2:-2000}
    local check_interval=5
    local waited=0

    log_info "Waiting for GPU memory cleanup (target: <${target_mb}MB, max: ${max_wait}s)..."

    while [[ $waited -lt $max_wait ]]; do
        local current_mem=$(get_gpu_memory_used)

        if [[ "$current_mem" =~ ^[0-9]+$ ]] && [[ $current_mem -lt $target_mb ]]; then
            log_info "GPU memory: ${current_mem}MB - OK"
            break
        fi

        log_info "GPU memory: ${current_mem}MB - waiting..."
        sleep $check_interval
        waited=$((waited + check_interval))
    done

    if [[ $waited -ge $max_wait ]]; then
        log_warn "GPU memory cleanup timeout after ${max_wait}s"
    fi
}

cleanup_gpu_memory() {
    local description=${1:-"between operations"}
    log_info "GPU memory cleanup ${description}..."
    sync
    docker container prune -f 2>/dev/null || true
    sleep 3
    wait_for_gpu_memory 45 2000
    sleep 2
    sync
    log_info "GPU memory cleanup completed (current: $(get_gpu_memory_used)MB)"
}

cleanup_gpu_memory_light() {
    log_info "Light GPU memory cleanup..."
    sync
    sleep 3
}

#===============================================================================
#                    ファイル圧縮
#===============================================================================

fast_bgzip() {
    local input_file="$1"
    local output_file="${input_file}.gz"
    local threads="${BGZIP_THREADS:-4}"

    sync

    if command -v pigz &>/dev/null; then
        pigz -c -p $threads "$input_file" > "${input_file}.tmp.gz" && \
        mv "${input_file}.tmp.gz" "$output_file"
    else
        bgzip -@ $threads -f "$input_file"
    fi

    # 整合性確認
    if ! gzip -t "$output_file" 2>/dev/null; then
        log_warn "Compressed file may be corrupted, retrying with single thread..."
        gunzip -c "$output_file" > "$input_file" 2>/dev/null || true
        bgzip -f "$input_file"
    fi
}

fast_gzip_verify() {
    local file="$1"

    if [[ "${SKIP_GZIP_VERIFY:-false}" == "true" ]]; then
        log_info "Skipping gzip verification (SKIP_GZIP_VERIFY=true)"
        return 0
    fi

    if command -v pigz &>/dev/null; then
        pigz -t -p $((${BGZIP_THREADS:-4} / 2)) "$file" 2>/dev/null
    else
        gzip -t "$file" 2>/dev/null
    fi
}
