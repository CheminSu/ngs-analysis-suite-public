#!/usr/bin/env bash
###############################################################################
# pipeline_common.sh - NGSパイプライン共通ユーティリティライブラリ
#
# 概要:
#   Trio/Singletonパイプラインで共通して使用されるユーティリティ関数群。
#   カラーコード定義、ロギング、タイマー、conda環境管理、bgzip、
#   ステップ制御、エラーハンドリング、ディスク容量チェック等を提供する。
#
# 使い方:
#   source /home/user/NGS/scripts/lib/pipeline_common.sh
#
# 依存関係:
#   - bash 4.0+
#   - coreutils (date, df, etc.)
#   - bgzip (htslib)
#   - conda (miniconda3)
#
# 注意:
#   - 本ライブラリは他のライブラリ (vep_utils.sh, pipeline_utils.sh) と
#     同時にsourceされる可能性があるため、全ての定義にガード条件を付与。
#   - readonly変数は二重定義時にエラーとなるため、定義済みチェック必須。
#
###############################################################################

# 二重読み込み防止ガード
if [[ -n "${_PIPELINE_COMMON_LOADED:-}" ]]; then
    return 0 2>/dev/null || true
fi
_PIPELINE_COMMON_LOADED=1

###############################################################################
# detect_hardware() - ハードウェア自動検出と表示
#
# CPU/メモリ/GPU/ディスク情報を検出し、最適化に使用する変数を設定する。
# 検出した変数は export される。
#
# 設定される変数:
#   TOTAL_CPUS, TOTAL_RAM_GB, AVAILABLE_RAM_GB, GPU_VRAM_MB, GPU_NAME,
#   NUM_GPUS_DETECTED, OUTPUT_DISK, REF_DISK, CPU_MODEL,
#   CPU_THREADS_PER_CORE, CPU_CORES_PER_SOCKET, USABLE_CPUS, USABLE_RAM_GB
###############################################################################

detect_hardware() {
    TOTAL_CPUS=$(nproc)
    TOTAL_RAM_GB=$(free -g | awk '/^Mem:/ {print $2}')
    AVAILABLE_RAM_GB=$(free -g | awk '/^Mem:/ {print $7}')
    GPU_VRAM_MB=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "0")
    GPU_NAME=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1 || echo "N/A")
    NUM_GPUS_DETECTED=$(nvidia-smi --list-gpus 2>/dev/null | wc -l || echo "0")

    # ディスク容量の確認（出力ディレクトリ用）
    OUTPUT_DISK=$(df -h "$(dirname "${OUTPUT_DIR:-/tmp}")" 2>/dev/null | tail -1 | awk '{print $4}' || echo "N/A")
    REF_DISK=$(df -h "${REF_BASE:-/data/extradrive3/reference}" 2>/dev/null | tail -1 | awk '{print $4}' || echo "N/A")

    # CPU詳細情報
    CPU_MODEL=$(lscpu 2>/dev/null | grep "Model name" | cut -d: -f2 | sed 's/^[[:space:]]*//' || echo "Unknown")
    CPU_THREADS_PER_CORE=$(lscpu 2>/dev/null | grep "Thread(s) per core" | awk '{print $4}' || echo "1")
    CPU_CORES_PER_SOCKET=$(lscpu 2>/dev/null | grep "Core(s) per socket" | awk '{print $4}' || echo "1")

    # Use 85% of CPUs to leave headroom for system
    USABLE_CPUS=$((TOTAL_CPUS * 85 / 100))
    [[ $USABLE_CPUS -lt 4 ]] && USABLE_CPUS=4

    # メモリ使用可能量の計算（システム用に20%を確保）
    USABLE_RAM_GB=$((AVAILABLE_RAM_GB * 80 / 100))
    [[ $USABLE_RAM_GB -lt 8 ]] && USABLE_RAM_GB=8

    # 変数をエクスポート
    export TOTAL_CPUS TOTAL_RAM_GB AVAILABLE_RAM_GB GPU_VRAM_MB GPU_NAME
    export NUM_GPUS_DETECTED OUTPUT_DISK REF_DISK CPU_MODEL
    export CPU_THREADS_PER_CORE CPU_CORES_PER_SOCKET USABLE_CPUS USABLE_RAM_GB

    # 詳細なハードウェア情報の表示
    echo "==============================================================================="
    echo " Hardware Detection & Auto-Optimization"
    echo "==============================================================================="
    echo " CPU Information:"
    echo "   Model:        ${CPU_MODEL}"
    echo "   Total Cores:  ${TOTAL_CPUS} cores"
    echo "   Threads/Core: ${CPU_THREADS_PER_CORE}"
    echo "   Cores/Socket: ${CPU_CORES_PER_SOCKET}"
    echo "   Usable CPUs:  ${USABLE_CPUS} cores (85% of total, reserved 15% for system)"
    echo ""
    echo " Memory Information:"
    echo "   Total RAM:    ${TOTAL_RAM_GB}GB"
    echo "   Available:    ${AVAILABLE_RAM_GB}GB"
    echo "   Usable RAM:   ${USABLE_RAM_GB}GB (80% of available, reserved 20% for system)"
    echo ""
    echo " GPU Information:"
    if [[ "$GPU_VRAM_MB" != "0" && "$GPU_VRAM_MB" != "" ]]; then
        echo "   GPU Model:    ${GPU_NAME}"
        echo "   VRAM:        ${GPU_VRAM_MB}MB ($(($GPU_VRAM_MB / 1024))GB)"
        echo "   GPUs Found:  ${NUM_GPUS_DETECTED}"
    else
        echo "   GPU:         Not detected (CPU-only mode)"
    fi
    echo ""
    echo " Disk Space:"
    echo "   Output Disk:  ${OUTPUT_DISK} available"
    echo "   Reference:    ${REF_DISK} available"
    echo "==============================================================================="
}

###############################################################################
# load_preset_fields() - VEP dbNSFP アノテーションプリセット読み込み
#
# プリセット名(MINIMAL/STANDARD/COMPREHENSIVE)に応じて
# VEP_DBNSFP_FIELDS, VEP_DBNSFP_GENE_FIELDS を設定する。
#
# 依存変数: VEP_CONFIG_DIR
###############################################################################

load_preset_fields() {
    local preset="$1"
    local variant_file=""
    local gene_file=""

    case "$preset" in
        MINIMAL)
            variant_file="$VEP_CONFIG_DIR/dbnsfp_variant_minimal.txt"
            gene_file="$VEP_CONFIG_DIR/dbnsfp_gene_minimal.txt"
            ;;
        STANDARD)
            variant_file="$VEP_CONFIG_DIR/dbnsfp_variant_standard.txt"
            gene_file="$VEP_CONFIG_DIR/dbnsfp_gene_standard.txt"
            ;;
        COMPREHENSIVE)
            variant_file="$VEP_CONFIG_DIR/dbnsfp_variant_all_fields.txt"
            gene_file="$VEP_CONFIG_DIR/dbnsfp_gene_all_fields.txt"
            ;;
    esac

    if [[ -f "$variant_file" ]]; then
        VEP_DBNSFP_FIELDS=$(cat "$variant_file")
    else
        VEP_DBNSFP_FIELDS="REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,MetaRNN_score,MetaRNN_pred,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred"
    fi

    if [[ -f "$gene_file" ]]; then
        VEP_DBNSFP_GENE_FIELDS=$(cat "$gene_file")
    else
        VEP_DBNSFP_GENE_FIELDS="gnomAD_pLI,gnomAD_pRec,gnomAD_pNull,gnomAD_LOEUF,OMIM_id,MIM_phenotype_id,Disease_description,HPO_id,HPO_name,Essential_gene,GO_biological_process"
    fi

    SKIP_DBNSFP_GENE=false
}

###############################################################################
# カラーコード定義（readonly + 衝突防止）
# 他ライブラリ (vep_utils.sh, pipeline_utils.sh) と重複しても安全
###############################################################################

if [[ -z "${COLOR_RED:-}" ]]; then
    readonly COLOR_RED='\033[0;31m'
fi
if [[ -z "${COLOR_GREEN:-}" ]]; then
    readonly COLOR_GREEN='\033[0;32m'
fi
if [[ -z "${COLOR_YELLOW:-}" ]]; then
    readonly COLOR_YELLOW='\033[1;33m'
fi
if [[ -z "${COLOR_BLUE:-}" ]]; then
    readonly COLOR_BLUE='\033[0;34m'
fi
if [[ -z "${COLOR_CYAN:-}" ]]; then
    readonly COLOR_CYAN='\033[0;36m'
fi
if [[ -z "${COLOR_MAGENTA:-}" ]]; then
    readonly COLOR_MAGENTA='\033[0;35m'
fi
if [[ -z "${COLOR_BOLD:-}" ]]; then
    readonly COLOR_BOLD='\033[1m'
fi
if [[ -z "${COLOR_RESET:-}" ]]; then
    readonly COLOR_RESET='\033[0m'
fi

# ANSI エスケープシーケンス（パイプライン内のインライン使用向け）
# 既存パイプラインとの互換性のため、直接エスケープシーケンスも定義
_CLR_INFO='\033[34m'      # 青
_CLR_STEP='\033[32m'      # 緑
_CLR_WARN='\033[33m'      # 黄
_CLR_ERROR='\033[31m'     # 赤
_CLR_DONE='\033[32m'      # 緑
_CLR_SECTION='\033[1;36m' # 太字シアン
_CLR_RESET='\033[0m'

###############################################################################
# GUI対応ログ基盤
# GUI_MODE, GUI_LOG_FILE が設定されている場合、JSONログも出力
###############################################################################

# GUI連携変数のデフォルト値（パイプライン側で上書き可能）
: "${GUI_MODE:=false}"
: "${GUI_LOG_FILE:=}"
: "${GUI_PROGRESS_FILE:=}"
: "${GUI_CALLBACK_URL:=}"

# 内部関数: GUIログファイルへJSON出力
_log_to_gui() {
    local level="$1"
    local msg="$2"
    local timestamp
    timestamp=$(date '+%Y-%m-%d %H:%M:%S')

    if [[ "$GUI_MODE" == "true" ]] && [[ -n "$GUI_LOG_FILE" ]]; then
        # JSONインジェクション防止: ダブルクォートとバックスラッシュをエスケープ
        local safe_msg="${msg//\\/\\\\}"
        safe_msg="${safe_msg//\"/\\\"}"
        safe_msg="${safe_msg//$'\n'/\\n}"
        safe_msg="${safe_msg//$'\r'/}"
        echo "{\"timestamp\":\"$timestamp\",\"level\":\"$level\",\"message\":\"$safe_msg\"}" >> "$GUI_LOG_FILE"
    fi
}

###############################################################################
# ロギング関数
#
# パイプラインのメインログ出力。標準出力 + GUI連携。
# 既存パイプラインの log_info/log_step/log_warn/log_error/log_done と完全互換。
###############################################################################

log_info() {
    echo -e "${_CLR_INFO}[INFO]${_CLR_RESET} $1"
    _log_to_gui "INFO" "$1"
}

log_step() {
    echo -e "\n${_CLR_STEP}=== $1 ===${_CLR_RESET}"
    _log_to_gui "STEP" "$1"
}

log_warn() {
    echo -e "${_CLR_WARN}[WARN]${_CLR_RESET} $1"
    _log_to_gui "WARN" "$1"
}

log_error() {
    echo -e "${_CLR_ERROR}[ERROR]${_CLR_RESET} $1"
    _log_to_gui "ERROR" "$1"
}

log_done() {
    echo -e "${_CLR_DONE}[DONE]${_CLR_RESET} $1"
    _log_to_gui "DONE" "$1"
}

# セクション区切り表示（大きなステップの開始時に使用）
log_section() {
    echo ""
    echo -e "${_CLR_SECTION}===============================================================================${_CLR_RESET}"
    echo -e "${_CLR_SECTION} $1${_CLR_RESET}"
    echo -e "${_CLR_SECTION}===============================================================================${_CLR_RESET}"
    _log_to_gui "SECTION" "$1"
}

###############################################################################
# GUI進捗・コールバック関数
###############################################################################

# GUI進捗ファイルの更新（JSONインジェクション防止付き）
update_gui_progress() {
    local step="$1"
    local status="$2"
    local progress="$3"
    local message="${4:-}"

    if [[ "$GUI_MODE" == "true" ]] && [[ -n "$GUI_PROGRESS_FILE" ]]; then
        local timestamp
        timestamp=$(date '+%Y-%m-%d %H:%M:%S')
        # JSONインジェクション防止
        local safe_step="${step//\\/\\\\}"
        safe_step="${safe_step//\"/\\\"}"
        safe_step="${safe_step//$'\n'/\\n}"
        local safe_status="${status//\\/\\\\}"
        safe_status="${safe_status//\"/\\\"}"
        safe_status="${safe_status//$'\n'/\\n}"
        local safe_message="${message//\\/\\\\}"
        safe_message="${safe_message//\"/\\\"}"
        safe_message="${safe_message//$'\n'/\\n}"
        echo "{\"timestamp\":\"$timestamp\",\"step\":\"$safe_step\",\"status\":\"$safe_status\",\"progress\":$progress,\"message\":\"$safe_message\"}" > "$GUI_PROGRESS_FILE"
    fi
}

# GUI完了コールバック送信（JSONインジェクション防止付き）
send_gui_callback() {
    local status="$1"
    local message="${2:-}"

    if [[ "$GUI_MODE" == "true" ]] && [[ -n "$GUI_CALLBACK_URL" ]]; then
        # セキュリティ: localhost/127.0.0.1 のみ許可（SSRF防止）
        if [[ ! "$GUI_CALLBACK_URL" =~ ^https?://localhost(:[0-9]+)?/ ]] && \
           [[ ! "$GUI_CALLBACK_URL" =~ ^https?://127\.0\.0\.1(:[0-9]+)?/ ]]; then
            log_warn "GUI_CALLBACK_URL が localhost 以外を指しています: $GUI_CALLBACK_URL (スキップ)"
            return 0
        fi

        # JSONインジェクション防止
        local safe_status="${status//\\/\\\\}"
        safe_status="${safe_status//\"/\\\"}"
        safe_status="${safe_status//$'\n'/\\n}"
        local safe_message="${message//\\/\\\\}"
        safe_message="${safe_message//\"/\\\"}"
        safe_message="${safe_message//$'\n'/\\n}"
        curl -s -X POST "$GUI_CALLBACK_URL" \
            -H "Content-Type: application/json" \
            -d "{\"status\":\"$safe_status\",\"message\":\"$safe_message\"}" &>/dev/null || true
    fi
}

###############################################################################
# タイマー関数
#
# 各ステップの実行時間を計測・記録するためのユーティリティ。
# TIMING_FILE が設定されていれば TSV形式で記録する。
###############################################################################

# タイマー開始（エポック秒を返す）
start_timer() {
    date +%s
}

# タイマー終了（経過秒数を返す）
end_timer() {
    local start=$1
    echo $(($(date +%s) - start))
}

# 秒数を HH:MM:SS 形式にフォーマット
format_time() {
    local secs=$1
    printf "%02d:%02d:%02d" $((secs / 3600)) $(((secs % 3600) / 60)) $((secs % 60))
}

# ステップのタイミングをファイルに記録
# 使用前に TIMING_FILE 変数を設定すること
# TIMING_FILE はパイプライン側で初期化される
: "${TIMING_FILE:=}"

record_timing() {
    local step=$1
    local desc=$2
    local secs=$3
    if [[ -n "$TIMING_FILE" ]]; then
        echo -e "${step}\t${desc}\t$(format_time "$secs")" >> "$TIMING_FILE"
    fi
}

###############################################################################
# バリアントカウント
###############################################################################

# VCFファイル中のバリアント数を返す
count_variants() {
    bcftools view -H "$1" 2>/dev/null | wc -l
}

###############################################################################
# activate_conda() - Conda環境の安全なアクティベーション
#
# conda activate スクリプトは未定義変数を参照するため set +u ガードが必須。
# アクティベーション後に元の set -u 状態を復元する。
###############################################################################

activate_conda() {
    local env_name=$1

    if [[ -z "$env_name" ]]; then
        log_error "activate_conda: 環境名が指定されていません"
        return 1
    fi

    # conda activate は未定義変数を参照するため set +u が必要
    local _prev_u=""
    if [[ "$-" == *u* ]]; then
        _prev_u=1
        set +u
    fi

    # conda初期化（冪等: 既に初期化済みでも安全）
    # shellcheck disable=SC1091
    source ~/miniconda3/etc/profile.d/conda.sh

    conda activate "$env_name"
    local _conda_rc=$?

    # set -u の状態を復元
    if [[ -n "$_prev_u" ]]; then
        set -u
    fi

    if [[ $_conda_rc -ne 0 ]]; then
        log_error "activate_conda: 環境 '$env_name' のアクティベーションに失敗しました"
        return 1
    fi

    log_info "Activated conda environment: $env_name"
}

###############################################################################
# fast_bgzip() - BGZF形式でのマルチスレッド圧縮
#
# 重要: pigz は標準gzip形式を出力し、tabix と非互換のため使用しない。
# 常に bgzip を使用してBGZF形式を保証する。
# 圧縮後に整合性チェックを行い、破損時はシングルスレッドでリトライする。
#
# 依存変数: BGZIP_THREADS (デフォルト: 4)
###############################################################################

fast_bgzip() {
    local input_file="$1"
    local output_file="${input_file}.gz"

    # bgzipスレッド数のデフォルト値
    local threads="${BGZIP_THREADS:-4}"

    # ファイルシステム同期を確保
    sync

    # 常にbgzipを使用（BGZF形式が必須: tabix互換性のため）
    # 注意: pigzは標準gzip形式を出力し、tabixと非互換なため使用しない
    bgzip -@ "$threads" -f "$input_file"

    # 圧縮ファイルの整合性確認
    if [[ -f "$output_file" ]] && ! gzip -t "$output_file" 2>/dev/null; then
        log_warn "圧縮ファイルが破損している可能性あり、シングルスレッドでリトライ..."
        bgzip -d -f "$output_file" 2>/dev/null || true
        bgzip -f "$input_file"
    fi
}

###############################################################################
# fast_gzip_verify() - gzip/BGZF圧縮ファイルの整合性検証
#
# SKIP_GZIP_VERIFY=true の場合はスキップ可能。
# pigzが利用可能な場合はマルチスレッドで高速検証。
#
# 依存変数: SKIP_GZIP_VERIFY, USE_PIGZ, BGZIP_THREADS
###############################################################################

fast_gzip_verify() {
    local file="$1"

    if ${SKIP_GZIP_VERIFY:-false}; then
        log_info "gzip検証をスキップ (SKIP_GZIP_VERIFY=true)"
        return 0
    fi

    if ${USE_PIGZ:-true} && command -v pigz &>/dev/null; then
        # pigzで高速検証
        pigz -t -p $(("${BGZIP_THREADS:-4}" / 2)) "$file" 2>/dev/null
    else
        gzip -t "$file" 2>/dev/null
    fi
}

###############################################################################
# should_skip() - ステップスキップ判定（サブステップ対応）
#
# RESUME_FROM と SKIP_STEPS の両方を評価する。
# ステップ番号は数値部分で比較し、同一番号内ではサブステップ（a,b,c...）
# のアルファベット順で比較する。
#
# 例:
#   RESUME_FROM=3b  → ステップ 1, 2, 3a はスキップ。3b以降は実行。
#   SKIP_STEPS="5,7" → ステップ 5 と 7 はスキップ。
#
# 依存変数: RESUME_FROM, SKIP_STEPS
###############################################################################

should_skip() {
    local step=$1

    # RESUME_FROM によるスキップ判定
    if [[ -n "${RESUME_FROM:-}" ]]; then
        # ステップ番号とサブステップサフィックスを分離
        local step_num="${step%%[a-zA-Z]*}"
        local step_suffix="${step#"$step_num"}"
        local resume_num="${RESUME_FROM%%[a-zA-Z]*}"
        local resume_suffix="${RESUME_FROM#"$resume_num"}"

        if [[ "$step_num" =~ ^[0-9]+$ && "$resume_num" =~ ^[0-9]+$ ]]; then
            # メインステップ番号で比較
            (( step_num < resume_num )) && return 0
            # 同じステップ番号の場合、サブステップ（a,b,c...）を比較
            if (( step_num == resume_num )); then
                [[ "$step_suffix" < "$resume_suffix" ]] && return 0
            fi
        fi
    fi

    # SKIP_STEPS リストによるスキップ判定
    [[ ",$SKIP_STEPS," == *",$step,"* ]] && return 0

    return 1
}

###############################################################################
# cleanup_on_error() - エラー発生時のトラップハンドラ
#
# パイプラインでエラーが発生した際に呼び出される。
# エラー情報をログに記録し、一時ファイルの片付けを行う。
# パイプライン側で追加のクリーンアップが必要な場合は、
# _PIPELINE_CLEANUP_HOOK を設定して拡張可能。
#
# 使い方:
#   trap cleanup_on_error ERR
#   # または
#   trap 'cleanup_on_error $?' ERR
###############################################################################

# クリーンアップ進行中フラグ（二重実行防止）
_CLEANUP_IN_PROGRESS=false

cleanup_on_error() {
    local exit_code=${1:-$?}

    # 二重実行を防止
    if $_CLEANUP_IN_PROGRESS; then
        return
    fi
    _CLEANUP_IN_PROGRESS=true

    log_error "==============================================================================="
    log_error "パイプラインエラー発生"
    log_error "  終了コード: $exit_code"
    log_error "  タイムスタンプ: $(date '+%Y-%m-%d %H:%M:%S')"
    if [[ -n "${CURRENT_STEP:-}" ]]; then
        log_error "  実行中のステップ: $CURRENT_STEP"
    fi
    log_error "==============================================================================="

    # リソースモニターの停止
    stop_resource_monitor 2>/dev/null || true

    # パイプライン固有のクリーンアップフック
    if declare -f _PIPELINE_CLEANUP_HOOK &>/dev/null; then
        log_info "パイプライン固有のクリーンアップを実行中..."
        _PIPELINE_CLEANUP_HOOK "$exit_code" || true
    fi

    # GPU Dockerコンテナのクリーンアップ（利用可能な場合）
    if command -v docker &>/dev/null; then
        docker container prune -f 2>/dev/null || true
    fi

    # GUIへエラー通知
    if [[ "$GUI_MODE" == "true" ]]; then
        update_gui_progress "${CURRENT_STEP:-unknown}" "error" 0 "Pipeline error: exit code $exit_code"
        send_gui_callback "error" "Pipeline failed at step ${CURRENT_STEP:-unknown} with exit code $exit_code"
    fi

    _CLEANUP_IN_PROGRESS=false
}

###############################################################################
# check_disk_space() - ディスク容量チェック
#
# 指定ディレクトリの空き容量が必要量以上であることを確認する。
# 不足している場合はエラーログを出力して return 1。
#
# 引数:
#   $1 - 必要な空き容量 (GB)
#   $2 - チェック対象ディレクトリ (デフォルト: カレントディレクトリ)
#
# 使い方:
#   check_disk_space 50 "$OUTPUT_DIR" || { log_error "ディスク容量不足"; exit 1; }
###############################################################################

check_disk_space() {
    local required_gb="${1:-10}"
    local target_dir="${2:-.}"

    # ディレクトリが存在しない場合は親ディレクトリで確認
    if [[ ! -d "$target_dir" ]]; then
        target_dir=$(dirname "$target_dir")
    fi

    local available_kb
    available_kb=$(df -k "$target_dir" 2>/dev/null | tail -1 | awk '{print $4}')

    if [[ -z "$available_kb" ]]; then
        log_warn "ディスク容量の取得に失敗しました: $target_dir"
        return 0  # 取得失敗時は処理を続行
    fi

    local available_gb=$((available_kb / 1024 / 1024))

    if [[ "$available_gb" -lt "$required_gb" ]]; then
        log_error "ディスク容量不足: 必要 ${required_gb}GB, 利用可能 ${available_gb}GB (パス: $target_dir)"
        return 1
    fi

    log_info "ディスク容量確認: ${available_gb}GB 利用可能 (必要: ${required_gb}GB, パス: $target_dir)"
    return 0
}

###############################################################################
# GPU メモリ管理関数群
###############################################################################

# 現在のGPUメモリ使用量 (MB) を取得
get_gpu_memory_used() {
    nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "0"
}

# GPUメモリが指定値以下になるまで待機
# 引数: $1=最大待機秒数(デフォルト30), $2=目標MB(デフォルト3000)
wait_for_gpu_memory() {
    local max_wait=${1:-30}
    local target_mb=${2:-3000}
    local check_interval=2
    local waited=0

    log_info "GPUメモリ解放待ち (目標: <${target_mb}MB, 最大: ${max_wait}秒)..."

    while [[ $waited -lt $max_wait ]]; do
        local current_mem
        current_mem=$(get_gpu_memory_used)

        if [[ "$current_mem" =~ ^[0-9]+$ ]] && [[ $current_mem -lt $target_mb ]]; then
            log_info "GPUメモリ: ${current_mem}MB - OK"
            return 0
        fi

        log_info "GPUメモリ: ${current_mem}MB - 待機中..."
        sleep $check_interval
        waited=$((waited + check_interval))
    done

    log_warn "GPUメモリ解放タイムアウト (${max_wait}秒経過)"
    return 0  # タイムアウトでもパイプラインは継続
}

# GPUメモリの完全クリーンアップ（Dockerコンテナ停止 + 待機）
cleanup_gpu_memory() {
    local description=${1:-"between operations"}
    log_info "GPUメモリクリーンアップ ${description}..."
    sync
    docker container prune -f 2>/dev/null || true
    sleep 1
    wait_for_gpu_memory 20 3000
    sync
    log_info "GPUメモリクリーンアップ完了 (現在: $(get_gpu_memory_used)MB)"
}

# GPUメモリの軽量クリーンアップ（ステップ間の簡易チェック）
cleanup_gpu_memory_light() {
    log_info "GPUメモリ軽量チェック..."
    sync
    sleep 1
    local mem
    mem=$(get_gpu_memory_used)
    log_info "GPUメモリ: ${mem}MB"
}

###############################################################################
# 文字列サニタイズ・パス検証
###############################################################################

# サンプルIDのサニタイズ（全角→半角変換、無効文字除去）
sanitize_sample_id() {
    local input="$1"
    # 全角英数字を半角に変換
    local output
    output=$(echo "$input" | sed 'y/０１２３４５６７８９ＡＢＣＤＥＦＧＨＩＪＫＬＭＮＯＰＱＲＳＴＵＶＷＸＹＺａｂｃｄｅｆｇｈｉｊｋｌｍｎｏｐｑｒｓｔｕｖｗｘｙｚ/0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz/')
    # スペースをアンダースコアに変換
    output=$(echo "$output" | tr ' ' '_')
    # 英数字・アンダースコア・ドット・ハイフン以外を除去
    output=$(echo "$output" | sed 's/[^a-zA-Z0-9_.-]//g')

    if [[ "$input" != "$output" ]]; then
        log_warn "サンプルIDに無効な文字が含まれています: '$input' -> '$output'" >&2
    fi
    echo "$output"
}

# 安全なパスを設定（スペースや非ASCII文字を含むパスへのシンボリックリンク作成）
setup_safe_path() {
    local original_path="$1"

    # スペースまたは非ASCII文字の検出
    local has_space=false
    local has_nonascii=false

    [[ "$original_path" == *" "* ]] && has_space=true

    # 非ASCII文字の検出 (0x00-0x7F 範囲外のバイト)
    if echo "$original_path" | LC_ALL=C grep -q '[^[:print:][:space:]]' 2>/dev/null || \
       [[ "$original_path" =~ [^a-zA-Z0-9/_.:=-] && "$original_path" =~ [^[:print:]] ]] || \
       [[ $(echo "$original_path" | wc -c) -ne $(echo "$original_path" | LANG=C wc -c 2>/dev/null || echo "$original_path" | wc -c) ]]; then
        has_nonascii=true
    fi

    # マルチバイト文字の追加検出
    local ascii_only
    ascii_only=$(echo "$original_path" | tr -cd 'a-zA-Z0-9/_.:=-')
    if [[ "$ascii_only" != "$original_path" ]]; then
        if [[ "$original_path" =~ [^a-zA-Z0-9/_.:=\ -] ]]; then
            has_nonascii=true
        fi
    fi

    # パスが安全な場合はそのまま返す
    if ! $has_space && ! $has_nonascii; then
        echo "$original_path"
        return 0
    fi

    # 警告出力
    if $has_nonascii; then
        log_warn "パスに非ASCII文字（日本語等）が含まれています: $original_path" >&2
        log_warn "一部のツール (Manta等) が非ASCIIパスで失敗する可能性があります!" >&2
        log_info "ASCII安全なシンボリックリンクを作成中..." >&2
    elif $has_space; then
        log_warn "パスにスペースが含まれています: $original_path" >&2
        log_info "安全なシンボリックリンクを作成中..." >&2
    fi

    # ASCII安全なパス名を生成
    local base_name
    base_name=$(basename "$original_path")
    local safe_name
    safe_name=$(echo "$base_name" | sed 's/[^a-zA-Z0-9._-]/_/g' | tr -s '_')
    [[ -z "$safe_name" ]] && safe_name="ngs_output"

    local safe_path
    safe_path=$(mktemp -d "/tmp/ngs_pipeline_XXXXXXXXXX")
    local safe_link="${safe_path}/link"

    mkdir -p "$original_path"
    ln -s "$original_path" "$safe_link"

    log_info "安全なパスを作成: $safe_link -> $original_path" >&2
    echo "$safe_link"
}

# シンボリックリンクのクリーンアップ（mktemp -dで作成されたディレクトリを削除）
cleanup_safe_path() {
    local safe_path="$1"
    # mktemp -dで作成されたディレクトリ内のリンクの場合、親ディレクトリを削除
    local parent_dir
    parent_dir=$(dirname "$safe_path")
    if [[ "$parent_dir" == /tmp/ngs_pipeline_* ]]; then
        rm -rf "$parent_dir" 2>/dev/null || true
    elif [[ "$safe_path" == /tmp/ngs_pipeline_* ]]; then
        rm -rf "$safe_path" 2>/dev/null || true
    fi
}

# Dockerマウントパスの設定（配列ベース、スペースを含むパスへの対応）
# セキュリティ: OUTPUT_DIR を個別マウントとして追加（最小権限の原則）
setup_docker_mounts() {
    local original_path="$1"
    # 配列ベースのDockerマウント構築（eval排除、シェルインジェクション防止）
    DOCKER_MOUNT_ARGS=("${DOCKER_MOUNT_ARGS_BASE[@]}")
    DOCKER_SAFE_OUTPUT_DIR="$original_path"

    if [[ "$original_path" == *" "* ]]; then
        local safe_name
        safe_name=$(basename "$original_path" | tr ' ' '_' | tr -cd 'a-zA-Z0-9_.-')
        DOCKER_SAFE_OUTPUT_DIR="/mnt/ngs_output_${safe_name}"
        DOCKER_MOUNT_ARGS+=(-v "$original_path:$DOCKER_SAFE_OUTPUT_DIR")
        log_info "Dockerマウント設定: '$original_path' -> '$DOCKER_SAFE_OUTPUT_DIR'"
    else
        # OUTPUT_DIR を書き込み可能マウントとして追加
        DOCKER_MOUNT_ARGS+=(-v "$original_path:$original_path")
    fi
}

###############################################################################
# エラー記録ユーティリティ
###############################################################################

# パイプラインエラーの配列（パイプライン側で declare -a PIPELINE_ERRORS=() が必要）
record_error() {
    local step=${1:-"unknown"}
    local description=${2:-"Unknown error"}
    local timestamp
    timestamp=$(date '+%Y-%m-%d %H:%M:%S')

    # PIPELINE_ERRORS 配列が存在する場合のみ記録
    if declare -p PIPELINE_ERRORS &>/dev/null 2>&1; then
        PIPELINE_ERRORS+=("[$timestamp] Step $step: $description")
    fi

    log_error "ステップ $step でエラー: $description"
}

###############################################################################
# 監査ログ機能（セキュリティ・トレーサビリティ）
# 臨床解析の実行記録を不変ログとして保存する。
###############################################################################

# 監査ログファイルのパス（OUTPUT_DIR/audit_log.tsv）
: "${AUDIT_LOG_FILE:=}"

# 監査ログ初期化（パイプライン開始時に呼び出す）
init_audit_log() {
    local output_dir="${1:-${OUTPUT_DIR:-.}}"
    AUDIT_LOG_FILE="${output_dir}/audit_log.tsv"
    # サンプルIDのSHA256ハッシュ（プライバシー保護用識別子）
    local sample_hash="N/A"
    if [[ -n "${PROBAND_ID:-}" ]]; then
        sample_hash=$(echo -n "$PROBAND_ID" | sha256sum | cut -d' ' -f1)
    fi
    {
        echo -e "# NGS Pipeline Audit Log"
        echo -e "# Generated: $(date -Iseconds)"
        echo -e "# User: $(whoami)"
        echo -e "# Host: $(hostname)"
        echo -e "# PID: $$"
        echo -e "# Sample_Hash: ${sample_hash}"
        echo -e "TIMESTAMP\tEVENT\tSTEP\tDETAILS\tSTATUS\tELAPSED_SEC\tERROR_CODE"
    } > "$AUDIT_LOG_FILE"
    chmod 600 "$AUDIT_LOG_FILE"  # 臨床データ保護: 所有者のみ読み書き可能 (finalize時に444へ変更)
    AUDIT_START_EPOCH=$(date +%s)
    # ステップ開始時刻追跡用連想配列
    declare -gA _AUDIT_STEP_STARTS
    audit_log "PIPELINE_START" "init" "Pipeline initialized in ${output_dir}" "OK"
}

# 監査ログ記録（拡張スキーマ: elapsed_sec + error_code付き）
audit_log() {
    local event="$1"
    local step="${2:-N/A}"
    local details="${3:-}"
    local status="${4:-OK}"
    local error_code="${5:-}"
    if [[ -n "${AUDIT_LOG_FILE:-}" ]] && [[ -f "$AUDIT_LOG_FILE" ]]; then
        # TSVフィールド破壊を防止: タブ文字とニューライン文字をサニタイズ
        details="${details//$'\t'/ }"
        details="${details//$'\n'/ }"
        local elapsed=""
        if [[ -n "${AUDIT_START_EPOCH:-}" ]]; then
            elapsed=$(( $(date +%s) - AUDIT_START_EPOCH ))
        fi
        # flock でファイルロック（並行パイプライン実行時のデータ競合防止）
        (
            flock -w 5 200 2>/dev/null || echo "[WARN] audit_log: flock取得失敗" >&2
            echo -e "$(date -Iseconds)\t${event}\t${step}\t${details}\t${status}\t${elapsed}\t${error_code}" >> "$AUDIT_LOG_FILE"
        ) 200>"${AUDIT_LOG_FILE}.lock"
    fi
}

# 監査ステップ開始記録（連想配列でステップ番号をキー管理、eval不使用）
audit_step_start() {
    local step_name="$1"
    local step_num="${2:-0}"
    # ステップ番号のサニタイズ（英数字とアンダースコアのみ許可）
    step_num="${step_num//[^a-zA-Z0-9_]/}"
    [[ ${#_AUDIT_STEP_STARTS[@]} -eq 0 ]] 2>/dev/null || declare -gA _AUDIT_STEP_STARTS 2>/dev/null || true
    _AUDIT_STEP_STARTS["$step_num"]=$(date +%s)
    audit_log "STEP_START" "$step_name" "Step ${step_num} started" "RUNNING"
}

# 監査ステップ完了記録（連想配列から開始時刻を取得）
audit_step_end() {
    local step_name="$1"
    local step_num="${2:-0}"
    local status="${3:-OK}"
    local error_code="${4:-}"
    step_num="${step_num//[^a-zA-Z0-9_]/}"
    local step_elapsed=""
    if [[ -n "${_AUDIT_STEP_STARTS[$step_num]+x}" ]] 2>/dev/null; then
        step_elapsed=$(( $(date +%s) - ${_AUDIT_STEP_STARTS[$step_num]} ))
    fi
    audit_log "STEP_END" "$step_name" "Step ${step_num} completed (${step_elapsed:-?}s)" \
        "$status" "$error_code"
}

# 監査ログ終了（パイプライン完了時に呼び出す）
finalize_audit_log() {
    local exit_status="${1:-0}"
    if [[ -n "${AUDIT_LOG_FILE:-}" ]] && [[ -f "$AUDIT_LOG_FILE" ]]; then
        local total_elapsed=""
        if [[ -n "${AUDIT_START_EPOCH:-}" ]]; then
            total_elapsed=$(( $(date +%s) - AUDIT_START_EPOCH ))
        fi
        audit_log "PIPELINE_END" "finalize" \
            "Exit code: ${exit_status}, Total: ${total_elapsed:-?}s" \
            "$( [[ "$exit_status" -eq 0 ]] && echo "SUCCESS" || echo "FAILED" )" \
            "$exit_status"
        chmod 444 "$AUDIT_LOG_FILE"
        log_info "監査ログ保存完了: $AUDIT_LOG_FILE (${total_elapsed:-?}秒)"
    fi
}

###############################################################################
# 実行マニフェスト生成（来歴追跡）
# パイプライン実行の全パラメータ・ツールバージョンを記録する。
###############################################################################

generate_run_manifest() {
    local output_dir="${1:-${OUTPUT_DIR:-.}}"
    local manifest_file="${output_dir}/summary/run_manifest.json"
    mkdir -p "$output_dir/summary"

    # Collect tool versions
    local vep_version="unknown"
    local bcftools_version="unknown"
    local samtools_version="unknown"
    command -v vep &>/dev/null && vep_version=$(vep --help 2>&1 | head -1 || echo "unknown")
    command -v bcftools &>/dev/null && bcftools_version=$(bcftools --version 2>/dev/null | head -1 || echo "unknown")
    command -v samtools &>/dev/null && samtools_version=$(samtools --version 2>/dev/null | head -1 || echo "unknown")

    # Collect reference file checksums (pre-computed if available, else partial + size)
    local ref_md5="unknown"
    local ref_size="unknown"
    local _ref_path="${REF:-${REF_GENOME:-}}"
    if [[ -f "${_ref_path}" ]]; then
        ref_size=$(stat -c %s "$_ref_path" 2>/dev/null || echo "unknown")
        # 事前計算md5ファイルを優先（完全ハッシュ）
        if [[ -f "${_ref_path}.md5" ]]; then
            ref_md5=$(cut -d' ' -f1 "${_ref_path}.md5" 2>/dev/null || echo "unknown")
        else
            ref_md5="partial:$(head -c 1000 "$_ref_path" | md5sum | cut -d' ' -f1 2>/dev/null || echo "unknown")"
        fi
    fi

    cat > "$manifest_file" << MANIFEST_EOF
{
    "pipeline_version": "v6.1",
    "run_date": "$(date -Iseconds)",
    "run_user": "$USER",
    "hostname": "$(hostname)",
    "sample_ids": {
        "proband": "${PROBAND_ID:-unknown}",
        "father": "${FATHER_ID:-N/A}",
        "mother": "${MOTHER_ID:-N/A}"
    },
    "reference_genome": {
        "path": "${REF:-${REF_GENOME:-unknown}}",
        "md5": "$ref_md5",
        "size_bytes": "$ref_size"
    },
    "tool_versions": {
        "bcftools": "$bcftools_version",
        "samtools": "$samtools_version",
        "vep": "$vep_version",
        "python": "$(python3 --version 2>&1 | awk '{print $2}' || echo 'unknown')"
    },
    "databases": {
        "dbnsfp": "${DBNSFP:-${DBNSFP_DB:-unknown}}",
        "clinvar": "${CLINVAR_VCF:-unknown}",
        "hgmd": "${HGMD_VCF:-unknown}",
        "gnomad": "v4.1"
    },
    "configuration": {
        "preset": "${VEP_ANNOTATION_PRESET:-STANDARD}",
        "run_deepvariant": ${RUN_DEEPVARIANT:-true},
        "run_gatk": ${RUN_GATK:-true},
        "run_sv": ${RUN_SV_ANALYSIS:-true},
        "analysis_mode": "${ANALYSIS_MODE:-wgs}",
        "af_gnomad_max": ${AF_GNOMAD_MAX:-0.01},
        "min_dp": ${MIN_DP:-10},
        "gq_strict": ${GQ_STRICT:-20},
        "excel_mode": "${EXCEL_MODE:-standard}"
    },
    "hardware": {
        "cpu_count": ${TOTAL_CPUS:-0},
        "ram_gb": ${TOTAL_RAM_GB:-0},
        "gpu": "${GPU_NAME:-none}",
        "gpu_vram_mb": ${GPU_VRAM_MB:-0}
    }
}
MANIFEST_EOF

    chmod 600 "$manifest_file"
    log_info "Run manifest saved to: $manifest_file"
}

###############################################################################
# リソースバリデーション（実行前チェック）
# CPU・RAM・ディスクが最低要件を満たしているか確認する。
###############################################################################

validate_runtime_resources() {
    local min_cpus="${1:-4}"
    local min_ram_gb="${2:-16}"
    local min_disk_gb="${3:-50}"
    local errors=0

    log_section "ランタイムリソース検証"

    # CPU チェック
    if [[ ${USABLE_CPUS:-0} -lt $min_cpus ]]; then
        log_error "CPUコア不足: ${USABLE_CPUS:-0} (最低: ${min_cpus})"
        ((errors++))
    else
        log_info "CPU: ${USABLE_CPUS} コア (OK, 最低: ${min_cpus})"
    fi

    # RAM チェック
    if [[ ${USABLE_RAM_GB:-0} -lt $min_ram_gb ]]; then
        log_error "メモリ不足: ${USABLE_RAM_GB:-0}GB (最低: ${min_ram_gb}GB)"
        ((errors++))
    else
        log_info "RAM: ${USABLE_RAM_GB}GB (OK, 最低: ${min_ram_gb}GB)"
    fi

    # ディスク チェック
    if ! check_disk_space "$min_disk_gb" "${OUTPUT_DIR:-.}"; then
        ((errors++))
    fi

    if [[ $errors -gt 0 ]]; then
        log_error "リソース要件を満たしていません ($errors件の問題)"
        return 1
    fi

    log_done "リソースバリデーション完了"
    return 0
}

###############################################################################
# ACMG Secondary Findings v3.3 Extraction
#
# ACMG SF v3.3 推奨の84遺伝子に対して、VEP注釈済みVCFからバリアントを
# 抽出する。P/LPバリアントのみを別途抽出する。
#
# 引数:
#   $1 - 入力VCF (VEP注釈済み)
#   $2 - 出力ディレクトリ
#   $3 - サンプルID (デフォルト: sample)
#
# 出力:
#   acmg_sf/${sample}_acmg_sf.vcf.gz      - ACMG SF遺伝子の全バリアント
#   acmg_sf/${sample}_acmg_sf_PLP.vcf.gz  - ACMG SF遺伝子のP/LPバリアントのみ
#
# 戻り値: P/LPバリアント数 (標準出力)
###############################################################################

# ACMG SF v3.3 gene list (84 genes; Lee et al. Genet Med 2025;27:101454)
# v3.3 = v3.2 + ABCD1/CYP27A1/PLN。旧リストにあった AGL/CDH1/EPCAM/LAMP2/
# PYGM/SCN1A は公式SFリスト外のため除外、ACVRL1/CALM1-3/ENG/HNF1A/RBM20 を補完
ACMG_SF_GENES="ABCD1,ACTA2,ACTC1,ACVRL1,APC,APOB,ATP7B,BAG3,BMPR1A,BRCA1,BRCA2,BTD,CACNA1S,CALM1,CALM2,CALM3,CASQ2,COL3A1,CYP27A1,DES,DSC2,DSG2,DSP,ENG,FBN1,FLNC,GAA,GLA,HFE,HNF1A,KCNH2,KCNQ1,LDLR,LMNA,MAX,MEN1,MLH1,MSH2,MSH6,MUTYH,MYBPC3,MYH11,MYH7,MYL2,MYL3,NF2,OTC,PALB2,PCSK9,PKP2,PLN,PMS2,PRKAG2,PTEN,RB1,RBM20,RET,RPE65,RYR1,RYR2,SCN5A,SDHAF2,SDHB,SDHC,SDHD,SMAD3,SMAD4,STK11,TGFBR1,TGFBR2,TMEM127,TMEM43,TNNC1,TNNI3,TNNT2,TP53,TPM1,TRDN,TSC1,TSC2,TTN,TTR,VHL,WT1"

extract_acmg_secondary_findings() {
    local input_vcf="$1"
    local output_dir="$2"
    local sample_id="${3:-sample}"

    if [[ ! -f "$input_vcf" ]]; then
        log_warn "ACMG SF: Input VCF not found: $input_vcf"
        return 1
    fi

    mkdir -p "$output_dir/acmg_sf"
    local sf_vcf="$output_dir/acmg_sf/${sample_id}_acmg_sf.vcf.gz"
    local sf_plp_vcf="$output_dir/acmg_sf/${sample_id}_acmg_sf_PLP.vcf.gz"

    # CSQフィールドのSYMBOL位置を動的に取得
    local symbol_idx
    symbol_idx=$(bcftools view -h "$input_vcf" 2>/dev/null | \
        grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | \
        tr '|' '\n' | grep -n '^SYMBOL$' | cut -d: -f1)
    [[ -z "$symbol_idx" ]] && symbol_idx=4  # VEP defaultフォールバック

    # CSQ内のSYMBOLフィールドでACMG SF遺伝子を抽出（bcftools query + awk）
    local gene_pattern
    gene_pattern=$(echo "$ACMG_SF_GENES" | tr ',' '|')

    {
        bcftools view -h "$input_vcf"
        bcftools view -H "$input_vcf" 2>/dev/null | \
            awk -v idx="$symbol_idx" -v genes="$gene_pattern" '
            BEGIN { split(genes, g, "|"); for(i in g) geneset[g[i]]=1 }
            {
                n=split($8, info, ";");
                for(i=1; i<=n; i++) {
                    if(info[i] ~ /^CSQ=/) {
                        csq=substr(info[i], 5);
                        split(csq, transcripts, ",");
                        for(t in transcripts) {
                            split(transcripts[t], fields, "|");
                            if(fields[idx] in geneset) { print; next }
                        }
                    }
                }
            }'
    } | bgzip -c > "$sf_vcf" 2>/dev/null
    tabix -f -p vcf "$sf_vcf" 2>/dev/null

    # CSQ内のCLIN_SIGフィールドでP/LP抽出（conflicting/benign/uncertain除外）
    local clinsig_idx
    clinsig_idx=$(bcftools view -h "$input_vcf" 2>/dev/null | \
        grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | \
        tr '|' '\n' | grep -n '^CLIN_SIG$' | cut -d: -f1)
    [[ -z "$clinsig_idx" ]] && clinsig_idx=75  # VEP defaultフォールバック

    {
        bcftools view -h "$sf_vcf"
        bcftools view -H "$sf_vcf" 2>/dev/null | \
            awk -v cidx="$clinsig_idx" '
            {
                n=split($8, info, ";");
                for(i=1; i<=n; i++) {
                    if(info[i] ~ /^CSQ=/) {
                        csq=substr(info[i], 5);
                        split(csq, transcripts, ",");
                        for(t in transcripts) {
                            split(transcripts[t], fields, "|");
                            c=tolower(fields[cidx]);
                            if(c ~ /pathogenic/ && c !~ /benign/ && c !~ /conflicting/ && c !~ /uncertain/) {
                                print; next
                            }
                        }
                    }
                }
            }'
    } | bgzip -c > "$sf_plp_vcf" 2>/dev/null
    tabix -f -p vcf "$sf_plp_vcf" 2>/dev/null

    local sf_total
    sf_total=$(bcftools view -H "$sf_vcf" 2>/dev/null | wc -l || echo "0")
    local sf_plp
    sf_plp=$(bcftools view -H "$sf_plp_vcf" 2>/dev/null | wc -l || echo "0")

    log_info "ACMG SF v3.3: $sf_total variants in 84 genes, $sf_plp P/LP"

    # 臨床メタデータ付きレポート生成
    _generate_acmg_sf_report "$sf_vcf" "$output_dir/acmg_sf/${sample_id}_acmg_sf_report.tsv"

    echo "$sf_plp"
}

# ACMG SF v3.3 臨床メタデータレポート生成
_generate_acmg_sf_report() {
    local sf_vcf="$1"
    local report_file="$2"

    # ACMG SF opt-out チェック
    if [[ "${ACMG_SF_OPT_OUT:-false}" == "true" ]]; then
        log_info "ACMG SF報告: 患者opt-outにより二次的所見レポートをスキップ"
        echo -e "# ACMG SF v3.3 Report - OPT OUT by patient request" > "$report_file"
        return 0
    fi

    # 拡張ヘッダー（HGVS、actionability分類、日本語推奨、evidence level追加）
    {
        echo "# ACMG SF v3.3 Secondary Findings Report"
        echo "# Genome Build: GRCh38"
        echo "# Date: $(date -Iseconds)"
        echo -e "GENE\tCONDITION\tINHERITANCE\tACTIONABILITY\tVARIANT_CLASS\tHGVS_C\tHGVS_P\tCHROM\tPOS\tREF\tALT\tCLINVAR\tEVIDENCE_STARS\tRECOMMENDATION\tRECOMMENDATION_JP"
    } > "$report_file"

    # ACMG SF v3.3 遺伝子→疾患メタデータマッピング
    declare -A ACMG_META
    # Format: "Condition|Inheritance|Actionability(HIGH/MOD/LOW)|Recommendation_EN|Recommendation_JP"
    ACMG_META[BRCA1]="Hereditary breast/ovarian cancer|AD|HIGH|Cancer surveillance, risk-reducing surgery|がんサーベイランス、リスク低減手術"
    ACMG_META[BRCA2]="Hereditary breast/ovarian cancer|AD|HIGH|Cancer surveillance, risk-reducing surgery|がんサーベイランス、リスク低減手術"
    ACMG_META[TP53]="Li-Fraumeni syndrome|AD|HIGH|Comprehensive cancer surveillance|包括的がんサーベイランス"
    ACMG_META[LDLR]="Familial hypercholesterolemia|AD|HIGH|Lipid-lowering therapy, cardiovascular screening|脂質低下療法、心血管スクリーニング"
    ACMG_META[APOB]="Familial hypercholesterolemia|AD|HIGH|Lipid-lowering therapy|脂質低下療法"
    ACMG_META[PCSK9]="Familial hypercholesterolemia|AD|HIGH|Lipid-lowering therapy|脂質低下療法"
    ACMG_META[MLH1]="Lynch syndrome|AD|HIGH|Colonoscopy q1-2y from age 25|25歳から1-2年毎の大腸内視鏡"
    ACMG_META[MSH2]="Lynch syndrome|AD|HIGH|Colonoscopy q1-2y from age 25|25歳から1-2年毎の大腸内視鏡"
    ACMG_META[MSH6]="Lynch syndrome|AD|HIGH|Colonoscopy q1-2y from age 25|25歳から1-2年毎の大腸内視鏡"
    ACMG_META[PMS2]="Lynch syndrome|AD|HIGH|Colonoscopy q1-2y from age 25|25歳から1-2年毎の大腸内視鏡"
    ACMG_META[APC]="Familial adenomatous polyposis|AD|HIGH|Colonoscopy from age 10-15|10-15歳から大腸内視鏡"
    ACMG_META[MUTYH]="MUTYH-associated polyposis|AR|HIGH|Colonoscopy from age 25-30|25-30歳から大腸内視鏡"
    ACMG_META[RB1]="Retinoblastoma|AD|HIGH|Ophthalmologic exam from birth|出生時から眼科検査"
    ACMG_META[MEN1]="Multiple endocrine neoplasia type 1|AD|HIGH|Biochemical screening from age 5|5歳から生化学スクリーニング"
    ACMG_META[RET]="Multiple endocrine neoplasia type 2|AD|HIGH|Thyroid screening, consider thyroidectomy|甲状腺スクリーニング、甲状腺摘出検討"
    ACMG_META[VHL]="Von Hippel-Lindau syndrome|AD|HIGH|Annual surveillance from childhood|小児期から年次サーベイランス"
    ACMG_META[PTEN]="PTEN hamartoma tumor syndrome|AD|HIGH|Cancer surveillance from age 18|18歳からがんサーベイランス"
    ACMG_META[STK11]="Peutz-Jeghers syndrome|AD|HIGH|GI/cancer surveillance from age 8|8歳から消化管/がんサーベイランス"
    ACMG_META[NF2]="Neurofibromatosis type 2|AD|MOD|MRI surveillance from age 10|10歳からMRIサーベイランス"
    ACMG_META[WT1]="Wilms tumor|AD|HIGH|Renal ultrasound q3m until age 8|8歳まで3か月毎腎超音波"
    ACMG_META[SDHB]="Paraganglioma-pheochromocytoma|AD|MOD|Biochemical/imaging surveillance|生化学/画像サーベイランス"
    ACMG_META[SDHC]="Paraganglioma-pheochromocytoma|AD|MOD|Biochemical/imaging surveillance|生化学/画像サーベイランス"
    ACMG_META[SDHD]="Paraganglioma-pheochromocytoma|AD|MOD|Biochemical/imaging surveillance|生化学/画像サーベイランス"
    ACMG_META[SDHAF2]="Paraganglioma-pheochromocytoma|AD|MOD|Biochemical/imaging surveillance|生化学/画像サーベイランス"
    ACMG_META[TMEM127]="Pheochromocytoma|AD|MOD|Biochemical/imaging surveillance|生化学/画像サーベイランス"
    ACMG_META[MAX]="Pheochromocytoma|AD|MOD|Biochemical/imaging surveillance|生化学/画像サーベイランス"
    ACMG_META[FBN1]="Marfan syndrome|AD|HIGH|Echocardiography, aortic imaging|心エコー、大動脈画像診断"
    ACMG_META[TGFBR1]="Loeys-Dietz syndrome|AD|HIGH|Echocardiography, vascular imaging|心エコー、血管画像診断"
    ACMG_META[TGFBR2]="Loeys-Dietz syndrome|AD|HIGH|Echocardiography, vascular imaging|心エコー、血管画像診断"
    ACMG_META[SMAD3]="Loeys-Dietz syndrome|AD|MOD|Echocardiography, vascular imaging|心エコー、血管画像診断"
    ACMG_META[ACTA2]="Thoracic aortic aneurysm|AD|HIGH|Echocardiography, vascular imaging|心エコー、血管画像診断"
    ACMG_META[MYH11]="Thoracic aortic aneurysm|AD|HIGH|Echocardiography, vascular imaging|心エコー、血管画像診断"
    ACMG_META[COL3A1]="Vascular Ehlers-Danlos syndrome|AD|HIGH|Vascular surveillance|血管サーベイランス"
    ACMG_META[SMAD4]="Juvenile polyposis/HHT|AD|HIGH|GI surveillance, AVM screening|消化管サーベイランス、AVM検査"
    ACMG_META[BMPR1A]="Juvenile polyposis|AD|MOD|GI surveillance from age 15|15歳から消化管サーベイランス"
    ACMG_META[SCN5A]="Brugada/Long QT type 3|AD|HIGH|ECG, avoid QT-prolonging drugs|心電図、QT延長薬回避"
    ACMG_META[KCNH2]="Long QT syndrome type 2|AD|HIGH|ECG, avoid QT-prolonging drugs|心電図、QT延長薬回避"
    ACMG_META[KCNQ1]="Long QT syndrome type 1|AD|HIGH|ECG, avoid QT-prolonging drugs, beta-blockers|心電図、QT延長薬回避、β遮断薬"
    ACMG_META[RYR2]="CPVT|AD|HIGH|ECG, exercise testing, beta-blockers|心電図、運動負荷試験、β遮断薬"
    ACMG_META[CASQ2]="CPVT|AR|HIGH|ECG, exercise testing, beta-blockers|心電図、運動負荷試験、β遮断薬"
    ACMG_META[TRDN]="CPVT|AR|MOD|ECG, exercise testing|心電図、運動負荷試験"
    ACMG_META[MYBPC3]="Hypertrophic cardiomyopathy|AD|HIGH|Echocardiography from age 12|12歳から心エコー"
    ACMG_META[MYH7]="Hypertrophic cardiomyopathy|AD|HIGH|Echocardiography from age 12|12歳から心エコー"
    ACMG_META[MYL2]="Hypertrophic cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[MYL3]="Hypertrophic cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[TNNI3]="Hypertrophic cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[TNNT2]="Hypertrophic/Dilated cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[TPM1]="Hypertrophic cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[ACTC1]="Hypertrophic cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[PRKAG2]="HCM with Wolff-Parkinson-White|AD|MOD|ECG, echocardiography|心電図、心エコー"
    ACMG_META[LMNA]="Dilated cardiomyopathy/EDMD|AD|HIGH|ECG, echocardiography, consider ICD|心電図、心エコー、ICD検討"
    ACMG_META[FLNC]="Dilated/restrictive cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[TTN]="Dilated cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[DSP]="Arrhythmogenic cardiomyopathy|AD|MOD|ECG, echocardiography|心電図、心エコー"
    ACMG_META[DSC2]="Arrhythmogenic cardiomyopathy|AD|MOD|ECG, echocardiography|心電図、心エコー"
    ACMG_META[DSG2]="Arrhythmogenic cardiomyopathy|AD|MOD|ECG, echocardiography|心電図、心エコー"
    ACMG_META[PKP2]="Arrhythmogenic cardiomyopathy|AD|MOD|ECG, echocardiography|心電図、心エコー"
    ACMG_META[TMEM43]="Arrhythmogenic cardiomyopathy|AD|MOD|ECG, echocardiography|心電図、心エコー"
    ACMG_META[GLA]="Fabry disease|XL|HIGH|Enzyme replacement/chaperone therapy|酵素補充/シャペロン療法"
    ACMG_META[RPE65]="RPE65-related retinal dystrophy|AR|HIGH|Gene therapy evaluation (Luxturna)|遺伝子治療評価（ルクスターナ）"
    ACMG_META[HFE]="Hereditary hemochromatosis|AR|HIGH|Iron studies, phlebotomy|鉄代謝検査、瀉血療法"
    ACMG_META[ATP7B]="Wilson disease|AR|HIGH|Copper studies, chelation therapy|銅代謝検査、キレート療法"
    ACMG_META[BTD]="Biotinidase deficiency|AR|HIGH|Biotin supplementation|ビオチン補充"
    ACMG_META[OTC]="OTC deficiency|XL|HIGH|Dietary management, nitrogen scavengers|食事管理、窒素スカベンジャー"
    ACMG_META[RYR1]="Malignant hyperthermia susceptibility|AD|HIGH|Avoid triggering anesthetics|誘発麻酔薬回避"
    ACMG_META[CACNA1S]="Malignant hyperthermia susceptibility|AD|HIGH|Avoid triggering anesthetics|誘発麻酔薬回避"
    ACMG_META[PALB2]="Hereditary breast cancer|AD|HIGH|Cancer surveillance|がんサーベイランス"
    ACMG_META[TTR]="Hereditary transthyretin amyloidosis|AD|HIGH|Cardiac/neurologic monitoring, tafamidis|心/神経モニタリング、タファミジス"
    ACMG_META[TSC1]="Tuberous sclerosis|AD|HIGH|Multi-organ surveillance|多臓器サーベイランス"
    ACMG_META[TSC2]="Tuberous sclerosis|AD|HIGH|Multi-organ surveillance|多臓器サーベイランス"
    # v3.1/v3.2 追加遺伝子
    ACMG_META[BAG3]="Dilated cardiomyopathy|AD|MOD|Echocardiography, cardiac monitoring|心エコー、心モニタリング"
    ACMG_META[DES]="Desmin-related myopathy/cardiomyopathy|AD/AR|MOD|Echocardiography, CK monitoring|心エコー、CKモニタリング"
    ACMG_META[TNNC1]="Hypertrophic/Dilated cardiomyopathy|AD|MOD|Echocardiography|心エコー"
    ACMG_META[GAA]="Pompe disease|AR|HIGH|Enzyme replacement therapy evaluation|酵素補充療法評価"
    ACMG_META[CALM1]="Long QT syndrome/CPVT|AD|HIGH|ECG, avoid QT-prolonging drugs, beta-blockers|心電図、QT延長薬回避、β遮断薬"
    ACMG_META[CALM2]="Long QT syndrome/CPVT|AD|HIGH|ECG, avoid QT-prolonging drugs, beta-blockers|心電図、QT延長薬回避、β遮断薬"
    ACMG_META[CALM3]="Long QT syndrome/CPVT|AD|HIGH|ECG, avoid QT-prolonging drugs, beta-blockers|心電図、QT延長薬回避、β遮断薬"
    ACMG_META[RBM20]="Dilated cardiomyopathy|AD|MOD|Echocardiography, cardiac monitoring|心エコー、心モニタリング"
    ACMG_META[ACVRL1]="Hereditary hemorrhagic telangiectasia|AD|MOD|AVM screening (brain/lung/liver)|AVMスクリーニング（脳/肺/肝）"
    ACMG_META[ENG]="Hereditary hemorrhagic telangiectasia|AD|MOD|AVM screening (brain/lung/liver)|AVMスクリーニング（脳/肺/肝）"
    ACMG_META[HNF1A]="Maturity-onset diabetes of the young|AD|MOD|Glucose monitoring, sulfonylurea responsiveness|血糖モニタリング、SU薬反応性"
    # v3.3 追加遺伝子 (2025; Lee et al. GiM 27:101454)
    ACMG_META[ABCD1]="X-linked adrenoleukodystrophy|XL|HIGH|Adrenal function testing, brain MRI, consider HSCT|副腎機能検査、脳MRI、造血幹細胞移植検討"
    ACMG_META[CYP27A1]="Cerebrotendinous xanthomatosis|AR|HIGH|Chenodeoxycholic acid therapy|ケノデオキシコール酸療法"
    ACMG_META[PLN]="Arrhythmogenic/dilated/hypertrophic cardiomyopathy|AD|HIGH|ECG, echocardiography, consider ICD|心電図、心エコー、ICD検討"

    # CSQフィールド位置を動的に取得
    local sym_idx hgvsc_idx hgvsp_idx clinsig_idx clnrevstat_idx
    sym_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^SYMBOL$' | cut -d: -f1 | head -1)
    hgvsc_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^HGVSc$' | cut -d: -f1 | head -1)
    hgvsp_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^HGVSp$' | cut -d: -f1 | head -1)
    clinsig_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^CLIN_SIG$' | cut -d: -f1 | head -1)
    clnrevstat_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^ClinVar_CLNREVSTAT$' | cut -d: -f1 | head -1)
    [[ -z "$sym_idx" ]] && sym_idx=4
    [[ -z "$hgvsc_idx" ]] && hgvsc_idx=11
    [[ -z "$hgvsp_idx" ]] && hgvsp_idx=12
    [[ -z "$clinsig_idx" ]] && clinsig_idx=75
    [[ -z "$clnrevstat_idx" ]] && clnrevstat_idx=76

    # CANONICAL/MANE_SELECTフィールドのインデックスを取得
    local canonical_idx mane_idx
    canonical_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^CANONICAL$' | cut -d: -f1 | head -1)
    mane_idx=$(bcftools view -h "$sf_vcf" 2>/dev/null | grep '##INFO=<ID=CSQ' | grep -oP 'Format: \K[^"]+' | tr '|' '\n' | grep -n '^MANE_SELECT$' | cut -d: -f1 | head -1)
    [[ -z "$canonical_idx" ]] && canonical_idx=0
    [[ -z "$mane_idx" ]] && mane_idx=0

    # conflictingバリアント用の一時ファイル
    local conflicting_tmp
    conflicting_tmp=$(mktemp)

    # VCFからバリアントを抽出しメタデータと結合
    bcftools view -H "$sf_vcf" 2>/dev/null | while IFS=$'\t' read -r chrom pos _id ref alt _qual _filter info _rest; do
        local gene="" clinvar="" hgvsc="" hgvsp="" revstat=""
        # CSQフィールドから情報を抽出（CANONICAL=YES / MANE_SELECT優先）
        local csq_data=""
        if [[ "$info" =~ CSQ=([^;]+) ]]; then
            csq_data="${BASH_REMATCH[1]}"
            local selected_transcript=""
            # CANONICAL=YESまたはMANE_SELECTのトランスクリプトを優先選択
            if [[ "$canonical_idx" -gt 0 ]] || [[ "$mane_idx" -gt 0 ]]; then
                # まずMANE_SELECTを探す（最優先）
                if [[ "$mane_idx" -gt 0 ]]; then
                    selected_transcript=$(echo "$csq_data" | tr ',' '\n' | awk -F'|' -v midx="$mane_idx" '$midx != ""' | head -1)
                fi
                # MANE_SELECTがなければCANONICAL=YESを探す
                if [[ -z "$selected_transcript" ]] && [[ "$canonical_idx" -gt 0 ]]; then
                    selected_transcript=$(echo "$csq_data" | tr ',' '\n' | awk -F'|' -v cidx="$canonical_idx" '$cidx == "YES"' | head -1)
                fi
            fi
            # どちらも見つからなければ最初のトランスクリプトにフォールバック
            if [[ -z "$selected_transcript" ]]; then
                selected_transcript=$(echo "$csq_data" | tr ',' '\n' | head -1)
            fi
            gene=$(echo "$selected_transcript" | cut -d'|' -f"$sym_idx")
            hgvsc=$(echo "$selected_transcript" | cut -d'|' -f"$hgvsc_idx")
            hgvsp=$(echo "$selected_transcript" | cut -d'|' -f"$hgvsp_idx")
            clinvar=$(echo "$selected_transcript" | cut -d'|' -f"$clinsig_idx")
            revstat=$(echo "$selected_transcript" | cut -d'|' -f"$clnrevstat_idx")
        fi
        # ClinVar review status → stars変換
        local stars="0"
        case "$revstat" in
            *practice_guideline*) stars="4" ;;
            *reviewed_by_expert_panel*) stars="3" ;;
            *criteria_provided,_multiple_submitters*) stars="2" ;;
            *criteria_provided,_single_submitter*) stars="1" ;;
            *) stars="0" ;;
        esac

        local meta="${ACMG_META[$gene]:-Unknown condition|Unknown|MOD|Refer to genetics|遺伝カウンセリング紹介}"
        local condition inheritance actionability recommendation recommendation_jp
        IFS='|' read -r condition inheritance actionability recommendation recommendation_jp <<< "$meta"

        local clinvar_lower
        clinvar_lower=$(echo "$clinvar" | tr '[:upper:]' '[:lower:]')

        # conflicting_interpretations_of_pathogenicityは別セクションに振り分け
        if [[ "$clinvar_lower" == *"conflicting_interpretations_of_pathogenicity"* ]]; then
            echo -e "${gene}\t${condition}\t${inheritance}\t${actionability}\t${clinvar:-unknown}\t${hgvsc:-N/A}\t${hgvsp:-N/A}\t${chrom}\t${pos}\t${ref}\t${alt}\t${clinvar:-N/A}\t${stars}\t${recommendation}\t${recommendation_jp}" >> "$conflicting_tmp"
        else
            echo -e "${gene}\t${condition}\t${inheritance}\t${actionability}\t${clinvar:-unknown}\t${hgvsc:-N/A}\t${hgvsp:-N/A}\t${chrom}\t${pos}\t${ref}\t${alt}\t${clinvar:-N/A}\t${stars}\t${recommendation}\t${recommendation_jp}"
        fi
    done >> "$report_file" 2>/dev/null

    # Conflicting interpretationsセクションをレポート末尾に追記
    if [[ -s "$conflicting_tmp" ]]; then
        local conflicting_count
        conflicting_count=$(wc -l < "$conflicting_tmp")
        {
            echo ""
            echo "# === CONFLICTING INTERPRETATIONS SECTION (${conflicting_count} variants) ==="
            echo "# 以下のバリアントはClinVarで conflicting_interpretations_of_pathogenicity と判定されています。"
            echo "# 臨床的意義の確定には追加評価が必要です。"
            echo -e "GENE\tCONDITION\tINHERITANCE\tACTIONABILITY\tVARIANT_CLASS\tHGVS_C\tHGVS_P\tCHROM\tPOS\tREF\tALT\tCLINVAR\tEVIDENCE_STARS\tRECOMMENDATION\tRECOMMENDATION_JP"
            cat "$conflicting_tmp"
        } >> "$report_file"
        log_info "ACMG SF conflicting interpretations: ${conflicting_count} variants"
    fi
    rm -f "$conflicting_tmp"

    local report_count
    report_count=$(grep -cv '^#\|^$\|^GENE' "$report_file" || echo "0")
    log_info "ACMG SF臨床レポート: ${report_count} variants with clinical metadata (excluding conflicting)"
}

###############################################################################
# VUS Watchlist Generation
#
# VEP注釈済みVCFからVUS (Variants of Uncertain Significance) を
# 疾患関連遺伝子に限定して抽出する。再解析時の優先度付けに使用。
###############################################################################

generate_vus_watchlist() {
    local input_vcf="$1"
    local output_dir="$2"
    local sample_id="${3:-sample}"

    mkdir -p "$output_dir/vus_watchlist"
    local vus_file="$output_dir/vus_watchlist/${sample_id}_vus_watchlist.tsv"

    # Extract VUS in disease-associated genes (OMIM morbid)
    echo -e "CHROM\tPOS\tREF\tALT\tGENE\tCLINVAR\tHGVSc\tHGVSp\tDATE_EXTRACTED" > "$vus_file"

    # CSQフィールドからSYMBOL位置を動的に取得（VEPバージョン非依存）
    local sym_idx
    sym_idx=$(_get_csq_field_index "$input_vcf" "SYMBOL" 4)

    bcftools view -H "$input_vcf" 2>/dev/null | \
        grep -i "uncertain_significance" | \
        grep -iE "OMIM_morbid|disease_causing" | \
        awk -F'\t' -v date="$(date +%Y-%m-%d)" -v sidx="$sym_idx" '{
            gene="."
            clinvar="VUS"
            # INFOフィールド($8)からCSQ=...を探してパイプ区切りでSYMBOLを取得
            n = split($8, info, ";")
            for (i = 1; i <= n; i++) {
                if (info[i] ~ /^CSQ=/ || info[i] ~ /CSQ=/) {
                    sub(/.*CSQ=/, "", info[i])
                    # 最初のトランスクリプト（カンマ区切り）を使用
                    split(info[i], transcripts, ",")
                    split(transcripts[1], fields, "|")
                    if (sidx in fields && fields[sidx] != "") {
                        gene = fields[sidx]
                    }
                }
            }
            print $1"\t"$2"\t"$4"\t"$5"\t"gene"\t"clinvar"\t.\t.\t"date
        }' >> "$vus_file" 2>/dev/null

    local vus_count
    vus_count=$(tail -n +2 "$vus_file" | wc -l || echo "0")
    log_info "VUS Watchlist: $vus_count VUS in disease-associated genes"
}

###############################################################################
# GIABベンチマーク関数（品質管理・統計）
# GIAB真実セットとの比較でパイプライン精度を評価する。
###############################################################################

run_giab_benchmark() {
    local query_vcf="$1"
    local output_dir="$2"
    local giab_truth="${3:-}"
    local giab_bed="${4:-}"
    local benchmark_dir="${output_dir}/giab_benchmark"

    log_step "GIABベンチマーク"

    # GIAB真実セットのデフォルトパス
    : "${giab_truth:=${REF_BASE:-/data/extradrive3/reference}/giab/HG001_GRCh38_benchmark.vcf.gz}"
    : "${giab_bed:=${REF_BASE:-/data/extradrive3/reference}/giab/HG001_GRCh38_benchmark_regions.bed}"

    if [[ ! -f "$giab_truth" ]]; then
        log_warn "GIAB真実セットが見つかりません: $giab_truth (ベンチマークスキップ)"
        return 0
    fi

    mkdir -p "$benchmark_dir"

    if ! command -v bcftools &>/dev/null; then
        log_warn "bcftoolsが利用できません (GIABベンチマークスキップ)"
        return 0
    fi

    # truth VCFとquery VCFを正規化（multi-allelic分割 + 左詰め）
    # bcftools isec前にnormすることで、表現差異による偽FP/FNを低減
    local norm_truth="${benchmark_dir}/truth_norm.vcf.gz"
    local norm_query="${benchmark_dir}/query_norm.vcf.gz"

    log_info "VCF正規化中 (bcftools norm -m-both)..."
    bcftools norm -m-both -f "$REF" -Oz -o "$norm_truth" "$giab_truth" 2>/dev/null && \
        tabix -p vcf "$norm_truth" 2>/dev/null || {
        log_warn "truth VCF正規化失敗（元ファイルを使用）"
        norm_truth="$giab_truth"
    }
    bcftools norm -m-both -f "$REF" -Oz -o "$norm_query" "$query_vcf" 2>/dev/null && \
        tabix -p vcf "$norm_query" 2>/dev/null || {
        log_warn "query VCF正規化失敗（元ファイルを使用）"
        norm_query="$query_vcf"
    }

    # 高信頼度領域に限定 (-R bed) + ALTアレル完全一致 (-c none)
    local isec_args=(-p "${benchmark_dir}/isec_all" --nfiles=2 -c none)
    if [[ -f "$giab_bed" ]]; then
        isec_args+=(-R "$giab_bed")
        log_info "高信頼度領域BED使用: $giab_bed"
    else
        log_warn "GIAB高信頼度領域BEDが見つかりません: $giab_bed (全ゲノムで比較)"
    fi

    # メインisec: bcftools isecの出力（正規化済みVCFを使用）
    # 0000.vcf = truthのみ (FN), 0001.vcf = queryのみ (FP)
    # 0002.vcf = 共通(truth側), 0003.vcf = 共通(query側) → TP
    bcftools isec "${isec_args[@]}" "$norm_truth" "$norm_query" 2>/dev/null || {
        log_warn "GIABベンチマーク実行失敗"
        # 正規化一時ファイルのクリーンアップ
        rm -f "$norm_truth" "${norm_truth}.tbi" "$norm_query" "${norm_query}.tbi" 2>/dev/null
        return 0
    }

    # 全体統計
    local tp fp fn
    tp=$(bcftools view -H "${benchmark_dir}/isec_all/0002.vcf" 2>/dev/null | wc -l || echo 0)
    fp=$(bcftools view -H "${benchmark_dir}/isec_all/0001.vcf" 2>/dev/null | wc -l || echo 0)
    fn=$(bcftools view -H "${benchmark_dir}/isec_all/0000.vcf" 2>/dev/null | wc -l || echo 0)

    # Precision, Recall, F1を計算
    local precision recall f1
    precision=$(_calc_ratio "$tp" "$((tp + fp))")
    recall=$(_calc_ratio "$tp" "$((tp + fn))")
    f1=$(_calc_f1 "$precision" "$recall")

    log_info "GIABベンチマーク (全体): TP=${tp}, FP=${fp}, FN=${fn}"
    log_info "  Precision=${precision}, Recall=${recall}, F1=${f1}"

    # SNV/INDELを分離してベンチマーク
    local snv_tp=0 snv_fp=0 snv_fn=0
    local indel_tp=0 indel_fp=0 indel_fn=0

    snv_tp=$(bcftools view -H -v snps "${benchmark_dir}/isec_all/0002.vcf" 2>/dev/null | wc -l || echo 0)
    snv_fp=$(bcftools view -H -v snps "${benchmark_dir}/isec_all/0001.vcf" 2>/dev/null | wc -l || echo 0)
    snv_fn=$(bcftools view -H -v snps "${benchmark_dir}/isec_all/0000.vcf" 2>/dev/null | wc -l || echo 0)

    indel_tp=$(bcftools view -H -v indels "${benchmark_dir}/isec_all/0002.vcf" 2>/dev/null | wc -l || echo 0)
    indel_fp=$(bcftools view -H -v indels "${benchmark_dir}/isec_all/0001.vcf" 2>/dev/null | wc -l || echo 0)
    indel_fn=$(bcftools view -H -v indels "${benchmark_dir}/isec_all/0000.vcf" 2>/dev/null | wc -l || echo 0)

    local snv_prec snv_rec snv_f1 indel_prec indel_rec indel_f1
    snv_prec=$(_calc_ratio "$snv_tp" "$((snv_tp + snv_fp))")
    snv_rec=$(_calc_ratio "$snv_tp" "$((snv_tp + snv_fn))")
    snv_f1=$(_calc_f1 "$snv_prec" "$snv_rec")

    indel_prec=$(_calc_ratio "$indel_tp" "$((indel_tp + indel_fp))")
    indel_rec=$(_calc_ratio "$indel_tp" "$((indel_tp + indel_fn))")
    indel_f1=$(_calc_f1 "$indel_prec" "$indel_rec")

    log_info "  SNV:   TP=${snv_tp}, FP=${snv_fp}, FN=${snv_fn}, F1=${snv_f1}"
    log_info "  INDEL: TP=${indel_tp}, FP=${indel_fp}, FN=${indel_fn}, F1=${indel_f1}"

    # F1 95%信頼区間をWilson score法で計算（python3ヘルパー）
    # 注意: Wilson score法はF1スコアの厳密なCIではなく近似値です。
    # F1は二項分布に従わないため、厳密にはブートストラップ法が必要ですが、
    # 臨床QC指標としての使用には十分な精度です。
    local f1_ci_overall="" f1_ci_snv="" f1_ci_indel=""
    if command -v python3 &>/dev/null; then
        f1_ci_overall=$(python3 -c "
import math
def wilson_ci(p, n, z=1.96):
    if n == 0: return 'N/A'
    d = 1 + z*z/n
    c = p + z*z/(2*n)
    e = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n))
    lo = max(0, (c - e) / d)
    hi = min(1, (c + e) / d)
    return f'{lo:.4f}-{hi:.4f}'
tp,fp,fn=$tp,$fp,$fn
n=tp+fp+fn
if n>0:
    prec=tp/(tp+fp) if (tp+fp)>0 else 0
    rec=tp/(tp+fn) if (tp+fn)>0 else 0
    f1=2*prec*rec/(prec+rec) if (prec+rec)>0 else 0
    print(wilson_ci(f1, n))
else:
    print('N/A')
" 2>/dev/null || echo "N/A")
        f1_ci_snv=$(python3 -c "
import math
def wilson_ci(p, n, z=1.96):
    if n == 0: return 'N/A'
    d = 1 + z*z/n; c = p + z*z/(2*n); e = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n))
    return f'{max(0,(c-e)/d):.4f}-{min(1,(c+e)/d):.4f}'
tp,fp,fn=$snv_tp,$snv_fp,$snv_fn; n=tp+fp+fn
if n>0:
    prec=tp/(tp+fp) if (tp+fp)>0 else 0; rec=tp/(tp+fn) if (tp+fn)>0 else 0
    f1=2*prec*rec/(prec+rec) if (prec+rec)>0 else 0; print(wilson_ci(f1, n))
else: print('N/A')
" 2>/dev/null || echo "N/A")
        f1_ci_indel=$(python3 -c "
import math
def wilson_ci(p, n, z=1.96):
    if n == 0: return 'N/A'
    d = 1 + z*z/n; c = p + z*z/(2*n); e = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n))
    return f'{max(0,(c-e)/d):.4f}-{min(1,(c+e)/d):.4f}'
tp,fp,fn=$indel_tp,$indel_fp,$indel_fn; n=tp+fp+fn
if n>0:
    prec=tp/(tp+fp) if (tp+fp)>0 else 0; rec=tp/(tp+fn) if (tp+fn)>0 else 0
    f1=2*prec*rec/(prec+rec) if (prec+rec)>0 else 0; print(wilson_ci(f1, n))
else: print('N/A')
" 2>/dev/null || echo "N/A")
    fi
    log_info "  F1 95%CI: Overall=[${f1_ci_overall}] SNV=[${f1_ci_snv}] INDEL=[${f1_ci_indel}]"

    # JSON形式のサマリー出力
    cat > "$benchmark_dir/benchmark_summary.json" << BENCH_EOF
{
    "date": "$(date -Iseconds)",
    "query_vcf": "$query_vcf",
    "truth_vcf": "$giab_truth",
    "high_confidence_bed": "$giab_bed",
    "bed_used": $([ -f "$giab_bed" ] && echo "true" || echo "false"),
    "overall": {
        "TP": $tp, "FP": $fp, "FN": $fn,
        "precision": "$precision", "recall": "$recall", "F1": "$f1",
        "F1_95CI": "$f1_ci_overall"
    },
    "snv": {
        "TP": $snv_tp, "FP": $snv_fp, "FN": $snv_fn,
        "precision": "$snv_prec", "recall": "$snv_rec", "F1": "$snv_f1",
        "F1_95CI": "$f1_ci_snv"
    },
    "indel": {
        "TP": $indel_tp, "FP": $indel_fp, "FN": $indel_fn,
        "precision": "$indel_prec", "recall": "$indel_rec", "F1": "$indel_f1",
        "F1_95CI": "$f1_ci_indel"
    }
}
BENCH_EOF

    # ベンチマーク履歴の蓄積（前回比較用）
    local history_file="$benchmark_dir/benchmark_history.tsv"
    if [[ ! -f "$history_file" ]]; then
        echo -e "DATE\tCALLER\tOVERALL_F1\tSNV_F1\tINDEL_F1\tTP\tFP\tFN" > "$history_file"
    fi
    echo -e "$(date -Iseconds)\t${CALLER:-unknown}\t${f1}\t${snv_f1}\t${indel_f1}\t${tp}\t${fp}\t${fn}" >> "$history_file"

    # テキスト版も出力
    {
        echo "GIAB Benchmark Summary"
        echo "====================="
        echo "Date: $(date -Iseconds)"
        echo "Query VCF: $query_vcf"
        echo "Truth VCF: $giab_truth"
        echo "High-confidence BED: $giab_bed (used: $([ -f "$giab_bed" ] && echo "yes" || echo "no"))"
        echo ""
        echo "=== Overall ==="
        printf "TP: %d  FP: %d  FN: %d\n" "$tp" "$fp" "$fn"
        printf "Precision: %s  Recall: %s  F1: %s\n" "$precision" "$recall" "$f1"
        echo ""
        echo "=== SNV ==="
        printf "TP: %d  FP: %d  FN: %d\n" "$snv_tp" "$snv_fp" "$snv_fn"
        printf "Precision: %s  Recall: %s  F1: %s\n" "$snv_prec" "$snv_rec" "$snv_f1"
        echo ""
        echo "=== INDEL ==="
        printf "TP: %d  FP: %d  FN: %d\n" "$indel_tp" "$indel_fp" "$indel_fn"
        printf "Precision: %s  Recall: %s  F1: %s\n" "$indel_prec" "$indel_rec" "$indel_f1"
    } > "$benchmark_dir/benchmark_summary.txt"

    audit_log "GIAB_BENCHMARK" "benchmark" \
        "Overall:TP=${tp},FP=${fp},FN=${fn},F1=${f1};SNV_F1=${snv_f1};INDEL_F1=${indel_f1}" "OK"

    # 正規化一時ファイルのクリーンアップ
    rm -f "${benchmark_dir}/truth_norm.vcf.gz" "${benchmark_dir}/truth_norm.vcf.gz.tbi" 2>/dev/null
    rm -f "${benchmark_dir}/query_norm.vcf.gz" "${benchmark_dir}/query_norm.vcf.gz.tbi" 2>/dev/null
}

# ヘルパー: 比率を計算
_calc_ratio() {
    local num="$1"
    local denom="$2"
    if [[ "$denom" -gt 0 ]]; then
        echo "scale=4; $num / $denom" | bc 2>/dev/null || echo "N/A"
    else
        echo "N/A"
    fi
}

# ヘルパー: F1スコアを計算
_calc_f1() {
    local prec="$1"
    local rec="$2"
    if [[ "$prec" == "N/A" ]] || [[ "$rec" == "N/A" ]]; then
        echo "N/A"
        return
    fi
    local sum
    sum=$(echo "scale=4; $prec + $rec" | bc 2>/dev/null || echo "0")
    if [[ "$sum" != "0" ]] && [[ "$sum" != "0.0000" ]]; then
        echo "scale=4; 2 * $prec * $rec / $sum" | bc 2>/dev/null || echo "N/A"
    else
        echo "N/A"
    fi
}

###############################################################################
# Caller Concordance統計
# DeepVariant と GATK HaplotypeCaller の一致率を bcftools isec で計算する。
###############################################################################

calc_caller_concordance() {
    local dv_vcf="$1"
    local gatk_vcf="$2"
    local output_dir="$3"

    if [[ ! -f "$dv_vcf" ]] || [[ ! -f "$gatk_vcf" ]]; then
        log_warn "Caller concordance: 両VCFが必要 (DV=$dv_vcf, GATK=$gatk_vcf)"
        return 0
    fi

    mkdir -p "$output_dir/concordance"
    local conc_dir="$output_dir/concordance"

    bcftools isec -p "$conc_dir/isec" -c none "$dv_vcf" "$gatk_vcf" 2>/dev/null || {
        log_warn "Caller concordance計算失敗"
        return 0
    }

    local dv_only gatk_only both_dv
    dv_only=$(bcftools view -H "$conc_dir/isec/0000.vcf" 2>/dev/null | wc -l || echo 0)
    gatk_only=$(bcftools view -H "$conc_dir/isec/0001.vcf" 2>/dev/null | wc -l || echo 0)
    both_dv=$(bcftools view -H "$conc_dir/isec/0002.vcf" 2>/dev/null | wc -l || echo 0)

    local total_union=$((dv_only + gatk_only + both_dv))
    local concordance_rate="N/A"
    if [[ $total_union -gt 0 ]]; then
        concordance_rate=$(echo "scale=4; $both_dv / $total_union" | bc 2>/dev/null || echo "N/A")
    fi

    cat > "$conc_dir/concordance_summary.json" << CONC_EOF
{
    "date": "$(date -Iseconds)",
    "deepvariant_vcf": "$dv_vcf",
    "gatk_vcf": "$gatk_vcf",
    "deepvariant_only": $dv_only,
    "gatk_only": $gatk_only,
    "concordant": $both_dv,
    "total_union": $total_union,
    "concordance_rate": "$concordance_rate"
}
CONC_EOF

    log_info "Caller concordance: DV_only=$dv_only GATK_only=$gatk_only 一致=$both_dv 一致率=${concordance_rate}"
}

#===============================================================================
# Runtime Resource Monitoring
#===============================================================================

start_resource_monitor() {
    local output_file="${1:-${OUTPUT_DIR}/summary/resource_usage.tsv}"
    local interval="${2:-30}"
    mkdir -p "$(dirname "$output_file")"
    echo -e "TIMESTAMP\tRSS_GB\tAVAIL_RAM_GB\tCPU_USAGE\tGPU_UTIL\tGPU_MEM_MB" > "$output_file"

    (
        while true; do
            local ts=$(date '+%Y-%m-%d %H:%M:%S')
            local rss=$(free -g 2>/dev/null | awk '/^Mem:/ {print $3}' || echo "0")
            local avail=$(free -g 2>/dev/null | awk '/^Mem:/ {print $7}' || echo "0")
            local cpu=$(top -bn1 2>/dev/null | grep "Cpu(s)" | awk '{print $2}' || echo "0")
            local gpu_util="N/A"
            local gpu_mem="N/A"
            if command -v nvidia-smi &>/dev/null; then
                gpu_util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "N/A")
                gpu_mem=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "N/A")
            fi
            echo -e "${ts}\t${rss}\t${avail}\t${cpu}\t${gpu_util}\t${gpu_mem}" >> "$output_file"
            sleep "$interval"
        done
    ) &
    RESOURCE_MONITOR_PID=$!
    log_info "Resource monitor started (PID: $RESOURCE_MONITOR_PID, interval: ${interval}s)"
}

stop_resource_monitor() {
    if [[ -n "${RESOURCE_MONITOR_PID:-}" ]] && kill -0 "$RESOURCE_MONITOR_PID" 2>/dev/null; then
        kill "$RESOURCE_MONITOR_PID" 2>/dev/null
        wait "$RESOURCE_MONITOR_PID" 2>/dev/null || true
        log_info "Resource monitor stopped"
    fi
}

###############################################################################
# 関数のエクスポート
# サブシェルやバックグラウンドジョブからも利用可能にする
###############################################################################

export -f _log_to_gui
export -f log_info
export -f log_step
export -f log_warn
export -f log_error
export -f log_done
export -f log_section
export -f update_gui_progress
export -f send_gui_callback
export -f start_timer
export -f end_timer
export -f format_time
export -f record_timing
export -f count_variants
export -f activate_conda
export -f fast_bgzip
export -f fast_gzip_verify
export -f should_skip
export -f cleanup_on_error
export -f check_disk_space
export -f get_gpu_memory_used
export -f wait_for_gpu_memory
export -f cleanup_gpu_memory
export -f cleanup_gpu_memory_light
export -f sanitize_sample_id
export -f setup_safe_path
export -f cleanup_safe_path
export -f setup_docker_mounts
export -f record_error
export -f detect_hardware
export -f load_preset_fields
export -f init_audit_log
export -f audit_log
export -f audit_step_start
export -f audit_step_end
export -f finalize_audit_log
export -f generate_run_manifest
export -f validate_runtime_resources
export -f extract_acmg_secondary_findings
export -f _generate_acmg_sf_report
export -f generate_vus_watchlist
export -f run_giab_benchmark
export -f _calc_ratio
export -f _calc_f1
export -f start_resource_monitor
export -f stop_resource_monitor

###############################################################################
# ライブラリ読み込み完了通知
###############################################################################

# デバッグ時のみ表示（PIPELINE_DEBUG=true の場合）
if [[ "${PIPELINE_DEBUG:-false}" == "true" ]]; then
    echo "[pipeline_common.sh] 共通ライブラリ読み込み完了" >&2
fi
