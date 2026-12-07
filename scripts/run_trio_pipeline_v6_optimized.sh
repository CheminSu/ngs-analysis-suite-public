#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline v6: Optimized for High-Performance Systems
#
# Version: 6.2 (Kinship fix + RankVar + Integrated Report for trio layout)
#
# Changes in 6.2 (2026-08-08):
#   - Fix: Step 23 Kinship が merged/trio_quality_filtered.vcf.gz を見ておらず
#     常に "No quality_filtered VCF found" でスキップされていた問題を修正
#   - Fix: Kinship 判定を PED 期待関係ベースに修正 — 自己ペア/逆順重複ペアの
#     除外 (双子誤警告源)、父-母ペアは kinship<0.088 なら PASS、
#     PLINK --genome に --vcf-half-call missing (half-call 即死対策) と
#     --double-id (ID内 "_" の FID/IID 誤分割対策)。性別推定は非PAR領域
#     限定 + 閾値修正 (旧0.1では男性WESがFEMALE誤判定)
#   - New: Step 24 RankVar (第2ランカー)。トリオでは proband 単検体抽出 +
#     bcftools norm -m-any + GT="alt" 必須 (joint VCF 直入力は全スコア0に退化)
#   - Fix: 統合レポートが bash トリオレイアウトを読めず空になる問題を
#     trio_layout_adapter.py (互換シンボリックリンク) で修正
#   - New: CNVコーラー充足 — Step 12c ExomeDepth (kit一致参照パネル) /
#     Step 12d XHMM (PoN深度行列+PCA) / Step 12e CNVpytor (WGS, 既定OFF) /
#     Step 12f CNVアンサンブル (≥2 caller=高信頼, cnv_ensemble_final.tsv 互換出力
#     → 統合レポートのCNV refine/enrichフックが有効化)
#   - New: CNVコホート登録簿の拡張 — 事前構築リファレンス対応:
#     CNVkit は PoN .cnn (-r) を最優先、GATK gCNV は学習済みモデル
#     (gcnv-model/ploidy-model) による case mode、ClinCNV はコホートcov。
#     難病WES (Nanbyome Sep2024) は 20260318_ReadCount の100検体一式を登録済み
#   - New: 統合レポートに AD / AR_Hom / AR_CompHet / XL 遺伝形式別タブを追加
#     (シングルトン版の AD/AR/XL タブ相当。slivar モード別結果 + OMIM/MOI 補完、
#      MOI一致行ハイライト、トリオGT列付き — generate_integrated_report.py)
#   - Note: Excel 変換には wes 環境に pandas/openpyxl が必要
#     (conda run -n wes pip install pandas openpyxl / environment.yml には記載済み)
#
# Optimizations over v5:
#   - Automatic thread scaling based on available CPUs (using 85% of cores)
#   - Parallel FastQC/fastp processing
#   - Faster gzip verification with pigz (or optional skip)
#   - GPU memory optimization for RTX 5090 (24GB VRAM)
#   - Fixed VEP output corruption issue with proper sync
#   - Parallel bgzip with multiple threads
#   - Improved VEP fork count for high-RAM systems
#
# Usage: ./run_trio_pipeline_v6_optimized.sh <config_file>
#
#===============================================================================

# セキュリティ: 出力ファイルのパーミッションを制限（臨床データ保護）
umask 077

# pipefailを有効化：パイプライン中のエラーを検出
# set -E: ERRトラップをサブシェル・関数にも継承
set -o pipefail -E

# エラートラップ：エラーをログに記録（非致命的エラーでもジョブを殺さない）
# 注意: set -e は使用しない（6000行超のスクリプトで予期せぬ中断を防止）
_PIPELINE_ERR_COUNT=0
pipeline_error_handler() {
    local exit_code=$?
    local line_number=${1:-unknown}
    if [[ $exit_code -ne 0 ]]; then
        _PIPELINE_ERR_COUNT=$((_PIPELINE_ERR_COUNT + 1))
        echo ""
        echo "[ERR TRAP] Line $line_number: exit code $exit_code ($(date '+%H:%M:%S'))"
        echo "  Command: ${BASH_COMMAND:-unknown}"
        # 注意: バックグラウンドジョブは停止しない（非致命的エラーの可能性あり）
        # 致命的エラー時はスクリプト内で明示的にexit 1を呼ぶこと
    fi
}
trap 'pipeline_error_handler $LINENO' ERR

#===============================================================================
#                    HARDWARE DETECTION & AUTO-OPTIMIZATION
#===============================================================================

# ハードウェア検出（pipeline_common.sh から関数を早期ロード）
_PIPELINE_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${_PIPELINE_SCRIPT_DIR}/lib/pipeline_common.sh"
detect_hardware

#===============================================================================
#                           設定セクション (CONFIG)
#===============================================================================

# 共通設定の読み込み（リソース、リファレンス、ツールパス、フィルタ閾値等）
source "${_PIPELINE_SCRIPT_DIR}/lib/pipeline_config.sh"

#--- パイプライン制御 ---
SKIP_STEPS=""
RESUME_FROM=""
DRY_RUN=false
RUN_DEEPVARIANT=true
RUN_GATK=true

#--- 入力タイプ設定 (Trio固有) ---
INPUT_TYPE=${INPUT_TYPE:-fastq}  # fastq, bam, vcf
BAM_PROBAND=${BAM_PROBAND:-""}
BAM_FATHER=${BAM_FATHER:-""}
BAM_MOTHER=${BAM_MOTHER:-""}
VCF_PROBAND=${VCF_PROBAND:-""}
VCF_FATHER=${VCF_FATHER:-""}
VCF_MOTHER=${VCF_MOTHER:-""}
VCF_CALLER=${VCF_CALLER:-"DeepVariant"}  # DeepVariant, GATK, 両方

# 入力タイプに応じてスキップするステップを設定
if [[ "$INPUT_TYPE" == "bam" ]]; then
    SKIP_STEPS="${SKIP_STEPS} 1"  # QCとアライメントをスキップ
elif [[ "$INPUT_TYPE" == "vcf" ]]; then
    SKIP_STEPS="${SKIP_STEPS} 1 2 3 4 5"  # QC、アライメント、コーリングをスキップ
fi

#--- 高速モード設定 ---
FAST_MODE=false
SKIP_SPLICEAI=false
SKIP_DBNSFP=false
SKIP_HGMD=false
SKIP_G2P=false
SKIP_CADD=false
SKIP_CLINVAR_VCF=false  # ClinVar VCFアノテーションをスキップするか（dbNSFPのClinVar情報は別途含まれる）

#--- WES/WGSターゲット設定 ---
EXOME_TARGETS=${EXOME_TARGETS:-""}  # WES用ターゲットBED（空文字=WGSモード）

#--- 高速化オプション ---
SKIP_GZIP_VERIFY=${SKIP_GZIP_VERIFY:-false}       # trueでgzip検証をスキップ
PARALLEL_SAMPLES=${PARALLEL_SAMPLES:-true}         # サンプル処理を並列化
USE_PIGZ=${USE_PIGZ:-true}                         # pigzを使用（高速gzip）

#--- Trio固有: Kinship解析 ---
RUN_KINSHIP_ANALYSIS=${RUN_KINSHIP_ANALYSIS:-true}

# 注: RUN_SV_ANALYSISがfalseの場合のSVツール無効化は
# GUI側 (generate_modified_script) で個別フラグを直接制御するため、
# ここでの条件ブロックは不要（global str.replaceとの干渉を回避）。
# CLI直接実行時は各フラグを個別にfalseに設定すること。

#--- Trio固有: モザイクバリアント閾値 ---
# モザイクバリアント検出: de novo突然変異の7-10%はモザイク（AB 0.05-0.25）
MOSAIC_AB_MIN=0.05
MOSAIC_AB_MAX=0.25

#--- Trio固有: モザイク/mtDNA解析 ---
RUN_MOSAIC=${RUN_MOSAIC:-false}
USE_PARABRICKS_MUTECT=${USE_PARABRICKS_MUTECT:-true}  # true: GPU高速版, false: GATK CPU版
USE_GATK_MUTECT2=${USE_GATK_MUTECT2:-false}           # フォールバック用
RUN_MTDNA=${RUN_MTDNA:-false}

#--- Trio固有: GUI家族QCフラグ ---
GUI_QC_ENABLE_KINSHIP=${GUI_QC_ENABLE_KINSHIP:-}
[[ -n "$GUI_QC_ENABLE_KINSHIP" ]] && RUN_KINSHIP_ANALYSIS="$GUI_QC_ENABLE_KINSHIP"

# pipeline_common.sh は冒頭のハードウェア検出セクションで既に読み込み済み
# 以下の関数は pipeline_common.sh から提供:
#   _log_to_gui, log_info, log_step, log_warn, log_error, log_done, log_section,
#   update_gui_progress, send_gui_callback, detect_hardware, load_preset_fields,
#   start_timer, end_timer, format_time, record_timing, count_variants,
#   fast_bgzip, fast_gzip_verify, get_gpu_memory_used, wait_for_gpu_memory,
#   cleanup_gpu_memory, cleanup_gpu_memory_light, should_skip, activate_conda,
#   sanitize_sample_id, setup_safe_path, cleanup_safe_path, setup_docker_mounts,
#   record_error


#===============================================================================
#                           Configファイル読み込み
#===============================================================================

if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <config_file>"
    echo ""
    echo "Config file format (TSV):"
    echo "  PROBAND_ID   <proband_id>    <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  FATHER_ID    <father_id>     <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  MOTHER_ID    <mother_id>     <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  OUTPUT_DIR   <output_directory>"
    echo "  PED_FILE     <path_to_ped_file>"
    echo "  HPO_TERMS    <comma-separated HPO terms>     # Optional"
    exit 1
fi

CONFIG_FILE="$1"
if [[ ! -f "$CONFIG_FILE" ]]; then
    log_error "Config file not found: $CONFIG_FILE"
    exit 1
fi

while IFS=$'\t' read -r key val1 val2 val3; do
    [[ -z "$key" || "$key" =~ ^# ]] && continue
    case "$key" in
        PROBAND_ID) PROBAND_ID="$val1"; PROBAND_R1="$val2"; PROBAND_R2="$val3" ;;
        FATHER_ID)  FATHER_ID="$val1";  FATHER_R1="$val2";  FATHER_R2="$val3" ;;
        MOTHER_ID)  MOTHER_ID="$val1";  MOTHER_R1="$val2";  MOTHER_R2="$val3" ;;
        OUTPUT_DIR) OUTPUT_DIR_ORIGINAL="$val1" ;;
        PED_FILE)   PED_FILE="$val1" ;;
        HPO_TERMS)  HPO_TERMS="$val1" ;;
        PROBAND_SEX) PROBAND_SEX="$val1" ;;
    esac
done < "$CONFIG_FILE"

# 入力検証
if [[ -z "$PROBAND_ID" || -z "$FATHER_ID" || -z "$MOTHER_ID" ]]; then
    log_error "PROBAND_ID, FATHER_ID, and MOTHER_ID are required in config file"
    exit 1
fi

# サンプルID重複チェック
if [[ "$PROBAND_ID" == "$FATHER_ID" || "$PROBAND_ID" == "$MOTHER_ID" || "$FATHER_ID" == "$MOTHER_ID" ]]; then
    log_error "Sample IDs must be unique. Check config file."
    exit 1
fi
log_info "Sample ID validation passed: PROBAND=$PROBAND_ID, FATHER=$FATHER_ID, MOTHER=$MOTHER_ID"

# Sample IDをサニタイズ
PROBAND_ID=$(sanitize_sample_id "$PROBAND_ID")
FATHER_ID=$(sanitize_sample_id "$FATHER_ID")
MOTHER_ID=$(sanitize_sample_id "$MOTHER_ID")

#--- デフォルト出力先 (extradrive2) ---
DEFAULT_OUTPUT_BASE="/data/extradrive2/results"

if [[ -z "$OUTPUT_DIR_ORIGINAL" ]]; then
    # OUTPUT_DIRが指定されていない場合、デフォルトを使用
    OUTPUT_DIR_ORIGINAL="${DEFAULT_OUTPUT_BASE}/${PROBAND_ID}_trio_$(date +%Y%m%d)"
    log_info "OUTPUT_DIR not specified, using default: $OUTPUT_DIR_ORIGINAL"
fi

# パスにスペースがある場合は安全なパスに変換
OUTPUT_DIR=$(setup_safe_path "$OUTPUT_DIR_ORIGINAL")
SAFE_PATH_USED=false
if [[ "$OUTPUT_DIR" != "$OUTPUT_DIR_ORIGINAL" ]]; then
    SAFE_PATH_USED=true
fi

# Dockerマウントパスを設定
setup_docker_mounts "$OUTPUT_DIR_ORIGINAL"

# 終了時にシンボリックリンクをクリーンアップ
cleanup_on_exit() {
    if $SAFE_PATH_USED; then
        cleanup_safe_path "$OUTPUT_DIR"
    fi
}
trap cleanup_on_exit EXIT

#===============================================================================
#                           ディレクトリ作成
#===============================================================================

mkdir -p "$OUTPUT_DIR"/{fastp,bam,tmp,qc/{fastqc_raw,fastqc_clean,bam,vcf},summary}

# BAM/VCF入力時の処理
if [[ "$INPUT_TYPE" == "bam" ]]; then
    log_info "BAM入力モード: 既存のBAMファイルを使用"
    if [[ -n "$BAM_PROBAND" ]] && [[ -f "$BAM_PROBAND" ]]; then
        mkdir -p "$OUTPUT_DIR/bam"
        cp "$BAM_PROBAND" "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" || ln -sf "$BAM_PROBAND" "$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
        log_info "Proband BAM: $BAM_PROBAND"
    fi
    if [[ -n "$BAM_FATHER" ]] && [[ -f "$BAM_FATHER" ]]; then
        mkdir -p "$OUTPUT_DIR/bam"
        cp "$BAM_FATHER" "$OUTPUT_DIR/bam/${FATHER_ID}.bam" || ln -sf "$BAM_FATHER" "$OUTPUT_DIR/bam/${FATHER_ID}.bam"
        log_info "Father BAM: $BAM_FATHER"
    fi
    if [[ -n "$BAM_MOTHER" ]] && [[ -f "$BAM_MOTHER" ]]; then
        mkdir -p "$OUTPUT_DIR/bam"
        cp "$BAM_MOTHER" "$OUTPUT_DIR/bam/${MOTHER_ID}.bam" || ln -sf "$BAM_MOTHER" "$OUTPUT_DIR/bam/${MOTHER_ID}.bam"
        log_info "Mother BAM: $BAM_MOTHER"
    fi
elif [[ "$INPUT_TYPE" == "vcf" ]]; then
    log_info "VCF入力モード: 既存のVCFファイルを使用"
    mkdir -p "$OUTPUT_DIR"/{deepvariant/{merged,vep},gatk/{merged,vep}}
    if [[ -n "$VCF_PROBAND" ]] && [[ -f "$VCF_PROBAND" ]]; then
        if [[ "$VCF_CALLER" == "DeepVariant" ]] || [[ "$VCF_CALLER" == "両方" ]]; then
            cp "$VCF_PROBAND" "$OUTPUT_DIR/deepvariant/merged/${PROBAND_ID}.vcf.gz" || ln -sf "$VCF_PROBAND" "$OUTPUT_DIR/deepvariant/merged/${PROBAND_ID}.vcf.gz"
            log_info "Proband VCF (DeepVariant): $VCF_PROBAND"
        fi
        if [[ "$VCF_CALLER" == "GATK" ]] || [[ "$VCF_CALLER" == "両方" ]]; then
            cp "$VCF_PROBAND" "$OUTPUT_DIR/gatk/merged/${PROBAND_ID}.vcf.gz" || ln -sf "$VCF_PROBAND" "$OUTPUT_DIR/gatk/merged/${PROBAND_ID}.vcf.gz"
            log_info "Proband VCF (GATK): $VCF_PROBAND"
        fi
    fi
    if [[ -n "$VCF_FATHER" ]] && [[ -f "$VCF_FATHER" ]]; then
        if [[ "$VCF_CALLER" == "DeepVariant" ]] || [[ "$VCF_CALLER" == "両方" ]]; then
            cp "$VCF_FATHER" "$OUTPUT_DIR/deepvariant/merged/${FATHER_ID}.vcf.gz" || ln -sf "$VCF_FATHER" "$OUTPUT_DIR/deepvariant/merged/${FATHER_ID}.vcf.gz"
        fi
        if [[ "$VCF_CALLER" == "GATK" ]] || [[ "$VCF_CALLER" == "両方" ]]; then
            cp "$VCF_FATHER" "$OUTPUT_DIR/gatk/merged/${FATHER_ID}.vcf.gz" || ln -sf "$VCF_FATHER" "$OUTPUT_DIR/gatk/merged/${FATHER_ID}.vcf.gz"
        fi
    fi
    if [[ -n "$VCF_MOTHER" ]] && [[ -f "$VCF_MOTHER" ]]; then
        if [[ "$VCF_CALLER" == "DeepVariant" ]] || [[ "$VCF_CALLER" == "両方" ]]; then
            cp "$VCF_MOTHER" "$OUTPUT_DIR/deepvariant/merged/${MOTHER_ID}.vcf.gz" || ln -sf "$VCF_MOTHER" "$OUTPUT_DIR/deepvariant/merged/${MOTHER_ID}.vcf.gz"
        fi
        if [[ "$VCF_CALLER" == "GATK" ]] || [[ "$VCF_CALLER" == "両方" ]]; then
            cp "$VCF_MOTHER" "$OUTPUT_DIR/gatk/merged/${MOTHER_ID}.vcf.gz" || ln -sf "$VCF_MOTHER" "$OUTPUT_DIR/gatk/merged/${MOTHER_ID}.vcf.gz"
        fi
    fi
fi
mkdir -p "$OUTPUT_DIR"/deepvariant/{gvcf,merged,vep,clinvar,exomiser,slivar,excel}
mkdir -p "$OUTPUT_DIR"/gatk/{gvcf,merged,vep,clinvar,exomiser,slivar,excel}
mkdir -p "$OUTPUT_DIR"/{cnvkit/{segments,calls,vcf,plots},multiqc}

TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"
echo -e "Step\tDescription\tTime" > "$TIMING_FILE"

# パイプライン結果サマリーファイル (JSON形式)
PIPELINE_SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.json"
PIPELINE_START_TIME=$(date +%s)
PIPELINE_START_DATETIME=$(date '+%Y-%m-%d %H:%M:%S')

# エラー記録用配列（record_error() は pipeline_common.sh から提供）
declare -a PIPELINE_ERRORS=()

#===============================================================================
#                           パイプライン開始
#===============================================================================

echo "==============================================================================="
echo " Trio Analysis Pipeline v6.2"
echo "==============================================================================="
echo "Proband: $PROBAND_ID"
echo "Father:  $FATHER_ID"
echo "Mother:  $MOTHER_ID"
echo "Output:  $OUTPUT_DIR_ORIGINAL"
if $SAFE_PATH_USED; then
    echo "SafePath: $OUTPUT_DIR (symlink)"
fi
echo "PED:     $PED_FILE"
echo "Callers: DeepVariant=$RUN_DEEPVARIANT, GATK=$RUN_GATK"
echo ""
echo "Performance Settings:"
echo "  FastQC threads:   $FASTQC_THREADS"
echo "  Fastp threads:    $FASTP_THREADS"
echo "  VEP forks:        $VEP_FORK"
echo "  bgzip threads:    $BGZIP_THREADS"
echo "  bcftools threads: $BCFTOOLS_THREADS"
echo "  GPU low-memory:   $GPU_LOW_MEMORY"
echo "  BWA streams:      $BWA_NSTREAMS"
echo "  Parallel samples: $PARALLEL_SAMPLES"
echo "  Skip gzip verify: $SKIP_GZIP_VERIFY"
echo ""
echo "Started: $(date)"
echo "==============================================================================="

#===============================================================================
#                    Step 1: QC (共通) - 並列化版
#===============================================================================

#--- Step 1a: FastQC (raw) - 並列実行 ---
step_1a_fastqc_raw() {
    if should_skip "1a"; then log_info "Skipping Step 1a"; return; fi
    log_step "Step 1a: FastQC on raw FASTQ (Parallel)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    # 全ファイルを同時に処理（-t オプションで並列化）
    fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t $FASTQC_THREADS \
        "$PROBAND_R1" "$PROBAND_R2" \
        "$FATHER_R1" "$FATHER_R2" \
        "$MOTHER_R1" "$MOTHER_R2" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1a" "FastQC (raw)" "$elapsed"
    log_done "Step 1a completed in $(format_time $elapsed)"
}

#--- Step 1b: fastp - 並列処理版 ---
step_1b_fastp() {
    if should_skip "1b"; then log_info "Skipping Step 1b"; return; fi
    log_step "Step 1b: fastp QC (Optimized)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    local MAX_RETRIES=3

    # 並列処理関数
    _run_fastp_sample() {
        local SAMPLE=$1
        local R1=$2
        local R2=$3

        local OUT_R1="$OUTPUT_DIR/fastp/${SAMPLE}_clean_R1.fastq.gz"
        local OUT_R2="$OUTPUT_DIR/fastp/${SAMPLE}_clean_R2.fastq.gz"

        # 既に処理済みならスキップ
        if [[ -f "$OUT_R1" && -f "$OUT_R2" ]]; then
            if fast_gzip_verify "$OUT_R1" && fast_gzip_verify "$OUT_R2"; then
                log_info "$SAMPLE already processed, skipping"
                return 0
            fi
        fi

        local retry_count=0
        local fastp_success=false
        local per_sample_threads=$((FASTP_THREADS / 3))
        [[ $per_sample_threads -lt 4 ]] && per_sample_threads=4

        while [[ $retry_count -lt $MAX_RETRIES ]] && [[ "$fastp_success" == "false" ]]; do
            retry_count=$((retry_count + 1))
            log_info "Processing $SAMPLE... (attempt $retry_count/$MAX_RETRIES)"

            rm -f "$OUT_R1" "$OUT_R2"

            fastp -i "$R1" -I "$R2" \
                -o "$OUT_R1" \
                -O "$OUT_R2" \
                -h "$OUTPUT_DIR/fastp/${SAMPLE}_fastp.html" \
                -j "$OUTPUT_DIR/fastp/${SAMPLE}_fastp.json" \
                --qualified_quality_phred 20 \
                --unqualified_percent_limit 40 \
                --length_required 50 \
                --thread $per_sample_threads

            # 高速gzip検証
            log_info "Verifying gzip integrity for $SAMPLE..."
            local gzip_error=false

            if ! fast_gzip_verify "$OUT_R1"; then
                log_warn "gzip integrity check failed for ${SAMPLE}_clean_R1.fastq.gz"
                gzip_error=true
            fi

            if ! fast_gzip_verify "$OUT_R2"; then
                log_warn "gzip integrity check failed for ${SAMPLE}_clean_R2.fastq.gz"
                gzip_error=true
            fi

            if [[ "$gzip_error" == "false" ]]; then
                fastp_success=true
                log_info "gzip integrity verified for $SAMPLE"
            else
                log_warn "fastp output corrupted for $SAMPLE, will retry..."
                sleep 1
            fi
        done

        if [[ "$fastp_success" == "false" ]]; then
            log_error "fastp failed for $SAMPLE after $MAX_RETRIES attempts"
            return 1
        fi
        return 0
    }

    if $PARALLEL_SAMPLES; then
        # 並列処理
        log_info "Running fastp in parallel for all samples..."
        _run_fastp_sample "$PROBAND_ID" "$PROBAND_R1" "$PROBAND_R2" &
        local pid_proband=$!
        _run_fastp_sample "$FATHER_ID" "$FATHER_R1" "$FATHER_R2" &
        local pid_father=$!
        _run_fastp_sample "$MOTHER_ID" "$MOTHER_R1" "$MOTHER_R2" &
        local pid_mother=$!

        # 全プロセスの完了を待機
        wait $pid_proband || exit 1
        wait $pid_father || exit 1
        wait $pid_mother || exit 1
    else
        # 逐次処理
        _run_fastp_sample "$PROBAND_ID" "$PROBAND_R1" "$PROBAND_R2" || exit 1
        _run_fastp_sample "$FATHER_ID" "$FATHER_R1" "$FATHER_R2" || exit 1
        _run_fastp_sample "$MOTHER_ID" "$MOTHER_R1" "$MOTHER_R2" || exit 1
    fi

    local elapsed=$(end_timer $start)
    record_timing "1b" "fastp" "$elapsed"
    log_done "Step 1b completed in $(format_time $elapsed)"
}

#--- Step 1c: FastQC (clean) - 並列実行 ---
step_1c_fastqc_clean() {
    if should_skip "1c"; then log_info "Skipping Step 1c"; return; fi
    log_step "Step 1c: FastQC on cleaned FASTQ (Parallel)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_clean" -t $FASTQC_THREADS \
        "$OUTPUT_DIR/fastp/${PROBAND_ID}_clean_R1.fastq.gz" \
        "$OUTPUT_DIR/fastp/${PROBAND_ID}_clean_R2.fastq.gz" \
        "$OUTPUT_DIR/fastp/${FATHER_ID}_clean_R1.fastq.gz" \
        "$OUTPUT_DIR/fastp/${FATHER_ID}_clean_R2.fastq.gz" \
        "$OUTPUT_DIR/fastp/${MOTHER_ID}_clean_R1.fastq.gz" \
        "$OUTPUT_DIR/fastp/${MOTHER_ID}_clean_R2.fastq.gz" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1c" "FastQC (clean)" "$elapsed"
    log_done "Step 1c completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 2: BAM作成 (fq2bam - 共通)
#===============================================================================

_run_fq2bam() {
    local ID=$1
    local FQ1="$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
    local FQ2="$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"
    local OUT_BAM="$OUTPUT_DIR/bam/${ID}.bam"

    local DOCKER_FQ1="$DOCKER_SAFE_OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
    local DOCKER_FQ2="$DOCKER_SAFE_OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"
    local DOCKER_OUT_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}.bam"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Aligning $ID with fq2bam..."

    # GPUメモリ最適化オプションを構築（配列ベース）
    local -a GPU_OPTS=()
    if $GPU_LOW_MEMORY; then
        GPU_OPTS=(--low-memory --bwa-nstreams "$BWA_NSTREAMS")
        log_info "Using GPU low-memory mode (streams=$BWA_NSTREAMS)"
    else
        GPU_OPTS=(--bwa-nstreams "$BWA_NSTREAMS")
        log_info "Using GPU full-memory mode (streams=$BWA_NSTREAMS)"
    fi

    local RETRY_COUNT=0
    local MAX_RETRIES=2
    local FQ2BAM_SUCCESS=false

    while [[ $RETRY_COUNT -lt $MAX_RETRIES ]] && ! $FQ2BAM_SUCCESS; do
        if docker run --rm --gpus all --user "$(id -u):$(id -g)" \
            "${DOCKER_ENV_ARGS[@]}" "${DOCKER_MOUNT_ARGS[@]}" \
            "$PB_IMAGE" pbrun fq2bam \
            --ref "$REF" \
            --in-fq "$DOCKER_FQ1" "$DOCKER_FQ2" "@RG\tID:${ID}\tSM:${ID}\tPL:ILLUMINA\tPU:${ID}.1\tLB:${ID}" \
            --out-bam "$DOCKER_OUT_BAM" \
            --knownSites "$KNOWN_SITES" \
            --out-recal-file "$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}_recal.txt" \
            --bwa-options "-M -T 30" \
            --tmp-dir "$DOCKER_TMP" \
            --num-gpus "$NUM_GPUS" \
            "${GPU_OPTS[@]}"; then
            FQ2BAM_SUCCESS=true
        else
            RETRY_COUNT=$((RETRY_COUNT + 1))
            if [[ $RETRY_COUNT -lt $MAX_RETRIES ]]; then
                log_warn "fq2bam failed for $ID (attempt $RETRY_COUNT), retrying with low-memory mode..."
                GPU_OPTS=(--low-memory --bwa-nstreams 1)
                sleep 2
            fi
        fi
    done

    if ! $FQ2BAM_SUCCESS; then
        log_error "fq2bam failed for $ID after $MAX_RETRIES attempts"
        exit 1
    fi
}

step_2_alignment() {
    if should_skip "2"; then log_info "Skipping Step 2"; return; fi
    log_step "Step 2: Parabricks fq2bam (共通BAM作成)"
    local start=$(start_timer)

    _run_fq2bam "$PROBAND_ID"
    cleanup_gpu_memory_light

    _run_fq2bam "$FATHER_ID"
    cleanup_gpu_memory_light

    _run_fq2bam "$MOTHER_ID"

    # BAM QC (並列実行)
    for ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        {
            samtools flagstat "$OUTPUT_DIR/bam/${ID}.bam" > "$OUTPUT_DIR/qc/bam/${ID}_flagstat.txt"
            samtools stats "$OUTPUT_DIR/bam/${ID}.bam" > "$OUTPUT_DIR/qc/bam/${ID}_stats.txt"
            samtools idxstats "$OUTPUT_DIR/bam/${ID}.bam" > "$OUTPUT_DIR/qc/bam/${ID}_idxstats.txt"
        } &
    done
    wait

    # ── Step 2b: ALT rescue (2026-08-24) ─────────────────────────────────────
    # Parabricks fq2bam は hg38 の .alt を無視するため、ALT コンティグ重複領域 (Twist 5,314
    # ターゲット / OMIM 疾患遺伝子 152: SYNGAP1, SMARCB1, CHRNA7, CYP21A2, GBA1 ...) で
    # リードが MAPQ 0 になり、SNV は未評価・CNV は偽ホモ欠失になる。ALT 該当リード (~2%)
    # のみ bwa-mem2 (alt-aware) で再整列して BAM を置換する (~5分/検体)。
    # 注意: CNV コントロール (CTR_BAM) も alt-rescue 版を使うこと (pipeline_config.sh で自動解決)。
    if [[ "${RUN_ALT_RESCUE:-true}" == "true" ]]; then
        log_step "Step 2b: ALT rescue (bwa-mem2 alt-aware 部分再整列)"
        local ALT_RESCUE_SH="${ALT_RESCUE_SCRIPT:-/home/user/NGS/scripts/alt_rescue_realign.sh}"
        if [[ -x "$ALT_RESCUE_SH" ]]; then
            for ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
                local _B="$OUTPUT_DIR/bam/${ID}.bam"
                if [[ -f "$_B.alt_rescue.txt" ]]; then log_info "ALT rescue skip (済): $ID"; continue; fi
                if bash "$ALT_RESCUE_SH" -i "$_B" -o "$OUTPUT_DIR/bam/${ID}.altrescue.bam" -t "$THREADS"                        -w "$OUTPUT_DIR/tmp/alt_rescue_${ID}" > "$OUTPUT_DIR/logs/alt_rescue_${ID}.log" 2>&1; then
                    mv "$OUTPUT_DIR/bam/${ID}.altrescue.bam" "$_B"
                    mv "$OUTPUT_DIR/bam/${ID}.altrescue.bam.bai" "$_B.bai"
                    mv "$OUTPUT_DIR/bam/${ID}.altrescue.bam.alt_rescue.txt" "$_B.alt_rescue.txt"
                    log_done "ALT rescue: $ID ($(grep -o 'MAPQ0_in_ALT_regions_after=[^ ]*' "$_B.alt_rescue.txt" || true))"
                else
                    log_error "ALT rescue failed for $ID — 旧 BAM のまま続行 (logs/alt_rescue_${ID}.log)"
                fi
            done
        else
            log_warn "ALT rescue スクリプトが見つかりません: $ALT_RESCUE_SH (スキップ)"
        fi
    else
        log_info "ALT rescue disabled (RUN_ALT_RESCUE=false)"
    fi

    local elapsed=$(end_timer $start)
    record_timing "2" "fq2bam alignment" "$elapsed"
    log_done "Step 2 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 3-DV: DeepVariant パス
#===============================================================================

_run_deepvariant_only() {
    local ID=$1
    local IN_BAM="$OUTPUT_DIR/bam/${ID}.bam"
    local OUT_GVCF="$OUTPUT_DIR/deepvariant/gvcf/${ID}.g.vcf.gz"

    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/gvcf/${ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running DeepVariant on $ID..."

    docker run --rm --gpus all --user "$(id -u):$(id -g)" \
        "${DOCKER_ENV_ARGS[@]}" "${DOCKER_MOUNT_ARGS[@]}" \
        "$PB_IMAGE" pbrun deepvariant \
        --ref "$REF" \
        --in-bam "$DOCKER_IN_BAM" \
        --out-variants "$DOCKER_OUT_GVCF" \
        --gvcf \
        --tmp-dir "$DOCKER_TMP" \
        --num-gpus "$NUM_GPUS"
}

step_3_deepvariant() {
    if ! $RUN_DEEPVARIANT; then log_info "Skipping DeepVariant path"; return; fi
    if should_skip "3dv"; then log_info "Skipping Step 3-DV"; return; fi
    log_step "Step 3-DV: DeepVariant Variant Calling"
    local start=$(start_timer)

    _run_deepvariant_only "$PROBAND_ID"
    cleanup_gpu_memory_light

    _run_deepvariant_only "$FATHER_ID"
    cleanup_gpu_memory_light

    _run_deepvariant_only "$MOTHER_ID"

    local elapsed=$(end_timer $start)
    record_timing "3-DV" "DeepVariant calling" "$elapsed"
    log_done "Step 3-DV completed in $(format_time $elapsed)"
}

step_4_glnexus_dv() {
    if ! $RUN_DEEPVARIANT; then return; fi
    if should_skip "4dv"; then log_info "Skipping Step 4-DV"; return; fi
    log_step "Step 4-DV: GLnexus Joint Genotyping (DeepVariant)"
    local start=$(start_timer)

    local GVCF_PROBAND="$OUTPUT_DIR/deepvariant/gvcf/${PROBAND_ID}.g.vcf.gz"
    local GVCF_FATHER="$OUTPUT_DIR/deepvariant/gvcf/${FATHER_ID}.g.vcf.gz"
    local GVCF_MOTHER="$OUTPUT_DIR/deepvariant/gvcf/${MOTHER_ID}.g.vcf.gz"

    for gvcf in "$GVCF_PROBAND" "$GVCF_FATHER" "$GVCF_MOTHER"; do
        if [[ ! -f "$gvcf" ]]; then
            log_error "gVCF file not found: $gvcf"
            exit 1
        fi
    done

    local SCRATCH_DIR="$OUTPUT_DIR/deepvariant/merged/glnexus_tmp"
    rm -rf "$SCRATCH_DIR" 2>/dev/null || true
    sync
    sleep 1
    mkdir -p "$SCRATCH_DIR"

    local DOCKER_SCRATCH_DIR="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/merged/glnexus_tmp"
    local DOCKER_GVCF_DIR="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/gvcf"

    # ANALYSIS_TYPEに応じてGLnexus configを切替
    local GLNEXUS_DV_CONFIG="DeepVariantWGS"
    if [[ "$ANALYSIS_TYPE" == "WES" ]]; then
        GLNEXUS_DV_CONFIG="DeepVariantWES"
        log_info "GLnexus using WES config: $GLNEXUS_DV_CONFIG"
    fi

    log_info "Running GLnexus with: PROBAND=$PROBAND_ID, FATHER=$FATHER_ID, MOTHER=$MOTHER_ID (config=$GLNEXUS_DV_CONFIG)"

    docker run --rm --user "$(id -u):$(id -g)" \
        "${DOCKER_MOUNT_ARGS[@]}" \
        "$GLNEXUS_IMAGE" /usr/local/bin/glnexus_cli \
        --config "$GLNEXUS_DV_CONFIG" \
        --dir "$DOCKER_SCRATCH_DIR/glnexus_db" \
        "$DOCKER_GVCF_DIR/${PROBAND_ID}.g.vcf.gz" \
        "$DOCKER_GVCF_DIR/${FATHER_ID}.g.vcf.gz" \
        "$DOCKER_GVCF_DIR/${MOTHER_ID}.g.vcf.gz" \
        | bcftools view - | bgzip -@ "$BGZIP_THREADS" -c > "$OUTPUT_DIR/deepvariant/merged/trio_merged.vcf.gz"

    tabix -f -p vcf "$OUTPUT_DIR/deepvariant/merged/trio_merged.vcf.gz"

    local elapsed=$(end_timer $start)
    record_timing "4-DV" "GLnexus (DeepVariant)" "$elapsed"
    log_done "Step 4-DV completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 3-GATK: GATK HaplotypeCaller パス
#===============================================================================

_run_haplotypecaller() {
    local ID=$1
    local IN_BAM="$OUTPUT_DIR/bam/${ID}.bam"
    local OUT_GVCF="$OUTPUT_DIR/gatk/gvcf/${ID}.g.vcf.gz"

    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/gatk/gvcf/${ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running GATK HaplotypeCaller on $ID..."

    docker run --rm --gpus all --user "$(id -u):$(id -g)" \
        "${DOCKER_ENV_ARGS[@]}" "${DOCKER_MOUNT_ARGS[@]}" \
        "$PB_IMAGE" pbrun haplotypecaller \
        --ref "$REF" \
        --in-bam "$DOCKER_IN_BAM" \
        --out-variants "$DOCKER_OUT_GVCF" \
        --gvcf \
        --tmp-dir "$DOCKER_TMP" \
        --num-gpus "$NUM_GPUS"
}

step_3_gatk() {
    if ! $RUN_GATK; then log_info "Skipping GATK path"; return; fi
    if should_skip "3gatk"; then log_info "Skipping Step 3-GATK"; return; fi
    log_step "Step 3-GATK: GATK HaplotypeCaller Variant Calling"
    local start=$(start_timer)

    _run_haplotypecaller "$PROBAND_ID"
    cleanup_gpu_memory_light

    _run_haplotypecaller "$FATHER_ID"
    cleanup_gpu_memory_light

    _run_haplotypecaller "$MOTHER_ID"

    local elapsed=$(end_timer $start)
    record_timing "3-GATK" "HaplotypeCaller" "$elapsed"
    log_done "Step 3-GATK completed in $(format_time $elapsed)"
}

step_4_joint_gatk() {
    if ! $RUN_GATK; then return; fi
    if should_skip "4gatk"; then log_info "Skipping Step 4-GATK"; return; fi
    log_step "Step 4-GATK: Joint Genotyping (GATK via GLnexus)"
    local start=$(start_timer)

    local GVCF_PROBAND="$OUTPUT_DIR/gatk/gvcf/${PROBAND_ID}.g.vcf.gz"
    local GVCF_FATHER="$OUTPUT_DIR/gatk/gvcf/${FATHER_ID}.g.vcf.gz"
    local GVCF_MOTHER="$OUTPUT_DIR/gatk/gvcf/${MOTHER_ID}.g.vcf.gz"

    for gvcf in "$GVCF_PROBAND" "$GVCF_FATHER" "$GVCF_MOTHER"; do
        if [[ ! -f "$gvcf" ]]; then
            log_error "gVCF file not found: $gvcf"
            exit 1
        fi
    done

    local SCRATCH_DIR="$OUTPUT_DIR/gatk/merged/glnexus_tmp"
    rm -rf "$SCRATCH_DIR" 2>/dev/null || true
    sync
    sleep 1
    mkdir -p "$SCRATCH_DIR"

    local DOCKER_SCRATCH_DIR="$DOCKER_SAFE_OUTPUT_DIR/gatk/merged/glnexus_tmp"
    local DOCKER_GVCF_DIR="$DOCKER_SAFE_OUTPUT_DIR/gatk/gvcf"

    # ANALYSIS_TYPEに応じてGLnexus GATK configを切替
    local GLNEXUS_GATK_CONFIG="gatk"
    if [[ "$ANALYSIS_TYPE" == "WES" ]]; then
        GLNEXUS_GATK_CONFIG="gatk_unfiltered"
        log_info "GLnexus GATK using WES config: $GLNEXUS_GATK_CONFIG"
    fi

    log_info "Running GLnexus with: PROBAND=$PROBAND_ID, FATHER=$FATHER_ID, MOTHER=$MOTHER_ID (config=$GLNEXUS_GATK_CONFIG)"

    docker run --rm --user "$(id -u):$(id -g)" \
        "${DOCKER_MOUNT_ARGS[@]}" \
        "$GLNEXUS_IMAGE" /usr/local/bin/glnexus_cli \
        --config "$GLNEXUS_GATK_CONFIG" \
        --dir "$DOCKER_SCRATCH_DIR/glnexus_db" \
        "$DOCKER_GVCF_DIR/${PROBAND_ID}.g.vcf.gz" \
        "$DOCKER_GVCF_DIR/${FATHER_ID}.g.vcf.gz" \
        "$DOCKER_GVCF_DIR/${MOTHER_ID}.g.vcf.gz" \
        | bcftools view - | bgzip -@ "$BGZIP_THREADS" -c > "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz"

    tabix -f -p vcf "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz"

    local elapsed=$(end_timer $start)
    record_timing "4-GATK" "GLnexus (GATK)" "$elapsed"
    log_done "Step 4-GATK completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 5-10: 下流解析 (両パス共通ロジック) - VEP破損修正版
#===============================================================================

run_downstream_analysis() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"

    # ログディレクトリの作成（bcftools等のstderrリダイレクト先）
    mkdir -p "$BASE_DIR/logs"

    log_step "Running downstream analysis for $CALLER path"

    #--- Step 5: Quality Filtering (Dual-Tier) ---
    if [[ -f "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 5: Skipping (trio_quality_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 5: Quality Filtering"
        local start=$(start_timer)

        bcftools norm -m-both -f "$REF" --threads $BCFTOOLS_THREADS "$BASE_DIR/merged/trio_merged.vcf.gz" 2>"$BASE_DIR/merged/bcftools_norm.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_normalized.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_normalized.vcf.gz"

        # QUALフィルタ: caller別に閾値を調整
        # DeepVariant: QUAL値が一般的に高い（>20）ため、低閾値で十分
        # GATK HC: QUAL分布が広いため、QUAL>=30推奨
        local MIN_QUAL
        if [[ "$CALLER" == "deepvariant" ]]; then
            MIN_QUAL="${MIN_QUAL_DV:-1}"
            log_info "[$CALLER] DeepVariant: QUAL>=$MIN_QUAL（DV QUALは一般的に高値）"
        else
            MIN_QUAL="${MIN_QUAL_GATK:-30}"
            log_info "[$CALLER] GATK HC: QUAL>=$MIN_QUAL（GATK QUALベースフィルタ適用）"
        fi
        bcftools view -i "QUAL>=$MIN_QUAL || QUAL=\".\"" --threads $BCFTOOLS_THREADS \
            "$BASE_DIR/merged/trio_normalized.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_qual_filtered.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_qual_filtered.vcf.gz"
        local pre_qual=$(bcftools view -H "$BASE_DIR/merged/trio_normalized.vcf.gz" 2>/dev/null | wc -l)
        local post_qual=$(bcftools view -H "$BASE_DIR/merged/trio_qual_filtered.vcf.gz" 2>/dev/null | wc -l)
        log_info "[$CALLER] QUAL>=$MIN_QUAL filter: $pre_qual -> $post_qual variants ($(( pre_qual - post_qual )) removed)"

        # Trio VCF: MIN(FORMAT/DP)で全サンプルの最低DPを確認
        # 単一サンプルのFORMAT/DPでは父母の低DP部位を見逃す可能性がある
        bcftools filter -i "MIN(FORMAT/DP)>=$MIN_DP && MIN(FORMAT/GQ)>=$GQ_STRICT" --threads $BCFTOOLS_THREADS \
            "$BASE_DIR/merged/trio_qual_filtered.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz"

        bcftools filter -i "MIN(FORMAT/DP)>=$MIN_DP && MIN(FORMAT/GQ)>=$GQ_LOOSE" --threads $BCFTOOLS_THREADS \
            "$BASE_DIR/merged/trio_qual_filtered.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"

        # 標準ABフィルタ: proband(サンプル0)のhet部位でAB 0.25-0.75（正常ヘテロ接合体）
        # [0:1] = proband の ALT allele depth（[*:1] は任意サンプルに適用されるため不正確）
        bcftools view -i 'GT[0]="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools filter -i "FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) >= $AB_MIN && FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) <= $AB_MAX" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" || true

        # モザイクバリアント候補検出: proband AB 0.05-0.25（de novo突然変異の7-10%）
        # 低ABのhet部位を別ファイルに出力し、下流の de novo 解析で活用
        bcftools view -i 'GT[0]="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools filter -i "FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) >= $MOSAIC_AB_MIN && FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) < $AB_MIN" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_mosaic_candidates.vcf.gz" || true
        local mosaic_count=0
        if [[ -f "$BASE_DIR/merged/trio_mosaic_candidates.vcf.gz" ]]; then
            mosaic_count=$(bcftools view -H "$BASE_DIR/merged/trio_mosaic_candidates.vcf.gz" 2>/dev/null | wc -l || echo 0)
            tabix -f -p vcf "$BASE_DIR/merged/trio_mosaic_candidates.vcf.gz" 2>>"$BASE_DIR/logs/tabix.log" || true
        fi
        log_info "[$CALLER] モザイク候補バリアント: ${mosaic_count}件 (AB ${MOSAIC_AB_MIN}-${AB_MIN})"

        bcftools view -i 'GT!="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_nonhet.vcf.gz" || true

        tabix -f -p vcf "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" 2>>"$BASE_DIR/logs/tabix.log" || true
        tabix -f -p vcf "$BASE_DIR/merged/trio_nonhet.vcf.gz" 2>>"$BASE_DIR/logs/tabix.log" || true

        # bcftools concat with -a allows overlaps; in Trio VCF, same variant can match both
        # GT="het" (any sample is het) and GT!="het" (any sample is NOT het), causing duplicates.
        # Fix: Use bcftools norm -d none to remove exact duplicate lines after concat.
        bcftools concat -a "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" "$BASE_DIR/merged/trio_nonhet.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools sort 2>>"$BASE_DIR/logs/bcftools.log" \
            | bcftools norm -d none 2>>"$BASE_DIR/logs/bcftools.log" \
            | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"

        rm -f "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz"* "$BASE_DIR/merged/trio_nonhet.vcf.gz"* 2>/dev/null

        local elapsed=$(end_timer $start)
        record_timing "5-$CALLER" "Quality Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 6: VEP FULL (染色体別並列版) ---
    # 主染色体ごとに input を分割 → 並列 VEP → bcftools concat
    # 並列度: VEP_PARALLEL_CHRS 同時、fork=VEP_FORK_PER_CHR
    # decoy/HLA/alt はスキップ（臨床判断に不要）
    if [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" ]] && gzip -t "$BASE_DIR/vep/trio_vep_full.vcf.gz" 2>/dev/null; then
        log_info "[$CALLER] Step 6: Skipping (trio_vep_full.vcf.gz exists and valid)"
    else
        log_info "[$CALLER] Step 6: VEP FULL Annotation (chromosome-parallel)"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_VEP"

        # VEPプラグイン追加の共通関数
        _add_vep_plugins() {
            local -n _cmd_ref=$1
            local _caller=$2
            [[ -f "$DBNSFP" ]] && _cmd_ref+=(--plugin "dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS")
            [[ -f "${DBNSFP_GENE_FILE:-}" ]] && [[ "${SKIP_DBNSFP_GENE:-false}" != "true" ]] && _cmd_ref+=(--plugin "dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS")
            [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]] && _cmd_ref+=(--plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL")
            [[ -f "${G2P_DATA:-}" ]] && [[ "${SKIP_G2P:-true}" != "true" ]] && _cmd_ref+=(--plugin "G2P,file=$G2P_DATA")
            [[ -f "$HGMD_VCF" ]] && [[ "${SKIP_HGMD:-true}" != "true" ]] && _cmd_ref+=(--custom "$HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE")
            [[ -f "$CLINVAR_VCF" ]] && [[ "${SKIP_CLINVAR_VCF:-false}" != "true" ]] && _cmd_ref+=(--custom "$CLINVAR_VCF,ClinVar,vcf,exact,0,CLNSIG,CLNDN,CLNREVSTAT,CLNHGVS,CLNVC,CLNDISDB,CLNSIGCONF,ALLELEID,GENEINFO")
            [[ -f "$CADD_SNV" ]] && [[ -f "$CADD_INDEL" ]] && _cmd_ref+=(--plugin "CADD,snv=$CADD_SNV,indels=$CADD_INDEL")
            local _loftee="${LOFTEE_PATH:-${VEP_CACHE}/Plugins/loftee}"
            [[ -d "$_loftee" ]] && _cmd_ref+=(--plugin "LoF,loftee_path:$_loftee,human_ancestor_fa:${_loftee}/human_ancestor.fa.gz")
            $VEP_NO_STATS && _cmd_ref+=(--no_stats)
        }

        # 染色体単位のVEP実行関数
        _run_vep_for_chr() {
            local _chr=$1
            local _in=$2
            local _out=$3
            local _fork=$4
            local _log=$5
            local _cmd=(
                vep
                --input_file "$_in"
                --output_file "$_out"
                --compress_output bgzip
                --format vcf --vcf --force_overwrite
                --offline --cache --dir_cache "$VEP_CACHE"
                --fasta "$REF"
                --assembly GRCh38 --fork "$_fork"
                --buffer_size 5000
                --everything --hgvs --symbol --canonical --mane
                --no_stats
            )
            _add_vep_plugins _cmd "$CALLER"
            "${_cmd[@]}" 2>"$_log"
        }

        # 既存の最終出力を削除
        rm -f "$BASE_DIR/vep/trio_vep_full.vcf" "$BASE_DIR/vep/trio_vep_full.vcf.gz" 2>/dev/null

        local chunk_dir="$BASE_DIR/vep/chunks"
        mkdir -p "$chunk_dir"

        # 主染色体のみ処理
        local MAIN_CHRS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM)
        local MAX_PARALLEL_CHRS="${VEP_PARALLEL_CHRS:-6}"
        local FORK_PER_CHR="${VEP_FORK_PER_CHR:-4}"

        # 入力VCFのインデックスを保証
        if [[ ! -f "$BASE_DIR/merged/trio_quality_filtered.vcf.gz.tbi" ]]; then
            tabix -f -p vcf "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"
        fi

        # 入力VCFに存在する主染色体のみ抽出
        local input_chr_list
        input_chr_list=$(bcftools view -H "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" 2>/dev/null | cut -f1 | sort -u)
        local available_chrs=()
        for chr in "${MAIN_CHRS[@]}"; do
            if echo "$input_chr_list" | grep -qx "$chr"; then
                available_chrs+=("$chr")
            fi
        done

        # 統計: 主染色体上の変種数 vs スキップする変種数
        local total_input main_input=0 skipped_variants
        total_input=$(bcftools view -H "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" 2>/dev/null | wc -l)
        for chr in "${available_chrs[@]}"; do
            local _n
            _n=$(bcftools view -H -r "$chr" "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" 2>/dev/null | wc -l)
            main_input=$((main_input + _n))
        done
        skipped_variants=$((total_input - main_input))
        log_info "[$CALLER] Main chromosomes: ${#available_chrs[@]} | variants on main: $main_input | skipped (decoy/HLA/alt): $skipped_variants"

        # 染色体ごとに分割
        log_info "[$CALLER] Splitting input by chromosome"
        for chr in "${available_chrs[@]}"; do
            local _in="$chunk_dir/input_${chr}.vcf.gz"
            if [[ ! -f "$_in" ]] || ! gzip -t "$_in" 2>/dev/null; then
                bcftools view -r "$chr" "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" \
                    -Oz -o "$_in" --threads 2 2>/dev/null
                tabix -f -p vcf "$_in" 2>/dev/null
            fi
        done

        # 並列VEP実行
        log_info "[$CALLER] VEP per-chromosome: ${MAX_PARALLEL_CHRS} concurrent × fork=${FORK_PER_CHR}"
        for chr in "${available_chrs[@]}"; do
            local _in="$chunk_dir/input_${chr}.vcf.gz"
            local _out="$chunk_dir/vep_${chr}.vcf.gz"
            local _log="$chunk_dir/vep_${chr}.log"

            # 既に完走している chunk はスキップ
            if [[ -f "$_out" ]] && gzip -t "$_out" 2>/dev/null; then
                local _existing _expected
                _existing=$(bcftools view -H "$_out" 2>/dev/null | wc -l)
                _expected=$(bcftools view -H "$_in" 2>/dev/null | wc -l)
                if [[ $_existing -ge $_expected ]]; then
                    log_info "[$CALLER] Skip $chr (cached: $_existing variants)"
                    continue
                fi
            fi

            # 並列度を制限
            while (( $(jobs -rp | wc -l) >= MAX_PARALLEL_CHRS )); do
                sleep 2
            done

            (
                log_info "[$CALLER] VEP start: $chr (fork=$FORK_PER_CHR)"
                if _run_vep_for_chr "$chr" "$_in" "$_out" "$FORK_PER_CHR" "$_log"; then
                    _cnt=$(bcftools view -H "$_out" 2>/dev/null | wc -l)
                    log_info "[$CALLER] VEP done: $chr ($_cnt variants)"
                else
                    log_warn "[$CALLER] VEP failed: $chr (will retry)"
                fi
            ) &
        done
        wait

        # 失敗 chunk を fork=1 で再試行
        local failed_chrs=()
        for chr in "${available_chrs[@]}"; do
            local _in="$chunk_dir/input_${chr}.vcf.gz"
            local _out="$chunk_dir/vep_${chr}.vcf.gz"
            local _retry_log="$chunk_dir/vep_${chr}_retry.log"
            local _expected _got needs_retry=false
            _expected=$(bcftools view -H "$_in" 2>/dev/null | wc -l)

            if [[ ! -f "$_out" ]] || ! gzip -t "$_out" 2>/dev/null; then
                needs_retry=true
            else
                _got=$(bcftools view -H "$_out" 2>/dev/null | wc -l)
                if [[ $_expected -gt 0 ]] && [[ $_got -lt $_expected ]]; then
                    needs_retry=true
                fi
            fi

            if $needs_retry; then
                log_warn "[$CALLER] Retrying $chr with fork=1"
                rm -f "$_out"
                if _run_vep_for_chr "$chr" "$_in" "$_out" "1" "$_retry_log"; then
                    log_info "[$CALLER] Retry OK: $chr"
                else
                    log_warn "[$CALLER] Retry failed: $chr"
                    failed_chrs+=("$chr")
                fi
            fi
        done

        # chunk を結合
        log_info "[$CALLER] Concatenating per-chromosome VEP outputs"
        local concat_files=()
        for chr in "${available_chrs[@]}"; do
            local _out="$chunk_dir/vep_${chr}.vcf.gz"
            if [[ -f "$_out" ]] && gzip -t "$_out" 2>/dev/null; then
                local _cnt
                _cnt=$(bcftools view -H "$_out" 2>/dev/null | wc -l)
                if [[ $_cnt -gt 0 ]]; then
                    tabix -f -p vcf "$_out" 2>/dev/null
                    concat_files+=("$_out")
                fi
            fi
        done

        if [[ ${#concat_files[@]} -gt 0 ]]; then
            bcftools concat "${concat_files[@]}" -Oz -o "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
                --threads "$BCFTOOLS_THREADS" 2>"$BASE_DIR/vep/concat.log"
            tabix -f -p vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz"

            # 重複除去（chunk間の境界で稀に発生）
            local pre_dedup post_dedup
            pre_dedup=$(bcftools view -H "$BASE_DIR/vep/trio_vep_full.vcf.gz" 2>/dev/null | wc -l)
            bcftools norm -D -Oz -o "$BASE_DIR/vep/trio_vep_full.dedup.vcf.gz" "$BASE_DIR/vep/trio_vep_full.vcf.gz" 2>>"$BASE_DIR/logs/bcftools.log"
            post_dedup=$(bcftools view -H "$BASE_DIR/vep/trio_vep_full.dedup.vcf.gz" 2>/dev/null | wc -l)
            if [[ $post_dedup -lt $pre_dedup ]]; then
                log_info "[$CALLER] Removed $((pre_dedup - post_dedup)) duplicates ($pre_dedup → $post_dedup)"
                mv "$BASE_DIR/vep/trio_vep_full.dedup.vcf.gz" "$BASE_DIR/vep/trio_vep_full.vcf.gz"
                tabix -f -p vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz"
            else
                rm -f "$BASE_DIR/vep/trio_vep_full.dedup.vcf.gz"
            fi

            log_info "[$CALLER] Final VEP: $post_dedup variants from ${#concat_files[@]}/${#available_chrs[@]} chromosomes"
            if [[ ${#failed_chrs[@]} -gt 0 ]]; then
                log_warn "[$CALLER] Failed chromosomes: ${failed_chrs[*]}"
            fi
        else
            log_warn "[$CALLER] No successful VEP chunks to concatenate"
        fi

        local elapsed=$(end_timer $start)
        record_timing "6-$CALLER" "VEP FULL ($CALLER)" "$elapsed"
    fi

    #--- Step 6 Excel --- vep115環境でpysamを使用
    mkdir -p "$BASE_DIR/excel"
    if [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" && ! -f "$BASE_DIR/excel/trio_vep_full.xlsx" ]]; then
        log_info "[$CALLER] Step 6 Excel: Converting VEP output to Excel (mode=$EXCEL_MODE)"
        conda run -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/trio_vep_full.vcf.gz" "$BASE_DIR/excel/trio_vep_full.xlsx" --mode "$EXCEL_MODE" 2>/dev/null || \
            log_warn "[$CALLER] Excel conversion failed (non-critical)"
    fi

    #--- Step 6B: GQ10 Filter (VEP FULL結果からbcftools viewでフィルタ - VEP再実行不要) ---
    if [[ -f "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" ]] && gzip -t "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" 2>/dev/null; then
        log_info "[$CALLER] Step 6B: Skipping (trio_vep_full_GQ10.vcf.gz exists and valid)"
    else
        log_info "[$CALLER] Step 6B: GQ10 Filter from VEP FULL (bcftools, VEP再実行不要)"
        local start=$(start_timer)

        if [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" ]]; then
            # VEP FULL結果からGQ>=10でフィルタ（数分で完了、VEP再実行の18h+を省略）
            bcftools view -i 'MIN(FMT/GQ)>=10' \
                "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
                -Oz -o "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" \
                --threads $BCFTOOLS_THREADS 2>/dev/null || {
                log_warn "[$CALLER] GQ10 filter failed, copying VEP FULL as fallback"
                cp "$BASE_DIR/vep/trio_vep_full.vcf.gz" "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz"
            }

            tabix -f -p vcf "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" 2>/dev/null || true

            local gq10_count=$(bcftools view -H "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" 2>/dev/null | wc -l)
            log_info "[$CALLER] GQ10 filtered: $gq10_count variants"
        else
            log_warn "[$CALLER] VEP FULL output not found, skipping GQ10 filter"
        fi

        local elapsed=$(end_timer $start)
        record_timing "6B-$CALLER" "GQ10 Filter ($CALLER)" "$elapsed"
    fi

    # ClinVar P/LP 抽出（高速bcftools版）
    mkdir -p "$BASE_DIR/clinvar"
    if [[ ! -f "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" ]]; then
        log_info "[$CALLER] Extracting ClinVar P/LP variants (fast bcftools)"
        local start=$(start_timer)

        # ClinVar/病原性予測抽出: CLIN_SIG(field 75)にpathogenicを含む行を抽出
        # 注意: CSQはパイプ区切りのため、awkでfield 75 (CLIN_SIG)を直接チェック
        # Excel出力時にPython側で厳密なP/LP判定・ハイライトが行われる
        local AWK_FILTER='BEGIN{FS="\t";OFS="\t"} {n=split($8,p,";"); for(i=1;i<=n;i++){if(p[i]~/^CSQ=/){csq=substr(p[i],5);split(csq,f,"|");c=tolower(f[75]);if(c~/pathogenic/&&c!~/benign/&&c!~/conflicting/){print;break}}}}'
        {
            bcftools view -h "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz"
            bcftools view -H "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" 2>/dev/null | awk "$AWK_FILTER"
        } | bgzip -@ $BGZIP_THREADS -c > "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz"

        tabix -f -p vcf "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" 2>/dev/null || true

        local plp_count=$(bcftools view -H "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" 2>/dev/null | wc -l)
        log_info "[$CALLER] ClinVar P/LP: $plp_count variants"

        # Excel生成（変異がある場合のみ）- vep115環境でpysamを使用
        if [[ $plp_count -gt 0 ]] && [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
            conda run -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" \
                "$BASE_DIR/excel/trio_clinvar_PLP.xlsx" --mode "$EXCEL_MODE" 2>/dev/null || true
        fi

        local elapsed=$(end_timer $start)
        log_info "[$CALLER] ClinVar extraction: $(format_time $elapsed)"
    fi

    #--- Step 6C: 日本人集団頻度アノテーション (HGVD / jMorp / ToMMo) ---
    if [[ -f "$BASE_DIR/vep/trio_vep_full_jpfreq.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6C: Skipping (trio_vep_full_jpfreq.vcf.gz exists)"
    elif [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6C: 日本人集団頻度アノテーション (HGVD / jMorp / ToMMo)"
        local start=$(start_timer)

        annotate_japanese_frequencies \
            "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            "$BASE_DIR/vep/trio_vep_full_jpfreq.vcf.gz" \
            "$BGZIP_THREADS"

        local elapsed=$(end_timer $start)
        record_timing "6C-$CALLER" "JP_Freq_Annotation ($CALLER)" "$elapsed"
    fi

    # 日本人頻度付きVCFが存在すればそれを使用
    local VEP_INPUT_FOR_AF="$BASE_DIR/vep/trio_vep_full.vcf.gz"
    if [[ -f "$BASE_DIR/vep/trio_vep_full_jpfreq.vcf.gz" ]]; then
        VEP_INPUT_FOR_AF="$BASE_DIR/vep/trio_vep_full_jpfreq.vcf.gz"
    fi

    #--- Step 7: AF Filter ---
    if [[ -f "$BASE_DIR/vep/trio_af_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 7: Skipping (trio_af_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 7: AF Filtering (method=$PARSE_METHOD, AF<$AF_GNOMAD_MAX)"
        local start=$(start_timer)

        # pysam方式 (CSQフィールドを完全保持)
        log_info "[$CALLER] Using Python/pysam for AF filtering (preserves CSQ)"
        if [[ -f "/home/user/NGS/scripts/filter_vep_by_af.py" ]]; then
            python /home/user/NGS/scripts/filter_vep_by_af.py \
                "$VEP_INPUT_FOR_AF" \
                "$BASE_DIR/vep/trio_af_filtered.vcf" \
                --af-max $AF_GNOMAD_MAX \
                --nhomalt-max $AF_NHOMALT_MAX \
                --af-column "${AF_FILTER_COLUMN:-MAX_AF}" 2>/dev/null && \
            bgzip -@ $BGZIP_THREADS -f "$BASE_DIR/vep/trio_af_filtered.vcf" || {
                log_warn "[$CALLER] AF filtering failed, using unfiltered VCF"
                cp "$VEP_INPUT_FOR_AF" "$BASE_DIR/vep/trio_af_filtered.vcf.gz"
            }
        else
            cp "$VEP_INPUT_FOR_AF" "$BASE_DIR/vep/trio_af_filtered.vcf.gz"
        fi

        tabix -f -p vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" 2>/dev/null || true

        # 日本人集団頻度フィルタリング（INFO/HGVD_AF, JMORP_AF, TOMMO_AF）
        if [[ -f "$BASE_DIR/vep/trio_vep_full_jpfreq.vcf.gz" ]]; then
            local jp_pre_count=$(bcftools view -H "$BASE_DIR/vep/trio_af_filtered.vcf.gz" 2>/dev/null | wc -l)
            filter_japanese_frequencies \
                "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
                "$BASE_DIR/vep/trio_af_filtered_jp.vcf.gz" \
                "${JP_AF_MAX:-0.01}"
            if [[ -f "$BASE_DIR/vep/trio_af_filtered_jp.vcf.gz" ]]; then
                mv "$BASE_DIR/vep/trio_af_filtered_jp.vcf.gz" "$BASE_DIR/vep/trio_af_filtered.vcf.gz"
                mv "$BASE_DIR/vep/trio_af_filtered_jp.vcf.gz.tbi" "$BASE_DIR/vep/trio_af_filtered.vcf.gz.tbi" 2>/dev/null || \
                    tabix -f -p vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" 2>/dev/null || true
            fi
        fi

        local af_count=$(bcftools view -H "$BASE_DIR/vep/trio_af_filtered.vcf.gz" 2>/dev/null | wc -l)
        log_info "[$CALLER] AF-filtered (global+JP): $af_count variants"

        # vep115環境でpysamを使用
        if [[ -f "$VCF_TO_EXCEL_SCRIPT" && ! -f "$BASE_DIR/excel/trio_af_filtered.xlsx" ]]; then
            if ! conda run -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/trio_af_filtered.vcf.gz" "$BASE_DIR/excel/trio_af_filtered.xlsx" --mode "$EXCEL_MODE" 2>>"$BASE_DIR/excel/excel_conversion.log"; then
                log_warn "[$CALLER] AF filtered Excel conversion failed (check $BASE_DIR/excel/excel_conversion.log)"
            fi
        fi

        local elapsed=$(end_timer $start)
        record_timing "7-$CALLER" "AF Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 7B: High-Damage Variant Extraction (pysam方式) ---
    mkdir -p "$BASE_DIR/high_damage"
    if [[ -f "$BASE_DIR/high_damage/trio_HIGH_impact.vcf.gz" ]]; then
        log_info "[$CALLER] Step 7B: Skipping (high-damage files exist)"
    else
        log_info "[$CALLER] Step 7B: Extracting high-damage variants (pure pysam)"
        local start=$(start_timer)
        local INPUT_VCF="$BASE_DIR/vep/trio_af_filtered.vcf.gz"
        local EXTRACTION_LOG="$BASE_DIR/high_damage/extraction.log"

        # 入力ファイル存在確認
        if [[ ! -f "$INPUT_VCF" ]]; then
            log_warn "[$CALLER] Input VCF not found: $INPUT_VCF"
            log_warn "[$CALLER] Skipping high-damage extraction"
        elif [[ ! -f "$HIGH_DAMAGE_SCRIPT" ]]; then
            log_warn "[$CALLER] HIGH_DAMAGE_SCRIPT not found: $HIGH_DAMAGE_SCRIPT"
        else
            # Pure pysam方式 (grepを使わず、CSQフィールドを正確にパース)
            log_info "[$CALLER] Using pure pysam for accurate CSQ-based filtering"
            log_info "[$CALLER] Input: $INPUT_VCF"

            # 抽出実行 (conda run --no-capture-output でリアルタイム出力)
            if conda run --no-capture-output -n "$CONDA_ENV_VEP" python3 "$HIGH_DAMAGE_SCRIPT" \
                "$INPUT_VCF" \
                "$BASE_DIR/high_damage/trio" \
                --am-threshold "${ALPHAMISSENSE_THRESHOLD:-0.9}" \
                --spliceai-threshold "${SPLICEAI_THRESHOLD:-0.5}" \
                --popeve-threshold "${POPEVE_THRESHOLD:-0.5}" \
                --revel-threshold "${REVEL_THRESHOLD:-0.5}" \
                --cadd-threshold "${CADD_THRESHOLD:-20}" 2>&1 | tee -a "$EXTRACTION_LOG"; then
                log_info "[$CALLER] High-damage extraction completed"
            else
                log_warn "[$CALLER] High-damage extraction failed (see $EXTRACTION_LOG)"
            fi

            # VCFをgzip圧縮・インデックス作成
            for vcf in "$BASE_DIR/high_damage/trio"_*.vcf; do
                [[ -f "$vcf" ]] || continue
                log_info "[$CALLER] Compressing: $(basename $vcf)"
                bgzip -@ $BGZIP_THREADS -f "$vcf"
                tabix -f -p vcf "${vcf}.gz" 2>/dev/null || true
            done
        fi

        # 結果カウント表示
        for category in HIGH_impact clinvar_PLP alphamissense spliceai popeve hgmd_dm revel cadd; do
            local vcf_file="$BASE_DIR/high_damage/trio_${category}.vcf.gz"
            if [[ -f "$vcf_file" ]]; then
                local cnt=$(bcftools view -H "$vcf_file" 2>/dev/null | wc -l)
                log_info "[$CALLER] ${category}: $cnt variants"
            fi
        done

        # High-damage Excel変換 (フラグに基づいて個別に出力) - vep115環境でpysamを使用
        if [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
            log_info "[$CALLER] Creating high-damage Excel files (based on flags)"
            mkdir -p "$BASE_DIR/excel"

            # カテゴリとフラグのマッピング
            declare -A EXCEL_FLAGS=(
                ["HIGH_impact"]="$EXCEL_HIGH_IMPACT"
                ["clinvar_PLP"]="$EXCEL_CLINVAR_PLP"
                ["alphamissense"]="$EXCEL_ALPHAMISSENSE"
                ["spliceai"]="$EXCEL_SPLICEAI"
                ["popeve"]="$EXCEL_POPEVE"
                ["hgmd_dm"]="$EXCEL_HGMD_DM"
                ["revel"]="$EXCEL_REVEL"
                ["cadd"]="$EXCEL_CADD"
            )

            for category in HIGH_impact clinvar_PLP alphamissense spliceai popeve hgmd_dm revel cadd; do
                local flag="${EXCEL_FLAGS[$category]}"
                [[ "$flag" != "true" ]] && continue

                local vcf="$BASE_DIR/high_damage/trio_${category}.vcf.gz"
                if [[ ! -f "$vcf" ]]; then
                    log_warn "[$CALLER] VCF not found: $vcf"
                    continue
                fi

                local count=$(zcat "$vcf" 2>/dev/null | grep -v "^#" | wc -l)
                if [[ $count -eq 0 ]]; then
                    log_info "[$CALLER] ${category}: 0 variants, but generating empty Excel file"
                    # 0 variantsでもExcelファイルを生成する（空のファイル）
                    local excel_out="$BASE_DIR/excel/trio_${category}.xlsx"
                    if [[ ! -f "$excel_out" ]]; then
                        # 空のVCFから空のExcelファイルを生成
                        if conda run --no-capture-output -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" \
                            "$vcf" "$excel_out" --mode "$EXCEL_MODE" 2>&1 | tee -a "$BASE_DIR/excel/excel_conversion.log"; then
                            log_info "[$CALLER] Excel created: trio_${category}.xlsx (empty)"
                        fi
                    fi
                    continue
                fi

                local excel_out="$BASE_DIR/excel/trio_${category}.xlsx"
                if [[ -f "$excel_out" ]]; then
                    log_info "[$CALLER] Skipping ${category} (Excel exists)"
                    continue
                fi

                log_info "[$CALLER] Generating Excel: ${category} ($count variants)"
                if conda run --no-capture-output -n "$CONDA_ENV_VEP" python "$VCF_TO_EXCEL_SCRIPT" \
                    "$vcf" "$excel_out" --mode "$EXCEL_MODE" 2>&1 | tee -a "$BASE_DIR/excel/excel_conversion.log"; then
                    log_info "[$CALLER] Excel created: trio_${category}.xlsx"
                else
                    log_warn "[$CALLER] Excel conversion failed for ${category}"
                fi
            done
        else
            log_warn "[$CALLER] VCF_TO_EXCEL_SCRIPT not found: $VCF_TO_EXCEL_SCRIPT"
        fi

        local elapsed=$(end_timer $start)
        record_timing "7B-$CALLER" "High-Damage Extract ($CALLER)" "$elapsed"
    fi

    #--- Step 7C: ACMG Secondary Findings v3.2 ---
    log_info "[$CALLER] Step 7C: Extracting ACMG Secondary Findings v3.2..."
    local SF_PLP_COUNT=0
    if [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" ]]; then
        SF_PLP_COUNT=$(extract_acmg_secondary_findings "$BASE_DIR/vep/trio_vep_full.vcf.gz" "$BASE_DIR" "$PROBAND_ID" || echo "0")
        # Generate VUS watchlist
        generate_vus_watchlist "$BASE_DIR/vep/trio_vep_full.vcf.gz" "$BASE_DIR" "$PROBAND_ID"
    else
        log_warn "[$CALLER] VEP full VCF not found, skipping ACMG SF extraction"
    fi

    #--- Step 8: Slivar ---
    if [[ -n "$PED_FILE" ]] && [[ -f "$PED_FILE" ]]; then
        log_info "[$CALLER] Step 8: Slivar Inheritance Analysis"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_SLIVAR"

        # === AFフィルター前（VEP完全版）でSLIVAR実行 ===
        log_info "[$CALLER] Step 8a: SLIVAR on VEP full (before AF filter)"
        local SLIVAR_LOG="$BASE_DIR/slivar/slivar_${CALLER}.log"
        mkdir -p "$BASE_DIR/slivar"

        # De novo (before AF filter)
        slivar expr --vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --trio "denovo:denovo(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.denovo_full.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar denovo_full failed (exit $?). Check: $SLIVAR_LOG"

        # AR Homo (before AF filter) - FILTERチェック追加
        slivar expr --vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --trio "ar_homo:recessive(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.ar_homo_full.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar ar_homo_full failed (exit $?). Check: $SLIVAR_LOG"

        # Compound Het (before AF filter): 2-step process - gnomAD追加
        slivar expr --vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --pass-only \
            --trio "comphet_side:comphet_side(kid, mom, dad)" \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates_full.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar comphet_candidates_full failed (exit $?). Check: $SLIVAR_LOG"

        if [[ -f "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates_full.vcf" ]]; then
            bgzip -f "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates_full.vcf"
            tabix -f "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates_full.vcf.gz"
            slivar compound-hets --vcf "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates_full.vcf.gz" \
                --ped "$PED_FILE" \
                --sample-field comphet_side \
                -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.compound_het_full.vcf" 2>>"$SLIVAR_LOG" || \
                log_warn "[$CALLER] slivar compound_het_full failed (exit $?). Check: $SLIVAR_LOG"
        fi

        # XL De novo (before AF filter) - X染色体のみ
        slivar expr --vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "(variant.CHROM == 'X' || variant.CHROM == 'chrX') && (variant.FILTER == 'PASS' || variant.FILTER == '.')" \
            --trio "xl_denovo:x_denovo(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.xl_denovo_full.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar xl_denovo_full failed (exit $?). Check: $SLIVAR_LOG"

        # XL Recessive (before AF filter) - X染色体のみ
        slivar expr --vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "(variant.CHROM == 'X' || variant.CHROM == 'chrX') && (variant.FILTER == 'PASS' || variant.FILTER == '.')" \
            --trio "xl_recessive:x_recessive(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.xl_recessive_full.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar xl_recessive_full failed (exit $?). Check: $SLIVAR_LOG"

        # === AFフィルター後でSLIVAR実行 ===
        log_info "[$CALLER] Step 8b: SLIVAR on AF filtered VCF"

        # De novo (after AF filter)
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --trio "denovo:denovo(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.denovo.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar denovo failed (exit $?). Check: $SLIVAR_LOG"

        # AR Homo (after AF filter) - FILTERチェック追加
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --trio "ar_homo:recessive(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.ar_homo.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar ar_homo failed (exit $?). Check: $SLIVAR_LOG"

        # Compound Het (after AF filter): 2-step process - gnomAD & FILTER追加
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --pass-only \
            --trio "comphet_side:comphet_side(kid, mom, dad)" \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar comphet_candidates failed (exit $?). Check: $SLIVAR_LOG"

        if [[ -f "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates.vcf" ]]; then
            bgzip -f "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates.vcf"
            tabix -f "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates.vcf.gz"
            slivar compound-hets --vcf "$BASE_DIR/slivar/${PROBAND_ID}_trio.comphet_candidates.vcf.gz" \
                --ped "$PED_FILE" \
                --sample-field comphet_side \
                -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.compound_het.vcf" 2>>"$SLIVAR_LOG" || \
                log_warn "[$CALLER] slivar compound_het failed (exit $?). Check: $SLIVAR_LOG"
        fi

        # XL De novo (after AF filter) - X染色体のみ
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "(variant.CHROM == 'X' || variant.CHROM == 'chrX') && (variant.FILTER == 'PASS' || variant.FILTER == '.')" \
            --trio "xl_denovo:x_denovo(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.xl_denovo.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar xl_denovo failed (exit $?). Check: $SLIVAR_LOG"

        # XL Recessive (after AF filter) - X染色体のみ
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "(variant.CHROM == 'X' || variant.CHROM == 'chrX') && (variant.FILTER == 'PASS' || variant.FILTER == '.')" \
            --trio "xl_recessive:x_recessive(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.xl_recessive.vcf" 2>>"$SLIVAR_LOG" || \
            log_warn "[$CALLER] slivar xl_recessive failed (exit $?). Check: $SLIVAR_LOG"

        for f in "$BASE_DIR/slivar"/*.vcf; do
            [[ -f "$f" ]] || continue
            grep -v '##contig=<ID=Lines' "$f" | bgzip -@ $BGZIP_THREADS -c > "${f}.gz"
            tabix -f -p vcf "${f}.gz"
            rm -f "$f"
        done

        local elapsed=$(end_timer $start)
        record_timing "8-$CALLER" "Slivar ($CALLER)" "$elapsed"

        log_info "[$CALLER] Step 8B: Sorting Slivar results by priority"
        # Use base conda python for Python scripts (slivar_env doesn't have python)
        "$SORT_SLIVAR_PYTHON" "$SORT_SLIVAR_SCRIPT" \
            --denovo "$BASE_DIR/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" \
            --ar "$BASE_DIR/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" \
            --comphet "$BASE_DIR/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz" \
            --output-dir "$BASE_DIR/slivar" \
            --sample-id "${PROBAND_ID}_trio" 2>/dev/null || log_warn "[$CALLER] Slivar sorting failed (non-critical)"

        for vcf_file in "$BASE_DIR/slivar/${PROBAND_ID}_trio"*.vcf.gz; do
            if [[ -f "$vcf_file" ]]; then
                local vcf_basename=$(basename "$vcf_file" .vcf.gz)
                local excel_file="$BASE_DIR/excel/${vcf_basename}.xlsx"
                if [[ ! -f "$excel_file" ]]; then
                    if [[ -f "$SLIVAR_TO_EXCEL_SCRIPT" ]]; then
                        ~/miniconda3/bin/python "$SLIVAR_TO_EXCEL_SCRIPT" "$vcf_file" "$excel_file" --mode "$EXCEL_MODE" 2>/dev/null || true
                    fi
                fi
            fi
        done
    fi

    #--- Step 8C: Mendelian Consistency Check ---
    log_info "[$CALLER] Step 8C: Mendelian Consistency Check"
    if command -v bcftools &>/dev/null && [[ -f "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" ]]; then
        local mendelian_log="$BASE_DIR/slivar/mendelian_consistency.log"
        local mendelian_start=$(start_timer)

        # bcftools +mendelian でメンデル一貫性を検証
        # PEDファイルが利用可能な場合に実行
        local PED_FILE="$BASE_DIR/trio.ped"
        if [[ ! -f "$PED_FILE" ]]; then
            # PEDファイルを自動生成（Trio構成から）
            PED_FILE="$BASE_DIR/slivar/trio_auto.ped"
            if [[ -n "${PROBAND_ID:-}" && -n "${FATHER_ID:-}" && -n "${MOTHER_ID:-}" ]]; then
                # PEDフォーマット: 5列目=性別(1=男性,2=女性,0=不明), 6列目=表現型(2=affected,1=unaffected)
                local proband_sex_code=0
                case "${PROBAND_SEX:-}" in
                    male|Male|MALE|M|m|1) proband_sex_code=1 ;;
                    female|Female|FEMALE|F|f|2) proband_sex_code=2 ;;
                    *) log_warn "[$CALLER] Proband性別が未指定（PROBAND_SEX設定推奨: X-linked解析精度に影響）" ;;
                esac
                {
                    echo -e "FAM1\t${PROBAND_ID}\t${FATHER_ID}\t${MOTHER_ID}\t${proband_sex_code}\t2"
                    echo -e "FAM1\t${FATHER_ID}\t0\t0\t1\t1"
                    echo -e "FAM1\t${MOTHER_ID}\t0\t0\t2\t1"
                } > "$PED_FILE"
                log_info "[$CALLER] Auto-generated PED file: $PED_FILE"
            fi
        fi

        if [[ -f "$PED_FILE" ]]; then
            # Mendelian error検出 - stdoutにサマリー、stderrにログ
            local mendelian_summary="$BASE_DIR/slivar/mendelian_summary.txt"
            bcftools +mendelian \
                "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" \
                -p "$PED_FILE" \
                -c > "$mendelian_summary" 2>"$mendelian_log" || true

            # Mendelianエラー率を解析・報告
            local total_sites=$(bcftools view -H "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" 2>/dev/null | wc -l)
            # bcftools +mendelian -c の出力からエラー数を取得
            local mendelian_errors=0
            if [[ -f "$mendelian_summary" ]] && [[ -s "$mendelian_summary" ]]; then
                mendelian_errors=$(awk '/[0-9]/ {sum+=$1} END {print sum+0}' "$mendelian_summary" 2>/dev/null || echo "0")
            fi
            if [[ $total_sites -gt 0 ]]; then
                local error_rate=$(echo "scale=4; $mendelian_errors * 100 / $total_sites" | bc 2>/dev/null || echo "0.0")
                log_info "[$CALLER] Mendelian consistency: $mendelian_errors errors / $total_sites sites (${error_rate}%)"
                # 段階的閾値（Broad Institute準拠）
                if (( $(echo "$error_rate > 3.0" | bc -l 2>/dev/null || echo 0) )); then
                    log_error "[$CALLER] CRITICAL: Mendelianエラー率 ${error_rate}% - サンプルスワップの可能性が高い！解析結果を慎重に検証してください"
                elif (( $(echo "$error_rate > 1.0" | bc -l 2>/dev/null || echo 0) )); then
                    log_warn "[$CALLER] Mendelianエラー率 ${error_rate}% が高い - シーケンス品質またはサンプル同定を確認してください"
                fi
            fi

            # bcftools +mendelian2 でエラーバリアントをタグ付け（利用可能な場合）
            if bcftools plugin -l 2>/dev/null | grep -q "mendelian"; then
                bcftools +mendelian \
                    "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" \
                    -p "$PED_FILE" \
                    -m a \
                    -o "$BASE_DIR/slivar/trio_mendelian_tagged.vcf.gz" \
                    -O z 2>/dev/null || true
                if [[ -f "$BASE_DIR/slivar/trio_mendelian_tagged.vcf.gz" ]]; then
                    tabix -f -p vcf "$BASE_DIR/slivar/trio_mendelian_tagged.vcf.gz"
                    log_info "[$CALLER] Mendelian-tagged VCF created: trio_mendelian_tagged.vcf.gz"
                fi
            fi
        else
            log_warn "[$CALLER] Skipping Mendelian check: PED file not available"
        fi

        local mendelian_elapsed=$(end_timer $mendelian_start)
        record_timing "8C-$CALLER" "Mendelian Check ($CALLER)" "$mendelian_elapsed"
    else
        log_warn "[$CALLER] Skipping Mendelian check: bcftools not available or quality_filtered VCF missing"
    fi

    #--- Step 9: Exomiser ---
    if $RUN_EXOMISER; then
        log_info "[$CALLER] Step 9: Exomiser"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_EXOMISER"

        local EXOMISER_INPUT_VCF="$BASE_DIR/exomiser/input_for_exomiser.vcf"
        # WGS: Exomiserはcoding regionsのみに限定（compound het計算のメモリ対策）
        # AF filteredのVCFを使用し、CSQを除去（ExomiserはCSQ不要、自前でアノテーション）
        local SOURCE_VCF=""
        if [[ -f "$BASE_DIR/vep/trio_af_filtered.vcf.gz" ]]; then
            SOURCE_VCF="$BASE_DIR/vep/trio_af_filtered.vcf.gz"
        else
            SOURCE_VCF="$BASE_DIR/merged/trio_quality_filtered.vcf.gz"
        fi

        bcftools view "$SOURCE_VCF" | bcftools annotate -x INFO/CSQ > "$EXOMISER_INPUT_VCF" 2>/dev/null

        # HPO terms configuration
        local HPO_CONFIG=""
        local PRIORITISER_STEPS=""
        if [[ -n "$HPO_TERMS" ]]; then
            HPO_CONFIG="  hpoIds: [\"$(echo "$HPO_TERMS" | sed 's/ *, */,/g' | sed 's/,/", "/g')\"]"
            PRIORITISER_STEPS="    - omimPrioritiser: {}
    - hiPhivePrioritiser: {}"
        else
            # No HPO terms - run without phenotype prioritization
            HPO_CONFIG="  hpoIds: []"
            PRIORITISER_STEPS="    - omimPrioritiser: {}"
            log_warn "[$CALLER] No HPO terms provided - running Exomiser without phenotype prioritization"
        fi

        # variantEffectFilter (WGSメモリ対策)
        local VARIANT_EFFECT_FILTER_STEP=""
        if [[ "$EXOMISER_VARIANT_EFFECT_FILTER" == "true" ]]; then
            VARIANT_EFFECT_FILTER_STEP="    - variantEffectFilter:
        remove:
          - UPSTREAM_GENE_VARIANT
          - DOWNSTREAM_GENE_VARIANT
          - INTERGENIC_VARIANT
          - REGULATORY_REGION_VARIANT
          - NON_CODING_TRANSCRIPT_VARIANT
          - NON_CODING_TRANSCRIPT_EXON_VARIANT"
            log_info "[$CALLER] Exomiser: variantEffectFilter enabled (non-coding variants excluded)"
        fi

        cat > "$BASE_DIR/exomiser/exomiser_config.yml" << EXOMISER_EOF
analysis:
  genomeAssembly: hg38
  vcf: $EXOMISER_INPUT_VCF
  ped: "$PED_FILE"
  proband: "$PROBAND_ID"
$HPO_CONFIG
  inheritanceModes:
    AUTOSOMAL_DOMINANT: 0.1
    AUTOSOMAL_RECESSIVE_COMP_HET: 2.0
    AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1
    X_DOMINANT: 0.1
    X_RECESSIVE_COMP_HET: 2.0
    X_RECESSIVE_HOM_ALT: 0.1
    MITOCHONDRIAL: 0.2
  frequencySources:
    - THOUSAND_GENOMES
    - GNOMAD_E_AFR
    - GNOMAD_E_AMR
    - GNOMAD_E_EAS
    - GNOMAD_E_NFE
    - GNOMAD_E_SAS
    - GNOMAD_G_AFR
    - GNOMAD_G_AMR
    - GNOMAD_G_EAS
    - GNOMAD_G_NFE
    - GNOMAD_G_SAS
  pathogenicitySources:
    - POLYPHEN
    - MUTATION_TASTER
    - SIFT
    - REVEL
    - MVP
  analysisMode: PASS_ONLY
  steps:
$VARIANT_EFFECT_FILTER_STEP
    - frequencyFilter:
        maxFrequency: $EXOMISER_FREQ_MAX
    - pathogenicityFilter:
        keepNonPathogenic: true
    - inheritanceFilter: {}
$PRIORITISER_STEPS
outputOptions:
  outputDirectory: $BASE_DIR/exomiser
  outputFileName: ${PROBAND_ID}_exomiser
  numGenes: $EXOMISER_NUM_GENES
  outputFormats:
    - HTML
    - TSV_GENE
    - TSV_VARIANT
    - VCF
EXOMISER_EOF

        (cd "$EXOMISER_DIR" && "$EXOMISER_JAVA" -Xmx48g -jar "$EXOMISER_JAR" \
            --analysis "$BASE_DIR/exomiser/exomiser_config.yml") 2>/dev/null || log_warn "[$CALLER] Exomiser execution failed"

        local elapsed=$(end_timer $start)
        record_timing "9-$CALLER" "Exomiser ($CALLER)" "$elapsed"
    fi

    log_done "Downstream analysis completed for $CALLER path"
}

#===============================================================================
#                    AnnotSV統合関数 (SV/CNVアノテーション)
#===============================================================================

annotate_sv_with_annotsv() {
    local sv_dir="$1"
    local tool_name="$2"
    local tool_display_name="${3:-$tool_name}"
    local vcf_pattern="${4:-*.vcf.gz}"
    
    if ! $RUN_ANNOTSV; then
        return
    fi
    
    # ツール別のAnnotSVフラグを確認
    case "$tool_name" in
        "manta")
            [[ "$RUN_ANNOTSV_MANTA" != "true" ]] && return
            ;;
        "delly")
            [[ "$RUN_ANNOTSV_DELLY" != "true" ]] && return
            ;;
        "smoove")
            [[ "$RUN_ANNOTSV_SMOOVE" != "true" ]] && return
            ;;
        "survivor")
            [[ "$RUN_ANNOTSV_SURVIVOR" != "true" ]] && return
            ;;
        "gcnv")
            [[ "$RUN_ANNOTSV_GCNV" != "true" ]] && return
            ;;
        "cnvkit")
            [[ "$RUN_ANNOTSV_CNVKIT" != "true" ]] && return
            ;;
        "clincnv")
            [[ "$RUN_ANNOTSV_CLINCNV" != "true" ]] && return
            ;;
        "excavator2")
            [[ "$RUN_ANNOTSV_EXCAVATOR2" != "true" ]] && return
            ;;
    esac
    
    if [[ ! -x "$ANNOTSV_BIN" ]] || [[ ! -d "$ANNOTSV_DATA" ]]; then
        log_warn "AnnotSV not found or not executable: $ANNOTSV_BIN (or data directory: $ANNOTSV_DATA)"
        return
    fi
    
    # 出力ディレクトリを決定（sv_dirがvcfディレクトリの場合は親ディレクトリにannotatedを作成）
    local annotated_dir
    local unannotated_dir
    if [[ "$sv_dir" == *"/vcf" ]]; then
        annotated_dir="${sv_dir%/vcf}/annotated"
        unannotated_dir="${sv_dir%/vcf}/unannotated"
    else
        annotated_dir="${sv_dir}/annotated"
        unannotated_dir="${sv_dir}/unannotated"
    fi
    
    # annotatedディレクトリとunannotatedディレクトリを事前に作成
    # AnnotSVは内部的にunannotatedディレクトリにエラーログを書き込む可能性があるため
    mkdir -p "$annotated_dir"
    mkdir -p "$unannotated_dir"
    
    log_info "Annotating $tool_display_name results with AnnotSV"
    
    local vcf_count=0
    for vcf in ${sv_dir}/${vcf_pattern}; do
        [[ -f "$vcf" ]] || continue
        vcf_count=$((vcf_count + 1))
        
        local vcf_basename=$(basename "$vcf" .vcf.gz)
        vcf_basename=$(basename "$vcf_basename" .vcf)
        local annotated_output="${annotated_dir}/${vcf_basename}.annotated"
        
        if [[ ! -f "${annotated_output}.annotated.tsv" ]]; then
            log_info "Annotating $tool_display_name: $vcf_basename"
            
            # VCFファイルを前処理（標準染色体のみにフィルタリング）
            # AnnotSVは標準的な染色体名（chr1-chr22, chrX, chrY, chrM）のみを処理できる
            local filtered_vcf="${annotated_dir}/${vcf_basename}.filtered.vcf.gz"
            if [[ ! -f "$filtered_vcf" ]]; then
                log_info "Filtering VCF for AnnotSV (standard chromosomes only): $vcf_basename"
                # 標準染色体のみを抽出（chr1-chr22, chrX, chrY, chrM）
                bcftools view "$vcf" \
                    -r chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY,chrM \
                    -O z -o "$filtered_vcf" 2>/dev/null || {
                    log_warn "VCF filtering failed for $vcf_basename, using original VCF"
                    filtered_vcf="$vcf"
                }
                # インデックスを作成
                if [[ -f "$filtered_vcf" ]] && [[ "$filtered_vcf" != "$vcf" ]]; then
                    tabix -p vcf "$filtered_vcf" 2>/dev/null || true
                fi
            fi
            
            # フィルタリング後のVCFを使用
            local input_vcf="$filtered_vcf"
            if [[ ! -f "$input_vcf" ]]; then
                input_vcf="$vcf"
            fi
            
            # AnnotSVを実行（エラーが発生しても続行）
            # conda環境のライブラリ競合を回避するため、サブシェルで環境変数を完全にunset
            local annotsv_exit_code=0
            (
                unset LD_LIBRARY_PATH
                unset LD_PRELOAD
                unset CONDA_PREFIX
                unset CONDA_DEFAULT_ENV
                # AnnotSV実行
                "$ANNOTSV_BIN" \
                    -SVinputFile "$input_vcf" \
                    -outputFile "$annotated_output" \
                    -genomeBuild GRCh38 \
                    -annotationMode full \
                    -SVminSize 50 \
                    2>&1 | tee -a "${annotated_dir}/annotsv.log"
            ) || annotsv_exit_code=$?
            
            if [[ $annotsv_exit_code -ne 0 ]]; then
                log_warn "AnnotSV exited with error code $annotsv_exit_code for $tool_display_name: $vcf_basename"
                # AnnotSVが失敗した場合でも、BEDファイルが生成されている可能性があるため確認
                # AnnotSVはVCFからBEDに変換した後、エラーが発生する可能性がある
                local bed_files_found=($(find "${annotated_dir}" -name "*AnnotSV_inputSVfile.bed" -type f 2>/dev/null | sort -r || true))
                
                # BEDファイルから直接AnnotSVを再試行（最新のBEDファイルを使用）
                if [[ ${#bed_files_found[@]} -gt 0 ]]; then
                    local bed_file="${bed_files_found[0]}"
                    log_info "Retrying AnnotSV with BED file: $(basename "$bed_file")"
                    local retry_exit_code=0
                    (
                        unset LD_LIBRARY_PATH
                        unset LD_PRELOAD
                        unset CONDA_PREFIX
                        unset CONDA_DEFAULT_ENV
                        "$ANNOTSV_BIN" \
                            -SVinputFile "$bed_file" \
                            -outputFile "$annotated_output" \
                            -genomeBuild GRCh38 \
                            -annotationMode full \
                            -SVminSize 50 \
                            2>&1 | tee -a "${annotated_dir}/annotsv_retry.log"
                    ) || retry_exit_code=$?
                    if [[ $retry_exit_code -ne 0 ]]; then
                        log_warn "AnnotSV retry also failed with exit code $retry_exit_code"
                    else
                        log_info "AnnotSV retry succeeded for $tool_display_name: $vcf_basename"
                    fi
                else
                    log_warn "No BED file found for retry: $vcf_basename"
                fi
            fi
            
            # AnnotSV出力修復: .tmp ファイルにデータがある場合は回復
            # AnnotSVが途中で失敗した場合、ヘッダーのみの.annotated.tsvと
            # データが入った.tmp ファイルが残ることがある
            # 注意: .tmpファイルにはヘッダーが含まれていないため、バックアップからヘッダーを復元する
            local tsv_file="${annotated_output}.annotated.tsv"
            local tmp_file="${tsv_file}.tmp"
            if [[ -f "$tsv_file" ]] && [[ -f "$tmp_file" ]]; then
                local tsv_lines=$(wc -l < "$tsv_file" 2>/dev/null || echo "0")
                local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
                # TSVがヘッダーのみ（1-2行）で、tmpにデータがある場合
                if [[ $tsv_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                    log_info "Repairing AnnotSV output: recovering data from .tmp file ($tmp_lines lines)"
                    # バックアップ（ヘッダー行を含む）
                    cp "$tsv_file" "${tsv_file}.header_only.bak" 2>/dev/null || true
                    # .tmpファイルはデータのみを含むため、ヘッダーを追加して結合
                    if [[ -f "${tsv_file}.header_only.bak" ]] && [[ -s "${tsv_file}.header_only.bak" ]]; then
                        head -1 "${tsv_file}.header_only.bak" > "$tsv_file"
                        cat "$tmp_file" >> "$tsv_file"
                    else
                        # フォールバック: バックアップがない場合はそのままコピー
                        cp "$tmp_file" "$tsv_file"
                    fi
                    log_info "AnnotSV output repaired: $tmp_lines lines recovered with header"
                fi
            fi

            # 追加: annotatedディレクトリ内の全.tmp ファイルを確認して回復
            for tmp_candidate in "${annotated_dir}"/*.annotated.tsv.tmp; do
                [[ -f "$tmp_candidate" ]] || continue
                local base_tsv="${tmp_candidate%.tmp}"
                if [[ -f "$base_tsv" ]]; then
                    local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
                    local tmp_cand_lines=$(wc -l < "$tmp_candidate" 2>/dev/null || echo "0")
                    if [[ $base_lines -le 2 ]] && [[ $tmp_cand_lines -gt 10 ]]; then
                        log_info "Recovering AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_cand_lines lines)"
                        cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                        # ヘッダーを追加してデータを結合
                        if [[ -f "${base_tsv}.header_only.bak" ]] && [[ -s "${base_tsv}.header_only.bak" ]]; then
                            head -1 "${base_tsv}.header_only.bak" > "$base_tsv"
                            cat "$tmp_candidate" >> "$base_tsv"
                        else
                            cp "$tmp_candidate" "$base_tsv"
                        fi
                    fi
                fi
            done

            # 結果ファイルの確認（annotatedまたはunannotatedディレクトリ）
            if [[ -f "${annotated_output}.annotated.tsv" ]]; then
                log_info "AnnotSV completed for $tool_display_name: $vcf_basename"
                
                # AnnotSV結果からExcelファイルを生成
                local excel_output="${annotated_dir}/${vcf_basename}.annotated.xlsx"
                local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
                if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && [[ ! -f "$excel_output" ]]; then
                    log_info "Generating Excel from AnnotSV results: $vcf_basename"
                    python3 "$ANNOTSV_EXCEL_SCRIPT" "${annotated_output}.annotated.tsv" "$excel_output" 2>/dev/null || \
                        log_warn "Excel generation failed for $tool_display_name: $vcf_basename"
                fi
            else
                # AnnotSVが失敗した場合、unannotatedディレクトリを確認
                local unannotated_tsv="${unannotated_dir}/${vcf_basename}.annotated.tsv"
                if [[ -f "$unannotated_tsv" ]]; then
                    # エラーメッセージのみかどうか確認
                    local line_count=$(wc -l < "$unannotated_tsv" 2>/dev/null || echo "0")
                    # ファイルの内容を確認（ヘッダー行があるか、データ行があるか）
                    local has_header=$(head -1 "$unannotated_tsv" 2>/dev/null | grep -c "^#.*SV" || echo "0")
                    local has_data=$(tail -n +2 "$unannotated_tsv" 2>/dev/null | grep -v "^#" | grep -v "^$" | wc -l || echo "0")
                    
                    if [[ $line_count -gt 3 ]] && [[ $has_data -gt 0 ]]; then
                        log_info "Found AnnotSV results in unannotated directory: $vcf_basename"
                        # unannotatedディレクトリの結果をannotatedディレクトリにコピー
                        cp "$unannotated_tsv" "${annotated_output}.annotated.tsv" 2>/dev/null || true
                        # unannotatedディレクトリの結果からExcelを生成
                        local excel_output="${annotated_dir}/${vcf_basename}.annotated.xlsx"
                        local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
                        if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && [[ ! -f "$excel_output" ]]; then
                            log_info "Generating Excel from AnnotSV results (unannotated): $vcf_basename"
                            python3 "$ANNOTSV_EXCEL_SCRIPT" "$unannotated_tsv" "$excel_output" 2>/dev/null || \
                                log_warn "Excel generation failed for $tool_display_name: $vcf_basename"
                        fi
                    else
                        # エラーメッセージの内容をログに記録
                        local error_content=$(head -5 "$unannotated_tsv" 2>/dev/null | tr '\n' '; ' || echo "unknown error")
                        log_warn "AnnotSV failed for $tool_display_name: $vcf_basename (unannotated file has only $line_count lines, data lines: $has_data)"
                        log_warn "Error content: $error_content"
                        # エラーログファイルがあれば内容を確認
                        if [[ -f "${annotated_dir}/annotsv.log" ]]; then
                            local recent_errors=$(tail -20 "${annotated_dir}/annotsv.log" 2>/dev/null | grep -i "error\|fail\|unknown\|can't" | head -5 | tr '\n' '; ' || echo "")
                            if [[ -n "$recent_errors" ]]; then
                                log_warn "AnnotSV log errors: $recent_errors"
                            fi
                        fi
                    fi
                else
                    log_warn "AnnotSV failed for $tool_display_name: $vcf_basename (no output files generated)"
                fi
            fi
        else
            log_info "AnnotSV output already exists for $tool_display_name: $vcf_basename, skipping"
            
            # Excelファイルが存在しない場合は生成
            local annotated_tsv="${annotated_output}.annotated.tsv"
            local excel_output="${annotated_dir}/${vcf_basename}.annotated.xlsx"
            local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
            if [[ -f "$annotated_tsv" ]] && [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from existing AnnotSV results: $vcf_basename"
                python3 "$ANNOTSV_EXCEL_SCRIPT" "$annotated_tsv" "$excel_output" 2>/dev/null || \
                    log_warn "Excel generation failed for $tool_display_name: $vcf_basename"
            fi
        fi
    done
    
    if [[ $vcf_count -eq 0 ]]; then
        log_info "No VCF files found for $tool_display_name annotation"
    fi
}

#===============================================================================
#                    Step 10: CNVkit (共通BAMから)
#===============================================================================

step_10_cnvkit() {
    if should_skip "10"; then log_info "Skipping Step 10"; return; fi
    if ! $RUN_CNVKIT; then log_info "Skipping Step 10 (CNVkit disabled)"; return; fi
    log_step "Step 10: CNVkit (CNV Analysis)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_CNVKIT"

    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -10 | tr '\n' ' ')

    # v6.2: 方法・コントロールの provenance を記録 (統合レポート CNV_Methods シートが読む)
    _write_cnvkit_provenance() {
        local ref_mode="$1"
        {
            echo "ツール: CNVkit $(cnvkit.py version 2>/dev/null || echo unknown)"
            echo "モード: ${ANALYSIS_MODE:-WGS} (--method wgs)"
            [[ -n "${CNV_CONTROL_COHORT:-}" ]] && echo "コントロールコホート指定: $CNV_CONTROL_COHORT (config/cnv_control_cohorts.tsv)"
            echo "対象検体: $OUTPUT_DIR/bam/${PROBAND_ID}.bam"
            echo "リファレンス構築: $ref_mode"
            if [[ "$ref_mode" == "コントロールBAM" ]]; then
                echo "コントロールBAM数: $(echo $CTR_BAMS | wc -w)"
                echo "コントロールBAM: $(echo $CTR_BAMS | tr ' ' ',')"
                echo "コントロール由来: $CTR_BAM_DIR/$CTR_BAM_PATTERN (先頭10検体)"
            fi
            echo "参照ゲノム: $REF"
            echo "処理手順: batch(カバレッジ算出→リファレンス構築→セグメンテーション) → call(絶対コピー数) → export vcf → AnnotSV注釈 → diagram/scatter描画"
            echo "実行日時: $(date '+%Y-%m-%d %H:%M:%S')"
        } > "$OUTPUT_DIR/cnvkit/cnv_methods.txt"
    }

    # v6.2: 事前構築PoNリファレンス (.cnn) があれば最優先 — kit一致・高速・再現的
    if [[ -n "${CNVKIT_REFERENCE_CNN:-}" && -f "${CNVKIT_REFERENCE_CNN:-}" ]]; then
        log_info "Running CNVkit with prebuilt PoN reference: $CNVKIT_REFERENCE_CNN"
        {
            echo "ツール: CNVkit $(cnvkit.py version 2>/dev/null || echo unknown)"
            echo "モード: 事前構築PoNリファレンス (-r)"
            [[ -n "${CNV_CONTROL_COHORT:-}" ]] && echo "コントロールコホート指定: $CNV_CONTROL_COHORT (config/cnv_control_cohorts.tsv)"
            echo "対象検体: $OUTPUT_DIR/bam/${PROBAND_ID}.bam"
            echo "PoNリファレンス: $CNVKIT_REFERENCE_CNN"
            echo "処理手順: batch -r PoN(カバレッジ→正規化→セグメンテーション) → call(絶対コピー数) → export vcf → AnnotSV注釈 → diagram/scatter描画"
            echo "実行日時: $(date '+%Y-%m-%d %H:%M:%S')"
        } > "$OUTPUT_DIR/cnvkit/cnv_methods.txt"

        cnvkit.py batch "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" \
            -r "$CNVKIT_REFERENCE_CNN" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"

        for cns in "$OUTPUT_DIR/cnvkit/segments"/*.cns; do
            [[ -f "$cns" ]] || continue
            cnvkit.py call "$cns" -o "${cns%.cns}.call.cns" 2>/dev/null || true
            cnvkit.py export vcf "${cns%.cns}.call.cns" -o "$OUTPUT_DIR/cnvkit/vcf/$(basename ${cns%.cns}).vcf" 2>/dev/null || true
        done
    elif [[ -n "$CTR_BAMS" ]]; then
        log_info "Running CNVkit with control BAMs"
        _write_cnvkit_provenance "コントロールBAM"

        cnvkit.py batch "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" \
            --normal $CTR_BAMS \
            --fasta "$REF" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --method wgs \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"

        for cns in "$OUTPUT_DIR/cnvkit/segments"/*.cns; do
            [[ -f "$cns" ]] || continue
            cnvkit.py call "$cns" -o "${cns%.cns}.call.cns" 2>/dev/null || true
            cnvkit.py export vcf "${cns%.cns}.call.cns" -o "$OUTPUT_DIR/cnvkit/vcf/$(basename ${cns%.cns}).vcf" 2>/dev/null || true
        done
    else
        log_warn "No control BAMs found, running CNVkit with flat reference"
        _write_cnvkit_provenance "フラットリファレンス (コントロール無し)"
        cnvkit.py batch "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" \
            --fasta "$REF" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --method wgs \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"
        
        for cns in "$OUTPUT_DIR/cnvkit/segments"/*.cns; do
            [[ -f "$cns" ]] || continue
            cnvkit.py call "$cns" -o "${cns%.cns}.call.cns" 2>/dev/null || true
            cnvkit.py export vcf "${cns%.cns}.call.cns" -o "$OUTPUT_DIR/cnvkit/vcf/$(basename ${cns%.cns}).vcf" 2>/dev/null || true
        done
    fi

    # CNVkit プロット生成
    log_info "Generating CNVkit plots"
    mkdir -p "$OUTPUT_DIR/cnvkit/plots"

    for cns in "$OUTPUT_DIR/cnvkit/segments"/*.call.cns; do
        [[ -f "$cns" ]] || continue
        local sample=$(basename "$cns" .call.cns)
        local cnr="${cns%.call.cns}.cnr"

        # Scatter plot (全染色体)
        if [[ -f "$cnr" ]]; then
            log_info "Generating scatter plot: $sample"
            cnvkit.py scatter "$cnr" -s "$cns" \
                -o "$OUTPUT_DIR/cnvkit/plots/${sample}.scatter.png" 2>/dev/null || \
                log_warn "Scatter plot failed for $sample"
        fi

        # Diagram (染色体イデオグラム)
        log_info "Generating diagram: $sample"
        cnvkit.py diagram "$cns" \
            -o "$OUTPUT_DIR/cnvkit/plots/${sample}.diagram.pdf" 2>/dev/null || \
            log_warn "Diagram failed for $sample"

        # 個別染色体プロット (chr1-22, X, Y)
        if [[ -f "$cnr" ]]; then
            for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y; do
                cnvkit.py scatter "$cnr" -s "$cns" -c "chr${chr}" \
                    -o "$OUTPUT_DIR/cnvkit/plots/${sample}.chr${chr}.scatter.png" 2>/dev/null || true
            done
        fi
    done

    log_info "CNVkit plots generated in $OUTPUT_DIR/cnvkit/plots/"

    # AnnotSVでCNV VCFにアノテーションを追加（統合関数を使用）
    if $RUN_ANNOTSV && $RUN_ANNOTSV_CNVKIT; then
        annotate_sv_with_annotsv "$OUTPUT_DIR/cnvkit/vcf" "cnvkit" "CNVkit" "*.vcf"
    fi

    mkdir -p "$OUTPUT_DIR/cnvkit/excel"

    # AnnotSV出力修復: .tmp ファイルからの回復処理（Excel生成前に実行）
    for tmp_file in "$OUTPUT_DIR/cnvkit/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            # TSVがヘッダーのみ（1-2行）で、tmpにデータがある場合
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                log_info "Recovering CNVkit AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # AnnotSVの結果からExcelを生成（優先）
    local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
    if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]] && $RUN_ANNOTSV && $RUN_ANNOTSV_CNVKIT; then
        # annotatedディレクトリの結果からExcelを生成
        for tsv in "$OUTPUT_DIR/cnvkit/annotated"/*.annotated.tsv; do
            [[ -f "$tsv" ]] || continue
            local tsv_lines=$(wc -l < "$tsv" 2>/dev/null || echo "0")
            # ヘッダーのみのファイルはスキップ
            if [[ $tsv_lines -le 2 ]]; then
                log_warn "Skipping empty AnnotSV file: $(basename "$tsv") ($tsv_lines lines)"
                continue
            fi
            local tsv_basename=$(basename "$tsv" .annotated.tsv)
            local excel_out="$OUTPUT_DIR/cnvkit/excel/${tsv_basename}.annotated.xlsx"
            if [[ ! -f "$excel_out" ]]; then
                log_info "Generating Excel from AnnotSV results: $tsv_basename ($tsv_lines lines)"
                python3 "$ANNOTSV_EXCEL_SCRIPT" "$tsv" "$excel_out" 2>/dev/null || \
                    log_warn "AnnotSV Excel generation failed for $tsv_basename"
            fi
        done

        # unannotatedディレクトリの結果からもExcelを生成（エラー時）
        for tsv in "$OUTPUT_DIR/cnvkit/unannotated"/*.annotated.tsv; do
            [[ -f "$tsv" ]] || continue
            local line_count=$(wc -l < "$tsv" 2>/dev/null || echo "0")
            if [[ $line_count -gt 3 ]]; then
                local tsv_basename=$(basename "$tsv" .annotated.tsv)
                local excel_out="$OUTPUT_DIR/cnvkit/excel/${tsv_basename}.annotated.xlsx"
                if [[ ! -f "$excel_out" ]]; then
                    log_info "Generating Excel from AnnotSV results (unannotated): $tsv_basename"
                    python3 "$ANNOTSV_EXCEL_SCRIPT" "$tsv" "$excel_out" 2>/dev/null || \
                        log_warn "AnnotSV Excel generation failed for $tsv_basename"
                fi
            fi
        done

        # .tmpファイルから直接Excel生成（最終フォールバック）
        for tmp_file in "$OUTPUT_DIR/cnvkit/annotated"/*.annotated.tsv.tmp; do
            [[ -f "$tmp_file" ]] || continue
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            [[ $tmp_lines -le 2 ]] && continue
            local tmp_basename=$(basename "$tmp_file" .annotated.tsv.tmp)
            local excel_out="$OUTPUT_DIR/cnvkit/excel/${tmp_basename}.annotated.xlsx"
            # Excelがまだ存在しない場合のみ生成
            if [[ ! -f "$excel_out" ]]; then
                log_info "Generating Excel from .tmp file (fallback): $tmp_basename ($tmp_lines lines)"
                python3 "$ANNOTSV_EXCEL_SCRIPT" "$tmp_file" "$excel_out" 2>/dev/null || \
                    log_warn "Excel generation from .tmp failed for $tmp_basename"
            fi
        done
    fi
    
    # 優先: annotate_cnv.py で詳細アノテーション付きExcelを生成
    # (遺伝子、OMIM、PLI/LOEUF制約スコアを含む)
    local ANNOTATE_CNV_SCRIPT="/home/user/NGS/scripts/annotate_cnv.py"
    if [[ -f "$ANNOTATE_CNV_SCRIPT" ]]; then
        for vcf in "$OUTPUT_DIR/cnvkit/vcf"/*.vcf; do
            [[ -f "$vcf" ]] || continue
            local vcf_basename=$(basename "$vcf" .vcf)
            local excel_out="$OUTPUT_DIR/cnvkit/excel/${vcf_basename}.annotated.xlsx"
            if [[ ! -f "$excel_out" ]]; then
                log_info "Generating annotated Excel (genes, OMIM, PLI): $vcf_basename"
                python3 "$ANNOTATE_CNV_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || {
                    log_warn "annotate_cnv.py failed for $vcf_basename, trying fallback"
                    # フォールバック: シンプルなExcel生成
                    local CNVKIT_EXCEL_SCRIPT="/home/user/NGS/scripts/cnvkit_vcf_to_excel.py"
                    if [[ -f "$CNVKIT_EXCEL_SCRIPT" ]]; then
                        python3 "$CNVKIT_EXCEL_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || true
                    fi
                }
            fi
        done
    else
        # フォールバック: 基本的なExcel生成
        local CNVKIT_EXCEL_SCRIPT="/home/user/NGS/scripts/cnvkit_vcf_to_excel.py"
        if [[ -f "$CNVKIT_EXCEL_SCRIPT" ]]; then
            for vcf in "$OUTPUT_DIR/cnvkit/vcf"/*.vcf; do
                [[ -f "$vcf" ]] || continue
                local vcf_basename=$(basename "$vcf" .vcf)
                local excel_out="$OUTPUT_DIR/cnvkit/excel/${vcf_basename}.annotated.xlsx"
                if [[ ! -f "$excel_out" ]]; then
                    log_info "Generating Excel from VCF: $vcf_basename"
                    python3 "$CNVKIT_EXCEL_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || true
                fi
            done
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "10" "CNVkit" "$elapsed"
    log_done "Step 10 completed in $(format_time $elapsed)"
}

# NOTE: step_12b_excavator2() は下方（Step 12b完全版）で定義されています

#===============================================================================
#                    Step 11: MultiQC
#===============================================================================

step_11_multiqc() {
    if should_skip "11"; then log_info "Skipping Step 11"; return; fi
    log_step "Step 11: MultiQC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    multiqc "$OUTPUT_DIR" \
        -o "$OUTPUT_DIR/multiqc" \
        -n "trio_multiqc_report" \
        --force 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "11" "MultiQC" "$elapsed"
    log_done "Step 11 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 12: GATK gCNV (高精度CNV解析)
#===============================================================================

step_12_gatk_gcnv() {
    if should_skip "12"; then log_info "Skipping Step 12"; return; fi
    if ! $RUN_GATK_GCNV; then log_info "Skipping Step 12 (GATK gCNV disabled)"; return; fi
    log_step "Step 12: GATK gCNV (High-Precision CNV Analysis)"
    local start=$(start_timer)

    local GCNV_DIR="$OUTPUT_DIR/gcnv"
    mkdir -p "$GCNV_DIR"/{counts,ploidy,calls,segments,annotated,unannotated,excel}

    # GATK環境を有効化（複数の環境名に対応）
    # 重要: Java 17が必要なため、conda環境をアクティベートしてから実行
    local GATK_ENV=""
    local GATK_BIN=""
    for env_name in gatk_cnv gatk4_env gatk; do
        local gatk_path="/home/user/miniconda3/envs/${env_name}/share/gatk4-*/gatk"
        gatk_path=$(ls $gatk_path 2>/dev/null | head -1)
        if [[ -f "$gatk_path" ]]; then
            GATK_ENV="$env_name"
            GATK_BIN="gatk"  # conda activate後は単にgatkで呼び出し可能
            log_info "Using GATK from conda environment: $GATK_ENV"
            break
        fi
    done

    if [[ -z "$GATK_ENV" ]]; then
        # システムのgatk
        if command -v gatk &>/dev/null; then
            GATK_BIN="gatk"
        else
            log_warn "GATK not found. Skipping gCNV analysis."
            return
        fi
    fi

    # GATKコマンドをconda環境内で実行するラッパー関数
    run_gatk_cmd() {
        if [[ -n "$GATK_ENV" ]]; then
            (
                source ~/miniconda3/etc/profile.d/conda.sh
                conda activate "$GATK_ENV"
                gatk "$@"
            )
        else
            $GATK_BIN "$@"
        fi
    }

    # 対象BAMファイル
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    # v6.2: 事前学習モデル (gcnv-model + ploidy-model) があれば case mode で実行。
    # コホート3検体(trio)での cohort mode より、kit一致の大規模コホート (例:
    # Nanbyome 100検体) で学習済みのモデルの方が denoise 精度が桁違いに良い。
    local GCNV_CASE_MODE=false
    if [[ -n "${GCNV_MODEL_DIR:-}" && -d "${GCNV_MODEL_DIR:-}/gcnv-model" && -d "${GCNV_MODEL_DIR:-}/ploidy-model" ]]; then
        GCNV_CASE_MODE=true
        log_info "gCNV: 事前学習モデルによる case mode: $GCNV_MODEL_DIR"
    fi

    # ターゲット領域（WES用）またはビニング（WGS用）
    local INTERVALS=""
    if $GCNV_CASE_MODE && [[ -n "${CNV_INTERVAL_LIST:-}" && -f "${CNV_INTERVAL_LIST:-}" ]]; then
        # case mode はモデル学習時と同一 interval_list で CollectReadCounts する必要がある
        INTERVALS="$CNV_INTERVAL_LIST"
        log_info "Using model interval_list: $INTERVALS"
    elif [[ -n "$EXOME_TARGETS" && -f "$EXOME_TARGETS" ]]; then
        INTERVALS="$EXOME_TARGETS"
        log_info "Using WES targets: $INTERVALS"
    else
        # WGS用: 1kbビニング（標準染色体のみ）
        INTERVALS="$GCNV_DIR/wgs_1kb_bins.interval_list"
        if [[ ! -f "$INTERVALS" ]]; then
            log_info "WGS mode: creating 1kb bins for standard chromosomes"
            run_gatk_cmd PreprocessIntervals \
                -R "$REF" \
                -L chr1 -L chr2 -L chr3 -L chr4 -L chr5 -L chr6 -L chr7 -L chr8 -L chr9 -L chr10 \
                -L chr11 -L chr12 -L chr13 -L chr14 -L chr15 -L chr16 -L chr17 -L chr18 -L chr19 -L chr20 \
                -L chr21 -L chr22 -L chrX -L chrY \
                --bin-length 1000 \
                --padding 0 \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$INTERVALS" 2>&1 | tee -a "$GCNV_DIR/preprocess_intervals.log" || {
                log_warn "PreprocessIntervals failed. Check $GCNV_DIR/preprocess_intervals.log"
                return
            }
        fi
    fi

    # インターバルファイルの存在確認
    if [[ ! -f "$INTERVALS" ]]; then
        log_warn "Intervals file not created: $INTERVALS. Skipping gCNV."
        return
    fi

    # contig_ploidy_priors.tsv を作成（存在しない場合）
    local PLOIDY_PRIORS="$GCNV_DIR/contig_ploidy_priors.tsv"
    if [[ ! -f "$PLOIDY_PRIORS" ]]; then
        log_info "Creating contig ploidy priors file"
        cat > "$PLOIDY_PRIORS" << 'PRIORS_EOF'
CONTIG_NAME	PLOIDY_PRIOR_0	PLOIDY_PRIOR_1	PLOIDY_PRIOR_2	PLOIDY_PRIOR_3
chr1	0.01	0.01	0.97	0.01
chr2	0.01	0.01	0.97	0.01
chr3	0.01	0.01	0.97	0.01
chr4	0.01	0.01	0.97	0.01
chr5	0.01	0.01	0.97	0.01
chr6	0.01	0.01	0.97	0.01
chr7	0.01	0.01	0.97	0.01
chr8	0.01	0.01	0.97	0.01
chr9	0.01	0.01	0.97	0.01
chr10	0.01	0.01	0.97	0.01
chr11	0.01	0.01	0.97	0.01
chr12	0.01	0.01	0.97	0.01
chr13	0.01	0.01	0.97	0.01
chr14	0.01	0.01	0.97	0.01
chr15	0.01	0.01	0.97	0.01
chr16	0.01	0.01	0.97	0.01
chr17	0.01	0.01	0.97	0.01
chr18	0.01	0.01	0.97	0.01
chr19	0.01	0.01	0.97	0.01
chr20	0.01	0.01	0.97	0.01
chr21	0.01	0.01	0.97	0.01
chr22	0.01	0.01	0.97	0.01
chrX	0.01	0.01	0.97	0.01
chrY	0.01	0.49	0.49	0.01
PRIORS_EOF
    fi

    # Step 12a: CollectReadCounts
    log_info "Step 12a: Collecting read counts"
    local counts_success=0
    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local COUNTS_FILE="$GCNV_DIR/counts/${SAMPLE}.counts.hdf5"

        if [[ ! -f "$COUNTS_FILE" ]]; then
            if [[ ! -f "$BAM" ]]; then
                log_warn "BAM file not found: $BAM. Skipping CollectReadCounts for $SAMPLE"
                continue
            fi

            log_info "CollectReadCounts for $SAMPLE..."
            run_gatk_cmd CollectReadCounts \
                -I "$BAM" \
                -R "$REF" \
                -L "$INTERVALS" \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$COUNTS_FILE" 2>&1 | tee -a "$GCNV_DIR/collect_counts_${SAMPLE}.log" || {
                    log_warn "CollectReadCounts failed for $SAMPLE"
                    continue
                }
        fi
        [[ -f "$COUNTS_FILE" ]] && counts_success=$((counts_success + 1))
    done

    if [[ $counts_success -eq 0 ]]; then
        log_warn "No counts files generated. Skipping remaining gCNV steps."
        return
    fi

    # Step 12b: DetermineGermlineContigPloidy
    log_info "Step 12b: Determining contig ploidy"
    local PLOIDY_DIR="$GCNV_DIR/ploidy"
    local COUNTS_FILES=$(ls "$GCNV_DIR/counts/"*.hdf5 2>/dev/null | tr '\n' ' ')

    if [[ -n "$COUNTS_FILES" ]] && [[ ! -d "$PLOIDY_DIR/ploidy-calls" ]]; then
        if $GCNV_CASE_MODE; then
            # case mode: 学習済み ploidy-model を使用 (-L/priors 不要)
            run_gatk_cmd DetermineGermlineContigPloidy \
                --model "$GCNV_MODEL_DIR/ploidy-model" \
                --input $COUNTS_FILES \
                --output "$PLOIDY_DIR" \
                --output-prefix "ploidy" 2>&1 | tee -a "$GCNV_DIR/ploidy.log" || {
                log_warn "DetermineGermlineContigPloidy (case) failed. Check $GCNV_DIR/ploidy.log"
            }
        else
            run_gatk_cmd DetermineGermlineContigPloidy \
                -L "$INTERVALS" \
                --input $COUNTS_FILES \
                --contig-ploidy-priors "$PLOIDY_PRIORS" \
                --output "$PLOIDY_DIR" \
                --output-prefix "ploidy" 2>&1 | tee -a "$GCNV_DIR/ploidy.log" || {
                log_warn "DetermineGermlineContigPloidy failed. Check $GCNV_DIR/ploidy.log"
            }
        fi
    fi

    # Step 12c: GermlineCNVCaller (case mode: 学習済みモデル / cohort mode: 検体のみ)
    log_info "Step 12c: Calling CNVs"
    local CNV_CALLS_DIR="$GCNV_DIR/calls"

    if [[ -n "$COUNTS_FILES" ]] && [[ -d "$PLOIDY_DIR/ploidy-calls" ]]; then
        if $GCNV_CASE_MODE; then
            run_gatk_cmd GermlineCNVCaller \
                --run-mode CASE \
                --input $COUNTS_FILES \
                --contig-ploidy-calls "$PLOIDY_DIR/ploidy-calls" \
                --model "$GCNV_MODEL_DIR/gcnv-model" \
                --output "$CNV_CALLS_DIR" \
                --output-prefix "gcnv" 2>&1 | tee -a "$GCNV_DIR/gcnv_caller.log" || {
                log_warn "GermlineCNVCaller (case) failed. Check $GCNV_DIR/gcnv_caller.log"
            }
        else
            run_gatk_cmd GermlineCNVCaller \
                --run-mode COHORT \
                -L "$INTERVALS" \
                --input $COUNTS_FILES \
                --contig-ploidy-calls "$PLOIDY_DIR/ploidy-calls" \
                --output "$CNV_CALLS_DIR" \
                --output-prefix "gcnv" 2>&1 | tee -a "$GCNV_DIR/gcnv_caller.log" || {
                log_warn "GermlineCNVCaller failed. Check $GCNV_DIR/gcnv_caller.log"
            }
        fi
    else
        log_warn "Skipping GermlineCNVCaller: missing ploidy-calls"
    fi

    # Step 12d: PostprocessGermlineCNVCalls
    log_info "Step 12d: Postprocessing CNV calls"
    # case mode ではモデルシャードは学習済みモデル側にある
    local MODEL_SHARD="$CNV_CALLS_DIR/gcnv-model"
    $GCNV_CASE_MODE && MODEL_SHARD="$GCNV_MODEL_DIR/gcnv-model"
    for i in "${!BAMS[@]}"; do
        local SAMPLE=$(basename "${BAMS[$i]}" .bam)
        local VCF_OUT="$GCNV_DIR/segments/${SAMPLE}.gcnv.vcf.gz"

        if [[ -d "$CNV_CALLS_DIR/gcnv-calls" ]] && [[ ! -f "$VCF_OUT" ]]; then
            run_gatk_cmd PostprocessGermlineCNVCalls \
                --model-shard-path "$MODEL_SHARD" \
                --calls-shard-path "$CNV_CALLS_DIR/gcnv-calls" \
                --allosomal-contig chrX --allosomal-contig chrY \
                --contig-ploidy-calls "$PLOIDY_DIR/ploidy-calls" \
                --sample-index $i \
                --output-genotyped-intervals "$GCNV_DIR/segments/${SAMPLE}.intervals.vcf.gz" \
                --output-denoised-copy-ratios "$GCNV_DIR/segments/${SAMPLE}.denoised_cr.tsv" \
                --output-genotyped-segments "$VCF_OUT" 2>&1 | tee -a "$GCNV_DIR/postprocess_${SAMPLE}.log" || {
                log_warn "Postprocess failed for $SAMPLE"
            }
        fi
    done

    # AnnotSVでGATK gCNV結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_GCNV; then
        annotate_sv_with_annotsv "$GCNV_DIR/segments" "gcnv" "GATK gCNV" "*.gcnv.vcf.gz"
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理
    for tmp_file in "$GCNV_DIR/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 5 ]]; then
                log_info "Recovering gCNV AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # TSVをExcelに変換（excelディレクトリに出力）
    for i in "${!BAMS[@]}"; do
        local SAMPLE=$(basename "${BAMS[$i]}" .bam)

        # denoised_cr.tsv をExcelに変換
        local tsv_file="$GCNV_DIR/segments/${SAMPLE}.denoised_cr.tsv"
        if [[ -f "$tsv_file" ]]; then
            local excel_file="$GCNV_DIR/excel/${SAMPLE}.denoised_cr.xlsx"
            if [[ ! -f "$excel_file" ]]; then
                log_info "Converting gCNV denoised CR to Excel: $SAMPLE"
                TSV_FILE_ENV="$tsv_file" EXCEL_FILE_ENV="$excel_file" python3 << 'PYEOF'
import pandas as pd
import os
try:
    df = pd.read_csv(os.environ["TSV_FILE_ENV"], sep='\t', comment='@')
    df.to_excel(os.environ["EXCEL_FILE_ENV"], index=False, sheet_name='Denoised_CR')
except: pass
PYEOF
            fi
        fi
    done

    # AnnotSV結果からExcelファイルを生成
    for annotated_tsv in "$GCNV_DIR/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue

        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$GCNV_DIR/excel/${basename_tsv}.xlsx"

        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from gCNV AnnotSV results: $basename_tsv"
            ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF'
import pandas as pd
import os
try:
    df = pd.read_csv(os.environ["ANNOTATED_TSV_ENV"], sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel(os.environ["EXCEL_OUTPUT_ENV"], index=False, sheet_name='gCNV')
except: pass
PYEOF
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "12" "GATK_gCNV" "$elapsed"
    log_done "Step 12 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 12a: ClinCNV (臨床向けCNV解析)
#===============================================================================

step_12a_clincnv() {
    if should_skip "12a"; then log_info "Skipping Step 12a"; return; fi
    if ! $RUN_CLINCNV; then log_info "Skipping Step 12a (ClinCNV disabled)"; return; fi
    log_step "Step 12a: ClinCNV (Clinical-Grade CNV Analysis)"
    local start=$(start_timer)

    local CLINCNV_DIR="$OUTPUT_DIR/clincnv"
    mkdir -p "$CLINCNV_DIR"/{coverage,results}

    # v6.2: 方法・コホートの provenance を記録 (統合レポート CNV_Methods シートが読む)
    {
        local _cohort_cov="${CLINCNV_NORMAL_DIR:-${CLINCNV_COHORT_COV:-/data/extradrive3/ctr/clincnv_cohort/merged/normal_cohort_nochrM.cov}}"
        echo "ツール: ClinCNV (多検体正規化 read-depth CNVコーラー)"
        [[ -n "${CNV_CONTROL_COHORT:-}" ]] && echo "コントロールコホート指定: $CNV_CONTROL_COHORT (config/cnv_control_cohorts.tsv)"
        echo "対象検体: ${PROBAND_ID}, ${FATHER_ID}, ${MOTHER_ID} (各検体を個別解析)"
        echo "正常コホートcov: $_cohort_cov"
        if [[ -f "$_cohort_cov" ]]; then
            echo "コホート検体数: $(head -1 "$_cohort_cov" | awk -F'\t' '{print NF-3}')"
            echo "コホート検体: $(head -1 "$_cohort_cov" | cut -f4- | tr '\t' ',')"
        fi
        echo "処理手順: 検体カバレッジ算出 → コホートcovへマージ → GC/長さ正規化 → 尤度ベースCNVコール → AnnotSV注釈 → Excel出力"
        echo "実行日時: $(date '+%Y-%m-%d %H:%M:%S')"
    } > "$CLINCNV_DIR/cnv_methods.txt"

    # CNVモジュールをsource
    local CNV_MODULE="/home/user/NGS/scripts/modules/cnv_analysis.sh"
    if [[ -f "$CNV_MODULE" ]]; then
        source "$CNV_MODULE"
    else
        log_error "CNV module not found: $CNV_MODULE"
        return
    fi

    # Trio: 各サンプルにClinCNVを実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        log_info "Running ClinCNV for $SAMPLE"

        run_clincnv "$BAM" "$CLINCNV_DIR" "$REF" "$TARGET_BED" "$CLINCNV_NORMAL_DIR" "$((USABLE_CPUS / 4))" || \
            log_warn "ClinCNV failed for $SAMPLE"
    done

    # AnnotSVでClinCNV結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_CLINCNV; then
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local clincnv_vcf="$CLINCNV_DIR/clincnv_${SAMPLE}/${SAMPLE}_clincnv.vcf.gz"
            if [[ -f "$clincnv_vcf" ]]; then
                annotate_sv_with_annotsv "$CLINCNV_DIR/clincnv_${SAMPLE}" "clincnv" "ClinCNV" "${SAMPLE}_clincnv.vcf.gz"
            fi
        done
    fi

    # ClinCNV Excel出力を生成
    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local clincnv_sample_dir="$CLINCNV_DIR/clincnv_${SAMPLE}"
        mkdir -p "$clincnv_sample_dir/excel"

        # ClinCNV TSV結果からExcelを生成
        for tsv_file in "$clincnv_sample_dir/results"/*.tsv; do
            [[ -f "$tsv_file" ]] || continue
            local basename_tsv=$(basename "$tsv_file" .tsv)
            local excel_output="$clincnv_sample_dir/excel/${basename_tsv}.xlsx"
            if [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from ClinCNV results: $basename_tsv"
                TSV_FILE_ENV="$tsv_file" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'CLINCNV_EXCEL_EOF'
import pandas as pd
import sys, os
try:
    tsv_file = os.environ["TSV_FILE_ENV"]
    excel_output = os.environ["EXCEL_OUTPUT_ENV"]
    df = pd.read_csv(tsv_file, sep='\t')
    df.to_excel(excel_output, index=False, sheet_name='ClinCNV_CNVs')
    print(f"Created: {excel_output} ({len(df)} CNVs)")
except Exception as e:
    print(f"Error: {e}", file=sys.stderr)
CLINCNV_EXCEL_EOF
            fi
        done

        # AnnotSV結果からExcelを生成
        for annotated_tsv in "$clincnv_sample_dir/annotated"/*.annotated.tsv; do
            [[ -f "$annotated_tsv" ]] || continue
            local basename_tsv=$(basename "$annotated_tsv" .tsv)
            local excel_output="$clincnv_sample_dir/excel/${basename_tsv}.xlsx"
            if [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from ClinCNV AnnotSV: $basename_tsv"
                TSV_FILE_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'ANNOTSV_EXCEL_EOF'
import pandas as pd
import sys, os
try:
    annotated_tsv = os.environ["TSV_FILE_ENV"]
    excel_output = os.environ["EXCEL_OUTPUT_ENV"]
    df = pd.read_csv(annotated_tsv, sep='\t')
    df.to_excel(excel_output, index=False, sheet_name='ClinCNV_Annotated')
    print(f"Created: {excel_output} ({len(df)} rows)")
except Exception as e:
    print(f"Error: {e}", file=sys.stderr)
ANNOTSV_EXCEL_EOF
            fi
        done
    done

    local elapsed=$(end_timer $start)
    record_timing "12a" "ClinCNV" "$elapsed"
    log_done "Step 12a completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 12b: Excavator2 (WES特化CNV解析)
#===============================================================================

step_12b_excavator2() {
    if should_skip "12b"; then log_info "Skipping Step 12b"; return; fi
    if ! $RUN_EXCAVATOR2; then log_info "Skipping Step 12b (Excavator2 disabled)"; return; fi

    # Excavator2はWESモードでのみ実行可能
    if [[ "$ANALYSIS_MODE" != "wes" ]] || [[ -z "$TARGET_BED" ]]; then
        log_warn "Skipping Step 12b: Excavator2 requires WES mode with TARGET_BED"
        return
    fi

    log_step "Step 12b: Excavator2 (WES-Optimized CNV Analysis)"
    local start=$(start_timer)

    local EXC2_DIR="$OUTPUT_DIR/excavator2"
    mkdir -p "$EXC2_DIR"

    # CNVモジュールをsource
    local CNV_MODULE="/home/user/NGS/scripts/modules/cnv_analysis.sh"
    if [[ -f "$CNV_MODULE" ]]; then
        source "$CNV_MODULE"
    else
        log_error "CNV module not found: $CNV_MODULE"
        return
    fi

    # コントロールBAMを収集（父母をコントロールとして使用可能）
    local NORMAL_BAMS=""
    [[ -n "$FATHER_ID" ]] && [[ -f "$OUTPUT_DIR/bam/${FATHER_ID}.bam" ]] && \
        NORMAL_BAMS="$OUTPUT_DIR/bam/${FATHER_ID}.bam"
    [[ -n "$MOTHER_ID" ]] && [[ -f "$OUTPUT_DIR/bam/${MOTHER_ID}.bam" ]] && \
        NORMAL_BAMS="$NORMAL_BAMS $OUTPUT_DIR/bam/${MOTHER_ID}.bam"

    # Proband BAMに対してExcavator2を実行
    local PROBAND_BAM="$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
    if [[ -f "$PROBAND_BAM" ]]; then
        log_info "Running Excavator2 for $PROBAND_ID"

        run_excavator2 "$PROBAND_BAM" "$EXC2_DIR" "$REF" "$TARGET_BED" "$NORMAL_BAMS" "$((USABLE_CPUS / 4))" || \
            log_warn "Excavator2 failed for $PROBAND_ID"
    fi

    # AnnotSVでExcavator2結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_EXCAVATOR2; then
        local exc2_vcf="$EXC2_DIR/excavator2_${PROBAND_ID}/${PROBAND_ID}_excavator2.vcf.gz"
        if [[ -f "$exc2_vcf" ]]; then
            annotate_sv_with_annotsv "$EXC2_DIR/excavator2_${PROBAND_ID}" "excavator2" "Excavator2" "${PROBAND_ID}_excavator2.vcf.gz"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "12b" "Excavator2" "$elapsed"
    log_done "Step 12b completed in $(format_time $elapsed)"
}

#===============================================================================
#     Step 12c-12f: 追加CNVコーラー (ExomeDepth / XHMM / CNVpytor) + アンサンブル
#===============================================================================
# v6.2: WES設計必須ツールの充足。いずれも kit一致リファレンス
# (cnv_control_cohorts.tsv 経由の EXOMEDEPTH_REF_COUNTS / XHMM_PON_MATRIX /
# CNV_INTERVAL_LIST) が前提。無ければ警告してスキップ (非致命的)。

RUN_EXOMEDEPTH=${RUN_EXOMEDEPTH:-true}
RUN_XHMM=${RUN_XHMM:-true}
RUN_CNVPYTOR=${RUN_CNVPYTOR:-false}   # WGS用 (要 cnvpytor -download 済み)

step_12c_exomedepth() {
    if should_skip "12c"; then log_info "Skipping Step 12c"; return; fi
    if ! $RUN_EXOMEDEPTH; then log_info "Skipping Step 12c (ExomeDepth disabled)"; return; fi
    log_step "Step 12c: ExomeDepth (kit一致参照パネルCNVコール)"
    local start=$(start_timer)
    if [[ -z "${EXOMEDEPTH_REF_COUNTS:-}" || ! -f "${EXOMEDEPTH_REF_COUNTS:-}" ]]; then
        log_warn "ExomeDepth: 参照パネルcounts (EXOMEDEPTH_REF_COUNTS) 未設定 — CNVコホート選択を確認"
        record_timing "12c" "ExomeDepth_NoRef" "$(end_timer $start)"; return
    fi
    if [[ -z "${TARGET_BED:-}" || ! -f "${TARGET_BED:-}" ]]; then
        log_warn "ExomeDepth: TARGET_BED 未設定 (WES必須)"
        record_timing "12c" "ExomeDepth_NoBed" "$(end_timer $start)"; return
    fi
    local ED_DIR="$OUTPUT_DIR/exomedepth"
    mkdir -p "$ED_DIR"
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")
    for BAM in "${BAMS[@]}"; do
        [[ -f "$BAM" ]] || continue
        local S=$(basename "$BAM" .bam)
        if [[ ! -f "$ED_DIR/${S}_exomedepth_calls.tsv" ]]; then
            log_info "ExomeDepth: $S"
            "${EXOMEDEPTH_RSCRIPT:-/home/user/miniconda3/bin/Rscript}" "${_PIPELINE_SCRIPT_DIR}/run_exomedepth.R" "$BAM" "$TARGET_BED" "$REF" \
                "$EXOMEDEPTH_REF_COUNTS" "$ED_DIR/$S" \
                > "$ED_DIR/${S}.log" 2>&1 || log_warn "ExomeDepth failed for $S"
        fi
    done
    record_timing "12c" "ExomeDepth" "$(end_timer $start)"
    log_done "Step 12c completed"
}

step_12d_xhmm() {
    if should_skip "12d"; then log_info "Skipping Step 12d"; return; fi
    if ! $RUN_XHMM; then log_info "Skipping Step 12d (XHMM disabled)"; return; fi
    log_step "Step 12d: XHMM (PoN深度行列 + PCA正規化CNVコール)"
    local start=$(start_timer)
    if [[ -z "${XHMM_PON_MATRIX:-}" || ! -f "${XHMM_PON_MATRIX:-}" || \
          -z "${CNV_INTERVAL_LIST:-}" || ! -f "${CNV_INTERVAL_LIST:-}" ]]; then
        log_warn "XHMM: PoN行列/interval_list 未設定 — CNVコホート選択を確認"
        record_timing "12d" "XHMM_NoPoN" "$(end_timer $start)"; return
    fi
    local XH_DIR="$OUTPUT_DIR/xhmm"
    local BAM="$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
    if [[ -f "$BAM" && ! -f "$XH_DIR/${PROBAND_ID}_xhmm_cnv.tsv" ]]; then
        bash "${_PIPELINE_SCRIPT_DIR}/run_xhmm_case.sh" "$BAM" "$XH_DIR" "$PROBAND_ID" \
            "$REF" "$CNV_INTERVAL_LIST" "$XHMM_PON_MATRIX" \
            > "$OUTPUT_DIR/xhmm_run.log" 2>&1 || log_warn "XHMM failed"
        mv -f "$OUTPUT_DIR/xhmm_run.log" "$XH_DIR/" 2>/dev/null || true
    fi
    record_timing "12d" "XHMM" "$(end_timer $start)"
    log_done "Step 12d completed"
}

step_12e_cnvpytor() {
    if should_skip "12e"; then log_info "Skipping Step 12e"; return; fi
    if ! $RUN_CNVPYTOR; then log_info "Skipping Step 12e (CNVpytor disabled)"; return; fi
    if [[ "${ANALYSIS_MODE:-WGS}" == "WES" || "${ANALYSIS_MODE:-WGS}" == "wes" ]]; then
        log_info "Skipping Step 12e (CNVpytorはWGS用)"; return
    fi
    log_step "Step 12e: CNVpytor (WGS read-depth CNV)"
    local start=$(start_timer)
    local PY_DIR="$OUTPUT_DIR/cnvpytor"
    mkdir -p "$PY_DIR"
    local BAM="$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
    if [[ -f "$BAM" && ! -f "$PY_DIR/${PROBAND_ID}_cnvpytor_calls.tsv" ]]; then
        set +u; activate_conda "$CONDA_ENV_QC"; set -u
        cnvpytor -root "$PY_DIR/${PROBAND_ID}.pytor" -rd "$BAM" > "$PY_DIR/cnvpytor.log" 2>&1 && \
        cnvpytor -root "$PY_DIR/${PROBAND_ID}.pytor" -his 1000 10000 >> "$PY_DIR/cnvpytor.log" 2>&1 && \
        cnvpytor -root "$PY_DIR/${PROBAND_ID}.pytor" -partition 1000 10000 >> "$PY_DIR/cnvpytor.log" 2>&1 && \
        cnvpytor -root "$PY_DIR/${PROBAND_ID}.pytor" -call 1000 > "$PY_DIR/${PROBAND_ID}_cnvpytor_calls.tsv" 2>>"$PY_DIR/cnvpytor.log" || \
            log_warn "CNVpytor failed"
    fi
    record_timing "12e" "CNVpytor" "$(end_timer $start)"
    log_done "Step 12e completed"
}

RUN_CONIFER=${RUN_CONIFER:-true}      # CoNIFER-lite (SVD-ZRPKM再実装; XHMMと同じPoN行列を流用)
RUN_ECOLE=${RUN_ECOLE:-false}          # ECOLE-style transformer (要 ECOLE_MODEL 学習済みモデル)
RUN_MLEXONCNV=${RUN_MLEXONCNV:-false}  # ML-ExonCNV (CC BY-NC 4.0 — 商用利用は別途契約要)
# 既定モデル: 院内で学習した ECOLE モデル (存在しなければステップ内でスキップ)
ECOLE_MODEL=${ECOLE_MODEL:-/data/extradrive3/reference/20260318_ReadCount/ecole_training/ecole_nanbyome100.pt}
MLEXONCNV_DIR=${MLEXONCNV_DIR:-/home/user/NGS/tools/ML-ExonCNV}

step_12g_conifer() {
    if should_skip "12g"; then log_info "Skipping Step 12g"; return; fi
    if ! $RUN_CONIFER; then log_info "Skipping Step 12g (CoNIFER disabled)"; return; fi
    log_step "Step 12g: CoNIFER-lite (SVD-ZRPKM CNVコール)"
    local start=$(start_timer)
    local DEPTH="$OUTPUT_DIR/xhmm/${PROBAND_ID}_xhmm_depth.txt"
    if [[ ! -f "$DEPTH" || -z "${XHMM_PON_MATRIX:-}" || ! -f "${XHMM_PON_MATRIX:-}" ]]; then
        log_warn "CoNIFER-lite: XHMM深度ファイル/PoN行列が無い (Step 12d 実行後に有効)"
        record_timing "12g" "CoNIFER_NoInput" "$(end_timer $start)"; return
    fi
    local CF_DIR="$OUTPUT_DIR/conifer"
    mkdir -p "$CF_DIR"
    if [[ ! -f "$CF_DIR/${PROBAND_ID}_conifer_calls.tsv" ]]; then
        python3 "${_PIPELINE_SCRIPT_DIR}/run_conifer_lite.py" \
            --case-depth "$DEPTH" --pon-matrix "$XHMM_PON_MATRIX" \
            --sample "$PROBAND_ID" --out-prefix "$CF_DIR/${PROBAND_ID}" \
            > "$CF_DIR/conifer.log" 2>&1 || log_warn "CoNIFER-lite failed"
    fi
    record_timing "12g" "CoNIFER_lite" "$(end_timer $start)"
    log_done "Step 12g completed"
}

step_12h_ecole() {
    if should_skip "12h"; then log_info "Skipping Step 12h"; return; fi
    if ! $RUN_ECOLE; then log_info "Skipping Step 12h (ECOLE disabled)"; return; fi
    log_step "Step 12h: ECOLE-style transformer CNVコール (EXPERIMENTAL)"
    local start=$(start_timer)
    if [[ -z "$ECOLE_MODEL" || ! -f "$ECOLE_MODEL" ]]; then
        log_warn "ECOLE: 学習済みモデル (ECOLE_MODEL) が未設定 — cnv_wes_pipeline/ecole_cnv.py train でコホート学習後に有効化"
        record_timing "12h" "ECOLE_NoModel" "$(end_timer $start)"; return
    fi
    local EC_DIR="$OUTPUT_DIR/ecole"
    mkdir -p "$EC_DIR"
    # 入力ビン: gCNV の denoised copy ratio を流用
    local BINS=$(ls "$OUTPUT_DIR/gcnv/segments/${PROBAND_ID}"*.denoised_cr.tsv 2>/dev/null | head -1)
    if [[ -z "$BINS" ]]; then
        log_warn "ECOLE: gCNV denoised_cr が無い (Step 12 実行後に有効)"
        record_timing "12h" "ECOLE_NoBins" "$(end_timer $start)"; return
    fi
    python3 "${_PIPELINE_SCRIPT_DIR}/cnv_wes_pipeline/ecole_cnv.py" predict \
        --bins "$BINS" --model "$ECOLE_MODEL" --out "$EC_DIR/${PROBAND_ID}_ecole_calls.tsv" \
        > "$EC_DIR/ecole.log" 2>&1 || log_warn "ECOLE failed"
    record_timing "12h" "ECOLE" "$(end_timer $start)"
    log_done "Step 12h completed"
}

step_12i_mlexoncnv() {
    if should_skip "12i"; then log_info "Skipping Step 12i"; return; fi
    if ! $RUN_MLEXONCNV; then log_info "Skipping Step 12i (ML-ExonCNV disabled)"; return; fi
    log_step "Step 12i: ML-ExonCNV (EXPERIMENTAL / CC BY-NC 4.0)"
    local start=$(start_timer)
    log_warn "ML-ExonCNV: ライセンス注意 — CC BY-NC 4.0 (非商用限定)。臨床検査への商用導入時は開発元と契約要"
    if [[ ! -f "$MLEXONCNV_DIR/ML-ExonCNV.py" ]]; then
        log_warn "ML-ExonCNV 未導入 — scripts/setup/install_mlexoncnv.sh を実行 (control-build によるコントロール構築も必要)"
        record_timing "12i" "MLExonCNV_NotInstalled" "$(end_timer $start)"; return
    fi
    log_warn "ML-ExonCNV: control-build 済みコントロールと入力表 (samplename/XX-XY/BAM/VCF) の構成が必要 — docs/DENOVO_PATHOGENICITY_TOOLS_2026.md 参照。現状は手動実行を想定"
    record_timing "12i" "MLExonCNV_Manual" "$(end_timer $start)"
}

step_12f_cnv_ensemble() {
    if should_skip "12f"; then log_info "Skipping Step 12f"; return; fi
    log_step "Step 12f: CNVアンサンブル (≥2 caller = 高信頼)"
    local start=$(start_timer)
    local ENS_DIR="$OUTPUT_DIR/cnv/ensemble"
    mkdir -p "$ENS_DIR"
    local args=(--out "$ENS_DIR/cnv_ensemble_final.tsv")
    local _g=$(ls "$OUTPUT_DIR/gcnv/segments/${PROBAND_ID}"*.gcnv.vcf.gz 2>/dev/null | head -1)
    [[ -n "$_g" ]] && args+=(--gcnv "$_g")
    local _k=$(ls "$OUTPUT_DIR/cnvkit/segments/${PROBAND_ID}"*.call.cns 2>/dev/null | grep -vE "bintest|call\.call" | head -1)
    [[ -n "$_k" ]] && args+=(--cnvkit "$_k")
    local _c=$(ls "$OUTPUT_DIR/clincnv/clincnv_${PROBAND_ID}/results/"*.tsv 2>/dev/null | head -1)
    [[ -n "$_c" ]] && args+=(--clincnv "$_c")
    local _e=$(ls "$OUTPUT_DIR/exomedepth/${PROBAND_ID}_exomedepth_calls.tsv" 2>/dev/null | head -1)
    [[ -n "$_e" ]] && args+=(--exomedepth "$_e")
    local _x=$(ls "$OUTPUT_DIR/xhmm/${PROBAND_ID}_xhmm_cnv.tsv" 2>/dev/null | head -1)
    [[ -n "$_x" ]] && args+=(--xhmm "$_x")
    local _cf=$(ls "$OUTPUT_DIR/conifer/${PROBAND_ID}_conifer_calls.tsv" 2>/dev/null | head -1)
    [[ -n "$_cf" ]] && args+=(--conifer "$_cf")
    local _cp=$(ls "$OUTPUT_DIR/cnvpytor/${PROBAND_ID}_cnvpytor_calls.tsv" 2>/dev/null | head -1)
    [[ -n "$_cp" ]] && args+=(--cnvpytor "$_cp")
    if [[ ${#args[@]} -le 2 ]]; then
        log_warn "CNVアンサンブル: 入力コール無し — スキップ"
    else
        python3 "${_PIPELINE_SCRIPT_DIR}/cnv_simple_ensemble.py" "${args[@]}" \
            2>&1 | tee "$ENS_DIR/ensemble.log" | tail -3 || log_warn "ensemble failed"
    fi

    # アンサンブルに AnnotSV 注釈 (BED入力) — 統合レポートの遺伝子/ACMG列の源
    if [[ -f "$ENS_DIR/cnv_ensemble_final.tsv" && -x "${ANNOTSV_BIN:-/nonexistent}" ]]; then
        awk -F'\t' 'NR>1 {print $1"\t"$2"\t"$3"\t"$4}' "$ENS_DIR/cnv_ensemble_final.tsv" \
            > "$ENS_DIR/cnv_ensemble.bed"
        if [[ -s "$ENS_DIR/cnv_ensemble.bed" && ! -f "$ENS_DIR/cnv_ensemble_annotsv.tsv" ]]; then
            "$ANNOTSV_BIN" -SVinputFile "$ENS_DIR/cnv_ensemble.bed" \
                -outputFile "$ENS_DIR/cnv_ensemble_annotsv.tsv" -genomeBuild GRCh38 \
                -svtBEDcol 4 > "$ENS_DIR/annotsv.log" 2>&1 || log_warn "ensemble AnnotSV failed"
        fi
    fi

    # CNV総合統合レポート (Excel) — Summary/High_Confidence/Genes_Disease/読み方ガイド
    if [[ -f "${_PIPELINE_SCRIPT_DIR}/generate_cnv_integrated_report.py" ]]; then
        conda run --no-capture-output -n "$CONDA_ENV_QC" python3 \
            "${_PIPELINE_SCRIPT_DIR}/generate_cnv_integrated_report.py" \
            "$OUTPUT_DIR" --sample "$PROBAND_ID" \
            --out "$OUTPUT_DIR/cnv/CNV_integrated_report.xlsx" \
            2>&1 | tail -2 || log_warn "CNV統合レポート生成失敗 (非致命的)"
        # 統合レポートディレクトリにもコピー
        if [[ -f "$OUTPUT_DIR/cnv/CNV_integrated_report.xlsx" && -d "$OUTPUT_DIR/integrated_report" ]]; then
            cp -f "$OUTPUT_DIR/cnv/CNV_integrated_report.xlsx" "$OUTPUT_DIR/integrated_report/" || true
        fi
    fi

    record_timing "12f" "CNV_Ensemble" "$(end_timer $start)"
    log_done "Step 12f completed"
}

#===============================================================================
#                    Step 13: ExpansionHunter (STR/リピート伸長)
#===============================================================================

step_13_expansion_hunter() {
    if should_skip "13"; then log_info "Skipping Step 13"; return; fi
    if ! $RUN_EXPANSION_HUNTER; then log_info "Skipping Step 13 (ExpansionHunter disabled)"; return; fi
    log_step "Step 13: ExpansionHunter (STR/Repeat Expansion Detection)"
    local start=$(start_timer)

    local EH_DIR="$OUTPUT_DIR/expansion_hunter"
    mkdir -p "$EH_DIR"

    # ExpansionHunter パス
    local EH_BIN="/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter"
    local VARIANT_CATALOG="/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/grch38/variant_catalog.json"

    if [[ ! -x "$EH_BIN" ]]; then
        log_warn "ExpansionHunter not found: $EH_BIN"
        return
    fi

    if [[ ! -f "$VARIANT_CATALOG" ]]; then
        log_warn "Variant catalog not found: $VARIANT_CATALOG"
        return
    fi

    # 各サンプルに対して実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local OUTPUT_PREFIX="$EH_DIR/${SAMPLE}"

        if [[ ! -f "${OUTPUT_PREFIX}.vcf" ]]; then
            log_info "Running ExpansionHunter for $SAMPLE"

            "$EH_BIN" \
                --reads "$BAM" \
                --reference "$REF" \
                --variant-catalog "$VARIANT_CATALOG" \
                --output-prefix "$OUTPUT_PREFIX" \
                --threads $((USABLE_CPUS / 4)) 2>/dev/null || log_warn "ExpansionHunter failed for $SAMPLE"

            # VCFをbgzip圧縮
            if [[ -f "${OUTPUT_PREFIX}.vcf" ]]; then
                bgzip -f "${OUTPUT_PREFIX}.vcf"
                tabix -p vcf "${OUTPUT_PREFIX}.vcf.gz"
            fi
        else
            log_info "ExpansionHunter output exists for $SAMPLE"
        fi
    done

    # サマリー生成
    log_info "Generating ExpansionHunter summary"
    echo -e "Sample\tLocus\tGenotype\tRepeatUnit\tStatus" > "$EH_DIR/expansion_summary.tsv"

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local JSON_FILE="$EH_DIR/${SAMPLE}.json"

        if [[ -f "$JSON_FILE" ]]; then
            JSON_FILE_ENV="$JSON_FILE" SAMPLE_ENV="$SAMPLE" python3 << 'PYEOF' >> "$EH_DIR/expansion_summary.tsv" 2>/dev/null || true
import json
import os
json_file = os.environ["JSON_FILE_ENV"]
default_sample = os.environ["SAMPLE_ENV"]
with open(json_file) as f:
    data = json.load(f)
sample = data.get('SampleParameters', {}).get('SampleId', default_sample)
for locus in data.get('LocusResults', {}).values():
    name = locus.get('LocusId', 'Unknown')
    alleles = locus.get('AlleleCount', 0)
    genotype = locus.get('Genotype', 'N/A')
    repeat_unit = locus.get('RepeatUnit', 'N/A')
    # 病的範囲チェック（簡易版）
    status = 'Normal'
    if 'HTT' in name and any(int(x) > 36 for x in str(genotype).split('/') if x.isdigit()):
        status = 'EXPANDED'
    elif 'FMR1' in name and any(int(x) > 55 for x in str(genotype).split('/') if x.isdigit()):
        status = 'EXPANDED'
    print(f'{sample}\t{name}\t{genotype}\t{repeat_unit}\t{status}')
PYEOF
        fi
    done

    # TSVをExcelに変換
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$EH_DIR/expansion_summary.tsv" ]]; then
        local excel_file="$EH_DIR/expansion_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting ExpansionHunter TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$EH_DIR/expansion_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "ExpansionHunter Excel conversion failed"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "13" "ExpansionHunter" "$elapsed"
    log_done "Step 13 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 14: Mosaic Variant Detection
#===============================================================================

# Parabricks mutectcaller (GPU版) - tumor-only mode
run_parabricks_mutect_tumor_only() {
    local BAM="$1"
    local RAW_VCF="$2"
    local SAMPLE="$3"
    local LOG_FILE="$4"

    log_info "[GPU] Running Parabricks mutectcaller for $SAMPLE"

    # Docker マウントパス設定（配列ベース）
    local -a LOCAL_MOUNT_ARGS=("${DOCKER_MOUNT_ARGS_BASE[@]}" -v "$(dirname "$REF"):$(dirname "$REF")")
    local -a LOCAL_ENV_ARGS=(-e TMPDIR=/tmp)

    # Parabricks mutectcaller (tumor-only = --in-normal-bam を省略)
    docker run --rm --gpus all --user "$(id -u):$(id -g)" \
        "${LOCAL_ENV_ARGS[@]}" "${LOCAL_MOUNT_ARGS[@]}" \
        "$PB_IMAGE" pbrun mutectcaller \
        --ref "$REF" \
        --in-tumor-bam "$BAM" \
        --tumor-name "$SAMPLE" \
        --out-vcf "$RAW_VCF" \
        --num-gpus 1 \
        2>&1 | tee "$LOG_FILE"

    return ${PIPESTATUS[0]}
}

# GATK Mutect2 (CPU版) - tumor-only mode
run_gatk_mutect2_tumor_only() {
    local BAM="$1"
    local RAW_VCF="$2"
    local SAMPLE="$3"
    local LOG_FILE="$4"

    log_info "[CPU] Running GATK Mutect2 for $SAMPLE"

    gatk Mutect2 \
        -R "$REF" \
        -I "$BAM" \
        --max-mnp-distance 0 \
        -O "$RAW_VCF" 2>&1 | tee -a "$LOG_FILE"

    return ${PIPESTATUS[0]}
}

# 単一サンプルのMosaic検出処理
process_mosaic_sample() {
    local BAM="$1"
    local MOSAIC_DIR="$2"
    local USE_GPU="$3"

    local SAMPLE=$(basename "$BAM" .bam)
    local RAW_VCF="$MOSAIC_DIR/${SAMPLE}.mutect2.vcf.gz"
    local FILTERED_VCF="$MOSAIC_DIR/${SAMPLE}.mosaic_candidates.vcf.gz"
    local LOG_FILE="$MOSAIC_DIR/mutect2_${SAMPLE}.log"

    if [[ -f "$FILTERED_VCF" ]]; then
        echo "[EXISTS] $SAMPLE"
        return 0
    fi

    if [[ ! -f "$BAM" ]]; then
        echo "[SKIP] $SAMPLE - BAM not found"
        return 1
    fi

    local SUCCESS=false

    # Parabricks GPU版を試行
    if [[ "$USE_GPU" == "true" ]]; then
        if run_parabricks_mutect_tumor_only "$BAM" "$RAW_VCF" "$SAMPLE" "$LOG_FILE"; then
            SUCCESS=true
        else
            echo "[WARN] GPU mutectcaller failed for $SAMPLE, falling back to GATK CPU"
        fi
    fi

    # GPU版が失敗またはCPU版が選択されている場合
    if [[ "$SUCCESS" != "true" ]]; then
        if run_gatk_mutect2_tumor_only "$BAM" "$RAW_VCF" "$SAMPLE" "$LOG_FILE"; then
            SUCCESS=true
        else
            echo "[ERROR] Mutect2 failed for $SAMPLE"
            return 1
        fi
    fi

    # FilterMutectCalls
    if [[ -f "$RAW_VCF" ]]; then
        gatk FilterMutectCalls \
            -R "$REF" \
            -V "$RAW_VCF" \
            -O "${RAW_VCF%.vcf.gz}.filtered.vcf.gz" 2>/dev/null || true

        # VAFフィルタリング (1-40%)
        bcftools view -f PASS "${RAW_VCF%.vcf.gz}.filtered.vcf.gz" 2>/dev/null | \
        bcftools filter -i 'FORMAT/AF >= 0.01 && FORMAT/AF <= 0.40' 2>/dev/null | \
        bgzip -c > "$FILTERED_VCF" 2>/dev/null || true

        tabix -p vcf "$FILTERED_VCF" 2>/dev/null || true

        local COUNT=$(bcftools view -H "$FILTERED_VCF" 2>/dev/null | wc -l || echo "0")
        echo "[DONE] $SAMPLE: $COUNT mosaic candidates"
    fi

    return 0
}

step_14_mosaic() {
    if should_skip "14"; then log_info "Skipping Step 14"; return; fi
    if ! $RUN_MOSAIC; then log_info "Skipping Step 14 (Mosaic detection disabled)"; return; fi

    local start=$(start_timer)
    local MOSAIC_DIR="$OUTPUT_DIR/mosaic"
    mkdir -p "$MOSAIC_DIR"

    # GPU利用可否の判定
    local USE_GPU="false"
    if [[ "$USE_PARABRICKS_MUTECT" == "true" ]]; then
        if nvidia-smi &>/dev/null && docker image inspect $PB_IMAGE &>/dev/null; then
            USE_GPU="true"
            log_step "Step 14: Mosaic Variant Detection (Parabricks GPU mutectcaller)"
            log_info "GPU acceleration enabled - expected ~5-10x faster than GATK"
        else
            log_warn "Parabricks requested but GPU/Docker not available, falling back to GATK CPU"
            USE_GPU="false"
        fi
    fi

    if [[ "$USE_GPU" != "true" ]]; then
        log_step "Step 14: Mosaic Variant Detection (GATK Mutect2 CPU)"
        activate_conda "$CONDA_ENV_GATK"
    fi

    # BAMファイルリストの作成
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    # GPU版: 並列処理 (バックグラウンドジョブ)
    if [[ "$USE_GPU" == "true" ]]; then
        log_info "Processing ${#BAMS[@]} samples with GPU acceleration..."

        # サンプルを順次処理（GPUメモリの競合を避けるため）
        # 将来的には複数GPUで並列化可能
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            log_info "Processing $SAMPLE with Parabricks mutectcaller..."
            process_mosaic_sample "$BAM" "$MOSAIC_DIR" "true"
        done
    else
        # CPU版: 順次処理
        activate_conda "$CONDA_ENV_GATK"
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            log_info "Processing $SAMPLE with GATK Mutect2..."
            process_mosaic_sample "$BAM" "$MOSAIC_DIR" "false"
        done
    fi

    # TSVサマリー生成
    log_info "Generating mosaic summary"
    echo -e "Sample\tCHROM\tPOS\tREF\tALT\tVAF\tDP\tGene" > "$MOSAIC_DIR/mosaic_summary.tsv"

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local FILTERED_VCF="$MOSAIC_DIR/${SAMPLE}.mosaic_candidates.vcf.gz"

        if [[ -f "$FILTERED_VCF" ]]; then
            bcftools query -f "$SAMPLE\t%CHROM\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t.\n" "$FILTERED_VCF" 2>/dev/null \
                >> "$MOSAIC_DIR/mosaic_summary.tsv" || true
        fi
    done

    # TSVをExcelに変換
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$MOSAIC_DIR/mosaic_summary.tsv" ]]; then
        local excel_file="$MOSAIC_DIR/mosaic_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting Mosaic TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$MOSAIC_DIR/mosaic_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "Mosaic Excel conversion failed"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "14" "Mosaic_Detection" "$elapsed"
    log_done "Step 14 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 15: mtDNA Analysis (ミトコンドリアDNA解析)
#===============================================================================

step_15_mtdna() {
    if should_skip "15"; then log_info "Skipping Step 15"; return; fi
    if ! $RUN_MTDNA; then log_info "Skipping Step 15 (mtDNA analysis disabled)"; return; fi
    log_step "Step 15: mtDNA Analysis (Mitochondrial DNA)"
    local start=$(start_timer)

    local MTDNA_DIR="$OUTPUT_DIR/mtdna"
    mkdir -p "$MTDNA_DIR"/{results,excel}

    activate_conda "$CONDA_ENV_GATK"

    # ミトコンドリア参照（chrM）
    local MT_REF="$REF"

    # .dictファイルの確認と自動作成
    local REF_DICT="${MT_REF%.fasta}.dict"
    [[ "$MT_REF" == *.fa ]] && REF_DICT="${MT_REF%.fa}.dict"
    if [[ ! -f "$REF_DICT" ]]; then
        log_info "Creating sequence dictionary: $REF_DICT"
        gatk CreateSequenceDictionary -R "$MT_REF" -O "$REF_DICT" 2>/dev/null || {
            # Picardでリトライ
            picard CreateSequenceDictionary R="$MT_REF" O="$REF_DICT" 2>/dev/null || {
                log_warn "Failed to create sequence dictionary"
                local elapsed=$(end_timer $start)
                record_timing "15" "mtDNA_Skipped" "$elapsed"
                return
            }
        }
        log_info "Sequence dictionary created successfully"
    fi

    # .faiファイルの確認
    if [[ ! -f "${MT_REF}.fai" ]]; then
        log_info "Creating FASTA index: ${MT_REF}.fai"
        samtools faidx "$MT_REF" 2>/dev/null || {
            log_warn "Failed to create FASTA index"
            local elapsed=$(end_timer $start)
            record_timing "15" "mtDNA_Skipped" "$elapsed"
            return
        }
    fi

    # 各サンプルに対して実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    # mtDNAコピー数ファイルのヘッダー初期化
    echo -e "Sample\tmtDNA_Depth\tAutosomal_Depth\tCopy_Number" > "$MTDNA_DIR/mtdna_copy_number.tsv"

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local MT_VCF="$MTDNA_DIR/${SAMPLE}.mtdna.vcf.gz"

        if [[ ! -f "$MT_VCF" ]]; then
            log_info "Running mtDNA analysis for $SAMPLE"

            # chrMのみ抽出
            local MT_BAM="$MTDNA_DIR/${SAMPLE}.chrM.bam"
            samtools view -b "$BAM" chrM > "$MT_BAM" 2>/dev/null || {
                # chrMTも試す
                samtools view -b "$BAM" chrMT > "$MT_BAM" 2>/dev/null || {
                    log_warn "No chrM/chrMT reads found for $SAMPLE"
                    continue
                }
            }

            # BAMファイルサイズ確認（空でないか）
            if [[ ! -s "$MT_BAM" ]]; then
                log_warn "Empty chrM BAM for $SAMPLE, skipping"
                rm -f "$MT_BAM"
                continue
            fi
            samtools index "$MT_BAM"

            # Mutect2 mitochondria mode
            log_info "Running Mutect2 in mitochondria mode for $SAMPLE"
            gatk Mutect2 \
                -R "$MT_REF" \
                -I "$MT_BAM" \
                -L chrM \
                --mitochondria-mode \
                --max-reads-per-alignment-start 75 \
                --max-mnp-distance 0 \
                -O "$MT_VCF" 2>&1 | tee "$MTDNA_DIR/mutect2_mtdna_${SAMPLE}.log" || {
                    # chrMTでリトライ
                    log_info "Retrying Mutect2 mtDNA with chrMT for $SAMPLE"
                    gatk Mutect2 \
                        -R "$MT_REF" \
                        -I "$MT_BAM" \
                        -L chrMT \
                        --mitochondria-mode \
                        --max-reads-per-alignment-start 75 \
                        --max-mnp-distance 0 \
                        -O "$MT_VCF" 2>&1 | tee -a "$MTDNA_DIR/mutect2_mtdna_${SAMPLE}.log" || {
                            log_warn "Mutect2 mtDNA failed for $SAMPLE"
                            # エラー詳細をログに記録
                            grep -i "error\|exception\|failed" "$MTDNA_DIR/mutect2_mtdna_${SAMPLE}.log" 2>/dev/null | head -5 | while read line; do
                                log_warn "  $line"
                            done || true
                        }
                }

            # FilterMutectCalls
            if [[ -f "$MT_VCF" ]]; then
                log_info "Filtering mtDNA variants for $SAMPLE"
                gatk FilterMutectCalls \
                    -R "$MT_REF" \
                    -V "$MT_VCF" \
                    --mitochondria-mode \
                    -O "${MT_VCF%.vcf.gz}.filtered.vcf.gz" 2>/dev/null || {
                        log_warn "FilterMutectCalls failed for $SAMPLE, using unfiltered VCF"
                    }
            fi

            # mtDNAコピー数推定
            log_info "Estimating mtDNA copy number for $SAMPLE"
            local MT_DEPTH=$(samtools depth "$MT_BAM" 2>/dev/null | awk '{sum+=$3; count++} END {if(count>0) printf "%.4f", sum/count; else print 0}')
            local AUTO_DEPTH=$(samtools depth -r chr1:1-10000000 "$BAM" 2>/dev/null | awk '{sum+=$3; count++} END {if(count>0) printf "%.4f", sum/count; else print 1}')
            local MT_COPY_NUMBER=$(echo "scale=1; $MT_DEPTH / $AUTO_DEPTH * 2" | bc 2>/dev/null || echo "N/A")

            echo -e "$SAMPLE\t$MT_DEPTH\t$AUTO_DEPTH\t$MT_COPY_NUMBER" >> "$MTDNA_DIR/mtdna_copy_number.tsv"
            log_info "mtDNA copy number for $SAMPLE: $MT_COPY_NUMBER (mtDNA depth: $MT_DEPTH, auto depth: $AUTO_DEPTH)"

            # クリーンアップ（一時BAMを削除）
            rm -f "$MT_BAM" "$MT_BAM.bai"
        else
            log_info "mtDNA output exists for $SAMPLE"
        fi
    done

    # MITOMAP/HmtVarアノテーション追加
    log_info "Annotating mtDNA variants with MITOMAP/HmtVar"
    local MITOMAP_DIR="/data/extradrive3/reference/mitomap"
    local MITOMAP_VCF="$MITOMAP_DIR/mtdna_pathogenic_combined.vcf.gz"

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local MT_VCF="$MTDNA_DIR/${SAMPLE}.mtdna.filtered.vcf.gz"
        local ANNOTATED_VCF="$MTDNA_DIR/${SAMPLE}.mtdna.annotated.vcf.gz"

        if [[ -f "$MT_VCF" ]] && [[ -f "$MITOMAP_VCF" ]] && [[ ! -f "$ANNOTATED_VCF" ]]; then
            log_info "Annotating mtDNA variants for $SAMPLE with MITOMAP"
            # bcftoolsでアノテーション追加
            bcftools annotate \
                -a "$MITOMAP_VCF" \
                -c CHROM,POS,REF,ALT,INFO/MITOMAP_DISEASE,INFO/MITOMAP_STATUS \
                "$MT_VCF" \
                -Oz -o "$ANNOTATED_VCF" 2>/dev/null || {
                # シンプルなマッチングでリトライ
                bcftools annotate \
                    -a "$MITOMAP_VCF" \
                    -c CHROM,POS,INFO \
                    "$MT_VCF" \
                    -Oz -o "$ANNOTATED_VCF" 2>/dev/null || {
                    log_warn "MITOMAP annotation failed for $SAMPLE, using unannotated VCF"
                    cp "$MT_VCF" "$ANNOTATED_VCF"
                }
            }
            tabix -p vcf "$ANNOTATED_VCF" 2>/dev/null || true
        fi
    done

    # ヘテロプラスミーサマリー（MITOMAP情報付き）
    log_info "Generating heteroplasmy summary with MITOMAP annotations"
    echo -e "Sample\tPOS\tREF\tALT\tHeteroplasmy%\tDepth\tMITOMAP_Disease\tMITOMAP_Status" > "$MTDNA_DIR/heteroplasmy_summary.tsv"

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local ANNOTATED_VCF="$MTDNA_DIR/${SAMPLE}.mtdna.annotated.vcf.gz"
        local MT_VCF="$MTDNA_DIR/${SAMPLE}.mtdna.filtered.vcf.gz"
        local VCF_TO_USE="${ANNOTATED_VCF}"
        [[ ! -f "$ANNOTATED_VCF" ]] && VCF_TO_USE="$MT_VCF"

        if [[ -f "$VCF_TO_USE" ]]; then
            bcftools query -f "$SAMPLE\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t%INFO/MITOMAP_DISEASE\t%INFO/MITOMAP_STATUS\n" "$VCF_TO_USE" 2>/dev/null | \
            awk -F'\t' '{$5=sprintf("%.1f", $5*100); gsub(/\./, "-", $7); gsub(/\./, "-", $8); print}' OFS='\t' \
                >> "$MTDNA_DIR/heteroplasmy_summary.tsv" || {
                # アノテーションなしバージョン
                bcftools query -f "$SAMPLE\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t-\t-\n" "$VCF_TO_USE" 2>/dev/null | \
                awk -F'\t' '{$5=sprintf("%.1f", $5*100); print}' OFS='\t' \
                    >> "$MTDNA_DIR/heteroplasmy_summary.tsv" || true
            }
        fi
    done

    # TSVをExcelに変換
    log_info "Converting mtDNA results to Excel"
    mkdir -p "$MTDNA_DIR/excel"

    # Python直接実行でExcel変換（より確実に）
    MTDNA_DIR_ENV="$MTDNA_DIR" python3 << 'PYEOF' 2>&1 | while read line; do log_info "$line"; done || log_warn "mtDNA Excel conversion had issues"
import pandas as pd
import os

mtdna_dir = os.environ["MTDNA_DIR_ENV"]
excel_dir = os.path.join(mtdna_dir, 'excel')
os.makedirs(excel_dir, exist_ok=True)

# mtdna_copy_number.tsv
copy_tsv = os.path.join(mtdna_dir, 'mtdna_copy_number.tsv')
if os.path.exists(copy_tsv):
    try:
        df = pd.read_csv(copy_tsv, sep='\t')
        df.to_excel(os.path.join(excel_dir, 'mtdna_copy_number.xlsx'), index=False, sheet_name='Copy_Number')
        print(f'Created mtdna_copy_number.xlsx')
    except Exception as e:
        print(f'Error: {e}')

# heteroplasmy_summary.tsv
hetero_tsv = os.path.join(mtdna_dir, 'heteroplasmy_summary.tsv')
if os.path.exists(hetero_tsv):
    try:
        df = pd.read_csv(hetero_tsv, sep='\t')
        df.to_excel(os.path.join(excel_dir, 'mtdna_heteroplasmy.xlsx'), index=False, sheet_name='Heteroplasmy')
        print(f'Created mtdna_heteroplasmy.xlsx')
    except Exception as e:
        print(f'Error: {e}')

# 全VCFからバリアント一覧作成
all_variants = []
for f in os.listdir(mtdna_dir):
    if f.endswith('.mtdna.annotated.vcf.gz') or f.endswith('.mtdna.filtered.vcf.gz'):
        sample = f.replace('.mtdna.annotated.vcf.gz', '').replace('.mtdna.filtered.vcf.gz', '')
        vcf_path = os.path.join(mtdna_dir, f)
        try:
            import subprocess
            result = subprocess.run(['bcftools', 'query', '-f', f'{sample}\t%CHROM\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t%FILTER\n', vcf_path],
                                  capture_output=True, text=True)
            for line in result.stdout.strip().split('\n'):
                if line:
                    all_variants.append(line.split('\t'))
        except: pass

if all_variants:
    try:
        df = pd.DataFrame(all_variants, columns=['Sample', 'CHROM', 'POS', 'REF', 'ALT', 'AF', 'DP', 'FILTER'])
        df['AF'] = pd.to_numeric(df['AF'], errors='coerce') * 100
        df.to_excel(os.path.join(excel_dir, 'mtdna_variants.xlsx'), index=False, sheet_name='Variants')
        print(f'Created mtdna_variants.xlsx with {len(all_variants)} variants')
    except Exception as e:
        print(f'Error creating variants Excel: {e}')
PYEOF

    local elapsed=$(end_timer $start)
    record_timing "15" "mtDNA_Analysis" "$elapsed"
    log_done "Step 15 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 16: Manta (SV検出)
#===============================================================================

step_16_manta() {
    if should_skip "16"; then log_info "Skipping Step 16"; return; fi
    if ! $RUN_MANTA; then log_info "Skipping Step 16 (Manta disabled)"; return; fi
    log_step "Step 16: Manta (Structural Variant Detection)"
    local start=$(start_timer)

    local MANTA_DIR="$OUTPUT_DIR/manta"
    mkdir -p "$MANTA_DIR"/{run,results,excel}

    # Manta環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$CONDA_ENV_MANTA"

    # Trio: 各サンプルにMantaを実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local SAMPLE_DIR="$MANTA_DIR/$SAMPLE"
        mkdir -p "$SAMPLE_DIR"/{run,results}

        if [[ ! -f "$SAMPLE_DIR/results/diploidSV.vcf.gz" ]]; then
            local MANTA_OPTS=""
            if $MANTA_EXOME_MODE && [[ -n "$TARGET_BED" && -f "$TARGET_BED" ]]; then
                MANTA_OPTS="--exome --callRegions ${TARGET_BED}.gz"
            fi

            if [[ -f "$MANTA_CONFIG" ]]; then
                rm -rf "$SAMPLE_DIR/run"
                python "$MANTA_CONFIG" \
                    --bam "$BAM" \
                    --referenceFasta "$REF" \
                    --runDir "$SAMPLE_DIR/run" \
                    $MANTA_OPTS 2>/dev/null || {
                    log_warn "Manta configuration failed for $SAMPLE"
                    continue
                }

                if [[ -f "$SAMPLE_DIR/run/runWorkflow.py" ]]; then
                    log_info "Running Manta workflow for $SAMPLE"
                    python "$SAMPLE_DIR/run/runWorkflow.py" -j $((USABLE_CPUS / 4)) 2>&1 | tee -a "$MANTA_DIR/manta_${SAMPLE}.log" || {
                        log_warn "Manta workflow failed for $SAMPLE"
                        # エラーログの最後の10行を表示
                        tail -10 "$MANTA_DIR/manta_${SAMPLE}.log" 2>/dev/null | while read line; do
                            log_warn "  $line"
                        done || true
                    }
                fi

                [[ -d "$SAMPLE_DIR/run/results/variants" ]] && \
                    cp -f "$SAMPLE_DIR/run/results/variants"/*.vcf.gz* "$SAMPLE_DIR/results/" 2>/dev/null || true
            fi
        fi
    done

    # マージしたSVサマリー
    echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$MANTA_DIR/sv_summary.tsv"
    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        [[ -f "$MANTA_DIR/$SAMPLE/results/diploidSV.vcf.gz" ]] && \
        bcftools query -f "$SAMPLE\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
            "$MANTA_DIR/$SAMPLE/results/diploidSV.vcf.gz" 2>/dev/null >> "$MANTA_DIR/sv_summary.tsv" || true
    done

    # AnnotSVでManta結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_MANTA; then
        # 各サンプルのManta結果をアノテーション
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local manta_vcf="$MANTA_DIR/$SAMPLE/results/diploidSV.vcf.gz"
            if [[ -f "$manta_vcf" ]]; then
                mkdir -p "$MANTA_DIR/$SAMPLE/results/annotated" "$MANTA_DIR/$SAMPLE/results/unannotated"
                annotate_sv_with_annotsv "$MANTA_DIR/$SAMPLE/results" "manta" "Manta" "diploidSV.vcf.gz"
            fi
        done
    fi

    # Excel生成（sv_summary.tsv + VCFからの詳細データ）
    log_info "Generating Manta Excel files"
    MANTA_DIR_ENV="$MANTA_DIR" python3 << 'MANTA_EXCEL_EOF'
import pandas as pd
import subprocess
import os
import sys

manta_dir = os.environ["MANTA_DIR_ENV"]
excel_dir = f"{manta_dir}/excel"
os.makedirs(excel_dir, exist_ok=True)

# 1. sv_summary.tsv からサマリーExcel生成
summary_tsv = f"{manta_dir}/sv_summary.tsv"
if os.path.exists(summary_tsv):
    try:
        df = pd.read_csv(summary_tsv, sep='\t')
        if len(df) > 0:
            df.to_excel(f"{excel_dir}/manta_sv_summary.xlsx", index=False, sheet_name='Manta_SVs')
            print(f"Created manta_sv_summary.xlsx ({len(df)} rows)")
    except Exception as e:
        print(f"Summary Excel failed: {e}", file=sys.stderr)

# 2. 各サンプルのVCFから詳細Excel生成
samples = []
for d in os.listdir(manta_dir):
    vcf_path = f"{manta_dir}/{d}/results/diploidSV.vcf.gz"
    if os.path.isdir(f"{manta_dir}/{d}") and os.path.exists(vcf_path):
        samples.append((d, vcf_path))

if samples:
    all_data = []
    for sample, vcf_file in samples:
        try:
            cmd = f"bcftools query -f '{sample}\\t%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\t%INFO/SVLEN\\t%FILTER\\t%QUAL\\n' {vcf_file}"
            result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
            for line in result.stdout.strip().split('\\n'):
                if line:
                    parts = line.split('\\t')
                    if len(parts) >= 8:
                        all_data.append({
                            'Sample': parts[0],
                            'CHROM': parts[1],
                            'POS': parts[2],
                            'END': parts[3],
                            'SVTYPE': parts[4],
                            'SVLEN': parts[5],
                            'FILTER': parts[6],
                            'QUAL': parts[7]
                        })
        except Exception as e:
            print(f"Error processing {sample}: {e}", file=sys.stderr)

    if all_data:
        df = pd.DataFrame(all_data)
        excel_file = f"{excel_dir}/manta_sv_detailed.xlsx"
        try:
            with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
                df.to_excel(writer, sheet_name='All_SVs', index=False)
                for sample, _ in samples:
                    sample_df = df[df['Sample'] == sample]
                    if len(sample_df) > 0:
                        sheet_name = sample[:31]
                        sample_df.to_excel(writer, sheet_name=sheet_name, index=False)
                if len(df) > 0:
                    stats = df.groupby(['Sample', 'SVTYPE']).size().unstack(fill_value=0)
                    stats.to_excel(writer, sheet_name='Statistics')
            print(f"Created manta_sv_detailed.xlsx ({len(df)} SVs)")
        except Exception as e:
            print(f"Detailed Excel failed: {e}", file=sys.stderr)
MANTA_EXCEL_EOF

    # AnnotSV出力修復: .tmp ファイルからの回復処理（各サンプル）
    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local annotated_dir="$MANTA_DIR/$SAMPLE/results/annotated"
        [[ -d "$annotated_dir" ]] || continue

        for tmp_file in "$annotated_dir"/*.annotated.tsv.tmp; do
            [[ -f "$tmp_file" ]] || continue
            local base_tsv="${tmp_file%.tmp}"
            if [[ -f "$base_tsv" ]]; then
                local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
                local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
                if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 5 ]]; then
                    log_info "Recovering Manta AnnotSV data ($SAMPLE): $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                    cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                    cp "$tmp_file" "$base_tsv"
                fi
            fi
        done

        # AnnotSV結果からExcelファイルを生成
        for annotated_tsv in "$annotated_dir"/*.annotated.tsv; do
            [[ -f "$annotated_tsv" ]] || continue
            [[ "$annotated_tsv" == *.bak ]] && continue
            local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
            [[ $tsv_lines -le 2 ]] && continue

            local basename_tsv=$(basename "$annotated_tsv" .tsv)
            local excel_output="$MANTA_DIR/excel/${SAMPLE}_manta_annotsv.xlsx"

            if [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from Manta AnnotSV ($SAMPLE)"
                ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Manta AnnotSV Excel failed for $SAMPLE"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
# Manta AnnotSV TSV columns (BED-like format with VCF fields)
manta_columns = ['CHROM', 'START', 'END', 'SVTYPE', 'Sample', 'ID', 'REF', 'ALT',
                 'QUAL', 'FILTER', 'INFO', 'FORMAT', 'GENOTYPE', 'Annotation_mode']
try:
    df = pd.read_csv(annotated_tsv, sep='\t', header=None, low_memory=False, on_bad_lines='skip')
    if len(df.columns) <= len(manta_columns):
        df.columns = manta_columns[:len(df.columns)]
    else:
        extra = [f'Gene_info_{i}' for i in range(len(df.columns) - len(manta_columns))]
        df.columns = manta_columns + extra
    # Parse INFO field
    def parse_info(info):
        result = {}
        if pd.isna(info): return result
        for item in str(info).split(';'):
            if '=' in item:
                k, v = item.split('=', 1)
                result[k] = v
        return result
    if 'INFO' in df.columns:
        info_parsed = df['INFO'].apply(parse_info)
        df['SVLEN'] = info_parsed.apply(lambda x: x.get('SVLEN', ''))
    if 'GENOTYPE' in df.columns:
        df['GT'] = df['GENOTYPE'].apply(lambda x: str(x).split(':')[0] if pd.notna(x) else '')
    df.to_excel(excel_output, index=False, sheet_name='AnnotSV_Results')
    print(f'Created: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Error: {e}', file=sys.stderr)
PYEOF
            fi
        done
    done

    # 全サンプル統合AnnotSV Excel生成
    log_info "Generating combined Manta AnnotSV Excel"
    MANTA_DIR_ENV="$MANTA_DIR" python3 << 'MANTA_ANNOTSV_COMBINED'
import pandas as pd
import os
import sys

manta_dir = os.environ["MANTA_DIR_ENV"]
excel_dir = f"{manta_dir}/excel"
manta_columns = ['CHROM', 'START', 'END', 'SVTYPE', 'Sample', 'ID', 'REF', 'ALT',
                 'QUAL', 'FILTER', 'INFO', 'FORMAT', 'GENOTYPE', 'Annotation_mode']

all_data = []
for sample_dir in os.listdir(manta_dir):
    annotated_dir = f"{manta_dir}/{sample_dir}/results/annotated"
    if not os.path.isdir(annotated_dir):
        continue
    for tsv_file in os.listdir(annotated_dir):
        if not tsv_file.endswith('.annotated.tsv') or tsv_file.endswith('.bak'):
            continue
        tsv_path = f"{annotated_dir}/{tsv_file}"
        try:
            df = pd.read_csv(tsv_path, sep='\t', header=None, low_memory=False, on_bad_lines='skip')
            if len(df.columns) <= len(manta_columns):
                df.columns = manta_columns[:len(df.columns)]
            else:
                extra = [f'Gene_info_{i}' for i in range(len(df.columns) - len(manta_columns))]
                df.columns = manta_columns + extra
            all_data.append(df)
        except Exception as e:
            print(f"Error reading {tsv_path}: {e}", file=sys.stderr)

if all_data:
    combined = pd.concat(all_data, ignore_index=True)
    combined_path = f"{excel_dir}/manta_annotsv_combined.xlsx"
    with pd.ExcelWriter(combined_path, engine='openpyxl') as writer:
        combined.to_excel(writer, sheet_name='All_Samples', index=False)
        for sample in combined['Sample'].unique():
            sample_df = combined[combined['Sample'] == sample]
            sample_df.to_excel(writer, sheet_name=str(sample)[:31], index=False)
        if 'SVTYPE' in combined.columns:
            svtype_summary = combined['SVTYPE'].value_counts().reset_index()
            svtype_summary.columns = ['SVTYPE', 'Count']
            svtype_summary.to_excel(writer, sheet_name='SVTYPE_Summary', index=False)
    print(f"Combined AnnotSV Excel: {len(combined)} rows")
MANTA_ANNOTSV_COMBINED

    local elapsed=$(end_timer $start)
    record_timing "16" "Manta_SV" "$elapsed"
    log_done "Step 16 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 20: WhatsHap (フェージング)
#===============================================================================

step_20_whatshap() {
    if should_skip "20"; then log_info "Skipping Step 20"; return; fi
    if ! $RUN_WHATSHAP; then log_info "Skipping Step 20 (WhatsHap disabled)"; return; fi
    log_step "Step 20: WhatsHap (Trio Phasing)"
    local start=$(start_timer)

    local PHASING_DIR="$OUTPUT_DIR/phasing"
    mkdir -p "$PHASING_DIR"/{results,excel}

    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$CONDA_ENV_PHASING"

    # Trio用のVCFを探す
    local INPUT_VCF=""
    if [[ -f "$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz"
    elif [[ -f "$OUTPUT_DIR/deepvariant/vep/trio_af_filtered.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/deepvariant/vep/trio_af_filtered.vcf.gz"
    elif [[ -f "$OUTPUT_DIR/gatk/merged/trio_filtered.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/gatk/merged/trio_filtered.vcf.gz"
    fi

    if [[ -z "$INPUT_VCF" || ! -f "$INPUT_VCF" ]]; then
        log_warn "No input VCF found for phasing"
        return
    fi

    local PHASED_VCF="$PHASING_DIR/trio_phased.vcf.gz"

    if [[ ! -f "$PHASED_VCF" ]]; then
        log_info "Running WhatsHap trio phasing"

        # PEDファイルがあればそれを使う（--pedと--ignore-read-groupsは同時使用不可）
        local PED_OPT=""
        local IGNORE_RG_OPT="--ignore-read-groups"
        if [[ -n "$PED_FILE" && -f "$PED_FILE" ]]; then
            PED_OPT="--ped $PED_FILE"
            IGNORE_RG_OPT=""  # --pedを使う場合は--ignore-read-groupsを使わない
            log_info "Using PED file for trio phasing: $PED_FILE"
        fi

        # 全BAMファイル
        local BAM_OPTS=""
        BAM_OPTS="$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
        [[ -n "$FATHER_ID" ]] && BAM_OPTS="$BAM_OPTS $OUTPUT_DIR/bam/${FATHER_ID}.bam"
        [[ -n "$MOTHER_ID" ]] && BAM_OPTS="$BAM_OPTS $OUTPUT_DIR/bam/${MOTHER_ID}.bam"

        activate_conda "$CONDA_ENV_PHASING" 2>/dev/null || {
            log_warn "WhatsHap conda environment not found: $CONDA_ENV_PHASING"
            log_warn "Trying system whatshap..."
        }

        if ! command -v whatshap &>/dev/null; then
            log_warn "WhatsHap not found. Please install whatshap or activate conda environment: $CONDA_ENV_PHASING"
            return
        fi

        log_info "Running WhatsHap with: PED=$PED_OPT IGNORE_RG=$IGNORE_RG_OPT"
        whatshap phase \
            --reference "$REF" \
            --output "$PHASING_DIR/trio_phased.vcf" \
            $IGNORE_RG_OPT \
            $PED_OPT \
            "$INPUT_VCF" \
            $BAM_OPTS 2>&1 | tee "$PHASING_DIR/whatshap.log" || {
                log_warn "WhatsHap phasing failed"
                grep -i "error" "$PHASING_DIR/whatshap.log" 2>/dev/null | head -5 | while read line; do
                    log_warn "  $line"
                done || true
            }

        if [[ -f "$PHASING_DIR/trio_phased.vcf" ]]; then
            bgzip -f "$PHASING_DIR/trio_phased.vcf"
            tabix -p vcf "$PHASED_VCF"
            log_info "Phased VCF created: $PHASED_VCF"
        fi

        # フェージング統計
        if [[ -f "$PHASED_VCF" ]]; then
            whatshap stats "$PHASED_VCF" > "$PHASING_DIR/phasing_stats.txt" 2>/dev/null || true
            log_info "Phasing statistics saved to $PHASING_DIR/phasing_stats.txt"

            # フェーズ率計算（Proband）
            local TOTAL_HET=$(zcat "$PHASED_VCF" 2>/dev/null | grep -v "^#" | cut -f10 | cut -d: -f1 | grep -cE "0.1|1.0" || echo 0)
            local PHASED_HET=$(zcat "$PHASED_VCF" 2>/dev/null | grep -v "^#" | cut -f10 | cut -d: -f1 | grep -c "|" || echo 0)
            if [[ $TOTAL_HET -gt 0 ]]; then
                local RATE=$(echo "scale=1; $PHASED_HET * 100 / $TOTAL_HET" | bc 2>/dev/null || echo "N/A")
                log_info "Phasing rate (Proband): ${RATE}% ($PHASED_HET / $TOTAL_HET het variants)"
            fi
        fi
    fi

    # PhasingサマリーTSV生成
    if [[ -f "$PHASED_VCF" ]]; then
        log_info "Generating phasing summary"

        # 各サンプルのフェーズ済みバリアント数をカウント
        local SAMPLES=$(zcat "$PHASED_VCF" 2>/dev/null | grep "^#CHROM" | cut -f10-)
        echo -e "Sample\tPhased_Het\tUnphased_Het\tTotal_Het\tPhasing_Rate" > "$PHASING_DIR/phasing_summary_by_sample.tsv"

        local col=10
        for SAMPLE in $SAMPLES; do
            local S_TOTAL=$(zcat "$PHASED_VCF" 2>/dev/null | grep -v "^#" | cut -f$col | cut -d: -f1 | grep -cE "0.1|1.0" || echo 0)
            local S_PHASED=$(zcat "$PHASED_VCF" 2>/dev/null | grep -v "^#" | cut -f$col | cut -d: -f1 | grep -c "|" || echo 0)
            local S_UNPHASED=$((S_TOTAL - S_PHASED))
            local S_RATE="N/A"
            [[ $S_TOTAL -gt 0 ]] && S_RATE=$(echo "scale=1; $S_PHASED * 100 / $S_TOTAL" | bc 2>/dev/null || echo "N/A")
            echo -e "$SAMPLE\t$S_PHASED\t$S_UNPHASED\t$S_TOTAL\t${S_RATE}%" >> "$PHASING_DIR/phasing_summary_by_sample.tsv"
            col=$((col + 1))
        done

        # TSVをExcelに変換
        if command -v python3 &>/dev/null && [[ -f "$PHASING_DIR/phasing_summary_by_sample.tsv" ]]; then
            PHASING_DIR_ENV="$PHASING_DIR" python3 << 'PYEOF' 2>/dev/null || log_warn "Phasing Excel conversion failed"
import pandas as pd
import os
phasing_dir = os.environ["PHASING_DIR_ENV"]
df = pd.read_csv(os.path.join(phasing_dir, 'phasing_summary_by_sample.tsv'), sep='\t')
df.to_excel(os.path.join(phasing_dir, 'excel', 'phasing_summary.xlsx'), index=False)
print(f'Excel created: {len(df)} samples')
PYEOF
        fi
    fi

    # --- Step 20B: Compound Het トランス/シス検証 ---
    local PHASED_VCF="$PHASING_DIR/trio_phased.vcf.gz"
    if [[ -f "$PHASED_VCF" ]]; then
        log_info "Step 20B: Compound Het フェーズ検証 (trans/cis判定)"
        local comphet_vcf=""
        # GATK/DeepVariantのcompound het VCFを検索
        for caller_dir in "$OUTPUT_DIR/gatk" "$OUTPUT_DIR/deepvariant"; do
            local candidate="${caller_dir}/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz"
            if [[ -f "$candidate" ]]; then
                comphet_vcf="$candidate"
                break
            fi
        done

        if [[ -n "$comphet_vcf" ]] && [[ -f "$comphet_vcf" ]]; then
            local phase_output="$PHASING_DIR/compound_het_phase_validation.tsv"
            validate_phased_compound_het "$comphet_vcf" "$PHASED_VCF" "$phase_output" "$PROBAND_ID"

            # Excel変換
            if [[ -f "$phase_output" ]] && command -v python3 &>/dev/null; then
                PHASE_TSV="$phase_output" PHASE_EXCEL="$PHASING_DIR/excel/compound_het_phase_validation.xlsx" \
                python3 << 'PYEOF' 2>/dev/null || log_warn "Compound het phase Excel conversion failed"
import pandas as pd
import os
df = pd.read_csv(os.environ["PHASE_TSV"], sep='\t')
df.to_excel(os.environ["PHASE_EXCEL"], index=False)
trans_pairs = len(df[df['PHASE_STATUS'] == 'TRANS']) // 2
cis_pairs = len(df[df['PHASE_STATUS'] == 'CIS']) // 2
print(f'Phase validation: {trans_pairs} TRANS, {cis_pairs} CIS pairs')
PYEOF
            fi
            log_info "Compound het phase validation completed: $phase_output"
        else
            log_info "Compound het VCF not found, skipping phase validation"
        fi
    fi

    local elapsed=$(end_timer $start)
    record_timing "20" "WhatsHap_Phasing" "$elapsed"
    log_done "Step 20 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 21: MEGAnE (モバイルエレメント検出)
#===============================================================================

step_21_megane() {
    if should_skip "21"; then log_info "Skipping Step 21"; return; fi
    if ! $RUN_MEGANE; then log_info "Skipping Step 21 (MEGAnE disabled)"; return; fi
    log_step "Step 21: MEGAnE (Mobile Element Detection)"
    local start=$(start_timer)

    local ME_DIR="$OUTPUT_DIR/mobile_elements"
    mkdir -p "$ME_DIR"/{results,annotated,excel}

    # MEGAnE環境を有効化（サブシェルで実行）
    run_megane_cmd() {
        (
            source ~/miniconda3/etc/profile.d/conda.sh
            conda activate "$CONDA_ENV_MEGANE"
            # htslib用のLD_LIBRARY_PATHを設定
            export LD_LIBRARY_PATH="${MEGANE_DIR}/external/htslib:${LD_LIBRARY_PATH}"
            cd "$MEGANE_DIR"
            python "$@"
        )
    }

    # 旧来のconda activateも実行（他のツール用）
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$CONDA_ENV_MEGANE"

    # k-merデータベースの確認（.mkファイルを探す）
    local KMER_MK=""
    if [[ -d "$MEGANE_KMER_DB" ]]; then
        KMER_MK=$(ls "$MEGANE_KMER_DB"/*.mk 2>/dev/null | head -1)
    fi

    if [[ -z "$KMER_MK" || ! -f "$KMER_MK" ]]; then
        log_warn "MEGAnE k-mer database not found in: $MEGANE_KMER_DB"
        log_info "To create k-mer database, run:"
        log_info "  cd $MEGANE_DIR && python 0_build_kmer_set.py -fa $REF -outdir $MEGANE_KMER_DB"
        log_warn "Skipping MEGAnE (k-mer database not available)"
        local elapsed=$(end_timer $start)
        record_timing "21" "MEGAnE_Skipped" "$elapsed"
        return
    fi
    log_info "Using k-mer database: $KMER_MK"

    # 必須ファイルの確認
    local MISSING_FILES=()
    [[ ! -f "$MEGANE_REF" ]] && MISSING_FILES+=("MEGANE_REF: $MEGANE_REF")
    [[ ! -f "${MEGANE_BLAST_DB}.nsq" ]] && MISSING_FILES+=("BLAST DB: $MEGANE_BLAST_DB")
    [[ ! -f "$MEGANE_REPOUT" ]] && MISSING_FILES+=("RepeatMasker output: $MEGANE_REPOUT")
    [[ ! -f "$MEGANE_REP" ]] && MISSING_FILES+=("Repeat consensus: $MEGANE_REP")
    [[ ! -f "$MEGANE_MAINCHR" ]] && MISSING_FILES+=("Main chromosomes: $MEGANE_MAINCHR")
    [[ ! -f "$MEGANE_REPREMOVE" ]] && MISSING_FILES+=("Non-ME repeats: $MEGANE_REPREMOVE")
    [[ ! -f "$MEGANE_PAA_ME" ]] && MISSING_FILES+=("polyA ME: $MEGANE_PAA_ME")

    if [[ ${#MISSING_FILES[@]} -gt 0 ]]; then
        log_warn "Missing required MEGAnE files:"
        for f in "${MISSING_FILES[@]}"; do log_warn "  $f"; done
        log_warn "Skipping MEGAnE"
        local elapsed=$(end_timer $start)
        record_timing "21" "MEGAnE_Skipped" "$elapsed"
        return
    fi

    # Trio: 各サンプルにMEGAnEを実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local ME_OUTDIR="$ME_DIR/results/${SAMPLE}"
        local ME_VCF_INS="$ME_OUTDIR/genotype_MEI.vcf"
        local ME_VCF_ABS="$ME_OUTDIR/genotype_absent.vcf"

        if [[ ! -f "$ME_VCF_INS" && ! -f "${ME_VCF_INS}.gz" ]]; then
            log_info "Running MEGAnE individual genotyping for $SAMPLE"

            run_megane_cmd 1_indiv_call_genotype.py \
                -i "$BAM" \
                -fa "$MEGANE_REF" \
                -fadb "$MEGANE_BLAST_DB" \
                -mk "$KMER_MK" \
                -rep "$MEGANE_REP" \
                -repout "$MEGANE_REPOUT" \
                -repremove "$MEGANE_REPREMOVE" \
                -pA_ME "$MEGANE_PAA_ME" \
                -mainchr "$MEGANE_MAINCHR" \
                -sample_name "$SAMPLE" \
                -outdir "$ME_OUTDIR" \
                -p $((USABLE_CPUS / 2)) 2>&1 | tee "$ME_DIR/${SAMPLE}_megane.log" || {
                    log_warn "MEGAnE genotyping failed for $SAMPLE, check $ME_DIR/${SAMPLE}_megane.log"
                }

            # 結果の確認
            if [[ -f "$ME_VCF_INS" ]]; then
                local MEI_COUNT=$(grep -cv "^#" "$ME_VCF_INS" 2>/dev/null || echo "0")
                local MEA_COUNT=$(grep -cv "^#" "$ME_VCF_ABS" 2>/dev/null || echo "0")
                log_info "MEGAnE detected $MEI_COUNT ME insertions and $MEA_COUNT ME absences for $SAMPLE"

                # VCFを圧縮・インデックス
                bgzip -f "$ME_VCF_INS" && tabix -p vcf "${ME_VCF_INS}.gz" 2>/dev/null || true
                bgzip -f "$ME_VCF_ABS" && tabix -p vcf "${ME_VCF_ABS}.gz" 2>/dev/null || true
            else
                log_warn "MEGAnE did not produce expected VCF output for $SAMPLE"
            fi
        else
            log_info "MEGAnE results already exist for $SAMPLE, skipping"
        fi
    done

    # MEGAnEサマリーTSV生成
    log_info "Generating MEGAnE summary"
    {
        echo -e "Sample\tType\tChrom\tPos\tEnd\tME_Class\tGenotype\tFilter"
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local ME_OUTDIR="$ME_DIR/results/${SAMPLE}"
            local ME_VCF_INS="${ME_OUTDIR}/genotype_MEI.vcf.gz"
            local ME_VCF_ABS="${ME_OUTDIR}/genotype_absent.vcf.gz"

            if [[ -f "$ME_VCF_INS" ]]; then
                zcat "$ME_VCF_INS" 2>/dev/null | grep -v "^#" | awk -v s="$SAMPLE" '{
                    split($8, info, ";"); me_class=".";
                    for(i in info) { if(info[i] ~ /^MECLASS=/) { split(info[i], a, "="); me_class=a[2] } }
                    print s"\tMEI\t"$1"\t"$2"\t.\t"me_class"\t"$10"\t"$7
                }'
            fi
            if [[ -f "$ME_VCF_ABS" ]]; then
                zcat "$ME_VCF_ABS" 2>/dev/null | grep -v "^#" | awk -v s="$SAMPLE" '{
                    split($8, info, ";"); me_class="."; end=".";
                    for(i in info) {
                        if(info[i] ~ /^MECLASS=/) { split(info[i], a, "="); me_class=a[2] }
                        if(info[i] ~ /^END=/) { split(info[i], a, "="); end=a[2] }
                    }
                    print s"\tMEA\t"$1"\t"$2"\t"end"\t"me_class"\t"$10"\t"$7
                }'
            fi
        done
    } > "$ME_DIR/me_summary.tsv"

    # Excel出力
    if command -v python3 &>/dev/null && [[ -f "$ME_DIR/me_summary.tsv" ]]; then
        ME_DIR_ENV="$ME_DIR" python3 << 'PYEOF' 2>/dev/null || log_warn "Excel creation skipped"
import pandas as pd
import sys
import os
me_dir = os.environ["ME_DIR_ENV"]
try:
    df = pd.read_csv(os.path.join(me_dir, 'me_summary.tsv'), sep='\t')
    df.to_excel(os.path.join(me_dir, 'excel', 'mobile_elements_summary.xlsx'), index=False)
    print(f'Excel created: {len(df)} rows')
except Exception as e:
    print(f'Excel creation failed: {e}', file=sys.stderr)
PYEOF
    fi

    local elapsed=$(end_timer $start)
    record_timing "21" "MEGAnE_ME" "$elapsed"
    log_done "Step 21 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 22: PromoterAI (プロモーター変異解析)
#===============================================================================

step_22_promoterai() {
    if should_skip "22"; then log_info "Skipping Step 22"; return; fi
    if ! $RUN_PROMOTERAI; then log_info "Skipping Step 22 (PromoterAI disabled)"; return; fi
    log_step "Step 22: PromoterAI (Promoter Variant Expression Impact Prediction)"
    local start=$(start_timer)

    local PROMOTERAI_DIR="$OUTPUT_DIR/promoterai"
    mkdir -p "$PROMOTERAI_DIR"

    # PromoterAIモジュールをsource
    local PROMOTERAI_MODULE="/home/user/NGS/scripts/modules/promoterai_analysis.sh"
    if [[ -f "$PROMOTERAI_MODULE" ]]; then
        source "$PROMOTERAI_MODULE"
    else
        log_error "PromoterAI module not found: $PROMOTERAI_MODULE"
        return
    fi

    # モデルディレクトリの確認
    if [[ ! -d "$PROMOTERAI_MODEL_DIR" ]]; then
        log_warn "PromoterAI model not found: $PROMOTERAI_MODEL_DIR"
        log_info "Please download PromoterAI model from Illumina"
        log_info "After downloading, set PROMOTERAI_MODEL_DIR environment variable"
        log_info "Skipping PromoterAI analysis"
        return
    fi

    # プロモーター領域BEDファイルの作成（存在しない場合）
    if [[ ! -f "$PROMOTER_BED" ]]; then
        log_info "Creating promoter region BED file..."
        create_promoter_bed || {
            log_warn "Failed to create promoter BED file"
            return
        }
    fi

    # VEPアノテーション済みVCFを使用
    local INPUT_VCF=""
    if $RUN_DEEPVARIANT && [[ -f "$OUTPUT_DIR/deepvariant/vep/trio_vep_full.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/deepvariant/vep/trio_vep_full.vcf.gz"
        log_info "Using DeepVariant VCF for PromoterAI"
    elif $RUN_GATK && [[ -f "$OUTPUT_DIR/gatk/vep/trio_vep_full.vcf.gz" ]]; then
        INPUT_VCF="$OUTPUT_DIR/gatk/vep/trio_vep_full.vcf.gz"
        log_info "Using GATK VCF for PromoterAI"
    else
        log_warn "No VEP-annotated VCF found, skipping PromoterAI"
        return
    fi

    # 1. プロモーター領域の変異を抽出
    # 注意: 関数からのログ出力を含む可能性があるため、最後の行（ファイルパス）のみを取得
    local PROMOTER_TSV=$(extract_promoter_variants "$INPUT_VCF" "$PROMOTERAI_DIR" "trio_promoter" | tail -1)

    if [[ ! -s "$PROMOTER_TSV" ]]; then
        log_info "No variants found in promoter regions"
        echo "No promoter variants found" > "$PROMOTERAI_DIR/promoterai_summary.txt"
        local elapsed=$(end_timer $start)
        record_timing "22" "PromoterAI_NoVariants" "$elapsed"
        return
    fi

    local variant_count=$(wc -l < "$PROMOTER_TSV")
    log_info "Found $variant_count variants in promoter regions"

    # 2. PromoterAI実行
    local SCORES_TSV=$(run_promoterai "$PROMOTER_TSV" "$PROMOTERAI_DIR" "$REF" | tail -1)

    if [[ ! -f "$SCORES_TSV" ]]; then
        log_warn "PromoterAI scoring failed - using fallback Excel creation"

        # フォールバック: VCFから直接Excel作成
        local PROMOTER_VCF="$PROMOTERAI_DIR/trio_promoter.vcf.gz"
        if [[ -f "$PROMOTER_VCF" ]]; then
            create_fallback_excel_from_vcf "$PROMOTER_VCF" "$PROMOTERAI_DIR" "trio_promoter"
            log_info "Fallback Excel created from VCF"
        fi

        local elapsed=$(end_timer $start)
        record_timing "22" "PromoterAI_Fallback" "$elapsed"
        log_done "Step 22 completed (fallback mode) in $(format_time $elapsed)"
        return
    fi

    # 3. 結果フィルタリング
    local HIGH_IMPACT_TSV=$(filter_promoterai_results "$SCORES_TSV" "$PROMOTERAI_DIR" | tail -1)

    # 4. VCFにスコアを追加
    local ANNOTATED_VCF="$PROMOTERAI_DIR/trio_promoterai_annotated.vcf.gz"
    annotate_vcf_with_promoterai "$INPUT_VCF" "$SCORES_TSV" "$ANNOTATED_VCF"

    # 5. Excel出力
    mkdir -p "$PROMOTERAI_DIR/excel"
    promoterai_to_excel "$HIGH_IMPACT_TSV" "$PROMOTERAI_DIR/excel/trio_promoterai.xlsx"

    # 6. サマリー出力
    local high_count=$(tail -n +2 "$HIGH_IMPACT_TSV" 2>/dev/null | wc -l || echo "0")
    log_info "PromoterAI high-impact variants: $high_count"

    local elapsed=$(end_timer $start)
    record_timing "22" "PromoterAI" "$elapsed"
    log_done "Step 22 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 17: Delly (SV検出)
#===============================================================================

step_17_delly() {
    if should_skip "17"; then log_info "Skipping Step 17"; return; fi
    if ! $RUN_DELLY; then log_info "Skipping Step 17 (Delly disabled)"; return; fi
    log_step "Step 17: Delly (Structural Variant Detection)"
    local start=$(start_timer)

    local DELLY_DIR="$OUTPUT_DIR/delly"
    mkdir -p "$DELLY_DIR"/{calls,genotyped,results,annotated,unannotated,excel}

    # Delly環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_DELLY" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_DELLY"
        DELLY_BIN="delly"
    else
        log_warn "Delly conda environment not found: $CONDA_ENV_DELLY"
        log_warn "Trying system delly..."
        # システムdellyのパスを確認
        if ! command -v delly &>/dev/null; then
            log_warn "Delly not found in PATH. Please install delly or set DELLY_BIN environment variable."
            return
        fi
        DELLY_BIN="delly"
    fi

    # Trio: 各サンプルにDellyを実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    local genotyped_count=0

    # Delly call (各サンプル)
    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local CALL_VCF="$DELLY_DIR/calls/${SAMPLE}.bcf"

        if [[ ! -f "$CALL_VCF" ]] && [[ ! -f "${CALL_VCF%.bcf}.vcf.gz" ]]; then
            log_info "Running Delly call for $SAMPLE"

            local EXCLUDE_OPT=""
            [[ -f "$DELLY_EXCLUDE" ]] && EXCLUDE_OPT="-x $DELLY_EXCLUDE"

            $DELLY_BIN call \
                -g "$REF" \
                -o "$CALL_VCF" \
                $EXCLUDE_OPT \
                "$BAM" 2>/dev/null || {
                log_warn "Delly call failed for $SAMPLE"
                continue
            }
        fi
    done

    # Delly merge (全サンプルを統合)
    local MERGE_VCF="$DELLY_DIR/results/delly_merged.bcf"
    if [[ ! -f "$MERGE_VCF" ]] && [[ ! -f "${MERGE_VCF%.bcf}.vcf.gz" ]]; then
        local CALL_FILES=$(ls "$DELLY_DIR/calls"/*.bcf 2>/dev/null | tr '\n' ' ')
        if [[ -n "$CALL_FILES" ]]; then
            log_info "Merging Delly calls"
            $DELLY_BIN merge \
                -o "$MERGE_VCF" \
                $CALL_FILES 2>/dev/null || log_warn "Delly merge failed"
        fi
    fi

    # Delly genotyper (各サンプルにジェノタイプを付与)
    if [[ -f "$MERGE_VCF" ]] || [[ -f "${MERGE_VCF%.bcf}.vcf.gz" ]]; then
        local MERGE_INPUT="$MERGE_VCF"
        [[ ! -f "$MERGE_INPUT" ]] && MERGE_INPUT="${MERGE_VCF%.bcf}.vcf.gz"

        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local GENOTYPED_VCF="$DELLY_DIR/genotyped/${SAMPLE}.vcf.gz"

            if [[ ! -f "$GENOTYPED_VCF" ]]; then
                log_info "Genotyping Delly calls for $SAMPLE"

                local EXCLUDE_OPT=""
                [[ -f "$DELLY_EXCLUDE" ]] && EXCLUDE_OPT="-x $DELLY_EXCLUDE"

                $DELLY_BIN genotyper \
                    -g "$REF" \
                    -v "$MERGE_INPUT" \
                    -o "$GENOTYPED_VCF" \
                    $EXCLUDE_OPT \
                    "$BAM" 2>/dev/null || {
                    log_warn "Delly genotyper failed for $SAMPLE"
                    continue
                }

                [[ -f "$GENOTYPED_VCF" ]] && {
                    tabix -p vcf "$GENOTYPED_VCF" 2>/dev/null || true
                    ((genotyped_count++))
                }
            else
                ((genotyped_count++))
            fi
        done
    fi

    # フォールバック: genotyperが全て失敗した場合、merged BCFを直接使用
    if [[ $genotyped_count -eq 0 ]] && [[ -f "$MERGE_VCF" ]]; then
        log_warn "All genotyper failed. Using merged BCF directly for annotation."

        # BCFをVCFに変換
        local merged_vcf_gz="$DELLY_DIR/results/delly_merged.vcf.gz"
        if [[ ! -f "$merged_vcf_gz" ]]; then
            bcftools view "$MERGE_VCF" -O z -o "$merged_vcf_gz" 2>/dev/null || {
                log_warn "BCF to VCF conversion failed"
            }
            [[ -f "$merged_vcf_gz" ]] && tabix -p vcf "$merged_vcf_gz" 2>/dev/null || true
        fi

        # VCFからBEDファイルを作成（AnnotSV互換）
        local merged_bed="$DELLY_DIR/results/delly_merged.bed"
        if [[ -f "$merged_vcf_gz" ]] && [[ ! -f "$merged_bed" ]]; then
            log_info "Creating BED file from merged VCF for AnnotSV"
            bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\n' "$merged_vcf_gz" 2>/dev/null | \
            awk -F'\t' 'BEGIN {OFS="\t"} {
                # BED形式: chr, start(0-based), end, svtype, svlen
                start = $2 - 1
                end = ($3 != "." && $3 != "") ? $3 : $2 + 1
                svtype = $4
                svlen = $5
                if (svlen < 0) svlen = -svlen
                print $1, start, end, svtype, svlen
            }' > "$merged_bed"

            local bed_count=$(wc -l < "$merged_bed")
            log_info "Created BED file with $bed_count SVs"
        fi

        # SVサマリー（merged BCFから）
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$DELLY_DIR/sv_summary.tsv"
        if [[ -f "$merged_vcf_gz" ]]; then
            bcftools query -f "merged\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
                "$merged_vcf_gz" 2>/dev/null >> "$DELLY_DIR/sv_summary.tsv" || true
        fi

        # AnnotSV実行（BEDファイルを使用）
        if [[ -f "$merged_bed" ]] && command -v AnnotSV &>/dev/null && $RUN_ANNOTSV && $RUN_ANNOTSV_DELLY; then
            log_info "Running AnnotSV on merged BED file"

            AnnotSV \
                -SVinputFile "$merged_bed" \
                -genomeBuild GRCh38 \
                -outputDir "$DELLY_DIR/annotated" \
                -outputFile "delly_merged" \
                -svtBEDcol 4 \
                2>/dev/null || {
                log_warn "AnnotSV failed. Creating fallback annotation."

                # フォールバック: 手動でTSV作成
                echo -e "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tQUAL\tFILTER" > "$DELLY_DIR/annotated/delly_annotated.tsv"
                bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\t%INFO/SVTYPE\t%ID\t%QUAL\t%FILTER\n' \
                    "$merged_vcf_gz" 2>/dev/null >> "$DELLY_DIR/annotated/delly_annotated.tsv" || true
            }
        elif [[ -f "$merged_vcf_gz" ]]; then
            # AnnotSVがない/無効の場合のフォールバック
            echo -e "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tQUAL\tFILTER" > "$DELLY_DIR/annotated/delly_annotated.tsv"
            bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\t%INFO/SVTYPE\t%ID\t%QUAL\t%FILTER\n' \
                "$merged_vcf_gz" 2>/dev/null >> "$DELLY_DIR/annotated/delly_annotated.tsv" || true
            log_info "Created fallback annotation TSV"
        fi
    else
        # genotyperが成功した場合: 通常のサマリー作成
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$DELLY_DIR/sv_summary.tsv"
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local genotyped_vcf="$DELLY_DIR/genotyped/${SAMPLE}.vcf.gz"
            [[ -f "$genotyped_vcf" ]] && \
            bcftools query -f "$SAMPLE\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
                "$genotyped_vcf" 2>/dev/null >> "$DELLY_DIR/sv_summary.tsv" || true
        done

        # AnnotSVでDelly結果をアノテーション
        if $RUN_ANNOTSV && $RUN_ANNOTSV_DELLY; then
            for BAM in "${BAMS[@]}"; do
                local SAMPLE=$(basename "$BAM" .bam)
                local delly_vcf="$DELLY_DIR/genotyped/${SAMPLE}.vcf.gz"
                if [[ -f "$delly_vcf" ]]; then
                    annotate_sv_with_annotsv "$DELLY_DIR/genotyped" "delly" "Delly" "${SAMPLE}.vcf.gz"
                fi
            done
        fi
    fi

    # TSVをExcelに変換（excelディレクトリに出力）
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$DELLY_DIR/sv_summary.tsv" ]]; then
        local excel_file="$DELLY_DIR/excel/delly_sv_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting Delly TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$DELLY_DIR/sv_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "Delly Excel conversion failed"
        fi
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理
    for tmp_file in "$DELLY_DIR/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                log_info "Recovering Delly AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # AnnotSV結果からExcelファイルを生成（excelディレクトリにコピー）
    for annotated_tsv in "$DELLY_DIR/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue  # ヘッダーのみはスキップ

        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$DELLY_DIR/excel/${basename_tsv}.xlsx"

        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from Delly AnnotSV results: $basename_tsv"
            local ANNOTSV_EXCEL_SCRIPT="/home/user/NGS/scripts/annotsv_tsv_to_excel.py"
            if [[ -f "$ANNOTSV_EXCEL_SCRIPT" ]]; then
                python3 "$ANNOTSV_EXCEL_SCRIPT" "$annotated_tsv" "$excel_output" 2>/dev/null || {
                    # フォールバック: pandasで直接変換
                    ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Excel generation failed for Delly: $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False)
    df.to_excel(excel_output, index=False, sheet_name='Delly_SVs')
    print(f'Created Excel: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Excel conversion failed: {e}', file=sys.stderr)
PYEOF
                }
            else
                # ANNOTSV_EXCEL_SCRIPTがない場合はpandasで直接変換
                ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Excel generation failed for Delly: $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False)
    df.to_excel(excel_output, index=False, sheet_name='Delly_SVs')
    print(f'Created Excel: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Excel conversion failed: {e}', file=sys.stderr)
PYEOF
            fi
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "17" "Delly_SV" "$elapsed"
    log_done "Step 17 completed in $(format_time $elapsed)"
}

#===============================================================================
#              Step 17b: GRIDSS2 (WGS SV — 局所アセンブリ, BP精度最良)
#===============================================================================
# v6.2: WGS比較必須ツールの充足。導入: scripts/setup/install_gridss.sh
# 実行時間が長い (proband 30-50x WGS で数時間) ため既定OFF。

RUN_GRIDSS=${RUN_GRIDSS:-false}

step_17b_gridss() {
    if should_skip "17b"; then log_info "Skipping Step 17b"; return; fi
    if ! $RUN_GRIDSS; then log_info "Skipping Step 17b (GRIDSS disabled)"; return; fi
    if [[ "${ANALYSIS_MODE:-WGS}" == "WES" || "${ANALYSIS_MODE:-WGS}" == "wes" ]]; then
        log_info "Skipping Step 17b (GRIDSSはWGS用)"; return
    fi
    log_step "Step 17b: GRIDSS2 (局所アセンブリSV検出)"
    local start=$(start_timer)
    if ! conda env list 2>/dev/null | grep -q "^gridss_env "; then
        log_warn "GRIDSS 未導入 — scripts/setup/install_gridss.sh を実行してください"
        record_timing "17b" "GRIDSS_NotInstalled" "$(end_timer $start)"; return
    fi
    local G_DIR="$OUTPUT_DIR/sv_gridss"
    mkdir -p "$G_DIR"
    local BAM="$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
    if [[ -f "$BAM" && ! -f "$G_DIR/${PROBAND_ID}_gridss.vcf.gz" ]]; then
        set +u; activate_conda gridss_env; set -u
        gridss --reference "$REF" \
            --output "$G_DIR/${PROBAND_ID}_gridss.vcf.gz" \
            --assembly "$G_DIR/${PROBAND_ID}_assembly.bam" \
            --threads "$((USABLE_CPUS / 2))" \
            --workingdir "$G_DIR/work" \
            "$BAM" > "$G_DIR/gridss.log" 2>&1 || log_warn "GRIDSS failed — $G_DIR/gridss.log 参照"
    fi
    if [[ -f "$G_DIR/${PROBAND_ID}_gridss.vcf.gz" ]] && $RUN_ANNOTSV; then
        annotate_sv_with_annotsv "$G_DIR" "gridss" "GRIDSS2" "${PROBAND_ID}_gridss.vcf.gz" || true
    fi
    record_timing "17b" "GRIDSS" "$(end_timer $start)"
    log_done "Step 17b completed"
}

#===============================================================================
#         Step 17c: GATK-SV single-sample (WGS — Cromwell/Docker, 既定OFF)
#===============================================================================
# コホート前提の重量級。単家系WGSの第一選択は Manta+DELLY+GRIDSS2+CNVpytor の
# アンサンブル (設計書§4)。導入: scripts/setup/install_gatksv.sh +
# GATKSV_INPUTS_JSON の手動設定 (リファレンスバンドル)。

RUN_GATKSV=${RUN_GATKSV:-false}

step_17c_gatksv() {
    if should_skip "17c"; then log_info "Skipping Step 17c"; return; fi
    if ! $RUN_GATKSV; then log_info "Skipping Step 17c (GATK-SV disabled)"; return; fi
    if [[ "${ANALYSIS_MODE:-WGS}" == "WES" || "${ANALYSIS_MODE:-WGS}" == "wes" ]]; then
        log_info "Skipping Step 17c (GATK-SVはWGS用)"; return
    fi
    log_step "Step 17c: GATK-SV single-sample"
    local start=$(start_timer)
    bash "${_PIPELINE_SCRIPT_DIR}/run_gatksv_single.sh" \
        "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" "$PROBAND_ID" "$OUTPUT_DIR/sv_gatksv" \
        2>&1 | tee "$OUTPUT_DIR/sv_gatksv_run.log" | tail -5 || \
        log_warn "GATK-SV 失敗/未設定 — sv_gatksv_run.log 参照"
    record_timing "17c" "GATK_SV" "$(end_timer $start)"
    log_done "Step 17c completed"
}

#===============================================================================
#                    Step 18: Smoove (SV検出)
#===============================================================================

step_18_smoove() {
    if should_skip "18"; then log_info "Skipping Step 18"; return; fi
    if ! $RUN_SMOOVE; then log_info "Skipping Step 18 (Smoove disabled)"; return; fi
    log_step "Step 18: Smoove (Structural Variant Detection)"
    local start=$(start_timer)

    local SMOOVE_DIR="$OUTPUT_DIR/smoove"
    mkdir -p "$SMOOVE_DIR"/{calls,genotyped/annotated,results/annotated,excel}

    # Smoove環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_SMOOVE" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_SMOOVE"
        SMOOVE_BIN="smoove"
    else
        log_warn "Smoove conda environment not found: $CONDA_ENV_SMOOVE"
        log_warn "Trying system smoove..."
        # システムsmooveのパスを確認
        if ! command -v smoove &>/dev/null; then
            log_warn "Smoove not found in PATH. Please install smoove or set SMOOVE_BIN environment variable."
            return
        fi
        SMOOVE_BIN="smoove"
    fi

    # Trio: 各サンプルにSmooveを実行
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    # Smoove call (各サンプル)
    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local CALL_VCF="$SMOOVE_DIR/calls/${SAMPLE}.vcf.gz"

        if [[ ! -f "$CALL_VCF" ]]; then
            log_info "Running Smoove call for $SAMPLE"
            
            local TARGET_OPT=""
            [[ -n "$TARGET_BED" && -f "$TARGET_BED" ]] && TARGET_OPT="-d $TARGET_BED"

            $SMOOVE_BIN call \
                --name "$SAMPLE" \
                --fasta "$REF" \
                --outdir "$SMOOVE_DIR/calls" \
                $TARGET_OPT \
                "$BAM" 2>/dev/null || {
                log_warn "Smoove call failed for $SAMPLE"
                continue
            }

            # 出力ファイル名を確認（smooveは名前を変更する場合がある）
            local actual_vcf=$(ls "$SMOOVE_DIR/calls/${SAMPLE}"*.vcf.gz 2>/dev/null | head -1)
            [[ -n "$actual_vcf" && "$actual_vcf" != "$CALL_VCF" ]] && \
                mv "$actual_vcf" "$CALL_VCF" 2>/dev/null || true
        fi
    done

    # Smoove merge (全サンプルを統合)
    local MERGE_VCF="$SMOOVE_DIR/results/smoove_merged.vcf.gz"
    if [[ ! -f "$MERGE_VCF" ]]; then
        local CALL_FILES=$(ls "$SMOOVE_DIR/calls"/*.vcf.gz 2>/dev/null | tr '\n' ' ')
        if [[ -n "$CALL_FILES" ]]; then
            log_info "Merging Smoove calls"
            $SMOOVE_BIN merge \
                --name merged \
                --fasta "$REF" \
                --outdir "$SMOOVE_DIR/results" \
                $CALL_FILES 2>/dev/null || log_warn "Smoove merge failed"

            # 出力ファイル名を確認
            local actual_merge=$(ls "$SMOOVE_DIR/results"/*.vcf.gz 2>/dev/null | grep -v "genotyped" | head -1)
            [[ -n "$actual_merge" && "$actual_merge" != "$MERGE_VCF" ]] && \
                mv "$actual_merge" "$MERGE_VCF" 2>/dev/null || true
        fi
    fi

    # Smoove genotype (各サンプルにジェノタイプを付与)
    # 注意: コマンドは "genotype" であり "genotyper" ではない
    if [[ -f "$MERGE_VCF" ]]; then
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local GENOTYPED_VCF="$SMOOVE_DIR/genotyped/${SAMPLE}-smoove.genotyped.vcf.gz"

            if [[ ! -f "$GENOTYPED_VCF" ]]; then
                log_info "Genotyping Smoove calls for $SAMPLE"

                $SMOOVE_BIN genotype \
                    --name "$SAMPLE" \
                    --fasta "$REF" \
                    --vcf "$MERGE_VCF" \
                    --outdir "$SMOOVE_DIR/genotyped" \
                    "$BAM" 2>/dev/null || {
                    log_warn "Smoove genotype failed for $SAMPLE"
                    continue
                }
            fi
        done
    fi

    # Smoove paste (全サンプルのgenotyped VCFをマージ)
    local FINAL_VCF="$SMOOVE_DIR/results/trio_smoove.vcf.gz"
    local GENOTYPED_FILES=$(ls "$SMOOVE_DIR/genotyped"/*-smoove.genotyped.vcf.gz 2>/dev/null | tr '\n' ' ')
    if [[ -n "$GENOTYPED_FILES" && ! -f "$FINAL_VCF" ]]; then
        log_info "Merging genotyped Smoove calls with paste"
        $SMOOVE_BIN paste \
            --name trio_smoove \
            --outdir "$SMOOVE_DIR/results" \
            $GENOTYPED_FILES 2>/dev/null || log_warn "Smoove paste failed"

        # 出力ファイル名を確認
        local actual_paste=$(ls "$SMOOVE_DIR/results"/*smoove.square.vcf.gz 2>/dev/null | head -1)
        [[ -n "$actual_paste" && "$actual_paste" != "$FINAL_VCF" ]] && \
            mv "$actual_paste" "$FINAL_VCF" 2>/dev/null || true
    fi

    # マージしたSVサマリー
    local RESULT_VCF="$FINAL_VCF"
    [[ ! -f "$RESULT_VCF" ]] && RESULT_VCF=$(ls "$SMOOVE_DIR/results"/*.square.vcf.gz 2>/dev/null | head -1)

    if [[ -f "$RESULT_VCF" ]]; then
        echo -e "CHROM\tPOS\tEND\tSVTYPE\tSVLEN\t$(bcftools query -l "$RESULT_VCF" | tr '\n' '\t' | sed 's/\t$//')" > "$SMOOVE_DIR/sv_summary.tsv"
        bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\t[%GT\t]\n' "$RESULT_VCF" 2>/dev/null | \
            sed 's/\t$//' >> "$SMOOVE_DIR/sv_summary.tsv"
        log_info "Smoove SV summary: $(tail -n +2 "$SMOOVE_DIR/sv_summary.tsv" | wc -l) SVs"
    fi

    # AnnotSVでSmoove結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_SMOOVE; then
        # 統合VCFをアノテーション
        local final_vcf=$(ls "$SMOOVE_DIR/results"/*.square.vcf.gz 2>/dev/null | head -1)
        if [[ -f "$final_vcf" ]]; then
            annotate_sv_with_annotsv "$SMOOVE_DIR/results" "smoove" "Smoove" "$(basename "$final_vcf")"
        fi
        # 個別サンプルもアノテーション
        for geno_vcf in "$SMOOVE_DIR/genotyped"/*-smoove.genotyped.vcf.gz; do
            [[ -f "$geno_vcf" ]] || continue
            annotate_sv_with_annotsv "$SMOOVE_DIR/genotyped" "smoove" "Smoove" "$(basename "$geno_vcf")"
        done
    fi

    # TSVをExcelに変換（excelディレクトリに出力）
    local TSV_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/tsv_to_excel.py"
    if [[ -f "$TSV_TO_EXCEL_SCRIPT" ]] && [[ -f "$SMOOVE_DIR/sv_summary.tsv" ]]; then
        local excel_file="$SMOOVE_DIR/excel/smoove_sv_summary.xlsx"
        if [[ ! -f "$excel_file" ]]; then
            log_info "Converting Smoove TSV to Excel"
            activate_conda "$CONDA_ENV_QC"
            python3 "$TSV_TO_EXCEL_SCRIPT" "$SMOOVE_DIR/sv_summary.tsv" "$excel_file" 2>&1 | grep -v "^$" || \
                log_warn "Smoove Excel conversion failed"
        fi
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理 (genotyped/annotated)
    for annotated_dir in "$SMOOVE_DIR/genotyped/annotated" "$SMOOVE_DIR/results/annotated"; do
        for tmp_file in "$annotated_dir"/*.annotated.tsv.tmp; do
            [[ -f "$tmp_file" ]] || continue
            local base_tsv="${tmp_file%.tmp}"
            if [[ -f "$base_tsv" ]]; then
                local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
                local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
                if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 10 ]]; then
                    log_info "Recovering Smoove AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                    cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                    cp "$tmp_file" "$base_tsv"
                fi
            fi
        done
    done

    # AnnotSV結果からExcelファイルを生成（genotyped/annotated + results/annotated）
    for annotated_dir in "$SMOOVE_DIR/genotyped/annotated" "$SMOOVE_DIR/results/annotated"; do
        for annotated_tsv in "$annotated_dir"/*.annotated.tsv; do
            [[ -f "$annotated_tsv" ]] || continue
            [[ "$annotated_tsv" == *.bak ]] && continue
            [[ "$annotated_tsv" == *.annotated.annotated.tsv ]] && continue
            local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
            [[ $tsv_lines -le 2 ]] && continue

            local basename_tsv=$(basename "$annotated_tsv" .tsv)
            local excel_output="$SMOOVE_DIR/excel/${basename_tsv}.xlsx"

            if [[ ! -f "$excel_output" ]]; then
                log_info "Generating Excel from Smoove AnnotSV: $basename_tsv"
                ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "Smoove AnnotSV Excel failed for $basename_tsv"
import pandas as pd
import sys
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel(excel_output, index=False, sheet_name='AnnotSV_Results')
    print(f'Created: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Error: {e}', file=sys.stderr)
PYEOF
            fi
        done
    done

    # VCFデータからサマリーExcel生成
    if [[ -f "$SMOOVE_DIR/sv_summary.tsv" ]] && [[ ! -f "$SMOOVE_DIR/excel/smoove_sv_all.xlsx" ]]; then
        log_info "Generating Smoove summary Excel"
        SMOOVE_DIR_ENV="$SMOOVE_DIR" python3 << 'SMOOVE_EXCEL_EOF'
import pandas as pd
import subprocess
import re
import os

smoove_dir = os.environ["SMOOVE_DIR_ENV"]
excel_dir = f"{smoove_dir}/excel"
genotyped_dir = f"{smoove_dir}/genotyped"

data = []
for vcf_file in os.listdir(genotyped_dir):
    if not vcf_file.endswith('.genotyped.vcf.gz'):
        continue
    sample = vcf_file.replace('-smoove.genotyped.vcf.gz', '')
    vcf_path = os.path.join(genotyped_dir, vcf_file)
    try:
        result = subprocess.run(['zcat', vcf_path], capture_output=True, text=True)
        for line in result.stdout.split('\n'):
            if line.startswith('#') or not line.strip():
                continue
            fields = line.split('\t')
            if len(fields) < 8:
                continue
            chrom, pos, sv_id = fields[0], fields[1], fields[2]
            info = fields[7]
            svtype = re.search(r'SVTYPE=([^;]+)', info)
            svtype = svtype.group(1) if svtype else '.'
            svlen = re.search(r'SVLEN=([^;]+)', info)
            svlen = svlen.group(1) if svlen else '.'
            end = re.search(r'END=([^;]+)', info)
            end = end.group(1) if end else pos
            gt = fields[9].split(':')[0] if len(fields) > 9 else './.'
            data.append({
                'Sample': sample, 'CHROM': chrom, 'POS': int(pos),
                'END': end, 'ID': sv_id, 'SVTYPE': svtype,
                'SVLEN': svlen, 'GT': gt
            })
    except Exception as e:
        print(f"Error: {e}")

if data:
    df = pd.DataFrame(data)
    with pd.ExcelWriter(f"{excel_dir}/smoove_sv_all.xlsx", engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='All_SVs', index=False)
        for sample in df['Sample'].unique():
            sample_df = df[df['Sample'] == sample]
            sample_df.to_excel(writer, sheet_name=sample[:31], index=False)

    svtype_summary = df['SVTYPE'].value_counts().reset_index()
    svtype_summary.columns = ['SVTYPE', 'COUNT']
    sample_counts = df.groupby('Sample').size().reset_index(name='SV_Count')
    with pd.ExcelWriter(f"{excel_dir}/smoove_summary.xlsx", engine='openpyxl') as writer:
        svtype_summary.to_excel(writer, sheet_name='SVTYPE_Summary', index=False)
        sample_counts.to_excel(writer, sheet_name='Sample_Summary', index=False)
    print(f"Smoove Excel: {len(df)} SVs")
SMOOVE_EXCEL_EOF
    fi

    local elapsed=$(end_timer $start)
    record_timing "18" "Smoove_SV" "$elapsed"
    log_done "Step 18 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 19: SURVIVOR (SV統合)
#===============================================================================

step_19_survivor() {
    if should_skip "19"; then log_info "Skipping Step 19"; return; fi
    if ! $RUN_SURVIVOR; then log_info "Skipping Step 19 (SURVIVOR disabled)"; return; fi
    
    # Manta、Delly、Smooveのいずれかが実行されていない場合はスキップ
    if [[ "$RUN_MANTA" != "true" ]] && [[ "$RUN_DELLY" != "true" ]] && [[ "$RUN_SMOOVE" != "true" ]]; then
        log_info "Skipping Step 19 (no SV callers enabled)"
        return
    fi

    log_step "Step 19: SURVIVOR (SV Integration)"
    local start=$(start_timer)

    local SURVIVOR_DIR="$OUTPUT_DIR/survivor"
    mkdir -p "$SURVIVOR_DIR"/{input,results/annotated,excel}

    # SURVIVOR環境を有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    if conda activate "$CONDA_ENV_SURVIVOR" 2>/dev/null; then
        log_info "Activated conda environment: $CONDA_ENV_SURVIVOR"
        SURVIVOR_BIN="SURVIVOR"
    else
        log_warn "SURVIVOR conda environment not found: $CONDA_ENV_SURVIVOR"
        log_warn "Trying system SURVIVOR..."
        # システムSURVIVORのパスを確認
        if ! command -v SURVIVOR &>/dev/null; then
            log_warn "SURVIVOR not found in PATH. Please install SURVIVOR or set SURVIVOR_BIN environment variable."
            return
        fi
        SURVIVOR_BIN="SURVIVOR"
    fi

    # Trio: 各サンプルのSVファイルを収集
    local BAMS=("$OUTPUT_DIR/bam/${PROBAND_ID}.bam")
    [[ -n "$FATHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${FATHER_ID}.bam")
    [[ -n "$MOTHER_ID" ]] && BAMS+=("$OUTPUT_DIR/bam/${MOTHER_ID}.bam")

    for BAM in "${BAMS[@]}"; do
        local SAMPLE=$(basename "$BAM" .bam)
        local INPUT_LIST="$SURVIVOR_DIR/input/${SAMPLE}_sv_files.txt"
        local MERGED_VCF="$SURVIVOR_DIR/results/${SAMPLE}_merged.vcf"

        if [[ ! -f "$MERGED_VCF" ]] && [[ ! -f "${MERGED_VCF}.gz" ]]; then
            log_info "Integrating SV calls for $SAMPLE using SURVIVOR"

            # 各ツールのVCFファイルをリストに追加
            > "$INPUT_LIST"  # ファイルをクリア

            # Manta
            if [[ "$RUN_MANTA" == "true" ]]; then
                local manta_vcf="$OUTPUT_DIR/manta/$SAMPLE/results/diploidSV.vcf.gz"
                if [[ -f "$manta_vcf" ]]; then
                    echo "$manta_vcf" >> "$INPUT_LIST"
                fi
            fi

            # Delly
            if [[ "$RUN_DELLY" == "true" ]]; then
                # Dellyのファイル名パターンを複数チェック
                local delly_vcf=""
                for pattern in "$OUTPUT_DIR/delly/genotyped/${SAMPLE}.vcf.gz" \
                               "$OUTPUT_DIR/delly/genotyped/${SAMPLE}_genotyped.vcf.gz" \
                               "$OUTPUT_DIR/delly/results/${SAMPLE}.vcf.gz"; do
                    if [[ -f "$pattern" ]]; then
                        delly_vcf="$pattern"
                        break
                    fi
                done
                if [[ -n "$delly_vcf" ]]; then
                    echo "$delly_vcf" >> "$INPUT_LIST"
                    log_info "  Added Delly: $(basename "$delly_vcf")"
                fi
            fi

            # Smoove
            if [[ "$RUN_SMOOVE" == "true" ]]; then
                # Smooveのファイル名パターンを複数チェック（genotype出力は *-smoove.genotyped.vcf.gz）
                local smoove_vcf=""
                for pattern in "$OUTPUT_DIR/smoove/genotyped/${SAMPLE}-smoove.genotyped.vcf.gz" \
                               "$OUTPUT_DIR/smoove/genotyped/${SAMPLE}.vcf.gz" \
                               "$OUTPUT_DIR/smoove/results/${SAMPLE}.vcf.gz"; do
                    if [[ -f "$pattern" ]]; then
                        smoove_vcf="$pattern"
                        break
                    fi
                done
                if [[ -n "$smoove_vcf" ]]; then
                    echo "$smoove_vcf" >> "$INPUT_LIST"
                    log_info "  Added Smoove: $(basename "$smoove_vcf")"
                fi
            fi

            # SVファイルをマージ（ファイルが2つ以上ある場合）
            local file_count=$(wc -l < "$INPUT_LIST" 2>/dev/null || echo "0")
            if [[ $file_count -ge 2 ]]; then
                log_info "Merging $file_count SV files for $SAMPLE"

                # まずSURVIVOR mergeを試行
                local survivor_success=false
                if command -v "$SURVIVOR_BIN" &>/dev/null; then
                    $SURVIVOR_BIN merge \
                        "$INPUT_LIST" \
                        $SURVIVOR_DISTANCE \
                        $SURVIVOR_MIN_CALLERS \
                        $SURVIVOR_TYPE \
                        0 0 \
                        $SURVIVOR_MIN_SIZE \
                        "$MERGED_VCF" 2>/dev/null

                    # SURVIVOR出力の検証（バイナリ破損チェック）
                    if [[ -f "$MERGED_VCF" ]]; then
                        local sv_count=$(grep -v "^#" "$MERGED_VCF" 2>/dev/null | head -100 | wc -l)
                        if [[ $sv_count -gt 0 ]]; then
                            survivor_success=true
                            bgzip -f "$MERGED_VCF"
                            tabix -p vcf "${MERGED_VCF}.gz"
                            log_info "SURVIVOR merge completed for $SAMPLE"
                        else
                            log_warn "SURVIVOR output appears empty or corrupted"
                            rm -f "$MERGED_VCF"
                        fi
                    fi
                fi

                # SURVIVORが失敗した場合、bcftools concatでフォールバック
                if ! $survivor_success; then
                    log_info "Using bcftools concat as fallback for $SAMPLE"
                    local vcf_files=$(cat "$INPUT_LIST" | tr '\n' ' ')
                    bcftools concat -a -O z -o "${MERGED_VCF}.gz" $vcf_files 2>/dev/null && {
                        tabix -f -p vcf "${MERGED_VCF}.gz"
                        log_info "bcftools concat completed for $SAMPLE"
                    } || log_warn "bcftools concat failed for $SAMPLE"
                fi
            elif [[ $file_count -eq 1 ]]; then
                log_info "Only one SV file found for $SAMPLE, copying instead of merging"
                local single_vcf=$(head -1 "$INPUT_LIST")
                if [[ -f "$single_vcf" ]]; then
                    cp "$single_vcf" "${MERGED_VCF}.gz" 2>/dev/null || true
                    [[ -f "${single_vcf}.tbi" ]] && cp "${single_vcf}.tbi" "${MERGED_VCF}.gz.tbi" 2>/dev/null || true
                fi
            else
                log_warn "No SV files found for $SAMPLE"
            fi
        fi
    done

    # 統合SVサマリー（Python使用で確実に処理）
    log_info "Creating SURVIVOR SV summary..."

    # サンプル名リストを作成
    local SAMPLE_LIST=""
    for BAM in "${BAMS[@]}"; do
        local SNAME=$(basename "$BAM" .bam)
        SAMPLE_LIST="${SAMPLE_LIST} ${SNAME}"
    done

    SURVIVOR_DIR_ENV="$SURVIVOR_DIR" SAMPLE_LIST_ENV="$SAMPLE_LIST" python3 << 'PYEOF'
import subprocess
import pandas as pd
import re
import os

survivor_dir = os.environ["SURVIVOR_DIR_ENV"]
# サンプルリストを正しくパース
sample_str = os.environ["SAMPLE_LIST_ENV"].strip()
samples = sample_str.split() if sample_str else []

data = []
for sample in samples:
    vcf = f"{survivor_dir}/results/{sample}_merged.vcf.gz"
    if not os.path.exists(vcf):
        continue
    try:
        result = subprocess.run(['zcat', vcf], capture_output=True, text=True)
        for line in result.stdout.split('\n'):
            if line.startswith('#') or not line.strip():
                continue
            fields = line.split('\t')
            if len(fields) < 8:
                continue
            chrom, pos, sv_id = fields[0], fields[1], fields[2]
            info = fields[7]
            svtype = re.search(r'SVTYPE=([^;]+)', info)
            svtype = svtype.group(1) if svtype else '.'
            svlen = re.search(r'SVLEN=([^;]+)', info)
            svlen = svlen.group(1) if svlen else '.'
            end = re.search(r'END=([^;]+)', info)
            end = end.group(1) if end else pos
            supp = re.search(r'SUPP=([^;]+)', info)
            supp = supp.group(1) if supp else '1'
            gt = fields[9].split(':')[0] if len(fields) > 9 else './.'
            data.append({
                'Sample': sample, 'CHROM': chrom, 'POS': int(pos),
                'END': end, 'ID': sv_id, 'SVTYPE': svtype,
                'SVLEN': svlen, 'SUPP': supp, 'GT': gt
            })
    except Exception as e:
        print(f"Error processing {sample}: {e}")

if data:
    df = pd.DataFrame(data)
    df.to_csv(f"{survivor_dir}/sv_summary.tsv", sep='\t', index=False)
    print(f"SURVIVOR summary: {len(df)} SVs")

    # Excel作成
    with pd.ExcelWriter(f"{survivor_dir}/excel/survivor_sv_all.xlsx", engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='All_SVs', index=False)
        for sample in df['Sample'].unique():
            sample_df = df[df['Sample'] == sample]
            sample_df.to_excel(writer, sheet_name=sample[:31], index=False)

    # サマリーExcel
    summary = df['SVTYPE'].value_counts().reset_index()
    summary.columns = ['SVTYPE', 'COUNT']
    sample_counts = df.groupby('Sample').size().reset_index(name='SV_Count')
    with pd.ExcelWriter(f"{survivor_dir}/excel/survivor_summary.xlsx", engine='openpyxl') as writer:
        summary.to_excel(writer, sheet_name='SVTYPE_Summary', index=False)
        sample_counts.to_excel(writer, sheet_name='Sample_Summary', index=False)
    print("SURVIVOR Excel files created")
else:
    print("No SURVIVOR data to process")
PYEOF

    # AnnotSVでSURVIVOR結果をアノテーション
    if $RUN_ANNOTSV && $RUN_ANNOTSV_SURVIVOR; then
        for BAM in "${BAMS[@]}"; do
            local SAMPLE=$(basename "$BAM" .bam)
            local survivor_vcf="$SURVIVOR_DIR/results/${SAMPLE}_merged.vcf.gz"
            if [[ -f "$survivor_vcf" ]]; then
                annotate_sv_with_annotsv "$SURVIVOR_DIR/results" "survivor" "SURVIVOR" "${SAMPLE}_merged.vcf.gz"
            fi
        done
    fi

    # AnnotSV出力修復: .tmp ファイルからの回復処理
    for tmp_file in "$SURVIVOR_DIR/results/annotated"/*.annotated.tsv.tmp; do
        [[ -f "$tmp_file" ]] || continue
        local base_tsv="${tmp_file%.tmp}"
        if [[ -f "$base_tsv" ]]; then
            local base_lines=$(wc -l < "$base_tsv" 2>/dev/null || echo "0")
            local tmp_lines=$(wc -l < "$tmp_file" 2>/dev/null || echo "0")
            if [[ $base_lines -le 2 ]] && [[ $tmp_lines -gt 2 ]]; then
                log_info "Recovering SURVIVOR AnnotSV data: $(basename "$base_tsv") from .tmp ($tmp_lines lines)"
                cp "$base_tsv" "${base_tsv}.header_only.bak" 2>/dev/null || true
                cp "$tmp_file" "$base_tsv"
            fi
        fi
    done

    # AnnotSV結果からExcelファイルを生成
    for annotated_tsv in "$SURVIVOR_DIR/results/annotated"/*.annotated.tsv; do
        [[ -f "$annotated_tsv" ]] || continue
        [[ "$annotated_tsv" == *.bak ]] && continue
        local tsv_lines=$(wc -l < "$annotated_tsv" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 2 ]] && continue

        local basename_tsv=$(basename "$annotated_tsv" .tsv)
        local excel_output="$SURVIVOR_DIR/excel/${basename_tsv}.xlsx"

        if [[ ! -f "$excel_output" ]]; then
            log_info "Generating Excel from SURVIVOR AnnotSV: $basename_tsv"
            ANNOTATED_TSV_ENV="$annotated_tsv" EXCEL_OUTPUT_ENV="$excel_output" python3 << 'PYEOF' 2>/dev/null || log_warn "SURVIVOR AnnotSV Excel failed for $basename_tsv"
import pandas as pd
import os
annotated_tsv = os.environ["ANNOTATED_TSV_ENV"]
excel_output = os.environ["EXCEL_OUTPUT_ENV"]
try:
    df = pd.read_csv(annotated_tsv, sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel(excel_output, index=False, sheet_name='AnnotSV_Results')
    print(f'Created: {excel_output} ({len(df)} rows)')
except Exception as e:
    print(f'Error: {e}')
PYEOF
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "19" "SURVIVOR_SV" "$elapsed"
    log_done "Step 19 completed in $(format_time $elapsed)"
}


#===============================================================================
#                    Step 23: Kinship Analysis (家族関係検証)
#===============================================================================

step_23_kinship() {
    if should_skip "23"; then log_info "Skipping Step 23"; return; fi
    if ! $RUN_KINSHIP_ANALYSIS; then log_info "Skipping Step 23 (Kinship Analysis disabled)"; return; fi
    log_step "Step 23: Kinship Analysis (家族関係検証: KING + PLINK IBD + 性別検証)"
    local start=$(start_timer)

    local KINSHIP_DIR="$OUTPUT_DIR/kinship"
    mkdir -p "$KINSHIP_DIR"

    # 入力VCFを選択（GATK quality_filtered を優先）
    # v6.2: 本パイプラインの実出力は <caller>/merged/trio_quality_filtered.vcf.gz。
    # 旧パス (<caller>/quality_filtered/…) はシングルトン規約の混入で、常に不一致だった。
    local INPUT_VCF=""
    local _kin_cand
    for _kin_cand in \
        "$OUTPUT_DIR/gatk/merged/trio_quality_filtered.vcf.gz" \
        "$OUTPUT_DIR/deepvariant/merged/trio_quality_filtered.vcf.gz" \
        "$OUTPUT_DIR/gatk/quality_filtered/${PROBAND_ID}_trio.quality_filtered.vcf.gz" \
        "$OUTPUT_DIR/deepvariant/quality_filtered/${PROBAND_ID}_trio.quality_filtered.vcf.gz"; do
        if [[ -f "$_kin_cand" ]]; then
            INPUT_VCF="$_kin_cand"
            log_info "Using $(basename "$(dirname "$(dirname "$_kin_cand")")") quality_filtered VCF for kinship analysis: $_kin_cand"
            break
        fi
    done
    if [[ -z "$INPUT_VCF" ]]; then
        log_warn "No quality_filtered VCF found, skipping kinship analysis"
        local elapsed=$(end_timer $start)
        record_timing "23" "Kinship_NoVCF" "$elapsed"
        return
    fi

    log_info "=== vcftools --relatedness2 (KING kinship coefficient) ==="
    set +u
    activate_conda "$CONDA_ENV_QC"
    set -u

    # 1. vcftools --relatedness2 → KING kinship coefficient
    local KING_OUTPUT="$KINSHIP_DIR/kinship_relatedness2"
    if command -v "$VCFTOOLS_BIN" &>/dev/null || command -v vcftools &>/dev/null; then
        local VCFTOOLS_CMD="${VCFTOOLS_BIN:-vcftools}"
        "$VCFTOOLS_CMD" --gzvcf "$INPUT_VCF" \
            --relatedness2 \
            --out "$KING_OUTPUT" 2>"$KINSHIP_DIR/vcftools.log" || {
            log_warn "vcftools --relatedness2 failed"
        }
        if [[ -f "${KING_OUTPUT}.relatedness2" ]]; then
            mv "${KING_OUTPUT}.relatedness2" "$KINSHIP_DIR/kinship_relatedness2.tsv"
            log_info "KING kinship output: $KINSHIP_DIR/kinship_relatedness2.tsv"
        fi
    else
        log_warn "vcftools not found, skipping KING kinship"
    fi

    # 2. PLINK --genome → IBD (Z0, Z1, Z2, PI_HAT)
    log_info "=== PLINK --genome (IBD estimation) ==="
    local PLINK_CMD="${PLINK_BIN:-plink}"
    if command -v "$PLINK_CMD" &>/dev/null; then
        # v6.2: DeepVariant/GATK の half-call (./1 等) で PLINK が即死するため
        # --vcf-half-call missing を指定 (half-call は欠測として扱う)。
        # --double-id: サンプルID内の "_" を FID/IID 区切りと誤解釈して
        # ID がバラバラになり、下流の KING/PLINK 結果マッチングが全滅するのを防ぐ
        "$PLINK_CMD" --vcf "$INPUT_VCF" \
            --genome \
            --allow-extra-chr \
            --vcf-half-call missing \
            --double-id \
            --out "$KINSHIP_DIR/kinship_ibd" 2>"$KINSHIP_DIR/plink.log" || {
            log_warn "PLINK --genome failed"
        }
        if [[ -f "$KINSHIP_DIR/kinship_ibd.genome" ]]; then
            log_info "PLINK IBD output: $KINSHIP_DIR/kinship_ibd.genome"
        fi
    else
        log_warn "PLINK not found, skipping IBD analysis"
    fi

    # 3. X染色体ヘテロ接合度 → 性別検証
    # --min-ac 1: hom-ref (0/0) サイトを除外（Trio VCFでは他メンバーのvariantサイトが含まれるため）
    log_info "=== X chromosome heterozygosity (sex verification) ==="
    local SEX_CHECK="$KINSHIP_DIR/sex_check.tsv"
    if command -v bcftools &>/dev/null; then
        echo -e "SAMPLE\tX_TOTAL\tX_HET\tX_HOM_ALT\tX_HET_RATE\tINFERRED_SEX" > "$SEX_CHECK"
        for sample in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
            # --min-ac 1: 対象サンプルが非refアリルを持つサイトのみカウント
            # v6.2: PAR1/PAR2 (男性でも2倍体で het になる) を除外し非PAR領域
            # chrX:2781480-155701382 (GRCh38) のみで評価
            local x_counts=$(bcftools view -r chrX:2781480-155701382 -s "$sample" --min-ac 1 -H "$INPUT_VCF" 2>/dev/null | \
                awk 'BEGIN{FS="\t"; het=0; hom=0; total=0} {
                    split($9, fmt, ":");
                    gt_idx=1;
                    for(i=1;i<=length(fmt);i++) if(fmt[i]=="GT") gt_idx=i;
                    split($10, vals, ":");
                    gt=vals[gt_idx];
                    # 非ref GTのみカウント (multi-allelic 0/2, 1/2等にも対応)
                    if(gt ~ /^0[/|][1-9]/ || gt ~ /^[1-9][/|]0/) { het++; total++ }
                    else if(gt !~ /0/ && gt != "./." && gt != ".|.") { hom++; total++ }
                } END{printf "%d\t%d\t%d", total, het, hom}' || echo "0	0	0")
            local x_total=$(echo "$x_counts" | cut -f1)
            local x_het=$(echo "$x_counts" | cut -f2)
            local x_hom=$(echo "$x_counts" | cut -f3)
            local het_rate="0.0"
            local inferred_sex="UNKNOWN"
            if [[ "$x_total" -gt 0 ]]; then
                het_rate=$(awk "BEGIN{printf \"%.4f\", $x_het/$x_total}")
                # v6.2: 閾値を実測ベースに修正。男性WESでも diploid コーラー +
                # アーティファクトで het rate ~0.15-0.20 になる (旧閾値 0.1 では
                # 男性が FEMALE に誤判定)。実測: 男性 ~0.17 / 女性 ~0.54。
                # Male: het rate < 0.25 / Female: > 0.35 / 中間: AMBIGUOUS
                if (( $(echo "$het_rate < 0.25" | bc -l) )); then
                    inferred_sex="MALE"
                elif (( $(echo "$het_rate > 0.35" | bc -l) )); then
                    inferred_sex="FEMALE"
                else
                    inferred_sex="AMBIGUOUS"
                fi
            fi
            echo -e "${sample}\t${x_total}\t${x_het}\t${x_hom}\t${het_rate}\t${inferred_sex}" >> "$SEX_CHECK"
        done
        log_info "Sex check output: $SEX_CHECK"
    else
        log_warn "bcftools not found, skipping sex verification"
    fi

    # 4. 統合サマリー TSV
    log_info "=== Creating kinship summary ==="
    local SUMMARY_TSV="$KINSHIP_DIR/kinship_summary.tsv"
    {
        echo -e "PAIR\tKING_KINSHIP\tPLINK_PI_HAT\tPLINK_Z0\tPLINK_Z1\tPLINK_Z2\tEXPECTED_REL\tSTATUS"

        # Parse KING kinship results
        if [[ -f "$KINSHIP_DIR/kinship_relatedness2.tsv" ]]; then
            tail -n +2 "$KINSHIP_DIR/kinship_relatedness2.tsv" | while IFS=$'\t' read -r ind1 ind2 n_aj n1_aj n2_aj d_aj kinship; do
                # v6.2: 自己ペア (kinship=0.5 で必ず双子誤警告になる) と
                # 逆順の重複ペア (A-B/B-A の両方が出力される) をスキップ
                [[ "$ind1" == "$ind2" ]] && continue
                [[ "$ind1" > "$ind2" ]] && continue
                local pair="${ind1}-${ind2}"
                local pi_hat="NA" z0="NA" z1="NA" z2="NA"

                # Match PLINK IBD results
                if [[ -f "$KINSHIP_DIR/kinship_ibd.genome" ]]; then
                    local plink_line=$(awk -v i1="$ind1" -v i2="$ind2" '$2==i1 && $4==i2 || $2==i2 && $4==i1' "$KINSHIP_DIR/kinship_ibd.genome" | head -1)
                    if [[ -n "$plink_line" ]]; then
                        z0=$(echo "$plink_line" | awk '{print $7}')
                        z1=$(echo "$plink_line" | awk '{print $8}')
                        z2=$(echo "$plink_line" | awk '{print $9}')
                        pi_hat=$(echo "$plink_line" | awk '{print $10}')
                    fi
                fi

                # Determine expected relationship (Shell/Python分類を統一、Z0でPARENT-CHILD/FULL_SIBLING区別)
                local expected="UNKNOWN" status="WARNING"
                local kinship_val=$(echo "$kinship" | awk '{printf "%.4f", $1}')

                # Duplicate/MZ twin: kinship ≥ 0.354
                if (( $(echo "$kinship_val >= 0.354" | bc -l 2>/dev/null || echo 0) )); then
                    expected="DUPLICATE/MZ_TWIN"
                    status="WARNING"
                # Parent-child or full sibling: 0.177 < kinship < 0.354 (Z0で区別)
                elif (( $(echo "$kinship_val > 0.177" | bc -l 2>/dev/null || echo 0) )); then
                    # Z0 < 0.1 → 親子 (IBD1 ≈ 1.0)、Z0 ≈ 0.25 → 同胞 (IBD共有パターン混合)
                    if [[ "$z0" != "NA" ]] && (( $(echo "$z0 < 0.1" | bc -l 2>/dev/null || echo 0) )); then
                        expected="PARENT-CHILD"
                        status="PASS"
                    elif [[ "$z0" != "NA" ]] && (( $(echo "$z0 >= 0.1" | bc -l 2>/dev/null || echo 0) )); then
                        expected="FULL_SIBLING"
                        status="WARNING"
                    else
                        expected="PARENT-CHILD/SIBLING"
                        status="PASS"
                    fi
                # 2nd degree: 0.088 < kinship ≤ 0.177
                elif (( $(echo "$kinship_val > 0.088" | bc -l 2>/dev/null || echo 0) )); then
                    expected="2ND_DEGREE"
                    status="WARNING"
                # 3rd degree: 0.044 ≤ kinship ≤ 0.088
                elif (( $(echo "$kinship_val >= 0.044" | bc -l 2>/dev/null || echo 0) )); then
                    expected="3RD_DEGREE"
                    status="WARNING"
                # Unrelated: kinship < 0.044
                else
                    expected="UNRELATED"
                    status="WARNING"
                fi

                # v6.2: PED上の期待関係を考慮。父-母は非血縁が期待値なので、
                # 2親等相当 (kinship ≥ 0.088) に達しない限り PASS とする
                # (同一集団内の背景近縁度 ~0.05 を偽警告にしない)
                if [[ ( "$ind1" == "$FATHER_ID" && "$ind2" == "$MOTHER_ID" ) || \
                      ( "$ind1" == "$MOTHER_ID" && "$ind2" == "$FATHER_ID" ) ]]; then
                    if (( $(echo "$kinship_val < 0.088" | bc -l 2>/dev/null || echo 0) )); then
                        status="PASS"
                    fi
                fi

                echo -e "${pair}\t${kinship}\t${pi_hat}\t${z0}\t${z1}\t${z2}\t${expected}\t${status}"
            done
        fi
    } > "$SUMMARY_TSV"
    log_info "Kinship summary: $SUMMARY_TSV"

    # 5. JSON結果生成
    log_info "=== Creating kinship JSON result ==="
    local JSON_RESULT="$KINSHIP_DIR/kinship_result.json"
    local VCF_SOURCE
    VCF_SOURCE="$(basename "$(dirname "$(dirname "$INPUT_VCF")")")/quality_filtered"
    python3 - "$KINSHIP_DIR" "$JSON_RESULT" "$VCF_SOURCE" "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID" <<'PYEOF' 2>"$KINSHIP_DIR/json_gen.log" || log_warn "Failed to generate kinship JSON"
import json, sys, os

kinship_dir = sys.argv[1]
json_result = sys.argv[2]
vcf_source = sys.argv[3]
proband_id = sys.argv[4] if len(sys.argv) > 4 else ''
father_id = sys.argv[5] if len(sys.argv) > 5 else ''
mother_id = sys.argv[6] if len(sys.argv) > 6 else ''

result = {
    'status': 'PASS',
    'warnings': [],
    'pairs': [],
    'sex_check': [],
    'vcf_source': vcf_source
}

# Parse KING kinship
king_file = os.path.join(kinship_dir, 'kinship_relatedness2.tsv')
if os.path.exists(king_file):
    with open(king_file) as f:
        header = f.readline().strip().split('\t')
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 7:
                # v6.2: 自己ペア (kinship=0.5 の双子誤警告源) と逆順重複ペアを除外
                if fields[0] == fields[1] or fields[0] > fields[1]:
                    continue
                pair = {
                    'individual1': fields[0],
                    'individual2': fields[1],
                    'king_kinship': float(fields[6]) if fields[6] != 'nan' else None
                }
                result['pairs'].append(pair)

# Parse PLINK IBD
ibd_file = os.path.join(kinship_dir, 'kinship_ibd.genome')
if os.path.exists(ibd_file):
    with open(ibd_file) as f:
        for line in f:
            fields = line.split()
            if fields[0] == 'FID1':
                continue
            iid1, iid2 = fields[1], fields[3]
            for pair in result['pairs']:
                if set([pair['individual1'], pair['individual2']]) == set([iid1, iid2]):
                    pair['plink_z0'] = float(fields[6])
                    pair['plink_z1'] = float(fields[7])
                    pair['plink_z2'] = float(fields[8])
                    pair['plink_pi_hat'] = float(fields[9])

# Evaluate relationships (Shell TSVと同一の分類基準)
for pair in result['pairs']:
    k = pair.get('king_kinship')
    if k is not None:
        if k >= 0.354:
            pair['inferred_relationship'] = 'DUPLICATE/MZ_TWIN'
            pair['status'] = 'WARNING'
            result['warnings'].append(f"{pair['individual1']}-{pair['individual2']}: duplicate or MZ twin (kinship={k:.4f})")
            result['status'] = 'WARNING'
        elif k > 0.177:
            # Z0で親子と同胞を区別: Z0 < 0.1 → 親子、Z0 >= 0.1 → 同胞
            z0 = pair.get('plink_z0')
            if z0 is not None and z0 < 0.1:
                pair['inferred_relationship'] = 'PARENT-CHILD'
                pair['status'] = 'PASS'
            elif z0 is not None and z0 >= 0.1:
                pair['inferred_relationship'] = 'FULL_SIBLING'
                pair['status'] = 'WARNING'
                result['warnings'].append(f"{pair['individual1']}-{pair['individual2']}: full sibling detected (kinship={k:.4f}, Z0={z0:.4f}), expected parent-child for trio")
                result['status'] = 'WARNING'
            else:
                pair['inferred_relationship'] = 'PARENT-CHILD/SIBLING'
                pair['status'] = 'PASS'
        elif k > 0.088:
            pair['inferred_relationship'] = '2ND_DEGREE'
            pair['status'] = 'WARNING'
            result['warnings'].append(f"{pair['individual1']}-{pair['individual2']}: unexpected 2nd degree relationship (kinship={k:.4f})")
            result['status'] = 'WARNING'
        elif k >= 0.044:
            pair['inferred_relationship'] = '3RD_DEGREE'
            pair['status'] = 'WARNING'
            result['warnings'].append(f"{pair['individual1']}-{pair['individual2']}: unexpected 3rd degree relationship (kinship={k:.4f})")
            result['status'] = 'WARNING'
        else:
            pair['inferred_relationship'] = 'UNRELATED'
            pair['status'] = 'WARNING'
            result['warnings'].append(f"{pair['individual1']}-{pair['individual2']}: appears unrelated (kinship={k:.4f})")
            result['status'] = 'WARNING'

# v6.2: PED上の期待関係で上書き。父-母ペアは非血縁が期待値なので、
# 2親等相当 (kinship >= 0.088) に達しない限り PASS に戻す
# (同一集団内の背景近縁度 ~0.05 を偽警告にしない)
if father_id and mother_id:
    for pair in result['pairs']:
        ids = {pair['individual1'], pair['individual2']}
        k = pair.get('king_kinship')
        if ids == {father_id, mother_id} and k is not None and k < 0.088:
            _msg_frag = f"{pair['individual1']}-{pair['individual2']}"
            result['warnings'] = [w for w in result['warnings'] if not w.startswith(_msg_frag)]
            pair['status'] = 'PASS'
            pair['inferred_relationship'] += ' (EXPECTED_UNRELATED)'
    if not result['warnings']:
        result['status'] = 'PASS'

# Parse sex check
sex_file = os.path.join(kinship_dir, 'sex_check.tsv')
if os.path.exists(sex_file):
    with open(sex_file) as f:
        header = f.readline()
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 6:
                result['sex_check'].append({
                    'sample': fields[0],
                    'x_total': int(fields[1]),
                    'x_het': int(fields[2]),
                    'x_hom_alt': int(fields[3]),
                    'x_het_rate': float(fields[4]),
                    'inferred_sex': fields[5]
                })

with open(json_result, 'w') as f:
    json.dump(result, f, indent=2, ensure_ascii=False)
print('Kinship JSON written successfully')
PYEOF

    if [[ -f "$JSON_RESULT" ]]; then
        log_info "Kinship JSON result: $JSON_RESULT"
        # Show summary
        local kin_status=$(JSON_RESULT_ENV="$JSON_RESULT" python3 << 'PYEOF' 2>/dev/null || echo "UNKNOWN"
import json, os; d=json.load(open(os.environ["JSON_RESULT_ENV"])); print(d['status'])
PYEOF
)
        local kin_warnings=$(JSON_RESULT_ENV="$JSON_RESULT" python3 << 'PYEOF' 2>/dev/null || echo "0"
import json, os; d=json.load(open(os.environ["JSON_RESULT_ENV"])); print(len(d['warnings']))
PYEOF
)
        log_info "Kinship status: $kin_status (warnings: $kin_warnings)"
        if [[ "$kin_status" == "WARNING" ]]; then
            log_warn "Kinship analysis detected potential issues - review $JSON_RESULT"
        fi
    fi

    set +u
    conda deactivate 2>/dev/null || true
    set -u

    local elapsed=$(end_timer $start)
    record_timing "23" "Kinship_Analysis" "$elapsed"
    log_info "Step 23 completed in $elapsed seconds"
}


#===============================================================================
#            Step 24: RankVar (第2ランカー: ANNOVAR + Phen2Gene + RankVar)
#===============================================================================
# v6.2 新設。Exomiser と独立な ML ベースの変異ランキング (WGLab/RankVar)。
# 重要: RankVar は proband 単検体 VCF 設計。トリオ joint VCF を直入力すると
# 多アレル未分割 + hom-ref 行の混入で特徴量が壊れ、全変異 pathogenicity=0 に
# 退化する。必ず proband 抽出 → norm -m-any → GT="alt" で入力を作る。

RUN_RANKVAR=${RUN_RANKVAR:-true}
RANKVAR_DIR=${RANKVAR_DIR:-/home/user/NGS/tools/RankVar}
RANKVAR_ANNOVAR_DIR=${RANKVAR_ANNOVAR_DIR:-/home/user/NGS/tools/annovar}
RANKVAR_HUMANDB=${RANKVAR_HUMANDB:-/home/user/NGS/tools/annovar/humandb}
RANKVAR_PHEN2GENE_DIR=${RANKVAR_PHEN2GENE_DIR:-/home/user/NGS/tools/Phen2Gene}
RANKVAR_PYTHON=${RANKVAR_PYTHON:-/home/user/miniconda3/envs/rankvar/bin/python}

step_24_rankvar() {
    if should_skip "24"; then log_info "Skipping Step 24"; return; fi
    if ! $RUN_RANKVAR; then log_info "Skipping Step 24 (RankVar disabled)"; return; fi
    log_step "Step 24: RankVar (第2ランカー: ANNOVAR + Phen2Gene + RankVar)"
    local start=$(start_timer)

    if [[ -z "${HPO_TERMS:-}" ]]; then
        log_warn "HPO_TERMS が未設定のため RankVar をスキップ (Phen2Gene に HPO が必須)"
        record_timing "24" "RankVar_NoHPO" "$(end_timer $start)"
        return
    fi
    if [[ ! -f "$RANKVAR_DIR/RankVar.py" ]]; then
        log_warn "RankVar 未導入 ($RANKVAR_DIR) — scripts/setup/install_rankvar.sh 参照"
        record_timing "24" "RankVar_NotInstalled" "$(end_timer $start)"
        return
    fi

    local RANKVAR_OUT="$OUTPUT_DIR/reanalysis/rankvar"
    mkdir -p "$RANKVAR_OUT"

    # proband 単検体 VCF を caller ごとに作成 (トリオの落とし穴対策)
    local RANKVAR_VCF_ARGS=() _caller _joint _proband_vcf _label="joint"
    for _caller in deepvariant gatk; do
        _joint="$OUTPUT_DIR/$_caller/merged/trio_quality_filtered.vcf.gz"
        [[ -f "$_joint" ]] || continue
        local _key="dv"; [[ "$_caller" == "gatk" ]] && _key="gatk"
        _proband_vcf="$RANKVAR_OUT/proband_${_key}.vcf.gz"
        if bcftools view -s "$PROBAND_ID" "$_joint" -Ou 2>/dev/null \
            | bcftools norm -m-any -Ou 2>/dev/null \
            | bcftools view -i 'GT="alt"' -Oz -o "$_proband_vcf" 2>/dev/null; then
            RANKVAR_VCF_ARGS+=(--vcf "$_proband_vcf")
            _label="${_label}_${_key}"
            log_info "RankVar input ($_caller): $(bcftools view -H "$_proband_vcf" 2>/dev/null | wc -l) variants (proband-only, split multiallelic)"
        else
            log_warn "RankVar: $_caller proband 抽出に失敗 ($_joint)"
        fi
    done
    if [[ ${#RANKVAR_VCF_ARGS[@]} -eq 0 ]]; then
        log_warn "RankVar: 入力 VCF (merged/trio_quality_filtered.vcf.gz) が見つからずスキップ"
        record_timing "24" "RankVar_NoVCF" "$(end_timer $start)"
        return
    fi

    if python3 "${_PIPELINE_SCRIPT_DIR}/run_rankvar.py" \
        --rankvar-dir "$RANKVAR_DIR" \
        "${RANKVAR_VCF_ARGS[@]}" \
        --hpo "$HPO_TERMS" \
        --sample "$_label" \
        --python "$RANKVAR_PYTHON" \
        --annovar-dir "$RANKVAR_ANNOVAR_DIR" \
        --humandb "$RANKVAR_HUMANDB" \
        --phen2gene-dir "$RANKVAR_PHEN2GENE_DIR" \
        --out-dir "$RANKVAR_OUT" 2>&1 | tee "$RANKVAR_OUT/rankvar_run.log" | tail -20; then
        log_info "RankVar 完了: $RANKVAR_OUT/rank_var.tsv / ${_label}_RankVar.xlsx"
    else
        log_warn "RankVar 実行に失敗 (非致命的) — $RANKVAR_OUT/rankvar_run.log 参照"
    fi

    local elapsed=$(end_timer $start)
    record_timing "24" "RankVar" "$elapsed"
    log_info "Step 24 completed in $elapsed seconds"
}


#===============================================================================
#        Step 25: DeNovoSeer (de novo変異 病原性予測 — EXPERIMENTAL)
#===============================================================================
# DeNovoSeer (Qiu R, et al. Brief Bioinform 2026): コード領域DNMの半教師あり
# 深層学習病原性予測 (Gene4Denovo 10分割で AUC 0.876±0.007, 著者報告)。
# 既定OFF。公式実装は前処理スケーラ未保存のため、本統合は近似モード
# (dbNSFP特徴量サブセット + バッチ内スケーリング) — 特徴量パリティ検証まで
# 臨床報告には使用しない。導入: scripts/setup/install_denovoseer.sh
# 関連: SIMLINK (Bioinformatics 2026, 知識グラフ+GNN) はコード公開先が
# 未確認のため未統合 — docs/DENOVO_PATHOGENICITY_TOOLS_2026.md 参照。

RUN_DENOVOSEER=${RUN_DENOVOSEER:-false}
DENOVOSEER_DIR=${DENOVOSEER_DIR:-/home/user/NGS/tools/DeNovoSeer}
DENOVOSEER_PYTHON=${DENOVOSEER_PYTHON:-/home/user/miniconda3/envs/denovoseer/bin/python}

step_25_denovoseer() {
    if should_skip "25"; then log_info "Skipping Step 25"; return; fi
    if ! $RUN_DENOVOSEER; then log_info "Skipping Step 25 (DeNovoSeer disabled)"; return; fi
    log_step "Step 25: DeNovoSeer (de novo病原性予測 — EXPERIMENTAL)"
    local start=$(start_timer)

    if [[ ! -f "$DENOVOSEER_DIR/best_model/best_model_seed42.pth" || ! -x "$DENOVOSEER_PYTHON" ]]; then
        log_warn "DeNovoSeer 未導入 — scripts/setup/install_denovoseer.sh を実行してください"
        record_timing "25" "DeNovoSeer_NotInstalled" "$(end_timer $start)"
        return
    fi

    local DNS_OUT="$OUTPUT_DIR/reanalysis/denovoseer"
    mkdir -p "$DNS_OUT"

    # slivar de novo VCF (DV優先, 無ければGATK) を ANNOVAR 注釈
    local DN_VCF=""
    for _c in deepvariant gatk; do
        local _v=$(ls "$OUTPUT_DIR/$_c/slivar/"*_trio.denovo.vcf.gz 2>/dev/null | head -1)
        [[ -n "$_v" ]] && { DN_VCF="$_v"; break; }
    done
    if [[ -z "$DN_VCF" ]]; then
        log_warn "DeNovoSeer: slivar de novo VCF が見つからずスキップ"
        record_timing "25" "DeNovoSeer_NoVCF" "$(end_timer $start)"
        return
    fi
    log_info "DeNovoSeer input: $DN_VCF ($(bcftools view -H "$DN_VCF" 2>/dev/null | wc -l) variants)"

    local ANNOVAR_DIR_DNS="${RANKVAR_ANNOVAR_DIR:-/home/user/NGS/tools/annovar}"
    local HUMANDB_DNS="${RANKVAR_HUMANDB:-/home/user/NGS/tools/annovar/humandb}"
    local MULTIANNO="$DNS_OUT/denovo.hg38_multianno.txt"
    if [[ ! -f "$MULTIANNO" ]]; then
        perl "$ANNOVAR_DIR_DNS/table_annovar.pl" "$DN_VCF" "$HUMANDB_DNS" \
            -buildver hg38 -out "$DNS_OUT/denovo" -remove \
            -protocol refGene,dbnsfp47a,gnomad41_exome,gnomad41_genome,clinvar_20260728 \
            -operation gx,f,f,f,f -nastring . -vcfinput -polish \
            2>&1 | tail -3 || { log_warn "DeNovoSeer: ANNOVAR失敗"; return; }
    fi

    if "$DENOVOSEER_PYTHON" "${_PIPELINE_SCRIPT_DIR}/run_denovoseer.py" \
        --annovar-txt "$MULTIANNO" \
        --out-dir "$DNS_OUT" \
        --sample "${PROBAND_ID}" \
        --dns-dir "$DENOVOSEER_DIR" 2>&1 | tee "$DNS_OUT/denovoseer_run.log" | tail -5; then
        log_info "DeNovoSeer 完了: $DNS_OUT/${PROBAND_ID}_denovoseer.tsv (EXPERIMENTAL)"
    else
        log_warn "DeNovoSeer 実行失敗 (非致命的) — $DNS_OUT/denovoseer_run.log 参照"
    fi

    local elapsed=$(end_timer $start)
    record_timing "25" "DeNovoSeer" "$elapsed"
    log_info "Step 25 completed in $elapsed seconds"
}


#===============================================================================
#                           メイン実行
#===============================================================================

# エラーハンドリング付きステップ実行関数（GUI対応）
run_step_safe() {
    local step_name=$1
    local step_desc=${2:-$step_name}
    shift 2

    # GUI進捗更新: ステップ開始
    update_gui_progress "$step_name" "running" 0 "Starting: $step_desc"

    # 関数を実行し、エラーをキャッチ
    if ! "$@" 2>&1; then
        record_error "$step_name" "$step_desc"
        update_gui_progress "$step_name" "error" 0 "Failed: $step_desc"
        return 1
    fi

    # GUI進捗更新: ステップ完了
    update_gui_progress "$step_name" "completed" 100 "Completed: $step_desc"
    return 0
}

main() {
    # Step 1: QC
    run_step_safe "1a" "FastQC (raw)" step_1a_fastqc_raw || true
    run_step_safe "1b" "fastp QC" step_1b_fastp || true
    run_step_safe "1c" "FastQC (clean)" step_1c_fastqc_clean || true

    # Step 2: 共通BAM作成
    run_step_safe "2" "BAM作成 (fq2bam)" step_2_alignment || true

    # Step 3-4: バリアントコール
    if $RUN_DEEPVARIANT; then
        run_step_safe "3-DV" "DeepVariant calling" step_3_deepvariant || true
        run_step_safe "4-DV" "GLnexus (DeepVariant)" step_4_glnexus_dv || true
    fi

    if $RUN_DEEPVARIANT && $RUN_GATK; then
        cleanup_gpu_memory "before GATK path" || true
    fi

    if $RUN_GATK; then
        run_step_safe "3-GATK" "GATK HaplotypeCaller" step_3_gatk || true
        run_step_safe "4-GATK" "GATK Joint Calling" step_4_joint_gatk || true
    fi

    # Step 5-9: 下流解析
    if $RUN_DEEPVARIANT; then
        run_step_safe "5-9-DV" "DeepVariant downstream analysis" run_downstream_analysis "deepvariant" || true
    fi

    if $RUN_GATK; then
        run_step_safe "5-9-GATK" "GATK downstream analysis" run_downstream_analysis "gatk" || true
    fi

    # Step 10: CNVkit
    run_step_safe "10" "CNVkit" step_10_cnvkit || true

    # Step 12-15: 拡張解析モジュール
    run_step_safe "12" "GATK gCNV" step_12_gatk_gcnv || true
    run_step_safe "12a" "ClinCNV" step_12a_clincnv || true
    run_step_safe "12b" "Excavator2" step_12b_excavator2 || true
    run_step_safe "12c" "ExomeDepth" step_12c_exomedepth || true
    run_step_safe "12d" "XHMM" step_12d_xhmm || true
    run_step_safe "12e" "CNVpytor" step_12e_cnvpytor || true
    run_step_safe "12g" "CoNIFER-lite" step_12g_conifer || true
    run_step_safe "12h" "ECOLE" step_12h_ecole || true
    run_step_safe "12i" "ML-ExonCNV" step_12i_mlexoncnv || true
    run_step_safe "12f" "CNV Ensemble" step_12f_cnv_ensemble || true
    run_step_safe "13" "ExpansionHunter" step_13_expansion_hunter || true
    run_step_safe "14" "Mosaic Detection" step_14_mosaic || true
    run_step_safe "15" "mtDNA Analysis" step_15_mtdna || true

    # Step 16-21: SV/フェージング/ME解析
    run_step_safe "16" "Manta SV" step_16_manta || true
    run_step_safe "17" "Delly SV" step_17_delly || true
    run_step_safe "17b" "GRIDSS2 SV" step_17b_gridss || true
    run_step_safe "17c" "GATK-SV" step_17c_gatksv || true
    run_step_safe "18" "Smoove SV" step_18_smoove || true
    run_step_safe "19" "SURVIVOR SV" step_19_survivor || true
    run_step_safe "20" "WhatsHap Phasing" step_20_whatshap || true
    run_step_safe "21" "MEGAnE" step_21_megane || true

    # Step 22: PromoterAI (プロモーター変異解析)
    run_step_safe "22" "PromoterAI" step_22_promoterai || true

    # Step 23: Kinship Analysis (家族関係検証)
    run_step_safe "23" "Kinship Analysis" step_23_kinship || true

    # Step 24: RankVar (第2ランカー)
    run_step_safe "24" "RankVar" step_24_rankvar || true

    # Step 25: DeNovoSeer (EXPERIMENTAL, 既定OFF)
    run_step_safe "25" "DeNovoSeer" step_25_denovoseer || true

    # Step 11: レポート生成
    run_step_safe "11" "MultiQC" step_11_multiqc || true

    # パイプライン終了時刻
    local PIPELINE_END_TIME=$(date +%s)
    local PIPELINE_END_DATETIME=$(date '+%Y-%m-%d %H:%M:%S')
    local PIPELINE_ELAPSED=$((PIPELINE_END_TIME - PIPELINE_START_TIME))
    local PIPELINE_ELAPSED_FMT=$(format_time $PIPELINE_ELAPSED)

    # バリアント統計の収集
    local DV_RAW_COUNT=0 DV_VEP_COUNT=0 DV_AF_COUNT=0 DV_HIGH_COUNT=0 DV_HIGH_BEFORE_AF=0
    local GATK_RAW_COUNT=0 GATK_VEP_COUNT=0 GATK_AF_COUNT=0 GATK_HIGH_COUNT=0 GATK_HIGH_BEFORE_AF=0
    local CNV_COUNT=0 EH_COUNT=0

    # AFフィルター前のHIGH Impactをカウントする関数
    count_high_impact_before_af() {
        local vcf_file="$1"
        if [[ -f "$vcf_file" ]]; then
            # VEPのCSQフィールドからIMPACT=HIGHを抽出
            bcftools view -H "$vcf_file" 2>/dev/null | \
            awk -F'\t' '{
                if (match($8, /CSQ=[^;]*HIGH[^;]*/)) {
                    print $0
                }
            }' | wc -l || echo "0"
        else
            echo "0"
        fi
    }

    if $RUN_DEEPVARIANT; then
        DV_RAW_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/merged/trio_merged.vcf.gz" 2>/dev/null || echo "0")
        DV_VEP_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/trio_vep_full.vcf.gz" 2>/dev/null || echo "0")
        DV_AF_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/trio_af_filtered.vcf.gz" 2>/dev/null || echo "0")
        DV_HIGH_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/high_damage/trio_HIGH_impact.vcf.gz" 2>/dev/null || echo "0")
        DV_HIGH_BEFORE_AF=$(count_high_impact_before_af "$OUTPUT_DIR/deepvariant/vep/trio_vep_full.vcf.gz")
    fi

    if $RUN_GATK; then
        GATK_RAW_COUNT=$(count_variants "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz" 2>/dev/null || echo "0")
        GATK_VEP_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/trio_vep_full.vcf.gz" 2>/dev/null || echo "0")
        GATK_AF_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz" 2>/dev/null || echo "0")
        GATK_HIGH_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_HIGH_impact.vcf.gz" 2>/dev/null || echo "0")
        GATK_HIGH_BEFORE_AF=$(count_high_impact_before_af "$OUTPUT_DIR/gatk/vep/trio_vep_full.vcf.gz")
    fi

    # === AF閾値別統計 ===
    local AF_05_COUNT=0 AF_01_COUNT=0 AF_001_COUNT=0

    # bcftools +split-vepでAF閾値別にカウント
    count_af_threshold() {
        local vcf_file="$1"
        local threshold="$2"
        if [[ -f "$vcf_file" ]]; then
            bcftools +split-vep -d -f '%CHROM:%POS\t%gnomADg_AF\n' "$vcf_file" 2>/dev/null | \
            sort -u | \
            awk -F'\t' -v thresh="$threshold" '$2 == "." || $2 == "" || ($2+0) < thresh {count++} END {print count+0}'
        else
            echo "0"
        fi
    }

    # GATK AFフィルター済みVCFからAF閾値別カウント
    if [[ -f "$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz" ]]; then
        AF_05_COUNT=$(count_af_threshold "$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz" "0.005")
        AF_01_COUNT=$(count_af_threshold "$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz" "0.001")
        AF_001_COUNT=$(count_af_threshold "$OUTPUT_DIR/gatk/vep/trio_af_filtered.vcf.gz" "0.0001")
    fi

    # === 病原性予測統計 ===
    local CLINVAR_PLP_COUNT=0 CADD_COUNT=0 REVEL_COUNT=0 ALPHAMISSENSE_COUNT=0 SPLICEAI_COUNT=0 HGMD_COUNT=0 POPEVE_COUNT=0

    # 各high_damageファイルからカウント
    if [[ -f "$OUTPUT_DIR/gatk/clinvar/trio_clinvar_PLP.vcf.gz" ]]; then
        CLINVAR_PLP_COUNT=$(count_variants "$OUTPUT_DIR/gatk/clinvar/trio_clinvar_PLP.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/trio_cadd.vcf.gz" ]]; then
        CADD_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_cadd.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/trio_revel.vcf.gz" ]]; then
        REVEL_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_revel.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/trio_alphamissense.vcf.gz" ]]; then
        ALPHAMISSENSE_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_alphamissense.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/trio_spliceai.vcf.gz" ]]; then
        SPLICEAI_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_spliceai.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/trio_hgmd_dm.vcf.gz" ]]; then
        HGMD_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_hgmd_dm.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/high_damage/trio_popeve.vcf.gz" ]]; then
        POPEVE_COUNT=$(count_variants "$OUTPUT_DIR/gatk/high_damage/trio_popeve.vcf.gz" 2>/dev/null || echo "0")
    fi

    # ACMG Secondary Findings統計
    local ACMG_SF_TOTAL=0 ACMG_SF_PLP=0 VUS_WATCHLIST_COUNT=0
    if [[ -f "$OUTPUT_DIR/gatk/acmg_sf/${PROBAND_ID}_acmg_sf.vcf.gz" ]]; then
        ACMG_SF_TOTAL=$(count_variants "$OUTPUT_DIR/gatk/acmg_sf/${PROBAND_ID}_acmg_sf.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/acmg_sf/${PROBAND_ID}_acmg_sf_PLP.vcf.gz" ]]; then
        ACMG_SF_PLP=$(count_variants "$OUTPUT_DIR/gatk/acmg_sf/${PROBAND_ID}_acmg_sf_PLP.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/gatk/vus_watchlist/${PROBAND_ID}_vus_watchlist.tsv" ]]; then
        VUS_WATCHLIST_COUNT=$(tail -n +2 "$OUTPUT_DIR/gatk/vus_watchlist/${PROBAND_ID}_vus_watchlist.tsv" 2>/dev/null | wc -l || echo "0")
    fi

    # CNV/ExpansionHunter統計
    if [[ -f "$OUTPUT_DIR/cnvkit/proband.call.cns" ]]; then
        CNV_COUNT=$(grep -v "^chromosome" "$OUTPUT_DIR/cnvkit/proband.call.cns" 2>/dev/null | wc -l || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/expansion_hunter/expansion_summary.tsv" ]]; then
        EH_COUNT=$(tail -n +2 "$OUTPUT_DIR/expansion_hunter/expansion_summary.tsv" 2>/dev/null | wc -l || echo "0")
    fi

    # SV/Phasing/ME統計
    local SV_COUNT=0 PHASED_COUNT=0 ME_COUNT=0
    if [[ -f "$OUTPUT_DIR/manta/sv_summary.tsv" ]]; then
        SV_COUNT=$(tail -n +2 "$OUTPUT_DIR/manta/sv_summary.tsv" 2>/dev/null | wc -l || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/phasing/trio_phased.vcf.gz" ]]; then
        PHASED_COUNT=$(bcftools view -H "$OUTPUT_DIR/phasing/trio_phased.vcf.gz" 2>/dev/null | wc -l || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/mobile_elements/me_summary.tsv" ]]; then
        ME_COUNT=$(tail -n +2 "$OUTPUT_DIR/mobile_elements/me_summary.tsv" 2>/dev/null | wc -l || echo "0")
    fi

    # Kinship統計
    local KINSHIP_STATUS="N/A" KINSHIP_WARNINGS=0
    if [[ -f "$OUTPUT_DIR/kinship/kinship_result.json" ]]; then
        KINSHIP_STATUS=$(JSON_RESULT_ENV="$OUTPUT_DIR/kinship/kinship_result.json" python3 << 'PYEOF' 2>/dev/null || echo "N/A"
import json, os; d=json.load(open(os.environ["JSON_RESULT_ENV"])); print(d['status'])
PYEOF
)
        KINSHIP_WARNINGS=$(JSON_RESULT_ENV="$OUTPUT_DIR/kinship/kinship_result.json" python3 << 'PYEOF' 2>/dev/null || echo "0"
import json, os; d=json.load(open(os.environ["JSON_RESULT_ENV"])); print(len(d['warnings']))
PYEOF
)
    fi

    # Slivar統計（Homo、De novo、AR Compound）
    local SLIVAR_DENOVO_COUNT=0 SLIVAR_AR_HOMO_COUNT=0 SLIVAR_COMPOUND_HET_COUNT=0 SLIVAR_XL_DENOVO_COUNT=0 SLIVAR_XL_RECESSIVE_COUNT=0
    local SLIVAR_DENOVO_BEFORE_AF=0 SLIVAR_AR_HOMO_BEFORE_AF=0 SLIVAR_COMPOUND_HET_BEFORE_AF=0 SLIVAR_XL_DENOVO_BEFORE_AF=0 SLIVAR_XL_RECESSIVE_BEFORE_AF=0
    
    # Note: AFフィルター前の結果は_full.vcf.gzファイルから直接カウント

    # DeepVariantのSlivar結果を確認（AFフィルター後）
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" ]]; then
        SLIVAR_DENOVO_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" ]]; then
        SLIVAR_AR_HOMO_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz" ]]; then
        SLIVAR_COMPOUND_HET_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_denovo.vcf.gz" ]]; then
        SLIVAR_XL_DENOVO_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_denovo.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_recessive.vcf.gz" ]]; then
        SLIVAR_XL_RECESSIVE_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_recessive.vcf.gz" 2>/dev/null || echo "0")
    fi
    
    # GATKのSlivar結果を確認（AFフィルター後、DeepVariantの結果がない場合、またはGATKの方が多い場合）
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" ]]; then
        local gatk_denovo=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_denovo -gt $SLIVAR_DENOVO_COUNT ]]; then
            SLIVAR_DENOVO_COUNT=$gatk_denovo
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" ]]; then
        local gatk_ar_homo=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_ar_homo -gt $SLIVAR_AR_HOMO_COUNT ]]; then
            SLIVAR_AR_HOMO_COUNT=$gatk_ar_homo
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz" ]]; then
        local gatk_compound_het=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_compound_het -gt $SLIVAR_COMPOUND_HET_COUNT ]]; then
            SLIVAR_COMPOUND_HET_COUNT=$gatk_compound_het
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_denovo.vcf.gz" ]]; then
        local gatk_xl_denovo=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_denovo.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_xl_denovo -gt $SLIVAR_XL_DENOVO_COUNT ]]; then
            SLIVAR_XL_DENOVO_COUNT=$gatk_xl_denovo
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_recessive.vcf.gz" ]]; then
        local gatk_xl_recessive=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_recessive.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_xl_recessive -gt $SLIVAR_XL_RECESSIVE_COUNT ]]; then
            SLIVAR_XL_RECESSIVE_COUNT=$gatk_xl_recessive
        fi
    fi
    
    # AFフィルター前のSlivar結果をカウント（_full.vcf.gzファイルから直接カウント）
    # DeepVariantのAFフィルター前結果ファイルからカウント
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.denovo_full.vcf.gz" ]]; then
        SLIVAR_DENOVO_BEFORE_AF=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.denovo_full.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.ar_homo_full.vcf.gz" ]]; then
        SLIVAR_AR_HOMO_BEFORE_AF=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.ar_homo_full.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.compound_het_full.vcf.gz" ]]; then
        SLIVAR_COMPOUND_HET_BEFORE_AF=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.compound_het_full.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_denovo_full.vcf.gz" ]]; then
        SLIVAR_XL_DENOVO_BEFORE_AF=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_denovo_full.vcf.gz" 2>/dev/null || echo "0")
    fi
    if [[ -f "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_recessive_full.vcf.gz" ]]; then
        SLIVAR_XL_RECESSIVE_BEFORE_AF=$(count_variants "$OUTPUT_DIR/deepvariant/slivar/${PROBAND_ID}_trio.xl_recessive_full.vcf.gz" 2>/dev/null || echo "0")
    fi

    # GATKのAFフィルター前結果ファイルからカウント（DeepVariantの結果がない場合、またはGATKの方が多い場合）
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.denovo_full.vcf.gz" ]]; then
        local gatk_denovo_before=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.denovo_full.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_denovo_before -gt $SLIVAR_DENOVO_BEFORE_AF ]]; then
            SLIVAR_DENOVO_BEFORE_AF=$gatk_denovo_before
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.ar_homo_full.vcf.gz" ]]; then
        local gatk_ar_homo_before=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.ar_homo_full.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_ar_homo_before -gt $SLIVAR_AR_HOMO_BEFORE_AF ]]; then
            SLIVAR_AR_HOMO_BEFORE_AF=$gatk_ar_homo_before
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.compound_het_full.vcf.gz" ]]; then
        local gatk_compound_het_before=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.compound_het_full.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_compound_het_before -gt $SLIVAR_COMPOUND_HET_BEFORE_AF ]]; then
            SLIVAR_COMPOUND_HET_BEFORE_AF=$gatk_compound_het_before
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_denovo_full.vcf.gz" ]]; then
        local gatk_xl_denovo_before=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_denovo_full.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_xl_denovo_before -gt $SLIVAR_XL_DENOVO_BEFORE_AF ]]; then
            SLIVAR_XL_DENOVO_BEFORE_AF=$gatk_xl_denovo_before
        fi
    fi
    if [[ -f "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_recessive_full.vcf.gz" ]]; then
        local gatk_xl_recessive_before=$(count_variants "$OUTPUT_DIR/gatk/slivar/${PROBAND_ID}_trio.xl_recessive_full.vcf.gz" 2>/dev/null || echo "0")
        if [[ $gatk_xl_recessive_before -gt $SLIVAR_XL_RECESSIVE_BEFORE_AF ]]; then
            SLIVAR_XL_RECESSIVE_BEFORE_AF=$gatk_xl_recessive_before
        fi
    fi

    # === Exomiser TOP5 収集 ===
    local EXOMISER_TOP5_JSON="[]"
    # GATKの結果を優先、なければDeepVariantの結果を使用
    local EXOMISER_GENES_TSV=""
    if [[ -f "$OUTPUT_DIR/gatk/exomiser/${PROBAND_ID}_exomiser.genes.tsv" ]]; then
        EXOMISER_GENES_TSV="$OUTPUT_DIR/gatk/exomiser/${PROBAND_ID}_exomiser.genes.tsv"
    elif [[ -f "$OUTPUT_DIR/deepvariant/exomiser/${PROBAND_ID}_exomiser.genes.tsv" ]]; then
        EXOMISER_GENES_TSV="$OUTPUT_DIR/deepvariant/exomiser/${PROBAND_ID}_exomiser.genes.tsv"
    fi

    if [[ -n "$EXOMISER_GENES_TSV" && -f "$EXOMISER_GENES_TSV" ]]; then
        EXOMISER_TOP5_JSON=$(awk -F'\t' 'NR>1 && NR<=6 {
            gsub(/"/, "\\\"", $3)
            gsub(/"/, "\\\"", $5)
            printf "%s{\"rank\": %s, \"gene\": \"%s\", \"moi\": \"%s\", \"combined_score\": %s, \"pheno_score\": %s, \"variant_score\": %s}", \
                (NR>2 ? ", " : ""), $1, $3, $5, $7, $8, $9
        } END { if (NR<=1) print "" }' "$EXOMISER_GENES_TSV")
        EXOMISER_TOP5_JSON="[${EXOMISER_TOP5_JSON}]"
    fi

    # JSONサマリーファイルを作成
    cat > "$PIPELINE_SUMMARY_FILE" << EOF
{
  "pipeline": "Trio Analysis Pipeline v6.2",
  "status": "completed",
  "mode": "trio",
  "samples": {
    "proband": "$PROBAND_ID",
    "father": "$FATHER_ID",
    "mother": "$MOTHER_ID"
  },
  "timing": {
    "start_time": "$PIPELINE_START_DATETIME",
    "end_time": "$PIPELINE_END_DATETIME",
    "elapsed_seconds": $PIPELINE_ELAPSED,
    "elapsed_formatted": "$PIPELINE_ELAPSED_FMT"
  },
  "variant_stats": {
    "deepvariant": {
      "raw_variants": $DV_RAW_COUNT,
      "vep_annotated": $DV_VEP_COUNT,
      "af_filtered": $DV_AF_COUNT,
      "high_impact": $DV_HIGH_COUNT,
      "high_impact_before_af": $DV_HIGH_BEFORE_AF
    },
    "gatk": {
      "raw_variants": $GATK_RAW_COUNT,
      "vep_annotated": $GATK_VEP_COUNT,
      "af_filtered": $GATK_AF_COUNT,
      "high_impact": $GATK_HIGH_COUNT,
      "high_impact_before_af": $GATK_HIGH_BEFORE_AF
    },
    "cnv_calls": $CNV_COUNT,
    "expansion_hunter_loci": $EH_COUNT,
    "structural_variants": $SV_COUNT,
    "phased_variants": $PHASED_COUNT,
    "mobile_elements": $ME_COUNT,
    "slivar": {
      "denovo": $SLIVAR_DENOVO_COUNT,
      "ar_homo": $SLIVAR_AR_HOMO_COUNT,
      "compound_het": $SLIVAR_COMPOUND_HET_COUNT,
      "xl_denovo": $SLIVAR_XL_DENOVO_COUNT,
      "xl_recessive": $SLIVAR_XL_RECESSIVE_COUNT,
      "denovo_before_af": $SLIVAR_DENOVO_BEFORE_AF,
      "ar_homo_before_af": $SLIVAR_AR_HOMO_BEFORE_AF,
      "compound_het_before_af": $SLIVAR_COMPOUND_HET_BEFORE_AF,
      "xl_denovo_before_af": $SLIVAR_XL_DENOVO_BEFORE_AF,
      "xl_recessive_before_af": $SLIVAR_XL_RECESSIVE_BEFORE_AF
    },
    "af_thresholds": {
      "af_lt_1pct": $GATK_AF_COUNT,
      "af_lt_0.5pct": $AF_05_COUNT,
      "af_lt_0.1pct": $AF_01_COUNT,
      "af_lt_0.01pct": $AF_001_COUNT
    },
    "pathogenicity_predictions": {
      "high_impact": $GATK_HIGH_COUNT,
      "clinvar_plp": $CLINVAR_PLP_COUNT,
      "cadd_gte${CADD_THRESHOLD}": $CADD_COUNT,
      "revel_gte0.5": $REVEL_COUNT,
      "alphamissense_pathogenic": $ALPHAMISSENSE_COUNT,
      "spliceai_gte0.5": $SPLICEAI_COUNT,
      "hgmd_dm": $HGMD_COUNT,
      "popeve_damaging": $POPEVE_COUNT
    },
    "acmg_secondary_findings": {
      "sf_total_in_81_genes": $ACMG_SF_TOTAL,
      "sf_plp": $ACMG_SF_PLP,
      "vus_watchlist": $VUS_WATCHLIST_COUNT
    },
    "exomiser_top5": $EXOMISER_TOP5_JSON
  },
  "kinship": {
    "status": "$KINSHIP_STATUS",
    "warnings": $KINSHIP_WARNINGS
  },
  "errors": [
$(if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
    for error in "${PIPELINE_ERRORS[@]}"; do
        echo "    \"$error\","
    done | sed '$ s/,$//'
fi)
  ],
  "output_directory": "$OUTPUT_DIR_ORIGINAL"
}
EOF

    log_info "Pipeline summary saved to: $PIPELINE_SUMMARY_FILE"

    # === HTML サマリー生成 ===
    local HTML_SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.html"
    local ERROR_CLASS=""
    local ERROR_SECTION=""

    if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
        ERROR_CLASS="has-errors"
        ERROR_SECTION="<div class='section error-section'><h2>⚠️ 実行できなかったステップ</h2><ul>"
        for error in "${PIPELINE_ERRORS[@]}"; do
            ERROR_SECTION+="<li>$error</li>"
        done
        ERROR_SECTION+="</ul></div>"
    fi

    cat > "$HTML_SUMMARY_FILE" << 'HTMLEOF'
<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>NGS Trio Pipeline Summary</title>
    <style>
        * { margin: 0; padding: 0; box-sizing: border-box; }
        body {
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            min-height: 100vh;
            padding: 20px;
        }
        .container {
            max-width: 1200px;
            margin: 0 auto;
            background: white;
            border-radius: 15px;
            box-shadow: 0 20px 60px rgba(0,0,0,0.3);
            overflow: hidden;
        }
        header {
            background: linear-gradient(135deg, #2c3e50 0%, #34495e 100%);
            color: white;
            padding: 30px;
            text-align: center;
        }
        header h1 { font-size: 2.5em; margin-bottom: 10px; }
        header .subtitle { opacity: 0.8; font-size: 1.1em; }
        .status-badge {
            display: inline-block;
            padding: 8px 20px;
            border-radius: 20px;
            margin-top: 15px;
            font-weight: bold;
        }
        .status-completed { background: #27ae60; color: white; }
        .status-error { background: #e74c3c; color: white; }
        .content { padding: 30px; }
        .section {
            background: #f8f9fa;
            border-radius: 10px;
            padding: 20px;
            margin-bottom: 20px;
            border-left: 4px solid #3498db;
        }
        .section h2 {
            color: #2c3e50;
            margin-bottom: 15px;
            font-size: 1.3em;
            display: flex;
            align-items: center;
            gap: 10px;
        }
        .error-section { border-left-color: #e74c3c; background: #fdf2f2; }
        .error-section h2 { color: #e74c3c; }
        .error-section ul { margin-left: 20px; color: #c0392b; }
        .trio-section { border-left-color: #9b59b6; }
        .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(300px, 1fr)); gap: 20px; }
        .trio-grid { grid-template-columns: repeat(3, 1fr); }
        .stat-card {
            background: white;
            border-radius: 8px;
            padding: 20px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.1);
            transition: transform 0.2s;
        }
        .stat-card:hover { transform: translateY(-3px); }
        .stat-card h3 {
            color: #7f8c8d;
            font-size: 0.9em;
            text-transform: uppercase;
            margin-bottom: 10px;
        }
        .stat-card .value {
            font-size: 2em;
            font-weight: bold;
            color: #2c3e50;
        }
        .stat-card .value.highlight { color: #e74c3c; }
        .stat-card .value.success { color: #27ae60; }
        .stat-card .value.info { color: #3498db; }
        .stat-card .value.denovo { color: #9b59b6; }
        .stat-card.proband { border-top: 4px solid #3498db; }
        .stat-card.father { border-top: 4px solid #2ecc71; }
        .stat-card.mother { border-top: 4px solid #e91e63; }
        table { width: 100%; border-collapse: collapse; margin-top: 10px; }
        th, td { padding: 12px; text-align: left; border-bottom: 1px solid #ecf0f1; }
        th { background: #34495e; color: white; font-weight: 500; }
        tr:hover { background: #f5f6fa; }
        .timing-info {
            display: flex;
            justify-content: space-around;
            flex-wrap: wrap;
            gap: 20px;
        }
        .timing-item { text-align: center; }
        .timing-item .label { color: #7f8c8d; font-size: 0.9em; }
        .timing-item .time { font-size: 1.5em; font-weight: bold; color: #2c3e50; }
        footer {
            background: #ecf0f1;
            padding: 20px;
            text-align: center;
            color: #7f8c8d;
            font-size: 0.9em;
        }
        @media (max-width: 768px) {
            .grid { grid-template-columns: 1fr; }
            .trio-grid { grid-template-columns: 1fr; }
            header h1 { font-size: 1.8em; }
        }
    </style>
</head>
<body>
    <div class="container">
        <header>
            <h1>NGS Trio Pipeline Summary</h1>
            <div class="subtitle">Trio Analysis Pipeline v6.2</div>
HTMLEOF

    # ステータスバッジを追加
    if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
        echo "            <span class='status-badge status-error'>⚠️ 一部エラーあり</span>" >> "$HTML_SUMMARY_FILE"
    else
        echo "            <span class='status-badge status-completed'>✅ 完了</span>" >> "$HTML_SUMMARY_FILE"
    fi

    cat >> "$HTML_SUMMARY_FILE" << HTMLEOF
        </header>
        <div class="content">
            <div class="section trio-section">
                <h2>👨‍👩‍👧 トリオサンプル情報</h2>
                <div class="grid trio-grid">
                    <div class="stat-card proband">
                        <h3>Proband (発端者)</h3>
                        <div class="value info">$PROBAND_ID</div>
                    </div>
                    <div class="stat-card father">
                        <h3>Father (父親)</h3>
                        <div class="value success">$FATHER_ID</div>
                    </div>
                    <div class="stat-card mother">
                        <h3>Mother (母親)</h3>
                        <div class="value" style="color: #e91e63;">$MOTHER_ID</div>
                    </div>
                </div>
            </div>

            <div class="section">
                <h2>⏱️ 実行時間</h2>
                <div class="timing-info">
                    <div class="timing-item">
                        <div class="label">開始時刻</div>
                        <div class="time">$PIPELINE_START_DATETIME</div>
                    </div>
                    <div class="timing-item">
                        <div class="label">終了時刻</div>
                        <div class="time">$PIPELINE_END_DATETIME</div>
                    </div>
                    <div class="timing-item">
                        <div class="label">実行時間</div>
                        <div class="time" style="color: #27ae60;">$PIPELINE_ELAPSED_FMT</div>
                    </div>
                </div>
            </div>

            <div class="section trio-section">
                <h2>🧬 Slivar 遺伝形式解析</h2>
                <div class="grid">
                    <div class="stat-card">
                        <h3>De Novo 変異</h3>
                        <div class="value denovo">$SLIVAR_DENOVO_COUNT</div>
                        <small style="color:#7f8c8d">AF前: $SLIVAR_DENOVO_BEFORE_AF</small>
                    </div>
                    <div class="stat-card">
                        <h3>AR Homozygous</h3>
                        <div class="value highlight">$SLIVAR_AR_HOMO_COUNT</div>
                        <small style="color:#7f8c8d">AF前: $SLIVAR_AR_HOMO_BEFORE_AF</small>
                    </div>
                    <div class="stat-card">
                        <h3>Compound Het</h3>
                        <div class="value info">$SLIVAR_COMPOUND_HET_COUNT</div>
                        <small style="color:#7f8c8d">AF前: $SLIVAR_COMPOUND_HET_BEFORE_AF</small>
                    </div>
                    <div class="stat-card">
                        <h3>XL De Novo</h3>
                        <div class="value" style="color: #9b59b6;">$SLIVAR_XL_DENOVO_COUNT</div>
                        <small style="color:#7f8c8d">AF前: $SLIVAR_XL_DENOVO_BEFORE_AF</small>
                    </div>
                    <div class="stat-card">
                        <h3>XL Recessive</h3>
                        <div class="value" style="color: #8e44ad;">$SLIVAR_XL_RECESSIVE_COUNT</div>
                        <small style="color:#7f8c8d">AF前: $SLIVAR_XL_RECESSIVE_BEFORE_AF</small>
                    </div>
                </div>
            </div>

            <div class="section">
                <h2>🧬 変異統計</h2>
                <div class="grid">
                    <div class="stat-card">
                        <h3>GATK Raw Variants</h3>
                        <div class="value">$GATK_RAW_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>VEP Annotated</h3>
                        <div class="value">$GATK_VEP_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>AF Filtered (&lt;1%)</h3>
                        <div class="value success">$GATK_AF_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>HIGH Impact</h3>
                        <div class="value highlight">$GATK_HIGH_COUNT</div>
                    </div>
                </div>
            </div>

            <div class="section">
                <h2>🎯 病原性予測</h2>
                <table>
                    <tr><th>カテゴリ</th><th>変異数</th><th>説明</th></tr>
                    <tr><td>ClinVar P/LP</td><td><strong>$CLINVAR_PLP_COUNT</strong></td><td>ClinVar Pathogenic/Likely Pathogenic</td></tr>
                    <tr><td>CADD ≥ $CADD_THRESHOLD</td><td><strong>$CADD_COUNT</strong></td><td>高い有害性スコア</td></tr>
                    <tr><td>REVEL ≥ 0.5</td><td><strong>$REVEL_COUNT</strong></td><td>ミスセンス変異病原性予測</td></tr>
                    <tr><td>AlphaMissense</td><td><strong>$ALPHAMISSENSE_COUNT</strong></td><td>DeepMind AI病原性予測</td></tr>
                    <tr><td>SpliceAI ≥ 0.5</td><td><strong>$SPLICEAI_COUNT</strong></td><td>スプライシング影響予測</td></tr>
                    <tr><td>HGMD DM</td><td><strong>$HGMD_COUNT</strong></td><td>Disease-causing Mutation</td></tr>
                    <tr><td>PopEve</td><td><strong>$POPEVE_COUNT</strong></td><td>集団進化的有害性</td></tr>
                </table>
            </div>

            <div class="section">
                <h2>ACMG Secondary Findings v3.2</h2>
                <table>
                    <tr><th>Category</th><th>Count</th><th>Description</th></tr>
                    <tr><td>ACMG SF Genes (81 genes)</td><td><strong>$ACMG_SF_TOTAL</strong></td><td>All variants in SF genes</td></tr>
                    <tr><td>ACMG SF P/LP</td><td><strong>$ACMG_SF_PLP</strong></td><td>Reportable: Pathogenic/Likely Pathogenic</td></tr>
                    <tr><td>VUS Watchlist</td><td><strong>$VUS_WATCHLIST_COUNT</strong></td><td>VUS in disease genes (reanalysis candidates)</td></tr>
                </table>
            </div>

            <div class="section">
                <h2>📊 AF閾値別統計</h2>
                <table>
                    <tr><th>gnomAD AF閾値</th><th>変異数</th></tr>
                    <tr><td>&lt; 1% (0.01)</td><td><strong>$GATK_AF_COUNT</strong></td></tr>
                    <tr><td>&lt; 0.5% (0.005)</td><td><strong>$AF_05_COUNT</strong></td></tr>
                    <tr><td>&lt; 0.1% (0.001)</td><td><strong>$AF_01_COUNT</strong></td></tr>
                    <tr><td>&lt; 0.01% (0.0001)</td><td><strong>$AF_001_COUNT</strong></td></tr>
                </table>
            </div>

            <div class="section">
                <h2>🔬 追加解析</h2>
                <div class="grid">
                    <div class="stat-card">
                        <h3>CNV Calls</h3>
                        <div class="value info">$CNV_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>ExpansionHunter Loci</h3>
                        <div class="value info">$EH_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Structural Variants</h3>
                        <div class="value info">$SV_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Phased Variants</h3>
                        <div class="value info">$PHASED_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Mobile Elements</h3>
                        <div class="value info">$ME_COUNT</div>
                    </div>
                    <div class="stat-card">
                        <h3>Kinship QC</h3>
                        <div class="value $([ "$KINSHIP_STATUS" = "PASS" ] && echo "success" || echo "warning")">$KINSHIP_STATUS</div>
                    </div>
                </div>
            </div>

$ERROR_SECTION

        </div>
        <footer>
            Generated by NGS Trio Pipeline v6.2 | $(date '+%Y-%m-%d %H:%M:%S')
        </footer>
    </div>
</body>
</html>
HTMLEOF

    log_info "HTML summary saved to: $HTML_SUMMARY_FILE"

    # === 統合臨床レポート生成 (Excel + Dashboard + Index + 使い方ガイド) ===
    local INTEGRATED_REPORT_SCRIPT="${_PIPELINE_SCRIPT_DIR}/generate_integrated_report.py"
    if [[ -f "$INTEGRATED_REPORT_SCRIPT" ]]; then
        log_info "Generating integrated clinical report (Excel + Dashboard + Index + README)"
        local INTEGRATED_REPORT_DIR="$OUTPUT_DIR/integrated_report"
        mkdir -p "$INTEGRATED_REPORT_DIR"
        # v6.2: generate_integrated_report.py は Nextflow レイアウトの glob しか読まない。
        # トリオレイアウト (deepvariant/, gatk/, cnvkit/ 等) を互換リンクで橋渡しする。
        if [[ -f "${_PIPELINE_SCRIPT_DIR}/trio_layout_adapter.py" ]]; then
            python3 "${_PIPELINE_SCRIPT_DIR}/trio_layout_adapter.py" "$OUTPUT_DIR" \
                || log_warn "trio_layout_adapter failed (non-fatal)"
        fi
        if conda run --no-capture-output -n "$CONDA_ENV_VEP" python3 "$INTEGRATED_REPORT_SCRIPT" \
            "$OUTPUT_DIR" "$INTEGRATED_REPORT_DIR" 2>&1 | tee -a "$OUTPUT_DIR/summary/integrated_report.log"; then
            # 家系ID付きコピー (形式: <ID>_integrated_clinical_report.xlsx)
            local _fam_id
            _fam_id=$(awk '!/^#/{print $1; exit}' "$PED_FILE" 2>/dev/null)
            if [[ -n "$_fam_id" && -f "$INTEGRATED_REPORT_DIR/integrated_clinical_report.xlsx" ]]; then
                cp -f "$INTEGRATED_REPORT_DIR/integrated_clinical_report.xlsx" \
                      "$INTEGRATED_REPORT_DIR/${_fam_id}_integrated_clinical_report.xlsx"
            fi
            log_info "Integrated report generated: $INTEGRATED_REPORT_DIR/"
            log_info "  - clinical_dashboard.html"
            log_info "  - integrated_clinical_report.xlsx"
            log_info "  - $OUTPUT_DIR/index.html"
            log_info "  - $OUTPUT_DIR/README_使い方.html"
        else
            log_warn "Integrated report generation failed (non-fatal)"
        fi
    else
        log_warn "Integrated report script not found: $INTEGRATED_REPORT_SCRIPT"
    fi

    # サマリー出力
    echo ""
    echo "==============================================================================="
    echo " Pipeline Completed!"
    echo "==============================================================================="
    echo "Output directory: $OUTPUT_DIR_ORIGINAL"
    echo ""
    echo "Timing:"
    echo "  Started:  $PIPELINE_START_DATETIME"
    echo "  Finished: $PIPELINE_END_DATETIME"
    echo "  Elapsed:  $PIPELINE_ELAPSED_FMT"
    echo ""
    echo "Variant Filtering Summary:"
    if $RUN_DEEPVARIANT; then
        echo "  DeepVariant: $OUTPUT_DIR_ORIGINAL/deepvariant/"
        echo "    Raw variants:     $DV_RAW_COUNT"
        echo "    VEP annotated:    $DV_VEP_COUNT"
        echo "    AF filtered:      $DV_AF_COUNT"
        echo "    HIGH impact:      $DV_HIGH_COUNT"
    fi
    if $RUN_GATK; then
        echo "  GATK:        $OUTPUT_DIR_ORIGINAL/gatk/"
        echo "    Raw variants:     $GATK_RAW_COUNT"
        echo "    VEP annotated:    $GATK_VEP_COUNT"
        echo "    AF filtered:      $GATK_AF_COUNT"
        echo "    HIGH impact:      $GATK_HIGH_COUNT"
    fi
    echo ""

    # === 詳細なフィルタリング統計 ===
    echo "==============================================================================="
    echo " Detailed Filtering Statistics (詳細なフィルタリング統計)"
    echo "==============================================================================="
    echo ""
    echo "【AF（アレル頻度）フィルタリング】"
    echo "  VEP Annotated (GQ>=10):     $GATK_VEP_COUNT"
    echo "  gnomAD AF < 1% (0.01):      $GATK_AF_COUNT"
    echo "  gnomAD AF < 0.5% (0.005):   $AF_05_COUNT"
    echo "  gnomAD AF < 0.1% (0.001):   $AF_01_COUNT"
    echo "  gnomAD AF < 0.01% (0.0001): $AF_001_COUNT"
    echo ""
    echo "【病原性予測フィルタリング】(AF<1%から)"
    echo "  HIGH Impact (VEP):          $GATK_HIGH_COUNT"
    echo "  ClinVar P/LP:               $CLINVAR_PLP_COUNT"
    echo "  CADD >= $CADD_THRESHOLD:                 $CADD_COUNT"
    echo "  REVEL >= 0.5:               $REVEL_COUNT"
    echo "  AlphaMissense (pathogenic): $ALPHAMISSENSE_COUNT"
    echo "  SpliceAI >= 0.5:            $SPLICEAI_COUNT"
    echo "  HGMD DM:                    $HGMD_COUNT"
    echo "  PopEve (damaging):          $POPEVE_COUNT"
    echo ""
    echo "【ACMG Secondary Findings v3.2】"
    echo "  ACMG SF genes (81):         $ACMG_SF_TOTAL variants"
    echo "  ACMG SF P/LP:               $ACMG_SF_PLP variants"
    echo "  VUS Watchlist:              $VUS_WATCHLIST_COUNT variants"
    echo ""

    echo "Other Results:"
    echo "  CNVkit calls:       $CNV_COUNT"
    echo "  ExpansionHunter:    $EH_COUNT loci analyzed"
    echo "  MultiQC:            $OUTPUT_DIR_ORIGINAL/multiqc/"
    echo ""
    # Slivar統計の表示（AFフィルター前後の比較を含む）
    if [[ $SLIVAR_DENOVO_COUNT -gt 0 ]] || [[ $SLIVAR_AR_HOMO_COUNT -gt 0 ]] || [[ $SLIVAR_COMPOUND_HET_COUNT -gt 0 ]] || \
       [[ $SLIVAR_XL_DENOVO_COUNT -gt 0 ]] || [[ $SLIVAR_XL_RECESSIVE_COUNT -gt 0 ]] || \
       [[ $SLIVAR_DENOVO_BEFORE_AF -gt 0 ]] || [[ $SLIVAR_AR_HOMO_BEFORE_AF -gt 0 ]] || [[ $SLIVAR_COMPOUND_HET_BEFORE_AF -gt 0 ]] || \
       [[ $SLIVAR_XL_DENOVO_BEFORE_AF -gt 0 ]] || [[ $SLIVAR_XL_RECESSIVE_BEFORE_AF -gt 0 ]]; then
        echo "==============================================================================="
        echo " Slivar Inheritance Analysis (遺伝形式解析)"
        echo "==============================================================================="
        echo ""
        echo "【AFフィルター後（絞り込み後）】"
        echo "  De novo variants:        $SLIVAR_DENOVO_COUNT"
        echo "  AR Homozygous:           $SLIVAR_AR_HOMO_COUNT"
        echo "  AR Compound Het:         $SLIVAR_COMPOUND_HET_COUNT"
        echo "  XL De novo:              $SLIVAR_XL_DENOVO_COUNT"
        echo "  XL Recessive:            $SLIVAR_XL_RECESSIVE_COUNT"
        echo ""
        
        # AFフィルター前の統計がある場合、比較を表示
        if [[ $SLIVAR_DENOVO_BEFORE_AF -gt 0 ]] || [[ $SLIVAR_AR_HOMO_BEFORE_AF -gt 0 ]] || [[ $SLIVAR_COMPOUND_HET_BEFORE_AF -gt 0 ]] || \
           [[ $SLIVAR_XL_DENOVO_BEFORE_AF -gt 0 ]] || [[ $SLIVAR_XL_RECESSIVE_BEFORE_AF -gt 0 ]]; then
            echo "【AFフィルター前（絞り込み前）】"
            echo "  De novo variants:        $SLIVAR_DENOVO_BEFORE_AF"
            echo "  AR Homozygous:           $SLIVAR_AR_HOMO_BEFORE_AF"
            echo "  AR Compound Het:         $SLIVAR_COMPOUND_HET_BEFORE_AF"
            echo "  XL De novo:              $SLIVAR_XL_DENOVO_BEFORE_AF"
            echo "  XL Recessive:            $SLIVAR_XL_RECESSIVE_BEFORE_AF"
            echo ""
            
            # AFフィルターによる減少率を計算
            if [[ $SLIVAR_DENOVO_BEFORE_AF -gt 0 ]]; then
                denovo_reduction=$(echo "scale=1; ($SLIVAR_DENOVO_BEFORE_AF - $SLIVAR_DENOVO_COUNT) * 100 / $SLIVAR_DENOVO_BEFORE_AF" | bc 2>/dev/null || echo "0.0")
                echo "  De novo減少率:          ${denovo_reduction}%"
            fi
            if [[ $SLIVAR_AR_HOMO_BEFORE_AF -gt 0 ]]; then
                ar_homo_reduction=$(echo "scale=1; ($SLIVAR_AR_HOMO_BEFORE_AF - $SLIVAR_AR_HOMO_COUNT) * 100 / $SLIVAR_AR_HOMO_BEFORE_AF" | bc 2>/dev/null || echo "0.0")
                echo "  AR Homo減少率:          ${ar_homo_reduction}%"
            fi
            if [[ $SLIVAR_COMPOUND_HET_BEFORE_AF -gt 0 ]]; then
                compound_het_reduction=$(echo "scale=1; ($SLIVAR_COMPOUND_HET_BEFORE_AF - $SLIVAR_COMPOUND_HET_COUNT) * 100 / $SLIVAR_COMPOUND_HET_BEFORE_AF" | bc 2>/dev/null || echo "0.0")
                echo "  Compound Het減少率:      ${compound_het_reduction}%"
            fi
            if [[ $SLIVAR_XL_DENOVO_BEFORE_AF -gt 0 ]]; then
                xl_denovo_reduction=$(echo "scale=1; ($SLIVAR_XL_DENOVO_BEFORE_AF - $SLIVAR_XL_DENOVO_COUNT) * 100 / $SLIVAR_XL_DENOVO_BEFORE_AF" | bc 2>/dev/null || echo "0.0")
                echo "  XL De novo減少率:        ${xl_denovo_reduction}%"
            fi
            if [[ $SLIVAR_XL_RECESSIVE_BEFORE_AF -gt 0 ]]; then
                xl_recessive_reduction=$(echo "scale=1; ($SLIVAR_XL_RECESSIVE_BEFORE_AF - $SLIVAR_XL_RECESSIVE_COUNT) * 100 / $SLIVAR_XL_RECESSIVE_BEFORE_AF" | bc 2>/dev/null || echo "0.0")
                echo "  XL Recessive減少率:      ${xl_recessive_reduction}%"
            fi
            echo ""
            
            # 一般的なTrio WESでの範囲との比較
            echo "【一般的なTrio WESでの範囲との比較】"
            echo "  De novo (AF後):          $SLIVAR_DENOVO_COUNT (一般的な範囲: 0-50件)"
            echo "  AR Homo (AF後):          $SLIVAR_AR_HOMO_COUNT (一般的な範囲: 0-20件)"
            echo "  Compound Het (AF後):     $SLIVAR_COMPOUND_HET_COUNT (一般的な範囲: 0-100件)"
            echo "  XL De novo (AF後):       $SLIVAR_XL_DENOVO_COUNT (一般的な範囲: 0-10件)"
            echo "  XL Recessive (AF後):     $SLIVAR_XL_RECESSIVE_COUNT (一般的な範囲: 0-10件)"
            echo ""
        else
            echo "【一般的なTrio WESでの範囲との比較】"
            echo "  De novo:                 $SLIVAR_DENOVO_COUNT (一般的な範囲: 0-50件)"
            echo "  AR Homo:                 $SLIVAR_AR_HOMO_COUNT (一般的な範囲: 0-20件)"
            echo "  Compound Het:            $SLIVAR_COMPOUND_HET_COUNT (一般的な範囲: 0-100件)"
            echo "  XL De novo:              $SLIVAR_XL_DENOVO_COUNT (一般的な範囲: 0-10件)"
            echo "  XL Recessive:            $SLIVAR_XL_RECESSIVE_COUNT (一般的な範囲: 0-10件)"
            echo ""
            echo "※ AFフィルター前の統計は利用できません（trio_vep_full.vcf.gzが見つかりませんでした）"
            echo ""
        fi
        echo "==============================================================================="
        echo ""
    fi
    echo "Step Timing Details:"
    cat "$TIMING_FILE"
    echo ""
    
    # エラーサマリーの表示
    if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
        echo "==============================================================================="
        echo " ⚠️  実行できなかったステップ (Failed Steps)"
        echo "==============================================================================="
        for error in "${PIPELINE_ERRORS[@]}"; do
            echo "  ❌ $error"
        done
        echo ""
        echo "上記のステップはエラーによりスキップされましたが、"
        echo "パイプラインは続行され、他のステップは正常に完了しました。"
        echo "==============================================================================="
        echo ""
    else
        echo "==============================================================================="
        echo " ✅ すべてのステップが正常に完了しました"
        echo "==============================================================================="
        echo ""
    fi
    
    echo "Summary JSON: $PIPELINE_SUMMARY_FILE"
    echo "==============================================================================="
}

# 実行
main
