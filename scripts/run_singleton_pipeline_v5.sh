#!/bin/bash
#===============================================================================
# Singleton Analysis Pipeline v5: Dual Variant Caller (DeepVariant + GATK)
#
# Version: 5.3 (GPUメモリ最適化 + スペース対応 + 文字サニタイズ)
#
# Usage: ./run_singleton_pipeline_v5.sh <config_file>
#
# Features:
#   - DeepVariant と GATK HaplotypeCaller の両方でバリアントコール
#   - パスにスペースが含まれる場合の自動対応
#   - 既存出力ファイルをスキップして再開可能
#   - RNU4-2等の非コードRNA変異検出改善
#   - Excel出力対応
#
#===============================================================================

set -e
set -o pipefail

#===============================================================================
#                           設定セクション (CONFIG)
#===============================================================================

#--- パイプライン制御 ---
SKIP_STEPS=""                    # デフォルト: 全ステップ実行
RESUME_FROM=""                   # このステップから再開 (例: "5")
DRY_RUN=false                    # true: 実行せずコマンド表示のみ
RUN_DEEPVARIANT=true             # DeepVariantパスを実行
RUN_GATK=true                    # GATKパスを実行

#--- 高速モード設定 ---
FAST_MODE=false                  # true: SpliceAI/dbNSFP/HGMD等の重い解析をスキップ
SKIP_SPLICEAI=false              # true: SpliceAIのみスキップ
SKIP_DBNSFP=false                # true: dbNSFPのみスキップ
SKIP_HGMD=false                  # true: HGMDのみスキップ
SKIP_G2P=false                   # true: G2Pのみスキップ
SKIP_DBNSFP_GENE=false           # COMPREHENSIVEモードではZFIN/HPA等の遺伝子アノテーションを含める

#--- リソース設定 ---
TOTAL_CORES=$(nproc)                                    # 総CPU コア数を自動検出
VEP_FORK=12                      # VEP並列数 (並列実行時は自動で半分に)
FASTQC_THREADS=8                 # FastQCスレッド数
FASTP_THREADS=12                 # fastpスレッド数（高速化）
CNVKIT_THREADS=8                 # CNVkitスレッド数
NUM_GPUS=1                       # Parabricks GPU数
PARALLEL_DOWNSTREAM=true         # DeepVariant/GATK下流解析を並列実行
SKIP_FASTQC_RAW=true            # raw FASTQのFastQCをスキップ（時間短縮）
SKIP_VEP_GQ10=true              # GQ10用VEPをスキップ（時間短縮、ClinVarはメインVEPから抽出）

#--- I/O最適化 ---
BGZIP_THREADS=${BGZIP_THREADS:-4}
BCFTOOLS_THREADS=${BCFTOOLS_THREADS:-4}

#--- GPU メモリ最適化設定 ---
GPU_LOW_MEMORY=true              # GPUメモリ節約モード (OOM対策)
BWA_NSTREAMS=1                   # BWAストリーム数 (1=省メモリ, 2=高速)

#--- 解析モード設定 (WES/WGS) ---
ANALYSIS_TYPE="WGS"              # "WES" or "WGS" (BEDファイル指定で自動切り替え)
TARGET_BED=""                    # ターゲット領域BEDファイル (空欄=WGS全領域)
CNVKIT_TARGET=""                 # CNVkit用ターゲットBED (空欄時はTARGET_BEDを使用)

#--- リファレンスファイル ---
REF="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
KNOWN_SITES="/home/user/NGS/work/reference/Homo_sapiens_assembly38.dbsnp138.vcf"
DBNSFP="/data/extradrive2/NGS/reference/dbNSFP5.3.1a_grch38.gz"
SPLICEAI_SNV="/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="/home/user/NGS/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
HGMD_VCF="/data/extradrive2/NGS/reference/HGMD_Pro_2024.3_hg38.vcf.gz"
VEP_CACHE="$HOME/.vep"

#--- ツールパス ---
EXOMISER_DIR="/home/user/tools/exomiser/exomiser-cli-14.0.2"
EXOMISER_JAR="exomiser-cli-14.0.2.jar"
CTR_BAM_DIR="/data/extradrive2/NGS/ctr/bam"
CTR_BAM_PATTERN="Macro_t2m_*.bqsr.bam"

#--- Excel出力スクリプト ---
VCF_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/vcf_to_excel.py"

#--- Docker設定 ---
PB_VERSION="4.6.0-1"
PB_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}"
# DOCKER_MOUNT_PATHSは後でsetup_docker_mounts()で動的に設定
DOCKER_MOUNT_PATHS_BASE="-v /home/user:/home/user -v /data:/data -v /tmp:/tmp"
DOCKER_MOUNT_PATHS=""
DOCKER_ENV="-e TMPDIR=/tmp"

#--- Conda環境名 ---
CONDA_ENV_QC="wes"
CONDA_ENV_VEP="vep115"
CONDA_ENV_EXOMISER="exomiser"
CONDA_ENV_CNVKIT="CNVkit_env"

#--- フィルタ閾値 ---
MIN_DP=10
GQ_STRICT=20
GQ_LOOSE=10
AB_MIN=0.25
AB_MAX=0.75

AF_GNOMAD_MAX=0.01
AF_NHOMALT_MAX=1
AF_REGENERON_MAX=0.01

SPLICEAI_THRESHOLD=0.5
ALPHAMISSENSE_THRESHOLD=0.9
POPEVE_THRESHOLD=0.5

#--- 高ダメージバリアント抽出スクリプト ---
HIGH_DAMAGE_SCRIPT="/home/user/NGS/scripts/extract_high_damage_variants.py"

#--- 高度解析モジュール設定 ---
RUN_GATK_GCNV=${RUN_GATK_GCNV:-true}          # GATK gCNV (高精度CNV解析)
RUN_EXPANSION_HUNTER=${RUN_EXPANSION_HUNTER:-true}  # リピート伸長解析
RUN_MOSAIC=${RUN_MOSAIC:-true}                # 体細胞モザイク解析
RUN_MTDNA=${RUN_MTDNA:-true}                  # mtDNA解析

#--- 高度解析モジュール読み込み ---
ADVANCED_MODULES="/home/user/NGS/scripts/advanced_analysis_modules.sh"
if [[ -f "$ADVANCED_MODULES" ]]; then
    source "$ADVANCED_MODULES"
fi

#===============================================================================
#                    VEP dbNSFP アノテーションプリセット
#===============================================================================
# MINIMAL: 必要最低限 (12 variant + 8 gene fields, 最速)
# STANDARD: 臨床解釈に重要 (80 variant + 51 gene fields, バランス型)
# COMPREHENSIVE: 全フィールド (501 variant + 149 gene fields, 最も詳細)
VEP_ANNOTATION_PRESET="${VEP_ANNOTATION_PRESET:-COMPREHENSIVE}"

# 設定ファイルディレクトリ
VEP_CONFIG_DIR="/home/user/NGS/config"

# dbNSFP_gene データファイル (正しいパス)
DBNSFP_GENE_FILE="/data/extradrive2/NGS/reference/dbNSFP5.3.1a/dbNSFP5.3_gene.gz"

# プリセットに応じてフィールドを読み込む関数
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

    # バリアントフィールド読み込み
    if [[ -f "$variant_file" ]]; then
        VEP_DBNSFP_FIELDS=$(cat "$variant_file")
    else
        # フォールバック (STANDARD相当)
        VEP_DBNSFP_FIELDS="REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,MetaRNN_score,MetaRNN_pred,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred"
    fi

    # 遺伝子フィールド読み込み
    if [[ -f "$gene_file" ]]; then
        VEP_DBNSFP_GENE_FIELDS=$(cat "$gene_file")
    else
        # フォールバック
        VEP_DBNSFP_GENE_FIELDS="gnomAD_pLI,gnomAD_pRec,gnomAD_pNull,gnomAD_LOEUF,OMIM_id,MIM_phenotype_id,Disease_description,HPO_id,HPO_name,Essential_gene,GO_biological_process"
    fi

    # MINIMAL/STANDARDでは遺伝子アノテーションを有効化
    SKIP_DBNSFP_GENE=false
}

# プリセットに基づいてフィールドを読み込み
load_preset_fields "$VEP_ANNOTATION_PRESET"

#--- G2P データファイル ---
# G2PプラグインはCSVを期待、カラム名は gene_symbol（アンダースコア）
G2P_DATA="/home/user/.vep/G2P/G2P_Panels_All_fixed.csv"  # 全パネル統合版（4971遺伝子）

#--- VEP高速化設定 ---
VEP_BUFFER_SIZE=10000             # バッファサイズ（デフォルト5000、大きいと高速）
VEP_NO_STATS=true                 # 統計出力をスキップ（高速化）

#--- Exomiser設定 ---
EXOMISER_FREQ_MAX=1.0
EXOMISER_NUM_GENES=50

#===============================================================================
#                           ユーティリティ関数
#===============================================================================

log_info()  { echo -e "\033[34m[INFO]\033[0m $1"; }
log_step()  { echo -e "\n\033[32m=== $1 ===\033[0m"; }
log_warn()  { echo -e "\033[33m[WARN]\033[0m $1"; }
log_error() { echo -e "\033[31m[ERROR]\033[0m $1"; }
log_done()  { echo -e "\033[32m[DONE]\033[0m $1"; }

start_timer() { date +%s; }
end_timer() { local start=$1; echo $(($(date +%s) - start)); }
format_time() {
    local secs=$1
    printf "%02d:%02d:%02d" $((secs/3600)) $(((secs%3600)/60)) $((secs%60))
}

TIMING_FILE=""
record_timing() {
    local step=$1 desc=$2 secs=$3
    echo -e "${step}\t${desc}\t$(format_time $secs)" >> "$TIMING_FILE"
}

count_variants() { bcftools view -H "$1" 2>/dev/null | wc -l; }

#--- GPU メモリ解放関数 ---
# GPUメモリ使用量を取得 (MB)
get_gpu_memory_used() {
    nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "0"
}

# GPUメモリ解放を待機
wait_for_gpu_memory() {
    local max_wait=${1:-60}      # 最大待機時間（秒）
    local target_mb=${2:-2000}   # 目標メモリ使用量（MB以下になるまで待機）
    local check_interval=5       # チェック間隔（秒）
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
        log_warn "GPU memory cleanup timeout after ${max_wait}s (current: $(get_gpu_memory_used)MB)"
    fi
}

# 完全なGPUメモリクリーンアップ
cleanup_gpu_memory() {
    local description=${1:-"between operations"}

    log_info "GPU memory cleanup ${description}..."

    # ディスクバッファをフラッシュ
    sync

    # Dockerの未使用コンテナ/キャッシュをクリーンアップ（オプション）
    docker container prune -f 2>/dev/null || true

    # 短い待機
    sleep 3

    # GPUメモリ使用量を確認して待機
    wait_for_gpu_memory 45 2000

    # 追加の安定化待機
    sleep 2
    sync

    log_info "GPU memory cleanup completed (current: $(get_gpu_memory_used)MB)"
}

# 軽量なGPUメモリクリーンアップ
cleanup_gpu_memory_light() {
    log_info "Light GPU memory cleanup..."
    sync
    sleep 5
    local mem=$(get_gpu_memory_used)
    log_info "GPU memory: ${mem}MB"
}

should_skip() {
    local step=$1
    if [[ -n "$RESUME_FROM" ]]; then
        local step_num="${step%%[a-zA-Z]*}"
        local resume_num="${RESUME_FROM%%[a-zA-Z]*}"
        if [[ "$step_num" =~ ^[0-9]+$ && "$resume_num" =~ ^[0-9]+$ ]]; then
            (( step_num < resume_num )) && return 0
        fi
    fi
    [[ ",$SKIP_STEPS," == *",$step,"* ]] && return 0
    return 1
}

activate_conda() {
    local env_name=$1
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$env_name"
    log_info "Activated conda environment: $env_name"
}

#===============================================================================
#                文字列サニタイズ・パス検証機能
#===============================================================================

# 全角文字を半角に変換する関数
# 日本語の全角英数字をASCIIに変換
sanitize_sample_id() {
    local input="$1"
    # 全角英数字を半角に変換
    local output=$(echo "$input" | sed 'y/０１２３４５６７８９ＡＢＣＤＥＦＧＨＩＪＫＬＭＮＯＰＱＲＳＴＵＶＷＸＹＺａｂｃｄｅｆｇｈｉｊｋｌｍｎｏｐｑｒｓｔｕｖｗｘｙｚ/0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz/')
    # スペースをアンダースコアに変換
    output=$(echo "$output" | tr ' ' '_')
    # 特殊文字を除去（英数字、アンダースコア、ハイフン、ドットのみ許可）
    output=$(echo "$output" | sed 's/[^a-zA-Z0-9_.-]//g')

    if [[ "$input" != "$output" ]]; then
        log_warn "SAMPLE_ID contains invalid characters: '$input' -> '$output'" >&2
    fi
    echo "$output"
}

# スペースを含むパスをアンダースコアに変換した一時パスを作成
# シンボリックリンクで元パスに接続
# 注: ログメッセージはstderrに出力し、パスはstdoutに出力
setup_safe_path() {
    local original_path="$1"

    # スペースが含まれない場合はそのまま返す
    if [[ "$original_path" != *" "* ]]; then
        echo "$original_path"
        return 0
    fi

    log_warn "Path contains spaces: $original_path" >&2
    log_info "Creating symlink with safe path..." >&2

    # スペースをアンダースコアに変換
    local safe_name=$(basename "$original_path" | tr ' ' '_')
    local safe_path="/tmp/ngs_pipeline_${safe_name}_$$"

    # 既存のシンボリックリンクを削除
    rm -f "$safe_path" 2>/dev/null || true

    # 元のディレクトリを作成（まだ存在しない場合）
    mkdir -p "$original_path"

    # シンボリックリンクを作成
    ln -s "$original_path" "$safe_path"

    log_info "Safe path created: $safe_path -> $original_path" >&2
    echo "$safe_path"
}

# シンボリックリンクをクリーンアップ
cleanup_safe_path() {
    local safe_path="$1"
    if [[ "$safe_path" == /tmp/ngs_pipeline_* ]]; then
        rm -f "$safe_path" 2>/dev/null || true
    fi
}

# Dockerマウントパスを設定（スペース対応）
# OUTPUT_DIR_ORIGINALにスペースが含まれる場合、Docker内で安全なパスにマッピング
setup_docker_mounts() {
    local original_path="$1"

    # スペースが含まれない場合は通常のマウント
    if [[ "$original_path" != *" "* ]]; then
        DOCKER_MOUNT_PATHS="$DOCKER_MOUNT_PATHS_BASE"
        DOCKER_SAFE_OUTPUT_DIR="$original_path"
        return
    fi

    # スペースを含むパスの場合、Docker内で安全なパスにマッピング
    local safe_name=$(basename "$original_path" | tr ' ' '_' | tr -cd 'a-zA-Z0-9_.-')
    DOCKER_SAFE_OUTPUT_DIR="/mnt/ngs_output_${safe_name}"

    # Docker内でスペース無しのパスにマウント
    DOCKER_MOUNT_PATHS="$DOCKER_MOUNT_PATHS_BASE -v \"$original_path\":\"$DOCKER_SAFE_OUTPUT_DIR\""

    log_info "Docker mount configured: '$original_path' -> '$DOCKER_SAFE_OUTPUT_DIR'"
}

#===============================================================================
#                           Configファイル読み込み
#===============================================================================

if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <config_file>"
    echo ""
    echo "Config file format (TSV):"
    echo "  SAMPLE_ID    <sample_id>    <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  OUTPUT_DIR   <output_directory>"
    echo "  HPO_TERMS    <comma-separated HPO terms>     # Optional"
    echo ""
    echo "Note: Paths with spaces are automatically handled via symlinks."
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
        SAMPLE_ID)  SAMPLE_ID="$val1"; SAMPLE_R1="$val2"; SAMPLE_R2="$val3" ;;
        OUTPUT_DIR) OUTPUT_DIR_ORIGINAL="$val1" ;;
        HPO_TERMS)  HPO_TERMS="$val1" ;;
    esac
done < "$CONFIG_FILE"

# 入力検証
if [[ -z "$SAMPLE_ID" ]]; then
    log_error "SAMPLE_ID is required in config file"
    exit 1
fi

# SAMPLE_IDをサニタイズ（全角文字の半角変換、特殊文字除去）
SAMPLE_ID=$(sanitize_sample_id "$SAMPLE_ID")

if [[ -z "$SAMPLE_R1" || -z "$SAMPLE_R2" ]]; then
    log_error "FASTQ files (R1, R2) are required for SAMPLE_ID"
    exit 1
fi

if [[ -z "$OUTPUT_DIR_ORIGINAL" ]]; then
    log_error "OUTPUT_DIR is required in config file"
    exit 1
fi

# パスにスペースがある場合は安全なパスに変換
OUTPUT_DIR=$(setup_safe_path "$OUTPUT_DIR_ORIGINAL")
SAFE_PATH_USED=false
if [[ "$OUTPUT_DIR" != "$OUTPUT_DIR_ORIGINAL" ]]; then
    SAFE_PATH_USED=true
fi

# Dockerマウントパスを設定（スペース対応）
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
mkdir -p "$OUTPUT_DIR"/deepvariant/{vcf,vep,clinvar,exomiser,excel}
mkdir -p "$OUTPUT_DIR"/gatk/{vcf,vep,clinvar,exomiser,excel}
mkdir -p "$OUTPUT_DIR"/{cnvkit/{segments,calls,vcf,plots},multiqc}

TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"
if [[ ! -f "$TIMING_FILE" ]]; then
    echo -e "Step\tDescription\tTime" > "$TIMING_FILE"
fi

#===============================================================================
#                           パイプライン開始
#===============================================================================

echo "==============================================================================="
echo " Singleton Analysis Pipeline v5.3 (Dual Variant Caller)"
echo "==============================================================================="
echo "Sample:  $SAMPLE_ID"
echo "R1:      $SAMPLE_R1"
echo "R2:      $SAMPLE_R2"
echo "Output:  $OUTPUT_DIR_ORIGINAL"
if $SAFE_PATH_USED; then
    echo "SafePath: $OUTPUT_DIR (symlink)"
fi
echo "Callers: DeepVariant=$RUN_DEEPVARIANT, GATK=$RUN_GATK"
echo "VEP Fork: $VEP_FORK"
echo "Started: $(date)"
echo "==============================================================================="

#===============================================================================
#                    Step 1: QC
#===============================================================================

step_1a_fastqc_raw() {
    if $SKIP_FASTQC_RAW; then log_info "Skipping Step 1a (SKIP_FASTQC_RAW=true)"; return; fi
    if should_skip "1a"; then log_info "Skipping Step 1a"; return; fi

    if compgen -G "$OUTPUT_DIR/qc/fastqc_raw/*_R1_fastqc.html" > /dev/null; then
        log_info "Skipping Step 1a (output exists)"
        return
    fi

    log_step "Step 1a: FastQC on raw FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t $FASTQC_THREADS \
        "$SAMPLE_R1" "$SAMPLE_R2" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1a" "FastQC (raw)" "$elapsed"
    log_done "Step 1a completed in $(format_time $elapsed)"
}

step_1b_fastp() {
    if should_skip "1b"; then log_info "Skipping Step 1b"; return; fi

    local OUT_R1="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local OUT_R2="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"

    # 既存ファイルの整合性チェック
    if [[ -f "$OUT_R1" ]] && [[ -f "$OUT_R2" ]]; then
        log_info "Checking existing fastp output integrity..."
        if gzip -t "$OUT_R1" 2>/dev/null && gzip -t "$OUT_R2" 2>/dev/null; then
            log_info "Skipping Step 1b (output exists and is valid)"
            return
        else
            log_warn "Existing fastp output is corrupted, will regenerate..."
            rm -f "$OUT_R1" "$OUT_R2"
        fi
    fi

    log_step "Step 1b: fastp QC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    local MAX_RETRIES=3
    local retry_count=0
    local fastp_success=false

    while [ $retry_count -lt $MAX_RETRIES ] && [ "$fastp_success" = "false" ]; do
        retry_count=$((retry_count + 1))
        log_info "Processing $SAMPLE_ID... (attempt $retry_count/$MAX_RETRIES)"

        # 既存の出力ファイルを削除（破損ファイル対策）
        rm -f "$OUT_R1" "$OUT_R2"

        fastp -i "$SAMPLE_R1" -I "$SAMPLE_R2" \
            -o "$OUT_R1" \
            -O "$OUT_R2" \
            -h "$OUTPUT_DIR/fastp/${SAMPLE_ID}_fastp.html" \
            -j "$OUTPUT_DIR/fastp/${SAMPLE_ID}_fastp.json" \
            --qualified_quality_phred 20 \
            --unqualified_percent_limit 40 \
            --length_required 50 \
            --thread $FASTP_THREADS

        # gzip整合性チェック
        log_info "Verifying gzip integrity for $SAMPLE_ID..."
        local gzip_error=false

        if ! gzip -t "$OUT_R1" 2>/dev/null; then
            log_warn "gzip integrity check failed for ${SAMPLE_ID}_clean_R1.fastq.gz"
            gzip_error=true
        fi

        if ! gzip -t "$OUT_R2" 2>/dev/null; then
            log_warn "gzip integrity check failed for ${SAMPLE_ID}_clean_R2.fastq.gz"
            gzip_error=true
        fi

        if [ "$gzip_error" = "false" ]; then
            fastp_success=true
            log_info "gzip integrity verified for $SAMPLE_ID"
        else
            log_warn "fastp output corrupted for $SAMPLE_ID, will retry..."
            sleep 2
        fi
    done

    if [ "$fastp_success" = "false" ]; then
        log_error "fastp failed for $SAMPLE_ID after $MAX_RETRIES attempts (gzip integrity check failed)"
        exit 1
    fi

    local elapsed=$(end_timer $start)
    record_timing "1b" "fastp" "$elapsed"
    log_done "Step 1b completed in $(format_time $elapsed)"
}

step_1c_fastqc_clean() {
    if should_skip "1c"; then log_info "Skipping Step 1c"; return; fi

    if [[ -f "$OUTPUT_DIR/qc/fastqc_clean/${SAMPLE_ID}_clean_R1_fastqc.html" ]]; then
        log_info "Skipping Step 1c (output exists)"
        return
    fi

    log_step "Step 1c: FastQC on cleaned FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_clean" -t $FASTQC_THREADS \
        "$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz" \
        "$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1c" "FastQC (clean)" "$elapsed"
    log_done "Step 1c completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 2: BAM作成 (fq2bam)
#===============================================================================

step_2_alignment() {
    if should_skip "2"; then log_info "Skipping Step 2"; return; fi

    local OUT_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"

    if [[ -f "$OUT_BAM" ]]; then
        log_info "Skipping Step 2 (BAM exists)"
        return
    fi

    log_step "Step 2: Parabricks fq2bam (BAM作成)"
    local start=$(start_timer)

    local FQ1="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local FQ2="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"

    # Docker内で使用するパス（スペース対応）
    local DOCKER_FQ1="$DOCKER_SAFE_OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local DOCKER_FQ2="$DOCKER_SAFE_OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"
    local DOCKER_OUT_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Aligning $SAMPLE_ID with fq2bam..."

    # GPUメモリ最適化オプションを構築
    local GPU_OPTS=""
    if $GPU_LOW_MEMORY; then
        GPU_OPTS="--low-memory --bwa-nstreams $BWA_NSTREAMS"
        log_info "Using GPU low-memory mode (streams=$BWA_NSTREAMS)"
    fi

    # fq2bam実行（OOMの場合はリトライ）
    local RETRY_COUNT=0
    local MAX_RETRIES=2
    local FQ2BAM_SUCCESS=false

    while [[ $RETRY_COUNT -lt $MAX_RETRIES ]] && ! $FQ2BAM_SUCCESS; do
        if eval docker run --rm --gpus all --user "$(id -u):$(id -g)" $DOCKER_ENV $DOCKER_MOUNT_PATHS \
            $PB_IMAGE pbrun fq2bam \
            --ref \"$REF\" \
            --in-fq \"$DOCKER_FQ1\" \"$DOCKER_FQ2\" \"@RG\\tID:${SAMPLE_ID}\\tSM:${SAMPLE_ID}\\tPL:ILLUMINA\\tPU:${SAMPLE_ID}.1\\tLB:${SAMPLE_ID}\" \
            --out-bam \"$DOCKER_OUT_BAM\" \
            --bwa-options \"-M -T 30\" \
            --tmp-dir \"$DOCKER_TMP\" \
            --num-gpus $NUM_GPUS \
            $GPU_OPTS; then
            FQ2BAM_SUCCESS=true
        else
            RETRY_COUNT=$((RETRY_COUNT + 1))
            if [[ $RETRY_COUNT -lt $MAX_RETRIES ]]; then
                log_warn "fq2bam failed (attempt $RETRY_COUNT), retrying with more memory optimization..."
                # 次のリトライでより省メモリなオプションを使用
                GPU_OPTS="--low-memory --bwa-nstreams 1"
                sleep 5
            fi
        fi
    done

    if ! $FQ2BAM_SUCCESS; then
        log_error "fq2bam failed after $MAX_RETRIES attempts"
        exit 1
    fi

    # BAM QC
    samtools flagstat "$OUT_BAM" > "$OUTPUT_DIR/qc/bam/${SAMPLE_ID}_flagstat.txt"
    samtools stats "$OUT_BAM" > "$OUTPUT_DIR/qc/bam/${SAMPLE_ID}_stats.txt"
    samtools idxstats "$OUT_BAM" > "$OUTPUT_DIR/qc/bam/${SAMPLE_ID}_idxstats.txt"

    local elapsed=$(end_timer $start)
    record_timing "2" "fq2bam alignment" "$elapsed"
    log_done "Step 2 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 3-DV: DeepVariant パス
#===============================================================================

step_3_deepvariant() {
    if ! $RUN_DEEPVARIANT; then log_info "Skipping DeepVariant path"; return; fi
    if should_skip "3dv"; then log_info "Skipping Step 3-DV"; return; fi

    local OUT_GVCF="$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.g.vcf.gz"

    if [[ -f "$OUT_GVCF" ]]; then
        log_info "Skipping Step 3-DV (gVCF exists)"
        return
    fi

    log_step "Step 3-DV: DeepVariant Variant Calling"
    local start=$(start_timer)

    local IN_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUT_VCF="$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.vcf.gz"

    # Docker内で使用するパス（スペース対応）
    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running DeepVariant on $SAMPLE_ID..."

    # Note: DeepVariant does not support --low-memory option (only fq2bam does)
    eval docker run --rm --gpus all --user "$(id -u):$(id -g)" $DOCKER_ENV $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun deepvariant \
        --ref \"$REF\" \
        --in-bam \"$DOCKER_IN_BAM\" \
        --out-variants \"$DOCKER_OUT_GVCF\" \
        --gvcf \
        --tmp-dir \"$DOCKER_TMP\" \
        --num-gpus $NUM_GPUS

    # gVCFからVCFを抽出 (non-ref calls only)
    bcftools view -e 'GT="ref"' "$OUT_GVCF" 2>/dev/null | bgzip -c > "$OUT_VCF"
    tabix -f -p vcf "$OUT_VCF"

    local elapsed=$(end_timer $start)
    record_timing "3-DV" "DeepVariant calling" "$elapsed"
    log_done "Step 3-DV completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 3-GATK: GATK HaplotypeCaller パス
#===============================================================================

step_3_gatk() {
    if ! $RUN_GATK; then log_info "Skipping GATK path"; return; fi
    if should_skip "3gatk"; then log_info "Skipping Step 3-GATK"; return; fi

    local OUT_GVCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.g.vcf.gz"

    if [[ -f "$OUT_GVCF" ]]; then
        log_info "Skipping Step 3-GATK (gVCF exists)"
        return
    fi

    log_step "Step 3-GATK: GATK HaplotypeCaller Variant Calling"
    local start=$(start_timer)

    local IN_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUT_VCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.vcf.gz"

    # Docker内で使用するパス（スペース対応）
    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running GATK HaplotypeCaller on $SAMPLE_ID..."

    # Note: HaplotypeCaller does not support --low-memory option (only fq2bam does)
    eval docker run --rm --gpus all --user "$(id -u):$(id -g)" $DOCKER_ENV $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun haplotypecaller \
        --ref \"$REF\" \
        --in-bam \"$DOCKER_IN_BAM\" \
        --out-variants \"$DOCKER_OUT_GVCF\" \
        --gvcf \
        --tmp-dir \"$DOCKER_TMP\" \
        --num-gpus $NUM_GPUS

    # gVCFからVCFを抽出 (non-ref calls only)
    bcftools view -e 'GT="ref"' "$OUT_GVCF" 2>/dev/null | bgzip -c > "$OUT_VCF"
    tabix -f -p vcf "$OUT_VCF"

    local elapsed=$(end_timer $start)
    record_timing "3-GATK" "HaplotypeCaller" "$elapsed"
    log_done "Step 3-GATK completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 4-7: 下流解析 (両パス共通ロジック)
#===============================================================================

run_downstream_analysis() {
    local CALLER=$1  # "deepvariant" or "gatk"
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local INPUT_VCF="$BASE_DIR/vcf/${SAMPLE_ID}.vcf.gz"

    # 並列実行時はVEP fork数を半分に調整（CPU競合回避）
    local EFFECTIVE_VEP_FORK=$VEP_FORK
    if $PARALLEL_DOWNSTREAM && $RUN_DEEPVARIANT && $RUN_GATK; then
        EFFECTIVE_VEP_FORK=$((VEP_FORK / 2))
        [[ $EFFECTIVE_VEP_FORK -lt 2 ]] && EFFECTIVE_VEP_FORK=2
    fi

    log_step "Running downstream analysis for $CALLER path (VEP fork=$EFFECTIVE_VEP_FORK)"

    #--- Step 4: Quality Filtering (Dual-Tier) ---
    if [[ -f "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 4: Skipping (quality_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 4: Quality Filtering"
        local start=$(start_timer)

        bcftools norm --threads $BCFTOOLS_THREADS -m-both -f "$REF" "$INPUT_VCF" 2>"$BASE_DIR/vcf/bcftools_norm.log" \
            | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz"

        bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_STRICT" \
            "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz" 2>/dev/null \
            | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz"

        bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_LOOSE" \
            "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz" 2>/dev/null \
            | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"

        bcftools view --threads $BCFTOOLS_THREADS -i 'GT="het"' "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz" 2>/dev/null \
            | bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) >= $AB_MIN && FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) <= $AB_MAX" 2>/dev/null \
            | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" || true

        bcftools view --threads $BCFTOOLS_THREADS -i 'GT!="het"' "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz" 2>/dev/null \
            | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" || true

        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" 2>/dev/null || true
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" 2>/dev/null || true

        bcftools concat --threads $BCFTOOLS_THREADS -a "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" 2>/dev/null \
            | bcftools sort 2>/dev/null \
            | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"

        rm -f "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz"* "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz"* 2>/dev/null

        local elapsed=$(end_timer $start)
        record_timing "4-$CALLER" "Quality Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 5: VEP FULL ---
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" ]]; then
        log_info "[$CALLER] Step 5: Skipping (vep_full.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 5: VEP FULL Annotation"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_VEP"

        # FAST_MODEの場合は重いプラグインをスキップ
        if $FAST_MODE; then
            SKIP_SPLICEAI=true
            SKIP_DBNSFP=true
            SKIP_HGMD=true
            SKIP_G2P=true
            SKIP_DBNSFP_GENE=true
        fi

        # VEP高速化オプション構築
        local VEP_SPEED_OPTS=()
        VEP_SPEED_OPTS+=(--buffer_size "$VEP_BUFFER_SIZE")
        $VEP_NO_STATS && VEP_SPEED_OPTS+=(--no_stats)

        # VEPコマンドをbash配列で構築（特殊文字対応）
        local VEP_CMD=(
            vep
            --input_file "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
            --output_file "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf"
            --format vcf --vcf --force_overwrite
            --offline --cache --dir_cache "$VEP_CACHE"
            --fasta "$REF"
            --assembly GRCh38 --fork "$EFFECTIVE_VEP_FORK"
            "${VEP_SPEED_OPTS[@]}"
            --everything --hgvs --symbol --canonical --mane
        )

        # dbNSFP plugin
        if ! $SKIP_DBNSFP && [[ -f "$DBNSFP" ]]; then
            VEP_CMD+=(--plugin "dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS")
        fi

        # dbNSFP_gene plugin (フィールド名にスペース・括弧を含む - 配列で安全に渡す)
        if ! $SKIP_DBNSFP_GENE && [[ -f "$DBNSFP_GENE_FILE" ]]; then
            VEP_CMD+=(--plugin "dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS")
        fi

        # SpliceAI plugin
        if ! $SKIP_SPLICEAI && [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]]; then
            VEP_CMD+=(--plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL")
        fi

        # G2P plugin
        if ! $SKIP_G2P && [[ -f "$G2P_DATA" ]]; then
            VEP_CMD+=(--plugin "G2P,file=$G2P_DATA")
        fi

        # HGMD custom
        if ! $SKIP_HGMD && [[ -f "$HGMD_VCF" ]]; then
            VEP_CMD+=(--custom "$HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE")
        fi

        log_info "[$CALLER] Running VEP with ${#VEP_CMD[@]} arguments"
        "${VEP_CMD[@]}" 2>"$BASE_DIR/vep/${SAMPLE_ID}_vep_full.log" || log_warn "[$CALLER] VEP completed with warnings"

        bgzip -f -@ $BGZIP_THREADS "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf"
        tabix -f -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"

        local elapsed=$(end_timer $start)
        record_timing "5-$CALLER" "VEP FULL ($CALLER)" "$elapsed"
    fi

    # Excel変換
    mkdir -p "$BASE_DIR/excel"
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" && ! -f "$BASE_DIR/excel/${SAMPLE_ID}_vep_full.xlsx" ]]; then
        if [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
            log_info "[$CALLER] Step 5 Excel: Converting VEP output to Excel"
            python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" "$BASE_DIR/excel/${SAMPLE_ID}_vep_full.xlsx" 2>/dev/null || \
                log_warn "[$CALLER] Excel conversion failed (non-critical)"
        fi
    fi

    #--- Step 5B: VEP for GQ10 + ClinVar P/LP ---
    if $SKIP_VEP_GQ10; then
        log_info "[$CALLER] Step 5B: Skipping (SKIP_VEP_GQ10=true)"
        # ClinVar P/LP抽出をメインVEPから実行
        if [[ ! -f "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" ]]; then
            log_info "[$CALLER] Extracting ClinVar P/LP from main VEP output"
            mkdir -p "$BASE_DIR/clinvar"
            if [[ -f "/home/user/NGS/scripts/extract_clinvar_plp.py" ]]; then
                python /home/user/NGS/scripts/extract_clinvar_plp.py \
                    "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" \
                    "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf" \
                    --excel "$BASE_DIR/excel/${SAMPLE_ID}_clinvar_PLP.xlsx" 2>/dev/null && \
                bgzip -f "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf" || true
                tabix -f -p vcf "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" 2>/dev/null || true
            fi
        fi
    elif [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz" ]]; then
        log_info "[$CALLER] Step 5B: Skipping (vep_full_GQ10.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 5B: VEP for GQ10 Path"
        local start=$(start_timer)

        # VEP GQ10コマンドをbash配列で構築（特殊文字対応）
        local VEP_GQ10_CMD=(
            vep
            --input_file "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"
            --output_file "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf"
            --format vcf --vcf --force_overwrite
            --offline --cache --dir_cache "$VEP_CACHE"
            --fasta "$REF"
            --assembly GRCh38 --fork "$EFFECTIVE_VEP_FORK"
            --everything --hgvs --symbol --canonical --mane
        )

        # dbNSFP plugin
        if ! $SKIP_DBNSFP && [[ -f "$DBNSFP" ]]; then
            VEP_GQ10_CMD+=(--plugin "dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS")
        fi

        # dbNSFP_gene plugin (フィールド名にスペース・括弧を含む - 配列で安全に渡す)
        if ! $SKIP_DBNSFP_GENE && [[ -f "$DBNSFP_GENE_FILE" ]]; then
            VEP_GQ10_CMD+=(--plugin "dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS")
        fi

        # SpliceAI plugin
        if ! $SKIP_SPLICEAI && [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]]; then
            VEP_GQ10_CMD+=(--plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL")
        fi

        # G2P plugin
        if ! $SKIP_G2P && [[ -f "$G2P_DATA" ]]; then
            VEP_GQ10_CMD+=(--plugin "G2P,file=$G2P_DATA")
        fi

        # HGMD custom
        if ! $SKIP_HGMD && [[ -f "$HGMD_VCF" ]]; then
            VEP_GQ10_CMD+=(--custom "$HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE")
        fi

        log_info "[$CALLER] Running VEP GQ10 with ${#VEP_GQ10_CMD[@]} arguments"
        "${VEP_GQ10_CMD[@]}" 2>"$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.log" || log_warn "[$CALLER] VEP GQ10 completed with warnings"

        bgzip -f "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf"
        tabix -f -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz"

        local elapsed=$(end_timer $start)
        record_timing "5B-$CALLER" "VEP GQ10 ($CALLER)" "$elapsed"
    fi

    # ClinVar P/LP 抽出
    mkdir -p "$BASE_DIR/clinvar"
    if [[ ! -f "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" ]]; then
        log_info "[$CALLER] Extracting ClinVar P/LP variants"
        if [[ -f "/home/user/NGS/scripts/extract_clinvar_plp.py" ]]; then
            python /home/user/NGS/scripts/extract_clinvar_plp.py \
                "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz" \
                "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf" \
                --excel "$BASE_DIR/excel/${SAMPLE_ID}_clinvar_PLP.xlsx" 2>/dev/null && \
            bgzip -f "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf" || {
                bcftools view "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz" 2>/dev/null \
                    | grep -iE "^#|pathogenic|likely_pathogenic" \
                    | grep -viE "conflicting" \
                    | bgzip -c > "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" || true
            }
        else
            bcftools view "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz" 2>/dev/null \
                | grep -iE "^#|pathogenic|likely_pathogenic" \
                | grep -viE "conflicting" \
                | bgzip -c > "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" || true
        fi
        tabix -f -p vcf "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" 2>/dev/null || true
    fi

    #--- Step 6: AF Filter ---
    if [[ -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6: Skipping (af_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 6: AF Filtering (gnomAD<=$AF_GNOMAD_MAX, nhomalt<=$AF_NHOMALT_MAX)"
        local start=$(start_timer)

        if [[ -f "/home/user/NGS/scripts/filter_vep_by_af.py" ]]; then
            python /home/user/NGS/scripts/filter_vep_by_af.py \
                "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" \
                "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf" \
                --af-max $AF_GNOMAD_MAX \
                --nhomalt-max $AF_NHOMALT_MAX 2>/dev/null && \
            bgzip -f "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf" || {
                log_warn "[$CALLER] AF filtering failed, using unfiltered VCF"
                cp "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
            }
        else
            log_warn "[$CALLER] AF filter script not found, using unfiltered VCF"
            cp "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
        fi
        tabix -f -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"

        if [[ -f "$VCF_TO_EXCEL_SCRIPT" && ! -f "$BASE_DIR/excel/${SAMPLE_ID}_af_filtered.xlsx" ]]; then
            python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" "$BASE_DIR/excel/${SAMPLE_ID}_af_filtered.xlsx" 2>/dev/null || true
        fi

        local elapsed=$(end_timer $start)
        record_timing "6-$CALLER" "AF Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 6B: High-Damage Variant Extraction ---
    mkdir -p "$BASE_DIR/high_damage"
    if [[ -f "$BASE_DIR/high_damage/${SAMPLE_ID}_alphamissense.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6B: Skipping (high-damage files exist)"
    else
        log_info "[$CALLER] Step 6B: Extracting high-damage variants (AM>$ALPHAMISSENSE_THRESHOLD, SpliceAI>$SPLICEAI_THRESHOLD, popEVE)"
        local start=$(start_timer)

        if [[ -f "$HIGH_DAMAGE_SCRIPT" ]]; then
            python "$HIGH_DAMAGE_SCRIPT" \
                "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz" \
                "$BASE_DIR/high_damage/${SAMPLE_ID}" \
                --am-threshold $ALPHAMISSENSE_THRESHOLD \
                --spliceai-threshold $SPLICEAI_THRESHOLD \
                --popeve-threshold $POPEVE_THRESHOLD 2>/dev/null || log_warn "[$CALLER] High-damage extraction failed"

            # Compress and index
            for vcf in "$BASE_DIR/high_damage/${SAMPLE_ID}"_*.vcf; do
                [[ -f "$vcf" ]] || continue
                bgzip -f "$vcf"
                tabix -f -p vcf "${vcf}.gz"
            done

            # Convert to Excel
            if [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
                for vcf in "$BASE_DIR/high_damage/${SAMPLE_ID}"_*.vcf.gz; do
                    [[ -f "$vcf" ]] || continue
                    local vcf_basename=$(basename "$vcf" .vcf.gz)
                    local excel_out="$BASE_DIR/excel/${vcf_basename}.xlsx"
                    if [[ ! -f "$excel_out" ]]; then
                        python "$VCF_TO_EXCEL_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || true
                    fi
                done
            fi
        else
            log_warn "[$CALLER] High-damage script not found: $HIGH_DAMAGE_SCRIPT"
        fi

        local elapsed=$(end_timer $start)
        record_timing "6B-$CALLER" "High-Damage Extract ($CALLER)" "$elapsed"
    fi

    #--- Step 7: Exomiser (Singleton Mode) ---
    if [[ -n "$HPO_TERMS" ]]; then
        if [[ -f "$BASE_DIR/exomiser/${SAMPLE_ID}_exomiser.html" ]]; then
            log_info "[$CALLER] Step 7: Skipping (Exomiser output exists)"
        else
            log_info "[$CALLER] Step 7: Exomiser (Singleton Mode)"
            local start=$(start_timer)

            activate_conda "$CONDA_ENV_EXOMISER"

            # Exomiser用のVCFを作成
            # htsjdk 3.xはBGZF圧縮の大きなヘッダーを正しく読み取れないため、
            # 非圧縮VCFを使用（Exomiserは独自アノテーションを行うため、VEP前のVCFで十分）
            local EXOMISER_INPUT_VCF="$BASE_DIR/exomiser/input_for_exomiser.vcf"
            local SOURCE_VCF="$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"

            # 非圧縮VCFとして出力（htsjdk互換性のため）
            bcftools view "$SOURCE_VCF" > "$EXOMISER_INPUT_VCF" 2>/dev/null

            cat > "$BASE_DIR/exomiser/exomiser_config.yml" << EXOMISER_EOF
analysis:
  genomeAssembly: hg38
  vcf: $EXOMISER_INPUT_VCF
  proband: "$SAMPLE_ID"
  hpoIds: ["$(echo "$HPO_TERMS" | sed 's/ *, */,/g' | sed 's/,/", "/g')"]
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
    - frequencyFilter:
        maxFrequency: $EXOMISER_FREQ_MAX
    - pathogenicityFilter:
        keepNonPathogenic: true
    - inheritanceFilter: {}
    - omimPrioritiser: {}
    - hiPhivePrioritiser: {}
outputOptions:
  outputDirectory: $BASE_DIR/exomiser
  outputFileName: ${SAMPLE_ID}_exomiser
  numGenes: $EXOMISER_NUM_GENES
  outputFormats:
    - HTML
    - TSV_GENE
    - TSV_VARIANT
    - VCF
EXOMISER_EOF

            (cd "$EXOMISER_DIR" && java -Xmx16g -jar "$EXOMISER_JAR" \
                --analysis "$BASE_DIR/exomiser/exomiser_config.yml") 2>/dev/null || true

            local elapsed=$(end_timer $start)
            record_timing "7-$CALLER" "Exomiser ($CALLER)" "$elapsed"
        fi
    else
        log_info "[$CALLER] Skipping Exomiser (no HPO_TERMS provided)"
    fi

    log_done "Downstream analysis completed for $CALLER path"
}

#===============================================================================
#                    Step 8: CNVkit
#===============================================================================

step_8_cnvkit() {
    if should_skip "8"; then log_info "Skipping Step 8"; return; fi

    if [[ -f "$OUTPUT_DIR/cnvkit/segments/${SAMPLE_ID}.cns" ]]; then
        log_info "Skipping Step 8 (CNVkit output exists)"
        return
    fi

    log_step "Step 8: CNVkit (CNV Analysis)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_CNVKIT"

    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -10 | tr '\n' ' ')

    if [[ -n "$CTR_BAMS" ]]; then
        log_info "Running CNVkit with control BAMs"

        cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE_ID}.bam" \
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

        for cnr in "$OUTPUT_DIR/cnvkit/segments"/*.cnr; do
            [[ -f "$cnr" ]] || continue
            cnvkit.py scatter "$cnr" -o "$OUTPUT_DIR/cnvkit/plots/$(basename ${cnr%.cnr})_scatter.png" 2>/dev/null || true
            cnvkit.py diagram "$cnr" -o "$OUTPUT_DIR/cnvkit/plots/$(basename ${cnr%.cnr})_diagram.pdf" 2>/dev/null || true
        done
    else
        log_warn "No control BAMs found, running CNVkit with flat reference"
        cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE_ID}.bam" \
            --fasta "$REF" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --method wgs \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"
    fi

    # Convert CNVkit VCF to Excel
    mkdir -p "$OUTPUT_DIR/cnvkit/excel"
    local CNVKIT_EXCEL_SCRIPT="/home/user/NGS/scripts/cnvkit_vcf_to_excel.py"
    if [[ -f "$CNVKIT_EXCEL_SCRIPT" ]]; then
        for vcf in "$OUTPUT_DIR/cnvkit/vcf"/*.vcf; do
            [[ -f "$vcf" ]] || continue
            local vcf_basename=$(basename "$vcf" .vcf)
            local excel_out="$OUTPUT_DIR/cnvkit/excel/${vcf_basename}.xlsx"
            if [[ ! -f "$excel_out" ]]; then
                log_info "Converting CNVkit VCF to Excel: $(basename $vcf)"
                python "$CNVKIT_EXCEL_SCRIPT" "$vcf" "$excel_out" 2>/dev/null || \
                    log_warn "CNVkit Excel conversion failed for $(basename $vcf)"
            fi
        done
    fi

    local elapsed=$(end_timer $start)
    record_timing "8" "CNVkit" "$elapsed"
    log_done "Step 8 completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 9: MultiQC
#===============================================================================

step_9_multiqc() {
    if should_skip "9"; then log_info "Skipping Step 9"; return; fi

    log_step "Step 9: MultiQC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    multiqc "$OUTPUT_DIR" \
        -o "$OUTPUT_DIR/multiqc" \
        -n "${SAMPLE_ID}_multiqc_report" \
        --force 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "9" "MultiQC" "$elapsed"
    log_done "Step 9 completed in $(format_time $elapsed)"
}

#===============================================================================
#                           メイン実行
#===============================================================================

main() {
    # Step 1: QC
    step_1a_fastqc_raw
    step_1b_fastp
    step_1c_fastqc_clean

    # Step 2: BAM作成
    step_2_alignment

    # Step 3: バリアントコール
    if $RUN_DEEPVARIANT; then
        step_3_deepvariant
    fi

    # GPU memory cleanup between DeepVariant and GATK
    if $RUN_DEEPVARIANT && $RUN_GATK; then
        cleanup_gpu_memory "before GATK"
    fi

    if $RUN_GATK; then
        step_3_gatk
    fi

    # Step 4-7: 下流解析 (両パス)
    if $PARALLEL_DOWNSTREAM && $RUN_DEEPVARIANT && $RUN_GATK; then
        log_info "Running downstream analysis in parallel mode"

        # 並列実行（バックグラウンド）
        run_downstream_analysis "deepvariant" &
        local DV_PID=$!

        run_downstream_analysis "gatk" &
        local GATK_PID=$!

        # 両方の完了を待機
        log_info "Waiting for parallel downstream analysis to complete..."
        wait $DV_PID
        local DV_STATUS=$?
        wait $GATK_PID
        local GATK_STATUS=$?

        if [[ $DV_STATUS -ne 0 ]]; then
            log_warn "DeepVariant downstream analysis failed with status $DV_STATUS"
        fi
        if [[ $GATK_STATUS -ne 0 ]]; then
            log_warn "GATK downstream analysis failed with status $GATK_STATUS"
        fi
    else
        # 順次実行
        if $RUN_DEEPVARIANT; then
            run_downstream_analysis "deepvariant"
        fi

        if $RUN_GATK; then
            run_downstream_analysis "gatk"
        fi
    fi

    # Step 8: CNVkit
    step_8_cnvkit

    # Step 9-12: 高度解析モジュール (gCNV, ExpansionHunter, Mosaic, mtDNA)
    if [[ -f "$ADVANCED_MODULES" ]]; then
        # Export SAMPLE_BAM for advanced analysis modules
        export SAMPLE_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
        export SAMPLE_ID
        export OUTPUT_DIR
        export REF

        if $RUN_DEEPVARIANT; then
            run_advanced_analysis "deepvariant"
        fi
        if $RUN_GATK; then
            run_advanced_analysis "gatk"
        fi
    fi

    # Step 13: MultiQC
    step_9_multiqc

    # サマリー出力
    echo ""
    echo "==============================================================================="
    echo " Pipeline Completed!"
    echo "==============================================================================="
    echo "Sample: $SAMPLE_ID"
    echo "Output directory: $OUTPUT_DIR_ORIGINAL"
    echo ""
    echo "Results:"
    if $RUN_DEEPVARIANT; then
        echo "  DeepVariant: $OUTPUT_DIR_ORIGINAL/deepvariant/"
        local DV_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null || echo "N/A")
        echo "    - Variants: $DV_COUNT"
    fi
    if $RUN_GATK; then
        echo "  GATK:        $OUTPUT_DIR_ORIGINAL/gatk/"
        local GATK_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null || echo "N/A")
        echo "    - Variants: $GATK_COUNT"
    fi
    echo "  CNVkit:      $OUTPUT_DIR_ORIGINAL/cnvkit/"
    echo "  MultiQC:     $OUTPUT_DIR_ORIGINAL/multiqc/"

    # 高度解析モジュールの結果
    if [[ -f "$ADVANCED_MODULES" ]]; then
        echo ""
        echo "Advanced Analysis:"
        if $RUN_GATK_GCNV; then
            echo "  gCNV:            $OUTPUT_DIR_ORIGINAL/*/gcnv/"
        fi
        if $RUN_EXPANSION_HUNTER; then
            echo "  ExpansionHunter: $OUTPUT_DIR_ORIGINAL/*/expansion_hunter/"
        fi
        if $RUN_MOSAIC; then
            echo "  Mosaic:          $OUTPUT_DIR_ORIGINAL/*/mosaic/"
        fi
        if $RUN_MTDNA; then
            echo "  mtDNA:           $OUTPUT_DIR_ORIGINAL/*/mtdna/"
        fi
    fi
    echo ""
    echo "Timing summary:"
    cat "$TIMING_FILE"
    echo ""
    echo "Finished: $(date)"
    echo "==============================================================================="
}

# 実行
main
