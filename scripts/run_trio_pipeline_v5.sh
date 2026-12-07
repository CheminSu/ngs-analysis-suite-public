#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline v5: Dual Variant Caller (DeepVariant + GATK)
#
# Version: 5.3 (GPUメモリ最適化 + スペース対応 + 文字サニタイズ)
#
# Usage: ./run_trio_pipeline_v5.sh <config_file>
#
# Features:
#   - DeepVariant と GATK HaplotypeCaller の両方でバリアントコール
#   - パスにスペースが含まれる場合の自動対応
#   - 共通BAMから分岐し、下流解析は両パスで同一処理
#   - RNU4-2等の非コードRNA変異検出改善
#   - 既存出力ファイルをスキップして再開可能
#   - Excel出力対応
#
# Structure:
#   Step 1: QC (共通)
#   Step 2: Parabricks fq2bam → 共通BAM作成
#   Step 3-DV: DeepVariant パス
#   Step 3-GATK: GATK HaplotypeCaller パス
#   Step 4-11: 両パスで同じ下流解析
#
#===============================================================================

set -e
set -o pipefail

#===============================================================================
#                           設定セクション (CONFIG)
#===============================================================================

#--- パイプライン制御 ---
# SKIP_STEPS: スキップするステップをカンマ区切りで指定
# 例: "1a,1b,1c" = QCスキップ, "1a,1b,1c,2" = QC+アライメントスキップ
# 利用可能なステップ: 1a, 1b, 1c, 2, 3dv, 4dv, 3gatk, 4gatk, 10, 11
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
SKIP_CADD=false                  # true: CADDのみスキップ

#--- リソース設定 (自動最適化) ---
TOTAL_RAM_GB=$(free -g | awk '/^Mem:/ {print $2}')
AVAILABLE_CPUS=$(nproc)

# VEP並列数を自動設定 (RAM: 32GB→2, 64GB→4, 128GB+→8)
if [[ -z "${VEP_FORK:-}" ]]; then
    if [[ $TOTAL_RAM_GB -ge 128 ]]; then
        VEP_FORK=8
    elif [[ $TOTAL_RAM_GB -ge 64 ]]; then
        VEP_FORK=4
    else
        VEP_FORK=2
    fi
fi

FASTQC_THREADS=${FASTQC_THREADS:-8}
FASTP_THREADS=${FASTP_THREADS:-8}
CNVKIT_THREADS=${CNVKIT_THREADS:-4}
NUM_GPUS=${NUM_GPUS:-1}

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
CADD_SNV="/data/extradrive2/NGS/reference/CADD/whole_genome_SNVs.tsv.gz"
CADD_INDEL="/data/extradrive2/NGS/reference/CADD/gnomad.genomes.r4.0.indel.tsv.gz"
VEP_CACHE="$HOME/.vep"

#--- ツールパス ---
EXOMISER_DIR="/home/user/tools/exomiser/exomiser-cli-14.0.2"
EXOMISER_JAR="exomiser-cli-14.0.2.jar"
SLIVAR_GNOMAD="/home/user/NGS/work/slivar/gnomad.hg38.genomes.v3.zip"
SLIVAR_JS="/home/user/NGS/work/slivar/slivar-functions.js"
CTR_BAM_DIR="/data/extradrive2/NGS/ctr/bam"
CTR_BAM_PATTERN="Macro_t2m_*.bqsr.bam"

#--- Excel出力スクリプト ---
VCF_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/vcf_to_excel.py"
SLIVAR_TO_EXCEL_SCRIPT="/home/user/NGS/scripts/slivar_to_excel.py"

#--- Docker設定 ---
PB_VERSION="4.6.0-1"
PB_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}"
GLNEXUS_IMAGE="quay.io/biocontainers/glnexus:1.4.1--h671cb6e_1"
# DOCKER_MOUNT_PATHSは後でsetup_docker_mounts()で動的に設定
DOCKER_MOUNT_PATHS_BASE="-v /home/user:/home/user -v /data:/data -v /tmp:/tmp"
DOCKER_MOUNT_PATHS=""
DOCKER_ENV="-e TMPDIR=/tmp"

#--- Conda環境名 ---
CONDA_ENV_QC="wes"
CONDA_ENV_VEP="vep115"
CONDA_ENV_EXOMISER="exomiser"
CONDA_ENV_CNVKIT="CNVkit_env"
CONDA_ENV_SLIVAR="slivar_env"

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

    # すべてのプリセットで遺伝子アノテーションを有効化
    SKIP_DBNSFP_GENE=false
}

# プリセットに基づいてフィールドを読み込み
load_preset_fields "$VEP_ANNOTATION_PRESET"

#--- G2P データファイル ---
# G2Pプラグインは非圧縮CSVを期待、カラム名は gene_symbol（アンダースコア）
G2P_DATA="/home/user/.vep/G2P/G2P_Panels_All_fixed.csv"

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

# 軽量なGPUメモリクリーンアップ（サンプル間用）
cleanup_gpu_memory_light() {
    log_info "Light GPU memory cleanup..."
    sync
    sleep 5
    local mem=$(get_gpu_memory_used)
    log_info "GPU memory: ${mem}MB"
}

should_skip() {
    local step=$1
    # RESUME_FROM対応: ステップ番号を正規化して数値比較
    if [[ -n "$RESUME_FROM" ]]; then
        # ステップIDから数値部分を抽出 (例: "3dv" -> 3, "4gatk" -> 4, "10" -> 10)
        local step_num="${step%%[a-zA-Z]*}"
        local resume_num="${RESUME_FROM%%[a-zA-Z]*}"
        # 数値比較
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
        log_warn "Sample ID contains invalid characters: '$input' -> '$output'" >&2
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
    echo "  PROBAND_ID   <proband_id>    <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  FATHER_ID    <father_id>     <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  MOTHER_ID    <mother_id>     <R1.fastq.gz>    <R2.fastq.gz>"
    echo "  OUTPUT_DIR   <output_directory>"
    echo "  PED_FILE     <path_to_ped_file>"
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
        PROBAND_ID) PROBAND_ID="$val1"; PROBAND_R1="$val2"; PROBAND_R2="$val3" ;;
        FATHER_ID)  FATHER_ID="$val1";  FATHER_R1="$val2";  FATHER_R2="$val3" ;;
        MOTHER_ID)  MOTHER_ID="$val1";  MOTHER_R1="$val2";  MOTHER_R2="$val3" ;;
        OUTPUT_DIR) OUTPUT_DIR_ORIGINAL="$val1" ;;
        PED_FILE)   PED_FILE="$val1" ;;
        HPO_TERMS)  HPO_TERMS="$val1" ;;
    esac
done < "$CONFIG_FILE"

# 入力検証
if [[ -z "$PROBAND_ID" || -z "$FATHER_ID" || -z "$MOTHER_ID" ]]; then
    log_error "PROBAND_ID, FATHER_ID, and MOTHER_ID are required in config file"
    exit 1
fi

# サンプルID重複チェック（重要！GLnexusエラー防止）
if [[ "$PROBAND_ID" == "$FATHER_ID" ]]; then
    log_error "PROBAND_ID and FATHER_ID are identical ('$PROBAND_ID'). Please check config file."
    log_error "Each sample must have a unique ID."
    exit 1
fi
if [[ "$PROBAND_ID" == "$MOTHER_ID" ]]; then
    log_error "PROBAND_ID and MOTHER_ID are identical ('$PROBAND_ID'). Please check config file."
    log_error "Each sample must have a unique ID."
    exit 1
fi
if [[ "$FATHER_ID" == "$MOTHER_ID" ]]; then
    log_error "FATHER_ID and MOTHER_ID are identical ('$FATHER_ID'). Please check config file."
    log_error "Each sample must have a unique ID."
    exit 1
fi
log_info "Sample ID validation passed: PROBAND=$PROBAND_ID, FATHER=$FATHER_ID, MOTHER=$MOTHER_ID"

# Sample IDをサニタイズ（全角文字の半角変換、特殊文字除去）
PROBAND_ID=$(sanitize_sample_id "$PROBAND_ID")
FATHER_ID=$(sanitize_sample_id "$FATHER_ID")
MOTHER_ID=$(sanitize_sample_id "$MOTHER_ID")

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

# DeepVariant パス用ディレクトリ
mkdir -p "$OUTPUT_DIR"/deepvariant/{gvcf,merged,vep,clinvar,exomiser,slivar,excel}

# GATK パス用ディレクトリ
mkdir -p "$OUTPUT_DIR"/gatk/{gvcf,merged,vep,clinvar,exomiser,slivar,excel}

# 共通ディレクトリ
mkdir -p "$OUTPUT_DIR"/{cnvkit/{segments,calls,vcf,plots},multiqc}

TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"
echo -e "Step\tDescription\tTime" > "$TIMING_FILE"

#===============================================================================
#                           パイプライン開始
#===============================================================================

echo "==============================================================================="
echo " Trio Analysis Pipeline v5.3 (Dual Variant Caller)"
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
echo "VEP Fork: $VEP_FORK"
echo "Started: $(date)"
echo "==============================================================================="

#===============================================================================
#                    Step 1: QC (共通)
#===============================================================================

#--- Step 1a: FastQC (raw) ---
step_1a_fastqc_raw() {
    if should_skip "1a"; then log_info "Skipping Step 1a"; return; fi
    log_step "Step 1a: FastQC on raw FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t $FASTQC_THREADS \
        "$PROBAND_R1" "$PROBAND_R2" \
        "$FATHER_R1" "$FATHER_R2" \
        "$MOTHER_R1" "$MOTHER_R2" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1a" "FastQC (raw)" "$elapsed"
    log_done "Step 1a completed in $(format_time $elapsed)"
}

#--- Step 1b: fastp ---
step_1b_fastp() {
    if should_skip "1b"; then log_info "Skipping Step 1b"; return; fi
    log_step "Step 1b: fastp QC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    local MAX_RETRIES=3

    for SAMPLE in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        case "$SAMPLE" in
            "$PROBAND_ID") R1="$PROBAND_R1"; R2="$PROBAND_R2" ;;
            "$FATHER_ID")  R1="$FATHER_R1";  R2="$FATHER_R2" ;;
            "$MOTHER_ID")  R1="$MOTHER_R1";  R2="$MOTHER_R2" ;;
        esac

        local OUT_R1="$OUTPUT_DIR/fastp/${SAMPLE}_clean_R1.fastq.gz"
        local OUT_R2="$OUTPUT_DIR/fastp/${SAMPLE}_clean_R2.fastq.gz"
        local retry_count=0
        local fastp_success=false

        while [ $retry_count -lt $MAX_RETRIES ] && [ "$fastp_success" = "false" ]; do
            retry_count=$((retry_count + 1))
            log_info "Processing $SAMPLE... (attempt $retry_count/$MAX_RETRIES)"

            # 既存の出力ファイルを削除（破損ファイル対策）
            rm -f "$OUT_R1" "$OUT_R2"

            fastp -i "$R1" -I "$R2" \
                -o "$OUT_R1" \
                -O "$OUT_R2" \
                -h "$OUTPUT_DIR/fastp/${SAMPLE}_fastp.html" \
                -j "$OUTPUT_DIR/fastp/${SAMPLE}_fastp.json" \
                --qualified_quality_phred 20 \
                --unqualified_percent_limit 40 \
                --length_required 50 \
                --thread $FASTP_THREADS

            # gzip整合性チェック
            log_info "Verifying gzip integrity for $SAMPLE..."
            local gzip_error=false

            if ! gzip -t "$OUT_R1" 2>/dev/null; then
                log_warn "gzip integrity check failed for ${SAMPLE}_clean_R1.fastq.gz"
                gzip_error=true
            fi

            if ! gzip -t "$OUT_R2" 2>/dev/null; then
                log_warn "gzip integrity check failed for ${SAMPLE}_clean_R2.fastq.gz"
                gzip_error=true
            fi

            if [ "$gzip_error" = "false" ]; then
                fastp_success=true
                log_info "gzip integrity verified for $SAMPLE"
            else
                log_warn "fastp output corrupted for $SAMPLE, will retry..."
                sleep 2
            fi
        done

        if [ "$fastp_success" = "false" ]; then
            log_error "fastp failed for $SAMPLE after $MAX_RETRIES attempts (gzip integrity check failed)"
            exit 1
        fi
    done

    local elapsed=$(end_timer $start)
    record_timing "1b" "fastp" "$elapsed"
    log_done "Step 1b completed in $(format_time $elapsed)"
}

#--- Step 1c: FastQC (clean) ---
step_1c_fastqc_clean() {
    if should_skip "1c"; then log_info "Skipping Step 1c"; return; fi
    log_step "Step 1c: FastQC on cleaned FASTQ"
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

    # Docker内で使用するパス（スペース対応）
    local DOCKER_FQ1="$DOCKER_SAFE_OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
    local DOCKER_FQ2="$DOCKER_SAFE_OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"
    local DOCKER_OUT_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}.bam"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Aligning $ID with fq2bam..."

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
            --in-fq \"$DOCKER_FQ1\" \"$DOCKER_FQ2\" \"@RG\\tID:${ID}\\tSM:${ID}\\tPL:ILLUMINA\\tPU:${ID}.1\\tLB:${ID}\" \
            --out-bam \"$DOCKER_OUT_BAM\" \
            --bwa-options \"-M -T 30\" \
            --tmp-dir \"$DOCKER_TMP\" \
            --num-gpus $NUM_GPUS \
            $GPU_OPTS; then
            FQ2BAM_SUCCESS=true
        else
            RETRY_COUNT=$((RETRY_COUNT + 1))
            if [[ $RETRY_COUNT -lt $MAX_RETRIES ]]; then
                log_warn "fq2bam failed for $ID (attempt $RETRY_COUNT), retrying with more memory optimization..."
                GPU_OPTS="--low-memory --bwa-nstreams 1"
                sleep 5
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
    _run_fq2bam "$FATHER_ID"
    _run_fq2bam "$MOTHER_ID"

    # BAM QC
    for ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        samtools flagstat "$OUTPUT_DIR/bam/${ID}.bam" > "$OUTPUT_DIR/qc/bam/${ID}_flagstat.txt"
        samtools stats "$OUTPUT_DIR/bam/${ID}.bam" > "$OUTPUT_DIR/qc/bam/${ID}_stats.txt"
        samtools idxstats "$OUTPUT_DIR/bam/${ID}.bam" > "$OUTPUT_DIR/qc/bam/${ID}_idxstats.txt"
    done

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
    local OUT_VCF="$OUTPUT_DIR/deepvariant/gvcf/${ID}.vcf.gz"

    # Docker内で使用するパス（スペース対応）
    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/gvcf/${ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running DeepVariant on $ID..."

    # Note: DeepVariant does not support --low-memory option (only fq2bam does)
    eval docker run --rm --gpus all --user "$(id -u):$(id -g)" $DOCKER_ENV $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun deepvariant \
        --ref \"$REF\" \
        --in-bam \"$DOCKER_IN_BAM\" \
        --out-variants \"$DOCKER_OUT_GVCF\" \
        --gvcf \
        --tmp-dir \"$DOCKER_TMP\" \
        --num-gpus $NUM_GPUS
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

    # gVCFファイル存在確認
    local GVCF_PROBAND="$OUTPUT_DIR/deepvariant/gvcf/${PROBAND_ID}.g.vcf.gz"
    local GVCF_FATHER="$OUTPUT_DIR/deepvariant/gvcf/${FATHER_ID}.g.vcf.gz"
    local GVCF_MOTHER="$OUTPUT_DIR/deepvariant/gvcf/${MOTHER_ID}.g.vcf.gz"

    for gvcf in "$GVCF_PROBAND" "$GVCF_FATHER" "$GVCF_MOTHER"; do
        if [[ ! -f "$gvcf" ]]; then
            log_error "gVCF file not found: $gvcf"
            exit 1
        fi
    done

    # gVCFファイル重複チェック（同一ファイルを指していないか確認）
    local GVCF_PROBAND_REAL=$(readlink -f "$GVCF_PROBAND")
    local GVCF_FATHER_REAL=$(readlink -f "$GVCF_FATHER")
    local GVCF_MOTHER_REAL=$(readlink -f "$GVCF_MOTHER")

    if [[ "$GVCF_PROBAND_REAL" == "$GVCF_FATHER_REAL" ]] || \
       [[ "$GVCF_PROBAND_REAL" == "$GVCF_MOTHER_REAL" ]] || \
       [[ "$GVCF_FATHER_REAL" == "$GVCF_MOTHER_REAL" ]]; then
        log_error "Duplicate gVCF files detected! Sample IDs may be misconfigured."
        log_error "  PROBAND: $GVCF_PROBAND"
        log_error "  FATHER:  $GVCF_FATHER"
        log_error "  MOTHER:  $GVCF_MOTHER"
        exit 1
    fi

    local SCRATCH_DIR="$OUTPUT_DIR/deepvariant/merged/glnexus_tmp"
    # GLnexus DBを確実にクリーンアップ（前回の実行残骸を削除）
    log_info "Cleaning up previous GLnexus database..."
    rm -rf "$SCRATCH_DIR" 2>/dev/null || true
    sync  # ファイルシステム同期
    sleep 1
    mkdir -p "$SCRATCH_DIR"

    # Docker内で使用するパス（スペース対応）
    local DOCKER_SCRATCH_DIR="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/merged/glnexus_tmp"
    local DOCKER_GVCF_DIR="$DOCKER_SAFE_OUTPUT_DIR/deepvariant/gvcf"

    log_info "Running GLnexus with: PROBAND=$PROBAND_ID, FATHER=$FATHER_ID, MOTHER=$MOTHER_ID"

    eval docker run --rm --user "$(id -u):$(id -g)" $DOCKER_MOUNT_PATHS \
        $GLNEXUS_IMAGE /usr/local/bin/glnexus_cli \
        --config DeepVariantWGS \
        --dir \"$DOCKER_SCRATCH_DIR/glnexus_db\" \
        \"$DOCKER_GVCF_DIR/${PROBAND_ID}.g.vcf.gz\" \
        \"$DOCKER_GVCF_DIR/${FATHER_ID}.g.vcf.gz\" \
        \"$DOCKER_GVCF_DIR/${MOTHER_ID}.g.vcf.gz\" \
        | bcftools view - | bgzip -c > "$OUTPUT_DIR/deepvariant/merged/trio_merged.vcf.gz"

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

    # Docker内で使用するパス（スペース対応）
    local DOCKER_IN_BAM="$DOCKER_SAFE_OUTPUT_DIR/bam/${ID}.bam"
    local DOCKER_OUT_GVCF="$DOCKER_SAFE_OUTPUT_DIR/gatk/gvcf/${ID}.g.vcf.gz"
    local DOCKER_TMP="$DOCKER_SAFE_OUTPUT_DIR/tmp"

    log_info "Running GATK HaplotypeCaller on $ID..."

    # Note: HaplotypeCaller does not support --low-memory option (only fq2bam does)
    eval docker run --rm --gpus all --user "$(id -u):$(id -g)" $DOCKER_ENV $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun haplotypecaller \
        --ref \"$REF\" \
        --in-bam \"$DOCKER_IN_BAM\" \
        --out-variants \"$DOCKER_OUT_GVCF\" \
        --gvcf \
        --tmp-dir \"$DOCKER_TMP\" \
        --num-gpus $NUM_GPUS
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

    # gVCFファイル存在確認
    local GVCF_PROBAND="$OUTPUT_DIR/gatk/gvcf/${PROBAND_ID}.g.vcf.gz"
    local GVCF_FATHER="$OUTPUT_DIR/gatk/gvcf/${FATHER_ID}.g.vcf.gz"
    local GVCF_MOTHER="$OUTPUT_DIR/gatk/gvcf/${MOTHER_ID}.g.vcf.gz"

    for gvcf in "$GVCF_PROBAND" "$GVCF_FATHER" "$GVCF_MOTHER"; do
        if [[ ! -f "$gvcf" ]]; then
            log_error "gVCF file not found: $gvcf"
            exit 1
        fi
    done

    # gVCFファイル重複チェック（同一ファイルを指していないか確認）
    local GVCF_PROBAND_REAL=$(readlink -f "$GVCF_PROBAND")
    local GVCF_FATHER_REAL=$(readlink -f "$GVCF_FATHER")
    local GVCF_MOTHER_REAL=$(readlink -f "$GVCF_MOTHER")

    if [[ "$GVCF_PROBAND_REAL" == "$GVCF_FATHER_REAL" ]] || \
       [[ "$GVCF_PROBAND_REAL" == "$GVCF_MOTHER_REAL" ]] || \
       [[ "$GVCF_FATHER_REAL" == "$GVCF_MOTHER_REAL" ]]; then
        log_error "Duplicate gVCF files detected! Sample IDs may be misconfigured."
        log_error "  PROBAND: $GVCF_PROBAND"
        log_error "  FATHER:  $GVCF_FATHER"
        log_error "  MOTHER:  $GVCF_MOTHER"
        exit 1
    fi

    local SCRATCH_DIR="$OUTPUT_DIR/gatk/merged/glnexus_tmp"
    # GLnexus DBを確実にクリーンアップ（前回の実行残骸を削除）
    log_info "Cleaning up previous GLnexus database..."
    rm -rf "$SCRATCH_DIR" 2>/dev/null || true
    sync  # ファイルシステム同期
    sleep 1
    mkdir -p "$SCRATCH_DIR"

    # Docker内で使用するパス（スペース対応）
    local DOCKER_SCRATCH_DIR="$DOCKER_SAFE_OUTPUT_DIR/gatk/merged/glnexus_tmp"
    local DOCKER_GVCF_DIR="$DOCKER_SAFE_OUTPUT_DIR/gatk/gvcf"

    log_info "Running GLnexus with: PROBAND=$PROBAND_ID, FATHER=$FATHER_ID, MOTHER=$MOTHER_ID"

    # GLnexus with gatk config for GATK HaplotypeCaller gVCFs
    eval docker run --rm --user "$(id -u):$(id -g)" $DOCKER_MOUNT_PATHS \
        $GLNEXUS_IMAGE /usr/local/bin/glnexus_cli \
        --config gatk \
        --dir \"$DOCKER_SCRATCH_DIR/glnexus_db\" \
        \"$DOCKER_GVCF_DIR/${PROBAND_ID}.g.vcf.gz\" \
        \"$DOCKER_GVCF_DIR/${FATHER_ID}.g.vcf.gz\" \
        \"$DOCKER_GVCF_DIR/${MOTHER_ID}.g.vcf.gz\" \
        | bcftools view - | bgzip -c > "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz"

    tabix -f -p vcf "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz"

    local elapsed=$(end_timer $start)
    record_timing "4-GATK" "GLnexus (GATK)" "$elapsed"
    log_done "Step 4-GATK completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 5-10: 下流解析 (両パス共通ロジック)
#===============================================================================

# 汎用下流解析関数
run_downstream_analysis() {
    local CALLER=$1  # "deepvariant" or "gatk"
    local BASE_DIR="$OUTPUT_DIR/$CALLER"

    log_step "Running downstream analysis for $CALLER path"

    #--- Step 5: Quality Filtering (Dual-Tier) ---
    if [[ -f "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 5: Skipping (trio_quality_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 5: Quality Filtering"
        local start=$(start_timer)

        # Normalize (警告メッセージをログに出力、標準出力のみパイプ)
        bcftools norm -m-both -f "$REF" "$BASE_DIR/merged/trio_merged.vcf.gz" 2>"$BASE_DIR/merged/bcftools_norm.log" \
            | bgzip -c > "$BASE_DIR/merged/trio_normalized.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_normalized.vcf.gz"

        # GQ20 パス (Strict)
        bcftools filter -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_STRICT" \
            "$BASE_DIR/merged/trio_normalized.vcf.gz" 2>/dev/null \
            | bgzip -c > "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz"

        # GQ10 パス (Loose)
        bcftools filter -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_LOOSE" \
            "$BASE_DIR/merged/trio_normalized.vcf.gz" 2>/dev/null \
            | bgzip -c > "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"

        # Allele balance filter (GQ20のみ)
        bcftools view -i 'GT="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>/dev/null \
            | bcftools filter -i "FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) >= $AB_MIN && FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) <= $AB_MAX" 2>/dev/null \
            | bgzip -c > "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" || true

        bcftools view -i 'GT!="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>/dev/null \
            | bgzip -c > "$BASE_DIR/merged/trio_nonhet.vcf.gz" || true

        # Index intermediate files for bcftools concat -a
        tabix -f -p vcf "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" 2>/dev/null || true
        tabix -f -p vcf "$BASE_DIR/merged/trio_nonhet.vcf.gz" 2>/dev/null || true

        bcftools concat -a "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" "$BASE_DIR/merged/trio_nonhet.vcf.gz" 2>/dev/null \
            | bcftools sort 2>/dev/null \
            | bgzip -c > "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"
        tabix -f -p vcf "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"

        rm -f "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz"* "$BASE_DIR/merged/trio_nonhet.vcf.gz"* 2>/dev/null

        local elapsed=$(end_timer $start)
        record_timing "5-$CALLER" "Quality Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 6: VEP FULL ---
    if [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6: Skipping (trio_vep_full.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 6: VEP FULL Annotation"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_VEP"

        # VEPコマンドをbash配列で構築（スペース・括弧を含むフィールド名に対応）
        local VEP_TRIO_CMD=(
            vep
            --input_file "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"
            --output_file "$BASE_DIR/vep/trio_vep_full.vcf"
            --format vcf --vcf --force_overwrite
            --offline --cache --dir_cache "$VEP_CACHE"
            --fasta "$REF"
            --assembly GRCh38 --fork "$VEP_FORK"
            --everything --hgvs --symbol --canonical --mane
        )

        # dbNSFP plugin（バリアントレベル）
        if [[ -f "$DBNSFP" ]]; then
            VEP_TRIO_CMD+=(--plugin "dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS")
        fi

        # dbNSFP_gene plugin（遺伝子レベル - スペース含むフィールド対応）
        if [[ -f "$DBNSFP_GENE_FILE" ]] && [[ "${SKIP_DBNSFP_GENE:-false}" != "true" ]]; then
            VEP_TRIO_CMD+=(--plugin "dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS")
        fi

        # SpliceAI plugin
        if [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]]; then
            VEP_TRIO_CMD+=(--plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL")
        fi

        # G2P plugin
        if [[ -f "$G2P_DATA" ]]; then
            VEP_TRIO_CMD+=(--plugin "G2P,file=$G2P_DATA")
        else
            log_warn "G2P data file not found: $G2P_DATA (skipping G2P annotation)"
        fi

        # HGMD custom annotation
        if [[ -f "$HGMD_VCF" ]]; then
            VEP_TRIO_CMD+=(--custom "$HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE")
        fi

        log_info "[$CALLER] Running VEP with ${#VEP_TRIO_CMD[@]} arguments"
        "${VEP_TRIO_CMD[@]}" 2>"$BASE_DIR/vep/trio_vep_full.log" || log_warn "[$CALLER] VEP completed with warnings"

        bgzip -f "$BASE_DIR/vep/trio_vep_full.vcf"
        tabix -f -p vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz"

        local elapsed=$(end_timer $start)
        record_timing "6-$CALLER" "VEP FULL ($CALLER)" "$elapsed"
    fi

    #--- Step 6 Excel: VEP結果をExcelへ変換 ---
    mkdir -p "$BASE_DIR/excel"
    if [[ -f "$BASE_DIR/vep/trio_vep_full.vcf.gz" && ! -f "$BASE_DIR/excel/trio_vep_full.xlsx" ]]; then
        log_info "[$CALLER] Step 6 Excel: Converting VEP output to Excel"
        python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/trio_vep_full.vcf.gz" "$BASE_DIR/excel/trio_vep_full.xlsx" 2>/dev/null || \
            log_warn "[$CALLER] Excel conversion failed (non-critical)"
    fi

    #--- Step 6B: VEP for GQ10 + ClinVar P/LP ---
    if [[ -f "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" ]]; then
        log_info "[$CALLER] Step 6B: Skipping (trio_vep_full_GQ10.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 6B: VEP for GQ10 Path"
        local start=$(start_timer)

        # VEP GQ10コマンドをbash配列で構築（スペース・括弧を含むフィールド名に対応）
        local VEP_GQ10_CMD=(
            vep
            --input_file "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"
            --output_file "$BASE_DIR/vep/trio_vep_full_GQ10.vcf"
            --format vcf --vcf --force_overwrite
            --offline --cache --dir_cache "$VEP_CACHE"
            --fasta "$REF"
            --assembly GRCh38 --fork "$VEP_FORK"
            --everything --hgvs --symbol --canonical --mane
        )

        # dbNSFP plugin（バリアントレベル）
        if [[ -f "$DBNSFP" ]]; then
            VEP_GQ10_CMD+=(--plugin "dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS")
        fi

        # dbNSFP_gene plugin（遺伝子レベル - スペース含むフィールド対応）
        if [[ -f "$DBNSFP_GENE_FILE" ]] && [[ "${SKIP_DBNSFP_GENE:-false}" != "true" ]]; then
            VEP_GQ10_CMD+=(--plugin "dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS")
        fi

        # SpliceAI plugin
        if [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]]; then
            VEP_GQ10_CMD+=(--plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL")
        fi

        # G2P plugin
        if [[ -f "$G2P_DATA" ]]; then
            VEP_GQ10_CMD+=(--plugin "G2P,file=$G2P_DATA")
        fi

        # HGMD custom annotation
        if [[ -f "$HGMD_VCF" ]]; then
            VEP_GQ10_CMD+=(--custom "$HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE")
        fi

        log_info "[$CALLER] Running VEP GQ10 with ${#VEP_GQ10_CMD[@]} arguments"
        "${VEP_GQ10_CMD[@]}" 2>"$BASE_DIR/vep/trio_vep_full_GQ10.log" || log_warn "[$CALLER] VEP GQ10 completed with warnings"

        bgzip -f "$BASE_DIR/vep/trio_vep_full_GQ10.vcf"
        tabix -f -p vcf "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz"

        local elapsed=$(end_timer $start)
        record_timing "6B-$CALLER" "VEP GQ10 ($CALLER)" "$elapsed"
    fi

    # ClinVar P/LP 抽出 (improved parsing + Excel output)
    mkdir -p "$BASE_DIR/clinvar"
    if [[ ! -f "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" ]]; then
        log_info "[$CALLER] Extracting ClinVar P/LP variants"
        # Python script outputs uncompressed VCF, then bgzip for proper BGZF format
        python /home/user/NGS/scripts/extract_clinvar_plp.py \
            "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" \
            "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf" \
            --excel "$BASE_DIR/excel/trio_clinvar_PLP.xlsx" 2>/dev/null && \
        bgzip -f "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf" || {
            # Fallback to grep-based extraction
            bcftools view "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" 2>/dev/null \
                | grep -iE "^#|pathogenic|likely_pathogenic" \
                | grep -viE "conflicting" \
                | bgzip -c > "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" || true
        }
        tabix -f -p vcf "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" 2>/dev/null || true
    fi

    #--- Step 7: AF Filter ---
    if [[ -f "$BASE_DIR/vep/trio_af_filtered.vcf.gz" ]]; then
        log_info "[$CALLER] Step 7: Skipping (trio_af_filtered.vcf.gz exists)"
    else
        log_info "[$CALLER] Step 7: AF Filtering (gnomAD<=$AF_GNOMAD_MAX, nhomalt<=$AF_NHOMALT_MAX)"
        local start=$(start_timer)

        # Use Python script for AF filtering on VEP CSQ fields
        # Note: Python script outputs uncompressed VCF, then we use bgzip for proper BGZF format
        python /home/user/NGS/scripts/filter_vep_by_af.py \
            "$BASE_DIR/vep/trio_vep_full.vcf.gz" \
            "$BASE_DIR/vep/trio_af_filtered.vcf" \
            --af-max $AF_GNOMAD_MAX \
            --nhomalt-max $AF_NHOMALT_MAX 2>/dev/null && \
        bgzip -f "$BASE_DIR/vep/trio_af_filtered.vcf" || {
            log_warn "[$CALLER] AF filtering failed, using unfiltered VCF"
            cp "$BASE_DIR/vep/trio_vep_full.vcf.gz" "$BASE_DIR/vep/trio_af_filtered.vcf.gz"
        }
        tabix -f -p vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz"

        # Also create Excel for AF-filtered variants
        if [[ -f "$VCF_TO_EXCEL_SCRIPT" && ! -f "$BASE_DIR/excel/trio_af_filtered.xlsx" ]]; then
            python "$VCF_TO_EXCEL_SCRIPT" "$BASE_DIR/vep/trio_af_filtered.vcf.gz" "$BASE_DIR/excel/trio_af_filtered.xlsx" 2>/dev/null || true
        fi

        local elapsed=$(end_timer $start)
        record_timing "7-$CALLER" "AF Filter ($CALLER)" "$elapsed"
    fi

    #--- Step 7B: High-Damage Variant Extraction ---
    mkdir -p "$BASE_DIR/high_damage"
    if [[ -f "$BASE_DIR/high_damage/trio_alphamissense.vcf.gz" ]]; then
        log_info "[$CALLER] Step 7B: Skipping (high-damage files exist)"
    else
        log_info "[$CALLER] Step 7B: Extracting high-damage variants (AM>$ALPHAMISSENSE_THRESHOLD, SpliceAI>$SPLICEAI_THRESHOLD, popEVE)"
        local start=$(start_timer)

        if [[ -f "$HIGH_DAMAGE_SCRIPT" ]]; then
            python "$HIGH_DAMAGE_SCRIPT" \
                "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
                "$BASE_DIR/high_damage/trio" \
                --am-threshold $ALPHAMISSENSE_THRESHOLD \
                --spliceai-threshold $SPLICEAI_THRESHOLD \
                --popeve-threshold $POPEVE_THRESHOLD 2>/dev/null || log_warn "[$CALLER] High-damage extraction failed"

            # Compress and index
            for vcf in "$BASE_DIR/high_damage/trio"_*.vcf; do
                [[ -f "$vcf" ]] || continue
                bgzip -f "$vcf"
                tabix -f -p vcf "${vcf}.gz"
            done

            # Convert to Excel
            if [[ -f "$VCF_TO_EXCEL_SCRIPT" ]]; then
                for vcf in "$BASE_DIR/high_damage/trio"_*.vcf.gz; do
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
        record_timing "7B-$CALLER" "High-Damage Extract ($CALLER)" "$elapsed"
    fi

    #--- Step 8: Slivar ---
    if [[ -f "$PED_FILE" ]]; then
        log_info "[$CALLER] Step 8: Slivar Inheritance Analysis"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_SLIVAR"

        # De novo
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
            --trio "denovo:denovo(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.denovo.vcf" 2>/dev/null || true

        # AR Homozygous
        slivar expr --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            -g "$SLIVAR_GNOMAD" \
            --js "$SLIVAR_JS" \
            --trio "ar_homo:recessive(kid, mom, dad)" \
            --pass-only \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.ar_homo.vcf" 2>/dev/null || true

        # Compound Heterozygous
        slivar compound-hets --vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz" \
            --ped "$PED_FILE" \
            --sample-field comphet_side \
            -o "$BASE_DIR/slivar/${PROBAND_ID}_trio.compound_het.vcf" 2>/dev/null || true

        # Compress and clean invalid contigs
        for f in "$BASE_DIR/slivar"/*.vcf; do
            [[ -f "$f" ]] || continue
            # 不正なコンティグ行を除去してから圧縮
            grep -v '##contig=<ID=Lines' "$f" | bgzip -c > "${f}.gz"
            tabix -f -p vcf "${f}.gz"
            rm -f "$f"
        done

        local elapsed=$(end_timer $start)
        record_timing "8-$CALLER" "Slivar ($CALLER)" "$elapsed"

        #--- Step 8B: Sort Slivar results by priority ---
        log_info "[$CALLER] Step 8B: Sorting Slivar results by priority"
        python /home/user/NGS/scripts/sort_slivar_results.py \
            --denovo "$BASE_DIR/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" \
            --ar "$BASE_DIR/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" \
            --comphet "$BASE_DIR/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz" \
            --output-dir "$BASE_DIR/slivar" \
            --sample-id "${PROBAND_ID}_trio" 2>/dev/null || log_warn "[$CALLER] Slivar sorting failed (non-critical)"

        #--- Step 8 Excel: Slivar結果をExcelへ変換 (ソート済みファイルを優先) ---
        # Note: Slivar VCFs don't have VEP annotations, use slivar_to_excel.py instead
        for vcf_file in "$BASE_DIR/slivar/${PROBAND_ID}_trio_denovo_sorted.vcf.gz" \
                        "$BASE_DIR/slivar/${PROBAND_ID}_trio_ar_homo_sorted.vcf.gz" \
                        "$BASE_DIR/slivar/${PROBAND_ID}_trio_compound_het_sorted.vcf.gz" \
                        "$BASE_DIR/slivar/${PROBAND_ID}_trio.denovo.vcf.gz" \
                        "$BASE_DIR/slivar/${PROBAND_ID}_trio.ar_homo.vcf.gz" \
                        "$BASE_DIR/slivar/${PROBAND_ID}_trio.compound_het.vcf.gz"; do
            if [[ -f "$vcf_file" ]]; then
                local vcf_basename=$(basename "$vcf_file" .vcf.gz)
                local excel_file="$BASE_DIR/excel/${vcf_basename}.xlsx"
                if [[ ! -f "$excel_file" ]]; then
                    log_info "[$CALLER] Step 8 Excel: Converting $(basename $vcf_file) to Excel"
                    if [[ -f "$SLIVAR_TO_EXCEL_SCRIPT" ]]; then
                        python "$SLIVAR_TO_EXCEL_SCRIPT" "$vcf_file" "$excel_file" 2>/dev/null || \
                            log_warn "[$CALLER] Excel conversion failed for $(basename $vcf_file) (non-critical)"
                    else
                        log_warn "[$CALLER] Slivar Excel script not found: $SLIVAR_TO_EXCEL_SCRIPT"
                    fi
                fi
            fi
        done
    fi

    #--- Step 9: Exomiser ---
    if [[ -n "$HPO_TERMS" ]]; then
        log_info "[$CALLER] Step 9: Exomiser"
        local start=$(start_timer)

        activate_conda "$CONDA_ENV_EXOMISER"

        # Exomiser用のVCFを作成
        # htsjdk 3.xはBGZF圧縮の大きなヘッダーを正しく読み取れないため、
        # 非圧縮VCFを使用（Exomiserは独自アノテーションを行うため、VEP前のVCFで十分）
        local EXOMISER_INPUT_VCF="$BASE_DIR/exomiser/input_for_exomiser.vcf"
        local SOURCE_VCF="$BASE_DIR/merged/trio_quality_filtered.vcf.gz"

        # 非圧縮VCFとして出力（htsjdk互換性のため）
        bcftools view "$SOURCE_VCF" > "$EXOMISER_INPUT_VCF" 2>/dev/null

        cat > "$BASE_DIR/exomiser/exomiser_config.yml" << EXOMISER_EOF
analysis:
  genomeAssembly: hg38
  vcf: $EXOMISER_INPUT_VCF
  ped: $PED_FILE
  proband: "$PROBAND_ID"
  hpoIds: ["$(echo "$HPO_TERMS" | sed 's/ *, */,/g' | sed 's/,/", "/g')"]
  inheritanceModes:
    AUTOSOMAL_DOMINANT: 0.1
    AUTOSOMAL_RECESSIVE_COMP_HET: 2.0
    AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1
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
  outputFileName: ${PROBAND_ID}_exomiser
  numGenes: $EXOMISER_NUM_GENES
  outputFormats:
    - HTML
    - TSV_GENE
    - TSV_VARIANT
    - VCF
EXOMISER_EOF

        # Exomiserはインストールディレクトリから実行する必要がある
        (cd "$EXOMISER_DIR" && java -Xmx16g -jar "$EXOMISER_JAR" \
            --analysis "$BASE_DIR/exomiser/exomiser_config.yml") 2>/dev/null || true

        local elapsed=$(end_timer $start)
        record_timing "9-$CALLER" "Exomiser ($CALLER)" "$elapsed"
    fi

    log_done "Downstream analysis completed for $CALLER path"
}

#===============================================================================
#                    Step 10: CNVkit (共通BAMから)
#===============================================================================

step_10_cnvkit() {
    if should_skip "10"; then log_info "Skipping Step 10"; return; fi
    log_step "Step 10: CNVkit (CNV Analysis)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_CNVKIT"

    # コントロールBAM確認 (10個使用)
    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -10 | tr '\n' ' ')

    if [[ -n "$CTR_BAMS" ]]; then
        log_info "Running CNVkit with control BAMs"

        cnvkit.py batch "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" \
            --normal $CTR_BAMS \
            --fasta "$REF" \
            --output-dir "$OUTPUT_DIR/cnvkit/segments" \
            --method wgs \
            --processes $CNVKIT_THREADS 2>/dev/null || log_warn "CNVkit failed"

        # CNV calling
        for cns in "$OUTPUT_DIR/cnvkit/segments"/*.cns; do
            [[ -f "$cns" ]] || continue
            cnvkit.py call "$cns" -o "${cns%.cns}.call.cns" 2>/dev/null || true
            cnvkit.py export vcf "${cns%.cns}.call.cns" -o "$OUTPUT_DIR/cnvkit/vcf/$(basename ${cns%.cns}).vcf" 2>/dev/null || true
        done
    else
        log_warn "No control BAMs found, running CNVkit with flat reference"
        cnvkit.py batch "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" \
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
    record_timing "10" "CNVkit" "$elapsed"
    log_done "Step 10 completed in $(format_time $elapsed)"
}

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
#                    Step 12: HTML Summary
#===============================================================================

step_12_html_summary() {
    if should_skip "12"; then log_info "Skipping Step 12"; return; fi

    log_step "Step 12: HTML Summary"
    local start=$(start_timer)

    local HTML_SUMMARY_SCRIPT="$SCRIPT_DIR/generate_html_summary.py"

    if [[ -f "$HTML_SUMMARY_SCRIPT" ]]; then
        # For Trio, use PROBAND_ID as sample ID
        python3 "$HTML_SUMMARY_SCRIPT" "$PROBAND_ID" "$OUTPUT_DIR" 2>/dev/null && \
            log_info "HTML summary generated: $OUTPUT_DIR/summary/${PROBAND_ID}_pipeline_summary.html" || \
            log_warn "HTML summary generation failed (non-critical)"
    else
        log_warn "HTML summary script not found: $HTML_SUMMARY_SCRIPT"
    fi

    local elapsed=$(end_timer $start)
    record_timing "12" "HTML Summary" "$elapsed"
    log_done "Step 12 completed in $(format_time $elapsed)"
}

#===============================================================================
#                           メイン実行
#===============================================================================

main() {
    # Step 1: QC
    step_1a_fastqc_raw
    step_1b_fastp
    step_1c_fastqc_clean

    # Step 2: 共通BAM作成
    step_2_alignment

    # Step 3-4: バリアントコール (並列可能)
    if $RUN_DEEPVARIANT; then
        step_3_deepvariant
        step_4_glnexus_dv
    fi

    # GPU memory cleanup between DeepVariant and GATK paths
    if $RUN_DEEPVARIANT && $RUN_GATK; then
        cleanup_gpu_memory "before GATK path"
    fi

    if $RUN_GATK; then
        step_3_gatk
        step_4_joint_gatk
    fi

    # Step 5-9: 下流解析 (両パス)
    if $RUN_DEEPVARIANT; then
        run_downstream_analysis "deepvariant"
    fi

    if $RUN_GATK; then
        run_downstream_analysis "gatk"
    fi

    # Step 10: CNVkit
    step_10_cnvkit

    # Step 13-16: 高度解析モジュール (gCNV, ExpansionHunter, Mosaic, mtDNA)
    if [[ -f "$ADVANCED_MODULES" ]]; then
        # Export BAM paths and IDs for advanced analysis modules
        export PROBAND_BAM="$OUTPUT_DIR/bam/${PROBAND_ID}.bam"
        export FATHER_BAM="$OUTPUT_DIR/bam/${FATHER_ID}.bam"
        export MOTHER_BAM="$OUTPUT_DIR/bam/${MOTHER_ID}.bam"
        export PROBAND_ID FATHER_ID MOTHER_ID
        export OUTPUT_DIR
        export REF

        if $RUN_DEEPVARIANT; then
            run_advanced_analysis "deepvariant"
        fi
        if $RUN_GATK; then
            run_advanced_analysis "gatk"
        fi
    fi

    # Step 17-18: レポート生成
    step_11_multiqc
    step_12_html_summary

    # サマリー出力
    echo ""
    echo "==============================================================================="
    echo " Pipeline Completed!"
    echo "==============================================================================="
    echo "Output directory: $OUTPUT_DIR_ORIGINAL"
    echo ""
    echo "Results:"
    if $RUN_DEEPVARIANT; then
        echo "  DeepVariant: $OUTPUT_DIR_ORIGINAL/deepvariant/"
        local DV_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/trio_vep_full.vcf.gz" 2>/dev/null || echo "N/A")
        echo "    - Variants: $DV_COUNT"
    fi
    if $RUN_GATK; then
        echo "  GATK:        $OUTPUT_DIR_ORIGINAL/gatk/"
        local GATK_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/trio_vep_full.vcf.gz" 2>/dev/null || echo "N/A")
        echo "    - Variants: $GATK_COUNT"
    fi
    echo "  CNVkit:      $OUTPUT_DIR_ORIGINAL/cnvkit/"
    if [[ -f "$ADVANCED_MODULES" ]]; then
        echo "  Advanced Analysis:"
        echo "    - gCNV:            $OUTPUT_DIR_ORIGINAL/*/gcnv/"
        echo "    - ExpansionHunter: $OUTPUT_DIR_ORIGINAL/*/expansion_hunter/"
        echo "    - Mosaic:          $OUTPUT_DIR_ORIGINAL/*/mosaic/"
        echo "    - mtDNA:           $OUTPUT_DIR_ORIGINAL/*/mtdna/"
    fi
    echo "  MultiQC:     $OUTPUT_DIR_ORIGINAL/multiqc/"
    echo ""
    echo "Timing summary:"
    cat "$TIMING_FILE"
    echo ""
    echo "Finished: $(date)"
    echo "==============================================================================="
}

# 実行
main
