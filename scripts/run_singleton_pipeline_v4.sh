#!/bin/bash
#===============================================================================
# Singleton Analysis Pipeline v4: Dual Variant Caller (DeepVariant + GATK)
#
# Version: 4.0 (DeepVariant/GATK並列コール版) - Singleton Edition
#
# Usage: ./run_singleton_pipeline_v4.sh <config_file>
#
# Features:
#   - DeepVariant と GATK HaplotypeCaller の両方でバリアントコール
#   - 単一サンプル用パイプライン (Trio版から派生)
#   - RNU4-2等の非コードRNA変異検出改善
#
# Structure:
#   Step 1: QC (FastQC + fastp)
#   Step 2: Parabricks fq2bam → BAM作成
#   Step 3-DV: DeepVariant パス
#   Step 3-GATK: GATK HaplotypeCaller パス
#   Step 4-9: 下流解析 (VEP, Exomiser, CNVkit等)
#
#===============================================================================

set -e
set -o pipefail

#===============================================================================
#                           設定セクション (CONFIG)
#===============================================================================

#--- パイプライン制御 ---
SKIP_STEPS=""                    # スキップするステップ (例: "1a,1b,1c,9")
RESUME_FROM=""                   # このステップから再開 (例: "5")
DRY_RUN=false                    # true: 実行せずコマンド表示のみ
RUN_DEEPVARIANT=true             # DeepVariantパスを実行
RUN_GATK=true                    # GATKパスを実行

#--- 高速モード設定 ---
FAST_MODE=false                  # true: SpliceAI/dbNSFP等の重い解析をスキップ
SKIP_SPLICEAI=false              # true: SpliceAIのみスキップ
SKIP_DBNSFP=false                # true: dbNSFPのみスキップ
SKIP_HGMD=false                  # true: HGMDのみスキップ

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

# スレッド数を自動設定
FASTQC_THREADS=${FASTQC_THREADS:-$((AVAILABLE_CPUS / 2))}
FASTP_THREADS=${FASTP_THREADS:-$((AVAILABLE_CPUS / 2))}
CNVKIT_THREADS=${CNVKIT_THREADS:-$((AVAILABLE_CPUS / 4))}
NUM_GPUS=${NUM_GPUS:-1}

# I/O最適化
BGZIP_THREADS=${BGZIP_THREADS:-4}
BCFTOOLS_THREADS=${BCFTOOLS_THREADS:-4}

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

#--- Docker設定 ---
PB_VERSION="4.6.0-1"
PB_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}"
DOCKER_MOUNT_PATHS="-v /home/user:/home/user -v /data:/data"

#--- Conda環境名 ---
CONDA_ENV_QC="wes"
CONDA_ENV_VEP="vep115"
CONDA_ENV_EXOMISER="exomiser"
CONDA_ENV_CNVKIT="cnvkit"

#--- フィルタ閾値 ---
MIN_DP=10
GQ_STRICT=20
GQ_LOOSE=10
AB_MIN=0.25
AB_MAX=0.75

AF_GNOMAD_MAX=0.01
AF_NHOMALT_MAX=1
AF_REGENERON_MAX=0.01

SPLICEAI_THRESHOLD=0.7
ALPHAMISSENSE_THRESHOLD=0.9

#--- VEP dbNSFP フィールド (プリセット選択) ---
# MINIMAL: 必要最低限 (12 variant + 8 gene fields, 最速)
# STANDARD: 臨床解釈に重要 (80 variant + 51 gene fields, バランス型)
# COMPREHENSIVE: 全フィールド (501 variant + 149 gene fields, 最も詳細)
# CUSTOM: VEP_DBNSFP_CUSTOM で指定
VEP_ANNOTATION_PRESET="${VEP_ANNOTATION_PRESET:-STANDARD}"

# 設定ファイルディレクトリ
VEP_CONFIG_DIR="/home/user/NGS/config"

# dbNSFP_gene データファイル
DBNSFP_GENE_FILE="/data/extradrive2/NGS/reference/dbNSFP5.3_gene.gz"

# プリセットに応じてフィールドを読み込み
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
        # フォールバック
        VEP_DBNSFP_FIELDS="REVEL_score,CADD_phred,AlphaMissense_score,clinvar_clnsig,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt"
    fi

    # 遺伝子フィールド読み込み
    if [[ -f "$gene_file" ]]; then
        VEP_DBNSFP_GENE_FIELDS=$(cat "$gene_file")
    else
        # フォールバック
        VEP_DBNSFP_GENE_FIELDS="gnomAD_pLI,gnomAD_pRec,gnomAD_LOEUF,OMIM_id,Disease_description,HPO_id,HPO_name,Essential_gene"
    fi
}

# CUSTOMプリセット (ユーザー指定)
VEP_DBNSFP_CUSTOM="${VEP_DBNSFP_CUSTOM:-}"
VEP_DBNSFP_GENE_CUSTOM="${VEP_DBNSFP_GENE_CUSTOM:-}"

# プリセットまたはカスタムフィールドを設定
if [[ "$VEP_ANNOTATION_PRESET" == "CUSTOM" ]]; then
    VEP_DBNSFP_FIELDS="${VEP_DBNSFP_CUSTOM:-REVEL_score,CADD_phred,AlphaMissense_score,clinvar_clnsig}"
    VEP_DBNSFP_GENE_FIELDS="${VEP_DBNSFP_GENE_CUSTOM:-gnomAD_pLI,OMIM_id,HPO_id}"
else
    load_preset_fields "$VEP_ANNOTATION_PRESET"
fi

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

should_skip() {
    local step=$1
    [[ -n "$RESUME_FROM" && "$step" < "$RESUME_FROM" ]] && return 0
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
        SAMPLE_ID)            SAMPLE_ID="$val1"; SAMPLE_R1="$val2"; SAMPLE_R2="$val3" ;;
        OUTPUT_DIR)           OUTPUT_DIR="$val1" ;;
        HPO_TERMS)            HPO_TERMS="$val1" ;;
        # 高速モード設定
        FAST_MODE)            FAST_MODE="$val1" ;;
        SKIP_SPLICEAI)        SKIP_SPLICEAI="$val1" ;;
        SKIP_DBNSFP)          SKIP_DBNSFP="$val1" ;;
        SKIP_HGMD)            SKIP_HGMD="$val1" ;;
        # VEPアノテーション設定
        VEP_ANNOTATION_PRESET) VEP_ANNOTATION_PRESET="$val1" ;;
        VEP_DBNSFP_CUSTOM)    VEP_DBNSFP_CUSTOM="$val1" ;;
        # バリアントコーラー設定
        RUN_DEEPVARIANT)      RUN_DEEPVARIANT="$val1" ;;
        RUN_GATK)             RUN_GATK="$val1" ;;
        # リソース設定 (手動オーバーライド)
        VEP_FORK)             VEP_FORK="$val1" ;;
        FASTQC_THREADS)       FASTQC_THREADS="$val1" ;;
        FASTP_THREADS)        FASTP_THREADS="$val1" ;;
        CNVKIT_THREADS)       CNVKIT_THREADS="$val1" ;;
        BGZIP_THREADS)        BGZIP_THREADS="$val1" ;;
        BCFTOOLS_THREADS)     BCFTOOLS_THREADS="$val1" ;;
    esac
done < "$CONFIG_FILE"

# 入力検証
if [[ -z "$SAMPLE_ID" ]]; then
    log_error "SAMPLE_ID is required in config file"
    exit 1
fi

if [[ -z "$SAMPLE_R1" || -z "$SAMPLE_R2" ]]; then
    log_error "FASTQ files (R1, R2) are required for SAMPLE_ID"
    exit 1
fi

if [[ -z "$OUTPUT_DIR" ]]; then
    log_error "OUTPUT_DIR is required in config file"
    exit 1
fi

#===============================================================================
#                           ディレクトリ作成
#===============================================================================

mkdir -p "$OUTPUT_DIR"/{fastp,bam,qc/{fastqc_raw,fastqc_clean,bam,vcf},summary}

# DeepVariant パス用ディレクトリ
mkdir -p "$OUTPUT_DIR"/deepvariant/{vcf,vep,clinvar,exomiser,excel}

# GATK パス用ディレクトリ
mkdir -p "$OUTPUT_DIR"/gatk/{vcf,vep,clinvar,exomiser,excel}

# 共通ディレクトリ
mkdir -p "$OUTPUT_DIR"/{cnvkit/{segments,calls,vcf,plots},multiqc}

TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"
echo -e "Step\tDescription\tTime" > "$TIMING_FILE"

#===============================================================================
#                           パイプライン開始
#===============================================================================

echo "==============================================================================="
echo " Singleton Analysis Pipeline v4.1 (Dual Variant Caller + Speed Optimized)"
echo "==============================================================================="
echo "Sample:  $SAMPLE_ID"
echo "R1:      $SAMPLE_R1"
echo "R2:      $SAMPLE_R2"
echo "Output:  $OUTPUT_DIR"
echo ""
echo "[Variant Callers]"
echo "  DeepVariant: $RUN_DEEPVARIANT"
echo "  GATK:        $RUN_GATK"
echo ""
echo "[Resource Settings]"
echo "  RAM:         ${TOTAL_RAM_GB}GB (detected)"
echo "  CPUs:        $AVAILABLE_CPUS (detected)"
echo "  VEP Fork:    $VEP_FORK"
echo "  FastQC:      $FASTQC_THREADS threads"
echo "  fastp:       $FASTP_THREADS threads"
echo "  CNVkit:      $CNVKIT_THREADS threads"
echo "  bcftools:    $BCFTOOLS_THREADS threads"
echo "  bgzip:       $BGZIP_THREADS threads"
echo ""
echo "[Speed Settings]"
echo "  FAST_MODE:       $FAST_MODE"
echo "  SKIP_SPLICEAI:   $SKIP_SPLICEAI"
echo "  SKIP_DBNSFP:     $SKIP_DBNSFP"
echo "  SKIP_HGMD:       $SKIP_HGMD"
echo ""
echo "[VEP Annotation]"
echo "  Preset:      $VEP_ANNOTATION_PRESET"
echo "  Fields:      $(echo $VEP_DBNSFP_FIELDS | cut -c1-50)..."
echo ""
echo "Started: $(date)"
echo "==============================================================================="

#===============================================================================
#                    Step 1: QC
#===============================================================================

#--- Step 1a: FastQC (raw) ---
step_1a_fastqc_raw() {
    if should_skip "1a"; then log_info "Skipping Step 1a"; return; fi
    log_step "Step 1a: FastQC on raw FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t $FASTQC_THREADS \
        "$SAMPLE_R1" "$SAMPLE_R2" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1a" "FastQC (raw)" "$elapsed"
    log_done "Step 1a completed in $(format_time $elapsed)"
}

#--- Step 1b: fastp ---
step_1b_fastp() {
    if should_skip "1b"; then log_info "Skipping Step 1b"; return; fi
    log_step "Step 1b: fastp QC"
    local start=$(start_timer)

    local OUT_R1="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local OUT_R2="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"
    local MAX_RETRIES=3
    local retry_count=0
    local fastp_success=false

    while [ $retry_count -lt $MAX_RETRIES ] && [ "$fastp_success" = "false" ]; do
        retry_count=$((retry_count + 1))
        log_info "Processing $SAMPLE_ID... (attempt $retry_count/$MAX_RETRIES)"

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

#--- Step 1c: FastQC (clean) ---
step_1c_fastqc_clean() {
    if should_skip "1c"; then log_info "Skipping Step 1c"; return; fi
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
    log_step "Step 2: Parabricks fq2bam (BAM作成)"
    local start=$(start_timer)

    local FQ1="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R1.fastq.gz"
    local FQ2="$OUTPUT_DIR/fastp/${SAMPLE_ID}_clean_R2.fastq.gz"
    local OUT_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"

    log_info "Aligning $SAMPLE_ID with fq2bam..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun fq2bam \
        --ref "$REF" \
        --in-fq "$FQ1" "$FQ2" "@RG\tID:${SAMPLE_ID}\tSM:${SAMPLE_ID}\tPL:ILLUMINA\tPU:${SAMPLE_ID}.1\tLB:${SAMPLE_ID}" \
        --out-bam "$OUT_BAM" \
        --bwa-options "-M -T 30" \
        --num-gpus $NUM_GPUS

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
    log_step "Step 3-DV: DeepVariant Variant Calling"
    local start=$(start_timer)

    local IN_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUT_VCF="$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.vcf.gz"
    local OUT_GVCF="$OUTPUT_DIR/deepvariant/vcf/${SAMPLE_ID}.g.vcf.gz"

    log_info "Running DeepVariant on $SAMPLE_ID..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun deepvariant \
        --ref "$REF" \
        --in-bam "$IN_BAM" \
        --out-variants "$OUT_GVCF" \
        --gvcf \
        --num-gpus $NUM_GPUS

    # gVCFからVCFを抽出 (non-ref calls only)
    bcftools view -e 'GT="ref"' "$OUT_GVCF" 2>/dev/null | bgzip -c > "$OUT_VCF"
    tabix -p vcf "$OUT_VCF"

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
    log_step "Step 3-GATK: GATK HaplotypeCaller Variant Calling"
    local start=$(start_timer)

    local IN_BAM="$OUTPUT_DIR/bam/${SAMPLE_ID}.bam"
    local OUT_VCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.vcf.gz"
    local OUT_GVCF="$OUTPUT_DIR/gatk/vcf/${SAMPLE_ID}.g.vcf.gz"

    log_info "Running GATK HaplotypeCaller on $SAMPLE_ID..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun haplotypecaller \
        --ref "$REF" \
        --in-bam "$IN_BAM" \
        --out-variants "$OUT_GVCF" \
        --gvcf \
        --num-gpus $NUM_GPUS

    # gVCFからVCFを抽出 (non-ref calls only)
    bcftools view -e 'GT="ref"' "$OUT_GVCF" 2>/dev/null | bgzip -c > "$OUT_VCF"
    tabix -p vcf "$OUT_VCF"

    local elapsed=$(end_timer $start)
    record_timing "3-GATK" "HaplotypeCaller" "$elapsed"
    log_done "Step 3-GATK completed in $(format_time $elapsed)"
}

#===============================================================================
#                    Step 4-8: 下流解析 (両パス共通ロジック)
#===============================================================================

# 汎用下流解析関数
run_downstream_analysis() {
    local CALLER=$1  # "deepvariant" or "gatk"
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local INPUT_VCF="$BASE_DIR/vcf/${SAMPLE_ID}.vcf.gz"

    log_step "Running downstream analysis for $CALLER path"

    #--- Step 4: Quality Filtering (Dual-Tier) ---
    log_info "[$CALLER] Step 4: Quality Filtering"
    local start=$(start_timer)

    # Normalize
    bcftools norm -m-both -f "$REF" --threads $BCFTOOLS_THREADS "$INPUT_VCF" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz"
    tabix -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz"

    # GQ20 パス (Strict)
    bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_STRICT" \
        "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz"
    tabix -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz"

    # GQ10 パス (Loose)
    bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_LOOSE" \
        "$BASE_DIR/vcf/${SAMPLE_ID}_normalized.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"
    tabix -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz"

    # Allele balance filter (GQ20のみ)
    bcftools view --threads $BCFTOOLS_THREADS -i 'GT="het"' "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz" 2>/dev/null \
        | bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) >= $AB_MIN && FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) <= $AB_MAX" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" || true

    bcftools view --threads $BCFTOOLS_THREADS -i 'GT!="het"' "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ20.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" || true

    # Index intermediate files
    tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" 2>/dev/null || true
    tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" 2>/dev/null || true

    bcftools concat --threads $BCFTOOLS_THREADS -a "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz" "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz" 2>/dev/null \
        | bcftools sort 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"
    tabix -f -p vcf "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz"

    rm -f "$BASE_DIR/vcf/${SAMPLE_ID}_het_ab_filtered.vcf.gz"* "$BASE_DIR/vcf/${SAMPLE_ID}_nonhet.vcf.gz"* 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "4-$CALLER" "Quality Filter ($CALLER)" "$elapsed"

    #--- Step 5: VEP FULL ---
    log_info "[$CALLER] Step 5: VEP FULL Annotation"
    start=$(start_timer)

    activate_conda "$CONDA_ENV_VEP"

    # VEPプラグインオプションを構築
    VEP_PLUGINS=""

    # FAST_MODEの場合は重いプラグインをスキップ
    if $FAST_MODE; then
        SKIP_SPLICEAI=true
        SKIP_DBNSFP=true
        SKIP_HGMD=true
    fi

    if ! $SKIP_DBNSFP && [[ -f "$DBNSFP" ]]; then
        VEP_PLUGINS="$VEP_PLUGINS --plugin dbNSFP,$DBNSFP,$VEP_DBNSFP_FIELDS"
    fi

    # dbNSFP_gene plugin: 遺伝子レベルアノテーション (OMIM, GenCC, HPO, gnomAD constraint, GO, etc.)
    if ! $SKIP_DBNSFP && [[ -f "$DBNSFP_GENE_FILE" ]]; then
        VEP_PLUGINS="$VEP_PLUGINS --plugin dbNSFP_gene,$DBNSFP_GENE_FILE,$VEP_DBNSFP_GENE_FIELDS"
    fi

    if ! $SKIP_SPLICEAI && [[ -f "$SPLICEAI_SNV" ]] && [[ -f "$SPLICEAI_INDEL" ]]; then
        VEP_PLUGINS="$VEP_PLUGINS --plugin SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL"
    fi

    VEP_CUSTOM=""
    if ! $SKIP_HGMD && [[ -f "$HGMD_VCF" ]]; then
        VEP_CUSTOM="--custom $HGMD_VCF,HGMD,vcf,exact,0,CLASS,PHEN,RANKSCORE"
    fi

    vep --input_file "$BASE_DIR/vcf/${SAMPLE_ID}_quality_filtered.vcf.gz" \
        --output_file "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf" \
        --format vcf --vcf --force_overwrite \
        --offline --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 --fork $VEP_FORK \
        --buffer_size 5000 \
        --everything --hgvs --symbol --canonical --mane \
        $VEP_PLUGINS $VEP_CUSTOM 2>/dev/null

    bgzip -f -@ $BGZIP_THREADS "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf"
    tabix -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz"

    elapsed=$(end_timer $start)
    record_timing "5-$CALLER" "VEP FULL ($CALLER)" "$elapsed"

    #--- Step 5B: VEP for GQ10 + ClinVar P/LP ---
    log_info "[$CALLER] Step 5B: VEP for GQ10 Path"
    start=$(start_timer)

    vep --input_file "$BASE_DIR/vcf/${SAMPLE_ID}_filtered_GQ10.vcf.gz" \
        --output_file "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf" \
        --format vcf --vcf --force_overwrite \
        --offline --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 --fork $VEP_FORK \
        --buffer_size 5000 \
        --everything --hgvs --symbol --canonical --mane \
        $VEP_PLUGINS $VEP_CUSTOM 2>/dev/null

    bgzip -f -@ $BGZIP_THREADS "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf"
    tabix -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz"

    # ClinVar P/LP 抽出
    mkdir -p "$BASE_DIR/clinvar"
    bcftools view "$BASE_DIR/vep/${SAMPLE_ID}_vep_full_GQ10.vcf.gz" 2>/dev/null \
        | grep -E "Pathogenic|Likely_pathogenic" \
        | bgzip -c > "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" || true
    tabix -p vcf "$BASE_DIR/clinvar/${SAMPLE_ID}_clinvar_PLP.vcf.gz" 2>/dev/null || true

    elapsed=$(end_timer $start)
    record_timing "5B-$CALLER" "VEP GQ10 + ClinVar ($CALLER)" "$elapsed"

    #--- Step 6: AF Filter ---
    log_info "[$CALLER] Step 6: AF Filtering"
    start=$(start_timer)

    bcftools view --threads $BCFTOOLS_THREADS "$BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null \
        | bcftools filter --threads $BCFTOOLS_THREADS -i "INFO/CSQ !~ 'gnomAD4.1_joint_POPMAX_AF' || (INFO/CSQ ~ 'gnomAD4.1_joint_POPMAX_AF' && INFO/CSQ !~ 'gnomAD4.1_joint_POPMAX_AF=[0-9.]*[1-9]')" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"
    tabix -p vcf "$BASE_DIR/vep/${SAMPLE_ID}_af_filtered.vcf.gz"

    elapsed=$(end_timer $start)
    record_timing "6-$CALLER" "AF Filter ($CALLER)" "$elapsed"

    #--- Step 7: Exomiser (Singleton Mode) ---
    if [[ -n "$HPO_TERMS" ]]; then
        log_info "[$CALLER] Step 7: Exomiser (Singleton Mode)"
        start=$(start_timer)

        activate_conda "$CONDA_ENV_EXOMISER"

        cat > "$BASE_DIR/exomiser/exomiser_config.yml" << EXOMISER_EOF
analysis:
  genomeAssembly: hg38
  vcf: $BASE_DIR/vep/${SAMPLE_ID}_vep_full.vcf.gz
  proband: "$SAMPLE_ID"
  hpoIds: [$(echo "$HPO_TERMS" | sed 's/,/", "/g' | sed 's/^/"/' | sed 's/$/"/' )]
  inheritanceModes:
    - AUTOSOMAL_DOMINANT
    - AUTOSOMAL_RECESSIVE
    - X_DOMINANT
    - X_RECESSIVE
    - MITOCHONDRIAL
  frequencySources:
    - GNOMAD_E_AFR
    - GNOMAD_E_AMR
    - GNOMAD_E_EAS
    - GNOMAD_E_NFE
    - GNOMAD_E_SAS
  pathogenicitySources:
    - REVEL
    - MVP
    - CADD
  analysisMode: PASS_ONLY
  steps:
    - variantEffectFilter:
        remove:
          - UPSTREAM_GENE_VARIANT
          - DOWNSTREAM_GENE_VARIANT
          - INTERGENIC_VARIANT
    - frequencyFilter:
        maxFrequency: $EXOMISER_FREQ_MAX
    - pathogenicityFilter:
        keepNonPathogenic: false
    - inheritanceFilter: {}
    - omimPrioritiser: {}
    - hiPhivePrioritiser: {}
    - priorityScoreFilter:
        priorityType: HIPHIVE_PRIORITY
        minPriorityScore: 0.0
outputOptions:
  outputDirectory: $BASE_DIR/exomiser
  outputFileName: ${SAMPLE_ID}_exomiser
  numGenes: $EXOMISER_NUM_GENES
  outputFormats:
    - HTML
    - TSV_GENE
    - TSV_VARIANT
    - JSON
EXOMISER_EOF

        java -Xmx16g -jar "$EXOMISER_DIR/$EXOMISER_JAR" \
            --analysis "$BASE_DIR/exomiser/exomiser_config.yml" 2>/dev/null || true

        elapsed=$(end_timer $start)
        record_timing "7-$CALLER" "Exomiser ($CALLER)" "$elapsed"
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
    log_step "Step 8: CNVkit (CNV Analysis)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_CNVKIT"

    # コントロールBAM確認
    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -9 | tr '\n' ' ')

    if [[ -n "$CTR_BAMS" ]]; then
        log_info "Running CNVkit with control BAMs"

        cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE_ID}.bam" \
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

        # Visualization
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

    if $RUN_GATK; then
        step_3_gatk
    fi

    # Step 4-7: 下流解析 (両パス)
    if $RUN_DEEPVARIANT; then
        run_downstream_analysis "deepvariant"
    fi

    if $RUN_GATK; then
        run_downstream_analysis "gatk"
    fi

    # Step 8-9: 共通処理
    step_8_cnvkit
    step_9_multiqc

    # サマリー出力
    echo ""
    echo "==============================================================================="
    echo " Pipeline Completed!"
    echo "==============================================================================="
    echo "Sample: $SAMPLE_ID"
    echo "Output directory: $OUTPUT_DIR"
    echo ""
    echo "Results:"
    if $RUN_DEEPVARIANT; then
        echo "  DeepVariant: $OUTPUT_DIR/deepvariant/"
        local DV_COUNT=$(count_variants "$OUTPUT_DIR/deepvariant/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null || echo "N/A")
        echo "    - Variants: $DV_COUNT"
    fi
    if $RUN_GATK; then
        echo "  GATK:        $OUTPUT_DIR/gatk/"
        local GATK_COUNT=$(count_variants "$OUTPUT_DIR/gatk/vep/${SAMPLE_ID}_vep_full.vcf.gz" 2>/dev/null || echo "N/A")
        echo "    - Variants: $GATK_COUNT"
    fi
    echo "  CNVkit:      $OUTPUT_DIR/cnvkit/"
    echo "  MultiQC:     $OUTPUT_DIR/multiqc/"
    echo ""
    echo "Timing summary:"
    cat "$TIMING_FILE"
    echo ""
    echo "Finished: $(date)"
    echo "==============================================================================="
}

# 実行
main
