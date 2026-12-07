#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline v4: Dual Variant Caller (DeepVariant + GATK)
#
# Version: 4.0 (DeepVariant/GATK並列コール版)
#
# Usage: ./run_trio_pipeline_v4.sh <config_file>
#
# Features:
#   - DeepVariant と GATK HaplotypeCaller の両方でバリアントコール
#   - 共通BAMから分岐し、下流解析は両パスで同一処理
#   - RNU4-2等の非コードRNA変異検出改善
#
# Structure:
#   Step 1: QC (共通)
#   Step 2: Parabricks fq2bam → 共通BAM作成
#   Step 3-DV: DeepVariant パス
#   Step 3-GATK: GATK HaplotypeCaller パス
#   Step 4-10: 両パスで同じ下流解析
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
SLIVAR_GNOMAD="/home/user/NGS/work/slivar/gnomad.hg38.genomes.v3.zip"
SLIVAR_JS="/home/user/NGS/work/slivar/slivar-functions.js"
CTR_BAM_DIR="/data/extradrive2/NGS/ctr/bam"
CTR_BAM_PATTERN="Macro_t2m_*.bqsr.bam"

#--- Docker設定 ---
PB_VERSION="4.6.0-1"
PB_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}"
GLNEXUS_IMAGE="ghcr.io/dnanexus-rnd/glnexus:v1.4.1"
DOCKER_MOUNT_PATHS="-v /home/user:/home/user -v /data:/data"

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
        VEP_DBNSFP_FIELDS="REVEL_score,CADD_phred,AlphaMissense_score,clinvar_clnsig,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt"
    fi

    # 遺伝子フィールド読み込み
    if [[ -f "$gene_file" ]]; then
        VEP_DBNSFP_GENE_FIELDS=$(cat "$gene_file")
    else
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
        OUTPUT_DIR) OUTPUT_DIR="$val1" ;;
        PED_FILE)   PED_FILE="$val1" ;;
        HPO_TERMS)  HPO_TERMS="$val1" ;;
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

#===============================================================================
#                           ディレクトリ作成
#===============================================================================

mkdir -p "$OUTPUT_DIR"/{fastp,bam,qc/{fastqc_raw,fastqc_clean,bam,vcf},summary}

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
echo " Trio Analysis Pipeline v4 (Dual Variant Caller)"
echo "==============================================================================="
echo "Proband: $PROBAND_ID"
echo "Father:  $FATHER_ID"
echo "Mother:  $MOTHER_ID"
echo "Output:  $OUTPUT_DIR"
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

    log_info "Aligning $ID with fq2bam..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun fq2bam \
        --ref "$REF" \
        --in-fq "$FQ1" "$FQ2" "@RG\tID:${ID}\tSM:${ID}\tPL:ILLUMINA\tPU:${ID}.1\tLB:${ID}" \
        --out-bam "$OUT_BAM" \
        --bwa-options "-M -T 30" \
        --num-gpus $NUM_GPUS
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

    log_info "Running DeepVariant on $ID..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun deepvariant \
        --ref "$REF" \
        --in-bam "$IN_BAM" \
        --out-variants "$OUT_GVCF" \
        --gvcf \
        --num-gpus $NUM_GPUS
}

step_3_deepvariant() {
    if ! $RUN_DEEPVARIANT; then log_info "Skipping DeepVariant path"; return; fi
    if should_skip "3dv"; then log_info "Skipping Step 3-DV"; return; fi
    log_step "Step 3-DV: DeepVariant Variant Calling"
    local start=$(start_timer)

    _run_deepvariant_only "$PROBAND_ID"
    _run_deepvariant_only "$FATHER_ID"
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

    local SCRATCH_DIR="$OUTPUT_DIR/deepvariant/merged/glnexus_tmp"
    rm -rf "$SCRATCH_DIR" 2>/dev/null || true
    mkdir -p "$SCRATCH_DIR"

    docker run --rm $DOCKER_MOUNT_PATHS \
        $GLNEXUS_IMAGE /usr/local/bin/glnexus_cli \
        --config DeepVariantWGS \
        --dir "$SCRATCH_DIR/glnexus_db" \
        "$OUTPUT_DIR/deepvariant/gvcf/${PROBAND_ID}.g.vcf.gz" \
        "$OUTPUT_DIR/deepvariant/gvcf/${FATHER_ID}.g.vcf.gz" \
        "$OUTPUT_DIR/deepvariant/gvcf/${MOTHER_ID}.g.vcf.gz" \
        | bcftools view - | bgzip -c > "$OUTPUT_DIR/deepvariant/merged/trio_merged.vcf.gz"

    tabix -p vcf "$OUTPUT_DIR/deepvariant/merged/trio_merged.vcf.gz"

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

    log_info "Running GATK HaplotypeCaller on $ID..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun haplotypecaller \
        --ref "$REF" \
        --in-bam "$IN_BAM" \
        --out-variants "$OUT_GVCF" \
        --gvcf \
        --num-gpus $NUM_GPUS
}

step_3_gatk() {
    if ! $RUN_GATK; then log_info "Skipping GATK path"; return; fi
    if should_skip "3gatk"; then log_info "Skipping Step 3-GATK"; return; fi
    log_step "Step 3-GATK: GATK HaplotypeCaller Variant Calling"
    local start=$(start_timer)

    _run_haplotypecaller "$PROBAND_ID"
    _run_haplotypecaller "$FATHER_ID"
    _run_haplotypecaller "$MOTHER_ID"

    local elapsed=$(end_timer $start)
    record_timing "3-GATK" "HaplotypeCaller" "$elapsed"
    log_done "Step 3-GATK completed in $(format_time $elapsed)"
}

step_4_joint_gatk() {
    if ! $RUN_GATK; then return; fi
    if should_skip "4gatk"; then log_info "Skipping Step 4-GATK"; return; fi
    log_step "Step 4-GATK: Joint Genotyping (GATK)"
    local start=$(start_timer)

    # CombineGVCFs + GenotypeGVCFs
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun genotypegvcf \
        --ref "$REF" \
        --in-gvcf "$OUTPUT_DIR/gatk/gvcf/${PROBAND_ID}.g.vcf.gz" \
        --in-gvcf "$OUTPUT_DIR/gatk/gvcf/${FATHER_ID}.g.vcf.gz" \
        --in-gvcf "$OUTPUT_DIR/gatk/gvcf/${MOTHER_ID}.g.vcf.gz" \
        --out-vcf "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz" \
        --num-gpus $NUM_GPUS

    tabix -p vcf "$OUTPUT_DIR/gatk/merged/trio_merged.vcf.gz"

    local elapsed=$(end_timer $start)
    record_timing "4-GATK" "GenotypeGVCFs" "$elapsed"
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
    log_info "[$CALLER] Step 5: Quality Filtering"
    local start=$(start_timer)

    # Normalize
    bcftools norm -m-both -f "$REF" --threads $BCFTOOLS_THREADS "$BASE_DIR/merged/trio_merged.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/merged/trio_normalized.vcf.gz"
    tabix -p vcf "$BASE_DIR/merged/trio_normalized.vcf.gz"

    # GQ20 パス (Strict)
    bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_STRICT" \
        "$BASE_DIR/merged/trio_normalized.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz"
    tabix -p vcf "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz"

    # GQ10 パス (Loose)
    bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/DP>=$MIN_DP && FORMAT/GQ>=$GQ_LOOSE" \
        "$BASE_DIR/merged/trio_normalized.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"
    tabix -p vcf "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz"

    # Allele balance filter (GQ20のみ)
    bcftools view --threads $BCFTOOLS_THREADS -i 'GT="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>/dev/null \
        | bcftools filter --threads $BCFTOOLS_THREADS -i "FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) >= $AB_MIN && FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) <= $AB_MAX" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" || true

    bcftools view --threads $BCFTOOLS_THREADS -i 'GT!="het"' "$BASE_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/merged/trio_nonhet.vcf.gz" || true

    # Index intermediate files for bcftools concat -a
    tabix -f -p vcf "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" 2>/dev/null || true
    tabix -f -p vcf "$BASE_DIR/merged/trio_nonhet.vcf.gz" 2>/dev/null || true

    bcftools concat --threads $BCFTOOLS_THREADS -a "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz" "$BASE_DIR/merged/trio_nonhet.vcf.gz" 2>/dev/null \
        | bcftools sort 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"
    tabix -f -p vcf "$BASE_DIR/merged/trio_quality_filtered.vcf.gz"

    rm -f "$BASE_DIR/merged/trio_het_ab_filtered.vcf.gz"* "$BASE_DIR/merged/trio_nonhet.vcf.gz"* 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "5-$CALLER" "Quality Filter ($CALLER)" "$elapsed"

    #--- Step 6: VEP FULL ---
    log_info "[$CALLER] Step 6: VEP FULL Annotation"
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

    vep --input_file "$BASE_DIR/merged/trio_quality_filtered.vcf.gz" \
        --output_file "$BASE_DIR/vep/trio_vep_full.vcf" \
        --format vcf --vcf --force_overwrite \
        --offline --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 --fork $VEP_FORK \
        --buffer_size 5000 \
        --everything --hgvs --symbol --canonical --mane \
        $VEP_PLUGINS $VEP_CUSTOM 2>/dev/null

    bgzip -f -@ $BGZIP_THREADS "$BASE_DIR/vep/trio_vep_full.vcf"
    tabix -p vcf "$BASE_DIR/vep/trio_vep_full.vcf.gz"

    elapsed=$(end_timer $start)
    record_timing "6-$CALLER" "VEP FULL ($CALLER)" "$elapsed"

    #--- Step 6B: VEP for GQ10 + ClinVar P/LP ---
    log_info "[$CALLER] Step 6B: VEP for GQ10 Path"
    start=$(start_timer)

    vep --input_file "$BASE_DIR/merged/trio_filtered_GQ10.vcf.gz" \
        --output_file "$BASE_DIR/vep/trio_vep_full_GQ10.vcf" \
        --format vcf --vcf --force_overwrite \
        --offline --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 --fork $VEP_FORK \
        --buffer_size 5000 \
        --everything --hgvs --symbol --canonical --mane \
        $VEP_PLUGINS $VEP_CUSTOM 2>/dev/null

    bgzip -f -@ $BGZIP_THREADS "$BASE_DIR/vep/trio_vep_full_GQ10.vcf"
    tabix -p vcf "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz"

    # ClinVar P/LP 抽出
    mkdir -p "$BASE_DIR/clinvar"
    bcftools view "$BASE_DIR/vep/trio_vep_full_GQ10.vcf.gz" 2>/dev/null \
        | grep -E "Pathogenic|Likely_pathogenic" \
        | bgzip -c > "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" || true
    tabix -p vcf "$BASE_DIR/clinvar/trio_clinvar_PLP.vcf.gz" 2>/dev/null || true

    elapsed=$(end_timer $start)
    record_timing "6B-$CALLER" "VEP GQ10 + ClinVar ($CALLER)" "$elapsed"

    #--- Step 7: AF Filter ---
    log_info "[$CALLER] Step 7: AF Filtering"
    start=$(start_timer)

    bcftools view --threads $BCFTOOLS_THREADS "$BASE_DIR/vep/trio_vep_full.vcf.gz" 2>/dev/null \
        | bcftools filter --threads $BCFTOOLS_THREADS -i "INFO/CSQ !~ 'gnomAD4.1_joint_POPMAX_AF' || (INFO/CSQ ~ 'gnomAD4.1_joint_POPMAX_AF' && INFO/CSQ !~ 'gnomAD4.1_joint_POPMAX_AF=[0-9.]*[1-9]')" 2>/dev/null \
        | bgzip -c -@ $BGZIP_THREADS > "$BASE_DIR/vep/trio_af_filtered.vcf.gz"
    tabix -p vcf "$BASE_DIR/vep/trio_af_filtered.vcf.gz"

    elapsed=$(end_timer $start)
    record_timing "7-$CALLER" "AF Filter ($CALLER)" "$elapsed"

    #--- Step 8: Slivar ---
    if [[ -f "$PED_FILE" ]]; then
        log_info "[$CALLER] Step 8: Slivar Inheritance Analysis"
        start=$(start_timer)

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

        # Compress
        for f in "$BASE_DIR/slivar"/*.vcf; do
            [[ -f "$f" ]] && bgzip -f "$f" && tabix -p vcf "${f}.gz"
        done

        elapsed=$(end_timer $start)
        record_timing "8-$CALLER" "Slivar ($CALLER)" "$elapsed"
    fi

    #--- Step 9: Exomiser ---
    if [[ -n "$HPO_TERMS" ]]; then
        log_info "[$CALLER] Step 9: Exomiser"
        start=$(start_timer)

        activate_conda "$CONDA_ENV_EXOMISER"

        cat > "$BASE_DIR/exomiser/exomiser_config.yml" << EXOMISER_EOF
analysis:
  genomeAssembly: hg38
  vcf: $BASE_DIR/vep/trio_vep_full.vcf.gz
  ped: $PED_FILE
  proband: $PROBAND_ID
  hpoIds: [$(echo "$HPO_TERMS" | sed 's/,/", "/g' | sed 's/^/"/' | sed 's/$/"/' )]
  inheritanceModes:
    - AUTOSOMAL_DOMINANT
    - AUTOSOMAL_RECESSIVE
    - X_RECESSIVE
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
  outputFileName: ${PROBAND_ID}_exomiser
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

    # コントロールBAM確認
    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -9 | tr '\n' ' ')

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

    # Step 10-11: 共通処理
    step_10_cnvkit
    step_11_multiqc

    # サマリー出力
    echo ""
    echo "==============================================================================="
    echo " Pipeline Completed!"
    echo "==============================================================================="
    echo "Output directory: $OUTPUT_DIR"
    echo ""
    echo "Results:"
    if $RUN_DEEPVARIANT; then
        echo "  DeepVariant: $OUTPUT_DIR/deepvariant/"
    fi
    if $RUN_GATK; then
        echo "  GATK:        $OUTPUT_DIR/gatk/"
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
