#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline v3: Modular Design
#
# Version: 3.0 (モジュール化・設定分離版)
#
# Usage: ./run_trio_pipeline_v3.sh <config_file>
#
# Features:
#   - 設定セクション集約: すべてのパラメータを先頭で管理
#   - モジュール化: 各ステップを独立関数化
#   - スキップ機能: SKIP_STEPS で任意のステップをスキップ可能
#   - 再実行機能: RESUME_FROM で途中から再開可能
#   - エラーハンドリング: 各ステップで詳細なログ出力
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

#--- リソース設定 ---
VEP_FORK=2                       # VEP並列数 (RAM < 64GB: 2, RAM >= 64GB: 4)
FASTQC_THREADS=8                 # FastQCスレッド数
FASTP_THREADS=8                  # fastpスレッド数
CNVKIT_THREADS=4                 # CNVkitスレッド数
NUM_GPUS=1                       # Parabricks GPU数

#--- リファレンスファイル ---
REF="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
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
CONDA_ENV_VEP="vep_clean"
CONDA_ENV_EXOMISER="exomiser"
CONDA_ENV_CNVKIT="cnvkit"
CONDA_ENV_SLIVAR="slivar_env"

#--- フィルタ閾値 ---
# Quality Filter
MIN_DP=10                        # 最小深度
GQ_STRICT=20                     # GQ閾値 (メイン解析用)
GQ_LOOSE=10                      # GQ閾値 (ClinVar P/LP用)
AB_MIN=0.25                      # Allele Balance 下限
AB_MAX=0.75                      # Allele Balance 上限

# AF Filter
AF_GNOMAD_MAX=0.01               # gnomAD POPMAX AF
AF_NHOMALT_MAX=1                 # gnomAD nhomalt
AF_REGENERON_MAX=0.01            # Regeneron AF

# Color Thresholds (Excel)
SPLICEAI_THRESHOLD=0.7           # SpliceAI スコア閾値
ALPHAMISSENSE_THRESHOLD=0.9      # AlphaMissense スコア閾値

#--- VEP dbNSFP フィールド ---
VEP_DBNSFP_FIELDS="REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,RegeneronME_ALL_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred"

#--- Exomiser設定 ---
EXOMISER_FREQ_MAX=1.0            # 最大頻度 (1.0 = 100%)
EXOMISER_NUM_GENES=50            # 出力遺伝子数

#===============================================================================
#                           ユーティリティ関数
#===============================================================================

# 色付きログ出力
log_info()  { echo -e "\033[34m[INFO]\033[0m $1"; }
log_step()  { echo -e "\n\033[32m=== $1 ===\033[0m"; }
log_warn()  { echo -e "\033[33m[WARN]\033[0m $1"; }
log_error() { echo -e "\033[31m[ERROR]\033[0m $1"; }
log_done()  { echo -e "\033[32m[DONE]\033[0m $1"; }

# タイミング関数
start_timer() { echo $(date +%s); }
end_timer() {
    local start=$1
    local end=$(date +%s)
    local elapsed=$((end - start))
    echo $elapsed
}
format_time() {
    local secs=$1
    printf "%02d:%02d:%02d" $((secs/3600)) $((secs%3600/60)) $((secs%60))
}

# ステップスキップ判定
should_skip() {
    local step=$1
    if [[ -n "$RESUME_FROM" ]]; then
        # RESUME_FROM より前のステップはスキップ
        local resume_num=$(echo "$RESUME_FROM" | sed 's/[a-zA-Z]//g')
        local step_num=$(echo "$step" | sed 's/[a-zA-Z]//g')
        if (( step_num < resume_num )); then
            return 0  # スキップ
        fi
    fi
    if [[ "$SKIP_STEPS" == *"$step"* ]]; then
        return 0  # スキップ
    fi
    return 1  # 実行
}

# Conda環境切り替え
activate_conda() {
    local env=$1
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate "$env"
    log_info "Activated conda environment: $env"
}

# バリアント数取得
count_variants() {
    local vcf=$1
    bcftools view -H "$vcf" 2>/dev/null | wc -l
}

# タイミング記録
record_timing() {
    local step=$1
    local description=$2
    local seconds=$3
    echo -e "${step}\t${description}\t${seconds}" >> "$TIMING_FILE"
}

#===============================================================================
#                           ステップ関数
#===============================================================================

#--- Step 1a: FastQC (raw) ---
step_1a_fastqc_raw() {
    if should_skip "1a"; then log_info "Skipping Step 1a"; return; fi
    log_step "Step 1a: FastQC on raw FASTQ"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t $FASTQC_THREADS \
        "$PROBAND_FQ1" "$PROBAND_FQ2" \
        "$FATHER_FQ1" "$FATHER_FQ2" \
        "$MOTHER_FQ1" "$MOTHER_FQ2" 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "1a" "FastQC (raw)" "$elapsed"
    log_done "Step 1a completed in $(format_time $elapsed)"
}

# fastp helper function
_run_fastp() {
    local ID=$1 FQ1=$2 FQ2=$3
    log_info "Processing $ID..."
    fastp \
        -i "$FQ1" -I "$FQ2" \
        -o "$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz" \
        -O "$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz" \
        -h "$OUTPUT_DIR/fastp/${ID}_fastp.html" \
        -j "$OUTPUT_DIR/fastp/${ID}_fastp.json" \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 40 \
        --length_required 50 \
        --thread $FASTP_THREADS
}

#--- Step 1b: fastp ---
step_1b_fastp() {
    if should_skip "1b"; then log_info "Skipping Step 1b"; return; fi
    log_step "Step 1b: fastp QC"
    local start=$(start_timer)

    _run_fastp "$PROBAND_ID" "$PROBAND_FQ1" "$PROBAND_FQ2"
    _run_fastp "$FATHER_ID" "$FATHER_FQ1" "$FATHER_FQ2"
    _run_fastp "$MOTHER_ID" "$MOTHER_FQ1" "$MOTHER_FQ2"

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

# DeepVariant helper function
_run_deepvariant() {
    local ID=$1
    local FQ1="$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
    local FQ2="$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"
    local OUT_BAM="$OUTPUT_DIR/bam/${ID}.bam"
    local OUT_GVCF="$OUTPUT_DIR/gvcf/${ID}.g.vcf.gz"

    log_info "Processing $ID..."
    docker run --rm --gpus all $DOCKER_MOUNT_PATHS \
        $PB_IMAGE pbrun deepvariant_germline \
        --ref "$REF" \
        --in-fq "$FQ1" "$FQ2" "@RG\tID:${ID}\tSM:${ID}\tPL:ILLUMINA\tPU:${ID}.1\tLB:${ID}" \
        --out-bam "$OUT_BAM" \
        --out-variants "$OUT_GVCF" \
        --gvcf \
        --bwa-options "-M -T 30" \
        --num-gpus $NUM_GPUS
}

#--- Step 2: Parabricks DeepVariant ---
step_2_deepvariant() {
    if should_skip "2"; then log_info "Skipping Step 2"; return; fi
    log_step "Step 2: Parabricks DeepVariant (GPU)"
    local start=$(start_timer)

    _run_deepvariant "$PROBAND_ID"
    _run_deepvariant "$FATHER_ID"
    _run_deepvariant "$MOTHER_ID"

    local elapsed=$(end_timer $start)
    record_timing "2" "DeepVariant (GPU)" "$elapsed"
    log_done "Step 2 completed in $(format_time $elapsed)"
}

# BAM QC helper function
_run_bam_qc() {
    local ID=$1
    local BAM="$OUTPUT_DIR/bam/${ID}.bam"
    local QC_DIR="$OUTPUT_DIR/qc/bam"

    samtools flagstat "$BAM" > "$QC_DIR/${ID}_flagstat.txt"
    samtools stats "$BAM" > "$QC_DIR/${ID}_stats.txt"
    samtools idxstats "$BAM" > "$QC_DIR/${ID}_idxstats.txt"

    local MAPPED=$(grep "mapped (" "$QC_DIR/${ID}_flagstat.txt" | head -1 | cut -d' ' -f1)
    local TOTAL=$(grep "in total" "$QC_DIR/${ID}_flagstat.txt" | cut -d' ' -f1)
    local PCT=$(echo "scale=2; $MAPPED * 100 / $TOTAL" | bc)
    log_info "$ID: $MAPPED / $TOTAL reads mapped ($PCT%)"
}

#--- Step 2b: BAM QC ---
step_2b_bam_qc() {
    if should_skip "2b"; then log_info "Skipping Step 2b"; return; fi
    log_step "Step 2b: BAM QC"
    local start=$(start_timer)

    _run_bam_qc "$PROBAND_ID"
    _run_bam_qc "$FATHER_ID"
    _run_bam_qc "$MOTHER_ID"

    local elapsed=$(end_timer $start)
    record_timing "2b" "BAM QC" "$elapsed"
    log_done "Step 2b completed in $(format_time $elapsed)"
}

#--- Step 3: GLnexus merge ---
step_3_glnexus() {
    if should_skip "3"; then log_info "Skipping Step 3"; return; fi
    log_step "Step 3: GLnexus Joint Genotyping"
    local start=$(start_timer)

    SCRATCH_DIR="$OUTPUT_DIR/merged/glnexus_tmp"
    docker run --rm -v "$OUTPUT_DIR/merged:/data" alpine rm -rf /data/glnexus_tmp 2>/dev/null || true
    mkdir -p "$SCRATCH_DIR"

    docker run --rm $DOCKER_MOUNT_PATHS \
        $GLNEXUS_IMAGE /usr/local/bin/glnexus_cli \
        --config DeepVariantWGS \
        --dir "$SCRATCH_DIR/glnexus_db" \
        "$OUTPUT_DIR/gvcf/${PROBAND_ID}.g.vcf.gz" \
        "$OUTPUT_DIR/gvcf/${FATHER_ID}.g.vcf.gz" \
        "$OUTPUT_DIR/gvcf/${MOTHER_ID}.g.vcf.gz" \
        | bcftools view - | bgzip -c > "$OUTPUT_DIR/merged/trio_merged.vcf.gz"

    tabix -p vcf "$OUTPUT_DIR/merged/trio_merged.vcf.gz"
    bcftools stats "$OUTPUT_DIR/merged/trio_merged.vcf.gz" > "$OUTPUT_DIR/qc/vcf/trio_merged_stats.txt" 2>/dev/null

    VARIANTS_MERGED=$(count_variants "$OUTPUT_DIR/merged/trio_merged.vcf.gz")
    log_info "Variants after merge: $VARIANTS_MERGED"

    local elapsed=$(end_timer $start)
    record_timing "3" "GLnexus merge" "$elapsed"
    log_done "Step 3 completed in $(format_time $elapsed)"
}

#--- Step 4: Quality Filtering (Dual-Tier) ---
step_4_quality_filter() {
    if should_skip "4"; then log_info "Skipping Step 4"; return; fi
    log_step "Step 4: Quality Filtering (Dual-Tier: GQ>$GQ_STRICT + GQ>$GQ_LOOSE)"
    local start=$(start_timer)

    # Normalize
    NORMALIZED_VCF="$OUTPUT_DIR/merged/trio_normalized.vcf.gz"
    bcftools norm -m -both -f "$REF" "$OUTPUT_DIR/merged/trio_merged.vcf.gz" 2>/dev/null | \
        bgzip -c > "$NORMALIZED_VCF"
    tabix -p vcf "$NORMALIZED_VCF"

    # GQ20 path (strict)
    log_info "[GQ$GQ_STRICT Path] Applying DP>$MIN_DP, GQ>$GQ_STRICT filter..."
    bcftools view -i "MIN(FMT/DP)>$MIN_DP && MIN(FMT/GQ)>$GQ_STRICT" "$NORMALIZED_VCF" \
        -Oz -o "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_STRICT}.vcf.gz"
    tabix -p vcf "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_STRICT}.vcf.gz"
    VARIANTS_GQ_STRICT=$(count_variants "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_STRICT}.vcf.gz")

    # GQ10 path (loose)
    log_info "[GQ$GQ_LOOSE Path] Applying DP>$MIN_DP, GQ>$GQ_LOOSE filter..."
    bcftools view -i "MIN(FMT/DP)>$MIN_DP && MIN(FMT/GQ)>$GQ_LOOSE" "$NORMALIZED_VCF" \
        -Oz -o "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_LOOSE}.vcf.gz"
    tabix -p vcf "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_LOOSE}.vcf.gz"
    VARIANTS_GQ_LOOSE=$(count_variants "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_LOOSE}.vcf.gz")

    rm -f "$NORMALIZED_VCF" "${NORMALIZED_VCF}.tbi"

    # Quality filter (no-call + Allele Balance)
    apply_quality_filter "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_STRICT}.vcf.gz" \
        "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_STRICT}.vcf" "GQ$GQ_STRICT"
    bgzip -f "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_STRICT}.vcf"
    tabix -f -p vcf "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_STRICT}.vcf.gz"
    VARIANTS_QUALITY_GQ_STRICT=$(count_variants "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_STRICT}.vcf.gz")

    apply_quality_filter "$OUTPUT_DIR/merged/trio_filtered_GQ${GQ_LOOSE}.vcf.gz" \
        "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_LOOSE}.vcf" "GQ$GQ_LOOSE"
    bgzip -f "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_LOOSE}.vcf"
    tabix -f -p vcf "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_LOOSE}.vcf.gz"
    VARIANTS_QUALITY_GQ_LOOSE=$(count_variants "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_LOOSE}.vcf.gz")

    # Legacy compatibility
    cp "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_STRICT}.vcf.gz" "$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz"
    cp "$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_STRICT}.vcf.gz.tbi" "$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz.tbi"

    log_info "GQ$GQ_STRICT path: $VARIANTS_GQ_STRICT -> $VARIANTS_QUALITY_GQ_STRICT"
    log_info "GQ$GQ_LOOSE path: $VARIANTS_GQ_LOOSE -> $VARIANTS_QUALITY_GQ_LOOSE"

    local elapsed=$(end_timer $start)
    record_timing "4" "Quality Filtering" "$elapsed"
    log_done "Step 4 completed in $(format_time $elapsed)"
}

# Quality filter helper function
apply_quality_filter() {
    local INPUT_VCF="$1"
    local OUTPUT_VCF="$2"
    local LABEL="$3"

    python3 << PYEOF
import gzip

input_vcf = "${INPUT_VCF}"
output_vcf = "${OUTPUT_VCF}"
label = "${LABEL}"
ab_min = ${AB_MIN}
ab_max = ${AB_MAX}

def check_allele_balance(gt, ad_str):
    if gt not in ['0/1', '1/0']:
        return True
    try:
        ads = [int(x) for x in ad_str.split(',')]
        if len(ads) < 2:
            return True
        ref, alt = ads[0], ads[1]
        total_depth = ref + alt
        if total_depth == 0:
            return False
        ab = alt / total_depth
        return ab_min <= ab <= ab_max
    except:
        return True

total = passed = 0
with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            fout.write(line)
            continue
        total += 1
        cols = line.strip().split('\t')
        fmt = cols[8].split(':')
        gt_idx = fmt.index('GT')
        ad_idx = fmt.index('AD') if 'AD' in fmt else -1

        keep = True
        for i in range(9, min(12, len(cols))):
            sample = cols[i].split(':')
            gt = sample[gt_idx]
            if '.' in gt:
                keep = False
                break
            if ad_idx >= 0 and len(sample) > ad_idx:
                if not check_allele_balance(gt, sample[ad_idx]):
                    keep = False
                    break

        if keep:
            fout.write(line)
            passed += 1

print(f"  [{label}] Quality filter: {total} -> {passed}")
PYEOF
}

#--- Step 5: VEP FULL (GQ Strict path) ---
step_5_vep_full() {
    if should_skip "5"; then log_info "Skipping Step 5"; return; fi
    log_step "Step 5: VEP FULL Annotation (dbNSFP + SpliceAI + HGMD)"
    log_warn "Memory usage: --fork $VEP_FORK"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_VEP"

    INPUT_FOR_VEP="$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz"
    VEP_FULL_OUTPUT="$OUTPUT_DIR/vep/trio_vep_full.vcf"

    vep \
        --input_file "$INPUT_FOR_VEP" \
        --output_file "$VEP_FULL_OUTPUT" \
        --vcf --cache --offline \
        --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --force_overwrite \
        --symbol --biotype --numbers --hgvs --mane --pick \
        --plugin dbNSFP,"$DBNSFP",$VEP_DBNSFP_FIELDS \
        --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
        --custom "${HGMD_VCF}",HGMD,vcf,exact,0,CLASS,GENE,DNA,PROT,PHEN,RANKSCORE \
        --fork $VEP_FORK

    VEP_FULL_VCF="$OUTPUT_DIR/vep/trio_vep_full.vcf.gz"
    bgzip -c "$VEP_FULL_OUTPUT" > "$VEP_FULL_VCF"
    tabix -p vcf "$VEP_FULL_VCF"
    rm -f "$VEP_FULL_OUTPUT"

    VARIANTS_VEP=$(count_variants "$VEP_FULL_VCF")
    log_info "VEP FULL completed: $VARIANTS_VEP variants"

    local elapsed=$(end_timer $start)
    record_timing "5" "VEP FULL (GQ$GQ_STRICT)" "$elapsed"
    log_done "Step 5 completed in $(format_time $elapsed)"
}

#--- Step 5B: VEP FULL (GQ Loose path) + ClinVar P/LP ---
step_5b_vep_clinvar() {
    if should_skip "5B"; then log_info "Skipping Step 5B"; return; fi
    log_step "Step 5B: VEP FULL (GQ$GQ_LOOSE) + ClinVar P/LP Extraction"
    local start=$(start_timer)

    mkdir -p "$OUTPUT_DIR/clinvar"
    activate_conda "$CONDA_ENV_VEP"

    GQ10_INPUT="$OUTPUT_DIR/merged/trio_quality_filtered_GQ${GQ_LOOSE}.vcf.gz"
    GQ10_VEP_OUTPUT="$OUTPUT_DIR/vep/trio_vep_full_GQ${GQ_LOOSE}.vcf"

    vep \
        --input_file "$GQ10_INPUT" \
        --output_file "$GQ10_VEP_OUTPUT" \
        --vcf --cache --offline \
        --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --force_overwrite \
        --symbol --biotype --numbers --hgvs --mane --pick \
        --plugin dbNSFP,"$DBNSFP",$VEP_DBNSFP_FIELDS \
        --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
        --custom "${HGMD_VCF}",HGMD,vcf,exact,0,CLASS,GENE,DNA,PROT,PHEN,RANKSCORE \
        --fork $VEP_FORK

    GQ10_VEP_VCF="$OUTPUT_DIR/vep/trio_vep_full_GQ${GQ_LOOSE}.vcf.gz"
    bgzip -c "$GQ10_VEP_OUTPUT" > "$GQ10_VEP_VCF"
    tabix -p vcf "$GQ10_VEP_VCF"
    rm -f "$GQ10_VEP_OUTPUT"

    # Extract ClinVar P/LP
    extract_clinvar_plp "$GQ10_VEP_VCF"

    local elapsed=$(end_timer $start)
    record_timing "5B" "VEP FULL (GQ$GQ_LOOSE) + ClinVar" "$elapsed"
    log_done "Step 5B completed in $(format_time $elapsed)"
}

# ClinVar P/LP extraction helper
extract_clinvar_plp() {
    local INPUT_VCF="$1"
    local OUTPUT_VCF="$OUTPUT_DIR/clinvar/trio_clinvar_PLP.vcf"
    local OUTPUT_TSV="$OUTPUT_DIR/clinvar/${PROBAND_ID}_clinvar_PLP.tsv"

    python3 << PYEOF
import gzip
import re

input_vcf = "$INPUT_VCF"
output_vcf = "$OUTPUT_VCF"
output_tsv = "$OUTPUT_TSV"
proband_id = "$PROBAND_ID"
father_id = "$FATHER_ID"
mother_id = "$MOTHER_ID"

plp_keywords = ['Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic']
key_fields = ['SYMBOL', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
              'clinvar_clnsig', 'clinvar_trait', 'REVEL_score', 'CADD_phred',
              'gnomAD4.1_joint_POPMAX_AF', 'HGMD_CLASS', 'HGMD_PHEN']

csq_format = None
field_indices = {}
plp_variants = []

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('##INFO=<ID=CSQ'):
            match = re.search(r'Format: ([^"]+)', line)
            if match:
                csq_format = match.group(1).split('|')
                for i, field in enumerate(csq_format):
                    field_indices[field] = i
            fout.write(line)
            continue

        if line.startswith('#'):
            fout.write(line)
            continue

        cols = line.strip().split('\t')
        chrom, pos, vid, ref, alt = cols[0:5]
        info = cols[7]

        csq_match = re.search(r'CSQ=([^;]+)', info)
        if not csq_match:
            continue

        csq_values = {}
        is_plp = False

        for transcript in csq_match.group(1).split(','):
            values = transcript.split('|')
            clnsig_idx = field_indices.get('clinvar_clnsig', -1)
            if clnsig_idx >= 0 and clnsig_idx < len(values):
                clnsig = values[clnsig_idx]
                if any(kw in clnsig for kw in plp_keywords):
                    is_plp = True
                    for field in key_fields:
                        idx = field_indices.get(field, -1)
                        if idx >= 0 and idx < len(values):
                            csq_values[field] = values[idx] if values[idx] else '.'
                    break

        if is_plp:
            fout.write(line)

            # Parse genotypes
            fmt = cols[8].split(':') if len(cols) > 8 else []
            samples = []
            for i in range(9, min(12, len(cols))):
                sample_data = cols[i].split(':')
                gt = sample_data[fmt.index('GT')] if 'GT' in fmt else '.'
                samples.append(gt)

            plp_variants.append({
                'CHROM': chrom, 'POS': pos, 'REF': ref, 'ALT': alt,
                f'GT_{proband_id}': samples[0] if samples else '.',
                f'GT_{father_id}': samples[1] if len(samples) > 1 else '.',
                f'GT_{mother_id}': samples[2] if len(samples) > 2 else '.',
                **csq_values
            })

if plp_variants:
    columns = list(plp_variants[0].keys())
    with open(output_tsv, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in plp_variants:
            f.write('\t'.join(str(row.get(c, '.')) for c in columns) + '\n')

print(f"  ClinVar P/LP: {len(plp_variants)} variants extracted")
PYEOF

    if [[ -f "$OUTPUT_VCF" && -s "$OUTPUT_VCF" ]]; then
        bgzip -f "$OUTPUT_VCF"
        tabix -f -p vcf "${OUTPUT_VCF}.gz"
        CLINVAR_PLP_COUNT=$(count_variants "${OUTPUT_VCF}.gz")
    else
        CLINVAR_PLP_COUNT=0
    fi
}

#--- Step 6A: Exomiser ---
step_6a_exomiser() {
    if should_skip "6A"; then log_info "Skipping Step 6A"; return; fi
    log_step "Step 6A: Exomiser (AFフィルタなし)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_EXOMISER"

    HPO_YAML=$(echo "$HPO_TERMS" | sed "s/,/', '/g" | sed "s/^/['/;s/$/']/" )

    cat > "$OUTPUT_DIR/exomiser/analysis.yml" << EXOYML
analysis:
    genomeAssembly: hg38
    vcf: $VEP_FULL_VCF
    ped: $PED_FILE
    proband: $PROBAND_ID
    hpoIds: $HPO_YAML
    analysisMode: PASS_ONLY
    inheritanceModes: {
        AUTOSOMAL_DOMINANT: 0.1,
        AUTOSOMAL_RECESSIVE_COMP_HET: 2.0,
        AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1,
        X_DOMINANT: 0.1,
        X_RECESSIVE_COMP_HET: 2.0,
        X_RECESSIVE_HOM_ALT: 0.1,
        MITOCHONDRIAL: 0.2
    }
    frequencySources: [
        THOUSAND_GENOMES, TOPMED, UK10K,
        ESP_AFRICAN_AMERICAN, ESP_EUROPEAN_AMERICAN, ESP_ALL,
        EXAC_AFRICAN_INC_AFRICAN_AMERICAN, EXAC_AMERICAN, EXAC_SOUTH_ASIAN,
        EXAC_EAST_ASIAN, EXAC_FINNISH, EXAC_NON_FINNISH_EUROPEAN, EXAC_OTHER,
        GNOMAD_E_AFR, GNOMAD_E_AMR, GNOMAD_E_EAS, GNOMAD_E_FIN,
        GNOMAD_E_NFE, GNOMAD_E_OTH, GNOMAD_E_SAS,
        GNOMAD_G_AFR, GNOMAD_G_AMR, GNOMAD_G_EAS, GNOMAD_G_FIN,
        GNOMAD_G_NFE, GNOMAD_G_OTH, GNOMAD_G_SAS
    ]
    pathogenicitySources: [REVEL, MVP, POLYPHEN, MUTATION_TASTER, SIFT]
    steps: [
        {variantEffectFilter: {
            remove: [
                FIVE_PRIME_UTR_EXON_VARIANT, FIVE_PRIME_UTR_INTRON_VARIANT,
                THREE_PRIME_UTR_EXON_VARIANT, THREE_PRIME_UTR_INTRON_VARIANT,
                NON_CODING_TRANSCRIPT_EXON_VARIANT, NON_CODING_TRANSCRIPT_INTRON_VARIANT,
                CODING_TRANSCRIPT_INTRON_VARIANT, UPSTREAM_GENE_VARIANT,
                DOWNSTREAM_GENE_VARIANT, INTERGENIC_VARIANT, REGULATORY_REGION_VARIANT
            ]
        }},
        {frequencyFilter: {maxFrequency: $EXOMISER_FREQ_MAX}},
        {pathogenicityFilter: {keepNonPathogenic: true}},
        {inheritanceFilter: {}},
        {omimPrioritiser: {}},
        {hiPhivePrioritiser: {}}
    ]
outputOptions:
    outputContributingVariantsOnly: false
    numGenes: $EXOMISER_NUM_GENES
    outputFormats: [HTML, TSV_GENE, TSV_VARIANT, JSON, VCF]
    outputPrefix: $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser
EXOYML

    pushd "$EXOMISER_DIR" > /dev/null
    java -Xms4g -Xmx16g -jar "$EXOMISER_JAR" \
        --analysis "$OUTPUT_DIR/exomiser/analysis.yml" \
        --spring.config.location="$EXOMISER_DIR/application.properties" 2>&1 | tail -20
    popd > /dev/null

    local elapsed=$(end_timer $start)
    record_timing "6A" "Exomiser" "$elapsed"
    log_done "Step 6A completed in $(format_time $elapsed)"
}

#--- Step 6B: AF Filtering ---
step_6b_af_filter() {
    if should_skip "6B"; then log_info "Skipping Step 6B"; return; fi
    log_step "Step 6B: AF Filtering (gnomAD < $AF_GNOMAD_MAX)"
    local start=$(start_timer)

    AF_FILTERED_VCF="$OUTPUT_DIR/vep/trio_af_filtered.vcf"

    python3 << PYEOF
import gzip
import re

input_vcf = "$VEP_FULL_VCF"
output_vcf = "$AF_FILTERED_VCF"

filter_conditions = {
    'gnomAD4.1_joint_POPMAX_AF': $AF_GNOMAD_MAX,
    'gnomAD4.1_joint_nhomalt': $AF_NHOMALT_MAX,
    'RegeneronME_ALL_AF': $AF_REGENERON_MAX
}

csq_indices = {}
total_count = passed_count = 0

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('##INFO=<ID=CSQ'):
            desc_start = line.find('Format: ') + 8
            desc_end = line.find('">')
            csq_fields = line[desc_start:desc_end].split('|')
            for i, field in enumerate(csq_fields):
                if field in filter_conditions:
                    csq_indices[field] = i
            fout.write(line)
            continue

        if line.startswith('#'):
            fout.write(line)
            continue

        total_count += 1
        cols = line.strip().split('\t')
        info = cols[7]

        csq_data = None
        for part in info.split(';'):
            if part.startswith('CSQ='):
                csq_data = part[4:]
                break

        if not csq_data:
            fout.write(line)
            passed_count += 1
            continue

        keep = True
        for transcript in csq_data.split(','):
            values = transcript.split('|')
            for field, threshold in filter_conditions.items():
                if field not in csq_indices:
                    continue
                idx = csq_indices[field]
                if idx >= len(values):
                    continue
                val = values[idx]
                if val and val != '.':
                    try:
                        if float(val) >= threshold:
                            keep = False
                            break
                    except ValueError:
                        pass
            if not keep:
                break

        if keep:
            fout.write(line)
            passed_count += 1

print(f"  AF Filter: {total_count} -> {passed_count} variants")
PYEOF

    bgzip -f "$AF_FILTERED_VCF"
    tabix -f -p vcf "${AF_FILTERED_VCF}.gz"
    VARIANTS_AF=$(count_variants "${AF_FILTERED_VCF}.gz")

    local elapsed=$(end_timer $start)
    record_timing "6B" "AF Filtering" "$elapsed"
    log_done "Step 6B completed in $(format_time $elapsed)"
}

#--- Step 7: Slivar ---
step_7_slivar() {
    if should_skip "7"; then log_info "Skipping Step 7"; return; fi
    log_step "Step 7: Slivar Inheritance Analysis"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_SLIVAR"

    SLIVAR_DIR="$OUTPUT_DIR/slivar"
    AF_FILTERED_VCF_GZ="${AF_FILTERED_VCF}.gz"

    # De novo
    log_info "Running de novo detection..."
    slivar expr --vcf "$AF_FILTERED_VCF_GZ" --ped "$PED_FILE" -g "$SLIVAR_GNOMAD" --js "$SLIVAR_JS" \
        --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
        --trio "denovo:denovo(kid, mom, dad)" --pass-only \
        -o "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf" 2>/dev/null || true

    # AR Homozygous
    log_info "Running AR homozygous detection..."
    slivar expr --vcf "$AF_FILTERED_VCF_GZ" --ped "$PED_FILE" -g "$SLIVAR_GNOMAD" --js "$SLIVAR_JS" \
        --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
        --trio "ar_hom:recessive(kid, mom, dad)" --pass-only \
        -o "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf" 2>/dev/null || true

    # Compound heterozygous
    log_info "Running compound heterozygous detection..."
    slivar compound-hets --vcf "$AF_FILTERED_VCF_GZ" --ped "$PED_FILE" \
        -o "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf" 2>/dev/null || true

    # X-linked
    log_info "Running X-linked detection..."
    slivar expr --vcf "$AF_FILTERED_VCF_GZ" --ped "$PED_FILE" -g "$SLIVAR_GNOMAD" --js "$SLIVAR_JS" \
        --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
        --trio "x_linked:x_linked_recessive(kid, mom, dad)" --pass-only \
        -o "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf" 2>/dev/null || true

    # Compress results
    for vcf in "$SLIVAR_DIR"/*.vcf; do
        [[ -f "$vcf" ]] && bgzip -f "$vcf" && tabix -f -p vcf "${vcf}.gz"
    done

    # Count results
    DENOVO_COUNT=$(count_variants "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf.gz" 2>/dev/null || echo 0)
    AR_HOMO_COUNT=$(count_variants "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf.gz" 2>/dev/null || echo 0)
    COMP_HET_COUNT=$(count_variants "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf.gz" 2>/dev/null || echo 0)
    X_LINKED_COUNT=$(count_variants "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf.gz" 2>/dev/null || echo 0)

    log_info "De novo: $DENOVO_COUNT, AR Homo: $AR_HOMO_COUNT, Compound Het: $COMP_HET_COUNT, X-linked: $X_LINKED_COUNT"

    local elapsed=$(end_timer $start)
    record_timing "7" "Slivar" "$elapsed"
    log_done "Step 7 completed in $(format_time $elapsed)"
}

#--- Step 8: Excel Output ---
step_8_excel() {
    if should_skip "8"; then log_info "Skipping Step 8"; return; fi
    log_step "Step 8: Excel Output (カラーマーカー付き)"
    local start=$(start_timer)

    EXCEL_DIR="$OUTPUT_DIR/excel"

    python3 << PYEOF
import gzip
import re
import os

try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Border, Side
    from openpyxl.utils import get_column_letter
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False
    print("  Warning: openpyxl not installed")

input_vcf = "${AF_FILTERED_VCF}.gz"
output_dir = "$EXCEL_DIR"
proband_id = "$PROBAND_ID"
father_id = "$FATHER_ID"
mother_id = "$MOTHER_ID"
spliceai_threshold = $SPLICEAI_THRESHOLD
am_threshold = $ALPHAMISSENSE_THRESHOLD

# Colors
COLOR_RED = "FFCCCB"      # ClinVar P/LP
COLOR_ORANGE = "FFD699"   # SpliceAI
COLOR_PURPLE = "E6CCFF"   # AlphaMissense

key_fields = [
    'SYMBOL', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
    'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'gnomAD4.1_joint_POPMAX_AF', 'clinvar_clnsig', 'clinvar_trait',
    'HGMD_CLASS', 'HGMD_PHEN'
]

csq_format = None
field_indices = {}
rows = []

with gzip.open(input_vcf, 'rt') as f_in:
    for line in f_in:
        if line.startswith('##INFO=<ID=CSQ'):
            match = re.search(r'Format: ([^"]+)', line)
            if match:
                csq_format = match.group(1).split('|')
                for i, field in enumerate(csq_format):
                    field_indices[field] = i
            continue
        if line.startswith('#'):
            continue

        cols = line.strip().split('\t')
        chrom, pos, vid, ref, alt = cols[0:5]

        # Parse samples
        fmt = cols[8].split(':') if len(cols) > 8 else []
        samples = []
        for i in range(9, min(12, len(cols))):
            sample_data = cols[i].split(':')
            sample_dict = {f: sample_data[j] if j < len(sample_data) else '.' for j, f in enumerate(fmt)}
            samples.append(sample_dict)

        # Inheritance
        inheritance = '.'
        if len(samples) >= 3:
            gt_p, gt_f, gt_m = samples[0].get('GT', '.'), samples[1].get('GT', '.'), samples[2].get('GT', '.')
            if '1' in gt_p:
                if gt_f in ['0/0', '0|0'] and gt_m in ['0/0', '0|0']:
                    inheritance = 'de_novo'
                elif gt_p in ['1/1', '1|1'] and '1' in gt_f and '1' in gt_m:
                    inheritance = 'AR_hom'

        # Extract CSQ
        csq_values = {f: '.' for f in key_fields}
        csq_match = re.search(r'CSQ=([^;]+)', cols[7])
        if csq_match and csq_format:
            for csq in csq_match.group(1).split(','):
                parts = csq.split('|')
                pick_idx = field_indices.get('PICK', -1)
                if pick_idx >= 0 and pick_idx < len(parts) and parts[pick_idx] == '1':
                    for field in key_fields:
                        idx = field_indices.get(field, -1)
                        if idx >= 0 and idx < len(parts):
                            csq_values[field] = parts[idx] if parts[idx] else '.'
                    break

        # Determine color
        color = None
        flags = []

        clinvar = csq_values.get('clinvar_clnsig', '.')
        if 'Pathogenic' in clinvar or 'Likely_pathogenic' in clinvar:
            flags.append('ClinVar_P/LP')
            color = COLOR_RED

        spliceai_max = 0
        for f in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
            try:
                spliceai_max = max(spliceai_max, float(csq_values.get(f, 0)))
            except:
                pass
        if spliceai_max >= spliceai_threshold:
            flags.append(f'SpliceAI>={spliceai_threshold}')
            if not color:
                color = COLOR_ORANGE

        try:
            am = float(csq_values.get('AlphaMissense_score', 0))
            if am >= am_threshold:
                flags.append(f'AM>={am_threshold}')
                if not color:
                    color = COLOR_PURPLE
        except:
            pass

        row = {
            'CHROM': chrom, 'POS': pos, 'REF': ref, 'ALT': alt,
            f'GT_{proband_id}': samples[0].get('GT', '.') if samples else '.',
            f'GT_{father_id}': samples[1].get('GT', '.') if len(samples) > 1 else '.',
            f'GT_{mother_id}': samples[2].get('GT', '.') if len(samples) > 2 else '.',
            'Inheritance': inheritance,
            'FLAG': '|'.join(flags) if flags else '.',
            **csq_values,
            '_color': color
        }
        rows.append(row)

# Write TSV
columns = [c for c in rows[0].keys() if not c.startswith('_')] if rows else []
tsv_file = os.path.join(output_dir, f"{proband_id}_variants.tsv")
with open(tsv_file, 'w') as f:
    f.write('\t'.join(columns) + '\n')
    for row in rows:
        f.write('\t'.join(str(row.get(c, '.')) for c in columns) + '\n')
print(f"  Written: {tsv_file} ({len(rows)} variants)")

# Write Excel
if HAS_OPENPYXL and rows:
    xlsx_file = os.path.join(output_dir, f"{proband_id}_variants.xlsx")
    wb = Workbook()
    ws = wb.active
    ws.title = "Variants"

    header_fill = PatternFill(start_color="CCCCCC", end_color="CCCCCC", fill_type="solid")
    for col_idx, col_name in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        cell.font = Font(bold=True)
        cell.fill = header_fill

    for row_idx, row in enumerate(rows, 2):
        color = row.get('_color')
        row_fill = PatternFill(start_color=color, end_color=color, fill_type="solid") if color else None
        for col_idx, col_name in enumerate(columns, 1):
            cell = ws.cell(row=row_idx, column=col_idx, value=row.get(col_name, '.'))
            if row_fill:
                cell.fill = row_fill

    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = ws.dimensions
    wb.save(xlsx_file)
    print(f"  Written: {xlsx_file}")
PYEOF

    local elapsed=$(end_timer $start)
    record_timing "8" "Excel Output" "$elapsed"
    log_done "Step 8 completed in $(format_time $elapsed)"
}

#--- Step 9: CNVkit ---
step_9_cnvkit() {
    if should_skip "9"; then log_info "Skipping Step 9"; return; fi
    log_step "Step 9: CNVkit (CNV Analysis)"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_CNVKIT"

    CNVKIT_DIR="$OUTPUT_DIR/cnvkit"
    mkdir -p "$CNVKIT_DIR"/{segments,calls,vcf,plots}

    CTR_BAMS=$(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null | head -9 | tr '\n' ' ')

    if [[ -n "$CTR_BAMS" ]]; then
        for SAMPLE in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
            log_info "Processing $SAMPLE..."
            cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE}.bam" \
                -n $CTR_BAMS -m wgs -f "$REF" \
                -d "$CNVKIT_DIR/segments" \
                --scatter --diagram -p $CNVKIT_THREADS 2>/dev/null || true
        done
        mv "$CNVKIT_DIR/segments"/*.{png,pdf} "$CNVKIT_DIR/plots/" 2>/dev/null || true
    else
        log_warn "No control BAMs found, skipping CNVkit"
    fi

    local elapsed=$(end_timer $start)
    record_timing "9" "CNVkit" "$elapsed"
    log_done "Step 9 completed in $(format_time $elapsed)"
}

#--- Step 10: MultiQC ---
step_10_multiqc() {
    if should_skip "10"; then log_info "Skipping Step 10"; return; fi
    log_step "Step 10: MultiQC"
    local start=$(start_timer)

    activate_conda "$CONDA_ENV_QC"

    multiqc \
        "$OUTPUT_DIR/qc/fastqc_raw" \
        "$OUTPUT_DIR/qc/fastqc_clean" \
        "$OUTPUT_DIR/fastp" \
        "$OUTPUT_DIR/qc/bam" \
        -o "$OUTPUT_DIR/qc/multiqc" \
        -n trio_multiqc_report \
        --force 2>/dev/null

    local elapsed=$(end_timer $start)
    record_timing "10" "MultiQC" "$elapsed"
    log_done "Step 10 completed in $(format_time $elapsed)"
}

#===============================================================================
#                           メイン実行
#===============================================================================

main() {
    # Start timing
    PIPELINE_START=$(start_timer)

    # Check arguments
    if [[ $# -lt 1 ]]; then
        echo "Usage: $0 <config_file>"
        echo ""
        echo "Config file format:"
        echo "  PROBAND_ID<TAB>sample_name<TAB>R1.fq.gz<TAB>R2.fq.gz"
        echo "  FATHER_ID<TAB>sample_name<TAB>R1.fq.gz<TAB>R2.fq.gz"
        echo "  MOTHER_ID<TAB>sample_name<TAB>R1.fq.gz<TAB>R2.fq.gz"
        echo "  OUTPUT_DIR<TAB>/path/to/output"
        echo "  PED_FILE<TAB>/path/to/pedigree.ped"
        echo "  HPO_TERMS<TAB>HP:0001250,HP:0001263"
        exit 1
    fi

    CONFIG_FILE="$1"

    # Parse config file
    PROBAND_ID=$(grep "^PROBAND_ID" "$CONFIG_FILE" | cut -f2)
    PROBAND_FQ1=$(grep "^PROBAND_ID" "$CONFIG_FILE" | cut -f3)
    PROBAND_FQ2=$(grep "^PROBAND_ID" "$CONFIG_FILE" | cut -f4)
    FATHER_ID=$(grep "^FATHER_ID" "$CONFIG_FILE" | cut -f2)
    FATHER_FQ1=$(grep "^FATHER_ID" "$CONFIG_FILE" | cut -f3)
    FATHER_FQ2=$(grep "^FATHER_ID" "$CONFIG_FILE" | cut -f4)
    MOTHER_ID=$(grep "^MOTHER_ID" "$CONFIG_FILE" | cut -f2)
    MOTHER_FQ1=$(grep "^MOTHER_ID" "$CONFIG_FILE" | cut -f3)
    MOTHER_FQ2=$(grep "^MOTHER_ID" "$CONFIG_FILE" | cut -f4)
    OUTPUT_DIR=$(grep "^OUTPUT_DIR" "$CONFIG_FILE" | cut -f2)
    PED_FILE=$(grep "^PED_FILE" "$CONFIG_FILE" | cut -f2)
    HPO_TERMS=$(grep "^HPO_TERMS" "$CONFIG_FILE" | cut -f2)

    # Create output directories
    mkdir -p "$OUTPUT_DIR"/{fastp,bam,gvcf,merged,vep,clinvar,exomiser,cnvkit,slivar,excel,summary,qc/{fastqc_raw,fastqc_clean,bam,vcf}}

    # Initialize files
    SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.txt"
    TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"
    echo -e "Step\tDescription\tSeconds" > "$TIMING_FILE"

    # Print header
    echo "==============================================================================="
    echo " Trio Analysis Pipeline v3 (Modular Design)"
    echo "==============================================================================="
    echo "Proband: $PROBAND_ID"
    echo "Father:  $FATHER_ID"
    echo "Mother:  $MOTHER_ID"
    echo "Output:  $OUTPUT_DIR"
    echo "VEP Fork: $VEP_FORK"
    [[ -n "$SKIP_STEPS" ]] && echo "Skip: $SKIP_STEPS"
    [[ -n "$RESUME_FROM" ]] && echo "Resume from: $RESUME_FROM"
    echo "Started: $(date)"
    echo "==============================================================================="

    #--- Execute Steps ---
    step_1a_fastqc_raw
    step_1b_fastp
    step_1c_fastqc_clean
    step_2_deepvariant
    step_2b_bam_qc
    step_3_glnexus
    step_4_quality_filter
    step_5_vep_full
    step_5b_vep_clinvar

    echo ""
    echo "╔═══════════════════════════════════════════════════════════════════════════╗"
    echo "║                      VEP FULL 後の3パス分岐                               ║"
    echo "╚═══════════════════════════════════════════════════════════════════════════╝"

    step_6a_exomiser
    step_6b_af_filter
    step_7_slivar
    step_8_excel
    step_9_cnvkit
    step_10_multiqc

    #--- Summary ---
    PIPELINE_END=$(date +%s)
    PIPELINE_TOTAL=$((PIPELINE_END - PIPELINE_START))

    echo ""
    echo "==============================================================================="
    echo " PIPELINE COMPLETED"
    echo "==============================================================================="
    echo "Total time: $(format_time $PIPELINE_TOTAL)"
    echo ""
    echo "Key outputs:"
    echo "  VEP FULL:   $OUTPUT_DIR/vep/trio_vep_full.vcf.gz"
    echo "  ClinVar:    $OUTPUT_DIR/clinvar/${PROBAND_ID}_clinvar_PLP.tsv"
    echo "  Exomiser:   $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.html"
    echo "  Excel:      $OUTPUT_DIR/excel/${PROBAND_ID}_variants.xlsx"
    echo "  Slivar:     $OUTPUT_DIR/slivar/"
    echo "  MultiQC:    $OUTPUT_DIR/qc/multiqc/trio_multiqc_report.html"
    echo "==============================================================================="
}

# Run main
main "$@"
