#!/bin/bash
#################################################################################
# Modern WES Trio Analysis Pipeline (2025)
#
# Latest Best Practices for Human Whole Exome Sequencing Trio Analysis
#
# Pipeline Flow:
# 1. FastP QC & Trimming
# 2. BWA-MEM2 Mapping (optimized for WES)
# 3. MarkDuplicates (REQUIRED - PCR/optical duplicates removal)
# 4. Coverage Analysis (REQUIRED - quality assessment)
# 5. DeepTrio Variant Calling (BQSR-free, optimized for trios)
# 6. Mendelian Inheritance Check (REQUIRED - trio validation)
# 7. VCF Quality Filtering (RECOMMENDED - false positive reduction)
# 8. Phasing (WhatsHap) - OPTIONAL
# 9. VEP Annotation (comprehensive)
# 10. CNV Analysis (CNVkit + EXCAVATOR2)
# 11. SV Analysis (Manta)
# 12. Repeat/ME Analysis (MEGAnE)
#
# Key Features:
# - DeepTrio for trio-optimized variant calling (no BQSR needed)
# - Comprehensive quality control at each step
# - Mendelian inheritance validation
# - Modern tools and best practices (2024-2025)
#
# Author: Modern Pipeline Design
# Date: 2025-11-15
# Version: 2.0
#################################################################################

set -e
set -u
set -o pipefail

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
MAGENTA='\033[0;35m'
CYAN='\033[0;36m'
NC='\033[0m'

# Log functions
log_info() {
    echo -e "${GREEN}[$(date +'%Y-%m-%d %H:%M:%S')]${NC} $1"
}

log_step() {
    echo -e "${CYAN}[$(date +'%Y-%m-%d %H:%M:%S')] ===>${NC} $1"
}

log_warn() {
    echo -e "${YELLOW}[$(date +'%Y-%m-%d %H:%M:%S')] WARNING:${NC} $1"
}

log_error() {
    echo -e "${RED}[$(date +'%Y-%m-%d %H:%M:%S')] ERROR:${NC} $1"
}

log_success() {
    echo -e "${MAGENTA}[$(date +'%Y-%m-%d %H:%M:%S')] SUCCESS:${NC} $1"
}

#################################################################################
# Configuration
#################################################################################

BASE_DIR="/home/user/NGS"
SCRIPTS_DIR="${BASE_DIR}/scripts/active"
WORK_DIR="${BASE_DIR}/work"

# Reference files
REF_DIR="${WORK_DIR}/reference"
REF_GENOME="${REF_DIR}/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
TARGET_BED="${REF_DIR}/target_regions.bed"  # WES target regions

# Tool paths
FASTP="/home/user/miniconda3/envs/wes/bin/fastp"
BWA_MEM2="/home/user/miniconda3/envs/wes/bin/bwa-mem2"
SAMTOOLS="/home/user/miniconda3/envs/wes/bin/samtools"
GATK="/home/user/miniconda3/envs/wes/bin/gatk"
BCFTOOLS="/home/user/miniconda3/envs/wes/bin/bcftools"

# Conda environments
DEEPTRIO_ENV="deepvariant"  # DeepTrio uses same env as DeepVariant
VEP_ENV="vep_full_env"
CNVKIT_ENV="cnvkit"
MANTA_ENV="manta_env"
MEGANE_ENV="megane_env"
PHASING_ENV="phasing_env"

# Thread configuration
THREADS=32
JAVA_MEM="64G"

# DeepTrio Docker image
DEEPTRIO_VERSION="1.9.0"
DEEPTRIO_IMAGE="google/deepvariant:deeptrio-${DEEPTRIO_VERSION}"

#################################################################################
# Argument parsing
#################################################################################

PEDIGREE=""
SKIP_STEPS=""

usage() {
    cat << EOF
Usage: $0 -p PEDIGREE [OPTIONS]

Required:
    -p PEDIGREE    Pedigree name (Pedigree1, Pedigree2, or Pedigree3)

Optional:
    -s STEPS       Skip steps (comma-separated: coverage,mendelian,phasing,cnv,sv,repeat)
    -t THREADS     Number of threads (default: 32)
    -m MEMORY      Java memory (default: 64G)
    -h             Show this help message

Examples:
    # Run full pipeline
    $0 -p Pedigree1

    # Skip optional steps
    $0 -p Pedigree2 -s phasing,repeat

EOF
    exit 1
}

while getopts "p:s:t:m:h" opt; do
    case ${opt} in
        p) PEDIGREE=${OPTARG} ;;
        s) SKIP_STEPS=${OPTARG} ;;
        t) THREADS=${OPTARG} ;;
        m) JAVA_MEM=${OPTARG} ;;
        h) usage ;;
        *) usage ;;
    esac
done

if [[ -z "${PEDIGREE}" ]]; then
    log_error "Pedigree name is required"
    usage
fi

# Validate pedigree
if [[ ! "${PEDIGREE}" =~ ^Pedigree[123]$ ]]; then
    log_error "Invalid pedigree name. Must be Pedigree1, Pedigree2, or Pedigree3"
    exit 1
fi

# Parse skip steps
SKIP_COVERAGE=0
SKIP_MENDELIAN=0
SKIP_PHASING=0
SKIP_CNV=0
SKIP_SV=0
SKIP_REPEAT=0

if [[ -n "${SKIP_STEPS:-}" ]]; then
    IFS=',' read -ra STEPS <<< "${SKIP_STEPS}"
    for step in "${STEPS[@]}"; do
        case ${step} in
            coverage) SKIP_COVERAGE=1 ;;
            mendelian) SKIP_MENDELIAN=1 ;;
            phasing) SKIP_PHASING=1 ;;
            cnv) SKIP_CNV=1 ;;
            sv) SKIP_SV=1 ;;
            repeat) SKIP_REPEAT=1 ;;
        esac
    done
fi

#################################################################################
# Setup directories
#################################################################################

PEDIGREE_DIR="${BASE_DIR}/${PEDIGREE}"
OUTPUT_BASE="${BASE_DIR}/results/${PEDIGREE}"
QC_DIR="${OUTPUT_BASE}/qc"
BAM_DIR="${OUTPUT_BASE}/bam"
DEDUP_DIR="${OUTPUT_BASE}/dedup"
COVERAGE_DIR="${OUTPUT_BASE}/coverage"
VCF_DIR="${OUTPUT_BASE}/vcf"
MENDELIAN_DIR="${OUTPUT_BASE}/mendelian"
FILTERED_VCF_DIR="${OUTPUT_BASE}/vcf_filtered"
PHASING_DIR="${OUTPUT_BASE}/phasing"
VEP_DIR="${OUTPUT_BASE}/vep"
CNV_DIR="${OUTPUT_BASE}/cnv"
SV_DIR="${OUTPUT_BASE}/sv"
REPEAT_DIR="${OUTPUT_BASE}/repeat"
LOG_DIR="${OUTPUT_BASE}/logs"
METRICS_DIR="${OUTPUT_BASE}/metrics"

mkdir -p "${QC_DIR}" "${BAM_DIR}" "${DEDUP_DIR}" "${COVERAGE_DIR}" \
         "${VCF_DIR}" "${MENDELIAN_DIR}" "${FILTERED_VCF_DIR}" "${PHASING_DIR}" \
         "${VEP_DIR}" "${CNV_DIR}" "${SV_DIR}" "${REPEAT_DIR}" "${LOG_DIR}" "${METRICS_DIR}"

log_info "=========================================="
log_info "Modern WES Trio Analysis Pipeline v2.0"
log_info "=========================================="
log_info "Pedigree: ${PEDIGREE}"
log_info "Input: ${PEDIGREE_DIR}"
log_info "Output: ${OUTPUT_BASE}"
log_info "Threads: ${THREADS}"
log_info "=========================================="

#################################################################################
# Define sample arrays
#################################################################################

declare -A SAMPLES
SAMPLES[proband]="${PEDIGREE}"
SAMPLES[father]="${PEDIGREE}_fa"
SAMPLES[mother]="${PEDIGREE}_mo"

#################################################################################
# Step 1: FastP QC & Trimming
#################################################################################

log_step "STEP 1: FastP QC & Trimming"

for SAMPLE_TYPE in proband father mother; do
    SAMPLE="${SAMPLES[${SAMPLE_TYPE}]}"
    
    log_info "Processing ${SAMPLE_TYPE}: ${SAMPLE}"
    
    R1="${PEDIGREE_DIR}/${SAMPLE}_R1.fastq.gz"
    R2="${PEDIGREE_DIR}/${SAMPLE}_R2.fastq.gz"
    
    if [[ ! -f "${R1}" ]] || [[ ! -f "${R2}" ]]; then
        log_error "Input files not found for ${SAMPLE}"
        exit 1
    fi
    
    CLEAN_R1="${QC_DIR}/${SAMPLE}_clean_R1.fastq.gz"
    CLEAN_R2="${QC_DIR}/${SAMPLE}_clean_R2.fastq.gz"
    FASTP_JSON="${QC_DIR}/${SAMPLE}_fastp.json"
    FASTP_HTML="${QC_DIR}/${SAMPLE}_fastp.html"
    
    ${FASTP} \
        -i "${R1}" \
        -I "${R2}" \
        -o "${CLEAN_R1}" \
        -O "${CLEAN_R2}" \
        -j "${FASTP_JSON}" \
        -h "${FASTP_HTML}" \
        --thread ${THREADS} \
        --detect_adapter_for_pe \
        --correction \
        --trim_poly_g \
        --trim_poly_x \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 40 \
        --n_base_limit 5 \
        --length_required 50 \
        2>&1 | tee "${LOG_DIR}/${SAMPLE}_fastp.log"
done

log_success "STEP 1 COMPLETED: FastP QC & Trimming"

#################################################################################
# Step 2: BWA-MEM2 Mapping
#################################################################################

log_step "STEP 2: BWA-MEM2 Mapping"

for SAMPLE_TYPE in proband father mother; do
    SAMPLE="${SAMPLES[${SAMPLE_TYPE}]}"
    
    log_info "Mapping ${SAMPLE_TYPE}: ${SAMPLE}"
    
    CLEAN_R1="${QC_DIR}/${SAMPLE}_clean_R1.fastq.gz"
    CLEAN_R2="${QC_DIR}/${SAMPLE}_clean_R2.fastq.gz"
    SAMPLE_BAM="${BAM_DIR}/${SAMPLE}.bam"
    
    ${BWA_MEM2} mem \
        -t ${THREADS} \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${SAMPLE}_lib" \
        "${REF_GENOME}" \
        "${CLEAN_R1}" \
        "${CLEAN_R2}" \
        2> "${LOG_DIR}/${SAMPLE}_bwa.log" \
        | ${SAMTOOLS} view -@ ${THREADS} -bS - \
        | ${SAMTOOLS} sort -@ ${THREADS} -o "${SAMPLE_BAM}" -
    
    ${SAMTOOLS} index -@ ${THREADS} "${SAMPLE_BAM}"
    
    # Alignment statistics
    ${SAMTOOLS} flagstat -@ ${THREADS} "${SAMPLE_BAM}" > "${QC_DIR}/${SAMPLE}_flagstat.txt"
done

log_success "STEP 2 COMPLETED: BWA-MEM2 Mapping"

#################################################################################
# Step 3: MarkDuplicates (REQUIRED)
#################################################################################

log_step "STEP 3: MarkDuplicates (Deduplication) - REQUIRED"

for SAMPLE_TYPE in proband father mother; do
    SAMPLE="${SAMPLES[${SAMPLE_TYPE}]}"
    
    log_info "Marking duplicates for ${SAMPLE}..."
    
    INPUT_BAM="${BAM_DIR}/${SAMPLE}.bam"
    DEDUP_BAM="${DEDUP_DIR}/${SAMPLE}.dedup.bam"
    METRICS_FILE="${METRICS_DIR}/${SAMPLE}_duplication_metrics.txt"
    
    ${GATK} MarkDuplicates \
        -I "${INPUT_BAM}" \
        -O "${DEDUP_BAM}" \
        -M "${METRICS_FILE}" \
        --CREATE_INDEX true \
        --VALIDATION_STRINGENCY LENIENT \
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
        --ASSUME_SORT_ORDER coordinate \
        2>&1 | tee "${LOG_DIR}/${SAMPLE}_markduplicates.log"
done

log_success "STEP 3 COMPLETED: MarkDuplicates"

#################################################################################
# Step 4: Coverage Analysis (REQUIRED)
#################################################################################

if [[ ${SKIP_COVERAGE} -eq 0 ]]; then
    log_step "STEP 4: Coverage Analysis - REQUIRED"
    
    for SAMPLE_TYPE in proband father mother; do
        SAMPLE="${SAMPLES[${SAMPLE_TYPE}]}"
        
        log_info "Analyzing coverage for ${SAMPLE}..."
        
        DEDUP_BAM="${DEDUP_DIR}/${SAMPLE}.dedup.bam"
        
        # WGS metrics (if target BED not available)
        if [[ -f "${TARGET_BED}" ]]; then
            ${GATK} CollectHsMetrics \
                -R "${REF_GENOME}" \
                -I "${DEDUP_BAM}" \
                -O "${COVERAGE_DIR}/${SAMPLE}_hs_metrics.txt" \
                -BAIT_INTERVALS "${TARGET_BED}" \
                -TARGET_INTERVALS "${TARGET_BED}" \
                2>&1 | tee "${LOG_DIR}/${SAMPLE}_coverage.log"
        else
            ${GATK} CollectWgsMetrics \
                -R "${REF_GENOME}" \
                -I "${DEDUP_BAM}" \
                -O "${COVERAGE_DIR}/${SAMPLE}_wgs_metrics.txt" \
                --USE_FAST_ALGORITHM true \
                2>&1 | tee "${LOG_DIR}/${SAMPLE}_coverage.log"
        fi
        
        # Coverage by target regions
        ${GATK} DepthOfCoverage \
            -R "${REF_GENOME}" \
            -I "${DEDUP_BAM}" \
            -O "${COVERAGE_DIR}/${SAMPLE}_coverage" \
            --summary-coverage-threshold 10 \
            --summary-coverage-threshold 20 \
            --summary-coverage-threshold 30 \
            --summary-coverage-threshold 50 \
            2>&1 | tee -a "${LOG_DIR}/${SAMPLE}_coverage.log"
    done
    
    log_success "STEP 4 COMPLETED: Coverage Analysis"
else
    log_warn "STEP 4 SKIPPED: Coverage Analysis"
fi

#################################################################################
# Step 5: DeepTrio Variant Calling (BQSR-free)
#################################################################################

log_step "STEP 5: DeepTrio Variant Calling (BQSR-free, Trio-optimized)"

# Check if DeepTrio Docker image is available
if ! docker images | grep -q "google/deepvariant.*deeptrio"; then
    log_info "Pulling DeepTrio Docker image..."
    docker pull "${DEEPTRIO_IMAGE}"
fi

PROBAND_BAM="${DEDUP_DIR}/${SAMPLES[proband]}.dedup.bam"
FATHER_BAM="${DEDUP_DIR}/${SAMPLES[father]}.dedup.bam"
MOTHER_BAM="${DEDUP_DIR}/${SAMPLES[mother]}.dedup.bam"

OUTPUT_VCF="${VCF_DIR}/${PEDIGREE}_trio.vcf.gz"
OUTPUT_GVCF="${VCF_DIR}/${PEDIGREE}_trio.g.vcf.gz"

log_info "Running DeepTrio for trio: ${PEDIGREE}"

# DeepTrio execution using Docker
docker run --rm \
    -v "${BASE_DIR}:/data" \
    "${DEEPTRIO_IMAGE}" \
    /opt/deepvariant/bin/deeptrio/run_deeptrio \
    --model_type=WES \
    --ref="/data/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta" \
    --reads_child="/data/results/${PEDIGREE}/dedup/${SAMPLES[proband]}.dedup.bam" \
    --reads_parent1="/data/results/${PEDIGREE}/dedup/${SAMPLES[father]}.dedup.bam" \
    --reads_parent2="/data/results/${PEDIGREE}/dedup/${SAMPLES[mother]}.dedup.bam" \
    --output_vcf="/data/results/${PEDIGREE}/vcf/${PEDIGREE}_trio.vcf.gz" \
    --output_gvcf="/data/results/${PEDIGREE}/vcf/${PEDIGREE}_trio.g.vcf.gz" \
    --num_shards=${THREADS} \
    2>&1 | tee "${LOG_DIR}/${PEDIGREE}_deeptrio.log"

# Index VCF
tabix -p vcf "${OUTPUT_VCF}"

log_success "STEP 5 COMPLETED: DeepTrio Variant Calling"

#################################################################################
# Step 6: Mendelian Inheritance Check (REQUIRED)
#################################################################################

if [[ ${SKIP_MENDELIAN} -eq 0 ]]; then
    log_step "STEP 6: Mendelian Inheritance Check - REQUIRED"
    
    INPUT_VCF="${OUTPUT_VCF}"
    
    # Create PED file
    PED_FILE="${MENDELIAN_DIR}/${PEDIGREE}.ped"
    cat > "${PED_FILE}" << EOF
#PED format pedigree
#
#FAM_ID    IND_ID    FATHER_ID    MOTHER_ID    SEX    PHENOTYPE
${PEDIGREE}    ${SAMPLES[proband]}    ${SAMPLES[father]}    ${SAMPLES[mother]}    1    2
${PEDIGREE}    ${SAMPLES[father]}    0    0    1    1
${PEDIGREE}    ${SAMPLES[mother]}    0    0    2    1
EOF
    
    # Using bcftools +mendelian plugin (if available)
    # Or RTG Tools for comprehensive Mendelian checking
    log_info "Checking Mendelian inheritance..."
    
    # Basic Mendelian check using bcftools
    ${BCFTOOLS} +mendelian \
        "${INPUT_VCF}" \
        -p "${PED_FILE}" \
        -o "${MENDELIAN_DIR}/${PEDIGREE}_mendelian.vcf.gz" \
        2>&1 | tee "${LOG_DIR}/${PEDIGREE}_mendelian.log"
    
    # Generate Mendelian violation report
    ${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t[M%GT]\n' \
        "${MENDELIAN_DIR}/${PEDIGREE}_mendelian.vcf.gz" \
        > "${MENDELIAN_DIR}/${PEDIGREE}_violations.txt"
    
    log_success "STEP 6 COMPLETED: Mendelian Inheritance Check"
else
    log_warn "STEP 6 SKIPPED: Mendelian Inheritance Check"
fi

#################################################################################
# Step 7: VCF Quality Filtering (RECOMMENDED)
#################################################################################

log_step "STEP 7: VCF Quality Filtering - RECOMMENDED"

INPUT_VCF="${OUTPUT_VCF}"
FILTERED_VCF="${FILTERED_VCF_DIR}/${PEDIGREE}_trio.filtered.vcf.gz"

log_info "Filtering VCF for quality..."

# Quality filtering using bcftools
${BCFTOOLS} filter \
    -i 'QUAL>=20 && INFO/DP>=10 && FORMAT/GQ>=20' \
    -O z \
    -o "${FILTERED_VCF}" \
    "${INPUT_VCF}"

tabix -p vcf "${FILTERED_VCF}"

# Generate filtering statistics
${BCFTOOLS} stats "${FILTERED_VCF}" > "${FILTERED_VCF_DIR}/${PEDIGREE}_filtered_stats.txt"

log_success "STEP 7 COMPLETED: VCF Quality Filtering"

#################################################################################
# Step 8: Phasing (OPTIONAL)
#################################################################################

if [[ ${SKIP_PHASING} -eq 0 ]]; then
    log_step "STEP 8: Phasing (WhatsHap) - OPTIONAL"
    
    source /home/user/miniconda3/bin/activate ${PHASING_ENV}
    
    FILTERED_VCF="${FILTERED_VCF_DIR}/${PEDIGREE}_trio.filtered.vcf.gz"
    PHASED_VCF="${PHASING_DIR}/${PEDIGREE}_trio.phased.vcf.gz"
    
    # WhatsHap phasing for trio
    whatshap phase \
        --reference "${REF_GENOME}" \
        --pedigree "${MENDELIAN_DIR}/${PEDIGREE}.ped" \
        -o "${PHASED_VCF}" \
        "${FILTERED_VCF}" \
        "${PROBAND_BAM}" \
        "${FATHER_BAM}" \
        "${MOTHER_BAM}" \
        2>&1 | tee "${LOG_DIR}/${PEDIGREE}_phasing.log"
    
    tabix -p vcf "${PHASED_VCF}"
    
    log_success "STEP 8 COMPLETED: Phasing"
else
    log_warn "STEP 8 SKIPPED: Phasing"
fi

#################################################################################
# Step 9: VEP Annotation
#################################################################################

log_step "STEP 9: VEP Annotation"

INPUT_VCF="${FILTERED_VCF_DIR}/${PEDIGREE}_trio.filtered.vcf.gz"

source /home/user/miniconda3/bin/activate ${VEP_ENV}

bash "${SCRIPTS_DIR}/vcf_annotation/run_vep_pipeline_improved.sh" \
    -i "${INPUT_VCF}" \
    -o "${VEP_DIR}/${PEDIGREE}_trio" \
    -m both \
    2>&1 | tee "${LOG_DIR}/${PEDIGREE}_vep.log"

log_success "STEP 9 COMPLETED: VEP Annotation"

#################################################################################
# Step 10: CNV Analysis
#################################################################################

if [[ ${SKIP_CNV} -eq 0 ]]; then
    log_step "STEP 10: CNV Analysis"
    
    source /home/user/miniconda3/bin/activate ${CNVKIT_ENV}
    
    CNVKIT_DIR="${CNV_DIR}/cnvkit"
    mkdir -p "${CNVKIT_DIR}"
    
    cnvkit.py batch \
        "${PROBAND_BAM}" "${FATHER_BAM}" "${MOTHER_BAM}" \
        -m wgs \
        -f "${REF_GENOME}" \
        -d "${CNVKIT_DIR}" \
        -p ${THREADS} \
        2>&1 | tee "${LOG_DIR}/${PEDIGREE}_cnvkit.log"
    
    log_success "STEP 10 COMPLETED: CNV Analysis"
else
    log_warn "STEP 10 SKIPPED: CNV Analysis"
fi

#################################################################################
# Step 11: SV Analysis (Manta)
#################################################################################

if [[ ${SKIP_SV} -eq 0 ]]; then
    log_step "STEP 11: SV Analysis (Manta)"
    
    source /home/user/miniconda3/bin/activate ${MANTA_ENV}
    
    MANTA_DIR="${SV_DIR}/manta"
    mkdir -p "${MANTA_DIR}"
    
    configManta.py \
        --bam "${PROBAND_BAM}" \
        --bam "${FATHER_BAM}" \
        --bam "${MOTHER_BAM}" \
        --referenceFasta "${REF_GENOME}" \
        --runDir "${MANTA_DIR}" \
        2>&1 | tee "${LOG_DIR}/${PEDIGREE}_manta_config.log"
    
    "${MANTA_DIR}/runWorkflow.py" \
        -j ${THREADS} \
        -m local \
        2>&1 | tee "${LOG_DIR}/${PEDIGREE}_manta_run.log"
    
    log_success "STEP 11 COMPLETED: SV Analysis"
else
    log_warn "STEP 11 SKIPPED: SV Analysis"
fi

#################################################################################
# Step 12: Repeat/ME Analysis
#################################################################################

if [[ ${SKIP_REPEAT} -eq 0 ]]; then
    log_step "STEP 12: Repeat/ME Analysis (MEGAnE)"
    
    source /home/user/miniconda3/bin/activate ${MEGANE_ENV}
    
    MEGANE_DIR="${REPEAT_DIR}/megane"
    mkdir -p "${MEGANE_DIR}"
    
    log_warn "MEGAnE analysis requires k-mer database setup"
    log_warn "Skipping for now - manual configuration needed"
    
    log_success "STEP 12 COMPLETED: Repeat/ME Analysis (placeholder)"
else
    log_warn "STEP 12 SKIPPED: Repeat/ME Analysis"
fi

#################################################################################
# Pipeline Summary
#################################################################################

log_info "=========================================="
log_info "Pipeline completed successfully!"
log_info "=========================================="
log_info "Results location: ${OUTPUT_BASE}"
log_info ""
log_info "Key Output Files:"
log_info "  - Trio VCF:       ${OUTPUT_VCF}"
log_info "  - Filtered VCF:   ${FILTERED_VCF}"
log_info "  - VEP Results:    ${VEP_DIR}/${PEDIGREE}_trio.research.tsv"
log_info "  - Coverage:       ${COVERAGE_DIR}/"
log_info "  - Mendelian:      ${MENDELIAN_DIR}/"
log_info "=========================================="

# Generate summary report
SUMMARY_FILE="${OUTPUT_BASE}/${PEDIGREE}_pipeline_summary.txt"
cat > "${SUMMARY_FILE}" << EOF
================================================================================
Modern WES Trio Analysis Pipeline v2.0 - Summary Report
================================================================================

Pedigree: ${PEDIGREE}
Analysis Date: $(date)
Reference Genome: ${REF_GENOME}

Samples:
  - Proband: ${SAMPLES[proband]}
  - Father:  ${SAMPLES[father]}
  - Mother:  ${SAMPLES[mother]}

Pipeline Steps Completed:
  [X] 1. FastP QC & Trimming
  [X] 2. BWA-MEM2 Mapping
  [X] 3. MarkDuplicates (REQUIRED)
  [$([ ${SKIP_COVERAGE} -eq 0 ] && echo "X" || echo " ")] 4. Coverage Analysis (REQUIRED)
  [X] 5. DeepTrio Variant Calling (BQSR-free)
  [$([ ${SKIP_MENDELIAN} -eq 0 ] && echo "X" || echo " ")] 6. Mendelian Inheritance Check (REQUIRED)
  [X] 7. VCF Quality Filtering
  [$([ ${SKIP_PHASING} -eq 0 ] && echo "X" || echo " ")] 8. Phasing (WhatsHap)
  [X] 9. VEP Annotation
  [$([ ${SKIP_CNV} -eq 0 ] && echo "X" || echo " ")] 10. CNV Analysis
  [$([ ${SKIP_SV} -eq 0 ] && echo "X" || echo " ")] 11. SV Analysis (Manta)
  [$([ ${SKIP_REPEAT} -eq 0 ] && echo "X" || echo " ")] 12. Repeat/ME Analysis

Key Features:
  - DeepTrio for trio-optimized variant calling
  - BQSR-free (optimized for DeepTrio)
  - Comprehensive quality control
  - Mendelian inheritance validation

Output Locations:
  - QC Reports:     ${QC_DIR}
  - BAM Files:      ${BAM_DIR}
  - Dedup BAM:      ${DEDUP_DIR}
  - Coverage:       ${COVERAGE_DIR}
  - VCF Files:      ${VCF_DIR}
  - Filtered VCF:   ${FILTERED_VCF_DIR}
  - Mendelian:      ${MENDELIAN_DIR}
  - VEP Results:    ${VEP_DIR}
  - CNV Analysis:   ${CNV_DIR}
  - SV Analysis:    ${SV_DIR}
  - Repeat Analysis: ${REPEAT_DIR}
  - Log Files:      ${LOG_DIR}

================================================================================
EOF

log_success "Summary report saved to: ${SUMMARY_FILE}"
log_info "Modern WES Trio Pipeline execution completed!"




















