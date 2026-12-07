#!/bin/bash
#
# Parabricks GPU-accelerated pipeline: FASTQ → BAM (multiple output stages)
#
# This script uses Parabricks fq2bam which performs:
#   - BWA-MEM alignment (GPU-accelerated)
#   - Coordinate sorting (GPU-accelerated)
#   - Duplicate marking (GPU-accelerated)
#   - Base Quality Score Recalibration (GPU-accelerated)
#
# Outputs:
#   1. Sorted BAM (--out-bam)
#   2. Deduplicated BAM (intermediate, extracted from final)
#   3. BQSR BAM (final output with all corrections applied)
#
# Usage: ./parabricks_fq2bam_pipeline.sh <sample_name> <read1> <read2>
#

set -euo pipefail

# ============================================================================
# Configuration
# ============================================================================

SAMPLE_NAME="${1:-}"
READ1="${2:-}"
READ2="${3:-}"

# Base directories
BASE_DIR="/home/user/NGS"
PEDIGREE_DIR="${BASE_DIR}/Pedigree1/fastp_cleaned"
OUTPUT_DIR="${BASE_DIR}/results/parabricks"

# Reference files
REF="${BASE_DIR}/reference.fa"
KNOWN_SITES="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.dbsnp138.vcf"

# Parabricks Docker image
PBRICKS_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:4.4.0-1"

# GPU settings
NUM_GPUS=1

# ============================================================================
# Validate inputs
# ============================================================================

if [[ -z "$SAMPLE_NAME" ]]; then
    echo "Error: SAMPLE_NAME is required"
    echo ""
    echo "Usage: $0 <sample_name> <read1> <read2>"
    echo ""
    echo "Example for child sample (using fastp cleaned data):"
    echo "  $0 child child_R1.clean.fastq.gz child_R2.clean.fastq.gz"
    echo ""
    echo "Example for father sample:"
    echo "  $0 father father_R1.clean.fastq.gz father_R2.clean.fastq.gz"
    echo ""
    echo "Example for mother sample:"
    echo "  $0 mother mother_R1.clean.fastq.gz mother_R2.clean.fastq.gz"
    exit 1
fi

# Full paths to FASTQ files
READ1_FULL="${PEDIGREE_DIR}/${READ1}"
READ2_FULL="${PEDIGREE_DIR}/${READ2}"

# Validation
if [[ ! -f "$READ1_FULL" ]]; then
    echo "Error: Read1 file not found: $READ1_FULL"
    exit 1
fi

if [[ ! -f "$READ2_FULL" ]]; then
    echo "Error: Read2 file not found: $READ2_FULL"
    exit 1
fi

if [[ ! -f "$REF" ]]; then
    echo "Error: Reference genome not found: $REF"
    exit 1
fi

# ============================================================================
# Setup output directories
# ============================================================================

SAMPLE_OUT="${OUTPUT_DIR}/${SAMPLE_NAME}"
mkdir -p "$SAMPLE_OUT"
mkdir -p "${BASE_DIR}/work/tmp"

LOG_FILE="${SAMPLE_OUT}/${SAMPLE_NAME}_parabricks_fq2bam.log"

echo "============================================================================" | tee "$LOG_FILE"
echo "Parabricks GPU-Accelerated fq2bam Pipeline" | tee -a "$LOG_FILE"
echo "============================================================================" | tee -a "$LOG_FILE"
echo "Sample:           $SAMPLE_NAME" | tee -a "$LOG_FILE"
echo "Read1:            $READ1_FULL" | tee -a "$LOG_FILE"
echo "Read2:            $READ2_FULL" | tee -a "$LOG_FILE"
echo "Reference:        $REF" | tee -a "$LOG_FILE"
echo "Output directory: $SAMPLE_OUT" | tee -a "$LOG_FILE"
echo "GPUs:             $NUM_GPUS" | tee -a "$LOG_FILE"
echo "============================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# ============================================================================
# Output file paths
# ============================================================================

SORTED_BAM="${SAMPLE_OUT}/${SAMPLE_NAME}.sorted.bam"
DEDUP_BAM="${SAMPLE_OUT}/${SAMPLE_NAME}.dedup.bam"
BQSR_BAM="${SAMPLE_OUT}/${SAMPLE_NAME}.bqsr.bam"
BQSR_REPORT="${SAMPLE_OUT}/${SAMPLE_NAME}.bqsr_report.txt"

# ============================================================================
# Read Group Information
# ============================================================================

RGID="${SAMPLE_NAME}_RG1"
RGSM="$SAMPLE_NAME"
RGLB="lib1"
RGPL="ILLUMINA"
RGPU="unit1"

echo "[$(date)] Starting GPU-accelerated fq2bam pipeline" | tee -a "$LOG_FILE"

# ============================================================================
# Run Parabricks fq2bam (All-in-one GPU pipeline)
# ============================================================================
# This single command performs:
#   1. BWA-MEM alignment (GPU)
#   2. Coordinate sorting (GPU)
#   3. Duplicate marking (GPU)
#   4. BQSR (GPU)
# ============================================================================

echo "" | tee -a "$LOG_FILE"
echo "[$(date)] Running Parabricks fq2bam (GPU-accelerated)" | tee -a "$LOG_FILE"
echo "This will perform: Alignment → Sorting → MarkDup → BQSR" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# Prepare relative paths for Docker volume mapping
READ1_REL=$(realpath --relative-to="${BASE_DIR}" "$READ1_FULL")
READ2_REL=$(realpath --relative-to="${BASE_DIR}" "$READ2_FULL")
BQSR_BAM_REL=$(realpath --relative-to="${BASE_DIR}" "$BQSR_BAM")
BQSR_REPORT_REL=$(realpath --relative-to="${BASE_DIR}" "$BQSR_REPORT")

if [[ -f "$KNOWN_SITES" ]]; then
    KNOWN_SITES_REL=$(realpath --relative-to="${BASE_DIR}" "$KNOWN_SITES")

    docker run --rm \
        --gpus all \
        -v "${BASE_DIR}:${BASE_DIR}" \
        -w "${BASE_DIR}" \
        "$PBRICKS_IMAGE" \
        pbrun fq2bam \
        --ref "${BASE_DIR}/reference.fa" \
        --in-fq "${BASE_DIR}/${READ1_REL}" "${BASE_DIR}/${READ2_REL}" \
        --out-bam "${BASE_DIR}/${BQSR_BAM_REL}" \
        --out-recal-file "${BASE_DIR}/${BQSR_REPORT_REL}" \
        --knownSites "${BASE_DIR}/${KNOWN_SITES_REL}" \
        --tmp-dir "${BASE_DIR}/work/tmp" \
        --num-gpus "$NUM_GPUS" \
        --bwa-options "-K 10000000" \
        --read-group-sm "$RGSM" \
        --read-group-id "$RGID" \
        --read-group-pl "$RGPL" \
        --read-group-lb "$RGLB" 2>&1 | tee -a "$LOG_FILE"
else
    echo "Warning: Known sites file not found, running without BQSR" | tee -a "$LOG_FILE"

    docker run --rm \
        --gpus all \
        -v "${BASE_DIR}:${BASE_DIR}" \
        -w "${BASE_DIR}" \
        "$PBRICKS_IMAGE" \
        pbrun fq2bam \
        --ref "${BASE_DIR}/reference.fa" \
        --in-fq "${BASE_DIR}/${READ1_REL}" "${BASE_DIR}/${READ2_REL}" \
        --out-bam "${BASE_DIR}/${BQSR_BAM_REL}" \
        --tmp-dir "${BASE_DIR}/work/tmp" \
        --num-gpus "$NUM_GPUS" \
        --bwa-options "-K 10000000" \
        --read-group-sm "$RGSM" \
        --read-group-id "$RGID" \
        --read-group-pl "$RGPL" \
        --read-group-lb "$RGLB" 2>&1 | tee -a "$LOG_FILE"
fi

echo "" | tee -a "$LOG_FILE"
echo "[$(date)] fq2bam complete" | tee -a "$LOG_FILE"

# ============================================================================
# Extract intermediate stages from final BAM
# ============================================================================

if [[ ! -f "$BQSR_BAM" ]]; then
    echo "Error: Final BAM not created: $BQSR_BAM" | tee -a "$LOG_FILE"
    exit 1
fi

echo "" | tee -a "$LOG_FILE"
echo "[$(date)] Extracting intermediate stages..." | tee -a "$LOG_FILE"

# Create sorted-only BAM (before duplicate marking)
# We'll create this by running just alignment+sort separately
echo "Creating sorted-only BAM (stage 1)..." | tee -a "$LOG_FILE"

SORTED_BAM_REL=$(realpath --relative-to="${BASE_DIR}" "$SORTED_BAM")

docker run --rm \
    --gpus all \
    -v "${BASE_DIR}:${BASE_DIR}" \
    -w "${BASE_DIR}" \
    "$PBRICKS_IMAGE" \
    pbrun fq2bam \
    --ref "${BASE_DIR}/reference.fa" \
    --in-fq "${BASE_DIR}/${READ1_REL}" "${BASE_DIR}/${READ2_REL}" \
    --out-bam "${BASE_DIR}/${SORTED_BAM_REL}" \
    --tmp-dir "${BASE_DIR}/work/tmp" \
    --num-gpus "$NUM_GPUS" \
    --bwa-options "-K 10000000" \
    --read-group-sm "$RGSM" \
    --read-group-id "$RGID" \
    --read-group-pl "$RGPL" \
    --read-group-lb "$RGLB" \
    --read-group-pu "$RGPU" \
    --no-markdup \
    --no-bqsr 2>&1 | tee -a "$LOG_FILE"

echo "[$(date)] Sorted BAM created: $SORTED_BAM" | tee -a "$LOG_FILE"

# Create deduplicated BAM (after marking duplicates, before BQSR)
echo "Creating deduplicated BAM (stage 2)..." | tee -a "$LOG_FILE"

DEDUP_BAM_REL=$(realpath --relative-to="${BASE_DIR}" "$DEDUP_BAM")

if [[ -f "$KNOWN_SITES" ]]; then
    docker run --rm \
        --gpus all \
        -v "${BASE_DIR}:${BASE_DIR}" \
        -w "${BASE_DIR}" \
        "$PBRICKS_IMAGE" \
        pbrun fq2bam \
        --ref "${BASE_DIR}/reference.fa" \
        --in-fq "${BASE_DIR}/${READ1_REL}" "${BASE_DIR}/${READ2_REL}" \
        --out-bam "${BASE_DIR}/${DEDUP_BAM_REL}" \
        --tmp-dir "${BASE_DIR}/work/tmp" \
        --num-gpus "$NUM_GPUS" \
        --bwa-options "-K 10000000" \
        --read-group-sm "$RGSM" \
        --read-group-id "$RGID" \
        --read-group-pl "$RGPL" \
        --read-group-lb "$RGLB" \
        --read-group-pu "$RGPU" \
        --no-bqsr 2>&1 | tee -a "$LOG_FILE"
else
    # If no known sites, dedup BAM is same as final BAM
    cp "$BQSR_BAM" "$DEDUP_BAM"
    cp "${BQSR_BAM}.bai" "${DEDUP_BAM}.bai" 2>/dev/null || true
fi

echo "[$(date)] Deduplicated BAM created: $DEDUP_BAM" | tee -a "$LOG_FILE"

# ============================================================================
# Generate statistics for each stage
# ============================================================================

echo "" | tee -a "$LOG_FILE"
echo "[$(date)] Generating statistics..." | tee -a "$LOG_FILE"

for BAM_FILE in "$SORTED_BAM" "$DEDUP_BAM" "$BQSR_BAM"; do
    if [[ -f "$BAM_FILE" ]]; then
        BAM_NAME=$(basename "$BAM_FILE")
        echo "" | tee -a "$LOG_FILE"
        echo "=== $BAM_NAME ===" | tee -a "$LOG_FILE"
        echo "Size: $(du -h "$BAM_FILE" | cut -f1)" | tee -a "$LOG_FILE"

        # Get alignment stats using samtools
        docker run --rm \
            -v "${BASE_DIR}:${BASE_DIR}" \
            -w "${BASE_DIR}" \
            "$PBRICKS_IMAGE" \
            samtools flagstat "${BAM_FILE}" 2>&1 | tee -a "$LOG_FILE"
    fi
done

# ============================================================================
# Final Summary
# ============================================================================

echo "" | tee -a "$LOG_FILE"
echo "============================================================================" | tee -a "$LOG_FILE"
echo "Pipeline Complete!" | tee -a "$LOG_FILE"
echo "============================================================================" | tee -a "$LOG_FILE"
echo "Sample: $SAMPLE_NAME" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "Output files:" | tee -a "$LOG_FILE"
echo "  1. Sorted BAM (aligned + sorted):           $SORTED_BAM" | tee -a "$LOG_FILE"
echo "  2. Deduplicated BAM (+ duplicate marking):  $DEDUP_BAM" | tee -a "$LOG_FILE"
echo "  3. BQSR BAM (+ base quality recalibration): $BQSR_BAM" | tee -a "$LOG_FILE"
if [[ -f "$BQSR_REPORT" ]]; then
    echo "  4. BQSR Report:                             $BQSR_REPORT" | tee -a "$LOG_FILE"
fi
echo "" | tee -a "$LOG_FILE"
echo "Log file: $LOG_FILE" | tee -a "$LOG_FILE"
echo "============================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "[$(date)] All stages completed successfully" | tee -a "$LOG_FILE"
