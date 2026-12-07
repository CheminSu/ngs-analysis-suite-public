#!/bin/bash
set -eo pipefail

# CNV Detection using CNVkit
# WES-optimized approach

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
CAPTURE_BED="${BASE_DIR}/work/ctr/bam/exome_targets.bed"
CNVKIT_DIR="${BASE_DIR}/results/cnvkit_analysis"
mkdir -p "${CNVKIT_DIR}"

# Activate CNVkit conda environment
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate cnvkit

echo "=== CNV Analysis using CNVkit ===" echo ""

# Function to run CNVkit
run_cnvkit() {
    local BAM="$1"
    local SAMPLE_NAME="$2"
    local OUTPUT_DIR="$3"

    mkdir -p "${OUTPUT_DIR}"

    echo "  Processing ${SAMPLE_NAME} with CNVkit..."

    # Run CNVkit batch in WES mode
    # Using flatreference mode since we don't have normal samples
    cnvkit.py batch \
        "${BAM}" \
        --normal \
        --targets "${CAPTURE_BED}" \
        --fasta "${REF}" \
        --output-dir "${OUTPUT_DIR}" \
        --diagram \
        --scatter

    if [ $? -eq 0 ]; then
        echo "  CNVkit completed for ${SAMPLE_NAME}"
    else
        echo "  WARNING: CNVkit failed for ${SAMPLE_NAME}"
    fi
    echo ""
}

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== Processing ${PEDIGREE} ==="

    PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
    OUTPUT_DIR="${CNVKIT_DIR}/${PEDIGREE}"

    # Check if BAM files exist
    CHILD_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}.dedup.recal.bam"
    PARENT1_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_fa.dedup.recal.bam"
    PARENT2_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_mo.dedup.recal.bam"

    if [ ! -f "${CHILD_BAM}" ]; then
        echo "WARNING: ${CHILD_BAM} not found, skipping ${PEDIGREE}"
        continue
    fi

    # Run CNVkit on each sample
    run_cnvkit "${CHILD_BAM}" "${PEDIGREE}_child" "${OUTPUT_DIR}/child"

    if [ -f "${PARENT1_BAM}" ]; then
        run_cnvkit "${PARENT1_BAM}" "${PEDIGREE}_parent1" "${OUTPUT_DIR}/parent1"
    fi

    if [ -f "${PARENT2_BAM}" ]; then
        run_cnvkit "${PARENT2_BAM}" "${PEDIGREE}_parent2" "${OUTPUT_DIR}/parent2"
    fi

    echo ""
done

echo "CNVkit analysis completed!"
