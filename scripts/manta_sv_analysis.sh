#!/bin/bash
set -eo pipefail

# Structural Variant Detection using Manta
# WES-optimized approach

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
CAPTURE_BED="${BASE_DIR}/work/ctr/bam/exome_targets.bed"
MANTA_DIR="${BASE_DIR}/results/manta_analysis"
mkdir -p "${MANTA_DIR}"

# Activate conda environment
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate manta_env

echo "=== Structural Variant Detection with Manta ==="
echo ""

# Check if Manta is available
if ! command -v configManta.py &> /dev/null; then
    echo "ERROR: Manta not found in manta_env"
    echo "Checking alternative locations..."

    # Try to find Manta
    MANTA_BIN=$(find /home/user/miniconda3/envs/manta_env -name "configManta.py" 2>/dev/null | head -1)

    if [ -z "${MANTA_BIN}" ]; then
        echo "ERROR: Could not find Manta"
        exit 1
    else
        MANTA_PATH=$(dirname "${MANTA_BIN}")
        export PATH="${MANTA_PATH}:$PATH"
        echo "Found Manta at: ${MANTA_PATH}"
    fi
fi

# Function to run Manta
run_manta() {
    local BAM="$1"
    local SAMPLE_NAME="$2"
    local OUTPUT_DIR="$3"

    mkdir -p "${OUTPUT_DIR}"

    echo "  Running Manta on ${SAMPLE_NAME}..."

    # Configure Manta
    configManta.py \
        --bam "${BAM}" \
        --referenceFasta "${REF}" \
        --exome \
        --callRegions "${CAPTURE_BED}.gz" \
        --runDir "${OUTPUT_DIR}"

    # Check if BED is compressed, if not compress it
    if [ ! -f "${CAPTURE_BED}.gz" ]; then
        echo "  Compressing capture BED file..."
        bgzip -c "${CAPTURE_BED}" > "${CAPTURE_BED}.gz"
        tabix -p bed "${CAPTURE_BED}.gz"
    fi

    # Run Manta workflow
    echo "  Executing Manta workflow for ${SAMPLE_NAME}..."
    "${OUTPUT_DIR}/runWorkflow.py" -m local -j $(nproc)

    if [ $? -eq 0 ]; then
        echo "  Manta completed for ${SAMPLE_NAME}"
        echo "  Results:"
        ls -lh "${OUTPUT_DIR}/results/variants/"*.vcf.gz 2>/dev/null || echo "  No VCF files found"
    else
        echo "  WARNING: Manta failed for ${SAMPLE_NAME}"
    fi
    echo ""
}

# Compress and index the capture BED if needed
if [ ! -f "${CAPTURE_BED}.gz" ]; then
    echo "Preparing capture BED file..."
    bgzip -c "${CAPTURE_BED}" > "${CAPTURE_BED}.gz"
    tabix -p bed "${CAPTURE_BED}.gz"
    echo "Capture BED prepared"
    echo ""
fi

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== Processing ${PEDIGREE} ==="

    PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
    OUTPUT_BASE="${MANTA_DIR}/${PEDIGREE}"

    # Check if BAM files exist
    CHILD_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}.dedup.recal.bam"
    PARENT1_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_fa.dedup.recal.bam"
    PARENT2_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_mo.dedup.recal.bam"

    if [ ! -f "${CHILD_BAM}" ]; then
        echo "WARNING: ${CHILD_BAM} not found, skipping ${PEDIGREE}"
        continue
    fi

    # Run Manta on each sample
    run_manta "${CHILD_BAM}" "${PEDIGREE}_child" "${OUTPUT_BASE}/child"

    if [ -f "${PARENT1_BAM}" ]; then
        run_manta "${PARENT1_BAM}" "${PEDIGREE}_parent1" "${OUTPUT_BASE}/parent1"
    fi

    if [ -f "${PARENT2_BAM}" ]; then
        run_manta "${PARENT2_BAM}" "${PEDIGREE}_parent2" "${OUTPUT_BASE}/parent2"
    fi

    echo ""
done

echo "=== Manta SV Analysis Summary ==="
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "${PEDIGREE}:"

    for SAMPLE in child parent1 parent2; do
        VCF="${MANTA_DIR}/${PEDIGREE}/${SAMPLE}/results/variants/diploidSV.vcf.gz"
        if [ -f "${VCF}" ]; then
            COUNT=$(bcftools view -H "${VCF}" 2>/dev/null | wc -l)
            echo "  ${SAMPLE}: ${COUNT} SV calls"
        fi
    done
    echo ""
done

echo "Manta SV detection completed!"
