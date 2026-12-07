#!/bin/bash
set -eo pipefail

# Structural Variant Detection using Delly
# Will run on all Pedigrees

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
SV_DIR="${BASE_DIR}/results/sv_analysis"
mkdir -p "${SV_DIR}"

# Activate conda environment
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate wes

echo "=== Structural Variant Detection with Delly ==="
echo ""

# Function to run Delly on a BAM file
run_delly() {
    local BAM="$1"
    local SAMPLE_NAME="$2"
    local OUTPUT_DIR="$3"

    mkdir -p "${OUTPUT_DIR}"

    echo "Running Delly on ${SAMPLE_NAME}..."

    # Run Delly for different SV types
    for SVTYPE in DEL DUP INV TRA INS; do
        echo "  Detecting ${SVTYPE}..."
        delly call \
            -t ${SVTYPE} \
            -g "${REF}" \
            -o "${OUTPUT_DIR}/${SAMPLE_NAME}.${SVTYPE}.bcf" \
            "${BAM}"

        # Convert to VCF and compress
        bcftools view "${OUTPUT_DIR}/${SAMPLE_NAME}.${SVTYPE}.bcf" \
            | bgzip -c > "${OUTPUT_DIR}/${SAMPLE_NAME}.${SVTYPE}.vcf.gz"
        bcftools index -t "${OUTPUT_DIR}/${SAMPLE_NAME}.${SVTYPE}.vcf.gz"
    done

    echo "  Merging SV types for ${SAMPLE_NAME}..."
    bcftools concat -a \
        "${OUTPUT_DIR}/${SAMPLE_NAME}".*.vcf.gz \
        | bgzip -c > "${OUTPUT_DIR}/${SAMPLE_NAME}.all_sv.vcf.gz"
    bcftools index -t "${OUTPUT_DIR}/${SAMPLE_NAME}.all_sv.vcf.gz"

    echo "  Completed ${SAMPLE_NAME}"
    echo ""
}

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== Processing ${PEDIGREE} ==="

    PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
    OUTPUT_DIR="${SV_DIR}/${PEDIGREE}"

    # Check if BAM files exist
    CHILD_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}.dedup.recal.bam"
    PARENT1_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_fa.dedup.recal.bam"
    PARENT2_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_mo.dedup.recal.bam"

    if [ ! -f "${CHILD_BAM}" ]; then
        echo "WARNING: ${CHILD_BAM} not found, skipping ${PEDIGREE}"
        continue
    fi

    # Run Delly on each sample
    run_delly "${CHILD_BAM}" "${PEDIGREE}_child" "${OUTPUT_DIR}"

    if [ -f "${PARENT1_BAM}" ]; then
        run_delly "${PARENT1_BAM}" "${PEDIGREE}_parent1" "${OUTPUT_DIR}"
    fi

    if [ -f "${PARENT2_BAM}" ]; then
        run_delly "${PARENT2_BAM}" "${PEDIGREE}_parent2" "${OUTPUT_DIR}"
    fi

    # Merge all samples in the pedigree using SURVIVOR
    echo "Merging SVs across ${PEDIGREE} samples with SURVIVOR..."

    # Create file list
    SURVIVOR_LIST="${OUTPUT_DIR}/survivor_list.txt"
    ls "${OUTPUT_DIR}"/*_all_sv.vcf.gz > "${SURVIVOR_LIST}"

    # Run SURVIVOR merge
    # Parameters: max distance=1000bp, min support=1, use type=1, use strand=1, estimate distance=0, min size=50
    SURVIVOR merge \
        "${SURVIVOR_LIST}" \
        1000 \
        1 \
        1 \
        1 \
        0 \
        50 \
        "${OUTPUT_DIR}/${PEDIGREE}_merged_sv.vcf"

    # Compress and index
    bgzip -f "${OUTPUT_DIR}/${PEDIGREE}_merged_sv.vcf"
    bcftools index -t "${OUTPUT_DIR}/${PEDIGREE}_merged_sv.vcf.gz"

    echo ""
    echo "${PEDIGREE} SV analysis completed!"
    echo "Output: ${OUTPUT_DIR}/${PEDIGREE}_merged_sv.vcf.gz"
    echo ""
done

echo "=== SV Analysis Summary ==="
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    MERGED_VCF="${SV_DIR}/${PEDIGREE}/${PEDIGREE}_merged_sv.vcf.gz"
    if [ -f "${MERGED_VCF}" ]; then
        echo "${PEDIGREE}:"
        bcftools stats "${MERGED_VCF}" | grep "^SN" | head -5
        echo ""
    fi
done

echo "SV detection completed!"
