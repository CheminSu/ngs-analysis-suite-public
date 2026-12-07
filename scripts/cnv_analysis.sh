#!/bin/bash
set -eo pipefail

# CNV Detection using GATK CNV
# WES-optimized approach

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
CAPTURE_BED="${BASE_DIR}/work/ctr/bam/exome_targets.bed"
CNV_DIR="${BASE_DIR}/results/cnv_analysis"
mkdir -p "${CNV_DIR}"

# Activate conda environment
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate wes

echo "=== CNV Analysis using Read Depth ==="
echo ""

# Check if GATK is available
if ! command -v gatk &> /dev/null; then
    echo "WARNING: GATK not found in conda environment"
    echo "Attempting to use simple read depth analysis instead..."

    # Simple read depth analysis using samtools
    for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
        echo "=== Processing ${PEDIGREE} ==="

        PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
        OUTPUT_DIR="${CNV_DIR}/${PEDIGREE}"
        mkdir -p "${OUTPUT_DIR}"

        for SAMPLE in "${PEDIGREE}" "${PEDIGREE}_fa" "${PEDIGREE}_mo"; do
            BAM="${PEDIGREE_DIR}/dedup/${SAMPLE}.dedup.recal.bam"

            if [ ! -f "${BAM}" ]; then
                echo "  ${BAM} not found, skipping..."
                continue
            fi

            echo "  Calculating depth for ${SAMPLE}..."

            # Calculate depth per region
            samtools depth -b "${CAPTURE_BED}" "${BAM}" \
                | awk '{sum[$1"\t"int($2/100)*100]+=$3; count[$1"\t"int($2/100)*100]++}
                       END {for (reg in sum) print reg"\t"sum[reg]/count[reg]}' \
                > "${OUTPUT_DIR}/${SAMPLE}.depth.bed"

            echo "    Output: ${OUTPUT_DIR}/${SAMPLE}.depth.bed"
        done

        echo ""
    done

    echo "Simple depth analysis completed!"
    exit 0
fi

# If GATK is available, use GATK CNV pipeline
echo "Using GATK CNV pipeline..."

# Function to run GATK CNV
run_gatk_cnv() {
    local BAM="$1"
    local SAMPLE_NAME="$2"
    local OUTPUT_DIR="$3"

    mkdir -p "${OUTPUT_DIR}"

    echo "  Processing ${SAMPLE_NAME}..."

    # Collect read counts
    gatk CollectReadCounts \
        -I "${BAM}" \
        -L "${CAPTURE_BED}" \
        --interval-merging-rule OVERLAPPING_ONLY \
        -O "${OUTPUT_DIR}/${SAMPLE_NAME}.counts.hdf5"

    echo "    Read counts collected"
}

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== Processing ${PEDIGREE} ==="

    PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
    OUTPUT_DIR="${CNV_DIR}/${PEDIGREE}"

    # Check if BAM files exist
    CHILD_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}.dedup.recal.bam"
    PARENT1_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_fa.dedup.recal.bam"
    PARENT2_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_mo.dedup.recal.bam"

    if [ ! -f "${CHILD_BAM}" ]; then
        echo "WARNING: ${CHILD_BAM} not found, skipping ${PEDIGREE}"
        continue
    fi

    # Run GATK CNV on each sample
    run_gatk_cnv "${CHILD_BAM}" "${PEDIGREE}_child" "${OUTPUT_DIR}"

    if [ -f "${PARENT1_BAM}" ]; then
        run_gatk_cnv "${PARENT1_BAM}" "${PEDIGREE}_parent1" "${OUTPUT_DIR}"
    fi

    if [ -f "${PARENT2_BAM}" ]; then
        run_gatk_cnv "${PARENT2_BAM}" "${PEDIGREE}_parent2" "${OUTPUT_DIR}"
    fi

    echo ""
done

echo "CNV analysis completed!"
