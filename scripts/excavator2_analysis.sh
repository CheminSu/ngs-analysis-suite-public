#!/bin/bash
set -eo pipefail

# CNV Detection using Excavator2
# WES-optimized approach

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
CAPTURE_BED="${BASE_DIR}/work/ctr/bam/exome_targets.bed"
EXCAVATOR_DIR="${BASE_DIR}/results/excavator2_analysis"
mkdir -p "${EXCAVATOR_DIR}"

# Activate Excavator2 conda environment
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate excavator2_env

echo "=== CNV Analysis using Excavator2 ==="
echo ""

# Check if Excavator2 is available
if ! command -v EXCAVATORDataPrepare.pl &> /dev/null; then
    echo "ERROR: Excavator2 not found in excavator2_env"
    echo "Attempting to check if it's in a different location..."

    # Check if it's in the excavator2_env
    EXCAVATOR_PATH=$(find /home/user/miniconda3/envs/excavator2_env -name "EXCAVATORDataPrepare.pl" 2>/dev/null | head -1)

    if [ -z "${EXCAVATOR_PATH}" ]; then
        echo "ERROR: Could not find Excavator2 scripts"
        echo "Excavator2 analysis skipped"
        exit 1
    else
        EXCAVATOR_BIN=$(dirname "${EXCAVATOR_PATH}")
        echo "Found Excavator2 at: ${EXCAVATOR_BIN}"
        export PATH="${EXCAVATOR_BIN}:$PATH"
    fi
fi

echo "Excavator2 found, proceeding with analysis..."
echo ""

# Function to run Excavator2
run_excavator2() {
    local BAM="$1"
    local SAMPLE_NAME="$2"
    local OUTPUT_DIR="$3"

    mkdir -p "${OUTPUT_DIR}"

    echo "  Processing ${SAMPLE_NAME} with Excavator2..."

    # Create Excavator2 configuration file
    cat > "${OUTPUT_DIR}/excavator_config.txt" <<EOF
${SAMPLE_NAME}	${BAM}	50000
EOF

    # Excavator2 requires specific directory structure and configuration
    # This is a placeholder - actual Excavator2 setup is complex

    echo "  Excavator2 configuration created for ${SAMPLE_NAME}"
    echo "  Note: Excavator2 requires manual configuration for proper execution"
    echo ""
}

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== Processing ${PEDIGREE} ==="

    PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
    OUTPUT_DIR="${EXCAVATOR_DIR}/${PEDIGREE}"

    # Check if BAM files exist
    CHILD_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}.dedup.recal.bam"
    PARENT1_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_fa.dedup.recal.bam"
    PARENT2_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_mo.dedup.recal.bam"

    if [ ! -f "${CHILD_BAM}" ]; then
        echo "WARNING: ${CHILD_BAM} not found, skipping ${PEDIGREE}"
        continue
    fi

    # Run Excavator2 on each sample
    run_excavator2 "${CHILD_BAM}" "${PEDIGREE}_child" "${OUTPUT_DIR}/child"

    if [ -f "${PARENT1_BAM}" ]; then
        run_excavator2 "${PARENT1_BAM}" "${PEDIGREE}_parent1" "${OUTPUT_DIR}/parent1"
    fi

    if [ -f "${PARENT2_BAM}" ]; then
        run_excavator2 "${PARENT2_BAM}" "${PEDIGREE}_parent2" "${OUTPUT_DIR}/parent2"
    fi

    echo ""
done

echo "Excavator2 configuration completed!"
echo "Note: Excavator2 requires additional manual configuration for execution"
