#!/bin/bash
set -eo pipefail

# Mobile Element and Repeat Analysis using MEGAnE
# MEGAnE: Mobile Element Genome Analyzer

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
ME_DIR="${BASE_DIR}/results/me_analysis"
mkdir -p "${ME_DIR}"

echo "=== Mobile Element and Repeat Analysis with MEGAnE ==="
echo ""

# Check if MEGAnE Docker image is available
if ! docker images | grep -q "megane"; then
    echo "Pulling MEGAnE Docker image..."
    docker pull shoheikojima/megane:v1.0.0.beta
fi

# Function to run MEGAnE
run_megane() {
    local BAM="$1"
    local SAMPLE_NAME="$2"
    local OUTPUT_DIR="$3"

    mkdir -p "${OUTPUT_DIR}"

    echo "  Running MEGAnE on ${SAMPLE_NAME}..."

    # MEGAnE requires specific directory structure
    MEGANE_OUTPUT="${OUTPUT_DIR}/${SAMPLE_NAME}_megane"
    mkdir -p "${MEGANE_OUTPUT}"

    # Run MEGAnE Docker
    echo "  Executing: docker run -v ${BASE_DIR}:${BASE_DIR} shoheikojima/megane:v1.0.0.beta megane -r ${REF} -b ${BAM} -o ${MEGANE_OUTPUT} -t $(nproc)"

    docker run -v ${BASE_DIR}:${BASE_DIR} shoheikojima/megane:v1.0.0.beta \
        megane \
        -r ${REF} \
        -b ${BAM} \
        -o ${MEGANE_OUTPUT} \
        -t $(nproc)

    if [ $? -eq 0 ]; then
        echo "  MEGAnE completed for ${SAMPLE_NAME}"
    else
        echo "  WARNING: MEGAnE failed for ${SAMPLE_NAME}"
    fi
    echo ""
}

# Alternative: Use RepeatMasker for repeat annotation
echo "Checking for RepeatMasker..."

if command -v RepeatMasker &> /dev/null; then
    echo "RepeatMasker found, can be used for repeat masking"

    for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
        echo "=== ${PEDIGREE} ==="

        PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
        OUTPUT_DIR="${ME_DIR}/${PEDIGREE}"

        # For RepeatMasker, we would need assembled sequences or variant calls
        # This is a placeholder for the workflow

        echo "  RepeatMasker workflow would process variant sequences"
        echo "  Output directory: ${OUTPUT_DIR}"
        echo ""
    done
else
    echo "RepeatMasker not found"
fi

# Document MEGAnE usage for each pedigree
echo ""
echo "=== MEGAnE Analysis Setup ==="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    PEDIGREE_DIR="${BASE_DIR}/results/${PEDIGREE}"
    OUTPUT_DIR="${ME_DIR}/${PEDIGREE}"
    mkdir -p "${OUTPUT_DIR}"

    # Check if BAM files exist
    CHILD_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}.dedup.recal.bam"
    PARENT1_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_fa.dedup.recal.bam"
    PARENT2_BAM="${PEDIGREE_DIR}/dedup/${PEDIGREE}_mo.dedup.recal.bam"

    if [ ! -f "${CHILD_BAM}" ]; then
        echo "WARNING: ${CHILD_BAM} not found, skipping ${PEDIGREE}"
        continue
    fi

    # Document MEGAnE commands for each sample
    run_megane "${CHILD_BAM}" "${PEDIGREE}_child" "${OUTPUT_DIR}"

    if [ -f "${PARENT1_BAM}" ]; then
        run_megane "${PARENT1_BAM}" "${PEDIGREE}_parent1" "${OUTPUT_DIR}"
    fi

    if [ -f "${PARENT2_BAM}" ]; then
        run_megane "${PARENT2_BAM}" "${PEDIGREE}_parent2" "${OUTPUT_DIR}"
    fi

    echo ""
done

echo "=== Alternative: Using manta for MEI detection ==="
echo ""
echo "Manta has already been run and can detect Mobile Element Insertions (MEI)"
echo "Check the Manta output VCFs for SVTYPE=INS which may include MEI events"
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    MANTA_VCF="${BASE_DIR}/results/${PEDIGREE}/manta/results/variants/diploidSV.vcf.gz"
    if [ -f "${MANTA_VCF}" ]; then
        echo "${PEDIGREE} Manta results: ${MANTA_VCF}"
        echo "  To extract potential MEI:"
        echo "  bcftools view -i 'SVTYPE=\"INS\"' ${MANTA_VCF} | grep -v \"#\" | wc -l"
        echo ""
    fi
done

echo "ME/Repeat analysis documentation completed!"
echo ""
echo "Next steps:"
echo "1. For full MEGAnE analysis, run the documented commands manually"
echo "2. Check Manta output for MEI events"
echo "3. Consider using specialized ME callers like MELT or Mobster for WES data"
