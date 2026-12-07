#!/bin/bash
set -eo pipefail

# MEGAnE Mobile Element Analysis
# Detects Alu, LINE1, SVA, and other mobile element insertions

BASE_DIR="/home/user/NGS"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
OUTPUT_DIR="${BASE_DIR}/results/me_analysis/megane"
THREADS=24

echo "=== MEGAnE Mobile Element Analysis ==="
echo ""
echo "Reference: ${REF}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Threads: ${THREADS}"
echo ""

# Create output directory
mkdir -p "${OUTPUT_DIR}"

# Run MEGAnE for each pedigree and sample
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    # Define BAM files
    if [ "${PEDIGREE}" = "Pedigree1" ]; then
        CHILD_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree1.dedup.recal.bam"
        PARENT1_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree1_fa.dedup.recal.bam"
        PARENT2_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree1_mo.dedup.recal.bam"
    elif [ "${PEDIGREE}" = "Pedigree2" ]; then
        CHILD_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree2.dedup.recal.bam"
        PARENT1_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree2_fa.dedup.recal.bam"
        PARENT2_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree2_mo.dedup.recal.bam"
    else
        CHILD_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree3.dedup.recal.bam"
        PARENT1_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree3_fa.dedup.recal.bam"
        PARENT2_BAM="${BASE_DIR}/results/${PEDIGREE}/dedup/Pedigree3_mo.dedup.recal.bam"
    fi

    # Check if BAM files exist
    if [ ! -f "${CHILD_BAM}" ]; then
        echo "  WARNING: Child BAM not found: ${CHILD_BAM}"
        echo "  Skipping ${PEDIGREE}"
        echo ""
        continue
    fi

    # Create pedigree output directory
    PEDIGREE_OUT="${OUTPUT_DIR}/${PEDIGREE}"
    mkdir -p "${PEDIGREE_OUT}"

    # Run MEGAnE for child
    echo "  Running MEGAnE for child..."
    CHILD_OUT="${PEDIGREE_OUT}/child"
    mkdir -p "${CHILD_OUT}"

    docker run --rm \
        -v "${BASE_DIR}:${BASE_DIR}" \
        shoheikojima/megane:v1.0.0.beta \
        MEGAnE \
        -r "${REF}" \
        -b "${CHILD_BAM}" \
        -o "${CHILD_OUT}" \
        -t ${THREADS} 2>&1 | tee "${CHILD_OUT}/megane.log"

    echo "  Child analysis complete"
    echo ""

    # Run MEGAnE for parent1
    if [ -f "${PARENT1_BAM}" ]; then
        echo "  Running MEGAnE for parent1..."
        PARENT1_OUT="${PEDIGREE_OUT}/parent1"
        mkdir -p "${PARENT1_OUT}"

        docker run --rm \
            -v "${BASE_DIR}:${BASE_DIR}" \
            shoheikojima/megane:v1.0.0.beta \
            MEGAnE \
            -r "${REF}" \
            -b "${PARENT1_BAM}" \
            -o "${PARENT1_OUT}" \
            -t ${THREADS} 2>&1 | tee "${PARENT1_OUT}/megane.log"

        echo "  Parent1 analysis complete"
        echo ""
    fi

    # Run MEGAnE for parent2
    if [ -f "${PARENT2_BAM}" ]; then
        echo "  Running MEGAnE for parent2..."
        PARENT2_OUT="${PEDIGREE_OUT}/parent2"
        mkdir -p "${PARENT2_OUT}"

        docker run --rm \
            -v "${BASE_DIR}:${BASE_DIR}" \
            shoheikojima/megane:v1.0.0.beta \
            MEGAnE \
            -r "${REF}" \
            -b "${PARENT2_BAM}" \
            -o "${PARENT2_OUT}" \
            -t ${THREADS} 2>&1 | tee "${PARENT2_OUT}/megane.log"

        echo "  Parent2 analysis complete"
        echo ""
    fi

    echo ""
done

echo "=== MEGAnE Analysis Summary ==="
echo ""

# Summarize results
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    PEDIGREE_OUT="${OUTPUT_DIR}/${PEDIGREE}"

    for SAMPLE in child parent1 parent2; do
        SAMPLE_OUT="${PEDIGREE_OUT}/${SAMPLE}"

        if [ -d "${SAMPLE_OUT}" ]; then
            echo "  ${SAMPLE}:"

            # Check for MEGAnE output files
            if [ -f "${SAMPLE_OUT}/MEI.vcf" ]; then
                ME_COUNT=$(grep -v "^#" "${SAMPLE_OUT}/MEI.vcf" 2>/dev/null | wc -l)
                echo "    Mobile element insertions detected: ${ME_COUNT}"

                # Count by type
                if [ ${ME_COUNT} -gt 0 ]; then
                    ALU_COUNT=$(grep -v "^#" "${SAMPLE_OUT}/MEI.vcf" 2>/dev/null | grep -i "ALU" | wc -l)
                    LINE1_COUNT=$(grep -v "^#" "${SAMPLE_OUT}/MEI.vcf" 2>/dev/null | grep -i "LINE1\|L1" | wc -l)
                    SVA_COUNT=$(grep -v "^#" "${SAMPLE_OUT}/MEI.vcf" 2>/dev/null | grep -i "SVA" | wc -l)

                    echo "      Alu/SINE: ${ALU_COUNT}"
                    echo "      LINE1: ${LINE1_COUNT}"
                    echo "      SVA: ${SVA_COUNT}"
                fi
            else
                echo "    MEGAnE output not found"
            fi
        fi
    done

    echo ""
done

echo "MEGAnE ME analysis completed!"
echo ""
echo "Results location: ${OUTPUT_DIR}"
echo ""
echo "Note: MEGAnE detects novel mobile element insertions (MEI)"
echo "These may include de novo insertions not present in the reference genome"
