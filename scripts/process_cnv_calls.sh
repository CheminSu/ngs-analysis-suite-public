#!/bin/bash
set -eo pipefail

# Process CNV Read Counts to Call Copy Number Variants
# Uses GATK DenoiseReadCounts and CallCopyRatioSegments

BASE_DIR="/home/user/NGS"
CNV_DIR="${BASE_DIR}/results/cnv_analysis"
GATK="/home/user/miniconda3/envs/wes/bin/gatk"

# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate wes

echo "=== Processing CNV Read Counts to Call CNVs ==="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    PEDIGREE_DIR="${CNV_DIR}/${PEDIGREE}"

    if [ ! -d "${PEDIGREE_DIR}" ]; then
        echo "  Directory not found, skipping..."
        continue
    fi

    for SAMPLE in child parent1 parent2; do
        echo ""
        echo "  Processing ${SAMPLE}..."

        SAMPLE_NAME="${PEDIGREE}_${SAMPLE}"
        COUNTS_HDF5="${PEDIGREE_DIR}/${SAMPLE_NAME}.counts.hdf5"

        if [ ! -f "${COUNTS_HDF5}" ]; then
            echo "    WARNING: Counts file not found: ${COUNTS_HDF5}"
            continue
        fi

        # Denoise read counts
        echo "    Denoising read counts..."
        DENOISED_CR="${PEDIGREE_DIR}/${SAMPLE_NAME}.denoisedCR.tsv"
        STANDARDIZED_CR="${PEDIGREE_DIR}/${SAMPLE_NAME}.standardizedCR.tsv"

        ${GATK} DenoiseReadCounts \
            -I "${COUNTS_HDF5}" \
            --standardized-copy-ratios "${STANDARDIZED_CR}" \
            --denoised-copy-ratios "${DENOISED_CR}" \
            2>&1 | grep -E "INFO|WARNING|ERROR" || true

        if [ ! -f "${DENOISED_CR}" ]; then
            echo "    ERROR: Denoising failed"
            continue
        fi

        # Call copy ratio segments
        echo "    Calling copy number segments..."
        SEGMENTS="${PEDIGREE_DIR}/${SAMPLE_NAME}.cr.seg"

        ${GATK} CallCopyRatioSegments \
            -I "${DENOISED_CR}" \
            -O "${SEGMENTS}" \
            2>&1 | grep -E "INFO|WARNING|ERROR" || true

        if [ -f "${SEGMENTS}" ]; then
            echo "    Copy number segments called successfully"

            # Count significant CNV calls
            CNV_COUNT=$(awk -F'\t' 'NR>1 && ($5 == "+" || $5 == "-")' "${SEGMENTS}" | wc -l)
            echo "    Significant CNV calls: ${CNV_COUNT}"

            if [ ${CNV_COUNT} -gt 0 ]; then
                echo "    Top CNV calls:"
                awk -F'\t' 'NR>1 && ($5 == "+" || $5 == "-") {printf "      %s:%s-%s %s\n", $1, $2, $3, $5}' "${SEGMENTS}" | head -10
            fi
        else
            echo "    ERROR: CNV calling failed"
        fi
    done

    echo ""
done

echo "=== CNV Processing Summary ==="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "${PEDIGREE}:"
    for SAMPLE in child parent1 parent2; do
        SAMPLE_NAME="${PEDIGREE}_${SAMPLE}"
        SEGMENTS="${CNV_DIR}/${PEDIGREE}/${SAMPLE_NAME}.cr.seg"

        if [ -f "${SEGMENTS}" ]; then
            CNV_COUNT=$(awk -F'\t' 'NR>1 && ($5 == "+" || $5 == "-")' "${SEGMENTS}" | wc -l)
            GAIN=$(awk -F'\t' 'NR>1 && $5 == "+"' "${SEGMENTS}" | wc -l)
            LOSS=$(awk -F'\t' 'NR>1 && $5 == "-"' "${SEGMENTS}" | wc -l)
            echo "  ${SAMPLE}: ${CNV_COUNT} CNVs (${GAIN} gains, ${LOSS} losses)"
        fi
    done
    echo ""
done

echo "CNV processing completed!"
