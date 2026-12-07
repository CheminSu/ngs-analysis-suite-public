#!/bin/bash
set -eo pipefail

# Mobile Element Analysis from Manta SV Results
# Extract and characterize insertion variants that could be mobile elements

BASE_DIR="/home/user/NGS"
MANTA_DIR="${BASE_DIR}/results/manta_analysis"
ME_DIR="${BASE_DIR}/results/me_analysis"
REF="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

mkdir -p "${ME_DIR}"

echo "=== Mobile Element (ME) Analysis from Manta Results ==="
echo ""

# Activate conda environment with bcftools
source ~/miniconda3/etc/profile.d/conda.sh
conda activate wes

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    PEDIGREE_ME_DIR="${ME_DIR}/${PEDIGREE}"
    mkdir -p "${PEDIGREE_ME_DIR}"

    for SAMPLE in child parent1 parent2; do
        echo ""
        echo "  Processing ${SAMPLE}..."

        # Path to Manta results
        MANTA_VCF="${MANTA_DIR}/${PEDIGREE}/${SAMPLE}/results/variants/diploidSV.vcf.gz"

        if [ ! -f "${MANTA_VCF}" ]; then
            echo "    WARNING: Manta VCF not found: ${MANTA_VCF}"
            continue
        fi

        SAMPLE_NAME="${PEDIGREE}_${SAMPLE}"
        OUTPUT_PREFIX="${PEDIGREE_ME_DIR}/${SAMPLE_NAME}"

        # Extract insertions (potential mobile elements)
        echo "    Extracting insertions..."
        bcftools view -H "${MANTA_VCF}" | grep 'SVTYPE=INS' > "${OUTPUT_PREFIX}_insertions.txt" 2>/dev/null || true

        if [ -f "${OUTPUT_PREFIX}_insertions.txt" ]; then
            INS_COUNT=$(wc -l < "${OUTPUT_PREFIX}_insertions.txt")
            echo "    Total insertions found: ${INS_COUNT}"

            if [ ${INS_COUNT} -gt 0 ]; then
                # Parse insertion details
                echo "    Analyzing insertion sizes..."

                awk -F'\t' '{
                    chr = $1
                    pos = $2
                    info = $8

                    # Extract SVLEN if available
                    if (match(info, /SVLEN=([0-9]+)/, arr)) {
                        size = arr[1]
                    } else if (match(info, /INSLEN=([0-9]+)/, arr)) {
                        size = arr[1]
                    } else {
                        size = "unknown"
                    }

                    printf "%s\t%s\t%s\n", chr, pos, size
                }' "${OUTPUT_PREFIX}_insertions.txt" > "${OUTPUT_PREFIX}_insertion_summary.tsv"

                # Categorize by size (potential ME types)
                # Alu: ~300bp, LINE1: 6kb, SVA: ~2kb, SINE: ~100-300bp
                echo "    Insertion size distribution:"
                echo "      Small (50-500bp, potential Alu/SINE):"
                awk -F'\t' '$3 ~ /^[0-9]+$/ && $3 >= 50 && $3 <= 500' "${OUTPUT_PREFIX}_insertion_summary.tsv" | wc -l | xargs echo "        "

                echo "      Medium (500-2000bp, potential SVA):"
                awk -F'\t' '$3 ~ /^[0-9]+$/ && $3 > 500 && $3 <= 2000' "${OUTPUT_PREFIX}_insertion_summary.tsv" | wc -l | xargs echo "        "

                echo "      Large (>2000bp, potential LINE1):"
                awk -F'\t' '$3 ~ /^[0-9]+$/ && $3 > 2000' "${OUTPUT_PREFIX}_insertion_summary.tsv" | wc -l | xargs echo "        "

                # Extract top insertions
                echo "    Top 10 largest insertions:"
                awk -F'\t' '$3 ~ /^[0-9]+$/' "${OUTPUT_PREFIX}_insertion_summary.tsv" | \
                    sort -t$'\t' -k3 -rn | \
                    head -10 | \
                    awk -F'\t' '{printf "      %s:%s (size: %s bp)\n", $1, $2, $3}'
            fi
        fi
    done

    echo ""
done

echo "=== ME Analysis Summary ==="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "${PEDIGREE}:"
    for SAMPLE in child parent1 parent2; do
        SAMPLE_NAME="${PEDIGREE}_${SAMPLE}"
        INS_FILE="${ME_DIR}/${PEDIGREE}/${SAMPLE_NAME}_insertions.txt"
        if [ -f "${INS_FILE}" ]; then
            COUNT=$(wc -l < "${INS_FILE}")
            echo "  ${SAMPLE}: ${COUNT} insertions"
        fi
    done
    echo ""
done

echo "ME analysis completed!"
echo ""
echo "Note: This analysis extracted insertions from Manta results."
echo "For comprehensive ME detection with sequence-level classification:"
echo "  - Install MELT (Mobile Element Locator Tool)"
echo "  - Use Mobster or TEBreak"
echo "  - Run RepeatMasker on inserted sequences"
