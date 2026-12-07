#!/bin/bash
set -eo pipefail

# Mobile Element Analysis using Manta results
# Since MEGAnE Docker image has issues, we'll use Manta's insertion calls

BASE_DIR="/home/user/NGS"
ME_DIR="${BASE_DIR}/results/me_analysis"
mkdir -p "${ME_DIR}"

# Activate conda environment
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate wes

echo "=== Mobile Element Insertion Analysis using Manta ===" echo ""
echo "Extracting potential MEI events from Manta SV calls..."
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    MANTA_VCF="${BASE_DIR}/results/${PEDIGREE}/manta/results/variants/diploidSV.vcf.gz"
    OUTPUT_DIR="${ME_DIR}/${PEDIGREE}"
    mkdir -p "${OUTPUT_DIR}"

    if [ ! -f "${MANTA_VCF}" ]; then
        echo "  WARNING: Manta VCF not found: ${MANTA_VCF}"
        echo "  Skipping ${PEDIGREE}"
        echo ""
        continue
    fi

    # Extract insertions (potential MEI)
    echo "  Extracting insertions from Manta..."
    bcftools view -i 'SVTYPE="INS"' "${MANTA_VCF}" \
        | bgzip -c > "${OUTPUT_DIR}/${PEDIGREE}_insertions.vcf.gz"
    bcftools index -t "${OUTPUT_DIR}/${PEDIGREE}_insertions.vcf.gz"

    # Count insertions
    INS_COUNT=$(bcftools view -H "${OUTPUT_DIR}/${PEDIGREE}_insertions.vcf.gz" | wc -l)
    echo "  Found ${INS_COUNT} insertion events"

    # Extract large insertions (>= 50bp, likely MEI)
    echo "  Extracting large insertions (>= 50bp)..."
    bcftools view -i 'SVTYPE="INS" && SVLEN>=50' "${MANTA_VCF}" \
        | bgzip -c > "${OUTPUT_DIR}/${PEDIGREE}_large_insertions.vcf.gz"
    bcftools index -t "${OUTPUT_DIR}/${PEDIGREE}_large_insertions.vcf.gz"

    # Count large insertions
    LARGE_INS_COUNT=$(bcftools view -H "${OUTPUT_DIR}/${PEDIGREE}_large_insertions.vcf.gz" | wc -l)
    echo "  Found ${LARGE_INS_COUNT} large insertion events (>= 50bp)"

    # Create summary stats
    echo "  Creating summary statistics..."
    bcftools stats "${OUTPUT_DIR}/${PEDIGREE}_insertions.vcf.gz" \
        > "${OUTPUT_DIR}/${PEDIGREE}_insertions_stats.txt"

    echo "  Output files:"
    echo "    - ${OUTPUT_DIR}/${PEDIGREE}_insertions.vcf.gz"
    echo "    - ${OUTPUT_DIR}/${PEDIGREE}_large_insertions.vcf.gz"
    echo "    - ${OUTPUT_DIR}/${PEDIGREE}_insertions_stats.txt"
    echo ""
done

echo "=== Summary ==="
echo ""
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    INS_VCF="${ME_DIR}/${PEDIGREE}/${PEDIGREE}_insertions.vcf.gz"
    LARGE_INS_VCF="${ME_DIR}/${PEDIGREE}/${PEDIGREE}_large_insertions.vcf.gz"

    if [ -f "${INS_VCF}" ]; then
        echo "${PEDIGREE}:"
        echo "  Total insertions: $(bcftools view -H ${INS_VCF} | wc -l)"
        echo "  Large insertions (>=50bp): $(bcftools view -H ${LARGE_INS_VCF} | wc -l)"
        echo ""
    fi
done

echo "ME analysis (Manta-based) completed!"
echo ""
echo "Note: For more comprehensive ME detection, consider:"
echo "  - MELT (Mobile Element Locator Tool)"
echo "  - Mobster"
echo "  - TEBreak"
