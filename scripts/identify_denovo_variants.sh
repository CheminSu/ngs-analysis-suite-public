#!/bin/bash
set -eo pipefail

# Identify De Novo Variants
# Find variants present in child but absent in both parents

BASE_DIR="/home/user/NGS"
RESULTS_DIR="${BASE_DIR}/results"

# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate wes

echo "=== De Novo Variant Identification ==="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    JOINT_VCF="${RESULTS_DIR}/${PEDIGREE}/joint_calling/${PEDIGREE}_joint.vcf.gz"
    OUTPUT_DIR="${RESULTS_DIR}/${PEDIGREE}/denovo"
    mkdir -p "${OUTPUT_DIR}"

    if [ ! -f "${JOINT_VCF}" ]; then
        echo "  Joint VCF not found: ${JOINT_VCF}"
        echo "  Skipping ${PEDIGREE}"
        echo ""
        continue
    fi

    echo "  Input VCF: ${JOINT_VCF}"

    # Check sample names in VCF
    echo "  Samples in VCF:"
    bcftools query -l "${JOINT_VCF}" | head -5

    # De novo filter strategy:
    # 1. Child has variant (GT = 0/1 or 1/1)
    # 2. Both parents are homozygous reference (GT = 0/0)
    # 3. Minimum quality filters

    OUTPUT_VCF="${OUTPUT_DIR}/${PEDIGREE}_denovo_candidates.vcf.gz"

    echo ""
    echo "  Extracting de novo candidates..."

    # Get sample names from VCF
    CHILD=$(bcftools query -l "${JOINT_VCF}" | head -1)
    PARENT1=$(bcftools query -l "${JOINT_VCF}" | sed -n '2p')
    PARENT2=$(bcftools query -l "${JOINT_VCF}" | sed -n '3p')

    echo "  Child: ${CHILD}"
    echo "  Parent1: ${PARENT1}"
    echo "  Parent2: ${PARENT2}"

    # Filter for de novo variants
    # Child has alt allele, both parents are 0/0
    bcftools view -s "${CHILD},${PARENT1},${PARENT2}" "${JOINT_VCF}" | \
    bcftools view -i 'GT[0]="alt" && GT[1]="ref" && GT[2]="ref"' | \
    bcftools view -i 'QUAL>=30 && INFO/DP>=10' -Oz -o "${OUTPUT_VCF}"

    if [ -f "${OUTPUT_VCF}" ]; then
        tabix -p vcf "${OUTPUT_VCF}"

        # Count de novo candidates
        DENOVO_COUNT=$(bcftools view -H "${OUTPUT_VCF}" | wc -l)
        echo "  De novo candidates found: ${DENOVO_COUNT}"

        if [ ${DENOVO_COUNT} -gt 0 ]; then
            # Create summary TSV
            echo "  Creating summary table..."
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t[%GT\t]\n' \
                "${OUTPUT_VCF}" > "${OUTPUT_DIR}/${PEDIGREE}_denovo_summary.tsv"

            # Add header
            echo -e "CHROM\tPOS\tREF\tALT\tQUAL\tDP\tCHILD_GT\tPARENT1_GT\tPARENT2_GT" | \
                cat - "${OUTPUT_DIR}/${PEDIGREE}_denovo_summary.tsv" > \
                "${OUTPUT_DIR}/${PEDIGREE}_denovo_summary_with_header.tsv"
            mv "${OUTPUT_DIR}/${PEDIGREE}_denovo_summary_with_header.tsv" \
                "${OUTPUT_DIR}/${PEDIGREE}_denovo_summary.tsv"

            # Show top 20 de novo variants
            echo ""
            echo "  Top 20 de novo candidates (by quality):"
            bcftools query -f '%CHROM:%POS %REF>%ALT QUAL=%QUAL DP=%INFO/DP\n' \
                "${OUTPUT_VCF}" | sort -t= -k2 -rn | head -20 | \
                awk '{printf "    %s\n", $0}'

            # Count by type
            SNV_COUNT=$(bcftools view -H "${OUTPUT_VCF}" | \
                awk 'length($4)==1 && length($5)==1' | wc -l)
            INDEL_COUNT=$(bcftools view -H "${OUTPUT_VCF}" | \
                awk 'length($4)!=1 || length($5)!=1' | wc -l)

            echo ""
            echo "  Variant types:"
            echo "    SNVs: ${SNV_COUNT}"
            echo "    Indels: ${INDEL_COUNT}"
        fi
    fi

    echo ""
done

echo "=== De Novo Analysis Summary ==="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    DENOVO_VCF="${RESULTS_DIR}/${PEDIGREE}/denovo/${PEDIGREE}_denovo_candidates.vcf.gz"
    if [ -f "${DENOVO_VCF}" ]; then
        COUNT=$(bcftools view -H "${DENOVO_VCF}" | wc -l)
        echo "${PEDIGREE}: ${COUNT} de novo candidates"
    fi
done

echo ""
echo "De novo variant identification completed!"
echo ""
echo "Note: These are CANDIDATES requiring validation:"
echo "  - Sanger sequencing confirmation recommended"
echo "  - Check for sequencing artifacts"
echo "  - Review read alignments in IGV"
echo "  - Consider trio-aware variant callers for refinement"
