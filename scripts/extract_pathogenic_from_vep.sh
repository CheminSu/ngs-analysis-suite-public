#!/bin/bash
set -eo pipefail

# Extract Pathogenic Variants from VEP-annotated VCF
# Focuses on high-impact, clinically relevant variants

BASE_DIR="/home/user/NGS"
VEP_DIR="${BASE_DIR}/results/vep_analysis"

echo "=== Extracting Pathogenic Variants from VEP Results ==="
echo ""

# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate wes

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== ${PEDIGREE} ==="

    VEP_VCF="${VEP_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep.vcf.gz"

    if [ ! -f "${VEP_VCF}" ]; then
        echo "  VEP VCF not found (still processing or failed): ${VEP_VCF}"
        echo ""
        continue
    fi

    OUTPUT_DIR="${VEP_DIR}/${PEDIGREE}/pathogenic"
    mkdir -p "${OUTPUT_DIR}"

    echo "  Processing VEP-annotated VCF..."

    # Extract key pathogenic categories:
    # 1. HIGH impact variants (stop_gained, frameshift, splice_donor/acceptor)
    # 2. ClinVar pathogenic
    # 3. High SpliceAI scores (>0.5)
    # 4. Loss-of-function variants in constrained genes

    # High impact variants
    echo "  Extracting HIGH impact variants..."
    bcftools view -H "${VEP_VCF}" | \
        grep -E "HIGH|stop_gained|frameshift|splice_donor|splice_acceptor" > \
        "${OUTPUT_DIR}/high_impact_variants.txt" 2>/dev/null || touch "${OUTPUT_DIR}/high_impact_variants.txt"

    HIGH_COUNT=$(wc -l < "${OUTPUT_DIR}/high_impact_variants.txt")
    echo "    HIGH impact variants: ${HIGH_COUNT}"

    # Pathogenic/Likely Pathogenic from ClinVar (if available)
    echo "  Extracting ClinVar pathogenic variants..."
    bcftools view -H "${VEP_VCF}" | \
        grep -E "pathogenic|likely_pathogenic" | \
        grep -v "benign" > \
        "${OUTPUT_DIR}/clinvar_pathogenic.txt" 2>/dev/null || touch "${OUTPUT_DIR}/clinvar_pathogenic.txt"

    CLINVAR_COUNT=$(wc -l < "${OUTPUT_DIR}/clinvar_pathogenic.txt")
    echo "    ClinVar pathogenic: ${CLINVAR_COUNT}"

    # High SpliceAI scores
    echo "  Extracting high SpliceAI scores (>0.5)..."
    bcftools view -H "${VEP_VCF}" | \
        grep "SpliceAI" | \
        awk '$0 ~ /SpliceAI=[^;]*\|[0-9.]+/ {
            match($0, /SpliceAI=[^;]*\|([0-9.]+)/, arr);
            if (arr[1] > 0.5) print
        }' > "${OUTPUT_DIR}/high_spliceai.txt" 2>/dev/null || touch "${OUTPUT_DIR}/high_spliceai.txt"

    SPLICEAI_COUNT=$(wc -l < "${OUTPUT_DIR}/high_spliceai.txt")
    echo "    High SpliceAI (>0.5): ${SPLICEAI_COUNT}"

    # G2P matches (Gene2Phenotype)
    echo "  Extracting G2P disease gene matches..."
    bcftools view -H "${VEP_VCF}" | \
        grep "G2P" > \
        "${OUTPUT_DIR}/g2p_matches.txt" 2>/dev/null || touch "${OUTPUT_DIR}/g2p_matches.txt"

    G2P_COUNT=$(wc -l < "${OUTPUT_DIR}/g2p_matches.txt")
    echo "    G2P disease genes: ${G2P_COUNT}"

    # Create summary
    echo "  Creating pathogenic variant summary..."
    cat > "${OUTPUT_DIR}/pathogenic_summary.txt" <<EOF
=== ${PEDIGREE} Pathogenic Variant Summary ===

HIGH Impact Variants: ${HIGH_COUNT}
ClinVar Pathogenic/Likely Pathogenic: ${CLINVAR_COUNT}
High SpliceAI Score (>0.5): ${SPLICEAI_COUNT}
G2P Disease Gene Matches: ${G2P_COUNT}

Files:
  - high_impact_variants.txt
  - clinvar_pathogenic.txt
  - high_spliceai.txt
  - g2p_matches.txt

Note: Manual review required for clinical interpretation
EOF

    cat "${OUTPUT_DIR}/pathogenic_summary.txt"
    echo ""
done

echo "=== Pathogenic Variant Extraction Complete ==="
echo ""
echo "Next steps:"
echo "  1. Review high-impact variants in disease-associated genes"
echo "  2. Cross-reference with de novo variants"
echo "  3. Check segregation with phenotype"
echo "  4. Validate candidates with Sanger sequencing"
