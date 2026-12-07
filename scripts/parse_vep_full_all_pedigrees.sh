#!/bin/bash
set -eo pipefail

# Parse VEP Full Annotation for All Pedigrees
# Based on vep_parsed_fixed approach

BASE_DIR="/home/user/NGS"
VEP_DIR="${BASE_DIR}/results/vep_analysis_full"
OUTPUT_DIR="${BASE_DIR}/results/vep_parsed_full"
PARSER_SCRIPT="${BASE_DIR}/scripts/active/vcf_annotation/parse_vep_comprehensive.py"

mkdir -p "${OUTPUT_DIR}"

echo "=========================================="
echo "VEP Full Annotation Parsing"
echo "=========================================="
echo "Date: $(date)"
echo ""

# Check parser script
if [ ! -f "$PARSER_SCRIPT" ]; then
    echo "❌ ERROR: Parser script not found: $PARSER_SCRIPT"
    exit 1
fi

# Function to parse one pedigree
parse_pedigree() {
    local PEDIGREE="$1"
    local INPUT_VCF="${VEP_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep_full.vcf.gz"
    local OUTPUT_PREFIX="${OUTPUT_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep_full"

    mkdir -p "${OUTPUT_DIR}/${PEDIGREE}"

    echo "=========================================="
    echo "Parsing: ${PEDIGREE}"
    echo "=========================================="
    echo "  Input:  ${INPUT_VCF}"
    echo "  Output: ${OUTPUT_PREFIX}.tsv"
    echo ""

    if [ ! -f "$INPUT_VCF" ]; then
        echo "⚠️  WARNING: ${INPUT_VCF} not found, skipping"
        echo ""
        return 1
    fi

    # Check variant count
    VARIANT_COUNT=$(bcftools view -H "$INPUT_VCF" | wc -l)
    echo "  Total variants: ${VARIANT_COUNT}"

    # Parse VCF to TSV
    START_TIME=$(date +%s)

    python3 "$PARSER_SCRIPT" \
        -i "$INPUT_VCF" \
        -o "${OUTPUT_PREFIX}.tsv" \
        2>&1 | tee "${OUTPUT_PREFIX}_parse.log"

    PARSE_EXIT_CODE=${PIPESTATUS[0]}

    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))

    if [ $PARSE_EXIT_CODE -eq 0 ]; then
        echo ""
        echo "✓ Parsing completed in ${ELAPSED} seconds"

        if [ -f "${OUTPUT_PREFIX}.tsv" ]; then
            TSV_LINES=$(wc -l < "${OUTPUT_PREFIX}.tsv")
            TSV_SIZE=$(ls -lh "${OUTPUT_PREFIX}.tsv" | awk '{print $5}')
            echo "  Output lines: ${TSV_LINES}"
            echo "  File size: ${TSV_SIZE}"

            # Extract pathogenic variants
            echo ""
            echo "  Extracting pathogenic variants..."
            python3 << PYEOF
import pandas as pd

# Read TSV
df = pd.read_csv('${OUTPUT_PREFIX}.tsv', sep='\t', low_memory=False)
print(f"  Total variants: {len(df)}")

# Extract pathogenic (ClinVar)
pathogenic = df[
    df['ClinVar_CLNSIG'].fillna('').str.contains('Pathogenic|Likely_pathogenic', case=False, na=False)
]
print(f"  ClinVar Pathogenic: {len(pathogenic)}")

if len(pathogenic) > 0:
    pathogenic.to_csv('${OUTPUT_PREFIX}.pathogenic.tsv', sep='\t', index=False)
    print(f"  Saved: ${OUTPUT_PREFIX}.pathogenic.tsv")

# Extract G2P variants
g2p = df[df['G2P_complete'].notna() & (df['G2P_complete'] != '')]
print(f"  G2P variants: {len(g2p)}")

if len(g2p) > 0:
    g2p.to_csv('${OUTPUT_PREFIX}.g2p.tsv', sep='\t', index=False)
    print(f"  Saved: ${OUTPUT_PREFIX}.g2p.tsv")

# Extract high-impact variants
high_impact = df[
    (df['IMPACT'] == 'HIGH') |
    (df['Consequence'].fillna('').str.contains('stop_gained|frameshift|splice_donor|splice_acceptor', case=False, na=False))
]
print(f"  High impact: {len(high_impact)}")

if len(high_impact) > 0:
    high_impact.to_csv('${OUTPUT_PREFIX}.high_impact.tsv', sep='\t', index=False)
    print(f"  Saved: ${OUTPUT_PREFIX}.high_impact.tsv")
PYEOF
        fi
    else
        echo ""
        echo "❌ Parsing failed with exit code: $PARSE_EXIT_CODE"
        echo "  Check log: ${OUTPUT_PREFIX}_parse.log"
    fi

    echo ""
}

# Process all pedigrees
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    parse_pedigree "$PEDIGREE"
done

echo "=========================================="
echo "Parsing Summary"
echo "=========================================="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    TSV_FILE="${OUTPUT_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep_full.tsv"
    PATHO_FILE="${OUTPUT_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep_full.pathogenic.tsv"
    G2P_FILE="${OUTPUT_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep_full.g2p.tsv"

    if [ -f "$TSV_FILE" ]; then
        TOTAL=$(wc -l < "$TSV_FILE")
        PATHO=$([ -f "$PATHO_FILE" ] && wc -l < "$PATHO_FILE" || echo "0")
        G2P=$([ -f "$G2P_FILE" ] && wc -l < "$G2P_FILE" || echo "0")
        SIZE=$(ls -lh "$TSV_FILE" | awk '{print $5}')

        echo "${PEDIGREE}:"
        echo "  Total variants:      $TOTAL"
        echo "  Pathogenic variants: $PATHO"
        echo "  G2P variants:        $G2P"
        echo "  File size:           $SIZE"
        echo ""
    else
        echo "${PEDIGREE}: ❌ NOT PARSED"
        echo ""
    fi
done

echo "=========================================="
echo "Complete!"
echo "=========================================="
echo ""
echo "Output directory: ${OUTPUT_DIR}"
echo ""
