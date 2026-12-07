#!/bin/bash
#===============================================================================
# VEP Filter with bcftools +split-vep
# ====================================
# bcftools +split-vep を使った高速VEPフィルタリング
#
# 特徴:
# - CSQフィールドを個別INFOに展開してから数値フィルタリング
# - 従来のgrep/awkより正確かつ高速
# - 複合条件も簡単に指定可能
#
# Usage:
#   ./vep_filter_splitvep.sh <input.vcf.gz> <output_prefix> [options]
#
# Options:
#   --af-max <float>        Max allele frequency (default: 0.01)
#   --spliceai-min <float>  Min SpliceAI score (default: 0.5)
#   --am-min <float>        Min AlphaMissense score (default: 0.9)
#   --canonical             Only canonical transcripts
#   --high-impact           Only HIGH impact variants
#   --threads <int>         Number of threads (default: 4)
#
#===============================================================================

set -e
set -o pipefail

# Defaults
AF_MAX=0.01
SPLICEAI_MIN=0.5
AM_MIN=0.9
CANONICAL_ONLY=false
HIGH_IMPACT_ONLY=false
THREADS=4

# Parse arguments
INPUT_VCF=""
OUTPUT_PREFIX=""

while [[ $# -gt 0 ]]; do
    case $1 in
        --af-max)
            AF_MAX="$2"
            shift 2
            ;;
        --spliceai-min)
            SPLICEAI_MIN="$2"
            shift 2
            ;;
        --am-min)
            AM_MIN="$2"
            shift 2
            ;;
        --canonical)
            CANONICAL_ONLY=true
            shift
            ;;
        --high-impact)
            HIGH_IMPACT_ONLY=true
            shift
            ;;
        --threads)
            THREADS="$2"
            shift 2
            ;;
        -h|--help)
            head -30 "$0" | tail -25
            exit 0
            ;;
        *)
            if [[ -z "$INPUT_VCF" ]]; then
                INPUT_VCF="$1"
            elif [[ -z "$OUTPUT_PREFIX" ]]; then
                OUTPUT_PREFIX="$1"
            fi
            shift
            ;;
    esac
done

if [[ -z "$INPUT_VCF" ]] || [[ -z "$OUTPUT_PREFIX" ]]; then
    echo "Usage: $0 <input.vcf.gz> <output_prefix> [options]"
    exit 1
fi

if [[ ! -f "$INPUT_VCF" ]]; then
    echo "Error: Input file not found: $INPUT_VCF"
    exit 1
fi

echo "==============================================================================="
echo " VEP Filter with bcftools +split-vep"
echo "==============================================================================="
echo " Input:       $INPUT_VCF"
echo " Output:      ${OUTPUT_PREFIX}_*.vcf.gz"
echo " AF Max:      $AF_MAX"
echo " SpliceAI:    >= $SPLICEAI_MIN"
echo " AlphaMissense: >= $AM_MIN"
echo " Canonical:   $CANONICAL_ONLY"
echo " High Impact: $HIGH_IMPACT_ONLY"
echo " Threads:     $THREADS"
echo "==============================================================================="

# Check if input has CSQ
if ! bcftools view -h "$INPUT_VCF" | grep -q "##INFO=<ID=CSQ"; then
    echo "Error: Input VCF does not contain CSQ (VEP annotation)"
    exit 1
fi

# List available fields
echo ""
echo "[Step 1] Available VEP fields:"
bcftools +split-vep -l "$INPUT_VCF" | head -20
echo "... (total $(bcftools +split-vep -l "$INPUT_VCF" | wc -l) fields)"

# =============================================================================
# Filter 1: AF Filtered (rare variants)
# =============================================================================
echo ""
echo "[Step 2] AF Filtering (MAX_AF < $AF_MAX)..."

# Use +split-vep with filter
# Note: split-vep creates new INFO fields from CSQ
bcftools +split-vep "$INPUT_VCF" -c CSQ \
    -f '%Consequence,%IMPACT,%SYMBOL,%Gene,%Feature,%HGVSc,%HGVSp,%CANONICAL,%CLIN_SIG,%MAX_AF,%gnomADe_AF,%gnomADg_AF,%REVEL_score,%CADD_phred,%AlphaMissense_score,%SpliceAI_pred_DS_AG,%SpliceAI_pred_DS_AL,%SpliceAI_pred_DS_DG,%SpliceAI_pred_DS_DL,%gnomAD_pLI,%gnomAD_LOEUF,%HGMD_CLASS' \
    -d \
    2>/dev/null \
| bcftools filter -i "MAX_AF<$AF_MAX || MAX_AF=\".\" || MAX_AF=\"\"" \
    --threads $THREADS \
    -Oz -o "${OUTPUT_PREFIX}_af_filtered.vcf.gz"

tabix -f -p vcf "${OUTPUT_PREFIX}_af_filtered.vcf.gz"
AF_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}_af_filtered.vcf.gz" 2>/dev/null | wc -l)
echo "  AF filtered: $AF_COUNT variants"

# =============================================================================
# Filter 2: HIGH Impact (Loss-of-Function)
# =============================================================================
echo ""
echo "[Step 3] Extracting HIGH Impact variants..."

bcftools +split-vep "$INPUT_VCF" -c CSQ \
    -f '%Consequence,%IMPACT,%SYMBOL,%Gene,%Feature,%HGVSc,%HGVSp,%CANONICAL,%gnomAD_pLI,%gnomAD_LOEUF' \
    -d \
    -i 'IMPACT="HIGH"' \
    2>/dev/null \
| bgzip -@ $THREADS -c > "${OUTPUT_PREFIX}_HIGH_impact.vcf.gz"

tabix -f -p vcf "${OUTPUT_PREFIX}_HIGH_impact.vcf.gz"
HIGH_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}_HIGH_impact.vcf.gz" 2>/dev/null | wc -l)
echo "  HIGH impact: $HIGH_COUNT variants"

# =============================================================================
# Filter 3: SpliceAI High Score
# =============================================================================
echo ""
echo "[Step 4] Extracting SpliceAI >= $SPLICEAI_MIN..."

# For numeric comparison, we need to handle multiple SpliceAI fields
# Use split-vep to expand, then filter
bcftools +split-vep "$INPUT_VCF" -c CSQ \
    -f '%Consequence,%IMPACT,%SYMBOL,%Gene,%Feature,%HGVSc,%HGVSp,%SpliceAI_pred_DS_AG,%SpliceAI_pred_DS_AL,%SpliceAI_pred_DS_DG,%SpliceAI_pred_DS_DL' \
    -d \
    -i "SpliceAI_pred_DS_AG>=$SPLICEAI_MIN || SpliceAI_pred_DS_AL>=$SPLICEAI_MIN || SpliceAI_pred_DS_DG>=$SPLICEAI_MIN || SpliceAI_pred_DS_DL>=$SPLICEAI_MIN" \
    2>/dev/null \
| bgzip -@ $THREADS -c > "${OUTPUT_PREFIX}_spliceai.vcf.gz"

tabix -f -p vcf "${OUTPUT_PREFIX}_spliceai.vcf.gz" 2>/dev/null || true
SPLICEAI_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}_spliceai.vcf.gz" 2>/dev/null | wc -l)
echo "  SpliceAI >= $SPLICEAI_MIN: $SPLICEAI_COUNT variants"

# =============================================================================
# Filter 4: AlphaMissense High Score
# =============================================================================
echo ""
echo "[Step 5] Extracting AlphaMissense >= $AM_MIN..."

bcftools +split-vep "$INPUT_VCF" -c CSQ \
    -f '%Consequence,%IMPACT,%SYMBOL,%Gene,%Feature,%HGVSc,%HGVSp,%AlphaMissense_score,%AlphaMissense_pred' \
    -d \
    -i "AlphaMissense_score>=$AM_MIN" \
    2>/dev/null \
| bgzip -@ $THREADS -c > "${OUTPUT_PREFIX}_alphamissense.vcf.gz"

tabix -f -p vcf "${OUTPUT_PREFIX}_alphamissense.vcf.gz" 2>/dev/null || true
AM_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}_alphamissense.vcf.gz" 2>/dev/null | wc -l)
echo "  AlphaMissense >= $AM_MIN: $AM_COUNT variants"

# =============================================================================
# Filter 5: ClinVar P/LP
# =============================================================================
echo ""
echo "[Step 6] Extracting ClinVar P/LP..."

bcftools +split-vep "$INPUT_VCF" -c CSQ \
    -f '%Consequence,%IMPACT,%SYMBOL,%Gene,%Feature,%HGVSc,%HGVSp,%CLIN_SIG' \
    -d \
    -i 'CLIN_SIG~"pathogenic" || CLIN_SIG~"Pathogenic"' \
    2>/dev/null \
| grep -viE "conflicting|benign" \
| bgzip -@ $THREADS -c > "${OUTPUT_PREFIX}_clinvar_PLP.vcf.gz"

tabix -f -p vcf "${OUTPUT_PREFIX}_clinvar_PLP.vcf.gz" 2>/dev/null || true
PLP_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}_clinvar_PLP.vcf.gz" 2>/dev/null | wc -l)
echo "  ClinVar P/LP: $PLP_COUNT variants"

# =============================================================================
# Filter 6: HGMD DM
# =============================================================================
echo ""
echo "[Step 7] Extracting HGMD DM..."

bcftools +split-vep "$INPUT_VCF" -c CSQ \
    -f '%Consequence,%IMPACT,%SYMBOL,%Gene,%Feature,%HGVSc,%HGVSp,%HGMD_CLASS,%HGMD_PHEN' \
    -d \
    -i 'HGMD_CLASS="DM" || HGMD_CLASS="DM?"' \
    2>/dev/null \
| bgzip -@ $THREADS -c > "${OUTPUT_PREFIX}_hgmd_dm.vcf.gz"

tabix -f -p vcf "${OUTPUT_PREFIX}_hgmd_dm.vcf.gz" 2>/dev/null || true
HGMD_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}_hgmd_dm.vcf.gz" 2>/dev/null | wc -l)
echo "  HGMD DM: $HGMD_COUNT variants"

# =============================================================================
# Summary
# =============================================================================
echo ""
echo "==============================================================================="
echo " Summary"
echo "==============================================================================="
echo " AF filtered (<$AF_MAX):      $AF_COUNT"
echo " HIGH Impact (LOF):           $HIGH_COUNT"
echo " SpliceAI (>=$SPLICEAI_MIN):  $SPLICEAI_COUNT"
echo " AlphaMissense (>=$AM_MIN):   $AM_COUNT"
echo " ClinVar P/LP:                $PLP_COUNT"
echo " HGMD DM:                     $HGMD_COUNT"
echo "==============================================================================="

# List output files
echo ""
echo "Output files:"
ls -lh "${OUTPUT_PREFIX}"_*.vcf.gz 2>/dev/null || echo "  (no files created)"
