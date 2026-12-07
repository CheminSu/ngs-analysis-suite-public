#!/usr/bin/env bash
###############################################################################
# VEP Simple Annotation Pipeline
# Simplified version without problematic plugins
#
# Usage:
#   ./run_vep_simple.sh <input_vcf> <output_prefix>
###############################################################################

set -Eeuo pipefail

# Script directory and library paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="$(dirname "$SCRIPT_DIR")/lib"
CONFIG_DIR="$(dirname "$SCRIPT_DIR")/config"

# Load utilities and configuration
if [ -f "${LIB_DIR}/vep_utils.sh" ]; then
    # shellcheck disable=SC1091
    source "${LIB_DIR}/vep_utils.sh"
fi

if [ -f "${CONFIG_DIR}/vep_config.sh" ]; then
    # shellcheck disable=SC1091
    source "${CONFIG_DIR}/vep_config.sh"
fi

###############################################################################
# Argument parsing
###############################################################################

if [ "$#" -ne 2 ]; then
    cat << EOF
Usage: $0 <input_vcf> <output_prefix>

Arguments:
  input_vcf      Input VCF file (can be gzipped)
  output_prefix  Output file prefix

Example:
  $0 sample.vcf.gz results/sample01

Features:
  - Basic VEP annotation
  - ClinVar clinical significance
  - gnomAD allele frequencies
  - SIFT, PolyPhen predictions
  - No problematic plugins

EOF
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"

###############################################################################
# Setup
###############################################################################

START_TIME=$(date +%s)

# Setup logging
LOG_FILE="${OUTPUT_PREFIX}.simple.log"
mkdir -p "$(dirname "$LOG_FILE")" 2>/dev/null || true
exec > >(tee -a "$LOG_FILE") 2>&1

echo "=========================================="
echo "VEP Simple Annotation Pipeline"
echo "=========================================="
echo "Started at: $(date)"
echo "Input VCF:  $INPUT_VCF"
echo "Output:     ${OUTPUT_PREFIX}.simple.vcf.gz"
echo "=========================================="
echo ""

###############################################################################
# Pre-flight checks
###############################################################################

echo "Running pre-flight checks..."

# Check input file
if [ ! -f "$INPUT_VCF" ]; then
    echo "ERROR: Input VCF not found: $INPUT_VCF"
    exit 1
fi

# Check VEP
if ! command -v vep &> /dev/null; then
    echo "ERROR: VEP not found in PATH"
    echo "Trying to add VEP to PATH..."
    export PATH="/home/user/NGS/tools/ensembl-vep:${PATH}"

    if ! command -v vep &> /dev/null; then
        echo "ERROR: VEP still not found"
        exit 1
    fi
fi

echo "✓ VEP found: $(which vep)"

# Check required tools
for cmd in bcftools tabix bgzip; do
    if ! command -v "$cmd" &> /dev/null; then
        echo "ERROR: Required tool not found: $cmd"
        exit 1
    fi
    echo "✓ $cmd found"
done

# Count input variants
if [[ "$INPUT_VCF" =~ \.gz$ ]]; then
    INPUT_COUNT=$(zcat "$INPUT_VCF" 2>/dev/null | grep -vc "^#" || echo 0)
else
    INPUT_COUNT=$(grep -vc "^#" "$INPUT_VCF" 2>/dev/null || echo 0)
fi

echo "✓ Input contains $INPUT_COUNT variants"
echo ""

###############################################################################
# Build VEP command (simple, no plugins)
###############################################################################

echo "Building VEP command..."

VCF_OUTPUT="${OUTPUT_PREFIX}.simple.vcf"
STATS_OUTPUT="${OUTPUT_PREFIX}.simple.stats.html"

# Reference files
REF_GENOME="/home/user/NGS/reference.fa"
CLINVAR_VCF="/home/user/NGS/work/annotation/clinvar/clinvar_20250306.vcf.gz"

# Simple VEP command - basic annotations only
VEP_CMD=(
    "vep"
    "--format" "vcf"
    "--cache" "--offline"
    "--assembly" "GRCh38"
    "--species" "homo_sapiens"
    "--dir_cache" "${HOME}/.vep"
    "--fasta" "$REF_GENOME"
    "--input_file" "$INPUT_VCF"
    "--output_file" "$VCF_OUTPUT"
    "--stats_file" "$STATS_OUTPUT"
    "--vcf" "--force_overwrite"
    "--compress_output" "bgzip"
    "--buffer_size" "20000"
    "--fork" "4"
    "--pick" "--symbol" "--hgvs" "--canonical"
    "--af" "--af_gnomade" "--af_gnomadg" "--max_af"
    "--polyphen" "b" "--sift" "b"
    "--variant_class" "--domains"
)

# Add ClinVar if available
if [ -f "$CLINVAR_VCF" ]; then
    echo "✓ ClinVar found: $CLINVAR_VCF"
    VEP_CMD+=(
        "--custom" "${CLINVAR_VCF},ClinVar,vcf,exact,0,CLNSIG,CLNDN"
    )
else
    echo "⚠ ClinVar not found, skipping"
fi

###############################################################################
# Run VEP annotation
###############################################################################

echo ""
echo "Starting VEP annotation..."
echo "Command: ${VEP_CMD[*]}"
echo ""

if "${VEP_CMD[@]}"; then
    echo "✓ VEP annotation completed successfully"
else
    echo "✗ VEP annotation failed"
    exit 1
fi

# Check output
if [ ! -f "${VCF_OUTPUT}.gz" ]; then
    echo "✗ VEP did not create output file: ${VCF_OUTPUT}.gz"
    exit 1
fi

# Count output variants
OUTPUT_COUNT=$(zcat "${VCF_OUTPUT}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
echo "✓ Output contains $OUTPUT_COUNT variants"

###############################################################################
# Create VCF index
###############################################################################

echo ""
echo "Creating VCF index..."
if tabix -p vcf "${VCF_OUTPUT}.gz"; then
    echo "✓ VCF indexed successfully"
else
    echo "⚠ Failed to create VCF index (non-fatal)"
fi

###############################################################################
# Generate summary
###############################################################################

echo ""
echo "=========================================="
echo "Annotation Summary"
echo "=========================================="
echo ""
echo "Input VCF:    $INPUT_VCF"
echo "Output VCF:   ${VCF_OUTPUT}.gz"
echo "Stats HTML:   $STATS_OUTPUT"
echo "Log file:     $LOG_FILE"
echo ""
echo "Variant counts:"
echo "  Input:      $INPUT_COUNT"
echo "  Output:     $OUTPUT_COUNT"
echo ""
echo "Annotations included:"
echo "  - Gene symbols, consequences, HGVS"
echo "  - SIFT & PolyPhen predictions"
echo "  - gnomAD allele frequencies"
echo "  - Protein domains"
if [ -f "$CLINVAR_VCF" ]; then
    echo "  - ClinVar clinical significance"
fi
echo ""

###############################################################################
# Cleanup and finish
###############################################################################

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))
MINUTES=$((ELAPSED / 60))
SECONDS=$((ELAPSED % 60))

echo "=========================================="
echo "Pipeline Complete"
echo "=========================================="
echo "Total execution time: ${MINUTES}m ${SECONDS}s"
echo "Finished at: $(date)"
echo ""

exit 0
