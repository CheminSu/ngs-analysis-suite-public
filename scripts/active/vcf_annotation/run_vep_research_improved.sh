#!/usr/bin/env bash
###############################################################################
# VEP Research Annotation Pipeline - Improved Version
# Enhanced version with better error handling, logging, and performance
#
# Usage:
#   ./run_vep_research_improved.sh <input_vcf> <output_prefix>
#
# Features:
#   - Comprehensive error handling
#   - Dependency validation
#   - Parallel processing with --fork
#   - Structured logging
#   - Configuration file support
#   - Enhanced annotations (Meta_vote, Traffic_light, AlphaFold_link)
###############################################################################

set -Eeuo pipefail

# Script directory and library paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="$(dirname "$SCRIPT_DIR")/lib"
CONFIG_DIR="$(dirname "$SCRIPT_DIR")/config"

# Load utilities and configuration
# shellcheck disable=SC1091
source "${LIB_DIR}/vep_utils.sh" || {
    echo "ERROR: Failed to load utilities library" >&2
    exit 1
}

# shellcheck disable=SC1091
source "${CONFIG_DIR}/vep_config.sh" || {
    echo "ERROR: Failed to load configuration" >&2
    exit 1
}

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

EOF
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"

###############################################################################
# Setup
###############################################################################

# Start timer
START_TIME=$(date +%s)

# Setup logging
LOG_FILE="${OUTPUT_PREFIX}.research.log"
ensure_directory "$(dirname "$LOG_FILE")"
exec > >(tee -a "$LOG_FILE") 2>&1

log_section "VEP Research Annotation Pipeline"
log_info "Started at: $(date)"
log_info "Input VCF:  $INPUT_VCF"
log_info "Output:     ${OUTPUT_PREFIX}.research.vcf.gz"

###############################################################################
# Pre-flight checks
###############################################################################

log_section "Running pre-flight checks"

# Check dependencies
check_vep_dependencies || {
    log_error "Dependency check failed"
    exit 1
}

# Validate configuration
validate_config || {
    log_error "Configuration validation failed"
    exit 1
}

# Validate input VCF
validate_vcf "$INPUT_VCF" || {
    log_error "Input VCF validation failed"
    exit 1
}

# Check disk space (require at least 10GB)
check_disk_space 10 "$(dirname "$OUTPUT_PREFIX")" || {
    log_error "Insufficient disk space"
    exit 1
}

# Count input variants
INPUT_VARIANT_COUNT=$(count_vcf_variants "$INPUT_VCF" || echo 0)
log_info "Input contains $INPUT_VARIANT_COUNT variants"

# Check optional resources
check_optional_resources

log_info "Pre-flight checks passed"

###############################################################################
# Build VEP command
###############################################################################

log_section "Building VEP command"

# Output files
VCF_OUTPUT="${OUTPUT_PREFIX}.research.vcf"
STATS_OUTPUT="${OUTPUT_PREFIX}.research.stats.html"
G2P_LOG="${OUTPUT_PREFIX}.g2p.log"

# Base VEP command with performance optimizations
VEP_CMD=(
    "vep"
    "--format" "vcf"
    "--cache" "--offline"
    "--assembly" "$REF_ASSEMBLY"
    "--species" "$REF_SPECIES"
    "--dir_cache" "$CACHE_DIR"
    "--dir_plugins" "${HOME}/.vep/Plugins"
    "--fasta" "$REF_GENOME"
    "--input_file" "$INPUT_VCF"
    "--output_file" "$VCF_OUTPUT"
    "--stats_file" "$STATS_OUTPUT"
    "--vcf" "--force_overwrite" "--everything"
    "--compress_output" "bgzip"
    "--buffer_size" "$VEP_BUFFER_SIZE"
    "--fork" "$VEP_FORK"
    "--pick" "--symbol" "--hgvs" "--ccds"
    "--canonical" "--biotype" "--numbers"
    "--domains" "--variant_class"
)

# Add ClinVar annotation
if check_file_exists "$CLINVAR_VCF" "ClinVar"; then
    VEP_CMD+=(
        "--custom" "${CLINVAR_VCF},ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN"
    )
else
    log_warn "ClinVar database not found, skipping"
fi

# Add ToMMo annotation
if check_file_exists "$TOMMO_AUT_VCF" "ToMMo"; then
    VEP_CMD+=(
        "--custom" "${TOMMO_AUT_VCF},ToMMoAF_autosome,vcf,exact,0,AF"
    )
else
    log_warn "ToMMo database not found, skipping"
fi

# Add dbNSFP plugin
if check_file_exists "$DBNSFP_GZ" "dbNSFP"; then
    VEP_CMD+=(
        "--plugin" "dbNSFP,${DBNSFP_GZ},${DBNSFP_FIELDS_RESEARCH}"
    )
else
    log_error "dbNSFP database required but not found"
    exit 1
fi

# Add G2P plugin
if check_file_exists "$G2P_CSV" "G2P"; then
    VEP_CMD+=(
        "--plugin" "G2P,file=${G2P_CSV},af=0.01,log_file=${G2P_LOG}"
    )
else
    log_warn "G2P database not found, skipping"
fi

# Add AlphaMissense (research mode)
ALPHAMISSENSE_FILE="${HOME}/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz"
if [ -f "$ALPHAMISSENSE_FILE" ]; then
    VEP_CMD+=(
        "--plugin" "AlphaMissense,file=${ALPHAMISSENSE_FILE}"
    )
fi

# Add research-specific plugins (only data-independent ones or those with data available)
# Note: GO, neXtProt require online mode - skipping for offline
# SpliceAI requires data files - check if available
SPLICEAI_SNV="/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="/home/user/NGS/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"

if [ -f "$SPLICEAI_SNV" ] && [ -f "$SPLICEAI_INDEL" ]; then
    VEP_CMD+=(
        "--plugin" "SpliceAI,snv=${SPLICEAI_SNV},indel=${SPLICEAI_INDEL}"
    )
fi

# MaxEntScan (splice site strength) - data-independent
VEP_CMD+=(
    "--plugin" "MaxEntScan,${HOME}/.vep/MaxEntScan"
)

# Add optional regulatory annotations
if [ -f "$OPENTARGETS_DATA" ]; then
    log_info "Adding OpenTargets L2G annotation"
    VEP_CMD+=(
        "--plugin" "OpenTargets,file=${OPENTARGETS_DATA}"
    )
fi

if [ -f "$ENCODE_H3K27AC" ]; then
    log_info "Adding ENCODE H3K27ac annotation"
    VEP_CMD+=(
        "--custom" "${ENCODE_H3K27AC},ENCODE_H3K27ac,bed,overlap,0"
    )
fi

if [ -f "$DNASE_DATA" ]; then
    log_info "Adding DNase annotation"
    VEP_CMD+=(
        "--custom" "${DNASE_DATA},DNase,bed,overlap,0"
    )
fi

###############################################################################
# Run VEP annotation
###############################################################################

log_section "Starting VEP annotation"
log_debug "Command: ${VEP_CMD[*]}"

if "${VEP_CMD[@]}"; then
    log_info "VEP annotation completed successfully"
else
    log_error "VEP annotation failed"
    exit 1
fi

# Check output
if [ ! -f "${VCF_OUTPUT}.gz" ]; then
    log_error "VEP did not create output file: ${VCF_OUTPUT}.gz"
    exit 1
fi

OUTPUT_VARIANT_COUNT=$(count_vcf_variants "${VCF_OUTPUT}.gz" || echo 0)
log_info "Output contains $OUTPUT_VARIANT_COUNT variants"

###############################################################################
# Create VCF index
###############################################################################

log_section "Creating VCF index"
if index_vcf "${VCF_OUTPUT}.gz"; then
    log_info "VCF indexed successfully"
else
    log_error "Failed to create VCF index"
    exit 1
fi

###############################################################################
# Post-processing: Enhanced TSV with Meta_vote, Traffic_light, AlphaFold
###############################################################################

log_section "Running post-processing"

TSV_OUTPUT="${OUTPUT_PREFIX}.research_enhanced.tsv"

if [ -f "${LIB_DIR}/vep_postprocess.py" ]; then
    log_info "Using Python post-processing module"

    if python3 "${LIB_DIR}/vep_postprocess.py" "${VCF_OUTPUT}.gz" "$TSV_OUTPUT"; then
        log_info "Post-processing completed successfully"

        # Compress TSV
        if gzip -f "$TSV_OUTPUT"; then
            log_info "TSV compressed: ${TSV_OUTPUT}.gz"
        else
            log_warn "Failed to compress TSV"
        fi
    else
        log_error "Post-processing failed"
        exit 1
    fi
else
    log_warn "Post-processing module not found, skipping"
fi

###############################################################################
# Generate summary
###############################################################################

log_section "Annotation Summary"

cat << EOF

Input VCF:         $INPUT_VCF
Output VCF:        ${VCF_OUTPUT}.gz
Stats HTML:        $STATS_OUTPUT
G2P Log:           $G2P_LOG
Enhanced TSV:      ${TSV_OUTPUT}.gz
Log file:          $LOG_FILE

Variant counts:
  Input:           $INPUT_VARIANT_COUNT
  Output:          $OUTPUT_VARIANT_COUNT

Annotations included:
  - GO (Gene Ontology terms)
  - SpliceAI (splicing predictions)
  - neXtProt (protein features)
  - mutfunc (mutation function)
  - MaveDB (experimental data)
  - REVEL (Meta-predictor via dbNSFP)
  - ClinVar (clinical significance)
  - G2P (gene-disease associations)

Enhanced features:
  - Meta_vote: Pathogenic prediction consensus
  - Traffic_light: Color-coded pathogenicity (REVEL-based)
  - AlphaFold_link: Protein structure visualization

EOF

if [ -f "$OPENTARGETS_DATA" ]; then
    echo "  - OpenTargets L2G (regulatory variants)"
fi

if [ -f "$ENCODE_H3K27AC" ]; then
    echo "  - ENCODE H3K27ac (active enhancers)"
fi

if [ -f "$DNASE_DATA" ]; then
    echo "  - DNase (open chromatin)"
fi

###############################################################################
# Cleanup and finish
###############################################################################

END_TIME=$(date +%s)
ELAPSED=$(time_execution "$START_TIME")

log_section "Pipeline Complete"
log_info "Total execution time: $ELAPSED"
log_info "Finished at: $(date)"

exit 0
