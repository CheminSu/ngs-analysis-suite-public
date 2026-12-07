#!/usr/bin/env bash
###############################################################################
# VEP Unified Pipeline - Improved Version
# Orchestrates research and clinical annotation workflows
#
# Usage:
#   ./run_vep_pipeline_improved.sh -i input.vcf.gz -o output_prefix [options]
#
# Options:
#   -i FILE    Input VCF file (required)
#   -o PREFIX  Output prefix (required)
#   -m MODE    Mode: research / clinical / both (default: research)
#   -f FORK    Number of parallel processes (default: auto-detect)
#   -v         Verbose mode
#   -h         Show help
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
# Default settings
###############################################################################

MODE="research"
INPUT_VCF=""
OUTPUT_PREFIX=""
FORK_COUNT=$(get_optimal_fork_count)
VERBOSE=false

###############################################################################
# Help function
###############################################################################

show_help() {
    cat << EOF
VEP Unified Annotation Pipeline

Usage:
  $0 -i <input.vcf.gz> -o <output_prefix> [options]

Required Options:
  -i FILE    Input VCF file (can be gzipped)
  -o PREFIX  Output file prefix

Optional Parameters:
  -m MODE    Annotation mode (default: research)
             - research: Comprehensive annotations (150+ fields)
             - clinical: Essential annotations (30-40 fields)
             - both: Run both modes
  -f FORK    Number of parallel processes (default: auto-detect = $FORK_COUNT)
  -v         Verbose mode (show debug messages)
  -h         Show this help message

Modes:
  research
    - Comprehensive annotation set
    - Research-grade predictors (REVEL, AlphaMissense, etc.)
    - Regulatory data (OpenTargets, ENCODE, DNase)
    - GO terms, SpliceAI, neXtProt, MaveDB
    - Enhanced features (Meta_vote, Traffic_light, AlphaFold)

  clinical
    - Essential annotations only (faster)
    - Clinical pathogenicity predictors
    - ClinVar clinical significance
    - G2P gene-disease associations
    - gnomAD allele frequencies

  both
    - Run both research and clinical modes
    - Suitable for comprehensive analysis

Output Files:
  <prefix>.{research|clinical}.vcf.gz        - Annotated VCF
  <prefix>.{research|clinical}.vcf.gz.tbi    - VCF index
  <prefix>.{research|clinical}.stats.html    - Annotation statistics
  <prefix>.{research|clinical}.log           - Execution log
  <prefix>.research_enhanced.tsv.gz          - Research: Enhanced TSV
  <prefix>.clinical_review.tsv.gz            - Clinical: Review TSV

Examples:
  # Research mode with default settings
  $0 -i sample.vcf.gz -o results/sample01 -m research

  # Clinical mode with 8 parallel processes
  $0 -i sample.vcf.gz -o results/sample01 -m clinical -f 8

  # Both modes in verbose mode
  $0 -i sample.vcf.gz -o results/sample01 -m both -v

Requirements:
  - VEP installation with cache
  - Reference genome (GRCh38)
  - ClinVar, dbNSFP, G2P databases
  - bcftools, tabix, bgzip, python3

EOF
    exit 0
}

###############################################################################
# Option parsing
###############################################################################

while getopts "i:o:m:f:vh" opt; do
    case $opt in
        i) INPUT_VCF="$OPTARG" ;;
        o) OUTPUT_PREFIX="$OPTARG" ;;
        m) MODE="$OPTARG" ;;
        f) FORK_COUNT="$OPTARG" ;;
        v) VERBOSE=true ;;
        h) show_help ;;
        *)
            echo "ERROR: Invalid option" >&2
            show_help
            ;;
    esac
done

# Set log level
if [ "$VERBOSE" = true ]; then
    LOG_LEVEL_CURRENT=$LOG_DEBUG
else
    LOG_LEVEL_CURRENT=$LOG_INFO
fi

###############################################################################
# Validate arguments
###############################################################################

if [ -z "$INPUT_VCF" ] || [ -z "$OUTPUT_PREFIX" ]; then
    log_error "Missing required arguments: -i and -o are required"
    show_help
fi

if [[ ! "$MODE" =~ ^(research|clinical|both)$ ]]; then
    log_error "Invalid mode: $MODE (must be: research, clinical, or both)"
    exit 1
fi

if ! [[ "$FORK_COUNT" =~ ^[0-9]+$ ]] || [ "$FORK_COUNT" -lt 1 ]; then
    log_error "Invalid fork count: $FORK_COUNT (must be positive integer)"
    exit 1
fi

###############################################################################
# Setup
###############################################################################

# Start timer
START_TIME=$(date +%s)

# Main log file
MAIN_LOG="${OUTPUT_PREFIX}.pipeline.log"
ensure_directory "$(dirname "$MAIN_LOG")"
exec > >(tee -a "$MAIN_LOG") 2>&1

log_section "VEP Unified Annotation Pipeline"
log_info "Started at: $(date)"
log_info "Input VCF:      $INPUT_VCF"
log_info "Output prefix:  $OUTPUT_PREFIX"
log_info "Mode:           $MODE"
log_info "Parallel procs: $FORK_COUNT"
log_info "Verbose:        $VERBOSE"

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

# Validate input
check_file_exists "$INPUT_VCF" "Input VCF" || exit 1
validate_vcf "$INPUT_VCF" || exit 1

# Check disk space
log_info "Checking disk space"
if [ "$MODE" = "both" ]; then
    check_disk_space 20 "$(dirname "$OUTPUT_PREFIX")" || {
        log_error "Insufficient disk space (need 20GB for both modes)"
        exit 1
    }
elif [ "$MODE" = "research" ]; then
    check_disk_space 15 "$(dirname "$OUTPUT_PREFIX")" || {
        log_error "Insufficient disk space (need 15GB for research mode)"
        exit 1
    }
else
    check_disk_space 10 "$(dirname "$OUTPUT_PREFIX")" || {
        log_error "Insufficient disk space (need 10GB for clinical mode)"
        exit 1
    }
fi

# Count input variants
INPUT_VARIANT_COUNT=$(count_vcf_variants "$INPUT_VCF" || echo 0)
log_info "Input contains $INPUT_VARIANT_COUNT variants"

# Display configuration summary
print_config_summary

log_info "Pre-flight checks passed"

###############################################################################
# Pipeline execution functions
###############################################################################

run_research_mode() {
    local input_vcf="$1"
    local prefix="$2"

    log_section "Running Research Mode"

    # Update fork count in config
    export VEP_FORK="$FORK_COUNT"

    # Check if improved script exists
    if [ -f "${SCRIPT_DIR}/run_vep_research_improved.sh" ]; then
        log_info "Using improved research script"
        bash "${SCRIPT_DIR}/run_vep_research_improved.sh" "$input_vcf" "$prefix" || {
            log_error "Research mode failed"
            return 1
        }
    else
        log_warn "Improved script not found, using legacy version"
        bash "${SCRIPT_DIR}/run_vep_research.sh" "$input_vcf" "$prefix" || {
            log_error "Research mode failed"
            return 1
        }
    fi

    # Validate output
    local vcf_output="${prefix}.research.vcf.gz"
    validate_pipeline_output "$vcf_output" "$INPUT_VARIANT_COUNT" || {
        log_error "Research output validation failed"
        return 1
    }

    log_info "Research mode completed successfully"
    return 0
}

run_clinical_mode() {
    local input_vcf="$1"
    local prefix="$2"

    log_section "Running Clinical Mode"

    # Update fork count in config
    export VEP_FORK="$FORK_COUNT"

    # Check if improved script exists
    if [ -f "${SCRIPT_DIR}/run_vep_clinical_improved.sh" ]; then
        log_info "Using improved clinical script"
        bash "${SCRIPT_DIR}/run_vep_clinical_improved.sh" "$input_vcf" "$prefix" || {
            log_error "Clinical mode failed"
            return 1
        }
    else
        log_warn "Improved script not found, using legacy version"
        bash "${SCRIPT_DIR}/run_vep_clinical.sh" "$input_vcf" "$prefix" || {
            log_error "Clinical mode failed"
            return 1
        }
    fi

    # Validate output
    local vcf_output="${prefix}.clinical.vcf.gz"
    validate_pipeline_output "$vcf_output" "$INPUT_VARIANT_COUNT" || {
        log_error "Clinical output validation failed"
        return 1
    }

    log_info "Clinical mode completed successfully"
    return 0
}

###############################################################################
# Run pipeline based on mode
###############################################################################

case "$MODE" in
    research)
        run_research_mode "$INPUT_VCF" "$OUTPUT_PREFIX" || exit 1
        ;;

    clinical)
        run_clinical_mode "$INPUT_VCF" "$OUTPUT_PREFIX" || exit 1
        ;;

    both)
        log_section "Running Both Modes"
        log_info "This will run research and clinical annotations sequentially"

        # Run research first
        if run_research_mode "$INPUT_VCF" "$OUTPUT_PREFIX"; then
            log_info "Research mode completed"
        else
            log_error "Research mode failed, aborting"
            exit 1
        fi

        # Run clinical second
        if run_clinical_mode "$INPUT_VCF" "$OUTPUT_PREFIX"; then
            log_info "Clinical mode completed"
        else
            log_error "Clinical mode failed"
            exit 1
        fi

        log_info "Both modes completed successfully"
        ;;

    *)
        log_error "Invalid mode: $MODE"
        exit 1
        ;;
esac

###############################################################################
# Final summary
###############################################################################

log_section "Pipeline Summary"

cat << EOF

Input VCF:         $INPUT_VCF
Output prefix:     $OUTPUT_PREFIX
Mode:              $MODE
Variants:          $INPUT_VARIANT_COUNT

Output Files:
EOF

if [ "$MODE" = "research" ] || [ "$MODE" = "both" ]; then
    cat << EOF
  Research Mode:
    - ${OUTPUT_PREFIX}.research.vcf.gz
    - ${OUTPUT_PREFIX}.research.vcf.gz.tbi
    - ${OUTPUT_PREFIX}.research.stats.html
    - ${OUTPUT_PREFIX}.research_enhanced.tsv.gz
    - ${OUTPUT_PREFIX}.research.log
EOF
fi

if [ "$MODE" = "clinical" ] || [ "$MODE" = "both" ]; then
    cat << EOF
  Clinical Mode:
    - ${OUTPUT_PREFIX}.clinical.vcf.gz
    - ${OUTPUT_PREFIX}.clinical.vcf.gz.tbi
    - ${OUTPUT_PREFIX}.clinical.stats.html
    - ${OUTPUT_PREFIX}.clinical_review.tsv.gz
    - ${OUTPUT_PREFIX}.clinical.log
EOF
fi

cat << EOF

Main log:          $MAIN_LOG

EOF

###############################################################################
# Cleanup and finish
###############################################################################

END_TIME=$(date +%s)
ELAPSED=$(time_execution "$START_TIME")

log_section "Pipeline Complete"
log_info "Total execution time: $ELAPSED"
log_info "Finished at: $(date)"

exit 0
