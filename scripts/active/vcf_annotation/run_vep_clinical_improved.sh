#!/usr/bin/env bash
###############################################################################
# VEP Clinical Annotation Pipeline - Improved Version
# Fast, essential annotations for clinical decision-making
#
# Usage:
#   ./run_vep_clinical_improved.sh <input_vcf> <output_prefix>
#
# Features:
#   - Minimal annotation set for speed
#   - Essential pathogenicity predictors
#   - Clinical databases (ClinVar, G2P)
#   - Comprehensive error handling
#   - Parallel processing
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
  $0 sample.vcf.gz results/sample01_clinical

Features:
  - Fast annotation mode (essential fields only)
  - REVEL, AlphaMissense, CADD scores
  - SIFT, PolyPhen predictions
  - gnomAD allele frequencies
  - ClinVar clinical significance
  - G2P gene-disease associations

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
LOG_FILE="${OUTPUT_PREFIX}.clinical.log"
ensure_directory "$(dirname "$LOG_FILE")"
exec > >(tee -a "$LOG_FILE") 2>&1

log_section "VEP Clinical Annotation Pipeline"
log_info "Started at: $(date)"
log_info "Input VCF:  $INPUT_VCF"
log_info "Output:     ${OUTPUT_PREFIX}.clinical.vcf.gz"
log_info "Mode:       CLINICAL (fast, essential annotations only)"

###############################################################################
# Pre-flight checks
###############################################################################

log_section "Running pre-flight checks"

# Check dependencies
check_vep_dependencies || {
    log_error "Dependency check failed"
    exit 1
}

# Validate configuration (only check required files)
log_info "Validating required files"
check_file_exists "$REF_GENOME" "Reference genome" || exit 1
check_file_exists "$CLINVAR_VCF" "ClinVar" || exit 1
check_file_exists "$DBNSFP_GZ" "dbNSFP" || exit 1
check_file_exists "$G2P_CSV" "G2P" || exit 1

# Validate input VCF
validate_vcf "$INPUT_VCF" || {
    log_error "Input VCF validation failed"
    exit 1
}

# Check disk space (require at least 5GB for clinical mode)
check_disk_space 5 "$(dirname "$OUTPUT_PREFIX")" || {
    log_error "Insufficient disk space"
    exit 1
}

# Count input variants
INPUT_VARIANT_COUNT=$(count_vcf_variants "$INPUT_VCF" || echo 0)
log_info "Input contains $INPUT_VARIANT_COUNT variants"

log_info "Pre-flight checks passed"

###############################################################################
# Build VEP command
###############################################################################

log_section "Building VEP command (clinical mode)"

# Output files
VCF_OUTPUT="${OUTPUT_PREFIX}.clinical.vcf"
STATS_OUTPUT="${OUTPUT_PREFIX}.clinical.stats.html"
G2P_LOG="${OUTPUT_PREFIX}.g2p.log"

# Clinical VEP command - minimal but essential annotations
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
    "--vcf" "--force_overwrite"
    "--compress_output" "bgzip"
    "--buffer_size" "$VEP_BUFFER_SIZE"
    "--fork" "$VEP_FORK"
    "--pick" "--symbol" "--hgvs" "--canonical"
    "--af" "--af_gnomade" "--af_gnomadg" "--max_af"
    "--polyphen" "b" "--sift" "b"
)

# Add ClinVar (essential for clinical interpretation)
VEP_CMD+=(
    "--custom" "${CLINVAR_VCF},ClinVar,vcf,exact,0,CLNSIG,CLNDN"
)

# Add AlphaMissense (available)
ALPHAMISSENSE_FILE="${HOME}/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz"
if [ -f "$ALPHAMISSENSE_FILE" ]; then
    VEP_CMD+=(
        "--plugin" "AlphaMissense,file=${ALPHAMISSENSE_FILE}"
    )
fi

# Add dbNSFP with clinical fields only (if available)
if [ -f "$DBNSFP_GZ" ]; then
    VEP_CMD+=(
        "--plugin" "dbNSFP,${DBNSFP_GZ},${DBNSFP_FIELDS_CLINICAL}"
    )
fi

# Add G2P (gene-disease associations) (if available)
if [ -f "$G2P_CSV" ]; then
    VEP_CMD+=(
        "--plugin" "G2P,file=${G2P_CSV},af=0.01,log_file=${G2P_LOG}"
    )
fi

###############################################################################
# Run VEP annotation
###############################################################################

log_section "Starting VEP annotation (clinical mode)"
log_debug "Command: ${VEP_CMD[*]}"
log_info "Using $VEP_FORK parallel processes"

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
# Optional: Create simplified TSV for clinical review
###############################################################################

log_section "Creating clinical review TSV"

TSV_OUTPUT="${OUTPUT_PREFIX}.clinical_review.tsv"

python3 << 'PYTHON_SCRIPT' "${VCF_OUTPUT}.gz" "$TSV_OUTPUT"
import gzip
import sys

vcf_file = sys.argv[1]
output_tsv = sys.argv[2]

# Extract CSQ format
csq_format = []
with gzip.open(vcf_file, 'rt') as f:
    for line in f:
        if line.startswith('##INFO=<ID=CSQ'):
            format_start = line.find('Format: ') + 8
            format_end = line.find('">')
            csq_format = line[format_start:format_end].split('|')
            break

print(f"Found {len(csq_format)} CSQ fields")

# Clinical priority fields to extract
priority_fields = [
    'Gene', 'SYMBOL', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
    'SIFT_pred', 'SIFT_score', 'AlphaMissense_pred', 'AlphaMissense_score',
    'REVEL_score', 'CADD_phred', 'gnomADe_AF', 'MAX_AF',
    'ClinVar_CLNSIG', 'ClinVar_CLNDN', 'G2P_complete'
]

# Find indices for priority fields
field_indices = {}
for field in priority_fields:
    if field in csq_format:
        field_indices[field] = csq_format.index(field)

# Write simplified TSV
with gzip.open(vcf_file, 'rt') as vcf_in, \
     open(output_tsv, 'w', encoding='utf-8') as tsv_out:

    # Header
    header = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER']
    header.extend(priority_fields)
    header.append('Clinical_Significance')
    tsv_out.write('\t'.join(header) + '\n')

    # Process variants
    for line in vcf_in:
        if line.startswith('#'):
            continue

        fields = line.strip().split('\t')
        if len(fields) < 8:
            continue

        chrom, pos, vid, ref, alt, qual, filt = fields[:7]
        info = fields[7]

        # Extract CSQ
        csq_data = None
        for info_field in info.split(';'):
            if info_field.startswith('CSQ='):
                csq_data = info_field[4:]
                break

        if not csq_data:
            continue

        # 全アノテーションを処理（最も重篤なものだけでなく転写産物バリアントを保持）
        revel_idx = field_indices.get('REVEL_score', -1)
        clinvar_idx = field_indices.get('ClinVar_CLNSIG', -1)

        for annotation in csq_data.split(','):
            csq_values = annotation.split('|')

            # Extract priority fields
            priority_values = []
            for field in priority_fields:
                if field in field_indices:
                    idx = field_indices[field]
                    val = csq_values[idx] if idx < len(csq_values) else ''
                    priority_values.append(val)
                else:
                    priority_values.append('')

            # Determine clinical significance
            clinical_sig = ''
            if revel_idx >= 0 and revel_idx < len(csq_values):
                revel_str = csq_values[revel_idx]
                if revel_str and revel_str != '.':
                    try:
                        revel_score = float(revel_str.split(';')[0])
                        if revel_score >= 0.75:
                            clinical_sig = 'Likely_Pathogenic'
                        elif revel_score >= 0.5:
                            clinical_sig = 'Uncertain'
                        else:
                            clinical_sig = 'Likely_Benign'
                    except (ValueError, IndexError, TypeError):
                        pass

            if clinvar_idx >= 0 and clinvar_idx < len(csq_values):
                clinvar_sig = csq_values[clinvar_idx]
                if clinvar_sig and clinvar_sig != '.':
                    clinical_sig = f"{clinical_sig}|ClinVar:{clinvar_sig}"

            # Write row
            row = [chrom, pos, vid, ref, alt, qual, filt]
            row.extend(priority_values)
            row.append(clinical_sig)
            tsv_out.write('\t'.join(row) + '\n')

print(f"Clinical review TSV created: {output_tsv}")
PYTHON_SCRIPT

if [ -f "$TSV_OUTPUT" ]; then
    log_info "Clinical review TSV created: $TSV_OUTPUT"

    # Compress
    if gzip -f "$TSV_OUTPUT"; then
        log_info "TSV compressed: ${TSV_OUTPUT}.gz"
    fi
else
    log_warn "Failed to create clinical review TSV"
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
Clinical TSV:      ${TSV_OUTPUT}.gz
Log file:          $LOG_FILE

Variant counts:
  Input:           $INPUT_VARIANT_COUNT
  Output:          $OUTPUT_VARIANT_COUNT

Clinical annotations:
  - Essential gene/variant information
  - REVEL meta-predictor score
  - AlphaMissense pathogenicity
  - CADD deleteriousness score
  - SIFT & PolyPhen predictions
  - gnomAD allele frequencies
  - ClinVar clinical significance
  - G2P gene-disease associations

Performance:
  - Parallel processing: $VEP_FORK cores
  - Buffer size: $VEP_BUFFER_SIZE variants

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
