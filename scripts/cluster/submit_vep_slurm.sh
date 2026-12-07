#!/usr/bin/env bash
###############################################################################
# VEP Pipeline - SLURM Submission Script
# Submit VEP annotation jobs to SLURM cluster
#
# Usage:
#   ./submit_vep_slurm.sh -i input.vcf.gz -o output_prefix -m research [options]
#
# Options:
#   -i FILE      Input VCF file (required)
#   -o PREFIX    Output prefix (required)
#   -m MODE      Mode: research / clinical / both (default: research)
#   -p PARTITION SLURM partition (default: normal)
#   -t TIME      Time limit (default: 24:00:00)
#   -c CPUS      Number of CPUs (default: 8)
#   -M MEM       Memory in GB (default: 32)
#   -q QUEUE     Queue name (optional)
#   -a ACCOUNT   Account name (optional)
#   -d           Dry run (print job script only)
#   -h           Show help
###############################################################################

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PARENT_DIR="$(dirname "$SCRIPT_DIR")"
ACTIVE_DIR="${PARENT_DIR}/active"
CONFIG_DIR="${PARENT_DIR}/config"

# Default SLURM settings
PARTITION="normal"
TIME_LIMIT="24:00:00"
CPUS=8
MEMORY=32
QUEUE=""
ACCOUNT=""
DRY_RUN=false
MODE="research"
INPUT_VCF=""
OUTPUT_PREFIX=""

# Load configuration
if [ -f "${CONFIG_DIR}/vep_config.sh" ]; then
    source "${CONFIG_DIR}/vep_config.sh"
fi

show_help() {
    cat << EOF
VEP Pipeline - SLURM Submission Script

Usage:
  $0 -i <input.vcf.gz> -o <output_prefix> [options]

Required Options:
  -i FILE      Input VCF file (can be gzipped)
  -o PREFIX    Output file prefix

Optional Parameters:
  -m MODE      Annotation mode (default: research)
               - research: Comprehensive annotations (150+ fields)
               - clinical: Essential annotations (30-40 fields)
               - both: Run both modes
  -p PARTITION SLURM partition (default: normal)
  -t TIME      Time limit HH:MM:SS (default: 24:00:00)
  -c CPUS      Number of CPUs (default: 8)
  -M MEM       Memory in GB (default: 32)
  -q QUEUE     Queue/QOS name (optional)
  -a ACCOUNT   Account name (optional)
  -d           Dry run (print job script only)
  -h           Show this help message

Examples:
  # Submit research mode job
  $0 -i sample.vcf.gz -o results/sample01 -m research

  # Submit with custom resources
  $0 -i sample.vcf.gz -o results/sample01 -m clinical -c 16 -M 64 -t 48:00:00

  # Dry run (test job script)
  $0 -i sample.vcf.gz -o results/sample01 -m research -d

EOF
    exit 0
}

# Parse options
while getopts "i:o:m:p:t:c:M:q:a:dh" opt; do
    case $opt in
        i) INPUT_VCF="$OPTARG" ;;
        o) OUTPUT_PREFIX="$OPTARG" ;;
        m) MODE="$OPTARG" ;;
        p) PARTITION="$OPTARG" ;;
        t) TIME_LIMIT="$OPTARG" ;;
        c) CPUS="$OPTARG" ;;
        M) MEMORY="$OPTARG" ;;
        q) QUEUE="$OPTARG" ;;
        a) ACCOUNT="$OPTARG" ;;
        d) DRY_RUN=true ;;
        h) show_help ;;
        *)
            echo "ERROR: Invalid option" >&2
            show_help
            ;;
    esac
done

# Validate inputs
if [ -z "$INPUT_VCF" ] || [ -z "$OUTPUT_PREFIX" ]; then
    echo "ERROR: -i and -o are required" >&2
    show_help
    exit 1
fi

if [ ! -f "$INPUT_VCF" ]; then
    echo "ERROR: Input VCF not found: $INPUT_VCF" >&2
    exit 1
fi

# Validate mode
if [[ ! "$MODE" =~ ^(research|clinical|both)$ ]]; then
    echo "ERROR: Invalid mode: $MODE" >&2
    echo "Must be: research, clinical, or both" >&2
    exit 1
fi

# Create output directory
OUTPUT_DIR=$(dirname "$OUTPUT_PREFIX")
if [ "$OUTPUT_DIR" != "." ] && [ ! -d "$OUTPUT_DIR" ]; then
    mkdir -p "$OUTPUT_DIR"
fi

# Generate job script
JOB_SCRIPT="${OUTPUT_PREFIX}.slurm.sh"
cat > "$JOB_SCRIPT" << EOF
#!/bin/bash
#SBATCH --job-name=vep_${MODE}
#SBATCH --output=${OUTPUT_PREFIX}.%j.out
#SBATCH --error=${OUTPUT_PREFIX}.%j.err
#SBATCH --partition=${PARTITION}
#SBATCH --time=${TIME_LIMIT}
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --mem=${MEMORY}G
$( [ -n "$QUEUE" ] && echo "#SBATCH --qos=${QUEUE}" )
$( [ -n "$ACCOUNT" ] && echo "#SBATCH --account=${ACCOUNT}" )

# Job information
echo "=========================================="
echo "VEP Pipeline - SLURM Job"
echo "=========================================="
echo "Job ID: \$SLURM_JOB_ID"
echo "Node: \$SLURM_NODELIST"
echo "CPUs: \$SLURM_CPUS_PER_TASK"
echo "Memory: ${MEMORY}G"
echo "Mode: ${MODE}"
echo "Input: ${INPUT_VCF}"
echo "Output: ${OUTPUT_PREFIX}"
echo "Started: \$(date)"
echo "=========================================="

# Load modules (adjust for your cluster)
# Uncomment and modify as needed:
# module load vep
# module load bcftools
# module load tabix
# module load python/3.9

# Set environment
export PATH="${VEP_DIR:-/opt/vep}:\${PATH}"
export PERL5LIB="${HOME}/perl5/lib/perl5:\${PERL5LIB:-}"

# Run VEP pipeline
bash "${ACTIVE_DIR}/run_vep_pipeline_improved.sh" \\
    -i "${INPUT_VCF}" \\
    -o "${OUTPUT_PREFIX}" \\
    -m "${MODE}" \\
    -f ${CPUS} \\
    -v

EXIT_CODE=\$?

echo "=========================================="
echo "Job completed: \$(date)"
echo "Exit code: \$EXIT_CODE"
echo "=========================================="

# Check exit status
if [ \$EXIT_CODE -eq 0 ]; then
    echo "VEP annotation completed successfully"
    exit 0
else
    echo "VEP annotation failed with exit code \$EXIT_CODE"
    exit \$EXIT_CODE
fi
EOF

chmod +x "$JOB_SCRIPT"

if [ "$DRY_RUN" = true ]; then
    echo "=== Job Script (Dry Run) ==="
    cat "$JOB_SCRIPT"
    echo ""
    echo "To submit this job, run:"
    echo "  sbatch $JOB_SCRIPT"
    exit 0
fi

# Submit job
echo "Submitting SLURM job..."
JOB_ID=$(sbatch "$JOB_SCRIPT" 2>&1 | awk '{print $4}')

if [ -z "$JOB_ID" ] || [ "$JOB_ID" = "Submitted" ]; then
    echo "ERROR: Failed to submit job" >&2
    exit 1
fi

echo ""
echo "=========================================="
echo "Job submitted successfully"
echo "=========================================="
echo "Job ID:     $JOB_ID"
echo "Job script: $JOB_SCRIPT"
echo "Output:     ${OUTPUT_PREFIX}.${JOB_ID}.out"
echo "Error:      ${OUTPUT_PREFIX}.${JOB_ID}.err"
echo ""
echo "Monitor with:"
echo "  squeue -j $JOB_ID"
echo ""
echo "Cancel with:"
echo "  scancel $JOB_ID"
echo ""
echo "View output:"
echo "  tail -f ${OUTPUT_PREFIX}.${JOB_ID}.out"
echo "=========================================="




























