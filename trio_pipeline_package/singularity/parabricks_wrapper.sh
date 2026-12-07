#!/bin/bash
#===============================================================================
# Parabricks DeepVariant Germline Wrapper
#
# This script wraps the NVIDIA Parabricks container for trio analysis
# Requires: Docker or Singularity with GPU support
#===============================================================================

set -e

# Configuration
PB_VERSION="${PB_VERSION:-4.6.0-1}"
PB_IMAGE="nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}"

# Usage
usage() {
    cat << EOF
Usage: $0 [OPTIONS] --ref <reference.fasta> --fq1 <R1.fastq.gz> --fq2 <R2.fastq.gz> --sample <sample_name> --output-dir <output>

Options:
    --ref           Reference genome FASTA
    --fq1           Input FASTQ R1
    --fq2           Input FASTQ R2
    --sample        Sample name
    --output-dir    Output directory
    --num-gpus      Number of GPUs to use (default: 1)
    --container     Container runtime: docker or singularity (default: docker)
    -h, --help      Show this help

Examples:
    # Using Docker
    $0 --ref hg38.fa --fq1 sample_R1.fq.gz --fq2 sample_R2.fq.gz --sample Sample1 --output-dir ./results

    # Using Singularity
    $0 --container singularity --ref hg38.fa --fq1 sample_R1.fq.gz --fq2 sample_R2.fq.gz --sample Sample1 --output-dir ./results
EOF
    exit 1
}

# Parse arguments
REF=""
FQ1=""
FQ2=""
SAMPLE=""
OUTPUT_DIR=""
NUM_GPUS=1
CONTAINER="docker"

while [[ $# -gt 0 ]]; do
    case $1 in
        --ref) REF="$2"; shift 2 ;;
        --fq1) FQ1="$2"; shift 2 ;;
        --fq2) FQ2="$2"; shift 2 ;;
        --sample) SAMPLE="$2"; shift 2 ;;
        --output-dir) OUTPUT_DIR="$2"; shift 2 ;;
        --num-gpus) NUM_GPUS="$2"; shift 2 ;;
        --container) CONTAINER="$2"; shift 2 ;;
        -h|--help) usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

# Validate inputs
[[ -z "$REF" ]] && echo "Error: --ref required" && usage
[[ -z "$FQ1" ]] && echo "Error: --fq1 required" && usage
[[ -z "$FQ2" ]] && echo "Error: --fq2 required" && usage
[[ -z "$SAMPLE" ]] && echo "Error: --sample required" && usage
[[ -z "$OUTPUT_DIR" ]] && echo "Error: --output-dir required" && usage

# Get absolute paths
REF=$(realpath "$REF")
FQ1=$(realpath "$FQ1")
FQ2=$(realpath "$FQ2")
OUTPUT_DIR=$(realpath "$OUTPUT_DIR")

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Get parent directories for binding
REF_DIR=$(dirname "$REF")
FQ_DIR=$(dirname "$FQ1")

echo "=== Parabricks DeepVariant Germline ==="
echo "Sample:     $SAMPLE"
echo "Reference:  $REF"
echo "FASTQ R1:   $FQ1"
echo "FASTQ R2:   $FQ2"
echo "Output:     $OUTPUT_DIR"
echo "GPUs:       $NUM_GPUS"
echo "Container:  $CONTAINER"
echo ""

if [[ "$CONTAINER" == "docker" ]]; then
    # Docker execution
    docker run --rm --gpus all \
        -v "${REF_DIR}:${REF_DIR}" \
        -v "${FQ_DIR}:${FQ_DIR}" \
        -v "${OUTPUT_DIR}:${OUTPUT_DIR}" \
        ${PB_IMAGE} \
        pbrun deepvariant_germline \
        --ref "$REF" \
        --in-fq "$FQ1" "$FQ2" "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tPU:${SAMPLE}.1\tLB:${SAMPLE}" \
        --out-bam "${OUTPUT_DIR}/${SAMPLE}.bam" \
        --out-variants "${OUTPUT_DIR}/${SAMPLE}.g.vcf.gz" \
        --gvcf \
        --bwa-options "-M -T 30" \
        --num-gpus ${NUM_GPUS}

elif [[ "$CONTAINER" == "singularity" ]]; then
    # Check if Singularity image exists, if not pull it
    SIF_IMAGE="${OUTPUT_DIR}/../parabricks_${PB_VERSION}.sif"

    if [[ ! -f "$SIF_IMAGE" ]]; then
        echo "Pulling Parabricks Singularity image..."
        singularity pull "$SIF_IMAGE" "docker://${PB_IMAGE}"
    fi

    # Singularity execution
    singularity run --nv \
        -B "${REF_DIR}:${REF_DIR}" \
        -B "${FQ_DIR}:${FQ_DIR}" \
        -B "${OUTPUT_DIR}:${OUTPUT_DIR}" \
        "$SIF_IMAGE" \
        pbrun deepvariant_germline \
        --ref "$REF" \
        --in-fq "$FQ1" "$FQ2" "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tPU:${SAMPLE}.1\tLB:${SAMPLE}" \
        --out-bam "${OUTPUT_DIR}/${SAMPLE}.bam" \
        --out-variants "${OUTPUT_DIR}/${SAMPLE}.g.vcf.gz" \
        --gvcf \
        --bwa-options "-M -T 30" \
        --num-gpus ${NUM_GPUS}
else
    echo "Error: Unknown container runtime: $CONTAINER"
    exit 1
fi

echo ""
echo "=== Complete ==="
echo "BAM:  ${OUTPUT_DIR}/${SAMPLE}.bam"
echo "gVCF: ${OUTPUT_DIR}/${SAMPLE}.g.vcf.gz"
