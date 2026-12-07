#!/usr/bin/env bash
#===============================================================================
# hap.py Docker Wrapper
# Runs hap.py variant comparison via Docker container.
# Falls back to bcftools isec if Docker is unavailable.
#
# Usage:
#   bash run_happy.sh <truth_vcf> <query_vcf> [options]
#
# Options:
#   -f, --bed        BED file for evaluation regions
#   -r, --reference  Reference FASTA
#   -o, --output     Output prefix
#   -t, --threads    Number of threads (default: 4)
#   --no-docker      Skip Docker, use bcftools isec directly
#===============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Defaults
THREADS=4
HAPPY_IMAGE="jmcdani20/hap.py@sha256:0812d37e7210011e407914deb3da2094ec8258077b21d3211e694e5ca303b489"
USE_DOCKER=true
OUTPUT_PREFIX="happy_output"

# Parse arguments
TRUTH_VCF=""
QUERY_VCF=""
BED_FILE=""
REFERENCE=""

usage() {
    echo "Usage: $0 <truth_vcf> <query_vcf> [options]"
    echo ""
    echo "Options:"
    echo "  -f, --bed        BED file for evaluation regions"
    echo "  -r, --reference  Reference FASTA"
    echo "  -o, --output     Output prefix (default: happy_output)"
    echo "  -t, --threads    Number of threads (default: 4)"
    echo "  --no-docker      Skip Docker, use bcftools isec"
    echo "  -h, --help       Show this help"
    exit 1
}

[[ $# -lt 2 ]] && usage

TRUTH_VCF="$1"
QUERY_VCF="$2"
shift 2

while [[ $# -gt 0 ]]; do
    case "$1" in
        -f|--bed)       BED_FILE="$2"; shift 2 ;;
        -r|--reference) REFERENCE="$2"; shift 2 ;;
        -o|--output)    OUTPUT_PREFIX="$2"; shift 2 ;;
        -t|--threads)   THREADS="$2"; shift 2 ;;
        --no-docker)    USE_DOCKER=false; shift ;;
        -h|--help)      usage ;;
        *)              echo "Unknown option: $1"; usage ;;
    esac
done

# Validate inputs
for f in "$TRUTH_VCF" "$QUERY_VCF"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: File not found: $f"
        exit 1
    fi
done

OUTPUT_DIR="$(dirname "$OUTPUT_PREFIX")"
mkdir -p "$OUTPUT_DIR"

# --- hap.py via Docker -------------------------------------------------------

run_happy_docker() {
    echo "[hap.py] Running via Docker: $HAPPY_IMAGE"

    # Build mount arguments from input file paths
    local MOUNT_ARGS=()
    for path in "$TRUTH_VCF" "$QUERY_VCF" "$BED_FILE" "$REFERENCE" "$OUTPUT_DIR"; do
        if [[ -n "$path" && -e "$path" ]]; then
            local dir
            dir="$(cd "$(dirname "$path")" && pwd)"
            MOUNT_ARGS+=(-v "${dir}:${dir}:ro")
        fi
    done
    # Output dir needs write access
    MOUNT_ARGS+=(-v "${OUTPUT_DIR}:${OUTPUT_DIR}")

    local CMD=(
        docker run --rm
        "${MOUNT_ARGS[@]}"
        "$HAPPY_IMAGE"
        /opt/hap.py/bin/hap.py
        "$TRUTH_VCF"
        "$QUERY_VCF"
        -o "$OUTPUT_PREFIX"
        --threads "$THREADS"
    )

    [[ -n "$REFERENCE" ]] && CMD+=(-r "$REFERENCE")
    [[ -n "$BED_FILE" ]]  && CMD+=(-f "$BED_FILE")

    "${CMD[@]}"

    echo "[hap.py] Results saved to: ${OUTPUT_PREFIX}.*"
}

# --- bcftools isec fallback ---------------------------------------------------

run_bcftools_isec() {
    echo "[benchmark] Running bcftools isec fallback"

    local ISEC_DIR="${OUTPUT_PREFIX}_isec"
    mkdir -p "$ISEC_DIR"

    # Index VCFs if needed
    for vcf in "$TRUTH_VCF" "$QUERY_VCF"; do
        if [[ ! -f "${vcf}.tbi" && ! -f "${vcf}.csi" ]]; then
            tabix -p vcf "$vcf" 2>/dev/null || bcftools index "$vcf" 2>/dev/null || true
        fi
    done

    local BED_ARG=""
    [[ -n "$BED_FILE" ]] && BED_ARG="-R $BED_FILE"

    bcftools isec $BED_ARG \
        "$TRUTH_VCF" "$QUERY_VCF" \
        -p "$ISEC_DIR" \
        --threads "$THREADS" || true

    # Calculate metrics from isec output
    local FN=0 FP=0 TP_TRUTH=0 TP_QUERY=0
    [[ -f "${ISEC_DIR}/0000.vcf" ]] && FN=$(grep -cv '^#' "${ISEC_DIR}/0000.vcf" 2>/dev/null || echo 0)
    [[ -f "${ISEC_DIR}/0001.vcf" ]] && FP=$(grep -cv '^#' "${ISEC_DIR}/0001.vcf" 2>/dev/null || echo 0)
    [[ -f "${ISEC_DIR}/0002.vcf" ]] && TP_TRUTH=$(grep -cv '^#' "${ISEC_DIR}/0002.vcf" 2>/dev/null || echo 0)
    [[ -f "${ISEC_DIR}/0003.vcf" ]] && TP_QUERY=$(grep -cv '^#' "${ISEC_DIR}/0003.vcf" 2>/dev/null || echo 0)

    local TP=$TP_TRUTH
    local RECALL PRECISION F1
    if [[ $((TP + FN)) -gt 0 ]]; then
        RECALL=$(echo "scale=4; $TP / ($TP + $FN)" | bc)
    else
        RECALL="0.0000"
    fi
    if [[ $((TP + FP)) -gt 0 ]]; then
        PRECISION=$(echo "scale=4; $TP / ($TP + $FP)" | bc)
    else
        PRECISION="0.0000"
    fi
    if [[ $(echo "$RECALL + $PRECISION > 0" | bc) -eq 1 ]]; then
        F1=$(echo "scale=4; 2 * $RECALL * $PRECISION / ($RECALL + $PRECISION)" | bc)
    else
        F1="0.0000"
    fi

    echo "[benchmark] TP=$TP, FP=$FP, FN=$FN"
    echo "[benchmark] Recall=$RECALL, Precision=$PRECISION, F1=$F1"

    echo "[benchmark] Results saved to: $ISEC_DIR"
}

# --- Generate benchmark summary JSON -----------------------------------------

generate_summary_json() {
    local tool="$1"
    local json_file="${OUTPUT_PREFIX}_benchmark_summary.json"

    if [[ "$tool" == "hap.py" && -f "${OUTPUT_PREFIX}.summary.csv" ]]; then
        python3 "${SCRIPT_DIR}/parse_happy_csv.py" \
            --input "${OUTPUT_PREFIX}.summary.csv" \
            --output "$json_file"
    else
        # Generate from bcftools isec results
        cat > "$json_file" << EOF
{
    "tool": "$tool",
    "date": "$(date -Iseconds)",
    "truth_vcf": "$TRUTH_VCF",
    "query_vcf": "$QUERY_VCF",
    "regions_bed": "$BED_FILE",
    "reference": "$REFERENCE",
    "metrics": {
        "note": "Approximate metrics from bcftools isec"
    }
}
EOF
    fi

    echo "[benchmark] Summary JSON: $json_file"
}

# --- Main ---------------------------------------------------------------------

if $USE_DOCKER && command -v docker &>/dev/null; then
    if docker image inspect "$HAPPY_IMAGE" &>/dev/null || docker pull "$HAPPY_IMAGE" 2>/dev/null; then
        run_happy_docker
        generate_summary_json "hap.py"
    else
        echo "[WARNING] Docker image $HAPPY_IMAGE not available, falling back to bcftools isec"
        run_bcftools_isec
        generate_summary_json "bcftools_isec"
    fi
else
    if ! $USE_DOCKER; then
        echo "[benchmark] Docker disabled, using bcftools isec"
    else
        echo "[WARNING] Docker not available, falling back to bcftools isec"
    fi
    run_bcftools_isec
    generate_summary_json "bcftools_isec"
fi

echo "[benchmark] Benchmark complete"
