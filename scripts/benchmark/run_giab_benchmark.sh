#!/usr/bin/env bash
#===============================================================================
# GIAB Benchmark Framework
# Validates pipeline accuracy against NIST truth sets
#===============================================================================

set -euo pipefail

BENCHMARK_DIR="${1:-/home/user/NGS/scripts/benchmark}"
TRUTH_DIR="${TRUTH_DIR:-/data/extradrive3/reference/giab}"
RESULTS_DIR="${RESULTS_DIR:-${BENCHMARK_DIR}/results}"

usage() {
    echo "Usage: $0 [benchmark_dir]"
    echo ""
    echo "Validates NGS pipeline against GIAB truth sets."
    echo "Requires: hap.py, truvari, GIAB truth VCFs"
    echo ""
    echo "Environment variables:"
    echo "  TRUTH_DIR   - Path to GIAB truth sets (default: /media/.../giab)"
    echo "  RESULTS_DIR - Path to store benchmark results"
    echo "  PIPELINE_VCF - Pipeline output VCF to benchmark"
    echo "  TRUTH_VCF    - GIAB truth VCF"
    echo "  TRUTH_BED    - GIAB high-confidence BED"
}

benchmark_snv_indel() {
    local pipeline_vcf="$1"
    local truth_vcf="$2"
    local truth_bed="$3"
    local output_prefix="$4"

    echo "=== SNV/InDel Benchmarking ==="
    echo "Pipeline VCF: $pipeline_vcf"
    echo "Truth VCF: $truth_vcf"

    if command -v hap.py &>/dev/null; then
        hap.py "$truth_vcf" "$pipeline_vcf" \
            -f "$truth_bed" \
            -r "${REF_GENOME}" \
            -o "$output_prefix" \
            --threads 8 \
            2>&1 | tee "${output_prefix}.log"

        echo ""
        echo "=== Results ==="
        if [[ -f "${output_prefix}.summary.csv" ]]; then
            column -t -s',' "${output_prefix}.summary.csv"
        fi
    else
        echo "WARNING: hap.py not installed. Install with: conda install -c bioconda hap.py"
        echo "Falling back to bcftools isec comparison..."

        mkdir -p "${output_prefix}_isec"
        bcftools isec -p "${output_prefix}_isec" "$truth_vcf" "$pipeline_vcf" 2>/dev/null

        local fn=$(bcftools view -H "${output_prefix}_isec/0000.vcf" 2>/dev/null | wc -l)
        local fp=$(bcftools view -H "${output_prefix}_isec/0001.vcf" 2>/dev/null | wc -l)
        local tp=$(bcftools view -H "${output_prefix}_isec/0002.vcf" 2>/dev/null | wc -l)

        local precision=$(echo "scale=4; $tp / ($tp + $fp)" | bc 2>/dev/null || echo "N/A")
        local recall=$(echo "scale=4; $tp / ($tp + $fn)" | bc 2>/dev/null || echo "N/A")
        local f1=$(echo "scale=4; 2 * $precision * $recall / ($precision + $recall)" | bc 2>/dev/null || echo "N/A")

        echo "TP: $tp, FP: $fp, FN: $fn"
        echo "Precision: $precision, Recall: $recall, F1: $f1"
    fi
}

benchmark_sv() {
    local pipeline_vcf="$1"
    local truth_vcf="$2"
    local output_dir="$3"

    echo "=== SV Benchmarking ==="

    if command -v truvari &>/dev/null; then
        truvari bench \
            -b "$truth_vcf" \
            -c "$pipeline_vcf" \
            -f "${REF_GENOME}" \
            -o "$output_dir" \
            --passonly \
            2>&1 | tee "${output_dir}/truvari.log"

        if [[ -f "$output_dir/summary.json" ]]; then
            python3 -c "
import json
with open('$output_dir/summary.json') as f:
    d = json.load(f)
print(f'SV Precision: {d[\"precision\"]:.4f}')
print(f'SV Recall: {d[\"recall\"]:.4f}')
print(f'SV F1: {d[\"f1\"]:.4f}')
"
        fi
    else
        echo "WARNING: truvari not installed. Install with: pip install truvari"
    fi
}

generate_benchmark_report() {
    local results_dir="$1"
    local report_file="$results_dir/benchmark_report.md"

    cat > "$report_file" << 'REPORT_EOF'
# GIAB Benchmark Report

## Date: $(date '+%Y-%m-%d %H:%M:%S')

## Pipeline Version: v6.1

## Truth Set: GIAB HG002/HG005

## Results

### SNV/InDel (hap.py)
See: results/snv_indel/

### Structural Variants (truvari)
See: results/sv/

## Interpretation
- Precision > 0.99 and Recall > 0.98 for SNVs is expected
- Precision > 0.95 and Recall > 0.90 for InDels is expected
- SV F1 > 0.80 is considered good for clinical SV calling
REPORT_EOF

    echo "Benchmark report: $report_file"
}

# Main
if [[ "${1:-}" == "-h" ]] || [[ "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi

echo "================================================"
echo " GIAB Benchmark Framework"
echo " $(date '+%Y-%m-%d %H:%M:%S')"
echo "================================================"

mkdir -p "$RESULTS_DIR"

if [[ -n "${PIPELINE_VCF:-}" ]] && [[ -n "${TRUTH_VCF:-}" ]]; then
    benchmark_snv_indel "$PIPELINE_VCF" "$TRUTH_VCF" "${TRUTH_BED:-}" "$RESULTS_DIR/snv_indel"
fi

if [[ -n "${PIPELINE_SV_VCF:-}" ]] && [[ -n "${TRUTH_SV_VCF:-}" ]]; then
    benchmark_sv "$PIPELINE_SV_VCF" "$TRUTH_SV_VCF" "$RESULTS_DIR/sv"
fi

generate_benchmark_report "$RESULTS_DIR"

echo ""
echo "Benchmark complete. Results in: $RESULTS_DIR"
