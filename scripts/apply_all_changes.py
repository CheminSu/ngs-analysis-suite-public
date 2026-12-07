#!/usr/bin/env python3
"""Apply all reviewer-requested changes to the NGS pipeline.
Run with: python3 /home/user/NGS/scripts/apply_all_changes.py
"""
import os

# =============================================================================
# Change 1: Parallel execution in singleton pipeline
# =============================================================================
def apply_change_1():
    fp = '/home/user/NGS/scripts/run_singleton_pipeline_v6_optimized.sh'
    with open(fp, 'r') as f:
        lines = f.readlines()

    new_block = [
        '    # === Parallel Phase: Independent analyses ===\n',
        '    # Group 1: CNV tools (can run in parallel)\n',
        '    log_info "Starting parallel CNV/SV/Repeat analysis..."\n',
        '\n',
        '    local PARALLEL_PIDS=()\n',
        '\n',
        '    # CNV group (share BAM input, independent outputs)\n',
        '    {\n',
        '        run_step_safe "8" "CNVkit" step_8_cnvkit || true\n',
        '        run_step_safe "10" "GATK gCNV" step_10_gatk_gcnv || true\n',
        '        run_step_safe "10a" "ClinCNV" step_10a_clincnv || true\n',
        '        run_step_safe "10b" "Excavator2" step_10b_excavator2 || true\n',
        '    } &\n',
        '    PARALLEL_PIDS+=($!)\n',
        '\n',
        '    # SV group\n',
        '    {\n',
        '        run_step_safe "14" "Manta SV" step_14_manta || true\n',
        '        run_step_safe "15" "Delly SV" step_15_delly || true\n',
        '        run_step_safe "16" "Smoove SV" step_16_smoove || true\n',
        '    } &\n',
        '    PARALLEL_PIDS+=($!)\n',
        '\n',
        '    # Independent analyses\n',
        '    {\n',
        '        run_step_safe "11" "ExpansionHunter" step_11_expansion_hunter || true\n',
        '        run_step_safe "18" "WhatsHap Phasing" step_18_whatshap || true\n',
        '    } &\n',
        '    PARALLEL_PIDS+=($!)\n',
        '\n',
        '    # Wait for all parallel groups\n',
        '    local parallel_failed=0\n',
        '    for pid in "${PARALLEL_PIDS[@]}"; do\n',
        '        wait $pid || ((parallel_failed++))\n',
        '    done\n',
        '    [[ $parallel_failed -gt 0 ]] && log_warn "$parallel_failed parallel group(s) had errors"\n',
        '\n',
        '    # Sequential: steps that depend on parallel results\n',
        '    run_step_safe "17" "SURVIVOR SV" step_17_survivor || true\n',
        '    run_step_safe "12" "Mosaic Detection" step_12_mosaic || true\n',
        '    run_step_safe "13" "mtDNA Analysis" step_13_mtdna || true\n',
        '    run_step_safe "19" "MEGAnE" step_19_megane || true\n',
    ]

    new_lines = lines[:3572] + new_block + lines[3590:]
    with open(fp, 'w') as f:
        f.writelines(new_lines)
    print("[OK] Change 1: Parallel execution block added")

# =============================================================================
# Change 2 & 3: Resource monitoring + Provenance tracking in pipeline_common.sh
# =============================================================================
def apply_change_2_3():
    fp = '/home/user/NGS/scripts/lib/pipeline_common.sh'
    with open(fp, 'r') as f:
        content = f.read()

    marker = '###############################################################################\n# \u95a2\u6570\u306e\u30a8\u30af\u30b9\u30dd\u30fc\u30c8'

    new_funcs = r'''#===============================================================================
# Runtime Resource Monitoring
#===============================================================================

start_resource_monitor() {
    local output_file="${1:-${OUTPUT_DIR}/summary/resource_usage.tsv}"
    local interval="${2:-30}"
    mkdir -p "$(dirname "$output_file")"
    echo -e "TIMESTAMP\tRSS_GB\tAVAIL_RAM_GB\tCPU_USAGE\tGPU_UTIL\tGPU_MEM_MB" > "$output_file"

    (
        while true; do
            local ts=$(date '+%Y-%m-%d %H:%M:%S')
            local rss=$(free -g 2>/dev/null | awk '/^Mem:/ {print $3}' || echo "0")
            local avail=$(free -g 2>/dev/null | awk '/^Mem:/ {print $7}' || echo "0")
            local cpu=$(top -bn1 2>/dev/null | grep "Cpu(s)" | awk '{print $2}' || echo "0")
            local gpu_util="N/A"
            local gpu_mem="N/A"
            if command -v nvidia-smi &>/dev/null; then
                gpu_util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "N/A")
                gpu_mem=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "N/A")
            fi
            echo -e "${ts}\t${rss}\t${avail}\t${cpu}\t${gpu_util}\t${gpu_mem}" >> "$output_file"
            sleep "$interval"
        done
    ) &
    RESOURCE_MONITOR_PID=$!
    log_info "Resource monitor started (PID: $RESOURCE_MONITOR_PID, interval: ${interval}s)"
}

stop_resource_monitor() {
    if [[ -n "${RESOURCE_MONITOR_PID:-}" ]] && kill -0 "$RESOURCE_MONITOR_PID" 2>/dev/null; then
        kill "$RESOURCE_MONITOR_PID" 2>/dev/null
        wait "$RESOURCE_MONITOR_PID" 2>/dev/null || true
        log_info "Resource monitor stopped"
    fi
}

#===============================================================================
# Run Provenance / Manifest Tracking
#===============================================================================

generate_run_manifest() {
    local output_dir="$1"
    local manifest_file="$output_dir/summary/run_manifest.json"
    mkdir -p "$output_dir/summary"

    # Collect tool versions
    local vep_version=$(vep --help 2>&1 | head -1 || echo "unknown")
    local bcftools_version=$(bcftools --version 2>/dev/null | head -1 || echo "unknown")
    local samtools_version=$(samtools --version 2>/dev/null | head -1 || echo "unknown")

    # Collect reference file checksums (first 1000 bytes for speed)
    local ref_md5="unknown"
    if [[ -f "${REF_GENOME:-}" ]]; then
        ref_md5=$(head -c 1000 "$REF_GENOME" | md5sum | cut -d' ' -f1 2>/dev/null || echo "unknown")
    fi

    cat > "$manifest_file" << MANIFEST_EOF
{
    "pipeline_version": "v6.1",
    "run_date": "$(date -Iseconds)",
    "run_user": "$USER",
    "hostname": "$(hostname)",
    "sample_ids": {
        "proband": "${PROBAND_ID:-unknown}",
        "father": "${FATHER_ID:-N/A}",
        "mother": "${MOTHER_ID:-N/A}"
    },
    "reference_genome": {
        "path": "${REF_GENOME:-unknown}",
        "partial_md5": "$ref_md5"
    },
    "tool_versions": {
        "bcftools": "$bcftools_version",
        "samtools": "$samtools_version",
        "vep": "$vep_version"
    },
    "databases": {
        "dbnsfp": "${DBNSFP_DB:-unknown}",
        "clinvar": "${CLINVAR_VCF:-unknown}",
        "hgmd": "${HGMD_VCF:-unknown}",
        "gnomad": "v4.1"
    },
    "configuration": {
        "preset": "${VEP_ANNOTATION_PRESET:-STANDARD}",
        "run_deepvariant": ${RUN_DEEPVARIANT:-true},
        "run_gatk": ${RUN_GATK:-true},
        "run_sv": ${RUN_SV_ANALYSIS:-true},
        "analysis_mode": "${ANALYSIS_MODE:-wgs}"
    },
    "hardware": {
        "cpu_count": ${TOTAL_CPUS:-0},
        "ram_gb": ${TOTAL_RAM_GB:-0},
        "gpu": "${GPU_NAME:-none}"
    }
}
MANIFEST_EOF

    chmod 600 "$manifest_file"
    log_info "Run manifest saved to: $manifest_file"
}

'''

    content = content.replace(marker, new_funcs + marker)

    old_exp = 'export -f detect_hardware\nexport -f load_preset_fields'
    new_exp = 'export -f detect_hardware\nexport -f load_preset_fields\nexport -f start_resource_monitor\nexport -f stop_resource_monitor\nexport -f generate_run_manifest'
    content = content.replace(old_exp, new_exp)

    with open(fp, 'w') as f:
        f.write(content)
    print("[OK] Change 2: Resource monitoring added")
    print("[OK] Change 3: Provenance tracking added")

# =============================================================================
# Change 4: GIAB benchmark framework
# =============================================================================
def apply_change_4():
    d = '/home/user/NGS/scripts/benchmark'
    os.makedirs(d, exist_ok=True)
    fp = os.path.join(d, 'run_giab_benchmark.sh')

    content = r'''#!/usr/bin/env bash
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
'''

    with open(fp, 'w') as f:
        f.write(content)
    os.chmod(fp, 0o755)
    print("[OK] Change 4: GIAB benchmark created")

# =============================================================================
# Change 5: .gitignore
# =============================================================================
def apply_change_5():
    fp = '/home/user/NGS/.gitignore'
    content = '''# Results and output
scripts/results/
results/
test_results/
work/

# Backup files
*.bak
*.bak.*
*~

# Python
__pycache__/
*.pyc
*.pyo
.pytest_cache/

# Generated reports in GUI dir
scripts/gui/g2p_log_dir_*
scripts/gui/html_report_*
scripts/gui/txt_report_*
scripts/gui/*.log

# Large reference data
*.fa
*.fa.fai
*.dict
*.bam
*.bai
*.cram
*.crai
*.vcf.gz
*.vcf.gz.tbi

# Temp files
tmp/
*.tmp

# IDE
.vscode/
.idea/

# Environment
.env
*.credentials
'''
    with open(fp, 'w') as f:
        f.write(content)
    print("[OK] Change 5: .gitignore created")

# Run all
apply_change_1()
apply_change_2_3()
apply_change_4()
apply_change_5()
print("\nAll changes applied!")
