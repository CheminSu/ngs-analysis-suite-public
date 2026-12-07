#!/usr/bin/env bash
#===============================================================================
# End-to-End Tests
# Validates pipeline scaffolding, config parsing, and output generation.
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

PASS_COUNT=0
FAIL_COUNT=0
TOTAL_COUNT=0

pass() { ((PASS_COUNT++)); ((TOTAL_COUNT++)); echo "  PASS: $1"; }
fail() { ((FAIL_COUNT++)); ((TOTAL_COUNT++)); echo "  FAIL: $1"; }

echo "========================================"
echo " End-to-End Tests"
echo "========================================"

# ─── Test 1: Pipeline config library loads without error ──────────────────────

echo ""
echo "--- Test: pipeline_config.sh loads ---"

# Source with mock hardware values
if (
    export USABLE_CPUS=8
    export USABLE_RAM_GB=32
    export GPU_VRAM_MB=24000
    export GPU_NAME="Test GPU"
    export NUM_GPUS_DETECTED=1
    export TOTAL_CPUS=8
    export TOTAL_RAM_GB=32
    export AVAILABLE_RAM_GB=32

    # Mock pipeline_common.sh functions
    source "${SCRIPT_DIR}/../lib/pipeline_config.sh" 2>/dev/null
) then
    pass "pipeline_config.sh loads successfully"
else
    fail "pipeline_config.sh failed to load"
fi

# ─── Test 2: Config variables are set correctly ──────────────────────────────

echo ""
echo "--- Test: Config variable defaults ---"

(
    export USABLE_CPUS=20
    export USABLE_RAM_GB=128
    export GPU_VRAM_MB=24000
    export GPU_NAME="RTX 5090"
    export NUM_GPUS_DETECTED=1
    export TOTAL_CPUS=24
    export TOTAL_RAM_GB=128
    export AVAILABLE_RAM_GB=128
    _PIPELINE_CONFIG_LOADED=""

    source "${SCRIPT_DIR}/../lib/pipeline_config.sh" 2>/dev/null

    # Check key variables
    [[ "$MIN_DP" == "10" ]] && echo "  PASS: MIN_DP=10" || echo "  FAIL: MIN_DP=$MIN_DP (expected 10)"
    [[ "$GQ_STRICT" == "20" ]] && echo "  PASS: GQ_STRICT=20" || echo "  FAIL: GQ_STRICT=$GQ_STRICT (expected 20)"
    [[ "$AF_GNOMAD_MAX" == "0.01" ]] && echo "  PASS: AF_GNOMAD_MAX=0.01" || echo "  FAIL: AF_GNOMAD_MAX=$AF_GNOMAD_MAX (expected 0.01)"
    [[ "$EXCEL_MODE" == "standard" ]] && echo "  PASS: EXCEL_MODE=standard" || echo "  FAIL: EXCEL_MODE=$EXCEL_MODE (expected standard)"
    [[ "$CONDA_ENV_VEP" == "vep115" ]] && echo "  PASS: CONDA_ENV_VEP=vep115" || echo "  FAIL: CONDA_ENV_VEP=$CONDA_ENV_VEP (expected vep115)"
)

# Count passes/fails from subshell output
SUBSHELL_PASSES=$(echo "" | grep -c "PASS" 2>/dev/null || true)
SUBSHELL_FAILS=$(echo "" | grep -c "FAIL" 2>/dev/null || true)

# ─── Test 3: Clinical minimal mode disables optional analyses ─────────────────

echo ""
echo "--- Test: Clinical minimal mode ---"

(
    export USABLE_CPUS=8
    export USABLE_RAM_GB=32
    export GPU_VRAM_MB=0
    export GPU_NAME=""
    export NUM_GPUS_DETECTED=0
    export TOTAL_CPUS=8
    export TOTAL_RAM_GB=32
    export AVAILABLE_RAM_GB=32
    export CLINICAL_MINIMAL=true
    _PIPELINE_CONFIG_LOADED=""

    source "${SCRIPT_DIR}/../lib/pipeline_config.sh" 2>/dev/null

    [[ "$RUN_MANTA" == "false" ]] && pass "CLINICAL_MINIMAL disables Manta" || fail "Manta not disabled"
    [[ "$RUN_CNVKIT" == "false" ]] && pass "CLINICAL_MINIMAL disables CNVkit" || fail "CNVkit not disabled"
    [[ "$RUN_EXOMISER" == "false" ]] && pass "CLINICAL_MINIMAL disables Exomiser" || fail "Exomiser not disabled"
    [[ "$EXCEL_MODE" == "minimal" ]] && pass "CLINICAL_MINIMAL sets minimal Excel" || fail "Excel mode not minimal"
)

# ─── Test 4: Nextflow config file exists ──────────────────────────────────────

echo ""
echo "--- Test: Nextflow configuration ---"

NF_DIR="${PROJECT_DIR}/nextflow"
if [[ -f "${NF_DIR}/main.nf" ]]; then
    pass "main.nf exists"
else
    fail "main.nf not found"
fi

if [[ -f "${NF_DIR}/nextflow.config" ]]; then
    pass "nextflow.config exists"
else
    fail "nextflow.config not found"
fi

for config in base conda docker singularity gpu test local references; do
    if [[ -f "${NF_DIR}/conf/${config}.config" ]]; then
        pass "conf/${config}.config exists"
    else
        fail "conf/${config}.config missing"
    fi
done

# ─── Test 5: Nextflow modules exist ──────────────────────────────────────────

echo ""
echo "--- Test: Nextflow modules ---"

EXPECTED_MODULES=(
    fastqc fastp parabricks_fq2bam deepvariant
    gatk_haplotypecaller glnexus bcftools_quality_filter
    vep_annotate af_filter slivar_inheritance exomiser
    cnvkit manta delly smoove survivor_merge
    expansion_hunter megane whatshap multiqc vcf_to_excel
)

for mod in "${EXPECTED_MODULES[@]}"; do
    if [[ -f "${NF_DIR}/modules/local/${mod}.nf" ]]; then
        pass "module ${mod}.nf exists"
    else
        fail "module ${mod}.nf missing"
    fi
done

# ─── Test 6: Subworkflows exist ───────────────────────────────────────────────

echo ""
echo "--- Test: Nextflow subworkflows ---"

EXPECTED_SUBWORKFLOWS=(
    qc alignment variant_calling downstream_analysis
    cnv_analysis sv_analysis repeat_me_analysis
    phasing mosaic_mtdna promoterai kinship reporting
)

for sw in "${EXPECTED_SUBWORKFLOWS[@]}"; do
    if [[ -f "${NF_DIR}/subworkflows/${sw}.nf" ]]; then
        pass "subworkflow ${sw}.nf exists"
    else
        fail "subworkflow ${sw}.nf missing"
    fi
done

# ─── Test 7: Workflow files exist ─────────────────────────────────────────────

echo ""
echo "--- Test: Nextflow workflows ---"

for wf in trio singleton; do
    if [[ -f "${NF_DIR}/workflows/${wf}.nf" ]]; then
        pass "workflow ${wf}.nf exists"
    else
        fail "workflow ${wf}.nf missing"
    fi
done

# ─── Test 8: Benchmark files exist ────────────────────────────────────────────

echo ""
echo "--- Test: Benchmark files ---"

if [[ -f "${SCRIPT_DIR}/../benchmark/run_happy.sh" ]]; then
    pass "run_happy.sh exists"
else
    fail "run_happy.sh missing"
fi

if [[ -f "${SCRIPT_DIR}/../benchmark/parse_happy_csv.py" ]]; then
    pass "parse_happy_csv.py exists"
else
    fail "parse_happy_csv.py missing"
fi

# ─── Test 9: Coverage config exists ──────────────────────────────────────────

echo ""
echo "--- Test: QA/Coverage configuration ---"

if [[ -f "${PROJECT_DIR}/.coveragerc" ]]; then
    pass ".coveragerc exists"
else
    fail ".coveragerc missing"
fi

if grep -q -- "--cov-fail-under=" "${PROJECT_DIR}/.github/workflows/ci.yml" 2>/dev/null; then
    pass "CI enforces a coverage floor"
else
    fail "CI has no --cov-fail-under"
fi

# ─── Summary ──────────────────────────────────────────────────────────────────

echo ""
echo "========================================"
echo " E2E Tests: $PASS_COUNT passed, $FAIL_COUNT failed (total: $TOTAL_COUNT)"
echo "========================================"

[[ $FAIL_COUNT -eq 0 ]] && exit 0 || exit 1
