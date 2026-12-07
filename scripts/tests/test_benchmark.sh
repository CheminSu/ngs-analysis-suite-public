#!/usr/bin/env bash
#===============================================================================
# Benchmark Tests
# Tests for the hap.py wrapper and bcftools isec fallback.
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TEST_DATA_DIR="${SCRIPT_DIR}/data/benchmark"

PASS_COUNT=0
FAIL_COUNT=0
TOTAL_COUNT=0

pass() { ((PASS_COUNT++)); ((TOTAL_COUNT++)); echo "  PASS: $1"; }
fail() { ((FAIL_COUNT++)); ((TOTAL_COUNT++)); echo "  FAIL: $1"; }

echo "========================================"
echo " Benchmark Tests"
echo "========================================"

# --- Test 1: Test data files exist --------------------------------------------

echo ""
echo "--- Test: Benchmark test data exists ---"
for f in mini_truth.vcf mini_query.vcf mini_regions.bed; do
    if [[ -f "${TEST_DATA_DIR}/$f" ]]; then
        pass "$f exists"
    else
        fail "$f missing"
    fi
done

# --- Test 2: run_happy.sh exists and is executable ----------------------------

echo ""
echo "--- Test: run_happy.sh script ---"
HAPPY_SCRIPT="${SCRIPT_DIR}/../benchmark/run_happy.sh"
if [[ -f "$HAPPY_SCRIPT" ]]; then
    pass "run_happy.sh exists"
else
    fail "run_happy.sh not found"
fi

# --- Test 3: parse_happy_csv.py syntax check ----------------------------------

echo ""
echo "--- Test: parse_happy_csv.py syntax ---"
PARSE_SCRIPT="${SCRIPT_DIR}/../benchmark/parse_happy_csv.py"
if python3 -c "import ast; ast.parse(open('$PARSE_SCRIPT').read())" 2>/dev/null; then
    pass "parse_happy_csv.py syntax valid"
else
    fail "parse_happy_csv.py syntax error"
fi

# --- Test 4: bcftools isec fallback (no Docker) -------------------------------

echo ""
echo "--- Test: bcftools isec fallback ---"
if command -v bcftools &>/dev/null; then
    TMPDIR=$(mktemp -d)

    # Compress and index test VCFs
    bgzip -c "${TEST_DATA_DIR}/mini_truth.vcf" > "${TMPDIR}/truth.vcf.gz" 2>/dev/null
    bgzip -c "${TEST_DATA_DIR}/mini_query.vcf" > "${TMPDIR}/query.vcf.gz" 2>/dev/null
    tabix -p vcf "${TMPDIR}/truth.vcf.gz" 2>/dev/null
    tabix -p vcf "${TMPDIR}/query.vcf.gz" 2>/dev/null

    if bash "$HAPPY_SCRIPT" \
        "${TMPDIR}/truth.vcf.gz" \
        "${TMPDIR}/query.vcf.gz" \
        --no-docker \
        -f "${TEST_DATA_DIR}/mini_regions.bed" \
        -o "${TMPDIR}/test_output" 2>/dev/null; then
        pass "bcftools isec fallback runs"
    else
        fail "bcftools isec fallback failed"
    fi

    # Check JSON output
    if [[ -f "${TMPDIR}/test_output_benchmark_summary.json" ]]; then
        pass "benchmark summary JSON generated"
    else
        fail "benchmark summary JSON not found"
    fi

    rm -rf "$TMPDIR"
else
    echo "  SKIP: bcftools not available"
fi

# --- Test 5: run_happy.sh --help ----------------------------------------------

echo ""
echo "--- Test: run_happy.sh help ---"
if bash "$HAPPY_SCRIPT" --help 2>&1 | grep -q "Usage:"; then
    pass "--help shows usage"
else
    fail "--help does not show usage"
fi

# --- Summary ------------------------------------------------------------------

echo ""
echo "========================================"
echo " Benchmark Tests: $PASS_COUNT passed, $FAIL_COUNT failed (total: $TOTAL_COUNT)"
echo "========================================"

[[ $FAIL_COUNT -eq 0 ]] && exit 0 || exit 1
