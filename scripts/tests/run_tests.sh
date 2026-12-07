#!/usr/bin/env bash
#===============================================================================
# NGS Pipeline - Test Runner
#===============================================================================
# 全テスト（Bash + Python）を実行し、結果サマリーを表示する
#
# 実行方法:
#   bash scripts/tests/run_tests.sh
#===============================================================================

set -uo pipefail

TEST_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TOTAL_PASS=0
TOTAL_FAIL=0
BASH_STATUS="NOT RUN"
PYTHON_STATUS="NOT RUN"
INTEGRATION_STATUS="NOT RUN"
GUI_STATUS="NOT RUN"

echo "========================================================================"
echo "  NGS Pipeline Test Suite"
echo "  $(date '+%Y-%m-%d %H:%M:%S')"
echo "========================================================================"

#===============================================================================
# 1. Bash Unit Tests
#===============================================================================

echo ""
echo "------------------------------------------------------------------------"
echo "  [1/4] Running Bash unit tests..."
echo "------------------------------------------------------------------------"

if [[ -f "$TEST_DIR/test_pipeline_functions.sh" ]]; then
    bash_output=$(bash "$TEST_DIR/test_pipeline_functions.sh" 2>&1)
    bash_exit=$?
    echo "$bash_output"

    # Bash テストの結果をパース（サマリーブロック内の PASS:/FAIL: 行から取得）
    # サマリーブロックは "Bash Unit Test Results" の後に "  PASS: N" "  FAIL: N" がある
    # tail -1 で最後の（サマリー行の）値を取得、grep -oP で数値のみを安全に抽出
    bash_pass=$(echo "$bash_output" | grep -E "^  PASS: [0-9]+$" | tail -1 | grep -oE '[0-9]+' || echo "0")
    bash_fail=$(echo "$bash_output" | grep -E "^  FAIL: [0-9]+$" | tail -1 | grep -oE '[0-9]+' || echo "0")
    # 空文字列の場合のフォールバック
    bash_pass="${bash_pass:-0}"
    bash_fail="${bash_fail:-0}"
    TOTAL_PASS=$((TOTAL_PASS + bash_pass))
    TOTAL_FAIL=$((TOTAL_FAIL + bash_fail))

    if [[ $bash_exit -eq 0 ]]; then
        BASH_STATUS="PASS ($bash_pass passed)"
    else
        BASH_STATUS="FAIL ($bash_fail failed, $bash_pass passed)"
    fi
else
    BASH_STATUS="SKIP (test file not found)"
    echo "  WARNING: test_pipeline_functions.sh not found"
fi

#===============================================================================
# 2. Python Unit Tests
#===============================================================================

echo ""
echo "------------------------------------------------------------------------"
echo "  [2/4] Running Python unit tests..."
echo "------------------------------------------------------------------------"

if [[ -f "$TEST_DIR/test_workers.py" ]]; then
    python_output=$(python3 "$TEST_DIR/test_workers.py" 2>&1)
    python_exit=$?
    echo "$python_output"

    # Python テストの結果をパース（unittest の出力から）
    # "Ran X tests" の行からテスト数を取得
    ran_line=$(echo "$python_output" | grep -oE "Ran [0-9]+ test" | head -1)
    python_total=$(echo "$ran_line" | grep -oE "[0-9]+" || echo "0")
    python_total="${python_total:-0}"

    if [[ $python_exit -eq 0 ]]; then
        # unittest の OK 出力の場合、skipped テストを検出
        skipped=$(echo "$python_output" | grep -oE "skipped=[0-9]+" | grep -oE "[0-9]+" || echo "0")
        skipped="${skipped:-0}"
        python_pass=$((python_total - skipped))
        TOTAL_PASS=$((TOTAL_PASS + python_pass))
        PYTHON_STATUS="PASS ($python_pass passed, $skipped skipped)"
    else
        # 失敗した場合
        python_failures=$(echo "$python_output" | grep -oE "failures=[0-9]+" | grep -oE "[0-9]+" || echo "0")
        python_errors=$(echo "$python_output" | grep -oE "errors=[0-9]+" | grep -oE "[0-9]+" || echo "0")
        python_failures="${python_failures:-0}"
        python_errors="${python_errors:-0}"
        python_fail=$((python_failures + python_errors))
        python_pass=$((python_total - python_fail))
        TOTAL_PASS=$((TOTAL_PASS + python_pass))
        TOTAL_FAIL=$((TOTAL_FAIL + python_fail))
        PYTHON_STATUS="FAIL ($python_fail failed, $python_pass passed)"
    fi
else
    PYTHON_STATUS="SKIP (test file not found)"
    echo "  WARNING: test_workers.py not found"
fi

#===============================================================================
# 3. Integration Tests
#===============================================================================

echo ""
echo "------------------------------------------------------------------------"
echo "  [3/4] Running integration tests..."
echo "------------------------------------------------------------------------"

if [[ -f "$TEST_DIR/test_integration.sh" ]]; then
    integration_output=$(bash "$TEST_DIR/test_integration.sh" 2>&1)
    integration_exit=$?
    echo "$integration_output"

    # Integration テストの結果をパース
    integration_pass=$(echo "$integration_output" | grep -E "^  PASS: [0-9]+$" | tail -1 | grep -oE '[0-9]+' || echo "0")
    integration_fail=$(echo "$integration_output" | grep -E "^  FAIL: [0-9]+$" | tail -1 | grep -oE '[0-9]+' || echo "0")
    integration_pass="${integration_pass:-0}"
    integration_fail="${integration_fail:-0}"
    TOTAL_PASS=$((TOTAL_PASS + integration_pass))
    TOTAL_FAIL=$((TOTAL_FAIL + integration_fail))

    if [[ $integration_exit -eq 0 ]]; then
        INTEGRATION_STATUS="PASS ($integration_pass passed)"
    else
        INTEGRATION_STATUS="FAIL ($integration_fail failed, $integration_pass passed)"
    fi
else
    INTEGRATION_STATUS="SKIP (test file not found)"
    echo "  WARNING: test_integration.sh not found"
fi

#===============================================================================
# 4. GUI Tests
#===============================================================================

echo ""
echo "------------------------------------------------------------------------"
echo "  [4/4] Running GUI tests..."
echo "------------------------------------------------------------------------"

if [[ -f "$TEST_DIR/test_gui.py" ]]; then
    gui_output=$(python3 "$TEST_DIR/test_gui.py" 2>&1)
    gui_exit=$?
    echo "$gui_output"

    # GUI テストの結果をパース（unittest の出力から）
    gui_ran_line=$(echo "$gui_output" | grep -oE "Ran [0-9]+ test" | head -1)
    gui_total=$(echo "$gui_ran_line" | grep -oE "[0-9]+" || echo "0")
    gui_total="${gui_total:-0}"

    if [[ $gui_exit -eq 0 ]]; then
        gui_skipped=$(echo "$gui_output" | grep -oE "skipped=[0-9]+" | grep -oE "[0-9]+" || echo "0")
        gui_skipped="${gui_skipped:-0}"
        gui_pass=$((gui_total - gui_skipped))
        TOTAL_PASS=$((TOTAL_PASS + gui_pass))
        GUI_STATUS="PASS ($gui_pass passed, $gui_skipped skipped)"
    else
        gui_failures=$(echo "$gui_output" | grep -oE "failures=[0-9]+" | grep -oE "[0-9]+" || echo "0")
        gui_errors=$(echo "$gui_output" | grep -oE "errors=[0-9]+" | grep -oE "[0-9]+" || echo "0")
        gui_failures="${gui_failures:-0}"
        gui_errors="${gui_errors:-0}"
        gui_fail=$((gui_failures + gui_errors))
        gui_pass=$((gui_total - gui_fail))
        TOTAL_PASS=$((TOTAL_PASS + gui_pass))
        TOTAL_FAIL=$((TOTAL_FAIL + gui_fail))
        GUI_STATUS="FAIL ($gui_fail failed, $gui_pass passed)"
    fi
else
    GUI_STATUS="SKIP (test file not found)"
    echo "  WARNING: test_gui.py not found"
fi

#===============================================================================
# 結果サマリー
#===============================================================================

echo ""
echo "========================================================================"
echo "  Test Suite Summary"
echo "========================================================================"
echo "  Bash tests:        $BASH_STATUS"
echo "  Python tests:      $PYTHON_STATUS"
echo "  Integration tests: $INTEGRATION_STATUS"
echo "  GUI tests:         $GUI_STATUS"
echo "------------------------------------------------------------------------"
echo "  Total PASS: $TOTAL_PASS"
echo "  Total FAIL: $TOTAL_FAIL"
echo "========================================================================"

if [[ $TOTAL_FAIL -gt 0 ]]; then
    echo "  RESULT: FAILED"
    echo "========================================================================"
    exit 1
else
    echo "  RESULT: ALL TESTS PASSED"
    echo "========================================================================"
    exit 0
fi
