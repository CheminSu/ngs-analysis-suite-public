#!/usr/bin/env bash
# Run every test suite that needs no patient data or reference files.
# Usage: bash tests/run_all.sh [extra pytest args]
set -euo pipefail
cd "$(dirname "$0")/.."

echo "== Repository hygiene =="
python -m pytest -q tests/ "$@"

echo "== Python unit tests =="
python -m pytest -q \
  scripts/tests \
  scripts/cnv_wes_pipeline/tests \
  scripts/cnv_method_eval/tests \
  --ignore=scripts/tests/test_gui.py \
  --ignore=scripts/tests/test_accessibility.py \
  "$@"

if command -v bc >/dev/null 2>&1; then
  echo "== Bash unit tests =="
  bash scripts/tests/run_tests.sh
else
  echo "(skip Bash unit tests: 'bc' not installed)"
fi
