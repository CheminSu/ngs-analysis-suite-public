#!/usr/bin/env bash
# Sequentially re-run the corrected mtDNA module for a list of sample dirs (one per line).
# Usage: rerun_mtdna_batch.sh <dir_list_file> [--report]
set -eo pipefail
LIST="${1:?usage: rerun_mtdna_batch.sh <dir_list_file> [--report]}"
REPORT="${2:-}"
RERUN=/home/user/NGS/scripts/rerun_mtdna_fixed.sh
n=0; ok=0; fail=0
while IFS= read -r dir; do
  [ -z "$dir" ] && continue
  n=$((n+1))
  echo "==================== [$n] $dir ===================="
  if bash "$RERUN" "$dir" $REPORT; then ok=$((ok+1)); else echo "[BATCH] FAILED: $dir"; fail=$((fail+1)); fi
done < "$LIST"
echo "==================== BATCH COMPLETE: $ok ok / $fail failed / $n total ===================="
