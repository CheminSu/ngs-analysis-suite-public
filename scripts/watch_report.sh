#!/bin/bash
# watch_report.sh - Auto-refresh Selected sheet when file is saved
# Usage: ./watch_report.sh /path/to/integrated_clinical_report.xlsx
#
# LibreOffice で Excel ファイルを開き、Variant_Findings シートの ✓ 列に
# 何か入力して Ctrl+S で保存すると、自動的に Selected シートが更新されます。
# 更新後、LibreOffice で Ctrl+W → 再度開く、または Edit > Reload でリロード。

set -euo pipefail

XLSX="${1:?Usage: $0 <integrated_clinical_report.xlsx>}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REFRESH_SCRIPT="${SCRIPT_DIR}/refresh_selected.py"

if [ ! -f "$XLSX" ]; then
    echo "Error: File not found: $XLSX"
    exit 1
fi

if ! command -v inotifywait &>/dev/null; then
    echo "Error: inotifywait not found. Install: sudo apt install inotify-tools"
    exit 1
fi

WATCH_DIR="$(dirname "$XLSX")"
WATCH_FILE="$(basename "$XLSX")"

echo "📋 Watching: $XLSX"
echo "   LibreOffice で開いて ✓ 列に入力 → Ctrl+S で保存"
echo "   Selected シートが自動更新されます"
echo "   (Ctrl+C で終了)"
echo ""

while true; do
    # Watch the directory for close_write or moved_to events
    # LibreOffice saves by writing to tmp file then renaming
    inotifywait -q -e close_write -e moved_to "$WATCH_DIR" 2>/dev/null | while read -r dir event file; do
        if [ "$file" = "$WATCH_FILE" ]; then
            sleep 0.5  # Let LibreOffice finish writing
            echo "$(date '+%H:%M:%S') ♻️  File saved, refreshing Selected sheet..."
            python3 "$REFRESH_SCRIPT" "$XLSX" 2>&1 | sed 's/^/   /'
            echo ""
        fi
    done
done
