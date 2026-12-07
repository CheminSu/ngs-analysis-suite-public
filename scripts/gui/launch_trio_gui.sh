#!/bin/bash
#===============================================================================
# Trio Pipeline v4 GUI Launcher
#===============================================================================
# 起動スクリプト
#
# 使用方法:
#   ./launch_trio_gui.sh
#
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GUI_SCRIPT="$SCRIPT_DIR/trio_pipeline_gui.py"

# Conda環境のアクティベート（必要に応じて）
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
fi

# PyQt5がインストールされているか確認
python3 -c "import PyQt5" 2>/dev/null
if [ $? -ne 0 ]; then
    echo "PyQt5 is not installed. Installing..."
    pip install PyQt5
fi

# GUIを起動
echo "Starting Trio Analysis Pipeline v4 GUI..."
python3 "$GUI_SCRIPT" "$@"
