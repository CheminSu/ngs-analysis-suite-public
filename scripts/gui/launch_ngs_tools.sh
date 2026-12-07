#!/bin/bash
# NGS Analysis Tools - Unified GUI Launcher
# Includes: NGS Pipeline, Family Analysis, CNV Analysis

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Activate conda environment if needed
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate base 2>/dev/null || true
fi

# Launch unified GUI
cd "$SCRIPT_DIR"
python3 ngs_tools_gui.py "$@"
