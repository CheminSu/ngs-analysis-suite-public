#!/bin/bash
# Family Analysis GUI Launcher
# Trio Relatedness & QC Analysis

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Activate conda environment if needed
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate base 2>/dev/null || true
fi

# Launch GUI
cd "$SCRIPT_DIR"
python3 family_analysis_gui.py "$@"
