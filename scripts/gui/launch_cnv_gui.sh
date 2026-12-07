#!/bin/bash
# CNV Analysis GUI Launcher
# CNVkit & GATK gCNV

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Activate conda environment if needed
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate base 2>/dev/null || true
fi

# Launch GUI
cd "$SCRIPT_DIR"
python3 cnv_analysis_gui.py "$@"
