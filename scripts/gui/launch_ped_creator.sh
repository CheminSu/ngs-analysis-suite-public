#!/bin/bash
# PED File Creator GUI Launcher

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Activate conda environment if available
if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate ngs_analysis 2>/dev/null || conda activate base
fi

# Launch GUI
python3 "$SCRIPT_DIR/ped_creator_gui.py"
