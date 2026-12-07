#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline - Quick Setup Script
#
# This script helps you set up the pipeline in a new environment
#===============================================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "==============================================================================="
echo " Trio Analysis Pipeline - Setup"
echo "==============================================================================="
echo ""

# Check for conda
if ! command -v conda &> /dev/null; then
    echo "Error: Conda not found. Please install Miniconda or Anaconda first."
    echo "Download from: https://docs.conda.io/en/latest/miniconda.html"
    exit 1
fi

echo "Select installation method:"
echo "  1) Conda environment only"
echo "  2) Singularity container only"
echo "  3) Both Conda and Singularity"
echo ""
read -p "Enter choice [1-3]: " CHOICE

case $CHOICE in
    1)
        echo ""
        echo "=== Installing Conda environment ==="
        cd "$SCRIPT_DIR"

        echo "Creating conda environment 'trio_analysis'..."
        conda env create -f conda/environment.yml

        echo ""
        echo "Installing additional tools..."
        read -p "Install to directory [~/tools]: " INSTALL_DIR
        INSTALL_DIR="${INSTALL_DIR:-$HOME/tools}"

        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate trio_analysis
        bash conda/install_additional_tools.sh "$INSTALL_DIR"

        echo ""
        echo "=== Setup Complete ==="
        echo ""
        echo "To use the pipeline:"
        echo "  1. conda activate trio_analysis"
        echo "  2. source $INSTALL_DIR/tool_paths.sh"
        echo "  3. bash scripts/run_trio_pipeline_portable.sh <config.tsv> --runtime conda"
        ;;

    2)
        echo ""
        echo "=== Building Singularity container ==="
        cd "$SCRIPT_DIR/singularity"

        if ! command -v singularity &> /dev/null; then
            echo "Error: Singularity not found. Please install Singularity first."
            echo "https://sylabs.io/guides/latest/user-guide/quick_start.html"
            exit 1
        fi

        echo "Building container (requires sudo)..."
        sudo singularity build trio_analysis.sif trio_analysis.def

        echo ""
        echo "=== Setup Complete ==="
        echo ""
        echo "To use the pipeline:"
        echo "  bash scripts/run_trio_pipeline_portable.sh <config.tsv> \\"
        echo "      --runtime singularity \\"
        echo "      --container $SCRIPT_DIR/singularity/trio_analysis.sif"
        ;;

    3)
        echo ""
        echo "=== Installing Conda environment ==="
        cd "$SCRIPT_DIR"
        conda env create -f conda/environment.yml

        read -p "Install additional tools to [~/tools]: " INSTALL_DIR
        INSTALL_DIR="${INSTALL_DIR:-$HOME/tools}"

        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate trio_analysis
        bash conda/install_additional_tools.sh "$INSTALL_DIR"

        echo ""
        echo "=== Building Singularity container ==="
        cd "$SCRIPT_DIR/singularity"

        if command -v singularity &> /dev/null; then
            echo "Building container (requires sudo)..."
            sudo singularity build trio_analysis.sif trio_analysis.def
        else
            echo "Warning: Singularity not found. Skipping container build."
        fi

        echo ""
        echo "=== Setup Complete ==="
        echo ""
        echo "Conda usage:"
        echo "  conda activate trio_analysis"
        echo "  source $INSTALL_DIR/tool_paths.sh"
        echo "  bash scripts/run_trio_pipeline_portable.sh <config.tsv> --runtime conda"
        echo ""
        echo "Singularity usage:"
        echo "  bash scripts/run_trio_pipeline_portable.sh <config.tsv> \\"
        echo "      --runtime singularity \\"
        echo "      --container $SCRIPT_DIR/singularity/trio_analysis.sif"
        ;;

    *)
        echo "Invalid choice"
        exit 1
        ;;
esac

echo ""
echo "Next steps:"
echo "  1. Copy config/trio_config_template.tsv and edit with your paths"
echo "  2. Create a PED file for your trio"
echo "  3. Run the pipeline"
echo ""
echo "Documentation: docs/README.md"
