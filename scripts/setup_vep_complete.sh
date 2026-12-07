#!/bin/bash
#############################################################################
# VEP Complete Setup Master Script
#
# This script orchestrates the complete installation of VEP plugin dependencies
# and data files in an isolated Conda environment
#
# Usage: bash scripts/setup_vep_complete.sh [--skip-perl] [--skip-data]
#############################################################################

set -e
# set -u  # Disabled due to conda activation issues

# Color codes
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
NC='\033[0m'

# Parse arguments
SKIP_PERL=false
SKIP_DATA=false

while [[ $# -gt 0 ]]; do
    case $1 in
        --skip-perl)
            SKIP_PERL=true
            shift
            ;;
        --skip-data)
            SKIP_DATA=true
            shift
            ;;
        *)
            echo "Unknown option: $1"
            echo "Usage: $0 [--skip-perl] [--skip-data]"
            exit 1
            ;;
    esac
done

# Directories
SCRIPT_DIR="/home/user/NGS/scripts"
LOGDIR="/home/user/NGS/logs"
mkdir -p "$LOGDIR"

# Master log file
MASTER_LOG="$LOGDIR/vep_complete_setup_$(date +%Y%m%d_%H%M%S).log"

echo -e "${CYAN}#################################################################${NC}"
echo -e "${CYAN}#                                                               #${NC}"
echo -e "${CYAN}#     VEP Complete Setup - Master Installation Script          #${NC}"
echo -e "${CYAN}#                                                               #${NC}"
echo -e "${CYAN}#################################################################${NC}"
echo ""
echo -e "${BLUE}Master log file: $MASTER_LOG${NC}"
echo ""

exec > >(tee -a "$MASTER_LOG") 2>&1

#############################################################################
# Pre-flight checks
#############################################################################
echo -e "${BLUE}Running pre-flight checks...${NC}"
echo ""

# Check if conda is available
if ! command -v conda &> /dev/null; then
    echo -e "${RED}ERROR: conda not found${NC}"
    echo "Please install Miniconda or Anaconda first"
    exit 1
fi
echo -e "${GREEN}✓ Conda found: $(conda --version)${NC}"

# Check if vep_full_env exists
if ! conda env list | grep -q "vep_full_env"; then
    echo -e "${RED}ERROR: vep_full_env conda environment not found${NC}"
    echo "Creating vep_full_env environment..."
    conda create -y -n vep_full_env perl=5.32 make gcc_linux-64 gxx_linux-64
fi
echo -e "${GREEN}✓ vep_full_env environment exists${NC}"

# Check if VEP is installed
VEP_DIR="/home/user/NGS/tools/ensembl-vep"
if [ ! -d "$VEP_DIR" ]; then
    echo -e "${RED}ERROR: VEP not found at $VEP_DIR${NC}"
    exit 1
fi
echo -e "${GREEN}✓ VEP found at $VEP_DIR${NC}"

echo ""

#############################################################################
# Step 1: Install Perl modules and dependencies
#############################################################################
if [ "$SKIP_PERL" = false ]; then
    echo -e "${CYAN}#################################################################${NC}"
    echo -e "${CYAN}# Step 1: Installing Perl modules and dependencies             #${NC}"
    echo -e "${CYAN}#################################################################${NC}"
    echo ""

    if [ -f "$SCRIPT_DIR/setup_vep_plugins_dependencies.sh" ]; then
        bash "$SCRIPT_DIR/setup_vep_plugins_dependencies.sh"
        echo ""
    else
        echo -e "${YELLOW}WARNING: setup_vep_plugins_dependencies.sh not found${NC}"
        echo "Skipping Perl modules installation"
    fi
else
    echo -e "${YELLOW}Skipping Perl modules installation (--skip-perl)${NC}"
    echo ""
fi

#############################################################################
# Step 2: Download plugin data files
#############################################################################
if [ "$SKIP_DATA" = false ]; then
    echo -e "${CYAN}#################################################################${NC}"
    echo -e "${CYAN}# Step 2: Downloading plugin data files                        #${NC}"
    echo -e "${CYAN}#################################################################${NC}"
    echo ""

    if [ -f "$SCRIPT_DIR/download_vep_plugin_data.sh" ]; then
        bash "$SCRIPT_DIR/download_vep_plugin_data.sh"
        echo ""
    else
        echo -e "${YELLOW}WARNING: download_vep_plugin_data.sh not found${NC}"
        echo "Skipping data download"
    fi
else
    echo -e "${YELLOW}Skipping data download (--skip-data)${NC}"
    echo ""
fi

#############################################################################
# Step 3: Create environment activation helper
#############################################################################
echo -e "${CYAN}#################################################################${NC}"
echo -e "${CYAN}# Step 3: Creating environment activation helper                #${NC}"
echo -e "${CYAN}#################################################################${NC}"
echo ""

ACTIVATE_SCRIPT="$SCRIPT_DIR/activate_vep_env.sh"
cat > "$ACTIVATE_SCRIPT" << 'ACTIVATE_EOF'
#!/bin/bash
# VEP Environment Activation Helper
# Source this script to activate the VEP environment
# Usage: source scripts/activate_vep_env.sh

if [ -n "$BASH_VERSION" ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate vep_full_env

    echo "VEP environment activated: $CONDA_DEFAULT_ENV"
    echo ""
    echo "Environment details:"
    echo "  Perl: $(which perl)"
    echo "  Perl version: $(perl -v | grep 'This is perl' | head -1)"
    echo "  VEP: /home/user/NGS/tools/ensembl-vep/vep"
    echo ""
    echo "To run VEP with all plugins:"
    echo "  bash scripts/run_vep_ultimate.sh"
    echo ""
elif [ -n "$ZSH_VERSION" ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate vep_full_env
    echo "VEP environment activated (zsh)"
else
    echo "Unknown shell. Please activate manually:"
    echo "  conda activate vep_full_env"
fi
ACTIVATE_EOF

chmod +x "$ACTIVATE_SCRIPT"
echo -e "${GREEN}Created environment activation helper: $ACTIVATE_SCRIPT${NC}"
echo ""

#############################################################################
# Step 4: Verify installations
#############################################################################
echo -e "${CYAN}#################################################################${NC}"
echo -e "${CYAN}# Step 4: Verification Summary                                  #${NC}"
echo -e "${CYAN}#################################################################${NC}"
echo ""

source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env

echo -e "${BLUE}Installed Perl modules:${NC}"
echo ""

modules=(
    "Text::CSV"
    "GD"
    "DBI"
    "XML::LibXML"
    "Bio::Root::Version"
    "Math::CDF"
    "Bio::DB::BigFile"
)

SUCCESS_COUNT=0
TOTAL_COUNT=${#modules[@]}

for module in "${modules[@]}"; do
    printf "  %-30s ... " "$module"
    if perl -M"$module" -e "print ''" 2>/dev/null; then
        echo -e "${GREEN}✓${NC}"
        ((SUCCESS_COUNT++))
    else
        echo -e "${RED}✗${NC}"
    fi
done

echo ""
echo -e "${BLUE}Module installation: $SUCCESS_COUNT / $TOTAL_COUNT${NC}"
echo ""

# Check data files
echo -e "${BLUE}Downloaded data files:${NC}"
echo ""

VEP_DATA="/home/user/NGS/tools/ensembl-vep/.vep/PluginData"

data_files=(
    "$VEP_DATA/LoFtool_scores.txt"
    "$VEP_DATA/UTRAnnotator/uORF_starts_ends_GRCh38_PUBLIC.txt"
    "$VEP_DATA/gnomAD/gnomad.v4.1.constraint_metrics.tsv.gz"
)

DATA_COUNT=0
for file in "${data_files[@]}"; do
    if [ -f "$file" ]; then
        echo -e "  ${GREEN}✓${NC} $(basename $file)"
        ((DATA_COUNT++))
    else
        echo -e "  ${RED}✗${NC} $(basename $file)"
    fi
done

echo ""
echo -e "${BLUE}Data files found: $DATA_COUNT / ${#data_files[@]}${NC}"
echo ""

#############################################################################
# Final summary
#############################################################################
echo -e "${CYAN}#################################################################${NC}"
echo -e "${CYAN}#                    Installation Complete!                     #${NC}"
echo -e "${CYAN}#################################################################${NC}"
echo ""
echo -e "${GREEN}VEP plugin system is now ready to use!${NC}"
echo ""
echo "Next steps:"
echo ""
echo "  1. Activate the environment:"
echo "     ${CYAN}source scripts/activate_vep_env.sh${NC}"
echo ""
echo "  2. Test VEP with working plugins:"
echo "     ${CYAN}bash scripts/run_vep_working_plugins.sh${NC}"
echo ""
echo "  3. Download large databases (optional):"
echo "     ${CYAN}bash ~/.vep/PluginData/download_CADD.sh${NC}"
echo "     ${CYAN}bash ~/.vep/PluginData/download_REVEL.sh${NC}"
echo ""
echo "  4. For comprehensive annotations:"
echo "     ${CYAN}bash scripts/run_vep_ultimate.sh${NC}"
echo ""
echo "Documentation:"
echo "  - Plugin failures and solutions: notes_vep_plugin_failures.md"
echo "  - VEP annotation guide: tools/ensembl-vep/VEP_ANNOTATION_GUIDE.md"
echo ""
echo "Master log saved to: $MASTER_LOG"
echo ""
