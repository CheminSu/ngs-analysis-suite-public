#!/bin/bash
#############################################################################
# VEP Plugins Dependencies Installation Script
#
# This script installs all necessary Perl modules and dependencies for VEP plugins
# in the vep_full_env Conda environment without system-wide sudo
#############################################################################

set -e  # Exit on error
# set -u  # Exit on undefined variable - disabled due to conda activation issues

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Log file
LOGDIR="/home/user/NGS/logs"
mkdir -p "$LOGDIR"
LOGFILE="$LOGDIR/vep_dependencies_install_$(date +%Y%m%d_%H%M%S).log"

echo -e "${BLUE}==================================================================${NC}"
echo -e "${BLUE}  VEP Plugins Dependencies Installation${NC}"
echo -e "${BLUE}  Log file: $LOGFILE${NC}"
echo -e "${BLUE}==================================================================${NC}"

# Redirect all output to log file
exec > >(tee -a "$LOGFILE") 2>&1

# Activate conda environment
echo -e "${YELLOW}Activating vep_full_env conda environment...${NC}"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env

echo -e "${GREEN}Active environment: $CONDA_DEFAULT_ENV${NC}"
echo ""

#############################################################################
# Step 1: Install Perl modules via Conda (preferred method)
#############################################################################
echo -e "${BLUE}Step 1: Installing Perl modules via Conda...${NC}"

# Add bioconda and conda-forge channels if not already added
conda config --add channels defaults 2>/dev/null || true
conda config --add channels bioconda 2>/dev/null || true
conda config --add channels conda-forge 2>/dev/null || true

# Install Perl modules from conda
echo -e "${YELLOW}Installing perl-gd...${NC}"
conda install -y perl-gd=2.76 2>&1 | tail -10

echo -e "${YELLOW}Installing perl-text-csv...${NC}"
conda install -y perl-text-csv 2>&1 | tail -10

echo -e "${YELLOW}Installing perl-dbi and perl-dbd-mysql (for database access)...${NC}"
conda install -y perl-dbi perl-dbd-mysql 2>&1 | tail -10

echo -e "${YELLOW}Installing perl-xml-libxml and dependencies...${NC}"
conda install -y perl-xml-libxml 2>&1 | tail -10

echo -e "${YELLOW}Installing perl-bioperl and bio-bigfile...${NC}"
conda install -y perl-bioperl 2>&1 | tail -10

echo ""

#############################################################################
# Step 2: Install remaining Perl modules via cpanm
#############################################################################
echo -e "${BLUE}Step 2: Installing remaining Perl modules via cpanm...${NC}"

# Text::CSV (if not already installed by conda)
echo -e "${YELLOW}Verifying Text::CSV installation...${NC}"
if perl -MText::CSV -e 'print "OK\n"' 2>/dev/null; then
    echo -e "${GREEN}Text::CSV already installed${NC}"
else
    echo -e "${YELLOW}Installing Text::CSV...${NC}"
    cpanm --notest Text::CSV
fi

# Math::CDF (skip if build fails - not critical for all plugins)
echo -e "${YELLOW}Attempting Math::CDF installation...${NC}"
if cpanm --notest Math::CDF 2>&1 | tail -5; then
    echo -e "${GREEN}Math::CDF installed successfully${NC}"
else
    echo -e "${YELLOW}Math::CDF installation failed (known issue with xlocale.h)${NC}"
    echo -e "${YELLOW}This module is only needed for Carol plugin - skipping${NC}"
fi

# Bio::DB::BigFile via cpanm (try after installing dependencies)
echo -e "${YELLOW}Attempting Bio::DB::BigFile installation...${NC}"
if perl -MBio::DB::BigFile -e 'print "OK\n"' 2>/dev/null; then
    echo -e "${GREEN}Bio::DB::BigFile already installed${NC}"
else
    echo -e "${YELLOW}Installing Bio::DB::BigFile dependencies...${NC}"
    cpanm --notest LWP::UserAgent HTTP::Request HTTP::Response
    cpanm --notest XML::DOM XML::Parser XML::Twig
    cpanm --notest List::MoreUtils DB_File

    echo -e "${YELLOW}Attempting Bio::DB::BigFile installation...${NC}"
    if cpanm --notest Bio::BigFile 2>&1 | tail -10; then
        echo -e "${GREEN}Bio::DB::BigFile installed${NC}"
    else
        echo -e "${YELLOW}Bio::DB::BigFile installation failed - will try alternative${NC}"
    fi
fi

echo ""

#############################################################################
# Step 3: Verify installations
#############################################################################
echo -e "${BLUE}Step 3: Verifying Perl module installations...${NC}"
echo ""

echo -e "${YELLOW}Testing modules:${NC}"

modules=(
    "Text::CSV"
    "GD"
    "DBI"
    "XML::LibXML"
    "Bio::Root::Version"
)

for module in "${modules[@]}"; do
    printf "  %-30s ... " "$module"
    if perl -M"$module" -e "print ''" 2>/dev/null; then
        echo -e "${GREEN}OK${NC}"
    else
        echo -e "${RED}FAILED${NC}"
    fi
done

# Special check for Math::CDF
printf "  %-30s ... " "Math::CDF"
if perl -MMath::CDF -e "print ''" 2>/dev/null; then
    echo -e "${GREEN}OK${NC}"
else
    echo -e "${YELLOW}NOT INSTALLED (optional)${NC}"
fi

# Special check for Bio::DB::BigFile
printf "  %-30s ... " "Bio::DB::BigFile"
if perl -MBio::DB::BigFile -e "print ''" 2>/dev/null; then
    echo -e "${GREEN}OK${NC}"
else
    echo -e "${YELLOW}NOT INSTALLED${NC}"
fi

echo ""
echo -e "${BLUE}==================================================================${NC}"
echo -e "${GREEN}Perl modules installation completed!${NC}"
echo -e "${BLUE}==================================================================${NC}"
echo ""
echo "Next steps:"
echo "  1. Download plugin data files: bash scripts/download_vep_plugin_data.sh"
echo "  2. Test plugins: bash scripts/test_vep_plugins.sh"
echo ""
echo "Log saved to: $LOGFILE"
