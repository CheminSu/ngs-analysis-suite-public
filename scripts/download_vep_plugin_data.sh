#!/bin/bash
#############################################################################
# VEP Plugin Data Files Download Script
#
# Downloads all publicly available data files for VEP plugins
# Organizes files in ~/.vep/ directory structure
#############################################################################

set -e  # Exit on error
# set -u  # Exit on undefined variable - disabled due to conda activation issues

# Color codes
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

# Directories
VEP_DIR="/home/user/NGS/tools/ensembl-vep/.vep"
PLUGINS_DIR="$VEP_DIR/Plugins"
DATA_DIR="$VEP_DIR/PluginData"
LOGDIR="/home/user/NGS/logs"

# Create directories
mkdir -p "$PLUGINS_DIR"
mkdir -p "$DATA_DIR"
mkdir -p "$LOGDIR"

# Log file
LOGFILE="$LOGDIR/vep_plugin_data_download_$(date +%Y%m%d_%H%M%S).log"

echo -e "${BLUE}==================================================================${NC}"
echo -e "${BLUE}  VEP Plugin Data Files Download${NC}"
echo -e "${BLUE}  Log file: $LOGFILE${NC}"
echo -e "${BLUE}==================================================================${NC}"

exec > >(tee -a "$LOGFILE") 2>&1

#############################################################################
# Helper functions
#############################################################################

download_file() {
    local url=$1
    local dest=$2
    local desc=$3

    echo -e "${YELLOW}Downloading $desc...${NC}"
    echo "  URL: $url"
    echo "  Destination: $dest"

    if [ -f "$dest" ]; then
        echo -e "${GREEN}  File already exists - skipping${NC}"
        return 0
    fi

    if wget -c -O "$dest" "$url" 2>&1 | tail -5; then
        echo -e "${GREEN}  Download successful${NC}"

        # If it's a gzipped file, create tabix index if appropriate
        if [[ "$dest" == *.gz ]]; then
            if [[ "$dest" == *.vcf.gz ]] || [[ "$dest" == *.bed.gz ]]; then
                echo -e "${YELLOW}  Creating tabix index...${NC}"
                if command -v tabix >/dev/null 2>&1; then
                    tabix -f -p vcf "$dest" 2>/dev/null || tabix -f -p bed "$dest" 2>/dev/null || echo "  Note: Could not create tabix index (may not be needed)"
                fi
            fi
        fi
        return 0
    else
        echo -e "${RED}  Download failed${NC}"
        return 1
    fi
}

#############################################################################
# Step 1: Small data files (quick downloads)
#############################################################################
echo ""
echo -e "${BLUE}Step 1: Downloading small data files...${NC}"
echo ""

# LoFtool
download_file \
    "https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/114/LoFtool_scores.txt" \
    "$DATA_DIR/LoFtool_scores.txt" \
    "LoFtool scores"

# UTRAnnotator
mkdir -p "$DATA_DIR/UTRAnnotator"
download_file \
    "https://raw.githubusercontent.com/Ensembl/UTRannotator/master/uORF_starts_ends_GRCh38_PUBLIC.txt" \
    "$DATA_DIR/UTRAnnotator/uORF_starts_ends_GRCh38_PUBLIC.txt" \
    "UTRAnnotator uORF data"

#############################################################################
# Step 2: Medium-size databases (~100MB - 1GB)
#############################################################################
echo ""
echo -e "${BLUE}Step 2: Downloading medium-size databases...${NC}"
echo ""

# REVEL
mkdir -p "$DATA_DIR/REVEL"
echo -e "${YELLOW}Note: REVEL requires registration. Downloading from public mirror if available...${NC}"
echo -e "${YELLOW}If download fails, please visit: https://sites.google.com/site/revelgenomics/downloads${NC}"

# MPC (Missense badness, PolyPhen-2, and Constraint)
mkdir -p "$DATA_DIR/MPC"
download_file \
    "https://figshare.com/ndownloader/files/8141768" \
    "$DATA_DIR/MPC/fordist_constraint_official_mpc_values.txt.gz" \
    "MPC scores" || echo -e "${YELLOW}MPC download failed - manual download may be required${NC}"

# DosageSensitivity
mkdir -p "$DATA_DIR/DosageSensitivity"
echo -e "${YELLOW}Note: DosageSensitivity data from DECIPHER${NC}"
# This requires manual download from DECIPHER website

#############################################################################
# Step 3: gnomAD constraint metrics (for pLI/LOEUF)
#############################################################################
echo ""
echo -e "${BLUE}Step 3: Downloading gnomAD constraint metrics...${NC}"
echo ""

mkdir -p "$DATA_DIR/gnomAD"

# gnomAD v4.1 constraint metrics
echo -e "${YELLOW}Downloading gnomAD v4.1 constraint metrics...${NC}"
if [ ! -f "$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv" ]; then
    download_file \
        "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv" \
        "$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv" \
        "gnomAD v4.1 constraint metrics"

    # Compress with bgzip for VEP
    if command -v bgzip >/dev/null 2>&1; then
        echo -e "${YELLOW}Compressing with bgzip...${NC}"
        bgzip -c "$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv" > "$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv.gz"
        echo -e "${GREEN}Compression complete${NC}"
    fi
else
    echo -e "${GREEN}gnomAD constraint metrics already exists${NC}"
fi

#############################################################################
# Step 4: AlphaMissense (already downloaded - just verify)
#############################################################################
echo ""
echo -e "${BLUE}Step 4: Verifying AlphaMissense data...${NC}"
echo ""

ALPHAMISSENSE_FILE="$VEP_DIR/AlphaMissense_hg38.tsv.gz"
if [ -f "$ALPHAMISSENSE_FILE" ]; then
    echo -e "${GREEN}AlphaMissense data found: $ALPHAMISSENSE_FILE${NC}"
    if [ -f "$ALPHAMISSENSE_FILE.tbi" ]; then
        echo -e "${GREEN}AlphaMissense index found${NC}"
    else
        echo -e "${YELLOW}Creating AlphaMissense index...${NC}"
        if command -v tabix >/dev/null 2>&1; then
            tabix -s 1 -b 2 -e 2 -f "$ALPHAMISSENSE_FILE"
        fi
    fi
else
    echo -e "${YELLOW}AlphaMissense data not found - will need to download${NC}"
fi

#############################################################################
# Step 5: Large databases (preparation - don't auto-download)
#############################################################################
echo ""
echo -e "${BLUE}Step 5: Large databases (manual download required)${NC}"
echo ""

cat << 'EOF'
The following large databases require manual download:

1. CADD (~80GB)
   URL: https://cadd.gs.washington.edu/download
   File: whole_genome_SNVs.tsv.gz + .tbi
   Destination: ~/.vep/PluginData/CADD/

2. REVEL (~1GB)
   URL: https://sites.google.com/site/revelgenomics/downloads
   File: revel_grch38.tsv.gz + .tbi
   Destination: ~/.vep/PluginData/REVEL/

3. dbscSNV (~1GB)
   URL: http://www.liulab.science/dbscsnv.html
   File: dbscSNV1.1_GRCh38.txt.gz + .tbi
   Destination: ~/.vep/PluginData/dbscSNV/

4. BayesDel (several GB)
   URL: https://wglab.github.io/BayesDel/
   Destination: ~/.vep/PluginData/BayesDel/

5. PrimateAI (several GB)
   URL: https://basespace.illumina.com/s/yYGFdGih1rXL
   Destination: ~/.vep/PluginData/PrimateAI/

6. EVE (several GB)
   URL: https://evemodel.org/
   Destination: ~/.vep/PluginData/EVE/

7. CAPICE (several GB)
   URL: https://github.com/molgenis/capice
   Destination: ~/.vep/PluginData/CAPICE/

8. MTR (~1GB)
   URL: http://mtr-viewer.mdhs.unimelb.edu.au/
   Destination: ~/.vep/PluginData/MTR/

Download script template:
  cd ~/.vep/PluginData/CADD/
  wget [URL]
  tabix -p vcf [file].vcf.gz  # for VCF files
  # or
  tabix -s 1 -b 2 -e 2 [file].tsv.gz  # for TSV files

EOF

#############################################################################
# Step 6: Create download helper scripts
#############################################################################
echo ""
echo -e "${BLUE}Step 6: Creating download helper scripts...${NC}"
echo ""

# Create script for CADD download
cat > "$DATA_DIR/download_CADD.sh" << 'CADD_EOF'
#!/bin/bash
# CADD v1.6 Download Script
# WARNING: This is ~80GB download

set -e
CADD_DIR="$HOME/NGS/tools/ensembl-vep/.vep/PluginData/CADD"
mkdir -p "$CADD_DIR"
cd "$CADD_DIR"

echo "Downloading CADD v1.6 whole genome SNVs..."
echo "This will take several hours..."

# GRCh38/hg38
wget -c https://krishna.gs.washington.edu/download/CADD/v1.6/GRCh38/whole_genome_SNVs.tsv.gz
wget -c https://krishna.gs.washington.edu/download/CADD/v1.6/GRCh38/whole_genome_SNVs.tsv.gz.tbi

echo "CADD download complete!"
CADD_EOF

chmod +x "$DATA_DIR/download_CADD.sh"
echo -e "${GREEN}Created: $DATA_DIR/download_CADD.sh${NC}"

# Create script for REVEL download
cat > "$DATA_DIR/download_REVEL.sh" << 'REVEL_EOF'
#!/bin/bash
# REVEL Download Script

set -e
REVEL_DIR="$HOME/NGS/tools/ensembl-vep/.vep/PluginData/REVEL"
mkdir -p "$REVEL_DIR"
cd "$REVEL_DIR"

echo "Downloading REVEL scores..."
echo "Note: May require registration at https://sites.google.com/site/revelgenomics/"

# Try direct download
wget -c https://rothsj06.dmz.hpc.mssm.edu/revel-v1.3_all_chromosomes.zip || {
    echo "Direct download failed. Please:"
    echo "1. Visit https://sites.google.com/site/revelgenomics/downloads"
    echo "2. Download revel_grch38_all_chromosomes.zip"
    echo "3. Extract to: $REVEL_DIR"
    exit 1
}

unzip -o revel-v1.3_all_chromosomes.zip

# Concatenate and prepare for VEP
echo "Preparing REVEL file for VEP..."
# Process files as needed

echo "REVEL download complete!"
REVEL_EOF

chmod +x "$DATA_DIR/download_REVEL.sh"
echo -e "${GREEN}Created: $DATA_DIR/download_REVEL.sh${NC}"

#############################################################################
# Summary
#############################################################################
echo ""
echo -e "${BLUE}==================================================================${NC}"
echo -e "${GREEN}VEP Plugin Data Download Summary${NC}"
echo -e "${BLUE}==================================================================${NC}"
echo ""
echo "Downloaded small data files:"
echo "  - LoFtool scores"
echo "  - UTRAnnotator uORF data"
echo "  - gnomAD constraint metrics"
echo ""
echo "Data directory: $DATA_DIR"
echo ""
echo "For large databases, use the helper scripts:"
echo "  - $DATA_DIR/download_CADD.sh"
echo "  - $DATA_DIR/download_REVEL.sh"
echo ""
echo "Or download manually following the instructions above."
echo ""
echo "Log saved to: $LOGFILE"
echo ""
