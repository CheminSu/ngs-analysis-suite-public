#!/bin/bash
############################################################################
# VEP Plugins Test Script
#
# Tests all installed VEP plugins with available data files
# Generates a detailed report of working and failing plugins
#############################################################################

set -e

# Color codes
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
NC='\033[0m'

# Directories
VEP_DIR="/home/user/NGS/tools/ensembl-vep"
VEP_DATA="$VEP_DIR/.vep"
PLUGINS_DIR="$VEP_DATA/Plugins"
DATA_DIR="$VEP_DATA/PluginData"
LOGDIR="/home/user/NGS/logs"
RESULTS_DIR="/home/user/NGS/results"

mkdir -p "$LOGDIR"
mkdir -p "$RESULTS_DIR"

# Log file
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOGFILE="$LOGDIR/vep_plugin_test_${TIMESTAMP}.log"
REPORT_FILE="$RESULTS_DIR/vep_plugin_test_report_${TIMESTAMP}.md"

echo -e "${CYAN}#################################################################${NC}"
echo -e "${CYAN}#                VEP Plugins Test Suite                         #${NC}"
echo -e "${CYAN}#################################################################${NC}"
echo ""
echo -e "${BLUE}Log file: $LOGFILE${NC}"
echo -e "${BLUE}Report file: $REPORT_FILE${NC}"
echo ""

exec > >(tee -a "$LOGFILE") 2>&1

# Activate conda environment
echo -e "${YELLOW}Activating vep_full_env...${NC}"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env || true
echo ""

#############################################################################
# Create test VCF if not exists
#############################################################################
TEST_VCF="$RESULTS_DIR/test_variant.vcf"

if [ ! -f "$TEST_VCF" ]; then
    echo -e "${YELLOW}Creating test VCF file...${NC}"
    cat > "$TEST_VCF" << 'VCF_EOF'
##fileformat=VCFv4.2
##contig=<ID=1,length=248956422>
##contig=<ID=7,length=159345973>
##contig=<ID=17,length=83257441>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	69134	.	A	G	.	.	.
7	140753336	.	A	T	.	.	.
17	43044295	.	G	A	.	.	.
VCF_EOF
    echo -e "${GREEN}Test VCF created: $TEST_VCF${NC}"
fi

#############################################################################
# Test Perl modules
#############################################################################
echo -e "${CYAN}==================================================================${NC}"
echo -e "${CYAN} Testing Perl Modules${NC}"
echo -e "${CYAN}==================================================================${NC}"
echo ""

# Start report
cat > "$REPORT_FILE" << 'REPORT_HEADER'
# VEP Plugins Test Report

## Test Environment

- Date:
- VEP Version:
- Perl Version:
- Conda Environment: vep_full_env

## Perl Modules Status

REPORT_HEADER

echo "- Date: $(date)" >> "$REPORT_FILE"
echo "- VEP Version: $(perl $VEP_DIR/vep --help 2>&1 | grep -m1 'ensembl-vep' || echo 'Unknown')" >> "$REPORT_FILE"
echo "- Perl Version: $(perl -v | grep 'This is perl' | head -1)" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"

modules=(
    "Text::CSV"
    "GD"
    "DBI"
    "XML::LibXML"
    "Bio::Root::Version"
    "Math::CDF"
    "Bio::DB::BigFile"
)

echo "| Module | Status |" >> "$REPORT_FILE"
echo "|--------|--------|" >> "$REPORT_FILE"

for module in "${modules[@]}"; do
    printf "Testing %-30s ... " "$module"
    if perl -M"$module" -e "print ''" 2>/dev/null; then
        echo -e "${GREEN}✓${NC}"
        echo "| $module | ✓ Installed |" >> "$REPORT_FILE"
    else
        echo -e "${RED}✗${NC}"
        echo "| $module | ✗ Not installed |" >> "$REPORT_FILE"
    fi
done

echo "" >> "$REPORT_FILE"

#############################################################################
# Test Data Files
#############################################################################
echo ""
echo -e "${CYAN}==================================================================${NC}"
echo -e "${CYAN} Testing Data Files${NC}"
echo -e "${CYAN}==================================================================${NC}"
echo ""

echo "## Data Files Status" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"
echo "| Data File | Size | Status |" >> "$REPORT_FILE"
echo "|-----------|------|--------|" >> "$REPORT_FILE"

data_files=(
    "$DATA_DIR/LoFtool_scores.txt:LoFtool"
    "$DATA_DIR/UTRAnnotator/uORF_starts_ends_GRCh38_PUBLIC.txt:UTRAnnotator"
    "$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv.gz:gnomAD_pLI/LOEUF"
    "$VEP_DATA/Plugins/MaxEntScan/fordownload/score3.pl:MaxEntScan_score3"
    "$VEP_DATA/Plugins/MaxEntScan/fordownload/score5.pl:MaxEntScan_score5"
    "$VEP_DATA/AlphaMissense_hg38.tsv.gz:AlphaMissense"
    "$VEP_DATA/dbNSFP/dbNSFP4.8a_grch38.gz:dbNSFP"
    "$VEP_DATA/SpliceAI/spliceai_scores.masked.snv.hg38.vcf.gz:SpliceAI"
)

for entry in "${data_files[@]}"; do
    IFS=':' read -r filepath name <<< "$entry"
    printf "Checking %-40s ... " "$name"

    if [ -f "$filepath" ]; then
        size=$(du -h "$filepath" | cut -f1)
        echo -e "${GREEN}✓${NC} ($size)"
        echo "| $name | $size | ✓ Found |" >> "$REPORT_FILE"
    else
        echo -e "${RED}✗ Not found${NC}"
        echo "| $name | - | ✗ Missing |" >> "$REPORT_FILE"
    fi
done

echo "" >> "$REPORT_FILE"

#############################################################################
# Test VEP with individual plugins
#############################################################################
echo ""
echo -e "${CYAN}==================================================================${NC}"
echo -e "${CYAN} Testing Individual Plugins${NC}"
echo -e "${CYAN}==================================================================${NC}"
echo ""

echo "## Plugin Functionality Tests" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"
echo "| Plugin | Status | Notes |" >> "$REPORT_FILE"
echo "|--------|--------|-------|" >> "$REPORT_FILE"

# Define plugins to test with their requirements
declare -A PLUGINS=(
    ["Blosum62"]="--plugin Blosum62"
    ["TSSDistance"]="--plugin TSSDistance"
    ["CSN"]="--plugin CSN"
    ["SingleLetterAA"]="--plugin SingleLetterAA"
    ["HGVSIntronOffset"]="--plugin HGVSIntronOffset"
    ["NMD"]="--plugin NMD"
)

# Add plugins with data files if they exist
if [ -f "$DATA_DIR/LoFtool_scores.txt" ]; then
    PLUGINS["LoFtool"]="--plugin LoFtool,$DATA_DIR/LoFtool_scores.txt"
fi

if [ -f "$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv.gz" ]; then
    PLUGINS["pLI"]="--plugin pLI,$DATA_DIR/gnomAD/gnomad.v4.1.constraint_metrics.tsv.gz"
fi

# Test each plugin
for plugin_name in "${!PLUGINS[@]}"; do
    plugin_args="${PLUGINS[$plugin_name]}"

    printf "Testing %-30s ... " "$plugin_name"

    TEST_OUTPUT="$RESULTS_DIR/test_${plugin_name}_${TIMESTAMP}.txt"

    if perl $VEP_DIR/vep \
        -i "$TEST_VCF" \
        --offline \
        --cache \
        --dir_cache "$VEP_DATA" \
        --fasta /home/user/NGS/reference.fa \
        --assembly GRCh38 \
        --format vcf \
        --force_overwrite \
        $plugin_args \
        -o "$TEST_OUTPUT" 2>&1 | grep -q "Finished"; then

        echo -e "${GREEN}✓${NC}"
        echo "| $plugin_name | ✓ Working | - |" >> "$REPORT_FILE"
    else
        ERROR_MSG=$(perl $VEP_DIR/vep -i "$TEST_VCF" --offline --cache --dir_cache "$VEP_DATA" --fasta /home/user/NGS/reference.fa $plugin_args -o /dev/null 2>&1 | tail -3 | tr '\n' ' ')
        echo -e "${RED}✗${NC}"
        echo "| $plugin_name | ✗ Failed | ${ERROR_MSG:0:50}... |" >> "$REPORT_FILE"
    fi

    # Clean up test output
    rm -f "$TEST_OUTPUT" "${TEST_OUTPUT}_summary.html"
done

echo "" >> "$REPORT_FILE"

#############################################################################
# Summary
#############################################################################
echo ""
echo -e "${CYAN}==================================================================${NC}"
echo -e "${CYAN} Test Summary${NC}"
echo -e "${CYAN}==================================================================${NC}"
echo ""

echo "## Summary" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"
echo "### Working Plugins" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"

# Count working plugins
WORKING_COUNT=$(grep "✓ Working" "$REPORT_FILE" | wc -l)
TOTAL_COUNT=$(grep -E "✓ Working|✗ Failed" "$REPORT_FILE" | wc -l)

echo -e "${GREEN}Working plugins: $WORKING_COUNT / $TOTAL_COUNT${NC}"
echo ""
echo "- Total plugins tested: $TOTAL_COUNT" >> "$REPORT_FILE"
echo "- Working plugins: $WORKING_COUNT" >> "$REPORT_FILE"
echo "- Failed plugins: $((TOTAL_COUNT - WORKING_COUNT))" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"

echo "### Next Steps" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"
echo "1. Download additional large databases:" >> "$REPORT_FILE"
echo "   - CADD (~80GB): \`bash $DATA_DIR/download_CADD.sh\`" >> "$REPORT_FILE"
echo "   - REVEL (~1GB): Manual download required" >> "$REPORT_FILE"
echo "   - dbscSNV (~1GB): Manual download required" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"
echo "2. Install missing Perl modules (if needed):" >> "$REPORT_FILE"
echo "   - Bio::DB::BigFile for Conservation plugin" >> "$REPORT_FILE"
echo "   - Math::CDF for Carol plugin (optional)" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"
echo "3. Run comprehensive VEP annotation:" >> "$REPORT_FILE"
echo "   - \`bash scripts/run_vep_ultimate.sh\`" >> "$REPORT_FILE"
echo "" >> "$REPORT_FILE"

echo -e "${BLUE}==================================================================${NC}"
echo -e "${GREEN}Testing complete!${NC}"
echo -e "${BLUE}==================================================================${NC}"
echo ""
echo "Report saved to: $REPORT_FILE"
echo "Log saved to: $LOGFILE"
echo ""
