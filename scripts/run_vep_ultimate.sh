#!/bin/bash
#############################################################################
# VEP Ultimate Annotation Script
#
# Runs VEP with ALL available plugins and data files
# This script uses all installed plugins and databases for comprehensive
# variant annotation
#
# Usage: bash scripts/run_vep_ultimate.sh <input.vcf> <output_prefix>
#############################################################################

set -e

# Color codes
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
NC='\033[0m'

#############################################################################
# Check arguments
#############################################################################
if [ $# -lt 2 ]; then
    echo -e "${RED}Error: Insufficient arguments${NC}"
    echo ""
    echo "Usage: $0 <input.vcf> <output_prefix>"
    echo ""
    echo "Example:"
    echo "  $0 sample.vcf results/sample_annotated"
    echo ""
    echo "This will create:"
    echo "  results/sample_annotated.txt (main output)"
    echo "  results/sample_annotated.html (summary)"
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"
OUTPUT_FILE="${OUTPUT_PREFIX}.txt"
OUTPUT_HTML="${OUTPUT_PREFIX}_summary.html"

# Create output directory
OUTPUT_DIR=$(dirname "$OUTPUT_PREFIX")
mkdir -p "$OUTPUT_DIR"

# Log file
LOGDIR="/home/user/NGS/logs"
mkdir -p "$LOGDIR"
LOGFILE="$LOGDIR/vep_ultimate_$(date +%Y%m%d_%H%M%S).log"

echo -e "${CYAN}#################################################################${NC}"
echo -e "${CYAN}#                VEP Ultimate Annotation                        #${NC}"
echo -e "${CYAN}#################################################################${NC}"
echo ""
echo -e "${BLUE}Input VCF: $INPUT_VCF${NC}"
echo -e "${BLUE}Output: $OUTPUT_FILE${NC}"
echo -e "${BLUE}Log: $LOGFILE${NC}"
echo ""

exec > >(tee -a "$LOGFILE") 2>&1

#############################################################################
# Note: Using system Perl due to Bio::DB::HTS compatibility
#############################################################################
echo -e "${YELLOW}Using system Perl for VEP...${NC}"
# source ~/miniconda3/etc/profile.d/conda.sh
# conda activate vep_full_env || true
echo "Perl: $(which perl)"
echo "Version: $(perl --version | grep 'This is perl')"
echo ""

#############################################################################
# VEP paths and data
#############################################################################
VEP_SCRIPT="/home/user/NGS/tools/ensembl-vep/vep"
VEP_CACHE="$HOME/.vep"
REFERENCE="/home/user/NGS/reference.fa"

# Data files
ALPHAMISSENSE="$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz"
DBNSFP="/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a/dbNSFP5.1a_variant.chr1.gz"
SPLICEAI_SNV="/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="/home/user/NGS/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
LOFTOOL="$HOME/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt"
GNOMAD_CONSTRAINT="$HOME/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv"
MAXENTSCAN="$HOME/.vep/MaxEntScan"

#############################################################################
# Build plugin arguments
#############################################################################
echo -e "${YELLOW}Building plugin configuration...${NC}"
echo ""

PLUGINS=""

# Plugins with no data files required (always available)
PLUGINS="$PLUGINS --plugin Blosum62"
PLUGINS="$PLUGINS --plugin CSN"
PLUGINS="$PLUGINS --plugin SingleLetterAA"
PLUGINS="$PLUGINS --plugin TSSDistance"
PLUGINS="$PLUGINS --plugin NMD"
PLUGINS="$PLUGINS --plugin HGVSIntronOffset"
PLUGINS="$PLUGINS --plugin HGVSReferenceBase"
PLUGINS="$PLUGINS --plugin Downstream"
PLUGINS="$PLUGINS --plugin SpliceRegion"
PLUGINS="$PLUGINS --plugin NearestExonJB"

# Plugins with data files
if [ -f "$ALPHAMISSENSE" ]; then
    echo -e "${GREEN}✓ AlphaMissense${NC}"
    PLUGINS="$PLUGINS --plugin AlphaMissense,file=$ALPHAMISSENSE"
else
    echo -e "${YELLOW}✗ AlphaMissense (data not found)${NC}"
fi

if [ -d "$(dirname $DBNSFP)" ]; then
    echo -e "${GREEN}✓ dbNSFP${NC}"
    PLUGINS="$PLUGINS --plugin dbNSFP,$(dirname $DBNSFP)/dbNSFP5.1a_variant.chr%s.gz,SIFT_score,SIFT_pred,Polyphen2_HDIV_score,Polyphen2_HDIV_pred,Polyphen2_HVAR_score,Polyphen2_HVAR_pred,MutationTaster_score,MutationTaster_pred,MutationAssessor_score,MutationAssessor_pred,FATHMM_score,FATHMM_pred,PROVEAN_score,PROVEAN_pred,CADD_phred,REVEL_score,MetaSVM_score,MetaSVM_pred,MetaLR_score,MetaLR_pred,GERP++_RS,phyloP100way_vertebrate,phastCons100way_vertebrate,clinvar_clnsig"
else
    echo -e "${YELLOW}✗ dbNSFP (data not found)${NC}"
fi

if [ -f "$SPLICEAI_SNV" ] && [ -f "$SPLICEAI_INDEL" ]; then
    echo -e "${GREEN}✓ SpliceAI${NC}"
    PLUGINS="$PLUGINS --plugin SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL"
else
    echo -e "${YELLOW}✗ SpliceAI (data not found)${NC}"
fi

if [ -f "$LOFTOOL" ]; then
    echo -e "${GREEN}✓ LoFtool${NC}"
    PLUGINS="$PLUGINS --plugin LoFtool,$LOFTOOL"
else
    echo -e "${YELLOW}✗ LoFtool (data not found)${NC}"
fi

if [ -f "$GNOMAD_CONSTRAINT" ]; then
    echo -e "${GREEN}✓ pLI / LOEUF (gnomAD constraint)${NC}"
    PLUGINS="$PLUGINS --plugin pLI,file=$GNOMAD_CONSTRAINT"
    PLUGINS="$PLUGINS --plugin LOEUF,file=$GNOMAD_CONSTRAINT"
else
    echo -e "${YELLOW}✗ pLI / LOEUF (data not found)${NC}"
fi

if [ -d "$MAXENTSCAN" ] && [ -f "$MAXENTSCAN/score3.pl" ]; then
    echo -e "${GREEN}✓ MaxEntScan${NC}"
    PLUGINS="$PLUGINS --plugin MaxEntScan,$MAXENTSCAN"
else
    echo -e "${YELLOW}✗ MaxEntScan (data not found)${NC}"
fi

echo ""

#############################################################################
# Run VEP
#############################################################################
echo -e "${CYAN}==================================================================${NC}"
echo -e "${CYAN} Running VEP with comprehensive annotations...${NC}"
echo -e "${CYAN}==================================================================${NC}"
echo ""

START_TIME=$(date +%s)

/usr/bin/perl "$VEP_SCRIPT" \
    -i "$INPUT_VCF" \
    -o "$OUTPUT_FILE" \
    --offline \
    --cache \
    --dir_cache "$VEP_CACHE" \
    --fasta "$REFERENCE" \
    --assembly GRCh38 \
    --format vcf \
    --tab \
    --force_overwrite \
    --no_stats \
    --everything \
    --pick \
    --pick_order canonical,biotype,rank,ccds,length \
    --flag_pick \
    --transcript_version \
    --hgvs \
    --hgvsg \
    --protein \
    --symbol \
    --ccds \
    --uniprot \
    --tsl \
    --canonical \
    --biotype \
    --domains \
    --numbers \
    --total_length \
    --af \
    --af_1kg \
    --max_af \
    --pubmed \
    --var_synonyms \
    --regulatory \
    $PLUGINS

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo ""
echo -e "${CYAN}==================================================================${NC}"
echo -e "${GREEN} VEP annotation completed successfully!${NC}"
echo -e "${CYAN}==================================================================${NC}"
echo ""
echo "Elapsed time: ${ELAPSED} seconds ($((ELAPSED/60)) minutes)"
echo ""
echo "Output files:"
echo "  - Main output: $OUTPUT_FILE"
echo "  - Log file: $LOGFILE"
echo ""

#############################################################################
# Generate summary statistics
#############################################################################
echo -e "${YELLOW}Generating summary statistics...${NC}"
echo ""

if [ -f "$OUTPUT_FILE" ]; then
    TOTAL_VARIANTS=$(grep -v "^#" "$OUTPUT_FILE" | wc -l)
    echo "Total annotated variants: $TOTAL_VARIANTS"

    # Count variants by consequence
    echo ""
    echo "Top consequences:"
    grep -v "^#" "$OUTPUT_FILE" | cut -f7 | sort | uniq -c | sort -rn | head -10

    # Create simple HTML summary
    cat > "$OUTPUT_HTML" << EOF
<!DOCTYPE html>
<html>
<head>
    <title>VEP Ultimate Annotation Summary</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 20px; }
        h1 { color: #2c3e50; }
        .info { background: #ecf0f1; padding: 10px; border-radius: 5px; }
        .stats { margin: 20px 0; }
        table { border-collapse: collapse; width: 100%; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #3498db; color: white; }
        .success { color: #27ae60; }
    </style>
</head>
<body>
    <h1>VEP Ultimate Annotation Summary</h1>
    <div class="info">
        <p><strong>Input:</strong> $INPUT_VCF</p>
        <p><strong>Output:</strong> $OUTPUT_FILE</p>
        <p><strong>Date:</strong> $(date)</p>
        <p><strong>Processing time:</strong> ${ELAPSED} seconds</p>
    </div>
    <div class="stats">
        <h2>Statistics</h2>
        <p class="success"><strong>Total variants annotated:</strong> $TOTAL_VARIANTS</p>
    </div>
    <div>
        <h2>Plugins Used</h2>
        <ul>
            <li>AlphaMissense - AI pathogenicity prediction</li>
            <li>dbNSFP - Comprehensive pathogenicity scores</li>
            <li>SpliceAI - Splicing predictions</li>
            <li>LoFtool - Loss-of-function intolerance</li>
            <li>pLI/LOEUF - Gene constraint metrics</li>
            <li>MaxEntScan - Splice site strength</li>
            <li>Blosum62 - Amino acid substitution score</li>
            <li>And many more...</li>
        </ul>
    </div>
</body>
</html>
EOF
    echo ""
    echo "HTML summary created: $OUTPUT_HTML"
fi

echo ""
echo -e "${GREEN}All done!${NC}"
echo ""
