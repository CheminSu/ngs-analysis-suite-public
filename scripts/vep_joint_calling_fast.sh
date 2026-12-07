#!/bin/bash
set -eo pipefail

# VEP Annotation for GLnexus Joint-Called VCFs - OPTIMIZED VERSION
# Uses --fork 20 for parallel processing (20x faster)

BASE_DIR="/home/user/NGS"
VEP_DIR="${BASE_DIR}/results/vep_analysis"
mkdir -p "${VEP_DIR}"

# Activate VEP conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_clean

echo "=== VEP Annotation for Joint-Called VCFs (OPTIMIZED) ==="
echo ""
echo "Environment: $CONDA_DEFAULT_ENV"
echo "Perl: $(which perl)"
echo "Parallelization: 20 forks"
echo ""

# VEP paths and data
VEP_SCRIPT="/home/user/NGS/tools/ensembl-vep/vep"
VEP_CACHE="$HOME/.vep"
REFERENCE="${BASE_DIR}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# Check if reference exists
if [ ! -f "${REFERENCE}" ]; then
    echo "ERROR: Reference genome not found: ${REFERENCE}"
    exit 1
fi

# Data files for plugins
ALPHAMISSENSE="$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz"
SPLICEAI_SNV="${BASE_DIR}/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${BASE_DIR}/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
LOFTOOL="$HOME/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt"
MAXENTSCAN="$HOME/.vep/MaxEntScan"
G2P_FILE="$HOME/.vep/G2P/G2P_all.csv"

# Build plugin arguments
echo "Building plugin configuration..."
PLUGINS=""

# Core plugins (no data files required)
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

# Data-based plugins
[ -f "$ALPHAMISSENSE" ] && PLUGINS="$PLUGINS --plugin AlphaMissense,file=$ALPHAMISSENSE" && echo "✓ AlphaMissense"
[ -f "$SPLICEAI_SNV" ] && [ -f "$SPLICEAI_INDEL" ] && PLUGINS="$PLUGINS --plugin SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL" && echo "✓ SpliceAI"
[ -f "$LOFTOOL" ] && PLUGINS="$PLUGINS --plugin LoFtool,$LOFTOOL" && echo "✓ LoFtool"
[ -d "$MAXENTSCAN" ] && PLUGINS="$PLUGINS --plugin MaxEntScan,$MAXENTSCAN" && echo "✓ MaxEntScan"
[ -f "$G2P_FILE" ] && PLUGINS="$PLUGINS --plugin G2P,file=$G2P_FILE" && echo "✓ G2P"

echo ""

# Function to run VEP on a VCF (OPTIMIZED)
run_vep() {
    local INPUT_VCF="$1"
    local OUTPUT_PREFIX="$2"
    local SAMPLE_NAME="$3"

    echo "=== Running VEP on ${SAMPLE_NAME} (PARALLELIZED) ==="
    echo "  Input: ${INPUT_VCF}"
    echo "  Output: ${OUTPUT_PREFIX}.vcf"

    START_TIME=$(date +%s)

    perl "$VEP_SCRIPT" \
        -i "$INPUT_VCF" \
        -o "${OUTPUT_PREFIX}.vcf" \
        --offline \
        --cache \
        --dir_cache "$VEP_CACHE" \
        --fasta "$REFERENCE" \
        --assembly GRCh38 \
        --format vcf \
        --vcf \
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
        --fork 20 \
        --buffer_size 10000 \
        $PLUGINS

    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))

    echo "  VEP completed for ${SAMPLE_NAME} in ${ELAPSED} seconds ($((ELAPSED/60)) minutes)"

    # Compress output
    if [ -f "${OUTPUT_PREFIX}.vcf" ]; then
        echo "  Compressing output..."
        bgzip -f "${OUTPUT_PREFIX}.vcf"
        tabix -p vcf "${OUTPUT_PREFIX}.vcf.gz"

        TOTAL_VARIANTS=$(bcftools view -H "${OUTPUT_PREFIX}.vcf.gz" | wc -l)
        echo "  Total annotated variants: ${TOTAL_VARIANTS}"
    fi

    echo ""
}

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=== Processing ${PEDIGREE} ==="

    INPUT_VCF="${BASE_DIR}/results/${PEDIGREE}/joint_calling/${PEDIGREE}_joint.vcf.gz"
    OUTPUT_DIR="${VEP_DIR}/${PEDIGREE}"
    mkdir -p "${OUTPUT_DIR}"

    if [ ! -f "${INPUT_VCF}" ]; then
        echo "WARNING: ${INPUT_VCF} not found, skipping ${PEDIGREE}"
        echo ""
        continue
    fi

    OUTPUT_PREFIX="${OUTPUT_DIR}/${PEDIGREE}_joint_vep"
    run_vep "${INPUT_VCF}" "${OUTPUT_PREFIX}" "${PEDIGREE}"
done

echo "=== VEP Annotation Summary ==="
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    VEP_VCF="${VEP_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep.vcf.gz"
    if [ -f "${VEP_VCF}" ]; then
        COUNT=$(bcftools view -H "${VEP_VCF}" | wc -l)
        SIZE=$(ls -lh "${VEP_VCF}" | awk '{print $5}')
        echo "${PEDIGREE}: ${COUNT} variants, ${SIZE}"
    fi
done

echo ""
echo "VEP annotation completed for all Pedigrees!"
