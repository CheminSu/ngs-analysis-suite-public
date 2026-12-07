#!/bin/bash
set -eo pipefail

# VEP Full Annotation (Based on working 20251107 configuration)
# This script uses the exact configuration that successfully generated G2P annotations

BASE_DIR="/home/user/NGS"
VEP_DIR="${BASE_DIR}/results/vep_analysis_full"
mkdir -p "${VEP_DIR}"

# Activate vep_full_env conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env

echo "=========================================="
echo "VEP Full Annotation (Working Configuration)"
echo "=========================================="
echo ""
echo "Environment: $CONDA_DEFAULT_ENV"
echo "Perl: $(which perl)"
echo "Perl Version: $(perl --version | grep 'This is perl')"
echo "Date: $(date)"
echo ""

# VEP paths and data
VEP_SCRIPT="/home/user/NGS/tools/ensembl-vep/vep"
VEP_CACHE="$HOME/.vep"
REFERENCE="${BASE_DIR}/reference.fa"

# Plugin data files
ALPHAMISSENSE="$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz"
SPLICEAI_SNV="${BASE_DIR}/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${BASE_DIR}/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
MAXENTSCAN="$HOME/.vep/MaxEntScan"
G2P_FILE="$HOME/.vep/G2P/G2P_all.csv"
DBNSFP="/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a_grch38.gz"

# Check critical files
echo "=== Checking Data Files ==="
[ -f "$ALPHAMISSENSE" ] && echo "✓ AlphaMissense: $(ls -lh $ALPHAMISSENSE | awk '{print $5}')" || echo "❌ AlphaMissense MISSING"
[ -f "$G2P_FILE" ] && echo "✓ G2P: $(ls -lh $G2P_FILE | awk '{print $5}')" || echo "❌ G2P MISSING"
[ -f "$DBNSFP" ] && echo "✓ dbNSFP: $(ls -lh $DBNSFP | awk '{print $5}')" || echo "❌ dbNSFP MISSING"
[ -d "$MAXENTSCAN" ] && echo "✓ MaxEntScan" || echo "❌ MaxEntScan MISSING"
echo ""

# Function to run VEP
run_vep() {
    local INPUT_VCF="$1"
    local OUTPUT_PREFIX="$2"
    local PEDIGREE="$3"

    echo "=========================================="
    echo "Processing: ${PEDIGREE}"
    echo "=========================================="
    echo "  Input:  ${INPUT_VCF}"
    echo "  Output: ${OUTPUT_PREFIX}.vcf.gz"
    echo ""

    START_TIME=$(date +%s)

    G2P_LOG="${OUTPUT_PREFIX}.g2p.log"

    perl "$VEP_SCRIPT" \
        --assembly GRCh38 \
        --biotype \
        --buffer_size 20000 \
        --cache \
        --canonical \
        --ccds \
        --compress_output bgzip \
        --database 0 \
        --dir_cache "$VEP_CACHE" \
        --domains \
        --everything \
        --fasta "$REFERENCE" \
        --force_overwrite \
        --fork 24 \
        --format vcf \
        --hgvs \
        --input_file "$INPUT_VCF" \
        --numbers \
        --offline \
        --output_file "${OUTPUT_PREFIX}.vcf" \
        --pick \
        --plugin dbNSFP,"${DBNSFP}",SIFT_score,SIFT_converted_rankscore,SIFT_pred,Polyphen2_HDIV_score,Polyphen2_HDIV_pred,Polyphen2_HVAR_score,Polyphen2_HVAR_pred,MutationTaster_model,MetaSVM_score,MetaSVM_rankscore,MetaSVM_pred,MetaLR_score,MetaLR_rankscore,MetaLR_pred,MetaRNN_score,MetaRNN_rankscore,MetaRNN_pred,AlphaMissense_score,AlphaMissense_rankscore,AlphaMissense_pred,REVEL_score,REVEL_rankscore,CADD_raw,CADD_raw_rankscore,CADD_phred,DANN_score,DANN_rankscore,GERP++_RS,GERP++_RS_rankscore,phyloP100way_vertebrate,phyloP100way_vertebrate_rankscore,phastCons100way_vertebrate \
        --plugin G2P,file="$G2P_FILE",af=0.01,log_file="$G2P_LOG" \
        --plugin AlphaMissense,file="$ALPHAMISSENSE" \
        --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
        --plugin MaxEntScan,"$MAXENTSCAN" \
        --symbol \
        --variant_class \
        --vcf \
        2>&1 | tee "${OUTPUT_PREFIX}_vep.log"

    VEP_EXIT_CODE=${PIPESTATUS[0]}

    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))

    if [ $VEP_EXIT_CODE -eq 0 ]; then
        echo ""
        echo "✓ VEP completed successfully in ${ELAPSED} seconds ($((ELAPSED/60)) minutes)"

        if [ -f "${OUTPUT_PREFIX}.vcf.gz" ]; then
            echo "  Indexing output..."
            tabix -p vcf -f "${OUTPUT_PREFIX}.vcf.gz"

            TOTAL_VARIANTS=$(bcftools view -H "${OUTPUT_PREFIX}.vcf.gz" | wc -l)
            FILE_SIZE=$(ls -lh "${OUTPUT_PREFIX}.vcf.gz" | awk '{print $5}')
            echo "  Total variants: ${TOTAL_VARIANTS}"
            echo "  File size: ${FILE_SIZE}"
        fi
    else
        echo ""
        echo "❌ VEP failed with exit code: $VEP_EXIT_CODE"
        echo "  Check log: ${OUTPUT_PREFIX}_vep.log"
    fi

    echo ""
}

# Process each Pedigree
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    INPUT_VCF="${BASE_DIR}/results/${PEDIGREE}/joint_calling/${PEDIGREE}_joint.vcf.gz"
    OUTPUT_DIR="${VEP_DIR}/${PEDIGREE}"
    mkdir -p "${OUTPUT_DIR}"

    if [ ! -f "${INPUT_VCF}" ]; then
        echo "⚠️  WARNING: ${INPUT_VCF} not found, skipping ${PEDIGREE}"
        echo ""
        continue
    fi

    OUTPUT_PREFIX="${OUTPUT_DIR}/${PEDIGREE}_joint_vep_full"
    run_vep "${INPUT_VCF}" "${OUTPUT_PREFIX}" "${PEDIGREE}"
done

echo "=========================================="
echo "VEP Annotation Complete!"
echo "=========================================="
echo ""
