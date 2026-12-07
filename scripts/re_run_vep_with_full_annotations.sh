#!/bin/bash
set -eo pipefail

# Re-run VEP with Full Annotations (AlphaMissense, G2P, REVEL, CADD, etc.)
# This script fixes the missing annotations in vep_analysis VCFs

BASE_DIR="/home/user/NGS"
VEP_DIR="${BASE_DIR}/results/vep_analysis_full"
mkdir -p "${VEP_DIR}"

# Activate VEP conda environment (vep_clean has perl-bio-db-hts for G2P support)
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_clean

# Add VEP to PATH (as per vep_config.sh)
export PATH="/home/user/NGS/tools/ensembl-vep:${PATH}"

echo "=========================================="
echo "VEP Re-annotation with Full Plugins"
echo "=========================================="
echo ""
echo "Environment: $CONDA_DEFAULT_ENV"
echo "Perl: $(which perl)"
echo "VEP: $(which vep 2>/dev/null || echo 'Not in PATH')"
echo "Date: $(date)"
echo ""

# VEP paths and data (based on vep_config.sh)
VEP_SCRIPT="/home/user/NGS/tools/ensembl-vep/vep"
VEP_CACHE="$HOME/.vep"
REFERENCE="/home/user/NGS/reference.fa"

# Plugin data files
ALPHAMISSENSE="$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz"
SPLICEAI_SNV="${BASE_DIR}/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${BASE_DIR}/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
LOFTOOL="$HOME/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt"
MAXENTSCAN="$HOME/.vep/MaxEntScan"
G2P_FILE="$HOME/.vep/G2P/G2P_all.csv"
DBNSFP="/home/user/NGS/work/annotation/dbNSFP/dbNSFP5.0/dbNSFP5.0a_grch38.gz"

# Check critical files
echo "=== Checking Data Files ==="
[ -f "$ALPHAMISSENSE" ] && echo "✓ AlphaMissense: $(ls -lh $ALPHAMISSENSE | awk '{print $5}')" || echo "❌ AlphaMissense MISSING"
[ -f "$G2P_FILE" ] && echo "✓ G2P: $(ls -lh $G2P_FILE | awk '{print $5}')" || echo "❌ G2P MISSING"
[ -f "$DBNSFP" ] && echo "✓ dbNSFP (REVEL, CADD, etc.): $(ls -lh $DBNSFP | awk '{print $5}')" || echo "⚠️  dbNSFP not found (REVEL/CADD will be missing)"
[ -d "$MAXENTSCAN" ] && echo "✓ MaxEntScan" || echo "❌ MaxEntScan MISSING"
echo ""

# Build plugin arguments
echo "=== Building Plugin Configuration ==="
PLUGINS=""

# Core plugins (no data files required)
PLUGINS="$PLUGINS --plugin Blosum62"
PLUGINS="$PLUGINS --plugin CSN"
PLUGINS="$PLUGINS --plugin SingleLetterAA"
PLUGINS="$PLUGINS --plugin NMD"

# AlphaMissense
if [ -f "$ALPHAMISSENSE" ]; then
    PLUGINS="$PLUGINS --plugin AlphaMissense,file=$ALPHAMISSENSE"
    echo "  ✓ AlphaMissense enabled"
fi

# MaxEntScan
if [ -d "$MAXENTSCAN" ]; then
    PLUGINS="$PLUGINS --plugin MaxEntScan,$MAXENTSCAN"
    echo "  ✓ MaxEntScan enabled"
fi

# G2P plugin with log_file parameter
if [ -f "$G2P_FILE" ]; then
    PLUGINS="$PLUGINS --plugin G2P,file=$G2P_FILE,af=0.01,log_file=${VEP_DIR}/g2p.log"
    echo "  ✓ G2P enabled (with log_file)"
else
    echo "  ❌ G2P: File not found"
fi

# dbNSFP for REVEL, CADD, SIFT, PolyPhen, MetaSVM, MetaLR, MutationTaster, etc.
if [ -f "$DBNSFP" ]; then
    PLUGINS="$PLUGINS --plugin dbNSFP,${DBNSFP},REVEL_score,REVEL_rankscore,CADD_phred,CADD_raw,CADD_raw_rankscore,AlphaMissense_score,AlphaMissense_pred,AlphaMissense_rankscore,SIFT_score,SIFT_pred,SIFT_converted_rankscore,Polyphen2_HDIV_score,Polyphen2_HDIV_pred,Polyphen2_HVAR_score,Polyphen2_HVAR_pred,MutationTaster_pred,MutationTaster_score,MetaSVM_pred,MetaSVM_score,MetaSVM_rankscore,MetaLR_pred,MetaLR_score,MetaLR_rankscore,MetaRNN_pred,MetaRNN_score,MetaRNN_rankscore,DANN_score,DANN_rankscore,GERP++_RS,GERP++_RS_rankscore,phyloP100way_vertebrate,phyloP100way_vertebrate_rankscore,phastCons100way_vertebrate"
    echo "  ✓ dbNSFP enabled (REVEL, CADD, AlphaMissense, SIFT, PolyPhen, MetaSVM, MetaLR, MutationTaster, DANN, GERP++, phyloP, phastCons)"
fi

# SpliceAI
if [ -f "$SPLICEAI_SNV" ] && [ -f "$SPLICEAI_INDEL" ]; then
    PLUGINS="$PLUGINS --plugin SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL"
    echo "  ✓ SpliceAI enabled"
fi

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

    # Check for incomplete output files and remove them
    if [ -f "${OUTPUT_PREFIX}.vcf" ] || [ -f "${OUTPUT_PREFIX}.vcf.gz" ]; then
        echo "⚠️  Found existing output file(s), checking completeness..."
        
        # Check if VCF is complete (has proper ending)
        if [ -f "${OUTPUT_PREFIX}.vcf.gz" ]; then
            # Try to validate compressed VCF
            if ! tabix -l "${OUTPUT_PREFIX}.vcf.gz" > /dev/null 2>&1; then
                echo "  ❌ Incomplete/corrupted VCF.gz detected, removing..."
                rm -f "${OUTPUT_PREFIX}.vcf.gz" "${OUTPUT_PREFIX}.vcf.gz.tbi"
            else
                # Check if VCF has expected number of variants
                INPUT_COUNT=$(bcftools view -H "$INPUT_VCF" | wc -l)
                OUTPUT_COUNT=$(bcftools view -H "${OUTPUT_PREFIX}.vcf.gz" | wc -l)
                if [ "$OUTPUT_COUNT" -lt "$INPUT_COUNT" ]; then
                    echo "  ⚠️  Output has fewer variants ($OUTPUT_COUNT) than input ($INPUT_COUNT)"
                    echo "  Removing incomplete file..."
                    rm -f "${OUTPUT_PREFIX}.vcf.gz" "${OUTPUT_PREFIX}.vcf.gz.tbi"
                else
                    echo "  ✓ Existing VCF appears complete, skipping..."
                    return 0
                fi
            fi
        elif [ -f "${OUTPUT_PREFIX}.vcf" ]; then
            # Uncompressed VCF - likely incomplete if VEP was interrupted
            echo "  ⚠️  Found uncompressed VCF (likely incomplete), removing..."
            rm -f "${OUTPUT_PREFIX}.vcf" "${OUTPUT_PREFIX}.vcf.gz" "${OUTPUT_PREFIX}.vcf.gz.tbi"
        fi
    fi

    START_TIME=$(date +%s)

    vep \
        --format vcf \
        --cache --offline \
        --assembly GRCh38 \
        --species homo_sapiens \
        --dir_cache "$VEP_CACHE" \
        --dir_plugins "${HOME}/.vep/Plugins" \
        --fasta "$REFERENCE" \
        --input_file "$INPUT_VCF" \
        --output_file "${OUTPUT_PREFIX}.vcf" \
        --vcf --force_overwrite --everything \
        --buffer_size 20000 \
        --fork 24 \
        --pick --symbol --hgvs --ccds \
        --canonical --biotype --numbers \
        --domains --variant_class \
        $PLUGINS \
        2>&1 | tee "${OUTPUT_PREFIX}_vep.log"

    VEP_EXIT_CODE=${PIPESTATUS[0]}

    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))

    if [ $VEP_EXIT_CODE -eq 0 ]; then
        echo ""
        echo "✓ VEP completed successfully in ${ELAPSED} seconds ($((ELAPSED/60)) minutes)"

        # VEP outputs uncompressed VCF, compress it manually
        if [ -f "${OUTPUT_PREFIX}.vcf" ]; then
            echo "  VCF file created successfully"
            UNCOMPRESSED_SIZE=$(ls -lh "${OUTPUT_PREFIX}.vcf" | awk '{print $5}')
            echo "  Uncompressed size: ${UNCOMPRESSED_SIZE}"

            echo "  Compressing with bgzip..."
            bgzip -f "${OUTPUT_PREFIX}.vcf"

            if [ -f "${OUTPUT_PREFIX}.vcf.gz" ]; then
                echo "  Creating tabix index..."
                tabix -p vcf -f "${OUTPUT_PREFIX}.vcf.gz"

                TOTAL_VARIANTS=$(bcftools view -H "${OUTPUT_PREFIX}.vcf.gz" 2>/dev/null | wc -l)
                FILE_SIZE=$(ls -lh "${OUTPUT_PREFIX}.vcf.gz" | awk '{print $5}')
                echo "  Total variants: ${TOTAL_VARIANTS}"
                echo "  Compressed size: ${FILE_SIZE}"
            else
                echo "  ❌ Compression failed"
            fi
        else
            echo "  ❌ VCF file not created"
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
echo "VEP Re-annotation Summary"
echo "=========================================="
echo ""

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    VEP_VCF="${VEP_DIR}/${PEDIGREE}/${PEDIGREE}_joint_vep_full.vcf.gz"
    if [ -f "${VEP_VCF}" ]; then
        COUNT=$(bcftools view -H "${VEP_VCF}" | wc -l)
        SIZE=$(ls -lh "${VEP_VCF}" | awk '{print $5}')

        # Check annotations
        echo "${PEDIGREE}:"
        echo "  Variants: ${COUNT}"
        echo "  Size: ${SIZE}"
        echo "  Annotations:"

        python3 << PYEOF
import gzip
vcf = "${VEP_VCF}"
with gzip.open(vcf, 'rt') as f:
    for line in f:
        if '##INFO=<ID=CSQ' in line:
            idx = line.find('Format: ') + 8
            end = line.find('">')
            fields = line[idx:end].split('|')
            checks = ['AlphaMissense', 'G2P', 'REVEL', 'CADD']
            for c in checks:
                found = any(c in f for f in fields)
                print(f"    {'✓' if found else '❌'} {c}")
            break
PYEOF
        echo ""
    else
        echo "${PEDIGREE}: ❌ NOT FOUND"
        echo ""
    fi
done

echo "=========================================="
echo "Complete!"
echo "=========================================="
echo ""
echo "Next steps:"
echo "1. Check annotation status above"
echo "2. Parse VCF to TSV:"
echo "   python3 /home/user/NGS/scripts/active/vcf_annotation/parse_vep_comprehensive.py -i <vcf> -o <tsv>"
echo ""
