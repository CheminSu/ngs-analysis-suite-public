#!/usr/bin/env bash
# pharmcat_prepare_pgx_bed.sh
#
# One-time helper to extract the PGx positions BED from PharmCAT's bundled
# reference VCF (pharmcat_positions.vcf.bgz). The resulting BED is used by
# PHARMCAT_PREP_VCF to left-merge missing reference calls into exome VCFs
# before running PharmCAT, so genes like CYP2D6/DPYD/TPMT are genotyped
# even when the capture didn't cover them.
#
# Usage:
#   pharmcat_prepare_pgx_bed.sh [PHARMCAT_DIR] [OUTPUT_BED]
#
# Defaults:
#   PHARMCAT_DIR = /home/user/NGS/tools/pharmcat
#   OUTPUT_BED   = /data/extradrive3/reference/pharmcat/pharmcat_positions.bed
#
# The nextflow.config param `pharmcat_pgx_bed` should point to OUTPUT_BED.

set -euo pipefail

PHARMCAT_DIR="${1:-/home/user/NGS/tools/pharmcat}"
OUTPUT_BED="${2:-/data/extradrive3/reference/pharmcat/pharmcat_positions.bed}"

# Locate positions VCF shipped with PharmCAT
POS_VCF=""
for candidate in \
    "$PHARMCAT_DIR/pharmcat_positions.vcf.bgz" \
    "$PHARMCAT_DIR/pharmcat_positions.vcf.gz" \
    "$PHARMCAT_DIR/data/pharmcat_positions.vcf.bgz" \
    "$PHARMCAT_DIR/resources/pharmcat_positions.vcf.bgz"; do
    if [ -f "$candidate" ]; then
        POS_VCF="$candidate"
        break
    fi
done

if [ -z "$POS_VCF" ]; then
    echo "ERROR: pharmcat_positions.vcf.bgz not found under $PHARMCAT_DIR" >&2
    echo "Download from https://github.com/PharmGKB/PharmCAT/releases and extract, or pass the correct directory as argv[1]." >&2
    exit 1
fi

mkdir -p "$(dirname "$OUTPUT_BED")"
echo "[pharmcat_prepare_pgx_bed] Extracting PGx positions from $POS_VCF"

# BED format: CHROM \t START0 \t END \t Gene
# PharmCAT positions VCF has ID=<gene>:<rs> in column 3
bcftools view -H "$POS_VCF" \
    | awk -v OFS='\t' '{
        chrom=$1; pos=$2;
        if (chrom !~ /^chr/) chrom="chr"chrom;
        split($3, a, ":"); gene = (a[1] != "" ? a[1] : ".");
        print chrom, pos-1, pos, gene
    }' \
    | sort -k1,1 -k2,2n -u > "$OUTPUT_BED"

COUNT=$(wc -l < "$OUTPUT_BED" | awk '{print $1}')
echo "[pharmcat_prepare_pgx_bed] wrote $COUNT PGx positions → $OUTPUT_BED"
