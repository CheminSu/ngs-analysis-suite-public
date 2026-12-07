#!/bin/bash
#
# Slivar Inheritance Pattern Analysis Pipeline
# Filters VCF by inheritance patterns: de novo, AR homo, compound het, X-linked
#
# Usage: ./run_slivar_inheritance.sh <input_vcf> <ped_file> <output_dir> [proband_id]
#

set -e

# ===== Configuration =====
SLIVAR_ENV="slivar_env"
SLIVAR_DATA="/home/user/NGS/work/slivar"
GNOMAD_ZIP="${SLIVAR_DATA}/gnomad.hg38.genomes.v3.zip"
JS_FILE="${SLIVAR_DATA}/slivar-functions.js"

# ===== Input Arguments =====
INPUT_VCF="$1"
PED_FILE="$2"
OUTPUT_DIR="$3"
PROBAND_ID="$4"

# ===== Validate Inputs =====
if [[ -z "$INPUT_VCF" || -z "$PED_FILE" || -z "$OUTPUT_DIR" ]]; then
    echo "Usage: $0 <input_vcf> <ped_file> <output_dir> [proband_id]"
    echo ""
    echo "Filters VCF by inheritance pattern and creates separate files for:"
    echo "  - De novo variants"
    echo "  - Autosomal Recessive Homozygous (AR Homo)"
    echo "  - Compound Heterozygous"
    echo "  - X-linked variants"
    echo ""
    echo "Arguments:"
    echo "  input_vcf   : Input VCF file (should be VEP/SnpEff annotated for compound het)"
    echo "  ped_file    : PED file with family structure (tab-delimited)"
    echo "  output_dir  : Output directory for filtered VCFs"
    echo "  proband_id  : (Optional) Proband sample ID"
    exit 1
fi

if [[ ! -f "$INPUT_VCF" ]]; then
    echo "ERROR: Input VCF not found: $INPUT_VCF"
    exit 1
fi

if [[ ! -f "$PED_FILE" ]]; then
    echo "ERROR: PED file not found: $PED_FILE"
    exit 1
fi

# ===== Setup =====
mkdir -p "$OUTPUT_DIR"
BASENAME=$(basename "$INPUT_VCF" .vcf.gz)
BASENAME=$(basename "$BASENAME" .vcf)

echo "======================================"
echo " Slivar Inheritance Analysis"
echo "======================================"
echo "Input: $INPUT_VCF"
echo "PED: $PED_FILE"
echo "Output: $OUTPUT_DIR"

# Activate conda
source ~/miniconda3/etc/profile.d/conda.sh
conda activate $SLIVAR_ENV

# Check files
if [[ ! -f "$GNOMAD_ZIP" ]]; then
    GNOMAD_OPT=""
else
    GNOMAD_OPT="-g $GNOMAD_ZIP"
fi

# Parse PED
CHILD_SEX=$(awk '$6==2 {print $5; exit}' "$PED_FILE")
echo "Proband sex: $CHILD_SEX (1=male, 2=female)"
echo ""

# ===== De Novo =====
echo "=== De Novo ==="
DENOVO_VCF="${OUTPUT_DIR}/${BASENAME}.denovo.vcf"

slivar expr \
    --vcf "$INPUT_VCF" \
    --ped "$PED_FILE" \
    --js "$JS_FILE" \
    $GNOMAD_OPT \
    --pass-only \
    --trio "denovo:denovo(kid, mom, dad)" \
    -o "$DENOVO_VCF" 2>&1 | tail -3

bgzip -f "$DENOVO_VCF" && tabix -f "${DENOVO_VCF}.gz"
DENOVO_COUNT=$(zcat "${DENOVO_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
echo "De novo: $DENOVO_COUNT variants"
echo ""

# ===== AR Homo =====
echo "=== AR Homo ==="
AR_HOMO_VCF="${OUTPUT_DIR}/${BASENAME}.ar_homo.vcf"

slivar expr \
    --vcf "$INPUT_VCF" \
    --ped "$PED_FILE" \
    --js "$JS_FILE" \
    $GNOMAD_OPT \
    --pass-only \
    --trio "ar_homo:recessive(kid, mom, dad)" \
    -o "$AR_HOMO_VCF" 2>&1 | tail -3

bgzip -f "$AR_HOMO_VCF" && tabix -f "${AR_HOMO_VCF}.gz"
AR_HOMO_COUNT=$(zcat "${AR_HOMO_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
echo "AR Homo: $AR_HOMO_COUNT variants"
echo ""

# ===== X-Linked =====
echo "=== X-Linked ==="
XL_VCF="${OUTPUT_DIR}/${BASENAME}.x_linked.vcf"

# Extract chrX
TEMP_X="${OUTPUT_DIR}/temp_chrX.vcf.gz"
bcftools view -r chrX,X "$INPUT_VCF" -Oz -o "$TEMP_X" 2>/dev/null || true
tabix -f "$TEMP_X" 2>/dev/null || true

if [[ -f "$TEMP_X" && -s "$TEMP_X" ]]; then
    if [[ "$CHILD_SEX" == "1" ]]; then
        # Male - X recessive or de novo
        slivar expr \
            --vcf "$TEMP_X" \
            --ped "$PED_FILE" \
            --js "$JS_FILE" \
            $GNOMAD_OPT \
            --pass-only \
            --trio "x_denovo:x_denovo(kid, mom, dad)" \
            --trio "x_recessive:x_recessive(kid, mom, dad)" \
            -o "$XL_VCF" 2>&1 | tail -3 || true
    else
        # Female - X recessive requires hom
        slivar expr \
            --vcf "$TEMP_X" \
            --ped "$PED_FILE" \
            --js "$JS_FILE" \
            $GNOMAD_OPT \
            --pass-only \
            --trio "x_recessive:kid.hom_alt && mom.het && dad.alts >= 1" \
            -o "$XL_VCF" 2>&1 | tail -3 || true
    fi
    rm -f "$TEMP_X" "${TEMP_X}.tbi"
fi

if [[ -f "$XL_VCF" && -s "$XL_VCF" ]]; then
    bgzip -f "$XL_VCF" && tabix -f "${XL_VCF}.gz"
else
    touch "$XL_VCF" && bgzip -f "$XL_VCF"
fi
XL_COUNT=$(zcat "${XL_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
echo "X-Linked: $XL_COUNT variants"
echo ""

# ===== Compound Het =====
echo "=== Compound Het ==="
HET_VCF="${OUTPUT_DIR}/${BASENAME}.het_tmp.vcf"

slivar expr \
    --vcf "$INPUT_VCF" \
    --ped "$PED_FILE" \
    --js "$JS_FILE" \
    $GNOMAD_OPT \
    --pass-only \
    --trio "comphet_side:comphet_side(kid, mom, dad)" \
    -o "$HET_VCF" 2>&1 | tail -3

COMPHET_VCF="${OUTPUT_DIR}/${BASENAME}.compound_het.vcf"

if [[ -f "$HET_VCF" && -s "$HET_VCF" ]]; then
    bgzip -f "$HET_VCF" && tabix -f "${HET_VCF}.gz"

    slivar compound-hets \
        --vcf "${HET_VCF}.gz" \
        --ped "$PED_FILE" \
        --sample-field comphet_side \
        -o "$COMPHET_VCF" 2>&1 | tail -3 || true

    rm -f "${HET_VCF}.gz" "${HET_VCF}.gz.tbi"
fi

if [[ -f "$COMPHET_VCF" && -s "$COMPHET_VCF" ]]; then
    bgzip -f "$COMPHET_VCF" && tabix -f "${COMPHET_VCF}.gz"
else
    touch "$COMPHET_VCF" && bgzip -f "$COMPHET_VCF"
fi
COMPHET_COUNT=$(zcat "${COMPHET_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
echo "Compound Het: $COMPHET_COUNT variants"
echo ""

# ===== Summary =====
echo "======================================"
echo " Summary"
echo "======================================"
echo "  De novo:       $DENOVO_COUNT"
echo "  AR Homo:       $AR_HOMO_COUNT"
echo "  X-Linked:      $XL_COUNT"
echo "  Compound Het:  $COMPHET_COUNT"
echo ""
echo "Output files:"
ls -lh "$OUTPUT_DIR"/${BASENAME}*.vcf.gz 2>/dev/null
echo ""
echo "Done!"
