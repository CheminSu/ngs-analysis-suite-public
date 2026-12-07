#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline v2: FASTQ to Exomiser + CNVkit + Excel Report
#
# Version: 2.0 (VEP FULL先行・2パス分岐構造)
#
# Usage: ./run_trio_pipeline_v2.sh <config_file>
#
# Pipeline Steps:
#   Step 1a-c: FastQC + fastp (QC)
#   Step 2:    Parabricks DeepVariant (GPU alignment + variant calling)
#   Step 3:    GLnexus (Joint genotyping)
#   Step 4:    Quality filtering (GQ>20, DP>10, no-call, Allele Balance)
#   Step 5:    VEP FULL (dbNSFP + SpliceAI + HGMD) - 最初に実行
#
#   === 2パス分岐 ===
#   Step 6A:   Exomiser (AFフィルタなし - 全バリアントで優先順位付け)
#   Step 6B:   AF Filtering (gnomAD < 0.01, nhomalt < 1, Regeneron < 0.01)
#   Step 7:    Slivar Inheritance Analysis (AFフィルタ後)
#   Step 8:    VEP to Excel with Color Markers
#
#   === 並行処理 ===
#   Step 9:    CNVkit (CNV analysis)
#   Step 10:   MultiQC (QC report aggregation)
#
# Estimated time: ~2.5-4 hours (WGS 30x, GPU)
#===============================================================================

set -e

# Start timing
PIPELINE_START=$(date +%s)

# Check arguments
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <config_file>"
    echo ""
    echo "Config file format:"
    echo "  PROBAND_ID<TAB>sample_name<TAB>R1.fq.gz<TAB>R2.fq.gz"
    echo "  FATHER_ID<TAB>sample_name<TAB>R1.fq.gz<TAB>R2.fq.gz"
    echo "  MOTHER_ID<TAB>sample_name<TAB>R1.fq.gz<TAB>R2.fq.gz"
    echo "  OUTPUT_DIR<TAB>/path/to/output"
    echo "  PED_FILE<TAB>/path/to/pedigree.ped"
    echo "  HPO_TERMS<TAB>HP:0001250,HP:0001263"
    exit 1
fi

CONFIG_FILE="$1"

# Parse config file
PROBAND_ID=$(grep "^PROBAND_ID" "$CONFIG_FILE" | cut -f2)
PROBAND_FQ1=$(grep "^PROBAND_ID" "$CONFIG_FILE" | cut -f3)
PROBAND_FQ2=$(grep "^PROBAND_ID" "$CONFIG_FILE" | cut -f4)

FATHER_ID=$(grep "^FATHER_ID" "$CONFIG_FILE" | cut -f2)
FATHER_FQ1=$(grep "^FATHER_ID" "$CONFIG_FILE" | cut -f3)
FATHER_FQ2=$(grep "^FATHER_ID" "$CONFIG_FILE" | cut -f4)

MOTHER_ID=$(grep "^MOTHER_ID" "$CONFIG_FILE" | cut -f2)
MOTHER_FQ1=$(grep "^MOTHER_ID" "$CONFIG_FILE" | cut -f3)
MOTHER_FQ2=$(grep "^MOTHER_ID" "$CONFIG_FILE" | cut -f4)

OUTPUT_DIR=$(grep "^OUTPUT_DIR" "$CONFIG_FILE" | cut -f2)
PED_FILE=$(grep "^PED_FILE" "$CONFIG_FILE" | cut -f2)
HPO_TERMS=$(grep "^HPO_TERMS" "$CONFIG_FILE" | cut -f2)

# Reference files
REF="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
DBNSFP="/data/extradrive2/NGS/reference/dbNSFP5.3.1a_grch38.gz"
SPLICEAI_SNV="/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="/home/user/NGS/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
HGMD_VCF="/data/extradrive2/NGS/reference/HGMD_Pro_2024.3_hg38.vcf.gz"
VEP_CACHE="$HOME/.vep"
EXOMISER_DIR="/home/user/tools/exomiser/exomiser-cli-14.0.2"
SLIVAR_GNOMAD="/home/user/NGS/work/slivar/gnomad.hg38.genomes.v3.zip"
SLIVAR_JS="/home/user/NGS/work/slivar/slivar-functions.js"

# Parabricks version
PB_VERSION="4.6.0-1"

# Memory management: VEP fork count (reduce if memory issues)
VEP_FORK=2  # Use 2 for systems with < 64GB RAM

# Create output directories
mkdir -p "$OUTPUT_DIR"/{fastp,bam,gvcf,merged,vep,exomiser,cnvkit,slivar,excel,summary,qc/{fastqc_raw,fastqc_clean,bam,vcf}}

# Summary file
SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.txt"
TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"

echo "==============================================================================="
echo " Trio Analysis Pipeline v2 (VEP FULL先行・2パス分岐構造)"
echo "==============================================================================="
echo "Proband: $PROBAND_ID"
echo "Father:  $FATHER_ID"
echo "Mother:  $MOTHER_ID"
echo "Output:  $OUTPUT_DIR"
echo "VEP Fork: $VEP_FORK (メモリ節約モード)"
echo "Started: $(date)"
echo "==============================================================================="

# Initialize timing file
echo -e "Step\tDescription\tSeconds" > "$TIMING_FILE"

#===============================================================================
# Step 1a: FastQC on raw FASTQ
#===============================================================================
echo ""
echo "=== Step 1a: FastQC on raw FASTQ ==="
STEP1A_START=$(date +%s)

source ~/miniconda3/etc/profile.d/conda.sh
conda activate wes

echo "Running FastQC on raw FASTQ files..."
fastqc -o "$OUTPUT_DIR/qc/fastqc_raw" -t 8 \
    "$PROBAND_FQ1" "$PROBAND_FQ2" \
    "$FATHER_FQ1" "$FATHER_FQ2" \
    "$MOTHER_FQ1" "$MOTHER_FQ2" 2>/dev/null

STEP1A_END=$(date +%s)
STEP1A_TIME=$((STEP1A_END - STEP1A_START))
echo -e "1a\tFastQC (raw)\t${STEP1A_TIME}" >> "$TIMING_FILE"
echo "Step 1a completed in ${STEP1A_TIME} seconds"

#===============================================================================
# Step 1b: fastp QC
#===============================================================================
echo ""
echo "=== Step 1b: fastp QC ==="
STEP1B_START=$(date +%s)

run_fastp() {
    local ID=$1
    local FQ1=$2
    local FQ2=$3
    local OUT_DIR="$OUTPUT_DIR/fastp"

    echo "Processing $ID..."
    fastp \
        -i "$FQ1" \
        -I "$FQ2" \
        -o "$OUT_DIR/${ID}_clean_R1.fastq.gz" \
        -O "$OUT_DIR/${ID}_clean_R2.fastq.gz" \
        -h "$OUT_DIR/${ID}_fastp.html" \
        -j "$OUT_DIR/${ID}_fastp.json" \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 40 \
        --length_required 50 \
        --thread 8
}

run_fastp "$PROBAND_ID" "$PROBAND_FQ1" "$PROBAND_FQ2"
run_fastp "$FATHER_ID" "$FATHER_FQ1" "$FATHER_FQ2"
run_fastp "$MOTHER_ID" "$MOTHER_FQ1" "$MOTHER_FQ2"

STEP1B_END=$(date +%s)
STEP1B_TIME=$((STEP1B_END - STEP1B_START))
echo -e "1b\tfastp\t${STEP1B_TIME}" >> "$TIMING_FILE"
echo "Step 1b completed in ${STEP1B_TIME} seconds"

#===============================================================================
# Step 1c: FastQC on cleaned FASTQ
#===============================================================================
echo ""
echo "=== Step 1c: FastQC on cleaned FASTQ ==="
STEP1C_START=$(date +%s)

echo "Running FastQC on cleaned FASTQ files..."
fastqc -o "$OUTPUT_DIR/qc/fastqc_clean" -t 8 \
    "$OUTPUT_DIR/fastp/${PROBAND_ID}_clean_R1.fastq.gz" \
    "$OUTPUT_DIR/fastp/${PROBAND_ID}_clean_R2.fastq.gz" \
    "$OUTPUT_DIR/fastp/${FATHER_ID}_clean_R1.fastq.gz" \
    "$OUTPUT_DIR/fastp/${FATHER_ID}_clean_R2.fastq.gz" \
    "$OUTPUT_DIR/fastp/${MOTHER_ID}_clean_R1.fastq.gz" \
    "$OUTPUT_DIR/fastp/${MOTHER_ID}_clean_R2.fastq.gz" 2>/dev/null

STEP1C_END=$(date +%s)
STEP1C_TIME=$((STEP1C_END - STEP1C_START))
echo -e "1c\tFastQC (clean)\t${STEP1C_TIME}" >> "$TIMING_FILE"
echo "Step 1c completed in ${STEP1C_TIME} seconds"

#===============================================================================
# Step 2: Parabricks deepvariant_germline (GPU)
#===============================================================================
echo ""
echo "=== Step 2: Parabricks deepvariant_germline ==="
STEP2_START=$(date +%s)

run_deepvariant_germline() {
    local ID=$1
    local FQ1="$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
    local FQ2="$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"
    local OUT_BAM="$OUTPUT_DIR/bam/${ID}.bam"
    local OUT_GVCF="$OUTPUT_DIR/gvcf/${ID}.g.vcf.gz"

    echo "Processing $ID..."
    docker run --rm --gpus all \
        -v /home/user:/home/user \
        -v /data:/data \
        nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION} \
        pbrun deepvariant_germline \
        --ref "$REF" \
        --in-fq "$FQ1" "$FQ2" "@RG\tID:${ID}\tSM:${ID}\tPL:ILLUMINA\tPU:${ID}.1\tLB:${ID}" \
        --out-bam "$OUT_BAM" \
        --out-variants "$OUT_GVCF" \
        --gvcf \
        --bwa-options "-M -T 30" \
        --num-gpus 1
}

run_deepvariant_germline "$PROBAND_ID"
run_deepvariant_germline "$FATHER_ID"
run_deepvariant_germline "$MOTHER_ID"

STEP2_END=$(date +%s)
STEP2_TIME=$((STEP2_END - STEP2_START))
echo -e "2\tDeepVariant (GPU)\t${STEP2_TIME}" >> "$TIMING_FILE"
echo "Step 2 completed in ${STEP2_TIME} seconds"

#===============================================================================
# Step 2b: BAM QC (samtools stats/flagstat)
#===============================================================================
echo ""
echo "=== Step 2b: BAM QC ==="
STEP2B_START=$(date +%s)

run_bam_qc() {
    local ID=$1
    local BAM="$OUTPUT_DIR/bam/${ID}.bam"
    local QC_DIR="$OUTPUT_DIR/qc/bam"

    echo "BAM QC for $ID..."
    samtools flagstat "$BAM" > "$QC_DIR/${ID}_flagstat.txt"
    samtools stats "$BAM" > "$QC_DIR/${ID}_stats.txt"
    samtools idxstats "$BAM" > "$QC_DIR/${ID}_idxstats.txt"

    local MAPPED=$(grep "mapped (" "$QC_DIR/${ID}_flagstat.txt" | head -1 | cut -d' ' -f1)
    local TOTAL=$(grep "in total" "$QC_DIR/${ID}_flagstat.txt" | cut -d' ' -f1)
    local PCT=$(echo "scale=2; $MAPPED * 100 / $TOTAL" | bc)
    echo "  $ID: $MAPPED / $TOTAL reads mapped ($PCT%)"
}

run_bam_qc "$PROBAND_ID"
run_bam_qc "$FATHER_ID"
run_bam_qc "$MOTHER_ID"

STEP2B_END=$(date +%s)
STEP2B_TIME=$((STEP2B_END - STEP2B_START))
echo -e "2b\tBAM QC\t${STEP2B_TIME}" >> "$TIMING_FILE"
echo "Step 2b completed in ${STEP2B_TIME} seconds"

#===============================================================================
# Step 3: GLnexus merge
#===============================================================================
echo ""
echo "=== Step 3: GLnexus merge ==="
STEP3_START=$(date +%s)

SCRATCH_DIR="$OUTPUT_DIR/merged/glnexus_tmp"
docker run --rm -v "$OUTPUT_DIR/merged:/data" alpine rm -rf /data/glnexus_tmp 2>/dev/null || true
mkdir -p "$SCRATCH_DIR"

docker run --rm \
    -v /home/user:/home/user \
    -v /data:/data \
    ghcr.io/dnanexus-rnd/glnexus:v1.4.1 \
    /usr/local/bin/glnexus_cli \
    --config DeepVariantWGS \
    --dir "$SCRATCH_DIR/glnexus_db" \
    "$OUTPUT_DIR/gvcf/${PROBAND_ID}.g.vcf.gz" \
    "$OUTPUT_DIR/gvcf/${FATHER_ID}.g.vcf.gz" \
    "$OUTPUT_DIR/gvcf/${MOTHER_ID}.g.vcf.gz" \
    | bcftools view - | bgzip -c > "$OUTPUT_DIR/merged/trio_merged.vcf.gz"

tabix -p vcf "$OUTPUT_DIR/merged/trio_merged.vcf.gz"

bcftools stats "$OUTPUT_DIR/merged/trio_merged.vcf.gz" > "$OUTPUT_DIR/qc/vcf/trio_merged_stats.txt" 2>/dev/null
VARIANTS_MERGED=$(bcftools view -H "$OUTPUT_DIR/merged/trio_merged.vcf.gz" 2>/dev/null | wc -l)
echo "Variants after merge: $VARIANTS_MERGED"

STEP3_END=$(date +%s)
STEP3_TIME=$((STEP3_END - STEP3_START))
echo -e "3\tGLnexus merge\t${STEP3_TIME}" >> "$TIMING_FILE"
echo "Step 3 completed in ${STEP3_TIME} seconds"

#===============================================================================
# Step 4: Quality Filtering (Dual-Tier: GQ>20 メイン + GQ>10 ClinVar用)
#===============================================================================
echo ""
echo "=== Step 4: Quality Filtering (Dual-Tier: GQ>20 + GQ>10) ==="
STEP4_START=$(date +%s)

# First normalize
NORMALIZED_VCF="$OUTPUT_DIR/merged/trio_normalized.vcf.gz"
bcftools norm -m -both -f "$REF" "$OUTPUT_DIR/merged/trio_merged.vcf.gz" 2>/dev/null | \
    bgzip -c > "$NORMALIZED_VCF"
tabix -p vcf "$NORMALIZED_VCF"

# === GQ20 path (strict - main analysis) ===
echo "  [GQ20 Path] Applying DP>10, GQ>20 filter (メイン解析用)..."
bcftools view -i 'MIN(FMT/DP)>10 && MIN(FMT/GQ)>20' "$NORMALIZED_VCF" -Oz -o "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz"
tabix -p vcf "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz"
VARIANTS_GQ20=$(bcftools view -H "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>/dev/null | wc -l)
echo "    GQ20: $VARIANTS_GQ20 variants"

# === GQ10 path (loose - ClinVar P/LP extraction) ===
echo "  [GQ10 Path] Applying DP>10, GQ>10 filter (ClinVar P/LP用)..."
bcftools view -i 'MIN(FMT/DP)>10 && MIN(FMT/GQ)>10' "$NORMALIZED_VCF" -Oz -o "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz"
tabix -p vcf "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz"
VARIANTS_GQ10=$(bcftools view -H "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz" 2>/dev/null | wc -l)
echo "    GQ10: $VARIANTS_GQ10 variants"

rm -f "$NORMALIZED_VCF" "${NORMALIZED_VCF}.tbi"

# Quality filter function (no-call + Allele Balance)
apply_quality_filter() {
    local INPUT_VCF="$1"
    local OUTPUT_VCF="$2"
    local LABEL="$3"

    python3 << PYEOF
import gzip

input_vcf = "${INPUT_VCF}"
output_vcf = "${OUTPUT_VCF}"
label = "${LABEL}"

def check_allele_balance(gt, ad_str):
    if gt not in ['0/1', '1/0']:
        return True
    try:
        ads = [int(x) for x in ad_str.split(',')]
        if len(ads) < 2:
            return True
        ref, alt = ads[0], ads[1]
        total_depth = ref + alt
        if total_depth == 0:
            return False
        ab = alt / total_depth
        return 0.25 <= ab <= 0.75
    except:
        return True

total = 0
passed = 0
nocall_filtered = 0
ab_filtered = 0

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            fout.write(line)
            continue

        total += 1
        cols = line.strip().split('\t')
        fmt = cols[8].split(':')
        gt_idx = fmt.index('GT')
        ad_idx = fmt.index('AD') if 'AD' in fmt else -1

        has_nocall = False
        ab_pass = True

        for i in range(9, min(12, len(cols))):
            sample = cols[i].split(':')
            gt = sample[gt_idx]

            if '.' in gt:
                has_nocall = True
                break

            if ad_idx >= 0 and len(sample) > ad_idx:
                if not check_allele_balance(gt, sample[ad_idx]):
                    ab_pass = False

        if has_nocall:
            nocall_filtered += 1
            continue

        if not ab_pass:
            ab_filtered += 1
            continue

        fout.write(line)
        passed += 1

print(f"    [{label}] Quality filter: {total} -> {passed}")
print(f"         No-call: {nocall_filtered}, AB: {ab_filtered}")
PYEOF
}

# Apply quality filter to GQ20 path
echo "  Applying quality filter to GQ20 path..."
apply_quality_filter \
    "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz" \
    "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf" \
    "GQ20"
bgzip -f "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf"
tabix -f -p vcf "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz"
VARIANTS_QUALITY_GQ20=$(bcftools view -H "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz" 2>/dev/null | wc -l)

# Apply quality filter to GQ10 path
echo "  Applying quality filter to GQ10 path..."
apply_quality_filter \
    "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz" \
    "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf" \
    "GQ10"
bgzip -f "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf"
tabix -f -p vcf "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz"
VARIANTS_QUALITY_GQ10=$(bcftools view -H "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz" 2>/dev/null | wc -l)

# Legacy compatibility
cp "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz" "$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz"
cp "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz.tbi" "$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz.tbi"

VARIANTS_QUALITY=$VARIANTS_QUALITY_GQ20

echo ""
echo "  Step 4 Summary:"
echo "    Merged:     $VARIANTS_MERGED variants"
echo "    GQ20 path:  $VARIANTS_GQ20 -> $VARIANTS_QUALITY_GQ20 (メイン解析用)"
echo "    GQ10 path:  $VARIANTS_GQ10 -> $VARIANTS_QUALITY_GQ10 (ClinVar P/LP用)"

STEP4_END=$(date +%s)
STEP4_TIME=$((STEP4_END - STEP4_START))
echo -e "4\tQuality Filtering\t${STEP4_TIME}" >> "$TIMING_FILE"
echo "Step 4 completed in ${STEP4_TIME} seconds"

#===============================================================================
# Step 5: VEP FULL Annotation (最初に実行 - メモリ注意)
#===============================================================================
echo ""
echo "=== Step 5: VEP FULL Annotation (dbNSFP + SpliceAI + HGMD) ==="
echo "  ⚠️  メモリ使用量に注意: --fork $VEP_FORK"
STEP5_START=$(date +%s)

source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_clean

INPUT_FOR_VEP="$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz"
VEP_FULL_OUTPUT="$OUTPUT_DIR/vep/trio_vep_full.vcf"

echo "  Input: $INPUT_FOR_VEP ($VARIANTS_QUALITY variants)"

vep \
    --input_file "$INPUT_FOR_VEP" \
    --output_file "$VEP_FULL_OUTPUT" \
    --vcf \
    --cache \
    --offline \
    --dir_cache "$VEP_CACHE" \
    --assembly GRCh38 \
    --force_overwrite \
    --symbol \
    --biotype \
    --numbers \
    --hgvs \
    --mane \
    --pick \
    --plugin dbNSFP,"$DBNSFP",REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,RegeneronME_ALL_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred \
    --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
    --custom "${HGMD_VCF}",HGMD,vcf,exact,0,CLASS,GENE,DNA,PROT,PHEN,RANKSCORE \
    --fork $VEP_FORK

VEP_FULL_VCF="$OUTPUT_DIR/vep/trio_vep_full.vcf.gz"
bgzip -c "$VEP_FULL_OUTPUT" > "$VEP_FULL_VCF"
tabix -p vcf "$VEP_FULL_VCF"
rm -f "$VEP_FULL_OUTPUT"

bcftools stats "$VEP_FULL_VCF" > "$OUTPUT_DIR/qc/vcf/trio_vep_full_stats.txt" 2>/dev/null
VARIANTS_VEP=$(bcftools view -H "$VEP_FULL_VCF" 2>/dev/null | wc -l)
echo ""
echo "  VEP FULL completed: $VARIANTS_VEP variants annotated"

STEP5_END=$(date +%s)
STEP5_TIME=$((STEP5_END - STEP5_START))
echo -e "5\tVEP FULL (GQ20)\t${STEP5_TIME}" >> "$TIMING_FILE"
echo "Step 5 completed in ${STEP5_TIME} seconds"

#===============================================================================
# Step 5B: VEP FULL on GQ10 path + ClinVar P/LP Extraction
#===============================================================================
echo ""
echo "=== Step 5B: VEP FULL on GQ10 path + ClinVar P/LP Extraction ==="
echo "  目的: 低品質でも既知病原性変異を見落とさない"
STEP5B_START=$(date +%s)

mkdir -p "$OUTPUT_DIR/clinvar"

GQ10_INPUT="$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz"
GQ10_VEP_OUTPUT="$OUTPUT_DIR/vep/trio_vep_full_GQ10.vcf"

echo "  Input: GQ10 path ($VARIANTS_QUALITY_GQ10 variants)"
echo "  Running VEP FULL on GQ10 path..."

vep \
    --input_file "$GQ10_INPUT" \
    --output_file "$GQ10_VEP_OUTPUT" \
    --vcf \
    --cache \
    --offline \
    --dir_cache "$VEP_CACHE" \
    --assembly GRCh38 \
    --force_overwrite \
    --symbol \
    --biotype \
    --numbers \
    --hgvs \
    --mane \
    --pick \
    --plugin dbNSFP,"$DBNSFP",REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,RegeneronME_ALL_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred \
    --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
    --custom "${HGMD_VCF}",HGMD,vcf,exact,0,CLASS,GENE,DNA,PROT,PHEN,RANKSCORE \
    --fork $VEP_FORK

GQ10_VEP_VCF="$OUTPUT_DIR/vep/trio_vep_full_GQ10.vcf.gz"
bgzip -c "$GQ10_VEP_OUTPUT" > "$GQ10_VEP_VCF"
tabix -p vcf "$GQ10_VEP_VCF"
rm -f "$GQ10_VEP_OUTPUT"

# === Extract ClinVar P/LP variants ===
echo ""
echo "  Extracting ClinVar Pathogenic/Likely_pathogenic variants..."

CLINVAR_PLP_VCF="$OUTPUT_DIR/clinvar/trio_clinvar_PLP.vcf"
CLINVAR_PLP_TSV="$OUTPUT_DIR/clinvar/${PROBAND_ID}_clinvar_PLP.tsv"

python3 << PYEOF
import gzip
import re

input_vcf = "$GQ10_VEP_VCF"
output_vcf = "$CLINVAR_PLP_VCF"
output_tsv = "$CLINVAR_PLP_TSV"
proband_id = "$PROBAND_ID"
father_id = "$FATHER_ID"
mother_id = "$MOTHER_ID"

# ClinVar P/LP keywords
plp_keywords = ['Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic']

# Key fields to extract
key_fields = [
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
    'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
    'clinvar_clnsig', 'clinvar_trait', 'clinvar_OMIM_id',
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'gnomAD4.1_joint_POPMAX_AF', 'HGMD_CLASS', 'HGMD_PHEN'
]

csq_format = None
field_indices = {}
plp_variants = []
total_count = 0

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('##INFO=<ID=CSQ'):
            match = re.search(r'Format: ([^"]+)', line)
            if match:
                csq_format = match.group(1).split('|')
                for i, field in enumerate(csq_format):
                    field_indices[field] = i
            fout.write(line)
            continue

        if line.startswith('#'):
            fout.write(line)
            continue

        total_count += 1
        cols = line.strip().split('\t')
        chrom, pos, vid, ref, alt = cols[0:5]
        info = cols[7]

        # Check for ClinVar P/LP in CSQ
        csq_match = re.search(r'CSQ=([^;]+)', info)
        if not csq_match:
            continue

        csq_data = csq_match.group(1)
        is_plp = False
        csq_values = {}

        for transcript in csq_data.split(','):
            values = transcript.split('|')

            # Check clinvar_clnsig
            clnsig_idx = field_indices.get('clinvar_clnsig', -1)
            if clnsig_idx >= 0 and clnsig_idx < len(values):
                clnsig = values[clnsig_idx]
                if any(kw in clnsig for kw in plp_keywords):
                    is_plp = True
                    # Extract values from this transcript
                    for field in key_fields:
                        idx = field_indices.get(field, -1)
                        if idx >= 0 and idx < len(values):
                            csq_values[field] = values[idx] if values[idx] else '.'
                    break

        if is_plp:
            fout.write(line)

            # Parse sample genotypes
            fmt = cols[8].split(':') if len(cols) > 8 else []
            samples = []
            for sample_idx in range(9, min(12, len(cols))):
                sample_data = cols[sample_idx].split(':')
                sample_dict = {}
                for i, f in enumerate(fmt):
                    sample_dict[f] = sample_data[i] if i < len(sample_data) else '.'
                samples.append(sample_dict)

            # Determine inheritance
            inheritance = '.'
            if len(samples) >= 3:
                gt_p = samples[0].get('GT', '.')
                gt_f = samples[1].get('GT', '.')
                gt_m = samples[2].get('GT', '.')
                if '1' in gt_p:
                    if gt_f in ['0/0', '0|0'] and gt_m in ['0/0', '0|0']:
                        inheritance = 'de_novo'
                    elif gt_p in ['1/1', '1|1'] and '1' in gt_f and '1' in gt_m:
                        inheritance = 'AR_hom'
                    elif '1' in gt_f and '1' not in gt_m:
                        inheritance = 'AD_paternal'
                    elif '1' in gt_m and '1' not in gt_f:
                        inheritance = 'AD_maternal'

            plp_variants.append({
                'CHROM': chrom,
                'POS': pos,
                'REF': ref,
                'ALT': alt,
                f'GT_{proband_id}': samples[0].get('GT', '.') if samples else '.',
                f'GT_{father_id}': samples[1].get('GT', '.') if len(samples) > 1 else '.',
                f'GT_{mother_id}': samples[2].get('GT', '.') if len(samples) > 2 else '.',
                'Inheritance': inheritance,
                **csq_values
            })

# Write TSV
if plp_variants:
    columns = list(plp_variants[0].keys())
    with open(output_tsv, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in plp_variants:
            f.write('\t'.join(str(row.get(c, '.')) for c in columns) + '\n')

print(f"  ClinVar P/LP extraction:")
print(f"    Total variants scanned: {total_count}")
print(f"    P/LP variants found: {len(plp_variants)}")
if plp_variants:
    print(f"    Output VCF: {output_vcf}")
    print(f"    Output TSV: {output_tsv}")
PYEOF

if [[ -f "$CLINVAR_PLP_VCF" && -s "$CLINVAR_PLP_VCF" ]]; then
    bgzip -f "$CLINVAR_PLP_VCF"
    tabix -f -p vcf "${CLINVAR_PLP_VCF}.gz"
    CLINVAR_PLP_COUNT=$(zcat "${CLINVAR_PLP_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
else
    CLINVAR_PLP_COUNT=0
fi

echo ""
echo "  ClinVar P/LP Summary: $CLINVAR_PLP_COUNT variants extracted"

STEP5B_END=$(date +%s)
STEP5B_TIME=$((STEP5B_END - STEP5B_START))
echo -e "5B\tVEP FULL (GQ10) + ClinVar\t${STEP5B_TIME}" >> "$TIMING_FILE"
echo "Step 5B completed in ${STEP5B_TIME} seconds"

echo ""
echo "╔═══════════════════════════════════════════════════════════════════════════╗"
echo "║                      VEP FULL 後の3パス分岐                               ║"
echo "║  パス1: Exomiser (AFフィルタなし)                                         ║"
echo "║  パス2: AFフィルタ → Slivar → Excel                                       ║"
echo "║  パス3: GQ10 ClinVar P/LP (既に完了)                                      ║"
echo "╚═══════════════════════════════════════════════════════════════════════════╝"

#===============================================================================
# Step 6A: Exomiser (AFフィルタなし - 全バリアントで優先順位付け)
#===============================================================================
echo ""
echo "=== Step 6A: Exomiser (AFフィルタなし) ==="
STEP6A_START=$(date +%s)

conda activate exomiser

HPO_YAML=$(echo "$HPO_TERMS" | sed "s/,/', '/g" | sed "s/^/['/;s/$/']/" )

cat > "$OUTPUT_DIR/exomiser/analysis.yml" << EXOYML
analysis:
    genomeAssembly: hg38
    vcf: $VEP_FULL_VCF
    ped: $PED_FILE
    proband: "$PROBAND_ID"
    hpoIds: $HPO_YAML
    analysisMode: PASS_ONLY
    inheritanceModes: {
        AUTOSOMAL_DOMINANT: 0.1,
        AUTOSOMAL_RECESSIVE_COMP_HET: 2.0,
        AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1,
        X_DOMINANT: 0.1,
        X_RECESSIVE_COMP_HET: 2.0,
        X_RECESSIVE_HOM_ALT: 0.1,
        MITOCHONDRIAL: 0.2
    }
    frequencySources: [
        THOUSAND_GENOMES, TOPMED, UK10K,
        ESP_AFRICAN_AMERICAN, ESP_EUROPEAN_AMERICAN, ESP_ALL,
        EXAC_AFRICAN_INC_AFRICAN_AMERICAN, EXAC_AMERICAN, EXAC_SOUTH_ASIAN,
        EXAC_EAST_ASIAN, EXAC_FINNISH, EXAC_NON_FINNISH_EUROPEAN, EXAC_OTHER,
        GNOMAD_E_AFR, GNOMAD_E_AMR, GNOMAD_E_EAS, GNOMAD_E_FIN,
        GNOMAD_E_NFE, GNOMAD_E_OTH, GNOMAD_E_SAS,
        GNOMAD_G_AFR, GNOMAD_G_AMR, GNOMAD_G_EAS, GNOMAD_G_FIN,
        GNOMAD_G_NFE, GNOMAD_G_OTH, GNOMAD_G_SAS
    ]
    pathogenicitySources: [REVEL, MVP, POLYPHEN, MUTATION_TASTER, SIFT]
    steps: [
        {variantEffectFilter: {
            remove: [
                FIVE_PRIME_UTR_EXON_VARIANT, FIVE_PRIME_UTR_INTRON_VARIANT,
                THREE_PRIME_UTR_EXON_VARIANT, THREE_PRIME_UTR_INTRON_VARIANT,
                NON_CODING_TRANSCRIPT_EXON_VARIANT, NON_CODING_TRANSCRIPT_INTRON_VARIANT,
                CODING_TRANSCRIPT_INTRON_VARIANT, UPSTREAM_GENE_VARIANT,
                DOWNSTREAM_GENE_VARIANT, INTERGENIC_VARIANT, REGULATORY_REGION_VARIANT
            ]
        }},
        {frequencyFilter: {maxFrequency: 1.0}},
        {pathogenicityFilter: {keepNonPathogenic: true}},
        {inheritanceFilter: {}},
        {omimPrioritiser: {}},
        {hiPhivePrioritiser: {}}
    ]
outputOptions:
    outputContributingVariantsOnly: false
    numGenes: 50
    outputFormats: [HTML, TSV_GENE, TSV_VARIANT, JSON, VCF]
    outputPrefix: $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser
EXOYML

# Run Exomiser from its directory (required for proper execution)
pushd "$EXOMISER_DIR" > /dev/null
java -Xms4g -Xmx16g -jar exomiser-cli-14.0.2.jar \
    --analysis "$OUTPUT_DIR/exomiser/analysis.yml" \
    --spring.config.location="$EXOMISER_DIR/application.properties" 2>&1 | tail -20
popd > /dev/null

EXOMISER_GENES="$OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.genes.tsv"
if [[ -f "$EXOMISER_GENES" ]]; then
    EXOMISER_TOP=$(head -6 "$EXOMISER_GENES" | tail -5 | awk -F'\t' '{print "    " NR ". " $2 " (score: " $6 ")"}')
    echo ""
    echo "  Top 5 candidate genes:"
    echo "$EXOMISER_TOP"
fi

STEP6A_END=$(date +%s)
STEP6A_TIME=$((STEP6A_END - STEP6A_START))
echo -e "6A\tExomiser\t${STEP6A_TIME}" >> "$TIMING_FILE"
echo ""
echo "Step 6A completed in ${STEP6A_TIME} seconds"

#===============================================================================
# Step 6B: AF Filtering (レアバリアント抽出)
#===============================================================================
echo ""
echo "=== Step 6B: AF Filtering (gnomAD < 0.01, nhomalt < 1, Regeneron < 0.01) ==="
STEP6B_START=$(date +%s)

AF_FILTERED_VCF="$OUTPUT_DIR/vep/trio_af_filtered.vcf"
AF_FILTER_LOG="$OUTPUT_DIR/qc/vcf/af_filter_verification.log"

python3 << PYEOF
import gzip
import re

input_vcf = "$VEP_FULL_VCF"
output_vcf = "$AF_FILTERED_VCF"
log_file = "$AF_FILTER_LOG"

# AFフィルタ条件
filter_conditions = {
    'gnomAD4.1_joint_POPMAX_AF': {'threshold': 0.01, 'op': '<'},
    'gnomAD4.1_joint_nhomalt': {'threshold': 1, 'op': '<'},
    'RegeneronME_ALL_AF': {'threshold': 0.01, 'op': '<'}
}

csq_fields = []
csq_indices = {}
total_count = 0
passed_count = 0

filter_reasons = {k: 0 for k in filter_conditions}
no_csq_count = 0
filtered_examples = []

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('##INFO=<ID=CSQ'):
            desc_start = line.find('Format: ') + 8
            desc_end = line.find('">')
            csq_fields = line[desc_start:desc_end].split('|')
            for i, field in enumerate(csq_fields):
                if field in filter_conditions:
                    csq_indices[field] = i
            fout.write(line)
            continue

        if line.startswith('#'):
            fout.write(line)
            continue

        total_count += 1
        cols = line.strip().split('\t')
        chrom, pos, vid, ref, alt = cols[0:5]
        info = cols[7]

        csq_data = None
        for part in info.split(';'):
            if part.startswith('CSQ='):
                csq_data = part[4:]
                break

        if not csq_data:
            fout.write(line)
            passed_count += 1
            no_csq_count += 1
            continue

        keep_variant = True
        filter_reason = None
        filter_value = None

        for transcript in csq_data.split(','):
            values = transcript.split('|')
            for field, cond in filter_conditions.items():
                if field not in csq_indices:
                    continue
                idx = csq_indices[field]
                if idx >= len(values):
                    continue
                val = values[idx]
                if val and val != '.' and val != '':
                    try:
                        float_val = float(val)
                        threshold = cond['threshold']
                        # Check if value >= threshold (should filter out)
                        if float_val >= threshold:
                            keep_variant = False
                            filter_reason = field
                            filter_value = float_val
                            filter_reasons[field] += 1
                            break
                    except ValueError:
                        pass
            if not keep_variant:
                break

        if keep_variant:
            fout.write(line)
            passed_count += 1
        else:
            if len(filtered_examples) < 10:
                filtered_examples.append(f"{chrom}:{pos} {ref}>{alt} filtered by {filter_reason}={filter_value:.6f}")

print(f"")
print(f"AF Filtering Results:")
print(f"  Total input variants: {total_count}")
print(f"  Passed variants: {passed_count}")
print(f"  Removed: {total_count - passed_count} ({(total_count - passed_count) / total_count * 100:.1f}%)")
print(f"")
print(f"  Filter breakdown:")
print(f"    gnomAD4.1_joint_POPMAX_AF >= 0.01: {filter_reasons['gnomAD4.1_joint_POPMAX_AF']}")
print(f"    gnomAD4.1_joint_nhomalt >= 1: {filter_reasons['gnomAD4.1_joint_nhomalt']}")
print(f"    RegeneronME_ALL_AF >= 0.01: {filter_reasons['RegeneronME_ALL_AF']}")
print(f"    No CSQ annotation (kept): {no_csq_count}")

# Write log file
with open(log_file, 'w') as f:
    f.write("=== AF Filter Verification Log ===\n\n")
    f.write(f"Input: {input_vcf}\n")
    f.write(f"Output: {output_vcf}\n\n")
    f.write(f"Filter criteria:\n")
    for field, cond in filter_conditions.items():
        f.write(f"  {field} {cond['op']} {cond['threshold']}\n")
    f.write(f"\nResults:\n")
    f.write(f"  Total: {total_count}\n")
    f.write(f"  Passed: {passed_count}\n")
    f.write(f"\nExamples of filtered variants:\n")
    for ex in filtered_examples:
        f.write(f"  {ex}\n")
PYEOF

bgzip -f "$AF_FILTERED_VCF"
tabix -f -p vcf "${AF_FILTERED_VCF}.gz"

VARIANTS_AF=$(bcftools view -H "${AF_FILTERED_VCF}.gz" 2>/dev/null | wc -l)
echo ""
echo "  Final: $VARIANTS_VEP -> $VARIANTS_AF variants (after AF filter)"

STEP6B_END=$(date +%s)
STEP6B_TIME=$((STEP6B_END - STEP6B_START))
echo -e "6B\tAF Filtering\t${STEP6B_TIME}" >> "$TIMING_FILE"
echo "Step 6B completed in ${STEP6B_TIME} seconds"

#===============================================================================
# Step 7: Slivar Inheritance Analysis
#===============================================================================
echo ""
echo "=== Step 7: Slivar Inheritance Analysis ==="
STEP7_START=$(date +%s)

conda activate slivar_env

SLIVAR_DIR="$OUTPUT_DIR/slivar"
AF_FILTERED_VCF_GZ="${AF_FILTERED_VCF}.gz"

echo "  Input: $AF_FILTERED_VCF_GZ ($VARIANTS_AF variants)"

# De novo
echo "  Running de novo detection..."
slivar expr \
    --vcf "$AF_FILTERED_VCF_GZ" \
    --ped "$PED_FILE" \
    -g "$SLIVAR_GNOMAD" \
    --js "$SLIVAR_JS" \
    --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
    --trio "denovo:denovo(kid, mom, dad)" \
    --pass-only \
    -o "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf" 2>/dev/null || true

if [[ -f "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf" ]]; then
    bgzip -f "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf"
    tabix -f -p vcf "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf.gz"
    DENOVO_COUNT=$(zcat "$SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf.gz" 2>/dev/null | grep -vc "^#" || echo 0)
else
    DENOVO_COUNT=0
fi

# AR Homozygous
echo "  Running AR homozygous detection..."
slivar expr \
    --vcf "$AF_FILTERED_VCF_GZ" \
    --ped "$PED_FILE" \
    -g "$SLIVAR_GNOMAD" \
    --js "$SLIVAR_JS" \
    --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
    --trio "ar_hom:recessive(kid, mom, dad)" \
    --pass-only \
    -o "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf" 2>/dev/null || true

if [[ -f "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf" ]]; then
    bgzip -f "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf"
    tabix -f -p vcf "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf.gz"
    AR_HOMO_COUNT=$(zcat "$SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf.gz" 2>/dev/null | grep -vc "^#" || echo 0)
else
    AR_HOMO_COUNT=0
fi

# Compound heterozygous
echo "  Running compound heterozygous detection..."
slivar compound-hets \
    --vcf "$AF_FILTERED_VCF_GZ" \
    --ped "$PED_FILE" \
    -o "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf" 2>/dev/null || true

if [[ -f "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf" ]]; then
    bgzip -f "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf"
    tabix -f -p vcf "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf.gz"
    COMP_HET_COUNT=$(zcat "$SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf.gz" 2>/dev/null | grep -vc "^#" || echo 0)
else
    COMP_HET_COUNT=0
fi

# X-linked
echo "  Running X-linked detection..."
slivar expr \
    --vcf "$AF_FILTERED_VCF_GZ" \
    --ped "$PED_FILE" \
    -g "$SLIVAR_GNOMAD" \
    --js "$SLIVAR_JS" \
    --info "variant.FILTER == 'PASS' || variant.FILTER == '.'" \
    --trio "x_linked:x_linked_recessive(kid, mom, dad)" \
    --pass-only \
    -o "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf" 2>/dev/null || true

if [[ -f "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf" ]]; then
    bgzip -f "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf"
    tabix -f -p vcf "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf.gz"
    X_LINKED_COUNT=$(zcat "$SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf.gz" 2>/dev/null | grep -vc "^#" || echo 0)
else
    X_LINKED_COUNT=0
fi

echo ""
echo "  Slivar Inheritance Results:"
echo "    De novo:         $DENOVO_COUNT"
echo "    AR Homozygous:   $AR_HOMO_COUNT"
echo "    Compound Het:    $COMP_HET_COUNT"
echo "    X-linked:        $X_LINKED_COUNT"

STEP7_END=$(date +%s)
STEP7_TIME=$((STEP7_END - STEP7_START))
echo -e "7\tSlivar\t${STEP7_TIME}" >> "$TIMING_FILE"
echo ""
echo "Step 7 completed in ${STEP7_TIME} seconds"

#===============================================================================
# Step 8: VEP to Excel (カラーマーカー付き)
#===============================================================================
echo ""
echo "=== Step 8: VEP to Excel (カラーマーカー付き) ==="
STEP8_START=$(date +%s)

EXCEL_DIR="$OUTPUT_DIR/excel"

python3 << PYEOF
import gzip
import re
import os

try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Border, Side, Alignment
    from openpyxl.utils import get_column_letter
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False
    print("  Warning: openpyxl not installed, generating TSV only")

input_vcf = "${AF_FILTERED_VCF}.gz"
output_dir = "$EXCEL_DIR"
proband_id = "$PROBAND_ID"
father_id = "$FATHER_ID"
mother_id = "$MOTHER_ID"

# Color definitions
COLOR_RED = "FFCCCB"      # ClinVar P/LP
COLOR_ORANGE = "FFD699"   # SpliceAI >= 0.7
COLOR_PURPLE = "E6CCFF"   # AlphaMissense >= 0.9

# Key CSQ fields to extract
key_fields = [
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'EXON', 'INTRON',
    'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position', 'Protein_position',
    'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_nhomalt', 'RegeneronME_ALL_AF',
    'clinvar_clnsig', 'clinvar_trait', 'MANE_SELECT', 'BIOTYPE',
    'HGMD_CLASS', 'HGMD_PHEN', 'HGMD_RANKSCORE'
]

csq_format = None
field_indices = {}

rows = []
denovo_rows = []
clinvar_rows = []
spliceai_rows = []
alphamissense_rows = []
high_impact_rows = []

with gzip.open(input_vcf, 'rt') as f_in:
    for line in f_in:
        if line.startswith('##INFO=<ID=CSQ'):
            match = re.search(r'Format: ([^"]+)', line)
            if match:
                csq_format = match.group(1).split('|')
                for i, field in enumerate(csq_format):
                    field_indices[field] = i
            continue

        if line.startswith('#'):
            continue

        cols = line.strip().split('\t')
        chrom, pos, vid, ref, alt, qual, filt = cols[0:7]
        info = cols[7]

        # Parse sample genotypes
        fmt = cols[8].split(':') if len(cols) > 8 else []
        samples = []
        for sample_idx in range(9, min(12, len(cols))):
            sample_data = cols[sample_idx].split(':')
            sample_dict = {}
            for i, f in enumerate(fmt):
                sample_dict[f] = sample_data[i] if i < len(sample_data) else '.'
            samples.append(sample_dict)

        # Calculate VAF for proband
        vaf_proband = '.'
        if samples and 'AD' in samples[0]:
            ad = samples[0]['AD']
            if ad != '.' and ',' in ad:
                try:
                    ad_parts = [int(x) for x in ad.split(',')]
                    total = sum(ad_parts)
                    if total > 0 and len(ad_parts) > 1:
                        vaf_proband = f"{ad_parts[1] / total:.3f}"
                except:
                    pass

        # Determine inheritance
        inheritance = '.'
        is_denovo = False
        if len(samples) >= 3:
            gt_p = samples[0].get('GT', '.')
            gt_f = samples[1].get('GT', '.')
            gt_m = samples[2].get('GT', '.')

            if '1' in gt_p:
                if gt_f in ['0/0', '0|0'] and gt_m in ['0/0', '0|0']:
                    inheritance = 'de_novo'
                    is_denovo = True
                elif gt_p in ['1/1', '1|1']:
                    if '1' in gt_f and '1' in gt_m:
                        inheritance = 'AR_hom'
                elif gt_p in ['0/1', '0|1', '1/0', '1|0']:
                    if '1' in gt_f and '1' not in gt_m:
                        inheritance = 'AD_paternal'
                    elif '1' in gt_m and '1' not in gt_f:
                        inheritance = 'AD_maternal'
                    elif '1' in gt_f and '1' in gt_m:
                        inheritance = 'AR_comp_het?'

        # Extract CSQ fields
        csq_values = {f: '.' for f in key_fields}
        csq_match = re.search(r'CSQ=([^;]+)', info)
        if csq_match and csq_format:
            csq_annotations = csq_match.group(1).split(',')
            selected_csq = None

            for csq in csq_annotations:
                parts = csq.split('|')
                pick_idx = field_indices.get('PICK', -1)
                if pick_idx >= 0 and pick_idx < len(parts) and parts[pick_idx] == '1':
                    selected_csq = parts
                    break

            if selected_csq is None:
                selected_csq = csq_annotations[0].split('|')

            for field in key_fields:
                idx = field_indices.get(field, -1)
                if idx >= 0 and idx < len(selected_csq):
                    csq_values[field] = selected_csq[idx] if selected_csq[idx] else '.'

        # Determine color/flag
        flags = []
        color = None

        # Check ClinVar P/LP
        clinvar_sig = csq_values.get('clinvar_clnsig', '.')
        if 'Pathogenic' in clinvar_sig or 'Likely_pathogenic' in clinvar_sig:
            flags.append('ClinVar_P/LP')
            color = COLOR_RED

        # Check SpliceAI >= 0.7
        spliceai_max = 0
        for field in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
            val = csq_values.get(field, '.')
            if val != '.' and val != '':
                try:
                    spliceai_max = max(spliceai_max, float(val))
                except:
                    pass
        if spliceai_max >= 0.7:
            flags.append('SpliceAI>=0.7')
            if color is None:
                color = COLOR_ORANGE

        # Check AlphaMissense >= 0.9
        am_score = csq_values.get('AlphaMissense_score', '.')
        if am_score != '.' and am_score != '':
            try:
                if float(am_score) >= 0.9:
                    flags.append('AM>=0.9')
                    if color is None:
                        color = COLOR_PURPLE
            except:
                pass

        flag_str = '|'.join(flags) if flags else '.'

        # Build row
        row = {
            'CHROM': chrom,
            'POS': pos,
            'REF': ref,
            'ALT': alt,
            'QUAL': qual,
            'FILTER': filt,
            f'GT_{proband_id}': samples[0].get('GT', '.') if samples else '.',
            f'AD_{proband_id}': samples[0].get('AD', '.') if samples else '.',
            f'DP_{proband_id}': samples[0].get('DP', '.') if samples else '.',
            f'GQ_{proband_id}': samples[0].get('GQ', '.') if samples else '.',
            f'GT_{father_id}': samples[1].get('GT', '.') if len(samples) > 1 else '.',
            f'GT_{mother_id}': samples[2].get('GT', '.') if len(samples) > 2 else '.',
            'VAF_Proband': vaf_proband,
            'Inheritance': inheritance,
            'FLAG': flag_str,
        }

        for field in key_fields:
            row[field] = csq_values.get(field, '.')

        row['_color'] = color
        rows.append(row)

        # Subset categorization
        if is_denovo:
            denovo_rows.append(row)
        if 'ClinVar_P/LP' in flags:
            clinvar_rows.append(row)
        if 'SpliceAI>=0.7' in flags:
            spliceai_rows.append(row)
        if 'AM>=0.9' in flags:
            alphamissense_rows.append(row)
        if csq_values.get('IMPACT', '') == 'HIGH':
            high_impact_rows.append(row)

# Write TSV
columns = list(rows[0].keys()) if rows else []
columns = [c for c in columns if not c.startswith('_')]

tsv_file = os.path.join(output_dir, f"{proband_id}_variants.tsv")
with open(tsv_file, 'w') as f:
    f.write('\t'.join(columns) + '\n')
    for row in rows:
        f.write('\t'.join(str(row.get(c, '.')) for c in columns) + '\n')
print(f"  Written: {tsv_file} ({len(rows)} variants)")

# Write subset TSVs
subsets = [
    ('denovo', denovo_rows),
    ('clinvar_pathogenic', clinvar_rows),
    ('spliceai_high', spliceai_rows),
    ('alphamissense_high', alphamissense_rows),
    ('high_impact', high_impact_rows),
]

for name, subset_rows in subsets:
    if subset_rows:
        subset_file = os.path.join(output_dir, f"{proband_id}_{name}.tsv")
        with open(subset_file, 'w') as f:
            f.write('\t'.join(columns) + '\n')
            for row in subset_rows:
                f.write('\t'.join(str(row.get(c, '.')) for c in columns) + '\n')
        print(f"  Written: {subset_file} ({len(subset_rows)} variants)")

# Write Excel if openpyxl available
if HAS_OPENPYXL and rows:
    xlsx_file = os.path.join(output_dir, f"{proband_id}_variants.xlsx")
    wb = Workbook()
    ws = wb.active
    ws.title = "Variants"

    # Header style
    header_font = Font(bold=True)
    header_fill = PatternFill(start_color="CCCCCC", end_color="CCCCCC", fill_type="solid")
    thin_border = Border(
        left=Side(style='thin', color='CCCCCC'),
        right=Side(style='thin', color='CCCCCC'),
        top=Side(style='thin', color='CCCCCC'),
        bottom=Side(style='thin', color='CCCCCC')
    )

    # Write header
    for col_idx, col_name in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        cell.font = header_font
        cell.fill = header_fill
        cell.border = thin_border

    # Write data with color
    for row_idx, row in enumerate(rows, 2):
        color = row.get('_color')
        row_fill = PatternFill(start_color=color, end_color=color, fill_type="solid") if color else None

        for col_idx, col_name in enumerate(columns, 1):
            cell = ws.cell(row=row_idx, column=col_idx, value=row.get(col_name, '.'))
            cell.border = thin_border
            if row_fill:
                cell.fill = row_fill

    # Freeze header row
    ws.freeze_panes = 'A2'

    # Auto-filter
    ws.auto_filter.ref = ws.dimensions

    # Adjust column widths
    for col_idx, col_name in enumerate(columns, 1):
        max_len = len(col_name)
        for row in rows[:100]:
            val = str(row.get(col_name, ''))
            max_len = max(max_len, min(len(val), 40))
        ws.column_dimensions[get_column_letter(col_idx)].width = max_len + 2

    wb.save(xlsx_file)
    print(f"  Written: {xlsx_file} (with color markers)")

print("")
print("  Summary:")
print(f"    Total variants: {len(rows)}")
print(f"    ClinVar P/LP (red): {len(clinvar_rows)}")
print(f"    SpliceAI >= 0.7 (orange): {len(spliceai_rows)}")
print(f"    AlphaMissense >= 0.9 (purple): {len(alphamissense_rows)}")
print(f"    De novo: {len(denovo_rows)}")
print(f"    HIGH impact: {len(high_impact_rows)}")
PYEOF

STEP8_END=$(date +%s)
STEP8_TIME=$((STEP8_END - STEP8_START))
echo -e "8\tExcel出力\t${STEP8_TIME}" >> "$TIMING_FILE"
echo ""
echo "Step 8 completed in ${STEP8_TIME} seconds"

#===============================================================================
# Step 9: CNVkit (CNV Analysis)
#===============================================================================
echo ""
echo "=== Step 9: CNVkit (CNV Analysis) ==="
STEP9_START=$(date +%s)

conda activate cnvkit

CNVKIT_DIR="$OUTPUT_DIR/cnvkit"
mkdir -p "$CNVKIT_DIR"/{segments,calls,vcf,vep,plots}

# Control BAMs
CTR_DIR="/home/user/NGS/work/ctr/bam"
CTR_BAMS=$(ls $CTR_DIR/Macro_t2m_*.bqsr.bam 2>/dev/null | head -9 | tr '\n' ' ')

if [[ -n "$CTR_BAMS" ]]; then
    echo "  Using control BAMs for reference..."

    # Run CNVkit batch for each sample
    for SAMPLE in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        echo "  Processing $SAMPLE..."
        cnvkit.py batch "$OUTPUT_DIR/bam/${SAMPLE}.bam" \
            -n $CTR_BAMS \
            -m wgs \
            -f "$REF" \
            -d "$CNVKIT_DIR/segments" \
            --scatter --diagram \
            -p 4 2>/dev/null || true
    done

    # Move plots
    mv "$CNVKIT_DIR/segments"/*.png "$CNVKIT_DIR/plots/" 2>/dev/null || true
    mv "$CNVKIT_DIR/segments"/*.pdf "$CNVKIT_DIR/plots/" 2>/dev/null || true

    # CNV calling
    for CNS_FILE in "$CNVKIT_DIR/segments"/*.cns; do
        if [[ -f "$CNS_FILE" ]]; then
            SAMPLE_NAME=$(basename "$CNS_FILE" .cns)
            cnvkit.py call "$CNS_FILE" -o "$CNVKIT_DIR/calls/${SAMPLE_NAME}.call.cns" 2>/dev/null || true
        fi
    done

    echo "  CNVkit analysis completed"
else
    echo "  Warning: No control BAMs found, skipping CNVkit"
fi

STEP9_END=$(date +%s)
STEP9_TIME=$((STEP9_END - STEP9_START))
echo -e "9\tCNVkit\t${STEP9_TIME}" >> "$TIMING_FILE"
echo "Step 9 completed in ${STEP9_TIME} seconds"

#===============================================================================
# Step 10: MultiQC
#===============================================================================
echo ""
echo "=== Step 10: MultiQC ==="
STEP10_START=$(date +%s)

conda activate wes

multiqc \
    "$OUTPUT_DIR/qc/fastqc_raw" \
    "$OUTPUT_DIR/qc/fastqc_clean" \
    "$OUTPUT_DIR/fastp" \
    "$OUTPUT_DIR/qc/bam" \
    -o "$OUTPUT_DIR/qc/multiqc" \
    -n trio_multiqc_report \
    --force 2>/dev/null

STEP10_END=$(date +%s)
STEP10_TIME=$((STEP10_END - STEP10_START))
echo -e "10\tMultiQC\t${STEP10_TIME}" >> "$TIMING_FILE"
echo "Step 10 completed in ${STEP10_TIME} seconds"

#===============================================================================
# Pipeline Summary
#===============================================================================
PIPELINE_END=$(date +%s)
PIPELINE_TOTAL=$((PIPELINE_END - PIPELINE_START))

echo ""
echo "==============================================================================="
echo " PIPELINE COMPLETED"
echo "==============================================================================="
echo "Total time: $((PIPELINE_TOTAL / 3600))h $((PIPELINE_TOTAL % 3600 / 60))m $((PIPELINE_TOTAL % 60))s"
echo ""
echo "Key outputs:"
echo "  VEP FULL (GQ20): $VEP_FULL_VCF"
echo "  VEP FULL (GQ10): $GQ10_VEP_VCF"
echo "  ClinVar P/LP:    $OUTPUT_DIR/clinvar/${PROBAND_ID}_clinvar_PLP.tsv"
echo "  AF Filtered:     ${AF_FILTERED_VCF}.gz"
echo "  Exomiser:        $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.html"
echo "  Excel:           $OUTPUT_DIR/excel/${PROBAND_ID}_variants.xlsx"
echo "  Slivar:          $OUTPUT_DIR/slivar/"
echo "  CNVkit:          $OUTPUT_DIR/cnvkit/"
echo "  MultiQC:         $OUTPUT_DIR/qc/multiqc/trio_multiqc_report.html"
echo ""
echo "Variant counts:"
echo "  Merged:          $VARIANTS_MERGED"
echo "  GQ20 Quality:    $VARIANTS_QUALITY_GQ20"
echo "  GQ10 Quality:    $VARIANTS_QUALITY_GQ10"
echo "  VEP FULL (GQ20): $VARIANTS_VEP"
echo "  AF filtered:     $VARIANTS_AF"
echo "  ClinVar P/LP:    $CLINVAR_PLP_COUNT (from GQ10 path)"
echo ""
echo "Slivar results:"
echo "  De novo:         $DENOVO_COUNT"
echo "  AR Homo:         $AR_HOMO_COUNT"
echo "  Compound Het:    $COMP_HET_COUNT"
echo "  X-linked:        $X_LINKED_COUNT"
echo "==============================================================================="

# Write summary file
cat > "$SUMMARY_FILE" << SUMMARY
================================================================================
 TRIO ANALYSIS PIPELINE v2 SUMMARY (Dual-Tier: GQ20 + GQ10)
================================================================================

Proband: $PROBAND_ID
Father:  $FATHER_ID
Mother:  $MOTHER_ID
HPO:     $HPO_TERMS

Started:  $(date -d @$PIPELINE_START '+%Y-%m-%d %H:%M:%S')
Finished: $(date -d @$PIPELINE_END '+%Y-%m-%d %H:%M:%S')
Total:    $((PIPELINE_TOTAL / 3600))h $((PIPELINE_TOTAL % 3600 / 60))m $((PIPELINE_TOTAL % 60))s

================================================================================
 VARIANT FILTERING SUMMARY
================================================================================

Step     Filter                     Variants
-------  -------------------------  ----------
3        GLnexus merge              $VARIANTS_MERGED
4a       GQ20 + Quality             $VARIANTS_QUALITY_GQ20 (メイン解析用)
4b       GQ10 + Quality             $VARIANTS_QUALITY_GQ10 (ClinVar P/LP用)
5        VEP FULL (GQ20)            $VARIANTS_VEP
5B       VEP FULL (GQ10)            $VARIANTS_QUALITY_GQ10
5B       ClinVar P/LP抽出           $CLINVAR_PLP_COUNT
6B       AF Filter (gnomAD<0.01)    $VARIANTS_AF

================================================================================
 CLINVAR P/LP (既知病原性変異 - GQ10パス)
================================================================================

  ClinVar P/LP variants: $CLINVAR_PLP_COUNT
  Output: $OUTPUT_DIR/clinvar/${PROBAND_ID}_clinvar_PLP.tsv

================================================================================
 SLIVAR INHERITANCE PATTERNS (AFフィルタ後)
================================================================================

  De novo:       $DENOVO_COUNT
  AR Homo:       $AR_HOMO_COUNT
  X-Linked:      $X_LINKED_COUNT
  Compound Het:  $COMP_HET_COUNT

================================================================================
SUMMARY

echo "Summary written to: $SUMMARY_FILE"
