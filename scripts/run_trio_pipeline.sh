#!/bin/bash
#===============================================================================
# Trio Analysis Pipeline: FASTQ to Exomiser + CNVkit + Excel Report
#
# Usage: ./run_trio_pipeline.sh <config_file>
#
# Config file format (TSV):
#   PROBAND_ID  sample_name  R1.fq.gz  R2.fq.gz
#   FATHER_ID   sample_name  R1.fq.gz  R2.fq.gz
#   MOTHER_ID   sample_name  R1.fq.gz  R2.fq.gz
#   OUTPUT_DIR  /path/to/output
#   PED_FILE    /path/to/pedigree.ped
#   HPO_TERMS   HP:0001250,HP:0001263,HP:0001252
#
# Pipeline Steps:
#   Step 1a-c: FastQC + fastp (QC)
#   Step 2:    Parabricks DeepVariant (GPU alignment + variant calling)
#   Step 3:    GLnexus (Joint genotyping)
#   Step 4:    DP/GQ dual-tier filtering (GQ10: loose, GQ20: strict)
#   Step 4b:   Quality filtering (no-call + Allele Balance) - both paths
#
#   === GQ10 Path (Loose - avoid missing known pathogenic) ===
#   Step 7:    ClinVar P/LP extraction + Full VEP annotation
#
#   === GQ20 Path (Strict - main analysis) ===
#   Step 5-6:  VEP gnomAD annotation + AF filtering (<0.01)
#   Step 8:    Full VEP annotation (dbNSFP + SpliceAI + HGMD)
#   Step 9:    Exomiser (Phenotype-based prioritization)
#   Step 10:   MultiQC (QC report aggregation)
#   Step 11:   CNVkit (CNV analysis)
#   Step 12:   Slivar Inheritance Analysis
#   Step 13:   VEP to Excel with Color Markers (P/LP=Red, SpliceAI>=0.7=Orange, AM>=0.9=Purple)
#
# Output:
#   - BAM, VCF, Exomiser HTML/TSV, CNVkit plots, Excel-ready TSV
#
# Estimated time: ~2-3 hours (WGS 30x, GPU)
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
VEP_CACHE="$HOME/.vep"
EXOMISER_DIR="/home/user/tools/exomiser/exomiser-cli-14.0.2"

# Parabricks version
PB_VERSION="4.6.0-1"

# Create output directories
mkdir -p "$OUTPUT_DIR"/{fastp,bam,gvcf,merged,vep,exomiser,cnvkit,slivar,excel,summary,qc/{fastqc_raw,fastqc_clean,bam,vcf}}

# Summary file
SUMMARY_FILE="$OUTPUT_DIR/summary/pipeline_summary.txt"
TIMING_FILE="$OUTPUT_DIR/summary/step_timing.tsv"

echo "==============================================================================="
echo " Trio Analysis Pipeline"
echo "==============================================================================="
echo "Proband: $PROBAND_ID"
echo "Father:  $FATHER_ID"
echo "Mother:  $MOTHER_ID"
echo "Output:  $OUTPUT_DIR"
echo "Started: $(date)"
echo "==============================================================================="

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

    # Extract key metrics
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
echo "Step 3 completed in ${STEP3_TIME} seconds"

#===============================================================================
# Step 4: Normalize and Filter (2-tier: GQ10 for ClinVar, GQ20 for main path)
#===============================================================================
echo ""
echo "=== Step 4: Normalize and Filter (DP>10, GQ>10/20 dual-tier) ==="
STEP4_START=$(date +%s)

# First normalize
NORMALIZED_VCF="$OUTPUT_DIR/merged/trio_normalized.vcf.gz"
bcftools norm -m -both -f "$REF" "$OUTPUT_DIR/merged/trio_merged.vcf.gz" 2>/dev/null | \
    bgzip -c > "$NORMALIZED_VCF"
tabix -p vcf "$NORMALIZED_VCF"

# GQ10 path (loose - for ClinVar P/LP to avoid missing known pathogenic)
echo "  Creating GQ10 path (loose filtering for ClinVar P/LP)..."
bcftools view -i 'MIN(FMT/DP)>10 && MIN(FMT/GQ)>10' "$NORMALIZED_VCF" -Oz -o "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz"
tabix -p vcf "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz"
VARIANTS_GQ10=$(bcftools view -H "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz" 2>/dev/null | wc -l)
echo "  GQ10 path: $VARIANTS_GQ10 variants (DP>10, GQ>10)"

# GQ20 path (strict - for main VEP path)
echo "  Creating GQ20 path (strict filtering for main analysis)..."
bcftools view -i 'MIN(FMT/DP)>10 && MIN(FMT/GQ)>20' "$NORMALIZED_VCF" -Oz -o "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz"
tabix -p vcf "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz"
VARIANTS_GQ20=$(bcftools view -H "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz" 2>/dev/null | wc -l)
echo "  GQ20 path: $VARIANTS_GQ20 variants (DP>10, GQ>20)"

bcftools stats "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz" > "$OUTPUT_DIR/qc/vcf/trio_filtered_GQ10_stats.txt" 2>/dev/null
bcftools stats "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz" > "$OUTPUT_DIR/qc/vcf/trio_filtered_GQ20_stats.txt" 2>/dev/null

rm -f "$NORMALIZED_VCF" "${NORMALIZED_VCF}.tbi"

STEP4_END=$(date +%s)
STEP4_TIME=$((STEP4_END - STEP4_START))
echo "Step 4 completed in ${STEP4_TIME} seconds"
echo "  Summary: Merged($VARIANTS_MERGED) -> GQ10($VARIANTS_GQ10) / GQ20($VARIANTS_GQ20)"

#===============================================================================
# Step 4b: Quality filters (no-call + Allele Balance) - Apply to both paths
#===============================================================================
echo ""
echo "=== Step 4b: Quality filters (no-call + Allele Balance) ==="
STEP4B_START=$(date +%s)

# Quality filter function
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

        for i in range(9, 12):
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

print(f"  [{label}] Quality filter: {total} -> {passed} variants")
print(f"       No-call filtered: {nocall_filtered}, AB filtered: {ab_filtered}")
PYEOF
}

# Apply to GQ10 path (for ClinVar P/LP)
echo "  Applying quality filter to GQ10 path..."
apply_quality_filter \
    "$OUTPUT_DIR/merged/trio_filtered_GQ10.vcf.gz" \
    "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf" \
    "GQ10"
bgzip -f "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf"
tabix -f -p vcf "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz"
VARIANTS_QUALITY_GQ10=$(bcftools view -H "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz" 2>/dev/null | wc -l)

# Apply to GQ20 path (for main VEP analysis)
echo "  Applying quality filter to GQ20 path..."
apply_quality_filter \
    "$OUTPUT_DIR/merged/trio_filtered_GQ20.vcf.gz" \
    "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf" \
    "GQ20"
bgzip -f "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf"
tabix -f -p vcf "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz"
VARIANTS_QUALITY_GQ20=$(bcftools view -H "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz" 2>/dev/null | wc -l)

# Also create legacy file name for compatibility
cp "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz" "$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz"
cp "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz.tbi" "$OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz.tbi"

bcftools stats "$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz" > "$OUTPUT_DIR/qc/vcf/trio_quality_filtered_GQ10_stats.txt" 2>/dev/null
bcftools stats "$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz" > "$OUTPUT_DIR/qc/vcf/trio_quality_filtered_GQ20_stats.txt" 2>/dev/null

echo ""
echo "  Step 4b Summary:"
echo "    GQ10 path: $VARIANTS_GQ10 -> $VARIANTS_QUALITY_GQ10 (for ClinVar P/LP extraction)"
echo "    GQ20 path: $VARIANTS_GQ20 -> $VARIANTS_QUALITY_GQ20 (for main VEP analysis)"

STEP4B_END=$(date +%s)
STEP4B_TIME=$((STEP4B_END - STEP4B_START))
echo "Step 4b completed in ${STEP4B_TIME} seconds"

#===============================================================================
# Step 5: VEP gnomAD annotation (using GQ20 strict path)
#===============================================================================
echo ""
echo "=== Step 5: VEP gnomAD annotation (GQ20 strict path) ==="
STEP5_START=$(date +%s)

source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_clean

# Use GQ20 path for main analysis
INPUT_FOR_VEP="$OUTPUT_DIR/merged/trio_quality_filtered_GQ20.vcf.gz"
VEP_GNOMAD_OUTPUT="$OUTPUT_DIR/vep/trio_gnomad.vcf"

echo "  Input: $INPUT_FOR_VEP ($VARIANTS_QUALITY_GQ20 variants)"

vep \
    --input_file "$INPUT_FOR_VEP" \
    --output_file "$VEP_GNOMAD_OUTPUT" \
    --vcf \
    --cache \
    --offline \
    --dir_cache "$VEP_CACHE" \
    --assembly GRCh38 \
    --force_overwrite \
    --symbol \
    --mane \
    --plugin dbNSFP,"$DBNSFP",gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_POPMAX_nhomalt,RegeneronME_ALL_AF \
    --fork 4

bgzip -c "$VEP_GNOMAD_OUTPUT" > "${VEP_GNOMAD_OUTPUT}.gz"
tabix -p vcf "${VEP_GNOMAD_OUTPUT}.gz"
rm -f "$VEP_GNOMAD_OUTPUT"

bcftools stats "${VEP_GNOMAD_OUTPUT}.gz" > "$OUTPUT_DIR/qc/vcf/trio_gnomad_stats.txt" 2>/dev/null
VARIANTS_GNOMAD=$(bcftools view -H "${VEP_GNOMAD_OUTPUT}.gz" 2>/dev/null | wc -l)
echo "Variants after VEP gnomAD: $VARIANTS_GNOMAD"

STEP5_END=$(date +%s)
STEP5_TIME=$((STEP5_END - STEP5_START))
echo "Step 5 completed in ${STEP5_TIME} seconds"

#===============================================================================
# Step 6: gnomAD AF filtering (AF < 0.01) with verification
#===============================================================================
echo ""
echo "=== Step 6: gnomAD AF filtering (AF < 0.01) ==="
STEP6_START=$(date +%s)

VEP_GNOMAD_GZ="${VEP_GNOMAD_OUTPUT}.gz"
GNOMAD_FILTERED_VCF="$OUTPUT_DIR/vep/trio_gnomad_filtered.vcf"
AF_FILTER_LOG="$OUTPUT_DIR/qc/vcf/af_filter_verification.log"

python3 << PYEOF
import gzip

input_vcf = "${VEP_GNOMAD_GZ}"
output_vcf = "${GNOMAD_FILTERED_VCF}"
log_file = "${AF_FILTER_LOG}"

target_fields = {
    'gnomAD4.1_joint_POPMAX_AF': 0.01,
    'gnomAD4.1_joint_POPMAX_nhomalt': 1,
    'RegeneronME_ALL_AF': 0.01
}

csq_fields = []
csq_indices = {}
filtered_count = 0
total_count = 0

# Track filtering reasons
filter_reasons = {
    'gnomAD4.1_joint_POPMAX_AF': 0,
    'gnomAD4.1_joint_POPMAX_nhomalt': 0,
    'RegeneronME_ALL_AF': 0
}
no_csq_count = 0
filtered_examples = []  # Store examples of filtered variants

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('##INFO=<ID=CSQ'):
            desc_start = line.find('Format: ') + 8
            desc_end = line.find('">')
            csq_fields = line[desc_start:desc_end].split('|')
            for i, field in enumerate(csq_fields):
                if field in target_fields:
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
            filtered_count += 1
            no_csq_count += 1
            continue

        keep_variant = True
        filter_reason = None
        filter_value = None

        for transcript in csq_data.split(','):
            values = transcript.split('|')
            for field, threshold in target_fields.items():
                if field not in csq_indices:
                    continue
                idx = csq_indices[field]
                if idx >= len(values):
                    continue
                val = values[idx]
                if val and val != '.' and val != '':
                    try:
                        float_val = float(val)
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
            filtered_count += 1
        else:
            # Store first 10 examples for verification
            if len(filtered_examples) < 10:
                filtered_examples.append(f"{chrom}:{pos} {ref}>{alt} filtered by {filter_reason}={filter_value:.6f}")

# Print summary
print(f"")
print(f"gnomAD AF filtering: {total_count} -> {filtered_count} variants")
print(f"  Removed: {total_count - filtered_count} variants ({(total_count - filtered_count) / total_count * 100:.1f}%)")
print(f"")
print(f"  Filter breakdown:")
print(f"    gnomAD4.1_joint_POPMAX_AF >= 0.01: {filter_reasons['gnomAD4.1_joint_POPMAX_AF']} variants")
print(f"    gnomAD4.1_joint_POPMAX_nhomalt >= 1: {filter_reasons['gnomAD4.1_joint_POPMAX_nhomalt']} variants")
print(f"    RegeneronME_ALL_AF >= 0.01: {filter_reasons['RegeneronME_ALL_AF']} variants")
print(f"    No CSQ annotation (kept): {no_csq_count} variants")
print(f"")

# Write verification log
with open(log_file, 'w') as f:
    f.write("=== AF Filter Verification Log ===\n\n")
    f.write(f"Input: {input_vcf}\n")
    f.write(f"Output: {output_vcf}\n\n")
    f.write(f"Filter criteria:\n")
    for field, threshold in target_fields.items():
        f.write(f"  {field} >= {threshold}\n")
    f.write(f"\nResults:\n")
    f.write(f"  Total input variants: {total_count}\n")
    f.write(f"  Passed variants: {filtered_count}\n")
    f.write(f"  Removed variants: {total_count - filtered_count}\n\n")
    f.write(f"Filter breakdown:\n")
    for field, count in filter_reasons.items():
        f.write(f"  {field}: {count}\n")
    f.write(f"\nExamples of filtered variants:\n")
    for ex in filtered_examples:
        f.write(f"  {ex}\n")

print(f"  Examples of filtered variants:")
for ex in filtered_examples[:5]:
    print(f"    {ex}")
if len(filtered_examples) > 5:
    print(f"    ... and {len(filtered_examples) - 5} more (see {log_file})")

PYEOF

bgzip -f "$GNOMAD_FILTERED_VCF"
tabix -f -p vcf "${GNOMAD_FILTERED_VCF}.gz"

bcftools stats "${GNOMAD_FILTERED_VCF}.gz" > "$OUTPUT_DIR/qc/vcf/trio_gnomad_filtered_stats.txt" 2>/dev/null
VARIANTS_AF=$(bcftools view -H "${GNOMAD_FILTERED_VCF}.gz" 2>/dev/null | wc -l)
echo ""
echo "Final: Variants after AF filter: $VARIANTS_AF (from $VARIANTS_GNOMAD)"

# Verification: Check that no common variants remain
echo ""
echo "=== AF Filter Verification ==="
COMMON_CHECK=$(zcat "${GNOMAD_FILTERED_VCF}.gz" 2>/dev/null | grep -v "^#" | head -1000 | grep -o "gnomAD4.1_joint_POPMAX_AF=[0-9.]*" | awk -F= '$2>=0.01' | wc -l)
if [ "$COMMON_CHECK" -eq 0 ]; then
    echo "  ✓ Verification PASSED: No variants with gnomAD AF >= 0.01 in first 1000 lines"
else
    echo "  ✗ WARNING: Found $COMMON_CHECK variants with gnomAD AF >= 0.01 in first 1000 lines"
fi

STEP6_END=$(date +%s)
STEP6_TIME=$((STEP6_END - STEP6_START))
echo ""
echo "Step 6 completed in ${STEP6_TIME} seconds"

#===============================================================================
# Step 7: ClinVar P/LP Extraction Pipeline (using GQ10 loose path)
#===============================================================================
echo ""
echo "=== Step 7: ClinVar P/LP Extraction Pipeline (GQ10 loose path) ==="
STEP7_START=$(date +%s)

CLINVAR_DIR="$OUTPUT_DIR/clinvar"
mkdir -p "$CLINVAR_DIR"

CLINVAR_VCF="/home/user/NGS/work/reference/clinvar/clinvar_latest_chr.vcf.gz"
# Use GQ10 path (loose filtering) to avoid missing known pathogenic variants
INPUT_FOR_CLINVAR="$OUTPUT_DIR/merged/trio_quality_filtered_GQ10.vcf.gz"
echo "  Using GQ10 path: $INPUT_FOR_CLINVAR ($VARIANTS_QUALITY_GQ10 variants)"
echo "  (Loose filtering to avoid missing known pathogenic variants)"

# === Step 7a: Annotate with ClinVar ===
echo ""
echo "  [7a] Annotating with ClinVar..."

CLINVAR_ANNOTATED="$CLINVAR_DIR/trio_clinvar_annotated.vcf.gz"

# Use bcftools annotate to add ClinVar INFO fields
bcftools annotate \
    -a "$CLINVAR_VCF" \
    -c INFO/CLNSIG,INFO/CLNDN,INFO/CLNREVSTAT,INFO/CLNVC,INFO/GENEINFO \
    -Oz -o "$CLINVAR_ANNOTATED" \
    "$INPUT_FOR_CLINVAR" 2>/dev/null

tabix -f -p vcf "$CLINVAR_ANNOTATED"

CLINVAR_TOTAL=$(bcftools view -H "$CLINVAR_ANNOTATED" 2>/dev/null | wc -l)
echo "    Total variants: $CLINVAR_TOTAL"

# === Step 7b: Filter P/LP variants ===
echo ""
echo "  [7b] Filtering Pathogenic/Likely_pathogenic variants..."

PLP_VCF="$CLINVAR_DIR/trio_clinvar_PLP.vcf"

python3 << PYEOF
import gzip
import re

input_vcf = "${CLINVAR_ANNOTATED}"
output_vcf = "${PLP_VCF}"

plp_keywords = ['Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic']
total = 0
plp_count = 0

with gzip.open(input_vcf, 'rt') as fin, open(output_vcf, 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            fout.write(line)
            continue

        total += 1
        cols = line.strip().split('\t')
        info = cols[7]

        # Check CLNSIG field
        clnsig_match = re.search(r'CLNSIG=([^;]+)', info)
        if clnsig_match:
            clnsig = clnsig_match.group(1)
            # Check if any P/LP keyword is present
            if any(kw in clnsig for kw in plp_keywords):
                fout.write(line)
                plp_count += 1

print(f"    ClinVar annotated: {total}")
print(f"    P/LP variants: {plp_count}")
PYEOF

if [[ -f "$PLP_VCF" && -s "$PLP_VCF" ]]; then
    bgzip -f "$PLP_VCF"
    tabix -f -p vcf "${PLP_VCF}.gz"
fi

PLP_COUNT=$(zcat "${PLP_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)
echo "    P/LP variants extracted: $PLP_COUNT"

# === Step 7c: Full VEP annotation on P/LP variants ===
echo ""
echo "  [7c] Running Full VEP on P/LP variants..."

PLP_VEP_OUTPUT="$CLINVAR_DIR/trio_clinvar_PLP_vep.vcf"

# HGMD Pro reference
HGMD_VCF="/data/extradrive2/NGS/reference/HGMD_Pro_2024.3_hg38.vcf.gz"

if [[ $PLP_COUNT -gt 0 ]]; then
    vep \
        --input_file "${PLP_VCF}.gz" \
        --output_file "$PLP_VEP_OUTPUT" \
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
        --plugin dbNSFP,"$DBNSFP",REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,AlphaMissense_score,AlphaMissense_pred,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred \
        --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
        --custom "${HGMD_VCF}",HGMD,vcf,exact,0,CLASS,GENE,DNA,PROT,PHEN,RANKSCORE \
        --fork 4 2>/dev/null || true

    if [[ -f "$PLP_VEP_OUTPUT" ]]; then
        bgzip -f "$PLP_VEP_OUTPUT"
        tabix -f -p vcf "${PLP_VEP_OUTPUT}.gz"
    fi
fi

# === Step 7d: Generate Excel-friendly TSV for P/LP variants ===
echo ""
echo "  [7d] Generating Excel output for P/LP variants..."

PLP_EXCEL="$CLINVAR_DIR/${PROBAND_ID}_clinvar_PLP.tsv"

python3 << PYEOF
import gzip
import re
import os

input_vcf = "${PLP_VEP_OUTPUT}.gz"
output_tsv = "${PLP_EXCEL}"
proband_id = "${PROBAND_ID}"
father_id = "${FATHER_ID}"
mother_id = "${MOTHER_ID}"

if not os.path.exists(input_vcf):
    # Fallback to non-VEP annotated file
    input_vcf = "${PLP_VCF}.gz"

# Key fields to extract from CSQ (if VEP annotated)
key_fields = [
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'EXON', 'INTRON',
    'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position', 'Protein_position',
    'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'gnomAD4.1_joint_POPMAX_AF', 'MANE_SELECT', 'BIOTYPE'
]

csq_format = None
field_indices = {}

rows = []

try:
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

            # Parse ClinVar fields from INFO
            clnsig = "."
            clndn = "."
            clnrevstat = "."
            geneinfo = "."

            for part in info.split(';'):
                if part.startswith('CLNSIG='):
                    clnsig = part[7:]
                elif part.startswith('CLNDN='):
                    clndn = part[6:].replace('_', ' ')
                elif part.startswith('CLNREVSTAT='):
                    clnrevstat = part[11:]
                elif part.startswith('GENEINFO='):
                    geneinfo = part[9:].split(':')[0]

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
            if len(samples) >= 3:
                gt_p = samples[0].get('GT', '.')
                gt_f = samples[1].get('GT', '.')
                gt_m = samples[2].get('GT', '.')

                if '1' in gt_p:
                    if gt_f in ['0/0', '0|0'] and gt_m in ['0/0', '0|0']:
                        inheritance = 'de_novo'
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

            # Extract CSQ fields if available
            csq_values = {}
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
                        value = selected_csq[idx]
                        if field in ['HGVSc', 'HGVSp'] and ':' in value:
                            value = value.split(':')[-1]
                        csq_values[field] = value
                    else:
                        csq_values[field] = '.'

            # Build row
            row = {
                'CHROM': chrom,
                'POS': pos,
                'REF': ref,
                'ALT': alt,
                'ClinVar_Gene': geneinfo,
                'ClinVar_Significance': clnsig,
                'ClinVar_Disease': clndn,
                'ClinVar_Review': clnrevstat,
                'GT_Proband': samples[0].get('GT', '.') if samples else '.',
                'AD_Proband': samples[0].get('AD', '.') if samples else '.',
                'DP_Proband': samples[0].get('DP', '.') if samples else '.',
                'VAF_Proband': vaf_proband,
                'GT_Father': samples[1].get('GT', '.') if len(samples) > 1 else '.',
                'GT_Mother': samples[2].get('GT', '.') if len(samples) > 2 else '.',
                'Inheritance': inheritance,
            }

            # Add VEP fields
            for field in key_fields:
                row[field] = csq_values.get(field, '.')

            rows.append(row)

except Exception as e:
    print(f"    Warning: {e}")

# Write output
if rows:
    header = list(rows[0].keys())
    with open(output_tsv, 'w', encoding='utf-8') as f:
        f.write('\t'.join(header) + '\n')
        for row in rows:
            f.write('\t'.join(str(row.get(h, '.')) for h in header) + '\n')

    print(f"    Excel output: {len(rows)} P/LP variants -> {output_tsv}")
else:
    # Create empty file with header
    with open(output_tsv, 'w') as f:
        f.write("CHROM\tPOS\tREF\tALT\tClinVar_Gene\tClinVar_Significance\tClinVar_Disease\n")
    print(f"    No P/LP variants found")
PYEOF

# === Step 7 Summary ===
echo ""
echo "  ClinVar P/LP Pipeline Results:"
echo "    Input (Step 4b):    $CLINVAR_TOTAL variants"
echo "    ClinVar P/LP:       $PLP_COUNT variants"
if [[ -f "$PLP_EXCEL" ]]; then
    EXCEL_COUNT=$(tail -n +2 "$PLP_EXCEL" 2>/dev/null | wc -l)
    echo "    Excel output:       $EXCEL_COUNT variants"
fi
echo ""
echo "  Output files:"
echo "    ClinVar annotated:  $CLINVAR_ANNOTATED"
echo "    P/LP VCF:           ${PLP_VCF}.gz"
echo "    P/LP VEP:           ${PLP_VEP_OUTPUT}.gz"
echo "    Excel TSV:          $PLP_EXCEL"

STEP7_END=$(date +%s)
STEP7_TIME=$((STEP7_END - STEP7_START))
echo "Step 7 completed in ${STEP7_TIME} seconds"

#===============================================================================
# Step 8: Full VEP annotation with dbNSFP, SpliceAI, and HGMD
#===============================================================================
echo ""
echo "=== Step 8: Full VEP annotation (dbNSFP + SpliceAI + HGMD) ==="
STEP8_START=$(date +%s)

VEP_OUTPUT="$OUTPUT_DIR/vep/trio_vep.vcf"

# HGMD Pro reference
HGMD_VCF="/data/extradrive2/NGS/reference/HGMD_Pro_2024.3_hg38.vcf.gz"

vep \
    --input_file "${GNOMAD_FILTERED_VCF}.gz" \
    --output_file "$VEP_OUTPUT" \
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
    --plugin dbNSFP,"$DBNSFP",REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,MutPred2_pred,BayesDel_addAF_score,BayesDel_addAF_pred,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,clinvar_Orphanet_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_POPMAX_nhomalt,RegeneronME_ALL_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred \
    --plugin SpliceAI,snv="$SPLICEAI_SNV",indel="$SPLICEAI_INDEL" \
    --custom "${HGMD_VCF}",HGMD,vcf,exact,0,CLASS,GENE,DNA,PROT,PHEN,RANKSCORE \
    --fork 4

FILTERED_VCF="$OUTPUT_DIR/vep/trio_vep_filtered.vcf.gz"
bgzip -c "$VEP_OUTPUT" > "$FILTERED_VCF"
tabix -p vcf "$FILTERED_VCF"
rm -f "$VEP_OUTPUT"

bcftools stats "$FILTERED_VCF" > "$OUTPUT_DIR/qc/vcf/trio_vep_final_stats.txt" 2>/dev/null
VARIANTS_FINAL=$(bcftools view -H "$FILTERED_VCF" 2>/dev/null | wc -l)
echo "Final variants for Exomiser: $VARIANTS_FINAL"

STEP8_END=$(date +%s)
STEP8_TIME=$((STEP8_END - STEP8_START))
echo "Step 8 completed in ${STEP8_TIME} seconds"

#===============================================================================
# Step 9: Exomiser
#===============================================================================
echo ""
echo "=== Step 9: Exomiser ==="
STEP9_START=$(date +%s)

conda activate exomiser

HPO_YAML=$(echo "$HPO_TERMS" | sed "s/,/', '/g" | sed "s/^/['/;s/$/']/" )

cat > "$OUTPUT_DIR/exomiser/analysis.yml" << EXOYML
analysis:
    genomeAssembly: hg38
    vcf: $FILTERED_VCF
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
        {frequencyFilter: {maxFrequency: 0.1}},
        {pathogenicityFilter: {keepNonPathogenic: true}},
        {inheritanceFilter: {}},
        {omimPrioritiser: {}},
        {hiPhivePrioritiser: {}}
    ]

outputOptions:
    outputContributingVariantsOnly: false
    numGenes: 50
    outputDirectory: $OUTPUT_DIR/exomiser
    outputFileName: ${PROBAND_ID}_exomiser
    outputFormats: [HTML, JSON, TSV_GENE, TSV_VARIANT, VCF]
EXOYML

cd "$EXOMISER_DIR"
java -Xmx8g -jar exomiser-cli-14.0.2.jar \
    --analysis "$OUTPUT_DIR/exomiser/analysis.yml"

STEP9_END=$(date +%s)
STEP9_TIME=$((STEP9_END - STEP9_START))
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
    "$OUTPUT_DIR/qc/vcf" \
    -o "$OUTPUT_DIR/qc/multiqc" \
    -n "trio_multiqc_report" \
    --force 2>/dev/null

echo "MultiQC report: $OUTPUT_DIR/qc/multiqc/trio_multiqc_report.html"

STEP10_END=$(date +%s)
STEP10_TIME=$((STEP10_END - STEP10_START))
echo "Step 10 completed in ${STEP10_TIME} seconds"

#===============================================================================
# Step 11: CNVkit (CNV Analysis) + VEP Annotation
#===============================================================================
echo ""
echo "=== Step 11: CNVkit (CNV Analysis) + VEP Annotation ==="
STEP11_START=$(date +%s)

conda activate cnvkit

CNV_DIR="$OUTPUT_DIR/cnvkit"
mkdir -p "$CNV_DIR"/{segments,calls,vcf,vep,plots}

CONTROL_DIR="/home/user/NGS/work/ctr/bam"
CONTROL_BAMS=$(ls ${CONTROL_DIR}/Macro_t2m_*.bqsr.bam 2>/dev/null | tr '\n' ' ')
CONTROL_COUNT=$(echo $CONTROL_BAMS | wc -w)

echo "  Control samples found: $CONTROL_COUNT"

# === Step 11a: CNVkit batch ===
echo ""
echo "  [11a] Running CNVkit batch..."

if [[ $CONTROL_COUNT -ge 3 ]]; then
    echo "    Using $CONTROL_COUNT control samples for reference..."

    # Build reference from controls first (reusable)
    REFERENCE_CNN="$CNV_DIR/reference.cnn"

    cnvkit.py batch \
        "$OUTPUT_DIR/bam/${PROBAND_ID}.bam" \
        "$OUTPUT_DIR/bam/${FATHER_ID}.bam" \
        "$OUTPUT_DIR/bam/${MOTHER_ID}.bam" \
        --normal $CONTROL_BAMS \
        --method wgs \
        --fasta "$REF" \
        --output-reference "$REFERENCE_CNN" \
        --output-dir "$CNV_DIR" \
        --diagram \
        --scatter \
        -p 8 \
        2>&1 | tee "$CNV_DIR/cnvkit.log"
else
    echo "    WARNING: Less than 3 controls, running flat reference mode..."

    for SAMPLE_ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        echo "    Processing $SAMPLE_ID..."
        cnvkit.py batch \
            "$OUTPUT_DIR/bam/${SAMPLE_ID}.bam" \
            -n \
            --method wgs \
            --fasta "$REF" \
            --output-dir "$CNV_DIR" \
            --diagram \
            --scatter \
            -p 8 \
            2>&1 | tee -a "$CNV_DIR/cnvkit.log"
    done
fi

# === Step 11b: CNV Calling with thresholds ===
echo ""
echo "  [11b] Calling CNVs with thresholds..."

for SAMPLE_ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
    CNR_FILE="$CNV_DIR/${SAMPLE_ID}.cnr"
    CNS_FILE="$CNV_DIR/${SAMPLE_ID}.cns"
    CALL_FILE="$CNV_DIR/calls/${SAMPLE_ID}.call.cns"

    if [[ -f "$CNS_FILE" ]]; then
        # Move segment files
        cp "$CNS_FILE" "$CNV_DIR/segments/"

        # Call CNVs with default thresholds
        # cn=0: homozygous deletion, cn=1: heterozygous deletion
        # cn=2: normal, cn=3+: amplification
        cnvkit.py call "$CNS_FILE" \
            --center median \
            --filter cn \
            -o "$CALL_FILE" 2>/dev/null || true

        # Generate scatter plot per chromosome for significant CNVs
        cnvkit.py scatter "$CNR_FILE" -s "$CNS_FILE" \
            -o "$CNV_DIR/plots/${SAMPLE_ID}-scatter.png" 2>/dev/null || true

        # Generate diagram
        cnvkit.py diagram "$CNR_FILE" -s "$CNS_FILE" \
            -o "$CNV_DIR/plots/${SAMPLE_ID}-diagram.pdf" 2>/dev/null || true
    fi
done

# === Step 11c: Convert CNS to VCF ===
echo ""
echo "  [11c] Converting CNV calls to VCF format..."

for SAMPLE_ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
    CALL_FILE="$CNV_DIR/calls/${SAMPLE_ID}.call.cns"
    VCF_FILE="$CNV_DIR/vcf/${SAMPLE_ID}.cnv.vcf"

    if [[ -f "$CALL_FILE" ]]; then
        # Export to VCF format
        cnvkit.py export vcf "$CALL_FILE" \
            --sample-id "$SAMPLE_ID" \
            -o "$VCF_FILE" 2>/dev/null || true

        if [[ -f "$VCF_FILE" && -s "$VCF_FILE" ]]; then
            bgzip -f "$VCF_FILE"
            tabix -f -p vcf "${VCF_FILE}.gz"
        fi
    fi
done

# === Step 11d: VEP Annotation for CNVs ===
echo ""
echo "  [11d] Running VEP annotation on CNVs..."

conda activate vep_clean

for SAMPLE_ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
    CNV_VCF="$CNV_DIR/vcf/${SAMPLE_ID}.cnv.vcf.gz"
    VEP_OUTPUT="$CNV_DIR/vep/${SAMPLE_ID}.cnv.vep.vcf"

    if [[ -f "$CNV_VCF" ]]; then
        CNV_COUNT=$(zcat "$CNV_VCF" 2>/dev/null | grep -vc "^#" || echo 0)
        echo "    $SAMPLE_ID: $CNV_COUNT CNVs to annotate..."

        if [[ $CNV_COUNT -gt 0 ]]; then
            vep \
                --input_file "$CNV_VCF" \
                --output_file "$VEP_OUTPUT" \
                --vcf \
                --cache \
                --offline \
                --dir_cache "$VEP_CACHE" \
                --assembly GRCh38 \
                --force_overwrite \
                --symbol \
                --gene_phenotype \
                --regulatory \
                --overlaps \
                --numbers \
                --hgvs \
                --mane \
                --fork 4 2>/dev/null || true

            if [[ -f "$VEP_OUTPUT" ]]; then
                bgzip -f "$VEP_OUTPUT"
                tabix -f -p vcf "${VEP_OUTPUT}.gz"
            fi
        fi
    fi
done

# === Step 11e: Generate CNV summary TSV for Excel ===
echo ""
echo "  [11e] Generating CNV summary for Excel..."

CNV_EXCEL="$CNV_DIR/${PROBAND_ID}_cnv_summary.tsv"

python3 << PYEOF
import os
import gzip
import re

output_dir = "${CNV_DIR}"
samples = ["${PROBAND_ID}", "${FATHER_ID}", "${MOTHER_ID}"]
output_file = "${CNV_EXCEL}"

# Header
header = [
    "Sample", "Chromosome", "Start", "End", "Size_kb", "Type", "CN",
    "Log2", "Probes", "Genes", "OMIM_Genes", "Consequence"
]

rows = []

for sample in samples:
    vep_file = f"{output_dir}/vep/{sample}.cnv.vep.vcf.gz"
    call_file = f"{output_dir}/calls/{sample}.call.cns"

    # Parse VEP annotated VCF if exists
    if os.path.exists(vep_file):
        csq_fields = []
        csq_indices = {}

        with gzip.open(vep_file, 'rt') as f:
            for line in f:
                if line.startswith('##INFO=<ID=CSQ'):
                    match = re.search(r'Format: ([^"]+)', line)
                    if match:
                        csq_fields = match.group(1).split('|')
                        for i, field in enumerate(csq_fields):
                            csq_indices[field] = i
                    continue

                if line.startswith('#'):
                    continue

                cols = line.strip().split('\t')
                chrom = cols[0]
                pos = int(cols[1])
                info = cols[7]

                # Parse END
                end = pos
                for part in info.split(';'):
                    if part.startswith('END='):
                        end = int(part[4:])

                size_kb = (end - pos) / 1000

                # Parse SVTYPE
                svtype = "CNV"
                for part in info.split(';'):
                    if part.startswith('SVTYPE='):
                        svtype = part[7:]

                # Parse CN
                cn = "."
                for part in info.split(';'):
                    if part.startswith('CN='):
                        cn = part[3:]

                # Determine type
                cnv_type = "GAIN" if svtype == "DUP" else "LOSS" if svtype == "DEL" else svtype

                # Parse CSQ
                genes = set()
                omim_genes = set()
                consequences = set()

                csq_match = re.search(r'CSQ=([^;]+)', info)
                if csq_match:
                    for transcript in csq_match.group(1).split(','):
                        values = transcript.split('|')

                        # Gene symbol
                        if 'SYMBOL' in csq_indices:
                            idx = csq_indices['SYMBOL']
                            if idx < len(values) and values[idx]:
                                genes.add(values[idx])

                        # Consequence
                        if 'Consequence' in csq_indices:
                            idx = csq_indices['Consequence']
                            if idx < len(values) and values[idx]:
                                for c in values[idx].split('&'):
                                    consequences.add(c)

                row = [
                    sample,
                    chrom,
                    str(pos),
                    str(end),
                    f"{size_kb:.1f}",
                    cnv_type,
                    cn,
                    ".",  # log2 from call file
                    ".",  # probes
                    ",".join(sorted(genes)) if genes else ".",
                    ",".join(sorted(omim_genes)) if omim_genes else ".",
                    ",".join(sorted(consequences)) if consequences else "."
                ]
                rows.append(row)

    # Fallback: parse call.cns if VEP file doesn't exist
    elif os.path.exists(call_file):
        with open(call_file, 'r') as f:
            next(f)  # skip header
            for line in f:
                cols = line.strip().split('\t')
                if len(cols) < 7:
                    continue

                chrom = cols[0]
                start = int(cols[1])
                end = int(cols[2])
                gene = cols[3] if len(cols) > 3 else "."
                log2 = float(cols[4]) if len(cols) > 4 else 0
                cn = cols[5] if len(cols) > 5 else "."
                probes = cols[7] if len(cols) > 7 else "."

                size_kb = (end - start) / 1000

                # Determine type based on log2
                if log2 < -0.4:
                    cnv_type = "LOSS"
                elif log2 > 0.3:
                    cnv_type = "GAIN"
                else:
                    continue  # Skip normal segments

                row = [
                    sample, chrom, str(start), str(end),
                    f"{size_kb:.1f}", cnv_type, cn, f"{log2:.3f}",
                    probes, gene, ".", "."
                ]
                rows.append(row)

# Write output
with open(output_file, 'w') as f:
    f.write('\t'.join(header) + '\n')
    for row in rows:
        f.write('\t'.join(row) + '\n')

print(f"    CNV summary: {len(rows)} total CNVs -> {output_file}")
PYEOF

# === Step 11f: De novo CNV detection (Proband-only CNVs) ===
echo ""
echo "  [11f] Detecting de novo CNVs..."

DENOVO_CNV="$CNV_DIR/${PROBAND_ID}_denovo_cnv.tsv"

python3 << PYEOF
import os

output_dir = "${CNV_DIR}"
proband = "${PROBAND_ID}"
father = "${FATHER_ID}"
mother = "${MOTHER_ID}"
output_file = "${DENOVO_CNV}"

def parse_cnv_regions(call_file):
    """Parse CNV regions from call.cns file"""
    regions = []
    if not os.path.exists(call_file):
        return regions

    with open(call_file, 'r') as f:
        next(f)  # skip header
        for line in f:
            cols = line.strip().split('\t')
            if len(cols) < 6:
                continue

            chrom = cols[0]
            start = int(cols[1])
            end = int(cols[2])
            log2 = float(cols[4]) if cols[4] != '.' else 0
            cn = int(cols[5]) if cols[5] != '.' else 2

            # Only significant CNVs (not diploid)
            if cn != 2:
                regions.append({
                    'chrom': chrom,
                    'start': start,
                    'end': end,
                    'log2': log2,
                    'cn': cn,
                    'gene': cols[3]
                })

    return regions

def overlaps(r1, r2, min_overlap=0.5):
    """Check if two regions overlap by at least min_overlap fraction"""
    if r1['chrom'] != r2['chrom']:
        return False

    overlap_start = max(r1['start'], r2['start'])
    overlap_end = min(r1['end'], r2['end'])

    if overlap_start >= overlap_end:
        return False

    overlap_len = overlap_end - overlap_start
    r1_len = r1['end'] - r1['start']

    return (overlap_len / r1_len) >= min_overlap

# Parse all samples
proband_cnvs = parse_cnv_regions(f"{output_dir}/calls/{proband}.call.cns")
father_cnvs = parse_cnv_regions(f"{output_dir}/calls/{father}.call.cns")
mother_cnvs = parse_cnv_regions(f"{output_dir}/calls/{mother}.call.cns")

# Find de novo CNVs (in proband but not in parents)
denovo_cnvs = []

for p_cnv in proband_cnvs:
    in_father = any(overlaps(p_cnv, f_cnv) for f_cnv in father_cnvs)
    in_mother = any(overlaps(p_cnv, m_cnv) for m_cnv in mother_cnvs)

    if not in_father and not in_mother:
        denovo_cnvs.append(p_cnv)

# Write output
with open(output_file, 'w') as f:
    f.write("Chromosome\tStart\tEnd\tSize_kb\tType\tCN\tLog2\tGene\n")
    for cnv in denovo_cnvs:
        size_kb = (cnv['end'] - cnv['start']) / 1000
        cnv_type = "LOSS" if cnv['cn'] < 2 else "GAIN"
        f.write(f"{cnv['chrom']}\t{cnv['start']}\t{cnv['end']}\t{size_kb:.1f}\t{cnv_type}\t{cnv['cn']}\t{cnv['log2']:.3f}\t{cnv['gene']}\n")

print(f"    De novo CNVs: {len(denovo_cnvs)} found -> {output_file}")
PYEOF

# === CNV Summary Statistics ===
echo ""
echo "  CNVkit + VEP Results:"

for SAMPLE_ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
    CALL_FILE="$CNV_DIR/calls/${SAMPLE_ID}.call.cns"
    VEP_FILE="$CNV_DIR/vep/${SAMPLE_ID}.cnv.vep.vcf.gz"

    if [[ -f "$CALL_FILE" ]]; then
        TOTAL=$(tail -n +2 "$CALL_FILE" 2>/dev/null | wc -l)
        GAIN=$(awk -F'\t' 'NR>1 && $6>2 {c++} END {print c+0}' "$CALL_FILE" 2>/dev/null)
        LOSS=$(awk -F'\t' 'NR>1 && $6<2 {c++} END {print c+0}' "$CALL_FILE" 2>/dev/null)

        if [[ -f "$VEP_FILE" ]]; then
            VEP_COUNT=$(zcat "$VEP_FILE" 2>/dev/null | grep -vc "^#" || echo 0)
            echo "    $SAMPLE_ID: $TOTAL segments, Gain=$GAIN, Loss=$LOSS (VEP: $VEP_COUNT annotated)"
        else
            echo "    $SAMPLE_ID: $TOTAL segments, Gain=$GAIN, Loss=$LOSS"
        fi
    fi
done

# De novo count
if [[ -f "$DENOVO_CNV" ]]; then
    DENOVO_COUNT=$(tail -n +2 "$DENOVO_CNV" 2>/dev/null | wc -l)
    echo "    De novo CNVs: $DENOVO_COUNT"
fi

STEP11_END=$(date +%s)
STEP11_TIME=$((STEP11_END - STEP11_START))
echo "Step 11 completed in ${STEP11_TIME} seconds"

#===============================================================================
# Step 12: Slivar Inheritance Analysis
#===============================================================================
echo ""
echo "=== Step 12: Slivar Inheritance Analysis ==="
STEP12_START=$(date +%s)

conda activate slivar_env

SLIVAR_DIR="$OUTPUT_DIR/slivar"
mkdir -p "$SLIVAR_DIR"

SLIVAR_DATA="/home/user/NGS/work/slivar"
GNOMAD_ZIP="${SLIVAR_DATA}/gnomad.hg38.genomes.v3.zip"
JS_FILE="${SLIVAR_DATA}/slivar-functions.js"

SLIVAR_INPUT="$FILTERED_VCF"
SLIVAR_BASE="${PROBAND_ID}_trio"

# Check gnomAD file
if [[ -f "$GNOMAD_ZIP" ]]; then
    GNOMAD_OPT="-g $GNOMAD_ZIP"
else
    GNOMAD_OPT=""
fi

# De Novo
echo "  Detecting de novo variants..."
DENOVO_VCF="${SLIVAR_DIR}/${SLIVAR_BASE}.denovo.vcf"
slivar expr \
    --vcf "$SLIVAR_INPUT" \
    --ped "$PED_FILE" \
    --js "$JS_FILE" \
    $GNOMAD_OPT \
    --pass-only \
    --trio "denovo:denovo(kid, mom, dad)" \
    -o "$DENOVO_VCF" 2>/dev/null || true

if [[ -f "$DENOVO_VCF" && -s "$DENOVO_VCF" ]]; then
    bgzip -f "$DENOVO_VCF" && tabix -f "${DENOVO_VCF}.gz"
else
    touch "$DENOVO_VCF" && bgzip -f "$DENOVO_VCF"
fi
SLIVAR_DENOVO=$(zcat "${DENOVO_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)

# AR Homo
echo "  Detecting AR homozygous variants..."
AR_HOMO_VCF="${SLIVAR_DIR}/${SLIVAR_BASE}.ar_homo.vcf"
slivar expr \
    --vcf "$SLIVAR_INPUT" \
    --ped "$PED_FILE" \
    --js "$JS_FILE" \
    $GNOMAD_OPT \
    --pass-only \
    --trio "ar_homo:recessive(kid, mom, dad)" \
    -o "$AR_HOMO_VCF" 2>/dev/null || true

if [[ -f "$AR_HOMO_VCF" && -s "$AR_HOMO_VCF" ]]; then
    bgzip -f "$AR_HOMO_VCF" && tabix -f "${AR_HOMO_VCF}.gz"
else
    touch "$AR_HOMO_VCF" && bgzip -f "$AR_HOMO_VCF"
fi
SLIVAR_AR_HOMO=$(zcat "${AR_HOMO_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)

# X-Linked
echo "  Detecting X-linked variants..."
XL_VCF="${SLIVAR_DIR}/${SLIVAR_BASE}.x_linked.vcf"
TEMP_X="${SLIVAR_DIR}/temp_chrX.vcf.gz"
bcftools view -r chrX,X "$SLIVAR_INPUT" -Oz -o "$TEMP_X" 2>/dev/null || true
tabix -f "$TEMP_X" 2>/dev/null || true

CHILD_SEX=$(awk '$6==2 {print $5; exit}' "$PED_FILE")
if [[ -f "$TEMP_X" && -s "$TEMP_X" ]]; then
    if [[ "$CHILD_SEX" == "1" ]]; then
        slivar expr \
            --vcf "$TEMP_X" \
            --ped "$PED_FILE" \
            --js "$JS_FILE" \
            $GNOMAD_OPT \
            --pass-only \
            --trio "x_denovo:x_denovo(kid, mom, dad)" \
            --trio "x_recessive:x_recessive(kid, mom, dad)" \
            -o "$XL_VCF" 2>/dev/null || true
    else
        slivar expr \
            --vcf "$TEMP_X" \
            --ped "$PED_FILE" \
            --js "$JS_FILE" \
            $GNOMAD_OPT \
            --pass-only \
            --trio "x_recessive:kid.hom_alt && mom.het && dad.alts >= 1" \
            -o "$XL_VCF" 2>/dev/null || true
    fi
    rm -f "$TEMP_X" "${TEMP_X}.tbi"
fi

if [[ -f "$XL_VCF" && -s "$XL_VCF" ]]; then
    bgzip -f "$XL_VCF" && tabix -f "${XL_VCF}.gz"
else
    touch "$XL_VCF" && bgzip -f "$XL_VCF"
fi
SLIVAR_XL=$(zcat "${XL_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)

# Compound Het
echo "  Detecting compound heterozygous variants..."
HET_TMP="${SLIVAR_DIR}/${SLIVAR_BASE}.het_tmp.vcf"
slivar expr \
    --vcf "$SLIVAR_INPUT" \
    --ped "$PED_FILE" \
    --js "$JS_FILE" \
    $GNOMAD_OPT \
    --pass-only \
    --trio "comphet_side:comphet_side(kid, mom, dad)" \
    -o "$HET_TMP" 2>/dev/null || true

COMPHET_VCF="${SLIVAR_DIR}/${SLIVAR_BASE}.compound_het.vcf"
if [[ -f "$HET_TMP" && -s "$HET_TMP" ]]; then
    bgzip -f "$HET_TMP" && tabix -f "${HET_TMP}.gz"
    slivar compound-hets \
        --vcf "${HET_TMP}.gz" \
        --ped "$PED_FILE" \
        --sample-field comphet_side \
        -o "$COMPHET_VCF" 2>/dev/null || true
    rm -f "${HET_TMP}.gz" "${HET_TMP}.gz.tbi"
fi

if [[ -f "$COMPHET_VCF" && -s "$COMPHET_VCF" ]]; then
    bgzip -f "$COMPHET_VCF" && tabix -f "${COMPHET_VCF}.gz"
else
    touch "$COMPHET_VCF" && bgzip -f "$COMPHET_VCF"
fi
SLIVAR_COMPHET=$(zcat "${COMPHET_VCF}.gz" 2>/dev/null | grep -vc "^#" || echo 0)

echo "  Slivar results:"
echo "    De novo:       $SLIVAR_DENOVO"
echo "    AR Homo:       $SLIVAR_AR_HOMO"
echo "    X-Linked:      $SLIVAR_XL"
echo "    Compound Het:  $SLIVAR_COMPHET"

STEP12_END=$(date +%s)
STEP12_TIME=$((STEP12_END - STEP12_START))
echo "Step 12 completed in ${STEP12_TIME} seconds"

#===============================================================================
# Step 13: VEP to Excel (Parse for clinical review with color markers)
#===============================================================================
echo ""
echo "=== Step 13: VEP to Excel (Parse for clinical review) ==="
STEP13_START=$(date +%s)

EXCEL_DIR="$OUTPUT_DIR/excel"
EXCEL_TSV="$EXCEL_DIR/${PROBAND_ID}_variants.tsv"
EXCEL_XLSX="$EXCEL_DIR/${PROBAND_ID}_variants.xlsx"

python3 << 'PYEOF'
import gzip
import re
import os
import sys

# Try to import openpyxl for Excel output
try:
    from openpyxl import Workbook
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False
    print("Warning: openpyxl not found. Installing...")
    import subprocess
    subprocess.check_call([sys.executable, "-m", "pip", "install", "openpyxl", "-q"])
    from openpyxl import Workbook
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
    HAS_OPENPYXL = True

input_vcf = "${FILTERED_VCF}"
output_tsv = "${EXCEL_TSV}"
output_xlsx = "${EXCEL_XLSX}"

# Color definitions
FILL_CLINVAR_PLP = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")  # Light Red
FILL_SPLICEAI = PatternFill(start_color="FFE699", end_color="FFE699", fill_type="solid")     # Light Orange
FILL_ALPHAMISSENSE = PatternFill(start_color="E2CCFF", end_color="E2CCFF", fill_type="solid") # Light Purple
FILL_HEADER = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")       # Blue header
FONT_HEADER = Font(bold=True, color="FFFFFF")
FONT_BOLD = Font(bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'), right=Side(style='thin'),
    top=Side(style='thin'), bottom=Side(style='thin')
)

# Fields to extract from CSQ
key_fields = [
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'EXON', 'INTRON',
    'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position', 'Protein_position',
    'Amino_acids', 'Codons', 'Existing_variation', 'MANE_SELECT',
    'REVEL_score', 'MVP_score', 'CADD_phred', 'AlphaMissense_score', 'AlphaMissense_pred',
    'popEVE_score', 'popEVE_pred', 'BayesDel_addAF_score', 'BayesDel_addAF_pred',
    'SIFT_pred', 'Polyphen2_HDIV_pred', 'MutationTaster_pred',
    'clinvar_clnsig', 'clinvar_trait', 'clinvar_OMIM_id',
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'gnomAD4.1_joint_POPMAX_AF', 'RegeneronME_ALL_AF',
    'HGMD_CLASS', 'HGMD_PHEN', 'HGMD_RANKSCORE',
    'CANONICAL', 'BIOTYPE', 'PICK'
]

# Column indices for highlighting (0-based, after header construction)
# Header: CHROM, POS, REF, ALT, QUAL, FILTER (6) + Proband(5) + Father(4) + Mother(4) + Inheritance(1) = 20 base cols
BASE_COLS = 20
COL_CLINVAR_CLNSIG = BASE_COLS + key_fields.index('clinvar_clnsig')
COL_ALPHAMISSENSE = BASE_COLS + key_fields.index('AlphaMissense_score')
COL_SPLICEAI_AG = BASE_COLS + key_fields.index('SpliceAI_pred_DS_AG')
COL_SPLICEAI_AL = BASE_COLS + key_fields.index('SpliceAI_pred_DS_AL')
COL_SPLICEAI_DG = BASE_COLS + key_fields.index('SpliceAI_pred_DS_DG')
COL_SPLICEAI_DL = BASE_COLS + key_fields.index('SpliceAI_pred_DS_DL')

csq_format = None
field_indices = {}
all_rows = []

# Header
header_cols = [
    'CHROM', 'POS', 'REF', 'ALT', 'QUAL', 'FILTER',
    'GT_Proband', 'AD_Proband', 'DP_Proband', 'GQ_Proband', 'VAF_Proband',
    'GT_Father', 'AD_Father', 'DP_Father', 'GQ_Father',
    'GT_Mother', 'AD_Mother', 'DP_Mother', 'GQ_Mother',
    'Inheritance', 'FLAG'
] + key_fields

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

        if csq_format is None:
            continue

        fields = line.strip().split('\t')
        chrom, pos, vid, ref, alt, qual, filt = fields[0:7]
        info = fields[7]
        fmt = fields[8].split(':')

        # Parse samples
        samples = []
        for sample_idx in range(9, min(12, len(fields))):
            sample_data = fields[sample_idx].split(':')
            sample_dict = {}
            for i, f in enumerate(fmt):
                sample_dict[f] = sample_data[i] if i < len(sample_data) else '.'
            samples.append(sample_dict)

        # VAF for proband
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

        # Determine inheritance pattern
        inheritance = '.'
        if len(samples) >= 3:
            gt_p = samples[0].get('GT', '.')
            gt_f = samples[1].get('GT', '.')
            gt_m = samples[2].get('GT', '.')

            if '1' in gt_p:
                if gt_f in ['0/0', '0|0'] and gt_m in ['0/0', '0|0']:
                    inheritance = 'de_novo'
                elif gt_p in ['1/1', '1|1']:
                    if '1' in gt_f and '1' in gt_m:
                        inheritance = 'AR_hom'
                    elif '1' in gt_f or '1' in gt_m:
                        inheritance = 'AR_hom?'
                elif gt_p in ['0/1', '0|1', '1/0', '1|0']:
                    if '1' in gt_f and '1' not in gt_m:
                        inheritance = 'AD_paternal'
                    elif '1' in gt_m and '1' not in gt_f:
                        inheritance = 'AD_maternal'
                    elif '1' in gt_f and '1' in gt_m:
                        inheritance = 'AR_comp_het?'

        # CSQ extraction
        csq_match = re.search(r'CSQ=([^;]+)', info)
        if not csq_match:
            continue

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

        # Build row
        row = [chrom, pos, ref, alt, qual, filt]

        # Proband
        if samples:
            s = samples[0]
            row.extend([s.get('GT', '.'), s.get('AD', '.'), s.get('DP', '.'), s.get('GQ', '.'), vaf_proband])
        else:
            row.extend(['.', '.', '.', '.', '.'])

        # Father
        if len(samples) > 1:
            s = samples[1]
            row.extend([s.get('GT', '.'), s.get('AD', '.'), s.get('DP', '.'), s.get('GQ', '.')])
        else:
            row.extend(['.', '.', '.', '.'])

        # Mother
        if len(samples) > 2:
            s = samples[2]
            row.extend([s.get('GT', '.'), s.get('AD', '.'), s.get('DP', '.'), s.get('GQ', '.')])
        else:
            row.extend(['.', '.', '.', '.'])

        row.append(inheritance)

        # Determine flags for highlighting
        flags = []

        # CSQ fields
        csq_values = {}
        for field in key_fields:
            idx = field_indices.get(field, -1)
            if idx >= 0 and idx < len(selected_csq):
                value = selected_csq[idx]
                if field in ['HGVSc', 'HGVSp'] and ':' in value:
                    value = value.split(':')[-1]
                csq_values[field] = value
            else:
                csq_values[field] = '.'

        # Check ClinVar P/LP
        clinvar_sig = csq_values.get('clinvar_clnsig', '').lower()
        is_clinvar_plp = 'pathogenic' in clinvar_sig and 'benign' not in clinvar_sig

        # Check SpliceAI >= 0.7
        is_spliceai_high = False
        for spliceai_field in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
            val = csq_values.get(spliceai_field, '.')
            if val != '.' and val != '':
                try:
                    if float(val) >= 0.7:
                        is_spliceai_high = True
                        break
                except:
                    pass

        # Check AlphaMissense >= 0.9
        is_alphamissense_high = False
        am_val = csq_values.get('AlphaMissense_score', '.')
        if am_val != '.' and am_val != '':
            try:
                if float(am_val) >= 0.9:
                    is_alphamissense_high = True
            except:
                pass

        # Build flag string
        if is_clinvar_plp:
            flags.append('ClinVar_P/LP')
        if is_spliceai_high:
            flags.append('SpliceAI>=0.7')
        if is_alphamissense_high:
            flags.append('AM>=0.9')

        row.append('|'.join(flags) if flags else '.')

        # Add CSQ values
        for field in key_fields:
            row.append(csq_values[field])

        all_rows.append({
            'data': row,
            'is_clinvar_plp': is_clinvar_plp,
            'is_spliceai_high': is_spliceai_high,
            'is_alphamissense_high': is_alphamissense_high
        })

# Write TSV
with open(output_tsv, 'w', encoding='utf-8') as f_out:
    f_out.write('\t'.join(header_cols) + '\n')
    for row_info in all_rows:
        f_out.write('\t'.join(row_info['data']) + '\n')

print(f"TSV output: {len(all_rows)} variants -> {output_tsv}")

# Write Excel with colors
wb = Workbook()
ws = wb.active
ws.title = "Variants"

# Write header
for col_idx, header in enumerate(header_cols, 1):
    cell = ws.cell(row=1, column=col_idx, value=header)
    cell.fill = FILL_HEADER
    cell.font = FONT_HEADER
    cell.alignment = Alignment(horizontal='center')
    cell.border = THIN_BORDER

# Write data with highlighting
for row_idx, row_info in enumerate(all_rows, 2):
    row_data = row_info['data']
    is_clinvar_plp = row_info['is_clinvar_plp']
    is_spliceai_high = row_info['is_spliceai_high']
    is_alphamissense_high = row_info['is_alphamissense_high']

    for col_idx, value in enumerate(row_data, 1):
        cell = ws.cell(row=row_idx, column=col_idx, value=value)
        cell.border = THIN_BORDER

        # Apply row-level highlighting (ClinVar P/LP takes priority)
        if is_clinvar_plp:
            cell.fill = FILL_CLINVAR_PLP
        elif is_spliceai_high:
            cell.fill = FILL_SPLICEAI
        elif is_alphamissense_high:
            cell.fill = FILL_ALPHAMISSENSE

# Auto-adjust column widths (with max limit)
for col_idx in range(1, len(header_cols) + 1):
    max_length = 0
    column_letter = get_column_letter(col_idx)
    for row_idx in range(1, min(100, len(all_rows) + 2)):  # Sample first 100 rows
        cell_value = ws.cell(row=row_idx, column=col_idx).value
        if cell_value:
            max_length = max(max_length, len(str(cell_value)))
    adjusted_width = min(max_length + 2, 40)  # Max 40 chars
    ws.column_dimensions[column_letter].width = adjusted_width

# Freeze header row
ws.freeze_panes = 'A2'

# Add filter
ws.auto_filter.ref = ws.dimensions

# Save Excel
wb.save(output_xlsx)
print(f"Excel output: {len(all_rows)} variants -> {output_xlsx}")

# Statistics
clinvar_count = sum(1 for r in all_rows if r['is_clinvar_plp'])
spliceai_count = sum(1 for r in all_rows if r['is_spliceai_high'])
am_count = sum(1 for r in all_rows if r['is_alphamissense_high'])
print(f"  - ClinVar P/LP (red):       {clinvar_count} variants")
print(f"  - SpliceAI >= 0.7 (orange): {spliceai_count} variants")
print(f"  - AlphaMissense >= 0.9 (purple): {am_count} variants")

PYEOF

# Create filtered subsets
echo "Creating filtered subsets..."

# High impact variants
awk -F'\t' 'NR==1 || $25=="HIGH"' "$EXCEL_TSV" > "$EXCEL_DIR/${PROBAND_ID}_high_impact.tsv"
HIGH_COUNT=$(wc -l < "$EXCEL_DIR/${PROBAND_ID}_high_impact.tsv")
echo "  High impact: $((HIGH_COUNT - 1)) variants"

# De novo variants
awk -F'\t' 'NR==1 || $20=="de_novo"' "$EXCEL_TSV" > "$EXCEL_DIR/${PROBAND_ID}_denovo.tsv"
DENOVO_COUNT=$(wc -l < "$EXCEL_DIR/${PROBAND_ID}_denovo.tsv")
echo "  De novo: $((DENOVO_COUNT - 1)) variants"

# ClinVar pathogenic
awk -F'\t' 'NR==1 || $49~/[Pp]athogenic/' "$EXCEL_TSV" > "$EXCEL_DIR/${PROBAND_ID}_clinvar_pathogenic.tsv"
CLINVAR_COUNT=$(wc -l < "$EXCEL_DIR/${PROBAND_ID}_clinvar_pathogenic.tsv")
echo "  ClinVar pathogenic: $((CLINVAR_COUNT - 1)) variants"

# SpliceAI high (>0.7)
awk -F'\t' 'NR==1 || ($52!="." && $52>=0.7) || ($53!="." && $53>=0.7) || ($54!="." && $54>=0.7) || ($55!="." && $55>=0.7)' "$EXCEL_TSV" > "$EXCEL_DIR/${PROBAND_ID}_spliceai_high.tsv"
SPLICE_COUNT=$(wc -l < "$EXCEL_DIR/${PROBAND_ID}_spliceai_high.tsv")
echo "  SpliceAI high (>=0.7): $((SPLICE_COUNT - 1)) variants"

# AlphaMissense high (>=0.9)
awk -F'\t' 'NR==1 || ($40!="." && $40>=0.9)' "$EXCEL_TSV" > "$EXCEL_DIR/${PROBAND_ID}_alphamissense_high.tsv"
AM_COUNT=$(wc -l < "$EXCEL_DIR/${PROBAND_ID}_alphamissense_high.tsv")
echo "  AlphaMissense high (>=0.9): $((AM_COUNT - 1)) variants"

STEP13_END=$(date +%s)
STEP13_TIME=$((STEP13_END - STEP13_START))
echo "Step 13 completed in ${STEP13_TIME} seconds"

#===============================================================================
# SUMMARY
#===============================================================================
PIPELINE_END=$(date +%s)
TOTAL_TIME=$((PIPELINE_END - PIPELINE_START))
HOURS=$((TOTAL_TIME / 3600))
MINUTES=$(((TOTAL_TIME % 3600) / 60))
SECS=$((TOTAL_TIME % 60))

# Write timing file
cat > "$TIMING_FILE" << EOF
Step	Description	Time_sec	Time_min
1a	FastQC (raw)	${STEP1A_TIME}	$(echo "scale=1; ${STEP1A_TIME}/60" | bc)
1b	fastp	${STEP1B_TIME}	$(echo "scale=1; ${STEP1B_TIME}/60" | bc)
1c	FastQC (clean)	${STEP1C_TIME}	$(echo "scale=1; ${STEP1C_TIME}/60" | bc)
2	DeepVariant (GPU)	${STEP2_TIME}	$(echo "scale=1; ${STEP2_TIME}/60" | bc)
2b	BAM QC	${STEP2B_TIME}	$(echo "scale=1; ${STEP2B_TIME}/60" | bc)
3	GLnexus	${STEP3_TIME}	$(echo "scale=1; ${STEP3_TIME}/60" | bc)
4	DP/GQ Filter	${STEP4_TIME}	$(echo "scale=1; ${STEP4_TIME}/60" | bc)
4b	Quality Filter	${STEP4B_TIME}	$(echo "scale=1; ${STEP4B_TIME}/60" | bc)
5	VEP gnomAD	${STEP5_TIME}	$(echo "scale=1; ${STEP5_TIME}/60" | bc)
6	AF Filter	${STEP6_TIME}	$(echo "scale=1; ${STEP6_TIME}/60" | bc)
7	ClinVar P/LP	${STEP7_TIME}	$(echo "scale=1; ${STEP7_TIME}/60" | bc)
8	Full VEP	${STEP8_TIME}	$(echo "scale=1; ${STEP8_TIME}/60" | bc)
9	Exomiser	${STEP9_TIME}	$(echo "scale=1; ${STEP9_TIME}/60" | bc)
10	MultiQC	${STEP10_TIME}	$(echo "scale=1; ${STEP10_TIME}/60" | bc)
11	CNVkit	${STEP11_TIME}	$(echo "scale=1; ${STEP11_TIME}/60" | bc)
12	Slivar	${STEP12_TIME}	$(echo "scale=1; ${STEP12_TIME}/60" | bc)
13	VEP to Excel	${STEP13_TIME}	$(echo "scale=1; ${STEP13_TIME}/60" | bc)
TOTAL	Pipeline Total	${TOTAL_TIME}	$(echo "scale=1; ${TOTAL_TIME}/60" | bc)
EOF

# Write summary file
cat > "$SUMMARY_FILE" << EOF
================================================================================
 TRIO ANALYSIS PIPELINE SUMMARY
================================================================================

Proband: $PROBAND_ID
Father:  $FATHER_ID
Mother:  $MOTHER_ID
HPO:     $HPO_TERMS

Started:  $(date -d @$PIPELINE_START '+%Y-%m-%d %H:%M:%S')
Finished: $(date -d @$PIPELINE_END '+%Y-%m-%d %H:%M:%S')
Total:    ${HOURS}h ${MINUTES}m ${SECS}s (${TOTAL_TIME} seconds)

================================================================================
 EXECUTION TIME BY STEP
================================================================================

Step    Description              Time
------  -----------------------  ----------
1a      FastQC (raw)             $(printf "%3d" $((STEP1A_TIME/60)))m $(printf "%02d" $((STEP1A_TIME%60)))s
1b      fastp                    $(printf "%3d" $((STEP1B_TIME/60)))m $(printf "%02d" $((STEP1B_TIME%60)))s
1c      FastQC (clean)           $(printf "%3d" $((STEP1C_TIME/60)))m $(printf "%02d" $((STEP1C_TIME%60)))s
2       DeepVariant (GPU)        $(printf "%3d" $((STEP2_TIME/60)))m $(printf "%02d" $((STEP2_TIME%60)))s
2b      BAM QC                   $(printf "%3d" $((STEP2B_TIME/60)))m $(printf "%02d" $((STEP2B_TIME%60)))s
3       GLnexus                  $(printf "%3d" $((STEP3_TIME/60)))m $(printf "%02d" $((STEP3_TIME%60)))s
4       DP/GQ Filter             $(printf "%3d" $((STEP4_TIME/60)))m $(printf "%02d" $((STEP4_TIME%60)))s
4b      Quality Filter           $(printf "%3d" $((STEP4B_TIME/60)))m $(printf "%02d" $((STEP4B_TIME%60)))s
5       VEP gnomAD               $(printf "%3d" $((STEP5_TIME/60)))m $(printf "%02d" $((STEP5_TIME%60)))s
6       AF Filter                $(printf "%3d" $((STEP6_TIME/60)))m $(printf "%02d" $((STEP6_TIME%60)))s
7       ClinVar P/LP             $(printf "%3d" $((STEP7_TIME/60)))m $(printf "%02d" $((STEP7_TIME%60)))s
8       Full VEP                 $(printf "%3d" $((STEP8_TIME/60)))m $(printf "%02d" $((STEP8_TIME%60)))s
9       Exomiser                 $(printf "%3d" $((STEP9_TIME/60)))m $(printf "%02d" $((STEP9_TIME%60)))s
10      MultiQC                  $(printf "%3d" $((STEP10_TIME/60)))m $(printf "%02d" $((STEP10_TIME%60)))s
11      CNVkit                   $(printf "%3d" $((STEP11_TIME/60)))m $(printf "%02d" $((STEP11_TIME%60)))s
12      Slivar                   $(printf "%3d" $((STEP12_TIME/60)))m $(printf "%02d" $((STEP12_TIME%60)))s
13      VEP to Excel             $(printf "%3d" $((STEP13_TIME/60)))m $(printf "%02d" $((STEP13_TIME%60)))s
------  -----------------------  ----------
TOTAL                            ${HOURS}h ${MINUTES}m ${SECS}s

================================================================================
 VARIANT FILTERING SUMMARY
================================================================================

Step     Filter                     Variants    Reduction
-------  -------------------------  ----------  ----------
3        GLnexus merge              $(printf "%'10d" $VARIANTS_MERGED)  -
4        DP>10, GQ>10               $(printf "%'10d" $VARIANTS_DPGQ)  -$(printf "%'d" $((VARIANTS_MERGED - VARIANTS_DPGQ))) ($(echo "scale=1; (${VARIANTS_MERGED}-${VARIANTS_DPGQ})*100/${VARIANTS_MERGED}" | bc)%)
4b       no-call + Allele Balance   $(printf "%'10d" $VARIANTS_QUALITY)  -$(printf "%'d" $((VARIANTS_DPGQ - VARIANTS_QUALITY))) ($(echo "scale=1; (${VARIANTS_DPGQ}-${VARIANTS_QUALITY})*100/${VARIANTS_DPGQ}" | bc)%)
5        VEP gnomAD                 $(printf "%'10d" $VARIANTS_GNOMAD)  -
6        AF < 0.01                  $(printf "%'10d" $VARIANTS_AF)  -$(printf "%'d" $((VARIANTS_GNOMAD - VARIANTS_AF))) ($(echo "scale=1; (${VARIANTS_GNOMAD}-${VARIANTS_AF})*100/${VARIANTS_GNOMAD}" | bc)%)
8        Final VEP                  $(printf "%'10d" $VARIANTS_FINAL)  -
-------  -------------------------  ----------  ----------

Total reduction: $VARIANTS_MERGED -> $VARIANTS_FINAL ($(echo "scale=1; ${VARIANTS_FINAL}*100/${VARIANTS_MERGED}" | bc)% retained)

================================================================================
 OUTPUT FILES
================================================================================

BAM files:
  $OUTPUT_DIR/bam/${PROBAND_ID}.bam
  $OUTPUT_DIR/bam/${FATHER_ID}.bam
  $OUTPUT_DIR/bam/${MOTHER_ID}.bam

VCF files:
  Merged:    $OUTPUT_DIR/merged/trio_merged.vcf.gz
  Filtered:  $OUTPUT_DIR/merged/trio_quality_filtered.vcf.gz
  Final:     $FILTERED_VCF

Excel (TSV for clinical review):
  All variants:        $EXCEL_DIR/${PROBAND_ID}_variants.tsv
  High impact:         $EXCEL_DIR/${PROBAND_ID}_high_impact.tsv
  De novo:             $EXCEL_DIR/${PROBAND_ID}_denovo.tsv
  ClinVar pathogenic:  $EXCEL_DIR/${PROBAND_ID}_clinvar_pathogenic.tsv
  SpliceAI high:       $EXCEL_DIR/${PROBAND_ID}_spliceai_high.tsv

ClinVar P/LP (Step 7):
  P/LP VCF:      $CLINVAR_DIR/trio_clinvar_PLP.vcf.gz        ($PLP_COUNT variants)
  P/LP VEP:      $CLINVAR_DIR/trio_clinvar_PLP_vep.vcf.gz
  Excel TSV:     $CLINVAR_DIR/${PROBAND_ID}_clinvar_PLP.tsv

Exomiser:
  HTML report:   $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.html
  Gene ranking:  $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.genes.tsv
  Variants:      $OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.variants.tsv

CNVkit:
  $OUTPUT_DIR/cnvkit/

Slivar (Inheritance patterns):
  De novo:       $SLIVAR_DIR/${PROBAND_ID}_trio.denovo.vcf.gz       ($SLIVAR_DENOVO variants)
  AR Homo:       $SLIVAR_DIR/${PROBAND_ID}_trio.ar_homo.vcf.gz      ($SLIVAR_AR_HOMO variants)
  X-Linked:      $SLIVAR_DIR/${PROBAND_ID}_trio.x_linked.vcf.gz     ($SLIVAR_XL variants)
  Compound Het:  $SLIVAR_DIR/${PROBAND_ID}_trio.compound_het.vcf.gz ($SLIVAR_COMPHET variants)

QC reports:
  MultiQC:  $OUTPUT_DIR/qc/multiqc/trio_multiqc_report.html

================================================================================
 TOP EXOMISER GENES
================================================================================
$(head -6 "$OUTPUT_DIR/exomiser/${PROBAND_ID}_exomiser.genes.tsv" 2>/dev/null | cut -f1-7 || echo "N/A")

================================================================================
EOF

# Print summary to console
cat "$SUMMARY_FILE"

echo ""
echo "Summary saved to: $SUMMARY_FILE"
echo "Timing data saved to: $TIMING_FILE"
echo "==============================================================================="
