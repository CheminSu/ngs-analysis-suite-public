#!/bin/bash
#===============================================================================
# ClinCNV Cohort Coverage Setup Script
# GRCh38コントロールBAMからClinCNV用コホートカバレッジを作成
#
# Usage: ./setup_clincnv_cohort.sh
#===============================================================================

set -e

# 設定
CTR_BAM_DIR="/data/extradrive3/ctr/bam"
CTR_BAM_PATTERN="Macro_t2m_*.bqsr.bam"
OUTPUT_DIR="/data/extradrive3/ctr/clincnv_cohort"
REF="/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
THREADS=8
WINDOW_SIZE=1000  # WGS用: 1kb window

# Conda環境
CONDA_ENV="clincnv_r36"

echo "==============================================================================="
echo " ClinCNV Cohort Coverage Setup"
echo "==============================================================================="
echo " Control BAM Dir: $CTR_BAM_DIR"
echo " Pattern: $CTR_BAM_PATTERN"
echo " Output Dir: $OUTPUT_DIR"
echo " Window Size: ${WINDOW_SIZE}bp"
echo "==============================================================================="

# ディレクトリ作成
mkdir -p "$OUTPUT_DIR"/{coverage,merged,bed}

# Conda環境をアクティベート
source ~/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

# BAMファイルリスト
BAM_FILES=($(ls $CTR_BAM_DIR/$CTR_BAM_PATTERN 2>/dev/null))
NUM_BAMS=${#BAM_FILES[@]}

if [[ $NUM_BAMS -eq 0 ]]; then
    echo "ERROR: No BAM files found matching pattern $CTR_BAM_PATTERN"
    exit 1
fi

echo ""
echo "Found $NUM_BAMS control BAM files"
echo ""

#===============================================================================
# Step 1: Calculate coverage for each control BAM
#===============================================================================
echo "=== Step 1: Calculating coverage for each control BAM ==="

for bam in "${BAM_FILES[@]}"; do
    sample_id=$(basename "$bam" .bqsr.bam)
    cov_output="$OUTPUT_DIR/coverage/${sample_id}"

    if [[ -f "${cov_output}.regions.bed.gz" ]]; then
        echo "  [SKIP] $sample_id (already processed)"
        continue
    fi

    echo "  [PROC] $sample_id"

    # mosdepth でカバレッジ計算 (WGS: 1kb window)
    mosdepth -t "$THREADS" -n -x --by "$WINDOW_SIZE" \
        "$cov_output" "$bam" 2>/dev/null

    if [[ $? -eq 0 ]]; then
        echo "    -> Done"
    else
        echo "    -> FAILED"
    fi
done

echo ""
echo "=== Step 2: Converting to ClinCNV format ==="

# 各サンプルのカバレッジをClinCNV形式に変換
for cov_gz in "$OUTPUT_DIR/coverage"/*.regions.bed.gz; do
    [[ -f "$cov_gz" ]] || continue
    sample_id=$(basename "$cov_gz" .regions.bed.gz)
    cov_file="$OUTPUT_DIR/coverage/${sample_id}.cov"

    if [[ -f "$cov_file" ]]; then
        echo "  [SKIP] $sample_id.cov (already exists)"
        continue
    fi

    echo "  [CONV] $sample_id"
    zcat "$cov_gz" | awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3, $4}' > "$cov_file"
done

#===============================================================================
# Step 3: Create merged cohort coverage matrix
#===============================================================================
echo ""
echo "=== Step 3: Creating merged cohort coverage matrix ==="

MERGED_COV="$OUTPUT_DIR/merged/normal_cohort.cov"

# 最初のファイルから座標を取得
first_cov=$(ls "$OUTPUT_DIR/coverage"/*.cov 2>/dev/null | head -1)
if [[ -z "$first_cov" ]]; then
    echo "ERROR: No .cov files found"
    exit 1
fi

echo "  Creating header and coordinates..."

# ヘッダー作成
header="chr\tstart\tend"
for cov in "$OUTPUT_DIR/coverage"/*.cov; do
    sample_id=$(basename "$cov" .cov)
    header="${header}\t${sample_id}"
done
echo -e "$header" > "$MERGED_COV"

echo "  Merging coverage values..."

# 座標とカバレッジをマージ (paste使用)
cov_files=($(ls "$OUTPUT_DIR/coverage"/*.cov))

# 最初のファイルの座標（chr, start, end）を取得
cut -f1-3 "${cov_files[0]}" > "$OUTPUT_DIR/merged/coords.tmp"

# 各ファイルの4列目（カバレッジ）を取得してマージ
paste_cmd="paste $OUTPUT_DIR/merged/coords.tmp"
for cov in "${cov_files[@]}"; do
    cut -f4 "$cov" > "${cov}.col4.tmp"
    paste_cmd="$paste_cmd ${cov}.col4.tmp"
done

eval "$paste_cmd" >> "$MERGED_COV"

# 一時ファイル削除
rm -f "$OUTPUT_DIR/merged/coords.tmp" "$OUTPUT_DIR/coverage"/*.col4.tmp

echo "  Merged coverage file: $MERGED_COV"
echo "  Samples: $NUM_BAMS"
echo "  Rows: $(wc -l < "$MERGED_COV")"

#===============================================================================
# Step 4: Create BED file with GC content
#===============================================================================
echo ""
echo "=== Step 4: Creating BED file with GC content ==="

BED_FILE="$OUTPUT_DIR/bed/regions_gc.bed"

if [[ -f "$BED_FILE" ]]; then
    echo "  [SKIP] BED file already exists"
else
    echo "  Creating BED file from coverage coordinates..."

    # 座標からBEDを作成
    tail -n +2 "$MERGED_COV" | cut -f1-3 > "$OUTPUT_DIR/bed/regions.bed"

    # GC含量を計算 (bedtools nuc使用)
    if command -v bedtools &>/dev/null && [[ -f "$REF" ]]; then
        echo "  Calculating GC content with bedtools..."
        bedtools nuc -fi "$REF" -bed "$OUTPUT_DIR/bed/regions.bed" 2>/dev/null | \
            tail -n +2 | \
            awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3, $5}' > "$BED_FILE"

        if [[ ! -s "$BED_FILE" ]]; then
            echo "  WARNING: bedtools failed, creating BED without GC"
            awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3, 0.5}' "$OUTPUT_DIR/bed/regions.bed" > "$BED_FILE"
        fi
    else
        echo "  WARNING: bedtools or reference not found, using default GC=0.5"
        awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3, 0.5}' "$OUTPUT_DIR/bed/regions.bed" > "$BED_FILE"
    fi

    echo "  BED file created: $BED_FILE"
fi

#===============================================================================
# Summary
#===============================================================================
echo ""
echo "==============================================================================="
echo " ClinCNV Cohort Setup Complete!"
echo "==============================================================================="
echo ""
echo " Output files:"
echo "   - Merged coverage: $MERGED_COV"
echo "   - GC-annotated BED: $BED_FILE"
echo ""
echo " To use in pipeline, set:"
echo "   CLINCNV_NORMAL_COV=\"$MERGED_COV\""
echo "   CLINCNV_BED=\"$BED_FILE\""
echo ""
echo "==============================================================================="
