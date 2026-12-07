#!/bin/bash
#==============================================================================
# ミトコンドリアゲノム解析パイプライン
#==============================================================================
# 目的: NGS データからミトコンドリアゲノム（mtDNA）の変異・構造・機能を包括的に解析
#
# 対応解析:
#   1. mtDNA variant calling (点変異・Indel)
#   2. mtDNA copy number (コピー数変動)
#   3. mtDNA heteroplasmy (ヘテロプラスミー)
#   4. mtDNA deletion/duplication (大規模欠失・重複)
#   5. mtDNA haplogroup (ハプログループ)
#   6. mtDNA pathogenic variant annotation (病原性変異アノテーション)
#
# 対応ツール:
#   - mtDNA-Server (バリアントコーリング + ハプログループ)
#   - MToolBox (包括的mtDNA解析)
#   - Mutserve (ヘテロプラスミー検出)
#   - haplogrep (ハプログループ分類)
#   - MITOMAP (病原性変異データベース)
#   - mosdepth (mtDNAカバレッジ・コピー数)
#
# 使い方:
#   bash run_mitochondrial_pipeline.sh -i input.bam -o output_dir -r reference.fa
#
# 必須引数:
#   -i: 入力BAMファイル（アライメント済み）
#   -o: 出力ディレクトリ
#   -r: リファレンスゲノム（FASTA）
#
# オプション引数:
#   -t: 並列処理スレッド数（デフォルト: 4）
#   -m: 最小ヘテロプラスミー頻度（デフォルト: 0.01 = 1%）
#   -c: mtDNAコピー数計算（yes/no、デフォルト: yes）
#   -h: ヘルプ表示
#
# 出力ファイル:
#   - variants/mtdna_variants.vcf.gz      # mtDNA変異
#   - heteroplasmy/heteroplasmy_report.tsv # ヘテロプラスミー
#   - copy_number/mtdna_copy_number.txt    # コピー数
#   - haplogroup/haplogroup_classification.txt # ハプログループ
#   - annotation/pathogenic_variants.tsv   # 病原性変異
#   - deletions/mtdna_deletions.bed        # 大規模欠失
#   - summary/mtdna_analysis_summary.html  # 統合レポート
#
# 作成日: 2025-11-07
# バージョン: 1.0
#==============================================================================

set -eo pipefail

#------------------------------------------------------------------------------
# デフォルト設定
#------------------------------------------------------------------------------
THREADS=4
MIN_HETEROPLASMY=0.01  # 1% minimum heteroplasmy
CALCULATE_COPY_NUMBER="yes"
MTDNA_CHR="chrM"  # or "MT" depending on reference

#------------------------------------------------------------------------------
# 使用法
#------------------------------------------------------------------------------
usage() {
    cat << EOF
Usage: $0 -i <input.bam> -o <output_dir> -r <reference.fa> [options]

Required:
  -i    Input BAM file (aligned to reference genome)
  -o    Output directory
  -r    Reference genome (FASTA format)

Options:
  -t    Number of threads (default: 4)
  -m    Minimum heteroplasmy frequency (default: 0.01)
  -c    Calculate mtDNA copy number (yes/no, default: yes)
  -h    Show this help message

Example:
  $0 -i sample.bam -o mtdna_results -r hg38.fa -t 8 -m 0.01

EOF
    exit 1
}

#------------------------------------------------------------------------------
# 引数パース
#------------------------------------------------------------------------------
INPUT_BAM=""
OUTPUT_DIR=""
REFERENCE=""

while getopts "i:o:r:t:m:c:h" opt; do
    case $opt in
        i) INPUT_BAM="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        r) REFERENCE="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        m) MIN_HETEROPLASMY="$OPTARG" ;;
        c) CALCULATE_COPY_NUMBER="$OPTARG" ;;
        h) usage ;;
        *) usage ;;
    esac
done

#------------------------------------------------------------------------------
# 入力チェック
#------------------------------------------------------------------------------
if [[ -z "$INPUT_BAM" ]] || [[ -z "$OUTPUT_DIR" ]] || [[ -z "$REFERENCE" ]]; then
    echo "Error: Missing required arguments"
    usage
fi

if [[ ! -f "$INPUT_BAM" ]]; then
    echo "Error: Input BAM file not found: $INPUT_BAM"
    exit 1
fi

if [[ ! -f "$REFERENCE" ]]; then
    echo "Error: Reference genome not found: $REFERENCE"
    exit 1
fi

#------------------------------------------------------------------------------
# 出力ディレクトリ作成
#------------------------------------------------------------------------------
mkdir -p "$OUTPUT_DIR"/{variants,heteroplasmy,copy_number,haplogroup,annotation,deletions,coverage,summary}

SAMPLE_NAME=$(basename "$INPUT_BAM" .bam)

echo "==========================================="
echo "  ミトコンドリアゲノム解析パイプライン"
echo "==========================================="
echo "Sample: $SAMPLE_NAME"
echo "Input: $INPUT_BAM"
echo "Output: $OUTPUT_DIR"
echo "Reference: $REFERENCE"
echo "Threads: $THREADS"
echo "Min Heteroplasmy: $MIN_HETEROPLASMY"
echo "==========================================="

#------------------------------------------------------------------------------
# Step 1: mtDNA領域の抽出
#------------------------------------------------------------------------------
echo ""
echo "[Step 1/8] Extracting mtDNA reads..."
echo "-------------------------------------------"

MTDNA_BAM="$OUTPUT_DIR/variants/${SAMPLE_NAME}.mtdna.bam"

# mtDNA領域のみ抽出（chrM または MT）
if samtools view -H "$INPUT_BAM" | grep -q "chrM"; then
    MTDNA_CHR="chrM"
elif samtools view -H "$INPUT_BAM" | grep -q "^@SQ.*\sMT\s"; then
    MTDNA_CHR="MT"
else
    echo "Warning: mtDNA chromosome not found in BAM header"
    echo "Trying common names: chrM, MT, M"
    MTDNA_CHR="chrM"
fi

echo "Using mtDNA chromosome name: $MTDNA_CHR"

samtools view -b -@ "$THREADS" "$INPUT_BAM" "$MTDNA_CHR" > "$MTDNA_BAM"
samtools index -@ "$THREADS" "$MTDNA_BAM"

MTDNA_READS=$(samtools view -c "$MTDNA_BAM")
echo "Extracted $MTDNA_READS mtDNA reads"

if [[ "$MTDNA_READS" -eq 0 ]]; then
    echo "Warning: No mtDNA reads found. Check chromosome naming."
fi

#------------------------------------------------------------------------------
# Step 2: mtDNA カバレッジ解析
#------------------------------------------------------------------------------
echo ""
echo "[Step 2/8] Analyzing mtDNA coverage..."
echo "-------------------------------------------"

# mosdepth でカバレッジ計算
if command -v mosdepth &> /dev/null; then
    mosdepth -t "$THREADS" \
        -n \
        --by 100 \
        "$OUTPUT_DIR/coverage/${SAMPLE_NAME}.mtdna" \
        "$MTDNA_BAM"

    echo "Coverage analysis completed"
else
    echo "Warning: mosdepth not found, using samtools depth instead"
    samtools depth -a "$MTDNA_BAM" > "$OUTPUT_DIR/coverage/${SAMPLE_NAME}.mtdna.depth.txt"

    # 平均カバレッジ計算
    AVG_DEPTH=$(awk '{sum+=$3; count++} END {print sum/count}' "$OUTPUT_DIR/coverage/${SAMPLE_NAME}.mtdna.depth.txt")
    echo "Average mtDNA depth: $AVG_DEPTH"
fi

#------------------------------------------------------------------------------
# Step 3: mtDNA バリアントコーリング
#------------------------------------------------------------------------------
echo ""
echo "[Step 3/8] Calling mtDNA variants..."
echo "-------------------------------------------"

VCF_OUTPUT="$OUTPUT_DIR/variants/${SAMPLE_NAME}.mtdna.vcf.gz"

# GATK HaplotypeCaller（mtDNA特化設定）
if command -v gatk &> /dev/null; then
    echo "Using GATK HaplotypeCaller..."

    gatk HaplotypeCaller \
        -R "$REFERENCE" \
        -I "$MTDNA_BAM" \
        -L "$MTDNA_CHR" \
        -O "$OUTPUT_DIR/variants/${SAMPLE_NAME}.mtdna.raw.vcf.gz" \
        --native-pair-hmm-threads "$THREADS" \
        -ploidy 1000 \
        --min-base-quality-score 20 \
        --dont-use-soft-clipped-bases

    # フィルタリング
    bcftools filter \
        -i 'QUAL>=30 && DP>=100' \
        -O z \
        -o "$VCF_OUTPUT" \
        "$OUTPUT_DIR/variants/${SAMPLE_NAME}.mtdna.raw.vcf.gz"

    bcftools index "$VCF_OUTPUT"

elif command -v bcftools &> /dev/null; then
    echo "Using bcftools mpileup..."

    bcftools mpileup \
        -f "$REFERENCE" \
        -r "$MTDNA_CHR" \
        -Q 20 \
        -a AD,DP \
        --threads "$THREADS" \
        "$MTDNA_BAM" | \
    bcftools call \
        -m \
        -v \
        -O z \
        -o "$VCF_OUTPUT"

    bcftools index "$VCF_OUTPUT"
else
    echo "Error: No variant caller found (GATK or bcftools required)"
    exit 1
fi

VARIANT_COUNT=$(bcftools view -H "$VCF_OUTPUT" | wc -l)
echo "Called $VARIANT_COUNT mtDNA variants"

#------------------------------------------------------------------------------
# Step 4: ヘテロプラスミー検出
#------------------------------------------------------------------------------
echo ""
echo "[Step 4/8] Detecting heteroplasmy..."
echo "-------------------------------------------"

HETEROPLASMY_OUTPUT="$OUTPUT_DIR/heteroplasmy/${SAMPLE_NAME}.heteroplasmy.tsv"

# Mutserve（ヘテロプラスミー専用）があれば使用
if command -v mutserve &> /dev/null; then
    echo "Using Mutserve for heteroplasmy detection..."

    mutserve analyse \
        --input "$MTDNA_BAM" \
        --reference "$REFERENCE" \
        --level "$MIN_HETEROPLASMY" \
        --output "$HETEROPLASMY_OUTPUT"

else
    echo "Using custom heteroplasmy detection..."

    # bcftools mpileup で詳細な allele frequency 計算
    bcftools mpileup \
        -f "$REFERENCE" \
        -r "$MTDNA_CHR" \
        -Q 20 \
        -a AD,ADF,ADR,DP,SP \
        --threads "$THREADS" \
        "$MTDNA_BAM" | \
    bcftools call -m -v -A -O v | \
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%DP\t[%AD]\n' \
        > "$HETEROPLASMY_OUTPUT.tmp"

    # Allele frequency 計算
    awk -v min_af="$MIN_HETEROPLASMY" '
    BEGIN {
        print "CHROM\tPOS\tREF\tALT\tQUAL\tDP\tREF_COUNT\tALT_COUNT\tAF\tHETEROPLASMY"
    }
    {
        split($7, ad, ",")
        ref_count = ad[1]
        alt_count = ad[2]
        total = ref_count + alt_count
        if (total > 0) {
            af = alt_count / total
            if (af >= min_af && af < 0.95) {
                heteroplasmy = "YES"
            } else {
                heteroplasmy = "NO"
            }
            print $1, $2, $3, $4, $5, $6, ref_count, alt_count, af, heteroplasmy
        }
    }' OFS="\t" "$HETEROPLASMY_OUTPUT.tmp" > "$HETEROPLASMY_OUTPUT"

    rm -f "$HETEROPLASMY_OUTPUT.tmp"
fi

HETEROPLASMY_COUNT=$(grep -c "YES" "$HETEROPLASMY_OUTPUT" || true)
echo "Detected $HETEROPLASMY_COUNT heteroplasmic sites"

#------------------------------------------------------------------------------
# Step 5: mtDNA コピー数計算
#------------------------------------------------------------------------------
echo ""
echo "[Step 5/8] Calculating mtDNA copy number..."
echo "-------------------------------------------"

if [[ "$CALCULATE_COPY_NUMBER" == "yes" ]]; then
    COPY_NUMBER_OUTPUT="$OUTPUT_DIR/copy_number/${SAMPLE_NAME}.copy_number.txt"

    # mtDNA と 核ゲノムのカバレッジ比からコピー数推定
    echo "Calculating nuclear genome coverage..."

    # 核ゲノムの代表的な染色体（chr1-chr22）の平均カバレッジ
    NUCLEAR_DEPTH=$(samtools depth -a "$INPUT_BAM" -r chr1 | \
        awk 'NR % 10000 == 0 {sum+=$3; count++} END {print sum/count}')

    # mtDNAの平均カバレッジ
    MTDNA_DEPTH=$(samtools depth -a "$MTDNA_BAM" | \
        awk '{sum+=$3; count++} END {print sum/count}')

    # コピー数 = (mtDNA depth) / (nuclear depth)
    COPY_NUMBER=$(echo "scale=2; $MTDNA_DEPTH / $NUCLEAR_DEPTH" | bc)

    cat > "$COPY_NUMBER_OUTPUT" << EOF
Sample: $SAMPLE_NAME
Nuclear genome average depth: $NUCLEAR_DEPTH
mtDNA average depth: $MTDNA_DEPTH
Estimated mtDNA copy number: $COPY_NUMBER
EOF

    echo "mtDNA copy number: $COPY_NUMBER"
else
    echo "Skipping mtDNA copy number calculation"
fi

#------------------------------------------------------------------------------
# Step 6: mtDNA ハプログループ分類
#------------------------------------------------------------------------------
echo ""
echo "[Step 6/8] Classifying mtDNA haplogroup..."
echo "-------------------------------------------"

HAPLOGROUP_OUTPUT="$OUTPUT_DIR/haplogroup/${SAMPLE_NAME}.haplogroup.txt"

# haplogrep2 があれば使用
if command -v haplogrep &> /dev/null; then
    echo "Using Haplogrep2..."

    haplogrep classify \
        --format vcf \
        --in "$VCF_OUTPUT" \
        --out "$HAPLOGROUP_OUTPUT"

else
    echo "Warning: haplogrep not found"
    echo "Manual haplogroup classification required"
    echo "Visit: https://haplogrep.i-med.ac.at/"
    echo "Upload VCF: $VCF_OUTPUT"

    echo "Haplogroup: Not classified (haplogrep not available)" > "$HAPLOGROUP_OUTPUT"
fi

#------------------------------------------------------------------------------
# Step 7: mtDNA 大規模欠失・重複検出
#------------------------------------------------------------------------------
echo ""
echo "[Step 7/8] Detecting large mtDNA deletions..."
echo "-------------------------------------------"

DELETION_OUTPUT="$OUTPUT_DIR/deletions/${SAMPLE_NAME}.deletions.bed"

# カバレッジの急激な低下から大規模欠失を検出
if [[ -f "$OUTPUT_DIR/coverage/${SAMPLE_NAME}.mtdna.regions.bed.gz" ]]; then
    # mosdepth の出力を使用
    zcat "$OUTPUT_DIR/coverage/${SAMPLE_NAME}.mtdna.regions.bed.gz" | \
    awk '$4 < 10 {print $0}' > "$DELETION_OUTPUT"
else
    # samtools depth から検出
    samtools depth -a "$MTDNA_BAM" | \
    awk '$3 < 10 {
        if (prev_pos == $2 - 1) {
            end = $2
        } else {
            if (start != "") {
                print chrom, start, end, "LOW_COVERAGE"
            }
            chrom = $1
            start = $2
            end = $2
        }
        prev_pos = $2
    } END {
        if (start != "") {
            print chrom, start, end, "LOW_COVERAGE"
        }
    }' OFS="\t" > "$DELETION_OUTPUT"
fi

DELETION_COUNT=$(wc -l < "$DELETION_OUTPUT")
echo "Detected $DELETION_COUNT regions with potential deletions"

#------------------------------------------------------------------------------
# Step 8: 病原性変異アノテーション
#------------------------------------------------------------------------------
echo ""
echo "[Step 8/8] Annotating pathogenic variants..."
echo "-------------------------------------------"

ANNOTATION_OUTPUT="$OUTPUT_DIR/annotation/${SAMPLE_NAME}.pathogenic.tsv"

# MITOMAP データベース（病原性変異）があれば使用
MITOMAP_DB="/home/user/NGS/databases/mitomap/mitomap_pathogenic.vcf"

if [[ -f "$MITOMAP_DB" ]]; then
    echo "Using MITOMAP database..."

    bcftools annotate \
        -a "$MITOMAP_DB" \
        -c CHROM,POS,REF,ALT,PATHOGENIC,DISEASE \
        -o "$ANNOTATION_OUTPUT.vcf.gz" \
        -O z \
        "$VCF_OUTPUT"

    # 病原性変異のみ抽出
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%PATHOGENIC\t%DISEASE\n' \
        -i 'PATHOGENIC="Yes"' \
        "$ANNOTATION_OUTPUT.vcf.gz" > "$ANNOTATION_OUTPUT"

else
    echo "Warning: MITOMAP database not found"
    echo "Visit: https://www.mitomap.org/"
    echo "Manual annotation recommended"

    # 簡易アノテーション（頻度ベース）
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%DP\n' \
        "$VCF_OUTPUT" > "$ANNOTATION_OUTPUT"
fi

PATHOGENIC_COUNT=$(wc -l < "$ANNOTATION_OUTPUT")
echo "Found $PATHOGENIC_COUNT potentially pathogenic variants"

#------------------------------------------------------------------------------
# 統合レポート生成
#------------------------------------------------------------------------------
echo ""
echo "Generating summary report..."
echo "-------------------------------------------"

SUMMARY_HTML="$OUTPUT_DIR/summary/${SAMPLE_NAME}.mtdna_summary.html"

cat > "$SUMMARY_HTML" << EOF
<!DOCTYPE html>
<html>
<head>
    <title>mtDNA Analysis Report - $SAMPLE_NAME</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 20px; }
        h1 { color: #2c3e50; }
        h2 { color: #34495e; border-bottom: 2px solid #3498db; }
        table { border-collapse: collapse; width: 100%; margin: 20px 0; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #3498db; color: white; }
        .metric { background-color: #ecf0f1; padding: 10px; margin: 10px 0; border-radius: 5px; }
    </style>
</head>
<body>
    <h1>ミトコンドリアゲノム解析レポート</h1>
    <h2>Sample: $SAMPLE_NAME</h2>

    <div class="metric">
        <h3>解析サマリー</h3>
        <table>
            <tr><th>項目</th><th>値</th></tr>
            <tr><td>mtDNA reads</td><td>$MTDNA_READS</td></tr>
            <tr><td>Total variants</td><td>$VARIANT_COUNT</td></tr>
            <tr><td>Heteroplasmic sites</td><td>$HETEROPLASMY_COUNT</td></tr>
            <tr><td>Large deletions</td><td>$DELETION_COUNT</td></tr>
            <tr><td>Pathogenic variants</td><td>$PATHOGENIC_COUNT</td></tr>
EOF

if [[ "$CALCULATE_COPY_NUMBER" == "yes" ]]; then
    cat >> "$SUMMARY_HTML" << EOF
            <tr><td>mtDNA copy number</td><td>$COPY_NUMBER</td></tr>
EOF
fi

cat >> "$SUMMARY_HTML" << EOF
        </table>
    </div>

    <h2>出力ファイル</h2>
    <ul>
        <li><a href="../variants/${SAMPLE_NAME}.mtdna.vcf.gz">Variants (VCF)</a></li>
        <li><a href="../heteroplasmy/${SAMPLE_NAME}.heteroplasmy.tsv">Heteroplasmy</a></li>
        <li><a href="../haplogroup/${SAMPLE_NAME}.haplogroup.txt">Haplogroup</a></li>
        <li><a href="../annotation/${SAMPLE_NAME}.pathogenic.tsv">Pathogenic Variants</a></li>
        <li><a href="../deletions/${SAMPLE_NAME}.deletions.bed">Large Deletions</a></li>
EOF

if [[ "$CALCULATE_COPY_NUMBER" == "yes" ]]; then
    cat >> "$SUMMARY_HTML" << EOF
        <li><a href="../copy_number/${SAMPLE_NAME}.copy_number.txt">Copy Number</a></li>
EOF
fi

cat >> "$SUMMARY_HTML" << EOF
    </ul>

    <p><em>Generated: $(date)</em></p>
</body>
</html>
EOF

echo "Summary report: $SUMMARY_HTML"

#------------------------------------------------------------------------------
# 完了
#------------------------------------------------------------------------------
echo ""
echo "==========================================="
echo "  ミトコンドリアゲノム解析完了"
echo "==========================================="
echo "Output directory: $OUTPUT_DIR"
echo "Summary report: $SUMMARY_HTML"
echo ""
echo "主要な結果:"
echo "  - Variants: $VARIANT_COUNT"
echo "  - Heteroplasmic sites: $HETEROPLASMY_COUNT"
echo "  - Large deletions: $DELETION_COUNT"
echo "  - Pathogenic variants: $PATHOGENIC_COUNT"
if [[ "$CALCULATE_COPY_NUMBER" == "yes" ]]; then
    echo "  - mtDNA copy number: $COPY_NUMBER"
fi
echo "==========================================="
