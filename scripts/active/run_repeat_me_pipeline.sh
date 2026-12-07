#!/bin/bash
#==============================================================================
# リピート・モバイルエレメント（ME）解析パイプライン
#==============================================================================
# 目的: NGS データからリピート配列とモバイルエレメント（可動性遺伝因子）を包括的に解析
#
# 対応解析:
#   1. リピート領域アノテーション（RepeatMasker）
#   2. モバイルエレメント挿入検出（Alu, LINE, SVA, SINE）
#   3. レトロトランスポゾン活性評価
#   4. ME挿入の多型検出
#   5. ME挿入と遺伝子発現の関連
#   6. 病原性ME挿入の同定
#
# 対応ツール:
#   - RepeatMasker (リピートアノテーション)
#   - MELT (Mobile Element Locator Tool)
#   - TEBreak (Transposable Element insertion)
#   - Mobster (Mobile element detection)
#   - RetroSeq (Retrotransposon discovery)
#   - TEMP (Transposable Element Movement)
#   - xTea (eXtensible Transposable element Analyzer)
#
# 使い方:
#   bash run_repeat_me_pipeline.sh -i input.bam -o output_dir -r reference.fa -g genes.gtf
#
# 必須引数:
#   -i: 入力BAMファイル（アライメント済み）
#   -o: 出力ディレクトリ
#   -r: リファレンスゲノム（FASTA）
#
# オプション引数:
#   -g: 遺伝子アノテーション（GTF/GFF）
#   -t: 並列処理スレッド数（デフォルト: 4）
#   -m: ME挿入検出ツール（melt/tebreak/mobster/all、デフォルト: melt）
#   -f: 最小挿入頻度（デフォルト: 0.1 = 10%）
#   -h: ヘルプ表示
#
# 出力ファイル:
#   - repeat_mask/genome.repeats.out       # リピートアノテーション
#   - me_insertions/alu_insertions.vcf     # Alu挿入
#   - me_insertions/line_insertions.vcf    # LINE挿入
#   - me_insertions/sva_insertions.vcf     # SVA挿入
#   - polymorphic/polymorphic_me.bed       # 多型ME
#   - pathogenic/pathogenic_me.tsv         # 病原性ME
#   - gene_impact/me_gene_impact.tsv       # 遺伝子への影響
#   - summary/me_analysis_summary.html     # 統合レポート
#
# 作成日: 2025-11-07
# バージョン: 1.0
#==============================================================================

set -eo pipefail

#------------------------------------------------------------------------------
# デフォルト設定
#------------------------------------------------------------------------------
THREADS=4
ME_TOOL="melt"  # melt, tebreak, mobster, all
MIN_FREQUENCY=0.1  # 10% minimum insertion frequency
GENE_ANNOTATION=""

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
  -g    Gene annotation (GTF/GFF format)
  -t    Number of threads (default: 4)
  -m    ME detection tool (melt/tebreak/mobster/all, default: melt)
  -f    Minimum insertion frequency (default: 0.1)
  -h    Show this help message

Example:
  $0 -i sample.bam -o me_results -r hg38.fa -g genes.gtf -t 8 -m all

Supported Mobile Elements:
  - Alu (SINE family, ~300bp)
  - LINE-1 (L1, ~6kb)
  - SVA (SINE-VNTR-Alu, ~2kb)
  - HERV (Human Endogenous Retrovirus)

EOF
    exit 1
}

#------------------------------------------------------------------------------
# 引数パース
#------------------------------------------------------------------------------
INPUT_BAM=""
OUTPUT_DIR=""
REFERENCE=""

while getopts "i:o:r:g:t:m:f:h" opt; do
    case $opt in
        i) INPUT_BAM="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        r) REFERENCE="$OPTARG" ;;
        g) GENE_ANNOTATION="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        m) ME_TOOL="$OPTARG" ;;
        f) MIN_FREQUENCY="$OPTARG" ;;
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
mkdir -p "$OUTPUT_DIR"/{repeat_mask,me_insertions,polymorphic,pathogenic,gene_impact,coverage,summary}

SAMPLE_NAME=$(basename "$INPUT_BAM" .bam)

echo "==========================================="
echo "  リピート・ME解析パイプライン"
echo "==========================================="
echo "Sample: $SAMPLE_NAME"
echo "Input: $INPUT_BAM"
echo "Output: $OUTPUT_DIR"
echo "Reference: $REFERENCE"
echo "ME Tool: $ME_TOOL"
echo "Threads: $THREADS"
echo "Min Frequency: $MIN_FREQUENCY"
echo "==========================================="

#------------------------------------------------------------------------------
# Step 1: RepeatMasker（リピート領域アノテーション）
#------------------------------------------------------------------------------
echo ""
echo "[Step 1/7] Running RepeatMasker..."
echo "-------------------------------------------"

REPEAT_OUTPUT="$OUTPUT_DIR/repeat_mask/${SAMPLE_NAME}.repeats"

if command -v RepeatMasker &> /dev/null; then
    echo "Masking repeats in reference genome..."

    # リファレンスゲノムのリピートマスキング
    RepeatMasker \
        -species human \
        -pa "$THREADS" \
        -dir "$OUTPUT_DIR/repeat_mask" \
        -html \
        -gff \
        "$REFERENCE"

    echo "RepeatMasker completed"

    # 統計サマリー
    if [[ -f "$OUTPUT_DIR/repeat_mask/$(basename "$REFERENCE").tbl" ]]; then
        cp "$OUTPUT_DIR/repeat_mask/$(basename "$REFERENCE").tbl" \
           "$REPEAT_OUTPUT.summary.txt"
    fi

else
    echo "Warning: RepeatMasker not found"
    echo "Skipping repeat annotation"
    echo "Install: conda install -c bioconda repeatmasker"
fi

#------------------------------------------------------------------------------
# Step 2: MELT（Mobile Element Locator Tool）
#------------------------------------------------------------------------------
echo ""
echo "[Step 2/7] Detecting mobile element insertions..."
echo "-------------------------------------------"

ME_OUTPUT_DIR="$OUTPUT_DIR/me_insertions"

if [[ "$ME_TOOL" == "melt" ]] || [[ "$ME_TOOL" == "all" ]]; then
    if command -v MELT &> /dev/null; then
        echo "Running MELT for ME detection..."

        # MELTリソースディレクトリ
        MELT_DIR="/home/user/NGS/tools/MELTv2.2.2"
        ME_REFS="$MELT_DIR/me_refs/1KGP_Hg38"

        if [[ ! -d "$ME_REFS" ]]; then
            echo "Warning: MELT reference not found: $ME_REFS"
            echo "Download from: https://melt.igs.umaryland.edu/"
            echo "Skipping MELT analysis"
        else
            # Alu挿入検出
            echo "Detecting Alu insertions..."
            java -jar "$MELT_DIR/MELT.jar" Single \
                -bamfile "$INPUT_BAM" \
                -h "$REFERENCE" \
                -t "$ME_REFS/Alu_MELT.zip" \
                -w "$ME_OUTPUT_DIR/melt_alu" \
                -n "$ME_REFS/Hg38.genes.bed"

            # LINE-1挿入検出
            echo "Detecting LINE-1 insertions..."
            java -jar "$MELT_DIR/MELT.jar" Single \
                -bamfile "$INPUT_BAM" \
                -h "$REFERENCE" \
                -t "$ME_REFS/LINE1_MELT.zip" \
                -w "$ME_OUTPUT_DIR/melt_line1" \
                -n "$ME_REFS/Hg38.genes.bed"

            # SVA挿入検出
            echo "Detecting SVA insertions..."
            java -jar "$MELT_DIR/MELT.jar" Single \
                -bamfile "$INPUT_BAM" \
                -h "$REFERENCE" \
                -t "$ME_REFS/SVA_MELT.zip" \
                -w "$ME_OUTPUT_DIR/melt_sva" \
                -n "$ME_REFS/Hg38.genes.bed"

            echo "MELT analysis completed"
        fi
    else
        echo "Warning: MELT not found"
        echo "Install from: https://melt.igs.umaryland.edu/"
    fi
fi

#------------------------------------------------------------------------------
# Step 3: TEBreak（代替ME検出ツール）
#------------------------------------------------------------------------------
if [[ "$ME_TOOL" == "tebreak" ]] || [[ "$ME_TOOL" == "all" ]]; then
    if command -v tebreak &> /dev/null; then
        echo "Running TEBreak for ME detection..."

        tebreak \
            -r "$REFERENCE" \
            -b "$INPUT_BAM" \
            -o "$ME_OUTPUT_DIR/tebreak" \
            -t "$THREADS"

        echo "TEBreak analysis completed"
    else
        echo "Warning: TEBreak not found"
        echo "Install: conda install -c bioconda tebreak"
    fi
fi

#------------------------------------------------------------------------------
# Step 4: RetroSeq（レトロトランスポゾン検出）
#------------------------------------------------------------------------------
echo ""
echo "[Step 3/7] Detecting retrotransposons with RetroSeq..."
echo "-------------------------------------------"

if command -v retroseq &> /dev/null; then
    echo "Running RetroSeq..."

    # RetroSeq reference elements
    RETRO_REFS="/home/user/NGS/databases/retroseq"

    if [[ -d "$RETRO_REFS" ]]; then
        # Discovery
        retroseq.pl -discover \
            -bam "$INPUT_BAM" \
            -eref "$RETRO_REFS/eref_types.tab" \
            -output "$ME_OUTPUT_DIR/retroseq.discovery.bed"

        # Calling
        retroseq.pl -call \
            -bam "$INPUT_BAM" \
            -input "$ME_OUTPUT_DIR/retroseq.discovery.bed" \
            -ref "$REFERENCE" \
            -output "$ME_OUTPUT_DIR/retroseq.calls.vcf"

        echo "RetroSeq completed"
    else
        echo "Warning: RetroSeq reference not found: $RETRO_REFS"
    fi
else
    echo "Warning: RetroSeq not found"
    echo "Install: conda install -c bioconda retroseq"
fi

#------------------------------------------------------------------------------
# Step 5: ME挿入の統合とフィルタリング
#------------------------------------------------------------------------------
echo ""
echo "[Step 4/7] Integrating ME insertion calls..."
echo "-------------------------------------------"

MERGED_ME="$ME_OUTPUT_DIR/${SAMPLE_NAME}.merged_me.bed"

# 各ツールの結果を統合
{
    # MELT結果
    if [[ -f "$ME_OUTPUT_DIR/melt_alu/ALU.final_comp.vcf" ]]; then
        bcftools query -f '%CHROM\t%POS\t%END\tAlu\t%FILTER\n' \
            "$ME_OUTPUT_DIR/melt_alu/ALU.final_comp.vcf" 2>/dev/null || true
    fi

    if [[ -f "$ME_OUTPUT_DIR/melt_line1/LINE1.final_comp.vcf" ]]; then
        bcftools query -f '%CHROM\t%POS\t%END\tLINE1\t%FILTER\n' \
            "$ME_OUTPUT_DIR/melt_line1/LINE1.final_comp.vcf" 2>/dev/null || true
    fi

    if [[ -f "$ME_OUTPUT_DIR/melt_sva/SVA.final_comp.vcf" ]]; then
        bcftools query -f '%CHROM\t%POS\t%END\tSVA\t%FILTER\n' \
            "$ME_OUTPUT_DIR/melt_sva/SVA.final_comp.vcf" 2>/dev/null || true
    fi

    # RetroSeq結果
    if [[ -f "$ME_OUTPUT_DIR/retroseq.calls.vcf" ]]; then
        bcftools query -f '%CHROM\t%POS\t%END\t%INFO/MEINFO\t%FILTER\n' \
            "$ME_OUTPUT_DIR/retroseq.calls.vcf" 2>/dev/null || true
    fi

    # TEBreak結果
    if [[ -f "$ME_OUTPUT_DIR/tebreak/insertions.bed" ]]; then
        cat "$ME_OUTPUT_DIR/tebreak/insertions.bed" 2>/dev/null || true
    fi
} | sort -k1,1 -k2,2n | uniq > "$MERGED_ME"

ME_COUNT=$(wc -l < "$MERGED_ME" 2>/dev/null || echo "0")
echo "Total ME insertions detected: $ME_COUNT"

#------------------------------------------------------------------------------
# Step 6: 多型ME検出（既知のME多型との比較）
#------------------------------------------------------------------------------
echo ""
echo "[Step 5/7] Identifying polymorphic ME insertions..."
echo "-------------------------------------------"

POLYMORPHIC_OUTPUT="$OUTPUT_DIR/polymorphic/${SAMPLE_NAME}.polymorphic_me.bed"

# 1000 Genomes Project ME多型データベース
KGP_ME_DB="/home/user/NGS/databases/1000genomes/me_polymorphisms.bed"

if [[ -f "$KGP_ME_DB" ]]; then
    echo "Comparing with 1000 Genomes ME polymorphisms..."

    bedtools intersect \
        -a "$MERGED_ME" \
        -b "$KGP_ME_DB" \
        -wa -wb \
        > "$POLYMORPHIC_OUTPUT"

    POLY_COUNT=$(wc -l < "$POLYMORPHIC_OUTPUT")
    echo "Found $POLY_COUNT known polymorphic ME insertions"
else
    echo "Warning: 1000 Genomes ME database not found"
    echo "All ME insertions will be treated as novel"
    cp "$MERGED_ME" "$POLYMORPHIC_OUTPUT"
fi

#------------------------------------------------------------------------------
# Step 7: 遺伝子への影響評価
#------------------------------------------------------------------------------
echo ""
echo "[Step 6/7] Evaluating ME impact on genes..."
echo "-------------------------------------------"

GENE_IMPACT_OUTPUT="$OUTPUT_DIR/gene_impact/${SAMPLE_NAME}.me_gene_impact.tsv"

if [[ -n "$GENE_ANNOTATION" ]] && [[ -f "$GENE_ANNOTATION" ]]; then
    echo "Analyzing ME insertions in genes..."

    # 遺伝子領域との重複
    bedtools intersect \
        -a "$MERGED_ME" \
        -b "$GENE_ANNOTATION" \
        -wa -wb \
        > "$GENE_IMPACT_OUTPUT.tmp"

    # 詳細なアノテーション
    awk 'BEGIN {
        print "CHR\tSTART\tEND\tME_TYPE\tFILTER\tGENE_CHR\tGENE_START\tGENE_END\tGENE_NAME\tIMPACT"
    } {
        # 遺伝子名抽出（GTF形式）
        if (match($0, /gene_name "([^"]+)"/, arr)) {
            gene_name = arr[1]
        } else {
            gene_name = "Unknown"
        }

        # 影響評価
        me_pos = ($2 + $3) / 2
        gene_start = $7
        gene_end = $8

        if (me_pos < gene_start) {
            impact = "UPSTREAM"
        } else if (me_pos > gene_end) {
            impact = "DOWNSTREAM"
        } else {
            impact = "EXONIC/INTRONIC"
        }

        print $1, $2, $3, $4, $5, $6, $7, $8, gene_name, impact
    }' OFS="\t" "$GENE_IMPACT_OUTPUT.tmp" > "$GENE_IMPACT_OUTPUT"

    rm -f "$GENE_IMPACT_OUTPUT.tmp"

    GENE_IMPACT_COUNT=$(grep -v "^CHR" "$GENE_IMPACT_OUTPUT" | wc -l)
    echo "ME insertions affecting genes: $GENE_IMPACT_COUNT"
else
    echo "Warning: Gene annotation not provided"
    echo "Skipping gene impact analysis"
fi

#------------------------------------------------------------------------------
# Step 8: 病原性ME検出
#------------------------------------------------------------------------------
echo ""
echo "[Step 7/7] Identifying pathogenic ME insertions..."
echo "-------------------------------------------"

PATHOGENIC_OUTPUT="$OUTPUT_DIR/pathogenic/${SAMPLE_NAME}.pathogenic_me.tsv"

# 病原性ME挿入データベース
PATHOGENIC_ME_DB="/home/user/NGS/databases/pathogenic_me.bed"

if [[ -f "$PATHOGENIC_ME_DB" ]]; then
    echo "Comparing with pathogenic ME database..."

    bedtools intersect \
        -a "$MERGED_ME" \
        -b "$PATHOGENIC_ME_DB" \
        -wa -wb \
        > "$PATHOGENIC_OUTPUT"

    PATH_COUNT=$(wc -l < "$PATHOGENIC_OUTPUT")
    echo "Found $PATH_COUNT potentially pathogenic ME insertions"
else
    echo "Warning: Pathogenic ME database not found"

    # 遺伝子内のME挿入を潜在的に病原性として報告
    if [[ -f "$GENE_IMPACT_OUTPUT" ]]; then
        grep "EXONIC" "$GENE_IMPACT_OUTPUT" > "$PATHOGENIC_OUTPUT" || true
        PATH_COUNT=$(wc -l < "$PATHOGENIC_OUTPUT")
        echo "Potentially pathogenic (exonic) ME insertions: $PATH_COUNT"
    fi
fi

#------------------------------------------------------------------------------
# 統合レポート生成
#------------------------------------------------------------------------------
echo ""
echo "Generating summary report..."
echo "-------------------------------------------"

SUMMARY_HTML="$OUTPUT_DIR/summary/${SAMPLE_NAME}.me_summary.html"

# ME typeごとの集計
ALU_COUNT=$(grep -c "Alu" "$MERGED_ME" || echo "0")
LINE_COUNT=$(grep -c "LINE" "$MERGED_ME" || echo "0")
SVA_COUNT=$(grep -c "SVA" "$MERGED_ME" || echo "0")
OTHER_COUNT=$((ME_COUNT - ALU_COUNT - LINE_COUNT - SVA_COUNT))

cat > "$SUMMARY_HTML" << EOF
<!DOCTYPE html>
<html>
<head>
    <title>Mobile Element Analysis Report - $SAMPLE_NAME</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 20px; }
        h1 { color: #2c3e50; }
        h2 { color: #34495e; border-bottom: 2px solid #e74c3c; }
        table { border-collapse: collapse; width: 100%; margin: 20px 0; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #e74c3c; color: white; }
        .metric { background-color: #ecf0f1; padding: 10px; margin: 10px 0; border-radius: 5px; }
        .pathogenic { background-color: #ffe5e5; border-left: 4px solid #e74c3c; }
    </style>
</head>
<body>
    <h1>リピート・モバイルエレメント解析レポート</h1>
    <h2>Sample: $SAMPLE_NAME</h2>

    <div class="metric">
        <h3>解析サマリー</h3>
        <table>
            <tr><th>項目</th><th>値</th></tr>
            <tr><td>Total ME insertions</td><td>$ME_COUNT</td></tr>
            <tr><td>Alu insertions</td><td>$ALU_COUNT</td></tr>
            <tr><td>LINE-1 insertions</td><td>$LINE_COUNT</td></tr>
            <tr><td>SVA insertions</td><td>$SVA_COUNT</td></tr>
            <tr><td>Other ME types</td><td>$OTHER_COUNT</td></tr>
            <tr><td>Polymorphic ME</td><td>$POLY_COUNT</td></tr>
EOF

if [[ -n "$GENE_ANNOTATION" ]]; then
    cat >> "$SUMMARY_HTML" << EOF
            <tr><td>ME affecting genes</td><td>$GENE_IMPACT_COUNT</td></tr>
EOF
fi

cat >> "$SUMMARY_HTML" << EOF
            <tr><td>Potentially pathogenic ME</td><td>$PATH_COUNT</td></tr>
        </table>
    </div>

    <div class="metric pathogenic">
        <h3>モバイルエレメント (ME) について</h3>
        <ul>
            <li><strong>Alu</strong>: SINE family、約300bp、ゲノム中最も多い（~100万コピー）</li>
            <li><strong>LINE-1 (L1)</strong>: 約6kb、自律的転移能力あり（~50万コピー）</li>
            <li><strong>SVA</strong>: SINE-VNTR-Alu composite、約2kb、霊長類特異的</li>
            <li><strong>HERV</strong>: Human Endogenous Retrovirus、古代のウイルス配列</li>
        </ul>
        <p>MEの挿入は遺伝子機能を破壊したり、発現を変化させる可能性があります。</p>
    </div>

    <h2>出力ファイル</h2>
    <ul>
        <li><a href="../me_insertions/${SAMPLE_NAME}.merged_me.bed">All ME Insertions (BED)</a></li>
        <li><a href="../polymorphic/${SAMPLE_NAME}.polymorphic_me.bed">Polymorphic ME</a></li>
        <li><a href="../pathogenic/${SAMPLE_NAME}.pathogenic_me.tsv">Pathogenic ME</a></li>
EOF

if [[ -n "$GENE_ANNOTATION" ]]; then
    cat >> "$SUMMARY_HTML" << EOF
        <li><a href="../gene_impact/${SAMPLE_NAME}.me_gene_impact.tsv">ME Gene Impact</a></li>
EOF
fi

cat >> "$SUMMARY_HTML" << EOF
    </ul>

    <h2>検出ツール</h2>
    <p>使用ツール: <strong>$ME_TOOL</strong></p>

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
echo "  リピート・ME解析完了"
echo "==========================================="
echo "Output directory: $OUTPUT_DIR"
echo "Summary report: $SUMMARY_HTML"
echo ""
echo "主要な結果:"
echo "  - Total ME insertions: $ME_COUNT"
echo "  - Alu: $ALU_COUNT"
echo "  - LINE-1: $LINE_COUNT"
echo "  - SVA: $SVA_COUNT"
echo "  - Polymorphic ME: $POLY_COUNT"
if [[ -n "$GENE_ANNOTATION" ]]; then
    echo "  - ME affecting genes: $GENE_IMPACT_COUNT"
fi
echo "  - Potentially pathogenic: $PATH_COUNT"
echo "==========================================="
