#!/bin/bash
#==============================================================================
# VEP結果パース解析パイプライン
#==============================================================================
# 目的: VEP annotated VCFファイルを解析し、病原性バリアントを抽出
#
# 実行内容:
#   1. VEP VCFファイルのパース（TSV変換）
#   2. 病原性バリアント抽出（全バリアント）
#   3. 病原性バリアント抽出（pathogenic only）
#   4. 遺伝モード別フィルタリング（de novo, recessive, dominant）
#   5. 統合レポート生成
#
# 使い方:
#   bash run_vep_parsing.sh
#
# 出力:
#   - {Pedigree}_all_variants.tsv
#   - {Pedigree}_pathogenic.tsv
#   - {Pedigree}_de_novo.tsv
#   - {Pedigree}_recessive.tsv
#   - {Pedigree}_dominant.tsv
#   - {Pedigree}_summary_report.txt
#
# 作成日: 2025-11-17
#==============================================================================

set -eo pipefail

#------------------------------------------------------------------------------
# 設定
#------------------------------------------------------------------------------
BASE_DIR="/home/user/NGS"
VEP_DIR="$BASE_DIR/results/vep_analysis"
OUTPUT_DIR="$BASE_DIR/results/vep_parsed"
SCRIPT_DIR="$BASE_DIR/scripts/active/vcf_annotation"

# パーサースクリプト
PARSER="$SCRIPT_DIR/parse_vep_comprehensive.py"

# 閾値設定
AF_THRESHOLD=0.01  # 1% (rare variants)
AF_VERY_RARE=0.001  # 0.1% (very rare)

#------------------------------------------------------------------------------
# 出力ディレクトリ作成
#------------------------------------------------------------------------------
mkdir -p "$OUTPUT_DIR"/{Pedigree1,Pedigree2,Pedigree3}

echo "==========================================="
echo "  VEP結果パース解析パイプライン"
echo "==========================================="
echo "VEP directory:    $VEP_DIR"
echo "Output directory: $OUTPUT_DIR"
echo "AF threshold:     $AF_THRESHOLD (rare)"
echo "AF very rare:     $AF_VERY_RARE"
echo "==========================================="
echo ""

#------------------------------------------------------------------------------
# 各Pedigreeの解析
#------------------------------------------------------------------------------
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "=========================================="
    echo "  Processing: $PEDIGREE"
    echo "=========================================="

    VCF_FILE="$VEP_DIR/$PEDIGREE/${PEDIGREE}_joint_vep.vcf.gz"
    PEDIGREE_OUTPUT="$OUTPUT_DIR/$PEDIGREE"

    if [ ! -f "$VCF_FILE" ]; then
        echo "Warning: VCF file not found: $VCF_FILE"
        echo "Skipping $PEDIGREE"
        echo ""
        continue
    fi

    echo "VCF file: $VCF_FILE"
    echo ""

    #--------------------------------------------------------------------------
    # Step 1: 全バリアントのパース（AF < 0.01）
    #--------------------------------------------------------------------------
    echo "[Step 1/5] Parsing all rare variants (AF < $AF_THRESHOLD)..."

    ALL_VARIANTS="$PEDIGREE_OUTPUT/${PEDIGREE}_all_variants.tsv"

    python3 "$PARSER" \
        -i "$VCF_FILE" \
        -o "$ALL_VARIANTS" \
        -a "$AF_THRESHOLD"

    echo "✅ Output: $ALL_VARIANTS"
    echo ""

    #--------------------------------------------------------------------------
    # Step 2: 病原性バリアントのみ抽出
    #--------------------------------------------------------------------------
    echo "[Step 2/5] Extracting pathogenic variants only..."

    PATHOGENIC="$PEDIGREE_OUTPUT/${PEDIGREE}_pathogenic.tsv"

    python3 "$PARSER" \
        -i "$VCF_FILE" \
        -o "$PATHOGENIC" \
        -a "$AF_THRESHOLD" \
        --pathogenic-only

    echo "✅ Output: $PATHOGENIC"
    echo ""

    #--------------------------------------------------------------------------
    # Step 3: 超レアバリアント（AF < 0.001）
    #--------------------------------------------------------------------------
    echo "[Step 3/5] Extracting very rare variants (AF < $AF_VERY_RARE)..."

    VERY_RARE="$PEDIGREE_OUTPUT/${PEDIGREE}_very_rare.tsv"

    python3 "$PARSER" \
        -i "$VCF_FILE" \
        -o "$VERY_RARE" \
        -a "$AF_VERY_RARE"

    echo "✅ Output: $VERY_RARE"
    echo ""

    #--------------------------------------------------------------------------
    # Step 4: 遺伝モード別フィルタリング
    #--------------------------------------------------------------------------
    echo "[Step 4/5] Filtering by inheritance mode..."

    # De novo variants
    DE_NOVO="$PEDIGREE_OUTPUT/${PEDIGREE}_de_novo.tsv"
    if [ -f "$ALL_VARIANTS" ]; then
        awk -F'\t' 'NR==1 || $26 == "DE_NOVO"' "$ALL_VARIANTS" > "$DE_NOVO"
        DE_NOVO_COUNT=$(grep -v "^CHROM" "$DE_NOVO" | wc -l)
        echo "  De novo variants: $DE_NOVO_COUNT"
    fi

    # Recessive variants (homozygous + compound het)
    RECESSIVE="$PEDIGREE_OUTPUT/${PEDIGREE}_recessive.tsv"
    if [ -f "$ALL_VARIANTS" ]; then
        awk -F'\t' 'NR==1 || $26 ~ /RECESSIVE/' "$ALL_VARIANTS" > "$RECESSIVE"
        RECESSIVE_COUNT=$(grep -v "^CHROM" "$RECESSIVE" | wc -l)
        echo "  Recessive variants: $RECESSIVE_COUNT"
    fi

    # Dominant variants
    DOMINANT="$PEDIGREE_OUTPUT/${PEDIGREE}_dominant.tsv"
    if [ -f "$ALL_VARIANTS" ]; then
        awk -F'\t' 'NR==1 || $26 ~ /DOMINANT/' "$ALL_VARIANTS" > "$DOMINANT"
        DOMINANT_COUNT=$(grep -v "^CHROM" "$DOMINANT" | wc -l)
        echo "  Dominant variants: $DOMINANT_COUNT"
    fi

    echo ""

    #--------------------------------------------------------------------------
    # Step 5: サマリーレポート生成
    #--------------------------------------------------------------------------
    echo "[Step 5/5] Generating summary report..."

    SUMMARY="$PEDIGREE_OUTPUT/${PEDIGREE}_summary_report.txt"

    cat > "$SUMMARY" << EOF
================================================================================
VEP解析結果サマリーレポート
================================================================================
Pedigree:     $PEDIGREE
Generated:    $(date)
VCF File:     $VCF_FILE
Output Dir:   $PEDIGREE_OUTPUT

================================================================================
解析設定
================================================================================
AF threshold (rare):       $AF_THRESHOLD
AF threshold (very rare):  $AF_VERY_RARE

================================================================================
バリアント統計
================================================================================
EOF

    # 統計計算
    if [ -f "$ALL_VARIANTS" ]; then
        TOTAL_VARIANTS=$(grep -v "^CHROM" "$ALL_VARIANTS" | wc -l)
        echo "Total rare variants (AF < $AF_THRESHOLD):    $TOTAL_VARIANTS" >> "$SUMMARY"
    fi

    if [ -f "$PATHOGENIC" ]; then
        PATHOGENIC_COUNT=$(grep -v "^CHROM" "$PATHOGENIC" | wc -l)
        echo "Pathogenic variants:                         $PATHOGENIC_COUNT" >> "$SUMMARY"
    fi

    if [ -f "$VERY_RARE" ]; then
        VERY_RARE_COUNT=$(grep -v "^CHROM" "$VERY_RARE" | wc -l)
        echo "Very rare variants (AF < $AF_VERY_RARE):      $VERY_RARE_COUNT" >> "$SUMMARY"
    fi

    echo "" >> "$SUMMARY"
    echo "=================================================================================" >> "$SUMMARY"
    echo "遺伝モード別統計" >> "$SUMMARY"
    echo "=================================================================================" >> "$SUMMARY"

    if [ -f "$DE_NOVO" ]; then
        echo "De novo variants:                            $DE_NOVO_COUNT" >> "$SUMMARY"
    fi

    if [ -f "$RECESSIVE" ]; then
        echo "Recessive variants:                          $RECESSIVE_COUNT" >> "$SUMMARY"
    fi

    if [ -f "$DOMINANT" ]; then
        echo "Dominant variants:                           $DOMINANT_COUNT" >> "$SUMMARY"
    fi

    echo "" >> "$SUMMARY"
    echo "=================================================================================" >> "$SUMMARY"
    echo "出力ファイル" >> "$SUMMARY"
    echo "=================================================================================" >> "$SUMMARY"
    echo "All variants:        $ALL_VARIANTS" >> "$SUMMARY"
    echo "Pathogenic only:     $PATHOGENIC" >> "$SUMMARY"
    echo "Very rare:           $VERY_RARE" >> "$SUMMARY"
    echo "De novo:             $DE_NOVO" >> "$SUMMARY"
    echo "Recessive:           $RECESSIVE" >> "$SUMMARY"
    echo "Dominant:            $DOMINANT" >> "$SUMMARY"
    echo "" >> "$SUMMARY"

    # Top pathogenic genes
    echo "=================================================================================" >> "$SUMMARY"
    echo "Top 20病原性バリアントを含む遺伝子" >> "$SUMMARY"
    echo "=================================================================================" >> "$SUMMARY"

    if [ -f "$PATHOGENIC" ]; then
        awk -F'\t' 'NR>1 {print $27}' "$PATHOGENIC" | sort | uniq -c | sort -rn | head -20 >> "$SUMMARY"
    fi

    echo "" >> "$SUMMARY"
    echo "=================================================================================" >> "$SUMMARY"

    echo "✅ Summary report: $SUMMARY"
    cat "$SUMMARY"
    echo ""
    echo "=========================================="
    echo "  $PEDIGREE: 完了"
    echo "=========================================="
    echo ""
    echo ""

done

#------------------------------------------------------------------------------
# 全体サマリー
#------------------------------------------------------------------------------
GLOBAL_SUMMARY="$OUTPUT_DIR/GLOBAL_SUMMARY.txt"

echo "==========================================="
echo "  全Pedigree統合サマリー生成"
echo "==========================================="

cat > "$GLOBAL_SUMMARY" << EOF
================================================================================
全Pedigree VEP解析統合サマリー
================================================================================
Generated: $(date)

================================================================================
Pedigree別統計
================================================================================
EOF

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    SUMMARY="$OUTPUT_DIR/$PEDIGREE/${PEDIGREE}_summary_report.txt"
    if [ -f "$SUMMARY" ]; then
        echo "" >> "$GLOBAL_SUMMARY"
        echo "--- $PEDIGREE ---" >> "$GLOBAL_SUMMARY"
        grep -E "Total rare|Pathogenic|De novo|Recessive|Dominant" "$SUMMARY" >> "$GLOBAL_SUMMARY" || true
    fi
done

echo "" >> "$GLOBAL_SUMMARY"
echo "=================================================================================" >> "$GLOBAL_SUMMARY"
echo "出力ディレクトリ" >> "$GLOBAL_SUMMARY"
echo "=================================================================================" >> "$GLOBAL_SUMMARY"
echo "$OUTPUT_DIR" >> "$GLOBAL_SUMMARY"
echo "" >> "$GLOBAL_SUMMARY"

cat "$GLOBAL_SUMMARY"

echo ""
echo "==========================================="
echo "  全処理完了"
echo "==========================================="
echo "Global Summary: $GLOBAL_SUMMARY"
echo ""
echo "各Pedigreeの結果:"
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    echo "  - $OUTPUT_DIR/$PEDIGREE/"
done
echo "==========================================="
