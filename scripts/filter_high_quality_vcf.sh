#!/bin/bash
set -euo pipefail

# ============================================================================
# VCF Quality Filtering Script
# 質の高いバリアントのみをPASSにする
# ============================================================================

# === 使用方法 ===
# ./filter_high_quality_vcf.sh input.vcf.gz output_dir [min_qual] [min_dp] [min_gq]
#
# 引数:
#   input.vcf.gz: 入力VCFファイル（gzip圧縮可）
#   output_dir:   出力ディレクトリ
#   min_qual:     QUALの最小値（デフォルト: 30）
#   min_dp:       DPの最小値（デフォルト: 10）
#   min_gq:       GQの最小値（デフォルト: 20）

# === 設定 ===
INPUT_VCF="${1:-}"
OUTPUT_DIR="${2:-}"
MIN_QUAL="${3:-30}"
MIN_DP="${4:-10}"
MIN_GQ="${5:-20}"

# 引数チェック
if [ -z "$INPUT_VCF" ] || [ -z "$OUTPUT_DIR" ]; then
    echo "使用方法: $0 input.vcf.gz output_dir [min_qual] [min_dp] [min_gq]"
    echo ""
    echo "例:"
    echo "  $0 input.vcf.gz output_dir"
    echo "  $0 input.vcf.gz output_dir 30 10 20"
    echo "  $0 input.vcf.gz output_dir 50 20 30  # 厳格なフィルター"
    exit 1
fi

# 入力ファイルの存在確認
if [ ! -f "$INPUT_VCF" ]; then
    echo "エラー: 入力ファイルが見つかりません: $INPUT_VCF"
    exit 1
fi

# 出力ディレクトリの作成
mkdir -p "$OUTPUT_DIR"

# ログファイル
LOG_FILE="${OUTPUT_DIR}/filtering.log"

echo "==========================================" | tee "$LOG_FILE"
echo "VCF Quality Filtering" | tee -a "$LOG_FILE"
echo "==========================================" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "入力ファイル: $INPUT_VCF" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: $OUTPUT_DIR" | tee -a "$LOG_FILE"
echo "最小 QUAL: $MIN_QUAL" | tee -a "$LOG_FILE"
echo "最小 DP: $MIN_DP" | tee -a "$LOG_FILE"
echo "最小 GQ: $MIN_GQ" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# === 1. FILTERフィールドの分布を確認 ===
echo "=== 1. FILTERフィールドの分布を確認 ===" | tee -a "$LOG_FILE"
FILTER_DIST="${OUTPUT_DIR}/filter_distribution.txt"
zcat "$INPUT_VCF" 2>/dev/null | \
  grep -v "^##" | \
  awk -F'\t' 'NR>1 {print $7}' | \
  sort | uniq -c | sort -rn > "$FILTER_DIST"

cat "$FILTER_DIST" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# 総バリアント数を取得
TOTAL_VARIANTS=$(zcat "$INPUT_VCF" 2>/dev/null | grep -v "^##" | tail -n +2 | wc -l)
echo "総バリアント数: $TOTAL_VARIANTS" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# === 2. 品質フィルターを適用 ===
echo "=== 2. 品質フィルターを適用 ===" | tee -a "$LOG_FILE"
FILTERED_VCF="${OUTPUT_DIR}/filtered.vcf.gz"

# bcftoolsが利用可能か確認
if ! command -v bcftools &> /dev/null; then
    echo "エラー: bcftoolsが見つかりません"
    echo "conda環境をアクティベートしてください:"
    echo "  conda activate wes"
    exit 1
fi

# フィルター条件を構築
FILTER_EXPR="QUAL>=$MIN_QUAL && INFO/DP>=$MIN_DP && FORMAT/GQ>=$MIN_GQ && FORMAT/DP>=$MIN_DP"

echo "フィルター条件: $FILTER_EXPR" | tee -a "$LOG_FILE"

bcftools filter \
  -i "$FILTER_EXPR" \
  -s PASS \
  "$INPUT_VCF" \
  -Oz -o "$FILTERED_VCF" 2>&1 | tee -a "$LOG_FILE"

if [ $? -ne 0 ]; then
    echo "エラー: bcftools filterが失敗しました" | tee -a "$LOG_FILE"
    exit 1
fi

# インデックス作成
echo "インデックスを作成中..." | tee -a "$LOG_FILE"
bcftools index -t "$FILTERED_VCF" 2>&1 | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"

# === 3. PASSバリアントのみを抽出 ===
echo "=== 3. PASSバリアントのみを抽出 ===" | tee -a "$LOG_FILE"
PASS_VCF="${OUTPUT_DIR}/pass_only.vcf.gz"

bcftools view -f PASS "$FILTERED_VCF" \
  -Oz -o "$PASS_VCF" 2>&1 | tee -a "$LOG_FILE"

if [ $? -ne 0 ]; then
    echo "エラー: bcftools viewが失敗しました" | tee -a "$LOG_FILE"
    exit 1
fi

# インデックス作成
bcftools index -t "$PASS_VCF" 2>&1 | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"

# === 4. 結果を確認 ===
echo "=== 4. 結果を確認 ===" | tee -a "$LOG_FILE"

FILTERED_COUNT=$(bcftools view -H "$FILTERED_VCF" 2>/dev/null | wc -l)
PASS_COUNT=$(bcftools view -H "$PASS_VCF" 2>/dev/null | wc -l)
FILTERED_OUT=$((TOTAL_VARIANTS - FILTERED_COUNT))
PASS_RATE=$(awk "BEGIN {printf \"%.2f\", ($PASS_COUNT/$TOTAL_VARIANTS)*100}")

echo "総バリアント数:        $TOTAL_VARIANTS" | tee -a "$LOG_FILE"
echo "フィルター後バリアント数: $FILTERED_COUNT" | tee -a "$LOG_FILE"
echo "PASSバリアント数:      $PASS_COUNT" | tee -a "$LOG_FILE"
echo "フィルターアウト数:     $FILTERED_OUT" | tee -a "$LOG_FILE"
echo "PASS率:                ${PASS_RATE}%" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# === 5. FILTERフィールドの分布を再確認 ===
echo "=== 5. フィルター後のFILTERフィールド分布 ===" | tee -a "$LOG_FILE"
FILTER_DIST_AFTER="${OUTPUT_DIR}/filter_distribution_after.txt"
zcat "$FILTERED_VCF" 2>/dev/null | \
  grep -v "^##" | \
  awk -F'\t' 'NR>1 {print $7}' | \
  sort | uniq -c | sort -rn > "$FILTER_DIST_AFTER"

cat "$FILTER_DIST_AFTER" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# === 完了 ===
echo "==========================================" | tee -a "$LOG_FILE"
echo "フィルタリング完了: $(date)" | tee -a "$LOG_FILE"
echo "==========================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "出力ファイル:" | tee -a "$LOG_FILE"
echo "  - $FILTERED_VCF" | tee -a "$LOG_FILE"
echo "  - $PASS_VCF" | tee -a "$LOG_FILE"
echo "  - $LOG_FILE" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "✅ 完了!" | tee -a "$LOG_FILE"






































