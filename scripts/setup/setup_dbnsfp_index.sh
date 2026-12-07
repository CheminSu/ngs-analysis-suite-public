#!/bin/bash
###############################################################################
# setup_dbnsfp_index.sh
# dbNSFP 5.1aデータベースにtabixインデックスを作成
#
# 使い方:
#   ./setup_dbnsfp_index.sh
#
###############################################################################

set -Eeuo pipefail

DBNSFP_DIR="/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a"

echo "================================================================"
echo "dbNSFP 5.1a インデックス作成"
echo "================================================================"
echo "ディレクトリ: ${DBNSFP_DIR}"
echo ""

cd "${DBNSFP_DIR}"

# 染色体ファイル一覧
CHR_FILES=$(ls dbNSFP5.1a_variant.chr*.gz 2>/dev/null || echo "")

if [ -z "$CHR_FILES" ]; then
  echo "エラー: dbNSFPファイルが見つかりません"
  exit 1
fi

TOTAL_FILES=$(echo "$CHR_FILES" | wc -l)
echo "対象ファイル数: ${TOTAL_FILES}"
echo ""

COUNT=0
for FILE in $CHR_FILES; do
  COUNT=$((COUNT + 1))
  CHR=$(echo "$FILE" | sed 's/dbNSFP5.1a_variant.chr//' | sed 's/.gz//')

  echo "[${COUNT}/${TOTAL_FILES}] chr${CHR} 処理中..."

  # インデックスが既に存在する場合はスキップ
  if [ -f "${FILE}.tbi" ]; then
    echo "  ✓ インデックス既存 - スキップ"
    continue
  fi

  # ファイルサイズ確認
  SIZE=$(du -h "$FILE" | cut -f1)
  echo "  ファイルサイズ: ${SIZE}"

  # tabixインデックス作成
  # dbNSFPのフォーマット: 1列目=chr, 2列目=pos(1-based)
  echo "  インデックス作成中..."

  # dbNSFPは1-basedで、1列目がchr、2列目がpos
  # -s 1: sequence column (chromosome)
  # -b 2: begin position column
  # -e 2: end position column (同じ)
  # -c '#': comment character
  tabix -s 1 -b 2 -e 2 -c '#' "$FILE" 2>&1 || {
    echo "  ⚠️  警告: tabix実行でエラーが発生しました"
    echo "  ファイル形式を確認しています..."

    # ヘッダー確認
    zcat "$FILE" | head -5

    continue
  }

  if [ -f "${FILE}.tbi" ]; then
    TBI_SIZE=$(du -h "${FILE}.tbi" | cut -f1)
    echo "  ✅ 完了 (インデックスサイズ: ${TBI_SIZE})"
  else
    echo "  ❌ インデックス作成失敗"
  fi

  echo ""
done

echo "================================================================"
echo "インデックス作成完了"
echo "================================================================"

# 結果確認
echo ""
echo "結果サマリ:"
TOTAL=$(ls dbNSFP5.1a_variant.chr*.gz 2>/dev/null | wc -l)
WITH_INDEX=$(ls dbNSFP5.1a_variant.chr*.gz.tbi 2>/dev/null | wc -l)

echo "  総ファイル数: ${TOTAL}"
echo "  インデックス有: ${WITH_INDEX}"

if [ "$TOTAL" -eq "$WITH_INDEX" ]; then
  echo ""
  echo "✅ 全ファイルにインデックスが作成されました"
else
  MISSING=$((TOTAL - WITH_INDEX))
  echo "  未作成: ${MISSING}"
  echo ""
  echo "⚠️  一部のファイルでインデックス作成に失敗しました"
  echo ""
  echo "インデックスが無いファイル:"
  for FILE in $(ls dbNSFP5.1a_variant.chr*.gz 2>/dev/null); do
    if [ ! -f "${FILE}.tbi" ]; then
      echo "  - $FILE"
    fi
  done
fi

echo ""
echo "================================================================"
