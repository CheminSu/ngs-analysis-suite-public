#!/bin/bash
###############################################################################
# recompress_dbnsfp_to_bgzip.sh
# dbNSFP 5.1aファイルをgzipからBGZIP形式に再圧縮
#
# 使い方:
#   ./recompress_dbnsfp_to_bgzip.sh
#
# 注意:
#   - 37GB以上の空き容量が必要
#   - 数時間かかる可能性があります
###############################################################################

set -Eeuo pipefail

DBNSFP_DIR="/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a"
BACKUP_DIR="${DBNSFP_DIR}/original_gzip_backup"
LOG_FILE="/home/user/NGS/logs/dbnsfp_bgzip_recompression.log"

echo "================================================================" | tee "$LOG_FILE"
echo "dbNSFP 5.1a BGZIP再圧縮" | tee -a "$LOG_FILE"
echo "================================================================" | tee -a "$LOG_FILE"
echo "ディレクトリ: ${DBNSFP_DIR}" | tee -a "$LOG_FILE"
echo "ログファイル: ${LOG_FILE}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

cd "${DBNSFP_DIR}"

# バックアップディレクトリ作成
mkdir -p "${BACKUP_DIR}"

# 染色体ファイル一覧
CHR_FILES=$(ls dbNSFP5.1a_variant.chr*.gz 2>/dev/null || echo "")

if [ -z "$CHR_FILES" ]; then
  echo "エラー: dbNSFPファイルが見つかりません" | tee -a "$LOG_FILE"
  exit 1
fi

TOTAL_FILES=$(echo "$CHR_FILES" | wc -l)
echo "対象ファイル数: ${TOTAL_FILES}" | tee -a "$LOG_FILE"

# ディスク空き容量確認
AVAILABLE_SPACE=$(df -BG . | tail -1 | awk '{print $4}' | sed 's/G//')
REQUIRED_SPACE=100  # 最低100GB必要

if [ "$AVAILABLE_SPACE" -lt "$REQUIRED_SPACE" ]; then
  echo "警告: ディスク空き容量が不足している可能性があります" | tee -a "$LOG_FILE"
  echo "  利用可能: ${AVAILABLE_SPACE}GB" | tee -a "$LOG_FILE"
  echo "  推奨: ${REQUIRED_SPACE}GB以上" | tee -a "$LOG_FILE"
  read -p "続行しますか? (y/N): " -n 1 -r
  echo
  if [[ ! $REPLY =~ ^[Yy]$ ]]; then
    echo "中断しました" | tee -a "$LOG_FILE"
    exit 1
  fi
fi

echo "" | tee -a "$LOG_FILE"

COUNT=0
for FILE in $CHR_FILES; do
  COUNT=$((COUNT + 1))
  CHR=$(echo "$FILE" | sed 's/dbNSFP5.1a_variant.chr//' | sed 's/.gz//')

  echo "================================================================" | tee -a "$LOG_FILE"
  echo "[${COUNT}/${TOTAL_FILES}] chr${CHR} 処理中..." | tee -a "$LOG_FILE"
  echo "================================================================" | tee -a "$LOG_FILE"
  echo "開始時刻: $(date)" | tee -a "$LOG_FILE"

  # ファイルサイズ確認
  SIZE=$(du -h "$FILE" | cut -f1)
  echo "  元ファイルサイズ: ${SIZE}" | tee -a "$LOG_FILE"

  # 一時ファイル名
  TEMP_FILE="${FILE%.gz}.tmp"
  NEW_FILE="${FILE%.gz}.bgz"

  echo "  ステップ1: gzip解凍中..." | tee -a "$LOG_FILE"
  gunzip -c "$FILE" > "$TEMP_FILE" 2>&1 | tee -a "$LOG_FILE"

  if [ ! -f "$TEMP_FILE" ]; then
    echo "  ❌ エラー: 解凍に失敗しました" | tee -a "$LOG_FILE"
    continue
  fi

  UNCOMPRESSED_SIZE=$(du -h "$TEMP_FILE" | cut -f1)
  echo "  解凍後サイズ: ${UNCOMPRESSED_SIZE}" | tee -a "$LOG_FILE"

  echo "  ステップ2: BGZIP圧縮中..." | tee -a "$LOG_FILE"
  bgzip -c "$TEMP_FILE" > "$NEW_FILE" 2>&1 | tee -a "$LOG_FILE"

  if [ ! -f "$NEW_FILE" ]; then
    echo "  ❌ エラー: BGZIP圧縮に失敗しました" | tee -a "$LOG_FILE"
    rm -f "$TEMP_FILE"
    continue
  fi

  NEW_SIZE=$(du -h "$NEW_FILE" | cut -f1)
  echo "  BGZIP圧縮後サイズ: ${NEW_SIZE}" | tee -a "$LOG_FILE"

  # 一時ファイル削除
  echo "  ステップ3: 一時ファイル削除中..." | tee -a "$LOG_FILE"
  rm -f "$TEMP_FILE"

  # 元のファイルをバックアップに移動
  echo "  ステップ4: 元ファイルをバックアップに移動..." | tee -a "$LOG_FILE"
  mv "$FILE" "${BACKUP_DIR}/"

  # 新しいファイルを元の名前にリネーム
  mv "$NEW_FILE" "$FILE"

  # tabixインデックス作成
  echo "  ステップ5: tabixインデックス作成中..." | tee -a "$LOG_FILE"
  tabix -s 1 -b 2 -e 2 -c '#' "$FILE" 2>&1 | tee -a "$LOG_FILE"

  if [ -f "${FILE}.tbi" ]; then
    TBI_SIZE=$(du -h "${FILE}.tbi" | cut -f1)
    echo "  ✅ 完了 (インデックスサイズ: ${TBI_SIZE})" | tee -a "$LOG_FILE"
  else
    echo "  ⚠️  警告: インデックス作成に失敗しました" | tee -a "$LOG_FILE"
  fi

  echo "  終了時刻: $(date)" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"
done

echo "================================================================" | tee -a "$LOG_FILE"
echo "再圧縮完了" | tee -a "$LOG_FILE"
echo "================================================================" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# 結果サマリ
echo "結果サマリ:" | tee -a "$LOG_FILE"
TOTAL=$(ls dbNSFP5.1a_variant.chr*.gz 2>/dev/null | wc -l)
WITH_INDEX=$(ls dbNSFP5.1a_variant.chr*.gz.tbi 2>/dev/null | wc -l)

echo "  総ファイル数: ${TOTAL}" | tee -a "$LOG_FILE"
echo "  インデックス有: ${WITH_INDEX}" | tee -a "$LOG_FILE"

if [ "$TOTAL" -eq "$WITH_INDEX" ]; then
  echo "" | tee -a "$LOG_FILE"
  echo "✅ 全ファイルの再圧縮とインデックス作成が完了しました" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"
  echo "📁 元のgzipファイルはバックアップされています:" | tee -a "$LOG_FILE"
  echo "   ${BACKUP_DIR}" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"
  echo "💾 ディスク容量を節約するには、バックアップを削除できます:" | tee -a "$LOG_FILE"
  echo "   rm -rf ${BACKUP_DIR}" | tee -a "$LOG_FILE"
else
  MISSING=$((TOTAL - WITH_INDEX))
  echo "  未作成: ${MISSING}" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"
  echo "⚠️  一部のファイルで再圧縮に失敗しました" | tee -a "$LOG_FILE"
fi

echo "" | tee -a "$LOG_FILE"
echo "================================================================" | tee -a "$LOG_FILE"
