#!/usr/bin/env bash
###############################################################################
# convert_vep_to_tsv.sh
#   VEPアノテーション済みVCFをTSV形式に変換
#   CSQフィールドを列として展開（列幅制限付き）
#
#   使い方:
#     ./convert_vep_to_tsv.sh <入力VCF> [出力TSV] [列幅]
#
###############################################################################

set -Eeuo pipefail

INPUT_VCF=$1
OUTPUT_TSV=${2:-"${INPUT_VCF%.vcf.gz}.tsv"}
COLUMN_WIDTH=${3:-10}  # デフォルト10文字

echo "================================================================"
echo "VEP VCF → TSV 変換（列幅制限付き）"
echo "================================================================"
echo "入力VCF: ${INPUT_VCF}"
echo "出力TSV: ${OUTPUT_TSV}"
echo "列幅制限: ${COLUMN_WIDTH}文字"
echo ""

# CSQフィールドのフォーマット情報を取得
CSQ_FORMAT=$(bcftools view -h "${INPUT_VCF}" | \
  grep "##INFO=<ID=CSQ" | \
  sed 's/.*Format: //' | \
  sed 's/">$//')

echo "CSQフォーマット:"
echo "${CSQ_FORMAT}" | tr '|' '\n' | nl
echo ""

# CSQフィールドを列名として抽出
CSQ_COLUMNS=$(echo "${CSQ_FORMAT}" | tr '|' '\t')

# ヘッダー行を作成
echo ">>> TSVヘッダー作成"
{
  echo -e "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\t${CSQ_COLUMNS}"
} > "${OUTPUT_TSV}"

# データ行を作成（列幅制限付き）
echo ">>> データ変換中（列幅${COLUMN_WIDTH}文字に制限）..."

bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/CSQ\n' "${INPUT_VCF}" | \
awk -F'\t' -v width="${COLUMN_WIDTH}" '{
  # 基本情報
  chrom = $1
  pos = $2
  id = $3
  ref = $4
  alt = $5
  qual = $6
  filter = $7
  csq = $8

  # 列幅制限関数
  function truncate(str, w) {
    if (length(str) <= w) {
      return str
    } else {
      return substr(str, 1, w-2) ".."
    }
  }

  # 基本フィールドの列幅制限
  chrom = truncate(chrom, width)
  pos = truncate(pos, width)
  id = (id == "." ? "." : truncate(id, width))
  ref = truncate(ref, width)
  alt = truncate(alt, width)
  qual = truncate(qual, width)
  filter = truncate(filter, width)

  # CSQフィールドが複数のアノテーションを含む場合（カンマ区切り）
  # 各アノテーションを別行として出力
  split(csq, annotations, ",")

  for (i in annotations) {
    # パイプ区切りをタブ区切りに変換
    n_fields = split(annotations[i], fields, "|")

    # 各フィールドの列幅制限
    csq_line = ""
    for (j = 1; j <= n_fields; j++) {
      if (j > 1) csq_line = csq_line "\t"
      csq_line = csq_line truncate(fields[j], width)
    }

    print chrom "\t" pos "\t" id "\t" ref "\t" alt "\t" qual "\t" filter "\t" csq_line
  }
}' >> "${OUTPUT_TSV}"

# 行数確認
VARIANT_COUNT=$(bcftools view -H "${INPUT_VCF}" | wc -l)
TSV_ROWS=$(tail -n +2 "${OUTPUT_TSV}" | wc -l)

echo ""
echo "================================================================"
echo "変換完了"
echo "================================================================"
echo "入力バリアント数: ${VARIANT_COUNT}"
echo "出力TSV行数: ${TSV_ROWS}"
echo "  (1バリアントが複数の転写産物にマッピングされる場合、複数行になります)"
echo ""
echo "出力ファイル: ${OUTPUT_TSV}"
echo "================================================================"

# ファイルサイズ確認
ls -lh "${OUTPUT_TSV}"

# 先頭数行を表示（列幅制限により読みやすい）
echo ""
echo ">>> TSV先頭5行（最初の15列）:"
head -6 "${OUTPUT_TSV}" | cut -f1-15 | column -t -s $'\t'

# 圧縮版も作成
echo ""
echo ">>> 圧縮版作成中..."
gzip -c "${OUTPUT_TSV}" > "${OUTPUT_TSV}.gz"
echo "圧縮ファイル: ${OUTPUT_TSV}.gz"
ls -lh "${OUTPUT_TSV}.gz"

echo ""
echo "✅ TSV変換完了"
