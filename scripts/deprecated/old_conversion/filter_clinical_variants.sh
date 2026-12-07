#!/usr/bin/env bash
###############################################################################
# filter_clinical_variants.sh
#   VEPアノテーション済みTSVから臨床的に重要なバリアントを抽出
#
# 使い方:
#   ./filter_clinical_variants.sh input.tsv output_filtered.tsv
#
# フィルタ基準:
#   1. IMPACT = HIGH または MODERATE
#   2. MAX_AF < 0.01 (1%未満の稀な変異) または欠損
#   3. ToMMoAF_autosome_AF < 0.01 (日本人でも稀) または欠損
#   4. ClinVar = Pathogenic/Likely_pathogenic (あれば優先的に残す)
#   5. Consequence = missense/stop_gained/frameshift/splice など
#   6. CADD_phred > 15 (オプション: 病原性予測)
###############################################################################

set -euo pipefail

# 引数チェック
if [[ $# -ne 2 ]]; then
  echo "Usage: $0 <input.tsv> <output_filtered.tsv>" >&2
  exit 1
fi

INPUT_TSV="$1"
OUTPUT_TSV="$2"

[[ -f "$INPUT_TSV" ]] || { echo "[ERROR] Input file not found: $INPUT_TSV" >&2; exit 1; }

###############################################################################
# AWKでフィルタリング
###############################################################################
awk -F'\t' 'BEGIN { OFS="\t" }
NR==1 {
  # ヘッダー行: 各カラムのインデックスを取得
  for (i=1; i<=NF; i++) {
    col[$i] = i
  }
  print $0  # ヘッダーをそのまま出力
  next
}

{
  # 各フィールドの値を取得
  impact       = (col["IMPACT"] in col)              ? $col["IMPACT"]              : ""
  max_af       = (col["MAX_AF"] in col)              ? $col["MAX_AF"]              : ""
  tommo_af     = (col["ToMMoAF_autosome_AF"] in col) ? $col["ToMMoAF_autosome_AF"] : ""
  consequence  = (col["Consequence"] in col)         ? $col["Consequence"]         : ""
  clin_sig     = (col["CLIN_SIG"] in col)            ? $col["CLIN_SIG"]            : ""
  clinvar_sig  = (col["clinvar_clnsig"] in col)      ? $col["clinvar_clnsig"]      : ""
  cadd_phred   = (col["CADD_phred"] in col)          ? $col["CADD_phred"]          : ""

  # 1. IMPACT フィルタ
  if (impact != "HIGH" && impact != "MODERATE") next

  # 2. MAX_AF フィルタ (1%未満または欠損)
  if (max_af != "" && max_af != "." && max_af >= 0.01) next

  # 3. ToMMo AF フィルタ (1%未満または欠損)
  if (tommo_af != "" && tommo_af != "." && tommo_af >= 0.01) next

  # 4. Consequence フィルタ (重要な変異タイプのみ)
  if (consequence !~ /missense_variant/ &&
      consequence !~ /stop_gained/ &&
      consequence !~ /stop_lost/ &&
      consequence !~ /start_lost/ &&
      consequence !~ /frameshift_variant/ &&
      consequence !~ /splice_acceptor_variant/ &&
      consequence !~ /splice_donor_variant/ &&
      consequence !~ /inframe_insertion/ &&
      consequence !~ /inframe_deletion/ &&
      consequence !~ /protein_altering_variant/) next

  # 5. CADD_phred フィルタ (病原性予測: 15以上、または欠損は許容)
  # CADD > 15 は病原性を示唆する一般的な閾値
  if (cadd_phred != "" && cadd_phred != "." && cadd_phred < 15) next

  # ClinVarで病原性が確定しているものは特に重要
  # (Pathogenic/Likely_pathogenicがあれば、他の基準を満たさなくても通す設計も可能)
  # ここでは上記フィルタを全て通過したもののみ出力

  # すべてのフィルタを通過したら出力
  print $0
}
' "$INPUT_TSV" > "$OUTPUT_TSV"

###############################################################################
# 結果サマリー
###############################################################################
TOTAL_VARIANTS=$(awk 'NR>1' "$INPUT_TSV" | wc -l)
FILTERED_VARIANTS=$(awk 'NR>1' "$OUTPUT_TSV" | wc -l)

echo "=========================================="
echo "Clinical Variant Filtering Complete"
echo "=========================================="
echo "Input file:          $INPUT_TSV"
echo "Output file:         $OUTPUT_TSV"
echo "Total variants:      $TOTAL_VARIANTS"
echo "Filtered variants:   $FILTERED_VARIANTS"
echo "Removed variants:    $((TOTAL_VARIANTS - FILTERED_VARIANTS))"
echo "=========================================="

# ClinVar病原性バリアントの数をカウント
CLINVAR_PATHOGENIC=$(awk -F'\t' 'NR>1 && ($0 ~ /Pathogenic/ || $0 ~ /Likely_pathogenic/)' "$OUTPUT_TSV" | wc -l)
echo "ClinVar Pathogenic:  $CLINVAR_PATHOGENIC"

# IMPACT別の内訳
HIGH_IMPACT=$(awk -F'\t' -v col="IMPACT" 'NR==1 {for(i=1;i<=NF;i++)if($i==col)c=i} NR>1 && $c=="HIGH"' "$OUTPUT_TSV" | wc -l)
MODERATE_IMPACT=$(awk -F'\t' -v col="IMPACT" 'NR==1 {for(i=1;i<=NF;i++)if($i==col)c=i} NR>1 && $c=="MODERATE"' "$OUTPUT_TSV" | wc -l)
echo "HIGH impact:         $HIGH_IMPACT"
echo "MODERATE impact:     $MODERATE_IMPACT"
echo "=========================================="
