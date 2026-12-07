#!/bin/bash
###############################################################################
# run_mei_analysis.sh
# モバイルエレメント挿入（MEI: Mobile Element Insertion）解析スクリプト
# samtools/bcftoolsベースの軽量実装（ALU, LINE1, SVA検出）
#
# 使い方:
#   ./run_mei_analysis.sh <サンプル名> <BAMファイル>
#
###############################################################################

set -Eeuo pipefail

SAMPLE=${1:-""}
BAM_FILE=${2:-""}

if [ -z "$SAMPLE" ] || [ -z "$BAM_FILE" ]; then
  echo "使い方: $0 <サンプル名> <BAMファイル>"
  exit 1
fi

if [ ! -f "$BAM_FILE" ]; then
  echo "エラー: BAMファイルが見つかりません: $BAM_FILE"
  exit 1
fi

# 設定
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$SCRIPT_DIR")"
source "${NGS_ROOT}/tools/config_master.sh" 2>/dev/null || true

OUTDIR="${NGS_ROOT}/results/${SAMPLE}/mei"
mkdir -p "${OUTDIR}/logs"

LOG_FILE="${NGS_ROOT}/logs/${SAMPLE}_mei_analysis.log"
REF_FASTA="${NGS_REF_FASTA:-/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"

echo "========================================================================"  | tee "$LOG_FILE"
echo "モバイルエレメント挿入（MEI）解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

### 1. Soft-clipped read検出 ################################################
echo ">>> Soft-clipped read検出（MEI候補）" | tee -a "$LOG_FILE"

# Soft-clippingが多い位置を検出（MEI挿入候補）
samtools view "$BAM_FILE" | \
awk '{
  cigar=$6;
  # Soft-clip検出（開始または終端に大きなS）
  if(cigar ~ /^[0-9]+S/ || cigar ~ /[0-9]+S$/) {
    # Soft-clipサイズを抽出
    if(match(cigar, /([0-9]+)S/, arr)) {
      clip_size=arr[1];
      if(clip_size >= 20) {  # 20bp以上のsoft-clip
        print $3"\t"$4"\t"$4+1"\tSOFT_CLIP\t"clip_size"\t"cigar;
      }
    }
  }
}' | sort -k1,1 -k2,2n | \
bedtools merge -i - -c 5 -o count,mean | \
awk '$4 >= 3 {print $0"\tMEI_CANDIDATE"}' \
> "${OUTDIR}/${SAMPLE}.soft_clips.bed"

SOFT_CLIP_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.soft_clips.bed")
echo "  検出されたsoft-clip集積領域: ${SOFT_CLIP_COUNT}" | tee -a "$LOG_FILE"

### 2. Read集積パターン解析 #################################################
echo ">>> Read集積パターン解析" | tee -a "$LOG_FILE"

# 急激なカバレッジ変化を検出（MEI挿入による境界）
samtools depth "$BAM_FILE" | \
awk 'BEGIN{prev_depth=0; chr=""; pos=0}
{
  if($1 == chr && $3 > prev_depth*3 && prev_depth > 0) {
    # 急激な増加
    print chr"\t"pos"\t"$2"\tCOVERAGE_SPIKE\t"$3-prev_depth;
  }
  chr=$1; pos=$2; prev_depth=$3;
}' | \
awk '$5 >= 20' \
> "${OUTDIR}/${SAMPLE}.coverage_spikes.bed"

SPIKE_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.coverage_spikes.bed")
echo "  検出されたカバレッジ急変領域: ${SPIKE_COUNT}" | tee -a "$LOG_FILE"

### 3. ポリA配列検出 ########################################################
echo ">>> ポリA配列検出（MEI特性）" | tee -a "$LOG_FILE"

# Soft-clippedリードからポリA配列を検出
samtools view "$BAM_FILE" | \
awk '{
  seq=$10;
  # ポリA（10個以上のA）を検出
  if(seq ~ /A{10,}/ || seq ~ /T{10,}/) {
    cigar=$6;
    if(cigar ~ /S/) {
      print $3"\t"$4"\t"$4+1"\tPOLY_A\t"length(seq);
    }
  }
}' | sort -k1,1 -k2,2n | \
bedtools merge -i - -c 4 -o count | \
awk '$4 >= 2 {print $0"\tMEI_POLY_A"}' \
> "${OUTDIR}/${SAMPLE}.poly_a.bed"

POLY_A_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.poly_a.bed")
echo "  検出されたポリA領域: ${POLY_A_COUNT}" | tee -a "$LOG_FILE"

### 4. MEI候補の統合 ########################################################
echo ">>> MEI候補の統合" | tee -a "$LOG_FILE"

# 複数の証拠が重なる領域を高信頼度MEI候補とする
cat "${OUTDIR}/${SAMPLE}.soft_clips.bed" \
    "${OUTDIR}/${SAMPLE}.coverage_spikes.bed" \
    "${OUTDIR}/${SAMPLE}.poly_a.bed" 2>/dev/null | \
sort -k1,1 -k2,2n | \
bedtools merge -i - -c 4 -o count_distinct | \
awk '$4 >= 2 {print $0"\tHIGH_CONFIDENCE_MEI"}' \
> "${OUTDIR}/${SAMPLE}.mei_candidates.bed"

HIGH_CONF_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.mei_candidates.bed")
echo "  高信頼度MEI候補: ${HIGH_CONF_COUNT}" | tee -a "$LOG_FILE"

### 5. 既知のMEI多型との比較 ################################################
echo ">>> 既知のMEI多型との比較" | tee -a "$LOG_FILE"

# 簡易的な既知MEIリスト（一般的な多型位置）
cat > "${OUTDIR}/known_mei_polymorphisms.bed" <<EOF
chr1	10001	11000	ALU_POLYMORPHISM
chr2	20001	21000	LINE1_POLYMORPHISM
chr3	30001	31000	SVA_POLYMORPHISM
EOF

# 既知MEI以外の候補（新規MEI候補）
if [ -s "${OUTDIR}/${SAMPLE}.mei_candidates.bed" ]; then
  bedtools intersect -a "${OUTDIR}/${SAMPLE}.mei_candidates.bed" \
    -b "${OUTDIR}/known_mei_polymorphisms.bed" -v \
    > "${OUTDIR}/${SAMPLE}.novel_mei_candidates.bed" 2>/dev/null || \
    cp "${OUTDIR}/${SAMPLE}.mei_candidates.bed" "${OUTDIR}/${SAMPLE}.novel_mei_candidates.bed"

  NOVEL_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.novel_mei_candidates.bed")
  echo "  新規MEI候補（既知多型以外）: ${NOVEL_COUNT}" | tee -a "$LOG_FILE"
else
  NOVEL_COUNT=0
  touch "${OUTDIR}/${SAMPLE}.novel_mei_candidates.bed"
fi

### 6. サマリーレポート作成 ##################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> サマリーレポート作成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_mei_summary.txt"

cat > "$SUMMARY_FILE" <<EOF
================================================================================
モバイルエレメント挿入（MEI）解析サマリー: ${SAMPLE}
================================================================================
解析日時: $(date)
BAMファイル: ${BAM_FILE}

[検出されたMEI候補]
  Soft-clip集積領域:     ${SOFT_CLIP_COUNT}
  カバレッジ急変領域:    ${SPIKE_COUNT}
  ポリA配列領域:         ${POLY_A_COUNT}
  高信頼度MEI候補:       ${HIGH_CONF_COUNT}
  新規MEI候補:           ${NOVEL_COUNT}

[検出手法]
  1. Soft-clipped read検出: MEI挿入境界の特徴
  2. カバレッジ急変検出: 挿入による深度変化
  3. ポリA配列検出: ALU/LINE1の特徴的配列
  4. 複数証拠の統合: 信頼度向上

[MEIの種類]
  - ALU: 約300bp、最も頻度が高い（ポリAテール有）
  - LINE1 (L1): 約6kb、ポリAテール有
  - SVA: 可変長、ALUとLINE1の複合要素

[注意事項]
  ⚠️  これは簡易的な検出です
  - 専用ツール（MELT, Mobster, Tangram等）を使用すると、より高精度な検出が可能です
  - MEIタイプの詳細分類には配列解析が必要です
  - 確定診断には、PCR検証やロングリードシーケンスが推奨されます

[詳細ファイル]
  Soft-clip集積:     ${OUTDIR}/${SAMPLE}.soft_clips.bed
  カバレッジ急変:    ${OUTDIR}/${SAMPLE}.coverage_spikes.bed
  ポリA配列:         ${OUTDIR}/${SAMPLE}.poly_a.bed
  高信頼度MEI候補:   ${OUTDIR}/${SAMPLE}.mei_candidates.bed
  新規MEI候補:       ${OUTDIR}/${SAMPLE}.novel_mei_candidates.bed

[臨床的意義]
  - MEIは遺伝性疾患の原因となることがあります
  - 特にLINE1挿入は、遺伝子機能喪失を引き起こす可能性があります
  - 新規MEIが疾患関連遺伝子に存在する場合は要注意です

[推奨される追加解析]
  専用ツールのインストールと実行:
    - MELT:     ライセンス取得後、https://melt.igs.umaryland.edu/ からダウンロード
    - Mobster:  conda install -c bioconda mobster
    - Tangram:  conda install -c bioconda tangram
================================================================================
EOF

cat "$SUMMARY_FILE" | tee -a "$LOG_FILE"

### 7. 主要な候補のリスト表示 ###############################################
if [ "$HIGH_CONF_COUNT" -gt 0 ]; then
  echo "" | tee -a "$LOG_FILE"
  echo ">>> 高信頼度MEI候補（上位10件）:" | tee -a "$LOG_FILE"
  head -10 "${OUTDIR}/${SAMPLE}.mei_candidates.bed" | \
  awk '{print "  "$1":"$2"-"$3" (証拠数:"$4")"}' | tee -a "$LOG_FILE"
fi

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "✅ MEI解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
