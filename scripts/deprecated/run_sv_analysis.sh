#!/bin/bash
###############################################################################
# run_sv_analysis.sh
# 構造変異（SV: Structural Variant）解析スクリプト
# samtools/bcftoolsベースの軽量実装
#
# 使い方:
#   ./run_sv_analysis.sh <サンプル名> <BAMファイル>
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

OUTDIR="${NGS_ROOT}/results/${SAMPLE}/sv"
mkdir -p "${OUTDIR}/logs"

LOG_FILE="${NGS_ROOT}/logs/${SAMPLE}_sv_analysis.log"

echo "========================================================================"  | tee "$LOG_FILE"
echo "構造変異（SV）解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

### 1. Deletion検出（Read Depth法） #########################################
echo ">>> Deletion検出（Read Depth法）" | tee -a "$LOG_FILE"

# 100bpウィンドウでカバレッジ計算
samtools depth -a "$BAM_FILE" | \
awk 'BEGIN{window=100; sum=0; count=0; chr=""; pos=0}
{
  if(chr != $1 || $2 > pos+window) {
    if(count>0) {
      avg=sum/count;
      if(avg < 5) {  # 低カバレッジ領域
        print chr"\t"pos"\t"pos+window"\tDELETION_SUSPECT\t"avg;
      }
    }
    chr=$1; pos=$2; sum=$3; count=1;
  } else {
    sum+=$3; count++;
  }
}
END {
  if(count>0) {
    avg=sum/count;
    if(avg < 5) {
      print chr"\t"pos"\t"pos+window"\tDELETION_SUSPECT\t"avg;
    }
  }
}' > "${OUTDIR}/${SAMPLE}.deletions.bed" 2>&1 | tee -a "$LOG_FILE"

DELETION_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.deletions.bed")
echo "  検出されたDeletion候補: ${DELETION_COUNT}" | tee -a "$LOG_FILE"

### 2. Duplication検出（Read Depth法） ######################################
echo ">>> Duplication検出（Read Depth法）" | tee -a "$LOG_FILE"

# 平均カバレッジ計算
AVG_DEPTH=$(samtools depth "$BAM_FILE" | \
  awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')

echo "  平均カバレッジ: ${AVG_DEPTH}" | tee -a "$LOG_FILE"

# 高カバレッジ領域（Duplication候補）
samtools depth -a "$BAM_FILE" | \
awk -v avg="$AVG_DEPTH" 'BEGIN{window=100; sum=0; count=0; chr=""; pos=0}
{
  if(chr != $1 || $2 > pos+window) {
    if(count>0) {
      avg_win=sum/count;
      if(avg_win > avg*2) {  # 平均の2倍以上
        print chr"\t"pos"\t"pos+window"\tDUPLICATION_SUSPECT\t"avg_win;
      }
    }
    chr=$1; pos=$2; sum=$3; count=1;
  } else {
    sum+=$3; count++;
  }
}
END {
  if(count>0) {
    avg_win=sum/count;
    if(avg_win > avg*2) {
      print chr"\t"pos"\t"pos+window"\tDUPLICATION_SUSPECT\t"avg_win;
    }
  }
}' > "${OUTDIR}/${SAMPLE}.duplications.bed" 2>&1 | tee -a "$LOG_FILE"

DUPLICATION_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.duplications.bed")
echo "  検出されたDuplication候補: ${DUPLICATION_COUNT}" | tee -a "$LOG_FILE"

### 3. Inversion/Translocation検出（Split Read法） ###########################
echo ">>> Inversion/Translocation検出（Split Read法）" | tee -a "$LOG_FILE"

# Discordant read pairs（異常なペア）を検出
samtools view -f 0x2 "$BAM_FILE" | \
awk '($9 > 1000 || $9 < -1000) && $7 == "=" {
  print $3"\t"$4"\t"$4+1"\tANOMALOUS_PAIR\t"$9
}' | sort -k1,1 -k2,2n | uniq > "${OUTDIR}/${SAMPLE}.anomalous_pairs.bed"

ANOMALOUS_COUNT=$(wc -l < "${OUTDIR}/${SAMPLE}.anomalous_pairs.bed")
echo "  検出された異常ペア: ${ANOMALOUS_COUNT}" | tee -a "$LOG_FILE"

### 4. サマリーレポート作成 ##################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> サマリーレポート作成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_sv_summary.txt"

cat > "$SUMMARY_FILE" <<EOF
================================================================================
構造変異（SV）解析サマリー: ${SAMPLE}
================================================================================
解析日時: $(date)
BAMファイル: ${BAM_FILE}

[検出されたSV候補]
  Deletion候補:      ${DELETION_COUNT}
  Duplication候補:   ${DUPLICATION_COUNT}
  異常ペア:          ${ANOMALOUS_COUNT}

[方法]
  - Read Depth法: カバレッジの変動からDeletion/Duplicationを検出
  - Split Read法: 異常なペアリードからInversion/Translocationを検出

[注意事項]
  ⚠️  これは簡易的な検出です
  - 専用ツール（Manta, Delly, Lumpy等）を使用すると、より高精度な検出が可能です
  - WES/WGSのカバレッジムラにより偽陽性の可能性があります
  - 確定診断には、PCR検証やアレイCGH、ロングリードシーケンスが推奨されます

[詳細ファイル]
  Deletion候補:      ${OUTDIR}/${SAMPLE}.deletions.bed
  Duplication候補:   ${OUTDIR}/${SAMPLE}.duplications.bed
  異常ペア:          ${OUTDIR}/${SAMPLE}.anomalous_pairs.bed

[推奨される追加解析]
  専用ツールのインストールと実行:
    - Manta:   conda install -c bioconda manta
    - Delly:   conda install -c bioconda delly
    - Smoove:  conda install -c bioconda smoove
================================================================================
EOF

cat "$SUMMARY_FILE" | tee -a "$LOG_FILE"

### 5. 臨床的に重要な領域のSVをチェック ######################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 臨床的に重要な領域のSVチェック" | tee -a "$LOG_FILE"

# 主要な疾患関連遺伝子領域
cat > "${OUTDIR}/disease_regions.bed" <<EOF
chr17	43044295	43170245	BRCA1
chr13	32315086	32400266	BRCA2
chr15	72105928	72352161	PML
chr22	23179703	23318037	BCR
chr9	133589333	133761067	ABL1
chr3	37034841	37092337	MLH1
chr2	47403068	47710367	MSH2
chr7	6002870	6009240	PMS2
EOF

echo "  臨床的に重要な領域でのSV検出:" | tee -a "$LOG_FILE"

for region_file in "${OUTDIR}/${SAMPLE}.deletions.bed" "${OUTDIR}/${SAMPLE}.duplications.bed"; do
  if [ -f "$region_file" ]; then
    bedtools intersect -a "$region_file" -b "${OUTDIR}/disease_regions.bed" -wa -wb 2>/dev/null | \
    while read line; do
      echo "    ⚠️  $(echo $line | awk '{print $NF}'): $(basename $region_file .bed)" | tee -a "$LOG_FILE"
    done
  fi
done

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "✅ SV解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
