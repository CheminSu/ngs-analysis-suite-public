#!/bin/bash
###############################################################################
# run_str_analysis.sh
# タンデムリピート（STR: Short Tandem Repeat）解析スクリプト
# samtools/bcftoolsベースの軽量実装（主要疾患関連STR検出）
#
# 使い方:
#   ./run_str_analysis.sh <サンプル名> <BAMファイル>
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

OUTDIR="${NGS_ROOT}/results/${SAMPLE}/str"
mkdir -p "${OUTDIR}/logs"

LOG_FILE="${NGS_ROOT}/logs/${SAMPLE}_str_analysis.log"
REF_FASTA="${NGS_REF_FASTA:-/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"

echo "========================================================================"  | tee "$LOG_FILE"
echo "タンデムリピート（STR）解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

### 主要疾患関連STR定義 #####################################################
cat > "${OUTDIR}/disease_str_loci.bed" <<EOF
chr4	3074877	3074933	HTT	CAG	Huntington_disease	normal<27_pathogenic>39
chrX	147912050	147912110	FMR1	CGG	Fragile_X_syndrome	normal<45_premutation:55-200_full_mutation>200
chr19	45770205	45770264	DMPK	CTG	Myotonic_dystrophy_type1	normal<35_pathogenic>50
chr6	16327634	16327723	ATXN1	CAG	Spinocerebellar_ataxia_type1	normal<36_pathogenic>39
chr9	27573483	27573544	C9orf72	GGGGCC	ALS_FTD	normal<30_pathogenic>30
chr14	23321472	23321532	ATXN3	CAG	Spinocerebellar_ataxia_type3	normal<44_pathogenic>60
chr12	6936716	6936776	ATXN2	CAG	Spinocerebellar_ataxia_type2	normal<32_pathogenic>37
chr3	63912686	63912746	ATXN7	CAG	Spinocerebellar_ataxia_type7	normal<37_pathogenic>38
EOF

### 1. 主要STR領域のカバレッジ確認 ##########################################
echo ">>> 主要STR領域のカバレッジ確認" | tee -a "$LOG_FILE"

while IFS=$'\t' read -r chr start end gene repeat disease criteria; do
  # 領域のカバレッジ取得
  depth=$(samtools depth -r "${chr}:${start}-${end}" "$BAM_FILE" | \
    awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')

  # リード数カウント
  read_count=$(samtools view -c "${chr}:${start}-${end}" "$BAM_FILE")

  echo -e "${gene}\t${chr}:${start}-${end}\t${repeat}\t${disease}\t${depth}\t${read_count}" \
    >> "${OUTDIR}/${SAMPLE}.str_coverage.txt"

  printf "  %-10s %20s %6s %30s Depth:%.1f Reads:%d\n" \
    "$gene" "${chr}:${start}-${end}" "$repeat" "$disease" "$depth" "$read_count" | tee -a "$LOG_FILE"

done < "${OUTDIR}/disease_str_loci.bed"

### 2. リピート配列の検出 ###################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> リピート配列パターン検出" | tee -a "$LOG_FILE"

while IFS=$'\t' read -r chr start end gene repeat disease criteria; do
  echo "  $gene ($repeat repeat)..." | tee -a "$LOG_FILE"

  # 領域のリードを抽出してリピートパターンを検索
  samtools view "$BAM_FILE" "${chr}:${start}-${end}" | \
  awk -v repeat="$repeat" -v gene="$gene" '{
    seq=$10;
    # リピート配列の連続を検出
    rep_len=length(repeat);
    max_count=0;

    # 簡易的なリピートカウント
    for(i=1; i<=length(seq)-rep_len; i++) {
      substr_seq=substr(seq, i, rep_len);
      if(substr_seq == repeat) {
        count=1;
        j=i+rep_len;
        while(j<=length(seq)-rep_len && substr(seq,j,rep_len)==repeat) {
          count++;
          j+=rep_len;
        }
        if(count > max_count) max_count=count;
      }
    }

    if(max_count > 0) {
      print gene"\t"repeat"\t"max_count"\t"$1;
    }
  }' >> "${OUTDIR}/${SAMPLE}.${gene}_repeat_counts.txt"

  # リピート数の統計
  if [ -f "${OUTDIR}/${SAMPLE}.${gene}_repeat_counts.txt" ]; then
    avg_repeat=$(awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}' \
      "${OUTDIR}/${SAMPLE}.${gene}_repeat_counts.txt")
    max_repeat=$(awk 'BEGIN{max=0} {if($3>max) max=$3} END{print max}' \
      "${OUTDIR}/${SAMPLE}.${gene}_repeat_counts.txt")

    echo "    平均リピート数: ${avg_repeat}, 最大: ${max_repeat}" | tee -a "$LOG_FILE"
  else
    echo "    リピート配列検出されず" | tee -a "$LOG_FILE"
  fi

done < "${OUTDIR}/disease_str_loci.bed"

### 3. 病的判定 ##############################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 病的STR判定" | tee -a "$LOG_FILE"

PATHOGENIC_FOUND=0

while IFS=$'\t' read -r chr start end gene repeat disease criteria; do
  if [ -f "${OUTDIR}/${SAMPLE}.${gene}_repeat_counts.txt" ]; then
    max_repeat=$(awk 'BEGIN{max=0} {if($3>max) max=$3} END{print max}' \
      "${OUTDIR}/${SAMPLE}.${gene}_repeat_counts.txt")

    # 基準値の解析（簡易版）
    pathogenic_threshold=100  # デフォルト

    case "$gene" in
      HTT)
        pathogenic_threshold=39
        ;;
      FMR1)
        pathogenic_threshold=200  # Full mutation
        ;;
      DMPK)
        pathogenic_threshold=50
        ;;
      ATXN1)
        pathogenic_threshold=39
        ;;
      C9orf72)
        pathogenic_threshold=30
        ;;
      ATXN3)
        pathogenic_threshold=60
        ;;
      ATXN2)
        pathogenic_threshold=37
        ;;
      ATXN7)
        pathogenic_threshold=38
        ;;
    esac

    if [ "$max_repeat" -gt "$pathogenic_threshold" ]; then
      echo "  ⚠️  $gene: リピート数 ${max_repeat} > 病的閾値 ${pathogenic_threshold} ($disease)" | tee -a "$LOG_FILE"
      PATHOGENIC_FOUND=1
    else
      echo "  ✓ $gene: リピート数 ${max_repeat} ≤ 病的閾値 ${pathogenic_threshold}" | tee -a "$LOG_FILE"
    fi
  fi
done < "${OUTDIR}/disease_str_loci.bed"

if [ "$PATHOGENIC_FOUND" -eq 0 ]; then
  echo "  ✅ 主要疾患関連STRで病的拡大は検出されませんでした" | tee -a "$LOG_FILE"
fi

### 4. サマリーレポート作成 ##################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> サマリーレポート作成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_str_summary.txt"

cat > "$SUMMARY_FILE" <<EOF
================================================================================
タンデムリピート（STR）解析サマリー: ${SAMPLE}
================================================================================
解析日時: $(date)
BAMファイル: ${BAM_FILE}

[解析対象STR]
  1. HTT (Huntington disease) - CAG repeat
  2. FMR1 (Fragile X syndrome) - CGG repeat
  3. DMPK (Myotonic dystrophy type 1) - CTG repeat
  4. ATXN1 (Spinocerebellar ataxia type 1) - CAG repeat
  5. C9orf72 (ALS/FTD) - GGGGCC repeat
  6. ATXN3 (Spinocerebellar ataxia type 3) - CAG repeat
  7. ATXN2 (Spinocerebellar ataxia type 2) - CAG repeat
  8. ATXN7 (Spinocerebellar ataxia type 7) - CAG repeat

[STRカバレッジ]
EOF

cat "${OUTDIR}/${SAMPLE}.str_coverage.txt" | \
awk '{printf "  %-10s %20s Depth:%-6.1f Reads:%d\n", $1, $2, $5, $6}' \
>> "$SUMMARY_FILE"

cat >> "$SUMMARY_FILE" <<EOF

[検出方法]
  - 各疾患関連STR領域のリード抽出
  - リピート配列パターンマッチング
  - リピート数のカウントと統計解析

[注意事項]
  ⚠️  これは簡易的な検出です
  - 専用ツール（ExpansionHunter, GangSTR, HipSTR等）を使用すると、より高精度な検出が可能です
  - WES/WGSのショートリードではSTR全長を正確に測定できない場合があります
  - 特に長いリピート（>100回）の正確な測定にはロングリードシーケンスが推奨されます
  - 確定診断には、PCR-フラグメント解析やサザンブロットが必要です

[詳細ファイル]
  STRカバレッジ: ${OUTDIR}/${SAMPLE}.str_coverage.txt
  各遺伝子のリピート数: ${OUTDIR}/${SAMPLE}.*_repeat_counts.txt

[臨床的意義]
  - STR拡大は常染色体優性遺伝が多い
  - 世代を経るごとに拡大する傾向（表現促進現象）
  - 拡大の程度と症状の重症度が相関することが多い

[推奨される追加解析]
  専用ツールのインストールと実行:
    - ExpansionHunter: https://github.com/Illumina/ExpansionHunter
      conda install -c bioconda expansionhunter

    - GangSTR: https://github.com/gymreklab/GangSTR
      conda install -c bioconda gangstr

    - HipSTR: https://github.com/tfwillems/HipSTR
      conda install -c bioconda hipstr
================================================================================
EOF

cat "$SUMMARY_FILE" | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "✅ STR解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
