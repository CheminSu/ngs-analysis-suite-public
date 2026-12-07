#!/usr/bin/env bash
###############################################################################
# NGS解析パイプライン（RESULTS自動整理版）
#   使い方:
#     ./pipeline.sh all        # すべての工程を実行
#     ./pipeline.sh fastp      # fastp のみ
#     ./pipeline.sh mapping    # マッピング（bwa-mem2＋samtools sort）＋ BAM index
#     ./pipeline.sh preprocess # MarkDuplicates → AddOrReplaceReadGroups → BQSR
#
#   特徴:
#     - 最終結果のみRESULTSディレクトリに保存
#     - 中間ファイル(clean_*.fq.gz, sorted.bam, dedup.bam, rg.bam)は自動削除
#     - ディスク容量を約17GB節約
###############################################################################
set -Eeuo pipefail
trap 'echo "[ERROR] 行 ${LINENO}: コマンドが失敗しました。" >&2' ERR

# 標準出力・標準エラーを同時にログへ
exec &> >(tee -a pipeline.log)

###############################################################################
# ユーザ設定（←要変更）
###############################################################################
PROJECT=$(basename "$(pwd)")
THREAD_FASTP=8
THREAD_BWA=16
THREAD_SAM=8
JAVA_MEM_MD=16g
JAVA_MEM_RG=8g
JAVA_MEM_BQSR=32g

# 入力 FASTQ（必要に応じて変更）
FASTQ1=raw_1.fq.gz
FASTQ2=raw_2.fq.gz

# varファイルが存在する場合は読み込み
[[ -f ./var ]] && source ./var

# 参照ファイル
REF=/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
KNOWN1=/home/user/NGS/work/reference/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
KNOWN2=/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz

###############################################################################
# 出力ファイル名（上位のresultsディレクトリに最終結果を集約）
###############################################################################
OUTDIR="${PROJECT}_analysis"
RESULTS_BASE="/home/user/NGS/results"
mkdir -p "$OUTDIR"
mkdir -p "${RESULTS_BASE}/${PROJECT}"

# 中間ファイル（処理後に削除される）
CLEAN1=${OUTDIR}/clean_1.fq.gz
CLEAN2=${OUTDIR}/clean_2.fq.gz
BAM_SORTED=${OUTDIR}/${PROJECT}.sorted.bam
BAM_DEDUP=${OUTDIR}/${PROJECT}.dedup.bam
BAM_RG=${OUTDIR}/${PROJECT}.rg.bam

# 最終結果ファイル（上位のresults/サンプル名/に保存）
BAM_BQSR=${RESULTS_BASE}/${PROJECT}/${PROJECT}.bqsr.bam
RECALTAB=${RESULTS_BASE}/${PROJECT}/recal.table
METRICS=${RESULTS_BASE}/${PROJECT}/metrics.txt

###############################################################################
# 各工程を関数化
###############################################################################
fastp_step() {
  echo "▶ fastp で QC／トリミング..."
  fastp \
    -i "$FASTQ1" -I "$FASTQ2" \
    -o "$CLEAN1" -O "$CLEAN2" \
    -w "$THREAD_FASTP" \
    --detect_adapter_for_pe
  echo "  ✔ fastp 完了"
}

mapping_step() {
  echo "▶ bwa-mem2 でマッピング → samtools sort..."
  bwa-mem2 mem \
    -t "$THREAD_BWA" \
    -R "@RG\tID:${PROJECT}1\tSM:${PROJECT}1" \
    "$REF" "$CLEAN1" "$CLEAN2" \
  | samtools sort -@ "$THREAD_SAM" -o "$BAM_SORTED" -
  samtools index "$BAM_SORTED"
  echo "  ✔ マッピング完了"
}

preprocess_step() {
  echo "▶ MarkDuplicates..."
  gatk --java-options "-Xmx$JAVA_MEM_MD" MarkDuplicates \
    -I "$BAM_SORTED" -O "$BAM_DEDUP" -M "$METRICS"

  echo "▶ AddOrReplaceReadGroups..."
  gatk --java-options "-Xmx$JAVA_MEM_RG" AddOrReplaceReadGroups \
    -I "$BAM_DEDUP" -O "$BAM_RG" \
    -RGID "${PROJECT}013" -RGLB lib1 -RGPL ILLUMINA -RGPU unit1 -RGSM "${PROJECT}013"
  samtools index "$BAM_RG"

  echo "▶ BaseRecalibrator..."
  gatk --java-options "-Xmx$JAVA_MEM_BQSR" BaseRecalibrator \
    -R "$REF" -I "$BAM_RG" \
    --known-sites "$KNOWN1" --known-sites "$KNOWN2" \
    -O "$RECALTAB"

  echo "▶ ApplyBQSR..."
  gatk --java-options "-Xmx$JAVA_MEM_BQSR" ApplyBQSR \
    -R "$REF" -I "$BAM_RG" \
    --bqsr-recal-file "$RECALTAB" \
    -O "$BAM_BQSR"

  echo "▶ 中間ファイルを削除中..."
  rm -f "$CLEAN1" "$CLEAN2"
  echo "    削除: clean_*.fq.gz (約5GB)"

  rm -f "$BAM_SORTED" "${BAM_SORTED}.bai"
  echo "    削除: sorted.bam (約3.4GB)"

  rm -f "$BAM_DEDUP" "${BAM_DEDUP}.bai"
  echo "    削除: dedup.bam (約4.2GB)"

  rm -f "$BAM_RG" "${BAM_RG}.bai"
  echo "    削除: rg.bam (約4.7GB)"

  echo "  ✔ 中間ファイル削除完了（約17GB節約）"
  echo "  ✔ 最終結果は ${RESULTS_BASE}/${PROJECT}/ に保存されました"
}

###############################################################################
# モード分岐
###############################################################################
usage() {
  echo "Usage: $0 {all|fastp|mapping|preprocess}" >&2
  echo "" >&2
  echo "  all        : すべての工程を実行" >&2
  echo "  fastp      : QC/トリミングのみ" >&2
  echo "  mapping    : マッピングのみ" >&2
  echo "  preprocess : 前処理（MarkDuplicates/BQSR）＋中間ファイル削除" >&2
  exit 1
}

[[ $# -eq 1 ]] || usage
case "$1" in
  all)
    fastp_step
    mapping_step
    preprocess_step
    ;;
  fastp)
    fastp_step
    ;;
  mapping)
    [[ -f "$CLEAN1" && -f "$CLEAN2" ]] || { echo "[ERROR] FASTQ がありません"; exit 1; }
    mapping_step
    ;;
  preprocess)
    [[ -f "$BAM_SORTED" ]] || { echo "[ERROR] ソート済 BAM がありません"; exit 1; }
    preprocess_step
    ;;
  *)
    usage
    ;;
esac

echo ""
echo "=================================================="
echo "✔ モード $1 が完了しました"
echo "=================================================="
