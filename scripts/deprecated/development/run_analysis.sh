#!/usr/bin/env bash
###############################################################################
# NGS自動解析スクリプト
#
# 使い方:
#   1. FASTQファイルを /home/user/NGS/fastq/ に配置
#      例: 20251103_R1.fastq.gz, 20251103_R2.fastq.gz
#
#   2. スクリプトを実行:
#      ./run_analysis.sh 20251103
#
#   3. 結果は自動的に /home/user/NGS/results/20251103/ に保存されます
#      ├── bam/      - BAMファイル
#      ├── vcf/      - VCFファイル、アノテーション結果
#      ├── qc/       - QCレポート
#      └── logs/     - ログファイル
#
###############################################################################
set -Eeuo pipefail
trap 'echo "[ERROR] 行 ${LINENO}: コマンドが失敗しました。" >&2' ERR

###############################################################################
# 初期設定
###############################################################################
# サンプル名の取得
if [[ $# -ne 1 ]]; then
  echo "使い方: $0 <サンプル名>"
  echo "例: $0 20251103"
  exit 1
fi

SAMPLE="$1"
echo "=========================================="
echo "NGS解析パイプライン"
echo "サンプル: ${SAMPLE}"
echo "開始時刻: $(date)"
echo "=========================================="

# ディレクトリ設定
BASE_DIR="/home/user/NGS"
FASTQ_DIR="${BASE_DIR}/fastq"
RESULTS_DIR="${BASE_DIR}/results/${SAMPLE}"
WORK_DIR="${BASE_DIR}/work/temp/${SAMPLE}"
REF_DIR="${BASE_DIR}/work/reference"

# 入力FASTQ
FASTQ_R1="${FASTQ_DIR}/${SAMPLE}_R1.fastq.gz"
FASTQ_R2="${FASTQ_DIR}/${SAMPLE}_R2.fastq.gz"

# FASTQファイルの存在確認
if [[ ! -f "$FASTQ_R1" ]]; then
  echo "[ERROR] R1 FASTQファイルが見つかりません: $FASTQ_R1"
  exit 1
fi
if [[ ! -f "$FASTQ_R2" ]]; then
  echo "[ERROR] R2 FASTQファイルが見つかりません: $FASTQ_R2"
  exit 1
fi

# ディレクトリ作成
mkdir -p "${RESULTS_DIR}"/{bam,vcf,qc,logs}
mkdir -p "${WORK_DIR}"

# ログファイル
LOG_FILE="${RESULTS_DIR}/logs/pipeline_$(date +%Y%m%d_%H%M%S).log"
exec &> >(tee -a "$LOG_FILE")

# 参照ファイル
REF="${REF_DIR}/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
KNOWN1="${REF_DIR}/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
KNOWN2="${REF_DIR}/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz"

# スレッド数
THREAD_FASTP=8
THREAD_BWA=16
THREAD_SAM=8
JAVA_MEM_MD=16g
JAVA_MEM_RG=8g
JAVA_MEM_BQSR=32g

# 中間ファイル（作業ディレクトリ）
CLEAN1="${WORK_DIR}/${SAMPLE}_clean_R1.fq.gz"
CLEAN2="${WORK_DIR}/${SAMPLE}_clean_R2.fq.gz"
BAM_SORTED="${WORK_DIR}/${SAMPLE}.sorted.bam"
BAM_DEDUP="${WORK_DIR}/${SAMPLE}.dedup.bam"
BAM_RG="${WORK_DIR}/${SAMPLE}.rg.bam"

# 最終結果ファイル（resultsディレクトリ）
BAM_BQSR="${RESULTS_DIR}/bam/${SAMPLE}.bqsr.bam"
VCF_RAW="${RESULTS_DIR}/vcf/${SAMPLE}.vcf.gz"
VCF_VEP="${RESULTS_DIR}/vcf/${SAMPLE}.vep.vcf.gz"
TSV_VEP="${RESULTS_DIR}/vcf/${SAMPLE}.vep.tsv"
RECALTAB="${RESULTS_DIR}/bam/recal.table"
METRICS="${RESULTS_DIR}/qc/metrics.txt"

###############################################################################
# Step 1: QC & Trimming (fastp)
###############################################################################
echo ""
echo "▶ Step 1: QC & Trimming (fastp)..."
fastp \
  -i "$FASTQ_R1" -I "$FASTQ_R2" \
  -o "$CLEAN1" -O "$CLEAN2" \
  -w "$THREAD_FASTP" \
  --html "${RESULTS_DIR}/qc/${SAMPLE}_fastp.html" \
  --json "${RESULTS_DIR}/qc/${SAMPLE}_fastp.json" \
  --detect_adapter_for_pe

echo "  ✔ fastp完了"

###############################################################################
# Step 2: Mapping (bwa-mem2) & Sort
###############################################################################
echo ""
echo "▶ Step 2: Mapping (bwa-mem2) & Sort..."
bwa-mem2 mem \
  -t "$THREAD_BWA" \
  -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:lib1" \
  "$REF" "$CLEAN1" "$CLEAN2" \
| samtools sort -@ "$THREAD_SAM" -o "$BAM_SORTED" -

samtools index "$BAM_SORTED"
echo "  ✔ マッピング完了"

###############################################################################
# Step 3: MarkDuplicates
###############################################################################
echo ""
echo "▶ Step 3: MarkDuplicates..."
gatk --java-options "-Xmx$JAVA_MEM_MD" MarkDuplicates \
  -I "$BAM_SORTED" \
  -O "$BAM_DEDUP" \
  -M "$METRICS"

echo "  ✔ MarkDuplicates完了"

###############################################################################
# Step 4: AddOrReplaceReadGroups
###############################################################################
echo ""
echo "▶ Step 4: AddOrReplaceReadGroups..."
gatk --java-options "-Xmx$JAVA_MEM_RG" AddOrReplaceReadGroups \
  -I "$BAM_DEDUP" \
  -O "$BAM_RG" \
  -RGID "${SAMPLE}" \
  -RGLB lib1 \
  -RGPL ILLUMINA \
  -RGPU unit1 \
  -RGSM "${SAMPLE}"

samtools index "$BAM_RG"
echo "  ✔ ReadGroup追加完了"

###############################################################################
# Step 5: Base Quality Score Recalibration (BQSR)
###############################################################################
echo ""
echo "▶ Step 5: BaseRecalibrator..."
gatk --java-options "-Xmx$JAVA_MEM_BQSR" BaseRecalibrator \
  -R "$REF" \
  -I "$BAM_RG" \
  --known-sites "$KNOWN1" \
  --known-sites "$KNOWN2" \
  -O "$RECALTAB"

echo ""
echo "▶ Step 6: ApplyBQSR..."
gatk --java-options "-Xmx$JAVA_MEM_BQSR" ApplyBQSR \
  -R "$REF" \
  -I "$BAM_RG" \
  --bqsr-recal-file "$RECALTAB" \
  -O "$BAM_BQSR"

samtools index "$BAM_BQSR"
echo "  ✔ BQSR完了"

###############################################################################
# Step 7: Variant Calling (DeepVariant)
###############################################################################
echo ""
echo "▶ Step 7: Variant Calling (DeepVariant)..."

# DeepVariant用の一時ディレクトリ
DV_TMP="${WORK_DIR}/deepvariant"
mkdir -p "$DV_TMP"

docker run \
  -v "${BASE_DIR}":"${BASE_DIR}" \
  google/deepvariant:1.8.0 \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type=WES \
  --ref="$REF" \
  --reads="$BAM_BQSR" \
  --output_vcf="$VCF_RAW" \
  --num_shards="$THREAD_BWA" \
  --intermediate_results_dir="$DV_TMP"

echo "  ✔ DeepVariant完了"

###############################################################################
# Step 8: VEP Annotation
###############################################################################
echo ""
echo "▶ Step 8: VEP Annotation..."

VEP_DIR="/home/user/NGS/tools/ensembl-vep"
VEP_CACHE="/home/user/NGS/work/vep_cache"

"${VEP_DIR}/vep" \
  --input_file "$VCF_RAW" \
  --output_file "$VCF_VEP" \
  --format vcf \
  --vcf \
  --compress_output bgzip \
  --species homo_sapiens \
  --assembly GRCh38 \
  --cache \
  --dir_cache "$VEP_CACHE" \
  --offline \
  --everything \
  --force_overwrite \
  --fork "$THREAD_FASTP"

tabix -p vcf "$VCF_VEP"
echo "  ✔ VEP完了"

###############################################################################
# Step 9: TSV変換
###############################################################################
echo ""
echo "▶ Step 9: VCF to TSV変換..."

"${BASE_DIR}/scripts/active/convert_vep_to_tsv.sh" "$VCF_VEP" "$TSV_VEP"
echo "  ✔ TSV変換完了"

###############################################################################
# Step 10: 中間ファイル削除
###############################################################################
echo ""
echo "▶ Step 10: 中間ファイル削除..."

rm -f "$CLEAN1" "$CLEAN2"
echo "    削除: clean_*.fq.gz"

rm -f "$BAM_SORTED" "${BAM_SORTED}.bai"
echo "    削除: sorted.bam"

rm -f "$BAM_DEDUP" "${BAM_DEDUP}.bai"
echo "    削除: dedup.bam"

rm -f "$BAM_RG" "${BAM_RG}.bai"
echo "    削除: rg.bam"

rm -rf "$DV_TMP"
echo "    削除: DeepVariant一時ファイル"

echo "  ✔ 中間ファイル削除完了"

###############################################################################
# 完了
###############################################################################
echo ""
echo "=========================================="
echo "✔ すべての解析が完了しました！"
echo "=========================================="
echo ""
echo "結果の場所: ${RESULTS_DIR}"
echo ""
echo "  📁 BAM:  ${RESULTS_DIR}/bam/${SAMPLE}.bqsr.bam"
echo "  📁 VCF:  ${RESULTS_DIR}/vcf/${SAMPLE}.vep.vcf.gz"
echo "  📁 TSV:  ${RESULTS_DIR}/vcf/${SAMPLE}.vep.tsv"
echo "  📁 QC:   ${RESULTS_DIR}/qc/"
echo "  📁 Logs: ${RESULTS_DIR}/logs/"
echo ""
echo "完了時刻: $(date)"
echo "=========================================="
