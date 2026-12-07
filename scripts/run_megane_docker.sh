#!/bin/bash
###############################################################################
# run_megane_docker.sh
# MEGAnE (Docker/Singularity版) 実行スクリプト
# モバイルエレメント挿入検出の高精度ツール
#
# 使い方:
#   ./run_megane_docker.sh <サンプル名> <BAMファイル> [GRCh37|GRCh38]
#
###############################################################################

set -Eeuo pipefail

SAMPLE=${1:-""}
BAM_FILE=${2:-""}
GENOME_VERSION=${3:-"GRCh38"}

if [ -z "$SAMPLE" ] || [ -z "$BAM_FILE" ]; then
  cat <<EOF
使い方: $0 <サンプル名> <BAMファイル> [GRCh37|GRCh38]

例:
  $0 2025GEXO_01a sample.bqsr.bam GRCh38
  $0 Patient001 patient001.bam GRCh37

注意:
  - MEGAnEはDocker/Singularityコンテナでの実行が推奨されます
  - 初回実行時にコンテナイメージをダウンロードします（数GB）
  - 30x WGSで約1時間、4スレッド使用時
EOF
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

OUTDIR="${NGS_ROOT}/results/${SAMPLE}/megane"
mkdir -p "${OUTDIR}/logs"

LOG_FILE="${NGS_ROOT}/logs/${SAMPLE}_megane.log"
REF_FASTA="${NGS_REF_FASTA:-/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
THREADS=${NGS_THREADS_BWA:-4}

# MEGAnE k-merセットディレクトリ
KMER_DIR="${NGS_ROOT}/work/megane_kmer"
mkdir -p "$KMER_DIR"

echo "========================================================================"  | tee "$LOG_FILE"
echo "MEGAnE (Mobile Element Genotyping Analysis Environment)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "サンプル: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "ゲノム版: ${GENOME_VERSION}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "スレッド数: ${THREADS}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

### Docker/Singularity確認 ##################################################
CONTAINER_CMD=""

if command -v singularity &> /dev/null; then
  echo ">>> Singularityが利用可能です" | tee -a "$LOG_FILE"
  CONTAINER_CMD="singularity"
  SIF_FILE="${NGS_ROOT}/tools/MEGAnE.sif"

  if [ ! -f "$SIF_FILE" ]; then
    echo ">>> MEGAnE Singularityイメージをダウンロード中..." | tee -a "$LOG_FILE"
    singularity build "$SIF_FILE" docker://shoheikojima/megane:v1.0.0.beta 2>&1 | tee -a "$LOG_FILE"
  fi

elif command -v docker &> /dev/null; then
  echo ">>> Dockerが利用可能です" | tee -a "$LOG_FILE"
  CONTAINER_CMD="docker"

  # イメージの存在確認
  if ! docker images | grep -q "shoheikojima/megane"; then
    echo ">>> MEGAnE Dockerイメージをダウンロード中..." | tee -a "$LOG_FILE"
    docker pull shoheikojima/megane:v1.0.0.beta 2>&1 | tee -a "$LOG_FILE"
  fi

else
  echo "❌ エラー: DockerまたはSingularityが必要です" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"
  echo "インストール方法:" | tee -a "$LOG_FILE"
  echo "  Docker: https://docs.docker.com/get-docker/" | tee -a "$LOG_FILE"
  echo "  Singularity: https://sylabs.io/guides/latest/user-guide/" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"
  echo "または、簡易版MEI解析をご利用ください:" | tee -a "$LOG_FILE"
  echo "  ${NGS_ROOT}/scripts/run_mei_analysis.sh ${SAMPLE} ${BAM_FILE}" | tee -a "$LOG_FILE"
  exit 1
fi

### Step 0: k-merセット構築 ##################################################
KMER_PREFIX=$(basename "${REF_FASTA%.fa*}")
KMER_FILE="${KMER_DIR}/${KMER_PREFIX}.mk"

if [ ! -f "$KMER_FILE" ]; then
  echo ">>> k-merセット構築中（初回のみ、約10分）..." | tee -a "$LOG_FILE"

  if [ "$CONTAINER_CMD" = "singularity" ]; then
    singularity exec "$SIF_FILE" build_kmerset \
      -fa "$REF_FASTA" \
      -prefix "$KMER_PREFIX" \
      -outdir "$KMER_DIR" 2>&1 | tee -a "$LOG_FILE"

  elif [ "$CONTAINER_CMD" = "docker" ]; then
    docker run --rm \
      -v "$(dirname ${REF_FASTA}):$(dirname ${REF_FASTA}):ro" \
      -v "${KMER_DIR}:${KMER_DIR}" \
      shoheikojima/megane:v1.0.0.beta \
      build_kmerset \
      -fa "$REF_FASTA" \
      -prefix "$KMER_PREFIX" \
      -outdir "$KMER_DIR" 2>&1 | tee -a "$LOG_FILE"
  fi

  if [ ! -f "$KMER_FILE" ]; then
    echo "❌ エラー: k-merセット構築に失敗しました" | tee -a "$LOG_FILE"
    exit 1
  fi
  echo "✅ k-merセット構築完了" | tee -a "$LOG_FILE"
else
  echo "✓ k-merセット既存: ${KMER_FILE}" | tee -a "$LOG_FILE"
fi

### Step 1: MEI検出とジェノタイピング ########################################
echo "" | tee -a "$LOG_FILE"
echo ">>> MEI検出とジェノタイピング実行中..." | tee -a "$LOG_FILE"

# ゲノムバージョンに応じたコマンド
if [ "$GENOME_VERSION" = "GRCh37" ] || [ "$GENOME_VERSION" = "hg19" ]; then
  CALL_CMD="call_genotype_37"
else
  CALL_CMD="call_genotype_38"
fi

if [ "$CONTAINER_CMD" = "singularity" ]; then
  singularity exec "$SIF_FILE" "$CALL_CMD" \
    -i "$BAM_FILE" \
    -fa "$REF_FASTA" \
    -mk "$KMER_FILE" \
    -outdir "$OUTDIR" \
    -sample_name "$SAMPLE" \
    -p "$THREADS" 2>&1 | tee -a "$LOG_FILE"

elif [ "$CONTAINER_CMD" = "docker" ]; then
  docker run --rm \
    -v "$(dirname $BAM_FILE):$(dirname $BAM_FILE):ro" \
    -v "$(dirname ${REF_FASTA}):$(dirname ${REF_FASTA}):ro" \
    -v "$(dirname ${KMER_FILE}):$(dirname ${KMER_FILE}):ro" \
    -v "${OUTDIR}:${OUTDIR}" \
    shoheikojima/megane:v1.0.0.beta \
    "$CALL_CMD" \
    -i "$BAM_FILE" \
    -fa "$REF_FASTA" \
    -mk "$KMER_FILE" \
    -outdir "$OUTDIR" \
    -sample_name "$SAMPLE" \
    -p "$THREADS" 2>&1 | tee -a "$LOG_FILE"
fi

### 結果確認 #################################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 結果サマリー" | tee -a "$LOG_FILE"

if [ -f "${OUTDIR}/${SAMPLE}.mei.vcf" ] || [ -f "${OUTDIR}/${SAMPLE}.mei.vcf.gz" ]; then
  echo "✅ MEI検出完了" | tee -a "$LOG_FILE"

  # VCFファイルの統計
  if [ -f "${OUTDIR}/${SAMPLE}.mei.vcf.gz" ]; then
    MEI_COUNT=$(bcftools view -H "${OUTDIR}/${SAMPLE}.mei.vcf.gz" | wc -l)
  else
    MEI_COUNT=$(grep -v "^#" "${OUTDIR}/${SAMPLE}.mei.vcf" | wc -l)
  fi

  echo "  検出されたMEI: ${MEI_COUNT}個" | tee -a "$LOG_FILE"

  # MEIタイプ別統計
  echo "" | tee -a "$LOG_FILE"
  echo "  MEIタイプ別:" | tee -a "$LOG_FILE"
  if [ -f "${OUTDIR}/${SAMPLE}.mei.vcf.gz" ]; then
    bcftools view -H "${OUTDIR}/${SAMPLE}.mei.vcf.gz" | \
      awk '{print $8}' | grep -oP 'MEINFO=[^;]+' | cut -d'=' -f2 | cut -d',' -f1 | \
      sort | uniq -c | awk '{print "    "$2": "$1}' | tee -a "$LOG_FILE"
  fi

else
  echo "⚠️  MEI VCFファイルが見つかりません" | tee -a "$LOG_FILE"
  echo "出力ディレクトリを確認してください: ${OUTDIR}" | tee -a "$LOG_FILE"
fi

echo "" | tee -a "$LOG_FILE"
echo "========================================================================"  | tee -a "$LOG_FILE"
echo "✅ MEGAnE解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================"  | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "出力ファイル:" | tee -a "$LOG_FILE"
echo "  ${OUTDIR}/" | tee -a "$LOG_FILE"
ls -lh "$OUTDIR" | tee -a "$LOG_FILE"
