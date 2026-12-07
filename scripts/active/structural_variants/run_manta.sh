#!/bin/bash
###############################################################################
# run_manta.sh
# Manta: 構造変異（SV）検出ツール（Illumina公式）
#
# 使い方:
#   ./run_manta.sh <サンプル名> <BAMファイル>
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
NGS_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"
source "${NGS_ROOT}/tools/config_master.sh" 2>/dev/null || true

OUTDIR="${NGS_ROOT}/results/${SAMPLE}/manta"
WORKDIR="${OUTDIR}/work"
mkdir -p "${OUTDIR}" "${WORKDIR}"

LOG_FILE="${NGS_ROOT}/logs/${SAMPLE}_manta.log"
REF_FASTA="${NGS_REF_FASTA:-/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
THREADS=${NGS_THREADS_BWA:-8}

# Manta実行ファイル
# まずconda環境を有効化
source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null || true
conda activate manta_env 2>/dev/null || true

if command -v configManta.py &> /dev/null; then
  MANTA_CONFIG="$(which configManta.py)"
elif [ -f "${NGS_ROOT}/tools/manta/bin/configManta.py" ]; then
  MANTA_CONFIG="${NGS_ROOT}/tools/manta/bin/configManta.py"
else
  echo "エラー: Mantaが見つかりません"
  echo "セットアップを実行してください: ${NGS_ROOT}/scripts/setup_advanced_tools.sh"
  exit 1
fi

echo "========================================================================"  | tee "$LOG_FILE"
echo "Manta 構造変異（SV）検出" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "サンプル: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "スレッド数: ${THREADS}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

### Step 1: Manta設定 #######################################################
echo ">>> Manta設定中..." | tee -a "$LOG_FILE"

# 既存の設定ディレクトリを削除
if [ -d "${WORKDIR}/MantaWorkflow" ]; then
  rm -rf "${WORKDIR}/MantaWorkflow"
fi

# BAMインデックス確認
if [ ! -f "${BAM_FILE}.bai" ]; then
  echo "  BAMインデックス作成中..." | tee -a "$LOG_FILE"
  samtools index "$BAM_FILE" 2>&1 | tee -a "$LOG_FILE"
fi

# Manta設定実行
python "$MANTA_CONFIG" \
  --bam "$BAM_FILE" \
  --referenceFasta "$REF_FASTA" \
  --runDir "${WORKDIR}/MantaWorkflow" 2>&1 | tee -a "$LOG_FILE"

echo "  ✓ Manta設定完了" | tee -a "$LOG_FILE"

### Step 2: Manta実行 #######################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> Manta SV検出実行中..." | tee -a "$LOG_FILE"

"${WORKDIR}/MantaWorkflow/runWorkflow.py" \
  -j "$THREADS" \
  -m local 2>&1 | tee -a "$LOG_FILE"

### Step 3: 結果コピーとインデックス作成 ####################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 結果ファイル処理中..." | tee -a "$LOG_FILE"

# 結果ファイルをコピー
cp "${WORKDIR}/MantaWorkflow/results/variants/diploidSV.vcf.gz" \
   "${OUTDIR}/${SAMPLE}.manta.diploidSV.vcf.gz"

cp "${WORKDIR}/MantaWorkflow/results/variants/candidateSV.vcf.gz" \
   "${OUTDIR}/${SAMPLE}.manta.candidateSV.vcf.gz"

cp "${WORKDIR}/MantaWorkflow/results/variants/candidateSmallIndels.vcf.gz" \
   "${OUTDIR}/${SAMPLE}.manta.smallIndels.vcf.gz"

# インデックス作成
for vcf in "${OUTDIR}"/*.vcf.gz; do
  if [ ! -f "${vcf}.tbi" ]; then
    tabix -p vcf "$vcf"
  fi
done

### Step 4: 統計情報 ########################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> SV統計" | tee -a "$LOG_FILE"

DIPLOID_COUNT=$(bcftools view -H "${OUTDIR}/${SAMPLE}.manta.diploidSV.vcf.gz" | wc -l)
CANDIDATE_COUNT=$(bcftools view -H "${OUTDIR}/${SAMPLE}.manta.candidateSV.vcf.gz" | wc -l)
INDEL_COUNT=$(bcftools view -H "${OUTDIR}/${SAMPLE}.manta.smallIndels.vcf.gz" | wc -l)

echo "  Diploid SV: ${DIPLOID_COUNT}" | tee -a "$LOG_FILE"
echo "  Candidate SV: ${CANDIDATE_COUNT}" | tee -a "$LOG_FILE"
echo "  Small Indels: ${INDEL_COUNT}" | tee -a "$LOG_FILE"

# SVタイプ別統計
echo "" | tee -a "$LOG_FILE"
echo "  SVタイプ別:" | tee -a "$LOG_FILE"
bcftools view -H "${OUTDIR}/${SAMPLE}.manta.diploidSV.vcf.gz" | \
  awk '{print $8}' | grep -oP 'SVTYPE=[^;]+' | cut -d'=' -f2 | \
  sort | uniq -c | awk '{print "    "$2": "$1}' | tee -a "$LOG_FILE" || echo "    (SVが検出されませんでした)" | tee -a "$LOG_FILE"

### Step 5: サマリーレポート ################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> サマリーレポート作成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_manta_summary.txt"

cat > "$SUMMARY_FILE" <<EOF
================================================================================
Manta 構造変異（SV）検出サマリー: ${SAMPLE}
================================================================================
解析日時: $(date)
BAMファイル: ${BAM_FILE}

[検出されたSV]
  Diploid SV (高信頼度):     ${DIPLOID_COUNT}
  Candidate SV (候補):       ${CANDIDATE_COUNT}
  Small Indels (<50bp):      ${INDEL_COUNT}

[SVタイプ]
EOF

bcftools view -H "${OUTDIR}/${SAMPLE}.manta.diploidSV.vcf.gz" | \
  awk '{print $8}' | grep -oP 'SVTYPE=[^;]+' | cut -d'=' -f2 | \
  sort | uniq -c | awk '{print "  "$2": "$1}' >> "$SUMMARY_FILE"

cat >> "$SUMMARY_FILE" <<EOF

[Mantaについて]
  - Illumina公式のSV検出ツール
  - Deletion (DEL), Insertion (INS), Duplication (DUP), Inversion (INV),
    Translocation (BND) を検出
  - Paired-end readsとSplit readsを統合解析
  - 臨床診断にも広く使用されている

[出力ファイル]
  Diploid SV:    ${OUTDIR}/${SAMPLE}.manta.diploidSV.vcf.gz
  Candidate SV:  ${OUTDIR}/${SAMPLE}.manta.candidateSV.vcf.gz
  Small Indels:  ${OUTDIR}/${SAMPLE}.manta.smallIndels.vcf.gz

[推奨される次のステップ]
  1. SVをVEPでアノテーション
  2. 臨床的に重要な遺伝子領域のSVをフィルタリング
  3. 既知のSV多型データベース（DGV, gnomAD-SV等）と比較
  4. PCRやロングリードシーケンスによる検証
================================================================================
EOF

cat "$SUMMARY_FILE" | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "✅ Manta解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
