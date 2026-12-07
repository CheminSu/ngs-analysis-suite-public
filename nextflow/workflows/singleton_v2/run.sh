#!/bin/bash
# =============================================================================
# Singleton Pipeline v2 - CLIランチャー
# =============================================================================
#
# 使い方:
#   # FASTQから実行
#   ./run.sh --sample SAMPLE01 --fastq1 R1.fq.gz --fastq2 R2.fq.gz --outdir results/ --hpo "HP:0001263,HP:0000609"
#
#   # BAMから実行
#   ./run.sh --sample SAMPLE01 --bam sample.bam --outdir results/
#
#   # VCFから実行 (BAM付き = CNV/SV/Repeatも実行)
#   ./run.sh --sample SAMPLE01 --dv-vcf dv.vcf.gz --gatk-vcf gatk.vcf.gz --bam sample.bam --outdir results/
#
#   # GUIで起動
#   ./run.sh --gui
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── Defaults ──
SAMPLE=""
INPUT_TYPE=""
FASTQ1="" ; FASTQ2=""
BAM="" ; BAI=""
DV_VCF="" ; GATK_VCF=""
SEX="unknown"
HPO=""
OUTDIR=""
EXTRA_ARGS=""

# ── Parse arguments ──
while [[ $# -gt 0 ]]; do
    case $1 in
        --gui)         python3 "${SCRIPT_DIR}/launch_gui.py" ; exit 0 ;;
        --sample)      SAMPLE="$2" ; shift 2 ;;
        --fastq1)      FASTQ1="$2" ; INPUT_TYPE="fastq" ; shift 2 ;;
        --fastq2)      FASTQ2="$2" ; shift 2 ;;
        --bam)         BAM="$2" ; shift 2 ;;
        --dv-vcf)      DV_VCF="$2" ; INPUT_TYPE="vcf" ; shift 2 ;;
        --gatk-vcf)    GATK_VCF="$2" ; shift 2 ;;
        --sex)         SEX="$2" ; shift 2 ;;
        --hpo)         HPO="$2" ; shift 2 ;;
        --outdir)      OUTDIR="$2" ; shift 2 ;;
        --no-resume)   shift ;;  # ignored: resume is always on via nextflow.config
        *)             EXTRA_ARGS="${EXTRA_ARGS} $1" ; shift ;;
    esac
done

# ── Detect input type ──
if [[ -z "$INPUT_TYPE" ]]; then
    if [[ -n "$FASTQ1" ]]; then
        INPUT_TYPE="fastq"
    elif [[ -n "$BAM" && -z "$DV_VCF" ]]; then
        INPUT_TYPE="bam"
    elif [[ -n "$DV_VCF" ]]; then
        INPUT_TYPE="vcf"
    else
        echo "エラー: 入力ファイルを指定してください (--fastq1, --bam, --dv-vcf)"
        echo "GUIモード: ./run.sh --gui"
        exit 1
    fi
fi

# ── Validation ──
[[ -z "$SAMPLE" ]] && { echo "エラー: --sample を指定してください"; exit 1; }
[[ -z "$OUTDIR" ]] && OUTDIR="/data/extradrive21/results/${SAMPLE}_$(date +%Y%m%d)"

# ── Generate samplesheet ──
TIMESTAMP=$(date '+%Y%m%d_%H%M%S')
mkdir -p "${OUTDIR}/config"
SS_PATH="${OUTDIR}/config/samplesheet_${TIMESTAMP}.csv"

case "$INPUT_TYPE" in
    fastq)
        echo "sample,fastq_1,fastq_2,sex,hpo_terms" > "$SS_PATH"
        echo "${SAMPLE},${FASTQ1},${FASTQ2},${SEX},${HPO}" >> "$SS_PATH"
        [[ -z "$BAI" && -n "$BAM" ]] && BAI="${BAM}.bai"
        ;;
    bam)
        BAI="${BAM%.bam}.bai"
        [[ ! -f "$BAI" ]] && BAI="${BAM}.bai"
        echo "sample,bam,bai,sex,hpo_terms" > "$SS_PATH"
        echo "${SAMPLE},${BAM},${BAI},${SEX},${HPO}" >> "$SS_PATH"
        ;;
    vcf)
        if [[ -n "$BAM" ]]; then
            BAI="${BAM%.bam}.bai"
            [[ ! -f "$BAI" ]] && BAI="${BAM}.bai"
        else
            BAI="NA"
            BAM="NA"
        fi
        echo "sample,dv_vcf,gatk_vcf,bam,bai,sex,hpo_terms" > "$SS_PATH"
        echo "${SAMPLE},${DV_VCF},${GATK_VCF},${BAM},${BAI},${SEX},${HPO}" >> "$SS_PATH"
        ;;
esac

# ── Print summary ──
echo "============================================"
echo " Singleton Pipeline v2"
echo "============================================"
echo " サンプル:   ${SAMPLE}"
echo " 入力:       ${INPUT_TYPE}"
echo " 性別:       ${SEX}"
echo " HPO:        ${HPO:-なし}"
echo " 出力:       ${OUTDIR}"
echo " BED:        Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed"
echo " CNV Panel:  100 samples (gCNV + ClinCNV)"
echo "============================================"
echo ""
echo " 解析内容:"
echo "   [1] SNV: DeepVariant + GATK → 統合リスト"
echo "   [2] CNV: gCNV (cohort) + ClinCNV (cohort) → Ensemble → ClassifyCNV"
echo "   [3] SV:  Manta + Delly + Smoove → SURVIVOR"
echo "   [4] Exomiser: 表現型スコアリング"
echo "   [5] ExpansionHunter: STRリピート"
echo "   [6] Mosaic: Mutect2 tumor-only"
echo "   [7] mtDNA: ミトコンドリア解析"
echo "============================================"
echo ""

# ── Run Nextflow ──
cd "${SCRIPT_DIR}"

nextflow run main.nf \
    -profile standard \
    --input "${SS_PATH}" \
    --input_type "${INPUT_TYPE}" \
    --outdir "${OUTDIR}" \
    --hpo_terms "${HPO:-HP:0000001}" \
    -with-report "${OUTDIR}/pipeline_info/report.html" \
    -with-timeline "${OUTDIR}/pipeline_info/timeline.html" \
    -with-trace "${OUTDIR}/pipeline_info/trace.txt" \
    ${EXTRA_ARGS} \
    2>&1 | tee "${OUTDIR}/pipeline_log_${TIMESTAMP}.txt"

echo ""
echo "============================================"
echo " 完了: $(date)"
echo " 出力: ${OUTDIR}"
echo "============================================"
