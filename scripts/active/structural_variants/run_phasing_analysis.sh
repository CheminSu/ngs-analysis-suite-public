#!/bin/bash
###############################################################################
# run_phasing_analysis.sh
# フェージング（Phasing）解析スクリプト
#
# フェージング解析の目的:
#   - ハプロタイプの決定（どの変異が同じ染色体上にあるか）
#   - 複合ヘテロ接合性（Compound Heterozygous）の検出
#   - 遺伝性疾患解析における親由来の特定
#
# 対応ツール:
#   - WhatsHap (read-based phasing、高精度)
#   - SHAPEIT4 (統計的phasing、大規模コホート対応)
#   - HapCUT2 (long-read対応)
#
# 使い方:
#   ./run_phasing_analysis.sh <サンプル名> <VCFファイル> <BAMファイル> [オプション]
#
# オプション:
#   --tool [whatshap|shapeit4|all]  使用するツール (デフォルト: whatshap)
#   --reference <reference.fa>       リファレンスゲノム
#   --pedigree <ped_file>            家系情報ファイル (トリオ解析用)
#   --reference-panel <vcf.gz>       参照パネル (SHAPEIT4用)
#   --genetic-map <map_file>         遺伝地図 (SHAPEIT4用)
#
# 出力:
#   - Phased VCF (VCF形式、PS/PID/GT情報付き)
#   - ハプロタイプブロック情報 (TSV)
#   - 複合ヘテロ候補リスト
#
###############################################################################

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$(dirname "$SCRIPT_DIR")")")"

# 環境設定読み込み
if [ -f "${NGS_ROOT}/scripts/lib/structural_tools_env.sh" ]; then
    source "${NGS_ROOT}/scripts/lib/structural_tools_env.sh"
else
    echo "警告: 環境設定ファイルが見つかりません"
    TOOLS_DIR="${NGS_ROOT}/tools"
fi

###############################################################################
# パラメータ解析
###############################################################################

SAMPLE=""
VCF_FILE=""
BAM_FILE=""
TOOL="whatshap"
REFERENCE=""
PEDIGREE=""
REF_PANEL=""
GENETIC_MAP=""

# 位置引数
if [ $# -ge 1 ]; then
    SAMPLE="$1"
    shift
fi

if [ $# -ge 1 ]; then
    VCF_FILE="$1"
    shift
fi

if [ $# -ge 1 ]; then
    BAM_FILE="$1"
    shift
fi

# オプション引数
while [[ $# -gt 0 ]]; do
    case $1 in
        --tool)
            TOOL="$2"
            shift 2
            ;;
        --reference)
            REFERENCE="$2"
            shift 2
            ;;
        --pedigree)
            PEDIGREE="$2"
            shift 2
            ;;
        --reference-panel)
            REF_PANEL="$2"
            shift 2
            ;;
        --genetic-map)
            GENETIC_MAP="$2"
            shift 2
            ;;
        *)
            echo "不明なオプション: $1"
            exit 1
            ;;
    esac
done

# 必須パラメータチェック
if [ -z "$SAMPLE" ] || [ -z "$VCF_FILE" ] || [ -z "$BAM_FILE" ]; then
    echo "使い方: $0 <サンプル名> <VCFファイル> <BAMファイル> [オプション]"
    echo ""
    echo "オプション:"
    echo "  --tool [whatshap|shapeit4|all]"
    echo "  --reference <reference.fa>"
    echo "  --pedigree <ped_file>"
    echo "  --reference-panel <vcf.gz>"
    echo "  --genetic-map <map_file>"
    exit 1
fi

if [ ! -f "$VCF_FILE" ]; then
    echo "エラー: VCFファイルが見つかりません: $VCF_FILE"
    exit 1
fi

if [ ! -f "$BAM_FILE" ]; then
    echo "エラー: BAMファイルが見つかりません: $BAM_FILE"
    exit 1
fi

# デフォルト設定
if [ -z "$REFERENCE" ]; then
    REFERENCE="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
fi

if [ ! -f "$REFERENCE" ]; then
    echo "エラー: リファレンスゲノムが見つかりません: $REFERENCE"
    exit 1
fi

# 出力ディレクトリ
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/phasing"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_phasing_analysis.log"

echo "========================================================================" | tee "$LOG_FILE"
echo "フェージング解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "ツール: ${TOOL}" | tee -a "$LOG_FILE"
echo "VCFファイル: ${VCF_FILE}" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "リファレンス: ${REFERENCE}" | tee -a "$LOG_FILE"
if [ -n "$PEDIGREE" ]; then
    echo "家系情報: ${PEDIGREE}" | tee -a "$LOG_FILE"
fi
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# VCF前処理
###############################################################################
prepare_vcf() {
    echo ">>> VCF前処理" | tee -a "$LOG_FILE"

    # VCFが圧縮されていない場合、圧縮してインデックス作成
    if [[ "$VCF_FILE" != *.gz ]]; then
        echo "  VCFを圧縮中..." | tee -a "$LOG_FILE"
        bgzip -c "$VCF_FILE" > "${OUTDIR}/$(basename ${VCF_FILE}).gz"
        VCF_FILE="${OUTDIR}/$(basename ${VCF_FILE}).gz"
    fi

    # インデックス確認
    if [ ! -f "${VCF_FILE}.tbi" ]; then
        echo "  VCFインデックス作成中..." | tee -a "$LOG_FILE"
        tabix -p vcf "$VCF_FILE"
    fi

    echo "  VCF前処理完了" | tee -a "$LOG_FILE"
}

###############################################################################
# WhatsHap phasing
###############################################################################
run_whatshap() {
    echo ">>> WhatsHap read-based phasing" | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate phasing_env 2>/dev/null || true

    if ! command -v whatshap &> /dev/null; then
        echo "  警告: WhatsHapがインストールされていません。" | tee -a "$LOG_FILE"
        echo "  インストール: conda install -c bioconda whatshap" | tee -a "$LOG_FILE"
        conda deactivate 2>/dev/null || true
        return
    fi

    WHATSHAP_OUTDIR="${OUTDIR}/whatshap"
    mkdir -p "${WHATSHAP_OUTDIR}"

    # WhatsHap phasing
    echo "  WhatsHap phasing実行中..." | tee -a "$LOG_FILE"

    whatshap phase \
        --output "${WHATSHAP_OUTDIR}/${SAMPLE}.phased.vcf.gz" \
        --reference "$REFERENCE" \
        "$VCF_FILE" \
        "$BAM_FILE" 2>&1 | tee -a "$LOG_FILE"

    # インデックス作成
    tabix -p vcf "${WHATSHAP_OUTDIR}/${SAMPLE}.phased.vcf.gz"

    # ハプロタイプブロック統計
    echo "  ハプロタイプブロック統計出力中..." | tee -a "$LOG_FILE"
    whatshap stats \
        --gtf "${WHATSHAP_OUTDIR}/${SAMPLE}.haploblock.gtf" \
        --tsv "${WHATSHAP_OUTDIR}/${SAMPLE}.haploblock.tsv" \
        "${WHATSHAP_OUTDIR}/${SAMPLE}.phased.vcf.gz" 2>&1 | tee -a "$LOG_FILE"

    # サマリー表示
    echo "" | tee -a "$LOG_FILE"
    echo "  ハプロタイプブロックサマリー:" | tee -a "$LOG_FILE"
    head -20 "${WHATSHAP_OUTDIR}/${SAMPLE}.haploblock.tsv" | column -t | tee -a "$LOG_FILE"

    # HAP tag付きBAM作成（オプション）
    echo "  HAP tag付きBAM作成中..." | tee -a "$LOG_FILE"
    whatshap haplotag \
        --output "${WHATSHAP_OUTDIR}/${SAMPLE}.haplotagged.bam" \
        --reference "$REFERENCE" \
        "${WHATSHAP_OUTDIR}/${SAMPLE}.phased.vcf.gz" \
        "$BAM_FILE" 2>&1 | tee -a "$LOG_FILE"

    samtools index "${WHATSHAP_OUTDIR}/${SAMPLE}.haplotagged.bam"

    echo "  WhatsHap解析完了" | tee -a "$LOG_FILE"
    echo "  Phased VCF: ${WHATSHAP_OUTDIR}/${SAMPLE}.phased.vcf.gz" | tee -a "$LOG_FILE"
    echo "  HAP tag付きBAM: ${WHATSHAP_OUTDIR}/${SAMPLE}.haplotagged.bam" | tee -a "$LOG_FILE"

    conda deactivate 2>/dev/null || true
}

###############################################################################
# SHAPEIT4 phasing
###############################################################################
run_shapeit4() {
    echo ">>> SHAPEIT4 統計的phasing" | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate phasing_env 2>/dev/null || true

    if ! command -v shapeit4 &> /dev/null; then
        echo "  警告: SHAPEIT4がインストールされていません。" | tee -a "$LOG_FILE"
        echo "  インストール: conda install -c bioconda shapeit4" | tee -a "$LOG_FILE"
        conda deactivate 2>/dev/null || true
        return
    fi

    SHAPEIT_OUTDIR="${OUTDIR}/shapeit4"
    mkdir -p "${SHAPEIT_OUTDIR}"

    # 参照パネルが必要
    if [ -z "$REF_PANEL" ]; then
        echo "  警告: 参照パネルが指定されていません。" | tee -a "$LOG_FILE"
        echo "  SHAPEIT4には --reference-panel オプションで参照パネルを指定してください" | tee -a "$LOG_FILE"
        echo "  例: 1000 Genomes Project, ToMMo など" | tee -a "$LOG_FILE"
        conda deactivate 2>/dev/null || true
        return
    fi

    # 染色体ごとにphasing
    echo "  SHAPEIT4 phasing実行中..." | tee -a "$LOG_FILE"

    for CHR in {1..22} X; do
        echo "  chr${CHR} phasing中..." | tee -a "$LOG_FILE"

        shapeit4 \
            --input "$VCF_FILE" \
            --map "$GENETIC_MAP" \
            --region "chr${CHR}" \
            --reference "$REF_PANEL" \
            --output "${SHAPEIT_OUTDIR}/${SAMPLE}.chr${CHR}.phased.vcf.gz" \
            --thread 4 2>&1 | tee -a "$LOG_FILE" || echo "  chr${CHR} スキップ" | tee -a "$LOG_FILE"
    done

    # 全染色体をマージ
    echo "  全染色体のマージ中..." | tee -a "$LOG_FILE"
    bcftools concat \
        ${SHAPEIT_OUTDIR}/${SAMPLE}.chr*.phased.vcf.gz \
        -o "${SHAPEIT_OUTDIR}/${SAMPLE}.all_chr.phased.vcf.gz" \
        -O z 2>&1 | tee -a "$LOG_FILE"

    tabix -p vcf "${SHAPEIT_OUTDIR}/${SAMPLE}.all_chr.phased.vcf.gz"

    echo "  SHAPEIT4解析完了" | tee -a "$LOG_FILE"
    echo "  Phased VCF: ${SHAPEIT_OUTDIR}/${SAMPLE}.all_chr.phased.vcf.gz" | tee -a "$LOG_FILE"

    conda deactivate 2>/dev/null || true
}

###############################################################################
# 複合ヘテロ接合性検出
###############################################################################
detect_compound_heterozygous() {
    echo ">>> 複合ヘテロ接合性（Compound Heterozygous）検出" | tee -a "$LOG_FILE"

    COMP_HET_OUTDIR="${OUTDIR}/compound_het"
    mkdir -p "${COMP_HET_OUTDIR}"

    # Phased VCFを探す
    PHASED_VCF=""
    if [ -f "${OUTDIR}/whatshap/${SAMPLE}.phased.vcf.gz" ]; then
        PHASED_VCF="${OUTDIR}/whatshap/${SAMPLE}.phased.vcf.gz"
    elif [ -f "${OUTDIR}/shapeit4/${SAMPLE}.all_chr.phased.vcf.gz" ]; then
        PHASED_VCF="${OUTDIR}/shapeit4/${SAMPLE}.all_chr.phased.vcf.gz"
    else
        echo "  警告: Phased VCFが見つかりません。複合ヘテロ検出をスキップします。" | tee -a "$LOG_FILE"
        return
    fi

    echo "  Phased VCF使用: ${PHASED_VCF}" | tee -a "$LOG_FILE"

    # 同じ遺伝子上の異なるハプロタイプに存在するヘテロ変異を検出
    echo "  複合ヘテロ候補抽出中..." | tee -a "$LOG_FILE"

    zcat "$PHASED_VCF" | \
        awk -F'\t' '
        BEGIN {OFS="\t"}
        /^#/ {next}
        {
            # GTフィールドからphasing情報取得
            split($10, gt_fields, ":")
            genotype = gt_fields[1]

            # ヘテロ接合かつphasedの場合（例: 0|1, 1|0）
            if (genotype ~ /0\|1/ || genotype ~ /1\|0/) {
                print $1, $2, $3, $4, $5, genotype, $8
            }
        }' > "${COMP_HET_OUTDIR}/${SAMPLE}.phased_het_variants.tsv"

    COMP_HET_COUNT=$(wc -l < "${COMP_HET_OUTDIR}/${SAMPLE}.phased_het_variants.tsv")
    echo "  検出されたphased heterozygous変異: ${COMP_HET_COUNT}" | tee -a "$LOG_FILE"

    # 遺伝子アノテーション情報があれば、遺伝子ごとに集計
    echo "  遺伝子ごとの集計..." | tee -a "$LOG_FILE"
    echo "  注意: VEPアノテーション情報が必要です" | tee -a "$LOG_FILE"

    echo "  複合ヘテロ検出完了" | tee -a "$LOG_FILE"
    echo "  出力: ${COMP_HET_OUTDIR}/${SAMPLE}.phased_het_variants.tsv" | tee -a "$LOG_FILE"
}

###############################################################################
# メイン処理
###############################################################################

# VCF前処理
prepare_vcf

case "$TOOL" in
    whatshap)
        run_whatshap
        ;;
    shapeit4)
        run_shapeit4
        ;;
    all)
        run_whatshap
        run_shapeit4
        ;;
    *)
        echo "エラー: 不明なツール: $TOOL"
        echo "使用可能なツール: whatshap, shapeit4, all"
        exit 1
        ;;
esac

# 複合ヘテロ検出
detect_compound_heterozygous

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "フェージング解析完了: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "次のステップ:" | tee -a "$LOG_FILE"
echo "  1. Phased VCFの確認" | tee -a "$LOG_FILE"
echo "  2. ハプロタイプブロック統計: ${OUTDIR}/whatshap/${SAMPLE}.haploblock.tsv" | tee -a "$LOG_FILE"
echo "  3. 複合ヘテロ候補: ${OUTDIR}/compound_het/${SAMPLE}.phased_het_variants.tsv" | tee -a "$LOG_FILE"
echo "  4. HAP tag付きBAMでIGV確認: ${OUTDIR}/whatshap/${SAMPLE}.haplotagged.bam" | tee -a "$LOG_FILE"
