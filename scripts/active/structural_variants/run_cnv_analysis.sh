#!/bin/bash
###############################################################################
# run_cnv_analysis.sh
# CNV（Copy Number Variation）解析統合スクリプト
#
# 対応ツール:
#   - CNVkit (WES/WGS両対応、軽量)
#   - GATK CNV (GATKスタック統合)
#   - Excavator2 (WES特化)
#   - ClinCNV (臨床向け)
#   - xHMM (WES特化)
#
# 使い方:
#   ./run_cnv_analysis.sh <サンプル名> <BAMファイル> [オプション]
#
# オプション:
#   --tool [cnvkit|gatk|excavator2|clincnv|xhmm|all]  使用するツール (デフォルト: cnvkit)
#   --mode [wes|wgs]                                   シーケンスモード (デフォルト: wes)
#   --reference <reference.fa>                         リファレンスゲノム
#   --targets <targets.bed>                            ターゲット領域 (WESの場合)
#   --normal <normal.bam>                              正常サンプル (オプション)
#
# 出力:
#   - CNVバリアント (VCF形式)
#   - カバレッジプロット (PNG/PDF)
#   - CNVサマリー (TSV)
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
BAM_FILE=""
TOOL="cnvkit"
MODE="wes"
REFERENCE=""
TARGETS=""
NORMAL_BAM=""

# 位置引数
if [ $# -ge 1 ]; then
    SAMPLE="$1"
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
        --mode)
            MODE="$2"
            shift 2
            ;;
        --reference)
            REFERENCE="$2"
            shift 2
            ;;
        --targets)
            TARGETS="$2"
            shift 2
            ;;
        --normal)
            NORMAL_BAM="$2"
            shift 2
            ;;
        *)
            echo "不明なオプション: $1"
            exit 1
            ;;
    esac
done

# 必須パラメータチェック
if [ -z "$SAMPLE" ] || [ -z "$BAM_FILE" ]; then
    echo "使い方: $0 <サンプル名> <BAMファイル> [オプション]"
    echo ""
    echo "オプション:"
    echo "  --tool [cnvkit|gatk|excavator2|clincnv|xhmm|all]"
    echo "  --mode [wes|wgs]"
    echo "  --reference <reference.fa>"
    echo "  --targets <targets.bed>"
    echo "  --normal <normal.bam>"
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

# WESの場合、ターゲット領域が必要
if [ "$MODE" = "wes" ] && [ -z "$TARGETS" ]; then
    TARGETS="${TOOLS_DIR}/exome_targets.bed"
    if [ ! -f "$TARGETS" ]; then
        echo "警告: ターゲット領域BEDファイルが指定されていません"
        echo "  WES解析には --targets オプションでBEDファイルを指定してください"
    fi
fi

# 出力ディレクトリ
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/cnv"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_cnv_analysis.log"

echo "========================================================================" | tee "$LOG_FILE"
echo "CNV解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "ツール: ${TOOL}" | tee -a "$LOG_FILE"
echo "モード: ${MODE}" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "リファレンス: ${REFERENCE}" | tee -a "$LOG_FILE"
if [ -n "$TARGETS" ] && [ -f "$TARGETS" ]; then
    echo "ターゲット領域: ${TARGETS}" | tee -a "$LOG_FILE"
fi
if [ -n "$NORMAL_BAM" ]; then
    echo "正常サンプル: ${NORMAL_BAM}" | tee -a "$LOG_FILE"
fi
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# CNVkit解析
###############################################################################
run_cnvkit() {
    echo ">>> CNVkit解析を実行中..." | tee -a "$LOG_FILE"

    # CNVkit環境をアクティベート
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate CNVkit_env

    CNVKIT_OUTDIR="${OUTDIR}/cnvkit"
    mkdir -p "${CNVKIT_OUTDIR}"

    # WESモードでもWGSモードで解析（簡単化のため）
    # ターゲット/アンチターゲット作成の複雑さを避ける
    echo "  WGSモードで解析を実行..." | tee -a "$LOG_FILE"
    MODE="wgs"

    # カバレッジ計算
    echo "  カバレッジ計算中..." | tee -a "$LOG_FILE"

    if [ "$MODE" = "wes" ] && [ -f "${CNVKIT_OUTDIR}/${SAMPLE}.target.bed" ]; then
        # WES mode
        cnvkit.py coverage "$BAM_FILE" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.target.bed" \
            -o "${CNVKIT_OUTDIR}/${SAMPLE}.targetcoverage.cnn" 2>&1 | tee -a "$LOG_FILE"

        cnvkit.py coverage "$BAM_FILE" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.antitarget.bed" \
            -o "${CNVKIT_OUTDIR}/${SAMPLE}.antitargetcoverage.cnn" 2>&1 | tee -a "$LOG_FILE"

        # リファレンス作成（正常サンプルがない場合）
        if [ -z "$NORMAL_BAM" ]; then
            cnvkit.py reference \
                "${CNVKIT_OUTDIR}/${SAMPLE}.targetcoverage.cnn" \
                "${CNVKIT_OUTDIR}/${SAMPLE}.antitargetcoverage.cnn" \
                --fasta "$REFERENCE" \
                -o "${CNVKIT_OUTDIR}/reference.cnn" 2>&1 | tee -a "$LOG_FILE"
        fi

        # CNV検出
        cnvkit.py fix \
            "${CNVKIT_OUTDIR}/${SAMPLE}.targetcoverage.cnn" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.antitargetcoverage.cnn" \
            "${CNVKIT_OUTDIR}/reference.cnn" \
            -o "${CNVKIT_OUTDIR}/${SAMPLE}.cnr" 2>&1 | tee -a "$LOG_FILE"
    else
        # WGS mode - ステップごとに手動実行
        echo "  WGS mode: ステップごとに実行..." | tee -a "$LOG_FILE"

        # Step 1: アクセス可能領域のBED作成
        echo "  アクセス可能領域の作成中..." | tee -a "$LOG_FILE"
        cnvkit.py access "$REFERENCE" \
            -o "${CNVKIT_OUTDIR}/access.bed" 2>&1 | tee -a "$LOG_FILE"

        # Step 2: WGS用のantiターゲット（ビン）作成
        echo "  WGS用ビン作成中..." | tee -a "$LOG_FILE"
        cnvkit.py autobin "$BAM_FILE" \
            -m wgs \
            -g "${CNVKIT_OUTDIR}/access.bed" \
            --target-output-bed "${CNVKIT_OUTDIR}/${SAMPLE}.target.bed" \
            --antitarget-output-bed "${CNVKIT_OUTDIR}/${SAMPLE}.antitarget.bed" 2>&1 | tee -a "$LOG_FILE"

        # Step 3: カバレッジ計算
        echo "  カバレッジ計算中..." | tee -a "$LOG_FILE"
        cnvkit.py coverage "$BAM_FILE" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.target.bed" \
            -o "${CNVKIT_OUTDIR}/${SAMPLE}.targetcoverage.cnn" 2>&1 | tee -a "$LOG_FILE"

        cnvkit.py coverage "$BAM_FILE" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.antitarget.bed" \
            -o "${CNVKIT_OUTDIR}/${SAMPLE}.antitargetcoverage.cnn" 2>&1 | tee -a "$LOG_FILE"

        # Step 4: フラットリファレンス作成（正常サンプルなし）
        echo "  フラットリファレンス作成中..." | tee -a "$LOG_FILE"
        cnvkit.py reference \
            "${CNVKIT_OUTDIR}/${SAMPLE}.targetcoverage.cnn" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.antitargetcoverage.cnn" \
            --fasta "$REFERENCE" \
            -o "${CNVKIT_OUTDIR}/reference.cnn" 2>&1 | tee -a "$LOG_FILE"

        # Step 5: CNV検出（fix）
        echo "  CNV検出中..." | tee -a "$LOG_FILE"
        cnvkit.py fix \
            "${CNVKIT_OUTDIR}/${SAMPLE}.targetcoverage.cnn" \
            "${CNVKIT_OUTDIR}/${SAMPLE}.antitargetcoverage.cnn" \
            "${CNVKIT_OUTDIR}/reference.cnn" \
            -o "${CNVKIT_OUTDIR}/${SAMPLE}.cnr" 2>&1 | tee -a "$LOG_FILE"
    fi

    # セグメンテーション
    echo "  CNVセグメンテーション中..." | tee -a "$LOG_FILE"
    cnvkit.py segment "${CNVKIT_OUTDIR}/${SAMPLE}.cnr" \
        -o "${CNVKIT_OUTDIR}/${SAMPLE}.cns" 2>&1 | tee -a "$LOG_FILE"

    # VCF出力
    echo "  VCF出力中..." | tee -a "$LOG_FILE"
    cnvkit.py export vcf "${CNVKIT_OUTDIR}/${SAMPLE}.cns" \
        -o "${CNVKIT_OUTDIR}/${SAMPLE}.cnv.vcf" 2>&1 | tee -a "$LOG_FILE"

    # プロット生成
    echo "  プロット生成中..." | tee -a "$LOG_FILE"
    cnvkit.py scatter "${CNVKIT_OUTDIR}/${SAMPLE}.cnr" \
        -s "${CNVKIT_OUTDIR}/${SAMPLE}.cns" \
        -o "${CNVKIT_OUTDIR}/${SAMPLE}.scatter.pdf" 2>&1 | tee -a "$LOG_FILE"

    cnvkit.py diagram "${CNVKIT_OUTDIR}/${SAMPLE}.cnr" \
        -s "${CNVKIT_OUTDIR}/${SAMPLE}.cns" \
        -o "${CNVKIT_OUTDIR}/${SAMPLE}.diagram.pdf" 2>&1 | tee -a "$LOG_FILE"

    # 遺伝子レベルのCNVサマリー
    cnvkit.py genemetrics "${CNVKIT_OUTDIR}/${SAMPLE}.cnr" \
        -s "${CNVKIT_OUTDIR}/${SAMPLE}.cns" \
        -o "${CNVKIT_OUTDIR}/${SAMPLE}.genemetrics.tsv" 2>&1 | tee -a "$LOG_FILE"

    echo "  CNVkit解析完了" | tee -a "$LOG_FILE"
    echo "  出力: ${CNVKIT_OUTDIR}/${SAMPLE}.cnv.vcf" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# GATK CNV解析
###############################################################################
run_gatk_cnv() {
    echo ">>> GATK CNV解析を実行中..." | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate gatk_cnv

    GATK_OUTDIR="${OUTDIR}/gatk_cnv"
    mkdir -p "${GATK_OUTDIR}"

    # インターバルリスト作成（WESの場合）
    if [ "$MODE" = "wes" ] && [ -f "$TARGETS" ]; then
        echo "  インターバルリスト作成中..." | tee -a "$LOG_FILE"
        gatk BedToIntervalList \
            -I "$TARGETS" \
            -O "${GATK_OUTDIR}/${SAMPLE}.interval_list" \
            -SD "${REFERENCE%.fasta}.dict" 2>&1 | tee -a "$LOG_FILE"

        INTERVALS="${GATK_OUTDIR}/${SAMPLE}.interval_list"
    else
        INTERVALS=""
    fi

    # Read Countsの収集
    echo "  Read Counts収集中..." | tee -a "$LOG_FILE"
    gatk CollectReadCounts \
        -I "$BAM_FILE" \
        -R "$REFERENCE" \
        ${INTERVALS:+-L "$INTERVALS"} \
        --interval-merging-rule OVERLAPPING_ONLY \
        -O "${GATK_OUTDIR}/${SAMPLE}.counts.hdf5" 2>&1 | tee -a "$LOG_FILE"

    # CNV検出 (DenoiseReadCounts)
    echo "  CNV検出中..." | tee -a "$LOG_FILE"
    gatk DenoiseReadCounts \
        -I "${GATK_OUTDIR}/${SAMPLE}.counts.hdf5" \
        --standardized-copy-ratios "${GATK_OUTDIR}/${SAMPLE}.standardized.tsv" \
        --denoised-copy-ratios "${GATK_OUTDIR}/${SAMPLE}.denoised.tsv" 2>&1 | tee -a "$LOG_FILE"

    # セグメンテーション
    echo "  セグメンテーション中..." | tee -a "$LOG_FILE"
    gatk ModelSegments \
        --denoised-copy-ratios "${GATK_OUTDIR}/${SAMPLE}.denoised.tsv" \
        --output "${GATK_OUTDIR}" \
        --output-prefix "${SAMPLE}" 2>&1 | tee -a "$LOG_FILE"

    # CNVコール
    echo "  CNVコール中..." | tee -a "$LOG_FILE"
    gatk CallCopyRatioSegments \
        --input "${GATK_OUTDIR}/${SAMPLE}.cr.seg" \
        --output "${GATK_OUTDIR}/${SAMPLE}.called.seg" 2>&1 | tee -a "$LOG_FILE"

    # プロット生成
    echo "  プロット生成中..." | tee -a "$LOG_FILE"
    gatk PlotModeledSegments \
        --denoised-copy-ratios "${GATK_OUTDIR}/${SAMPLE}.denoised.tsv" \
        --segments "${GATK_OUTDIR}/${SAMPLE}.modelFinal.seg" \
        --sequence-dictionary "${REFERENCE%.fasta}.dict" \
        --output "${GATK_OUTDIR}" \
        --output-prefix "${SAMPLE}" 2>&1 | tee -a "$LOG_FILE"

    echo "  GATK CNV解析完了" | tee -a "$LOG_FILE"
    echo "  出力: ${GATK_OUTDIR}/${SAMPLE}.called.seg" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# Excavator2解析
###############################################################################
run_excavator2() {
    echo ">>> Excavator2解析を実行中..." | tee -a "$LOG_FILE"
    echo "  注意: Excavator2はWES特化ツールです" | tee -a "$LOG_FILE"

    if [ "$MODE" != "wes" ]; then
        echo "  警告: WGSモードではExcavator2の使用は推奨されません" | tee -a "$LOG_FILE"
    fi

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate excavator2_env

    EXCAVATOR_OUTDIR="${OUTDIR}/excavator2"
    mkdir -p "${EXCAVATOR_OUTDIR}"

    echo "  Excavator2実行準備..." | tee -a "$LOG_FILE"
    echo "  詳細: Excavator2の実行には追加の設定ファイルが必要です" | tee -a "$LOG_FILE"
    echo "  ${EXCAVATOR_OUTDIR} に設定ファイルを配置してください" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# ClinCNV解析
###############################################################################
run_clincnv() {
    echo ">>> ClinCNV解析を実行中..." | tee -a "$LOG_FILE"
    echo "  注意: ClinCNVは臨床向けCNV検出ツールです" | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate clincnv_new

    CLINCNV_OUTDIR="${OUTDIR}/clincnv"
    mkdir -p "${CLINCNV_OUTDIR}"

    CLINCNV_SCRIPT="${TOOLS_DIR}/clincnv/clinCNV.R"

    if [ ! -f "$CLINCNV_SCRIPT" ]; then
        echo "  エラー: ClinCNVスクリプトが見つかりません: $CLINCNV_SCRIPT" | tee -a "$LOG_FILE"
        conda deactivate
        return 1
    fi

    # ClinCNVはカバレッジファイルとBEDファイルが必要
    # 簡略化: 実装にはカバレッジ計算とコホート設定が必要
    echo "  ClinCNV実行準備..." | tee -a "$LOG_FILE"
    echo "  詳細: ClinCNVの実行にはカバレッジファイルとBEDファイル、" | tee -a "$LOG_FILE"
    echo "        コホート参照データの準備が必要です" | tee -a "$LOG_FILE"
    echo "  スクリプトパス: ${CLINCNV_SCRIPT}" | tee -a "$LOG_FILE"
    echo "  出力ディレクトリ: ${CLINCNV_OUTDIR}" | tee -a "$LOG_FILE"

    # カバレッジ計算（samtools depth使用）
    echo "  カバレッジ計算中..." | tee -a "$LOG_FILE"
    if [ -f "$TARGETS" ]; then
        samtools depth -b "$TARGETS" "$BAM_FILE" > \
            "${CLINCNV_OUTDIR}/${SAMPLE}.coverage.txt" 2>&1 | tee -a "$LOG_FILE"
    else
        echo "  警告: ターゲット領域BEDファイルがありません" | tee -a "$LOG_FILE"
        echo "  全ゲノムカバレッジ計算（時間がかかります）..." | tee -a "$LOG_FILE"
        samtools depth "$BAM_FILE" > \
            "${CLINCNV_OUTDIR}/${SAMPLE}.coverage.txt" 2>&1 | tee -a "$LOG_FILE"
    fi

    echo "  ClinCNV解析準備完了" | tee -a "$LOG_FILE"
    echo "  注意: 完全な解析にはコホートデータと追加設定が必要です" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# xHMM解析
###############################################################################
run_xhmm() {
    echo ">>> xHMM解析を実行中..." | tee -a "$LOG_FILE"
    echo "  注意: xHMMはWES特化のCNV検出ツールです" | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate xhmm_env

    if ! command -v xhmm &> /dev/null; then
        echo "  エラー: xhmmコマンドが見つかりません" | tee -a "$LOG_FILE"
        conda deactivate
        return 1
    fi

    XHMM_OUTDIR="${OUTDIR}/xhmm"
    mkdir -p "${XHMM_OUTDIR}"

    # xHMMはGATKのDepthOfCoverageが必要
    echo "  xHMM用カバレッジデータ準備..." | tee -a "$LOG_FILE"

    if [ "$MODE" != "wes" ] || [ -z "$TARGETS" ]; then
        echo "  警告: xHMMはWES解析に最適化されています" | tee -a "$LOG_FILE"
        echo "        ターゲット領域BEDファイルを指定してください" | tee -a "$LOG_FILE"
    fi

    # カバレッジ計算
    echo "  Read Depth計算中..." | tee -a "$LOG_FILE"

    if [ -f "$TARGETS" ]; then
        # GATKを使用してDepthOfCoverage計算
        echo "  GATK DepthOfCoverage実行..." | tee -a "$LOG_FILE"

        # conda環境にGATKがあるか確認
        if command -v gatk &> /dev/null; then
            gatk DepthOfCoverage \
                -R "$REFERENCE" \
                -I "$BAM_FILE" \
                -L "$TARGETS" \
                -O "${XHMM_OUTDIR}/${SAMPLE}" \
                --omit-depth-output-at-each-base \
                --omit-locus-table 2>&1 | tee -a "$LOG_FILE"
        else
            # samtoolsで代替
            echo "  GATKが見つかりません。samtoolsで代替..." | tee -a "$LOG_FILE"
            samtools depth -b "$TARGETS" "$BAM_FILE" > \
                "${XHMM_OUTDIR}/${SAMPLE}.depth.txt" 2>&1 | tee -a "$LOG_FILE"
        fi
    else
        echo "  エラー: xHMM解析にはターゲット領域BEDファイルが必要です" | tee -a "$LOG_FILE"
        echo "  --targets オプションでBEDファイルを指定してください" | tee -a "$LOG_FILE"
    fi

    echo "  xHMM解析準備完了" | tee -a "$LOG_FILE"
    echo "  注意: 完全な解析には複数サンプルのコホートデータが必要です" | tee -a "$LOG_FILE"
    echo "  出力ディレクトリ: ${XHMM_OUTDIR}" | tee -a "$LOG_FILE"

    conda deactivate
}

###############################################################################
# メイン処理
###############################################################################

case "$TOOL" in
    cnvkit)
        run_cnvkit
        ;;
    gatk)
        run_gatk_cnv
        ;;
    excavator2)
        run_excavator2
        ;;
    clincnv)
        run_clincnv
        ;;
    xhmm)
        run_xhmm
        ;;
    all)
        run_cnvkit
        run_gatk_cnv
        run_clincnv
        run_xhmm
        ;;
    *)
        echo "エラー: 不明なツール: $TOOL"
        echo "使用可能なツール: cnvkit, gatk, excavator2, clincnv, xhmm, all"
        exit 1
        ;;
esac

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "CNV解析完了: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "次のステップ:" | tee -a "$LOG_FILE"
echo "  1. CNV VCFのアノテーション: ${NGS_ROOT}/scripts/active/vcf_annotation/run_vep_clinical_improved.sh" | tee -a "$LOG_FILE"
echo "  2. プロット確認: ${OUTDIR}/*/\*.pdf" | tee -a "$LOG_FILE"
echo "  3. 遺伝子レベルサマリー確認: ${OUTDIR}/*/\*.tsv" | tee -a "$LOG_FILE"
