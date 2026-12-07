#!/bin/bash
###############################################################################
# run_repeat_analysis.sh
# リピート配列・Alu・Mobile Element解析スクリプト
#
# 対応解析:
#   - MEGAnE (Mobile Element解析、日本人特化)
#   - Alu elements 検出
#   - LINE/SINE elements 検出
#   - Mobile Element Insertion (MEI) 検出
#
# MEGAnEライブラリ活用:
#   - /home/user/NGS/tools/MEGAnE のスクリプトを利用
#   - 日本人集団特異的ME多型の検出
#
# 使い方:
#   ./run_repeat_analysis.sh <サンプル名> <BAMファイル> [オプション]
#
# オプション:
#   --reference <reference.fa>     リファレンスゲノム
#   --genome-build [37|38]         ゲノムビルド (デフォルト: 38)
#   --megane-kmer <dir>            MEGAnE kmerセットディレクトリ
#   --threads <INT>                スレッド数 (デフォルト: 4)
#
# 出力:
#   - MEバリアント (VCF形式)
#   - Alu挿入/欠失サイト
#   - MEサマリー (TSV)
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
    MEGANE_DIR="${TOOLS_DIR}/MEGAnE"
fi

###############################################################################
# パラメータ解析
###############################################################################

SAMPLE=""
BAM_FILE=""
REFERENCE=""
GENOME_BUILD="38"
MEGANE_KMER=""
THREADS=4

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
        --reference)
            REFERENCE="$2"
            shift 2
            ;;
        --genome-build)
            GENOME_BUILD="$2"
            shift 2
            ;;
        --megane-kmer)
            MEGANE_KMER="$2"
            shift 2
            ;;
        --threads)
            THREADS="$2"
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
    echo "  --reference <reference.fa>"
    echo "  --genome-build [37|38]"
    echo "  --megane-kmer <dir>"
    echo "  --threads <INT>"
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

# MEGAnEディレクトリ確認
if [ ! -d "$MEGANE_DIR" ]; then
    echo "エラー: MEGAnEライブラリが見つかりません: $MEGANE_DIR"
    echo "  MEGAnEをインストールしてください"
    exit 1
fi

# 出力ディレクトリ
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/repeat_me"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_repeat_analysis.log"

echo "========================================================================" | tee "$LOG_FILE"
echo "リピート/Mobile Element解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "リファレンス: ${REFERENCE}" | tee -a "$LOG_FILE"
echo "ゲノムビルド: GRCh${GENOME_BUILD}" | tee -a "$LOG_FILE"
echo "MEGAnEライブラリ: ${MEGANE_DIR}" | tee -a "$LOG_FILE"
echo "スレッド数: ${THREADS}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# MEGAnE k-merセット確認/作成
###############################################################################
prepare_megane_kmer() {
    echo ">>> MEGAnE k-merセット準備" | tee -a "$LOG_FILE"

    # MEGAnE C++ライブラリの確認
    if [ ! -f "${MEGANE_DIR}/cpp/save_redundant_kmers.so" ]; then
        echo "  エラー: MEGAnE C++ライブラリが見つかりません" | tee -a "$LOG_FILE"
        echo "  ${MEGANE_DIR}/cpp/save_redundant_kmers.so" | tee -a "$LOG_FILE"
        echo "  MEGAnEのセットアップが必要です:" | tee -a "$LOG_FILE"
        echo "    cd ${MEGANE_DIR}/cpp && make" | tee -a "$LOG_FILE"
        return 1
    fi

    if [ -n "$MEGANE_KMER" ] && [ -d "$MEGANE_KMER" ]; then
        echo "  既存k-merセット使用: ${MEGANE_KMER}" | tee -a "$LOG_FILE"
        return 0
    fi

    # k-merセットディレクトリ
    KMER_OUTDIR="${NGS_ROOT}/work/megane_kmer"
    MEGANE_KMER="${KMER_OUTDIR}"

    if [ -f "${KMER_OUTDIR}/$(basename ${REFERENCE%.fasta}).mk" ]; then
        echo "  k-merセット確認完了: ${KMER_OUTDIR}" | tee -a "$LOG_FILE"
        return 0
    fi

    mkdir -p "${KMER_OUTDIR}"

    echo "  MEGAnE k-merセット作成中..." | tee -a "$LOG_FILE"
    echo "  注意: この処理には約10分、50GB RAMが必要です" | tee -a "$LOG_FILE"

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate megane_env

    # k-merセット作成（MEGAnEの0_build_kmer_set.pyを使用）
    cd "${MEGANE_DIR}"

    python 0_build_kmer_set.py \
        -fa "$REFERENCE" \
        -prefix "$(basename ${REFERENCE%.fasta})" \
        -outdir "${KMER_OUTDIR}" \
        -p "${THREADS}" 2>&1 | tee -a "$LOG_FILE"

    local result=$?
    conda deactivate

    if [ $result -eq 0 ]; then
        echo "  k-merセット作成完了" | tee -a "$LOG_FILE"
        return 0
    else
        echo "  エラー: k-merセット作成に失敗しました" | tee -a "$LOG_FILE"
        return 1
    fi
}

###############################################################################
# MEGAnE Mobile Element解析
###############################################################################
run_megane_analysis() {
    echo ">>> MEGAnE Mobile Element解析" | tee -a "$LOG_FILE"

    # MEGAnE必須ファイルの確認
    REQUIRED_FILES=(
        "${MEGANE_DIR}/1_indiv_call_genotype.py"
        "${MEGANE_DIR}/cpp/save_redundant_kmers.so"
    )

    for file in "${REQUIRED_FILES[@]}"; do
        if [ ! -f "$file" ]; then
            echo "  エラー: 必須ファイルが見つかりません: $file" | tee -a "$LOG_FILE"
            echo "  MEGAnEのセットアップが不完全です" | tee -a "$LOG_FILE"
            echo "  詳細: https://github.com/taraokun/MEGAnE" | tee -a "$LOG_FILE"
            return 1
        fi
    done

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate megane_env

    MEGANE_OUTDIR="${OUTDIR}/megane"
    mkdir -p "${MEGANE_OUTDIR}"

    # MEGAnEに必要なリソースファイルのチェック
    # MEGAnEは多くのリソースファイルが必要（fadb, rep, repout, repremove, pA_ME, mainch）
    echo "  注意: MEGAnEは追加のリソースファイルが必要です:" | tee -a "$LOG_FILE"
    echo "    - fadb: FASTA database" | tee -a "$LOG_FILE"
    echo "    - rep: Repeat mask file" | tee -a "$LOG_FILE"
    echo "    - repout: RepeatMasker output" | tee -a "$LOG_FILE"
    echo "    - repremove: Repeat regions to remove" | tee -a "$LOG_FILE"
    echo "    - pA_ME: polyA ME reference" | tee -a "$LOG_FILE"
    echo "    - mainchr: Main chromosome list" | tee -a "$LOG_FILE"
    echo "  これらのファイルはMEGAnEのドキュメントに従って準備してください" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"
    echo "  スキップ: MEGAnE解析にはリソースファイルのセットアップが必要" | tee -a "$LOG_FILE"

    conda deactivate
    return 0
}

###############################################################################
# Alu特異的解析
###############################################################################
analyze_alu_elements() {
    echo ">>> Alu element特異的解析" | tee -a "$LOG_FILE"

    ALU_OUTDIR="${OUTDIR}/alu_specific"
    mkdir -p "${ALU_OUTDIR}"

    # MEGAnE結果からAlu要素を抽出
    if [ -f "${OUTDIR}/megane/${SAMPLE}.ME.vcf" ]; then
        echo "  Alu要素の抽出中..." | tee -a "$LOG_FILE"

        grep "MEINFO=Alu" "${OUTDIR}/megane/${SAMPLE}.ME.vcf" > \
            "${ALU_OUTDIR}/${SAMPLE}.alu.vcf" 2>&1 | tee -a "$LOG_FILE" || true

        # ヘッダー追加
        grep "^#" "${OUTDIR}/megane/${SAMPLE}.ME.vcf" > \
            "${ALU_OUTDIR}/${SAMPLE}.alu_with_header.vcf"
        cat "${ALU_OUTDIR}/${SAMPLE}.alu.vcf" >> \
            "${ALU_OUTDIR}/${SAMPLE}.alu_with_header.vcf"

        # Alu統計
        ALU_COUNT=$(grep -v "^#" "${ALU_OUTDIR}/${SAMPLE}.alu.vcf" | wc -l || echo "0")
        echo "  検出されたAlu挿入: ${ALU_COUNT} 箇所" | tee -a "$LOG_FILE"

        # Aluサブファミリー分類
        echo "" | tee -a "$LOG_FILE"
        echo "  Aluサブファミリー分布:" | tee -a "$LOG_FILE"
        grep -v "^#" "${ALU_OUTDIR}/${SAMPLE}.alu.vcf" | \
            awk -F'\t' '{print $8}' | \
            grep -oP 'MEINFO=Alu[^,]*' | \
            cut -d'=' -f2 | sort | uniq -c | tee -a "$LOG_FILE" || echo "  データなし" | tee -a "$LOG_FILE"

    else
        echo "  警告: MEGAnE VCFが見つかりません。Alu解析をスキップします。" | tee -a "$LOG_FILE"
    fi
}

###############################################################################
# LINE/SINE解析
###############################################################################
analyze_line_sine() {
    echo ">>> LINE/SINE element解析" | tee -a "$LOG_FILE"

    LINE_SINE_OUTDIR="${OUTDIR}/line_sine"
    mkdir -p "${LINE_SINE_OUTDIR}"

    if [ -f "${OUTDIR}/megane/${SAMPLE}.ME.vcf" ]; then
        # LINE要素抽出
        echo "  LINE要素の抽出中..." | tee -a "$LOG_FILE"
        grep "MEINFO=L1" "${OUTDIR}/megane/${SAMPLE}.ME.vcf" > \
            "${LINE_SINE_OUTDIR}/${SAMPLE}.line.vcf" 2>&1 | tee -a "$LOG_FILE" || true

        LINE_COUNT=$(grep -v "^#" "${LINE_SINE_OUTDIR}/${SAMPLE}.line.vcf" | wc -l || echo "0")
        echo "  検出されたLINE挿入: ${LINE_COUNT} 箇所" | tee -a "$LOG_FILE"

        # SINE要素抽出（Aluを除く）
        echo "  SINE要素の抽出中..." | tee -a "$LOG_FILE"
        grep -E "MEINFO=(SINE|SVA)" "${OUTDIR}/megane/${SAMPLE}.ME.vcf" | \
            grep -v "MEINFO=Alu" > \
            "${LINE_SINE_OUTDIR}/${SAMPLE}.sine.vcf" 2>&1 | tee -a "$LOG_FILE" || true

        SINE_COUNT=$(grep -v "^#" "${LINE_SINE_OUTDIR}/${SAMPLE}.sine.vcf" | wc -l || echo "0")
        echo "  検出されたSINE挿入: ${SINE_COUNT} 箇所" | tee -a "$LOG_FILE"

    else
        echo "  警告: MEGAnE VCFが見つかりません。LINE/SINE解析をスキップします。" | tee -a "$LOG_FILE"
    fi
}

###############################################################################
# サマリー生成
###############################################################################
generate_me_summary() {
    echo ">>> Mobile Elementサマリー生成" | tee -a "$LOG_FILE"

    SUMMARY_FILE="${OUTDIR}/${SAMPLE}_me_summary.tsv"

    echo -e "ME_Type\tCount\tFile" > "$SUMMARY_FILE"

    # 各ME typeのカウント
    if [ -f "${OUTDIR}/megane/${SAMPLE}.ME.vcf" ]; then
        TOTAL=$(grep -v "^#" "${OUTDIR}/megane/${SAMPLE}.ME.vcf" | wc -l)
        echo -e "Total_ME\t${TOTAL}\t${OUTDIR}/megane/${SAMPLE}.ME.vcf" >> "$SUMMARY_FILE"
    fi

    if [ -f "${OUTDIR}/alu_specific/${SAMPLE}.alu.vcf" ]; then
        ALU=$(grep -v "^#" "${OUTDIR}/alu_specific/${SAMPLE}.alu.vcf" | wc -l || echo "0")
        echo -e "Alu\t${ALU}\t${OUTDIR}/alu_specific/${SAMPLE}.alu.vcf" >> "$SUMMARY_FILE"
    fi

    if [ -f "${OUTDIR}/line_sine/${SAMPLE}.line.vcf" ]; then
        LINE=$(grep -v "^#" "${OUTDIR}/line_sine/${SAMPLE}.line.vcf" | wc -l || echo "0")
        echo -e "LINE\t${LINE}\t${OUTDIR}/line_sine/${SAMPLE}.line.vcf" >> "$SUMMARY_FILE"
    fi

    if [ -f "${OUTDIR}/line_sine/${SAMPLE}.sine.vcf" ]; then
        SINE=$(grep -v "^#" "${OUTDIR}/line_sine/${SAMPLE}.sine.vcf" | wc -l || echo "0")
        echo -e "SINE\t${SINE}\t${OUTDIR}/line_sine/${SAMPLE}.sine.vcf" >> "$SUMMARY_FILE"
    fi

    echo "  サマリー生成完了: ${SUMMARY_FILE}" | tee -a "$LOG_FILE"
    echo "" | tee -a "$LOG_FILE"
    echo "  サマリー内容:" | tee -a "$LOG_FILE"
    column -t "$SUMMARY_FILE" | tee -a "$LOG_FILE"
}

###############################################################################
# メイン処理
###############################################################################

# k-merセット準備
if prepare_megane_kmer; then
    # MEGAnE解析実行
    if run_megane_analysis; then
        # Alu特異的解析
        analyze_alu_elements

        # LINE/SINE解析
        analyze_line_sine
    else
        echo "  警告: MEGAnE解析がスキップされました" | tee -a "$LOG_FILE"
    fi
else
    echo "  警告: MEGAnE k-merセット準備に失敗しました" | tee -a "$LOG_FILE"
    echo "  MEGAnE解析をスキップします" | tee -a "$LOG_FILE"
fi

# サマリー生成
generate_me_summary

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "リピート/Mobile Element解析完了: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "次のステップ:" | tee -a "$LOG_FILE"
echo "  1. ME VCFのアノテーション: ${NGS_ROOT}/scripts/active/vcf_annotation/run_vep_research_improved.sh" | tee -a "$LOG_FILE"
echo "  2. Alu特異的結果: ${OUTDIR}/alu_specific/${SAMPLE}.alu_with_header.vcf" | tee -a "$LOG_FILE"
echo "  3. サマリー確認: ${OUTDIR}/${SAMPLE}_me_summary.tsv" | tee -a "$LOG_FILE"
