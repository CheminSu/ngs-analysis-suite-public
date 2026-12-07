#!/bin/bash
#===============================================================================
# CNV解析統合パイプライン
# CNVkit, GATK CNV, Excavator2 を使用した包括的CNV解析
#
# 使用方法:
#   ./run_cnv_analysis.sh -p <proband_bam> -c <control_bam_list> -o <output_dir> -t <target_bed> -n <sample_name>
#
# 必要な環境:
#   - CNVkit_env (conda環境)
#   - gatk_cnv (conda環境)
#   - excavator2_env (conda環境)
#
# 依存関係:
#   - CNVkit
#   - GATK (4.x)
#   - Excavator2
#   - samtools
#   - bedtools
#===============================================================================

set -e
set -o pipefail

# デフォルト設定
REFERENCE="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
EXCAVATOR2_DIR="/home/user/tools/excavator2"
EXCAVATOR2_TARGET_DIR="/home/user/tools/excavator2/data/targets/hg38/Exome_w50K"
THREADS=8

# 色付き出力
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

log_info() {
    echo -e "${GREEN}[INFO]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_warn() {
    echo -e "${YELLOW}[WARN]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

usage() {
    cat << EOF
使用方法: $0 [オプション]

必須オプション:
    -p, --proband       プロバンド（解析対象）のBAMファイルパス
    -c, --controls      コントロールBAMファイルのリスト（カンマ区切り）
    -o, --output        出力ディレクトリ
    -t, --targets       ターゲット領域BEDファイル
    -n, --name          サンプル名

オプション:
    -r, --reference     リファレンスFASTAファイル（デフォルト: hg38）
    -j, --threads       スレッド数（デフォルト: 8）
    --cnvkit-only       CNVkitのみ実行
    --gatk-only         GATK CNVのみ実行
    --excavator2-only   Excavator2のみ実行
    -h, --help          このヘルプを表示

例:
    $0 -p /path/to/proband.bam \\
       -c /path/to/ctrl1.bam,/path/to/ctrl2.bam,/path/to/ctrl3.bam \\
       -o /path/to/output \\
       -t /path/to/targets.bed \\
       -n SampleName

EOF
    exit 1
}

# 引数パース
PROBAND_BAM=""
CONTROL_BAMS=""
OUTPUT_DIR=""
TARGET_BED=""
SAMPLE_NAME=""
RUN_CNVKIT=true
RUN_GATK=true
RUN_EXCAVATOR2=true

while [[ $# -gt 0 ]]; do
    case $1 in
        -p|--proband)
            PROBAND_BAM="$2"
            shift 2
            ;;
        -c|--controls)
            CONTROL_BAMS="$2"
            shift 2
            ;;
        -o|--output)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -t|--targets)
            TARGET_BED="$2"
            shift 2
            ;;
        -n|--name)
            SAMPLE_NAME="$2"
            shift 2
            ;;
        -r|--reference)
            REFERENCE="$2"
            shift 2
            ;;
        -j|--threads)
            THREADS="$2"
            shift 2
            ;;
        --cnvkit-only)
            RUN_GATK=false
            RUN_EXCAVATOR2=false
            shift
            ;;
        --gatk-only)
            RUN_CNVKIT=false
            RUN_EXCAVATOR2=false
            shift
            ;;
        --excavator2-only)
            RUN_CNVKIT=false
            RUN_GATK=false
            shift
            ;;
        -h|--help)
            usage
            ;;
        *)
            log_error "不明なオプション: $1"
            usage
            ;;
    esac
done

# 必須引数チェック
if [[ -z "$PROBAND_BAM" || -z "$CONTROL_BAMS" || -z "$OUTPUT_DIR" || -z "$TARGET_BED" || -z "$SAMPLE_NAME" ]]; then
    log_error "必須オプションが指定されていません"
    usage
fi

# ファイル存在チェック
check_file() {
    if [[ ! -f "$1" ]]; then
        log_error "ファイルが見つかりません: $1"
        exit 1
    fi
}

check_file "$PROBAND_BAM"
check_file "$TARGET_BED"
check_file "$REFERENCE"

# コントロールBAMファイルのチェック
IFS=',' read -ra CTRL_ARRAY <<< "$CONTROL_BAMS"
for ctrl in "${CTRL_ARRAY[@]}"; do
    check_file "$ctrl"
done

log_info "=== CNV解析パイプライン開始 ==="
log_info "プロバンド: $PROBAND_BAM"
log_info "コントロール数: ${#CTRL_ARRAY[@]}"
log_info "出力ディレクトリ: $OUTPUT_DIR"
log_info "ターゲット: $TARGET_BED"
log_info "サンプル名: $SAMPLE_NAME"

# 出力ディレクトリ作成
mkdir -p "$OUTPUT_DIR"/{cnvkit,gatk_cnv,excavator2,summary}

#===============================================================================
# CNVkit解析
#===============================================================================
run_cnvkit() {
    log_info "=== CNVkit解析開始 ==="

    local CNVKIT_DIR="$OUTPUT_DIR/cnvkit"

    # conda環境有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate CNVkit_env

    cd "$CNVKIT_DIR"

    # コントロールBAMリスト作成
    local NORMAL_ARGS=""
    for ctrl in "${CTRL_ARRAY[@]}"; do
        NORMAL_ARGS="$NORMAL_ARGS $ctrl"
    done

    log_info "CNVkit batch実行中..."
    cnvkit.py batch \
        "$PROBAND_BAM" \
        --normal $NORMAL_ARGS \
        --targets "$TARGET_BED" \
        --fasta "$REFERENCE" \
        --output-reference "$CNVKIT_DIR/pooled_reference.cnn" \
        --output-dir "$CNVKIT_DIR" \
        --diagram --scatter \
        -p "$THREADS"

    # CNVコール
    local CNR_FILE=$(ls "$CNVKIT_DIR"/*.cnr 2>/dev/null | head -1)
    if [[ -n "$CNR_FILE" ]]; then
        log_info "CNVコール実行中..."
        cnvkit.py call "$CNR_FILE" -o "$CNVKIT_DIR/${SAMPLE_NAME}.call.cns"

        # VCF出力
        log_info "VCF形式で出力中..."
        cnvkit.py export vcf "$CNVKIT_DIR/${SAMPLE_NAME}.call.cns" \
            -o "$CNVKIT_DIR/${SAMPLE_NAME}.cnvkit.vcf"

        # 性別推定
        log_info "性別推定中..."
        cnvkit.py sex "$CNR_FILE" > "$CNVKIT_DIR/${SAMPLE_NAME}.sex.txt"
    fi

    log_info "CNVkit解析完了"
    conda deactivate
}

#===============================================================================
# GATK CNV解析
#===============================================================================
run_gatk_cnv() {
    log_info "=== GATK CNV解析開始 ==="

    local GATK_DIR="$OUTPUT_DIR/gatk_cnv"
    mkdir -p "$GATK_DIR"/{counts,segments}

    # conda環境有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate gatk_cnv

    # interval list作成（BEDから変換）
    local INTERVAL_LIST="$GATK_DIR/targets.interval_list"
    log_info "Interval list作成中..."

    # ヘッダー作成
    gatk BedToIntervalList \
        -I "$TARGET_BED" \
        -O "$INTERVAL_LIST" \
        -SD "${REFERENCE%.fasta}.dict"

    # 1. プロバンドのリードカウント収集
    log_info "プロバンドのリードカウント収集中..."
    gatk CollectReadCounts \
        -I "$PROBAND_BAM" \
        -L "$INTERVAL_LIST" \
        --interval-merging-rule OVERLAPPING_ONLY \
        -O "$GATK_DIR/counts/${SAMPLE_NAME}.counts.hdf5"

    # 2. コントロールのリードカウント収集
    log_info "コントロールのリードカウント収集中..."
    local COUNT_FILES=""
    for ctrl in "${CTRL_ARRAY[@]}"; do
        local ctrl_name=$(basename "$ctrl" .bam)
        ctrl_name=${ctrl_name%.bqsr}

        gatk CollectReadCounts \
            -I "$ctrl" \
            -L "$INTERVAL_LIST" \
            --interval-merging-rule OVERLAPPING_ONLY \
            -O "$GATK_DIR/counts/${ctrl_name}.counts.hdf5" &
    done
    wait

    # カウントファイルリスト作成
    for ctrl in "${CTRL_ARRAY[@]}"; do
        local ctrl_name=$(basename "$ctrl" .bam)
        ctrl_name=${ctrl_name%.bqsr}
        COUNT_FILES="$COUNT_FILES -I $GATK_DIR/counts/${ctrl_name}.counts.hdf5"
    done

    # 3. Panel of Normals作成
    log_info "Panel of Normals作成中..."
    gatk CreateReadCountPanelOfNormals \
        $COUNT_FILES \
        -O "$GATK_DIR/cnv_pon.hdf5"

    # 4. デノイズ
    log_info "リードカウントのデノイズ中..."
    gatk DenoiseReadCounts \
        -I "$GATK_DIR/counts/${SAMPLE_NAME}.counts.hdf5" \
        --count-panel-of-normals "$GATK_DIR/cnv_pon.hdf5" \
        --standardized-copy-ratios "$GATK_DIR/segments/${SAMPLE_NAME}.standardizedCR.tsv" \
        --denoised-copy-ratios "$GATK_DIR/segments/${SAMPLE_NAME}.denoisedCR.tsv"

    # 5. セグメンテーション
    log_info "セグメンテーション実行中..."
    gatk ModelSegments \
        --denoised-copy-ratios "$GATK_DIR/segments/${SAMPLE_NAME}.denoisedCR.tsv" \
        --output "$GATK_DIR/segments" \
        --output-prefix "$SAMPLE_NAME"

    # 6. CNVコール
    log_info "CNVコール実行中..."
    gatk CallCopyRatioSegments \
        --input "$GATK_DIR/segments/${SAMPLE_NAME}.cr.seg" \
        --output "$GATK_DIR/segments/${SAMPLE_NAME}.called.seg"

    log_info "GATK CNV解析完了"
    conda deactivate
}

#===============================================================================
# Excavator2解析
#===============================================================================
run_excavator2() {
    log_info "=== Excavator2解析開始 ==="

    local EXC_DIR="$OUTPUT_DIR/excavator2"
    mkdir -p "$EXC_DIR"

    # conda環境有効化
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate excavator2_env

    cd "$EXC_DIR"

    # 1. ExperimentalFilePrepare.txt作成
    log_info "Excavator2設定ファイル作成中..."
    local PREP_FILE="$EXC_DIR/ExperimentalFilePrepare.txt"
    > "$PREP_FILE"

    for ctrl in "${CTRL_ARRAY[@]}"; do
        local ctrl_name=$(basename "$ctrl" .bam)
        ctrl_name=${ctrl_name%.bqsr}
        echo "$ctrl $EXC_DIR/$ctrl_name $ctrl_name" >> "$PREP_FILE"
    done
    echo "$PROBAND_BAM $EXC_DIR/$SAMPLE_NAME $SAMPLE_NAME" >> "$PREP_FILE"

    # 2. ExperimentalFileAnalysis.txt作成
    local ANALYSIS_FILE="$EXC_DIR/ExperimentalFileAnalysis.txt"
    > "$ANALYSIS_FILE"

    for ctrl in "${CTRL_ARRAY[@]}"; do
        local ctrl_name=$(basename "$ctrl" .bam)
        ctrl_name=${ctrl_name%.bqsr}
        echo "C $EXC_DIR/$ctrl_name $ctrl_name" >> "$ANALYSIS_FILE"
    done
    echo "T $EXC_DIR/$SAMPLE_NAME $SAMPLE_NAME" >> "$ANALYSIS_FILE"

    # 3. SourceTarget.txt作成
    local SOURCE_FILE="$EXC_DIR/SourceTarget.txt"
    echo "$EXCAVATOR2_TARGET_DIR $REFERENCE" > "$SOURCE_FILE"

    # 4. DataPrepare実行
    log_info "Excavator2 DataPrepare実行中..."
    perl "$EXCAVATOR2_DIR/EXCAVATORDataPrepare.pl" \
        "$PREP_FILE" \
        --processors "$THREADS" \
        --target Exome_w50K \
        --assembly hg38

    # 5. DataAnalysis実行
    log_info "Excavator2 DataAnalysis実行中..."
    perl "$EXCAVATOR2_DIR/EXCAVATORDataAnalysis.pl" \
        "$ANALYSIS_FILE" \
        --processors "$THREADS" \
        --target Exome_w50K \
        --assembly hg38 \
        --output "$EXC_DIR/Results" \
        --mode pooling

    log_info "Excavator2解析完了"
    conda deactivate
}

#===============================================================================
# 結果サマリー作成
#===============================================================================
create_summary() {
    log_info "=== 結果サマリー作成 ==="

    local SUMMARY_DIR="$OUTPUT_DIR/summary"
    local SUMMARY_FILE="$SUMMARY_DIR/${SAMPLE_NAME}_cnv_summary.txt"

    {
        echo "=============================================="
        echo "CNV解析サマリー: $SAMPLE_NAME"
        echo "解析日時: $(date)"
        echo "=============================================="
        echo ""

        # CNVkit結果
        if [[ "$RUN_CNVKIT" == true ]]; then
            echo "=== CNVkit結果 ==="
            local CNVKIT_CALL="$OUTPUT_DIR/cnvkit/${SAMPLE_NAME}.call.cns"
            if [[ -f "$CNVKIT_CALL" ]]; then
                local total_cnv=$(tail -n +2 "$CNVKIT_CALL" | wc -l)
                local del_count=$(awk -F'\t' 'NR>1 && $6<2 {count++} END {print count+0}' "$CNVKIT_CALL")
                local dup_count=$(awk -F'\t' 'NR>1 && $6>2 {count++} END {print count+0}' "$CNVKIT_CALL")
                echo "総CNV数: $total_cnv"
                echo "欠失(Deletion): $del_count"
                echo "重複(Duplication): $dup_count"
            fi
            echo ""
        fi

        # GATK CNV結果
        if [[ "$RUN_GATK" == true ]]; then
            echo "=== GATK CNV結果 ==="
            local GATK_CALL="$OUTPUT_DIR/gatk_cnv/segments/${SAMPLE_NAME}.called.seg"
            if [[ -f "$GATK_CALL" ]]; then
                local total_seg=$(tail -n +2 "$GATK_CALL" | wc -l)
                local del_count=$(awk -F'\t' 'NR>1 && $NF=="-" {count++} END {print count+0}' "$GATK_CALL")
                local dup_count=$(awk -F'\t' 'NR>1 && $NF=="+" {count++} END {print count+0}' "$GATK_CALL")
                echo "総セグメント数: $total_seg"
                echo "欠失(Deletion): $del_count"
                echo "重複(Duplication): $dup_count"
            fi
            echo ""
        fi

        # Excavator2結果
        if [[ "$RUN_EXCAVATOR2" == true ]]; then
            echo "=== Excavator2結果 ==="
            local EXC_RESULT="$OUTPUT_DIR/excavator2/Results"
            if [[ -d "$EXC_RESULT" ]]; then
                echo "結果ディレクトリ: $EXC_RESULT"
                ls -la "$EXC_RESULT" 2>/dev/null || echo "結果ファイルなし"
            fi
            echo ""
        fi

    } > "$SUMMARY_FILE"

    log_info "サマリーファイル: $SUMMARY_FILE"
}

#===============================================================================
# メイン処理
#===============================================================================
main() {
    if [[ "$RUN_CNVKIT" == true ]]; then
        run_cnvkit
    fi

    if [[ "$RUN_GATK" == true ]]; then
        run_gatk_cnv
    fi

    if [[ "$RUN_EXCAVATOR2" == true ]]; then
        run_excavator2
    fi

    create_summary

    log_info "=== CNV解析パイプライン完了 ==="
    log_info "結果ディレクトリ: $OUTPUT_DIR"
}

main
