#!/bin/bash
#===============================================================================
# CNV結果をVCF形式に変換し、VEPでアノテーションするスクリプト
#
# 使用方法:
#   ./cnv_to_vcf_vep.sh -i <input_dir> -o <output_dir> -n <sample_name> -r <reference>
#
# 機能:
#   - CNVkit結果をVCF形式に変換
#   - GATK CNV結果をVCF形式に変換
#   - Excavator2結果をVCF形式に変換
#   - 全CNVをマージしてVEPでアノテーション
#   - 病原性CNVの評価レポート生成
#===============================================================================

set -e
set -o pipefail

# デフォルト設定
REFERENCE="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
VEP_CACHE="$HOME/.vep"
VEP_PLUGINS="$HOME/.vep/Plugins"

# 色付き出力
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m'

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
    -i, --input         CNV解析結果のディレクトリ（run_cnv_analysis.shの出力）
    -o, --output        出力ディレクトリ
    -n, --name          サンプル名

オプション:
    -r, --reference     リファレンスFASTAファイル（デフォルト: hg38）
    --vep-cache         VEPキャッシュディレクトリ
    -h, --help          このヘルプを表示

例:
    $0 -i /path/to/cnv_results \\
       -o /path/to/output \\
       -n SampleName

EOF
    exit 1
}

# 引数パース
INPUT_DIR=""
OUTPUT_DIR=""
SAMPLE_NAME=""

while [[ $# -gt 0 ]]; do
    case $1 in
        -i|--input)
            INPUT_DIR="$2"
            shift 2
            ;;
        -o|--output)
            OUTPUT_DIR="$2"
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
        --vep-cache)
            VEP_CACHE="$2"
            shift 2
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

if [[ -z "$INPUT_DIR" || -z "$OUTPUT_DIR" || -z "$SAMPLE_NAME" ]]; then
    log_error "必須オプションが指定されていません"
    usage
fi

mkdir -p "$OUTPUT_DIR"/{vcf,vep,reports}

#===============================================================================
# GATK CNV結果をVCF形式に変換
#===============================================================================
convert_gatk_to_vcf() {
    log_info "GATK CNV結果をVCF形式に変換中..."

    local GATK_CALL="$INPUT_DIR/gatk_cnv/segments/${SAMPLE_NAME}.called.seg"
    local OUTPUT_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.gatk_cnv.vcf"

    if [[ ! -f "$GATK_CALL" ]]; then
        log_warn "GATK CNV結果が見つかりません: $GATK_CALL"
        return
    fi

    # VCFヘッダー作成
    cat > "$OUTPUT_VCF" << 'VCFHEADER'
##fileformat=VCFv4.2
##source=GATK_CNV
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">
##INFO=<ID=LOG2_COPY_RATIO,Number=1,Type=Float,Description="Log2 copy ratio">
##INFO=<ID=NUM_POINTS,Number=1,Type=Integer,Description="Number of points in segment">
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">
VCFHEADER

    echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t${SAMPLE_NAME}" >> "$OUTPUT_VCF"

    # データ変換（非中性セグメントのみ）
    awk -F'\t' 'NR>1 && $NF != "0" {
        chrom=$1
        start=$2
        end=$3
        log2cr=$5
        npoints=$4
        call=$NF
        svlen=end-start

        if (call == "-") {
            svtype="DEL"
            alt="<DEL>"
            cn=1
        } else if (call == "+") {
            svtype="DUP"
            alt="<DUP>"
            cn=3
        } else {
            next
        }

        id="GATK_" NR
        info="SVTYPE=" svtype ";END=" end ";SVLEN=" svlen ";LOG2_COPY_RATIO=" log2cr ";NUM_POINTS=" npoints

        print chrom "\t" start "\t" id "\tN\t" alt "\t.\tPASS\t" info "\tGT:CN\t./1:" cn
    }' "$GATK_CALL" >> "$OUTPUT_VCF"

    log_info "GATK CNV VCF作成完了: $OUTPUT_VCF"
}

#===============================================================================
# CNVkit結果をVCF形式に変換
#===============================================================================
convert_cnvkit_to_vcf() {
    log_info "CNVkit結果をVCF形式に変換中..."

    local CNVKIT_CALL="$INPUT_DIR/cnvkit/${SAMPLE_NAME}.call.cns"
    local OUTPUT_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.cnvkit.vcf"

    # cnvkit export vcfが既に実行されていれば使用
    local EXISTING_VCF="$INPUT_DIR/cnvkit/${SAMPLE_NAME}.cnvkit.vcf"
    if [[ -f "$EXISTING_VCF" ]]; then
        cp "$EXISTING_VCF" "$OUTPUT_VCF"
        log_info "既存のCNVkit VCFをコピー: $OUTPUT_VCF"
        return
    fi

    if [[ ! -f "$CNVKIT_CALL" ]]; then
        log_warn "CNVkit結果が見つかりません: $CNVKIT_CALL"
        return
    fi

    # conda環境でcnvkit export vcf実行
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate CNVkit_env

    cnvkit.py export vcf "$CNVKIT_CALL" -o "$OUTPUT_VCF"

    conda deactivate
    log_info "CNVkit VCF作成完了: $OUTPUT_VCF"
}

#===============================================================================
# Excavator2結果をVCF形式に変換
#===============================================================================
convert_excavator2_to_vcf() {
    log_info "Excavator2結果をVCF形式に変換中..."

    local EXC_RESULT_DIR="$INPUT_DIR/excavator2/Results"
    local OUTPUT_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.excavator2.vcf"

    # Excavator2結果ファイルを探す
    local EXC_FILE=$(find "$EXC_RESULT_DIR" -name "*.txt" -o -name "*.bed" 2>/dev/null | head -1)

    if [[ -z "$EXC_FILE" ]]; then
        log_warn "Excavator2結果が見つかりません: $EXC_RESULT_DIR"
        return
    fi

    # VCFヘッダー作成
    cat > "$OUTPUT_VCF" << 'VCFHEADER'
##fileformat=VCFv4.2
##source=Excavator2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">
VCFHEADER

    echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t${SAMPLE_NAME}" >> "$OUTPUT_VCF"

    # Excavator2形式は様々なのでフォーマットに応じて変換
    # 一般的な形式: chr start end copy_number
    awk -F'\t' 'NR>1 {
        chrom=$1
        start=$2
        end=$3
        cn=$4
        svlen=end-start

        if (cn < 2) {
            svtype="DEL"
            alt="<DEL>"
        } else if (cn > 2) {
            svtype="DUP"
            alt="<DUP>"
        } else {
            next
        }

        id="EXC_" NR
        info="SVTYPE=" svtype ";END=" end ";SVLEN=" svlen

        print chrom "\t" start "\t" id "\tN\t" alt "\t.\tPASS\t" info "\tGT:CN\t./1:" cn
    }' "$EXC_FILE" >> "$OUTPUT_VCF" 2>/dev/null || true

    log_info "Excavator2 VCF作成完了: $OUTPUT_VCF"
}

#===============================================================================
# VCFをマージ
#===============================================================================
merge_vcfs() {
    log_info "全CNV VCFをマージ中..."

    local MERGED_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.merged_cnv.vcf"
    local VCF_LIST=""

    for vcf in "$OUTPUT_DIR/vcf/${SAMPLE_NAME}".*.vcf; do
        if [[ -f "$vcf" && "$vcf" != *"merged"* ]]; then
            # VCFをソートしてbgzip
            local sorted_vcf="${vcf%.vcf}.sorted.vcf.gz"
            grep "^#" "$vcf" > "${vcf%.vcf}.sorted.vcf"
            grep -v "^#" "$vcf" | sort -k1,1V -k2,2n >> "${vcf%.vcf}.sorted.vcf"
            bgzip -c "${vcf%.vcf}.sorted.vcf" > "$sorted_vcf"
            tabix -p vcf "$sorted_vcf"
            VCF_LIST="$VCF_LIST $sorted_vcf"
        fi
    done

    if [[ -n "$VCF_LIST" ]]; then
        # bcftools mergeでマージ
        bcftools merge $VCF_LIST -o "$MERGED_VCF.gz" -Oz --force-samples 2>/dev/null || \
        bcftools concat $VCF_LIST -o "$MERGED_VCF.gz" -Oz -a 2>/dev/null || \
        cat $VCF_LIST | zcat | grep -v "^#" | sort -k1,1V -k2,2n > "${MERGED_VCF%.vcf}.tmp"

        tabix -p vcf "$MERGED_VCF.gz" 2>/dev/null || true
        log_info "マージ完了: $MERGED_VCF.gz"
    else
        log_warn "マージするVCFファイルがありません"
    fi
}

#===============================================================================
# VEPアノテーション
#===============================================================================
run_vep_annotation() {
    log_info "VEPアノテーション実行中..."

    local INPUT_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.merged_cnv.vcf.gz"
    local OUTPUT_VCF="$OUTPUT_DIR/vep/${SAMPLE_NAME}.cnv_vep.vcf"

    if [[ ! -f "$INPUT_VCF" ]]; then
        # 個別のVCFファイルを使用
        INPUT_VCF=$(ls "$OUTPUT_DIR/vcf/${SAMPLE_NAME}".*.vcf 2>/dev/null | head -1)
    fi

    if [[ -z "$INPUT_VCF" || ! -f "$INPUT_VCF" ]]; then
        log_warn "VEP入力VCFがありません"
        return
    fi

    vep \
        --input_file "$INPUT_VCF" \
        --output_file "$OUTPUT_VCF" \
        --format vcf \
        --vcf \
        --force_overwrite \
        --cache \
        --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --fasta "$REFERENCE" \
        --offline \
        --everything \
        --fork 4 \
        --buffer_size 500 \
        --pick \
        --no_stats 2>/dev/null || {
            log_warn "VEP実行エラー。簡易モードで再試行..."
            vep \
                --input_file "$INPUT_VCF" \
                --output_file "$OUTPUT_VCF" \
                --format vcf \
                --vcf \
                --force_overwrite \
                --cache \
                --dir_cache "$VEP_CACHE" \
                --assembly GRCh38 \
                --offline \
                --pick 2>/dev/null || log_error "VEP実行失敗"
        }

    log_info "VEPアノテーション完了: $OUTPUT_VCF"
}

#===============================================================================
# 病原性CNV評価レポート生成
#===============================================================================
generate_pathogenicity_report() {
    log_info "病原性CNV評価レポート生成中..."

    local REPORT_FILE="$OUTPUT_DIR/reports/${SAMPLE_NAME}_pathogenic_cnv_report.txt"
    local VEP_VCF="$OUTPUT_DIR/vep/${SAMPLE_NAME}.cnv_vep.vcf"

    {
        echo "=============================================="
        echo "病原性CNV評価レポート"
        echo "サンプル: $SAMPLE_NAME"
        echo "生成日時: $(date)"
        echo "=============================================="
        echo ""

        echo "=== 解析手法別CNV検出数 ==="
        echo ""

        # CNVkitの結果
        local CNVKIT_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.cnvkit.vcf"
        if [[ -f "$CNVKIT_VCF" ]]; then
            local cnvkit_del=$(grep -v "^#" "$CNVKIT_VCF" 2>/dev/null | grep -c "DEL" || echo 0)
            local cnvkit_dup=$(grep -v "^#" "$CNVKIT_VCF" 2>/dev/null | grep -c "DUP" || echo 0)
            echo "CNVkit: 欠失=$cnvkit_del, 重複=$cnvkit_dup"
        fi

        # GATK CNVの結果
        local GATK_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.gatk_cnv.vcf"
        if [[ -f "$GATK_VCF" ]]; then
            local gatk_del=$(grep -v "^#" "$GATK_VCF" 2>/dev/null | grep -c "DEL" || echo 0)
            local gatk_dup=$(grep -v "^#" "$GATK_VCF" 2>/dev/null | grep -c "DUP" || echo 0)
            echo "GATK CNV: 欠失=$gatk_del, 重複=$gatk_dup"
        fi

        # Excavator2の結果
        local EXC_VCF="$OUTPUT_DIR/vcf/${SAMPLE_NAME}.excavator2.vcf"
        if [[ -f "$EXC_VCF" ]]; then
            local exc_del=$(grep -v "^#" "$EXC_VCF" 2>/dev/null | grep -c "DEL" || echo 0)
            local exc_dup=$(grep -v "^#" "$EXC_VCF" 2>/dev/null | grep -c "DUP" || echo 0)
            echo "Excavator2: 欠失=$exc_del, 重複=$exc_dup"
        fi

        echo ""
        echo "=== 病原性候補CNV (サイズ > 10kb) ==="
        echo ""

        # 大きなCNV（>10kb）を抽出
        for vcf in "$OUTPUT_DIR/vcf/${SAMPLE_NAME}".*.vcf; do
            if [[ -f "$vcf" && "$vcf" != *"merged"* && "$vcf" != *"sorted"* ]]; then
                local tool=$(basename "$vcf" | sed "s/${SAMPLE_NAME}\.//" | sed 's/\.vcf//')
                echo "--- $tool ---"
                grep -v "^#" "$vcf" 2>/dev/null | awk -F'\t' '{
                    split($8, info, ";")
                    for (i in info) {
                        if (info[i] ~ /^SVLEN=/) {
                            svlen = substr(info[i], 7)
                            if (svlen < 0) svlen = -svlen
                            if (svlen > 10000) {
                                print $1 ":" $2 "-" $3 "\t" $5 "\tサイズ:" svlen "bp"
                            }
                        }
                        if (info[i] ~ /^END=/) {
                            endpos = substr(info[i], 5)
                        }
                    }
                }' | head -20
                echo ""
            fi
        done

        echo "=== VEPアノテーション結果（遺伝子影響） ==="
        echo ""

        if [[ -f "$VEP_VCF" ]]; then
            grep -v "^#" "$VEP_VCF" 2>/dev/null | head -50 | awk -F'\t' '{
                # CSQフィールドから遺伝子情報を抽出
                if ($8 ~ /CSQ=/) {
                    split($8, info, ";")
                    for (i in info) {
                        if (info[i] ~ /^CSQ=/) {
                            csq = substr(info[i], 5)
                            split(csq, fields, "|")
                            gene = fields[4]
                            consequence = fields[2]
                            if (gene != "" && gene != "-") {
                                print $1 ":" $2 "\t" gene "\t" consequence
                            }
                        }
                    }
                }
            }' | sort -u
        else
            echo "VEPアノテーション結果がありません"
        fi

        echo ""
        echo "=== 臨床的に重要な遺伝子領域のCNV ==="
        echo ""

        # 臨床的に重要な遺伝子リスト（例）
        local CLINICAL_GENES="BRCA1 BRCA2 TP53 MLH1 MSH2 MSH6 PMS2 APC CDH1 PTEN STK11 CDKN2A RB1 VHL MEN1 RET NF1 NF2 TSC1 TSC2 BMPR1A SMAD4"

        for gene in $CLINICAL_GENES; do
            local hit=$(grep -l "$gene" "$OUTPUT_DIR/vep/${SAMPLE_NAME}".*.vcf 2>/dev/null | wc -l)
            if [[ $hit -gt 0 ]]; then
                echo "警告: $gene 遺伝子領域にCNVが検出されました"
            fi
        done

        echo ""
        echo "=============================================="
        echo "注意事項:"
        echo "- 本レポートは参考情報であり、臨床診断には使用しないでください"
        echo "- 病原性の最終判断には専門家による評価が必要です"
        echo "- ClinVar、gnomAD SVなどのデータベースとの照合を推奨します"
        echo "=============================================="

    } > "$REPORT_FILE"

    log_info "病原性レポート作成完了: $REPORT_FILE"
}

#===============================================================================
# メイン処理
#===============================================================================
main() {
    log_info "=== CNV VCF変換・VEPアノテーション開始 ==="

    convert_gatk_to_vcf
    convert_cnvkit_to_vcf
    convert_excavator2_to_vcf
    merge_vcfs
    run_vep_annotation
    generate_pathogenicity_report

    log_info "=== 処理完了 ==="
    log_info "出力ディレクトリ: $OUTPUT_DIR"
}

main
