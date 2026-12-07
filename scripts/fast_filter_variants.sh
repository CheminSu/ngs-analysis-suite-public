#!/bin/bash
#===============================================================================
# Fast Variant Filtering Script
#===============================================================================
# bcftools + grep による高速フィルタリング
# Python処理の10-100倍高速
#
# Usage:
#   fast_filter_variants.sh <input.vcf.gz> <output_dir> [options]
#
# Options:
#   --clinvar-plp    : ClinVar P/LP variants
#   --high-impact    : HIGH impact variants (LOF)
#   --rare           : Rare variants (AF < 1%)
#   --spliceai       : SpliceAI delta > 0.5
#   --all            : All filters (default)
#   --threads N      : Number of threads (default: 4)
#   --excel          : Generate Excel files
#
# 作成日: 2026-01-11
#===============================================================================

set -e

#===============================================================================
#                           設定
#===============================================================================

INPUT_VCF=""
OUTPUT_DIR=""
THREADS=${THREADS:-4}
BGZIP_THREADS=${BGZIP_THREADS:-4}

# フィルターフラグ
FILTER_CLINVAR_PLP=false
FILTER_HIGH_IMPACT=false
FILTER_RARE=false
FILTER_SPLICEAI=false
FILTER_ALL=true
GENERATE_EXCEL=false

# 閾値
RARE_AF_THRESHOLD=0.01
SPLICEAI_THRESHOLD=0.5
MIN_DP=10
MIN_GQ=20

#===============================================================================
#                           引数パース
#===============================================================================

usage() {
    cat << EOF
Usage: $0 <input.vcf.gz> <output_dir> [options]

Options:
  --clinvar-plp    Extract ClinVar Pathogenic/Likely Pathogenic
  --high-impact    Extract HIGH impact (Loss of Function)
  --rare           Extract rare variants (gnomAD AF < 1%)
  --spliceai       Extract SpliceAI delta > 0.5
  --all            Run all filters (default)
  --threads N      Number of threads (default: 4)
  --excel          Generate Excel files after filtering

Examples:
  $0 input.vcf.gz results/ --clinvar-plp --excel
  $0 input.vcf.gz results/ --all --threads 8

EOF
    exit 1
}

# 引数が足りない場合
[[ $# -lt 2 ]] && usage

INPUT_VCF="$1"
OUTPUT_DIR="$2"
shift 2

# オプション解析
while [[ $# -gt 0 ]]; do
    case $1 in
        --clinvar-plp) FILTER_CLINVAR_PLP=true; FILTER_ALL=false ;;
        --high-impact) FILTER_HIGH_IMPACT=true; FILTER_ALL=false ;;
        --rare) FILTER_RARE=true; FILTER_ALL=false ;;
        --spliceai) FILTER_SPLICEAI=true; FILTER_ALL=false ;;
        --all) FILTER_ALL=true ;;
        --threads) THREADS="$2"; BGZIP_THREADS="$2"; shift ;;
        --excel) GENERATE_EXCEL=true ;;
        -h|--help) usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
    shift
done

# 全フィルター有効化
if $FILTER_ALL; then
    FILTER_CLINVAR_PLP=true
    FILTER_HIGH_IMPACT=true
    FILTER_RARE=true
    FILTER_SPLICEAI=true
fi

#===============================================================================
#                           入力チェック
#===============================================================================

if [[ ! -f "$INPUT_VCF" ]]; then
    echo "Error: Input VCF not found: $INPUT_VCF"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"/{clinvar,high_impact,rare,spliceai,excel}

echo "==============================================================================="
echo " Fast Variant Filtering"
echo "==============================================================================="
echo " Input:   $INPUT_VCF"
echo " Output:  $OUTPUT_DIR"
echo " Threads: $THREADS"
echo ""
echo " Filters:"
echo "   ClinVar P/LP:  $FILTER_CLINVAR_PLP"
echo "   HIGH Impact:   $FILTER_HIGH_IMPACT"
echo "   Rare (AF<1%):  $FILTER_RARE"
echo "   SpliceAI:      $FILTER_SPLICEAI"
echo "   Excel Output:  $GENERATE_EXCEL"
echo "==============================================================================="

SAMPLE_NAME=$(basename "$INPUT_VCF" | sed 's/_vep.*//; s/\.vcf.*//; s/_trio.*//; s/_filtered.*//')

#===============================================================================
#                    Filter 1: ClinVar Pathogenic/Likely Pathogenic
#===============================================================================

filter_clinvar_plp() {
    echo ""
    echo "[Filter 1] ClinVar Pathogenic/Likely Pathogenic..."
    local start=$(date +%s)

    local OUTPUT="$OUTPUT_DIR/clinvar/${SAMPLE_NAME}_clinvar_PLP.vcf.gz"

    # bcftools + grep で高速フィルタリング
    # pathogenic/likely_pathogenic を含み、conflicting を除外
    bcftools view -h "$INPUT_VCF" > "$OUTPUT_DIR/clinvar/header.txt"

    {
        cat "$OUTPUT_DIR/clinvar/header.txt"
        bcftools view -H "$INPUT_VCF" 2>/dev/null \
            | grep -iE "pathogenic|likely_pathogenic" \
            | grep -viE "conflicting|benign"
    } | bgzip -@ $BGZIP_THREADS -c > "$OUTPUT"

    tabix -f -p vcf "$OUTPUT" 2>/dev/null || true
    rm -f "$OUTPUT_DIR/clinvar/header.txt"

    local count=$(bcftools view -H "$OUTPUT" 2>/dev/null | wc -l)
    local elapsed=$(($(date +%s) - start))
    echo "   Found: $count variants (${elapsed}s)"

    # Excel生成
    if $GENERATE_EXCEL && [[ $count -gt 0 ]]; then
        vcf_to_tsv_fast "$OUTPUT" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_clinvar_PLP.tsv"
        tsv_to_excel "$OUTPUT_DIR/excel/${SAMPLE_NAME}_clinvar_PLP.tsv" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_clinvar_PLP.xlsx"
    fi
}

#===============================================================================
#                    Filter 2: HIGH Impact (Loss of Function)
#===============================================================================

filter_high_impact() {
    echo ""
    echo "[Filter 2] HIGH Impact variants (LOF)..."
    local start=$(date +%s)

    local OUTPUT="$OUTPUT_DIR/high_impact/${SAMPLE_NAME}_HIGH_impact.vcf.gz"

    # HIGH impact: frameshift, stop_gained, splice_acceptor, splice_donor, start_lost
    {
        bcftools view -h "$INPUT_VCF"
        bcftools view -H "$INPUT_VCF" 2>/dev/null \
            | grep -E "frameshift|stop_gained|stop_lost|start_lost|splice_acceptor|splice_donor"
    } | bgzip -@ $BGZIP_THREADS -c > "$OUTPUT"

    tabix -f -p vcf "$OUTPUT" 2>/dev/null || true

    local count=$(bcftools view -H "$OUTPUT" 2>/dev/null | wc -l)
    local elapsed=$(($(date +%s) - start))
    echo "   Found: $count variants (${elapsed}s)"

    if $GENERATE_EXCEL && [[ $count -gt 0 ]]; then
        vcf_to_tsv_fast "$OUTPUT" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_HIGH_impact.tsv"
        tsv_to_excel "$OUTPUT_DIR/excel/${SAMPLE_NAME}_HIGH_impact.tsv" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_HIGH_impact.xlsx"
    fi
}

#===============================================================================
#                    Filter 3: Rare Variants (gnomAD AF < 1%)
#===============================================================================

filter_rare() {
    echo ""
    echo "[Filter 3] Rare variants (gnomAD AF < 1%)..."
    local start=$(date +%s)

    local OUTPUT="$OUTPUT_DIR/rare/${SAMPLE_NAME}_rare_variants.vcf.gz"

    # gnomAD AFが1%未満、または欠損（新規変異）
    # CSQ内のgnomAD_AF, gnomADe_AF, gnomADg_AF をチェック
    bcftools view "$INPUT_VCF" 2>/dev/null \
        | bcftools filter -i 'INFO/gnomAD_AF < 0.01 || INFO/gnomAD_AF = "."' 2>/dev/null \
        | bgzip -@ $BGZIP_THREADS -c > "$OUTPUT" 2>/dev/null || {
            # INFO/gnomAD_AF がない場合はCSQ内をgrepで検索
            {
                bcftools view -h "$INPUT_VCF"
                bcftools view -H "$INPUT_VCF" 2>/dev/null \
                    | awk -F'\t' '
                        BEGIN { OFS="\t" }
                        {
                            # gnomAD AFフィールドを探す
                            match($8, /gnomAD[eg]?_AF=([0-9.e-]+)/, arr)
                            if (arr[1] == "" || arr[1]+0 < 0.01) {
                                print
                            }
                        }
                    '
            } | bgzip -@ $BGZIP_THREADS -c > "$OUTPUT"
        }

    tabix -f -p vcf "$OUTPUT" 2>/dev/null || true

    local count=$(bcftools view -H "$OUTPUT" 2>/dev/null | wc -l)
    local elapsed=$(($(date +%s) - start))
    echo "   Found: $count variants (${elapsed}s)"

    if $GENERATE_EXCEL && [[ $count -gt 0 ]]; then
        vcf_to_tsv_fast "$OUTPUT" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_rare_variants.tsv"
        tsv_to_excel "$OUTPUT_DIR/excel/${SAMPLE_NAME}_rare_variants.tsv" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_rare_variants.xlsx"
    fi
}

#===============================================================================
#                    Filter 4: SpliceAI High Impact
#===============================================================================

filter_spliceai() {
    echo ""
    echo "[Filter 4] SpliceAI delta > 0.5..."
    local start=$(date +%s)

    local OUTPUT="$OUTPUT_DIR/spliceai/${SAMPLE_NAME}_spliceai_high.vcf.gz"

    # SpliceAI delta scores > 0.5
    {
        bcftools view -h "$INPUT_VCF"
        bcftools view -H "$INPUT_VCF" 2>/dev/null \
            | awk -F'\t' '
                {
                    # SpliceAI delta scores: DS_AG, DS_AL, DS_DG, DS_DL
                    if (match($8, /SpliceAI[^|]*\|[^|]*\|[^|]*\|([0-9.]+)\|([0-9.]+)\|([0-9.]+)\|([0-9.]+)/, arr)) {
                        max_delta = arr[1]
                        for (i = 2; i <= 4; i++) {
                            if (arr[i]+0 > max_delta+0) max_delta = arr[i]
                        }
                        if (max_delta+0 >= 0.5) print
                    } else if ($8 ~ /SpliceAI.*[0-9]\.[5-9]/ || $8 ~ /SpliceAI.*1\.0/) {
                        # 簡易マッチ
                        print
                    }
                }
            '
    } | bgzip -@ $BGZIP_THREADS -c > "$OUTPUT"

    tabix -f -p vcf "$OUTPUT" 2>/dev/null || true

    local count=$(bcftools view -H "$OUTPUT" 2>/dev/null | wc -l)
    local elapsed=$(($(date +%s) - start))
    echo "   Found: $count variants (${elapsed}s)"

    if $GENERATE_EXCEL && [[ $count -gt 0 ]]; then
        vcf_to_tsv_fast "$OUTPUT" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_spliceai_high.tsv"
        tsv_to_excel "$OUTPUT_DIR/excel/${SAMPLE_NAME}_spliceai_high.tsv" "$OUTPUT_DIR/excel/${SAMPLE_NAME}_spliceai_high.xlsx"
    fi
}

#===============================================================================
#                    VCF to TSV (高速版)
#===============================================================================

vcf_to_tsv_fast() {
    local VCF="$1"
    local TSV="$2"

    echo "   Converting to TSV: $(basename "$TSV")"

    # ヘッダー
    echo -e "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tGene\tConsequence\tHGVSc\tHGVSp\tgnomAD_AF\tClinVar\tCADD\tREVEL\tSpliceAI" > "$TSV"

    # CSQフィールドの位置を取得
    local CSQ_HEADER=$(bcftools view -h "$VCF" | grep "##INFO=<ID=CSQ" | head -1)
    local CSQ_FORMAT=$(echo "$CSQ_HEADER" | sed 's/.*Format: //' | sed 's/".*//')

    # フィールドインデックスを計算
    bcftools view -H "$VCF" 2>/dev/null | head -1000 | \
    awk -F'\t' -v csq_format="$CSQ_FORMAT" '
        BEGIN {
            OFS = "\t"
            # CSQフィールド名からインデックスを作成
            n = split(csq_format, fields, "|")
            for (i = 1; i <= n; i++) {
                field_idx[fields[i]] = i
            }
        }
        {
            chrom = $1
            pos = $2
            id = $3
            ref = $4
            alt = $5
            qual = $6
            filter = $7
            info = $8

            # CSQ抽出
            gene = "."
            consequence = "."
            hgvsc = "."
            hgvsp = "."
            gnomad_af = "."
            clinvar = "."
            cadd = "."
            revel = "."
            spliceai = "."

            if (match(info, /CSQ=([^;]+)/, csq_arr)) {
                csq = csq_arr[1]
                # 最初のトランスクリプトのみ
                split(csq, transcripts, ",")
                split(transcripts[1], f, "|")

                if (field_idx["SYMBOL"]) gene = f[field_idx["SYMBOL"]]
                if (field_idx["Consequence"]) consequence = f[field_idx["Consequence"]]
                if (field_idx["HGVSc"]) hgvsc = f[field_idx["HGVSc"]]
                if (field_idx["HGVSp"]) hgvsp = f[field_idx["HGVSp"]]
                if (field_idx["gnomADe_AF"]) gnomad_af = f[field_idx["gnomADe_AF"]]
                if (field_idx["CLIN_SIG"]) clinvar = f[field_idx["CLIN_SIG"]]
                if (field_idx["CADD_PHRED"]) cadd = f[field_idx["CADD_PHRED"]]
                if (field_idx["REVEL"]) revel = f[field_idx["REVEL"]]
                if (field_idx["SpliceAI_pred_DS_AG"]) {
                    spliceai = f[field_idx["SpliceAI_pred_DS_AG"]] "|" \
                               f[field_idx["SpliceAI_pred_DS_AL"]] "|" \
                               f[field_idx["SpliceAI_pred_DS_DG"]] "|" \
                               f[field_idx["SpliceAI_pred_DS_DL"]]
                }
            }

            print chrom, pos, id, ref, alt, qual, filter, gene, consequence, hgvsc, hgvsp, gnomad_af, clinvar, cadd, revel, spliceai
        }
    ' >> "$TSV"
}

#===============================================================================
#                    TSV to Excel
#===============================================================================

tsv_to_excel() {
    local TSV="$1"
    local XLSX="$2"

    echo "   Converting to Excel: $(basename "$XLSX")"

    python3 << EOF
import sys
try:
    import pandas as pd
    df = pd.read_csv("$TSV", sep='\t', low_memory=False)
    df.to_excel("$XLSX", index=False, engine='openpyxl')
    print(f"   Excel saved: {len(df)} rows")
except ImportError:
    print("   Warning: pandas/openpyxl not available, skipping Excel")
except Exception as e:
    print(f"   Warning: Excel generation failed: {e}")
EOF
}

#===============================================================================
#                           メイン実行
#===============================================================================

TOTAL_START=$(date +%s)

$FILTER_CLINVAR_PLP && filter_clinvar_plp
$FILTER_HIGH_IMPACT && filter_high_impact
$FILTER_RARE && filter_rare
$FILTER_SPLICEAI && filter_spliceai

TOTAL_ELAPSED=$(($(date +%s) - TOTAL_START))

echo ""
echo "==============================================================================="
echo " Filtering Complete!"
echo "==============================================================================="
echo " Total time: ${TOTAL_ELAPSED}s"
echo ""
echo " Output files:"
ls -la "$OUTPUT_DIR"/*/*.vcf.gz 2>/dev/null | awk '{print "   " $NF ": " $5 " bytes"}'
echo ""
if $GENERATE_EXCEL; then
    echo " Excel files:"
    ls -la "$OUTPUT_DIR"/excel/*.xlsx 2>/dev/null | awk '{print "   " $NF}'
fi
echo "==============================================================================="
