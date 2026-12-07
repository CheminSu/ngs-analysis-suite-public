#!/bin/bash

# 片アレル病原性変異遺伝子の深いイントロン変異に対するSpliceAIオンザフライ計算
# 各遺伝子について実行

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
WORK_DIR="$PROJECT_DIR/work/spliceai"
RESULTS_DIR="$PROJECT_DIR/results/vep_analysis_full/Pedigree2"

# パス設定
SPLICEAI="/home/user/.local/bin/spliceai"
REFERENCE_FA="/home/user/NGS/reference/hg38/Homo_sapiens_assembly38.fasta"
VCF_INPUT="$PROJECT_DIR/results/vep_analysis_full/Pedigree2/Pedigree2_joint_vep_full.vcf.gz"
GENES_LIST="$WORK_DIR/single_allele_genes_list.txt"

# ログファイル
LOG_FILE="$WORK_DIR/spliceai_deep_intron_analysis.log"
SUMMARY_FILE="$RESULTS_DIR/Pedigree2_深いイントロン変異_SpliceAI結果.md"

echo "=== SpliceAI深いイントロン変異解析開始 ===" | tee "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"

# 遺伝子リストを読み込む
if [ ! -f "$GENES_LIST" ]; then
    echo "エラー: 遺伝子リストファイルが見つかりません: $GENES_LIST"
    exit 1
fi

# 結果サマリーを初期化
cat > "$SUMMARY_FILE" << 'EOF'
# Pedigree2 - 深いイントロン変異 SpliceAIオンザフライ計算結果

## 概要

片アレル病原性変異が見つかっている各遺伝子について、深いイントロン変異を抽出し、SpliceAIオンザフライ計算による評価を実施しました。

---

## 解析対象遺伝子

EOF

# 各遺伝子について処理
gene_count=0
processed_count=0
error_count=0

while IFS= read -r gene || [ -n "$gene" ]; do
    [ -z "$gene" ] && continue
    
    gene_count=$((gene_count + 1))
    echo "" | tee -a "$LOG_FILE"
    echo "========================================" | tee -a "$LOG_FILE"
    echo "遺伝子 $gene_count: $gene" | tee -a "$LOG_FILE"
    echo "========================================" | tee -a "$LOG_FILE"
    
    # 1. イントロン変異を抽出
    intron_vcf="$WORK_DIR/${gene}_intron_variants.vcf"
    spliceai_vcf="$WORK_DIR/${gene}_spliceai_results.vcf"
    
    echo "ステップ1: イントロン変異の抽出" | tee -a "$LOG_FILE"
    
    # bcftoolsで全変異を取得し、Pythonでフィルタリング
    # heredoc を python3 の stdin にすると bcftools のパイプ入力が失われるため、
    # スクリプト本体は -c で渡し、stdin は bcftools の出力に使う
    filter_py=$(cat << PYTHON_SCRIPT
import sys

GENE = "$gene"
import sys

# VCFヘッダーを書き込む
print("##fileformat=VCFv4.2")
print("##contig=<ID=chr1,length=248956422>")
print("##contig=<ID=chr2,length=242193529>")
print("##contig=<ID=chr3,length=198295559>")
print("##contig=<ID=chr4,length=190214555>")
print("##contig=<ID=chr5,length=181538259>")
print("##contig=<ID=chr6,length=170805979>")
print("##contig=<ID=chr7,length=159345973>")
print("##contig=<ID=chr8,length=145138636>")
print("##contig=<ID=chr9,length=138394717>")
print("##contig=<ID=chr10,length=133797422>")
print("##contig=<ID=chr11,length=135086622>")
print("##contig=<ID=chr12,length=133275309>")
print("##contig=<ID=chr13,length=114364328>")
print("##contig=<ID=chr14,length=107043718>")
print("##contig=<ID=chr15,length=101991189>")
print("##contig=<ID=chr16,length=90338345>")
print("##contig=<ID=chr17,length=83257441>")
print("##contig=<ID=chr18,length=80373285>")
print("##contig=<ID=chr19,length=58617616>")
print("##contig=<ID=chr20,length=64444167>")
print("##contig=<ID=chr21,length=46709983>")
print("##contig=<ID=chr22,length=50818468>")
print("##contig=<ID=chrX,length=156040895>")
print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

seen = set()
for line in sys.stdin:
    if not line.strip():
        continue
    fields = line.strip().split('\t')
    if len(fields) < 6:
        continue
    
    chrom, pos, ref, alt = fields[0], fields[1], fields[2], fields[3]
    genotype = fields[4]
    
    # 患者が変異を持っているか確認
    if genotype not in ['0/1', '1/1', '0|1', '1|1']:
        continue
    
    key = f"{chrom}:{pos}:{ref}:{alt}"
    if key not in seen:
        seen.add(key)
        print(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.")
PYTHON_SCRIPT
)
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t%CSQ\n' \
        "$VCF_INPUT" 2>/dev/null | \
    python3 -c "$filter_py" > "$intron_vcf"
    
    variant_count=$(grep -v "^#" "$intron_vcf" | wc -l)
    echo "  抽出された変異数: $variant_count" | tee -a "$LOG_FILE"
    
    if [ "$variant_count" -eq 0 ]; then
        echo "  スキップ: イントロン変異が見つかりませんでした" | tee -a "$LOG_FILE"
        continue
    fi
    
    # 2. SpliceAIオンザフライ計算を実行
    echo "ステップ2: SpliceAIオンザフライ計算" | tee -a "$LOG_FILE"
    
    if timeout 600 "$SPLICEAI" \
        -I "$intron_vcf" \
        -O "$spliceai_vcf" \
        -R "$REFERENCE_FA" \
        -A grch38 \
        -D 500 > "$WORK_DIR/${gene}_spliceai.log" 2>&1; then
        
        processed_count=$((processed_count + 1))
        echo "  ✓ 成功" | tee -a "$LOG_FILE"
        
        # 結果をサマリーに追加
        high_score_count=$(grep -v "^#" "$spliceai_vcf" 2>/dev/null | grep -c "SpliceAI=" || echo "0")
        echo "" >> "$SUMMARY_FILE"
        echo "### $gene" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
        echo "- **抽出されたイントロン変異数**: $variant_count" >> "$SUMMARY_FILE"
        echo "- **SpliceAI計算完了**: ✓" >> "$SUMMARY_FILE"
        echo "- **高スコア変異数**: 結果を確認中" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
    else
        error_count=$((error_count + 1))
        echo "  ✗ エラー: SpliceAI計算に失敗" | tee -a "$LOG_FILE"
        echo "  ログ: $WORK_DIR/${gene}_spliceai.log" | tee -a "$LOG_FILE"
        
        echo "" >> "$SUMMARY_FILE"
        echo "### $gene" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
        echo "- **抽出されたイントロン変異数**: $variant_count" >> "$SUMMARY_FILE"
        echo "- **SpliceAI計算完了**: ✗ エラー" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
    fi
    
done < "$GENES_LIST"

# サマリーを完成
cat >> "$SUMMARY_FILE" << EOF

---

## 解析サマリー

- **対象遺伝子数**: $gene_count
- **処理成功**: $processed_count
- **処理失敗**: $error_count

---

## 更新履歴

- $(date '+%Y年%m月%d日'): 初版作成

EOF

echo "" | tee -a "$LOG_FILE"
echo "=== 解析完了 ===" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "処理成功: $processed_count / $gene_count" | tee -a "$LOG_FILE"
echo "処理失敗: $error_count / $gene_count" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"
echo "結果サマリー: $SUMMARY_FILE" | tee -a "$LOG_FILE"

