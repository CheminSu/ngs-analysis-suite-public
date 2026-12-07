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

# Pythonスクリプトでイントロン変異を抽出
cat > "$WORK_DIR/extract_intron_variants.py" << 'PYTHON_EOF'
import sys
import subprocess

vcf_file = sys.argv[1]
genes_file = sys.argv[2]
output_dir = sys.argv[3]

# 遺伝子リストを読み込む
with open(genes_file, 'r') as f:
    genes = [line.strip() for line in f if line.strip()]

# VCFから全変異を取得
cmd = ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t%CSQ\n', vcf_file]
result = subprocess.run(cmd, capture_output=True, text=True, check=True)
lines = result.stdout.strip().split('\n')

# 各遺伝子についてイントロン変異を抽出
for gene in genes:
    intron_variants = []
    
    for line in lines:
        if not line or line.startswith('#'):
            continue
        fields = line.split('\t')
        if len(fields) < 6:
            continue
        
        chrom, pos, ref, alt = fields[0], fields[1], fields[2], fields[3]
        genotype = fields[4]
        csq = fields[5]
        
        # 患者が変異を持っているか確認
        if genotype not in ['0/1', '1/1', '0|1', '1|1']:
            continue
        
        # CSQエントリを分割（複数ある場合）
        csq_entries = csq.split(',') if ',' in csq else [csq]
        
        for entry in csq_entries:
            entry_parts = entry.split('|')
            # CSQ構造: Allele|Consequence|IMPACT|GENE|...
            if len(entry_parts) > 3 and entry_parts[3] == gene:
                consequence = entry_parts[1] if len(entry_parts) > 1 else ""
                if 'intron' in consequence.lower() or 'splice' in consequence.lower():
                    intron_variants.append((chrom, pos, ref, alt))
                    break
    
    # VCFファイルを作成
    if intron_variants:
        vcf_output = f"{output_dir}/{gene}_intron_variants.vcf"
        with open(vcf_output, 'w') as f:
            f.write("##fileformat=VCFv4.2\n")
            chroms = sorted(set([v[0] for v in intron_variants]))
            for chrom in chroms:
                f.write(f"##contig=<ID={chrom},length=1000000000>\n")
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            
            seen = set()
            for chrom, pos, ref, alt in intron_variants:
                key = f"{chrom}:{pos}:{ref}:{alt}"
                if key not in seen:
                    seen.add(key)
                    f.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n")
        
        print(f"{gene}\t{len(seen)}")
    else:
        print(f"{gene}\t0")
PYTHON_EOF

chmod +x "$WORK_DIR/extract_intron_variants.py"

# イントロン変異を抽出
python3 "$WORK_DIR/extract_intron_variants.py" "$VCF_INPUT" "$GENES_LIST" "$WORK_DIR" > "$WORK_DIR/gene_variant_counts.txt"

# 各遺伝子について処理
gene_count=0
processed_count=0
error_count=0

# イントロン変異を抽出した結果を読み込む
while IFS=$'\t' read -r gene variant_count; do
    [ -z "$gene" ] && continue
    
    gene_count=$((gene_count + 1))
    echo "" | tee -a "$LOG_FILE"
    echo "========================================" | tee -a "$LOG_FILE"
    echo "遺伝子 $gene_count: $gene" | tee -a "$LOG_FILE"
    echo "========================================" | tee -a "$LOG_FILE"
    
    intron_vcf="$WORK_DIR/${gene}_intron_variants.vcf"
    spliceai_vcf="$WORK_DIR/${gene}_spliceai_results.vcf"
    
    echo "抽出されたイントロン変異数: $variant_count" | tee -a "$LOG_FILE"
    
    if [ "$variant_count" -eq 0 ]; then
        echo "スキップ: イントロン変異が見つかりませんでした" | tee -a "$LOG_FILE"
        echo "" >> "$SUMMARY_FILE"
        echo "### $gene" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
        echo "- **抽出されたイントロン変異数**: 0" >> "$SUMMARY_FILE"
        echo "- **SpliceAI計算**: スキップ" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
        continue
    fi
    
    # SpliceAIオンザフライ計算を実行
    echo "SpliceAIオンザフライ計算を実行中..." | tee -a "$LOG_FILE"
    
    if timeout 600 "$SPLICEAI" \
        -I "$intron_vcf" \
        -O "$spliceai_vcf" \
        -R "$REFERENCE_FA" \
        -A grch38 \
        -D 500 > "$WORK_DIR/${gene}_spliceai.log" 2>&1; then
        
        processed_count=$((processed_count + 1))
        echo "✓ 成功" | tee -a "$LOG_FILE"
        
        # 高スコア変異をカウント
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
        echo "✗ エラー: SpliceAI計算に失敗" | tee -a "$LOG_FILE"
        echo "ログ: $WORK_DIR/${gene}_spliceai.log" | tee -a "$LOG_FILE"
        
        echo "" >> "$SUMMARY_FILE"
        echo "### $gene" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
        echo "- **抽出されたイントロン変異数**: $variant_count" >> "$SUMMARY_FILE"
        echo "- **SpliceAI計算完了**: ✗ エラー" >> "$SUMMARY_FILE"
        echo "" >> "$SUMMARY_FILE"
    fi
done < "$WORK_DIR/gene_variant_counts.txt"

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

