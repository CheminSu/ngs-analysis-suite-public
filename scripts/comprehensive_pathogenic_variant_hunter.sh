#!/bin/bash
#==============================================================================
# Pedigree2 病的バリアント徹底探索スクリプト
# 目的: Probandに存在する明確な病的変異を100%同定する
#==============================================================================

set -euo pipefail

WORKDIR="/home/user/NGS"
RESULTS_DIR="${WORKDIR}/results"
PEDIGREE="Pedigree2"
VEP_TSV="${RESULTS_DIR}/vep_parsed_fixed/${PEDIGREE}/${PEDIGREE}_all_variants.tsv"
OUTPUT_DIR="${RESULTS_DIR}/pathogenic_variant_hunt/${PEDIGREE}"

mkdir -p "${OUTPUT_DIR}"

echo "============================================================================="
echo "Pedigree2 病的バリアント徹底探索開始"
echo "============================================================================="

#------------------------------------------------------------------------------
# 検索戦略1: ClinVar病的変異の完全抽出
#------------------------------------------------------------------------------
echo ""
echo "[戦略1] ClinVar病的/Likely pathogenic変異の抽出..."

awk -F'\t' '
BEGIN {OFS="\t"; print "Priority", "CHROM", "POS", "Gene", "HGVSp", "Child_GT", "Child_VAF", "Inheritance", "ClinVar", "gnomAD_AF", "Impact"}
NR>1 && $8 ~ /^[0-9]\/[0-9]$/ && $8 != "0/0" {
    clinvar = tolower($44)
    if (clinvar ~ /pathogenic/ && clinvar !~ /benign/ && clinvar !~ /conflicting/) {
        priority = "HIGH"
        if (clinvar ~ /^pathogenic$/ || clinvar ~ /^pathogenic;/ || clinvar ~ /^likely_pathogenic/) priority = "CRITICAL"
        print priority, $1, $2, $27, $32, $8, $12, $26, $44, $45, $29
    }
}' "${VEP_TSV}" | sort -t$'\t' -k1,1 -k11,11r > "${OUTPUT_DIR}/clinvar_pathogenic_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/clinvar_pathogenic_variants.tsv") variants"
head -20 "${OUTPUT_DIR}/clinvar_pathogenic_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略2: HIGH impact de novo変異
#------------------------------------------------------------------------------
echo ""
echo "[戦略2] HIGH impact de novo変異の抽出..."

awk -F'\t' '
BEGIN {OFS="\t"; print "CHROM", "POS", "Gene", "Consequence", "HGVSc", "HGVSp", "Child_GT", "Child_DP", "Child_VAF", "P1_GT", "P2_GT", "REVEL", "CADD", "gnomAD"}
NR>1 && $26=="DE_NOVO" && $29=="HIGH" && $8 != "0/0" {
    print $1, $2, $27, $30, $31, $32, $8, $9, $12, $14, $20, $36, $37, $45
}' "${VEP_TSV}" > "${OUTPUT_DIR}/denovo_high_impact.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/denovo_high_impact.tsv") variants"
cat "${OUTPUT_DIR}/denovo_high_impact.tsv"

#------------------------------------------------------------------------------
# 検索戦略3: 主要てんかん遺伝子の全変異（LOW含む）
#------------------------------------------------------------------------------
echo ""
echo "[戦略3] 主要てんかん遺伝子の全変異（LOWインパクト含む）..."

EPILEPSY_GENES="SCN1A|SCN2A|SCN8A|KCNQ2|KCNQ3|KCNT1|STXBP1|CDKL5|ARX|PCDH19|SLC25A22|ALG13|SPTAN1|GNAO1|GRIN2A|GRIN2B|GRIN1|MECP2|FOXG1|MEF2C|TCF4|CHD2|CHD8|SYNGAP1|SHANK3|DYRK1A|ARID1B|TSC1|TSC2|DEPDC5|MTOR|STRADA|PTEN|GABBR2|GABRA1|GABRB3|GABRD|GABRG2"

awk -F'\t' -v genes="${EPILEPSY_GENES}" '
BEGIN {OFS="\t"; print "Gene", "CHROM", "POS", "Consequence", "HGVSp", "Child_GT", "VAF", "DP", "Inheritance", "CADD", "REVEL", "ClinVar", "gnomAD"}
NR>1 && $27 ~ genes && $8 != "0/0" && ($29=="HIGH" || $29=="MODERATE" || $29=="LOW") {
    print $27, $1, $2, $30, $32, $8, $12, $9, $26, $37, $36, $44, $45
}' "${VEP_TSV}" | sort -t$'\t' -k1,1 -k13,13n > "${OUTPUT_DIR}/epilepsy_genes_all_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/epilepsy_genes_all_variants.tsv") variants"
head -30 "${OUTPUT_DIR}/epilepsy_genes_all_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略4: 極めて稀な（AF<0.0001）HIGH/MODERATE変異
#------------------------------------------------------------------------------
echo ""
echo "[戦略4] 極めて稀なHIGH/MODERATE変異（AF<0.0001）..."

awk -F'\t' '
BEGIN {OFS="\t"; print "CHROM", "POS", "Gene", "HGVSp", "Child_GT", "VAF", "Inheritance", "Impact", "Consequence", "REVEL", "CADD", "gnomAD"}
NR>1 && $8 != "0/0" && ($29=="HIGH" || $29=="MODERATE") {
    af = $45 + 0
    if (af == 0 || af < 0.0001) {
        print $1, $2, $27, $32, $8, $12, $26, $29, $30, $36, $37, $45
    }
}' "${VEP_TSV}" | sort -t$'\t' -k8,8r -k12,12n > "${OUTPUT_DIR}/ultra_rare_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/ultra_rare_variants.tsv") variants"
head -50 "${OUTPUT_DIR}/ultra_rare_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略5: REVEL>0.7またはCADD>25の予測病的変異
#------------------------------------------------------------------------------
echo ""
echo "[戦略5] 高予測スコア変異（REVEL>0.7 or CADD>25）..."

awk -F'\t' '
BEGIN {OFS="\t"; print "Score_Type", "Score", "CHROM", "POS", "Gene", "HGVSp", "Child_GT", "VAF", "Inheritance", "ClinVar", "gnomAD"}
NR>1 && $8 != "0/0" && $29=="MODERATE" {
    revel = $36 + 0
    cadd = $37 + 0
    if (revel > 0.7) {
        print "REVEL", revel, $1, $2, $27, $32, $8, $12, $26, $44, $45
    } else if (cadd > 25) {
        print "CADD", cadd, $1, $2, $27, $32, $8, $12, $26, $44, $45
    }
}' "${VEP_TSV}" | sort -t$'\t' -k2,2nr > "${OUTPUT_DIR}/high_prediction_score_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/high_prediction_score_variants.tsv") variants"
head -30 "${OUTPUT_DIR}/high_prediction_score_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略6: Compound heterozygous の完全リスト
#------------------------------------------------------------------------------
echo ""
echo "[戦略6] Compound heterozygous変異の遺伝子別集計..."

awk -F'\t' '
NR>1 && $26=="RECESSIVE_COMP_HET" && ($29=="HIGH" || $29=="MODERATE") {
    gene = $27
    variant = $1":"$2":"$32
    gt = $8
    af = $45 + 0
    if (gt != "0/0" && af < 0.01) {
        print gene, variant, gt, $30, $32, af
    }
}' "${VEP_TSV}" | sort | awk '
{
    gene = $1
    genes[gene]++
    details[gene] = details[gene] "\n  - " $2 " | " $3 " | " $4 " | " $5 " | AF:" $6
}
END {
    print "Gene\tVariant_Count\tDetails"
    for (g in genes) {
        if (genes[g] >= 2) {
            print g, genes[g], details[g]
        }
    }
}' > "${OUTPUT_DIR}/compound_het_genes.tsv"

echo "  抽出完了:"
cat "${OUTPUT_DIR}/compound_het_genes.tsv"

#------------------------------------------------------------------------------
# 検索戦略7: 全遺伝子のHIGH impact変異リスト
#------------------------------------------------------------------------------
echo ""
echo "[戦略7] 全遺伝子のHIGH impact変異（LoF）..."

awk -F'\t' '
BEGIN {OFS="\t"; print "CHROM", "POS", "Gene", "Consequence", "HGVSp", "Child_GT", "VAF", "DP", "P1_GT", "P2_GT", "Inheritance", "ClinVar", "gnomAD"}
NR>1 && $29=="HIGH" && $8 != "0/0" {
    print $1, $2, $27, $30, $32, $8, $12, $9, $14, $20, $26, $44, $45
}' "${VEP_TSV}" | sort -t$'\t' -k13,13n > "${OUTPUT_DIR}/all_high_impact_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/all_high_impact_variants.tsv") variants"
head -50 "${OUTPUT_DIR}/all_high_impact_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略8: スプライシング変異
#------------------------------------------------------------------------------
echo ""
echo "[戦略8] スプライシング変異の抽出..."

awk -F'\t' '
BEGIN {OFS="\t"; print "CHROM", "POS", "Gene", "Consequence", "HGVSc", "Child_GT", "VAF", "Inheritance", "gnomAD", "ClinVar"}
NR>1 && $8 != "0/0" && $30 ~ /splice/ && $30 !~ /splice_region/ && $30 !~ /polypyrimidine/ {
    print $1, $2, $27, $30, $31, $8, $12, $26, $45, $44
}' "${VEP_TSV}" > "${OUTPUT_DIR}/splice_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/splice_variants.tsv") variants"
cat "${OUTPUT_DIR}/splice_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略9: X連鎖遺伝子の半接合変異（男児）
#------------------------------------------------------------------------------
echo ""
echo "[戦略9] X連鎖遺伝子の変異（男児: hemizygous期待）..."

awk -F'\t' '
BEGIN {OFS="\t"; print "CHROM", "POS", "Gene", "HGVSp", "Child_GT", "VAF", "Mother_GT", "Impact", "Consequence", "ClinVar", "gnomAD"}
NR>1 && $1=="chrX" && $8 != "0/0" && ($29=="HIGH" || $29=="MODERATE") {
    print $1, $2, $27, $32, $8, $12, $20, $29, $30, $44, $45
}' "${VEP_TSV}" > "${OUTPUT_DIR}/x_linked_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/x_linked_variants.tsv") variants"
head -30 "${OUTPUT_DIR}/x_linked_variants.tsv"

#------------------------------------------------------------------------------
# 検索戦略10: モザイク変異（VAF 20-40%）
#------------------------------------------------------------------------------
echo ""
echo "[戦略10] モザイク変異候補（VAF 20-40%）..."

awk -F'\t' '
BEGIN {OFS="\t"; print "CHROM", "POS", "Gene", "HGVSp", "Child_GT", "VAF", "DP", "P1_VAF", "P2_VAF", "Impact", "ClinVar"}
NR>1 && $8=="0/1" && ($29=="HIGH" || $29=="MODERATE") {
    vaf = $12 + 0
    if (vaf >= 0.20 && vaf <= 0.40 && $9 >= 20) {
        p1_vaf = $16 + 0
        p2_vaf = $22 + 0
        if (p1_vaf < 0.10 && p2_vaf < 0.10) {
            print $1, $2, $27, $32, $8, $12, $9, $16, $22, $29, $44
        }
    }
}' "${VEP_TSV}" > "${OUTPUT_DIR}/mosaic_variants.tsv"

echo "  抽出完了: $(wc -l < "${OUTPUT_DIR}/mosaic_variants.tsv") variants"
cat "${OUTPUT_DIR}/mosaic_variants.tsv"

#------------------------------------------------------------------------------
# 統合サマリー作成
#------------------------------------------------------------------------------
echo ""
echo "[統合サマリー作成中...]"

cat > "${OUTPUT_DIR}/COMPREHENSIVE_SUMMARY.txt" << 'EOFSUM'
================================================================================
Pedigree2 病的バリアント徹底探索 - 統合サマリー
================================================================================

【検索戦略と結果】

1. ClinVar病的変異
   ファイル: clinvar_pathogenic_variants.tsv

2. HIGH impact de novo変異
   ファイル: denovo_high_impact.tsv

3. 主要てんかん遺伝子の全変異
   ファイル: epilepsy_genes_all_variants.tsv

4. 極めて稀な変異（AF<0.0001）
   ファイル: ultra_rare_variants.tsv

5. 高予測スコア変異（REVEL>0.7/CADD>25）
   ファイル: high_prediction_score_variants.tsv

6. Compound heterozygous遺伝子
   ファイル: compound_het_genes.tsv

7. 全HIGH impact変異
   ファイル: all_high_impact_variants.tsv

8. スプライシング変異
   ファイル: splice_variants.tsv

9. X連鎖変異
   ファイル: x_linked_variants.tsv

10. モザイク変異候補
    ファイル: mosaic_variants.tsv

================================================================================
EOFSUM

# ファイルサイズ追加
for file in "${OUTPUT_DIR}"/*.tsv; do
    if [ -f "$file" ]; then
        count=$(wc -l < "$file")
        basename=$(basename "$file")
        echo "  $basename: $count lines" >> "${OUTPUT_DIR}/COMPREHENSIVE_SUMMARY.txt"
    fi
done

cat "${OUTPUT_DIR}/COMPREHENSIVE_SUMMARY.txt"

echo ""
echo "============================================================================="
echo "病的バリアント徹底探索完了"
echo "結果ディレクトリ: ${OUTPUT_DIR}"
echo "============================================================================="
