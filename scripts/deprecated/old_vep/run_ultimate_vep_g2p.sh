#!/bin/bash
###############################################################################
# Ultimate VEP Annotation Script
# 包括的アノテーション（全データベース統合版）
#
# 使い方:
#   ./run_ultimate_vep.sh <サンプル名> <入力VCF>
#
###############################################################################

set -Eeuo pipefail

SAMPLE_NAME=${1:-"sample"}
INPUT_VCF=${2:-""}

if [ -z "$INPUT_VCF" ] || [ ! -f "$INPUT_VCF" ]; then
  echo "エラー: 入力VCFファイルが指定されていないか、存在しません"
  echo "使い方: $0 <サンプル名> <入力VCF>"
  exit 1
fi

# ディレクトリ設定
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"
OUTPUT_DIR="${NGS_ROOT}/results/${SAMPLE_NAME}/variants/annotated"
mkdir -p "${OUTPUT_DIR}"

OUTPUT_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.ultimate_annotated.vcf.gz"
LOG_FILE="${NGS_ROOT}/logs/${SAMPLE_NAME}_vep_ultimate.log"
mkdir -p "$(dirname "$LOG_FILE")"

# パス設定
PERL_BIN="/usr/bin/perl"
VEP_SCRIPT="${NGS_ROOT}/tools/ensembl-vep/vep"
VEP_CACHE="${HOME}/.vep"
REF_FASTA="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# データベースパス
ANNOTATION_DIR="${NGS_ROOT}/work/annotation"
DBNSFP_DIR="${ANNOTATION_DIR}/dbNSFP5.1/dbNSFP5.1a"
CLINVAR_VCF="${ANNOTATION_DIR}/clinvar/clinvar_20250306.vcf.gz"
TOMMO_VCF="${ANNOTATION_DIR}/ToMMo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz"
SPLICEAI_DIR="${NGS_ROOT}/work/spliceai"
SPLICEAI_SNV="${SPLICEAI_DIR}/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${SPLICEAI_DIR}/spliceai_scores.raw.indel.hg38.vcf.gz"

echo "================================================================" | tee "$LOG_FILE"
echo "🔬 Ultimate VEP Annotation - ${SAMPLE_NAME}" | tee -a "$LOG_FILE"
echo "================================================================" | tee -a "$LOG_FILE"
echo "入力VCF: $INPUT_VCF" | tee -a "$LOG_FILE"
echo "出力VCF: $OUTPUT_VCF" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# データベース存在確認
echo "📊 データベース確認:" | tee -a "$LOG_FILE"

DBNSFP_OK=false
if [ -f "$DBNSFP_DIR/dbNSFP5.1a_variant.chr1.gz" ]; then
  if [ -f "$DBNSFP_DIR/dbNSFP5.1a_variant.chr1.gz.tbi" ]; then
    echo "  ✓ dbNSFP 5.1a" | tee -a "$LOG_FILE"
    DBNSFP_OK=true
  else
    echo "  ✗ dbNSFP 5.1a (インデックスファイル不足)" | tee -a "$LOG_FILE"
  fi
else
  echo "  ✗ dbNSFP 5.1a (未インストール)" | tee -a "$LOG_FILE"
fi

[ -f "$CLINVAR_VCF" ] && echo "  ✓ ClinVar" | tee -a "$LOG_FILE" || echo "  ✗ ClinVar" | tee -a "$LOG_FILE"
[ -f "$TOMMO_VCF" ] && echo "  ✓ ToMMo" | tee -a "$LOG_FILE" || echo "  ✗ ToMMo" | tee -a "$LOG_FILE"

SPLICEAI_OK=false
if [ -f "$SPLICEAI_SNV" ] && [ -f "$SPLICEAI_INDEL" ]; then
  echo "  ✓ SpliceAI" | tee -a "$LOG_FILE"
  SPLICEAI_OK=true
else
  echo "  ✗ SpliceAI" | tee -a "$LOG_FILE"
fi

echo "" | tee -a "$LOG_FILE"

# VEPコマンド構築（配列形式で安全に）
VEP_ARGS=(
  "--input_file" "$INPUT_VCF"
  "--output_file" "$OUTPUT_VCF"
  "--format" "vcf"
  "--vcf"
  "--compress_output" "bgzip"
  "--force_overwrite"
  "--species" "homo_sapiens"
  "--assembly" "GRCh38"
  "--offline"
  "--cache"
  "--dir_cache" "$VEP_CACHE"
  "--fasta" "$REF_FASTA"
  "--fork" "16"
  "--buffer_size" "5000"
  "--everything"
  "--allele_number"
  "--no_escape"
  "--shift_hgvs" "1"
  "--no_stats"
  # 基本アノテーション
  "--af"
  "--af_1kg"
  "--af_gnomad"
  "--max_af"
  "--pubmed"
  "--var_synonyms"
  "--symbol"
  "--gene_phenotype"
  "--canonical"
  "--mane"
  "--mane_select"
  "--protein"
  "--biotype"
  "--hgvs"
  "--hgvsg"
  "--numbers"
  "--domains"
  "--ccds"
  "--uniprot"
  "--tsl"
  "--appris"
  "--flag_pick_allele"
  "--pick_order" "canonical,mane_select,mane_plus_clinical,rank,ccds,appris,tsl,biotype,length"
  # In silico予測
  "--sift" "b"
  "--polyphen" "b"
  # 制御領域
  "--regulatory"
  "--cell_type"
)

# Plugins - VEP requires --plugin="PluginName,args" format

# SpliceAI プラグイン
if [ "$SPLICEAI_OK" = true ]; then
  VEP_ARGS+=("--plugin" "SpliceAI,snv=${SPLICEAI_SNV},indel=${SPLICEAI_INDEL}")
fi

# dbNSFP プラグイン（病原性予測スコア）
if [ "$DBNSFP_OK" = true ]; then
  DBNSFP_FIELDS="CADD_phred,CADD_raw,REVEL_score,BayesDel_addAF_score,BayesDel_addAF_pred,BayesDel_noAF_score,BayesDel_noAF_pred,MetaSVM_score,MetaSVM_pred,MetaLR_score,MetaLR_pred,MetaRNN_score,MetaRNN_pred,GERP++_RS,GERP++_NR,phyloP100way_vertebrate,phyloP30way_mammalian,phyloP17way_primate,phastCons100way_vertebrate,phastCons30way_mammalian,phastCons17way_primate,SIFT_score,SIFT_pred,SIFT4G_score,SIFT4G_pred,Polyphen2_HDIV_score,Polyphen2_HDIV_pred,Polyphen2_HVAR_score,Polyphen2_HVAR_pred,LRT_score,LRT_pred,MutationTaster_score,MutationTaster_pred,MutationAssessor_score,MutationAssessor_pred,FATHMM_score,FATHMM_pred,PROVEAN_score,PROVEAN_pred,VEST4_score,M-CAP_score,M-CAP_pred,MutPred_score,MVP_score,MPC_score,PrimateAI_score,PrimateAI_pred,DEOGEN2_score,DEOGEN2_pred,Aloft_pred,Aloft_Confidence,DANN_score,GenoCanyon_score,integrated_fitCons_score,GM12878_fitCons_score,H1-hESC_fitCons_score,HUVEC_fitCons_score,Interpro_domain,GTEx_V8_gene,GTEx_V8_tissue,Geuvadis_eQTL_target_gene"
  VEP_ARGS+=("--plugin" "dbNSFP,${DBNSFP_DIR}/dbNSFP5.1a_variant.chr%s.gz,${DBNSFP_FIELDS}")
fi

# AlphaMissense プラグイン（AIによる病原性予測）
if [ -f "${HOME}/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz" ]; then
  VEP_ARGS+=("--plugin" "AlphaMissense,file=${HOME}/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz")
fi

# pLI プラグイン（遺伝子制約スコア）
if [ -f "${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" ]; then
  VEP_ARGS+=("--plugin" "pLI,${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv")
fi

# LOEUF プラグイン（遺伝子制約スコア）
if [ -f "${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" ]; then
  VEP_ARGS+=("--plugin" "LOEUF,${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv")
fi

# G2P プラグイン（遺伝子-疾患関連）
if [ -f "${HOME}/.vep/G2P/G2P_All.tsv" ]; then
  VEP_ARGS+=("--plugin" "G2P,file=${HOME}/.vep/G2P/G2P_All.tsv")
fi

# MaxEntScan プラグイン（スプライス部位強度）
if [ -d "${HOME}/.vep/MaxEntScan" ]; then
  VEP_ARGS+=("--plugin" "MaxEntScan,${HOME}/.vep/MaxEntScan")
fi

# LoFtool プラグイン（Loss-of-function不耐性）
if [ -f "/home/user/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt" ]; then
  VEP_ARGS+=("--plugin" "LoFtool,/home/user/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt")
fi

# ClinVar カスタムアノテーション
if [ -f "$CLINVAR_VCF" ]; then
  VEP_ARGS+=("--custom" "${CLINVAR_VCF},ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN")
fi

# ToMMo カスタムアノテーション
if [ -f "$TOMMO_VCF" ]; then
  VEP_ARGS+=("--custom" "${TOMMO_VCF},ToMMo,vcf,exact,0,AF,AC,AN")
fi

echo "================================================================" | tee -a "$LOG_FILE"
echo "🚀 VEP実行開始..." | tee -a "$LOG_FILE"
echo "================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# VEP実行
"$PERL_BIN" "$VEP_SCRIPT" "${VEP_ARGS[@]}" 2>&1 | tee -a "$LOG_FILE"

EXIT_CODE=${PIPESTATUS[0]}

if [ $EXIT_CODE -eq 0 ]; then
  # インデックス作成
  echo "" | tee -a "$LOG_FILE"
  echo "📑 インデックス作成中..." | tee -a "$LOG_FILE"
  tabix -p vcf "$OUTPUT_VCF"

  echo "" | tee -a "$LOG_FILE"
  echo "================================================================" | tee -a "$LOG_FILE"
  echo "✅ Ultimate VEP Annotation 完了" | tee -a "$LOG_FILE"
  echo "================================================================" | tee -a "$LOG_FILE"
  echo "出力ファイル: $OUTPUT_VCF" | tee -a "$LOG_FILE"
  echo "" | tee -a "$LOG_FILE"

  # 統計情報
  echo "📊 アノテーション統計:" | tee -a "$LOG_FILE"
  TOTAL_VAR=$(bcftools view -H "$OUTPUT_VCF" | wc -l)
  echo "  総バリアント数: $TOTAL_VAR" | tee -a "$LOG_FILE"

  if [ -f "$CLINVAR_VCF" ]; then
    CLINVAR_PATH=$(bcftools view -H "$OUTPUT_VCF" | grep -i "pathogenic" | grep -v "Benign" | wc -l || echo "0")
    echo "  ClinVar Pathogenic/Likely pathogenic: $CLINVAR_PATH" | tee -a "$LOG_FILE"
  fi

  if [ "$DBNSFP_OK" = true ]; then
    HIGH_CADD=$(bcftools query -f '%INFO/dbNSFP_CADD_phred\n' "$OUTPUT_VCF" 2>/dev/null | awk -F';' '$1+0>=20' | wc -l || echo "0")
    echo "  高CADD (≥20): $HIGH_CADD" | tee -a "$LOG_FILE"

    HIGH_REVEL=$(bcftools query -f '%INFO/dbNSFP_REVEL_score\n' "$OUTPUT_VCF" 2>/dev/null | awk -F';' '$1+0>=0.5' | wc -l || echo "0")
    echo "  高REVEL (≥0.5): $HIGH_REVEL" | tee -a "$LOG_FILE"
  fi

  if [ "$SPLICEAI_OK" = true ]; then
    HIGH_SPLICEAI=$(bcftools view -H "$OUTPUT_VCF" | grep "SpliceAI" | wc -l || echo "0")
    echo "  SpliceAIアノテーション: $HIGH_SPLICEAI" | tee -a "$LOG_FILE"
  fi

  echo "" | tee -a "$LOG_FILE"
else
  echo "❌ VEP実行エラー (Exit code: $EXIT_CODE)" | tee -a "$LOG_FILE"
  exit $EXIT_CODE
fi
