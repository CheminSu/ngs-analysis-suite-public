#!/usr/bin/env bash
###############################################################################
# VEP Ultimate Annotation Pipeline
# Enhanced version with GO, OpenTargets, GXA, REVEL, SpliceAI, and more
#
# 使い方:
#   ./run_vep_ultimate.sh <入力VCF> <出力プレフィックス>
#
# 例:
#   ./run_vep_ultimate.sh input.vcf.gz output_prefix
#
# 新規追加アノテーション:
#   - GO_terms (Gene Ontology - 遺伝子機能分類)
#   - OpenTargets_L2G (遺伝子-疾患スコア)
#   - GXA (Expression Atlas - 組織発現データ)
#   - REVEL (病原性統合スコア)
#   - SpliceAI (スプライシング予測)
#   - neXtProt (タンパク質特性)
#   - mutfunc (変異機能予測)
#   - MaveDB (多重変異実験データ)
###############################################################################

set -Eeuo pipefail

# Add VEP to PATH and Text::CSV to PERL5LIB
export PATH="/home/user/NGS/tools/ensembl-vep:$PATH"
export PERL5LIB=~/perl5/lib/perl5${PERL5LIB:+:$PERL5LIB}

# 引数チェック
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <input_vcf> <output_prefix>"
  exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"

# ファイル存在確認
if [ ! -f "$INPUT_VCF" ]; then
  echo "ERROR: Input VCF not found: $INPUT_VCF"
  exit 1
fi

echo "==========================================="
echo "VEP Ultimate Annotation Pipeline"
echo "==========================================="
echo "Input VCF:  $INPUT_VCF"
echo "Output:     ${OUTPUT_PREFIX}.ultimate.vcf.gz"
echo "==========================================="
echo ""

# パス設定
REF=/home/user/NGS/reference.fa
CLINVAR=/home/user/NGS/work/annotation/clinvar/clinvar_20250306.vcf.gz
TOMMO_AUT=/home/user/NGS/work/annotation/ToMMo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz
DBNSFP_GZ=/home/user/NGS/work/annotation/dbNSFP/dbNSFP5.0/dbNSFP5.0a_grch38.gz
G2P_CSV=~/.vep/G2P/G2P_all.csv

# dbNSFPフィールド (拡張版 - REVELを追加)
read -r -d '' DBNSFP_FIELDS <<'FIELDS' || true
chr,pos(1-based),ref,alt,aaref,aaalt,rs_dbSNP,genename,HGVSc_VEP,HGVSp_VEP,SIFT_score,SIFT_converted_rankscore,SIFT_pred,SIFT4G_score,SIFT4G_converted_rankscore,SIFT4G_pred,MutationTaster_model,MetaSVM_score,MetaSVM_rankscore,MetaSVM_pred,MetaLR_score,MetaLR_rankscore,MetaLR_pred,MetaRNN_score,MetaRNN_rankscore,MetaRNN_pred,M-CAP_score,M-CAP_rankscore,M-CAP_pred,PrimateAI_score,PrimateAI_pred,AlphaMissense_score,AlphaMissense_rankscore,AlphaMissense_pred,REVEL_score,REVEL_rankscore,Aloft_prob_Recessive,Aloft_prob_Dominant,Aloft_pred,Aloft_Confidence,CADD_raw,CADD_raw_rankscore,CADD_phred,DANN_score,DANN_rankscore,fathmm-XF_coding_pred,GERP++_RS,GERP++_RS_rankscore,phyloP100way_vertebrate,phyloP100way_vertebrate_rankscore,phyloP30way_mammalian,phyloP30way_mammalian_rankscore,phastCons100way_vertebrate,phastCons30way_mammalian,clinvar_id,clinvar_clnsig,clinvar_trait,clinvar_review,clinvar_hgvs,Interpro_domain,GTEx_V8_gene,GTEx_V8_tissue
FIELDS

echo "Starting VEP Ultimate annotation..."
echo ""

# VEP実行 (PERL5LIBを引き継ぐため--forkなし)
PERL5LIB=~/perl5/lib/perl5${PERL5LIB:+:$PERL5LIB} vep \
  --format vcf \
  --cache --offline --assembly GRCh38 --species homo_sapiens \
  --dir_cache ~/.vep --fasta "$REF" \
  --input_file <(bcftools view -Ov "$INPUT_VCF") \
  --output_file "${OUTPUT_PREFIX}.ultimate.vcf" \
  --stats_file "${OUTPUT_PREFIX}.ultimate.stats.html" \
  --vcf --force_overwrite --everything --compress_output bgzip \
  --buffer_size 20000 \
  --pick --symbol --hgvs --ccds --canonical --biotype --numbers --domains --variant_class \
  --custom "${CLINVAR},ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN" \
  --custom "${TOMMO_AUT},ToMMoAF_autosome,vcf,exact,0,AF" \
  --plugin dbNSFP,"${DBNSFP_GZ}","${DBNSFP_FIELDS}" \
  --plugin G2P,file=${G2P_CSV},af=0.01,log_file=${OUTPUT_PREFIX}.g2p.log \
  --plugin GO \
  --plugin OpenTargets \
  --plugin GXA \
  --plugin SpliceAI,snv=1,indel=1 \
  --plugin neXtProt \
  --plugin mutfunc \
  --plugin MaveDB

# インデックス作成
if [ -f "${OUTPUT_PREFIX}.ultimate.vcf.gz" ]; then
  echo ""
  echo "Creating VCF index..."
  tabix -p vcf "${OUTPUT_PREFIX}.ultimate.vcf.gz"

  echo ""
  echo "==========================================="
  echo "✅ VEP Ultimate Annotation Complete"
  echo "==========================================="
  echo "Output VCF:  ${OUTPUT_PREFIX}.ultimate.vcf.gz"
  echo "Stats:       ${OUTPUT_PREFIX}.ultimate.stats.html"
  echo "G2P log:     ${OUTPUT_PREFIX}.g2p.log"
  echo ""
  echo "New annotations added:"
  echo "  - GO (Gene Ontology terms)"
  echo "  - OpenTargets (L2G gene-disease scores)"
  echo "  - GXA (Expression Atlas tissue expression)"
  echo "  - SpliceAI (splicing predictions)"
  echo "  - neXtProt (protein features)"
  echo "  - mutfunc (mutation function predictions)"
  echo "  - MaveDB (multiplexed assay data)"
  echo "  - REVEL (Meta-predictor via dbNSFP)"
  echo "==========================================="
else
  echo ""
  echo "ERROR: VCF output file not created"
  exit 1
fi
