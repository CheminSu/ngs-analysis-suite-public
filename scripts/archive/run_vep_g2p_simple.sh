#!/usr/bin/env bash
###############################################################################
# VEP with G2P Plugin - Simplified working version
# Based on proven working script: 4_4_4_vep_G2P_trio.sh
#
# 使い方:
#   ./run_vep_g2p_simple.sh <入力VCF> <出力プレフィックス>
#
# 例:
#   ./run_vep_g2p_simple.sh input.vcf.gz output_prefix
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
echo "VEP with G2P Annotation"
echo "==========================================="
echo "Input VCF:  $INPUT_VCF"
echo "Output:     ${OUTPUT_PREFIX}.ann.vcf.gz"
echo "==========================================="
echo ""

# パス設定
REF=/home/user/NGS/reference.fa
CLINVAR=/home/user/NGS/work/annotation/clinvar/clinvar_20250306.vcf.gz
TOMMO_AUT=/home/user/NGS/work/annotation/ToMMo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz
DBNSFP_GZ=/home/user/NGS/work/annotation/dbNSFP/dbNSFP5.0/dbNSFP5.0a_grch38.gz
G2P_CSV=~/.vep/G2P/G2P_all.csv

# dbNSFPフィールド
read -r -d '' DBNSFP_FIELDS <<'FIELDS' || true
chr,pos(1-based),ref,alt,aaref,aaalt,rs_dbSNP,genename,HGVSc_VEP,HGVSp_VEP,SIFT_score,SIFT_converted_rankscore,SIFT_pred,SIFT4G_score,SIFT4G_converted_rankscore,SIFT4G_pred,MutationTaster_model,MetaSVM_score,MetaLR_score,MetaRNN_score,M-CAP_score,PrimateAI_score,PrimateAI_pred,AlphaMissense_score,AlphaMissense_rankscore,AlphaMissense_pred,Aloft_prob_Recessive,Aloft_prob_Dominant,Aloft_pred,Aloft_Confidence,CADD_raw,CADD_raw_rankscore,CADD_phred,DANN_score,fathmm-XF_coding_pred,GERP++_RS_rankscore,phyloP100way_vertebrate,phyloP100way_vertebrate_rankscore,clinvar_id,clinvar_clnsig,clinvar_trait,clinvar_review,clinvar_hgvs,Interpro_domain
FIELDS

# VEP実行 (PER L5LIBを引き継ぐため--forkなしでテスト)
PERL5LIB=~/perl5/lib/perl5${PERL5LIB:+:$PERL5LIB} vep \
  --format vcf \
  --cache --offline --assembly GRCh38 --species homo_sapiens \
  --dir_cache ~/.vep --fasta "$REF" \
  --input_file <(bcftools view -Ov "$INPUT_VCF") \
  --output_file "${OUTPUT_PREFIX}.ann.vcf" \
  --stats_file "${OUTPUT_PREFIX}.stats.html" \
  --vcf --force_overwrite --everything --compress_output bgzip \
  --buffer_size 20000 \
  --pick --symbol --hgvs --ccds --canonical --biotype --numbers --domains --variant_class \
  --custom "${CLINVAR},ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN" \
  --custom "${TOMMO_AUT},ToMMoAF_autosome,vcf,exact,0,AF" \
  --plugin dbNSFP,"${DBNSFP_GZ}","${DBNSFP_FIELDS}" \
  --plugin G2P,file=${G2P_CSV},af=0.01,log_file=${OUTPUT_PREFIX}.g2p.log

# インデックス作成
if [ -f "${OUTPUT_PREFIX}.ann.vcf.gz" ]; then
  echo ""
  echo "Creating VCF index..."
  tabix -p vcf "${OUTPUT_PREFIX}.ann.vcf.gz"

  echo ""
  echo "==========================================="
  echo "✅ VEP Annotation Complete"
  echo "==========================================="
  echo "Output VCF:  ${OUTPUT_PREFIX}.ann.vcf.gz"
  echo "Stats:       ${OUTPUT_PREFIX}.stats.html"
  echo "G2P log:     ${OUTPUT_PREFIX}.g2p.log"
  echo "==========================================="
else
  echo ""
  echo "ERROR: VCF output file not created"
  exit 1
fi
