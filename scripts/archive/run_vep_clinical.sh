#!/usr/bin/env bash
###############################################################################
# VEP Clinical Annotation Pipeline
# 必要最低限のアノテーション（高速・臨床判断用）
#
# 使い方:
#   ./run_vep_clinical.sh <入力VCF> <出力プレフィックス>
###############################################################################

set -Eeuo pipefail

export PATH="/home/user/NGS/tools/ensembl-vep:$PATH"
export PERL5LIB=~/perl5/lib/perl5${PERL5LIB:+:$PERL5LIB}

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <input_vcf> <output_prefix>"
  exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"

if [ ! -f "$INPUT_VCF" ]; then
  echo "ERROR: Input VCF not found: $INPUT_VCF"
  exit 1
fi

echo "==========================================="
echo "VEP Clinical Annotation Pipeline"
echo "==========================================="
echo "Input VCF:  $INPUT_VCF"
echo "Output:     ${OUTPUT_PREFIX}.clinical.vcf.gz"
echo "Mode:       CLINICAL (fast, essential annotations only)"
echo "==========================================="
echo ""

# パス設定
REF=/home/user/NGS/reference.fa
CLINVAR=/home/user/NGS/work/annotation/clinvar/clinvar_20250306.vcf.gz
DBNSFP_GZ=/home/user/NGS/work/annotation/dbNSFP/dbNSFP5.0/dbNSFP5.0a_grch38.gz
G2P_CSV=~/.vep/G2P/G2P_all.csv

# Clinical用の最小限dbNSFPフィールド
read -r -d '' DBNSFP_FIELDS <<'FIELDS' || true
chr,pos(1-based),ref,alt,rs_dbSNP,genename,SIFT_pred,SIFT_score,AlphaMissense_pred,AlphaMissense_score,REVEL_score,CADD_phred,MetaSVM_pred,MetaSVM_score,GERP++_RS,phyloP100way_vertebrate,clinvar_id,clinvar_clnsig,clinvar_trait
FIELDS

echo "Starting VEP Clinical annotation (fast mode)..."
echo ""

# VEP実行 (Clinical用 - 最小限のオプション)
PERL5LIB=~/perl5/lib/perl5${PERL5LIB:+:$PERL5LIB} vep \
  --format vcf \
  --cache --offline --assembly GRCh38 --species homo_sapiens \
  --dir_cache ~/.vep --fasta "$REF" \
  --input_file <(bcftools view -Ov "$INPUT_VCF") \
  --output_file "${OUTPUT_PREFIX}.clinical.vcf" \
  --stats_file "${OUTPUT_PREFIX}.clinical.stats.html" \
  --vcf --force_overwrite --compress_output bgzip \
  --buffer_size 20000 \
  --pick --symbol --hgvs --canonical \
  --af --af_gnomade --af_gnomadg --max_af \
  --polyphen b --sift b \
  --custom "${CLINVAR},ClinVar,vcf,exact,0,CLNSIG,CLNDN" \
  --plugin dbNSFP,"${DBNSFP_GZ}","${DBNSFP_FIELDS}" \
  --plugin G2P,file=${G2P_CSV},af=0.01,log_file=${OUTPUT_PREFIX}.g2p.log

# インデックス作成
if [ -f "${OUTPUT_PREFIX}.clinical.vcf.gz" ]; then
  echo ""
  echo "Creating VCF index..."
  tabix -p vcf "${OUTPUT_PREFIX}.clinical.vcf.gz"

  echo ""
  echo "==========================================="
  echo "✅ VEP Clinical Annotation Complete"
  echo "==========================================="
  echo "Output VCF:  ${OUTPUT_PREFIX}.clinical.vcf.gz"
  echo "Stats:       ${OUTPUT_PREFIX}.clinical.stats.html"
  echo "G2P log:     ${OUTPUT_PREFIX}.g2p.log"
  echo ""
  echo "Clinical annotations:"
  echo "  - Essential gene/variant info"
  echo "  - REVEL, AlphaMissense, CADD"
  echo "  - SIFT, PolyPhen, MetaSVM"
  echo "  - gnomAD frequencies"
  echo "  - ClinVar clinical significance"
  echo "  - G2P gene-disease associations"
  echo "==========================================="
else
  echo ""
  echo "ERROR: VCF output file not created"
  exit 1
fi
