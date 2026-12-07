#!/bin/bash
###############################################################################
# VEP 全プラグイン実行スクリプト (簡潔版)
###############################################################################

set -euo pipefail

INPUT_VCF="${1:-/home/user/NGS/results/2025GEXO_01a/variants/deepvariant/2025GEXO_01a.deepvariant.vcf.gz}"
SAMPLE_NAME="2025GEXO_01a"
OUTPUT_DIR="/home/user/NGS/results/${SAMPLE_NAME}/variants/annotated_all_plugins"
mkdir -p "$OUTPUT_DIR"

OUTPUT_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.all_plugins.vcf.gz"
OUTPUT_TSV="${OUTPUT_DIR}/${SAMPLE_NAME}.all_plugins.tsv"

NGS_ROOT="/home/user/NGS"
VEP_CACHE="${HOME}/.vep"
REF_FASTA="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

ANNOTATION_DIR="${NGS_ROOT}/work/annotation"
DBNSFP_DIR="${ANNOTATION_DIR}/dbNSFP5.1/dbNSFP5.1a"
CLINVAR_VCF="${ANNOTATION_DIR}/clinvar/clinvar_20250306.vcf.gz"
TOMMO_VCF="${ANNOTATION_DIR}/ToMMo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz"
SPLICEAI_DIR="${NGS_ROOT}/work/spliceai"
SPLICEAI_SNV="${SPLICEAI_DIR}/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${SPLICEAI_DIR}/spliceai_scores.raw.indel.hg38.vcf.gz"

echo "================================================================"
echo "🔬 VEP 全プラグインアノテーション"
echo "================================================================"
echo "入力: $INPUT_VCF"
echo "出力VCF: $OUTPUT_VCF"
echo "出力TSV: $OUTPUT_TSV"
echo ""

/usr/bin/perl ${NGS_ROOT}/tools/ensembl-vep/vep --input_file "$INPUT_VCF" --output_file "$OUTPUT_VCF" --format vcf --vcf --compress_output bgzip --force_overwrite --species homo_sapiens --assembly GRCh38 --offline --cache --dir_cache "$VEP_CACHE" --fasta "$REF_FASTA" --fork 16 --buffer_size 5000 --everything --allele_number --no_escape --shift_hgvs 1 --no_stats --af --af_1kg --af_gnomad --max_af --pubmed --var_synonyms --symbol --gene_phenotype --canonical --mane --mane_select --protein --biotype --hgvs --hgvsg --numbers --domains --ccds --uniprot --tsl --appris --flag_pick_allele --pick_order canonical,mane_select,mane_plus_clinical,rank,ccds,appris,tsl,biotype,length --sift b --polyphen b --regulatory --cell_type --plugin "SpliceAI,snv=${SPLICEAI_SNV},indel=${SPLICEAI_INDEL}" --plugin "dbNSFP,${DBNSFP_DIR}/dbNSFP5.1a_variant.chr1.gz,CADD_phred,CADD_raw,REVEL_score,BayesDel_addAF_score,MetaSVM_score,MetaLR_score,GERP++_RS,phyloP100way_vertebrate,phastCons100way_vertebrate,SIFT_score,Polyphen2_HDIV_score,Polyphen2_HVAR_score,PrimateAI_score" --plugin "AlphaMissense,file=${HOME}/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz" --plugin "pLI,file=${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" --plugin "LOEUF,file=${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" --plugin "G2P,file=${HOME}/.vep/G2P/G2P_All.tsv" --plugin "MaxEntScan,${HOME}/.vep/MaxEntScan" --plugin GO --plugin Phenotypes --plugin "Conservation,mammals" --plugin Mastermind --plugin FATHMM --custom "file=${CLINVAR_VCF},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%CLNHGVS%CLNVI%CLNACC" --custom "file=${TOMMO_VCF},short_name=ToMMo,format=vcf,type=exact,coords=0,fields=AC%AN%AF%nhomalt"

echo ""
echo "✅ VCFアノテーション完了"
echo ""

# インデックス作成
echo "📑 インデックス作成中..."
tabix -p vcf "$OUTPUT_VCF"

echo ""
echo "================================================================"
echo "📄 TSV変換 (最初の100バリアント)"
echo "================================================================"
echo ""

# VCFからTSVに変換 (最初の100行)
bcftools view -H "$OUTPUT_VCF" | head -100 > /tmp/vep_100variants.vcf
bcftools view -h "$OUTPUT_VCF" > /tmp/vep_header.vcf
cat /tmp/vep_header.vcf /tmp/vep_100variants.vcf | \
  /usr/bin/perl ${NGS_ROOT}/tools/ensembl-vep/filter_vep \
  --format vcf \
  --output_file "${OUTPUT_TSV}.gz" \
  --only_matched \
  --compress gzip

# 解凍して最初の数行を表示
gunzip -c "${OUTPUT_TSV}.gz" > "$OUTPUT_TSV"

echo "✅ TSV変換完了"
echo ""
echo "📊 結果:"
echo "  VCF: $OUTPUT_VCF"
echo "  TSV: $OUTPUT_TSV"
echo ""
echo "最初の10行:"
head -20 "$OUTPUT_TSV" | cut -f1-10

echo ""
echo "✅ すべて完了"
