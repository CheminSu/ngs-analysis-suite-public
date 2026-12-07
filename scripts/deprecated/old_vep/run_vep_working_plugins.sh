#!/bin/bash
###############################################################################
# VEP 動作確認済みプラグイン実行スクリプト
# 実際にデータファイルが存在し、動作可能なプラグインのみを使用
###############################################################################

set -euo pipefail

INPUT_VCF="${1:-/home/user/NGS/results/2025GEXO_01a/variants/deepvariant/2025GEXO_01a.deepvariant.vcf.gz}"
SAMPLE_NAME="2025GEXO_01a"
OUTPUT_DIR="/home/user/NGS/results/${SAMPLE_NAME}/variants/vep_final"
mkdir -p "$OUTPUT_DIR"

OUTPUT_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.vep_full.vcf.gz"
OUTPUT_TSV="${OUTPUT_DIR}/${SAMPLE_NAME}.vep_full.tsv.gz"

NGS_ROOT="/home/user/NGS"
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

echo "================================================================"
echo "🔬 VEP 動作確認済みプラグインアノテーション"
echo "================================================================"
echo "入力: $INPUT_VCF"
echo "出力VCF: $OUTPUT_VCF"
echo "出力TSV: $OUTPUT_TSV"
echo ""
echo "使用するプラグイン:"
echo "  - SpliceAI: スプライシング予測"
echo "  - dbNSFP: 病原性予測スコア (CADD, REVEL, BayesDel, GERP++, phyloP, phastCons, など)"
echo "  - AlphaMissense: Google DeepMind AI予測"
echo "  - MaxEntScan: スプライシングサイト強度"
echo "  - UTRAnnotator: UTR領域アノテーション"
echo "  - Blosum62: アミノ酸置換スコア"
echo "  - SpliceRegion: スプライシング領域"
echo "  - CSN: Clinical Sequencing Nomenclature"
echo "  - TSSDistance: 転写開始点からの距離"
echo "  - NearestGene: 最も近い遺伝子"
echo "  - Downstream: 下流遺伝子"
echo "  - NMD: Nonsense Mediated Decay予測"
echo "  - ProteinSeqs: タンパク質配列"
echo "  - SingleLetterAA: 1文字アミノ酸表記"
echo "  - HGVSIntronOffset: イントロンオフセット"
echo "  - HGVSReferenceBase: HGVS参照塩基"
echo "  - NearestExonJB: 最も近いエクソン境界"
echo "  - NonSynonymousFilter: 非同義変異フィルタ"
echo "  - CCDSFilter: CCDS転写産物フィルタ"
echo "  - RankFilter: ランクフィルタ"
echo "  - TranscriptAnnotator: 転写産物アノテーション"
echo "  - ReferenceQuality: 参照品質"
echo "  + ClinVar, ToMMo custom annotations"
echo ""

# VEP実行（動作確認済みプラグインのみ）
/usr/bin/perl ${NGS_ROOT}/tools/ensembl-vep/vep \
  --input_file "$INPUT_VCF" \
  --output_file "$OUTPUT_VCF" \
  --format vcf \
  --vcf \
  --compress_output bgzip \
  --force_overwrite \
  --species homo_sapiens \
  --assembly GRCh38 \
  --offline \
  --cache \
  --dir_cache "$VEP_CACHE" \
  --dir_plugins "${VEP_CACHE}/Plugins" \
  --fasta "$REF_FASTA" \
  --fork 16 \
  --buffer_size 5000 \
  --everything \
  --allele_number \
  --no_escape \
  --shift_hgvs 1 \
  --pubmed \
  --var_synonyms \
  --symbol \
  --gene_phenotype \
  --canonical \
  --mane \
  --mane_select \
  --protein \
  --biotype \
  --hgvs \
  --hgvsg \
  --numbers \
  --domains \
  --ccds \
  --uniprot \
  --tsl \
  --appris \
  --flag_pick_allele \
  --pick_order canonical,mane_select,mane_plus_clinical,rank,ccds,appris,tsl,biotype,length \
  --sift b \
  --polyphen b \
  --regulatory \
  --plugin 'SpliceAI,snv='"${SPLICEAI_SNV}"',indel='"${SPLICEAI_INDEL}" \
  --plugin 'dbNSFP,'"${DBNSFP_DIR}"'/dbNSFP5.1a_variant.chr1.gz,CADD_phred,CADD_raw,REVEL_score,BayesDel_addAF_score,BayesDel_addAF_pred,BayesDel_noAF_score,BayesDel_noAF_pred,MetaSVM_score,MetaSVM_pred,MetaLR_score,MetaLR_pred,MetaRNN_score,MetaRNN_pred,GERP++_RS,GERP++_NR,phyloP100way_vertebrate,phyloP17way_primate,phastCons100way_vertebrate,phastCons17way_primate,SIFT_score,SIFT_pred,SIFT4G_score,SIFT4G_pred,Polyphen2_HDIV_score,Polyphen2_HDIV_pred,Polyphen2_HVAR_score,Polyphen2_HVAR_pred,MutationTaster_score,MutationTaster_pred,MutationAssessor_score,MutationAssessor_pred,PROVEAN_score,PROVEAN_pred,VEST4_score,M-CAP_score,M-CAP_pred,MutPred_score,MVP_score,MPC_score,PrimateAI_score,PrimateAI_pred,DEOGEN2_score,DEOGEN2_pred,Aloft_pred,Aloft_Confidence,DANN_score,Interpro_domain' \
  --plugin 'AlphaMissense,file='"${HOME}"'/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz' \
  --plugin 'MaxEntScan,'"${HOME}"'/.vep/MaxEntScan' \
  --plugin UTRAnnotator \
  --plugin Blosum62 \
  --plugin SpliceRegion \
  --plugin CSN \
  --plugin TSSDistance \
  --plugin NearestGene \
  --plugin 'Downstream,distance=5000' \
  --plugin NMD \
  --plugin ProteinSeqs \
  --plugin SingleLetterAA \
  --plugin HGVSIntronOffset \
  --plugin HGVSReferenceBase \
  --plugin NearestExonJB \
  --plugin NonSynonymousFilter \
  --plugin CCDSFilter \
  --plugin RankFilter \
  --plugin ReferenceQuality \
  --custom 'file='"${CLINVAR_VCF}"',short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%CLNHGVS%CLNVI%CLNACC' \
  --custom 'file='"${TOMMO_VCF}"',short_name=ToMMo,format=vcf,type=exact,coords=0,fields=AC%AN%AF%nhomalt' \
  2>&1 | tee "${OUTPUT_DIR}/vep_working.log"

EXIT_CODE=${PIPESTATUS[0]}

if [ $EXIT_CODE -eq 0 ]; then
  echo ""
  echo "✅ VCFアノテーション完了"
  echo ""

  # インデックス作成
  echo "📑 インデックス作成中..."
  tabix -p vcf "$OUTPUT_VCF"

  echo ""
  echo "================================================================"
  echo "📄 TSV変換 (全バリアント)"
  echo "================================================================"
  echo ""

  # filter_vepでTSV変換
  zcat "$OUTPUT_VCF" | \
    /usr/bin/perl ${NGS_ROOT}/tools/ensembl-vep/filter_vep \
    --format vcf \
    --output_file "${OUTPUT_TSV}" \
    --compress gzip

  echo ""
  echo "✅ TSV変換完了"
  echo ""
  echo "📊 結果:"
  echo "  VCF: $OUTPUT_VCF"
  echo "  TSV: $OUTPUT_TSV"
  echo "  Log: ${OUTPUT_DIR}/vep_working.log"
  echo ""

  echo "📈 統計情報:"
  echo "  総バリアント数: $(zcat $OUTPUT_VCF | grep -v '^#' | wc -l)"
  echo "  TSVサイズ: $(du -h $OUTPUT_TSV | cut -f1)"
  echo ""

  echo "✅ すべて完了"
else
  echo "❌ VEP実行エラー (Exit code: $EXIT_CODE)"
  exit $EXIT_CODE
fi
