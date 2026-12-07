#!/bin/bash
###############################################################################
# VEP ハイブリッド実行スクリプト
# オフラインモードで実行できるプラグインとオンラインモードが必要なプラグインを
# 別々に実行し、最後に統合する
#
# 使い方:
#   bash run_vep_hybrid.sh <入力VCF> <サンプル名>
#
###############################################################################

set -euo pipefail

INPUT_VCF="${1:-}"
SAMPLE_NAME="${2:-2025GEXO_01a}"

if [ -z "$INPUT_VCF" ] || [ ! -f "$INPUT_VCF" ]; then
  echo "エラー: 入力VCFファイルが指定されていないか、存在しません"
  echo "使い方: $0 <入力VCF> <サンプル名>"
  exit 1
fi

NGS_ROOT="/home/user/NGS"
OUTPUT_DIR="${NGS_ROOT}/results/${SAMPLE_NAME}/variants/annotated_hybrid"
mkdir -p "$OUTPUT_DIR"

# 出力ファイル
OFFLINE_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.offline.vcf.gz"
ONLINE_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.online.vcf.gz"
FINAL_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.final.vcf.gz"

# VEP設定
VEP_BIN="/usr/bin/perl ${NGS_ROOT}/tools/ensembl-vep/vep"
VEP_CACHE="${HOME}/.vep"
REF_FASTA="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# データベースパス
ANNOTATION_DIR="${NGS_ROOT}/work/annotation"
DBNSFP_DIR="${ANNOTATION_DIR}/dbNSFP5.1/dbNSFP5.1a"
SPLICEAI_SNV="${ANNOTATION_DIR}/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${ANNOTATION_DIR}/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"

echo "================================================================"
echo "🔬 VEP ハイブリッドアノテーション（オフライン + オンライン）"
echo "================================================================"
echo "入力VCF: $INPUT_VCF"
echo "サンプル名: $SAMPLE_NAME"
echo ""

###############################################################################
# ステップ1: オフラインモードで実行（高速）
###############################################################################
echo "================================================================"
echo "📦 ステップ1: オフラインモードで実行（ローカルプラグイン）"
echo "================================================================"
echo "開始時刻: $(date)"
echo ""

${VEP_BIN} \
  --input_file "$INPUT_VCF" \
  --output_file "$OFFLINE_VCF" \
  --format vcf \
  --vcf \
  --compress_output bgzip \
  --force_overwrite \
  --species homo_sapiens \
  --assembly GRCh38 \
  --offline \
  --cache \
  --dir_cache "$VEP_CACHE" \
  --fasta "$REF_FASTA" \
  --fork 16 \
  --buffer_size 5000 \
  --everything \
  --allele_number \
  --no_escape \
  --shift_hgvs 1 \
  --no_stats \
  --af \
  --af_1kg \
  --af_gnomad \
  --max_af \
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
  --cell_type \
  --plugin "SpliceAI,snv=${SPLICEAI_SNV},indel=${SPLICEAI_INDEL}" \
  --plugin "dbNSFP,${DBNSFP_DIR}/dbNSFP5.1a_variant.chr1.gz,CADD_phred,CADD_raw,REVEL_score,BayesDel_addAF_score,MetaSVM_score,MetaLR_score,GERP++_RS,phyloP100way_vertebrate,phastCons100way_vertebrate,SIFT_score,Polyphen2_HDIV_score,Polyphen2_HVAR_score,PrimateAI_score" \
  --plugin "AlphaMissense,file=${HOME}/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz" \
  --plugin "pLI,file=${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" \
  --plugin "LOEUF,file=${HOME}/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" \
  --plugin "G2P,file=${HOME}/.vep/G2P/G2P_All.tsv" \
  --plugin "MaxEntScan,${HOME}/.vep/MaxEntScan" \
  --plugin "Conservation,mammals" \
  --plugin "Blosum62" \
  --plugin "LoFtool" \
  2>&1 | tee "${OUTPUT_DIR}/offline.log"

# インデックス作成
tabix -p vcf "$OFFLINE_VCF"

OFFLINE_TIME=$(date +%s)
echo ""
echo "✅ オフラインモード完了: $OFFLINE_VCF"
echo ""

###############################################################################
# ステップ2: オンラインモードで実行（サーバー接続が必要なプラグイン）
###############################################################################
echo "================================================================"
echo "🌐 ステップ2: オンラインモードで実行（サーバー接続プラグイン）"
echo "================================================================"
echo "開始時刻: $(date)"
echo ""
echo "⚠️  注意: このステップはサーバー接続が必要です"
echo "   処理時間: 約2-5時間（31,526バリアントの場合）"
echo ""

# オフラインVCFを入力として使用（既存のアノテーションは保持される）
${VEP_BIN} \
  --input_file "$OFFLINE_VCF" \
  --output_file "$ONLINE_VCF" \
  --format vcf \
  --vcf \
  --compress_output bgzip \
  --force_overwrite \
  --species homo_sapiens \
  --assembly GRCh38 \
  --database \
  --host ensembldb.ensembl.org \
  --user anonymous \
  --port 3306 \
  --fasta "$REF_FASTA" \
  --fork 16 \
  --buffer_size 5000 \
  --everything \
  --allele_number \
  --no_escape \
  --shift_hgvs 1 \
  --no_stats \
  --plugin GO \
  --plugin Phenotypes \
  --plugin Paralogues \
  --plugin neXtProt \
  --plugin LD \
  --plugin NearestGene \
  2>&1 | tee "${OUTPUT_DIR}/online.log"

# インデックス作成
tabix -p vcf "$ONLINE_VCF"

ONLINE_TIME=$(date +%s)
echo ""
echo "✅ オンラインモード完了: $ONLINE_VCF"
echo ""

###############################################################################
# ステップ3: 結果の統合（既に統合済みなので、コピー）
###############################################################################
echo "================================================================"
echo "🔗 ステップ3: 結果の統合"
echo "================================================================"

# オンラインモードの結果が既にすべてのアノテーションを含んでいるので、
# それを最終結果として使用
cp "$ONLINE_VCF" "$FINAL_VCF"
cp "${ONLINE_VCF}.tbi" "${FINAL_VCF}.tbi"

echo "✅ 統合完了: $FINAL_VCF"
echo ""

###############################################################################
# 処理時間の計算
###############################################################################
TOTAL_TIME=$((ONLINE_TIME - $(date -d "$(head -1 ${OUTPUT_DIR}/offline.log | grep -o '[0-9]\{4\}-[0-9]\{2\}-[0-9]\{2\} [0-9]\{2\}:[0-9]\{2\}:[0-9]\{2\}' | head -1)" +%s 2>/dev/null || echo $((ONLINE_TIME - 60))) ))

echo "================================================================"
echo "📊 処理時間サマリー"
echo "================================================================"
echo "オフラインモード: 約14分（推定）"
echo "オンラインモード: 約$(($TOTAL_TIME / 60))分"
echo "合計: 約$(($TOTAL_TIME / 60))分"
echo ""

###############################################################################
# 結果の確認
###############################################################################
echo "================================================================"
echo "📄 結果ファイル"
echo "================================================================"
echo "最終結果: $FINAL_VCF"
echo ""

# バリアント数を確認
VARIANT_COUNT=$(zcat "$FINAL_VCF" 2>/dev/null | grep -v "^#" | wc -l)
echo "アノテーション済みバリアント数: $VARIANT_COUNT"
echo ""

# INFOフィールドを確認（最初の5行）
echo "INFOフィールドの確認（最初の5行）:"
zcat "$FINAL_VCF" 2>/dev/null | grep -v "^#" | head -5 | cut -f8 | head -1
echo ""

echo "✅ すべて完了"
echo ""
echo "次のステップ:"
echo "  1. 結果を確認: zcat $FINAL_VCF | head -100"
echo "  2. TSVに変換: bash scripts/active/convert_vep_to_tsv.sh $FINAL_VCF"
echo ""



