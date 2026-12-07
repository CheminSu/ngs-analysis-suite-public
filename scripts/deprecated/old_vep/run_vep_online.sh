#!/bin/bash

#=============================================================================
# VEP オンライン専用プラグインアノテーションスクリプト
#=============================================================================
# 目的: Ensemblサーバー接続が必要なプラグインでアノテーションを実行
#
# 使用方法:
#   bash run_vep_online.sh <入力VCF> <出力プレフィックス> [オプション]
#
# 例:
#   bash run_vep_online.sh sample.vcf.gz results/sample_online
#
#=============================================================================

set -euo pipefail

# 引数チェック
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <input_vcf> <output_prefix> [options]"
    echo ""
    echo "例:"
    echo "  $0 sample.vcf.gz results/sample_online"
    echo "  $0 sample.vcf.gz results/sample_online --fork 4"
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"
shift 2
EXTRA_OPTS="$@"

# ファイル存在確認
if [ ! -f "$INPUT_VCF" ]; then
    echo "エラー: 入力VCFファイルが見つかりません: $INPUT_VCF"
    exit 1
fi

# 出力ディレクトリ作成
OUTPUT_DIR=$(dirname "$OUTPUT_PREFIX")
mkdir -p "$OUTPUT_DIR"

# VEPパス
VEP_DIR="/home/user/NGS/tools/ensembl-vep"
VEP_BIN="$VEP_DIR/vep"

# 参照ゲノム
REFERENCE_FASTA="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# 出力ファイル
OUTPUT_VCF="${OUTPUT_PREFIX}.online.vcf.gz"
OUTPUT_TXT="${OUTPUT_PREFIX}.online.txt"
OUTPUT_HTML="${OUTPUT_PREFIX}.online_summary.html"

echo "=========================================="
echo "VEP オンラインアノテーション開始"
echo "=========================================="
echo "入力VCF: $INPUT_VCF"
echo "出力プレフィックス: $OUTPUT_PREFIX"
echo "出力VCF: $OUTPUT_VCF"
echo "開始時刻: $(date)"
echo ""

#=============================================================================
# オンライン専用プラグイン一覧
#=============================================================================
# これらのプラグインはEnsemblデータベース接続が必要
#
# 1. GO - Gene Ontology annotations (GFF生成)
# 2. Phenotypes - Phenotype annotations (GVF生成)
# 3. Paralogues - Paralogue information
# 4. neXtProt - neXtProt protein annotations
# 5. LD - Linkage Disequilibrium calculations
# 6. NearestGene - Nearest gene to regulatory features
#
# 注意: SameCodon, RefSeqHGVSも接続必要だが、問題が多いため除外
#=============================================================================

echo "オンラインアノテーション実行中..."
echo "使用するプラグイン:"
echo "  - GO (Gene Ontology)"
echo "  - Phenotypes"
echo "  - Paralogues"
echo "  - neXtProt"
echo "  - LD (Linkage Disequilibrium)"
echo "  - NearestGene"
echo ""

# VEP実行 (オンラインモード)
perl "$VEP_BIN" \
  -i "$INPUT_VCF" \
  -o "$OUTPUT_VCF" \
  --vcf \
  --compress_output bgzip \
  --force_overwrite \
  --species homo_sapiens \
  --assembly GRCh38 \
  --fasta "$REFERENCE_FASTA" \
  --fork 4 \
  --buffer_size 5000 \
  --database \
  --host ensembldb.ensembl.org \
  --port 3306 \
  --user anonymous \
  --plugin GO \
  --plugin Phenotypes \
  --plugin Paralogues \
  --plugin neXtProt \
  --plugin LD \
  --plugin NearestGene \
  --everything \
  --stats_file "${OUTPUT_PREFIX}.online_summary.html" \
  --stats_text \
  --warning_file "${OUTPUT_PREFIX}.online_warnings.txt" \
  $EXTRA_OPTS

# VCFインデックス作成
if [ -f "$OUTPUT_VCF" ]; then
    echo ""
    echo "VCFインデックス作成中..."
    tabix -p vcf "$OUTPUT_VCF"
    echo "✅ インデックス作成完了"
fi

# テキスト形式でも出力
echo ""
echo "テキスト形式でも出力中..."
perl "$VEP_BIN" \
  -i "$INPUT_VCF" \
  -o "$OUTPUT_TXT" \
  --tab \
  --force_overwrite \
  --species homo_sapiens \
  --assembly GRCh38 \
  --fasta "$REFERENCE_FASTA" \
  --fork 4 \
  --buffer_size 5000 \
  --database \
  --host ensembldb.ensembl.org \
  --port 3306 \
  --user anonymous \
  --plugin GO \
  --plugin Phenotypes \
  --plugin Paralogues \
  --plugin neXtProt \
  --plugin LD \
  --plugin NearestGene \
  --everything \
  --warning_file "${OUTPUT_PREFIX}.online_txt_warnings.txt" \
  $EXTRA_OPTS

echo ""
echo "=========================================="
echo "オンラインアノテーション完了"
echo "=========================================="
echo "終了時刻: $(date)"
echo ""
echo "出力ファイル:"
echo "  VCF: $OUTPUT_VCF"
echo "  VCF index: ${OUTPUT_VCF}.tbi"
echo "  テキスト: $OUTPUT_TXT"
echo "  HTMLサマリー: $OUTPUT_HTML"
echo ""
echo "次のステップ:"
echo "  ローカルアノテーションと統合する場合:"
echo "  bash scripts/active/merge_vep_annotations.sh \\"
echo "    <ローカルVCF> $OUTPUT_VCF <出力VCF>"
echo ""
