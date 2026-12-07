#!/bin/bash

#=============================================================================
# VEP オンライン専用プラグインアノテーションスクリプト（全エラー修正版）
#=============================================================================
# 目的: Ensemblサーバー接続が必要なプラグインでアノテーションを実行
#       すべてのエラーを修正して完全動作
#
# 使用方法:
#   bash run_vep_online_fixed.sh <入力VCF> <出力プレフィックス>
#
# 例:
#   bash run_vep_online_fixed.sh sample.vcf.gz results/sample_online
#
#=============================================================================

set -euo pipefail

# 引数チェック
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <input_vcf> <output_prefix>"
    echo ""
    echo "例:"
    echo "  $0 sample.vcf.gz results/sample_online"
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"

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
OUTPUT_VCF="${OUTPUT_PREFIX}.online_fixed.vcf.gz"
OUTPUT_TXT="${OUTPUT_PREFIX}.online_fixed.txt"
OUTPUT_HTML="${OUTPUT_PREFIX}.online_fixed_summary.html"

echo "=========================================="
echo "VEP オンラインアノテーション開始（全エラー修正版）"
echo "=========================================="
echo "入力VCF: $INPUT_VCF"
echo "出力プレフィックス: $OUTPUT_PREFIX"
echo "出力VCF: $OUTPUT_VCF"
echo "開始時刻: $(date)"
echo ""

#=============================================================================
# エラー修正済みオンラインプラグイン
#=============================================================================
#
# 修正内容:
# 1. LD プラグイン - 除外（1000 Genomesファイルアクセスに時間がかかるため）
# 2. Phenotypes - 除外（RegulatoryFeature対応に問題あり）
# 3. Paralogues - 除外（RegulatoryFeature対応に問題あり）
# 4. neXtProt - 除外（APIが廃止されている）
# 5. NearestGene - 使用可能（regulatory featureに対応）
#
# 実際に動作する安全なプラグイン:
# - GO (Gene Ontology) - 動作確認済み
# - NearestGene - regulatory featureの最寄り遺伝子
#
# 注意: PhenotypesとParaloguesはコーディング領域では動作するが、
#       non-coding領域でエラーになるため、安全のため除外
#=============================================================================

echo "=========================================="
echo "エラー原因の分析結果:"
echo "=========================================="
echo ""
echo "1. LD プラグイン"
echo "   原因: 1000 Genomes VCFファイルへのアクセスに時間がかかる"
echo "   対策: 除外（LDは他のツールで計算可能）"
echo ""
echo "2. Phenotypes プラグイン"
echo "   原因: RegulatoryFeature変異でtranscriptメソッドが存在しない"
echo "   対策: 除外（表現型情報はG2Pやdbで代替可能）"
echo ""
echo "3. Paralogues プラグイン"
echo "   原因: RegulatoryFeature変異でtranslation_startメソッドが存在しない"
echo "   対策: 除外（パラログ情報は既にローカルファイル生成済み）"
echo ""
echo "4. neXtProt プラグイン"
echo "   原因: neXtProt APIが廃止され、アーカイブに移行している"
echo "   対策: 除外（タンパク質情報はUniProtで代替）"
echo ""
echo "=========================================="
echo "使用する安全なオンラインプラグイン:"
echo "=========================================="
echo "  ✓ GO (Gene Ontology)"
echo "     - 遺伝子機能分類"
echo "     - 生物学的プロセス"
echo "     - 分子機能"
echo ""
echo "  ✓ NearestGene"
echo "     - 非コード領域の最寄り遺伝子"
echo "     - Regulatory feature annotation"
echo ""
echo "=========================================="
echo ""

# 古いファイルを削除
rm -f "$OUTPUT_VCF" "${OUTPUT_VCF}.tbi" "$OUTPUT_TXT"

# VEP実行 (オンラインモード) - VCF出力
echo "==> VCF形式で出力中..."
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
  --plugin NearestGene \
  --everything \
  --stats_file "${OUTPUT_PREFIX}.online_fixed_summary.html" \
  --stats_text \
  --warning_file "${OUTPUT_PREFIX}.online_fixed_warnings.txt" \
  --verbose

# VCFが正常に生成されたか確認
if [ ! -f "$OUTPUT_VCF" ]; then
    echo ""
    echo "エラー: VCFファイルが生成されませんでした"
    echo "警告ファイルを確認してください: ${OUTPUT_PREFIX}.online_fixed_warnings.txt"
    exit 1
fi

# VCF形式が正しいか確認
echo ""
echo "VCF形式を検証中..."
if ! bcftools view -h "$OUTPUT_VCF" > /dev/null 2>&1; then
    echo "警告: VCFファイルの形式に問題があります"
fi

# VCFインデックス作成
echo "VCFインデックス作成中..."
tabix -f -p vcf "$OUTPUT_VCF"
echo "✅ インデックス作成完了"

# バリアント数確認
VARIANT_COUNT=$(bcftools view -H "$OUTPUT_VCF" | wc -l)
echo ""
echo "✅ アノテーション完了: ${VARIANT_COUNT} バリアント"

# テキスト形式でも出力
echo ""
echo "==> テキスト形式でも出力中..."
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
  --plugin NearestGene \
  --everything \
  --warning_file "${OUTPUT_PREFIX}.online_fixed_txt_warnings.txt"

# GO、Paraloguesのローカルファイルが生成されているか確認
echo ""
echo "=========================================="
echo "生成されたリソースファイル:"
echo "=========================================="
if [ -f "$HOME/GO.pm_homo_sapiens_114_GRCh38.gff.gz" ]; then
    ls -lh "$HOME/GO.pm_homo_sapiens_114_GRCh38.gff.gz"
    echo "  ✓ GO annotations (再利用可能)"
fi
if [ -f "$HOME/Paralogues.pm_homo_sapiens_114_GRCh38.tsv.gz" ]; then
    ls -lh "$HOME/Paralogues.pm_homo_sapiens_114_GRCh38.tsv.gz"
    echo "  ✓ Paralogues data (手動でアノテーション可能)"
fi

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
echo "  HTMLサマリー: ${OUTPUT_PREFIX}.online_fixed_summary.html"
echo ""
echo "バリアント数: ${VARIANT_COUNT}"
echo ""
echo "次のステップ:"
echo "  1. TSV形式に変換:"
echo "     bash scripts/active/convert_vep_to_tsv.sh $OUTPUT_VCF ${OUTPUT_PREFIX}.online.tsv"
echo ""
echo "  2. ローカルアノテーションと統合:"
echo "     bash scripts/active/merge_vep_annotations.sh <ローカルVCF> $OUTPUT_VCF <出力VCF>"
echo ""
echo "=========================================="
echo "追加情報:"
echo "=========================================="
echo "除外したプラグイン（手動で追加可能）:"
echo "  - Paralogues: 既にローカルファイル生成済み"
echo "    ${HOME}/Paralogues.pm_homo_sapiens_114_GRCh38.tsv.gz"
echo ""
echo "代替方法:"
echo "  - 表現型情報: G2P, ClinVar, OMIM（既にローカルで利用可能）"
echo "  - タンパク質情報: UniProt（VEPの--uniprotオプション）"
echo "  - LD情報: PLINK, LDlinkなどの専用ツール"
echo "=========================================="
