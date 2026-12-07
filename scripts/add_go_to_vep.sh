#!/bin/bash
###############################################################################
# VEPにGOアノテーションを追加するスクリプト
# 
# 使用方法:
#   ./add_go_to_vep.sh <input_vcf> <output_prefix>
#
# 機能:
#   - VEPのGOプラグインを使用してGOアノテーションを追加
#   - 既存のVEP出力にGO情報を追加
#   - オフライン/オンライン両方に対応
###############################################################################

set -euo pipefail

# 引数チェック
if [ "$#" -lt 2 ]; then
    cat << EOF
使用方法: $0 <input_vcf> <output_prefix> [--online]

引数:
  input_vcf      入力VCFファイル（既にVEPアノテーション済みでも可）
  output_prefix  出力ファイルのプレフィックス
  --online       オンラインデータベースを使用（オプション、デフォルトはオフライン）

例:
  $0 sample.vcf.gz results/sample01_go
  $0 sample.vcf.gz results/sample01_go --online

EOF
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"
USE_ONLINE="${3:-}"

# 設定
VEP_BIN="/home/user/NGS/tools/ensembl-vep/vep"
CACHE_DIR="${HOME}/.vep"
PLUGIN_DIR="${HOME}/.vep/Plugins"
REF_GENOME="/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# Conda環境のアクティベート
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env || {
    echo "ERROR: VEP環境のアクティベートに失敗しました"
    exit 1
}

echo "========================================================================="
echo "VEP GOアノテーション追加"
echo "========================================================================="
echo "入力VCF:  $INPUT_VCF"
echo "出力:     ${OUTPUT_PREFIX}.go.vcf.gz"
echo "モード:   ${USE_ONLINE:+オンライン}${USE_ONLINE:-オフライン}"
echo "開始時刻: $(date)"
echo ""

# 出力ファイル
OUTPUT_VCF="${OUTPUT_PREFIX}.go.vcf"
OUTPUT_HTML="${OUTPUT_PREFIX}.go_stats.html"
OUTPUT_WARNINGS="${OUTPUT_PREFIX}.go_warnings.txt"

# VEPコマンドの構築
VEP_CMD=(
    "$VEP_BIN"
    --input_file "$INPUT_VCF"
    --output_file "$OUTPUT_VCF"
    --vcf
    --compress_output bgzip
    --force_overwrite
    --stats_file "$OUTPUT_HTML"
    --warning_file "$OUTPUT_WARNINGS"
    --assembly GRCh38
    --species homo_sapiens
    --fork 8
    --buffer_size 5000
    --pick
    --symbol
    --canonical
    --gene_phenotype
    --ccds
    --uniprot
    --tsl
    --appris
    --biotype
    --af
    --af_gnomade
    --af_gnomadg
    --max_af
    --pubmed
    --var_synonyms
    --variant_class
    --sift b
    --polyphen b
    --check_existing
)

# オフライン/オンラインモードの選択
if [ "$USE_ONLINE" = "--online" ]; then
    echo "オンラインモード: Ensemblデータベースを使用"
    VEP_CMD+=(
        --database
        --host ensembldb.ensembl.org
        --port 3306
        --user anonymous
    )
else
    echo "オフラインモード: ローカルキャッシュを使用"
    VEP_CMD+=(
        --cache
        --offline
        --dir_cache "$CACHE_DIR"
        --fasta "$REF_GENOME"
    )
fi

# GOプラグインの追加
if [ -d "$PLUGIN_DIR" ]; then
    VEP_CMD+=(
        --dir_plugins "$PLUGIN_DIR"
        --plugin GO
    )
    echo "GOプラグイン: $PLUGIN_DIR から読み込み"
else
    echo "WARNING: プラグインディレクトリが見つかりません: $PLUGIN_DIR"
    echo "GOプラグインをスキップします"
fi

# VEPの実行
echo ""
echo "VEPを実行中..."
echo "コマンド: ${VEP_CMD[*]}"
echo ""

if "${VEP_CMD[@]}"; then
    echo ""
    echo "========================================================================="
    echo "VEP GOアノテーション完了"
    echo "========================================================================="
    echo "出力VCF: ${OUTPUT_VCF}.gz"
    echo "統計HTML: $OUTPUT_HTML"
    echo "警告ログ: $OUTPUT_WARNINGS"
    echo "終了時刻: $(date)"
    echo ""
    
    # VCFインデックスの作成
    if [ -f "${OUTPUT_VCF}.gz" ]; then
        echo "VCFインデックスを作成中..."
        tabix -p vcf "${OUTPUT_VCF}.gz"
        echo "完了!"
    fi
else
    echo ""
    echo "ERROR: VEPの実行に失敗しました"
    exit 1
fi

exit 0




































































