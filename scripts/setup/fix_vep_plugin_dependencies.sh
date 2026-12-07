#!/bin/bash
###############################################################################
# VEP プラグイン依存関係修正スクリプト
# 失敗したプラグインの原因を解決
###############################################################################

set -euo pipefail

echo "================================================================"
echo "🔧 VEP プラグイン依存関係修正"
echo "================================================================"
echo ""

# 1. Perlモジュールのインストール
echo "📦 1. Perlモジュールのインストール"
echo "-----------------------------------"

# Text::CSV (G2P, FlagLRGで必要)
echo "Installing Text::CSV..."
sudo cpan -i Text::CSV

# Math::CDF (Carolで必要)
echo "Installing Math::CDF..."
sudo cpan -i Math::CDF

# Bio::DB::BigFile (Conservationで必要)
echo "Installing Bio::DB::BigFile..."
sudo cpan -i Bio::DB::BigFile

# GD (Drawで必要)
echo "Installing GD..."
sudo apt-get update && sudo apt-get install -y libgd-perl

echo ""
echo "✅ Perlモジュールインストール完了"
echo ""

# 2. gnomAD constraint metricsファイルの修正
echo "📊 2. gnomAD制約メトリクスファイルの修正"
echo "-----------------------------------"

GNOMAD_DIR="${HOME}/.vep/gnomAD"
GNOMAD_FILE="${GNOMAD_DIR}/gnomad.v4.1.constraint_metrics.tsv"

if [ -f "$GNOMAD_FILE" ]; then
    echo "gnomAD constraint metricsファイルが存在します"

    # tabixインデックス作成（BGZIPで圧縮してから）
    if [ ! -f "${GNOMAD_FILE}.gz" ]; then
        echo "BGZIPで圧縮中..."
        bgzip -c "$GNOMAD_FILE" > "${GNOMAD_FILE}.gz"
    fi

    # tabixインデックス作成
    if [ ! -f "${GNOMAD_FILE}.gz.tbi" ]; then
        echo "Tabixインデックス作成中..."
        # gene列(1列目)、start列(2列目)、end列(2列目)でインデックス
        tabix -s 1 -b 2 -e 2 -c g "${GNOMAD_FILE}.gz" || echo "WARNING: tabixインデックス作成に失敗"
    fi
else
    echo "WARNING: gnomAD constraint metricsファイルが見つかりません"
fi

echo ""

# 3. 不足しているデータファイルのダウンロード
echo "💾 3. 不足しているデータファイルのダウンロード"
echo "-----------------------------------"

ANNOTATION_DIR="/home/user/NGS/work/annotation"
mkdir -p "$ANNOTATION_DIR"

# LoFtool scores
echo "LoFtool scores..."
LOFTOOL_DIR="${HOME}/.vep/Plugins"
if [ ! -f "${LOFTOOL_DIR}/LoFtool_scores.txt" ]; then
    wget -P "$LOFTOOL_DIR" https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/114/LoFtool_scores.txt || echo "WARNING: LoFtool download failed"
fi

# UTRAnnotator uORF file
echo "UTRAnnotator uORF file..."
UTRANNOTATOR_DIR="${HOME}/.vep/UTRAnnotator"
mkdir -p "$UTRANNOTATOR_DIR"
if [ ! -f "${UTRANNOTATOR_DIR}/uORF_starts_ends_GRCh38_PUBLIC.txt" ]; then
    wget -P "$UTRANNOTATOR_DIR" https://raw.githubusercontent.com/Ensembl/UTRannotator/master/uORF_starts_ends_GRCh38_PUBLIC.txt || echo "WARNING: uORF download failed"
fi

echo ""
echo "✅ データファイルダウンロード完了"
echo ""

# 4. オプショナル：大容量データファイルのダウンロード（ユーザー確認）
echo "📁 4. 大容量データファイル (オプショナル)"
echo "-----------------------------------"
echo "以下のデータベースは非常に大きいため、自動ダウンロードしません："
echo "  - CADD (whole genome): ~80GB"
echo "  - REVEL: ~1GB"
echo "  - dbscSNV: ~1GB"
echo "  - ClinPred: データベース要確認"
echo "  - EVE, CAPICE, VARITY, MPC: データベース要確認"
echo ""
echo "必要に応じて手動でダウンロードしてください。"
echo ""

# 5. オフラインモード非対応プラグインのリスト
echo "⚠️  5. オフラインモード非対応プラグイン"
echo "-----------------------------------"
echo "以下のプラグインは --offline モードでは使用できません："
echo "  - GO (Ensembl database接続必要)"
echo "  - Phenotypes (Ensembl database接続必要)"
echo "  - Paralogues (Ensembl database接続必要)"
echo "  - neXtProt (Ensembl database接続必要)"
echo "  - RefSeqHGVS (Ensembl database接続必要)"
echo "  - SameCodon (Ensembl database接続必要)"
echo "  - LD (Ensembl database接続必要)"
echo "  - NearestGene (Ensembl database接続必要)"
echo "  - GXA (API変更により非機能)"
echo ""

# 6. 外部ツール必要プラグインのリスト
echo "🔧 6. 外部ツール必要プラグイン"
echo "-----------------------------------"
echo "以下のプラグインは外部ツールのインストールが必要です："
echo "  - FATHMM: Python2 + FATHMMスクリプト"
echo "  - PON_P2: Pythonスクリプト"
echo "  - GeneSplicer: genesplicerバイナリ"
echo ""

echo "================================================================"
echo "✅ 依存関係修正完了"
echo "================================================================"
echo ""
echo "次のステップ:"
echo "1. 動作確認: bash /home/user/NGS/scripts/active/run_vep_working_plugins.sh"
echo "2. 大容量データが必要な場合は手動でダウンロード"
echo "3. オンラインモードが必要なプラグインはVEPを --database オプション付きで実行"
echo ""
