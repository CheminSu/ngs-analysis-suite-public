#!/bin/bash
###############################################################################
# VEP GOプラグインのセットアップスクリプト
# 
# 使用方法:
#   ./setup_go_plugin.sh
#
# 機能:
#   - VEP GOプラグインをダウンロード
#   - プラグインディレクトリに配置
#   - 依存関係の確認
###############################################################################

set -euo pipefail

PLUGIN_DIR="${HOME}/.vep/Plugins"
VEP_VERSION="113"  # 使用中のVEPバージョンに合わせて変更してください

echo "========================================================================="
echo "VEP GOプラグインのセットアップ"
echo "========================================================================="
echo "プラグインディレクトリ: $PLUGIN_DIR"
echo "VEPバージョン: $VEP_VERSION"
echo ""

# プラグインディレクトリの作成
mkdir -p "$PLUGIN_DIR"

# GOプラグインのダウンロード
echo "GOプラグインをダウンロード中..."
cd "$PLUGIN_DIR"

# Ensembl VEPプラグインリポジトリからダウンロード
if [ ! -f "GO.pm" ]; then
    echo "GO.pmをダウンロード中..."
    wget -q "https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/${VEP_VERSION}/GO.pm" || {
        echo "ERROR: GOプラグインのダウンロードに失敗しました"
        echo "手動でダウンロードしてください:"
        echo "  wget https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/${VEP_VERSION}/GO.pm"
        exit 1
    }
    echo "GO.pmをダウンロードしました"
else
    echo "GO.pmは既に存在します"
fi

# プラグインの確認
if [ -f "GO.pm" ]; then
    echo ""
    echo "========================================================================="
    echo "GOプラグインのセットアップ完了"
    echo "========================================================================="
    echo "プラグインファイル: $PLUGIN_DIR/GO.pm"
    echo ""
    echo "使用方法:"
    echo "  vep --plugin GO [その他のVEPオプション]"
    echo ""
    echo "オフラインモードの場合:"
    echo "  vep --cache --offline --plugin GO --dir_plugins $PLUGIN_DIR"
    echo ""
    echo "オンラインモードの場合:"
    echo "  vep --database --plugin GO --dir_plugins $PLUGIN_DIR"
    echo ""
else
    echo "ERROR: GOプラグインのセットアップに失敗しました"
    exit 1
fi

exit 0




































































