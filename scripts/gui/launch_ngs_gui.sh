#!/bin/bash
#===============================================================================
# NGS Pipeline v4 GUI Launcher (Unified: Trio + Singleton)
#===============================================================================
# 起動スクリプト
#
# 使用方法:
#   ./launch_ngs_gui.sh              # メインGUIを起動
#   ./launch_ngs_gui.sh --settings   # 設定GUIのみを起動
#   ./launch_ngs_gui.sh --help       # ヘルプを表示
#
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GUI_SCRIPT="$SCRIPT_DIR/ngs_pipeline_gui.py"
SETTINGS_SCRIPT="$SCRIPT_DIR/pipeline_settings_gui.py"

# ヘルプメッセージ
show_help() {
    cat << EOF
NGS Pipeline v4 GUI Launcher

使用方法:
  ./launch_ngs_gui.sh              # メインGUIを起動
  ./launch_ngs_gui.sh --settings   # 設定GUIのみを起動
  ./launch_ngs_gui.sh --help       # このヘルプを表示

オプション:
  --settings    設定プリセットGUIを単独で起動
                (高速/安定/バランス/包括/カスタム設定を管理)
  --help        このヘルプメッセージを表示

プリセット:
  🚀 高速 (Fast)         時間優先、DeepVariantのみ、QCスキップ
  ⚖️ バランス (Balanced)  時間と精度のバランス（デフォルト）
  🛡️ 安定 (Stable)       精度重視、全QC+両バリアントコーラー
  ⚙️ カスタム (Custom)    すべての設定を自由に調整

EOF
}

# Conda環境のアクティベート（必要に応じて）
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
fi

# PyQt5がインストールされているか確認
check_pyqt5() {
    python3 -c "from PyQt5.QtWidgets import QApplication" 2>/dev/null
    if [ $? -ne 0 ]; then
        echo "PyQt5 is not installed. Installing..."
        pip install PyQt5
    fi
}

# メイン処理
case "$1" in
    --settings)
        check_pyqt5
        echo "Starting Pipeline Settings GUI..."
        echo "  🚀 高速  ⚖️ バランス  🛡️ 安定  🔬 包括  ⚙️ カスタム"
        cd "$SCRIPT_DIR"
        python3 "$SETTINGS_SCRIPT"
        ;;
    --help|-h)
        show_help
        ;;
    *)
        check_pyqt5
        echo "Starting NGS Analysis Pipeline v4 GUI..."
        echo "Modes: Trio / Singleton"
        echo "Presets: Fast / Balanced / Stable / Comprehensive / Custom"
        cd "$SCRIPT_DIR"
        python3 "$GUI_SCRIPT" "$@"
        ;;
esac
