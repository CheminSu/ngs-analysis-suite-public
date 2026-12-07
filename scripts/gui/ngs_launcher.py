#!/usr/bin/env python3
"""
NGS Analysis Suite - Unified Launcher
=======================================
統合NGS解析ランチャー

全てのNGS解析ツールを統合したメインエントリーポイント
"""

import sys
import os
from pathlib import Path

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QPushButton, QFrame, QGridLayout,
    QScrollArea, QStatusBar, QMessageBox, QStackedWidget,
    QListWidget, QListWidgetItem, QSplitter, QAction, QMenu
)
from PyQt5.QtCore import Qt, QSize
from PyQt5.QtGui import QFont, QIcon, QPalette, QColor

# ローカルモジュール
sys.path.insert(0, str(Path(__file__).parent))
from core.config import NGSConfig, get_config


class ToolCard(QFrame):
    """ツールカード - ランチャーのツール選択用"""

    def __init__(self, name: str, description: str, icon: str = None,
                 color: str = "#3498db", parent=None):
        super().__init__(parent)
        self.tool_name = name
        self.color = color
        self.setup_ui(name, description, icon)
        self.setMinimumSize(250, 120)
        self.setMaximumSize(350, 180)
        self.setFrameStyle(QFrame.Box | QFrame.Raised)
        self.setCursor(Qt.PointingHandCursor)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setAccessibleName(name)
        self.setAccessibleDescription(description)
        self.setToolTip(f"{name}\n{description}")

    def _wcag_text_color(self):
        """WCAG AA準拠テキスト色を返す（明るい色は暗くする）"""
        c = self.color.lstrip('#')
        r, g, b = int(c[0:2], 16), int(c[2:4], 16), int(c[4:6], 16)
        lum = 0.299 * r + 0.587 * g + 0.114 * b
        if lum > 160:
            r, g, b = int(r * 0.4), int(g * 0.4), int(b * 0.4)
            return f"#{r:02x}{g:02x}{b:02x}"
        return self.color

    def setup_ui(self, name, description, icon):
        layout = QVBoxLayout(self)

        # タイトル（WCAG AA準拠コントラスト）
        title = QLabel(name)
        title.setFont(QFont("Arial", 14, QFont.Bold))
        title.setStyleSheet(f"color: {self._wcag_text_color()};")
        layout.addWidget(title)

        # 説明
        desc = QLabel(description)
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #555555; font-size: 11px;")
        layout.addWidget(desc)

        layout.addStretch()

        self.setStyleSheet(self._style_sheet(focused=False))

    def mousePressEvent(self, event):
        if event.button() == Qt.LeftButton:
            self._activate_tool()

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key_Return, Qt.Key_Enter, Qt.Key_Space):
            self._activate_tool()
        else:
            super().keyPressEvent(event)

    def focusInEvent(self, event):
        super().focusInEvent(event)
        self.setStyleSheet(self._style_sheet(focused=True))

    def focusOutEvent(self, event):
        super().focusOutEvent(event)
        self.setStyleSheet(self._style_sheet(focused=False))

    def _activate_tool(self):
        """ツールをアクティベートする"""
        window = self.window()
        if hasattr(window, 'launch_tool'):
            window.launch_tool(self.tool_name)

    def _style_sheet(self, focused=False):
        border_width = "3px" if focused else "2px"
        bg_color = "#eaf2f8" if focused else "white"
        return f"""
            ToolCard {{
                background-color: {bg_color};
                border: {border_width} solid {self.color};
                border-radius: 8px;
                padding: 10px;
            }}
            ToolCard:hover {{
                background-color: #f8f9fa;
                border-width: 3px;
            }}
        """


class NGSLauncher(QMainWindow):
    """NGS Analysis Suite - メインランチャー"""

    TOOLS = {
        'trio_pipeline': {
            'name': 'NGS Pipeline v6 (Trio/Singleton)',
            'description': 'DeepVariant + GATK v6パイプライン\nTrio/Singleton統合 | Hardware設定 | Step 1-13詳細表示',
            'color': '#0072B2',
            'module': 'ngs_pipeline_gui',
            'class': 'NGSPipelineGUI'
        },
        'clinical_minimal': {
            'name': 'Clinical Minimal',
            'description': '臨床ミニマムモード\nDV + VEP + ClinVar P/LP + ACMG SF + Slivar',
            'color': '#D55E00',
            'module': 'ngs_pipeline_gui',
            'class': 'NGSPipelineGUI',
            'preset': 'clinical_minimal'
        },
        'family_analysis': {
            'name': 'Family Analysis',
            'description': '家族関係性解析・Somalier/Peddy\nメンデル遺伝エラー検出',
            'color': '#009E73',
            'module': 'family_analysis_gui',
            'class': 'FamilyAnalysisGUI'
        },
        'cnv_analysis': {
            'name': 'CNV Analysis',
            'description': 'CNVkit / GATK gCNV\nコピー数変異解析',
            'color': '#CC79A7',
            'module': 'cnv_analysis_gui',
            'class': 'CNVAnalysisGUI'
        },
        'sv_analysis': {
            'name': 'SV Analysis',
            'description': 'Manta / Delly / SURVIVOR\n構造変異検出・統合',
            'color': '#E69F00',
            'module': 'sv_analysis_gui',
            'class': 'SVAnalysisGUI'
        },
        'repeat_me': {
            'name': 'Repeat/ME Analysis',
            'description': 'ExpansionHunter / MEGAnE\nリピート伸長・移動因子解析',
            'color': '#56B4E9',
            'module': 'repeat_me_gui',
            'class': 'RepeatMEGUI'
        },
        'ped_creator': {
            'name': 'PED Creator',
            'description': 'PEDファイル作成・編集\n家系図エディタ',
            'color': '#F0E442',
            'module': 'ped_creator_gui',
            'class': 'PedCreatorGUI'
        },
        'result_summary': {
            'name': 'Result Summary',
            'description': '結果サマリービューア\nClinVar P/LP | High Damage | Exomiser TOP10',
            'color': '#767676',
            'module': 'result_summary_gui',
            'class': 'ResultSummaryGUI'
        },
        'reanalysis': {
            'name': '再解析 (Reanalysis)',
            'description': '未診断例を最新DBで再解析\n既存VCF→再アノテ・再優先(vcfモード, 再アライメント不要)',
            'color': '#16A085',
            'script': 'reanalysis_gui.py'   # PyQt: launch as separate process
        },
        'column_selector': {
            'name': 'Excel Column Selector',
            'description': 'Excelカラム選択・再生成\nカラム説明付き | Tier別 | ソート可能',
            'color': '#2ECC71',
            'module': 'column_selector_gui',
            'class': 'ColumnSelectorGUI'
        },
        'singleton_v2': {
            'name': 'Singleton Pipeline v2',
            'description': 'シングルトン特化パイプライン\nSNV(DV+GATK) | CNV(gCNV+ClinCNV 100ref) | Exomiser | ME(SCRAMble) | Repeat | mtDNA | PromoterAI',
            'color': '#00b4d8',
            'module': 'singleton_v2_gui',
            'class': 'SingletonV2GUI'
        },
        'advanced_analysis': {
            'name': 'Advanced Analysis',
            'description': '発達時期×組織×isoform 対応アノテーション\nMANE/APPRIS | GTEx | BrainSpan | evodevo | onset整合 → relevance score',
            'color': '#6c3483',
            'script': 'advanced_analysis_gui.py'   # PyQt: launch as separate process
        },
        'settings': {
            'name': 'Settings',
            'description': '環境設定・パス設定\nリソース設定',
            'color': '#000000',
            'module': 'env_settings_dialog',
            'class': 'EnvironmentSettingsDialog'
        },
        'repo_sync': {
            'name': 'GitHub同期',
            'description': 'GitHubリポジトリ ⇄ ローカル同期\ngit pull → repoをローカルへ反映',
            'color': '#6e5494',
            'script': 'repo_sync_gui.py'   # Tkinter GUI: launch as separate process
        },
        'hardware_detect': {
            'name': 'ハードウェア検出',
            'description': 'CPU/メモリ/GPU を検出\nconf/hardware.config を生成（別ハード適応）',
            'color': '#0072B2',
            'script': 'hardware_detect_gui.py'   # PyQt: launch as separate process
        }
    }

    def __init__(self):
        super().__init__()
        self.config = get_config()
        self.tool_windows = {}
        self.setup_ui()
        self.setup_menu()
        self.setup_style()

    def setup_ui(self):
        """UIをセットアップ"""
        self.setWindowTitle("NGS Analysis Suite v2.0")
        self.setMinimumSize(1000, 700)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # ヘッダー
        header = QFrame()
        header.setStyleSheet("""
            QFrame {
                background-color: #2c3e50;
                border-radius: 10px;
                padding: 20px;
            }
        """)
        header_layout = QVBoxLayout(header)

        title = QLabel("NGS Analysis Suite")
        title.setFont(QFont("Arial", 28, QFont.Bold))
        title.setStyleSheet("color: white;")
        title.setAlignment(Qt.AlignCenter)
        header_layout.addWidget(title)

        subtitle = QLabel("Integrated Next-Generation Sequencing Analysis Platform")
        subtitle.setStyleSheet("color: #bdc3c7; font-size: 14px;")
        subtitle.setAlignment(Qt.AlignCenter)
        header_layout.addWidget(subtitle)

        main_layout.addWidget(header)

        # ツールグリッド
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        tools_container = QWidget()
        tools_layout = QVBoxLayout(tools_container)

        # カテゴリ: バリアント解析
        variant_group = QGroupBox("バリアント解析")
        variant_group.setStyleSheet(self._group_style())
        variant_layout = QHBoxLayout(variant_group)

        for tool_id in ['singleton_v2', 'trio_pipeline', 'clinical_minimal', 'family_analysis', 'advanced_analysis']:
            tool = self.TOOLS[tool_id]
            card = ToolCard(tool['name'], tool['description'], color=tool['color'], parent=self)
            card.tool_name = tool_id
            variant_layout.addWidget(card)

        variant_layout.addStretch()
        tools_layout.addWidget(variant_group)

        # カテゴリ: 構造変異・CNV
        sv_group = QGroupBox("構造変異 / CNV解析")
        sv_group.setStyleSheet(self._group_style())
        sv_layout = QHBoxLayout(sv_group)

        for tool_id in ['sv_analysis', 'cnv_analysis', 'repeat_me']:
            tool = self.TOOLS[tool_id]
            card = ToolCard(tool['name'], tool['description'], color=tool['color'], parent=self)
            card.tool_name = tool_id
            sv_layout.addWidget(card)

        sv_layout.addStretch()
        tools_layout.addWidget(sv_group)

        # カテゴリ: ユーティリティ
        util_group = QGroupBox("ユーティリティ")
        util_group.setStyleSheet(self._group_style())
        util_layout = QHBoxLayout(util_group)

        for tool_id in ['ped_creator', 'column_selector', 'result_summary', 'settings', 'repo_sync']:
            tool = self.TOOLS[tool_id]
            card = ToolCard(tool['name'], tool['description'], color=tool['color'], parent=self)
            card.tool_name = tool_id
            util_layout.addWidget(card)

        util_layout.addStretch()
        tools_layout.addWidget(util_group)

        tools_layout.addStretch()
        scroll.setWidget(tools_container)
        main_layout.addWidget(scroll)

        # Tab順序を明示的に設定（左上→右下の自然な順序）
        all_cards = self.findChildren(ToolCard)
        for i in range(len(all_cards) - 1):
            QWidget.setTabOrder(all_cards[i], all_cards[i + 1])

        # クイックアクション
        action_frame = QFrame()
        action_frame.setStyleSheet("""
            QFrame {
                background-color: #f8f9fa;
                border-radius: 8px;
                padding: 10px;
            }
        """)
        action_layout = QHBoxLayout(action_frame)

        # システム情報
        resources = self.config.resources
        info_label = QLabel(
            f"System: {resources.total_cpus} CPUs | "
            f"VEP threads: {resources.vep_fork} | "
            f"GPUs: {self.config.resources.num_gpus}"
        )
        info_label.setStyleSheet("color: #555555;")
        action_layout.addWidget(info_label)

        action_layout.addStretch()

        # クイックボタン
        open_results_btn = QPushButton("結果を開く")
        open_results_btn.clicked.connect(self.open_results_dir)
        action_layout.addWidget(open_results_btn)

        settings_btn = QPushButton("設定")
        settings_btn.clicked.connect(lambda: self.launch_tool('settings'))
        action_layout.addWidget(settings_btn)

        main_layout.addWidget(action_frame)

        # ステータスバー
        self.statusBar().showMessage("Ready")

    def _group_style(self):
        return """
            QGroupBox {
                font-size: 14px;
                font-weight: bold;
                color: #2c3e50;
                border: 1px solid #bdc3c7;
                border-radius: 8px;
                margin-top: 15px;
                padding-top: 15px;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 15px;
                padding: 0 5px;
            }
        """

    def setup_menu(self):
        """メニューバーを設定"""
        menubar = self.menuBar()

        # ファイルメニュー
        file_menu = menubar.addMenu("ファイル(&F)")

        open_results = QAction("結果フォルダを開く(&O)", self)
        open_results.triggered.connect(self.open_results_dir)
        file_menu.addAction(open_results)

        file_menu.addSeparator()

        exit_action = QAction("終了(&Q)", self)
        exit_action.triggered.connect(self.close)
        file_menu.addAction(exit_action)

        # ツールメニュー
        tools_menu = menubar.addMenu("ツール(&T)")

        for tool_id, tool in self.TOOLS.items():
            action = QAction(tool['name'], self)
            action.triggered.connect(lambda checked, t=tool_id: self.launch_tool(t))
            tools_menu.addAction(action)

        # 設定メニュー
        settings_menu = menubar.addMenu("設定(&S)")

        env_action = QAction("環境設定(&E)", self)
        env_action.triggered.connect(lambda: self.launch_tool('settings'))
        settings_menu.addAction(env_action)

        export_action = QAction("Shell設定エクスポート(&X)", self)
        export_action.triggered.connect(self.export_shell_config)
        settings_menu.addAction(export_action)

        # ヘルプメニュー
        help_menu = menubar.addMenu("ヘルプ(&H)")

        about_action = QAction("About", self)
        about_action.triggered.connect(self.show_about)
        help_menu.addAction(about_action)

    def setup_style(self):
        """スタイルを設定"""
        self.setStyleSheet("""
            QMainWindow {
                background-color: #ecf0f1;
            }
            QPushButton {
                background-color: #3498db;
                color: white;
                border: none;
                padding: 8px 16px;
                border-radius: 4px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
            QPushButton:focus {
                outline: 3px solid #E69F00;
                outline-offset: 2px;
            }
        """)

    def launch_tool(self, tool_id: str):
        """ツールを起動"""
        if tool_id not in self.TOOLS:
            QMessageBox.warning(self, "Error", f"Unknown tool: {tool_id}")
            return

        tool_info = self.TOOLS[tool_id]

        # 別プロセス起動ツール（例: Tkinter製の同期GUI）は import せず subprocess で起動
        if tool_info.get('script'):
            import subprocess
            script_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                       tool_info['script'])
            try:
                subprocess.Popen([sys.executable, script_path])
                self.statusBar().showMessage(f"Launched: {tool_info['name']}")
            except Exception as e:  # noqa: BLE001
                QMessageBox.warning(self, "起動エラー",
                                    f"{tool_info['name']} の起動に失敗しました:\n{e}")
            return

        module_name = tool_info['module']
        class_name = tool_info['class']

        try:
            # 既存のウィンドウがあれば前面に
            if tool_id in self.tool_windows and self.tool_windows[tool_id].isVisible():
                self.tool_windows[tool_id].raise_()
                self.tool_windows[tool_id].activateWindow()
                return

            # モジュールをインポート
            import importlib
            from PyQt5.QtWidgets import QDialog, QMainWindow
            module = importlib.import_module(module_name)
            window_class = getattr(module, class_name)

            # QDialogは親を設定、QMainWindowは親なし
            if issubclass(window_class, QDialog):
                window = window_class(self)
                self.tool_windows[tool_id] = window
                window.exec_()
            else:
                window = window_class()
                self.tool_windows[tool_id] = window
                # プリセット指定がある場合、自動適用
                if 'preset' in tool_info and hasattr(window, 'preset_combo'):
                    preset_key = tool_info['preset']
                    preset_keys = ["minimal", "standard", "comprehensive", "clinical_minimal", "custom"]
                    if preset_key in preset_keys:
                        window.preset_combo.setCurrentIndex(preset_keys.index(preset_key))
                window.show()

            self.statusBar().showMessage(f"Launched: {tool_info['name']}")

        except ImportError as e:
            QMessageBox.warning(
                self, "モジュール未インストール",
                f"{tool_info['name']} の起動に必要なモジュールが見つかりません。\n\n"
                f"詳細: {str(e)}\n\n"
                f"インストール手順は docs/INSTALL.md を参照してください。"
            )
        except Exception as e:
            import traceback
            error_msg = str(e)
            detail = traceback.format_exc()
            msg_box = QMessageBox(self)
            msg_box.setIcon(QMessageBox.Critical)
            msg_box.setWindowTitle("起動エラー")
            msg_box.setText(f"{tool_info['name']} の起動に失敗しました。")
            msg_box.setInformativeText(error_msg)
            msg_box.setDetailedText(detail)
            msg_box.exec_()

    def open_results_dir(self):
        """結果ディレクトリを開く"""
        import subprocess
        results_dir = self.config.paths.results_dir
        if os.path.exists(results_dir):
            subprocess.run(['xdg-open', results_dir])
        else:
            QMessageBox.warning(
                self, "Warning",
                f"Results directory not found:\n{results_dir}"
            )

    def export_shell_config(self):
        """シェル設定をエクスポート"""
        from PyQt5.QtWidgets import QFileDialog
        file_path, _ = QFileDialog.getSaveFileName(
            self, "Export Shell Config",
            os.path.expanduser("~/NGS/scripts/env_config.sh"),
            "Shell scripts (*.sh)"
        )
        if file_path:
            if self.config.export_shell_env(file_path):
                QMessageBox.information(
                    self, "Success",
                    f"Configuration exported to:\n{file_path}"
                )
            else:
                QMessageBox.critical(self, "Error", "Failed to export configuration")

    def show_about(self):
        """About ダイアログを表示"""
        QMessageBox.about(
            self, "About NGS Analysis Suite",
            """<h2>NGS Analysis Suite v2.1</h2>
            <p>Integrated Next-Generation Sequencing Analysis Platform</p>
            <p><b>Components:</b></p>
            <ul>
            <li><b>Singleton Pipeline v2</b> - シングルトン特化 (DV+GATK, gCNV+ClinCNV 100ref)</li>
            <li>Trio Pipeline (DeepVariant + GATK)</li>
            <li>Family Analysis (Somalier/Peddy)</li>
            <li>CNV Analysis (CNVkit / GATK gCNV)</li>
            <li>SV Analysis (Manta / Delly / SURVIVOR)</li>
            <li>Repeat/ME Analysis (ExpansionHunter / MEGAnE)</li>
            </ul>
            <p>&copy; 2026 NGS Pipeline Project</p>
            """
        )

    def closeEvent(self, event):
        """終了時の処理"""
        # 開いているツールウィンドウを閉じる
        for window in self.tool_windows.values():
            if window.isVisible():
                window.close()
        event.accept()


def main():
    # Set WM_CLASS via argv[0] - simplest method for PyQt5
    sys.argv[0] = "NGS_Suite"

    app = QApplication(sys.argv)
    app.setApplicationName("NGS_Suite")
    app.setDesktopFileName("NGS_Suite")
    app.setStyle('Fusion')

    # Set application icon
    icon_path = Path(__file__).parent / "ngs_suite_icon.svg"
    if icon_path.exists():
        app.setWindowIcon(QIcon(str(icon_path)))

    launcher = NGSLauncher()
    launcher.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
