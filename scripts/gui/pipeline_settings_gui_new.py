#!/usr/bin/env python3
"""
NGS Pipeline Settings GUI - プリセット・詳細設定管理
=====================================================
高速バージョン、安定バージョン、カスタム設定を選択・調整できるGUI

機能:
- プリセット選択（高速/安定/バランス/カスタム）
- 詳細パラメータ調整
- 解析ツール選択（SV/CNV/リピート/ME）
- 設定のエクスポート/インポート

使用方法:
    python pipeline_settings_gui.py
    または
    既存のNGS GUIから呼び出し

作成日: 2025-01-06
"""

import sys
import os
import json
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QDoubleSpinBox, QFrame,
    QSplitter, QStatusBar, QMenuBar, QAction, QScrollArea,
    QRadioButton, QButtonGroup, QStackedWidget, QSlider,
    QFormLayout, QListWidget, QListWidgetItem, QDialog,
    QDialogButtonBox, QToolButton
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QSize
from PyQt5.QtGui import QFont, QIcon, QPalette, QColor


#===============================================================================
#                           プリセット定義
#===============================================================================

PRESETS = {
    "minimal": {
        "name": "MINIMAL 高速モード",
        "description": "時間優先。DeepVariantのみ実行。VEP 20フィールド",
        "icon": "🚀",
        "color": "#e8a070",
        "settings": {
            # バリアントコーラー
            "run_deepvariant": True,
            "run_gatk": False,
            # QC設定
            "skip_fastqc": False,
            "skip_multiqc": False,
            # フィルタ設定（緩め）
            "min_dp": 8,
            "gq_strict": 15,
            "gq_loose": 8,
            "af_gnomad_max": 0.01,
            "ab_min": 0.20,
            "ab_max": 0.80,
            # VEP設定
            "vep_fork": 20,
            "vep_buffer_size": 10000,
            "vep_annotation_preset": "MINIMAL",
            # 追加解析
            "run_cnvkit": False,
            "run_exomiser": False,
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（高速モードでは無効）
            "run_gatk_gcnv": False,
            "run_expansion_hunter": False,
            "run_mosaic": False,
            "run_mtdna": False,
            "run_sv_analysis": False,
            "run_megane": False,
        }
    },
    "standard": {
        "name": "STANDARD 通常モード",
        "description": "時間と精度のバランス。主要ツールを使用。VEP 130フィールド",
        "icon": "⚖️",
        "color": "#3498db",
        "settings": {
            # バリアントコーラー
            "run_deepvariant": True,
            "run_gatk": True,
            # QC設定
            "skip_fastqc": False,
            "skip_multiqc": False,
            # フィルタ設定
            "min_dp": 10,
            "gq_strict": 20,
            "gq_loose": 10,
            "af_gnomad_max": 0.01,
            "ab_min": 0.25,
            "ab_max": 0.75,
            # VEP設定
            "vep_fork": 20,
            "vep_buffer_size": 5000,
            "vep_annotation_preset": "STANDARD",
            # 追加解析
            "run_cnvkit": True,
            "run_exomiser": True,
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP", "CADD"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（標準モードでは選択的に有効）
            "run_gatk_gcnv": True,
            "run_expansion_hunter": True,
            "run_mosaic": False,
            "run_mtdna": False,
            "run_sv_analysis": True,
            "run_megane": False,
        }
    },
    "comprehensive": {
        "name": "COMPREHENSIVE 包括モード",
        "description": "精度重視。すべてのQCと両方のバリアントコーラーを使用。VEP 650+フィールド",
        "icon": "🛡️",
        "color": "#1a8535",
        "settings": {
            # バリアントコーラー
            "run_deepvariant": True,
            "run_gatk": True,
            # QC設定
            "skip_fastqc": False,
            "skip_multiqc": False,
            # フィルタ設定（厳格）
            "min_dp": 15,
            "gq_strict": 30,
            "gq_loose": 15,
            "af_gnomad_max": 0.005,
            "ab_min": 0.30,
            "ab_max": 0.70,
            # VEP設定
            "vep_fork": 20,
            "vep_buffer_size": 5000,
            "vep_annotation_preset": "COMPREHENSIVE",
            # 追加解析
            "run_cnvkit": True,
            "run_exomiser": True,
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP", "CADD", "MPC", "ALPHA_MISSENSE"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（包括モードでは全て有効）
            "run_gatk_gcnv": True,
            "run_expansion_hunter": True,
            "run_mosaic": True,
            "run_mtdna": True,
            "run_sv_analysis": True,
            "run_megane": True,
        }
    },
    "custom": {
        "name": "CUSTOM カスタムモード",
        "description": "すべての設定を自由に調整",
        "icon": "⚙",
        "color": "#f39c12",
        "settings": {}  # ユーザー定義
    }
}


#===============================================================================
#                           設定カードウィジェット
#===============================================================================

class PresetCard(QFrame):
    """プリセット選択用カード"""
    clicked = pyqtSignal(str)

    def __init__(self, preset_key, preset_data, parent=None):
        super().__init__(parent)
        self.preset_key = preset_key
        self.preset_data = preset_data
        self.selected = False
        self.setup_ui()

    def setup_ui(self):
        self.setFrameStyle(QFrame.Box | QFrame.Raised)
        self.setLineWidth(2)
        self.setCursor(Qt.PointingHandCursor)
        self.setMinimumHeight(100)

        layout = QVBoxLayout(self)

        # アイコンと名前
        header = QHBoxLayout()
        icon_label = QLabel(self.preset_data["icon"])
        icon_label.setFont(QFont("Arial", 24))
        header.addWidget(icon_label)

        name_label = QLabel(self.preset_data["name"])
        name_label.setFont(QFont("Arial", 12, QFont.Bold))
        name_label.setStyleSheet(f"color: {self.preset_data['color']};")
        header.addWidget(name_label)
        header.addStretch()

        layout.addLayout(header)

        # 説明
        desc_label = QLabel(self.preset_data["description"])
        desc_label.setWordWrap(True)
        desc_label.setStyleSheet("color: #595959; font-size: 11px;")
        layout.addWidget(desc_label)

        self.update_style()

    def update_style(self):
        if self.selected:
            self.setStyleSheet(f"""
                QFrame {{
                    background-color: {self.preset_data['color']}22;
                    border: 3px solid {self.preset_data['color']};
                    border-radius: 8px;
                }}
            """)
        else:
            self.setStyleSheet("""
                QFrame {
                    background-color: white;
                    border: 2px solid #bdc3c7;
                    border-radius: 8px;
                }
                QFrame:hover {
                    border: 2px solid #3498db;
                    background-color: #ecf0f1;
                }
            """)

    def set_selected(self, selected):
        self.selected = selected
        self.update_style()

    def mousePressEvent(self, event):
        self.clicked.emit(self.preset_key)
        super().mousePressEvent(event)


#===============================================================================
#                           メイン設定ウィンドウ
#===============================================================================

class PipelineSettingsGUI(QDialog):
    """パイプライン設定GUI"""

    settings_changed = pyqtSignal(dict)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.current_preset = "standard"
        self.current_settings = PRESETS["standard"]["settings"].copy()
        self.preset_cards = {}
        self._loading_preset = False  # プリセット読み込み中フラグ
        self.setup_ui()
        self.load_preset("standard")

    def setup_ui(self):
        self.setWindowTitle("Pipeline Settings - 解析設定")
        self.setMinimumSize(1000, 800)

        main_layout = QVBoxLayout(self)

        # タイトル
        title = QLabel("⚙ Pipeline Settings")
        title.setFont(QFont("Arial", 18, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #2c3e50; padding: 10px;")
        main_layout.addWidget(title)

        # メインコンテンツ
        self.splitter = QSplitter(Qt.Horizontal)

        #--- 左側: プリセット選択 ---
        self.preset_panel = QWidget()
        preset_layout = QVBoxLayout(self.preset_panel)

        preset_title = QLabel("プリセット選択")
        preset_title.setFont(QFont("Arial", 14, QFont.Bold))
        preset_layout.addWidget(preset_title)

        for key, data in PRESETS.items():
            card = PresetCard(key, data)
            card.clicked.connect(self.on_preset_clicked)
            self.preset_cards[key] = card
            preset_layout.addWidget(card)

        preset_layout.addStretch()

        # 比較ボタン
        compare_btn = QPushButton("📈 プリセット比較")
        compare_btn.clicked.connect(self.show_preset_comparison)
        preset_layout.addWidget(compare_btn)

        self.splitter.addWidget(self.preset_panel)

        #--- 右側: 詳細設定 ---
        self.settings_panel = QWidget()
        settings_layout = QVBoxLayout(self.settings_panel)

        # タブウィジェット
        self.tabs = QTabWidget()

        # バリアントコーラータブ
        self.caller_tab = self.create_caller_tab()
        self.tabs.addTab(self.caller_tab, "🧪 Variant Caller")

        # フィルタ設定タブ
        self.filter_tab = self.create_filter_tab()
        self.tabs.addTab(self.filter_tab, "🔎 フィルタ")

        # CNV解析タブ
        self.cnv_tab = self.create_cnv_tab()
        self.tabs.addTab(self.cnv_tab, "📊 CNV")

        # 拡張解析タブ
        self.advanced_tab = self.create_advanced_tab()
        self.tabs.addTab(self.advanced_tab, "🔬 拡張解析")

        # リソース設定タブ
        self.resource_tab = self.create_resource_tab()
        self.tabs.addTab(self.resource_tab, "⚡ リソース")

        # QC設定タブ
        self.qc_tab = self.create_qc_tab()
        self.tabs.addTab(self.qc_tab, "📝 QC")

        settings_layout.addWidget(self.tabs)

        self.splitter.addWidget(self.settings_panel)
        self.splitter.setSizes([300, 700])

        main_layout.addWidget(self.splitter)

        #--- 下部: ボタン ---
        button_layout = QHBoxLayout()

        # 現在の設定表示
        self.current_label = QLabel()
        self.update_current_label()
        button_layout.addWidget(self.current_label)

        button_layout.addStretch()

        # エクスポート
        export_btn = QPushButton("📤 設定をエクスポート")
        export_btn.clicked.connect(self.export_settings)
        button_layout.addWidget(export_btn)

        # インポート
        import_btn = QPushButton("📥 設定をインポート")
        import_btn.clicked.connect(self.import_settings)
        button_layout.addWidget(import_btn)

        # リセット
        reset_btn = QPushButton("🔃 リセット")
        reset_btn.clicked.connect(self.reset_settings)
        button_layout.addWidget(reset_btn)

        # 適用
        apply_btn = QPushButton("✔ 適用して閉じる")
        apply_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                padding: 10px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #2ecc71;
            }
        """)
        apply_btn.clicked.connect(self.apply_and_close)
        button_layout.addWidget(apply_btn)

        main_layout.addLayout(button_layout)

        # ステータスラベル（QDialogにはstatusBarがないため）
        self.status_label = QLabel("バランスモードが選択されています")
        self.status_label.setStyleSheet("color: #666; padding: 5px; border-top: 1px solid #ddd;")
        main_layout.addWidget(self.status_label)

    def create_caller_tab(self):
        """バリアントコーラー設定タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # バリアントコーラー選択
        caller_group = QGroupBox("使用するバリアントコーラー")
        caller_layout = QVBoxLayout()

        self.dv_check = QCheckBox("DeepVariant (Google) - 深層学習ベース、高精度")
        self.dv_check.setChecked(True)
        self.dv_check.toggled.connect(lambda: self.on_setting_changed("run_deepvariant", self.dv_check.isChecked()))
        caller_layout.addWidget(self.dv_check)

        self.gatk_check = QCheckBox("GATK HaplotypeCaller - 従来法、広く検証済み")
        self.gatk_check.setChecked(True)
        self.gatk_check.toggled.connect(lambda: self.on_setting_changed("run_gatk", self.gatk_check.isChecked()))
        caller_layout.addWidget(self.gatk_check)

        # 説明
        desc = QLabel("""
        <b>推奨:</b> 両方を使用することで、より包括的なバリアント検出が可能です。
        <br>・DeepVariant: SNV/Indelの検出に優れる
        <br>・GATK: 長い経験と広いコミュニティサポート
        """)
        desc.setStyleSheet("color: #595959; margin-top: 10px;")
        caller_layout.addWidget(desc)

        caller_group.setLayout(caller_layout)
        layout.addWidget(caller_group)

        layout.addStretch()
        return widget

    def create_filter_tab(self):
        """フィルタ設定タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # キャプチャキット (Bait) — target_bed / CNV参照(PoN) をキット一致に自動切替
        kit_group = QGroupBox("キャプチャキット (Bait)")
        kit_layout = QFormLayout()
        self.capture_kit_combo = QComboBox()
        self.capture_kit_combo.addItems([
            "auto（検体名から自動判定: t2m/Twist・v6・BML）",
            "twist（Twist Exome — t2m系）",
            "ssv6（SureSelect V6 — v6系）",
            "nanbyome（Nanbyome — BML系）",
            "off（自動切替なし・従来動作）",
        ])
        _kit_values = ["auto", "twist", "ssv6", "nanbyome", "off"]
        self.capture_kit_combo.currentIndexChanged.connect(
            lambda i: self.on_setting_changed("capture_kit", _kit_values[i]))
        kit_layout.addRow("キット:", self.capture_kit_combo)
        _kit_hint = QLabel("⚠ キット不一致の参照(PoN)を使うとCNVが偽陽性だらけになります。"
                           "target_bed と gCNV/ExomeDepth/ClinCNV 参照がキットに合わせて切り替わります。")
        _kit_hint.setWordWrap(True)
        _kit_hint.setStyleSheet("color:#e67e22;font-size:11px;")
        kit_layout.addRow(_kit_hint)
        kit_group.setLayout(kit_layout)
        layout.addWidget(kit_group)

        # 品質フィルタ
        quality_group = QGroupBox("品質フィルタ")
        quality_layout = QFormLayout()

        self.min_dp_spin = QSpinBox()
        self.min_dp_spin.setRange(1, 100)
        self.min_dp_spin.setValue(10)
        self.min_dp_spin.valueChanged.connect(lambda v: self.on_setting_changed("min_dp", v))
        quality_layout.addRow("最小リード深度 (DP):", self.min_dp_spin)

        self.gq_strict_spin = QSpinBox()
        self.gq_strict_spin.setRange(1, 99)
        self.gq_strict_spin.setValue(20)
        self.gq_strict_spin.valueChanged.connect(lambda v: self.on_setting_changed("gq_strict", v))
        quality_layout.addRow("GQ (厳格):", self.gq_strict_spin)

        self.gq_loose_spin = QSpinBox()
        self.gq_loose_spin.setRange(1, 99)
        self.gq_loose_spin.setValue(10)
        self.gq_loose_spin.valueChanged.connect(lambda v: self.on_setting_changed("gq_loose", v))
        quality_layout.addRow("GQ (緩め):", self.gq_loose_spin)

        quality_group.setLayout(quality_layout)
        layout.addWidget(quality_group)

        # アレルバランスフィルタ
        ab_group = QGroupBox("アレルバランス (AB) フィルタ")
        ab_layout = QFormLayout()

        self.ab_min_spin = QDoubleSpinBox()
        self.ab_min_spin.setRange(0.0, 0.5)
        self.ab_min_spin.setValue(0.25)
        self.ab_min_spin.setDecimals(2)
        self.ab_min_spin.setSingleStep(0.05)
        self.ab_min_spin.valueChanged.connect(lambda v: self.on_setting_changed("ab_min", v))
        ab_layout.addRow("AB下限 (ヘテロ接合):", self.ab_min_spin)

        self.ab_max_spin = QDoubleSpinBox()
        self.ab_max_spin.setRange(0.5, 1.0)
        self.ab_max_spin.setValue(0.75)
        self.ab_max_spin.setDecimals(2)
        self.ab_max_spin.setSingleStep(0.05)
        self.ab_max_spin.valueChanged.connect(lambda v: self.on_setting_changed("ab_max", v))
        ab_layout.addRow("AB上限 (ヘテロ接合):", self.ab_max_spin)

        ab_desc = QLabel(
            "<b>AB (Allele Balance):</b> ALT/(REF+ALT)の比率<br>"
            "ヘテロ接合体は理想的には0.5付近<br>"
            "0.25-0.75: 標準的なフィルター範囲"
        )
        ab_desc.setStyleSheet("color: #595959; font-size: 11px;")
        ab_desc.setWordWrap(True)
        ab_layout.addRow("", ab_desc)

        ab_group.setLayout(ab_layout)
        layout.addWidget(ab_group)

        # アレル頻度フィルタ
        af_group = QGroupBox("アレル頻度フィルタ")
        af_layout = QFormLayout()

        self.af_spin = QDoubleSpinBox()
        self.af_spin.setRange(0.0001, 0.1)
        self.af_spin.setValue(0.01)
        self.af_spin.setDecimals(4)
        self.af_spin.setSingleStep(0.001)
        self.af_spin.valueChanged.connect(lambda v: self.on_setting_changed("af_gnomad_max", v))
        af_layout.addRow("gnomAD最大AF:", self.af_spin)

        af_desc = QLabel("0.01 = 1%以下のレアバリアントのみ保持")
        af_desc.setStyleSheet("color: #595959;")
        af_layout.addRow("", af_desc)

        af_group.setLayout(af_layout)
        layout.addWidget(af_group)

        # VEP設定
        vep_group = QGroupBox("VEP設定")
        vep_layout = QFormLayout()

        # VEP アノテーションプリセット
        vep_preset_row = QHBoxLayout()
        self.vep_preset_combo = QComboBox()
        self.vep_preset_combo.addItems([
            "COMPREHENSIVE (650+ fields)",
            "STANDARD (130 fields)",
            "MINIMAL (20 fields)"
        ])
        self.vep_preset_combo.currentIndexChanged.connect(self.on_vep_preset_changed)
        vep_preset_row.addWidget(self.vep_preset_combo)

        # 詳細ボタン
        vep_detail_btn = QPushButton("📝 詳細")
        vep_detail_btn.setMinimumWidth(80)
        vep_detail_btn.clicked.connect(self.show_vep_fields_detail)
        vep_preset_row.addWidget(vep_detail_btn)
        vep_layout.addRow("アノテーションプリセット:", vep_preset_row)

        # プリセット説明
        self.vep_preset_desc = QLabel(
            "<b>COMPREHENSIVE:</b> 501 variant + 149 gene fields (OMIM, GenCC, HPO, GO, RVIS, HPA等)"
        )
        self.vep_preset_desc.setStyleSheet("color: #1abc9c; font-size: 11px;")
        self.vep_preset_desc.setWordWrap(True)
        vep_layout.addRow("", self.vep_preset_desc)

        self.vep_fork_spin = QSpinBox()
        self.vep_fork_spin.setRange(1, 32)
        self.vep_fork_spin.setValue(20)
        self.vep_fork_spin.valueChanged.connect(lambda v: self.on_setting_changed("vep_fork", v))
        vep_layout.addRow("VEP並列数:", self.vep_fork_spin)

        self.vep_buffer_spin = QSpinBox()
        self.vep_buffer_spin.setRange(1000, 50000)
        self.vep_buffer_spin.setValue(5000)
        self.vep_buffer_spin.setSingleStep(1000)
        self.vep_buffer_spin.valueChanged.connect(lambda v: self.on_setting_changed("vep_buffer_size", v))
        vep_layout.addRow("VEPバッファサイズ:", self.vep_buffer_spin)

        vep_group.setLayout(vep_layout)
        layout.addWidget(vep_group)

        layout.addStretch()
        return widget

    def create_cnv_tab(self):
        """CNV解析タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # CNVkit解析
        cnvkit_group = QGroupBox("CNVkit (Copy Number Variation)")
        cnvkit_layout = QVBoxLayout()

        self.cnvkit_check = QCheckBox("CNVkit を使用 - WES/WGS両対応、軽量")
        self.cnvkit_check.toggled.connect(lambda: self.on_setting_changed("run_cnvkit", self.cnvkit_check.isChecked()))
        cnvkit_layout.addWidget(self.cnvkit_check)

        cnvkit_desc = QLabel(
            "コピー数変異 (CNV) を検出します。\n\n"
            "【特徴】\n"
            "• WES/WGS両対応: キャプチャーターゲット/全ゲノム解析\n"
            "• 軽量・高速: GATK gCNVより高速に実行可能\n"
            "• オフターゲットリード活用: WESでもより広い領域を解析\n"
            "• リファレンス不要: flat referenceで解析可能\n\n"
            "【検出可能な変異】\n"
            "• 欠失 (Deletion): 遺伝子全体～エクソン単位の欠失\n"
            "• 重複 (Duplication): 遺伝子コピー数の増加\n"
            "• 染色体異数性: トリソミー、モノソミー等\n\n"
            "【臨床的意義】\n"
            "• DMD/BMD: エクソン欠失・重複 (60-70%)\n"
            "• PMP22: CMT1A (重複) / HNPP (欠失)\n"
            "• SMN1: SMA診断\n"
            "• 様々な知的障害・発達障害の原因CNV"
        )
        cnvkit_desc.setStyleSheet("color: #595959; margin-left: 20px;")
        cnvkit_desc.setWordWrap(True)
        cnvkit_layout.addWidget(cnvkit_desc)

        # CNVkit コントロールBAMディレクトリ
        ctr_layout = QHBoxLayout()
        ctr_layout.addWidget(QLabel("Control BAM Dir:"))
        self.cnvkit_ctr_edit = QLineEdit()
        self.cnvkit_ctr_edit.setPlaceholderText("/path/to/control/bam/ (optional)")
        self.cnvkit_ctr_edit.textChanged.connect(lambda t: self.on_setting_changed("cnvkit_control_dir", t))
        ctr_layout.addWidget(self.cnvkit_ctr_edit)
        ctr_browse = QPushButton("Browse...")
        ctr_browse.setFixedWidth(80)
        ctr_browse.clicked.connect(lambda: self._browse_dir(self.cnvkit_ctr_edit))
        ctr_layout.addWidget(ctr_browse)
        cnvkit_layout.addLayout(ctr_layout)

        # CNVkit BEDファイル
        bed_layout = QHBoxLayout()
        bed_layout.addWidget(QLabel("Target BED:"))
        self.cnvkit_bed_edit = QLineEdit()
        self.cnvkit_bed_edit.setPlaceholderText("/path/to/target.bed (WES mode, optional for WGS)")
        self.cnvkit_bed_edit.textChanged.connect(lambda t: self.on_setting_changed("cnvkit_target_bed", t))
        bed_layout.addWidget(self.cnvkit_bed_edit)
        bed_browse = QPushButton("Browse...")
        bed_browse.setFixedWidth(80)
        bed_browse.clicked.connect(lambda: self._browse_file(self.cnvkit_bed_edit, "BED files (*.bed);;All files (*)"))
        bed_layout.addWidget(bed_browse)
        cnvkit_layout.addLayout(bed_layout)

        cnvkit_group.setLayout(cnvkit_layout)
        layout.addWidget(cnvkit_group)

        layout.addStretch()
        return widget

    def _browse_dir(self, line_edit):
        """ディレクトリ選択ダイアログ"""
        dir_path = QFileDialog.getExistingDirectory(self, "Select Directory")
        if dir_path:
            line_edit.setText(dir_path)

    def _browse_file(self, line_edit, file_filter):
        """ファイル選択ダイアログ"""
        file_path, _ = QFileDialog.getOpenFileName(self, "Select File", "", file_filter)
        if file_path:
            line_edit.setText(file_path)

