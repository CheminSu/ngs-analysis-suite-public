#!/usr/bin/env python3
"""
CNV Analysis GUI - CNVkit & GATK gCNV
=====================================
CNVkitとGATK gCNVの独立したGUIアプリケーション

機能:
- CNVkit: 独自のBAMファイルとBEDファイルを設定
- GATK gCNV: 独自のBAMファイルとBEDファイルを設定
- それぞれ個別に実行可能

使用方法:
    python cnv_analysis_gui.py

必要なパッケージ:
    pip install PyQt5

作成日: 2026-01-09
"""

import sys
import os
import subprocess
import shlex
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QDoubleSpinBox, QFrame,
    QSplitter, QStatusBar, QScrollArea, QListWidget, QListWidgetItem,
    QAbstractItemView, QSizePolicy, QDialog, QDialogButtonBox,
    QRadioButton, QButtonGroup
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QIcon

# ローカルモジュール
sys.path.insert(0, str(Path(__file__).parent))
from core.config import get_config
from core.workers import AnalysisWorker
from core.widgets import BAMFileSelector

# パス設定 (get_config()から取得)
_cfg = get_config()
SCRIPTS_DIR = _cfg.paths.scripts_dir
TOOLS_DIR = _cfg.paths.tools_dir


# CNVWorkerはAnalysisWorkerのエイリアス（同一シグネチャ）
CNVWorker = AnalysisWorker


class CNVkitPanel(QWidget):
    """CNVkit設定パネル"""

    def __init__(self, config, parent=None):
        super().__init__(parent)
        self.config = config
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ヘッダー
        header = QLabel("CNVkit - Copy Number Variation Analysis")
        header.setFont(QFont("Arial", 14, QFont.Bold))
        header.setStyleSheet("color: #8e44ad; padding: 10px;")
        layout.addWidget(header)

        # ツール説明フレーム
        desc_frame = QFrame()
        desc_frame.setStyleSheet("""
            QFrame {
                background-color: #f8f4ff;
                border: 1px solid #d4c4e8;
                border-radius: 8px;
                padding: 10px;
                margin-bottom: 10px;
            }
        """)
        desc_layout = QVBoxLayout(desc_frame)

        desc_title = QLabel("CNVkitとは?")
        desc_title.setStyleSheet("font-weight: bold; color: #8e44ad;")
        desc_layout.addWidget(desc_title)

        desc = QLabel(
            "CNVkitはWES/WGS両対応のコピー数変異(CNV)検出ツールです。\n\n"
            "主な特徴:\n"
            " - WES(Exome)/WGS両対応、軽量で高速\n"
            " - 正常コントロールなしでも実行可能\n"
            " - 視覚化機能が充実 (scatter plot, diagram)\n"
            " - VCF出力対応\n\n"
            "検出対象:\n"
            " - 欠失 (Deletion): コピー数 < 2\n"
            " - 重複 (Duplication): コピー数 > 2\n\n"
            "コントロールBAMがある場合、より高精度な検出が可能です。"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #555; font-size: 11px;")
        desc_layout.addWidget(desc)

        layout.addWidget(desc_frame)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # === 解析対象BAMファイル ===
        self.bam_selector = BAMFileSelector("解析対象 BAM ファイル")
        scroll_layout.addWidget(self.bam_selector)

        # === BEDファイル設定 ===
        bed_group = QGroupBox("Target BED ファイル (WES必須 / WGSオプション)")
        bed_layout = QVBoxLayout()

        bed_row = QHBoxLayout()
        self.bed_edit = QLineEdit()
        self.bed_edit.setPlaceholderText("/path/to/target.bed (WESモードでは必須)")
        bed_row.addWidget(self.bed_edit)

        bed_browse = QPushButton("Browse...")
        bed_browse.clicked.connect(lambda: self._browse_file(self.bed_edit, "BED files (*.bed);;All files (*)"))
        bed_browse.setAccessibleName("CNVkitターゲットBEDファイルを参照")
        bed_browse.setFixedWidth(100)
        bed_row.addWidget(bed_browse)

        bed_layout.addLayout(bed_row)

        # WES/WGSモード選択 (QRadioButton + QButtonGroupで相互排他を保証)
        mode_row = QHBoxLayout()
        mode_row.addWidget(QLabel("解析モード:"))
        self.mode_button_group = QButtonGroup(self)
        self.wes_radio = QRadioButton("WES (Exome)")
        self.wes_radio.setChecked(True)
        self.mode_button_group.addButton(self.wes_radio)
        mode_row.addWidget(self.wes_radio)
        self.wgs_radio = QRadioButton("WGS (Whole Genome)")
        self.mode_button_group.addButton(self.wgs_radio)
        mode_row.addWidget(self.wgs_radio)
        mode_row.addStretch()
        bed_layout.addLayout(mode_row)

        bed_group.setLayout(bed_layout)
        scroll_layout.addWidget(bed_group)

        # === コントロールBAM ===
        control_group = QGroupBox("コントロール BAM (オプション - 精度向上)")
        control_layout = QVBoxLayout()

        self.control_bam_selector = BAMFileSelector("コントロール BAM ファイル")
        control_layout.addWidget(self.control_bam_selector)

        # または既存のリファレンスを使用
        ref_row = QHBoxLayout()
        ref_row.addWidget(QLabel("または既存Reference:"))
        self.ref_cnn_edit = QLineEdit()
        self.ref_cnn_edit.setPlaceholderText("/path/to/reference.cnn (CNVkitで事前作成)")
        ref_row.addWidget(self.ref_cnn_edit)
        ref_browse = QPushButton("Browse...")
        ref_browse.clicked.connect(lambda: self._browse_file(self.ref_cnn_edit, "CNN files (*.cnn);;All files (*)"))
        ref_browse.setAccessibleName("CNVkitリファレンスCNNを参照")
        ref_browse.setFixedWidth(100)
        ref_row.addWidget(ref_browse)
        control_layout.addLayout(ref_row)

        control_group.setLayout(control_layout)
        scroll_layout.addWidget(control_group)

        # === 出力設定 ===
        output_group = QGroupBox("出力設定")
        output_layout = QGridLayout()

        output_layout.addWidget(QLabel("出力ディレクトリ:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("/path/to/output/cnvkit")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(lambda: self._browse_dir(self.output_dir_edit))
        output_browse.setAccessibleName("CNVkit出力ディレクトリを参照")
        output_browse.setFixedWidth(100)
        output_layout.addWidget(output_browse, 0, 2)

        output_layout.addWidget(QLabel("スレッド数:"), 1, 0)
        self.threads_spin = QSpinBox()
        self.threads_spin.setRange(1, os.cpu_count() or 8)
        self.threads_spin.setValue(min(4, os.cpu_count() or 4))
        output_layout.addWidget(self.threads_spin, 1, 1)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        # === 詳細オプション ===
        advanced_group = QGroupBox("詳細オプション")
        advanced_group.setCheckable(True)
        advanced_group.setChecked(False)
        advanced_layout = QGridLayout()

        advanced_layout.addWidget(QLabel("Method:"), 0, 0)
        self.method_combo = QComboBox()
        self.method_combo.addItems(["hybrid", "amplicon", "wgs"])
        advanced_layout.addWidget(self.method_combo, 0, 1)

        advanced_layout.addWidget(QLabel("Segment Method:"), 1, 0)
        self.segment_combo = QComboBox()
        self.segment_combo.addItems(["cbs", "flasso", "hmm", "hmm-germline", "none"])
        advanced_layout.addWidget(self.segment_combo, 1, 1)

        self.scatter_check = QCheckBox("Scatter plots生成")
        self.scatter_check.setChecked(True)
        advanced_layout.addWidget(self.scatter_check, 2, 0)

        self.diagram_check = QCheckBox("Diagram plots生成")
        self.diagram_check.setChecked(True)
        advanced_layout.addWidget(self.diagram_check, 2, 1)

        advanced_group.setLayout(advanced_layout)
        scroll_layout.addWidget(advanced_group)

        # Conda環境設定
        env_group = QGroupBox("🐍 Conda環境")
        env_layout = QGridLayout(env_group)
        env_layout.setSpacing(6)

        env_label = QLabel("CNVkit:")
        env_label.setStyleSheet("font-size: 12px;")
        self.cnvkit_env_edit = QLineEdit(self.config.conda.env_cnvkit)
        self.cnvkit_env_edit.setStyleSheet("font-size: 12px; padding: 3px;")
        env_layout.addWidget(env_label, 0, 0)
        env_layout.addWidget(self.cnvkit_env_edit, 0, 1)

        scroll_layout.addWidget(env_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

    def _browse_file(self, line_edit, file_filter):
        """ファイル選択ダイアログ"""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select File", os.path.expanduser("~/NGS"), file_filter
        )
        if file_path:
            line_edit.setText(file_path)

    def _browse_dir(self, line_edit):
        """ディレクトリ選択ダイアログ"""
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            line_edit.setText(dir_path)

    def get_config(self):
        """設定を取得"""
        return {
            "bam_files": self.bam_selector.get_files(),
            "bed_file": self.bed_edit.text().strip(),
            "is_wes": self.wes_radio.isChecked(),
            "control_bams": self.control_bam_selector.get_files(),
            "reference_cnn": self.ref_cnn_edit.text().strip(),
            "output_dir": self.output_dir_edit.text().strip(),
            "threads": self.threads_spin.value(),
            "method": self.method_combo.currentText(),
            "segment_method": self.segment_combo.currentText(),
            "scatter": self.scatter_check.isChecked(),
            "diagram": self.diagram_check.isChecked(),
        }

    def validate(self):
        """入力を検証"""
        config = self.get_config()
        errors = []

        if not config["bam_files"]:
            errors.append("解析対象のBAMファイルを選択してください")

        if config["is_wes"] and not config["bed_file"]:
            errors.append("WESモードではTarget BEDファイルが必要です")

        if not config["output_dir"]:
            errors.append("出力ディレクトリを指定してください")

        return errors


class GCNVPanel(QWidget):
    """GATK gCNV設定パネル"""

    def __init__(self, config, parent=None):
        super().__init__(parent)
        self.config = config
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ヘッダー
        header = QLabel("GATK gCNV - Germline CNV Caller")
        header.setFont(QFont("Arial", 14, QFont.Bold))
        header.setStyleSheet("color: #16a085; padding: 10px;")
        layout.addWidget(header)

        desc = QLabel(
            "GATK gCNVはPanel of Normals (PoN)を使用した高精度CNV検出ツールです。\n"
            "CNVkitより高精度で、特にWESデータに適しています。コントロールサンプル(10以上推奨)が必要です。"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #595959; margin-bottom: 10px;")
        layout.addWidget(desc)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # === 解析対象BAMファイル ===
        self.bam_selector = BAMFileSelector("解析対象 BAM ファイル")
        scroll_layout.addWidget(self.bam_selector)

        # === Intervals BEDファイル設定 ===
        bed_group = QGroupBox("Intervals BED ファイル")
        bed_layout = QVBoxLayout()

        bed_row = QHBoxLayout()
        self.bed_edit = QLineEdit()
        self.bed_edit.setPlaceholderText("/path/to/intervals.bed または .interval_list")
        bed_row.addWidget(self.bed_edit)

        bed_browse = QPushButton("Browse...")
        bed_browse.clicked.connect(lambda: self._browse_file(
            self.bed_edit,
            "BED/Interval files (*.bed *.interval_list);;All files (*)"
        ))
        bed_browse.setAccessibleName("gCNVインターバルBEDを参照")
        bed_browse.setFixedWidth(100)
        bed_row.addWidget(bed_browse)

        bed_layout.addLayout(bed_row)

        bed_note = QLabel(
            "WESでは必須。WGSでは自動生成可能（処理時間が長くなります）"
        )
        bed_note.setStyleSheet("color: #95a5a6; font-size: 11px;")
        bed_layout.addWidget(bed_note)

        bed_group.setLayout(bed_layout)
        scroll_layout.addWidget(bed_group)

        # === コントロールBAM ===
        control_group = QGroupBox("コントロール BAM (Panel of Normals用 - 10サンプル以上推奨)")
        control_layout = QVBoxLayout()

        self.control_bam_selector = BAMFileSelector("コントロール BAM ファイル")
        control_layout.addWidget(self.control_bam_selector)

        # または既存のPoNを使用
        pon_row = QHBoxLayout()
        pon_row.addWidget(QLabel("または既存PoN:"))
        self.pon_edit = QLineEdit()
        self.pon_edit.setPlaceholderText("/path/to/pon.hdf5 (事前作成したPanel of Normals)")
        pon_row.addWidget(self.pon_edit)
        pon_browse = QPushButton("Browse...")
        pon_browse.clicked.connect(lambda: self._browse_file(
            self.pon_edit,
            "HDF5 files (*.hdf5);;All files (*)"
        ))
        pon_browse.setAccessibleName("gCNV Panel of Normalsを参照")
        pon_browse.setFixedWidth(100)
        pon_row.addWidget(pon_browse)
        control_layout.addLayout(pon_row)

        control_group.setLayout(control_layout)
        scroll_layout.addWidget(control_group)

        # === 出力設定 ===
        output_group = QGroupBox("出力設定")
        output_layout = QGridLayout()

        output_layout.addWidget(QLabel("出力ディレクトリ:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("/path/to/output/gcnv")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(lambda: self._browse_dir(self.output_dir_edit))
        output_browse.setAccessibleName("gCNV出力ディレクトリを参照")
        output_browse.setFixedWidth(100)
        output_layout.addWidget(output_browse, 0, 2)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        # === 詳細オプション ===
        advanced_group = QGroupBox("詳細オプション")
        advanced_group.setCheckable(True)
        advanced_group.setChecked(False)
        advanced_layout = QGridLayout()

        advanced_layout.addWidget(QLabel("Contig Ploidy Model:"), 0, 0)
        self.ploidy_edit = QLineEdit()
        self.ploidy_edit.setPlaceholderText("/path/to/contig-ploidy-model (optional)")
        advanced_layout.addWidget(self.ploidy_edit, 0, 1)

        advanced_layout.addWidget(QLabel("Min Interval Median Percentile:"), 1, 0)
        self.min_percentile_spin = QDoubleSpinBox()
        self.min_percentile_spin.setRange(0, 100)
        self.min_percentile_spin.setValue(10.0)
        advanced_layout.addWidget(self.min_percentile_spin, 1, 1)

        advanced_layout.addWidget(QLabel("Max Interval Median Percentile:"), 2, 0)
        self.max_percentile_spin = QDoubleSpinBox()
        self.max_percentile_spin.setRange(0, 100)
        self.max_percentile_spin.setValue(90.0)
        advanced_layout.addWidget(self.max_percentile_spin, 2, 1)

        self.annotate_check = QCheckBox("VCF出力にアノテーション追加")
        self.annotate_check.setChecked(True)
        advanced_layout.addWidget(self.annotate_check, 3, 0, 1, 2)

        advanced_group.setLayout(advanced_layout)
        scroll_layout.addWidget(advanced_group)

        # Conda環境設定
        env_group = QGroupBox("🐍 Conda環境")
        env_layout = QGridLayout(env_group)
        env_layout.setSpacing(6)

        env_label = QLabel("GATK:")
        env_label.setStyleSheet("font-size: 12px;")
        self.gatk_env_edit = QLineEdit(self.config.conda.env_qc)
        self.gatk_env_edit.setStyleSheet("font-size: 12px; padding: 3px;")
        env_layout.addWidget(env_label, 0, 0)
        env_layout.addWidget(self.gatk_env_edit, 0, 1)

        scroll_layout.addWidget(env_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

    def _browse_file(self, line_edit, file_filter):
        """ファイル選択ダイアログ"""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select File", os.path.expanduser("~/NGS"), file_filter
        )
        if file_path:
            line_edit.setText(file_path)

    def _browse_dir(self, line_edit):
        """ディレクトリ選択ダイアログ"""
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            line_edit.setText(dir_path)

    def get_config(self):
        """設定を取得"""
        return {
            "bam_files": self.bam_selector.get_files(),
            "bed_file": self.bed_edit.text().strip(),
            "control_bams": self.control_bam_selector.get_files(),
            "pon_file": self.pon_edit.text().strip(),
            "output_dir": self.output_dir_edit.text().strip(),
            "ploidy_model": self.ploidy_edit.text().strip(),
            "min_percentile": self.min_percentile_spin.value(),
            "max_percentile": self.max_percentile_spin.value(),
            "annotate": self.annotate_check.isChecked(),
        }

    def validate(self):
        """入力を検証"""
        config = self.get_config()
        errors = []

        if not config["bam_files"]:
            errors.append("解析対象のBAMファイルを選択してください")

        if not config["bed_file"]:
            errors.append("Intervals BEDファイルを指定してください")

        if not config["control_bams"] and not config["pon_file"]:
            errors.append("コントロールBAMまたは既存のPoNを指定してください")

        if config["control_bams"] and len(config["control_bams"]) < 10:
            errors.append(f"警告: コントロールBAMは10サンプル以上推奨です（現在: {len(config['control_bams'])}）")

        if not config["output_dir"]:
            errors.append("出力ディレクトリを指定してください")

        return errors


class ClinCNVPanel(QWidget):
    """ClinCNV設定パネル"""

    def __init__(self, config, parent=None):
        super().__init__(parent)
        self.config = config
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ヘッダー
        header = QLabel("ClinCNV - Clinical-Grade CNV Analysis")
        header.setFont(QFont("Arial", 14, QFont.Bold))
        header.setStyleSheet("color: #c0392b; padding: 10px;")
        layout.addWidget(header)

        # ツール説明フレーム
        desc_frame = QFrame()
        desc_frame.setStyleSheet("""
            QFrame {
                background-color: #fdf2f2;
                border: 1px solid #e8c4c4;
                border-radius: 8px;
                padding: 10px;
                margin-bottom: 10px;
            }
        """)
        desc_layout = QVBoxLayout(desc_frame)

        desc_title = QLabel("ClinCNVとは?")
        desc_title.setStyleSheet("font-weight: bold; color: #c0392b;")
        desc_layout.addWidget(desc_title)

        desc = QLabel(
            "ClinCNVは臨床検査向けに最適化されたCNV検出ツールです。\n\n"
            "主な特徴:\n"
            " ✓ 臨床グレードの高精度CNV検出\n"
            " ✓ WES/WGS両対応\n"
            " ✓ 詳細な品質スコア出力\n"
            " ✓ de novo CNV検出に最適化\n"
            " ✓ Trio解析で親子比較が可能\n\n"
            "推奨用途:\n"
            " - 臨床診断目的のCNV検出\n"
            " - Trio解析でのde novo CNV同定\n"
            " - 高品質なCNVコールが必要な場合\n\n"
            "注意: 正常コントロールがある場合、より高精度な検出が可能です。"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #555; font-size: 11px;")
        desc_layout.addWidget(desc)

        layout.addWidget(desc_frame)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # === 有効/無効チェックボックス ===
        self.enable_check = QCheckBox("ClinCNV解析を有効化")
        self.enable_check.setStyleSheet("font-weight: bold; font-size: 13px; color: #c0392b;")
        scroll_layout.addWidget(self.enable_check)

        # === 解析対象BAMファイル ===
        self.bam_selector = BAMFileSelector("解析対象 BAM ファイル")
        scroll_layout.addWidget(self.bam_selector)

        # === BEDファイル設定 ===
        bed_group = QGroupBox("Target BED ファイル (WESの場合必須)")
        bed_layout = QVBoxLayout()

        bed_row = QHBoxLayout()
        self.bed_edit = QLineEdit()
        self.bed_edit.setPlaceholderText("/path/to/target.bed")
        bed_row.addWidget(self.bed_edit)

        bed_browse = QPushButton("Browse...")
        bed_browse.clicked.connect(lambda: self._browse_file(self.bed_edit, "BED files (*.bed);;All files (*)"))
        bed_browse.setAccessibleName("ClinCNVターゲットBEDを参照")
        bed_browse.setFixedWidth(100)
        bed_row.addWidget(bed_browse)

        bed_layout.addLayout(bed_row)
        bed_group.setLayout(bed_layout)
        scroll_layout.addWidget(bed_group)

        # === コントロールディレクトリ ===
        control_group = QGroupBox("正常コントロール (オプション - 精度向上)")
        control_layout = QVBoxLayout()

        control_row = QHBoxLayout()
        control_row.addWidget(QLabel("コントロールカバレッジDir:"))
        self.control_dir_edit = QLineEdit()
        self.control_dir_edit.setPlaceholderText("/path/to/normal_coverage_dir (事前計算済みカバレッジ)")
        control_row.addWidget(self.control_dir_edit)
        control_browse = QPushButton("Browse...")
        control_browse.clicked.connect(lambda: self._browse_dir(self.control_dir_edit))
        control_browse.setAccessibleName("ClinCNVコントロールディレクトリを参照")
        control_browse.setFixedWidth(100)
        control_row.addWidget(control_browse)
        control_layout.addLayout(control_row)

        control_group.setLayout(control_layout)
        scroll_layout.addWidget(control_group)

        # === 出力設定 ===
        output_group = QGroupBox("出力設定")
        output_layout = QGridLayout()

        output_layout.addWidget(QLabel("出力ディレクトリ:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("/path/to/output/clincnv")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(lambda: self._browse_dir(self.output_dir_edit))
        output_browse.setAccessibleName("ClinCNV出力ディレクトリを参照")
        output_browse.setFixedWidth(100)
        output_layout.addWidget(output_browse, 0, 2)

        output_layout.addWidget(QLabel("スレッド数:"), 1, 0)
        self.threads_spin = QSpinBox()
        self.threads_spin.setRange(1, os.cpu_count() or 8)
        self.threads_spin.setValue(min(4, os.cpu_count() or 4))
        output_layout.addWidget(self.threads_spin, 1, 1)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        # === リファレンスゲノム設定 ===
        ref_group = QGroupBox("リファレンスゲノム設定")
        ref_layout = QVBoxLayout()

        ref_row = QHBoxLayout()
        ref_row.addWidget(QLabel("リファレンスゲノム:"))
        self.ref_combo = QComboBox()
        self.ref_combo.addItem("GRCh38 / hg38", "hg38")
        self.ref_combo.addItem("GRCh37 / hg19", "hg19")
        self.ref_combo.setCurrentIndex(0)  # デフォルトはhg38
        ref_row.addWidget(self.ref_combo)
        ref_row.addStretch()
        ref_layout.addLayout(ref_row)

        ref_note = QLabel("注意: BAMファイルとリファレンスのバージョンを一致させてください")
        ref_note.setStyleSheet("color: #666; font-size: 10px; font-style: italic;")
        ref_layout.addWidget(ref_note)

        ref_group.setLayout(ref_layout)
        scroll_layout.addWidget(ref_group)

        # === AnnotSV設定 ===
        annotsv_group = QGroupBox("AnnotSVアノテーション")
        annotsv_layout = QVBoxLayout()
        self.annotsv_check = QCheckBox("ClinCNV結果をAnnotSVでアノテーション")
        self.annotsv_check.setChecked(True)
        annotsv_layout.addWidget(self.annotsv_check)
        annotsv_group.setLayout(annotsv_layout)
        scroll_layout.addWidget(annotsv_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

    def _browse_file(self, line_edit, file_filter):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select File", os.path.expanduser("~/NGS"), file_filter
        )
        if file_path:
            line_edit.setText(file_path)

    def _browse_dir(self, line_edit):
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            line_edit.setText(dir_path)

    def get_config(self):
        return {
            "enabled": self.enable_check.isChecked(),
            "bam_files": self.bam_selector.get_files(),
            "bed_file": self.bed_edit.text().strip(),
            "control_dir": self.control_dir_edit.text().strip(),
            "output_dir": self.output_dir_edit.text().strip(),
            "threads": self.threads_spin.value(),
            "reference_genome": self.ref_combo.currentData(),  # hg38 or hg19
            "annotsv": self.annotsv_check.isChecked(),
        }

    def validate(self):
        config = self.get_config()
        errors = []
        if config["enabled"]:
            if not config["bam_files"]:
                errors.append("[ClinCNV] 解析対象のBAMファイルを選択してください")
            if not config["output_dir"]:
                errors.append("[ClinCNV] 出力ディレクトリを指定してください")
        return errors


class Excavator2Panel(QWidget):
    """Excavator2設定パネル"""

    def __init__(self, config, parent=None):
        super().__init__(parent)
        self.config = config
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ヘッダー
        header = QLabel("Excavator2 - WES-Optimized CNV Detection")
        header.setFont(QFont("Arial", 14, QFont.Bold))
        header.setStyleSheet("color: #2980b9; padding: 10px;")
        layout.addWidget(header)

        # ツール説明フレーム
        desc_frame = QFrame()
        desc_frame.setStyleSheet("""
            QFrame {
                background-color: #f0f8ff;
                border: 1px solid #b8d4e8;
                border-radius: 8px;
                padding: 10px;
                margin-bottom: 10px;
            }
        """)
        desc_layout = QVBoxLayout(desc_frame)

        desc_title = QLabel("Excavator2とは?")
        desc_title.setStyleSheet("font-weight: bold; color: #2980b9;")
        desc_layout.addWidget(desc_title)

        desc = QLabel(
            "Excavator2はWES（エクソーム）データに特化したCNV検出ツールです。\n\n"
            "主な特徴:\n"
            " ✓ エクソーム解析に最適化されたアルゴリズム\n"
            " ✓ 高感度・高特異度のCNV検出\n"
            " ✓ シングルサンプル解析対応\n"
            " ✓ 詳細なエクソンレベル解析\n"
            " ✓ コントロールサンプルで精度向上\n\n"
            "推奨用途:\n"
            " - WES（エクソーム）データのCNV検出\n"
            " - エクソンレベルの詳細なCNV解析\n"
            " - 単一サンプルのCNV検出\n\n"
            "⚠️ 注意: WESモード（TARGET_BED指定時）でのみ使用可能です。\n"
            "WGSデータにはCNVkitまたはClinCNVを使用してください。"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #555; font-size: 11px;")
        desc_layout.addWidget(desc)

        layout.addWidget(desc_frame)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # === 有効/無効チェックボックス ===
        self.enable_check = QCheckBox("Excavator2解析を有効化 (WESモード専用)")
        self.enable_check.setStyleSheet("font-weight: bold; font-size: 13px; color: #2980b9;")
        scroll_layout.addWidget(self.enable_check)

        # WES専用警告
        wes_warning = QLabel("⚠️ Excavator2はWES（エクソーム）データ専用です。TARGET_BEDが必須です。")
        wes_warning.setStyleSheet("color: #e67e22; font-weight: bold; padding: 5px; background: #fff8e1; border-radius: 4px;")
        scroll_layout.addWidget(wes_warning)

        # === 解析対象BAMファイル ===
        self.bam_selector = BAMFileSelector("解析対象 BAM ファイル")
        scroll_layout.addWidget(self.bam_selector)

        # === BEDファイル設定（必須） ===
        bed_group = QGroupBox("Target BED ファイル (必須)")
        bed_layout = QVBoxLayout()

        bed_row = QHBoxLayout()
        self.bed_edit = QLineEdit()
        self.bed_edit.setPlaceholderText("/path/to/exome_targets.bed (必須)")
        bed_row.addWidget(self.bed_edit)

        bed_browse = QPushButton("Browse...")
        bed_browse.clicked.connect(lambda: self._browse_file(self.bed_edit, "BED files (*.bed);;All files (*)"))
        bed_browse.setAccessibleName("Excavator2ターゲットBEDを参照")
        bed_browse.setFixedWidth(100)
        bed_row.addWidget(bed_browse)

        bed_layout.addLayout(bed_row)

        bed_note = QLabel("エクソームキャプチャのターゲット領域BEDファイルを指定してください。")
        bed_note.setStyleSheet("color: #595959; font-size: 11px;")
        bed_layout.addWidget(bed_note)

        bed_group.setLayout(bed_layout)
        scroll_layout.addWidget(bed_group)

        # === コントロールBAM ===
        control_group = QGroupBox("コントロール BAM (オプション - 精度向上)")
        control_layout = QVBoxLayout()

        self.control_bam_selector = BAMFileSelector("コントロール BAM ファイル")
        control_layout.addWidget(self.control_bam_selector)

        control_note = QLabel("正常サンプルのBAMを追加すると、CNV検出精度が向上します。")
        control_note.setStyleSheet("color: #595959; font-size: 11px;")
        control_layout.addWidget(control_note)

        control_group.setLayout(control_layout)
        scroll_layout.addWidget(control_group)

        # === 出力設定 ===
        output_group = QGroupBox("出力設定")
        output_layout = QGridLayout()

        output_layout.addWidget(QLabel("出力ディレクトリ:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("/path/to/output/excavator2")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(lambda: self._browse_dir(self.output_dir_edit))
        output_browse.setAccessibleName("Excavator2出力ディレクトリを参照")
        output_browse.setFixedWidth(100)
        output_layout.addWidget(output_browse, 0, 2)

        output_layout.addWidget(QLabel("スレッド数:"), 1, 0)
        self.threads_spin = QSpinBox()
        self.threads_spin.setRange(1, os.cpu_count() or 8)
        self.threads_spin.setValue(min(4, os.cpu_count() or 4))
        output_layout.addWidget(self.threads_spin, 1, 1)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        # === AnnotSV設定 ===
        annotsv_group = QGroupBox("AnnotSVアノテーション")
        annotsv_layout = QVBoxLayout()
        self.annotsv_check = QCheckBox("Excavator2結果をAnnotSVでアノテーション")
        self.annotsv_check.setChecked(True)
        annotsv_layout.addWidget(self.annotsv_check)
        annotsv_group.setLayout(annotsv_layout)
        scroll_layout.addWidget(annotsv_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

    def _browse_file(self, line_edit, file_filter):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select File", os.path.expanduser("~/NGS"), file_filter
        )
        if file_path:
            line_edit.setText(file_path)

    def _browse_dir(self, line_edit):
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            line_edit.setText(dir_path)

    def get_config(self):
        return {
            "enabled": self.enable_check.isChecked(),
            "bam_files": self.bam_selector.get_files(),
            "bed_file": self.bed_edit.text().strip(),
            "control_bams": self.control_bam_selector.get_files(),
            "output_dir": self.output_dir_edit.text().strip(),
            "threads": self.threads_spin.value(),
            "annotsv": self.annotsv_check.isChecked(),
        }

    def validate(self):
        config = self.get_config()
        errors = []
        if config["enabled"]:
            if not config["bam_files"]:
                errors.append("[Excavator2] 解析対象のBAMファイルを選択してください")
            if not config["bed_file"]:
                errors.append("[Excavator2] Target BEDファイルは必須です（WES専用ツール）")
            if not config["output_dir"]:
                errors.append("[Excavator2] 出力ディレクトリを指定してください")
        return errors


class CNVAnalysisGUI(QMainWindow):
    """CNV解析メインウィンドウ"""

    def __init__(self):
        super().__init__()
        self.config = get_config()
        self.worker = None
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        """UIをセットアップ"""
        self.setWindowTitle("CNV Analysis - CNVkit / GATK gCNV / ClinCNV / Excavator2")
        self.setWindowOpacity(0.92)   # 半透明
        self.setMinimumSize(900, 800)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # タイトル
        title_label = QLabel("CNV Analysis Tool")
        title_label.setFont(QFont("Arial", 20, QFont.Bold))
        title_label.setAlignment(Qt.AlignCenter)
        title_label.setStyleSheet("color: #2c3e50; padding: 10px;")
        main_layout.addWidget(title_label)

        subtitle = QLabel("Copy Number Variation Detection - CNVkit & GATK gCNV")
        subtitle.setAlignment(Qt.AlignCenter)
        subtitle.setStyleSheet("color: #595959; margin-bottom: 10px;")
        main_layout.addWidget(subtitle)

        # スプリッター（上部: 設定、下部: ログ）
        splitter = QSplitter(Qt.Vertical)

        # === タブウィジェット ===
        tab_widget = QTabWidget()

        # CNVkitタブ
        self.cnvkit_panel = CNVkitPanel(self.config)
        tab_widget.addTab(self.cnvkit_panel, "CNVkit")

        # gCNVタブ
        self.gcnv_panel = GCNVPanel(self.config)
        tab_widget.addTab(self.gcnv_panel, "GATK gCNV")

        # ClinCNVタブ
        self.clincnv_panel = ClinCNVPanel(self.config)
        tab_widget.addTab(self.clincnv_panel, "ClinCNV")

        # Excavator2タブ
        self.excavator2_panel = Excavator2Panel(self.config)
        tab_widget.addTab(self.excavator2_panel, "Excavator2")

        # タブスタイル
        tab_widget.setStyleSheet("""
            QTabWidget::pane {
                border: 1px solid #bdc3c7;
                border-radius: 5px;
            }
            QTabBar::tab {
                background-color: #ecf0f1;
                padding: 10px 30px;
                margin-right: 2px;
                border-top-left-radius: 5px;
                border-top-right-radius: 5px;
                font-weight: bold;
            }
            QTabBar::tab:selected {
                background-color: #3498db;
                color: white;
            }
            QTabBar::tab:hover:!selected {
                background-color: #bdc3c7;
            }
        """)

        splitter.addWidget(tab_widget)

        # === ログ/出力エリア ===
        log_group = QGroupBox("実行ログ")
        log_layout = QVBoxLayout()

        self.log_text = QTextEdit()
        self.log_text.setReadOnly(True)
        self.log_text.setFont(QFont("Consolas", 10))
        self.log_text.setStyleSheet("""
            QTextEdit {
                background-color: #2c3e50;
                color: #ecf0f1;
                border: none;
            }
        """)
        log_layout.addWidget(self.log_text)

        # プログレスバー
        self.progress_bar = QProgressBar()
        self.progress_bar.setTextVisible(True)
        self.progress_bar.setValue(0)
        log_layout.addWidget(self.progress_bar)

        log_group.setLayout(log_layout)
        splitter.addWidget(log_group)

        splitter.setSizes([500, 200])
        main_layout.addWidget(splitter)

        # === 実行ボタン ===
        btn_layout = QHBoxLayout()

        self.run_cnvkit_btn = QPushButton("CNVkit 実行")
        self.run_cnvkit_btn.setStyleSheet("""
            QPushButton {
                background-color: #8e44ad;
                color: white;
                font-weight: bold;
                font-size: 14px;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #7d3c98;
            }
            QPushButton:focus {
                outline: 3px solid #E69F00;
                outline-offset: 2px;
            }
            QPushButton:disabled {
                background-color: #bdc3c7;
            }
        """)
        self.run_cnvkit_btn.clicked.connect(self.run_cnvkit)
        btn_layout.addWidget(self.run_cnvkit_btn)

        self.run_gcnv_btn = QPushButton("gCNV 実行")
        self.run_gcnv_btn.setStyleSheet("""
            QPushButton {
                background-color: #16a085;
                color: white;
                font-weight: bold;
                font-size: 14px;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #138d75;
            }
            QPushButton:focus {
                outline: 3px solid #E69F00;
                outline-offset: 2px;
            }
            QPushButton:disabled {
                background-color: #bdc3c7;
            }
        """)
        self.run_gcnv_btn.clicked.connect(self.run_gcnv)
        btn_layout.addWidget(self.run_gcnv_btn)

        # ClinCNV実行ボタン
        self.run_clincnv_btn = QPushButton("ClinCNV 実行")
        self.run_clincnv_btn.setStyleSheet("""
            QPushButton {
                background-color: #c0392b;
                color: white;
                font-weight: bold;
                font-size: 14px;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #a93226;
            }
            QPushButton:focus {
                outline: 3px solid #E69F00;
                outline-offset: 2px;
            }
            QPushButton:disabled {
                background-color: #bdc3c7;
            }
        """)
        self.run_clincnv_btn.clicked.connect(self.run_clincnv)
        btn_layout.addWidget(self.run_clincnv_btn)

        # Excavator2実行ボタン
        self.run_excavator2_btn = QPushButton("Excavator2 実行")
        self.run_excavator2_btn.setStyleSheet("""
            QPushButton {
                background-color: #2980b9;
                color: white;
                font-weight: bold;
                font-size: 14px;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #2471a3;
            }
            QPushButton:focus {
                outline: 3px solid #E69F00;
                outline-offset: 2px;
            }
            QPushButton:disabled {
                background-color: #bdc3c7;
            }
        """)
        self.run_excavator2_btn.clicked.connect(self.run_excavator2)
        btn_layout.addWidget(self.run_excavator2_btn)

        self.stop_btn = QPushButton("停止")
        self.stop_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                font-size: 14px;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #c0392b;
            }
            QPushButton:focus {
                outline: 3px solid #E69F00;
                outline-offset: 2px;
            }
            QPushButton:disabled {
                background-color: #bdc3c7;
            }
        """)
        self.stop_btn.clicked.connect(self.stop_analysis)
        self.stop_btn.setEnabled(False)
        btn_layout.addWidget(self.stop_btn)

        main_layout.addLayout(btn_layout)

        # ステータスバー
        self.statusBar().showMessage("Ready")

    def setup_style(self):
        """アプリケーションスタイルを設定"""
        self.setStyleSheet("""
            QMainWindow {
                background-color: #f5f6fa;
            }
            QGroupBox {
                font-weight: bold;
                border: 2px solid #bdc3c7;
                border-radius: 5px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 5px;
            }
            QLineEdit {
                padding: 8px;
                border: 1px solid #bdc3c7;
                border-radius: 4px;
            }
            QLineEdit:focus {
                border: 2px solid #3498db;
            }
            QSpinBox, QDoubleSpinBox, QComboBox {
                padding: 6px;
                border: 1px solid #bdc3c7;
                border-radius: 4px;
            }
            QListWidget {
                border: 1px solid #bdc3c7;
                border-radius: 4px;
            }
        """)

    def log(self, message):
        """ログにメッセージを追加"""
        timestamp = datetime.now().strftime("%H:%M:%S")
        self.log_text.append(f"[{timestamp}] {message}")
        self.log_text.verticalScrollBar().setValue(
            self.log_text.verticalScrollBar().maximum()
        )

    def run_cnvkit(self):
        """CNVkitを実行"""
        errors = self.cnvkit_panel.validate()
        if errors:
            QMessageBox.warning(self, "入力エラー", "\n".join(errors))
            return

        config = self.cnvkit_panel.get_config()
        self._run_cnvkit_analysis(config)

    def _run_cnvkit_analysis(self, config):
        """CNVkit解析を実行"""
        _sq = shlex.quote
        self.log("=== CNVkit 解析準備中 ===")

        # 出力ディレクトリ作成
        output_dir = config["output_dir"]
        os.makedirs(output_dir, exist_ok=True)

        # スクリプト生成
        script_path = os.path.join(output_dir, "run_cnvkit.sh")

        script_content = f"""#!/bin/bash
set -e

# CNVkit Analysis Script
# Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

OUTPUT_DIR={_sq(output_dir)}
THREADS={config["threads"]}

echo "Starting CNVkit analysis..."

# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate cnvkit

cd "$OUTPUT_DIR"

"""

        bam_files = config["bam_files"]
        bed_file = config["bed_file"]
        control_bams = config["control_bams"]
        ref_cnn = config["reference_cnn"]

        if ref_cnn:
            # 既存のリファレンスを使用
            script_content += f"""
# Using existing reference
REFERENCE={_sq(ref_cnn)}
"""
        elif control_bams:
            # コントロールからリファレンス作成
            control_list = " ".join(_sq(b) for b in control_bams)
            if bed_file:
                script_content += f"""
# Create reference from control BAMs (WES mode)
echo "Creating reference from control BAMs..."
cnvkit.py batch \\
    --normal {control_list} \\
    --targets {_sq(bed_file)} \\
    --fasta /home/user/NGS/refs/Homo_sapiens_assembly38.fasta \\
    --output-reference "$OUTPUT_DIR/reference.cnn" \\
    --output-dir "$OUTPUT_DIR/controls" \\
    -p $THREADS

REFERENCE="$OUTPUT_DIR/reference.cnn"
"""
            else:
                script_content += f"""
# Create reference from control BAMs (WGS mode)
echo "Creating reference from control BAMs..."
cnvkit.py batch \\
    --normal {control_list} \\
    --method wgs \\
    --fasta /home/user/NGS/refs/Homo_sapiens_assembly38.fasta \\
    --output-reference "$OUTPUT_DIR/reference.cnn" \\
    --output-dir "$OUTPUT_DIR/controls" \\
    -p $THREADS

REFERENCE="$OUTPUT_DIR/reference.cnn"
"""
        else:
            # フラットリファレンス（コントロールなし）
            if bed_file:
                script_content += f"""
# Create flat reference (no controls)
echo "Creating flat reference..."
cnvkit.py target {_sq(bed_file)} --split -o "$OUTPUT_DIR/targets.bed"
cnvkit.py antitarget {_sq(bed_file)} -o "$OUTPUT_DIR/antitargets.bed"
cnvkit.py reference -o "$OUTPUT_DIR/flat_reference.cnn" \\
    --fasta /home/user/NGS/refs/Homo_sapiens_assembly38.fasta \\
    -t "$OUTPUT_DIR/targets.bed" \\
    -a "$OUTPUT_DIR/antitargets.bed"

REFERENCE="$OUTPUT_DIR/flat_reference.cnn"
"""
            else:
                script_content += f"""
# Create WGS flat reference
echo "Creating WGS flat reference..."
cnvkit.py reference -o "$OUTPUT_DIR/flat_reference.cnn" \\
    --fasta /home/user/NGS/refs/Homo_sapiens_assembly38.fasta

REFERENCE="$OUTPUT_DIR/flat_reference.cnn"
"""

        # 各サンプルの解析
        for bam in bam_files:
            sample_name = os.path.basename(bam).replace(".bam", "")
            script_content += f"""
# Analyze sample: {sample_name}
SAMPLE_BAM={_sq(bam)}
SAMPLE_NAME={_sq(sample_name)}
echo "Analyzing $SAMPLE_NAME..."
cnvkit.py batch "$SAMPLE_BAM" \\
    --reference "$REFERENCE" \\
    --output-dir "$OUTPUT_DIR/$SAMPLE_NAME" \\
    -p $THREADS \\
    --scatter --diagram

"""

        script_content += """
echo "CNVkit analysis completed!"
echo "Results are in: $OUTPUT_DIR"
"""

        with open(script_path, "w") as f:
            f.write(script_content)
        os.chmod(script_path, 0o755)

        self.log(f"Script saved: {script_path}")

        # 実行
        self._start_worker(["bash", script_path], "CNVkit")

    def run_gcnv(self):
        """GATK gCNVを実行"""
        errors = self.gcnv_panel.validate()
        # 警告メッセージは表示するが、続行を許可
        warnings = [e for e in errors if e.startswith("警告:")]
        errors = [e for e in errors if not e.startswith("警告:")]

        if errors:
            QMessageBox.warning(self, "入力エラー", "\n".join(errors))
            return

        if warnings:
            reply = QMessageBox.question(
                self, "警告",
                "\n".join(warnings) + "\n\n続行しますか？",
                QMessageBox.Yes | QMessageBox.No
            )
            if reply == QMessageBox.No:
                return

        config = self.gcnv_panel.get_config()
        self._run_gcnv_analysis(config)

    def _run_gcnv_analysis(self, config):
        """GATK gCNV解析を実行"""
        _sq = shlex.quote
        self.log("=== GATK gCNV 解析準備中 ===")

        # 出力ディレクトリ作成
        output_dir = config["output_dir"]
        os.makedirs(output_dir, exist_ok=True)

        # スクリプト生成
        script_path = os.path.join(output_dir, "run_gcnv.sh")

        script_content = f"""#!/bin/bash
set -e

# GATK gCNV Analysis Script
# Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

OUTPUT_DIR={_sq(output_dir)}
GATK="/home/user/NGS/tools/gatk-4.5.0.0/gatk"
REF="/home/user/NGS/refs/Homo_sapiens_assembly38.fasta"
INTERVALS={_sq(config["bed_file"])}

echo "Starting GATK gCNV analysis..."

cd "$OUTPUT_DIR"

"""

        bam_files = config["bam_files"]
        control_bams = config["control_bams"]
        pon_file = config["pon_file"]

        # Step 1: PreprocessIntervals
        script_content += f"""
# Step 1: Preprocess Intervals
echo "Preprocessing intervals..."
$GATK PreprocessIntervals \\
    -R "$REF" \\
    -L "$INTERVALS" \\
    --bin-length 0 \\
    --interval-merging-rule OVERLAPPING_ONLY \\
    -O "$OUTPUT_DIR/preprocessed_intervals.interval_list"

"""

        # Step 2: CollectReadCounts for all BAMs
        script_content += """
# Step 2: Collect Read Counts
echo "Collecting read counts..."

"""

        all_bams = bam_files + (control_bams if not pon_file else [])
        for bam in all_bams:
            sample_name = os.path.basename(bam).replace(".bam", "")
            script_content += f"""
SAMPLE_BAM={_sq(bam)}
SAMPLE_NAME={_sq(sample_name)}
echo "Processing $SAMPLE_NAME..."
$GATK CollectReadCounts \\
    -I "$SAMPLE_BAM" \\
    -L "$OUTPUT_DIR/preprocessed_intervals.interval_list" \\
    --interval-merging-rule OVERLAPPING_ONLY \\
    -O "$OUTPUT_DIR/counts/${{SAMPLE_NAME}}.counts.hdf5"

"""

        if not pon_file and control_bams:
            # Step 3: Create PoN from control samples
            # コントロールサンプル名をシェル変数として定義（シェルインジェクション防止）
            for i, b in enumerate(control_bams):
                ctrl_name = os.path.basename(b).replace(".bam", "")
                script_content += f"""CTRL_{i}={_sq(ctrl_name)}
"""
            control_counts = " ".join([
                f'-I "$OUTPUT_DIR/counts/${{CTRL_{i}}}.counts.hdf5"'
                for i in range(len(control_bams))
            ])

            script_content += f"""
# Step 3: Create Panel of Normals
echo "Creating Panel of Normals..."
mkdir -p "$OUTPUT_DIR/pon"

$GATK DetermineGermlineContigPloidy \\
    -L "$OUTPUT_DIR/preprocessed_intervals.interval_list" \\
    {control_counts} \\
    --contig-ploidy-priors /home/user/NGS/refs/contig_ploidy_priors.tsv \\
    --output "$OUTPUT_DIR/pon" \\
    --output-prefix ploidy

$GATK GermlineCNVCaller \\
    --run-mode COHORT \\
    -L "$OUTPUT_DIR/preprocessed_intervals.interval_list" \\
    {control_counts} \\
    --contig-ploidy-calls "$OUTPUT_DIR/pon/ploidy-calls" \\
    --output "$OUTPUT_DIR/pon" \\
    --output-prefix cohort_cnv

PON_MODEL="$OUTPUT_DIR/pon/cohort_cnv-model"
"""
        elif pon_file:
            script_content += f"""
# Using existing PoN
PON_MODEL={_sq(pon_file)}
"""

        # Step 4: Call CNVs on case samples
        for bam in bam_files:
            sample_name = os.path.basename(bam).replace(".bam", "")
            script_content += f"""
# Step 4: Call CNVs for {sample_name}
CASE_SAMPLE={_sq(sample_name)}
echo "Calling CNVs for $CASE_SAMPLE..."

$GATK DetermineGermlineContigPloidy \\
    -I "$OUTPUT_DIR/counts/${{CASE_SAMPLE}}.counts.hdf5" \\
    --model "$OUTPUT_DIR/pon/ploidy-model" \\
    --output "$OUTPUT_DIR/$CASE_SAMPLE" \\
    --output-prefix "${{CASE_SAMPLE}}_ploidy"

$GATK GermlineCNVCaller \\
    --run-mode CASE \\
    -I "$OUTPUT_DIR/counts/${{CASE_SAMPLE}}.counts.hdf5" \\
    --contig-ploidy-calls "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_ploidy-calls" \\
    --model "$PON_MODEL" \\
    --output "$OUTPUT_DIR/$CASE_SAMPLE" \\
    --output-prefix "${{CASE_SAMPLE}}_cnv"

# Step 5: Postprocess CNV calls
$GATK PostprocessGermlineCNVCalls \\
    --model-shard-path "$PON_MODEL" \\
    --calls-shard-path "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_cnv-calls" \\
    --allosomal-contig chrX --allosomal-contig chrY \\
    --contig-ploidy-calls "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_ploidy-calls" \\
    --sample-index 0 \\
    --output-genotyped-intervals "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_genotyped_intervals.vcf.gz" \\
    --output-genotyped-segments "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_genotyped_segments.vcf.gz" \\
    --sequence-dictionary "$REF.dict"

"""

        script_content += """
echo "GATK gCNV analysis completed!"
echo "Results are in: $OUTPUT_DIR"
"""

        with open(script_path, "w") as f:
            f.write(script_content)
        os.chmod(script_path, 0o755)

        self.log(f"Script saved: {script_path}")

        # 実行
        self._start_worker(["bash", script_path], "GATK gCNV")

    def run_both(self):
        """両方を実行（順次）"""
        # まずCNVkitの検証
        cnvkit_errors = self.cnvkit_panel.validate()
        gcnv_errors = self.gcnv_panel.validate()

        all_errors = []
        if cnvkit_errors:
            all_errors.append("【CNVkit】\n" + "\n".join(cnvkit_errors))

        gcnv_real_errors = [e for e in gcnv_errors if not e.startswith("警告:")]
        if gcnv_real_errors:
            all_errors.append("【gCNV】\n" + "\n".join(gcnv_real_errors))

        if all_errors:
            QMessageBox.warning(self, "入力エラー", "\n\n".join(all_errors))
            return

        # まずCNVkitを実行
        self.log("=== 両方実行モード: CNVkit → gCNV ===")
        self.run_cnvkit()
        # gCNVはCNVkit完了後に実行（finished_signalで連携）
        self._pending_gcnv = True

    def _start_worker(self, command, tool_name):
        """ワーカースレッドを開始"""
        self.worker = CNVWorker(command, tool_name)
        self.worker.output_signal.connect(self.log)
        self.worker.finished_signal.connect(self._on_finished)
        self.worker.progress_signal.connect(self.progress_bar.setValue)

        self._set_running_state(True)
        self.worker.start()

    def _on_finished(self, return_code, tool_name):
        """解析完了時の処理"""
        self._set_running_state(False)

        if return_code == 0:
            self.log(f"=== {tool_name} 解析完了 ===")
            self.statusBar().showMessage(f"{tool_name} completed successfully")
            self.progress_bar.setValue(100)

            # 両方実行モードの場合、gCNVを続行
            if hasattr(self, '_pending_gcnv') and self._pending_gcnv:
                self._pending_gcnv = False
                self.log("\n")
                config = self.gcnv_panel.get_config()
                self._run_gcnv_analysis(config)
        else:
            self.log(f"=== {tool_name} 解析エラー (code: {return_code}) ===")
            self.statusBar().showMessage(f"{tool_name} failed")
            QMessageBox.critical(self, "エラー", f"{tool_name}の実行中にエラーが発生しました")

            # エラー時は連続実行を中止
            if hasattr(self, '_pending_gcnv'):
                self._pending_gcnv = False

    def _set_running_state(self, running):
        """実行中の状態を設定"""
        self.run_cnvkit_btn.setEnabled(not running)
        self.run_gcnv_btn.setEnabled(not running)
        self.run_clincnv_btn.setEnabled(not running)
        self.run_excavator2_btn.setEnabled(not running)
        self.stop_btn.setEnabled(running)

        if running:
            self.progress_bar.setValue(0)
            self.statusBar().showMessage("Running...")

    def run_clincnv(self):
        """ClinCNVを実行"""
        errors = self.clincnv_panel.validate()
        if errors:
            QMessageBox.warning(self, "入力エラー", "\n".join(errors))
            return

        config = self.clincnv_panel.get_config()
        if not config["enabled"]:
            QMessageBox.warning(self, "警告", "ClinCNV解析が有効化されていません。\nチェックボックスをオンにしてください。")
            return

        self._run_clincnv_analysis(config)

    def _run_clincnv_analysis(self, config):
        """ClinCNV解析を実行"""
        self.log("=== ClinCNV 解析準備中 ===")

        # 出力ディレクトリ作成
        output_dir = config["output_dir"]
        os.makedirs(output_dir, exist_ok=True)

        # スクリプトパス
        script_path = f"{SCRIPTS_DIR}/run_clincnv_singleton.sh"

        # 各BAMファイルに対して解析を実行
        for bam_file in config["bam_files"]:
            sample_name = os.path.basename(bam_file).replace(".bam", "")
            sample_output = os.path.join(output_dir, sample_name)

            command = [
                "bash", script_path,
                "--bam", bam_file,
                "--output", sample_output,
                "--threads", str(config["threads"])
            ]

            if config["bed_file"]:
                command.extend(["--bed", config["bed_file"]])

            if config["control_dir"]:
                command.extend(["--control", config["control_dir"]])

            self.log(f"Processing: {sample_name}")
            self._start_worker(command, f"ClinCNV ({sample_name})")

    def run_excavator2(self):
        """Excavator2を実行"""
        errors = self.excavator2_panel.validate()
        if errors:
            QMessageBox.warning(self, "入力エラー", "\n".join(errors))
            return

        config = self.excavator2_panel.get_config()
        if not config["enabled"]:
            QMessageBox.warning(self, "警告", "Excavator2解析が有効化されていません。\nチェックボックスをオンにしてください。")
            return

        self._run_excavator2_analysis(config)

    def _run_excavator2_analysis(self, config):
        """Excavator2解析を実行"""
        _sq = shlex.quote
        self.log("=== Excavator2 解析準備中 ===")

        # 出力ディレクトリ作成
        output_dir = config["output_dir"]
        os.makedirs(output_dir, exist_ok=True)

        # スクリプト生成
        script_path = os.path.join(output_dir, "run_excavator2.sh")

        script_content = f"""#!/bin/bash
set -e

# Excavator2 Analysis Script
# Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

OUTPUT_DIR={_sq(output_dir)}
BED_FILE={_sq(config["bed_file"])}
THREADS={config["threads"]}

echo "Starting Excavator2 analysis..."

# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate excavator2

cd "$OUTPUT_DIR"

"""

        bam_files = config["bam_files"]
        control_bams = config["control_bams"]

        # 各サンプルの解析
        for bam in bam_files:
            sample_name = os.path.basename(bam).replace(".bam", "")
            script_content += f"""
# Analyze sample: {sample_name}
SAMPLE_BAM={_sq(bam)}
SAMPLE_NAME={_sq(sample_name)}
echo "Analyzing $SAMPLE_NAME..."

# Note: Excavator2の実際のコマンドはインストール方法によって異なります
# 以下は一般的な使用例です

# ReadCount
ReadCount \\
    --target "$BED_FILE" \\
    --bam "$SAMPLE_BAM" \\
    --output "$OUTPUT_DIR/${{SAMPLE_NAME}}_readcount.txt" \\
    --threads $THREADS

"""

        script_content += """
echo "Excavator2 analysis completed!"
echo "Results are in: $OUTPUT_DIR"
"""

        with open(script_path, "w") as f:
            f.write(script_content)
        os.chmod(script_path, 0o755)

        self.log(f"Script saved: {script_path}")
        self.log("注意: Excavator2は別途インストールと設定が必要です")

        # 実行
        self._start_worker(["bash", script_path], "Excavator2")

    def stop_analysis(self):
        """解析を停止"""
        if self.worker:
            self.worker.stop()
            self.log("=== 解析を停止しました ===")
            self._set_running_state(False)
            self.statusBar().showMessage("Stopped")

            # 連続実行も中止
            if hasattr(self, '_pending_gcnv'):
                self._pending_gcnv = False


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')

    window = CNVAnalysisGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
