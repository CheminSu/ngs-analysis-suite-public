#!/usr/bin/env python3
"""
Family Analysis GUI - Trio Relatedness & QC
============================================
家族解析（Trio）用GUIアプリケーション

機能:
- FASTQ/BAMファイルからのTrio解析
- 親子関係の確認（Relatedness）
- 家族間一致率計算
- メンデル遺伝エラー検出
- 性別判定

使用ツール:
- Somalier: 高速関係性解析
- Peddy: 家族関係検証
- bcftools: メンデル遺伝エラー

使用方法:
    python family_analysis_gui.py

必要なパッケージ:
    pip install PyQt5

作成日: 2026-01-09
"""

import sys
import os
import subprocess
import re
import shlex
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QFrame, QSplitter,
    QScrollArea, QTableWidget, QTableWidgetItem, QHeaderView,
    QSizePolicy, QDialog, QDialogButtonBox, QRadioButton, QButtonGroup
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QColor, QBrush

# ローカルモジュール
sys.path.insert(0, str(Path(__file__).parent))
from core.config import get_config
from core.utils import extract_sample_id_from_fastq
from core.workers import AnalysisWorker

# パス設定 (get_config()から取得)
_cfg = get_config()
SCRIPTS_DIR = _cfg.paths.scripts_dir
TOOLS_DIR = _cfg.paths.tools_dir
REFS_DIR = _cfg.paths.refs_dir

# リファレンス
REFERENCE_FASTA = _cfg.paths.ref_genome or f"{REFS_DIR}/Homo_sapiens_assembly38.fasta"
SOMALIER_SITES = _cfg.paths.somalier_sites or f"{REFS_DIR}/somalier/sites.hg38.vcf.gz"


class FamilyWorker(AnalysisWorker):
    """家族解析実行用のワーカースレッド (AnalysisWorkerを継承)"""
    result_signal = pyqtSignal(dict)

    def __init__(self, command, script_path=None):
        task_name = "家族解析"
        super().__init__(command, task_name)
        self.script_path = script_path

    def run(self):
        """解析を実行"""
        if self.script_path:
            self.output_signal.emit(f"Script: {self.script_path}")
        super().run()


class SampleInputWidget(QGroupBox):
    """サンプル入力用のウィジェット"""

    sample_changed = pyqtSignal()

    def __init__(self, title, sample_type, parent=None):
        super().__init__(title, parent)
        self.sample_type = sample_type
        self.input_mode = "fastq"  # "fastq" or "bam"
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # 入力モード選択
        mode_layout = QHBoxLayout()
        self.mode_group = QButtonGroup(self)

        self.fastq_radio = QRadioButton("FASTQ")
        self.fastq_radio.setChecked(True)
        self.fastq_radio.toggled.connect(self._on_mode_changed)
        self.mode_group.addButton(self.fastq_radio)
        mode_layout.addWidget(self.fastq_radio)

        self.bam_radio = QRadioButton("BAM")
        self.bam_radio.toggled.connect(self._on_mode_changed)
        self.mode_group.addButton(self.bam_radio)
        mode_layout.addWidget(self.bam_radio)

        mode_layout.addStretch()
        layout.addLayout(mode_layout)

        # サンプルID
        id_layout = QHBoxLayout()
        id_layout.addWidget(QLabel("Sample ID:"))
        self.id_edit = QLineEdit()
        self.id_edit.setPlaceholderText(f"{self.sample_type} ID (自動入力)")
        self.id_edit.textChanged.connect(lambda: self.sample_changed.emit())
        id_layout.addWidget(self.id_edit)
        layout.addLayout(id_layout)

        # FASTQモード用
        self.fastq_widget = QWidget()
        fastq_layout = QGridLayout(self.fastq_widget)
        fastq_layout.setContentsMargins(0, 0, 0, 0)

        fastq_layout.addWidget(QLabel("FASTQ R1:"), 0, 0)
        self.r1_edit = QLineEdit()
        self.r1_edit.setPlaceholderText("Select R1 FASTQ file")
        fastq_layout.addWidget(self.r1_edit, 0, 1)
        self.r1_btn = QPushButton("Browse...")
        self.r1_btn.setFixedWidth(80)
        self.r1_btn.clicked.connect(lambda: self._browse_fastq(self.r1_edit, is_r1=True))
        fastq_layout.addWidget(self.r1_btn, 0, 2)

        fastq_layout.addWidget(QLabel("FASTQ R2:"), 1, 0)
        self.r2_edit = QLineEdit()
        self.r2_edit.setPlaceholderText("Select R2 FASTQ file")
        fastq_layout.addWidget(self.r2_edit, 1, 1)
        self.r2_btn = QPushButton("Browse...")
        self.r2_btn.setFixedWidth(80)
        self.r2_btn.clicked.connect(lambda: self._browse_fastq(self.r2_edit, is_r1=False))
        fastq_layout.addWidget(self.r2_btn, 1, 2)

        layout.addWidget(self.fastq_widget)

        # BAMモード用
        self.bam_widget = QWidget()
        bam_layout = QHBoxLayout(self.bam_widget)
        bam_layout.setContentsMargins(0, 0, 0, 0)

        bam_layout.addWidget(QLabel("BAM:"))
        self.bam_edit = QLineEdit()
        self.bam_edit.setPlaceholderText("Select BAM file")
        self.bam_edit.textChanged.connect(lambda: self.sample_changed.emit())
        bam_layout.addWidget(self.bam_edit)
        self.bam_btn = QPushButton("Browse...")
        self.bam_btn.setFixedWidth(80)
        self.bam_btn.clicked.connect(self._browse_bam)
        bam_layout.addWidget(self.bam_btn)

        layout.addWidget(self.bam_widget)
        self.bam_widget.hide()

        # 性別（オプション）
        sex_layout = QHBoxLayout()
        sex_layout.addWidget(QLabel("Sex:"))
        self.sex_combo = QComboBox()
        self.sex_combo.addItems(["Unknown", "Male", "Female"])
        self.sex_combo.setFixedWidth(100)
        sex_layout.addWidget(self.sex_combo)
        sex_layout.addStretch()
        layout.addLayout(sex_layout)

    def _on_mode_changed(self):
        """入力モードが変更された時"""
        if self.fastq_radio.isChecked():
            self.input_mode = "fastq"
            self.fastq_widget.show()
            self.bam_widget.hide()
        else:
            self.input_mode = "bam"
            self.fastq_widget.hide()
            self.bam_widget.show()
        self.sample_changed.emit()

    def _browse_fastq(self, line_edit, is_r1=False):
        """FASTQファイル選択"""
        start_dir = os.path.expanduser("~/NGS")
        if self.r1_edit.text():
            start_dir = os.path.dirname(self.r1_edit.text())

        file_path, _ = QFileDialog.getOpenFileName(
            self,
            f"Select FASTQ file for {self.sample_type}",
            start_dir,
            "FASTQ files (*.fastq.gz *.fq.gz *.fastq *.fq);;All files (*)"
        )
        if file_path:
            line_edit.setText(file_path)

            if is_r1:
                # サンプルID自動抽出
                if not self.id_edit.text():
                    sample_id = extract_sample_id_from_fastq(file_path)
                    if sample_id:
                        self.id_edit.setText(sample_id)

                # R2自動検出
                if not self.r2_edit.text():
                    r2_path = self._auto_detect_r2(file_path)
                    if r2_path:
                        self.r2_edit.setText(r2_path)

            self.sample_changed.emit()

    def _auto_detect_r2(self, r1_path):
        """R1パスからR2パスを自動検出"""
        r1_dir = os.path.dirname(r1_path)
        r1_name = os.path.basename(r1_path)

        patterns = [
            (r'_R1([._])', r'_R2\1'),
            (r'_1\.', r'_2.'),
            (r'\.R1\.', r'.R2.'),
            (r'_R1\.', r'_R2.'),
        ]

        for pattern, replacement in patterns:
            r2_name = re.sub(pattern, replacement, r1_name, flags=re.IGNORECASE)
            if r2_name != r1_name:
                r2_path = os.path.join(r1_dir, r2_name)
                if os.path.exists(r2_path):
                    return r2_path
        return None

    def _browse_bam(self):
        """BAMファイル選択"""
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            f"Select BAM file for {self.sample_type}",
            os.path.expanduser("~/NGS"),
            "BAM files (*.bam);;All files (*)"
        )
        if file_path:
            self.bam_edit.setText(file_path)

            # サンプルID自動抽出
            if not self.id_edit.text():
                sample_id = os.path.basename(file_path).replace(".bam", "")
                self.id_edit.setText(sample_id)

            self.sample_changed.emit()

    def get_data(self):
        """入力データを取得"""
        sex_map = {"Unknown": 0, "Male": 1, "Female": 2}
        return {
            'id': self.id_edit.text().strip(),
            'mode': self.input_mode,
            'r1': self.r1_edit.text().strip() if self.input_mode == "fastq" else "",
            'r2': self.r2_edit.text().strip() if self.input_mode == "fastq" else "",
            'bam': self.bam_edit.text().strip() if self.input_mode == "bam" else "",
            'sex': sex_map.get(self.sex_combo.currentText(), 0)
        }

    def is_valid(self):
        """入力が有効かチェック"""
        data = self.get_data()
        if not data['id']:
            return False
        if data['mode'] == 'fastq':
            return bool(data['r1'] and data['r2'])
        else:
            return bool(data['bam'])

    def clear(self):
        """入力をクリア"""
        self.id_edit.clear()
        self.r1_edit.clear()
        self.r2_edit.clear()
        self.bam_edit.clear()
        self.sex_combo.setCurrentIndex(0)


class ResultsWidget(QWidget):
    """解析結果表示ウィジェット"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # 関係性マトリックス
        rel_group = QGroupBox("Relatedness Matrix (関係性マトリックス)")
        rel_layout = QVBoxLayout()

        self.rel_table = QTableWidget()
        self.rel_table.setMinimumHeight(150)
        rel_layout.addWidget(self.rel_table)

        rel_legend = QLabel(
            "IBS0: 両アリルが異なる / IBS2: 両アリルが同一 / "
            "Relatedness: 期待値 (親子=0.5, 無関係=0)"
        )
        rel_legend.setStyleSheet("color: #595959; font-size: 11px;")
        rel_legend.setWordWrap(True)
        rel_layout.addWidget(rel_legend)

        rel_group.setLayout(rel_layout)
        layout.addWidget(rel_group)

        # サマリー
        summary_group = QGroupBox("Summary (サマリー)")
        summary_layout = QGridLayout()

        summary_layout.addWidget(QLabel("親子関係確認:"), 0, 0)
        self.parent_child_label = QLabel("-")
        self.parent_child_label.setFont(QFont("Arial", 12, QFont.Bold))
        summary_layout.addWidget(self.parent_child_label, 0, 1)

        summary_layout.addWidget(QLabel("メンデル遺伝エラー率:"), 1, 0)
        self.mendelian_label = QLabel("-")
        self.mendelian_label.setFont(QFont("Arial", 12, QFont.Bold))
        summary_layout.addWidget(self.mendelian_label, 1, 1)

        summary_layout.addWidget(QLabel("性別判定:"), 2, 0)
        self.sex_label = QLabel("-")
        self.sex_label.setFont(QFont("Arial", 12, QFont.Bold))
        summary_layout.addWidget(self.sex_label, 2, 1)

        summary_layout.addWidget(QLabel("サンプル一致率:"), 3, 0)
        self.concordance_label = QLabel("-")
        self.concordance_label.setFont(QFont("Arial", 12, QFont.Bold))
        summary_layout.addWidget(self.concordance_label, 3, 1)

        summary_group.setLayout(summary_layout)
        layout.addWidget(summary_group)

        # 詳細結果
        detail_group = QGroupBox("Detailed Results (詳細)")
        detail_layout = QVBoxLayout()

        self.detail_table = QTableWidget()
        self.detail_table.setMinimumHeight(200)
        detail_layout.addWidget(self.detail_table)

        detail_group.setLayout(detail_layout)
        layout.addWidget(detail_group)

    def update_results(self, results):
        """結果を更新"""
        # 関係性マトリックス
        if 'relatedness' in results:
            rel = results['relatedness']
            samples = list(rel.keys())
            n = len(samples)

            self.rel_table.setRowCount(n)
            self.rel_table.setColumnCount(n)
            self.rel_table.setHorizontalHeaderLabels(samples)
            self.rel_table.setVerticalHeaderLabels(samples)

            for i, s1 in enumerate(samples):
                for j, s2 in enumerate(samples):
                    if s1 == s2:
                        item = QTableWidgetItem("1.0 (Identity)")
                        item.setBackground(QBrush(QColor("#1a8535")))
                        item.setToolTip("同一サンプル (Identity)")
                    else:
                        val = rel.get(s1, {}).get(s2, 0)
                        if val > 0.4:
                            item = QTableWidgetItem(f"{val:.3f} (PASS)")
                            item.setBackground(QBrush(QColor("#2ecc71")))
                            item.setToolTip(f"関連度 {val:.3f}: 高 (親子/同胞)")
                        elif val > 0.2:
                            item = QTableWidgetItem(f"{val:.3f} (中)")
                            item.setBackground(QBrush(QColor("#f1c40f")))
                            item.setToolTip(f"関連度 {val:.3f}: 中程度の関連")
                        else:
                            item = QTableWidgetItem(f"{val:.3f} (低)")
                            item.setBackground(QBrush(QColor("#e74c3c")))
                            item.setToolTip(f"関連度 {val:.3f}: 低 (非血縁)")
                    self.rel_table.setItem(i, j, item)

            self.rel_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)

        # サマリー更新
        if 'parent_child_confirmed' in results:
            confirmed = results['parent_child_confirmed']
            if confirmed:
                self.parent_child_label.setText("CONFIRMED")
                self.parent_child_label.setStyleSheet("color: #1a8535;")
            else:
                self.parent_child_label.setText("NOT CONFIRMED")
                self.parent_child_label.setStyleSheet("color: #e74c3c;")

        if 'mendelian_error_rate' in results:
            rate = results['mendelian_error_rate']
            if rate < 0.01:
                self.mendelian_label.setText(f"{rate:.2%} [GOOD]")
                self.mendelian_label.setStyleSheet("color: #1a8535;")
            elif rate < 0.05:
                self.mendelian_label.setText(f"{rate:.2%} [WARNING]")
                self.mendelian_label.setStyleSheet("color: #f39c12;")
            else:
                self.mendelian_label.setText(f"{rate:.2%} [HIGH]")
                self.mendelian_label.setStyleSheet("color: #e74c3c;")

        if 'sex_check' in results:
            sex_info = results['sex_check']
            text = ", ".join([f"{k}: {v}" for k, v in sex_info.items()])
            self.sex_label.setText(text)

        if 'concordance' in results:
            conc = results['concordance']
            self.concordance_label.setText(f"{conc:.2%}")

    def clear_results(self):
        """結果をクリア"""
        self.rel_table.clear()
        self.rel_table.setRowCount(0)
        self.rel_table.setColumnCount(0)
        self.parent_child_label.setText("-")
        self.parent_child_label.setStyleSheet("")
        self.mendelian_label.setText("-")
        self.mendelian_label.setStyleSheet("")
        self.sex_label.setText("-")
        self.concordance_label.setText("-")
        self.detail_table.clear()


class FamilyAnalysisGUI(QMainWindow):
    """家族解析メインウィンドウ"""

    def __init__(self):
        super().__init__()
        self.worker = None
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        """UIをセットアップ"""
        self.setWindowTitle("Family Analysis - Trio Relatedness & QC")
        self.setWindowOpacity(0.92)   # 半透明
        self.setMinimumSize(1000, 900)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # タイトル
        title_label = QLabel("Family Analysis Tool")
        title_label.setFont(QFont("Arial", 20, QFont.Bold))
        title_label.setAlignment(Qt.AlignCenter)
        title_label.setStyleSheet("color: #2c3e50; padding: 10px;")
        main_layout.addWidget(title_label)

        subtitle = QLabel("Trio Relatedness Check / Mendelian Error / Sex Verification")
        subtitle.setAlignment(Qt.AlignCenter)
        subtitle.setStyleSheet("color: #595959; margin-bottom: 10px;")
        main_layout.addWidget(subtitle)

        # スプリッター
        splitter = QSplitter(Qt.Vertical)

        # === 入力パネル ===
        input_widget = QWidget()
        input_layout = QVBoxLayout(input_widget)

        # Trio入力
        trio_group = QGroupBox("Trio Samples (家族サンプル)")
        trio_layout = QHBoxLayout()

        self.proband_input = SampleInputWidget("Proband (Child)", "Proband")
        self.proband_input.setStyleSheet("QGroupBox { border: 2px solid #e74c3c; }")
        trio_layout.addWidget(self.proband_input)

        self.father_input = SampleInputWidget("Father", "Father")
        self.father_input.setStyleSheet("QGroupBox { border: 2px solid #3498db; }")
        self.father_input.sex_combo.setCurrentText("Male")
        trio_layout.addWidget(self.father_input)

        self.mother_input = SampleInputWidget("Mother", "Mother")
        self.mother_input.setStyleSheet("QGroupBox { border: 2px solid #e91e63; }")
        self.mother_input.sex_combo.setCurrentText("Female")
        trio_layout.addWidget(self.mother_input)

        trio_group.setLayout(trio_layout)
        input_layout.addWidget(trio_group)

        # 出力設定
        output_group = QGroupBox("Output Settings")
        output_layout = QGridLayout()

        output_layout.addWidget(QLabel("Output Directory:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("/path/to/output/family_analysis")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(self._browse_output_dir)
        output_browse.setFixedWidth(100)
        output_layout.addWidget(output_browse, 0, 2)

        output_layout.addWidget(QLabel("Threads:"), 1, 0)
        self.threads_spin = QSpinBox()
        self.threads_spin.setRange(1, os.cpu_count() or 8)
        self.threads_spin.setValue(min(8, os.cpu_count() or 4))
        output_layout.addWidget(self.threads_spin, 1, 1)

        output_group.setLayout(output_layout)
        input_layout.addWidget(output_group)

        # 解析オプション
        options_group = QGroupBox("Analysis Options")
        options_layout = QVBoxLayout()

        self.somalier_check = QCheckBox("Somalier (高速関係性解析)")
        self.somalier_check.setChecked(True)
        options_layout.addWidget(self.somalier_check)

        self.peddy_check = QCheckBox("Peddy (詳細家族検証)")
        self.peddy_check.setChecked(True)
        options_layout.addWidget(self.peddy_check)

        self.mendelian_check = QCheckBox("Mendelian Error Check (メンデル遺伝エラー)")
        self.mendelian_check.setChecked(True)
        options_layout.addWidget(self.mendelian_check)

        self.sex_check = QCheckBox("Sex Verification (性別判定)")
        self.sex_check.setChecked(True)
        options_layout.addWidget(self.sex_check)

        options_group.setLayout(options_layout)
        input_layout.addWidget(options_group)

        splitter.addWidget(input_widget)

        # === タブ: 結果/ログ ===
        tab_widget = QTabWidget()

        # 結果タブ
        self.results_widget = ResultsWidget()
        tab_widget.addTab(self.results_widget, "Results (結果)")

        # ログタブ
        log_widget = QWidget()
        log_layout = QVBoxLayout(log_widget)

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

        # ログ操作ボタン
        log_btn_layout = QHBoxLayout()
        log_btn_layout.addStretch()

        self.save_log_btn = QPushButton("Save Log")
        self.save_log_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                font-weight: bold;
                padding: 8px 20px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
        """)
        self.save_log_btn.clicked.connect(self.save_log)
        log_btn_layout.addWidget(self.save_log_btn)

        self.clear_log_btn = QPushButton("Clear Log")
        self.clear_log_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                padding: 8px 20px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #c0392b;
            }
        """)
        self.clear_log_btn.clicked.connect(self.clear_log)
        log_btn_layout.addWidget(self.clear_log_btn)

        log_layout.addLayout(log_btn_layout)

        tab_widget.addTab(log_widget, "Log (ログ)")

        splitter.addWidget(tab_widget)

        splitter.setSizes([400, 400])
        main_layout.addWidget(splitter)

        # プログレスバー
        self.progress_bar = QProgressBar()
        self.progress_bar.setTextVisible(True)
        self.progress_bar.setValue(0)
        main_layout.addWidget(self.progress_bar)

        # 実行ボタン
        btn_layout = QHBoxLayout()

        self.run_btn = QPushButton("Run Analysis (解析実行)")
        self.run_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                font-size: 16px;
                padding: 15px 40px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #157a2d;
            }
            QPushButton:disabled {
                background-color: #bdc3c7;
            }
        """)
        self.run_btn.clicked.connect(self.run_analysis)
        btn_layout.addWidget(self.run_btn)

        self.stop_btn = QPushButton("Stop (停止)")
        self.stop_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                font-size: 16px;
                padding: 15px 40px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #c0392b;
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
            QSpinBox, QComboBox {
                padding: 6px;
                border: 1px solid #bdc3c7;
                border-radius: 4px;
            }
            QTabWidget::pane {
                border: 1px solid #bdc3c7;
                border-radius: 5px;
            }
            QTabBar::tab {
                background-color: #ecf0f1;
                padding: 10px 25px;
                margin-right: 2px;
                border-top-left-radius: 5px;
                border-top-right-radius: 5px;
            }
            QTabBar::tab:selected {
                background-color: #3498db;
                color: white;
            }
        """)

    def _browse_output_dir(self):
        """出力ディレクトリ選択"""
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Output Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            self.output_dir_edit.setText(dir_path)

    def log(self, message):
        """ログにメッセージを追加"""
        timestamp = datetime.now().strftime("%H:%M:%S")
        self.log_text.append(f"[{timestamp}] {message}")
        self.log_text.verticalScrollBar().setValue(
            self.log_text.verticalScrollBar().maximum()
        )

    def save_log(self):
        """ログをファイルに保存"""
        default_name = f"family_analysis_log_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Log",
            os.path.join(os.path.expanduser("~/NGS"), default_name),
            "Text files (*.txt);;All files (*)"
        )
        if file_path:
            try:
                with open(file_path, 'w', encoding='utf-8') as f:
                    f.write(self.log_text.toPlainText())
                self.statusBar().showMessage(f"Log saved: {file_path}")
                QMessageBox.information(self, "保存完了", f"ログを保存しました:\n{file_path}")
            except Exception as e:
                QMessageBox.critical(self, "エラー", f"ログの保存に失敗しました:\n{str(e)}")

    def clear_log(self):
        """ログをクリア"""
        reply = QMessageBox.question(
            self,
            "確認",
            "ログをクリアしますか?",
            QMessageBox.Yes | QMessageBox.No,
            QMessageBox.No
        )
        if reply == QMessageBox.Yes:
            self.log_text.clear()
            self.statusBar().showMessage("Log cleared")

    def validate_inputs(self):
        """入力を検証"""
        errors = []

        if not self.proband_input.is_valid():
            errors.append("Proband: 必須項目を入力してください")

        if not self.father_input.is_valid():
            errors.append("Father: 必須項目を入力してください")

        if not self.mother_input.is_valid():
            errors.append("Mother: 必須項目を入力してください")

        if not self.output_dir_edit.text().strip():
            errors.append("出力ディレクトリを指定してください")

        return errors

    def run_analysis(self):
        """解析を実行"""
        errors = self.validate_inputs()
        if errors:
            QMessageBox.warning(self, "入力エラー", "\n".join(errors))
            return

        # データ取得
        proband = self.proband_input.get_data()
        father = self.father_input.get_data()
        mother = self.mother_input.get_data()
        output_dir = self.output_dir_edit.text().strip()
        threads = self.threads_spin.value()

        # 出力ディレクトリ作成
        os.makedirs(output_dir, exist_ok=True)

        # スクリプト生成
        script_path = os.path.join(output_dir, "run_family_analysis.sh")
        self._generate_script(script_path, proband, father, mother, output_dir, threads)

        self.log(f"Script saved: {script_path}")

        # 実行
        self._start_worker(["bash", script_path], script_path)

    def _generate_script(self, script_path, proband, father, mother, output_dir, threads):
        """解析スクリプトを生成"""

        # サニタイズ: サンプルIDとパスをシェルインジェクションから保護
        _sq = shlex.quote
        script_content = f"""#!/bin/bash
set -e

# Family Analysis Script
# Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

OUTPUT_DIR={_sq(output_dir)}
THREADS={int(threads)}
REF={_sq(REFERENCE_FASTA)}

# Sample info
PROBAND_ID={_sq(proband['id'])}
FATHER_ID={_sq(father['id'])}
MOTHER_ID={_sq(mother['id'])}

echo "=========================================="
echo "  Family Analysis - Trio QC"
echo "=========================================="
echo ""
echo "Proband: $PROBAND_ID"
echo "Father:  $FATHER_ID"
echo "Mother:  $MOTHER_ID"
echo ""

cd "$OUTPUT_DIR"
mkdir -p bam vcf results

"""

        # BAM準備部分
        if proband['mode'] == 'fastq':
            script_content += self._generate_alignment_section(proband, "PROBAND")
            script_content += self._generate_alignment_section(father, "FATHER")
            script_content += self._generate_alignment_section(mother, "MOTHER")
        else:
            # BAMモード - シンボリックリンク or コピー
            script_content += f"""
# Using existing BAM files
PROBAND_BAM={_sq(proband['bam'])}
FATHER_BAM={_sq(father['bam'])}
MOTHER_BAM={_sq(mother['bam'])}

# Create symbolic links
ln -sf "$PROBAND_BAM" "$OUTPUT_DIR/bam/${{PROBAND_ID}}.bam" 2>/dev/null || cp "$PROBAND_BAM" "$OUTPUT_DIR/bam/${{PROBAND_ID}}.bam"
ln -sf "$FATHER_BAM" "$OUTPUT_DIR/bam/${{FATHER_ID}}.bam" 2>/dev/null || cp "$FATHER_BAM" "$OUTPUT_DIR/bam/${{FATHER_ID}}.bam"
ln -sf "$MOTHER_BAM" "$OUTPUT_DIR/bam/${{MOTHER_ID}}.bam" 2>/dev/null || cp "$MOTHER_BAM" "$OUTPUT_DIR/bam/${{MOTHER_ID}}.bam"

# Index if needed
for bam in "$OUTPUT_DIR/bam/"*.bam; do
    if [ ! -f "${{bam}}.bai" ]; then
        echo "Indexing $bam..."
        samtools index -@ $THREADS "$bam"
    fi
done

PROBAND_BAM="$OUTPUT_DIR/bam/${{PROBAND_ID}}.bam"
FATHER_BAM="$OUTPUT_DIR/bam/${{FATHER_ID}}.bam"
MOTHER_BAM="$OUTPUT_DIR/bam/${{MOTHER_ID}}.bam"

"""

        # PEDファイル生成
        script_content += f"""
# Create PED file
echo "Creating PED file..."
printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
  '#Family_ID' 'Individual_ID' 'Paternal_ID' 'Maternal_ID' 'Sex' 'Phenotype' \\
  'FAM001' "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID" '{proband['sex'] if proband['sex'] else 0}' '2' \\
  'FAM001' "$FATHER_ID" '0' '0' '1' '1' \\
  'FAM001' "$MOTHER_ID" '0' '0' '2' '1' \\
  > "$OUTPUT_DIR/family.ped"

echo "PED file created: $OUTPUT_DIR/family.ped"

"""

        # Somalier解析
        if self.somalier_check.isChecked():
            script_content += self._generate_somalier_section(proband, father, mother)

        # Variant Calling (簡易版)
        script_content += f"""
# ========================================
# Variant Calling for Relatedness Check
# ========================================
echo ""
echo "=== Variant Calling ==="

# DeepVariant (GPU accelerated)
if command -v pbrun &> /dev/null; then
    echo "Using Parabricks DeepVariant..."

    for sample in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        BAM="$OUTPUT_DIR/bam/${{sample}}.bam"
        VCF="$OUTPUT_DIR/vcf/${{sample}}.vcf.gz"

        if [ ! -f "$VCF" ]; then
            echo "Calling variants for $sample..."
            pbrun deepvariant \\
                --ref "$REF" \\
                --in-bam "$BAM" \\
                --out-variants "$VCF" \\
                --num-gpus 1
        fi
    done
else
    echo "Using bcftools mpileup for quick variant calling..."

    # Quick variant calling with bcftools
    bcftools mpileup -Ou \\
        -f "$REF" \\
        -r chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY \\
        --threads $THREADS \\
        "$PROBAND_BAM" "$FATHER_BAM" "$MOTHER_BAM" | \\
    bcftools call -mv -Oz -o "$OUTPUT_DIR/vcf/trio.vcf.gz"

    bcftools index -t "$OUTPUT_DIR/vcf/trio.vcf.gz"
fi

"""

        # Peddy解析
        if self.peddy_check.isChecked():
            script_content += self._generate_peddy_section(proband, father, mother)

        # メンデル遺伝エラーチェック
        if self.mendelian_check.isChecked():
            script_content += f"""
# ========================================
# Mendelian Error Check
# ========================================
echo ""
echo "=== Mendelian Error Analysis ==="

if [ -f "$OUTPUT_DIR/vcf/trio.vcf.gz" ]; then
    VCF="$OUTPUT_DIR/vcf/trio.vcf.gz"
else
    # Merge individual VCFs
    echo "Merging VCFs..."
    bcftools merge -Oz -o "$OUTPUT_DIR/vcf/trio.vcf.gz" \\
        "$OUTPUT_DIR/vcf/$PROBAND_ID.vcf.gz" \\
        "$OUTPUT_DIR/vcf/$FATHER_ID.vcf.gz" \\
        "$OUTPUT_DIR/vcf/$MOTHER_ID.vcf.gz"
    bcftools index -t "$OUTPUT_DIR/vcf/trio.vcf.gz"
    VCF="$OUTPUT_DIR/vcf/trio.vcf.gz"
fi

# Mendelian error check with bcftools
echo "Checking Mendelian errors..."
bcftools +mendelian "$VCF" -p "$OUTPUT_DIR/family.ped" -T "$OUTPUT_DIR/results/mendelian_errors.txt" 2>&1 | tee "$OUTPUT_DIR/results/mendelian_summary.txt"

# Count errors
if [ -f "$OUTPUT_DIR/results/mendelian_errors.txt" ]; then
    TOTAL_VARIANTS=$(bcftools view -H "$VCF" | wc -l)
    MENDELIAN_ERRORS=$(wc -l < "$OUTPUT_DIR/results/mendelian_errors.txt")
    if [[ "$TOTAL_VARIANTS" -gt 0 ]]; then
        ERROR_RATE=$(echo "scale=4; $MENDELIAN_ERRORS / $TOTAL_VARIANTS" | bc)
    else
        ERROR_RATE="0"
    fi

    echo ""
    echo "=== Mendelian Error Summary ==="
    echo "Total variants: $TOTAL_VARIANTS"
    echo "Mendelian errors: $MENDELIAN_ERRORS"
    echo "Error rate: $ERROR_RATE"

    # Save summary
    cat > "$OUTPUT_DIR/results/mendelian_error_summary.txt" << EOF
Total Variants: $TOTAL_VARIANTS
Mendelian Errors: $MENDELIAN_ERRORS
Error Rate: $ERROR_RATE
EOF
fi

"""

        # 性別判定
        if self.sex_check.isChecked():
            script_content += f"""
# ========================================
# Sex Verification
# ========================================
echo ""
echo "=== Sex Verification ==="

# Calculate X/Y chromosome coverage ratio
for sample in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
    BAM="$OUTPUT_DIR/bam/${{sample}}.bam"

    echo "Checking sex for $sample..."

    # Get X and Y coverage
    X_COV=$(samtools depth -r chrX "$BAM" | awk '{{sum+=$3; count++}} END {{if(count>0) print sum/count; else print 0}}')
    Y_COV=$(samtools depth -r chrY "$BAM" | awk '{{sum+=$3; count++}} END {{if(count>0) print sum/count; else print 0}}')
    AUTO_COV=$(samtools depth -r chr1 "$BAM" | head -1000000 | awk '{{sum+=$3; count++}} END {{if(count>0) print sum/count; else print 0}}')

    # Calculate ratios
    X_RATIO=$(echo "scale=4; $X_COV / $AUTO_COV" | bc 2>/dev/null || echo "0")
    Y_RATIO=$(echo "scale=4; $Y_COV / $AUTO_COV" | bc 2>/dev/null || echo "0")

    # Determine sex
    if (( $(echo "$Y_RATIO > 0.1" | bc -l) )); then
        PREDICTED_SEX="Male"
    else
        PREDICTED_SEX="Female"
    fi

    echo "$sample: X_ratio=$X_RATIO, Y_ratio=$Y_RATIO -> $PREDICTED_SEX"
    echo "$sample\t$X_RATIO\t$Y_RATIO\t$PREDICTED_SEX" >> "$OUTPUT_DIR/results/sex_check.txt"
done

echo ""
echo "Sex check results saved to: $OUTPUT_DIR/results/sex_check.txt"

"""

        # 最終レポート生成
        script_content += f"""
# ========================================
# Generate Final Report
# ========================================
echo ""
echo "=== Generating Final Report ==="

cat > "$OUTPUT_DIR/results/family_analysis_report.txt" << REPORTEOF
========================================
  Family Analysis Report
========================================
Generated: $(date)

Family ID: FAM001
Proband: {proband['id']}
Father: {father['id']}
Mother: {mother['id']}

REPORTEOF

# Append results
if [ -f "$OUTPUT_DIR/results/mendelian_error_summary.txt" ]; then
    echo "" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
    echo "=== Mendelian Error Analysis ===" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
    cat "$OUTPUT_DIR/results/mendelian_error_summary.txt" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
fi

if [ -f "$OUTPUT_DIR/results/sex_check.txt" ]; then
    echo "" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
    echo "=== Sex Verification ===" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
    cat "$OUTPUT_DIR/results/sex_check.txt" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
fi

if [ -f "$OUTPUT_DIR/results/somalier/somalier.pairs.tsv" ]; then
    echo "" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
    echo "=== Somalier Relatedness ===" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
    cat "$OUTPUT_DIR/results/somalier/somalier.pairs.tsv" >> "$OUTPUT_DIR/results/family_analysis_report.txt"
fi

echo ""
echo "=========================================="
echo "  Family Analysis Complete!"
echo "=========================================="
echo ""
echo "Results directory: $OUTPUT_DIR/results/"
echo "Report: $OUTPUT_DIR/results/family_analysis_report.txt"
echo ""
"""

        with open(script_path, "w") as f:
            f.write(script_content)
        os.chmod(script_path, 0o755)

    def _generate_alignment_section(self, sample, var_prefix):
        """アライメントセクションを生成"""
        return f"""
# Alignment for {sample['id']}
echo "Aligning {sample['id']}..."
{var_prefix}_R1="{sample['r1']}"
{var_prefix}_R2="{sample['r2']}"
{var_prefix}_BAM="$OUTPUT_DIR/bam/{sample['id']}.bam"

if [ ! -f "${var_prefix}_BAM" ]; then
    if command -v pbrun &> /dev/null; then
        # GPU accelerated alignment
        pbrun fq2bam \\
            --ref "$REF" \\
            --in-fq "${var_prefix}_R1" "${var_prefix}_R2" \\
            --out-bam "${var_prefix}_BAM" \\
            --num-gpus 1
    else
        # CPU alignment
        bwa mem -t $THREADS -R "@RG\\tID:{sample['id']}\\tSM:{sample['id']}\\tPL:ILLUMINA" \\
            "$REF" "${var_prefix}_R1" "${var_prefix}_R2" | \\
        samtools sort -@ $THREADS -o "${var_prefix}_BAM" -
        samtools index -@ $THREADS "${var_prefix}_BAM"
    fi
fi

"""

    def _generate_somalier_section(self, proband, father, mother):
        """Somalier解析セクションを生成"""
        return f"""
# ========================================
# Somalier Analysis
# ========================================
echo ""
echo "=== Somalier Relatedness Analysis ==="

mkdir -p "$OUTPUT_DIR/results/somalier"

SOMALIER="{TOOLS_DIR}/somalier/somalier"
SOMALIER_SITES="{SOMALIER_SITES}"

if [ -f "$SOMALIER" ] && [ -f "$SOMALIER_SITES" ]; then
    # Extract sites
    for BAM in "$OUTPUT_DIR/bam/"*.bam; do
        SAMPLE=$(basename "$BAM" .bam)
        echo "Extracting sites for $SAMPLE..."
        "$SOMALIER" extract -d "$OUTPUT_DIR/results/somalier" \\
            --sites "$SOMALIER_SITES" \\
            -f "$REF" \\
            "$BAM"
    done

    # Relate samples
    echo "Calculating relatedness..."
    "$SOMALIER" relate -p "$OUTPUT_DIR/family.ped" \\
        -o "$OUTPUT_DIR/results/somalier/somalier" \\
        "$OUTPUT_DIR/results/somalier/"*.somalier

    echo "Somalier results: $OUTPUT_DIR/results/somalier/"

    # Display results
    if [ -f "$OUTPUT_DIR/results/somalier/somalier.pairs.tsv" ]; then
        echo ""
        echo "=== Relatedness Results ==="
        cat "$OUTPUT_DIR/results/somalier/somalier.pairs.tsv"
    fi
else
    echo "Warning: Somalier not found. Skipping somalier analysis."
    echo "Install from: https://github.com/brentp/somalier"
fi

"""

    def _generate_peddy_section(self, proband, father, mother):
        """Peddy解析セクションを生成"""
        return f"""
# ========================================
# Peddy Analysis
# ========================================
echo ""
echo "=== Peddy Family Verification ==="

mkdir -p "$OUTPUT_DIR/results/peddy"

# Check if peddy is available
if command -v peddy &> /dev/null; then
    VCF="$OUTPUT_DIR/vcf/trio.vcf.gz"

    if [ -f "$VCF" ]; then
        echo "Running Peddy..."
        cd "$OUTPUT_DIR/results/peddy"
        peddy --plot -p 4 "$VCF" "$OUTPUT_DIR/family.ped"
        cd "$OUTPUT_DIR"

        echo "Peddy results: $OUTPUT_DIR/results/peddy/"
    else
        echo "Warning: VCF file not found. Skipping Peddy."
    fi
else
    echo "Warning: Peddy not found. Skipping peddy analysis."
    echo "Install with: pip install peddy"
fi

"""

    def _start_worker(self, command, script_path):
        """ワーカースレッドを開始"""
        self.worker = FamilyWorker(command, script_path)
        self.worker.output_signal.connect(self.log)
        self.worker.finished_signal.connect(self._on_finished)
        self.worker.progress_signal.connect(self.progress_bar.setValue)

        self._set_running_state(True)
        self.results_widget.clear_results()
        self.worker.start()

    def _on_finished(self, return_code, task_name=""):
        """解析完了時の処理"""
        self._set_running_state(False)

        if return_code == 0:
            self.log("=== 解析完了 ===")
            self.statusBar().showMessage("Analysis completed successfully")
            self.progress_bar.setValue(100)

            # 結果を読み込んで表示
            self._load_results()
        else:
            self.log(f"=== 解析エラー (code: {return_code}) ===")
            self.statusBar().showMessage("Analysis failed")
            QMessageBox.critical(self, "エラー", "解析中にエラーが発生しました")

    def _load_results(self):
        """結果を読み込んで表示"""
        output_dir = self.output_dir_edit.text().strip()
        results = {}

        # Somalier結果
        somalier_pairs = os.path.join(output_dir, "results/somalier/somalier.pairs.tsv")
        if os.path.exists(somalier_pairs):
            try:
                with open(somalier_pairs) as f:
                    lines = f.readlines()
                    if len(lines) > 1:
                        # Parse header to find column indices dynamically
                        header = lines[0].strip().split('\t')
                        col_map = {name: idx for idx, name in enumerate(header)}
                        # Somalier uses 'relatedness' column; fall back to index 2
                        rel_col = col_map.get('relatedness', 2)
                        s1_col = col_map.get('#sample_a', 0)
                        s2_col = col_map.get('sample_b', 1)

                        # Parse relatedness
                        rel = {}
                        for line in lines[1:]:
                            parts = line.strip().split('\t')
                            if len(parts) > max(s1_col, s2_col, rel_col):
                                s1, s2 = parts[s1_col], parts[s2_col]
                                relatedness = float(parts[rel_col])
                                if s1 not in rel:
                                    rel[s1] = {}
                                rel[s1][s2] = relatedness
                        results['relatedness'] = rel

                        # 親子関係確認
                        proband_id = self.proband_input.get_data()['id']
                        father_id = self.father_input.get_data()['id']
                        mother_id = self.mother_input.get_data()['id']

                        parent_child_ok = True
                        for line in lines[1:]:
                            parts = line.strip().split('\t')
                            if len(parts) > max(s1_col, s2_col, rel_col):
                                s1, s2 = parts[s1_col], parts[s2_col]
                                relatedness = float(parts[rel_col])
                                # 親子関係は0.4-0.6程度を期待
                                if (s1 == proband_id and s2 in [father_id, mother_id]) or \
                                   (s2 == proband_id and s1 in [father_id, mother_id]):
                                    if relatedness < 0.35 or relatedness > 0.65:
                                        parent_child_ok = False

                        results['parent_child_confirmed'] = parent_child_ok
            except Exception as e:
                self.log(f"Error loading Somalier results: {e}")

        # メンデルエラー
        mendelian_summary = os.path.join(output_dir, "results/mendelian_error_summary.txt")
        if os.path.exists(mendelian_summary):
            try:
                with open(mendelian_summary) as f:
                    for line in f:
                        if "Error Rate:" in line:
                            rate = float(line.split(":")[1].strip())
                            results['mendelian_error_rate'] = rate
            except Exception as e:
                self.log(f"Error loading Mendelian results: {e}")

        # 性別チェック
        sex_check_file = os.path.join(output_dir, "results/sex_check.txt")
        if os.path.exists(sex_check_file):
            try:
                sex_info = {}
                with open(sex_check_file) as f:
                    for line in f:
                        parts = line.strip().split('\t')
                        if len(parts) >= 4:
                            sex_info[parts[0]] = parts[3]
                results['sex_check'] = sex_info
            except Exception as e:
                self.log(f"Error loading sex check results: {e}")

        # 結果表示を更新
        if results:
            self.results_widget.update_results(results)

    def _set_running_state(self, running):
        """実行中の状態を設定"""
        self.run_btn.setEnabled(not running)
        self.stop_btn.setEnabled(running)

        if running:
            self.progress_bar.setValue(0)
            self.statusBar().showMessage("Running...")

    def stop_analysis(self):
        """解析を停止"""
        if self.worker:
            self.worker.stop()
            self.log("=== 解析を停止しました ===")
            self._set_running_state(False)
            self.statusBar().showMessage("Stopped")


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')

    window = FamilyAnalysisGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
