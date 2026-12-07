#!/usr/bin/env python3
"""
Repeat/ME Analysis GUI
=======================
リピート伸長・移動因子解析
- ExpansionHunter (STR/リピート伸長検出)
- MEGAnE (Mobile Element Insertion検出)
"""

import sys
import os
from pathlib import Path

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QFrame, QScrollArea
)
from PyQt5.QtCore import Qt
from PyQt5.QtGui import QFont

sys.path.insert(0, str(Path(__file__).parent))
from core.config import get_config
from core.widgets import BAMFileSelector, LogWidget, ProgressWidget, OutputDirWidget, ThreadsWidget
from core.workers import MultiStepWorker


class RepeatMEGUI(QMainWindow):
    """リピート/移動因子解析GUI"""

    def __init__(self):
        super().__init__()
        self.config = get_config()
        self.worker = None
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        self.setWindowTitle("Repeat/ME Analysis - ExpansionHunter & MEGAnE")
        self.setWindowOpacity(0.92)   # 半透明
        self.setMinimumSize(900, 750)

        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # ヘッダー
        header = QLabel("Repeat Expansion & Mobile Element Analysis")
        header.setFont(QFont("Arial", 18, QFont.Bold))
        header.setStyleSheet("color: #f39c12; padding: 10px;")
        header.setAlignment(Qt.AlignCenter)
        main_layout.addWidget(header)

        desc = QLabel(
            "ExpansionHunter: STR/リピート伸長疾患の検出\n"
            "MEGAnE: Alu, L1, SVA等の移動因子挿入検出"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #595959; margin-bottom: 10px;")
        desc.setAlignment(Qt.AlignCenter)
        main_layout.addWidget(desc)

        # タブ
        tabs = QTabWidget()

        # === ExpansionHunter タブ ===
        eh_tab = QWidget()
        eh_layout = QVBoxLayout(eh_tab)

        eh_scroll = QScrollArea()
        eh_scroll.setWidgetResizable(True)
        eh_scroll.setFrameShape(QFrame.NoFrame)
        eh_content = QWidget()
        eh_content_layout = QVBoxLayout(eh_content)

        # 入力
        eh_input_group = QGroupBox("Input")
        eh_input_layout = QVBoxLayout(eh_input_group)

        self.eh_bam_selector = BAMFileSelector("BAM Files")
        eh_input_layout.addWidget(self.eh_bam_selector)

        ref_layout = QHBoxLayout()
        ref_layout.addWidget(QLabel("Reference FASTA:"))
        self.eh_ref_edit = QLineEdit(self.config.paths.ref_genome)
        ref_layout.addWidget(self.eh_ref_edit)
        ref_btn = QPushButton("...")
        ref_btn.setFixedWidth(30)
        ref_btn.clicked.connect(lambda: self._browse_file(self.eh_ref_edit, "FASTA files (*.fasta *.fa)"))
        ref_btn.setAccessibleName("リファレンスFASTAファイルを参照")
        ref_layout.addWidget(ref_btn)
        eh_input_layout.addLayout(ref_layout)

        catalog_layout = QHBoxLayout()
        catalog_layout.addWidget(QLabel("Variant Catalog:"))
        self.eh_catalog_edit = QLineEdit()
        self.eh_catalog_edit.setPlaceholderText("e.g., variant_catalog.json (ExpansionHunter catalog)")
        catalog_layout.addWidget(self.eh_catalog_edit)
        catalog_btn = QPushButton("...")
        catalog_btn.setFixedWidth(30)
        catalog_btn.clicked.connect(lambda: self._browse_file(self.eh_catalog_edit, "JSON files (*.json)"))
        catalog_btn.setAccessibleName("バリアントカタログJSONを参照")
        catalog_layout.addWidget(catalog_btn)
        eh_input_layout.addLayout(catalog_layout)

        # プリセットカタログ
        preset_layout = QHBoxLayout()
        preset_layout.addWidget(QLabel("Preset Catalog:"))
        self.eh_preset_combo = QComboBox()
        self.eh_preset_combo.addItems([
            "Custom",
            "Illumina Default (hg38)",
            "Clinical STRs Only",
            "Full GangSTR catalog"
        ])
        self.eh_preset_combo.currentTextChanged.connect(self._on_preset_changed)
        preset_layout.addWidget(self.eh_preset_combo)
        preset_layout.addStretch()
        eh_input_layout.addLayout(preset_layout)

        eh_content_layout.addWidget(eh_input_group)

        # 出力
        eh_output_group = QGroupBox("Output")
        eh_output_layout = QVBoxLayout(eh_output_group)

        self.eh_output_dir = OutputDirWidget()
        eh_output_layout.addWidget(self.eh_output_dir)

        sex_layout = QHBoxLayout()
        sex_layout.addWidget(QLabel("Sample Sex:"))
        self.eh_sex_combo = QComboBox()
        self.eh_sex_combo.addItems(["female", "male"])
        sex_layout.addWidget(self.eh_sex_combo)
        sex_layout.addStretch()
        eh_output_layout.addLayout(sex_layout)

        eh_content_layout.addWidget(eh_output_group)

        # 疾患リスト
        disease_group = QGroupBox("Target Diseases (ExpansionHunter)")
        disease_layout = QVBoxLayout(disease_group)

        disease_desc = QLabel(
            "対象リピート伸長疾患:\n"
            "• Huntington disease (HTT)\n"
            "• Fragile X syndrome (FMR1)\n"
            "• Friedreich ataxia (FXN)\n"
            "• Myotonic dystrophy 1/2 (DMPK, CNBP)\n"
            "• Spinocerebellar ataxias (ATXN1-10, etc.)\n"
            "• ALS/FTD (C9orf72)"
        )
        disease_desc.setStyleSheet("color: #595959; font-size: 11px;")
        disease_layout.addWidget(disease_desc)

        eh_content_layout.addWidget(disease_group)

        # Conda環境設定
        eh_env_group = QGroupBox("🐍 Conda環境")
        eh_env_layout = QGridLayout(eh_env_group)
        eh_env_layout.setSpacing(6)

        eh_env_label = QLabel("ExpansionHunter:")
        eh_env_label.setStyleSheet("font-size: 12px;")
        self.eh_env_edit = QLineEdit(self.config.conda.env_expansion_hunter)
        self.eh_env_edit.setStyleSheet("font-size: 12px; padding: 3px;")
        eh_env_layout.addWidget(eh_env_label, 0, 0)
        eh_env_layout.addWidget(self.eh_env_edit, 0, 1)

        eh_content_layout.addWidget(eh_env_group)
        eh_content_layout.addStretch()

        eh_scroll.setWidget(eh_content)
        eh_layout.addWidget(eh_scroll)

        # 実行ボタン
        eh_btn_layout = QHBoxLayout()
        self.eh_progress = ProgressWidget()
        eh_btn_layout.addWidget(self.eh_progress)

        self.eh_run_btn = QPushButton("Run ExpansionHunter")
        self.eh_run_btn.setStyleSheet("""
            QPushButton {
                background-color: #f39c12;
                color: white;
                font-weight: bold;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover { background-color: #e67e22; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.eh_run_btn.clicked.connect(self.run_expansion_hunter)
        eh_btn_layout.addWidget(self.eh_run_btn)

        eh_layout.addLayout(eh_btn_layout)
        tabs.addTab(eh_tab, "ExpansionHunter")

        # === MEGAnE タブ ===
        me_tab = QWidget()
        me_layout = QVBoxLayout(me_tab)

        me_scroll = QScrollArea()
        me_scroll.setWidgetResizable(True)
        me_scroll.setFrameShape(QFrame.NoFrame)
        me_content = QWidget()
        me_content_layout = QVBoxLayout(me_content)

        # 入力
        me_input_group = QGroupBox("Input")
        me_input_layout = QVBoxLayout(me_input_group)

        self.me_bam_selector = BAMFileSelector("BAM Files")
        me_input_layout.addWidget(self.me_bam_selector)

        me_ref_layout = QHBoxLayout()
        me_ref_layout.addWidget(QLabel("Reference FASTA:"))
        self.me_ref_edit = QLineEdit(self.config.paths.ref_genome)
        me_ref_layout.addWidget(self.me_ref_edit)
        me_ref_btn = QPushButton("...")
        me_ref_btn.setFixedWidth(30)
        me_ref_btn.clicked.connect(lambda: self._browse_file(self.me_ref_edit, "FASTA files (*.fasta *.fa)"))
        me_ref_btn.setAccessibleName("MEGAnEリファレンスFASTAを参照")
        me_ref_layout.addWidget(me_ref_btn)
        me_input_layout.addLayout(me_ref_layout)

        me_content_layout.addWidget(me_input_group)

        # MEGAnE設定
        me_settings_group = QGroupBox("MEGAnE Settings")
        me_settings_layout = QGridLayout(me_settings_group)

        me_settings_layout.addWidget(QLabel("ME Types:"), 0, 0)
        self.me_alu_check = QCheckBox("Alu")
        self.me_alu_check.setChecked(True)
        me_settings_layout.addWidget(self.me_alu_check, 0, 1)

        self.me_l1_check = QCheckBox("L1 (LINE-1)")
        self.me_l1_check.setChecked(True)
        me_settings_layout.addWidget(self.me_l1_check, 0, 2)

        self.me_sva_check = QCheckBox("SVA")
        self.me_sva_check.setChecked(True)
        me_settings_layout.addWidget(self.me_sva_check, 0, 3)

        me_settings_layout.addWidget(QLabel("k-mer Size:"), 1, 0)
        self.me_kmer_spin = QSpinBox()
        self.me_kmer_spin.setRange(15, 35)
        self.me_kmer_spin.setValue(25)
        me_settings_layout.addWidget(self.me_kmer_spin, 1, 1)

        me_settings_layout.addWidget(QLabel("Min Support:"), 1, 2)
        self.me_support_spin = QSpinBox()
        self.me_support_spin.setRange(1, 20)
        self.me_support_spin.setValue(3)
        me_settings_layout.addWidget(self.me_support_spin, 1, 3)

        me_content_layout.addWidget(me_settings_group)

        # 出力
        me_output_group = QGroupBox("Output")
        me_output_layout = QVBoxLayout(me_output_group)

        self.me_output_dir = OutputDirWidget()
        me_output_layout.addWidget(self.me_output_dir)

        self.me_threads = ThreadsWidget(default=self.config.resources.bcftools_threads)
        me_output_layout.addWidget(self.me_threads)

        me_content_layout.addWidget(me_output_group)

        # 注意事項
        warning_group = QGroupBox("Important Notes")
        warning_layout = QVBoxLayout(warning_group)
        warning_label = QLabel(
            "⚠ MEGAnEは初回実行時にk-merデータベースの作成が必要です。\n"
            "   これには大量のメモリ(64GB+)と時間(数時間)がかかる場合があります。\n"
            "⚠ WGSデータ推奨。WESデータでは検出率が低下します。"
        )
        warning_label.setStyleSheet("color: #e74c3c;")
        warning_label.setWordWrap(True)
        warning_layout.addWidget(warning_label)
        me_content_layout.addWidget(warning_group)

        # Conda環境設定
        me_env_group = QGroupBox("🐍 Conda環境")
        me_env_layout = QGridLayout(me_env_group)
        me_env_layout.setSpacing(6)

        me_env_label = QLabel("MEGAnE:")
        me_env_label.setStyleSheet("font-size: 12px;")
        self.me_env_edit = QLineEdit(self.config.conda.env_megane)
        self.me_env_edit.setStyleSheet("font-size: 12px; padding: 3px;")
        me_env_layout.addWidget(me_env_label, 0, 0)
        me_env_layout.addWidget(self.me_env_edit, 0, 1)

        me_content_layout.addWidget(me_env_group)

        me_content_layout.addStretch()
        me_scroll.setWidget(me_content)
        me_layout.addWidget(me_scroll)

        # 実行ボタン
        me_btn_layout = QHBoxLayout()
        self.me_progress = ProgressWidget()
        me_btn_layout.addWidget(self.me_progress)

        self.me_run_btn = QPushButton("Run MEGAnE")
        self.me_run_btn.setStyleSheet("""
            QPushButton {
                background-color: #9b59b6;
                color: white;
                font-weight: bold;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover { background-color: #8e44ad; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.me_run_btn.clicked.connect(self.run_megane)
        me_btn_layout.addWidget(self.me_run_btn)

        me_layout.addLayout(me_btn_layout)
        tabs.addTab(me_tab, "MEGAnE")

        main_layout.addWidget(tabs)

        # ログ
        self.log_widget = LogWidget()
        self.log_widget.setMaximumHeight(200)
        main_layout.addWidget(self.log_widget)

        self.statusBar().showMessage("Ready")

    def setup_style(self):
        self.setStyleSheet("""
            QMainWindow { background-color: #ecf0f1; }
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
                color: #2c3e50;
            }
        """)

    def _browse_file(self, line_edit, filter_str):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select File",
            os.path.dirname(line_edit.text()) if line_edit.text() else os.path.expanduser("~/NGS"),
            filter_str + ";;All files (*)"
        )
        if file_path:
            line_edit.setText(file_path)

    def _on_preset_changed(self, preset):
        if preset == "Illumina Default (hg38)":
            # ExpansionHunterのデフォルトカタログパス
            default_catalog = os.path.expanduser(
                "~/tools/ExpansionHunter/variant_catalog/grch38/variant_catalog.json"
            )
            self.eh_catalog_edit.setText(default_catalog)
        elif preset == "Clinical STRs Only":
            clinical_catalog = os.path.expanduser(
                "~/tools/ExpansionHunter/variant_catalog/grch38/clinical_repeats.json"
            )
            self.eh_catalog_edit.setText(clinical_catalog)

    def run_expansion_hunter(self):
        """ExpansionHunterを実行"""
        # 検証
        bam_files = self.eh_bam_selector.get_files()
        if not bam_files:
            QMessageBox.warning(self, "Error", "BAM files are required")
            return

        ref = self.eh_ref_edit.text()
        if not ref or not os.path.exists(ref):
            QMessageBox.warning(self, "Error", "Valid reference FASTA is required")
            return

        catalog = self.eh_catalog_edit.text()
        if not catalog or not os.path.exists(catalog):
            QMessageBox.warning(self, "Error", "Variant catalog is required")
            return

        output_dir = self.eh_output_dir.get_path()
        if not output_dir:
            QMessageBox.warning(self, "Error", "Output directory is required")
            return

        os.makedirs(output_dir, exist_ok=True)

        sex = self.eh_sex_combo.currentText()

        # ステップ構築
        steps = []
        for bam in bam_files:
            sample_id = os.path.basename(bam).replace('.bam', '')
            output_prefix = os.path.join(output_dir, sample_id)

            steps.append({
                'name': f'ExpansionHunter ({sample_id})',
                'command': [
                    'bash', '-c',
                    f'source ~/miniconda3/etc/profile.d/conda.sh && '
                    f'conda activate {self.config.conda.env_expansion_hunter} && '
                    f'ExpansionHunter '
                    f'--reads {bam} '
                    f'--reference {ref} '
                    f'--variant-catalog {catalog} '
                    f'--output-prefix {output_prefix} '
                    f'--sex {sex}'
                ]
            })

        self.worker = MultiStepWorker(steps, "ExpansionHunter")
        self.worker.output_signal.connect(self.log_widget.log)
        self.worker.progress_signal.connect(self.eh_progress.set_progress)
        self.worker.finished_signal.connect(self._on_eh_finished)

        self.eh_run_btn.setEnabled(False)
        self.eh_progress.set_running(True)
        self.worker.start()

    def _on_eh_finished(self, return_code, message):
        self.eh_run_btn.setEnabled(True)
        self.eh_progress.set_running(False)

        if return_code == 0:
            self.eh_progress.set_progress(100)
            QMessageBox.information(self, "Complete", "ExpansionHunter analysis completed!")
        else:
            QMessageBox.warning(self, "Error", f"Analysis failed:\n{message}")

    def run_megane(self):
        """MEGAnEを実行"""
        bam_files = self.me_bam_selector.get_files()
        if not bam_files:
            QMessageBox.warning(self, "Error", "BAM files are required")
            return

        ref = self.me_ref_edit.text()
        if not ref or not os.path.exists(ref):
            QMessageBox.warning(self, "Error", "Valid reference FASTA is required")
            return

        output_dir = self.me_output_dir.get_path()
        if not output_dir:
            QMessageBox.warning(self, "Error", "Output directory is required")
            return

        os.makedirs(output_dir, exist_ok=True)

        # ME types
        me_types = []
        if self.me_alu_check.isChecked():
            me_types.append("Alu")
        if self.me_l1_check.isChecked():
            me_types.append("L1")
        if self.me_sva_check.isChecked():
            me_types.append("SVA")

        if not me_types:
            QMessageBox.warning(self, "Error", "Select at least one ME type")
            return

        threads = self.me_threads.value()
        kmer = self.me_kmer_spin.value()
        min_support = self.me_support_spin.value()

        # 確認ダイアログ
        reply = QMessageBox.question(
            self, "Confirm",
            "MEGAnE analysis may take a long time.\n"
            "Initial k-mer database creation requires 64GB+ memory.\n\n"
            "Continue?",
            QMessageBox.Yes | QMessageBox.No, QMessageBox.No
        )
        if reply != QMessageBox.Yes:
            return

        steps = []
        for bam in bam_files:
            sample_id = os.path.basename(bam).replace('.bam', '')
            sample_output = os.path.join(output_dir, sample_id)
            os.makedirs(sample_output, exist_ok=True)

            steps.append({
                'name': f'MEGAnE ({sample_id})',
                'command': [
                    'bash', '-c',
                    f'source ~/miniconda3/etc/profile.d/conda.sh && '
                    f'conda activate {self.config.conda.env_megane} && '
                    f'megane discover '
                    f'--bam {bam} '
                    f'--reference {ref} '
                    f'--outdir {sample_output} '
                    f'--threads {threads} '
                    f'--kmer {kmer} '
                    f'--min-support {min_support} '
                    f'--me-types {",".join(me_types)}'
                ]
            })

        self.worker = MultiStepWorker(steps, "MEGAnE")
        self.worker.output_signal.connect(self.log_widget.log)
        self.worker.progress_signal.connect(self.me_progress.set_progress)
        self.worker.finished_signal.connect(self._on_me_finished)

        self.me_run_btn.setEnabled(False)
        self.me_progress.set_running(True)
        self.worker.start()

    def _on_me_finished(self, return_code, message):
        self.me_run_btn.setEnabled(True)
        self.me_progress.set_running(False)

        if return_code == 0:
            self.me_progress.set_progress(100)
            QMessageBox.information(self, "Complete", "MEGAnE analysis completed!")
        else:
            QMessageBox.warning(self, "Error", f"Analysis failed:\n{message}")


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    window = RepeatMEGUI()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
