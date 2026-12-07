#!/usr/bin/env python3
"""
SV Analysis GUI
================
構造変異(SV)検出ツールの統合GUI
- Manta (Illumina公式、高精度)
- Delly (Deletion, Duplication, Inversion, Translocation対応)
- Smoove (Lumpy wrapper、高速)
- SURVIVOR (複数ツール結果の統合)
"""

import sys
import os
from pathlib import Path

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QFrame, QScrollArea,
    QListWidget, QAbstractItemView
)
from PyQt5.QtCore import Qt
from PyQt5.QtGui import QFont

sys.path.insert(0, str(Path(__file__).parent))
from core.config import get_config
from core.widgets import BAMFileSelector, LogWidget, ProgressWidget, OutputDirWidget, ThreadsWidget
from core.workers import AnalysisWorker, MultiStepWorker


class SVAnalysisGUI(QMainWindow):
    """構造変異解析GUI"""

    def __init__(self):
        super().__init__()
        self.config = get_config()
        self.worker = None
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        self.setWindowTitle("SV Analysis - Structural Variant Detection")
        self.setWindowOpacity(0.92)   # 半透明
        self.setMinimumSize(900, 750)

        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # ヘッダー
        header = QLabel("Structural Variant Analysis")
        header.setFont(QFont("Arial", 18, QFont.Bold))
        header.setStyleSheet("color: #e74c3c; padding: 10px;")
        header.setAlignment(Qt.AlignCenter)
        main_layout.addWidget(header)

        desc = QLabel(
            "Manta / Delly / Smoove / SURVIVOR を使用した構造変異検出\n"
            "複数ツールの結果を統合して信頼性の高いSVコールを生成"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #595959; margin-bottom: 10px;")
        desc.setAlignment(Qt.AlignCenter)
        main_layout.addWidget(desc)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # 入力設定
        input_group = QGroupBox("Input Files")
        input_layout = QVBoxLayout(input_group)

        # BAMファイル選択
        self.bam_selector = BAMFileSelector("BAM Files (Tumor/Sample)")
        input_layout.addWidget(self.bam_selector)

        # リファレンス
        ref_layout = QHBoxLayout()
        ref_layout.addWidget(QLabel("Reference FASTA:"))
        self.ref_edit = QLineEdit(self.config.paths.ref_genome)
        ref_layout.addWidget(self.ref_edit)
        ref_btn = QPushButton("...")
        ref_btn.setFixedWidth(30)
        ref_btn.clicked.connect(self._browse_reference)
        ref_btn.setAccessibleName("リファレンスFASTAファイルを参照")
        ref_layout.addWidget(ref_btn)
        input_layout.addLayout(ref_layout)

        scroll_layout.addWidget(input_group)

        # 出力設定
        output_group = QGroupBox("Output Settings")
        output_layout = QVBoxLayout(output_group)

        self.output_dir = OutputDirWidget(start_dir=self.config.paths.results_dir)
        output_layout.addWidget(self.output_dir)

        self.threads = ThreadsWidget(default=self.config.resources.bcftools_threads)
        output_layout.addWidget(self.threads)

        scroll_layout.addWidget(output_group)

        # ツール選択
        tools_group = QGroupBox("SV Detection Tools")
        tools_layout = QVBoxLayout(tools_group)

        # === Manta ===
        manta_frame = QFrame()
        manta_frame.setStyleSheet("QFrame { background-color: #f0fff0; border-radius: 5px; padding: 5px; }")
        manta_inner = QVBoxLayout(manta_frame)

        manta_row = QHBoxLayout()
        self.manta_check = QCheckBox("Manta (Illumina)")
        self.manta_check.setChecked(True)
        self.manta_check.setStyleSheet("font-weight: bold; color: #1a8535; font-size: 13px;")
        manta_row.addWidget(self.manta_check)
        manta_row.addWidget(QLabel("[推奨]"))
        manta_row.addStretch()
        manta_inner.addLayout(manta_row)

        manta_desc = QLabel(
            "Illumina公式の高精度SV検出ツール\n"
            "DEL (欠失), DUP (重複), INS (挿入), INV (逆位) 対応\n"
            "Split-read + Paired-end両方を使用、50bp以上のSVを検出"
        )
        manta_desc.setStyleSheet("color: #555; font-size: 10px; margin-left: 20px;")
        manta_inner.addWidget(manta_desc)
        tools_layout.addWidget(manta_frame)

        # === Delly ===
        delly_frame = QFrame()
        delly_frame.setStyleSheet("QFrame { background-color: #f0f8ff; border-radius: 5px; padding: 5px; }")
        delly_inner = QVBoxLayout(delly_frame)

        delly_row = QHBoxLayout()
        self.delly_check = QCheckBox("Delly")
        self.delly_check.setChecked(True)
        self.delly_check.setStyleSheet("font-weight: bold; color: #3498db; font-size: 13px;")
        delly_row.addWidget(self.delly_check)
        delly_row.addStretch()
        delly_inner.addLayout(delly_row)

        delly_desc = QLabel(
            "多機能SV検出ツール - DEL/DUP/INV/TRA(転座)対応\n"
            "小さなSV (300bp~) の検出に優れる\n"
            "Germline/Somatic両対応、コホート解析可能"
        )
        delly_desc.setStyleSheet("color: #555; font-size: 10px; margin-left: 20px;")
        delly_inner.addWidget(delly_desc)
        tools_layout.addWidget(delly_frame)

        # === Smoove ===
        smoove_frame = QFrame()
        smoove_frame.setStyleSheet("QFrame { background-color: #f5f0ff; border-radius: 5px; padding: 5px; }")
        smoove_inner = QVBoxLayout(smoove_frame)

        smoove_row = QHBoxLayout()
        self.smoove_check = QCheckBox("Smoove (Lumpy wrapper)")
        self.smoove_check.setChecked(False)
        self.smoove_check.setStyleSheet("font-weight: bold; color: #9b59b6; font-size: 13px;")
        smoove_row.addWidget(self.smoove_check)
        smoove_row.addStretch()
        smoove_inner.addLayout(smoove_row)

        smoove_desc = QLabel(
            "Lumpyベースの高速SV検出 - 低メモリ使用\n"
            "Population-scale解析に最適化\n"
            "DEL/DUP/INV対応 (TRAは非対応)"
        )
        smoove_desc.setStyleSheet("color: #555; font-size: 10px; margin-left: 20px;")
        smoove_inner.addWidget(smoove_desc)
        tools_layout.addWidget(smoove_frame)

        # === SURVIVOR統合 ===
        survivor_frame = QFrame()
        survivor_frame.setStyleSheet("QFrame { background-color: #fff0f0; border-radius: 5px; padding: 5px; }")
        survivor_inner = QVBoxLayout(survivor_frame)

        survivor_row = QHBoxLayout()
        self.survivor_check = QCheckBox("SURVIVOR (結果統合)")
        self.survivor_check.setChecked(True)
        self.survivor_check.setStyleSheet("font-weight: bold; color: #e74c3c; font-size: 13px;")
        survivor_row.addWidget(self.survivor_check)
        self.survivor_min_spin = QSpinBox()
        self.survivor_min_spin.setRange(1, 3)
        self.survivor_min_spin.setValue(2)
        survivor_row.addWidget(QLabel("最小一致ツール数:"))
        survivor_row.addWidget(self.survivor_min_spin)
        survivor_row.addStretch()
        survivor_inner.addLayout(survivor_row)

        survivor_desc = QLabel(
            "複数SVコーラーの結果を統合してコンセンサスコールを生成\n"
            "偽陽性を削減し、信頼性の高いSVセットを出力\n"
            "ブレークポイントのマージ距離: 1000bp"
        )
        survivor_desc.setStyleSheet("color: #555; font-size: 10px; margin-left: 20px;")
        survivor_inner.addWidget(survivor_desc)
        tools_layout.addWidget(survivor_frame)

        scroll_layout.addWidget(tools_group)

        # フィルタ設定
        filter_group = QGroupBox("Filter Settings")
        filter_layout = QGridLayout(filter_group)

        filter_layout.addWidget(QLabel("Min SV Size (bp):"), 0, 0)
        self.min_size_spin = QSpinBox()
        self.min_size_spin.setRange(50, 10000)
        self.min_size_spin.setValue(50)
        filter_layout.addWidget(self.min_size_spin, 0, 1)

        filter_layout.addWidget(QLabel("Max SV Size (bp):"), 0, 2)
        self.max_size_spin = QSpinBox()
        self.max_size_spin.setRange(1000, 100000000)
        self.max_size_spin.setValue(10000000)
        filter_layout.addWidget(self.max_size_spin, 0, 3)

        filter_layout.addWidget(QLabel("Min Support Reads:"), 1, 0)
        self.min_support_spin = QSpinBox()
        self.min_support_spin.setRange(1, 20)
        self.min_support_spin.setValue(3)
        filter_layout.addWidget(self.min_support_spin, 1, 1)

        scroll_layout.addWidget(filter_group)

        # Conda環境設定
        env_group = QGroupBox("🐍 Conda Environments")
        env_layout = QGridLayout(env_group)
        env_layout.setSpacing(6)

        env_items = [
            ("Manta:", "env_manta", self.config.conda.env_manta),
            ("Delly:", "env_delly", self.config.conda.env_delly),
            ("Smoove/SURVIVOR:", "env_qc", self.config.conda.env_qc),
        ]

        self.env_edits = {}
        for row, (label_text, key, value) in enumerate(env_items):
            label = QLabel(label_text)
            label.setStyleSheet("font-size: 12px;")
            edit = QLineEdit(value)
            edit.setStyleSheet("font-size: 12px; padding: 3px;")
            self.env_edits[key] = edit
            env_layout.addWidget(label, row, 0)
            env_layout.addWidget(edit, row, 1)

        scroll_layout.addWidget(env_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        main_layout.addWidget(scroll)

        # 実行コントロール
        control_frame = QFrame()
        control_frame.setFrameStyle(QFrame.StyledPanel)
        control_layout = QHBoxLayout(control_frame)

        self.progress = ProgressWidget()
        control_layout.addWidget(self.progress)

        self.run_btn = QPushButton("Run SV Analysis")
        self.run_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                padding: 12px 30px;
                border-radius: 5px;
            }
            QPushButton:hover { background-color: #c0392b; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
            QPushButton:disabled { background-color: #95a5a6; }
        """)
        self.run_btn.clicked.connect(self.run_analysis)
        control_layout.addWidget(self.run_btn)

        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setEnabled(False)
        self.stop_btn.setStyleSheet("""
            QPushButton {
                background-color: #595959;
                color: white;
                padding: 12px 20px;
                border-radius: 5px;
            }
            QPushButton:hover { background-color: #95a5a6; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.stop_btn.clicked.connect(self.stop_analysis)
        control_layout.addWidget(self.stop_btn)

        main_layout.addWidget(control_frame)

        # ログ
        self.log_widget = LogWidget()
        self.log_widget.setMaximumHeight(250)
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

    def _browse_reference(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select Reference FASTA",
            os.path.dirname(self.ref_edit.text()) if self.ref_edit.text() else os.path.expanduser("~/NGS"),
            "FASTA files (*.fasta *.fa);;All files (*)"
        )
        if file_path:
            self.ref_edit.setText(file_path)

    def validate_inputs(self):
        """入力を検証"""
        errors = []

        if not self.bam_selector.get_files():
            errors.append("BAM files are required")

        if not self.ref_edit.text():
            errors.append("Reference FASTA is required")
        elif not os.path.exists(self.ref_edit.text()):
            errors.append(f"Reference not found: {self.ref_edit.text()}")

        if not self.output_dir.get_path():
            errors.append("Output directory is required")

        if not any([self.manta_check.isChecked(), self.delly_check.isChecked(),
                    self.smoove_check.isChecked()]):
            errors.append("Select at least one SV detection tool")

        return errors

    def run_analysis(self):
        """解析を実行"""
        errors = self.validate_inputs()
        if errors:
            QMessageBox.warning(self, "Validation Error", "\n".join(errors))
            return

        # 出力ディレクトリ作成
        output_dir = self.output_dir.get_path()
        os.makedirs(output_dir, exist_ok=True)

        # ステップを構築
        steps = []
        bam_files = self.bam_selector.get_files()
        ref = self.ref_edit.text()
        threads = self.threads.value()

        vcf_outputs = []

        for bam in bam_files:
            sample_id = os.path.basename(bam).replace('.bam', '')
            sample_dir = os.path.join(output_dir, sample_id)
            os.makedirs(sample_dir, exist_ok=True)

            # Manta
            if self.manta_check.isChecked():
                manta_dir = os.path.join(sample_dir, 'manta')
                manta_vcf = os.path.join(manta_dir, 'results/variants/diploidSV.vcf.gz')
                steps.append({
                    'name': f'Manta ({sample_id})',
                    'command': [
                        'bash', '-c',
                        f'source ~/miniconda3/etc/profile.d/conda.sh && '
                        f'conda activate {self.config.conda.env_manta} && '
                        f'configManta.py --bam {bam} --referenceFasta {ref} '
                        f'--runDir {manta_dir} && '
                        f'{manta_dir}/runWorkflow.py -j {threads}'
                    ]
                })
                vcf_outputs.append(manta_vcf)

            # Delly
            if self.delly_check.isChecked():
                delly_vcf = os.path.join(sample_dir, f'{sample_id}_delly.vcf.gz')
                steps.append({
                    'name': f'Delly ({sample_id})',
                    'command': [
                        'bash', '-c',
                        f'source ~/miniconda3/etc/profile.d/conda.sh && '
                        f'conda activate {self.config.conda.env_delly} && '
                        f'delly call -g {ref} -o {delly_vcf} {bam}'
                    ]
                })
                vcf_outputs.append(delly_vcf)

            # Smoove
            if self.smoove_check.isChecked():
                smoove_dir = os.path.join(sample_dir, 'smoove')
                smoove_vcf = os.path.join(smoove_dir, f'{sample_id}-smoove.genotyped.vcf.gz')
                steps.append({
                    'name': f'Smoove ({sample_id})',
                    'command': [
                        'bash', '-c',
                        f'source ~/miniconda3/etc/profile.d/conda.sh && '
                        f'conda activate {self.config.conda.env_qc} && '
                        f'smoove call -x --genotype --name {sample_id} '
                        f'--fasta {ref} -p {threads} --outdir {smoove_dir} {bam}'
                    ]
                })
                vcf_outputs.append(smoove_vcf)

        # SURVIVOR統合
        if self.survivor_check.isChecked() and len(vcf_outputs) > 1:
            vcf_list_file = os.path.join(output_dir, 'vcf_list.txt')
            merged_vcf = os.path.join(output_dir, 'merged_sv.vcf')
            min_support = self.survivor_min_spin.value()

            steps.append({
                'name': 'SURVIVOR merge',
                'command': [
                    'bash', '-c',
                    f'echo "{chr(10).join(vcf_outputs)}" > {vcf_list_file} && '
                    f'source ~/miniconda3/etc/profile.d/conda.sh && '
                    f'conda activate {self.config.conda.env_qc} && '
                    f'SURVIVOR merge {vcf_list_file} 1000 {min_support} 1 1 0 {self.min_size_spin.value()} {merged_vcf} && '
                    f'bgzip -f {merged_vcf} && tabix -p vcf {merged_vcf}.gz'
                ]
            })

        # ワーカー開始
        self.worker = MultiStepWorker(steps, "SV Analysis")
        self.worker.output_signal.connect(self.log_widget.log)
        self.worker.progress_signal.connect(self.progress.set_progress)
        self.worker.finished_signal.connect(self._on_finished)

        self.run_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self.progress.set_running(True)

        self.worker.start()

    def stop_analysis(self):
        if self.worker:
            self.worker.stop()

    def _on_finished(self, return_code, message):
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)
        self.progress.set_running(False)

        if return_code == 0:
            self.progress.set_progress(100)
            self.statusBar().showMessage("Analysis completed successfully")
            QMessageBox.information(self, "Complete", "SV analysis completed successfully!")
        else:
            self.statusBar().showMessage(f"Analysis failed: {message}")
            QMessageBox.warning(self, "Error", f"Analysis failed:\n{message}")


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    window = SVAnalysisGUI()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
