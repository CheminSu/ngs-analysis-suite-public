#!/usr/bin/env python3
"""
NGS Analysis Tools - Unified GUI Application
=============================================
NGS解析ツールの統合GUIアプリケーション

機能:
- NGS Pipeline: Trio/Singleton バリアントコール
- Family Analysis: 家族関係性解析・QC
- CNV Analysis: CNVkit / GATK gCNV

使用方法:
    python ngs_tools_gui.py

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
    QTabWidget, QGridLayout, QSpinBox, QDoubleSpinBox, QFrame,
    QSplitter, QStatusBar, QScrollArea, QListWidget, QListWidgetItem,
    QAbstractItemView, QSizePolicy, QDialog, QDialogButtonBox,
    QRadioButton, QButtonGroup, QStackedWidget, QTableWidget,
    QTableWidgetItem, QHeaderView, QToolButton, QMenu, QAction
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QSize
from PyQt5.QtGui import QFont, QIcon, QColor, QBrush, QPalette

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
REFERENCE_FASTA = _cfg.paths.ref_genome or f"{REFS_DIR}/Homo_sapiens_assembly38.fasta"
SOMALIER_SITES = _cfg.paths.somalier_sites or f"{REFS_DIR}/somalier/sites.hg38.vcf.gz"


# ==============================================================================
#                          共通ウィジェット
# ==============================================================================

class BAMFileSelector(QGroupBox):
    """BAMファイル選択ウィジェット（複数選択対応）"""
    files_changed = pyqtSignal()

    def __init__(self, title="BAM Files", parent=None):
        super().__init__(title, parent)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)
        self.file_list = QListWidget()
        self.file_list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.file_list.setMinimumHeight(80)
        layout.addWidget(self.file_list)

        btn_layout = QHBoxLayout()
        self.add_btn = QPushButton("+ Add BAM")
        self.add_btn.clicked.connect(self.add_files)
        self.add_btn.setStyleSheet("background-color: #1a8535; color: white;")
        btn_layout.addWidget(self.add_btn)

        self.add_dir_btn = QPushButton("+ Add Dir")
        self.add_dir_btn.clicked.connect(self.add_directory)
        self.add_dir_btn.setStyleSheet("background-color: #3498db; color: white;")
        btn_layout.addWidget(self.add_dir_btn)

        self.remove_btn = QPushButton("- Remove")
        self.remove_btn.clicked.connect(self.remove_selected)
        self.remove_btn.setStyleSheet("background-color: #e74c3c; color: white;")
        btn_layout.addWidget(self.remove_btn)

        self.clear_btn = QPushButton("Clear")
        self.clear_btn.clicked.connect(self.clear_all)
        btn_layout.addWidget(self.clear_btn)
        layout.addLayout(btn_layout)

        self.count_label = QLabel("0 files")
        self.count_label.setStyleSheet("color: #595959;")
        layout.addWidget(self.count_label)

    def add_files(self):
        files, _ = QFileDialog.getOpenFileNames(
            self, "Select BAM Files", os.path.expanduser("~/NGS"),
            "BAM files (*.bam);;All files (*)"
        )
        for f in files:
            if f and not self._file_exists(f):
                self.file_list.addItem(f)
        self._update_count()
        self.files_changed.emit()

    def add_directory(self):
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            for f in Path(dir_path).glob("*.bam"):
                if not self._file_exists(str(f)):
                    self.file_list.addItem(str(f))
            self._update_count()
            self.files_changed.emit()

    def remove_selected(self):
        for item in self.file_list.selectedItems():
            self.file_list.takeItem(self.file_list.row(item))
        self._update_count()
        self.files_changed.emit()

    def clear_all(self):
        self.file_list.clear()
        self._update_count()
        self.files_changed.emit()

    def _file_exists(self, path):
        for i in range(self.file_list.count()):
            if self.file_list.item(i).text() == path:
                return True
        return False

    def _update_count(self):
        count = self.file_list.count()
        self.count_label.setText(f"{count} file{'s' if count != 1 else ''}")

    def get_files(self):
        return [self.file_list.item(i).text() for i in range(self.file_list.count())]

    def set_files(self, files):
        self.file_list.clear()
        for f in files:
            self.file_list.addItem(f)
        self._update_count()


class SampleInputWidget(QGroupBox):
    """サンプル入力用のウィジェット（FASTQ/BAM両対応）"""
    sample_changed = pyqtSignal()

    def __init__(self, title, sample_type, parent=None):
        super().__init__(title, parent)
        self.sample_type = sample_type
        self.input_mode = "fastq"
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
        self.id_edit.setPlaceholderText(f"{self.sample_type} ID")
        self.id_edit.textChanged.connect(lambda: self.sample_changed.emit())
        id_layout.addWidget(self.id_edit)
        layout.addLayout(id_layout)

        # FASTQモード
        self.fastq_widget = QWidget()
        fastq_layout = QGridLayout(self.fastq_widget)
        fastq_layout.setContentsMargins(0, 0, 0, 0)

        fastq_layout.addWidget(QLabel("R1:"), 0, 0)
        self.r1_edit = QLineEdit()
        self.r1_edit.setPlaceholderText("FASTQ R1")
        fastq_layout.addWidget(self.r1_edit, 0, 1)
        self.r1_btn = QPushButton("...")
        self.r1_btn.setFixedWidth(30)
        self.r1_btn.setAccessibleName("FASTQ R1ファイルを参照")
        self.r1_btn.clicked.connect(lambda: self._browse_fastq(self.r1_edit, True))
        fastq_layout.addWidget(self.r1_btn, 0, 2)

        fastq_layout.addWidget(QLabel("R2:"), 1, 0)
        self.r2_edit = QLineEdit()
        self.r2_edit.setPlaceholderText("FASTQ R2")
        fastq_layout.addWidget(self.r2_edit, 1, 1)
        self.r2_btn = QPushButton("...")
        self.r2_btn.setFixedWidth(30)
        self.r2_btn.setAccessibleName("FASTQ R2ファイルを参照")
        self.r2_btn.clicked.connect(lambda: self._browse_fastq(self.r2_edit, False))
        fastq_layout.addWidget(self.r2_btn, 1, 2)
        layout.addWidget(self.fastq_widget)

        # BAMモード
        self.bam_widget = QWidget()
        bam_layout = QHBoxLayout(self.bam_widget)
        bam_layout.setContentsMargins(0, 0, 0, 0)
        bam_layout.addWidget(QLabel("BAM:"))
        self.bam_edit = QLineEdit()
        self.bam_edit.setPlaceholderText("BAM file")
        self.bam_edit.textChanged.connect(lambda: self.sample_changed.emit())
        bam_layout.addWidget(self.bam_edit)
        self.bam_btn = QPushButton("...")
        self.bam_btn.setFixedWidth(30)
        self.bam_btn.setAccessibleName("BAMファイルを参照")
        self.bam_btn.clicked.connect(self._browse_bam)
        bam_layout.addWidget(self.bam_btn)
        layout.addWidget(self.bam_widget)
        self.bam_widget.hide()

        # 性別
        sex_layout = QHBoxLayout()
        sex_layout.addWidget(QLabel("Sex:"))
        self.sex_combo = QComboBox()
        self.sex_combo.addItems(["Unknown", "Male", "Female"])
        self.sex_combo.setFixedWidth(100)
        sex_layout.addWidget(self.sex_combo)
        sex_layout.addStretch()
        layout.addLayout(sex_layout)

    def _on_mode_changed(self):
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
        start_dir = os.path.expanduser("~/NGS")
        if self.r1_edit.text():
            start_dir = os.path.dirname(self.r1_edit.text())

        file_path, _ = QFileDialog.getOpenFileName(
            self, f"Select FASTQ for {self.sample_type}", start_dir,
            "FASTQ files (*.fastq.gz *.fq.gz);;All files (*)"
        )
        if file_path:
            line_edit.setText(file_path)
            if is_r1:
                if not self.id_edit.text():
                    sample_id = extract_sample_id_from_fastq(file_path)
                    if sample_id:
                        self.id_edit.setText(sample_id)
                if not self.r2_edit.text():
                    r2_path = self._auto_detect_r2(file_path)
                    if r2_path:
                        self.r2_edit.setText(r2_path)
            self.sample_changed.emit()

    def _auto_detect_r2(self, r1_path):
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
        file_path, _ = QFileDialog.getOpenFileName(
            self, f"Select BAM for {self.sample_type}",
            os.path.expanduser("~/NGS"), "BAM files (*.bam);;All files (*)"
        )
        if file_path:
            self.bam_edit.setText(file_path)
            if not self.id_edit.text():
                sample_id = os.path.basename(file_path).replace(".bam", "")
                self.id_edit.setText(sample_id)
            self.sample_changed.emit()

    def get_data(self):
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
        data = self.get_data()
        if not data['id']:
            return False
        if data['mode'] == 'fastq':
            return bool(data['r1'] and data['r2'])
        return bool(data['bam'])

    def clear(self):
        self.id_edit.clear()
        self.r1_edit.clear()
        self.r2_edit.clear()
        self.bam_edit.clear()
        self.sex_combo.setCurrentIndex(0)


# ==============================================================================
#                          Family Analysis Tab
# ==============================================================================

class FamilyAnalysisTab(QWidget):
    """家族解析タブ"""

    def __init__(self, log_callback, parent=None):
        super().__init__(parent)
        self.log = log_callback
        self.worker = None
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ヘッダー
        header = QLabel("Family Analysis - Trio Relatedness & QC")
        header.setFont(QFont("Arial", 16, QFont.Bold))
        header.setStyleSheet("color: #16a085; padding: 10px;")
        layout.addWidget(header)

        desc = QLabel(
            "家族関係性の確認、メンデル遺伝エラー検出、性別判定を行います。\n"
            "FASTQ または BAM ファイルを入力してください。"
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

        # Trio入力
        trio_group = QGroupBox("Trio Samples")
        trio_layout = QHBoxLayout()

        self.proband_input = SampleInputWidget("Proband", "Proband")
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
        scroll_layout.addWidget(trio_group)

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
        scroll_layout.addWidget(output_group)

        # 解析オプション
        options_group = QGroupBox("Analysis Options")
        options_layout = QVBoxLayout()

        self.somalier_check = QCheckBox("Somalier (高速関係性解析)")
        self.somalier_check.setChecked(True)
        options_layout.addWidget(self.somalier_check)

        self.peddy_check = QCheckBox("Peddy (詳細家族検証)")
        self.peddy_check.setChecked(True)
        options_layout.addWidget(self.peddy_check)

        self.mendelian_check = QCheckBox("Mendelian Error Check")
        self.mendelian_check.setChecked(True)
        options_layout.addWidget(self.mendelian_check)

        self.sex_check = QCheckBox("Sex Verification")
        self.sex_check.setChecked(True)
        options_layout.addWidget(self.sex_check)

        options_group.setLayout(options_layout)
        scroll_layout.addWidget(options_group)

        # 結果表示
        results_group = QGroupBox("Results")
        results_layout = QGridLayout()

        results_layout.addWidget(QLabel("親子関係:"), 0, 0)
        self.parent_child_label = QLabel("-")
        self.parent_child_label.setFont(QFont("Arial", 12, QFont.Bold))
        results_layout.addWidget(self.parent_child_label, 0, 1)

        results_layout.addWidget(QLabel("メンデルエラー率:"), 1, 0)
        self.mendelian_label = QLabel("-")
        self.mendelian_label.setFont(QFont("Arial", 12, QFont.Bold))
        results_layout.addWidget(self.mendelian_label, 1, 1)

        results_layout.addWidget(QLabel("性別判定:"), 2, 0)
        self.sex_label = QLabel("-")
        self.sex_label.setFont(QFont("Arial", 12, QFont.Bold))
        results_layout.addWidget(self.sex_label, 2, 1)

        results_group.setLayout(results_layout)
        scroll_layout.addWidget(results_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

    def _browse_output_dir(self):
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Output Directory", os.path.expanduser("~/NGS")
        )
        if dir_path:
            self.output_dir_edit.setText(dir_path)

    def validate(self):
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

    def get_config(self):
        return {
            'proband': self.proband_input.get_data(),
            'father': self.father_input.get_data(),
            'mother': self.mother_input.get_data(),
            'output_dir': self.output_dir_edit.text().strip(),
            'threads': self.threads_spin.value(),
            'run_somalier': self.somalier_check.isChecked(),
            'run_peddy': self.peddy_check.isChecked(),
            'run_mendelian': self.mendelian_check.isChecked(),
            'run_sex_check': self.sex_check.isChecked(),
        }

    def generate_script(self):
        """解析スクリプトを生成"""
        config = self.get_config()
        output_dir = config['output_dir']
        os.makedirs(output_dir, exist_ok=True)

        script_path = os.path.join(output_dir, "run_family_analysis.sh")
        proband = config['proband']
        father = config['father']
        mother = config['mother']

        # サニタイズ: サンプルIDとパスをシェルインジェクションから保護
        _sq = shlex.quote
        script = f"""#!/bin/bash
set -e

# Family Analysis Script
# Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

OUTPUT_DIR={_sq(output_dir)}
THREADS={int(config['threads'])}
REF={_sq(REFERENCE_FASTA)}

PROBAND_ID={_sq(proband['id'])}
FATHER_ID={_sq(father['id'])}
MOTHER_ID={_sq(mother['id'])}

echo "=========================================="
echo "  Family Analysis - Trio QC"
echo "=========================================="
echo "Proband: $PROBAND_ID"
echo "Father:  $FATHER_ID"
echo "Mother:  $MOTHER_ID"

cd "$OUTPUT_DIR"
mkdir -p bam vcf results

"""

        # BAM準備
        if proband['mode'] == 'bam':
            script += f"""
# Using existing BAM files
PROBAND_BAM_SRC={_sq(proband['bam'])}
FATHER_BAM_SRC={_sq(father['bam'])}
MOTHER_BAM_SRC={_sq(mother['bam'])}

ln -sf "$PROBAND_BAM_SRC" "$OUTPUT_DIR/bam/${{PROBAND_ID}}.bam" 2>/dev/null || cp "$PROBAND_BAM_SRC" "$OUTPUT_DIR/bam/${{PROBAND_ID}}.bam"
ln -sf "$FATHER_BAM_SRC" "$OUTPUT_DIR/bam/${{FATHER_ID}}.bam" 2>/dev/null || cp "$FATHER_BAM_SRC" "$OUTPUT_DIR/bam/${{FATHER_ID}}.bam"
ln -sf "$MOTHER_BAM_SRC" "$OUTPUT_DIR/bam/${{MOTHER_ID}}.bam" 2>/dev/null || cp "$MOTHER_BAM_SRC" "$OUTPUT_DIR/bam/${{MOTHER_ID}}.bam"

for bam in "$OUTPUT_DIR/bam/"*.bam; do
    if [ ! -f "${{bam}}.bai" ]; then
        samtools index -@ $THREADS "$bam"
    fi
done

PROBAND_BAM="$OUTPUT_DIR/bam/${{PROBAND_ID}}.bam"
FATHER_BAM="$OUTPUT_DIR/bam/${{FATHER_ID}}.bam"
MOTHER_BAM="$OUTPUT_DIR/bam/${{MOTHER_ID}}.bam"
"""
        else:
            # FASTQからアライメント
            # 注: Python f-string中で {var} はPython側で展開 (→PROBAND等)
            # ${{{var}_ID}} は ${PROBAND_ID} 等のシェル変数参照を生成
            for sample, var in [(proband, 'PROBAND'), (father, 'FATHER'), (mother, 'MOTHER')]:
                script += f"""
# Align ${var}_ID
{var}_R1={_sq(sample['r1'])}
{var}_R2={_sq(sample['r2'])}
{var}_BAM="$OUTPUT_DIR/bam/${{{var}_ID}}.bam"
if [ ! -f "${var}_BAM" ]; then
    if command -v pbrun &> /dev/null; then
        pbrun fq2bam --ref "$REF" --in-fq "${var}_R1" "${var}_R2" --out-bam "${var}_BAM" --num-gpus 1
    else
        bwa mem -t $THREADS -R "@RG\\tID:${{{var}_ID}}\\tSM:${{{var}_ID}}\\tPL:ILLUMINA" "$REF" "${var}_R1" "${var}_R2" | samtools sort -@ $THREADS -o "${var}_BAM" -
        samtools index -@ $THREADS "${var}_BAM"
    fi
fi
"""

        # PEDファイル
        script += f"""
# Create PED file
printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
  '#Family_ID' 'Individual_ID' 'Paternal_ID' 'Maternal_ID' 'Sex' 'Phenotype' \\
  'FAM001' "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID" '{proband['sex']}' '2' \\
  'FAM001' "$FATHER_ID" '0' '0' '1' '1' \\
  'FAM001' "$MOTHER_ID" '0' '0' '2' '1' \\
  > "$OUTPUT_DIR/family.ped"
"""

        # Variant calling
        script += """
# Quick variant calling
echo "=== Variant Calling ==="
bcftools mpileup -Ou -f "$REF" -r chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chrX,chrY --threads $THREADS "$PROBAND_BAM" "$FATHER_BAM" "$MOTHER_BAM" | bcftools call -mv -Oz -o "$OUTPUT_DIR/vcf/trio.vcf.gz"
bcftools index -t "$OUTPUT_DIR/vcf/trio.vcf.gz"
"""

        # Somalier
        if config['run_somalier']:
            script += f"""
# Somalier
echo "=== Somalier Analysis ==="
mkdir -p "$OUTPUT_DIR/results/somalier"
SOMALIER="{TOOLS_DIR}/somalier/somalier"
SOMALIER_SITES="{SOMALIER_SITES}"
if [ -f "$SOMALIER" ] && [ -f "$SOMALIER_SITES" ]; then
    for BAM in "$OUTPUT_DIR/bam/"*.bam; do
        "$SOMALIER" extract -d "$OUTPUT_DIR/results/somalier" --sites "$SOMALIER_SITES" -f "$REF" "$BAM"
    done
    "$SOMALIER" relate -p "$OUTPUT_DIR/family.ped" -o "$OUTPUT_DIR/results/somalier/somalier" "$OUTPUT_DIR/results/somalier/"*.somalier
    cat "$OUTPUT_DIR/results/somalier/somalier.pairs.tsv"
else
    echo "Somalier not installed"
fi
"""

        # Mendelian error
        if config['run_mendelian']:
            script += """
# Mendelian Error Check
echo "=== Mendelian Error Analysis ==="
bcftools +mendelian "$OUTPUT_DIR/vcf/trio.vcf.gz" -p "$OUTPUT_DIR/family.ped" -T "$OUTPUT_DIR/results/mendelian_errors.txt" 2>&1 | tee "$OUTPUT_DIR/results/mendelian_summary.txt"

TOTAL=$(bcftools view -H "$OUTPUT_DIR/vcf/trio.vcf.gz" | wc -l)
ERRORS=$(wc -l < "$OUTPUT_DIR/results/mendelian_errors.txt" 2>/dev/null || echo 0)
RATE=$(echo "scale=4; $ERRORS / $TOTAL" | bc 2>/dev/null || echo 0)
echo "Error Rate: $RATE" | tee "$OUTPUT_DIR/results/mendelian_error_rate.txt"
"""

        # Sex check
        if config['run_sex_check']:
            script += """
# Sex Verification
echo "=== Sex Verification ==="
for sample in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
    BAM="$OUTPUT_DIR/bam/${sample}.bam"
    X_COV=$(samtools depth -r chrX "$BAM" | awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')
    Y_COV=$(samtools depth -r chrY "$BAM" | awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')
    AUTO=$(samtools depth -r chr1 "$BAM" | head -500000 | awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')
    Y_RATIO=$(echo "scale=4; $Y_COV / $AUTO" | bc 2>/dev/null || echo 0)
    if (( $(echo "$Y_RATIO > 0.1" | bc -l 2>/dev/null || echo 0) )); then SEX="Male"; else SEX="Female"; fi
    echo "$sample: Y_ratio=$Y_RATIO -> $SEX" | tee -a "$OUTPUT_DIR/results/sex_check.txt"
done
"""

        script += """
echo ""
echo "=========================================="
echo "  Family Analysis Complete!"
echo "=========================================="
echo "Results: $OUTPUT_DIR/results/"
"""

        with open(script_path, "w") as f:
            f.write(script)
        os.chmod(script_path, 0o755)

        return script_path


# ==============================================================================
#                          CNV Analysis Tab
# ==============================================================================

class CNVAnalysisTab(QWidget):
    """CNV解析タブ"""

    def __init__(self, log_callback, parent=None):
        super().__init__(parent)
        self.log = log_callback
        self.worker = None
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # 内部タブ（CNVkit / gCNV）
        self.inner_tabs = QTabWidget()
        self.inner_tabs.setStyleSheet("""
            QTabBar::tab {
                padding: 8px 20px;
                font-weight: bold;
            }
            QTabBar::tab:selected {
                background-color: #8e44ad;
                color: white;
            }
        """)

        # CNVkitタブ
        self.cnvkit_panel = self._create_cnvkit_panel()
        self.inner_tabs.addTab(self.cnvkit_panel, "CNVkit")

        # gCNVタブ
        self.gcnv_panel = self._create_gcnv_panel()
        self.inner_tabs.addTab(self.gcnv_panel, "GATK gCNV")

        layout.addWidget(self.inner_tabs)

    def _create_cnvkit_panel(self):
        """CNVkitパネル"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        header = QLabel("CNVkit - Copy Number Variation Analysis")
        header.setFont(QFont("Arial", 14, QFont.Bold))
        header.setStyleSheet("color: #8e44ad; padding: 10px;")
        layout.addWidget(header)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # BAMファイル
        self.cnvkit_bam_selector = BAMFileSelector("解析対象 BAM")
        scroll_layout.addWidget(self.cnvkit_bam_selector)

        # BEDファイル
        bed_group = QGroupBox("Target BED (WES必須)")
        bed_layout = QHBoxLayout()
        self.cnvkit_bed_edit = QLineEdit()
        self.cnvkit_bed_edit.setPlaceholderText("/path/to/target.bed")
        bed_layout.addWidget(self.cnvkit_bed_edit)
        bed_browse = QPushButton("Browse...")
        bed_browse.clicked.connect(lambda: self._browse_file(self.cnvkit_bed_edit, "BED files (*.bed)"))
        bed_browse.setFixedWidth(100)
        bed_layout.addWidget(bed_browse)
        bed_group.setLayout(bed_layout)
        scroll_layout.addWidget(bed_group)

        # コントロールBAM
        self.cnvkit_control_selector = BAMFileSelector("Control BAM (Optional)")
        scroll_layout.addWidget(self.cnvkit_control_selector)

        # 出力設定
        output_group = QGroupBox("Output Settings")
        output_layout = QGridLayout()
        output_layout.addWidget(QLabel("Output Dir:"), 0, 0)
        self.cnvkit_output_edit = QLineEdit()
        self.cnvkit_output_edit.setPlaceholderText("/path/to/output/cnvkit")
        output_layout.addWidget(self.cnvkit_output_edit, 0, 1)
        cnvkit_out_browse = QPushButton("Browse...")
        cnvkit_out_browse.clicked.connect(lambda: self._browse_dir(self.cnvkit_output_edit))
        cnvkit_out_browse.setFixedWidth(100)
        output_layout.addWidget(cnvkit_out_browse, 0, 2)

        output_layout.addWidget(QLabel("Threads:"), 1, 0)
        self.cnvkit_threads_spin = QSpinBox()
        self.cnvkit_threads_spin.setRange(1, os.cpu_count() or 8)
        self.cnvkit_threads_spin.setValue(4)
        output_layout.addWidget(self.cnvkit_threads_spin, 1, 1)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

        return widget

    def _create_gcnv_panel(self):
        """gCNVパネル"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        header = QLabel("GATK gCNV - Germline CNV Caller")
        header.setFont(QFont("Arial", 14, QFont.Bold))
        header.setStyleSheet("color: #16a085; padding: 10px;")
        layout.addWidget(header)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # BAMファイル
        self.gcnv_bam_selector = BAMFileSelector("解析対象 BAM")
        scroll_layout.addWidget(self.gcnv_bam_selector)

        # Intervalsファイル
        bed_group = QGroupBox("Intervals BED")
        bed_layout = QHBoxLayout()
        self.gcnv_bed_edit = QLineEdit()
        self.gcnv_bed_edit.setPlaceholderText("/path/to/intervals.bed")
        bed_layout.addWidget(self.gcnv_bed_edit)
        bed_browse = QPushButton("Browse...")
        bed_browse.clicked.connect(lambda: self._browse_file(self.gcnv_bed_edit, "BED files (*.bed *.interval_list)"))
        bed_browse.setFixedWidth(100)
        bed_layout.addWidget(bed_browse)
        bed_group.setLayout(bed_layout)
        scroll_layout.addWidget(bed_group)

        # コントロールBAM
        self.gcnv_control_selector = BAMFileSelector("Control BAM (PoN用, 10+推奨)")
        scroll_layout.addWidget(self.gcnv_control_selector)

        # 出力設定
        output_group = QGroupBox("Output Settings")
        output_layout = QGridLayout()
        output_layout.addWidget(QLabel("Output Dir:"), 0, 0)
        self.gcnv_output_edit = QLineEdit()
        self.gcnv_output_edit.setPlaceholderText("/path/to/output/gcnv")
        output_layout.addWidget(self.gcnv_output_edit, 0, 1)
        gcnv_out_browse = QPushButton("Browse...")
        gcnv_out_browse.clicked.connect(lambda: self._browse_dir(self.gcnv_output_edit))
        gcnv_out_browse.setFixedWidth(100)
        output_layout.addWidget(gcnv_out_browse, 0, 2)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        scroll_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

        return widget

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

    def get_current_tool(self):
        """現在選択されているツール"""
        return "cnvkit" if self.inner_tabs.currentIndex() == 0 else "gcnv"

    def validate_cnvkit(self):
        errors = []
        if not self.cnvkit_bam_selector.get_files():
            errors.append("BAMファイルを選択してください")
        if not self.cnvkit_output_edit.text().strip():
            errors.append("出力ディレクトリを指定してください")
        return errors

    def validate_gcnv(self):
        errors = []
        if not self.gcnv_bam_selector.get_files():
            errors.append("BAMファイルを選択してください")
        if not self.gcnv_bed_edit.text().strip():
            errors.append("Intervals BEDファイルを指定してください")
        if not self.gcnv_control_selector.get_files():
            errors.append("Control BAMを指定してください")
        if not self.gcnv_output_edit.text().strip():
            errors.append("出力ディレクトリを指定してください")
        return errors

    def generate_cnvkit_script(self):
        """CNVkitスクリプト生成"""
        output_dir = self.cnvkit_output_edit.text().strip()
        os.makedirs(output_dir, exist_ok=True)

        bam_files = self.cnvkit_bam_selector.get_files()
        bed_file = self.cnvkit_bed_edit.text().strip()
        control_bams = self.cnvkit_control_selector.get_files()
        threads = self.cnvkit_threads_spin.value()

        script_path = os.path.join(output_dir, "run_cnvkit.sh")

        _sq = shlex.quote
        script = f"""#!/bin/bash
set -e

OUTPUT_DIR={_sq(output_dir)}
THREADS={int(threads)}
REF={_sq(REFERENCE_FASTA)}

echo "=== CNVkit Analysis ==="
source ~/miniconda3/etc/profile.d/conda.sh
conda activate cnvkit

cd "$OUTPUT_DIR"
"""

        if control_bams:
            control_list = " ".join(_sq(b) for b in control_bams)
            if bed_file:
                script += f"""
cnvkit.py batch --normal {control_list} --targets {_sq(bed_file)} --fasta "$REF" --output-reference "$OUTPUT_DIR/reference.cnn" --output-dir "$OUTPUT_DIR/controls" -p $THREADS
REFERENCE="$OUTPUT_DIR/reference.cnn"
"""
            else:
                script += f"""
cnvkit.py batch --normal {control_list} --method wgs --fasta "$REF" --output-reference "$OUTPUT_DIR/reference.cnn" --output-dir "$OUTPUT_DIR/controls" -p $THREADS
REFERENCE="$OUTPUT_DIR/reference.cnn"
"""
        else:
            script += f"""
cnvkit.py reference -o "$OUTPUT_DIR/flat_reference.cnn" --fasta "$REF"
REFERENCE="$OUTPUT_DIR/flat_reference.cnn"
"""

        for bam in bam_files:
            sample = os.path.basename(bam).replace(".bam", "")
            script += f"""
SAMPLE_BAM={_sq(bam)}
SAMPLE_NAME={_sq(sample)}
echo "Analyzing $SAMPLE_NAME..."
cnvkit.py batch "$SAMPLE_BAM" --reference "$REFERENCE" --output-dir "$OUTPUT_DIR/$SAMPLE_NAME" -p $THREADS --scatter --diagram
"""

        script += """
echo "CNVkit analysis completed!"
"""

        with open(script_path, "w") as f:
            f.write(script)
        os.chmod(script_path, 0o755)

        return script_path

    def generate_gcnv_script(self):
        """gCNVスクリプト生成"""
        output_dir = self.gcnv_output_edit.text().strip()
        os.makedirs(output_dir, exist_ok=True)

        bam_files = self.gcnv_bam_selector.get_files()
        bed_file = self.gcnv_bed_edit.text().strip()
        control_bams = self.gcnv_control_selector.get_files()

        script_path = os.path.join(output_dir, "run_gcnv.sh")

        _sq = shlex.quote
        script = f"""#!/bin/bash
set -e

OUTPUT_DIR={_sq(output_dir)}
GATK={_sq(f"{TOOLS_DIR}/gatk-4.5.0.0/gatk")}
REF={_sq(REFERENCE_FASTA)}
INTERVALS={_sq(bed_file)}

echo "=== GATK gCNV Analysis ==="
cd "$OUTPUT_DIR"
mkdir -p counts pon

# Preprocess intervals
$GATK PreprocessIntervals -R "$REF" -L "$INTERVALS" --bin-length 0 --interval-merging-rule OVERLAPPING_ONLY -O "$OUTPUT_DIR/preprocessed.interval_list"

# Collect read counts
"""

        all_bams = control_bams + bam_files
        for bam in all_bams:
            sample = os.path.basename(bam).replace(".bam", "")
            script += f"""
SAMPLE_BAM={_sq(bam)}
SAMPLE_NAME={_sq(sample)}
$GATK CollectReadCounts -I "$SAMPLE_BAM" -L "$OUTPUT_DIR/preprocessed.interval_list" --interval-merging-rule OVERLAPPING_ONLY -O "$OUTPUT_DIR/counts/${{SAMPLE_NAME}}.counts.hdf5"
"""

        # コントロールサンプル名をシェル変数として定義（シェルインジェクション防止）
        for i, b in enumerate(control_bams):
            ctrl_name = os.path.basename(b).replace(".bam", "")
            script += f"""CTRL_{i}={_sq(ctrl_name)}
"""
        control_counts = " ".join([f'-I "$OUTPUT_DIR/counts/${{CTRL_{i}}}.counts.hdf5"' for i in range(len(control_bams))])

        script += f"""
# Create PoN
$GATK DetermineGermlineContigPloidy -L "$OUTPUT_DIR/preprocessed.interval_list" {control_counts} --contig-ploidy-priors {_sq(f"{REFS_DIR}/contig_ploidy_priors.tsv")} --output "$OUTPUT_DIR/pon" --output-prefix ploidy

$GATK GermlineCNVCaller --run-mode COHORT -L "$OUTPUT_DIR/preprocessed.interval_list" {control_counts} --contig-ploidy-calls "$OUTPUT_DIR/pon/ploidy-calls" --output "$OUTPUT_DIR/pon" --output-prefix cohort_cnv
"""

        for bam in bam_files:
            sample = os.path.basename(bam).replace(".bam", "")
            script += f"""
# Call CNVs for {sample}
CASE_SAMPLE={_sq(sample)}
$GATK DetermineGermlineContigPloidy -I "$OUTPUT_DIR/counts/${{CASE_SAMPLE}}.counts.hdf5" --model "$OUTPUT_DIR/pon/ploidy-model" --output "$OUTPUT_DIR/$CASE_SAMPLE" --output-prefix "${{CASE_SAMPLE}}_ploidy"

$GATK GermlineCNVCaller --run-mode CASE -I "$OUTPUT_DIR/counts/${{CASE_SAMPLE}}.counts.hdf5" --contig-ploidy-calls "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_ploidy-calls" --model "$OUTPUT_DIR/pon/cohort_cnv-model" --output "$OUTPUT_DIR/$CASE_SAMPLE" --output-prefix "${{CASE_SAMPLE}}_cnv"

$GATK PostprocessGermlineCNVCalls --model-shard-path "$OUTPUT_DIR/pon/cohort_cnv-model" --calls-shard-path "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_cnv-calls" --allosomal-contig chrX --allosomal-contig chrY --contig-ploidy-calls "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_ploidy-calls" --sample-index 0 --output-genotyped-intervals "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_intervals.vcf.gz" --output-genotyped-segments "$OUTPUT_DIR/$CASE_SAMPLE/${{CASE_SAMPLE}}_segments.vcf.gz" --sequence-dictionary "$REF.dict"
"""

        script += """
echo "gCNV analysis completed!"
"""

        with open(script_path, "w") as f:
            f.write(script)
        os.chmod(script_path, 0o755)

        return script_path


# ==============================================================================
#                          Main GUI
# ==============================================================================

class NGSToolsGUI(QMainWindow):
    """NGS Tools 統合GUI"""

    def __init__(self):
        super().__init__()
        self.worker = None
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        self.setWindowTitle("NGS Analysis Tools")
        self.setMinimumSize(1100, 900)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # タイトル
        title_layout = QHBoxLayout()
        title_label = QLabel("NGS Analysis Tools")
        title_label.setFont(QFont("Arial", 24, QFont.Bold))
        title_label.setStyleSheet("color: #2c3e50; padding: 10px;")
        title_layout.addWidget(title_label)

        title_layout.addStretch()

        # ヘルプボタン
        help_btn = QPushButton("?")
        help_btn.setFixedSize(30, 30)
        help_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                border-radius: 15px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
        """)
        help_btn.clicked.connect(self.show_help)
        title_layout.addWidget(help_btn)

        main_layout.addLayout(title_layout)

        # スプリッター（タブ + ログ）
        splitter = QSplitter(Qt.Vertical)

        # === メインタブ ===
        self.main_tabs = QTabWidget()
        self.main_tabs.setStyleSheet("""
            QTabWidget::pane {
                border: 2px solid #3498db;
                border-radius: 5px;
            }
            QTabBar::tab {
                background-color: #ecf0f1;
                padding: 12px 30px;
                margin-right: 3px;
                border-top-left-radius: 8px;
                border-top-right-radius: 8px;
                font-weight: bold;
                font-size: 14px;
            }
            QTabBar::tab:selected {
                background-color: #3498db;
                color: white;
            }
            QTabBar::tab:hover:!selected {
                background-color: #bdc3c7;
            }
        """)

        # NGS Pipelineタブ（既存のGUIを起動するボタン）
        ngs_tab = self._create_ngs_pipeline_tab()
        self.main_tabs.addTab(ngs_tab, "NGS Pipeline")

        # Family Analysisタブ
        self.family_tab = FamilyAnalysisTab(self.log)
        self.main_tabs.addTab(self.family_tab, "Family Analysis")

        # CNV Analysisタブ
        self.cnv_tab = CNVAnalysisTab(self.log)
        self.main_tabs.addTab(self.cnv_tab, "CNV Analysis")

        splitter.addWidget(self.main_tabs)

        # === ログエリア ===
        log_group = QGroupBox("Execution Log")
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
        self.log_text.setMaximumHeight(200)
        log_layout.addWidget(self.log_text)

        log_group.setLayout(log_layout)
        splitter.addWidget(log_group)

        splitter.setSizes([600, 200])
        main_layout.addWidget(splitter)

        # プログレスバー
        self.progress_bar = QProgressBar()
        self.progress_bar.setTextVisible(True)
        self.progress_bar.setValue(0)
        main_layout.addWidget(self.progress_bar)

        # 実行ボタン
        btn_layout = QHBoxLayout()

        self.run_btn = QPushButton("Run Analysis")
        self.run_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                font-size: 16px;
                padding: 15px 50px;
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

        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                font-size: 16px;
                padding: 15px 50px;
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

    def _create_ngs_pipeline_tab(self):
        """NGS Pipelineタブ（既存GUIへのリンク）"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        header = QLabel("NGS Pipeline - Variant Calling")
        header.setFont(QFont("Arial", 16, QFont.Bold))
        header.setStyleSheet("color: #1a8535; padding: 20px;")
        header.setAlignment(Qt.AlignCenter)
        layout.addWidget(header)

        desc = QLabel(
            "Trio / Singleton バリアントコールパイプライン\n\n"
            "- DeepVariant + GATK デュアルコーラー\n"
            "- VEP アノテーション\n"
            "- Slivar 遺伝解析\n"
            "- Exomiser 優先順位付け"
        )
        desc.setAlignment(Qt.AlignCenter)
        desc.setStyleSheet("color: #595959; font-size: 14px;")
        layout.addWidget(desc)

        layout.addStretch()

        # 起動ボタン
        launch_btn = QPushButton("Launch NGS Pipeline GUI")
        launch_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                font-size: 18px;
                padding: 20px 50px;
                border-radius: 10px;
            }
            QPushButton:hover {
                background-color: #157a2d;
            }
        """)
        launch_btn.clicked.connect(self._launch_ngs_gui)
        layout.addWidget(launch_btn, alignment=Qt.AlignCenter)

        layout.addStretch()

        return widget

    def _launch_ngs_gui(self):
        """既存のNGS Pipeline GUIを起動"""
        gui_path = os.path.join(os.path.dirname(__file__), "ngs_pipeline_gui.py")
        subprocess.Popen(["python3", gui_path])
        self.log("NGS Pipeline GUI を起動しました")

    def setup_style(self):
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
        """)

    def log(self, message):
        timestamp = datetime.now().strftime("%H:%M:%S")
        self.log_text.append(f"[{timestamp}] {message}")
        self.log_text.verticalScrollBar().setValue(
            self.log_text.verticalScrollBar().maximum()
        )

    def run_analysis(self):
        """選択されたタブの解析を実行"""
        current_tab = self.main_tabs.currentIndex()

        if current_tab == 0:
            # NGS Pipeline - 別GUIを起動
            self._launch_ngs_gui()
            return

        elif current_tab == 1:
            # Family Analysis
            errors = self.family_tab.validate()
            if errors:
                QMessageBox.warning(self, "入力エラー", "\n".join(errors))
                return
            script_path = self.family_tab.generate_script()
            task_name = "Family Analysis"

        elif current_tab == 2:
            # CNV Analysis
            tool = self.cnv_tab.get_current_tool()
            if tool == "cnvkit":
                errors = self.cnv_tab.validate_cnvkit()
                if errors:
                    QMessageBox.warning(self, "入力エラー", "\n".join(errors))
                    return
                script_path = self.cnv_tab.generate_cnvkit_script()
                task_name = "CNVkit"
            else:
                errors = self.cnv_tab.validate_gcnv()
                if errors:
                    QMessageBox.warning(self, "入力エラー", "\n".join(errors))
                    return
                script_path = self.cnv_tab.generate_gcnv_script()
                task_name = "GATK gCNV"

        self.log(f"Script: {script_path}")
        self._start_worker(["bash", script_path], task_name)

    def _start_worker(self, command, task_name):
        self.worker = AnalysisWorker(command, task_name)
        self.worker.output_signal.connect(self.log)
        self.worker.finished_signal.connect(self._on_finished)
        self.worker.progress_signal.connect(self.progress_bar.setValue)

        self._set_running_state(True)
        self.worker.start()

    def _on_finished(self, return_code, task_name):
        self._set_running_state(False)

        if return_code == 0:
            self.log(f"=== {task_name} 完了 ===")
            self.statusBar().showMessage(f"{task_name} completed")
            self.progress_bar.setValue(100)
            QMessageBox.information(self, "完了", f"{task_name}が正常に完了しました")
        else:
            self.log(f"=== {task_name} エラー (code: {return_code}) ===")
            self.statusBar().showMessage(f"{task_name} failed")
            QMessageBox.critical(self, "エラー", f"{task_name}でエラーが発生しました")

    def _set_running_state(self, running):
        self.run_btn.setEnabled(not running)
        self.stop_btn.setEnabled(running)
        if running:
            self.progress_bar.setValue(0)
            self.statusBar().showMessage("Running...")

    def stop_analysis(self):
        if self.worker:
            self.worker.stop()
            self.log("=== 解析を停止しました ===")
            self._set_running_state(False)
            self.statusBar().showMessage("Stopped")

    def show_help(self):
        help_text = """
<h2>NGS Analysis Tools</h2>

<h3>NGS Pipeline</h3>
<p>Trio/Singleton バリアントコールパイプライン</p>
<ul>
<li>DeepVariant + GATK デュアルコーラー</li>
<li>VEP アノテーション</li>
<li>遺伝解析 (Trio)</li>
</ul>

<h3>Family Analysis</h3>
<p>家族関係性の検証</p>
<ul>
<li>Somalier: 関係性解析</li>
<li>Mendelian Error: 遺伝パターン確認</li>
<li>Sex Verification: 性別判定</li>
</ul>

<h3>CNV Analysis</h3>
<p>コピー数変異検出</p>
<ul>
<li>CNVkit: WES/WGS両対応</li>
<li>GATK gCNV: 高精度検出</li>
</ul>
        """

        msg = QMessageBox(self)
        msg.setWindowTitle("Help")
        msg.setTextFormat(Qt.RichText)
        msg.setText(help_text)
        msg.exec_()


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')

    window = NGSToolsGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
