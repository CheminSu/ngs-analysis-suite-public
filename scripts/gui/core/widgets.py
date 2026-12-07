#!/usr/bin/env python3
"""
NGS GUI 共通ウィジェット
========================
全GUIアプリケーションで共有されるウィジェット
"""

import os
import re
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar,
    QListWidget, QListWidgetItem, QAbstractItemView,
    QRadioButton, QButtonGroup, QFrame, QSpinBox,
    QMessageBox, QDialog, QDialogButtonBox, QScrollArea
)
from PyQt5.QtCore import Qt, pyqtSignal
from PyQt5.QtGui import QFont

from .utils import extract_sample_id_from_fastq, auto_detect_r2


class BAMFileSelector(QGroupBox):
    """BAMファイル選択ウィジェット（複数選択対応）"""
    files_changed = pyqtSignal()

    def __init__(self, title="BAM Files", start_dir=None, parent=None):
        super().__init__(title, parent)
        self.start_dir = start_dir or os.path.expanduser("~/NGS")
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ファイルリスト
        self.file_list = QListWidget()
        self.file_list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.file_list.setMinimumHeight(80)
        layout.addWidget(self.file_list)

        # ボタン
        btn_layout = QHBoxLayout()

        self.add_btn = QPushButton("+ Add BAM")
        self.add_btn.clicked.connect(self.add_files)
        self.add_btn.setStyleSheet("background-color: #1a8535; color: white; QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }")
        self.add_btn.setAccessibleName("BAMファイルを追加")
        btn_layout.addWidget(self.add_btn)

        self.add_dir_btn = QPushButton("+ Add Dir")
        self.add_dir_btn.clicked.connect(self.add_directory)
        self.add_dir_btn.setStyleSheet("background-color: #3498db; color: white; QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }")
        self.add_dir_btn.setAccessibleName("ディレクトリからBAMファイルを追加")
        btn_layout.addWidget(self.add_dir_btn)

        self.remove_btn = QPushButton("- Remove")
        self.remove_btn.clicked.connect(self.remove_selected)
        self.remove_btn.setStyleSheet("background-color: #e74c3c; color: white; QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }")
        self.remove_btn.setAccessibleName("選択したBAMファイルを削除")
        btn_layout.addWidget(self.remove_btn)

        self.clear_btn = QPushButton("Clear")
        self.clear_btn.clicked.connect(self.clear_all)
        self.clear_btn.setAccessibleName("全てのBAMファイルをクリア")
        btn_layout.addWidget(self.clear_btn)

        layout.addLayout(btn_layout)

        # ファイル数表示
        self.count_label = QLabel("0 files selected")
        self.count_label.setStyleSheet("color: #595959;")
        layout.addWidget(self.count_label)

    def add_files(self):
        """BAMファイルを追加"""
        files, _ = QFileDialog.getOpenFileNames(
            self, "Select BAM Files", self.start_dir,
            "BAM files (*.bam);;All files (*)"
        )
        for f in files:
            if f and not self._file_exists(f):
                self.file_list.addItem(f)
        self._update_count()
        self.files_changed.emit()

    def add_directory(self):
        """ディレクトリ内のBAMファイルを追加"""
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Directory containing BAM files", self.start_dir
        )
        if dir_path:
            for f in Path(dir_path).glob("*.bam"):
                if not self._file_exists(str(f)):
                    self.file_list.addItem(str(f))
            self._update_count()
            self.files_changed.emit()

    def remove_selected(self):
        """選択されたファイルを削除"""
        for item in self.file_list.selectedItems():
            self.file_list.takeItem(self.file_list.row(item))
        self._update_count()
        self.files_changed.emit()

    def clear_all(self):
        """全てのファイルをクリア"""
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
        self.count_label.setText(f"{count} file{'s' if count != 1 else ''} selected")

    def get_files(self):
        """選択されたファイルのリストを取得"""
        return [self.file_list.item(i).text() for i in range(self.file_list.count())]

    def set_files(self, files):
        """ファイルリストを設定"""
        self.file_list.clear()
        for f in files:
            self.file_list.addItem(f)
        self._update_count()


class SampleInputWidget(QGroupBox):
    """サンプル入力用のウィジェット（FASTQ/BAM/VCF対応）"""
    sample_changed = pyqtSignal()

    def __init__(self, title, sample_type, start_dir=None, parent=None):
        super().__init__(title, parent)
        self.sample_type = sample_type
        self.input_mode = "fastq"
        self.start_dir = start_dir or os.path.expanduser("~/NGS")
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

        self.vcf_radio = QRadioButton("VCF")
        self.vcf_radio.toggled.connect(self._on_mode_changed)
        self.mode_group.addButton(self.vcf_radio)
        mode_layout.addWidget(self.vcf_radio)

        mode_layout.addStretch()
        layout.addLayout(mode_layout)

        # サンプルID
        id_layout = QHBoxLayout()
        id_layout.addWidget(QLabel("Sample ID:"))
        self.id_edit = QLineEdit()
        self.id_edit.setPlaceholderText(f"{self.sample_type} ID (auto-fill)")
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

        # VCFモード
        self.vcf_widget = QWidget()
        vcf_layout = QGridLayout(self.vcf_widget)
        vcf_layout.setContentsMargins(0, 0, 0, 0)

        vcf_layout.addWidget(QLabel("VCF:"), 0, 0)
        self.vcf_edit = QLineEdit()
        self.vcf_edit.setPlaceholderText("VCF file (.vcf / .vcf.gz)")
        self.vcf_edit.textChanged.connect(lambda: self.sample_changed.emit())
        vcf_layout.addWidget(self.vcf_edit, 0, 1)
        self.vcf_btn = QPushButton("...")
        self.vcf_btn.setFixedWidth(30)
        self.vcf_btn.setAccessibleName("VCFファイルを参照")
        self.vcf_btn.clicked.connect(self._browse_vcf)
        vcf_layout.addWidget(self.vcf_btn, 0, 2)

        vcf_layout.addWidget(QLabel("BAM:"), 1, 0)
        self.vcf_bam_edit = QLineEdit()
        self.vcf_bam_edit.setPlaceholderText("BAM file (optional: SV/CNV/Repeat解析に使用)")
        self.vcf_bam_edit.textChanged.connect(lambda: self.sample_changed.emit())
        vcf_layout.addWidget(self.vcf_bam_edit, 1, 1)
        self.vcf_bam_btn = QPushButton("...")
        self.vcf_bam_btn.setFixedWidth(30)
        self.vcf_bam_btn.setAccessibleName("VCFモード用BAMファイルを参照")
        self.vcf_bam_btn.clicked.connect(self._browse_vcf_bam)
        vcf_layout.addWidget(self.vcf_bam_btn, 1, 2)

        layout.addWidget(self.vcf_widget)
        self.vcf_widget.hide()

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
            self.vcf_widget.hide()
        elif self.bam_radio.isChecked():
            self.input_mode = "bam"
            self.fastq_widget.hide()
            self.bam_widget.show()
            self.vcf_widget.hide()
        else:
            self.input_mode = "vcf"
            self.fastq_widget.hide()
            self.bam_widget.hide()
            self.vcf_widget.show()
        self.sample_changed.emit()

    def _browse_fastq(self, line_edit, is_r1=False):
        start_dir = self.start_dir
        if self.r1_edit.text():
            start_dir = os.path.dirname(self.r1_edit.text())

        file_path, _ = QFileDialog.getOpenFileName(
            self, f"Select FASTQ for {self.sample_type}", start_dir,
            "FASTQ files (*.fastq.gz *.fq.gz);;All files (*)"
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
                    r2_path = auto_detect_r2(file_path)
                    if r2_path:
                        self.r2_edit.setText(r2_path)
            self.sample_changed.emit()

    def _browse_bam(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self, f"Select BAM for {self.sample_type}",
            self.start_dir, "BAM files (*.bam);;All files (*)"
        )
        if file_path:
            self.bam_edit.setText(file_path)
            if not self.id_edit.text():
                sample_id = os.path.basename(file_path).replace(".bam", "")
                self.id_edit.setText(sample_id)
            self.sample_changed.emit()

    def _browse_vcf(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self, f"Select VCF for {self.sample_type}",
            self.start_dir, "VCF files (*.vcf *.vcf.gz);;All files (*)"
        )
        if file_path:
            self.vcf_edit.setText(file_path)
            if not self.id_edit.text():
                sample_id = os.path.basename(file_path)
                sample_id = re.sub(r'\.(vcf|vcf\.gz)$', '', sample_id)
                self.id_edit.setText(sample_id)
            self.sample_changed.emit()

    def _browse_vcf_bam(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self, f"Select BAM for {self.sample_type} (VCF mode)",
            self.start_dir, "BAM files (*.bam);;All files (*)"
        )
        if file_path:
            self.vcf_bam_edit.setText(file_path)
            self.sample_changed.emit()

    def get_data(self):
        """入力データを取得"""
        sex_map = {"Unknown": 0, "Male": 1, "Female": 2}
        data = {
            'id': self.id_edit.text().strip(),
            'mode': self.input_mode,
            'r1': self.r1_edit.text().strip() if self.input_mode == "fastq" else "",
            'r2': self.r2_edit.text().strip() if self.input_mode == "fastq" else "",
            'bam': self.bam_edit.text().strip() if self.input_mode == "bam" else "",
            'sex': sex_map.get(self.sex_combo.currentText(), 0),
            'vcf': "",
            'vcf_bam': "",
        }
        if self.input_mode == "vcf":
            data['vcf'] = self.vcf_edit.text().strip()
            data['vcf_bam'] = self.vcf_bam_edit.text().strip()
            # VCFモードのBAMをBAI付きで返す
            if data['vcf_bam']:
                bai = data['vcf_bam'] + ".bai"
                if not os.path.exists(bai):
                    bai = data['vcf_bam'].replace(".bam", ".bai")
                data['vcf_bai'] = bai if os.path.exists(bai) else ""
            else:
                data['vcf_bai'] = ""
        return data

    def is_valid(self):
        """入力が有効かチェック"""
        data = self.get_data()
        if not data['id']:
            return False
        if data['mode'] == 'fastq':
            return bool(data['r1'] and data['r2'])
        if data['mode'] == 'vcf':
            return bool(data['vcf'])
        return bool(data['bam'])

    def clear(self):
        """入力をクリア"""
        self.id_edit.clear()
        self.r1_edit.clear()
        self.r2_edit.clear()
        self.bam_edit.clear()
        self.vcf_edit.clear()
        self.vcf_bam_edit.clear()
        self.sex_combo.setCurrentIndex(0)

    def set_sex(self, sex_str: str):
        """性別を設定"""
        index = self.sex_combo.findText(sex_str)
        if index >= 0:
            self.sex_combo.setCurrentIndex(index)


class LogWidget(QGroupBox):
    """ログ表示ウィジェット"""

    def __init__(self, title="Execution Log", parent=None):
        super().__init__(title, parent)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # ログテキスト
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
        layout.addWidget(self.log_text)

        # ボタン
        btn_layout = QHBoxLayout()
        btn_layout.addStretch()

        self.save_btn = QPushButton("Save Log")
        self.save_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                font-weight: bold;
                padding: 6px 16px;
                border-radius: 4px;
            }
            QPushButton:hover { background-color: #2980b9; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.save_btn.setAccessibleName("ログをファイルに保存")
        self.save_btn.clicked.connect(self.save_log)
        btn_layout.addWidget(self.save_btn)

        self.clear_btn = QPushButton("Clear")
        self.clear_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                padding: 6px 16px;
                border-radius: 4px;
            }
            QPushButton:hover { background-color: #c0392b; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.clear_btn.setAccessibleName("ログをクリア")
        self.clear_btn.clicked.connect(self.clear_log)
        btn_layout.addWidget(self.clear_btn)

        layout.addLayout(btn_layout)

    def log(self, message: str):
        """ログにメッセージを追加"""
        timestamp = datetime.now().strftime("%H:%M:%S")
        self.log_text.append(f"[{timestamp}] {message}")
        # 自動スクロール
        scrollbar = self.log_text.verticalScrollBar()
        scrollbar.setValue(scrollbar.maximum())

    def clear_log(self):
        """ログをクリア"""
        self.log_text.clear()

    def save_log(self):
        """ログをファイルに保存"""
        default_name = f"ngs_log_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
        file_path, _ = QFileDialog.getSaveFileName(
            self, "Save Log",
            os.path.join(os.path.expanduser("~/NGS"), default_name),
            "Text files (*.txt);;All files (*)"
        )
        if file_path:
            try:
                with open(file_path, 'w', encoding='utf-8') as f:
                    f.write(self.log_text.toPlainText())
                self.log(f"Log saved to: {file_path}")
            except Exception as e:
                self.log(f"Error saving log: {e}")

    def get_text(self) -> str:
        """ログテキストを取得"""
        return self.log_text.toPlainText()


class ProgressWidget(QWidget):
    """進捗表示ウィジェット"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        # ステータスラベル
        self.status_label = QLabel("Ready")
        self.status_label.setStyleSheet("color: #595959;")
        layout.addWidget(self.status_label)

        # プログレスバー
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        self.progress_bar.setTextVisible(True)
        layout.addWidget(self.progress_bar)

    def set_status(self, status: str):
        """ステータスを設定"""
        self.status_label.setText(status)

    def set_progress(self, value: int):
        """進捗を設定"""
        clamped = min(100, max(0, value))
        self.progress_bar.setValue(clamped)
        self.progress_bar.setAccessibleName(f"進行状況: {clamped}%")

    def reset(self):
        """リセット"""
        self.status_label.setText("Ready")
        self.progress_bar.setValue(0)

    def set_running(self, running: bool):
        """実行中状態を設定"""
        if running:
            self.progress_bar.setValue(0)
            self.status_label.setText("Running...")
        else:
            self.status_label.setText("Completed" if self.progress_bar.value() >= 100 else "Stopped")


class OutputDirWidget(QWidget):
    """出力ディレクトリ選択ウィジェット"""
    dir_changed = pyqtSignal(str)

    def __init__(self, label="Output Directory:", start_dir=None, parent=None):
        super().__init__(parent)
        self.start_dir = start_dir or os.path.expanduser("~/NGS/results")
        self.label_text = label
        self.setup_ui()

    def setup_ui(self):
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        layout.addWidget(QLabel(self.label_text))

        self.dir_edit = QLineEdit()
        self.dir_edit.setPlaceholderText("Select output directory")
        self.dir_edit.textChanged.connect(lambda t: self.dir_changed.emit(t))
        layout.addWidget(self.dir_edit)

        lbl = layout.itemAt(0).widget()
        if isinstance(lbl, QLabel):
            lbl.setBuddy(self.dir_edit)

        self.browse_btn = QPushButton("Browse...")
        self.browse_btn.setFixedWidth(100)
        self.browse_btn.setAccessibleName("出力ディレクトリを参照")
        self.browse_btn.clicked.connect(self._browse)
        layout.addWidget(self.browse_btn)

    def _browse(self):
        dir_path = QFileDialog.getExistingDirectory(
            self, "Select Output Directory", self.start_dir
        )
        if dir_path:
            self.dir_edit.setText(dir_path)

    def get_path(self) -> str:
        return self.dir_edit.text().strip()

    def set_path(self, path: str):
        self.dir_edit.setText(path)


class ThreadsWidget(QWidget):
    """スレッド数選択ウィジェット"""

    def __init__(self, label="Threads:", default=None, max_val=None, parent=None):
        super().__init__(parent)
        self.label_text = label
        self.default = default or min(8, os.cpu_count() or 4)
        self.max_val = max_val or (os.cpu_count() or 8)
        self.setup_ui()

    def setup_ui(self):
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        layout.addWidget(QLabel(self.label_text))

        self.spin = QSpinBox()
        self.spin.setRange(1, self.max_val)
        self.spin.setValue(self.default)
        layout.addWidget(self.spin)

        layout.addStretch()

    def value(self) -> int:
        return self.spin.value()

    def set_value(self, val: int):
        self.spin.setValue(val)


def show_clinical_disclaimer(parent=None) -> bool:
    """臨床利用免責事項ダイアログを表示する。

    Returns
    -------
    bool
        ユーザーが同意した場合 True、拒否した場合 False
    """
    dialog = QDialog(parent)
    dialog.setWindowTitle("Research Use Only / 研究目的専用")
    dialog.setMinimumSize(600, 400)

    layout = QVBoxLayout(dialog)

    header = QLabel("Research Use Only / 研究目的専用")
    header.setFont(QFont("Arial", 16, QFont.Bold))
    header.setAlignment(Qt.AlignCenter)
    header.setStyleSheet("color: #c0392b; padding: 10px;")
    layout.addWidget(header)

    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    content = QLabel()
    content.setWordWrap(True)
    content.setTextFormat(Qt.RichText)
    content.setText("""
    <p><b>本ソフトウェアは研究目的専用（Research Use Only）です。</b></p>
    <p>臨床診断目的での使用を意図していません。</p>
    <hr>
    <ul>
    <li>いかなる規制当局（FDA、PMDA、CE-IVD）からも臨床診断ツールとしての承認を受けていません。</li>
    <li>結果を臨床判断の唯一の根拠として使用しないでください。</li>
    <li>すべてのバリアントコール・アノテーション・優先順位スコアは、
        臨床遺伝専門医等の専門家による解釈が必要です。</li>
    <li>偽陽性・偽陰性が発生する可能性があります。</li>
    <li>GPU加速ツールは異なるハードウェアで±1バリアントの差異が生じる場合があります。</li>
    <li>VUS（意義不明バリアント）は臨床判断に使用しないでください。</li>
    </ul>
    <p>詳細は <code>docs/CLINICAL_DISCLAIMER.md</code> を参照してください。</p>
    """)
    content.setStyleSheet("padding: 15px; font-size: 13px;")
    scroll.setWidget(content)
    layout.addWidget(scroll)

    buttons = QDialogButtonBox(
        QDialogButtonBox.Ok | QDialogButtonBox.Cancel
    )
    buttons.button(QDialogButtonBox.Ok).setText("同意する / I Agree")
    buttons.button(QDialogButtonBox.Cancel).setText("同意しない / Decline")
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    layout.addWidget(buttons)

    return dialog.exec_() == QDialog.Accepted


class HPOSearchDialog(QDialog):
    """HPO日本語検索ダイアログ

    独立ウィンドウで開くのでIME（fcitx/ibus）が確実に動作する。
    日本語で表現型を検索し、選択したHP:IDをカンマ区切りで返す。
    """

    def __init__(self, current_ids="", parent=None):
        super().__init__(parent)
        self.setWindowTitle("HPO用語検索 (日本語対応)")
        self.setMinimumSize(700, 500)
        self._lookup = None
        self._selected = []  # [(hpo_id, name_ja, name_en), ...]
        self._setup_ui()
        # 既存のHP:IDを読み込み
        if current_ids:
            self._load_existing(current_ids)

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setSpacing(8)

        # -- Search input --
        search_layout = QHBoxLayout()
        search_label = QLabel("検索:")
        search_label.setStyleSheet("font-size: 16px; font-weight: bold;")
        search_layout.addWidget(search_label)

        self._search_edit = QLineEdit()
        self._search_edit.setPlaceholderText(
            "日本語で入力してください  例: 知的障害, てんかん, 小頭症, seizure"
        )
        self._search_edit.setStyleSheet("font-size: 18px; padding: 6px;")
        self._search_edit.returnPressed.connect(self._do_search)
        search_layout.addWidget(self._search_edit)

        search_btn = QPushButton("検索")
        search_btn.setStyleSheet(
            "QPushButton { background-color: #3498db; color: white; "
            "font-size: 16px; font-weight: bold; padding: 6px 16px; "
            "border-radius: 4px; }"
            "QPushButton:hover { background-color: #2980b9; }"
        )
        search_btn.clicked.connect(self._do_search)
        search_layout.addWidget(search_btn)
        layout.addLayout(search_layout)

        # -- Results list --
        results_label = QLabel("候補 (クリックで追加):")
        results_label.setStyleSheet("font-size: 14px; color: #555;")
        layout.addWidget(results_label)

        self._results_list = QListWidget()
        self._results_list.setStyleSheet(
            "QListWidget { font-size: 18px; border: 2px solid #3498db; }"
            "QListWidget::item { padding: 8px; }"
            "QListWidget::item:hover { background-color: #ebf5fb; }"
        )
        self._results_list.itemClicked.connect(self._on_result_clicked)
        layout.addWidget(self._results_list)

        # -- Selected terms --
        selected_label = QLabel("選択済み (クリックで削除):")
        selected_label.setStyleSheet("font-size: 14px; color: #555;")
        layout.addWidget(selected_label)

        self._selected_list = QListWidget()
        self._selected_list.setStyleSheet(
            "QListWidget { font-size: 16px; border: 2px solid #27ae60; "
            "background-color: #f0fff0; }"
            "QListWidget::item { padding: 6px; }"
            "QListWidget::item:hover { background-color: #fadbd8; }"
        )
        self._selected_list.setMaximumHeight(150)
        self._selected_list.itemClicked.connect(self._on_selected_clicked)
        layout.addWidget(self._selected_list)

        # -- OK / Cancel --
        btn_layout = QHBoxLayout()
        btn_layout.addStretch()

        clear_btn = QPushButton("全クリア")
        clear_btn.setStyleSheet(
            "QPushButton { background-color: #e74c3c; color: white; "
            "font-size: 14px; padding: 6px 16px; border-radius: 4px; }"
            "QPushButton:hover { background-color: #c0392b; }"
        )
        clear_btn.clicked.connect(self._clear_all)
        btn_layout.addWidget(clear_btn)

        cancel_btn = QPushButton("キャンセル")
        cancel_btn.setStyleSheet(
            "QPushButton { font-size: 14px; padding: 6px 16px; border-radius: 4px; }"
        )
        cancel_btn.clicked.connect(self.reject)
        btn_layout.addWidget(cancel_btn)

        ok_btn = QPushButton("OK - 確定")
        ok_btn.setStyleSheet(
            "QPushButton { background-color: #27ae60; color: white; "
            "font-size: 16px; font-weight: bold; padding: 8px 24px; "
            "border-radius: 4px; }"
            "QPushButton:hover { background-color: #1e8449; }"
        )
        ok_btn.clicked.connect(self.accept)
        btn_layout.addWidget(ok_btn)
        layout.addLayout(btn_layout)

    def _get_lookup(self):
        if self._lookup is None:
            from .hpo_lookup import HPOJapaneseLookup
            self._lookup = HPOJapaneseLookup()
            self._lookup.load()
        return self._lookup

    def _load_existing(self, ids_str):
        lookup = self._get_lookup()
        for raw_id in ids_str.split(","):
            hpo_id = raw_id.strip()
            if not hpo_id:
                continue
            term = lookup.get_term(hpo_id)
            if term:
                self._selected.append((term.hpo_id, term.name_ja, term.name_en))
            else:
                self._selected.append((hpo_id, "", ""))
        self._refresh_selected()

    def _do_search(self):
        text = self._search_edit.text().strip()
        if not text:
            return

        lookup = self._get_lookup()
        results = lookup.search(text, max_results=15)

        self._results_list.clear()
        for term, score in results:
            ja = term.name_ja or ""
            display = f"{term.hpo_id}   {ja}   ({term.name_en})"
            item = QListWidgetItem(display)
            item.setData(Qt.UserRole, (term.hpo_id, term.name_ja, term.name_en))
            # Mark already-selected items
            if any(s[0] == term.hpo_id for s in self._selected):
                item.setForeground(Qt.gray)
                display = f"{term.hpo_id}   {ja}   ({term.name_en})  [選択済]"
                item.setText(display)
            self._results_list.addItem(item)

    def _on_result_clicked(self, item):
        data = item.data(Qt.UserRole)
        hpo_id, name_ja, name_en = data
        if any(s[0] == hpo_id for s in self._selected):
            return  # already selected
        self._selected.append((hpo_id, name_ja, name_en))
        self._refresh_selected()
        # Update gray state in results
        item.setForeground(Qt.gray)
        ja = name_ja or ""
        item.setText(f"{hpo_id}   {ja}   ({name_en})  [選択済]")

    def _on_selected_clicked(self, item):
        hpo_id = item.data(Qt.UserRole)
        self._selected = [s for s in self._selected if s[0] != hpo_id]
        self._refresh_selected()
        # Re-run search to update gray state
        self._do_search()

    def _refresh_selected(self):
        self._selected_list.clear()
        for hpo_id, name_ja, name_en in self._selected:
            label = name_ja if name_ja else name_en
            display = f"{hpo_id}   {label}   ({name_en})"
            item = QListWidgetItem(display)
            item.setData(Qt.UserRole, hpo_id)
            self._selected_list.addItem(item)

    def _clear_all(self):
        self._selected.clear()
        self._refresh_selected()
        self._do_search()

    def get_hpo_ids_str(self):
        """Return comma-separated HP:IDs."""
        return ",".join(s[0] for s in self._selected)


def open_hpo_search_dialog(line_edit, parent=None):
    """HPO検索ダイアログを開き、結果をQLineEditに書き戻す。

    Args:
        line_edit: 結果を書き戻すQLineEdit (既存のself.hpo_edit)
        parent: 親ウィジェット
    """
    current = line_edit.text().strip()
    dlg = HPOSearchDialog(current_ids=current, parent=parent)
    if dlg.exec_() == QDialog.Accepted:
        line_edit.setText(dlg.get_hpo_ids_str())
