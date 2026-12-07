#!/usr/bin/env python3
"""
Excel Column Selector GUI
==========================
PyQt5 GUI for selecting VCF columns and generating filtered Excel files.

Features:
- Tier-based column display with Japanese/English descriptions
- Preset selections (Minimal/Standard/Comprehensive)
- Search/filter columns by name or description
- Save/load column selections
- AutoFilter-enabled Excel output

Usage:
    python column_selector_gui.py
    python column_selector_gui.py --vcf input_vep.vcf.gz
"""

import sys
import os
from pathlib import Path

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QCheckBox, QScrollArea, QMessageBox, QStatusBar, QProgressBar,
    QFrame, QSizePolicy
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QColor

# Add scripts directory for imports
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from vcf_to_excel_pysam import (
    parse_vcf_pysam, write_excel, order_columns, get_column_tier,
    create_column_descriptions, MINIMAL_COLUMNS, STANDARD_COLUMNS,
    SAMPLE_COLUMNS
)

# Tier metadata
TIER_NAMES = {
    1: '基本バリアント情報 (Basic)',
    2: '臨床的病原性情報 (Clinical)',
    3: 'サンプルジェノタイプ (Sample)',
    4: '病原性予測スコア (Prediction)',
    5: 'スプライシング予測 (Splicing)',
    6: '集団頻度 (Frequency)',
    7: '遺伝子制約 (Constraint)',
    8: '疾患・表現型 (Disease)',
    9: 'その他 (Other)',
}

TIER_COLORS = {
    1: '#4472C4',
    2: '#C00000',
    3: '#548235',
    4: '#ED7D31',
    5: '#BF9000',
    6: '#7030A0',
    7: '#00B0F0',
    8: '#C55A11',
    9: '#767171',
}


class VCFScanWorker(QThread):
    """Background thread for scanning VCF columns."""
    finished = pyqtSignal(list, list, list)  # columns, samples, records
    error = pyqtSignal(str)
    progress = pyqtSignal(str)

    def __init__(self, vcf_path):
        super().__init__()
        self.vcf_path = vcf_path

    def run(self):
        try:
            self.progress.emit("VCFを読み込み中...")
            records, samples = parse_vcf_pysam(self.vcf_path)
            self.progress.emit("カラムを解析中...")
            all_cols = set()
            for rec in records:
                all_cols.update(k for k in rec.keys() if not k.startswith('_'))
            ordered = order_columns(all_cols, samples)
            self.finished.emit(ordered, samples, records)
        except Exception as e:
            self.error.emit(str(e))


class ExcelGenerateWorker(QThread):
    """Background thread for generating Excel."""
    finished = pyqtSignal(str)
    error = pyqtSignal(str)
    progress = pyqtSignal(str)

    def __init__(self, records, samples, output_path, custom_columns):
        super().__init__()
        self.records = records
        self.samples = samples
        self.output_path = output_path
        self.custom_columns = custom_columns

    def run(self):
        try:
            self.progress.emit("Excelを生成中...")
            write_excel(
                self.records, self.samples, self.output_path,
                mode='comprehensive', custom_columns=self.custom_columns
            )
            self.finished.emit(self.output_path)
        except Exception as e:
            self.error.emit(str(e))


class ColumnSelectorGUI(QMainWindow):
    """PyQt5 GUI for selecting VCF columns and generating Excel."""

    def __init__(self, vcf_path=None):
        super().__init__()
        self.setWindowTitle("Excel Column Selector / Excelカラム選択")
        self.setMinimumSize(900, 700)

        self.columns = []
        self.samples = []
        self.records = []
        self.checkboxes = {}       # col_name -> QCheckBox
        self.tier_groups = {}      # tier_num -> {'group': QGroupBox, 'checkboxes': [...]}
        self.descriptions = create_column_descriptions()
        self.worker = None
        self.excel_worker = None

        self._setup_ui()
        self._apply_style()

        if vcf_path:
            self.vcf_input.setText(str(vcf_path))
            self._scan_vcf()

    def _setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        layout = QVBoxLayout(central)
        layout.setSpacing(8)

        # --- File selection ---
        file_group = QGroupBox("ファイル選択")
        file_layout = QVBoxLayout(file_group)

        row1 = QHBoxLayout()
        row1.addWidget(QLabel("VCF入力:"))
        self.vcf_input = QLineEdit()
        self.vcf_input.setPlaceholderText("VEPアノテーション済みVCFファイル (.vcf.gz)")
        row1.addWidget(self.vcf_input)
        btn_browse_vcf = QPushButton("参照")
        btn_browse_vcf.setFixedWidth(70)
        btn_browse_vcf.clicked.connect(self._browse_vcf)
        row1.addWidget(btn_browse_vcf)
        btn_scan = QPushButton("スキャン")
        btn_scan.setFixedWidth(80)
        btn_scan.setStyleSheet("background-color: #4472C4; color: white; font-weight: bold;")
        btn_scan.clicked.connect(self._scan_vcf)
        row1.addWidget(btn_scan)
        file_layout.addLayout(row1)

        row2 = QHBoxLayout()
        row2.addWidget(QLabel("出力先:"))
        self.output_input = QLineEdit()
        self.output_input.setPlaceholderText("出力Excelファイルパス (.xlsx)")
        row2.addWidget(self.output_input)
        btn_browse_out = QPushButton("参照")
        btn_browse_out.setFixedWidth(70)
        btn_browse_out.clicked.connect(self._browse_output)
        row2.addWidget(btn_browse_out)
        file_layout.addLayout(row2)

        layout.addWidget(file_group)

        # --- Search + counter ---
        search_row = QHBoxLayout()
        search_row.addWidget(QLabel("検索:"))
        self.search_input = QLineEdit()
        self.search_input.setPlaceholderText("カラム名または説明で検索...")
        self.search_input.textChanged.connect(self._filter_columns)
        search_row.addWidget(self.search_input)
        self.count_label = QLabel("選択: 0 / 0 カラム")
        self.count_label.setStyleSheet("font-weight: bold; font-size: 13px;")
        search_row.addWidget(self.count_label)
        layout.addLayout(search_row)

        # --- Preset buttons ---
        preset_row = QHBoxLayout()

        for name, label, color in [
            ('minimal', 'Minimal', '#E69F00'),
            ('standard', 'Standard', '#0072B2'),
            ('comprehensive', 'Comprehensive', '#009E73'),
        ]:
            btn = QPushButton(label)
            btn.setStyleSheet(f"background-color: {color}; color: white; font-weight: bold; padding: 5px 12px;")
            btn.clicked.connect(lambda checked, p=name: self._apply_preset(p))
            preset_row.addWidget(btn)

        preset_row.addWidget(self._separator())

        btn_all = QPushButton("全選択")
        btn_all.clicked.connect(lambda: self._set_all(True))
        preset_row.addWidget(btn_all)
        btn_none = QPushButton("全解除")
        btn_none.clicked.connect(lambda: self._set_all(False))
        preset_row.addWidget(btn_none)

        preset_row.addWidget(self._separator())

        btn_save = QPushButton("選択を保存")
        btn_save.clicked.connect(self._save_selection)
        preset_row.addWidget(btn_save)
        btn_load = QPushButton("選択を読込")
        btn_load.clicked.connect(self._load_selection)
        preset_row.addWidget(btn_load)

        preset_row.addStretch()
        layout.addLayout(preset_row)

        # --- Column list (scrollable) ---
        self.scroll_area = QScrollArea()
        self.scroll_area.setWidgetResizable(True)
        self.scroll_content = QWidget()
        self.scroll_layout = QVBoxLayout(self.scroll_content)
        self.scroll_layout.setSpacing(4)

        # Placeholder
        self.placeholder_label = QLabel("VCFファイルを指定して「スキャン」をクリックしてください")
        self.placeholder_label.setAlignment(Qt.AlignCenter)
        self.placeholder_label.setStyleSheet("color: #888; font-size: 14px; padding: 40px;")
        self.scroll_layout.addWidget(self.placeholder_label)
        self.scroll_layout.addStretch()

        self.scroll_area.setWidget(self.scroll_content)
        layout.addWidget(self.scroll_area, stretch=1)

        # --- Bottom buttons ---
        bottom_row = QHBoxLayout()
        bottom_row.addStretch()

        self.btn_generate = QPushButton("Excel生成")
        self.btn_generate.setFixedSize(140, 36)
        self.btn_generate.setStyleSheet(
            "background-color: #009E73; color: white; font-weight: bold; font-size: 14px;"
        )
        self.btn_generate.setEnabled(False)
        self.btn_generate.clicked.connect(self._generate_excel)
        bottom_row.addWidget(self.btn_generate)

        btn_close = QPushButton("閉じる")
        btn_close.setFixedSize(100, 36)
        btn_close.clicked.connect(self.close)
        bottom_row.addWidget(btn_close)

        layout.addLayout(bottom_row)

        # --- Status bar ---
        self.statusBar().showMessage("準備完了")
        self.progress_bar = QProgressBar()
        self.progress_bar.setMaximumWidth(200)
        self.progress_bar.setVisible(False)
        self.statusBar().addPermanentWidget(self.progress_bar)

    def _separator(self):
        sep = QFrame()
        sep.setFrameShape(QFrame.VLine)
        sep.setFrameShadow(QFrame.Sunken)
        return sep

    def _apply_style(self):
        self.setStyleSheet("""
            QMainWindow { background-color: #f5f5f5; }
            QGroupBox {
                font-weight: bold;
                border: 1px solid #ccc;
                border-radius: 4px;
                margin-top: 8px;
                padding-top: 16px;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 4px;
            }
            QLineEdit {
                padding: 4px 8px;
                border: 1px solid #ccc;
                border-radius: 3px;
            }
            QPushButton {
                padding: 4px 10px;
                border: 1px solid #aaa;
                border-radius: 3px;
                background-color: #e8e8e8;
            }
            QPushButton:hover { background-color: #d0d0d0; }
            QScrollArea { border: 1px solid #ccc; }
        """)

    # ─────────────────────────────────────────────────────
    # File browsing
    # ─────────────────────────────────────────────────────
    def _browse_vcf(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "VCFファイルを選択", "",
            "VCF Files (*.vcf.gz *.vcf);;All Files (*)"
        )
        if path:
            self.vcf_input.setText(path)

    def _browse_output(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "出力Excelファイル", "",
            "Excel Files (*.xlsx);;All Files (*)"
        )
        if path:
            self.output_input.setText(path)

    # ─────────────────────────────────────────────────────
    # VCF scanning
    # ─────────────────────────────────────────────────────
    def _scan_vcf(self):
        vcf_path = self.vcf_input.text().strip()
        if not vcf_path or not Path(vcf_path).exists():
            QMessageBox.warning(self, "エラー", "有効なVCFファイルを指定してください")
            return

        # Auto-set output path
        if not self.output_input.text().strip():
            stem = Path(vcf_path).stem.replace('.vcf', '')
            out_dir = str(Path(vcf_path).parent)
            self.output_input.setText(os.path.join(out_dir, f"{stem}_custom.xlsx"))

        self.progress_bar.setVisible(True)
        self.progress_bar.setRange(0, 0)
        self.statusBar().showMessage("VCFをスキャン中...")
        self.btn_generate.setEnabled(False)

        self.worker = VCFScanWorker(vcf_path)
        self.worker.finished.connect(self._on_scan_finished)
        self.worker.error.connect(self._on_scan_error)
        self.worker.progress.connect(lambda msg: self.statusBar().showMessage(msg))
        self.worker.start()

    def _on_scan_finished(self, columns, samples, records):
        self.columns = columns
        self.samples = samples
        self.records = records
        self.progress_bar.setVisible(False)
        self._build_column_list()
        self._apply_preset('standard')
        self.btn_generate.setEnabled(True)
        self.statusBar().showMessage(
            f"スキャン完了: {len(columns)} カラム, {len(records)} バリアント, {len(samples)} サンプル"
        )

    def _on_scan_error(self, error_msg):
        self.progress_bar.setVisible(False)
        self.statusBar().showMessage("スキャンエラー")
        QMessageBox.critical(self, "エラー", f"VCFスキャンに失敗しました:\n{error_msg}")

    # ─────────────────────────────────────────────────────
    # Build column checkbox list
    # ─────────────────────────────────────────────────────
    def _build_column_list(self):
        # Clear existing
        self.checkboxes.clear()
        self.tier_groups.clear()
        while self.scroll_layout.count():
            item = self.scroll_layout.takeAt(0)
            w = item.widget()
            if w:
                w.deleteLater()

        # Group columns by tier
        tier_cols = {}
        sample_cols = []
        # Build set of known sample column names
        sample_col_names = set()
        for sample in self.samples:
            for suffix in SAMPLE_COLUMNS:
                sample_col_names.add(f'{sample}_{suffix}')

        for col in self.columns:
            if col in sample_col_names:
                sample_cols.append(col)
                continue
            tier = get_column_tier(col)
            tier_cols.setdefault(tier, []).append(col)

        # Sample columns info (Tier 3)
        if sample_cols:
            sample_group = QGroupBox(f"Tier 3: {TIER_NAMES[3]} ({len(sample_cols)} - 自動)")
            sample_group.setStyleSheet(
                f"QGroupBox {{ border-left: 4px solid {TIER_COLORS[3]}; }}"
            )
            sg_layout = QVBoxLayout(sample_group)
            info = QLabel(f"GT / DP / GQ / AD / AB / VAF x {len(self.samples)} サンプル (常に含まれます)")
            info.setStyleSheet("color: #548235; font-style: italic; padding: 4px;")
            sg_layout.addWidget(info)
            self.scroll_layout.addWidget(sample_group)

        # Build tier groups
        for tier_num in sorted(tier_cols.keys()):
            cols = tier_cols[tier_num]
            tier_name = TIER_NAMES.get(tier_num, 'Other')
            color = TIER_COLORS.get(tier_num, '#767171')

            group = QGroupBox(f"Tier {tier_num}: {tier_name} ({len(cols)})")
            group.setStyleSheet(f"QGroupBox {{ border-left: 4px solid {color}; }}")
            group_layout = QVBoxLayout(group)
            group_layout.setSpacing(2)

            # Tier-level select/deselect buttons
            btn_row = QHBoxLayout()
            btn_sel = QPushButton("全選択")
            btn_sel.setFixedWidth(60)
            btn_sel.setStyleSheet(f"font-size: 11px; background-color: {color}; color: white;")
            btn_sel.clicked.connect(lambda checked, t=tier_num: self._set_tier(t, True))
            btn_row.addWidget(btn_sel)
            btn_desel = QPushButton("全解除")
            btn_desel.setFixedWidth(60)
            btn_desel.setStyleSheet("font-size: 11px;")
            btn_desel.clicked.connect(lambda checked, t=tier_num: self._set_tier(t, False))
            btn_row.addWidget(btn_desel)
            btn_row.addStretch()
            group_layout.addLayout(btn_row)

            cbs = []
            for col in cols:
                desc = self.descriptions.get(col, '')
                cb = QCheckBox(f"{col}    {desc}")
                cb.setProperty('col_name', col)
                cb.setProperty('description', desc)
                cb.stateChanged.connect(self._update_count)
                group_layout.addWidget(cb)
                self.checkboxes[col] = cb
                cbs.append(cb)

            self.tier_groups[tier_num] = {'group': group, 'checkboxes': cbs}
            self.scroll_layout.addWidget(group)

        self.scroll_layout.addStretch()

    # ─────────────────────────────────────────────────────
    # Presets
    # ─────────────────────────────────────────────────────
    def _apply_preset(self, preset):
        if preset == 'minimal':
            target = set(MINIMAL_COLUMNS)
        elif preset == 'standard':
            target = set(STANDARD_COLUMNS)
        else:  # comprehensive
            target = set(self.checkboxes.keys())

        for col, cb in self.checkboxes.items():
            cb.setChecked(col in target)
        self._update_count()

    def _set_all(self, checked):
        for cb in self.checkboxes.values():
            if not cb.isHidden():
                cb.setChecked(checked)
        self._update_count()

    def _set_tier(self, tier_num, checked):
        if tier_num in self.tier_groups:
            for cb in self.tier_groups[tier_num]['checkboxes']:
                if not cb.isHidden():
                    cb.setChecked(checked)
        self._update_count()

    # ─────────────────────────────────────────────────────
    # Search filter
    # ─────────────────────────────────────────────────────
    def _filter_columns(self, text):
        text = text.lower()
        for col, cb in self.checkboxes.items():
            desc = cb.property('description') or ''
            visible = not text or text in col.lower() or text in desc.lower()
            cb.setVisible(visible)

        # Hide empty tier groups
        for tier_num, info in self.tier_groups.items():
            any_visible = any(not cb.isHidden() for cb in info['checkboxes'])
            info['group'].setVisible(any_visible)

    # ─────────────────────────────────────────────────────
    # Count
    # ─────────────────────────────────────────────────────
    def _update_count(self):
        checked = sum(1 for cb in self.checkboxes.values() if cb.isChecked())
        total = len(self.checkboxes)
        # Add sample columns count
        sample_count = len(self.samples) * len(SAMPLE_COLUMNS)
        self.count_label.setText(f"選択: {checked + sample_count} / {total + sample_count} カラム")

    # ─────────────────────────────────────────────────────
    # Save / Load
    # ─────────────────────────────────────────────────────
    def _save_selection(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "カラム選択を保存", "",
            "Text Files (*.txt);;All Files (*)"
        )
        if not path:
            return

        selected = [col for col, cb in self.checkboxes.items() if cb.isChecked()]
        sample_col_names = set()
        for sample in self.samples:
            for suffix in SAMPLE_COLUMNS:
                sample_col_names.add(f'{sample}_{suffix}')
        with open(path, 'w') as f:
            f.write("# Excel Column Selection\n")
            f.write(f"# {len(selected)} columns selected\n\n")
            current_tier = None
            for col in self.columns:
                if col in sample_col_names:
                    continue
                tier = get_column_tier(col)
                if tier != current_tier:
                    tier_name = TIER_NAMES.get(tier, 'Other')
                    f.write(f"\n# === Tier {tier}: {tier_name} ===\n")
                    current_tier = tier
                if col in self.checkboxes:
                    if self.checkboxes[col].isChecked():
                        f.write(f"{col}\n")
                    else:
                        f.write(f"# {col}\n")
        self.statusBar().showMessage(f"選択を保存しました: {path}")

    def _load_selection(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "カラム選択を読み込み", "",
            "Text Files (*.txt);;All Files (*)"
        )
        if not path:
            return

        loaded_cols = set()
        with open(path) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    col = line.split('#')[0].strip().split()[0]
                    if col:
                        loaded_cols.add(col)

        for col, cb in self.checkboxes.items():
            cb.setChecked(col in loaded_cols)

        self._update_count()
        self.statusBar().showMessage(f"選択を読み込みました: {len(loaded_cols)} カラム from {path}")

    # ─────────────────────────────────────────────────────
    # Excel generation
    # ─────────────────────────────────────────────────────
    def _generate_excel(self):
        output_path = self.output_input.text().strip()
        if not output_path:
            QMessageBox.warning(self, "エラー", "出力ファイルパスを指定してください")
            return

        if not self.records:
            QMessageBox.warning(self, "エラー", "VCFをスキャンしてください")
            return

        selected = [col for col, cb in self.checkboxes.items() if cb.isChecked()]
        if not selected:
            QMessageBox.warning(self, "エラー", "少なくとも1つのカラムを選択してください")
            return

        self.btn_generate.setEnabled(False)
        self.progress_bar.setVisible(True)
        self.progress_bar.setRange(0, 0)
        self.statusBar().showMessage("Excelを生成中...")

        self.excel_worker = ExcelGenerateWorker(
            self.records, self.samples, output_path, selected
        )
        self.excel_worker.finished.connect(self._on_excel_finished)
        self.excel_worker.error.connect(self._on_excel_error)
        self.excel_worker.progress.connect(lambda msg: self.statusBar().showMessage(msg))
        self.excel_worker.start()

    def _on_excel_finished(self, output_path):
        self.progress_bar.setVisible(False)
        self.btn_generate.setEnabled(True)
        self.statusBar().showMessage(f"Excel生成完了: {output_path}")
        QMessageBox.information(
            self, "完了",
            f"Excelファイルを生成しました:\n{output_path}\n\n"
            f"選択カラム: {sum(1 for cb in self.checkboxes.values() if cb.isChecked())} カラム\n"
            f"バリアント数: {len(self.records)}"
        )

    def _on_excel_error(self, error_msg):
        self.progress_bar.setVisible(False)
        self.btn_generate.setEnabled(True)
        self.statusBar().showMessage("Excel生成エラー")
        QMessageBox.critical(self, "エラー", f"Excel生成に失敗しました:\n{error_msg}")


def main():
    import argparse
    parser = argparse.ArgumentParser(description='Excel Column Selector GUI')
    parser.add_argument('--vcf', help='Initial VCF file to load')
    args = parser.parse_args()

    app = QApplication(sys.argv)
    app.setFont(QFont('Noto Sans CJK JP', 10))
    window = ColumnSelectorGUI(vcf_path=args.vcf)
    window.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
