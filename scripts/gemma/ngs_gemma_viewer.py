#!/usr/bin/env python3
"""
NGS Gemma Viewer - Singleton V2 結果ビューア + ローカルLLM統合
全機能: 翻訳ポップアップ / 臨床サマリ / ACMG分類支援 / 鑑別診断 / チャット / レポート生成
"""

import csv
import json
import os
import sys
import threading
from pathlib import Path

from PyQt5.QtCore import Qt, pyqtSignal, QObject, QPoint, QTimer
from PyQt5.QtGui import QIcon, QFont, QColor, QCursor
from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QTabWidget, QWidget, QVBoxLayout, QHBoxLayout,
    QTableWidget, QTableWidgetItem, QTextEdit, QLineEdit, QPushButton,
    QLabel, QComboBox, QFileDialog, QSplitter, QGroupBox, QGridLayout,
    QMessageBox, QToolTip, QHeaderView, QProgressBar, QCheckBox,
    QDialog, QDialogButtonBox, QFormLayout, QPlainTextEdit, QStatusBar,
    QMenu, QAction, QFrame,
)

# Add parent to path for imports
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gemma_engine import GemmaEngine, MODEL_FAST, MODEL_QUALITY
import clinical_prompts as P

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ICON_PATH = os.path.join(SCRIPT_DIR, "icon.png")

# Style
DARK_STYLE = """
QMainWindow, QWidget { background: #0e0e1e; color: #e8e8ff; }
QTabWidget::pane { border: 1px solid #2a2a50; background: #0e0e1e; }
QTabBar::tab { background: #16163a; color: #9898c0; padding: 10px 20px;
    font-size: 14px; border: 1px solid #2a2a50; border-bottom: none; border-radius: 6px 6px 0 0; }
QTabBar::tab:selected { background: #1e1e48; color: #ffffff; font-weight: bold; }
QTabBar::tab:hover { background: #222250; }
QTableWidget { background: #0c0c1e; color: #e0e0ff; gridline-color: #1e1e40;
    font-size: 14px; selection-background-color: #3050a0; alternate-background-color: #101028; }
QTableWidget::item:hover { background: #1c1c44; }
QHeaderView::section { background: #14143a; color: #a0a0d0; padding: 8px;
    border: 1px solid #2a2a50; font-weight: bold; font-size: 13px; }
QTextEdit, QPlainTextEdit { background: #0a0a18; color: #e0e0ff; border: 1px solid #2a2a50;
    border-radius: 8px; padding: 10px; font-size: 15px; font-family: 'Noto Sans CJK JP', monospace; }
QLineEdit { background: #12123a; color: #e0e0ff; border: 1px solid #2a2a50;
    border-radius: 8px; padding: 10px; font-size: 15px; }
QLineEdit:focus { border-color: #5080e0; }
QPushButton { background: #2a2a60; color: #e0e0ff; border: 1px solid #3a3a70;
    border-radius: 8px; padding: 10px 20px; font-size: 14px; font-weight: bold; }
QPushButton:hover { background: #3a3a80; border-color: #5080e0; }
QPushButton:pressed { background: #5070c0; }
QPushButton:disabled { background: #1a1a3a; color: #505070; }
QPushButton#accent { background: #4060c0; border-color: #5080e0; }
QPushButton#accent:hover { background: #5070d0; }
QPushButton#stop { background: transparent; border-color: #e05060; color: #e05060; }
QComboBox { background: #12123a; color: #e0e0ff; border: 1px solid #2a2a50;
    border-radius: 8px; padding: 8px; font-size: 14px; }
QGroupBox { border: 1px solid #2a2a50; border-radius: 10px; margin-top: 10px;
    padding-top: 20px; font-weight: bold; color: #8888c0; }
QGroupBox::title { subcontrol-origin: margin; left: 16px; padding: 0 8px; }
QLabel { color: #c0c0e0; }
QLabel#heading { font-size: 18px; font-weight: bold; color: #a0b0ff; }
QProgressBar { border: 1px solid #2a2a50; border-radius: 6px; background: #0a0a18; text-align: center; }
QProgressBar::chunk { background: #4060c0; border-radius: 5px; }
QSplitter::handle { background: #2a2a50; }
QStatusBar { background: #0a0a14; color: #7878a0; font-size: 12px; }
QToolTip { background: #1a1a40; color: #e0e0ff; border: 1px solid #4060c0;
    padding: 8px; font-size: 14px; border-radius: 6px; }
QCheckBox { color: #c0c0e0; font-size: 14px; }
QCheckBox::indicator { width: 18px; height: 18px; }
"""


class WorkerSignals(QObject):
    token = pyqtSignal(str)
    finished = pyqtSignal(str)
    error = pyqtSignal(str)


# =====================================================================
# Tab 1: Results Table Viewer with Translation Tooltips
# =====================================================================
class ResultsTableTab(QWidget):
    # Signal: action_name, row_data_dict を他タブに送る
    action_requested = pyqtSignal(str, dict)

    def __init__(self, engine: GemmaEngine):
        super().__init__()
        self.engine = engine
        self._tooltip_timer = QTimer()
        self._tooltip_timer.setSingleShot(True)
        self._tooltip_timer.timeout.connect(self._show_tooltip)
        self._hover_item = None
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)

        # Toolbar
        toolbar = QHBoxLayout()
        self.btn_open = QPushButton("ファイルを開く (TSV/CSV/Excel)")
        self.btn_open.setObjectName("accent")
        self.btn_open.clicked.connect(self._open_file)
        self.lbl_file = QLabel("ファイル未選択")
        self.lbl_file.setObjectName("heading")
        self.chk_auto_translate = QCheckBox("ホバー自動翻訳 (12B)")
        self.chk_auto_translate.setChecked(True)
        toolbar.addWidget(self.btn_open)
        toolbar.addWidget(self.lbl_file, 1)
        toolbar.addWidget(self.chk_auto_translate)
        layout.addLayout(toolbar)

        # Splitter: table + detail
        splitter = QSplitter(Qt.Vertical)

        self.table = QTableWidget()
        self.table.setAlternatingRowColors(True)
        self.table.setMouseTracking(True)
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.cellEntered.connect(self._on_cell_hover)
        self.table.cellClicked.connect(self._on_cell_click)
        self.table.setContextMenuPolicy(Qt.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._show_context_menu)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.table.horizontalHeader().setStretchLastSection(True)
        splitter.addWidget(self.table)

        # Quick action bar (selected row info + action buttons)
        action_frame = QFrame()
        action_frame.setStyleSheet(
            "QFrame { background: #12123a; border: 1px solid #2a2a50; "
            "border-radius: 10px; padding: 6px; }"
        )
        action_layout = QHBoxLayout(action_frame)
        action_layout.setContentsMargins(12, 6, 12, 6)

        self.lbl_selected = QLabel("行を選択してください")
        self.lbl_selected.setStyleSheet("color: #9898c0; font-size: 14px;")
        action_layout.addWidget(self.lbl_selected, 1)

        for text, action_name, color in [
            ("臨床サマリ", "variant_summary", "#4060c0"),
            ("ACMG分類", "acmg", "#4080a0"),
            ("チャットで質問", "chat", "#408060"),
            ("レポートに追加", "report", "#806040"),
        ]:
            btn = QPushButton(text)
            btn.setStyleSheet(
                f"QPushButton {{ background: {color}; color: #fff; border-radius: 6px; "
                f"padding: 6px 14px; font-size: 13px; font-weight: bold; }}"
                f"QPushButton:hover {{ background: {color}dd; }}"
            )
            btn.clicked.connect(lambda _, a=action_name: self._quick_action(a))
            action_layout.addWidget(btn)

        splitter.addWidget(action_frame)

        self.detail = QTextEdit()
        self.detail.setReadOnly(True)
        self.detail.setPlaceholderText("セルをクリックすると翻訳・解説が表示されます")
        splitter.addWidget(self.detail)
        splitter.setSizes([450, 50, 180])

        layout.addWidget(splitter)

    def _open_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "結果ファイルを開く", str(Path.home()),
            "Data Files (*.tsv *.csv *.txt *.xlsx);;All (*)"
        )
        if not path:
            return
        self.lbl_file.setText(os.path.basename(path))
        self._load_file(path)

    def _load_file(self, path: str):
        self.table.clear()
        ext = os.path.splitext(path)[1].lower()
        rows = []
        headers = []

        if ext == ".xlsx":
            try:
                import openpyxl
                wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
                ws = wb.active
                for i, row in enumerate(ws.iter_rows(values_only=True)):
                    str_row = [str(c) if c is not None else "" for c in row]
                    if i == 0:
                        headers = str_row
                    else:
                        rows.append(str_row)
                wb.close()
            except ImportError:
                try:
                    import pandas as pd
                    df = pd.read_excel(path, engine="openpyxl")
                    headers = list(df.columns)
                    rows = df.astype(str).fillna("").values.tolist()
                except Exception as e:
                    QMessageBox.warning(self, "Error", f"Excel読み込みエラー: {e}")
                    return
        else:
            sep = "\t" if ext in (".tsv", ".txt") else ","
            try:
                with open(path, "r", encoding="utf-8", errors="replace") as f:
                    reader = csv.reader(f, delimiter=sep)
                    for i, row in enumerate(reader):
                        if i == 0:
                            headers = row
                        elif i > 5000:
                            break
                        else:
                            rows.append(row)
            except Exception as e:
                QMessageBox.warning(self, "Error", f"ファイル読み込みエラー: {e}")
                return

        if not headers:
            return

        ncols = len(headers)
        self.table.setColumnCount(ncols)
        self.table.setRowCount(len(rows))
        self.table.setHorizontalHeaderLabels(headers)

        for r, row in enumerate(rows):
            for c in range(min(len(row), ncols)):
                item = QTableWidgetItem(row[c])
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                self.table.setItem(r, c, item)

        self.table.resizeColumnsToContents()
        self.detail.setText(f"読み込み完了: {len(rows)} 行 x {ncols} 列")

    def _on_cell_hover(self, row, col):
        if not self.chk_auto_translate.isChecked():
            return
        item = self.table.item(row, col)
        if not item or not item.text().strip():
            return
        self._hover_item = item
        self._tooltip_timer.start(600)

    def _show_tooltip(self):
        item = self._hover_item
        if not item:
            return
        text = item.text().strip()
        if not text or len(text) < 3:
            return
        # Only translate if looks like English
        if all(ord(c) < 256 for c in text[:20]):
            try:
                translated = self.engine.translate(text)
                col_name = self.table.horizontalHeaderItem(item.column())
                header = col_name.text() if col_name else ""
                tip = f"<b>{header}</b><br>{translated}"
                QToolTip.showText(QCursor.pos(), tip, self.table)
            except Exception:
                pass

    def _on_cell_click(self, row, col):
        self._update_selected_label()
        item = self.table.item(row, col)
        if not item:
            return
        text = item.text().strip()
        if not text:
            return
        col_name = self.table.horizontalHeaderItem(col)
        header = col_name.text() if col_name else f"Column {col}"
        # 短いテキストや数値はそのまま表示 (API呼ばない)
        if len(text) <= 5 or text.replace(".", "").replace("-", "").isdigit():
            self.detail.setHtml(
                f"<b>{header}</b>: {text}"
            )
            return
        self.detail.setHtml(
            f"<b>{header}</b>: {text}<br><br>"
            f"<i style='color:#7878a0;'>右クリック → 「翻訳」「解説」で詳細を表示</i>"
        )

    def _show_context_menu(self, pos: QPoint):
        """右クリックメニュー。"""
        item = self.table.itemAt(pos)
        if not item:
            return
        self.table.setCurrentCell(item.row(), item.column())
        data = self.get_selected_row_data()
        if not data:
            return

        gene = self._find_field(data, ["Gene", "gene", "SYMBOL", "GENE_SYMBOL", "Gene_Symbol"])
        label = gene if gene else f"Row {item.row() + 1}"

        menu = QMenu(self)
        menu.setStyleSheet(
            "QMenu { background: #1a1a40; color: #e0e0ff; border: 1px solid #3a3a70; "
            "font-size: 14px; padding: 4px; }"
            "QMenu::item { padding: 8px 24px; }"
            "QMenu::item:selected { background: #3050a0; }"
        )
        menu.addAction(f"[{label}] 臨床サマリを生成",
                       lambda: self.action_requested.emit("variant_summary", data))
        menu.addAction(f"[{label}] ACMG分類を評価",
                       lambda: self.action_requested.emit("acmg", data))
        menu.addAction(f"[{label}] チャットで質問",
                       lambda: self.action_requested.emit("chat", data))
        menu.addAction(f"[{label}] レポートに追加",
                       lambda: self.action_requested.emit("report", data))
        menu.addSeparator()
        cell_text = item.text()
        if cell_text:
            menu.addAction("このセルを翻訳",
                           lambda: self._translate_cell(item))
            menu.addAction("この用語を解説",
                           lambda: self._explain_cell(item))
        menu.exec_(self.table.viewport().mapToGlobal(pos))

    def _translate_cell(self, item):
        text = item.text()
        self.detail.setText(f"翻訳中: {text[:80]}...")
        def _run():
            try:
                result = self.engine.translate(text)
                self.detail.setText(f"== 原文 ==\n{text}\n\n== 日本語訳 ==\n{result}")
            except Exception as e:
                self.detail.setText(f"エラー: {e}")
        threading.Thread(target=_run, daemon=True).start()

    def _explain_cell(self, item):
        text = item.text()
        col_h = self.table.horizontalHeaderItem(item.column())
        header = col_h.text() if col_h else ""
        self.detail.setText(f"解説中: {text[:80]}...")
        def _run():
            try:
                result = self.engine.explain_term(text, context=header)
                self.detail.setText(f"== 用語: {text} ({header}) ==\n\n{result}")
            except Exception as e:
                self.detail.setText(f"エラー: {e}")
        threading.Thread(target=_run, daemon=True).start()

    def _quick_action(self, action_name: str):
        data = self.get_selected_row_data()
        if not data:
            QMessageBox.information(self, "Info", "テーブルで行を選択してください")
            return
        self.action_requested.emit(action_name, data)

    @staticmethod
    def _find_field(data: dict, candidates: list[str]) -> str:
        for c in candidates:
            if c in data and data[c]:
                return data[c]
        return ""

    def _update_selected_label(self):
        data = self.get_selected_row_data()
        if not data:
            self.lbl_selected.setText("行を選択してください")
            return
        gene = self._find_field(data, ["Gene", "gene", "SYMBOL", "GENE_SYMBOL", "Gene_Symbol"])
        var = self._find_field(data, ["HGVSc", "hgvsc", "Variant", "variant"])
        csq = self._find_field(data, ["Consequence", "consequence"])
        parts = []
        if gene:
            parts.append(f"<b style='color:#7cacf7;'>{gene}</b>")
        if var:
            parts.append(var[:40])
        if csq:
            parts.append(f"<span style='color:#80e8a0;'>{csq}</span>")
        self.lbl_selected.setText(" | ".join(parts) if parts else f"Row {self.table.currentRow() + 1}")

    def get_selected_row_data(self) -> dict:
        """Get the currently selected row as a dict."""
        row = self.table.currentRow()
        if row < 0:
            return {}
        data = {}
        for c in range(self.table.columnCount()):
            header = self.table.horizontalHeaderItem(c)
            key = header.text() if header else f"col{c}"
            item = self.table.item(row, c)
            data[key] = item.text() if item else ""
        return data


# =====================================================================
# Tab 2: Variant Analysis (Clinical Summary + CNV Interpretation)
# =====================================================================
class VariantAnalysisTab(QWidget):
    def __init__(self, engine: GemmaEngine, results_tab: ResultsTableTab):
        super().__init__()
        self.engine = engine
        self.results_tab = results_tab
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        lbl = QLabel("バリアント臨床解析 (Gemma 27B)")
        lbl.setObjectName("heading")
        layout.addWidget(lbl)

        # Input form
        form_group = QGroupBox("バリアント情報")
        form = QGridLayout(form_group)

        fields = [
            ("gene", "遺伝子:"), ("variant", "バリアント (HGVS):"),
            ("genotype", "遺伝型:"), ("consequence", "Consequence:"),
            ("clinvar", "ClinVar:"), ("gnomad_af", "gnomAD AF:"),
            ("revel", "REVEL:"), ("spliceai", "SpliceAI:"),
            ("cadd", "CADD:"), ("exomiser_score", "Exomiser Score:"),
            ("pheno_score", "Pheno Score:"), ("hpo_terms", "HPO用語:"),
        ]
        self.fields = {}
        for i, (key, label) in enumerate(fields):
            form.addWidget(QLabel(label), i // 2, (i % 2) * 2)
            le = QLineEdit()
            le.setPlaceholderText(key)
            form.addWidget(le, i // 2, (i % 2) * 2 + 1)
            self.fields[key] = le

        layout.addWidget(form_group)

        # Buttons
        btn_row = QHBoxLayout()
        btn_import = QPushButton("テーブルから取り込み")
        btn_import.clicked.connect(self._import_from_table)
        btn_row.addWidget(btn_import)

        self.combo_analysis = QComboBox()
        self.combo_analysis.addItems([
            "バリアント臨床サマリ",
            "CNV 解釈",
            "マルチツール不一致分析",
        ])
        btn_row.addWidget(self.combo_analysis)

        btn_run = QPushButton("Gemma 27B で解析")
        btn_run.setObjectName("accent")
        btn_run.clicked.connect(self._run_analysis)
        btn_row.addWidget(btn_run)

        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setObjectName("stop")
        self.btn_stop.clicked.connect(self.engine.cancel)
        self.btn_stop.setEnabled(False)
        btn_row.addWidget(self.btn_stop)
        layout.addLayout(btn_row)

        # Output
        self.output = QTextEdit()
        self.output.setReadOnly(True)
        self.output.setPlaceholderText("解析結果がここに表示されます (ストリーミング)")
        layout.addWidget(self.output)

    _FIELD_MAPPING = {
        "gene": ["Gene", "gene", "Gene_Symbol", "SYMBOL", "gene_symbol", "GENE_SYMBOL"],
        "variant": ["HGVSc", "hgvsc", "Variant", "variant", "HGVS"],
        "consequence": ["Consequence", "consequence", "IMPACT", "effect"],
        "clinvar": ["ClinVar", "clinvar", "CLNSIG", "ClinVar_CLNSIG"],
        "gnomad_af": ["gnomAD_AF", "AF", "gnomad_af", "allele_frequency"],
        "revel": ["REVEL", "revel", "REVEL_score"],
        "cadd": ["CADD", "CADD_PHRED", "cadd_phred"],
        "spliceai": ["SpliceAI", "spliceai", "SpliceAI_max"],
        "genotype": ["GT", "Genotype", "genotype"],
        "exomiser_score": ["Combined_Score", "Exomiser_Score", "combined_score",
                           "EXOMISER_GENE_COMBINED_SCORE"],
        "pheno_score": ["Pheno_Score", "pheno_score", "phenotype_score",
                        "EXOMISER_GENE_PHENO_SCORE"],
    }

    def _import_data(self, data: dict):
        """外部からデータを注入 (dispatch_action 経由)。"""
        for field_key, candidates in self._FIELD_MAPPING.items():
            for cand in candidates:
                if cand in data and data[cand]:
                    self.fields[field_key].setText(data[cand])
                    break

    def _import_from_table(self):
        data = self.results_tab.get_selected_row_data()
        if not data:
            QMessageBox.information(self, "Info", "テーブルタブで行を選択してください")
            return
        self._import_data(data)

    def _run_analysis(self):
        vals = {k: le.text() for k, le in self.fields.items()}
        analysis_type = self.combo_analysis.currentIndex()

        if analysis_type == 0:
            prompt = P.VARIANT_CLINICAL_SUMMARY.format(**vals)
        elif analysis_type == 1:
            prompt = P.CNV_INTERPRETATION.format(
                region=vals.get("variant", ""), cnv_type="", size="",
                genes=vals.get("gene", ""), priority="",
                hi_max="", ts_max="", pli_max="",
                omim="", annotsv_class="", callers=""
            )
        else:
            prompt = P.DISCORDANCE_EXPLANATION.format(
                variant=vals.get("variant", ""),
                detected_by="", not_detected_by="",
                coverage="", vaf="", mapq="", strand_bias=""
            )

        self.output.clear()
        self.btn_stop.setEnabled(True)

        def _stream():
            try:
                self.engine.generate_stream(
                    prompt, model=MODEL_QUALITY,
                    system=P.SYSTEM_CLINICAL,
                    temperature=0.3, max_tokens=4096,
                    callback=lambda t: self.output.insertPlainText(t),
                )
            except Exception as e:
                self.output.append(f"\n\nエラー: {e}")
            self.btn_stop.setEnabled(False)

        threading.Thread(target=_stream, daemon=True).start()


# =====================================================================
# Tab 3: Clinical Chat (Interactive Q&A with results context)
# =====================================================================
class ClinicalChatTab(QWidget):
    def __init__(self, engine: GemmaEngine, results_tab: ResultsTableTab):
        super().__init__()
        self.engine = engine
        self.results_tab = results_tab
        self.messages: list[dict] = []
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        lbl = QLabel("臨床チャット — 結果データに基づくQ&A")
        lbl.setObjectName("heading")
        layout.addWidget(lbl)

        # Model selector
        model_row = QHBoxLayout()
        model_row.addWidget(QLabel("Model:"))
        self.model_combo = QComboBox()
        self.model_combo.addItems(["gemma3:12b (高速)", "gemma3:27b (高品質)"])
        model_row.addWidget(self.model_combo)
        self.chk_include_data = QCheckBox("テーブルデータをコンテキストに含める")
        self.chk_include_data.setChecked(True)
        model_row.addWidget(self.chk_include_data)
        btn_clear = QPushButton("会話クリア")
        btn_clear.clicked.connect(self._clear)
        model_row.addWidget(btn_clear)
        model_row.addStretch()
        layout.addLayout(model_row)

        # Chat display
        self.chat_display = QTextEdit()
        self.chat_display.setReadOnly(True)
        self.chat_display.setPlaceholderText(
            "質問例:\n"
            "  「この患者で最も注目すべき知見は？」\n"
            "  「常染色体劣性パターンのバリアントは？」\n"
            "  「ClinVar conflictingの中で再評価すべきものは？」\n"
            "  「Exomiser Top5の遺伝子について解説して」"
        )
        layout.addWidget(self.chat_display)

        # Input
        input_row = QHBoxLayout()
        self.input_box = QLineEdit()
        self.input_box.setPlaceholderText("質問を入力... (Enter で送信)")
        self.input_box.returnPressed.connect(self._send)
        input_row.addWidget(self.input_box)
        btn_send = QPushButton("送信")
        btn_send.setObjectName("accent")
        btn_send.clicked.connect(self._send)
        input_row.addWidget(btn_send)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setObjectName("stop")
        self.btn_stop.clicked.connect(self.engine.cancel)
        self.btn_stop.setEnabled(False)
        input_row.addWidget(self.btn_stop)
        layout.addLayout(input_row)

    def _get_data_context(self) -> str:
        """Build context from first 30 rows of loaded table."""
        table = self.results_tab.table
        if table.rowCount() == 0:
            return "(データ未ロード)"
        headers = []
        for c in range(table.columnCount()):
            h = table.horizontalHeaderItem(c)
            headers.append(h.text() if h else f"col{c}")
        lines = ["\t".join(headers)]
        for r in range(min(30, table.rowCount())):
            row = []
            for c in range(table.columnCount()):
                item = table.item(r, c)
                row.append(item.text() if item else "")
            lines.append("\t".join(row))
        return "\n".join(lines)

    def _send(self):
        text = self.input_box.text().strip()
        if not text:
            return
        self.input_box.clear()
        self.chat_display.append(f"\n<b style='color:#7cacf7;'>You:</b> {text}\n")

        model = MODEL_FAST if self.model_combo.currentIndex() == 0 else MODEL_QUALITY
        system = P.SYSTEM_CLINICAL
        if self.chk_include_data.isChecked() and self.results_tab.table.rowCount() > 0:
            system = P.INTERACTIVE_CONTEXT.format(
                results_summary=f"{self.results_tab.table.rowCount()} rows loaded",
                data_context=self._get_data_context(),
            )

        self.messages.append({"role": "user", "content": text})
        self.chat_display.append("<b style='color:#80e8a0;'>Gemma:</b> ")
        self.btn_stop.setEnabled(True)

        def _stream():
            full = []
            try:
                self.engine.chat_stream(
                    self.messages, model=model, system=system,
                    temperature=0.4, max_tokens=4096,
                    callback=lambda t: (full.append(t), self.chat_display.insertPlainText(t)),
                )
            except Exception as e:
                self.chat_display.append(f"\n\nエラー: {e}")
            self.messages.append({"role": "assistant", "content": "".join(full)})
            self.chat_display.append("\n")
            self.btn_stop.setEnabled(False)

        threading.Thread(target=_stream, daemon=True).start()

    def _clear(self):
        self.messages.clear()
        self.chat_display.clear()


# =====================================================================
# Tab 4: ACMG Classification Assistant
# =====================================================================
class ACMGTab(QWidget):
    def __init__(self, engine: GemmaEngine, results_tab: ResultsTableTab):
        super().__init__()
        self.engine = engine
        self.results_tab = results_tab
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        lbl = QLabel("ACMG/AMP バリアント分類支援 (27B)")
        lbl.setObjectName("heading")
        layout.addWidget(lbl)

        # Input form
        form_group = QGroupBox("バリアント情報")
        form = QGridLayout(form_group)
        acmg_fields = [
            ("gene", "遺伝子:"), ("hgvs", "HGVS:"),
            ("protein_change", "タンパク質変化:"), ("consequence", "Consequence:"),
            ("gnomad_af", "gnomAD AF:"), ("clinvar", "ClinVar:"),
            ("revel", "REVEL:"), ("cadd", "CADD:"),
            ("spliceai", "SpliceAI:"), ("conservation", "保存性 (phyloP/GERP):"),
            ("domain", "機能ドメイン:"), ("hotspot", "変異ホットスポット:"),
            ("inheritance", "遺伝形式:"), ("phenotype", "患者表現型:"),
        ]
        self.acmg_fields = {}
        for i, (key, label) in enumerate(acmg_fields):
            form.addWidget(QLabel(label), i // 2, (i % 2) * 2)
            le = QLineEdit()
            form.addWidget(le, i // 2, (i % 2) * 2 + 1)
            self.acmg_fields[key] = le
        layout.addWidget(form_group)

        # Buttons
        btn_row = QHBoxLayout()
        btn_import = QPushButton("テーブルから取り込み")
        btn_import.clicked.connect(self._import_from_table)
        btn_row.addWidget(btn_import)
        btn_run = QPushButton("ACMG分類を評価 (27B)")
        btn_run.setObjectName("accent")
        btn_run.clicked.connect(self._run)
        btn_row.addWidget(btn_run)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setObjectName("stop")
        self.btn_stop.clicked.connect(self.engine.cancel)
        self.btn_stop.setEnabled(False)
        btn_row.addWidget(self.btn_stop)
        layout.addLayout(btn_row)

        # Output
        self.output = QTextEdit()
        self.output.setReadOnly(True)
        self.output.setPlaceholderText("ACMG基準の評価結果がここに表示されます")
        layout.addWidget(self.output)

    _FIELD_MAPPING = {
        "gene": ["Gene", "gene", "SYMBOL", "GENE_SYMBOL"],
        "hgvs": ["HGVSc", "hgvsc", "Variant"],
        "protein_change": ["HGVSp", "protein_change", "Amino_acids"],
        "consequence": ["Consequence", "consequence"],
        "gnomad_af": ["gnomAD_AF", "AF"],
        "clinvar": ["ClinVar", "CLNSIG"],
        "revel": ["REVEL", "revel"],
        "cadd": ["CADD", "CADD_PHRED"],
        "spliceai": ["SpliceAI", "spliceai"],
        "inheritance": ["MOI", "Inheritance", "inheritance"],
        "phenotype": ["HPO", "phenotype"],
    }

    def _import_data(self, data: dict):
        """外部からデータを注入。"""
        for field_key, candidates in self._FIELD_MAPPING.items():
            for cand in candidates:
                if cand in data and data[cand]:
                    self.acmg_fields[field_key].setText(data[cand])
                    break

    def _import_from_table(self):
        data = self.results_tab.get_selected_row_data()
        if not data:
            QMessageBox.information(self, "Info", "テーブルタブで行を選択してください")
            return
        self._import_data(data)

    def _run(self):
        vals = {k: le.text() or "N/A" for k, le in self.acmg_fields.items()}
        prompt = P.ACMG_CLASSIFICATION.format(**vals)
        self.output.clear()
        self.btn_stop.setEnabled(True)

        def _stream():
            try:
                self.engine.generate_stream(
                    prompt, model=MODEL_QUALITY,
                    system=P.SYSTEM_ACMG,
                    temperature=0.2, max_tokens=4096,
                    callback=lambda t: self.output.insertPlainText(t),
                )
            except Exception as e:
                self.output.append(f"\n\nエラー: {e}")
            self.btn_stop.setEnabled(False)

        threading.Thread(target=_stream, daemon=True).start()


# =====================================================================
# Tab 5: Phenotype-Genotype Check & Differential Diagnosis
# =====================================================================
class DiagnosisTab(QWidget):
    def __init__(self, engine: GemmaEngine, results_tab: ResultsTableTab):
        super().__init__()
        self.engine = engine
        self.results_tab = results_tab
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        lbl = QLabel("表現型-遺伝型チェック & 鑑別診断 (27B)")
        lbl.setObjectName("heading")
        layout.addWidget(lbl)

        # Patient info
        info_group = QGroupBox("患者情報")
        info_layout = QGridLayout(info_group)
        info_layout.addWidget(QLabel("性別:"), 0, 0)
        self.sex = QComboBox()
        self.sex.addItems(["male", "female", "unknown"])
        info_layout.addWidget(self.sex, 0, 1)
        info_layout.addWidget(QLabel("HPO用語 (カンマ区切り):"), 1, 0)
        self.hpo_input = QLineEdit()
        self.hpo_input.setPlaceholderText("HP:0001250, HP:0001263, ...")
        info_layout.addWidget(self.hpo_input, 1, 1)
        info_layout.addWidget(QLabel("平均カバレッジ:"), 2, 0)
        self.coverage_input = QLineEdit()
        self.coverage_input.setPlaceholderText("45.2")
        info_layout.addWidget(self.coverage_input, 2, 1)
        layout.addWidget(info_group)

        # Analysis type
        btn_row = QHBoxLayout()
        self.combo_type = QComboBox()
        self.combo_type.addItems([
            "表現型-遺伝型 整合性チェック",
            "鑑別診断",
            "カンファレンス サマリ生成",
        ])
        btn_row.addWidget(self.combo_type)
        btn_run = QPushButton("Gemma 27B で解析")
        btn_run.setObjectName("accent")
        btn_run.clicked.connect(self._run)
        btn_row.addWidget(btn_run)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setObjectName("stop")
        self.btn_stop.clicked.connect(self.engine.cancel)
        self.btn_stop.setEnabled(False)
        btn_row.addWidget(self.btn_stop)
        layout.addLayout(btn_row)

        # Output
        self.output = QTextEdit()
        self.output.setReadOnly(True)
        self.output.setPlaceholderText("テーブルタブにExomiser結果などをロードしてから実行してください")
        layout.addWidget(self.output)

    def _get_table_summary(self) -> str:
        """Extract first 20 rows as context."""
        table = self.results_tab.table
        if table.rowCount() == 0:
            return "(データ未ロード)"
        headers = []
        for c in range(table.columnCount()):
            h = table.horizontalHeaderItem(c)
            headers.append(h.text() if h else f"col{c}")
        lines = ["\t".join(headers)]
        for r in range(min(20, table.rowCount())):
            row = []
            for c in range(table.columnCount()):
                item = table.item(r, c)
                row.append(item.text() if item else "")
            lines.append("\t".join(row))
        return "\n".join(lines)

    def _run(self):
        hpo = self.hpo_input.text() or "N/A"
        sex = self.sex.currentText()
        cov = self.coverage_input.text() or "N/A"
        table_data = self._get_table_summary()
        analysis_type = self.combo_type.currentIndex()

        if analysis_type == 0:
            prompt = P.PHENOTYPE_GENOTYPE_CHECK.format(
                hpo_terms=hpo, variants_table=table_data
            )
        elif analysis_type == 1:
            prompt = P.DIFFERENTIAL_DIAGNOSIS.format(
                sex=sex, hpo_terms=hpo,
                genetic_findings=table_data,
                mean_coverage=cov, roi_coverage="N/A"
            )
        else:
            prompt = P.CONFERENCE_SUMMARY.format(
                sample_id="(テーブルから)", sex=sex, hpo_terms=hpo,
                mean_coverage=cov, key_findings=table_data
            )

        self.output.clear()
        self.btn_stop.setEnabled(True)

        def _stream():
            try:
                self.engine.generate_stream(
                    prompt, model=MODEL_QUALITY,
                    system=P.SYSTEM_CLINICAL,
                    temperature=0.3, max_tokens=6144,
                    callback=lambda t: self.output.insertPlainText(t),
                )
            except Exception as e:
                self.output.append(f"\n\nエラー: {e}")
            self.btn_stop.setEnabled(False)

        threading.Thread(target=_stream, daemon=True).start()


# =====================================================================
# Tab 6: Report Generator
# =====================================================================
class ReportTab(QWidget):
    def __init__(self, engine: GemmaEngine, results_tab: ResultsTableTab):
        super().__init__()
        self.engine = engine
        self.results_tab = results_tab
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        lbl = QLabel("レポート生成 / 翻訳 (27B)")
        lbl.setObjectName("heading")
        layout.addWidget(lbl)

        splitter = QSplitter(Qt.Horizontal)

        # Left: input
        left = QWidget()
        left_layout = QVBoxLayout(left)
        left_layout.addWidget(QLabel("入力テキスト (英語レポート/結果テーブル):"))
        self.input_text = QPlainTextEdit()
        self.input_text.setPlaceholderText(
            "英語のレポートセクションを貼り付けるか、\n"
            "テーブルからインポートしてください"
        )
        left_layout.addWidget(self.input_text)

        btn_row = QHBoxLayout()
        btn_import = QPushButton("テーブルデータをインポート")
        btn_import.clicked.connect(self._import_table)
        btn_row.addWidget(btn_import)
        btn_file = QPushButton("ファイルから読み込み")
        btn_file.clicked.connect(self._load_file)
        btn_row.addWidget(btn_file)
        left_layout.addLayout(btn_row)

        self.combo_action = QComboBox()
        self.combo_action.addItems([
            "日本語翻訳 (臨床レポート)",
            "臨床サマリ生成",
            "カンファレンス資料生成",
            "経時変化レポート",
        ])
        left_layout.addWidget(self.combo_action)

        gen_row = QHBoxLayout()
        btn_gen = QPushButton("生成")
        btn_gen.setObjectName("accent")
        btn_gen.clicked.connect(self._generate)
        gen_row.addWidget(btn_gen)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setObjectName("stop")
        self.btn_stop.clicked.connect(self.engine.cancel)
        self.btn_stop.setEnabled(False)
        gen_row.addWidget(self.btn_stop)
        btn_save = QPushButton("結果を保存")
        btn_save.clicked.connect(self._save)
        gen_row.addWidget(btn_save)
        left_layout.addLayout(gen_row)
        splitter.addWidget(left)

        # Right: output
        right = QWidget()
        right_layout = QVBoxLayout(right)
        right_layout.addWidget(QLabel("生成結果:"))
        self.output = QTextEdit()
        self.output.setReadOnly(True)
        right_layout.addWidget(self.output)
        splitter.addWidget(right)

        splitter.setSizes([500, 500])
        layout.addWidget(splitter)

    def _import_table(self):
        table = self.results_tab.table
        if table.rowCount() == 0:
            QMessageBox.information(self, "Info", "テーブルタブにデータをロードしてください")
            return
        headers = []
        for c in range(table.columnCount()):
            h = table.horizontalHeaderItem(c)
            headers.append(h.text() if h else f"col{c}")
        lines = ["\t".join(headers)]
        for r in range(min(50, table.rowCount())):
            row = []
            for c in range(table.columnCount()):
                item = table.item(r, c)
                row.append(item.text() if item else "")
            lines.append("\t".join(row))
        self.input_text.setPlainText("\n".join(lines))

    def _load_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "レポートファイルを開く", "",
            "Text Files (*.txt *.html *.md *.tsv *.csv);;All (*)"
        )
        if path:
            with open(path, "r", encoding="utf-8", errors="replace") as f:
                self.input_text.setPlainText(f.read()[:30000])

    def _generate(self):
        text = self.input_text.toPlainText().strip()
        if not text:
            return

        action = self.combo_action.currentIndex()
        if action == 0:
            prompt = P.REPORT_LOCALIZE.format(section_text=text)
            system = P.SYSTEM_TRANSLATE
        elif action == 1:
            prompt = P.CONFERENCE_SUMMARY.format(
                sample_id="(入力データから)", sex="N/A",
                hpo_terms="N/A", mean_coverage="N/A",
                key_findings=text,
            )
            system = P.SYSTEM_CLINICAL
        elif action == 2:
            prompt = P.CONFERENCE_SUMMARY.format(
                sample_id="(入力データから)", sex="N/A",
                hpo_terms="N/A", mean_coverage="N/A",
                key_findings=text,
            )
            system = P.SYSTEM_CLINICAL
        else:
            prompt = P.DELTA_REPORT.format(
                previous_results="(前回結果を上部に貼り付け)",
                current_results=text,
            )
            system = P.SYSTEM_CLINICAL

        self.output.clear()
        self.btn_stop.setEnabled(True)

        def _stream():
            try:
                self.engine.generate_stream(
                    prompt, model=MODEL_QUALITY,
                    system=system,
                    temperature=0.3, max_tokens=8192,
                    callback=lambda t: self.output.insertPlainText(t),
                )
            except Exception as e:
                self.output.append(f"\n\nエラー: {e}")
            self.btn_stop.setEnabled(False)

        threading.Thread(target=_stream, daemon=True).start()

    def _save(self):
        text = self.output.toPlainText()
        if not text:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "保存", "", "Text (*.txt);;Markdown (*.md);;All (*)"
        )
        if path:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            QMessageBox.information(self, "保存完了", f"保存しました: {path}")


# =====================================================================
# Main Window
# =====================================================================
class NGSGemmaViewer(QMainWindow):
    def __init__(self):
        super().__init__()
        self.engine = GemmaEngine()
        self.setWindowTitle("NGS Gemma Viewer — Singleton V2 + Local LLM")
        self.resize(1600, 1000)
        self.setMinimumSize(1000, 700)

        if os.path.exists(ICON_PATH):
            self.setWindowIcon(QIcon(ICON_PATH))

        # Status bar
        self.statusBar().showMessage("Ollama チェック中...")

        # Tabs
        tabs = QTabWidget()
        tabs.setTabPosition(QTabWidget.North)

        self.results_tab = ResultsTableTab(self.engine)
        self.variant_tab = VariantAnalysisTab(self.engine, self.results_tab)
        self.chat_tab = ClinicalChatTab(self.engine, self.results_tab)
        self.acmg_tab = ACMGTab(self.engine, self.results_tab)
        self.diagnosis_tab = DiagnosisTab(self.engine, self.results_tab)
        self.report_tab = ReportTab(self.engine, self.results_tab)

        tabs.addTab(self.results_tab, "1. 結果テーブル")
        tabs.addTab(self.variant_tab, "2. バリアント解析")
        tabs.addTab(self.chat_tab, "3. 臨床チャット")
        tabs.addTab(self.acmg_tab, "4. ACMG分類")
        tabs.addTab(self.diagnosis_tab, "5. 鑑別診断")
        tabs.addTab(self.report_tab, "6. レポート生成")

        self.tabs = tabs
        self.setCentralWidget(tabs)

        # タブ間連携: テーブルのアクション → 各タブへ自動遷移+データ取り込み
        self.results_tab.action_requested.connect(self._dispatch_action)

        # Check Ollama
        QTimer.singleShot(500, self._check_ollama)

    def _dispatch_action(self, action: str, data: dict):
        """テーブルからのアクション要求を受け取り、適切なタブに遷移+データ注入。"""
        gene = ResultsTableTab._find_field(data, ["Gene", "gene", "SYMBOL", "GENE_SYMBOL"])
        var = ResultsTableTab._find_field(data, ["HGVSc", "hgvsc", "Variant"])
        label = f"{gene} {var}" if gene else "selected row"

        if action == "variant_summary":
            self.variant_tab._import_data(data)
            self.tabs.setCurrentWidget(self.variant_tab)
            self.statusBar().showMessage(f"バリアント解析: {label}")

        elif action == "acmg":
            self.acmg_tab._import_data(data)
            self.tabs.setCurrentWidget(self.acmg_tab)
            self.statusBar().showMessage(f"ACMG分類: {label}")

        elif action == "chat":
            row_text = " | ".join(f"{k}={v}" for k, v in list(data.items())[:10] if v)
            question = f"以下のバリアントについて解説してください:\n{row_text}"
            self.chat_tab.input_box.setText(question)
            self.tabs.setCurrentWidget(self.chat_tab)
            self.statusBar().showMessage(f"チャット: {label}")

        elif action == "report":
            row_text = "\t".join(data.values())
            headers = "\t".join(data.keys())
            current = self.report_tab.input_text.toPlainText()
            if current:
                self.report_tab.input_text.setPlainText(
                    current + "\n" + row_text
                )
            else:
                self.report_tab.input_text.setPlainText(
                    headers + "\n" + row_text
                )
            self.tabs.setCurrentWidget(self.report_tab)
            self.statusBar().showMessage(f"レポートに追加: {label}")

    def _check_ollama(self):
        def _check():
            if self.engine.is_available():
                models = self.engine.list_models()
                model_str = ", ".join(models) if models else "none"
                self.statusBar().showMessage(
                    f"Ollama: 接続OK | Models: {model_str} | "
                    f"翻訳=12B, 臨床解析=27B | 完全ローカル実行"
                )
            else:
                self.statusBar().showMessage(
                    "Ollama 未接続 — `ollama serve` を起動してください"
                )

        threading.Thread(target=_check, daemon=True).start()


def main():
    app = QApplication(sys.argv)
    app.setApplicationName("NGS Gemma Viewer")
    app.setStyleSheet(DARK_STYLE)

    win = NGSGemmaViewer()
    win.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
