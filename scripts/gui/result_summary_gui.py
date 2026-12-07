#!/usr/bin/env python3
"""
NGS Result Summary GUI - 結果サマリービューア
===============================================
パイプライン解析結果のサマリーを表示するPyQt5アプリケーション

表示項目:
- ClinVar Pathogenic/Likely Pathogenic TOP 10
- High Damage Variants TOP 10 (REVEL, CADD, AlphaMissense)
- SpliceAI High Impact TOP 10
- Exomiser Gene Prioritization TOP 10

各変異について:
- 遺伝子シンボル
- 変異情報 (HGVSc/HGVSp)
- 臨床的意義
- 遺伝形式 (AD/AR/XL)
- 関連疾患/症状

使用方法:
    python result_summary_gui.py

作成日: 2025-01-13
"""

import sys
import os
import pandas as pd
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QTabWidget, QTableWidget, QTableWidgetItem,
    QHeaderView, QMessageBox, QFrame, QSplitter, QStatusBar,
    QComboBox, QSpinBox, QCheckBox, QScrollArea, QGridLayout,
    QDialog, QDialogButtonBox, QProgressBar
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QColor, QPalette, QBrush

# ローカルモジュール
sys.path.insert(0, str(Path(__file__).parent))


class DataLoaderThread(QThread):
    """データ読み込み用スレッド"""
    progress = pyqtSignal(int, str)
    finished = pyqtSignal(dict)
    error = pyqtSignal(str)

    def __init__(self, vep_file, exomiser_genes_file=None):
        super().__init__()
        self.vep_file = vep_file
        self.exomiser_genes_file = exomiser_genes_file

    def run(self):
        try:
            results = {}

            # VEPファイル読み込み
            self.progress.emit(10, "VEPアノテーションファイルを読み込み中...")
            if self.vep_file and os.path.exists(self.vep_file):
                df = pd.read_csv(self.vep_file, sep='\t', low_memory=False)
                results['vep'] = df
                self.progress.emit(50, f"VEPデータ読み込み完了: {len(df)}行")

            # Exomiserファイル読み込み
            if self.exomiser_genes_file and os.path.exists(self.exomiser_genes_file):
                self.progress.emit(60, "Exomiser結果を読み込み中...")
                exo_df = pd.read_csv(self.exomiser_genes_file, sep='\t', low_memory=False)
                results['exomiser'] = exo_df
                self.progress.emit(80, f"Exomiserデータ読み込み完了: {len(exo_df)}行")

            self.progress.emit(100, "完了")
            self.finished.emit(results)

        except Exception as e:
            self.error.emit(str(e))


class ResultSummaryGUI(QMainWindow):
    """結果サマリーGUIメインウィンドウ"""

    def __init__(self):
        super().__init__()
        self.setWindowTitle("NGS Result Summary - 結果サマリービューア")
        self.setMinimumSize(1400, 900)

        self.vep_data = None
        self.exomiser_data = None

        self.setup_ui()
        self.setup_styles()

    def setup_styles(self):
        """スタイル設定"""
        self.setStyleSheet("""
            QMainWindow {
                background-color: #f5f6fa;
            }
            QGroupBox {
                font-weight: bold;
                font-size: 14px;
                border: 2px solid #dcdde1;
                border-radius: 8px;
                margin-top: 12px;
                padding-top: 10px;
                background-color: white;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 15px;
                padding: 0 8px;
                color: #2c3e50;
            }
            QPushButton {
                background-color: #3498db;
                color: white;
                border: none;
                padding: 10px 20px;
                border-radius: 5px;
                font-weight: bold;
                font-size: 13px;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
            QPushButton:pressed {
                background-color: #1f6dad;
            }
            QTableWidget {
                background-color: white;
                border: 1px solid #dcdde1;
                border-radius: 5px;
                gridline-color: #ecf0f1;
            }
            QTableWidget::item {
                padding: 5px;
            }
            QTableWidget::item:selected {
                background-color: #3498db;
                color: white;
            }
            QHeaderView::section {
                background-color: #34495e;
                color: white;
                padding: 8px;
                border: none;
                font-weight: bold;
            }
            QTabWidget::pane {
                border: 1px solid #dcdde1;
                border-radius: 5px;
                background-color: white;
            }
            QTabBar::tab {
                background-color: #ecf0f1;
                padding: 10px 20px;
                margin-right: 2px;
                border-top-left-radius: 5px;
                border-top-right-radius: 5px;
            }
            QTabBar::tab:selected {
                background-color: #3498db;
                color: white;
            }
            QLineEdit {
                padding: 8px;
                border: 1px solid #dcdde1;
                border-radius: 5px;
                background-color: white;
            }
        """)

    def setup_ui(self):
        """UI構築"""
        central_widget = QWidget()
        self.setCentralWidget(central_widget)
        main_layout = QVBoxLayout(central_widget)
        main_layout.setSpacing(15)
        main_layout.setContentsMargins(15, 15, 15, 15)

        # ヘッダー
        header = self.create_header()
        main_layout.addWidget(header)

        # ファイル選択セクション
        file_section = self.create_file_section()
        main_layout.addWidget(file_section)

        # プログレスバー
        self.progress_bar = QProgressBar()
        self.progress_bar.setVisible(False)
        self.progress_bar.setStyleSheet("""
            QProgressBar {
                border: 1px solid #dcdde1;
                border-radius: 5px;
                text-align: center;
                height: 25px;
            }
            QProgressBar::chunk {
                background-color: #1a8535;
                border-radius: 4px;
            }
        """)
        main_layout.addWidget(self.progress_bar)

        # タブウィジェット（結果表示）
        self.tabs = QTabWidget()
        self.tabs.setFont(QFont("Arial", 11))

        # 各タブ作成
        self.clinvar_tab = self.create_clinvar_tab()
        self.hgmd_tab = self.create_hgmd_tab()
        self.damage_tab = self.create_damage_tab()
        self.spliceai_tab = self.create_spliceai_tab()
        self.exomiser_tab = self.create_exomiser_tab()

        self.tabs.addTab(self.clinvar_tab, "ClinVar P/LP TOP 10")
        self.tabs.addTab(self.hgmd_tab, "HGMD DM TOP 10")
        self.tabs.addTab(self.damage_tab, "High Damage TOP 10")
        self.tabs.addTab(self.spliceai_tab, "SpliceAI High TOP 10")
        self.tabs.addTab(self.exomiser_tab, "Exomiser TOP 10")

        main_layout.addWidget(self.tabs, 1)

        # ステータスバー
        self.statusBar = QStatusBar()
        self.setStatusBar(self.statusBar)
        self.statusBar.showMessage("ファイルを選択して読み込んでください")

    def create_header(self):
        """ヘッダー作成"""
        header = QFrame()
        header.setStyleSheet("""
            QFrame {
                background-color: #2c3e50;
                border-radius: 8px;
                padding: 15px;
            }
            QLabel {
                color: white;
            }
        """)
        layout = QHBoxLayout(header)

        title = QLabel("NGS Result Summary")
        title.setFont(QFont("Arial", 24, QFont.Bold))
        title.setStyleSheet("color: white;")
        layout.addWidget(title)

        layout.addStretch()

        subtitle = QLabel("結果サマリービューア v1.0")
        subtitle.setFont(QFont("Arial", 12))
        subtitle.setStyleSheet("color: #bdc3c7;")
        layout.addWidget(subtitle)

        return header

    def create_file_section(self):
        """ファイル選択セクション"""
        group = QGroupBox("入力ファイル")
        layout = QGridLayout(group)
        layout.setSpacing(10)

        # VEPファイル
        layout.addWidget(QLabel("VEP TSVファイル:"), 0, 0)
        self.vep_file_edit = QLineEdit()
        self.vep_file_edit.setPlaceholderText("VEPアノテーション済みTSVファイルを選択...")
        layout.addWidget(self.vep_file_edit, 0, 1)

        vep_btn = QPushButton("参照...")
        vep_btn.clicked.connect(self.browse_vep_file)
        vep_btn.setFixedWidth(100)
        layout.addWidget(vep_btn, 0, 2)

        # Exomiserファイル
        layout.addWidget(QLabel("Exomiser genes.tsv:"), 1, 0)
        self.exomiser_file_edit = QLineEdit()
        self.exomiser_file_edit.setPlaceholderText("(オプション) Exomiser genes.tsvファイルを選択...")
        layout.addWidget(self.exomiser_file_edit, 1, 1)

        exo_btn = QPushButton("参照...")
        exo_btn.clicked.connect(self.browse_exomiser_file)
        exo_btn.setFixedWidth(100)
        layout.addWidget(exo_btn, 1, 2)

        # 読み込みボタン
        load_btn = QPushButton("データ読み込み")
        load_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                font-size: 14px;
                padding: 12px 30px;
            }
            QPushButton:hover {
                background-color: #157a2d;
            }
        """)
        load_btn.clicked.connect(self.load_data)
        layout.addWidget(load_btn, 2, 1, Qt.AlignCenter)

        return group

    def create_table_widget(self, columns):
        """テーブルウィジェット作成"""
        table = QTableWidget()
        table.setColumnCount(len(columns))
        table.setHorizontalHeaderLabels(columns)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        table.horizontalHeader().setStretchLastSection(True)
        table.setAlternatingRowColors(True)
        table.setSelectionBehavior(QTableWidget.SelectRows)
        table.verticalHeader().setVisible(False)
        return table

    def create_clinvar_tab(self):
        """ClinVar P/LP タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # 説明
        desc = QLabel(
            "<b>ClinVar Pathogenic / Likely Pathogenic 変異 TOP 10</b><br>"
            "ClinVarデータベースでPathogenicまたはLikely Pathogenicと判定された変異"
        )
        desc.setStyleSheet("color: #2c3e50; padding: 10px; background-color: #ecf0f1; border-radius: 5px;")
        layout.addWidget(desc)

        # テーブル
        columns = ["#", "Gene", "HGVSc", "HGVSp", "ClinVar判定", "疾患名", "遺伝形式", "Review Status"]
        self.clinvar_table = self.create_table_widget(columns)
        self.clinvar_table.setColumnWidth(0, 40)
        self.clinvar_table.setColumnWidth(1, 100)
        self.clinvar_table.setColumnWidth(2, 200)
        self.clinvar_table.setColumnWidth(3, 200)
        self.clinvar_table.setColumnWidth(4, 120)
        self.clinvar_table.setColumnWidth(5, 300)
        self.clinvar_table.setColumnWidth(6, 80)
        layout.addWidget(self.clinvar_table)

        return widget

    def create_hgmd_tab(self):
        """HGMD DM タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # 説明
        desc = QLabel(
            "<b>HGMD Disease-causing Mutation (DM) TOP 10</b><br>"
            "Human Gene Mutation Databaseで疾患原因変異として登録された変異"
        )
        desc.setStyleSheet("color: #2c3e50; padding: 10px; background-color: #f5e6e8; border-radius: 5px;")
        layout.addWidget(desc)

        # テーブル
        columns = ["#", "Gene", "HGVSc", "HGVSp", "HGMD Class", "表現型", "遺伝形式", "RankScore"]
        self.hgmd_table = self.create_table_widget(columns)
        self.hgmd_table.setColumnWidth(0, 40)
        self.hgmd_table.setColumnWidth(1, 100)
        self.hgmd_table.setColumnWidth(2, 200)
        self.hgmd_table.setColumnWidth(3, 200)
        self.hgmd_table.setColumnWidth(4, 100)
        self.hgmd_table.setColumnWidth(5, 300)
        self.hgmd_table.setColumnWidth(6, 80)
        layout.addWidget(self.hgmd_table)

        return widget

    def create_damage_tab(self):
        """High Damage タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # 説明
        desc = QLabel(
            "<b>High Damage Variants TOP 10</b><br>"
            "REVEL ≥ 0.7, CADD ≥ 25, AlphaMissense = Pathogenic の高病原性予測変異"
        )
        desc.setStyleSheet("color: #2c3e50; padding: 10px; background-color: #ecf0f1; border-radius: 5px;")
        layout.addWidget(desc)

        # テーブル
        columns = ["#", "Gene", "HGVSc", "HGVSp", "REVEL", "CADD", "AlphaMissense", "遺伝形式", "疾患関連"]
        self.damage_table = self.create_table_widget(columns)
        self.damage_table.setColumnWidth(0, 40)
        self.damage_table.setColumnWidth(1, 100)
        self.damage_table.setColumnWidth(2, 180)
        self.damage_table.setColumnWidth(3, 180)
        self.damage_table.setColumnWidth(4, 80)
        self.damage_table.setColumnWidth(5, 80)
        self.damage_table.setColumnWidth(6, 100)
        self.damage_table.setColumnWidth(7, 80)
        layout.addWidget(self.damage_table)

        return widget

    def create_spliceai_tab(self):
        """SpliceAI High タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # 説明
        desc = QLabel(
            "<b>SpliceAI High Impact Variants TOP 10</b><br>"
            "SpliceAI Delta Score ≥ 0.5 のスプライシング影響変異"
        )
        desc.setStyleSheet("color: #2c3e50; padding: 10px; background-color: #ecf0f1; border-radius: 5px;")
        layout.addWidget(desc)

        # テーブル
        columns = ["#", "Gene", "位置", "HGVSc", "DS_AG", "DS_AL", "DS_DG", "DS_DL", "Max Delta", "遺伝形式"]
        self.spliceai_table = self.create_table_widget(columns)
        self.spliceai_table.setColumnWidth(0, 40)
        self.spliceai_table.setColumnWidth(1, 100)
        self.spliceai_table.setColumnWidth(2, 150)
        self.spliceai_table.setColumnWidth(3, 200)
        layout.addWidget(self.spliceai_table)

        return widget

    def create_exomiser_tab(self):
        """Exomiser タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # 説明
        desc = QLabel(
            "<b>Exomiser Gene Prioritization TOP 10</b><br>"
            "表現型マッチングによる遺伝子優先順位付け結果"
        )
        desc.setStyleSheet("color: #2c3e50; padding: 10px; background-color: #ecf0f1; border-radius: 5px;")
        layout.addWidget(desc)

        # テーブル
        columns = ["Rank", "Gene", "遺伝形式", "Combined Score", "Pheno Score", "Variant Score",
                   "Human Evidence", "Mouse Evidence"]
        self.exomiser_table = self.create_table_widget(columns)
        self.exomiser_table.setColumnWidth(0, 60)
        self.exomiser_table.setColumnWidth(1, 120)
        self.exomiser_table.setColumnWidth(2, 80)
        self.exomiser_table.setColumnWidth(3, 120)
        self.exomiser_table.setColumnWidth(4, 100)
        self.exomiser_table.setColumnWidth(5, 100)
        layout.addWidget(self.exomiser_table)

        return widget

    def browse_vep_file(self):
        """VEPファイル選択"""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "VEP TSVファイルを選択",
            "/home/user/NGS/results",
            "TSV files (*.tsv);;All files (*)"
        )
        if file_path:
            self.vep_file_edit.setText(file_path)

            # 同じディレクトリでExomiser結果を探す
            result_dir = Path(file_path).parent
            exomiser_patterns = [
                result_dir / "exomiser" / "*_exomiser.genes.tsv",
                result_dir.parent / "exomiser" / "*_exomiser.genes.tsv",
                result_dir / "*_exomiser.genes.tsv"
            ]
            for pattern in exomiser_patterns:
                import glob
                matches = glob.glob(str(pattern))
                if matches:
                    self.exomiser_file_edit.setText(matches[0])
                    break

    def browse_exomiser_file(self):
        """Exomiserファイル選択"""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Exomiser genes.tsvファイルを選択",
            "/home/user/NGS/results",
            "TSV files (*.genes.tsv *.tsv);;All files (*)"
        )
        if file_path:
            self.exomiser_file_edit.setText(file_path)

    def load_data(self):
        """データ読み込み"""
        vep_file = self.vep_file_edit.text().strip()
        exomiser_file = self.exomiser_file_edit.text().strip()

        if not vep_file:
            QMessageBox.warning(self, "警告", "VEP TSVファイルを選択してください")
            return

        if not os.path.exists(vep_file):
            QMessageBox.warning(self, "エラー", f"ファイルが存在しません:\n{vep_file}")
            return

        self.progress_bar.setVisible(True)
        self.progress_bar.setValue(0)

        self.loader_thread = DataLoaderThread(vep_file, exomiser_file if exomiser_file else None)
        self.loader_thread.progress.connect(self.on_progress)
        self.loader_thread.finished.connect(self.on_data_loaded)
        self.loader_thread.error.connect(self.on_error)
        self.loader_thread.start()

    def on_progress(self, value, message):
        """進捗更新"""
        self.progress_bar.setValue(value)
        self.statusBar.showMessage(message)

    def on_error(self, error_msg):
        """エラー処理"""
        self.progress_bar.setVisible(False)
        QMessageBox.critical(self, "エラー", f"データ読み込みエラー:\n{error_msg}")

    def on_data_loaded(self, results):
        """データ読み込み完了"""
        self.progress_bar.setVisible(False)

        if 'vep' in results:
            self.vep_data = results['vep']
            self.populate_clinvar_table()
            self.populate_hgmd_table()
            self.populate_damage_table()
            self.populate_spliceai_table()

        if 'exomiser' in results:
            self.exomiser_data = results['exomiser']
            self.populate_exomiser_table()

        total_variants = len(self.vep_data) if self.vep_data is not None else 0
        self.statusBar.showMessage(f"読み込み完了: {total_variants}変異")

    def get_inheritance_mode(self, row):
        """遺伝形式を取得"""
        # G2P_gene_reqから取得を試みる
        if 'G2P_gene_req' in row and pd.notna(row['G2P_gene_req']):
            g2p = str(row['G2P_gene_req']).upper()
            if 'BIALLELIC' in g2p or 'AR' in g2p:
                return 'AR'
            elif 'MONOALLELIC' in g2p or 'AD' in g2p:
                return 'AD'
            elif 'X-LINKED' in g2p or 'XL' in g2p:
                return 'XL'
        return '-'

    def populate_clinvar_table(self):
        """ClinVar P/LP テーブル更新"""
        if self.vep_data is None:
            return

        df = self.vep_data.copy()

        # ClinVar_CLNSIG でフィルタ
        clinvar_col = None
        for col in ['ClinVar_CLNSIG', 'clinvar_clnsig', 'CLIN_SIG']:
            if col in df.columns:
                clinvar_col = col
                break

        if clinvar_col is None:
            self.statusBar.showMessage("ClinVarカラムが見つかりません")
            return

        # Pathogenic/Likely_pathogenic をフィルタ
        mask = df[clinvar_col].astype(str).str.contains(
            'pathogenic|likely_pathogenic', case=False, na=False
        )
        filtered = df[mask].head(10)

        self.clinvar_table.setRowCount(len(filtered))

        for i, (idx, row) in enumerate(filtered.iterrows()):
            self.clinvar_table.setItem(i, 0, QTableWidgetItem(str(i + 1)))
            self.clinvar_table.setItem(i, 1, QTableWidgetItem(str(row.get('SYMBOL', '-'))))
            self.clinvar_table.setItem(i, 2, QTableWidgetItem(str(row.get('HGVSc', row.get('HGVSc_VEP', '-')))))
            self.clinvar_table.setItem(i, 3, QTableWidgetItem(str(row.get('HGVSp', row.get('HGVSp_VEP', '-')))))
            self.clinvar_table.setItem(i, 4, QTableWidgetItem(str(row.get(clinvar_col, '-'))))

            # 疾患名
            disease = row.get('ClinVar_CLNDN', row.get('clinvar_trait', '-'))
            self.clinvar_table.setItem(i, 5, QTableWidgetItem(str(disease) if pd.notna(disease) else '-'))

            # 遺伝形式
            self.clinvar_table.setItem(i, 6, QTableWidgetItem(self.get_inheritance_mode(row)))

            # Review Status
            review = row.get('ClinVar_CLNREVSTAT', row.get('clinvar_review', '-'))
            self.clinvar_table.setItem(i, 7, QTableWidgetItem(str(review) if pd.notna(review) else '-'))

            # Pathogenic は赤背景
            if 'pathogenic' in str(row.get(clinvar_col, '')).lower():
                for col in range(self.clinvar_table.columnCount()):
                    item = self.clinvar_table.item(i, col)
                    if item and 'likely' not in str(row.get(clinvar_col, '')).lower():
                        item.setBackground(QBrush(QColor(255, 200, 200)))

    def populate_hgmd_table(self):
        """HGMD DM テーブル更新"""
        if self.vep_data is None:
            return

        df = self.vep_data.copy()

        # HGMD_CLASS でフィルタ
        hgmd_col = None
        for col in ['HGMD_CLASS', 'HGMD_class', 'hgmd_class']:
            if col in df.columns:
                hgmd_col = col
                break

        if hgmd_col is None:
            self.statusBar.showMessage("HGMDカラムが見つかりません（HGMDプラグインが有効か確認してください）")
            return

        # DM (Disease-causing Mutation) をフィルタ
        mask = df[hgmd_col].astype(str).str.contains('DM', case=False, na=False)
        # DM? (疑わしい) を除外してDMのみを優先
        dm_strict = df[hgmd_col].astype(str) == 'DM'
        if dm_strict.sum() >= 10:
            filtered = df[dm_strict].head(10)
        else:
            filtered = df[mask].head(10)

        self.hgmd_table.setRowCount(len(filtered))

        for i, (idx, row) in enumerate(filtered.iterrows()):
            self.hgmd_table.setItem(i, 0, QTableWidgetItem(str(i + 1)))
            self.hgmd_table.setItem(i, 1, QTableWidgetItem(str(row.get('SYMBOL', '-'))))
            self.hgmd_table.setItem(i, 2, QTableWidgetItem(str(row.get('HGVSc', row.get('HGVSc_VEP', '-')))))
            self.hgmd_table.setItem(i, 3, QTableWidgetItem(str(row.get('HGVSp', row.get('HGVSp_VEP', '-')))))
            self.hgmd_table.setItem(i, 4, QTableWidgetItem(str(row.get(hgmd_col, '-'))))

            # 表現型
            phen = row.get('HGMD_PHEN', row.get('HGMD_phen', '-'))
            self.hgmd_table.setItem(i, 5, QTableWidgetItem(str(phen)[:80] if pd.notna(phen) else '-'))

            # 遺伝形式
            self.hgmd_table.setItem(i, 6, QTableWidgetItem(self.get_inheritance_mode(row)))

            # RankScore
            rankscore = row.get('HGMD_RANKSCORE', row.get('HGMD_rankscore', '-'))
            self.hgmd_table.setItem(i, 7, QTableWidgetItem(str(rankscore) if pd.notna(rankscore) else '-'))

            # DM は赤背景、DM? はオレンジ背景
            hgmd_class = str(row.get(hgmd_col, ''))
            for col in range(self.hgmd_table.columnCount()):
                item = self.hgmd_table.item(i, col)
                if item:
                    if hgmd_class == 'DM':
                        item.setBackground(QBrush(QColor(255, 200, 200)))
                    elif 'DM' in hgmd_class:
                        item.setBackground(QBrush(QColor(255, 230, 200)))

    def populate_damage_table(self):
        """High Damage テーブル更新"""
        if self.vep_data is None:
            return

        df = self.vep_data.copy()

        # スコアカラムの存在確認と数値変換
        score_cols = {
            'REVEL': 'REVEL_score',
            'CADD': 'CADD_phred',
            'AlphaMissense': 'AlphaMissense_score'
        }

        for name, col in score_cols.items():
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors='coerce')

        # 複合スコア計算 (正規化して合算)
        df['damage_score'] = 0

        if 'REVEL_score' in df.columns:
            df['damage_score'] += df['REVEL_score'].fillna(0)
        if 'CADD_phred' in df.columns:
            df['damage_score'] += (df['CADD_phred'].fillna(0) / 40)  # CADDを0-1に正規化
        if 'AlphaMissense_score' in df.columns:
            df['damage_score'] += df['AlphaMissense_score'].fillna(0)

        # High damageでフィルタ（少なくとも1つのスコアが高い）
        mask = (
            (df.get('REVEL_score', pd.Series([0]*len(df))) >= 0.5) |
            (df.get('CADD_phred', pd.Series([0]*len(df))) >= 20) |
            (df.get('AlphaMissense_pred', pd.Series(['']*len(df))).astype(str).str.contains('pathogenic', case=False, na=False))
        )

        filtered = df[mask].nlargest(10, 'damage_score')

        self.damage_table.setRowCount(len(filtered))

        for i, (idx, row) in enumerate(filtered.iterrows()):
            self.damage_table.setItem(i, 0, QTableWidgetItem(str(i + 1)))
            self.damage_table.setItem(i, 1, QTableWidgetItem(str(row.get('SYMBOL', '-'))))
            self.damage_table.setItem(i, 2, QTableWidgetItem(str(row.get('HGVSc', row.get('HGVSc_VEP', '-')))))
            self.damage_table.setItem(i, 3, QTableWidgetItem(str(row.get('HGVSp', row.get('HGVSp_VEP', '-')))))

            # スコア
            revel = row.get('REVEL_score', '-')
            self.damage_table.setItem(i, 4, QTableWidgetItem(f"{revel:.3f}" if pd.notna(revel) and revel != '-' else '-'))

            cadd = row.get('CADD_phred', '-')
            self.damage_table.setItem(i, 5, QTableWidgetItem(f"{cadd:.1f}" if pd.notna(cadd) and cadd != '-' else '-'))

            alpha = row.get('AlphaMissense_pred', row.get('AlphaMissense_score', '-'))
            self.damage_table.setItem(i, 6, QTableWidgetItem(str(alpha) if pd.notna(alpha) else '-'))

            self.damage_table.setItem(i, 7, QTableWidgetItem(self.get_inheritance_mode(row)))

            # G2P関連疾患
            g2p = row.get('G2P_complete', '-')
            self.damage_table.setItem(i, 8, QTableWidgetItem(str(g2p)[:50] if pd.notna(g2p) else '-'))

            # 高スコアは色付け
            revel_val = row.get('REVEL_score', 0) or 0
            if revel_val >= 0.7:
                for col in range(self.damage_table.columnCount()):
                    item = self.damage_table.item(i, col)
                    if item:
                        item.setBackground(QBrush(QColor(255, 220, 200)))

    def populate_spliceai_table(self):
        """SpliceAI テーブル更新"""
        if self.vep_data is None:
            return

        df = self.vep_data.copy()

        # SpliceAIカラム確認
        splice_cols = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                       'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']

        available_cols = [col for col in splice_cols if col in df.columns]

        if not available_cols:
            self.statusBar.showMessage("SpliceAIカラムが見つかりません")
            return

        # 数値変換
        for col in available_cols:
            df[col] = pd.to_numeric(df[col], errors='coerce')

        # Max delta score計算
        df['max_spliceai'] = df[available_cols].max(axis=1)

        # フィルタ (delta >= 0.2)
        filtered = df[df['max_spliceai'] >= 0.2].nlargest(10, 'max_spliceai')

        self.spliceai_table.setRowCount(len(filtered))

        for i, (idx, row) in enumerate(filtered.iterrows()):
            self.spliceai_table.setItem(i, 0, QTableWidgetItem(str(i + 1)))
            self.spliceai_table.setItem(i, 1, QTableWidgetItem(str(row.get('SYMBOL', '-'))))

            # 位置
            pos = f"{row.get('CHROM', '')}:{row.get('POS', '')}"
            self.spliceai_table.setItem(i, 2, QTableWidgetItem(pos))

            self.spliceai_table.setItem(i, 3, QTableWidgetItem(str(row.get('HGVSc', row.get('HGVSc_VEP', '-')))))

            # Delta scores
            for j, col in enumerate(splice_cols):
                val = row.get(col, '-')
                text = f"{val:.3f}" if pd.notna(val) and val != '-' else '-'
                self.spliceai_table.setItem(i, 4 + j, QTableWidgetItem(text))

            # Max delta
            max_val = row.get('max_spliceai', '-')
            self.spliceai_table.setItem(i, 8, QTableWidgetItem(f"{max_val:.3f}" if pd.notna(max_val) else '-'))

            self.spliceai_table.setItem(i, 9, QTableWidgetItem(self.get_inheritance_mode(row)))

            # 高スコアは色付け
            if row.get('max_spliceai', 0) >= 0.5:
                for col in range(self.spliceai_table.columnCount()):
                    item = self.spliceai_table.item(i, col)
                    if item:
                        item.setBackground(QBrush(QColor(255, 200, 200)))

    def populate_exomiser_table(self):
        """Exomiser テーブル更新"""
        if self.exomiser_data is None:
            return

        df = self.exomiser_data.copy()

        # #RANK でソート、トップ10
        if '#RANK' in df.columns:
            df = df.sort_values('#RANK').head(10)
        else:
            df = df.head(10)

        self.exomiser_table.setRowCount(len(df))

        for i, (idx, row) in enumerate(df.iterrows()):
            rank = row.get('#RANK', i + 1)
            self.exomiser_table.setItem(i, 0, QTableWidgetItem(str(rank)))
            self.exomiser_table.setItem(i, 1, QTableWidgetItem(str(row.get('GENE_SYMBOL', '-'))))

            # MOI (Mode of Inheritance)
            moi = row.get('MOI', '-')
            self.exomiser_table.setItem(i, 2, QTableWidgetItem(str(moi) if pd.notna(moi) else '-'))

            # Scores
            combined = row.get('EXOMISER_GENE_COMBINED_SCORE', '-')
            self.exomiser_table.setItem(i, 3, QTableWidgetItem(f"{combined:.4f}" if pd.notna(combined) and combined != '-' else '-'))

            pheno = row.get('EXOMISER_GENE_PHENO_SCORE', '-')
            self.exomiser_table.setItem(i, 4, QTableWidgetItem(f"{pheno:.4f}" if pd.notna(pheno) and pheno != '-' else '-'))

            variant = row.get('EXOMISER_GENE_VARIANT_SCORE', '-')
            self.exomiser_table.setItem(i, 5, QTableWidgetItem(f"{variant:.4f}" if pd.notna(variant) and variant != '-' else '-'))

            # Evidence
            human_ev = row.get('HUMAN_PHENO_EVIDENCE', '-')
            self.exomiser_table.setItem(i, 6, QTableWidgetItem(str(human_ev)[:100] if pd.notna(human_ev) else '-'))

            mouse_ev = row.get('MOUSE_PHENO_EVIDENCE', '-')
            self.exomiser_table.setItem(i, 7, QTableWidgetItem(str(mouse_ev)[:100] if pd.notna(mouse_ev) else '-'))

            # トップ3は色付け + テキストラベル
            if i < 3:
                ranking_labels = {0: '1st', 1: '2nd', 2: '3rd'}
                rank_item = self.exomiser_table.item(i, 0)
                if rank_item:
                    rank_item.setText(f"{rank_item.text()} ({ranking_labels[i]})")
                for col in range(self.exomiser_table.columnCount()):
                    item = self.exomiser_table.item(i, col)
                    if item:
                        if i == 0:
                            item.setBackground(QBrush(QColor(255, 215, 0)))  # Gold
                            item.setToolTip(f"{item.text()} - 1st candidate")
                        elif i == 1:
                            item.setBackground(QBrush(QColor(192, 192, 192)))  # Silver
                            item.setToolTip(f"{item.text()} - 2nd candidate")
                        else:
                            item.setBackground(QBrush(QColor(205, 127, 50)))  # Bronze
                            item.setToolTip(f"{item.text()} - 3rd candidate")


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')

    # フォント設定
    font = QFont("Arial", 10)
    app.setFont(font)

    window = ResultSummaryGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
