#!/usr/bin/env python3
"""
Singleton Pipeline v2 - PyQt5 GUI
NGS Analysis Suite統合用モジュール

シングルトン特化パイプライン:
  - SNV: DeepVariant + GATK → 統合リスト
  - CNV: GATK gCNV + ClinCNV (100-sample cohort) → Ensemble → ClassifyCNV
  - Exomiser: hiPhive表現型優先度 (必須)
  - ME: SCRAMble Mobile Element Detection (Alu/L1/SVA)
  - PromoterAI: Promoter Variant Expression Impact (GPU)
  - ExpansionHunter / Mosaic / mtDNA
  - 入力: FASTQ / BAM / VCF 選択可能
  - BED: Target_CoveredRegion_hg38 固定
"""

import sys
import os
import csv
import subprocess
import threading
from datetime import datetime
from pathlib import Path

from PyQt5.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QGroupBox, QLabel, QPushButton, QLineEdit, QComboBox,
    QCheckBox, QRadioButton, QButtonGroup,
    QFrame, QTabWidget, QTextEdit, QFileDialog,
    QMessageBox, QProgressBar, QSpacerItem, QSizePolicy,
    QScrollArea, QApplication, QListWidget, QListWidgetItem,
    QSplitter
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt5.QtGui import QFont, QColor, QTextCharFormat, QTextCursor

# HPO日本語検索エンジン
sys.path.insert(0, str(Path(__file__).parent))
from core.hpo_lookup import HPOJapaneseLookup

# ── 固定パス ──
PIPELINE_DIR = str(Path(__file__).parent.parent.parent / 'nextflow' / 'workflows' / 'singleton_v2')
SCRIPTS_DIR = str(Path(__file__).parent.parent)
TARGET_BED_NANBYOME = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed'
TARGET_BED_TWIST = '/data/extradrive3/reference/twist/Twist_Comprehensive_Exome_Covered_Targets_hg38.bed'
TARGET_BED = TARGET_BED_NANBYOME  # デフォルト
DEFAULT_OUTDIR = '/data/extradrive2/results'


class PipelineRunner(QThread):
    """パイプライン実行用スレッド"""
    log_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(bool)
    step_signal = pyqtSignal(str)

    def __init__(self, cmd, cwd):
        super().__init__()
        self.cmd = cmd
        self.cwd = cwd
        self.process = None

    def run(self):
        try:
            self.process = subprocess.Popen(
                self.cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, bufsize=1, cwd=self.cwd
            )
            for line in iter(self.process.stdout.readline, ''):
                line = line.rstrip()
                self.log_signal.emit(line)
                if 'Submitted process' in line:
                    step = line.split('>')[-1].strip() if '>' in line else line[-50:]
                    self.step_signal.emit(step)
            self.process.wait()
            self.finished_signal.emit(self.process.returncode == 0)
        except Exception as e:
            self.log_signal.emit(f"ERROR: {e}")
            self.finished_signal.emit(False)

    def stop(self):
        if self.process:
            self.process.terminate()


class SingletonV2GUI(QMainWindow):
    """Singleton Pipeline v2 - NGS Suite統合GUI"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.runner = None
        self.start_time = None
        self.timer = QTimer()
        self.timer.timeout.connect(self._update_timer)
        self.setup_ui()

    def setup_ui(self):
        self.setWindowTitle("NGS Analysis Suite - SingletonV2")
        self.setMinimumSize(1200, 900)
        self.setWindowOpacity(0.93)  # 半透明

        # ── 全体フォントサイズを大きく設定 ──
        app = QApplication.instance()
        if app:
            base_font = QFont("Segoe UI", 17)
            app.setFont(base_font)

        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        layout = QVBoxLayout(main_widget)
        layout.setContentsMargins(0, 0, 0, 0)

        # ── ヘッダー ──
        header = QFrame()
        header.setStyleSheet("""
            QFrame {
                background: qlineargradient(x1:0, y1:0, x2:1, y2:0,
                    stop:0 #0077b6, stop:1 #00b4d8);
                padding: 20px 30px;
            }
        """)
        header_layout = QVBoxLayout(header)
        title = QLabel("Singleton Pipeline v2")
        title.setFont(QFont("Segoe UI", 32, QFont.Bold))
        title.setStyleSheet("color: white;")
        header_layout.addWidget(title)

        subtitle = QLabel("SNV (DV+GATK) | CNV (gCNV+ClinCNV, 100-ref) | Exomiser | ME (SCRAMble) | Repeat | Mosaic | mtDNA | PromoterAI")
        subtitle.setStyleSheet("color: rgba(255,255,255,0.85); font-size: 18px;")
        header_layout.addWidget(subtitle)
        layout.addWidget(header)

        # ── タブ ──
        tabs = QTabWidget()
        tabs.setStyleSheet("""
            QTabWidget::pane { border: none; background: #f5f6fa; }
            QTabBar::tab {
                padding: 16px 40px; font-weight: bold; font-size: 19px;
                background: #dfe6e9; border: none; margin-right: 2px;
            }
            QTabBar::tab:selected { background: #0077b6; color: white; }
            QTabBar::tab:hover { background: #74b9ff; }
        """)
        layout.addWidget(tabs)

        # Tab 1: 入力設定
        tab1 = QScrollArea()
        tab1.setWidgetResizable(True)
        tab1_widget = QWidget()
        tab1_layout = QVBoxLayout(tab1_widget)
        tab1_layout.setSpacing(15)
        tab1_layout.setContentsMargins(25, 20, 25, 20)
        self._build_input_tab(tab1_layout)
        tab1.setWidget(tab1_widget)
        tabs.addTab(tab1, " 入力設定 ")

        # Tab 2: 解析オプション
        tab2 = QScrollArea()
        tab2.setWidgetResizable(True)
        tab2_widget = QWidget()
        tab2_layout = QVBoxLayout(tab2_widget)
        tab2_layout.setSpacing(15)
        tab2_layout.setContentsMargins(25, 20, 25, 20)
        self._build_options_tab(tab2_layout)
        tab2.setWidget(tab2_widget)
        tabs.addTab(tab2, " 解析オプション ")

        # Tab 3: 実行
        tab3 = QWidget()
        tab3_layout = QVBoxLayout(tab3)
        tab3_layout.setContentsMargins(25, 20, 25, 20)
        self._build_run_tab(tab3_layout)
        tabs.addTab(tab3, " 実行 ")

        self.tabs = tabs

        # ステータスバー
        self.statusBar().showMessage("待機中")

    # ── Tab 1: 入力設定 ──
    def _build_input_tab(self, layout):
        # 入力タイプ
        type_group = QGroupBox("入力タイプ")
        type_group.setStyleSheet(self._group_style('#0077b6'))
        type_layout = QHBoxLayout(type_group)

        self.input_type = QComboBox()
        self.input_type.addItems(['FASTQ → 全解析', 'BAM → Variant Calling以降', 'VCF → Downstream解析'])
        self.input_type.setStyleSheet("padding: 12px; font-size: 18px;")
        self.input_type.setFont(QFont("Segoe UI", 17))
        self.input_type.currentIndexChanged.connect(self._update_file_labels)
        lbl = QLabel("入力タイプ:")
        lbl.setFont(QFont("Segoe UI", 17))
        type_layout.addWidget(lbl)
        type_layout.addWidget(self.input_type)
        type_layout.addStretch()
        layout.addWidget(type_group)

        # サンプル情報
        info_group = QGroupBox("サンプル情報")
        info_group.setStyleSheet(self._group_style('#2ecc71'))
        info_layout = QGridLayout(info_group)

        info_layout.addWidget(QLabel("サンプルID *:"), 0, 0)
        self.sample_id = QLineEdit()
        self.sample_id.setPlaceholderText("例: SAMPLE01")
        self.sample_id.setFont(QFont("Segoe UI", 17))
        info_layout.addWidget(self.sample_id, 0, 1)

        info_layout.addWidget(QLabel("性別:"), 0, 2)
        self.sex = QComboBox()
        self.sex.addItems(['unknown', 'male', 'female'])
        info_layout.addWidget(self.sex, 0, 3)

        layout.addWidget(info_group)

        # ── HPO日本語検索 ──
        hpo_group = QGroupBox("HPO用語 (日本語で検索 → 自動変換)")
        hpo_group.setStyleSheet(self._group_style('#9b59b6'))
        hpo_layout = QVBoxLayout(hpo_group)

        # 検索バー
        search_row = QHBoxLayout()
        hpo_search_label = QLabel("検索:")
        hpo_search_label.setFont(QFont("Segoe UI", 15))
        search_row.addWidget(hpo_search_label)
        self.hpo_search = QLineEdit()
        self.hpo_search.setPlaceholderText("日本語で入力 例: てんかん、知的障害、難聴、視力低下...")
        self.hpo_search.setFont(QFont("Segoe UI", 17))
        self.hpo_search.setStyleSheet("padding: 10px; font-size: 17px;")
        self.hpo_search.textChanged.connect(self._search_hpo)
        search_row.addWidget(self.hpo_search)
        hpo_layout.addLayout(search_row)

        # 検索結果リスト
        self.hpo_results = QListWidget()
        self.hpo_results.setFont(QFont("Segoe UI", 15))
        self.hpo_results.setStyleSheet("""
            QListWidget {
                border: 1px solid #bdc3c7; border-radius: 6px;
                padding: 4px; font-size: 15px;
            }
            QListWidget::item {
                padding: 8px 12px; border-bottom: 1px solid #ecf0f1;
            }
            QListWidget::item:selected {
                background: #0077b6; color: white;
            }
            QListWidget::item:hover {
                background: #d6eaf8;
            }
        """)
        self.hpo_results.setMaximumHeight(220)
        self.hpo_results.itemDoubleClicked.connect(self._add_hpo_from_list)
        hpo_layout.addWidget(self.hpo_results)

        # 追加ボタン
        add_row = QHBoxLayout()
        self.hpo_add_btn = QPushButton("選択したHPOを追加")
        self.hpo_add_btn.setFont(QFont("Segoe UI", 14))
        self.hpo_add_btn.setStyleSheet("""
            QPushButton { background: #9b59b6; color: white; padding: 10px 20px; border-radius: 6px; font-size: 14px; }
            QPushButton:hover { background: #8e44ad; }
        """)
        self.hpo_add_btn.clicked.connect(self._add_hpo_from_list)
        add_row.addWidget(self.hpo_add_btn)

        self.hpo_clear_btn = QPushButton("全クリア")
        self.hpo_clear_btn.setFont(QFont("Segoe UI", 14))
        self.hpo_clear_btn.setStyleSheet("""
            QPushButton { background: #e74c3c; color: white; padding: 10px 15px; border-radius: 6px; font-size: 14px; }
            QPushButton:hover { background: #c0392b; }
        """)
        self.hpo_clear_btn.clicked.connect(self._clear_hpo)
        add_row.addWidget(self.hpo_clear_btn)
        add_row.addStretch()
        hpo_layout.addLayout(add_row)

        # 選択済みHPO表示
        selected_label = QLabel("選択済み HPO:")
        selected_label.setFont(QFont("Segoe UI", 14, QFont.Bold))
        selected_label.setStyleSheet("color: #2c3e50; margin-top: 8px;")
        hpo_layout.addWidget(selected_label)

        self.hpo_selected_list = QListWidget()
        self.hpo_selected_list.setFont(QFont("Segoe UI", 14))
        self.hpo_selected_list.setStyleSheet("""
            QListWidget {
                border: 1px solid #27ae60; border-radius: 6px;
                padding: 4px; font-size: 14px; background: #f0fff0;
            }
            QListWidget::item { padding: 6px 10px; }
        """)
        self.hpo_selected_list.setMaximumHeight(150)
        hpo_layout.addWidget(self.hpo_selected_list)

        # 隠しフィールド（実際のHP:IDカンマ区切り）
        self.hpo_terms = QLineEdit()
        self.hpo_terms.setFont(QFont("Segoe UI", 14))
        self.hpo_terms.setReadOnly(True)
        self.hpo_terms.setStyleSheet("padding: 8px; background: #f8f9fa; color: #2c3e50; font-size: 14px;")
        self.hpo_terms.setPlaceholderText("HP:IDが自動入力されます")
        hpo_layout.addWidget(self.hpo_terms)

        layout.addWidget(hpo_group)

        # HPO検索エンジン初期化
        self.hpo_lookup = HPOJapaneseLookup()
        self.hpo_lookup.load()
        self.selected_hpo = []  # [(hpo_id, name_ja, name_en), ...]

        # ファイル入力
        file_group = QGroupBox("入力ファイル")
        file_group.setStyleSheet(self._group_style('#e67e22'))
        file_layout = QGridLayout(file_group)

        self.file_labels = {}
        self.file_inputs = {}
        self.file_rows = {}

        fields = [
            ('file1', 'FASTQ R1 *', 0),
            ('file2', 'FASTQ R2 *', 1),
            ('dv_vcf',   'DeepVariant VCF', 2),
            ('gatk_vcf', 'GATK VCF', 3),
            ('bam',      'BAM (CNV/SV/Repeat/mtDNA用)', 4),
            ('bai',      'BAI (自動検出)', 5),
        ]
        for key, label, row in fields:
            lbl = QLabel(label)
            lbl.setFont(QFont("Segoe UI", 15))
            self.file_labels[key] = lbl
            file_layout.addWidget(lbl, row, 0)
            inp = QLineEdit()
            inp.setStyleSheet("padding: 10px; font-size: 17px;")
            inp.setFont(QFont("Segoe UI", 16))
            self.file_inputs[key] = inp
            file_layout.addWidget(inp, row, 1)
            btn = QPushButton("...")
            btn.setMaximumWidth(50)
            btn.setFont(QFont("Segoe UI", 14))
            btn.clicked.connect(lambda _, k=key: self._browse_file(k))
            file_layout.addWidget(btn, row, 2)
            self.file_rows[key] = (lbl, inp, btn)

        # VCFモード時のcaller選択
        vcf_caller_row = QHBoxLayout()
        self.vcf_caller_label = QLabel("VCF Caller:")
        self.vcf_caller_label.setFont(QFont("Segoe UI", 15))
        vcf_caller_row.addWidget(self.vcf_caller_label)
        self.vcf_caller = QComboBox()
        self.vcf_caller.addItems(['DeepVariant + GATK (両方)', 'DeepVariant のみ', 'GATK のみ'])
        self.vcf_caller.setFont(QFont("Segoe UI", 16))
        self.vcf_caller.setStyleSheet("padding: 10px; font-size: 17px;")
        self.vcf_caller.currentIndexChanged.connect(self._update_file_labels)
        vcf_caller_row.addWidget(self.vcf_caller)
        vcf_caller_row.addStretch()
        file_layout.addLayout(vcf_caller_row, 6, 0, 1, 3)
        self.vcf_caller_label.hide()
        self.vcf_caller.hide()

        layout.addWidget(file_group)

        # 出力ディレクトリ
        out_group = QGroupBox("出力")
        out_group.setStyleSheet(self._group_style('#9b59b6'))
        out_layout = QHBoxLayout(out_group)
        out_layout.addWidget(QLabel("出力ディレクトリ:"))
        self.outdir = QLineEdit(DEFAULT_OUTDIR)
        self.outdir.setStyleSheet("padding: 10px; font-size: 17px;")
        self.outdir.setFont(QFont("Segoe UI", 16))
        out_layout.addWidget(self.outdir)
        btn = QPushButton("...")
        btn.setMaximumWidth(40)
        btn.clicked.connect(self._browse_outdir)
        out_layout.addWidget(btn)
        layout.addWidget(out_group)

        layout.addStretch()
        self._update_file_labels()

    # ── Tab 2: 解析オプション ──
    def _build_options_tab(self, layout):
        # 解析モジュール
        mod_group = QGroupBox("解析モジュール")
        mod_group.setStyleSheet(self._group_style('#0077b6'))
        mod_layout = QVBoxLayout(mod_group)

        modules = [
            ('snv',        'SNV: DeepVariant + GATK HC → dual-caller統合 (Variant Score A-I max 27pts)', True),
            ('cnv',        'CNV (RD層): gCNV + ClinCNV + ExomeDepth + CNVkit → Ensemble + CNV_Tier (低MAPQ補正/直交確認分離/WES盲点タブ 2026)', True),
            ('xhmm',       'XHMM: PCA正規化 HMM CNV検出 (パネル遺伝子限定, PoN必須)', True),
            ('sv',         'SV (BP層): Manta(dual-mode) + Delly + Smoove → SURVIVOR merge + SV_Tier', True),
            ('exomiser',   'Exomiser: HPO表現型ベース優先度スコアリング (hiPhive)', True),
            ('rankvar',    'RankVar: 第2ランカー再解析 (WGLab/RankVar ANNOVAR+Phen2Gene, HPO必須)', True),
            ('me',         'ME: SCRAMble Mobile Element検出 (Alu/L1/SVA)', True),
            ('expansion',  'ExpansionHunter: STRリピート伸長検出 + Stranger疾患アノテーション', True),
            ('mosaic',     'Mosaic: Mutect2 tumor-only モザイクバリアント (AF 0.05-0.35)', True),
            ('mtdna',      'mtDNA: Mutect2 mito-mode + MITOMAP/APOGEE2/gnomAD MT + Haplogrep3', True),
            ('annotsv',    'AnnotSV: CNV/SVアノテーション (ClinGen HI/TS, OMIM, gnomAD-SV, ToMMo JCNV)', True),
            ('classifycnv','ClassifyCNV: CNV ACMG 5-tier分類 (P/LP/VUS/LB/B)', True),
            ('promoterai', 'PromoterAI: プロモーター変異の発現影響予測 (GPU必須)', True),
            ('spliceai_l', 'SpliceAI Local: パネル遺伝子でSpliceAI再計算 (500bp window)', True),
            ('whatshap',   'WhatsHap: リードベースフェージング (CompHet確認用)', True),
            ('plink_roh',  'PLINK ROH: ROH統計 + FROH (近親婚・UPD推定)', True),
            ('verifybamid','VerifyBamID2: コンタミネーション検出 (FREEMIX)', True),
            ('hla',        'HLA-LA: HLA型判定 (A/B/C/DRB1/DQB1)', True),
            ('pharmcat',   'PharmCAT: 薬理ゲノミクス (CPIC/DPWG)', True),
            ('ancestry',   'Somalier: 祖先推定 + Sex Check (4-evidence)', True),
        ]

        # 全選択/全解除ボタン
        btn_row = QHBoxLayout()
        btn_all_mod = QPushButton("全モジュール ON")
        btn_all_mod.setStyleSheet("background:#27ae60;color:white;font-weight:bold;padding:6px 16px;border-radius:4px;font-size:14px;")
        btn_all_mod.clicked.connect(lambda: [cb.setChecked(True) for cb in self.module_vars.values()])
        btn_row.addWidget(btn_all_mod)
        btn_none_mod = QPushButton("全モジュール OFF")
        btn_none_mod.setStyleSheet("background:#e74c3c;color:white;font-weight:bold;padding:6px 16px;border-radius:4px;font-size:14px;")
        btn_none_mod.clicked.connect(lambda: [cb.setChecked(False) for cb in self.module_vars.values()])
        btn_row.addWidget(btn_none_mod)
        btn_row.addStretch()
        mod_layout.addLayout(btn_row)

        self.module_vars = {}
        colors = ['#2ecc71', '#3498db', '#9b59b6', '#e67e22', '#1abc9c', '#e74c3c', '#f39c12',
                  '#595959', '#34495e', '#ff6b6b', '#c0392b', '#16a085', '#8e44ad', '#2980b9',
                  '#d35400', '#27ae60', '#2c3e50']
        for i, (key, text, default) in enumerate(modules):
            row = QHBoxLayout()
            # Color dot
            dot = QLabel("●")
            dot.setStyleSheet(f"color: {colors[i % len(colors)]}; font-size: 26px;")
            dot.setMaximumWidth(20)
            row.addWidget(dot)
            cb = QCheckBox(text)
            cb.setChecked(default)
            cb.setStyleSheet("font-size: 17px;")
            cb.setFont(QFont("Segoe UI", 16))
            self.module_vars[key] = cb
            row.addWidget(cb)
            row.addStretch()
            mod_layout.addLayout(row)

        layout.addWidget(mod_group)

        # ── GATK gCNV モード設定 (完全版) ──
        cnv_group = QGroupBox("GATK gCNV モード設定")
        cnv_group.setStyleSheet(self._group_style('#1abc9c'))
        cnv_layout = QVBoxLayout(cnv_group)

        # モード選択 (ラジオボタン)
        # QRadioButton, QButtonGroup はファイル先頭でインポート済み
        mode_label = QLabel("gCNV 実行モード:")
        mode_label.setStyleSheet("font-weight: bold; font-size: 15px;")
        cnv_layout.addWidget(mode_label)

        self.gcnv_mode_group = QButtonGroup(self)
        self.gcnv_mode_buttons = {}
        modes = [
            ('auto',   '自動判別 — モデルがあればCASE、なければCOHORT'),
            ('case',   'CASE (推奨) — 保存済みモデルで高速実行 (~5分)'),
            ('cohort', 'COHORT — モデルを新規構築 (~3時間)'),
        ]
        for val, text in modes:
            rb = QRadioButton(text)
            rb.setStyleSheet("font-size: 14px; padding: 3px;")
            if val == 'auto':
                rb.setChecked(True)
            rb.toggled.connect(self._check_gcnv_model_status)
            self.gcnv_mode_group.addButton(rb)
            self.gcnv_mode_buttons[val] = rb
            cnv_layout.addWidget(rb)

        # ── CNV PoN / キャプチャキット選択 ──
        pon_label = QLabel("CNV Panel of Normals (PoN) / キャプチャキット:")
        pon_label.setStyleSheet("font-weight: bold; font-size: 14px; margin-top: 10px;")
        cnv_layout.addWidget(pon_label)

        self.pon_combo = QComboBox()
        self.pon_combo.setStyleSheet("font-size: 14px; padding: 5px;")
        _pon_options = [
            ('nanbyome_100', '(legacy) Nanbyome Sep2024 — 100サンプル PoN S001-100 (非alt-aware整列: rescue後の患者BAMとは ALT帯 9,546 ターゲットが非互換 → BML検体は bml_v2_altrescue を使うこと)'),
            ('nanbyome_100_mappability', '★ Nanbyome 100 — mappability補正版 PoN (低MAPQ偽欠失をモデルレベルで除去, 2026-06再構築)'),
            ('twist_v3_altrescue', '★★ Twist Exome — 25サンプル PoN v3 alt-rescue (2026-08-21: hg38 ALT領域のMAPQ回復版。患者BAMも ALT_RESCUE で再整列 → SNV/CNV盲点を解消)'),
            ('bml_v2_altrescue', '★★★ [既定] BML難病 — 10サンプル PoN v2 alt-rescue (2026-08-24: 同一Parabricksレシピ対照を全員ALT-rescue, leave-one-out。2026-09-05: XHMM計数法統一 + CNVkit参照をcoverage由来に再構築。gCNV・ClinCNVはv2モデル未構築のためOFF)'),
            ('twist_25',     '★ Twist Exome — 25サンプル PoN v2 (2026-08構築, leave-family-out対応, 全Caller対応; 非alt-aware整列向け)'),
            ('twist_10',     'Twist Exome — 10サンプル PoN (gCNV/ClinCNV/ExomeDepth/CNVkit/XHMM 全対応)'),
            ('twist_none',   'Twist Exome — PoN なし (CNVkit flat reference のみ)'),
            ('ssv6_12',      'SureSelect V6 — 12サンプル PoN (2026-08構築, v6命名検体用。v6bはUTR版で別)'),
            ('custom',       'カスタム — 別PoN パスを指定'),
        ]
        for val, text in _pon_options:
            self.pon_combo.addItem(text, val)
        # 既定 = BML PoN v2 alt-rescue (2026-09-05)。旧 nanbyome_100 は legacy (rescue後患者と ALT 非互換)
        self.pon_combo.setCurrentIndex(max(0, self.pon_combo.findData('bml_v2_altrescue')))
        cnv_layout.addWidget(self.pon_combo)

        pon_note = QLabel("⚠️ キャプチャキットが異なるとCNV偽陽性が大量に出ます。サンプルと同じキットのPoNを使用してください。")
        pon_note.setStyleSheet("color: #e74c3c; font-size: 12px;")
        pon_note.setWordWrap(True)
        cnv_layout.addWidget(pon_note)

        # PoN詳細説明
        pon_detail = QLabel(
            "【Nanbyome PoN (100サンプル)】\n"
            "  gCNV: HDF5 100件 + COHORT model (CASEモード ~5分)\n"
            "  ClinCNV: 100-sample cohort coverage + GC BED\n"
            "  ExomeDepth: 100-sample reference counts\n"
            "  CNVkit: ClinCNV coverage 由来 PoN .cnn\n"
            "  XHMM: ClinCNV coverage 由来 depth matrix\n"
            "  BED: 294,637 regions (50.1 Mb) / Depth auto-downsample 43x→55x\n\n"
            "【Twist PoN (10サンプル)】\n"
            "  gCNV: Docker GATK 4.5.0.0 COHORT model + 10 HDF5\n"
            "  ClinCNV: mosdepth 10-sample Twist target coverage\n"
            "  ExomeDepth: bedtools multicov 10-sample reference counts\n"
            "  CNVkit: cnvkit batch 10-sample PoN .cnn\n"
            "  XHMM: GATK4 CollectReadCounts 10-sample depth matrix\n"
            "  BED: 214,702 regions (36.5 Mb) / Depth auto-downsample 112x→132x\n\n"
            "【5-Caller 検出レベル・閾値】\n"
            "  gCNV:      ≥3 exon | QS_DEL≥100, DUP≥50     | PPV 70-85%\n"
            "  ClinCNV:   ≥5 region| LL≥100, regions≥5      | PPV 85-95%\n"
            "  ExomeDepth: ≥1 exon | BF全報告 (唯一1-exon可) | PPV 75-80%\n"
            "  CNVkit:    arm-level| cn≠2 (WES制約)          | PPV 80-90%\n"
            "  XHMM:      ≥6 target| PCA+HMM, 連続必要      | PPV 80-90%\n"
            "  Ensemble:  ≥3 exon  | 2/5一致, 50% overlap    | PPV 90-95%"
        )
        pon_detail.setStyleSheet("color: #2c3e50; font-size: 11px; font-family: Consolas; background: #ecf0f1; padding: 8px; border-radius: 4px;")
        pon_detail.setWordWrap(True)
        cnv_layout.addWidget(pon_detail)

        # BED 自動切替情報
        bed_info = QLabel(f"BED自動切替: Nanbyome={TARGET_BED_NANBYOME.split('/')[-1]} / Twist={TARGET_BED_TWIST.split('/')[-1]}")
        bed_info.setStyleSheet("color: #595959; font-size: 11px;")
        bed_info.setWordWrap(True)
        cnv_layout.addWidget(bed_info)

        # 2026拡張: 低MAPQアーティファクト対策 + WES盲点啓蒙 (自動適用)
        enh_info = QLabel(
            "🛡 2026 CNV拡張 (自動適用):\n"
            "  • 後処理補正: 低MAPQ(<10)の偽ホモ欠失を除外、深度がコールを否定する偽CNVを降格、\n"
            "    性別対応CN再推定。→ cnv_clinical_candidates.tsv / cnv_indeterminate_orthogonal.tsv\n"
            "  • WES盲点タブ: パラログ/CNV多発/イントロン豊富/リピート伸長で評価不能な遺伝子を\n"
            "    理由+推奨直交検査(MLPA/qPCR/CMA/long-read/RNA)付きで一覧 (WES_BlindSpots シート)\n"
            "  • ★mappability補正版PoN を選ぶと、偽欠失をモデルレベルでも除去 (上流根治)"
        )
        enh_info.setStyleSheet("color: #1a5276; font-size: 11px; font-family: Consolas; background: #eafaf1; padding: 8px; border-radius: 4px;")
        enh_info.setWordWrap(True)
        cnv_layout.addWidget(enh_info)

        # ClinCNV チェックボックス
        self.run_clincnv_cb = QCheckBox("ClinCNV も実行 (PoNがある場合のみ)")
        self.run_clincnv_cb.setChecked(True)
        self.run_clincnv_cb.setStyleSheet("font-size: 14px; padding: 5px;")
        cnv_layout.addWidget(self.run_clincnv_cb)

        # GRIDSS2 チェックボックス (WGS SV — v6.2)
        self.run_gridss_cb = QCheckBox("GRIDSS2 も実行 (WGSのみ — 局所アセンブリSV, 実行数時間)")
        self.run_gridss_cb.setChecked(False)
        self.run_gridss_cb.setStyleSheet("font-size: 14px; padding: 5px;")
        self.run_gridss_cb.setToolTip("要 scripts/setup/install_gridss.sh。BP精度最良クラス。WESには不向き")
        cnv_layout.addWidget(self.run_gridss_cb)

        # 保存済みモデルパス
        GCNV_MODEL_BASE = '/data/extradrive3/reference/20260318_ReadCount/gcnv_model'
        # mappability/低MAPQ-aware 再構築 PoN (2026-06, SCATTERED 24シャード) — PoN選択で使用
        GCNV_MODEL_MAPPABILITY = '/data/extradrive3/reference/gcnv_model_mappability_20260621'
        path_label = QLabel("保存済みモデル:")
        path_label.setStyleSheet("font-weight: bold; font-size: 14px; margin-top: 8px;")
        cnv_layout.addWidget(path_label)

        self.cnv_model_inputs = {}
        model_fields = [
            ('gcnv_model',   'gcnv-model:',   os.path.join(GCNV_MODEL_BASE, 'gcnv-model')),
            ('ploidy_model',  'ploidy-model:',  os.path.join(GCNV_MODEL_BASE, 'ploidy-model')),
            ('ploidy_calls',  'ploidy-calls:',  os.path.join(GCNV_MODEL_BASE, 'ploidy-calls')),
        ]
        for key, label, default_path in model_fields:
            row = QHBoxLayout()
            lbl = QLabel(label)
            lbl.setFixedWidth(120)
            lbl.setStyleSheet("font-family: Consolas; font-size: 13px;")
            row.addWidget(lbl)
            inp = QLineEdit(default_path)
            inp.setStyleSheet("padding: 6px; font-size: 13px;")
            inp.textChanged.connect(self._check_gcnv_model_status)
            self.cnv_model_inputs[key] = inp
            row.addWidget(inp)
            browse = QPushButton("...")
            browse.setMaximumWidth(40)
            browse.clicked.connect(lambda checked, i=inp: self._browse_dir_to(i))
            row.addWidget(browse)
            cnv_layout.addLayout(row)

        # QSフィルタ閾値
        qs_label = QLabel("QSフィルタ閾値:")
        qs_label.setStyleSheet("font-weight: bold; font-size: 14px; margin-top: 8px;")
        cnv_layout.addWidget(qs_label)

        qs_row = QHBoxLayout()
        self.cnv_filter_inputs = {}
        cnv_filters = [
            ('DEL >=', 'qs_del', '100'),
            ('DUP >=', 'qs_dup', '50'),
            ('gCNV Min exons', 'min_exons', '3'),
            ('scoreG', 'scoreG', '40'),
            ('lengthG', 'lengthG', '3'),
        ]
        for label, key, default in cnv_filters:
            qs_row.addWidget(QLabel(label))
            inp = QLineEdit(default)
            inp.setMaximumWidth(60)
            inp.setStyleSheet("padding: 5px; font-size: 14px;")
            self.cnv_filter_inputs[key] = inp
            qs_row.addWidget(inp)
        cnv_layout.addLayout(qs_row)

        # ExomeDepth min exons selector
        exd_row = QHBoxLayout()
        exd_row.addWidget(QLabel("ExomeDepth Min exons:"))
        self.exomedepth_min_exons = QComboBox()
        for n in ['1 (全報告)', '2', '3', '4', '5']:
            self.exomedepth_min_exons.addItem(n, int(n.split()[0]))
        self.exomedepth_min_exons.setCurrentIndex(0)  # default: 1
        self.exomedepth_min_exons.setStyleSheet("padding: 4px; font-size: 13px;")
        self.exomedepth_min_exons.setMaximumWidth(150)
        exd_row.addWidget(self.exomedepth_min_exons)
        exd_row.addWidget(QLabel("  ※ 1=高感度(偽陽性多), 3=バランス, 5=高特異度"))
        exd_row.addStretch()
        cnv_layout.addLayout(exd_row)

        # モデルステータス表示
        self.cnv_status_label = QLabel("")
        self.cnv_status_label.setStyleSheet("font-family: Consolas; font-size: 13px; color: #888; padding: 5px;")
        cnv_layout.addWidget(self.cnv_status_label)

        layout.addWidget(cnv_group)

        # ── Advanced CNV (cnv_wes_pipeline) + 新規法の研究評価 (2026-09-05, Exome CNV 解析更新ガイド 2026-09) ──
        adv_group = QGroupBox("Advanced CNV (read-depth 精密化 / callable・来歴 / 新規法評価)")
        adv_group.setStyleSheet(self._group_style('#8e44ad'))
        adv_layout = QVBoxLayout(adv_group)
        self.adv_cnv_cb = QCheckBox("cnv_wes_pipeline を実行 (SVD denoise + 有意性ゲート + BAF矛盾降格 + 遺伝子スパンACMG + callable/no-call + provenance)")
        self.adv_cnv_cb.setChecked(True)
        self.adv_cnv_cb.setStyleSheet("font-size: 14px; padding: 4px;")
        adv_layout.addWidget(self.adv_cnv_cb)
        adv_row = QHBoxLayout()
        adv_row.addWidget(QLabel("ターゲット統合 gap(bp):"))
        self.adv_merge_gap = QLineEdit("50"); self.adv_merge_gap.setMaximumWidth(60)
        adv_row.addWidget(self.adv_merge_gap)
        adv_row.addWidget(QLabel("最小ビン長(bp):"))
        self.adv_min_target = QLineEdit("10"); self.adv_min_target.setMaximumWidth(60)
        adv_row.addWidget(self.adv_min_target)
        adv_row.addWidget(QLabel("(Nanbyome BED の 1bp SNP プローブ 58,871 個を統合。0 で無効)"))
        adv_row.addStretch()
        adv_layout.addLayout(adv_row)
        eval_label = QLabel("新規法の研究評価 (本番判定には使わない; 未導入は手順を出力してスキップ):")
        eval_label.setStyleSheet("font-weight: bold; margin-top: 6px;")
        adv_layout.addWidget(eval_label)
        self.method_eval_cbs = {}
        try:
            import importlib.util as _ilu
            _spec = _ilu.spec_from_file_location('cnv_registry', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'cnv_method_eval', 'registry.py'))
            _reg = _ilu.module_from_spec(_spec); _spec.loader.exec_module(_reg)
            _rows = {r['key']: r for r in _reg.status_table()}
            for key in _reg.EVAL_PRIORITY:
                r = _rows[key]
                cb = QCheckBox(f"{r['name']} ({r['year']}, {r['peer']}) — {r['status']} — {r['role'][:60]}")
                cb.setChecked(False)
                cb.setStyleSheet("font-size: 12px;")
                self.method_eval_cbs[key] = cb
                adv_layout.addWidget(cb)
        except Exception as _e:
            adv_layout.addWidget(QLabel(f"(registry 読み込み失敗: {_e})"))
        layout.addWidget(adv_group)

        # 初回ステータスチェック
        self._check_gcnv_model_status()

        # 後方互換: gcnv_model_path / gcnv_ploidy_path として参照可能にする
        self.gcnv_model_path = self.cnv_model_inputs['gcnv_model']
        self.gcnv_ploidy_path = self.cnv_model_inputs['ploidy_calls']

        # フィルタ設定
        filt_group = QGroupBox("フィルタ閾値")
        filt_group.setStyleSheet(self._group_style('#e74c3c'))
        filt_layout = QGridLayout(filt_group)

        filters = [
            ('DP (最小depth)', 'min_dp', '15', 0, 0),
            ('GQ (最小GQ)', 'gq_strict', '30', 0, 2),
            ('gnomAD AF (最大)', 'af_max', '0.005', 0, 4),
            ('REVEL (最小)', 'revel', '0.4', 1, 0),
            ('CADD (最小)', 'cadd', '25', 1, 2),
            ('SpliceAI (最小)', 'spliceai', '0.5', 1, 4),
        ]
        self.filter_inputs = {}
        for label, key, default, row, col in filters:
            filt_layout.addWidget(QLabel(label), row, col)
            inp = QLineEdit(default)
            inp.setMaximumWidth(100)
            inp.setStyleSheet("padding: 8px; font-size: 17px;")
            inp.setFont(QFont("Segoe UI", 16))
            self.filter_inputs[key] = inp
            filt_layout.addWidget(inp, row, col + 1)
        layout.addWidget(filt_group)

        # Gene Panel (Genomics England PanelApp)
        panel_group = QGroupBox("Gene Panel (Genomics England PanelApp)")
        panel_group.setStyleSheet(self._group_style('#16a085'))
        panel_layout = QGridLayout(panel_group)
        panel_desc = QLabel("レポートに疾患別パネル遺伝子フィルタタブを追加。AF<1%, Hom<1 で絞り込み。")
        panel_desc.setStyleSheet("color: #777; font-size: 14px;")
        panel_layout.addWidget(panel_desc, 0, 0, 1, 6)

        self.gene_panel_checks = {}
        _panel_options = [
            ('Neurology_ID',        '🧠 脳神経 (1,888)',       0, 0),
            ('Epilepsy',            '⚡ てんかん (820)',        0, 1),
            ('Cardiology',          '❤️ 心臓 (209)',           0, 2),
            ('Nephrology',          '🫘 腎臓 (134)',           1, 0),
            ('Immunology',          '🛡️ 免疫不全 (446)',       1, 1),
            ('Haematology',         '🩸 血液 (117)',           1, 2),
            ('Developmental_DDG2P', '👶 発達遅滞 (2,195)',     2, 0),
            ('Metabolic',           '⚗️ 代謝 (340)',           2, 1),
            ('Skeletal',            '🦴 骨系統 (472)',         2, 2),
            ('Sensory_Hearing',     '👂 難聴 (217)',           3, 0),
            ('Sensory_Eye',         '👁️ 眼科 (351)',           3, 1),
        ]
        for key, label, row, col in _panel_options:
            cb = QCheckBox(label)
            cb.setStyleSheet("font-size: 15px;")
            self.gene_panel_checks[key] = cb
            panel_layout.addWidget(cb, row + 1, col * 2, 1, 2)

        # Select All / Clear buttons
        btn_row = 5
        btn_all = QPushButton("全選択")
        btn_all.setMaximumWidth(100)
        btn_all.clicked.connect(lambda: [cb.setChecked(True) for cb in self.gene_panel_checks.values()])
        panel_layout.addWidget(btn_all, btn_row, 0)
        btn_clear = QPushButton("クリア")
        btn_clear.setMaximumWidth(100)
        btn_clear.clicked.connect(lambda: [cb.setChecked(False) for cb in self.gene_panel_checks.values()])
        panel_layout.addWidget(btn_clear, btn_row, 1)

        layout.addWidget(panel_group)

        # リファレンス情報
        ref_group = QGroupBox("リファレンス設定 (固定)")
        ref_group.setStyleSheet(self._group_style('#595959'))
        ref_layout = QVBoxLayout(ref_group)
        refs = [
            "BED:  Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed (294,637 regions)",
            "Genome: GRCh38 (Broad assembly38)",
            "CNV Panel: 100 samples (gCNV HDF5 + ClinCNV multicov BED)",
            "VEP: COMPREHENSIVE (dbNSFP5, SpliceAI, ClinVar, HGMD, CADD, G2P)",
            "Exomiser: v14.0.2 (hiPhive, REVEL/MVP/CADD/MPC/AlphaMissense)",
        ]
        for r in refs:
            lbl = QLabel(f"  {r}")
            lbl.setStyleSheet("color: #555; font-size: 16px;")
            ref_layout.addWidget(lbl)
        layout.addWidget(ref_group)
        layout.addStretch()

    # ── Tab 3: 実行 ──
    def _build_run_tab(self, layout):
        # ボタン
        btn_layout = QHBoxLayout()
        self.run_btn = QPushButton("  解析開始  ")
        self.run_btn.setFont(QFont("Segoe UI", 22, QFont.Bold))
        self.run_btn.setStyleSheet("""
            QPushButton { background: #2ecc71; color: white; padding: 18px 60px; border-radius: 10px; font-size: 22px; }
            QPushButton:hover { background: #27ae60; }
            QPushButton:disabled { background: #95a5a6; }
        """)
        self.run_btn.clicked.connect(self._run)
        btn_layout.addWidget(self.run_btn)

        self.stop_btn = QPushButton(" 停止 ")
        self.stop_btn.setFont(QFont("Segoe UI", 17))
        self.stop_btn.setStyleSheet("""
            QPushButton { background: #e74c3c; color: white; padding: 14px 30px; border-radius: 10px; font-size: 17px; }
            QPushButton:hover { background: #c0392b; }
            QPushButton:disabled { background: #95a5a6; }
        """)
        self.stop_btn.setEnabled(False)
        self.stop_btn.clicked.connect(self._stop)
        btn_layout.addWidget(self.stop_btn)

        btn_layout.addStretch()
        self.timer_label = QLabel("")
        self.timer_label.setFont(QFont("Consolas", 22))
        self.timer_label.setStyleSheet("color: #595959;")
        btn_layout.addWidget(self.timer_label)
        layout.addLayout(btn_layout)

        # プログレスバー
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setVisible(False)
        self.progress.setStyleSheet("""
            QProgressBar { border: none; background: #dfe6e9; height: 6px; border-radius: 3px; }
            QProgressBar::chunk { background: #0077b6; border-radius: 3px; }
        """)
        layout.addWidget(self.progress)

        # サマリーカード
        card_layout = QHBoxLayout()
        self.cards = {}
        card_defs = [
            ('sample', 'サンプル', '-', '#0077b6'),
            ('input',  '入力',     '-', '#2ecc71'),
            ('step',   'ステップ', '-', '#e67e22'),
            ('elapsed','経過時間', '-', '#595959'),
        ]
        for key, label, value, color in card_defs:
            card = QFrame()
            card.setStyleSheet(f"""
                QFrame {{
                    background: white; border-left: 4px solid {color};
                    border-radius: 6px; padding: 10px;
                }}
            """)
            cl = QVBoxLayout(card)
            cl.setContentsMargins(10, 5, 10, 5)
            lbl = QLabel(label)
            lbl.setStyleSheet("color: #95a5a6; font-size: 16px;")
            cl.addWidget(lbl)
            val = QLabel(value)
            val.setFont(QFont("Segoe UI", 20, QFont.Bold))
            val.setStyleSheet(f"color: {color};")
            cl.addWidget(val)
            self.cards[key] = val
            card_layout.addWidget(card)
        layout.addLayout(card_layout)

        # ログ
        self.log = QTextEdit()
        self.log.setReadOnly(True)
        self.log.setFont(QFont("Consolas", 14))
        self.log.setStyleSheet("""
            QTextEdit {
                background: #1a252f; color: #ecf0f1; border: none;
                border-radius: 6px; padding: 10px;
            }
        """)
        layout.addWidget(self.log)

    # ══════════════════════════════════════════════════════════════════════════
    # ヘルパー
    # ══════════════════════════════════════════════════════════════════════════
    def _group_style(self, color):
        return f"""
            QGroupBox {{
                font-size: 20px; font-weight: bold; color: {color};
                border: 2px solid {color}40; border-radius: 8px;
                margin-top: 16px; padding-top: 16px;
            }}
            QGroupBox::title {{
                subcontrol-origin: margin; left: 15px; padding: 0 10px;
            }}
        """

    # ── HPO検索メソッド ──
    def _search_hpo(self, text):
        """日本語テキストからHPO候補を検索"""
        self.hpo_results.clear()
        if len(text.strip()) < 1:
            return
        results = self.hpo_lookup.search(text, max_results=15)
        for term, score in results:
            ja = term.name_ja or ""
            display = f"{term.hpo_id}  {ja}  ({term.name_en})"
            item = QListWidgetItem(display)
            item.setData(Qt.UserRole, (term.hpo_id, ja, term.name_en))
            self.hpo_results.addItem(item)

    def _add_hpo_from_list(self, item=None):
        """選択したHPOを追加"""
        if item is None:
            item = self.hpo_results.currentItem()
        if item is None:
            return
        data = item.data(Qt.UserRole)
        if data is None:
            return
        hpo_id, name_ja, name_en = data
        # 重複チェック
        if any(h[0] == hpo_id for h in self.selected_hpo):
            return
        self.selected_hpo.append((hpo_id, name_ja, name_en))
        self._update_hpo_display()
        self.hpo_search.clear()
        self.hpo_results.clear()

    def _clear_hpo(self):
        """選択済みHPOをクリア"""
        self.selected_hpo.clear()
        self._update_hpo_display()

    def _update_hpo_display(self):
        """選択済みHPOの表示を更新"""
        self.hpo_selected_list.clear()
        for hpo_id, name_ja, name_en in self.selected_hpo:
            item = QListWidgetItem(f"{hpo_id}  {name_ja}  ({name_en})")
            item.setData(Qt.UserRole, hpo_id)
            self.hpo_selected_list.addItem(item)
        # カンマ区切りHP:IDを更新
        ids = ",".join(h[0] for h in self.selected_hpo)
        self.hpo_terms.setText(ids)

    def _get_gcnv_mode(self):
        """選択中のgCNVモードを返す"""
        for val, rb in self.gcnv_mode_buttons.items():
            if rb.isChecked():
                return val
        return 'auto'

    def _check_gcnv_model_status(self):
        """保存済みモデルの存在を確認してステータス表示"""
        checks = []
        all_ok = True

        gcnv_model = self.cnv_model_inputs['gcnv_model'].text()
        ploidy_model = self.cnv_model_inputs['ploidy_model'].text()
        ploidy_calls = self.cnv_model_inputs['ploidy_calls'].text()

        config_path = os.path.join(gcnv_model, 'denoising_config.json')
        if os.path.isfile(config_path):
            checks.append('\u2713 gcnv-model/denoising_config.json')
        else:
            checks.append('\u2717 gcnv-model NOT FOUND')
            all_ok = False

        if os.path.isdir(ploidy_model):
            n = len([f for f in os.listdir(ploidy_model) if not f.startswith('.')])
            checks.append(f'\u2713 ploidy-model/ ({n} files)')
        else:
            checks.append('\u2717 ploidy-model NOT FOUND')
            all_ok = False

        if os.path.isdir(ploidy_calls):
            n = len([d for d in os.listdir(ploidy_calls) if d.startswith('SAMPLE_')])
            checks.append(f'\u2713 ploidy-calls/ ({n} samples)')
        else:
            checks.append('\u2717 ploidy-calls NOT FOUND')
            all_ok = False

        mode = self._get_gcnv_mode()
        if mode == 'auto':
            verdict = '\u2192 CASEモード使用可能 (高速)' if all_ok else '\u2192 COHORTモードで実行'
        elif mode == 'case':
            verdict = '\u2192 CASEモード: OK' if all_ok else '\u2717 モデル不完全 - COHORTを選択してください'
        else:
            verdict = '\u2192 COHORTモード (モデル新規構築)'

        color = '#27ae60' if all_ok else '#e67e22'
        self.cnv_status_label.setText('  |  '.join(checks) + '\n' + verdict)
        self.cnv_status_label.setStyleSheet(f"font-family: Consolas; font-size: 13px; color: {color}; padding: 5px;")

    def _browse_dir_to(self, line_edit):
        path = QFileDialog.getExistingDirectory(self, "ディレクトリ選択")
        if path:
            line_edit.setText(path)

    def _browse_file(self, key):
        # 既定は extradrive1（無ければホーム）。前回選択があればそのディレクトリ。
        start_dir = '/data/extradrive1' if os.path.isdir('/data/extradrive1') \
            else os.path.expanduser('~')
        cur = self.file_inputs.get(key)
        if cur and cur.text():
            start_dir = os.path.dirname(cur.text())
        path, _ = QFileDialog.getOpenFileName(self, "ファイル選択", start_dir)
        if not path:
            return
        self.file_inputs[key].setText(path)
        # FASTQ R1 を選んだら R2 を自動検出して file2 に設定
        if key == 'file1':
            r2 = self._auto_detect_r2(path)
            if r2 and 'file2' in self.file_inputs:
                self.file_inputs['file2'].setText(r2)

    @staticmethod
    def _auto_detect_r2(r1_path):
        """R1 パスから R2 パスを自動検出（存在するもののみ返す）。"""
        import re as _re
        r1_dir = os.path.dirname(r1_path)
        r1_name = os.path.basename(r1_path)
        patterns = [
            (r'_R1([._])', r'_R2\1'),
            (r'_1\.', r'_2.'),
            (r'\.R1\.', r'.R2.'),
            (r'_R1\.', r'_R2.'),
            (r'_R1_', r'_R2_'),
        ]
        for pat, rep in patterns:
            r2_name = _re.sub(pat, rep, r1_name, flags=_re.IGNORECASE)
            if r2_name != r1_name:
                r2_path = os.path.join(r1_dir, r2_name)
                if os.path.exists(r2_path):
                    return r2_path
        return None

    def _browse_outdir(self):
        path = QFileDialog.getExistingDirectory(self, "出力ディレクトリ選択")
        if path:
            self.outdir.setText(path)

    def _update_file_labels(self):
        idx = self.input_type.currentIndex()

        # 全フィールドを一旦非表示
        for key in self.file_rows:
            lbl, inp, btn = self.file_rows[key]
            lbl.hide(); inp.hide(); btn.hide()
        self.vcf_caller_label.hide()
        self.vcf_caller.hide()

        if idx == 0:  # FASTQ
            for key in ['file1', 'file2']:
                lbl, inp, btn = self.file_rows[key]
                lbl.show(); inp.show(); btn.show()
            self.file_labels['file1'].setText('FASTQ R1 *')
            self.file_labels['file2'].setText('FASTQ R2 *')
        elif idx == 1:  # BAM
            for key in ['bam', 'bai']:
                lbl, inp, btn = self.file_rows[key]
                lbl.show(); inp.show(); btn.show()
            self.file_labels['bam'].setText('BAM *')
            self.file_labels['bai'].setText('BAI *')
        elif idx == 2:  # VCF
            self.vcf_caller_label.show()
            self.vcf_caller.show()
            caller_idx = self.vcf_caller.currentIndex()
            if caller_idx == 0:  # 両方
                for key in ['dv_vcf', 'gatk_vcf', 'bam', 'bai']:
                    lbl, inp, btn = self.file_rows[key]
                    lbl.show(); inp.show(); btn.show()
            elif caller_idx == 1:  # DV のみ
                for key in ['dv_vcf', 'bam', 'bai']:
                    lbl, inp, btn = self.file_rows[key]
                    lbl.show(); inp.show(); btn.show()
            elif caller_idx == 2:  # GATK のみ
                for key in ['gatk_vcf', 'bam', 'bai']:
                    lbl, inp, btn = self.file_rows[key]
                    lbl.show(); inp.show(); btn.show()

    def _append_log(self, text):
        cursor = self.log.textCursor()
        cursor.movePosition(QTextCursor.End)
        fmt = QTextCharFormat()
        if 'ERROR' in text or 'error' in text:
            fmt.setForeground(QColor('#e74c3c'))
        elif 'COMPLETE' in text or '完了' in text or 'Succeeded' in text:
            fmt.setForeground(QColor('#2ecc71'))
        elif 'WARNING' in text:
            fmt.setForeground(QColor('#f39c12'))
        elif text.startswith('===') or text.startswith('['):
            fmt.setForeground(QColor('#00b4d8'))
            fmt.setFontWeight(QFont.Bold)
        else:
            fmt.setForeground(QColor('#ecf0f1'))
        cursor.insertText(text + '\n', fmt)
        self.log.setTextCursor(cursor)
        self.log.ensureCursorVisible()

    def _update_timer(self):
        if self.start_time:
            import time
            elapsed = int(time.time() - self.start_time)
            h, m, s = elapsed // 3600, (elapsed % 3600) // 60, elapsed % 60
            t = f"{h:02d}:{m:02d}:{s:02d}"
            self.timer_label.setText(t)
            self.cards['elapsed'].setText(t)

    # ══════════════════════════════════════════════════════════════════════════
    # 実行
    # ══════════════════════════════════════════════════════════════════════════
    def _run(self):
        # Validate
        if not self.sample_id.text().strip():
            QMessageBox.warning(self, "入力エラー", "サンプルIDを入力してください")
            return

        itype_idx = self.input_type.currentIndex()
        itype_map = {0: 'fastq', 1: 'bam', 2: 'vcf'}
        itype = itype_map[itype_idx]

        # 入力ファイルバリデーション
        if itype == 'fastq':
            if not self.file_inputs['file1'].text().strip() or not self.file_inputs['file2'].text().strip():
                QMessageBox.warning(self, "入力エラー", "FASTQ R1とR2の両方を指定してください")
                return
        elif itype == 'bam':
            if not self.file_inputs['bam'].text().strip():
                QMessageBox.warning(self, "入力エラー", "BAMファイルを指定してください")
                return
        elif itype == 'vcf':
            caller_idx = self.vcf_caller.currentIndex()
            if caller_idx == 0:  # 両方
                if not self.file_inputs['dv_vcf'].text().strip() or not self.file_inputs['gatk_vcf'].text().strip():
                    QMessageBox.warning(self, "入力エラー", "DV VCFとGATK VCFの両方を指定してください")
                    return
            elif caller_idx == 1:  # DV のみ
                if not self.file_inputs['dv_vcf'].text().strip():
                    QMessageBox.warning(self, "入力エラー", "DeepVariant VCFを指定してください")
                    return
            elif caller_idx == 2:  # GATK のみ
                if not self.file_inputs['gatk_vcf'].text().strip():
                    QMessageBox.warning(self, "入力エラー", "GATK VCFを指定してください")
                    return

        # Generate samplesheet
        sid = self.sample_id.text().strip()
        sex = self.sex.currentText()
        hpo = self.hpo_terms.text().strip()
        outdir = self.outdir.text().strip() or DEFAULT_OUTDIR

        ts = datetime.now().strftime('%Y%m%d_%H%M%S')
        os.makedirs(os.path.join(outdir, 'config'), exist_ok=True)
        ss_path = os.path.join(outdir, 'config', f'samplesheet_{ts}.csv')

        with open(ss_path, 'w', newline='') as f:
            w = csv.writer(f)
            if itype == 'fastq':
                w.writerow(['sample', 'fastq_1', 'fastq_2', 'sex', 'hpo_terms'])
                w.writerow([sid, self.file_inputs['file1'].text(), self.file_inputs['file2'].text(), sex, hpo])
            elif itype == 'bam':
                bam = self.file_inputs['bam'].text()
                bai = self.file_inputs['bai'].text() or bam.replace('.bam', '.bai')
                w.writerow(['sample', 'bam', 'bai', 'sex', 'hpo_terms'])
                w.writerow([sid, bam, bai, sex, hpo])
            elif itype == 'vcf':
                caller_idx = self.vcf_caller.currentIndex()
                dv_vcf = self.file_inputs['dv_vcf'].text() or 'NA'
                gatk_vcf = self.file_inputs['gatk_vcf'].text() or 'NA'
                bam = self.file_inputs['bam'].text() or 'NA'
                bai = self.file_inputs['bai'].text() or (bam.replace('.bam', '.bai') if bam != 'NA' else 'NA')
                w.writerow(['sample', 'dv_vcf', 'gatk_vcf', 'bam', 'bai', 'sex', 'hpo_terms'])
                w.writerow([sid, dv_vcf, gatk_vcf, bam, bai, sex, hpo])

        # Build command
        cmd = [
            'nextflow', 'run', os.path.join(PIPELINE_DIR, 'main.nf'),
            '-profile', 'standard',
            '--input', ss_path,
            '--input_type', itype,
            '--outdir', outdir,
            '--hpo_terms', hpo or 'HP:0000001',
            '--min_dp', self.filter_inputs['min_dp'].text(),
            '--gq_strict', self.filter_inputs['gq_strict'].text(),
            '--af_gnomad_max', self.filter_inputs['af_max'].text(),
            '--revel_threshold', self.filter_inputs['revel'].text(),
            '--cadd_threshold', self.filter_inputs['cadd'].text(),
        ]
        # Note: -resume は nextflow.config で常時有効 (resume = true)

        # VCF caller選択に応じてフラグ設定
        if itype == 'vcf':
            caller_idx = self.vcf_caller.currentIndex()
            if caller_idx == 1:  # DV のみ
                cmd.extend(['--run_gatk', 'false'])
            elif caller_idx == 2:  # GATK のみ
                cmd.extend(['--run_deepvariant', 'false'])

        # ── gCNV モード設定 ──
        gcnv_mode = self._get_gcnv_mode()
        gcnv_model = self.cnv_model_inputs['gcnv_model'].text().strip()
        gcnv_ploidy = self.cnv_model_inputs['ploidy_calls'].text().strip()

        if gcnv_mode == 'case':
            if gcnv_model:
                cmd.extend(['--gcnv_saved_model_dir', gcnv_model])
            if gcnv_ploidy:
                cmd.extend(['--gcnv_saved_ploidy_dir', gcnv_ploidy])
        elif gcnv_mode == 'cohort':
            cmd.extend(['--gcnv_saved_model_dir', ''])
            cmd.extend(['--gcnv_saved_ploidy_dir', ''])
        else:  # auto
            config_json = os.path.join(gcnv_model, 'denoising_config.json')
            if gcnv_model and os.path.isfile(config_json) and gcnv_ploidy and os.path.isdir(gcnv_ploidy):
                cmd.extend(['--gcnv_saved_model_dir', gcnv_model])
                cmd.extend(['--gcnv_saved_ploidy_dir', gcnv_ploidy])

        # PoN / Kit selection
        pon_selection = self.pon_combo.currentData()
        if pon_selection == 'ssv6_12':
            # SureSelect V6 12-sample PoN (2026-08) — v6命名検体用。cnv_modeはPoNパス指定型を流用
            pon_base = '/data/extradrive1/reference/ssv6/pon_v6'
            cmd.extend(['--cnv_mode', 'twist_pon'])
            cmd.extend(['--run_cnvkit', 'true'])
            cmd.extend(['--run_clincnv', 'true'])
            cmd.extend(['--run_exomedepth', 'true'])
            cmd.extend(['--run_xhmm', 'true'])
            cmd.extend(['--target_bed', '/data/extradrive1/reference/ssv6/Exome-Agilent_V6_primary.bed'])
            v6_il = f'{pon_base}/gcnv/intervals/targets.interval_list'
            if os.path.isfile(v6_il):
                cmd.extend(['--target_interval_list', v6_il])
            cmd.extend(['--cnvkit_pon_reference', f'{pon_base}/cnvkit/pon_reference.cnn'])
            cmd.extend(['--clincnv_ref_panel_dir', f'{pon_base}/clincnv/coverage'])
            cmd.extend(['--xhmm_pon_depth_matrix', f'{pon_base}/xhmm/pon_depth_matrix.txt'])
            cmd.extend(['--exomedepth_ref_counts', f'{pon_base}/exomedepth/reference_counts.tsv'])
            cmd.extend(['--xhmm_count_method', 'collectreadcounts'])   # SSV6 行列は CollectReadCounts
            cmd.extend(['--cnvkit_min_mapq', '0'])                     # SSV6 参照は coverage -q 0
            v6_gcnv_model = f'{pon_base}/gcnv/model/gcnv-model'
            v6_gcnv_ploidy = f'{pon_base}/gcnv/ploidy/ploidy-calls'
            if os.path.isdir(v6_gcnv_model) and os.path.isdir(v6_gcnv_ploidy):
                cmd.extend(['--gcnv_saved_model_dir', v6_gcnv_model])
                cmd.extend(['--gcnv_saved_ploidy_dir', v6_gcnv_ploidy])
                cmd.extend(['--gcnv_ref_panel_dir', f'{pon_base}/gcnv/counts'])
                cmd.extend(['--gcnv_preprocessed_intervals', f'{pon_base}/gcnv/intervals/preprocessed.interval_list'])
                cmd.extend(['--run_gatk_gcnv', 'true'])
        elif pon_selection == 'bml_v2_altrescue':
            # BML難病 10-sample PoN v2 (2026-08-24) — 全員 alt_rescue_realign 済み。
            # 旧S001-100とはALT処理が非互換 (R_ALT 0.05) のため、BML検体の正式解析はこちらを使う。
            pon_base = '/data/extradrive21/NGS/reference/bml_pon_v2'
            cmd.extend(['--cnv_mode', 'twist_pon'])
            cmd.extend(['--run_cnvkit', 'true'])
            cmd.extend(['--run_exomedepth', 'true'])
            cmd.extend(['--run_xhmm', 'true'])
            # v2のgCNV cohortモデル / ClinCNV coverageは未構築。既定(旧S-panel資産)のまま走ると
            # rescue済み患者×未rescue参照のALT不整合になるため明示OFF
            cmd.extend(['--run_gatk_gcnv', 'false'])
            cmd.extend(['--run_clincnv', 'false'])
            cmd.extend(['--cnvkit_pon_reference', f'{pon_base}/cnvkit/pon_reference.cnn'])
            cmd.extend(['--xhmm_pon_depth_matrix', f'{pon_base}/pon_depth_matrix.txt'])
            cmd.extend(['--exomedepth_ref_counts', f'{pon_base}/reference_counts_0based.tsv'])
            # 計数法/MAPQ を PoN v2 と一致させる (2026-09-05: XHMM 36k偽ドロップアウト / CNVkit ビン長バイアスの修正)
            cmd.extend(['--xhmm_count_method', 'multicov_q20'])
            cmd.extend(['--cnvkit_min_mapq', '20'])
            # 患者だけrescueのALT偽DUP防止: PoNがrescue済みである機械可読な証明を必須にする
            if os.path.isfile(os.path.join(pon_base, 'ALT_RESCUED')):
                cmd.extend(['--run_alt_rescue', 'true'])
            else:
                QMessageBox.warning(self, 'BML PoN v2',
                    'ALT_RESCUEDマーカーが見つからないため run_alt_rescue は有効化しません\n'
                    '(患者だけrescueするとALT領域が偽DUP化するため)。PoN v2の構築状態を確認してください。')
        elif pon_selection in ('twist_10', 'twist_25', 'twist_v3_altrescue'):
            # Twist PoN — 全Caller + Twist PoN
            # twist_25: PoN v2 (25検体, 2026-08, extradrive1) / twist_10: PoN v1 (10検体, 2026-04)
            if pon_selection == 'twist_v3_altrescue':
                # PoN v3: alt-rescue 再整列 BAM 25検体 (2026-08-21)。患者側も ALT_RESCUE を有効化して整列方式を揃える
                pon_base = '/data/extradrive1/reference/twist/pon_v3_altrescue'
                cmd.extend(['--run_alt_rescue', 'true'])
            elif pon_selection == 'twist_25':
                pon_base = '/data/extradrive1/reference/twist/pon_v2'
            else:
                pon_base = '/data/extradrive3/reference/twist/pon'
            cmd.extend(['--cnv_mode', 'twist_pon'])
            cmd.extend(['--run_cnvkit', 'true'])
            cmd.extend(['--run_clincnv', 'true'])
            cmd.extend(['--run_exomedepth', 'true'])
            cmd.extend(['--run_xhmm', 'true'])
            cmd.extend(['--target_bed', TARGET_BED_TWIST])
            # Twist interval_list for gCNV
            twist_il = f'{pon_base}/gcnv/intervals/twist_targets.interval_list'
            if not os.path.isfile(twist_il):   # PoN v3 は build_kit 命名 (targets.interval_list)
                twist_il = f'{pon_base}/gcnv/intervals/targets.interval_list'
            if os.path.isfile(twist_il):
                cmd.extend(['--target_interval_list', twist_il])
            # Twist PoN paths
            cmd.extend(['--cnvkit_pon_reference', f'{pon_base}/cnvkit/pon_reference.cnn'])
            cmd.extend(['--clincnv_ref_panel_dir', f'{pon_base}/clincnv/coverage'])
            cmd.extend(['--xhmm_pon_depth_matrix', f'{pon_base}/xhmm/pon_depth_matrix.txt'])
            cmd.extend(['--exomedepth_ref_counts', f'{pon_base}/exomedepth/reference_counts.tsv'])
            cmd.extend(['--xhmm_count_method', 'collectreadcounts'])   # Twist 行列は CollectReadCounts
            cmd.extend(['--cnvkit_min_mapq', '0'])                     # Twist 参照は coverage -q 0
            # Twist gCNV model (COHORT学習済み)
            twist_gcnv_model = f'{pon_base}/gcnv/model/gcnv-model'
            twist_gcnv_ploidy = f'{pon_base}/gcnv/ploidy/ploidy-calls'
            twist_gcnv_ref = f'{pon_base}/gcnv/counts'
            if os.path.isdir(twist_gcnv_model) and os.path.isdir(twist_gcnv_ploidy):
                cmd.extend(['--gcnv_saved_model_dir', twist_gcnv_model])
                cmd.extend(['--gcnv_saved_ploidy_dir', twist_gcnv_ploidy])
                cmd.extend(['--gcnv_ref_panel_dir', twist_gcnv_ref])
                _pre = f'{pon_base}/gcnv/intervals/twist_preprocessed.interval_list'
                if not os.path.isfile(_pre):
                    _pre = f'{pon_base}/gcnv/intervals/preprocessed.interval_list'
                cmd.extend(['--gcnv_preprocessed_intervals', _pre])
                cmd.extend(['--run_gatk_gcnv', 'true'])
            else:
                cmd.extend(['--run_gatk_gcnv', 'false'])
        elif pon_selection == 'twist_none':
            # Twist (PoN なし): CNVkit flat reference only
            cmd.extend(['--cnv_mode', 'no_pon'])
            cmd.extend(['--target_bed', TARGET_BED_TWIST])
        elif pon_selection == 'custom':
            cmd.extend(['--cnv_mode', 'pon'])  # user provides custom PoN paths
        elif pon_selection == 'nanbyome_100_mappability':
            # Nanbyome 100 — mappability/低MAPQ-aware 再構築 SCATTERED モデル (2026-06)
            # 低MAPQ(ALT多重マップ)由来の偽ホモ欠失をモデルレベルで除去(検証済: GATAD2B/
            # SMARCB1完全除外, SYNGAP1/HNF1B正常CR≈2)。gCNVはscattered-CASEパスで実行。
            cmd.extend(['--cnv_mode', 'pon'])
            cmd.extend(['--target_bed', TARGET_BED_NANBYOME])
            cmd.extend(['--cnvkit_pon_reference', '/data/extradrive3/reference/20260318_ReadCount/pon_extra/cnvkit/pon_reference.cnn'])
            cmd.extend(['--xhmm_pon_depth_matrix', '/data/extradrive3/reference/20260318_ReadCount/pon_extra/xhmm/pon_depth_matrix.txt'])
            cmd.extend(['--xhmm_count_method', 'collectreadcounts'])   # S001-100 行列は CollectReadCounts
            cmd.extend(['--cnvkit_min_mapq', '0'])
            cmd.extend(['--gcnv_scattered_model_dir', '/data/extradrive3/reference/gcnv_model_mappability_20260621'])
            cmd.extend(['--run_gatk_gcnv', 'true'])
        else:
            # Nanbyome 100サンプル PoN (デフォルト)
            cmd.extend(['--cnv_mode', 'pon'])
            cmd.extend(['--target_bed', TARGET_BED_NANBYOME])
            cmd.extend(['--cnvkit_pon_reference', '/data/extradrive3/reference/20260318_ReadCount/pon_extra/cnvkit/pon_reference.cnn'])
            cmd.extend(['--xhmm_pon_depth_matrix', '/data/extradrive3/reference/20260318_ReadCount/pon_extra/xhmm/pon_depth_matrix.txt'])
            cmd.extend(['--xhmm_count_method', 'collectreadcounts'])   # S001-100 行列は CollectReadCounts
            cmd.extend(['--cnvkit_min_mapq', '0'])

        # ClinCNV ON/OFF
        if not self.run_clincnv_cb.isChecked():
            cmd.extend(['--run_clincnv', 'false'])

        # GRIDSS2 ON/OFF (v6.2 — WGS SV)
        if hasattr(self, 'run_gridss_cb') and self.run_gridss_cb.isChecked():
            cmd.extend(['--run_gridss', 'true'])

        # CNV QSフィルタ
        cmd.extend(['--gcnv_qs_del', self.cnv_filter_inputs['qs_del'].text()])
        cmd.extend(['--gcnv_qs_dup', self.cnv_filter_inputs['qs_dup'].text()])
        cmd.extend(['--gcnv_min_exons', self.cnv_filter_inputs['min_exons'].text()])
        cmd.extend(['--clincnv_scoreG', self.cnv_filter_inputs['scoreG'].text()])
        cmd.extend(['--clincnv_lengthG', self.cnv_filter_inputs['lengthG'].text()])
        # ExomeDepth min exons
        exd_min = str(self.exomedepth_min_exons.currentData())
        cmd.extend(['--exomedepth_min_exons', exd_min])

        # Advanced CNV (cnv_wes_pipeline) + 新規法評価 (2026-09-05)
        if hasattr(self, 'adv_cnv_cb'):
            cmd.extend(['--run_cnv_wes_advanced', 'true' if self.adv_cnv_cb.isChecked() else 'false'])
            cmd.extend(['--cnv_wes_merge_gap', (self.adv_merge_gap.text().strip() or '0')])
            cmd.extend(['--cnv_wes_min_target_size', (self.adv_min_target.text().strip() or '0')])
            _sel = [k for k, cb in getattr(self, 'method_eval_cbs', {}).items() if cb.isChecked()]
            if _sel:
                cmd.extend(['--cnv_method_eval', ','.join(_sel)])

        # SV (Manta + Delly + Smoove → SURVIVOR) — controlled by 'sv' module toggle
        if 'sv' in self.module_vars and self.module_vars['sv'].isChecked():
            cmd.extend(['--run_sv_analysis', 'true'])
            cmd.extend(['--manta_dual_mode', 'true'])
        else:
            cmd.extend(['--run_sv_analysis', 'false'])

        # XHMM — controlled by 'xhmm' module toggle (パネル遺伝子限定)
        if 'xhmm' in self.module_vars and self.module_vars['xhmm'].isChecked():
            cmd.extend(['--run_xhmm', 'true'])
        else:
            cmd.extend(['--run_xhmm', 'false'])
        # SCRAMble (ME detection)
        if 'me' in self.module_vars and self.module_vars['me'].isChecked():
            cmd.extend(['--run_scramble', 'true'])
        else:
            cmd.extend(['--run_scramble', 'false'])
        # 全モジュール ON/OFF フラグをコマンドに反映
        _module_flag_map = {
            'promoterai':  '--run_promoterai',
            'spliceai_l':  '--run_spliceai_local',
            'annotsv':     '--run_annotsv',
            'whatshap':    '--run_whatshap',
            'plink_roh':   '--run_plink_roh',
            'verifybamid': '--run_verifybamid',
            'hla':         '--run_hla',
            'pharmcat':    '--run_pharmcat',
            'ancestry':    '--run_ancestry',
            'mosaic':      '--run_mosaic',
            'classifycnv': '--run_classifycnv',
            'expansion':   '--run_expansion_hunter',
            'mtdna':       '--run_mtdna',
            'exomiser':    '--run_exomiser',
            'rankvar':     '--run_rankvar',
        }
        for mod_key, flag in _module_flag_map.items():
            if mod_key in self.module_vars:
                val = 'true' if self.module_vars[mod_key].isChecked() else 'false'
                cmd.extend([flag, val])

        # Gene Panel
        selected_panels = [k for k, cb in self.gene_panel_checks.items() if cb.isChecked()]
        if selected_panels:
            cmd.extend(['--gene_panel', ','.join(selected_panels)])

        # Auto-downsample — キャプチャキット別のPoNターゲットデプスに自動調整
        cmd.extend(['--enable_auto_downsample', 'true'])
        if pon_selection in ('twist_10', 'twist_25', 'twist_v3_altrescue', 'twist_none'):
            # Twist PoN samples: median 111.5x (range 92.7-125.6x, n=10)
            cmd.extend(['--gcnv_pon_target_depth', '112'])
            cmd.extend(['--gcnv_pon_upper_depth', '132'])
        elif pon_selection == 'ssv6_12':
            # SureSelect V6 PoN: median 103.5x (range 93.2-116.4x, n=12, 2026-08算出)
            cmd.extend(['--gcnv_pon_target_depth', '104'])
            cmd.extend(['--gcnv_pon_upper_depth', '120'])
        else:
            # Nanbyome PoN: 43x target, 55x upper
            cmd.extend(['--gcnv_pon_target_depth', '43'])
            cmd.extend(['--gcnv_pon_upper_depth', '55'])

        # UI update
        self.tabs.setCurrentIndex(2)
        self.run_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self.progress.setVisible(True)
        self.log.clear()
        self.statusBar().showMessage("実行中...")
        self.cards['sample'].setText(sid)
        self.cards['input'].setText(itype.upper())
        self.cards['step'].setText("初期化中...")

        import time
        self.start_time = time.time()
        self.timer.start(1000)

        self._append_log("=" * 60)
        self._append_log(f"  Singleton Pipeline v2 - {sid}")
        self._append_log(f"  入力: {itype.upper()}")
        self._append_log(f"  CNV PoN: {self.pon_combo.currentText()[:72]}")
        self._append_log("=" * 60)

        # Launch
        self.runner = PipelineRunner(cmd, PIPELINE_DIR)
        self.runner.log_signal.connect(self._append_log)
        self.runner.step_signal.connect(lambda s: self.cards['step'].setText(s[:35]))
        self.runner.finished_signal.connect(self._on_finished)
        self.runner.start()

    def _stop(self):
        if self.runner:
            self.runner.stop()
            self._append_log("\nパイプラインを停止しました")
            self._on_finished(False)

    def _on_finished(self, success):
        self.timer.stop()
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)
        self.progress.setVisible(False)
        if success:
            self.statusBar().showMessage("完了")
            self.cards['step'].setText("全完了")
            self.cards['step'].setStyleSheet("color: #2ecc71; font-weight: bold;")
            self._append_log("\n" + "=" * 60)
            self._append_log("  パイプライン正常完了")
            self._append_log("=" * 60)
            QMessageBox.information(self, "完了", f"解析完了\n出力: {self.outdir.text()}")
        else:
            self.statusBar().showMessage("停止/エラー")
            self.cards['step'].setText("停止/エラー")
            self.cards['step'].setStyleSheet("color: #e74c3c; font-weight: bold;")


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    gui = SingletonV2GUI()
    gui.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
