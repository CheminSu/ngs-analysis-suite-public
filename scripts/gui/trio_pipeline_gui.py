#!/usr/bin/env python3
"""
Trio Analysis Pipeline v6 - GUI Application
============================================
PyQt5ベースのGUIアプリケーション

機能:
- 入力ファイル（FASTQ）の選択
- 出力ディレクトリの指定
- PEDファイル、HPO termsの設定
- バリアントコーラーの選択
- Resume機能（途中再開）
- VEPアノテーションプリセット選択
- Trio / Singleton モード切り替え
- ワンクリック実行

使用方法:
    python trio_pipeline_gui.py

必要なパッケージ:
    pip install PyQt5

作成日: 2025-01-05
更新日: 2026-01-11 (v6対応、Resume/VEP/Singleton追加)
"""

import sys
import os
import subprocess
import re
import signal
import threading
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QDoubleSpinBox, QFrame,
    QSplitter, QStatusBar, QMenuBar, QAction, QScrollArea, QDialog,
    QTextBrowser, QDialogButtonBox, QTableWidget, QTableWidgetItem,
    QHeaderView
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QProcess, QUrl
from PyQt5.QtGui import QFont, QIcon, QPalette, QColor, QDesktopServices

# Pipeline Settings GUI import
try:
    from pipeline_settings_gui import PipelineSettingsGUI, PRESETS
except ImportError:
    PipelineSettingsGUI = None
    PRESETS = None

# Nextflow utils import
try:
    from core.workers import NextflowWorker
    from core.nextflow_utils import (
        generate_samplesheet_csv, generate_params_yaml,
        find_nextflow_binary, estimate_total_processes,
    )
    NEXTFLOW_AVAILABLE = True
except ImportError:
    NEXTFLOW_AVAILABLE = False

# Clinical disclaimer
try:
    from core.widgets import show_clinical_disclaimer, open_hpo_search_dialog
except ImportError:
    show_clinical_disclaimer = None
    open_hpo_search_dialog = None


#===============================================================================
#                     NGSパイプライン説明ダイアログ
#===============================================================================

class PipelineExplanationDialog(QDialog):
    """NGSパイプラインの詳細説明ダイアログ"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("NGS Analysis Pipeline v6 - 詳細説明")
        self.setMinimumSize(1200, 900)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # タイトル
        title = QLabel("NGS Analysis Pipeline v6")
        title.setFont(QFont("Arial", 24, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #1a8535; margin: 10px;")
        layout.addWidget(title)

        subtitle = QLabel("次世代シーケンス解析パイプライン - 完全ガイド")
        subtitle.setAlignment(Qt.AlignCenter)
        subtitle.setStyleSheet("color: #595959; font-size: 14px; margin-bottom: 20px;")
        layout.addWidget(subtitle)

        # タブウィジェット
        tabs = QTabWidget()
        tabs.setStyleSheet("""
            QTabWidget::pane { border: 2px solid #3498db; border-radius: 5px; }
            QTabBar::tab { padding: 10px 20px; font-weight: bold; }
            QTabBar::tab:selected { background-color: #3498db; color: white; }
        """)

        # 各タブを追加
        tabs.addTab(self.create_overview_tab(), "概要")
        tabs.addTab(self.create_pipeline_flow_tab(), "処理フロー")
        tabs.addTab(self.create_variant_calling_tab(), "バリアントコール")
        tabs.addTab(self.create_annotation_tab(), "アノテーション")
        tabs.addTab(self.create_filter_settings_tab(), "Filter Settings")
        tabs.addTab(self.create_analysis_tab(), "解析モジュール")
        tabs.addTab(self.create_output_tab(), "出力ファイル")

        layout.addWidget(tabs)

        # 閉じるボタン
        close_btn = QPushButton("閉じる")
        close_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                font-weight: bold;
                padding: 10px 40px;
                border-radius: 5px;
            }
            QPushButton:hover { background-color: #2980b9; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        close_btn.clicked.connect(self.accept)
        layout.addWidget(close_btn, alignment=Qt.AlignCenter)

    def create_overview_tab(self):
        """概要タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        browser = QTextBrowser()
        browser.setOpenExternalLinks(True)
        browser.setStyleSheet("font-size: 14px; line-height: 1.6;")
        browser.setHtml("""
        <h2 style="color: #1a8535;">NGS Analysis Pipeline v6 とは？</h2>

        <p>次世代シーケンサー（NGS）から得られた生データを、臨床的・研究的に意味のある
        バリアント（遺伝子変異）情報に変換するための<b>統合解析パイプライン</b>です。</p>

        <h3 style="color: #3498db;">主な特徴</h3>
        <table border="0" cellpadding="10" style="width: 100%;">
            <tr>
                <td style="background-color: #e8f6f3; border-radius: 5px; width: 50%;">
                    <h4>🧪 デュアルバリアントコーラー</h4>
                    <ul>
                        <li><b>DeepVariant</b> - Google開発のAIベース</li>
                        <li><b>GATK HaplotypeCaller</b> - Broad Institute標準</li>
                    </ul>
                    <p>両方のコーラーを使用することで、より高い検出精度を実現</p>
                </td>
                <td style="background-color: #fef9e7; border-radius: 5px; width: 50%;">
                    <h4>🔬 包括的アノテーション</h4>
                    <ul>
                        <li><b>VEP</b> - Ensembl Variant Effect Predictor</li>
                        <li><b>dbNSFP</b> - 500以上の予測スコア</li>
                        <li><b>SpliceAI</b> - スプライシング予測</li>
                        <li><b>ClinVar/HGMD</b> - 臨床データベース</li>
                    </ul>
                </td>
            </tr>
            <tr>
                <td style="background-color: #fdebd0; border-radius: 5px;">
                    <h4>👨‍👩‍👧 Trio/Singleton解析</h4>
                    <ul>
                        <li><b>Trio</b>: 患児 + 両親の家族解析</li>
                        <li><b>Singleton</b>: 単一サンプル解析</li>
                    </ul>
                    <p>de novo変異や劣性遺伝の検出に対応</p>
                </td>
                <td style="background-color: #ebdef0; border-radius: 5px;">
                    <h4>⚡ GPU加速</h4>
                    <ul>
                        <li><b>NVIDIA Parabricks</b> fq2bam</li>
                        <li>アライメント処理が10倍以上高速化</li>
                        <li>ハードウェア自動検出</li>
                    </ul>
                </td>
            </tr>
        </table>

        <h3 style="color: #3498db;">対象データ</h3>
        <ul>
            <li><b>WGS</b> (Whole Genome Sequencing) - 全ゲノム解析</li>
            <li><b>WES</b> (Whole Exome Sequencing) - エクソーム解析</li>
            <li><b>ターゲットパネル</b> - 特定遺伝子解析</li>
        </ul>

        <h3 style="color: #3498db;">推奨システム要件</h3>
        <table border="1" cellpadding="8" style="border-collapse: collapse; width: 100%;">
            <tr style="background-color: #3498db; color: white;">
                <th>項目</th><th>最小</th><th>推奨</th>
            </tr>
            <tr><td>CPU</td><td>8コア</td><td>32コア以上</td></tr>
            <tr><td>RAM</td><td>32GB</td><td>128GB以上</td></tr>
            <tr><td>GPU</td><td>RTX 3080 (12GB)</td><td>RTX 4090 (24GB)</td></tr>
            <tr><td>ストレージ</td><td>500GB SSD</td><td>2TB NVMe SSD</td></tr>
        </table>
        """)
        layout.addWidget(browser)
        return widget

    def create_pipeline_flow_tab(self):
        """処理フロータブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        browser = QTextBrowser()
        browser.setStyleSheet("font-size: 14px;")
        browser.setHtml("""
        <h2 style="color: #1a8535;">パイプライン処理フロー</h2>

        <div style="background-color: #f8f9fa; padding: 20px; border-radius: 10px;">

        <h3>📥 Step 1: 品質管理 (QC)</h3>
        <table border="0" cellpadding="5" style="margin-left: 20px;">
            <tr>
                <td style="background-color: #d5f5e3; padding: 10px; border-radius: 5px;">
                    <b>1a. FastQC (Raw)</b><br>
                    生データの品質評価
                </td>
                <td style="font-size: 24px;">→</td>
                <td style="background-color: #d5f5e3; padding: 10px; border-radius: 5px;">
                    <b>1b. fastp</b><br>
                    アダプター除去・トリミング
                </td>
                <td style="font-size: 24px;">→</td>
                <td style="background-color: #d5f5e3; padding: 10px; border-radius: 5px;">
                    <b>1c. FastQC (Clean)</b><br>
                    処理後の品質確認
                </td>
            </tr>
        </table>

        <h3>🧪 Step 2: アライメント</h3>
        <div style="background-color: #d6eaf8; padding: 15px; border-radius: 5px; margin-left: 20px;">
            <b>fq2bam (Parabricks GPU加速)</b><br>
            FASTQ → BAM変換 + ソート + マーク重複<br>
            <span style="color: #595959;">処理時間: WGS 30x で約30分 (GPU使用時)</span>
        </div>

        <h3>🔎 Step 3-4: バリアントコール</h3>
        <table border="0" cellpadding="10" style="margin-left: 20px; width: 90%;">
            <tr>
                <td style="background-color: #fdebd0; padding: 15px; border-radius: 5px; width: 45%;">
                    <h4 style="color: #e67e22;">DeepVariant パス</h4>
                    <b>Step 3-DV:</b> DeepVariant calling<br>
                    <b>Step 4-DV:</b> GLnexus joint genotyping<br>
                    <span style="color: #595959;">AIベース、SNV/Indelに強い</span>
                </td>
                <td style="text-align: center; font-size: 20px;">並列実行</td>
                <td style="background-color: #d5dbdb; padding: 15px; border-radius: 5px; width: 45%;">
                    <h4 style="color: #595959;">GATK パス</h4>
                    <b>Step 3-GATK:</b> HaplotypeCaller<br>
                    <b>Step 4-GATK:</b> Joint genotyping<br>
                    <span style="color: #595959;">業界標準、高信頼性</span>
                </td>
            </tr>
        </table>

        <h3>🎯 Step 5: 品質フィルタリング</h3>
        <div style="background-color: #fadbd8; padding: 15px; border-radius: 5px; margin-left: 20px;">
            <ul>
                <li>Depth (DP) ≥ 10</li>
                <li>Genotype Quality (GQ) ≥ 20</li>
                <li>低品質バリアントの除外</li>
            </ul>
        </div>

        <h3>📚 Step 6: VEPアノテーション</h3>
        <div style="background-color: #e8daef; padding: 15px; border-radius: 5px; margin-left: 20px;">
            <b>Ensembl VEP + プラグイン</b><br>
            dbNSFP, SpliceAI, HGMD, G2P, ClinVar統合<br>
            <span style="color: #595959;">3つのプリセット: MINIMAL / STANDARD / COMPREHENSIVE</span>
        </div>

        <h3>🧹 Step 7: アリル頻度フィルタリング</h3>
        <div style="background-color: #d0ece7; padding: 15px; border-radius: 5px; margin-left: 20px;">
            gnomAD AF ≤ 1% (稀少バリアント抽出)<br>
            日本人頻度データ (ToMMo) も適用
        </div>

        <h3>👨‍👩‍👧 Step 8: Slivar継承解析 (Trioのみ)</h3>
        <div style="background-color: #fef9e7; padding: 15px; border-radius: 5px; margin-left: 20px;">
            <ul>
                <li><b>de novo</b>: 両親になく子供にある変異</li>
                <li><b>Compound Het</b>: 複合ヘテロ接合</li>
                <li><b>Homozygous</b>: ホモ接合劣性</li>
                <li><b>X-linked</b>: X連鎖遺伝</li>
            </ul>
        </div>

        <h3>🏆 Step 9: Exomiser優先順位付け</h3>
        <div style="background-color: #d6eaf8; padding: 15px; border-radius: 5px; margin-left: 20px;">
            HPO (ヒト表現型オントロジー) に基づく<br>
            遺伝子・バリアントのランキング
        </div>

        <h3>📈 Step 10-11: 追加解析</h3>
        <div style="background-color: #f5eef8; padding: 15px; border-radius: 5px; margin-left: 20px;">
            <b>CNVkit:</b> コピー数変異検出<br>
            <b>MultiQC:</b> 統合品質レポート生成
        </div>

        </div>
        """)
        layout.addWidget(browser)
        return widget

    def create_variant_calling_tab(self):
        """バリアントコールタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        browser = QTextBrowser()
        browser.setStyleSheet("font-size: 14px;")
        browser.setHtml("""
        <h2 style="color: #1a8535;">バリアントコール詳細</h2>

        <h3 style="color: #e67e22;">🤖 DeepVariant</h3>
        <div style="background-color: #fef9e7; padding: 20px; border-radius: 10px; margin-bottom: 20px;">
            <p><b>開発:</b> Google Health / Verily Life Sciences</p>
            <p><b>手法:</b> 深層学習 (CNN) ベースのバリアントコーラー</p>

            <h4>特徴:</h4>
            <ul>
                <li>画像認識技術を応用 - リードのパイルアップを画像として処理</li>
                <li>SNV（一塩基多型）の検出精度が非常に高い</li>
                <li>Indel（挿入・欠失）も高精度で検出</li>
                <li>FDA Truth Challenge V2 で最高精度を達成</li>
            </ul>

            <h4>処理モード:</h4>
            <table border="1" cellpadding="8" style="border-collapse: collapse;">
                <tr style="background-color: #f39c12; color: white;">
                    <th>モード</th><th>対象</th><th>特徴</th>
                </tr>
                <tr><td>WGS</td><td>全ゲノム</td><td>標準モデル</td></tr>
                <tr><td>WES</td><td>エクソーム</td><td>エクソン特化</td></tr>
                <tr><td>PACBIO</td><td>ロングリード</td><td>PacBio用最適化</td></tr>
            </table>
        </div>

        <h3 style="color: #595959;">🔬 GATK HaplotypeCaller</h3>
        <div style="background-color: #f2f3f4; padding: 20px; border-radius: 10px; margin-bottom: 20px;">
            <p><b>開発:</b> Broad Institute</p>
            <p><b>手法:</b> ローカルアセンブリ + ペア隠れマルコフモデル</p>

            <h4>特徴:</h4>
            <ul>
                <li>業界標準として広く使用</li>
                <li>高い再現性と安定性</li>
                <li>GVCF形式でジョイントコールに対応</li>
                <li>Best Practices パイプラインの中核</li>
            </ul>

            <h4>アルゴリズム:</h4>
            <ol>
                <li>アクティブリージョンの検出</li>
                <li>ローカルでのリードリアセンブリ</li>
                <li>ハプロタイプの構築</li>
                <li>ペアHMMによるリード尤度計算</li>
                <li>ジェノタイプ決定</li>
            </ol>
        </div>

        <h3 style="color: #1a8535;">🔃 デュアルコーラーの利点</h3>
        <div style="background-color: #d5f5e3; padding: 20px; border-radius: 10px;">
            <table border="0" cellpadding="10">
                <tr>
                    <td style="width: 50%;">
                        <h4>相補的検出</h4>
                        <ul>
                            <li>各コーラーの得意分野が異なる</li>
                            <li>一方が見逃すバリアントを他方が検出</li>
                            <li>総合的な検出感度が向上</li>
                        </ul>
                    </td>
                    <td style="width: 50%;">
                        <h4>信頼性向上</h4>
                        <ul>
                            <li>両方で検出 = 高信頼度</li>
                            <li>片方のみ = 要確認</li>
                            <li>偽陽性の削減</li>
                        </ul>
                    </td>
                </tr>
            </table>
        </div>
        """)
        layout.addWidget(browser)
        return widget

    def create_annotation_tab(self):
        """アノテーションタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        browser = QTextBrowser()
        browser.setStyleSheet("font-size: 14px;")
        browser.setHtml("""
        <h2 style="color: #1a8535;">アノテーション詳細</h2>

        <h3 style="color: #9b59b6;">🧪 VEP (Variant Effect Predictor)</h3>
        <div style="background-color: #f5eef8; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <p><b>開発:</b> Ensembl / EMBL-EBI</p>
            <p>バリアントの機能的影響を予測する標準ツール</p>

            <h4>アノテーション項目:</h4>
            <ul>
                <li><b>遺伝子・転写産物:</b> 影響を受ける遺伝子、転写産物ID</li>
                <li><b>バリアント効果:</b> missense, nonsense, frameshift, splice など</li>
                <li><b>アミノ酸変化:</b> p.Arg123Cys 形式</li>
                <li><b>HGVS表記:</b> 標準的な命名法</li>
                <li><b>影響度:</b> HIGH, MODERATE, LOW, MODIFIER</li>
            </ul>
        </div>

        <h3 style="color: #3498db;">📈 dbNSFP</h3>
        <div style="background-color: #d6eaf8; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <p><b>バージョン:</b> dbNSFP 5.3.1a</p>
            <p>非同義バリアントの包括的予測スコアデータベース</p>

            <h4>主要な予測スコア:</h4>
            <table border="1" cellpadding="8" style="border-collapse: collapse; width: 100%;">
                <tr style="background-color: #3498db; color: white;">
                    <th>スコア</th><th>説明</th><th>解釈</th>
                </tr>
                <tr><td><b>REVEL</b></td><td>メタ予測スコア</td><td>>0.75 病的可能性高</td></tr>
                <tr><td><b>CADD</b></td><td>保存性+機能統合</td><td>>20 有害の可能性</td></tr>
                <tr><td><b>AlphaMissense</b></td><td>AlphaFold2ベース</td><td>>0.564 病的可能性</td></tr>
                <tr><td><b>SpliceAI</b></td><td>スプライス予測</td><td>>0.5 スプライス影響</td></tr>
                <tr><td><b>MetaSVM/LR</b></td><td>機械学習メタ予測</td><td>D=病的予測</td></tr>
            </table>
        </div>

        <h3 style="color: #e74c3c;">🏥 臨床データベース</h3>
        <div style="background-color: #fadbd8; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <table border="0" cellpadding="10" style="width: 100%;">
                <tr>
                    <td style="background-color: white; border-radius: 5px; width: 50%;">
                        <h4>ClinVar</h4>
                        <ul>
                            <li>NCBIの臨床バリアントDB</li>
                            <li>Pathogenic/Likely pathogenic</li>
                            <li>疾患との関連情報</li>
                            <li>レビューステータス</li>
                        </ul>
                    </td>
                    <td style="background-color: white; border-radius: 5px; width: 50%;">
                        <h4>HGMD Professional</h4>
                        <ul>
                            <li>Human Gene Mutation DB</li>
                            <li>文献ベースの変異情報</li>
                            <li>DM (Disease causing)</li>
                            <li>※ライセンス必要</li>
                        </ul>
                    </td>
                </tr>
            </table>
        </div>

        <h3 style="color: #1a8535;">🌍 集団頻度データ</h3>
        <div style="background-color: #d5f5e3; padding: 20px; border-radius: 10px;">
            <ul>
                <li><b>gnomAD v4.1:</b> 約80万人の全ゲノム/エクソームデータ</li>
                <li><b>ToMMo:</b> 東北メディカル・メガバンク（日本人6万人）</li>
                <li><b>1000 Genomes:</b> 国際共同プロジェクト</li>
            </ul>
            <p style="color: #595959;">稀少疾患解析では AF < 1% のバリアントに注目</p>
        </div>
        """)
        layout.addWidget(browser)
        return widget

    def create_analysis_tab(self):
        """解析モジュールタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        browser = QTextBrowser()
        browser.setStyleSheet("font-size: 14px;")
        browser.setHtml("""
        <h2 style="color: #1a8535;">拡張解析モジュール</h2>

        <h3 style="color: #e67e22;">🔄 ExpansionHunter (リピート伸長解析)</h3>
        <div style="background-color: #fef9e7; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <p>40以上のリピート伸長疾患を検出</p>

            <h4>対象疾患例:</h4>
            <table border="1" cellpadding="8" style="border-collapse: collapse; width: 100%;">
                <tr style="background-color: #f39c12; color: white;">
                    <th>疾患</th><th>遺伝子</th><th>リピート</th><th>正常/異常</th>
                </tr>
                <tr><td>Huntington病</td><td>HTT</td><td>CAG</td><td>&lt;36 / &gt;40</td></tr>
                <tr><td>脆弱X症候群</td><td>FMR1</td><td>CGG</td><td>&lt;55 / &gt;200</td></tr>
                <tr><td>Friedreich失調症</td><td>FXN</td><td>GAA</td><td>&lt;33 / &gt;66</td></tr>
                <tr><td>筋強直性ジストロフィー</td><td>DMPK</td><td>CTG</td><td>&lt;37 / &gt;50</td></tr>
                <tr><td>ALS/FTD</td><td>C9orf72</td><td>GGGGCC</td><td>&lt;30 / &gt;30</td></tr>
            </table>
        </div>

        <h3 style="color: #9b59b6;">📈 CNV解析</h3>
        <div style="background-color: #f5eef8; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <h4>CNVkit</h4>
            <ul>
                <li>コピー数変異（欠失・重複）の検出</li>
                <li>WGS/WES両対応</li>
                <li>ログ比とセグメンテーション</li>
            </ul>

            <h4>GATK gCNV</h4>
            <ul>
                <li>集団ベースのCNV正規化</li>
                <li>HMMベースのセグメンテーション</li>
                <li>高精度なCNV検出</li>
            </ul>
        </div>

        <h3 style="color: #3498db;">🧫 Mosaic Detection (体細胞モザイク)</h3>
        <div style="background-color: #d6eaf8; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <ul>
                <li>低アリル頻度 (1-30%) の変異を検出</li>
                <li>発達障害・神経疾患に重要</li>
                <li>体細胞変異と生殖細胞変異の区別</li>
            </ul>
        </div>

        <h3 style="color: #e74c3c;">🔴 mtDNA解析 (ミトコンドリア)</h3>
        <div style="background-color: #fadbd8; padding: 20px; border-radius: 10px; margin-bottom: 15px;">
            <ul>
                <li>ミトコンドリアゲノムの変異検出</li>
                <li>ヘテロプラスミー（変異割合）の定量</li>
                <li>ミトコンドリア病の診断支援</li>
            </ul>
        </div>

        <h3 style="color: #1a8535;">👨‍👩‍👧 Slivar継承解析</h3>
        <div style="background-color: #d5f5e3; padding: 20px; border-radius: 10px;">
            <h4>検出パターン:</h4>
            <table border="1" cellpadding="8" style="border-collapse: collapse; width: 100%;">
                <tr style="background-color: #1a8535; color: white;">
                    <th>パターン</th><th>説明</th><th>臨床的意義</th>
                </tr>
                <tr>
                    <td><b>de novo</b></td>
                    <td>両親になく子供にある</td>
                    <td>発達障害、先天異常</td>
                </tr>
                <tr>
                    <td><b>Compound Het</b></td>
                    <td>異なるアレルを両親から継承</td>
                    <td>常染色体劣性遺伝</td>
                </tr>
                <tr>
                    <td><b>Homozygous</b></td>
                    <td>両親がキャリア、子がホモ</td>
                    <td>常染色体劣性遺伝</td>
                </tr>
                <tr>
                    <td><b>X-linked</b></td>
                    <td>母がキャリア、息子が発症</td>
                    <td>X連鎖劣性遺伝</td>
                </tr>
            </table>
        </div>
        """)
        layout.addWidget(browser)
        return widget

    def create_filter_settings_tab(self):
        """Filter Settings タブ - パース解析・病原性フィルター設定"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # サブタブウィジェット
        filter_tabs = QTabWidget()
        filter_tabs.setStyleSheet("""
            QTabWidget::pane { border: 1px solid #3498db; border-radius: 3px; }
            QTabBar::tab { padding: 8px 16px; font-weight: bold; background-color: #ecf0f1; }
            QTabBar::tab:selected { background-color: #3498db; color: white; }
        """)

        # ========================================
        # サブタブ1: Parse Settings (パース解析設定)
        # ========================================
        parse_tab = QWidget()
        parse_layout = QVBoxLayout()

        # パース方法選択グループ
        parse_method_group = QGroupBox("VEPパース方法")
        parse_method_layout = QGridLayout()

        parse_method_layout.addWidget(QLabel("Parse Method:"), 0, 0)
        self.filter_parse_method_combo = QComboBox()
        self.filter_parse_method_combo.addItem("split-vep (推奨・高速)", "split-vep")
        self.filter_parse_method_combo.addItem("pysam (互換性重視)", "pysam")
        self.filter_parse_method_combo.addItem("hybrid (中間)", "hybrid")
        self.filter_parse_method_combo.setToolTip(
            "VEPアノテーションのパース方法:\n"
            "・split-vep: bcftools +split-vepを使用（数値フィルタリングが正確・高速）\n"
            "・pysam: pysamでCSQをパース（最も互換性が高い）\n"
            "・hybrid: bcftools+grep → pysam（中間的なアプローチ）"
        )
        parse_method_layout.addWidget(self.filter_parse_method_combo, 0, 1, 1, 2)

        # パース方法の説明
        parse_desc = QLabel(
            "split-vep: bcftools +split-vep を使用。数値フィルタリングが正確で高速。\n"
            "pysam: Python pysamでCSQをパース。最も互換性が高い。\n"
            "hybrid: bcftools+grep で候補抽出 → pysamで正確パース。"
        )
        parse_desc.setStyleSheet("color: #595959; font-size: 10px;")
        parse_method_layout.addWidget(parse_desc, 1, 0, 1, 3)

        parse_method_group.setLayout(parse_method_layout)
        parse_layout.addWidget(parse_method_group)

        parse_layout.addStretch()
        parse_tab.setLayout(parse_layout)
        filter_tabs.addTab(parse_tab, "Parse Settings")

        # ========================================
        # サブタブ2: Pathogenicity Filter (病原性フィルター)
        # ========================================
        pathogenic_tab = QWidget()
        pathogenic_layout = QVBoxLayout()

        # 病原性フィルター選択
        filter_group = QGroupBox("高ダメージバリアント抽出フィルター")
        filter_grid = QGridLayout()

        self.filter_tab_clinvar_plp_cb = QCheckBox("ClinVar P/LP")
        self.filter_tab_clinvar_plp_cb.setChecked(True)
        self.filter_tab_clinvar_plp_cb.setToolTip("ClinVar Pathogenic/Likely Pathogenic バリアントを抽出")
        filter_grid.addWidget(self.filter_tab_clinvar_plp_cb, 0, 0)

        self.filter_tab_hgmd_dm_cb = QCheckBox("HGMD DM")
        self.filter_tab_hgmd_dm_cb.setChecked(True)
        self.filter_tab_hgmd_dm_cb.setToolTip("HGMD Disease-causing Mutation バリアントを抽出")
        filter_grid.addWidget(self.filter_tab_hgmd_dm_cb, 0, 1)

        self.filter_tab_alphamissense_cb = QCheckBox("AlphaMissense")
        self.filter_tab_alphamissense_cb.setChecked(True)
        self.filter_tab_alphamissense_cb.setToolTip("AlphaMissense pathogenic予測バリアントを抽出")
        filter_grid.addWidget(self.filter_tab_alphamissense_cb, 0, 2)

        self.filter_tab_spliceai_cb = QCheckBox("SpliceAI")
        self.filter_tab_spliceai_cb.setChecked(True)
        self.filter_tab_spliceai_cb.setToolTip("SpliceAI高スコアバリアントを抽出")
        filter_grid.addWidget(self.filter_tab_spliceai_cb, 1, 0)

        self.filter_tab_popeve_cb = QCheckBox("PopEVE")
        self.filter_tab_popeve_cb.setChecked(False)
        self.filter_tab_popeve_cb.setToolTip("PopEVE (Population-aware EVE) スコアでフィルタリング\n※実験的機能")
        filter_grid.addWidget(self.filter_tab_popeve_cb, 1, 1)

        self.filter_tab_revel_cb = QCheckBox("REVEL")
        self.filter_tab_revel_cb.setChecked(True)
        self.filter_tab_revel_cb.setToolTip("REVEL高スコアバリアントを抽出")
        filter_grid.addWidget(self.filter_tab_revel_cb, 1, 2)

        self.filter_tab_cadd_cb = QCheckBox("CADD")
        self.filter_tab_cadd_cb.setChecked(True)
        self.filter_tab_cadd_cb.setToolTip("CADD高スコアバリアントを抽出")
        filter_grid.addWidget(self.filter_tab_cadd_cb, 2, 0)

        filter_group.setLayout(filter_grid)
        pathogenic_layout.addWidget(filter_group)

        # 閾値設定
        threshold_group = QGroupBox("スコア閾値設定")
        threshold_grid = QGridLayout()

        # SpliceAI閾値
        threshold_grid.addWidget(QLabel("SpliceAI:"), 0, 0)
        self.filter_tab_spliceai_threshold_spin = QDoubleSpinBox()
        self.filter_tab_spliceai_threshold_spin.setRange(0.0, 1.0)
        self.filter_tab_spliceai_threshold_spin.setValue(0.5)
        self.filter_tab_spliceai_threshold_spin.setDecimals(2)
        self.filter_tab_spliceai_threshold_spin.setSingleStep(0.05)
        self.filter_tab_spliceai_threshold_spin.setToolTip("SpliceAIスコア閾値 (>=)\nデフォルト: 0.5")
        threshold_grid.addWidget(self.filter_tab_spliceai_threshold_spin, 0, 1)

        # AlphaMissense閾値
        threshold_grid.addWidget(QLabel("AlphaMissense:"), 0, 2)
        self.filter_tab_alphamissense_threshold_spin = QDoubleSpinBox()
        self.filter_tab_alphamissense_threshold_spin.setRange(0.0, 1.0)
        self.filter_tab_alphamissense_threshold_spin.setValue(0.9)
        self.filter_tab_alphamissense_threshold_spin.setDecimals(2)
        self.filter_tab_alphamissense_threshold_spin.setSingleStep(0.05)
        self.filter_tab_alphamissense_threshold_spin.setToolTip("AlphaMissenseスコア閾値 (>=)\nデフォルト: 0.9")
        threshold_grid.addWidget(self.filter_tab_alphamissense_threshold_spin, 0, 3)

        # REVEL閾値
        threshold_grid.addWidget(QLabel("REVEL:"), 1, 0)
        self.filter_tab_revel_threshold_spin = QDoubleSpinBox()
        self.filter_tab_revel_threshold_spin.setRange(0.0, 1.0)
        self.filter_tab_revel_threshold_spin.setValue(0.5)
        self.filter_tab_revel_threshold_spin.setDecimals(2)
        self.filter_tab_revel_threshold_spin.setSingleStep(0.05)
        self.filter_tab_revel_threshold_spin.setToolTip("REVELスコア閾値 (>=)\nデフォルト: 0.5")
        threshold_grid.addWidget(self.filter_tab_revel_threshold_spin, 1, 1)

        # CADD閾値
        threshold_grid.addWidget(QLabel("CADD:"), 1, 2)
        self.filter_tab_cadd_threshold_spin = QDoubleSpinBox()
        self.filter_tab_cadd_threshold_spin.setRange(0.0, 50.0)
        self.filter_tab_cadd_threshold_spin.setValue(20.0)
        self.filter_tab_cadd_threshold_spin.setDecimals(1)
        self.filter_tab_cadd_threshold_spin.setSingleStep(1.0)
        self.filter_tab_cadd_threshold_spin.setToolTip("CADD Phredスコア閾値 (>=)\nデフォルト: 20")
        threshold_grid.addWidget(self.filter_tab_cadd_threshold_spin, 1, 3)

        # PopEVE閾値
        threshold_grid.addWidget(QLabel("PopEVE:"), 2, 0)
        self.filter_tab_popeve_threshold_spin = QDoubleSpinBox()
        self.filter_tab_popeve_threshold_spin.setRange(0.0, 1.0)
        self.filter_tab_popeve_threshold_spin.setValue(0.5)
        self.filter_tab_popeve_threshold_spin.setDecimals(2)
        self.filter_tab_popeve_threshold_spin.setSingleStep(0.05)
        self.filter_tab_popeve_threshold_spin.setToolTip("PopEVEスコア閾値 (>=)\nデフォルト: 0.5")
        threshold_grid.addWidget(self.filter_tab_popeve_threshold_spin, 2, 1)

        threshold_group.setLayout(threshold_grid)
        pathogenic_layout.addWidget(threshold_group)

        pathogenic_layout.addStretch()
        pathogenic_tab.setLayout(pathogenic_layout)
        filter_tabs.addTab(pathogenic_tab, "Pathogenicity Filter")

        # ========================================
        # サブタブ3: Quality Filter (品質フィルター)
        # ========================================
        quality_tab = QWidget()
        quality_layout = QGridLayout()

        quality_layout.addWidget(QLabel("Min DP (深度):"), 0, 0)
        self.filter_tab_dp_min_spin = QSpinBox()
        self.filter_tab_dp_min_spin.setRange(0, 100)
        self.filter_tab_dp_min_spin.setValue(10)
        self.filter_tab_dp_min_spin.setToolTip("最小深度フィルター")
        quality_layout.addWidget(self.filter_tab_dp_min_spin, 0, 1)

        quality_layout.addWidget(QLabel("Min GQ (品質):"), 0, 2)
        self.filter_tab_gq_min_spin = QSpinBox()
        self.filter_tab_gq_min_spin.setRange(0, 99)
        self.filter_tab_gq_min_spin.setValue(20)
        self.filter_tab_gq_min_spin.setToolTip("最小遺伝子型品質フィルター")
        quality_layout.addWidget(self.filter_tab_gq_min_spin, 0, 3)

        quality_layout.addWidget(QLabel("Max AF (%):"), 1, 0)
        self.filter_tab_af_max_spin = QDoubleSpinBox()
        self.filter_tab_af_max_spin.setRange(0.0, 100.0)
        self.filter_tab_af_max_spin.setValue(1.0)
        self.filter_tab_af_max_spin.setDecimals(2)
        self.filter_tab_af_max_spin.setToolTip("最大アレル頻度フィルター")
        quality_layout.addWidget(self.filter_tab_af_max_spin, 1, 1)

        # ── GATK Hard Filter (Best Practices) ──
        # DeepVariant vs GATK フィルタリングの違い説明
        gatk_hf_label = QLabel(
            "<b>GATK Hard Filter</b> (GATKパスのみ適用)"
        )
        gatk_hf_label.setStyleSheet("color: #8e44ad; font-size: 12px; margin-top: 10px;")
        quality_layout.addWidget(gatk_hf_label, 2, 0, 1, 4)

        gatk_diff_label = QLabel(
            "<span style='color:#e74c3c;'>DeepVariant:</span> ML品質モデル内蔵→Hard Filter不要 | "
            "<span style='color:#8e44ad;'>GATK HC:</span> QD/FS/SOR/MQ等のBest Practicesフィルター必須"
        )
        gatk_diff_label.setStyleSheet("color: #595959; font-size: 10px;")
        gatk_diff_label.setWordWrap(True)
        quality_layout.addWidget(gatk_diff_label, 3, 0, 1, 4)

        self.filter_tab_gatk_hf_check = QCheckBox("GATK Hard Filter 有効")
        self.filter_tab_gatk_hf_check.setChecked(True)
        self.filter_tab_gatk_hf_check.setToolTip(
            "GATK Best Practices推奨のサイトレベル品質フィルター\n"
            "SNP: QD<2, FS>60, SOR>3, MQ<40, MQRankSum<-12.5, ReadPosRankSum<-8\n"
            "Indel: QD<2, FS>200, SOR>10, ReadPosRankSum<-20"
        )
        quality_layout.addWidget(self.filter_tab_gatk_hf_check, 4, 0, 1, 2)

        quality_tab.setLayout(quality_layout)
        filter_tabs.addTab(quality_tab, "Quality Filter")

        layout.addWidget(filter_tabs)
        return widget

    def create_output_tab(self):
        """出力ファイルタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        browser = QTextBrowser()
        browser.setStyleSheet("font-size: 14px;")
        browser.setHtml("""
        <h2 style="color: #1a8535;">出力ファイル一覧</h2>

        <h3 style="color: #3498db;">📁 ディレクトリ構造</h3>
        <pre style="background-color: #2c3e50; color: #ecf0f1; padding: 15px; border-radius: 5px;">
output_dir/
├── bam/
│   ├── proband.bam          # アライメント済みBAM
│   ├── father.bam
│   └── mother.bam
├── vcf/
│   ├── deepvariant/
│   │   └── trio.joint.vcf.gz    # DeepVariant結果
│   ├── gatk/
│   │   └── trio.joint.vcf.gz    # GATK結果
│   └── filtered/
│       └── trio.filtered.vcf.gz # フィルタ後
├── annotation/
│   ├── trio.vep.vcf.gz          # VEPアノテーション済み
│   └── trio.vep.tsv             # TSV形式出力
├── slivar/
│   ├── de_novo.vcf.gz           # de novo変異
│   ├── compound_het.vcf.gz      # 複合ヘテロ
│   └── homozygous.vcf.gz        # ホモ接合
├── exomiser/
│   ├── exomiser_results.html    # HTMLレポート
│   └── exomiser_results.tsv     # TSV結果
├── cnv/
│   ├── cnvkit/                  # CNVkit結果
│   └── gatk_gcnv/               # GATK gCNV結果
├── expansion/
│   └── expansion_hunter.vcf     # リピート伸長結果
├── qc/
│   ├── fastqc/                  # FastQCレポート
│   └── multiqc_report.html      # 統合QCレポート
└── logs/
    └── pipeline.log             # 実行ログ
        </pre>

        <h3 style="color: #e67e22;">📈 主要出力ファイル</h3>
        <table border="1" cellpadding="10" style="border-collapse: collapse; width: 100%;">
            <tr style="background-color: #e67e22; color: white;">
                <th>ファイル</th><th>形式</th><th>内容</th>
            </tr>
            <tr>
                <td>trio.vep.vcf.gz</td>
                <td>VCF</td>
                <td>全アノテーション付きバリアント</td>
            </tr>
            <tr>
                <td>trio.vep.tsv</td>
                <td>TSV</td>
                <td>Excel/スプレッドシート用</td>
            </tr>
            <tr>
                <td>de_novo.vcf.gz</td>
                <td>VCF</td>
                <td>de novo変異候補</td>
            </tr>
            <tr>
                <td>exomiser_results.html</td>
                <td>HTML</td>
                <td>優先順位付けレポート</td>
            </tr>
            <tr>
                <td>multiqc_report.html</td>
                <td>HTML</td>
                <td>統合品質レポート</td>
            </tr>
        </table>

        <h3 style="color: #9b59b6;">📝 TSV出力フィールド例</h3>
        <div style="background-color: #f5eef8; padding: 15px; border-radius: 10px;">
            <code>
            CHROM, POS, REF, ALT, GENE, CONSEQUENCE, IMPACT,<br>
            HGVS_C, HGVS_P, REVEL, CADD, AlphaMissense, SpliceAI,<br>
            ClinVar_CLNSIG, gnomAD_AF, INHERITANCE_PATTERN, ...
            </code>
        </div>
        """)
        layout.addWidget(browser)
        return widget


#===============================================================================
#                     VEPプリセット詳細ダイアログ
#===============================================================================

class VEPPresetDetailDialog(QDialog):
    """VEPプリセットの詳細説明ダイアログ（大画面版）"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("VEP Annotation Presets - 詳細比較")
        self.setMinimumSize(1400, 900)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # タイトル
        title = QLabel("VEP dbNSFP Annotation Presets")
        title.setFont(QFont("Arial", 22, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #9b59b6; margin: 10px;")
        layout.addWidget(title)

        # 比較表
        browser = QTextBrowser()
        browser.setStyleSheet("font-size: 14px; line-height: 1.5;")
        browser.setHtml("""
        <style>
            table { width: 100%; border-collapse: collapse; margin: 10px 0; }
            th, td { border: 1px solid #bdc3c7; padding: 12px; text-align: left; }
            th { background-color: #34495e; color: white; }
            .minimal { background-color: #d5f5e3; }
            .standard { background-color: #d6eaf8; }
            .comprehensive { background-color: #f5eef8; }
            .section-header { background-color: #ecf0f1; font-weight: bold; }
            .check { color: #1a8535; font-weight: bold; }
            .cross { color: #e74c3c; }
        </style>

        <h2 style="text-align: center;">プリセット比較表</h2>

        <table>
            <tr>
                <th style="width: 25%;">カテゴリ</th>
                <th style="width: 25%; background-color: #1a8535;">MINIMAL<br>(最速)</th>
                <th style="width: 25%; background-color: #3498db;">STANDARD<br>(推奨)</th>
                <th style="width: 25%; background-color: #9b59b6;">COMPREHENSIVE<br>(最詳細)</th>
            </tr>
            <tr>
                <td><b>バリアントフィールド数</b></td>
                <td class="minimal"><b>12</b></td>
                <td class="standard"><b>80</b></td>
                <td class="comprehensive"><b>501</b></td>
            </tr>
            <tr>
                <td><b>遺伝子フィールド数</b></td>
                <td class="minimal"><b>8</b></td>
                <td class="standard"><b>51</b></td>
                <td class="comprehensive"><b>149</b></td>
            </tr>
            <tr>
                <td><b>処理時間 (WGS Trio)</b></td>
                <td class="minimal">~15-20分</td>
                <td class="standard">~30-45分</td>
                <td class="comprehensive">~60-90分</td>
            </tr>
            <tr>
                <td><b>出力ファイルサイズ</b></td>
                <td class="minimal">小 (~500MB)</td>
                <td class="standard">中 (~2GB)</td>
                <td class="comprehensive">大 (~5GB)</td>
            </tr>
        </table>

        <h2 style="color: #1a8535;">MINIMAL プリセット詳細</h2>
        <div style="background-color: #d5f5e3; padding: 20px; border-radius: 10px; margin-bottom: 20px;">
            <p><b>用途:</b> 初期スクリーニング、高速解析、ディスク容量節約</p>

            <h4>バリアントフィールド (12項目):</h4>
            <table>
                <tr class="section-header"><td colspan="2">ClinVar</td></tr>
                <tr><td>clinvar_clnsig</td><td>臨床的意義 (Pathogenic等)</td></tr>
                <tr><td>clinvar_trait</td><td>関連疾患名</td></tr>

                <tr class="section-header"><td colspan="2">病原性予測スコア</td></tr>
                <tr><td>REVEL_score</td><td>メタ予測スコア (0-1)</td></tr>
                <tr><td>CADD_phred</td><td>CADD Phredスコア</td></tr>
                <tr><td>AlphaMissense_pred/score</td><td>AlphaFold2ベース予測</td></tr>

                <tr class="section-header"><td colspan="2">機能予測</td></tr>
                <tr><td>SIFT_pred</td><td>T=tolerated, D=damaging</td></tr>
                <tr><td>Polyphen2_HDIV_pred</td><td>D=probably damaging</td></tr>
                <tr><td>MutationTaster_pred</td><td>D=disease causing</td></tr>

                <tr class="section-header"><td colspan="2">集団頻度</td></tr>
                <tr><td>gnomAD41_AF</td><td>全体アリル頻度</td></tr>
                <tr><td>gnomAD41_POPMAX_AF</td><td>最大集団頻度</td></tr>
                <tr><td>gnomAD41_nhomalt</td><td>ホモ接合体数</td></tr>
            </table>

            <h4>遺伝子フィールド (8項目):</h4>
            <ul>
                <li>gnomAD_pLI, LOEUF - 機能喪失不耐性</li>
                <li>OMIM_id, OMIM_phenotype - 疾患情報</li>
                <li>Essential_gene - 必須遺伝子フラグ</li>
            </ul>
        </div>

        <h2 style="color: #3498db;">STANDARD プリセット詳細 (推奨)</h2>
        <div style="background-color: #d6eaf8; padding: 20px; border-radius: 10px; margin-bottom: 20px;">
            <p><b>用途:</b> 臨床解析、研究用途、バランス重視</p>

            <h4>MINIMALの全項目に加えて:</h4>

            <h4>追加の病原性予測スコア (18種):</h4>
            <table>
                <tr>
                    <td>REVEL, CADD, AlphaMissense</td>
                    <td>主要メタスコア</td>
                </tr>
                <tr>
                    <td>MVP, popEVE, MutPred2</td>
                    <td>最新予測モデル</td>
                </tr>
                <tr>
                    <td>BayesDel, MetaRNN, ClinPred</td>
                    <td>機械学習ベース</td>
                </tr>
                <tr>
                    <td>VEST4, MetaSVM, MetaLR</td>
                    <td>アンサンブル予測</td>
                </tr>
                <tr>
                    <td>M-CAP, MPC, PrimateAI</td>
                    <td>特殊用途予測</td>
                </tr>
                <tr>
                    <td>DEOGEN2, ESM1b</td>
                    <td>構造ベース予測</td>
                </tr>
            </table>

            <h4>追加の集団頻度データ:</h4>
            <ul>
                <li>gnomAD4.1 全集団詳細 (AFR, AMR, ASJ, EAS, FIN, NFE, SAS)</li>
                <li>RegeneronME - 中東集団</li>
                <li>AllofUs - NIH多様性コホート</li>
            </ul>

            <h4>保存性スコア:</h4>
            <ul>
                <li>GERP++_RS - 進化的保存性</li>
                <li>phyloP100way - 系統発生保存性</li>
                <li>phastCons100way - 保存領域スコア</li>
            </ul>

            <h4>遺伝子レベル情報 (51項目):</h4>
            <ul>
                <li>gnomAD constraint (pLI, LOEUF, mis_z)</li>
                <li>OMIM完全情報、Orphanet</li>
                <li>HPO (Human Phenotype Ontology) 関連</li>
                <li>Gene Ontology (GO) 基本情報</li>
                <li>疾患説明テキスト</li>
            </ul>
        </div>

        <h2 style="color: #9b59b6;">COMPREHENSIVE プリセット詳細</h2>
        <div style="background-color: #f5eef8; padding: 20px; border-radius: 10px; margin-bottom: 20px;">
            <p><b>用途:</b> 網羅的研究、新規変異発見、詳細解析</p>

            <h4>STANDARDの全項目に加えて:</h4>

            <h4>追加予測スコア:</h4>
            <ul>
                <li>fathmm-XF, DANN, Eigen - 追加機能予測</li>
                <li>LINSIGHT, FATHMM - 非コード領域対応</li>
                <li>LRT, MutationAssessor - レガシー予測</li>
                <li>全Polyphen2バリエーション</li>
            </ul>

            <h4>詳細集団頻度:</h4>
            <ul>
                <li>UK10K, TOPMED - 追加コホート</li>
                <li>全gnomAD詳細統計</li>
                <li>ALFA (dbGaP) データ</li>
            </ul>

            <h4>詳細遺伝子情報 (149項目):</h4>
            <ul>
                <li>ZFIN - ゼブラフィッシュ表現型</li>
                <li>HPA - Human Protein Atlas 発現</li>
                <li>GO詳細 (全オントロジー)</li>
                <li>Pathway詳細 (KEGG, Reactome)</li>
                <li>タンパク質ドメイン完全情報</li>
                <li>組織特異的発現 (GTEx)</li>
            </ul>
        </div>

        <h2 style="color: #e67e22;">推奨プリセット選択ガイド</h2>
        <table>
            <tr style="background-color: #1a8535; color: white;">
                <th>シナリオ</th>
                <th>推奨</th>
                <th>理由</th>
            </tr>
            <tr>
                <td>臨床診断 (ルーチン)</td>
                <td><b>STANDARD</b></td>
                <td>必要十分な情報量とバランス</td>
            </tr>
            <tr>
                <td>緊急解析</td>
                <td><b>MINIMAL</b></td>
                <td>最速で主要情報を取得</td>
            </tr>
            <tr>
                <td>研究プロジェクト</td>
                <td><b>COMPREHENSIVE</b></td>
                <td>全情報で詳細解析</td>
            </tr>
            <tr>
                <td>新規変異探索</td>
                <td><b>COMPREHENSIVE</b></td>
                <td>多角的評価が必要</td>
            </tr>
            <tr>
                <td>バッチ処理 (多数サンプル)</td>
                <td><b>MINIMAL → STANDARD</b></td>
                <td>候補絞り込み後に詳細化</td>
            </tr>
        </table>
        """)
        layout.addWidget(browser)

        # 閉じるボタン
        close_btn = QPushButton("閉じる")
        close_btn.setStyleSheet("""
            QPushButton {
                background-color: #9b59b6;
                color: white;
                font-weight: bold;
                padding: 12px 50px;
                border-radius: 5px;
                font-size: 14px;
            }
            QPushButton:hover { background-color: #8e44ad; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        close_btn.clicked.connect(self.accept)
        layout.addWidget(close_btn, alignment=Qt.AlignCenter)


class PipelineWorker(QThread):
    """パイプライン実行用のワーカースレッド"""
    output_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(int)
    progress_signal = pyqtSignal(int)

    def __init__(self, config_file, script_path):
        super().__init__()
        self.config_file = config_file
        self.script_path = script_path
        self.process = None
        self._process_lock = threading.Lock()
        self._stop_event = threading.Event()

    def run(self):
        """パイプラインを実行"""
        try:
            self.process = subprocess.Popen(
                ['bash', self.script_path, self.config_file],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                start_new_session=True
            )

            step_count = 0
            for line in iter(self.process.stdout.readline, ''):
                if self._stop_event.is_set():
                    break
                self.output_signal.emit(line.rstrip())

                # ステップ進捗を検出
                if 'Step' in line and 'completed' in line.lower():
                    step_count += 1
                    progress = min(step_count * 9, 100)  # 約11ステップ
                    self.progress_signal.emit(progress)

            self.process.wait()
            self.finished_signal.emit(self.process.returncode)

        except Exception as e:
            self.output_signal.emit(f"Error: {str(e)}")
            self.finished_signal.emit(1)

    def stop(self):
        """実行を停止"""
        self._stop_event.set()
        with self._process_lock:
            if self.process and self.process.poll() is None:
                try:
                    os.killpg(os.getpgid(self.process.pid), signal.SIGTERM)
                except (ProcessLookupError, OSError):
                    pass
        # ロック外でwait（デッドロック防止）
        if self.process:
            try:
                self.process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                with self._process_lock:
                    if self.process and self.process.poll() is None:
                        try:
                            os.killpg(os.getpgid(self.process.pid), signal.SIGKILL)
                        except (ProcessLookupError, OSError):
                            pass


class SampleInputWidget(QGroupBox):
    """サンプル入力用のウィジェット（自動入力対応）"""

    def __init__(self, title, sample_type):
        super().__init__(title)
        self.sample_type = sample_type
        self.setup_ui()

    def setup_ui(self):
        layout = QGridLayout()

        # サンプルID
        layout.addWidget(QLabel("Sample ID:"), 0, 0)
        self.id_edit = QLineEdit()
        self.id_edit.setPlaceholderText(f"Enter {self.sample_type} ID (auto-detected from FASTQ)")
        layout.addWidget(self.id_edit, 0, 1, 1, 2)

        # FASTQ R1
        layout.addWidget(QLabel("FASTQ R1:"), 1, 0)
        self.r1_edit = QLineEdit()
        self.r1_edit.setPlaceholderText("Select R1 FASTQ file (R2 auto-detected)")
        layout.addWidget(self.r1_edit, 1, 1)
        self.r1_btn = QPushButton("Browse...")
        self.r1_btn.clicked.connect(self.browse_r1_file)
        layout.addWidget(self.r1_btn, 1, 2)

        # FASTQ R2
        layout.addWidget(QLabel("FASTQ R2:"), 2, 0)
        self.r2_edit = QLineEdit()
        self.r2_edit.setPlaceholderText("Select R2 FASTQ file")
        layout.addWidget(self.r2_edit, 2, 1)
        self.r2_btn = QPushButton("Browse...")
        self.r2_btn.clicked.connect(lambda: self.browse_file(self.r2_edit))
        layout.addWidget(self.r2_btn, 2, 2)

        self.setLayout(layout)

    def browse_r1_file(self):
        """R1ファイル選択 - 自動でR2とSample IDを検出"""
        start_dir = "/data"
        if self.r1_edit.text():
            start_dir = os.path.dirname(self.r1_edit.text())
        dialog = QFileDialog(self, f"Select R1 FASTQ file for {self.sample_type}", start_dir)
        dialog.setNameFilter("FASTQ files (*.fastq.gz *.fq.gz *.fastq *.fq);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            file_path = files[0] if files else None
        else:
            file_path = None
        if file_path:
            self.r1_edit.setText(file_path)
            # R2を自動検出
            r2_path = self.auto_detect_r2(file_path)
            if r2_path and os.path.exists(r2_path):
                self.r2_edit.setText(r2_path)
            # Sample IDを自動検出
            if not self.id_edit.text().strip():
                sample_id = self.auto_detect_sample_id(file_path)
                if sample_id:
                    self.id_edit.setText(sample_id)

    def auto_detect_r2(self, r1_path):
        """R1パスからR2パスを自動検出"""
        import re
        # 様々なR1/R2パターンに対応
        patterns = [
            (r'_R1_', '_R2_'),
            (r'_R1\.', '_R2.'),
            (r'_1\.', '_2.'),
            (r'\.R1\.', '.R2.'),
            (r'_r1_', '_r2_'),
            (r'_r1\.', '_r2.'),
            (r'\.r1\.', '.r2.'),
            (r'_1_', '_2_'),
        ]
        for pattern, replacement in patterns:
            r2_path = re.sub(pattern, replacement, r1_path)
            if r2_path != r1_path:
                return r2_path
        return None

    def auto_detect_sample_id(self, fastq_path):
        """FASTQファイル名からサンプルIDを自動検出"""
        import re
        basename = os.path.basename(fastq_path)
        # 拡張子を除去
        name = re.sub(r'\.fastq\.gz$|\.fq\.gz$|\.fastq$|\.fq$', '', basename, flags=re.IGNORECASE)
        # R1/R2インジケータを除去
        name = re.sub(r'[-_]?R?[12]$', '', name, flags=re.IGNORECASE)
        name = re.sub(r'_R[12]_.*$', '', name, flags=re.IGNORECASE)
        name = re.sub(r'_[12]_.*$', '', name, flags=re.IGNORECASE)
        # レーン情報などを除去 (例: _L001)
        name = re.sub(r'_L\d+$', '', name, flags=re.IGNORECASE)
        return name.strip('_-') if name else None

    def browse_file(self, line_edit):
        """ファイル選択ダイアログ"""
        start_dir = "/data"
        if line_edit.text():
            start_dir = os.path.dirname(line_edit.text())
        dialog = QFileDialog(self, f"Select FASTQ file for {self.sample_type}", start_dir)
        dialog.setNameFilter("FASTQ files (*.fastq.gz *.fq.gz *.fastq *.fq);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                line_edit.setText(files[0])

    def get_data(self):
        """入力データを取得"""
        return {
            'id': self.id_edit.text().strip(),
            'r1': self.r1_edit.text().strip(),
            'r2': self.r2_edit.text().strip()
        }

    def is_valid(self):
        """入力が有効かチェック"""
        data = self.get_data()
        return all([data['id'], data['r1'], data['r2']])


class TrioPipelineGUI(QMainWindow):
    """Trio Analysis Pipeline v6 GUI メインウィンドウ"""

    # パイプラインステップ定義（Resume用）
    PIPELINE_STEPS = [
        ("", "Start from beginning"),
        ("1a", "Step 1a: FastQC (raw)"),
        ("1b", "Step 1b: fastp QC"),
        ("1c", "Step 1c: FastQC (clean)"),
        ("2", "Step 2: BAM creation (fq2bam)"),
        ("3dv", "Step 3-DV: DeepVariant calling"),
        ("4dv", "Step 4-DV: GLnexus joint genotyping"),
        ("3gatk", "Step 3-GATK: HaplotypeCaller"),
        ("4gatk", "Step 4-GATK: Joint genotyping"),
        ("5", "Step 5: Quality filtering"),
        ("6", "Step 6: VEP annotation"),
        ("7", "Step 7: AF filtering"),
        ("8", "Step 8: Slivar inheritance"),
        ("9", "Step 9: Exomiser"),
        ("10", "Step 10: CNVkit"),
        ("11", "Step 11: MultiQC"),
    ]

    # VEPアノテーションプリセット
    VEP_PRESETS = [
        ("COMPREHENSIVE", "COMPREHENSIVE (推奨) - 501 variant + 149 gene fields"),
        ("STANDARD", "STANDARD (バランス) - 80 variant + 51 gene fields"),
        ("MINIMAL", "MINIMAL (最速) - 12 variant + 8 gene fields"),
    ]

    def __init__(self):
        super().__init__()
        self.worker = None
        self.config_file = None
        self.analysis_mode = "trio"  # "trio" or "singleton"
        # 詳細設定を保存 (Pipeline Config GUIからの設定)
        self.pipeline_settings = PRESETS["standard"]["settings"].copy() if PRESETS else {}
        self._disclaimer_accepted = False  # 臨床免責事項承認フラグ
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        """UIをセットアップ"""
        self.setWindowTitle("NGS Analysis Pipeline v6 - Trio/Singleton")
        self.setMinimumSize(1000, 900)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # ヘッダーフレーム
        header_frame = QFrame()
        header_frame.setStyleSheet("""
            QFrame {
                background-color: #1a8535;
                border-radius: 8px;
                padding: 15px;
            }
        """)
        header_layout = QVBoxLayout(header_frame)

        # タイトル
        title_label = QLabel("NGS Analysis Pipeline v6")
        title_label.setFont(QFont("Arial", 22, QFont.Bold))
        title_label.setAlignment(Qt.AlignCenter)
        title_label.setStyleSheet("color: white;")
        header_layout.addWidget(title_label)

        subtitle = QLabel("DeepVariant + GATK Dual Variant Caller | Trio & Singleton Analysis")
        subtitle.setAlignment(Qt.AlignCenter)
        subtitle.setStyleSheet("color: #d5f5e3; font-size: 12px;")
        header_layout.addWidget(subtitle)

        # パイプライン概要説明
        desc_label = QLabel(
            "全ゲノム/エクソーム配列解析パイプライン | "
            "VEP/SpliceAI/dbNSFP/HGMD アノテーション | "
            "Slivar継承解析 | Exomiser優先順位付け | CNVkit/GATK gCNV | "
            "リピート伸長解析 | mtDNA解析 | 体細胞モザイク解析"
        )
        desc_label.setAlignment(Qt.AlignCenter)
        desc_label.setWordWrap(True)
        desc_label.setStyleSheet("color: #a9dfbf; font-size: 10px;")
        header_layout.addWidget(desc_label)

        main_layout.addWidget(header_frame)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll_widget = QWidget()
        scroll_layout = QVBoxLayout(scroll_widget)

        # === サンプル入力セクション ===
        samples_group = QGroupBox("Sample Information")
        samples_layout = QVBoxLayout()

        self.proband_widget = SampleInputWidget("Proband (Child)", "Proband")
        self.father_widget = SampleInputWidget("Father", "Father")
        self.mother_widget = SampleInputWidget("Mother", "Mother")

        samples_layout.addWidget(self.proband_widget)
        samples_layout.addWidget(self.father_widget)
        samples_layout.addWidget(self.mother_widget)
        samples_group.setLayout(samples_layout)
        scroll_layout.addWidget(samples_group)

        # === 出力設定セクション ===
        output_group = QGroupBox("Output Settings")
        output_layout = QGridLayout()

        # 出力ディレクトリ
        output_layout.addWidget(QLabel("Output Directory:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("Select output directory")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_dir_btn = QPushButton("Browse...")
        output_dir_btn.clicked.connect(self.browse_output_dir)
        output_layout.addWidget(output_dir_btn, 0, 2)

        # PEDファイル
        output_layout.addWidget(QLabel("PED File:"), 1, 0)
        self.ped_file_edit = QLineEdit()
        self.ped_file_edit.setPlaceholderText("Auto-generated or select manually")
        output_layout.addWidget(self.ped_file_edit, 1, 1)

        ped_btn_layout = QHBoxLayout()
        ped_btn = QPushButton("Browse...")
        ped_btn.clicked.connect(self.browse_ped_file)
        ped_btn_layout.addWidget(ped_btn)

        auto_ped_btn = QPushButton("Auto Generate")
        auto_ped_btn.setStyleSheet("background-color: #9b59b6; color: white;")
        auto_ped_btn.setToolTip("サンプル情報からPEDファイルを自動生成")
        auto_ped_btn.clicked.connect(self.auto_generate_ped)
        ped_btn_layout.addWidget(auto_ped_btn)

        ped_widget = QWidget()
        ped_widget.setLayout(ped_btn_layout)
        output_layout.addWidget(ped_widget, 1, 2)

        # HPO Terms (元のQLineEdit + 日本語検索ボタン)
        output_layout.addWidget(QLabel("HPO Terms (Optional):"), 2, 0)
        self.hpo_edit = QLineEdit()
        self.hpo_edit.setPlaceholderText("HP:0001250,HP:0001263  (直接入力 or 日本語検索ボタン)")
        output_layout.addWidget(self.hpo_edit, 2, 1)
        if open_hpo_search_dialog is not None:
            self.hpo_search_btn = QPushButton("HPO日本語検索...")
            self.hpo_search_btn.setStyleSheet(
                "QPushButton { background-color: #3498db; color: white; "
                "font-weight: bold; padding: 4px 8px; border-radius: 3px; }"
                "QPushButton:hover { background-color: #2980b9; }"
            )
            self.hpo_search_btn.clicked.connect(
                lambda: open_hpo_search_dialog(self.hpo_edit, self)
            )
            output_layout.addWidget(self.hpo_search_btn, 2, 2)

        output_group.setLayout(output_layout)
        scroll_layout.addWidget(output_group)

        # === 解析モード選択 ===
        mode_group = QGroupBox("Analysis Mode")
        mode_layout = QHBoxLayout()

        self.trio_radio = QPushButton("Trio (3 samples)")
        self.trio_radio.setCheckable(True)
        self.trio_radio.setChecked(True)
        self.trio_radio.setStyleSheet("""
            QPushButton { padding: 10px 20px; font-weight: bold; }
            QPushButton:checked { background-color: #1a8535; color: white; }
        """)
        self.trio_radio.clicked.connect(lambda: self.set_analysis_mode("trio"))
        mode_layout.addWidget(self.trio_radio)

        self.singleton_radio = QPushButton("Singleton (1 sample)")
        self.singleton_radio.setCheckable(True)
        self.singleton_radio.setStyleSheet("""
            QPushButton { padding: 10px 20px; font-weight: bold; }
            QPushButton:checked { background-color: #3498db; color: white; }
        """)
        self.singleton_radio.clicked.connect(lambda: self.set_analysis_mode("singleton"))
        mode_layout.addWidget(self.singleton_radio)

        mode_desc = QLabel("Trio: Proband + 両親の家族解析 | Singleton: 単一サンプル解析")
        mode_desc.setStyleSheet("color: #595959; font-size: 10px;")
        mode_layout.addWidget(mode_desc)
        mode_layout.addStretch()

        mode_group.setLayout(mode_layout)
        scroll_layout.addWidget(mode_group)

        # === Pipeline Config ボタン + 現在の設定サマリー ===
        if PipelineSettingsGUI is not None:
            settings_group = QGroupBox("Pipeline Config (詳細設定)")
            settings_group.setStyleSheet("""
                QGroupBox {
                    font-weight: bold;
                    border: 2px solid #9b59b6;
                    border-radius: 8px;
                    margin-top: 10px;
                    padding-top: 10px;
                }
                QGroupBox::title { color: #9b59b6; }
            """)
            settings_layout = QVBoxLayout()

            # ボタンとサマリーの横並び
            top_row = QHBoxLayout()

            # 詳細設定を開くボタン
            open_settings_btn = QPushButton("⚙ 詳細設定を開く")
            open_settings_btn.setStyleSheet("""
                QPushButton {
                    background-color: #9b59b6;
                    color: white;
                    font-weight: bold;
                    padding: 10px 20px;
                    border-radius: 5px;
                }
                QPushButton:hover { background-color: #8e44ad; }
                QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
            """)
            open_settings_btn.clicked.connect(self.open_pipeline_settings)
            top_row.addWidget(open_settings_btn)

            # プリセット表示
            self.current_preset_label = QLabel("📝 プリセット: COMPREHENSIVE")
            self.current_preset_label.setStyleSheet("font-weight: bold; color: #3498db; font-size: 12px;")
            top_row.addWidget(self.current_preset_label)
            top_row.addStretch()

            settings_layout.addLayout(top_row)

            # 現在の設定サマリー (グリッドで表示)
            summary_frame = QFrame()
            summary_frame.setStyleSheet("""
                QFrame {
                    background-color: #f8f9fa;
                    border: 1px solid #dee2e6;
                    border-radius: 5px;
                    padding: 10px;
                }
            """)
            summary_grid = QGridLayout(summary_frame)

            # 各設定のラベル
            summary_grid.addWidget(QLabel("<b>Variant Caller:</b>"), 0, 0)
            self.summary_caller_label = QLabel("DeepVariant + GATK")
            summary_grid.addWidget(self.summary_caller_label, 0, 1)

            summary_grid.addWidget(QLabel("<b>VEP Preset:</b>"), 0, 2)
            self.summary_vep_label = QLabel("COMPREHENSIVE")
            summary_grid.addWidget(self.summary_vep_label, 0, 3)

            summary_grid.addWidget(QLabel("<b>VEP Threads:</b>"), 1, 0)
            self.summary_vep_threads_label = QLabel("8")
            summary_grid.addWidget(self.summary_vep_threads_label, 1, 1)

            summary_grid.addWidget(QLabel("<b>Parse Method:</b>"), 1, 2)
            self.summary_parse_label = QLabel("pysam")
            summary_grid.addWidget(self.summary_parse_label, 1, 3)

            summary_grid.addWidget(QLabel("<b>AF Filter:</b>"), 2, 0)
            self.summary_af_label = QLabel("1%")
            summary_grid.addWidget(self.summary_af_label, 2, 1)

            summary_grid.addWidget(QLabel("<b>Excel Outputs:</b>"), 2, 2)
            self.summary_excel_label = QLabel("11種類")
            summary_grid.addWidget(self.summary_excel_label, 2, 3)

            summary_grid.addWidget(QLabel("<b>拡張解析:</b>"), 3, 0)
            self.summary_modules_label = QLabel("CNVkit, ExpansionHunter, SV")
            self.summary_modules_label.setWordWrap(True)
            summary_grid.addWidget(self.summary_modules_label, 3, 1, 1, 3)

            settings_layout.addWidget(summary_frame)

            settings_group.setLayout(settings_layout)
            scroll_layout.addWidget(settings_group)

        # === 詳細設定タブ ===
        advanced_group = QGroupBox("Advanced Settings (Optional)")
        advanced_layout = QVBoxLayout()

        advanced_tabs = QTabWidget()

        # ========================================
        # タブ1: Quality Filter (品質フィルター)
        # ========================================
        quality_tab = QWidget()
        quality_layout = QGridLayout()

        quality_layout.addWidget(QLabel("Min Depth (DP):"), 0, 0)
        self.min_dp_spin = QSpinBox()
        self.min_dp_spin.setRange(1, 100)
        self.min_dp_spin.setValue(10)
        self.min_dp_spin.setToolTip("最小リード深度 (DP)")
        quality_layout.addWidget(self.min_dp_spin, 0, 1)

        quality_layout.addWidget(QLabel("GQ Strict:"), 0, 2)
        self.gq_strict_spin = QSpinBox()
        self.gq_strict_spin.setRange(1, 99)
        self.gq_strict_spin.setValue(20)
        self.gq_strict_spin.setToolTip("厳格なジェノタイプクオリティ閾値")
        quality_layout.addWidget(self.gq_strict_spin, 0, 3)

        quality_layout.addWidget(QLabel("GQ Loose:"), 1, 0)
        self.gq_loose_spin = QSpinBox()
        self.gq_loose_spin.setRange(1, 99)
        self.gq_loose_spin.setValue(10)
        self.gq_loose_spin.setToolTip("緩和されたジェノタイプクオリティ閾値")
        quality_layout.addWidget(self.gq_loose_spin, 1, 1)

        quality_layout.addWidget(QLabel("Max gnomAD AF:"), 1, 2)
        self.af_max_spin = QDoubleSpinBox()
        self.af_max_spin.setRange(0.001, 1.0)
        self.af_max_spin.setValue(0.01)
        self.af_max_spin.setDecimals(3)
        self.af_max_spin.setSingleStep(0.001)
        self.af_max_spin.setToolTip("gnomAD最大アレル頻度フィルター")
        quality_layout.addWidget(self.af_max_spin, 1, 3)

        quality_tab.setLayout(quality_layout)
        advanced_tabs.addTab(quality_tab, "Quality Filter")

        # ========================================
        # タブ2: Parse Settings (パース解析設定)
        # ========================================
        parse_tab = QWidget()
        parse_layout = QVBoxLayout()

        # パース方法選択
        parse_method_group = QGroupBox("VEPパース方法")
        parse_method_layout = QGridLayout()

        parse_method_layout.addWidget(QLabel("Parse Method:"), 0, 0)
        self.parse_method_combo = QComboBox()
        self.parse_method_combo.addItem("split-vep (推奨・高速)", "split-vep")
        self.parse_method_combo.addItem("pysam (互換性重視)", "pysam")
        self.parse_method_combo.addItem("hybrid (中間)", "hybrid")
        self.parse_method_combo.setToolTip(
            "VEPアノテーションのパース方法:\n"
            "・split-vep: bcftools +split-vepを使用（数値フィルタリングが正確・高速）\n"
            "・pysam: pysamでCSQをパース（最も互換性が高い）\n"
            "・hybrid: bcftools+grep → pysam（中間的なアプローチ）"
        )
        parse_method_layout.addWidget(self.parse_method_combo, 0, 1, 1, 2)

        # パース方法の説明
        parse_desc = QLabel(
            "split-vep: bcftools +split-vep を使用。数値フィルタリングが正確で高速。\n"
            "pysam: Python pysamでCSQをパース。最も互換性が高い。\n"
            "hybrid: bcftools+grep で候補抽出 → pysamで正確パース。"
        )
        parse_desc.setStyleSheet("color: #595959; font-size: 10px;")
        parse_method_layout.addWidget(parse_desc, 1, 0, 1, 3)

        parse_method_group.setLayout(parse_method_layout)
        parse_layout.addWidget(parse_method_group)

        parse_tab.setLayout(parse_layout)
        advanced_tabs.addTab(parse_tab, "Parse Settings")

        # ========================================
        # タブ3: Pathogenicity Filter (病原性フィルター)
        # ========================================
        pathogenic_tab = QWidget()
        pathogenic_layout = QVBoxLayout()

        # 病原性フィルター選択
        filter_group = QGroupBox("高ダメージバリアント抽出フィルター")
        filter_grid = QGridLayout()

        self.filter_clinvar_plp_cb = QCheckBox("ClinVar P/LP")
        self.filter_clinvar_plp_cb.setChecked(True)
        self.filter_clinvar_plp_cb.setToolTip("ClinVar Pathogenic/Likely Pathogenic バリアントを抽出")
        filter_grid.addWidget(self.filter_clinvar_plp_cb, 0, 0)

        self.filter_hgmd_dm_cb = QCheckBox("HGMD DM")
        self.filter_hgmd_dm_cb.setChecked(True)
        self.filter_hgmd_dm_cb.setToolTip("HGMD Disease-causing Mutation バリアントを抽出")
        filter_grid.addWidget(self.filter_hgmd_dm_cb, 0, 1)

        self.filter_alphamissense_cb = QCheckBox("AlphaMissense")
        self.filter_alphamissense_cb.setChecked(True)
        self.filter_alphamissense_cb.setToolTip("AlphaMissense pathogenic予測バリアントを抽出")
        filter_grid.addWidget(self.filter_alphamissense_cb, 0, 2)

        self.filter_spliceai_cb = QCheckBox("SpliceAI")
        self.filter_spliceai_cb.setChecked(True)
        self.filter_spliceai_cb.setToolTip("SpliceAI高スコアバリアントを抽出")
        filter_grid.addWidget(self.filter_spliceai_cb, 1, 0)

        self.filter_popeve_cb = QCheckBox("PopEVE")
        self.filter_popeve_cb.setChecked(False)
        self.filter_popeve_cb.setToolTip("PopEVE (Population-aware EVE) スコアでフィルタリング\n※実験的機能")
        filter_grid.addWidget(self.filter_popeve_cb, 1, 1)

        self.filter_revel_cb = QCheckBox("REVEL")
        self.filter_revel_cb.setChecked(True)
        self.filter_revel_cb.setToolTip("REVEL高スコアバリアントを抽出")
        filter_grid.addWidget(self.filter_revel_cb, 1, 2)

        self.filter_cadd_cb = QCheckBox("CADD")
        self.filter_cadd_cb.setChecked(True)
        self.filter_cadd_cb.setToolTip("CADD高スコアバリアントを抽出")
        filter_grid.addWidget(self.filter_cadd_cb, 2, 0)

        filter_group.setLayout(filter_grid)
        pathogenic_layout.addWidget(filter_group)

        # 閾値設定
        threshold_group = QGroupBox("スコア閾値設定")
        threshold_grid = QGridLayout()

        # SpliceAI閾値
        threshold_grid.addWidget(QLabel("SpliceAI:"), 0, 0)
        self.spliceai_threshold_spin = QDoubleSpinBox()
        self.spliceai_threshold_spin.setRange(0.0, 1.0)
        self.spliceai_threshold_spin.setValue(0.5)
        self.spliceai_threshold_spin.setDecimals(2)
        self.spliceai_threshold_spin.setSingleStep(0.05)
        self.spliceai_threshold_spin.setToolTip("SpliceAIスコア閾値 (>=)\nデフォルト: 0.5")
        threshold_grid.addWidget(self.spliceai_threshold_spin, 0, 1)

        # AlphaMissense閾値
        threshold_grid.addWidget(QLabel("AlphaMissense:"), 0, 2)
        self.alphamissense_threshold_spin = QDoubleSpinBox()
        self.alphamissense_threshold_spin.setRange(0.0, 1.0)
        self.alphamissense_threshold_spin.setValue(0.9)
        self.alphamissense_threshold_spin.setDecimals(2)
        self.alphamissense_threshold_spin.setSingleStep(0.05)
        self.alphamissense_threshold_spin.setToolTip("AlphaMissenseスコア閾値 (>=)\nデフォルト: 0.9")
        threshold_grid.addWidget(self.alphamissense_threshold_spin, 0, 3)

        # REVEL閾値
        threshold_grid.addWidget(QLabel("REVEL:"), 1, 0)
        self.revel_threshold_spin = QDoubleSpinBox()
        self.revel_threshold_spin.setRange(0.0, 1.0)
        self.revel_threshold_spin.setValue(0.5)
        self.revel_threshold_spin.setDecimals(2)
        self.revel_threshold_spin.setSingleStep(0.05)
        self.revel_threshold_spin.setToolTip("REVELスコア閾値 (>=)\nデフォルト: 0.5")
        threshold_grid.addWidget(self.revel_threshold_spin, 1, 1)

        # CADD閾値
        threshold_grid.addWidget(QLabel("CADD:"), 1, 2)
        self.cadd_threshold_spin = QDoubleSpinBox()
        self.cadd_threshold_spin.setRange(0.0, 50.0)
        self.cadd_threshold_spin.setValue(20.0)
        self.cadd_threshold_spin.setDecimals(1)
        self.cadd_threshold_spin.setSingleStep(1.0)
        self.cadd_threshold_spin.setToolTip("CADD Phredスコア閾値 (>=)\nデフォルト: 20")
        threshold_grid.addWidget(self.cadd_threshold_spin, 1, 3)

        # PopEVE閾値
        threshold_grid.addWidget(QLabel("PopEVE:"), 2, 0)
        self.popeve_threshold_spin = QDoubleSpinBox()
        self.popeve_threshold_spin.setRange(0.0, 1.0)
        self.popeve_threshold_spin.setValue(0.5)
        self.popeve_threshold_spin.setDecimals(2)
        self.popeve_threshold_spin.setSingleStep(0.05)
        self.popeve_threshold_spin.setToolTip("PopEVEスコア閾値 (>=)\nデフォルト: 0.5")
        threshold_grid.addWidget(self.popeve_threshold_spin, 2, 1)

        threshold_group.setLayout(threshold_grid)
        pathogenic_layout.addWidget(threshold_group)

        pathogenic_tab.setLayout(pathogenic_layout)
        advanced_tabs.addTab(pathogenic_tab, "Pathogenicity Filter")

        # Exomiser設定タブ
        exomiser_tab = QWidget()
        exomiser_layout = QGridLayout()

        exomiser_layout.addWidget(QLabel("Max Frequency (%):"), 0, 0)
        self.exomiser_freq_spin = QDoubleSpinBox()
        self.exomiser_freq_spin.setRange(0.1, 10.0)
        self.exomiser_freq_spin.setValue(1.0)
        exomiser_layout.addWidget(self.exomiser_freq_spin, 0, 1)

        exomiser_layout.addWidget(QLabel("Top N Genes:"), 0, 2)
        self.exomiser_genes_spin = QSpinBox()
        self.exomiser_genes_spin.setRange(10, 500)
        self.exomiser_genes_spin.setValue(50)
        exomiser_layout.addWidget(self.exomiser_genes_spin, 0, 3)

        # variantEffectFilter (WGSメモリ対策: 非コーディング領域を除外)
        self.exomiser_variant_effect_filter_cb = QCheckBox("variantEffectFilter (非コーディング除外)")
        self.exomiser_variant_effect_filter_cb.setChecked(True)
        self.exomiser_variant_effect_filter_cb.setToolTip(
            "WGSデータの場合、非コーディング領域のバリアントを除外してメモリ使用量を削減します。\n"
            "除外対象: UPSTREAM_GENE_VARIANT, DOWNSTREAM_GENE_VARIANT, INTERGENIC_VARIANT,\n"
            "REGULATORY_REGION_VARIANT, NON_CODING_TRANSCRIPT_VARIANT, NON_CODING_TRANSCRIPT_EXON_VARIANT"
        )
        exomiser_layout.addWidget(self.exomiser_variant_effect_filter_cb, 1, 0, 1, 4)

        exomiser_tab.setLayout(exomiser_layout)
        advanced_tabs.addTab(exomiser_tab, "Exomiser Settings")

        # 拡張解析モジュールタブ (多層レイアウト)
        modules_tab = QWidget()
        modules_scroll = QScrollArea()
        modules_scroll.setWidgetResizable(True)
        modules_scroll.setFrameShape(QFrame.NoFrame)
        modules_scroll_widget = QWidget()
        modules_layout = QVBoxLayout(modules_scroll_widget)

        modules_desc = QLabel(
            "多層的な遺伝的影響の解明: コーディング変異からゲノム構造変化まで、\n"
            "各レベルの遺伝的変異を包括的に検出します。"
        )
        modules_desc.setStyleSheet("color: #2c3e50; font-size: 11px; margin-bottom: 10px; padding: 8px; background-color: #eaf2f8; border-radius: 5px;")
        modules_desc.setWordWrap(True)
        modules_layout.addWidget(modules_desc)

        # === 多層的な遺伝的影響の解明 ===
        layer_group = QGroupBox("多層的な遺伝的影響の解明")
        layer_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; border: 2px solid #3498db; border-radius: 5px; margin-top: 10px; padding-top: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; }")
        layer_layout = QVBoxLayout()

        layer1_label = QLabel("  第1層: コーディング変異")
        layer1_label.setStyleSheet("font-weight: bold; color: #2980b9; font-size: 11px;")
        layer_layout.addWidget(layer1_label)
        layer1_desc = QLabel("    VEP + dbNSFP (常時有効、設定はFilter Settingsで調整)")
        layer1_desc.setStyleSheet("color: #595959; font-size: 10px; margin-left: 20px;")
        layer_layout.addWidget(layer1_desc)

        layer2_label = QLabel("  第2層: スプライシング変異")
        layer2_label.setStyleSheet("font-weight: bold; color: #2980b9; font-size: 11px;")
        layer_layout.addWidget(layer2_label)
        layer2_desc = QLabel("    SpliceAI (常時有効、閾値はFilter Settingsで調整)")
        layer2_desc.setStyleSheet("color: #595959; font-size: 10px; margin-left: 20px;")
        layer_layout.addWidget(layer2_desc)

        layer3_label = QLabel("  第3層: プロモーター変異")
        layer3_label.setStyleSheet("font-weight: bold; color: #2980b9; font-size: 11px;")
        layer_layout.addWidget(layer3_label)
        self.run_promoterai_cb = QCheckBox("PromoterAI (プロモーター変異の発現影響予測)")
        self.run_promoterai_cb.setToolTip(
            "プロモーター領域の変異による遺伝子発現への影響を予測:\n"
            "・転写因子結合サイトの変化\n"
            "・エンハンサー/サイレンサー領域の変異\n"
            "・遺伝子発現量の変化予測"
        )
        self.run_promoterai_cb.setChecked(False)
        self.run_promoterai_cb.setStyleSheet("margin-left: 20px;")
        layer_layout.addWidget(self.run_promoterai_cb)

        layer_group.setLayout(layer_layout)
        modules_layout.addWidget(layer_group)

        # === 構造変異解析 ===
        sv_group = QGroupBox("構造変異解析")
        sv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; border: 2px solid #e67e22; border-radius: 5px; margin-top: 10px; padding-top: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; }")
        sv_layout = QVBoxLayout()

        self.run_gatk_gcnv_cb = QCheckBox("GATK gCNV (高精度CNV解析)")
        self.run_gatk_gcnv_cb.setToolTip(
            "GATKによる高精度CNV検出:\n"
            "・集団ベースのCNV正規化\n"
            "・HMMベースのセグメンテーション\n"
            "・CNVkit との相補的解析"
        )
        self.run_gatk_gcnv_cb.setChecked(True)
        sv_layout.addWidget(self.run_gatk_gcnv_cb)

        sv_tools_label = QLabel("  SV検出ツール (Manta / Delly / Smoove)")
        sv_tools_label.setStyleSheet("color: #595959; font-size: 10px; margin-left: 10px;")
        sv_layout.addWidget(sv_tools_label)
        sv_tools_desc = QLabel("    詳細設定はPipeline Configの「SV解析」タブで調整")
        sv_tools_desc.setStyleSheet("color: #95a5a6; font-size: 9px; margin-left: 20px;")
        sv_layout.addWidget(sv_tools_desc)

        sv_group.setLayout(sv_layout)
        modules_layout.addWidget(sv_group)

        # === リピート・モバイルエレメント解析 ===
        repeat_group = QGroupBox("リピート・モバイルエレメント解析")
        repeat_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; border: 2px solid #9b59b6; border-radius: 5px; margin-top: 10px; padding-top: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; }")
        repeat_layout = QVBoxLayout()

        self.run_expansion_hunter_cb = QCheckBox("ExpansionHunter (リピート伸長解析)")
        self.run_expansion_hunter_cb.setToolTip(
            "40以上のリピート伸長疾患を検出:\n"
            "・Huntington disease (HTT)\n"
            "・Fragile X syndrome (FMR1)\n"
            "・Friedreich ataxia (FXN)\n"
            "・Myotonic dystrophy (DMPK, CNBP)\n"
            "・Spinocerebellar ataxias (ATXN1-10)\n"
            "・ALS/FTD (C9orf72)"
        )
        self.run_expansion_hunter_cb.setChecked(True)
        repeat_layout.addWidget(self.run_expansion_hunter_cb)

        self.run_megane_cb = QCheckBox("MEGAnE (Alu/LINE-1/SVA 挿入検出)")
        self.run_megane_cb.setToolTip(
            "モバイルエレメント挿入の検出:\n"
            "・Alu挿入: 遺伝子破壊、スプライシング異常\n"
            "・LINE-1挿入: 遺伝子不活化\n"
            "・SVA挿入: 発現変化\n"
            "・疾患関連ME挿入の同定"
        )
        self.run_megane_cb.setChecked(False)
        repeat_layout.addWidget(self.run_megane_cb)

        repeat_group.setLayout(repeat_layout)
        modules_layout.addWidget(repeat_group)

        # === 家族関係検証 ===
        kinship_group = QGroupBox("家族関係検証")
        kinship_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; border: 2px solid #1a8535; border-radius: 5px; margin-top: 10px; padding-top: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; }")
        kinship_layout = QVBoxLayout()

        self.run_kinship_cb = QCheckBox("Kinship Analysis (親子関係・性別確認)")
        self.run_kinship_cb.setToolTip(
            "家族関係の検証:\n"
            "・KING kinship coefficient (vcftools)\n"
            "・PLINK IBD (Z0/Z1/Z2/PI_HAT)\n"
            "・X染色体ヘテロ接合度による性別検証\n\n"
            "期待値:\n"
            "  親子: kinship ≈ 0.25, PI_HAT ≈ 0.5\n"
            "  兄弟: kinship ≈ 0.25, PI_HAT ≈ 0.5 (Z0>0)\n"
            "  非血縁: kinship < 0.044"
        )
        self.run_kinship_cb.setChecked(True)
        kinship_layout.addWidget(self.run_kinship_cb)

        kinship_desc = QLabel("    KING kinship + PLINK IBD + X chr性別検証")
        kinship_desc.setStyleSheet("color: #595959; font-size: 10px; margin-left: 20px;")
        kinship_layout.addWidget(kinship_desc)

        kinship_group.setLayout(kinship_layout)
        modules_layout.addWidget(kinship_group)

        # === 特殊解析 ===
        special_group = QGroupBox("特殊解析")
        special_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; border: 2px solid #e74c3c; border-radius: 5px; margin-top: 10px; padding-top: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; }")
        special_layout = QVBoxLayout()

        self.run_mosaic_cb = QCheckBox("Mosaic Detection (体細胞モザイク)")
        self.run_mosaic_cb.setToolTip(
            "低アリル頻度の体細胞変異を検出:\n"
            "・AF 1-30% の変異を対象\n"
            "・発達障害・神経疾患に重要"
        )
        self.run_mosaic_cb.setChecked(True)
        special_layout.addWidget(self.run_mosaic_cb)

        self.use_parabricks_mutect_cb = QCheckBox("  └ GPU高速化 (Parabricks)")
        self.use_parabricks_mutect_cb.setToolTip(
            "Parabricks mutectcaller を使用:\n"
            "・GPU加速で約5-10倍高速\n"
            "・GATK Mutect2比で同等の精度\n"
            "・RTX 5090で1サンプル約10分"
        )
        self.use_parabricks_mutect_cb.setChecked(True)
        self.use_parabricks_mutect_cb.setStyleSheet("margin-left: 20px; color: #1a8535;")
        special_layout.addWidget(self.use_parabricks_mutect_cb)

        self.run_mtdna_cb = QCheckBox("mtDNA Analysis (ミトコンドリア)")
        self.run_mtdna_cb.setToolTip(
            "ミトコンドリアゲノム解析:\n"
            "・mtDNA変異検出\n"
            "・ヘテロプラスミー定量\n"
            "・ミトコンドリア病診断に重要"
        )
        self.run_mtdna_cb.setChecked(True)
        special_layout.addWidget(self.run_mtdna_cb)

        special_group.setLayout(special_layout)
        modules_layout.addWidget(special_group)

        modules_layout.addStretch()

        # 非表示のスキップ設定（デフォルトはすべてFalse = フル解析）
        self.skip_spliceai_cb = QCheckBox()
        self.skip_spliceai_cb.setChecked(False)
        self.skip_hgmd_cb = QCheckBox()
        self.skip_hgmd_cb.setChecked(False)
        self.skip_g2p_cb = QCheckBox()
        self.skip_g2p_cb.setChecked(False)
        self.skip_dbnsfp_gene_cb = QCheckBox()
        self.skip_dbnsfp_gene_cb.setChecked(False)

        modules_scroll.setWidget(modules_scroll_widget)
        modules_tab_layout = QVBoxLayout(modules_tab)
        modules_tab_layout.setContentsMargins(0, 0, 0, 0)
        modules_tab_layout.addWidget(modules_scroll)
        advanced_tabs.addTab(modules_tab, "Extended Analysis")

        advanced_layout.addWidget(advanced_tabs)
        advanced_group.setLayout(advanced_layout)
        scroll_layout.addWidget(advanced_group)

        scroll.setWidget(scroll_widget)
        main_layout.addWidget(scroll)

        # === 実行コントロール ===
        control_frame = QFrame()
        control_frame.setFrameStyle(QFrame.StyledPanel)
        control_layout = QHBoxLayout(control_frame)

        # 進捗バー
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        control_layout.addWidget(self.progress_bar)

        # エンジンラベル
        self.engine_label = QLabel("Bash")
        self._update_engine_label()
        control_layout.addWidget(self.engine_label)

        # ボタン
        self.validate_btn = QPushButton("Validate")
        self.validate_btn.clicked.connect(self.validate_inputs)
        control_layout.addWidget(self.validate_btn)

        self.run_btn = QPushButton("Run Pipeline")
        self.run_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                padding: 10px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #2ecc71;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
            QPushButton:disabled {
                background-color: #95a5a6;
            }
        """)
        self.run_btn.clicked.connect(self.run_pipeline)
        control_layout.addWidget(self.run_btn)

        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setEnabled(False)
        self.stop_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                padding: 10px 20px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #c0392b;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
            QPushButton:disabled {
                background-color: #95a5a6;
            }
        """)
        self.stop_btn.clicked.connect(self.stop_pipeline)
        control_layout.addWidget(self.stop_btn)

        main_layout.addWidget(control_frame)

        # === ログ出力 ===
        log_group = QGroupBox("Execution Log")
        log_layout = QVBoxLayout()

        self.log_text = QTextEdit()
        self.log_text.setReadOnly(True)
        self.log_text.setFont(QFont("Monospace", 9))
        self.log_text.setMinimumHeight(200)
        log_layout.addWidget(self.log_text)

        # ログクリアボタン
        clear_log_btn = QPushButton("Clear Log")
        clear_log_btn.clicked.connect(self.log_text.clear)
        log_layout.addWidget(clear_log_btn)

        log_group.setLayout(log_layout)
        main_layout.addWidget(log_group)

        # === 結果表示タブ ===
        results_group = QGroupBox("Results Summary")
        results_layout = QVBoxLayout()
        
        results_tabs = QTabWidget()
        
        # HGMD DMタブ
        hgmd_tab = QWidget()
        hgmd_layout = QVBoxLayout(hgmd_tab)
        self.hgmd_table = QTableWidget()
        self.hgmd_table.setColumnCount(6)
        self.hgmd_table.setHorizontalHeaderLabels([
            "Gene", "Chrom", "Pos", "Ref", "Alt", "HGMD Phenotype"
        ])
        self.hgmd_table.horizontalHeader().setStretchLastSection(True)
        self.hgmd_table.setAlternatingRowColors(True)
        hgmd_layout.addWidget(self.hgmd_table)
        results_tabs.addTab(hgmd_tab, "HGMD DM")
        
        # ClinVar P/LPタブ
        clinvar_tab = QWidget()
        clinvar_layout = QVBoxLayout(clinvar_tab)
        self.clinvar_table = QTableWidget()
        self.clinvar_table.setColumnCount(7)
        self.clinvar_table.setHorizontalHeaderLabels([
            "Gene", "Chrom", "Pos", "Ref", "Alt", "Clinical Significance", "Disease"
        ])
        self.clinvar_table.horizontalHeader().setStretchLastSection(True)
        self.clinvar_table.setAlternatingRowColors(True)
        clinvar_layout.addWidget(self.clinvar_table)
        results_tabs.addTab(clinvar_tab, "ClinVar P/LP")
        
        # Exomiser TOP10タブ
        exomiser_tab = QWidget()
        exomiser_layout = QVBoxLayout(exomiser_tab)
        self.exomiser_table = QTableWidget()
        self.exomiser_table.setColumnCount(5)
        self.exomiser_table.setHorizontalHeaderLabels([
            "Rank", "Gene", "Phenotype", "Inheritance", "Score"
        ])
        self.exomiser_table.horizontalHeader().setStretchLastSection(True)
        self.exomiser_table.setAlternatingRowColors(True)
        exomiser_layout.addWidget(self.exomiser_table)
        results_tabs.addTab(exomiser_tab, "Exomiser TOP10")

        # === 変異統計タブ（逆ピラミッド） ===
        variant_stats_tab = QWidget()
        vs_main_layout = QVBoxLayout(variant_stats_tab)

        # Caller選択
        caller_row = QHBoxLayout()
        caller_row.addWidget(QLabel("Variant Caller:"))
        self.stats_caller_combo = QComboBox()
        self.stats_caller_combo.addItems(["gatk", "deepvariant"])
        self.stats_caller_combo.currentTextChanged.connect(self.update_variant_pyramid)
        caller_row.addWidget(self.stats_caller_combo)
        caller_row.addStretch()
        reload_stats_btn = QPushButton("読み込み")
        reload_stats_btn.clicked.connect(self.load_variant_stats)
        caller_row.addWidget(reload_stats_btn)
        vs_main_layout.addLayout(caller_row)

        vs_main_layout.addSpacing(10)

        # 逆ピラミッドウィジェット
        pyramid_container = QWidget()
        pyramid_container_layout = QVBoxLayout(pyramid_container)
        pyramid_container_layout.setAlignment(Qt.AlignHCenter)

        # ピラミッドの各レベル定義
        # (label, color, width_pct)
        pyramid_levels = [
            ("検出バリアント数",     "#2980b9", 100),
            ("ClinVar P/LP",        "#16a085",  82),
            ("AF フィルター後",     "#e67e22",  64),
            ("In-Silico フィルター後", "#e74c3c", 46),
            ("Slivar フィルター後", "#8e44ad",  28),
        ]

        self.pyramid_buttons = []
        self.variant_stats_data = {}  # pipeline_summary.json data
        self.variant_file_paths = {}  # level_idx -> file_path
        self._slivar_file_paths = {}  # row_idx -> slivar file path

        for idx, (label, color, width_pct) in enumerate(pyramid_levels):
            btn = QPushButton(f"{label}: --")
            btn.setFixedHeight(48)
            btn.setMaximumWidth(int(700 * width_pct / 100))
            btn.setMinimumWidth(int(700 * width_pct / 100))
            btn.setCursor(Qt.PointingHandCursor)
            btn.setStyleSheet(f"""
                QPushButton {{
                    background-color: {color};
                    color: white;
                    border: none;
                    border-radius: 6px;
                    font-size: 13px;
                    font-weight: bold;
                    padding: 4px 12px;
                }}
                QPushButton:hover {{
                    background-color: {color}cc;
                    border: 2px solid white;
                }}
                QPushButton:focus {{ outline: 3px solid #E69F00; outline-offset: 2px; }}
            """)
            btn.setToolTip("クリックでファイルを開く")
            btn.clicked.connect(lambda checked, i=idx: self.open_variant_file(i))

            # 中央揃えのためにレイアウトでラップ
            row_layout = QHBoxLayout()
            row_layout.setAlignment(Qt.AlignHCenter)
            row_layout.addWidget(btn)
            pyramid_container_layout.addLayout(row_layout)
            self.pyramid_buttons.append(btn)

        vs_main_layout.addWidget(pyramid_container)

        # Slivar 内訳テーブル
        slivar_group = QGroupBox("Slivar 内訳")
        slivar_layout = QVBoxLayout()
        self.slivar_detail_table = QTableWidget()
        self.slivar_detail_table.setColumnCount(3)
        self.slivar_detail_table.setHorizontalHeaderLabels(["遺伝形式", "バリアント数", "ファイル"])
        self.slivar_detail_table.horizontalHeader().setStretchLastSection(True)
        self.slivar_detail_table.setAlternatingRowColors(True)
        self.slivar_detail_table.setMaximumHeight(180)
        self.slivar_detail_table.cellDoubleClicked.connect(self.open_slivar_file)
        slivar_layout.addWidget(self.slivar_detail_table)
        slivar_group.setLayout(slivar_layout)
        vs_main_layout.addWidget(slivar_group)

        # Exomiser TOP5 テーブル
        exomiser_top5_group = QGroupBox("Exomiser TOP5 候補遺伝子")
        exomiser_top5_layout = QVBoxLayout()
        self.exomiser_top5_table = QTableWidget()
        self.exomiser_top5_table.setColumnCount(5)
        self.exomiser_top5_table.setHorizontalHeaderLabels([
            "Rank", "Gene", "遺伝形式", "Combined Score", "Pheno Score"
        ])
        self.exomiser_top5_table.horizontalHeader().setStretchLastSection(True)
        self.exomiser_top5_table.setAlternatingRowColors(True)
        self.exomiser_top5_table.setMaximumHeight(180)
        self.exomiser_top5_table.cellDoubleClicked.connect(self.open_exomiser_report)
        exomiser_top5_layout.addWidget(self.exomiser_top5_table)

        # Exomiser HTMLレポートを開くボタン
        exomiser_btn_layout = QHBoxLayout()
        exomiser_btn_layout.addStretch()
        self.open_exomiser_html_btn = QPushButton("Exomiser HTMLレポートを開く")
        self.open_exomiser_html_btn.setCursor(Qt.PointingHandCursor)
        self.open_exomiser_html_btn.clicked.connect(self.open_exomiser_html)
        self.open_exomiser_html_btn.setEnabled(False)
        exomiser_btn_layout.addWidget(self.open_exomiser_html_btn)
        exomiser_top5_layout.addLayout(exomiser_btn_layout)

        exomiser_top5_group.setLayout(exomiser_top5_layout)
        vs_main_layout.addWidget(exomiser_top5_group)

        self._exomiser_html_path = ""

        vs_main_layout.addStretch()
        results_tabs.addTab(variant_stats_tab, "変異統計")

        results_layout.addWidget(results_tabs)
        results_group.setLayout(results_layout)
        main_layout.addWidget(results_group)

        # ステータスバー
        self.statusBar().showMessage("Ready")

        # メニューバー
        self.setup_menu()

    def setup_menu(self):
        """メニューバーをセットアップ"""
        menubar = self.menuBar()

        # ファイルメニュー
        file_menu = menubar.addMenu("File")

        load_action = QAction("Load Config...", self)
        load_action.triggered.connect(self.load_config)
        file_menu.addAction(load_action)

        save_action = QAction("Save Config...", self)
        save_action.triggered.connect(self.save_config)
        file_menu.addAction(save_action)

        file_menu.addSeparator()

        exit_action = QAction("Exit", self)
        exit_action.triggered.connect(self.close)
        file_menu.addAction(exit_action)

        # ヘルプメニュー
        help_menu = menubar.addMenu("Help")

        about_action = QAction("About", self)
        about_action.triggered.connect(self.show_about)
        help_menu.addAction(about_action)

    def setup_style(self):
        """スタイルを設定"""
        self.setStyleSheet("""
            QMainWindow {
                background-color: #ecf0f1;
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
                color: #2c3e50;
            }
            QLineEdit {
                padding: 5px;
                border: 1px solid #bdc3c7;
                border-radius: 3px;
            }
            QLineEdit:focus {
                border: 2px solid #3498db;
            }
            QPushButton {
                padding: 5px 15px;
                border: none;
                border-radius: 3px;
                background-color: #3498db;
                color: white;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
            QComboBox {
                padding: 5px;
                border: 1px solid #bdc3c7;
                border-radius: 3px;
            }
            QSpinBox, QDoubleSpinBox {
                padding: 5px;
                border: 1px solid #bdc3c7;
                border-radius: 3px;
            }
            QProgressBar {
                border: 1px solid #bdc3c7;
                border-radius: 5px;
                text-align: center;
            }
            QProgressBar::chunk {
                background-color: #1a8535;
                border-radius: 5px;
            }
            QTextEdit {
                border: 1px solid #bdc3c7;
                border-radius: 3px;
                background-color: #2c3e50;
                color: #ecf0f1;
            }
        """)

    def set_analysis_mode(self, mode: str):
        """解析モードを切り替え (trio/singleton)"""
        self.analysis_mode = mode

        if mode == "trio":
            self.trio_radio.setChecked(True)
            self.singleton_radio.setChecked(False)
            # Trio: 全サンプル表示
            self.proband_widget.setVisible(True)
            self.father_widget.setVisible(True)
            self.mother_widget.setVisible(True)
            self.proband_widget.setTitle("Proband (Child)")
            self.statusBar().showMessage("Mode: Trio Analysis (3 samples)")
        else:
            self.trio_radio.setChecked(False)
            self.singleton_radio.setChecked(True)
            # Singleton: Probandのみ表示
            self.proband_widget.setVisible(True)
            self.father_widget.setVisible(False)
            self.mother_widget.setVisible(False)
            self.proband_widget.setTitle("Sample")
            self.statusBar().showMessage("Mode: Singleton Analysis (1 sample)")

    def show_vep_preset_info(self):
        """VEPプリセットの詳細説明を表示（大画面ダイアログ）"""
        dialog = VEPPresetDetailDialog(self)
        dialog.exec_()

    def open_pipeline_settings(self):
        """Pipeline Settings GUIを開く"""
        if PipelineSettingsGUI is None:
            QMessageBox.warning(
                self,
                "エラー",
                "Pipeline Settings GUIが見つかりません。\npipeline_settings_gui.pyが同じディレクトリにあることを確認してください。"
            )
            return

        dialog = PipelineSettingsGUI(self)
        # 現在の設定をダイアログに反映
        dialog.current_settings = self.pipeline_settings.copy()
        dialog.load_preset("custom")  # カスタムモードで開く

        if dialog.exec_() == QDialog.Accepted:
            # 設定を保存（Nextflow設定を含む）
            self.pipeline_settings = dialog.get_settings()
            # サマリーを更新
            self.update_settings_summary()
            # エンジンラベル更新
            self._update_engine_label()
            # メインGUIの設定も更新
            self.apply_settings_to_main_ui()

    def update_settings_summary(self):
        """設定サマリーラベルを更新"""
        s = self.pipeline_settings

        # プリセット名を特定
        preset_name = "CUSTOM"
        if PRESETS:
            for key, data in PRESETS.items():
                if key != "custom" and s == data.get("settings", {}):
                    preset_name = data.get("name", key.upper())
                    break
        self.current_preset_label.setText(f"📝 プリセット: {preset_name}")

        # Variant Caller
        if s.get("run_deepvariant", True) and s.get("run_gatk", True):
            self.summary_caller_label.setText("DeepVariant + GATK")
        elif s.get("run_deepvariant", True):
            self.summary_caller_label.setText("DeepVariant のみ")
        else:
            self.summary_caller_label.setText("GATK のみ")

        # VEP Preset
        self.summary_vep_label.setText(s.get("vep_annotation_preset", "COMPREHENSIVE"))

        # VEP Threads
        self.summary_vep_threads_label.setText(str(s.get("vep_fork", 20)))

        # Parse Method (固定: pysam)
        self.summary_parse_label.setText("pysam")

        # AF Filter
        af_max = s.get("parse_af_max", 0.01)
        self.summary_af_label.setText(f"{af_max * 100:.1f}%")

        # Excel Outputs Count
        excel_count = sum([
            1 if s.get("excel_vep_full", True) else 0,
            1 if s.get("excel_af_filtered", True) else 0,
            1 if s.get("excel_slivar", True) else 0,
            1 if s.get("excel_high_impact", True) else 0,
            1 if s.get("excel_clinvar_plp", True) else 0,
            1 if s.get("excel_hgmd_dm", True) else 0,
            1 if s.get("excel_alphamissense", True) else 0,
            1 if s.get("excel_spliceai", True) else 0,
            1 if s.get("excel_revel", True) else 0,
            1 if s.get("excel_cadd", True) else 0,
            1 if s.get("excel_popeve", False) else 0,
        ])
        self.summary_excel_label.setText(f"{excel_count}種類")

        # 拡張解析モジュール
        modules = []
        if s.get("run_cnvkit", True):
            modules.append("CNVkit")
        if s.get("run_gatk_gcnv", True):
            modules.append("GATK gCNV")
        if s.get("run_clincnv", False):
            modules.append("ClinCNV")
        if s.get("run_excavator2", False):
            modules.append("Excavator2")
        if s.get("run_expansion_hunter", True):
            modules.append("ExpansionHunter")
        if s.get("run_sv_analysis", True):
            modules.append("SV")
        if s.get("run_mosaic", False):
            modules.append("Mosaic")
        if s.get("run_mtdna", False):
            modules.append("mtDNA")
        if s.get("run_megane", False):
            modules.append("MEGAnE")
        if s.get("run_kinship_analysis", True):
            modules.append("Kinship")
        if s.get("run_promoterai", False):
            modules.append("PromoterAI")
        self.summary_modules_label.setText(", ".join(modules) if modules else "なし")

    def apply_settings_to_main_ui(self):
        """Pipeline Configの設定をメインUIに反映"""
        s = self.pipeline_settings

        # Variant Caller
        if s.get("run_deepvariant", True) and s.get("run_gatk", True):
            self.caller_combo.setCurrentIndex(0)  # Both
        elif s.get("run_deepvariant", True):
            self.caller_combo.setCurrentIndex(1)  # DV only
        else:
            self.caller_combo.setCurrentIndex(2)  # GATK only

        # VEP Threads
        self.vep_fork_spin.setValue(s.get("vep_fork", 20))

        # VEP Preset
        vep_preset = s.get("vep_annotation_preset", "COMPREHENSIVE")
        for i in range(self.vep_preset_combo.count()):
            if self.vep_preset_combo.itemData(i) == vep_preset:
                self.vep_preset_combo.setCurrentIndex(i)
                break

        # GPU数
        self.gpu_spin.setValue(s.get("num_gpus", 1))

        # Quality Filter
        self.min_dp_spin.setValue(s.get("min_dp", 10))
        self.gq_strict_spin.setValue(s.get("gq_strict", 20))
        self.gq_loose_spin.setValue(s.get("gq_loose", 10))
        self.af_max_spin.setValue(s.get("af_gnomad_max", 0.01))

        # Extended Analysis (Modulesタブ) のチェックボックスをpipeline_settingsと同期
        self.run_expansion_hunter_cb.setChecked(s.get("run_expansion_hunter", True))
        self.run_gatk_gcnv_cb.setChecked(s.get("run_gatk_gcnv", True))
        self.run_mosaic_cb.setChecked(s.get("run_mosaic", False))
        if hasattr(self, 'use_parabricks_mutect_cb'):
            self.use_parabricks_mutect_cb.setChecked(s.get("use_parabricks_mutect", True))
        self.run_mtdna_cb.setChecked(s.get("run_mtdna", False))
        self.run_kinship_cb.setChecked(s.get("run_kinship_analysis", True))
        self.run_megane_cb.setChecked(s.get("run_megane", False))
        self.run_promoterai_cb.setChecked(s.get("run_promoterai", False))

    def show_pipeline_explanation(self):
        """パイプラインの詳細説明を表示"""
        dialog = PipelineExplanationDialog(self)
        dialog.exec_()

    def browse_output_dir(self):
        """出力ディレクトリを選択"""
        start_dir = "/data"
        if self.output_dir_edit.text():
            start_dir = self.output_dir_edit.text()
        dialog = QFileDialog(self, "Select Output Directory", start_dir)
        dialog.setFileMode(QFileDialog.Directory)
        dialog.setOption(QFileDialog.ShowDirsOnly, True)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            dirs = dialog.selectedFiles()
            if dirs:
                self.output_dir_edit.setText(dirs[0])

    def browse_ped_file(self):
        """PEDファイルを選択"""
        start_dir = "/data"
        if self.ped_file_edit.text():
            start_dir = os.path.dirname(self.ped_file_edit.text())
        dialog = QFileDialog(self, "Select PED File", start_dir)
        dialog.setNameFilter("PED files (*.ped);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                self.ped_file_edit.setText(files[0])

    def auto_generate_ped(self):
        """サンプル情報からPEDファイルを自動生成"""
        # 出力ディレクトリを確認
        output_dir = self.output_dir_edit.text().strip()
        if not output_dir:
            QMessageBox.warning(self, "Error", "出力ディレクトリを先に指定してください")
            return

        if self.analysis_mode == "singleton":
            # Singletonモード
            proband = self.proband_widget.get_data()
            if not proband['id']:
                QMessageBox.warning(self, "Error", "サンプルIDを入力してください")
                return

            # PED生成 (Singletonは単一行)
            os.makedirs(output_dir, exist_ok=True)
            ped_path = os.path.join(output_dir, f"{proband['id']}.ped")
            with open(ped_path, 'w') as f:
                # Family  Individual  Father  Mother  Sex  Phenotype
                # Sex: 0=unknown, 1=male, 2=female
                # Phenotype: 0=unknown, 1=unaffected, 2=affected
                f.write(f"FAM001\t{proband['id']}\t0\t0\t0\t2\n")

            self.ped_file_edit.setText(ped_path)
            self.log(f"PEDファイルを自動生成しました: {ped_path}")
            QMessageBox.information(self, "Success", f"PEDファイルを生成しました:\n{ped_path}")

        else:
            # Trioモード
            proband = self.proband_widget.get_data()
            father = self.father_widget.get_data()
            mother = self.mother_widget.get_data()

            # バリデーション
            if not all([proband['id'], father['id'], mother['id']]):
                QMessageBox.warning(self, "Error",
                    "Trio解析にはProband、Father、MotherのサンプルIDが必要です")
                return

            # 重複チェック
            if proband['id'] == father['id'] or proband['id'] == mother['id'] or father['id'] == mother['id']:
                QMessageBox.warning(self, "Error",
                    "サンプルIDが重複しています。各サンプルには一意のIDが必要です")
                return

            # PED生成
            os.makedirs(output_dir, exist_ok=True)
            family_id = proband['id'].split('_')[0] if '_' in proband['id'] else "FAM001"
            ped_path = os.path.join(output_dir, f"{family_id}_trio.ped")

            with open(ped_path, 'w') as f:
                # Family  Individual  Father  Mother  Sex  Phenotype
                # Father: no parents (0), Male (1), Unaffected (1)
                f.write(f"{family_id}\t{father['id']}\t0\t0\t1\t1\n")
                # Mother: no parents (0), Female (2), Unaffected (1)
                f.write(f"{family_id}\t{mother['id']}\t0\t0\t2\t1\n")
                # Proband: has parents, Sex unknown (0), Affected (2)
                f.write(f"{family_id}\t{proband['id']}\t{father['id']}\t{mother['id']}\t0\t2\n")

            self.ped_file_edit.setText(ped_path)
            self.log(f"Trio PEDファイルを自動生成しました: {ped_path}")
            QMessageBox.information(self, "Success",
                f"Trio PEDファイルを生成しました:\n{ped_path}\n\n"
                f"Family: {family_id}\n"
                f"Father: {father['id']} (unaffected)\n"
                f"Mother: {mother['id']} (unaffected)\n"
                f"Proband: {proband['id']} (affected)")

    def validate_inputs(self):
        """入力を検証"""
        errors = []

        # サンプル入力チェック (モードに応じて)
        if not self.proband_widget.is_valid():
            sample_name = "Sample" if self.analysis_mode == "singleton" else "Proband"
            errors.append(f"{sample_name} information is incomplete")

        if self.analysis_mode == "trio":
            if not self.father_widget.is_valid():
                errors.append("Father information is incomplete")
            if not self.mother_widget.is_valid():
                errors.append("Mother information is incomplete")

            # サンプルID重複チェック（重要！GLnexusエラー防止）
            proband_id = self.proband_widget.get_data()['id']
            father_id = self.father_widget.get_data()['id']
            mother_id = self.mother_widget.get_data()['id']

            if proband_id and father_id and proband_id == father_id:
                errors.append(f"ERROR: Proband ID and Father ID are identical ('{proband_id}'). Each sample must have a unique ID!")
            if proband_id and mother_id and proband_id == mother_id:
                errors.append(f"ERROR: Proband ID and Mother ID are identical ('{proband_id}'). Each sample must have a unique ID!")
            if father_id and mother_id and father_id == mother_id:
                errors.append(f"ERROR: Father ID and Mother ID are identical ('{father_id}'). Each sample must have a unique ID!")

        # 出力ディレクトリチェック
        if not self.output_dir_edit.text().strip():
            errors.append("Output directory is not specified")

        # FASTQファイル存在チェック
        samples_to_check = [(self.proband_widget, "Sample" if self.analysis_mode == "singleton" else "Proband")]
        if self.analysis_mode == "trio":
            samples_to_check.extend([
                (self.father_widget, "Father"),
                (self.mother_widget, "Mother")
            ])

        for widget, name in samples_to_check:
            data = widget.get_data()
            if data['r1'] and not os.path.exists(data['r1']):
                errors.append(f"{name} R1 file not found: {data['r1']}")
            if data['r2'] and not os.path.exists(data['r2']):
                errors.append(f"{name} R2 file not found: {data['r2']}")

        # エンジン固有のバリデーション
        engine = self.pipeline_settings.get("execution_engine", "bash")
        if engine == "nextflow" and NEXTFLOW_AVAILABLE:
            main_nf = self.pipeline_settings.get("nf_main_nf", "/home/user/NGS/nextflow/main.nf")
            if not os.path.exists(main_nf):
                errors.append(f"Nextflow main.nf not found: {main_nf}")
            nf_binary = self.pipeline_settings.get("nf_binary", "") or find_nextflow_binary()
            if not nf_binary:
                errors.append("Nextflow binary not found. Set path in Settings > Nextflow tab.")

        if errors:
            QMessageBox.warning(self, "Validation Error", "\n".join(errors))
            return False
        else:
            QMessageBox.information(self, "Validation", "All inputs are valid!")
            return True

    def generate_config(self):
        """設定ファイルを生成"""
        output_dir = self.output_dir_edit.text().strip()

        # 設定ファイルのパス
        config_dir = os.path.join(output_dir, "config")
        os.makedirs(config_dir, exist_ok=True)

        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        mode_prefix = "singleton" if self.analysis_mode == "singleton" else "trio"
        config_file = os.path.join(config_dir, f"{mode_prefix}_config_{timestamp}.txt")

        # 設定ファイルを書き込み
        proband = self.proband_widget.get_data()

        with open(config_file, 'w') as f:
            f.write(f"# NGS Pipeline v6 Configuration ({self.analysis_mode.upper()} mode)\n")
            f.write(f"# Generated: {datetime.now().isoformat()}\n\n")

            if self.analysis_mode == "singleton":
                f.write(f"SAMPLE_ID\t{proband['id']}\t{proband['r1']}\t{proband['r2']}\n")
            else:
                father = self.father_widget.get_data()
                mother = self.mother_widget.get_data()

                # サンプルID重複チェック（Config生成前の最終確認）
                if proband['id'] == father['id'] or proband['id'] == mother['id'] or father['id'] == mother['id']:
                    raise ValueError(f"Duplicate Sample IDs detected! PROBAND={proband['id']}, FATHER={father['id']}, MOTHER={mother['id']}")

                f.write(f"PROBAND_ID\t{proband['id']}\t{proband['r1']}\t{proband['r2']}\n")
                f.write(f"FATHER_ID\t{father['id']}\t{father['r1']}\t{father['r2']}\n")
                f.write(f"MOTHER_ID\t{mother['id']}\t{mother['r1']}\t{mother['r2']}\n")

            f.write(f"OUTPUT_DIR\t{output_dir}\n")

            ped_file = self.ped_file_edit.text().strip()
            if ped_file:
                f.write(f"PED_FILE\t{ped_file}\n")

            hpo_terms = self.hpo_edit.text().strip()
            if hpo_terms:
                f.write(f"HPO_TERMS\t{hpo_terms}\n")

        self.log(f"Config file generated: {config_file}")
        return config_file

    @staticmethod
    def _sanitize_shell_value(value: str, allowed_pattern: str = r'^[a-zA-Z0-9_.,-]+$') -> str:
        """シェルスクリプトに埋め込む値をホワイトリストで検証"""
        import re
        value = str(value).strip()
        if not value:
            return ""
        if not re.match(allowed_pattern, value):
            raise ValueError(f"Invalid value for shell embedding: {value!r}")
        return value

    @staticmethod
    def _sanitize_path_value(path: str) -> str:
        """パス値をサニタイズ（シェルメタ文字を除去、パス区切り文字は許可）"""
        import re
        path = str(path).strip()
        if not path:
            return ""
        if not re.match(r'^[a-zA-Z0-9_./ -]+$', path):
            raise ValueError(f"Invalid path for shell embedding: {path!r}")
        return path

    def generate_modified_script(self):
        """カスタム設定を反映したスクリプトを生成"""
        import shlex
        output_dir = self.output_dir_edit.text().strip()
        script_dir = os.path.join(output_dir, "scripts")
        os.makedirs(script_dir, exist_ok=True)

        # 解析モードに応じてスクリプトを選択 (v6統一)
        if self.analysis_mode == "singleton":
            original_script = "/home/user/NGS/scripts/run_singleton_pipeline_v6_optimized.sh"
            script_name = "singleton_pipeline"
        else:
            original_script = "/home/user/NGS/scripts/run_trio_pipeline_v6_optimized.sh"
            script_name = "trio_pipeline"

        with open(original_script, 'r') as f:
            script_content = f.read()

        # カスタム設定を適用
        caller_idx = self.caller_combo.currentIndex()
        if caller_idx == 1:  # DeepVariant only
            script_content = script_content.replace('RUN_DEEPVARIANT=true', 'RUN_DEEPVARIANT=true')
            script_content = script_content.replace('RUN_GATK=true', 'RUN_GATK=false')
        elif caller_idx == 2:  # GATK only
            script_content = script_content.replace('RUN_DEEPVARIANT=true', 'RUN_DEEPVARIANT=false')
            script_content = script_content.replace('RUN_GATK=true', 'RUN_GATK=true')

        # Resume From設定 (新機能) - ホワイトリストバリデーション
        resume_step = self.resume_combo.currentData()
        if resume_step:
            safe_resume = self._sanitize_shell_value(str(resume_step))
            script_content = script_content.replace(
                'RESUME_FROM=""',
                f'RESUME_FROM="{safe_resume}"'
            )

        # VEP Annotation Preset (新機能) - ホワイトリストバリデーション
        vep_preset = self.vep_preset_combo.currentData()
        safe_preset = self._sanitize_shell_value(str(vep_preset), r'^[A-Z_]+$')
        script_content = script_content.replace(
            'VEP_ANNOTATION_PRESET="COMPREHENSIVE"',
            f'VEP_ANNOTATION_PRESET="{safe_preset}"'
        )
        # 別の形式も対応
        script_content = script_content.replace(
            'VEP_ANNOTATION_PRESET="${VEP_ANNOTATION_PRESET:-COMPREHENSIVE}"',
            f'VEP_ANNOTATION_PRESET="{safe_preset}"'
        )

        # VEP Fork (正規表現で最初のマッチのみ置換)
        import re
        script_content = re.sub(
            r'VEP_FORK=\d+',
            f'VEP_FORK={self.vep_fork_spin.value()}',
            script_content,
            count=1
        )

        # GPU数
        script_content = script_content.replace(
            'NUM_GPUS=1',
            f'NUM_GPUS={self.gpu_spin.value()}'
        )

        # フィルタ設定
        script_content = script_content.replace(
            'MIN_DP=10',
            f'MIN_DP={self.min_dp_spin.value()}'
        )
        script_content = script_content.replace(
            'GQ_STRICT=20',
            f'GQ_STRICT={self.gq_strict_spin.value()}'
        )
        script_content = script_content.replace(
            'GQ_LOOSE=10',
            f'GQ_LOOSE={self.gq_loose_spin.value()}'
        )
        script_content = script_content.replace(
            'AF_GNOMAD_MAX=0.01',
            f'AF_GNOMAD_MAX={self.af_max_spin.value()}'
        )

        # --- パース解析・フィルタリング設定 (新規追加) ---
        # パース方法 (固定: pysam)
        script_content = script_content.replace(
            'PARSE_METHOD=${PARSE_METHOD:-split-vep}',
            'PARSE_METHOD="pysam"'
        )
        script_content = script_content.replace(
            'PARSE_METHOD="split-vep"',
            'PARSE_METHOD="pysam"'
        )

        # 病原性フィルタリングフラグ
        script_content = script_content.replace(
            'FILTER_CLINVAR_PLP=${FILTER_CLINVAR_PLP:-true}',
            f'FILTER_CLINVAR_PLP={"true" if self.filter_clinvar_plp_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'FILTER_HGMD_DM=${FILTER_HGMD_DM:-true}',
            f'FILTER_HGMD_DM={"true" if self.filter_hgmd_dm_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'FILTER_ALPHAMISSENSE=${FILTER_ALPHAMISSENSE:-true}',
            f'FILTER_ALPHAMISSENSE={"true" if self.filter_alphamissense_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'FILTER_SPLICEAI=${FILTER_SPLICEAI:-true}',
            f'FILTER_SPLICEAI={"true" if self.filter_spliceai_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'FILTER_POPEVE=${FILTER_POPEVE:-false}',
            f'FILTER_POPEVE={"true" if self.filter_popeve_cb.isChecked() else "false"}'
        )

        # 閾値設定
        script_content = script_content.replace(
            'SPLICEAI_THRESHOLD=0.5',
            f'SPLICEAI_THRESHOLD={self.spliceai_threshold_spin.value()}'
        )
        script_content = script_content.replace(
            'ALPHAMISSENSE_THRESHOLD=0.9',
            f'ALPHAMISSENSE_THRESHOLD={self.alphamissense_threshold_spin.value()}'
        )
        script_content = script_content.replace(
            'POPEVE_THRESHOLD=0.5',
            f'POPEVE_THRESHOLD={self.popeve_threshold_spin.value()}'
        )
        script_content = script_content.replace(
            'REVEL_THRESHOLD=0.5',
            f'REVEL_THRESHOLD={self.revel_threshold_spin.value()}'
        )
        script_content = script_content.replace(
            'CADD_THRESHOLD=20',
            f'CADD_THRESHOLD={self.cadd_threshold_spin.value()}'
        )

        # スキップステップ（英数字とカンマのみ許可）
        skip_steps = self.skip_edit.text().strip()
        if skip_steps:
            safe_skip = self._sanitize_shell_value(skip_steps, r'^[a-zA-Z0-9_,.-]+$')
            script_content = script_content.replace(
                'SKIP_STEPS=""',
                f'SKIP_STEPS="{safe_skip}"'
            )

        # Exomiser設定
        script_content = script_content.replace(
            'EXOMISER_FREQ_MAX=1.0',
            f'EXOMISER_FREQ_MAX={self.exomiser_freq_spin.value()}'
        )
        script_content = script_content.replace(
            'EXOMISER_NUM_GENES=50',
            f'EXOMISER_NUM_GENES={self.exomiser_genes_spin.value()}'
        )
        script_content = script_content.replace(
            'EXOMISER_VARIANT_EFFECT_FILTER=${EXOMISER_VARIANT_EFFECT_FILTER:-true}',
            f'EXOMISER_VARIANT_EFFECT_FILTER={"true" if self.exomiser_variant_effect_filter_cb.isChecked() else "false"}'
        )

        # 拡張解析モジュール設定
        # 注: RUN_EXPANSION_HUNTER, RUN_GATK_GCNV, RUN_MOSAIC, RUN_MTDNA, RUN_KINSHIP_ANALYSIS,
        #     RUN_MEGANE, RUN_PROMOTERAI は advanced_modules dict で一元管理（二重置換防止）
        #     チェックボックス状態は上記の pipeline_settings 同期で反映済み

        # ClinCNV/Excavator2/AnnotSV設定 → advanced_modules dict で一元管理
        # （直接replaceは削除済み: 二重置換によるバグ防止）

        # Excavator2 TARGET_BED 設定（パスバリデーション付き）
        excavator2_target_bed = self.pipeline_settings.get("excavator2_target_bed", "")
        if excavator2_target_bed:
            safe_bed = self._sanitize_path_value(excavator2_target_bed)
            # TARGET_BEDが指定されている場合、スクリプトに設定
            script_content = script_content.replace(
                'TARGET_BED=${TARGET_BED:-}',
                f'TARGET_BED="{safe_bed}"'
            )
            script_content = script_content.replace(
                'TARGET_BED=""',
                f'TARGET_BED="{safe_bed}"'
            )
            # ANALYSIS_MODEもWESに設定（先頭一致のみ）
            script_content = script_content.replace(
                'ANALYSIS_MODE=${ANALYSIS_MODE:-wgs}',
                'ANALYSIS_MODE="wes"',
                1
            )
            script_content = script_content.replace(
                'ANALYSIS_MODE="wgs"',
                'ANALYSIS_MODE="wes"',
                1
            )

        # Modulesタブのチェックボックス状態をpipeline_settingsに同期
        # （advanced_modules dictが一元的にスクリプト置換を行うため、ここで同期する）
        self.pipeline_settings["run_mosaic"] = self.run_mosaic_cb.isChecked()
        self.pipeline_settings["run_mtdna"] = self.run_mtdna_cb.isChecked()
        self.pipeline_settings["run_kinship_analysis"] = self.run_kinship_cb.isChecked()
        self.pipeline_settings["run_megane"] = self.run_megane_cb.isChecked()
        self.pipeline_settings["run_promoterai"] = self.run_promoterai_cb.isChecked()
        self.pipeline_settings["run_expansion_hunter"] = self.run_expansion_hunter_cb.isChecked()
        self.pipeline_settings["run_gatk_gcnv"] = self.run_gatk_gcnv_cb.isChecked()
        use_pb_mutect = self.use_parabricks_mutect_cb.isChecked() if hasattr(self, 'use_parabricks_mutect_cb') else True
        self.pipeline_settings["use_parabricks_mutect"] = use_pb_mutect
        self.pipeline_settings["use_gatk_mutect2"] = not use_pb_mutect

        # Parabricks/Mutect2 設定 (advanced_modulesに含まれない個別設定)
        script_content = script_content.replace(
            'USE_PARABRICKS_MUTECT=${USE_PARABRICKS_MUTECT:-true}',
            f'USE_PARABRICKS_MUTECT={"true" if use_pb_mutect else "false"}'
        )
        script_content = script_content.replace(
            'USE_GATK_MUTECT2=${USE_GATK_MUTECT2:-false}',
            f'USE_GATK_MUTECT2={"true" if not use_pb_mutect else "false"}'
        )

        # SV解析設定 (run_sv_analysisフラグとスクリプトの連携)
        run_sv = self.pipeline_settings.get("run_sv_analysis", True)
        script_content = script_content.replace(
            'RUN_SV=1',
            f'RUN_SV={"1" if run_sv else "0"}'
        )
        script_content = script_content.replace(
            'RUN_SV=${RUN_SV:-1}',
            f'RUN_SV={"1" if run_sv else "0"}'
        )

        # --- CNV/SV/ME個別ツール設定 ---
        # RUN_CNVKIT, RUN_MANTA, RUN_DELLY, RUN_SMOOVE, RUN_MEGANE は
        # advanced_modules dict で一元管理（直接replaceによる二重置換を排除）

        # Fast Mode設定 (新機能)
        script_content = script_content.replace(
            'SKIP_SPLICEAI=false',
            f'SKIP_SPLICEAI={"true" if self.skip_spliceai_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'SKIP_HGMD=false',
            f'SKIP_HGMD={"true" if self.skip_hgmd_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'SKIP_G2P=false',
            f'SKIP_G2P={"true" if self.skip_g2p_cb.isChecked() else "false"}'
        )
        script_content = script_content.replace(
            'SKIP_DBNSFP_GENE=false',
            f'SKIP_DBNSFP_GENE={"true" if self.skip_dbnsfp_gene_cb.isChecked() else "false"}'
        )

        # VEP高速化設定
        use_ramdisk = self.pipeline_settings.get("use_vep_ramdisk", True)
        script_content = script_content.replace(
            'USE_VEP_RAMDISK=${USE_VEP_RAMDISK:-true}',
            f'USE_VEP_RAMDISK={"true" if use_ramdisk else "false"}'
        )

        # --- Excel出力フラグ (pipeline_settingsから取得) ---
        s = self.pipeline_settings
        
        # Excel出力フラグを反映
        excel_flags = {
            'EXCEL_VEP_FULL': s.get("excel_vep_full", True),
            'EXCEL_AF_FILTERED': s.get("excel_af_filtered", True),
            'EXCEL_SLIVAR': s.get("excel_slivar", True),
            'EXCEL_HIGH_IMPACT': s.get("excel_high_impact", True),
            'EXCEL_CLINVAR_PLP': s.get("excel_clinvar_plp", True),
            'EXCEL_HGMD_DM': s.get("excel_hgmd_dm", True),
            'EXCEL_ALPHAMISSENSE': s.get("excel_alphamissense", True),
            'EXCEL_SPLICEAI': s.get("excel_spliceai", True),
            'EXCEL_REVEL': s.get("excel_revel", True),
            'EXCEL_CADD': s.get("excel_cadd", True),
            'EXCEL_POPEVE': s.get("excel_popeve", True),
            'EXCEL_ROW_HIGHLIGHT': s.get("excel_row_highlight", True),
        }
        
        for flag_name, flag_value in excel_flags.items():
            # デフォルト値付きのパターンも置換
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-true}}',
                f'{flag_name}={str(flag_value).lower()}'
            )
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-false}}',
                f'{flag_name}={str(flag_value).lower()}'
            )
            # 直接代入のパターンも置換
            script_content = script_content.replace(
                f'{flag_name}=true',
                f'{flag_name}={str(flag_value).lower()}'
            )
            script_content = script_content.replace(
                f'{flag_name}=false',
                f'{flag_name}={str(flag_value).lower()}'
            )
        
        # --- フィルタリングフラグ (pipeline_settingsから取得) ---
        filter_flags = {
            'FILTER_CLINVAR_PLP': s.get("filter_clinvar_plp", True),
            'FILTER_HGMD_DM': s.get("filter_hgmd_dm", True),
            'FILTER_ALPHAMISSENSE': s.get("filter_alphamissense", True),
            'FILTER_SPLICEAI': s.get("filter_spliceai", True),
            'FILTER_POPEVE': s.get("filter_popeve", False),
            'FILTER_REVEL': s.get("filter_revel", True),
            'FILTER_CADD': s.get("filter_cadd", True),
        }
        
        for flag_name, flag_value in filter_flags.items():
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-true}}',
                f'{flag_name}={str(flag_value).lower()}'
            )
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-false}}',
                f'{flag_name}={str(flag_value).lower()}'
            )
            script_content = script_content.replace(
                f'{flag_name}=true',
                f'{flag_name}={str(flag_value).lower()}'
            )
            script_content = script_content.replace(
                f'{flag_name}=false',
                f'{flag_name}={str(flag_value).lower()}'
            )
        
        # --- 閾値設定 (pipeline_settingsから取得) ---
        thresholds = {
            'ALPHAMISSENSE_THRESHOLD': s.get("parse_am_threshold", 0.9),
            'SPLICEAI_THRESHOLD': s.get("parse_spliceai_threshold", 0.5),
            'POPEVE_THRESHOLD': s.get("parse_popeve_threshold", 0.5),
            'REVEL_THRESHOLD': s.get("revel_threshold", 0.5),
            'CADD_THRESHOLD': s.get("cadd_threshold", 20.0),
        }
        
        for threshold_name, threshold_value in thresholds.items():
            # 数値パターンを置換
            script_content = re.sub(
                rf'{threshold_name}=[\d.]+',
                f'{threshold_name}={threshold_value}',
                script_content
            )
        
        # --- AFフィルタリング設定 (pipeline_settingsから取得) ---
        af_settings = {
            'AF_GNOMAD_MAX': s.get("parse_af_max", 0.01),
            'AF_NHOMALT_MAX': s.get("parse_nhomalt_max", 5),
            'AF_FILTER_COLUMN': s.get("af_filter_column", "MAX_AF"),
        }
        
        script_content = script_content.replace(
            'AF_GNOMAD_MAX=0.01',
            f'AF_GNOMAD_MAX={af_settings["AF_GNOMAD_MAX"]}'
        )
        script_content = script_content.replace(
            'AF_NHOMALT_MAX=5',
            f'AF_NHOMALT_MAX={int(af_settings["AF_NHOMALT_MAX"])}'
        )
        script_content = script_content.replace(
            'AF_FILTER_COLUMN="${AF_FILTER_COLUMN:-MAX_AF}"',
            f'AF_FILTER_COLUMN="{af_settings["AF_FILTER_COLUMN"]}"'
        )
        
        # --- VEP設定 (pipeline_settingsから取得) ---
        vep_settings = {
            'VEP_FORK': s.get("vep_fork", 20),
            'VEP_BUFFER_SIZE': s.get("vep_buffer_size", 15000),
            'VEP_ANNOTATION_PRESET': s.get("vep_annotation_preset", "COMPREHENSIVE"),
        }
        
        # VEP_FORKは既に処理済みだが、念のため再設定
        script_content = re.sub(
            r'VEP_FORK=\d+',
            f'VEP_FORK={vep_settings["VEP_FORK"]}',
            script_content
        )
        
        script_content = script_content.replace(
            'VEP_BUFFER_SIZE=${VEP_BUFFER_SIZE:-15000}',
            f'VEP_BUFFER_SIZE={vep_settings["VEP_BUFFER_SIZE"]}'
        )
        script_content = script_content.replace(
            'VEP_ANNOTATION_PRESET="${VEP_ANNOTATION_PRESET:-COMPREHENSIVE}"',
            f'VEP_ANNOTATION_PRESET="{vep_settings["VEP_ANNOTATION_PRESET"]}"'
        )
        
        # --- VEPプラグイン設定 (pipeline_settingsから取得) ---
        vep_plugins = {
            'SKIP_DBNSFP': not s.get("vep_plugin_dbnsfp", True),
            'SKIP_SPLICEAI': not s.get("vep_plugin_spliceai", True),
            'SKIP_G2P': not s.get("vep_plugin_g2p", True),
            'SKIP_HGMD': not s.get("vep_plugin_hgmd", True),
        }
        
        for flag_name, flag_value in vep_plugins.items():
            script_content = script_content.replace(
                f'{flag_name}=false',
                f'{flag_name}={str(flag_value).lower()}'
            )
            script_content = script_content.replace(
                f'{flag_name}=true',
                f'{flag_name}={str(flag_value).lower()}'
            )
        
        # --- 入力設定 (pipeline_settingsから取得) ---
        input_settings = {
            'INPUT_TYPE': s.get("input_type", "fastq"),
            'BAM_PROBAND': s.get("bam_proband", ""),
            'BAM_FATHER': s.get("bam_father", ""),
            'BAM_MOTHER': s.get("bam_mother", ""),
            'VCF_PROBAND': s.get("vcf_proband", ""),
            'VCF_FATHER': s.get("vcf_father", ""),
            'VCF_MOTHER': s.get("vcf_mother", ""),
            'VCF_CALLER': s.get("vcf_caller", "DeepVariant"),
        }
        
        for flag_name, flag_value in input_settings.items():
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-',
                f'{flag_name}={flag_value}  # GUI設定'
            )
            script_content = script_content.replace(
                f'{flag_name}={flag_value}  # GUI設定',
                f'{flag_name}={flag_value}  # GUI設定'
            )
        
        # --- 拡張解析モジュール設定 (pipeline_settingsから取得) ---
        # RUN_SV_ANALYSISがFalseの場合、SV関連ツールを全て無効化
        # （パイプラインスクリプトの条件ブロックではなくGUI側で制御）
        run_sv = s.get("run_sv_analysis", True)

        advanced_modules = {
            'RUN_CNVKIT': s.get("run_cnvkit", True),
            'RUN_EXOMISER': s.get("run_exomiser", True),
            'RUN_GATK_GCNV': s.get("run_gatk_gcnv", True),
            'RUN_EXPANSION_HUNTER': s.get("run_expansion_hunter", True),
            'RUN_MOSAIC': s.get("run_mosaic", False),
            'RUN_MTDNA': s.get("run_mtdna", False),
            'RUN_SV_ANALYSIS': run_sv,
            'RUN_MANTA': s.get("run_manta", True) if run_sv else False,
            'RUN_DELLY': s.get("run_delly", True) if run_sv else False,
            'RUN_SMOOVE': s.get("run_smoove", True) if run_sv else False,
            'RUN_SURVIVOR': s.get("run_survivor", True) if run_sv else False,
            'RUN_WHATSHAP': s.get("run_whatshap", True) if run_sv else False,
            'RUN_MEGANE': s.get("run_megane", False) if run_sv else False,
            'RUN_PROMOTERAI': s.get("run_promoterai", False),
            'RUN_KINSHIP_ANALYSIS': s.get("run_kinship_analysis", True),
            'RUN_ANNOTSV': s.get("run_annotsv", True),
            'RUN_ANNOTSV_CNVKIT': s.get("run_annotsv_cnvkit", True),
            'RUN_ANNOTSV_MANTA': s.get("run_annotsv_manta", True) if run_sv else False,
            'RUN_ANNOTSV_DELLY': s.get("run_annotsv_delly", True) if run_sv else False,
            'RUN_ANNOTSV_SMOOVE': s.get("run_annotsv_smoove", True) if run_sv else False,
            'RUN_ANNOTSV_SURVIVOR': s.get("run_annotsv_survivor", True) if run_sv else False,
            'RUN_ANNOTSV_GCNV': s.get("run_annotsv_gcnv", True),
            'RUN_ANNOTSV_CLINCNV': s.get("run_annotsv_clincnv", True),
            'RUN_CLINCNV': s.get("run_clincnv", False),
            'RUN_EXCAVATOR2': s.get("run_excavator2", False),
            'RUN_XHMM': s.get("run_xhmm", False),
            'RUN_ANNOTSV_EXCAVATOR2': s.get("run_annotsv_excavator2", True),
        }

        for flag_name, flag_value in advanced_modules.items():
            val = str(flag_value).lower()
            # デフォルト宣言行のみを置換（条件ブロック内のベタ書きは対象外）
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-true}}',
                f'{flag_name}={val}'
            )
            script_content = script_content.replace(
                f'{flag_name}=${{{flag_name}:-false}}',
                f'{flag_name}={val}'
            )
        
        # --- SV解析ツール詳細設定 (pipeline_settingsから取得) ---
        sv_settings = {
            'MANTA_EXOME_MODE': s.get("manta_exome_mode", False),
            'DELLY_EXCLUDE': s.get("delly_exclude", ""),
            'SURVIVOR_DISTANCE': s.get("survivor_distance", 1000),
            'SURVIVOR_MIN_SIZE': s.get("survivor_min_size", 50),
            'SURVIVOR_TYPE': s.get("survivor_type", 1),
            'CTR_BAM_DIR': s.get("ctr_bam_dir", ""),
            'CTR_BAM_PATTERN': s.get("ctr_bam_pattern", ""),
            'AF_REGENERON_MAX': s.get("af_regeneron_max", 0.01),
        }
        
        # MANTA_EXOME_MODE
        script_content = re.sub(
            r'MANTA_EXOME_MODE=\$\{MANTA_EXOME_MODE:-(true|false)\}',
            f'MANTA_EXOME_MODE={str(sv_settings["MANTA_EXOME_MODE"]).lower()}',
            script_content
        )
        script_content = re.sub(
            r'MANTA_EXOME_MODE=(true|false)',
            f'MANTA_EXOME_MODE={str(sv_settings["MANTA_EXOME_MODE"]).lower()}',
            script_content
        )
        
        # DELLY_EXCLUDE
        if sv_settings['DELLY_EXCLUDE']:
            script_content = re.sub(
                r'DELLY_EXCLUDE="[^"]*"',
                f'DELLY_EXCLUDE="{sv_settings["DELLY_EXCLUDE"]}"',
                script_content
            )
            script_content = re.sub(
                r'DELLY_EXCLUDE=\$\{DELLY_EXCLUDE:-[^}]*\}',
                f'DELLY_EXCLUDE="{sv_settings["DELLY_EXCLUDE"]}"',
                script_content
            )
        
        # SURVIVOR設定
        script_content = re.sub(
            r'SURVIVOR_DISTANCE=\d+',
            f'SURVIVOR_DISTANCE={sv_settings["SURVIVOR_DISTANCE"]}',
            script_content
        )
        script_content = re.sub(
            r'SURVIVOR_MIN_SIZE=\d+',
            f'SURVIVOR_MIN_SIZE={sv_settings["SURVIVOR_MIN_SIZE"]}',
            script_content
        )
        script_content = re.sub(
            r'SURVIVOR_TYPE=\d+',
            f'SURVIVOR_TYPE={sv_settings["SURVIVOR_TYPE"]}',
            script_content
        )
        
        # Control BAM設定
        if sv_settings['CTR_BAM_DIR']:
            script_content = re.sub(
                r'CTR_BAM_DIR="[^"]*"',
                f'CTR_BAM_DIR="{sv_settings["CTR_BAM_DIR"]}"',
                script_content
            )
        if sv_settings['CTR_BAM_PATTERN']:
            script_content = re.sub(
                r'CTR_BAM_PATTERN="[^"]*"',
                f'CTR_BAM_PATTERN="{sv_settings["CTR_BAM_PATTERN"]}"',
                script_content
            )
        
        # AF_REGENERON_MAX
        script_content = re.sub(
            r'AF_REGENERON_MAX=\d+\.?\d*',
            f'AF_REGENERON_MAX={sv_settings["AF_REGENERON_MAX"]}',
            script_content
        )

        # 修正スクリプトを保存
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        modified_script = os.path.join(script_dir, f"run_{script_name}_{timestamp}.sh")

        with open(modified_script, 'w') as f:
            f.write(script_content)

        os.chmod(modified_script, 0o755)
        self.log(f"Modified script generated: {modified_script}")

        return modified_script

    def _update_engine_label(self):
        """エンジンラベルの表示を更新"""
        engine = self.pipeline_settings.get("execution_engine", "bash")
        if engine == "nextflow":
            self.engine_label.setText("Nextflow")
            self.engine_label.setStyleSheet("""
                QLabel {
                    background-color: #1a8535;
                    color: white;
                    padding: 4px 12px;
                    border-radius: 10px;
                    font-weight: bold;
                    font-size: 11px;
                }
            """)
        else:
            self.engine_label.setText("Bash")
            self.engine_label.setStyleSheet("""
                QLabel {
                    background-color: #e67e22;
                    color: white;
                    padding: 4px 12px;
                    border-radius: 10px;
                    font-weight: bold;
                    font-size: 11px;
                }
            """)

    def run_pipeline(self):
        """パイプラインを実行（エンジン選択に応じて振り分け）"""
        if not self._disclaimer_accepted:
            if show_clinical_disclaimer is None:
                QMessageBox.warning(
                    self, "Warning",
                    "免責事項ダイアログが利用できません。\n"
                    "Clinical disclaimer dialog is unavailable.\n"
                    "core.widgets モジュールを確認してください。"
                )
                return
            if not show_clinical_disclaimer(self):
                self.statusBar().showMessage("免責事項への同意が必要です / Disclaimer acceptance required")
                return
            self._disclaimer_accepted = True

        if not self.validate_inputs():
            return

        engine = self.pipeline_settings.get("execution_engine", "bash")
        if engine == "nextflow" and NEXTFLOW_AVAILABLE:
            self._run_nextflow_pipeline()
        else:
            self._run_bash_pipeline()

    def _run_bash_pipeline(self):
        """Bashスクリプトでパイプラインを実行（従来モード）"""
        output_dir = self.output_dir_edit.text().strip()
        os.makedirs(output_dir, exist_ok=True)

        try:
            # 設定ファイルとスクリプト生成
            self.config_file = self.generate_config()
            script_path = self.generate_modified_script()

            # UI状態更新
            self.run_btn.setEnabled(False)
            self.stop_btn.setEnabled(True)
            self.progress_bar.setValue(0)
            self.statusBar().showMessage("Pipeline running...")

            mode_name = "Singleton" if self.analysis_mode == "singleton" else "Trio"
            self.log("=" * 60)
            self.log(f"Starting NGS Analysis Pipeline v6 ({mode_name} Mode)")
            self.log(f"Engine: Bash")
            self.log("=" * 60)
            self.log(f"VEP Preset: {self.vep_preset_combo.currentData()}")
            resume_step = self.resume_combo.currentData()
            if resume_step:
                self.log(f"Resuming from: {resume_step}")
            self.log("=" * 60)

            # ワーカースレッド開始
            self.worker = PipelineWorker(self.config_file, script_path)
            self.worker.output_signal.connect(self.log)
            self.worker.finished_signal.connect(self.on_pipeline_finished)
            self.worker.progress_signal.connect(self.progress_bar.setValue)
            self.worker.start()

        except Exception as e:
            self.log(f"Error: {str(e)}")
            QMessageBox.critical(self, "Error", f"Failed to start pipeline: {str(e)}")
            self.run_btn.setEnabled(True)
            self.stop_btn.setEnabled(False)

    def _run_nextflow_pipeline(self):
        """Nextflowでパイプラインを実行"""
        output_dir = self.output_dir_edit.text().strip()
        os.makedirs(output_dir, exist_ok=True)

        try:
            s = self.pipeline_settings

            # Nextflow バイナリ検出
            nf_binary = s.get("nf_binary", "") or find_nextflow_binary()
            if not nf_binary:
                QMessageBox.critical(
                    self, "Error",
                    "Nextflow が見つかりません。\n"
                    "詳細設定 > Nextflow タブでパスを指定してください。"
                )
                return

            main_nf = s.get("nf_main_nf", "/home/user/NGS/nextflow/main.nf")
            if not os.path.exists(main_nf):
                QMessageBox.critical(
                    self, "Error",
                    f"main.nf が見つかりません: {main_nf}\n"
                    "詳細設定 > Nextflow タブでパスを確認してください。"
                )
                return

            # サンプルシート生成
            samplesheet_path = self._generate_samplesheet(output_dir)

            # PEDファイル
            ped_file = ""
            if self.analysis_mode == "trio":
                ped_file = self.ped_edit.text().strip() if hasattr(self, 'ped_edit') else ""

            # HPO terms (optional, for Exomiser)
            hpo_terms = self.hpo_edit.text().strip() if hasattr(self, 'hpo_edit') else ""
            if hpo_terms:
                s["hpo_terms"] = hpo_terms

            # params.yaml 生成
            params_file = generate_params_yaml(
                settings=s,
                mode=self.analysis_mode,
                samplesheet_path=samplesheet_path,
                output_dir=output_dir,
                ped_file=ped_file,
                max_cpus=s.get("nf_max_cpus", 20),
                max_memory=s.get("nf_max_memory", 178),
            )

            # UI状態更新
            self.run_btn.setEnabled(False)
            self.stop_btn.setEnabled(True)
            self.progress_bar.setValue(0)

            mode_name = "Singleton" if self.analysis_mode == "singleton" else "Trio"
            self.statusBar().showMessage(f"Running Nextflow {mode_name} Pipeline...")

            self.log("=" * 60)
            self.log(f"Starting Nextflow {mode_name} Analysis Pipeline")
            self.log(f"Engine: Nextflow")
            self.log(f"Samplesheet: {samplesheet_path}")
            self.log(f"Params: {params_file}")
            self.log("=" * 60)

            # プロファイル
            profiles = s.get("nf_profiles", ["conda", "gpu", "local"])
            resume = s.get("nf_resume", True)
            work_dir = s.get("nf_work_dir", "") or None

            # NextflowWorker 起動
            self.worker = NextflowWorker(
                nextflow_bin=nf_binary,
                main_nf=main_nf,
                params_file=params_file,
                profiles=profiles,
                resume=resume,
                work_dir=work_dir,
                task_name=f"Nextflow {mode_name} Pipeline",
            )
            self.worker.output_signal.connect(self.log)
            # trio GUIのfinished_signalはpyqtSignal(int)だが
            # NextflowWorkerはpyqtSignal(int, str)なのでアダプタ使用
            self.worker.finished_signal.connect(
                lambda rc, _: self.on_pipeline_finished(rc)
            )
            self.worker.progress_signal.connect(self.progress_bar.setValue)
            self.worker.start()

        except Exception as e:
            self.log(f"Error: {str(e)}")
            QMessageBox.critical(self, "Error", f"Failed to start Nextflow pipeline: {str(e)}")
            self.run_btn.setEnabled(True)
            self.stop_btn.setEnabled(False)

    def _generate_samplesheet(self, output_dir: str) -> str:
        """GUI入力からNextflow用サンプルシートCSVを生成"""
        proband = self.proband_widget.get_data()
        if self.analysis_mode == "trio":
            father = self.father_widget.get_data()
            mother = self.mother_widget.get_data()
            samples = {
                "proband": proband,
                "father": father,
                "mother": mother,
            }
        else:
            samples = {"sample": proband}

        return generate_samplesheet_csv(
            mode=self.analysis_mode,
            samples=samples,
            output_dir=output_dir,
        )

    def stop_pipeline(self):
        """パイプラインを停止"""
        if self.worker:
            reply = QMessageBox.question(
                self, "Confirm Stop",
                "Are you sure you want to stop the pipeline?",
                QMessageBox.Yes | QMessageBox.No
            )
            if reply == QMessageBox.Yes:
                self.worker.stop()
                self.log("Pipeline stopped by user")

    def on_pipeline_finished(self, return_code):
        """パイプライン終了時の処理"""
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)

        if return_code == 0:
            self.progress_bar.setValue(100)
            self.statusBar().showMessage("Pipeline completed successfully!")
            self.log("=" * 60)
            self.log("Pipeline completed successfully!")
            self.log("=" * 60)
            
            # 結果を読み込んで表示
            self.load_results()
            
            QMessageBox.information(self, "Success", "Pipeline completed successfully!")
        else:
            self.statusBar().showMessage(f"Pipeline failed with code {return_code}")
            self.log(f"Pipeline failed with exit code: {return_code}")
            QMessageBox.warning(self, "Failed", f"Pipeline failed with exit code: {return_code}")
    
    def load_results(self):
        """パイプライン実行結果を読み込んで表示"""
        output_dir = self.output_dir_edit.text().strip()
        if not output_dir:
            return
        
        # 出力ディレクトリのパスを構築
        base_dir = output_dir
        if self.analysis_mode == "trio":
            proband_id = self.proband_widget.id_edit.text().strip()
            if proband_id:
                base_dir = os.path.join(output_dir, proband_id)
        
        # HGMD DM結果を読み込み
        self.load_hgmd_results(base_dir)
        
        # ClinVar P/LP結果を読み込み
        self.load_clinvar_results(base_dir)
        
        # 変異統計を読み込み
        self.load_variant_stats()

        # Exomiser結果を読み込み
        self.load_exomiser_results(base_dir)
    
    def load_hgmd_results(self, base_dir):
        """HGMD DM結果を読み込んで表示"""
        import openpyxl
        
        excel_path = os.path.join(base_dir, "excel", "trio_hgmd_dm.xlsx")
        if self.analysis_mode == "singleton":
            sample_id = self.proband_widget.id_edit.text().strip()
            excel_path = os.path.join(base_dir, "excel", f"{sample_id}_hgmd_dm.xlsx")
        
        if not os.path.exists(excel_path):
            self.hgmd_table.setRowCount(0)
            return
        
        try:
            wb = openpyxl.load_workbook(excel_path, data_only=True)
            ws = wb.active
            
            # ヘッダー行を取得
            header_row = [cell.value for cell in ws[1]]
            
            # カラムインデックスを取得
            col_indices = {}
            for col_idx, header in enumerate(header_row):
                if header:
                    header_str = str(header).upper()
                    if "SYMBOL" in header_str or "GENE" in header_str:
                        col_indices["gene"] = col_idx
                    elif "CHROM" in header_str:
                        col_indices["chrom"] = col_idx
                    elif "POS" in header_str and "POSITION" not in header_str:
                        col_indices["pos"] = col_idx
                    elif "REF" in header_str:
                        col_indices["ref"] = col_idx
                    elif "ALT" in header_str:
                        col_indices["alt"] = col_idx
                    elif "HGMD_PHEN" in header_str or ("HGMD" in header_str and "PHEN" in header_str):
                        col_indices["hgmd_phen"] = col_idx
            
            # データ行を取得
            rows = []
            for row in ws.iter_rows(min_row=2, values_only=True):
                if not row or not row[0]:  # 空行をスキップ
                    continue
                rows.append(row)
            
            self.hgmd_table.setRowCount(len(rows))
            
            for row_idx, row_data in enumerate(rows):
                gene = str(row_data[col_indices.get("gene", 0)]) if col_indices.get("gene") is not None and len(row_data) > col_indices.get("gene", 0) else ""
                chrom = str(row_data[col_indices.get("chrom", 1)]) if col_indices.get("chrom") is not None and len(row_data) > col_indices.get("chrom", 1) else ""
                pos = str(row_data[col_indices.get("pos", 2)]) if col_indices.get("pos") is not None and len(row_data) > col_indices.get("pos", 2) else ""
                ref = str(row_data[col_indices.get("ref", 3)]) if col_indices.get("ref") is not None and len(row_data) > col_indices.get("ref", 3) else ""
                alt = str(row_data[col_indices.get("alt", 4)]) if col_indices.get("alt") is not None and len(row_data) > col_indices.get("alt", 4) else ""
                hgmd_phen = str(row_data[col_indices.get("hgmd_phen", -1)]) if col_indices.get("hgmd_phen") is not None and len(row_data) > col_indices.get("hgmd_phen", -1) else ""
                
                self.hgmd_table.setItem(row_idx, 0, QTableWidgetItem(gene))
                self.hgmd_table.setItem(row_idx, 1, QTableWidgetItem(chrom))
                self.hgmd_table.setItem(row_idx, 2, QTableWidgetItem(pos))
                self.hgmd_table.setItem(row_idx, 3, QTableWidgetItem(ref))
                self.hgmd_table.setItem(row_idx, 4, QTableWidgetItem(alt))
                self.hgmd_table.setItem(row_idx, 5, QTableWidgetItem(hgmd_phen))
        except Exception as e:
            self.log(f"Error loading HGMD results: {str(e)}")
            self.hgmd_table.setRowCount(0)
    
    def load_clinvar_results(self, base_dir):
        """ClinVar P/LP結果を読み込んで表示"""
        import openpyxl
        
        excel_path = os.path.join(base_dir, "excel", "trio_clinvar_PLP.xlsx")
        if self.analysis_mode == "singleton":
            sample_id = self.proband_widget.id_edit.text().strip()
            excel_path = os.path.join(base_dir, "excel", f"{sample_id}_clinvar_plp.xlsx")
        
        if not os.path.exists(excel_path):
            self.clinvar_table.setRowCount(0)
            return
        
        try:
            wb = openpyxl.load_workbook(excel_path, data_only=True)
            ws = wb.active
            
            # ヘッダー行を取得
            header_row = [cell.value for cell in ws[1]]
            
            # カラムインデックスを取得
            col_indices = {}
            for col_idx, header in enumerate(header_row):
                if header:
                    header_str = str(header).upper()
                    if "SYMBOL" in header_str or "GENE" in header_str:
                        col_indices["gene"] = col_idx
                    elif "CHROM" in header_str:
                        col_indices["chrom"] = col_idx
                    elif "POS" in header_str and "POSITION" not in header_str:
                        col_indices["pos"] = col_idx
                    elif "REF" in header_str:
                        col_indices["ref"] = col_idx
                    elif "ALT" in header_str:
                        col_indices["alt"] = col_idx
                    elif "CLIN_SIG" in header_str or ("CLINICAL" in header_str and "SIGNIFICANCE" in header_str):
                        col_indices["clin_sig"] = col_idx
                    elif "DISEASE" in header_str or "TRAIT" in header_str:
                        col_indices["disease"] = col_idx
            
            # データ行を取得
            rows = []
            for row in ws.iter_rows(min_row=2, values_only=True):
                if not row or not row[0]:  # 空行をスキップ
                    continue
                rows.append(row)
            
            self.clinvar_table.setRowCount(len(rows))
            
            for row_idx, row_data in enumerate(rows):
                gene = str(row_data[col_indices.get("gene", 0)]) if col_indices.get("gene") is not None and len(row_data) > col_indices.get("gene", 0) else ""
                chrom = str(row_data[col_indices.get("chrom", 1)]) if col_indices.get("chrom") is not None and len(row_data) > col_indices.get("chrom", 1) else ""
                pos = str(row_data[col_indices.get("pos", 2)]) if col_indices.get("pos") is not None and len(row_data) > col_indices.get("pos", 2) else ""
                ref = str(row_data[col_indices.get("ref", 3)]) if col_indices.get("ref") is not None and len(row_data) > col_indices.get("ref", 3) else ""
                alt = str(row_data[col_indices.get("alt", 4)]) if col_indices.get("alt") is not None and len(row_data) > col_indices.get("alt", 4) else ""
                clin_sig = str(row_data[col_indices.get("clin_sig", -1)]) if col_indices.get("clin_sig") is not None and len(row_data) > col_indices.get("clin_sig", -1) else ""
                disease = str(row_data[col_indices.get("disease", -1)]) if col_indices.get("disease") is not None and len(row_data) > col_indices.get("disease", -1) else ""
                
                self.clinvar_table.setItem(row_idx, 0, QTableWidgetItem(gene))
                self.clinvar_table.setItem(row_idx, 1, QTableWidgetItem(chrom))
                self.clinvar_table.setItem(row_idx, 2, QTableWidgetItem(pos))
                self.clinvar_table.setItem(row_idx, 3, QTableWidgetItem(ref))
                self.clinvar_table.setItem(row_idx, 4, QTableWidgetItem(alt))
                self.clinvar_table.setItem(row_idx, 5, QTableWidgetItem(clin_sig))
                self.clinvar_table.setItem(row_idx, 6, QTableWidgetItem(disease))
        except Exception as e:
            self.log(f"Error loading ClinVar results: {str(e)}")
            self.clinvar_table.setRowCount(0)
    
    def load_exomiser_results(self, base_dir):
        """Exomiser TOP10結果を読み込んで表示"""
        tsv_path = os.path.join(base_dir, "exomiser", "exomiser_results.tsv")
        
        if not os.path.exists(tsv_path):
            self.exomiser_table.setRowCount(0)
            return
        
        try:
            import csv
            
            rows = []
            with open(tsv_path, 'r', encoding='utf-8') as f:
                reader = csv.DictReader(f, delimiter='\t')
                for idx, row in enumerate(reader):
                    if idx >= 10:  # TOP10のみ
                        break
                    
                    rank = str(idx + 1)
                    gene = row.get("GENE_SYMBOL", row.get("Gene", ""))
                    phenotype = row.get("DISEASE_NAME", row.get("Phenotype", row.get("Disease", "")))
                    inheritance = row.get("INHERITANCE", row.get("Inheritance", ""))
                    score = row.get("EXOMISER_GENE_COMBINED_SCORE", row.get("Score", ""))
                    
                    rows.append([rank, gene, phenotype, inheritance, score])
            
            self.exomiser_table.setRowCount(len(rows))
            
            for row_idx, row_data in enumerate(rows):
                for col_idx, value in enumerate(row_data):
                    self.exomiser_table.setItem(row_idx, col_idx, QTableWidgetItem(str(value)))
        except Exception as e:
            self.log(f"Error loading Exomiser results: {str(e)}")
            self.exomiser_table.setRowCount(0)

    def load_variant_stats(self):
        """pipeline_summary.jsonから変異統計データを読み込み"""
        import json

        output_dir = self.output_dir_edit.text().strip()
        if not output_dir:
            self.log("出力ディレクトリが指定されていません")
            return

        summary_path = os.path.join(output_dir, "summary", "pipeline_summary.json")
        if not os.path.exists(summary_path):
            self.log(f"サマリーファイルが見つかりません: {summary_path}")
            for btn in self.pyramid_buttons:
                btn.setText(btn.text().split(":")[0] + ": データなし")
            return

        try:
            with open(summary_path, 'r', encoding='utf-8') as f:
                self.variant_stats_data = json.load(f)
            self.log(f"変異統計を読み込みました: {summary_path}")
            self.update_variant_pyramid()
        except Exception as e:
            self.log(f"変異統計の読み込みエラー: {str(e)}")

    def update_variant_pyramid(self):
        """逆ピラミッドの表示を更新"""
        if not self.variant_stats_data:
            return

        output_dir = self.output_dir_edit.text().strip()
        caller = self.stats_caller_combo.currentText()  # "gatk" or "deepvariant"
        vs = self.variant_stats_data.get("variant_stats", {})
        caller_stats = vs.get(caller, vs.get("gatk", {}))

        # 各レベルの値とファイルパスを設定
        raw_count = caller_stats.get("raw_variants", 0)
        plp_count = vs.get("pathogenicity_predictions", {}).get("clinvar_plp", 0)
        af_count = caller_stats.get("af_filtered", 0)
        high_count = caller_stats.get("high_impact", 0)

        slivar = vs.get("slivar", {})
        slivar_total = (slivar.get("denovo", 0) + slivar.get("ar_homo", 0) +
                       slivar.get("compound_het", 0) + slivar.get("xl_denovo", 0) +
                       slivar.get("xl_recessive", 0))

        # ファイルパスの設定
        caller_dir = os.path.join(output_dir, caller)
        file_paths = {
            0: os.path.join(caller_dir, "merged", "trio_merged.vcf.gz"),
            1: os.path.join(caller_dir, "clinvar", "trio_clinvar_PLP.vcf.gz"),
            2: os.path.join(caller_dir, "vep", "trio_af_filtered.vcf.gz"),
            3: os.path.join(caller_dir, "high_damage"),  # ディレクトリ
            4: os.path.join(caller_dir, "slivar"),        # ディレクトリ
        }
        self.variant_file_paths = file_paths

        # ピラミッドの更新
        labels = ["検出バリアント数", "ClinVar P/LP", "AF フィルター後",
                  "In-Silico フィルター後", "Slivar フィルター後"]
        counts = [raw_count, plp_count, af_count, high_count, slivar_total]

        for idx, (label, count) in enumerate(zip(labels, counts)):
            count_str = f"{count:,}" if isinstance(count, int) else str(count)
            self.pyramid_buttons[idx].setText(f"{label}: {count_str}")
            # ファイル存在確認でツールチップ更新
            fpath = file_paths[idx]
            if os.path.exists(fpath):
                self.pyramid_buttons[idx].setToolTip(f"クリックで開く: {fpath}")
                self.pyramid_buttons[idx].setEnabled(True)
            else:
                self.pyramid_buttons[idx].setToolTip(f"ファイルなし: {fpath}")
                self.pyramid_buttons[idx].setEnabled(False)

        # Slivar内訳テーブル更新
        proband_id = self.proband_widget.id_edit.text().strip() if hasattr(self, 'proband_widget') else ""
        slivar_rows = [
            ("De novo",         slivar.get("denovo", 0),
             os.path.join(caller_dir, "slivar", f"{proband_id}_trio.denovo.vcf.gz")),
            ("AR Homo",         slivar.get("ar_homo", 0),
             os.path.join(caller_dir, "slivar", f"{proband_id}_trio.ar_homo.vcf.gz")),
            ("Compound Het",    slivar.get("compound_het", 0),
             os.path.join(caller_dir, "slivar", f"{proband_id}_trio.compound_het.vcf.gz")),
            ("X-linked De novo", slivar.get("xl_denovo", 0),
             os.path.join(caller_dir, "slivar", f"{proband_id}_trio.xl_denovo.vcf.gz")),
            ("X-linked Recessive", slivar.get("xl_recessive", 0),
             os.path.join(caller_dir, "slivar", f"{proband_id}_trio.xl_recessive.vcf.gz")),
        ]

        self.slivar_detail_table.setRowCount(len(slivar_rows))
        self._slivar_file_paths = {}
        for row_idx, (inheritance, count, fpath) in enumerate(slivar_rows):
            self.slivar_detail_table.setItem(row_idx, 0, QTableWidgetItem(inheritance))
            count_item = QTableWidgetItem(f"{count:,}" if isinstance(count, int) else str(count))
            count_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.slivar_detail_table.setItem(row_idx, 1, count_item)
            file_item = QTableWidgetItem(os.path.basename(fpath) if os.path.exists(fpath) else "---")
            self.slivar_detail_table.setItem(row_idx, 2, file_item)
            self._slivar_file_paths[row_idx] = fpath

        # Exomiser TOP5 更新
        exomiser_top5 = vs.get("exomiser_top5", [])
        self.exomiser_top5_table.setRowCount(len(exomiser_top5))
        for row_idx, gene_data in enumerate(exomiser_top5):
            rank_item = QTableWidgetItem(str(gene_data.get("rank", "")))
            rank_item.setTextAlignment(Qt.AlignCenter)
            self.exomiser_top5_table.setItem(row_idx, 0, rank_item)
            self.exomiser_top5_table.setItem(row_idx, 1, QTableWidgetItem(gene_data.get("gene", "")))
            self.exomiser_top5_table.setItem(row_idx, 2, QTableWidgetItem(gene_data.get("moi", "")))
            score_item = QTableWidgetItem(f"{gene_data.get('combined_score', 0):.4f}")
            score_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.exomiser_top5_table.setItem(row_idx, 3, score_item)
            pheno_item = QTableWidgetItem(f"{gene_data.get('pheno_score', 0):.4f}")
            pheno_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.exomiser_top5_table.setItem(row_idx, 4, pheno_item)

        if not exomiser_top5:
            self.exomiser_top5_table.setRowCount(1)
            no_data = QTableWidgetItem("Exomiser結果なし")
            no_data.setTextAlignment(Qt.AlignCenter)
            self.exomiser_top5_table.setItem(0, 0, no_data)
            self.exomiser_top5_table.setSpan(0, 0, 1, 5)

        # Exomiser HTMLレポートパス
        proband_id_for_exomiser = proband_id if proband_id else ""
        html_path = os.path.join(caller_dir, "exomiser", f"{proband_id_for_exomiser}_exomiser.html")
        if os.path.exists(html_path):
            self._exomiser_html_path = html_path
            self.open_exomiser_html_btn.setEnabled(True)
            self.open_exomiser_html_btn.setToolTip(html_path)
        else:
            self._exomiser_html_path = ""
            self.open_exomiser_html_btn.setEnabled(False)
            self.open_exomiser_html_btn.setToolTip("HTMLレポートが見つかりません")

    def open_exomiser_report(self, row, col):
        """Exomiser TOP5テーブルのダブルクリックでHTMLレポートを開く"""
        self.open_exomiser_html()

    def open_exomiser_html(self):
        """Exomiser HTMLレポートをブラウザで開く"""
        if self._exomiser_html_path and os.path.exists(self._exomiser_html_path):
            try:
                QDesktopServices.openUrl(QUrl.fromLocalFile(self._exomiser_html_path))
                self.log(f"Exomiserレポートを開きました: {self._exomiser_html_path}")
            except Exception as e:
                self.log(f"Exomiserレポートを開けません: {str(e)}")
        else:
            self.log("Exomiser HTMLレポートが見つかりません")

    def open_variant_file(self, level_idx):
        """ピラミッドのレベルに対応するファイル/ディレクトリを開く"""
        fpath = self.variant_file_paths.get(level_idx, "")
        if not fpath or not os.path.exists(fpath):
            self.log(f"ファイルが見つかりません: {fpath}")
            return
        try:
            if os.path.isdir(fpath):
                subprocess.Popen(["xdg-open", fpath])
            else:
                # VCFファイルの場合、親ディレクトリをファイルマネージャーで開く
                parent_dir = os.path.dirname(fpath)
                subprocess.Popen(["xdg-open", parent_dir])
            self.log(f"開きました: {fpath}")
        except Exception as e:
            self.log(f"ファイルを開けません: {str(e)}")

    def open_slivar_file(self, row, col):
        """Slivar内訳テーブルのダブルクリックでファイルを開く"""
        fpath = self._slivar_file_paths.get(row, "")
        if not fpath or not os.path.exists(fpath):
            self.log(f"ファイルが見つかりません: {fpath}")
            return
        try:
            parent_dir = os.path.dirname(fpath)
            subprocess.Popen(["xdg-open", parent_dir])
            self.log(f"開きました: {fpath}")
        except Exception as e:
            self.log(f"ファイルを開けません: {str(e)}")

    def log(self, message):
        """ログメッセージを追加"""
        self.log_text.append(message)
        # 自動スクロール
        scrollbar = self.log_text.verticalScrollBar()
        scrollbar.setValue(scrollbar.maximum())

    def save_config(self):
        """設定をファイルに保存"""
        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Configuration",
            os.path.expanduser("~/NGS/configs/trio_gui_config.txt"),
            "Config files (*.txt);;All files (*)"
        )
        if file_path:
            try:
                self.generate_config_to_file(file_path)
                QMessageBox.information(self, "Saved", f"Configuration saved to:\n{file_path}")
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to save: {str(e)}")

    def generate_config_to_file(self, file_path):
        """設定をファイルに書き込み"""
        proband = self.proband_widget.get_data()

        with open(file_path, 'w') as f:
            f.write(f"# Mode: {self.analysis_mode.upper()}\n")

            if self.analysis_mode == "singleton":
                f.write(f"SAMPLE_ID\t{proband['id']}\t{proband['r1']}\t{proband['r2']}\n")
            else:
                father = self.father_widget.get_data()
                mother = self.mother_widget.get_data()
                f.write(f"PROBAND_ID\t{proband['id']}\t{proband['r1']}\t{proband['r2']}\n")
                f.write(f"FATHER_ID\t{father['id']}\t{father['r1']}\t{father['r2']}\n")
                f.write(f"MOTHER_ID\t{mother['id']}\t{mother['r1']}\t{mother['r2']}\n")

            f.write(f"OUTPUT_DIR\t{self.output_dir_edit.text()}\n")

            ped_file = self.ped_file_edit.text().strip()
            if ped_file:
                f.write(f"PED_FILE\t{ped_file}\n")

            hpo_terms = self.hpo_edit.text().strip()
            if hpo_terms:
                f.write(f"HPO_TERMS\t{hpo_terms}\n")

    def load_config(self):
        """設定ファイルを読み込み"""
        start_dir = "/data"
        dialog = QFileDialog(self, "Load Configuration", start_dir)
        dialog.setNameFilter("Config files (*.txt);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        file_path = None
        if dialog.exec_():
            files = dialog.selectedFiles()
            file_path = files[0] if files else None
        if file_path:
            try:
                self.load_config_from_file(file_path)
                QMessageBox.information(self, "Loaded", f"Configuration loaded from:\n{file_path}")
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to load: {str(e)}")

    def load_config_from_file(self, file_path):
        """設定ファイルから読み込み"""
        with open(file_path, 'r') as f:
            for line in f:
                # モード検出
                if line.startswith('# Mode:'):
                    if 'SINGLETON' in line.upper():
                        self.set_analysis_mode("singleton")
                    else:
                        self.set_analysis_mode("trio")
                    continue

                if line.startswith('#') or not line.strip():
                    continue

                parts = line.strip().split('\t')
                key = parts[0]

                # Singleton mode: SAMPLE_ID
                if key == 'SAMPLE_ID' and len(parts) >= 4:
                    self.set_analysis_mode("singleton")
                    self.proband_widget.id_edit.setText(parts[1])
                    self.proband_widget.r1_edit.setText(parts[2])
                    self.proband_widget.r2_edit.setText(parts[3])
                # Trio mode
                elif key == 'PROBAND_ID' and len(parts) >= 4:
                    self.proband_widget.id_edit.setText(parts[1])
                    self.proband_widget.r1_edit.setText(parts[2])
                    self.proband_widget.r2_edit.setText(parts[3])
                elif key == 'FATHER_ID' and len(parts) >= 4:
                    self.father_widget.id_edit.setText(parts[1])
                    self.father_widget.r1_edit.setText(parts[2])
                    self.father_widget.r2_edit.setText(parts[3])
                elif key == 'MOTHER_ID' and len(parts) >= 4:
                    self.mother_widget.id_edit.setText(parts[1])
                    self.mother_widget.r1_edit.setText(parts[2])
                    self.mother_widget.r2_edit.setText(parts[3])
                elif key == 'OUTPUT_DIR' and len(parts) >= 2:
                    self.output_dir_edit.setText(parts[1])
                elif key == 'PED_FILE' and len(parts) >= 2:
                    self.ped_file_edit.setText(parts[1])
                elif key == 'HPO_TERMS' and len(parts) >= 2:
                    self.hpo_edit.setText(parts[1])

    def show_about(self):
        """Aboutダイアログを表示"""
        QMessageBox.about(
            self,
            "About NGS Analysis Pipeline v6",
            """<h2>NGS Analysis Pipeline v6</h2>
            <p><b>Version:</b> 6.0 (Trio) / 5.0 (Singleton)</p>
            <p><b>Description:</b><br>
            DeepVariant + GATK HaplotypeCaller デュアルバリアントコーラー<br>
            WES/WGS Trio/Singleton 解析パイプライン</p>

            <p><b>Core Features:</b></p>
            <ul>
                <li>Dual variant callers (DeepVariant & GATK)</li>
                <li>Resume機能（途中再開）</li>
                <li>Trio / Singleton モード切り替え</li>
            </ul>

            <p><b>Annotation:</b></p>
            <ul>
                <li>VEP (3プリセット: MINIMAL/STANDARD/COMPREHENSIVE)</li>
                <li>dbNSFP (501 variant + 149 gene fields)</li>
                <li>SpliceAI スプライシング予測</li>
                <li>HGMD Professional</li>
                <li>G2P (Gene2Phenotype)</li>
            </ul>

            <p><b>Clinical Analysis:</b></p>
            <ul>
                <li>Slivar 継承パターン解析</li>
                <li>Exomiser 優先順位付け</li>
            </ul>

            <p><b>Extended Modules:</b></p>
            <ul>
                <li>CNVkit / GATK gCNV (コピー数変異)</li>
                <li>ExpansionHunter (リピート伸長疾患)</li>
                <li>mtDNA解析 (ミトコンドリア)</li>
                <li>Mosaic Detection (体細胞モザイク)</li>
            </ul>

            <p><b>Created:</b> 2025-2026</p>
            <p>&copy; NGS Pipeline Project</p>
            """
        )

    def closeEvent(self, event):
        """ウィンドウを閉じる際の処理"""
        if self.worker and self.worker.isRunning():
            reply = QMessageBox.question(
                self, "Confirm Exit",
                "パイプラインが実行中です。終了しますか？",
                QMessageBox.Yes | QMessageBox.No
            )
            if reply == QMessageBox.No:
                event.ignore()
                return
            else:
                self.worker.stop()
                self.worker.wait(5000)  # ワーカースレッド終了を最大5秒待機

        event.accept()


def main():
    """メイン関数"""
    app = QApplication(sys.argv)
    app.setStyle('Fusion')  # クロスプラットフォームスタイル

    window = TrioPipelineGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
