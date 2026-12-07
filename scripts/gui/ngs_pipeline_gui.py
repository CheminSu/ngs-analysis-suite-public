#!/usr/bin/env python3
"""
NGS Analysis Pipeline v6 - Unified GUI Application
===================================================
Trio / Singleton 両対応のPyQt5ベースGUIアプリケーション

機能:
- Trio / Singleton モード切り替え
- 入力ファイル（FASTQ）の選択
- 出力ディレクトリの指定
- PEDファイル、HPO termsの設定
- バリアントコーラーの選択
- ワンクリック実行

Pipeline v6 新機能:
- Step 1-11 の詳細説明表示
- ExpansionHunter STR解析
- Mosaic変異検出
- mtDNA解析
- GATK gCNV高精度CNV解析

使用方法:
    python ngs_pipeline_gui.py

必要なパッケージ:
    pip install PyQt5

作成日: 2025-01-05
更新日: 2026-01-11 (v6)
"""

import sys
import os
import subprocess
import shlex
import html
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QDoubleSpinBox, QFrame,
    QSplitter, QStatusBar, QMenuBar, QAction, QScrollArea,
    QRadioButton, QButtonGroup, QStackedWidget, QToolButton, QDialog,
    QGraphicsView, QGraphicsScene, QGraphicsRectItem, QGraphicsTextItem,
    QGraphicsLineItem, QGraphicsPolygonItem, QDialogButtonBox, QSizePolicy
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QSize, QPropertyAnimation, QEasingCurve, QRectF, QPointF, QTimer
from PyQt5.QtGui import QFont, QIcon, QPalette, QColor, QPen, QBrush, QPainter, QPolygonF
import re

# ローカルモジュール
sys.path.insert(0, str(Path(__file__).parent))
from core.config import get_config
from core.utils import extract_sample_id_from_fastq, auto_detect_r2, validate_fastq_pair, validate_bam_file
from core.workers import AnalysisWorker as _BaseAnalysisWorker, NextflowWorker
from core.nextflow_utils import (
    generate_samplesheet_csv, generate_params_yaml,
    find_nextflow_binary, estimate_total_processes,
)
from core.widgets import show_clinical_disclaimer, open_hpo_search_dialog

# 設定プリセットGUIをインポート
from pipeline_settings_gui import PipelineSettingsGUI, PRESETS
from ped_creator_gui import PedCreatorGUI

# IGV Launcherをインポート
try:
    from igv_launcher import IGVLauncher
    IGV_LAUNCHER_AVAILABLE = True
except ImportError:
    IGV_LAUNCHER_AVAILABLE = False
except Exception:
    IGV_LAUNCHER_AVAILABLE = False


# スクリプトパス (config.pyから取得)
_config = get_config()
SCRIPTS_DIR = _config.paths.scripts_dir
TRIO_SCRIPT = os.path.join(SCRIPTS_DIR, "run_trio_pipeline_v6_optimized.sh")
SINGLETON_SCRIPT = os.path.join(SCRIPTS_DIR, "run_singleton_pipeline_v6_optimized.sh")


#===============================================================================
#                     パイプラインフロー表示ダイアログ
#===============================================================================

class PipelineFlowDialog(QDialog):
    """パイプラインの流れを視覚的に表示するダイアログ"""

    def __init__(self, mode="trio", parent=None):
        super().__init__(parent)
        self.mode = mode
        self.setWindowTitle("Pipeline Flow - パイプライン処理フロー")
        self.setMinimumSize(1100, 850)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # タイトル
        title = QLabel(f"NGS Analysis Pipeline v6 - {'Trio' if self.mode == 'trio' else 'Singleton'} Mode")
        title.setFont(QFont("Arial", 20, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #2c3e50; padding: 15px;")
        layout.addWidget(title)

        # モード切り替えボタン（大きく、説明付き）
        mode_container = QWidget()
        mode_container_layout = QHBoxLayout(mode_container)
        mode_container_layout.setSpacing(20)

        mode_container_layout.addStretch()

        # Trio Mode ボタン + 説明
        trio_frame = QFrame()
        trio_frame.setStyleSheet("QFrame { background-color: #f8f9fa; border-radius: 10px; padding: 10px; }")
        trio_layout = QVBoxLayout(trio_frame)
        trio_layout.setSpacing(8)

        self.trio_btn = QPushButton("Trio Mode")
        self.trio_btn.setCheckable(True)
        self.trio_btn.setChecked(self.mode == "trio")
        self.trio_btn.clicked.connect(lambda: self.switch_mode("trio"))
        self.trio_btn.setStyleSheet(self._get_mode_btn_style(self.mode == "trio"))
        trio_layout.addWidget(self.trio_btn)

        trio_desc = QLabel(
            "<b>Family Analysis (3 samples)</b><br>"
            "- Proband + Parents Joint Calling<br>"
            "- De novo / Inherited variant detection<br>"
            "- Exomiser gene prioritization"
        )
        trio_desc.setStyleSheet("color: #555; font-size: 12px; line-height: 1.4;")
        trio_desc.setWordWrap(True)
        trio_layout.addWidget(trio_desc)

        mode_container_layout.addWidget(trio_frame)

        # Singleton Mode ボタン + 説明
        singleton_frame = QFrame()
        singleton_frame.setStyleSheet("QFrame { background-color: #f8f9fa; border-radius: 10px; padding: 10px; }")
        singleton_layout = QVBoxLayout(singleton_frame)
        singleton_layout.setSpacing(8)

        self.singleton_btn = QPushButton("Singleton Mode")
        self.singleton_btn.setCheckable(True)
        self.singleton_btn.setChecked(self.mode == "singleton")
        self.singleton_btn.clicked.connect(lambda: self.switch_mode("singleton"))
        self.singleton_btn.setStyleSheet(self._get_mode_btn_style(self.mode == "singleton"))
        singleton_layout.addWidget(self.singleton_btn)

        singleton_desc = QLabel(
            "<b>Single Sample Analysis</b><br>"
            "- DeepVariant + GATK dual calling<br>"
            "- VCF merge and integration<br>"
            "- High-precision variant detection"
        )
        singleton_desc.setStyleSheet("color: #555; font-size: 12px; line-height: 1.4;")
        singleton_desc.setWordWrap(True)
        singleton_layout.addWidget(singleton_desc)

        mode_container_layout.addWidget(singleton_frame)

        mode_container_layout.addStretch()
        layout.addWidget(mode_container)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setStyleSheet("QScrollArea { border: none; }")

        # フローコンテンツ
        self.flow_widget = QWidget()
        self.flow_layout = QVBoxLayout(self.flow_widget)
        self.flow_layout.setSpacing(0)

        self.create_flow_content()

        scroll.setWidget(self.flow_widget)
        layout.addWidget(scroll)

        # 凡例
        legend = self.create_legend()
        layout.addWidget(legend)

        # 閉じるボタン
        buttons = QDialogButtonBox(QDialogButtonBox.Close)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _get_mode_btn_style(self, active):
        if active:
            return """
                QPushButton {
                    background-color: #3498db;
                    color: white;
                    font-weight: bold;
                    font-size: 28px;
                    padding: 18px 40px;
                    border-radius: 10px;
                    border: none;
                    min-width: 260px;
                }
            """
        else:
            return """
                QPushButton {
                    background-color: #ecf0f1;
                    color: #595959;
                    font-size: 28px;
                    padding: 18px 40px;
                    border-radius: 10px;
                    border: 2px solid #bdc3c7;
                    min-width: 260px;
                }
                QPushButton:hover {
                    background-color: #d5dbdb;
                    border: 2px solid #3498db;
                }
                QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
            """

    def switch_mode(self, mode):
        self.mode = mode
        self.trio_btn.setChecked(mode == "trio")
        self.singleton_btn.setChecked(mode == "singleton")
        self.trio_btn.setStyleSheet(self._get_mode_btn_style(mode == "trio"))
        self.singleton_btn.setStyleSheet(self._get_mode_btn_style(mode == "singleton"))

        # フローを再作成
        for i in reversed(range(self.flow_layout.count())):
            widget = self.flow_layout.itemAt(i).widget()
            if widget:
                widget.deleteLater()
        self.create_flow_content()

    def create_flow_content(self):
        """パイプラインフローのコンテンツを作成"""
        # ステップ定義
        if self.mode == "trio":
            steps = self._get_trio_steps()
        else:
            steps = self._get_singleton_steps()

        for i, step in enumerate(steps):
            # ステップボックス
            step_widget = self.create_step_widget(step, i + 1)
            self.flow_layout.addWidget(step_widget)

            # 矢印（最後のステップ以外）
            if i < len(steps) - 1:
                arrow = self.create_arrow()
                self.flow_layout.addWidget(arrow, alignment=Qt.AlignCenter)

        self.flow_layout.addStretch()

    def _get_trio_steps(self):
        return [
            {
                "name": "Step 1: Quality Control & Preprocessing",
                "color": "#3498db",
                "icon": "1",
                "tools": ["fastp (adapter trimming, quality filtering)", "FastQC (quality report)", "MultiQC (aggregated report)"],
                "input": "Raw FASTQ files (Proband, Father, Mother)",
                "output": "Clean FASTQ files + QC reports",
                "time": "~10-15 min",
                "description": """【品質管理と前処理】
シーケンサーから出力された生データ(FASTQ)の品質をチェックし、アダプター配列や低品質リードを除去します。

主な処理内容:
• アダプター配列の自動検出と除去
• 低品質塩基のトリミング (Q20以下)
• ポリG/ポリX配列の除去
• リード長フィルタリング
• 品質スコア分布のレポート生成

これにより後続の解析精度が大幅に向上します。"""
            },
            {
                "name": "Step 2: Alignment",
                "color": "#9b59b6",
                "icon": "2",
                "tools": ["Parabricks fq2bam (GPU-accelerated BWA-MEM + sorting + marking duplicates)"],
                "input": "Clean FASTQ files",
                "output": "Sorted BAM files with duplicates marked",
                "time": "~15-20 min (GPU)",
                "description": """【アライメント（リファレンスマッピング）】
クリーンなリードをヒトリファレンスゲノム(GRCh38/hg38)にマッピングします。

主な処理内容:
• BWA-MEM2アルゴリズムによる高精度マッピング
• GPUアクセラレーションで従来の10倍以上高速化
• 座標ソート済みBAMファイルの生成
• PCR重複リードのマーキング (MarkDuplicates)
• BAMインデックス(.bai)の自動生成

出力BAMファイルはIGVで可視化可能です。"""
            },
            {
                "name": "Step 3: Variant Calling",
                "color": "#e74c3c",
                "icon": "3",
                "tools": ["DeepVariant v1.6 (Deep Learning)", "GATK HaplotypeCaller 4.5 (Traditional)"],
                "input": "BAM files",
                "output": "gVCF files (per sample)",
                "time": "~20-30 min",
                "parallel": True,
                "description": """【バリアントコーリング（変異検出）】
2つの異なるアルゴリズムで変異を検出します。

DeepVariant (AI/深層学習ベース):
• Google開発のCNN(畳み込みニューラルネットワーク)
• Pileup画像からのパターン認識
• SNV/Indelの高精度検出
• F1スコア業界最高水準

GATK HaplotypeCaller (統計的手法):
• Broad Institute開発の標準ツール
• 局所的再アライメント
• ハプロタイプベースの変異検出
• 信頼性の高い品質スコア

両方を並列実行し、後で統合することで感度・特異度が向上します。"""
            },
            {
                "name": "Step 4: Joint Genotyping",
                "color": "#e67e22",
                "icon": "4",
                "tools": ["GLnexus (for DeepVariant gVCFs)", "GATK GenotypeGVCFs (for GATK gVCFs)"],
                "input": "gVCF files (3 samples)",
                "output": "Joint-called VCF (trio)",
                "time": "~10 min",
                "trio_only": True,
                "description": """【ジョイントジェノタイピング（家族統合解析）】
3人(Proband/Father/Mother)の変異データを統合し、家族全体での遺伝型を決定します。

主な処理内容:
• 3サンプルのgVCFを同時に解析
• 全サンプル共通の変異サイトを統一
• 遺伝型の再計算と品質スコア更新
• メンデル遺伝の整合性チェック

これにより:
• De novo変異の正確な検出
• 遺伝パターン(AD/AR/XL)の解析
• 偽陽性の低減
が可能になります。"""
            },
            {
                "name": "Step 5: VEP Annotation",
                "color": "#1abc9c",
                "icon": "5",
                "tools": ["VEP 115 + plugins"],
                "plugins": ["dbNSFP 5.3.1a", "SpliceAI 1.3", "CADD", "AlphaMissense", "popEVE", "ClinVar", "gnomAD 4.1", "HGMD Pro"],
                "input": "Joint VCF",
                "output": "Annotated VCF",
                "time": "~20-40 min",
                "description": """【VEPアノテーション（変異情報付加）】
検出された変異に臨床的・機能的情報を付加します。

付加される情報:
• 遺伝子名・転写産物ID
• アミノ酸変化 (p.Arg123Cys等)
• 機能的影響 (missense, nonsense, frameshift等)
• 病原性予測スコア (CADD, REVEL, AlphaMissense)
• スプライシング影響 (SpliceAI delta scores)
• 集団頻度 (gnomAD v4.1)
• 臨床的意義 (ClinVar)
• 既知疾患関連 (OMIM, HGMD)

これにより変異の臨床的解釈が可能になります。"""
            },
            {
                "name": "Step 6: Inheritance Analysis",
                "color": "#f39c12",
                "icon": "6",
                "tools": ["Slivar (inheritance pattern detection)", "slivar_to_excel.py (Excel export)"],
                "patterns": ["de novo variants", "Autosomal Recessive (Homozygous)", "Compound Heterozygous", "X-linked"],
                "input": "Annotated VCF + PED file",
                "output": "Filtered VCFs by inheritance + Excel files",
                "time": "~5 min",
                "trio_only": True,
                "description": """【遺伝形式解析（Inheritance Analysis）】
家族の遺伝パターンを解析し、遺伝形式ごとに変異を分類します。

検出される遺伝パターン:
• De novo: 両親になく子供にのみ存在する新生変異
• AD (常染色体優性): 片親から遺伝した優性変異
• AR-Hom (常染色体劣性-ホモ): 両親から同一変異を遺伝
• AR-CompHet (複合ヘテロ): 両親から異なる変異を遺伝
• X-linked: X染色体上の変異（男児で発症）

出力形式:
• 遺伝形式別VCFファイル
• Excel形式のサマリーレポート
• 候補変異の優先順位リスト"""
            },
            {
                "name": "Step 7: CNV Analysis",
                "color": "#8e44ad",
                "icon": "7",
                "tools": ["CNVkit (Copy Number Variation detection)"],
                "input": "BAM files",
                "output": "CNV calls + visualization",
                "time": "~15 min",
                "optional": True,
                "description": """【CNV解析（コピー数変異検出）】
コピー数変異(CNV)を検出します。SNV/Indelでは検出できない大きな構造変異を同定します。

検出対象:
• 遺伝子欠失 (Deletion): コピー数 < 2
• 遺伝子重複 (Duplication): コピー数 > 2
• 大規模欠失/重複 (数kb〜数Mb)

解析手法:
• リードデプス解析
• GC含量補正
• セグメンテーション
• 統計的有意性検定

出力ファイル:
• CNVコールVCF/BED
• 可視化プロット (scatter, diagram)
• 遺伝子レベルサマリー"""
            },
            {
                "name": "Step 8: Prioritization",
                "color": "#1a8535",
                "icon": "8",
                "tools": ["Exomiser (HPO-based prioritization)"],
                "input": "Annotated VCF + HPO terms",
                "output": "Ranked gene/variant list",
                "time": "~10-15 min",
                "optional": True,
                "description": """【優先順位付け（Exomiser）】
患者の臨床症状(HPO用語)に基づいて、検出された変異の優先順位付けを行います。

スコアリング要素:
• 表現型類似度 (Phenotype Score)
• 変異病原性 (Variant Score)
• 遺伝子-疾患関連 (Gene Score)
• 遺伝形式整合性

入力HPO例:
• HP:0001249 (知的障害)
• HP:0001250 (てんかん)
• HP:0000252 (小頭症)

出力:
• 候補遺伝子ランキング (Combined Score順)
• HTML/TSVレポート
• 遺伝子-表現型マッチング詳細"""
            },
            {
                "name": "Step 9: GATK gCNV (Advanced CNV)",
                "color": "#16a085",
                "icon": "9",
                "tools": ["GATK GermlineCNVCaller", "Panel of Normals (10 controls)"],
                "input": "BAM files + Control BAMs",
                "output": "High-confidence CNV calls (VCF)",
                "time": "~20-30 min",
                "optional": True,
                "advanced": True,
                "description": """【GATK gCNV（高精度CNV解析）】
GATK gCNVはCNVkitより高精度なCNV検出を行います。

★2026拡張(singleton/trio共通・自動):
• 低MAPQ(<10)偽ホモ欠失を後処理で除外、深度がコールを否定する偽CNVを降格
• 疾患遺伝子を含む評価不能CNVを「直交確認要(MLPA/CMA)」に分離(cnv_indeterminate_orthogonal.tsv)
• WES盲点タブ(WES_BlindSpots): パラログ/CNV多発/イントロン豊富/リピート伸長遺伝子を理由+推奨検査付きで一覧
• 詳細設定で「mappability補正版PoN」を選ぶと偽欠失をモデルレベルでも除去(Nanbyome専用,上流根治)

特徴:
• Panel of Normals (PoN)による正規化
• 10サンプル以上のコントロールBAMを使用
• ベイズ推定によるCNV検出
• エクソーム/ターゲットシーケンス対応

解析フロー:
1. CollectReadCounts: リードカウント収集
2. DetermineGermlineContigPloidy: 倍数性推定
3. GermlineCNVCaller: CNV検出
4. PostprocessGermlineCNVCalls: 後処理

出力:
• 高信頼度CNVコールVCF
• セグメントファイル
• 品質メトリクス"""
            },
            {
                "name": "Step 10: ExpansionHunter (Repeat Expansion)",
                "color": "#d35400",
                "icon": "10",
                "tools": ["ExpansionHunter v5.0", "Variant Catalog (GRCh38)"],
                "input": "BAM files",
                "output": "Repeat expansion genotypes (VCF/JSON)",
                "time": "~5 min",
                "optional": True,
                "advanced": True,
                "description": """【ExpansionHunter（リピート伸長解析）】
既知の病的リピート伸長を検出します。

対象疾患例:
• ハンチントン病 (HTT CAGリピート)
• 脆弱X症候群 (FMR1 CGGリピート)
• ALS/FTD (C9orf72 GGGGCCリピート)
• 筋強直性ジストロフィー (DMPK CTGリピート)
• フリードライヒ失調症 (FXN GAAリピート)
• 脊髄小脳変性症 (各種)

特徴:
• 60+の既知病的リピートを同時解析
• 正常/中間/病的範囲の判定
• ショートリードからのリピート長推定
• VCF/JSON形式で出力

Variant Catalogで定義された全STR座位を解析します。"""
            },
            {
                "name": "Step 11: Mosaic Variant Detection",
                "color": "#c0392b",
                "icon": "11",
                "tools": ["Mutect2 (tumor-only mode)", "VAF filtering (1-40%)"],
                "input": "BAM files",
                "output": "Mosaic candidates (VCF + TSV)",
                "time": "~15-20 min",
                "optional": True,
                "advanced": True,
                "description": """【モザイク変異検出】
体細胞モザイク変異を検出します。

モザイクとは:
• 受精後の体細胞分裂で生じた変異
• 全細胞ではなく一部の細胞にのみ存在
• VAF (Variant Allele Frequency) 1-40%

検出手法:
• Mutect2 tumor-onlyモード
• 高感度変異検出アルゴリズム
• VAFフィルタリング (1-40%)
• 品質フィルタリング

臨床的意義:
• 親のモザイク → 再発リスク評価
• 発端者のモザイク → 表現型の説明
• 神経発達障害の原因同定

出力: VCF + TSVサマリー"""
            },
            {
                "name": "Step 12: mtDNA Analysis",
                "color": "#2980b9",
                "icon": "12",
                "tools": ["Mutect2 (mitochondria mode)", "Heteroplasmy detection"],
                "input": "BAM files",
                "output": "mtDNA variants + copy number",
                "time": "~10 min",
                "optional": True,
                "advanced": True,
                "description": """【ミトコンドリアDNA解析】
ミトコンドリアDNA(mtDNA)の包括的解析を行います。

解析内容:
• mtDNA変異検出 (SNV/Indel)
• ヘテロプラスミーレベルの定量 (0-100%)
• mtDNAコピー数の推定
• 病原性変異のアノテーション

対象疾患例:
• MELAS (m.3243A>G)
• MERRF (m.8344A>G)
• Leigh症候群
• LHON (視神経萎縮)
• ミトコンドリアミオパチー

特徴:
• Mutect2 mitochondriaモード使用
• 低頻度ヘテロプラスミー検出 (>1%)
• MITOMAPデータベース照合

出力: mtDNA VCF + ヘテロプラスミーレポート"""
            },
            {
                "name": "Step 13: Report Generation",
                "color": "#2c3e50",
                "icon": "13",
                "tools": ["Custom scripts", "MultiQC"],
                "output_files": ["Final VCF", "TSV summary", "HTML report", "Excel export"],
                "input": "All analysis results",
                "output": "Clinical reports",
                "time": "~5 min",
                "description": """【レポート生成】
全ての解析結果を統合し、臨床レポートを生成します。

出力形式:
• VCF: 全変異データ（他ツール連携用）
• TSV: タブ区切りテキスト（解析用）
• HTML: インタラクティブレポート（ブラウザ表示）
• Excel: フィルタリング可能な表形式

レポート内容:
• 候補変異サマリー
• 品質管理メトリクス
• 遺伝形式別変異リスト
• CNV/STR/モザイク結果統合
• Exomiser優先順位結果

追加機能:
• IGV用セッションファイル
• MultiQC統合レポート
• 臨床医向けサマリー"""
            }
        ]

    def _get_singleton_steps(self):
        return [
            {
                "name": "Step 1: Quality Control & Preprocessing",
                "color": "#3498db",
                "icon": "1",
                "tools": ["fastp (adapter trimming, quality filtering)", "FastQC (quality report)", "MultiQC (aggregated report)"],
                "input": "Raw FASTQ files",
                "output": "Clean FASTQ files + QC reports",
                "time": "~5-10 min",
                "description": """【品質管理と前処理】
シーケンサーから出力された生データ(FASTQ)の品質をチェックし、アダプター配列や低品質リードを除去します。

主な処理内容:
• アダプター配列の自動検出と除去
• 低品質塩基のトリミング (Q20以下)
• ポリG/ポリX配列の除去
• リード長フィルタリング
• 品質スコア分布のレポート生成

これにより後続の解析精度が大幅に向上します。"""
            },
            {
                "name": "Step 2: Alignment",
                "color": "#9b59b6",
                "icon": "2",
                "tools": ["Parabricks fq2bam (GPU-accelerated BWA-MEM + sorting + marking duplicates)"],
                "input": "Clean FASTQ files",
                "output": "Sorted BAM file with duplicates marked",
                "time": "~10-15 min (GPU)",
                "description": """【アライメント（リファレンスマッピング）】
クリーンなリードをヒトリファレンスゲノム(GRCh38/hg38)にマッピングします。

主な処理内容:
• BWA-MEM2アルゴリズムによる高精度マッピング
• GPUアクセラレーションで従来の10倍以上高速化
• 座標ソート済みBAMファイルの生成
• PCR重複リードのマーキング (MarkDuplicates)
• BAMインデックス(.bai)の自動生成

出力BAMファイルはIGVで可視化可能です。"""
            },
            {
                "name": "Step 3: Variant Calling",
                "color": "#e74c3c",
                "icon": "3",
                "tools": ["DeepVariant v1.6 (Deep Learning)", "GATK HaplotypeCaller 4.5 (Traditional)"],
                "input": "BAM file",
                "output": "VCF files",
                "time": "~15-20 min",
                "parallel": True,
                "description": """【バリアントコーリング（変異検出）】
2つの異なるアルゴリズムで変異を検出します。

DeepVariant (AI/深層学習ベース):
• Google開発のCNN(畳み込みニューラルネットワーク)
• Pileup画像からのパターン認識
• SNV/Indelの高精度検出
• F1スコア業界最高水準

GATK HaplotypeCaller (統計的手法):
• Broad Institute開発の標準ツール
• 局所的再アライメント
• ハプロタイプベースの変異検出
• 信頼性の高い品質スコア

両方を並列実行し、後で統合することで感度・特異度が向上します。"""
            },
            {
                "name": "Step 4: VCF Merging",
                "color": "#e67e22",
                "icon": "4",
                "tools": ["bcftools merge"],
                "input": "VCF files from both callers",
                "output": "Merged VCF",
                "time": "~2 min",
                "description": """【VCFマージ（結果統合）】
DeepVariantとGATKの結果を統合し、両方のツールで検出された変異を一つのVCFファイルにマージします。

統合処理:
• 両ツールの変異サイトを統一
• 重複変異の解決
• 品質スコアの統合
• INFOフィールドのマージ

メリット:
• 検出感度の向上
• 偽陽性の低減（両ツール一致）
• 網羅的な変異カバレッジ"""
            },
            {
                "name": "Step 5: VEP Annotation",
                "color": "#1abc9c",
                "icon": "5",
                "tools": ["VEP 115 + plugins"],
                "plugins": ["dbNSFP 5.3.1a", "SpliceAI 1.3", "CADD", "AlphaMissense", "popEVE", "ClinVar", "gnomAD 4.1", "HGMD Pro"],
                "input": "Merged VCF",
                "output": "Annotated VCF",
                "time": "~15-30 min",
                "description": """【VEPアノテーション（変異情報付加）】
検出された変異に臨床的・機能的情報を付加します。

付加される情報:
• 遺伝子名・転写産物ID
• アミノ酸変化 (p.Arg123Cys等)
• 機能的影響 (missense, nonsense, frameshift等)
• 病原性予測スコア (CADD, REVEL, AlphaMissense)
• スプライシング影響 (SpliceAI delta scores)
• 集団頻度 (gnomAD v4.1)
• 臨床的意義 (ClinVar)
• 既知疾患関連 (OMIM, HGMD)

これにより変異の臨床的解釈が可能になります。"""
            },
            {
                "name": "Step 6: Filtering & Excel Export",
                "color": "#f39c12",
                "icon": "6",
                "tools": ["bcftools filter", "vcf_to_excel.py (Excel export)", "Custom scripts"],
                "filters": ["Quality (DP, GQ)", "Allele Frequency (gnomAD < 1%)", "Impact (HIGH, MODERATE)"],
                "input": "Annotated VCF",
                "output": "Filtered VCF + Excel files",
                "time": "~3 min",
                "description": """【フィルタリングとExcel出力】
品質スコア、集団頻度、機能的影響度などの基準で変異をフィルタリングします。

★ バリアントコーラー別フィルタリング戦略:
• DeepVariant: ML品質モデル内蔵 → サイトレベルHard Filter不要
• GATK HC: GATK Best Practices Hard Filter適用（QD/FS/SOR/MQ/MQRankSum/ReadPosRankSum）
  → SNP: QD<2, FS>60, SOR>3, MQ<40, MQRankSum<-12.5, ReadPosRankSum<-8
  → Indel: QD<2, FS>200, SOR>10, ReadPosRankSum<-20
  (DePristo et al., Nat Genet 2011; Van der Auwera et al., Curr Protoc Bioinformatics 2013)

共通フィルタリング基準:
• 品質スコア (DP≥10, GQ≥20)
• 集団頻度 (gnomAD AF < 1%)
• 機能的影響 (HIGH/MODERATE impact)
• 病原性予測 (CADD≥20等)

出力形式:
• フィルター済みVCF
• Excel形式サマリー（臨床医向け）
• TSV形式（詳細解析用）

Excelでの追加フィルタリングも可能です。"""
            },
            {
                "name": "Step 7: CNV Analysis",
                "color": "#8e44ad",
                "icon": "7",
                "tools": ["CNVkit (Copy Number Variation detection)"],
                "input": "BAM file",
                "output": "CNV calls + visualization",
                "time": "~10 min",
                "optional": True,
                "description": """【CNV解析（コピー数変異検出）】
コピー数変異(CNV)を検出します。SNV/Indelでは検出できない大きな構造変異を同定します。

検出対象:
• 遺伝子欠失 (Deletion): コピー数 < 2
• 遺伝子重複 (Duplication): コピー数 > 2
• 大規模欠失/重複 (数kb〜数Mb)

解析手法:
• リードデプス解析
• GC含量補正
• セグメンテーション
• 統計的有意性検定

出力ファイル:
• CNVコールVCF/BED
• 可視化プロット (scatter, diagram)
• 遺伝子レベルサマリー"""
            },
            {
                "name": "Step 8: Prioritization",
                "color": "#1a8535",
                "icon": "8",
                "tools": ["Exomiser (HPO-based prioritization)"],
                "input": "Annotated VCF + HPO terms",
                "output": "Ranked gene/variant list",
                "time": "~10-15 min",
                "optional": True,
                "description": """【優先順位付け（Exomiser）】
患者の臨床症状(HPO用語)に基づいて、検出された変異の優先順位付けを行います。

スコアリング要素:
• 表現型類似度 (Phenotype Score)
• 変異病原性 (Variant Score)
• 遺伝子-疾患関連 (Gene Score)
• 遺伝形式整合性

入力HPO例:
• HP:0001249 (知的障害)
• HP:0001250 (てんかん)
• HP:0000252 (小頭症)

出力:
• 候補遺伝子ランキング (Combined Score順)
• HTML/TSVレポート
• 遺伝子-表現型マッチング詳細"""
            },
            {
                "name": "Step 9: GATK gCNV (Advanced CNV)",
                "color": "#16a085",
                "icon": "9",
                "tools": ["GATK GermlineCNVCaller", "Panel of Normals (10 controls)"],
                "input": "BAM file + Control BAMs",
                "output": "High-confidence CNV calls (VCF)",
                "time": "~15-20 min",
                "optional": True,
                "advanced": True,
                "description": """【GATK gCNV（高精度CNV解析）】
GATK gCNVはCNVkitより高精度なCNV検出を行います。

★2026拡張(singleton/trio共通・自動):
• 低MAPQ(<10)偽ホモ欠失を後処理で除外、深度がコールを否定する偽CNVを降格
• 疾患遺伝子を含む評価不能CNVを「直交確認要(MLPA/CMA)」に分離(cnv_indeterminate_orthogonal.tsv)
• WES盲点タブ(WES_BlindSpots): パラログ/CNV多発/イントロン豊富/リピート伸長遺伝子を理由+推奨検査付きで一覧
• 詳細設定で「mappability補正版PoN」を選ぶと偽欠失をモデルレベルでも除去(Nanbyome専用,上流根治)

特徴:
• Panel of Normals (PoN)による正規化
• 10サンプル以上のコントロールBAMを使用
• ベイズ推定によるCNV検出
• エクソーム/ターゲットシーケンス対応

解析フロー:
1. CollectReadCounts: リードカウント収集
2. DetermineGermlineContigPloidy: 倍数性推定
3. GermlineCNVCaller: CNV検出
4. PostprocessGermlineCNVCalls: 後処理

出力:
• 高信頼度CNVコールVCF
• セグメントファイル
• 品質メトリクス"""
            },
            {
                "name": "Step 10: ExpansionHunter (Repeat Expansion)",
                "color": "#d35400",
                "icon": "10",
                "tools": ["ExpansionHunter v5.0", "Variant Catalog (GRCh38)"],
                "input": "BAM file",
                "output": "Repeat expansion genotypes (VCF/JSON)",
                "time": "~3 min",
                "optional": True,
                "advanced": True,
                "description": """【ExpansionHunter（リピート伸長解析）】
既知の病的リピート伸長を検出します。

対象疾患例:
• ハンチントン病 (HTT CAGリピート)
• 脆弱X症候群 (FMR1 CGGリピート)
• ALS/FTD (C9orf72 GGGGCCリピート)
• 筋強直性ジストロフィー (DMPK CTGリピート)
• フリードライヒ失調症 (FXN GAAリピート)
• 脊髄小脳変性症 (各種)

特徴:
• 60+の既知病的リピートを同時解析
• 正常/中間/病的範囲の判定
• ショートリードからのリピート長推定
• VCF/JSON形式で出力

Variant Catalogで定義された全STR座位を解析します。"""
            },
            {
                "name": "Step 11: Mosaic Variant Detection",
                "color": "#c0392b",
                "icon": "11",
                "tools": ["Mutect2 (tumor-only mode)", "VAF filtering (1-40%)"],
                "input": "BAM file",
                "output": "Mosaic candidates (VCF + TSV)",
                "time": "~10-15 min",
                "optional": True,
                "advanced": True,
                "description": """【モザイク変異検出】
体細胞モザイク変異を検出します。

モザイクとは:
• 受精後の体細胞分裂で生じた変異
• 全細胞ではなく一部の細胞にのみ存在
• VAF (Variant Allele Frequency) 1-40%

検出手法:
• Mutect2 tumor-onlyモード
• 高感度変異検出アルゴリズム
• VAFフィルタリング (1-40%)
• 品質フィルタリング

臨床的意義:
• 神経発達障害の原因同定
• 表現型の部分的説明
• 予後予測への寄与

出力: VCF + TSVサマリー"""
            },
            {
                "name": "Step 12: mtDNA Analysis",
                "color": "#2980b9",
                "icon": "12",
                "tools": ["Mutect2 (mitochondria mode)", "Heteroplasmy detection"],
                "input": "BAM file",
                "output": "mtDNA variants + copy number",
                "time": "~5 min",
                "optional": True,
                "advanced": True,
                "description": """【ミトコンドリアDNA解析】
ミトコンドリアDNA(mtDNA)の包括的解析を行います。

解析内容:
• mtDNA変異検出 (SNV/Indel)
• ヘテロプラスミーレベルの定量 (0-100%)
• mtDNAコピー数の推定
• 病原性変異のアノテーション

対象疾患例:
• MELAS (m.3243A>G)
• MERRF (m.8344A>G)
• Leigh症候群
• LHON (視神経萎縮)
• ミトコンドリアミオパチー

特徴:
• Mutect2 mitochondriaモード使用
• 低頻度ヘテロプラスミー検出 (>1%)
• MITOMAPデータベース照合

出力: mtDNA VCF + ヘテロプラスミーレポート"""
            },
            {
                "name": "Step 13: Report Generation",
                "color": "#2c3e50",
                "icon": "13",
                "tools": ["Custom scripts", "MultiQC"],
                "output_files": ["Final VCF", "TSV summary", "HTML report", "Excel export"],
                "input": "All analysis results",
                "output": "Clinical reports",
                "time": "~3 min",
                "description": """【レポート生成】
全ての解析結果を統合し、臨床レポートを生成します。

出力形式:
• VCF: 全変異データ（他ツール連携用）
• TSV: タブ区切りテキスト（解析用）
• HTML: インタラクティブレポート（ブラウザ表示）
• Excel: フィルタリング可能な表形式

レポート内容:
• 候補変異サマリー
• 品質管理メトリクス
• 遺伝形式別変異リスト
• CNV/STR/モザイク結果統合
• Exomiser優先順位結果

追加機能:
• IGV用セッションファイル
• MultiQC統合レポート
• 臨床医向けサマリー"""
            }
        ]

    def create_step_widget(self, step, step_num):
        """ステップウィジェットを作成"""
        frame = QFrame()
        frame.setStyleSheet(f"""
            QFrame {{
                background-color: white;
                border: 3px solid {step["color"]};
                border-radius: 12px;
                margin: 8px 20px;
            }}
        """)

        layout = QVBoxLayout(frame)
        layout.setContentsMargins(18, 12, 18, 12)
        layout.setSpacing(8)

        # ヘッダー
        header = QHBoxLayout()

        # ステップ番号（円形バッジ）
        step_num_label = QLabel(step["icon"])
        step_num_label.setFixedSize(40, 40)
        step_num_label.setAlignment(Qt.AlignCenter)
        step_num_label.setStyleSheet(f"""
            QLabel {{
                background-color: {step["color"]};
                color: white;
                font-size: 20px;
                font-weight: bold;
                border-radius: 20px;
            }}
        """)
        header.addWidget(step_num_label)

        # ステップ名
        name_label = QLabel(step["name"])
        name_label.setFont(QFont("Arial", 16, QFont.Bold))
        name_label.setStyleSheet(f"color: {step['color']}; margin-left: 8px;")
        header.addWidget(name_label)

        header.addStretch()

        # バッジ
        if step.get("trio_only"):
            badge = QLabel("Trio Only")
            badge.setStyleSheet("""
                QLabel {
                    background-color: #e67e22;
                    color: white;
                    padding: 4px 10px;
                    border-radius: 10px;
                    font-size: 12px;
                    font-weight: bold;
                }
            """)
            header.addWidget(badge)

        if step.get("optional"):
            badge = QLabel("Optional")
            badge.setStyleSheet("""
                QLabel {
                    background-color: #95a5a6;
                    color: white;
                    padding: 4px 10px;
                    border-radius: 10px;
                    font-size: 12px;
                    font-weight: bold;
                }
            """)
            header.addWidget(badge)

        if step.get("parallel"):
            badge = QLabel("Parallel")
            badge.setStyleSheet("""
                QLabel {
                    background-color: #9b59b6;
                    color: white;
                    padding: 4px 10px;
                    border-radius: 10px;
                    font-size: 12px;
                    font-weight: bold;
                }
            """)
            header.addWidget(badge)

        if step.get("advanced"):
            badge = QLabel("Advanced")
            badge.setStyleSheet("""
                QLabel {
                    background-color: #16a085;
                    color: white;
                    padding: 4px 10px;
                    border-radius: 10px;
                    font-size: 12px;
                    font-weight: bold;
                }
            """)
            header.addWidget(badge)

        # 所要時間
        time_label = QLabel(f"TIME: {step['time']}")
        time_label.setStyleSheet("color: #595959; font-size: 14px; font-weight: bold; margin-left: 10px;")
        header.addWidget(time_label)

        layout.addLayout(header)

        # 区切り線
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        line.setStyleSheet(f"background-color: {step['color']}; max-height: 2px;")
        layout.addWidget(line)

        # メインコンテンツ（左: ツール、右: INPUT/OUTPUT + 説明）
        content = QHBoxLayout()
        content.setSpacing(15)

        # 左側: ツール情報
        left_widget = QWidget()
        left_layout = QVBoxLayout(left_widget)
        left_layout.setContentsMargins(0, 8, 0, 0)
        left_layout.setSpacing(4)

        tools_label = QLabel("<b>⚙ TOOLS:</b>")
        tools_label.setStyleSheet("color: #2c3e50; font-size: 17px; font-weight: bold;")
        left_layout.addWidget(tools_label)

        for tool in step.get("tools", []):
            tool_item = QLabel(f"  • {tool}")
            tool_item.setStyleSheet("color: #34495e; font-size: 15px;")
            tool_item.setWordWrap(True)
            left_layout.addWidget(tool_item)

        # プラグイン（VEPの場合）
        if "plugins" in step:
            plugins_label = QLabel("<b>🔌 PLUGINS:</b>")
            plugins_label.setStyleSheet("color: #8e44ad; font-size: 17px; font-weight: bold; margin-top: 8px;")
            left_layout.addWidget(plugins_label)
            plugins_text = ", ".join(step["plugins"])
            plugins_item = QLabel(f"  {plugins_text}")
            plugins_item.setStyleSheet("color: #34495e; font-size: 15px;")
            plugins_item.setWordWrap(True)
            left_layout.addWidget(plugins_item)

        # パターン（Slivarの場合）
        if "patterns" in step:
            patterns_label = QLabel("<b>🔎 DETECTION PATTERNS:</b>")
            patterns_label.setStyleSheet("color: #d35400; font-size: 17px; font-weight: bold; margin-top: 8px;")
            left_layout.addWidget(patterns_label)
            for pattern in step["patterns"]:
                pattern_item = QLabel(f"  • {pattern}")
                pattern_item.setStyleSheet("color: #34495e; font-size: 15px;")
                left_layout.addWidget(pattern_item)

        # フィルター（Filteringの場合）
        if "filters" in step:
            filters_label = QLabel("<b>🎯 FILTERS:</b>")
            filters_label.setStyleSheet("color: #c0392b; font-size: 17px; font-weight: bold; margin-top: 8px;")
            left_layout.addWidget(filters_label)
            for f in step["filters"]:
                filter_item = QLabel(f"  • {f}")
                filter_item.setStyleSheet("color: #34495e; font-size: 15px;")
                left_layout.addWidget(filter_item)

        # 出力ファイル（Reportの場合）
        if "output_files" in step:
            files_label = QLabel("<b>📁 OUTPUT FILES:</b>")
            files_label.setStyleSheet("color: #16a085; font-size: 17px; font-weight: bold; margin-top: 8px;")
            left_layout.addWidget(files_label)
            for f in step["output_files"]:
                file_item = QLabel(f"  • {f}")
                file_item.setStyleSheet("color: #34495e; font-size: 15px;")
                left_layout.addWidget(file_item)

        left_layout.addStretch()
        content.addWidget(left_widget, stretch=1)

        # 右側: INPUT/OUTPUT + 説明
        right_widget = QWidget()
        right_widget.setStyleSheet("""
            QWidget {
                background-color: #f8f9fa;
                border-radius: 8px;
            }
        """)
        right_layout = QVBoxLayout(right_widget)
        right_layout.setContentsMargins(12, 10, 12, 10)
        right_layout.setSpacing(8)

        # INPUT
        input_label = QLabel(f"<b>📥 INPUT:</b> {step['input']}")
        input_label.setStyleSheet("color: #2980b9; font-size: 16px; font-weight: bold;")
        input_label.setWordWrap(True)
        right_layout.addWidget(input_label)

        # OUTPUT
        output_label = QLabel(f"<b>📤 OUTPUT:</b> {step['output']}")
        output_label.setStyleSheet("color: #1a8535; font-size: 16px; font-weight: bold;")
        output_label.setWordWrap(True)
        right_layout.addWidget(output_label)

        # 区切り線
        desc_line = QFrame()
        desc_line.setFrameShape(QFrame.HLine)
        desc_line.setStyleSheet("background-color: #ddd; max-height: 1px; margin-top: 4px; margin-bottom: 4px;")
        right_layout.addWidget(desc_line)

        # 説明（初見の人向け）
        desc_title = QLabel("<b>📖 What this step does:</b>")
        desc_title.setStyleSheet("color: #2c3e50; font-size: 18px; font-weight: bold; margin-top: 4px;")
        right_layout.addWidget(desc_title)

        desc_label = QLabel(step.get("description", ""))
        desc_label.setStyleSheet("color: #34495e; font-size: 16px; line-height: 1.5;")
        desc_label.setWordWrap(True)
        right_layout.addWidget(desc_label)

        right_layout.addStretch()
        content.addWidget(right_widget, stretch=2)

        layout.addLayout(content)

        return frame

    def create_arrow(self):
        """矢印ウィジェットを作成"""
        arrow = QLabel("▼")
        arrow.setStyleSheet("""
            QLabel {
                color: #3498db;
                font-size: 36px;
                padding: 0px;
                margin: 0px;
            }
        """)
        arrow.setAlignment(Qt.AlignCenter)
        return arrow

    def create_legend(self):
        """凡例を作成"""
        legend = QFrame()
        legend.setStyleSheet("""
            QFrame {
                background-color: #f8f9fa;
                border: 1px solid #ddd;
                border-radius: 5px;
                padding: 8px;
            }
        """)
        layout = QHBoxLayout(legend)

        legend_label = QLabel("<b>Legend:</b>")
        legend_label.setStyleSheet("font-size: 14px;")
        layout.addWidget(legend_label)

        # Trio Only
        trio_badge = QLabel("Trio Only")
        trio_badge.setStyleSheet("""
            QLabel {
                background-color: #e67e22;
                color: white;
                padding: 4px 10px;
                border-radius: 10px;
                font-size: 12px;
            }
        """)
        layout.addWidget(trio_badge)

        # Optional
        optional_badge = QLabel("Optional")
        optional_badge.setStyleSheet("""
            QLabel {
                background-color: #95a5a6;
                color: white;
                padding: 4px 10px;
                border-radius: 10px;
                font-size: 12px;
            }
        """)
        layout.addWidget(optional_badge)

        # Parallel
        parallel_badge = QLabel("Parallel")
        parallel_badge.setStyleSheet("""
            QLabel {
                background-color: #9b59b6;
                color: white;
                padding: 4px 10px;
                border-radius: 10px;
                font-size: 12px;
            }
        """)
        layout.addWidget(parallel_badge)

        # Advanced (V6 New)
        advanced_badge = QLabel("Advanced (V6)")
        advanced_badge.setStyleSheet("""
            QLabel {
                background-color: #16a085;
                color: white;
                padding: 4px 10px;
                border-radius: 10px;
                font-size: 12px;
            }
        """)
        layout.addWidget(advanced_badge)

        layout.addStretch()

        # 合計時間
        total_time = QLabel("Total: ~1.5-2h (Singleton) / ~2.5-3.5h (Trio) | +1h with Advanced Modules")
        total_time.setStyleSheet("color: #666; font-size: 13px;")
        layout.addWidget(total_time)

        return legend


class PipelineWorker(_BaseAnalysisWorker):
    """パイプライン実行用のワーカースレッド (AnalysisWorkerを継承)"""

    def __init__(self, config_file, script_path, env_vars=None):
        command = ['bash', script_path, config_file]
        super().__init__(command, task_name="Pipeline", env=env_vars)
        self.config_file = config_file
        self.script_path = script_path


class SampleInputWidget(QGroupBox):
    """サンプル入力用のウィジェット（FASTQ/VCF両対応）"""

    # FASTQファイル選択時にサンプルIDを自動設定した場合に発行
    sample_id_auto_set = pyqtSignal(str, str)  # sample_type, sample_id
    # 入力モード変更時に発行
    input_mode_changed = pyqtSignal(str)  # "fastq" or "vcf"

    def __init__(self, title, sample_type, parent=None):
        super().__init__(title, parent)
        self.sample_type = sample_type
        self.input_mode = "fastq"  # "fastq" or "vcf"
        self.setup_ui()

    def setup_ui(self):
        layout = QGridLayout()
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setVerticalSpacing(6)
        layout.setHorizontalSpacing(8)
        # 列幅を固定/伸縮に振り分けて右端を揃える（ずれ防止）
        # col0: ラベル(固定) / col1: 入力欄(伸縮) / col2: Browse(固定)
        layout.setColumnStretch(0, 0)
        layout.setColumnStretch(1, 1)
        layout.setColumnStretch(2, 0)
        layout.setColumnMinimumWidth(0, 110)

        # 入力モード選択（FASTQ / VCF）
        mode_layout = QHBoxLayout()
        self.mode_group = QButtonGroup(self)
        self.fastq_radio = QRadioButton("FASTQ")
        self.fastq_radio.setChecked(True)
        self.fastq_radio.toggled.connect(self._on_mode_changed)
        self.mode_group.addButton(self.fastq_radio)
        mode_layout.addWidget(self.fastq_radio)
        self.vcf_radio = QRadioButton("VCF")
        self.vcf_radio.toggled.connect(self._on_mode_changed)
        self.mode_group.addButton(self.vcf_radio)
        mode_layout.addWidget(self.vcf_radio)
        mode_layout.addStretch()
        layout.addLayout(mode_layout, 0, 0, 1, 3)

        # サンプルID
        layout.addWidget(QLabel("Sample ID:"), 1, 0)
        self.id_edit = QLineEdit()
        self.id_edit.setPlaceholderText(f"Enter {self.sample_type} ID (自動入力可)")
        layout.addWidget(self.id_edit, 1, 1, 1, 2)

        # ── FASTQ入力フィールド ──
        self.fastq_r1_label = QLabel("FASTQ R1:")
        layout.addWidget(self.fastq_r1_label, 2, 0)
        self.r1_edit = QLineEdit()
        self.r1_edit.setPlaceholderText("Select R1 FASTQ file")
        layout.addWidget(self.r1_edit, 2, 1)
        self.r1_btn = QPushButton("Browse...")
        self.r1_btn.clicked.connect(lambda: self.browse_file(self.r1_edit, is_r1=True))
        layout.addWidget(self.r1_btn, 2, 2)

        self.fastq_r2_label = QLabel("FASTQ R2:")
        layout.addWidget(self.fastq_r2_label, 3, 0)
        self.r2_edit = QLineEdit()
        self.r2_edit.setPlaceholderText("Select R2 FASTQ file")
        layout.addWidget(self.r2_edit, 3, 1)
        self.r2_btn = QPushButton("Browse...")
        self.r2_btn.clicked.connect(lambda: self.browse_file(self.r2_edit, is_r1=False))
        layout.addWidget(self.r2_btn, 3, 2)

        # ── VCF入力フィールド（初期非表示） ──
        self.vcf_label = QLabel("VCF:")
        layout.addWidget(self.vcf_label, 4, 0)
        self.vcf_edit = QLineEdit()
        self.vcf_edit.setPlaceholderText("Select VCF file (.vcf / .vcf.gz)")
        layout.addWidget(self.vcf_edit, 4, 1)
        self.vcf_btn = QPushButton("Browse...")
        self.vcf_btn.clicked.connect(self._browse_vcf)
        layout.addWidget(self.vcf_btn, 4, 2)

        self.vcf_bam_label = QLabel("BAM (任意):")
        layout.addWidget(self.vcf_bam_label, 5, 0)
        self.vcf_bam_edit = QLineEdit()
        self.vcf_bam_edit.setPlaceholderText("BAM file (SV/CNV/Repeat解析に使用、省略可)")
        layout.addWidget(self.vcf_bam_edit, 5, 1)
        self.vcf_bam_btn = QPushButton("Browse...")
        self.vcf_bam_btn.clicked.connect(self._browse_vcf_bam)
        layout.addWidget(self.vcf_bam_btn, 5, 2)

        # VCFフィールドを初期非表示
        for w in (self.vcf_label, self.vcf_edit, self.vcf_btn,
                  self.vcf_bam_label, self.vcf_bam_edit, self.vcf_bam_btn):
            w.hide()

        self.setLayout(layout)

    def _on_mode_changed(self):
        """FASTQ/VCFモード切替"""
        is_vcf = self.vcf_radio.isChecked()
        self.input_mode = "vcf" if is_vcf else "fastq"

        # FASTQ系の表示切替
        for w in (self.fastq_r1_label, self.r1_edit, self.r1_btn,
                  self.fastq_r2_label, self.r2_edit, self.r2_btn):
            w.setVisible(not is_vcf)

        # VCF系の表示切替
        for w in (self.vcf_label, self.vcf_edit, self.vcf_btn,
                  self.vcf_bam_label, self.vcf_bam_edit, self.vcf_bam_btn):
            w.setVisible(is_vcf)

        self.input_mode_changed.emit(self.input_mode)

    def browse_file(self, line_edit, is_r1=False):
        """ファイル選択ダイアログ"""
        # 既定は extradrive1（無ければ ~/NGS）。前回選択があればそのディレクトリを記憶。
        start_dir = "/data/extradrive1" if os.path.isdir("/data/extradrive1") \
            else os.path.expanduser("~/NGS")
        if self.r1_edit.text():
            start_dir = os.path.dirname(self.r1_edit.text())

        dialog = QFileDialog(self, f"Select FASTQ file for {self.sample_type}", start_dir)
        dialog.setNameFilter("FASTQ files (*.fastq.gz *.fq.gz *.fastq *.fq);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        file_path = None
        if dialog.exec_():
            files = dialog.selectedFiles()
            file_path = files[0] if files else None
        if file_path:
            line_edit.setText(file_path)

            # R1選択時にサンプルIDを自動抽出して設定 (常に更新)
            if is_r1:
                sample_id = extract_sample_id_from_fastq(file_path)
                if sample_id:
                    self.id_edit.setText(sample_id)
                    self.sample_id_auto_set.emit(self.sample_type, sample_id)

            # R1選択時にR2を自動検出 (常に更新)
            if is_r1:
                r2_path = self.auto_detect_r2(file_path)
                if r2_path:
                    self.r2_edit.setText(r2_path)

    def auto_detect_r2(self, r1_path):
        """R1パスからR2パスを自動検出"""
        r1_dir = os.path.dirname(r1_path)
        r1_name = os.path.basename(r1_path)

        # パターンでR2を検索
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

    def _browse_vcf(self):
        """VCFファイル選択"""
        start_dir = os.path.expanduser("~")
        if self.vcf_edit.text():
            start_dir = os.path.dirname(self.vcf_edit.text())
        dialog = QFileDialog(self, f"Select VCF file for {self.sample_type}", start_dir)
        dialog.setNameFilter("VCF files (*.vcf *.vcf.gz);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                self.vcf_edit.setText(files[0])
                if not self.id_edit.text():
                    name = os.path.basename(files[0])
                    name = re.sub(r'\.(vcf|vcf\.gz)$', '', name)
                    self.id_edit.setText(name)
                    self.sample_id_auto_set.emit(self.sample_type, name)

    def _browse_vcf_bam(self):
        """VCFモード用BAMファイル選択"""
        start_dir = os.path.expanduser("~")
        if self.vcf_bam_edit.text():
            start_dir = os.path.dirname(self.vcf_bam_edit.text())
        dialog = QFileDialog(self, f"Select BAM for {self.sample_type} (SV/CNV解析用)", start_dir)
        dialog.setNameFilter("BAM files (*.bam);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                self.vcf_bam_edit.setText(files[0])

    def get_data(self):
        """入力データを取得"""
        data = {
            'id': self.id_edit.text().strip(),
            'r1': self.r1_edit.text().strip(),
            'r2': self.r2_edit.text().strip(),
            'input_mode': self.input_mode,
        }
        if self.input_mode == "vcf":
            data['vcf'] = self.vcf_edit.text().strip()
            bam = self.vcf_bam_edit.text().strip()
            data['bam'] = bam
            if bam:
                bai = bam + ".bai"
                if not os.path.exists(bai):
                    bai = bam.replace(".bam", ".bai")
                data['bai'] = bai if os.path.exists(bai) else ""
            else:
                data['bai'] = ""
        return data

    def is_valid(self):
        """入力が有効かチェック"""
        data = self.get_data()
        if not data['id']:
            return False
        if self.input_mode == "vcf":
            return bool(data.get('vcf'))
        return all([data['r1'], data['r2']])

    def clear(self):
        """入力をクリア"""
        self.id_edit.clear()
        self.r1_edit.clear()
        self.r2_edit.clear()
        self.vcf_edit.clear()
        self.vcf_bam_edit.clear()


class TrioInputPanel(QWidget):
    """Trioモード用入力パネル"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.proband_widget = SampleInputWidget("Proband (Child)", "Proband")
        self.father_widget = SampleInputWidget("Father", "Father")
        self.mother_widget = SampleInputWidget("Mother", "Mother")

        layout.addWidget(self.proband_widget)
        layout.addWidget(self.father_widget)
        layout.addWidget(self.mother_widget)

    def is_valid(self):
        return (self.proband_widget.is_valid() and
                self.father_widget.is_valid() and
                self.mother_widget.is_valid())

    def get_data(self):
        return {
            'proband': self.proband_widget.get_data(),
            'father': self.father_widget.get_data(),
            'mother': self.mother_widget.get_data()
        }

    def is_vcf_mode(self):
        """いずれかのサンプルがVCFモードか判定"""
        return self.proband_widget.input_mode == "vcf"


class SingletonInputPanel(QWidget):
    """Singletonモード用入力パネル"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup_ui()
        # 縦方向に拡張しないように設定
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)

    def setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        self.sample_widget = SampleInputWidget("Sample", "Sample")
        layout.addWidget(self.sample_widget)

    def is_valid(self):
        return self.sample_widget.is_valid()

    def get_data(self):
        return {'sample': self.sample_widget.get_data()}

    def is_vcf_mode(self):
        """サンプルがVCFモードか判定"""
        return self.sample_widget.input_mode == "vcf"


class NGSPipelineGUI(QMainWindow):
    """NGS Analysis Pipeline v6 GUI メインウィンドウ"""

    def __init__(self):
        super().__init__()
        self.config = get_config()
        self.worker = None
        self.config_file = None
        self.current_mode = "trio"  # "trio" or "singleton"
        self.current_preset = "comprehensive"  # プリセット（COMPREHENSIVEがデフォルト）
        self.advanced_settings = PRESETS["comprehensive"]["settings"].copy() if "comprehensive" in PRESETS else PRESETS.get("standard", {}).get("settings", {}).copy()
        self.pipeline_start_time = None  # パイプライン開始時刻
        self._disclaimer_accepted = False  # 臨床免責事項承認フラグ
        # ログのバッチ flush（チカチカ抑制: 大量stdoutを50ms間隔でまとめて描画）
        self._log_buffer = []
        self._log_flush_timer = QTimer(self)
        self._log_flush_timer.setSingleShot(True)
        self._log_flush_timer.setInterval(50)
        self._log_flush_timer.timeout.connect(self._flush_log_buffer)
        self.setup_ui()
        self.setup_style()

    def setup_ui(self):
        """UIをセットアップ"""
        self.setWindowTitle("NGS Analysis Pipeline v6")
        self.setWindowOpacity(0.92)   # 半透明

        # メニューバーを確実に表示（Linux環境でメニューバーが表示されない場合の対策）
        menubar = self.menuBar()
        menubar.setNativeMenuBar(False)  # Linuxでメニューバーを確実に表示
        self.setMinimumSize(950, 900)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)


        # Pipeline Flow & Info ボタン
        flow_btn_layout = QHBoxLayout()
        flow_btn_layout.addStretch()

        self.pipeline_flow_btn = QPushButton("📈 Pipeline Flow")
        self.pipeline_flow_btn.setStyleSheet("""
            QPushButton {
                background-color: #17a2b8;
                color: white;
                padding: 6px 15px;
                border-radius: 15px;
                font-size: 12px;
            }
            QPushButton:hover {
                background-color: #138496;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.pipeline_flow_btn.clicked.connect(self.show_pipeline_flow)
        flow_btn_layout.addWidget(self.pipeline_flow_btn)

        self.pipeline_info_btn = QPushButton("ℹ Pipeline Info")
        self.pipeline_info_btn.setStyleSheet("""
            QPushButton {
                background-color: #6c757d;
                color: white;
                padding: 6px 15px;
                border-radius: 15px;
                font-size: 12px;
            }
            QPushButton:hover {
                background-color: #5a6268;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.pipeline_info_btn.clicked.connect(self.show_pipeline_info)
        flow_btn_layout.addWidget(self.pipeline_info_btn)

        flow_btn_layout.addStretch()
        main_layout.addLayout(flow_btn_layout)

        # === モード選択タブ（コンパクト） ===
        self.mode_tab_widget = QTabWidget()
        self.mode_tab_widget.setStyleSheet("""
            QTabWidget::pane {
                border: none;
                padding: 0px;
                margin: 0px;
            }
            QTabBar::tab {
                font-size: 16px;
                font-weight: bold;
                padding: 8px 40px;
                margin-right: 5px;
                border-top-left-radius: 8px;
                border-top-right-radius: 8px;
                min-width: 180px;
            }
            QTabBar::tab:selected {
                background-color: #3498db;
                color: white;
            }
            QTabBar::tab:!selected {
                background-color: #ecf0f1;
                color: #595959;
            }
            QTabBar::tab:!selected:hover {
                background-color: #bdc3c7;
            }
        """)
        self.mode_tab_widget.setMaximumHeight(40)  # タブバーの高さのみに制限

        # Trio Analysis タブ（説明なし、スペースを有効活用）
        self.trio_tab = QWidget()
        trio_tab_layout = QVBoxLayout(self.trio_tab)
        trio_tab_layout.setContentsMargins(0, 0, 0, 0)

        # Singleton Analysis タブ（説明なし、スペースを有効活用）
        self.singleton_tab = QWidget()
        singleton_tab_layout = QVBoxLayout(self.singleton_tab)
        singleton_tab_layout.setContentsMargins(0, 0, 0, 0)

        # タブ追加
        self.mode_tab_widget.addTab(self.trio_tab, "Trio Analysis")
        self.mode_tab_widget.addTab(self.singleton_tab, "Singleton Analysis")

        # タブ変更シグナルは setup_ui の最後で接続（メソッドが確実に定義された後）

        # 互換性のための属性（既存コードとの互換性）
        self.mode_group = None
        self.trio_radio = None
        self.singleton_radio = None

        # === スプリッター（Family Analysisと同じレイアウト） ===
        self.splitter = QSplitter(Qt.Vertical)

        # === 上部パネル ===
        self.upper_widget = QWidget()
        self.upper_layout = QVBoxLayout(self.upper_widget)
        self.upper_layout.setContentsMargins(0, 0, 0, 0)

        self.upper_layout.addWidget(self.mode_tab_widget)

        # スクロールエリア
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll_widget = QWidget()
        self.scroll_layout = QVBoxLayout(self.scroll_widget)

        # === サンプル入力セクション ===
        samples_group = QGroupBox("Sample Information")
        samples_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        samples_layout = QVBoxLayout()
        samples_layout.setContentsMargins(5, 5, 5, 5)
        samples_layout.setSpacing(0)

        # スタックウィジェット（Trio/Singleton切り替え）
        self.input_stack = QStackedWidget()
        self.input_stack.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        self.trio_panel = TrioInputPanel()
        self.singleton_panel = SingletonInputPanel()
        self.input_stack.addWidget(self.trio_panel)
        self.input_stack.addWidget(self.singleton_panel)
        # 初期状態はTrioモードなのでTrioパネルの高さに設定
        self.input_stack.setFixedHeight(self.trio_panel.sizeHint().height())

        samples_layout.addWidget(self.input_stack)
        samples_group.setLayout(samples_layout)
        self.scroll_layout.addWidget(samples_group)

        # === PED Individual ID 候補表示（Trioモード時） ===
        self.ped_suggest_group = QGroupBox("PED Individual ID Candidates")
        self.ped_suggest_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        self.ped_suggest_group.setStyleSheet("""
            QGroupBox {
                background-color: #fff3cd;
                border: 1px solid #ffc107;
                border-radius: 5px;
            }
            QGroupBox::title {
                color: #856404;
            }
        """)
        ped_suggest_layout = QGridLayout()
        ped_suggest_layout.setContentsMargins(8, 5, 8, 5)

        # 候補ラベル
        ped_suggest_layout.addWidget(QLabel("<b>Proband:</b>"), 0, 0)
        self.ped_proband_label = QLabel("-")
        self.ped_proband_label.setStyleSheet("color: #d63384; font-weight: bold;")
        ped_suggest_layout.addWidget(self.ped_proband_label, 0, 1)

        ped_suggest_layout.addWidget(QLabel("<b>Father:</b>"), 0, 2)
        self.ped_father_label = QLabel("-")
        self.ped_father_label.setStyleSheet("color: #0d6efd;")
        ped_suggest_layout.addWidget(self.ped_father_label, 0, 3)

        ped_suggest_layout.addWidget(QLabel("<b>Mother:</b>"), 0, 4)
        self.ped_mother_label = QLabel("-")
        self.ped_mother_label.setStyleSheet("color: #6f42c1;")
        ped_suggest_layout.addWidget(self.ped_mother_label, 0, 5)

        # PED作成ボタン
        self.quick_ped_btn = QPushButton("PEDファイル作成")
        self.quick_ped_btn.setStyleSheet("""
            QPushButton {
                background-color: #ffc107;
                color: #000;
                padding: 5px 15px;
                border-radius: 5px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #e0a800;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.quick_ped_btn.clicked.connect(self.open_ped_creator)
        ped_suggest_layout.addWidget(self.quick_ped_btn, 0, 6)

        self.ped_suggest_group.setLayout(ped_suggest_layout)
        self.scroll_layout.addWidget(self.ped_suggest_group)

        # Trioパネルのサンプル変更時にPED候補を更新
        self.trio_panel.proband_widget.id_edit.textChanged.connect(self.update_ped_candidates)
        self.trio_panel.father_widget.id_edit.textChanged.connect(self.update_ped_candidates)
        self.trio_panel.mother_widget.id_edit.textChanged.connect(self.update_ped_candidates)

        # === 出力設定セクション ===
        output_group = QGroupBox("Output Settings")
        output_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        output_layout = QGridLayout()
        output_layout.setContentsMargins(8, 8, 8, 8)
        output_layout.setVerticalSpacing(6)

        # 出力ディレクトリ
        output_layout.addWidget(QLabel("Output Directory:"), 0, 0)
        self.output_dir_edit = QLineEdit()
        self.output_dir_edit.setPlaceholderText("Select output directory")
        output_layout.addWidget(self.output_dir_edit, 0, 1)
        output_dir_btn = QPushButton("Browse...")
        output_dir_btn.clicked.connect(self.browse_output_dir)
        output_layout.addWidget(output_dir_btn, 0, 2)

        # PEDファイル (Trioのみ)
        self.ped_label = QLabel("PED File:")
        output_layout.addWidget(self.ped_label, 1, 0)
        self.ped_file_edit = QLineEdit()
        self.ped_file_edit.setPlaceholderText("Select PED file for inheritance analysis (Trio only)")
        output_layout.addWidget(self.ped_file_edit, 1, 1)

        # PEDファイル選択・作成ボタン（横に並べる）
        ped_btn_layout = QHBoxLayout()
        self.ped_btn = QPushButton("Browse...")
        self.ped_btn.clicked.connect(self.browse_ped_file)
        ped_btn_layout.addWidget(self.ped_btn)

        self.ped_create_btn = QPushButton("新規作成...")
        self.ped_create_btn.setStyleSheet("""
            QPushButton {
                background-color: #9b59b6;
                color: white;
            }
            QPushButton:hover {
                background-color: #8e44ad;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.ped_create_btn.clicked.connect(self.open_ped_creator)
        ped_btn_layout.addWidget(self.ped_create_btn)

        ped_btn_widget = QWidget()
        ped_btn_widget.setLayout(ped_btn_layout)
        output_layout.addWidget(ped_btn_widget, 1, 2)

        # HPO Terms (元のQLineEdit + 日本語検索ボタン)
        output_layout.addWidget(QLabel("HPO Terms:"), 2, 0)
        self.hpo_edit = QLineEdit()
        self.hpo_edit.setPlaceholderText("HP:0001250,HP:0001263  (直接入力 or 日本語検索ボタン)")
        output_layout.addWidget(self.hpo_edit, 2, 1)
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

        # BEDファイル選択（WES/WGS切り替え）
        bed_label = QLabel("Target BED:")
        output_layout.addWidget(bed_label, 3, 0)
        self.bed_file_edit = QLineEdit()
        self.bed_file_edit.setPlaceholderText("BEDファイルを選択 (空欄 = WGS全領域解析)")
        self.bed_file_edit.textChanged.connect(self.update_analysis_mode_label)
        output_layout.addWidget(self.bed_file_edit, 3, 1)

        # BEDファイル選択ボタンとモード表示
        bed_btn_layout = QHBoxLayout()
        self.bed_browse_btn = QPushButton("Browse...")
        self.bed_browse_btn.clicked.connect(self.browse_bed_file)
        bed_btn_layout.addWidget(self.bed_browse_btn)

        self.bed_clear_btn = QPushButton("Clear")
        self.bed_clear_btn.setStyleSheet("""
            QPushButton {
                background-color: #95a5a6;
                color: white;
            }
            QPushButton:hover {
                background-color: #595959;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.bed_clear_btn.clicked.connect(lambda: self.bed_file_edit.clear())
        bed_btn_layout.addWidget(self.bed_clear_btn)

        # WES/WGSモード表示ラベル
        self.analysis_mode_label = QLabel("WGS")
        self.analysis_mode_label.setStyleSheet("""
            QLabel {
                background-color: #3498db;
                color: white;
                padding: 4px 12px;
                border-radius: 10px;
                font-weight: bold;
                font-size: 11px;
            }
        """)
        bed_btn_layout.addWidget(self.analysis_mode_label)

        bed_btn_widget = QWidget()
        bed_btn_widget.setLayout(bed_btn_layout)
        output_layout.addWidget(bed_btn_widget, 3, 2)

        # CNVコントロールコホート (bait/プラットフォーム別) — Singleton/Trio共通
        # CNVはbait一致コントロールが大前提。config/cnv_control_cohorts.tsv から選択肢を読む。
        output_layout.addWidget(QLabel("CNVコントロール:"), 4, 0)
        self.cnv_cohort_combo = QComboBox()
        self.cnv_cohort_combo.addItem("(未指定 — 既定: Macrogen WGS)", "")
        self._cnv_cohorts = self._load_cnv_cohorts()
        for c in self._cnv_cohorts:
            suffix = "" if c['ready'] else " ⚠未設定"
            self.cnv_cohort_combo.addItem(
                f"{c['label']} [{c['type']}]{suffix}", c['name'])
        self.cnv_cohort_combo.setToolTip(
            "CNV解析 (CNVkit/ClinCNV) の正常コントロールコホート。\n"
            "解析検体と同じbait (capture kit)・プラットフォームのコホートを選択してください。\n"
            "bait不一致のコントロールはread-depth系統誤差で偽陽性/偽陰性の主因になります。\n"
            "選択肢の追加・パス修正: config/cnv_control_cohorts.tsv")
        output_layout.addWidget(self.cnv_cohort_combo, 4, 1)
        cnv_cohort_note = QLabel("bait一致必須")
        cnv_cohort_note.setStyleSheet(
            "QLabel { background-color: #e67e22; color: white; padding: 4px 12px;"
            " border-radius: 10px; font-weight: bold; font-size: 11px; }")
        output_layout.addWidget(cnv_cohort_note, 4, 2)

        # 結果表示設定
        result_display_label = QLabel("結果表示設定:")
        result_display_label.setStyleSheet("font-weight: bold; color: #2c3e50; margin-top: 8px;")
        output_layout.addWidget(result_display_label, 5, 0)
        
        result_display_layout = QVBoxLayout()
        result_display_layout.setSpacing(4)
        
        # AFフィルター前の統計を表示するチェックボックス
        self.show_af_before_stats_cb = QCheckBox("AFフィルター前の統計を表示（HIGH Impact、Slivar等）")
        self.show_af_before_stats_cb.setChecked(False)  # デフォルトは非表示
        self.show_af_before_stats_cb.setToolTip("AFフィルター前の数値と減少率を結果に表示します")
        result_display_layout.addWidget(self.show_af_before_stats_cb)
        
        result_display_widget = QWidget()
        result_display_widget.setLayout(result_display_layout)
        output_layout.addWidget(result_display_widget, 5, 1, 1, 2)

        # 実験的ツール (新規アルゴリズム — Singleton/Trio共通)
        exp_label = QLabel("実験的ツール:")
        exp_label.setStyleSheet("font-weight: bold; color: #8e44ad; margin-top: 4px;")
        output_layout.addWidget(exp_label, 6, 0)
        exp_layout = QVBoxLayout()
        exp_layout.setSpacing(4)
        self.run_denovoseer_cb = QCheckBox("DeNovoSeer — de novo変異の深層学習病原性予測 (EXPERIMENTAL)")
        self.run_denovoseer_cb.setChecked(False)
        self.run_denovoseer_cb.setToolTip(
            "Qiu R, et al. Brief Bioinform 2026 (Gene4Denovoで AUC 0.876, 著者報告)。\n"
            "slivar de novo 変異にensembleスコアを付与。近似モード (特徴量パリティ未検証)\n"
            "のため臨床報告には使用不可 — 候補の優先順位付け参考用。\n"
            "導入: scripts/setup/install_denovoseer.sh")
        exp_layout.addWidget(self.run_denovoseer_cb)
        self.run_simlink_cb = QCheckBox("SIMLINK — 知識グラフ+GNN 病原性予測 (コード未公開のため選択不可)")
        self.run_simlink_cb.setChecked(False)
        self.run_simlink_cb.setEnabled(False)
        self.run_simlink_cb.setToolTip(
            "Bioinformatics 2026。遺伝子-バリアント-特徴量の知識グラフ (800万トリプレット) +\n"
            "GNN。公式コードの公開先が未確認のため未統合 —\n"
            "docs/DENOVO_PATHOGENICITY_TOOLS_2026.md 参照 (公開され次第有効化予定)")
        exp_layout.addWidget(self.run_simlink_cb)
        exp_widget = QWidget()
        exp_widget.setLayout(exp_layout)
        output_layout.addWidget(exp_widget, 6, 1, 1, 2)

        output_group.setLayout(output_layout)
        self.scroll_layout.addWidget(output_group)

        # === パイプライン設定セクション ===
        config_group = QGroupBox("Pipeline Configuration")
        config_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        config_layout = QGridLayout()
        config_layout.setContentsMargins(8, 8, 8, 8)
        config_layout.setVerticalSpacing(6)

        # プリセット選択セクション
        preset_frame = QFrame()
        preset_frame.setStyleSheet("""
            QFrame {
                background-color: #f8f9fa;
                border: 2px solid #3498db;
                border-radius: 8px;
                padding: 5px;
            }
        """)
        preset_inner_layout = QHBoxLayout(preset_frame)

        preset_label = QLabel("🎯 プリセット:")
        preset_label.setStyleSheet("font-weight: bold;")
        preset_inner_layout.addWidget(preset_label)

        self.preset_combo = QComboBox()
        self.preset_combo.addItems([
            "🚀 MINIMAL 高速モード",
            "⚖️ STANDARD 通常モード",
            "🛡️ COMPREHENSIVE 包括モード",
            "🏥 CLINICAL MINIMAL 臨床ミニマム",
            "⚙ CUSTOM カスタムモード"
        ])
        self.preset_combo.setCurrentIndex(2)  # デフォルトはCOMPREHENSIVE
        self.preset_combo.currentIndexChanged.connect(self.on_preset_changed)
        self.preset_combo.setMinimumWidth(200)
        preset_inner_layout.addWidget(self.preset_combo)

        # 詳細設定ボタン（大きく）
        self.advanced_settings_btn = QPushButton("⚙ 詳細設定...")
        self.advanced_settings_btn.setStyleSheet("""
            QPushButton {
                background-color: #9b59b6;
                color: white;
                padding: 12px 20px;
                border-radius: 5px;
                font-weight: bold;
                font-size: 15px;
            }
            QPushButton:hover {
                background-color: #8e44ad;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.advanced_settings_btn.clicked.connect(self.open_advanced_settings)
        preset_inner_layout.addWidget(self.advanced_settings_btn)

        # プリセット説明（横幅を広く、文字を大きく）
        self.preset_desc_label = QLabel("時間と精度のバランス。主要ツールを使用")
        self.preset_desc_label.setStyleSheet("color: #555; font-size: 15px; font-weight: bold;")
        self.preset_desc_label.setMinimumWidth(350)
        self.preset_desc_label.setWordWrap(False)
        preset_inner_layout.addWidget(self.preset_desc_label, stretch=1)

        config_layout.addWidget(preset_frame, 0, 0, 1, 4)

        config_group.setLayout(config_layout)
        self.scroll_layout.addWidget(config_group)

        # === リファレンスゲノム選択 ===
        ref_group = QGroupBox("🧬 Reference Genome (リファレンスゲノム)")
        ref_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        ref_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #1a8535;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
                background-color: #e8f8f5;
            }
            QGroupBox::title { color: #1a8535; }
        """)
        ref_layout = QHBoxLayout()
        ref_layout.setContentsMargins(12, 12, 12, 12)

        ref_label = QLabel("🧪 リファレンス:")
        ref_label.setStyleSheet("font-weight: bold; font-size: 14px;")
        ref_layout.addWidget(ref_label)

        self.reference_combo = QComboBox()
        self.reference_combo.addItems([
            "GRCh38 (hg38) - 国際標準リファレンス",
            "JG3.0.0 - 日本人リファレンスゲノム (T2T)"
        ])
        self.reference_combo.setCurrentIndex(0)  # デフォルトはGRCh38
        self.reference_combo.currentIndexChanged.connect(self.on_reference_changed)
        self.reference_combo.setMinimumWidth(300)
        self.reference_combo.setStyleSheet("""
            QComboBox {
                padding: 8px;
                font-size: 14px;
                border: 2px solid #1a8535;
                border-radius: 5px;
            }
        """)
        ref_layout.addWidget(self.reference_combo)

        # リファレンスの説明
        self.ref_desc_label = QLabel("標準的な国際リファレンス。多くのデータベースと互換性あり")
        self.ref_desc_label.setStyleSheet("color: #555; font-size: 13px; padding-left: 10px;")
        self.ref_desc_label.setWordWrap(True)
        ref_layout.addWidget(self.ref_desc_label, stretch=1)

        ref_group.setLayout(ref_layout)
        self.scroll_layout.addWidget(ref_group)

        # === 現在の設定サマリー ===
        self.settings_summary_group = QGroupBox("📈 Current Settings Summary (現在の設定)")
        self.settings_summary_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        self.settings_summary_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #1abc9c;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #1abc9c; }
        """)
        summary_layout = QGridLayout()
        summary_layout.setContentsMargins(8, 8, 8, 8)
        summary_layout.setVerticalSpacing(4)

        # 各設定のラベル
        # リファレンスゲノム (最上段に配置)
        summary_layout.addWidget(QLabel("<b>🧬 Reference:</b>"), 0, 0)
        self.summary_ref_label = QLabel("GRCh38")
        self.summary_ref_label.setStyleSheet("color: #1a8535; font-weight: bold;")
        summary_layout.addWidget(self.summary_ref_label, 0, 1)

        summary_layout.addWidget(QLabel("<b>Variant Caller:</b>"), 0, 2)
        self.summary_caller_label = QLabel("DeepVariant + GATK")
        self.summary_caller_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_caller_label, 0, 3)

        summary_layout.addWidget(QLabel("<b>VEP Preset:</b>"), 1, 0)
        self.summary_vep_label = QLabel("COMPREHENSIVE")
        self.summary_vep_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_vep_label, 1, 1)

        summary_layout.addWidget(QLabel("<b>VEP Threads:</b>"), 1, 2)
        self.summary_vep_threads_label = QLabel("2")
        self.summary_vep_threads_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_vep_threads_label, 1, 3)

        summary_layout.addWidget(QLabel("<b>AF Column:</b>"), 2, 0)
        self.summary_af_column_label = QLabel("MAX_AF")
        self.summary_af_column_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_af_column_label, 2, 1)

        summary_layout.addWidget(QLabel("<b>AF Filter:</b>"), 2, 2)
        self.summary_af_label = QLabel("1.0%")
        self.summary_af_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_af_label, 2, 3)

        summary_layout.addWidget(QLabel("<b>VEP Buffer:</b>"), 3, 0)
        self.summary_vep_buffer_label = QLabel("50000")
        self.summary_vep_buffer_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_vep_buffer_label, 3, 1)

        summary_layout.addWidget(QLabel("<b>拡張解析:</b>"), 3, 2)
        self.summary_modules_label = QLabel("CNVkit, GATK gCNV, ExpansionHunter, SV")
        self.summary_modules_label.setStyleSheet("color: #2c3e50;")
        self.summary_modules_label.setWordWrap(True)
        summary_layout.addWidget(self.summary_modules_label, 3, 3)

        # Excel出力詳細行を追加
        summary_layout.addWidget(QLabel("<b>Excel Outputs:</b>"), 4, 0)
        self.summary_excel_label = QLabel("11種類")
        self.summary_excel_label.setStyleSheet("color: #2c3e50;")
        summary_layout.addWidget(self.summary_excel_label, 4, 1)

        self.summary_excel_details_label = QLabel("")
        self.summary_excel_details_label.setStyleSheet("color: #595959; font-size: 11px;")
        self.summary_excel_details_label.setWordWrap(True)
        summary_layout.addWidget(self.summary_excel_details_label, 4, 2, 1, 2)

        self.settings_summary_group.setLayout(summary_layout)
        self.scroll_layout.addWidget(self.settings_summary_group)

        # === 既存ファイル設定（Resume/Continue Analysis）===
        self.existing_files_group = QGroupBox("🔄 既存ファイルから解析を続ける (Resume Analysis)")
        self.existing_files_group.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        self.existing_files_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #f39c12;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
                background-color: #fff9e6;
            }
            QGroupBox::title { color: #f39c12; }
        """)
        existing_layout = QVBoxLayout()
        existing_layout.setContentsMargins(12, 12, 12, 12)
        existing_layout.setSpacing(10)

        # 説明文
        info_label = QLabel(
            "📋 <b>既にBAMファイルやVCFファイルがある場合:</b><br>"
            "以下のファイルを指定すると、該当するステップを自動的にスキップして続きから解析を開始します。"
        )
        info_label.setWordWrap(True)
        info_label.setStyleSheet("color: #555; font-size: 13px; padding: 8px; background-color: #fff; border-radius: 5px;")
        existing_layout.addWidget(info_label)

        # ファイル選択グリッド
        file_grid = QGridLayout()
        file_grid.setSpacing(8)

        # BAMファイル
        file_grid.addWidget(QLabel("<b>BAMファイル:</b>"), 0, 0)
        self.existing_bam_edit = QLineEdit()
        self.existing_bam_edit.setPlaceholderText("既存のBAMファイルを選択（Step 2をスキップ）")
        file_grid.addWidget(self.existing_bam_edit, 0, 1)
        self.existing_bam_btn = QPushButton("参照...")
        self.existing_bam_btn.clicked.connect(lambda: self.browse_existing_file(self.existing_bam_edit, "BAM files (*.bam)"))
        file_grid.addWidget(self.existing_bam_btn, 0, 2)

        # VCFファイル（DeepVariant）
        file_grid.addWidget(QLabel("<b>DeepVariant VCF:</b>"), 1, 0)
        self.existing_dv_vcf_edit = QLineEdit()
        self.existing_dv_vcf_edit.setPlaceholderText("既存のDeepVariant VCFを選択（Step 3-DVをスキップ）")
        file_grid.addWidget(self.existing_dv_vcf_edit, 1, 1)
        self.existing_dv_vcf_btn = QPushButton("参照...")
        self.existing_dv_vcf_btn.clicked.connect(lambda: self.browse_existing_file(self.existing_dv_vcf_edit, "VCF files (*.vcf.gz *.vcf)"))
        file_grid.addWidget(self.existing_dv_vcf_btn, 1, 2)

        # VCFファイル（GATK）
        file_grid.addWidget(QLabel("<b>GATK VCF:</b>"), 2, 0)
        self.existing_gatk_vcf_edit = QLineEdit()
        self.existing_gatk_vcf_edit.setPlaceholderText("既存のGATK VCFを選択（Step 3-GATKをスキップ）")
        file_grid.addWidget(self.existing_gatk_vcf_edit, 2, 1)
        self.existing_gatk_vcf_btn = QPushButton("参照...")
        self.existing_gatk_vcf_btn.clicked.connect(lambda: self.browse_existing_file(self.existing_gatk_vcf_edit, "VCF files (*.vcf.gz *.vcf)"))
        file_grid.addWidget(self.existing_gatk_vcf_btn, 2, 2)

        # 出力ディレクトリから自動検出ボタン
        auto_detect_btn = QPushButton("🔍 出力ディレクトリから自動検出")
        auto_detect_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                padding: 8px 15px;
                border-radius: 5px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        auto_detect_btn.clicked.connect(self.auto_detect_existing_files)
        file_grid.addWidget(auto_detect_btn, 3, 0, 1, 3)

        existing_layout.addLayout(file_grid)

        # スキップされるステップの表示
        self.skip_steps_preview = QLabel("")
        self.skip_steps_preview.setStyleSheet("""
            color: #e74c3c;
            font-weight: bold;
            font-size: 13px;
            padding: 8px;
            background-color: #ffe6e6;
            border-radius: 5px;
            border: 1px solid #e74c3c;
        """)
        self.skip_steps_preview.setWordWrap(True)
        existing_layout.addWidget(self.skip_steps_preview)

        # ファイル変更時にプレビューを更新
        self.existing_bam_edit.textChanged.connect(self.update_skip_steps_preview)
        self.existing_dv_vcf_edit.textChanged.connect(self.update_skip_steps_preview)
        self.existing_gatk_vcf_edit.textChanged.connect(self.update_skip_steps_preview)

        self.existing_files_group.setLayout(existing_layout)
        self.scroll_layout.addWidget(self.existing_files_group)

        # 下部の余白を詰めるためのストレッチ
        self.scroll_layout.addStretch()

        self.scroll.setWidget(self.scroll_widget)
        self.upper_layout.addWidget(self.scroll)

        # === 実行コントロール ===
        self.control_frame = QFrame()
        self.control_frame.setFrameStyle(QFrame.StyledPanel)
        self.control_frame.setStyleSheet("QFrame { padding: 8px; }")
        control_layout = QVBoxLayout(self.control_frame)

        # 上段: モード表示とボタン
        top_control = QHBoxLayout()

        # 現在のモード表示
        self.mode_label = QLabel("Mode: Trio")
        self.mode_label.setStyleSheet("font-weight: bold; color: #1a8535; font-size: 13px;")
        top_control.addWidget(self.mode_label)

        # エンジンラベル
        self.engine_label = QLabel("Bash")
        self._update_engine_label()
        top_control.addWidget(self.engine_label)

        top_control.addStretch()

        # ボタン
        self.validate_btn = QPushButton("Validate")
        self.validate_btn.setStyleSheet("""
            QPushButton {
                padding: 8px 20px;
                font-size: 12px;
            }
        """)
        self.validate_btn.clicked.connect(self.validate_inputs)
        top_control.addWidget(self.validate_btn)

        self.run_btn = QPushButton("Run Pipeline")
        self.run_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                padding: 8px 25px;
                border-radius: 5px;
                font-size: 13px;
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
        top_control.addWidget(self.run_btn)

        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setEnabled(False)
        self.stop_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                padding: 8px 20px;
                border-radius: 5px;
                font-size: 12px;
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
        top_control.addWidget(self.stop_btn)

        control_layout.addLayout(top_control)

        # 下段: プログレスバーと予想時間
        progress_layout = QHBoxLayout()

        # 進捗バー（スムーズアニメーション）
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        self.progress_bar.setTextVisible(True)
        self.progress_bar.setFormat("%p% - %v/100 steps")
        self.progress_bar.setStyleSheet("""
            QProgressBar {
                border: 1px solid #bdc3c7;
                border-radius: 5px;
                text-align: center;
                height: 22px;
                font-size: 11px;
            }
            QProgressBar::chunk {
                background: qlineargradient(x1:0, y1:0, x2:1, y2:0,
                    stop:0 #1a8535, stop:1 #2ecc71);
                border-radius: 4px;
            }
        """)
        progress_layout.addWidget(self.progress_bar, stretch=3)

        # 予想時間表示
        self.time_estimate_label = QLabel("予想時間: Trio ~3-4時間 / Singleton ~1.5-2時間")
        self.time_estimate_label.setStyleSheet("color: #666; font-size: 11px; margin-left: 10px;")
        progress_layout.addWidget(self.time_estimate_label)

        control_layout.addLayout(progress_layout)

        self.upper_layout.addWidget(self.control_frame)

        self.splitter.addWidget(self.upper_widget)

        # === 下部パネル: Results / Log / Hardware Settings 横並び ===
        self.bottom_splitter = QSplitter(Qt.Horizontal)

        # Results パネル
        results_group = QGroupBox("📈 Results (結果)")
        results_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #17a2b8;
                border-radius: 8px;
                margin-top: 12px;
                padding-top: 8px;
                background-color: #f8f9fa;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 8px;
                color: #17a2b8;
            }
        """)
        results_layout = QVBoxLayout(results_group)

        self.results_text = QTextEdit()
        self.results_text.setReadOnly(True)
        self.results_text.setFont(QFont("Monospace", 9))
        self.results_text.setStyleSheet("""
            QTextEdit {
                background-color: #f8f9fa;
                color: #212529;
                border: none;
            }
        """)
        self.results_text.setPlaceholderText("解析結果がここに表示されます...")
        results_layout.addWidget(self.results_text)

        # Results 操作ボタン
        results_btn_layout = QHBoxLayout()

        # IGV Launcher ボタン（目立つ場所に配置）
        self.launch_igv_btn = QPushButton("🔬 Launch IGV")
        self.launch_igv_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                padding: 8px 20px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #c0392b;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.launch_igv_btn.clicked.connect(self.launch_igv_launcher)
        results_btn_layout.addWidget(self.launch_igv_btn)

        results_btn_layout.addStretch()

        self.save_summary_btn = QPushButton("💾 Save Summary (TXT)")
        self.save_summary_btn.setStyleSheet("""
            QPushButton {
                background-color: #17a2b8;
                color: white;
                font-weight: bold;
                font-size: 11px;
                padding: 6px 12px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #138496;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.save_summary_btn.clicked.connect(self.save_summary_txt)
        results_btn_layout.addWidget(self.save_summary_btn)

        # HTML Summary in Browser ボタン
        self.open_html_summary_btn = QPushButton("🌐 Open HTML Summary")
        self.open_html_summary_btn.setStyleSheet("""
            QPushButton {
                background-color: #28a745;
                color: white;
                font-weight: bold;
                font-size: 11px;
                padding: 6px 12px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #218838;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.open_html_summary_btn.clicked.connect(self.open_html_summary)
        results_btn_layout.addWidget(self.open_html_summary_btn)

        self.refresh_results_btn = QPushButton("🔃 Refresh")
        self.refresh_results_btn.setStyleSheet("""
            QPushButton {
                background-color: #6c757d;
                color: white;
                font-weight: bold;
                font-size: 11px;
                padding: 6px 12px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #5a6268;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.refresh_results_btn.clicked.connect(self.display_pipeline_results)
        results_btn_layout.addWidget(self.refresh_results_btn)

        results_layout.addLayout(results_btn_layout)

        self.bottom_splitter.addWidget(results_group)

        # Log パネル
        log_group = QGroupBox("📝 Log (ログ)")
        log_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #2c3e50;
                border-radius: 8px;
                margin-top: 12px;
                padding-top: 8px;
                background-color: #2c3e50;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 8px;
                color: #ecf0f1;
            }
        """)
        log_layout = QVBoxLayout(log_group)

        self.log_text = QTextEdit()
        self.log_text.setReadOnly(True)
        self.log_text.setFont(QFont("Consolas", 9))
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

        self.save_log_btn = QPushButton("💾 Save")
        self.save_log_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                font-size: 11px;
                padding: 6px 12px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #157a2d;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.save_log_btn.clicked.connect(self.save_log)
        log_btn_layout.addWidget(self.save_log_btn)

        self.clear_log_btn = QPushButton("🗑 Clear")
        self.clear_log_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                font-size: 11px;
                padding: 6px 12px;
                border-radius: 4px;
            }
            QPushButton:hover {
                background-color: #c0392b;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.clear_log_btn.clicked.connect(self.clear_log)
        log_btn_layout.addWidget(self.clear_log_btn)

        log_layout.addLayout(log_btn_layout)

        self.bottom_splitter.addWidget(log_group)

        # Hardware & Settings パネル
        hw_group = QGroupBox("🖥️ Hardware & Settings")
        hw_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 32px;
                border: 3px solid #3498db;
                border-radius: 10px;
                margin-top: 28px;
                padding-top: 20px;
                background-color: #f8fafc;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 14px;
                padding: 0 14px;
                color: #3498db;
            }
        """)
        hw_layout = QVBoxLayout(hw_group)
        hw_layout.setSpacing(8)
        hw_layout.setContentsMargins(16, 32, 16, 16)

        # ハードウェア情報
        self.hw_cpu_label = QLabel("CPU: Checking...")
        self.hw_ram_label = QLabel("RAM: Checking...")
        self.hw_gpu_label = QLabel("GPU: Checking...")
        self.hw_storage_label = QLabel("Storage: Checking...")
        self.hw_cuda_label = QLabel("CUDA: Checking...")

        for label in [self.hw_cpu_label, self.hw_ram_label, self.hw_gpu_label,
                      self.hw_storage_label, self.hw_cuda_label]:
            label.setStyleSheet("font-size: 22px; padding: 6px; color: #000000; font-weight: 600;")
            hw_layout.addWidget(label)

        # 設定テキスト（高速/通常を縦に配置）
        self.fast_settings_text = QTextEdit()
        self.fast_settings_text.setReadOnly(True)
        self.fast_settings_text.setMaximumHeight(160)
        self.fast_settings_text.setStyleSheet("""
            QTextEdit {
                background-color: #f0f4ff;
                border: 2px solid #3498db;
                border-radius: 6px;
                font-size: 18px;
                color: #000000;
                padding: 8px;
            }
        """)
        hw_layout.addWidget(self.fast_settings_text)

        self.apply_fast_btn = QPushButton("🤖 Auto-Optimize")
        self.apply_fast_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                font-weight: bold;
                font-size: 20px;
                padding: 12px 18px;
                border-radius: 6px;
            }
            QPushButton:hover { background-color: #2980b9; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.apply_fast_btn.clicked.connect(self.apply_fast_settings)
        hw_layout.addWidget(self.apply_fast_btn)

        self.normal_settings_text = QTextEdit()
        self.normal_settings_text.setReadOnly(True)
        self.normal_settings_text.setMaximumHeight(130)
        self.normal_settings_text.setStyleSheet("""
            QTextEdit {
                background-color: #fdf2f2;
                border: 2px solid #e74c3c;
                border-radius: 6px;
                font-size: 18px;
                color: #000000;
                padding: 8px;
            }
        """)
        hw_layout.addWidget(self.normal_settings_text)

        self.apply_normal_btn = QPushButton("⚡ Fast")
        self.apply_normal_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                font-size: 20px;
                padding: 12px 18px;
                border-radius: 6px;
            }
            QPushButton:hover { background-color: #c0392b; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.apply_normal_btn.clicked.connect(self.apply_normal_settings)
        hw_layout.addWidget(self.apply_normal_btn)

        self.rescan_hw_btn = QPushButton("🔃 Scan")
        self.rescan_hw_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                font-weight: bold;
                font-size: 20px;
                padding: 12px 18px;
                border-radius: 6px;
            }
            QPushButton:hover { background-color: #2980b9; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.rescan_hw_btn.clicked.connect(self.scan_hardware)
        hw_layout.addWidget(self.rescan_hw_btn)

        hw_layout.addStretch()

        self.bottom_splitter.addWidget(hw_group)

        # 初回ハードウェアスキャン
        self.scan_hardware()
        # デフォルト設定でFast設定を自動適用
        QApplication.processEvents()  # UI更新を確実にする
        self.apply_fast_settings()

        self.splitter.addWidget(self.bottom_splitter)

        # スプリッターの初期サイズ設定（上部60%, 下部40%でバランス）
        self.splitter.setSizes([550, 350])

        # 下部スプリッターのサイズ（Results:Log:Settings - Settingsに多めに）
        self.bottom_splitter.setSizes([260, 260, 380])

        # スプリッターのハンドル（リサイズ用の線）を太く・目立つようにスタイリング
        splitter_handle_style = """
            QSplitter::handle {
                background-color: #3498db;
            }
            QSplitter::handle:vertical {
                height: 6px;
                border-top: 2px solid #2980b9;
                border-bottom: 2px solid #2980b9;
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #5dade2, stop:0.5 #3498db, stop:1 #5dade2);
            }
            QSplitter::handle:horizontal {
                width: 6px;
                border-left: 2px solid #2980b9;
                border-right: 2px solid #2980b9;
                background: qlineargradient(x1:0, y1:0, x2:1, y2:0,
                    stop:0 #5dade2, stop:0.5 #3498db, stop:1 #5dade2);
            }
            QSplitter::handle:hover {
                background-color: #e74c3c;
            }
            QSplitter::handle:vertical:hover {
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #f1948a, stop:0.5 #e74c3c, stop:1 #f1948a);
            }
            QSplitter::handle:horizontal:hover {
                background: qlineargradient(x1:0, y1:0, x2:1, y2:0,
                    stop:0 #f1948a, stop:0.5 #e74c3c, stop:1 #f1948a);
            }
        """
        self.splitter.setStyleSheet(splitter_handle_style)
        self.splitter.setHandleWidth(6)
        self.bottom_splitter.setStyleSheet(splitter_handle_style)
        self.bottom_splitter.setHandleWidth(6)

        main_layout.addWidget(self.splitter)

        # ステータスバー
        self.statusBar().showMessage("Ready - Select analysis mode and configure samples")

        # タブ変更シグナルを接続（setup_uiの最後で確実に接続）
        self.mode_tab_widget.currentChanged.connect(self.on_mode_tab_changed)
        # 初期状態を設定
        self.on_mode_tab_changed(0)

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

        # 表示メニュー
        view_menu = menubar.addMenu("View")

        flow_action = QAction("Pipeline Flow...", self)
        flow_action.triggered.connect(self.show_pipeline_flow)
        view_menu.addAction(flow_action)

        settings_action = QAction("Advanced Settings...", self)
        settings_action.triggered.connect(self.open_advanced_settings)
        view_menu.addAction(settings_action)

        view_menu.addSeparator()

        # IGV Launcher
        igv_action = QAction("🔬 Launch IGV...", self)
        igv_action.setShortcut("Ctrl+I")
        igv_action.triggered.connect(self.launch_igv_launcher)
        view_menu.addAction(igv_action)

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
            QRadioButton {
                padding: 5px;
            }
            QRadioButton::indicator {
                width: 16px;
                height: 16px;
            }
        """)

    def launch_sv_analysis(self):
        """SV Analysis GUIを起動"""
        try:
            from sv_analysis_gui import SVAnalysisGUI
            self.sv_window = SVAnalysisGUI()
            self.sv_window.show()
            self.log("🧪 SV Analysis GUI を起動しました")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"SV Analysis GUIの起動に失敗:\n{str(e)}")
            self.log(f"✖ SV Analysis GUI 起動エラー: {str(e)}")

    def launch_cnv_analysis(self):
        """CNV Analysis GUIを起動"""
        try:
            from cnv_analysis_gui import CNVAnalysisGUI
            self.cnv_window = CNVAnalysisGUI()
            self.cnv_window.show()
            self.log("📈 CNV Analysis GUI を起動しました")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"CNV Analysis GUIの起動に失敗:\n{str(e)}")
            self.log(f"✖ CNV Analysis GUI 起動エラー: {str(e)}")

    def launch_repeat_analysis(self):
        """Repeat/ME Analysis GUIを起動"""
        try:
            from repeat_me_gui import RepeatMEGUI
            self.repeat_window = RepeatMEGUI()
            self.repeat_window.show()
            self.log("🔄 Repeat/ME Analysis GUI を起動しました")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Repeat/ME Analysis GUIの起動に失敗:\n{str(e)}")
            self.log(f"✖ Repeat/ME Analysis GUI 起動エラー: {str(e)}")

    def show_pipeline_info(self):
        """パイプライン情報ダイアログを表示"""
        dialog = QDialog(self)
        dialog.setWindowTitle("Pipeline Information - パイプライン構成詳細")
        dialog.setMinimumSize(1000, 700)

        layout = QVBoxLayout(dialog)

        # タイトル
        title = QLabel("🔬 Pipeline Configuration Details")
        title.setFont(QFont("Arial", 28, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #2c3e50; padding: 15px;")
        layout.addWidget(title)

        # スクロールエリア
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        content = QWidget()
        content_layout = QGridLayout(content)
        content_layout.setSpacing(18)

        row = 0

        # ラベルスタイル
        label_style = "font-size: 20px; font-weight: bold; color: #2c3e50;"
        value_style_blue = "color: #2980b9; font-size: 20px;"
        value_style_green = "color: #1a8535; font-size: 20px;"
        value_style_purple = "color: #8e44ad; font-size: 20px;"
        value_style_orange = "color: #e67e22; font-size: 20px;"
        value_style_gray = "color: #95a5a6; font-size: 20px;"

        # 参照ゲノム
        ref_lbl = QLabel("<b>🧪 Reference Genome:</b>")
        ref_lbl.setStyleSheet(label_style)
        content_layout.addWidget(ref_lbl, row, 0)
        ref_val = QLabel("GRCh38 (hg38) - Homo_sapiens_assembly38.fasta")
        ref_val.setStyleSheet(value_style_blue)
        content_layout.addWidget(ref_val, row, 1)
        row += 1

        # バリアントコーラー
        caller_lbl = QLabel("<b>🎯 Variant Callers:</b>")
        caller_lbl.setStyleSheet(label_style)
        content_layout.addWidget(caller_lbl, row, 0)
        caller_val = QLabel("DeepVariant v1.6 (GPU) + GATK HaplotypeCaller 4.5")
        caller_val.setStyleSheet(value_style_blue)
        content_layout.addWidget(caller_val, row, 1)
        row += 1

        # アライメント
        align_lbl = QLabel("<b>🔗 Alignment:</b>")
        align_lbl.setStyleSheet(label_style)
        content_layout.addWidget(align_lbl, row, 0)
        align_val = QLabel("NVIDIA Parabricks fq2bam (GPU-accelerated BWA-MEM)")
        align_val.setStyleSheet(value_style_blue)
        content_layout.addWidget(align_val, row, 1)
        row += 1

        # VEPアノテーション
        vep_lbl = QLabel("<b>📝 VEP Annotation:</b>")
        vep_lbl.setStyleSheet(label_style)
        content_layout.addWidget(vep_lbl, row, 0)
        vep_val = QLabel("VEP 115 + dbNSFP 5.3.1a + SpliceAI 1.3 + HGMD Pro")
        vep_val.setStyleSheet(value_style_blue)
        content_layout.addWidget(vep_val, row, 1)
        row += 1

        # アノテーションデータベース
        db_lbl = QLabel("<b>📚 Annotation DBs:</b>")
        db_lbl.setStyleSheet(label_style)
        content_layout.addWidget(db_lbl, row, 0)
        db_val = QLabel(
            "dbNSFP 5.3.1a, gnomAD 4.1, ClinVar (2024-12),\n"
            "HGMD Pro (2024.4), OMIM, RegeneronME,\n"
            "popEVE, AlphaMissense, REVEL, CADD, SpliceAI"
        )
        db_val.setStyleSheet(value_style_green)
        content_layout.addWidget(db_val, row, 1)
        row += 1

        # 追加解析
        extra_lbl = QLabel("<b>➕ Additional Analysis:</b>")
        extra_lbl.setStyleSheet(label_style)
        content_layout.addWidget(extra_lbl, row, 0)
        extra_val = QLabel("CNVkit (CNV), Exomiser (HPO優先順位付け), G2P (遺伝子-表現型)")
        extra_val.setStyleSheet(value_style_purple)
        content_layout.addWidget(extra_val, row, 1)
        row += 1

        # 拡張解析モジュール
        adv_lbl = QLabel("<b>🔬 Advanced Modules:</b>")
        adv_lbl.setStyleSheet(label_style)
        content_layout.addWidget(adv_lbl, row, 0)
        adv_val = QLabel(
            "GATK gCNV (高精度CNV), ExpansionHunter v5 (リピート伸長),\n"
            "Mosaic Detection (体細胞モザイク), mtDNA Analysis (ミトコンドリア)"
        )
        adv_val.setStyleSheet(value_style_purple)
        content_layout.addWidget(adv_val, row, 1)
        row += 1

        # Trioモード機能
        trio_lbl = QLabel("<b>Trio Analysis:</b>")
        trio_lbl.setStyleSheet(label_style)
        content_layout.addWidget(trio_lbl, row, 0)
        trio_val = QLabel("Slivar (de novo, AR, XL, compound het検出), GLnexus (joint genotyping)")
        trio_val.setStyleSheet(value_style_orange)
        content_layout.addWidget(trio_val, row, 1)
        row += 1

        # 実装予定
        planned_lbl = QLabel("<b>🔮 Planned Features:</b>")
        planned_lbl.setStyleSheet(label_style.replace("#2c3e50", "#95a5a6"))
        content_layout.addWidget(planned_lbl, row, 0)
        planned_val = QLabel("Manta (SV), WhatsHap (Phasing), DeepMosaic (AI mosaic), EHdn (Novel repeats)")
        planned_val.setStyleSheet(value_style_gray)
        content_layout.addWidget(planned_val, row, 1)

        content_layout.setRowStretch(row + 1, 1)
        scroll.setWidget(content)
        layout.addWidget(scroll)

        # 閉じるボタン
        close_btn = QPushButton("閉じる")
        close_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                font-size: 18px;
                font-weight: bold;
                padding: 12px 40px;
                border-radius: 8px;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        close_btn.clicked.connect(dialog.reject)
        layout.addWidget(close_btn, alignment=Qt.AlignCenter)

        dialog.exec_()

    def update_progress_smooth(self, value):
        """プログレスバーをスムーズにアニメーション更新（多重起動を抑止してフリッカ防止）"""
        # 既存アニメーションが走っていれば停止（描画ストーム回避）
        prev = getattr(self, "_progress_animation", None)
        if prev is not None and prev.state() == QPropertyAnimation.Running:
            prev.stop()
        # 変化が小さい場合は即時セットで済ませる
        if abs(value - self.progress_bar.value()) < 2:
            self.progress_bar.setValue(value)
            return
        animation = QPropertyAnimation(self.progress_bar, b"value")
        animation.setDuration(300)  # 300msでアニメーション
        animation.setStartValue(self.progress_bar.value())
        animation.setEndValue(value)
        animation.setEasingCurve(QEasingCurve.OutCubic)
        animation.start()
        self._progress_animation = animation

    def on_mode_changed(self, button):
        """モード切り替え時の処理（レガシー：radio button用）"""
        if button == self.trio_radio:
            self.on_mode_tab_changed(0)
        else:
            self.on_mode_tab_changed(1)

    def on_mode_tab_changed(self, index):
        """タブベースのモード切り替え処理"""
        if index == 0:  # Trio
            self.current_mode = "trio"
            self.input_stack.setCurrentIndex(0)
            self.input_stack.setFixedHeight(self.trio_panel.sizeHint().height())
            self.mode_label.setText("Mode: Trio")
            self.mode_label.setStyleSheet("font-weight: bold; color: #1a8535; font-size: 14px;")
            self.ped_label.setEnabled(True)
            self.ped_file_edit.setEnabled(True)
            self.ped_btn.setEnabled(True)
            self.ped_create_btn.setEnabled(True)
            self.ped_suggest_group.setVisible(True)
            self.update_ped_candidates()
            self.time_estimate_label.setText("予想時間: ~3-4時間 (WES 30x)")
            self.statusBar().showMessage("[Trio] Proband, Father, Mother を設定してください")
            self.log("モード変更: Trio Analysis")
        else:  # Singleton
            self.current_mode = "singleton"
            self.input_stack.setCurrentIndex(1)
            self.input_stack.setFixedHeight(self.singleton_panel.sizeHint().height())
            self.mode_label.setText("Mode: Singleton")
            self.mode_label.setStyleSheet("font-weight: bold; color: #e67e22; font-size: 14px;")
            self.ped_label.setEnabled(False)
            self.ped_file_edit.setEnabled(False)
            self.ped_btn.setEnabled(False)
            self.ped_suggest_group.setVisible(False)
            self.ped_create_btn.setEnabled(False)
            self.time_estimate_label.setText("予想時間: ~1.5-2時間 (WES 30x)")
            self.statusBar().showMessage("[Singleton] 単一サンプルを設定してください")
            self.log("モード変更: Singleton Analysis")

    def browse_output_dir(self):
        """出力ディレクトリを選択"""
        start_dir = os.path.expanduser("~/NGS")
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
        start_dir = os.path.expanduser("~/NGS")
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

    def browse_bed_file(self):
        """BEDファイルを選択"""
        start_dir = os.path.expanduser("~/NGS")
        if self.bed_file_edit.text():
            start_dir = os.path.dirname(self.bed_file_edit.text())
        dialog = QFileDialog(self, "Select Target BED File", start_dir)
        dialog.setNameFilter("BED files (*.bed *.bed.gz);;All files (*)")
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                self.bed_file_edit.setText(files[0])

    def update_analysis_mode_label(self, text):
        """BEDファイル選択状態に応じてWES/WGSラベルを更新"""
        if text.strip():
            # BEDファイルあり = WES (Exome)
            self.analysis_mode_label.setText("WES")
            self.analysis_mode_label.setStyleSheet("""
                QLabel {
                    background-color: #9b59b6;
                    color: white;
                    padding: 4px 12px;
                    border-radius: 10px;
                    font-weight: bold;
                    font-size: 11px;
                }
            """)
            # 予想時間を更新
            if self.current_mode == "trio":
                self.time_estimate_label.setText("予想時間: ~3-4時間 (WES 30x)")
            else:
                self.time_estimate_label.setText("予想時間: ~1.5-2時間 (WES 30x)")
        else:
            # BEDファイルなし = WGS
            self.analysis_mode_label.setText("WGS")
            self.analysis_mode_label.setStyleSheet("""
                QLabel {
                    background-color: #3498db;
                    color: white;
                    padding: 4px 12px;
                    border-radius: 10px;
                    font-weight: bold;
                    font-size: 11px;
                }
            """)
            # 予想時間を更新（WGSは長い）
            if self.current_mode == "trio":
                self.time_estimate_label.setText("予想時間: ~12-18時間 (WGS 30x)")
            else:
                self.time_estimate_label.setText("予想時間: ~6-8時間 (WGS 30x)")

    def update_ped_candidates(self):
        """PED Individual ID候補を更新"""
        if self.current_mode != "trio":
            return

        trio_data = self.trio_panel.get_data()

        # Proband
        proband_id = trio_data['proband']['id']
        if proband_id:
            self.ped_proband_label.setText(proband_id)
        else:
            self.ped_proband_label.setText("-")

        # Father
        father_id = trio_data['father']['id']
        if father_id:
            self.ped_father_label.setText(father_id)
        elif proband_id:
            self.ped_father_label.setText(f"{proband_id}_fa (推測)")
        else:
            self.ped_father_label.setText("-")

        # Mother
        mother_id = trio_data['mother']['id']
        if mother_id:
            self.ped_mother_label.setText(mother_id)
        elif proband_id:
            self.ped_mother_label.setText(f"{proband_id}_mo (推測)")
        else:
            self.ped_mother_label.setText("-")

    def open_ped_creator(self):
        """PED Creator GUIを開く"""
        # PED Creatorダイアログを作成
        dialog = PedCreatorGUI()
        dialog.setWindowTitle("PED File Creator - トリオ解析用")

        # 現在のTrioサンプル情報を自動設定
        if self.current_mode == "trio":
            trio_data = self.trio_panel.get_data()

            # Proband - FASTQから推奨IDを設定
            proband_id = trio_data['proband']['id']
            proband_r1 = trio_data['proband']['r1']
            if proband_id:
                dialog.proband_widget.id_edit.setText(proband_id)
                # FASTQファイルがある場合は推奨として表示
                if proband_r1:
                    dialog.proband_widget.set_suggested_id(proband_id, "FASTQ")
                # Family IDもProbandから抽出
                family_id = proband_id.split('_')[0]
                dialog.family_id_edit.setText(family_id)

            # Father - FASTQから推奨IDを設定
            father_id = trio_data['father']['id']
            father_r1 = trio_data['father']['r1']
            if father_id:
                dialog.father_widget.id_edit.setText(father_id)
                if father_r1:
                    dialog.father_widget.set_suggested_id(father_id, "FASTQ")
            elif proband_id:
                # Probandから推測
                suggested_father = f"{proband_id}_fa"
                dialog.father_widget.set_suggested_id(suggested_father, "推測")

            # Mother - FASTQから推奨IDを設定
            mother_id = trio_data['mother']['id']
            mother_r1 = trio_data['mother']['r1']
            if mother_id:
                dialog.mother_widget.id_edit.setText(mother_id)
                if mother_r1:
                    dialog.mother_widget.set_suggested_id(mother_id, "FASTQ")
            elif proband_id:
                # Probandから推測
                suggested_mother = f"{proband_id}_mo"
                dialog.mother_widget.set_suggested_id(suggested_mother, "推測")

            # Probandの罹患状態をデフォルトで「罹患」に
            dialog.proband_widget.affected_combo.setCurrentIndex(2)

            dialog.update_preview()

        # ダイアログを表示（モーダル）
        result = dialog.exec_()

        # 保存されたPEDファイルのパスを取得（カスタム属性として設定）
        if hasattr(dialog, 'saved_ped_path') and dialog.saved_ped_path:
            self.ped_file_edit.setText(dialog.saved_ped_path)
            self.log(f"PEDファイルを設定: {dialog.saved_ped_path}")

    def validate_inputs(self):
        """入力を検証（事前チェック強化版）"""
        errors = []
        warnings = []

        # モードに応じたサンプル入力チェック
        if self.current_mode == "trio":
            if not self.trio_panel.is_valid():
                errors.append("Trio sample information is incomplete (check Proband, Father, Mother)")
        else:
            if not self.singleton_panel.is_valid():
                errors.append("Sample information is incomplete")

        # 出力ディレクトリチェック
        output_dir = self.output_dir_edit.text().strip()
        if not output_dir:
            errors.append("Output directory is not specified")
        else:
            # ディスク容量チェック（最低50GB推奨）
            try:
                parent_dir = os.path.dirname(output_dir) or output_dir
                if os.path.exists(parent_dir):
                    stat = os.statvfs(parent_dir)
                    free_gb = (stat.f_bavail * stat.f_frsize) / (1024**3)
                    if free_gb < 50:
                        warnings.append(f"Low disk space: {free_gb:.1f}GB available (50GB+ recommended)")
            except Exception:
                pass

        # ファイル存在検証（FASTQ or VCF）
        is_vcf_mode = self._is_vcf_mode()
        if is_vcf_mode:
            # VCFモード: VCFファイル存在チェック
            if self.current_mode == "trio":
                data = self.trio_panel.get_data()
                for role, sample_data in data.items():
                    vcf = sample_data.get('vcf', '')
                    if vcf and not os.path.exists(vcf):
                        errors.append(f"{role.capitalize()} VCF file not found: {vcf}")
                    bam = sample_data.get('bam', '')
                    if bam and not os.path.exists(bam):
                        warnings.append(f"{role.capitalize()} BAM file not found (SV/CNV skipped): {bam}")
            else:
                data = self.singleton_panel.get_data()
                sample_data = data['sample']
                vcf = sample_data.get('vcf', '')
                if vcf and not os.path.exists(vcf):
                    errors.append(f"Sample VCF file not found: {vcf}")
                bam = sample_data.get('bam', '')
                if bam and not os.path.exists(bam):
                    warnings.append(f"Sample BAM file not found (SV/CNV skipped): {bam}")
        else:
            # FASTQモード: ペア検証
            if self.current_mode == "trio":
                data = self.trio_panel.get_data()
                for role, sample_data in data.items():
                    r1, r2 = sample_data['r1'], sample_data['r2']
                    if r1 and r2:
                        valid, msg = validate_fastq_pair(r1, r2)
                        if not valid:
                            errors.append(f"{role.capitalize()}: {msg}")
                    elif r1 and not os.path.exists(r1):
                        errors.append(f"{role.capitalize()} R1 file not found: {r1}")
                    elif r2 and not os.path.exists(r2):
                        errors.append(f"{role.capitalize()} R2 file not found: {r2}")
            else:
                data = self.singleton_panel.get_data()
                sample_data = data['sample']
                r1, r2 = sample_data['r1'], sample_data['r2']
                if r1 and r2:
                    valid, msg = validate_fastq_pair(r1, r2)
                    if not valid:
                        errors.append(f"Sample: {msg}")
                elif r1 and not os.path.exists(r1):
                    errors.append(f"Sample R1 file not found: {r1}")
                elif r2 and not os.path.exists(r2):
                    errors.append(f"Sample R2 file not found: {r2}")

        # エンジンに応じたチェック
        engine = self.advanced_settings.get("execution_engine", "bash")
        if engine == "nextflow":
            # Nextflow モード: main.nf と nextflow バイナリ存在確認
            main_nf = self.advanced_settings.get("nf_main_nf", "/home/user/NGS/nextflow/main.nf")
            if not os.path.exists(main_nf):
                errors.append(f"Nextflow main.nf not found: {main_nf}")
            nf_binary = self.advanced_settings.get("nf_binary", "") or find_nextflow_binary()
            if not nf_binary:
                errors.append("Nextflow binary not found. Set path in Settings > Nextflow tab.")
        else:
            # Bash モード: スクリプト存在確認
            script_path = TRIO_SCRIPT if self.current_mode == "trio" else SINGLETON_SCRIPT
            if not os.path.exists(script_path):
                errors.append(f"Pipeline script not found: {script_path}")

        # リファレンスゲノム存在チェック
        config = get_config()
        if config.paths.ref_genome and not os.path.exists(config.paths.ref_genome):
            errors.append(f"Reference genome not found: {config.paths.ref_genome}")

        # BEDファイル存在チェック（指定時）
        bed_file = self.bed_file_edit.text().strip()
        if bed_file and not os.path.exists(bed_file):
            errors.append(f"BED file not found: {bed_file}")

        # PEDファイル存在チェック（Trioモード時、指定時）
        if self.current_mode == "trio":
            ped_file = self.ped_file_edit.text().strip()
            if ped_file and not os.path.exists(ped_file):
                errors.append(f"PED file not found: {ped_file}")

        # 結果表示
        if errors:
            error_msg = "Validation Errors:\n" + "\n".join(f"• {e}" for e in errors)
            if warnings:
                error_msg += "\n\nWarnings:\n" + "\n".join(f"• {w}" for w in warnings)
            QMessageBox.warning(self, "Validation Error", error_msg)
            return False
        elif warnings:
            warning_msg = "Warnings (pipeline will continue):\n" + "\n".join(f"• {w}" for w in warnings)
            reply = QMessageBox.question(
                self, "Validation Warning",
                warning_msg + "\n\nDo you want to continue?",
                QMessageBox.Yes | QMessageBox.No
            )
            return reply == QMessageBox.Yes
        else:
            self.log("All inputs validated successfully")
            return True

    def generate_config(self):
        """設定ファイルを生成"""
        output_dir = self.output_dir_edit.text().strip()

        # 設定ファイルのパス
        config_dir = os.path.join(output_dir, "config")
        os.makedirs(config_dir, exist_ok=True)

        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        config_file = os.path.join(config_dir, f"{self.current_mode}_config_{timestamp}.txt")

        with open(config_file, 'w') as f:
            f.write(f"# {self.current_mode.capitalize()} Pipeline v5 Configuration\n")
            f.write(f"# Generated: {datetime.now().isoformat()}\n\n")

            if self.current_mode == "trio":
                data = self.trio_panel.get_data()
                proband = data['proband']
                father = data['father']
                mother = data['mother']
                f.write(f"PROBAND_ID\t{proband['id']}\t{proband['r1']}\t{proband['r2']}\n")
                f.write(f"FATHER_ID\t{father['id']}\t{father['r1']}\t{father['r2']}\n")
                f.write(f"MOTHER_ID\t{mother['id']}\t{mother['r1']}\t{mother['r2']}\n")

                ped_file = self.ped_file_edit.text().strip()
                if ped_file:
                    f.write(f"PED_FILE\t{ped_file}\n")
            else:
                data = self.singleton_panel.get_data()
                sample = data['sample']
                f.write(f"SAMPLE_ID\t{sample['id']}\t{sample['r1']}\t{sample['r2']}\n")

            f.write(f"OUTPUT_DIR\t{output_dir}\n")

            # BEDファイル（WES/WGS切り替え）
            bed_file = self.bed_file_edit.text().strip()
            if bed_file:
                f.write(f"BED_FILE\t{bed_file}\n")
                f.write(f"ANALYSIS_MODE\tWES\n")
            else:
                f.write(f"ANALYSIS_MODE\tWGS\n")

            hpo_terms = self.hpo_edit.text().strip()
            if hpo_terms:
                f.write(f"HPO_TERMS\t{hpo_terms}\n")

            # CNVコントロールコホート (provenance)
            _cohort = self.cnv_cohort_combo.currentData() if hasattr(self, 'cnv_cohort_combo') else ''
            if _cohort:
                f.write(f"CNV_CONTROL_COHORT\t{_cohort}\n")

        self.log(f"Config file generated: {config_file}")

        # 環境変数ファイルを生成（パイプラインが読み込む）
        env_file = os.path.join(config_dir, "pipeline_env.sh")
        self.generate_env_file(env_file)

        return config_file

    def generate_env_file(self, env_file_path):
        """パイプライン用の環境変数ファイルを生成"""
        env_vars = self.generate_env_vars()

        with open(env_file_path, 'w') as f:
            f.write("#!/bin/bash\n")
            f.write(f"# NGS Pipeline Environment - Generated by GUI\n")
            f.write(f"# Generated: {datetime.now().isoformat()}\n")
            f.write(f"# Preset: {self.current_preset}\n\n")

            for key, value in sorted(env_vars.items()):
                f.write(f'export {key}={shlex.quote(str(value))}\n')

            f.write('\necho "Pipeline environment loaded from GUI settings"\n')

        os.chmod(env_file_path, 0o755)
        self.log(f"Environment file generated: {env_file_path}")

    def generate_modified_script(self):
        """カスタム設定を反映したスクリプトを生成"""
        output_dir = self.output_dir_edit.text().strip()
        script_dir = os.path.join(output_dir, "scripts")
        os.makedirs(script_dir, exist_ok=True)

        # 元のスクリプトを選択
        if self.current_mode == "trio":
            original_script = TRIO_SCRIPT
        else:
            original_script = SINGLETON_SCRIPT

        with open(original_script, 'r') as f:
            script_content = f.read()

        def _safe_replace(content, old, new, context=""):
            """Replace with warning if pattern not found"""
            if old not in content:
                self.log(f"WARNING: Template pattern not found: {old[:60]}... ({context})")
                return content
            return content.replace(old, new)

        s = self.advanced_settings

        # カスタム設定を適用（プリセット設定を使用）
        if not s.get("run_deepvariant", True):
            script_content = _safe_replace(script_content, 'RUN_DEEPVARIANT=true', 'RUN_DEEPVARIANT=false', 'RUN_DEEPVARIANT')
        if not s.get("run_gatk", True):
            script_content = _safe_replace(script_content, 'RUN_GATK=true', 'RUN_GATK=false', 'RUN_GATK')

        # VEP設定 (正規表現で全パターンを一括置換)
        import re
        script_content = re.sub(
            r'VEP_FORK=\d+',
            f'VEP_FORK={s.get("vep_fork", 20)}',
            script_content
        )

        # NOTE: VEP_RAMDISK, VEP_ANNOTATION_PRESET等はlib/pipeline_config.shに定義済み
        # → 環境変数(generate_env_vars)で渡すため、テンプレート置換は不要

        # リファレンスゲノム設定
        ref_genome = self.get_selected_reference()
        if ref_genome == "JG3.0.0":
            # JG3.0.0を使用
            script_content = _safe_replace(script_content,
                'REF="${REF_BASE}/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"',
                'REF="${REF_BASE}/JG/JG3.0.0.fa"',
                'REF JG3.0.0')
            # VEPアセンブリも変更 (JG3はGRCh38ベースなので同じアセンブリ名を使用)
            # 注: JG3.0.0はGRCh38座標系を使用しているため、VEPはGRCh38として処理
            self.log("リファレンス: JG3.0.0 (日本人T2Tリファレンス)")
        else:
            self.log("リファレンス: GRCh38 (国際標準)")

        # BEDファイル/WES・WGSモード設定
        bed_file = self.bed_file_edit.text().strip()
        if bed_file:
            # WESモード: BEDファイルを設定
            script_content = _safe_replace(script_content,
                'TARGET_BED=""',
                f'TARGET_BED={shlex.quote(bed_file)}',
                'TARGET_BED')
            script_content = _safe_replace(script_content,
                'ANALYSIS_TYPE="WGS"',
                'ANALYSIS_TYPE="WES"',
                'ANALYSIS_TYPE WGS->WES')
            # WESモードではCNVkitのターゲットも設定
            script_content = _safe_replace(script_content,
                'CNVKIT_TARGET=""',
                f'CNVKIT_TARGET={shlex.quote(bed_file)}',
                'CNVKIT_TARGET')
        else:
            # WGSモード: デフォルトがWGSなので、WESに変更されていた場合のみ戻す
            # TARGET_BED="" はデフォルトのため置換不要
            if 'ANALYSIS_TYPE="WES"' in script_content:
                script_content = _safe_replace(script_content,
                    'ANALYSIS_TYPE="WES"',
                    'ANALYSIS_TYPE="WGS"',
                    'ANALYSIS_TYPE WES->WGS')

        # NOTE: NUM_GPUS, CNVKIT_THREADS, FASTP_THREADS, MIN_DP, GQ_*, AF_*, AB_*
        # はlib/pipeline_config.shに定義済み → 環境変数で渡す

        # スキップステップ（QCとプリセットから生成）
        skip_steps = []
        if s.get("skip_fastqc", False):
            skip_steps.extend(["1a", "1d"])
        if s.get("skip_multiqc", False):
            skip_steps.append("1e")
        # 詳細設定で指定したスキップ
        user_skip = s.get("skip_steps", "")
        if user_skip:
            skip_steps.extend(user_skip.split(","))

        # 既存ファイルから自動的にスキップステップを追加
        if hasattr(self, 'existing_bam_edit') and self.existing_bam_edit.text().strip():
            skip_steps.append("2")  # BAMがある場合はStep 2をスキップ
        if hasattr(self, 'existing_dv_vcf_edit') and self.existing_dv_vcf_edit.text().strip():
            skip_steps.append("3dv")  # DeepVariant VCFがある場合はStep 3-DVをスキップ
        if hasattr(self, 'existing_gatk_vcf_edit') and self.existing_gatk_vcf_edit.text().strip():
            skip_steps.append("3gatk")  # GATK VCFがある場合はStep 3-GATKをスキップ

        if skip_steps:
            script_content = _safe_replace(script_content,
                'SKIP_STEPS=""',
                f'SKIP_STEPS="{",".join(set(skip_steps))}"',
                'SKIP_STEPS')

        # NOTE: RUN_*, AnnotSV, フィルタ, Excel設定はすべてlib/pipeline_config.shに定義済み
        # → 環境変数(generate_env_vars)で渡すため、テンプレート置換は不要

        # NOTE: CLINICAL_MINIMAL, EXOMISER設定もlib/pipeline_config.shに定義済み
        # → 環境変数(generate_env_vars)で渡す

        # 修正スクリプトを保存
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        preset_name = self.current_preset
        modified_script = os.path.join(script_dir, f"run_{self.current_mode}_{preset_name}_{timestamp}.sh")

        with open(modified_script, 'w') as f:
            f.write(script_content)

        os.chmod(modified_script, 0o755)

        # lib/ディレクトリをコピー（pipeline_common.sh, pipeline_config.sh等）
        import shutil
        lib_src = os.path.join(os.path.dirname(original_script), "lib")
        lib_dst = os.path.join(script_dir, "lib")
        if os.path.isdir(lib_src):
            if os.path.exists(lib_dst):
                shutil.rmtree(lib_dst)
            shutil.copytree(lib_src, lib_dst)

        self.log(f"Modified script generated: {modified_script}")
        self.log(f"Preset: {PRESETS[self.current_preset]['name']}")
        self.log(f"CNVkit={s.get('run_cnvkit')}, Exomiser={s.get('run_exomiser')}")

        return modified_script

    def _load_cnv_cohorts(self):
        """config/cnv_control_cohorts.tsv からコホート選択肢を読む。"""
        cohorts = []
        tsv = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           '..', '..', 'config', 'cnv_control_cohorts.tsv')
        try:
            with open(tsv) as fh:
                for line in fh:
                    if line.startswith('#') or not line.strip():
                        continue
                    c = line.rstrip('\n').split('\t')
                    if len(c) >= 6:
                        cohorts.append({
                            'name': c[0], 'type': c[1], 'glob': c[2],
                            'cov': c[3], 'bed': c[4], 'label': c[5],
                            'ready': c[2] not in ('', '-'),
                        })
        except OSError:
            pass
        return cohorts

    def generate_env_vars(self):
        """パイプラインに渡す環境変数を生成"""
        s = self.advanced_settings
        env_vars = {}

        # 基本設定
        env_vars['OUTPUT_DIR'] = self.output_dir_edit.text().strip()

        # CNVコントロールコホート (bait別) — pipeline_config.sh が
        # config/cnv_control_cohorts.tsv を引いて CTR_BAM_*/CLINCNV_NORMAL_DIR/
        # TARGET_BED を解決する
        _cohort = self.cnv_cohort_combo.currentData() if hasattr(self, 'cnv_cohort_combo') else ''
        if _cohort:
            env_vars['CNV_CONTROL_COHORT'] = _cohort

        # 実験的ツール
        if hasattr(self, 'run_denovoseer_cb'):
            env_vars['RUN_DENOVOSEER'] = str(self.run_denovoseer_cb.isChecked()).lower()

        # BEDファイル（WES/WGS）
        bed_file = self.bed_file_edit.text().strip()
        if bed_file:
            env_vars['TARGET_BED'] = bed_file
            env_vars['ANALYSIS_TYPE'] = 'WES'
            env_vars['CNVKIT_TARGET'] = bed_file
        else:
            env_vars['ANALYSIS_TYPE'] = 'WGS'

        # リソース設定
        env_vars['VEP_FORK'] = str(s.get('vep_fork', 20))
        env_vars['NUM_GPUS'] = str(s.get('num_gpus', 1))
        env_vars['CNVKIT_THREADS'] = str(s.get('cnvkit_threads', 8))
        env_vars['FASTP_THREADS'] = str(s.get('fastp_threads', 8))

        # SV解析設定
        env_vars['RUN_SV_ANALYSIS'] = str(s.get('run_sv_analysis', True)).lower()
        env_vars['RUN_MANTA'] = str(s.get('run_manta', True)).lower()
        env_vars['RUN_DELLY'] = str(s.get('run_delly', True)).lower()
        env_vars['RUN_SMOOVE'] = str(s.get('run_smoove', True)).lower()
        env_vars['RUN_SURVIVOR'] = str(s.get('run_survivor', True)).lower()
        env_vars['RUN_WHATSHAP'] = str(s.get('run_whatshap', True)).lower()

        # ME解析設定
        env_vars['RUN_MEGANE'] = str(s.get('run_megane', True)).lower()
        env_vars['RUN_EXPANSION_HUNTER'] = str(s.get('run_expansion_hunter', True)).lower()

        # CNV解析設定
        env_vars['RUN_CNVKIT'] = str(s.get('run_cnvkit', True)).lower()
        env_vars['RUN_GATK_GCNV'] = str(s.get('run_gatk_gcnv', True)).lower()
        env_vars['RUN_CLINCNV'] = str(s.get('run_clincnv', False)).lower()
        # v6.2: 追加CNVコーラー (kit一致リファレンス必須 — CNVコントロール選択と連動)
        env_vars['RUN_EXOMEDEPTH'] = str(s.get('run_exomedepth', True)).lower()
        env_vars['RUN_XHMM'] = str(s.get('run_xhmm', True)).lower()
        env_vars['RUN_CONIFER'] = str(s.get('run_conifer', True)).lower()
        env_vars['RUN_CNVPYTOR'] = str(s.get('run_cnvpytor', False)).lower()
        env_vars['RUN_ECOLE'] = str(s.get('run_ecole', False)).lower()
        env_vars['RUN_MLEXONCNV'] = str(s.get('run_mlexoncnv', False)).lower()
        env_vars['RUN_GRIDSS'] = str(s.get('run_gridss', False)).lower()

        # バリアントコーラー設定
        env_vars['RUN_DEEPVARIANT'] = str(s.get('run_deepvariant', True)).lower()
        env_vars['RUN_GATK'] = str(s.get('run_gatk', True)).lower()

        # Exomiser設定
        env_vars['RUN_EXOMISER'] = str(s.get('run_exomiser', True)).lower()

        # フィルタ設定
        env_vars['MIN_DP'] = str(s.get('min_dp', 10))
        env_vars['GQ_STRICT'] = str(s.get('gq_strict', 20))
        env_vars['GQ_LOOSE'] = str(s.get('gq_loose', 10))
        env_vars['AF_GNOMAD_MAX'] = str(s.get('af_gnomad_max', 0.01))
        env_vars['AB_MIN'] = str(s.get('ab_min', 0.25))
        env_vars['AB_MAX'] = str(s.get('ab_max', 0.75))

        # GATK Hard Filter (Best Practices) - GATKパスのみ適用
        env_vars['RUN_GATK_HARD_FILTER'] = str(s.get('run_gatk_hard_filter', True)).lower()

        # スキップ設定
        skip_steps = []
        if s.get('skip_fastqc', False):
            skip_steps.extend(['1a', '1d'])
        if s.get('skip_spliceai', False):
            env_vars['SKIP_SPLICEAI'] = 'true'
        if s.get('skip_dbnsfp', False):
            env_vars['SKIP_DBNSFP'] = 'true'
        if skip_steps:
            env_vars['SKIP_STEPS'] = ','.join(skip_steps)

        # AnnotSV設定
        env_vars['RUN_ANNOTSV'] = str(s.get('run_annotsv', True)).lower()
        env_vars['RUN_ANNOTSV_CNVKIT'] = str(s.get('run_annotsv_cnvkit', True)).lower()
        env_vars['RUN_ANNOTSV_MANTA'] = str(s.get('run_annotsv_manta', True)).lower()
        env_vars['RUN_ANNOTSV_DELLY'] = str(s.get('run_annotsv_delly', True)).lower()
        env_vars['RUN_ANNOTSV_SMOOVE'] = str(s.get('run_annotsv_smoove', True)).lower()
        env_vars['RUN_ANNOTSV_SURVIVOR'] = str(s.get('run_annotsv_survivor', True)).lower()
        env_vars['RUN_ANNOTSV_GCNV'] = str(s.get('run_annotsv_gcnv', True)).lower()
        env_vars['RUN_ANNOTSV_CLINCNV'] = str(s.get('run_annotsv_clincnv', True)).lower()

        # VEP高速化設定
        env_vars['USE_VEP_RAMDISK'] = str(s.get('use_vep_ramdisk', True)).lower()
        env_vars['VEP_ANNOTATION_PRESET'] = self.get_vep_preset_value()

        # 追加ツール設定
        env_vars['RUN_PROMOTERAI'] = str(s.get('run_promoterai', False)).lower()
        env_vars['RUN_MOSAIC'] = str(s.get('run_mosaic', False)).lower()
        env_vars['RUN_MTDNA'] = str(s.get('run_mtdna', False)).lower()
        env_vars['RUN_XHMM'] = str(s.get('run_xhmm', False)).lower()
        env_vars['USE_PARABRICKS_MUTECT'] = str(s.get('use_parabricks_mutect', True)).lower()
        env_vars['USE_GATK_MUTECT2'] = str(s.get('use_gatk_mutect2', False)).lower()

        # Exomiser設定
        exomiser_freq = s.get("af_gnomad_max", 0.01) * 100
        env_vars['EXOMISER_FREQ_MAX'] = str(exomiser_freq)
        env_vars['EXOMISER_VARIANT_EFFECT_FILTER'] = str(s.get('exomiser_variant_effect_filter', True)).lower()

        # フィルタリング設定
        env_vars['AF_FILTER_COLUMN'] = s.get("af_filter_column", "MAX_AF")
        env_vars['SPLICEAI_THRESHOLD'] = str(s.get("parse_spliceai_threshold", 0.5))
        env_vars['ALPHAMISSENSE_THRESHOLD'] = str(s.get("parse_am_threshold", 0.9))
        env_vars['POPEVE_THRESHOLD'] = str(s.get("parse_popeve_threshold", 0.5))
        env_vars['REVEL_THRESHOLD'] = str(s.get("revel_threshold", 0.5))
        env_vars['CADD_THRESHOLD'] = str(s.get("cadd_threshold", 20.0))
        env_vars['FILTER_CLINVAR_PLP'] = str(s.get("filter_clinvar_plp", True)).lower()
        env_vars['FILTER_HGMD_DM'] = str(s.get("filter_hgmd_dm", True)).lower()
        env_vars['FILTER_ALPHAMISSENSE'] = str(s.get("filter_alphamissense", True)).lower()
        env_vars['FILTER_SPLICEAI'] = str(s.get("filter_spliceai", True)).lower()
        env_vars['FILTER_POPEVE'] = str(s.get("filter_popeve", False)).lower()
        env_vars['FILTER_REVEL'] = str(s.get("filter_revel", True)).lower()
        env_vars['FILTER_CADD'] = str(s.get("filter_cadd", True)).lower()
        env_vars['ANNOTATE_CNV'] = str(s.get("annotate_cnv", True)).lower()

        # Excel出力設定
        env_vars['EXCEL_VEP_FULL'] = str(s.get("excel_vep_full", True)).lower()
        env_vars['EXCEL_AF_FILTERED'] = str(s.get("excel_af_filtered", True)).lower()
        env_vars['EXCEL_SLIVAR'] = str(s.get("excel_slivar", True)).lower()
        env_vars['EXCEL_HIGH_IMPACT'] = str(s.get("excel_high_impact", True)).lower()
        env_vars['EXCEL_CLINVAR_PLP'] = str(s.get("excel_clinvar_plp", True)).lower()
        env_vars['EXCEL_HGMD_DM'] = str(s.get("excel_hgmd_dm", True)).lower()
        env_vars['EXCEL_ALPHAMISSENSE'] = str(s.get("excel_alphamissense", True)).lower()
        env_vars['EXCEL_SPLICEAI'] = str(s.get("excel_spliceai", True)).lower()
        env_vars['EXCEL_REVEL'] = str(s.get("excel_revel", True)).lower()
        env_vars['EXCEL_CADD'] = str(s.get("excel_cadd", True)).lower()
        env_vars['EXCEL_POPEVE'] = str(s.get("excel_popeve", True)).lower()
        env_vars['EXCEL_ROW_HIGHLIGHT'] = str(s.get("excel_row_highlight", True)).lower()

        # 臨床ミニマムモード
        if self.current_preset == "clinical_minimal":
            env_vars['CLINICAL_MINIMAL'] = 'true'

        return env_vars

    def _update_engine_label(self):
        """エンジンラベルの表示を更新"""
        engine = self.advanced_settings.get("execution_engine", "bash")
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

        engine = self.advanced_settings.get("execution_engine", "bash")
        if engine == "nextflow":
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
            self.statusBar().showMessage(f"Running {self.current_mode.capitalize()} Pipeline...")

            # パイプライン開始時刻を記録
            self.pipeline_start_time = datetime.now()

            self.log("=" * 60)
            self.log(f"Starting {self.current_mode.capitalize()} Analysis Pipeline v6")
            self.log(f"Mode: {self.current_mode.upper()}")
            self.log(f"Engine: Bash")
            self.log("=" * 60)

            # Resultsパネルに初期状態を表示
            self.init_results_display()

            # 環境変数を生成
            env_vars = self.generate_env_vars()

            # ワーカースレッド開始（環境変数を渡す）
            self.worker = PipelineWorker(self.config_file, script_path, env_vars)
            self.worker.output_signal.connect(self.log)
            self.worker.finished_signal.connect(self.on_pipeline_finished)
            self.worker.progress_signal.connect(self.update_progress_smooth)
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
            s = self.advanced_settings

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

            # PEDファイル（あれば）
            ped_file = ""
            if self.current_mode == "trio":
                ped_file = self.ped_file_edit.text().strip()

            # HPO terms (optional, for Exomiser)
            hpo_terms = self.hpo_edit.text().strip() if hasattr(self, 'hpo_edit') else ""
            if hpo_terms:
                s["hpo_terms"] = hpo_terms

            # params.yaml 生成 (VCFモードなら vcf_trio/vcf_singleton)
            effective_mode = self._get_effective_mode()
            params_file = generate_params_yaml(
                settings=s,
                mode=effective_mode,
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
            self.statusBar().showMessage(f"Running Nextflow {self.current_mode.capitalize()} Pipeline...")

            self.pipeline_start_time = datetime.now()

            self.log("=" * 60)
            self.log(f"Starting Nextflow {effective_mode.upper()} Analysis Pipeline")
            self.log(f"Mode: {effective_mode.upper()}")
            self.log(f"Engine: Nextflow")
            self.log(f"Samplesheet: {samplesheet_path}")
            self.log(f"Params: {params_file}")
            self.log("=" * 60)

            self.init_results_display()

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
                task_name=f"Nextflow {self.current_mode.capitalize()} Pipeline",
            )
            self.worker.output_signal.connect(self.log)
            self.worker.finished_signal.connect(self.on_pipeline_finished)
            self.worker.progress_signal.connect(self.update_progress_smooth)
            self.worker.start()

        except Exception as e:
            self.log(f"Error: {str(e)}")
            QMessageBox.critical(self, "Error", f"Failed to start Nextflow pipeline: {str(e)}")
            self.run_btn.setEnabled(True)
            self.stop_btn.setEnabled(False)

    def _is_vcf_mode(self):
        """現在のパネルがVCFモードか判定"""
        if self.current_mode == "trio":
            return self.trio_panel.is_vcf_mode()
        else:
            return self.singleton_panel.is_vcf_mode()

    def _get_effective_mode(self):
        """Nextflowに渡す実効モード名を返す (trio/singleton/vcf_trio/vcf_singleton)"""
        if self._is_vcf_mode():
            return f"vcf_{self.current_mode}"
        return self.current_mode

    def _generate_samplesheet(self, output_dir: str) -> str:
        """GUI入力からNextflow用サンプルシートCSVを生成"""
        effective_mode = self._get_effective_mode()

        if self.current_mode == "trio":
            data = self.trio_panel.get_data()
            samples = {
                "proband": data["proband"],
                "father": data["father"],
                "mother": data["mother"],
            }
        else:
            data = self.singleton_panel.get_data()
            samples = {"sample": data["sample"]}

        return generate_samplesheet_csv(
            mode=effective_mode,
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

    def on_pipeline_finished(self, return_code, task_name=""):
        """パイプライン終了時の処理"""
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)

        if return_code == 0:
            self.progress_bar.setValue(100)
            self.statusBar().showMessage("Pipeline completed successfully!")
            self.log("=" * 60)
            self.log("Pipeline completed successfully!")
            self.log("=" * 60)

            # 結果サマリーを表示
            self.display_pipeline_results()

            # ログとサマリーを自動保存
            self.auto_save_log_and_summary()

            # HTMLレポートを開くか確認（index.html優先、なければpipeline_summary.html）
            output_dir = self.output_dir_edit.text().strip()
            index_html = os.path.join(output_dir, "index.html")
            html_summary = os.path.join(output_dir, "summary", "pipeline_summary.html")
            report_path = index_html if os.path.exists(index_html) else html_summary

            mode_label = "Trio" if self.current_mode == "trio" else "Singleton"
            if os.path.exists(report_path):
                reply = QMessageBox.question(
                    self, "Success",
                    f"{mode_label} Pipeline completed successfully!\n\n"
                    f"レポートをブラウザで開きますか？\n"
                    f"({os.path.basename(report_path)})",
                    QMessageBox.Yes | QMessageBox.No,
                    QMessageBox.Yes
                )
                if reply == QMessageBox.Yes:
                    import subprocess
                    subprocess.run(['xdg-open', report_path])
            else:
                QMessageBox.information(self, "Success", f"{mode_label} Pipeline completed successfully!")
        else:
            self.statusBar().showMessage(f"Pipeline failed with code {return_code}")
            self.log(f"Pipeline failed with exit code: {return_code}")

            # エラー時もログを自動保存
            self.auto_save_log_and_summary()

            QMessageBox.warning(self, "Failed", f"Pipeline failed with exit code: {return_code}")

    def init_results_display(self):
        """パイプライン開始時にResultsパネルを初期化"""
        output_dir = self.output_dir_edit.text().strip()
        start_time_str = self.pipeline_start_time.strftime('%Y-%m-%d %H:%M:%S')

        # サンプル情報を取得
        if self.current_mode == "trio":
            data = self.trio_panel.get_data()
            sample_info = f"""
            <tr><td>Proband</td><td>{html.escape(str(data['proband']['id']))}</td></tr>
            <tr><td>Father</td><td>{html.escape(str(data['father']['id']))}</td></tr>
            <tr><td>Mother</td><td>{html.escape(str(data['mother']['id']))}</td></tr>
            """
        else:
            data = self.singleton_panel.get_data()
            sample_info = f"""
            <tr><td>Sample</td><td>{html.escape(str(data['sample']['id']))}</td></tr>
            """

        results_html = f"""
        <style>
            table {{border-collapse: collapse; width: 100%;}}
            th, td {{border: 1px solid #ddd; padding: 8px; text-align: left;}}
            th {{background-color: #17a2b8; color: white;}}
            tr:nth-child(even) {{background-color: #f2f2f2;}}
            .running {{color: #1a8535; font-weight: bold;}}
        </style>
        <h3>Pipeline Running...</h3>
        <table>
            <tr><th colspan="2">Pipeline Information</th></tr>
            <tr><td>Mode</td><td>{self.current_mode.capitalize()}</td></tr>
            {sample_info}
            <tr><td>Output Directory</td><td>{html.escape(str(output_dir))}</td></tr>
        </table>
        <br>
        <table>
            <tr><th colspan="2">Timing</th></tr>
            <tr><td>Start Time</td><td class="running">{start_time_str}</td></tr>
            <tr><td>End Time</td><td>Running...</td></tr>
            <tr><td>Elapsed</td><td>Calculating...</td></tr>
        </table>
        <br>
        <p>Results will be displayed when the pipeline completes.</p>
        """

        self.results_text.setHtml(results_html)

    def display_pipeline_results(self):
        """パイプライン結果をResultsパネルに表示"""
        import json
        import glob

        output_dir = self.output_dir_edit.text().strip()
        summary_file = os.path.join(output_dir, "summary", "pipeline_summary.json")

        results_html = "<style>table {border-collapse: collapse; width: 100%;} th, td {border: 1px solid #ddd; padding: 8px; text-align: left;} th {background-color: #17a2b8; color: white;} tr:nth-child(even) {background-color: #f2f2f2;} .highlight {color: #e74c3c; font-weight: bold;}</style>"

        if os.path.exists(summary_file):
            try:
                with open(summary_file, 'r') as f:
                    summary = json.load(f)

                # タイミング情報
                timing = summary.get('timing', {})
                results_html += f"""
                <h3>Pipeline Results</h3>
                <table>
                    <tr><th colspan="2">Timing Information</th></tr>
                    <tr><td>Start Time</td><td>{timing.get('start_time', 'N/A')}</td></tr>
                    <tr><td>End Time</td><td>{timing.get('end_time', 'N/A')}</td></tr>
                    <tr><td>Elapsed</td><td><b>{timing.get('elapsed_formatted', 'N/A')}</b></td></tr>
                </table>
                <br>
                """

                # バリアント統計
                stats = summary.get('variant_stats', {})
                
                # 一般的なWESの範囲を定義
                typical_ranges = {
                    'raw_variants': {'min': 500000, 'max': 1000000, 'label': '500,000-1,000,000件'},
                    'vep_annotated': {'min': 100000, 'max': 300000, 'label': '100,000-300,000件'},
                    'af_filtered': {'min': 5000, 'max': 50000, 'label': '5,000-50,000件'},
                    'high_impact': {'min': 10, 'max': 500, 'label': '10-500件'}
                }
                
                def check_range(value, range_key):
                    """値が一般的な範囲内かチェック"""
                    if value == 0:
                        return '⚪'  # データなし
                    r = typical_ranges.get(range_key, {})
                    if r.get('min', 0) <= value <= r.get('max', float('inf')):
                        return '✅'
                    elif value < r.get('min', 0):
                        return '⚠️'  # 低い
                    else:
                        return '⚠️'  # 高い
                
                def get_annotation_rate(raw, annotated):
                    """アノテーション率を計算"""
                    if raw == 0:
                        return 0.0
                    return (annotated / raw) * 100
                
                results_html += """
                <table>
                    <tr><th>Stage</th><th>DeepVariant</th><th>GATK</th><th>一般的なWES範囲</th><th>評価</th></tr>
                """

                dv = stats.get('deepvariant', {})
                gatk = stats.get('gatk', {})

                # Raw Variants
                dv_raw = dv.get('raw_variants', 0)
                gatk_raw = gatk.get('raw_variants', 0)
                dv_raw_check = check_range(dv_raw, 'raw_variants')
                gatk_raw_check = check_range(gatk_raw, 'raw_variants')
                results_html += f"""
                    <tr>
                        <td>Raw Variants</td>
                        <td>{dv_raw:,}</td>
                        <td>{gatk_raw:,}</td>
                        <td>{typical_ranges['raw_variants']['label']}</td>
                        <td>DV: {dv_raw_check} / GATK: {gatk_raw_check}</td>
                    </tr>
                """
                
                # VEP Annotated
                dv_vep = dv.get('vep_annotated', 0)
                gatk_vep = gatk.get('vep_annotated', 0)
                dv_vep_check = check_range(dv_vep, 'vep_annotated')
                gatk_vep_check = check_range(gatk_vep, 'vep_annotated')
                results_html += f"""
                    <tr>
                        <td>VEP Annotated</td>
                        <td>{dv_vep:,}</td>
                        <td>{gatk_vep:,}</td>
                        <td>{typical_ranges['vep_annotated']['label']}</td>
                        <td>DV: {dv_vep_check} / GATK: {gatk_vep_check}</td>
                    </tr>
                """
                
                # アノテーション率
                dv_anno_rate = get_annotation_rate(dv_raw, dv_vep)
                gatk_anno_rate = get_annotation_rate(gatk_raw, gatk_vep)
                anno_rate_check_dv = '✅' if 15 <= dv_anno_rate <= 30 else '⚠️' if dv_anno_rate > 0 else '⚪'
                anno_rate_check_gatk = '✅' if 15 <= gatk_anno_rate <= 30 else '⚠️' if gatk_anno_rate > 0 else '⚪'
                results_html += f"""
                    <tr>
                        <td>アノテーション率</td>
                        <td>{dv_anno_rate:.1f}%</td>
                        <td>{gatk_anno_rate:.1f}%</td>
                        <td>15-30%</td>
                        <td>DV: {anno_rate_check_dv} / GATK: {anno_rate_check_gatk}</td>
                    </tr>
                """
                
                # AF Filtered
                dv_af = dv.get('af_filtered', 0)
                gatk_af = gatk.get('af_filtered', 0)
                dv_af_check = check_range(dv_af, 'af_filtered')
                gatk_af_check = check_range(gatk_af, 'af_filtered')
                results_html += f"""
                    <tr>
                        <td>AF Filtered (gnomAD &lt; 1%)</td>
                        <td>{dv_af:,}</td>
                        <td>{gatk_af:,}</td>
                        <td>{typical_ranges['af_filtered']['label']}</td>
                        <td>DV: {dv_af_check} / GATK: {gatk_af_check}</td>
                    </tr>
                """
                
                # HIGH Impact (AFフィルター後)
                dv_high = dv.get('high_impact', 0)
                gatk_high = gatk.get('high_impact', 0)
                dv_high_check = check_range(dv_high, 'high_impact')
                gatk_high_check = check_range(gatk_high, 'high_impact')
                results_html += f"""
                    <tr>
                        <td>HIGH Impact (AFフィルター後)</td>
                        <td class="highlight">{dv_high:,}</td>
                        <td class="highlight">{gatk_high:,}</td>
                        <td>{typical_ranges['high_impact']['label']}</td>
                        <td>DV: {dv_high_check} / GATK: {gatk_high_check}</td>
                    </tr>
                """
                
                # AFフィルター前の統計を表示するかチェック
                show_af_before = hasattr(self, 'show_af_before_stats_cb') and self.show_af_before_stats_cb.isChecked()
                
                if show_af_before:
                    # HIGH Impact (AFフィルター前)
                    dv_high_before_af = dv.get('high_impact_before_af', 0)
                    gatk_high_before_af = gatk.get('high_impact_before_af', 0)
                    dv_high_before_check = check_range(dv_high_before_af, 'high_impact')
                    gatk_high_before_check = check_range(gatk_high_before_af, 'high_impact')
                    
                    # AFフィルター前の一般的な範囲は広めに設定（AFフィルター後より多い）
                    typical_ranges_high_before = {'min': 50, 'max': 2000, 'label': '50-2,000件'}
                    dv_high_before_check = '✅' if typical_ranges_high_before['min'] <= dv_high_before_af <= typical_ranges_high_before['max'] else '⚠️' if dv_high_before_af > 0 else '⚪'
                    gatk_high_before_check = '✅' if typical_ranges_high_before['min'] <= gatk_high_before_af <= typical_ranges_high_before['max'] else '⚠️' if gatk_high_before_af > 0 else '⚪'
                    
                    results_html += f"""
                        <tr>
                            <td>HIGH Impact (AFフィルター前)</td>
                            <td class="highlight">{dv_high_before_af:,}</td>
                            <td class="highlight">{gatk_high_before_af:,}</td>
                            <td>{typical_ranges_high_before['label']}</td>
                            <td>DV: {dv_high_before_check} / GATK: {gatk_high_before_check}</td>
                        </tr>
                    """
                    
                    # AFフィルターによる減少率
                    if dv_high_before_af > 0:
                        dv_reduction_rate = ((dv_high_before_af - dv_high) / dv_high_before_af) * 100
                    else:
                        dv_reduction_rate = 0.0
                    if gatk_high_before_af > 0:
                        gatk_reduction_rate = ((gatk_high_before_af - gatk_high) / gatk_high_before_af) * 100
                    else:
                        gatk_reduction_rate = 0.0
                    
                    results_html += f"""
                        <tr style="background-color: #f0f0f0;">
                            <td>AFフィルターによる減少率</td>
                            <td>{dv_reduction_rate:.1f}%</td>
                            <td>{gatk_reduction_rate:.1f}%</td>
                            <td>-</td>
                            <td>-</td>
                        </tr>
                    """
                
                results_html += """
                </table>
                <p style="font-size: 11px; color: #666; margin-top: 5px;">
                    ✅ 正常範囲内 | ⚠️ 範囲外（要確認） | ⚪ データなし<br>
                    <small>注: AFフィルター前のHIGH Impactは、AFフィルター後の数値より多くなるのが一般的です。</small>
                </p>
                <br>
                """

                # CNV/ExpansionHunter
                results_html += f"""
                <table>
                    <tr><th colspan="2">Other Analyses</th></tr>
                    <tr><td>CNV Calls</td><td>{stats.get('cnv_calls', 0)}</td></tr>
                    <tr><td>ExpansionHunter Loci</td><td>{stats.get('expansion_hunter_loci', 0)}</td></tr>
                </table>
                <br>
                """

                # Slivar統計（Trioモードの場合のみ）
                slivar_stats = stats.get('slivar', {})
                if slivar_stats:
                    slivar_denovo = slivar_stats.get('denovo', 0)
                    slivar_ar_homo = slivar_stats.get('ar_homo', 0)
                    slivar_compound_het = slivar_stats.get('compound_het', 0)
                    
                    # AFフィルター前の統計を表示するかチェック
                    show_af_before = hasattr(self, 'show_af_before_stats_cb') and self.show_af_before_stats_cb.isChecked()
                    
                    if show_af_before:
                        slivar_denovo_before_af = slivar_stats.get('denovo_before_af', 0)
                        slivar_ar_homo_before_af = slivar_stats.get('ar_homo_before_af', 0)
                        slivar_compound_het_before_af = slivar_stats.get('compound_het_before_af', 0)
                    else:
                        slivar_denovo_before_af = 0
                        slivar_ar_homo_before_af = 0
                        slivar_compound_het_before_af = 0
                    
                    if slivar_denovo > 0 or slivar_ar_homo > 0 or slivar_compound_het > 0 or \
                       (show_af_before and (slivar_denovo_before_af > 0 or slivar_ar_homo_before_af > 0 or slivar_compound_het_before_af > 0)):
                        # 一般的なTrio WESでのSlivar結果の範囲を定義
                        slivar_typical_ranges = {
                            'denovo': {'min': 0, 'max': 50, 'label': '0-50件'},
                            'ar_homo': {'min': 0, 'max': 20, 'label': '0-20件'},
                            'compound_het': {'min': 0, 'max': 100, 'label': '0-100件'},
                            'denovo_before_af': {'min': 0, 'max': 200, 'label': '0-200件'},
                            'ar_homo_before_af': {'min': 0, 'max': 100, 'label': '0-100件'},
                            'compound_het_before_af': {'min': 0, 'max': 500, 'label': '0-500件'}
                        }
                        
                        def check_slivar_range(value, range_key):
                            """Slivar値が一般的な範囲内かチェック"""
                            if value == 0:
                                return '⚪'  # データなし
                            r = slivar_typical_ranges.get(range_key, {})
                            if r.get('min', 0) <= value <= r.get('max', float('inf')):
                                return '✅'
                            elif value < r.get('min', 0):
                                return '⚠️'  # 低い（通常は問題なし）
                            else:
                                return '⚠️'  # 高い（要確認）
                        
                        denovo_check = check_slivar_range(slivar_denovo, 'denovo')
                        ar_homo_check = check_slivar_range(slivar_ar_homo, 'ar_homo')
                        compound_het_check = check_slivar_range(slivar_compound_het, 'compound_het')
                        
                        if show_af_before:
                            denovo_before_check = check_slivar_range(slivar_denovo_before_af, 'denovo_before_af')
                            ar_homo_before_check = check_slivar_range(slivar_ar_homo_before_af, 'ar_homo_before_af')
                            compound_het_before_check = check_slivar_range(slivar_compound_het_before_af, 'compound_het_before_af')
                            
                            results_html += f"""
                            <h4>📊 SLIVAR 遺伝形式解析結果（AFフィルター前後の比較）</h4>
                            <table>
                                <tr>
                                    <th>遺伝形式</th>
                                    <th>AFフィルター後<br><small>（絞り込み後）</small></th>
                                    <th>AFフィルター前<br><small>（絞り込み前）</small></th>
                                    <th>減少数</th>
                                    <th>減少率</th>
                                    <th>一般的なTrio WES範囲<br><small>（AF後）</small></th>
                                    <th>評価</th>
                                </tr>
                                <tr>
                                    <td><b>De novo variants</b></td>
                                    <td class="highlight"><b>{slivar_denovo:,}</b></td>
                                    <td>{slivar_denovo_before_af:,}</td>
                                    <td>{slivar_denovo_before_af - slivar_denovo:,}</td>
                                    <td>{((slivar_denovo_before_af - slivar_denovo) / slivar_denovo_before_af * 100) if slivar_denovo_before_af > 0 else 0.0:.1f}%</td>
                                    <td>{slivar_typical_ranges['denovo']['label']}</td>
                                    <td>AF後: {denovo_check} / AF前: {denovo_before_check}</td>
                                </tr>
                                <tr>
                                    <td><b>AR Homozygous</b></td>
                                    <td class="highlight"><b>{slivar_ar_homo:,}</b></td>
                                    <td>{slivar_ar_homo_before_af:,}</td>
                                    <td>{slivar_ar_homo_before_af - slivar_ar_homo:,}</td>
                                    <td>{((slivar_ar_homo_before_af - slivar_ar_homo) / slivar_ar_homo_before_af * 100) if slivar_ar_homo_before_af > 0 else 0.0:.1f}%</td>
                                    <td>{slivar_typical_ranges['ar_homo']['label']}</td>
                                    <td>AF後: {ar_homo_check} / AF前: {ar_homo_before_check}</td>
                                </tr>
                                <tr>
                                    <td><b>AR Compound Het</b></td>
                                    <td class="highlight"><b>{slivar_compound_het:,}</b></td>
                                    <td>{slivar_compound_het_before_af:,}</td>
                                    <td>{slivar_compound_het_before_af - slivar_compound_het:,}</td>
                                    <td>{((slivar_compound_het_before_af - slivar_compound_het) / slivar_compound_het_before_af * 100) if slivar_compound_het_before_af > 0 else 0.0:.1f}%</td>
                                    <td>{slivar_typical_ranges['compound_het']['label']}</td>
                                    <td>AF後: {compound_het_check} / AF前: {compound_het_before_check}</td>
                                </tr>
                            </table>
                            """
                            
                            results_html += """
                            <p style="font-size: 11px; color: #666; margin-top: 5px;">
                                ✅ 正常範囲内 | ⚠️ 範囲外（要確認） | ⚪ データなし<br>
                                <small>注: AFフィルター前の数値は、AFフィルター後の数値より多くなるのが一般的です。</small>
                            </p>
                            <br>
                            """
                        else:
                            # AFフィルター前の統計を表示しない場合
                            results_html += f"""
                            <table>
                                <tr><th>Inheritance Pattern</th><th>AFフィルター後</th><th>一般的なTrio WES範囲</th><th>評価</th></tr>
                                <tr>
                                    <td>De novo variants</td>
                                    <td class="highlight">{slivar_denovo:,}</td>
                                    <td>{slivar_typical_ranges['denovo']['label']}</td>
                                    <td>{denovo_check}</td>
                                </tr>
                                <tr>
                                    <td>AR Homozygous</td>
                                    <td class="highlight">{slivar_ar_homo:,}</td>
                                    <td>{slivar_typical_ranges['ar_homo']['label']}</td>
                                    <td>{ar_homo_check}</td>
                                </tr>
                                <tr>
                                    <td>AR Compound Het</td>
                                    <td class="highlight">{slivar_compound_het:,}</td>
                                    <td>{slivar_typical_ranges['compound_het']['label']}</td>
                                    <td>{compound_het_check}</td>
                                </tr>
                            </table>
                            <p style="font-size: 11px; color: #666; margin-top: 5px;">
                                ✅ 正常範囲内 | ⚠️ 範囲外（要確認） | ⚪ データなし<br>
                                <small>注: AFフィルター前の統計を表示するには、「結果表示設定」で「AFフィルター前の統計を表示」を有効にしてください。</small>
                            </p>
                            <br>
                            """

            except Exception as e:
                results_html += f"<p>Error reading summary: {str(e)}</p>"
        else:
            results_html += "<p>Summary file not found. Results will be shown after pipeline completion.</p>"

        # 作成されたファイル一覧
        results_html += "<h3>Generated Files</h3>"

        if os.path.exists(output_dir):
            try:
                # 主要なファイルタイプを検索
                file_types = {
                    "VCF Files": glob.glob(os.path.join(output_dir, "**", "*.vcf.gz"), recursive=True),
                    "Excel Reports": glob.glob(os.path.join(output_dir, "**", "*.xlsx"), recursive=True),
                    "HTML Reports": glob.glob(os.path.join(output_dir, "**", "*.html"), recursive=True),
                    "BAM Files": glob.glob(os.path.join(output_dir, "**", "*.bam"), recursive=True),
                }

                for file_type, files in file_types.items():
                    if files:
                        results_html += f"<h4>{file_type} ({len(files)})</h4><ul>"
                        for f in sorted(files)[:20]:  # 最大20ファイルまで表示
                            rel_path = os.path.relpath(f, output_dir)
                            try:
                                size = os.path.getsize(f)
                                size_str = self._format_file_size(size)
                            except Exception:
                                size_str = "N/A"
                            results_html += f"<li>{html.escape(rel_path)} ({size_str})</li>"
                        if len(files) > 20:
                            results_html += f"<li>... and {len(files) - 20} more files</li>"
                        results_html += "</ul>"

            except Exception as e:
                results_html += f"<p>Error listing files: {str(e)}</p>"

        # Exomiser TOP5 遺伝子・疾患名を表示
        results_html += self._get_exomiser_top5_html(output_dir)

        # ダメージスコア高い遺伝子TOP5
        results_html += self._get_high_damage_genes_html(output_dir)

        # ClinVar P/LP 変異
        results_html += self._get_clinvar_plp_html(output_dir)

        # HGMD DM 変異
        results_html += self._get_hgmd_dm_html(output_dir)

        # SV/CNV Pathogenic TOP5
        results_html += self._get_pathogenic_cnv_top5_html(output_dir)

        self.results_text.setHtml(results_html)

    def _get_exomiser_top5_html(self, output_dir):
        """Exomiser TOP5 遺伝子・疾患情報を取得"""
        import glob
        html = ""

        for caller in ['deepvariant', 'gatk']:
            exomiser_dir = os.path.join(output_dir, caller, 'exomiser')
            genes_files = glob.glob(os.path.join(exomiser_dir, '*_exomiser.genes.tsv'))
            variants_files = glob.glob(os.path.join(exomiser_dir, '*_exomiser.variants.tsv'))

            if genes_files:
                try:
                    # variants.tsvから遺伝子→疾患名マッピングを作成
                    gene_disease_map = {}
                    if variants_files:
                        with open(variants_files[0], 'r') as f:
                            var_lines = f.readlines()
                        if len(var_lines) > 1:
                            var_header = var_lines[0].strip().split('\t')
                            var_gene_idx = var_header.index('GENE_SYMBOL') if 'GENE_SYMBOL' in var_header else -1
                            var_disease_idx = var_header.index('EXOMISER_ACMG_DISEASE_NAME') if 'EXOMISER_ACMG_DISEASE_NAME' in var_header else -1
                            for var_line in var_lines[1:]:
                                cols = var_line.strip().split('\t')
                                if var_gene_idx >= 0 and var_disease_idx >= 0 and len(cols) > max(var_gene_idx, var_disease_idx):
                                    gene = cols[var_gene_idx]
                                    disease = cols[var_disease_idx]
                                    if gene and disease and gene not in gene_disease_map:
                                        gene_disease_map[gene] = disease

                    with open(genes_files[0], 'r') as f:
                        lines = f.readlines()

                    if len(lines) > 1:
                        header = lines[0].strip().split('\t')
                        gene_idx = header.index('GENE_SYMBOL') if 'GENE_SYMBOL' in header else 2
                        score_idx = header.index('EXOMISER_GENE_COMBINED_SCORE') if 'EXOMISER_GENE_COMBINED_SCORE' in header else 6

                        html += f"<h4>Exomiser TOP5 ({caller.upper()})</h4>"
                        html += "<table><tr><th>Rank</th><th>Gene</th><th>Score</th><th>Disease</th></tr>"

                        for i, line in enumerate(lines[1:6], 1):
                            if line.strip():
                                cols = line.strip().split('\t')
                                gene = cols[gene_idx] if len(cols) > gene_idx else 'N/A'
                                score = cols[score_idx] if len(cols) > score_idx else 'N/A'
                                disease = gene_disease_map.get(gene, '-')
                                if len(disease) > 60:
                                    disease = disease[:57] + '...'
                                try:
                                    score = f"{float(score):.4f}"
                                except Exception:
                                    pass
                                html += f"<tr><td>{i}</td><td class='highlight'>{gene}</td><td>{score}</td><td>{disease}</td></tr>"

                        html += "</table><br>"
                except Exception as e:
                    html += f"<p>Exomiser ({caller}): Error - {str(e)}</p>"

        return html

    def _get_high_damage_genes_html(self, output_dir):
        """ダメージスコアが高い遺伝子TOP5を取得 (CADD, REVEL等)"""
        import glob
        import gzip
        html = ""

        for caller in ['deepvariant', 'gatk']:
            vep_dir = os.path.join(output_dir, caller, 'vep')
            vcf_files = glob.glob(os.path.join(vep_dir, '*_af_filtered.vcf.gz'))

            if vcf_files:
                try:
                    high_damage = []
                    with gzip.open(vcf_files[0], 'rt') as f:
                        csq_format = None
                        for line in f:
                            if line.startswith('##INFO=<ID=CSQ'):
                                # CSQフォーマット取得
                                import re
                                match = re.search(r'Format: ([^"]+)', line)
                                if match:
                                    csq_format = match.group(1).split('|')
                            elif not line.startswith('#'):
                                if csq_format:
                                    info = line.split('\t')[7]
                                    for csq_entry in info.split('CSQ=')[-1].split(','):
                                        fields = csq_entry.split('|')
                                        if len(fields) >= len(csq_format):
                                            gene = fields[csq_format.index('SYMBOL')] if 'SYMBOL' in csq_format else ''
                                            impact = fields[csq_format.index('IMPACT')] if 'IMPACT' in csq_format else ''
                                            cadd = fields[csq_format.index('CADD_phred')] if 'CADD_phred' in csq_format else ''
                                            revel = fields[csq_format.index('REVEL_score')] if 'REVEL_score' in csq_format else ''

                                            if gene and (impact == 'HIGH' or (cadd and float(cadd) > 20 if cadd.replace('.','').isdigit() else False)):
                                                try:
                                                    cadd_val = float(cadd) if cadd else 0
                                                except Exception:
                                                    cadd_val = 0
                                                high_damage.append({
                                                    'gene': gene,
                                                    'impact': impact,
                                                    'cadd': cadd,
                                                    'revel': revel,
                                                    'cadd_val': cadd_val
                                                })
                                if len(high_damage) > 100:
                                    break

                    # ユニークな遺伝子でソート
                    seen_genes = set()
                    unique_damage = []
                    high_damage.sort(key=lambda x: x['cadd_val'], reverse=True)
                    for item in high_damage:
                        if item['gene'] not in seen_genes:
                            seen_genes.add(item['gene'])
                            unique_damage.append(item)

                    if unique_damage:
                        html += f"<h4>High Damage Genes TOP5 ({caller.upper()})</h4>"
                        html += "<table><tr><th>Gene</th><th>Impact</th><th>CADD</th><th>REVEL</th></tr>"
                        for item in unique_damage[:5]:
                            html += f"<tr><td class='highlight'>{item['gene']}</td><td>{item['impact']}</td><td>{item['cadd']}</td><td>{item['revel']}</td></tr>"
                        html += "</table><br>"

                except Exception as e:
                    html += f"<p>High Damage ({caller}): Error - {str(e)}</p>"

        return html

    def _get_clinvar_plp_html(self, output_dir):
        """ClinVar Pathogenic/Likely Pathogenic 変異を取得"""
        import glob
        import gzip
        html = ""

        for caller in ['deepvariant', 'gatk']:
            vep_dir = os.path.join(output_dir, caller, 'vep')
            vcf_files = glob.glob(os.path.join(vep_dir, '*_vep_full*.vcf.gz'))

            if vcf_files:
                try:
                    plp_variants = []
                    with gzip.open(vcf_files[0], 'rt') as f:
                        csq_format = None
                        for line in f:
                            if line.startswith('##INFO=<ID=CSQ'):
                                import re
                                match = re.search(r'Format: ([^"]+)', line)
                                if match:
                                    csq_format = match.group(1).split('|')
                            elif not line.startswith('#'):
                                if csq_format and ('clinvar_clnsig' in csq_format or 'CLIN_SIG' in csq_format):
                                    info = line.split('\t')[7]
                                    for csq_entry in info.split('CSQ=')[-1].split(','):
                                        fields = csq_entry.split('|')
                                        if len(fields) >= len(csq_format):
                                            gene = fields[csq_format.index('SYMBOL')] if 'SYMBOL' in csq_format else ''
                                            clinvar_sig = fields[csq_format.index('clinvar_clnsig')] if 'clinvar_clnsig' in csq_format else ''
                                            clinvar_trait = fields[csq_format.index('clinvar_trait')] if 'clinvar_trait' in csq_format else ''
                                            clin_sig = fields[csq_format.index('CLIN_SIG')] if 'CLIN_SIG' in csq_format else ''

                                            sig_combined = clinvar_sig or clin_sig
                                            if gene and sig_combined and ('pathogenic' in sig_combined.lower() or 'likely_pathogenic' in sig_combined.lower()):
                                                # 重複チェック
                                                if not any(v['gene'] == gene and v['sig'] == sig_combined for v in plp_variants):
                                                    plp_variants.append({
                                                        'gene': gene,
                                                        'sig': sig_combined,
                                                        'trait': clinvar_trait[:80] if clinvar_trait else ''
                                                    })
                                if len(plp_variants) >= 10:
                                    break

                    total_count = len(plp_variants)
                    if plp_variants:
                        html += f"<h4>ClinVar P/LP ({caller.upper()}) - 合計: {total_count}件</h4>"
                        html += "<table><tr><th>Gene</th><th>Classification</th><th>Disease</th></tr>"
                        for v in plp_variants[:5]:
                            sig_display = v['sig'].replace('_', ' ').title()
                            trait_display = v['trait'].replace('_', ' ') if v['trait'] else '-'
                            html += f"<tr><td class='highlight'>{v['gene']}</td><td>{sig_display}</td><td>{trait_display}</td></tr>"
                        if total_count > 5:
                            html += f"<tr><td colspan='3' style='text-align:center; color:#595959;'>... 他 {total_count - 5}件</td></tr>"
                        html += "</table><br>"
                    else:
                        html += f"<p>ClinVar P/LP ({caller.upper()}): 0件</p>"

                except Exception as e:
                    html += f"<p style='color:#e74c3c;'>ClinVar P/LP ({caller}): Error - {str(e)}</p>"

        return html

    def _get_hgmd_dm_html(self, output_dir):
        """HGMD DM (Disease Mutation) 変異を取得"""
        import glob
        import gzip
        html = ""

        for caller in ['deepvariant', 'gatk']:
            vep_dir = os.path.join(output_dir, caller, 'vep')
            vcf_files = glob.glob(os.path.join(vep_dir, '*_vep_full*.vcf.gz'))

            if vcf_files:
                try:
                    hgmd_variants = []
                    with gzip.open(vcf_files[0], 'rt') as f:
                        csq_format = None
                        for line in f:
                            if line.startswith('##INFO=<ID=CSQ'):
                                import re
                                match = re.search(r'Format: ([^"]+)', line)
                                if match:
                                    csq_format = match.group(1).split('|')
                            elif not line.startswith('#'):
                                if csq_format and 'HGMD_CLASS' in csq_format:
                                    info = line.split('\t')[7]
                                    for csq_entry in info.split('CSQ=')[-1].split(','):
                                        fields = csq_entry.split('|')
                                        if len(fields) >= len(csq_format):
                                            gene = fields[csq_format.index('SYMBOL')] if 'SYMBOL' in csq_format else ''
                                            hgmd_class = fields[csq_format.index('HGMD_CLASS')] if 'HGMD_CLASS' in csq_format else ''
                                            hgmd_phen = fields[csq_format.index('HGMD_PHEN')] if 'HGMD_PHEN' in csq_format else ''

                                            if gene and hgmd_class and hgmd_class.upper() in ['DM', 'DM?']:
                                                if not any(v['gene'] == gene and v['phen'] == hgmd_phen for v in hgmd_variants):
                                                    hgmd_variants.append({
                                                        'gene': gene,
                                                        'class': hgmd_class,
                                                        'phen': hgmd_phen[:80] if hgmd_phen else ''
                                                    })
                                if len(hgmd_variants) >= 10:
                                    break

                    total_count = len(hgmd_variants)
                    if hgmd_variants:
                        html += f"<h4>HGMD DM ({caller.upper()}) - 合計: {total_count}件</h4>"
                        html += "<table><tr><th>Gene</th><th>Class</th><th>Phenotype</th></tr>"
                        for v in hgmd_variants[:5]:
                            phen_display = v['phen'].replace('_', ' ') if v['phen'] else '-'
                            html += f"<tr><td class='highlight'>{v['gene']}</td><td>{v['class']}</td><td>{phen_display}</td></tr>"
                        if total_count > 5:
                            html += f"<tr><td colspan='3' style='text-align:center; color:#595959;'>... 他 {total_count - 5}件</td></tr>"
                        html += "</table><br>"
                    else:
                        html += f"<p>HGMD DM ({caller.upper()}): 0件</p>"

                except Exception as e:
                    html += f"<p style='color:#e74c3c;'>HGMD DM ({caller}): Error - {str(e)}</p>"

        return html

    def _get_pathogenic_cnv_top5_html(self, output_dir):
        """SV/CNVでPathogenicと疑うCNVのTOP5を取得"""
        import glob
        try:
            import pandas as pd
        except ImportError:
            return "<p style='color:#e74c3c;'>SV/CNV Pathogenic: pandasがインストールされていません</p>"
        
        html = ""
        
        pathogenic_cnvs = []
        
        # 1. CNVkit ExcelファイルからPathogenicなCNVを抽出
        cnvkit_excel_files = glob.glob(os.path.join(output_dir, "cnvkit", "excel", "*.xlsx"))
        for excel_file in cnvkit_excel_files:
            try:
                df = pd.read_excel(excel_file)
                if 'Clinical Significance' in df.columns:
                    # Pathogenic/Likely Pathogenicを検索
                    pathogenic_mask = df['Clinical Significance'].astype(str).str.contains(
                        'pathogenic|likely_pathogenic|Pathogenic|Likely_Pathogenic', 
                        case=False, na=False, regex=True
                    )
                    pathogenic_df = df[pathogenic_mask]
                    
                    for _, row in pathogenic_df.iterrows():
                        gene = str(row.get('Overlapping Genes', 'N/A'))
                        if gene == 'nan' or gene == 'N/A':
                            gene = 'N/A'
                        pathogenic_cnvs.append({
                            'tool': 'CNVkit',
                            'chrom': str(row.get('Chromosome', 'N/A')),
                            'start': str(row.get('Start', 'N/A')),
                            'end': str(row.get('End', 'N/A')),
                            'type': str(row.get('Type', 'N/A')),
                            'gene': gene,
                            'significance': str(row.get('Clinical Significance', 'N/A')),
                            'size': str(row.get('Size', 'N/A')),
                            'source': os.path.basename(excel_file)
                        })
            except Exception as e:
                html += f"<p style='color:#e74c3c;'>CNVkit Excel読み込みエラー ({os.path.basename(excel_file)}): {str(e)}</p>"
        
        # 2. AnnotSV TSVファイルからPathogenicなCNVを抽出
        annotsv_dirs = [
            os.path.join(output_dir, "cnvkit", "annotsv", "annotated"),
            os.path.join(output_dir, "manta", "annotsv", "annotated"),
            os.path.join(output_dir, "delly", "annotsv", "annotated"),
            os.path.join(output_dir, "smoove", "annotsv", "annotated"),
            os.path.join(output_dir, "survivor", "annotsv", "annotated"),
            os.path.join(output_dir, "gatk", "gcnv", "annotsv", "annotated")
        ]
        
        for annotsv_dir in annotsv_dirs:
            if not os.path.exists(annotsv_dir):
                continue
            
            tool_name = os.path.basename(os.path.dirname(os.path.dirname(annotsv_dir)))
            tsv_files = glob.glob(os.path.join(annotsv_dir, "*.annotated.tsv"))
            
            for tsv_file in tsv_files:
                try:
                    df = pd.read_csv(tsv_file, sep='\t', low_memory=False)
                    
                    # AnnotSVのPathogenic関連カラムを検索
                    pathogenic_cols = []
                    for col in df.columns:
                        if any(keyword in col.lower() for keyword in ['pathogenic', 'clinvar', 'acmg', 'ranking']):
                            pathogenic_cols.append(col)
                    
                    # Pathogenic/Likely Pathogenicを検索
                    pathogenic_mask = pd.Series([False] * len(df))
                    for col in pathogenic_cols:
                        if col in df.columns:
                            pathogenic_mask |= df[col].astype(str).str.contains(
                                'pathogenic|likely_pathogenic|Pathogenic|Likely_Pathogenic|P|LP', 
                                case=False, na=False, regex=True
                            )
                    
                    # AnnotSV rankingカラムがある場合、ランキングが高いものを優先
                    ranking_col = None
                    for col in df.columns:
                        if 'ranking' in col.lower() or 'rank' in col.lower():
                            ranking_col = col
                            break
                    
                    pathogenic_df = df[pathogenic_mask]
                    
                    # ランキングでソート（ある場合）
                    if ranking_col and ranking_col in pathogenic_df.columns:
                        try:
                            pathogenic_df = pathogenic_df.sort_values(ranking_col, ascending=True, na_position='last')
                        except Exception:
                            pass

                    for _, row in pathogenic_df.iterrows():
                        gene_cols = [col for col in df.columns if 'gene' in col.lower()]
                        gene = 'N/A'
                        for gene_col in gene_cols:
                            if gene_col in row and pd.notna(row[gene_col]) and str(row[gene_col]) != 'nan':
                                gene = str(row[gene_col])
                                break
                        
                        chrom_col = [col for col in df.columns if 'chrom' in col.lower() or 'chr' in col.lower()]
                        chrom = str(row[chrom_col[0]]) if chrom_col and chrom_col[0] in row else 'N/A'
                        
                        start_col = [col for col in df.columns if 'start' in col.lower() and 'end' not in col.lower()]
                        start = str(row[start_col[0]]) if start_col and start_col[0] in row else 'N/A'
                        
                        end_col = [col for col in df.columns if 'end' in col.lower()]
                        end = str(row[end_col[0]]) if end_col and end_col[0] in row else 'N/A'
                        
                        sv_type_col = [col for col in df.columns if 'type' in col.lower() or 'sv_type' in col.lower()]
                        sv_type = str(row[sv_type_col[0]]) if sv_type_col and sv_type_col[0] in row else 'N/A'
                        
                        pathogenic_cnvs.append({
                            'tool': tool_name,
                            'chrom': chrom,
                            'start': start,
                            'end': end,
                            'type': sv_type,
                            'gene': gene,
                            'significance': 'Pathogenic (AnnotSV)',
                            'size': f"{int(end) - int(start):,}" if start != 'N/A' and end != 'N/A' and start.replace('-', '').isdigit() and end.replace('-', '').isdigit() else 'N/A',
                            'source': os.path.basename(tsv_file)
                        })
                except Exception as e:
                    html += f"<p style='color:#e74c3c;'>AnnotSV TSV読み込みエラー ({tool_name}/{os.path.basename(tsv_file)}): {str(e)}</p>"
        
        # TOP5を表示
        if pathogenic_cnvs:
            # 重複を除去（同じ遺伝子・同じ位置）
            seen = set()
            unique_cnvs = []
            for cnv in pathogenic_cnvs:
                key = (cnv['chrom'], cnv['start'], cnv['end'], cnv['gene'])
                if key not in seen:
                    seen.add(key)
                    unique_cnvs.append(cnv)
            
            # TOP5を取得
            top5_cnvs = unique_cnvs[:5]
            
            html += f"<h4>SV/CNV Pathogenic TOP5 - 合計: {len(unique_cnvs)}件</h4>"
            html += "<table><tr><th>Rank</th><th>Tool</th><th>Location</th><th>Type</th><th>Gene</th><th>Size</th><th>Significance</th></tr>"
            
            for i, cnv in enumerate(top5_cnvs, 1):
                location = f"{cnv['chrom']}:{cnv['start']}-{cnv['end']}" if cnv['chrom'] != 'N/A' else 'N/A'
                html += f"<tr><td>{i}</td><td>{cnv['tool']}</td><td>{location}</td><td>{cnv['type']}</td><td class='highlight'>{cnv['gene']}</td><td>{cnv['size']}</td><td>{cnv['significance']}</td></tr>"
            
            if len(unique_cnvs) > 5:
                html += f"<tr><td colspan='7' style='text-align:center; color:#595959;'>... 他 {len(unique_cnvs) - 5}件</td></tr>"
            
            html += "</table><br>"
        else:
            html += "<p>SV/CNV Pathogenic: 0件</p>"
        
        return html

    def _format_file_size(self, size):
        """ファイルサイズを人間が読みやすい形式に変換"""
        for unit in ['B', 'KB', 'MB', 'GB']:
            if size < 1024:
                return f"{size:.1f} {unit}"
            size /= 1024
        return f"{size:.1f} TB"

    def log(self, message):
        """ログメッセージをバッファに積む（50msごとに一括描画してフリッカ抑制）"""
        timestamp = datetime.now().strftime("%H:%M:%S")
        self._log_buffer.append(f"[{timestamp}] {message}")
        if not self._log_flush_timer.isActive():
            self._log_flush_timer.start()

    def _flush_log_buffer(self):
        """バッファ済みログを一括でQTextEditに反映（描画停止→batch append→再開）"""
        if not self._log_buffer:
            return
        lines = self._log_buffer
        self._log_buffer = []
        self.log_text.setUpdatesEnabled(False)
        try:
            cursor = self.log_text.textCursor()
            cursor.movePosition(cursor.End)
            cursor.insertText("\n".join(lines) + "\n")
            # ログ行数制限（メモリ保護: WGS解析で数十万行出力される可能性がある）
            doc = self.log_text.document()
            max_lines = 10000
            if doc.blockCount() > max_lines:
                trim_cursor = self.log_text.textCursor()
                trim_cursor.movePosition(trim_cursor.Start)
                trim_cursor.movePosition(trim_cursor.Down, trim_cursor.KeepAnchor, doc.blockCount() - 8000)
                trim_cursor.removeSelectedText()
            scrollbar = self.log_text.verticalScrollBar()
            scrollbar.setValue(scrollbar.maximum())
        finally:
            self.log_text.setUpdatesEnabled(True)

    def save_log(self):
        """ログをファイルに保存"""
        start_dir = os.path.expanduser("~/NGS")
        default_filename = f"pipeline_log_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
        dialog = QFileDialog(self, "Save Log", os.path.join(start_dir, default_filename))
        dialog.setNameFilter("Text files (*.txt);;All files (*)")
        dialog.setAcceptMode(QFileDialog.AcceptSave)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        file_path = None
        if dialog.exec_():
            files = dialog.selectedFiles()
            file_path = files[0] if files else None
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

    def auto_save_log_and_summary(self):
        """パイプライン終了時にログとサマリーを自動保存"""
        import json
        import glob as glob_module

        output_dir = self.output_dir_edit.text().strip()
        if not output_dir or not os.path.exists(output_dir):
            self.log("[WARN] 出力ディレクトリが存在しないため、自動保存をスキップ")
            return

        timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')

        # ログファイルを自動保存
        try:
            log_file = os.path.join(output_dir, f"pipeline_log_{timestamp}.txt")
            with open(log_file, 'w', encoding='utf-8') as f:
                f.write(self.log_text.toPlainText())
            self.log(f"[AUTO-SAVE] ログを保存: {log_file}")
        except Exception as e:
            self.log(f"[ERROR] ログの自動保存に失敗: {str(e)}")

        # サマリーファイルを自動保存
        try:
            summary_dir = os.path.join(output_dir, "summary")
            os.makedirs(summary_dir, exist_ok=True)
            summary_file = os.path.join(summary_dir, f"pipeline_summary_{timestamp}.txt")

            # サマリー情報を収集
            summary_lines = []
            summary_lines.append("=" * 70)
            summary_lines.append("NGS Pipeline Summary")
            summary_lines.append("=" * 70)
            summary_lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
            summary_lines.append(f"Output Directory: {output_dir}")
            summary_lines.append(f"Mode: {self.current_mode.capitalize()}")
            summary_lines.append(f"Reference: {self.advanced_settings.get('reference_genome', 'GRCh38')}")
            summary_lines.append("")

            # サンプル情報
            if self.current_mode == "trio":
                data = self.trio_panel.get_data()
                summary_lines.append("--- Samples ---")
                summary_lines.append(f"Proband: {data['proband']['id']}")
                summary_lines.append(f"Father: {data['father']['id']}")
                summary_lines.append(f"Mother: {data['mother']['id']}")
            else:
                data = self.singleton_panel.get_data()
                summary_lines.append("--- Sample ---")
                summary_lines.append(f"Sample: {data['sample']['id']}")
            summary_lines.append("")

            # 設定情報
            summary_lines.append("--- Settings ---")
            s = self.advanced_settings
            summary_lines.append(f"Preset: {self.current_preset}")
            summary_lines.append(f"VEP Annotation: {s.get('vep_annotation_preset', 'COMPREHENSIVE')}")
            summary_lines.append(f"DeepVariant: {s.get('run_deepvariant', True)}")
            summary_lines.append(f"GATK: {s.get('run_gatk', True)}")
            summary_lines.append(f"AF Filter: {s.get('parse_af_max', 0.01) * 100:.1f}%")
            summary_lines.append("")

            # JSON サマリーがあれば読み込み
            json_summary_path = os.path.join(summary_dir, "pipeline_summary.json")
            if os.path.exists(json_summary_path):
                summary_lines.append("--- Pipeline Results (from JSON) ---")
                try:
                    with open(json_summary_path, 'r') as jf:
                        json_data = json.load(jf)
                        for key, value in json_data.items():
                            if isinstance(value, dict):
                                summary_lines.append(f"{key}:")
                                for k, v in value.items():
                                    summary_lines.append(f"  {k}: {v}")
                            else:
                                summary_lines.append(f"{key}: {value}")
                except Exception as e:
                    summary_lines.append(f"(JSON読み込みエラー: {e})")
                summary_lines.append("")

            # 出力ファイル一覧
            summary_lines.append("--- Output Files ---")
            excel_dir = os.path.join(output_dir, "excel")
            if os.path.exists(excel_dir):
                excel_files = glob_module.glob(os.path.join(excel_dir, "*.xlsx"))
                summary_lines.append(f"Excel files: {len(excel_files)}")
                for f in sorted(excel_files)[:10]:
                    summary_lines.append(f"  - {os.path.basename(f)}")
                if len(excel_files) > 10:
                    summary_lines.append(f"  ... and {len(excel_files) - 10} more")

            summary_lines.append("")
            summary_lines.append("=" * 70)

            with open(summary_file, 'w', encoding='utf-8') as f:
                f.write('\n'.join(summary_lines))
            self.log(f"[AUTO-SAVE] サマリーを保存: {summary_file}")

        except Exception as e:
            self.log(f"[ERROR] サマリーの自動保存に失敗: {str(e)}")

    def save_summary_txt(self):
        """サマリー結果をTXTファイルに保存"""
        import json
        import glob as glob_module

        output_dir = self.output_dir_edit.text().strip()
        default_filename = f"pipeline_summary_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"

        if output_dir and os.path.exists(output_dir):
            default_path = os.path.join(output_dir, "summary", default_filename)
        else:
            default_path = os.path.join("/data", default_filename)

        dialog = QFileDialog(self, "Save Summary (TXT)", default_path)
        dialog.setNameFilter("Text files (*.txt);;All files (*)")
        dialog.setAcceptMode(QFileDialog.AcceptSave)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        file_path = None
        if dialog.exec_():
            files = dialog.selectedFiles()
            file_path = files[0] if files else None
        if not file_path:
            return

        try:
            lines = []
            lines.append("=" * 80)
            lines.append("  NGS PIPELINE ANALYSIS SUMMARY")
            lines.append("=" * 80)
            lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
            lines.append(f"Output Directory: {output_dir}")
            lines.append("")

            # パイプライン情報
            summary_file = os.path.join(output_dir, "summary", "pipeline_summary.json") if output_dir else ""
            if summary_file and os.path.exists(summary_file):
                with open(summary_file, 'r') as f:
                    summary = json.load(f)

                # タイミング情報
                timing = summary.get('timing', {})
                lines.append("-" * 40)
                lines.append("TIMING INFORMATION")
                lines.append("-" * 40)
                lines.append(f"  Start Time:  {timing.get('start_time', 'N/A')}")
                lines.append(f"  End Time:    {timing.get('end_time', 'N/A')}")
                lines.append(f"  Elapsed:     {timing.get('elapsed_formatted', 'N/A')}")
                lines.append("")

                # バリアント統計
                stats = summary.get('variant_stats', {})
                dv = stats.get('deepvariant', {})
                gatk = stats.get('gatk', {})

                lines.append("-" * 40)
                lines.append("VARIANT STATISTICS")
                lines.append("-" * 40)
                lines.append(f"{'Stage':<30} {'DeepVariant':>12} {'GATK':>12}")
                lines.append("-" * 55)
                lines.append(f"{'Raw Variants':<30} {dv.get('raw_variants', 0):>12,} {gatk.get('raw_variants', 0):>12,}")
                lines.append(f"{'VEP Annotated':<30} {dv.get('vep_annotated', 0):>12,} {gatk.get('vep_annotated', 0):>12,}")
                lines.append(f"{'AF Filtered (gnomAD < 1%)':<30} {dv.get('af_filtered', 0):>12,} {gatk.get('af_filtered', 0):>12,}")
                lines.append(f"{'HIGH Impact':<30} {dv.get('high_impact', 0):>12,} {gatk.get('high_impact', 0):>12,}")
                lines.append("")

                # その他の解析
                lines.append("-" * 40)
                lines.append("OTHER ANALYSES")
                lines.append("-" * 40)
                lines.append(f"  CNV Calls:              {stats.get('cnv_calls', 0)}")
                lines.append(f"  ExpansionHunter Loci:   {stats.get('expansion_hunter_loci', 0)}")
                lines.append("")

            # Exomiser TOP5
            if output_dir:
                lines.append("-" * 40)
                lines.append("EXOMISER TOP5 GENES")
                lines.append("-" * 40)
                for caller in ['deepvariant', 'gatk']:
                    exomiser_dir = os.path.join(output_dir, caller, 'exomiser')
                    genes_files = glob_module.glob(os.path.join(exomiser_dir, '*_exomiser.genes.tsv'))
                    if genes_files:
                        lines.append(f"\n  [{caller.upper()}]")
                        try:
                            with open(genes_files[0], 'r') as f:
                                gene_lines = f.readlines()
                            if len(gene_lines) > 1:
                                header = gene_lines[0].strip().split('\t')
                                gene_idx = header.index('GENE_SYMBOL') if 'GENE_SYMBOL' in header else -1
                                score_idx = header.index('EXOMISER_GENE_COMBINED_SCORE') if 'EXOMISER_GENE_COMBINED_SCORE' in header else -1
                                for line in gene_lines[1:6]:
                                    cols = line.strip().split('\t')
                                    if gene_idx >= 0 and score_idx >= 0 and len(cols) > max(gene_idx, score_idx):
                                        gene = cols[gene_idx]
                                        score = cols[score_idx]
                                        lines.append(f"    {gene}: Score={score}")
                        except Exception as e:
                            lines.append(f"    Error: {str(e)}")
                lines.append("")

                # ClinVar P/LP変異
                lines.append("-" * 40)
                lines.append("CLINVAR P/LP VARIANTS")
                lines.append("-" * 40)
                for caller in ['deepvariant', 'gatk']:
                    vcf_files = glob_module.glob(os.path.join(output_dir, caller, '*.af_filtered.vcf.gz'))
                    if vcf_files:
                        lines.append(f"\n  [{caller.upper()}]")
                        try:
                            import subprocess
                            result = subprocess.run(
                                ['bcftools', 'query', '-f', '%CHROM:%POS %REF>%ALT %INFO/SYMBOL %INFO/clinvar_clnsig\n', vcf_files[0]],
                                capture_output=True, text=True, timeout=30
                            )
                            count = 0
                            for line in result.stdout.strip().split('\n'):
                                if 'athogenic' in line and 'conflicting' not in line.lower():
                                    lines.append(f"    {line.strip()}")
                                    count += 1
                                    if count >= 10:
                                        break
                            if count == 0:
                                lines.append("    No P/LP variants found")
                        except Exception as e:
                            lines.append(f"    Error: {str(e)}")
                lines.append("")

                # 生成ファイル一覧
                lines.append("-" * 40)
                lines.append("GENERATED FILES")
                lines.append("-" * 40)
                file_types = {
                    "VCF Files": glob_module.glob(os.path.join(output_dir, "**", "*.vcf.gz"), recursive=True),
                    "Excel Reports": glob_module.glob(os.path.join(output_dir, "**", "*.xlsx"), recursive=True),
                    "HTML Reports": glob_module.glob(os.path.join(output_dir, "**", "*.html"), recursive=True),
                    "BAM Files": glob_module.glob(os.path.join(output_dir, "**", "*.bam"), recursive=True),
                }
                for file_type, files in file_types.items():
                    if files:
                        lines.append(f"\n  {file_type} ({len(files)}):")
                        for f in sorted(files)[:15]:
                            rel_path = os.path.relpath(f, output_dir)
                            try:
                                size = os.path.getsize(f)
                                size_str = self._format_file_size(size)
                            except Exception:
                                size_str = "N/A"
                            lines.append(f"    - {rel_path} ({size_str})")
                        if len(files) > 15:
                            lines.append(f"    ... and {len(files) - 15} more files")

            lines.append("")
            lines.append("=" * 80)
            lines.append("  END OF SUMMARY")
            lines.append("=" * 80)

            # ファイルに書き込み
            with open(file_path, 'w', encoding='utf-8') as f:
                f.write('\n'.join(lines))

            self.statusBar().showMessage(f"Summary saved: {file_path}")
            QMessageBox.information(self, "保存完了", f"サマリーを保存しました:\n{file_path}")

        except Exception as e:
            QMessageBox.critical(self, "エラー", f"サマリーの保存に失敗しました:\n{str(e)}")

    def open_html_summary(self):
        """HTMLレポートをブラウザで開く（index.html優先）"""
        import subprocess

        output_dir = self.output_dir_edit.text().strip()
        index_html = os.path.join(output_dir, "index.html")
        html_summary = os.path.join(output_dir, "summary", "pipeline_summary.html")

        # index.htmlがあればそれを開く（Trio/Singleton専用レポート）
        if os.path.exists(index_html):
            try:
                subprocess.run(['xdg-open', index_html])
                self.statusBar().showMessage(f"Opened report: {index_html}")
            except Exception as e:
                QMessageBox.critical(self, "エラー", f"レポートを開けませんでした:\n{str(e)}")
        elif os.path.exists(html_summary):
            try:
                subprocess.run(['xdg-open', html_summary])
                self.statusBar().showMessage(f"Opened HTML summary: {html_summary}")
            except Exception as e:
                QMessageBox.critical(self, "エラー", f"HTMLサマリーを開けませんでした:\n{str(e)}")
        else:
            QMessageBox.warning(
                self, "HTMLレポート",
                f"レポートファイルが見つかりませんでした。\n\n"
                f"パイプライン完了後に生成されます。\n"
                f"検索パス:\n  {index_html}\n  {html_summary}"
            )

    def save_config(self):
        """設定をファイルに保存"""
        start_dir = os.path.expanduser("~/NGS")
        default_filename = f"{self.current_mode}_gui_config.txt"
        dialog = QFileDialog(self, "Save Configuration", os.path.join(start_dir, default_filename))
        dialog.setNameFilter("Config files (*.txt);;All files (*)")
        dialog.setAcceptMode(QFileDialog.AcceptSave)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        file_path = None
        if dialog.exec_():
            files = dialog.selectedFiles()
            file_path = files[0] if files else None
        if file_path:
            try:
                self.generate_config_to_file(file_path)
                QMessageBox.information(self, "Saved", f"Configuration saved to:\n{file_path}")
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to save: {str(e)}")

    def generate_config_to_file(self, file_path):
        """設定をファイルに書き込み"""
        with open(file_path, 'w') as f:
            f.write(f"MODE\t{self.current_mode}\n")

            if self.current_mode == "trio":
                data = self.trio_panel.get_data()
                proband = data['proband']
                father = data['father']
                mother = data['mother']
                f.write(f"PROBAND_ID\t{proband['id']}\t{proband['r1']}\t{proband['r2']}\n")
                f.write(f"FATHER_ID\t{father['id']}\t{father['r1']}\t{father['r2']}\n")
                f.write(f"MOTHER_ID\t{mother['id']}\t{mother['r1']}\t{mother['r2']}\n")
                ped_file = self.ped_file_edit.text().strip()
                if ped_file:
                    f.write(f"PED_FILE\t{ped_file}\n")
            else:
                data = self.singleton_panel.get_data()
                sample = data['sample']
                f.write(f"SAMPLE_ID\t{sample['id']}\t{sample['r1']}\t{sample['r2']}\n")

            f.write(f"OUTPUT_DIR\t{self.output_dir_edit.text()}\n")

            hpo_terms = self.hpo_edit.text().strip()
            if hpo_terms:
                f.write(f"HPO_TERMS\t{hpo_terms}\n")

    def load_config(self):
        """設定ファイルを読み込み"""
        start_dir = os.path.expanduser("~/NGS")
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
                if line.startswith('#') or not line.strip():
                    continue

                parts = line.strip().split('\t')
                key = parts[0]

                if key == 'MODE' and len(parts) >= 2:
                    if parts[1] == 'trio':
                        self.mode_tab_widget.setCurrentIndex(0)
                    else:
                        self.mode_tab_widget.setCurrentIndex(1)

                elif key == 'PROBAND_ID' and len(parts) >= 4:
                    self.trio_panel.proband_widget.id_edit.setText(parts[1])
                    self.trio_panel.proband_widget.r1_edit.setText(parts[2])
                    self.trio_panel.proband_widget.r2_edit.setText(parts[3])
                elif key == 'FATHER_ID' and len(parts) >= 4:
                    self.trio_panel.father_widget.id_edit.setText(parts[1])
                    self.trio_panel.father_widget.r1_edit.setText(parts[2])
                    self.trio_panel.father_widget.r2_edit.setText(parts[3])
                elif key == 'MOTHER_ID' and len(parts) >= 4:
                    self.trio_panel.mother_widget.id_edit.setText(parts[1])
                    self.trio_panel.mother_widget.r1_edit.setText(parts[2])
                    self.trio_panel.mother_widget.r2_edit.setText(parts[3])
                elif key == 'SAMPLE_ID' and len(parts) >= 4:
                    self.singleton_panel.sample_widget.id_edit.setText(parts[1])
                    self.singleton_panel.sample_widget.r1_edit.setText(parts[2])
                    self.singleton_panel.sample_widget.r2_edit.setText(parts[3])
                elif key == 'OUTPUT_DIR' and len(parts) >= 2:
                    self.output_dir_edit.setText(parts[1])
                elif key == 'PED_FILE' and len(parts) >= 2:
                    self.ped_file_edit.setText(parts[1])
                elif key == 'HPO_TERMS' and len(parts) >= 2:
                    self.hpo_edit.setText(parts[1])

    def on_preset_changed(self, index):
        """プリセット変更時の処理"""
        preset_keys = ["minimal", "standard", "comprehensive", "clinical_minimal", "custom"]
        preset_descs = [
            "時間優先。QCスキップ、DeepVariantのみ。VEP 20フィールド",
            "時間と精度のバランス。主要ツール使用。VEP 130フィールド",
            "精度重視。全QCと両バリアントコーラー。VEP 650+フィールド",
            "臨床必須のみ。DV + VEP + ClinVar P/LP + ACMG SF + Slivar",
            "すべての設定を自由に調整"
        ]

        if index < len(preset_keys):
            self.current_preset = preset_keys[index]
            self.preset_desc_label.setText(preset_descs[index])

            if self.current_preset != "custom":
                self.advanced_settings = PRESETS[self.current_preset]["settings"].copy()
                self.apply_preset_to_ui()
                self.update_settings_summary()  # サマリーを更新

            self.log(f"プリセット変更: {PRESETS[self.current_preset]['name']}")

    def on_reference_changed(self, index):
        """リファレンスゲノム変更時の処理"""
        ref_descs = [
            "標準的な国際リファレンス。多くのデータベースと互換性あり",
            "日本人集団に最適化。難読領域(T2T)対応、GRCh38エラー修正済み"
        ]
        ref_names = ["GRCh38", "JG3.0.0"]

        if index < len(ref_descs):
            self.ref_desc_label.setText(ref_descs[index])
            self.advanced_settings["reference_genome"] = ref_names[index]
            self.update_settings_summary()
            self.log(f"リファレンスゲノム変更: {ref_names[index]}")

    def get_selected_reference(self):
        """選択されたリファレンスゲノムを取得"""
        return self.advanced_settings.get("reference_genome", "GRCh38")

    def apply_preset_to_ui(self):
        """プリセット設定をUIに反映 (設定サマリーのみ更新)"""
        # 設定サマリーは update_settings_summary() で更新される
        pass

    def get_vep_preset_value(self):
        """詳細設定からVEPプリセット値を取得"""
        return self.advanced_settings.get("vep_annotation_preset", "COMPREHENSIVE")

    def open_advanced_settings(self):
        """詳細設定ダイアログを開く"""
        dialog = PipelineSettingsGUI(self)
        dialog.current_settings = self.advanced_settings.copy()
        dialog.current_preset = self.current_preset
        dialog.apply_settings_to_ui()
        dialog.update_current_label()

        # カード選択状態を更新
        for key, card in dialog.preset_cards.items():
            card.set_selected(key == self.current_preset)

        dialog.settings_changed.connect(self.on_advanced_settings_changed)
        dialog.exec_()

    def show_skip_steps_help(self):
        """スキップステップのヘルプダイアログを表示（横長・大きい文字）"""
        dialog = QDialog(self)
        dialog.setWindowTitle("⏭ Skip Steps ヘルプ")
        dialog.setMinimumSize(1300, 750)
        dialog.setStyleSheet("background-color: #fafafa;")

        layout = QVBoxLayout(dialog)
        layout.setSpacing(20)

        # タイトル（大きく）
        title = QLabel("⏭ スキップ可能なステップ一覧")
        title.setFont(QFont("Arial", 32, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #2c3e50; padding: 15px;")
        layout.addWidget(title)

        # 横並びコンテナ
        cards_layout = QHBoxLayout()
        cards_layout.setSpacing(20)

        # Step 1: QC
        qc_card = QFrame()
        qc_card.setStyleSheet("""
            QFrame {
                background-color: white;
                border: 3px solid #3498db;
                border-radius: 15px;
                padding: 15px;
            }
        """)
        qc_layout = QVBoxLayout(qc_card)
        qc_title = QLabel("📈 Step 1: QC & 前処理")
        qc_title.setStyleSheet("font-size: 24px; font-weight: bold; color: #3498db;")
        qc_layout.addWidget(qc_title)
        qc_items = [
            ("1a", "fastp", "アダプター除去"),
            ("1b", "FastQC", "品質レポート"),
            ("1c", "MultiQC", "統合レポート"),
        ]
        for code, tool, desc in qc_items:
            item = QLabel(f"<b style='color:#e74c3c; font-size:22px;'>{code}</b> : <b>{tool}</b> - {desc}")
            item.setStyleSheet("font-size: 20px; padding: 8px;")
            qc_layout.addWidget(item)
        qc_layout.addStretch()
        cards_layout.addWidget(qc_card)

        # Step 2: Alignment
        align_card = QFrame()
        align_card.setStyleSheet("""
            QFrame {
                background-color: white;
                border: 3px solid #9b59b6;
                border-radius: 15px;
                padding: 15px;
            }
        """)
        align_layout = QVBoxLayout(align_card)
        align_title = QLabel("🧪 Step 2: アライメント")
        align_title.setStyleSheet("font-size: 24px; font-weight: bold; color: #9b59b6;")
        align_layout.addWidget(align_title)
        align_item = QLabel("<b style='color:#e74c3c; font-size:22px;'>2</b> : <b>Parabricks fq2bam</b><br>    GPU高速アライメント")
        align_item.setStyleSheet("font-size: 20px; padding: 8px;")
        align_layout.addWidget(align_item)
        align_layout.addStretch()
        cards_layout.addWidget(align_card)

        # Step 3: Variant Calling
        vc_card = QFrame()
        vc_card.setStyleSheet("""
            QFrame {
                background-color: white;
                border: 3px solid #e74c3c;
                border-radius: 15px;
                padding: 15px;
            }
        """)
        vc_layout = QVBoxLayout(vc_card)
        vc_title = QLabel("🎯 Step 3: 変異検出")
        vc_title.setStyleSheet("font-size: 24px; font-weight: bold; color: #e74c3c;")
        vc_layout.addWidget(vc_title)
        vc_items = [
            ("3a", "DeepVariant", "Deep Learning"),
            ("3b", "GATK HC", "従来型"),
        ]
        for code, tool, desc in vc_items:
            item = QLabel(f"<b style='color:#e74c3c; font-size:22px;'>{code}</b> : <b>{tool}</b> - {desc}")
            item.setStyleSheet("font-size: 20px; padding: 8px;")
            vc_layout.addWidget(item)
        vc_layout.addStretch()
        cards_layout.addWidget(vc_card)

        # Step 4-7: 後処理
        post_card = QFrame()
        post_card.setStyleSheet("""
            QFrame {
                background-color: white;
                border: 3px solid #e67e22;
                border-radius: 15px;
                padding: 15px;
            }
        """)
        post_layout = QVBoxLayout(post_card)
        post_title = QLabel("🔗 Step 4-7: 後処理")
        post_title.setStyleSheet("font-size: 24px; font-weight: bold; color: #e67e22;")
        post_layout.addWidget(post_title)
        post_items = [
            ("4", "GLnexus/GATK", "Joint Genotyping"),
            ("5", "VEP", "アノテーション"),
            ("6", "Exomiser", "遺伝子優先順位"),
            ("7", "CNVkit", "CNV解析"),
        ]
        for code, tool, desc in post_items:
            item = QLabel(f"<b style='color:#e74c3c; font-size:22px;'>{code}</b> : <b>{tool}</b> - {desc}")
            item.setStyleSheet("font-size: 20px; padding: 8px;")
            post_layout.addWidget(item)
        post_layout.addStretch()
        cards_layout.addWidget(post_card)

        layout.addLayout(cards_layout)

        # 使用例（大きく）
        example_frame = QFrame()
        example_frame.setStyleSheet("""
            QFrame {
                background-color: #ecf0f1;
                border-radius: 12px;
                padding: 20px;
            }
        """)
        example_layout = QHBoxLayout(example_frame)
        example_label = QLabel("💡 <b>使用例:</b>")
        example_label.setStyleSheet("font-size: 22px;")
        example_layout.addWidget(example_label)
        examples = [
            ("1a,1b,1c", "QCをスキップ"),
            ("3b", "GATKのみスキップ"),
            ("6,7", "Exomiser+CNVをスキップ"),
        ]
        for code, desc in examples:
            ex = QLabel(f"<code style='background:#fff;padding:8px;font-size:20px;'>{code}</code> = {desc}")
            ex.setStyleSheet("font-size: 20px; margin-left: 25px;")
            example_layout.addWidget(ex)
        example_layout.addStretch()
        layout.addWidget(example_frame)

        # 閉じるボタン
        close_btn = QPushButton("閉じる")
        close_btn.setStyleSheet("""
            QPushButton {
                background-color: #3498db;
                color: white;
                padding: 10px 30px;
                border-radius: 5px;
                font-size: 14px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #2980b9;
            }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        close_btn.clicked.connect(dialog.accept)
        layout.addWidget(close_btn, alignment=Qt.AlignCenter)

        dialog.exec_()

    def on_advanced_settings_changed(self, settings):
        """詳細設定が変更された時"""
        self.advanced_settings = settings
        self.current_preset = "custom"
        self.preset_combo.setCurrentIndex(4)  # カスタム
        self.apply_preset_to_ui()
        self.update_settings_summary()  # サマリーを更新
        self._update_engine_label()  # エンジンラベル更新
        self.log("詳細設定が適用されました")

    def update_settings_summary(self):
        """設定サマリーラベルを更新"""
        s = self.advanced_settings

        # Reference Genome
        ref_genome = s.get("reference_genome", "GRCh38")
        self.summary_ref_label.setText(ref_genome)
        if ref_genome == "JG3.0.0":
            self.summary_ref_label.setStyleSheet("color: #e74c3c; font-weight: bold;")  # 赤色で強調
        else:
            self.summary_ref_label.setStyleSheet("color: #1a8535; font-weight: bold;")  # 緑色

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

        # AF Column
        self.summary_af_column_label.setText(s.get("af_filter_column", "MAX_AF"))

        # AF Filter
        af_max = s.get("parse_af_max", 0.01)
        self.summary_af_label.setText(f"{af_max * 100:.1f}%")

        # VEP Buffer Size
        vep_buffer = s.get("vep_buffer_size", 50000)
        self.summary_vep_buffer_label.setText(str(vep_buffer))

        # Excel Outputs Count and Details
        excel_outputs = []
        excel_file_details = {
            "excel_vep_full": ("VEP Full", "{sample}_vep_full.xlsx"),
            "excel_af_filtered": ("AF Filtered", "{sample}_af_filtered.xlsx"),
            "excel_slivar": ("Slivar", "{sample}_slivar.xlsx"),
            "excel_high_impact": ("HIGH Impact", "{sample}_high_impact.xlsx"),
            "excel_clinvar_plp": ("ClinVar P/LP", "{sample}_clinvar_plp.xlsx"),
            "excel_hgmd_dm": ("HGMD DM", "{sample}_hgmd_dm.xlsx"),
            "excel_alphamissense": ("AlphaMissense", "{sample}_alphamissense.xlsx"),
            "excel_spliceai": ("SpliceAI", "{sample}_spliceai.xlsx"),
            "excel_revel": ("REVEL", "{sample}_revel.xlsx"),
            "excel_cadd": ("CADD", "{sample}_cadd.xlsx"),
            "excel_popeve": ("popEVE", "{sample}_popeve.xlsx"),
        }
        for key, (name, filename) in excel_file_details.items():
            default = False if key == "excel_popeve" else True
            if s.get(key, default):
                excel_outputs.append(name)

        excel_count = len(excel_outputs)
        self.summary_excel_label.setText(f"{excel_count}種類")

        # Excel出力詳細を表示
        if excel_outputs:
            details_text = ", ".join(excel_outputs[:6])
            if len(excel_outputs) > 6:
                details_text += f" +{len(excel_outputs) - 6}"
            self.summary_excel_details_label.setText(details_text)
        else:
            self.summary_excel_details_label.setText("なし")

        # 拡張解析モジュール
        modules = []
        if s.get("run_cnvkit", True):
            modules.append("CNVkit")
        if s.get("run_gatk_gcnv", True):
            modules.append("GATK gCNV")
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
        self.summary_modules_label.setText(", ".join(modules) if modules else "なし")

    def show_pipeline_flow(self):
        """パイプラインフローダイアログを表示"""
        dialog = PipelineFlowDialog(mode=self.current_mode, parent=self)
        dialog.exec_()

    def scan_hardware(self):
        """ハードウェア情報をスキャンして表示 (detect_hardware.sh --json を使用)"""
        import platform
        import shutil
        import json as _json

        self.log("🔃 ハードウェアスキャンを開始...")
        self.statusBar().showMessage("Scanning hardware...")

        hw_info = {}
        self._hw_recommended = {}  # detect_hardware.sh の推奨設定を保持

        # detect_hardware.sh を呼び出し
        detect_script = os.path.join(
            os.path.dirname(os.path.abspath(__file__)),
            '..', '..', 'nextflow', 'bin', 'detect_hardware.sh'
        )
        detect_script = os.path.normpath(detect_script)

        if os.path.isfile(detect_script):
            try:
                result = subprocess.run(
                    [detect_script, '--json'],
                    capture_output=True, text=True, timeout=15
                )
                if result.returncode == 0:
                    data = _json.loads(result.stdout)
                    hw = data.get('hardware', {})
                    rec = data.get('recommended', {})
                    self._hw_recommended = rec

                    # Hardware info
                    cpu_model = hw.get('cpu_model', 'Unknown')
                    cpu_cores = hw.get('cpu_cores', os.cpu_count() or 1)
                    mem_gb = hw.get('memory_gb', 0)
                    gpu_name = hw.get('gpu_name', 'none')
                    gpu_available = hw.get('gpu_available', False)
                    gpu_mem_mb = hw.get('gpu_memory_mb', 0)
                    disk_path = hw.get('best_disk_path', '/')
                    disk_avail = hw.get('best_disk_avail_gb', 0)

                    hw_info['cpu'] = f"{cpu_model} ({cpu_cores} cores)"
                    hw_info['ram'] = f"{mem_gb} GB"
                    hw_info['gpu_mem'] = gpu_mem_mb / 1024 if gpu_mem_mb else 0

                    # Labels
                    self.hw_cpu_label.setText(f"🖥️ CPU: {hw_info['cpu']}")
                    self.hw_cpu_label.setStyleSheet("font-size: 14px; padding: 5px; color: #000000;")

                    self.hw_ram_label.setText(f"💾 RAM: {mem_gb} GB")
                    color = '#1a8535' if mem_gb >= 64 else '#f39c12' if mem_gb >= 32 else '#e74c3c'
                    self.hw_ram_label.setStyleSheet(f"font-size: 13px; padding: 5px; color: {color};")

                    if gpu_available:
                        gpu_mem_gb = gpu_mem_mb / 1024
                        hw_info['gpu'] = f"{gpu_name} ({gpu_mem_gb:.0f} GB)"
                        self.hw_gpu_label.setText(f"🎮 GPU: {hw_info['gpu']}")
                        self.hw_gpu_label.setStyleSheet("font-size: 13px; padding: 5px; color: #1a8535;")
                    else:
                        hw_info['gpu'] = "Not detected"
                        self.hw_gpu_label.setText("🎮 GPU: Not detected (CPU mode)")
                        self.hw_gpu_label.setStyleSheet("font-size: 13px; padding: 5px; color: #f39c12;")

                    hw_info['storage'] = f"{disk_avail} GB free ({disk_path})"
                    self.hw_storage_label.setText(f"💿 Storage: {hw_info['storage']}")
                    s_color = '#1a8535' if disk_avail >= 500 else '#f39c12' if disk_avail >= 100 else '#e74c3c'
                    self.hw_storage_label.setStyleSheet(f"font-size: 13px; padding: 5px; color: {s_color};")

                    self.log(f"✔ detect_hardware.sh: tier={rec.get('tier', '?')}, "
                             f"cpus={rec.get('max_cpus')}, mem={rec.get('max_memory_gb')}GB, "
                             f"gpu_gatk={rec.get('use_gpu_gatk')}")
            except Exception as e:
                self.log(f"⚠ detect_hardware.sh 実行エラー: {e} — フォールバック検出を使用")
                self._scan_hardware_fallback(hw_info)
        else:
            self.log("⚠ detect_hardware.sh が見つかりません — フォールバック検出を使用")
            self._scan_hardware_fallback(hw_info)

        # CUDA情報
        try:
            result = subprocess.run(['nvidia-smi', '--query-gpu=driver_version', '--format=csv,noheader'],
                                    capture_output=True, text=True, timeout=5)
            if result.returncode == 0 and result.stdout.strip():
                driver_ver = result.stdout.strip().split('\n')[0]
                cuda_result = subprocess.run(['nvcc', '--version'], capture_output=True, text=True, timeout=5)
                if cuda_result.returncode == 0:
                    for line in cuda_result.stdout.split('\n'):
                        if 'release' in line.lower():
                            cuda_ver = line.split('release')[-1].split(',')[0].strip()
                            hw_info['cuda'] = f"CUDA {cuda_ver}, Driver {driver_ver}"
                            break
                else:
                    hw_info['cuda'] = f"Driver {driver_ver}"
                self.hw_cuda_label.setText(f"⚡ CUDA: {hw_info['cuda']}")
                self.hw_cuda_label.setStyleSheet("font-size: 13px; padding: 5px; color: #1a8535;")
            else:
                hw_info['cuda'] = "Not available"
                self.hw_cuda_label.setText("⚡ CUDA: Not available")
                self.hw_cuda_label.setStyleSheet("font-size: 13px; padding: 5px; color: #f39c12;")
        except Exception:
            hw_info['cuda'] = "Not available"
            self.hw_cuda_label.setText("⚡ CUDA: Not available")
            self.hw_cuda_label.setStyleSheet("font-size: 13px; padding: 5px; color: #f39c12;")

        # 推奨設定を生成
        self.hw_info = hw_info
        self.generate_recommended_settings(hw_info)

        self.log("✔ ハードウェアスキャン完了")
        self.statusBar().showMessage("Hardware scan completed", 3000)

    def _scan_hardware_fallback(self, hw_info):
        """detect_hardware.sh が使えない場合のフォールバック検出"""
        import shutil
        cpu_cores = os.cpu_count() or 4
        try:
            cpu_model = "Unknown"
            with open('/proc/cpuinfo', 'r') as f:
                for line in f:
                    if 'model name' in line:
                        cpu_model = line.split(':')[1].strip()
                        break
            hw_info['cpu'] = f"{cpu_model} ({cpu_cores} cores)"
        except Exception:
            hw_info['cpu'] = f"Unknown ({cpu_cores} cores)"
        self.hw_cpu_label.setText(f"🖥️ CPU: {hw_info['cpu']}")
        self.hw_cpu_label.setStyleSheet("font-size: 14px; padding: 5px; color: #000000;")

        try:
            with open('/proc/meminfo', 'r') as f:
                for line in f:
                    if 'MemTotal' in line:
                        mem_gb = int(line.split()[1]) / (1024 * 1024)
                        hw_info['ram'] = f"{mem_gb:.1f} GB"
                        break
        except Exception:
            mem_gb = 32
            hw_info['ram'] = "Unknown"
        self.hw_ram_label.setText(f"💾 RAM: {hw_info['ram']}")
        color = '#1a8535' if mem_gb >= 64 else '#f39c12' if mem_gb >= 32 else '#e74c3c'
        self.hw_ram_label.setStyleSheet(f"font-size: 13px; padding: 5px; color: {color};")

        try:
            result = subprocess.run(['nvidia-smi', '--query-gpu=name,memory.total', '--format=csv,noheader,nounits'],
                                    capture_output=True, text=True, timeout=5)
            if result.returncode == 0 and result.stdout.strip():
                gpu_name, gpu_mem = result.stdout.strip().split('\n')[0].split(',')
                gpu_mem_gb = int(gpu_mem.strip()) / 1024
                hw_info['gpu'] = f"{gpu_name.strip()} ({gpu_mem_gb:.0f} GB)"
                hw_info['gpu_mem'] = gpu_mem_gb
                self.hw_gpu_label.setText(f"🎮 GPU: {hw_info['gpu']}")
                self.hw_gpu_label.setStyleSheet("font-size: 13px; padding: 5px; color: #1a8535;")
            else:
                raise RuntimeError("no gpu")
        except Exception:
            hw_info['gpu'] = "Not detected"
            hw_info['gpu_mem'] = 0
            self.hw_gpu_label.setText("🎮 GPU: Not detected (CPU mode)")
            self.hw_gpu_label.setStyleSheet("font-size: 13px; padding: 5px; color: #f39c12;")

        try:
            total, used, free = shutil.disk_usage("/home")
            free_gb = free / (1024**3)
            hw_info['storage'] = f"{free_gb:.0f} GB free"
        except Exception:
            free_gb = 0
            hw_info['storage'] = "Unknown"
        self.hw_storage_label.setText(f"💿 Storage: {hw_info['storage']}")
        s_color = '#1a8535' if free_gb >= 500 else '#f39c12' if free_gb >= 100 else '#e74c3c'
        self.hw_storage_label.setStyleSheet(f"font-size: 13px; padding: 5px; color: {s_color};")

        # フォールバック推奨値を生成
        rec_cpus = max(cpu_cores * 80 // 100, 2)
        rec_mem = max(int(mem_gb * 85 // 100), 4)
        has_gpu = hw_info.get('gpu_mem', 0) > 0
        self._hw_recommended = {
            'tier': 'high' if rec_cpus >= 16 and rec_mem >= 96 else
                    'medium' if rec_cpus >= 8 and rec_mem >= 32 else
                    'low' if rec_cpus >= 4 and rec_mem >= 16 else 'minimal',
            'max_cpus': rec_cpus,
            'max_memory_gb': rec_mem,
            'vep_fork': min(max(rec_cpus * 60 // 100, 1), 20),
            'vep_buffer_size': 15000 if rec_mem >= 96 else 10000 if rec_mem >= 32 else 5000,
            'use_gpu_gatk': has_gpu and hw_info.get('gpu_mem', 0) >= 8,
            'run_promoterai': has_gpu and hw_info.get('gpu_mem', 0) >= 12,
            'run_sv_analysis': rec_cpus >= 8,
            'run_megane': rec_cpus >= 16 and rec_mem >= 96,
            'run_expansion_hunter': rec_cpus >= 8,
            'run_mosaic': rec_cpus >= 8,
            'run_mtdna': rec_cpus >= 4,
            'work_dir': './work',
        }

    def generate_recommended_settings(self, hw_info):
        """ハードウェア検出結果に基づいて推奨設定パネルを更新"""
        rec = getattr(self, '_hw_recommended', {})
        tier = rec.get('tier', 'unknown')
        cpu_cores = os.cpu_count() or 4
        has_gpu = 'gpu_mem' in hw_info and hw_info.get('gpu_mem', 0) > 0

        try:
            ram_gb = float(str(hw_info.get('ram', '32')).replace(' GB', ''))
        except Exception:
            ram_gb = 32

        # ── 自動最適化設定 (detect_hardware.sh の推奨) ──
        tier_labels = {
            'high': '🔥 High — 全解析有効',
            'medium': '⚡ Medium — 主要解析',
            'low': '💡 Low — 軽量解析',
            'minimal': '📝 Minimal — アノテーションのみ',
        }
        auto_lines = []
        auto_lines.append(f"【🤖 自動最適化 — {tier_labels.get(tier, tier)}】\n")
        auto_lines.append(f"• max_cpus     : {rec.get('max_cpus', '?')}")
        auto_lines.append(f"• max_memory   : {rec.get('max_memory_gb', '?')} GB")
        auto_lines.append(f"• vep_fork     : {rec.get('vep_fork', '?')}")
        auto_lines.append(f"• GPU GATK     : {'ON' if rec.get('use_gpu_gatk') else 'OFF'}")
        auto_lines.append(f"• SV解析       : {'ON' if rec.get('run_sv_analysis') else 'OFF'}")
        auto_lines.append(f"• MEGAnE       : {'ON' if rec.get('run_megane') else 'OFF'}")
        auto_lines.append(f"• Mosaic/mtDNA : {'ON' if rec.get('run_mosaic') else 'OFF'}")
        auto_lines.append(f"• PromoterAI   : {'ON' if rec.get('run_promoterai') else 'OFF'}")
        auto_lines.append(f"\nこのPCに最適化された設定です")

        self.fast_settings_text.setPlainText("\n".join(auto_lines))

        # ── 高速設定 ──
        fast_lines = []
        fast_lines.append("【⚡ 高速設定 - Maximum Performance】\n")
        fast_lines.append(f"• Threads: {cpu_cores} (全コア使用)")
        if has_gpu:
            fast_lines.append(f"• GPU Mode: Enabled (Parabricks)")
        else:
            fast_lines.append("• GPU Mode: Disabled (CPU fallback)")
        fast_lines.append(f"• Parallel Callers: Both (DeepVariant + GATK)")
        fast_lines.append(f"• Java Heap: {min(int(ram_gb * 0.6), 64)} GB")
        fast_lines.append(f"\n⚠ 注意: メモリ使用量が高くなります")

        self.normal_settings_text.setPlainText("\n".join(fast_lines))

        # 設定値を保存
        self.fast_preset = {
            'threads': rec.get('max_cpus', cpu_cores),
            'java_heap': min(int(ram_gb * 0.6), 64),
            'gpu_enabled': rec.get('use_gpu_gatk', False),
            'parallel_callers': True,
            'skip_qc': False,
            'compression': 'low',
            # detect_hardware.sh 推奨値を保持
            '_hw_recommended': rec,
        }

        self.normal_preset = {
            'threads': max(cpu_cores // 2, 4),
            'java_heap': min(int(ram_gb * 0.4), 32),
            'gpu_enabled': has_gpu,
            'parallel_callers': False,
            'skip_qc': False,
            'compression': 'standard'
        }

    def apply_fast_settings(self):
        """高速設定を適用"""
        try:
            if not hasattr(self, 'fast_preset'):
                # fast_presetがまだない場合は、ハードウェアスキャンを実行
                self.scan_hardware()
                if not hasattr(self, 'fast_preset'):
                    return  # それでもない場合は何もしない

            # detect_hardware.sh 推奨値を advanced_settings に適用
            rec = self.fast_preset.get('_hw_recommended', {})
            if not rec:
                rec = getattr(self, '_hw_recommended', {})

            self.current_preset = "custom"

            if not hasattr(self, 'advanced_settings'):
                self.advanced_settings = {}

            # Nextflow リソース設定
            if rec.get('max_cpus'):
                self.advanced_settings['nf_max_cpus'] = rec['max_cpus']
            if rec.get('max_memory_gb'):
                self.advanced_settings['nf_max_memory'] = rec['max_memory_gb']
            if rec.get('vep_fork'):
                self.advanced_settings['vep_fork'] = rec['vep_fork']
            if rec.get('vep_buffer_size'):
                self.advanced_settings['vep_buffer_size'] = rec['vep_buffer_size']
            if rec.get('work_dir'):
                self.advanced_settings['nf_work_dir'] = rec['work_dir']

            # GPU設定
            self.advanced_settings['gpu_enabled'] = rec.get('use_gpu_gatk', False)
            self.advanced_settings['use_gpu_gatk'] = rec.get('use_gpu_gatk', False)
            self.advanced_settings['run_promoterai'] = rec.get('run_promoterai', False)

            # プロファイル更新 (GPU有無)
            profiles = self.advanced_settings.get('nf_profiles', ['conda', 'local'])
            if rec.get('use_gpu_gatk') and 'gpu' not in profiles:
                profiles.append('gpu')
            elif not rec.get('use_gpu_gatk') and 'gpu' in profiles:
                profiles.remove('gpu')
            self.advanced_settings['nf_profiles'] = profiles

            # 解析ON/OFF
            self.advanced_settings['run_sv_analysis'] = rec.get('run_sv_analysis', False)
            self.advanced_settings['run_megane'] = rec.get('run_megane', False)
            self.advanced_settings['run_expansion_hunter'] = rec.get('run_expansion_hunter', False)
            self.advanced_settings['run_mosaic'] = rec.get('run_mosaic', False)
            self.advanced_settings['run_mtdna'] = rec.get('run_mtdna', False)

            # 旧プリセット互換
            self.advanced_settings['threads'] = rec.get('max_cpus', self.fast_preset['threads'])
            self.advanced_settings['java_heap'] = self.fast_preset['java_heap']

            tier = rec.get('tier', '?')
            self.log(f"🤖 自動最適化設定が適用されました (tier: {tier}):")
            self.log(f"   max_cpus: {rec.get('max_cpus')}  max_memory: {rec.get('max_memory_gb')}GB")
            self.log(f"   vep_fork: {rec.get('vep_fork')}  GPU GATK: {rec.get('use_gpu_gatk')}")
            self.log(f"   SV: {rec.get('run_sv_analysis')}  MEGAnE: {rec.get('run_megane')}  "
                     f"Mosaic: {rec.get('run_mosaic')}  mtDNA: {rec.get('run_mtdna')}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"設定適用エラー: {str(e)}")

    def browse_existing_file(self, line_edit, file_filter):
        """既存ファイルを参照"""
        start_dir = os.path.expanduser("~/NGS")
        if hasattr(self, 'output_dir_edit') and self.output_dir_edit.text():
            start_dir = self.output_dir_edit.text()
        elif line_edit.text():
            start_dir = os.path.dirname(line_edit.text())

        dialog = QFileDialog(self, "既存ファイルを選択", start_dir, file_filter)
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                line_edit.setText(files[0])
                self.update_skip_steps_preview()

    def auto_detect_existing_files(self):
        """出力ディレクトリから既存ファイルを自動検出"""
        output_dir = self.output_dir_edit.text().strip() if hasattr(self, 'output_dir_edit') else ""
        if not output_dir:
            QMessageBox.warning(self, "警告", "先に出力ディレクトリを指定してください。")
            return
        
        if not os.path.exists(output_dir):
            QMessageBox.warning(self, "警告", f"出力ディレクトリが存在しません:\n{output_dir}")
            return
        
        detected_count = 0
        
        # BAMファイルを検索
        bam_patterns = [
            os.path.join(output_dir, "bam", "*.bam"),
            os.path.join(output_dir, "**", "*.bam"),
        ]
        for pattern in bam_patterns:
            import glob
            bam_files = glob.glob(pattern, recursive=True)
            if bam_files:
                self.existing_bam_edit.setText(bam_files[0])
                detected_count += 1
                break
        
        # DeepVariant VCFを検索
        dv_patterns = [
            os.path.join(output_dir, "deepvariant", "vcf", "*.vcf.gz"),
            os.path.join(output_dir, "deepvariant", "**", "*.vcf.gz"),
        ]
        for pattern in dv_patterns:
            import glob
            dv_files = glob.glob(pattern, recursive=True)
            if dv_files:
                self.existing_dv_vcf_edit.setText(dv_files[0])
                detected_count += 1
                break
        
        # GATK VCFを検索
        gatk_patterns = [
            os.path.join(output_dir, "gatk", "vcf", "*.vcf.gz"),
            os.path.join(output_dir, "gatk", "**", "*.vcf.gz"),
        ]
        for pattern in gatk_patterns:
            import glob
            gatk_files = glob.glob(pattern, recursive=True)
            if gatk_files:
                self.existing_gatk_vcf_edit.setText(gatk_files[0])
                detected_count += 1
                break
        
        if detected_count > 0:
            QMessageBox.information(
                self,
                "自動検出完了",
                f"{detected_count}個の既存ファイルを検出しました。\n"
                "該当するステップが自動的にスキップされます。"
            )
        else:
            QMessageBox.information(
                self,
                "検出結果",
                "既存ファイルが見つかりませんでした。\n"
                "すべてのステップが実行されます。"
            )
        
        self.update_skip_steps_preview()

    def update_skip_steps_preview(self):
        """スキップされるステップのプレビューを更新"""
        if not hasattr(self, 'skip_steps_preview'):
            return  # まだ初期化されていない場合は何もしない
        
        skip_list = []
        
        if hasattr(self, 'existing_bam_edit') and self.existing_bam_edit.text().strip():
            bam_path = self.existing_bam_edit.text().strip()
            if os.path.exists(bam_path):
                skip_list.append("Step 2: BAM作成 (fq2bam)")
        
        if hasattr(self, 'existing_dv_vcf_edit') and self.existing_dv_vcf_edit.text().strip():
            dv_path = self.existing_dv_vcf_edit.text().strip()
            if os.path.exists(dv_path):
                skip_list.append("Step 3-DV: DeepVariant")
        
        if hasattr(self, 'existing_gatk_vcf_edit') and self.existing_gatk_vcf_edit.text().strip():
            gatk_path = self.existing_gatk_vcf_edit.text().strip()
            if os.path.exists(gatk_path):
                skip_list.append("Step 3-GATK: GATK HaplotypeCaller")
        
        if skip_list:
            self.skip_steps_preview.setText(
                f"⏭ 以下のステップがスキップされます:\n" + "\n".join(f"  • {step}" for step in skip_list)
            )
            self.skip_steps_preview.show()
        else:
            self.skip_steps_preview.setText("")
            self.skip_steps_preview.hide()

    def apply_normal_settings(self):
        """通常設定を適用"""
        try:
            if not hasattr(self, 'normal_preset'):
                QMessageBox.warning(self, "Error", "ハードウェアスキャンを先に実行してください")
                return

            # プリセットをカスタムに
            self.current_preset = "custom"

            # 詳細設定を更新
            if not hasattr(self, 'advanced_settings'):
                self.advanced_settings = {}
            self.advanced_settings['threads'] = self.normal_preset['threads']
            self.advanced_settings['java_heap'] = self.normal_preset['java_heap']
            self.advanced_settings['gpu_enabled'] = self.normal_preset['gpu_enabled']

            self.log(f"🔧 通常設定が適用されました:")
            self.log(f"   Threads: {self.normal_preset['threads']}")
            self.log(f"   Java Heap: {self.normal_preset['java_heap']} GB")
            self.log(f"   GPU: {'Enabled' if self.normal_preset['gpu_enabled'] else 'Disabled'}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"設定適用エラー: {str(e)}")

    def launch_igv_launcher(self):
        """IGVランチャーを起動"""
        import traceback

        try:
            IGVLauncher_class = None

            gui_dir = os.path.dirname(os.path.abspath(__file__))
            igv_launcher_path = os.path.join(gui_dir, "igv_launcher.py")

            if not os.path.exists(igv_launcher_path):
                QMessageBox.warning(
                    self,
                    "IGV Launcher Not Found",
                    f"IGV Launcherファイルが見つかりません:\n{igv_launcher_path}"
                )
                return

            try:
                if gui_dir not in sys.path:
                    sys.path.insert(0, gui_dir)
                from igv_launcher import IGVLauncher as IGVLauncher_class
            except ImportError as e:
                QMessageBox.warning(
                    self,
                    "IGV Launcher Not Available",
                    f"IGV Launcherモジュールのインポートに失敗しました:\n{str(e)}\n\n"
                    f"ファイルパス: {igv_launcher_path}\n"
                    "scripts/gui/igv_launcher.pyが存在することを確認してください。"
                )
                return
            except Exception as e:
                QMessageBox.warning(
                    self,
                    "IGV Launcher Not Available",
                    f"IGV Launcherモジュールの読み込み中にエラーが発生しました:\n{str(e)}"
                )
                return

            if IGVLauncher_class is None:
                QMessageBox.warning(
                    self,
                    "IGV Launcher Not Available",
                    "IGV Launcherクラスを読み込めませんでした。"
                )
                return

            launcher = IGVLauncher_class()

            # 出力ディレクトリが設定されている場合は自動設定
            try:
                if hasattr(self, 'output_dir_edit'):
                    output_dir = self.output_dir_edit.text()
                    if output_dir and os.path.exists(output_dir):
                        if hasattr(launcher, 'results_dir_edit'):
                            launcher.results_dir_edit.setText(output_dir)
                        if hasattr(launcher, 'results_dir'):
                            launcher.results_dir = output_dir
                        if hasattr(launcher, 'search_files'):
                            launcher.search_files()
            except (AttributeError, Exception):
                pass

            launcher.show()
            launcher.raise_()
            launcher.activateWindow()

        except Exception as e:
            error_msg = f"IGVランチャーの起動に失敗しました:\n{str(e)}\n\n"
            error_msg += f"詳細:\n{traceback.format_exc()}"
            QMessageBox.critical(
                self,
                "Error",
                error_msg
            )

    def show_about(self):
        """Aboutダイアログを表示"""
        QMessageBox.about(
            self,
            "About NGS Analysis Pipeline v6",
            """<h2>NGS Analysis Pipeline v6</h2>
            <p><b>Version:</b> 6.0 (Unified GUI with Hardware Optimization)</p>
            <p><b>Modes:</b></p>
            <ul>
                <li><b>Trio:</b> Proband + Father + Mother analysis<br>
                    (de novo, inheritance analysis with Slivar)</li>
                <li><b>Singleton:</b> Single sample analysis</li>
            </ul>
            <p><b>Core Features (Step 1-8):</b></p>
            <ul>
                <li>Dual variant callers (DeepVariant v1.6 & GATK 4.5)</li>
                <li>GPU-accelerated alignment (Parabricks)</li>
                <li>Comprehensive VEP 115 annotation (650+ fields)</li>
                <li>SpliceAI, dbNSFP 5.3.1a, HGMD Pro integration</li>
                <li>Exomiser prioritization (HPO-based)</li>
            </ul>
            <p><b>Advanced Modules (Step 9-13):</b></p>
            <ul>
                <li>GATK gCNV - High-precision CNV with Panel of Normals (2026: low-MAPQ artifact filter, orthogonal-confirm split, WES blind-spot tab, mappability-aware rebuilt PoN)</li>
                <li>ExpansionHunter v5 - Repeat expansion detection (60+ diseases)</li>
                <li>Mosaic Detection - Somatic mosaic variants (VAF 1-40%)</li>
                <li>mtDNA Analysis - Mitochondrial variants + heteroplasmy</li>
            </ul>
            <p><b>V6 New Features:</b></p>
            <ul>
                <li>Hardware auto-detection</li>
                <li>Recommended settings (High-Speed / Normal)</li>
                <li>Detailed Step 1-13 descriptions</li>
            </ul>
            <p><b>Output:</b> VCF, Excel, HTML reports</p>
            <p><b>Created:</b> 2025-2026</p>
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
    app.setStyle('Fusion')

    window = NGSPipelineGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
