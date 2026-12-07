#!/usr/bin/env python3
"""
NGS Pipeline Settings GUI - プリセット・詳細設定管理
=====================================================
高速バージョン、安定バージョン、カスタム設定を選択・調整できるGUI

機能:
- プリセット選択（高速/安定/バランス/カスタム）
- 詳細パラメータ調整
- 解析ツール選択（SV/CNV/リピート/ME）
- 設定のエクスポート/インポート

使用方法:
    python pipeline_settings_gui.py
    または
    既存のNGS GUIから呼び出し

作成日: 2025-01-06
"""

import sys
import os
import json
import subprocess
import platform
from pathlib import Path
from datetime import datetime

# psutilのインポート（オプション）
try:
    import psutil
    PSUTIL_AVAILABLE = True
except ImportError:
    PSUTIL_AVAILABLE = False

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QProgressBar, QMessageBox,
    QTabWidget, QGridLayout, QSpinBox, QDoubleSpinBox, QFrame,
    QSplitter, QStatusBar, QMenuBar, QAction, QScrollArea,
    QRadioButton, QButtonGroup, QStackedWidget, QSlider,
    QFormLayout, QListWidget, QListWidgetItem, QDialog,
    QDialogButtonBox, QToolButton
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QSize
from PyQt5.QtGui import QFont, QIcon, QPalette, QColor


#===============================================================================
#                           プリセット定義
#===============================================================================

PRESETS = {
    "minimal": {
        "name": "MINIMAL 高速モード",
        "description": "時間優先。DeepVariantのみ実行。VEP 20フィールド",
        "icon": "🚀",
        "color": "#e8a070",
        "settings": {
            # バリアントコーラー
            "run_deepvariant": True,
            "run_gatk": False,
            # QC設定
            "skip_fastqc": False,
            "skip_multiqc": False,
            # フィルタ設定（緩め）
            "min_dp": 8,
            "gq_strict": 15,
            "gq_loose": 8,
            "af_gnomad_max": 0.01,
            "ab_min": 0.20,
            "ab_max": 0.80,
            # GATK Hard Filter (Best Practices) - GATKパスのみ適用
            "run_gatk_hard_filter": True,
            "gatk_snp_qd": 2.0, "gatk_snp_fs": 60.0, "gatk_snp_sor": 3.0,
            "gatk_snp_mq": 40.0, "gatk_snp_mqrs": -12.5, "gatk_snp_rprs": -8.0,
            "gatk_indel_qd": 2.0, "gatk_indel_fs": 200.0, "gatk_indel_sor": 10.0,
            "gatk_indel_rprs": -20.0,
            # VEP設定（ハードウェアに基づいて自動調整されるが、デフォルト値を設定）
            # 24コア、188GB RAMシステムの場合: VEP_FORK=20, VEP_BUFFER_SIZE=15000
            "vep_fork": 20,
            "vep_buffer_size": 15000,
            "vep_annotation_preset": "MINIMAL",
            # VEPプラグイン設定
            "vep_plugin_dbnsfp": True,
            "vep_plugin_spliceai": True,
            "vep_plugin_clinvar": True,   # ClinVar: 臨床必須
            "vep_plugin_cadd": False,     # MINIMALでは無効
            "vep_plugin_g2p": False,      # MINIMALでは無効
            "vep_plugin_hgmd": False,     # MINIMALでは無効
            # Excel出力カラムモード
            "excel_mode": "minimal",      # MINIMALプリセット → 最小限カラム
            # 追加解析
            "run_cnvkit": False,
            "run_exomiser": False,
            "run_cnv_ensemble": False,    # CNV Ensemble: MINIMAL無効
            "run_classifycnv": False,     # ClassifyCNV: MINIMAL無効
            "run_exomedepth": False,      # ExomeDepth: MINIMAL無効
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（高速モードでは無効）
            "run_gatk_gcnv": False,
            "run_expansion_hunter": False,
            "run_mosaic": False,
            "use_parabricks_mutect": True,  # Parabricks mutectcaller（デフォルト ON）
            "use_gatk_mutect2": False,  # GATK Mutect2（デフォルト OFF）
            "run_mtdna": False,
            "run_sv_analysis": False,
            "run_manta": False,
            "manta_exome_mode": False,
            "run_delly": False,
            "delly_exclude": "",
            "run_smoove": False,
            "run_survivor": False,
            "survivor_distance": 1000,
            "survivor_min_size": 50,
            "survivor_type": 1,
            "run_whatshap": False,
            "run_megane": False,
            "run_promoterai": False,  # PromoterAI: プロモーター変異の発現影響予測
            "run_kinship_analysis": True,  # Kinship: 家族関係検証
            # GPU加速ツール（MINIMALでは無効）
            "run_gpu_giraffe": False,  # GPU Giraffe パンゲノムアライメント
            "run_gpu_pangenome_dv": False,  # パンゲノム対応DeepVariant
            "run_gpu_mutectcaller": False,  # GPU-Mutect2 (Tumor-Normal)
            "run_gpu_deepsomatic": False,  # GPU-DeepSomatic
            "use_parabricks_cnvkit": True,  # Parabricks CNVkit (GPU加速)
            "ctr_bam_dir": "",
            "ctr_bam_pattern": "",
            "af_regeneron_max": 0.01,
            "filter_revel": True,
            "filter_cadd": True,
            "annotate_cnv": True,  # CNVアノテーション (遺伝子、OMIM、pLI/LOEUF)
            "run_annotsv": True,  # AnnotSVアノテーション (CNV詳細アノテーション)
            "run_annotsv_manta": True,  # Manta結果のAnnotSVアノテーション
            "run_annotsv_delly": True,  # Delly結果のAnnotSVアノテーション
            "run_annotsv_smoove": True,  # Smoove結果のAnnotSVアノテーション
            "run_annotsv_survivor": True,  # SURVIVOR結果のAnnotSVアノテーション
            "run_annotsv_gcnv": True,  # GATK gCNV結果のAnnotSVアノテーション
            # パース解析設定
            "parse_method": "pysam",
            "af_filter_column": "MAX_AF",  # MAX_AF, gnomAD4_POPMAX, gnomAD4_AF, gnomAD_VEP, ALL
            "parse_af_max": 0.01,
            "parse_nhomalt_max": 5,
            "filter_clinvar_plp": True,
            "filter_hgmd_dm": True,
            "filter_alphamissense": True,
            "parse_am_threshold": 0.9,
            "filter_spliceai": True,
            "parse_spliceai_threshold": 0.5,
            "filter_popeve": False,
            "parse_popeve_threshold": 0.5,
            "filter_revel": True,
            "revel_threshold": 0.5,
            "filter_cadd": True,
            "cadd_threshold": 20.0,
            "excel_vep_full": True,
            "excel_af_filtered": True,
            "excel_slivar": True,
            "excel_high_impact": True,
            "excel_clinvar_plp": True,
            "excel_hgmd_dm": True,
            "excel_alphamissense": True,
            "excel_spliceai": True,
            "excel_revel": True,
            "excel_cadd": True,
            "excel_popeve": False,
            "excel_row_highlight": True,
        }
    },
    "standard": {
        "name": "STANDARD 通常モード",
        "description": "時間と精度のバランス。主要ツールを使用。VEP 130フィールド",
        "icon": "⚖️",
        "color": "#3498db",
        "settings": {
            # バリアントコーラー
            "run_deepvariant": True,
            "run_gatk": True,
            # QC設定
            "skip_fastqc": False,
            "skip_multiqc": False,
            # フィルタ設定
            "min_dp": 10,
            "gq_strict": 20,
            "gq_loose": 10,
            "af_gnomad_max": 0.01,
            "ab_min": 0.25,
            "ab_max": 0.75,
            # GATK Hard Filter (Best Practices) - GATKパスのみ適用
            "run_gatk_hard_filter": True,
            "gatk_snp_qd": 2.0, "gatk_snp_fs": 60.0, "gatk_snp_sor": 3.0,
            "gatk_snp_mq": 40.0, "gatk_snp_mqrs": -12.5, "gatk_snp_rprs": -8.0,
            "gatk_indel_qd": 2.0, "gatk_indel_fs": 200.0, "gatk_indel_sor": 10.0,
            "gatk_indel_rprs": -20.0,
            # VEP設定（ハードウェアに基づいて自動調整されるが、デフォルト値を設定）
            # 24コア、188GB RAMシステムの場合: VEP_FORK=20, VEP_BUFFER_SIZE=15000
            "vep_fork": 20,
            "vep_buffer_size": 15000,
            "vep_annotation_preset": "STANDARD",
            # VEPプラグイン設定
            "vep_plugin_dbnsfp": True,
            "vep_plugin_spliceai": True,
            "vep_plugin_clinvar": True,   # ClinVar: 臨床必須
            "vep_plugin_cadd": True,      # CADD: 統合有害性スコア
            "vep_plugin_g2p": True,       # STANDARDでは有効
            "vep_plugin_hgmd": True,      # STANDARDでは有効
            # Excel出力カラムモード
            "excel_mode": "standard",     # STANDARDプリセット → 標準カラム
            # 追加解析
            "run_cnvkit": True,
            "run_exomiser": True,
            "run_cnv_ensemble": True,     # CNV Ensemble: STANDARD有効
            "run_classifycnv": True,      # ClassifyCNV: STANDARD有効
            "run_exomedepth": False,      # ExomeDepth: WES専用のためデフォルトOFF
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP", "CADD"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（標準モードでは選択的に有効）
            "run_gatk_gcnv": True,
            "run_expansion_hunter": True,
            "run_mosaic": False,
            "use_parabricks_mutect": True,  # Parabricks mutectcaller（デフォルト ON）
            "use_gatk_mutect2": False,  # GATK Mutect2（デフォルト OFF）
            "run_mtdna": False,
            "run_sv_analysis": True,
            "run_manta": True,
            "run_delly": True,
            "run_smoove": True,
            "run_survivor": True,
            "run_whatshap": True,
            "run_megane": False,
            "run_promoterai": False,  # PromoterAI: プロモーター変異の発現影響予測
            "run_kinship_analysis": True,  # Kinship: 家族関係検証
            # GPU加速ツール（STANDARDでは選択的に有効）
            "run_gpu_giraffe": False,  # GPU Giraffe パンゲノムアライメント
            "run_gpu_pangenome_dv": False,  # パンゲノム対応DeepVariant
            "run_gpu_mutectcaller": False,  # GPU-Mutect2 (Tumor-Normal)
            "run_gpu_deepsomatic": False,  # GPU-DeepSomatic
            "use_parabricks_cnvkit": True,  # Parabricks CNVkit (GPU加速)
            "annotate_cnv": True,  # CNVアノテーション (遺伝子、OMIM、pLI/LOEUF)
            "run_annotsv": True,  # AnnotSVアノテーション (CNV詳細アノテーション)
            "run_annotsv_manta": True,  # Manta結果のAnnotSVアノテーション
            "run_annotsv_delly": True,  # Delly結果のAnnotSVアノテーション
            "run_annotsv_smoove": True,  # Smoove結果のAnnotSVアノテーション
            "run_annotsv_survivor": True,  # SURVIVOR結果のAnnotSVアノテーション
            "run_annotsv_gcnv": True,  # GATK gCNV結果のAnnotSVアノテーション
            # パース解析設定
            "parse_method": "pysam",
            "af_filter_column": "MAX_AF",  # MAX_AF, gnomAD4_POPMAX, gnomAD4_AF, gnomAD_VEP, ALL
            "parse_af_max": 0.01,
            "parse_nhomalt_max": 5,
            "filter_clinvar_plp": True,
            "filter_hgmd_dm": True,
            "filter_alphamissense": True,
            "parse_am_threshold": 0.9,
            "filter_spliceai": True,
            "parse_spliceai_threshold": 0.5,
            "filter_popeve": False,
            "parse_popeve_threshold": 0.5,
            "filter_revel": True,
            "revel_threshold": 0.5,
            "filter_cadd": True,
            "cadd_threshold": 20.0,
            "excel_vep_full": True,
            "excel_af_filtered": True,
            "excel_slivar": True,
            "excel_high_impact": True,
            "excel_clinvar_plp": True,
            "excel_hgmd_dm": True,
            "excel_alphamissense": True,
            "excel_spliceai": True,
            "excel_revel": True,
            "excel_cadd": True,
            "excel_popeve": False,
            "excel_row_highlight": True,
        }
    },
    "comprehensive": {
        "name": "COMPREHENSIVE 包括モード",
        "description": "精度重視。すべてのQCと両方のバリアントコーラーを使用。VEP 650+フィールド",
        "icon": "🛡️",
        "color": "#1a8535",
        "settings": {
            # バリアントコーラー
            "run_deepvariant": True,
            "run_gatk": True,
            # QC設定
            "skip_fastqc": False,
            "skip_multiqc": False,
            # フィルタ設定（厳格）
            "min_dp": 15,
            "gq_strict": 30,
            "gq_loose": 15,
            "af_gnomad_max": 0.005,
            "ab_min": 0.30,
            "ab_max": 0.70,
            # GATK Hard Filter (Best Practices) - GATKパスのみ適用
            "run_gatk_hard_filter": True,
            "gatk_snp_qd": 2.0, "gatk_snp_fs": 60.0, "gatk_snp_sor": 3.0,
            "gatk_snp_mq": 40.0, "gatk_snp_mqrs": -12.5, "gatk_snp_rprs": -8.0,
            "gatk_indel_qd": 2.0, "gatk_indel_fs": 200.0, "gatk_indel_sor": 10.0,
            "gatk_indel_rprs": -20.0,
            # VEP設定（ハードウェアに基づいて自動調整されるが、デフォルト値を設定）
            # 24コア、188GB RAMシステムの場合: VEP_FORK=20, VEP_BUFFER_SIZE=15000
            "vep_fork": 20,
            "vep_buffer_size": 15000,
            "vep_annotation_preset": "COMPREHENSIVE",
            # VEPプラグイン設定
            "vep_plugin_dbnsfp": True,
            "vep_plugin_spliceai": True,
            "vep_plugin_clinvar": True,   # ClinVar: 臨床必須
            "vep_plugin_cadd": True,      # CADD: 統合有害性スコア
            "vep_plugin_g2p": True,       # COMPREHENSIVEでは有効
            "vep_plugin_hgmd": True,      # COMPREHENSIVEでは有効
            # Excel出力カラムモード
            "excel_mode": "comprehensive", # COMPREHENSIVEプリセット → 全カラム
            # 追加解析
            "run_cnvkit": True,
            "run_exomiser": True,
            "run_cnv_ensemble": True,     # CNV Ensemble: COMPREHENSIVE有効
            "run_classifycnv": True,      # ClassifyCNV: COMPREHENSIVE有効
            "run_exomedepth": False,      # ExomeDepth: WES専用のためデフォルトOFF
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP", "CADD", "MPC", "ALPHA_MISSENSE"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（包括モードでは全て有効）
            "run_gatk_gcnv": True,
            "run_expansion_hunter": True,
            "run_mosaic": True,
            "use_parabricks_mutect": True,  # Parabricks mutectcaller（デフォルト ON）
            "use_gatk_mutect2": False,  # GATK Mutect2（デフォルト OFF）
            "run_mtdna": True,
            "run_sv_analysis": True,
            "run_manta": True,
            "run_delly": True,
            "run_smoove": True,
            "run_survivor": True,
            "run_whatshap": True,
            "run_megane": True,
            "run_promoterai": True,  # PromoterAI: プロモーター変異の発現影響予測（包括モードで有効）
            "run_kinship_analysis": True,  # Kinship: 家族関係検証
            # GPU加速ツール（COMPREHENSIVEでは全て有効）
            "run_gpu_giraffe": True,  # GPU Giraffe パンゲノムアライメント
            "run_gpu_pangenome_dv": True,  # パンゲノム対応DeepVariant
            "run_gpu_mutectcaller": True,  # GPU-Mutect2 (Tumor-Normal)
            "run_gpu_deepsomatic": True,  # GPU-DeepSomatic
            "use_parabricks_cnvkit": True,  # Parabricks CNVkit (GPU加速)
            "annotate_cnv": True,  # CNVアノテーション (遺伝子、OMIM、pLI/LOEUF)
            # パース解析設定（包括モードでは厳格なフィルタ）
            "parse_method": "pysam",
            "af_filter_column": "ALL",  # 包括モードでは全カラムをチェック
            "parse_af_max": 0.005,
            "parse_nhomalt_max": 2,
            "filter_clinvar_plp": True,
            "filter_hgmd_dm": True,
            "filter_alphamissense": True,
            "parse_am_threshold": 0.8,
            "filter_spliceai": True,
            "parse_spliceai_threshold": 0.4,
            "filter_popeve": True,
            "parse_popeve_threshold": 0.5,
            "filter_revel": True,
            "revel_threshold": 0.4,
            "filter_cadd": True,
            "cadd_threshold": 25.0,
            "excel_vep_full": True,
            "excel_af_filtered": True,
            "excel_slivar": True,
            "excel_high_impact": True,
            "excel_clinvar_plp": True,
            "excel_hgmd_dm": True,
            "excel_alphamissense": True,
            "excel_spliceai": True,
            "excel_revel": True,
            "excel_cadd": True,
            "excel_popeve": True,
            "excel_row_highlight": True,
        }
    },
    "clinical_minimal": {
        "name": "CLINICAL MINIMAL 臨床ミニマムモード",
        "description": "臨床最小構成。DeepVariant + VEP + ClinVar P/LP + ACMG SF + Slivar遺伝形式のみ",
        "icon": "🏥",
        "color": "#c0392b",
        "settings": {
            # バリアントコーラー（DeepVariantのみ）
            "run_deepvariant": True,
            "run_gatk": False,
            # QC設定（最小限のQCは実施）
            "skip_fastqc": False,
            "skip_multiqc": True,
            # フィルタ設定（標準的な臨床フィルタ）
            "min_dp": 10,
            "gq_strict": 20,
            "gq_loose": 10,
            "af_gnomad_max": 0.01,
            "ab_min": 0.25,
            "ab_max": 0.75,
            # GATK Hard Filter - 臨床ミニマムではGATK無効のため不要
            "run_gatk_hard_filter": False,
            "gatk_snp_qd": 2.0, "gatk_snp_fs": 60.0, "gatk_snp_sor": 3.0,
            "gatk_snp_mq": 40.0, "gatk_snp_mqrs": -12.5, "gatk_snp_rprs": -8.0,
            "gatk_indel_qd": 2.0, "gatk_indel_fs": 200.0, "gatk_indel_sor": 10.0,
            "gatk_indel_rprs": -20.0,
            # VEP設定（MINIMALプリセット：ClinVar, SIFT, PolyPhen等の基本情報のみ）
            "vep_fork": 20,
            "vep_buffer_size": 15000,
            "vep_annotation_preset": "MINIMAL",
            # VEPプラグイン（臨床必須のみ）
            "vep_plugin_dbnsfp": True,
            "vep_plugin_spliceai": False,
            "vep_plugin_clinvar": True,   # ClinVar: 臨床必須（OFF不可）
            "vep_plugin_cadd": False,     # 臨床ミニマルでは無効
            "vep_plugin_g2p": False,
            "vep_plugin_hgmd": False,
            # Excel出力カラムモード
            "excel_mode": "minimal",      # 臨床ミニマル → 最小限カラム
            # 追加解析（すべて無効）
            "run_cnvkit": False,
            "run_exomiser": False,
            "run_cnv_ensemble": False,    # CNV Ensemble: 臨床ミニマル無効
            "run_classifycnv": False,     # ClassifyCNV: 臨床ミニマル無効
            "run_exomedepth": False,      # ExomeDepth: 臨床ミニマル無効
            # Exomiser設定
            "exomiser_priority": "hiPhivePrioritiser",
            "exomiser_pathogenicity_sources": ["REVEL", "MVP"],
            # リソース
            "num_gpus": 1,
            "cnvkit_threads": 4,
            "fastp_threads": 8,
            # 拡張解析モジュール（すべて無効）
            "run_gatk_gcnv": False,
            "run_expansion_hunter": False,
            "run_mosaic": False,
            "use_parabricks_mutect": True,
            "use_gatk_mutect2": False,
            "run_mtdna": False,
            "run_sv_analysis": False,
            "run_manta": False,
            "manta_exome_mode": False,
            "run_delly": False,
            "delly_exclude": "",
            "run_smoove": False,
            "run_survivor": False,
            "survivor_distance": 1000,
            "survivor_min_size": 50,
            "survivor_type": 1,
            "run_whatshap": False,
            "run_megane": False,
            "run_promoterai": False,
            "run_kinship_analysis": True,  # 家族関係検証は臨床上必要
            # GPU加速ツール（すべて無効）
            "run_gpu_giraffe": False,
            "run_gpu_pangenome_dv": False,
            "run_gpu_mutectcaller": False,
            "run_gpu_deepsomatic": False,
            "use_parabricks_cnvkit": True,
            "ctr_bam_dir": "",
            "ctr_bam_pattern": "",
            "af_regeneron_max": 0.01,
            "filter_revel": False,
            "filter_cadd": False,
            "annotate_cnv": False,
            "run_annotsv": False,
            "run_annotsv_manta": False,
            "run_annotsv_delly": False,
            "run_annotsv_smoove": False,
            "run_annotsv_survivor": False,
            "run_annotsv_gcnv": False,
            # パース解析設定（臨床必須のフィルタのみ）
            "parse_method": "pysam",
            "af_filter_column": "MAX_AF",
            "parse_af_max": 0.01,
            "parse_nhomalt_max": 5,
            "filter_clinvar_plp": True,    # ClinVar P/LP は必須
            "filter_hgmd_dm": False,
            "filter_alphamissense": False,
            "parse_am_threshold": 0.9,
            "filter_spliceai": False,
            "parse_spliceai_threshold": 0.5,
            "filter_popeve": False,
            "parse_popeve_threshold": 0.5,
            "filter_revel": False,
            "revel_threshold": 0.5,
            "filter_cadd": False,
            "cadd_threshold": 20.0,
            # Excel出力（必要最小限）
            "excel_vep_full": False,
            "excel_af_filtered": True,
            "excel_slivar": True,          # Slivar遺伝形式は必須
            "excel_high_impact": True,
            "excel_clinvar_plp": True,     # ClinVar P/LP は必須
            "excel_hgmd_dm": False,
            "excel_alphamissense": False,
            "excel_spliceai": False,
            "excel_revel": False,
            "excel_cadd": False,
            "excel_popeve": False,
            "excel_row_highlight": True,
        }
    },
    "custom": {
        "name": "CUSTOM カスタムモード",
        "description": "すべての設定を自由に調整",
        "icon": "⚙",
        "color": "#f39c12",
        "settings": {}  # ユーザー定義
    }
}


#===============================================================================
#                           設定カードウィジェット
#===============================================================================

class PresetCard(QFrame):
    """プリセット選択用カード"""
    clicked = pyqtSignal(str)

    def __init__(self, preset_key, preset_data, parent=None):
        super().__init__(parent)
        self.preset_key = preset_key
        self.preset_data = preset_data
        self.selected = False
        self.setFocusPolicy(Qt.StrongFocus)
        self.setAccessibleName(preset_data.get("name", preset_key))
        self.setAccessibleDescription(preset_data.get("description", ""))
        self.setup_ui()

    def setup_ui(self):
        self.setFrameStyle(QFrame.Box | QFrame.Raised)
        self.setLineWidth(2)
        self.setCursor(Qt.PointingHandCursor)
        self.setMinimumHeight(100)

        layout = QVBoxLayout(self)

        # アイコンと名前
        header = QHBoxLayout()
        icon_label = QLabel(self.preset_data["icon"])
        icon_label.setFont(QFont("Arial", 24))
        header.addWidget(icon_label)

        name_label = QLabel(self.preset_data["name"])
        name_label.setFont(QFont("Arial", 12, QFont.Bold))
        name_label.setStyleSheet(f"color: {self.preset_data['color']};")
        header.addWidget(name_label)
        header.addStretch()

        layout.addLayout(header)

        # 説明
        desc_label = QLabel(self.preset_data["description"])
        desc_label.setWordWrap(True)
        desc_label.setStyleSheet("color: #595959; font-size: 11px;")
        layout.addWidget(desc_label)

        self.update_style()

    def update_style(self):
        if self.selected:
            self.setStyleSheet(f"""
                QFrame {{
                    background-color: {self.preset_data['color']}22;
                    border: 3px solid {self.preset_data['color']};
                    border-radius: 8px;
                }}
            """)
        else:
            self.setStyleSheet("""
                QFrame {
                    background-color: white;
                    border: 2px solid #bdc3c7;
                    border-radius: 8px;
                }
                QFrame:hover {
                    border: 2px solid #3498db;
                    background-color: #ecf0f1;
                }
            """)

    def set_selected(self, selected):
        self.selected = selected
        self.update_style()

    def mousePressEvent(self, event):
        self.clicked.emit(self.preset_key)
        super().mousePressEvent(event)

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key_Return, Qt.Key_Enter, Qt.Key_Space):
            self.clicked.emit(self.preset_key)
        else:
            super().keyPressEvent(event)

    def focusInEvent(self, event):
        super().focusInEvent(event)
        if self.selected:
            self.setStyleSheet(f"""
                QFrame {{
                    background-color: {self.preset_data['color']}33;
                    border: 4px solid {self.preset_data['color']};
                    border-radius: 8px;
                }}
            """)
        else:
            self.setStyleSheet(f"""
                QFrame {{
                    background-color: {self.preset_data['color']}11;
                    border: 3px dashed {self.preset_data['color']};
                    border-radius: 8px;
                }}
            """)

    def focusOutEvent(self, event):
        super().focusOutEvent(event)
        self.update_style()


#===============================================================================
#                           メイン設定ウィンドウ
#===============================================================================

class PipelineSettingsGUI(QDialog):
    """パイプライン設定GUI"""

    settings_changed = pyqtSignal(dict)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.current_preset = "standard"
        self.current_settings = PRESETS["standard"]["settings"].copy()
        self.preset_cards = {}
        self._loading_preset = False  # プリセット読み込み中フラグ
        self.setup_ui()
        self.load_preset("standard")

    def setup_ui(self):
        self.setWindowTitle("Pipeline Settings v6.1 - 解析設定")
        self.setMinimumSize(1000, 800)

        main_layout = QVBoxLayout(self)

        # タイトル
        title = QLabel("⚙ Pipeline Settings")
        title.setFont(QFont("Arial", 18, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        title.setStyleSheet("color: #2c3e50; padding: 10px;")
        main_layout.addWidget(title)

        # メインコンテンツ
        self.splitter = QSplitter(Qt.Horizontal)

        #--- 左側: プリセット選択 ---
        self.preset_panel = QWidget()
        preset_layout = QVBoxLayout(self.preset_panel)

        preset_title = QLabel("プリセット選択")
        preset_title.setFont(QFont("Arial", 14, QFont.Bold))
        preset_layout.addWidget(preset_title)

        for key, data in PRESETS.items():
            card = PresetCard(key, data)
            card.clicked.connect(self.on_preset_clicked)
            self.preset_cards[key] = card
            preset_layout.addWidget(card)

        preset_layout.addStretch()

        # 比較ボタン
        compare_btn = QPushButton("📈 プリセット比較")
        compare_btn.clicked.connect(self.show_preset_comparison)
        preset_layout.addWidget(compare_btn)

        self.splitter.addWidget(self.preset_panel)

        #--- 右側: 詳細設定 ---
        self.settings_panel = QWidget()
        settings_layout = QVBoxLayout(self.settings_panel)

        # タブウィジェット
        self.tabs = QTabWidget()

        # バリアントコーラータブ
        self.caller_tab = self.create_caller_tab()
        self.tabs.addTab(self.caller_tab, "🧪 Variant Caller")

        # フィルタ設定タブ
        self.filter_tab = self.create_filter_tab()
        self.tabs.addTab(self.filter_tab, "🔎 フィルタ")

        # 入力設定タブ（BAM/VCF入力対応）
        self.input_tab = self.create_input_settings_tab()
        self.tabs.addTab(self.input_tab, "📥 入力設定")

        # Filter Settings タブ (パース解析・病原性フィルター) - フィルタの直後
        self.parse_tab = self.create_filter_settings_tab()
        self.tabs.addTab(self.parse_tab, "📈 Filter Settings")

        # CNV解析タブ
        self.cnv_tab = self.create_cnv_tab()
        self.tabs.addTab(self.cnv_tab, "📊 CNV")

        # 拡張解析タブ
        self.advanced_tab = self.create_advanced_tab()
        self.tabs.addTab(self.advanced_tab, "🔬 拡張解析")

        # リソース設定タブ
        self.resource_tab = self.create_resource_tab()
        self.tabs.addTab(self.resource_tab, "⚡ リソース")

        # QC設定タブ
        self.qc_tab = self.create_qc_tab()
        self.tabs.addTab(self.qc_tab, "📝 QC")

        # Nextflow設定タブ
        self.nextflow_tab = self.create_nextflow_tab()
        self.tabs.addTab(self.nextflow_tab, "🔄 Nextflow")

        settings_layout.addWidget(self.tabs)

        self.splitter.addWidget(self.settings_panel)
        self.splitter.setSizes([300, 700])

        main_layout.addWidget(self.splitter)

        #--- 下部: ボタン ---
        button_layout = QHBoxLayout()

        # 現在の設定表示
        self.current_label = QLabel()
        self.update_current_label()
        button_layout.addWidget(self.current_label)

        button_layout.addStretch()

        # エクスポート
        export_btn = QPushButton("📤 設定をエクスポート")
        export_btn.clicked.connect(self.export_settings)
        button_layout.addWidget(export_btn)

        # インポート
        import_btn = QPushButton("📥 設定をインポート")
        import_btn.clicked.connect(self.import_settings)
        button_layout.addWidget(import_btn)

        # リセット
        reset_btn = QPushButton("🔃 リセット")
        reset_btn.clicked.connect(self.reset_settings)
        button_layout.addWidget(reset_btn)

        # 適用
        apply_btn = QPushButton("✔ 適用して閉じる")
        apply_btn.setStyleSheet("""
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
        """)
        apply_btn.clicked.connect(self.apply_and_close)
        button_layout.addWidget(apply_btn)

        main_layout.addLayout(button_layout)

        # ステータスラベル（QDialogにはstatusBarがないため）
        self.status_label = QLabel("バランスモードが選択されています")
        self.status_label.setStyleSheet("color: #666; padding: 5px; border-top: 1px solid #ddd;")
        main_layout.addWidget(self.status_label)

    def create_caller_tab(self):
        """バリアントコーラー設定タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # バリアントコーラー選択
        caller_group = QGroupBox("使用するバリアントコーラー")
        caller_layout = QVBoxLayout()

        self.dv_check = QCheckBox("DeepVariant (Google) - 深層学習ベース、高精度")
        self.dv_check.setChecked(True)
        self.dv_check.toggled.connect(lambda: self.on_setting_changed("run_deepvariant", self.dv_check.isChecked()))
        caller_layout.addWidget(self.dv_check)

        self.gatk_check = QCheckBox("GATK HaplotypeCaller - 従来法、広く検証済み")
        self.gatk_check.setChecked(True)
        self.gatk_check.toggled.connect(lambda: self.on_setting_changed("run_gatk", self.gatk_check.isChecked()))
        caller_layout.addWidget(self.gatk_check)

        # 説明
        desc = QLabel("""
        <b>推奨:</b> 両方を使用することで、より包括的なバリアント検出が可能です。
        <br>・DeepVariant: SNV/Indelの検出に優れる
        <br>・GATK: 長い経験と広いコミュニティサポート
        """)
        desc.setStyleSheet("color: #595959; margin-top: 10px;")
        caller_layout.addWidget(desc)

        caller_group.setLayout(caller_layout)
        layout.addWidget(caller_group)

        layout.addStretch()
        return widget

    def create_filter_tab(self):
        """フィルタ設定タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # キャプチャキット (Bait) — target_bed / CNV参照(PoN) をキット一致に自動切替
        kit_group = QGroupBox("キャプチャキット (Bait)")
        kit_layout = QFormLayout()
        self.capture_kit_combo = QComboBox()
        self.capture_kit_combo.addItems([
            "auto（検体名から自動判定: t2m/Twist・v6・BML）",
            "twist（Twist Exome — t2m系）",
            "ssv6（SureSelect V6 — v6系）",
            "nanbyome（Nanbyome — BML系）",
            "off（自動切替なし・従来動作）",
        ])
        _kit_values = ["auto", "twist", "ssv6", "nanbyome", "off"]
        self.capture_kit_combo.currentIndexChanged.connect(
            lambda i: self.on_setting_changed("capture_kit", _kit_values[i]))
        kit_layout.addRow("キット:", self.capture_kit_combo)
        _kit_hint = QLabel("⚠ キット不一致の参照(PoN)を使うとCNVが偽陽性だらけになります。"
                           "target_bed と gCNV/ExomeDepth/ClinCNV 参照がキットに合わせて切り替わります。")
        _kit_hint.setWordWrap(True)
        _kit_hint.setStyleSheet("color:#e67e22;font-size:11px;")
        kit_layout.addRow(_kit_hint)
        kit_group.setLayout(kit_layout)
        layout.addWidget(kit_group)

        # 品質フィルタ
        quality_group = QGroupBox("品質フィルタ")
        quality_layout = QFormLayout()

        self.min_dp_spin = QSpinBox()
        self.min_dp_spin.setRange(1, 100)
        self.min_dp_spin.setValue(10)
        self.min_dp_spin.valueChanged.connect(lambda v: self.on_setting_changed("min_dp", v))
        quality_layout.addRow("最小リード深度 (DP):", self.min_dp_spin)

        self.gq_strict_spin = QSpinBox()
        self.gq_strict_spin.setRange(1, 99)
        self.gq_strict_spin.setValue(20)
        self.gq_strict_spin.valueChanged.connect(lambda v: self.on_setting_changed("gq_strict", v))
        quality_layout.addRow("GQ (厳格):", self.gq_strict_spin)

        self.gq_loose_spin = QSpinBox()
        self.gq_loose_spin.setRange(1, 99)
        self.gq_loose_spin.setValue(10)
        self.gq_loose_spin.valueChanged.connect(lambda v: self.on_setting_changed("gq_loose", v))
        quality_layout.addRow("GQ (緩め):", self.gq_loose_spin)

        quality_group.setLayout(quality_layout)
        layout.addWidget(quality_group)

        # アレルバランスフィルタ
        ab_group = QGroupBox("アレルバランス (AB) フィルタ")
        ab_layout = QFormLayout()

        self.ab_min_spin = QDoubleSpinBox()
        self.ab_min_spin.setRange(0.0, 0.5)
        self.ab_min_spin.setValue(0.25)
        self.ab_min_spin.setDecimals(2)
        self.ab_min_spin.setSingleStep(0.05)
        self.ab_min_spin.valueChanged.connect(lambda v: self.on_setting_changed("ab_min", v))
        ab_layout.addRow("AB下限 (ヘテロ接合):", self.ab_min_spin)

        self.ab_max_spin = QDoubleSpinBox()
        self.ab_max_spin.setRange(0.5, 1.0)
        self.ab_max_spin.setValue(0.75)
        self.ab_max_spin.setDecimals(2)
        self.ab_max_spin.setSingleStep(0.05)
        self.ab_max_spin.valueChanged.connect(lambda v: self.on_setting_changed("ab_max", v))
        ab_layout.addRow("AB上限 (ヘテロ接合):", self.ab_max_spin)

        ab_desc = QLabel(
            "<b>AB (Allele Balance):</b> ALT/(REF+ALT)の比率<br>"
            "ヘテロ接合体は理想的には0.5付近<br>"
            "0.25-0.75: 標準的なフィルター範囲"
        )
        ab_desc.setStyleSheet("color: #595959; font-size: 11px;")
        ab_desc.setWordWrap(True)
        ab_layout.addRow("", ab_desc)

        ab_group.setLayout(ab_layout)
        layout.addWidget(ab_group)

        # GATK Hard Filter (Best Practices)
        gatk_group = QGroupBox("GATK Hard Filter (GATKパスのみ)")
        gatk_group.setStyleSheet("QGroupBox { font-weight: bold; color: #8e44ad; }")
        gatk_layout = QFormLayout()

        gatk_desc_label = QLabel(
            "<i>DeepVariantはML品質モデル内蔵のためHard Filter不要。"
            "GATK HCのみに適用。</i>"
        )
        gatk_desc_label.setStyleSheet("color: #595959; font-size: 11px;")
        gatk_desc_label.setWordWrap(True)
        gatk_layout.addRow("", gatk_desc_label)

        self.gatk_hf_check = QCheckBox("有効")
        self.gatk_hf_check.setChecked(True)
        self.gatk_hf_check.toggled.connect(lambda v: self.on_setting_changed("run_gatk_hard_filter", v))
        gatk_layout.addRow("Hard Filter:", self.gatk_hf_check)

        gatk_group.setLayout(gatk_layout)
        layout.addWidget(gatk_group)

        # アレル頻度フィルタ
        af_group = QGroupBox("アレル頻度フィルタ")
        af_layout = QFormLayout()

        self.af_spin = QDoubleSpinBox()
        self.af_spin.setRange(0.0001, 0.1)
        self.af_spin.setValue(0.01)
        self.af_spin.setDecimals(4)
        self.af_spin.setSingleStep(0.001)
        self.af_spin.valueChanged.connect(lambda v: self.on_setting_changed("af_gnomad_max", v))
        af_layout.addRow("gnomAD最大AF:", self.af_spin)

        self.af_regeneron_spin = QDoubleSpinBox()
        self.af_regeneron_spin.setRange(0.0001, 0.1)
        self.af_regeneron_spin.setValue(0.01)
        self.af_regeneron_spin.setDecimals(4)
        self.af_regeneron_spin.setSingleStep(0.001)
        self.af_regeneron_spin.setToolTip("Regeneron集団の最大AF閾値")
        self.af_regeneron_spin.valueChanged.connect(lambda v: self.on_setting_changed("af_regeneron_max", v))
        af_layout.addRow("Regeneron最大AF:", self.af_regeneron_spin)

        af_desc = QLabel("0.01 = 1%以下のレアバリアントのみ保持")
        af_desc.setStyleSheet("color: #595959;")
        af_layout.addRow("", af_desc)

        af_group.setLayout(af_layout)
        layout.addWidget(af_group)

        # VEP設定
        vep_group = QGroupBox("VEP設定")
        vep_layout = QFormLayout()

        # VEP アノテーションプリセット
        vep_preset_row = QHBoxLayout()
        self.vep_preset_combo = QComboBox()
        self.vep_preset_combo.addItems([
            "COMPREHENSIVE (650+ fields)",
            "STANDARD (130 fields)",
            "MINIMAL (20 fields)"
        ])
        self.vep_preset_combo.currentIndexChanged.connect(self.on_vep_preset_changed)
        vep_preset_row.addWidget(self.vep_preset_combo)

        # 詳細ボタン
        vep_detail_btn = QPushButton("📝 詳細")
        vep_detail_btn.setMinimumWidth(80)
        vep_detail_btn.clicked.connect(self.show_vep_fields_detail)
        vep_preset_row.addWidget(vep_detail_btn)
        vep_layout.addRow("アノテーションプリセット:", vep_preset_row)

        # プリセット説明
        self.vep_preset_desc = QLabel(
            "<b>COMPREHENSIVE:</b> 501 variant + 149 gene fields (OMIM, GenCC, HPO, GO, RVIS, HPA等)"
        )
        self.vep_preset_desc.setStyleSheet("color: #1abc9c; font-size: 11px;")
        self.vep_preset_desc.setWordWrap(True)
        vep_layout.addRow("", self.vep_preset_desc)

        self.vep_fork_spin = QSpinBox()
        self.vep_fork_spin.setRange(1, 32)
        self.vep_fork_spin.setValue(16)
        self.vep_fork_spin.valueChanged.connect(lambda v: self.on_setting_changed("vep_fork", v))
        vep_layout.addRow("VEP並列数:", self.vep_fork_spin)

        self.vep_buffer_spin = QSpinBox()
        self.vep_buffer_spin.setRange(1000, 100000)
        self.vep_buffer_spin.setValue(15000)
        self.vep_buffer_spin.setSingleStep(5000)
        self.vep_buffer_spin.valueChanged.connect(lambda v: self.on_setting_changed("vep_buffer_size", v))
        vep_layout.addRow("VEPバッファサイズ:", self.vep_buffer_spin)

        # VEP高速化オプション
        self.vep_ramdisk_check = QCheckBox("VEPキャッシュをRAMディスクに配置")
        self.vep_ramdisk_check.setChecked(True)
        self.vep_ramdisk_check.setToolTip("VEPキャッシュ(~99GB)を/dev/shmにコピーしてI/Oを高速化\n188GB RAMがあれば安全に使用可能")
        self.vep_ramdisk_check.toggled.connect(lambda v: self.on_setting_changed("use_vep_ramdisk", v))
        vep_layout.addRow("RAMディスク:", self.vep_ramdisk_check)

        self.vep_bgzip_check = QCheckBox("VEP出力を直接bgzip圧縮")
        self.vep_bgzip_check.setChecked(True)
        self.vep_bgzip_check.setToolTip("--compress_output bgzipでVEP出力を直接圧縮\n332GB→2GBに削減、ディスクI/Oボトルネックを解消")
        self.vep_bgzip_check.toggled.connect(lambda v: self.on_setting_changed("vep_compress_output", v))
        vep_layout.addRow("bgzip出力:", self.vep_bgzip_check)

        # VEPプラグイン設定
        plugin_group = QGroupBox("VEPプラグイン")
        plugin_group.setStyleSheet("QGroupBox { font-weight: bold; color: #8e44ad; }")
        plugin_layout = QGridLayout()

        self.vep_dbnsfp_check = QCheckBox("dbNSFP v5.3 (統合病原性予測)")
        self.vep_dbnsfp_check.setChecked(True)
        self.vep_dbnsfp_check.setStyleSheet("color: #2c3e50; font-weight: bold;")
        self.vep_dbnsfp_check.setToolTip(
            "【含まれるデータ】\n"
            "  病原性予測: REVEL, AlphaMissense, CADD(経由), BayesDel, MetaRNN, ClinPred等\n"
            "  保存性: GERP++, phyloP, phastCons\n"
            "  集団頻度: gnomAD4.1, AllofUs, RegeneronME, ToMMo\n"
            "  遺伝子制約: pLI, LOEUF, RVIS\n"
            "  疾患DB: OMIM, HPO, GenCC, Orphanet\n"
            "【臨床的意義】ミスセンス変異の病原性評価に不可欠。\n"
            "【推奨】常にON (臨床解析の基盤)")
        self.vep_dbnsfp_check.toggled.connect(lambda v: self.on_setting_changed("vep_plugin_dbnsfp", v))
        plugin_layout.addWidget(self.vep_dbnsfp_check, 0, 0)

        self.vep_spliceai_check = QCheckBox("SpliceAI (スプライシング予測)")
        self.vep_spliceai_check.setChecked(True)
        self.vep_spliceai_check.setToolTip(
            "【含まれるデータ】\n"
            "  DS_AG/AL/DG/DL: Acceptor/Donor Gain/Loss の確率スコア (0-1)\n"
            "  DP_AG/AL/DG/DL: 各イベントの距離 (bp)\n"
            "【臨床的意義】スプライシング異常の深層学習予測。\n"
            "  DS ≥ 0.5 で臨床的に有意なスプライシング影響の可能性。\n"
            "【推奨】ONを推奨 (スプライシングバリアント検出に重要)")
        self.vep_spliceai_check.toggled.connect(lambda v: self.on_setting_changed("vep_plugin_spliceai", v))
        plugin_layout.addWidget(self.vep_spliceai_check, 0, 1)

        self.vep_clinvar_check = QCheckBox("ClinVar (NCBI臨床変異DB)")
        self.vep_clinvar_check.setChecked(True)
        self.vep_clinvar_check.setStyleSheet("color: #c0392b; font-weight: bold;")
        self.vep_clinvar_check.setToolTip(
            "【含まれるデータ】\n"
            "  CLNSIG: 臨床分類 (Pathogenic/Likely_pathogenic/VUS/Benign等)\n"
            "  CLNDN: 疾患名\n"
            "  CLNREVSTAT: レビューステータス (星評価)\n"
            "  CLNHGVS: HGVS表記\n"
            "  ALLELEID, GENEINFO: アレルID、遺伝子情報\n"
            "【臨床的意義】臨床バリアント解釈の最重要DB。\n"
            "  P/LP分類は臨床報告の根拠。\n"
            "【推奨】常にON (OFFにすると臨床判断に支障)")
        self.vep_clinvar_check.toggled.connect(lambda v: self.on_setting_changed("vep_plugin_clinvar", v))
        plugin_layout.addWidget(self.vep_clinvar_check, 1, 0)

        self.vep_cadd_check = QCheckBox("CADD v1.7 (統合有害性スコア)")
        self.vep_cadd_check.setChecked(True)
        self.vep_cadd_check.setToolTip(
            "【含まれるデータ】\n"
            "  CADD_phred: Phredスケール有害性スコア (0-60+)\n"
            "  CADD_raw: 生スコア\n"
            "【臨床的意義】63アノテーション統合の有害性スコア。\n"
            "  CADD_phred ≥ 20: 上位1%有害バリアント\n"
            "  CADD_phred ≥ 30: 上位0.1%\n"
            "【推奨】ONを推奨 (非コード領域の評価にも有用)")
        self.vep_cadd_check.toggled.connect(lambda v: self.on_setting_changed("vep_plugin_cadd", v))
        plugin_layout.addWidget(self.vep_cadd_check, 1, 1)

        self.vep_hgmd_check = QCheckBox("HGMD Pro (疾患変異DB)")
        self.vep_hgmd_check.setChecked(True)
        self.vep_hgmd_check.setStyleSheet("color: #e74c3c; font-weight: bold;")
        self.vep_hgmd_check.setToolTip(
            "【含まれるデータ】\n"
            "  CLASS: DM (Disease-causing), DM? (probable), DP, DFP, FP\n"
            "  GENE: 遺伝子名\n"
            "  PHEN: 関連表現型\n"
            "【臨床的意義】既知の疾患原因変異データベース。\n"
            "  ClinVarにない変異も収録。\n"
            "【推奨】ONを推奨 (ライセンス要)")
        self.vep_hgmd_check.toggled.connect(lambda v: self.on_setting_changed("vep_plugin_hgmd", v))
        plugin_layout.addWidget(self.vep_hgmd_check, 2, 0)

        self.vep_g2p_check = QCheckBox("G2P (遺伝子-表現型)")
        self.vep_g2p_check.setChecked(False)
        self.vep_g2p_check.setToolTip(
            "【含まれるデータ】\n"
            "  Gene2Phenotype: EBI/DECIPHER の遺伝子-疾患関連\n"
            "  遺伝形式 (AD/AR/XL), 臓器リスト, 疾患パネル\n"
            "【臨床的意義】遺伝子の疾患関連性フィルタリング。\n"
            "【推奨】通常OFF (要データファイル。dbNSFP経由で類似情報取得可能)")
        self.vep_g2p_check.toggled.connect(lambda v: self.on_setting_changed("vep_plugin_g2p", v))
        plugin_layout.addWidget(self.vep_g2p_check, 2, 1)

        plugin_group.setLayout(plugin_layout)
        vep_layout.addRow(plugin_group)

        vep_group.setLayout(vep_layout)
        layout.addWidget(vep_group)

        layout.addStretch()
        return widget

    def create_cnv_tab(self):
        """CNV解析タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # CNVkit解析
        cnvkit_group = QGroupBox("CNVkit (Copy Number Variation)")
        cnvkit_layout = QVBoxLayout()

        self.cnvkit_check = QCheckBox("CNVkit を使用 - WES/WGS両対応、軽量")
        self.cnvkit_check.toggled.connect(lambda: self.on_setting_changed("run_cnvkit", self.cnvkit_check.isChecked()))
        cnvkit_layout.addWidget(self.cnvkit_check)

        cnvkit_desc = QLabel(
            "コピー数変異 (CNV) を検出します。\n\n"
            "【特徴】\n"
            "• WES/WGS両対応: キャプチャーターゲット/全ゲノム解析\n"
            "• 軽量・高速: GATK gCNVより高速に実行可能\n"
            "• オフターゲットリード活用: WESでもより広い領域を解析\n"
            "• リファレンス不要: flat referenceで解析可能\n\n"
            "【検出可能な変異】\n"
            "• 欠失 (Deletion): 遺伝子全体～エクソン単位の欠失\n"
            "• 重複 (Duplication): 遺伝子コピー数の増加\n"
            "• 染色体異数性: トリソミー、モノソミー等\n\n"
            "【臨床的意義】\n"
            "• DMD/BMD: エクソン欠失・重複 (60-70%)\n"
            "• PMP22: CMT1A (重複) / HNPP (欠失)\n"
            "• SMN1: SMA診断\n"
            "• 様々な知的障害・発達障害の原因CNV"
        )
        cnvkit_desc.setStyleSheet("color: #595959; margin-left: 20px;")
        cnvkit_desc.setWordWrap(True)
        cnvkit_layout.addWidget(cnvkit_desc)

        # CNVkit コントロールBAMディレクトリ
        ctr_layout = QHBoxLayout()
        ctr_layout.addWidget(QLabel("Control BAM Dir:"))
        self.cnvkit_ctr_edit = QLineEdit()
        self.cnvkit_ctr_edit.setPlaceholderText("/path/to/control/bam/ (optional)")
        self.cnvkit_ctr_edit.textChanged.connect(lambda t: self.on_setting_changed("cnvkit_control_dir", t))
        self.cnvkit_ctr_edit.textChanged.connect(lambda t: self.on_setting_changed("ctr_bam_dir", t))
        ctr_layout.addWidget(self.cnvkit_ctr_edit)
        ctr_browse = QPushButton("Browse...")
        ctr_browse.setFixedWidth(80)
        ctr_browse.clicked.connect(lambda: self._browse_dir(self.cnvkit_ctr_edit))
        ctr_layout.addWidget(ctr_browse)
        cnvkit_layout.addLayout(ctr_layout)

        # Control BAM Pattern
        ctr_pattern_layout = QHBoxLayout()
        ctr_pattern_layout.addWidget(QLabel("Control BAM Pattern:"))
        self.ctr_bam_pattern_edit = QLineEdit()
        self.ctr_bam_pattern_edit.setPlaceholderText("Macro_t2m_*.bqsr.bam (optional)")
        self.ctr_bam_pattern_edit.setText("Macro_t2m_*.bqsr.bam")
        self.ctr_bam_pattern_edit.textChanged.connect(lambda t: self.on_setting_changed("ctr_bam_pattern", t))
        ctr_pattern_layout.addWidget(self.ctr_bam_pattern_edit)
        cnvkit_layout.addLayout(ctr_pattern_layout)

        # CNVkit BEDファイル
        bed_layout = QHBoxLayout()
        bed_layout.addWidget(QLabel("Target BED:"))
        self.cnvkit_bed_edit = QLineEdit()
        self.cnvkit_bed_edit.setPlaceholderText("/path/to/target.bed (WES mode, optional for WGS)")
        self.cnvkit_bed_edit.textChanged.connect(lambda t: self.on_setting_changed("cnvkit_target_bed", t))
        bed_layout.addWidget(self.cnvkit_bed_edit)
        bed_browse = QPushButton("Browse...")
        bed_browse.setFixedWidth(80)
        bed_browse.clicked.connect(lambda: self._browse_file(self.cnvkit_bed_edit, "BED files (*.bed);;All files (*)"))
        bed_layout.addWidget(bed_browse)
        cnvkit_layout.addLayout(bed_layout)

        # CNVアノテーション設定
        cnvkit_layout.addSpacing(10)
        self.annotate_cnv_check = QCheckBox("CNV結果をアノテーション (遺伝子、OMIM、pLI/LOEUF)")
        self.annotate_cnv_check.setChecked(True)
        self.annotate_cnv_check.setToolTip(
            "CNVkit/gCNVの結果に以下のアノテーションを追加:\n"
            "• 影響遺伝子リスト (GENCODE)\n"
            "• OMIM疾患関連遺伝子\n"
            "• pLI/LOEUFスコア (gnomAD)\n"
            "• HIGH_PLI_GENES (pLI > 0.9)"
        )
        self.annotate_cnv_check.toggled.connect(lambda v: self.on_setting_changed("annotate_cnv", v))
        cnvkit_layout.addWidget(self.annotate_cnv_check)
        
        # AnnotSVアノテーション設定（統合フラグ）
        annotsv_group = QGroupBox("AnnotSVアノテーション設定")
        annotsv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; }")
        annotsv_layout = QVBoxLayout()
        
        # 全体の有効/無効
        self.annotate_annotsv_check = QCheckBox("AnnotSVアノテーションを有効化")
        self.annotate_annotsv_check.setChecked(True)
        self.annotate_annotsv_check.setToolTip(
            "すべてのSV/CNV解析結果にAnnotSVで詳細アノテーションを追加:\n"
            "• 遺伝子情報 (GENCODE)\n"
            "• OMIM疾患情報\n"
            "• pLI/LOEUFスコア\n"
            "• その他の包括的なアノテーション"
        )
        self.annotate_annotsv_check.toggled.connect(lambda v: self.on_annotsv_master_changed(v))
        annotsv_layout.addWidget(self.annotate_annotsv_check)
        
        # 個別設定（マスターフラグが有効な場合のみ）
        annotsv_detail_layout = QVBoxLayout()
        annotsv_detail_layout.setContentsMargins(20, 5, 0, 5)
        
        self.annotsv_cnvkit_check = QCheckBox("CNVkit結果")
        self.annotsv_cnvkit_check.setChecked(True)
        self.annotsv_cnvkit_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_cnvkit", v))
        annotsv_detail_layout.addWidget(self.annotsv_cnvkit_check)
        
        self.annotsv_gcnv_check = QCheckBox("GATK gCNV結果")
        self.annotsv_gcnv_check.setChecked(True)
        self.annotsv_gcnv_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_gcnv", v))
        annotsv_detail_layout.addWidget(self.annotsv_gcnv_check)
        
        self.annotsv_manta_check = QCheckBox("Manta結果")
        self.annotsv_manta_check.setChecked(True)
        self.annotsv_manta_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_manta", v))
        annotsv_detail_layout.addWidget(self.annotsv_manta_check)
        
        self.annotsv_delly_check = QCheckBox("Delly結果")
        self.annotsv_delly_check.setChecked(True)
        self.annotsv_delly_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_delly", v))
        annotsv_detail_layout.addWidget(self.annotsv_delly_check)
        
        self.annotsv_smoove_check = QCheckBox("Smoove結果")
        self.annotsv_smoove_check.setChecked(True)
        self.annotsv_smoove_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_smoove", v))
        annotsv_detail_layout.addWidget(self.annotsv_smoove_check)
        
        self.annotsv_survivor_check = QCheckBox("SURVIVOR結果")
        self.annotsv_survivor_check.setChecked(True)
        self.annotsv_survivor_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_survivor", v))
        annotsv_detail_layout.addWidget(self.annotsv_survivor_check)
        
        annotsv_group.setLayout(annotsv_layout)
        annotsv_layout.addLayout(annotsv_detail_layout)
        cnvkit_layout.addWidget(annotsv_group)

        cnvkit_group.setLayout(cnvkit_layout)
        layout.addWidget(cnvkit_group)

        layout.addStretch()
        return widget

    def _browse_dir(self, line_edit):
        """ディレクトリ選択ダイアログ"""
        start_dir = "/data"
        if line_edit.text():
            start_dir = line_edit.text()
        dialog = QFileDialog(self, "Select Directory", start_dir)
        dialog.setFileMode(QFileDialog.Directory)
        dialog.setOption(QFileDialog.ShowDirsOnly, True)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            dirs = dialog.selectedFiles()
            if dirs:
                line_edit.setText(dirs[0])

    def _browse_file(self, line_edit, file_filter):
        """ファイル選択ダイアログ"""
        start_dir = "/data"
        if line_edit.text():
            start_dir = os.path.dirname(line_edit.text())
        dialog = QFileDialog(self, "Select File", start_dir, file_filter)
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setOption(QFileDialog.DontUseNativeDialog, True)
        dialog.resize(900, 600)
        if dialog.exec_():
            files = dialog.selectedFiles()
            if files:
                line_edit.setText(files[0])

    def create_input_settings_tab(self):
        """入力設定タブ（BAM/VCF入力対応）"""
        widget = QWidget()
        layout = QVBoxLayout(widget)
        
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        content_layout = QVBoxLayout(scroll_content)
        
        # === 入力タイプ選択 ===
        input_type_group = QGroupBox("📥 入力タイプ選択")
        input_type_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #3498db;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #3498db;
            }
        """)
        input_type_layout = QVBoxLayout()
        
        self.input_type_combo = QComboBox()
        self.input_type_combo.addItem("FASTQ (生データから開始)", "fastq")
        self.input_type_combo.addItem("BAM (アライメント済みから開始)", "bam")
        self.input_type_combo.addItem("VCF (バリアントコール済みから開始)", "vcf")
        self.input_type_combo.setToolTip(
            "入力タイプを選択:\n"
            "• FASTQ: 生のシーケンスデータから開始（全ステップ実行）\n"
            "• BAM: アライメント済みBAMから開始（QCとアライメントをスキップ）\n"
            "• VCF: バリアントコール済みVCFから開始（QC、アライメント、コーリングをスキップ）"
        )
        self.input_type_combo.currentIndexChanged.connect(self.on_input_type_changed)
        input_type_layout.addWidget(self.input_type_combo)
        
        input_type_desc = QLabel(
            "<b>注意:</b> BAM/VCF入力の場合、該当する前段階のステップは自動的にスキップされます。"
        )
        input_type_desc.setStyleSheet("color: #595959; font-size: 11px; margin-top: 5px;")
        input_type_desc.setWordWrap(True)
        input_type_layout.addWidget(input_type_desc)
        
        input_type_group.setLayout(input_type_layout)
        content_layout.addWidget(input_type_group)
        
        # === BAM入力設定 ===
        self.bam_input_group = QGroupBox("📁 BAMファイル入力設定")
        self.bam_input_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #16a085;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #16a085;
            }
        """)
        bam_input_layout = QFormLayout()
        
        self.bam_proband_edit = QLineEdit()
        self.bam_proband_edit.setPlaceholderText("例: /path/to/proband.bam")
        self.bam_proband_edit.textChanged.connect(lambda v: self.on_setting_changed("bam_proband", v))
        self.bam_proband_btn = QPushButton("参照...")
        self.bam_proband_btn.clicked.connect(lambda: self._browse_file(self.bam_proband_edit, "BAM files (*.bam)"))
        bam_proband_row = QHBoxLayout()
        bam_proband_row.addWidget(self.bam_proband_edit)
        bam_proband_row.addWidget(self.bam_proband_btn)
        bam_input_layout.addRow("Proband BAM:", bam_proband_row)
        
        self.bam_father_edit = QLineEdit()
        self.bam_father_edit.setPlaceholderText("例: /path/to/father.bam")
        self.bam_father_edit.textChanged.connect(lambda v: self.on_setting_changed("bam_father", v))
        self.bam_father_btn = QPushButton("参照...")
        self.bam_father_btn.clicked.connect(lambda: self._browse_file(self.bam_father_edit, "BAM files (*.bam)"))
        bam_father_row = QHBoxLayout()
        bam_father_row.addWidget(self.bam_father_edit)
        bam_father_row.addWidget(self.bam_father_btn)
        bam_input_layout.addRow("Father BAM:", bam_father_row)
        
        self.bam_mother_edit = QLineEdit()
        self.bam_mother_edit.setPlaceholderText("例: /path/to/mother.bam")
        self.bam_mother_edit.textChanged.connect(lambda v: self.on_setting_changed("bam_mother", v))
        self.bam_mother_btn = QPushButton("参照...")
        self.bam_mother_btn.clicked.connect(lambda: self._browse_file(self.bam_mother_edit, "BAM files (*.bam)"))
        bam_mother_row = QHBoxLayout()
        bam_mother_row.addWidget(self.bam_mother_edit)
        bam_mother_row.addWidget(self.bam_mother_btn)
        bam_input_layout.addRow("Mother BAM:", bam_mother_row)
        
        self.bam_input_group.setLayout(bam_input_layout)
        self.bam_input_group.setVisible(False)
        content_layout.addWidget(self.bam_input_group)
        
        # === VCF入力設定 ===
        self.vcf_input_group = QGroupBox("📄 VCFファイル入力設定")
        self.vcf_input_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #e67e22;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #e67e22;
            }
        """)
        vcf_input_layout = QFormLayout()
        
        self.vcf_proband_edit = QLineEdit()
        self.vcf_proband_edit.setPlaceholderText("例: /path/to/proband.vcf.gz")
        self.vcf_proband_edit.textChanged.connect(lambda v: self.on_setting_changed("vcf_proband", v))
        self.vcf_proband_btn = QPushButton("参照...")
        self.vcf_proband_btn.clicked.connect(lambda: self._browse_file(self.vcf_proband_edit, "VCF files (*.vcf *.vcf.gz)"))
        vcf_proband_row = QHBoxLayout()
        vcf_proband_row.addWidget(self.vcf_proband_edit)
        vcf_proband_row.addWidget(self.vcf_proband_btn)
        vcf_input_layout.addRow("Proband VCF:", vcf_proband_row)
        
        self.vcf_father_edit = QLineEdit()
        self.vcf_father_edit.setPlaceholderText("例: /path/to/father.vcf.gz")
        self.vcf_father_edit.textChanged.connect(lambda v: self.on_setting_changed("vcf_father", v))
        self.vcf_father_btn = QPushButton("参照...")
        self.vcf_father_btn.clicked.connect(lambda: self._browse_file(self.vcf_father_edit, "VCF files (*.vcf *.vcf.gz)"))
        vcf_father_row = QHBoxLayout()
        vcf_father_row.addWidget(self.vcf_father_edit)
        vcf_father_row.addWidget(self.vcf_father_btn)
        vcf_input_layout.addRow("Father VCF:", vcf_father_row)
        
        self.vcf_mother_edit = QLineEdit()
        self.vcf_mother_edit.setPlaceholderText("例: /path/to/mother.vcf.gz")
        self.vcf_mother_edit.textChanged.connect(lambda v: self.on_setting_changed("vcf_mother", v))
        self.vcf_mother_btn = QPushButton("参照...")
        self.vcf_mother_btn.clicked.connect(lambda: self._browse_file(self.vcf_mother_edit, "VCF files (*.vcf *.vcf.gz)"))
        vcf_mother_row = QHBoxLayout()
        vcf_mother_row.addWidget(self.vcf_mother_edit)
        vcf_mother_row.addWidget(self.vcf_mother_btn)
        vcf_input_layout.addRow("Mother VCF:", vcf_mother_row)
        
        vcf_caller_layout = QHBoxLayout()
        self.vcf_caller_combo = QComboBox()
        self.vcf_caller_combo.addItems(["DeepVariant", "GATK", "両方"])
        self.vcf_caller_combo.setToolTip("VCFファイルがどのコーラーで生成されたかを選択")
        self.vcf_caller_combo.currentIndexChanged.connect(lambda i: self.on_setting_changed("vcf_caller", ["DeepVariant", "GATK", "両方"][i]))
        vcf_caller_layout.addWidget(QLabel("コーラー:"))
        vcf_caller_layout.addWidget(self.vcf_caller_combo)
        vcf_caller_layout.addStretch()
        vcf_input_layout.addRow("", vcf_caller_layout)
        
        self.vcf_input_group.setLayout(vcf_input_layout)
        self.vcf_input_group.setVisible(False)
        content_layout.addWidget(self.vcf_input_group)
        
        content_layout.addStretch()
        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)
        
        return widget

    def create_advanced_tab(self):
        """拡張解析タブ - サブタブ構造"""
        widget = QWidget()
        main_layout = QVBoxLayout(widget)

        # タブヘッダー
        header = QLabel("拡張解析モジュール")
        header.setStyleSheet("font-size: 16px; font-weight: bold; color: #8e44ad; padding: 5px;")
        main_layout.addWidget(header)

        # サブタブウィジェット
        self.advanced_subtabs = QTabWidget()
        self.advanced_subtabs.setStyleSheet("""
            QTabWidget::pane {
                border: 2px solid #9b59b6;
                border-radius: 5px;
                background-color: white;
            }
            QTabBar::tab {
                background-color: #ecf0f1;
                color: #2c3e50;
                padding: 10px 20px;
                margin-right: 2px;
                border-top-left-radius: 5px;
                border-top-right-radius: 5px;
                font-weight: bold;
            }
            QTabBar::tab:selected {
                background-color: #9b59b6;
                color: white;
            }
            QTabBar::tab:hover:!selected {
                background-color: #d2b4de;
            }
        """)

        # 各サブタブを作成
        self.advanced_subtabs.addTab(self._create_cnv_subtab(), "📈 CNV解析")
        self.advanced_subtabs.addTab(self._create_sv_subtab(), "🧪 SV解析")
        self.advanced_subtabs.addTab(self._create_repeat_subtab(), "🔄 Repeat/ME")
        self.advanced_subtabs.addTab(self._create_kinship_subtab(), "👪 家族QC")
        self.advanced_subtabs.addTab(self._create_gpu_subtab(), "🚀 GPU加速")
        self.advanced_subtabs.addTab(self._create_other_subtab(), "🔬 その他")

        main_layout.addWidget(self.advanced_subtabs)

        # 全選択/全解除ボタン
        btn_layout = QHBoxLayout()
        btn_layout.addStretch()

        all_btn = QPushButton("全て選択")
        all_btn.setStyleSheet("background-color: #1a8535; color: white; padding: 8px 20px; font-weight: bold;")
        all_btn.clicked.connect(self.check_all_advanced)
        btn_layout.addWidget(all_btn)

        none_btn = QPushButton("全て解除")
        none_btn.setStyleSheet("background-color: #e74c3c; color: white; padding: 8px 20px; font-weight: bold;")
        none_btn.clicked.connect(self.uncheck_all_advanced)
        btn_layout.addWidget(none_btn)

        main_layout.addLayout(btn_layout)

        return widget

    def _create_cnv_subtab(self):
        """CNV解析サブタブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === CNV解析の概要 + パイプラインフロー図 ===
        overview = QLabel(
            "<b>CNV解析 (Copy Number Variation)</b><br><br>"
            "コピー数変異を検出します。SNV/Indelでは検出できない、遺伝子の欠失や重複を同定します。<br>"
            "WES/WGS両方に対応し、診断率向上に重要な解析です。"
        )
        overview.setStyleSheet("background-color: #e8daef; padding: 15px; border-radius: 8px; color: #4a235a;")
        overview.setWordWrap(True)
        layout.addWidget(overview)

        # パイプラインフロー図
        flow_label = QLabel(
            "<pre style='font-size: 12px; line-height: 1.4; color: #2c3e50;'>"
            "BAM --> CNVkit / GATK gCNV / ClinCNV / ExomeDepth(WES)\n"
            "                       |\n"
            "               CNV Ensemble (>=2 callers)\n"
            "                       |\n"
            "               ClassifyCNV (ACMG分類)\n"
            "                       |\n"
            "               AnnotSV (アノテーション)</pre>"
        )
        flow_label.setStyleSheet("background: #f8f9fa; border: 1px solid #dee2e6; border-radius: 6px; padding: 10px; margin: 5px 0;")
        layout.addWidget(flow_label)

        # === CNVkit ===
        cnvkit_group = QGroupBox("CNVkit (標準CNV解析)")
        cnvkit_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        cnvkit_layout = QVBoxLayout()

        self.cnvkit_adv_check = QCheckBox("CNVkit を使用")
        self.cnvkit_adv_check.toggled.connect(lambda: self.on_setting_changed("run_cnvkit", self.cnvkit_adv_check.isChecked()))
        cnvkit_layout.addWidget(self.cnvkit_adv_check)

        cnvkit_desc = QLabel(
            "<b>【特徴】</b><br>"
            "• WES/WGS両対応の汎用CNV検出ツール<br>"
            "• 軽量・高速、リファレンスなしでも解析可能<br>"
            "• オフターゲットリード活用でWESでも広範囲解析<br><br>"
            "<b>【検出可能な変異】</b><br>"
            "• <font color='#c0392b'>欠失 (Deletion)</font>: エクソン～遺伝子全体の欠失<br>"
            "• <font color='#1a8535'>重複 (Duplication)</font>: 遺伝子コピー数増加<br>"
            "• 染色体異数性: トリソミー、モノソミー<br><br>"
            "<b>【臨床例】</b><br>"
            "• DMD/BMD: エクソン欠失・重複 (60-70%の症例)<br>"
            "• PMP22: CMT1A (1.5Mb重複) / HNPP (欠失)<br>"
            "• SMN1: SMA診断 (エクソン7-8欠失)"
        )
        cnvkit_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        cnvkit_desc.setWordWrap(True)
        cnvkit_layout.addWidget(cnvkit_desc)

        cnvkit_group.setLayout(cnvkit_layout)
        layout.addWidget(cnvkit_group)

        # === GATK gCNV ===
        gcnv_group = QGroupBox("GATK gCNV (高精度CNV解析)")
        gcnv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        gcnv_layout = QVBoxLayout()

        self.gcnv_check = QCheckBox("GATK gCNV を使用")
        self.gcnv_check.toggled.connect(lambda: self.on_setting_changed("run_gatk_gcnv", self.gcnv_check.isChecked()))
        gcnv_layout.addWidget(self.gcnv_check)

        # ★ mappability補正版 PoN (低MAPQ偽欠失をモデルレベルで除去) — singleton/trio共通
        self.gcnv_mappability_check = QCheckBox(
            "★ mappability補正版 PoN を使用 (低MAPQ偽欠失をモデルレベル除去 / Nanbyome専用, 2026-06)")
        self.gcnv_mappability_check.setToolTip(
            "再構築した低MAPQ-aware scattered PoN (gcnv_model_mappability_20260621) で gCNV CASE を実行。\n"
            "低MAPQ(ALT contig多重マップ)由来の偽ホモ欠失を区間除外でモデルレベルから排除(検証済:\n"
            "GATAD2B/SMARCB1 完全除外、SYNGAP1/HNF1B 正常CR≈2)。singleton/trio 両対応(全メンバーCASE)。\n"
            "⚠ Nanbyomeキット専用 — Twist等の別キットでは使用しないこと。")
        self.gcnv_mappability_check.setStyleSheet("color: #1a5276;")
        self.gcnv_mappability_check.toggled.connect(lambda v: self.on_setting_changed(
            "gcnv_scattered_model_dir",
            "/data/extradrive3/reference/gcnv_model_mappability_20260621" if v else ""))
        gcnv_layout.addWidget(self.gcnv_mappability_check)

        gcnv_desc = QLabel(
            "<b>【特徴】</b><br>"
            "• GATK Best Practicesに基づく高精度CNV検出<br>"
            "• Panel of Normals (PoN): 正常コントロールからノイズモデル構築<br>"
            "• ベイズ推定による確率的CNVコール<br>"
            "• CNVkitより高精度、特に小さなCNVで優位<br><br>"
            "<b>【ワークフロー】</b><br>"
            "1. CollectReadCounts: リードカウント収集<br>"
            "2. DetermineGermlineContigPloidy: プロイディ推定<br>"
            "3. GermlineCNVCaller: CNV検出<br>"
            "4. PostprocessGermlineCNVCalls: VCF出力<br><br>"
            "<b>【推奨設定】</b><br>"
            "• コントロール: 10サンプル以上で最適<br>"
            "• WES: キャプチャーキットのBEDファイル必須"
        )
        gcnv_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        gcnv_desc.setWordWrap(True)
        gcnv_layout.addWidget(gcnv_desc)

        # gCNV コントロールBAMディレクトリ
        gcnv_ctr_layout = QHBoxLayout()
        gcnv_ctr_layout.addWidget(QLabel("Control BAM Dir:"))
        self.gcnv_ctr_edit = QLineEdit()
        self.gcnv_ctr_edit.setPlaceholderText("コントロールBAMファイルのディレクトリ")
        self.gcnv_ctr_edit.textChanged.connect(lambda t: self.on_setting_changed("gcnv_control_dir", t))
        gcnv_ctr_layout.addWidget(self.gcnv_ctr_edit)
        gcnv_ctr_browse = QPushButton("Browse...")
        gcnv_ctr_browse.setFixedWidth(80)
        gcnv_ctr_browse.clicked.connect(lambda: self._browse_dir(self.gcnv_ctr_edit))
        gcnv_ctr_layout.addWidget(gcnv_ctr_browse)
        gcnv_layout.addLayout(gcnv_ctr_layout)

        # gCNV BEDファイル
        gcnv_bed_layout = QHBoxLayout()
        gcnv_bed_layout.addWidget(QLabel("Intervals BED:"))
        self.gcnv_bed_edit = QLineEdit()
        self.gcnv_bed_edit.setPlaceholderText("WES用インターバルBED (WGSは自動生成)")
        self.gcnv_bed_edit.textChanged.connect(lambda t: self.on_setting_changed("gcnv_intervals_bed", t))
        gcnv_bed_layout.addWidget(self.gcnv_bed_edit)
        gcnv_bed_browse = QPushButton("Browse...")
        gcnv_bed_browse.setFixedWidth(80)
        gcnv_bed_browse.clicked.connect(lambda: self._browse_file(self.gcnv_bed_edit, "BED files (*.bed);;All files (*)"))
        gcnv_bed_layout.addWidget(gcnv_bed_browse)
        gcnv_layout.addLayout(gcnv_bed_layout)

        gcnv_group.setLayout(gcnv_layout)
        layout.addWidget(gcnv_group)

        # === ClinCNV ===
        clincnv_group = QGroupBox("ClinCNV (臨床グレードCNV解析)")
        clincnv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; border: 2px solid #c0392b; }")
        clincnv_layout = QVBoxLayout()

        self.clincnv_check = QCheckBox("ClinCNV を使用")
        self.clincnv_check.toggled.connect(lambda: self.on_setting_changed("run_clincnv", self.clincnv_check.isChecked()))
        clincnv_layout.addWidget(self.clincnv_check)

        clincnv_desc = QLabel(
            "<b>【特徴】</b><br>"
            "• <font color='#c0392b'><b>臨床検査向けに最適化</b></font>されたCNV検出ツール<br>"
            "• WES/WGS両対応、詳細な品質スコア出力<br>"
            "• <b>de novo CNV検出</b>に最適化（Trio解析で親子比較可能）<br>"
            "• 高品質なCNVコールが必要な臨床診断に推奨<br><br>"
            "<b>【推奨用途】</b><br>"
            "• 臨床診断目的のCNV検出<br>"
            "• Trio解析でのde novo CNV同定<br>"
            "• 高品質なCNVレポートが必要な場合<br><br>"
            "<b>【注意】</b><br>"
            "• 正常コントロールがある場合、より高精度な検出が可能"
        )
        clincnv_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        clincnv_desc.setWordWrap(True)
        clincnv_layout.addWidget(clincnv_desc)

        # ClinCNV コントロールディレクトリ
        clincnv_ctr_layout = QHBoxLayout()
        clincnv_ctr_layout.addWidget(QLabel("Normal Coverage Dir:"))
        self.clincnv_ctr_edit = QLineEdit()
        self.clincnv_ctr_edit.setPlaceholderText("正常サンプルのカバレッジディレクトリ (オプション)")
        self.clincnv_ctr_edit.textChanged.connect(lambda t: self.on_setting_changed("clincnv_normal_dir", t))
        clincnv_ctr_layout.addWidget(self.clincnv_ctr_edit)
        clincnv_ctr_browse = QPushButton("Browse...")
        clincnv_ctr_browse.setFixedWidth(80)
        clincnv_ctr_browse.clicked.connect(lambda: self._browse_dir(self.clincnv_ctr_edit))
        clincnv_ctr_layout.addWidget(clincnv_ctr_browse)
        clincnv_layout.addLayout(clincnv_ctr_layout)

        # ClinCNV AnnotSV
        self.annotsv_clincnv_check = QCheckBox("ClinCNV結果をAnnotSVでアノテーション")
        self.annotsv_clincnv_check.setChecked(True)
        self.annotsv_clincnv_check.toggled.connect(lambda: self.on_setting_changed("run_annotsv_clincnv", self.annotsv_clincnv_check.isChecked()))
        clincnv_layout.addWidget(self.annotsv_clincnv_check)

        clincnv_group.setLayout(clincnv_layout)
        layout.addWidget(clincnv_group)

        # === 追加CNV/SVコーラー (v6.2: 設計書の必須ツール充足) ===
        extra_cnv_group = QGroupBox("追加CNV/SVコーラー (v6.2 — kit一致リファレンス必須)")
        extra_cnv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; border: 2px solid #16a085; }")
        extra_cnv_layout = QVBoxLayout()
        _extra_tools = [
            ("run_exomedepth", True, "ExomeDepth — 検体別最適参照 beta-binomial (WES主力)",
             "kit一致参照パネルcounts必須 (CNVコントロール選択と連動)"),
            ("run_xhmm", True, "XHMM — PoN深度行列+PCA正規化HMM (WES)",
             "PoN深度行列必須 (CNVコントロール選択と連動)"),
            ("run_conifer", True, "CoNIFER-lite — SVD-ZRPKM再実装 (WES, XHMMと同じPoN流用)",
             "原版CoNIFER(Python2/保守停止)のアルゴリズム再実装。XHMMステップ実行が前提"),
            ("run_cnvpytor", False, "CNVpytor — WGS read-depth (CNVnator後継)",
             "WGSのみ。要 cnvpytor -download 済み (導入済)"),
            ("run_ecole", False, "ECOLE — transformer per-exon CNV (EXPERIMENTAL)",
             "要 ECOLE_MODEL (コホート学習済みモデル)。未学習ならスキップ"),
            ("run_mlexoncnv", False, "ML-ExonCNV — エクソン単位ML (⚠CC BY-NC 非商用限定)",
             "商用/臨床検査導入は開発元と契約要。install_mlexoncnv.sh + control-build 必要"),
            ("run_gridss", False, "GRIDSS2 — 局所アセンブリSV (WGS, BP精度最良)",
             "WGSのみ・実行数時間。install_gridss.sh で導入"),
        ]
        self._extra_cnv_checks = {}
        for key, default, label, tip in _extra_tools:
            cb = QCheckBox(label)
            cb.setChecked(self.settings.get(key, default) if hasattr(self, 'settings') and isinstance(getattr(self, 'settings', None), dict) else default)
            cb.setToolTip(tip)
            cb.toggled.connect(lambda checked, k=key: self.on_setting_changed(k, checked))
            extra_cnv_layout.addWidget(cb)
            self._extra_cnv_checks[key] = cb
        extra_cnv_group.setLayout(extra_cnv_layout)
        layout.addWidget(extra_cnv_group)

        # === Excavator2 ===
        excavator2_group = QGroupBox("Excavator2 (WES特化CNV解析)")
        excavator2_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; border: 2px solid #2980b9; }")
        excavator2_layout = QVBoxLayout()

        self.excavator2_check = QCheckBox("Excavator2 を使用 (WESモード専用)")
        self.excavator2_check.toggled.connect(lambda: self.on_setting_changed("run_excavator2", self.excavator2_check.isChecked()))
        excavator2_layout.addWidget(self.excavator2_check)

        # WES専用警告
        wes_warning = QLabel("⚠️ Excavator2はWES（エクソーム）データ専用です。TARGET_BEDが必須です。")
        wes_warning.setStyleSheet("color: #e67e22; font-weight: bold; padding: 5px; background: #fff8e1; border-radius: 4px; margin: 5px 0;")
        excavator2_layout.addWidget(wes_warning)

        excavator2_desc = QLabel(
            "<b>【特徴】</b><br>"
            "• <font color='#2980b9'><b>WES（エクソーム）データに特化</b></font>したCNV検出<br>"
            "• 高感度・高特異度のCNV検出アルゴリズム<br>"
            "• シングルサンプル解析対応<br>"
            "• <b>詳細なエクソンレベル解析</b>が可能<br><br>"
            "<b>【推奨用途】</b><br>"
            "• WES（エクソーム）データのCNV検出<br>"
            "• エクソンレベルの詳細なCNV解析<br>"
            "• 単一サンプルのCNV検出<br><br>"
            "<b>【注意】</b><br>"
            "• WGSデータにはCNVkitまたはClinCNVを使用してください<br>"
            "• コントロールサンプルを追加すると精度が向上"
        )
        excavator2_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        excavator2_desc.setWordWrap(True)
        excavator2_layout.addWidget(excavator2_desc)

        # TARGET_BED ファイル選択
        target_bed_layout = QHBoxLayout()
        target_bed_label = QLabel("TARGET_BED:")
        target_bed_label.setStyleSheet("font-weight: bold; min-width: 100px;")
        target_bed_layout.addWidget(target_bed_label)

        self.excavator2_target_bed_edit = QLineEdit()
        self.excavator2_target_bed_edit.setPlaceholderText("WESターゲット領域BEDファイル (必須)")
        self.excavator2_target_bed_edit.setStyleSheet("border: 2px solid #e67e22;")
        self.excavator2_target_bed_edit.textChanged.connect(
            lambda t: self.on_setting_changed("excavator2_target_bed", t)
        )
        target_bed_layout.addWidget(self.excavator2_target_bed_edit)

        target_bed_browse = QPushButton("参照...")
        target_bed_browse.setFixedWidth(80)
        target_bed_browse.clicked.connect(
            lambda: self._browse_file(self.excavator2_target_bed_edit, "BED files (*.bed *.bed.gz);;All files (*)")
        )
        target_bed_layout.addWidget(target_bed_browse)
        excavator2_layout.addLayout(target_bed_layout)

        # TARGET_BED 説明
        target_bed_hint = QLabel(
            "💡 WESキャプチャキットのターゲット領域ファイル (例: Agilent SureSelect, IDT xGen, Twist Exome 等)"
        )
        target_bed_hint.setStyleSheet("color: #595959; font-size: 11px; margin-left: 100px;")
        target_bed_hint.setWordWrap(True)
        excavator2_layout.addWidget(target_bed_hint)

        # Excavator2 AnnotSV
        self.annotsv_excavator2_check = QCheckBox("Excavator2結果をAnnotSVでアノテーション")
        self.annotsv_excavator2_check.setChecked(True)
        self.annotsv_excavator2_check.toggled.connect(lambda: self.on_setting_changed("run_annotsv_excavator2", self.annotsv_excavator2_check.isChecked()))
        excavator2_layout.addWidget(self.annotsv_excavator2_check)

        excavator2_group.setLayout(excavator2_layout)
        layout.addWidget(excavator2_group)

        # === ExomeDepth (WES専用CNV検出) ===
        exomedepth_group = QGroupBox("ExomeDepth (WES専用CNV検出)")
        exomedepth_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; border: 2px solid #16a085; }")
        exomedepth_layout = QVBoxLayout()

        self.exomedepth_check = QCheckBox("ExomeDepth を使用 (WESモード専用)")
        self.exomedepth_check.toggled.connect(lambda: self.on_setting_changed("run_exomedepth", self.exomedepth_check.isChecked()))
        exomedepth_layout.addWidget(self.exomedepth_check)

        wes_warning_ed = QLabel("WES（エクソーム）データ専用です。WGSデータには使用できません。")
        wes_warning_ed.setStyleSheet("color: #e67e22; font-weight: bold; padding: 5px; background: #fff8e1; border-radius: 4px; margin: 5px 0;")
        exomedepth_layout.addWidget(wes_warning_ed)

        exomedepth_desc = QLabel(
            "<b>【特徴】</b><br>"
            "R-based WES特化CNV検出ツール<br>"
            "リードデプス比較ベースの高感度検出<br>"
            "ベータ二項分布モデルによる正確なCNVコール<br><br>"
            "<b>【推奨用途】</b><br>"
            "WESデータのエクソンレベルCNV検出<br>"
            "単一サンプル解析にも対応"
        )
        exomedepth_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        exomedepth_desc.setWordWrap(True)
        exomedepth_layout.addWidget(exomedepth_desc)

        exomedepth_group.setLayout(exomedepth_layout)
        layout.addWidget(exomedepth_group)

        # === CNV Ensemble (マルチツール統合) ===
        ensemble_group = QGroupBox("CNV Ensemble (マルチツール統合)")
        ensemble_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; border: 2px solid #e67e22; }")
        ensemble_layout = QVBoxLayout()

        self.cnv_ensemble_check = QCheckBox("CNV Ensemble を使用 (>=2 callers 一致)")
        self.cnv_ensemble_check.setChecked(True)
        self.cnv_ensemble_check.toggled.connect(lambda: self.on_setting_changed("run_cnv_ensemble", self.cnv_ensemble_check.isChecked()))
        ensemble_layout.addWidget(self.cnv_ensemble_check)

        ensemble_desc = QLabel(
            "<b>【特徴】</b><br>"
            "CNVkit / GATK gCNV / ClinCNV / ExomeDepth の結果を統合<br>"
            "50%相互オーバーラップで一致するCNVのみ採用<br>"
            "偽陽性を大幅に削減し、信頼性の高いCNVセットを生成<br><br>"
            "<b>【デフォルト】</b><br>"
            "2つ以上のツールが検出したCNVのみ最終結果に含める"
        )
        ensemble_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        ensemble_desc.setWordWrap(True)
        ensemble_layout.addWidget(ensemble_desc)

        ensemble_group.setLayout(ensemble_layout)
        layout.addWidget(ensemble_group)

        # === ClassifyCNV (ACMG CNV分類) ===
        classifycnv_group = QGroupBox("ClassifyCNV (ACMG CNV分類)")
        classifycnv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; border: 2px solid #e74c3c; }")
        classifycnv_layout = QVBoxLayout()

        self.classifycnv_check = QCheckBox("ClassifyCNV を使用 (ACMG分類)")
        self.classifycnv_check.setChecked(True)
        self.classifycnv_check.toggled.connect(lambda: self.on_setting_changed("run_classifycnv", self.classifycnv_check.isChecked()))
        classifycnv_layout.addWidget(self.classifycnv_check)

        classifycnv_desc = QLabel(
            "<b>【特徴】</b><br>"
            "ClinGen Dosage Sensitivity Map に基づくACMG CNV分類<br>"
            "Pathogenic / Likely Pathogenic / VUS / Likely Benign / Benign の5段階<br>"
            "CNV Ensemble の出力を自動分類<br><br>"
            "<b>【参照基準】</b><br>"
            "Riggs et al., Genet Med 2020 (ACMG/ClinGen CNV interpretation)"
        )
        classifycnv_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        classifycnv_desc.setWordWrap(True)
        classifycnv_layout.addWidget(classifycnv_desc)

        classifycnv_group.setLayout(classifycnv_layout)
        layout.addWidget(classifycnv_group)

        layout.addStretch()
        scroll.setWidget(scroll_content)

        main_layout = QVBoxLayout(widget)
        main_layout.addWidget(scroll)

        # 専用GUI起動ボタン（スクロール外に配置）
        self.cnv_launch_btn = QPushButton("CNV専用GUIを起動")
        self.cnv_launch_btn.setStyleSheet("""
            QPushButton {
                background-color: #8e44ad;
                color: white;
                font-weight: bold;
                padding: 12px 25px;
                border-radius: 8px;
                font-size: 14px;
            }
            QPushButton:hover { background-color: #7d3c98; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.cnv_launch_btn.clicked.connect(self.launch_cnv_analysis)
        main_layout.addWidget(self.cnv_launch_btn)

        return widget

    def _create_sv_subtab(self):
        """SV解析サブタブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === SV解析の概要 ===
        overview = QLabel(
            "<b>SV解析 (Structural Variants)</b><br><br>"
            "構造変異を検出します。50bp以上の大きな変異（欠失、重複、逆位、転座）を同定します。<br>"
            "複数ツールを組み合わせることで、検出感度と特異度が向上します。"
        )
        overview.setStyleSheet("background-color: #fadbd8; padding: 15px; border-radius: 8px; color: #641e16;")
        overview.setWordWrap(True)
        layout.addWidget(overview)

        # === SV解析チェックボックス ===
        sv_group = QGroupBox("SV解析 (Manta + Delly + Smoove)")
        sv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        sv_layout = QVBoxLayout()

        self.sv_check = QCheckBox("SV解析を使用")
        self.sv_check.toggled.connect(lambda: self.on_setting_changed("run_sv_analysis", self.sv_check.isChecked()))
        sv_layout.addWidget(self.sv_check)

        # 個別ツールのON/OFF設定
        sv_tools_group = QGroupBox("個別ツール設定")
        sv_tools_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; }")
        sv_tools_layout = QVBoxLayout()

        self.manta_check = QCheckBox("Manta (Illumina公式、高精度SV検出)")
        self.manta_check.setChecked(True)
        self.manta_check.setToolTip("Mantaを使用してSVを検出します")
        self.manta_check.toggled.connect(lambda v: self.on_setting_changed("run_manta", v))
        sv_tools_layout.addWidget(self.manta_check)

        self.delly_check = QCheckBox("Delly (長期サポート、汎用性高い)")
        self.delly_check.setChecked(True)
        self.delly_check.setToolTip("Dellyを使用してSVを検出します")
        self.delly_check.toggled.connect(lambda v: self.on_setting_changed("run_delly", v))
        sv_tools_layout.addWidget(self.delly_check)

        self.smoove_check = QCheckBox("Smoove (Lumpy wrapper、高速)")
        self.smoove_check.setChecked(True)
        self.smoove_check.setToolTip("Smooveを使用してSVを検出します")
        self.smoove_check.toggled.connect(lambda v: self.on_setting_changed("run_smoove", v))
        sv_tools_layout.addWidget(self.smoove_check)

        self.survivor_check = QCheckBox("SURVIVOR (複数ツール結果の統合)")
        self.survivor_check.setChecked(True)
        self.survivor_check.setToolTip("Manta、Delly、Smooveの結果を統合します")
        self.survivor_check.toggled.connect(lambda v: self.on_setting_changed("run_survivor", v))
        sv_tools_layout.addWidget(self.survivor_check)

        sv_tools_group.setLayout(sv_tools_layout)
        sv_layout.addWidget(sv_tools_group)

        # SV解析ツールの詳細設定
        sv_advanced_group = QGroupBox("SV解析ツール詳細設定")
        sv_advanced_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; }")
        sv_advanced_layout = QVBoxLayout()

        # Manta設定
        manta_advanced_layout = QHBoxLayout()
        manta_advanced_layout.addWidget(QLabel("Manta Exome Mode:"))
        self.manta_exome_check = QCheckBox("Exomeモードを使用")
        self.manta_exome_check.setChecked(False)
        self.manta_exome_check.setToolTip("WES解析時にMantaをExomeモードで実行します")
        self.manta_exome_check.toggled.connect(lambda v: self.on_setting_changed("manta_exome_mode", v))
        manta_advanced_layout.addWidget(self.manta_exome_check)
        manta_advanced_layout.addStretch()
        sv_advanced_layout.addLayout(manta_advanced_layout)

        # Delly設定
        delly_advanced_layout = QHBoxLayout()
        delly_advanced_layout.addWidget(QLabel("Delly Exclude File:"))
        self.delly_exclude_edit = QLineEdit()
        self.delly_exclude_edit.setPlaceholderText("/path/to/human.hg38.excl.tsv (optional)")
        self.delly_exclude_edit.textChanged.connect(lambda t: self.on_setting_changed("delly_exclude", t))
        delly_advanced_layout.addWidget(self.delly_exclude_edit)
        delly_exclude_browse = QPushButton("Browse...")
        delly_exclude_browse.setFixedWidth(80)
        delly_exclude_browse.clicked.connect(lambda: self._browse_file(self.delly_exclude_edit, "TSV files (*.tsv);;All files (*)"))
        delly_advanced_layout.addWidget(delly_exclude_browse)
        sv_advanced_layout.addLayout(delly_advanced_layout)

        # SURVIVOR設定
        survivor_advanced_layout = QFormLayout()
        self.survivor_distance_spin = QSpinBox()
        self.survivor_distance_spin.setRange(100, 10000)
        self.survivor_distance_spin.setValue(1000)
        self.survivor_distance_spin.setSuffix(" bp")
        self.survivor_distance_spin.setToolTip("統合時の距離閾値（bp）。この距離内のSVは統合されます")
        self.survivor_distance_spin.valueChanged.connect(lambda v: self.on_setting_changed("survivor_distance", v))
        survivor_advanced_layout.addRow("距離閾値:", self.survivor_distance_spin)

        self.survivor_min_size_spin = QSpinBox()
        self.survivor_min_size_spin.setRange(1, 1000)
        self.survivor_min_size_spin.setValue(50)
        self.survivor_min_size_spin.setSuffix(" bp")
        self.survivor_min_size_spin.setToolTip("最小SVサイズ（bp）。これより小さいSVは除外されます")
        self.survivor_min_size_spin.valueChanged.connect(lambda v: self.on_setting_changed("survivor_min_size", v))
        survivor_advanced_layout.addRow("最小SVサイズ:", self.survivor_min_size_spin)

        self.survivor_type_combo = QComboBox()
        self.survivor_type_combo.addItems(["SVタイプ一致が必要", "SVタイプ一致不要"])
        self.survivor_type_combo.setCurrentIndex(0)
        self.survivor_type_combo.setToolTip("SVタイプの一致が必要かどうか（1=必要、0=不要）")
        self.survivor_type_combo.currentIndexChanged.connect(lambda i: self.on_setting_changed("survivor_type", i))
        survivor_advanced_layout.addRow("SVタイプ一致:", self.survivor_type_combo)

        sv_advanced_layout.addLayout(survivor_advanced_layout)
        sv_advanced_group.setLayout(sv_advanced_layout)
        sv_layout.addWidget(sv_advanced_group)

        sv_desc = QLabel(
            "<b>【対応ツール】</b><br>"
            "• <font color='#e74c3c'><b>Manta</b></font>: Illumina公式、高精度SV検出<br>"
            "  - Deletion/Insertion/Inversion/Translocation対応<br>"
            "  - 小さなIndelも同時検出<br><br>"
            "• <font color='#3498db'><b>Delly</b></font>: 長期サポート、汎用性高い<br>"
            "  - Del/Dup/Inv/Tra/BND検出<br>"
            "  - Split-read + Paired-end解析<br><br>"
            "• <font color='#1a8535'><b>Smoove</b></font>: Lumpy wrapper、高速<br>"
            "  - 大規模コホート解析向け<br>"
            "  - 堅牢なフィルタリング<br><br>"
            "• <font color='#f39c12'><b>SURVIVOR</b></font>: 複数ツール結果の統合<br>"
            "  - コンセンサスSVコール<br>"
            "  - 偽陽性の低減"
        )
        sv_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        sv_desc.setWordWrap(True)
        sv_layout.addWidget(sv_desc)

        # AnnotSVアノテーション設定（SV解析用）
        sv_layout.addSpacing(10)
        annotsv_sv_group = QGroupBox("AnnotSVアノテーション設定 (SV/CNV)")
        annotsv_sv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 12px; }")
        annotsv_sv_layout = QVBoxLayout()
        
        self.annotsv_manta_check = QCheckBox("Manta結果のAnnotSVアノテーション")
        self.annotsv_manta_check.setChecked(True)
        self.annotsv_manta_check.setToolTip("Mantaで検出されたSVにAnnotSVで詳細アノテーションを追加")
        self.annotsv_manta_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_manta", v))
        annotsv_sv_layout.addWidget(self.annotsv_manta_check)
        
        self.annotsv_delly_check = QCheckBox("Delly結果のAnnotSVアノテーション")
        self.annotsv_delly_check.setChecked(True)
        self.annotsv_delly_check.setToolTip("Dellyで検出されたSVにAnnotSVで詳細アノテーションを追加")
        self.annotsv_delly_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_delly", v))
        annotsv_sv_layout.addWidget(self.annotsv_delly_check)
        
        self.annotsv_smoove_check = QCheckBox("Smoove結果のAnnotSVアノテーション")
        self.annotsv_smoove_check.setChecked(True)
        self.annotsv_smoove_check.setToolTip("Smooveで検出されたSVにAnnotSVで詳細アノテーションを追加")
        self.annotsv_smoove_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_smoove", v))
        annotsv_sv_layout.addWidget(self.annotsv_smoove_check)
        
        self.annotsv_survivor_check = QCheckBox("SURVIVOR結果のAnnotSVアノテーション")
        self.annotsv_survivor_check.setChecked(True)
        self.annotsv_survivor_check.setToolTip("SURVIVORで統合されたSVにAnnotSVで詳細アノテーションを追加")
        self.annotsv_survivor_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_survivor", v))
        annotsv_sv_layout.addWidget(self.annotsv_survivor_check)
        
        self.annotsv_gcnv_check = QCheckBox("GATK gCNV結果のAnnotSVアノテーション")
        self.annotsv_gcnv_check.setChecked(True)
        self.annotsv_gcnv_check.setToolTip("GATK gCNVで検出されたCNVにAnnotSVで詳細アノテーションを追加")
        self.annotsv_gcnv_check.toggled.connect(lambda v: self.on_setting_changed("run_annotsv_gcnv", v))
        annotsv_sv_layout.addWidget(self.annotsv_gcnv_check)
        
        annotsv_sv_group.setLayout(annotsv_sv_layout)
        sv_layout.addWidget(annotsv_sv_group)

        sv_group.setLayout(sv_layout)
        layout.addWidget(sv_group)

        # === 検出対象 ===
        target_group = QGroupBox("検出対象")
        target_layout = QVBoxLayout()
        target_desc = QLabel(
            "<table cellpadding='5'>"
            "<tr><td><b>欠失 (DEL)</b></td><td>50bp以上の欠失領域。エクソンスキッピングの原因</td></tr>"
            "<tr><td><b>重複 (DUP)</b></td><td>タンデム重複、遺伝子コピー数増加</td></tr>"
            "<tr><td><b>逆位 (INV)</b></td><td>染色体領域の逆転。遺伝子破壊の原因</td></tr>"
            "<tr><td><b>転座 (TRA)</b></td><td>染色体間の再配列。融合遺伝子形成</td></tr>"
            "<tr><td><b>挿入 (INS)</b></td><td>新規配列の挿入</td></tr>"
            "</table>"
        )
        target_desc.setStyleSheet("color: #5d6d7e;")
        target_layout.addWidget(target_desc)
        target_group.setLayout(target_layout)
        layout.addWidget(target_group)

        # === 臨床的意義 ===
        clinical_group = QGroupBox("臨床的意義")
        clinical_layout = QVBoxLayout()
        clinical_desc = QLabel(
            "• <b>筋ジストロフィー</b>: DMD遺伝子の大きな欠失/重複<br>"
            "• <b>先天性心疾患</b>: 22q11.2欠失症候群 (DiGeorge)<br>"
            "• <b>知的障害</b>: 多数の染色体微細欠失/重複症候群<br>"
            "• <b>血友病A</b>: F8遺伝子のイントロン22逆位<br>"
            "• <b>Hunter症候群</b>: IDS遺伝子の逆位/欠失"
        )
        clinical_desc.setStyleSheet("color: #5d6d7e;")
        clinical_desc.setWordWrap(True)
        clinical_layout.addWidget(clinical_desc)
        clinical_group.setLayout(clinical_layout)
        layout.addWidget(clinical_group)

        layout.addStretch()
        scroll.setWidget(scroll_content)

        main_layout = QVBoxLayout(widget)
        main_layout.addWidget(scroll)

        # 専用GUI起動ボタン（スクロール外に配置）
        self.sv_launch_btn = QPushButton("🧪 SV専用GUIを起動")
        self.sv_launch_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                padding: 12px 25px;
                border-radius: 8px;
                font-size: 14px;
            }
            QPushButton:hover { background-color: #c0392b; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.sv_launch_btn.clicked.connect(self.launch_sv_analysis)
        main_layout.addWidget(self.sv_launch_btn)

        return widget

    def _create_repeat_subtab(self):
        """Repeat/ME解析サブタブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === Repeat/ME解析の概要 ===
        overview = QLabel(
            "<b>Repeat/ME解析 (リピート伸長・移動因子)</b><br><br>"
            "リピート配列の伸長とモバイルエレメント (レトロトランスポゾン) の挿入を検出します。<br>"
            "通常のSNV/SV解析では見逃されやすい変異を同定します。"
        )
        overview.setStyleSheet("background-color: #d5f5e3; padding: 15px; border-radius: 8px; color: #145a32;")
        overview.setWordWrap(True)
        layout.addWidget(overview)

        # === ExpansionHunter ===
        eh_group = QGroupBox("ExpansionHunter v5.0 (リピート伸長解析)")
        eh_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        eh_layout = QVBoxLayout()

        self.expansion_check = QCheckBox("ExpansionHunter を使用")
        self.expansion_check.toggled.connect(lambda: self.on_setting_changed("run_expansion_hunter", self.expansion_check.isChecked()))
        eh_layout.addWidget(self.expansion_check)

        eh_desc = QLabel(
            "<b>【検出可能な疾患 (60+)】</b><br>"
            "<table cellpadding='3'>"
            "<tr><td>Huntington病</td><td>HTT (CAG)n</td><td><font color='#c0392b'>36+ で発症</font></td></tr>"
            "<tr><td>脆弱X症候群</td><td>FMR1 (CGG)n</td><td><font color='#c0392b'>200+ で完全変異</font></td></tr>"
            "<tr><td>筋強直性ジストロフィー1型</td><td>DMPK (CTG)n</td><td><font color='#c0392b'>50+ で発症</font></td></tr>"
            "<tr><td>フリードライヒ運動失調症</td><td>FXN (GAA)n</td><td><font color='#c0392b'>66+ で発症</font></td></tr>"
            "<tr><td>ALS/FTD</td><td>C9orf72 (GGGGCC)n</td><td><font color='#c0392b'>30+ で病的</font></td></tr>"
            "<tr><td>脊髄小脳失調症</td><td>SCA1-SCA17</td><td>各遺伝子特異的閾値</td></tr>"
            "</table><br>"
            "<b>【特徴】</b><br>"
            "• ショートリードからリピート長を推定<br>"
            "• 遺伝カウンセリングに必須の情報<br>"
            "• 日本人に多いSCA疾患にも対応"
        )
        eh_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        eh_desc.setWordWrap(True)
        eh_layout.addWidget(eh_desc)

        eh_group.setLayout(eh_layout)
        layout.addWidget(eh_group)

        # === MEGAnE ===
        megane_group = QGroupBox("MEGAnE (モバイルエレメント解析)")
        megane_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        megane_layout = QVBoxLayout()

        self.megane_check = QCheckBox("MEGAnE を使用")
        self.megane_check.toggled.connect(lambda: self.on_setting_changed("run_megane", self.megane_check.isChecked()))
        megane_layout.addWidget(self.megane_check)

        megane_desc = QLabel(
            "<b>【検出対象】</b><br>"
            "• <b>Alu</b>: 最も多いME (~300bp)、遺伝子破壊の原因<br>"
            "• <b>LINE-1 (L1)</b>: ~6kb、完全長挿入は稀だが病原性高い<br>"
            "• <b>SVA</b>: 比較的新しいME、いくつかの疾患と関連<br>"
            "• <b>HERV</b>: ヒト内在性レトロウイルス<br><br>"
            "<b>【MEによる疾患例】</b><br>"
            "• 血友病A/B: F8/F9へのL1挿入<br>"
            "• デュシェンヌ型筋ジストロフィー: DMDへのAlu挿入<br>"
            "• 網膜色素変性症: RP2へのAlu挿入<br>"
            "• Fukuyama型筋ジストロフィー: FCMDへのSVA挿入 (日本人に多い)<br><br>"
            "<font color='#e67e22'><b>【注意】</b></font><br>"
            "初回実行時にk-merインデックス作成で約30分かかります。<br>"
            "作成後は高速に解析可能です。"
        )
        megane_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        megane_desc.setWordWrap(True)
        megane_layout.addWidget(megane_desc)

        megane_group.setLayout(megane_layout)
        layout.addWidget(megane_group)

        # === PromoterAI ===
        promoterai_group = QGroupBox("PromoterAI (プロモーター変異解析)")
        promoterai_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        promoterai_layout = QVBoxLayout()

        self.promoterai_check = QCheckBox("PromoterAI を使用")
        self.promoterai_check.toggled.connect(lambda: self.on_setting_changed("run_promoterai", self.promoterai_check.isChecked()))
        promoterai_layout.addWidget(self.promoterai_check)

        promoterai_desc = QLabel(
            "<b>【PromoterAIとは】</b><br>"
            "Illuminaが開発した深層学習モデルで、プロモーター領域の変異が<br>"
            "遺伝子発現に与える影響を予測します。<br><br>"
            "<b>【スコア解釈】</b><br>"
            "• <b>-1 ～ +1</b>: 負値は発現低下、正値は発現上昇を予測<br>"
            "• <b>|スコア| ≥ 0.5</b>: 強い影響が予測される<br>"
            "• <b>|スコア| ≥ 0.2</b>: 中程度の影響<br><br>"
            "<b>【希少疾患での用途】</b><br>"
            "• コーディング領域で原因が見つからない場合の追加解析<br>"
            "• 非コード変異の優先順位付け<br>"
            "• 優性LoF（ハプロ不全）が想定される遺伝子で特に有用<br><br>"
            "<font color='#c0392b'><b>【重要: GPU必須】</b></font><br>"
            "• <b>NVIDIA GPU が必須です</b>（GPUメモリ約22GB使用）<br>"
            "• GPUがない場合は処理がエラーで終了します<br><br>"
            "<font color='#e67e22'><b>【処理時間の目安】</b></font><br>"
            "• <b>初回起動時:</b> JITコンパイルに約30分かかります<br>"
            "• <b>通常処理:</b> 約1バリアント/秒（30,000バリアントで約8時間）<br>"
            "• RTX 5090等の最新GPUでは初回のJITコンパイルが必要<br><br>"
            "<font color='#e67e22'><b>【必要条件】</b></font><br>"
            "• PromoterAIモデルファイル（Illuminaから取得）<br>"
            "• TensorFlow 2.15.1 + CUDA 12 + cuDNN 8.9（自動設定）"
        )
        promoterai_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        promoterai_desc.setWordWrap(True)
        promoterai_layout.addWidget(promoterai_desc)

        promoterai_group.setLayout(promoterai_layout)
        layout.addWidget(promoterai_group)

        # === WhatsHap (フェージング) ===
        whatshap_group = QGroupBox("WhatsHap (フェージング)")
        whatshap_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        whatshap_layout = QVBoxLayout()

        self.whatshap_check = QCheckBox("WhatsHap を使用")
        self.whatshap_check.toggled.connect(lambda: self.on_setting_changed("run_whatshap", self.whatshap_check.isChecked()))
        whatshap_layout.addWidget(self.whatshap_check)

        whatshap_desc = QLabel(
            "<b>【フェージングとは】</b><br>"
            "同じ染色体上の変異がどちらの親由来かを決定します。<br><br>"
            "<b>【用途】</b><br>"
            "• 複合ヘテロ接合体の同定（両親由来の変異を区別）<br>"
            "• 遺伝形式の確定（常染色体優性/劣性の判定）<br>"
            "• デノボ変異の確認<br><br>"
            "<b>【Trio解析での重要性】</b><br>"
            "• 両親の遺伝情報を利用して高精度なフェージングが可能<br>"
            "• 疾患遺伝子の同定精度が向上"
        )
        whatshap_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        whatshap_desc.setWordWrap(True)
        whatshap_layout.addWidget(whatshap_desc)

        whatshap_group.setLayout(whatshap_layout)
        layout.addWidget(whatshap_group)

        layout.addStretch()
        scroll.setWidget(scroll_content)

        main_layout = QVBoxLayout(widget)
        main_layout.addWidget(scroll)

        # 専用GUI起動ボタン（スクロール外に配置）
        self.repeat_launch_btn = QPushButton("🔄 Repeat/ME専用GUIを起動")
        self.repeat_launch_btn.setStyleSheet("""
            QPushButton {
                background-color: #16a085;
                color: white;
                font-weight: bold;
                padding: 12px 25px;
                border-radius: 8px;
                font-size: 14px;
            }
            QPushButton:hover { background-color: #138d75; }
            QPushButton:focus { outline: 3px solid #E69F00; outline-offset: 2px; }
        """)
        self.repeat_launch_btn.clicked.connect(self.launch_repeat_analysis)
        main_layout.addWidget(self.repeat_launch_btn)

        return widget

    def _create_gpu_subtab(self):
        """GPU加速ツールサブタブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === GPU加速解析の概要 ===
        overview = QLabel(
            "<b>GPU加速解析ツール</b><br><br>"
            "NVIDIA GPUを活用した高速ゲノム解析ツールです。<br>"
            "Parabricks、DeepSomatic、VG-giraffeなどのGPU最適化ツールを使用します。<br>"
            "<font color='#e67e22'><b>※ NVIDIA GPU (RTX/Quadro/Tesla) が必要です</b></font>"
        )
        overview.setStyleSheet("background-color: #fce4d6; padding: 15px; border-radius: 8px; color: #7c3f00;")
        overview.setWordWrap(True)
        layout.addWidget(overview)

        # === GPU Giraffe (パンゲノムアライメント) ===
        giraffe_group = QGroupBox("GPU Giraffe (パンゲノムアライメント)")
        giraffe_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        giraffe_layout = QVBoxLayout()

        self.giraffe_check = QCheckBox("GPU Giraffe を使用")
        self.giraffe_check.toggled.connect(lambda: self.on_setting_changed("run_gpu_giraffe", self.giraffe_check.isChecked()))
        giraffe_layout.addWidget(self.giraffe_check)

        giraffe_desc = QLabel(
            "<b>【VG-Giraffe とは】</b><br>"
            "VG (Variation Graph) のGPU加速アライメントツールです。<br>"
            "パンゲノム参照配列を使用して、より正確なアライメントを実現します。<br><br>"
            "<b>【特徴】</b><br>"
            "• パンゲノム参照（HPRC）を使用した高精度アライメント<br>"
            "• SV周辺でのマッピング精度向上<br>"
            "• 集団間の遺伝的多様性を考慮<br><br>"
            "<b>【推奨環境】</b><br>"
            "• GPU: 16GB以上のVRAM推奨<br>"
            "• パンゲノムインデックスファイル（GBZ, MIN, DIST）が必要"
        )
        giraffe_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        giraffe_desc.setWordWrap(True)
        giraffe_layout.addWidget(giraffe_desc)

        giraffe_group.setLayout(giraffe_layout)
        layout.addWidget(giraffe_group)

        # === Pangenome-Aware DeepVariant ===
        pandv_group = QGroupBox("Pangenome-Aware DeepVariant")
        pandv_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        pandv_layout = QVBoxLayout()

        self.pandv_check = QCheckBox("Pangenome-Aware DeepVariant を使用")
        self.pandv_check.toggled.connect(lambda: self.on_setting_changed("run_gpu_pangenome_dv", self.pandv_check.isChecked()))
        pandv_layout.addWidget(self.pandv_check)

        pandv_desc = QLabel(
            "<b>【パンゲノム対応DeepVariant】</b><br>"
            "Parabricks DeepVariantをパンゲノム参照配列と組み合わせて使用します。<br><br>"
            "<b>【メリット】</b><br>"
            "• SV/CNV領域でのバリアントコール精度向上<br>"
            "• 複雑なゲノム領域でのFP/FN削減<br>"
            "• HPRCパンゲノムハプロタイプ情報の活用<br><br>"
            "<b>【GPU加速】</b><br>"
            "• Parabricks経由でGPU処理<br>"
            "• 標準DeepVariantと比較して10-50倍高速"
        )
        pandv_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        pandv_desc.setWordWrap(True)
        pandv_layout.addWidget(pandv_desc)

        pandv_group.setLayout(pandv_layout)
        layout.addWidget(pandv_group)

        # === GPU MutectCaller ===
        mutect_group = QGroupBox("GPU MutectCaller (Tumor-Normal解析)")
        mutect_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        mutect_layout = QVBoxLayout()

        self.mutect_check = QCheckBox("GPU MutectCaller を使用")
        self.mutect_check.toggled.connect(lambda: self.on_setting_changed("run_gpu_mutectcaller", self.mutect_check.isChecked()))
        mutect_layout.addWidget(self.mutect_check)

        mutect_desc = QLabel(
            "<b>【GPU-Mutect2】</b><br>"
            "Parabricksに含まれるGPU最適化版Mutect2です。<br>"
            "腫瘍-正常ペアのサンプルから体細胞変異を検出します。<br><br>"
            "<b>【用途】</b><br>"
            "• <font color='#c0392b'>がんゲノム解析</font>: 腫瘍特異的変異の同定<br>"
            "• <font color='#8e44ad'>体細胞モザイク解析</font>: 組織特異的変異の検出<br><br>"
            "<b>【必要な入力】</b><br>"
            "• Tumor BAM: 腫瘍/患者サンプル<br>"
            "• Normal BAM: 正常/コントロールサンプル<br><br>"
            "<b>【GPU加速】</b><br>"
            "• GATK Mutect2比で約10-20倍高速"
        )
        mutect_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        mutect_desc.setWordWrap(True)
        mutect_layout.addWidget(mutect_desc)

        mutect_group.setLayout(mutect_layout)
        layout.addWidget(mutect_group)

        # === GPU DeepSomatic ===
        deepsomatic_group = QGroupBox("GPU DeepSomatic (深層学習Somatic解析)")
        deepsomatic_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        deepsomatic_layout = QVBoxLayout()

        self.deepsomatic_check = QCheckBox("GPU DeepSomatic を使用")
        self.deepsomatic_check.toggled.connect(lambda: self.on_setting_changed("run_gpu_deepsomatic", self.deepsomatic_check.isChecked()))
        deepsomatic_layout.addWidget(self.deepsomatic_check)

        deepsomatic_desc = QLabel(
            "<b>【DeepSomatic とは】</b><br>"
            "Google/DeepMindが開発した深層学習ベースの体細胞変異検出ツールです。<br>"
            "DeepVariantの技術を体細胞変異検出に応用しています。<br><br>"
            "<b>【対応シーケンス】</b><br>"
            "• Illumina WGS/WES<br>"
            "• PacBio HiFi<br>"
            "• Oxford Nanopore<br><br>"
            "<b>【特徴】</b><br>"
            "• 低頻度変異の高感度検出<br>"
            "• 深層学習によるFalse Positive削減<br>"
            "• Tumor-only解析も可能<br><br>"
            "<b>【推奨環境】</b><br>"
            "• GPU: 16GB以上のVRAM推奨<br>"
            "• メモリ: 32GB以上"
        )
        deepsomatic_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        deepsomatic_desc.setWordWrap(True)
        deepsomatic_layout.addWidget(deepsomatic_desc)

        deepsomatic_group.setLayout(deepsomatic_layout)
        layout.addWidget(deepsomatic_group)

        # === Parabricks CNVkit ===
        pb_cnvkit_group = QGroupBox("Parabricks CNVkit (GPU加速CNV解析)")
        pb_cnvkit_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; }")
        pb_cnvkit_layout = QVBoxLayout()

        self.pb_cnvkit_check = QCheckBox("Parabricks CNVkit を使用")
        self.pb_cnvkit_check.toggled.connect(lambda: self.on_setting_changed("use_parabricks_cnvkit", self.pb_cnvkit_check.isChecked()))
        pb_cnvkit_layout.addWidget(self.pb_cnvkit_check)

        pb_cnvkit_desc = QLabel(
            "<b>【Parabricks CNVkit とは】</b><br>"
            "NVIDIA ParabricksによるGPU加速版CNVkitです。<br>"
            "通常のCNVkitと比較して10-20倍高速に動作します。<br><br>"
            "<b>【特徴】</b><br>"
            "• GPU並列処理によるリードカウント高速化<br>"
            "• セグメンテーション処理の最適化<br>"
            "• WES/WGS両対応<br><br>"
            "<b>【フォールバック】</b><br>"
            "GPUが利用できない場合、自動的にConda版CNVkitにフォールバックします。<br><br>"
            "<b>【推奨環境】</b><br>"
            "• GPU: 8GB以上のVRAM<br>"
            "• Parabricks 4.0+がインストール済みであること"
        )
        pb_cnvkit_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px;")
        pb_cnvkit_desc.setWordWrap(True)
        pb_cnvkit_layout.addWidget(pb_cnvkit_desc)

        pb_cnvkit_group.setLayout(pb_cnvkit_layout)
        layout.addWidget(pb_cnvkit_group)

        # === Somatic解析設定 ===
        somatic_config_group = QGroupBox("Somatic解析設定 (Tumor-Normal)")
        somatic_config_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 13px; color: #c0392b; }")
        somatic_layout = QGridLayout()

        somatic_layout.addWidget(QLabel("Tumor BAM:"), 0, 0)
        self.tumor_bam_edit = QLineEdit()
        self.tumor_bam_edit.setPlaceholderText("腫瘍/患者サンプルのBAMファイル")
        self.tumor_bam_edit.textChanged.connect(lambda t: self.on_setting_changed("gpu_tumor_bam", t))
        somatic_layout.addWidget(self.tumor_bam_edit, 0, 1)
        tumor_browse = QPushButton("Browse...")
        tumor_browse.setFixedWidth(80)
        tumor_browse.clicked.connect(lambda: self._browse_file(self.tumor_bam_edit, "BAM Files (*.bam)"))
        somatic_layout.addWidget(tumor_browse, 0, 2)

        somatic_layout.addWidget(QLabel("Normal BAM:"), 1, 0)
        self.normal_bam_edit = QLineEdit()
        self.normal_bam_edit.setPlaceholderText("正常/コントロールサンプルのBAMファイル")
        self.normal_bam_edit.textChanged.connect(lambda t: self.on_setting_changed("gpu_normal_bam", t))
        somatic_layout.addWidget(self.normal_bam_edit, 1, 1)
        normal_browse = QPushButton("Browse...")
        normal_browse.setFixedWidth(80)
        normal_browse.clicked.connect(lambda: self._browse_file(self.normal_bam_edit, "BAM Files (*.bam)"))
        somatic_layout.addWidget(normal_browse, 1, 2)

        somatic_layout.addWidget(QLabel("Tumor Sample Name:"), 2, 0)
        self.tumor_name_edit = QLineEdit()
        self.tumor_name_edit.setPlaceholderText("tumor")
        self.tumor_name_edit.textChanged.connect(lambda t: self.on_setting_changed("gpu_tumor_sample", t))
        somatic_layout.addWidget(self.tumor_name_edit, 2, 1, 1, 2)

        somatic_layout.addWidget(QLabel("Normal Sample Name:"), 3, 0)
        self.normal_name_edit = QLineEdit()
        self.normal_name_edit.setPlaceholderText("normal")
        self.normal_name_edit.textChanged.connect(lambda t: self.on_setting_changed("gpu_normal_sample", t))
        somatic_layout.addWidget(self.normal_name_edit, 3, 1, 1, 2)

        somatic_config_group.setLayout(somatic_layout)
        layout.addWidget(somatic_config_group)

        layout.addStretch()
        scroll.setWidget(scroll_content)

        main_layout = QVBoxLayout(widget)
        main_layout.addWidget(scroll)

        # GPUステータス表示
        gpu_status_layout = QHBoxLayout()
        self.gpu_status_label = QLabel("GPU Status: Checking...")
        self.gpu_status_label.setStyleSheet("padding: 5px; font-weight: bold;")
        gpu_status_layout.addWidget(self.gpu_status_label)

        check_gpu_btn = QPushButton("🔄 GPU確認")
        check_gpu_btn.setStyleSheet("background-color: #3498db; color: white; padding: 5px 15px;")
        check_gpu_btn.clicked.connect(self.check_gpu_status)
        gpu_status_layout.addWidget(check_gpu_btn)
        gpu_status_layout.addStretch()

        main_layout.addLayout(gpu_status_layout)

        return widget

    def check_gpu_status(self):
        """GPUステータスを確認"""
        import subprocess
        try:
            result = subprocess.run(
                ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"],
                capture_output=True, text=True, timeout=5
            )
            if result.returncode == 0 and result.stdout.strip():
                gpu_info = result.stdout.strip().split('\n')[0]
                self.gpu_status_label.setText(f"✅ GPU: {gpu_info}")
                self.gpu_status_label.setStyleSheet("padding: 5px; font-weight: bold; color: #1a8535;")
            else:
                self.gpu_status_label.setText("❌ GPU: Not detected")
                self.gpu_status_label.setStyleSheet("padding: 5px; font-weight: bold; color: #e74c3c;")
        except Exception as e:
            self.gpu_status_label.setText(f"❌ GPU: Error ({str(e)})")
            self.gpu_status_label.setStyleSheet("padding: 5px; font-weight: bold; color: #e74c3c;")

    def _create_kinship_subtab(self):
        """家族QC (Kinship Analysis) サブタブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === 概要 ===
        overview = QLabel(
            "<b style='font-size: 16px;'>家族関係検証 (Kinship Analysis)</b><br><br>"
            "<span style='font-size: 14px;'>Trioサンプル間の血縁関係と性別を検証します。<br>"
            "サンプル取り違えの早期発見に重要なQCステップです。</span>"
        )
        overview.setStyleSheet("background-color: #d5f5e3; padding: 15px; border-radius: 8px; color: #1e8449; font-size: 14px;")
        overview.setWordWrap(True)
        layout.addWidget(overview)

        # === Kinship Analysis ===
        kinship_group = QGroupBox("Kinship Analysis (KING + PLINK IBD + 性別検証)")
        kinship_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 20px; }")
        kinship_layout = QVBoxLayout()

        self.kinship_check = QCheckBox("Kinship解析を使用")
        self.kinship_check.setStyleSheet("font-size: 14px;")
        self.kinship_check.toggled.connect(lambda: self.on_setting_changed("run_kinship_analysis", self.kinship_check.isChecked()))
        kinship_layout.addWidget(self.kinship_check)

        kinship_desc = QLabel(
            "<b style='font-size: 14px;'>【解析内容】</b><br>"
            "<span style='font-size: 13px;'>"
            "• <b>vcftools --relatedness2</b>: KING kinship coefficient<br>"
            "• <b>PLINK --genome</b>: IBD推定 (Z0, Z1, Z2, PI_HAT)<br>"
            "• <b>X chr heterozygosity</b>: 性別検証</span><br><br>"
            "<b style='font-size: 14px;'>【期待値テーブル】</b><br>"
            "<table cellpadding='4' style='font-size: 13px;'>"
            "<tr style='background-color: #eaf2f8;'><td><b>関係</b></td><td><b>Kinship</b></td><td><b>PI_HAT</b></td><td><b>Z0</b></td><td><b>Z1</b></td><td><b>Z2</b></td></tr>"
            "<tr><td><b>親子</b></td><td>≈ 0.25</td><td>≈ 0.50</td><td>≈ 0.00</td><td>≈ 1.00</td><td>≈ 0.00</td></tr>"
            "<tr><td><b>兄弟</b></td><td>≈ 0.25</td><td>≈ 0.50</td><td>≈ 0.25</td><td>≈ 0.50</td><td>≈ 0.25</td></tr>"
            "<tr><td><b>2親等</b></td><td>≈ 0.125</td><td>≈ 0.25</td><td>≈ 0.50</td><td>≈ 0.50</td><td>≈ 0.00</td></tr>"
            "<tr><td><b>非血縁</b></td><td>< 0.044</td><td>≈ 0.00</td><td>≈ 1.00</td><td>≈ 0.00</td><td>≈ 0.00</td></tr>"
            "</table><br>"
            "<b style='font-size: 14px;'>【性別検証】</b><br>"
            "<span style='font-size: 13px;'>"
            "• <b>男性</b>: X染色体ヘテロ接合率 < 0.1 (ヘミ接合)<br>"
            "• <b>女性</b>: X染色体ヘテロ接合率 > 0.1</span><br><br>"
            "<span style='font-size: 13px; color: #e67e22;'><b>【推奨】</b> Trio解析では常時有効にしてサンプル取り違えを防止</span>"
        )
        kinship_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px; font-size: 13px;")
        kinship_desc.setWordWrap(True)
        kinship_layout.addWidget(kinship_desc)

        kinship_group.setLayout(kinship_layout)
        layout.addWidget(kinship_group)

        layout.addStretch()
        scroll.setWidget(scroll_content)

        main_layout = QVBoxLayout(widget)
        main_layout.addWidget(scroll)
        return widget

    def _create_other_subtab(self):
        """その他の拡張解析サブタブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === その他の解析概要 ===
        overview = QLabel(
            "<b style='font-size: 16px;'>その他の拡張解析</b><br><br>"
            "<span style='font-size: 14px;'>体細胞モザイク変異とミトコンドリアDNA解析を行います。<br>"
            "特定の疾患群の診断に有用な解析モジュールです。</span>"
        )
        overview.setStyleSheet("background-color: #fdebd0; padding: 15px; border-radius: 8px; color: #784212; font-size: 14px;")
        overview.setWordWrap(True)
        layout.addWidget(overview)

        # === Mosaic Detection ===
        mosaic_group = QGroupBox("Mosaic Detection (体細胞モザイク検出)")
        mosaic_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 20px; }")
        mosaic_layout = QVBoxLayout()

        self.mosaic_check = QCheckBox("Mosaic変異検出を使用")
        self.mosaic_check.setStyleSheet("font-size: 14px;")
        self.mosaic_check.toggled.connect(lambda: self.on_setting_changed("run_mosaic", self.mosaic_check.isChecked()))
        mosaic_layout.addWidget(self.mosaic_check)

        # === 体細胞変異検出ツール選択 ===
        tool_selection_group = QWidget()
        tool_selection_layout = QVBoxLayout(tool_selection_group)
        tool_selection_layout.setContentsMargins(20, 10, 0, 10)

        tool_label = QLabel("<b style='font-size: 14px;'>体細胞変異検出ツール:</b>")
        tool_selection_layout.addWidget(tool_label)

        # Parabricks mutectcaller（デフォルト ON）
        self.parabricks_mutect_check = QCheckBox("Parabricks mutectcaller を使用（GPU高速、推奨）")
        self.parabricks_mutect_check.setStyleSheet("font-size: 13px; margin-left: 10px;")
        self.parabricks_mutect_check.setChecked(True)  # デフォルト ON
        self.parabricks_mutect_check.toggled.connect(lambda: self.on_setting_changed("use_parabricks_mutect", self.parabricks_mutect_check.isChecked()))
        tool_selection_layout.addWidget(self.parabricks_mutect_check)

        parabricks_desc = QLabel(
            "<span style='font-size: 12px; color: #1a8535; margin-left: 30px;'>"
            "NVIDIA GPU加速により高速処理。Mutect2と同等の精度。Docker環境で実行。</span>"
        )
        parabricks_desc.setWordWrap(True)
        parabricks_desc.setStyleSheet("margin-left: 30px;")
        tool_selection_layout.addWidget(parabricks_desc)

        # GATK Mutect2（デフォルト OFF）
        self.gatk_mutect2_check = QCheckBox("GATK Mutect2 を使用（CPU、フォールバック用）")
        self.gatk_mutect2_check.setStyleSheet("font-size: 13px; margin-left: 10px;")
        self.gatk_mutect2_check.setChecked(False)  # デフォルト OFF
        self.gatk_mutect2_check.toggled.connect(lambda: self.on_setting_changed("use_gatk_mutect2", self.gatk_mutect2_check.isChecked()))
        tool_selection_layout.addWidget(self.gatk_mutect2_check)

        mutect2_desc = QLabel(
            "<span style='font-size: 12px; color: #595959; margin-left: 30px;'>"
            "GPU非搭載環境またはParabricks失敗時のフォールバック。処理に時間がかかる。</span>"
        )
        mutect2_desc.setWordWrap(True)
        mutect2_desc.setStyleSheet("margin-left: 30px;")
        tool_selection_layout.addWidget(mutect2_desc)

        mosaic_layout.addWidget(tool_selection_group)

        mosaic_desc = QLabel(
            "<b style='font-size: 14px;'>【検出原理】</b><br>"
            "<span style='font-size: 13px;'>"
            "• Mutect tumor-only mode を応用<br>"
            "• VAF 1-40%の低頻度変異を検出<br>"
            "• gnomADによるジャームライン変異除去</span><br><br>"
            "<b style='font-size: 14px;'>【臨床的意義】</b><br>"
            "<span style='font-size: 13px;'>"
            "• <b>発達障害</b>: 脳限局性モザイクによる皮質異形成<br>"
            "• <b>てんかん</b>: mTORパスウェイ (TSC1/2, DEPDC5等)<br>"
            "• <b>片側肥大症</b>: PIK3CA, AKT3等のモザイク変異<br>"
            "• <b>Proteus症候群</b>: AKT1 c.49G>Aのモザイク</span><br><br>"
            "<span style='font-size: 13px; color: #e67e22;'><b>【推奨】</b> カバレッジ100x以上で低VAF変異を検出</span>"
        )
        mosaic_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px; font-size: 13px;")
        mosaic_desc.setWordWrap(True)
        mosaic_layout.addWidget(mosaic_desc)

        mosaic_group.setLayout(mosaic_layout)
        layout.addWidget(mosaic_group)

        # === mtDNA Analysis ===
        mtdna_group = QGroupBox("mtDNA Analysis (ミトコンドリア解析)")
        mtdna_group.setStyleSheet("QGroupBox { font-weight: bold; font-size: 20px; }")
        mtdna_layout = QVBoxLayout()

        self.mtdna_check = QCheckBox("mtDNA解析を使用")
        self.mtdna_check.setStyleSheet("font-size: 14px;")
        self.mtdna_check.toggled.connect(lambda: self.on_setting_changed("run_mtdna", self.mtdna_check.isChecked()))
        mtdna_layout.addWidget(self.mtdna_check)

        mtdna_desc = QLabel(
            "<b style='font-size: 14px;'>【v6.1 新機能】</b><br>"
            "<span style='font-size: 13px;'>"
            "&#x2022; <b>Shifted Reference</b> (D-loop二重アライメント): D-loop領域の変異検出精度向上<br>"
            "&#x2022; <b>APOGEE2</b> (mtDNA特化ミスセンス病原性予測): 24,190変異の事前計算スコア<br>"
            "&#x2022; <b>eKLIPse v2.1</b> (大規模欠失検出): スプリットリードベースのmtDNA欠失/重複検出<br>"
            "&#x2022; <b>McCormick 2020 ACMG/AMP分類</b>: 14基準による5段階自動分類<br>"
            "&#x2022; <b>Haplogrep3</b> (ハプログループ判定)</span><br><br>"
            "<b style='font-size: 14px;'>【特徴】</b><br>"
            "<span style='font-size: 13px;'>"
            "&#x2022; Mutect2 mitochondria mode: mtDNA専用アルゴリズム<br>"
            "&#x2022; ヘテロプラスミー検出: 1%以上の低頻度変異<br>"
            "&#x2022; NuMTs除去: 核ゲノム内mtDNA配列の除去<br>"
            "&#x2022; gnomAD mtDNA + MITOMAP + APOGEE2 アノテーション</span><br><br>"
            "<b style='font-size: 14px;'>【検出可能な疾患】</b><br>"
            "<table cellpadding='4' style='font-size: 13px;'>"
            "<tr><td><b>MELAS</b></td><td>m.3243A>G</td><td>ミトコンドリア脳筋症</td></tr>"
            "<tr><td><b>MERRF</b></td><td>m.8344A>G</td><td>ミオクローヌスてんかん</td></tr>"
            "<tr><td><b>Leigh症候群</b></td><td>複数変異</td><td>亜急性壊死性脳症</td></tr>"
            "<tr><td><b>LHON</b></td><td>m.11778G>A等</td><td>視神経症</td></tr>"
            "<tr><td><b>NARP</b></td><td>m.8993T>G/C</td><td>神経障害・運動失調</td></tr>"
            "<tr><td><b>大規模欠失</b></td><td>common deletion等</td><td>KSS, PEO (eKLIPseで検出)</td></tr>"
            "</table><br>"
            "<b style='font-size: 14px;'>【母系遺伝の評価】</b><br>"
            "<span style='font-size: 13px;'>ヘテロプラスミーレベルは疾患重症度と相関することが多い</span>"
        )
        mtdna_desc.setStyleSheet("color: #5d6d7e; margin-left: 20px; font-size: 13px;")
        mtdna_desc.setWordWrap(True)
        mtdna_layout.addWidget(mtdna_desc)

        mtdna_group.setLayout(mtdna_layout)
        layout.addWidget(mtdna_group)

        layout.addStretch()
        scroll.setWidget(scroll_content)

        main_layout = QVBoxLayout(widget)
        main_layout.addWidget(scroll)
        return widget
    def check_all_advanced(self):
        """全ての拡張解析オプションをチェック"""
        self.cnvkit_adv_check.setChecked(True)
        self.gcnv_check.setChecked(True)
        self.expansion_check.setChecked(True)
        self.sv_check.setChecked(True)
        self.manta_check.setChecked(True)
        self.delly_check.setChecked(True)
        self.smoove_check.setChecked(True)
        self.survivor_check.setChecked(True)
        self.whatshap_check.setChecked(True)
        self.megane_check.setChecked(True)
        self.mosaic_check.setChecked(True)
        self.parabricks_mutect_check.setChecked(True)
        self.gatk_mutect2_check.setChecked(False)
        self.mtdna_check.setChecked(True)
        self.kinship_check.setChecked(True)
        self.cnv_ensemble_check.setChecked(True)
        self.classifycnv_check.setChecked(True)
        self.exomedepth_check.setChecked(False)  # WES専用のためデフォルトOFF

    def uncheck_all_advanced(self):
        """全ての拡張解析オプションのチェックを外す"""
        self.cnvkit_adv_check.setChecked(False)
        self.gcnv_check.setChecked(False)
        self.expansion_check.setChecked(False)
        self.sv_check.setChecked(False)
        self.manta_check.setChecked(False)
        self.delly_check.setChecked(False)
        self.smoove_check.setChecked(False)
        self.survivor_check.setChecked(False)
        self.whatshap_check.setChecked(False)
        self.megane_check.setChecked(False)
        self.mosaic_check.setChecked(False)
        self.parabricks_mutect_check.setChecked(True)  # Parabricksはデフォルト ON 維持
        self.gatk_mutect2_check.setChecked(False)
        self.mtdna_check.setChecked(False)
        self.kinship_check.setChecked(False)
        self.cnv_ensemble_check.setChecked(False)
        self.classifycnv_check.setChecked(False)
        self.exomedepth_check.setChecked(False)

    def launch_sv_analysis(self):
        """SV Analysis GUIを起動"""
        try:
            import traceback
            from sv_analysis_gui import SVAnalysisGUI
            self.sv_window = SVAnalysisGUI()
            self.sv_window.show()
        except Exception as e:
            import traceback
            error_msg = f"SV Analysis GUIの起動に失敗:\n{str(e)}\n\n詳細:\n{traceback.format_exc()}"
            QMessageBox.critical(self, "Error", error_msg)

    def launch_cnv_analysis(self):
        """CNV Analysis GUIを起動"""
        try:
            from cnv_analysis_gui import CNVAnalysisGUI
            self.cnv_window = CNVAnalysisGUI()
            self.cnv_window.show()
        except Exception as e:
            import traceback
            error_msg = f"CNV Analysis GUIの起動に失敗:\n{str(e)}\n\n詳細:\n{traceback.format_exc()}"
            QMessageBox.critical(self, "Error", error_msg)

    def launch_repeat_analysis(self):
        """Repeat/ME Analysis GUIを起動"""
        try:
            from repeat_me_gui import RepeatMEGUI
            self.repeat_window = RepeatMEGUI()
            self.repeat_window.show()
        except Exception as e:
            import traceback
            error_msg = f"Repeat/ME Analysis GUIの起動に失敗:\n{str(e)}\n\n詳細:\n{traceback.format_exc()}"
            QMessageBox.critical(self, "Error", error_msg)

    def create_resource_tab(self):
        """リソース設定タブ（Hardware Settings）"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # スクロール可能にする
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # === ハードウェア情報表示 ===
        hw_info_group = QGroupBox("🖥️ ハードウェア情報 (自動検出)")
        hw_info_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #3498db;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 15px;
            }
            QGroupBox::title { color: #3498db; }
        """)
        hw_info_layout = QVBoxLayout()

        # ハードウェア情報を取得して表示
        self.hw_info_label = QLabel()
        self.hw_info_label.setStyleSheet("""
            QLabel {
                background-color: #f8f9fa;
                border: 1px solid #dee2e6;
                border-radius: 5px;
                padding: 15px;
                font-family: 'Courier New', monospace;
                font-size: 11px;
            }
        """)
        self.update_hardware_info()
        hw_info_layout.addWidget(self.hw_info_label)

        hw_info_group.setLayout(hw_info_layout)
        scroll_layout.addWidget(hw_info_group)

        # === GPU設定 ===
        gpu_group = QGroupBox("🎮 GPU設定")
        gpu_layout = QFormLayout()

        self.gpu_spin = QSpinBox()
        self.gpu_spin.setRange(1, 8)
        self.gpu_spin.setValue(1)
        self.gpu_spin.valueChanged.connect(lambda v: self.on_setting_changed("num_gpus", v))
        gpu_layout.addRow("使用GPU数:", self.gpu_spin)

        gpu_desc = QLabel("Parabricks (DeepVariant) で使用するGPU数")
        gpu_desc.setStyleSheet("color: #595959; font-size: 11px;")
        gpu_layout.addRow("", gpu_desc)

        gpu_group.setLayout(gpu_layout)
        scroll_layout.addWidget(gpu_group)

        # === CPU/スレッド設定 ===
        cpu_group = QGroupBox("⚙️ CPU/スレッド設定")
        cpu_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #1a8535;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 15px;
            }
            QGroupBox::title { color: #1a8535; }
        """)
        cpu_layout = QFormLayout()

        # 自動設定の説明
        auto_desc = QLabel("""
        <b>注意:</b> 以下の設定は自動最適化されます（システムの85%を使用）。
        <br>手動で変更する場合は、システムリソースを考慮してください。
        """)
        auto_desc.setStyleSheet("color: #e67e22; font-size: 11px; margin-bottom: 10px;")
        auto_desc.setWordWrap(True)
        cpu_layout.addRow("", auto_desc)

        self.cnvkit_threads_spin = QSpinBox()
        self.cnvkit_threads_spin.setRange(1, 64)
        self.cnvkit_threads_spin.setValue(4)
        self.cnvkit_threads_spin.valueChanged.connect(lambda v: self.on_setting_changed("cnvkit_threads", v))
        cpu_layout.addRow("CNVkitスレッド数:", self.cnvkit_threads_spin)

        self.fastp_threads_spin = QSpinBox()
        self.fastp_threads_spin.setRange(1, 64)
        self.fastp_threads_spin.setValue(8)
        self.fastp_threads_spin.valueChanged.connect(lambda v: self.on_setting_changed("fastp_threads", v))
        cpu_layout.addRow("fastpスレッド数:", self.fastp_threads_spin)

        # その他のスレッド設定（表示のみ、自動設定）
        cpu_info = QLabel("""
        <b>その他のツールのスレッド数（自動設定）:</b><br>
        • FastQC: ~67% of usable CPUs<br>
        • bgzip: 50% of usable CPUs<br>
        • bcftools: 33% of usable CPUs<br>
        • samtools: 33% of usable CPUs<br>
        • GATK: 50% of usable CPUs
        """)
        cpu_info.setStyleSheet("color: #595959; font-size: 10px; margin-top: 10px;")
        cpu_info.setWordWrap(True)
        cpu_layout.addRow("", cpu_info)

        cpu_group.setLayout(cpu_layout)
        scroll_layout.addWidget(cpu_group)

        # === VEP設定 ===
        vep_resource_group = QGroupBox("📚 VEPリソース設定")
        vep_resource_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #9b59b6;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 15px;
            }
            QGroupBox::title { color: #9b59b6; }
        """)
        vep_resource_layout = QFormLayout()

        vep_info = QLabel("""
        <b>VEP設定は使用可能RAMに基づいて自動最適化されます:</b><br>
        • 160GB+: 12フォーク、バッファサイズ15000<br>
        • 128-159GB: 10フォーク、バッファサイズ15000<br>
        • 64-127GB: 8フォーク、バッファサイズ10000<br>
        • 32-63GB: 6フォーク、バッファサイズ5000<br>
        • 32GB未満: 4フォーク、バッファサイズ5000<br>
        <br>
        <i>VEPは1フォークあたり約8-12GBのRAMを使用します。</i>
        """)
        vep_info.setStyleSheet("color: #595959; font-size: 10px;")
        vep_info.setWordWrap(True)
        vep_resource_layout.addRow("", vep_info)

        vep_resource_group.setLayout(vep_resource_layout)
        scroll_layout.addWidget(vep_resource_group)

        # === 推定所要時間 ===
        memory_group = QGroupBox("⏱️ 推定所要時間（目安）")
        memory_layout = QVBoxLayout()

        self.time_estimate_label = QLabel()
        self.update_time_estimate()
        memory_layout.addWidget(self.time_estimate_label)

        memory_group.setLayout(memory_layout)
        scroll_layout.addWidget(memory_group)

        scroll_layout.addStretch()

        scroll.setWidget(scroll_content)
        layout.addWidget(scroll)

        return widget

    def update_hardware_info(self):
        """ハードウェア情報を取得して表示"""
        info_lines = []
        info_lines.append("=" * 60)
        info_lines.append("Hardware Detection & Auto-Optimization")
        info_lines.append("=" * 60)
        info_lines.append("")

        # CPU情報
        try:
            total_cpus = os.cpu_count() or 1
            usable_cpus = int(total_cpus * 0.85)
            if usable_cpus < 4:
                usable_cpus = 4

            info_lines.append("CPU Information:")
            try:
                cpu_model = subprocess.check_output(
                    ["lscpu"], stderr=subprocess.DEVNULL
                ).decode().split("\n")
                for line in cpu_model:
                    if "Model name" in line:
                        model = line.split(":")[1].strip()
                        info_lines.append(f"  Model:        {model}")
                        break
            except:
                info_lines.append(f"  Model:        {platform.processor() or 'Unknown'}")

            info_lines.append(f"  Total Cores:  {total_cpus} cores")
            info_lines.append(f"  Usable CPUs:  {usable_cpus} cores (85% of total, reserved 15% for system)")
        except:
            info_lines.append("CPU Information: Unable to detect")

        info_lines.append("")

        # メモリ情報
        usable_ram_gb = None
        try:
            if PSUTIL_AVAILABLE:
                total_ram_gb = psutil.virtual_memory().total // (1024**3)
                available_ram_gb = psutil.virtual_memory().available // (1024**3)
                usable_ram_gb = int(available_ram_gb * 0.80)
                if usable_ram_gb < 8:
                    usable_ram_gb = 8

                info_lines.append("Memory Information:")
                info_lines.append(f"  Total RAM:    {total_ram_gb}GB")
                info_lines.append(f"  Available:    {available_ram_gb}GB")
                info_lines.append(f"  Usable RAM:   {usable_ram_gb}GB (80% of available, reserved 20% for system)")
            else:
                raise ImportError("psutil not available")
        except:
            try:
                # psutilがない場合はfreeコマンドを使用
                free_output = subprocess.check_output(
                    ["free", "-g"], stderr=subprocess.DEVNULL
                ).decode().split("\n")
                for line in free_output:
                    if line.startswith("Mem:"):
                        parts = line.split()
                        total_ram_gb = int(parts[1])
                        available_ram_gb = int(parts[6]) if len(parts) > 6 else total_ram_gb
                        usable_ram_gb = int(available_ram_gb * 0.80)
                        if usable_ram_gb < 8:
                            usable_ram_gb = 8
                        info_lines.append("Memory Information:")
                        info_lines.append(f"  Total RAM:    {total_ram_gb}GB")
                        info_lines.append(f"  Available:    {available_ram_gb}GB")
                        info_lines.append(f"  Usable RAM:   {usable_ram_gb}GB (80% of available, reserved 20% for system)")
                        break
            except Exception as e:
                info_lines.append("Memory Information: Unable to detect")
                usable_ram_gb = None

        info_lines.append("")

        # GPU情報
        num_gpus = 0
        vram_mb = 0
        try:
            gpu_output = subprocess.check_output(
                ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
                stderr=subprocess.DEVNULL
            ).decode().strip()
            
            if gpu_output:
                gpu_lines = gpu_output.split("\n")
                num_gpus = len(gpu_lines)
                info_lines.append("GPU Information:")
                for i, gpu_line in enumerate(gpu_lines, 1):
                    parts = gpu_line.split(", ")
                    if len(parts) >= 2:
                        gpu_name = parts[0].strip()
                        current_vram_mb = int(parts[1].strip())
                        vram_gb = current_vram_mb // 1024
                        info_lines.append(f"  GPU {i}:       {gpu_name}")
                        info_lines.append(f"  VRAM:         {current_vram_mb}MB ({vram_gb}GB)")
                        # 最初のGPUのVRAMを使用（複数GPUの場合は最初のGPUの設定を基準にする）
                        if i == 1:
                            vram_mb = current_vram_mb
                info_lines.append(f"  GPUs Found:   {num_gpus}")
            else:
                info_lines.append("GPU Information: Not detected (CPU-only mode)")
        except:
            info_lines.append("GPU Information: Not detected (CPU-only mode)")

        info_lines.append("")
        info_lines.append("=" * 60)

        # VEP設定の推定
        try:
            if usable_ram_gb is not None:
                if usable_ram_gb >= 160:
                    vep_fork = 20
                    vep_buffer = 15000
                elif usable_ram_gb >= 128:
                    vep_fork = 16
                    vep_buffer = 15000
                elif usable_ram_gb >= 64:
                    vep_fork = 10
                    vep_buffer = 10000
                elif usable_ram_gb >= 32:
                    vep_fork = 6
                    vep_buffer = 5000
                else:
                    vep_fork = 4
                    vep_buffer = 5000

                info_lines.append("")
                info_lines.append("Resource Allocation (Auto-optimized):")
                info_lines.append(f"  VEP Forks:          {vep_fork} (buffer_size={vep_buffer})")
                
                # GPU設定の推定
                if num_gpus > 0 and vram_mb > 0:
                    if vram_mb >= 20000:
                        gpu_mode = "High Performance"
                        bwa_streams = 2
                        dv_batch = 64
                    elif vram_mb >= 12000:
                        gpu_mode = "High Performance"
                        bwa_streams = 2
                        dv_batch = 32
                    elif vram_mb >= 8000:
                        gpu_mode = "Low Memory"
                        bwa_streams = 1
                        dv_batch = 16
                    else:
                        gpu_mode = "Low Memory"
                        bwa_streams = 1
                        dv_batch = 8
                    info_lines.append(f"  GPU Mode:          {gpu_mode}")
                    info_lines.append(f"  BWA Streams:       {bwa_streams}")
                    info_lines.append(f"  DeepVariant Batch:  {dv_batch}")
        except Exception as e:
            pass

        info_lines.append("=" * 60)

        self.hw_info_label.setText("\n".join(info_lines))

    def create_qc_tab(self):
        """QC設定タブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        # === スキップステップ設定 ===
        skip_group = QGroupBox("Skip Steps (ステップスキップ)")
        skip_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                border: 2px solid #e74c3c;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #e74c3c; }
        """)
        skip_layout = QGridLayout()

        # パイプラインステップのチェックボックス
        self.skip_step_checks = {}
        steps = [
            ("1a", "FastQC (raw)"),
            ("1b", "fastp QC"),
            ("1c", "FastQC (clean)"),
            ("2", "BAM creation"),
            ("3dv", "DeepVariant"),
            ("4dv", "GLnexus"),
            ("3gatk", "HaplotypeCaller"),
            ("4gatk", "Joint genotyping"),
            ("5", "Quality filtering"),
            ("6", "VEP annotation"),
            ("7", "AF filtering"),
            ("8", "Slivar"),
            ("9", "Exomiser"),
            ("10", "CNVkit"),
            ("11", "MultiQC"),
        ]

        for i, (step_id, step_name) in enumerate(steps):
            check = QCheckBox(f"{step_id}: {step_name}")
            check.toggled.connect(self.on_skip_step_changed)
            self.skip_step_checks[step_id] = check
            row = i // 3
            col = i % 3
            skip_layout.addWidget(check, row, col)

        # スキップステップのテキスト表示
        skip_layout.addWidget(QLabel("スキップするステップ:"), 6, 0)
        self.skip_steps_edit = QLineEdit()
        self.skip_steps_edit.setPlaceholderText("例: 1a,1b,1c")
        self.skip_steps_edit.textChanged.connect(self.on_skip_steps_text_changed)
        skip_layout.addWidget(self.skip_steps_edit, 6, 1, 1, 2)

        skip_group.setLayout(skip_layout)
        layout.addWidget(skip_group)

        # === Resume From 設定 ===
        resume_group = QGroupBox("Resume From (途中再開)")
        resume_layout = QHBoxLayout()

        resume_layout.addWidget(QLabel("再開ステップ:"))
        self.resume_combo = QComboBox()
        self.resume_combo.addItem("最初から開始", "")
        for step_id, step_name in steps:
            self.resume_combo.addItem(f"{step_id}: {step_name}", step_id)
        self.resume_combo.currentIndexChanged.connect(self.on_resume_changed)
        resume_layout.addWidget(self.resume_combo)
        resume_layout.addStretch()

        resume_group.setLayout(resume_layout)
        layout.addWidget(resume_group)

        # QC設定
        qc_group = QGroupBox("QC (Quality Control)")
        qc_layout = QVBoxLayout()

        self.skip_fastqc_check = QCheckBox("FastQCをスキップ")
        self.skip_fastqc_check.toggled.connect(lambda: self.on_setting_changed("skip_fastqc", self.skip_fastqc_check.isChecked()))
        qc_layout.addWidget(self.skip_fastqc_check)

        self.skip_multiqc_check = QCheckBox("MultiQCをスキップ")
        self.skip_multiqc_check.toggled.connect(lambda: self.on_setting_changed("skip_multiqc", self.skip_multiqc_check.isChecked()))
        qc_layout.addWidget(self.skip_multiqc_check)

        qc_desc = QLabel("""
        <b>注意:</b> QCをスキップすると実行時間が短縮されますが、
        データ品質の問題を見逃す可能性があります。
        臨床解析では必ずQCを実行することを推奨します。
        """)
        qc_desc.setStyleSheet("color: #e67e22;")
        qc_layout.addWidget(qc_desc)

        qc_group.setLayout(qc_layout)
        layout.addWidget(qc_group)

        # Exomiser設定
        exomiser_group = QGroupBox("Exomiser（表現型駆動解析）")
        exomiser_layout = QFormLayout()

        self.exomiser_check = QCheckBox("Exomiserを実行")
        self.exomiser_check.toggled.connect(lambda: self.on_setting_changed("run_exomiser", self.exomiser_check.isChecked()))
        exomiser_layout.addRow("", self.exomiser_check)

        # Priority algorithm
        self.exomiser_priority_combo = QComboBox()
        self.exomiser_priority_combo.addItems([
            "hiPhivePrioritiser (推奨)",
            "phenixPrioritiser",
            "phivePrioritiser"
        ])
        self.exomiser_priority_combo.currentIndexChanged.connect(self.on_exomiser_priority_changed)
        exomiser_layout.addRow("優先度アルゴリズム:", self.exomiser_priority_combo)

        # Pathogenicity sources
        path_sources_widget = QWidget()
        path_sources_layout = QVBoxLayout(path_sources_widget)
        path_sources_layout.setContentsMargins(0, 0, 0, 0)

        self.path_revel_check = QCheckBox("REVEL")
        self.path_revel_check.setChecked(True)
        self.path_mvp_check = QCheckBox("MVP")
        self.path_mvp_check.setChecked(True)
        self.path_cadd_check = QCheckBox("CADD")
        self.path_mpc_check = QCheckBox("MPC")
        self.path_am_check = QCheckBox("AlphaMissense")

        for check in [self.path_revel_check, self.path_mvp_check, self.path_cadd_check,
                      self.path_mpc_check, self.path_am_check]:
            check.toggled.connect(self.on_pathogenicity_sources_changed)
            path_sources_layout.addWidget(check)

        exomiser_layout.addRow("病原性スコア:", path_sources_widget)

        exomiser_desc = QLabel("""
        <b>hiPhivePrioritiser:</b> HPO表現型マッチング（推奨）
        <br><b>病原性スコア:</b> REVEL/MVPは必須、他はオプション
        """)
        exomiser_desc.setStyleSheet("color: #595959; font-size: 11px;")
        exomiser_desc.setWordWrap(True)
        exomiser_layout.addRow("", exomiser_desc)

        exomiser_group.setLayout(exomiser_layout)
        layout.addWidget(exomiser_group)

        layout.addStretch()
        return widget

    def create_nextflow_tab(self):
        """Nextflow 実行設定タブ"""
        widget = QWidget()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)

        content = QWidget()
        layout = QVBoxLayout(content)

        # ── 実行エンジン選択 ──────────────────────────────────────────────
        engine_group = QGroupBox("実行エンジン")
        engine_layout = QVBoxLayout()

        self.engine_bash_radio = QRadioButton("Bash スクリプト（従来モード）")
        self.engine_bash_radio.setChecked(True)
        self.engine_bash_radio.setAccessibleName("Bash execution engine")
        self.engine_bash_radio.setToolTip("既存のシェルスクリプトを直接実行します")
        self.engine_nf_radio = QRadioButton("Nextflow DSL2（推奨・再現性向上）")
        self.engine_nf_radio.setAccessibleName("Nextflow execution engine")
        self.engine_nf_radio.setToolTip("Nextflow DSL2パイプラインで再現性・ポータビリティが向上します")

        engine_btn_group = QButtonGroup(self)
        engine_btn_group.addButton(self.engine_bash_radio, 0)
        engine_btn_group.addButton(self.engine_nf_radio, 1)

        engine_desc = QLabel(
            "<b>Bash:</b> 既存のシェルスクリプトをそのまま実行。"
            "<br><b>Nextflow:</b> DSL2パイプラインで再現性・ポータビリティ向上。"
            " プロファイルで実行環境を切り替え可能。"
        )
        engine_desc.setWordWrap(True)
        engine_desc.setStyleSheet("color: #595959; font-size: 11px; padding: 5px;")

        engine_layout.addWidget(self.engine_bash_radio)
        engine_layout.addWidget(self.engine_nf_radio)
        engine_layout.addWidget(engine_desc)
        engine_group.setLayout(engine_layout)
        layout.addWidget(engine_group)

        # ── Nextflow プロファイル ─────────────────────────────────────────
        profile_group = QGroupBox("Nextflow プロファイル")
        profile_layout = QGridLayout()

        self.nf_profile_conda = QCheckBox("conda - Conda環境を使用")
        self.nf_profile_conda.setChecked(True)
        self.nf_profile_conda.setAccessibleName("Conda profile")
        self.nf_profile_gpu = QCheckBox("gpu - GPU加速を有効化")
        self.nf_profile_gpu.setChecked(True)
        self.nf_profile_gpu.setAccessibleName("GPU profile")
        self.nf_profile_local = QCheckBox("local - ローカルリソース設定")
        self.nf_profile_local.setChecked(True)
        self.nf_profile_local.setAccessibleName("Local profile")
        self.nf_profile_docker = QCheckBox("docker - Dockerコンテナ")
        self.nf_profile_docker.setAccessibleName("Docker profile")
        self.nf_profile_singularity = QCheckBox("singularity - Singularityコンテナ")
        self.nf_profile_singularity.setAccessibleName("Singularity profile")
        self.nf_profile_test = QCheckBox("test - CIテスト用（最小データ）")
        self.nf_profile_test.setAccessibleName("Test profile")

        profile_layout.addWidget(self.nf_profile_conda, 0, 0)
        profile_layout.addWidget(self.nf_profile_gpu, 0, 1)
        profile_layout.addWidget(self.nf_profile_local, 1, 0)
        profile_layout.addWidget(self.nf_profile_docker, 1, 1)
        profile_layout.addWidget(self.nf_profile_singularity, 2, 0)
        profile_layout.addWidget(self.nf_profile_test, 2, 1)

        profile_group.setLayout(profile_layout)
        layout.addWidget(profile_group)

        # ── 実行オプション ────────────────────────────────────────────────
        option_group = QGroupBox("実行オプション")
        option_layout = QFormLayout()

        self.nf_resume_check = QCheckBox("前回の実行を再開する (-resume)")
        self.nf_resume_check.setAccessibleName("Resume previous Nextflow run")
        self.nf_resume_check.setToolTip("-resume フラグでキャッシュされた結果を再利用します")
        option_layout.addRow("Resume:", self.nf_resume_check)

        self.nf_work_dir_edit = QLineEdit()
        self.nf_work_dir_edit.setPlaceholderText("（空欄でNextflowデフォルト: ./work）")
        self.nf_work_dir_edit.setAccessibleName("Nextflow work directory")
        nf_work_browse = QPushButton("参照...")
        nf_work_browse.setAccessibleName("Browse work directory")
        nf_work_browse.setStyleSheet("QPushButton:focus { border: 2px solid #1a73e8; outline: none; }")
        nf_work_browse.clicked.connect(self._browse_nf_work_dir)
        work_row = QHBoxLayout()
        work_row.addWidget(self.nf_work_dir_edit)
        work_row.addWidget(nf_work_browse)
        option_layout.addRow("Work ディレクトリ:", work_row)

        option_group.setLayout(option_layout)
        layout.addWidget(option_group)

        # ── パス設定 ──────────────────────────────────────────────────────
        path_group = QGroupBox("パス設定")
        path_layout = QFormLayout()

        self.nf_binary_edit = QLineEdit()
        self.nf_binary_edit.setPlaceholderText("（空欄で自動検出）")
        self.nf_binary_edit.setAccessibleName("Nextflow binary path")
        nf_bin_row = QHBoxLayout()
        nf_bin_row.addWidget(self.nf_binary_edit)
        nf_bin_browse = QPushButton("参照...")
        nf_bin_browse.setAccessibleName("Browse Nextflow binary")
        nf_bin_browse.setStyleSheet("QPushButton:focus { border: 2px solid #1a73e8; outline: none; }")
        nf_bin_browse.clicked.connect(self._browse_nf_binary)
        nf_bin_row.addWidget(nf_bin_browse)
        nf_auto_btn = QPushButton("自動検出")
        nf_auto_btn.setAccessibleName("Auto-detect Nextflow binary")
        nf_auto_btn.setStyleSheet("QPushButton:focus { border: 2px solid #1a73e8; outline: none; }")
        nf_auto_btn.clicked.connect(self._auto_detect_nf_binary)
        nf_bin_row.addWidget(nf_auto_btn)
        path_layout.addRow("Nextflow バイナリ:", nf_bin_row)

        self.nf_main_nf_edit = QLineEdit("/home/user/NGS/nextflow/main.nf")
        self.nf_main_nf_edit.setAccessibleName("Nextflow main.nf path")
        nf_main_row = QHBoxLayout()
        nf_main_row.addWidget(self.nf_main_nf_edit)
        nf_main_browse = QPushButton("参照...")
        nf_main_browse.setAccessibleName("Browse main.nf file")
        nf_main_browse.setStyleSheet("QPushButton:focus { border: 2px solid #1a73e8; outline: none; }")
        nf_main_browse.clicked.connect(self._browse_nf_main)
        nf_main_row.addWidget(nf_main_browse)
        path_layout.addRow("main.nf パス:", nf_main_row)

        path_group.setLayout(path_layout)
        layout.addWidget(path_group)

        # ── リソース制限 ──────────────────────────────────────────────────
        resource_group = QGroupBox("リソース制限")
        resource_layout = QFormLayout()

        self.nf_max_cpus_spin = QSpinBox()
        self.nf_max_cpus_spin.setRange(1, 128)
        self.nf_max_cpus_spin.setValue(20)
        self.nf_max_cpus_spin.setAccessibleName("Maximum CPUs")
        self.nf_max_cpus_spin.setToolTip("Nextflow max_cpus パラメータ")
        resource_layout.addRow("Max CPUs:", self.nf_max_cpus_spin)

        self.nf_max_memory_spin = QSpinBox()
        self.nf_max_memory_spin.setRange(1, 1024)
        self.nf_max_memory_spin.setValue(178)
        self.nf_max_memory_spin.setSuffix(" GB")
        self.nf_max_memory_spin.setAccessibleName("Maximum memory in GB")
        self.nf_max_memory_spin.setToolTip("Nextflow max_memory パラメータ")
        resource_layout.addRow("Max Memory:", self.nf_max_memory_spin)

        resource_group.setLayout(resource_layout)
        layout.addWidget(resource_group)

        layout.addStretch()
        scroll.setWidget(content)

        outer_layout = QVBoxLayout(widget)
        outer_layout.addWidget(scroll)
        return widget

    def _browse_nf_work_dir(self):
        """Nextflow work ディレクトリを選択"""
        d = QFileDialog.getExistingDirectory(self, "Work ディレクトリ選択")
        if d:
            self.nf_work_dir_edit.setText(d)

    def _browse_nf_binary(self):
        """Nextflow バイナリを選択"""
        f, _ = QFileDialog.getOpenFileName(self, "Nextflow バイナリ選択")
        if f:
            self.nf_binary_edit.setText(f)

    def _browse_nf_main(self):
        """main.nf を選択"""
        f, _ = QFileDialog.getOpenFileName(
            self, "main.nf 選択", "", "Nextflow (*.nf);;All (*)"
        )
        if f:
            self.nf_main_nf_edit.setText(f)

    def _auto_detect_nf_binary(self):
        """Nextflow バイナリを自動検出"""
        try:
            from core.nextflow_utils import find_nextflow_binary
        except ImportError:
            from .core.nextflow_utils import find_nextflow_binary

        path = find_nextflow_binary()
        if path:
            self.nf_binary_edit.setText(path)
            self.status_label.setText(f"Nextflow 検出: {path}")
        else:
            self.status_label.setText("Nextflow が見つかりませんでした")

    @staticmethod
    def _sanitize_path(path_str: str) -> str:
        """パス入力をサニタイズ（コマンドインジェクション防止）

        危険な文字を含むパスは空文字列を返す（部分除去ではなく拒否）。
        """
        import re
        # 空文字はそのまま返す
        if not path_str:
            return path_str
        # Null byte injection 防止
        if '\x00' in path_str:
            return ''
        # シェルメタ文字を含むパスは拒否（除去ではなく完全拒否）
        if re.search(r'[;|&`$(){}\[\]!><\'\"\\]', path_str):
            return ''
        # パストラバーサル正規化
        return os.path.normpath(path_str)

    def get_nextflow_settings(self) -> dict:
        """Nextflow タブの設定を辞書で返す"""
        # プロファイルリスト構築
        profiles = []
        if self.nf_profile_conda.isChecked():
            profiles.append("conda")
        if self.nf_profile_gpu.isChecked():
            profiles.append("gpu")
        if self.nf_profile_local.isChecked():
            profiles.append("local")
        if self.nf_profile_docker.isChecked():
            profiles.append("docker")
        if self.nf_profile_singularity.isChecked():
            profiles.append("singularity")
        if self.nf_profile_test.isChecked():
            profiles.append("test")

        return {
            "execution_engine": "nextflow" if self.engine_nf_radio.isChecked() else "bash",
            "nf_profiles": profiles,
            "nf_resume": self.nf_resume_check.isChecked(),
            "nf_work_dir": self._sanitize_path(self.nf_work_dir_edit.text().strip()),
            "nf_binary": self._sanitize_path(self.nf_binary_edit.text().strip()),
            "nf_main_nf": self._sanitize_path(self.nf_main_nf_edit.text().strip()) or "/home/user/NGS/nextflow/main.nf",
            "nf_max_cpus": self.nf_max_cpus_spin.value(),
            "nf_max_memory": self.nf_max_memory_spin.value(),
        }

    def apply_nextflow_settings(self, nf_settings: dict):
        """Nextflow 設定を UI に反映"""
        engine = nf_settings.get("execution_engine", "bash")
        if engine == "nextflow":
            self.engine_nf_radio.setChecked(True)
        else:
            self.engine_bash_radio.setChecked(True)

        profiles = nf_settings.get("nf_profiles", ["conda", "gpu", "local"])
        self.nf_profile_conda.setChecked("conda" in profiles)
        self.nf_profile_gpu.setChecked("gpu" in profiles)
        self.nf_profile_local.setChecked("local" in profiles)
        self.nf_profile_docker.setChecked("docker" in profiles)
        self.nf_profile_singularity.setChecked("singularity" in profiles)
        self.nf_profile_test.setChecked("test" in profiles)

        self.nf_resume_check.setChecked(nf_settings.get("nf_resume", True))
        self.nf_work_dir_edit.setText(nf_settings.get("nf_work_dir", ""))
        self.nf_binary_edit.setText(nf_settings.get("nf_binary", ""))
        self.nf_main_nf_edit.setText(
            nf_settings.get("nf_main_nf", "/home/user/NGS/nextflow/main.nf")
        )
        self.nf_max_cpus_spin.setValue(nf_settings.get("nf_max_cpus", 20))
        self.nf_max_memory_spin.setValue(nf_settings.get("nf_max_memory", 178))

    def create_filter_settings_tab(self):
        """Filter Settings タブ - パース解析・病原性フィルター設定"""
        widget = QWidget()
        main_layout = QVBoxLayout(widget)

        # サブタブウィジェット
        filter_subtabs = QTabWidget()
        filter_subtabs.setStyleSheet("""
            QTabWidget::pane { border: 1px solid #3498db; border-radius: 3px; }
            QTabBar::tab { padding: 8px 16px; font-weight: bold; background-color: #ecf0f1; }
            QTabBar::tab:selected { background-color: #3498db; color: white; }
        """)

        # ========================================
        # サブタブ1: Parse Settings (パース解析設定)
        # ========================================
        parse_subtab_widget = QWidget()
        parse_subtab_layout = QVBoxLayout(parse_subtab_widget)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll_content = QWidget()
        layout = QVBoxLayout(scroll_content)

        # === パース方式 (固定: pysam) ===
        method_info = QLabel(
            "<b>📂 パース方式: pysam (固定)</b><br>"
            "<span style='color: #1a8535;'>✓ Python pysamによる高速・安定なVCFパース</span><br>"
            "<span style='color: #595959; font-size: 11px;'>"
            "・CSQフィールドの正確なパース<br>"
            "・早期リターン/コンティニューで最適化<br>"
            "・正規表現の事前コンパイル<br>"
            "・バッチ処理による効率化"
            "</span>"
        )
        method_info.setStyleSheet("""
            QLabel {
                background-color: #e8f8f5;
                border: 2px solid #1abc9c;
                border-radius: 8px;
                padding: 12px;
                margin-bottom: 10px;
            }
        """)
        method_info.setWordWrap(True)
        layout.addWidget(method_info)

        # === AF フィルタ設定 ===
        af_group = QGroupBox("🧪 Allele Frequency (AF) フィルタ")
        af_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #9b59b6;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #9b59b6;
            }
        """)
        af_layout = QFormLayout()

        # AFフィルタリングカラム選択
        self.af_column_combo = QComboBox()
        self.af_column_combo.addItem("MAX_AF (VEP統合 - 推奨)", "MAX_AF")
        self.af_column_combo.addItem("gnomAD4.1_joint_POPMAX_AF", "gnomAD4_POPMAX")
        self.af_column_combo.addItem("gnomAD4.1_joint_AF", "gnomAD4_AF")
        self.af_column_combo.addItem("gnomADe_AF + gnomADg_AF (VEP標準)", "gnomAD_VEP")
        self.af_column_combo.addItem("全カラム統合 (最も厳格)", "ALL")
        self.af_column_combo.setToolTip(
            "AFフィルタリングに使用するカラムを選択:\n"
            "・MAX_AF: VEPが計算した全ソースの最大AF (推奨)\n"
            "・gnomAD4_POPMAX: dbNSFPのgnomAD v4.1 POPMAX AF\n"
            "・gnomAD4_AF: dbNSFPのgnomAD v4.1 全体AF\n"
            "・gnomAD_VEP: VEP標準のgnomAD exome/genome AF\n"
            "・ALL: 上記全てをチェック (最も厳格)"
        )
        self.af_column_combo.currentIndexChanged.connect(
            lambda: self.on_setting_changed("af_filter_column", self.af_column_combo.currentData())
        )
        af_layout.addRow("AFカラム:", self.af_column_combo)

        self.parse_af_spin = QDoubleSpinBox()
        self.parse_af_spin.setRange(0.0001, 0.1)
        self.parse_af_spin.setSingleStep(0.001)
        self.parse_af_spin.setDecimals(4)
        self.parse_af_spin.setValue(0.01)
        self.parse_af_spin.setToolTip("選択したAFカラムの最大閾値")
        self.parse_af_spin.valueChanged.connect(lambda v: self.on_setting_changed("parse_af_max", v))
        af_layout.addRow("MAX AF 閾値:", self.parse_af_spin)

        self.parse_nhomalt_spin = QSpinBox()
        self.parse_nhomalt_spin.setRange(0, 100)
        self.parse_nhomalt_spin.setValue(5)
        self.parse_nhomalt_spin.setToolTip("gnomAD nhomalt (ホモ接合体数) の最大値")
        self.parse_nhomalt_spin.valueChanged.connect(lambda v: self.on_setting_changed("parse_nhomalt_max", v))
        af_layout.addRow("nhomalt 最大:", self.parse_nhomalt_spin)

        af_presets_layout = QHBoxLayout()
        af_001_btn = QPushButton("0.01 (1%)")
        af_001_btn.clicked.connect(lambda: self.parse_af_spin.setValue(0.01))
        af_0001_btn = QPushButton("0.001 (0.1%)")
        af_0001_btn.clicked.connect(lambda: self.parse_af_spin.setValue(0.001))
        af_00001_btn = QPushButton("0.0001 (0.01%)")
        af_00001_btn.clicked.connect(lambda: self.parse_af_spin.setValue(0.0001))
        for btn in [af_001_btn, af_0001_btn, af_00001_btn]:
            btn.setStyleSheet("padding: 5px 10px; font-size: 11px;")
            af_presets_layout.addWidget(btn)
        af_layout.addRow("プリセット:", af_presets_layout)

        af_group.setLayout(af_layout)
        layout.addWidget(af_group)

        # === Excel出力設定 ===
        excel_group = QGroupBox("📈 Excel出力設定")
        excel_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #1a8535;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #1a8535;
            }
        """)
        excel_layout = QVBoxLayout()

        # Excel カラムモード選択
        excel_mode_layout = QHBoxLayout()
        excel_mode_label = QLabel("<b>Excelカラムモード:</b>")
        excel_mode_layout.addWidget(excel_mode_label)
        self.excel_mode_combo = QComboBox()
        self.excel_mode_combo.addItem("Standard (臨床推奨 ~100カラム)", "standard")
        self.excel_mode_combo.addItem("Minimal (必須のみ ~50カラム)", "minimal")
        self.excel_mode_combo.addItem("Comprehensive (全カラム ~250+)", "comprehensive")
        self.excel_mode_combo.setToolTip(
            "Excelに出力するカラム数を選択します:\n"
            "  Standard: 臨床で最もよく使うカラム (~100カラム)\n"
            "  Minimal: 基本情報のみ (~50カラム)\n"
            "  Comprehensive: VCF内の全カラムを出力 (~250+カラム)")
        self.excel_mode_combo.currentIndexChanged.connect(
            lambda i: self.on_setting_changed("excel_mode", self.excel_mode_combo.itemData(i)))
        excel_mode_layout.addWidget(self.excel_mode_combo)
        excel_mode_layout.addStretch()
        excel_layout.addLayout(excel_mode_layout)

        # VEPプリセットとExcelモードの関係説明
        excel_mode_desc = QLabel(
            "<small><i>"
            "VEPプリセット = VCFに含まれるアノテーション数 (計算リソースに影響)<br>"
            "Excelモード = Excelに表示するカラム数 (見やすさに影響)<br>"
            "例: VEP=COMPREHENSIVE + Excel=Standard → 全計算、主要カラムのみ表示"
            "</i></small>")
        excel_mode_desc.setStyleSheet("color: #7f8c8d; margin: 0 0 8px 4px;")
        excel_layout.addWidget(excel_mode_desc)

        # 区切り線
        mode_sep = QFrame()
        mode_sep.setFrameShape(QFrame.HLine)
        mode_sep.setStyleSheet("background-color: #bdc3c7; margin: 5px 0;")
        excel_layout.addWidget(mode_sep)

        # 基本Excel出力
        basic_excel_label = QLabel("<b>基本出力:</b>")
        excel_layout.addWidget(basic_excel_label)

        self.excel_vep_full_check = QCheckBox("VEP Full (全バリアント)")
        self.excel_vep_full_check.setChecked(True)
        self.excel_vep_full_check.toggled.connect(lambda v: self.on_setting_changed("excel_vep_full", v))
        excel_layout.addWidget(self.excel_vep_full_check)

        self.excel_af_filtered_check = QCheckBox("AF Filtered (アレル頻度フィルタ済み)")
        self.excel_af_filtered_check.setChecked(True)
        self.excel_af_filtered_check.toggled.connect(lambda v: self.on_setting_changed("excel_af_filtered", v))
        excel_layout.addWidget(self.excel_af_filtered_check)

        self.excel_slivar_check = QCheckBox("Slivar (遺伝形式解析結果)")
        self.excel_slivar_check.setChecked(True)
        self.excel_slivar_check.toggled.connect(lambda v: self.on_setting_changed("excel_slivar", v))
        excel_layout.addWidget(self.excel_slivar_check)

        # 区切り線
        separator = QFrame()
        separator.setFrameShape(QFrame.HLine)
        separator.setStyleSheet("background-color: #bdc3c7; margin: 5px 0;")
        excel_layout.addWidget(separator)

        # 病原性フィルター別Excel出力
        pathogenic_excel_label = QLabel("<b>病原性フィルター別出力:</b>")
        excel_layout.addWidget(pathogenic_excel_label)

        # 臨床的意義フィルター
        clinical_sublabel = QLabel("  🏥 臨床的意義:")
        clinical_sublabel.setStyleSheet("color: #c0392b; font-weight: bold;")
        excel_layout.addWidget(clinical_sublabel)

        self.excel_clinvar_plp_check = QCheckBox("    ClinVar P/LP (病原性/病原性疑い)")
        self.excel_clinvar_plp_check.setChecked(True)
        self.excel_clinvar_plp_check.toggled.connect(lambda v: self.on_setting_changed("excel_clinvar_plp", v))
        excel_layout.addWidget(self.excel_clinvar_plp_check)

        self.excel_hgmd_dm_check = QCheckBox("    HGMD DM (Disease Mutation)")
        self.excel_hgmd_dm_check.setChecked(True)
        self.excel_hgmd_dm_check.toggled.connect(lambda v: self.on_setting_changed("excel_hgmd_dm", v))
        excel_layout.addWidget(self.excel_hgmd_dm_check)

        # 機能予測フィルター
        func_sublabel = QLabel("  🧪 機能予測:")
        func_sublabel.setStyleSheet("color: #2980b9; font-weight: bold;")
        excel_layout.addWidget(func_sublabel)

        self.excel_high_impact_check = QCheckBox("    HIGH Impact (高影響バリアント)")
        self.excel_high_impact_check.setChecked(True)
        self.excel_high_impact_check.toggled.connect(lambda v: self.on_setting_changed("excel_high_impact", v))
        excel_layout.addWidget(self.excel_high_impact_check)

        self.excel_alphamissense_check = QCheckBox("    AlphaMissense (AI予測)")
        self.excel_alphamissense_check.setChecked(True)
        self.excel_alphamissense_check.toggled.connect(lambda v: self.on_setting_changed("excel_alphamissense", v))
        excel_layout.addWidget(self.excel_alphamissense_check)

        self.excel_spliceai_check = QCheckBox("    SpliceAI (スプライシング予測)")
        self.excel_spliceai_check.setChecked(True)
        self.excel_spliceai_check.toggled.connect(lambda v: self.on_setting_changed("excel_spliceai", v))
        excel_layout.addWidget(self.excel_spliceai_check)

        self.excel_revel_check = QCheckBox("    REVEL (メタ予測スコア)")
        self.excel_revel_check.setChecked(True)
        self.excel_revel_check.toggled.connect(lambda v: self.on_setting_changed("excel_revel", v))
        excel_layout.addWidget(self.excel_revel_check)

        self.excel_cadd_check = QCheckBox("    CADD (複合アノテーション)")
        self.excel_cadd_check.setChecked(True)
        self.excel_cadd_check.toggled.connect(lambda v: self.on_setting_changed("excel_cadd", v))
        excel_layout.addWidget(self.excel_cadd_check)

        self.excel_popeve_check = QCheckBox("    popEVE (集団進化予測)")
        self.excel_popeve_check.setChecked(False)
        self.excel_popeve_check.toggled.connect(lambda v: self.on_setting_changed("excel_popeve", v))
        excel_layout.addWidget(self.excel_popeve_check)

        # 区切り線
        separator2 = QFrame()
        separator2.setFrameShape(QFrame.HLine)
        separator2.setStyleSheet("background-color: #bdc3c7; margin: 5px 0;")
        excel_layout.addWidget(separator2)

        # Excel表示オプション
        display_label = QLabel("<b>表示オプション:</b>")
        excel_layout.addWidget(display_label)

        self.excel_row_highlight_check = QCheckBox("行ハイライト (P/LP=赤, HGMD=ピンク, AM=オレンジ, SpliceAI=黄)")
        self.excel_row_highlight_check.setChecked(True)
        self.excel_row_highlight_check.toggled.connect(lambda v: self.on_setting_changed("excel_row_highlight", v))
        excel_layout.addWidget(self.excel_row_highlight_check)

        # 全選択/全解除ボタン
        btn_layout = QHBoxLayout()
        select_all_btn = QPushButton("全選択")
        select_all_btn.setStyleSheet("padding: 3px 10px;")
        select_all_btn.clicked.connect(self.select_all_excel)
        btn_layout.addWidget(select_all_btn)

        deselect_all_btn = QPushButton("全解除")
        deselect_all_btn.setStyleSheet("padding: 3px 10px;")
        deselect_all_btn.clicked.connect(self.deselect_all_excel)
        btn_layout.addWidget(deselect_all_btn)
        btn_layout.addStretch()
        excel_layout.addLayout(btn_layout)

        excel_group.setLayout(excel_layout)
        layout.addWidget(excel_group)

        layout.addStretch()

        scroll.setWidget(scroll_content)
        parse_subtab_layout.addWidget(scroll)

        # Parse Settings サブタブを追加
        filter_subtabs.addTab(parse_subtab_widget, "Parse Settings")

        # ========================================
        # サブタブ2: Pathogenicity Filter (病原性フィルター)
        # ========================================
        pathogenic_subtab = QWidget()
        pathogenic_main_layout = QVBoxLayout(pathogenic_subtab)

        pathogenic_scroll = QScrollArea()
        pathogenic_scroll.setWidgetResizable(True)
        pathogenic_scroll.setFrameShape(QFrame.NoFrame)
        pathogenic_content = QWidget()
        pathogenic_layout = QVBoxLayout(pathogenic_content)

        # === 臨床的意義フィルタ ===
        clinical_group = QGroupBox("🏥 臨床的意義フィルタ")
        clinical_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #e74c3c;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #e74c3c;
            }
        """)
        clinical_layout = QVBoxLayout()

        self.filter_plp_check = QCheckBox("ClinVar P/LP (Pathogenic/Likely Pathogenic) を抽出")
        self.filter_plp_check.setChecked(True)
        self.filter_plp_check.setStyleSheet("color: #c0392b; font-weight: bold;")
        self.filter_plp_check.toggled.connect(lambda v: self.on_setting_changed("filter_clinvar_plp", v))
        clinical_layout.addWidget(self.filter_plp_check)

        self.filter_hgmd_check = QCheckBox("HGMD DM (Disease-causing Mutation) を抽出")
        self.filter_hgmd_check.setChecked(True)
        self.filter_hgmd_check.setStyleSheet("color: #8e44ad; font-weight: bold;")
        self.filter_hgmd_check.toggled.connect(lambda v: self.on_setting_changed("filter_hgmd_dm", v))
        clinical_layout.addWidget(self.filter_hgmd_check)

        clinical_desc = QLabel("✔ チェックした項目は個別のExcelファイルとして出力されます")
        clinical_desc.setStyleSheet("color: #595959; font-size: 11px; margin-top: 5px;")
        clinical_layout.addWidget(clinical_desc)

        clinical_group.setLayout(clinical_layout)
        pathogenic_layout.addWidget(clinical_group)

        # 病原性フィルター選択グループ
        filter_group = QGroupBox("🔬 高ダメージバリアント抽出フィルター")
        filter_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #e74c3c;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #e74c3c; }
        """)
        filter_grid = QGridLayout()

        self.pathogenic_clinvar_cb = QCheckBox("ClinVar P/LP")
        self.pathogenic_clinvar_cb.setChecked(True)
        self.pathogenic_clinvar_cb.setToolTip("ClinVar Pathogenic/Likely Pathogenic バリアントを抽出")
        self.pathogenic_clinvar_cb.toggled.connect(lambda v: self.on_setting_changed("filter_clinvar_plp", v))
        filter_grid.addWidget(self.pathogenic_clinvar_cb, 0, 0)

        self.pathogenic_hgmd_cb = QCheckBox("HGMD DM")
        self.pathogenic_hgmd_cb.setChecked(True)
        self.pathogenic_hgmd_cb.setToolTip("HGMD Disease-causing Mutation バリアントを抽出")
        self.pathogenic_hgmd_cb.toggled.connect(lambda v: self.on_setting_changed("filter_hgmd_dm", v))
        filter_grid.addWidget(self.pathogenic_hgmd_cb, 0, 1)

        self.pathogenic_alphamissense_cb = QCheckBox("AlphaMissense")
        self.pathogenic_alphamissense_cb.setChecked(True)
        self.pathogenic_alphamissense_cb.setToolTip("AlphaMissense pathogenic予測バリアントを抽出")
        self.pathogenic_alphamissense_cb.toggled.connect(lambda v: self.on_setting_changed("filter_alphamissense", v))
        filter_grid.addWidget(self.pathogenic_alphamissense_cb, 0, 2)

        self.pathogenic_spliceai_cb = QCheckBox("SpliceAI")
        self.pathogenic_spliceai_cb.setChecked(True)
        self.pathogenic_spliceai_cb.setToolTip("SpliceAI高スコアバリアントを抽出")
        self.pathogenic_spliceai_cb.toggled.connect(lambda v: self.on_setting_changed("filter_spliceai", v))
        filter_grid.addWidget(self.pathogenic_spliceai_cb, 1, 0)

        self.pathogenic_popeve_cb = QCheckBox("PopEVE")
        self.pathogenic_popeve_cb.setChecked(False)
        self.pathogenic_popeve_cb.setToolTip("PopEVE (Population-aware EVE) スコアでフィルタリング\n※実験的機能")
        self.pathogenic_popeve_cb.toggled.connect(lambda v: self.on_setting_changed("filter_popeve", v))
        filter_grid.addWidget(self.pathogenic_popeve_cb, 1, 1)

        self.pathogenic_revel_cb = QCheckBox("REVEL")
        self.pathogenic_revel_cb.setChecked(True)
        self.pathogenic_revel_cb.setToolTip("REVEL高スコアバリアントを抽出")
        self.pathogenic_revel_cb.toggled.connect(lambda v: self.on_setting_changed("filter_revel", v))
        filter_grid.addWidget(self.pathogenic_revel_cb, 1, 2)

        self.pathogenic_cadd_cb = QCheckBox("CADD")
        self.pathogenic_cadd_cb.setChecked(True)
        self.pathogenic_cadd_cb.setToolTip("CADD高スコアバリアントを抽出")
        self.pathogenic_cadd_cb.toggled.connect(lambda v: self.on_setting_changed("filter_cadd", v))
        filter_grid.addWidget(self.pathogenic_cadd_cb, 2, 0)

        filter_group.setLayout(filter_grid)
        pathogenic_layout.addWidget(filter_group)

        # === 病原性予測フィルタ有効/無効設定 ===
        pathogenicity_enable_group = QGroupBox("🔬 病原性予測フィルタ有効化")
        pathogenicity_enable_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #e67e22;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title {
                color: #e67e22;
            }
        """)
        path_enable_layout = QFormLayout()

        # AlphaMissense
        am_enable_layout = QHBoxLayout()
        self.filter_am_check = QCheckBox("有効")
        self.filter_am_check.setChecked(True)
        self.filter_am_check.toggled.connect(lambda v: self.on_setting_changed("filter_alphamissense", v))
        am_enable_layout.addWidget(self.filter_am_check)
        am_enable_layout.addStretch()
        path_enable_layout.addRow("AlphaMissense:", am_enable_layout)

        # SpliceAI
        splice_enable_layout = QHBoxLayout()
        self.filter_spliceai_check = QCheckBox("有効")
        self.filter_spliceai_check.setChecked(True)
        self.filter_spliceai_check.toggled.connect(lambda v: self.on_setting_changed("filter_spliceai", v))
        splice_enable_layout.addWidget(self.filter_spliceai_check)
        splice_enable_layout.addStretch()
        path_enable_layout.addRow("SpliceAI:", splice_enable_layout)

        # popEVE
        popeve_enable_layout = QHBoxLayout()
        self.filter_popeve_check = QCheckBox("有効")
        self.filter_popeve_check.setChecked(False)
        self.filter_popeve_check.toggled.connect(lambda v: self.on_setting_changed("filter_popeve", v))
        popeve_enable_layout.addWidget(self.filter_popeve_check)
        popeve_enable_layout.addStretch()
        path_enable_layout.addRow("popEVE:", popeve_enable_layout)

        pathogenicity_enable_group.setLayout(path_enable_layout)
        pathogenic_layout.addWidget(pathogenicity_enable_group)

        # 閾値設定グループ
        threshold_group = QGroupBox("📈 スコア閾値設定")
        threshold_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #e67e22;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #e67e22; }
        """)
        threshold_grid = QGridLayout()

        # SpliceAI閾値
        threshold_grid.addWidget(QLabel("SpliceAI:"), 0, 0)
        self.pathogenic_spliceai_spin = QDoubleSpinBox()
        self.pathogenic_spliceai_spin.setRange(0.0, 1.0)
        self.pathogenic_spliceai_spin.setValue(0.5)
        self.pathogenic_spliceai_spin.setDecimals(2)
        self.pathogenic_spliceai_spin.setSingleStep(0.05)
        self.pathogenic_spliceai_spin.setToolTip("SpliceAI delta score閾値\n0.5以上: significant splice impact")
        self.pathogenic_spliceai_spin.valueChanged.connect(lambda v: self.on_setting_changed("parse_spliceai_threshold", v))
        threshold_grid.addWidget(self.pathogenic_spliceai_spin, 0, 1)

        # AlphaMissense閾値
        threshold_grid.addWidget(QLabel("AlphaMissense:"), 0, 2)
        self.pathogenic_alphamissense_spin = QDoubleSpinBox()
        self.pathogenic_alphamissense_spin.setRange(0.0, 1.0)
        self.pathogenic_alphamissense_spin.setValue(0.9)
        self.pathogenic_alphamissense_spin.setDecimals(2)
        self.pathogenic_alphamissense_spin.setSingleStep(0.05)
        self.pathogenic_alphamissense_spin.setToolTip("AlphaMissense pathogenicity score閾値\n0.9以上: likely pathogenic")
        self.pathogenic_alphamissense_spin.valueChanged.connect(lambda v: self.on_setting_changed("parse_am_threshold", v))
        threshold_grid.addWidget(self.pathogenic_alphamissense_spin, 0, 3)

        # REVEL閾値
        threshold_grid.addWidget(QLabel("REVEL:"), 1, 0)
        self.pathogenic_revel_spin = QDoubleSpinBox()
        self.pathogenic_revel_spin.setRange(0.0, 1.0)
        self.pathogenic_revel_spin.setValue(0.5)
        self.pathogenic_revel_spin.setDecimals(2)
        self.pathogenic_revel_spin.setSingleStep(0.05)
        self.pathogenic_revel_spin.setToolTip("REVELスコア閾値 (>=)\nデフォルト: 0.5")
        self.pathogenic_revel_spin.valueChanged.connect(lambda v: self.on_setting_changed("revel_threshold", v))
        threshold_grid.addWidget(self.pathogenic_revel_spin, 1, 1)

        # CADD閾値
        threshold_grid.addWidget(QLabel("CADD:"), 1, 2)
        self.pathogenic_cadd_spin = QDoubleSpinBox()
        self.pathogenic_cadd_spin.setRange(0.0, 50.0)
        self.pathogenic_cadd_spin.setValue(20.0)
        self.pathogenic_cadd_spin.setDecimals(1)
        self.pathogenic_cadd_spin.setSingleStep(1.0)
        self.pathogenic_cadd_spin.setToolTip("CADD Phredスコア閾値 (>=)\nデフォルト: 20")
        self.pathogenic_cadd_spin.valueChanged.connect(lambda v: self.on_setting_changed("cadd_threshold", v))
        threshold_grid.addWidget(self.pathogenic_cadd_spin, 1, 3)

        # PopEVE閾値
        threshold_grid.addWidget(QLabel("PopEVE:"), 2, 0)
        self.pathogenic_popeve_spin = QDoubleSpinBox()
        self.pathogenic_popeve_spin.setRange(0.0, 1.0)
        self.pathogenic_popeve_spin.setValue(0.5)
        self.pathogenic_popeve_spin.setDecimals(2)
        self.pathogenic_popeve_spin.setSingleStep(0.05)
        self.pathogenic_popeve_spin.setToolTip("popEVE pathogenicity score閾値")
        self.pathogenic_popeve_spin.valueChanged.connect(lambda v: self.on_setting_changed("parse_popeve_threshold", v))
        threshold_grid.addWidget(self.pathogenic_popeve_spin, 2, 1)

        threshold_group.setLayout(threshold_grid)
        pathogenic_layout.addWidget(threshold_group)

        pathogenic_layout.addStretch()
        pathogenic_scroll.setWidget(pathogenic_content)
        pathogenic_main_layout.addWidget(pathogenic_scroll)

        filter_subtabs.addTab(pathogenic_subtab, "Pathogenicity Filter")

        # ========================================
        # サブタブ3: Quality Filter (品質フィルター)
        # ========================================
        quality_subtab = QWidget()
        quality_main_layout = QVBoxLayout(quality_subtab)

        quality_group = QGroupBox("🔎 品質フィルター設定")
        quality_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #3498db;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #3498db; }
        """)
        quality_grid = QGridLayout()

        # Min DP (深度)
        quality_grid.addWidget(QLabel("Min DP (深度):"), 0, 0)
        self.quality_dp_spin = QSpinBox()
        self.quality_dp_spin.setRange(0, 100)
        self.quality_dp_spin.setValue(10)
        self.quality_dp_spin.setToolTip("最小シーケンス深度フィルター\nデフォルト: 10")
        self.quality_dp_spin.valueChanged.connect(lambda v: self.on_setting_changed("min_dp", v))
        quality_grid.addWidget(self.quality_dp_spin, 0, 1)

        # Min GQ (品質)
        quality_grid.addWidget(QLabel("Min GQ (品質):"), 0, 2)
        self.quality_gq_spin = QSpinBox()
        self.quality_gq_spin.setRange(0, 99)
        self.quality_gq_spin.setValue(20)
        self.quality_gq_spin.setToolTip("最小遺伝子型品質フィルター\nデフォルト: 20")
        self.quality_gq_spin.valueChanged.connect(lambda v: self.on_setting_changed("gq_strict", v))
        quality_grid.addWidget(self.quality_gq_spin, 0, 3)

        # Max AF (頻度)
        quality_grid.addWidget(QLabel("Max AF (%):"), 1, 0)
        self.quality_af_spin = QDoubleSpinBox()
        self.quality_af_spin.setRange(0.0, 100.0)
        self.quality_af_spin.setValue(1.0)
        self.quality_af_spin.setDecimals(2)
        self.quality_af_spin.setToolTip("最大アレル頻度フィルター (%)\nデフォルト: 1.0%")
        self.quality_af_spin.valueChanged.connect(lambda v: self.on_setting_changed("af_gnomad_max", v / 100.0))
        quality_grid.addWidget(self.quality_af_spin, 1, 1)

        quality_group.setLayout(quality_grid)
        quality_main_layout.addWidget(quality_group)

        # === Allele Balance (AB) 範囲設定 ===
        ab_group = QGroupBox("⚖️ Allele Balance (AB) 範囲設定")
        ab_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #16a085;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #16a085; }
        """)
        ab_grid = QGridLayout()

        # AB Min
        ab_grid.addWidget(QLabel("AB Min (%):"), 0, 0)
        self.quality_ab_min_spin = QDoubleSpinBox()
        self.quality_ab_min_spin.setRange(0.0, 100.0)
        self.quality_ab_min_spin.setValue(20.0)
        self.quality_ab_min_spin.setDecimals(1)
        self.quality_ab_min_spin.setSingleStep(5.0)
        self.quality_ab_min_spin.setToolTip("最小アレルバランス (%)\nデフォルト: 20%")
        self.quality_ab_min_spin.valueChanged.connect(lambda v: self.on_setting_changed("ab_min", v / 100.0))
        ab_grid.addWidget(self.quality_ab_min_spin, 0, 1)

        # AB Max
        ab_grid.addWidget(QLabel("AB Max (%):"), 0, 2)
        self.quality_ab_max_spin = QDoubleSpinBox()
        self.quality_ab_max_spin.setRange(0.0, 100.0)
        self.quality_ab_max_spin.setValue(80.0)
        self.quality_ab_max_spin.setDecimals(1)
        self.quality_ab_max_spin.setSingleStep(5.0)
        self.quality_ab_max_spin.setToolTip("最大アレルバランス (%)\nデフォルト: 80%")
        self.quality_ab_max_spin.valueChanged.connect(lambda v: self.on_setting_changed("ab_max", v / 100.0))
        ab_grid.addWidget(self.quality_ab_max_spin, 0, 3)

        ab_group.setLayout(ab_grid)
        quality_main_layout.addWidget(ab_group)

        # === GQ緩和設定 ===
        gq_loose_group = QGroupBox("🔓 GQ緩和設定")
        gq_loose_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #f39c12;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #f39c12; }
        """)
        gq_loose_grid = QGridLayout()

        # GQ Loose
        gq_loose_grid.addWidget(QLabel("GQ Loose (緩和):"), 0, 0)
        self.quality_gq_loose_spin = QSpinBox()
        self.quality_gq_loose_spin.setRange(0, 99)
        self.quality_gq_loose_spin.setValue(8)
        self.quality_gq_loose_spin.setToolTip("緩和された最小遺伝子型品質フィルター\nデフォルト: 8")
        self.quality_gq_loose_spin.valueChanged.connect(lambda v: self.on_setting_changed("gq_loose", v))
        gq_loose_grid.addWidget(self.quality_gq_loose_spin, 0, 1)

        gq_loose_desc = QLabel("※ より緩い品質基準でフィルタリングする場合に使用")
        gq_loose_desc.setStyleSheet("color: #595959; font-size: 11px; margin-top: 5px;")
        gq_loose_group.setLayout(gq_loose_grid)
        quality_main_layout.addWidget(gq_loose_group)
        quality_main_layout.addWidget(gq_loose_desc)

        # === GATK Hard Filter (Best Practices) ===
        gatk_hf_group = QGroupBox("🧬 GATK Hard Filter (Best Practices)")
        gatk_hf_group.setStyleSheet("""
            QGroupBox {
                font-weight: bold;
                font-size: 13px;
                border: 2px solid #8e44ad;
                border-radius: 8px;
                margin-top: 10px;
                padding-top: 10px;
            }
            QGroupBox::title { color: #8e44ad; }
        """)
        gatk_hf_layout = QVBoxLayout()

        # 説明文: DV vs GATK フィルタリングの違い
        gatk_desc = QLabel(
            "<b>GATK HaplotypeCaller専用フィルター</b> (DeepVariantには適用されません)<br>"
            "<span style='color:#e74c3c;'>DeepVariant:</span> ML品質モデル内蔵 → サイトレベルHard Filter不要<br>"
            "<span style='color:#8e44ad;'>GATK HC:</span> QD/FS/SOR/MQ等のサイトレベルフィルターが必須<br>"
            "<i>Ref: DePristo et al., Nat Genet 43:491-498, 2011; "
            "Van der Auwera et al., Curr Protoc Bioinformatics 43:11.10.1-33, 2013</i>"
        )
        gatk_desc.setStyleSheet("color: #595959; font-size: 11px; margin: 5px;")
        gatk_desc.setWordWrap(True)
        gatk_hf_layout.addWidget(gatk_desc)

        # ON/OFF チェックボックス
        self.gatk_hard_filter_check = QCheckBox("GATK Hard Filter を有効化")
        self.gatk_hard_filter_check.setChecked(True)
        self.gatk_hard_filter_check.setToolTip(
            "GATK Best Practices推奨のサイトレベル品質フィルター\n"
            "SNP: QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum\n"
            "Indel: QD, FS, SOR, ReadPosRankSum\n"
            "※ FILTERタグを付与（バリアントは削除しない）"
        )
        self.gatk_hard_filter_check.toggled.connect(lambda v: self.on_setting_changed("run_gatk_hard_filter", v))
        gatk_hf_layout.addWidget(self.gatk_hard_filter_check)

        # SNP フィルター閾値
        snp_group = QGroupBox("SNP Filters")
        snp_group.setStyleSheet("QGroupBox { font-weight: bold; color: #2980b9; }")
        snp_grid = QGridLayout()

        snp_grid.addWidget(QLabel("QD <"), 0, 0)
        self.gatk_snp_qd_spin = QDoubleSpinBox()
        self.gatk_snp_qd_spin.setRange(0.0, 50.0)
        self.gatk_snp_qd_spin.setValue(2.0)
        self.gatk_snp_qd_spin.setDecimals(1)
        self.gatk_snp_qd_spin.setToolTip("Quality by Depth: QUAL / unfiltered depth\nデフォルト: 2.0")
        self.gatk_snp_qd_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_snp_qd", v))
        snp_grid.addWidget(self.gatk_snp_qd_spin, 0, 1)

        snp_grid.addWidget(QLabel("FS >"), 0, 2)
        self.gatk_snp_fs_spin = QDoubleSpinBox()
        self.gatk_snp_fs_spin.setRange(0.0, 500.0)
        self.gatk_snp_fs_spin.setValue(60.0)
        self.gatk_snp_fs_spin.setDecimals(1)
        self.gatk_snp_fs_spin.setToolTip("Fisher Strand bias (Phred-scaled)\nデフォルト: 60.0")
        self.gatk_snp_fs_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_snp_fs", v))
        snp_grid.addWidget(self.gatk_snp_fs_spin, 0, 3)

        snp_grid.addWidget(QLabel("SOR >"), 1, 0)
        self.gatk_snp_sor_spin = QDoubleSpinBox()
        self.gatk_snp_sor_spin.setRange(0.0, 50.0)
        self.gatk_snp_sor_spin.setValue(3.0)
        self.gatk_snp_sor_spin.setDecimals(1)
        self.gatk_snp_sor_spin.setToolTip("Symmetric Odds Ratio of strand bias\nデフォルト: 3.0")
        self.gatk_snp_sor_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_snp_sor", v))
        snp_grid.addWidget(self.gatk_snp_sor_spin, 1, 1)

        snp_grid.addWidget(QLabel("MQ <"), 1, 2)
        self.gatk_snp_mq_spin = QDoubleSpinBox()
        self.gatk_snp_mq_spin.setRange(0.0, 100.0)
        self.gatk_snp_mq_spin.setValue(40.0)
        self.gatk_snp_mq_spin.setDecimals(1)
        self.gatk_snp_mq_spin.setToolTip("Root Mean Square Mapping Quality\nデフォルト: 40.0")
        self.gatk_snp_mq_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_snp_mq", v))
        snp_grid.addWidget(self.gatk_snp_mq_spin, 1, 3)

        snp_grid.addWidget(QLabel("MQRankSum <"), 2, 0)
        self.gatk_snp_mqrs_spin = QDoubleSpinBox()
        self.gatk_snp_mqrs_spin.setRange(-50.0, 50.0)
        self.gatk_snp_mqrs_spin.setValue(-12.5)
        self.gatk_snp_mqrs_spin.setDecimals(1)
        self.gatk_snp_mqrs_spin.setToolTip("MQ Rank Sum Test (ALT vs REF reads)\nデフォルト: -12.5")
        self.gatk_snp_mqrs_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_snp_mqrs", v))
        snp_grid.addWidget(self.gatk_snp_mqrs_spin, 2, 1)

        snp_grid.addWidget(QLabel("ReadPosRankSum <"), 2, 2)
        self.gatk_snp_rprs_spin = QDoubleSpinBox()
        self.gatk_snp_rprs_spin.setRange(-50.0, 50.0)
        self.gatk_snp_rprs_spin.setValue(-8.0)
        self.gatk_snp_rprs_spin.setDecimals(1)
        self.gatk_snp_rprs_spin.setToolTip("Read Position Rank Sum Test\nデフォルト: -8.0")
        self.gatk_snp_rprs_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_snp_rprs", v))
        snp_grid.addWidget(self.gatk_snp_rprs_spin, 2, 3)

        snp_group.setLayout(snp_grid)
        gatk_hf_layout.addWidget(snp_group)

        # Indel フィルター閾値
        indel_group = QGroupBox("Indel Filters")
        indel_group.setStyleSheet("QGroupBox { font-weight: bold; color: #27ae60; }")
        indel_grid = QGridLayout()

        indel_grid.addWidget(QLabel("QD <"), 0, 0)
        self.gatk_indel_qd_spin = QDoubleSpinBox()
        self.gatk_indel_qd_spin.setRange(0.0, 50.0)
        self.gatk_indel_qd_spin.setValue(2.0)
        self.gatk_indel_qd_spin.setDecimals(1)
        self.gatk_indel_qd_spin.setToolTip("Quality by Depth for Indels\nデフォルト: 2.0")
        self.gatk_indel_qd_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_indel_qd", v))
        indel_grid.addWidget(self.gatk_indel_qd_spin, 0, 1)

        indel_grid.addWidget(QLabel("FS >"), 0, 2)
        self.gatk_indel_fs_spin = QDoubleSpinBox()
        self.gatk_indel_fs_spin.setRange(0.0, 1000.0)
        self.gatk_indel_fs_spin.setValue(200.0)
        self.gatk_indel_fs_spin.setDecimals(1)
        self.gatk_indel_fs_spin.setToolTip("Fisher Strand bias for Indels\nデフォルト: 200.0")
        self.gatk_indel_fs_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_indel_fs", v))
        indel_grid.addWidget(self.gatk_indel_fs_spin, 0, 3)

        indel_grid.addWidget(QLabel("SOR >"), 1, 0)
        self.gatk_indel_sor_spin = QDoubleSpinBox()
        self.gatk_indel_sor_spin.setRange(0.0, 50.0)
        self.gatk_indel_sor_spin.setValue(10.0)
        self.gatk_indel_sor_spin.setDecimals(1)
        self.gatk_indel_sor_spin.setToolTip("Symmetric Odds Ratio for Indels\nデフォルト: 10.0")
        self.gatk_indel_sor_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_indel_sor", v))
        indel_grid.addWidget(self.gatk_indel_sor_spin, 1, 1)

        indel_grid.addWidget(QLabel("ReadPosRankSum <"), 1, 2)
        self.gatk_indel_rprs_spin = QDoubleSpinBox()
        self.gatk_indel_rprs_spin.setRange(-50.0, 50.0)
        self.gatk_indel_rprs_spin.setValue(-20.0)
        self.gatk_indel_rprs_spin.setDecimals(1)
        self.gatk_indel_rprs_spin.setToolTip("Read Position Rank Sum Test for Indels\nデフォルト: -20.0")
        self.gatk_indel_rprs_spin.valueChanged.connect(lambda v: self.on_setting_changed("gatk_indel_rprs", v))
        indel_grid.addWidget(self.gatk_indel_rprs_spin, 1, 3)

        indel_group.setLayout(indel_grid)
        gatk_hf_layout.addWidget(indel_group)

        gatk_hf_group.setLayout(gatk_hf_layout)
        quality_main_layout.addWidget(gatk_hf_group)

        quality_main_layout.addStretch()

        filter_subtabs.addTab(quality_subtab, "Quality Filter")

        main_layout.addWidget(filter_subtabs)

        return widget

    def on_preset_clicked(self, preset_key):
        """プリセットがクリックされた時"""
        self.load_preset(preset_key)

    def load_preset(self, preset_key):
        """プリセットを読み込む"""
        self._loading_preset = True  # プリセット読み込み開始

        self.current_preset = preset_key

        # カード選択状態を更新
        for key, card in self.preset_cards.items():
            card.set_selected(key == preset_key)

        # 設定を適用
        if preset_key != "custom":
            self.current_settings = PRESETS[preset_key]["settings"].copy()
            self.apply_settings_to_ui()

        self.update_current_label()
        self.update_time_estimate()
        self.status_label.setText(f"{PRESETS[preset_key]['name']} が選択されました")

        self._loading_preset = False  # プリセット読み込み終了

    def apply_settings_to_ui(self):
        """設定をUIに反映"""
        s = self.current_settings

        # ブロック信号で循環更新を防ぐ
        self.dv_check.blockSignals(True)
        self.gatk_check.blockSignals(True)
        self.min_dp_spin.blockSignals(True)
        self.gq_strict_spin.blockSignals(True)
        self.gq_loose_spin.blockSignals(True)
        self.ab_min_spin.blockSignals(True)
        self.ab_max_spin.blockSignals(True)
        self.af_spin.blockSignals(True)
        self.af_regeneron_spin.blockSignals(True)
        self.manta_exome_check.blockSignals(True)
        self.delly_exclude_edit.blockSignals(True)
        self.survivor_distance_spin.blockSignals(True)
        self.survivor_min_size_spin.blockSignals(True)
        self.survivor_type_combo.blockSignals(True)
        self.ctr_bam_pattern_edit.blockSignals(True)
        self.vep_fork_spin.blockSignals(True)
        self.vep_buffer_spin.blockSignals(True)
        self.vep_preset_combo.blockSignals(True)
        self.vep_dbnsfp_check.blockSignals(True)
        self.vep_spliceai_check.blockSignals(True)
        self.vep_clinvar_check.blockSignals(True)
        self.vep_cadd_check.blockSignals(True)
        self.vep_g2p_check.blockSignals(True)
        self.vep_hgmd_check.blockSignals(True)
        self.cnvkit_check.blockSignals(True)
        self.exomiser_check.blockSignals(True)
        self.exomiser_priority_combo.blockSignals(True)
        self.path_revel_check.blockSignals(True)
        self.path_mvp_check.blockSignals(True)
        self.path_cadd_check.blockSignals(True)
        self.path_mpc_check.blockSignals(True)
        self.path_am_check.blockSignals(True)
        self.skip_fastqc_check.blockSignals(True)
        self.skip_multiqc_check.blockSignals(True)
        self.gpu_spin.blockSignals(True)
        self.cnvkit_threads_spin.blockSignals(True)
        self.fastp_threads_spin.blockSignals(True)

        # 値を設定
        self.dv_check.setChecked(s.get("run_deepvariant", True))
        self.gatk_check.setChecked(s.get("run_gatk", True))
        self.min_dp_spin.setValue(s.get("min_dp", 10))
        self.gq_strict_spin.setValue(s.get("gq_strict", 20))
        self.gq_loose_spin.setValue(s.get("gq_loose", 10))
        self.ab_min_spin.setValue(s.get("ab_min", 0.25))
        self.ab_max_spin.setValue(s.get("ab_max", 0.75))
        self.af_spin.setValue(s.get("af_gnomad_max", 0.01))
        self.af_regeneron_spin.setValue(s.get("af_regeneron_max", 0.01))
        self.gatk_hf_check.setChecked(s.get("run_gatk_hard_filter", True))
        self.vep_fork_spin.setValue(s.get("vep_fork", 16))
        self.vep_buffer_spin.setValue(s.get("vep_buffer_size", 15000))

        # VEPプリセット
        vep_preset = s.get("vep_annotation_preset", "COMPREHENSIVE")
        vep_preset_index = {"COMPREHENSIVE": 0, "STANDARD": 1, "MINIMAL": 2}.get(vep_preset, 0)
        self.vep_preset_combo.setCurrentIndex(vep_preset_index)
        self.on_vep_preset_changed(vep_preset_index)

        # VEPプラグイン設定
        self.vep_dbnsfp_check.setChecked(s.get("vep_plugin_dbnsfp", True))
        self.vep_spliceai_check.setChecked(s.get("vep_plugin_spliceai", True))
        self.vep_clinvar_check.setChecked(s.get("vep_plugin_clinvar", True))
        self.vep_cadd_check.setChecked(s.get("vep_plugin_cadd", True))
        self.vep_g2p_check.setChecked(s.get("vep_plugin_g2p", False))
        self.vep_hgmd_check.setChecked(s.get("vep_plugin_hgmd", True))

        # Excelカラムモード
        self.excel_mode_combo.blockSignals(True)
        excel_mode = s.get("excel_mode", "standard")
        excel_mode_index = {"standard": 0, "minimal": 1, "comprehensive": 2}.get(excel_mode, 0)
        self.excel_mode_combo.setCurrentIndex(excel_mode_index)
        self.excel_mode_combo.blockSignals(False)

        self.cnvkit_check.setChecked(s.get("run_cnvkit", False))
        self.annotate_cnv_check.setChecked(s.get("annotate_cnv", True))
        self.annotate_annotsv_check.setChecked(s.get("run_annotsv", True))
        self.annotsv_manta_check.setChecked(s.get("run_annotsv_manta", True))
        self.annotsv_delly_check.setChecked(s.get("run_annotsv_delly", True))
        self.annotsv_smoove_check.setChecked(s.get("run_annotsv_smoove", True))
        self.annotsv_survivor_check.setChecked(s.get("run_annotsv_survivor", True))
        self.annotsv_gcnv_check.setChecked(s.get("run_annotsv_gcnv", True))
        
        # SV解析ツールの個別フラグ
        self.manta_check.setChecked(s.get("run_manta", True))
        self.manta_exome_check.setChecked(s.get("manta_exome_mode", False))
        self.delly_check.setChecked(s.get("run_delly", True))
        self.delly_exclude_edit.setText(s.get("delly_exclude", ""))
        self.smoove_check.setChecked(s.get("run_smoove", True))
        self.survivor_check.setChecked(s.get("run_survivor", True))
        self.survivor_distance_spin.setValue(s.get("survivor_distance", 1000))
        self.survivor_min_size_spin.setValue(s.get("survivor_min_size", 50))
        self.survivor_type_combo.setCurrentIndex(s.get("survivor_type", 1))
        
        # WhatsHapフラグ
        self.whatshap_check.setChecked(s.get("run_whatshap", True))
        
        # Control BAM設定
        ctr_bam_dir = s.get("ctr_bam_dir", s.get("cnvkit_control_dir", ""))
        if ctr_bam_dir:
            self.cnvkit_ctr_edit.setText(ctr_bam_dir)
        self.ctr_bam_pattern_edit.setText(s.get("ctr_bam_pattern", "Macro_t2m_*.bqsr.bam"))
        
        # AF設定
        self.af_regeneron_spin.setValue(s.get("af_regeneron_max", 0.01))
        self.exomiser_check.setChecked(s.get("run_exomiser", False))

        # Exomiser設定
        exomiser_priority = s.get("exomiser_priority", "hiPhivePrioritiser")
        priority_index = {"hiPhivePrioritiser": 0, "phenixPrioritiser": 1, "phivePrioritiser": 2}.get(exomiser_priority, 0)
        self.exomiser_priority_combo.setCurrentIndex(priority_index)

        path_sources = s.get("exomiser_pathogenicity_sources", ["REVEL", "MVP"])
        self.path_revel_check.setChecked("REVEL" in path_sources)
        self.path_mvp_check.setChecked("MVP" in path_sources)
        self.path_cadd_check.setChecked("CADD" in path_sources)
        self.path_mpc_check.setChecked("MPC" in path_sources)
        self.path_am_check.setChecked("ALPHA_MISSENSE" in path_sources)

        self.skip_fastqc_check.setChecked(s.get("skip_fastqc", False))
        self.skip_multiqc_check.setChecked(s.get("skip_multiqc", False))
        self.gpu_spin.setValue(s.get("num_gpus", 1))
        self.cnvkit_threads_spin.setValue(s.get("cnvkit_threads", 4))
        self.fastp_threads_spin.setValue(s.get("fastp_threads", 8))
        
        # 入力設定
        input_type = s.get("input_type", "fastq")
        for i in range(self.input_type_combo.count()):
            if self.input_type_combo.itemData(i) == input_type:
                self.input_type_combo.setCurrentIndex(i)
                break
        self.bam_proband_edit.setText(s.get("bam_proband", ""))
        self.bam_father_edit.setText(s.get("bam_father", ""))
        self.bam_mother_edit.setText(s.get("bam_mother", ""))
        self.vcf_proband_edit.setText(s.get("vcf_proband", ""))
        self.vcf_father_edit.setText(s.get("vcf_father", ""))
        self.vcf_mother_edit.setText(s.get("vcf_mother", ""))
        vcf_caller = s.get("vcf_caller", "DeepVariant")
        caller_index = {"DeepVariant": 0, "GATK": 1, "両方": 2}.get(vcf_caller, 0)
        self.vcf_caller_combo.setCurrentIndex(caller_index)
        
        # AnnotSV設定
        self.annotate_annotsv_check.setChecked(s.get("run_annotsv", True))
        self.annotsv_cnvkit_check.setChecked(s.get("run_annotsv_cnvkit", True))
        self.annotsv_gcnv_check.setChecked(s.get("run_annotsv_gcnv", True))
        self.annotsv_manta_check.setChecked(s.get("run_annotsv_manta", True))
        self.annotsv_delly_check.setChecked(s.get("run_annotsv_delly", True))
        self.annotsv_smoove_check.setChecked(s.get("run_annotsv_smoove", True))
        self.annotsv_survivor_check.setChecked(s.get("run_annotsv_survivor", True))
        annotsv_enabled = s.get("run_annotsv", True)
        self.annotsv_cnvkit_check.setEnabled(annotsv_enabled)
        self.annotsv_gcnv_check.setEnabled(annotsv_enabled)
        self.annotsv_manta_check.setEnabled(annotsv_enabled)
        self.annotsv_delly_check.setEnabled(annotsv_enabled)
        self.annotsv_smoove_check.setEnabled(annotsv_enabled)
        self.annotsv_survivor_check.setEnabled(annotsv_enabled)

        # 拡張解析設定
        self.cnvkit_adv_check.blockSignals(True)
        self.gcnv_check.blockSignals(True)
        self.expansion_check.blockSignals(True)
        self.sv_check.blockSignals(True)
        self.manta_check.blockSignals(True)
        self.delly_check.blockSignals(True)
        self.smoove_check.blockSignals(True)
        self.survivor_check.blockSignals(True)
        self.whatshap_check.blockSignals(True)
        self.megane_check.blockSignals(True)
        self.promoterai_check.blockSignals(True)
        self.kinship_check.blockSignals(True)
        self.mosaic_check.blockSignals(True)
        self.parabricks_mutect_check.blockSignals(True)
        self.gatk_mutect2_check.blockSignals(True)
        self.mtdna_check.blockSignals(True)
        self.cnv_ensemble_check.blockSignals(True)
        self.classifycnv_check.blockSignals(True)
        self.exomedepth_check.blockSignals(True)

        self.cnvkit_adv_check.setChecked(s.get("run_cnvkit", False))
        self.gcnv_check.setChecked(s.get("run_gatk_gcnv", False))
        if hasattr(self, 'gcnv_mappability_check'):
            self.gcnv_mappability_check.setChecked(bool(s.get("gcnv_scattered_model_dir", "")))
        self.expansion_check.setChecked(s.get("run_expansion_hunter", False))
        self.sv_check.setChecked(s.get("run_sv_analysis", False))
        self.manta_check.setChecked(s.get("run_manta", True))
        self.delly_check.setChecked(s.get("run_delly", True))
        self.smoove_check.setChecked(s.get("run_smoove", True))
        self.survivor_check.setChecked(s.get("run_survivor", True))
        self.whatshap_check.setChecked(s.get("run_whatshap", True))
        self.megane_check.setChecked(s.get("run_megane", False))
        self.promoterai_check.setChecked(s.get("run_promoterai", False))
        self.kinship_check.setChecked(s.get("run_kinship_analysis", True))
        # GPU加速ツール
        if hasattr(self, 'giraffe_check'):
            self.giraffe_check.setChecked(s.get("run_gpu_giraffe", False))
        if hasattr(self, 'pandv_check'):
            self.pandv_check.setChecked(s.get("run_gpu_pangenome_dv", False))
        if hasattr(self, 'mutect_check'):
            self.mutect_check.setChecked(s.get("run_gpu_mutectcaller", False))
        if hasattr(self, 'deepsomatic_check'):
            self.deepsomatic_check.setChecked(s.get("run_gpu_deepsomatic", False))
        if hasattr(self, 'pb_cnvkit_check'):
            self.pb_cnvkit_check.setChecked(s.get("use_parabricks_cnvkit", True))
        self.mosaic_check.setChecked(s.get("run_mosaic", False))
        self.parabricks_mutect_check.setChecked(s.get("use_parabricks_mutect", True))
        self.gatk_mutect2_check.setChecked(s.get("use_gatk_mutect2", False))
        self.mtdna_check.setChecked(s.get("run_mtdna", False))
        self.cnv_ensemble_check.setChecked(s.get("run_cnv_ensemble", True))
        self.classifycnv_check.setChecked(s.get("run_classifycnv", True))
        self.exomedepth_check.setChecked(s.get("run_exomedepth", False))

        self.cnvkit_adv_check.blockSignals(False)
        self.gcnv_check.blockSignals(False)
        self.expansion_check.blockSignals(False)
        self.sv_check.blockSignals(False)
        self.manta_check.blockSignals(False)
        self.delly_check.blockSignals(False)
        self.smoove_check.blockSignals(False)
        self.survivor_check.blockSignals(False)
        self.whatshap_check.blockSignals(False)
        self.megane_check.blockSignals(False)
        self.promoterai_check.blockSignals(False)
        self.kinship_check.blockSignals(False)
        self.mosaic_check.blockSignals(False)
        self.parabricks_mutect_check.blockSignals(False)
        self.gatk_mutect2_check.blockSignals(False)
        self.mtdna_check.blockSignals(False)
        self.cnv_ensemble_check.blockSignals(False)
        self.classifycnv_check.blockSignals(False)
        self.exomedepth_check.blockSignals(False)

        # パース解析設定
        self.parse_af_spin.blockSignals(True)
        self.parse_nhomalt_spin.blockSignals(True)
        self.filter_plp_check.blockSignals(True)
        self.filter_hgmd_check.blockSignals(True)
        self.filter_am_check.blockSignals(True)
        self.pathogenic_alphamissense_spin.blockSignals(True)
        self.filter_spliceai_check.blockSignals(True)
        self.pathogenic_spliceai_spin.blockSignals(True)
        self.filter_popeve_check.blockSignals(True)
        self.pathogenic_popeve_spin.blockSignals(True)
        self.excel_vep_full_check.blockSignals(True)
        self.excel_af_filtered_check.blockSignals(True)
        self.excel_slivar_check.blockSignals(True)
        self.excel_high_impact_check.blockSignals(True)
        self.excel_clinvar_plp_check.blockSignals(True)
        self.excel_hgmd_dm_check.blockSignals(True)
        self.excel_alphamissense_check.blockSignals(True)
        self.excel_spliceai_check.blockSignals(True)
        self.excel_revel_check.blockSignals(True)
        self.excel_cadd_check.blockSignals(True)
        self.excel_popeve_check.blockSignals(True)
        self.excel_row_highlight_check.blockSignals(True)

        # パース方式は固定 (pysam) - UIは表示のみ

        # AFフィルタリングカラム設定
        af_column = s.get("af_filter_column", "MAX_AF")
        for i in range(self.af_column_combo.count()):
            if self.af_column_combo.itemData(i) == af_column:
                self.af_column_combo.setCurrentIndex(i)
                break

        self.parse_af_spin.setValue(s.get("parse_af_max", 0.01))
        self.parse_nhomalt_spin.setValue(s.get("parse_nhomalt_max", 5))
        self.filter_plp_check.setChecked(s.get("filter_clinvar_plp", True))
        self.filter_hgmd_check.setChecked(s.get("filter_hgmd_dm", True))
        self.filter_am_check.setChecked(s.get("filter_alphamissense", True))
        self.pathogenic_alphamissense_spin.setValue(s.get("parse_am_threshold", 0.9))
        self.filter_spliceai_check.setChecked(s.get("filter_spliceai", True))
        self.pathogenic_spliceai_spin.setValue(s.get("parse_spliceai_threshold", 0.5))
        self.filter_popeve_check.setChecked(s.get("filter_popeve", False))
        self.pathogenic_popeve_spin.setValue(s.get("parse_popeve_threshold", 0.5))
        self.excel_vep_full_check.setChecked(s.get("excel_vep_full", True))
        self.excel_af_filtered_check.setChecked(s.get("excel_af_filtered", True))
        self.excel_slivar_check.setChecked(s.get("excel_slivar", True))
        self.excel_high_impact_check.setChecked(s.get("excel_high_impact", True))
        self.excel_clinvar_plp_check.setChecked(s.get("excel_clinvar_plp", True))
        self.excel_hgmd_dm_check.setChecked(s.get("excel_hgmd_dm", True))
        self.excel_alphamissense_check.setChecked(s.get("excel_alphamissense", True))
        self.excel_spliceai_check.setChecked(s.get("excel_spliceai", True))
        self.excel_revel_check.setChecked(s.get("excel_revel", True))
        self.excel_cadd_check.setChecked(s.get("excel_cadd", True))
        self.excel_popeve_check.setChecked(s.get("excel_popeve", False))
        self.excel_row_highlight_check.setChecked(s.get("excel_row_highlight", True))

        # Pathogenicity Filter サブタブの設定
        self.pathogenic_clinvar_cb.blockSignals(True)
        self.pathogenic_hgmd_cb.blockSignals(True)
        self.pathogenic_alphamissense_cb.blockSignals(True)
        self.pathogenic_spliceai_cb.blockSignals(True)
        self.pathogenic_popeve_cb.blockSignals(True)
        self.pathogenic_revel_cb.blockSignals(True)
        self.pathogenic_cadd_cb.blockSignals(True)
        self.pathogenic_spliceai_spin.blockSignals(True)
        self.pathogenic_alphamissense_spin.blockSignals(True)
        self.pathogenic_revel_spin.blockSignals(True)
        self.pathogenic_cadd_spin.blockSignals(True)
        self.pathogenic_popeve_spin.blockSignals(True)

        self.pathogenic_clinvar_cb.setChecked(s.get("filter_clinvar_plp", True))
        self.pathogenic_hgmd_cb.setChecked(s.get("filter_hgmd_dm", True))
        self.pathogenic_alphamissense_cb.setChecked(s.get("filter_alphamissense", True))
        self.pathogenic_spliceai_cb.setChecked(s.get("filter_spliceai", True))
        self.pathogenic_popeve_cb.setChecked(s.get("filter_popeve", False))
        self.pathogenic_revel_cb.setChecked(s.get("filter_revel", True))
        self.pathogenic_cadd_cb.setChecked(s.get("filter_cadd", True))
        self.pathogenic_spliceai_spin.setValue(s.get("parse_spliceai_threshold", 0.5))
        self.pathogenic_alphamissense_spin.setValue(s.get("parse_am_threshold", 0.9))
        self.pathogenic_revel_spin.setValue(s.get("revel_threshold", 0.5))
        self.pathogenic_cadd_spin.setValue(s.get("cadd_threshold", 20.0))
        self.pathogenic_popeve_spin.setValue(s.get("parse_popeve_threshold", 0.5))

        self.pathogenic_clinvar_cb.blockSignals(False)
        self.pathogenic_hgmd_cb.blockSignals(False)
        self.pathogenic_alphamissense_cb.blockSignals(False)
        self.pathogenic_spliceai_cb.blockSignals(False)
        self.pathogenic_popeve_cb.blockSignals(False)
        self.pathogenic_revel_cb.blockSignals(False)
        self.pathogenic_cadd_cb.blockSignals(False)
        self.pathogenic_spliceai_spin.blockSignals(False)
        self.pathogenic_alphamissense_spin.blockSignals(False)
        self.pathogenic_revel_spin.blockSignals(False)
        self.pathogenic_cadd_spin.blockSignals(False)
        self.pathogenic_popeve_spin.blockSignals(False)

        # Quality Filter サブタブの設定
        self.quality_dp_spin.blockSignals(True)
        self.quality_gq_spin.blockSignals(True)
        self.quality_af_spin.blockSignals(True)
        self.quality_ab_min_spin.blockSignals(True)
        self.quality_ab_max_spin.blockSignals(True)
        self.quality_gq_loose_spin.blockSignals(True)

        self.quality_dp_spin.setValue(s.get("min_dp", 10))
        self.quality_gq_spin.setValue(s.get("gq_strict", 20))
        self.quality_af_spin.setValue(s.get("af_gnomad_max", 0.01) * 100)
        self.quality_ab_min_spin.setValue(s.get("ab_min", 0.20) * 100)
        self.quality_ab_max_spin.setValue(s.get("ab_max", 0.80) * 100)
        self.quality_gq_loose_spin.setValue(s.get("gq_loose", 8))

        self.quality_dp_spin.blockSignals(False)
        self.quality_gq_spin.blockSignals(False)
        self.quality_af_spin.blockSignals(False)
        self.quality_ab_min_spin.blockSignals(False)
        self.quality_ab_max_spin.blockSignals(False)
        self.quality_gq_loose_spin.blockSignals(False)

        # GATK Hard Filter サブタブの設定
        self.gatk_hard_filter_check.blockSignals(True)
        self.gatk_snp_qd_spin.blockSignals(True)
        self.gatk_snp_fs_spin.blockSignals(True)
        self.gatk_snp_sor_spin.blockSignals(True)
        self.gatk_snp_mq_spin.blockSignals(True)
        self.gatk_snp_mqrs_spin.blockSignals(True)
        self.gatk_snp_rprs_spin.blockSignals(True)
        self.gatk_indel_qd_spin.blockSignals(True)
        self.gatk_indel_fs_spin.blockSignals(True)
        self.gatk_indel_sor_spin.blockSignals(True)
        self.gatk_indel_rprs_spin.blockSignals(True)

        self.gatk_hard_filter_check.setChecked(s.get("run_gatk_hard_filter", True))
        self.gatk_snp_qd_spin.setValue(s.get("gatk_snp_qd", 2.0))
        self.gatk_snp_fs_spin.setValue(s.get("gatk_snp_fs", 60.0))
        self.gatk_snp_sor_spin.setValue(s.get("gatk_snp_sor", 3.0))
        self.gatk_snp_mq_spin.setValue(s.get("gatk_snp_mq", 40.0))
        self.gatk_snp_mqrs_spin.setValue(s.get("gatk_snp_mqrs", -12.5))
        self.gatk_snp_rprs_spin.setValue(s.get("gatk_snp_rprs", -8.0))
        self.gatk_indel_qd_spin.setValue(s.get("gatk_indel_qd", 2.0))
        self.gatk_indel_fs_spin.setValue(s.get("gatk_indel_fs", 200.0))
        self.gatk_indel_sor_spin.setValue(s.get("gatk_indel_sor", 10.0))
        self.gatk_indel_rprs_spin.setValue(s.get("gatk_indel_rprs", -20.0))

        self.gatk_hard_filter_check.blockSignals(False)
        self.gatk_snp_qd_spin.blockSignals(False)
        self.gatk_snp_fs_spin.blockSignals(False)
        self.gatk_snp_sor_spin.blockSignals(False)
        self.gatk_snp_mq_spin.blockSignals(False)
        self.gatk_snp_mqrs_spin.blockSignals(False)
        self.gatk_snp_rprs_spin.blockSignals(False)
        self.gatk_indel_qd_spin.blockSignals(False)
        self.gatk_indel_fs_spin.blockSignals(False)
        self.gatk_indel_sor_spin.blockSignals(False)
        self.gatk_indel_rprs_spin.blockSignals(False)

        # Parse Settings サブタブの設定
        self.parse_af_spin.blockSignals(False)
        self.parse_nhomalt_spin.blockSignals(False)

        # Pathogenicity Filter サブタブの設定
        self.filter_plp_check.blockSignals(False)
        self.filter_hgmd_check.blockSignals(False)
        self.filter_am_check.blockSignals(False)
        self.pathogenic_alphamissense_spin.blockSignals(False)
        self.filter_spliceai_check.blockSignals(False)
        self.pathogenic_spliceai_spin.blockSignals(False)
        self.filter_popeve_check.blockSignals(False)
        self.pathogenic_popeve_spin.blockSignals(False)
        self.excel_vep_full_check.blockSignals(False)
        self.excel_af_filtered_check.blockSignals(False)
        self.excel_slivar_check.blockSignals(False)
        self.excel_high_impact_check.blockSignals(False)
        self.excel_clinvar_plp_check.blockSignals(False)
        self.excel_hgmd_dm_check.blockSignals(False)
        self.excel_alphamissense_check.blockSignals(False)
        self.excel_spliceai_check.blockSignals(False)
        self.excel_revel_check.blockSignals(False)
        self.excel_cadd_check.blockSignals(False)
        self.excel_popeve_check.blockSignals(False)
        self.excel_row_highlight_check.blockSignals(False)

        # ブロック解除
        self.dv_check.blockSignals(False)
        self.gatk_check.blockSignals(False)
        self.min_dp_spin.blockSignals(False)
        self.gq_strict_spin.blockSignals(False)
        self.gq_loose_spin.blockSignals(False)
        self.ab_min_spin.blockSignals(False)
        self.ab_max_spin.blockSignals(False)
        self.af_spin.blockSignals(False)
        self.af_regeneron_spin.blockSignals(False)
        self.manta_exome_check.blockSignals(False)
        self.delly_exclude_edit.blockSignals(False)
        self.survivor_distance_spin.blockSignals(False)
        self.survivor_min_size_spin.blockSignals(False)
        self.survivor_type_combo.blockSignals(False)
        self.ctr_bam_pattern_edit.blockSignals(False)
        self.vep_fork_spin.blockSignals(False)
        self.vep_buffer_spin.blockSignals(False)
        self.vep_preset_combo.blockSignals(False)
        self.vep_dbnsfp_check.blockSignals(False)
        self.vep_spliceai_check.blockSignals(False)
        self.vep_clinvar_check.blockSignals(False)
        self.vep_cadd_check.blockSignals(False)
        self.vep_g2p_check.blockSignals(False)
        self.vep_hgmd_check.blockSignals(False)
        self.cnvkit_check.blockSignals(False)
        self.exomiser_check.blockSignals(False)
        self.exomiser_priority_combo.blockSignals(False)
        self.path_revel_check.blockSignals(False)
        self.path_mvp_check.blockSignals(False)
        self.path_cadd_check.blockSignals(False)
        self.path_mpc_check.blockSignals(False)
        self.path_am_check.blockSignals(False)
        self.skip_fastqc_check.blockSignals(False)
        self.skip_multiqc_check.blockSignals(False)
        self.gpu_spin.blockSignals(False)
        self.cnvkit_threads_spin.blockSignals(False)
        self.fastp_threads_spin.blockSignals(False)

        # Nextflow 設定の反映（PRESETSには含まれないのでsから直接取得）
        nf_settings = {
            "execution_engine": s.get("execution_engine", "bash"),
            "nf_profiles": s.get("nf_profiles", ["conda", "gpu", "local"]),
            "nf_resume": s.get("nf_resume", True),
            "nf_work_dir": s.get("nf_work_dir", ""),
            "nf_binary": s.get("nf_binary", ""),
            "nf_main_nf": s.get("nf_main_nf", "/home/user/NGS/nextflow/main.nf"),
            "nf_max_cpus": s.get("nf_max_cpus", 20),
            "nf_max_memory": s.get("nf_max_memory", 178),
        }
        self.apply_nextflow_settings(nf_settings)

    def on_annotsv_master_changed(self, enabled):
        """AnnotSVマスターフラグ変更時の処理"""
        self.on_setting_changed("run_annotsv", enabled)
        # 個別フラグの有効/無効を更新
        self.annotsv_cnvkit_check.setEnabled(enabled)
        self.annotsv_gcnv_check.setEnabled(enabled)
        self.annotsv_manta_check.setEnabled(enabled)
        self.annotsv_delly_check.setEnabled(enabled)
        self.annotsv_smoove_check.setEnabled(enabled)
        self.annotsv_survivor_check.setEnabled(enabled)
        if not enabled:
            # マスターフラグが無効の場合、個別フラグも無効化
            self.annotsv_cnvkit_check.setChecked(False)
            self.annotsv_gcnv_check.setChecked(False)
            self.annotsv_manta_check.setChecked(False)
            self.annotsv_delly_check.setChecked(False)
            self.annotsv_smoove_check.setChecked(False)
            self.annotsv_survivor_check.setChecked(False)

    def on_input_type_changed(self):
        """入力タイプ変更時の処理"""
        input_type = self.input_type_combo.currentData()
        self.on_setting_changed("input_type", input_type)
        
        # グループの表示/非表示を切り替え
        self.bam_input_group.setVisible(input_type == "bam")
        self.vcf_input_group.setVisible(input_type == "vcf")

    def on_setting_changed(self, key, value):
        """設定が変更された時"""
        self.current_settings[key] = value

        # カスタムモードに切り替え（設定が変更されたら常にカスタムに）
        # プリセット読み込み中は切り替えない
        if not self._loading_preset:
            self.switch_to_custom()
            self.update_time_estimate()

    def select_all_excel(self):
        """Excel出力を全て選択"""
        excel_checks = [
            self.excel_vep_full_check,
            self.excel_af_filtered_check,
            self.excel_slivar_check,
            self.excel_clinvar_plp_check,
            self.excel_hgmd_dm_check,
            self.excel_high_impact_check,
            self.excel_alphamissense_check,
            self.excel_spliceai_check,
            self.excel_revel_check,
            self.excel_cadd_check,
            self.excel_popeve_check,
            self.excel_row_highlight_check,
        ]
        for check in excel_checks:
            check.setChecked(True)

    def deselect_all_excel(self):
        """Excel出力を全て解除"""
        excel_checks = [
            self.excel_vep_full_check,
            self.excel_af_filtered_check,
            self.excel_slivar_check,
            self.excel_clinvar_plp_check,
            self.excel_hgmd_dm_check,
            self.excel_high_impact_check,
            self.excel_alphamissense_check,
            self.excel_spliceai_check,
            self.excel_revel_check,
            self.excel_cadd_check,
            self.excel_popeve_check,
            self.excel_row_highlight_check,
        ]
        for check in excel_checks:
            check.setChecked(False)

    def on_vep_preset_changed(self, index):
        """VEPアノテーションプリセット変更時"""
        presets = ["COMPREHENSIVE", "STANDARD", "MINIMAL"]
        descriptions = [
            "<b>COMPREHENSIVE:</b> 501 variant + 149 gene fields (OMIM, GenCC, HPO, GO, RVIS, HPA等)",
            "<b>STANDARD:</b> 80 variant + 51 gene fields (REVEL, CADD, AlphaMissense, ClinVar, OMIM, HPO等)",
            "<b>MINIMAL:</b> 12 variant + 8 gene fields (REVEL, CADD, ClinVar, gnomAD等、高速)"
        ]
        if 0 <= index < len(presets):
            self.current_settings["vep_annotation_preset"] = presets[index]
            self.vep_preset_desc.setText(descriptions[index])
            # カスタムモードに切り替え
            self.switch_to_custom()

    def on_exomiser_priority_changed(self, index):
        """Exomiser優先度アルゴリズム変更時"""
        priorities = ["hiPhivePrioritiser", "phenixPrioritiser", "phivePrioritiser"]
        if 0 <= index < len(priorities):
            self.current_settings["exomiser_priority"] = priorities[index]
            self.switch_to_custom()

    def on_skip_step_changed(self):
        """スキップステップチェックボックス変更時"""
        if self._loading_preset:
            return
        skip_steps = []
        for step_id, check in self.skip_step_checks.items():
            if check.isChecked():
                skip_steps.append(step_id)
        self.skip_steps_edit.blockSignals(True)
        self.skip_steps_edit.setText(",".join(skip_steps))
        self.skip_steps_edit.blockSignals(False)
        self.current_settings["skip_steps"] = ",".join(skip_steps)
        self.switch_to_custom()

    def on_skip_steps_text_changed(self, text):
        """スキップステップテキスト変更時"""
        if self._loading_preset:
            return
        steps = [s.strip() for s in text.split(",") if s.strip()]
        for step_id, check in self.skip_step_checks.items():
            check.blockSignals(True)
            check.setChecked(step_id in steps)
            check.blockSignals(False)
        self.current_settings["skip_steps"] = text
        self.switch_to_custom()

    def on_resume_changed(self, index):
        """Resume From変更時"""
        if self._loading_preset:
            return
        resume_step = self.resume_combo.itemData(index)
        self.current_settings["resume_from"] = resume_step
        self.switch_to_custom()

    def on_pathogenicity_sources_changed(self):
        """Exomiser病原性スコアソース変更時"""
        sources = []
        if self.path_revel_check.isChecked():
            sources.append("REVEL")
        if self.path_mvp_check.isChecked():
            sources.append("MVP")
        if self.path_cadd_check.isChecked():
            sources.append("CADD")
        if self.path_mpc_check.isChecked():
            sources.append("MPC")
        if self.path_am_check.isChecked():
            sources.append("ALPHA_MISSENSE")
        self.current_settings["exomiser_pathogenicity_sources"] = sources
        self.switch_to_custom()

    def switch_to_custom(self):
        """カスタムモードに切り替え"""
        # プリセット読み込み中は切り替えない
        if self._loading_preset:
            return
        if self.current_preset != "custom":
            self.current_preset = "custom"
            for k, card in self.preset_cards.items():
                card.set_selected(k == "custom")
            self.update_current_label()
            self.status_label.setText("設定が変更されました → CUSTOM カスタムモード")

    def update_current_label(self):
        """現在の設定ラベルを更新"""
        preset = PRESETS[self.current_preset]
        self.current_label.setText(f"{preset['icon']} 現在: {preset['name']}")
        self.current_label.setStyleSheet(f"font-weight: bold; color: {preset['color']};")

    def update_time_estimate(self):
        """所要時間の見積もりを更新"""
        s = self.current_settings

        # 基本時間（WES Trio想定、分単位）
        base_time = 30  # fastp + alignment

        if s.get("run_deepvariant", True):
            base_time += 20  # DeepVariant
        if s.get("run_gatk", True):
            base_time += 30  # GATK
        if not s.get("skip_fastqc", False):
            base_time += 10  # FastQC
        if s.get("run_cnvkit", False):
            base_time += 15  # CNVkit
        if s.get("run_exomiser", False):
            base_time += 15  # Exomiser

        # VEP（バリアント数による）
        base_time += 20  # VEP annotation

        hours = base_time // 60
        mins = base_time % 60

        if hours > 0:
            time_str = f"{hours}時間{mins}分"
        else:
            time_str = f"{mins}分"

        self.time_estimate_label.setText(f"""
        <b>推定所要時間（WES Trio）:</b> 約 {time_str}
        <br><br>
        <b>有効な解析:</b>
        <br>• バリアントコーラー: {self.get_caller_summary()}
        <br>• CNV: {self.get_cnv_summary()}
        <br>• Exomiser: {"有効" if s.get("run_exomiser", False) else "無効"}
        """)

    def get_caller_summary(self):
        s = self.current_settings
        callers = []
        if s.get("run_deepvariant", True):
            callers.append("DeepVariant")
        if s.get("run_gatk", True):
            callers.append("GATK")
        return ", ".join(callers) if callers else "なし"

    def get_cnv_summary(self):
        s = self.current_settings
        tools = []
        if s.get("run_cnvkit", False):
            tools.append("CNVkit")
        if s.get("run_gatk_gcnv", False):
            tools.append("gCNV")
        if s.get("run_exomedepth", False):
            tools.append("ExomeDepth")
        if s.get("run_cnv_ensemble", False):
            tools.append("Ensemble")
        if s.get("run_classifycnv", False):
            tools.append("ClassifyCNV")
        return ", ".join(tools) if tools else "なし"

    def show_preset_comparison(self):
        """プリセット比較ダイアログを表示"""
        dialog = PresetComparisonDialog(self)
        dialog.exec_()

    def show_vep_fields_detail(self):
        """VEPフィールド詳細ダイアログを表示"""
        dialog = VEPFieldsDetailDialog(self)
        dialog.exec_()

    def export_settings(self):
        """設定をJSONファイルにエクスポート"""
        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "設定をエクスポート",
            os.path.expanduser("~/NGS/pipeline_settings.json"),
            "JSON files (*.json)"
        )
        if file_path:
            export_data = {
                "preset": self.current_preset,
                "settings": self.current_settings,
                "exported_at": datetime.now().isoformat()
            }
            with open(file_path, 'w') as f:
                json.dump(export_data, f, indent=2)
            QMessageBox.information(self, "エクスポート完了", f"設定を保存しました:\n{file_path}")

    def import_settings(self):
        """設定をJSONファイルからインポート"""
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "設定をインポート",
            os.path.expanduser("~/NGS"),
            "JSON files (*.json)"
        )
        if file_path:
            with open(file_path, 'r') as f:
                import_data = json.load(f)
            self.current_settings = import_data.get("settings", {})
            self.current_preset = "custom"
            self.apply_settings_to_ui()
            for k, card in self.preset_cards.items():
                card.set_selected(k == "custom")
            self.update_current_label()
            self.update_time_estimate()
            QMessageBox.information(self, "インポート完了", f"設定を読み込みました:\n{file_path}")

    def reset_settings(self):
        """設定をリセット"""
        reply = QMessageBox.question(
            self,
            "リセット確認",
            "設定をバランスモードにリセットしますか？",
            QMessageBox.Yes | QMessageBox.No
        )
        if reply == QMessageBox.Yes:
            self.load_preset("standard")

    def apply_and_close(self):
        """設定を適用して閉じる（Nextflow設定を含む）"""
        self.settings_changed.emit(self.get_settings())
        self.accept()

    def get_settings(self):
        """現在の設定を取得（Nextflow設定を含む）"""
        settings = self.current_settings.copy()
        # Nextflow設定をマージ（PRESETSには含めず独立管理）
        settings.update(self.get_nextflow_settings())
        return settings

    def get_preset_name(self):
        """現在のプリセット名を取得"""
        return self.current_preset


class PresetComparisonDialog(QDialog):
    """プリセット比較ダイアログ"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("プリセット比較")
        self.setMinimumSize(800, 600)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # 比較テーブル
        comparison_text = """
<style>
table { border-collapse: collapse; width: 100%; }
th, td { border: 1px solid #ddd; padding: 8px; text-align: center; }
th { background-color: #3498db; color: white; }
tr:nth-child(even) { background-color: #f2f2f2; }
.yes { color: #1a8535; font-weight: bold; }
.no { color: #e74c3c; }
</style>

<table>
<tr>
    <th>設定項目</th>
    <th>🚀 MINIMAL</th>
    <th>⚖️ STANDARD</th>
    <th>🛡️ COMPREHENSIVE</th>
</tr>
<tr>
    <td><b>VEP Annotation</b></td>
    <td>20 fields</td>
    <td>130 fields</td>
    <td>650+ fields</td>
</tr>
<tr>
    <td><b>DeepVariant</b></td>
    <td class="yes">✔</td>
    <td class="yes">✔</td>
    <td class="yes">✔</td>
</tr>
<tr>
    <td><b>GATK HC</b></td>
    <td class="no">✖</td>
    <td class="yes">✔</td>
    <td class="yes">✔</td>
</tr>
<tr>
    <td><b>FastQC/MultiQC</b></td>
    <td class="no">スキップ</td>
    <td class="yes">実行</td>
    <td class="yes">実行</td>
</tr>
<tr>
    <td><b>CNVkit</b></td>
    <td class="no">✖</td>
    <td class="yes">✔</td>
    <td class="yes">✔</td>
</tr>
<tr>
    <td><b>Exomiser</b></td>
    <td class="no">✖</td>
    <td class="yes">✔</td>
    <td class="yes">✔</td>
</tr>
<tr>
    <td><b>Exomiser Sources</b></td>
    <td>REVEL, MVP</td>
    <td>REVEL, MVP, CADD</td>
    <td>REVEL, MVP, CADD, MPC, AM</td>
</tr>
<tr>
    <td><b>Min DP</b></td>
    <td>8</td>
    <td>10</td>
    <td>15</td>
</tr>
<tr>
    <td><b>GQ Strict</b></td>
    <td>15</td>
    <td>20</td>
    <td>30</td>
</tr>
<tr>
    <td><b>gnomAD AF Max</b></td>
    <td>2%</td>
    <td>1%</td>
    <td>0.5%</td>
</tr>
</table>

<br>
<b>推奨:</b>
<ul>
<li><b>スクリーニング・テスト:</b> MINIMAL 高速モード</li>
<li><b>通常の臨床解析:</b> STANDARD 通常モード</li>
<li><b>詳細な臨床解析:</b> COMPREHENSIVE 包括モード</li>
</ul>
        """

        text_edit = QTextEdit()
        text_edit.setHtml(comparison_text)
        text_edit.setReadOnly(True)
        layout.addWidget(text_edit)

        # 閉じるボタン
        buttons = QDialogButtonBox(QDialogButtonBox.Ok)
        buttons.accepted.connect(self.accept)
        layout.addWidget(buttons)


class VEPFieldsDetailDialog(QDialog):
    """VEPアノテーションフィールド詳細ダイアログ"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("VEP アノテーションフィールド詳細")
        self.setMinimumSize(900, 700)
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # タイトル
        title = QLabel("📝 VEP アノテーションプリセット フィールド一覧")
        title.setFont(QFont("Arial", 14, QFont.Bold))
        title.setAlignment(Qt.AlignCenter)
        layout.addWidget(title)

        # サマリーテーブル
        summary_group = QGroupBox("フィールド数まとめ")
        summary_layout = QVBoxLayout(summary_group)

        summary_table = QTextEdit()
        summary_table.setReadOnly(True)
        summary_table.setMaximumHeight(180)
        summary_table.setHtml("""
<style>
table { border-collapse: collapse; width: 100%; font-size: 12px; }
th, td { border: 1px solid #ddd; padding: 6px; text-align: center; }
th { background-color: #34495e; color: white; }
tr:nth-child(even) { background-color: #f9f9f9; }
.minimal { color: #e74c3c; font-weight: bold; }
.standard { color: #3498db; font-weight: bold; }
.comprehensive { color: #1a8535; font-weight: bold; }
</style>
<table>
<tr>
  <th>プリセット</th>
  <th>dbNSFP Variant</th>
  <th>dbNSFP Gene</th>
  <th>合計目安</th>
  <th>用途</th>
</tr>
<tr>
  <td class="minimal">🚀 MINIMAL</td>
  <td>11 fields</td>
  <td>7 fields</td>
  <td>20+</td>
  <td>スクリーニング・高速</td>
</tr>
<tr>
  <td class="standard">⚖️ STANDARD</td>
  <td>80 fields</td>
  <td>51 fields</td>
  <td>130+</td>
  <td>通常の臨床解析</td>
</tr>
<tr>
  <td class="comprehensive">🛡️ COMPREHENSIVE</td>
  <td>501 fields</td>
  <td>148 fields</td>
  <td>650+</td>
  <td>詳細解析・難症例</td>
</tr>
</table>
<br>
<b>設定ファイルの場所:</b> <code>/home/user/NGS/config/</code>
<pre style="background: #f5f5f5; padding: 8px; font-size: 11px; margin-top: 5px;">
├── dbnsfp_variant_minimal.txt      (11 fields)
├── dbnsfp_gene_minimal.txt         (7 fields)
├── dbnsfp_variant_standard.txt     (80 fields)
├── dbnsfp_gene_standard.txt        (51 fields)
├── dbnsfp_variant_all_fields.txt   (501 fields)
└── dbnsfp_gene_all_fields.txt      (148 fields)
</pre>
        """)
        summary_layout.addWidget(summary_table)
        layout.addWidget(summary_group)

        # タブウィジェット
        tabs = QTabWidget()

        # MINIMAL タブ
        minimal_tab = self.create_minimal_tab()
        tabs.addTab(minimal_tab, "🚀 MINIMAL (20 fields)")

        # STANDARD タブ
        standard_tab = self.create_standard_tab()
        tabs.addTab(standard_tab, "⚖️ STANDARD (130 fields)")

        # COMPREHENSIVE タブ
        comprehensive_tab = self.create_comprehensive_tab()
        tabs.addTab(comprehensive_tab, "🛡️ COMPREHENSIVE (650 fields)")

        layout.addWidget(tabs)

        # 閉じるボタン
        buttons = QDialogButtonBox(QDialogButtonBox.Ok)
        buttons.accepted.connect(self.accept)
        layout.addWidget(buttons)

    def create_minimal_tab(self):
        """MINIMALプリセットタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        content = QTextEdit()
        content.setReadOnly(True)
        content.setHtml("""
<h2><font color="#e74c3c">🚀 MINIMAL プリセット (20+ fields)</font></h2>
<p><b>用途:</b> スクリーニング・テスト・高速解析</p>

<h3><font color="#e74c3c">● dbNSFP バリアントフィールド (12 fields)</font></h3>
<p><b>● 病原性スコア</b></p>
<ul>
  <li><b>REVEL_score</b> - 統合病原性スコア (推奨)</li>
  <li><b>CADD_phred</b> - 有害性スコア (&gt;20が有意)</li>
  <li><b>AlphaMissense_score/pred</b> - DeepMind AI予測</li>
</ul>
<p><b>● 機能予測</b></p>
<ul>
  <li><b>SIFT_pred</b> - アミノ酸置換影響予測</li>
  <li><b>Polyphen2_HDIV_pred</b> - 構造的影響予測</li>
  <li><b>MutationTaster_pred</b> - 疾患原因性予測</li>
</ul>
<p><b>● 臨床情報</b></p>
<ul>
  <li><b>clinvar_clnsig</b> - ClinVar病原性分類</li>
  <li><b>clinvar_trait</b> - ClinVar関連疾患</li>
</ul>
<p><b>● 集団頻度</b></p>
<ul>
  <li><b>gnomAD4.1_joint_AF</b> - 全体アレル頻度</li>
  <li><b>gnomAD4.1_joint_POPMAX_AF</b> - 最大集団頻度</li>
  <li><b>gnomAD4.1_joint_nhomalt</b> - ホモ接合数</li>
</ul>

<h3><font color="#e74c3c">● dbNSFP 遺伝子フィールド (8 fields)</font></h3>
<p><b>● 遺伝子制約</b></p>
<ul>
  <li><b>gnomAD_pLI</b> - LoF不耐性確率</li>
  <li><b>gnomAD_pRec</b> - 劣性遺伝確率</li>
  <li><b>gnomAD_LOEUF</b> - LoF観測/期待比</li>
</ul>
<p><b>● 疾患関連</b></p>
<ul>
  <li><b>OMIM_id</b> - OMIM遺伝子ID</li>
  <li><b>Disease_description</b> - 疾患説明</li>
  <li><b>HPO_id/HPO_name</b> - 表現型オントロジー</li>
</ul>
<p><b>● その他</b></p>
<ul>
  <li><b>Essential_gene</b> - 必須遺伝子フラグ</li>
</ul>

<h3><font color="#9b59b6">● VEP標準アノテーション (--everything)</font></h3>
<p><b>● 基本情報</b></p>
<ul>
  <li><b>Gene/Feature/SYMBOL</b> - 遺伝子ID・転写産物ID・遺伝子シンボル</li>
  <li><b>BIOTYPE</b> - 転写産物タイプ (protein_coding等)</li>
  <li><b>CANONICAL</b> - 標準転写産物フラグ</li>
  <li><b>MANE_SELECT/MANE_PLUS_CLINICAL</b> - MANE転写産物</li>
  <li><b>Consequence</b> - 変異の結果 (missense, frameshift等)</li>
</ul>
<p><b>● HGVS表記</b></p>
<ul>
  <li><b>HGVSc</b> - cDNAレベル表記 (c.123A&gt;G)</li>
  <li><b>HGVSp</b> - タンパク質レベル表記 (p.Lys41Arg)</li>
  <li><b>HGVSg</b> - ゲノムレベル表記</li>
</ul>
<p><b>● 集団頻度 (VEP内蔵)</b></p>
<ul>
  <li><b>AF</b> - 1000 Genomes全体頻度</li>
  <li><b>gnomADe_AF/gnomADg_AF</b> - gnomAD exome/genome頻度</li>
  <li><b>MAX_AF/MAX_AF_POPS</b> - 最大集団頻度</li>
</ul>

<h3><font color="#9b59b6">● VEPプラグイン</font></h3>
<p><b>● SpliceAI (スプライシング予測)</b></p>
<ul>
  <li><b>SpliceAI_pred_DS_AG</b> - Acceptor Gain スコア</li>
  <li><b>SpliceAI_pred_DS_AL</b> - Acceptor Loss スコア</li>
  <li><b>SpliceAI_pred_DS_DG</b> - Donor Gain スコア</li>
  <li><b>SpliceAI_pred_DS_DL</b> - Donor Loss スコア</li>
</ul>
<p><b>● G2P (Gene2Phenotype)</b></p>
<ul>
  <li><b>G2P_gene_disease</b> - 遺伝子-疾患関連</li>
  <li><b>G2P_consequence</b> - 変異結果タイプ</li>
  <li><b>G2P_organ_list</b> - 影響臓器リスト</li>
  <li><b>G2P_panels</b> - 疾患パネル</li>
</ul>
<p><b>● HGMD (Human Gene Mutation Database)</b></p>
<ul>
  <li><b>HGMD_CLASS</b> - 変異分類 (DM/DM?/DP/DFP/FP/FTV)</li>
  <li><b>HGMD_PHEN</b> - 表現型・疾患名</li>
  <li><b>HGMD_RANKSCORE</b> - ランクスコア</li>
</ul>
        """)
        layout.addWidget(content)
        return widget

    def create_standard_tab(self):
        """STANDARDプリセットタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        content = QTextEdit()
        content.setReadOnly(True)
        content.setHtml("""
<h2><font color="#3498db">⚖️ STANDARD プリセット (130+ fields)</font></h2>
<p><b>用途:</b> 通常の臨床解析・診断支援</p>

<h3><font color="#3498db">● dbNSFP バリアントフィールド (80 fields)</font></h3>
<p><b>● 統合病原性スコア (推奨)</b></p>
<ul>
  <li><b>REVEL_score/rankscore</b> - 統合スコア (最重要)</li>
  <li><b>MVP_score, gMVP_score</b> - ミスセンス予測</li>
  <li><b>BayesDel_addAF/noAF_score</b> - ベイズ統合</li>
  <li><b>MetaRNN_score/pred</b> - ディープラーニング予測</li>
  <li><b>ClinPred_score/pred</b> - 臨床予測</li>
</ul>
<p><b>● AI・機械学習スコア</b></p>
<ul>
  <li><b>CADD_phred/raw</b> - 有害性スコア</li>
  <li><b>AlphaMissense_score/pred</b> - DeepMind予測</li>
  <li><b>MutPred2_score/pred</b> - 機能影響予測</li>
  <li><b>ESM1b_score/pred</b> - タンパク質言語モデル</li>
  <li><b>popEVE_score/pred</b> - 進化的保存性</li>
</ul>
<p><b>● 従来の機能予測</b></p>
<ul>
  <li><b>SIFT_score/pred, SIFT4G</b></li>
  <li><b>Polyphen2_HDIV/HVAR</b></li>
  <li><b>MutationTaster, MutationAssessor</b></li>
  <li><b>PROVEAN, VEST4, MetaSVM, MetaLR</b></li>
  <li><b>M-CAP, MPC, PrimateAI, DEOGEN2</b></li>
</ul>
<p><b>● ClinVar詳細</b></p>
<ul>
  <li><b>clinvar_id/clnsig/trait/review</b></li>
  <li><b>clinvar_hgvs/OMIM_id/Orphanet_id</b></li>
</ul>
<p><b>● 保存性スコア</b></p>
<ul>
  <li><b>GERP++_RS</b> - ゲノム進化速度</li>
  <li><b>phyloP100way/470way</b> - 系統発生保存性</li>
  <li><b>phastCons100way/470way</b> - 保存領域</li>
</ul>
<p><b>● 集団頻度 (詳細)</b></p>
<ul>
  <li><b>gnomAD4.1</b> - 全体・各集団 (AFR/AMR/ASJ/EAS/FIN/NFE/SAS)</li>
  <li><b>RegeneronME</b> - 中東集団</li>
  <li><b>AllofUs</b> - All of Us研究</li>
</ul>
<p><b>● その他</b></p>
<ul>
  <li><b>Interpro_domain</b> - タンパク質ドメイン</li>
  <li><b>Ancestral_allele</b> - 祖先型アレル</li>
</ul>

<h3><font color="#3498db">● dbNSFP 遺伝子フィールド (51 fields)</font></h3>
<p><b>● 遺伝子制約・LoF耐性</b></p>
<ul>
  <li><b>gnomAD_pLI/pRec/pNull/LOEUF/MOEUF</b></li>
  <li><b>ExAC_pLI/pRec/pNull</b></li>
  <li><b>RVIS_EVS/ExAC</b> - 残差変異不耐性</li>
  <li><b>LoFtool_score, GDI, GDI-Phred</b></li>
</ul>
<p><b>● ハプロ不全</b></p>
<ul>
  <li><b>P(HI), HIPred_score, GHIS</b></li>
  <li><b>ClinGen_Haploinsufficiency</b></li>
</ul>
<p><b>● 疾患データベース</b></p>
<ul>
  <li><b>OMIM (MIM_id, phenotype_id, disease)</b></li>
  <li><b>Orphanet (disorder_id, disorder, association_type)</b></li>
  <li><b>GenCC (id, disease_title, impact_class, inheritance)</b></li>
</ul>
<p><b>● 表現型・機能</b></p>
<ul>
  <li><b>HPO_id/HPO_name</b> - ヒト表現型</li>
  <li><b>GO (biological_process, cellular_component, molecular_function)</b></li>
  <li><b>Pathway (Uniprot, KEGG)</b></li>
</ul>
<p><b>● モデル生物</b></p>
<ul>
  <li><b>MGI_mouse_gene/phenotype</b></li>
  <li><b>ZFIN_zebrafish_gene/phenotype</b></li>
</ul>
<p><b>● 必須遺伝子</b></p>
<ul>
  <li><b>Essential_gene, Essential_gene_CRISPR/CRISPR2</b></li>
</ul>

<h3><font color="#9b59b6">● VEP標準アノテーション (--everything)</font></h3>
<p><b>● 基本情報</b></p>
<ul>
  <li><b>Gene/Feature/SYMBOL</b> - 遺伝子ID・転写産物ID・遺伝子シンボル</li>
  <li><b>BIOTYPE</b> - 転写産物タイプ (protein_coding等)</li>
  <li><b>CANONICAL/MANE_SELECT</b> - 標準・MANE転写産物</li>
  <li><b>Consequence</b> - 変異の結果 (missense, frameshift等)</li>
  <li><b>IMPACT</b> - 影響度 (HIGH/MODERATE/LOW/MODIFIER)</li>
</ul>
<p><b>● HGVS表記・タンパク質</b></p>
<ul>
  <li><b>HGVSc/HGVSp/HGVSg</b> - cDNA/タンパク質/ゲノム表記</li>
  <li><b>Amino_acids/Codons</b> - アミノ酸・コドン変化</li>
  <li><b>SIFT/PolyPhen</b> - VEP内蔵予測</li>
</ul>
<p><b>● 集団頻度・その他</b></p>
<ul>
  <li><b>AF/gnomADe_AF/gnomADg_AF</b> - 集団頻度</li>
  <li><b>DOMAINS</b> - タンパク質ドメイン</li>
  <li><b>PUBMED</b> - 関連論文ID</li>
</ul>

<h3><font color="#9b59b6">● VEPプラグイン</font></h3>
<p><b>● dbNSFP (バリアント・遺伝子)</b></p>
<ul>
  <li>上記dbNSFPフィールド参照</li>
</ul>
<p><b>● SpliceAI (Illumina深層学習)</b></p>
<ul>
  <li><b>SpliceAI_pred_DS_AG/AL/DG/DL</b> - 4方向スプライススコア</li>
  <li><b>SpliceAI_pred_DP_*</b> - 位置オフセット</li>
</ul>
<p><b>● G2P (Gene2Phenotype)</b></p>
<ul>
  <li><b>G2P_gene_disease/consequence/organ_list/panels</b></li>
</ul>
<p><b>● HGMD Pro (Human Gene Mutation Database)</b></p>
<ul>
  <li><b>HGMD_CLASS</b> - 変異分類 (DM/DM?/DP/DFP/FP/FTV)</li>
  <li><b>HGMD_PHEN/RANKSCORE</b> - 表現型・ランク</li>
</ul>
        """)
        layout.addWidget(content)
        return widget

    def create_comprehensive_tab(self):
        """COMPREHENSIVEプリセットタブ"""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        content = QTextEdit()
        content.setReadOnly(True)
        content.setHtml("""
<h2><font color="#1a8535">🛡️ COMPREHENSIVE プリセット (650+ fields)</font></h2>
<p><b>用途:</b> 詳細な臨床解析・研究・難症例</p>

<h3><font color="#1a8535">● dbNSFP バリアントフィールド (501 fields)</font></h3>
<p><i>STANDARDの全フィールドに加えて:</i></p>
<p><b>● 追加の病原性スコア</b></p>
<ul>
  <li><b>DANN, Eigen, fathmm</b></li>
  <li><b>LRT, GenoCanyon, fitCons</b></li>
  <li><b>LINSIGHT, bStatistic</b></li>
</ul>
<p><b>● dbNSFP内スプライシング予測</b></p>
<ul>
  <li><b>MaxEntScan, dbscSNV (ada/rf)</b></li>
  <li><b>splicing_consensus_ada/rf</b></li>
</ul>
<p><b>● タンパク質構造</b></p>
<ul>
  <li><b>Uniprot (acc/entry/feature)</b></li>
  <li><b>HGVSp/HGVSc 詳細</b></li>
</ul>
<p><b>● 集団頻度 (全データベース)</b></p>
<ul>
  <li><b>gnomAD4.1 全サブ集団・品質指標</b></li>
  <li><b>1000Genomes (全集団)</b></li>
  <li><b>ESP6500, ExAC, UK10K</b></li>
  <li><b>TWINSUK, ALSPAC, TOMMO</b></li>
  <li><b>Korea (KRGDB), Iran (GME)</b></li>
</ul>
<p><b>● 保存性 (詳細)</b></p>
<ul>
  <li><b>SiPhy, GERP++</b></li>
  <li><b>phyloP/phastCons (多種比較)</b></li>
</ul>

<h3><font color="#1a8535">● dbNSFP 遺伝子フィールド (149 fields)</font></h3>
<p><i>STANDARDの全フィールドに加えて:</i></p>
<p><b>● 発現情報</b></p>
<ul>
  <li><b>HPA (Human Protein Atlas)</b></li>
  <li><b>GTEx (組織発現)</b></li>
  <li><b>Expression_egenetics</b></li>
</ul>
<p><b>● 進化・比較ゲノム</b></p>
<ul>
  <li><b>RVIS (全スコア)</b></li>
  <li><b>EvoTol</b></li>
</ul>
<p><b>● 相互作用</b></p>
<ul>
  <li><b>PPI (タンパク質相互作用)</b></li>
  <li><b>BioCarta, Reactome</b></li>
</ul>
<p><b>● 疾患・表現型 (詳細)</b></p>
<ul>
  <li><b>OMIM (全関連情報)</b></li>
  <li><b>Orphanet (全カテゴリ)</b></li>
  <li><b>HPO (全階層)</b></li>
  <li><b>GenCC (全エビデンス)</b></li>
</ul>
<p><b>● 機能アノテーション</b></p>
<ul>
  <li><b>GO (全オントロジー)</b></li>
  <li><b>KEGG (全パスウェイ)</b></li>
  <li><b>ConsensusPathDB</b></li>
</ul>

<h3><font color="#9b59b6">● VEP標準アノテーション (--everything)</font></h3>
<p><b>● 基本情報</b></p>
<ul>
  <li><b>Gene/Feature/SYMBOL</b> - 遺伝子ID・転写産物ID・遺伝子シンボル</li>
  <li><b>BIOTYPE</b> - 転写産物タイプ (protein_coding等)</li>
  <li><b>CANONICAL/MANE_SELECT/MANE_PLUS_CLINICAL</b> - 標準・MANE転写産物</li>
  <li><b>Consequence/IMPACT</b> - 変異結果・影響度</li>
  <li><b>TSL/APPRIS</b> - 転写産物サポートレベル</li>
</ul>
<p><b>● HGVS・タンパク質詳細</b></p>
<ul>
  <li><b>HGVSc/HGVSp/HGVSg</b> - 全レベルHGVS表記</li>
  <li><b>Amino_acids/Codons/Protein_position</b> - 変化詳細</li>
  <li><b>SIFT/PolyPhen</b> - VEP内蔵予測</li>
  <li><b>DOMAINS</b> - Pfam/PROSITE等ドメイン</li>
</ul>
<p><b>● 集団頻度・その他</b></p>
<ul>
  <li><b>AF/gnomADe_AF/gnomADg_AF/MAX_AF</b> - 集団頻度</li>
  <li><b>PUBMED</b> - 関連論文ID</li>
  <li><b>GENE_PHENO</b> - 遺伝子-表現型関連</li>
</ul>

<h3><font color="#9b59b6">● VEPプラグイン</font></h3>
<p><b>● dbNSFP (バリアント・遺伝子) - 上記参照</b></p>
<p><b>● SpliceAI (スプライシング予測) - Illumina深層学習</b></p>
<ul>
  <li><b>SpliceAI_pred_DS_AG</b> - Acceptor Gain スコア (0-1)</li>
  <li><b>SpliceAI_pred_DS_AL</b> - Acceptor Loss スコア (0-1)</li>
  <li><b>SpliceAI_pred_DS_DG</b> - Donor Gain スコア (0-1)</li>
  <li><b>SpliceAI_pred_DS_DL</b> - Donor Loss スコア (0-1)</li>
  <li><b>SpliceAI_pred_DP_*</b> - 各方向の位置オフセット</li>
  <li><font color="#666666"><i>※ スコア &gt;0.2: 潜在的影響, &gt;0.5: 高影響, &gt;0.8: 非常に高影響</i></font></li>
</ul>
<p><b>● G2P (Gene2Phenotype) - DECIPHER/EBI</b></p>
<ul>
  <li><b>G2P_gene_disease</b> - 遺伝子-疾患関連</li>
  <li><b>G2P_consequence</b> - 変異結果タイプ (LoF, missense等)</li>
  <li><b>G2P_organ_list</b> - 影響臓器リスト</li>
  <li><b>G2P_panels</b> - 疾患パネル (DD, Eye, Cancer等)</li>
  <li><b>G2P_confidence</b> - エビデンス信頼度</li>
</ul>
<p><b>● HGMD Pro (Human Gene Mutation Database)</b></p>
<ul>
  <li><b>HGMD_CLASS</b> - 変異分類</li>
  <ul>
    <li><font color="#666666">DM: Disease-causing mutation (疾患原因変異)</font></li>
    <li><font color="#666666">DM?: Likely disease-causing</font></li>
    <li><font color="#666666">DP: Disease-associated polymorphism</font></li>
    <li><font color="#666666">DFP: Disease-associated polymorphism with functional evidence</font></li>
    <li><font color="#666666">FP: In vitro/laboratory functional polymorphism</font></li>
    <li><font color="#666666">FTV: Frameshift/truncating variant</font></li>
  </ul>
  <li><b>HGMD_PHEN</b> - 表現型・疾患名</li>
  <li><b>HGMD_RANKSCORE</b> - ランクスコア</li>
</ul>

<hr>
<p><font color="#e67e22"><b>注意:</b> COMPREHENSIVEはSTANDARDの約3-5倍の処理時間がかかります。<br>
通常の臨床解析ではSTANDARDを推奨します。</font></p>
        """)
        layout.addWidget(content)
        return widget


#===============================================================================
#                           メイン
#===============================================================================

def main():
    app = QApplication(sys.argv)

    # スタイル設定
    app.setStyle('Fusion')

    window = PipelineSettingsGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
