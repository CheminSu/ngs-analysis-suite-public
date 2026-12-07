#!/usr/bin/env python3
"""
╔══════════════════════════════════════════════════════════════╗
║  Singleton Pipeline v2 - 専用GUIアプリケーション              ║
║  シングルトンWGS/WES解析に完全特化                            ║
╚══════════════════════════════════════════════════════════════╝

起動: python3 singleton_gui.py
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import subprocess
import os
import sys
import threading
import csv
import time
from datetime import datetime
from pathlib import Path

PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPTS_DIR = os.path.join(os.path.dirname(os.path.dirname(PIPELINE_DIR)), 'scripts')

# ── カラーテーマ ──
COLORS = {
    'bg':         '#0f1923',
    'bg_light':   '#1a2733',
    'bg_card':    '#213040',
    'accent':     '#00b4d8',
    'accent2':    '#0077b6',
    'green':      '#2ecc71',
    'red':        '#e74c3c',
    'orange':     '#f39c12',
    'yellow':     '#f1c40f',
    'text':       '#ecf0f1',
    'text_dim':   '#7f8c8d',
    'text_sec':   '#95a5a6',
    'border':     '#2c3e50',
    'input_bg':   '#1e2d3d',
    'input_fg':   '#ecf0f1',
}

# ── 固定パス ──
TARGET_BED = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed'
TARGET_INTERVAL = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.interval_list'
GCNV_REF = '/data/extradrive3/reference/20260318_ReadCount/gCNV_hdf'
CLINCNV_REF = '/data/extradrive3/reference/20260318_ReadCount/ClinCNV_bed'
DEFAULT_OUTDIR = '/data/extradrive2/results'


class RoundedFrame(tk.Canvas):
    """角丸フレーム"""
    def __init__(self, parent, bg_color, radius=12, **kwargs):
        super().__init__(parent, bg=parent['bg'], highlightthickness=0, **kwargs)
        self.bg_color = bg_color
        self.radius = radius
        self.inner_frame = tk.Frame(self, bg=bg_color)
        self.bind('<Configure>', self._draw)

    def _draw(self, event=None):
        self.delete('bg')
        w, h, r = self.winfo_width(), self.winfo_height(), self.radius
        self.create_rounded_rect(0, 0, w, h, r, fill=self.bg_color, outline='', tags='bg')
        self.create_window(r, r, window=self.inner_frame, anchor='nw',
                          width=w - 2*r, height=h - 2*r)

    def create_rounded_rect(self, x1, y1, x2, y2, r, **kwargs):
        points = [
            x1+r, y1, x1+r, y1, x2-r, y1, x2-r, y1,
            x2, y1, x2, y1+r, x2, y1+r, x2, y2-r,
            x2, y2-r, x2, y2, x2-r, y2, x2-r, y2,
            x1+r, y2, x1+r, y2, x1, y2, x1, y2-r,
            x1, y2-r, x1, y1+r, x1, y1+r, x1, y1,
        ]
        return self.create_polygon(points, smooth=True, **kwargs)


class SingletonGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("Singleton Pipeline v2")
        self.root.geometry("1200x900")
        self.root.configure(bg=COLORS['bg'])
        self.root.minsize(1000, 700)

        self.process = None
        self.start_time = None

        self._build_ui()

    # ══════════════════════════════════════════════════════════════════════════
    # UI構築
    # ══════════════════════════════════════════════════════════════════════════
    def _build_ui(self):
        # ── ヘッダー ──
        header = tk.Frame(self.root, bg=COLORS['accent2'], height=70)
        header.pack(fill='x')
        header.pack_propagate(False)

        hdr_left = tk.Frame(header, bg=COLORS['accent2'])
        hdr_left.pack(side='left', fill='y', padx=25)
        tk.Label(hdr_left, text="Singleton Pipeline v2",
                 font=('Segoe UI', 20, 'bold'), bg=COLORS['accent2'], fg='white').pack(anchor='w', pady=(12, 0))
        tk.Label(hdr_left, text="WGS/WES Single-Sample Analysis  |  GATK gCNV + ClinCNV (100-ref panel)  |  DeepVariant + GATK",
                 font=('Segoe UI', 9), bg=COLORS['accent2'], fg='#aad4e6').pack(anchor='w')

        # Status indicator
        self.status_dot = tk.Canvas(header, width=20, height=20, bg=COLORS['accent2'], highlightthickness=0)
        self.status_dot.pack(side='right', padx=25, pady=25)
        self.status_dot.create_oval(2, 2, 18, 18, fill=COLORS['text_dim'], outline='')
        self.status_label = tk.Label(header, text="待機中", font=('Segoe UI', 11),
                                      bg=COLORS['accent2'], fg='#aad4e6')
        self.status_label.pack(side='right')

        # ── タブ ──
        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill='both', expand=True, padx=0, pady=0)

        style = ttk.Style()
        style.configure('TNotebook', background=COLORS['bg'], borderwidth=0)
        style.configure('TNotebook.Tab', background=COLORS['bg_light'], foreground=COLORS['text'],
                        padding=[20, 8], font=('Segoe UI', 10, 'bold'))
        style.map('TNotebook.Tab',
                   background=[('selected', COLORS['accent2'])],
                   foreground=[('selected', 'white')])

        # Tab 1: 入力設定
        self.tab_input = tk.Frame(self.notebook, bg=COLORS['bg'])
        self.notebook.add(self.tab_input, text='  入力設定  ')

        # Tab 2: 解析オプション
        self.tab_options = tk.Frame(self.notebook, bg=COLORS['bg'])
        self.notebook.add(self.tab_options, text='  解析オプション  ')

        # Tab 3: 実行・ログ
        self.tab_run = tk.Frame(self.notebook, bg=COLORS['bg'])
        self.notebook.add(self.tab_run, text='  実行  ')

        self._build_input_tab()
        self._build_options_tab()
        self._build_run_tab()

    # ── Tab 1: 入力設定 ──
    def _build_input_tab(self):
        tab = self.tab_input

        # ── 入力タイプ選択 ──
        type_frame = tk.Frame(tab, bg=COLORS['bg'])
        type_frame.pack(fill='x', padx=30, pady=(20, 10))

        tk.Label(type_frame, text="入力タイプ", font=('Segoe UI', 13, 'bold'),
                 bg=COLORS['bg'], fg=COLORS['accent']).pack(anchor='w')

        btn_frame = tk.Frame(type_frame, bg=COLORS['bg'])
        btn_frame.pack(fill='x', pady=8)

        self.input_type = tk.StringVar(value='fastq')
        input_types = [
            ('fastq', 'FASTQ', 'QC → Alignment → Variant Calling → 全解析'),
            ('bam',   'BAM',   'Variant Calling → 全解析 (アライメント済み)'),
            ('vcf',   'VCF',   'Downstream解析 (BAM指定でCNV/SV/Repeatも実行)'),
        ]

        for val, label, desc in input_types:
            f = tk.Frame(btn_frame, bg=COLORS['bg_card'], padx=15, pady=10, relief='flat',
                        highlightthickness=2, highlightbackground=COLORS['border'])
            f.pack(side='left', padx=5, fill='x', expand=True)
            rb = tk.Radiobutton(f, text=label, variable=self.input_type, value=val,
                               font=('Segoe UI', 12, 'bold'), bg=COLORS['bg_card'], fg=COLORS['text'],
                               selectcolor=COLORS['bg_card'], activebackground=COLORS['bg_card'],
                               activeforeground=COLORS['accent'],
                               command=self._update_input_fields)
            rb.pack(anchor='w')
            tk.Label(f, text=desc, font=('Segoe UI', 8), bg=COLORS['bg_card'],
                     fg=COLORS['text_dim']).pack(anchor='w')

        # ── サンプル情報 ──
        info_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                             highlightthickness=1, highlightbackground=COLORS['border'])
        info_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(info_frame, text="サンプル情報", font=('Segoe UI', 12, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).grid(row=0, column=0, columnspan=6, sticky='w', pady=(0,10))

        # Row 1: Sample ID + Sex
        tk.Label(info_frame, text="サンプルID *", font=('Segoe UI', 10),
                 bg=COLORS['bg_card'], fg=COLORS['text']).grid(row=1, column=0, sticky='w', padx=5)
        self.sample_id = tk.StringVar()
        self._entry(info_frame, self.sample_id, width=25).grid(row=1, column=1, padx=5, pady=3)

        tk.Label(info_frame, text="性別", font=('Segoe UI', 10),
                 bg=COLORS['bg_card'], fg=COLORS['text']).grid(row=1, column=2, sticky='w', padx=15)
        self.sex = tk.StringVar(value='unknown')
        sex_cb = ttk.Combobox(info_frame, textvariable=self.sex,
                               values=['male', 'female', 'unknown'], width=10, state='readonly')
        sex_cb.grid(row=1, column=3, padx=5, pady=3)

        # Row 2: HPO
        tk.Label(info_frame, text="HPO用語", font=('Segoe UI', 10),
                 bg=COLORS['bg_card'], fg=COLORS['text']).grid(row=2, column=0, sticky='w', padx=5)
        self.hpo_terms = tk.StringVar()
        self._entry(info_frame, self.hpo_terms, width=70).grid(row=2, column=1, columnspan=5, padx=5, pady=3, sticky='w')

        tk.Label(info_frame, text="例: HP:0002435,HP:0000609,HP:0001263  (Exomiserで使用)",
                 font=('Segoe UI', 8), bg=COLORS['bg_card'], fg=COLORS['text_dim']).grid(
            row=3, column=1, columnspan=5, sticky='w', padx=5)

        # ── ファイル入力 ──
        file_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                             highlightthickness=1, highlightbackground=COLORS['border'])
        file_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(file_frame, text="入力ファイル", font=('Segoe UI', 12, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,10))

        self.file_entries = {}
        self.file_labels = {}
        self.file_frames = {}

        file_fields = [
            ('file1', 'FASTQ R1 / BAM / DeepVariant VCF *'),
            ('file2', 'FASTQ R2 / BAI / GATK VCF *'),
            ('bam',   'BAM (VCFモード時、CNV/SV解析に必要)'),
            ('bai',   'BAI (自動検出)'),
        ]

        for key, label in file_fields:
            f = tk.Frame(file_frame, bg=COLORS['bg_card'])
            f.pack(fill='x', pady=2)
            self.file_frames[key] = f
            lbl = tk.Label(f, text=label, font=('Segoe UI', 9), bg=COLORS['bg_card'],
                          fg=COLORS['text'], width=38, anchor='w')
            lbl.pack(side='left')
            self.file_labels[key] = lbl
            var = tk.StringVar()
            self.file_entries[key] = var
            self._entry(f, var, width=55).pack(side='left', padx=5)
            tk.Button(f, text="...", font=('Segoe UI', 9), bg=COLORS['bg_light'],
                     fg=COLORS['text'], relief='flat', width=3,
                     command=lambda v=var: self._browse(v)).pack(side='left')

        # ── 出力ディレクトリ ──
        out_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                            highlightthickness=1, highlightbackground=COLORS['border'])
        out_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(out_frame, text="出力ディレクトリ", font=('Segoe UI', 12, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,5))
        f = tk.Frame(out_frame, bg=COLORS['bg_card'])
        f.pack(fill='x')
        self.outdir = tk.StringVar(value=DEFAULT_OUTDIR)
        self._entry(f, self.outdir, width=70).pack(side='left', padx=5)
        tk.Button(f, text="...", font=('Segoe UI', 9), bg=COLORS['bg_light'],
                 fg=COLORS['text'], relief='flat', width=3,
                 command=lambda: self._browse_dir(self.outdir)).pack(side='left')

        self._update_input_fields()

    # ── Tab 2: 解析オプション ──
    def _build_options_tab(self):
        tab = self.tab_options

        # ── 解析モジュール ──
        mod_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                            highlightthickness=1, highlightbackground=COLORS['border'])
        mod_frame.pack(fill='x', padx=30, pady=(20, 10))

        tk.Label(mod_frame, text="解析モジュール", font=('Segoe UI', 13, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,10))

        modules = [
            ('SNV',       'DeepVariant + GATK HaplotypeCaller → 統合リスト',  True,  True,  '#2ecc71'),
            ('CNV',       'GATK gCNV + ClinCNV (100-sample cohort) → Ensemble + ClassifyCNV', True, True, '#3498db'),
            ('Exomiser',  '表現型ベース優先度スコアリング (hiPhive)',           True,  True,  '#9b59b6'),
            ('ME',        'SCRAMble Mobile Element検出 (Alu/L1/SVA)',        True,  True,  '#e67e22'),
            ('PromoterAI','プロモーター変異の発現影響予測 (GPU必須)',         False, False, '#ff6b6b'),
            ('SpliceAI_L','SpliceAI Local再計算 (パネル遺伝子)',            False, False, '#c0392b'),
            ('Expansion', 'ExpansionHunter STRリピート伸長検出',               True,  True,  '#1abc9c'),
            ('Mosaic',    'Mutect2 tumor-only モザイクバリアント検出',          True,  True,  '#e74c3c'),
            ('mtDNA',     'ミトコンドリアDNA解析 + gnomAD/MITOMAP + Haplogrep', True, True,  '#f39c12'),
            ('AnnotSV',   'CNV/SVアノテーション (ClinGen, OMIM, gnomAD-SV)',  True,  True,  '#7f8c8d'),
            ('Clinical_sheet', 'exon±10bp 統合Excel (DV+GATK, ToMMo/CADD/REVEL/AM/SpliceAI/gnomAD/ClinVar/HGMD/OMIM)', True, False, '#16a085'),
        ]

        self.module_vars = {}
        for i, (name, desc, default, required, color) in enumerate(modules):
            f = tk.Frame(mod_frame, bg=COLORS['bg_card'])
            f.pack(fill='x', pady=2)

            # Color dot
            c = tk.Canvas(f, width=12, height=12, bg=COLORS['bg_card'], highlightthickness=0)
            c.pack(side='left', padx=(0, 8))
            c.create_oval(1, 1, 11, 11, fill=color, outline='')

            var = tk.BooleanVar(value=default)
            self.module_vars[name] = var
            state = 'disabled' if required else 'normal'
            cb = tk.Checkbutton(f, text=f"{name}", variable=var, state=state,
                               font=('Segoe UI', 10, 'bold'), bg=COLORS['bg_card'], fg=COLORS['text'],
                               selectcolor=COLORS['bg_card'], activebackground=COLORS['bg_card'])
            cb.pack(side='left')
            tk.Label(f, text=f"  {desc}", font=('Segoe UI', 9),
                     bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')
            if required:
                tk.Label(f, text=" (必須)", font=('Segoe UI', 8, 'bold'),
                         bg=COLORS['bg_card'], fg=COLORS['orange']).pack(side='left')

        # ── CNV解析設定 ──
        cnv_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                            highlightthickness=1, highlightbackground=COLORS['border'])
        cnv_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(cnv_frame, text="CNV解析設定", font=('Segoe UI', 13, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,10))

        # gCNV モード選択
        mode_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        mode_frame.pack(fill='x', pady=(0, 8))

        tk.Label(mode_frame, text="GATK gCNV モード:", font=('Segoe UI', 10, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['text']).pack(anchor='w')

        self.gcnv_mode = tk.StringVar(value='auto')
        gcnv_modes = [
            ('auto',   '自動判別', 'モデルがあればCASE、なければCOHORT'),
            ('case',   'CASE (推奨)', '保存済みモデルで高速実行 (~5分)'),
            ('cohort', 'COHORT', 'モデルを新規構築 (~3時間)'),
        ]
        for val, label, desc in gcnv_modes:
            f = tk.Frame(mode_frame, bg=COLORS['bg_card'])
            f.pack(fill='x', padx=15)
            rb = tk.Radiobutton(f, text=label, variable=self.gcnv_mode, value=val,
                               font=('Segoe UI', 10), bg=COLORS['bg_card'], fg=COLORS['text'],
                               selectcolor=COLORS['bg_card'], activebackground=COLORS['bg_card'],
                               command=self._check_gcnv_model_status)
            rb.pack(side='left')
            tk.Label(f, text=f"  {desc}", font=('Segoe UI', 8),
                     bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')

        # コーラー選択
        caller_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        caller_frame.pack(fill='x', pady=5)

        self.run_gcnv = tk.BooleanVar(value=True)
        self.run_clincnv = tk.BooleanVar(value=True)
        tk.Checkbutton(caller_frame, text="gCNV (100ref)", variable=self.run_gcnv,
                       font=('Segoe UI', 10), bg=COLORS['bg_card'], fg=COLORS['text'],
                       selectcolor=COLORS['bg_card'], state='disabled').pack(side='left', padx=(0,20))
        tk.Checkbutton(caller_frame, text="ClinCNV (100ref)", variable=self.run_clincnv,
                       font=('Segoe UI', 10), bg=COLORS['bg_card'], fg=COLORS['text'],
                       selectcolor=COLORS['bg_card']).pack(side='left')

        # 保存済みモデルパス
        model_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        model_frame.pack(fill='x', pady=(8, 0))
        tk.Label(model_frame, text="保存済みモデル:", font=('Segoe UI', 10, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['text']).pack(anchor='w')

        GCNV_MODEL_BASE = '/data/extradrive3/reference/20260318_ReadCount/gcnv_model'
        self.cnv_model_paths = {}
        model_fields = [
            ('gcnv_model',  'gcnv-model',  os.path.join(GCNV_MODEL_BASE, 'gcnv-model')),
            ('ploidy_model', 'ploidy-model', os.path.join(GCNV_MODEL_BASE, 'ploidy-model')),
            ('ploidy_calls', 'ploidy-calls', os.path.join(GCNV_MODEL_BASE, 'ploidy-calls')),
        ]
        for key, label, default_path in model_fields:
            f = tk.Frame(model_frame, bg=COLORS['bg_card'])
            f.pack(fill='x', pady=1)
            tk.Label(f, text=f"  {label}", font=('Consolas', 9),
                     bg=COLORS['bg_card'], fg=COLORS['text_dim'], width=14, anchor='w').pack(side='left')
            var = tk.StringVar(value=default_path)
            self.cnv_model_paths[key] = var
            self._entry(f, var, width=50).pack(side='left', padx=3)
            tk.Button(f, text="...", font=('Segoe UI', 8), bg=COLORS['bg_light'],
                     fg=COLORS['text'], relief='flat', width=3,
                     command=lambda v=var: self._browse_dir(v)).pack(side='left')

        # QSフィルタ閾値
        qs_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        qs_frame.pack(fill='x', pady=(8, 0))
        tk.Label(qs_frame, text="QSフィルタ:", font=('Segoe UI', 9, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['text']).pack(side='left')

        self.cnv_filter_vars = {}
        cnv_filters = [
            ('DEL >=', 'qs_del', '100'),
            ('DUP >=', 'qs_dup', '50'),
            ('Min exons', 'min_exons', '3'),
            ('scoreG', 'scoreG', '40'),
            ('lengthG', 'lengthG', '3'),
        ]
        for label, key, default in cnv_filters:
            tk.Label(qs_frame, text=f"  {label}", font=('Segoe UI', 8),
                     bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')
            var = tk.StringVar(value=default)
            self.cnv_filter_vars[key] = var
            self._entry(qs_frame, var, width=4).pack(side='left', padx=2)

        # Auto-downsample (CNV PoN 深度補正)
        ds_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        ds_frame.pack(fill='x', pady=(10, 0))
        self.enable_auto_downsample = tk.BooleanVar(value=True)
        tk.Checkbutton(ds_frame, text="Auto-downsample (PoN深度補正)",
                       variable=self.enable_auto_downsample,
                       font=('Segoe UI', 10), bg=COLORS['bg_card'], fg=COLORS['text'],
                       selectcolor=COLORS['bg_card']).pack(side='left')
        tk.Label(ds_frame, text="  Patient depth > PoN上限 の場合、自動でダウンサンプルして偽陽性を抑制",
                 font=('Segoe UI', 8), bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')

        ds_param_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        ds_param_frame.pack(fill='x', pady=(2, 0))
        tk.Label(ds_param_frame, text="  PoN Target Depth:", font=('Segoe UI', 8),
                 bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')
        self.pon_target_depth = tk.StringVar(value='43')
        self._entry(ds_param_frame, self.pon_target_depth, width=5).pack(side='left', padx=2)
        tk.Label(ds_param_frame, text="x   Upper Threshold:", font=('Segoe UI', 8),
                 bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')
        self.pon_upper_depth = tk.StringVar(value='55')
        self._entry(ds_param_frame, self.pon_upper_depth, width=5).pack(side='left', padx=2)
        tk.Label(ds_param_frame, text="x", font=('Segoe UI', 8),
                 bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')

        # モデルステータス表示
        self.cnv_status_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        self.cnv_status_frame.pack(fill='x', pady=(10, 0))
        self.cnv_status_label = tk.Label(self.cnv_status_frame, text="",
                                          font=('Consolas', 9), bg=COLORS['bg_card'],
                                          fg=COLORS['text_dim'], justify='left')
        self.cnv_status_label.pack(anchor='w')

        # 初回ステータスチェック
        self._check_gcnv_model_status()

        # ── Advanced CNV (cnv_wes_pipeline: read-depth精緻化 / 感度特異度向上) ──
        adv_frame = tk.Frame(cnv_frame, bg=COLORS['bg_card'])
        adv_frame.pack(fill='x', pady=(12, 0))
        tk.Label(adv_frame, text="Advanced CNV (read-depth精緻化):", font=('Segoe UI', 10, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['text']).pack(anchor='w')
        self.cnv_adv_vars = {}
        adv_toggles = [
            ('pca_denoise', 'SVD/PCA denoise (CoNIFER/XHMM; 系統バイアス除去・CNV信号保護)', True),
            ('cnv_baf', 'BAF統合 (VizCNV; アレル不均衡・copy-neutral LOH)', False),
            ('run_ecole', 'ECOLE (Transformer per-exon caller; Mandiracioglu 2024)', False),
            ('refined_view', '洗練 chromosome view (染色体配色/ACMG/BAFパネル)', True),
        ]
        for key, label, default in adv_toggles:
            var = tk.BooleanVar(value=default)
            self.cnv_adv_vars[key] = var
            tk.Checkbutton(adv_frame, text=label, variable=var, font=('Segoe UI', 9),
                           bg=COLORS['bg_card'], fg=COLORS['text'],
                           selectcolor=COLORS['bg_card']).pack(anchor='w', padx=(8, 0))
        sig_frame = tk.Frame(adv_frame, bg=COLORS['bg_card'])
        sig_frame.pack(fill='x', pady=(2, 0))
        tk.Label(sig_frame, text="  有意性ゲート (per-sample z; 高=偽陽性厳格):", font=('Segoe UI', 8),
                 bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')
        self.cnv_min_significance = tk.StringVar(value='4.0')
        self._entry(sig_frame, self.cnv_min_significance, width=4).pack(side='left', padx=2)

        # ── Gene Panel (Genomics England PanelApp) ──
        panel_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                              highlightthickness=1, highlightbackground=COLORS['border'])
        panel_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(panel_frame, text="Gene Panel (Genomics England PanelApp)", font=('Segoe UI', 13, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,8))
        tk.Label(panel_frame, text="レポートに疾患別パネル遺伝子フィルタタブを追加（複数選択可）。AF<1%, Hom≤1 で絞り込み。",
                 font=('Segoe UI', 8), bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(anchor='w')

        panel_grid = tk.Frame(panel_frame, bg=COLORS['bg_card'])
        panel_grid.pack(fill='x', pady=(5, 0))

        self.gene_panel_vars = {}
        _panel_options = [
            ('Neurology_ID',        '脳神経 (知的障害)',       '1,888 genes'),
            ('Epilepsy',            'てんかん',               '820 genes'),
            ('Cardiology',          '心臓 (心筋症)',          '209 genes'),
            ('Nephrology',          '腎臓',                  '134 genes'),
            ('Immunology',          '免疫不全',               '446 genes'),
            ('Haematology',         '血液 (貧血等)',           '117 genes'),
            ('Developmental_DDG2P', '発達遅滞 (DDG2P)',       '2,195 genes'),
            ('Metabolic',           '代謝 (ミトコンドリア)',     '340 genes'),
            ('Skeletal',            '骨系統疾患',             '472 genes'),
            ('Sensory_Hearing',     '難聴',                  '217 genes'),
            ('Sensory_Eye',         '眼科 (網膜)',            '351 genes'),
        ]
        for i, (key, label_jp, count) in enumerate(_panel_options):
            row = i // 3
            col = i % 3
            var = tk.BooleanVar(value=False)
            self.gene_panel_vars[key] = var
            f = tk.Frame(panel_grid, bg=COLORS['bg_card'])
            f.grid(row=row, column=col, sticky='w', padx=5, pady=2)
            tk.Checkbutton(f, text=f'{label_jp}', variable=var,
                          font=('Segoe UI', 9), bg=COLORS['bg_card'], fg=COLORS['text'],
                          selectcolor=COLORS['bg_card']).pack(side='left')
            tk.Label(f, text=f'({count})', font=('Segoe UI', 7),
                    bg=COLORS['bg_card'], fg=COLORS['text_dim']).pack(side='left')

        # Select All / Clear All
        btn_frame = tk.Frame(panel_frame, bg=COLORS['bg_card'])
        btn_frame.pack(fill='x', pady=(5, 0))
        tk.Button(btn_frame, text="全選択", command=lambda: [v.set(True) for v in self.gene_panel_vars.values()],
                 font=('Segoe UI', 8), width=8).pack(side='left', padx=4)
        tk.Button(btn_frame, text="クリア", command=lambda: [v.set(False) for v in self.gene_panel_vars.values()],
                 font=('Segoe UI', 8), width=8).pack(side='left', padx=4)

        # ── フィルタ設定 ──
        filt_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                             highlightthickness=1, highlightbackground=COLORS['border'])
        filt_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(filt_frame, text="SNVフィルタ閾値", font=('Segoe UI', 13, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,10))

        grid = tk.Frame(filt_frame, bg=COLORS['bg_card'])
        grid.pack(fill='x')

        filters = [
            ('DP (最小)', 'min_dp', '15'),
            ('GQ (最小)', 'gq_strict', '30'),
            ('gnomAD AF', 'af_max', '0.005'),
            ('REVEL (最小)', 'revel', '0.4'),
            ('CADD (最小)', 'cadd', '20'),
            ('SpliceAI (最小)', 'spliceai', '0.5'),
        ]
        self.filter_vars = {}
        for i, (label, key, default) in enumerate(filters):
            col = i % 3
            row = i // 3
            tk.Label(grid, text=label, font=('Segoe UI', 9), bg=COLORS['bg_card'],
                     fg=COLORS['text']).grid(row=row, column=col*2, sticky='e', padx=8, pady=4)
            var = tk.StringVar(value=default)
            self.filter_vars[key] = var
            self._entry(grid, var, width=8).grid(row=row, column=col*2+1, padx=4, pady=4)

        # ── リファレンス情報 (読み取り専用) ──
        ref_frame = tk.Frame(tab, bg=COLORS['bg_card'], padx=20, pady=15,
                            highlightthickness=1, highlightbackground=COLORS['border'])
        ref_frame.pack(fill='x', padx=30, pady=10)

        tk.Label(ref_frame, text="リファレンス設定 (固定)", font=('Segoe UI', 13, 'bold'),
                 bg=COLORS['bg_card'], fg=COLORS['accent']).pack(anchor='w', pady=(0,10))

        refs = [
            ("BED", "Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed (294,637 regions)"),
            ("Genome", "GRCh38 (Broad assembly38)"),
            ("CNV Panel", "100 samples (gCNV HDF5 + ClinCNV multicov BED)"),
            ("VEP", "COMPREHENSIVE (dbNSFP5, SpliceAI, ClinVar, HGMD, CADD, G2P)"),
            ("Exomiser", "v14.0.2 (hiPhive, REVEL/MVP/CADD/MPC/AlphaMissense)"),
        ]
        for label, value in refs:
            f = tk.Frame(ref_frame, bg=COLORS['bg_card'])
            f.pack(fill='x', pady=1)
            tk.Label(f, text=f"{label}:", font=('Segoe UI', 9, 'bold'),
                     bg=COLORS['bg_card'], fg=COLORS['text'], width=12, anchor='e').pack(side='left')
            tk.Label(f, text=f"  {value}", font=('Segoe UI', 9),
                     bg=COLORS['bg_card'], fg=COLORS['text_sec']).pack(side='left')

    # ── Tab 3: 実行 ──
    def _build_run_tab(self):
        tab = self.tab_run

        # ── ボタン ──
        btn_frame = tk.Frame(tab, bg=COLORS['bg'])
        btn_frame.pack(fill='x', padx=30, pady=20)

        self.run_btn = tk.Button(btn_frame, text="  解析開始  ", font=('Segoe UI', 16, 'bold'),
                                  bg=COLORS['green'], fg='white', relief='flat',
                                  padx=40, pady=12, cursor='hand2',
                                  command=self._run_pipeline)
        self.run_btn.pack(side='left', padx=5)

        self.stop_btn = tk.Button(btn_frame, text=" 停止 ", font=('Segoe UI', 12),
                                   bg=COLORS['red'], fg='white', relief='flat',
                                   padx=20, pady=8, cursor='hand2',
                                   command=self._stop_pipeline, state='disabled')
        self.stop_btn.pack(side='left', padx=15)

        # 既存の Result から Clinical_sheet(exon±10, DV+GATK, ToMMo) だけを生成
        self.clinical_btn = tk.Button(btn_frame, text=" Clinical_sheet生成 ",
                                       font=('Segoe UI', 11), bg=COLORS['accent'], fg='white',
                                       relief='flat', padx=18, pady=8, cursor='hand2',
                                       command=self._generate_clinical_sheet)
        self.clinical_btn.pack(side='left', padx=5)

        # Timer
        self.timer_label = tk.Label(btn_frame, text="", font=('Consolas', 12),
                                     bg=COLORS['bg'], fg=COLORS['text_dim'])
        self.timer_label.pack(side='right', padx=20)

        # ── プログレスバー ──
        self.progress = ttk.Progressbar(tab, mode='indeterminate', length=400)
        self.progress.pack(fill='x', padx=30, pady=(0, 10))

        # ── サマリーカード ──
        summary_frame = tk.Frame(tab, bg=COLORS['bg'])
        summary_frame.pack(fill='x', padx=30, pady=(0, 10))

        cards = [
            ('sample_card', 'サンプル', '-', COLORS['accent']),
            ('input_card',  '入力',    '-', COLORS['green']),
            ('step_card',   'ステップ', '-', COLORS['orange']),
            ('elapsed_card','経過時間', '-', COLORS['text_dim']),
        ]
        self.summary_cards = {}
        for key, label, value, color in cards:
            f = tk.Frame(summary_frame, bg=COLORS['bg_card'], padx=15, pady=10,
                        highlightthickness=1, highlightbackground=COLORS['border'])
            f.pack(side='left', fill='x', expand=True, padx=3)
            tk.Label(f, text=label, font=('Segoe UI', 8), bg=COLORS['bg_card'],
                     fg=COLORS['text_dim']).pack(anchor='w')
            lbl = tk.Label(f, text=value, font=('Segoe UI', 13, 'bold'),
                          bg=COLORS['bg_card'], fg=color)
            lbl.pack(anchor='w')
            self.summary_cards[key] = lbl

        # ── ログ ──
        log_frame = tk.Frame(tab, bg=COLORS['bg'])
        log_frame.pack(fill='both', expand=True, padx=30, pady=(0, 15))

        tk.Label(log_frame, text="実行ログ", font=('Segoe UI', 11, 'bold'),
                 bg=COLORS['bg'], fg=COLORS['text_dim']).pack(anchor='w', pady=(0, 5))

        self.log_text = scrolledtext.ScrolledText(
            log_frame, height=20, font=('Consolas', 9),
            bg=COLORS['bg_light'], fg=COLORS['text'],
            insertbackground=COLORS['accent'],
            selectbackground=COLORS['accent2'],
            relief='flat', borderwidth=2
        )
        self.log_text.pack(fill='both', expand=True)

        # Log tags for colors
        self.log_text.tag_configure('info', foreground=COLORS['accent'])
        self.log_text.tag_configure('success', foreground=COLORS['green'])
        self.log_text.tag_configure('error', foreground=COLORS['red'])
        self.log_text.tag_configure('warn', foreground=COLORS['orange'])
        self.log_text.tag_configure('step', foreground=COLORS['yellow'], font=('Consolas', 9, 'bold'))

    # ══════════════════════════════════════════════════════════════════════════
    # ヘルパーメソッド
    # ══════════════════════════════════════════════════════════════════════════
    def _entry(self, parent, var, width=30):
        return tk.Entry(parent, textvariable=var, width=width,
                       font=('Consolas', 9), bg=COLORS['input_bg'], fg=COLORS['input_fg'],
                       insertbackground=COLORS['accent'], relief='flat', borderwidth=4)

    def _browse(self, var):
        path = filedialog.askopenfilename()
        if path:
            var.set(path)

    def _browse_dir(self, var):
        path = filedialog.askdirectory()
        if path:
            var.set(path)

    def _check_gcnv_model_status(self):
        """保存済みモデルの存在を確認してステータス表示"""
        checks = []
        all_ok = True

        gcnv_model = self.cnv_model_paths['gcnv_model'].get()
        ploidy_model = self.cnv_model_paths['ploidy_model'].get()
        ploidy_calls = self.cnv_model_paths['ploidy_calls'].get()

        # gcnv-model/denoising_config.json
        config_path = os.path.join(gcnv_model, 'denoising_config.json')
        if os.path.isfile(config_path):
            checks.append(('ok', 'gcnv-model/denoising_config.json'))
        else:
            checks.append(('ng', f'gcnv-model/denoising_config.json  NOT FOUND'))
            all_ok = False

        # ploidy-model/
        if os.path.isdir(ploidy_model):
            n_files = len([f for f in os.listdir(ploidy_model) if not f.startswith('.')])
            checks.append(('ok', f'ploidy-model/ ({n_files} files)'))
        else:
            checks.append(('ng', 'ploidy-model/  NOT FOUND'))
            all_ok = False

        # ploidy-calls/
        if os.path.isdir(ploidy_calls):
            n_samples = len([d for d in os.listdir(ploidy_calls) if d.startswith('SAMPLE_')])
            checks.append(('ok', f'ploidy-calls/ ({n_samples} samples)'))
        else:
            checks.append(('ng', 'ploidy-calls/  NOT FOUND'))
            all_ok = False

        # ステータステキスト
        lines = []
        for status, msg in checks:
            mark = '\u2713' if status == 'ok' else '\u2717'
            lines.append(f"  {mark} {msg}")

        mode = self.gcnv_mode.get()
        if mode == 'auto':
            if all_ok:
                lines.append(f"\n  \u2192 CASEモード使用可能 (高速)")
            else:
                lines.append(f"\n  \u2192 COHORTモードで実行 (モデル新規構築)")
        elif mode == 'case':
            if all_ok:
                lines.append(f"\n  \u2192 CASEモード: OK")
            else:
                lines.append(f"\n  \u2717 CASEモード: モデルが不完全 - COHORTを選択してください")

        color = COLORS['green'] if all_ok else COLORS['orange']
        self.cnv_status_label.config(text='\n'.join(lines), fg=color)

    def _update_input_fields(self):
        itype = self.input_type.get()
        labels = {
            'fastq': {'file1': 'FASTQ R1 *', 'file2': 'FASTQ R2 *', 'bam': '', 'bai': ''},
            'bam':   {'file1': 'BAM *', 'file2': 'BAI *', 'bam': '', 'bai': ''},
            'vcf':   {'file1': 'DeepVariant VCF *', 'file2': 'GATK VCF *',
                      'bam': 'BAM (CNV/SV/Repeat用)', 'bai': 'BAI (自動検出)'},
        }
        for key, label in labels[itype].items():
            if label:
                self.file_labels[key].config(text=label)
                self.file_frames[key].pack(fill='x', pady=2)
            else:
                self.file_frames[key].pack_forget()

    def _log(self, msg, tag=None):
        if tag:
            self.log_text.insert('end', msg + '\n', tag)
        else:
            # Auto-detect tag
            if 'ERROR' in msg or 'error' in msg or 'エラー' in msg:
                self.log_text.insert('end', msg + '\n', 'error')
            elif 'COMPLETE' in msg or '完了' in msg or 'Succeeded' in msg:
                self.log_text.insert('end', msg + '\n', 'success')
            elif 'WARNING' in msg or '警告' in msg:
                self.log_text.insert('end', msg + '\n', 'warn')
            elif msg.startswith('===') or msg.startswith('['):
                self.log_text.insert('end', msg + '\n', 'step')
            else:
                self.log_text.insert('end', msg + '\n')
        self.log_text.see('end')

    def _set_status(self, text, color):
        self.status_label.config(text=text)
        self.status_dot.delete('all')
        self.status_dot.create_oval(2, 2, 18, 18, fill=color, outline='')

    def _update_timer(self):
        if self.start_time and self.process:
            elapsed = int(time.time() - self.start_time)
            h, m, s = elapsed // 3600, (elapsed % 3600) // 60, elapsed % 60
            self.timer_label.config(text=f"{h:02d}:{m:02d}:{s:02d}")
            self.summary_cards['elapsed_card'].config(text=f"{h:02d}:{m:02d}:{s:02d}")
            self.root.after(1000, self._update_timer)

    # ══════════════════════════════════════════════════════════════════════════
    # パイプライン実行
    # ══════════════════════════════════════════════════════════════════════════
    def _validate(self):
        if not self.sample_id.get().strip():
            messagebox.showerror("入力エラー", "サンプルIDを入力してください")
            self.notebook.select(0)
            return False
        if not self.file_entries['file1'].get().strip():
            messagebox.showerror("入力エラー", "入力ファイルを指定してください")
            self.notebook.select(0)
            return False
        outdir = self.outdir.get().strip()
        if not outdir:
            messagebox.showerror("入力エラー", "出力ディレクトリを指定してください")
            self.notebook.select(0)
            return False
        return True

    def _generate_samplesheet(self):
        sid = self.sample_id.get().strip()
        sex = self.sex.get()
        hpo = self.hpo_terms.get().strip()
        itype = self.input_type.get()
        outdir = self.outdir.get().strip()
        ts = datetime.now().strftime('%Y%m%d_%H%M%S')

        os.makedirs(os.path.join(outdir, 'config'), exist_ok=True)
        ss_path = os.path.join(outdir, 'config', f'samplesheet_{ts}.csv')

        if itype == 'fastq':
            header = ['sample', 'fastq_1', 'fastq_2', 'sex', 'hpo_terms']
            row = [sid, self.file_entries['file1'].get(), self.file_entries['file2'].get(), sex, hpo]
        elif itype == 'bam':
            header = ['sample', 'bam', 'bai', 'sex', 'hpo_terms']
            row = [sid, self.file_entries['file1'].get(), self.file_entries['file2'].get(), sex, hpo]
        else:
            bam = self.file_entries['bam'].get() or 'NA'
            bai = self.file_entries['bai'].get() or (bam.replace('.bam', '.bai') if bam != 'NA' else 'NA')
            header = ['sample', 'dv_vcf', 'gatk_vcf', 'bam', 'bai', 'sex', 'hpo_terms']
            row = [sid, self.file_entries['file1'].get(), self.file_entries['file2'].get(), bam, bai, sex, hpo]

        with open(ss_path, 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerow(row)

        return ss_path

    def _run_pipeline(self):
        if not self._validate():
            return

        # Switch to run tab
        self.notebook.select(2)

        self.run_btn.config(state='disabled')
        self.stop_btn.config(state='normal')
        self._set_status("実行中", COLORS['orange'])
        self.progress.start(10)

        # Update summary cards
        self.summary_cards['sample_card'].config(text=self.sample_id.get())
        self.summary_cards['input_card'].config(text=self.input_type.get().upper())
        self.summary_cards['step_card'].config(text="初期化中...")

        ss_path = self._generate_samplesheet()
        outdir = self.outdir.get().strip()

        cmd = [
            'nextflow', 'run', os.path.join(PIPELINE_DIR, 'main.nf'),
            '-profile', 'standard',
            '--input', ss_path,
            '--input_type', self.input_type.get(),
            '--outdir', outdir,
            '--hpo_terms', self.hpo_terms.get().strip() or 'HP:0000001',
            '--min_dp', self.filter_vars['min_dp'].get(),
            '--gq_strict', self.filter_vars['gq_strict'].get(),
            '--af_gnomad_max', self.filter_vars['af_max'].get(),
            '--revel_threshold', self.filter_vars['revel'].get(),
            '--cadd_threshold', self.filter_vars['cadd'].get(),
            '-resume',
        ]

        # SV analysis removed (Singleton WES uses SCRAMble for ME detection instead)
        cmd.extend(['--run_sv_analysis', 'false'])
        if not self.module_vars.get('AnnotSV', tk.BooleanVar(value=True)).get():
            cmd.extend(['--run_annotsv', 'false'])
        # SCRAMble (ME detection)
        if self.module_vars.get('ME', tk.BooleanVar(value=True)).get():
            cmd.extend(['--run_scramble', 'true'])
        else:
            cmd.extend(['--run_scramble', 'false'])
        # PromoterAI (GPU required)
        if self.module_vars.get('PromoterAI', tk.BooleanVar(value=False)).get():
            cmd.extend(['--run_promoterai', 'true'])
        else:
            cmd.extend(['--run_promoterai', 'false'])

        # Clinical_sheet (exon±10bp, DV+GATK統合, ToMMo補完)
        if self.module_vars.get('Clinical_sheet', tk.BooleanVar(value=True)).get():
            cmd.extend(['--run_clinical_sheet', 'true'])
        else:
            cmd.extend(['--run_clinical_sheet', 'false'])
        if not self.run_clincnv.get():
            cmd.extend(['--run_clincnv', 'false'])

        # ── CNV gCNV モード設定 ──
        gcnv_mode = self.gcnv_mode.get()
        gcnv_model_path = self.cnv_model_paths['gcnv_model'].get()
        ploidy_calls_path = self.cnv_model_paths['ploidy_calls'].get()

        if gcnv_mode == 'case':
            # CASEモード: 保存済みモデルを強制使用
            cmd.extend(['--gcnv_saved_model_dir', gcnv_model_path])
            cmd.extend(['--gcnv_saved_ploidy_dir', ploidy_calls_path])
        elif gcnv_mode == 'cohort':
            # COHORTモード: モデルを新規構築
            cmd.extend(['--gcnv_saved_model_dir', ''])
            cmd.extend(['--gcnv_saved_ploidy_dir', ''])
        else:
            # 自動判別: モデルが存在すればCASE
            config_json = os.path.join(gcnv_model_path, 'denoising_config.json')
            if os.path.isfile(config_json) and os.path.isdir(ploidy_calls_path):
                cmd.extend(['--gcnv_saved_model_dir', gcnv_model_path])
                cmd.extend(['--gcnv_saved_ploidy_dir', ploidy_calls_path])

        # CNV QSフィルタ閾値
        cmd.extend(['--gcnv_qs_del', self.cnv_filter_vars['qs_del'].get()])
        cmd.extend(['--gcnv_qs_dup', self.cnv_filter_vars['qs_dup'].get()])
        cmd.extend(['--gcnv_min_exons', self.cnv_filter_vars['min_exons'].get()])
        cmd.extend(['--clincnv_scoreG', self.cnv_filter_vars['scoreG'].get()])
        cmd.extend(['--clincnv_lengthG', self.cnv_filter_vars['lengthG'].get()])

        # Auto-downsample
        if self.enable_auto_downsample.get():
            cmd.extend(['--enable_auto_downsample', 'true'])
            cmd.extend(['--gcnv_pon_target_depth', self.pon_target_depth.get()])
            cmd.extend(['--gcnv_pon_upper_depth', self.pon_upper_depth.get()])
        else:
            cmd.extend(['--enable_auto_downsample', 'false'])

        # Advanced CNV (cnv_wes_pipeline read-depth refinement)
        if getattr(self, 'cnv_adv_vars', None):
            run_adv = any(v.get() for v in self.cnv_adv_vars.values())
            cmd.extend(['--run_cnv_wes_advanced', 'true' if run_adv else 'false'])
            cmd.extend(['--cnv_wes_pca_denoise', 'true' if self.cnv_adv_vars['pca_denoise'].get() else 'false'])
            cmd.extend(['--cnv_wes_baf', 'true' if self.cnv_adv_vars['cnv_baf'].get() else 'false'])
            cmd.extend(['--cnv_wes_ecole', 'true' if self.cnv_adv_vars['run_ecole'].get() else 'false'])
            cmd.extend(['--cnv_wes_refined_view', 'true' if self.cnv_adv_vars['refined_view'].get() else 'false'])
            cmd.extend(['--cnv_wes_min_significance', self.cnv_min_significance.get()])

        # Gene Panel
        selected_panels = [k for k, v in self.gene_panel_vars.items() if v.get()]
        if selected_panels:
            cmd.extend(['--gene_panel', ','.join(selected_panels)])

        # ── ログ出力 ──
        gcnv_mode_label = {'auto': '自動判別', 'case': 'CASE (高速)', 'cohort': 'COHORT (構築)'}
        cnv_callers = 'gCNV'
        if self.run_clincnv.get():
            cnv_callers += ' + ClinCNV'
        cnv_callers += f' (100ref, {gcnv_mode_label[gcnv_mode]})'

        self.log_text.delete('1.0', 'end')
        self._log("=" * 60, 'info')
        self._log(f"  Singleton Pipeline v2 - {self.sample_id.get()}", 'info')
        self._log(f"  入力: {self.input_type.get().upper()} | BED: Target_CoveredRegion_hg38", 'info')
        self._log(f"  CNV: {cnv_callers}", 'info')
        self._log("=" * 60, 'info')
        self._log(f"  出力: {outdir}")
        self._log(f"  HPO:  {self.hpo_terms.get() or 'なし'}")
        self._log("")

        self.start_time = time.time()
        self._update_timer()

        def run_thread():
            try:
                self.process = subprocess.Popen(
                    cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                    text=True, bufsize=1, cwd=PIPELINE_DIR
                )
                for line in iter(self.process.stdout.readline, ''):
                    line = line.rstrip()
                    self.root.after(0, self._log, line)
                    # Track step progress
                    if 'Submitted process' in line:
                        step = line.split('>')[-1].strip() if '>' in line else line
                        self.root.after(0, lambda s=step: self.summary_cards['step_card'].config(text=s[:40]))
                self.process.wait()
                self.root.after(0, self._on_complete, self.process.returncode == 0)
            except Exception as e:
                self.root.after(0, self._log, f"ERROR: {e}", 'error')
                self.root.after(0, self._on_complete, False)

        threading.Thread(target=run_thread, daemon=True).start()

    def _generate_clinical_sheet(self):
        """既存の Result ディレクトリから Clinical_sheet(exon±10, DV+GATK統合, ToMMo補完)
        だけを生成する。パイプライン全体を再実行せずに Excel を作り直せる。"""
        chosen = filedialog.askdirectory(
            title="サンプル or Result ディレクトリを選択 (annotation/vep を含む階層)")
        if not chosen:
            return

        # annotation/vep 配下の joint_{dv,gatk}_vep.vcf.gz を探索
        dv_vcf = gatk_vcf = None
        for base, _dirs, files in os.walk(chosen):
            if os.path.basename(base) == 'vep' and 'annotation' in base:
                for f in files:
                    if f.endswith('_dv_vep.vcf.gz'):
                        dv_vcf = os.path.join(base, f)
                    elif f.endswith('_gatk_vep.vcf.gz'):
                        gatk_vcf = os.path.join(base, f)
        if not dv_vcf:
            # フォールバック: 名前を問わず *vep.vcf.gz を1つ拾う
            for base, _dirs, files in os.walk(chosen):
                for f in files:
                    if f.endswith('vep.vcf.gz'):
                        dv_vcf = os.path.join(base, f)
                        break
                if dv_vcf:
                    break
        if not dv_vcf:
            messagebox.showerror("エラー", "VEPアノテーション済みVCF (*vep.vcf.gz) が見つかりません")
            return

        # スクリプト・ToMMo・出力先を解決
        script = os.path.abspath(os.path.join(PIPELINE_DIR, '..', '..', '..',
                                              'scripts', 'clinical_sheet.py'))
        if not os.path.exists(script):
            script = '/home/user/NGS/scripts/clinical_sheet.py'
        tommo = '/data/extradrive21/NGS/reference/JMORP/tommo-61kjpn-20250616-GRCh38-snvindel-af-all.vcf.gz'

        # 出力: 検体ルート/Result/excel を優先、無ければ選択ディレクトリ直下
        sample_root = chosen
        if os.path.basename(chosen) == 'vep':
            sample_root = os.path.dirname(os.path.dirname(os.path.dirname(chosen)))
        result_dir = sample_root
        if os.path.isdir(os.path.join(sample_root, 'Result')):
            result_dir = os.path.join(sample_root, 'Result')
        out_dir = os.path.join(result_dir, 'excel')
        os.makedirs(out_dir, exist_ok=True)
        name = os.path.basename(sample_root.rstrip('/')) or 'sample'
        out_xlsx = os.path.join(out_dir, f"{name}_Clinical_sheet.xlsx")

        cmd = [sys.executable, script, '--out', out_xlsx, '--vcf', f'DV={dv_vcf}']
        if gatk_vcf:
            cmd += ['--vcf', f'GATK={gatk_vcf}']
        if os.path.exists(tommo):
            cmd += ['--tommo-vcf', tommo]
        cmd += ['--pad', '10']

        self.notebook.select(self.tab_run)
        self._log("\n" + "=" * 60, 'step')
        self._log("  Clinical_sheet 生成 (exon±10, DV+GATK統合, ToMMo補完)", 'step')
        self._log("=" * 60, 'step')
        self._log(f"  DV  : {dv_vcf}", 'info')
        self._log(f"  GATK: {gatk_vcf or '(なし: DV単独)'}", 'info')
        self._log(f"  ToMMo: {'あり' if os.path.exists(tommo) else '(未検出→空欄)'}", 'info')
        self._log(f"  出力 : {out_xlsx}", 'info')

        self.clinical_btn.config(state='disabled')
        self.progress.start()

        def run_thread():
            try:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT, text=True)
                for line in proc.stdout:
                    self._log("  " + line.rstrip())
                rc = proc.wait()
                if rc == 0:
                    self._log("  ✔ Clinical_sheet 生成完了", 'success')
                    self.root.after(0, lambda: messagebox.showinfo(
                        "完了", f"Clinical_sheet を生成しました\n\n{out_xlsx}"))
                else:
                    self._log(f"  [NG] 失敗 (exit {rc})", 'error')
            except Exception as e:  # noqa: BLE001
                self._log(f"  エラー: {e}", 'error')
            finally:
                self.root.after(0, self.progress.stop)
                self.root.after(0, lambda: self.clinical_btn.config(state='normal'))

        threading.Thread(target=run_thread, daemon=True).start()

    def _stop_pipeline(self):
        if self.process:
            self.process.terminate()
            self._log("\nパイプラインを停止しました", 'warn')
            self._on_complete(False)

    def _on_complete(self, success):
        self.process = None
        self.run_btn.config(state='normal')
        self.stop_btn.config(state='disabled')
        self.progress.stop()

        if success:
            self._set_status("完了", COLORS['green'])
            self.summary_cards['step_card'].config(text="全完了", fg=COLORS['green'])
            self._log("\n" + "=" * 60, 'success')
            self._log("  パイプライン正常完了", 'success')
            self._log(f"  出力: {self.outdir.get()}", 'success')
            self._log("=" * 60, 'success')
            messagebox.showinfo("完了", f"解析が正常に完了しました\n\n出力: {self.outdir.get()}")
        else:
            self._set_status("停止/エラー", COLORS['red'])
            self.summary_cards['step_card'].config(text="停止/エラー", fg=COLORS['red'])


def main():
    root = tk.Tk()
    # Set icon if available
    try:
        root.iconbitmap('')
    except:
        pass
    app = SingletonGUI(root)
    root.mainloop()


if __name__ == '__main__':
    main()
