#!/usr/bin/env python3
"""
Singleton Pipeline v2 - GUIランチャー
TkinterベースのGUIでパイプライン設定・実行を管理
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import subprocess
import os
import sys
import threading
import json
from datetime import datetime
from pathlib import Path

PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPT_DIR = os.path.join(os.path.dirname(PIPELINE_DIR), '..', 'scripts')


class SingletonPipelineGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("Singleton Pipeline v2 - シングルトン特化解析パイプライン")
        self.root.geometry("1100x850")
        self.root.configure(bg='#f0f2f5')

        self.process = None

        # Style
        style = ttk.Style()
        style.theme_use('clam')
        style.configure('Title.TLabel', font=('Segoe UI', 16, 'bold'), background='#2c3e50', foreground='white')
        style.configure('Section.TLabelframe.Label', font=('Segoe UI', 11, 'bold'), foreground='#2c3e50')
        style.configure('Run.TButton', font=('Segoe UI', 12, 'bold'), background='#27ae60', foreground='white')
        style.configure('Stop.TButton', font=('Segoe UI', 10), background='#e74c3c')

        self._build_ui()

    def _build_ui(self):
        # ── Header ──
        header = tk.Frame(self.root, bg='#2c3e50', height=60)
        header.pack(fill='x')
        header.pack_propagate(False)
        tk.Label(header, text="  Singleton Pipeline v2", font=('Segoe UI', 18, 'bold'),
                 bg='#2c3e50', fg='white', anchor='w').pack(fill='x', padx=20, pady=12)

        # ── Main content (scrollable) ──
        canvas = tk.Canvas(self.root, bg='#f0f2f5', highlightthickness=0)
        scrollbar = ttk.Scrollbar(self.root, orient='vertical', command=canvas.yview)
        self.main_frame = tk.Frame(canvas, bg='#f0f2f5')

        self.main_frame.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.create_window((0, 0), window=self.main_frame, anchor='nw')
        canvas.configure(yscrollcommand=scrollbar.set)

        canvas.pack(side='left', fill='both', expand=True, padx=10, pady=5)
        scrollbar.pack(side='right', fill='y')

        # ── Section 1: 入力設定 ──
        sec1 = ttk.LabelFrame(self.main_frame, text=" 1. 入力設定", style='Section.TLabelframe', padding=10)
        sec1.pack(fill='x', padx=10, pady=5)

        # Input type
        tk.Label(sec1, text="入力タイプ:", font=('Segoe UI', 10)).grid(row=0, column=0, sticky='w', pady=3)
        self.input_type = tk.StringVar(value='fastq')
        for i, (val, text) in enumerate([('fastq', 'FASTQ'), ('bam', 'BAM'), ('vcf', 'VCF')]):
            ttk.Radiobutton(sec1, text=text, variable=self.input_type, value=val,
                           command=self._update_input_hints).grid(row=0, column=i+1, padx=10)

        # Sample ID
        tk.Label(sec1, text="サンプルID:", font=('Segoe UI', 10)).grid(row=1, column=0, sticky='w', pady=3)
        self.sample_id = tk.StringVar()
        ttk.Entry(sec1, textvariable=self.sample_id, width=30).grid(row=1, column=1, columnspan=2, sticky='w')

        # Sex
        tk.Label(sec1, text="性別:", font=('Segoe UI', 10)).grid(row=1, column=3, sticky='w', pady=3)
        self.sex = tk.StringVar(value='unknown')
        ttk.Combobox(sec1, textvariable=self.sex, values=['male', 'female', 'unknown'],
                     width=10, state='readonly').grid(row=1, column=4, sticky='w')

        # HPO terms
        tk.Label(sec1, text="HPO用語:", font=('Segoe UI', 10)).grid(row=2, column=0, sticky='w', pady=3)
        self.hpo_terms = tk.StringVar()
        ttk.Entry(sec1, textvariable=self.hpo_terms, width=60).grid(row=2, column=1, columnspan=4, sticky='w')
        tk.Label(sec1, text="例: HP:0001263,HP:0000609", font=('Segoe UI', 8), fg='#888').grid(
            row=3, column=1, columnspan=4, sticky='w')

        # Input files
        tk.Label(sec1, text="入力ファイル:", font=('Segoe UI', 10, 'bold')).grid(row=4, column=0, sticky='w', pady=(10,3))

        # FASTQ R1
        tk.Label(sec1, text="FASTQ R1 / BAM / DV VCF:", font=('Segoe UI', 10)).grid(row=5, column=0, sticky='w')
        self.input_file1 = tk.StringVar()
        ttk.Entry(sec1, textvariable=self.input_file1, width=60).grid(row=5, column=1, columnspan=3, sticky='w')
        ttk.Button(sec1, text="...", width=3,
                   command=lambda: self._browse_file(self.input_file1)).grid(row=5, column=4)

        # FASTQ R2 / BAI / GATK VCF
        tk.Label(sec1, text="FASTQ R2 / BAI / GATK VCF:", font=('Segoe UI', 10)).grid(row=6, column=0, sticky='w')
        self.input_file2 = tk.StringVar()
        ttk.Entry(sec1, textvariable=self.input_file2, width=60).grid(row=6, column=1, columnspan=3, sticky='w')
        ttk.Button(sec1, text="...", width=3,
                   command=lambda: self._browse_file(self.input_file2)).grid(row=6, column=4)

        # BAM (for VCF mode)
        self.bam_label = tk.Label(sec1, text="BAM (VCFモード):", font=('Segoe UI', 10))
        self.bam_label.grid(row=7, column=0, sticky='w')
        self.bam_file = tk.StringVar()
        self.bam_entry = ttk.Entry(sec1, textvariable=self.bam_file, width=60)
        self.bam_entry.grid(row=7, column=1, columnspan=3, sticky='w')
        self.bam_browse = ttk.Button(sec1, text="...", width=3,
                                      command=lambda: self._browse_file(self.bam_file))
        self.bam_browse.grid(row=7, column=4)

        # Output dir
        tk.Label(sec1, text="出力ディレクトリ:", font=('Segoe UI', 10)).grid(row=8, column=0, sticky='w', pady=(10,3))
        self.outdir = tk.StringVar(value='/data/extradrive2/results/')
        ttk.Entry(sec1, textvariable=self.outdir, width=60).grid(row=8, column=1, columnspan=3, sticky='w')
        ttk.Button(sec1, text="...", width=3,
                   command=lambda: self._browse_dir(self.outdir)).grid(row=8, column=4)

        # ── Section 2: 解析設定 ──
        sec2 = ttk.LabelFrame(self.main_frame, text=" 2. 解析内容", style='Section.TLabelframe', padding=10)
        sec2.pack(fill='x', padx=10, pady=5)

        analyses = [
            ('SNV: DeepVariant + GATK HaplotypeCaller → 統合リスト', True, True),
            ('CNV: GATK gCNV + ClinCNV (100ref) → Ensemble + ClassifyCNV', True, True),
            ('Exomiser: 表現型優先度スコアリング', True, True),
            ('SV: Manta + Delly + Smoove → SURVIVOR', True, False),
            ('ExpansionHunter: STRリピート伸長検出', True, True),
            ('Mosaic: Mutect2 tumor-only モザイク検出', True, True),
            ('mtDNA: ミトコンドリアDNA解析 + Haplogrep3', True, True),
            ('AnnotSV: CNV/SVアノテーション', True, False),
            ('ClassifyCNV: CNV ACMG分類', True, False),
        ]
        self.analysis_vars = {}
        for i, (text, default, required) in enumerate(analyses):
            var = tk.BooleanVar(value=default)
            state = 'disabled' if required else 'normal'
            cb = ttk.Checkbutton(sec2, text=text, variable=var, state=state)
            cb.grid(row=i//2, column=i%2, sticky='w', padx=10, pady=2)
            self.analysis_vars[text.split(':')[0].strip()] = var

        # ── Section 2b: CNV解析設定 ──
        sec2b = ttk.LabelFrame(self.main_frame, text=" 2b. GATK gCNV モード設定", style='Section.TLabelframe', padding=10)
        sec2b.pack(fill='x', padx=10, pady=5)

        # gCNV モード選択
        mode_frame = tk.Frame(sec2b)
        mode_frame.pack(fill='x')

        tk.Label(mode_frame, text="モード:", font=('Segoe UI', 10, 'bold')).grid(row=0, column=0, sticky='w')
        self.gcnv_mode = tk.StringVar(value='auto')
        modes = [
            ('auto',   '自動判別 (モデルあり→CASE / なし→COHORT)'),
            ('case',   'CASE (推奨: 保存済みモデルで高速 ~5分)'),
            ('cohort', 'COHORT (モデル新規構築 ~3時間)'),
        ]
        for i, (val, text) in enumerate(modes):
            ttk.Radiobutton(mode_frame, text=text, variable=self.gcnv_mode, value=val,
                           command=self._check_gcnv_model).grid(row=i+1, column=0, columnspan=5, sticky='w', padx=20)

        # ClinCNV ON/OFF
        self.run_clincnv = tk.BooleanVar(value=True)
        ttk.Checkbutton(mode_frame, text="ClinCNV も実行 (100ref)", variable=self.run_clincnv).grid(
            row=4, column=0, columnspan=2, sticky='w', padx=20, pady=(5,0))

        # 保存済みモデルパス
        GCNV_MODEL_BASE = '/data/extradrive3/reference/20260318_ReadCount/gcnv_model'
        path_frame = tk.Frame(sec2b)
        path_frame.pack(fill='x', pady=(8,0))

        tk.Label(path_frame, text="保存済みモデル:", font=('Segoe UI', 10, 'bold')).grid(row=0, column=0, sticky='w', columnspan=4)

        self.cnv_model_paths = {}
        model_fields = [
            ('gcnv_model',   'gcnv-model',   os.path.join(GCNV_MODEL_BASE, 'gcnv-model')),
            ('ploidy_model',  'ploidy-model',  os.path.join(GCNV_MODEL_BASE, 'ploidy-model')),
            ('ploidy_calls',  'ploidy-calls',  os.path.join(GCNV_MODEL_BASE, 'ploidy-calls')),
        ]
        for i, (key, label, default_path) in enumerate(model_fields):
            tk.Label(path_frame, text=f"  {label}:", font=('Consolas', 9), width=14, anchor='w').grid(
                row=i+1, column=0, sticky='w')
            var = tk.StringVar(value=default_path)
            self.cnv_model_paths[key] = var
            ttk.Entry(path_frame, textvariable=var, width=55).grid(row=i+1, column=1, padx=3)
            ttk.Button(path_frame, text="...", width=3,
                      command=lambda v=var: self._browse_dir(v)).grid(row=i+1, column=2)

        # QSフィルタ閾値
        qs_frame = tk.Frame(sec2b)
        qs_frame.pack(fill='x', pady=(8,0))

        tk.Label(qs_frame, text="QSフィルタ:", font=('Segoe UI', 9, 'bold')).grid(row=0, column=0, sticky='w')
        self.cnv_filter_vars = {}
        cnv_filters = [
            ('DEL >=', 'qs_del', '100'),
            ('DUP >=', 'qs_dup', '50'),
            ('Min exons', 'min_exons', '3'),
            ('scoreG', 'scoreG', '40'),
            ('lengthG', 'lengthG', '3'),
        ]
        for i, (label, key, default) in enumerate(cnv_filters):
            tk.Label(qs_frame, text=label, font=('Segoe UI', 8), fg='#666').grid(row=0, column=i*2+1, sticky='e', padx=3)
            var = tk.StringVar(value=default)
            self.cnv_filter_vars[key] = var
            ttk.Entry(qs_frame, textvariable=var, width=5).grid(row=0, column=i*2+2, padx=2)

        # モデルステータス表示
        self.cnv_status_label = tk.Label(sec2b, text="", font=('Consolas', 9), fg='#888', justify='left')
        self.cnv_status_label.pack(anchor='w', pady=(8,0))
        self._check_gcnv_model()

        # ── Section 3: フィルタ設定 ──
        sec3 = ttk.LabelFrame(self.main_frame, text=" 3. SNVフィルタ設定", style='Section.TLabelframe', padding=10)
        sec3.pack(fill='x', padx=10, pady=5)

        filters = [
            ('DP (最小depth)', 'min_dp', '15'),
            ('GQ (最小GQ)', 'gq_strict', '30'),
            ('gnomAD AF (最大)', 'af_gnomad', '0.005'),
            ('REVEL (最小)', 'revel', '0.4'),
            ('CADD (最小)', 'cadd', '20'),
        ]
        self.filter_vars = {}
        for i, (label, key, default) in enumerate(filters):
            tk.Label(sec3, text=label, font=('Segoe UI', 9)).grid(row=0, column=i*2, sticky='e', padx=5)
            var = tk.StringVar(value=default)
            ttk.Entry(sec3, textvariable=var, width=8).grid(row=0, column=i*2+1, padx=2)
            self.filter_vars[key] = var

        # ── Section 4: BED & Reference Panel Info ──
        sec4 = ttk.LabelFrame(self.main_frame, text=" 4. リファレンス (固定)", style='Section.TLabelframe', padding=10)
        sec4.pack(fill='x', padx=10, pady=5)

        info_text = (
            "BED: Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed (294,637 regions)\n"
            "CNV Reference Panel: 100 samples (gCNV HDF5 + ClinCNV multicov BED)\n"
            "Genome: GRCh38 (Broad assembly38)\n"
            "VEP: COMPREHENSIVE mode (dbNSFP5, SpliceAI, ClinVar, HGMD, CADD)"
        )
        tk.Label(sec4, text=info_text, font=('Segoe UI', 9), fg='#555', justify='left').pack(anchor='w')

        # ── Run buttons ──
        btn_frame = tk.Frame(self.main_frame, bg='#f0f2f5')
        btn_frame.pack(fill='x', padx=10, pady=10)

        self.run_btn = tk.Button(btn_frame, text="  解析開始  ", font=('Segoe UI', 14, 'bold'),
                                  bg='#27ae60', fg='white', relief='flat', padx=30, pady=8,
                                  command=self._run_pipeline)
        self.run_btn.pack(side='left', padx=5)

        self.stop_btn = tk.Button(btn_frame, text=" 停止 ", font=('Segoe UI', 11),
                                   bg='#e74c3c', fg='white', relief='flat', padx=15, pady=6,
                                   command=self._stop_pipeline, state='disabled')
        self.stop_btn.pack(side='left', padx=5)

        self.status_label = tk.Label(btn_frame, text="待機中", font=('Segoe UI', 11),
                                      bg='#f0f2f5', fg='#888')
        self.status_label.pack(side='left', padx=20)

        # ── Log output ──
        log_frame = ttk.LabelFrame(self.main_frame, text=" ログ出力", style='Section.TLabelframe', padding=5)
        log_frame.pack(fill='both', expand=True, padx=10, pady=5)

        self.log_text = scrolledtext.ScrolledText(log_frame, height=12, font=('Consolas', 9),
                                                    bg='#1a252f', fg='#ecf0f1', insertbackground='white')
        self.log_text.pack(fill='both', expand=True)

        self._update_input_hints()

    def _browse_file(self, var):
        path = filedialog.askopenfilename()
        if path:
            var.set(path)

    def _browse_dir(self, var):
        path = filedialog.askdirectory()
        if path:
            var.set(path)

    def _check_gcnv_model(self):
        """保存済みモデルの存在を確認してステータスを更新"""
        checks = []
        all_ok = True

        gcnv_model = self.cnv_model_paths['gcnv_model'].get()
        ploidy_model = self.cnv_model_paths['ploidy_model'].get()
        ploidy_calls = self.cnv_model_paths['ploidy_calls'].get()

        config_path = os.path.join(gcnv_model, 'denoising_config.json')
        if os.path.isfile(config_path):
            checks.append('\u2713 gcnv-model/denoising_config.json')
        else:
            checks.append('\u2717 gcnv-model/denoising_config.json  NOT FOUND')
            all_ok = False

        if os.path.isdir(ploidy_model):
            n = len([f for f in os.listdir(ploidy_model) if not f.startswith('.')])
            checks.append(f'\u2713 ploidy-model/ ({n} files)')
        else:
            checks.append('\u2717 ploidy-model/  NOT FOUND')
            all_ok = False

        if os.path.isdir(ploidy_calls):
            n = len([d for d in os.listdir(ploidy_calls) if d.startswith('SAMPLE_')])
            checks.append(f'\u2713 ploidy-calls/ ({n} samples)')
        else:
            checks.append('\u2717 ploidy-calls/  NOT FOUND')
            all_ok = False

        mode = self.gcnv_mode.get()
        if mode == 'auto':
            verdict = '\u2192 CASEモード使用可能 (高速)' if all_ok else '\u2192 COHORTモードで実行'
        elif mode == 'case':
            verdict = '\u2192 CASEモード: OK' if all_ok else '\u2717 モデル不完全 - COHORTを選択'
        else:
            verdict = '\u2192 COHORTモード (モデル新規構築)'

        color = '#27ae60' if all_ok else '#e67e22'
        self.cnv_status_label.config(text='  '.join(checks) + '\n' + verdict, fg=color)

    def _update_input_hints(self):
        itype = self.input_type.get()
        show_bam = (itype == 'vcf')
        if show_bam:
            self.bam_label.grid()
            self.bam_entry.grid()
            self.bam_browse.grid()
        else:
            self.bam_label.grid_remove()
            self.bam_entry.grid_remove()
            self.bam_browse.grid_remove()

    def _log(self, msg):
        self.log_text.insert('end', msg + '\n')
        self.log_text.see('end')

    def _validate(self):
        if not self.sample_id.get().strip():
            messagebox.showerror("エラー", "サンプルIDを入力してください")
            return False
        if not self.input_file1.get().strip():
            messagebox.showerror("エラー", "入力ファイルを指定してください")
            return False
        if not self.outdir.get().strip():
            messagebox.showerror("エラー", "出力ディレクトリを指定してください")
            return False
        return True

    def _generate_samplesheet(self):
        sid = self.sample_id.get().strip()
        sex = self.sex.get()
        hpo = self.hpo_terms.get().strip()
        itype = self.input_type.get()
        outdir = self.outdir.get().strip()

        timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
        ss_path = os.path.join(outdir, f'samplesheet_{timestamp}.csv')
        os.makedirs(outdir, exist_ok=True)

        if itype == 'fastq':
            header = 'sample,fastq_1,fastq_2,sex,hpo_terms'
            row = f'{sid},{self.input_file1.get()},{self.input_file2.get()},{sex},{hpo}'
        elif itype == 'bam':
            header = 'sample,bam,bai,sex,hpo_terms'
            row = f'{sid},{self.input_file1.get()},{self.input_file2.get()},{sex},{hpo}'
        elif itype == 'vcf':
            header = 'sample,dv_vcf,gatk_vcf,bam,bai,sex,hpo_terms'
            bam = self.bam_file.get() or 'NA'
            bai = bam.replace('.bam', '.bai') if bam != 'NA' else 'NA'
            row = f'{sid},{self.input_file1.get()},{self.input_file2.get()},{bam},{bai},{sex},{hpo}'

        with open(ss_path, 'w') as f:
            f.write(header + '\n')
            f.write(row + '\n')

        return ss_path

    def _run_pipeline(self):
        if not self._validate():
            return

        self.run_btn.config(state='disabled')
        self.stop_btn.config(state='normal')
        self.status_label.config(text="実行中...", fg='#e67e22')

        ss_path = self._generate_samplesheet()
        outdir = self.outdir.get().strip()
        itype = self.input_type.get()
        hpo = self.hpo_terms.get().strip()

        cmd = [
            'nextflow', 'run', os.path.join(PIPELINE_DIR, 'main.nf'),
            '-profile', 'standard',
            '--input', ss_path,
            '--input_type', itype,
            '--outdir', outdir,
            '--hpo_terms', hpo or 'HP:0000001',
            '--min_dp', self.filter_vars['min_dp'].get(),
            '--gq_strict', self.filter_vars['gq_strict'].get(),
            '--af_gnomad_max', self.filter_vars['af_gnomad'].get(),
            '--revel_threshold', self.filter_vars['revel'].get(),
            '--cadd_threshold', self.filter_vars['cadd'].get(),
            '-resume',
            '-with-report', os.path.join(outdir, 'pipeline_info', 'report.html'),
            '-with-timeline', os.path.join(outdir, 'pipeline_info', 'timeline.html'),
        ]

        if not self.analysis_vars.get('SV', tk.BooleanVar(value=True)).get():
            cmd.extend(['--run_sv_analysis', 'false'])
        if not self.run_clincnv.get():
            cmd.extend(['--run_clincnv', 'false'])

        # ── gCNV モード設定 ──
        gcnv_mode = self.gcnv_mode.get()
        gcnv_model_path = self.cnv_model_paths['gcnv_model'].get()
        ploidy_calls_path = self.cnv_model_paths['ploidy_calls'].get()

        if gcnv_mode == 'case':
            cmd.extend(['--gcnv_saved_model_dir', gcnv_model_path])
            cmd.extend(['--gcnv_saved_ploidy_dir', ploidy_calls_path])
        elif gcnv_mode == 'cohort':
            cmd.extend(['--gcnv_saved_model_dir', ''])
            cmd.extend(['--gcnv_saved_ploidy_dir', ''])
        else:  # auto
            config_json = os.path.join(gcnv_model_path, 'denoising_config.json')
            if os.path.isfile(config_json) and os.path.isdir(ploidy_calls_path):
                cmd.extend(['--gcnv_saved_model_dir', gcnv_model_path])
                cmd.extend(['--gcnv_saved_ploidy_dir', ploidy_calls_path])

        # CNV QSフィルタ
        cmd.extend(['--gcnv_qs_del', self.cnv_filter_vars['qs_del'].get()])
        cmd.extend(['--gcnv_qs_dup', self.cnv_filter_vars['qs_dup'].get()])
        cmd.extend(['--gcnv_min_exons', self.cnv_filter_vars['min_exons'].get()])
        cmd.extend(['--clincnv_scoreG', self.cnv_filter_vars['scoreG'].get()])
        cmd.extend(['--clincnv_lengthG', self.cnv_filter_vars['lengthG'].get()])

        # Auto-downsample (default: enabled)
        cmd.extend(['--enable_auto_downsample', 'true'])
        cmd.extend(['--gcnv_pon_target_depth', '43'])
        cmd.extend(['--gcnv_pon_upper_depth', '55'])

        # ── ログ出力 ──
        mode_label = {'auto': '自動判別', 'case': 'CASE (高速)', 'cohort': 'COHORT (構築)'}
        cnv_info = f"gCNV({mode_label[gcnv_mode]})"
        if self.run_clincnv.get():
            cnv_info += " + ClinCNV"

        self._log(f"=== Singleton Pipeline v2 開始 ===")
        self._log(f"サンプル: {self.sample_id.get()}")
        self._log(f"入力: {itype} | CNV: {cnv_info}")
        self._log(f"出力: {outdir}")
        self._log("")

        def run_in_thread():
            try:
                self.process = subprocess.Popen(
                    cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                    text=True, bufsize=1, cwd=PIPELINE_DIR
                )
                for line in iter(self.process.stdout.readline, ''):
                    self.root.after(0, self._log, line.rstrip())
                self.process.wait()

                if self.process.returncode == 0:
                    self.root.after(0, self._on_complete, True)
                else:
                    self.root.after(0, self._on_complete, False)
            except Exception as e:
                self.root.after(0, self._log, f"ERROR: {e}")
                self.root.after(0, self._on_complete, False)

        thread = threading.Thread(target=run_in_thread, daemon=True)
        thread.start()

    def _stop_pipeline(self):
        if self.process:
            self.process.terminate()
            self._log("パイプラインを停止しました")
            self._on_complete(False)

    def _on_complete(self, success):
        self.run_btn.config(state='normal')
        self.stop_btn.config(state='disabled')
        if success:
            self.status_label.config(text="完了", fg='#27ae60')
            self._log("\n=== パイプライン完了 ===")
            messagebox.showinfo("完了", f"解析が完了しました\n出力: {self.outdir.get()}")
        else:
            self.status_label.config(text="エラー/停止", fg='#e74c3c')
            self._log("\n=== パイプライン停止/エラー ===")


def main():
    root = tk.Tk()
    app = SingletonPipelineGUI(root)
    root.mainloop()


if __name__ == '__main__':
    main()
