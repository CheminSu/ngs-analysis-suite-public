#!/usr/bin/env python3
"""
reanalysis_gui.py — 未診断例の再解析 GUI (PyQt5)
================================================

「一度陰性でも定期的に再解析する」希少疾患の未診断ループを操作化する。
既存 results_dir の called VCF を、**最新DB(ClinVar/HGMD/OMIM/gene-disease)と
現行ツール**で下流のみ再実行(nextflow vcfモード)。QC/アライメント/変異コールは
スキップするため安価。参考: RankVar (WGLab) 等の再解釈手法と同じ思想。

流れ:
  ① 既存 results_dir を選択 → DV/GATK VCF・BAM・HPO/sex を自動検出
  ② 出力先(既定: <results_dir>/reanalysis_<日付>)
  ③ 「再解析実行」→ vcfモードで nextflow を起動、ログをストリーム表示
"""
import sys
import os
import glob
import csv
import datetime

from PyQt5.QtWidgets import (
    QApplication, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QLineEdit, QPushButton, QPlainTextEdit, QFileDialog,
    QMessageBox, QGroupBox, QSizePolicy
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QFontDatabase

PIPELINE_DIR = os.environ.get('NGS_PIPELINE_DIR',
                              '/home/user/NGS/nextflow/workflows/singleton_v2')

C = {
    'bg': '#f5f6fa', 'card': '#ffffff', 'edge': '#d0d4dc', 'text': '#2c3e50',
    'dim': '#7f8c9a', 'accent': '#2471a3', 'accent_hi': '#2e86c1',
    'green': '#1e8449', 'green_hi': '#27ae60', 'input': '#ffffff',
    'log_bg': '#1e1e2e', 'log_fg': '#e0e0e0',
}


def pick_jp_font():
    fams = set(QFontDatabase().families())
    for c in ['Noto Sans CJK JP', 'Noto Sans JP', 'BIZ UDPGothic', 'IPAexGothic',
              'IPAGothic', 'VL PGothic', 'TakaoPGothic']:
        if c in fams:
            return c
    return 'Sans Serif'


def _first(patterns):
    for p in patterns:
        hits = sorted(glob.glob(p))
        if hits:
            return hits[0]
    return ''


def detect_inputs(results_dir):
    """results_dir から vcfモード再解析の入力を自動検出する。"""
    r = results_dir.rstrip('/')
    dv = _first([f'{r}/variant_calling/glnexus/*joint*.vcf.gz',
                 f'{r}/filtering/quality/joint_dv_quality_filtered.vcf.gz'])
    gatk = _first([f'{r}/variant_calling/gatk/joint_gatk*joint*.vcf.gz',
                   f'{r}/filtering/quality/joint_gatk_quality_filtered.vcf.gz'])
    bam = _first([f'{r}/alignment/*_fixed.bam', f'{r}/alignment/*.recal.bam',
                  f'{r}/alignment/*.bam'])
    bai = ''
    if bam:
        for cand in (bam + '.bai', bam.replace('.bam', '.bai')):
            if os.path.exists(cand):
                bai = cand
                break
    sample, sex, hpo = '', 'unknown', ''
    ss = sorted(glob.glob(f'{r}/config/samplesheet*.csv'))
    if ss:
        try:
            with open(ss[-1]) as fh:
                rows = list(csv.DictReader(fh))
            if rows:
                row = rows[0]
                sample = row.get('sample', '') or sample
                sex = row.get('sex', '') or sex
                hpo = row.get('hpo_terms', '') or hpo
        except Exception:  # noqa: BLE001
            pass
    if not sample:
        sample = os.path.basename(r)
    return {'sample': sample, 'dv': dv, 'gatk': gatk, 'bam': bam, 'bai': bai,
            'sex': sex, 'hpo': hpo}


class RunThread(QThread):
    log = pyqtSignal(str)
    done = pyqtSignal(int)

    def __init__(self, cmd, cwd=None):
        super().__init__()
        self.cmd = cmd
        self.cwd = cwd

    def run(self):
        self.log.emit('$ ' + ' '.join(self.cmd) + '\n')
        try:
            p = subprocess.Popen(self.cmd, cwd=self.cwd, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True, bufsize=1)
        except FileNotFoundError as e:
            self.log.emit(f'起動失敗: {e}\n')
            self.done.emit(127)
            return
        for line in p.stdout:
            self.log.emit(line.rstrip('\n'))
        self.done.emit(p.wait())


class ReanalysisGUI(QWidget):
    def __init__(self):
        super().__init__()
        self._thread = None
        self._build()

    def _build(self):
        self.setWindowTitle('NGS Reanalysis — 未診断例の再解析')
        self.resize(1040, 820)
        self.setMinimumSize(880, 640)
        self.setStyleSheet(self._style())

        root = QVBoxLayout(self)
        root.setContentsMargins(22, 18, 22, 18)
        root.setSpacing(12)

        title = QLabel('再解析 (Reanalysis)')
        title.setObjectName('title')
        root.addWidget(title)
        sub = QLabel('既存 results_dir の VCF を最新DB(ClinVar/HGMD/OMIM/gene-disease)と'
                     '現行ツールで再アノテ・再優先順位付け。QC/アライメント/変異コールは省略。')
        sub.setObjectName('subtitle')
        sub.setWordWrap(True)
        root.addWidget(sub)

        # 入力
        gin = QGroupBox('① 既存の解析結果 (results_dir)')
        gl = QGridLayout(gin)
        self.results_edit = QLineEdit()
        self.results_edit.setPlaceholderText('例: /path/to/results/SAMPLE01')
        gl.addWidget(QLabel('results_dir'), 0, 0)
        gl.addWidget(self.results_edit, 0, 1)
        b = QPushButton('選択…')
        b.clicked.connect(self._browse_results)
        gl.addWidget(b, 0, 2)
        gl.setColumnStretch(1, 1)
        root.addWidget(gin)

        # 自動検出結果
        gdet = QGroupBox('② 自動検出された入力')
        dl = QGridLayout(gdet)
        self.det = {}
        for i, (k, lab) in enumerate([('sample', 'Sample ID'), ('dv', 'DV VCF'),
                                      ('gatk', 'GATK VCF'), ('bam', 'BAM'),
                                      ('sex', 'Sex'), ('hpo', 'HPO terms')]):
            dl.addWidget(QLabel(lab), i, 0)
            e = QLineEdit()
            e.setReadOnly(k not in ('hpo', 'sample'))
            self.det[k] = e
            dl.addWidget(e, i, 1)
        dl.setColumnStretch(1, 1)
        root.addWidget(gdet)

        # 出力
        gout = QGroupBox('③ 出力先')
        ol = QGridLayout(gout)
        self.out_edit = QLineEdit()
        ol.addWidget(QLabel('outdir'), 0, 0)
        ol.addWidget(self.out_edit, 0, 1)
        bo = QPushButton('選択…')
        bo.clicked.connect(self._browse_out)
        ol.addWidget(bo, 0, 2)
        ol.setColumnStretch(1, 1)
        root.addWidget(gout)

        # ボタン
        row = QHBoxLayout()
        self.btn_run = QPushButton('▶ 再解析実行')
        self.btn_run.setObjectName('run')
        self.btn_run.clicked.connect(self._run)
        row.addWidget(self.btn_run)
        row.addStretch()
        root.addLayout(row)

        # ログ
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setObjectName('log')
        self.log.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        root.addWidget(self.log, 1)

    def _style(self):
        return f"""
        QWidget {{ background: {C['bg']}; color: {C['text']}; font-size: 15px; }}
        QLabel#title {{ font-size: 26px; font-weight: 600; color: {C['accent']}; }}
        QLabel#subtitle {{ font-size: 14px; color: {C['dim']}; }}
        QGroupBox {{ background: {C['card']}; border: 1px solid {C['edge']};
                     border-radius: 8px; margin-top: 14px; padding: 12px;
                     font-weight: 600; }}
        QGroupBox::title {{ subcontrol-origin: margin; left: 12px; padding: 0 6px; }}
        QLineEdit {{ background: {C['input']}; border: 1px solid {C['edge']};
                     border-radius: 6px; padding: 8px; font-size: 15px; }}
        QLineEdit:read-only {{ background: #eef1f6; color: {C['dim']}; }}
        QPushButton {{ font-size: 15px; padding: 8px 16px; border: none;
                       border-radius: 6px; background: {C['accent']}; color: white; }}
        QPushButton:hover {{ background: {C['accent_hi']}; }}
        QPushButton#run {{ background: {C['green']}; font-size: 17px; font-weight: 600;
                           padding: 12px 26px; }}
        QPushButton#run:hover {{ background: {C['green_hi']}; }}
        QPushButton:disabled {{ background: #b0b8c4; }}
        QPlainTextEdit#log {{ background: {C['log_bg']}; color: {C['log_fg']};
                     border-radius: 8px; padding: 8px; font-size: 13px;
                     font-family: 'Noto Sans Mono CJK JP','Noto Sans CJK JP',monospace; }}
        """

    # ── actions ──────────────────────────────────────────────────────────
    def _browse_results(self):
        d = QFileDialog.getExistingDirectory(self, 'results_dir を選択',
                                             self.results_edit.text() or '/data')
        if d:
            self.results_edit.setText(d)
            self._autodetect(d)

    def _browse_out(self):
        d = QFileDialog.getExistingDirectory(self, '出力先', self.out_edit.text() or '/data')
        if d:
            self.out_edit.setText(d)

    def _autodetect(self, results_dir):
        info = detect_inputs(results_dir)
        for k in ('sample', 'dv', 'gatk', 'bam', 'sex', 'hpo'):
            self.det[k].setText(info.get(k, ''))
        # 出力先の既定
        stamp = datetime.datetime.now().strftime('%Y%m%d')
        self.out_edit.setText(os.path.join(results_dir.rstrip('/'), f'reanalysis_{stamp}'))
        missing = [k for k in ('dv', 'gatk', 'bam') if not info.get(k)]
        self.log.appendPlainText(f'自動検出: sample={info["sample"]} '
                                 f'DV={"OK" if info["dv"] else "✗"} '
                                 f'GATK={"OK" if info["gatk"] else "✗"} '
                                 f'BAM={"OK" if info["bam"] else "✗"} '
                                 f'HPO={info["hpo"] or "(なし)"}')
        if missing:
            self.log.appendPlainText(f'⚠ 見つからない入力: {missing} — 手動で確認してください')

    def _run(self):
        if self._thread and self._thread.isRunning():
            return
        dv = self.det['dv'].text().strip()
        gatk = self.det['gatk'].text().strip()
        bam = self.det['bam'].text().strip()
        out = self.out_edit.text().strip()
        sample = self.det['sample'].text().strip() or 'REANALYSIS'
        sex = self.det['sex'].text().strip() or 'unknown'
        hpo = self.det['hpo'].text().strip()
        if not (dv or gatk):
            QMessageBox.warning(self, '入力不足', 'DV / GATK VCF が検出できていません。results_dir を確認してください。')
            return
        if not out:
            QMessageBox.warning(self, '出力先', '出力先を指定してください。')
            return
        os.makedirs(out, exist_ok=True)
        # vcfモードのサンプルシート生成
        bai = (bam + '.bai') if bam else 'NA'
        cfg_dir = os.path.join(out, 'config')
        os.makedirs(cfg_dir, exist_ok=True)
        ss = os.path.join(cfg_dir, 'reanalysis_samplesheet.csv')
        with open(ss, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['sample', 'dv_vcf', 'gatk_vcf', 'bam', 'bai', 'sex', 'hpo_terms'])
            w.writerow([sample, dv or 'NA', gatk or 'NA', bam or 'NA', bai, sex, hpo])

        cmd = ['nextflow', 'run', os.path.join(PIPELINE_DIR, 'main.nf'),
               '-profile', 'standard',
               '--input', ss, '--input_type', 'vcf', '--outdir', out,
               '--hpo_terms', hpo or 'HP:0000001']
        if not gatk or gatk == 'NA':
            cmd += ['--run_gatk', 'false']
        if not dv or dv == 'NA':
            cmd += ['--run_deepvariant', 'false']

        self.btn_run.setEnabled(False)
        self.log.appendPlainText('\n=== 再解析開始 (vcfモード, 最新DBで再アノテ) ===')
        self._thread = RunThread(cmd, cwd=PIPELINE_DIR)
        self._thread.log.connect(lambda s: self._append(s))
        self._thread.done.connect(self._finished)
        self._thread.start()

    def _append(self, s):
        self.log.appendPlainText(s)
        sb = self.log.verticalScrollBar()
        sb.setValue(sb.maximum())

    def _finished(self, rc):
        self.btn_run.setEnabled(True)
        if rc == 0:
            self.log.appendPlainText('\n✔ 再解析完了。integrated_report/ の clinical_master / '
                                     'Clinical_sheet / Disease_Hypotheses を確認してください。')
            QMessageBox.information(self, '完了', '再解析が完了しました。')
        else:
            self.log.appendPlainText(f'\n✘ 再解析が異常終了しました (exit {rc})。ログを確認してください。')


def main():
    app = QApplication.instance() or QApplication(sys.argv)
    f = QFont(pick_jp_font())
    f.setPointSize(11)
    app.setFont(f)
    w = ReanalysisGUI()
    w.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
