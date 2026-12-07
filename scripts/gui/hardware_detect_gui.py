#!/usr/bin/env python3
"""hardware_detect_gui.py — 「ハードウェア検出」ランチャカード (PyQt5)。

ホストの CPU/メモリ/GPU を検出し、nextflow/conf/hardware.config を生成する GUI。
コアロジックは scripts/setup/detect_hardware.py を再利用する（CLIと同一）。
ランチャからは script カードとして subprocess 起動される。
"""
import os, sys

# scripts/setup を import パスに追加 (このファイルは scripts/gui/ にある)
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(_HERE, '..', 'setup')))
import detect_hardware as dh  # noqa: E402

from PyQt5.QtWidgets import (  # noqa: E402
    QApplication, QDialog, QVBoxLayout, QHBoxLayout, QLabel, QSpinBox,
    QCheckBox, QPushButton, QGroupBox, QPlainTextEdit, QMessageBox, QFileDialog)
from PyQt5.QtCore import Qt  # noqa: E402


class HardwareDetectDialog(QDialog):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("ハードウェア検出 → conf/hardware.config 生成")
        self.resize(640, 560)
        self.out_path = dh._default_out()
        self.info = dh.detect()
        self._build()
        self._render_preview()

    def _build(self):
        lay = QVBoxLayout(self)

        # 検出結果
        det = QGroupBox("検出結果")
        dl = QVBoxLayout(det)
        i = self.info
        dl.addWidget(QLabel(f"CPU: {i['total_cpus']} cores    RAM: {i['total_mem_gb']} GB"))
        if i['has_gpu']:
            dl.addWidget(QLabel(f"GPU: {', '.join(i['gpu_names'])}  (VRAM {i['vram_gb']} GB)"))
            dl.addWidget(QLabel("→ Parabricks " + ("可 (推奨: -profile gpu)" if i['use_gpu_gatk_recommended']
                                                   else "不可: VRAM<16GB → CPUフォールバック")))
        else:
            dl.addWidget(QLabel("GPU: 未検出 → CPUフォールバック (GATK HaplotypeCaller)"))
        lay.addWidget(det)

        # 設定 (上書き可)
        cfg = QGroupBox("Nextflow に渡す上限 (検出値を上書き可)")
        cl = QVBoxLayout(cfg)
        row1 = QHBoxLayout()
        row1.addWidget(QLabel("max_cpus:"))
        self.cpu_spin = QSpinBox(); self.cpu_spin.setRange(1, max(1, i['total_cpus']))
        self.cpu_spin.setValue(i['max_cpus']); row1.addWidget(self.cpu_spin)
        row1.addSpacing(20)
        row1.addWidget(QLabel("max_memory (GB):"))
        self.mem_spin = QSpinBox(); self.mem_spin.setRange(4, max(4, int(i['total_mem_gb'])))
        self.mem_spin.setValue(int(i['max_memory'].replace('.GB', ''))); row1.addWidget(self.mem_spin)
        row1.addStretch()
        cl.addLayout(row1)
        self.gpu_chk = QCheckBox("GPU (Parabricks) を使用 [use_gpu_gatk]")
        self.gpu_chk.setChecked(i['use_gpu_gatk_recommended'])
        self.gpu_chk.setEnabled(i['has_gpu'])
        cl.addWidget(self.gpu_chk)
        for w in (self.cpu_spin, self.mem_spin, self.gpu_chk):
            (w.valueChanged if hasattr(w, 'valueChanged') else w.stateChanged).connect(self._render_preview)
        lay.addWidget(cfg)

        # プレビュー
        pv = QGroupBox("conf/hardware.config プレビュー")
        pl = QVBoxLayout(pv)
        self.preview = QPlainTextEdit(); self.preview.setReadOnly(True)
        self.preview.setStyleSheet("font-family: monospace; font-size: 11px;")
        pl.addWidget(self.preview)
        lay.addWidget(pv, 1)

        # 出力先 + ボタン
        row2 = QHBoxLayout()
        self.path_lbl = QLabel(self.out_path); self.path_lbl.setStyleSheet("color:#555;")
        row2.addWidget(self.path_lbl, 1)
        browse = QPushButton("出力先…"); browse.clicked.connect(self._browse); row2.addWidget(browse)
        lay.addLayout(row2)

        row3 = QHBoxLayout(); row3.addStretch()
        gen = QPushButton("conf/hardware.config を生成"); gen.setDefault(True)
        gen.clicked.connect(self._generate); row3.addWidget(gen)
        close = QPushButton("閉じる"); close.clicked.connect(self.close); row3.addWidget(close)
        lay.addLayout(row3)

    def _current_info(self):
        i = dict(self.info)
        i['max_cpus'] = self.cpu_spin.value()
        i['max_memory'] = f"{self.mem_spin.value()}.GB"
        i['use_gpu_gatk_recommended'] = self.gpu_chk.isChecked()
        return i

    def _render_preview(self):
        self.preview.setPlainText(dh.render_config(self._current_info()))

    def _browse(self):
        p, _ = QFileDialog.getSaveFileName(self, "出力先", self.out_path, "Config (*.config)")
        if p:
            self.out_path = p; self.path_lbl.setText(p)

    def _generate(self):
        try:
            path = dh.write_config(self._current_info(), self.out_path)
            QMessageBox.information(self, "生成完了",
                                    f"書き出しました:\n{path}\n\n"
                                    "nextflow.config が自動 include します。\n"
                                    "GPU利用時は実行時に -profile gpu を併用してください。")
        except Exception as e:  # noqa: BLE001
            QMessageBox.critical(self, "エラー", f"生成に失敗しました:\n{e}")


def main():
    app = QApplication.instance() or QApplication(sys.argv)
    try:
        app.setAttribute(Qt.AA_EnableHighDpiScaling)
    except Exception:
        pass
    dlg = HardwareDetectDialog()
    dlg.exec_()


if __name__ == '__main__':
    main()
