#!/usr/bin/env python3
"""
PED File Creator GUI
====================
トリオ解析用PEDファイルを簡単に作成するGUIツール

機能:
- トリオ（Proband + 両親）の情報入力
- VCFファイルからサンプル名を自動取得
- プレビュー表示
- PEDファイルの保存

使用方法:
    python ped_creator_gui.py

作成日: 2025-01-07
"""

import sys
import os
import subprocess
from pathlib import Path

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QComboBox, QMessageBox, QGridLayout, QFrame,
    QStatusBar, QRadioButton, QButtonGroup, QSplitter, QScrollArea,
    QTableWidget, QTableWidgetItem, QHeaderView, QSpinBox, QCheckBox
)
from PyQt5.QtCore import Qt, QSize
from PyQt5.QtGui import QFont, QPalette, QColor


class MemberWidget(QFrame):
    """家系メンバー入力用ウィジェット"""

    def __init__(self, title, is_proband=False, parent=None):
        super().__init__(parent)
        self.is_proband = is_proband
        self.title = title
        self.suggested_id = None  # 推奨ID
        self.init_ui()

    def init_ui(self):
        self.setFrameStyle(QFrame.StyledPanel | QFrame.Raised)
        self.setStyleSheet("""
            MemberWidget {
                background-color: #f8f9fa;
                border: 1px solid #dee2e6;
                border-radius: 8px;
                padding: 10px;
            }
        """)

        layout = QVBoxLayout(self)
        layout.setSpacing(8)

        # タイトル
        title_label = QLabel(self.title)
        title_font = QFont()
        title_font.setBold(True)
        title_font.setPointSize(11)
        title_label.setFont(title_font)
        if self.is_proband:
            title_label.setStyleSheet("color: #dc3545;")  # 赤色で強調
        layout.addWidget(title_label)

        # 入力フィールド
        grid = QGridLayout()
        grid.setSpacing(6)

        # Individual ID
        grid.addWidget(QLabel("Individual ID:"), 0, 0)
        self.id_edit = QLineEdit()
        self.id_edit.setPlaceholderText("例: Pedigree1")
        grid.addWidget(self.id_edit, 0, 1)

        # 推奨ID表示ラベル
        self.suggested_label = QLabel("")
        self.suggested_label.setStyleSheet("""
            QLabel {
                color: #17a2b8;
                font-size: 10px;
                padding: 2px 5px;
            }
        """)
        self.suggested_label.setVisible(False)
        grid.addWidget(self.suggested_label, 0, 2)

        # 推奨IDを適用ボタン
        self.apply_suggested_btn = QPushButton("適用")
        self.apply_suggested_btn.setStyleSheet("""
            QPushButton {
                background-color: #17a2b8;
                color: white;
                padding: 2px 8px;
                border-radius: 3px;
                font-size: 10px;
            }
            QPushButton:hover {
                background-color: #138496;
            }
        """)
        self.apply_suggested_btn.setVisible(False)
        self.apply_suggested_btn.setFixedWidth(40)
        self.apply_suggested_btn.clicked.connect(self.apply_suggested_id)
        grid.addWidget(self.apply_suggested_btn, 0, 3)

        # Sex
        grid.addWidget(QLabel("性別:"), 1, 0)
        self.sex_combo = QComboBox()
        self.sex_combo.addItems(["不明 (0)", "男性 (1)", "女性 (2)"])
        grid.addWidget(self.sex_combo, 1, 1)

        # Affected
        grid.addWidget(QLabel("罹患状態:"), 2, 0)
        self.affected_combo = QComboBox()
        self.affected_combo.addItems(["不明 (0)", "健常 (1)", "罹患 (2)"])
        grid.addWidget(self.affected_combo, 2, 1)

        layout.addLayout(grid)

    def get_data(self):
        """メンバーデータを取得"""
        return {
            'id': self.id_edit.text().strip(),
            'sex': self.sex_combo.currentIndex(),  # 0, 1, 2
            'affected': self.affected_combo.currentIndex()  # 0, 1, 2
        }

    def set_data(self, id_val, sex, affected):
        """メンバーデータを設定"""
        self.id_edit.setText(id_val)
        self.sex_combo.setCurrentIndex(sex)
        self.affected_combo.setCurrentIndex(affected)

    def set_suggested_id(self, suggested_id, source="FASTQ"):
        """推奨IDを設定して表示"""
        self.suggested_id = suggested_id
        if suggested_id:
            self.suggested_label.setText(f"推奨: {suggested_id} ({source})")
            self.suggested_label.setVisible(True)
            self.apply_suggested_btn.setVisible(True)
            # 現在のIDが空なら自動適用
            if not self.id_edit.text().strip():
                self.apply_suggested_id()
        else:
            self.suggested_label.setVisible(False)
            self.apply_suggested_btn.setVisible(False)

    def apply_suggested_id(self):
        """推奨IDを適用"""
        if self.suggested_id:
            self.id_edit.setText(self.suggested_id)

    def clear(self):
        """入力をクリア"""
        self.id_edit.clear()
        self.sex_combo.setCurrentIndex(0)
        self.affected_combo.setCurrentIndex(0)
        self.suggested_id = None
        self.suggested_label.setVisible(False)
        self.apply_suggested_btn.setVisible(False)


class PedCreatorGUI(QMainWindow):
    """PEDファイル作成メインウィンドウ"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("PED File Creator - トリオ解析用")
        self.setMinimumSize(800, 700)
        self.saved_ped_path = None  # 保存したPEDファイルのパスを記憶
        self.init_ui()

    def exec_(self):
        """QDialogライクに使えるようにexec_メソッドを追加"""
        self.setWindowModality(Qt.ApplicationModal)
        self.show()
        # イベントループ
        loop = QApplication.instance()
        while self.isVisible():
            loop.processEvents()
        return 0

    def init_ui(self):
        # 中央ウィジェット
        central_widget = QWidget()
        self.setCentralWidget(central_widget)

        main_layout = QVBoxLayout(central_widget)
        main_layout.setSpacing(15)
        main_layout.setContentsMargins(20, 20, 20, 20)

        # ヘッダー
        header = QLabel("PED File Creator")
        header_font = QFont()
        header_font.setPointSize(18)
        header_font.setBold(True)
        header.setFont(header_font)
        header.setAlignment(Qt.AlignCenter)
        main_layout.addWidget(header)

        subtitle = QLabel("トリオ解析用のPEDファイルを簡単に作成できます")
        subtitle.setAlignment(Qt.AlignCenter)
        subtitle.setStyleSheet("color: #6c757d; margin-bottom: 10px;")
        main_layout.addWidget(subtitle)

        # スプリッター（左右分割）
        splitter = QSplitter(Qt.Horizontal)

        # 左側：入力パネル
        left_panel = QWidget()
        left_layout = QVBoxLayout(left_panel)
        left_layout.setSpacing(10)

        # Family ID
        family_group = QGroupBox("家系情報")
        family_layout = QGridLayout(family_group)

        family_layout.addWidget(QLabel("Family ID:"), 0, 0)
        self.family_id_edit = QLineEdit()
        self.family_id_edit.setPlaceholderText("例: Pedigree1")
        self.family_id_edit.textChanged.connect(self.update_preview)
        family_layout.addWidget(self.family_id_edit, 0, 1)

        # ファイルからサンプル名取得ボタン
        file_btn_layout = QHBoxLayout()

        vcf_btn = QPushButton("VCFから取得")
        vcf_btn.setToolTip("VCFファイルからサンプル名を自動取得")
        vcf_btn.clicked.connect(self.load_from_vcf)
        file_btn_layout.addWidget(vcf_btn)

        fastq_btn = QPushButton("FASTQから取得")
        fastq_btn.setToolTip("FASTQファイル名からサンプルIDを自動抽出")
        fastq_btn.setStyleSheet("""
            QPushButton {
                background-color: #17a2b8;
                color: white;
            }
            QPushButton:hover {
                background-color: #138496;
            }
        """)
        fastq_btn.clicked.connect(self.load_from_fastq)
        file_btn_layout.addWidget(fastq_btn)

        family_layout.addLayout(file_btn_layout, 1, 0, 1, 2)

        left_layout.addWidget(family_group)

        # メンバー入力
        members_group = QGroupBox("家系メンバー")
        members_layout = QVBoxLayout(members_group)

        # Proband（発端者）
        self.proband_widget = MemberWidget("Proband（発端者）", is_proband=True)
        self.proband_widget.id_edit.textChanged.connect(self.update_preview)
        self.proband_widget.sex_combo.currentIndexChanged.connect(self.update_preview)
        self.proband_widget.affected_combo.currentIndexChanged.connect(self.update_preview)
        members_layout.addWidget(self.proband_widget)

        # 父親
        self.father_widget = MemberWidget("Father（父親）")
        self.father_widget.sex_combo.setCurrentIndex(1)  # デフォルト: 男性
        self.father_widget.affected_combo.setCurrentIndex(1)  # デフォルト: 健常
        self.father_widget.id_edit.textChanged.connect(self.update_preview)
        self.father_widget.sex_combo.currentIndexChanged.connect(self.update_preview)
        self.father_widget.affected_combo.currentIndexChanged.connect(self.update_preview)
        members_layout.addWidget(self.father_widget)

        # 母親
        self.mother_widget = MemberWidget("Mother（母親）")
        self.mother_widget.sex_combo.setCurrentIndex(2)  # デフォルト: 女性
        self.mother_widget.affected_combo.setCurrentIndex(1)  # デフォルト: 健常
        self.mother_widget.id_edit.textChanged.connect(self.update_preview)
        self.mother_widget.sex_combo.currentIndexChanged.connect(self.update_preview)
        self.mother_widget.affected_combo.currentIndexChanged.connect(self.update_preview)
        members_layout.addWidget(self.mother_widget)

        # 両親を含めるかどうか
        self.include_parents_check = QCheckBox("両親をPEDファイルに含める（トリオ解析用）")
        self.include_parents_check.setChecked(True)
        self.include_parents_check.stateChanged.connect(self.toggle_parents)
        self.include_parents_check.stateChanged.connect(self.update_preview)
        members_layout.addWidget(self.include_parents_check)

        left_layout.addWidget(members_group)

        # クイック設定
        quick_group = QGroupBox("クイック設定")
        quick_layout = QVBoxLayout(quick_group)

        # トリオテンプレート
        template_layout = QHBoxLayout()
        template_layout.addWidget(QLabel("テンプレート:"))

        trio_btn = QPushButton("トリオ（罹患児）")
        trio_btn.clicked.connect(lambda: self.apply_template("affected_child"))
        template_layout.addWidget(trio_btn)

        healthy_btn = QPushButton("健常トリオ")
        healthy_btn.clicked.connect(lambda: self.apply_template("healthy"))
        template_layout.addWidget(healthy_btn)

        quick_layout.addLayout(template_layout)
        left_layout.addWidget(quick_group)

        left_layout.addStretch()
        splitter.addWidget(left_panel)

        # 右側：プレビューパネル
        right_panel = QWidget()
        right_layout = QVBoxLayout(right_panel)

        preview_group = QGroupBox("PEDファイルプレビュー")
        preview_layout = QVBoxLayout(preview_group)

        self.preview_text = QTextEdit()
        self.preview_text.setReadOnly(True)
        self.preview_text.setFont(QFont("Monospace", 10))
        self.preview_text.setStyleSheet("""
            QTextEdit {
                background-color: #1e1e1e;
                color: #d4d4d4;
                border: 1px solid #3c3c3c;
                border-radius: 4px;
            }
        """)
        preview_layout.addWidget(self.preview_text)

        right_layout.addWidget(preview_group)

        # 列の説明
        help_group = QGroupBox("列の説明")
        help_layout = QVBoxLayout(help_group)
        help_text = QLabel("""
<table>
<tr><td><b>FamilyID</b></td><td>家系ID（同じ家系は同じID）</td></tr>
<tr><td><b>IndividualID</b></td><td>個体ID（VCFのサンプル名と一致）</td></tr>
<tr><td><b>PaternalID</b></td><td>父親のID（不明は0）</td></tr>
<tr><td><b>MaternalID</b></td><td>母親のID（不明は0）</td></tr>
<tr><td><b>Sex</b></td><td>1=男性, 2=女性, 0=不明</td></tr>
<tr><td><b>Affected</b></td><td>1=健常, 2=罹患, 0=不明</td></tr>
</table>
        """)
        help_text.setTextFormat(Qt.RichText)
        help_text.setStyleSheet("font-size: 10pt;")
        help_layout.addWidget(help_text)
        right_layout.addWidget(help_group)

        splitter.addWidget(right_panel)
        splitter.setSizes([400, 400])

        main_layout.addWidget(splitter)

        # ボタン
        button_layout = QHBoxLayout()

        clear_btn = QPushButton("クリア")
        clear_btn.clicked.connect(self.clear_all)
        button_layout.addWidget(clear_btn)

        button_layout.addStretch()

        save_btn = QPushButton("PEDファイルを保存")
        save_btn.setStyleSheet("""
            QPushButton {
                background-color: #28a745;
                color: white;
                font-weight: bold;
                padding: 10px 30px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #218838;
            }
        """)
        save_btn.clicked.connect(self.save_ped_file)
        button_layout.addWidget(save_btn)

        main_layout.addLayout(button_layout)

        # ステータスバー
        self.statusBar().showMessage("準備完了")

        # 初期プレビュー
        self.update_preview()

    def toggle_parents(self):
        """両親の入力を有効/無効にする"""
        enabled = self.include_parents_check.isChecked()
        self.father_widget.setEnabled(enabled)
        self.mother_widget.setEnabled(enabled)

    def apply_template(self, template_type):
        """テンプレートを適用"""
        family_id = self.family_id_edit.text().strip() or "Pedigree1"

        if template_type == "affected_child":
            # 罹患児トリオ
            self.proband_widget.set_data(family_id, 0, 2)  # 性別不明、罹患
            self.father_widget.set_data(f"{family_id}_fa", 1, 1)  # 男性、健常
            self.mother_widget.set_data(f"{family_id}_mo", 2, 1)  # 女性、健常
            self.include_parents_check.setChecked(True)
        elif template_type == "healthy":
            # 健常トリオ
            self.proband_widget.set_data(family_id, 0, 1)  # 性別不明、健常
            self.father_widget.set_data(f"{family_id}_fa", 1, 1)  # 男性、健常
            self.mother_widget.set_data(f"{family_id}_mo", 2, 1)  # 女性、健常
            self.include_parents_check.setChecked(True)

        self.update_preview()
        self.statusBar().showMessage(f"テンプレート「{template_type}」を適用しました")

    def load_from_vcf(self):
        """VCFファイルからサンプル名を取得"""
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "VCFファイルを選択",
            "/home/user/NGS/results",
            "VCF Files (*.vcf *.vcf.gz);;All Files (*)"
        )

        if not file_path:
            return

        try:
            # bcftoolsでサンプル名を取得
            result = subprocess.run(
                ['bcftools', 'query', '-l', file_path],
                capture_output=True,
                text=True,
                timeout=30
            )

            if result.returncode != 0:
                raise Exception(result.stderr)

            samples = result.stdout.strip().split('\n')
            samples = [s for s in samples if s]  # 空行を除去

            if not samples:
                QMessageBox.warning(self, "警告", "VCFファイルにサンプルが見つかりません")
                return

            # サンプル名を設定
            if len(samples) >= 1:
                self.proband_widget.id_edit.setText(samples[0])
                # Family IDも設定
                if not self.family_id_edit.text():
                    self.family_id_edit.setText(samples[0].split('_')[0])

            if len(samples) >= 3:
                # 3サンプル以上ある場合
                self.father_widget.id_edit.setText(samples[1])
                self.mother_widget.id_edit.setText(samples[2])
            elif len(samples) == 2:
                self.father_widget.id_edit.setText(samples[1])

            self.update_preview()
            self.statusBar().showMessage(f"VCFから{len(samples)}サンプルを読み込みました")

        except subprocess.TimeoutExpired:
            QMessageBox.warning(self, "エラー", "VCFファイルの読み込みがタイムアウトしました")
        except Exception as e:
            QMessageBox.warning(self, "エラー", f"VCFファイルの読み込みに失敗しました:\n{str(e)}")

    def load_from_fastq(self):
        """FASTQファイルからサンプルIDを抽出"""
        import re

        file_paths, _ = QFileDialog.getOpenFileNames(
            self,
            "FASTQファイルを選択（複数可）",
            "/home/user/NGS",
            "FASTQ Files (*.fastq.gz *.fq.gz *.fastq *.fq);;All Files (*)"
        )

        if not file_paths:
            return

        # FASTQファイル名からサンプルIDを抽出
        sample_ids = []
        for file_path in file_paths:
            sample_id = self._extract_sample_id(file_path)
            if sample_id and sample_id not in sample_ids:
                sample_ids.append(sample_id)

        if not sample_ids:
            QMessageBox.warning(self, "警告", "FASTQファイル名からサンプルIDを抽出できませんでした")
            return

        # サンプルIDを設定（推奨として表示）
        if len(sample_ids) >= 1:
            self.proband_widget.set_suggested_id(sample_ids[0], "FASTQ")
            # Family IDも設定
            if not self.family_id_edit.text():
                family_id = sample_ids[0].split('_')[0]
                self.family_id_edit.setText(family_id)

        if len(sample_ids) >= 2:
            self.father_widget.set_suggested_id(sample_ids[1], "FASTQ")

        if len(sample_ids) >= 3:
            self.mother_widget.set_suggested_id(sample_ids[2], "FASTQ")

        self.update_preview()
        self.statusBar().showMessage(f"FASTQから{len(sample_ids)}サンプルIDを抽出しました: {', '.join(sample_ids)}")

    def _extract_sample_id(self, file_path):
        """FASTQファイル名からサンプルIDを抽出"""
        import re

        if not file_path:
            return ""

        basename = os.path.basename(file_path)

        # パターン1: SampleID_R1.fastq.gz / SampleID_R2.fastq.gz
        match = re.match(r'^(.+?)[-_](?:R[12]|[12])(?:[-_.]|\.fastq)', basename, re.IGNORECASE)
        if match:
            return match.group(1)

        # パターン2: SampleID.R1.fastq.gz
        match = re.match(r'^(.+?)\.(?:R[12]|[12])(?:\.|\.fastq)', basename, re.IGNORECASE)
        if match:
            return match.group(1)

        # パターン3: SampleID_1.fastq.gz / SampleID_2.fastq.gz
        match = re.match(r'^(.+?)[-_][12]\.(?:fastq|fq)', basename, re.IGNORECASE)
        if match:
            return match.group(1)

        # フォールバック: 拡張子を除いた部分
        name = re.sub(r'\.fastq\.gz$|\.fq\.gz$|\.fastq$|\.fq$', '', basename, flags=re.IGNORECASE)
        name = re.sub(r'[-_]?R?[12]$', '', name, flags=re.IGNORECASE)
        return name

    def generate_ped_content(self):
        """PEDファイルの内容を生成"""
        lines = []

        # ヘッダー
        lines.append("#FamilyID\tIndividualID\tPaternalID\tMaternalID\tSex\tAffected")

        family_id = self.family_id_edit.text().strip() or "Pedigree1"
        proband = self.proband_widget.get_data()
        father = self.father_widget.get_data()
        mother = self.mother_widget.get_data()

        include_parents = self.include_parents_check.isChecked()

        # Proband
        proband_id = proband['id'] or family_id
        paternal_id = father['id'] if include_parents and father['id'] else "0"
        maternal_id = mother['id'] if include_parents and mother['id'] else "0"

        lines.append(f"{family_id}\t{proband_id}\t{paternal_id}\t{maternal_id}\t{proband['sex']}\t{proband['affected']}")

        # 両親
        if include_parents:
            if father['id']:
                lines.append(f"{family_id}\t{father['id']}\t0\t0\t{father['sex']}\t{father['affected']}")
            if mother['id']:
                lines.append(f"{family_id}\t{mother['id']}\t0\t0\t{mother['sex']}\t{mother['affected']}")

        return '\n'.join(lines)

    def update_preview(self):
        """プレビューを更新"""
        content = self.generate_ped_content()
        self.preview_text.setText(content)

    def clear_all(self):
        """すべてクリア"""
        self.family_id_edit.clear()
        self.proband_widget.clear()
        self.father_widget.clear()
        self.mother_widget.clear()
        self.father_widget.sex_combo.setCurrentIndex(1)  # 男性
        self.mother_widget.sex_combo.setCurrentIndex(2)  # 女性
        self.father_widget.affected_combo.setCurrentIndex(1)  # 健常
        self.mother_widget.affected_combo.setCurrentIndex(1)  # 健常
        self.update_preview()
        self.statusBar().showMessage("入力をクリアしました")

    def validate_input(self):
        """入力を検証"""
        proband = self.proband_widget.get_data()

        if not proband['id']:
            QMessageBox.warning(self, "入力エラー", "ProbandのIndividual IDを入力してください")
            return False

        if self.include_parents_check.isChecked():
            father = self.father_widget.get_data()
            mother = self.mother_widget.get_data()

            if not father['id'] and not mother['id']:
                reply = QMessageBox.question(
                    self, "確認",
                    "両親のIDが入力されていません。このまま続行しますか？",
                    QMessageBox.Yes | QMessageBox.No
                )
                if reply == QMessageBox.No:
                    return False

        return True

    def save_ped_file(self):
        """PEDファイルを保存"""
        if not self.validate_input():
            return

        # デフォルトファイル名
        family_id = self.family_id_edit.text().strip() or "Pedigree1"
        default_name = f"{family_id}.ped"

        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "PEDファイルを保存",
            f"/home/user/NGS/results/{default_name}",
            "PED Files (*.ped);;All Files (*)"
        )

        if not file_path:
            return

        try:
            content = self.generate_ped_content()
            with open(file_path, 'w') as f:
                f.write(content)

            # 保存したパスを記憶
            self.saved_ped_path = file_path

            self.statusBar().showMessage(f"保存しました: {file_path}")
            QMessageBox.information(
                self, "保存完了",
                f"PEDファイルを保存しました:\n{file_path}"
            )

            # ダイアログとして開かれている場合は閉じる
            if self.windowModality() == Qt.ApplicationModal:
                self.close()

        except Exception as e:
            QMessageBox.critical(self, "エラー", f"保存に失敗しました:\n{str(e)}")


def main():
    app = QApplication(sys.argv)

    # スタイル設定
    app.setStyle('Fusion')

    # ダークテーマオプション（コメントアウト）
    # palette = QPalette()
    # palette.setColor(QPalette.Window, QColor(53, 53, 53))
    # ...
    # app.setPalette(palette)

    window = PedCreatorGUI()
    window.show()

    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
