#!/usr/bin/env python3
"""
IGV Launcher for NGS Analysis SUITE
=====================================
NGS解析結果をIGVで可視化するためのランチャー

機能:
- 解析結果ディレクトリの選択
- BAM/VCFファイルの自動検出と選択
- IGVセッションファイルの生成
- IGVの起動

使用方法:
    python igv_launcher.py

作成日: 2026-01-14
"""

import sys
import os
import subprocess
import json
import glob
import time
import traceback
from pathlib import Path
from datetime import datetime

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QTextEdit, QCheckBox, QComboBox, QMessageBox, QListWidget,
    QListWidgetItem, QTreeWidget, QTreeWidgetItem, QSplitter,
    QHeaderView, QAbstractItemView, QFrame
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QIcon, QColor


# IGVパスの検出
IGV_PATHS = [
    "/home/user/ダウンロード/IGV_Linux_2.16.0/igv.sh",
    "/home/user/デスクトップ/IGV/igv.sh",
    "/home/user/.cache/.fr-RP4hXu/IGV_Linux_2.16.0/igv.sh",
    "/home/user/.cache/.fr-BrTACw/IGV_Linux_2.19.4/igv.sh",
    os.path.expanduser("~/IGV/igv.sh"),
    os.path.expanduser("~/tools/IGV/igv.sh"),
    os.path.expanduser("~/ダウンロード/IGV_Linux_*/igv.sh"),
    os.path.expanduser("~/デスクトップ/IGV/igv.sh"),
    "/opt/igv/igv.sh",
    "igv"  # PATHにある場合
]

# リファレンスゲノムパス
REF_GENOME = "/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"


class IGVLauncher(QMainWindow):
    """IGV起動ランチャーGUI"""

    def __init__(self):
        super().__init__()
        self.igv_path = None
        self.results_dir = None
        self.bam_files = []
        self.vcf_files = []
        self.selected_files = []
        self.detect_igv_path()
        self.init_ui()

    def detect_igv_path(self):
        """IGVパスを自動検出"""
        # まず、既知のパスを確認
        for path in IGV_PATHS:
            if path == "igv":
                # PATHを確認
                try:
                    result = subprocess.run(
                        ["which", "igv"],
                        capture_output=True,
                        text=True,
                        timeout=5
                    )
                    if result.returncode == 0:
                        detected_path = result.stdout.strip()
                        if os.path.exists(detected_path) and os.access(detected_path, os.X_OK):
                            self.igv_path = detected_path
                            return
                except (subprocess.TimeoutExpired, FileNotFoundError, Exception):
                    continue
            elif "*" in path:
                # ワイルドカードパスを展開
                expanded_paths = glob.glob(os.path.expanduser(path))
                for expanded_path in expanded_paths:
                    if os.path.exists(expanded_path) and os.access(expanded_path, os.X_OK):
                        self.igv_path = expanded_path
                        return
            else:
                expanded_path = os.path.expanduser(path)
                if os.path.exists(expanded_path) and os.access(expanded_path, os.X_OK):
                    self.igv_path = expanded_path
                    return
        
        # 見つからない場合、より広範囲に検索
        search_paths = [
            os.path.expanduser("~/ダウンロード"),
            os.path.expanduser("~/デスクトップ"),
            os.path.expanduser("~/.cache"),
            "/opt",
            "/usr/local",
        ]
        for search_path in search_paths:
            if os.path.exists(search_path):
                try:
                    for root, dirs, files in os.walk(search_path):
                        if "igv.sh" in files:
                            igv_candidate = os.path.join(root, "igv.sh")
                            if os.access(igv_candidate, os.X_OK):
                                self.igv_path = igv_candidate
                                return
                except (PermissionError, OSError):
                    continue

    def init_ui(self):
        """UI初期化"""
        self.setWindowTitle("IGV Launcher - NGS Analysis SUITE")
        self.setMinimumSize(1000, 700)

        # メインウィジェット
        main_widget = QWidget()
        self.setCentralWidget(main_widget)
        main_layout = QVBoxLayout(main_widget)

        # タイトル
        title = QLabel("🔬 IGV Launcher for NGS Analysis SUITE")
        title.setFont(QFont("Arial", 18, QFont.Bold))
        title.setStyleSheet("color: #3498db; padding: 10px;")
        title.setAlignment(Qt.AlignCenter)
        main_layout.addWidget(title)

        # 設定セクション
        config_group = QGroupBox("⚙️ 設定")
        config_layout = QVBoxLayout()

        # IGVパス設定
        igv_layout = QHBoxLayout()
        igv_layout.addWidget(QLabel("IGVパス:"))
        self.igv_path_edit = QLineEdit()
        self.igv_path_edit.setText(self.igv_path or "")
        self.igv_path_edit.setPlaceholderText("IGVスクリプトのパスを選択...")
        igv_layout.addWidget(self.igv_path_edit)
        igv_browse_btn = QPushButton("参照...")
        igv_browse_btn.clicked.connect(self.browse_igv_path)
        igv_layout.addWidget(igv_browse_btn)
        config_layout.addLayout(igv_layout)

        # 解析結果ディレクトリ設定
        results_layout = QHBoxLayout()
        results_layout.addWidget(QLabel("解析結果ディレクトリ:"))
        self.results_dir_edit = QLineEdit()
        self.results_dir_edit.setPlaceholderText("NGS解析結果のディレクトリを選択...")
        results_layout.addWidget(self.results_dir_edit)
        results_browse_btn = QPushButton("参照...")
        results_browse_btn.clicked.connect(self.browse_results_dir)
        results_layout.addWidget(results_browse_btn)
        config_layout.addLayout(results_layout)

        # リファレンスゲノム設定
        ref_layout = QHBoxLayout()
        ref_layout.addWidget(QLabel("リファレンスゲノム:"))
        self.ref_genome_edit = QLineEdit()
        self.ref_genome_edit.setText(REF_GENOME)
        ref_layout.addWidget(self.ref_genome_edit)
        ref_browse_btn = QPushButton("参照...")
        ref_browse_btn.clicked.connect(self.browse_ref_genome)
        ref_layout.addWidget(ref_browse_btn)
        config_layout.addLayout(ref_layout)

        config_group.setLayout(config_layout)
        main_layout.addWidget(config_group)

        # ファイル選択セクション
        files_group = QGroupBox("📁 ファイル選択")
        files_layout = QVBoxLayout()

        # ファイル検索ボタン
        search_layout = QHBoxLayout()
        search_btn = QPushButton("🔍 ファイルを検索")
        search_btn.setStyleSheet("""
            QPushButton {
                background-color: #1a8535;
                color: white;
                font-weight: bold;
                padding: 8px 20px;
                border-radius: 5px;
            }
            QPushButton:hover {
                background-color: #2ecc71;
            }
        """)
        search_btn.clicked.connect(self.search_files)
        search_layout.addWidget(search_btn)
        search_layout.addStretch()
        files_layout.addLayout(search_layout)

        # ファイルリスト（ツリービュー）
        self.file_tree = QTreeWidget()
        self.file_tree.setHeaderLabels(["ファイル名", "タイプ", "パス", "サイズ"])
        self.file_tree.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.file_tree.setColumnWidth(0, 300)
        self.file_tree.setColumnWidth(1, 100)
        self.file_tree.setColumnWidth(2, 400)
        self.file_tree.setColumnWidth(3, 100)
        files_layout.addWidget(self.file_tree)

        files_group.setLayout(files_layout)
        main_layout.addWidget(files_group)

        # 操作ボタン
        button_layout = QHBoxLayout()

        # IGVセッションファイル生成
        session_btn = QPushButton("💾 IGVセッションファイル生成")
        session_btn.clicked.connect(self.create_igv_session)
        button_layout.addWidget(session_btn)

        # IGV起動
        launch_btn = QPushButton("🚀 IGVを起動")
        launch_btn.setStyleSheet("""
            QPushButton {
                background-color: #e74c3c;
                color: white;
                font-weight: bold;
                padding: 10px 30px;
                border-radius: 5px;
                font-size: 14px;
            }
            QPushButton:hover {
                background-color: #c0392b;
            }
        """)
        launch_btn.clicked.connect(self.launch_igv)
        button_layout.addWidget(launch_btn)

        button_layout.addStretch()

        # クリア
        clear_btn = QPushButton("🗑️ クリア")
        clear_btn.clicked.connect(self.clear_files)
        button_layout.addWidget(clear_btn)

        main_layout.addLayout(button_layout)

        # ステータスバー
        self.statusBar().showMessage("準備完了")

    def browse_igv_path(self):
        """IGVパスを選択"""
        path, _ = QFileDialog.getOpenFileName(
            self,
            "IGVスクリプトを選択",
            os.path.expanduser("~"),
            "Shell Script (*.sh);;All Files (*)"
        )
        if path:
            self.igv_path_edit.setText(path)
            self.igv_path = path

    def browse_results_dir(self):
        """解析結果ディレクトリを選択"""
        path = QFileDialog.getExistingDirectory(
            self,
            "解析結果ディレクトリを選択",
            "/home/user/NGS/results"
        )
        if path:
            self.results_dir_edit.setText(path)
            self.results_dir = path

    def browse_ref_genome(self):
        """リファレンスゲノムを選択"""
        path, _ = QFileDialog.getOpenFileName(
            self,
            "リファレンスゲノムを選択",
            "/data/extradrive3/reference/genome",
            "FASTA Files (*.fa *.fasta *.fa.gz *.fasta.gz);;All Files (*)"
        )
        if path:
            self.ref_genome_edit.setText(path)

    def search_files(self):
        """解析結果ディレクトリからBAM/VCFファイルを検索"""
        results_dir = self.results_dir_edit.text()
        if not results_dir or not os.path.exists(results_dir):
            QMessageBox.warning(
                self,
                "エラー",
                "解析結果ディレクトリを選択してください。"
            )
            return

        self.results_dir = results_dir
        self.bam_files = []
        self.vcf_files = []

        # BAMファイルを検索
        for root, dirs, files in os.walk(results_dir):
            for file in files:
                if file.endswith(('.bam', '.BAM')):
                    bam_path = os.path.join(root, file)
                    bai_path = bam_path + '.bai'
                    if os.path.exists(bai_path):
                        self.bam_files.append(bam_path)
                elif file.endswith(('.vcf.gz', '.VCF.GZ', '.vcf', '.VCF')):
                    vcf_path = os.path.join(root, file)
                    if file.endswith('.gz'):
                        tbi_path = vcf_path + '.tbi'
                        if os.path.exists(tbi_path):
                            self.vcf_files.append(vcf_path)
                    else:
                        self.vcf_files.append(vcf_path)

        # ファイルツリーに表示
        self.file_tree.clear()

        # BAMファイル
        if self.bam_files:
            bam_item = QTreeWidgetItem(self.file_tree, ["BAM Files", "BAM", "", ""])
            bam_item.setExpanded(True)
            for bam_file in sorted(self.bam_files):
                size = self.get_file_size(bam_file)
                item = QTreeWidgetItem(
                    bam_item,
                    [os.path.basename(bam_file), "BAM", bam_file, size]
                )
                item.setCheckState(0, Qt.Unchecked)

        # VCFファイル
        if self.vcf_files:
            vcf_item = QTreeWidgetItem(self.file_tree, ["VCF Files", "VCF", "", ""])
            vcf_item.setExpanded(True)
            for vcf_file in sorted(self.vcf_files):
                size = self.get_file_size(vcf_file)
                item = QTreeWidgetItem(
                    vcf_item,
                    [os.path.basename(vcf_file), "VCF", vcf_file, size]
                )
                item.setCheckState(0, Qt.Unchecked)

        self.statusBar().showMessage(
            f"検索完了: BAM {len(self.bam_files)}個, VCF {len(self.vcf_files)}個"
        )

    def get_file_size(self, filepath):
        """ファイルサイズを取得"""
        try:
            size = os.path.getsize(filepath)
            if size < 1024:
                return f"{size} B"
            elif size < 1024 * 1024:
                return f"{size / 1024:.1f} KB"
            elif size < 1024 * 1024 * 1024:
                return f"{size / (1024 * 1024):.1f} MB"
            else:
                return f"{size / (1024 * 1024 * 1024):.1f} GB"
        except:
            return "N/A"

    def get_selected_files(self):
        """選択されたファイルを取得"""
        selected = []
        iterator = QTreeWidgetItemIterator(self.file_tree)
        while iterator.value():
            item = iterator.value()
            if item.checkState(0) == Qt.Checked and item.parent():
                file_path = item.text(2)
                if file_path:
                    selected.append({
                        'path': file_path,
                        'type': item.text(1),
                        'name': item.text(0)
                    })
            iterator += 1
        return selected

    def create_igv_session(self):
        """IGVセッションファイルを生成"""
        selected = self.get_selected_files()
        if not selected:
            QMessageBox.warning(
                self,
                "エラー",
                "ファイルを選択してください。"
            )
            return

        ref_genome = self.ref_genome_edit.text()
        if not ref_genome or not os.path.exists(ref_genome):
            QMessageBox.warning(
                self,
                "エラー",
                "リファレンスゲノムファイルが存在しません。"
            )
            return

        # セッションファイル名を生成
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        session_file = os.path.join(
            self.results_dir or os.getcwd(),
            f"igv_session_{timestamp}.xml"
        )

        # IGVセッションファイルを生成
        session_xml = self.generate_igv_session(selected, ref_genome)

        try:
            with open(session_file, 'w') as f:
                f.write(session_xml)
            QMessageBox.information(
                self,
                "成功",
                f"IGVセッションファイルを生成しました:\n{session_file}"
            )
            self.statusBar().showMessage(f"セッションファイル生成: {session_file}")
        except Exception as e:
            QMessageBox.critical(
                self,
                "エラー",
                f"セッションファイルの生成に失敗しました:\n{str(e)}"
            )

    def generate_igv_session(self, files, ref_genome):
        """IGVセッションファイルXMLを生成"""
        xml_lines = [
            '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
            '<Session genome="hg38" hasGeneTrack="true" hasSequenceTrack="true"',
            f'  locus="All" version="8">',
            '  <Resources>'
        ]

        for file_info in files:
            file_path = file_info['path']
            file_type = file_info['type']
            if file_type == 'BAM':
                xml_lines.append(
                    f'    <Resource path="{file_path}" type="alignment"/>'
                )
            elif file_type == 'VCF':
                xml_lines.append(
                    f'    <Resource path="{file_path}" type="variant"/>'
                )

        xml_lines.extend([
            '  </Resources>',
            '  <Panel height="100" name="DataPanel" width="100">'
        ])

        panel_index = 0
        for file_info in files:
            file_path = file_info['path']
            file_type = file_info['type']
            file_name = file_info['name']

            if file_type == 'BAM':
                xml_lines.extend([
                    f'    <Track altColor="0,0,178" autoScale="false"',
                    f'      clazz="org.broad.igv.sam.AlignmentTrack"',
                    f'      color="175,175,175" colorScale="ContinuousColorScale;0.0;908.0;255,255,255;175,175,175"',
                    f'      displayMode="SQUISHED" featureVisibilityWindow="-1"',
                    f'      fontSize="10" id="{file_path}"',
                    f'      name="{file_name}" showAllBases="false"',
                    f'      showDataRange="true" showMismatches="true"',
                    f'      sortByTag="" visible="true">',
                    f'      <DataRange baseline="0.0" drawBaseline="true"',
                    f'        flipAxis="false" maximum="908.0" minimum="0.0"',
                    f'        type="LINEAR"/>',
                    f'    </Track>'
                ])
            elif file_type == 'VCF':
                xml_lines.extend([
                    f'    <Track altColor="0,0,178" autoScale="false"',
                    f'      clazz="org.broad.igv.variant.VariantTrack"',
                    f'      color="0,0,178" displayMode="COLLAPSED"',
                    f'      fontSize="10" id="{file_path}"',
                    f'      name="{file_name}" siteColorMode="ALLELE_FREQUENCY"',
                    f'      visible="true"/>'
                ])

        xml_lines.extend([
            '  </Panel>',
            '  <Panel height="100" name="FeaturePanel" width="100">',
            '    <Track altColor="0,0,178" autoScale="false"',
            '      clazz="org.broad.igv.track.FeatureTrack"',
            '      color="0,0,178" displayMode="COLLAPSED"',
            '      featureVisibilityWindow="-1" fontSize="10"',
            '      height="35" id="Reference sequence"',
            '      name="Reference sequence" sortable="false"',
            '      visible="true"/>',
            '    <Track altColor="0,0,178" autoScale="false"',
            '      clazz="org.broad.igv.track.FeatureTrack"',
            '      color="0,0,178" displayMode="COLLAPSED"',
            '      featureVisibilityWindow="-1" fontSize="10"',
            '      height="35" id="Gene" name="Gene"',
            '      sortable="false" visible="true"/>',
            '  </Panel>',
            '  <PanelLayout dividerFractions="0.5"/>',
            '  <HiddenAttributes>',
            '    <Attribute name="DATA FILE"/>',
            '    <Attribute name="DATA TYPE"/>',
            '    <Attribute name="NAME"/>',
            '  </HiddenAttributes>',
            '</Session>'
        ])

        return '\n'.join(xml_lines)

    def launch_igv(self):
        """IGVを起動"""
        igv_path = self.igv_path_edit.text() or self.igv_path
        if not igv_path:
            QMessageBox.warning(
                self,
                "エラー",
                "IGVパスを設定してください。"
            )
            return

        selected = self.get_selected_files()
        if not selected:
            QMessageBox.warning(
                self,
                "エラー",
                "ファイルを選択してください。"
            )
            return

        ref_genome = self.ref_genome_edit.text()
        if not ref_genome or not os.path.exists(ref_genome):
            QMessageBox.warning(
                self,
                "エラー",
                "リファレンスゲノムファイルが存在しません。"
            )
            return

        # IGVコマンドを構築
        cmd = [igv_path]

        # リファレンスゲノムを設定
        cmd.extend(['-g', ref_genome])

        # ファイルを追加
        for file_info in selected:
            cmd.append(file_info['path'])

        try:
            # IGVスクリプトが存在し、実行可能か確認
            if not os.path.exists(igv_path):
                QMessageBox.critical(
                    self,
                    "エラー",
                    f"IGVスクリプトが見つかりません:\n{igv_path}"
                )
                return
            
            if not os.access(igv_path, os.X_OK):
                QMessageBox.critical(
                    self,
                    "エラー",
                    f"IGVスクリプトに実行権限がありません:\n{igv_path}\n\n"
                    f"以下のコマンドで実行権限を付与してください:\n"
                    f"chmod +x {igv_path}"
                )
                return
            
            # IGVをバックグラウンドで起動（bashで明示的に実行）
            # igv.shはシェルスクリプトなので、bashで実行する必要がある
            if igv_path.endswith('.sh'):
                # シェルスクリプトの場合、bashで実行
                process = subprocess.Popen(
                    ['bash', igv_path] + cmd[1:],  # igv_pathを除いて残りの引数を追加
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    cwd=os.path.dirname(igv_path) if os.path.dirname(igv_path) else None
                )
            else:
                # 実行可能ファイルの場合、直接実行
                process = subprocess.Popen(
                    cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    cwd=os.path.dirname(igv_path) if os.path.dirname(igv_path) else None
                )
            
            # プロセスの起動を少し待つ
            time.sleep(0.5)
            
            # プロセスが正常に起動したか確認
            if process.poll() is None:
                # プロセスが実行中
                self.statusBar().showMessage("IGVを起動しました")
                QMessageBox.information(
                    self,
                    "成功",
                    f"IGVを起動しました。\n{len(selected)}個のファイルを読み込みます。"
                )
            else:
                # プロセスが既に終了している（エラー）
                stdout, stderr = process.communicate()
                error_msg = f"IGVの起動に失敗しました。\n\n"
                if stderr:
                    error_msg += f"エラー出力:\n{stderr.decode('utf-8', errors='ignore')}\n\n"
                if stdout:
                    error_msg += f"標準出力:\n{stdout.decode('utf-8', errors='ignore')}"
                QMessageBox.critical(
                    self,
                    "エラー",
                    error_msg
                )
        except FileNotFoundError as e:
            QMessageBox.critical(
                self,
                "エラー",
                f"IGVスクリプトが見つかりません:\n{igv_path}\n\n"
                f"エラー詳細: {str(e)}"
            )
        except PermissionError as e:
            QMessageBox.critical(
                self,
                "エラー",
                f"IGVスクリプトの実行権限がありません:\n{igv_path}\n\n"
                f"以下のコマンドで実行権限を付与してください:\n"
                f"chmod +x {igv_path}\n\n"
                f"エラー詳細: {str(e)}"
            )
        except Exception as e:
            error_msg = f"IGVの起動に失敗しました:\n{str(e)}\n\n"
            error_msg += f"詳細:\n{traceback.format_exc()}"
            QMessageBox.critical(
                self,
                "エラー",
                error_msg
            )

    def clear_files(self):
        """ファイルリストをクリア"""
        self.file_tree.clear()
        self.bam_files = []
        self.vcf_files = []
        self.statusBar().showMessage("ファイルリストをクリアしました")


def main():
    app = QApplication(sys.argv)
    window = IGVLauncher()
    window.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()




