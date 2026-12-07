#!/usr/bin/env python3
"""
NGS Pipeline v4 - Environment Settings Dialog
==============================================
環境設定を編集するためのダイアログ
"""

import os
import json
from pathlib import Path

from PyQt5.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QGridLayout,
    QGroupBox, QLabel, QLineEdit, QPushButton, QFileDialog,
    QSpinBox, QComboBox, QTabWidget, QWidget, QMessageBox,
    QTextEdit, QCheckBox
)
from PyQt5.QtCore import Qt
from PyQt5.QtGui import QFont


class EnvironmentSettingsDialog(QDialog):
    """環境設定ダイアログ"""

    DEFAULT_CONFIG_FILE = os.path.expanduser("~/.ngs_pipeline_config.json")

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Environment Settings")
        self.setMinimumSize(700, 600)
        self.config = {}
        self.load_config()
        self.setup_ui()

    def setup_ui(self):
        layout = QVBoxLayout(self)

        # タブウィジェット
        tabs = QTabWidget()

        # === パス設定タブ ===
        paths_tab = QWidget()
        paths_layout = QVBoxLayout(paths_tab)

        # ベースディレクトリ
        base_group = QGroupBox("Base Directories")
        base_layout = QGridLayout()

        base_layout.addWidget(QLabel("NGS Base Directory:"), 0, 0)
        self.ngs_base_edit = QLineEdit(self.config.get('ngs_base_dir', os.path.expanduser("~/NGS")))
        base_layout.addWidget(self.ngs_base_edit, 0, 1)
        base_btn = QPushButton("Browse...")
        base_btn.clicked.connect(lambda: self.browse_dir(self.ngs_base_edit))
        base_btn.setAccessibleName("NGSベースディレクトリを参照")
        base_layout.addWidget(base_btn, 0, 2)

        base_layout.addWidget(QLabel("Results Directory:"), 1, 0)
        self.results_dir_edit = QLineEdit(self.config.get('results_dir', os.path.expanduser("~/NGS/results")))
        base_layout.addWidget(self.results_dir_edit, 1, 1)
        results_btn = QPushButton("Browse...")
        results_btn.clicked.connect(lambda: self.browse_dir(self.results_dir_edit))
        results_btn.setAccessibleName("結果ディレクトリを参照")
        base_layout.addWidget(results_btn, 1, 2)

        base_group.setLayout(base_layout)
        paths_layout.addWidget(base_group)

        # リファレンス
        ref_group = QGroupBox("Reference Files")
        ref_layout = QGridLayout()

        ref_layout.addWidget(QLabel("Reference Genome (FASTA):"), 0, 0)
        self.ref_genome_edit = QLineEdit(self.config.get('ref_genome', ''))
        self.ref_genome_edit.setPlaceholderText("e.g., /path/to/Homo_sapiens_assembly38.fasta")
        ref_layout.addWidget(self.ref_genome_edit, 0, 1)
        ref_btn = QPushButton("Browse...")
        ref_btn.clicked.connect(lambda: self.browse_file(self.ref_genome_edit, "FASTA files (*.fasta *.fa)"))
        ref_btn.setAccessibleName("リファレンスゲノムFASTAを参照")
        ref_layout.addWidget(ref_btn, 0, 2)

        ref_layout.addWidget(QLabel("VEP Cache Directory:"), 1, 0)
        self.vep_cache_edit = QLineEdit(self.config.get('vep_cache', os.path.expanduser("~/.vep")))
        ref_layout.addWidget(self.vep_cache_edit, 1, 1)
        vep_btn = QPushButton("Browse...")
        vep_btn.clicked.connect(lambda: self.browse_dir(self.vep_cache_edit))
        vep_btn.setAccessibleName("VEPキャッシュディレクトリを参照")
        ref_layout.addWidget(vep_btn, 1, 2)

        ref_layout.addWidget(QLabel("dbNSFP Database:"), 2, 0)
        self.dbnsfp_edit = QLineEdit(self.config.get('dbnsfp_db', ''))
        self.dbnsfp_edit.setPlaceholderText("e.g., /path/to/dbNSFP5.3a_grch38.gz")
        ref_layout.addWidget(self.dbnsfp_edit, 2, 1)
        dbnsfp_btn = QPushButton("Browse...")
        dbnsfp_btn.clicked.connect(lambda: self.browse_file(self.dbnsfp_edit, "GZ files (*.gz)"))
        dbnsfp_btn.setAccessibleName("dbNSFPデータベースを参照")
        ref_layout.addWidget(dbnsfp_btn, 2, 2)

        ref_layout.addWidget(QLabel("SpliceAI SNV:"), 3, 0)
        self.spliceai_snv_edit = QLineEdit(self.config.get('spliceai_snv', ''))
        ref_layout.addWidget(self.spliceai_snv_edit, 3, 1)
        spliceai_snv_btn = QPushButton("Browse...")
        spliceai_snv_btn.clicked.connect(lambda: self.browse_file(self.spliceai_snv_edit, "VCF files (*.vcf.gz)"))
        spliceai_snv_btn.setAccessibleName("SpliceAI SNVファイルを参照")
        ref_layout.addWidget(spliceai_snv_btn, 3, 2)

        ref_layout.addWidget(QLabel("SpliceAI Indel:"), 4, 0)
        self.spliceai_indel_edit = QLineEdit(self.config.get('spliceai_indel', ''))
        ref_layout.addWidget(self.spliceai_indel_edit, 4, 1)
        spliceai_indel_btn = QPushButton("Browse...")
        spliceai_indel_btn.clicked.connect(lambda: self.browse_file(self.spliceai_indel_edit, "VCF files (*.vcf.gz)"))
        spliceai_indel_btn.setAccessibleName("SpliceAI Indelファイルを参照")
        ref_layout.addWidget(spliceai_indel_btn, 4, 2)

        ref_layout.addWidget(QLabel("HGMD VCF (Optional):"), 5, 0)
        self.hgmd_edit = QLineEdit(self.config.get('hgmd_vcf', ''))
        ref_layout.addWidget(self.hgmd_edit, 5, 1)
        hgmd_btn = QPushButton("Browse...")
        hgmd_btn.clicked.connect(lambda: self.browse_file(self.hgmd_edit, "VCF files (*.vcf.gz)"))
        hgmd_btn.setAccessibleName("HGMD VCFファイルを参照")
        ref_layout.addWidget(hgmd_btn, 5, 2)

        ref_group.setLayout(ref_layout)
        paths_layout.addWidget(ref_group)

        paths_layout.addStretch()
        tabs.addTab(paths_tab, "Paths")

        # === リソース設定タブ ===
        resources_tab = QWidget()
        resources_layout = QVBoxLayout(resources_tab)

        # システム情報表示
        sys_group = QGroupBox("Detected System Resources")
        sys_layout = QGridLayout()

        self.cpu_label = QLabel(f"CPU Cores: {os.cpu_count()}")
        sys_layout.addWidget(self.cpu_label, 0, 0)

        # メモリ検出
        try:
            with open('/proc/meminfo', 'r') as f:
                mem_total = int(f.readline().split()[1]) // (1024 * 1024)
        except:
            mem_total = 16
        self.mem_label = QLabel(f"Memory: {mem_total} GB")
        sys_layout.addWidget(self.mem_label, 0, 1)

        # GPU検出
        gpu_count = self.detect_gpus()
        self.gpu_label = QLabel(f"GPUs: {gpu_count}")
        sys_layout.addWidget(self.gpu_label, 0, 2)

        sys_group.setLayout(sys_layout)
        resources_layout.addWidget(sys_group)

        # リソース設定
        res_group = QGroupBox("Resource Allocation")
        res_layout = QGridLayout()

        res_layout.addWidget(QLabel("Number of GPUs:"), 0, 0)
        self.gpu_spin = QSpinBox()
        self.gpu_spin.setRange(0, 8)
        self.gpu_spin.setValue(self.config.get('num_gpus', min(gpu_count, 1)))
        res_layout.addWidget(self.gpu_spin, 0, 1)

        res_layout.addWidget(QLabel("VEP Threads:"), 0, 2)
        self.vep_threads_spin = QSpinBox()
        self.vep_threads_spin.setRange(1, 16)
        self.vep_threads_spin.setValue(self.config.get('vep_fork', 2 if mem_total < 64 else 4))
        res_layout.addWidget(self.vep_threads_spin, 0, 3)

        res_layout.addWidget(QLabel("FastQC Threads:"), 1, 0)
        self.fastqc_threads_spin = QSpinBox()
        self.fastqc_threads_spin.setRange(1, 32)
        self.fastqc_threads_spin.setValue(self.config.get('fastqc_threads', os.cpu_count() // 2))
        res_layout.addWidget(self.fastqc_threads_spin, 1, 1)

        res_layout.addWidget(QLabel("CNVkit Threads:"), 1, 2)
        self.cnvkit_threads_spin = QSpinBox()
        self.cnvkit_threads_spin.setRange(1, 32)
        self.cnvkit_threads_spin.setValue(self.config.get('cnvkit_threads', os.cpu_count() // 4))
        res_layout.addWidget(self.cnvkit_threads_spin, 1, 3)

        res_group.setLayout(res_layout)
        resources_layout.addWidget(res_group)

        resources_layout.addStretch()
        tabs.addTab(resources_tab, "Resources")

        # === コンテナ設定タブ ===
        container_tab = QWidget()
        container_layout = QVBoxLayout(container_tab)

        container_group = QGroupBox("Container Runtime")
        container_group_layout = QGridLayout()

        container_group_layout.addWidget(QLabel("Container Runtime:"), 0, 0)
        self.container_combo = QComboBox()
        self.container_combo.addItems(["docker", "singularity", "none"])
        self.container_combo.setCurrentText(self.config.get('container_runtime', 'docker'))
        container_group_layout.addWidget(self.container_combo, 0, 1)

        container_group_layout.addWidget(QLabel("Parabricks Image:"), 1, 0)
        self.pb_image_edit = QLineEdit(self.config.get('pb_image', 'nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1'))
        container_group_layout.addWidget(self.pb_image_edit, 1, 1, 1, 2)

        container_group_layout.addWidget(QLabel("GLnexus Image:"), 2, 0)
        self.glnexus_image_edit = QLineEdit(self.config.get('glnexus_image', 'ghcr.io/dnanexus-rnd/glnexus:v1.4.1'))
        container_group_layout.addWidget(self.glnexus_image_edit, 2, 1, 1, 2)

        container_group_layout.addWidget(QLabel("Docker Mount Paths:"), 3, 0)
        self.docker_mounts_edit = QLineEdit(self.config.get('docker_mount_paths', f'-v {os.path.expanduser("~")}:{os.path.expanduser("~")}'))
        container_group_layout.addWidget(self.docker_mounts_edit, 3, 1, 1, 2)

        container_group.setLayout(container_group_layout)
        container_layout.addWidget(container_group)

        # Singularity設定
        singularity_group = QGroupBox("Singularity Settings (if using Singularity)")
        singularity_layout = QGridLayout()

        singularity_layout.addWidget(QLabel("Image Directory:"), 0, 0)
        self.singularity_dir_edit = QLineEdit(self.config.get('singularity_image_dir', os.path.expanduser("~/singularity_images")))
        singularity_layout.addWidget(self.singularity_dir_edit, 0, 1)
        sing_btn = QPushButton("Browse...")
        sing_btn.clicked.connect(lambda: self.browse_dir(self.singularity_dir_edit))
        sing_btn.setAccessibleName("Singularityイメージを参照")
        singularity_layout.addWidget(sing_btn, 0, 2)

        singularity_group.setLayout(singularity_layout)
        container_layout.addWidget(singularity_group)

        container_layout.addStretch()
        tabs.addTab(container_tab, "Container")

        # === Conda環境タブ ===
        conda_tab = QWidget()
        conda_layout = QVBoxLayout(conda_tab)

        conda_group = QGroupBox("Conda Environment Names")
        conda_group_layout = QGridLayout()

        conda_group_layout.addWidget(QLabel("QC Environment:"), 0, 0)
        self.conda_qc_edit = QLineEdit(self.config.get('conda_env_qc', 'wes'))
        conda_group_layout.addWidget(self.conda_qc_edit, 0, 1)

        conda_group_layout.addWidget(QLabel("VEP Environment:"), 1, 0)
        self.conda_vep_edit = QLineEdit(self.config.get('conda_env_vep', 'vep_clean'))
        conda_group_layout.addWidget(self.conda_vep_edit, 1, 1)

        conda_group_layout.addWidget(QLabel("Exomiser Environment:"), 2, 0)
        self.conda_exomiser_edit = QLineEdit(self.config.get('conda_env_exomiser', 'exomiser'))
        conda_group_layout.addWidget(self.conda_exomiser_edit, 2, 1)

        conda_group_layout.addWidget(QLabel("CNVkit Environment:"), 3, 0)
        self.conda_cnvkit_edit = QLineEdit(self.config.get('conda_env_cnvkit', 'cnvkit'))
        conda_group_layout.addWidget(self.conda_cnvkit_edit, 3, 1)

        conda_group_layout.addWidget(QLabel("Slivar Environment:"), 4, 0)
        self.conda_slivar_edit = QLineEdit(self.config.get('conda_env_slivar', 'slivar_env'))
        conda_group_layout.addWidget(self.conda_slivar_edit, 4, 1)

        conda_group.setLayout(conda_group_layout)
        conda_layout.addWidget(conda_group)

        # Exomiser設定
        exomiser_group = QGroupBox("Exomiser")
        exomiser_layout = QGridLayout()

        exomiser_layout.addWidget(QLabel("Exomiser Directory:"), 0, 0)
        self.exomiser_dir_edit = QLineEdit(self.config.get('exomiser_dir', os.path.expanduser("~/tools/exomiser/exomiser-cli-14.0.2")))
        exomiser_layout.addWidget(self.exomiser_dir_edit, 0, 1)
        exomiser_btn = QPushButton("Browse...")
        exomiser_btn.clicked.connect(lambda: self.browse_dir(self.exomiser_dir_edit))
        exomiser_btn.setAccessibleName("Exomiser設定を参照")
        exomiser_layout.addWidget(exomiser_btn, 0, 2)

        exomiser_layout.addWidget(QLabel("Exomiser JAR:"), 1, 0)
        self.exomiser_jar_edit = QLineEdit(self.config.get('exomiser_jar', 'exomiser-cli-14.0.2.jar'))
        exomiser_layout.addWidget(self.exomiser_jar_edit, 1, 1, 1, 2)

        exomiser_group.setLayout(exomiser_layout)
        conda_layout.addWidget(exomiser_group)

        conda_layout.addStretch()
        tabs.addTab(conda_tab, "Tools")

        # === クラスター設定タブ ===
        cluster_tab = QWidget()
        cluster_layout = QVBoxLayout(cluster_tab)

        scheduler_group = QGroupBox("Job Scheduler")
        scheduler_layout = QGridLayout()

        scheduler_layout.addWidget(QLabel("Scheduler Type:"), 0, 0)
        self.scheduler_combo = QComboBox()
        self.scheduler_combo.addItems(["none", "slurm", "pbs", "sge"])
        self.scheduler_combo.setCurrentText(self.config.get('job_scheduler', 'none'))
        self.scheduler_combo.currentTextChanged.connect(self.on_scheduler_changed)
        scheduler_layout.addWidget(self.scheduler_combo, 0, 1)

        scheduler_group.setLayout(scheduler_layout)
        cluster_layout.addWidget(scheduler_group)

        # SLURM設定
        self.slurm_group = QGroupBox("SLURM Settings")
        slurm_layout = QGridLayout()

        slurm_layout.addWidget(QLabel("Partition:"), 0, 0)
        self.slurm_partition_edit = QLineEdit(self.config.get('slurm_partition', 'gpu'))
        slurm_layout.addWidget(self.slurm_partition_edit, 0, 1)

        slurm_layout.addWidget(QLabel("Account:"), 0, 2)
        self.slurm_account_edit = QLineEdit(self.config.get('slurm_account', ''))
        slurm_layout.addWidget(self.slurm_account_edit, 0, 3)

        slurm_layout.addWidget(QLabel("Time Limit:"), 1, 0)
        self.slurm_time_edit = QLineEdit(self.config.get('slurm_time', '24:00:00'))
        slurm_layout.addWidget(self.slurm_time_edit, 1, 1)

        slurm_layout.addWidget(QLabel("Memory:"), 1, 2)
        self.slurm_mem_edit = QLineEdit(self.config.get('slurm_mem', '64G'))
        slurm_layout.addWidget(self.slurm_mem_edit, 1, 3)

        self.slurm_group.setLayout(slurm_layout)
        cluster_layout.addWidget(self.slurm_group)

        self.on_scheduler_changed(self.scheduler_combo.currentText())

        cluster_layout.addStretch()
        tabs.addTab(cluster_tab, "Cluster")

        layout.addWidget(tabs)

        # ボタン
        btn_layout = QHBoxLayout()

        validate_btn = QPushButton("Validate")
        validate_btn.clicked.connect(self.validate_config)
        btn_layout.addWidget(validate_btn)

        export_btn = QPushButton("Export Shell Script")
        export_btn.clicked.connect(self.export_shell_script)
        btn_layout.addWidget(export_btn)

        btn_layout.addStretch()

        save_btn = QPushButton("Save")
        save_btn.setStyleSheet("background-color: #1a8535; color: white; font-weight: bold;")
        save_btn.clicked.connect(self.save_and_close)
        btn_layout.addWidget(save_btn)

        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(self.reject)
        btn_layout.addWidget(cancel_btn)

        layout.addLayout(btn_layout)

    def detect_gpus(self):
        """GPU数を検出"""
        try:
            import subprocess
            result = subprocess.run(['nvidia-smi', '-L'], capture_output=True, text=True)
            return len(result.stdout.strip().split('\n')) if result.returncode == 0 else 0
        except:
            return 0

    def browse_dir(self, line_edit):
        """ディレクトリ選択"""
        path = QFileDialog.getExistingDirectory(self, "Select Directory", line_edit.text())
        if path:
            line_edit.setText(path)

    def browse_file(self, line_edit, filter_str):
        """ファイル選択"""
        path, _ = QFileDialog.getOpenFileName(self, "Select File", line_edit.text(), filter_str)
        if path:
            line_edit.setText(path)

    def on_scheduler_changed(self, scheduler):
        """ジョブスケジューラ変更時"""
        self.slurm_group.setVisible(scheduler == "slurm")

    def load_config(self):
        """設定を読み込み"""
        if os.path.exists(self.DEFAULT_CONFIG_FILE):
            try:
                with open(self.DEFAULT_CONFIG_FILE, 'r') as f:
                    self.config = json.load(f)
            except:
                self.config = {}
        else:
            self.config = {}

    def get_config(self):
        """現在の設定を取得"""
        return {
            'ngs_base_dir': self.ngs_base_edit.text(),
            'results_dir': self.results_dir_edit.text(),
            'ref_genome': self.ref_genome_edit.text(),
            'vep_cache': self.vep_cache_edit.text(),
            'dbnsfp_db': self.dbnsfp_edit.text(),
            'spliceai_snv': self.spliceai_snv_edit.text(),
            'spliceai_indel': self.spliceai_indel_edit.text(),
            'hgmd_vcf': self.hgmd_edit.text(),
            'num_gpus': self.gpu_spin.value(),
            'vep_fork': self.vep_threads_spin.value(),
            'fastqc_threads': self.fastqc_threads_spin.value(),
            'cnvkit_threads': self.cnvkit_threads_spin.value(),
            'container_runtime': self.container_combo.currentText(),
            'pb_image': self.pb_image_edit.text(),
            'glnexus_image': self.glnexus_image_edit.text(),
            'docker_mount_paths': self.docker_mounts_edit.text(),
            'singularity_image_dir': self.singularity_dir_edit.text(),
            'conda_env_qc': self.conda_qc_edit.text(),
            'conda_env_vep': self.conda_vep_edit.text(),
            'conda_env_exomiser': self.conda_exomiser_edit.text(),
            'conda_env_cnvkit': self.conda_cnvkit_edit.text(),
            'conda_env_slivar': self.conda_slivar_edit.text(),
            'exomiser_dir': self.exomiser_dir_edit.text(),
            'exomiser_jar': self.exomiser_jar_edit.text(),
            'job_scheduler': self.scheduler_combo.currentText(),
            'slurm_partition': self.slurm_partition_edit.text(),
            'slurm_account': self.slurm_account_edit.text(),
            'slurm_time': self.slurm_time_edit.text(),
            'slurm_mem': self.slurm_mem_edit.text(),
        }

    def validate_config(self):
        """設定を検証"""
        config = self.get_config()
        errors = []
        warnings = []

        # リファレンスゲノム
        if config['ref_genome'] and not os.path.exists(config['ref_genome']):
            errors.append(f"Reference genome not found: {config['ref_genome']}")

        # VEP Cache
        if config['vep_cache'] and not os.path.exists(config['vep_cache']):
            warnings.append(f"VEP cache not found: {config['vep_cache']}")

        # コンテナ
        if config['container_runtime'] == 'docker':
            import shutil
            if not shutil.which('docker'):
                errors.append("Docker not found in PATH")

        if errors:
            QMessageBox.critical(self, "Validation Failed", "\n".join(errors))
        elif warnings:
            QMessageBox.warning(self, "Validation Warnings", "\n".join(warnings))
        else:
            QMessageBox.information(self, "Validation", "Configuration is valid!")

    def save_and_close(self):
        """設定を保存して閉じる"""
        config = self.get_config()
        try:
            os.makedirs(os.path.dirname(self.DEFAULT_CONFIG_FILE), exist_ok=True)
            with open(self.DEFAULT_CONFIG_FILE, 'w') as f:
                json.dump(config, f, indent=2)
            self.accept()
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to save config: {e}")

    def export_shell_script(self):
        """シェルスクリプトとしてエクスポート"""
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Shell Script",
            os.path.expanduser("~/NGS/scripts/portable/env_config.sh"),
            "Shell scripts (*.sh)"
        )
        if not path:
            return

        config = self.get_config()

        with open(path, 'w') as f:
            f.write("#!/bin/bash\n")
            f.write(f"# NGS Pipeline v4 Environment Configuration\n")
            f.write(f"# Generated from GUI\n\n")

            f.write(f'export NGS_BASE_DIR="{config["ngs_base_dir"]}"\n')
            f.write(f'export NGS_RESULTS_DIR="{config["results_dir"]}"\n')
            f.write(f'export REF_GENOME="{config["ref_genome"]}"\n')
            f.write(f'export VEP_CACHE="{config["vep_cache"]}"\n')
            f.write(f'export DBNSFP_DB="{config["dbnsfp_db"]}"\n')
            f.write(f'export SPLICEAI_SNV="{config["spliceai_snv"]}"\n')
            f.write(f'export SPLICEAI_INDEL="{config["spliceai_indel"]}"\n')
            f.write(f'export HGMD_VCF="{config["hgmd_vcf"]}"\n\n')

            f.write(f'export NUM_GPUS="{config["num_gpus"]}"\n')
            f.write(f'export VEP_FORK="{config["vep_fork"]}"\n')
            f.write(f'export FASTQC_THREADS="{config["fastqc_threads"]}"\n')
            f.write(f'export CNVKIT_THREADS="{config["cnvkit_threads"]}"\n\n')

            f.write(f'export CONTAINER_RUNTIME="{config["container_runtime"]}"\n')
            f.write(f'export PB_IMAGE="{config["pb_image"]}"\n')
            f.write(f'export GLNEXUS_IMAGE="{config["glnexus_image"]}"\n')
            f.write(f'export DOCKER_MOUNT_PATHS="{config["docker_mount_paths"]}"\n\n')

            f.write(f'export CONDA_ENV_QC="{config["conda_env_qc"]}"\n')
            f.write(f'export CONDA_ENV_VEP="{config["conda_env_vep"]}"\n')
            f.write(f'export CONDA_ENV_EXOMISER="{config["conda_env_exomiser"]}"\n')
            f.write(f'export CONDA_ENV_CNVKIT="{config["conda_env_cnvkit"]}"\n')
            f.write(f'export CONDA_ENV_SLIVAR="{config["conda_env_slivar"]}"\n\n')

            f.write(f'export EXOMISER_DIR="{config["exomiser_dir"]}"\n')
            f.write(f'export EXOMISER_JAR="{config["exomiser_jar"]}"\n\n')

            if config['job_scheduler'] != 'none':
                f.write(f'export JOB_SCHEDULER="{config["job_scheduler"]}"\n')
                if config['job_scheduler'] == 'slurm':
                    f.write(f'export SLURM_PARTITION="{config["slurm_partition"]}"\n')
                    f.write(f'export SLURM_ACCOUNT="{config["slurm_account"]}"\n')
                    f.write(f'export SLURM_TIME="{config["slurm_time"]}"\n')
                    f.write(f'export SLURM_MEM="{config["slurm_mem"]}"\n')

            f.write('\necho "Environment loaded from $0"\n')

        os.chmod(path, 0o755)
        QMessageBox.information(self, "Exported", f"Configuration exported to:\n{path}")


if __name__ == "__main__":
    from PyQt5.QtWidgets import QApplication
    import sys

    app = QApplication(sys.argv)
    dialog = EnvironmentSettingsDialog()
    dialog.show()
    sys.exit(app.exec_())
