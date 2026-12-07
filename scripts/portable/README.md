# NGS Pipeline v4 - Portable Setup Guide

## 概要

NGS Pipeline v4を他の環境（ワークステーション、クラスター等）に移植するためのガイドです。

## クイックスタート

### 1. ファイルのコピー

必要なファイルを新しい環境にコピーします：

```bash
# 全体をコピー
scp -r /home/user/NGS/scripts user@new-server:~/NGS/scripts

# または最小限のファイル
scp /home/user/NGS/scripts/run_trio_pipeline_v4.sh user@new-server:~/NGS/scripts/
scp /home/user/NGS/scripts/run_singleton_pipeline_v4.sh user@new-server:~/NGS/scripts/
scp -r /home/user/NGS/scripts/gui user@new-server:~/NGS/scripts/
scp -r /home/user/NGS/scripts/portable user@new-server:~/NGS/scripts/
```

### 2. セットアップスクリプト実行

```bash
cd ~/NGS/scripts/portable
chmod +x setup.sh
./setup.sh
```

対話的に環境設定を行います。

### 3. 環境設定の読み込み

```bash
source ~/NGS/scripts/portable/env_config.sh
```

### 4. GUI起動

```bash
~/NGS/scripts/gui/launch_ngs_gui.sh
```

---

## 詳細設定

### 環境設定ファイル

`env_config.sh` または `~/.ngs_pipeline_config.json` で設定を管理します。

#### 主要な設定項目

| カテゴリ | 変数名 | 説明 |
|---------|--------|------|
| パス | `NGS_BASE_DIR` | パイプラインのベースディレクトリ |
| パス | `REF_GENOME` | リファレンスゲノム (FASTA) |
| パス | `VEP_CACHE` | VEPキャッシュディレクトリ |
| パス | `DBNSFP_DB` | dbNSFPデータベース |
| リソース | `NUM_GPUS` | 使用するGPU数 |
| リソース | `NUM_CPUS` | CPU数（0=自動検出） |
| リソース | `MEMORY_GB` | メモリ（GB、0=自動検出） |
| リソース | `VEP_FORK` | VEP並列数 |
| コンテナ | `CONTAINER_RUNTIME` | docker / singularity / none |
| コンテナ | `PB_IMAGE` | Parabricks Dockerイメージ |
| スケジューラ | `JOB_SCHEDULER` | none / slurm / pbs / sge |

### リファレンスデータ

必要なリファレンスデータ：

```
~/NGS/work/
├── reference/
│   ├── resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
│   ├── resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta.fai
│   ├── resources_broad_hg38_v0_Homo_sapiens_assembly38.dict
│   └── Homo_sapiens_assembly38.dbsnp138.vcf
├── spliceai/
│   ├── spliceai_scores.raw.snv.hg38.vcf.gz
│   └── spliceai_scores.raw.indel.hg38.vcf.gz
└── slivar/
    ├── gnomad.hg38.genomes.v3.zip
    └── slivar-functions.js
```

#### ダウンロード元

- **hg38 Reference**: [Broad GATK Resource Bundle](https://console.cloud.google.com/storage/browser/genomics-public-data/resources/broad/hg38/v0)
- **VEP Cache**: `vep_install -a cf -s homo_sapiens -y GRCh38`
- **SpliceAI**: [Illumina/SpliceAI](https://github.com/Illumina/SpliceAI)
- **Slivar**: [brentp/slivar](https://github.com/brentp/slivar)

---

## クラスター環境

### SLURM

```bash
# 環境設定
export JOB_SCHEDULER="slurm"
export SLURM_PARTITION="gpu"
export SLURM_ACCOUNT="your_account"
export SLURM_TIME="24:00:00"
export SLURM_MEM="64G"
export SLURM_GPUS="1"

# 実行
./portable/run_pipeline_wrapper.sh trio config.txt
```

### PBS/Torque

```bash
export JOB_SCHEDULER="pbs"
./portable/run_pipeline_wrapper.sh trio config.txt
```

### Singularity（クラスター環境向け）

Dockerの代わりにSingularityを使用する場合：

```bash
# イメージ変換
export SINGULARITY_IMAGE_DIR=~/singularity_images
mkdir -p $SINGULARITY_IMAGE_DIR

singularity pull $SINGULARITY_IMAGE_DIR/parabricks_4.6.0-1.sif \
    docker://nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1

# 環境設定
export CONTAINER_RUNTIME="singularity"
```

---

## 依存関係

### 必須

- Python 3.9+
- Conda (Miniconda/Anaconda)
- Docker または Singularity
- NVIDIA GPU + CUDA (GPU加速用)

### Conda環境

```bash
# QC環境
conda create -n wes python=3.9 fastqc fastp multiqc samtools bcftools -c bioconda -c conda-forge

# VEP環境
conda create -n vep_clean python=3.9 ensembl-vep -c bioconda -c conda-forge

# CNVkit環境
conda create -n cnvkit python=3.9 cnvkit -c bioconda -c conda-forge

# Slivar環境
conda create -n slivar_env python=3.9 slivar -c bioconda -c conda-forge
```

### GUI用

```bash
pip install PyQt5
```

---

## トラブルシューティング

### GPUが検出されない

```bash
# NVIDIAドライバ確認
nvidia-smi

# CUDAツールキット確認
nvcc --version
```

### Dockerエラー

```bash
# Dockerデーモン確認
sudo systemctl status docker

# GPU対応Docker確認
docker run --rm --gpus all nvidia/cuda:11.0-base nvidia-smi
```

### パス関連エラー

```bash
# 環境設定確認
source ~/NGS/scripts/portable/env_config.sh
echo $REF_GENOME
ls -la $REF_GENOME
```

---

## ファイル構成

```
~/NGS/scripts/
├── run_trio_pipeline_v4.sh        # Trioパイプライン
├── run_singleton_pipeline_v4.sh   # Singletonパイプライン
├── gui/
│   ├── ngs_pipeline_gui.py        # 統合GUI
│   ├── env_settings_dialog.py     # 環境設定ダイアログ
│   └── launch_ngs_gui.sh          # GUI起動スクリプト
└── portable/
    ├── env_config.template.sh     # 環境設定テンプレート
    ├── env_config.sh              # 環境設定（生成される）
    ├── setup.sh                   # セットアップスクリプト
    ├── run_pipeline_wrapper.sh    # パイプラインラッパー
    ├── pipeline_env_loader.sh     # 環境ローダー
    └── README.md                  # このファイル
```

---

## サポート

問題が発生した場合：

1. `./setup.sh --check` で依存関係を確認
2. `source env_config.sh && validate_config` で設定を検証
3. ログファイル (`~/NGS/logs/`) を確認

