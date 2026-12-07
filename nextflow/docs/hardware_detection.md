# Hardware Detection & Auto-Configuration

## 概要

`detect_hardware.sh` は、パイプラインを実行するPCのハードウェア（CPU、メモリ、GPU、ディスク）を自動検出し、最適な解析パラメータを提案・生成するツールです。

新しいPCにパイプラインをセットアップする際、手動でリソース設定を調整する必要がなくなります。

## クイックスタート

```bash
# 1. リポジトリをクローン
git clone git@github.com:<user>/ngs-pipeline.git
cd ngs-pipeline/nextflow

# 2. ハードウェアを検出して推奨設定を表示
./bin/detect_hardware.sh

# 3. 推奨設定で conf/local.config を自動生成
./bin/detect_hardware.sh --generate

# 4. パイプラインを実行
nextflow run main.nf -profile conda,local --input samples.csv
```

## コマンド

### 推奨設定の表示

```bash
./bin/detect_hardware.sh
```

出力例:
```
===============================================================================
  NGS Pipeline - Hardware Detection Report
===============================================================================

  [Hardware Detected]
    CPU          : Intel(R) Core(TM) Ultra 9 275HX
    CPU Cores    : 24
    Memory       : 188 GB
    GPU          : true (NVIDIA GeForce RTX 5090 Laptop GPU, 24463 MB VRAM)
    Best Disk    : /data/extradrive1 (2053 GB available)

  [Recommended Settings]  tier: high — Full pipeline (全解析有効)
    max_cpus     : 19
    max_memory   : 159.GB
    vep_fork     : 11
    vep_buffer   : 15000
    use_gpu_gatk : true
    ...
===============================================================================
```

### local.config の自動生成

```bash
./bin/detect_hardware.sh --generate
```

`conf/local.config` が生成（または上書き）されます。以降は `-profile local` で自動適用されます。

### JSON出力（GUI・スクリプト連携用）

```bash
./bin/detect_hardware.sh --json
```

```json
{
  "hardware": {
    "cpu_cores": 24,
    "cpu_model": "Intel(R) Core(TM) Ultra 9 275HX",
    "memory_gb": 188,
    "gpu_available": true,
    "gpu_name": "NVIDIA GeForce RTX 5090 Laptop GPU",
    "gpu_memory_mb": 24463,
    "best_disk_path": "/data/extradrive1",
    "best_disk_avail_gb": 2053
  },
  "recommended": {
    "tier": "high",
    "max_cpus": 19,
    "max_memory_gb": 159,
    "vep_fork": 11,
    "vep_buffer_size": 15000,
    "use_gpu_gatk": true,
    "run_promoterai": true,
    "run_sv_analysis": true,
    "run_megane": true,
    "run_expansion_hunter": true,
    "run_mosaic": true,
    "run_mtdna": true,
    "work_dir": "/data/extradrive1/nextflow_work"
  }
}
```

## パフォーマンスティア

PCのスペックに応じて4段階のティアに自動分類し、有効にする解析を決定します。

| ティア | CPU要件 | メモリ要件 | 有効な解析 |
|--------|---------|-----------|-----------|
| **high** | 16+ cores | 96+ GB | 全解析 (SV, CNV, Repeat, ME, Mosaic, mtDNA, PromoterAI) |
| **medium** | 8+ cores | 32+ GB | 主要解析 (MEGAnE以外) |
| **low** | 4+ cores | 16+ GB | 軽量解析 (VEP + Slivar + Exomiser + mtDNA) |
| **minimal** | 2+ cores | 8+ GB | VEPアノテーションのみ |

### リソース配分ルール

| パラメータ | 計算方法 | 理由 |
|-----------|---------|------|
| max_cpus | 全コアの80% | OS・バックグラウンド処理用に20%確保 |
| max_memory | 全メモリの85% | OS・バッファキャッシュ用に15%確保 |
| vep_fork | max_cpusの60% | VEPの各forkがメモリを消費するため |
| vep_buffer_size | ティアに応じて 2000〜15000 | メモリに合わせてバッチサイズ調整 |

### GPU自動判定

| VRAM | 設定 |
|------|------|
| 8 GB以上 | `use_gpu_gatk = true` — Parabricks GPU HaplotypeCaller を使用 |
| 12 GB以上 | `run_promoterai = true` — GPU必須のPromoterAI解析も有効化 |
| GPU無し / 8 GB未満 | CPU版に自動フォールバック |

### ディスク選択

利用可能な全マウントポイントをスキャンし、最も空き容量の大きいディスクを `workDir` に選択します。WGS解析には200GB以上の空き容量が推奨されます。

## 手動オーバーライド

自動生成された設定をコマンドラインで上書きできます:

```bash
# 自動設定をベースに、CPUだけ制限
nextflow run main.nf -profile conda,local --max_cpus 8

# GPU無効化
nextflow run main.nf -profile conda,local --use_gpu_gatk false

# 複数パラメータを上書き
nextflow run main.nf -profile conda,local \
    --max_cpus 8 --max_memory '32.GB' --vep_fork 4
```

## GUIからの利用

GUIの「リソース設定」タブで「ハードウェア自動検出」ボタンをクリックすると、検出結果に基づいてフォームの値が自動設定されます。各値は検出後に手動で調整も可能です。

## トラブルシューティング

| 症状 | 原因 | 対処 |
|------|------|------|
| GPU: false と表示される | nvidia-smi が見つからない | NVIDIAドライバをインストール |
| Memory が実際より少ない | WSL2 のメモリ制限 | `.wslconfig` で `memory` を増やす |
| Best Disk の空き容量が少ない | 外付けドライブ未マウント | マウント後に再実行 |
| tier: minimal になってしまう | スペック不足 | `--generate` 後に `conf/local.config` を手動編集 |
