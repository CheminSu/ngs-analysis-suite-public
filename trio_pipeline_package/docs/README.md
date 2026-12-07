# Trio Analysis Pipeline

WES/WGS トリオ解析パイプライン（Conda/Singularity対応）

## 機能

- **QC**: FastQC, fastp, MultiQC
- **アライメント**: BWA-MEM2 + Parabricks GPU対応
- **バリアントコール**: DeepVariant (Parabricks deepvariant_germline)
- **VCFマージ**: GLnexus
- **アノテーション**: VEP + dbNSFP + SpliceAI
- **フェージング**: WhatsHap
- **CNV解析**: CNVkit, EXCAVATOR2
- **SV検出**: Manta, Delly, Smoove, SURVIVOR
- **リピート/ME解析**: RepeatMasker, MEGAnE
- **優先順位付け**: Exomiser

## インストール方法

### 方法1: Conda環境

```bash
# 1. Conda環境を作成
cd trio_pipeline_package
conda env create -f conda/environment.yml

# 2. 環境をアクティベート
conda activate trio_analysis

# 3. 追加ツールをインストール (GATK, Exomiser等)
bash conda/install_additional_tools.sh ~/tools
source ~/tools/tool_paths.sh
```

### 方法2: Singularityコンテナ

```bash
# 1. コンテナをビルド
cd trio_pipeline_package/singularity
sudo singularity build trio_analysis.sif trio_analysis.def

# 2. Parabricks用イメージをプル（オプション）
singularity pull parabricks.sif docker://nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1
```

## 使用方法

### 1. 設定ファイルを作成

```bash
cp config/trio_config_template.tsv my_trio_config.tsv
# 編集してパスを設定
nano my_trio_config.tsv
```

設定ファイル形式（TSV）:
```
PROBAND_ID    sample_child    /path/to/child_R1.fq.gz    /path/to/child_R2.fq.gz
FATHER_ID     sample_father   /path/to/father_R1.fq.gz   /path/to/father_R2.fq.gz
MOTHER_ID     sample_mother   /path/to/mother_R1.fq.gz   /path/to/mother_R2.fq.gz
OUTPUT_DIR    /path/to/output
REFERENCE     /path/to/hg38.fasta
VEP_CACHE     /path/to/vep_cache
PED_FILE      /path/to/pedigree.ped
HPO_TERMS     HP:0001250,HP:0001263
```

### 2. PEDファイルを作成

```
# ファミリーID  個人ID  父ID  母ID  性別(1=男,2=女)  罹患(1=非罹患,2=罹患)
FAM001  sample_child   sample_father  sample_mother  1  2
FAM001  sample_father  0              0              1  1
FAM001  sample_mother  0              0              2  1
```

### 3. パイプライン実行

#### Conda環境で実行
```bash
conda activate trio_analysis
bash scripts/run_trio_pipeline_portable.sh my_trio_config.tsv --runtime conda --gpu-variant
```

#### Singularityで実行
```bash
bash scripts/run_trio_pipeline_portable.sh my_trio_config.tsv \
    --runtime singularity \
    --container singularity/trio_analysis.sif \
    --gpu-variant
```

### オプション

```bash
--runtime RUNTIME    # conda, singularity, docker (default: conda)
--container PATH     # Singularity SIFファイルのパス
--threads N          # スレッド数 (default: 32)
--gpu-variant        # GPU (Parabricks) でバリアントコール
--skip-sv            # SV解析をスキップ
--skip-cnv           # CNV解析をスキップ
--skip-repeat        # リピート/ME解析をスキップ
--dry-run            # コマンドを表示するだけで実行しない
```

## 必要なリファレンスデータ

### 必須
- リファレンスゲノム (hg38/GRCh38 FASTA + index)
- VEPキャッシュ

### 推奨
- dbNSFP (REVEL, CADD, AlphaMissense等)
- SpliceAI precomputed scores
- Exomiser データ (hg38)

### ダウンロード例

```bash
# VEPキャッシュ
cd ~/.vep
curl -O https://ftp.ensembl.org/pub/release-112/variation/indexed_vep_cache/homo_sapiens_vep_112_GRCh38.tar.gz
tar xzf homo_sapiens_vep_112_GRCh38.tar.gz

# Exomiserデータ
cd /path/to/exomiser/data
wget https://data.monarchinitiative.org/exomiser/latest/2402_hg38.zip
unzip 2402_hg38.zip
```

## 出力ファイル

```
output_dir/
├── fastp/              # QC後のFASTQ + レポート
├── bam/                # アライメントBAM
├── gvcf/               # 個別gVCF
├── merged/             # マージ・フィルター済みVCF
│   ├── trio_merged.vcf.gz
│   └── trio_filtered.vcf.gz
├── vep/                # VEPアノテーション済みVCF
│   └── trio_vep.vcf.gz
├── sv/                 # 構造変異
│   └── manta/
├── cnv/                # コピー数変異
│   └── cnvkit/
├── repeat/             # リピート解析
├── exomiser/           # Exomiser結果
│   ├── *_exomiser.html
│   ├── *_exomiser.genes.tsv
│   └── *_exomiser.variants.tsv
├── qc/                 # QCレポート
└── logs/               # ログファイル
```

## トラブルシューティング

### GPUが認識されない
```bash
# NVIDIAドライバを確認
nvidia-smi

# Docker GPUテスト
docker run --rm --gpus all nvidia/cuda:11.0-base nvidia-smi

# Singularity GPUテスト
singularity exec --nv docker://nvidia/cuda:11.0-base nvidia-smi
```

### Parabricksライセンス
Parabricksは商用ライセンスが必要です。アカデミック利用は無料です。

### メモリ不足
```bash
# スレッド数を減らす
--threads 16

# Javaヒープを調整（Exomiser用）
export JAVA_OPTS="-Xmx16g"
```

## ライセンス

各ツールのライセンスに従います。

## バージョン情報

- Pipeline: 1.0.0
- GATK: 4.6.1.0
- DeepVariant: 1.9.0
- Parabricks: 4.6.0-1
- VEP: 112
- Exomiser: 14.0.2
