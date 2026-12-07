# NGS V6 パイプライン 全体構成

---

## 1. パイプライン概要

| 項目 | Trio | Singleton |
|------|------|-----------|
| スクリプト | `run_trio_pipeline_v6_optimized.sh` | `run_singleton_pipeline_v6_optimized.sh` |
| 規模 | ~6,365行 | ~4,876行 |
| ステップ数 | 23 | 20 |
| 設定フラグ | 100+ | 同等 |
| 入力 | Proband + Father + Mother | 単一サンプル |

---

## 2. パイプラインステージ

### Trio パイプライン（23ステップ）

| Step | 内容 | デフォルト | カテゴリ |
|------|------|-----------|---------|
| 1a | **FastQC** (raw FASTQ) | ON | QC |
| 1b | **fastp** アダプター除去・品質フィルタ | ON | QC |
| 1c | **FastQC** (clean FASTQ) | ON | QC |
| 2 | **Parabricks fq2bam** GPU加速アライメント (BWA-MEM + sort + markdup) | ON | アライメント |
| 3-DV | **DeepVariant** gVCF作成（各サンプル） | ON | Variant Calling |
| 3-GATK | **GATK HaplotypeCaller** gVCF作成（各サンプル） | ON | Variant Calling |
| 4-DV | **GLnexus** Joint Calling (Trio統合VCF) | ON | Joint Genotyping |
| 4-GATK | **GATK CombineGVCFs + GenotypeGVCFs** (Trio統合VCF) | ON | Joint Genotyping |
| 5 | **Quality Filter** (DP≥10, GQ≥20) | ON | フィルタリング |
| 6 | **VEP アノテーション** (dbNSFP, SpliceAI, HGMD, G2P, ClinVar) | ON | アノテーション |
| 7 | **AF フィルタ** (gnomAD ≤1%, ToMMo) | ON | フィルタリング |
| 8 | **Slivar 遺伝形式解析** (de novo, compound het, hom rec, X-linked) | ON | Trio専用 |
| 9 | **Exomiser** HPOベース優先順位付け | ON | Trio専用 |
| 10 | **CNVkit** コピー数変異検出 | ON | CNV |
| 11 | **MultiQC** 統合QCレポート | ON | QC |
| 12 | **GATK gCNV** 高精度CNV | ON | CNV |
| 12a | **ClinCNV** 臨床向けCNV | OFF | CNV |
| 12b | **Excavator2** WES特化CNV | OFF | CNV |
| 13 | **ExpansionHunter** STR/タンデムリピート伸長検出 | ON | リピート |
| 14 | **Mosaic検出** 低VAFモザイク変異 | OFF | 特殊解析 |
| 15 | **mtDNA解析** ミトコンドリア変異 | OFF | 特殊解析 |
| 16 | **Manta** 構造変異検出 (Illumina公式) | ON | SV |
| 17 | **Delly** DEL/DUP/INV/TRA検出 | ON | SV |
| 18 | **Smoove** Lumpy-based SV検出 | ON | SV |
| 19 | **SURVIVOR** SV統合コンセンサス | ON | SV |
| 20 | **WhatsHap** ハプロタイプフェージング | ON | フェージング |
| 21 | **MEGAnE** モバイルエレメント挿入検出 | ON | ME |
| 22 | **PromoterAI** プロモーター変異影響予測 | OFF | 発現予測 |
| 23 | **Kinship解析** KING + PLINK IBD + 性別検証 | ON | 家系QC |

### Singleton パイプライン（20ステップ）

Trioとの主な違い:
- **Step 8 (Slivar)** なし - 遺伝形式解析は家系が必要
- **Step 9 (Exomiser)** デフォルトOFF
- **Step 23 (Kinship)** なし
- Joint CallingはDeepVariant + GATK VCFのマージ

| Step | 内容 | デフォルト |
|------|------|-----------|
| 1 | QC (FastQC + fastp) | ON |
| 2 | アライメント (Parabricks) | ON |
| 3 | Variant Calling (DV + GATK並列) | ON |
| 4-7 | VCFマージ → フィルタ → VEP → AFフィルタ | ON |
| 8 | CNVkit | ON |
| 9 | MultiQC | ON |
| 10 | GATK gCNV | ON |
| 10a-b | ClinCNV / Excavator2 | OFF |
| 11 | ExpansionHunter | ON |
| 12 | Mosaic検出 | OFF |
| 13 | mtDNA解析 | OFF |
| 14 | Manta | ON |
| 15 | Delly | ON |
| 16 | Smoove | ON |
| 17 | SURVIVOR | ON |
| 18 | WhatsHap | ON |
| 19 | MEGAnE | ON |
| 20 | PromoterAI | OFF |

---

## 3. フラグ一覧

### 3.1 パイプライン制御

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `SKIP_STEPS` | - | スキップするステップ番号（カンマ区切り） |
| `RESUME_FROM` | - | 指定ステップから再開 |
| `DRY_RUN` | false | テスト実行（実行なし） |
| `INPUT_TYPE` | fastq | 入力形式: `fastq` / `bam` / `vcf` |
| `FAST_MODE` | false | 高速モード（一部プラグインスキップ） |
| `RUN_DEEPVARIANT` | true | DeepVariant実行 |
| `RUN_GATK` | true | GATK HaplotypeCaller実行 |

### 3.2 入力指定（BAM/VCF開始時）

| フラグ | 説明 |
|--------|------|
| `BAM_PROBAND` / `BAM_FATHER` / `BAM_MOTHER` | BAM入力パス |
| `VCF_PROBAND` / `VCF_FATHER` / `VCF_MOTHER` | VCF入力パス |
| `VCF_CALLER` | 使用Caller: `DeepVariant` / `GATK` / `両方` |

### 3.3 VEP アノテーション

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `VEP_ANNOTATION_PRESET` | STANDARD | `MINIMAL` / `STANDARD` / `COMPREHENSIVE` |
| `SKIP_SPLICEAI` | false | SpliceAIプラグインスキップ |
| `SKIP_DBNSFP` | false | dbNSFPプラグインスキップ |
| `SKIP_HGMD` | false | HGMDプラグインスキップ |
| `SKIP_G2P` | false | G2Pプラグインスキップ |
| `SKIP_CADD` | false | CADDプラグインスキップ |
| `SKIP_CLINVAR_VCF` | false | ClinVar VCFスキップ |

#### VEP プリセット比較

| プリセット | Variant Fields | Gene Fields | 所要時間 (WGS Trio) |
|-----------|---------------|-------------|---------------------|
| **MINIMAL** | 12 | 8 | ~15-20分 |
| **STANDARD** | 80 | 51 | ~30-45分 |
| **COMPREHENSIVE** | 501 | 149 | ~60-90分 |

### 3.4 解析モジュール ON/OFF

#### CNV解析

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `RUN_CNVKIT` | true | CNVkit (WES/WGS両対応) |
| `RUN_GATK_GCNV` | true | GATK germline CNV |
| `RUN_CLINCNV` | false | ClinCNV (臨床向け) |
| `RUN_EXCAVATOR2` | false | Excavator2 (WES特化) |
| `RUN_XHMM` | false | xHMM (WESコホート) |

#### SV解析

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `RUN_SV_ANALYSIS` | true | SV解析マスターフラグ |
| `RUN_MANTA` | true | Manta (Illumina公式、高精度) |
| `RUN_DELLY` | true | Delly (DEL/DUP/INV/TRA) |
| `RUN_SMOOVE` | true | Smoove (Lumpy wrapper、高速) |
| `RUN_SURVIVOR` | true | SURVIVOR (複数ツール結果統合) |
| `RUN_ANNOTSV` | true | AnnotSV (SV臨床アノテーション) |

#### リピート・ME解析

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `RUN_EXPANSION_HUNTER` | true | STR/リピート伸長検出 (ハンチントン病等) |
| `RUN_MEGANE` | true | モバイルエレメント挿入検出 |

#### フェージング・その他

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `RUN_WHATSHAP` | true | ハプロタイプフェージング |
| `RUN_MOSAIC` | false | モザイク変異検出 |
| `RUN_MTDNA` | false | ミトコンドリアDNA解析 |
| `RUN_PROMOTERAI` | false | プロモーター変異影響予測 |
| `RUN_KINSHIP_ANALYSIS` | true | 家系関係検証 (Trio only) |
| `RUN_EXOMISER` | true | Exomiser表現型解析 |

### 3.5 フィルタ閾値

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `MIN_DP` | 10 | 最小リード深度 |
| `GQ_STRICT` | 20 | Genotype Quality（厳格） |
| `GQ_LOOSE` | 10 | Genotype Quality（緩和） |
| `AF_GNOMAD_MAX` | 0.01 | 最大アレル頻度 (1%) |
| `SPLICEAI_THRESHOLD` | 0.5 | SpliceAI病的閾値 |
| `ALPHAMISSENSE_THRESHOLD` | 0.9 | AlphaMissense病的閾値 |
| `CADD_THRESHOLD` | 20 | CADD病的閾値 |

### 3.6 Excel出力

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `EXCEL_MODE` | standard | `minimal` / `standard` / `comprehensive` |
| `EXCEL_VEP_FULL` | true | VEP全結果Excel |
| `EXCEL_AF_FILTERED` | true | AF-filtered Excel |
| `EXCEL_SLIVAR` | true | Slivar結果Excel |
| `EXCEL_HIGH_IMPACT` | true | HIGH impact Excel |
| `EXCEL_CLINVAR_PLP` | true | ClinVar P/LP Excel |
| `EXCEL_HGMD_DM` | true | HGMD DM Excel |
| `EXCEL_ROW_HIGHLIGHT` | true | 病的変異の行色分け |

### 3.7 パフォーマンス

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `PARALLEL_SAMPLES` | true | サンプル並列処理 |
| `USE_PIGZ` | true | pigz高速圧縮 |
| `USE_VEP_RAMDISK` | true | VEPキャッシュをRAMディスクに展開 |
| `SKIP_GZIP_VERIFY` | false | gzip整合性チェックスキップ |

---

## 4. ハードウェア自動検出

パイプライン起動時にシステムリソースを自動検出し、各ツールのスレッド数・バッファサイズを最適化する。

### CPU配分

| ツール | 配分率 | 特性 |
|--------|--------|------|
| FastQC | 67% | I/O intensive |
| fastp | 50% | CPU intensive |
| CNVkit | 50% | CPU intensive |
| bgzip | 50% | 圧縮処理 |
| bcftools | 33% | メモリ intensive |
| samtools | 33% | メモリ intensive |
| GATK | 50% | CPU intensive |
| VEP fork | RAM依存 | 12-20 fork (高RAMシステム) |
| VEP buffer | RAM依存 | 3,000-15,000 variants |

### GPU VRAM別設定

| VRAM | モード | BWA_NSTREAMS | BATCH_SIZE |
|------|--------|-------------|------------|
| 20GB+ | 高速 | 2 | 64 |
| 12-19GB | 標準 | 2 | 32 |
| 8-11GB | 低メモリ | 1 | 16 |
| <8GB | 最小 | 1 | 8 |

---

## 5. GUI 構成

### 5.1 ファイル一覧

```
scripts/gui/
├── ngs_pipeline_gui.py          # メインGUI（Trio/Singleton統合）
├── trio_pipeline_gui.py         # Trio専用GUI（パイプライン説明付き）
├── pipeline_settings_gui.py     # 詳細設定・プリセット管理
├── ped_creator_gui.py           # PEDファイル生成ツール
├── igv_launcher.py              # IGV可視化起動
├── result_summary_gui.py        # 結果サマリー表示
├── cnv_analysis_gui.py          # CNV専用解析GUI
├── sv_analysis_gui.py           # SV専用解析GUI
├── repeat_me_gui.py             # リピート/ME解析GUI
├── family_analysis_gui.py       # 家系解析ツール
├── ngs_tools_gui.py             # ユーティリティ集
├── ngs_launcher.py              # パイプラインランチャー
└── env_settings_dialog.py       # 環境設定ダイアログ
```

### 5.2 メインGUI: ngs_pipeline_gui.py

- **Trio / Singleton モード切替**
- パイプラインフロー可視化ダイアログ
- 詳細設定統合 (pipeline_settings_gui)
- IGV起動統合
- PEDファイル作成統合
- リアルタイム解析モニタリング

### 5.3 Trio GUI: trio_pipeline_gui.py

**入力項目:**
- サンプルID（FASTQ名から自動抽出）
- FASTQファイルパス（R2自動検出）
- 出力ディレクトリ
- PEDファイルパス
- HPO用語（カンマ区切り）
- Variant Caller選択（DeepVariant / GATK / Both）
- VEPアノテーションプリセット
- 再開ステップ

**説明タブ:**
1. Overview - パイプライン機能とシステム要件
2. Pipeline Flow - ステップ別フロー図
3. Variant Calling - DeepVariant vs GATK比較
4. Annotation - VEPプラグインとデータベース
5. Filter Settings - 品質・病原性フィルタ閾値
6. Analysis Modules - CNV, SV, ME等の詳細
7. Output Files - ディレクトリ構造と出力形式

### 5.4 詳細設定GUI: pipeline_settings_gui.py

#### プリセット

| プリセット | Caller | VEP | CNV/SV/ME | 所要時間 | 出力サイズ |
|-----------|--------|-----|-----------|---------|-----------|
| **MINIMAL** | DV only | 12+8 fields | 全OFF | ~15-20分 | ~500MB |
| **STANDARD** (推奨) | DV + GATK | 80+51 fields | CNVkit, Manta, Delly, Smoove, WhatsHap | ~30-45分 | ~2GB |
| **COMPREHENSIVE** | DV + GATK | 501+149 fields | 全モジュールON | ~60-90分 | ~5GB |
| **CUSTOM** | ユーザー定義 | ユーザー定義 | ユーザー定義 | - | - |

#### 設定タブ

1. **CNV Analysis** - CNVkit / GATK gCNV / ClinCNV / Excavator2 トグル
2. **SV Analysis** - Manta / Delly / Smoove / SURVIVOR トグル
3. **Repeat & ME** - ExpansionHunter / MEGAnE トグル
4. **Expression** - PromoterAI トグル
5. **Family QC** - Kinship Analysis トグル
6. **VEP Settings** - プリセット選択、各プラグイントグル
7. **Filter Settings** - 各種閾値、パース方法、AF列選択
8. **Excel Output** - 出力モード、各シートトグル

### 5.5 GUI → パイプライン連携

```
GUI操作
  ↓
Config TSVファイル生成 (サンプルパス・メタデータ)
  ↓
環境変数セット (GUI_CNV_ENABLE_CNVKIT → RUN_CNVKIT 等)
  ↓
bash スクリプト実行 (run_trio/singleton_pipeline_v6_optimized.sh)
  ↓
GUI_MODE=true で進捗ファイル出力
  ↓
GUIがJSON進捗ファイルを監視・表示
```

**GUI専用環境変数:**
| GUI変数 | パイプライン変数 |
|---------|-----------------|
| `GUI_CNV_ENABLE_CNVKIT` | `RUN_CNVKIT` |
| `GUI_SV_ENABLE_MANTA` | `RUN_MANTA` |
| `GUI_REPEAT_ENABLE_MEGANE` | `RUN_MEGANE` |
| `GUI_EXPR_ENABLE_PROMOTERAI` | `RUN_PROMOTERAI` |
| `GUI_QC_ENABLE_KINSHIP` | `RUN_KINSHIP_ANALYSIS` |
| `GUI_MODE` | GUI用ログ出力有効化 |
| `GUI_PROGRESS_FILE` | JSON進捗ファイルパス |
| `GUI_LOG_FILE` | 構造化ログファイルパス |

---

## 6. 主要パス

| 項目 | パス |
|------|------|
| Trioスクリプト | `/home/user/NGS/scripts/run_trio_pipeline_v6_optimized.sh` |
| Singletonスクリプト | `/home/user/NGS/scripts/run_singleton_pipeline_v6_optimized.sh` |
| GUIディレクトリ | `/home/user/NGS/scripts/gui/` |
| リファレンスゲノム | `/data/extradrive3/reference/genome/GRCh38/` |
| 結果出力先 | `/data/extradrive2/results/` |
| Exomiser | `/home/user/tools/exomiser/exomiser-cli-14.0.2` |

---

## 7. リファレンスゲノムのバリエーション

### 7.1 GRCh38 (hg38) バリエーション

GRCh38には複数のバリエーションが存在します：

| バリエーション | 説明 | 用途 |
|--------------|------|------|
| **標準GRCh38** | `Homo_sapiens_assembly38.fasta` | 基本的なリファレンスゲノム（alt contig + decoy含む） |
| **GRCh38 no_alt_analysis_set** | alt contig除外版 | シンプルな解析用（alt contigが不要な場合） |
| **GRCh38 + decoy** | デコイ配列追加版 | unmappedリード吸収用（EBウイルス等のウイルスデコイ含む） |
| **GRCh38 + HLA + decoy** | HLA + ウイルスデコイ追加版 | HLA多型解析やウイルス配列除去が必要な場合 |

#### デコイ配列について
- **目的**: 非ヒト配列（ウイルス、細菌等）のリードを吸収し、誤マッピングを防ぐ
- **EBウイルス（EBV）**: RefSeq NC_007605.1 / GenBank AJ507799.2 が含まれる
- **デコイ配列**: `chrUn_JTFH*` として含まれる
- **推奨**: 通常の解析ではdecoy含む版を使用（マッピング率向上）

#### 入手先
- Broad Institute: `gs://genomics-public-data/resources/broad/hg38/v0/`
- 1000 Genomes Project: `ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/`
- Sanger Institute: `ftp://ftp.sanger.ac.uk/pub/cancer/dockstore/human/GRCh38_hla_decoy_ebv/`

### 7.2 T2T-CHM13 バリエーション

T2T（Telomere-to-Telomere）は完全なヒトゲノム配列です：

| バージョン | リリース | 特徴 |
|----------|---------|------|
| **T2T-CHM13 v1.0** | 2022年3月 | 最初のギャップレスヒトゲノム（3.055 Gbp） |
| **T2T-CHM13 v2.0** | 2022年4月 | 改善版（構造エラー修正、遺伝子予測改善） |

#### T2T-CHM13の特徴
- **完全性**: 全24染色体がギャップレス
- **追加配列**: GRCh38に比べて約200Mb（8%）の新規配列を追加
- **セントロメア**: 完全なセントロメア配列を含む
- **出典**: CHM13hTERT細胞株（完全なハプロイド）

#### 注意点
- **アノテーションデータベース**: GRCh38座標のものが多いため、liftoverが必要
- **ツール互換性**: 一部のツールはT2Tに対応していない場合がある
- **臨床応用**: 現時点ではGRCh38が標準的

#### 入手先
- NCBI: `GCF_009914755.1` (v2.0)
- UCSC Genome Browser: T2T-CHM13v2.0
- T2T Consortium: https://github.com/marbl/CHM13

### 7.3 座標変換ツール: CrossMap

異なるリファレンスゲノム間で座標を変換するためのツールです。

#### CrossMapとは

**CrossMap**は、異なるゲノムアセンブリ間でVCF、BED、GFF、SAM/BAMなどのファイルの座標を変換するPythonツールです。UCSCのliftOverツールの代替として開発されました。

#### 主な機能

| 機能 | 説明 |
|------|------|
| **VCF変換** | バリアントコールファイル（VCF）の座標を変換 |
| **BED変換** | ゲノム領域（BED）の座標を変換 |
| **GFF変換** | アノテーションファイル（GFF/GTF）の座標を変換 |
| **BAM変換** | アライメントファイル（BAM）の座標を変換 |

#### 使用例

```bash
# VCFファイルの座標変換（GRCh37 → GRCh38）
CrossMap vcf hg19ToHg38.over.chain.gz \
  input_grch37.vcf.gz \
  GRCh38.fasta \
  output_grch38.vcf

# BEDファイルの座標変換
CrossMap bed hg19ToHg38.over.chain.gz \
  input_grch37.bed \
  output_grch38.bed
```

#### チェインファイル（Chain File）

CrossMapは**チェインファイル**（`.chain`）を使用して座標変換を行います。チェインファイルは、2つのゲノムアセンブリ間の対応関係を記述したファイルです。

| 変換 | チェインファイル | 入手先 |
|------|----------------|--------|
| GRCh37 → GRCh38 | `hg19ToHg38.over.chain.gz` | UCSC Genome Browser |
| GRCh38 → GRCh37 | `hg38ToHg19.over.chain.gz` | UCSC Genome Browser |
| T2T-CHM13 → GRCh38 | `hs1ToHg38.over.chain.gz` | UCSC Genome Browser |
| GRCh38 → T2T-CHM13 | `hg38ToHs1.over.chain.gz` | UCSC Genome Browser |

#### 注意点

- **変換できない座標**: 新しいアセンブリに存在しない領域は変換されず、`unmapped`ファイルに記録されます
- **複数座標への分割**: 1つの座標が複数の座標に分割される場合があります（特に構造変異）
- **精度**: 単一塩基のSNVは高精度ですが、大きなindelや構造変異は精度が低下する可能性があります
- **JG3.0**: JG3.0 ↔ GRCh38のチェインファイルはjMorpから提供される場合がありますが、公開されていない場合もあります

#### インストール

```bash
# Conda経由（推奨）
conda install -c bioconda crossmap

# pip経由
pip install CrossMap
```

#### プロジェクト内での使用

本プロジェクトでは、異なるリファレンスゲノム間の比較解析において、CrossMapを使用してVCFファイルをGRCh38座標に統一しています（`project/scripts/07_cross_reference_comparison.sh`参照）。

---

## 8. Conda環境

| 環境名 | 用途 |
|--------|------|
| `vep115` | VEP, pysam, Excel生成 |
| `slivar_env` | Slivar遺伝形式解析 |
| `cnvkit_py38` | CNVkit |
| `exomiser` | Exomiser (Java 17) |

---

*最終更新: 2026-02-10*
