# NGS Pipeline v6 - CLIリファレンス

## 使い方

```bash
# Trio解析
./scripts/run_trio_pipeline_v6_optimized.sh <config_file>

# Singleton解析
./scripts/run_singleton_pipeline_v6_optimized.sh <config_file>
```

## 設定ファイル形式

### Trio Config (TSV)

```
PROBAND_ID	<proband_id>	<R1.fastq.gz>	<R2.fastq.gz>
FATHER_ID	<father_id>	<R1.fastq.gz>	<R2.fastq.gz>
MOTHER_ID	<mother_id>	<R1.fastq.gz>	<R2.fastq.gz>
OUTPUT_DIR	<output_directory>
PED_FILE	<path_to_ped_file>
HPO_TERMS	HP:0001250,HP:0001263
PROBAND_SEX	M
```

### Singleton Config (TSV)

```
SAMPLE_ID	<sample_id>	<R1.fastq.gz>	<R2.fastq.gz>
OUTPUT_DIR	<output_directory>
HPO_TERMS	HP:0001249,HP:0000252
```

---

## ステップ一覧

### Trioパイプライン（23ステップ）

| # | ステップ | デフォルト | 説明 |
|---|---------|-----------|------|
| 1a | FastQC (raw) | ON | 生FASTQの品質管理 |
| 1b | fastp | ON | アダプター除去・品質フィルタ |
| 1c | FastQC (clean) | ON | クリーンFASTQの品質管理 |
| 2 | Parabricks fq2bam | ON | GPU加速アライメント (BWA-MEM + sort + markdup) |
| 3-DV | DeepVariant | ON | DeepVariant gVCF作成 |
| 3-GATK | GATK HC | ON | GATK HaplotypeCaller gVCF作成 |
| 4-DV | GLnexus | ON | DeepVariant Joint Calling |
| 4-GATK | GATK Combine | ON | GATK CombineGVCFs + GenotypeGVCFs |
| 5 | Quality Filter | ON | DP>=10, GQ>=20フィルタ |
| 6 | VEP | ON | VEP 115アノテーション |
| 7 | AF Filter | ON | gnomAD AF<=1%フィルタ |
| 8 | Slivar | ON | 遺伝形式解析 (de novo, comphet, hom rec, X-linked) |
| 9 | Exomiser | ON | HPOベース優先順位付け |
| 10 | CNVkit | ON | コピー数変異検出 |
| 11 | MultiQC | ON | 統合QCレポート |
| 12 | GATK gCNV | ON | GATK germline CNV |
| 12a | ClinCNV | OFF | 臨床向けCNV |
| 12b | Excavator2 | OFF | WES特化CNV |
| 13 | ExpansionHunter | ON | STR/リピート伸長検出 |
| 14 | Mosaic | OFF | モザイク変異検出 |
| 15 | mtDNA | OFF | ミトコンドリアDNA解析 |
| 16 | Manta | ON | 構造変異検出 |
| 17 | Delly | ON | DEL/DUP/INV/TRA検出 |
| 18 | Smoove | ON | Lumpy-based SV検出 |
| 19 | SURVIVOR | ON | SV統合コンセンサス |
| 20 | WhatsHap | ON | ハプロタイプフェージング |
| 21 | MEGAnE | ON | モバイルエレメント検出 |
| 22 | PromoterAI | OFF | プロモーター変異影響予測 |
| 23 | Kinship | ON | 家系関係検証 |

---

## フラグリファレンス（全カテゴリ）

### パイプライン制御

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `SKIP_STEPS` | string | `""` | スキップするステップ (例: "1a,1b,1c,9") |
| `RESUME_FROM` | string | `""` | 再開ステップ (例: "5", "3b") |
| `DRY_RUN` | bool | `false` | テスト実行 |
| `INPUT_TYPE` | string | `fastq` | 入力形式: fastq / bam / vcf |
| `FAST_MODE` | bool | `false` | 高速モード |
| `RUN_DEEPVARIANT` | bool | `true` | DeepVariant実行 |
| `RUN_GATK` | bool | `true` | GATK HaplotypeCaller実行 |
| `ANALYSIS_MODE` | string | `wgs` | 解析モード: wgs / wes |
| `TARGET_BED` | string | `""` | WES用ターゲットBED |

### 入力指定（BAM/VCF開始時）

| フラグ | 型 | 説明 |
|--------|------|------|
| `BAM_PROBAND` | path | Proband BAMパス |
| `BAM_FATHER` | path | Father BAMパス |
| `BAM_MOTHER` | path | Mother BAMパス |
| `VCF_PROBAND` | path | Proband VCFパス |
| `VCF_FATHER` | path | Father VCFパス |
| `VCF_MOTHER` | path | Mother VCFパス |
| `VCF_CALLER` | string | VCFのCaller: DeepVariant / GATK / 両方 |

### QC・パフォーマンス

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `PARALLEL_SAMPLES` | bool | `true` | サンプル並列処理 |
| `USE_PIGZ` | bool | `true` | pigz高速検証 |
| `USE_VEP_RAMDISK` | bool | `true` | VEPキャッシュRAMディスク |
| `SKIP_GZIP_VERIFY` | bool | `false` | gzip整合性チェックスキップ |
| `SKIP_FASTQC_RAW` | bool | `true` | raw FastQCスキップ (Singleton) |
| `SKIP_VEP_GQ10` | bool | `true` | GQ10 VEPスキップ (Singleton) |

### VEPアノテーション

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `VEP_ANNOTATION_PRESET` | string | `STANDARD` | MINIMAL (20) / STANDARD (~100) / COMPREHENSIVE (501+149) |
| `SKIP_SPLICEAI` | bool | `false` | SpliceAIスキップ |
| `SKIP_DBNSFP` | bool | `false` | dbNSFPスキップ |
| `SKIP_HGMD` | bool | `false` | HGMDスキップ |
| `SKIP_G2P` | bool | `false` | G2Pスキップ |
| `SKIP_CADD` | bool | `false` | CADDスキップ |
| `SKIP_CLINVAR_VCF` | bool | `false` | ClinVar VCFスキップ |
| `SKIP_DBNSFP_GENE` | bool | `false` | dbNSFP遺伝子レベルスキップ |
| `VEP_FORK` | int | 自動計算 | VEP並列フォーク数 |
| `VEP_BUFFER_SIZE` | int | 自動計算 | VEPバッファサイズ |
| `VEP_NO_STATS` | bool | `true` | VEP統計無効化 |

#### VEPプリセット比較

| プリセット | Variant Fields | Gene Fields | 所要時間 (WGS Trio) |
|-----------|---------------|-------------|---------------------|
| MINIMAL | 12 | 8 | ~15-20分 |
| STANDARD | 80 | 51 | ~30-45分 |
| COMPREHENSIVE | 501 | 149 | ~60-90分 |

### フィルタ閾値

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `MIN_DP` | int | `10` | 最小リード深度 |
| `GQ_STRICT` | int | `20` | 厳格GQ閾値 |
| `GQ_LOOSE` | int | `10` | 緩和GQ閾値 |
| `AB_MIN` | float | `0.25` | 最小アレルバランス |
| `AB_MAX` | float | `0.75` | 最大アレルバランス |
| `AF_GNOMAD_MAX` | float | `0.01` | gnomAD最大AF (1%) |
| `AF_NHOMALT_MAX` | int | `1` | 最大ホモ接合alt数 |
| `SPLICEAI_THRESHOLD` | float | `0.5` | SpliceAI閾値 |
| `ALPHAMISSENSE_THRESHOLD` | float | `0.9` | AlphaMissense閾値 |
| `REVEL_THRESHOLD` | float | `0.5` | REVEL閾値 |
| `CADD_THRESHOLD` | int | `20` | CADD閾値 |
| `POPEVE_THRESHOLD` | float | `0.5` | popEVE閾値 |

### フィルタトグル

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `FILTER_CLINVAR_PLP` | bool | `true` | ClinVar P/LP |
| `FILTER_HGMD_DM` | bool | `true` | HGMD DM |
| `FILTER_ALPHAMISSENSE` | bool | `true` | AlphaMissense |
| `FILTER_SPLICEAI` | bool | `true` | SpliceAI |
| `FILTER_POPEVE` | bool | `false` | popEVE |

### CNV解析

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `RUN_CNVKIT` | bool | `true` | CNVkit (WES/WGS) |
| `RUN_GATK_GCNV` | bool | `true` | GATK germline CNV |
| `RUN_CLINCNV` | bool | `false` | ClinCNV (臨床) |
| `RUN_EXCAVATOR2` | bool | `false` | Excavator2 (WES) |
| `RUN_XHMM` | bool | `false` | xHMM (WESコホート) |

### SV解析

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `RUN_SV_ANALYSIS` | bool | `true` | SVマスターフラグ |
| `RUN_MANTA` | bool | `true` | Manta |
| `RUN_DELLY` | bool | `true` | Delly |
| `RUN_SMOOVE` | bool | `true` | Smoove |
| `RUN_SURVIVOR` | bool | `true` | SURVIVOR統合 |
| `RUN_ANNOTSV` | bool | `true` | AnnotSV |
| `SURVIVOR_DISTANCE` | int | `1000` | 統合距離 (bp) |
| `SURVIVOR_MIN_CALLERS` | int | `2` | 最小コーラー数 |
| `SURVIVOR_MIN_SIZE` | int | `50` | 最小SVサイズ (bp) |

#### AnnotSVツール別フラグ

| フラグ | デフォルト | 対象 |
|--------|-----------|------|
| `RUN_ANNOTSV_CNVKIT` | `true` | CNVkit |
| `RUN_ANNOTSV_CLINCNV` | `true` | ClinCNV |
| `RUN_ANNOTSV_EXCAVATOR2` | `true` | Excavator2 |
| `RUN_ANNOTSV_MANTA` | `true` | Manta |
| `RUN_ANNOTSV_DELLY` | `true` | Delly |
| `RUN_ANNOTSV_SMOOVE` | `true` | Smoove |
| `RUN_ANNOTSV_SURVIVOR` | `true` | SURVIVOR |
| `RUN_ANNOTSV_GCNV` | `true` | GATK gCNV |

### リピート・ME解析

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `RUN_EXPANSION_HUNTER` | bool | `true` | STR/リピート伸長 |
| `RUN_MEGANE` | bool | `true` | モバイルエレメント |

### フェージング・特殊解析

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `RUN_WHATSHAP` | bool | `true` | ハプロタイプフェージング |
| `RUN_MOSAIC` | bool | `false`/`true` | モザイク変異 (Trio:OFF, Singleton:ON) |
| `RUN_MTDNA` | bool | `false`/`true` | mtDNA解析 (Trio:OFF, Singleton:ON) |
| `RUN_PROMOTERAI` | bool | `false` | PromoterAI |
| `RUN_KINSHIP_ANALYSIS` | bool | `true` | 家系関係検証 (Trio only) |
| `RUN_EXOMISER` | bool | `true` | Exomiser |

### Excel出力

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `EXCEL_MODE` | string | `standard` | minimal / standard / comprehensive |
| `EXCEL_VEP_FULL` | bool | `true` | VEP全結果 |
| `EXCEL_AF_FILTERED` | bool | `true` | AF-filtered |
| `EXCEL_SLIVAR` | bool | `true` | Slivar結果 |
| `EXCEL_HIGH_IMPACT` | bool | `true` | HIGH impact |
| `EXCEL_CLINVAR_PLP` | bool | `true` | ClinVar P/LP |
| `EXCEL_HGMD_DM` | bool | `true` | HGMD DM |
| `EXCEL_ALPHAMISSENSE` | bool | `true` | AlphaMissense |
| `EXCEL_SPLICEAI` | bool | `true` | SpliceAI |
| `EXCEL_REVEL` | bool | `true` | REVEL |
| `EXCEL_CADD` | bool | `true` | CADD |
| `EXCEL_POPEVE` | bool | `true` | popEVE |
| `EXCEL_ROW_HIGHLIGHT` | bool | `true` | 病的変異の行色分け |

### リソース上書き

| フラグ | 型 | デフォルト | 説明 |
|--------|------|-----------|------|
| `FASTQC_THREADS` | int | 自動 (67%) | FastQCスレッド数 |
| `FASTP_THREADS` | int | 自動 (50%) | fastpスレッド数 |
| `CNVKIT_THREADS` | int | 自動 (50%) | CNVkitスレッド数 |
| `BGZIP_THREADS` | int | 自動 (50%) | bgzipスレッド数 |
| `BCFTOOLS_THREADS` | int | 自動 (33%) | bcftoolsスレッド数 |
| `SAMTOOLS_THREADS` | int | 自動 (33%) | samtoolsスレッド数 |
| `GATK_THREADS` | int | 自動 (50%) | GATKスレッド数 |
| `NUM_GPUS` | int | 自動 | GPU数 |

### パス上書き

| フラグ | デフォルト |
|--------|-----------|
| `REF_BASE` | `/data/extradrive3/reference` |
| `REF` | `${REF_BASE}/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta` |
| `KNOWN_SITES` | `${REF_BASE}/dbsnp/resources_broad_hg38_v0_Homo_sapiens_assembly38.dbsnp138.vcf` |
| `DBNSFP` | `${REF_BASE}/dbnsfp/dbNSFP5.3.1a_grch38.gz` |
| `SPLICEAI_SNV` | `${REF_BASE}/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz` |
| `SPLICEAI_INDEL` | `${REF_BASE}/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz` |
| `HGMD_VCF` | `${REF_BASE}/hgmd/HGMD_Pro_2024.3_hg38.vcf.gz` |
| `CLINVAR_VCF` | `${REF_BASE}/clinvar/clinvar.vcf.gz` |
| `CADD_SNV` | `${REF_BASE}/cadd/whole_genome_SNVs.tsv.gz` |
| `VEP_CACHE` | `$HOME/.vep` |
| `EXOMISER_DIR` | `/home/user/tools/exomiser/exomiser-cli-14.0.2` |
| `SLIVAR_GNOMAD` | `${REF_BASE}/slivar/gnomad.hg38.genomes.v3.zip` |

### GUI統合

| フラグ | デフォルト | 説明 |
|--------|-----------|------|
| `GUI_MODE` | `false` | GUIモード (JSONログ出力) |
| `GUI_PROGRESS_FILE` | `""` | 進捗ファイルパス |
| `GUI_LOG_FILE` | `""` | ログファイルパス |
| `GUI_CALLBACK_URL` | `""` | コールバックURL (localhost限定) |

#### GUIフラグ連動

| GUI変数 | パイプライン変数 |
|---------|-----------------|
| `GUI_CNV_ENABLE_CNVKIT` | `RUN_CNVKIT` |
| `GUI_CNV_ENABLE_GATK_GCNV` | `RUN_GATK_GCNV` |
| `GUI_CNV_ENABLE_CLINCNV` | `RUN_CLINCNV` |
| `GUI_CNV_ENABLE_EXCAVATOR2` | `RUN_EXCAVATOR2` |
| `GUI_SV_ENABLE_MANTA` | `RUN_MANTA` |
| `GUI_SV_ENABLE_DELLY` | `RUN_DELLY` |
| `GUI_SV_ENABLE_SMOOVE` | `RUN_SMOOVE` |
| `GUI_REPEAT_ENABLE_EXPANSION_HUNTER` | `RUN_EXPANSION_HUNTER` |
| `GUI_REPEAT_ENABLE_MEGANE` | `RUN_MEGANE` |
| `GUI_EXPR_ENABLE_PROMOTERAI` | `RUN_PROMOTERAI` |
| `GUI_QC_ENABLE_KINSHIP` | `RUN_KINSHIP_ANALYSIS` |

---

## 設定例

### 例1: WES Trio (標準)

```bash
# config_wes_trio.tsv
PROBAND_ID	patient_001	/data/fastq/patient_001_R1.fastq.gz	/data/fastq/patient_001_R2.fastq.gz
FATHER_ID	father_001	/data/fastq/father_001_R1.fastq.gz	/data/fastq/father_001_R2.fastq.gz
MOTHER_ID	mother_001	/data/fastq/mother_001_R1.fastq.gz	/data/fastq/mother_001_R2.fastq.gz
OUTPUT_DIR	/data/extradrive2/results/patient_001_trio
PED_FILE	/home/user/NGS/sample/patient_001.ped
HPO_TERMS	HP:0001250,HP:0001263

./scripts/run_trio_pipeline_v6_optimized.sh config_wes_trio.tsv
```

### 例2: WGS Singleton (標準)

```bash
# config_singleton.tsv
SAMPLE_ID	sample_A	/data/fastq/sample_A_R1.fastq.gz	/data/fastq/sample_A_R2.fastq.gz
OUTPUT_DIR	/data/extradrive2/results/sample_A
HPO_TERMS	HP:0001249,HP:0000252

./scripts/run_singleton_pipeline_v6_optimized.sh config_singleton.tsv
```

### 例3: BAM開始 (アライメントスキップ)

```bash
export INPUT_TYPE=bam
export BAM_PROBAND=/data/bam/proband.bam
export BAM_FATHER=/data/bam/father.bam
export BAM_MOTHER=/data/bam/mother.bam

./scripts/run_trio_pipeline_v6_optimized.sh config_bam.tsv
```

### 例4: Quick解析 (最小アノテーション)

```bash
export VEP_ANNOTATION_PRESET=MINIMAL
export FAST_MODE=true
export SKIP_SPLICEAI=true
export SKIP_CADD=true
export RUN_CLINCNV=false
export RUN_MOSAIC=false
export RUN_MTDNA=false
export EXCEL_MODE=minimal

./scripts/run_singleton_pipeline_v6_optimized.sh config.tsv
```

### 例5: Comprehensive解析 (全モジュール)

```bash
export VEP_ANNOTATION_PRESET=COMPREHENSIVE
export RUN_CNVKIT=true
export RUN_GATK_GCNV=true
export RUN_CLINCNV=true
export RUN_MANTA=true
export RUN_DELLY=true
export RUN_SMOOVE=true
export RUN_SURVIVOR=true
export RUN_EXPANSION_HUNTER=true
export RUN_MEGANE=true
export RUN_WHATSHAP=true
export RUN_MOSAIC=true
export RUN_MTDNA=true
export RUN_PROMOTERAI=true
export EXCEL_MODE=comprehensive

./scripts/run_trio_pipeline_v6_optimized.sh config.tsv
```

---

## Conda環境名

| 変数 | デフォルト | 用途 |
|------|-----------|------|
| `CONDA_ENV_QC` | `wes` | QCツール |
| `CONDA_ENV_VEP` | `vep115` | VEP |
| `CONDA_ENV_EXOMISER` | `exomiser` | Exomiser |
| `CONDA_ENV_CNVKIT` | `CNVkit_env` | CNVkit |
| `CONDA_ENV_SLIVAR` | `slivar_env` | Slivar |
| `CONDA_ENV_GATK` | `wes` | GATK |
| `CONDA_ENV_MANTA` | `manta_env` | Manta |
| `CONDA_ENV_DELLY` | `delly_env` | Delly |
| `CONDA_ENV_SMOOVE` | `smoove_env` | Smoove |
| `CONDA_ENV_SURVIVOR` | `survivor_env` | SURVIVOR |
| `CONDA_ENV_PHASING` | `phasing_env` | WhatsHap |
| `CONDA_ENV_MEGANE` | `megane_env` | MEGAnE |
| `CONDA_ENV_CLINCNV` | `clincnv_r36` | ClinCNV |
| `CONDA_ENV_EXCAVATOR2` | `excavator2_env` | Excavator2 |
| `CONDA_ENV_XHMM` | `xhmm_env` | xHMM |

## Docker設定

| 変数 | デフォルト |
|------|-----------|
| `PB_VERSION` | `4.6.0-1` |
| `PB_IMAGE` | `nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1` |
| `GLNEXUS_IMAGE` | `quay.io/biocontainers/glnexus:1.4.1--h671cb6e_1` |

## GUI起動

```bash
cd scripts/gui && python3 ngs_launcher.py
```

---

*最終更新: 2026-02-09*
