# NGS Trio/Singleton 解析パイプライン

## 概要

WGS/WES データを対象とした次世代シーケンス解析パイプライン。Trio解析（家族3人）およびSingleton解析（1人）に対応し、QC、アライメント、バリアントコール、アノテーション、SV/CNV検出、レポート生成まで一貫した解析が可能。PyQt5ベースのGUIも提供。

## ディレクトリ構成

```
/home/user/NGS/scripts/
├── run_trio_pipeline_v6_optimized.sh      # Trio解析メインスクリプト
├── run_singleton_pipeline_v6_optimized.sh # Singleton解析メインスクリプト
├── lib/                                   # 共通ライブラリ
│   ├── pipeline_common.sh                 #   ロギング、conda管理、ステップ制御
│   ├── pipeline_utils.sh                  #   ユーティリティ関数
│   ├── vep_utils.sh                       #   VEPアノテーション補助
│   └── structural_utils.sh               #   SV/CNV解析補助
├── modules/                               # モジュール化された機能
│   ├── config.sh                          #   設定・ハードウェア検出
│   ├── sv_analysis.sh                     #   SV解析（Manta/Delly/Smoove）
│   ├── cnv_analysis.sh                    #   CNV解析（CNVkit/GATK CNV）
│   ├── repeat_me_analysis.sh              #   リピート/ME解析
│   └── gpu_accelerated_tools.sh           #   GPU高速化ツール
├── gui/                                   # PyQt5 GUIスイート
│   ├── ngs_launcher.py                    #   メインランチャー
│   ├── ngs_pipeline_gui.py                #   v6パイプラインGUI
│   ├── trio_pipeline_gui.py               #   Trio専用GUI
│   ├── sv_analysis_gui.py                 #   SV解析GUI
│   ├── cnv_analysis_gui.py                #   CNV解析GUI
│   ├── repeat_me_gui.py                   #   リピート/ME解析GUI
│   ├── family_analysis_gui.py             #   家族解析GUI
│   ├── ped_creator_gui.py                 #   PEDファイル作成GUI
│   ├── result_summary_gui.py              #   結果サマリービューア
│   ├── pipeline_settings_gui.py           #   設定管理GUI
│   └── core/                              #   共有モジュール
│       ├── workers.py                     #     ワーカースレッド
│       ├── widgets.py                     #     共通ウィジェット
│       ├── config.py                      #     GUI設定
│       └── utils.py                       #     ユーティリティ
├── config/                                # 設定ファイル（../config/）
│   ├── dbnsfp_variant_minimal.txt         #   dbNSFPフィールド（最小）
│   ├── dbnsfp_variant_standard.txt        #   dbNSFPフィールド（標準）
│   ├── dbnsfp_variant_all_fields.txt      #   dbNSFPフィールド（全項目）
│   └── vep_annotation_presets.yaml        #   VEPプリセット定義
├── tests/                                 # テストスイート
│   ├── run_tests.sh                       #   テストランナー
│   ├── test_pipeline_functions.sh         #   Bash関数テスト
│   └── test_workers.py                    #   Pythonワーカーテスト
├── active/                                # 個別解析スクリプト
├── setup/                                 # セットアップスクリプト
└── deprecated/                            # 廃止予定スクリプト
```

## 依存関係

### Conda環境

| 環境名 | 用途 | 主要ツール |
|--------|------|-----------|
| `vep115` | VEPアノテーション | VEP, pysam, bcftools |
| `slivar_env` | slivar解析 | slivar |
| `CNVkit_env` (`cnvkit_py38`) | CNV解析 | cnvkit.py |
| `sv_analysis` | SV解析 | Manta, Delly, Smoove, SURVIVOR |
| `exomiser` | Exomiser (Java 17) | Exomiser 14.0.2 |
| `wes` | QC・前処理 | FastQC, fastp, samtools |
| `megane` | MEGAnE解析 | MEGAnE |

### 外部ツール

- **Parabricks**: GPU加速アライメント・バリアントコール（Docker）
- **GLnexus**: Joint genotyping（Docker）
- **GATK**: バリアントフィルタリング、CNV解析
- **bcftools/htslib**: VCF操作、bgzip
- **VEP**: バリアントアノテーション（dbNSFP, SpliceAI, ClinVar, G2P等）
- **Manta/Delly/Smoove**: 構造変異検出
- **CNVkit/GATK CNV**: コピー数変異解析
- **ExpansionHunter**: STR検出
- **WhatsHap**: フェージング解析

### リファレンスデータ

- リファレンスゲノム: `/data/extradrive3/reference/genome/GRCh38/`
- VEPキャッシュ: `$HOME/.vep`
- dbNSFP: 上記リファレンス配下 `dbnsfp/`

## 使い方

### 設定ファイル形式

TSV（タブ区切り）形式の設定ファイルでサンプル情報を指定:

```
# trio_config.tsv の例（各フィールドはタブ区切り）
PROBAND_ID	PROBAND	/path/to/proband_R1.fastq.gz	/path/to/proband_R2.fastq.gz
FATHER_ID	FATHER_001	/path/to/father_R1.fastq.gz	/path/to/father_R2.fastq.gz
MOTHER_ID	MOTHER_001	/path/to/mother_R1.fastq.gz	/path/to/mother_R2.fastq.gz
OUTPUT_DIR	/path/to/results/PROBAND
PED_FILE	/path/to/family.ped
HPO_TERMS	HP:0001250,HP:0001252
PROBAND_SEX	Male
```

各行のフォーマット:
- `PROBAND_ID<TAB>サンプルID<TAB>R1.fastq.gz<TAB>R2.fastq.gz`
- `FATHER_ID<TAB>サンプルID<TAB>R1.fastq.gz<TAB>R2.fastq.gz`
- `MOTHER_ID<TAB>サンプルID<TAB>R1.fastq.gz<TAB>R2.fastq.gz`
- `OUTPUT_DIR<TAB>出力ディレクトリパス`
- `PED_FILE<TAB>PEDファイルパス`
- `HPO_TERMS<TAB>カンマ区切りHPOターム`（オプション）
- `PROBAND_SEX<TAB>Male/Female`（オプション）
- `#` で始まる行はコメント、空行はスキップ

### 実行コマンド

```bash
# Trio解析
bash /home/user/NGS/scripts/run_trio_pipeline_v6_optimized.sh /path/to/trio_config.tsv

# Singleton解析
bash /home/user/NGS/scripts/run_singleton_pipeline_v6_optimized.sh /path/to/singleton_config.tsv
```

### VEPアノテーションプリセット

`VEP_ANNOTATION_PRESET` 変数で dbNSFP フィールド数を制御:

| プリセット | フィールド数 | 用途 |
|-----------|-------------|------|
| `MINIMAL` | ~10 | 高速スクリーニング |
| `STANDARD` | ~20 | 日常解析（デフォルト） |
| `COMPREHENSIVE` | 全フィールド | 研究・論文用 |

## テスト実行方法

```bash
# 全テスト実行（Bash + Python + Integration）
bash /home/user/NGS/scripts/tests/run_tests.sh

# Bashテストのみ
bash /home/user/NGS/scripts/tests/test_pipeline_functions.sh

# Pythonテストのみ
python3 /home/user/NGS/scripts/tests/test_workers.py

# 統合テストのみ
bash /home/user/NGS/scripts/tests/test_integration.sh

# pytest使用（verbose）
python3 -m pytest /home/user/NGS/scripts/tests/test_workers.py -v
```

### テスト内容

- **Bash**: format_time, should_skip, sanitize_sample_id, count_variants, fast_bgzip, activate_conda, setup_safe_path, detect_hardware, load_preset_fields
- **Integration**: Config TSV parsing, VEP command construction, pipeline step ordering (SKIP_STEPS + RESUME_FROM), Docker mount assembly, HTML summary generation
- **Python**: sanitize関数、AnalysisWorker, BashScriptWorker, CondaCommandWorker, PipelineWorker, stop/cleanupパターン

## GUI起動方法

```bash
# メインランチャー（全ツールへのアクセス）
cd /home/user/NGS/scripts/gui
./launch_ngs_suite.sh

# 特定ツール直接起動
./launch_ngs_suite.sh v6         # v6パイプラインGUI
./launch_ngs_suite.sh sv         # SV解析
./launch_ngs_suite.sh cnv        # CNV解析
./launch_ngs_suite.sh repeat     # リピート/ME解析
./launch_ngs_suite.sh family     # 家族解析
./launch_ngs_suite.sh ped        # PEDファイル作成
./launch_ngs_suite.sh result     # 結果サマリー

# Python直接起動
python3 /home/user/NGS/scripts/gui/ngs_launcher.py
python3 /home/user/NGS/scripts/gui/trio_pipeline_gui.py
python3 /home/user/NGS/scripts/gui/ngs_pipeline_gui.py
```

---

## CNV Rare-Impactful Filter + Artifact Risk (2026-04 update)

### 統合スクリプト
- `filter_cnv_rare_impactful.py` — Rare CNVフィルタ + Region/MAPQ artifact risk スコア
- `run_singleton_pipeline_v6_optimized.sh::step_10d_cnv_rare_impactful` — bashパイプラインStep 10d (Step 17 SURVIVOR後)
- `nextflow/modules/local/cnv_rare_impactful_filter.nf` — NF module (subworkflow `cnv_analysis.nf` Step 12d3)
- `generate_singleton_v2_report.py` — Excel `CNV_RareImpactful` シート出力
- `generate_integrated_report.py` — Full Report Excel `CNV_RareImpactful` シート出力 (Trio対応)

### MOI整合性チェック (DV/GATK Clinical Fields)
- `generate_clinical_fields_excel.py::compute_moi_full()` — 生MOI ∪ HPO遺伝形式 ∪ Disease タグ
- `generate_clinical_fields_excel.py::check_moi_consistency()` — WARN/MISSING/INFO 判定
- 出力: `MOI_full`, `MOI_Warning`, `MOI_Warning_Reason` カラム + `MOI_Inconsistency` シート

### Clinical Master Excel (Singleton + Trio pathogenic 統合)
- `unify_clinical_master.py` — 14シート構成の臨床判断用マスターExcel生成
- パイプラインStep 21 (`step_21_clinical_master`, Step 20 PromoterAI後)
- 出力: `${OUTPUT_DIR}/integrated_report/${SAMPLE_ID}_clinical_master.xlsx`
- 構成: Clinical_Summary (実カウント)→Decision_Matrix→AD/AR/XL→CNV_Master→SV/mtDNA/Repeat→Glossary/Methods/INDEX

詳細は `EXCEL_FILES_COMPARISON.md` 参照。

最終更新: 2026-04-26
