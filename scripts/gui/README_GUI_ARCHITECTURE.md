# NGS v6 パイプライン & GUI アーキテクチャ

## 概要

NGS v6パイプラインは、PyQt5ベースの統合GUIを通じて、次世代シーケンス解析の全工程を管理する成熟したゲノム解析プラットフォームです。

---

## 1. 全体ディレクトリ構造

```
/home/user/NGS/
├── scripts/              # パイプライン・GUI（メイン）
│   ├── gui/              # PyQt5ベースのGUIスイート ← このディレクトリ
│   ├── active/           # 現行の解析スクリプト
│   ├── modules/          # 再利用可能なbashモジュール
│   ├── lib/              # シェル関数ライブラリ
│   ├── cluster/          # クラスター計算用スクリプト
│   ├── portable/         # ポータブル版スクリプト
│   ├── deprecated/       # 廃止予定スクリプト（v1-v3）
│   └── run_*_v6_optimized.sh  # v6メインパイプライン
├── tools/                # 外部ツール（Exomiser、参照データ等）
├── work/                 # 作業ディレクトリ（参照ファイル、中間出力）
├── results/              # 解析結果
├── config/               # 設定テンプレート（dbnsfp、VEP設定）
├── test_data/            # テストデータセット
├── sample/               # サンプル家系図ファイル
└── reference.fa          # 参照ゲノムへのシンボリックリンク
```

---

## 2. v6 パイプラインアーキテクチャ

### 2.1 メインスクリプト

| ファイル | 用途 | 行数 | 状態 |
|---------|------|------|------|
| `run_trio_pipeline_v6_optimized.sh` | Trio解析（家族3人） | ~2000+ | **現行** |
| `run_singleton_pipeline_v6_optimized.sh` | シングルトン解析（1人） | ~2000+ | **現行** |

### 2.2 v6の主要な最適化

- **ハードウェア自動検出**: CPU/RAM/GPUを自動スケーリング
- **スレッド最適化**: CPU利用率85%で効率的なスレッド割り当て
- **GPU加速**: RTX 5090（24GB VRAM）に最適化された設定
- **並列処理強化**: FastQC、fastp、bgzipの並列実行
- **参照ファイル統一**: `/data/extradrive3/reference`
- **出力標準化**: `/data/extradrive2/results`

### 2.3 パイプライン実行フロー（13フェーズ）

```
Phase 1-2:   QC & 前処理（FastQC, fastp）
                ↓
Phase 3:     アライメント（BWA-mem / Parabricks GPU加速）
                ↓
Phase 4:     BAM処理（重複マーキング、ソート、インデックス作成）
                ↓
Phase 5:     BQSR（塩基品質スコア再較正 - GATK）
                ↓
Phase 6:     バリアントコール（DeepVariant または GATK HaplotypeCaller）
                ↓
Phase 7:     ジョイントコール（GLNexus - Trioモード用）
                ↓
Phase 8:     バリアントアノテーション（VEP + プラグイン群）
                ↓
Phase 9:     SpliceAIディープイントロン解析
                ↓
Phase 10:    継承フィルタリング（Slivar - Trioモード用）
                ↓
Phase 11:    表現型解析（Exomiser）
                ↓
Phase 12:    SV/CNV解析（Manta, CNVkit）
                ↓
Phase 13:    レポート生成（HTML/Excel）
```

---

## 3. GUIアーキテクチャ（PyQt5ベース）

### 3.1 GUIスイート構成

```
/home/user/NGS/scripts/gui/
├── ngs_launcher.py              # メインランチャー（統合エントリポイント）
├── launch_ngs_suite.sh          # シェルランチャースクリプト
├── ngs_pipeline_gui.py          # v6パイプラインGUI（4553行）
├── trio_pipeline_gui.py         # レガシーTrio GUI（2797行）
├── pipeline_settings_gui.py     # 設定・プリセット管理（3293行）
├── env_settings_dialog.py       # 環境設定ダイアログ（523行）
├── family_analysis_gui.py       # Somalier/Peddy解析（1344行）
├── cnv_analysis_gui.py          # CNVkit/GATK CNV（1276行）
├── sv_analysis_gui.py           # Manta/Delly SV解析（479行）
├── repeat_me_gui.py             # ExpansionHunter リピート解析（536行）
├── ped_creator_gui.py           # 家系図エディタ（673行）
├── result_summary_gui.py        # 結果サマリービューア（550行）
├── ngs_tools_gui.py             # ツール管理（1409行）
├── core/                        # 共有モジュール（合計1800行）
│   ├── config.py               # 設定管理
│   ├── widgets.py              # 共通ウィジェット
│   ├── workers.py              # スレッドワーカー
│   └── utils.py                # ユーティリティ関数
└── launch_*.sh                 # 個別ツールランチャー
```

### 3.2 各GUIコンポーネントの詳細

#### 3.2.1 NGS Launcher (`ngs_launcher.py`) - メインエントリポイント

**概要**: 全ツールを統合したダッシュボード

**機能**:
- カテゴリ別ツールカード（バリアント解析、SV/CNV解析、ユーティリティ）
- 7つのツールカードを色分け表示
- 集中型ツール検出と起動
- ハードウェア情報表示（CPU数、GPU、VEPスレッド数）
- メニュー駆動ナビゲーション

#### 3.2.2 NGS Pipeline GUI (`ngs_pipeline_gui.py`) - v6統合GUI

**概要**: メインのパイプライン実行インターフェース

**機能**:
- **モード切替**: Trio（3サンプル）/ Singleton（1サンプル）
- **入力管理**: FASTQファイル、サンプルID自動抽出
- **設定**: PEDファイル、HPO用語、VCFハンドリング
- **特徴**:
  - パイプラインフロー可視化
  - 13ステップの詳細説明表示
  - ハードウェア自動検出
  - ステップ別実行制御
  - リアルタイム進捗監視

#### 3.2.3 Pipeline Settings GUI (`pipeline_settings_gui.py`) - 設定管理

**概要**: パイプライン設定とプリセット管理

**プリセット**:
| プリセット | 説明 | 処理時間 |
|-----------|------|---------|
| MINIMAL | 高速・最小限 | 短い |
| STANDARD | バランス型 | 中程度 |
| COMPREHENSIVE | 徹底解析 | 長い |
| CUSTOM | カスタム設定 | 可変 |

**設定可能項目**:
- ツール選択（DeepVariant vs GATK、VEPプラグイン）
- スレッド割り当て（CPU/GPU）
- アノテーション深度（20-100+フィールド）
- 高速モードオプション（SpliceAI、HGMD、dbNSFPスキップ）

**エクスポート/インポート**: JSONまたはシェル変数として保存

#### 3.2.4 Family Analysis GUI (`family_analysis_gui.py`) - 家族解析

**概要**: 家族関係の確認とQC

**機能**:
- Somalier: 血縁関係チェック
- Peddy: QCメトリクス
- メンデルエラー検出
- 家族関係検証

#### 3.2.5 CNV Analysis GUI (`cnv_analysis_gui.py`) - CNV解析

**概要**: コピー数変異の検出と解析

**機能**:
- CNVkit: バッチコール
- GATK gCNV統合
- コピー数可視化
- 臨床CNVフィルタリング

#### 3.2.6 SV Analysis GUI (`sv_analysis_gui.py`) - 構造変異解析

**概要**: 構造変異の検出

**機能**:
- Manta: 構造変異検出
- Delly統合
- SURVIVOR: 複数ツール結果マージ
- SVアノテーションとフィルタリング

#### 3.2.7 Repeat/ME Analysis GUI (`repeat_me_gui.py`) - リピート解析

**概要**: 反復配列とモバイルエレメントの解析

**機能**:
- ExpansionHunter: STR（短鎖反復配列）検出
- Mobile Element (ME) 解析
- MEGAnE可視化統合

#### 3.2.8 PED Creator (`ped_creator_gui.py`) - 家系図エディタ

**概要**: 視覚的な家系図作成ツール

**機能**:
- 視覚的家系図ダイアグラムエディタ
- 家族関係の指定
- 罹患/非罹患ステータスのマーキング
- PEDファイル生成/インポート

#### 3.2.9 Result Summary GUI (`result_summary_gui.py`) - 結果サマリービューア

**概要**: パイプライン解析結果のサマリー表示

**表示項目**:
| タブ | 内容 | データソース |
|------|------|-------------|
| ClinVar P/LP TOP 10 | Pathogenic/Likely Pathogenic変異 | VEP TSV (ClinVar_CLNSIG) |
| High Damage TOP 10 | 高病原性予測変異 | REVEL ≥ 0.7, CADD ≥ 25, AlphaMissense |
| SpliceAI High TOP 10 | スプライシング影響変異 | SpliceAI Delta Score ≥ 0.5 |
| Exomiser TOP 10 | 遺伝子優先順位 | Exomiser genes.tsv |

**各変異の表示情報**:
- 遺伝子シンボル (SYMBOL)
- 変異情報 (HGVSc/HGVSp)
- 臨床的意義 (ClinVar判定)
- 遺伝形式 (AD/AR/XL) - G2P_gene_reqから取得
- 関連疾患/症状 (ClinVar_CLNDN, G2P_complete)

**起動方法**:
```bash
./launch_ngs_suite.sh result
./launch_ngs_suite.sh summary
python3 result_summary_gui.py
```

### 3.3 coreモジュール詳細

#### config.py - 設定管理

```python
@dataclass
class PathConfig:      # パス設定
    reference_dir: str
    output_dir: str
    cache_dir: str

@dataclass
class ResourceConfig:  # リソース設定
    cpu_threads: int
    gpu_enabled: bool
    memory_limit: str

@dataclass
class ContainerConfig: # コンテナ設定
    docker_enabled: bool
    singularity_path: str
```

**機能**:
- 全GUI間で統一された設定管理
- 参照ファイルの自動パス検出
- ハードウェアに基づくリソース自動スケーリング
- Docker/Singularityコンテナ設定
- VEPキャッシュとプラグインパス

#### widgets.py - 共通ウィジェット

**提供ウィジェット**:
- BAMファイルセレクタウィジェット
- FASTQファイルセレクタ（R1/R2自動ペアリング機能）
- サンプルID自動抽出（ファイル名から）
- ドラッグ&ドロップ対応ファイルリスト管理

#### workers.py - スレッドワーカー

**機能**:
- パイプライン実行スレッド
- UIブロッキングなしの進捗レポート
- エラーハンドリングとログ記録
- リアルタイムstdoutキャプチャ

#### utils.py - ユーティリティ関数

**機能**:
- FASTQネーミングパターン解析
- R2ファイル自動検出
- 設定ファイルI/O
- パス検証と正規化

---

## 4. パイプラインバージョン比較

| 機能 | v4 | v5 | v6 |
|------|----|----|-----|
| ハードウェア自動検出 | - | あり | 強化版 |
| GPU加速 | - | 部分的 | フル対応 (RTX 5090) |
| 並列処理 | あり | あり | 強化版 |
| v6最適化 | N/A | N/A | あり |
| コード行数 | ~34K | ~63K | ~90K |
| 使用状況 | レガシー | 移行期 | **現行** |

---

## 5. 起動方法

### 5.1 GUI起動方法

```bash
# 方法1: メインランチャー（推奨）
./launch_ngs_suite.sh

# 方法2: 直接パイプラインGUI起動（v6最適化版）
./launch_ngs_suite.sh v6
./launch_ngs_suite.sh pipeline
./launch_ngs_suite.sh trio
./launch_ngs_suite.sh singleton

# 方法3: 特定解析ツール起動
./launch_ngs_suite.sh sv              # SV解析
./launch_ngs_suite.sh cnv             # CNV解析
./launch_ngs_suite.sh repeat          # リピート/ME解析
./launch_ngs_suite.sh family          # 家族解析
./launch_ngs_suite.sh ped             # PED作成
./launch_ngs_suite.sh result          # 結果サマリービューア
./launch_ngs_suite.sh settings        # 環境設定

# 方法4: Python直接起動
python3 ngs_launcher.py
python3 ngs_pipeline_gui.py
```

### 5.2 コマンドライン実行

```bash
# Trio解析（3サンプル）
./scripts/run_trio_pipeline_v6_optimized.sh <config_file>

# シングルトン解析（1サンプル）
./scripts/run_singleton_pipeline_v6_optimized.sh <config_file>
```

---

## 6. 設定ファイル

### 6.1 設定ファイルの場所

```
/home/user/NGS/config/
├── dbnsfp_gene_*.txt           # dbNSFP遺伝子フィルタリング設定
├── dbnsfp_variant_*.txt        # dbNSFPバリアントフィルタリング設定
├── vep_annotation_presets.yaml # VEPプラグインプリセット
└── trio_config_template.tsv    # Trio設定テンプレート（動的生成）
```

### 6.2 設定パラメータ

- 参照ゲノムパス
- ツールパス（VEP、Exomiser、GLNexus）
- Conda環境名
- Dockerコンテナイメージ
- ハードウェアリソース制限
- アノテーションデータベースパス

---

## 7. データフロー図

```
ユーザー入力（FASTQ/PED/HPO）
          ↓
    GUI インターフェース（PyQt5）
          ↓
   設定ファイル生成
          ↓
   パイプライン実行（v6スクリプト）
   /         |         \
  DV       GATK      SV/CNV
   \         |         /
      統合VCF
          ↓
    VEP + プラグイン
          ↓
    Slivar フィルタリング
          ↓
    Exomiser ランキング
          ↓
  HTML + Excel レポート
```

---

## 8. 使用ツールスタック

### 8.1 フレームワーク & 言語

| 用途 | 技術 |
|------|------|
| GUI | PyQt5（デスクトップアプリケーション） |
| パイプライン | Bashスクリプト（オーケストレーション） |
| 解析処理 | Python 3（データ処理、VEPパース） |
| 可視化 | HTMLレポート、matplotlib |

### 8.2 バイオインフォマティクスツール（v6スタック）

| カテゴリ | ツール |
|---------|--------|
| バリアントコール | DeepVariant, GATK HaplotypeCaller |
| アノテーション | VEP 115+（dbNSFP, SpliceAI, HGMD, G2P） |
| フィルタリング | Slivar（継承パターン解析） |
| 表現型解析 | Exomiser（遺伝子優先順位付け） |
| SV検出 | Manta, Delly, SURVIVOR |
| CNV解析 | CNVkit, GATK gCNV |
| リピート解析 | ExpansionHunter, MEGAnE |
| 家族解析 | Somalier, Peddy |
| GPU加速 | Parabricks（NVIDIA CLARA） |

### 8.3 Conda環境

| 環境名 | 用途 |
|--------|------|
| `base` | デフォルト、PyQt5 |
| `wes` | WES解析、FastQC、fastp |
| `vep115` | VEP 115 アノテーション |
| `exomiser` | 表現型解析 |
| `CNVkit_env` | CNV解析 |
| `slivar_env` | 継承フィルタリング |
| `gatk` | GATK解析 |
| `manta_env` | SV検出 |
| `phasing_env` | WhatsHapフェージング |
| `megane_env` | ME可視化 |

---

## 9. 統計情報

| 項目 | 数値 |
|------|------|
| **GUI総コード行数** | ~18,000行 |
| **coreモジュール** | ~1,800行 |
| **GUIファイル数** | 13 Pythonファイル |
| **v6パイプラインスクリプト** | 2メイン + 200+解析スクリプト |
| **設定ファイル** | 10+ファイル |
| **ツールランチャー** | 8シェルスクリプト |
| **Conda環境** | 10環境 |
| **アノテーションDB** | 10+（dbNSFP, SpliceAI, HGMD, ClinVar等） |

---

## 10. アーキテクチャの特徴

### 10.1 強み

- 統合GUIによるツール切り替えの削減
- ハードウェア自動最適化（CPU/GPUスケーリング）
- 再利用可能なコンポーネントによるモジュラー設計
- 複数パイプラインバージョン対応（v4, v5, v6）
- 包括的アノテーション（20-100+フィールド）
- 家族解析対応（Trioモード）
- リアルタイム進捗監視
- プリセットベースの高速設定

### 10.2 v6のv5からの改善点

- RTX 5090向けGPU最適化の強化
- スレッド割り当てアルゴリズムの改善
- エラーハンドリングと復旧機能の強化
- FastQC/fastp並列実行の高速化
- VEP出力破損問題の修正
- 参照ファイル場所の統一
- 出力ディレクトリ構造の標準化

---

## 11. まとめ

NGS v6パイプラインは**成熟したエンタープライズ級のゲノム解析プラットフォーム**です：

- **統合PyQt5 GUI**: 複雑なbashパイプラインを抽象化し、使いやすいインターフェースを提供
- **ハードウェア対応自動最適化**: RTX 5090などの高性能システムに完全対応
- **モジュラーアーキテクチャ**: SNV、SV、CNV、STRの各解析タイプをサポート
- **本番運用対応ツール**: 業界最高水準のバイオインフォマティクスツールを統合
- **家族中心設計**: Trioモードによる継承解析が可能
- **包括的アノテーション**: VEP + 10以上のプラグインによる詳細な変異注釈

このシステムは、**GUIベースの簡単な操作**と**高度なコマンドラインスクリプティング**の両方に対応し、様々な専門レベルのユーザーに柔軟に対応できるよう設計されています。

---

**作成日**: 2025-01-13
**バージョン**: 1.0
**場所**: `/home/user/NGS/scripts/gui/`
