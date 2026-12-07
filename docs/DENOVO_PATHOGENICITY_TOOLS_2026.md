# 新規病原性予測アルゴリズムの統合 (DeNovoSeer / SIMLINK) — 2026-08

Singleton / Trio パイプラインへの新規深層学習系病原性予測ツールの統合状況と設計。

---

## 1. DeNovoSeer — 統合済み (EXPERIMENTAL, 既定OFF)

**Qiu R, Rao X, Jiang H, Li J, Zhao G. "DeNovoSeer: A Deep Learning Framework for
Pathogenicity Prediction of De Novo Mutations." Briefings in Bioinformatics (2026)**
公式実装: https://github.com/dadaxiaoxiao2333/DeNovoSeer

### 概要
- コード領域 **de novo 変異 (DNM) 特化**の病原性予測。ClinVar高信頼アノテーション +
  Gene4Denovo表現型情報のラベリング、ACMG/AMP由来臨床エビデンス + 多源機能
  アノテーション (305特徴量) を統合。
- 半教師あり CNN + dilated CNN ハイブリッド (再構成・対比学習の補助タスク付き)。
- 著者報告: Gene4Denovo 10分割で **AUC 0.876±0.007 / AP 0.881±0.008**。SHAPで特徴量帰属を可視化。

### 本リポジトリでの統合
| 項目 | 内容 |
|---|---|
| 導入 | `scripts/setup/install_denovoseer.sh` — clone + conda env `denovoseer` (CPU torch) + スモークテスト。学習済みチェックポイント10個 (seed42-51) は同梱 |
| 推論 | `scripts/run_denovoseer.py` — 10 seed **ensemble平均 + SD** を出力 |
| Trio | **Step 25** (`RUN_DENOVOSEER=true` で有効)。slivar de novo VCF → ANNOVAR (dbnsfp47a + gnomad41) → スコアリング → `reanalysis/denovoseer/<検体>_denovoseer.tsv/.xlsx` |
| Singleton | 単検体では真のDNM判定不可のため既定では対象外。継承様式不明の希少コーディング候補への適用は `run_denovoseer.py --annovar-txt` を手動実行 (解釈は「DNMと仮定した場合のスコア」) |
| GUI | 「実験的ツール」欄のチェックボックス (Singleton/Trio共通画面) |

### ⚠ 制約 (臨床使用不可の理由 — 必読)
1. **前処理スケーラが未配布**: 公式notebookは KNNImputer + MinMaxScaler を学習データ上で
   fit しており、パラメータを保存していない。新規検体の厳密再現推論は不可能。
2. 本統合の `--annovar-txt` モードは **近似**: 305特徴量のうち dbNSFP47a/gnomAD4.1 で
   取得できるサブセットのみ使用し (カバレッジ率を出力に併記)、バッチ内 min-max
   スケール・欠損0.5補完。**原論文の性能数値はこのモードには適用されない**。
3. regBase系ノンコーディングスコア・VARA・MutPred2 など一部特徴量はローカル未整備。
4. 用途は **de novo 候補の粗い優先順位付けの参考** まで。Tier判定・報告書への
   直接使用は特徴量パリティ検証 (既知P/LP DNMでの再現性確認) が済むまで禁止。

### 検証タスク (導入を「正式」に昇格させる条件)
- [ ] 既知P/LP DNM (ClinVar/Gene4Denovo) 50件 + B/LB 50件で近似モードのAUCを実測
- [ ] `--features` 忠実モード用の前処理パイプライン再現 (公式Data_preprocessing.ipynb準拠)
- [ ] RankVar・Exomiserとのランキング相関確認 (第3ランカーとしての独立性評価)

---

## 2. SIMLINK — 未統合 (コード公開待ち)

**"SIMLINK: 遺伝子-バリアント-特徴量の関連構造をモデル化することでバリアント
病原性予測の精度を向上" Bioinformatics (2026)**

### 概要
- 遺伝子・バリアント・特徴量の関連を **800万トリプレット超の知識グラフ**で明示的に
  モデル化し、線形モデル + GNN で線形・非線形成分を分離学習。
- 著者報告: ClinVar学習・独立テストで、ミスセンス・サイレント両方において
  CADD / AlphaMissense を上回る。ASD関連バリアントで高/低信頼度の区別に有効。

### 統合状況
- **2026-08-11 時点で公式コードリポジトリを確認できず** (GitHub横断検索でヒットなし)。
  論文のData/Code availabilityの確認と公開待ち。
- GUI にはチェックボックスを **無効状態** で設置済み (公開され次第、
  `install_simlink.sh` + `run_simlink.py` + Step 26 を追加して有効化する)。
- 統合時の設計 (予定): RankVar と同じ「第2ランカー群」として VCF→スコアTSV→
  Excel の adapter 形式。ミスセンス+サイレント対応なので、SpliceAI と併せて
  サイレント変異の再評価レーンに配置する価値が高い。

---

## 3. パイプライン内での位置づけ (ランカー群の全体像)

| ランカー | 対象 | 状態 |
|---|---|---|
| Exomiser | 全変異 (表現型優先) | 本番 (第1ランカー) |
| RankVar | rare coding SNV/indel | 本番 (第2ランカー, Step 24) |
| **DeNovoSeer** | **de novo 変異** | **EXPERIMENTAL (Step 25, 既定OFF)** |
| **SIMLINK** | ミスセンス+サイレント | **コード公開待ち** |
| popEVE / AlphaMissense / REVEL 等 | ミスセンス (単一スコア) | 本番 (VEP注釈経由) |

複数ランカーの合意は候補の確度を上げるが、**学習データの重複 (ClinVar循環) による
見かけの合意**に注意。独立性の低いスコア同士の一致を過大評価しない。
