# WES CNV解析 アルゴリズム解説（singleton_v2 / 2026-08現在）

対象: `nextflow/workflows/singleton_v2` の CNV 5-caller アンサンブル構成。
すべて**リードデプス（読取り深度）ベース**: 「ある領域のリード数が、正常コントロール集団
(PoN=Panel of Normals) と比べて系統的に少ない/多い」ことからコピー数を推定する。

## 0. 前処理

- Parabricks fq2bam (BWA-MEM互換, GPU) で hg38 整列 + duplicate marking
- auto-downsample: 患者深度が PoN 上限 (Twist: 132x) を超える場合のみ PoN 中央値
  (112x) へ間引き — 深度不一致による系統誤差を防ぐ
- キット自動判定 (t2m=Twist / v6=SureSelect V6 / BML=Nanbyome) で target BED と PoN を
  キット一致のものに切替（Bait不一致は偽陽性CNVの最大要因）

## 1. 各コーラーのアルゴリズム

### GATK gCNV (GermlineCNVCaller)
- **ベイズ階層モデル + 変分推論**。PoNから「各ターゲットの深度の振る舞い」
  （GC・長さ・隠れ系統因子）を学習した denoising モデルを構築 (COHORTモード, 25検体)
- 患者は CASE モードでモデルに当てはめ、隠れマルコフ的に整数コピー数を事後確率つきで出力
- ploidy は DetermineGermlineContigPloidy で染色体ごとに事前推定
- 品質値 QS (DEL≥100 / DUP≥50)・最低3エクソンでフィルタ

### ClinCNV
- 深度を GC 補正 → PoN との**多検体同時正規化** → 尤度ベースのセグメンテーション
- ターゲットごとの copy-ratio の対数尤度スコア (scoreG≥40, 長さ≥3ターゲット)
- 参照 = `.cov`（samtools bedcov -Q3 の平均深度）25検体

### ExomeDepth
- **ベータ二項分布**モデル。PoN候補から患者と深度相関が最も高い検体サブセットを
  自動選択 (select.reference.set) して「最適参照」を合成
- 各エクソンの (患者リード数)/(患者+参照リード数) が期待比率から外れる区間を
  隠れマルコフで結合。小さいCNV（1〜数エクソン）に最も感度が高い
- 参照 = multicov 生カウント行列 25検体

### CNVkit
- ターゲット/アンチターゲット(オフターゲットリード)を別ビン化し、
  PoN から構築した pooled reference (.cnn) と比較して log2比を算出
- **CBS (Circular Binary Segmentation)** でセグメント化 → 整数CNコール
- アンチターゲットを使うためエクソン間の大きなCNVにも部分的に感度あり

### XHMM
- 深度行列 (検体×ターゲット) を **PCA で主成分除去**（キャプチャ効率・GC等の
  系統ノイズを上位成分として引き算）→ z-score 化
- **隠れマルコフモデル (HMM)** で DEL/DIP/DUP の3状態を推定
- 参照 = pon_depth_matrix (CollectReadCounts カウント) 25検体

## 2. アンサンブル統合 (cnv_ensemble_v2)

- 5コーラーのコールを reciprocal overlap でクラスタリングし、
  **2/5コーラー以上**が支持する領域を採用（サイズ≥1kb）
- コピー数・ジゴシティは支持コーラーの中央値ベース
- Tier-Cゲート: 単一コーラーの巨大コール(≥10Mb)は P3 に降格（アーティファクト対策）

## 3. 事後フィルタ・精密化

- **mappability refine**: 低MAPQ(<10)率の高い領域は `low_mappability_suspect` フラグ
  （WES偽DELの主因）→ 直交確認要求
- **BAF concordance**: DEL領域でヘテロSNPのアレル頻度が0.5から偏るか照合（WGSで有効, WESは限定的）
- **集団頻度**: gnomAD-SV / JSV1 の同型CNV頻度でコモンCNVを識別
- **ClassifyCNV**: ACMG 2020 CNVガイドラインの半自動分類 (P/LP/VUS/LB/B)
- **AnnotSV**: 遺伝子・既知症候群・HI/TS(ハプロ不全/トリプロ過敏)注釈
- 臨床候補 = Tier/ACMG/OMIM/頻度から Priority (P1〜P3) を付与

## 4. PoN 設計と leave-family-out（2026-08-20導入）

- Twist PoN v2 = 25検体 (`/data/extradrive1/reference/twist/pon_v2`)
  / SureSelect V6 = 12検体 / Nanbyome = 100検体
- **leave-family-out**: 解析検体と同一家系ルート（記号除去・大文字化した先頭の
  英字+数字ブロック、例 FAM01Fa→FAM01）の検体を ExomeDepth/ClinCNV/XHMM の
  参照から実行時に自動除外。
  理由: 患者や血縁者が参照に入ると、遺伝性CNVが「正常」として打ち消され偽陰性になる
- gCNV/CNVkit は学習済み固定参照のため実行時除外不可 → PoN構築時に家系を入れない運用

## 5. 可視化 (4段階ビューア) の計算

- ①② 点のCN = 2 × 2^(CNVkit log2比)
- ③ per-target推定CN = 2 × (患者深度/患者平均) ÷ mean_i(PoN_i深度/PoN_i平均)
- ④ 正規化深度 = 検体のtarget深度 ÷ その検体の全ターゲット平均（1.0=2コピー相当）
  z = (患者正規化深度 − PoN平均) / PoN標準偏差、|z|≥3 が連続すれば有意
- 詳細は `docs/CNV_VIEWER_MANUAL.md`

## 6. 各コーラーの得意領域（まとめ）

| コーラー | 数理 | 得意 | 弱点 |
|---|---|---|---|
| gCNV | ベイズ+HMM | 中〜大CNV, 系統ノイズ除去 | モデル構築コスト, 小CNV |
| ClinCNV | 尤度セグメンテーション | 臨床向けバランス型 | 参照品質依存 |
| ExomeDepth | ベータ二項+最適参照 | **1〜数エクソン** | 大CNVの分割 |
| CNVkit | pooled ref + CBS | 中間領域(アンチターゲット) | WESでの小CNV |
| XHMM | PCA+HMM | ノイズ除去後の小〜中CNV | PCAが真のCNVも削る事あり |

一致原則: **小さいCNVは ExomeDepth/XHMM、大きいCNVは gCNV/ClinCNV/CNVkit が支持し、
2コーラー以上の一致 + ④Read-depthビューでの裏取り + 直交検証(MLPA/qPCR)** で確定する。
