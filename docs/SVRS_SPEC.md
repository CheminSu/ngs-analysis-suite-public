# SVRS — Spatiotemporal Variant Relevance Score: 実装仕様 (2026-09-10)

研究仮説: **疾患原因 variant は「一般的に機能影響が大きい variant」ではなく、患者の病態が成立する発生時期・組織・細胞・isoform において機能影響を生じる variant である。** 目的は pathogenicity をもう一つ作ることではなく *patient-specific biological relevance* を推定し、候補を再 ranking すること。SVRS は ranking tool、ACMG/AMP は下流の classification tool。

## 1. ファイル構造

```
scripts/dev_transcriptome/
  resources.py              リソース定義 (組織群 / 時期 / cell type マップ / HPO→組織・cell type)
  build_dev_resources.py    OBSERVED atlas 構築 (MANE, APPRIS, GENCODE, GTEx, BrainSpan, evodevo, HPO onset, fetal celltype)
  build_dev_isoforms.py     発生期皮質 isoform GTF (Patowary 2024) hg19→hg38 + meta
  context_window.py         患者層: 時間付き HPO → 病態成立の窓 (variant を見ない)
  context_layers.py         cell type / 疾患機序 / HPO 意味的類似 / 位相 / trajectory・時間的一致
  insilico.py               PREDICTED: ClinGen 較正 tier (REVEL/BayesDel/CADD/AlphaMissense/SpliceAI)
  alphagenome_layer.py      PREDICTED: AlphaGenome Atlas (AVI + modality; venv 隔離, API key, cache)
  dev_isoform_reannotate.py 発生期 isoform への VEP 再アノテ
  dev_aware_annotate.py     本体: 入力検出 → 各層 → 3 ブロック乗算 + SVRS 加算 → xlsx/html/tsv/json/md/sqlite
  svrs.py                   SVRS 100 点モデル + ablation + blind (既存 TSV の再採点 CLI)
  svrs_db.py                SQLite export (annotation DB)
  compare_rankings.py       従来 vs dev-aware (top-10 overlap, ρ, rescued/demoted, 既知遺伝子順位)
  validate_hidden.py        既知診断例で causal variant を伏せた Top-k / MRR / median rank (方法別・ablation 別)
  cohort_recurrence.py      コホート再出現 (アーティファクト) 表
scripts/gui/advanced_analysis_gui.py   GUI (①入力・HPO×時間 ②一括 ③説明 ④出力)
```

入力: singleton_v2 の results dir (VEP VCF, 統合レポート, samplesheet HPO, WhatsHap phased VCF, RankVar)。患者層は `dev_transcriptome/patient_context.json` または `--patient-tsv` (列: `hpo_id  onset  known_gene`)。

## 2. 患者層 (variant を見ずに決める)

```
HPO (+ 項目別 onset) + 発症時期 + 先天/出生前所見
   → 病態成立の窓 W(t) = {fetal, neonatal, infant, child, adolescent, adult} の重み (中核 1.0, 隣接 0.5)
   → 臓器 (HPO 上位臓器系 → GTEx/evodevo/BrainSpan 組織群)
   → cell type (HPO 名 → 胎児皮質クラスター: 小頭症/皮質形成 → vRG/oRG/IP、てんかん → ExN/In、白質 → OPC …)
```

## 3. Biological Context Atlas (OBSERVED)

gene × transcript × exon × tissue × cell × stage を保持 (SQLite `context_atlas` は long 形式):

| 層 | 粒度 | データ |
|---|---|---|
| gene expression | 組織 × 成人 | GTEx v8 median TPM |
| gene trajectory | 臓器 × 週 (4wpc→senior) | evodevo (Cardoso-Moreira 2019) |
| gene / exon | 脳 × 時期 | BrainSpan (gene RPKM, exon RPKM → PSI proxy) |
| transcript | 組織 × 成人 | GTEx RSEM (isoform fraction, exon PSI proxy: 座標を跨ぐ transcript のみ分母) |
| cell type | 胎児皮質 16 クラスター | Polioudakis 2019 (% cells) |
| isoform (発生期) | 胎児皮質 long-read | Patowary 2024 (SQANTI3 GTF+CDS, VZ/CP counts) |

## 4. Transcript annotation

VEP 115 の全 transcript (MANE Select / Plus Clinical / APPRIS / canonical / 全 protein-coding) + 発生期 isoform GTF での再アノテ。MANE より重い consequence (intronic → 胎児 isoform で coding/splice) は A.coding に反映し ③ にフラグ。

## 5. PREDICTED 層 (A) と OBSERVED 層 (B) を分離

AVI / AlphaGenome modality / SpliceAI / REVEL / AlphaMissense / CADD / BayesDel は **A** のみ。GTEx / BrainSpan / evodevo / scRNA / long-read は **B** のみ。AI 予測同士を独立証拠として二重取りしない (A 内でも最良 tier を採用)。

## 6. SVRS 配点

| ブロック | 点 | 小項目 (点) | データ無し | 低証拠 | 高証拠 |
|---|---|---|---|---|---|
| A 分子影響 | 30 | AVI 10 · coding 5 · splicing 5 · regulatory 5 · 保存性 5 | 中立 40% | 床 15% | 満点 |
| B 時空間 | 30 | 組織 6 · cell type 6 · 発達時期 8 (時間的一致 ±1) · isoform 5 · PSI 5 | 中立 40% | 床 15% | 満点 |
| C 表現型 | 20 | HPO 類似 10 · onset 5 · 特異性 5 | 中立 | 床 | 満点 |
| D 機序 | 15 | 遺伝形式 5 · 分子機序 5 · validity 5 | 中立 | 床 | 満点 |
| E 集団/背景 | 5 | AF 2.5 · 位相 1 · 分離 1.5 (singleton は中立) | — | — | — |

ハードフィルタは **コホート再出現** (A ≤6) のみ。ClinVar P/LP → A ≥24、B/LB → A ≤8 (blind では不使用)。

## 7. Ablation と検証

- ablation: `svrs_baseline` (A−AVI + C + D + E) → `+alphagenome` → `+tissue` → `+stage` → `+isoform` → `+celltype` → `svrs_full` (=`+onset`)。各段階の順位を列に保持。
- `validate_hidden.py`: Dataset A (診断済み) で causal variant を伏せ (blind)、方法別に Top-1/3/5/10・MRR・median rank。
- `compare_rankings.py`: Dataset B (未診断) で従来 top-50 外 → SVRS top-10 の rescued を抽出、発生期特異的 exon / alternative transcript / splice / 高使用 exon の LoF を重点確認 → 患者 RNA (RT-PCR / RNA-seq / long-read) → ACMG。

## 8. SNV / indel / SV の経路

SNV: AlphaGenome Atlas lookup (事前計算) + VEP + SpliceAI。indel: Atlas 対象外 → SpliceAI + consequence (pred_ag_note に記録)。SV/CNV/STR: 既存パイプライン (dosage / ClinGen) のまま、将来 SVRS の B/D で統合。

## 9. Phase 2

WGS (promoter / enhancer / deep intronic / UTR / alternative first exon / poly-A) + AlphaGenome、連続時間モデル TemporalRelevance = ∫ E_g(t) I_i(t) P_e(t) W_p(t) dt、single-cell isoform、患者 RNA (aberrant splicing / outlier / ASE)。

## 10. svrs_mvp (~/デスクトップ/svrs_mvp) との対応 — 2026-09-11

MVP は「参照データを AI 予測で埋めない・欠測を報告する・順位補正は保守的に」を徹底した最小実装で、本パイプラインとは相補的に使う。

| MVP の原則 | 本パイプラインでの対応 |
|---|---|
| 使用率は exon PSI > transcript fraction > junction の 1 指標だけ (PSI と fraction を二重加点しない) | `svrs.py` B_usage (10 点) に統合、`usage_metric_used` 列に採用指標を記録 |
| inheritance / mechanism conflict、QC review なら補正ゼロで候補は保持 | `svrs_gate` 列 (conflict:mechanism / qc:cohort_recurrent) → B ブロックは中立値のみ |
| 同点は最下位順位 (保守的) | 全 SVRS 順位を tie-worst に変更 |
| 欠測は減点しないが coverage を必ず報告 | context.json / HTML 見出しに層別データ充足数、`exact_window_usage` (窓内の実測 PSI があった候補数) |
| window は臨床レビュー済みが前提、unreviewed は加点しない | `window_review_status` (reviewed / unreviewed(auto)) を context・manifest・HTML に記録。MVP 側では auto 窓は加点されない |
| baseline に AlphaMissense 等が含まれるなら AVI 融合を拒否 | `baseline_contains_alpha_family = true` を明示 (統合レポート Ranking は AlphaMissense/REVEL/CADD/SpliceAI を使用)。AVI は表示・A ブロック内でのみ扱い、独立証拠として二重取りしない |
| 入力・コードの SHA-256 と環境を manifest に | `<base>.run_manifest.json` |
| GRCh38 のみ、liftover しない | VEP VCF の chr1 長で assembly 検査、GRCh37 は停止 |
| 正解ラベルは ranking 入力の外に置く | `export_mvp_bundle.py` は labels.tsv をバンドル外に出力; `validate_hidden.py` の known_genes は採点に使わない |

`export_mvp_bundle.py <base> --out <dir>` で本パイプラインの実データ (VEP 全 transcript、BrainSpan exon PSI、GTEx exon PSI proxy / transcript fraction / gene TPM、患者 HPO・窓) を MVP の 6 表に変換でき、`python3 -m svrs validate/run/benchmark` がそのまま走る (CASE05 で確認、REF 照合込み 0.6 秒)。

