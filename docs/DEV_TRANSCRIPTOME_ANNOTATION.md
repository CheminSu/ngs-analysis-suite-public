# Developmental-context-aware variant prioritization (Advanced Analysis)

旧称: Age / Tissue / Isoform-aware Variant Annotation。**Variant + Phenotype + Where (tissue) + When (developmental window) + Which isoform** を候補 prioritization 層として実装する。ACMG/AMP の病原性分類そのものとは混ぜない (発現が合うだけで pathogenic にはできず、発現データが無いことで病原性を否定もしない)。

**追加日: 2026-09-10** — `scripts/dev_transcriptome/` + `scripts/gui/advanced_analysis_gui.py`

## 1. 目的

「LoF だから PVS1」だけでは粗すぎる場面がある。ClinGen の splicing recommendation が示すとおり、
MANE Select という単一 reference transcript だけでは疾患生物学の複雑性を表現しきれない。
特に小児・新生児疾患では **成人 GTEx 中心の annotation では足りず**、
胎児 → 新生児 → 乳児 → 小児 → 成人 の developmental transcriptome を独立レイヤーとして持つ必要がある。

このモジュールは既存の病原性判定 (ACMG / Exomiser / RankVar / Clinical sheet / 統合レポート) を
**置き換えず**、その上に

> 「この患者の、この組織の、この発達時期に、この variant が実際に機能的影響を与えるか？」

を評価する補助軸を重ねる。

```
Variant
  ↓ MANE Select / MANE Plus Clinical
  ↓ 全 isoform への annotation
  ↓ 疾患関連組織を決定
  ↓ tissue-specific transcript expression
  ↓ exon PSI
  ↓ developmental-stage expression
  ↓ fetal / neonatal / infant / child / adult
  ↓ disease onset との整合性
  ↓ 最終 variant interpretation (補助)
```

## 2. データレイヤー

| 層 | 内容 | データ源 | 生成物 (RES_DIR) |
|---|---|---|---|
| GENE | MANE Select / Plus Clinical, APPRIS principal, TRIFID, canonical, 全 isoform | MANE v1.5, APPRIS current (GRCh38), VEP 115 CSQ | `mane.tsv.gz`, `appris.tsv.gz` |
| VARIANT | transcript ごとの consequence / IMPACT / exon 番号 / CDS 内外 / NMD 予測 | VEP CSQ + GENCODE v44 exon 構造 | `gencode_v44_{exons,transcripts}.tsv.gz` |
| TISSUE | brain / heart / liver / kidney / muscle / testis / ovary / lung / skin / blood_immune / gi / pancreas / endocrine / adipose / vascular / fibroblast | 患者 HPO → HPO 上位臓器系 (`resources.HPO_SYSTEM_TO_TISSUE`) | — |
| EXPRESSION (成人) | 遺伝子 median TPM (54 組織)、transcript median TPM、isoform fraction、exon PSI proxy | GTEx v8 RNASeQC / RSEM (GENCODE v26)、HPA consensus (VEP dbNSFP) | `gtex_v8_gene_median_tpm.tsv.gz`, `gtex_v8_transcript_median_tpm.tsv.gz`, `gencode_v26_exons.tsv.gz` |
| DEVELOPMENT | 7 臓器 (brain, cerebellum, heart, kidney, liver, testis, ovary) × 4wpc→senior; 脳 8pcw→40y の遺伝子 + exon RPKM | evodevo (Cardoso-Moreira et al. 2019 Nature, E-MTAB-6814), BrainSpan RNA-seq (GENCODE v10/hg19 → hg38 liftover) | `evodevo_gene_organ_stage_rpkm.tsv.gz`, `brainspan_gene_stage_rpkm.tsv.gz`, `brainspan_exon_stage_rpkm.tsv.gz` |
| PHENOTYPE | 患者発症時期、疾患 onset、HPO、Exomiser phenotype score | samplesheet / GUI 入力、phenotype.hpoa + genes_to_phenotype、統合レポート Exomiser Top | `hpo_gene_onset.tsv.gz` |

RES_DIR = `/data/extradrive3/reference/dev_transcriptome/` (環境変数 `DEV_TRANSCRIPTOME_DIR` で変更可)。
`python scripts/dev_transcriptome/build_dev_resources.py` が全部をダウンロードして構築する (GTEx transcript TPM 3.6 GB の
ストリーム処理に 10–20 分)。`--only mane,appris,...` で部分構築、`--force` で再構築。

### 発達時期の集約

| bucket | evodevo | BrainSpan |
|---|---|---|
| fetal | 4–20 wpc | 8–38 pcw (early <13 / mid 13–24 / late 25–38 も別列) |
| neonatal | newborn | **サンプル無し** (最近傍 = infant/fetal で代用し rationale に明記) |
| infant | infant | 4–10 mos |
| child | toddler, school | 1–12 yrs |
| adolescent | teenager 系 | 13–19 yrs |
| adult | youngAdult 〜 senior | ≥21 yrs |

HPO onset → bucket: Antenatal/Embryonal/Fetal → fetal, Congenital/Neonatal → neonatal, Infantile → infant,
Childhood → child, Juvenile → adolescent, Adult 以降 → adult (`resources.ONSET_HP_TO_STAGE`)。

## 2b. 生物学的時間窓 (biological window of pathogenicity)

診断年齢 ≠ 発症年齢 ≠ 病態が成立した時間窓。`context_window.py` が HPO 各項目に時間を与える:

| HPO の種類 | 既定の窓 | 例 |
|---|---|---|
| 構造・形態異常 (malformation / aplasia / dysplasia / microcephaly / cleft / hypospadias / 先天性心疾患 …) | 胎児期 | HP:0000047 尿道下裂、HP:0002144 脊髄係留 |
| 新生児期の機能的症状 (seizure / hypotonia / encephalopathy / apnea …) | 患者発症時期 (既定 新生児) | HP:0001250 |
| 神経発達 (developmental delay / ID / autism / regression) | 乳児 + 小児 | HP:0001263 |
| 小児期に顕在化 (short/tall stature, cardiomyopathy, hearing, retina …) | 患者発症時期 (既定 小児) | HP:0000098 |

窓 = 各項目の時期 ∪ 指定発症時期 (重み 1.0)、隣接時期は 0.5。D と I は窓内の最大で評価、onset 一致 (P) は窓の中核時期と疾患 onset の最短距離。`patient_context.json` の `hpo_onset` (項目別) と `window` (明示) で上書き。GUI ①タブの「HPO × 時間」表で編集できる。

## 2c. in silico 層 (ClinGen 較正)

`insilico.py`: Pejaver 2022 (ClinGen SVI) の較正閾値で tier 化し V にする。

| ツール | PP3 supporting / moderate / strong | BP4 supporting / moderate |
|---|---|---|
| REVEL | ≥0.644 / ≥0.773 / ≥0.932 | ≤0.183 / ≤0.016 |
| BayesDel_noAF | ≥0.13 / ≥0.27 / ≥0.50 | ≤−0.18 / ≤−0.36 |
| CADD phred | ≥25.3 / ≥28.1 / — | ≤22.7 / — |
| AlphaMissense | ≥0.792 / ≥0.906 / ≥0.990 | ≤0.169 / ≤0.099 |
| SpliceAI ΔS max | ≥0.2 / ≥0.5 / — | ≤0.1 / — |

LoF は NMD 予測で PVS1 相当 (1.0)、NMD 回避で moderate (0.7)、canonical splice でも SpliceAI <0.2 なら supporting。tier → strong 1.0 / moderate 0.85 / supporting 0.7 / 不定 0.45 / BP4 0.2–0.1。複数ツールの最良 tier を採る (ACMG 分類本体の single-tool 規則は分類側で守る)。

## 2d. 発生期 isoform 再アノテーション

Patowary et al. 2024 Science (developing human neocortex long-read; 214,516 isoform、72.6% が GENCODE v33 未登録) の SQANTI3 GTF (CDS 付き) を `build_dev_isoforms.py` で hg19→hg38 に liftover (213,426 transcripts, 0.5% drop) し、`dev_isoform_reannotate.py` が候補変異を VEP `--gtf` で再アノテーション (533 変異で約 30 秒)。出力列: fetal_consequence / fetal_transcript / fetal_tx_category (FSM/ISM/NIC/NNC) / VZ・CP counts / fetal_more_severe_than_MANE / fetal_novel_isoform_exonic。MANE より重く HIGH/MODERATE になる変異は V を胎児 isoform の tier×0.9 で再評価し ③ にフラグ (例: SMC5 の 5'UTR 変異が ISM isoform では frameshift、VZ 34.5 counts)。

## 2e. 拾いたい型 (discovery_categories)

①発生期特異的 exon (BrainSpan PSI 胎児 ≥0.5 かつ成人 ≤0.25) ②組織特異的 isoform (関連組織 fraction ≥0.5 かつ他組織中央値の 2 倍) ③MANE 非 coding だが別 isoform / 胎児 isoform で coding ④splice (SpliceAI ≥0.2 or splice consequence) ⑤exon usage の偏った LoF (関連組織 PSI ≥0.8 かつ他組織 ≤0.3、または関連組織 PSI ≤0.3) ⑥胎児期高発現遺伝子 (胎児 ≥5 RPKM かつ胎児/成人 ≥3)。

## 2f. PoC 評価 (`compare_rankings.py`)

従来 ranking (統合レポート Ranking、Exomiser、RankVar) と development-aware ranking を検体ごとに比較し `cohort_ranking_summary.{tsv,md}` と `cohort_ranking_comparison.tsv` を出す。Primary endpoint = top-10 の変化 (overlap, Spearman ρ, rescued: 従来 >20 位 → 10 位以内, demoted)、secondary = strong candidate 数、exploratory = 追加診断率。既知遺伝子は `patient_context.json` の `known_genes` かディレクトリ名から。

## 2g. 追加軸 (2026-09-10 深夜): Spatiotemporal Phenotype-to-Variant Prioritization

```
Relevance = MolecularImpact [PREDICTED] × Spatiotemporal [OBSERVED] × PhenotypeMechanism
  MolecularImpact  = V (ClinGen 較正 in silico tier; ClinVar / gnomAD AF / コホート再出現 / AR carrier で調整; AlphaGenome AVI は pred_* 列)
  Spatiotemporal   = gmean(T 組織, D 時間窓, I isoform/PSI, C 胎児 cell type)   ※ 各 ≥0.25 の床 (低発現 ≠ 除外)
  PhenotypeMech.   = gmean(G 遺伝子–疾患, P = mean(onset 一致, HPO 意味的類似, Exomiser, RankVar), M 疾患機序)
  blind_score      = V(ClinVar なし) × Spatiotemporal × gmean(P(onset+HPO のみ), M)   ← 既知病的変異を伏せた検証用
```

| 軸 | 実装 | データ | 区分 |
|---|---|---|---|
| cell type (C) | `context_layers.CellTypeLayer`; HPO 名 → 関連クラスター (`resources.HPO_KEYWORD_TO_CELLTYPES`); 発現細胞率/50% | Polioudakis 2019 Neuron 胎児皮質 GW17–18 (16 クラスター, ≥10% 細胞で発現の遺伝子のみ) | OBSERVED |
| 疾患機序 (M) | `mechanism_score`: LoF(NMD)×HI=1.0 / NMD 回避×DN-GOF=0.9 / LoF×DN-GOF 遺伝子=0.4 / missense×DN-GOF=1.0 / missense×HI=0.7 / AR het=0.5 (trans or hom=1.0) | ClinGen HI score, pLI, LOEUF (VEP dbNSFP), 統合レポート Gene_Mechanism / Mechanism_Variant / MOI | 疾患側 |
| HPO 意味的類似 | `HpoSimilarity`: 患者 HPO と遺伝子の HPO 注釈 (genes_to_phenotype) の ancestor-Jaccard best-match 平均 | HPO | 表現型側 |
| 位相 (患者背景) | `PhaseLayer`: WhatsHap phased VCF から同一遺伝子内 2 変異の cis/trans; AR で trans → M=1.0 | `<results>/phasing/*phased.vcf.gz` | PATIENT |
| trajectory / 時間的一致 | `trajectory` + `temporal_concordance`: 週単位の発現曲線からピーク時期、窓と比較 (一致/先行/遅延) | evodevo fine stages | OBSERVED |
| 臓器間ネットワーク | 代謝系遺伝子 (Pathway_System) は肝 TPM でも T を評価 (肝→代謝物→標的臓器) | GTEx | OBSERVED |
| 治療接続 | 統合レポートの Pathway_Actionability / Pathway_State を列に保持 | — | — |
| AlphaGenome Atlas | `alphagenome_layer.py` (venv `~/miniconda3/envs/alphagenome_venv`, API key `~/.alphagenome_api_key`); AVI + RNA_SEQ / SPLICE_* / ATAC / DNASE / POLYADENYLATION (SNV のみ, キャッシュ) | AlphaGenome Atlas (2026-09-08) | PREDICTED |

設計原則: ①予測 (PREDICTED) と実測 (OBSERVED) を別ブロックに分け AI 予測同士で自己補強しない、②ACMG 分類と候補 ranking を分ける、③低発現を除外条件にしない (床 0.25 + フラグ)、④診断年齢でなく病態成立の窓を見る、⑤MANE だけでなく発生期 isoform を見る、⑥将来 WGS の regulatory / deep-intronic へ (AlphaGenome)、⑦最終的に患者 RNA で検証。

未実装 (次段階): single-cell isoform (Patowary の single-cell TALON)、ASE / X 不活化 (患者 RNA が必要)、protein isoform (long-read proteogenomics)、regulatory element (WGS)、患者 RNA の aberrant splicing / outlier (DROP 等)。

## 3. スコア

```
Score = V × G × T × D × I × P        (各 0–1; 不明は 0.5 で補完し unknown_components に記録)
relevance_geomean = Score^(1/6)
bio_time_axis_TxDxI = T × D × I      → 高整合 ≥0.5 / 中整合 0.2–0.5 / 低整合 <0.2 / T,D,I の 2 つ以上不明で評価不能
```

| 成分 | 定義 |
|---|---|
| V variant | LoF = 1.0 (NMD 回避 = 0.7)、missense = max(REVEL, AlphaMissense, CADD/40)、splice = max(SpliceAI, 0.3)、その他 = max(SpliceAI, 0.1)。ClinVar P/LP → ≥0.9、B/LB → ≤0.1、conflicting は中立。gnomAD AF (レポート値、無ければ VEP の gnomAD4.1 joint / MAX_AF) が >5% で ×0.05、>1% で ×0.3、>0.1% で ×0.7 |
| G gene–disease | GenCC definitive/strong・既知疾患遺伝子 (軸C Known) = 1.0、OMIM 関連 0.9、moderate 0.7、limited/disputed 0.4、関連なし 0.2 |
| T tissue | 疾患関連組織群の GTEx 遺伝子 TPM (群内平均の最大) → log10(TPM+1)/log10(11): 10→1.0, 1→0.29, 0.1→0.05 |
| D development | 関連臓器 (evodevo + 脳なら BrainSpan) で「時間窓内の発現 / 全時期最大」(窓が無ければ発症時期、それも無ければ小児期最大)。発症時期に ≥5 RPKM なら ≥0.7、<0.5 RPKM なら ≤0.2。複数臓器は平均。発症時期未指定なら小児期 (胎児〜小児) の最大で評価 |
| コホート再出現 | `cohort_recurrence.py <cohort dir>` で作る `cohort_recurrence.tsv` に載る、コホートの 20% 以上かつ 3 検体以上で再出現する変異は V×0.1 (整列アーティファクト / gnomAD に無い常在 indel。例: PEX5 chr12:7190512 の 44 bp 欠失は 13/13 検体で hom) |
| I isoform | 脳関連 & BrainSpan exon あり → 発症時期の exon PSI proxy; なければ GTEx 関連組織の exon PSI proxy; なければ primary transcript の isoform fraction |
| P phenotype | onset_match = 1 − \|患者 stage − 疾患最早 stage\| / 5、Exomiser Pheno_Score、RankVar (`reanalysis/rankvar/rank_var.tsv` の遺伝子 rank r → 1/(1+ln r)) の平均、下限 0.1。HPO 未登録なら Exomiser/RankVar は不使用 |
| AR carrier | Inheritance_Mechanism が carrier なら V×0.5 |

整合性ラベルは T・D・I のうち値がある成分の幾何平均相当で判定 (骨格・皮膚系で D が無くても不利にならない)。exon PSI の分母は変異座標をゲノム上で跨ぐ transcript のみ (RSEM の断片 transcript で希釈しない; FBN1 の例で 0.5→1.0)。

**患者コンテキスト**: `<results>/dev_transcriptome/patient_context.json` (`{"onset": "neonatal", "hpo": [...], "tissues": [...]}`) があれば CLI 引数省略時の既定。GUI ② タブでコホート一括編集・保存・全件実行できる。

primary transcript の優先順位: MANE Select > MANE Plus Clinical > APPRIS PRINCIPAL > Ensembl canonical > 最大 IMPACT。

NMD 予測 (frameshift / stop_gained): 最終 exon、または最終 exon–exon junction の上流 ≤50 nt なら **NMD escape**、
それ以外は **NMD predicted** (GENCODE v44 に無い transcript は unknown)。

### exon PSI の定義 (重要な限界)

- GTEx: `PSI(exon, tissue) = Σ TPM(その exon 座標を含む transcript) / Σ TPM(遺伝子の全 transcript)` — **transcript 定量からの proxy**であり junction read PSI ではない。
- BrainSpan: `PSI = exon RPKM / gene RPKM` (両者長さ正規化済、1 でクリップ)。
- splice region (exon 境界 ±50 bp) の intron 変異は、隣接 exon の中点で PSI を評価。深部 intron は NA。

## 4. 使い方

GUI (ランチャ「バリアント解析」カード **Advanced Analysis**、または `./launch_ngs_suite.sh advanced [results_dir]`):

1. ① 入力・実行: results_dir を指定 → sample / VEP VCF / 統合レポート / HPO を自動検出
2. 患者コンテキスト: 発症時期 (胎児/新生児/乳児/小児/思春期/成人 or 年齢 `3m`, `2y`)、疾患関連組織 (HPO から自動チェック、編集可)
3. 対象 variant: **AF フィルタ後の希少変異 全件 (DV ∪ GATK, 約 3–4 千件; 既定・推奨)** / 統合レポートの優先変異 (約 500–1,200 件) / Clinical sheet 全件 / カスタム表・VCF。③型 (MANE 非 coding → 胎児 isoform coding) の探索は SpliceAI/ClinVar/HGMD に依存しない AF フィルタ後全件を入力にする
4. ▶ 解析実行 → ③ 出力タブに Variant_Summary が表示され、xlsx / md をワンクリックで開ける
5. ② 説明タブに概念・スコア・データ源・限界を記載

CLI:

```bash
python scripts/dev_transcriptome/dev_aware_annotate.py \
    --results-dir /media/.../<sample>/Result \
    --onset neonatal --tissues brain,kidney \
    [--source af_vcf|report|clinical_sheet] [--variants my.tsv|my.vcf.gz] [--max-variants 6000] [--out-dir ...]
```

## 5. 出力 (`<results>/dev_transcriptome/`)

| ファイル | 内容 |
|---|---|
| `<sample>_dev_aware_annotation.xlsx` | README_説明 / **Variant_Summary** (1 variant 1 行: primary transcript, NMD, 組織 TPM, exon PSI, 発達プロファイル, onset, V/G/T/D/I/P, score, 整合性, rationale) / **Transcript_Detail** (1 transcript 1 行: MANE, APPRIS, TRIFID, exon, NMD, GTEx tx TPM, isoform fraction) / **Tissue_Expression** (variant × 組織群) / **Developmental_Expression** (variant × 臓器 × 時期; BrainSpan exon PSI 行を含む) / Onset_Consistency / Patient_Context |
| `.html` | ブラウザ用まとめ: 患者コンテキスト、整合性分布、上位 40 変異 (行クリックで rationale・発達期プロファイル・全 isoform 展開)。`--render-html <base>` で既存出力から再生成可 |
| `.tsv`, `.transcripts.tsv` | 同内容のフラット表 |
| `.context.json` | HPO → 組織マッピング、発症時期の根拠、リソース版、スコア式 |
| `.md` | 整合性分布と上位 30 の要約 |

## 6. 限界

- GTEx は成人 (20–70 歳) のみ。evodevo は 7 臓器、BrainSpan は脳のみで新生児期サンプルが無い。
- BrainSpan は GENCODE v10 / hg19 (liftover)、GTEx transcript は GENCODE v26 → VEP 115 の新規 transcript には GTEx 値が無い。
- 骨格・眼・耳・craniofacial は bulk RNA が無く、線維芽細胞で代替または評価不能。
- スコアは研究用の補助指標。臨床判定は ACMG/AMP と専門医の総合判断に従う。
- 将来: junction read ベース PSI (GTEx junction counts / Mazin 2021 の発達期 PSI)、Descartes 胎児 single-cell、
  HPA single-cell、SpliceVault、isoform-resolved constraint の統合。
