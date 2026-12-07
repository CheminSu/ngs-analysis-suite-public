# 診断トリアージ・フレームワーク (Diagnostic Tiering Framework)

Singleton/Trio パイプラインの全出力を、**診断収率の高い順の3段階**に整理し、
実際の運用（どの出力を見て、何を根拠に、どう振り分けるか）へ落とし込むための仕様。

本フレームは3つの独立した軸の重ね合わせで表現する:

- **軸A — 診断ティア**: `1:既知病的変異` → `2:既知疾患遺伝子の新規変異` → `3:新規疾患遺伝子`
- **軸B — 変異型**: `SNV/indel` / `CNV` / `SV` / `mtDNA` / `repeat伸長` / `非コード`
- **軸C — 遺伝子–疾患妥当性 (ClinGen/GenCC)**: `Definitive/Strong/Moderate` → 軸Aのティア2、`Limited/Disputed/None` → ティア3候補

> 軸Aは「変異の証拠の強さ」、軸Cは「遺伝子の疾患関連の確からしさ」。この2つは直交する。
> 例: *既知遺伝子(軸C=Definitive)の新規LoF変異(軸A根拠=PVS1)* はティア2。
> 同じLoFでも *遺伝子が軸C=Limited* ならティア3候補として研究トラックへ。

---

## 1. 全体像 (Tier × VariantType マトリクス)

各セルは **「入力となる既存パイプライン出力」** と **「振り分けルール」** を持つ。

| 軸B \ 軸A | **T1: 既知病的** | **T2: 既知遺伝子の新規変異** | **T3: 新規疾患遺伝子** |
|---|---|---|---|
| **SNV/indel** | ClinVar P/LP・HGMD DM 完全一致 (`clinvar/`, HGMD annot) | ACMG PVS1/PS/PM/PP + 表現型一致 (`exomiser/`, `acmg`, `vus_watchlist/`, `high_damage/`) | 軸C=Limited/None の候補 → GeneMatcher |
| **CNV** | ClassifyCNV=P/LP・既知症候群座位 (`cnv/classifycnv/`, `cnv/ensemble/`) | ClinGen HI/TS≥2 遺伝子への新規CNV (`cnv/*_annotsv`) | 未確立遺伝子の欠失/重複 |
| **SV** | 既知病的SV・遺伝子融合 (`sv/annotsv/`) | 既知遺伝子を破壊する新規SV | 新規構造多型 |
| **mtDNA** | MITOMAP confirmed・既知病的 (`mtdna/*_acmg.tsv`) | McCormick ACMG P/LP新規 + heteroplasmy | 新規mtDNA-疾患関連 |
| **repeat伸長** | Stranger 既知病的伸長 (`repeat/stranger/`) | 既知遺伝子の境界域伸長 | 新規リピート遺伝子 |
| **非コード** | 既知病的スプライス/プロモーター | SpliceAI/PromoterAI 高スコア新規 (`spliceai_local/`, `promoterai/`) | 新規調節領域 |

---

## 2. ティア判定ルール (運用の核)

### T1 — 既知病的変異 (最優先・即診断)
**根拠**: 変異レベルでの既報一致。遺伝子妥当性を問わない(既に疾患登録済)。
- SNV/indel: ClinVar `CLNSIG` = Pathogenic/Likely_pathogenic（★2以上推奨）、HGMD `DM`。
- CNV/SV: ClassifyCNV = P/LP、AnnotSV known pathogenic、既知微欠失症候群座位。
- mtDNA: MITOMAP `Confirmed`、`mtdna_acmg` = P/LP。
- repeat: Stranger が病的レンジ判定。
- **出力**: `clinvar/`, `acmg_sf/`(二次的所見), `mtdna/*_acmg.tsv`, `cnv/classifycnv/`。
- **アクション**: 表現型・遺伝形式・分離を確認し確定診断へ。

### T2 — 既知疾患遺伝子の新規変異 (再解析の主戦場)
**ゲート**: 軸C(遺伝子–疾患妥当性) = **ClinGen/GenCC Definitive/Strong/Moderate** かつ 表現型(HPO)一致。
- SNV: ACMG criteria (PVS1=LoF, PS3, PM1/2/5, PP2/3) を満たす新規変異。
  computational: REVEL / CADD / **AlphaMissense** / **popEVE** / SpliceAI / PromoterAI。
- CNV/SV: ClinGen **HI≥2** (欠失) / **TS≥2** (重複) の遺伝子に掛かる新規イベント。
- **出力**: `exomiser/`(HPO駆動ランク), `vus_watchlist/`, `high_damage/`, `snv_unified/`,
  `spliceai_local/`, `promoterai/`, `cnv/*_annotsv`(HI/TS列)。
- **アクション**: ACMG分類確定 → 分離解析/機能評価 → 診断 or VUS保留(定期再解析)。

### T3 — 新規疾患遺伝子の確立 (研究トラック)
**条件**: 変異の証拠は強い(LoF/de novo等)が、軸C = **Limited/Disputed/None**。
- **出力**: `high_damage/`(強い機能喪失) ∩ 既知疾患DB無し、constraint (pLI>0.9 / LOEUF最下位)。
- **アクション**: GeneMatcher/matchmaking、コホート、機能実験、モデル動物。ClinGen curation へ。

---

## 3. 軸C — 遺伝子–疾患妥当性ゲート (T2/T3の分岐)

パイプラインに既に存在するソースで判定する:
- **ClinGen HI/TS**: `ClinGen_haploinsufficiency_gene.bed` / `ClinGen_triplosensitivity_gene.bed`
  (AnnotSV/ClassifyCNV経由、HI/TS: 3=十分, 2=新興, 1=乏, 0=なし)。
- **GenCC**: AnnotSV `GenCC_disease` 列。
- **OMIM**: `OMIM_morbid` / `OMIM_phenotype` / `OMIM_inheritance`。
- **constraint** (妥当性の補助): gnomAD `pLI` / `LOEUF_bin` / DDD HI%。

| 判定 | HI/TS | GenCC | OMIM | → 軸A |
|---|---|---|---|---|
| 確立 | 3 | Definitive/Strong | morbid=yes | **T2** |
| 新興 | 2 | Moderate | morbid=yes | **T2**(慎重) |
| 未確立 | 0–1 | Limited/Disputed | morbid=no | **T3候補** |

---

## 4. 横断層 (全ティアに直交)

- **QC/前提**: coverage/uniformity (`qc/`), コンタミ (VerifyBamID), 性別/ROH/近親性 (`roh/`), 祖先。
- **二次的所見**: ACMG SF v3 (`acmg_sf/`) — 主訴と独立に T1 として常時報告。
- **薬理ゲノム**: PharmCAT (`pharmcat/`), HLA (`hla/`) — 診断軸とは別レーン。
- **モザイク/体細胞**: `mosaic/`, `me_insertion/`(MEI) — 各ティアに低VAFトラックとして併走。
- **フェージング**: WhatsHap (`phasing/`) — compound het の cis/trans 判定に T2 で使用。

---

## 5. 再解析ループ (非直線性)

ティアは一方向ではない。以下で繰り上がる:
1. T1で未解決 → T2 → T3 を順に評価。
2. **定期再解析**: ClinVar/HGMD更新で VUS→P (T2→T1)、新規遺伝子確立で T3→T2。
3. 変異型を跨ぐ **second hit** 探索: 既知遺伝子のSNVが1つ → 反対アレルのCNV/SV/非コードをT2内で横断検索 (`sv_cnv_integrated/`)。

---

## 6. 統合レポートとの対応

`generate_singleton_v2_report.py` の既存タブがこのフレームに対応:
- **Disease_Hypotheses** シート = T1/T2 の HPO駆動ランク。
- **CNV_Tier / SV_Tier** (P0_Critical/P1_VeryHigh/P2_High) = 軸B×軸A の CNV/SV 実装。
- **ACMG_SF** = 横断層(二次的所見)。**mtDNA** = 軸B(mtDNA)。**VUS_Watchlist** = T2保留。

> 実装メモ: 本ドキュメントは既存の P0/P1/P2 語彙・ClinGen HI/TS・GenCC・ClassifyCNV を
> 統合ビューへ整理したもの。運用ゲート/T3抽出/横断突合は `scripts/diagnostic_tiering.py`
> が後処理で具体化し、統合Excelに追記する。

---

## 7. 実装ステータスと運用ゲート (`diagnostic_tiering.py`)

`generate_singleton_v2_report.py` が Excel 生成後に `diagnostic_tiering.py` を自動実行し、
以下3シートを統合レポートへ追記する（`AD/AR/XL/LoF_Constrained` と `SV_Tier/CNV_*` を突合）。

| ID | セル/課題 | 実装 | 出力シート | ルール |
|----|-----------|------|-----------|--------|
| G1 | 軸C を表示→**ゲート化** | ✅ | **Tier_Overview** | 各SNV候補に T1/T2/T3 と `Gene_Validity(軸C)` を付与。既知疾患遺伝子(`Disease_Gene`/ClinVar/HGMD)→T2適格、未確立+constraint(pLI>0.9/LOEUF<0.35)→T3候補 |
| G2 | **T3 明示出力** | ✅ | **T3_NovelGene_Candidates** | HIGH-impact/damaging × gnomAD<1e-4 × 未確立遺伝子 × constraint → Mouse/Zebrafish 表現型付きで GeneMatcher 提出用 |
| G3 | 変異型跨ぎ **second hit** | ✅ | **Cross_Type_SecondHit** | 同一遺伝子に damaging SNV と CNV/SV(`SV_Tier`/`CNV_Deletions/Duplications`)が併存 → 二段階/複合ヘテロ候補 |
| G4 | 実装ステータス明記 | ✅ | 本節 | — |

判定関数(要約): `is_known_pathogenic`(T1) → `known_disease_gene`(軸C, T2/T3分岐) →
`is_damaging`(IMPACT=HIGH / AlphaMissense / popEVE / REVEL≥0.5 / CADD≥25 / SpliceAI≥0.5) →
`is_rare`(gnomAD_AF) → `is_constrained`(pLI/LOEUF)。

**既知の限界 / 今後**: 軸Cは現状 `Disease_Gene` 列をプロキシに判定。GenCC/ClinGen の
`Definitive/Strong/Moderate/Limited/Disputed` の粒度が列挙され次第、`known_disease_gene()`
をその分類優先へ差し替える(TODO)。
