# cnv_wes_pipeline — WES read-count → CNV 数理パイプライン

WES のターゲット別リードカウントから、ライブラリサイズ・GC・マッパビリティを
補正し、参照コホートに対する log2 コピー比を求め、CBS 風セグメンテーションで
区間化して CNV（欠失 / 重複）をコール・スコアリングする独立スクリプト群です。
caller 依存なし。pandas / numpy / scipy / statsmodels / matplotlib のみ（Python 3.11）。

```
cnv_wes_pipeline/
├── cnv_wes_pipeline.py     # 本体（load→QC→normalize→ref→log2→GC補正→segment→call→score→plot）
├── generate_demo_data.py   # toy コホート生成（CN1欠失/CN3重複を注入）
├── README.md
└── tests/
    ├── test_math.py          # log2→CN 変換・性染色体ベースライン・正規化
    ├── test_segmentation.py  # CBS が注入イベントを復元 / chrX偽陽性ゼロ
    └── test_plot.py          # 累積座標・chromosome view PNG 出力
```

## 入力（4 TSV）

| ファイル | 必須列 |
|---|---|
| `counts.tsv` | `sample_id, chrom, start, end, target_id, gene, raw_count` |
| `target_annotation.tsv` | `chrom, start, end, target_id, gc, mappability, exon_length` |
| `sample_metadata.tsv` | `sample_id, batch, sex, affected_status` |
| `chrom_sizes.tsv` | `chrom, size` |

`chrom` は `1` / `chr1` / `X` いずれの表記も `chr1` / `chrX` に正規化されます。

## 数式

**1. ターゲット QC とウェイト** — コホート平均カウント・CV を求め、
低深度(<20)・低マッパビリティ(<0.9)・短エクソン(<50bp)・極端GC(<0.25 or >0.75)・
高CV(上位5%) を `qc_flag` 付与。ウェイト

$$w_j = \frac{1}{1 + \mathrm{CV}_j}$$

**2. ライブラリサイズ正規化** — サンプル $i$ の総リード $L_i$、コホート中央値で揃える：

$$n_{ij} = \frac{c_{ij}}{L_i} \times \mathrm{median}_i(L_i)$$

**3. 参照コホートと期待値** — 同一バッチかつ自分以外、可能なら非罹患者を優先
（<20 例なら全コホートにフォールバック）。常染色体は全参照、**chrX/chrY は性別一致
参照のみ**で期待値を計算（混合性別による男性 chrX 偽欠失を回避）：

$$e_{ij} = \mathrm{median}_{k \in \mathrm{Ref}(i)} \, n_{kj}$$

**4. log2 コピー比 と robust z**：

$$r_{ij} = \log_2\!\frac{n_{ij} + 1}{e_{ij} + 1}, \qquad
z_{ij} = \frac{r_{ij} - \mathrm{median}_j(r)}{1.4826 \cdot \mathrm{MAD}_j(r) + \varepsilon}$$

**5. GC 補正** — サンプルごとに $r$ vs GC を LOWESS(frac=0.3) で平滑化し残差を採用：

$$r^{\text{corr}}_{ij} = r_{ij} - \mathrm{LOWESS}(r_{ij} \mid \mathrm{GC}_j)$$

**6. 性染色体ベースライン** $b$（PAR は hg38）：

| | chrX | chrY |
|---|---|---|
| female | 2 | 除外 |
| male | 非PAR 1 / PAR 2 | 1 |
| autosome | 2 | — |

**7. CBS 風セグメンテーション** — 各 (sample, chrom) で分割統計を最大化する位置 $t$ を再帰二分割：

$$T(t) = \frac{|\mu_{\text{left}} - \mu_{\text{right}}|}
{\sqrt{\sigma^2_{\text{left}}/n_{\text{left}} + \sigma^2_{\text{right}}/n_{\text{right}} + \varepsilon}}$$

$T > 3.0$ かつ両側 ≥3 ターゲットで分割。隣接区間は中央値差 <0.15 でマージ。

**8. CNV コール** — 区間中央値 log2 から連続コピー数、整数化：

$$\mathrm{CN}_{\text{cont}} = b \cdot 2^{\,\mathrm{median}(r^{\text{corr}})}, \qquad
\mathrm{CN}_{\text{int}} = \max(0, \mathrm{round}(\mathrm{CN}_{\text{cont}}))$$

判定: `median_log2 ≤ -0.35` → **DEL**、`≥ 0.25` → **DUP**、その他 NEUTRAL。female chrY は除外。

**9. 品質スコアと信頼度**：

$$Q = 100 \cdot \sigma\!\big(1.5|\bar r| + 0.3\log(1{+}n) - 2\,\mathrm{MAD} - 1.5\,f_{\text{lowmap}} - 1.5\,f_{\text{lowdepth}} - 2\,f_{\text{batch}}\big)$$

`batch_recurrence` は同一バッチ peers のうち 50% 相互オーバーラップで同型 CNV を持つ割合
（反復＝アーティファクト）。信頼度ラダー（重い順）:
**ReviewRequired**（臨床レスキュー遺伝子／強制レビュー、直交確認必須） >
**HardFail**（segdup/多型支配・反復・low_map>0.5・weak single-exon） >
**LowConfidence**（n_targets<3 / mad>0.25 / 各種フラグ） > **High**（クリーン）。

## 注釈・分類・確認層（`cnv_annotate.py`）

各セグメントに、可能なら**外部ベストツールの出力を取り込み**、無ければ**透明な内製フォールバック**で注釈を付与（全入力は任意）：

1. **病原性・ACMG/ClinGen分類**（Riggs et al. Genet Med 2020）— `--strvctvre-bed`/`--cadd-sv-bed`/`--cnvoyant-bed`
   で data-driven スコアを overlap 取込。内製は ClinGen 用量感受性遺伝子（HI/TS）・遺伝子数・サイズ・
   syndrome重複から簡易ACMG点数→5段階（Pathogenic〜Benign）。本番は ClassifyCNV/AnnotSV に委譲。
2. **BAF統合**（VizCNV; Du et al. Genome Med 2025）— `--baf`（het-SNP TSV）。区間内 het の脱落/偏り（|BAF-0.5|）で
   `DEL_supported`/`DUP_supported`、深度中性+het脱落で **copy-neutral LOH** を検出。
3. **in-silico確認 polisher**（DECoNT, Genome Res 2022 / CNV-espresso, NAR 2022）— `--insilico-verdicts` で
   外部ML判定を適用、無ければ深度分離+BAF一致で `confirm_prob`・`insilico_reject` を内製算出。
   **HMZDupFinder**（Du et al. NAR 2024）として単一遺伝子・CN≥4 の `intragenic_hom_dup` をフラグ。

### ECOLE（per-exon Transformer caller; Mandiracioglu et al. Nat Commun 2024）

`ecole_cnv.py` は ECOLE の帰納バイアス（染色体上の exon 列を Transformer encoder で系列処理し、
各 exon を neutral/DEL/DUP に分類）を忠実に実装した別モジュール（**唯一 PyTorch 依存**、
コア本体は torch 非依存）。GPU（CUDA/MPS）があれば**自動で使用**（`--device` で上書き可）。

```bash
# 学習（高信頼セグメントをラベル源に＝ECOLE流「high-confidence callsで学習」）
python ecole_cnv.py train   --bins results/normalized_bins.tsv --labels labels.tsv --out ecole.pt
# 推論 → per-exon を連結し verdict 形式で出力
python ecole_cnv.py predict --bins results/normalized_bins.tsv --model ecole.pt --out ecole_calls.tsv
# パイプラインが取込（確認ソース＝ecole）
python cnv_wes_pipeline.py ... --ecole-calls ecole_calls.tsv
```

`--ecole-calls` は**本物の学習済みECOLE出力（per-exon）も、本モジュールのverdict出力も**両対応。
本環境の PyTorch は CPU ビルドのため GPU は使えないが、コードは GPU 環境でそのまま GPU 実行する。

## 出力

- `normalized_bins.tsv` — ターゲット別 norm_count / expected_count / log2_ratio_raw / log2_ratio_gc_corrected / z_score / weight / qc_flag
- `cnv_segments.tsv` — 区間ごとの cn_continuous / cn_integer / cnv_type / quality_score / confidence / filter_reason / **segdup_frac / polymorphic_frac / clinical_rescue / needs_orthogonal_confirmation / region_flags / acmg_cnv_score / acmg_cnv_class / dosage_genes / strvctvre / cadd_sv / cnvoyant / n_het / baf_dev / baf_state / baf_supports_cnv / confirm_prob / confirm_source / insilico_reject / intragenic_hom_dup** / gene_list
- `excluded_targets.tsv` — 一次セグメント化から除外した全ターゲット（exclusion_reason / clinical_rescue）。**盲点を可視化し無言ドロップを防ぐ**
- `orthogonal_confirmation.tsv` — MLPA/array/long-read 確認推奨の DEL/DUP（臨床レスキュー遺伝子等）
- `sample_qc.tsv` — 検体ノイズ σ / QC 状態 / 同性参照数、bait_check (PASS/WARN/FAIL) / expected_kit / inferred_kit (2026-09-06)
- `bait_check.json` / `.tsv` (`cnv_bait_check.py`) — 捕捉キット・参照 BED・PoN の整合。キットごとの固有領域深度比 (共通領域=1) と判定
- `<sample_id>.png` / `.pdf` — chromosome view（bin 散布 + セグメント線、DEL=青 / DUP=赤、Low/HardFail/ReviewRequired は破線、±閾値線）

## 実行例

```bash
# デモコホート生成（CN1欠失 S001/chr7、CN3重複 S002/chr16 を注入）
python generate_demo_data.py --out demo/

# パイプライン実行
python cnv_wes_pipeline.py \
  --counts demo/counts.tsv \
  --target-annotation demo/target_annotation.tsv \
  --sample-metadata demo/sample_metadata.tsv \
  --chrom-sizes demo/chrom_sizes.tsv \
  --outdir results/

# シングルトン / 少数コホート: 正常パネル(panel of normals)を参照に指定
python cnv_wes_pipeline.py \
  --counts proband_counts.tsv \
  --target-annotation target_annotation.tsv \
  --sample-metadata proband_meta.tsv \
  --chrom-sizes chrom_sizes.tsv \
  --reference-counts panel_counts.tsv \
  --reference-metadata panel_meta.tsv \
  --outdir results/

# 難領域フィルタ: segdup / 多型CNV BED, mappability 閾値, 臨床レスキュー遺伝子
python cnv_wes_pipeline.py ... \
  --segdup-bed segmental_dups.bed \
  --polymorphic-bed dgv_gold.bed \
  --mappability-threshold 0.9 \
  --clinical-rescue-genes my_panel_genes.txt \
  --outdir results/

# ClinGen dosage リスト (HI=3 / TS=3 を dosage 感受性集合に追加) と bait/BED 点検の結果を渡す (2026-09-06)
python cnv_wes_pipeline.py ... \
  --clingen-dosage /data/extradrive3/reference/clingen/ClinGen_gene_curation_list_GRCh38.tsv \
  --bait-check cnv_wes_inputs/bait_check.json \
  --outdir results/

# 捕捉キット / 参照 BED / PoN の整合点検 (samtools bedcov, 10–20 秒)。FAIL は --bait-check で High → ReviewRequired
python cnv_bait_check.py --bam sample.bam --target-bed targets.bed --ref-counts panel_counts.tsv \
  --kit twist=Twist_Comprehensive_Exome_Covered_Targets_hg38.bed --kit nanbyome=Nanbyome.bed --kit ssv6=Exome-Agilent_V6.bed \
  --sample S1 --out-prefix cnv_wes_inputs/bait_check      # → bait_check.json / bait_check.tsv (PASS / WARN / FAIL)

# target BED に遺伝子列が無い (Twist 3 列 BED) とき: GENCODE exon BED で遺伝子名を付与してから解析
python prep_cnv_wes.py ... --gene-bed gencode_v44_exons_hg38.bed.gz

# テスト
python -m pytest tests/ -q
```

`--reference-counts` / `--reference-metadata` で外部正常パネルを与えると、
パネル検体は各クエリの参照に常に加わり（性別一致も適用）、出力には現れません。
参照が `MIN_REFERENCE`(=3) 未満のクエリは**無言のNaNではなく明示エラー**になります。

デモでは注入した 2 件のみが High 信頼度で復元されます
（S001/chr7 → cn_integer=1 DEL、S002/chr16 → cn_integer=3 DUP）、chrX 偽陽性 0。

## 難領域の扱い（Rajagopalan et al. 2020 準拠）

WES の read-depth CNV は segmental duplication・pseudogene 相同・低マッパビリティ・
copy-number polymorphic 領域で非常に不安定です。Rajagopalan, Murrell, Luo & Conlin,
*Genome Medicine* 2020 ([10.1186/s13073-020-0712-0](https://doi.org/10.1186/s13073-020-0712-0))
は、**低マッパビリティ exon を呼び出し前に除外**すると反復領域由来の偽陽性が激減する一方
（exon の ~4.5% を除外）、疾患遺伝子 exon の ~0.6% は短鎖NGSで本質的に評価不能で、
一律フィルタは **SMN1/SMN2・HBA1/HBA2・STRC** 等を無言の盲点にする、と報告しています。

本実装の方針は **「除外するが記録する（exclude-but-record）」**:

1. **除外して記録** — `mappability < --mappability-threshold`(既定0.9) / segdup BED 重複≥0.5 /
   平均深度<10 / female chrY のターゲットを一次セグメント化から除外し、**全件を
   `excluded_targets.tsv` に出力**（理由・臨床レスキュー該当フラグ付き）。無言ドロップは一切なし。
2. **臨床レスキュー遺伝子** — `CLINICAL_CNV_RESCUE_GENES`（SMN1, SMN2, HBA1, HBA2, STRC,
   PMS2, CYP21A2, NEB, GBA, NCF1, CYP2D6 …; `--clinical-rescue-genes` で追加可）に該当する
   除外ターゲットは**別途 per-gene 評価**され、`confidence=ReviewRequired` /
   `needs_orthogonal_confirmation=True` で必ず可視化（`orthogonal_confirmation.tsv`）。
   High には決して昇格させず、**MLPA / array / long-read での直交確認**を促す。
3. **領域アノテーション** — `--segdup-bed` / `--polymorphic-bed`（DGV gold / gnomAD-SV common 等）
   を与えると各セグメントに `segdup_frac` / `polymorphic_frac` を付与。支配的(>0.5)なら HardFail
   （ただし臨床レスキュー遺伝子は ReviewRequired に格下げ）。スコアにも減点として寄与。
4. **single-exon CNV** — CBS は `MIN_TARGETS_SEG=3` なので **1 ターゲットだけの DEL/DUP は segment にならず NEUTRAL に吸収される**
   (`single_exon`/`weak_single_exon` 分岐は rescue 遺伝子の個別評価経路でしか届かない)。注目遺伝子に限り
   `cnv_single_exon_check.py --bins normalized_bins.tsv --segments cnv_segments.tsv --genes <panel|GENE1,...>` で
   1 ターゲットずつ log2 / 検体σ換算 / 隣接 / コホート再現を並べて点検する (candidate/weak は MLPA/qPCR 確認前提)。

## 堅牢化（修正履歴）

- **シングルトン無言NaNの解消** — 参照が <`MIN_REFERENCE`(3) のクエリは明示エラー。
  外部正常パネルを `--reference-counts/--reference-metadata` で供給可能。
- **type ↔ cn_integer の整合** — DEL は CN<baseline、DUP は CN>baseline を保証（境界の矛盾行を排除）。
- **female chrY 等の除外** — ベースライン None のターゲットはセグメント化**前**に除去。
- **robust z-score** — 自分を除外・性染色体は性別一致・MAD 下限 `MAD_FLOOR`(0.05) で発散防止。
- **加重セグメント統計** — 区間 log2 は target weight=1/(1+CV) で加重（中央値/平均）。
- **難領域は exclude-but-record** — `mappability<0.9` / segdup / 低深度 ターゲットを一次呼び出しから
  除外しつつ全件記録。臨床レスキュー遺伝子は ReviewRequired で必ず可視化（無言ドロップを排除）。
- **SVD/PCA denoising（CNV信号保護型）** — CoNIFER(Krumm 2012)/XHMM(Fromer 2012)流に
  log2行列の系統成分を除去。ただし**「高分散かつ密(participation ratio高=多サンプルに分散)」な
  成分のみ**除去し、スパースなCNV信号は保護。`--no-pca-denoise`で無効化、`--pca-components N`で固定除去。

## 感度・特異度ベンチマーク（`benchmark.py`）

多数のCNVを注入したコホート＋ truth で sens/precision/FDR/F1 を測定（measure→improve駆動）。

```bash
python benchmark.py build --out bench/ --n-events 40 [--n-latent 6 --latent-strength 0.25]
python cnv_wes_pipeline.py --counts bench/counts.tsv ... --outdir bench/out/
python benchmark.py eval --segments bench/out/cnv_segments.tsv --truth bench/truth.tsv
```

SVD denoise の実測効果（40検体・40 CNV注入）:

| データ | 設定 | sensitivity | precision | F1 |
|---|---|---|---|---|
| クリーン | baseline | 1.00 | 0.87 | 0.93 |
| クリーン | denoise+有意性ゲート（自動的に無害） | 1.00 | 0.87 | **0.93** |
| バッチバイアス | baseline | 0.50 | 0.10 | 0.16 |
| バッチバイアス | +SVD denoise（6密成分除去） | 0.85 | 0.42 | 0.56 |
| バッチバイアス | +有意性ゲート | 0.85 | **0.53** | **0.65** |

→ 系統バイアスが無ければ何も削らず無害、有れば自動検出して感度・特異度を大きく改善。
**per-sample有意性ゲート**（|Δlog2|·√n / σ_sample < 閾値 → HardFail; `--min-significance`）が
ノイジー検体の偽陽性を追加で抑制（precision 0.42→0.53）。

## Chromosome view（洗練版・VizCNV流）

`plot_chromosome_view`（出版品質）: denoised log2 散布を**染色体別配色**、セグメントを
**DEL=青/DUP=赤・confidence別スタイル**（High実線/ReviewRequired点線/Low破線）で描画、
High/Review 呼び出しには **CN・遺伝子/ACMGクラスのラベル**を付与、凡例・閾値線つき。
`--baf` を与えると下段に **BAFパネル**が付き、CNV区間下のアレル不均衡/LOH を可視化。

## 限界

- **read-depth のみ**。BAF/対立遺伝子情報を使わないため、コピー中性 LOH や均衡転座は検出不可。
- **segdup・pseudogene 相同・低マッパビリティ**（SMN1/SMN2, HBA1/HBA2, STRC, 17p13.3 等）は
  read-depth では信頼できる絶対コピー数を出せない。本実装は ReviewRequired として可視化するが、
  確定には **MLPA / array / long-read / gap-PCR** 等の直交法が必須。
- 参照コホートが小さい（<20）と全コホートフォールバックで力価が落ちる（パネル供給を推奨）。
- 混合性別コホートの chrX/chrY は性別一致参照が前提。性別誤記があると破綻する。
- 単一エクソン CNV は LowConfidence / HardFail 止まり。CBS の最小 3 ターゲット制約により小さなイベントは見落とし得る。
- 絶対コピー数は参照中央値を 2 倍体と仮定。腫瘍純度・倍数性は未補正。
- mappability 一律フィルタは感度と特異度のトレードオフ。閾値は `--mappability-threshold` で調整可。

## References（実装の根拠）

- **従来標準/置換**: Miller DT et al. *AJHG* 2010（CMA first-tier）; Gross AM et al. *Genet Med* 2019; Testard Q et al. *J Med Genet* 2022; Birnbaum R et al. *Clin Genet* 2026.
- **分類・報告基準**: Riggs ER et al. *Genet Med* 2020;22:245（constitutional CNV分類）; Raca G et al. *Genet Med* 2023（NGS germline SV）.
- **古典 exome caller**: Plagnol V et al. *Bioinformatics* 2012（ExomeDepth）; Fromer M et al. *AJHG* 2012（XHMM）; Krumm N et al. *Genome Res* 2012（CoNIFER）; Jiang Y et al. *NAR* 2015（CODEX）; Talevich E et al. *PLoS Comput Biol* 2016（CNVkit）.
- **偽陽性/mappability**: Rajagopalan R et al. *Genome Med* 2020;12:14（low-mappability除外）.
- **現在の本命**: Babadi M et al. *Nat Genet* 2023（GATK-gCNV）; Lemire G et al. *AJHG* 2024（大規模臨床実装）; Hahn E et al. *npj Genom Med* 2025.
- **read-depth以外/再解析**: Demidov G et al. *npj Genom Med* 2024 / *EJHG* 2024（Solve-RD SV）; Laurie S et al. *Nat Med* 2025.
- **ML/補助**: Mandiracioglu B et al. *Nat Commun* 2024（ECOLE）; Tan R et al. *NAR* 2022（CNV-espresso）; Du H et al. *NAR* 2024（HMZDupFinder）; Schuetz RJ et al. *Sci Rep* 2024（CNVoyant）.
- **可視化/BAF**: Talevich 2016（CNVkit）; Krause J et al. *BMC Bioinformatics* 2024（CNVizard）; Du H et al. *Genome Med* 2025（VizCNV: BAF/trio/haplotype-aware）.
