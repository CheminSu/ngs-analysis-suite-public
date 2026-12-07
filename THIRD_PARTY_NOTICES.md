# Third-party software and data / 第三者ソフトウェア・データ

This repository is released under the MIT License (see `LICENSE`), which covers **only the
source code written for this project**. The pipeline calls external tools and annotation
databases that are **not redistributed here**; users must obtain each one themselves and
comply with its own license / terms of use.

本リポジトリの MIT ライセンスは本プロジェクトのソースコードのみに適用されます。
下記のツール・データベースは同梱しておらず、利用者が各自の利用条件に従って取得してください。
**商用利用・臨床検査としての利用には別途契約が必要なものがあります。**

> 表の「条件」は公開時点での目安です。最新の条件は必ず各配布元で確認してください。
> “要確認” は配布元の条件をまだ確定していない項目です。
> `scripts/cnv_wes_pipeline/ecole_cnv.py` は ECOLE 論文の手法に基づく独自実装で、ECOLE のコードは含みません。

## Software

| Tool | Upstream license (目安) | Notes |
|---|---|---|
| Nextflow | Apache-2.0 | |
| BWA-MEM2 | MIT | |
| GATK 4 | Apache-2.0 | |
| DeepVariant / GLnexus | BSD-3-Clause / Apache-2.0 | |
| NVIDIA Parabricks | NVIDIA proprietary (無償) | 再配布不可 |
| Ensembl VEP | Apache-2.0 | |
| CNVkit | Apache-2.0 | |
| Manta | GPL-3.0 | |
| DELLY | BSD-3-Clause | |
| AnnotSV | GPL-3.0 | |
| Exomiser | AGPL-3.0 | |
| PharmCAT | MPL-2.0 | |
| ExpansionHunter | **PolyForm Strict 1.0.0** (Illumina; 非商用のみ・改変物の配布不可) | |
| SpliceAI | **PolyForm Strict 1.0.0** (code) / **CC BY-NC 4.0** (models) | 事前計算スコアも非商用 (下記) |
| Pangolin | GPL-3.0 | |
| PrimateAI-3D, PromoterAI | **PolyForm Strict 1.0.0** (Illumina; 非商用のみ) | |
| SCRAMBLE | **CC BY-NC-SA 4.0** (非商用) | |
| AlphaMissense (code) | Apache-2.0 | 予測スコアは下記 |
| popEVE | GPL-3.0 | |
| ClinCNV, SURVIVOR, WhatsHap, MEGAnE | MIT | |
| HLA-LA | GPL-3.0 | |
| ML-ExonCNV | **CC BY-NC 4.0** (非商用; 商用・SaaS は開発元と別途契約) | `scripts/setup/install_mlexoncnv.sh` は clone 手順のみ |
| SavvyCNV, ExomeDepth, XHMM, eKLIPse, ECOLE, CN-RNN, DECoNT, CNV-Espresso, OFF-PEAK | GitHub 上に LICENSE ファイルなし (2026-12 時点) | 再配布はしない。利用条件は各論文・作者に確認 |

## Annotation databases / scores

| Resource | Terms (目安) | Notes |
|---|---|---|
| ClinVar | Public domain (NCBI) | |
| gnomAD | 公開・自由利用 (配布元の条件を参照) | |
| OMIM | **ライセンス必須** | API キーは各自取得。genemap2 等は同梱しない (`assets/references.manifest.tsv`) |
| HGMD Professional | **有償サブスクリプション** | |
| CADD | 非商用は無償 / 商用は要ライセンス | |
| dbNSFP | academic / commercial で版と条件が異なる | 含まれる個別スコアの条件にも従う |
| REVEL | 要確認 (非商用想定) | |
| SpliceAI precomputed scores | 非商用 (Illumina) | |
| PrimateAI, PromoterAI scores | 非商用 (Illumina) | |
| AlphaMissense predictions | 要確認 (Google DeepMind) | |
| popEVE | 要確認 | |
| ToMMo / jMorp (61KJPN 等) | jMorp 利用規約への同意が必要 | |
| HPO | HPO license | |
| GENCODE / Ensembl | 自由利用 | |
| GIAB (NA12878/HG001, HG002) | Public | ベンチマーク用 |
