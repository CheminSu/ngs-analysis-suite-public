# NGS Analysis Suite

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A523.10.0-brightgreen.svg)](https://www.nextflow.io/)

**臨床 WGS/WES 解析パイプライン + 統合 GUI スイート**
Clinical whole-genome / whole-exome sequencing analysis pipeline with an integrated GUI suite.

---

## Overview / 概要

An end-to-end clinical NGS analysis platform for rare-disease diagnostics, supporting
**Trio** (proband + parents) and **Singleton** analysis from FASTQ or VCF start points.
It couples a reproducible **Nextflow (DSL2) pipeline** with a **PyQt5 desktop GUI suite**
so that non-programmers can run and inspect the full workflow.

希少疾患診断向けの一気通貫 NGS 解析基盤。FASTQ / VCF いずれからも **Trio / Singleton** 解析が可能で、
再現性のある **Nextflow パイプライン** と **PyQt5 GUI** を統合しています。

### Analysis modules / 解析モジュール

| Domain | Tools |
|---|---|
| Alignment / QC | BWA-MEM2, GATK BQSR, FastQC, MultiQC |
| SNV/Indel calling | DeepVariant (GPU), GATK HaplotypeCaller, GLnexus joint genotyping |
| Annotation | Ensembl VEP, SpliceAI, Pangolin, AlphaMissense, REVEL, CADD, popEVE, PromoterAI |
| Structural variants (SV) | Manta, DELLY, Smoove, SURVIVOR merge |
| Copy-number (CNV) | CNVkit, GATK gCNV, SavvyCNV, EXCAVATOR2, clinCNV + standalone read-depth pipeline |
| Repeats / mobile elements | ExpansionHunter, MEGAnE, SCRAMBLE |
| Phasing | WhatsHap |
| Mosaic / mtDNA | Mutect2 mosaic, mtDNA (chrM shifted) analysis, eKLIPse |
| Prioritization | Exomiser, ACMG SF, ClinVar, HPO-driven ranking |
| Pharmacogenomics | PharmCAT, HLA-LA |
| Reporting | Integrated clinical report + interactive dashboards |

---

## Repository layout / 構成

```
ngs-analysis-suite/
├── nextflow/                  # Nextflow DSL2 pipeline (v6.4.0)
│   ├── main.nf                #   entry point — trio / singleton / vcf_* modes
│   ├── nextflow.config        #   parameters + profiles (conda/docker/singularity/gpu)
│   ├── conf/                  #   base / resource / profile configs
│   ├── workflows/             #   trio, singleton, singleton_v2, vcf_start
│   ├── subworkflows/          #   qc, alignment, variant_calling, sv, cnv, phasing, …
│   ├── modules/               #   75 process modules (local)
│   ├── bin/                   #   helper scripts on the pipeline PATH
│   └── docs/                  #   pipeline-specific configuration notes
│
├── scripts/                   # Analysis scripts + GUI
│   ├── gui/                   #   PyQt5 desktop suite (16 GUIs + launcher)
│   ├── cnv_wes_pipeline/      #   standalone read-depth CNV caller for WES (+ tests)
│   ├── active/                #   production analysis / reporting scripts
│   ├── lib/, modules/         #   shared libraries
│   ├── ontology/              #   pathway/system two-tier ontology
│   └── tests/                 #   pytest suite
│
├── trio_pipeline_package/     # Packaged trio workflow
├── tests/                     # Repository-level tests (data-hygiene guard) + test runner
├── docs/                      # Install / CLI / troubleshooting / reproducibility / release
├── config/                    # Shared configuration
├── docker/  Dockerfile  docker-compose.yml
└── .github/                   # CI workflows
```

---

## The pipeline / パイプライン

### Quick start

```bash
cd nextflow

# Trio, from FASTQ, using conda environments
nextflow run main.nf -profile conda,local --mode trio --input samplesheet.csv

# Singleton, from FASTQ, with GPU (DeepVariant)
nextflow run main.nf -profile docker,gpu --mode singleton --input samples.csv

# Start from called VCFs (skip QC / alignment / calling)
nextflow run main.nf -profile conda --mode vcf_trio --input vcf_samplesheet.csv

# CI smoke test with bundled minimal data
nextflow run main.nf -profile test,conda
```

### Modes

| Mode | Description |
|---|---|
| `trio` | Family-based analysis (proband + parents), full pipeline from FASTQ |
| `singleton` | Single-sample analysis, full pipeline from FASTQ |
| `vcf_trio` | Trio analysis starting from VCF (skips QC/align/call) |
| `vcf_singleton` | Singleton analysis starting from VCF |

### Samplesheet (FASTQ mode)

```csv
sample,fastq_1,fastq_2,family_id,role,sex
proband,/path/R1.fq.gz,/path/R2.fq.gz,FAM001,proband,male
father,/path/R1.fq.gz,/path/R2.fq.gz,FAM001,father,male
mother,/path/R1.fq.gz,/path/R2.fq.gz,FAM001,mother,female
```

### Profiles

`conda` · `docker` · `singularity` · `gpu` · `local` · `test` · `clinical_minimal`

Requirements: **Nextflow ≥ 23.10.0** and one of conda / Docker / Singularity.
See `docs/INSTALL.md` and `nextflow/docs/` for reference-file setup (FASTA, VEP cache, known-sites).

### Clinical_sheet output (Singleton Pipeline v2)

Singleton v2 emits a **single-sheet clinical Excel** (`*_Clinical_sheet.xlsx` under
`results/excel/`) containing only the variants that matter for review: those inside
an **exon or within ±10 bp of an exon boundary** (near-splice region).
**DeepVariant and GATK calls are combined** (union), with a **Caller** column marking
`DV` / `GATK` / `BOTH`. Each row carries:

- **Basic**: chromosome, position, rsID, reference allele, alt allele, gene,
  consequence, HGVSc/HGVSp, exon, zygosity, caller
- **QC / Depth**: read depth (DP), genotype quality (GQ), VAF/AB, QUAL, FILTER
- **Deleteriousness**: CADD, REVEL, AlphaMissense, SpliceAI
- **Frequency**: gnomAD AF, **ToMMo (Japanese, 61KJPN) AF** — filled by tabix lookup
  when VEP lacks the ToMMo field
- **Clinical DB**: ClinVar (+ disease), HGMD (+ phenotype), OMIM (+ disease)

Generator: `scripts/clinical_sheet.py` (reuses the VEP-CSQ parser from
`vcf_to_excel_pysam.py`). Controlled by params `run_clinical_sheet` (default `true`)
and `clinical_sheet_pad` (default `10` bp). Also exposed in the Singleton v2 GUI
(module checkbox + a "Clinical_sheet生成" button that rebuilds the sheet from an
existing `Result/`). See `docs/CLINICAL_SHEET.md`.

---

## The GUI suite / GUI スイート

A PyQt5 desktop front-end (`scripts/gui/`) that drives the pipeline and result exploration
without the command line.

```bash
cd scripts/gui
./launch_ngs_suite.sh            # main launcher
./launch_ngs_suite.sh singleton  # singleton pipeline GUI
./launch_ngs_suite.sh trio       # trio pipeline GUI
./launch_ngs_suite.sh sv         # SV analysis GUI
./launch_ngs_suite.sh cnv        # CNV analysis GUI
./launch_ngs_suite.sh family     # family / inheritance GUI
./launch_ngs_suite.sh ped        # PED creator
./launch_ngs_suite.sh settings   # environment settings
```

Components: launcher, pipeline (trio/singleton), SV, CNV, repeat/ME, family/inheritance,
PED creator, result summary, column selector, IGV launcher, and an environment/settings dialog.
Requires **Python 3.10+** and **PyQt5**.

---

## Standalone CNV WES pipeline

`scripts/cnv_wes_pipeline/` — a mathematical read-depth CNV caller purpose-built for WES,
with SVD denoising that protects true CNV signal, ACMG scoring, BAF integration, an
ECOLE-based caller, orthogonal-evidence separation, and a pytest suite.

```bash
cd scripts/cnv_wes_pipeline
python cnv_wes_pipeline.py --help
pytest tests/
```

---

## Documentation / ドキュメント

| File | Contents |
|---|---|
| `docs/INSTALL.md` | Installation & reference setup |
| `docs/DEPLOYMENT.md` | 配布・別ハードでの実行 (DL→ハード検出→参照DB取得) |
| `docs/DIAGNOSTIC_TIERING_FRAMEWORK.md` | 診断トリアージ (T1/T2/T3 × 変異型 × ClinGen) |
| `docs/CLI_REFERENCE.md` | Command-line reference |
| `docs/pipeline_v6_overview.md` | Pipeline architecture overview |
| `docs/TROUBLESHOOTING.md` | Common issues |
| `docs/reproducibility.md` | Reproducibility & versioning |
| `docs/RELEASE_PROCEDURE.md` | Release process |
| `CHANGELOG.md` | Change history |
| `docs/CLINICAL_DISCLAIMER.md` | Clinical-use disclaimer |

---

## Data & privacy / データとプライバシー

- This repository is **source code only**. Patient data, reference genomes, and result
  outputs are never committed and are excluded by `.gitignore`.
- Example sample names in code/docs (`FAM001`, `SAMPLE001`, `HG002` …) are
  pseudonyms or public reference samples. `tests/test_repository_hygiene.py` fails CI if
  genomic data files, private IP addresses, or credentials are committed.
- Put institution-specific sample-ID patterns in `.git/info/exclude` (untracked) rather
  than in `.gitignore`.
- Do **not** add clinical reports, VCF/BAM/FASTQ, or `*_integrated_clinical_report.*`
  files to this repository.

---

## Testing / テスト

```bash
pip install -r requirements.txt
bash tests/run_all.sh          # hygiene guard + Python unit tests (no patient data needed)
bash scripts/tests/run_tests.sh   # Bash unit tests
```

See `tests/README.md`.

---

## License / ライセンス

Source code: **MIT License** (`LICENSE`).
External tools and annotation databases (OMIM, HGMD, CADD, dbNSFP, SpliceAI scores, …) are
**not included** and keep their own terms — some forbid commercial use or require a
separate agreement. See `THIRD_PARTY_NOTICES.md`.

## Citation / 引用

If you use this software, please cite it as described in `CITATION.cff`
(GitHub: "Cite this repository").

---

## Disclaimer / 免責

Research and clinical-support software. **Not a medical device.** All variant
interpretations require review by a qualified professional. See
`docs/CLINICAL_DISCLAIMER.md`.
