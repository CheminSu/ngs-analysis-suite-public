# Nextflow Module IO Contract

This document specifies the input/output channel types, file formats, and
version constraints for every Nextflow module in the NGS pipeline v6.

---

## Global Conventions

| Item | Value |
|------|-------|
| Reference genome | GRCh38 (Broad `assembly38`) |
| Coordinate system | 1-based, closed intervals (VCF/BED) |
| VCF specification | VCF 4.2 |
| Compression | bgzip (NOT gzip) for all `.vcf.gz` |
| Indexing | tabix `.tbi` for VCF; `.bai` for BAM |
| Meta map | `val(meta)` is a Groovy map with at minimum `meta.id` (sample ID) |
| Versions | Every process emits `path "versions.yml"` in nf-core format |

### Container Digests

| Label | Image | Tag |
|-------|-------|-----|
| `container_parabricks` | nvcr.io/nvidia/clara/clara-parabricks | 4.6.0-1 |
| `container_glnexus` | ghcr.io/dnanexus-rnd/glnexus | v1.4.1 |
| `container_vep` | ensemblorg/ensembl-vep | release_115.0 |
| `container_happy` | jmcdani20/hap.py | v0.3.12 |

---

## Module Contracts

### 1. FASTQC

**Purpose:** Per-read quality control.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `reads` | `tuple val(meta), path(reads)` | FASTQ (.fastq.gz) |
| Output | `html` | `tuple val(meta), path("*.html")` | HTML report |
| Output | `zip` | `tuple val(meta), path("*.zip")` | FastQC zip archive |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_low`, `conda_wes`
- **Tool:** FastQC 0.12.1

---

### 2. FASTP

**Purpose:** Adapter trimming, quality filtering, PE read QC.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `reads` | `tuple val(meta), path(reads)` | Paired FASTQ (.fastq.gz) |
| Output | `reads` | `tuple val(meta), path("*_clean_R{1,2}.fastq.gz")` | Trimmed FASTQ |
| Output | `json` | `tuple val(meta), path("*.json")` | fastp JSON stats |
| Output | `html` | `tuple val(meta), path("*.html")` | fastp HTML report |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_wes`
- **Tool:** fastp 0.23.4
- **Parameters:** `--qualified_quality_phred 15`, `--length_required 50`, `--detect_adapter_for_pe`

---

### 3. PARABRICKS_FQ2BAM

**Purpose:** GPU-accelerated FASTQ-to-BAM alignment with BQSR.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `reads` | `tuple val(meta), path(reads)` | Paired FASTQ (.fastq.gz) |
| Input | `fasta` | `path fasta` | FASTA (.fasta + .fai + .dict) |
| Input | `known_sites` | `path known_sites` | VCF (dbSNP) |
| Output | `bam` | `tuple val(meta), path("*.bam")` | Coordinate-sorted BAM |
| Output | `bai` | `tuple val(meta), path("*.bam.bai")` | BAM index |
| Output | `recal` | `tuple val(meta), path("*.recal")` | BQSR recalibration table |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_gpu`, `container_parabricks`
- **Container:** `nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1`
- **Tool:** Parabricks 4.6.0-1 (`pbrun fq2bam`)
- **GPU:** 1 GPU required

---

### 4. DEEPVARIANT

**Purpose:** GPU-accelerated germline SNV/INDEL calling (gVCF mode).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `gvcf` | `tuple val(meta), path("*.g.vcf.gz")` | gVCF (VCF 4.2) |
| Output | `gvcf_tbi` | `tuple val(meta), path("*.g.vcf.gz.tbi")` | tabix index |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_gpu`, `container_parabricks`
- **Container:** `nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1`
- **Tool:** Parabricks DeepVariant (`pbrun deepvariant --mode gvcf`)
- **GPU:** 1 GPU required

---

### 5. GATK_HAPLOTYPECALLER

**Purpose:** Germline SNV/INDEL calling (gVCF mode, CPU fallback).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Input | `known_sites` | `path known_sites` | VCF (dbSNP) |
| Output | `gvcf` | `tuple val(meta), path("*.g.vcf.gz")` | gVCF (VCF 4.2) |
| Output | `gvcf_tbi` | `tuple val(meta), path("*.g.vcf.gz.tbi")` | tabix index |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_gatk`
- **Tool:** GATK 4.6.1.0 (`gatk HaplotypeCaller -ERC GVCF`)

---

### 6. GLNEXUS

**Purpose:** Joint genotyping of per-sample gVCFs.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `gvcfs` | `tuple val(meta), path(gvcfs)` | List of gVCF files |
| Output | `vcf` | `tuple val(meta), path("*.vcf.gz")` | Joint-called VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*.vcf.gz.tbi")` | tabix index |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `container_glnexus`
- **Container:** `ghcr.io/dnanexus-rnd/glnexus:v1.4.1`
- **Tool:** GLnexus 1.4.1 (`glnexus_cli --config DeepVariant_unfiltered`)
- **Output suffix:** `*_dv_joint.vcf.gz`

---

### 7. BCFTOOLS_QUALITY_FILTER

**Purpose:** Genotype quality and depth filtering.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf, tbi` | `tuple val(meta), path(vcf), path(tbi)` | VCF + index |
| Output | `vcf` | `tuple val(meta), path("*_quality_filtered.vcf.gz")` | Filtered VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*_quality_filtered.vcf.gz.tbi")` | tabix index |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_wes`
- **Tool:** bcftools 1.21
- **Parameters:** `FORMAT/DP >= params.min_dp (default 10)`, `FORMAT/GQ >= params.gq_strict (default 20)`

---

### 8. VEP_ANNOTATE

**Purpose:** Variant annotation with VEP plugins (dbNSFP, SpliceAI, ClinVar, HGMD, CADD).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf, tbi` | `tuple val(meta), path(vcf), path(tbi)` | VCF + index |
| Input | `fasta` | `path fasta` | FASTA |
| Input | `vep_cache` | `path vep_cache` | VEP cache directory |
| Input | `dbnsfp` | `path dbnsfp` | dbNSFP database (.gz) |
| Input | `spliceai_snv` | `path spliceai_snv` | SpliceAI SNV scores (.vcf.gz) |
| Input | `spliceai_indel` | `path spliceai_indel` | SpliceAI INDEL scores (.vcf.gz) |
| Input | `clinvar_vcf` | `path clinvar_vcf` | ClinVar VCF (.vcf.gz) |
| Input | `hgmd_vcf` | `path hgmd_vcf` | HGMD VCF (.vcf.gz) |
| Input | `cadd_snv` | `path cadd_snv` | CADD SNV scores (.tsv.gz) |
| Input | `cadd_indel` | `path cadd_indel` | CADD INDEL scores (.tsv.gz) |
| Output | `vcf` | `tuple val(meta), path("*_vep.vcf.gz")` | Annotated VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*_vep.vcf.gz.tbi")` | tabix index |
| Output | `html` | `tuple val(meta), path("*_vep.html")` | VEP stats report |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_very_high`, `conda_vep`
- **Tool:** VEP 115 (offline, GRCh38 cache)
- **Plugins:** dbNSFP, SpliceAI, ClinVar (custom), HGMD (custom), CADD
- **Parameters:** `--everything`, `--fork params.vep_fork (default 12)`, `--buffer_size params.vep_buffer_size (default 15000)`

---

### 9. AF_FILTER

**Purpose:** Allele frequency filtering (gnomAD).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf, tbi` | `tuple val(meta), path(vcf), path(tbi)` | Annotated VCF + index |
| Output | `vcf` | `tuple val(meta), path("*_af_filtered.vcf.gz")` | AF-filtered VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*_af_filtered.vcf.gz.tbi")` | tabix index |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_vep`
- **Tool:** bcftools 1.21 (with pysam fallback)
- **Parameters:** `params.af_gnomad_max (default 0.01)`

---

### 10. SLIVAR_INHERITANCE

**Purpose:** Trio-based inheritance mode filtering (de novo, recessive, compound het, X-linked).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf, tbi` | `tuple val(meta), path(vcf), path(tbi)` | VCF + index |
| Input | `ped` | `path ped` | PED pedigree file |
| Input | `gnomad_zip` | `path gnomad_zip` | slivar gnomAD zip |
| Input | `slivar_js` | `path slivar_js` | slivar JavaScript functions |
| Output | `vcf` | `tuple val(meta), path("*_slivar_*.vcf.gz")` | Inheritance-filtered VCF |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_slivar`
- **Tool:** slivar 0.3.1
- **Modes:** `denovo`, `recessive`, `x_denovo`, `compound_het`

---

### 11. EXOMISER

**Purpose:** Phenotype-driven variant prioritization.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf` | `tuple val(meta), path(vcf)` | VCF (AF-filtered, CSQ-stripped) |
| Input | `ped` | `path ped` | PED pedigree file |
| Output | `results` | `tuple val(meta), path("*_exomiser*")` | HTML, JSON, TSV_GENE, TSV_VARIANT, VCF |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_exomiser`
- **Tool:** Exomiser 14.0.2 (Java 17+)
- **Inheritance modes:** AD, AR_HOM, AR_COMP_HET, X_RECESSIVE_HOM_ALT, X_RECESSIVE_COMP_HET, MT
- **Note:** Input VCF must have `INFO/CSQ` stripped (`bcftools annotate -x INFO/CSQ`) to avoid OOM on WGS data

---

### 12. CNVKIT

**Purpose:** Copy number variation detection.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `cnr` | `tuple val(meta), path("*.cnr")` | Copy number ratio (bin-level) |
| Output | `cns` | `tuple val(meta), path("*.cns")` | Copy number segments |
| Output | `call` | `tuple val(meta), path("*.call.cns")` | Integer CN calls |
| Output | `plots` | `tuple val(meta), path("*.{png,pdf}")` | Scatter/diagram plots (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_cnvkit`
- **Tool:** CNVkit 0.9.10 (`cnvkit.py batch --method wgs`)

---

### 13. GATK_GCNV

**Purpose:** Germline CNV detection using GATK gCNV.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `vcf` | `tuple val(meta), path("*_gcnv_segments.vcf.gz")` | Segmented VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*_gcnv_segments.vcf.gz.tbi")` | tabix index (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_gatk`
- **Tool:** GATK 4.6.1.0 (CollectReadCounts, DetermineGermlineContigPloidy, GermlineCNVCaller, PostprocessGermlineCNVCalls)

---

### 14. CLINCNV

**Purpose:** Clinical-grade CNV detection.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `results` | `tuple val(meta), path("*_clincnv_results/")` | Results directory |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_clincnv`
- **Tool:** clinCNV (R-based)

---

### 15. MANTA

**Purpose:** Structural variant detection (Illumina).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Input | `fasta_fai` | `path fasta_fai` | FASTA index |
| Output | `sv_vcf` | `tuple val(meta), path("*_manta_sv.vcf.gz")` | SV calls (VCF) |
| Output | `sv_vcf_tbi` | `tuple val(meta), path("*_manta_sv.vcf.gz.tbi")` | tabix index (optional) |
| Output | `diploid_vcf` | `tuple val(meta), path("*_manta_diploid.vcf.gz")` | Diploid SV (optional) |
| Output | `candidates` | `tuple val(meta), path("*_manta_candidates.vcf.gz")` | Candidate SV (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_manta`
- **Tool:** Manta 1.6.0
- **Note:** Falls back to candidateSV if diploidSV is empty

---

### 16. DELLY

**Purpose:** SV detection (DEL, DUP, INV, TRA).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Input | `exclude_regions` | `path exclude_regions` | Exclude regions TSV (optional) |
| Output | `vcf` | `tuple val(meta), path("*_delly.vcf.gz")` | SV calls (VCF) |
| Output | `vcf_tbi` | `tuple val(meta), path("*_delly.vcf.gz.tbi")` | tabix index (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_delly`
- **Tool:** Delly 1.2.6
- **Exclude regions:** `human.hg38.excl.tsv`

---

### 17. SMOOVE

**Purpose:** SV detection (Lumpy wrapper, fast).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Input | `fasta_fai` | `path fasta_fai` | FASTA index |
| Output | `vcf` | `tuple val(meta), path("*_smoove.vcf.gz")` | SV calls (VCF) |
| Output | `vcf_tbi` | `tuple val(meta), path("*_smoove.vcf.gz.tbi")` | tabix index (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_smoove`
- **Tool:** Smoove 0.2.8

---

### 18. SURVIVOR_MERGE

**Purpose:** Merge SV calls from multiple callers (Manta + Delly + Smoove).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcfs` | `tuple val(meta), path(vcfs)` | List of SV VCF files |
| Output | `vcf` | `tuple val(meta), path("*_survivor_merged.vcf.gz")` | Merged SV VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*_survivor_merged.vcf.gz.tbi")` | tabix index (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_survivor`
- **Tool:** SURVIVOR 1.0.7
- **Parameters:** `distance (default 1000)`, `min_callers (default 2)`, `min_size (default 50)`, `type_match (default 1)`

---

### 19. ANNOTSV

**Purpose:** SV annotation with clinical databases.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf` | `tuple val(meta), path(vcf)` | SV VCF file |
| Input | `source_tool` | `val source_tool` | Source tool name (e.g., "manta", "survivor") |
| Output | `tsv` | `tuple val(meta), path("*_annotsv.tsv")` | Annotated SV table (TSV) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_wes`
- **Tool:** AnnotSV 3.4.2 (`--genomeBuild GRCh38`)

---

### 20. EXPANSION_HUNTER

**Purpose:** Short tandem repeat (STR) expansion detection.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `vcf` | `tuple val(meta), path("*_expansion_hunter.vcf.gz")` | STR genotype VCF |
| Output | `json` | `tuple val(meta), path("*_expansion_hunter.json")` | Detailed JSON output |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_wes`
- **Tool:** ExpansionHunter 5.0.0
- **Variant catalog:** GRCh38 catalog from ExpansionHunter distribution
- **Parameters:** `--sex` from `meta.sex` (default: female)

---

### 21. MEGANE

**Purpose:** Mobile element (ME) genotyping.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `results` | `tuple val(meta), path("*_megane_*")` | ME genotype results |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_megane`
- **Tool:** MEGAnE
- **Parameters:** `params.megane_dir`, `params.megane_kmer_db`
- **Note:** k-mer database must be pre-built

---

### 22. WHATSHAP

**Purpose:** Read-backed phasing.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf, tbi` | `tuple val(meta), path(vcf), path(tbi)` | VCF + index |
| Input | `bam, bai` | `tuple val(meta2), path(bam), path(bai)` | BAM + BAI (family members) |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `vcf` | `tuple val(meta), path("*_phased.vcf.gz")` | Phased VCF (PS tag) |
| Output | `vcf_tbi` | `tuple val(meta), path("*_phased.vcf.gz.tbi")` | tabix index |
| Output | `stats` | `tuple val(meta), path("*_phase_stats.tsv")` | Phasing statistics (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_phasing`
- **Tool:** WhatsHap 2.3
- **Note:** VCF and BAM sample names must match (warning issued otherwise)

---

### 23. MOSAIC_MUTECT

**Purpose:** Somatic mosaic variant detection.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `vcf` | `tuple val(meta), path("*_mosaic.vcf.gz")` | Mosaic variant VCF |
| Output | `vcf_tbi` | `tuple val(meta), path("*_mosaic.vcf.gz.tbi")` | tabix index (optional) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_high`, `conda_gatk`
- **Tool:** GATK 4.6.1.0 (Mutect2 + FilterMutectCalls, `--max-mnp-distance 0`)

---

### 24. MTDNA_ANALYSIS

**Purpose:** Mitochondrial DNA variant calling.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `bam, bai` | `tuple val(meta), path(bam), path(bai)` | BAM + BAI |
| Input | `fasta` | `path fasta` | FASTA |
| Output | `vcf` | `tuple val(meta), path("*_mtdna.vcf.gz")` | Mitochondrial variant VCF |
| Output | `stats` | `tuple val(meta), path("*_mtdna_stats.txt")` | Mean mtDNA coverage stats |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_gatk`
- **Tool:** GATK 4.6.1.0 (Mutect2 `--mitochondria-mode`, samtools)
- **Region:** chrM only

---

### 25. PROMOTERAI_PREDICT

**Purpose:** Promoter variant impact prediction (deep learning).

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf` | `tuple val(meta), path(vcf)` | VCF |
| Input | `model_dir` | `path model_dir` | PromoterAI model directory |
| Input | `promoter_bed` | `path promoter_bed` | Promoter region BED |
| Input | `gencode_gtf` | `path gencode_gtf` | GENCODE GTF annotation |
| Output | `predictions` | `tuple val(meta), path("*_promoterai_predictions.tsv")` | Impact predictions (TSV) |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_gpu`, `conda_promoterai`
- **Tool:** PromoterAI
- **Parameters:** `threshold_high (default 0.5)`, `threshold_med (default 0.2)`

---

### 26. KINSHIP_KING

**Purpose:** Kinship estimation using KING algorithm.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf, tbi` | `tuple val(meta), path(vcf), path(tbi)` | Joint-called VCF + index |
| Output | `results` | `tuple val(meta), path("*_kinship*")` | KING kinship table |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_wes`
- **Tool:** PLINK 2.0 (`--make-king-table`)

---

### 27. VCF_TO_EXCEL

**Purpose:** Convert VCF to clinical Excel report.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `vcf` | `tuple val(meta), path(vcf)` | VCF |
| Output | `excel` | `tuple val(meta), path("*.xlsx")` | Excel workbook |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_medium`, `conda_vep`
- **Tool:** pysam-based `vcf_to_excel_pysam.py`
- **Modes:** `minimal`, `standard`, `comprehensive` (set via `params.excel_mode`, default `standard`)

---

### 28. MULTIQC

**Purpose:** Aggregate QC metrics into a single report.

| Direction | Channel | Type | Format |
|-----------|---------|------|--------|
| Input | `multiqc_files` | `path multiqc_files` | Collection of QC files (FastQC, fastp, etc.) |
| Output | `report` | `path "*_multiqc_report.html"` | Aggregated HTML report |
| Output | `data` | `path "*_multiqc_data"` | MultiQC data directory |
| Output | `versions` | `path "versions.yml"` | YAML |

- **Label:** `process_low`, `conda_wes`
- **Tool:** MultiQC 1.25

---

## File Format Specifications

| Format | Extension | Specification | Notes |
|--------|-----------|---------------|-------|
| VCF | `.vcf.gz` + `.tbi` | VCF 4.2 | bgzip-compressed, tabix-indexed |
| gVCF | `.g.vcf.gz` + `.tbi` | VCF 4.2 with non-variant blocks | Used by DeepVariant and HaplotypeCaller |
| BAM | `.bam` + `.bam.bai` | SAM/BAM 1.6 | Coordinate-sorted, BQSR-applied |
| CRAM | `.cram` + `.crai` | CRAM 3.0 | Not used by default; supported for archival |
| BED | `.bed` | BED 3+ | 0-based, half-open intervals |
| FASTQ | `.fastq.gz` | FASTQ (Phred+33) | Illumina 1.8+ encoding |
| PED | `.ped` | PLINK PED format | 6 columns: family, individual, father, mother, sex, phenotype |
| TSV | `.tsv` | Tab-separated values | AnnotSV, Exomiser gene/variant output |
| XLSX | `.xlsx` | Office Open XML | Clinical variant report |
| HTML | `.html` | HTML5 | QC reports (FastQC, VEP, MultiQC, Exomiser) |
| JSON | `.json` | JSON | fastp stats, Exomiser output, ExpansionHunter output |
| YAML | `versions.yml` | YAML 1.2 | nf-core versions format |
| HDF5 | `.hdf5` | HDF5 | GATK read counts (internal to gCNV) |
| CNR | `.cnr` | CNVkit ratio format | Tab-separated, bin-level log2 ratios |
| CNS | `.cns` / `.call.cns` | CNVkit segment format | Tab-separated, segmented CN calls |

---

## Channel Flow Summary

```
FASTQ ──> FASTQC ──────────────────────────────────────> MULTIQC
  │
  └──> FASTP ──> PARABRICKS_FQ2BAM ──┬──> DEEPVARIANT ──> GLNEXUS ──> BCFTOOLS_QUALITY_FILTER
                                      │                                        │
                                      │   GATK_HAPLOTYPECALLER ───────────────(alt)
                                      │
                                      ├──> VEP_ANNOTATE ──> AF_FILTER ──> SLIVAR_INHERITANCE
                                      │                          │                │
                                      │                          │         EXOMISER
                                      │                          │
                                      │                    VCF_TO_EXCEL
                                      │
                                      ├──> WHATSHAP (phasing)
                                      │
                                      ├──> MANTA ──────┐
                                      ├──> DELLY ──────┼──> SURVIVOR_MERGE ──> ANNOTSV
                                      ├──> SMOOVE ─────┘
                                      │
                                      ├──> CNVKIT
                                      ├──> GATK_GCNV
                                      ├──> CLINCNV
                                      │
                                      ├──> EXPANSION_HUNTER
                                      ├──> MEGANE
                                      │
                                      ├──> MOSAIC_MUTECT
                                      ├──> MTDNA_ANALYSIS
                                      │
                                      ├──> KINSHIP_KING
                                      └──> PROMOTERAI_PREDICT
```
