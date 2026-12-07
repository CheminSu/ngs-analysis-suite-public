# Reproducibility Guide

This document describes how to reproduce the NGS pipeline v6 results
bit-for-bit.  It covers tool versions, container digests, reference genome
provenance, deterministic seeds, and data lineage.

---

## 1. Tool Version Matrix

| Tool | Version | Source | Notes |
|------|---------|--------|-------|
| Nextflow | >=23.10.0 (CI: 24.04.4) | nextflow.io | DSL2 required |
| Parabricks | 4.6.0-1 | NVIDIA NGC | GPU-accelerated fq2bam + DeepVariant |
| GLnexus | 1.4.1 | GitHub release | Joint genotyping of gVCFs |
| GATK | 4.6.1.0 | Broad | HaplotypeCaller, Mutect2, gCNV, FilterMutectCalls |
| VEP | 115 | Ensembl | Annotation (offline, GRCh38 cache) |
| Exomiser | 14.0.2 | Monarch Initiative | Requires Java 17+ |
| bcftools | 1.21 | htslib.org | Quality/AF filtering, isec benchmark |
| samtools | 1.21 | htslib.org | BAM/CRAM manipulation |
| fastp | 0.23.4 | GitHub | Adapter trimming, QC |
| FastQC | 0.12.1 | Babraham | Read-level QC |
| MultiQC | 1.25 | MultiQC | Aggregate QC reports |
| slivar | 0.3.1 | GitHub | Trio inheritance filtering |
| WhatsHap | 2.3 | PyPI | Read-backed phasing |
| Manta | 1.6.0 | Illumina | SV detection |
| Delly | 1.2.6 | GitHub | SV detection (DEL/DUP/INV/TRA) |
| Smoove | 0.2.8 | GitHub (Lumpy wrapper) | SV detection |
| SURVIVOR | 1.0.7 | GitHub | SV merging across callers |
| CNVkit | 0.9.10 | GitHub | CNV detection (WGS mode) |
| clinCNV | 1.4.1 | GitHub | Clinical-grade CNV |
| ExpansionHunter | 5.0.0 | Illumina | STR expansion detection |
| MEGAnE | 1.0.0 | GitHub | Mobile element genotyping |
| AnnotSV | 3.4.2 | lbgi.fr | SV annotation |
| PLINK | 2.0 | cog-genomics.org | Kinship (KING) |
| PromoterAI | 1.0 | Internal | Promoter variant impact (GPU-optional) |
| pysam | 0.22+ | PyPI | VCF-to-Excel conversion |
| openpyxl / xlsxwriter | 3.1+ / 3.2+ | PyPI | Excel generation |

## 2. Container Digests

All container images are pinned by SHA256 digest in `nextflow/conf/containers.config`,
`nextflow/conf/docker.config`, and `nextflow/conf/singularity.config`.
This prevents silent changes from tag-mutation (e.g., `latest` being overwritten).

| Process | Image | Tag | SHA256 Digest |
|---------|-------|-----|---------------|
| PARABRICKS_FQ2BAM | nvcr.io/nvidia/clara/clara-parabricks | 4.6.0-1 | `sha256:3a1851e0...c745f42` |
| DEEPVARIANT | nvcr.io/nvidia/clara/clara-parabricks | 4.6.0-1 | `sha256:3a1851e0...c745f42` |
| GLNEXUS | quay.io/biocontainers/glnexus | 1.4.1--h671cb6e_1 | `sha256:6e78c1d5...7caed7` |
| VEP (Docker mode) | ensemblorg/ensembl-vep | release_115.0 | `sha256:b156136b...9ca3b9` |
| hap.py (benchmark) | jmcdani20/hap.py | v0.3.12 | `sha256:0812d37e...3b489` |

To verify a digest locally:
```bash
docker pull <image>@sha256:<digest>
docker inspect --format='{{index .RepoDigests 0}}' <image>
```

All other tools run from Conda environments on the host (see section 4).

## 3. Reference Genome

| Item | Value |
|------|-------|
| Assembly | GRCh38 / hg38 |
| FASTA | `resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta` |
| Provider | Broad Institute (hg38 bundle) |
| Includes ALT contigs | Yes |
| Includes HLA | Yes |
| dbSNP | `resources_broad_hg38_v0_Homo_sapiens_assembly38.dbsnp138.vcf` |
| Base path | `/data/extradrive3/reference/genome/GRCh38/` |

### Annotation Databases

| Database | Version / File |
|----------|----------------|
| dbNSFP | 5.3.1a (`dbNSFP5.3.1a_grch38.gz`) |
| SpliceAI | raw scores hg38 (SNV + INDEL) |
| ClinVar | `clinvar.vcf.gz` (latest download) |
| HGMD Pro | 2024.3 (`HGMD_Pro_2024.3_hg38.vcf.gz`) |
| CADD | v1.7 whole-genome SNVs + gnomAD r4.0 indels |
| gnomAD (slivar) | v3 genomes (`gnomad.hg38.genomes.v3.zip`) |
| VEP cache | GRCh38, release 115, offline mode |

### GIAB Benchmark Truth Set

| Item | File |
|------|------|
| Truth VCF | `HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` |
| High-confidence BED | `HG001_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` |
| Sample | NA12878 / HG001 |
| Provider | Genome in a Bottle Consortium |

## 4. Conda Environment Versions

Each Conda environment freezes its own tool versions.  To export a full
lockfile, run:

```bash
conda activate <env> && conda list --export > <env>_packages.txt
```

| Environment | Primary tools |
|-------------|---------------|
| `vep115` | VEP 115, pysam, openpyxl, xlsxwriter |
| `slivar_env` | slivar 0.3.1 |
| `cnvkit_py38` | cnvkit 0.9.10, Python 3.8 |
| `exomiser` | Java 17, Exomiser 14.0.2 |
| `wes` | samtools, bcftools, fastp, FastQC, ExpansionHunter, PLINK, AnnotSV |
| `gatk` | GATK 4.6.1.0 |
| `manta` | Manta 1.6.0 |
| `delly` | Delly 1.2.6 |
| `smoove` | Smoove 0.2.8 |
| `survivor` | SURVIVOR 1.0.7 |
| `phasing` | WhatsHap 2.3 |
| `megane` | MEGAnE |
| `clincnv` | clinCNV (R-based) |
| `promoterai` | PromoterAI (Python, GPU-optional) |

## 5. Deterministic Seeds and Reproducibility Controls

The pipeline enforces deterministic behaviour at every stochastic step:

| Operation | Seed / Control | Notes |
|-----------|----------------|-------|
| seqtk subsample | `-s42` | Deterministic FASTQ downsampling |
| VEP | `--seed 42` (if custom plugin requires it) | VEP itself is deterministic; seed applies to random-walk plugins only |
| DeepVariant | Parabricks internal seed | GPU floating-point non-determinism may cause +/-1 variant differences between runs |
| GATK HaplotypeCaller | Default (deterministic for same input) | Use `--native-pair-hmm-threads 1` for bitwise reproducibility |
| Nextflow `-resume` | Hash-based caching | Re-runs only changed tasks; cached outputs are byte-identical |
| Random sample IDs | N/A | All sample IDs come from samplesheet; no random generation |

### GPU Non-determinism Note

Parabricks fq2bam and DeepVariant use GPU CUDA kernels. Due to
floating-point atomics, results may differ by +/-1 variant between runs on
different GPU hardware or driver versions.  For strict reproducibility,
use CPU-only DeepVariant or pin to exact GPU model + driver + CUDA version.

## 6. Data Provenance

### Input Requirements

| Requirement | Specification |
|-------------|---------------|
| FASTQ encoding | Phred+33 (Illumina 1.8+) |
| Read length | 150 bp paired-end (recommended) |
| Minimum coverage | 30x WGS / 100x WES |
| Samplesheet | CSV with columns: `sample,fastq_1,fastq_2,sex,family_id,paternal_id,maternal_id,phenotype` |

### Output Checksums

The pipeline generates an `md5sums.txt` in the results directory for every
key output file:

```
<md5>  <sample>_dv_joint.vcf.gz
<md5>  <sample>_quality_filtered.vcf.gz
<md5>  <sample>_vep.vcf.gz
<md5>  <sample>_af_filtered.vcf.gz
<md5>  <sample>.xlsx
```

### Audit Trail

Every Nextflow process emits a `versions.yml` file.  MultiQC collects these
into a combined software versions table in the final QC report.  The
Nextflow execution trace (`trace.txt`), timeline (`timeline.html`), and DAG
(`dag.svg`) are stored alongside results for full audit trail.

## 7. Reproducing a Run

```bash
# 1. Clone and checkout the exact commit
git clone <repo> && cd NGS
git checkout <commit-sha>

# 2. Verify Conda environments
conda activate wes && conda list --export | diff - envs/wes_packages.txt

# 3. Pull pinned containers (SHA256 digest)
docker pull nvcr.io/nvidia/clara/clara-parabricks@sha256:3a1851e0148adeac295fa7b8c4f76b532bdaa848e5eace4dc8b4990d2c745f42
docker pull quay.io/biocontainers/glnexus@sha256:6e78c1d53f0510bb7ab9685302cb64b406e9156b403c711931139dd5a77caed7

# 4. Run with identical parameters
nextflow run nextflow/workflows/trio.nf \
    -profile docker,gpu \
    --input samplesheet.csv \
    --outdir /path/to/results \
    -resume

# 5. Compare outputs
md5sum -c results/md5sums.txt
```
