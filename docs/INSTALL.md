# Installation Guide / インストールガイド

This guide covers the complete setup of the NGS v6 Pipeline.

---

## 1. System Requirements / システム要件

| Component | Minimum | Recommended | Optimal |
|-----------|---------|-------------|---------|
| **CPU** | 8 cores | 16 cores | 24+ cores |
| **RAM** | 32 GB | 64 GB | 128-192 GB |
| **GPU** | None (CPU mode) | RTX 3080 12GB | RTX 5090 24GB |
| **Storage (OS)** | 100 GB SSD | 500 GB NVMe | 1 TB NVMe |
| **Storage (Data)** | 1 TB | 4 TB | 8+ TB |
| **OS** | Ubuntu 22.04 | Ubuntu 24.04 | Pop!_OS with NVIDIA |

### GPU VRAM Tiers / GPU VRAMティア

The pipeline auto-detects GPU VRAM and adjusts settings:

| VRAM | Mode | BWA Streams | DV Batch |
|------|------|-------------|----------|
| 20 GB+ | High Performance | 2 | 64 |
| 12-19 GB | Standard | 2 | 32 |
| 8-11 GB | Low Memory | 1 | 16 |
| < 8 GB | Minimal | 1 | 8 |

### CPU Auto-Optimization / CPU自動最適化

Uses 85% of cores (15% reserved for OS):

| Tool | Allocation | Notes |
|------|-----------|-------|
| FastQC | 67% | I/O intensive |
| fastp | 50% | CPU intensive |
| CNVkit | 50% | CPU intensive |
| bgzip | 50% | Compression |
| bcftools / samtools | 33% | Memory intensive |
| GATK | 50% | CPU intensive |
| VEP | RAM-dependent | 2-20 forks |

### RAM-Based VEP Settings

| RAM | VEP Forks | Buffer Size |
|-----|-----------|-------------|
| 160 GB+ | 12-20 | 15,000 |
| 128-159 GB | 8-16 | 12,000 |
| 64-127 GB | 4-10 | 10,000 |
| 32-63 GB | 2-6 | 5,000 |
| < 32 GB | 2 | 3,000 |

### Disk Space per Analysis

| Data Type | WGS Trio | WES Trio |
|-----------|----------|----------|
| Raw FASTQ | ~300 GB | ~30 GB |
| Intermediate | ~500 GB | ~50 GB |
| Final Results | ~50 GB | ~5 GB |
| Reference (one-time) | ~200 GB | ~200 GB |

### Recommended Disk Layout

```
/home/user/NGS/           # Pipeline scripts (NVMe SSD)
/home/user/miniconda3/    # Conda environments
/home/user/.vep/          # VEP cache (~30 GB)
/data/extradrive2/results/     # Analysis output
/data/extradrive3/reference/   # Reference databases (~200 GB)
```

---

## 2. Prerequisites / 前提ソフトウェア

### System Packages

```bash
sudo apt update && sudo apt install -y \
    build-essential git curl wget pigz tabix \
    samtools bcftools docker.io \
    nvidia-driver-560 nvidia-container-toolkit \
    python3-pyqt5 pkg-config \
    zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev
```

### NVIDIA Docker Runtime

```bash
sudo nvidia-ctk runtime configure --runtime=docker
sudo systemctl restart docker
docker run --rm --gpus all nvidia/cuda:12.2.0-base-ubuntu22.04 nvidia-smi
```

### Miniconda

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p $HOME/miniconda3
source $HOME/miniconda3/etc/profile.d/conda.sh && conda init bash
```

---

## 3. Conda Environment Setup / Conda環境セットアップ

15+ specialized environments required. The pipeline `activate_conda()` function handles `set +u` for safe activation.

| # | Environment | Purpose | Key Tools |
|---|-------------|---------|-----------|
| 1 | `wes` | QC, alignment, GATK | FastQC, fastp, samtools, bcftools, GATK, plink |
| 2 | `vep115` | VEP annotation, Excel | VEP 115, pysam, openpyxl, pandas |
| 3 | `exomiser` | Phenotype analysis | Java 17, Exomiser CLI 14.0.2 |
| 4 | `CNVkit_env` | CNV analysis | CNVkit, Python 3.8 |
| 5 | `slivar_env` | Inheritance filtering | slivar |
| 6 | `manta_env` | SV detection | Manta |
| 7 | `delly_env` | SV detection | Delly |
| 8 | `smoove_env` | SV detection | Smoove (Lumpy wrapper) |
| 9 | `survivor_env` | SV consensus | SURVIVOR |
| 10 | `phasing_env` | Haplotype phasing | WhatsHap |
| 11 | `megane_env` | Mobile element detection | MEGAnE, pysam, BLAST |
| 12 | `clincnv_r36` | Clinical CNV | R 3.6, ClinCNV |
| 13 | `excavator2_env` | WES CNV | Excavator2, Perl |
| 14 | `xhmm_env` | WES cohort CNV | xHMM, GATK |
| 15 | `promoterai_env` | Promoter AI | PyTorch, Python 3.10 |

### Create Commands

```bash
conda create -n wes -c bioconda -c conda-forge fastqc fastp multiqc samtools bcftools htslib gatk4 plink vcftools pigz -y
conda create -n vep115 -c bioconda -c conda-forge ensembl-vep=115 pysam openpyxl pandas xlsxwriter -y
conda create -n exomiser -c conda-forge openjdk=17 -y
conda create -n CNVkit_env -c bioconda -c conda-forge python=3.8 cnvkit -y
conda create -n slivar_env -c bioconda -c conda-forge slivar -y
conda create -n manta_env -c bioconda -c conda-forge manta -y
conda create -n delly_env -c bioconda -c conda-forge delly -y
conda create -n smoove_env -c bioconda -c conda-forge smoove -y
conda create -n survivor_env -c bioconda -c conda-forge survivor -y
conda create -n phasing_env -c bioconda -c conda-forge whatshap -y
conda create -n megane_env -c bioconda -c conda-forge python=3.8 pysam biopython blast -y
conda create -n clincnv_r36 -c conda-forge r-base=3.6 -y
conda create -n excavator2_env -c bioconda -c conda-forge perl samtools bedtools -y
conda create -n xhmm_env -c bioconda -c conda-forge gatk4 -y
conda create -n promoterai_env -c conda-forge python=3.10 pytorch numpy pandas -y
```

### Post-install: VEP cache and plugins

```bash
conda run -n vep115 vep_install -a cf -s homo_sapiens -y GRCh38 -c $HOME/.vep
conda run -n vep115 vep_install -a p --PLUGINS dbNSFP,SpliceAI,G2P,CADD
```

### Post-install: Exomiser

```bash
mkdir -p /home/user/tools/exomiser && cd /home/user/tools/exomiser
wget https://github.com/exomiser/Exomiser/releases/download/14.0.2/exomiser-cli-14.0.2-distribution.zip
unzip exomiser-cli-14.0.2-distribution.zip
```

---

## 4. Docker Image Setup / Dockerイメージセットアップ

```bash
docker pull nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1
docker pull quay.io/biocontainers/glnexus:1.4.1--h671cb6e_1
```

Default Docker mounts (pipeline_config.sh):
```
-v /home/user:/home/user -v /data:/data -v /tmp:/tmp
```

---

## 5. Reference Genome and Databases / リファレンスゲノムとデータベース

Base directory: `/data/extradrive3/reference/`

| Database | Path under REF_BASE | Size | Source |
|----------|---------------------|------|--------|
| GRCh38 genome | `genome/GRCh38/` | 3.1 GB | Broad Institute |
| dbSNP | `dbsnp/` | 12 GB | Broad Institute |
| dbNSFP 5.3 | `dbnsfp/` | 35 GB | Academic license |
| SpliceAI | `spliceai/` | 20 GB | Illumina basespace |
| ClinVar | `clinvar/` | 80 MB | NCBI FTP |
| CADD v1.7 | `cadd/` | 81 GB | U Washington |
| HGMD | `hgmd/` | 200 MB | QIAGEN license |
| Slivar gnomAD | `slivar/` | 3 GB | slivar S3 |
| G2P | `g2p/` | 5 MB | EBI |
| Delly exclude | `delly/` | 1 MB | GitHub |
| VEP cache | `$HOME/.vep/` | 20-30 GB | Ensembl |

Total: approximately 200 GB.

---

## 6. HGMD License Setup / HGMDライセンス設定

HGMD Professional requires a paid QIAGEN license.

1. Place `HGMD_Pro_2024.3_hg38.vcf.gz` (+.tbi) in `$REF_BASE/hgmd/`
2. Default path: `HGMD_VCF="${REF_BASE}/hgmd/HGMD_Pro_2024.3_hg38.vcf.gz"`
3. Without license: `export SKIP_HGMD=true` or disable in GUI Settings

---

## 7. External Tools / 外部ツール

```bash
# AnnotSV - SV clinical annotation
cd /home/user/NGS/tools && git clone https://github.com/lgmgeo/AnnotSV.git
cd AnnotSV && make PREFIX=. install

# ExpansionHunter v5 - STR detection
cd /home/user/NGS/tools
wget https://github.com/Illumina/ExpansionHunter/releases/download/v5.0.0/ExpansionHunter-v5.0.0-linux_x86_64.tar.gz
tar xzf ExpansionHunter-v5.0.0-linux_x86_64.tar.gz

# MEGAnE - mobile element detection (requires k-mer DB build)
cd /home/user/NGS/tools && git clone https://github.com/ParkLabMiami/MEGAnE.git

# ClinCNV
cd /home/user/NGS/tools && git clone https://github.com/imgag/ClinCNV.git clincnv
```

---

## 8. Verification / インストール検証

```bash
# Core tools
conda run -n wes fastqc --version
conda run -n wes samtools --version | head -1
conda run -n wes gatk --version 2>&1 | head -1
conda run -n vep115 vep --help | head -3
/home/user/miniconda3/envs/exomiser/bin/java -version

# SV/CNV tools
conda run -n CNVkit_env cnvkit.py version
conda run -n delly_env delly --version
conda run -n phasing_env whatshap --version

# Docker images
docker run --rm --gpus all nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1 pbrun --version

# Reference files
REF_BASE=/data/extradrive3/reference
for f in genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta \
         dbnsfp/dbNSFP5.3.1a_grch38.gz clinvar/clinvar.vcf.gz; do
    [ -f "$REF_BASE/$f" ] && echo "[OK] $f" || echo "[MISSING] $f"
done

# GPU
nvidia-smi
```

---

## 9. Directory Structure / ディレクトリ構造

```
/home/user/NGS/
  scripts/
    run_trio_pipeline_v6_optimized.sh
    run_singleton_pipeline_v6_optimized.sh
    lib/  (pipeline_common.sh, pipeline_config.sh, pipeline_utils.sh, vep_utils.sh)
    gui/  (13 PyQt5 files + core/ module)
  config/  (VEP presets YAML, dbNSFP field lists)
  tools/   (AnnotSV, ExpansionHunter, MEGAnE, ClinCNV, xHMM)
  docs/    (this documentation)
  tests/   (172 tests: 61 Bash + 55 Python + 56 Integration)
```

---

*Last updated: 2026-02-09*
