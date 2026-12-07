# NGS Pipeline v6 - Troubleshooting Guide / トラブルシューティング

This document covers the top 20 error scenarios with detailed solutions, organized by pipeline step.

---

## 1. General / 一般

### 1.1 Config file not found / 設定ファイルが見つからない

**Symptom**: `Usage: ./run_trio_pipeline_v6_optimized.sh <config_file>`

**Cause**: No config file argument provided, or the file path is incorrect.

**Solution**:
```bash
# Verify config file exists
ls -la /path/to/your_config.tsv

# Run with explicit path
./scripts/run_trio_pipeline_v6_optimized.sh /path/to/your_config.tsv
```

Config file format (TSV):
```
PROBAND_ID   sample001   /path/to/sample001_R1.fastq.gz   /path/to/sample001_R2.fastq.gz
FATHER_ID    father001   /path/to/father001_R1.fastq.gz   /path/to/father001_R2.fastq.gz
MOTHER_ID    mother001   /path/to/mother001_R1.fastq.gz   /path/to/mother001_R2.fastq.gz
OUTPUT_DIR   /data/extradrive2/results/family001
PED_FILE     /path/to/family001.ped
HPO_TERMS    HP:0001250,HP:0001263
```

### 1.2 Disk space exhausted / ディスク容量不足

**Symptom**: `ディスク容量不足: 必要 50GB, 利用可能 XXGB` or write errors mid-pipeline.

**Cause**: WGS Trio analysis requires ~850 GB total (300 GB FASTQ + 500 GB intermediate + 50 GB results).

**Solution**:
```bash
# Check available space
df -h /data/extradrive2/results/
df -h /dev/shm

# Clean up temporary files
find <OUTPUT_DIR> -name "*.tmp" -delete
find <OUTPUT_DIR> -name "*.bai.tmp" -delete

# Remove VEP RAM disk cache
rm -rf /dev/shm/vep_cache_$(id -u)

# Remove stale Docker containers and images
docker system prune -f
```

**Prevention**: The pipeline runs `check_disk_space()` at startup. Ensure at least 50 GB free for WES, 500 GB for WGS.

### 1.3 Conda environment activation failure / Conda環境のアクティベーション失敗

**Symptom**: `CondaError: Run 'conda init'` or `activate_conda: 環境 'xxx' のアクティベーションに失敗しました`

**Cause**: Conda not initialized in the current shell, or the environment does not exist.

**Solution**:
```bash
# Initialize conda
source ~/miniconda3/etc/profile.d/conda.sh

# Verify conda is working
conda env list

# Check if the required environment exists
conda env list | grep vep115

# If missing, create it (example for vep115)
conda create -n vep115 -c bioconda -c conda-forge ensembl-vep=115 pysam openpyxl pandas xlsxwriter -y
```

**Note**: The pipeline's `activate_conda()` function automatically handles `set +u` guards. If running commands manually, use: `set +u && conda activate vep115 && set -u`

### 1.4 Non-ASCII or space characters in paths / パスに非ASCII文字やスペースが含まれる

**Symptom**: `パスに非ASCII文字（日本語等）が含まれています` or tool failures with garbled paths.

**Cause**: Manta, some Perl tools, and Docker cannot handle Japanese characters or spaces in file paths.

**Solution**: The pipeline automatically creates ASCII-safe symlinks via `setup_safe_path()`. If the automatic handling fails:
```bash
# Create a symlink manually
ln -s "/path/with/日本語" /tmp/ngs_safe_link

# Verify symlink works
ls -la /tmp/ngs_safe_link
```

**Prevention**: Use ASCII-only paths for OUTPUT_DIR and input files when possible.

### 1.5 Sample ID contains invalid characters / サンプルIDに無効な文字

**Symptom**: `サンプルIDに無効な文字が含まれています: 'ＡＢＣ' -> 'ABC'`

**Cause**: Full-width characters (zenkaku) in sample IDs copied from Japanese clinical systems.

**Solution**: The pipeline's `sanitize_sample_id()` automatically converts full-width to half-width. No manual action needed, but check the warning message to verify the converted ID is correct.

---

## 2. Step 1: QC (FastQC + fastp) / QC

### 2.1 fastp failure or corrupted FASTQ / fastp失敗またはFASTQ破損

**Symptom**: fastp exits with error, or produces empty output files.

**Cause**: Corrupted FASTQ files (truncated download, disk error), or incorrect R1/R2 pairing.

**Solution**:
```bash
# Verify FASTQ integrity
gzip -t sample_R1.fastq.gz && echo "OK" || echo "CORRUPTED"
gzip -t sample_R2.fastq.gz && echo "OK" || echo "CORRUPTED"

# Check read counts match between R1 and R2
zcat sample_R1.fastq.gz | wc -l  # Should be divisible by 4
zcat sample_R2.fastq.gz | wc -l  # Should match R1

# Re-download corrupted files if necessary
# Alternatively, skip QC and start from BAM:
# INPUT_TYPE=bam in config
```

---

## 3. Step 2: Alignment (Parabricks / BWA) / アライメント

### 3.1 GPU out of memory during Parabricks / ParabricksでGPUメモリ不足

**Symptom**: `CUDA error: out of memory` or `GPU memory allocation failed`

**Cause**: Insufficient GPU VRAM (especially with 8 GB cards), or residual GPU memory from a previous run.

**Solution**:
```bash
# Check current GPU memory usage
nvidia-smi

# Kill orphaned GPU processes
nvidia-smi --query-compute-apps=pid --format=csv,noheader | xargs -I{} kill -9 {}

# Clean up Docker GPU containers
docker container prune -f

# Run with low memory settings
export GPU_LOW_MEMORY=true
export BWA_NSTREAMS=1
export DEEPVARIANT_BATCH_SIZE=8
```

The pipeline auto-detects GPU VRAM and sets appropriate tier:
| VRAM | BWA Streams | DV Batch Size |
|------|-------------|---------------|
| 20 GB+ | 2 | 64 |
| 12-19 GB | 2 | 32 |
| 8-11 GB | 1 | 16 |
| < 8 GB | 1 | 8 |

### 3.2 Docker GPU access denied / Docker GPUアクセス不可

**Symptom**: `docker: Error response from daemon: could not select device driver "" with capabilities: [[gpu]]`

**Cause**: NVIDIA Container Toolkit not installed or Docker runtime not configured.

**Solution**:
```bash
# Verify GPU driver
nvidia-smi

# Test Docker GPU access
docker run --rm --gpus all nvidia/cuda:12.2.0-base-ubuntu22.04 nvidia-smi

# If the test fails, install/reconfigure NVIDIA Container Toolkit
sudo nvidia-ctk runtime configure --runtime=docker
sudo systemctl restart docker

# Verify Docker configuration
cat /etc/docker/daemon.json  # Should contain "nvidia" runtime
```

### 3.3 Docker mount path errors / Dockerマウントパスエラー

**Symptom**: `Error: No such file or directory` inside Docker container despite the file existing on the host.

**Cause**: The file path is not mounted into the Docker container.

**Solution**: The pipeline mounts these paths by default:
```
-v /home/user:/home/user
-v /data:/data
-v /tmp:/tmp
```

If your data is on a different mount point, add it to `DOCKER_MOUNT_ARGS_BASE` in `pipeline_config.sh`, or set the environment variable:
```bash
export DOCKER_MOUNT_ARGS_BASE=(-v /home/user:/home/user -v /data:/data -v /tmp:/tmp -v /data:/data)
```

---

## 4. Steps 3-4: Variant Calling / バリアントコーリング

### 4.1 gVCF not found for GLnexus / GLnexus用gVCFが見つからない

**Symptom**: `GLnexus: input gVCF not found` or `No such file` for `.g.vcf.gz` files.

**Cause**: DeepVariant did not produce gVCF output (crash or GPU memory issue), or file paths changed.

**Solution**:
```bash
# Verify gVCF files exist
ls -la $OUTPUT_DIR/deepvariant/*/*.g.vcf.gz

# If missing, re-run DeepVariant step only
export RESUME_FROM=3
./scripts/run_trio_pipeline_v6_optimized.sh config.tsv

# Check Docker container logs for the failed run
docker logs $(docker ps -alq) 2>&1 | tail -50
```

### 4.2 VCF sample name mismatch / VCFサンプル名不一致

**Symptom**: `Slivar: sample names in VCF do not match PED file` or `bcftools merge: sample name conflict`

**Cause**: BAM sample names (from @RG SM tag) do not match config file sample IDs.

**Solution**:
```bash
# Check sample names in VCF
bcftools query -l your_file.vcf.gz

# Check sample names in BAM
samtools view -H your_file.bam | grep '^@RG' | sed 's/.*SM:\([^\t]*\).*/\1/'

# Rename samples in VCF if needed
echo "old_name new_name" > rename_map.txt
bcftools reheader -s rename_map.txt -o renamed.vcf.gz input.vcf.gz
```

---

## 5. Steps 5-6: VEP Annotation / VEPアノテーション

### 5.1 VEP command not found / VEPコマンドが見つからない

**Symptom**: `VEP: command not found` or `vep: No such file or directory`

**Cause**: vep115 conda environment not activated.

**Solution**:
```bash
set +u && conda activate vep115 && set -u
which vep   # Should show path in miniconda3/envs/vep115/bin/
```

### 5.2 VEP out of memory (OOM) / VEP メモリ不足

**Symptom**: VEP process killed by OOM killer, or `Cannot allocate memory`.

**Cause**: Too many VEP forks and/or too large buffer size for available RAM. WGS data with COMPREHENSIVE preset is especially memory-intensive.

**Solution**:
```bash
# Override VEP settings with lower values
export VEP_FORK=2
export VEP_BUFFER_SIZE=3000

# Or use MINIMAL preset
export VEP_ANNOTATION_PRESET=MINIMAL
```

RAM-based defaults (auto-calculated):
| RAM | VEP Forks | Buffer Size |
|-----|-----------|-------------|
| 160 GB+ | 12-20 | 15,000 |
| 128-159 GB | 8-16 | 12,000 |
| 64-127 GB | 4-10 | 10,000 |
| 32-63 GB | 2-6 | 5,000 |
| < 32 GB | 2 | 3,000 |

### 5.3 VEP cache not found / VEPキャッシュが見つからない

**Symptom**: `ERROR: Cache directory not found` or `Cannot find homo_sapiens cache`

**Cause**: VEP cache not downloaded, or cache path incorrect.

**Solution**:
```bash
# Install VEP cache
conda run -n vep115 vep_install -a cf -s homo_sapiens -y GRCh38 -c $HOME/.vep

# Install required plugins
conda run -n vep115 vep_install -a p --PLUGINS dbNSFP,SpliceAI,G2P,CADD

# Verify cache
ls -la $HOME/.vep/homo_sapiens/
```

### 5.4 VEP plugin errors (dbNSFP, SpliceAI, HGMD) / VEPプラグインエラー

**Symptom**: `Plugin 'dbNSFP' not found` or `ERROR: Could not read from file` for plugin data files.

**Cause**: Plugin data files missing, wrong version, or path incorrect in config.

**Solution**:
```bash
# Check reference file existence
REF_BASE=/data/extradrive3/reference
ls -la $REF_BASE/dbnsfp/dbNSFP5.3.1a_grch38.gz
ls -la $REF_BASE/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz
ls -la $REF_BASE/hgmd/HGMD_Pro_2024.3_hg38.vcf.gz

# Skip individual plugins if data is unavailable
export SKIP_DBNSFP=true
export SKIP_SPLICEAI=true
export SKIP_HGMD=true    # HGMD requires paid QIAGEN license
export SKIP_CADD=true
export SKIP_G2P=true
```

### 5.5 VEP output corruption / VEP出力の破損

**Symptom**: `tabix: invalid header` or truncated VEP output, downstream tools fail to read VCF.

**Cause**: Missing `sync` between VEP output and bgzip compression (fixed in v6), or pigz used instead of bgzip.

**Solution**:
```bash
# Verify VCF integrity
bcftools view -h output.vcf.gz | tail -5
bcftools view -H output.vcf.gz | head -1

# If corrupted, decompress and re-compress with bgzip (NOT pigz)
bgzip -d corrupted.vcf.gz
bgzip corrupted.vcf
tabix -f -p vcf corrupted.vcf.gz
```

**Note**: The pipeline uses `fast_bgzip()` which always uses bgzip (BGZF format required for tabix). Never manually compress with pigz for VCF files.

---

## 6. Steps 7-8: Filtering / フィルタリング

### 6.1 Empty VCF after filtering / フィルタリング後にVCFが空

**Symptom**: `0 variants remaining after AF filtering` or empty Excel output.

**Cause**: Filter thresholds too strict, or annotation fields missing from VCF (e.g., gnomAD AF not present).

**Solution**:
```bash
# Check current filter thresholds
echo "AF_GNOMAD_MAX=$AF_GNOMAD_MAX"   # Default: 0.01 (1%)
echo "MIN_DP=$MIN_DP"                  # Default: 10
echo "GQ_STRICT=$GQ_STRICT"            # Default: 20

# Relax thresholds
export AF_GNOMAD_MAX=0.05    # 5% instead of 1%
export MIN_DP=5               # Lower depth requirement
export GQ_STRICT=10           # Lower genotype quality

# Check how many variants pass each filter stage
bcftools view -H $OUTPUT_DIR/vep_full/*.vcf.gz | wc -l         # Before filtering
bcftools view -H $OUTPUT_DIR/af_filtered/*.vcf.gz | wc -l      # After AF filter
bcftools view -H $OUTPUT_DIR/quality_filtered/*.vcf.gz | wc -l  # After quality filter
```

---

## 7. Slivar / Inheritance Analysis / 遺伝形式解析

### 7.1 Slivar inheritance mode errors (Trio) / Slivar遺伝形式エラー

**Symptom**: `slivar: error parsing PED file` or incorrect inheritance calls.

**Cause**: PED file format incorrect (wrong column order, missing fields, or sample names don't match VCF).

**Solution**:
```bash
# Verify PED file format (6 columns, tab-separated)
# FamilyID  IndividualID  FatherID  MotherID  Sex  Phenotype
cat family.ped

# Verify sample names match between PED and VCF
bcftools query -l trio_merged.vcf.gz
awk '{print $2}' family.ped

# Check slivar binary
conda run -n slivar_env slivar --version

# Verify gnomAD resource file
ls -la /data/extradrive3/reference/slivar/gnomad.hg38.genomes.v3.zip
```

---

## 8. Exomiser / 表現型解析

### 8.1 Exomiser Java version error / ExomiserのJavaバージョンエラー

**Symptom**: `UnsupportedClassVersionError` or `class file version 61.0`

**Cause**: Exomiser 14.0.2 requires Java 17+, but the system default is Java 11.

**Solution**:
```bash
# Use the Exomiser conda environment (has Java 17)
conda activate exomiser
java -version   # Should show 17.x

# Or use the explicit path
/home/user/miniconda3/envs/exomiser/bin/java -version

# The pipeline uses EXOMISER_JAVA variable:
echo $EXOMISER_JAVA
# /home/user/miniconda3/envs/exomiser/bin/java
```

### 8.2 Exomiser OOM with WGS data / WGSデータでExomiserがOOM

**Symptom**: `java.lang.OutOfMemoryError: Java heap space`

**Cause**: WGS VCF contains millions of non-coding variants. Exomiser loads them all into memory for compound het analysis.

**Solution**:
```bash
# Enable variant effect filter (removes non-coding variants before analysis)
export EXOMISER_VARIANT_EFFECT_FILTER=true

# Use AF-filtered VCF (not the full VEP output)
# The pipeline automatically uses af_filtered VCF

# Strip CSQ annotation to reduce memory (pipeline does this automatically)
bcftools annotate -x INFO/CSQ input.vcf.gz -o stripped.vcf.gz

# Increase Java heap if RAM allows
# Edit the Exomiser invocation to add: -Xmx16g
```

### 8.3 Exomiser frequencyFilter fails / Exomiser周波数フィルタ失敗

**Symptom**: `frequencyFilter configuration error` or null pointer in frequency analysis.

**Cause**: Missing `frequencySources` in the Exomiser YAML configuration.

**Solution**: Ensure the Exomiser config YAML includes `frequencySources`:
```yaml
frequencySources:
  - THOUSAND_GENOMES
  - GNOMAD_E_AFR
  - GNOMAD_E_AMR
  - GNOMAD_E_EAS
  - GNOMAD_E_NFE
  - GNOMAD_E_SAS
  - GNOMAD_G_AFR
  - GNOMAD_G_AMR
  - GNOMAD_G_EAS
  - GNOMAD_G_NFE
  - GNOMAD_G_SAS
```

---

## 9. SV Analysis (Manta, Delly, Smoove, SURVIVOR) / SV解析

### 9.1 Manta fails with non-ASCII paths / Mantaが非ASCIIパスで失敗

**Symptom**: `configManta.py: error: argument --bam: can't open file` with Japanese characters in path.

**Cause**: Manta (Python 2) cannot handle non-ASCII file paths.

**Solution**: The pipeline's `setup_safe_path()` automatically creates ASCII symlinks. If running Manta manually:
```bash
# Create ASCII-safe symlink
ln -s "/path/with/日本語/sample.bam" /tmp/ngs_safe_bam.bam
ln -s "/path/with/日本語/sample.bam.bai" /tmp/ngs_safe_bam.bam.bai

# Run Manta with the safe path
configManta.py --bam /tmp/ngs_safe_bam.bam --referenceFasta $REF --runDir ./manta_output
```

### 9.2 Empty SV results / SV結果が空

**Symptom**: `0 SVs detected by Manta` or empty SURVIVOR merge output.

**Cause**: This can be normal for small datasets (WES, subsampled data). The pipeline handles empty results gracefully since v6.1.

**Solution**: No action needed for WES or subsampled test data. For WGS data with unexpectedly few SVs:
```bash
# Check BAM quality
samtools flagstat sample.bam

# Verify BAM is properly sorted and indexed
samtools quickcheck sample.bam && echo "OK" || echo "BAM corrupted"
ls -la sample.bam.bai

# Check individual tool outputs
ls -la $OUTPUT_DIR/sv_analysis/manta/results/variants/
ls -la $OUTPUT_DIR/sv_analysis/delly/
ls -la $OUTPUT_DIR/sv_analysis/smoove/
```

### 9.3 SURVIVOR merge fails / SURVIVOR統合失敗

**Symptom**: `SURVIVOR merge: error reading input file list` or unexpected merge results.

**Cause**: Input file list contains paths to empty or missing VCF files from individual SV callers.

**Solution**:
```bash
# Check the SURVIVOR input file list
cat $OUTPUT_DIR/sv_analysis/survivor/input_vcfs.txt

# Verify each VCF file in the list exists and is non-empty
while read vcf; do
    if [[ -f "$vcf" ]]; then
        echo "[OK] $vcf ($(bcftools view -H "$vcf" | wc -l) variants)"
    else
        echo "[MISSING] $vcf"
    fi
done < $OUTPUT_DIR/sv_analysis/survivor/input_vcfs.txt

# Adjust SURVIVOR parameters if needed
export SURVIVOR_MIN_CALLERS=1    # Require only 1 caller (default: 2)
export SURVIVOR_DISTANCE=1000     # Distance threshold in bp
export SURVIVOR_MIN_SIZE=50       # Minimum SV size in bp
```

---

## 10. CNV Analysis / CNV解析

### 10.1 CNVkit batch failure / CNVkit batch失敗

**Symptom**: `cnvkit.py batch: error` or `No targets found` or `TypeError: unsupported operand type`

**Cause**: WES mode requires a target BED file; WGS mode requires appropriate settings. Missing normal samples for paired analysis.

**Solution**:
```bash
# Activate the correct conda environment
conda activate CNVkit_env

# For WGS mode (no target BED needed)
cnvkit.py batch sample.bam -n -m wgs -f $REF -o cnvkit_output/

# For WES mode (target BED required)
export TARGET_BED=/path/to/exome_targets.bed
cnvkit.py batch sample.bam -n -t $TARGET_BED -f $REF -o cnvkit_output/

# If "no normal samples" error, run without reference:
cnvkit.py batch sample.bam -n -m wgs -f $REF --drop-low-coverage -o cnvkit_output/
```

### 10.2 GATK gCNV errors / GATK gCNVエラー

**Symptom**: GATK CollectReadCounts fails or DetermineGermlineContigPloidy errors.

**Cause**: BAM file issues, incorrect interval list, or insufficient samples for cohort mode.

**Solution**:
```bash
# GATK gCNV requires proper interval list
# For WGS, generate intervals:
gatk PreprocessIntervals -R $REF --bin-length 1000 --padding 0 -O intervals.interval_list

# Verify BAM is valid
gatk ValidateSamFile -I sample.bam -MODE SUMMARY

# Skip GATK gCNV if problematic
export RUN_GATK_GCNV=false
```

---

## 11. Repeat / Mobile Element Analysis / リピート・ME解析

### 11.1 ExpansionHunter not found or catalog error / ExpansionHunterが見つからない

**Symptom**: `ExpansionHunter not found` or `Error: Could not open variant catalog`

**Cause**: ExpansionHunter v5 binary not installed, or variant catalog path incorrect.

**Solution**:
```bash
# Verify installation
ls -la /home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter

# If not installed
cd /home/user/NGS/tools
wget https://github.com/Illumina/ExpansionHunter/releases/download/v5.0.0/ExpansionHunter-v5.0.0-linux_x86_64.tar.gz
tar xzf ExpansionHunter-v5.0.0-linux_x86_64.tar.gz

# Verify variant catalog exists
ls -la /home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/grch38/variant_catalog.json

# Run manually to test
/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter \
    --reads sample.bam \
    --reference $REF \
    --variant-catalog /home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/grch38/variant_catalog.json \
    --output-prefix test_output

# Skip if not needed
export RUN_EXPANSION_HUNTER=false
```

### 11.2 MEGAnE k-mer database missing / MEGAnE k-merデータベースが見つからない

**Symptom**: `MEGAnE k-mer database not found` or `Cannot open k-mer DB`

**Cause**: MEGAnE requires a pre-built k-mer database, which takes significant time and disk space to construct.

**Solution**:
```bash
# Check if k-mer DB exists
ls -la /data/extradrive3/reference/megane/kmer_db/

# Build k-mer DB (this takes several hours)
cd /home/user/NGS/scripts/setup
./setup_megane_kmer_db.sh

# Or skip MEGAnE if k-mer DB is not ready
export RUN_MEGANE=false

# Verify MEGAnE installation
ls -la /home/user/NGS/tools/MEGAnE/
conda run -n megane_env python -c "import pysam; print('OK')"
```

**Note**: The k-mer database build requires the following conda environment and reference files:
- Conda environment: `megane_env`
- Reference genome: GRCh38 FASTA
- BLAST database of the reference
- RepeatMasker output (`.fa.out`)

---

## 12. Excel Output / Excel出力

### 12.1 Excel generation fails / Excel生成失敗

**Symptom**: `ModuleNotFoundError: No module named 'openpyxl'` or `vcf_to_excel_pysam.py: error`

**Cause**: Wrong conda environment (openpyxl/pysam not installed), or VCF input file missing CSQ header.

**Solution**:
```bash
# Ensure vep115 environment is active (has pysam, openpyxl, pandas)
conda activate vep115
python -c "import pysam, openpyxl, pandas; print('All modules OK')"

# Valid Excel modes: minimal, standard, comprehensive
export EXCEL_MODE=standard

# Test Excel generation manually
python /home/user/NGS/scripts/vcf_to_excel_pysam.py \
    --input sample_vep.vcf.gz \
    --output sample_output.xlsx \
    --mode standard
```

**Note**: Use `--mode standard` (default). The mode `trio` is NOT a valid option; use `standard` for trio analyses.

---

## 13. GUI Issues / GUIの問題

### 13.1 PyQt5 import error / PyQt5インポートエラー

**Symptom**: `ModuleNotFoundError: No module named 'PyQt5'`

**Cause**: PyQt5 not installed, or running from wrong Python environment.

**Solution**:
```bash
# Install PyQt5 system-wide
sudo apt install python3-pyqt5

# Or install via pip
pip3 install PyQt5

# Launch GUI
python3 /home/user/NGS/scripts/gui/ngs_pipeline_gui.py
```

### 13.2 GUI pipeline launch fails / GUIからパイプライン起動失敗

**Symptom**: Pipeline starts but immediately fails when launched from the GUI.

**Cause**: GUI inherits a different shell environment than terminal. Conda may not be initialized.

**Solution**: Check the GUI log file for details:
```bash
# GUI writes logs to these locations
cat $OUTPUT_DIR/pipeline.log
cat $OUTPUT_DIR/gui_log.json

# Ensure the GUI uses the correct callback settings
# These are set automatically by the GUI:
# GUI_MODE=true
# GUI_PROGRESS_FILE=<path>
# GUI_LOG_FILE=<path>
# GUI_CALLBACK_URL=http://localhost:<port>/callback
```

---

## Log Files / ログファイル

The pipeline generates several log files for debugging:

| File | Description | Contents |
|------|-------------|----------|
| `pipeline.log` | Main pipeline log | All step outputs, warnings, errors |
| `timing.tsv` | Step timing | Step number, description, elapsed time (HH:MM:SS) |
| `audit_log.tsv` | Audit log | Immutable record of all pipeline events |
| `run_manifest.json` | Run manifest | Tool versions, reference checksums, configuration |
| `summary/resource_usage.tsv` | Resource usage | RAM, CPU, GPU utilization over time |
| `gui_log.json` | GUI log (if GUI mode) | JSON-formatted log for GUI display |

---

## Quick Diagnostic Commands / クイック診断コマンド

```bash
# Check all conda environments
conda env list

# Check core tools
conda run -n wes samtools --version | head -1
conda run -n wes gatk --version 2>&1 | head -1
conda run -n vep115 vep --help | head -3
/home/user/miniconda3/envs/exomiser/bin/java -version

# Check SV/CNV tools
conda run -n CNVkit_env cnvkit.py version
conda run -n delly_env delly --version
conda run -n manta_env configManta.py --version 2>&1 || echo "Manta OK"
conda run -n phasing_env whatshap --version

# Check GPU status
nvidia-smi
docker run --rm --gpus all nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1 pbrun --version

# Check reference files
REF_BASE=/data/extradrive3/reference
for f in genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta \
         dbnsfp/dbNSFP5.3.1a_grch38.gz \
         clinvar/clinvar.vcf.gz \
         spliceai/spliceai_scores.raw.snv.hg38.vcf.gz; do
    [ -f "$REF_BASE/$f" ] && echo "[OK] $f" || echo "[MISSING] $f"
done

# Check disk space on all relevant mounts
df -h /home/user/ /data/extradrive2/ /data/extradrive3/ /dev/shm/
```

---

## Resume and Skip / レジュームとスキップ

If a pipeline fails at a specific step, you can resume from that step or skip problematic steps:

```bash
# Resume from step 5 (skips steps 1-4)
export RESUME_FROM=5
./scripts/run_trio_pipeline_v6_optimized.sh config.tsv

# Resume from sub-step 3b
export RESUME_FROM=3b

# Skip specific steps
export SKIP_STEPS="5,7,11"

# Skip entire module categories
export RUN_SV_ANALYSIS=false     # Skip all SV tools
export RUN_CNVKIT=false          # Skip CNVkit
export RUN_EXPANSION_HUNTER=false  # Skip ExpansionHunter
export RUN_MEGANE=false          # Skip MEGAnE
export RUN_EXOMISER=false        # Skip Exomiser
```

---

*Last updated: 2026-02-09*
