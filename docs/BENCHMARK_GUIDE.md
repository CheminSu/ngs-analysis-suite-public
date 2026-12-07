# Benchmark Guide / ベンチマークガイド

## Overview

This guide describes how to validate the NGS Pipeline v6.1 variant calling accuracy
using GIAB (Genome in a Bottle) truth sets and hap.py.

---

## 1. Truth Set Versions

| Item | Value |
|------|-------|
| Reference sample | HG001 (NA12878) |
| Truth set version | GIAB v4.2.1 (NIST v4.2.1) |
| High-confidence VCF | `HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` |
| High-confidence BED | `HG001_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` |
| Download | https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv4.2.1/GRCh38/ |
| MD5 (VCF) | Verify after download with `md5sum` |

### Alternative truth sets

| Sample | Use case |
|--------|----------|
| HG002 (Ashkenazi son) | Trio validation (proband) |
| HG003 (Ashkenazi father) | Trio validation (father) |
| HG004 (Ashkenazi mother) | Trio validation (mother) |
| HG005 (Han Chinese son) | Population diversity validation |

---

## 2. Benchmark Tools

### hap.py (primary)

| Property | Value |
|----------|-------|
| Version | v0.3.12 |
| Docker image | `jmcdani20/hap.py:v0.3.12` |
| SHA256 digest | `sha256:0812d37e7210011e407914deb3da2094ec8258077b21d3211e694e5ca303b489` |
| Wrapper script | `scripts/benchmark/run_happy.sh` |
| Metrics | TP, FP, FN, Recall, Precision, F1 (SNP + INDEL separately) |

### bcftools isec (fallback)

When Docker is unavailable, `run_happy.sh` falls back to `bcftools isec`.
This provides approximate TP/FP/FN counts but does not perform
variant normalization or complex allele comparison.

### truvari (SV benchmarking)

For structural variant benchmarking against GIAB SV truth sets.
Wrapper: `scripts/benchmark/run_giab_benchmark.sh`

---

## 3. Running Benchmarks

### SNV/InDel benchmark with hap.py

```bash
# Basic usage
bash scripts/benchmark/run_happy.sh \
    /path/to/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    /path/to/pipeline/output_quality_filtered.vcf.gz \
    -r /data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta \
    -f /path/to/giab/HG001_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    -o results/benchmark/hg001_happy \
    -t 8

# Without Docker (bcftools isec fallback)
bash scripts/benchmark/run_happy.sh \
    truth.vcf.gz query.vcf.gz \
    --no-docker \
    -o results/benchmark/hg001_isec
```

### Full GIAB benchmark (SNV + SV)

```bash
export PIPELINE_VCF=/path/to/snv_output.vcf.gz
export TRUTH_VCF=/path/to/giab/HG001_benchmark.vcf.gz
export TRUTH_BED=/path/to/giab/HG001_benchmark.bed
export PIPELINE_SV_VCF=/path/to/sv_output.vcf.gz
export TRUTH_SV_VCF=/path/to/giab/HG002_SVs_Tier1_v0.6.vcf.gz
export REF_GENOME=/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta

bash scripts/benchmark/run_giab_benchmark.sh
```

---

## 4. Expected Performance

### SNV (Single Nucleotide Variants)

| Metric | Expected | Minimum acceptable |
|--------|----------|-------------------|
| Recall | > 0.995 | > 0.990 |
| Precision | > 0.999 | > 0.995 |
| F1 | > 0.997 | > 0.993 |

### InDel

| Metric | Expected | Minimum acceptable |
|--------|----------|-------------------|
| Recall | > 0.990 | > 0.950 |
| Precision | > 0.995 | > 0.950 |
| F1 | > 0.992 | > 0.950 |

### Structural Variants (truvari)

| Metric | Expected |
|--------|----------|
| F1 | > 0.80 |

---

## 5. Interpreting Results

### hap.py output files

| File | Description |
|------|-------------|
| `*.summary.csv` | Main metrics table (Recall, Precision, F1 by type) |
| `*.extended.csv` | Detailed breakdown by variant type and size |
| `*.vcf.gz` | Annotated VCF with TP/FP/FN labels |
| `*.roc.*` | ROC curve data for quality score thresholds |

### Key columns in summary.csv

| Column | Meaning |
|--------|---------|
| Type | `SNP` or `INDEL` |
| TRUTH.TOTAL | Total variants in truth set (within BED) |
| TRUTH.TP | True positives (correctly called) |
| TRUTH.FN | False negatives (missed) |
| QUERY.FP | False positives (wrong calls) |
| METRIC.Recall | TP / (TP + FN) |
| METRIC.Precision | TP / (TP + FP) |
| METRIC.F1_Score | Harmonic mean of Recall and Precision |

---

## 6. Limitations

1. **GPU non-determinism**: Parabricks DeepVariant may produce ±1 variant differences across GPU hardware.
2. **bcftools fallback**: The bcftools isec fallback does not perform variant normalization, so metrics may be slightly pessimistic compared to hap.py.
3. **Population bias**: GIAB HG001 is of European descent. Performance on underrepresented populations may differ.
4. **Region coverage**: Benchmarks are limited to GIAB high-confidence regions. Difficult regions (centromeres, segmental duplications) are excluded.
5. **SV truth sets**: GIAB SV truth sets are less mature than SNV/InDel sets. SV metrics should be interpreted with caution.

---

## 7. CI Integration

Benchmark validation is included in CI via:
- `scripts/tests/test_benchmark.sh` — Validates benchmark scripts exist and are functional
- `scripts/tests/test_benchmark.py` — Unit tests for `parse_happy_csv.py`
- `.github/workflows/ci.yml` → `benchmark-tests` job

For full accuracy validation, run the benchmark manually with real GIAB data
(not included in CI due to data size constraints).
