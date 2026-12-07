#!/bin/bash
set -euo pipefail

# ============================================================================
# hg19 BAM → hg38 Re-alignment Pipeline
#
# Converts hg19 BAMs to hg38 using:
#   BAM → FASTQ (samtools) → bwa-mem2 alignment → sort → markdup → hg38 BAM
#
# Usage:
#   bash convert_hg19_bam_to_hg38.sh [MAX_SAMPLES]
#
# Default: process all 101 samples in parallel (8 at a time)
# ============================================================================

INPUT_DIR="/data/extradrive3/ctr/bam"
OUTPUT_DIR="/data/extradrive3/ctr/bam_hg38"
FASTA="/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
THREADS=8
MAX_PARALLEL=4
MAX_SAMPLES="${1:-999}"

mkdir -p "$OUTPUT_DIR"

echo "=== hg19 → hg38 BAM Re-alignment ==="
echo "Input:  $INPUT_DIR"
echo "Output: $OUTPUT_DIR"
echo "Reference: $FASTA"
echo ""

convert_one() {
    local bam="$1"
    local sample=$(basename "$bam" .bam)
    local out_bam="$OUTPUT_DIR/${sample}_hg38.bam"

    if [ -f "$out_bam" ]; then
        echo "  [SKIP] $sample (already exists)"
        return 0
    fi

    echo "  [START] $sample..."
    local tmpdir=$(mktemp -d)

    # 1. BAM → FASTQ (name-sorted, paired-end)
    samtools sort -n -@ 4 "$bam" -o "$tmpdir/${sample}_nsort.bam" 2>/dev/null
    samtools fastq -@ 4 \
        -1 "$tmpdir/${sample}_R1.fq.gz" \
        -2 "$tmpdir/${sample}_R2.fq.gz" \
        -0 /dev/null -s /dev/null \
        "$tmpdir/${sample}_nsort.bam" 2>/dev/null
    rm -f "$tmpdir/${sample}_nsort.bam"

    # 2. bwa-mem2 alignment to hg38
    bwa-mem2 mem -t $THREADS \
        -R "@RG\tID:${sample}\tSM:${sample}\tPL:ILLUMINA\tLB:lib1\tPU:${sample}" \
        "$FASTA" \
        "$tmpdir/${sample}_R1.fq.gz" "$tmpdir/${sample}_R2.fq.gz" 2>/dev/null \
        | samtools sort -@ 4 -o "$tmpdir/${sample}_sorted.bam"
    rm -f "$tmpdir/${sample}_R1.fq.gz" "$tmpdir/${sample}_R2.fq.gz"

    # 3. Mark duplicates
    samtools markdup -@ 4 "$tmpdir/${sample}_sorted.bam" "$out_bam" 2>/dev/null
    samtools index "$out_bam"
    rm -f "$tmpdir/${sample}_sorted.bam"

    rmdir "$tmpdir" 2>/dev/null || true
    echo "  [DONE] $sample → $out_bam"
}

export -f convert_one
export OUTPUT_DIR FASTA THREADS

# Process BAMs
count=0
for bam in "$INPUT_DIR"/*.bam; do
    if [ $count -ge $MAX_SAMPLES ]; then
        break
    fi
    convert_one "$bam" &

    count=$((count + 1))
    # Limit parallel jobs
    if [ $((count % MAX_PARALLEL)) -eq 0 ]; then
        wait
        echo "--- Batch $count done ---"
    fi
done
wait

echo ""
echo "=== Conversion Complete ==="
echo "Output BAMs: $(ls $OUTPUT_DIR/*_hg38.bam 2>/dev/null | wc -l)"
echo "Directory: $OUTPUT_DIR"
