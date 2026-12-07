#!/bin/bash
# Build gCNV Twist PoN from 10 Twist BAMs
# Output: /data/extradrive3/reference/twist/pon/gcnv/
set -euo pipefail

FASTA="/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
TWIST_BED="/data/extradrive3/reference/twist/Twist_Comprehensive_Exome_Covered_Targets_hg38.bed"
PRIORS="/home/user/NGS/scripts/contig_ploidy_priors.tsv"
BAM_DIR="/data/extradrive2/NGS/ctr/bam"
OUTDIR="/data/extradrive3/reference/twist/pon/gcnv"
DOCKER_OPTS="-v /home/user:/home/user -v /data:/data -v /tmp:/tmp"
GATK="docker run --rm $DOCKER_OPTS broadinstitute/gatk:4.5.0.0 gatk"
NTHREADS=8

mkdir -p "$OUTDIR"/{counts,intervals,ploidy,model}

echo "=== Step 1: Create Twist interval list ==="
# Convert BED to interval_list (Picard format)
INTERVAL_LIST="$OUTDIR/intervals/twist_targets.interval_list"
if [ ! -f "$INTERVAL_LIST" ]; then
    $GATK BedToIntervalList \
        -I "$TWIST_BED" \
        -O "$INTERVAL_LIST" \
        -SD "${FASTA%.fasta}.dict"
    echo "  Created: $INTERVAL_LIST"
else
    echo "  Already exists: $INTERVAL_LIST"
fi

echo "=== Step 2: PreprocessIntervals ==="
PREPROCESSED="$OUTDIR/intervals/twist_preprocessed.interval_list"
if [ ! -f "$PREPROCESSED" ]; then
    $GATK PreprocessIntervals \
        -R "$FASTA" \
        -L "$INTERVAL_LIST" \
        --bin-length 0 \
        --padding 250 \
        --interval-merging-rule OVERLAPPING_ONLY \
        -O "$PREPROCESSED"
    echo "  Created: $PREPROCESSED"
else
    echo "  Already exists: $PREPROCESSED"
fi

echo "=== Step 3: AnnotateIntervals ==="
ANNOTATED="$OUTDIR/intervals/twist_annotated.tsv"
if [ ! -f "$ANNOTATED" ]; then
    $GATK AnnotateIntervals \
        -R "$FASTA" \
        -L "$PREPROCESSED" \
        --interval-merging-rule OVERLAPPING_ONLY \
        -O "$ANNOTATED"
    echo "  Created: $ANNOTATED"
else
    echo "  Already exists: $ANNOTATED"
fi

echo "=== Step 4: CollectReadCounts for 10 Twist BAMs ==="
COUNT_FILES=""
for BAM in "$BAM_DIR"/Macro_t2m_*.bqsr.bam; do
    SAMPLE=$(basename "$BAM" .bqsr.bam)
    HDF="$OUTDIR/counts/${SAMPLE}.counts.hdf5"
    if [ ! -f "$HDF" ]; then
        echo "  Processing: $SAMPLE"
        $GATK CollectReadCounts \
            -I "$BAM" \
            -L "$PREPROCESSED" \
            --interval-merging-rule OVERLAPPING_ONLY \
            -R "$FASTA" \
            -O "$HDF" &
    else
        echo "  Already exists: $HDF"
    fi
    COUNT_FILES="$COUNT_FILES -I $HDF"
done
# Wait for all parallel CollectReadCounts to finish
wait
echo "  All 10 CollectReadCounts done."

echo "=== Step 5: DetermineGermlineContigPloidy (COHORT mode) ==="
PLOIDY_DIR="$OUTDIR/ploidy"
if [ ! -d "$PLOIDY_DIR/ploidy-calls" ]; then
    # Build input args
    INPUT_ARGS=""
    for HDF in "$OUTDIR"/counts/*.counts.hdf5; do
        INPUT_ARGS="$INPUT_ARGS -I $HDF"
    done

    $GATK DetermineGermlineContigPloidy \
        $INPUT_ARGS \
        --contig-ploidy-priors "$PRIORS" \
        --output "$PLOIDY_DIR" \
        --output-prefix ploidy \
        --verbosity WARNING
    echo "  Ploidy model created."
else
    echo "  Already exists: $PLOIDY_DIR/ploidy-calls"
fi

echo "=== Step 6: GermlineCNVCaller (COHORT mode) ==="
MODEL_DIR="$OUTDIR/model"
if [ ! -d "$MODEL_DIR/gcnv-model" ]; then
    # Build input args
    INPUT_ARGS=""
    for HDF in "$OUTDIR"/counts/*.counts.hdf5; do
        INPUT_ARGS="$INPUT_ARGS -I $HDF"
    done

    $GATK GermlineCNVCaller \
        --run-mode COHORT \
        $INPUT_ARGS \
        --contig-ploidy-calls "$PLOIDY_DIR/ploidy-calls" \
        --annotated-intervals "$ANNOTATED" \
        --interval-merging-rule OVERLAPPING_ONLY \
        --output "$MODEL_DIR" \
        --output-prefix gcnv \
        --verbosity WARNING
    echo "  gCNV model created."
else
    echo "  Already exists: $MODEL_DIR/gcnv-model"
fi

echo "=== DONE ==="
echo "gCNV Twist PoN created at: $OUTDIR"
echo "  Model: $MODEL_DIR/gcnv-model"
echo "  Ploidy: $PLOIDY_DIR/ploidy-calls"
echo "  Counts: $OUTDIR/counts/ (10 HDF5 files)"
ls -la "$OUTDIR"/counts/*.hdf5 2>/dev/null | wc -l
echo " HDF5 files"
