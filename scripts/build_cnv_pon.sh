#!/bin/bash
set -euo pipefail

# ============================================================================
# CNV PoN Builder: CNVkit / ExomeDepth / ClinCNV / XHMM
#
# Usage:
#   bash build_cnv_pon.sh --kit twist    # Twist 10 samples
#   bash build_cnv_pon.sh --kit nanbyome # Nanbyome 100 samples (CNVkit/XHMM only)
# ============================================================================

KIT="${1:---kit}"
KIT_NAME="${2:-twist}"

FASTA="/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

if [ "$KIT_NAME" = "twist" ]; then
    BAM_DIR="/data/extradrive2/NGS/ctr/bam"
    BAM_PATTERN="Macro_t2m_*.bqsr.bam"
    TARGET_BED="/data/extradrive3/reference/twist/Twist_Comprehensive_Exome_Covered_Targets_hg38.bed"
    OUT_DIR="/data/extradrive3/reference/twist/pon"
    INTERVAL_LIST=""  # Will create from BED
elif [ "$KIT_NAME" = "nanbyome" ]; then
    BAM_DIR="/data/extradrive3/ctr/bam"
    BAM_PATTERN="*.bam"
    TARGET_BED="/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed"
    OUT_DIR="/data/extradrive3/reference/20260318_ReadCount/pon_extra"
    INTERVAL_LIST="/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.interval_list"
else
    echo "Unknown kit: $KIT_NAME (use 'twist' or 'nanbyome')"
    exit 1
fi

mkdir -p "$OUT_DIR"/{cnvkit,exomedepth,clincnv,xhmm}
echo "Kit: $KIT_NAME"
echo "BAMs: $(ls $BAM_DIR/$BAM_PATTERN 2>/dev/null | wc -l)"
echo "Target BED: $TARGET_BED"
echo "Output: $OUT_DIR"

# ============================================================================
# 1. CNVkit PoN (.cnn reference)
# ============================================================================
echo ""
echo "=== Building CNVkit PoN ==="
NORMAL_BAMS=$(ls $BAM_DIR/$BAM_PATTERN 2>/dev/null | tr '\n' ' ')

if [ -n "$NORMAL_BAMS" ]; then
    # Create access file (mappable regions)
    cnvkit.py access $FASTA -o $OUT_DIR/cnvkit/access.bed 2>/dev/null || true

    # Build reference from normal BAMs
    cnvkit.py batch \
        --normal $NORMAL_BAMS \
        --targets $TARGET_BED \
        --fasta $FASTA \
        --access $OUT_DIR/cnvkit/access.bed \
        --output-reference $OUT_DIR/cnvkit/pon_reference.cnn \
        --output-dir $OUT_DIR/cnvkit/batch_output \
        -p 8 \
        --drop-low-coverage 2>&1 | tee $OUT_DIR/cnvkit/build.log

    echo "CNVkit PoN: $OUT_DIR/cnvkit/pon_reference.cnn"
else
    echo "No BAMs found, skipping CNVkit"
fi

# ============================================================================
# 2. ExomeDepth Reference Counts
# ============================================================================
if [ "$KIT_NAME" = "twist" ]; then
    echo ""
    echo "=== Building ExomeDepth Reference Counts ==="
    # ExomeDepth needs per-sample read counts in a TSV
    # Use samtools bedcov for each sample
    echo -e "chr\tstart\tend\t$(ls $BAM_DIR/$BAM_PATTERN | xargs -I{} basename {} .bqsr.bam | tr '\n' '\t' | sed 's/\t$//')" > $OUT_DIR/exomedepth/reference_counts.tsv

    # Process each region
    bedtools multicov -bams $BAM_DIR/$BAM_PATTERN -bed $TARGET_BED >> $OUT_DIR/exomedepth/reference_counts.tsv 2>/dev/null || \
    echo "ExomeDepth multicov failed (install bedtools multicov)"

    echo "ExomeDepth counts: $OUT_DIR/exomedepth/reference_counts.tsv"
fi

# ============================================================================
# 3. ClinCNV Coverage Files
# ============================================================================
if [ "$KIT_NAME" = "twist" ]; then
    echo ""
    echo "=== Building ClinCNV Coverage Files ==="
    for bam in $BAM_DIR/$BAM_PATTERN; do
        sample=$(basename $bam .bqsr.bam)
        if [ ! -f "$OUT_DIR/clincnv/${sample}.cov" ]; then
            echo "  Processing $sample..."
            bedtools multicov -bams $bam -bed $TARGET_BED | \
                awk -F'\t' '{print $1"\t"$2"\t"$3"\t"$NF}' > $OUT_DIR/clincnv/${sample}.cov 2>/dev/null || true
        fi
    done
    echo "ClinCNV coverage files: $OUT_DIR/clincnv/"
fi

# ============================================================================
# 4. XHMM Depth Matrix
# ============================================================================
echo ""
echo "=== Building XHMM Depth Matrix ==="

GATK3_JAR="/home/user/NGS/tools/GenomeAnalysisTK-3.8-1-0/GenomeAnalysisTK.jar"

# Create interval_list from BED if not provided
if [ -z "$INTERVAL_LIST" ]; then
    # Convert BED to interval_list
    INTERVAL_LIST="$OUT_DIR/xhmm/targets.interval_list"
    awk '{print $1":"$2+1"-"$3}' $TARGET_BED > $INTERVAL_LIST
fi

# Collect depth per sample
DEPTH_FILES=""
for bam in $BAM_DIR/$BAM_PATTERN; do
    sample=$(basename $bam .bqsr.bam 2>/dev/null || basename $bam .bam)
    depth_file="$OUT_DIR/xhmm/${sample}_depth"
    if [ ! -f "${depth_file}.sample_interval_summary" ]; then
        echo "  DepthOfCoverage: $sample..."
        if [ -f "$GATK3_JAR" ]; then
            java -Xmx8g -jar $GATK3_JAR \
                -T DepthOfCoverage \
                -R $FASTA \
                -I $bam \
                -L $INTERVAL_LIST \
                --minBaseQuality 0 --minMappingQuality 20 \
                --start 1 --stop 5000 --nBins 200 \
                -o $depth_file \
                --omitDepthOutputAtEachBase \
                --omitLocusTable \
                --omitPerSampleStats 2>/dev/null || echo "    GATK3 failed for $sample"
        else
            echo "    GATK3 not found, skipping XHMM depth collection"
            break
        fi
    fi
    if [ -f "${depth_file}.sample_interval_summary" ]; then
        DEPTH_FILES="$DEPTH_FILES --GATKdepths ${depth_file}.sample_interval_summary"
    fi
done

if [ -n "$DEPTH_FILES" ]; then
    echo "  Merging depth matrices..."
    xhmm --mergeGATKdepths \
        -o $OUT_DIR/xhmm/pon_depth_matrix.txt \
        $DEPTH_FILES 2>/dev/null || echo "  xhmm merge failed"
    echo "XHMM PoN matrix: $OUT_DIR/xhmm/pon_depth_matrix.txt"
fi

echo ""
echo "=== PoN Build Complete ==="
echo "Kit: $KIT_NAME"
echo "CNVkit:    $OUT_DIR/cnvkit/pon_reference.cnn"
[ "$KIT_NAME" = "twist" ] && echo "ExomeDepth: $OUT_DIR/exomedepth/reference_counts.tsv"
[ "$KIT_NAME" = "twist" ] && echo "ClinCNV:   $OUT_DIR/clincnv/"
echo "XHMM:     $OUT_DIR/xhmm/pon_depth_matrix.txt"
