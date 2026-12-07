#!/bin/bash
# Rebuild the GATK-gCNV panel-of-normals model with mappability + empirical
# low-MAPQ interval exclusion (2026 standard root-cause fix for read-depth
# deletion artifacts). Reuses the 100 cohort counts HDF5 (no BAM re-counting).
#
# Outputs a new model dir: <OUTDIR>/{gcnv-model, ploidy-model, ploidy-calls,
# filtered_intervals.interval_list}. Wire it via params.gcnv_saved_model_dir.
set -euo pipefail

REF=/data/extradrive3/reference
RC=$REF/20260318_ReadCount
MAPDIR=$REF/mappability
FASTA=$REF/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
INTERVALS=$RC/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.interval_list
PLOIDY_PRIORS=$RC/gcnv_model/ploidy-model/contig_ploidy_prior.tsv
MAP_TRACK=$MAPDIR/k100.umap.clean.bed.gz
EXCLUDE_BED=$MAPDIR/cnv_exclude_combined.bed     # built below
HDF_DIR=$RC/gCNV_hdf
OUTDIR=${1:-$REF/gcnv_model_mappability_$(date +%Y%m%d)}
GATK_IMG=broadinstitute/gatk:4.5.0.0

mkdir -p "$OUTDIR"
cd "$OUTDIR"
echo "[$(date +%T)] OUTDIR=$OUTDIR"

# ── combined exclude BED: empirical low-MAPQ ∪ problematic(segdup∪blacklist) ──
source /home/user/miniconda3/etc/profile.d/conda.sh; conda activate base
cat "$MAPDIR/empirical_low_mapq.bed" "$MAPDIR/cnv_problematic_regions.bed" \
  | sort -k1,1 -k2,2n | bedtools merge -i - > "$EXCLUDE_BED"
echo "[$(date +%T)] combined exclude: $(wc -l < $EXCLUDE_BED) regions, $(awk '{s+=$3-$2}END{printf "%.1f Mb",s/1e6}' $EXCLUDE_BED)"

# ── count args (100 cohort HDF5) ──
COUNT_ARGS=""
for h in "$HDF_DIR"/*.hdf5; do COUNT_ARGS="$COUNT_ARGS -I /hdf/$(basename $h)"; done
N=$(ls "$HDF_DIR"/*.hdf5 | wc -l)
echo "[$(date +%T)] cohort counts: $N"

# docker run helper (mount ref + outdir + hdf)
DR="docker run --rm -v $REF:$REF -v $OUTDIR:$OUTDIR -v $HDF_DIR:/hdf \
   -e THEANO_FLAGS=base_compiledir=/tmp/theano -e HOME=/tmp -w $OUTDIR $GATK_IMG"

# 1) AnnotateIntervals with Umap mappability track
echo "[$(date +%T)] AnnotateIntervals (+mappability)..."
$DR gatk AnnotateIntervals -R "$FASTA" -L "$INTERVALS" \
    --mappability-track "$MAP_TRACK" \
    --interval-merging-rule OVERLAPPING_ONLY -O annotated_intervals.tsv

# 2) FilterIntervals (mappability >=0.9 + count stats) then subtract exclude BED
echo "[$(date +%T)] FilterIntervals..."
$DR gatk FilterIntervals -L "$INTERVALS" \
    --annotated-intervals annotated_intervals.tsv $COUNT_ARGS \
    --minimum-mappability 0.9 \
    --interval-merging-rule OVERLAPPING_ONLY -O filtered_map.interval_list

# subtract empirical low-MAPQ ∪ problematic from the filtered list
grep "^@" filtered_map.interval_list > filtered_intervals.interval_list
grep -v "^@" filtered_map.interval_list \
  | awk 'BEGIN{OFS="\t"}{print $1,$2-1,$3,$4,$5}' \
  | bedtools subtract -A -a - -b "$EXCLUDE_BED" \
  | awk 'BEGIN{OFS="\t"}{print $1,$2+1,$3,$4,$5}' >> filtered_intervals.interval_list
NkeptB=$(grep -vc "^@" filtered_intervals.interval_list)
NorigB=$(grep -vc "^@" filtered_map.interval_list)
echo "[$(date +%T)] intervals: map-filtered=$NorigB → after low-MAPQ/problematic subtract=$NkeptB (excluded $((NorigB-NkeptB)))"

# 3) DetermineGermlineContigPloidy COHORT
echo "[$(date +%T)] DetermineGermlineContigPloidy..."
$DR gatk DetermineGermlineContigPloidy \
    -L filtered_intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
    $COUNT_ARGS --contig-ploidy-priors "$PLOIDY_PRIORS" \
    --output . --output-prefix ploidy

# 4) GermlineCNVCaller COHORT  (heavy: hours)
echo "[$(date +%T)] GermlineCNVCaller COHORT (this is the long step)..."
$DR gatk GermlineCNVCaller --run-mode COHORT \
    -L filtered_intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
    $COUNT_ARGS --contig-ploidy-calls ploidy-calls \
    --annotated-intervals annotated_intervals.tsv \
    --output . --output-prefix gcnv

# normalize dir names for CASE-mode reuse
[ -d gcnv-model ] && echo "[$(date +%T)] model built: gcnv-model/"
cp filtered_intervals.interval_list gcnv-model/ 2>/dev/null || true
echo "[$(date +%T)] DONE. New model: $OUTDIR (gcnv-model/, ploidy-model/, ploidy-calls/)"
