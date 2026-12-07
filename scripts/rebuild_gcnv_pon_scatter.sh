#!/bin/bash
# Scattered GermlineCNVCaller COHORT — fast parallel re-run.
# Reuses filtered_intervals.interval_list / annotated_intervals.tsv / ploidy-calls
# already produced (skips Preprocess/Annotate/Filter/Ploidy). Splits intervals
# into N shards and fits them in parallel → model shards.
set -euo pipefail
OUT=/data/extradrive3/reference/gcnv_model_mappability_20260621
REF=/data/extradrive3/reference
HDF=$REF/20260318_ReadCount/gCNV_hdf
IMG=broadinstitute/gatk:4.5.0.0
NSHARD=${1:-24}
NPAR=${2:-12}
cd "$OUT"

echo "[$(date +%T)] scatter rebuild: NSHARD=$NSHARD NPAR=$NPAR"

# clean partial outputs from the killed single-shard run
rm -rf gcnv-model gcnv-calls gcnv-tracking scatter shard_* 2>/dev/null || true

COUNT_ARGS=""; for h in "$HDF"/*.hdf5; do COUNT_ARGS="$COUNT_ARGS -I /hdf/$(basename "$h")"; done

# 1) split intervals
mkdir -p scatter
docker run --rm -v "$REF:$REF" -e HOME=/tmp -w "$OUT" "$IMG" \
  gatk IntervalListTools \
    --INPUT filtered_intervals.interval_list \
    --SUBDIVISION_MODE INTERVAL_COUNT \
    --SCATTER_CONTENT $(( (198622 / NSHARD) + 1 )) \
    --OUTPUT scatter > scatter.log 2>&1
ls -d scatter/temp_* | wc -l | xargs echo "[$(date +%T)] shards created:"

# 2) GermlineCNVCaller COHORT per shard, parallel
run_shard() {
  k=$1; shardlist=$2
  docker run --rm -v "$REF:$REF" -v "$HDF:/hdf" -e HOME=/tmp \
    -e "THEANO_FLAGS=base_compiledir=/tmp/th_$k,blas__ldflags=-lmkl_rt" \
    -e OMP_NUM_THREADS=2 -e MKL_NUM_THREADS=2 -e OPENBLAS_NUM_THREADS=2 \
    -w "$OUT" "$IMG" \
    gatk GermlineCNVCaller --run-mode COHORT \
      -L "$shardlist" --interval-merging-rule OVERLAPPING_ONLY \
      $COUNT_ARGS --contig-ploidy-calls ploidy-calls \
      --annotated-intervals annotated_intervals.tsv \
      --max-training-epochs 25 --num-thermal-advi-iters 750 \
      --max-advi-iter-first-epoch 1500 --max-advi-iter-subsequent-epochs 100 \
      --convergence-snr-averaging-window 100 --convergence-snr-countdown-window 10 \
      --output "shard_$k" --output-prefix gcnv > "shard_$k.log" 2>&1 \
    && echo "[$(date +%T)] shard $k DONE" || echo "[$(date +%T)] shard $k FAILED"
}
export -f run_shard; export REF HDF IMG OUT COUNT_ARGS

i=0
for d in scatter/temp_*/scattered.interval_list; do echo "$i $d"; i=$((i+1)); done \
  | xargs -P "$NPAR" -L1 bash -c 'run_shard "$@"' _

NOK=$(ls -d shard_*/gcnv-model 2>/dev/null | wc -l)
echo "[$(date +%T)] model shards built: $NOK / $NSHARD"
if [ "$NOK" -eq "$NSHARD" ]; then
  echo "ALL_SHARDS_DONE. New scattered model in $OUT/shard_*/gcnv-model"
else
  echo "INCOMPLETE: only $NOK/$NSHARD shards — check shard_*.log"
fi
