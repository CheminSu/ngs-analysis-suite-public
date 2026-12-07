#!/bin/bash
# =============================================================================
# build_pon_v3_altrescue.sh — Twist PoN v3 (alt-rescue 部分再整列 BAM 25 検体) のフル構築
#   build_pon_ssv6.sh の build_kit() をそのまま流用 (定義を sed で取り込む)。
#   gCNV intervals は pon_v2 と同一物を再利用 (パイプライン側の
#   --target_interval_list / --gcnv_preprocessed_intervals と整合させるため)。
# 生成物: pon_v3_altrescue/{exomedepth,clincnv/coverage,xhmm,cnvkit,gcnv/{counts,intervals,ploidy,model}}
# =============================================================================
set -uo pipefail

BASE=/data/extradrive1/reference/twist/altrescue
FASTA=/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
PRIORS=/home/user/NGS/scripts/contig_ploidy_priors.tsv
GATK="docker run --rm -v /home/user:/home/user -v /data:/data broadinstitute/gatk:4.5.0.0 gatk"
CNVKIT=/home/user/miniconda3/envs/CNVkit_env/bin/cnvkit.py
LOG=$BASE/logs
mkdir -p "$LOG"
export PATH=/home/user/miniconda3/envs/wes/bin:$PATH

# build_kit() の定義を build_pon_ssv6.sh から取り込む (単一定義を維持)
eval "$(sed -n '/^build_kit() {/,/^}/p' /data/extradrive1/reference/ssv6/build_pon_ssv6.sh)"
declare -f build_kit >/dev/null || { echo "[FATAL] build_kit を取り込めません"; exit 1; }

PON3=/data/extradrive1/reference/twist/pon_v3_altrescue
PON2=/data/extradrive1/reference/twist/pon_v2
TWIST_BED=/data/extradrive3/reference/twist/Twist_Comprehensive_Exome_Covered_Targets_hg38.bed

mkdir -p "$PON3/gcnv/intervals"
[ -s "$PON3/gcnv/intervals/targets.interval_list" ]      || cp "$PON2/gcnv/intervals/twist_targets.interval_list"      "$PON3/gcnv/intervals/targets.interval_list"
[ -s "$PON3/gcnv/intervals/preprocessed.interval_list" ] || cp "$PON2/gcnv/intervals/twist_preprocessed.interval_list" "$PON3/gcnv/intervals/preprocessed.interval_list"
[ -s "$PON3/gcnv/intervals/annotated.tsv" ]              || cp "$PON2/gcnv/intervals/twist_annotated.tsv"              "$PON3/gcnv/intervals/annotated.tsv"

SAMPLES=()
for b in "$BASE"/bam/*.bam; do n=$(basename "$b" .bam); SAMPLES+=("$n|$b"); done
echo "PoN v3 検体数: ${#SAMPLES[@]}"
[ ${#SAMPLES[@]} -eq 25 ] || { echo "[FATAL] 再整列 BAM が 25 本ありません (${#SAMPLES[@]})"; exit 1; }

build_kit twist_v3 "$TWIST_BED" "$PON3" "${SAMPLES[@]}" || exit 1
echo "=== PoN v3 (alt-rescue) 構築完了 $(date '+%F %T') ==="
