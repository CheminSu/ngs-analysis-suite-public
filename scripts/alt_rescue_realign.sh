#!/bin/bash
# =============================================================================
# alt_rescue_realign.sh — 非alt-aware整列 BAM の ALT 該当リードだけを bwa-mem2 (alt-aware) で
#                         当て直し、MAPQ を回復した BAM を作る (既存 BAM 向けの部分再整列)
#
# 背景 (2026-08-21, FAM01 で実測):
#   Parabricks fq2bam は hg38 の .alt を無視するため、ALT コンティグと重複する領域で
#   リードの 97〜100% が MAPQ 0 になる。Twist では 5,314 ターゲット (2.5%) / 857 遺伝子 /
#   OMIM 疾患遺伝子 152 (SYNGAP1, SMARCB1, CHRNA7, CYP21A2, GBA1, HNF1B, HRAS ...) が
#   「リードはあるのに MAPQ≥20 深度 0」= CNV の偽ホモ欠失・SNV の盲点になっていた。
#   bwa-postalt.js では回復しない。ALT 該当リード (全体の ~2%) のみ bwa-mem2 alt-aware で
#   再整列すると 4 分で 91% のターゲット (OMIM 152 中 151 遺伝子) が回復する。
#
# 重要: 患者と PoN を同じ方式で揃えること。患者だけ直すと ALT 領域が一斉に偽 DUP になる。
#
# 使い方:
#   alt_rescue_realign.sh -i in.bam -o out.bam [-r ref.fasta] [-t threads] [-w workdir] [-k]
#     -r  bwa-mem2 index 済み参照 (既定: resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta)
#         同ディレクトリに <ref>.alt が必要 (無ければ <ref>.64.alt への symlink を自動作成)
#     -k  作業ファイルを残す
# 出力: out.bam(.bai) と out.bam.alt_rescue.txt (処理統計)
# =============================================================================
set -euo pipefail

REF=/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
THREADS=16; KEEP=0; WORK=""; IN=""; OUT=""
while getopts "i:o:r:t:w:k" opt; do
  case $opt in
    i) IN=$OPTARG;; o) OUT=$OPTARG;; r) REF=$OPTARG;; t) THREADS=$OPTARG;; w) WORK=$OPTARG;; k) KEEP=1;;
    *) echo "usage: $0 -i in.bam -o out.bam [-r ref.fasta] [-t threads] [-w workdir] [-k]" >&2; exit 2;;
  esac
done
[ -s "$IN" ] && [ -n "$OUT" ] || { echo "[ERROR] -i in.bam と -o out.bam は必須" >&2; exit 2; }

# ── 相対パス対策 (2026-08-24): 本スクリプトは後で $WORK へ cd するため、
#    相対パスの -i/-o/-w/-r は壊れる (Nextflow プロセスからの呼び出しで顕在化)。全て絶対化する。
ORIG_PWD=$(pwd)
IN=$(readlink -f "$IN")
case "$OUT"  in /*) ;; *) OUT="$ORIG_PWD/$OUT";; esac
case "$REF"  in /*) ;; *) REF="$ORIG_PWD/$REF";; esac
if [ -n "$WORK" ]; then case "$WORK" in /*) ;; *) WORK="$ORIG_PWD/$WORK";; esac; fi
mkdir -p "$(dirname "$OUT")"

export PATH=/home/user/miniconda3/envs/wes/bin:$PATH
for tool in samtools bwa-mem2; do command -v $tool >/dev/null || { echo "[ERROR] $tool が見つかりません" >&2; exit 1; }; done

# ── 参照の alt-aware 前提 ──
if [ ! -e "${REF}.alt" ]; then
  if [ -e "${REF}.64.alt" ]; then
    ln -s "$(basename "${REF}.64.alt")" "${REF}.alt" 2>/dev/null \
      || { echo "[ERROR] ${REF}.alt を作れません (書込不可)。手動で ln -s ${REF}.64.alt ${REF}.alt を実行してください" >&2; exit 1; }
    echo "[info] ${REF}.alt → $(basename "${REF}.64.alt") の symlink を作成"
  else
    echo "[ERROR] ${REF}.alt も ${REF}.64.alt も無く alt-aware 化できません" >&2; exit 1
  fi
fi
for ext in 0123 bwt.2bit.64 amb ann pac; do [ -e "${REF}.${ext}" ] || { echo "[ERROR] bwa-mem2 index が不完全: ${REF}.${ext}" >&2; exit 1; }; done

# ── 早期スキップ (2026-08-24): 入力が既に alt-aware 整列 (例: .fasta.alt 設置後の
#    Parabricks 4.6.0-2 出力) なら再整列は不要。ALT 被覆領域の MAPQ0 率で判定する。
ALT_TMP=$(mktemp); awk -F'\t' '!/^@/ && $3!="*" {cig=$6; len=0; while(match(cig,/[0-9]+[MDN=X]/)){len+=substr(cig,RSTART,RLENGTH-1); cig=substr(cig,RSTART+RLENGTH)} print $3"\t"$4-1"\t"$4-1+len}' "${REF}.alt" | sort -k1,1 -k2,2n | awk 'BEGIN{OFS="\t"} NR==1{c=$1;s=$2;e=$3;next} $1==c && $2<=e {if($3>e)e=$3; next} {print c,s,e; c=$1;s=$2;e=$3} END{if(c!="")print c,s,e}' > "$ALT_TMP"
PRE_STAT=$(samtools view -L "$ALT_TMP" "$IN" 2>/dev/null | awk '{n++; if($5==0)z++} END{printf "%d %d %.1f", z+0, n+0, (n?100*z/n:0)}')
PRE_Q0=$(echo "$PRE_STAT" | awk '{print $3}')
if awk -v q="$PRE_Q0" 'BEGIN{exit !(q < 30)}'; then
  echo "[info] 入力は既に alt-aware 整列と判定 (ALT領域 MAPQ0率 ${PRE_Q0}% < 30%) — 再整列をスキップしてそのまま出力"
  cp "$IN" "$OUT"; samtools index -@ "$THREADS" "$OUT"
  { echo "alt_rescue_realign.sh  $(date '+%F %T')  SKIPPED(already alt-aware)"
    echo "input=$IN"; echo "output=$OUT"
    echo "MAPQ0_in_ALT_regions_before=$(echo "$PRE_STAT" | awk '{print $1"/"$2" ("$3"%)"}')"
    echo "note=入力整列が alt-aware のため無変更コピー"
  } > "${OUT}.alt_rescue.txt"
  rm -f "$ALT_TMP"; cat "${OUT}.alt_rescue.txt"; exit 0
fi
rm -f "$ALT_TMP"
echo "[info] ALT領域 MAPQ0率 ${PRE_Q0}% → 部分再整列を実行"

SAMPLE=$(samtools view -H "$IN" | awk '$1=="@RG"{for(i=2;i<=NF;i++) if($i~/^SM:/){sub("SM:","",$i); print $i; exit}}')
RG_LINE=$(samtools view -H "$IN" | awk '$1=="@RG"{print; exit}' | sed 's/\t/\\t/g')
[ -n "$SAMPLE" ] || SAMPLE=$(basename "$IN" .bam)
[ -n "$RG_LINE" ] || RG_LINE="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:lib1\tPU:${SAMPLE}"

[ -n "$WORK" ] || WORK=$(mktemp -d "${TMPDIR:-/tmp}/alt_rescue_${SAMPLE}_XXXX")
mkdir -p "$WORK"; cd "$WORK"
T0=$(date +%s); echo "[$(date +%T)] $SAMPLE: 開始 (work=$WORK, threads=$THREADS)"

# ── 1. ALT 被覆プライマリ領域 (.alt の CIGAR から) ──
awk -F'\t' '!/^@/ && $3!="*" {cig=$6; len=0; while(match(cig,/[0-9]+[MDN=X]/)){len+=substr(cig,RSTART,RLENGTH-1); cig=substr(cig,RSTART+RLENGTH)} print $3"\t"$4-1"\t"$4-1+len}' "${REF}.alt" \
  | sort -k1,1 -k2,2n | awk 'BEGIN{OFS="\t"} NR==1{c=$1;s=$2;e=$3;next} $1==c && $2<=e {if($3>e)e=$3; next} {print c,s,e; c=$1;s=$2;e=$3} END{print c,s,e}' > alt_merged.bed

# ── 2. 対象リード名: ALT 被覆領域 ∪ ALT コンティグ上 ∪ 未マップ ──
samtools view -H "$IN" | awk '$1=="@SQ"{sub("SN:","",$2); if($2~/_alt$/) print $2}' > alt_contigs.txt
{ samtools view -@ 4 -L alt_merged.bed "$IN"
  [ -s alt_contigs.txt ] && samtools view -@ 4 "$IN" $(tr '\n' ' ' < alt_contigs.txt)
  samtools view -@ 4 -f 4 "$IN"
} | cut -f1 | sort -u -S 2G > names.txt
N_NAMES=$(wc -l < names.txt)
N_TOTAL=$(samtools view -c -F 0x900 "$IN")
echo "[$(date +%T)] 対象リード名 $N_NAMES (全 primary レコード $N_TOTAL)"

# ── 3. 抽出 (該当ペア全レコード) と残り ──
samtools view -@ "$THREADS" -b -N names.txt -U rest.bam -o sel.bam "$IN"
samtools sort -@ "$THREADS" -n -o sel.qname.bam sel.bam && rm -f sel.bam
samtools fastq -@ 4 -F 0x900 -1 r1.fq.gz -2 r2.fq.gz -0 /dev/null -s single.fq.gz -n sel.qname.bam
N_PAIRS=$(( $(zcat r1.fq.gz | wc -l) / 4 ))
echo "[$(date +%T)] 抽出ペア $N_PAIRS"

# ── 4. bwa-mem2 alt-aware 再整列 → fixmate → sort → markdup ──
bwa-mem2 mem -t "$THREADS" -R "$RG_LINE" "$REF" r1.fq.gz r2.fq.gz 2> mem2.log \
  | samtools fixmate -@ 4 -m - - | samtools sort -@ "$THREADS" -o realn.sorted.bam -
grep -q "ALT contigs" mem2.log || echo "[WARN] bwa-mem2 ログに ALT contigs 読込の記録がありません (alt-aware になっていない可能性)" >&2
samtools markdup -@ 4 realn.sorted.bam realn.md.bam && rm -f realn.sorted.bam
if [ -s single.fq.gz ] && [ "$(zcat single.fq.gz | head -c1 | wc -c)" -gt 0 ]; then
  bwa-mem2 mem -t "$THREADS" -R "$RG_LINE" "$REF" single.fq.gz 2>> mem2.log | samtools sort -@ 4 -o realn.single.bam -
  EXTRA=realn.single.bam
else
  EXTRA=""
fi

# ── 5. マージ (rest + 再整列) ──
samtools merge -@ "$THREADS" -f -o merged.bam rest.bam realn.md.bam $EXTRA
samtools index -@ 4 merged.bam
N_OUT=$(samtools view -c -F 0x900 merged.bam)
mv merged.bam "$OUT"; mv merged.bam.bai "${OUT}.bai"

# ── 6. 効果測定: ALT 被覆領域の MAPQ0 率 (前後) ──
Q_BEFORE=$(samtools view -L alt_merged.bed "$IN" | awk '{n++; if($5==0)z++} END{printf "%d/%d (%.1f%%)", z, n, (n?100*z/n:0)}')
Q_AFTER=$(samtools view -L alt_merged.bed "$OUT" | awk '{n++; if($5==0)z++} END{printf "%d/%d (%.1f%%)", z, n, (n?100*z/n:0)}')
T1=$(date +%s)
{
  echo "alt_rescue_realign.sh  $(date '+%F %T')"
  echo "sample=$SAMPLE"; echo "input=$IN"; echo "output=$OUT"; echo "reference=$REF"
  echo "alt_regions=$(wc -l < alt_merged.bed)"
  echo "target_read_names=$N_NAMES"; echo "realigned_pairs=$N_PAIRS"
  echo "primary_records_in=$N_TOTAL"; echo "primary_records_out=$N_OUT"
  echo "MAPQ0_in_ALT_regions_before=$Q_BEFORE"; echo "MAPQ0_in_ALT_regions_after=$Q_AFTER"
  echo "elapsed_sec=$((T1-T0))"
} > "${OUT}.alt_rescue.txt"
cat "${OUT}.alt_rescue.txt"
[ "$KEEP" -eq 1 ] || rm -rf "$WORK"
echo "[$(date +%T)] 完了"
