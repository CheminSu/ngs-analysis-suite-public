#!/bin/bash
#===============================================================================
# run_xhmm_case.sh — XHMM 単検体CNVコール (PoN深度行列 + PCA正規化 + HMM)
#
# Nextflow modules/local/xhmm.nf のロジックをスタンドアロン化。
# PoN行列 (Target\tS001..SNNN, 行=ターゲット) に検体深度を合流し、
# フィルタ→PCA正規化→zスコア→discover→genotype(VCF)。
#
# 使い方:
#   run_xhmm_case.sh <BAM> <OUT_DIR> <SAMPLE> <REF_FASTA> <INTERVAL_LIST> <PON_MATRIX>
#===============================================================================
set -o pipefail
BAM="$1"; OUT="$2"; SAMPLE="$3"; REF="$4"; INTERVALS="$5"; PON="$6"
XHMM_BIN="${XHMM_BIN:-/home/user/miniconda3/envs/xhmm_env/bin/xhmm}"
[[ -f "$BAM" && -f "$INTERVALS" && -f "$PON" ]] || { echo "ERROR: 入力不足 (BAM/INTERVALS/PON)"; exit 1; }
mkdir -p "$OUT"
cd "$OUT" || exit 1

source ~/miniconda3/etc/profile.d/conda.sh
conda activate gatk_cnv

# XHMM標準パラメータ (Fromer 2012 既定)
cat > xhmm_params.txt <<'EOF'
1e-8	6	70	-3	1.00	0	1.00	3	1.00
EOF

# 0. XHMM用 interval list を PoN行列のターゲット定義から生成する。
# 引数の INTERVALS (例: gCNV model_space) はパディング等で PoN と座標が
# ずれることがあり、ずれると検体深度が全ゼロ→検体除外になる。
# PoN 自身から作れば定義上必ず一致する。@ヘッダは引数 INTERVALS から流用。
PON_IL="pon_targets.interval_list"
if [[ ! -f "$PON_IL" ]]; then
    grep "^@" "$INTERVALS" > "$PON_IL"
    head -1 "$PON_IL" >/dev/null || { echo "ERROR: interval_listヘッダ取得失敗"; exit 1; }
    awk -F'\t' 'NR>1 {split($1, a, ":"); split(a[2], b, "-");
                 print a[1] "\t" b[1] "\t" b[2] "\t+\t."}' "$PON" >> "$PON_IL"
fi

# 1. 検体の read counts (XHMM深度形式; PoN空間) — PoN 行列と同じ計数法で数えること (2026-09-05)
#    XHMM_COUNT_METHOD=collectreadcounts (既定; Twist/SSV6/S001-100 行列) | multicov_q20 (BML PoN v2 行列)
#    不一致だと ≤50bp ターゲットが検体側だけ 0 になり (BML v2: 36,223 件) 偽ドロップアウト/偽DEL になる
XHMM_COUNT_METHOD="${XHMM_COUNT_METHOD:-collectreadcounts}"
if [[ ! -f "${SAMPLE}_xhmm_depth.txt" ]]; then
    if [[ "$XHMM_COUNT_METHOD" == multicov_q20 ]]; then
        BEDTOOLS="${BEDTOOLS:-/home/user/miniconda3/bin/bedtools}"
        awk -F'\t' 'NR>1 {split($1,a,":"); split(a[2],b,"-"); print a[1]"\t"(b[1]-1)"\t"b[2]}' "$PON" > _count_targets.bed
        "$BEDTOOLS" multicov -q 20 -bams "$BAM" -bed _count_targets.bed > "${SAMPLE}_readcounts.tsv" 2> collect.log \
            || { echo "ERROR: bedtools multicov失敗"; exit 1; }
        echo -e "Target\t${SAMPLE}" > "${SAMPLE}_xhmm_depth.txt"
        awk -F'\t' '{print $1":"($2+1)"-"$3"\t"$4}' "${SAMPLE}_readcounts.tsv" >> "${SAMPLE}_xhmm_depth.txt"
    else
        gatk CollectReadCounts -I "$BAM" -R "$REF" -L "$PON_IL" \
            --interval-merging-rule OVERLAPPING_ONLY --format TSV \
            -O "${SAMPLE}_readcounts.tsv" > collect.log 2>&1 || { echo "ERROR: CollectReadCounts失敗"; exit 1; }
        echo -e "Target\t${SAMPLE}" > "${SAMPLE}_xhmm_depth.txt"
        awk -F'\t' '/^[^@#]/ && NF>=4 && $1 !~ /^CONTIG/ {print $1":"$2"-"$3"\t"$4}' \
            "${SAMPLE}_readcounts.tsv" >> "${SAMPLE}_xhmm_depth.txt"
    fi
fi
echo "count_method=$XHMM_COUNT_METHOD"
# 深度が全ゼロ (=PoNとの座標不一致) を即検出
_nz=$(awk -F'\t' 'NR>1 && $2+0>0 {n++} END{print n+0}' "${SAMPLE}_xhmm_depth.txt")
[[ "$_nz" -gt 1000 ]] || { echo "ERROR: 検体深度が実質ゼロ ($_nz targets>0) — PoN座標系を確認"; exit 1; }

# 2. PoN行列に合流して 検体×ターゲット へ転置
python3 - "${SAMPLE}_xhmm_depth.txt" "$PON" combined_depth.txt "$SAMPLE" <<'PYEOF'
import sys
sample_file, pon_file, out_file, sample_name = sys.argv[1:5]
depth = {}
with open(sample_file) as f:
    next(f)
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) >= 2:
            depth[p[0]] = p[1]
targets, sample_names, data = [], [], {}
with open(pon_file) as fin:
    header = fin.readline().rstrip('\n').split('\t')
    sample_names = header[1:]
    for s in sample_names:
        data[s] = []
    data[sample_name] = []
    for line in fin:
        p = line.rstrip('\n').split('\t')
        targets.append(p[0])
        for i, s in enumerate(sample_names):
            data[s].append(p[i + 1] if i + 1 < len(p) else '0')
        data[sample_name].append(depth.get(p[0], '0'))
allsamp = sample_names + [sample_name]
# パネル互換性ガード: case深度0 かつ PoN中央値>20 のターゲットを除外
# (MAPQ挙動の系統差等でcase側だけゼロになる領域 — 偽DEL源)
import statistics
keep_idx = []
n_drop = 0
for i, t in enumerate(targets):
    case_v = float(data[sample_name][i] or 0)
    pon_med = statistics.median(float(data[s][i] or 0) for s in sample_names)
    if case_v == 0 and pon_med > 20:
        n_drop += 1
    else:
        keep_idx.append(i)
if n_drop:
    print(f'bait差ドロップアウト除外: {n_drop} targets')
targets = [targets[i] for i in keep_idx]
for s in allsamp:
    data[s] = [data[s][i] for i in keep_idx]
with open(out_file, 'w') as fout:
    fout.write('\t'.join(['Sample'] + targets) + '\n')
    for s in allsamp:
        fout.write('\t'.join([s] + data[s]) + '\n')
print(f'combined: {len(allsamp)} samples x {len(targets)} targets')
PYEOF

# 3-6. フィルタ → PCA → 正規化 → zスコア → discover → genotype
"$XHMM_BIN" --matrix -r combined_depth.txt --centerData --centerType target \
    -o filtered_centered.txt \
    --outputExcludedTargets filtered_excluded.txt \
    --outputExcludedSamples filtered_excluded_samples.txt \
    --maxSdTargetRD 30 --minTargetSize 10 --maxTargetSize 10000 \
    --minMeanTargetRD 10 --maxMeanTargetRD 500 \
    --minMeanSampleRD 10 --maxMeanSampleRD 1000 \
    --maxSdSampleRD 800 || exit 1
# 注意: 既定の maxMeanSampleRD 200 / maxSdSampleRD 150 は深いWES
# (高深度検体) で
# 解析対象の検体自身を除外してしまう → 10-1000 に緩和。
# 検体が除外されたら致命的として扱う
if grep -q "^${SAMPLE}$" filtered_excluded_samples.txt 2>/dev/null; then
    echo "ERROR: 検体 $SAMPLE がXHMM検体フィルタで除外された (深度/品質確認要)"
    exit 1
fi
"$XHMM_BIN" --PCA -r filtered_centered.txt --PCAfiles pca_output || exit 1
"$XHMM_BIN" --normalize -r filtered_centered.txt --PCAfiles pca_output \
    --normalizeOutput normalized.txt \
    --PCnormalizeMethod PVE_mean --PVE_mean_factor 0.7 || exit 1
head -1 filtered_centered.txt | tr '\t' '\n' | tail -n+2 > _filtered_targets.txt
python3 - combined_depth.txt _filtered_targets.txt combined_depth_filtered.txt <<'PYF'
import sys
depth_file, targets_file, out_file = sys.argv[1:4]
keep = set(l.strip() for l in open(targets_file) if l.strip())
with open(depth_file) as fin, open(out_file, 'w') as fout:
    header = fin.readline().rstrip('\n').split('\t')
    idx = [0] + [i for i, h in enumerate(header) if h in keep]
    fout.write('\t'.join(header[i] for i in idx) + '\n')
    for line in fin:
        c = line.rstrip('\n').split('\t')
        fout.write('\t'.join(c[i] for i in idx if i < len(c)) + '\n')
PYF
"$XHMM_BIN" --matrix -r normalized.txt --centerData --centerType sample \
    --zScoreData -o zscored.txt || exit 1
"$XHMM_BIN" --discover -p xhmm_params.txt -r zscored.txt -R combined_depth_filtered.txt \
    -c "${SAMPLE}_xhmm_cnv_all.tsv" -a "${SAMPLE}_xhmm_aux.tsv" -s "${SAMPLE}_xhmm" || exit 1

# 検体のみの行を抽出
head -1 "${SAMPLE}_xhmm_cnv_all.tsv" > "${SAMPLE}_xhmm_cnv.tsv"
awk -F'\t' -v s="$SAMPLE" '$1 == s' "${SAMPLE}_xhmm_cnv_all.tsv" >> "${SAMPLE}_xhmm_cnv.tsv"
n=$(( $(wc -l < "${SAMPLE}_xhmm_cnv.tsv") - 1 ))
echo "XHMM: $SAMPLE のCNV ${n}件 → $OUT/${SAMPLE}_xhmm_cnv.tsv"
