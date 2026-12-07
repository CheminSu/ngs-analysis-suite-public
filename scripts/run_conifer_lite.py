#!/usr/bin/env python3
"""run_conifer_lite.py — CoNIFER (SVD-ZRPKM) アルゴリズムの現代的再実装。

CoNIFER (Krumm et al. Genome Res 2012) はPython2時代のコードで保守停止のため、
中核アルゴリズムを numpy で再実装した:
  1. ターゲット×検体の深度行列 → RPKM 正規化
  2. ZRPKM: ターゲットごとに (RPKM - median) / sd で標準化
  3. SVD で上位 k 成分 (バッチ/系統効果) を除去
  4. 検体列で |ZRPKM| ≥ threshold が連続するターゲットを CNV セグメント化

入力は XHMM ステップと同じ資産を流用する:
  --case-depth : run_xhmm_case.sh が作る <SAMPLE>_xhmm_depth.txt (Target\\tSAMPLE)
  --pon-matrix : PoN 深度行列 (Target\\tS001..SNNN)

使い方:
  python3 run_conifer_lite.py --case-depth S_xhmm_depth.txt \
      --pon-matrix pon_depth_matrix.txt --sample S --out-prefix out/S
出力: <out-prefix>_conifer_calls.tsv (chrom start end type n_targets mean_zrpkm)
"""
import argparse
import os
import re

import numpy as np


def load_matrix(case_depth, pon_matrix, sample):
    """Target×検体 の生深度行列 (case列は最後) と target リストを返す。"""
    case = {}
    with open(case_depth) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 2:
                case[p[0]] = float(p[1])
    targets, names, rows = [], [], []
    with open(pon_matrix) as fh:
        names = fh.readline().rstrip('\n').split('\t')[1:]
        for line in fh:
            p = line.rstrip('\n').split('\t')
            t = p[0]
            if t not in case:
                continue
            targets.append(t)
            rows.append([float(x) for x in p[1:]] + [case[t]])
    M = np.array(rows, dtype=np.float64)  # (targets, samples+1)
    return targets, names + [sample], M


def main():
    ap = argparse.ArgumentParser(description='CoNIFER-lite (SVD-ZRPKM reimplementation)')
    ap.add_argument('--case-depth', required=True)
    ap.add_argument('--pon-matrix', required=True)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--svd', type=int, default=5, help='除去するSVD成分数 (CoNIFER既定域: 3-10)')
    ap.add_argument('--threshold', type=float, default=1.5, help='ZRPKM 閾値 (CoNIFER既定 1.5)')
    ap.add_argument('--min-targets', type=int, default=2, help='最小連続ターゲット数')
    args = ap.parse_args()

    targets, samples, M = load_matrix(args.case_depth, args.pon_matrix, args.sample)
    n_t, n_s = M.shape
    print(f'[conifer-lite] matrix: {n_t} targets x {n_s} samples (case={args.sample})')
    if n_t < 1000:
        raise SystemExit('ERROR: 共通ターゲットが少なすぎる (bait不一致?)')

    # 座標パース + RPKM
    coords = []
    for t in targets:
        m = re.match(r'(\S+):(\d+)-(\d+)', t)
        coords.append((m.group(1), int(m.group(2)), int(m.group(3))) if m else ('?', 0, 0))
    lengths_kb = np.array([(e - s + 1) / 1000.0 for _, s, e in coords])
    lengths_kb[lengths_kb <= 0] = 1e-3
    totals_m = M.sum(axis=0) / 1e6
    totals_m[totals_m <= 0] = 1e-6
    rpkm = M / lengths_kb[:, None] / totals_m[None, :]

    # 低カバレッジターゲット除去 (PoN中央値RPKM < 1)
    med = np.median(rpkm[:, :-1], axis=1)
    keep = med >= 1.0
    # パネル互換性ガード: case深度=0 かつ PoN中央値>20 のターゲットを除外
    # (MAPQ挙動の系統差等でcase側だけゼロになる領域 — 偽DEL源)
    pon_med_raw = np.median(M[:, :-1], axis=1)
    dropout = (M[:, -1] == 0) & (pon_med_raw > 20)
    keep &= ~dropout
    if dropout.sum():
        print(f'[conifer-lite] bait差ドロップアウト除外: {int(dropout.sum())} targets')
    rpkm, coords = rpkm[keep], [c for c, k in zip(coords, keep) if k]
    print(f'[conifer-lite] after filters: {rpkm.shape[0]} targets')

    # ZRPKM
    med = np.median(rpkm, axis=1)
    sd = rpkm.std(axis=1)
    sd[sd <= 0] = 1e-6
    z = (rpkm - med[:, None]) / sd[:, None]

    # SVD denoise: 上位k成分を除去
    U, S, Vt = np.linalg.svd(z, full_matrices=False)
    S[:args.svd] = 0.0
    z_dn = U @ np.diag(S) @ Vt
    case_z = z_dn[:, -1]

    # セグメント化 (同一染色体・連続ターゲット・同符号)
    calls = []
    i = 0
    while i < len(case_z):
        v = case_z[i]
        if abs(v) < args.threshold or coords[i][0] == '?':
            i += 1
            continue
        sign = 1 if v > 0 else -1
        j = i
        while (j + 1 < len(case_z) and coords[j + 1][0] == coords[i][0] and
               (case_z[j + 1] * sign) >= args.threshold):
            j += 1
        if j - i + 1 >= args.min_targets:
            seg = case_z[i:j + 1]
            calls.append((coords[i][0], coords[i][1], coords[j][2],
                          'DUP' if sign > 0 else 'DEL', j - i + 1, float(np.mean(seg))))
        i = j + 1

    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)
    out = f'{args.out_prefix}_conifer_calls.tsv'
    with open(out, 'w') as fh:
        fh.write('chrom\tstart\tend\ttype\tn_targets\tmean_zrpkm\n')
        for c in sorted(calls, key=lambda x: (x[0], x[1])):
            fh.write(f'{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t{c[4]}\t{c[5]:.3f}\n')
    print(f'[conifer-lite] {len(calls)} CNV calls → {out}')


if __name__ == '__main__':
    main()
