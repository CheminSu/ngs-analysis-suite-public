#!/usr/bin/env python3
"""build_cnvkit_ref_from_depth_matrix.py — XHMM 型 PoN 深度行列から CNVkit 参照 (.cnn) を構築。

背景:
  PoN が BAM でなくカウントしか無い場合 (難病 S001-100 等) に手作業で作られた
  pon_reference.cnn が「log2=0.0 固定 / spread が深度スケール」という不正な形で、
  CNVkit fix が spread>1.0 を不良ビンとして 99.7% を破棄 → 294,637 ビン中 784 の
  ジャンクビンだけで segmentation され、腕全体の偽 CN1/CN3 が出ていた。

正しい構築:
  - 各検体を常染色体中央値でライブラリ正規化し log2 比へ
  - ビンごとに log2 の中央値 (=参照 log2) と 1.4826*MAD (=spread, log2 スケール)
  - chrX/chrY は男性検体のみ (chrX 深度比 < 閾値) で算出し、混合性別による
    男性 chrX 偽欠失を回避
  - --coverage-cnn の全ビンに合わせ、行列に無いビンは log2=-20 (fix が低カバレッジ
    として除外する) で埋める — fix は参照に全ビンの存在を要求するため

使い方:
  build_cnvkit_ref_from_depth_matrix.py \
      --matrix pon_depth_matrix.txt \
      --coverage-cnn <sample>.targetcoverage.cnn \
      --out pon_reference.cnn

行列形式: 1列目 Target = "chr:start-end" (start は 1-based)、以降は検体列 (平均深度)。

!! 注意 (2026-09-05, BML PoN v2 で発覚):
  行列がリード「カウント」(bedtools multicov / CollectReadCounts) の場合、CNVkit 検体側の
  平均深度 (cnvkit coverage) と単位が合わず、ビン長と log2 が相関 -0.65 (≤50bp 偽DUP +0.4,
  >1kb 偽DEL -3) になる。カウント行列からは参照を作らず、各 BAM を cnvkit coverage -q20 →
  cnvkit reference で構築すること (PoN 構築手順のステップ4)。本スクリプトは
  平均深度行列専用。
"""
import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description='XHMM PoN 深度行列 → CNVkit 参照 .cnn')
    ap.add_argument('--matrix', required=True, help='pon_depth_matrix.txt (Target + 検体列)')
    ap.add_argument('--out', required=True, help='出力 .cnn')
    ap.add_argument('--coverage-cnn', default='',
                    help='CNVkit targetcoverage.cnn — この全ビンに合わせて欠落分を埋める')
    ap.add_argument('--male-x-threshold', type=float, default=0.75,
                    help='chrX/常染色体 深度比がこれ未満なら male と推定')
    a = ap.parse_args()

    df = pd.read_csv(a.matrix, sep='\t', index_col=0)
    print('[build_cnvkit_ref] WARNING: 行列がリードカウント (multicov/CollectReadCounts) なら本参照は'
          ' ビン長バイアスを持つ。cnvkit coverage → reference で構築し直すこと (2026-09-05 docstring 参照)')
    loc = df.index.str.extract(r'(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)')
    chrom = loc['chrom'].values
    start = loc['start'].astype(int).values - 1   # 1-based → 0-based (CNVkit は BED 系)
    end = loc['end'].astype(int).values
    X = df.values.astype(float)                   # bins x samples

    auto = ~np.isin(chrom, ['chrX', 'chrY'])
    lib_med = np.array([np.median(c[auto][c[auto] > 0]) for c in X.T])
    if (lib_med <= 0).any():
        raise SystemExit('ERROR: 常染色体深度が 0 の検体がある — 行列を確認')
    L = np.log2((X + 0.01) / lib_med[None, :])

    xmask = chrom == 'chrX'
    xratio = np.array([np.median(X[xmask, i]) / m for i, m in enumerate(lib_med)])
    male = xratio < a.male_x_threshold
    print(f'[build_cnvkit_ref] 検体 {X.shape[1]} (male推定 {male.sum()}) / ビン {len(chrom)}')
    if male.sum() == 0:
        print('[build_cnvkit_ref] WARNING: male 検体なし — chrX/chrY も全検体で算出')

    ref_log2 = np.empty(len(chrom))
    spread = np.empty(len(chrom))
    depth = np.empty(len(chrom))
    sexmask = np.isin(chrom, ['chrX', 'chrY'])
    for sel, cols in [(~sexmask, np.ones(len(male), bool)),
                      (sexmask, male if male.any() else np.ones(len(male), bool))]:
        sub = L[np.ix_(sel, cols)]
        ref_log2[sel] = np.median(sub, axis=1)
        spread[sel] = 1.4826 * np.median(np.abs(sub - np.median(sub, axis=1, keepdims=True)), axis=1)
        depth[sel] = np.median(X[np.ix_(sel, cols)], axis=1)

    out = pd.DataFrame({'chromosome': chrom, 'start': start, 'end': end, 'gene': '-',
                        'depth': depth.round(4), 'log2': ref_log2.round(6),
                        'spread': spread.round(6),
                        'weight': (1 / (1 + spread)).round(6)})

    if a.coverage_cnn:
        cov = pd.read_csv(a.coverage_cnn, sep='\t')
        key = ['chromosome', 'start', 'end']
        merged = cov[key].merge(out, on=key, how='left')
        miss = merged['log2'].isna()
        merged.loc[miss, ['gene', 'depth', 'log2', 'spread', 'weight']] = ['-', 0.0, -20.0, 0.0, 0.0001]
        out = merged
        print(f'[build_cnvkit_ref] coverage 全 {len(out)} ビンに整合 (行列に無い {int(miss.sum())} ビンは log2=-20 で埋め)')

    bad = (out['spread'] > 1).sum()
    print(f'[build_cnvkit_ref] spread>1 (fixで除外される不良ビン): {bad} ({100*bad/len(out):.2f}%)')
    if bad / len(out) > 0.5:
        raise SystemExit('ERROR: 不良ビンが過半 — spread のスケールが不正の疑い (旧バグと同型)')
    out.to_csv(a.out, sep='\t', index=False)
    print(f'[build_cnvkit_ref] wrote {a.out} ({len(out)} bins)')


if __name__ == '__main__':
    main()
