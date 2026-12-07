#!/usr/bin/env python3
"""cnv_target_qc.py — per-target カバレッジ / MAPQ0割合 / CV の QCトラック生成。

WES CNV 解析の「低マッパビリティ対策ガイド ①」の実装。ターゲット（=CNVビン）ごとに
「どれだけ安定して・ユニークに読めているか」を数値化し、CNVコールの真偽判定トラックにする。

指標:
  mean_norm_depth : サンプル内で深さ中央値正規化した平均（低い=検出力不足）
  mapq0_frac      : (depth_all - depth_mapq1)/depth_all（高い=多重マップ=segdup由来ノイズ）
  cv              : SD/mean（コホート≥3サンプルのときのみ。サンプル間のブレ=不安定領域）

入力は mosdepth を2回回した regions.bed.gz:
  mosdepth --by targets.bed        SAMPLE.all   SAMPLE.bam    # 全リード
  mosdepth --by targets.bed -Q 1   SAMPLE.mapq1 SAMPLE.bam    # MAPQ0除外

使い方:
  # 単一サンプル（MAPQ0割合 + カバレッジ。CVはNA）
  cnv_target_qc.py --all S.all.regions.bed.gz --mapq1 S.mapq1.regions.bed.gz -o target_qc.tsv
  # コホート（--all/--mapq1 を複数、CVも算出）
  cnv_target_qc.py --all a.all.bed.gz b.all.bed.gz --mapq1 a.mapq1.bed.gz b.mapq1.bed.gz -o cohort_qc.tsv

閾値は出発点。自コホートの分布(ヒストグラム/分位点)を見て調整すること。
unreliable=True は「注釈・フラグ」であり、いきなり全除外はしない(真CNVを落とすため)。
"""
import argparse
import gzip
import sys


def _open(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def load_regions(path):
    """mosdepth regions.bed.gz を {(_chrom,start,end): depth} で返す。
    列: chrom start end [name] depth（最終列を深さとみなす）。"""
    d = {}
    with _open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 4:
                continue
            key = (c[0], c[1], c[2])
            try:
                d[key] = float(c[-1])
            except ValueError:
                continue
    return d


def median(vals):
    v = sorted(x for x in vals if x is not None)
    n = len(v)
    if n == 0:
        return None
    m = n // 2
    return v[m] if n % 2 else (v[m - 1] + v[m]) / 2.0


def mean_sd(vals):
    v = [x for x in vals if x is not None]
    if not v:
        return None, None
    mu = sum(v) / len(v)
    if len(v) < 2:
        return mu, 0.0
    var = sum((x - mu) ** 2 for x in v) / (len(v) - 1)
    return mu, var ** 0.5


def main():
    ap = argparse.ArgumentParser(description='per-target coverage / MAPQ0 / CV QC track')
    ap.add_argument('--all', nargs='+', required=True, help='mosdepth 全リード regions.bed.gz (1個以上)')
    ap.add_argument('--mapq1', nargs='+', required=True, help='mosdepth MAPQ>=1 regions.bed.gz (--all と同順・同数)')
    ap.add_argument('-o', '--out', required=True)
    ap.add_argument('--low-cov', type=float, default=0.3, help='mean_norm_depth 下限フラグ (既定0.3)')
    ap.add_argument('--cv-max', type=float, default=0.30, help='CV 上限フラグ (既定0.30)')
    ap.add_argument('--mapq0-max', type=float, default=0.10, help='MAPQ0割合 上限フラグ (既定0.10)')
    args = ap.parse_args()

    if len(args.all) != len(args.mapq1):
        sys.exit('ERROR: --all と --mapq1 は同数・同順で指定してください')

    # サンプルごとに読み込み、正規化深さと MAPQ0割合を集める
    per_target_norm = {}     # key -> [norm_depth,...]
    per_target_mapq0 = {}    # key -> [mapq0_frac,...]
    keys_order = []
    seen = set()
    for all_p, mq1_p in zip(args.all, args.mapq1):
        dep_all = load_regions(all_p)
        dep_mq1 = load_regions(mq1_p)
        med = median(dep_all.values()) or 1.0
        for k, da in dep_all.items():
            if k not in seen:
                seen.add(k)
                keys_order.append(k)
            per_target_norm.setdefault(k, []).append(da / med if med else None)
            dm = dep_mq1.get(k)
            frac = ((da - dm) / da) if (dm is not None and da > 0) else (0.0 if da == 0 else None)
            per_target_mapq0.setdefault(k, []).append(frac)

    n_samples = len(args.all)
    hdr = ['chrom', 'start', 'end', 'mean_norm_depth', 'cv', 'mapq0_frac_median',
           'flag_lowcov', 'flag_unstable', 'flag_multimap', 'unreliable', 'n_samples']
    with open(args.out, 'w') as out:
        out.write('\t'.join(hdr) + '\n')
        for k in keys_order:
            norm = per_target_norm.get(k, [])
            mu, sd = mean_sd(norm)
            cv = (sd / mu) if (mu and mu > 0 and n_samples >= 3) else None
            mq0 = median([x for x in per_target_mapq0.get(k, []) if x is not None])
            f_low = (mu is not None and mu < args.low_cov)
            f_unstable = (cv is not None and cv > args.cv_max)
            f_multi = (mq0 is not None and mq0 > args.mapq0_max)
            unrel = f_low or f_unstable or f_multi
            row = [k[0], k[1], k[2],
                   f'{mu:.4f}' if mu is not None else 'NA',
                   f'{cv:.4f}' if cv is not None else 'NA',
                   f'{mq0:.4f}' if mq0 is not None else 'NA',
                   str(f_low), str(f_unstable), str(f_multi), str(unrel), str(n_samples)]
            out.write('\t'.join(row) + '\n')
    print(f'cnv_target_qc: {len(keys_order)} targets, {n_samples} sample(s) → {args.out}'
          + ('' if n_samples >= 3 else '  (CV は 3サンプル未満のため NA)'))


if __name__ == '__main__':
    main()
