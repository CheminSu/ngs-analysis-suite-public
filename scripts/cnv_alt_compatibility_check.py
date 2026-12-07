#!/usr/bin/env python3
"""cnv_alt_compatibility_check.py — 患者とPoNの整列互換性を CNV 解析前に自動判定するゲート。

教訓: 患者(Parabricks 非alt-aware)×旧S001-100 PoN で
ALT帯9,546ターゲットの患者/PoN比が0.05になり偽ホモ欠失P/LPが量産された。
この非対称は解析前に counts だけで検出できる:

  R_ALT = (ALT帯の患者/PoN正規化比) / (非ALTの患者/PoN正規化比)
  Z_ALT = 患者のALT帯深度ゼロ率 − 非ALT帯深度ゼロ率 (PoN側の同差分を控除)

判定:
  PASS                        R_ALT ≥ 0.7 かつ Z_ALT ≤ 0.2
  WARN_ALT_DEGRADED           0.3 ≤ R_ALT < 0.7
  FAIL_ALT_ALIGNMENT_MISMATCH R_ALT < 0.3 または Z_ALT > 0.4
    → この患者×PoNの組み合わせで ALT 帯の DEL を判定してはならない
      (PoN incompatible。非ALTのみ解析するか、整列条件を統一して再構築)

使い方:
  cnv_alt_compatibility_check.py --case-counts patient.q20.bed \
      --pon-matrix pon_depth_matrix.txt [--alt-bed alt_merged.bed] [--tsv out.tsv]
終了コード: PASS=0 / WARN=0 / FAIL=3
"""
import argparse
import bisect
import sys

import numpy as np
import pandas as pd

ALT_BED_DEFAULT = '/data/extradrive1/pre_analysis/20260819/alt_audit_20260821/alt_merged.bed'


def load_alt(path):
    alt = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 's', 'e'])
    return {c: (g['s'].tolist(), g[['s', 'e']].values.tolist())
            for c, g in alt.sort_values(['chrom', 's']).groupby('chrom')}


def in_alt(altmap, c, s, e):
    if c not in altmap:
        return False
    starts, rows = altmap[c]
    i = bisect.bisect_right(starts, e)
    while i > 0:
        i -= 1
        a, b = rows[i]
        if b < s - 2_000_000:
            break
        if a <= e and b >= s:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description='患者×PoN の ALT 整列互換性ゲート')
    ap.add_argument('--case-counts', required=True, help='患者 multicov -q20 bed (chrom,start,end,count)')
    ap.add_argument('--pon-matrix', required=True, help='XHMM形式 PoN 深度行列 (Target 1-based)')
    ap.add_argument('--alt-bed', default=ALT_BED_DEFAULT)
    ap.add_argument('--exclude-sample', default='', help='PoN行列から除外する検体名 (self)')
    ap.add_argument('--tsv', default='', help='結果TSVの出力先 (任意)')
    a = ap.parse_args()

    case = pd.read_csv(a.case_counts, sep='\t', header=None, names=['chrom', 'start', 'end', 'cnt'])
    pon = pd.read_csv(a.pon_matrix, sep='\t')
    loc = pon.iloc[:, 0].str.extract(r'(?P<chrom>[^:]+):(?P<s>\d+)-(?P<e>\d+)')
    scols = [c for c in pon.columns[1:] if c != a.exclude_sample]
    pon_med = pon[scols].median(axis=1).values
    ref = pd.DataFrame({'chrom': loc['chrom'], 'start': loc['s'].astype(int) - 1,
                        'end': loc['e'].astype(int), 'pon': pon_med})
    m = case.merge(ref, on=['chrom', 'start', 'end'])
    if len(m) < 0.5 * len(case):
        # 1-based counts の可能性 → +1 で再試行
        case2 = case.assign(start=case['start'] - 1)
        m2 = case2.merge(ref, on=['chrom', 'start', 'end'])
        if len(m2) > len(m):
            m = m2
    if len(m) < 1000:
        sys.exit(f'ERROR: 患者countsとPoN行列のターゲットが一致しない ({len(m)}件)')

    altmap = load_alt(a.alt_bed)
    m['alt'] = [in_alt(altmap, c, s, e) for c, s, e in zip(m['chrom'], m['start'], m['end'])]
    cn, pn = m['cnt'] / m['cnt'].sum(), m['pon'] / m['pon'].sum()
    na, al = ~m['alt'], m['alt']
    ratio_non = cn[na].sum() / max(pn[na].sum(), 1e-12)
    ratio_alt = cn[al].sum() / max(pn[al].sum(), 1e-12) if al.any() else float('nan')
    r_alt = ratio_alt / ratio_non if ratio_non else float('nan')
    z_case = (m.loc[al, 'cnt'] == 0).mean() - (m.loc[na, 'cnt'] == 0).mean() if al.any() else 0.0
    z_pon = (m.loc[al, 'pon'] == 0).mean() - (m.loc[na, 'pon'] == 0).mean() if al.any() else 0.0
    z_alt = float(z_case - z_pon)

    if not np.isfinite(r_alt):
        verdict = 'NO_ALT_TARGETS'
    elif r_alt < 0.3 or z_alt > 0.4:
        verdict = 'FAIL_ALT_ALIGNMENT_MISMATCH'
    elif r_alt < 0.7 or z_alt > 0.2:
        verdict = 'WARN_ALT_DEGRADED'
    else:
        verdict = 'PASS'

    res = {'targets_matched': len(m), 'alt_targets': int(al.sum()),
           'nonALT_case_over_pon': round(float(ratio_non), 3),
           'ALT_case_over_pon': round(float(ratio_alt), 3),
           'R_ALT': round(float(r_alt), 3), 'Z_ALT': round(z_alt, 3), 'verdict': verdict}
    for k, v in res.items():
        print(f'{k}\t{v}')
    if a.tsv:
        pd.DataFrame([res]).to_csv(a.tsv, sep='\t', index=False)
    if verdict == 'FAIL_ALT_ALIGNMENT_MISMATCH':
        print('[alt_compat] この患者×PoNの組み合わせでは ALT 帯のCNV判定を行わないこと '
              '(PoN incompatible / ALT alignment mismatch)', file=sys.stderr)
        sys.exit(3)


if __name__ == '__main__':
    main()
