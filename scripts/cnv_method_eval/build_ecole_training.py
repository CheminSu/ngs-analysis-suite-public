#!/usr/bin/env python3
"""build_ecole_training.py — 院内 ECOLE モデル用の学習データを standalone の出力から作る (2026-09-06)。

  python build_ecole_training.py --run twist=<cnv_wes_out dir> --run bml=<cnv_wes_out dir> ... \
        --out-bins bins.tsv --out-labels labels.tsv [--confidence High] [--exclude-sample 099]

各 run の normalized_bins.tsv (per-exon 特徴) と cnv_segments.tsv (High の DEL/DUP を pseudo-label) を連結し、
ecole_cnv.py train が読む bins.tsv (sample_id, chrom, start, end, FEATURES...) と labels.tsv (sample_id, chrom, start, end, state)
を出す。ECOLE 論文は WGS 由来の高信頼 CNV で学習するが、院内では standalone の High (多 caller と整合した区間) を
「高信頼コール」として使う (ガイド §9: 独立評価は truth set で別途)。学習に使った検体は評価から除く (--exclude-sample)。"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'cnv_wes_pipeline'))
from ecole_cnv import FEATURES, _norm_chrom  # noqa: E402

KEEP = ['sample_id', 'chrom', 'start', 'end', 'gene'] + [f for f in FEATURES if f != 'log_norm_count'] + ['norm_count', 'expected_count', 'qc_flag']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', action='append', required=True, help='name=<cnv_wes_out dir> (normalized_bins.tsv / cnv_segments.tsv を含む)')
    ap.add_argument('--confidence', default='High', help='label に使う confidence (カンマ区切り)')
    ap.add_argument('--exclude-sample', action='append', default=[], help='学習から除く検体 (評価対象; 循環を避ける)')
    ap.add_argument('--out-bins', required=True); ap.add_argument('--out-labels', required=True)
    a = ap.parse_args()
    conf = {x.strip() for x in a.confidence.split(',') if x.strip()}
    bins_all, lab_all, summary = [], [], []
    for spec in a.run:
        name, d = spec.split('=', 1)
        bf, sf = os.path.join(d, 'normalized_bins.tsv'), os.path.join(d, 'cnv_segments.tsv')
        if not (os.path.exists(bf) and os.path.exists(sf)):
            print(f'[{name}] skip: {bf} / {sf} が無い'); continue
        b = pd.read_csv(bf, sep='\t', dtype={'sample_id': str, 'target_id': str}, low_memory=False)
        b = b[~b['sample_id'].isin(a.exclude_sample)]
        b['chrom'] = b['chrom'].map(_norm_chrom)
        cols = [c for c in KEEP if c in b.columns]
        b = b[cols].copy(); b['run'] = name
        s = pd.read_csv(sf, sep='\t', dtype={'sample_id': str}, low_memory=False)
        s = s[s['cnv_type'].isin(['DEL', 'DUP']) & s['confidence'].isin(conf) & ~s['sample_id'].isin(a.exclude_sample)]
        n_lab = 0
        for _, r in s.iterrows():
            m = b[(b['sample_id'] == r['sample_id']) & (b['chrom'] == _norm_chrom(r['chrom'])) & (b['start'] >= int(r['start'])) & (b['end'] <= int(r['end']))]
            if m.empty:
                continue
            lab_all.append(pd.DataFrame({'sample_id': m['sample_id'], 'chrom': m['chrom'], 'start': m['start'], 'end': m['end'], 'state': r['cnv_type']}))
            n_lab += len(m)
        bins_all.append(b)
        summary.append(f'[{name}] samples {b["sample_id"].nunique()} bins {len(b):,} labeled exons {n_lab:,} (segments {len(s)})')
    bins = pd.concat(bins_all, ignore_index=True)
    labels = pd.concat(lab_all, ignore_index=True).drop_duplicates(['sample_id', 'chrom', 'start', 'end']) if lab_all else pd.DataFrame(columns=['sample_id', 'chrom', 'start', 'end', 'state'])
    bins.to_csv(a.out_bins, sep='\t', index=False); labels.to_csv(a.out_labels, sep='\t', index=False)
    print('\n'.join(summary)); print(f'→ {a.out_bins} ({len(bins):,} rows), {a.out_labels} ({len(labels):,} labeled exons: {labels["state"].value_counts().to_dict()})')


if __name__ == '__main__':
    main()
