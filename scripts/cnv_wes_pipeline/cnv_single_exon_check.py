#!/usr/bin/env python3
"""cnv_single_exon_check.py — 注目遺伝子 (パネル / HPO / 疑い遺伝子) に限った単一エクソン (1 ターゲット) 点検。

背景:
  本体 cnv_wes_pipeline.py の CBS は MIN_TARGETS_SEG=3 なので 1 ターゲットだけの欠失/重複は
  構造的に segment にならず、NEUTRAL 区間に吸収される (score_segments の 'single_exon' 分岐は届かない)。
  一方、単一エクソンのヘテロ欠失は WES では log2 が -0.4〜-0.8 程度にしか落ちず、検体ノイズ σ (1.4826·MAD,
  Nanbyome 29 万ビンで 0.14〜0.26) の 2〜3σ に埋もれる。ゲノム全体で 1 ターゲット外れ値を拾うと
  |log2|>=0.4 が 1 検体あたり 5,000〜33,000 ビン (2〜15%) になり、レビュー不能。
  よってこの点検は「注目遺伝子だけ」を対象に、1 ターゲットずつ根拠 (log2 / z / 検体σ換算 / 隣接ターゲット /
  コホート再現) を並べて人が見る表を作る。呼び出しではなく点検であり、候補は必ず MLPA / qPCR 等で確認する。

使い方:
  cnv_single_exon_check.py --bins cnv_wes_out/normalized_bins.tsv --segments cnv_wes_out/cnv_segments.tsv \
      --genes DMD,NF1  (または BED/TSV: 4列以上なら4列目、なければ1列目を遺伝子名として読む) \
      --out cnv_wes_out/single_exon_check.tsv [--cohort-bins other/normalized_bins.tsv ...] \
      [--min-log2 0.4] [--min-sig 2.0] [--flank-max-log2 0.25]

verdict:
  in_segment         既に DEL/DUP セグメントに含まれる (cnv_segments.tsv 側で報告済)
  candidate          |log2|>=min_log2 かつ |log2/σ|>=min_sig かつ両隣が静か かつ コホートに同方向の再現なし
  weak               |log2|>=0.3 かつ |log2/σ|>=1.5 かつ両隣が静か (参考)
  recurrent_in_cohort |log2|>=min_log2 だがコホート他検体にも同方向 (>=min_log2) がある → ターゲット固有のアーティファクト疑い
  excluded           qc_flag あり / log2 なし (評価不能)
  no_evidence        上記以外
"""
import argparse, glob, os, sys
import numpy as np
import pandas as pd

WEAK_LOG2 = 0.3
WEAK_SIG = 1.5


def _tokens(s):
    return [t for t in str(s).replace(',', ';').replace('|', ';').split(';') if t and t != '.']


def load_genes(spec):
    want = set()
    if spec and os.path.exists(spec):
        with open(spec) as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if not p or not p[0] or p[0].startswith('#'):
                    continue
                want.update(_tokens(p[3] if len(p) >= 4 else p[0]))
    elif spec:
        want.update(_tokens(spec))
    return want


def sample_sigma(v):
    v = pd.Series(v).dropna()
    return float(1.4826 * np.median(np.abs(v - np.median(v)))) if len(v) else float('nan')


def _val_col(df):
    return 'log2_ratio_denoised' if 'log2_ratio_denoised' in df.columns else 'log2_ratio_gc_corrected'


def check(bins, genes, segments=None, cohort=None, min_log2=0.4, min_sig=2.0, flank_max=0.25):
    """bins: normalized_bins.tsv (1 検体分)。cohort: {sample_id: bins DataFrame} (任意)。"""
    vc = _val_col(bins)
    b = bins.sort_values(['chrom', 'start']).reset_index(drop=True)
    sigma = sample_sigma(b[vc])
    b['prev_log2'] = b.groupby('chrom')[vc].shift(1)
    b['next_log2'] = b.groupby('chrom')[vc].shift(-1)
    gene_tokens = b['gene'].astype(str).map(lambda g: set(_tokens(g)))
    sel = b[gene_tokens.map(lambda s: bool(s & genes))].copy()
    if sel.empty:
        return sel, sigma
    sel['log2'] = sel[vc]
    sel['sig_sample'] = sel['log2'] / sigma if sigma and sigma == sigma else np.nan
    seg = None
    if segments is not None and not segments.empty:
        seg = segments[segments['cnv_type'].isin(['DEL', 'DUP'])]

    def _in_seg(r):
        if seg is None:
            return ''
        s = seg[(seg['chrom'] == r['chrom']) & (seg['start'] <= r['end']) & (seg['end'] >= r['start'])]
        return ';'.join(sorted(set(s['confidence'].astype(str)))) if len(s) else ''
    sel['in_segment'] = sel.apply(_in_seg, axis=1)
    # コホート再現 (同 target_id の他検体 log2)
    n_c, n_same, med_c, z_c = [], [], [], []
    for r in sel.itertuples():
        vals = []
        for sid, cb in (cohort or {}).items():
            cv = _val_col(cb)
            m = cb.loc[cb['target_id'] == r.target_id, cv]
            if len(m) and m.iloc[0] == m.iloc[0]:
                vals.append(float(m.iloc[0]))
        vals = np.array(vals)
        n_c.append(len(vals))
        n_same.append(int(((np.sign(vals) == np.sign(r.log2)) & (np.abs(vals) >= min_log2)).sum()) if len(vals) else 0)
        if len(vals) >= 3:
            med = float(np.median(vals)); mad = float(np.median(np.abs(vals - med)))
            med_c.append(round(med, 3)); z_c.append(round((r.log2 - med) / (1.4826 * mad + 0.05), 2))
        else:
            med_c.append(np.nan); z_c.append(np.nan)
    sel['n_cohort'] = n_c; sel['n_cohort_same_dir'] = n_same; sel['cohort_median_log2'] = med_c; sel['cohort_z'] = z_c

    def _verdict(r):
        if r['in_segment']:
            return 'in_segment'
        qc = str(r.get('qc_flag', '') or '')
        if qc and qc != 'nan' or r['log2'] != r['log2']:
            return 'excluded'
        a = abs(r['log2']); s = abs(r['sig_sample']) if r['sig_sample'] == r['sig_sample'] else 0.0
        quiet = all((x != x) or abs(x) < flank_max for x in (r['prev_log2'], r['next_log2']))
        if a >= min_log2 and r['n_cohort_same_dir'] > 0:
            return 'recurrent_in_cohort'
        if a >= min_log2 and s >= min_sig and quiet:
            return 'candidate'
        if a >= WEAK_LOG2 and s >= WEAK_SIG and quiet:
            return 'weak'
        return 'no_evidence'
    sel['verdict'] = sel.apply(_verdict, axis=1)
    sel['direction'] = np.where(sel['log2'] < 0, 'DEL', 'DUP')
    sel['sample_sigma'] = round(sigma, 4)
    cols = ['sample_id', 'gene', 'chrom', 'start', 'end', 'target_id', 'raw_count', 'expected_count', 'log2', 'z_score',
            'sig_sample', 'sample_sigma', 'prev_log2', 'next_log2', 'in_segment', 'n_cohort', 'n_cohort_same_dir',
            'cohort_median_log2', 'cohort_z', 'qc_flag', 'direction', 'verdict']
    out = sel[[c for c in cols if c in sel.columns]].copy()
    order = {'candidate': 0, 'weak': 1, 'recurrent_in_cohort': 2, 'in_segment': 3, 'no_evidence': 4, 'excluded': 5}
    out['_o'] = out['verdict'].map(order)
    out = out.sort_values(['_o', 'gene', 'chrom', 'start']).drop(columns='_o')
    for c in ('log2', 'z_score', 'sig_sample', 'prev_log2', 'next_log2', 'expected_count'):
        if c in out.columns:
            out[c] = out[c].astype(float).round(3)
    return out, sigma


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bins', required=True); ap.add_argument('--segments', default=None)
    ap.add_argument('--genes', required=True, help='カンマ区切り遺伝子名 または BED/TSV ファイル')
    ap.add_argument('--out', required=True); ap.add_argument('--cohort-bins', nargs='*', default=[])
    ap.add_argument('--min-log2', type=float, default=0.4); ap.add_argument('--min-sig', type=float, default=2.0)
    ap.add_argument('--flank-max-log2', type=float, default=0.25)
    a = ap.parse_args()
    genes = load_genes(a.genes)
    if not genes:
        print('[single_exon_check] 遺伝子指定なし — 何も出力しない'); return 0
    bins = pd.read_csv(a.bins, sep='\t', low_memory=False, dtype={'sample_id': str, 'target_id': str})
    seg = pd.read_csv(a.segments, sep='\t', low_memory=False, dtype={'sample_id': str}) if a.segments and os.path.exists(a.segments) else None
    own = set(bins['sample_id'].astype(str))
    cohort = {}
    for pat in a.cohort_bins:
        for f in sorted(glob.glob(pat)):
            cb = pd.read_csv(f, sep='\t', low_memory=False, dtype={'sample_id': str, 'target_id': str}, usecols=lambda c: c in ('sample_id', 'target_id', 'log2_ratio_denoised', 'log2_ratio_gc_corrected'))
            for sid, g in cb.groupby('sample_id'):
                if str(sid) not in own:
                    cohort[str(sid)] = g
    out, sigma = check(bins, genes, seg, cohort, a.min_log2, a.min_sig, a.flank_max_log2)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    out.to_csv(a.out, sep='\t', index=False)
    vc = out['verdict'].value_counts().to_dict() if len(out) else {}
    print(f'[single_exon_check] genes={len(genes)} targets={len(out)} sigma={sigma:.3f} cohort={len(cohort)} verdict={vc}')
    if len(out):
        top = out[out['verdict'].isin(['candidate', 'weak'])]
        if len(top):
            print(top[['gene', 'chrom', 'start', 'end', 'log2', 'sig_sample', 'prev_log2', 'next_log2', 'n_cohort_same_dir', 'cohort_z', 'direction', 'verdict']].to_string(index=False))
        print('注: 単一エクソンの根拠は 2〜3σ 級。候補は MLPA / qPCR / long-range PCR で確認し、SNV との位相 (cis/trans) を確認すること。')
    return 0


if __name__ == '__main__':
    sys.exit(main())
