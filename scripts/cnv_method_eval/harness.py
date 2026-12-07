#!/usr/bin/env python3
"""harness.py — 複数 caller の出力を同じ truth set に対してイベント単位で評価する (ガイド §13)。

  harness.py --truth truth.tsv --call standalone=cnv_segments.tsv --call exomedepth=X_exomedepth_calls.tsv \
             --call xhmm=X_xhmm_cnv.tsv --call cnvkit=X.call.cns --out eval_dir [--min-ro 0.5]
  truth.tsv: sample_id, chrom, start, end, cnv_type(DEL/DUP), [n_exons], [validation]
  --truth を省くと caller 間の一致 (単独/和集合/≥2 共通) のみを集計する。

指標: 感度 = TP/(TP+FN)、PPV = TP/(TP+FP) を DEL/DUP × サイズ層 (<1kb, 1–10kb, 10–100kb, >100kb) で出し、
Wilson 95% CI を併記。「単独」「和集合」「≥2 caller 共通」を分けて出す (多数決で確定しない)。"""
import argparse, math, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
try:
    from cnv_simple_ensemble import parse_exomedepth, parse_xhmm, parse_cnvkit, parse_gcnv, parse_clincnv  # noqa
except Exception:
    parse_exomedepth = parse_xhmm = parse_cnvkit = parse_gcnv = parse_clincnv = None

SIZE_BINS = [(0, 1000, '<1kb'), (1000, 10000, '1-10kb'), (10000, 100000, '10-100kb'), (100000, 10 ** 10, '>100kb')]


def size_class(n):
    for lo, hi, lab in SIZE_BINS:
        if lo <= n < hi:
            return lab
    return '>100kb'


def wilson(k, n, z=1.96):
    if n == 0:
        return (float('nan'), float('nan'))
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); s = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (round((c - s) / d, 3), round((c + s) / d, 3))


def ro(a, b):
    ov = min(a[2], b[2]) - max(a[1], b[1])
    if a[0] != b[0] or ov <= 0:
        return 0.0
    return min(ov / (a[2] - a[1]), ov / (b[2] - b[1]))


def norm(calls):
    out = []
    for c in calls:
        if isinstance(c, dict):
            t = str(c.get('type', c.get('cnv_type', ''))).upper(); out.append((c['chrom'], int(c['start']), int(c['end']), t))
        else:
            out.append((c[0], int(c[1]), int(c[2]), str(c[3]).upper()))
    return [(ch, s, e, 'DEL' if t in ('DEL', 'LOSS') else 'DUP' if t in ('DUP', 'GAIN') else t) for ch, s, e, t in out]


def load_calls(spec, sample):
    name, path = spec.split('=', 1)
    fmt = name.split(':')[1] if ':' in name else name.split(':')[0]
    name = name.split(':')[0]
    if fmt in ('standalone', 'segments'):
        s = pd.read_csv(path, sep='\t', low_memory=False)
        s = s[(s.confidence.isin(['High', 'ReviewRequired'])) & (s.cnv_type.isin(['DEL', 'DUP']))]
        if sample and 'sample_id' in s.columns:
            s = s[s.sample_id == sample]
        return name, norm([(r.chrom, r.start, r.end, r.cnv_type) for r in s.itertuples()])
    if fmt == 'exomedepth' and parse_exomedepth: return name, norm(parse_exomedepth(path))
    if fmt == 'xhmm' and parse_xhmm: return name, norm(parse_xhmm(path))
    if fmt == 'cnvkit' and parse_cnvkit: return name, norm(parse_cnvkit(path))
    if fmt == 'gcnv' and parse_gcnv: return name, norm(parse_gcnv(path))
    if fmt == 'clincnv' and parse_clincnv: return name, norm(parse_clincnv(path))
    b = pd.read_csv(path, sep='\t', header=None, comment='#')   # generic BED4+: chrom start end type
    return name, norm([(r[0], r[1], r[2], r[3]) for r in b.itertuples(index=False)])


def evaluate(calls, truth, min_ro):
    rows = []; matched_call = set(); matched_truth = {}
    for ti, t in enumerate(truth):
        best = None
        for ci, c in enumerate(calls):
            if c[3] == t[3] and ro(t, c) >= min_ro and ci not in matched_call:
                best = ci; break
        if best is not None:
            matched_call.add(best); matched_truth[ti] = best
    for t_i, t in enumerate(truth):
        rows.append(dict(kind='truth', chrom=t[0], start=t[1], end=t[2], cnv_type=t[3], size=size_class(t[2] - t[1]), hit=t_i in matched_truth))
    for c_i, c in enumerate(calls):
        rows.append(dict(kind='call', chrom=c[0], start=c[1], end=c[2], cnv_type=c[3], size=size_class(c[2] - c[1]), hit=c_i in matched_call))
    return pd.DataFrame(rows)


def summarize(df, label):
    out = []
    for (typ, sz), g in df.groupby(['cnv_type', 'size']):
        t = g[g.kind == 'truth']; c = g[g.kind == 'call']
        tp = int(t.hit.sum()); fn = int((~t.hit).sum()); fp = int((~c.hit).sum())
        sens = tp / (tp + fn) if (tp + fn) else float('nan'); ppv = tp / (tp + fp) if (tp + fp) else float('nan')
        out.append(dict(caller=label, cnv_type=typ, size=sz, truth=tp + fn, calls=tp + fp, TP=tp, FN=fn, FP=fp,
                        sensitivity=round(sens, 3) if sens == sens else 'NA', sens_CI=wilson(tp, tp + fn),
                        PPV=round(ppv, 3) if ppv == ppv else 'NA', ppv_CI=wilson(tp, tp + fp)))
    t = df[df.kind == 'truth']; c = df[df.kind == 'call']
    tp = int(t.hit.sum()); fn = int((~t.hit).sum()); fp = int((~c.hit).sum())
    out.append(dict(caller=label, cnv_type='ALL', size='ALL', truth=tp + fn, calls=tp + fp, TP=tp, FN=fn, FP=fp,
                    sensitivity=round(tp / max(tp + fn, 1), 3), sens_CI=wilson(tp, tp + fn),
                    PPV=round(tp / max(tp + fp, 1), 3), ppv_CI=wilson(tp, tp + fp)))
    return out


def union_and_common(sets, min_ro):
    allc = [(n, c) for n, cs in sets.items() for c in cs]
    clusters = []
    for n, c in allc:
        for cl in clusters:
            if any(ro(c, x[1]) >= min_ro and c[3] == x[1][3] for x in cl):
                cl.append((n, c)); break
        else:
            clusters.append([(n, c)])
    union = [(min(x[1][1] for x in cl), max(x[1][2] for x in cl), cl[0][1][0], cl[0][1][3]) for cl in clusters]
    union = [(ch, s, e, t) for s, e, ch, t in union]
    common = [(ch, s, e, t) for (ch, s, e, t), cl in zip(union, clusters) if len({x[0] for x in cl}) >= 2]
    return union, common, clusters


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--truth', default=None); ap.add_argument('--call', action='append', required=True)
    ap.add_argument('--sample', default=''); ap.add_argument('--out', required=True); ap.add_argument('--min-ro', type=float, default=0.5)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    sets = dict(load_calls(s, a.sample) for s in a.call)
    union, common, clusters = union_and_common(sets, a.min_ro)
    sets_eval = dict(sets); sets_eval['UNION'] = union; sets_eval['COMMON(>=2)'] = common
    conc = pd.DataFrame([dict(caller=n, n_calls=len(c), n_DEL=sum(1 for x in c if x[3] == 'DEL'), n_DUP=sum(1 for x in c if x[3] == 'DUP')) for n, c in sets_eval.items()])
    conc.to_csv(os.path.join(a.out, 'concordance.tsv'), sep='\t', index=False); print(conc.to_string(index=False))
    pd.DataFrame([dict(cluster=i, chrom=cl[0][1][0], start=min(x[1][1] for x in cl), end=max(x[1][2] for x in cl), cnv_type=cl[0][1][3],
                       callers=';'.join(sorted({x[0] for x in cl})), n_callers=len({x[0] for x in cl})) for i, cl in enumerate(clusters)]) \
        .sort_values(['n_callers', 'chrom', 'start'], ascending=[False, True, True]).to_csv(os.path.join(a.out, 'clusters.tsv'), sep='\t', index=False)
    if not a.truth:
        print('(truth 未指定: 一致集計のみ。感度/PPV は独立検証済み truth set を用意してから)'); return
    T = pd.read_csv(a.truth, sep='\t')
    if a.sample and 'sample_id' in T.columns:
        T = T[T.sample_id == a.sample]
    truth = norm([(r.chrom, r.start, r.end, r.cnv_type) for r in T.itertuples()])
    metrics = []; details = []
    for n, c in sets_eval.items():
        df = evaluate(c, truth, a.min_ro); df['caller'] = n; details.append(df); metrics += summarize(df, n)
    M = pd.DataFrame(metrics); M.to_csv(os.path.join(a.out, 'metrics.tsv'), sep='\t', index=False)
    pd.concat(details).to_csv(os.path.join(a.out, 'event_matches.tsv'), sep='\t', index=False)
    print(M[M.cnv_type == 'ALL'].to_string(index=False))


if __name__ == '__main__':
    main()
