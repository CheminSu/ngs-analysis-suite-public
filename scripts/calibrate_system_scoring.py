#!/usr/bin/env python3
"""Calibrate the system_match scoring weight against REAL solved cases.

The pipeline adds `system_match × SYSMATCH_WEIGHT` (default 8) to the rank of
each disease hypothesis. Is 8 the right weight? This script measures it on
solved cases — patients with a confirmed causal gene — by re-ranking each
report's hypotheses under a sweep of candidate weights and seeing which
weight best surfaces the known answer.

Key trick: it does NOT re-run the pipeline. The report already stores
`final_rank_score` (which includes the current weight × system_match) and
`system_match` per row, so the weight-free base is recoverable:
    base = final_rank_score - BASE_WEIGHT × system_match
Then for any candidate weight w:  score(w) = base + w × system_match,
re-rank, and read off the causal gene's rank.

Truth file (TSV, one solved case per line):
    <report_xlsx_path> <TAB> <causal_gene>[,<causal_gene>...]

Usage:
  python3 calibrate_system_scoring.py truth.tsv [--base-weight 8] \
      [--weights 0,2,4,6,8,10,12,16] [--topk 10]

Outputs the metric curve (mean reciprocal rank, top-k recall, mean rank) per
weight and the recommended weight, e.g. `export SYSMATCH_WEIGHT=10`.
"""
from __future__ import annotations
import argparse
import os
import sys


def _read_hypotheses(xlsx):
    import openpyxl
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    if 'Disease_Hypotheses' not in wb.sheetnames:
        wb.close()
        return []
    ws = wb['Disease_Hypotheses']
    header = None
    rows = []
    for r in ws.iter_rows(values_only=True):
        if header is None:
            header = list(r)
            continue
        rows.append(dict(zip(header, r)))
    wb.close()
    return rows


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _rescore(rows, base_weight, w):
    """Return list of (gene, new_score) re-ranked under candidate weight w."""
    out = []
    for rd in rows:
        score = _num(rd.get('final_rank_score'))
        if score is None:
            continue
        sm = _num(rd.get('system_match')) or 0.0
        base = score - base_weight * sm
        new = min(base + w * sm, 100.0)
        out.append((str(rd.get('gene') or '').strip().upper(), new))
    out.sort(key=lambda x: -x[1])
    return out


def _rank_of(ranked, causal_set):
    """1-based best rank of any causal gene in the ranked list, or None."""
    best = None
    for i, (g, _) in enumerate(ranked, 1):
        if g in causal_set:
            if best is None or i < best:
                best = i
            break  # ranked is sorted; first hit is best
    return best


def calibrate(truth_path, base_weight, weights, topk):
    cases = []
    with open(truth_path, 'r', encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            xlsx, genes = parts[0].strip(), parts[1].strip()
            if not os.path.exists(xlsx):
                print(f'  WARN: report not found, skipping: {xlsx}')
                continue
            cases.append((xlsx, {g.strip().upper() for g in genes.split(',') if g.strip()}))
    if not cases:
        raise SystemExit('No usable solved cases in truth file.')
    print(f'  solved cases: {len(cases)}')

    # Pre-read hypotheses once per case.
    loaded = []
    for xlsx, causal in cases:
        rows = _read_hypotheses(xlsx)
        if rows:
            loaded.append((os.path.basename(xlsx), rows, causal))
        else:
            print(f'  WARN: no Disease_Hypotheses in {os.path.basename(xlsx)}')
    if not loaded:
        raise SystemExit('No reports had a Disease_Hypotheses sheet.')

    print('=' * 72)
    print(f'{"weight":>7} | {"MRR":>6} | {f"top{topk}":>6} | {"mean_rank":>9} | {"recovered":>9}')
    print('-' * 72)
    results = []
    for w in weights:
        rr_sum = 0.0
        topk_hits = 0
        ranks = []
        recovered = 0
        for name, rows, causal in loaded:
            ranked = _rescore(rows, base_weight, w)
            rk = _rank_of(ranked, causal)
            if rk is None:
                continue  # causal gene filtered out of hypotheses entirely
            recovered += 1
            rr_sum += 1.0 / rk
            ranks.append(rk)
            if rk <= topk:
                topk_hits += 1
        n = len(loaded)
        mrr = rr_sum / n if n else 0
        topk_rate = topk_hits / n if n else 0
        mean_rank = sum(ranks) / len(ranks) if ranks else float('nan')
        results.append((w, mrr, topk_rate, mean_rank, recovered))
        print(f'{w:>7.1f} | {mrr:>6.3f} | {topk_rate:>6.2f} | {mean_rank:>9.1f} | {recovered:>4}/{n}')

    print('=' * 72)
    best = max(results, key=lambda r: (r[1], r[2]))  # by MRR then top-k
    print(f'  RECOMMENDED weight = {best[0]:g}  (MRR={best[1]:.3f}, top{topk}={best[2]:.2f})')
    cur = next((r for r in results if abs(r[0] - base_weight) < 1e-9), None)
    if cur:
        delta = best[1] - cur[1]
        print(f'  current weight {base_weight:g}: MRR={cur[1]:.3f}  → change in MRR vs recommended: {delta:+.3f}')
    print(f'  apply with:  export SYSMATCH_WEIGHT={best[0]:g}')
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('truth', help='TSV: report_xlsx<TAB>causal_gene[,gene...]')
    ap.add_argument('--base-weight', type=float, default=8.0,
                    help='weight used when the reports were generated (default 8)')
    ap.add_argument('--weights', default='0,2,4,6,8,10,12,16',
                    help='comma-separated candidate weights to sweep')
    ap.add_argument('--topk', type=int, default=10)
    args = ap.parse_args()
    try:
        import openpyxl  # noqa: F401
    except Exception:
        raise SystemExit('openpyxl required.')
    weights = [float(x) for x in args.weights.split(',') if x.strip()]
    calibrate(os.path.abspath(args.truth), args.base_weight, weights, args.topk)


if __name__ == '__main__':
    main()
