#!/usr/bin/env python3
"""Validation / benchmark harness for the 病態軸 classification.

Three modes (all optional, combine freely):

  (default)  Internal consistency + coverage:
             - curated↔auto axis agreement (overall and per-axis)
             - curated/auto gene counts and overlap
             - modality coverage of curated concepts

  --truth FILE   Accuracy against an external gold standard. FILE is a TSV:
                   gene <TAB> expected_axis_key
                 Reports, for each gene, whether the curated (else auto) axis
                 matches; overall accuracy + per-axis precision.

  --report XLSX --causal GENE[,GENE...]   Rank recovery on a solved case:
                 opens the report's Disease_Hypotheses sheet and reports the
                 final_rank, score, evidence, and system_match of the known
                 causal gene(s) — does the pipeline surface the answer high?

Exit code is non-zero only on hard errors, so it can gate CI if wanted.
"""
from __future__ import annotations
import argparse
import os
import sys
from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from ontology.pathway_concept import (PATHWAY_CONCEPTS, SYSTEM_AXES, _GENE_INDEX,  # noqa: E402
                                      _load_auto_index, SYSTEM_MODALITIES,
                                      SYSTEM_KEY_BY_LABEL)


def _curated_axes(gene):
    return {PATHWAY_CONCEPTS[c]['system'] for c in _GENE_INDEX.get(gene, ())}


def _auto_axes(gene, auto):
    rec = auto.get(gene)
    if not rec:
        return set()
    return {SYSTEM_KEY_BY_LABEL.get(lbl, lbl) for lbl in rec['key'].split(' | ')}


def consistency_report():
    auto = _load_auto_index()
    print('=' * 64)
    print('1) COVERAGE')
    print(f'   curated genes      : {len(_GENE_INDEX)}')
    print(f'   curated concepts   : {len(PATHWAY_CONCEPTS)}  across {len(SYSTEM_AXES)} axes')
    print(f'   auto genes (TSV)   : {len(auto)}')
    auto_only = sum(1 for g in auto if g not in _GENE_INDEX)
    print(f'   auto adds (non-curated): {auto_only}')
    print(f'   modality-mapped axes: {len(SYSTEM_MODALITIES)}/{len(SYSTEM_AXES)}')

    print('=' * 64)
    print('2) CURATED ↔ AUTO AGREEMENT (genes in both)')
    overlap = [g for g in _GENE_INDEX if g in auto]
    agree = 0
    per_axis_tot = defaultdict(int)
    per_axis_agree = defaultdict(int)
    for g in overlap:
        cur = _curated_axes(g)
        au = _auto_axes(g, auto)
        hit = bool(cur & au)
        agree += hit
        for ax in cur:
            per_axis_tot[ax] += 1
            if ax in au:
                per_axis_agree[ax] += 1
    n = len(overlap) or 1
    print(f'   genes compared: {len(overlap)}   overall agreement: {100*agree/n:.1f}%')
    print('   per-axis recall (curated axis recovered by auto):')
    for ax in SYSTEM_AXES:
        t = per_axis_tot.get(ax, 0)
        if t:
            print(f'     {ax:28} {per_axis_agree[ax]:4}/{t:<4} ({100*per_axis_agree[ax]/t:3.0f}%)')
    return 0


def truth_report(truth_path):
    auto = _load_auto_index()
    if not os.path.exists(truth_path):
        raise SystemExit(f'truth file not found: {truth_path}')
    print('=' * 64)
    print(f'3) ACCURACY vs GOLD STANDARD ({os.path.basename(truth_path)})')
    n = correct = curated_used = auto_used = missed = 0
    per_axis_tp = defaultdict(int)
    per_axis_fp = defaultdict(int)
    per_axis_n = defaultdict(int)
    with open(truth_path, 'r', encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            gene = parts[0].strip().upper()
            exp = parts[1].strip()
            n += 1
            per_axis_n[exp] += 1
            cur = _curated_axes(gene)
            au = _auto_axes(gene, auto)
            pred = cur if cur else au
            if cur:
                curated_used += 1
            elif au:
                auto_used += 1
            if not pred:
                missed += 1
                continue
            if exp in pred:
                correct += 1
                per_axis_tp[exp] += 1
            else:
                for p in pred:
                    per_axis_fp[p] += 1
    print(f'   genes in truth set : {n}')
    print(f'   predicted (curated): {curated_used}   (auto): {auto_used}   unclassified: {missed}')
    print(f'   ACCURACY (expected axis in prediction): {100*correct/max(n,1):.1f}%')
    print('   per-axis precision (of genes predicted to an axis, % correct):')
    for ax in SYSTEM_AXES:
        tp = per_axis_tp.get(ax, 0)
        fp = per_axis_fp.get(ax, 0)
        if tp + fp:
            print(f'     {ax:28} TP={tp:3} FP={fp:3}  precision={100*tp/(tp+fp):3.0f}%')
    return 0


def rank_recovery(report_xlsx, causal_genes):
    try:
        import openpyxl
    except Exception:
        raise SystemExit('openpyxl required for --report mode')
    if not os.path.exists(report_xlsx):
        raise SystemExit(f'report not found: {report_xlsx}')
    wb = openpyxl.load_workbook(report_xlsx, read_only=True, data_only=True)
    if 'Disease_Hypotheses' not in wb.sheetnames:
        raise SystemExit('report has no Disease_Hypotheses sheet')
    ws = wb['Disease_Hypotheses']
    header = None
    rows = []
    for r in ws.iter_rows(values_only=True):
        if header is None:
            header = list(r)
            continue
        rows.append(dict(zip(header, r)))
    wb.close()
    total = len(rows)
    print('=' * 64)
    print(f'4) RANK RECOVERY ({os.path.basename(report_xlsx)}, {total} hypotheses)')
    wanted = {g.strip().upper() for g in causal_genes}
    found = {}
    for rd in rows:
        g = str(rd.get('gene') or '').strip().upper()
        if g in wanted:
            rk = rd.get('final_rank')
            if g not in found or (rk is not None and rk < found[g].get('final_rank', 1e9)):
                found[g] = rd
    for g in sorted(wanted):
        rd = found.get(g)
        if not rd:
            print(f'   {g:10} NOT in hypotheses (filtered out — check evidence thresholds)')
            continue
        rk = rd.get('final_rank')
        pct = f'top {100*rk/total:.0f}%' if rk and total else ''
        print(f'   {g:10} rank {rk}/{total} ({pct})  score={rd.get("final_rank_score")} '
              f'evidence={rd.get("evidence_level")} onset={rd.get("onset_match")} '
              f'system_match={rd.get("system_match")}')
        print(f'              system={rd.get("candidate_disease_system")}')
        print(f'              modality={rd.get("modality_feasible") or "-"}')
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--truth', help='TSV: gene<TAB>expected_axis_key')
    ap.add_argument('--report', help='report xlsx for rank recovery')
    ap.add_argument('--causal', help='comma-separated known causal gene(s)')
    args = ap.parse_args()

    consistency_report()
    if args.truth:
        truth_report(args.truth)
    if args.report and args.causal:
        rank_recovery(args.report, args.causal.split(','))
    elif args.report or args.causal:
        print('   (--report and --causal must be given together for rank recovery)')


if __name__ == '__main__':
    main()
