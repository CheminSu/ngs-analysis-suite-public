#!/usr/bin/env python3
"""Sensitivity / specificity benchmark harness for cnv_wes_pipeline.

Builds a cohort with MANY injected CNVs (ground truth recorded), runs the
pipeline, and scores recovered calls against truth by reciprocal overlap. Used
to drive the measure → improve loop (e.g. quantify the SVD-denoising gain).

    python benchmark.py build --out bench/ [--n-events 40] [--seed 1]
    python benchmark.py eval  --segments bench/out/cnv_segments.tsv --truth bench/truth.tsv
"""
from __future__ import annotations

import argparse
import os
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

CHROMS = {f'chr{i}': s for i, s in zip(
    list(range(1, 11)),
    [248_956_422, 242_193_529, 198_295_559, 190_214_555, 181_538_259,
     170_805_979, 159_345_973, 145_138_636, 138_394_717, 133_797_422])}
CHROMS['chrX'] = 156_040_895
TARGETS_PER_CHR = 150
N_SAMPLES = 40


def build(outdir: str, n_events: int = 40, seed: int = 1, n_latent: int = 0,
          latent_strength: float = 0.0) -> None:
    """Cohort with n_events injected CNVs (CN 0/1/3/4) across random samples.

    n_latent>0 adds shared systematic bias: `n_latent` latent factors (per-target
    weight × per-sample loading) multiply depth — simulating capture/batch waves
    that SVD/PCA denoising is designed to remove. latent_strength scales them."""
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(seed)
    chroms = list(CHROMS)

    # ── targets ──
    ann_rows, tmeta = [], {}
    for chrom, size in CHROMS.items():
        starts = np.linspace(1_000_000, size - 1_000_000, TARGETS_PER_CHR).astype(int)
        for k, st in enumerate(starts):
            tid = f'{chrom}_t{k}'
            gc = float(np.clip(rng.normal(0.45, 0.07), 0.2, 0.8))
            mapp = float(np.clip(rng.normal(0.97, 0.04), 0.5, 1.0))
            length = int(rng.integers(80, 220))
            ann_rows.append({'chrom': chrom, 'start': int(st), 'end': int(st + length),
                             'target_id': tid, 'gc': round(gc, 3),
                             'mappability': round(mapp, 3), 'exon_length': length})
            tmeta[tid] = (chrom, int(st), int(st + length), gc, k)
    ann = pd.DataFrame(ann_rows)

    samples = [f'S{i:03d}' for i in range(1, N_SAMPLES + 1)]
    sex = ['female' if i % 2 else 'male' for i in range(N_SAMPLES)]
    meta = pd.DataFrame({'sample_id': samples, 'batch': ['B1'] * N_SAMPLES,
                         'sex': sex, 'affected_status': ['unaffected'] * N_SAMPLES})

    # ── inject events: pick sample, chrom (autosome), contiguous target block ──
    truth = []
    events: Dict[Tuple[str, str], List[Tuple[int, int, float, int]]] = {}
    autosomes = [c for c in chroms if c != 'chrX']
    for _ in range(n_events):
        sid = samples[int(rng.integers(0, N_SAMPLES))]
        chrom = autosomes[int(rng.integers(0, len(autosomes)))]
        length = int(rng.integers(8, 30))                     # exons
        k0 = int(rng.integers(5, TARGETS_PER_CHR - length - 5))
        cn = int(rng.choice([0, 1, 3, 4], p=[0.1, 0.45, 0.35, 0.1]))
        factor = cn / 2.0
        events.setdefault((sid, chrom), []).append((k0, k0 + length, factor, cn))
        st = tmeta[f'{chrom}_t{k0}'][1]
        en = tmeta[f'{chrom}_t{k0 + length - 1}'][2]
        truth.append({'sample_id': sid, 'chrom': chrom, 'start': st, 'end': en,
                      'cnv_type': 'DEL' if cn < 2 else 'DUP', 'cn': cn, 'n_exons': length})

    base_eff = {tid: float(np.clip(rng.normal(200, 40), 30, 400)) for tid in tmeta}
    tids = list(tmeta)
    # systematic latent factors: per-target weights × per-sample loadings
    lat_w = rng.normal(0, 1, (len(tids), n_latent)) if n_latent else None
    lat_load = {sid: rng.normal(0, 1, n_latent) for sid in samples} if n_latent else {}
    tid_idx = {t: i for i, t in enumerate(tids)}
    rows = []
    for sid, sx in zip(samples, sex):
        lib = float(rng.normal(1.0, 0.08))
        for tid, (chrom, st, en, gc, k) in tmeta.items():
            mu = base_eff[tid] * lib * (1.0 - 0.4 * abs(gc - 0.45))
            if n_latent:
                bias = float(np.dot(lat_w[tid_idx[tid]], lat_load[sid]))
                mu *= float(np.exp(latent_strength * bias))   # multiplicative wave
            f = 1.0
            for (a, b, factor, cn) in events.get((sid, chrom), []):
                if a <= k < b:
                    f = max(factor, 0.001)
            if chrom == 'chrX' and sx == 'male':
                f *= 0.5
            rows.append({'sample_id': sid, 'chrom': chrom, 'start': st, 'end': en,
                         'target_id': tid, 'gene': f'GENE_{tid}',
                         'raw_count': int(rng.poisson(max(mu * f, 0.1)))})
    counts = pd.DataFrame(rows)
    sizes = pd.DataFrame({'chrom': list(CHROMS), 'size': list(CHROMS.values())})

    counts.to_csv(os.path.join(outdir, 'counts.tsv'), sep='\t', index=False)
    ann.to_csv(os.path.join(outdir, 'target_annotation.tsv'), sep='\t', index=False)
    meta.to_csv(os.path.join(outdir, 'sample_metadata.tsv'), sep='\t', index=False)
    sizes.to_csv(os.path.join(outdir, 'chrom_sizes.tsv'), sep='\t', index=False)
    pd.DataFrame(truth).to_csv(os.path.join(outdir, 'truth.tsv'), sep='\t', index=False)
    print(f'benchmark cohort → {outdir} ({N_SAMPLES} samples, {len(truth)} injected CNVs)')


def _reciprocal_overlap(a, b) -> float:
    ov = max(0, min(a[1], b[1]) - max(a[0], b[0]))
    if ov <= 0:
        return 0.0
    return min(ov / max(a[1] - a[0], 1), ov / max(b[1] - b[0], 1))


def evaluate(seg: pd.DataFrame, truth: pd.DataFrame, min_ro: float = 0.3,
             confidences: Tuple[str, ...] = ('High', 'LowConfidence', 'ReviewRequired')) -> Dict:
    """Match calls↔truth by reciprocal overlap + type. Returns sens/precision/FDR/F1."""
    calls = seg[seg['cnv_type'].isin(['DEL', 'DUP'])].copy()
    if 'confidence' in calls.columns:
        calls = calls[calls['confidence'].isin(confidences)]
    matched_truth, matched_call = set(), set()
    for ti, t in truth.iterrows():
        for ci, c in calls.iterrows():
            if ci in matched_call or c['sample_id'] != t['sample_id'] or c['chrom'] != t['chrom']:
                continue
            if c['cnv_type'] != t['cnv_type']:
                continue
            if _reciprocal_overlap((t['start'], t['end']), (c['start'], c['end'])) >= min_ro:
                matched_truth.add(ti); matched_call.add(ci)
                break
    tp = len(matched_truth)
    fn = len(truth) - tp
    fp = len(calls) - len(matched_call)
    sens = tp / max(len(truth), 1)
    prec = tp / max(tp + fp, 1)
    fdr = fp / max(tp + fp, 1)
    f1 = 2 * sens * prec / max(sens + prec, 1e-9)
    return {'truth': len(truth), 'calls': len(calls), 'TP': tp, 'FP': fp, 'FN': fn,
            'sensitivity': round(sens, 3), 'precision': round(prec, 3),
            'FDR': round(fdr, 3), 'F1': round(f1, 3)}


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    b = sub.add_parser('build'); b.add_argument('--out', required=True)
    b.add_argument('--n-events', type=int, default=40); b.add_argument('--seed', type=int, default=1)
    b.add_argument('--n-latent', type=int, default=0)
    b.add_argument('--latent-strength', type=float, default=0.0)
    e = sub.add_parser('eval'); e.add_argument('--segments', required=True)
    e.add_argument('--truth', required=True); e.add_argument('--min-ro', type=float, default=0.3)
    args = ap.parse_args()
    if args.cmd == 'build':
        build(args.out, n_events=args.n_events, seed=args.seed,
              n_latent=args.n_latent, latent_strength=args.latent_strength)
    else:
        seg = pd.read_csv(args.segments, sep='\t')
        truth = pd.read_csv(args.truth, sep='\t')
        m = evaluate(seg, truth, min_ro=args.min_ro)
        print('  '.join(f'{k}={v}' for k, v in m.items()))


if __name__ == '__main__':
    main()
