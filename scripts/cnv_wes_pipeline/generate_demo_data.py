#!/usr/bin/env python3
"""Generate a toy WES read-count cohort for cnv_wes_pipeline, with a known
heterozygous DELETION (CN1) and DUPLICATION (CN3) injected so the unit tests
have a ground truth to recover.
"""
from __future__ import annotations
import argparse
import os

import numpy as np
import pandas as pd

DEMO_SEED = 42

CHROMS = {'chr7': 159_345_973, 'chr16': 90_338_345, 'chrX': 156_040_895}
N_SAMPLES = 30
TARGETS_PER_CHR = 120

# Injected events (1-based genomic windows, 0-indexed target slice).
DEL_SAMPLE, DEL_CHR, DEL_SLICE = 'S001', 'chr7', slice(40, 60)   # CN1 het deletion
DUP_SAMPLE, DUP_CHR, DUP_SLICE = 'S002', 'chr16', slice(30, 55)  # CN3 duplication


def build(outdir: str, seed: int = DEMO_SEED) -> None:
    os.makedirs(outdir, exist_ok=True)
    # Reseed locally so every build() call is identical regardless of how many
    # times it has been called this session (a module-global RNG would drift).
    RNG = np.random.default_rng(seed)

    # ── targets ──
    ann_rows, target_meta = [], {}
    for chrom, size in CHROMS.items():
        starts = np.linspace(1_000_000, size - 1_000_000, TARGETS_PER_CHR).astype(int)
        for k, st in enumerate(starts):
            tid = f'{chrom}_t{k}'
            gc = float(np.clip(RNG.normal(0.45, 0.07), 0.2, 0.8))
            mapp = float(np.clip(RNG.normal(0.97, 0.04), 0.5, 1.0))
            length = int(RNG.integers(80, 220))
            ann_rows.append({'chrom': chrom, 'start': int(st), 'end': int(st + length),
                             'target_id': tid, 'gc': round(gc, 3),
                             'mappability': round(mapp, 3), 'exon_length': length})
            target_meta[tid] = (chrom, int(st), int(st + length), gc)
    ann = pd.DataFrame(ann_rows)

    # ── samples ──
    meta = pd.DataFrame({
        'sample_id': [f'S{i:03d}' for i in range(1, N_SAMPLES + 1)],
        'batch': ['B1'] * N_SAMPLES,
        'sex': ['female' if i % 2 else 'male' for i in range(N_SAMPLES)],
        'affected_status': ['affected' if i < 3 else 'unaffected' for i in range(N_SAMPLES)],
    })

    # ── counts: baseline ~ capture efficiency × GC factor × Poisson noise ──
    base_eff = {tid: float(np.clip(RNG.normal(200, 40), 30, 400)) for tid in target_meta}
    rows = []
    for sid in meta['sample_id']:
        lib_factor = float(RNG.normal(1.0, 0.08))
        for tid, (chrom, st, en, gc) in target_meta.items():
            mu = base_eff[tid] * lib_factor * (1.0 - 0.4 * abs(gc - 0.45))
            cn_factor = 1.0
            # inject events
            ti = int(tid.split('_t')[1])
            if sid == DEL_SAMPLE and chrom == DEL_CHR and DEL_SLICE.start <= ti < DEL_SLICE.stop:
                cn_factor = 0.5   # CN1 het deletion
            if sid == DUP_SAMPLE and chrom == DUP_CHR and DUP_SLICE.start <= ti < DUP_SLICE.stop:
                cn_factor = 1.5   # CN3 duplication
            # chrX dosage by sex
            sex = meta.loc[meta['sample_id'] == sid, 'sex'].iloc[0]
            if chrom == 'chrX' and sex == 'male':
                cn_factor *= 0.5
            count = RNG.poisson(max(mu * cn_factor, 0.1))
            rows.append({'sample_id': sid, 'chrom': chrom, 'start': st, 'end': en,
                         'target_id': tid, 'gene': f'GENE_{tid}', 'raw_count': int(count)})
    counts = pd.DataFrame(rows)

    sizes = pd.DataFrame({'chrom': list(CHROMS), 'size': list(CHROMS.values())})

    counts.to_csv(os.path.join(outdir, 'counts.tsv'), sep='\t', index=False)
    ann.to_csv(os.path.join(outdir, 'target_annotation.tsv'), sep='\t', index=False)
    meta.to_csv(os.path.join(outdir, 'sample_metadata.tsv'), sep='\t', index=False)
    sizes.to_csv(os.path.join(outdir, 'chrom_sizes.tsv'), sep='\t', index=False)
    print(f'demo cohort → {outdir} '
          f'({len(counts)} count rows, {N_SAMPLES} samples; '
          f'CN1 del in {DEL_SAMPLE}/{DEL_CHR}, CN3 dup in {DUP_SAMPLE}/{DUP_CHR})')


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='demo')
    args = ap.parse_args()
    build(args.out)


if __name__ == '__main__':
    main()
