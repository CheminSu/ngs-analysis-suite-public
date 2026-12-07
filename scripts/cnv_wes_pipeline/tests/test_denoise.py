"""SVD/PCA denoising (CoNIFER/XHMM-style, CNV-signal-aware): must remove dense
systematic factors but never strip sparse CNV signal."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P


def _df(mat, targets, samples):
    rows = []
    for ti, t in enumerate(targets):
        for si, s in enumerate(samples):
            rows.append({'target_id': t, 'sample_id': s,
                         'log2_ratio_gc_corrected': float(mat[ti, si])})
    return pd.DataFrame(rows)


def test_denoise_clean_data_no_harm():
    rng = np.random.default_rng(0)
    nt, ns = 200, 30
    mat = rng.normal(0, 0.05, (nt, ns))          # pure noise, no shared structure
    targets = [f't{i}' for i in range(nt)]; samples = [f'S{j}' for j in range(ns)]
    out = P.svd_denoise(_df(mat, targets, samples))
    # nothing dense to remove → denoised ≈ original
    piv_in = mat
    piv_out = out.pivot_table(index='target_id', columns='sample_id',
                              values='log2_ratio_denoised').reindex(index=targets, columns=samples).to_numpy()
    assert np.allclose(piv_in, piv_out, atol=1e-6)


def test_denoise_removes_dense_factor_keeps_cnv():
    rng = np.random.default_rng(1)
    nt, ns = 200, 30
    targets = [f't{i}' for i in range(nt)]; samples = [f'S{j}' for j in range(ns)]
    noise = rng.normal(0, 0.03, (nt, ns))
    # dense systematic factor: every sample loads on it
    tw = rng.normal(0, 1, nt); load = rng.normal(0, 1, ns)
    systematic = 0.5 * np.outer(tw, load)
    mat = noise + systematic
    # a sparse CNV: sample 0 has a deletion block in targets 50-70
    mat[50:70, 0] += -1.0
    out = P.svd_denoise(_df(mat, targets, samples))
    piv_out = out.pivot_table(index='target_id', columns='sample_id',
                              values='log2_ratio_denoised').reindex(index=targets, columns=samples).to_numpy()
    # systematic variance is strongly reduced
    assert np.var(piv_out - noise) < np.var(mat - noise)
    # the CNV block in sample 0 survives (still clearly negative on average)
    assert piv_out[50:70, 0].mean() < -0.5


def test_denoise_forced_k():
    rng = np.random.default_rng(2)
    mat = rng.normal(0, 0.1, (50, 12))
    out = P.svd_denoise(_df(mat, [f't{i}' for i in range(50)], [f'S{j}' for j in range(12)]), k=2)
    assert 'log2_ratio_denoised' in out.columns
