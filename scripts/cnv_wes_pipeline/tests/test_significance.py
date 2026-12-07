"""Per-sample-noise significance gate: weak calls in noisy samples are demoted
to HardFail (FP control) while strong real CNVs pass."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P


def _scored(rows, min_sig=P.MIN_SIGNIFICANCE):
    seg = P.call_cnvs(pd.DataFrame(rows))
    return P.score_segments(seg, pd.DataFrame({'sample_id': ['S'], 'batch': ['B1']}),
                            min_significance=min_sig)


def _row(**kw):
    base = dict(sample_id='S', chrom='chr3', start=1, end=999, sex='male',
                n_targets=10, mad_log2_ratio=0.05, low_map_frac=0.0, low_depth_frac=0.0,
                high_cv_frac=0.0, segdup_frac=0.0, polymorphic_frac=0.0,
                clinical_rescue=False, sample_noise=0.1)
    base.update(kw)
    return base


def test_strong_call_passes_significance():
    # |log2|=1, n=15, noise=0.1 → z = 1·√15/0.1 ≈ 38 ≫ 4
    out = _scored([_row(median_log2_ratio=-1.0, n_targets=15, sample_noise=0.1)])
    assert out.iloc[0]['significance'] > P.MIN_SIGNIFICANCE
    assert out.iloc[0]['confidence'] == 'High'


def test_weak_call_in_noisy_sample_hardfails():
    # |log2|=0.4, n=4, high noise 0.35 → z = 0.4·2/0.35 ≈ 2.3 < 4 → HardFail
    out = _scored([_row(median_log2_ratio=-0.4, n_targets=4, sample_noise=0.35)])
    assert out.iloc[0]['significance'] < P.MIN_SIGNIFICANCE
    assert out.iloc[0]['confidence'] == 'HardFail'
    assert 'low_significance' in out.iloc[0]['filter_reason']


def test_same_call_clean_sample_survives():
    # identical shift but low noise (clean sample) → z high → not failed by significance
    out = _scored([_row(median_log2_ratio=-0.4, n_targets=8, sample_noise=0.05)])
    assert out.iloc[0]['significance'] > P.MIN_SIGNIFICANCE
    assert 'low_significance' not in str(out.iloc[0]['filter_reason'])


def test_threshold_is_configurable():
    rows = [_row(median_log2_ratio=-0.6, n_targets=9, sample_noise=0.2)]   # z ≈ 9.0
    assert _scored(rows, min_sig=4.0).iloc[0]['confidence'] == 'High'
    assert _scored(rows, min_sig=12.0).iloc[0]['confidence'] == 'HardFail'
