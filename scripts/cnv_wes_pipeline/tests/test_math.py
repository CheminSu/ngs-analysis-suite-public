"""Unit tests for the CNV mathematics: copy-number conversion, sex-chromosome
baselines, and library-size normalization."""
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P


def _cn(log2, baseline=2):
    return baseline * (2.0 ** log2)


def test_log2_to_cn_diploid():
    assert round(_cn(0.0)) == 2
    assert round(_cn(-1.0)) == 1          # CN1 het deletion
    assert round(_cn(math.log2(3 / 2))) == 3   # CN3 duplication
    assert round(_cn(-2.0)) == 0          # ~homozygous deletion


def test_baseline_autosome():
    assert P.infer_baseline_copy_number('male', 'chr7', 1000, 2000) == 2
    assert P.infer_baseline_copy_number('female', 'chr16', 1000, 2000) == 2


def test_baseline_sex_chromosomes():
    # female chrX = 2, male chrX non-PAR = 1
    assert P.infer_baseline_copy_number('female', 'chrX', 50_000_000, 50_001_000) == 2
    assert P.infer_baseline_copy_number('male', 'chrX', 50_000_000, 50_001_000) == 1
    # male chrX PAR1 = 2
    assert P.infer_baseline_copy_number('male', 'chrX', 1_000_000, 1_001_000) == 2
    # chrY: male 1, female excluded
    assert P.infer_baseline_copy_number('male', 'chrY', 10_000_000, 10_001_000) == 1
    assert P.infer_baseline_copy_number('female', 'chrY', 10_000_000, 10_001_000) is None


def test_normalization_scales_to_median_library():
    cnt = pd.DataFrame({
        'sample_id': ['A', 'A', 'B', 'B'],
        'target_id': ['t1', 't2', 't1', 't2'],
        'raw_count': [100, 100, 50, 50],
    })
    out = P.normalize_counts(cnt)
    # B has half the library of A → its norm_count should be scaled up to match
    a = out[out.sample_id == 'A']['norm_count'].tolist()
    b = out[out.sample_id == 'B']['norm_count'].tolist()
    assert pytest.approx(a, rel=1e-6) == b  # equal after library-size normalization


def test_call_cnvs_types():
    seg = pd.DataFrame([
        {'sample_id': 'S', 'chrom': 'chr7', 'start': 1, 'end': 9, 'sex': 'male',
         'median_log2_ratio': -1.0, 'n_targets': 5},
        {'sample_id': 'S', 'chrom': 'chr7', 'start': 10, 'end': 19, 'sex': 'male',
         'median_log2_ratio': 0.58, 'n_targets': 5},
        {'sample_id': 'S', 'chrom': 'chr7', 'start': 20, 'end': 29, 'sex': 'male',
         'median_log2_ratio': 0.0, 'n_targets': 5},
    ])
    out = P.call_cnvs(seg)
    assert out.iloc[0]['cnv_type'] == 'DEL' and out.iloc[0]['cn_integer'] == 1
    assert out.iloc[1]['cnv_type'] == 'DUP' and out.iloc[1]['cn_integer'] == 3
    assert out.iloc[2]['cnv_type'] == 'NEUTRAL' and out.iloc[2]['cn_integer'] == 2
