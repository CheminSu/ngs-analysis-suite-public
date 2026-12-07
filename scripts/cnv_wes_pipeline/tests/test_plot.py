"""Plot test: chromosome view writes a PNG; cumulative coordinates are correct."""
import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P


def test_cumulative_offsets_monotonic():
    sizes = pd.DataFrame({'chrom': ['chr1', 'chr2', 'chrX'],
                          'size': [1000, 2000, 500]})
    off, total = P._cumulative_offsets(sizes)
    assert off['chr1'] == 0
    assert off['chr2'] == 1000
    assert off['chrX'] == 3000
    assert total == 3500


def test_plot_writes_png(tmp_path):
    pytest.importorskip('matplotlib')
    sizes = pd.DataFrame({'chrom': ['chr1'], 'size': [1_000_000]})
    bins = pd.DataFrame({
        'sample_id': ['S'] * 5, 'chrom': ['chr1'] * 5,
        'start': [100, 200, 300, 400, 500], 'end': [150, 250, 350, 450, 550],
        'log2_ratio_raw': [0.0, -1.0, -1.0, 0.0, 0.0],
        'log2_ratio_gc_corrected': [0.0, -1.0, -1.0, 0.0, 0.0],
    })
    seg = pd.DataFrame([{'sample_id': 'S', 'chrom': 'chr1', 'start': 200, 'end': 350,
                         'cnv_type': 'DEL', 'median_log2_ratio': -1.0, 'confidence': 'High'}])
    out = P.plot_chromosome_view(bins, seg, sizes, 'S', str(tmp_path / 'S'))
    assert out is not None and os.path.exists(out) and os.path.getsize(out) > 1000
