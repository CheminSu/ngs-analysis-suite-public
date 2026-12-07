"""Tests for the ECOLE-style transformer caller (ecole_cnv) and its ingestion
into the pipeline. The key test proves the architecture actually LEARNS to call
a planted CNV from read-depth features."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ecole_cnv as E
import cnv_wes_pipeline as P


def _synth_bins(n_exons=128, del_block=(40, 62), dup_block=(80, 100)):
    """3 samples on chr1: S1 carries a DEL block, S2 a DUP block, S3 neutral."""
    rng = np.random.default_rng(0)
    rows, labels = [], {}
    for sid in ('S1', 'S2', 'S3'):
        for k in range(n_exons):
            st, en = 1000 + k * 100, 1000 + k * 100 + 80
            log2, z, cls = 0.0, 0.0, 0
            if sid == 'S1' and del_block[0] <= k < del_block[1]:
                log2, z, cls = -1.0, -5.0, 1
            elif sid == 'S2' and dup_block[0] <= k < dup_block[1]:
                log2, z, cls = 0.58, 5.0, 2
            log2 += rng.normal(0, 0.05); z += rng.normal(0, 0.3)
            rows.append({'sample_id': sid, 'chrom': 'chr1', 'start': st, 'end': en,
                         'target_id': f't{k}', 'gene': f'G{k}',
                         'log2_ratio_gc_corrected': log2, 'log2_ratio_raw': log2,
                         'z_score': z, 'weight': 0.9,
                         'norm_count': 200 * (2 ** log2)})
            labels[(sid, 'chr1', st, en)] = cls
    return pd.DataFrame(rows), labels


def test_ecole_learns_planted_cnv():
    pytest.importorskip('torch')
    bins, labels = _synth_bins()
    model, stats = E.train_ecole(bins, labels, epochs=80, seed=0)
    pred = E.predict_ecole(bins, model, stats)
    # per-exon accuracy on the (overfit) training set must be high → it learned
    truth = pred.apply(lambda r: labels[(r['sample_id'], 'chr1', int(r['start']), int(r['end']))], axis=1)
    pred_idx = pred['pred_class'].map({'neutral': 0, 'DEL': 1, 'DUP': 2})
    acc = float((truth.values == pred_idx.values).mean())
    assert acc >= 0.90, f'ECOLE failed to learn (acc={acc:.2f})'
    # the DEL block in S1 is recovered as DEL
    s1del = pred[(pred.sample_id == 'S1') & (pred.start >= 1000 + 40 * 100) & (pred.start < 1000 + 62 * 100)]
    assert (s1del['pred_class'] == 'DEL').mean() >= 0.8


def test_predictions_to_verdicts_merges_block():
    pred = pd.DataFrame([
        {'sample_id': 'S', 'chrom': 'chr1', 'start': 100, 'end': 150,
         'pred_class': 'DEL', 'p_del': 0.9, 'p_dup': 0.0, 'p_neutral': 0.1},
        {'sample_id': 'S', 'chrom': 'chr1', 'start': 200, 'end': 250,
         'pred_class': 'DEL', 'p_del': 0.8, 'p_dup': 0.0, 'p_neutral': 0.2},
        {'sample_id': 'S', 'chrom': 'chr1', 'start': 300, 'end': 350,
         'pred_class': 'neutral', 'p_del': 0.1, 'p_dup': 0.0, 'p_neutral': 0.9},
    ])
    v = E.predictions_to_verdicts(pred)
    assert len(v) == 1 and v.iloc[0]['cnv_type'] == 'DEL'
    assert v.iloc[0]['start'] == 100 and v.iloc[0]['end'] == 250
    assert v.iloc[0]['caller'] == 'ecole'


def test_load_ecole_calls_flexible_columns(tmp_path):
    f = tmp_path / 'ecole.tsv'
    f.write_text('Sample\tChr\tStart\tEnd\tprediction\nS1\t7\t1000\t2000\tdeletion\n')
    v = E.load_ecole_calls(str(f))
    assert v.iloc[0]['chrom'] == 'chr7' and v.iloc[0]['cnv_type'] == 'DEL'


def test_resolve_device_runs():
    pytest.importorskip('torch')
    dev = E.resolve_device()
    assert str(dev) in ('cpu', 'cuda', 'mps') or str(dev).startswith('cuda')


def test_pipeline_ingests_ecole_calls(tmp_path):
    import generate_demo_data as D
    D.build(str(tmp_path))
    # ECOLE confirms the chr7 deletion in S001 (verdict schema via the adapter)
    (tmp_path / 'ecole.tsv').write_text(
        'sample_id\tchrom\tstart\tend\tpred_class\nS001\tchr7\t50000000\t85000000\tDEL\n')
    _, seg = P.run(str(tmp_path / 'counts.tsv'), str(tmp_path / 'target_annotation.tsv'),
                   str(tmp_path / 'sample_metadata.tsv'), str(tmp_path / 'chrom_sizes.tsv'),
                   str(tmp_path / 'out'), ecole_calls_path=str(tmp_path / 'ecole.tsv'))
    d = seg[(seg.sample_id == 'S001') & (seg.cnv_type == 'DEL')].iloc[0]
    assert d['confirm_source'] == 'ecole'
