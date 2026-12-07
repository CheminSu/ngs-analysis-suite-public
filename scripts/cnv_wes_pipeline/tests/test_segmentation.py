"""Segmentation + end-to-end integration: the CBS-style splitter must find a
step, and the full pipeline must recover the injected CN1 deletion and CN3
duplication from the demo cohort."""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P
import generate_demo_data as D


def test_cbs_split_finds_step():
    # flat 0, then a clear deletion step, then flat 0
    vals = np.concatenate([np.zeros(20), np.full(20, -1.0), np.zeros(20)])
    breaks = P._cbs_split(vals, threshold=3.0, min_seg=3)
    assert any(15 <= b <= 25 for b in breaks)   # break near index 20
    assert any(35 <= b <= 45 for b in breaks)   # break near index 40


def test_cbs_no_split_on_flat():
    vals = np.random.default_rng(0).normal(0, 0.05, 60)
    breaks = P._cbs_split(vals, threshold=3.0, min_seg=3)
    assert len(breaks) == 0


def test_merge_close_segments_via_pipeline(tmp_path):
    D.build(str(tmp_path))
    bins, seg = P.run(str(tmp_path / 'counts.tsv'), str(tmp_path / 'target_annotation.tsv'),
                      str(tmp_path / 'sample_metadata.tsv'), str(tmp_path / 'chrom_sizes.tsv'),
                      str(tmp_path / 'out'))
    # injected CN1 deletion in S001/chr7
    dels = seg[(seg.sample_id == 'S001') & (seg.chrom == 'chr7') & (seg.cnv_type == 'DEL')]
    assert len(dels) >= 1
    assert dels.iloc[0]['cn_integer'] == 1
    assert dels.iloc[0]['confidence'] == 'High'
    # injected CN3 duplication in S002/chr16
    dups = seg[(seg.sample_id == 'S002') & (seg.chrom == 'chr16') & (seg.cnv_type == 'DUP')]
    assert len(dups) >= 1
    assert dups.iloc[0]['cn_integer'] == 3
    assert dups.iloc[0]['confidence'] == 'High'


def test_no_chrX_false_positive_in_males(tmp_path):
    D.build(str(tmp_path))
    _, seg = P.run(str(tmp_path / 'counts.tsv'), str(tmp_path / 'target_annotation.tsv'),
                   str(tmp_path / 'sample_metadata.tsv'), str(tmp_path / 'chrom_sizes.tsv'),
                   str(tmp_path / 'out'))
    # sex-matched reference must NOT call male chrX as a deletion
    chrx = seg[(seg.chrom == 'chrX') & (seg.cnv_type.isin(['DEL', 'DUP']))]
    assert len(chrx) == 0
