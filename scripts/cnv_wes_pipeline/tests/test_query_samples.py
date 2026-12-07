"""--query-samples: counts に同居する参照検体を panel 扱いにする (Nextflow 経路の PoN 混入修正, 2026-09-06)。"""
import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P


def _meta():
    return pd.DataFrame({'sample_id': ['099', 'PON1', 'PON2'], 'batch': ['PATIENT', 'PATIENT', 'PATIENT'],
                         'sex': ['male', 'male', 'female'], 'affected_status': ['affected', 'unknown', 'unknown']})


def test_split_query_panel_marks_others_as_panel():
    meta, q, panel = P.split_query_panel(_meta(), '099')
    assert q == frozenset({'099'}) and panel == frozenset({'PON1', 'PON2'})
    assert (meta.loc[meta.sample_id != '099', 'batch'] == '__PANEL__').all()
    assert (meta.loc[meta.sample_id != '099', 'affected_status'] == 'control').all()
    assert meta.loc[meta.sample_id == '099', 'batch'].iloc[0] == 'PATIENT'


def test_split_query_panel_none_keeps_all_as_query():
    meta, q, panel = P.split_query_panel(_meta(), None)
    assert q == frozenset({'099', 'PON1', 'PON2'}) and panel == frozenset()


def test_split_query_panel_unknown_sample_raises():
    with pytest.raises(ValueError):
        P.split_query_panel(_meta(), '999')
