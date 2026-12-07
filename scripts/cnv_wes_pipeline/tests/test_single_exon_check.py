"""単一エクソン点検 (cnv_single_exon_check.py): CBS が拾えない 1 ターゲット外れ値を注目遺伝子に限って表にする。"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_single_exon_check as X


def _bins(sid, drops=None, qc=None):
    drops = drops or {}; qc = qc or {}
    rows = []
    for i in range(20):
        g = 'GENEA' if i < 10 else 'GENEB'
        rows.append(dict(sample_id=sid, chrom='chr1', start=1000 * i, end=1000 * i + 150, target_id=f't{i}', gene=g,
                         raw_count=100, expected_count=100.0, log2_ratio_denoised=drops.get(i, 0.02 * ((-1) ** i)),
                         z_score=0.0, weight=0.8, qc_flag=qc.get(i, '')))
    return pd.DataFrame(rows)


def test_candidate_detected_only_in_genes_of_interest():
    b = _bins('S', drops={5: -0.6, 15: -0.6})
    out, sigma = X.check(b, {'GENEA'}, None, None)
    assert set(out['gene']) == {'GENEA'} and len(out) == 10
    c = out[out['verdict'] == 'candidate']
    assert list(c['target_id']) == ['t5'] and c['direction'].iloc[0] == 'DEL'
    assert sigma > 0


def test_in_segment_and_flank_rules():
    b = _bins('S', drops={4: -0.5, 5: -0.6, 6: -0.5})        # 3 ターゲット連続 → 隣が静かでない
    seg = pd.DataFrame([dict(sample_id='S', chrom='chr1', start=4000, end=6150, cnv_type='DEL', confidence='High')])
    out, _ = X.check(b, {'GENEA'}, seg, None)
    assert (out.loc[out['target_id'].isin(['t4', 't5', 't6']), 'verdict'] == 'in_segment').all()
    out2, _ = X.check(b, {'GENEA'}, None, None)                # segment 無し → 隣接が動いているので candidate にしない
    assert 'candidate' not in set(out2['verdict'])


def test_cohort_recurrence_and_excluded():
    b = _bins('S', drops={5: -0.6}, qc={7: 'low_depth'})
    cohort = {f'C{k}': _bins(f'C{k}', drops={5: -0.6 if k == 0 else 0.0}) for k in range(4)}
    out, _ = X.check(b, {'GENEA'}, None, cohort)
    assert out.loc[out['target_id'] == 't5', 'verdict'].iloc[0] == 'recurrent_in_cohort'
    assert out.loc[out['target_id'] == 't5', 'n_cohort'].iloc[0] == 4
    assert out.loc[out['target_id'] == 't7', 'verdict'].iloc[0] == 'excluded'


def test_load_genes_bed_and_list(tmp_path):
    p = tmp_path / 'g.bed'
    p.write_text('#h\nchr1\t1\t2\tLAMA1;NAA15\nchr2\t1\t2\tPTEN\n')
    assert X.load_genes(str(p)) == {'LAMA1', 'NAA15', 'PTEN'}
    assert X.load_genes('FBN1,PTEN') == {'FBN1', 'PTEN'}
