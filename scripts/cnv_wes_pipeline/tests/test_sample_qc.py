"""検体レベル QC (ノイズ σ) と性染色体の同性参照ゲート (2026-09-05)。"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P


def _row(**kw):
    base = dict(sample_id='S', chrom='chr3', start=1, end=999, sex='female', n_targets=10, mad_log2_ratio=0.05,
                low_map_frac=0.0, low_depth_frac=0.0, high_cv_frac=0.0, segdup_frac=0.0, polymorphic_frac=0.0,
                clinical_rescue=False, sample_noise=0.1, median_log2_ratio=-1.0, n_ref_same_sex=5)
    base.update(kw)
    return base


def _scored(rows):
    seg = P.call_cnvs(pd.DataFrame(rows))
    return P.score_segments(seg, pd.DataFrame({'sample_id': ['S'], 'batch': ['B1']}))


def test_chrx_with_few_same_sex_refs_is_review_required():
    out = _scored([_row(chrom='chrX', median_log2_ratio=0.6, n_ref_same_sex=1)])
    assert out.iloc[0]['confidence'] == 'ReviewRequired'
    assert 'sex_reference<3' in out.iloc[0]['filter_reason'] and bool(out.iloc[0]['needs_orthogonal_confirmation'])


def test_chrx_weak_call_stays_lowconfidence_with_sex_note():
    out = _scored([_row(chrom='chrX', median_log2_ratio=0.6, n_ref_same_sex=1, n_targets=2)])
    assert out.iloc[0]['confidence'] == 'LowConfidence' and 'sex_reference<3' in out.iloc[0]['filter_reason']


def test_chrx_with_enough_refs_and_autosome_unaffected():
    out = _scored([_row(chrom='chrX', median_log2_ratio=0.6, n_ref_same_sex=3), _row(chrom='chr5', median_log2_ratio=-1.0, n_ref_same_sex=0)])
    assert list(out['confidence']) == ['High', 'High']


def test_sample_qc_fail_demotes_high_only():
    seg = pd.DataFrame([dict(sample_id='S', cnv_type='DEL', confidence='High', filter_reason='PASS', needs_orthogonal_confirmation=False),
                        dict(sample_id='S', cnv_type='DUP', confidence='LowConfidence', filter_reason='n_targets<3', needs_orthogonal_confirmation=False),
                        dict(sample_id='S', cnv_type='NEUTRAL', confidence='High', filter_reason='PASS', needs_orthogonal_confirmation=False),
                        dict(sample_id='T', cnv_type='DEL', confidence='High', filter_reason='PASS', needs_orthogonal_confirmation=False)])
    out = P.apply_sample_qc(seg, {'S': 0.26, 'T': 0.15})
    assert out.iloc[0]['confidence'] == 'ReviewRequired' and out.iloc[0]['filter_reason'].startswith('sample_qc_fail|FAIL(noise=0.260)')
    assert out.iloc[1]['confidence'] == 'LowConfidence' and out.iloc[2]['confidence'] == 'High'   # 非 CNV 行と LowConfidence は不変
    assert out.iloc[3]['confidence'] == 'High' and out.iloc[3]['sample_qc'].startswith('OK')
    warn = P.apply_sample_qc(seg, {'S': 0.21, 'T': 0.1})
    assert warn.iloc[0]['confidence'] == 'High' and warn.iloc[0]['sample_qc'].startswith('WARN')


def test_intermediate_cn_gate():
    seg = pd.DataFrame([
        dict(sample_id='S', cnv_type='DEL', confidence='High', filter_reason='PASS', median_log2_ratio=-0.44, n_targets=10, baf_supports_cnv=False, needs_orthogonal_confirmation=False),
        dict(sample_id='S', cnv_type='DEL', confidence='High', filter_reason='PASS', median_log2_ratio=-1.06, n_targets=24, baf_supports_cnv=False, needs_orthogonal_confirmation=False),
        dict(sample_id='S', cnv_type='DUP', confidence='High', filter_reason='PASS', median_log2_ratio=0.30, n_targets=12, baf_supports_cnv=True, needs_orthogonal_confirmation=False),
        dict(sample_id='S', cnv_type='DUP', confidence='High', filter_reason='PASS', median_log2_ratio=0.62, n_targets=21, baf_supports_cnv=True, needs_orthogonal_confirmation=False),
        dict(sample_id='S', cnv_type='DEL', confidence='High', filter_reason='PASS', median_log2_ratio=-0.45, n_targets=2, baf_supports_cnv=False, needs_orthogonal_confirmation=False),
        dict(sample_id='S', cnv_type='DUP', confidence='ReviewRequired', filter_reason='clinical_rescue_gene', median_log2_ratio=0.30, n_targets=8, baf_supports_cnv=False, needs_orthogonal_confirmation=True)])
    out = P.apply_intermediate_cn_gate(seg)
    assert out.iloc[0]['confidence'] == 'LowConfidence' and out.iloc[0]['filter_reason'].startswith('intermediate_cn(log2=-0.44')
    assert out.iloc[1]['confidence'] == 'High' and out.iloc[3]['confidence'] == 'High'          # 理論値整合は不変
    assert out.iloc[2]['confidence'] == 'ReviewRequired' and 'baf_supported(mosaic?)' in out.iloc[2]['filter_reason']
    assert out.iloc[4]['confidence'] == 'High'                                                   # 小区間は対象外
    assert out.iloc[5]['confidence'] == 'ReviewRequired' and out.iloc[5]['filter_reason'].endswith('mosaic_or_normalization_wave)')
