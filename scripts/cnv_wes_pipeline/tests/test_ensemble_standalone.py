"""cnv_ensemble_v2.py に standalone (cnv_wes_pipeline) と新規法 calls.bed を caller として加える (2026-09-06)。"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('cnv_ensemble_v2', os.path.join(HERE, '..', '..', 'cnv_ensemble_v2.py'))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)


def test_parse_standalone_filters_confidence_and_sample(tmp_path):
    p = tmp_path / 'seg.tsv'
    p.write_text('sample_id\tchrom\tstart\tend\tcnv_type\tcn_integer\tconfidence\tsignificance\n'
                 '099\tchr16\t1000000\t1070000\tDEL\t1\tHigh\t36.6\n'
                 '099\tchr1\t100\t50000\tDUP\t3\tLowConfidence\t4.1\n'
                 '099\tchr2\t100\t50000\tDEL\t1\tReviewRequired\t9.0\n'
                 'OTHER\tchr3\t100\t50000\tDEL\t1\tHigh\t20\n'
                 '099\tchr4\t100\t300\tDEL\t1\tHigh\t20\n')       # < min_size
    calls = E.parse_standalone(str(p), min_size=1000, sample_id='099')
    assert [(c['chrom'], c['svtype'], c['caller']) for c in calls] == [('chr16', 'DEL', 'standalone'), ('chr2', 'DEL', 'standalone')]
    assert calls[0]['score'] == 36.6 and calls[0]['cn'] == 1
    assert len(E.parse_standalone(str(p), 1000, '099', confidences=('High',))) == 1


def test_parse_extra_bed(tmp_path):
    p = tmp_path / 'calls.bed'
    p.write_text('chr16\t1000000\t1072000\tDEL\t099\t9.5\t46\nchr5\t1\t500\tDUP\t099\t5\t1\nchr7\t1\t9000\tINS\t099\t5\t1\n')
    calls = E.parse_extra_bed(str(p), 'offpeak', min_size=1000)
    assert len(calls) == 1 and calls[0]['caller'] == 'offpeak' and calls[0]['score'] == 9.5


def test_consensus_counts_standalone_as_caller():
    a = {'chrom': 'chr16', 'start': 1010379, 'end': 1070000, 'svtype': 'DEL', 'cn': 1, 'size': 60475, 'caller': 'ExomeDepth', 'pass': True, 'score': 100.0}
    b = {'chrom': 'chr16', 'start': 1000000, 'end': 1070000, 'svtype': 'DEL', 'cn': 1, 'size': 70854, 'caller': 'standalone', 'pass': True, 'score': 36.6}
    cons = E.build_consensus([a, b], min_callers=2, overlap_frac=0.5, rescue_dup_single=False)
    assert len(cons) == 1 and cons[0]['n_callers'] == 2 and 'standalone' in cons[0]['callers']


def test_parse_extra_bed_non_numeric_score(tmp_path):
    """DECoNT ('DEL') / ML-ExonCNV ('highly_reliable') の非数値 score 列で行を捨てない (2026-09-07)。"""
    import importlib.util, os
    spec = importlib.util.spec_from_file_location('ens', os.path.join(os.path.dirname(__file__), '..', '..', 'cnv_ensemble_v2.py'))
    ens = importlib.util.module_from_spec(spec); spec.loader.exec_module(ens)
    b = tmp_path / 'calls.bed'
    b.write_text('chr14\t19780322\t19936602\tDEL\t099\tDEL\t\nchr1\t24453407\t24460544\tDUP\t099\thighly_reliable\tNIPAL3\nchr2\t100\t5000\tDEL\t099\t0.7\t3\n')
    calls = ens.parse_extra_bed(str(b), 'decont')
    assert len(calls) == 3
    assert calls[0]['score'] == 0.0 and calls[1]['score'] == 1.0 and calls[2]['score'] == 0.7
    assert all(c['caller'] == 'decont' for c in calls)


def test_consensus_requires_standard_caller():
    """新規法だけの重なりは複数 caller 一致にしない (2026-09-07)。"""
    import importlib.util, os
    spec = importlib.util.spec_from_file_location('ens', os.path.join(os.path.dirname(__file__), '..', '..', 'cnv_ensemble_v2.py'))
    ens = importlib.util.module_from_spec(spec); spec.loader.exec_module(ens)
    mk = lambda caller, extra, t='DEL': {'chrom': 'chr1', 'start': 1000, 'end': 5000, 'svtype': t, 'cn': 1, 'size': 4000, 'caller': caller, 'pass': True, 'score': 1.0, 'extra': extra}
    c = ens.build_consensus([mk('ecole', True), mk('offpeak', True)], min_callers=2, rescue_dup_single=False)
    assert c == []
    c = ens.build_consensus([mk('ecole', True), mk('ExomeDepth', False)], min_callers=2, rescue_dup_single=False)
    assert len(c) == 1 and c[0]['n_callers'] == 2
    c = ens.build_consensus([mk('ecole', True), mk('offpeak', True)], min_callers=2, rescue_dup_single=False, extra_need_standard=False)
    assert len(c) == 1
