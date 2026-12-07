"""捕捉キット / 参照 BED / PoN 整合点検 (cnv_bait_check.py) と ClinGen dosage 読み込み (2026-09-06)。"""
import json
import os
import shutil
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_bait_check as B  # noqa: E402
import cnv_annotate as A    # noqa: E402
import cnv_wes_pipeline as P  # noqa: E402


# ── 区間演算 ──
def test_merge_intersect_subtract_jaccard():
    a = [('chr1', 100, 200), ('chr1', 150, 300), ('chr2', 10, 20)]
    m = B.merge_intervals(a)
    assert m == [('chr1', 100, 300), ('chr2', 10, 20)]
    b = B.merge_intervals([('chr1', 250, 400)])
    assert B.intersect(m, b) == [('chr1', 250, 300)]
    assert B.subtract(m, b) == [('chr1', 100, 250), ('chr2', 10, 20)]
    assert abs(B.jaccard(m, m) - 1.0) < 1e-9
    assert B.jaccard(m, b) == pytest.approx(50 / (210 + 150 - 50))
    # pad は他キットの縁のリード漏れ対策
    assert B.merge_intervals([('chr1', 500, 600)], pad=100) == [('chr1', 400, 700)]


# ── 深度からのキット推定 (samtools を呼ばず depth_fn を差し替える) ──
def _kits():
    # small = big の部分集合 (Twist ⊂ Nanbyome の模型)、other = 別キット (固有領域が大きい)
    small = [('chr1', i * 10_000, i * 10_000 + 200) for i in range(300)]
    big = small + [('chr2', i * 10_000, i * 10_000 + 2_000) for i in range(400)]   # 固有 800 kb
    other = small[:100] + [('chr3', i * 10_000, i * 10_000 + 2_000) for i in range(400)]
    return {'small': small, 'big': big, 'other': other}


def _depth_fn_for(captured_chroms):
    """捕捉されている染色体の区間だけ深度 100、他は 2 (off-target)。"""
    def fn(iv, tag):
        if not iv:
            return float('nan'), 0, 0
        bp = sum(e - s for _, s, e in iv)
        cov = sum((e - s) * (100.0 if c in captured_chroms else 2.0) for c, s, e in iv)
        return cov / bp, len(iv), bp
    return fn


def test_infer_kit_subset_kit_when_only_shared_captured(tmp_path):
    kits = _kits()
    res = B.infer_kit('x.bam', kits, kits['small'], str(tmp_path), depth_fn=_depth_fn_for({'chr1'}))
    assert res['inferred_kit'] == 'small'
    verd = {r['kit']: r['verdict'] for r in res['kits']}
    assert verd['big'] == 'not_captured' and verd['other'] == 'not_captured'
    assert verd['small'] == 'captured'
    assert res['ratio_target_vs_shared'] == pytest.approx(1.0)


def test_infer_kit_superset_kit_when_exclusive_regions_captured(tmp_path):
    kits = _kits()
    res = B.infer_kit('x.bam', kits, kits['big'], str(tmp_path), depth_fn=_depth_fn_for({'chr1', 'chr2'}))
    assert res['inferred_kit'] == 'big'           # small も captured だが最大のキットを採る
    assert set(res['supported']) == {'small', 'big'}


def test_decide_pass_warn_fail():
    inf_ok = {'inferred_kit': 'twist', 'supported': ['twist'], 'ratio_target_vs_shared': 0.98}
    assert B.decide('twist', {'match_fraction': 1.0, 'n_target': 10, 'n_ref': 10, 'offset': 0}, inf_ok)[0] == 'PASS'
    st, msg = B.decide('twist', None, {'inferred_kit': 'nanbyome', 'supported': ['twist', 'nanbyome'], 'ratio_target_vs_shared': 0.98})
    assert st == 'FAIL' and 'キット不一致' in msg
    assert B.decide('twist', {'match_fraction': 0.93, 'n_target': 10, 'n_ref': 12, 'offset': 0}, inf_ok)[0] == 'FAIL'
    assert B.decide('twist', None, {'inferred_kit': 'unknown', 'supported': [], 'ratio_target_vs_shared': None})[0] == 'WARN'
    assert B.decide('custom', None, {'inferred_kit': 'unknown', 'supported': [], 'ratio_target_vs_shared': 0.95})[0] == 'PASS'
    assert B.decide('custom', None, {'inferred_kit': 'unknown', 'supported': [], 'ratio_target_vs_shared': 0.3})[0] == 'FAIL'


def test_pon_interval_match_handles_1based(tmp_path):
    target = [('chr1', 100, 200), ('chr1', 300, 400), ('chr2', 10, 20)]
    ref = tmp_path / 'ref.tsv'
    ref.write_text('chrom\tstart\tend\tS1\n' + ''.join(f'{c}\t{s + 1}\t{e}\t5\n' for c, s, e in target))
    r = B.pon_interval_match(target, str(ref))
    assert r['match_fraction'] == 1.0 and r['offset'] == 1
    ref2 = tmp_path / 'ref2.tsv'
    ref2.write_text('chrom\tstart\tend\tS1\nchr1\t100\t200\t5\nchr9\t1\t2\t5\n')
    assert B.pon_interval_match(target, str(ref2))['match_fraction'] == pytest.approx(1 / 3, abs=1e-3)


def test_run_end_to_end_with_stub_depth(tmp_path, monkeypatch):
    kits = _kits()
    paths = {}
    for k, iv in kits.items():
        p = tmp_path / f'{k}.bed'
        p.write_text(''.join(f'{c}\t{s}\t{e}\n' for c, s, e in iv))
        paths[k] = str(p)
    bam = tmp_path / 'x.bam'
    bam.write_bytes(b'')
    monkeypatch.setattr(B, 'mean_depth', lambda bam_, iv, wd, tag, *a, **k: _depth_fn_for({'chr1'})(iv, tag))
    res = B.run(str(bam), paths['small'], [f'{k}={p}' for k, p in paths.items()], str(tmp_path / 'out' / 'bait_check'), sample='T')
    assert res['status'] == 'PASS' and res['expected_kit'] == 'small' and res['inferred_kit'] == 'small'
    assert os.path.exists(tmp_path / 'out' / 'bait_check.json') and os.path.exists(tmp_path / 'out' / 'bait_check.tsv')
    tsv = pd.read_csv(tmp_path / 'out' / 'bait_check.tsv', sep='\t')
    assert set(tsv['kit']) == {'small', 'big', 'other'} and (tsv['status'] == 'PASS').all()
    # 不一致: target = other だが BAM は small の捕捉パターン
    res2 = B.run(str(bam), paths['other'], [f'{k}={p}' for k, p in paths.items()], str(tmp_path / 'out2' / 'bait_check'), sample='T')
    assert res2['status'] == 'FAIL' and res2['expected_kit'] == 'other' and res2['inferred_kit'] == 'small'


# ── パイプライン側のゲート ──
def test_apply_bait_check_demotes_high_on_fail():
    seg = pd.DataFrame([dict(sample_id='S', chrom='chr16', start=1, end=2, cnv_type='DEL', confidence='High',
                             filter_reason='PASS', needs_orthogonal_confirmation=False),
                        dict(sample_id='S', chrom='chr16', start=3, end=4, cnv_type='DEL', confidence='LowConfidence',
                             filter_reason='x', needs_orthogonal_confirmation=False)])
    out = P.apply_bait_check(seg, {'status': 'FAIL', 'expected_kit': 'twist', 'inferred_kit': 'nanbyome', 'message_ja': 'm'})
    assert list(out['confidence']) == ['ReviewRequired', 'LowConfidence']
    assert out.iloc[0]['filter_reason'].startswith('bait_bed_mismatch')
    assert out.iloc[0]['bait_check'].startswith('FAIL(')
    ok = P.apply_bait_check(seg, {'status': 'PASS', 'expected_kit': 'twist', 'inferred_kit': 'twist'})
    assert list(ok['confidence']) == ['High', 'LowConfidence'] and ok.iloc[0]['bait_check'].startswith('PASS(')
    assert P.apply_bait_check(seg, None) is seg


def test_load_bait_check(tmp_path):
    p = tmp_path / 'b.json'
    p.write_text(json.dumps({'status': 'WARN', 'expected_kit': 'twist', 'inferred_kit': 'unknown'}))
    assert P.load_bait_check(str(p))['status'] == 'WARN'
    assert P.load_bait_check(None) is None
    (tmp_path / 'bad.json').write_text('{')
    assert P.load_bait_check(str(tmp_path / 'bad.json')) is None


# ── ClinGen dosage ──
def _clingen(tmp_path):
    p = tmp_path / 'clingen.tsv'
    p.write_text('#ClinGen Dosage Sensitivity\n'
                 '#Gene Symbol\tGene ID\tcytoBand\tGenomic Location\tHaploinsufficiency Score\tHaploinsufficiency Description\t'
                 'HI PMID1\tHI PMID2\tHI PMID3\tHI PMID4\tHI PMID5\tHI PMID6\tTriplosensitivity Score\tTriplosensitivity Description\n'
                 'TSC2\t7249\t16p13.3\tchr16:2047466-2088714\t3\tSufficient evidence\t\t\t\t\t\t\t0\tNo evidence\n'
                 'LAMA1\t284217\t18p11.31\tchr18:6941743-7117813\t30\tAR phenotype\t\t\t\t\t\t\t0\tNo evidence\n'
                 'PMP22\t5376\t17p12\tchr17:15229777-15265326\t3\tSufficient\t\t\t\t\t\t\t3\tSufficient\n'
                 'GENE_Z\t1\t1p\tchr1:1-2\tNot yet evaluated\t\t\t\t\t\t\t\t2\tEmerging\n')
    return str(p)


def test_load_clingen_dosage(tmp_path):
    hi, ts = A.load_clingen_dosage(_clingen(tmp_path))
    assert hi == frozenset({'TSC2', 'PMP22'})     # LAMA1 (30=AR) と Not yet evaluated は除外
    assert ts == frozenset({'PMP22'})
    hi2, ts2 = A.load_clingen_dosage(_clingen(tmp_path), ts_min=2)
    assert ts2 == frozenset({'PMP22', 'GENE_Z'})
    assert A.load_clingen_dosage(None) == (frozenset(), frozenset())


def test_annotate_all_uses_clingen_for_tsc2(tmp_path):
    seg = pd.DataFrame([dict(sample_id='S', chrom='chr16', start=2_050_000, end=2_088_000, gene_list='TSC2;PKD1',
                             cnv_type='DEL', cn_integer=1, n_targets=46, median_log2_ratio=-0.99, mad_log2_ratio=0.05,
                             low_map_frac=0.0, segdup_frac=0.0, polymorphic_frac=0.0, region_flags='', batch_recurrence=0.0,
                             confidence='High', quality_score=90.0, significance=36.0)])
    spans = {'TSC2': ('chr16', 2_047_000, 2_089_000), 'PKD1': ('chr16', 2_088_000, 2_135_000)}
    base = A.annotate_all(seg.copy(), gene_spans=spans)
    assert base.iloc[0]['dosage_genes'] == ''            # 内蔵集合だけでは TSC2 は dosage 遺伝子にならない
    out = A.annotate_all(seg.copy(), gene_spans=spans, clingen_dosage=_clingen(tmp_path))
    assert 'TSC2' in out.iloc[0]['dosage_genes']
    assert out.iloc[0]['acmg_cnv_class'] in ('Pathogenic', 'Likely pathogenic')


@pytest.mark.skipif(shutil.which('bedtools') is None, reason='bedtools not installed')
def test_prep_assign_genes_from_bed(tmp_path):
    import prep_cnv_wes as PP
    counts = pd.DataFrame({'sample_id': ['S', 'S', 'S'], 'chrom': ['chr16', 'chr16', 'chr1'],
                           'start': [2_050_000, 2_060_000, 100], 'end': [2_050_200, 2_060_200, 300],
                           'target_id': ['chr16:2050000-2050200', 'chr16:2060000-2060200', 'chr1:100-300'],
                           'gene': ['.', '.', '.'], 'raw_count': [10, 10, 10]})
    gb = tmp_path / 'genes.bed'
    gb.write_text('chr16\t2040000\t2090000\tTSC2\nchr16\t2055000\t2065000\tTSC2-AS1\n')
    out = PP.assign_genes_from_bed(counts, str(gb))
    assert list(out['gene']) == ['TSC2', 'TSC2;TSC2-AS1', '.']
