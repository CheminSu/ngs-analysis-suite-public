"""Regression tests for the six pipeline fixes:
1 singleton loud-fail + panel-of-normals, 2 type/cn_integer consistency,
3 female-chrY exclusion before segmentation, 4 sex-aware z-score guard,
5 weighted segment statistics, 6 low-map/low-depth pre-filter.
"""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_wes_pipeline as P
import generate_demo_data as D


# ── Fix 1: singleton fails loudly instead of emitting silent NaN ──
def test_singleton_raises():
    meta = pd.DataFrame({'sample_id': ['S001'], 'batch': ['B1'],
                         'sex': ['male'], 'affected_status': ['affected']})
    cnt = pd.DataFrame({'sample_id': ['S001'] * 4, 'chrom': ['chr7'] * 4,
                        'start': [1, 2, 3, 4], 'end': [2, 3, 4, 5],
                        'target_id': [f't{i}' for i in range(4)],
                        'gene': ['G'] * 4, 'raw_count': [100, 100, 50, 100]})
    cnt = P.normalize_counts(cnt)
    ref = P.build_reference(meta)
    with pytest.raises(ValueError, match='reference'):
        P.compute_log2_ratio(cnt, ref, meta, query_ids=frozenset(['S001']))


# ── Fix 1: a panel of normals enables a singleton run ──
def test_panel_enables_singleton(tmp_path):
    D.build(str(tmp_path))
    cnt = pd.read_csv(tmp_path / 'counts.tsv', sep='\t')
    meta = pd.read_csv(tmp_path / 'sample_metadata.tsv', sep='\t')
    panel = [s for s in meta.sample_id if s not in ('S001', 'S002')]
    cnt[cnt.sample_id == 'S001'].to_csv(tmp_path / 'q_c.tsv', sep='\t', index=False)
    meta[meta.sample_id == 'S001'].to_csv(tmp_path / 'q_m.tsv', sep='\t', index=False)
    cnt[cnt.sample_id.isin(panel)].to_csv(tmp_path / 'p_c.tsv', sep='\t', index=False)
    meta[meta.sample_id.isin(panel)].to_csv(tmp_path / 'p_m.tsv', sep='\t', index=False)
    _, seg = P.run(str(tmp_path / 'q_c.tsv'), str(tmp_path / 'target_annotation.tsv'),
                   str(tmp_path / 'q_m.tsv'), str(tmp_path / 'chrom_sizes.tsv'),
                   str(tmp_path / 'out'),
                   reference_counts=str(tmp_path / 'p_c.tsv'),
                   reference_metadata=str(tmp_path / 'p_m.tsv'))
    assert set(seg.sample_id.unique()) == {'S001'}          # panel never emitted
    dels = seg[(seg.chrom == 'chr7') & (seg.cnv_type == 'DEL')]
    assert len(dels) >= 1 and dels.iloc[0]['cn_integer'] == 1


# ── Fix 2: cnv_type and cn_integer never disagree near thresholds ──
def test_type_cn_consistency():
    seg = pd.DataFrame([
        {'sample_id': 'S', 'chrom': 'chr7', 'start': 1, 'end': 9, 'sex': 'male',
         'median_log2_ratio': -0.40, 'n_targets': 5},   # shallow DEL
        {'sample_id': 'S', 'chrom': 'chr7', 'start': 10, 'end': 19, 'sex': 'male',
         'median_log2_ratio': 0.26, 'n_targets': 5},    # shallow DUP
    ])
    out = P.call_cnvs(seg)
    assert (out.iloc[0]['cnv_type'] == 'DEL') and (out.iloc[0]['cn_integer'] <= 1)
    assert (out.iloc[1]['cnv_type'] == 'DUP') and (out.iloc[1]['cn_integer'] >= 3)


# ── Fix 3: female chrY is excluded before segmentation ──
def test_female_chry_excluded():
    meta = pd.DataFrame({'sample_id': ['F'], 'sex': ['female']})
    df = pd.DataFrame({
        'sample_id': ['F'] * 4, 'chrom': ['chrY'] * 4,
        'start': [10_000_000, 10_001_000, 10_002_000, 10_003_000],
        'end': [10_000_500, 10_001_500, 10_002_500, 10_003_500],
        'gene': ['Y'] * 4, 'log2_ratio_gc_corrected': [0.0, 0.0, 0.0, 0.0],
        'mappability': [0.99] * 4, 'mean_count': [50] * 4, 'weight': [1.0] * 4,
        'qc_flag': [''] * 4,
    })
    kept, excluded = P._prefilter_segmentation_targets(df, meta)
    assert kept.empty and len(excluded) == 4                  # routed to excluded, not segmented
    assert (excluded['exclusion_reason'].str.contains('baseline_excluded')).all()
    assert P.segment_log2_ratios(kept, meta).empty


# ── Fix 4: z-score is finite even when the reference is a flat plateau ──
def test_zscore_mad_floor_finite():
    n = 8
    cnt = pd.DataFrame({
        'sample_id': sum([[f'S{i}'] * 3 for i in range(n)], []),
        'chrom': ['chr1'] * (n * 3),
        'start': [1, 2, 3] * n, 'end': [2, 3, 4] * n,
        'target_id': ['t0', 't1', 't2'] * n, 'gene': ['G'] * (n * 3),
        'raw_count': [100, 100, 100] * n,   # perfectly flat → MAD 0 without a floor
    })
    meta = pd.DataFrame({'sample_id': [f'S{i}' for i in range(n)],
                         'batch': ['B1'] * n,
                         'sex': ['male'] * n, 'affected_status': ['unaffected'] * n})
    cnt = P.normalize_counts(cnt)
    ref = P.build_reference(meta)
    out = P.compute_log2_ratio(cnt, ref, meta)
    assert np.isfinite(out['z_score']).all()


# ── Fix 6: low-mappability targets are excluded-but-recorded (not silently dropped) ──
def test_prefilter_records_low_map():
    meta = pd.DataFrame({'sample_id': ['S'], 'sex': ['male']})
    df = pd.DataFrame({
        'sample_id': ['S'] * 6, 'chrom': ['chr1'] * 6,
        'start': list(range(6)), 'end': list(range(1, 7)),
        'gene': ['G', 'SMN1', 'G', 'G', 'G', 'G'],
        'log2_ratio_gc_corrected': [0.0] * 6,
        'mappability': [0.99, 0.3, 0.99, 0.2, 0.99, 0.99],   # two below 0.9
        'mean_count': [50] * 6, 'weight': [1.0] * 6, 'qc_flag': [''] * 6,
    })
    kept, excluded = P._prefilter_segmentation_targets(
        df, meta, rescue_genes=frozenset(P.CLINICAL_CNV_RESCUE_GENES))
    assert len(kept) == 4 and len(excluded) == 2
    assert (kept['mappability'] >= P.MAPPABILITY_EXCLUDE).all()
    # nothing is lost — the SMN1 exon is recorded AND flagged as a clinical rescue
    smn = excluded[excluded['gene'] == 'SMN1']
    assert len(smn) == 1 and bool(smn.iloc[0]['clinical_rescue']) is True


# ── Rajagopalan 2020 upgrade: scoring routes difficult regions correctly ──
def _scored(rows):
    seg = pd.DataFrame(rows)
    seg = P.call_cnvs(seg)
    return P.score_segments(seg, pd.DataFrame({'sample_id': ['S'], 'batch': ['B1']}))


def test_segdup_dominant_hardfails():
    out = _scored([{'sample_id': 'S', 'chrom': 'chr1', 'start': 1, 'end': 999, 'sex': 'male',
                    'median_log2_ratio': -1.0, 'n_targets': 8, 'mad_log2_ratio': 0.05,
                    'low_map_frac': 0.0, 'low_depth_frac': 0.0, 'high_cv_frac': 0.0,
                    'segdup_frac': 0.8, 'polymorphic_frac': 0.0, 'clinical_rescue': False}])
    assert out.iloc[0]['confidence'] == 'HardFail'
    assert 'segdup' in out.iloc[0]['region_flags']


def test_clinical_rescue_is_review_required_not_hardfail():
    # a rescue gene in a segdup region is surfaced for confirmation, NOT silently failed
    out = _scored([{'sample_id': 'S', 'chrom': 'chr5', 'start': 1, 'end': 999, 'sex': 'male',
                    'median_log2_ratio': -1.0, 'n_targets': 6, 'mad_log2_ratio': 0.05,
                    'low_map_frac': 1.0, 'low_depth_frac': 0.0, 'high_cv_frac': 0.0,
                    'segdup_frac': 0.9, 'polymorphic_frac': 0.0, 'clinical_rescue': True}])
    assert out.iloc[0]['confidence'] == 'ReviewRequired'
    assert bool(out.iloc[0]['needs_orthogonal_confirmation']) is True


def test_weak_single_exon_hardfails():
    out = _scored([{'sample_id': 'S', 'chrom': 'chr1', 'start': 1, 'end': 9, 'sex': 'male',
                    'median_log2_ratio': -0.40, 'n_targets': 1, 'mad_log2_ratio': 0.0,
                    'low_map_frac': 0.0, 'low_depth_frac': 0.0, 'high_cv_frac': 0.0,
                    'segdup_frac': 0.0, 'polymorphic_frac': 0.0, 'clinical_rescue': False}])
    # |log2|=0.40 < 0.5 single-exon DEL → not trustworthy
    assert out.iloc[0]['confidence'] == 'HardFail'
    assert 'weak_single_exon' in out.iloc[0]['filter_reason']


def test_rescue_gene_surfaced_end_to_end(tmp_path):
    # an SMN1 deletion in a low-mappability region must appear as ReviewRequired,
    # never silently dropped, with orthogonal confirmation advised
    import numpy as np
    rng = np.random.default_rng(7)
    CH, N = 'chr5', 40
    samp = [f'S{i:02d}' for i in range(10)]
    ann = []
    for k in range(N):
        st = 1_000_000 + k * 5000
        gene = 'SMN1' if 18 <= k < 24 else f'G{k}'
        mapp = 0.40 if 18 <= k < 24 else 0.98
        ann.append({'chrom': CH, 'start': st, 'end': st + 150, 'target_id': f't{k}',
                    'gc': 0.45, 'mappability': mapp, 'exon_length': 150})
    pd.DataFrame(ann).to_csv(tmp_path / 'ann.tsv', sep='\t', index=False)
    meta = pd.DataFrame({'sample_id': samp, 'batch': ['B1'] * 10,
                         'sex': ['male'] * 10, 'affected_status': ['unaffected'] * 10})
    meta.to_csv(tmp_path / 'meta.tsv', sep='\t', index=False)
    rows = []
    for sid in samp:
        for k in range(N):
            st = 1_000_000 + k * 5000
            gene = 'SMN1' if 18 <= k < 24 else f'G{k}'
            cn = 0.5 if (sid == 'S00' and 18 <= k < 24) else 1.0   # SMN1 del in proband
            rows.append({'sample_id': sid, 'chrom': CH, 'start': st, 'end': st + 150,
                         'target_id': f't{k}', 'gene': gene,
                         'raw_count': int(rng.poisson(max(200 * cn, 0.1)))})
    pd.DataFrame(rows).to_csv(tmp_path / 'counts.tsv', sep='\t', index=False)
    pd.DataFrame({'chrom': [CH], 'size': [1_000_000 + N * 5000 + 10000]}).to_csv(
        tmp_path / 'sizes.tsv', sep='\t', index=False)
    _, seg = P.run(str(tmp_path / 'counts.tsv'), str(tmp_path / 'ann.tsv'),
                   str(tmp_path / 'meta.tsv'), str(tmp_path / 'sizes.tsv'), str(tmp_path / 'out'))
    smn = seg[(seg.sample_id == 'S00') & (seg.gene_list == 'SMN1')]
    assert len(smn) == 1
    assert smn.iloc[0]['cnv_type'] == 'DEL'
    assert smn.iloc[0]['confidence'] == 'ReviewRequired'
    assert bool(smn.iloc[0]['needs_orthogonal_confirmation']) is True
    assert os.path.exists(tmp_path / 'out' / 'excluded_targets.tsv')
