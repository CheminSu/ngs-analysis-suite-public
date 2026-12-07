"""prep_cnv_wes: convert production read-count artefacts (ExomeDepth ref matrix +
proband multicov) into the four standalone TSVs, then run the pipeline on them."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import prep_cnv_wes as PREP
import cnv_wes_pipeline as P


def _make_inputs(tmp, n_panel=12, n_targets=80):
    rng = np.random.default_rng(0)
    chroms = ['chr7', 'chr16', 'chrX']
    rows = []
    for chrom in chroms:
        for k in range(n_targets):
            st = 1_000_000 + k * 5000
            rows.append((chrom, st, st + 150))
    iv = pd.DataFrame(rows, columns=['chromosome', 'start', 'end'])
    # shared per-target capture profile (same for panel AND proband — only the
    # deletion and sex dosage differ; library size handled by normalization)
    base = rng.integers(80, 300, len(iv)).astype(float)
    xmask = (iv['chromosome'] == 'chrX').to_numpy()
    for j in range(n_panel):
        vals = base * rng.normal(1.0, 0.08, len(iv))
        vals[xmask] *= 0.5                  # all-male panel (half chrX) for sex inference
        iv[f'S{j+1:03d}'] = rng.poisson(np.clip(vals, 1, None)).astype(int)
    iv.to_csv(tmp / 'ref.tsv', sep='\t', index=False)
    # proband multicov: SAME base profile, inject a chr7 deletion (targets 30-50)
    prob = []
    for i, (chrom, st, en) in enumerate(rows):
        k = (st - 1_000_000) // 5000
        mu = base[i]
        if chrom == 'chr7' and 30 <= k < 50:
            mu *= 0.5                       # CN1 deletion
        if chrom == 'chrX':
            mu *= 0.5                       # male proband
        cnt = int(rng.poisson(max(mu, 1)))
        prob.append((chrom, st, en, f'GENE_{chrom}_{k}', cnt))
    pd.DataFrame(prob).to_csv(tmp / 'proband.bed', sep='\t', index=False, header=False)
    pd.DataFrame(prob).iloc[:, :4].to_csv(tmp / 'target.bed', sep='\t', index=False, header=False)
    # fai
    pd.DataFrame({'c': ['chr7', 'chr16', 'chrX'], 's': [159_345_973, 90_338_345, 156_040_895],
                  'a': [0, 0, 0], 'b': [0, 0, 0], 'd': [0, 0, 0]}).to_csv(
        tmp / 'g.fai', sep='\t', index=False, header=False)
    return rows


def test_prep_builds_valid_inputs(tmp_path):
    _make_inputs(tmp_path)
    PREP.build(str(tmp_path / 'ref.tsv'), str(tmp_path / 'proband.bed'), 'PROBAND', 'male',
               str(tmp_path / 'target.bed'), str(tmp_path / 'g.fai'), None, str(tmp_path / 'inp'))
    inp = tmp_path / 'inp'
    for f, cols in [('counts.tsv', {'sample_id', 'chrom', 'start', 'end', 'target_id', 'gene', 'raw_count'}),
                    ('target_annotation.tsv', {'chrom', 'start', 'end', 'target_id', 'gc', 'mappability', 'exon_length'}),
                    ('sample_metadata.tsv', {'sample_id', 'batch', 'sex', 'affected_status'}),
                    ('chrom_sizes.tsv', {'chrom', 'size'})]:
        df = pd.read_csv(inp / f, sep='\t')
        assert cols <= set(df.columns), f'{f} missing cols'
    meta = pd.read_csv(inp / 'sample_metadata.tsv', sep='\t')
    assert (meta[meta.sample_id == 'PROBAND']['affected_status'] == 'affected').all()
    assert (meta[meta.sample_id == 'PROBAND']['sex'] == 'male').all()
    # panel sex inferred male (half chrX depth)
    assert (meta[meta.batch == 'PANEL']['sex'] == 'male').mean() > 0.8


def test_prep_then_pipeline_recovers_deletion(tmp_path):
    _make_inputs(tmp_path)
    PREP.build(str(tmp_path / 'ref.tsv'), str(tmp_path / 'proband.bed'), 'PROBAND', 'male',
               str(tmp_path / 'target.bed'), str(tmp_path / 'g.fai'), None, str(tmp_path / 'inp'))
    inp = tmp_path / 'inp'
    _, seg = P.run(str(inp / 'counts.tsv'), str(inp / 'target_annotation.tsv'),
                   str(inp / 'sample_metadata.tsv'), str(inp / 'chrom_sizes.tsv'),
                   str(tmp_path / 'out'))
    dels = seg[(seg.sample_id == 'PROBAND') & (seg.chrom == 'chr7') & (seg.cnv_type == 'DEL')]
    assert len(dels) >= 1 and dels.iloc[0]['cn_integer'] == 1
    # male chrX must not be a false deletion (sex-matched reference)
    assert len(seg[(seg.chrom == 'chrX') & (seg.cnv_type.isin(['DEL', 'DUP']))]) == 0


def test_merge_targets_collapses_probe_clusters():
    """1bp プローブ 20 個が 300bp に密集 → gap<=50 で 1 ビンに統合、カウントは合計 (2026-09-05)."""
    rows = []
    for i in range(20):
        st = 5_000_000 + i * 15
        rows.append(('S1', 'chr10', st, st + 1, f'chr10_{st}_{st+1}', 'PTEN', 5))
    rows.append(('S1', 'chr10', 6_000_000, 6_000_150, 'chr10_6000000_6000150', 'PTEN', 100))
    rows.append(('S1', 'chr10', 7_000_000, 7_000_005, 'chr10_7000000_7000005', 'X', 3))   # 5bp 単独 → 除外
    counts = pd.DataFrame(rows, columns=['sample_id', 'chrom', 'start', 'end', 'target_id', 'gene', 'raw_count'])
    out, ann, st = PREP.merge_targets(counts, {}, merge_gap=50, min_size=10)
    assert st['targets_in'] == 22 and st['bins_out'] == 2 and st['dropped_small'] == 1
    clus = out[out['start'] == 5_000_000].iloc[0]
    assert clus['end'] == 5_000_000 + 19 * 15 + 1 and clus['raw_count'] == 100 and clus['gene'] == 'PTEN'
    assert int(ann[ann['start'] == 5_000_000]['exon_length'].iloc[0]) == 20


def test_same_individual_by_name_numeric_tail():
    """099 と Twist PoN の PON_099 (同じライブラリ) を同一人物とみなす (2026-09-07)。"""
    assert PREP.same_individual_by_name('099', 'PON_099')
    assert not PREP.same_individual_by_name('099', 'PON_012')
    assert not PREP.same_individual_by_name('099', 'CTRL_S1')
    assert PREP.same_individual_by_name('FAM01', 'FAM01Fa')
