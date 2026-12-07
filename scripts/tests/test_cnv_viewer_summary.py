"""cnv_freec_style_viewer.py: standalone cnv_segments.tsv / single_exon_check.tsv → ⓪Summary 用 meta と集計。"""
import importlib.util
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
spec = importlib.util.spec_from_file_location('viewer', os.path.join(ROOT, 'nextflow', 'bin', 'cnv_freec_style_viewer.py'))
V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)

SEG_HDR = ['sample_id', 'chrom', 'start', 'end', 'gene_list', 'n_targets', 'median_log2_ratio', 'cn_integer', 'cnv_type', 'quality_score',
           'significance', 'confidence', 'filter_reason', 'region_flags', 'dosage_genes', 'acmg_cnv_score', 'acmg_cnv_class',
           'baf_state', 'baf_supports_cnv', 'n_het', 'confirm_source', 'needs_orthogonal_confirmation', 'clinical_rescue']


def _seg(tmp_path):
    rows = [['S', 'chr1', 1000, 5000, '.;GENEA;GENEB', 6, -0.9, 1, 'DEL', 80, 6.1, 'High', 'PASS', '', 'GENEA', 0.9, 'Likely pathogenic', 'neutral', 'False', 3, 'XHMM', 'False', 'False'],
            ['S', 'chr2', 1000, 3000, 'GENEC', 3, 0.5, 3, 'DUP', 60, 4.5, 'ReviewRequired', 'clinical_rescue_gene|orthogonal_confirmation_advised', 'clinical_rescue_gene', '', 0, '', '', '', 0, '', 'True', 'True'],
            ['S', 'chr3', 1000, 2000, 'GENED', 2, 0.4, 3, 'DUP', 30, 3.0, 'LowConfidence', 'n_targets<3', '', '', 0, '', '', '', 0, '', 'False', 'False'],
            ['S', 'chr4', 1000, 9000, 'GENEE', 5, -0.2, 2, 'DEL', 10, 1.0, 'HardFail', 'low_significance', '', '', 0, '', '', '', 0, '', 'False', 'False'],
            ['S', 'chr5', 1000, 9000, 'GENEF', 5, 0.0, 2, 'NEUTRAL', 90, 0.0, 'High', 'PASS', '', '', 0, '', '', '', 0, '', 'False', 'False']]
    p = tmp_path / 'cnv_segments.tsv'
    p.write_text('\t'.join(SEG_HDR) + '\n' + '\n'.join('\t'.join(map(str, r)) for r in rows) + '\n')
    return str(p)


def test_read_segments_filters_and_meta(tmp_path):
    bands, meta = V.read_segments(_seg(tmp_path))
    got = {(c, s, e, t) for c in bands for (s, e, t, _) in bands[c]}
    assert got == {('chr1', 1000, 5000, 'DEL'), ('chr2', 1000, 3000, 'DUP'), ('chr3', 1000, 2000, 'DUP')}   # HardFail/NEUTRAL は除外
    m = meta[('chr1', 1000, 5000, 'DEL')]
    assert m['conf'] == 'High' and m['prio'] == 'P1' and m['acmg'] == 'LP' and m['dosage'] == 'GENEA'
    assert m['genes_full'] == 'GENEA;GENEB' and m['n_genes'] == 2 and m['kind'] == 'segment'
    assert meta[('chr2', 1000, 3000, 'DUP')]['rescue'] == 'True'
    b2, _ = V.read_segments(_seg(tmp_path), confidences=('High',))
    assert sum(len(v) for v in b2.values()) == 1


def test_single_exon_and_summary(tmp_path):
    p = tmp_path / 'single_exon_check.tsv'
    p.write_text('sample_id\tgene\tchrom\tstart\tend\tlog2\tsig_sample\tcohort_z\tn_cohort_same_dir\tdirection\tverdict\n'
                 'S\tGENE1\tchr18\t7010000\t7010140\t-0.428\t-2.15\t-4.16\t0\tDEL\tcandidate\n'
                 'S\tGENE1\tchr18\t7020000\t7020140\t0.374\t1.88\t1.5\t0\tDUP\tweak\n'
                 'S\tGENE1\tchr18\t7000000\t7000100\t0.05\t0.2\t0.1\t0\tDUP\tno_evidence\n')
    bands, meta = V.read_single_exon(str(p))
    assert len(bands['chr18']) == 2 and meta[('chr18', 7010000, 7010140, 'DEL')]['conf'] == 'SingleExon'
    regions = [dict(type='DEL', acmg='LP', m=dict(conf='High', kind='segment', dosage='GENEA', rescue='False')),
               dict(type='DUP', acmg='', m=dict(conf='ReviewRequired', kind='segment', dosage='', rescue='True')),
               dict(type='DEL', acmg='', m=dict(conf='SingleExon', kind='single_exon', verdict='candidate'))]
    cj = tmp_path / 'callability_summary.json'; cj.write_text('{"statement_ja": "評価可能 93%"}')
    sx = tmp_path / 'sex_check.tsv'; sx.write_text('sample\tdeclared\testimated\tstatus\nS\tfemale\tmale\tMISMATCH\n')
    S = V.build_summary('S', regions, str(cj), str(sx), npon=10)
    d = dict((k, v) for k, v in S['counts'])
    assert d['High DEL'] == 1 and d['ReviewRequired DUP'] == 1 and d['単一エクソン candidate'] == 1
    assert d['ACMG P/LP'] == 1 and d['dosage 感受性遺伝子を含む'] == 1 and d['臨床レスキュー遺伝子'] == 1
    assert S['callability'] == '評価可能 93%' and 'MISMATCH' in S['sex'] and S['npon'] == 10


def test_read_baf_and_downsample(tmp_path):
    p = tmp_path / 'baf.tsv'
    lines = ['sample_id\tchrom\tpos\tbaf'] + [f'S\tchr1\t{i * 100}\t{0.5 if i % 2 else 0.33}' for i in range(1, 1001)] + ['S\tchrZ\t5\t0.5', 'S\tchr2\t10\tNA']
    p.write_text('\n'.join(lines) + '\n')
    d = V.read_baf(str(p))
    assert len(d['chr1']) == 1000 and d['chr1'][0] == (100, 0.5) and 'chrZ' not in d and d['chr2'] == []
    d2 = V.read_baf(str(p), max_points=100)
    assert 90 <= len(d2['chr1']) <= 100
    assert V.read_baf(None)['chr1'] == []
