"""Tests for the annotation/classification/confirmation layer (cnv_annotate):
ACMG/ClinGen scoring, external score ingestion, BAF support, in-silico
confirmation (in-house + external), and intragenic homozygous duplications."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cnv_annotate as A
import cnv_wes_pipeline as P


def _seg(**kw):
    base = dict(sample_id='S', chrom='chr17', start=29_400_000, end=29_600_000,
                gene_list='NF1', cnv_type='DEL', cn_integer=1, n_targets=20,
                median_log2_ratio=-1.0, mad_log2_ratio=0.05, low_map_frac=0.0,
                segdup_frac=0.0, polymorphic_frac=0.0, region_flags='', batch_recurrence=0.0)
    base.update(kw)
    return pd.DataFrame([base])


# ── 1. ACMG/ClinGen classification ──
def test_acmg_hi_gene_loss_pathogenic():
    out = A.acmg_cnv_classify(_seg(gene_list='NF1', cnv_type='DEL'))
    assert out.iloc[0]['acmg_cnv_class'] in ('Pathogenic', 'Likely pathogenic')
    assert 'NF1' in out.iloc[0]['dosage_genes']


def test_acmg_non_dosage_gene_is_vus():
    out = A.acmg_cnv_classify(_seg(gene_list='GENE_X', cnv_type='DEL'))
    assert out.iloc[0]['acmg_cnv_class'] == 'VUS'


def test_acmg_segdup_pushes_benign():
    out = A.acmg_cnv_classify(_seg(gene_list='GENE_X', cnv_type='DEL', segdup_frac=0.9))
    assert out.iloc[0]['acmg_cnv_score'] < 0


def test_strvctvre_raises_acmg():
    seg = A.annotate_external_scores(_seg(gene_list='GENE_X'),
                                     strvctvre={'chr17': [(29_400_000, 29_600_000, 0.92)]})
    assert abs(seg.iloc[0]['strvctvre'] - 0.92) < 1e-9
    out = A.acmg_cnv_classify(seg)
    assert out.iloc[0]['acmg_cnv_score'] > 0


# ── 2. BAF integration ──
def test_baf_supports_deletion():
    # a real DEL → het dropout inside the segment
    baf = pd.DataFrame({'sample_id': ['S'] * 6, 'chrom': ['chr17'] * 6,
                        'pos': [29_410_000, 29_420_000, 29_430_000, 29_440_000, 29_450_000, 29_460_000],
                        'baf': [0.02, 0.98, 0.0, 1.0, 0.97, 0.03]})   # all homozygous → het loss
    out = A.annotate_baf(_seg(cnv_type='DEL'), baf)
    assert out.iloc[0]['baf_state'] == 'DEL_supported'
    assert bool(out.iloc[0]['baf_supports_cnv']) is True


def test_baf_detects_cnn_loh():
    # neutral depth but het dropout over a block → copy-neutral LOH
    baf = pd.DataFrame({'sample_id': ['S'] * 12, 'chrom': ['chr17'] * 12,
                        'pos': list(range(29_410_000, 29_410_000 + 12 * 1000, 1000)),
                        'baf': [0.0, 1.0, 0.02, 0.98, 0.0, 1.0, 0.01, 0.99, 0.0, 1.0, 0.0, 1.0]})
    out = A.annotate_baf(_seg(cnv_type='NEUTRAL', median_log2_ratio=0.02), baf)
    assert out.iloc[0]['baf_state'] == 'CNN-LOH'


def test_baf_none_is_safe():
    out = A.annotate_baf(_seg(), None)
    assert out.iloc[0]['baf_state'] == 'NA'


# ── 3. In-silico confirmation ──
def test_insilico_inhouse_confirms_strong_call():
    out = A.confirm_calls(_seg(median_log2_ratio=-1.0, n_targets=20, mad_log2_ratio=0.03))
    assert out.iloc[0]['confirm_source'] == 'insilico'
    assert out.iloc[0]['confirm_prob'] > 0.5
    assert bool(out.iloc[0]['insilico_reject']) is False


def test_insilico_inhouse_rejects_weak_noisy_call():
    out = A.confirm_calls(_seg(median_log2_ratio=-0.36, n_targets=2, mad_log2_ratio=0.4,
                               low_map_frac=0.6, segdup_frac=0.6))
    assert bool(out.iloc[0]['insilico_reject']) is True


def test_external_verdict_overrides():
    ext = pd.DataFrame([{'sample_id': 'S', 'chrom': 'chr17',
                         'start': 29_400_000, 'end': 29_600_000, 'verdict': 'reject'}])
    out = A.confirm_calls(_seg(median_log2_ratio=-1.0, n_targets=20), external=ext)
    assert out.iloc[0]['confirm_source'] == 'external'
    assert bool(out.iloc[0]['insilico_reject']) is True


def test_baf_concordance_boosts_confirmation():
    no_baf = A.confirm_calls(_seg(median_log2_ratio=-0.4, n_targets=4, mad_log2_ratio=0.2))
    with_baf = A.confirm_calls(_seg(median_log2_ratio=-0.4, n_targets=4, mad_log2_ratio=0.2,
                                    baf_supports_cnv=True))
    assert with_baf.iloc[0]['confirm_prob'] > no_baf.iloc[0]['confirm_prob']


# ── 4. HMZDupFinder: intragenic homozygous duplication ──
def test_intragenic_hom_dup_flag():
    out = A.flag_intragenic_homozygous_dup(_seg(gene_list='NEB', cnv_type='DUP', cn_integer=4))
    assert bool(out.iloc[0]['intragenic_hom_dup']) is True
    out2 = A.flag_intragenic_homozygous_dup(_seg(gene_list='A;B', cnv_type='DUP', cn_integer=4))
    assert bool(out2.iloc[0]['intragenic_hom_dup']) is False   # multi-gene → not intragenic


# ── 5. End-to-end through run() with BAF + StrVCTVRE + verdicts ──
def test_annotate_end_to_end(tmp_path):
    import generate_demo_data as D
    D.build(str(tmp_path))
    # StrVCTVRE score over the injected chr7 deletion window
    (tmp_path / 'strv.bed').write_text('chr7\t50000000\t85000000\t0.95\n')
    # external verdict rejecting the chr16 duplication
    (tmp_path / 'verdicts.tsv').write_text(
        'sample_id\tchrom\tstart\tend\tverdict\nS002\tchr16\t20000000\t45000000\treject\n')
    _, seg = P.run(str(tmp_path / 'counts.tsv'), str(tmp_path / 'target_annotation.tsv'),
                   str(tmp_path / 'sample_metadata.tsv'), str(tmp_path / 'chrom_sizes.tsv'),
                   str(tmp_path / 'out'),
                   strvctvre_bed=str(tmp_path / 'strv.bed'),
                   verdicts_path=str(tmp_path / 'verdicts.tsv'))
    d = seg[(seg.sample_id == 'S001') & (seg.cnv_type == 'DEL')].iloc[0]
    assert d['strvctvre'] >= 0.9 and d['confirm_source'] == 'insilico'
    u = seg[(seg.sample_id == 'S002') & (seg.cnv_type == 'DUP')].iloc[0]
    assert u['confirm_source'] == 'external' and bool(u['insilico_reject']) is True


def test_acmg_partial_hi_gene_probe_only_is_vus():
    """1bp SNP プローブ数個だけの極小 DEL は HI 遺伝子内でも点を与えない (2026-09-05)."""
    seg = _seg(gene_list='PTEN', cnv_type='DEL', chrom='chr10')
    seg['start'] = 87863620; seg['end'] = 87863686; seg['n_targets'] = 17
    spans = {'PTEN': ('chr10', 87863000, 87971930)}
    out = A.acmg_cnv_classify(seg, gene_spans=spans)
    assert out.iloc[0]['acmg_cnv_class'] == 'VUS'
    assert 'PTEN(probe-only)' in out.iloc[0]['dosage_genes']


def test_acmg_full_gene_containment_is_pathogenic():
    seg = _seg(gene_list='PTEN', cnv_type='DEL', chrom='chr10')
    seg['start'] = 87800000; seg['end'] = 88000000; seg['n_targets'] = 40
    spans = {'PTEN': ('chr10', 87863000, 87971930)}
    out = A.acmg_cnv_classify(seg, gene_spans=spans)
    assert out.iloc[0]['acmg_cnv_class'] == 'Pathogenic'
    assert out.iloc[0]['dosage_genes'] == 'PTEN'


def test_gene_spans_from_targets():
    tg = pd.DataFrame({'chrom': ['chr1', 'chr1', 'chr1'], 'start': [100, 500, 900],
                       'end': [200, 600, 1000], 'gene': ['A', 'A;B', 'B']})
    sp = A.gene_spans_from_targets(tg)
    assert sp['A'] == ('chr1', 100, 600) and sp['B'] == ('chr1', 500, 1000)


def test_baf_contradicts_deletion():
    """区間内に 0.5 中心の het SNP が多数残る DEL は DEL_contradicted (2026-09-05)."""
    n = 12
    baf = pd.DataFrame({'sample_id': ['S'] * n, 'chrom': ['chr17'] * n,
                        'pos': [29_400_000 + 10_000 * i for i in range(n)],
                        'baf': [0.48, 0.52, 0.5, 0.45, 0.55, 0.49, 0.51, 0.47, 0.53, 0.5, 0.46, 0.54]})
    out = A.annotate_baf(_seg(cnv_type='DEL'), baf)
    assert out.iloc[0]['baf_state'] == 'DEL_contradicted'
    assert bool(out.iloc[0]['baf_supports_cnv']) is False
