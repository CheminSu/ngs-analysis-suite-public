"""Unit tests for cnv_refine.py (2026-standard CNV refinement logic)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import cnv_refine as cr  # noqa: E402


# ── A. copy-number re-estimation ────────────────────────────────────────────
def test_del_homozygous_from_cr_zero():
    cn, src, zyg = cr.reestimate_cn('DEL', '0', '-6.6', '0',
                                    median_cr=0.0, baseline=1.95, ploidy=2)
    assert (cn, zyg) == (0, 'hom') and src == 'CR'


def test_del_het_when_het_snps_present():
    # CR says 0 but heterozygous SNVs remain inside → cannot be homozygous
    cn, src, zyg = cr.reestimate_cn('DEL', '0', '-1.0', '8',
                                    median_cr=0.0, baseline=1.95, ploidy=2)
    assert cn == 1 and zyg == 'het'


def test_male_chrX_normal_is_no_loss():
    # male X (ploidy 1) at the X baseline is NOT a deletion
    cn, src, zyg = cr.reestimate_cn('DEL', '1', '', '0',
                                    median_cr=0.98, baseline=0.98, ploidy=1)
    assert cn == 1 and zyg == 'no_loss'


def test_dup_no_gain_by_depth():
    # called DUP but median CR ~2 → no real gain
    cn, src, zyg = cr.reestimate_cn('DUP', '3', '', '0',
                                    median_cr=1.95, baseline=1.95, ploidy=2)
    assert zyg == 'no_gain_by_depth' and cn == 2


def test_dup_real_gain_capped():
    cn, src, zyg = cr.reestimate_cn('DUP', '4', '', '0',
                                    median_cr=3.9, baseline=1.95, ploidy=2)
    assert cn == 4 and zyg == 'gain'
    # absurd CR is capped at 12 (artifact bins)
    cn2, _, _ = cr.reestimate_cn('DUP', '5', '', '0',
                                 median_cr=160.0, baseline=1.95, ploidy=2)
    assert cn2 == 12


def test_del_caller_fallback_without_cr():
    # no CR/log2 available, caller said 0 → keep hom but caller-sourced
    cn, src, zyg = cr.reestimate_cn('DEL', '0', '', '0')
    assert cn == 0 and src == 'caller'


# ── D. mappability ──────────────────────────────────────────────────────────
def test_mappability_flag_bands():
    assert cr.mappability_flag(0.1) == ('low_mappability_artifact', True)
    assert cr.mappability_flag(20) == ('low_mappability_suspect', False)
    assert cr.mappability_flag(60) == ('mappable', False)
    assert cr.mappability_flag('') == ('NA', False)


# ── B. down-tier ────────────────────────────────────────────────────────────
def test_artifact_with_disease_gene_is_indeterminate_not_benign():
    pri, reason = cr.downtier_priority(
        'P1_Pathogenic', 'ClassifyCNV=Pathogenic', 3, True,
        mappability_artifact=True, mean_mapq=0.4, n_morbid=3)
    assert pri == 'P3_VUS' and 'INDETERMINATE' in reason


def test_artifact_without_gene_is_benign():
    pri, reason = cr.downtier_priority(
        'P2_LikelyPathogenic', 'x', 2, False,
        mappability_artifact=True, mean_mapq=0.1)
    assert pri == 'P4_LikelyBenign' and 'low_mappability_artifact' in reason


def test_depth_refutes_call():
    pri, reason = cr.downtier_priority(
        'P2_LikelyPathogenic', 'x', 1, False, zygosity='no_gain_by_depth')
    assert pri == 'P4_LikelyBenign' and 'depth_refutes_call' in reason


def test_hard_region_downtier_unless_strong():
    # MHC, 2 callers, no dosage → down-tier
    pri, _ = cr.downtier_priority('P2_LikelyPathogenic', 'x', 2, False,
                                  hard_label='MHC')
    assert pri == 'P3_VUS'
    # MHC but 3 callers + dosage hit → kept
    pri2, _ = cr.downtier_priority('P1_Pathogenic', 'x', 3, True,
                                   hard_label='MHC')
    assert pri2 == 'P1_Pathogenic'


def test_single_caller_single_target_downtier():
    pri, reason = cr.downtier_priority('P2_LikelyPathogenic', 'x', 1, False,
                                       n_targets=1)
    assert pri == 'P3_VUS' and 'single_caller_single_target' in reason


def test_downtier_never_raises():
    pri, _ = cr.downtier_priority('P3_VUS', 'x', 1, False,
                                  mappability_artifact=False)
    assert pri == 'P3_VUS'


# ── is_hard_region ──────────────────────────────────────────────────────────
def test_mhc_detected():
    hit, label = cr.is_hard_region('chr6', 31000000, 31500000)
    assert hit and label == 'MHC'
    miss, _ = cr.is_hard_region('chr1', 1000000, 1001000)
    assert not miss


# ── C. confirmation method ──────────────────────────────────────────────────
def test_confirmation_method_by_size():
    assert 'CMA' in cr.confirmation_method('DEL', 6_000_000)
    assert cr.confirmation_method('DEL', 1_200_000) == 'CMA / targeted array'
    assert 'MLPA' in cr.confirmation_method('DEL', 30_000, n_targets=2)
