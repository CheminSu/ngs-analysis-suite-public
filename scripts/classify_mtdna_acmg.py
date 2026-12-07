#!/usr/bin/env python3
"""
classify_mtdna_acmg.py - McCormick 2020 ACMG/AMP mtDNA variant classification

Implements the ACMG/AMP standards and guidelines for mitochondrial DNA variant
interpretation as specified in:

  McCormick EM, Lott MT, Duber MP, et al. "Specifications of the ACMG/AMP
  standards and guidelines for mitochondrial DNA variant interpretation."
  Human Mutation. 2020;41(12):2028-2057. doi:10.1002/humu.24107

Input:  Annotated mtDNA VCF (bcftools annotate output with gnomAD mtDNA,
        MITOMAP, and APOGEE2 annotations)
Output: TSV with ACMG/AMP classification for each variant

Expected INFO fields (from bcftools annotate):
  gnomAD mtDNA: AF_hom, AF_het, AC_hom, AC_het, AN, vep
  MITOMAP:      MITOMAP_DISEASE, MITOMAP_STATUS
  APOGEE2:      APOGEE2_score, APOGEE2_class, APOGEE2_gene, APOGEE2_prob

Usage:
  python3 classify_mtdna_acmg.py INPUT.vcf.gz OUTPUT_classification.tsv [--min-af 0.01]
"""

import sys
import os
import argparse
import logging
from datetime import datetime

try:
    import pysam
except ImportError:
    print("ERROR: pysam is required. Install with: pip install pysam", file=sys.stderr)
    print("  Or activate conda env: conda activate vep115", file=sys.stderr)
    sys.exit(1)


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="[%(asctime)s] [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# mtDNA gene/region definitions (rCRS coordinates, NC_012920.1)
# ---------------------------------------------------------------------------

# Protein-coding genes on the mitochondrial genome
MT_PROTEIN_GENES = {
    "MT-ND1":  (3307, 4262),
    "MT-ND2":  (4470, 5511),
    "MT-CO1":  (5904, 7445),
    "MT-CO2":  (7586, 8269),
    "MT-ATP8": (8366, 8572),
    "MT-ATP6": (8527, 9207),
    "MT-CO3":  (9207, 9990),
    "MT-ND3":  (10059, 10404),
    "MT-ND4L": (10470, 10766),
    "MT-ND4":  (10760, 12137),
    "MT-ND5":  (12337, 14148),
    "MT-ND6":  (14149, 14673),
    "MT-CYB":  (14747, 15887),
}

# tRNA genes
MT_TRNA_GENES = {
    "MT-TF":  (577, 647),
    "MT-TV":  (1602, 1670),
    "MT-TL1": (3230, 3304),
    "MT-TI":  (4263, 4331),
    "MT-TQ":  (4329, 4400),
    "MT-TM":  (4402, 4469),
    "MT-TW":  (5512, 5579),
    "MT-TA":  (5587, 5655),
    "MT-TN":  (5657, 5729),
    "MT-TC":  (5761, 5826),
    "MT-TY":  (5826, 5891),
    "MT-TS1": (7445, 7516),
    "MT-TD":  (7518, 7585),
    "MT-TK":  (8295, 8364),
    "MT-TG":  (9991, 10058),
    "MT-TR":  (10405, 10469),
    "MT-TH":  (12138, 12206),
    "MT-TS2": (12207, 12265),
    "MT-TL2": (12266, 12336),
    "MT-TE":  (14674, 14742),
    "MT-TT":  (15888, 15953),
    "MT-TP":  (15956, 16023),
}

# rRNA genes
MT_RRNA_GENES = {
    "MT-RNR1": (648, 1601),   # 12S rRNA
    "MT-RNR2": (1671, 3229),  # 16S rRNA
}

# Established mtDNA disease genes (confirmed pathogenic variants known)
# These are genes where null variants (PVS1) carry strong pathogenic weight
ESTABLISHED_DISEASE_GENES = set(MT_PROTEIN_GENES.keys()) | set(MT_TRNA_GENES.keys()) | set(MT_RRNA_GENES.keys())

# Critical functional domains: tRNA stem regions, complex I/III/IV active sites
# For PM1: variant in a mutational hot spot or well-established functional domain
# tRNA anticodon positions and acceptor stems are particularly critical
MT_CRITICAL_TRNA_GENES = set(MT_TRNA_GENES.keys())

# Complex I subunit genes (most commonly mutated in mitochondrial disease)
MT_COMPLEX_I_GENES = {"MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6"}

# Complex III
MT_COMPLEX_III_GENES = {"MT-CYB"}

# Complex IV (cytochrome c oxidase)
MT_COMPLEX_IV_GENES = {"MT-CO1", "MT-CO2", "MT-CO3"}

# Complex V (ATP synthase)
MT_COMPLEX_V_GENES = {"MT-ATP6", "MT-ATP8"}

# All genes in critical domains (for PM1 criterion)
MT_CRITICAL_DOMAIN_GENES = (
    MT_CRITICAL_TRNA_GENES
    | MT_COMPLEX_I_GENES
    | MT_COMPLEX_III_GENES
    | MT_COMPLEX_IV_GENES
    | MT_COMPLEX_V_GENES
)


# ---------------------------------------------------------------------------
# VEP consequence severity mapping (for extracting from the gnomAD vep field)
# ---------------------------------------------------------------------------

# Consequence terms from VEP/Ensembl, ordered by severity
CONSEQUENCE_SEVERITY = {
    "transcript_ablation": 1,
    "splice_acceptor_variant": 2,
    "splice_donor_variant": 3,
    "stop_gained": 4,
    "frameshift_variant": 5,
    "stop_lost": 6,
    "start_lost": 7,
    "transcript_amplification": 8,
    "inframe_insertion": 9,
    "inframe_deletion": 10,
    "missense_variant": 11,
    "protein_altering_variant": 12,
    "splice_region_variant": 13,
    "splice_donor_5th_base_variant": 14,
    "splice_donor_region_variant": 15,
    "splice_polypyrimidine_tract_variant": 16,
    "incomplete_terminal_codon_variant": 17,
    "start_retained_variant": 18,
    "stop_retained_variant": 19,
    "synonymous_variant": 20,
    "coding_sequence_variant": 21,
    "mature_miRNA_variant": 22,
    "5_prime_UTR_variant": 23,
    "3_prime_UTR_variant": 24,
    "non_coding_transcript_exon_variant": 25,
    "intron_variant": 26,
    "NMD_transcript_variant": 27,
    "non_coding_transcript_variant": 28,
    "upstream_gene_variant": 29,
    "downstream_gene_variant": 30,
    "TFBS_ablation": 31,
    "TFBS_amplification": 32,
    "TF_binding_site_variant": 33,
    "regulatory_region_ablation": 34,
    "regulatory_region_amplification": 35,
    "feature_elongation": 36,
    "regulatory_region_variant": 37,
    "feature_truncation": 38,
    "intergenic_variant": 39,
}

# Null variant consequences (for PVS1)
NULL_CONSEQUENCES = {
    "stop_gained",
    "frameshift_variant",
    "start_lost",
    "stop_lost",
    "splice_acceptor_variant",
    "splice_donor_variant",
}

# Missense consequence
MISSENSE_CONSEQUENCES = {
    "missense_variant",
}

# Synonymous consequence
SYNONYMOUS_CONSEQUENCES = {
    "synonymous_variant",
    "stop_retained_variant",
    "start_retained_variant",
}


# ---------------------------------------------------------------------------
# Helper functions for extracting annotation values
# ---------------------------------------------------------------------------

def safe_float(value, default=None):
    """Safely convert a value to float, returning default on failure."""
    if value is None:
        return default
    try:
        return float(value)
    except (ValueError, TypeError):
        return default


def safe_int(value, default=None):
    """Safely convert a value to int, returning default on failure."""
    if value is None:
        return default
    try:
        return int(value)
    except (ValueError, TypeError):
        return default


def safe_str(value, default=""):
    """Safely convert to string, returning default for None/missing."""
    if value is None:
        return default
    s = str(value).strip()
    if s in (".", "", "None"):
        return default
    return s


def get_info_field(record, field, default=None):
    """
    Safely extract an INFO field from a pysam VariantRecord.
    Returns default if the field is not present or the value is missing.
    """
    try:
        val = record.info[field]
        # pysam may return tuples for multi-valued fields
        if isinstance(val, tuple):
            if len(val) == 1:
                return val[0]
            return val
        return val
    except (KeyError, TypeError):
        return default


def get_format_af(record, sample_idx=0):
    """
    Extract allele fraction (heteroplasmy level) from FORMAT/AF field.
    Mutect2 mitochondria-mode outputs AF in the FORMAT column.
    Returns float or None.
    """
    try:
        samples = list(record.samples.values())
        if sample_idx < len(samples):
            sample = samples[sample_idx]
            af_val = sample.get("AF", None)
            if af_val is not None:
                if isinstance(af_val, (list, tuple)):
                    return float(af_val[0]) if af_val else None
                return float(af_val)
    except (KeyError, TypeError, ValueError, IndexError):
        pass
    return None


def parse_vep_field(vep_str):
    """
    Parse the gnomAD VEP annotation string.

    The VEP field format from gnomAD mtDNA:
    Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|
    INTRON|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|
    Amino_acids|Codons|ALLELE_NUM|...

    Returns dict with parsed fields, or empty dict on failure.
    """
    if not vep_str:
        return {}

    # Handle tuple from pysam
    if isinstance(vep_str, (list, tuple)):
        # Take the first (most severe) annotation or iterate
        entries = list(vep_str)
    else:
        entries = [vep_str]

    best = {}
    best_severity = 999

    for entry in entries:
        parts = str(entry).split("|")
        if len(parts) < 7:
            continue

        consequence_str = parts[1] if len(parts) > 1 else ""
        consequences = consequence_str.split("&") if consequence_str else []

        # Determine severity of this annotation
        severity = min(
            (CONSEQUENCE_SEVERITY.get(c, 99) for c in consequences),
            default=99,
        )

        if severity < best_severity:
            best_severity = severity
            best = {
                "allele": parts[0] if len(parts) > 0 else "",
                "consequence": consequence_str,
                "impact": parts[2] if len(parts) > 2 else "",
                "symbol": parts[3] if len(parts) > 3 else "",
                "gene_id": parts[4] if len(parts) > 4 else "",
                "feature_type": parts[5] if len(parts) > 5 else "",
                "feature": parts[6] if len(parts) > 6 else "",
                "biotype": parts[7] if len(parts) > 7 else "",
                "hgvsc": parts[10] if len(parts) > 10 else "",
                "hgvsp": parts[11] if len(parts) > 11 else "",
                "amino_acids": parts[15] if len(parts) > 15 else "",
                "codons": parts[16] if len(parts) > 16 else "",
                "consequences": set(consequences),
            }

    return best


def determine_gene(pos, vep_info, apogee2_gene):
    """
    Determine the mitochondrial gene for a given position.
    Uses VEP annotation first, then APOGEE2 gene, then positional lookup.
    """
    # Try VEP symbol
    gene = vep_info.get("symbol", "")
    if gene and gene != ".":
        return gene

    # Try APOGEE2 gene
    if apogee2_gene and apogee2_gene != "." and apogee2_gene != "":
        return apogee2_gene

    # Positional lookup
    pos_int = int(pos)
    for gene_name, (start, end) in MT_PROTEIN_GENES.items():
        if start <= pos_int <= end:
            return gene_name
    for gene_name, (start, end) in MT_TRNA_GENES.items():
        if start <= pos_int <= end:
            return gene_name
    for gene_name, (start, end) in MT_RRNA_GENES.items():
        if start <= pos_int <= end:
            return gene_name

    # D-loop / control region
    if pos_int <= 576 or pos_int >= 16024:
        return "D-loop"

    return "intergenic"


def determine_consequence(vep_info, ref, alt):
    """
    Determine the most impactful consequence for the variant.
    Uses VEP data if available, otherwise infers from REF/ALT.
    """
    if vep_info and vep_info.get("consequence"):
        return vep_info["consequence"]

    # Fallback: simple inference
    if len(ref) != len(alt):
        if len(alt) > len(ref):
            return "inframe_insertion" if (len(alt) - len(ref)) % 3 == 0 else "frameshift_variant"
        else:
            return "inframe_deletion" if (len(ref) - len(alt)) % 3 == 0 else "frameshift_variant"

    if len(ref) == 1 and len(alt) == 1:
        return "SNV"

    return "unknown"


# ---------------------------------------------------------------------------
# ACMG/AMP criteria evaluation functions (adapted for mtDNA)
# ---------------------------------------------------------------------------

def evaluate_pvs1(consequence_set, gene):
    """
    PVS1 (Very Strong Pathogenic): Null variant in an established
    mitochondrial disease gene.

    For mtDNA: nonsense/frameshift in protein-coding genes with confirmed
    disease association. Note that mtDNA is polyploid, so heteroplasmy
    level matters for functional impact.
    """
    if not consequence_set:
        return False
    is_null = bool(consequence_set & NULL_CONSEQUENCES)
    is_disease_gene = gene in ESTABLISHED_DISEASE_GENES
    return is_null and is_disease_gene


def evaluate_ps1(mitomap_status, mitomap_disease):
    """
    PS1 (Strong Pathogenic): Same amino acid change as a previously
    established pathogenic variant.

    For mtDNA: We use MITOMAP confirmed pathogenic status as evidence
    that the exact variant has been established as pathogenic.
    This maps to PS1 when the exact same amino acid change is known pathogenic.
    """
    status = safe_str(mitomap_status).lower()
    disease = safe_str(mitomap_disease)
    # "Cfrm" or "Confirmed" = Confirmed pathogenic in MITOMAP
    if ("cfrm" in status or "confirmed" in status) and disease:
        return True
    return False


def evaluate_ps3(mitomap_status):
    """
    PS3 (Strong Pathogenic): Well-established in vitro or in vivo
    functional studies supportive of a damaging effect.

    For mtDNA: MITOMAP "Cfrm" or "Confirmed" status indicates confirmed by
    functional studies (cybrid studies, single-fiber studies, etc.).
    """
    status = safe_str(mitomap_status).lower()
    return "cfrm" in status or "confirmed" in status


def evaluate_pm1(gene, consequence_set):
    """
    PM1 (Moderate Pathogenic): Located in a mutational hot spot and/or
    critical and well-established functional domain.

    For mtDNA: tRNA genes (especially stem regions), Complex I/III/IV/V
    subunit genes, and rRNA genes are considered critical domains.
    Only applies to non-synonymous variants.
    """
    if not consequence_set:
        return False
    # Synonymous variants in these regions are not PM1
    if consequence_set & SYNONYMOUS_CONSEQUENCES and not (consequence_set - SYNONYMOUS_CONSEQUENCES):
        return False
    return gene in MT_CRITICAL_DOMAIN_GENES


def evaluate_pm2(ac_hom, ac_het):
    """
    PM2 (Moderate Pathogenic): Absent from controls (or at extremely
    low frequency if recessive).

    For mtDNA: Absent from gnomAD mtDNA population database.
    AC_hom = 0 AND AC_het = 0.
    """
    hom = safe_int(ac_hom, -1)
    het = safe_int(ac_het, -1)
    # If both are 0, variant is absent from gnomAD
    if hom == 0 and het == 0:
        return True
    # If data is unavailable (both -1), treat as unknown -> not met
    if hom == -1 and het == -1:
        return False
    return False


def evaluate_pm5(mitomap_status, mitomap_disease, consequence_set):
    """
    PM5 (Moderate Pathogenic): Novel missense change at an amino acid
    residue where a different missense change determined to be pathogenic
    has been seen before.

    For mtDNA: We approximate this as a missense variant at a position
    where MITOMAP reports a pathogenic variant (but not the exact same
    change -- that would be PS1). If MITOMAP_STATUS indicates "Reported"
    (not Confirmed) and the variant is missense, this may apply.

    Note: Without a full position-level pathogenic variant database, we
    use MITOMAP "Reported" status for missense as a proxy.
    """
    if not consequence_set or not (consequence_set & MISSENSE_CONSEQUENCES):
        return False
    status = safe_str(mitomap_status).lower()
    disease = safe_str(mitomap_disease)
    # A reported (not confirmed) pathogenic at this position suggests
    # another pathogenic missense may exist here
    if ("reported" in status or "report" in status) and disease:
        return True
    return False


def evaluate_pp3(apogee2_score, apogee2_class):
    """
    PP3 (Supporting Pathogenic): Multiple lines of computational evidence
    support a deleterious effect.

    For mtDNA: APOGEE2 score >= 0.5 or APOGEE2 class contains "pathogenic".
    APOGEE2 is the gold-standard predictor for mtDNA missense variants
    (integrated in MitImpact).
    """
    score = safe_float(apogee2_score)
    cls = safe_str(apogee2_class).lower()
    if score is not None and score >= 0.5:
        return True
    if "pathogenic" in cls:
        return True
    return False


def evaluate_pp5(mitomap_status, mitomap_disease):
    """
    PP5 (Supporting Pathogenic): Reputable source recently reports variant
    as pathogenic, but the evidence is not available to the laboratory
    to perform an independent evaluation.

    For mtDNA: MITOMAP status contains "Cfrm" (confirmed) or "Reported".
    """
    status = safe_str(mitomap_status).lower()
    disease = safe_str(mitomap_disease)
    if not disease:
        return False
    if "cfrm" in status or "confirmed" in status or "reported" in status or "report" in status:
        return True
    return False


def evaluate_ba1(af_hom, af_het, an):
    """
    BA1 (Stand-alone Benign): Allele frequency is >= 1% in gnomAD mtDNA.

    For mtDNA: The McCormick 2020 threshold is more conservative than
    nuclear (5%). A combined AF (hom + het) >= 0.01 is stand-alone benign.
    """
    hom = safe_float(af_hom, 0.0)
    het = safe_float(af_het, 0.0)
    total_af = hom + het
    return total_af >= 0.01


def evaluate_bs1(af_hom, af_het):
    """
    BS1 (Strong Benign): Allele frequency is greater than expected for
    disorder (>= 0.5% but < 1% for mtDNA).

    For mtDNA: Combined AF >= 0.005 but < 0.01.
    """
    hom = safe_float(af_hom, 0.0)
    het = safe_float(af_het, 0.0)
    total_af = hom + het
    return 0.005 <= total_af < 0.01


def evaluate_bs3(mitomap_status):
    """
    BS3 (Strong Benign): Well-established in vitro or in vivo functional
    studies show no damaging effect.

    For mtDNA: MITOMAP status = "Benign" or similar indication.
    """
    status = safe_str(mitomap_status).lower()
    return "benign" in status


def evaluate_bp4(apogee2_score, apogee2_class):
    """
    BP4 (Supporting Benign): Multiple lines of computational evidence
    suggest no impact on gene or gene product.

    For mtDNA: APOGEE2 score < 0.3 AND APOGEE2 class contains "neutral".
    """
    score = safe_float(apogee2_score)
    cls = safe_str(apogee2_class).lower()
    if score is not None and score < 0.3 and "neutral" in cls:
        return True
    return False


def evaluate_bp6(mitomap_status):
    """
    BP6 (Supporting Benign): Reputable source recently reports variant as
    benign, but the evidence is not available to the laboratory to perform
    an independent evaluation.

    For mtDNA: MITOMAP or other source reports as benign/polymorphism.
    """
    status = safe_str(mitomap_status).lower()
    return "benign" in status or "polymorphism" in status


def evaluate_bp7(consequence_set, apogee2_score, apogee2_class):
    """
    BP7 (Supporting Benign): A synonymous variant for which splicing
    prediction algorithms predict no impact on the splice consensus sequence
    nor the creation of a new splice site AND the nucleotide is not highly
    conserved.

    For mtDNA: Synonymous variant with neutral APOGEE2 prediction.
    Note: mtDNA has no introns, so splice impact is not applicable.
    The key consideration is whether the synonymous change affects
    tRNA structure or codon usage.
    """
    if not consequence_set:
        return False
    is_synonymous = bool(consequence_set & SYNONYMOUS_CONSEQUENCES)
    if not is_synonymous:
        return False

    score = safe_float(apogee2_score)
    cls = safe_str(apogee2_class).lower()

    # Synonymous + neutral prediction
    if score is not None and score < 0.3:
        return True
    if "neutral" in cls:
        return True
    # Synonymous with no APOGEE2 data: still counts if truly synonymous
    # (conservative: only if we have neutral evidence)
    return False


# ---------------------------------------------------------------------------
# Classification logic
# ---------------------------------------------------------------------------

def classify_variant(criteria):
    """
    Apply McCormick 2020 mtDNA ACMG/AMP classification rules.

    Pathogenic evidence categories:
      Very Strong: PVS1
      Strong: PS1, PS3
      Moderate: PM1, PM2, PM5
      Supporting: PP3, PP5

    Benign evidence categories:
      Stand-alone: BA1
      Strong: BS1, BS3
      Supporting: BP4, BP6, BP7

    Classification rules (McCormick 2020 adapted):
      Pathogenic:
        - PVS1 + >=1 moderate (PM1)
        - PS1 + PM2 (or any PS + PM)
        - PS3 + PP3 (or any PS + PP)
        - >=2 strong pathogenic + >=2 supporting
      Likely Pathogenic:
        - PVS1 + PP3 (or PVS1 + supporting)
        - PS + PP (any strong + supporting)
        - PM2 + PM5 + PP3 (>=2 moderate + >=1 supporting)
        - >=1 strong + >=2 supporting
      Likely Benign:
        - BS1 + BP4
        - BS3 + BP7
        - >=1 strong benign + >=1 supporting benign
      Benign:
        - BA1 alone
        - >=2 strong benign
      VUS: everything else
    """
    # Categorize criteria
    pvs = [c for c in criteria if c.startswith("PVS")]
    ps = [c for c in criteria if c.startswith("PS")]
    pm = [c for c in criteria if c.startswith("PM")]
    pp = [c for c in criteria if c.startswith("PP")]

    ba = [c for c in criteria if c.startswith("BA")]
    bs = [c for c in criteria if c.startswith("BS")]
    bp = [c for c in criteria if c.startswith("BP")]

    n_pvs = len(pvs)
    n_ps = len(ps)
    n_pm = len(pm)
    n_pp = len(pp)
    n_ba = len(ba)
    n_bs = len(bs)
    n_bp = len(bp)

    # If both pathogenic and benign evidence, need to weigh carefully.
    # BA1 overrides most pathogenic evidence (very common = benign).
    has_pathogenic = (n_pvs + n_ps + n_pm + n_pp) > 0
    has_benign = (n_ba + n_bs + n_bp) > 0

    # ---- BENIGN ----
    # BA1 alone = Benign
    if n_ba >= 1:
        return "Benign"
    # >=2 strong benign = Benign
    if n_bs >= 2:
        return "Benign"

    # ---- LIKELY BENIGN ----
    # BS1 + BP4
    if "BS1" in criteria and "BP4" in criteria:
        return "Likely_Benign"
    # BS3 + BP7
    if "BS3" in criteria and "BP7" in criteria:
        return "Likely_Benign"
    # >=1 strong benign + >=1 supporting benign
    if n_bs >= 1 and n_bp >= 1:
        return "Likely_Benign"

    # ---- PATHOGENIC ----
    # PVS1 + >=1 moderate
    if n_pvs >= 1 and n_pm >= 1:
        return "Pathogenic"
    # Any PS + any PM (includes PS1+PM2)
    if n_ps >= 1 and n_pm >= 1:
        return "Pathogenic"
    # Any PS + any PP (includes PS3+PP3)
    if n_ps >= 1 and n_pp >= 1:
        return "Pathogenic"
    # >=2 strong + >=2 supporting
    if (n_pvs + n_ps) >= 2 and n_pp >= 2:
        return "Pathogenic"
    # PVS1 + >=1 strong
    if n_pvs >= 1 and n_ps >= 1:
        return "Pathogenic"

    # ---- LIKELY PATHOGENIC ----
    # PVS1 + supporting
    if n_pvs >= 1 and n_pp >= 1:
        return "Likely_Pathogenic"
    # PVS1 alone (very strong null variant)
    # McCormick 2020: PVS1 alone can be Likely Pathogenic for mtDNA
    # if in an established disease gene
    if n_pvs >= 1:
        return "Likely_Pathogenic"
    # >=1 strong + >=2 supporting
    if n_ps >= 1 and n_pp >= 2:
        return "Likely_Pathogenic"
    # >=2 moderate + >=1 supporting
    if n_pm >= 2 and n_pp >= 1:
        return "Likely_Pathogenic"
    # 1 strong + 1 moderate
    if n_ps >= 1 and n_pm >= 1:
        # Already caught above (Pathogenic), but if not, this is LP
        return "Likely_Pathogenic"

    # ---- CONFLICTING ----
    # If significant evidence on both sides, flag as VUS with note
    if has_pathogenic and has_benign:
        return "VUS"

    # ---- LIKELY BENIGN (additional catch) ----
    # Strong benign alone
    if n_bs >= 1 and not has_pathogenic:
        return "Likely_Benign"

    # ---- VUS ----
    return "VUS"


# ---------------------------------------------------------------------------
# Main classification pipeline
# ---------------------------------------------------------------------------

def classify_record(record, min_af=0.01, min_heteroplasmy=0.05):
    """
    Classify a single VCF record using McCormick 2020 ACMG/AMP criteria.

    Args:
        record: pysam.VariantRecord
        min_af: Minimum allele fraction to consider (default 0.01 = 1%)

    Returns:
        dict with classification results, or None if filtered out.
    """
    chrom = record.chrom
    pos = record.pos
    ref = record.ref
    alts = record.alts
    if not alts:
        return None
    alt = str(alts[0])

    # ---- Extract heteroplasmy (FORMAT/AF) ----
    het_af = get_format_af(record)
    if het_af is not None and het_af < min_af:
        return None  # Below minimum AF threshold

    # ---- Extract gnomAD mtDNA annotations ----
    af_hom = get_info_field(record, "AF_hom")
    af_het = get_info_field(record, "AF_het")
    ac_hom = get_info_field(record, "AC_hom")
    ac_het = get_info_field(record, "AC_het")
    an = get_info_field(record, "AN")

    # ---- Extract VEP annotation from gnomAD ----
    vep_raw = get_info_field(record, "vep")
    vep_info = parse_vep_field(vep_raw)

    # ---- Extract MITOMAP annotations ----
    mitomap_disease = get_info_field(record, "MITOMAP_DISEASE")
    mitomap_status = get_info_field(record, "MITOMAP_STATUS")

    # Handle tuple values from MITOMAP_DISEASE (Number=.)
    if isinstance(mitomap_disease, (list, tuple)):
        mitomap_disease = ",".join(str(x) for x in mitomap_disease if x)

    # ---- Extract APOGEE2 annotations ----
    apogee2_score = get_info_field(record, "APOGEE2_score")
    apogee2_class = get_info_field(record, "APOGEE2_class")
    apogee2_gene = safe_str(get_info_field(record, "APOGEE2_gene"))
    apogee2_prob = get_info_field(record, "APOGEE2_prob")

    # ---- Determine gene and consequence ----
    gene = determine_gene(pos, vep_info, apogee2_gene)
    consequence = determine_consequence(vep_info, ref, alt)
    consequence_set = vep_info.get("consequences", set())
    if not consequence_set and consequence:
        consequence_set = {consequence}

    # ---- Calculate combined gnomAD AF ----
    gnomad_af_combined = None
    hom_f = safe_float(af_hom)
    het_f = safe_float(af_het)
    if hom_f is not None or het_f is not None:
        gnomad_af_combined = (hom_f or 0.0) + (het_f or 0.0)

    # ---- Evaluate ACMG/AMP criteria ----
    criteria_met = []

    # Pathogenic criteria
    if evaluate_pvs1(consequence_set, gene):
        criteria_met.append("PVS1")
    if evaluate_ps1(mitomap_status, mitomap_disease):
        criteria_met.append("PS1")
    if evaluate_ps3(mitomap_status):
        criteria_met.append("PS3")
    if evaluate_pm1(gene, consequence_set):
        criteria_met.append("PM1")
    if evaluate_pm2(ac_hom, ac_het):
        criteria_met.append("PM2")
    if evaluate_pm5(mitomap_status, mitomap_disease, consequence_set):
        criteria_met.append("PM5")
    if evaluate_pp3(apogee2_score, apogee2_class):
        criteria_met.append("PP3")
    if evaluate_pp5(mitomap_status, mitomap_disease):
        criteria_met.append("PP5")

    # Benign criteria
    if evaluate_ba1(af_hom, af_het, an):
        criteria_met.append("BA1")
    if evaluate_bs1(af_hom, af_het):
        criteria_met.append("BS1")
    if evaluate_bs3(mitomap_status):
        criteria_met.append("BS3")
    if evaluate_bp4(apogee2_score, apogee2_class):
        criteria_met.append("BP4")
    if evaluate_bp6(mitomap_status):
        criteria_met.append("BP6")
    if evaluate_bp7(consequence_set, apogee2_score, apogee2_class):
        criteria_met.append("BP7")

    # ---- Classify ----
    classification = classify_variant(criteria_met)

    # ---- FILTER status (NUMTs etc.) ----
    filters = list(record.filter.keys())
    filter_str = ";".join(filters) if filters else "PASS"

    # ---- Heteroplasmy confidence note ----
    confidence_notes = []

    # NUMTフラグの警告
    if any("numt" in f.lower() for f in filters):
        confidence_notes.append("NUMT_warning:possible_nuclear_origin")
    if any("weak_evidence" in f.lower() for f in filters):
        confidence_notes.append("Weak_evidence")

    if het_af is not None:
        if het_af < 0.05:
            confidence_notes.append("Low_heteroplasmy(<5%):interpret_with_caution")
        elif het_af > 0.95:
            confidence_notes.append("Homoplasmic(>95%):likely_inherited")
        elif 0.05 <= het_af < 0.10:
            confidence_notes.append("Low_heteroplasmy(5-10%):borderline")

    if not criteria_met:
        confidence_notes.append("No_criteria_met")

    # Note if gnomAD data is missing
    if ac_hom is None and ac_het is None:
        confidence_notes.append("gnomAD_data_missing")

    # Note if APOGEE2 data is missing (for protein-coding)
    if gene in MT_PROTEIN_GENES and apogee2_score is None and apogee2_class is None:
        confidence_notes.append("APOGEE2_data_missing")

    confidence_note = "; ".join(confidence_notes) if confidence_notes else "Standard"

    # ---- 技術的品質ゲート ------------------------------------------------
    # ACMG 基準は「そのバリアントが病的か」を評価するもので、「そのコールが
    # 本物か」は別問題である。従来はここが分離されておらず、FILTER 不合格・
    # 検出限界以下のヘテロプラスミーのコールにも P/LP がそのまま付いていた。
    # 実測では55検体1021件のP/LP判定のうち1018件(99.7%)がQC不合格で、
    # うち903件はヘテロプラスミー3%未満(=NUMT由来ノイズ)だった。
    #
    # コールを信用できない以上「そこに変異がある」と言えないので、
    # P/LP は VUS へ格下げする。ACMG 判定自体は Classification_raw に残す。
    qc_problems = []
    if any(k in filter_str.lower() for k in
           ("numt", "weak_evidence", "base_qual", "strand_bias", "map_qual",
            "slippage", "contamination", "position")):
        qc_problems.append(f"FILTER={filter_str}")
    if het_af is not None and het_af < min_heteroplasmy:
        qc_problems.append(f"heteroplasmy={het_af:.3f}<{min_heteroplasmy}")

    classification_raw = classification
    if qc_problems and classification in ("Pathogenic", "Likely_Pathogenic"):
        classification = "VUS"
        confidence_note += (f"; DOWNGRADED_from_{classification_raw}"
                            f":技術的品質不足({'; '.join(qc_problems)})")
        technical_qc = "FAIL"
    elif qc_problems:
        technical_qc = "FAIL"
    else:
        technical_qc = "PASS"

    # ホモプラスミーかつ MITOMAP で疾患確認(Cfrm)されていない変異は、
    # ハプログループ多型である可能性が高い。mtDNA は母系遺伝なので、
    # 健常な母が同じ変異をホモプラスミーで持つなら病的とは考えにくい
    # （トリオ情報が無いここでは判定せず、確認を促す注記に留める）。
    if (het_af is not None and het_af > 0.95
            and classification in ("Pathogenic", "Likely_Pathogenic")
            and "cfrm" not in safe_str(mitomap_status, "").lower()):
        confidence_note += ("; ホモプラスミーかつMITOMAP未確認:"
                            "ハプログループ多型の可能性→母系の共分離確認を推奨")

    # ---- Format output ----
    result = {
        "CHROM": chrom,
        "POS": pos,
        "REF": ref,
        "ALT": alt,
        "Gene": gene,
        "Consequence": consequence,
        "FILTER": filter_str,
        "AF(heteroplasmy)": f"{het_af:.4f}" if het_af is not None else ".",
        "gnomAD_AF": f"{gnomad_af_combined:.6f}" if gnomad_af_combined is not None else ".",
        "MITOMAP_disease": safe_str(mitomap_disease, "."),
        "MITOMAP_status": safe_str(mitomap_status, "."),
        "APOGEE2_score": f"{safe_float(apogee2_score):.4f}" if safe_float(apogee2_score) is not None else ".",
        "APOGEE2_class": safe_str(apogee2_class, "."),
        "Criteria_met": ",".join(criteria_met) if criteria_met else "None",
        "Classification": classification,
        "Classification_raw": classification_raw,
        "Technical_QC": technical_qc,
        "Confidence_note": confidence_note,
    }

    return result


def process_vcf(input_vcf, output_tsv, min_af=0.01, min_heteroplasmy=0.05):
    """
    Process all variants in an annotated mtDNA VCF and write classification TSV.

    Args:
        input_vcf: Path to input VCF (bgzipped or plain)
        output_tsv: Path to output TSV file
        min_af: Minimum allele fraction threshold
    """
    log.info("McCormick 2020 ACMG/AMP mtDNA Variant Classification")
    log.info("=" * 60)
    log.info(f"Input VCF:  {input_vcf}")
    log.info(f"Output TSV: {output_tsv}")
    log.info(f"Min AF:     {min_af}")
    log.info("=" * 60)

    if not os.path.exists(input_vcf):
        log.error(f"Input VCF not found: {input_vcf}")
        sys.exit(1)

    # Open VCF with pysam
    try:
        vcf_in = pysam.VariantFile(input_vcf, "r")
    except Exception as e:
        log.error(f"Failed to open VCF: {e}")
        sys.exit(1)

    # Log available INFO fields
    info_fields = list(vcf_in.header.info.keys())
    log.info(f"Available INFO fields: {', '.join(info_fields[:20])}")
    if len(info_fields) > 20:
        log.info(f"  ... and {len(info_fields) - 20} more")

    # Check for expected annotation fields
    expected_fields = {
        "gnomAD": ["AF_hom", "AF_het", "AC_hom", "AC_het", "AN"],
        "MITOMAP": ["MITOMAP_DISEASE", "MITOMAP_STATUS"],
        "APOGEE2": ["APOGEE2_score", "APOGEE2_class"],
    }
    for source, fields in expected_fields.items():
        present = [f for f in fields if f in info_fields]
        missing = [f for f in fields if f not in info_fields]
        if present:
            log.info(f"  {source}: {', '.join(present)} [OK]")
        if missing:
            log.warning(f"  {source}: {', '.join(missing)} [MISSING - will use defaults]")

    # Column headers
    columns = [
        "CHROM", "POS", "REF", "ALT", "Gene", "Consequence",
        "FILTER", "AF(heteroplasmy)", "gnomAD_AF", "MITOMAP_disease",
        "MITOMAP_status", "APOGEE2_score", "APOGEE2_class", "Criteria_met",
        "Classification", "Classification_raw", "Technical_QC", "Confidence_note",
    ]

    # Process variants
    results = []
    total_records = 0
    filtered_records = 0
    classification_counts = {}

    for record in vcf_in:
        total_records += 1

        # Only process PASS or . filter
        filters = list(record.filter.keys())
        if filters and "PASS" not in filters and "." not in filters:
            # Allow through but note in confidence
            pass

        result = classify_record(record, min_af=min_af, min_heteroplasmy=min_heteroplasmy)
        if result is None:
            filtered_records += 1
            continue

        results.append(result)
        cls = result["Classification"]
        classification_counts[cls] = classification_counts.get(cls, 0) + 1

    vcf_in.close()

    # Write output TSV
    output_dir = os.path.dirname(output_tsv)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    with open(output_tsv, "w") as fh:
        # Header comment with metadata
        fh.write(f"## McCormick 2020 ACMG/AMP mtDNA Classification\n")
        fh.write(f"## Input: {input_vcf}\n")
        fh.write(f"## Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        fh.write(f"## Min AF: {min_af}\n")
        fh.write(f"## Total records: {total_records}, Classified: {len(results)}, "
                 f"Filtered: {filtered_records}\n")
        fh.write(f"## Reference: McCormick EM et al. Human Mutation 2020;41(12):2028-2057\n")

        # Column header
        fh.write("\t".join(columns) + "\n")

        # Data rows
        for r in results:
            row = [str(r.get(col, ".")) for col in columns]
            fh.write("\t".join(row) + "\n")

    # Summary
    log.info("=" * 60)
    log.info("Classification Summary:")
    log.info(f"  Total VCF records:    {total_records}")
    log.info(f"  Below min AF:         {filtered_records}")
    log.info(f"  Classified variants:  {len(results)}")
    log.info("-" * 40)
    for cls in ["Pathogenic", "Likely_Pathogenic", "VUS", "Likely_Benign", "Benign"]:
        count = classification_counts.get(cls, 0)
        log.info(f"  {cls:25s} {count:5d}")
    log.info("=" * 60)
    log.info(f"Output written to: {output_tsv}")

    return results


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "McCormick 2020 ACMG/AMP mtDNA Variant Classification.\n"
            "Classifies mitochondrial DNA variants using adapted ACMG/AMP criteria\n"
            "as specified in McCormick EM et al., Human Mutation 2020;41(12):2028-2057."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Expected VCF INFO annotations (from bcftools annotate):\n"
            "  gnomAD mtDNA: AF_hom, AF_het, AC_hom, AC_het, AN, vep\n"
            "  MITOMAP:      MITOMAP_DISEASE, MITOMAP_STATUS\n"
            "  APOGEE2:      APOGEE2_score, APOGEE2_class, APOGEE2_gene\n"
            "\n"
            "Examples:\n"
            "  python3 classify_mtdna_acmg.py sample.mtdna.annotated.vcf.gz output.tsv\n"
            "  python3 classify_mtdna_acmg.py sample.vcf.gz output.tsv --min-af 0.005\n"
        ),
    )
    parser.add_argument(
        "input_vcf",
        help="Input annotated mtDNA VCF (bgzipped or plain VCF)",
    )
    parser.add_argument(
        "output_tsv",
        help="Output TSV file with ACMG/AMP classification results",
    )
    parser.add_argument(
        "--min-af",
        type=float,
        default=0.01,
        help="Minimum allele fraction (heteroplasmy) to include (default: 0.01 = 1%%)",
    )
    parser.add_argument(
        "--min-heteroplasmy",
        type=float,
        default=0.05,
        help=(
            "P/LP と報告してよい最小ヘテロプラスミー (default: 0.05 = 5%%)。"
            "これ未満、または FILTER 不合格(numt/weak_evidence/base_qual/strand_bias 等)の"
            "コールは、変異の存在自体が確認できないため P/LP を VUS へ格下げする。"
            "元の ACMG 判定は Classification_raw 列に保持される。"
        ),
    )

    args = parser.parse_args()

    process_vcf(args.input_vcf, args.output_tsv, min_af=args.min_af,
                min_heteroplasmy=args.min_heteroplasmy)


if __name__ == "__main__":
    main()
