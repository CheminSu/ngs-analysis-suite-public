"""Recurrent CNV (microdeletion / microduplication) syndrome regions — a
manual-review watchlist for WES CNV analysis.

Why this exists: subtelomeric / segmental-duplication-rich loci such as
17p13.3 (Miller-Dieker deletion / 17p13.3 duplication, YWHAE & PAFAH1B1/LIS1)
are exactly where WES read-depth callers are LEAST reliable — a real
duplication there can be mis-typed as fragmented deletions, CNVkit may skip
the region entirely, SV callers find no breakpoint, and BAF is muddied by the
paralogous sequence. A clinically known recurrent CNV must therefore never
depend on a clean caller consensus.

This module defines the well-established recurrent CNV loci (hg38). The report
checks every locus against ALL CNV calls (any caller, any type, even
blacklisted/filtered) and surfaces overlaps with a "syndrome region — review
manually" flag, so a known 17p13.3 duplication is escalated even when the
read-depth type/consensus is wrong.

Coordinates are generous critical-region spans (hg38). Refs: ClinGen dosage
sensitivity, DECIPHER syndromes, ISCA recurrent-CNV list.
"""
from __future__ import annotations

# (label, chrom, start, end, key_genes, typical_syndrome)
SYNDROME_REGIONS = [
    ('1p36 deletion',            'chr1',     1,    5_300_000, 'GABRD;SKI;PRDM16', '1p36 microdeletion'),
    ('1q21.1 del/dup',           'chr1', 146_400_000, 147_900_000, 'GJA5;HFE2', '1q21.1 TAR / microdel-dup'),
    ('2q37 deletion',            'chr2', 241_400_000, 242_193_529, 'HDAC4', 'Brachydactyly-MR (2q37)'),
    ('3q29 del/dup',             'chr3', 195_700_000, 197_400_000, 'DLG1;PAK2', '3q29 microdel/dup'),
    ('7q11.23 (Williams)',       'chr7',  72_700_000,  74_200_000, 'ELN;LIMK1;GTF2I', 'Williams-Beuren del / 7q11.23 dup'),
    ('8p23.1 del/dup',           'chr8',   8_000_000,  12_000_000, 'GATA4;SOX7', '8p23.1 microdel/dup'),
    ('15q11-q13 (PWS/AS)',       'chr15', 23_000_000,  28_200_000, 'SNRPN;UBE3A;NDN', 'Prader-Willi / Angelman / dup15q'),
    ('15q13.3 del',              'chr15', 30_900_000,  32_500_000, 'CHRNA7', '15q13.3 microdeletion'),
    ('16p11.2 (autism)',         'chr16', 29_500_000,  30_200_000, 'TBX6;KCTD13', '16p11.2 del/dup'),
    ('16p13.11 del/dup',         'chr16',  15_100_000, 16_300_000, 'MYH11;NDE1', '16p13.11 microdel/dup'),
    ('17p13.3 (Miller-Dieker)',  'chr17',      1,      3_400_000, 'YWHAE;PAFAH1B1;CRK', 'Miller-Dieker del / 17p13.3 dup'),
    ('17p11.2 (SMS/PTLS)',       'chr17', 16_800_000,  20_300_000, 'RAI1', 'Smith-Magenis del / Potocki-Lupski dup'),
    ('17q11.2 (NF1)',            'chr17', 31_000_000,  31_400_000, 'NF1', 'NF1 microdeletion'),
    ('17q12 del/dup',            'chr17', 36_400_000,  37_900_000, 'HNF1B;LHX1', '17q12 renal-cyst / MODY5'),
    ('17q21.31 (KdVS)',          'chr17', 45_500_000,  46_300_000, 'KANSL1', 'Koolen-de Vries'),
    ('22q11.2 (DiGeorge)',       'chr22', 18_900_000,  21_500_000, 'TBX1;CRKL', '22q11.2 del (DiGeorge/VCFS) / dup'),
    ('22q13 (Phelan-McDermid)',  'chr22', 50_000_000,  50_800_000, 'SHANK3', 'Phelan-McDermid (22q13 del)'),
    ('Xp22.31 (STS) del/dup',    'chrX',   6_400_000,   8_200_000, 'STS', 'X-linked ichthyosis del / dup'),
]


def overlapping_syndromes(chrom, start, end, min_overlap=1):
    """Return the syndrome-region records that overlap [chrom:start-end].

    Each result: dict(label, key_genes, syndrome, region, overlap_bp, frac).
    `frac` is the fraction of the *syndrome critical region* covered by the CNV
    — a small value still matters (a partial hit of YWHAE is reportable).
    """
    out = []
    try:
        s0, e0 = int(start), int(end)
    except (TypeError, ValueError):
        return out
    for (label, c, s, e, genes, synd) in SYNDROME_REGIONS:
        if c != chrom:
            continue
        ov = min(e0, e) - max(s0, s)
        if ov >= min_overlap:
            out.append({
                'label': label, 'key_genes': genes, 'syndrome': synd,
                'region': f'{c}:{s}-{e}', 'overlap_bp': ov,
                'frac': round(ov / max(e - s, 1), 3),
            })
    return out


def region_for_label(label):
    for r in SYNDROME_REGIONS:
        if r[0] == label:
            return r
    return None
