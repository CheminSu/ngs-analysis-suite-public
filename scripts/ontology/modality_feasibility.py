"""Modality feasibility — turn a modality CLASS into "is THIS patient a
candidate for it?".

`pathway_concept.SYSTEM_MODALITIES` says which modality *classes* fit a
病態軸. This module goes one step further: for the specific gene and variant,
is a modality actually feasible / available? Two evidence sources:

  1. GENE_MODALITY — a curated table of genes with a real-world precision
     therapy (approved or in trials). This encodes facts that size/variant
     logic cannot infer — e.g. DMD uses *micro*-dystrophin gene therapy
     precisely because the full CDS does not fit an AAV; exon-skip ASOs only
     exist for specific exons; ERT exists only for specific enzymes.

  2. Variant-type rules — generic candidacy from the variant's consequence:
     a stop-gain is a nonsense-readthrough class candidate; a splice variant
     (or high SpliceAI) is a splice-modulating-ASO class candidate.

Output is deliberately conservative and flagged with a status
(approved / approved_eu / trial / candidate) so a clinician sees the
difference between "this drug exists for this patient" and "this is the
right modality class in principle".
"""
from __future__ import annotations

# Curated: gene → list of (modality, status, note). status ∈
# {approved, approved_eu, trial, preclinical}. Kept tight to genes with a
# genuine precision therapy; this is clinical fact, not inference.
GENE_MODALITY = {
    # ── neuromuscular ──
    'DMD':   [('exon_skip_ASO', 'approved', 'eteplirsen/golodirsen/casimersen/viltolarsen — specific skippable deletions'),
              ('gene_therapy', 'approved', 'delandistrogene moxeparvovec — micro-dystrophin (full CDS too large for AAV)'),
              ('nonsense_readthrough', 'approved_eu', 'ataluren — nonsense variants only')],
    'SMN1':  [('gene_therapy', 'approved', 'onasemnogene abeparvovec'),
              ('ASO', 'approved', 'nusinersen (SMN2 splice)'),
              ('small_molecule', 'approved', 'risdiplam (SMN2 splice)')],
    'SMN2':  [('ASO', 'approved', 'nusinersen'), ('small_molecule', 'approved', 'risdiplam')],
    'SOD1':  [('ASO', 'approved', 'tofersen — SOD1-ALS')],
    'DMPK':  [('ASO', 'trial', 'DM1 — CUG-targeting ASO')],
    'HTT':   [('ASO', 'trial', 'HTT-lowering ASO/siRNA')],
    'TTR':   [('siRNA', 'approved', 'patisiran/vutrisiran'), ('ASO', 'approved', 'inotersen'),
              ('small_molecule', 'approved', 'tafamidis — stabilizer'),
              ('gene_editing', 'trial', 'in-vivo CRISPR NTLA-2001')],
    # ── lysosomal / metabolic ERT ──
    'GAA':   [('ERT', 'approved', 'alglucosidase / avalglucosidase')],
    'GBA':   [('ERT', 'approved', 'imiglucerase'), ('substrate_reduction', 'approved', 'eliglustat / miglustat')],
    'GLA':   [('ERT', 'approved', 'agalsidase'), ('small_molecule', 'approved', 'migalastat — amenable missense only')],
    'IDUA':  [('ERT', 'approved', 'laronidase'), ('HSCT', 'approved', 'MPS I')],
    'IDS':   [('ERT', 'approved', 'idursulfase')],
    'GALNS': [('ERT', 'approved', 'elosulfase alfa')],
    'ARSB':  [('ERT', 'approved', 'galsulfase')],
    'GUSB':  [('ERT', 'approved', 'vestronidase alfa')],
    'SMPD1': [('ERT', 'approved', 'olipudase alfa')],
    'LIPA':  [('ERT', 'approved', 'sebelipase alfa')],
    'ALPL':  [('ERT', 'approved', 'asfotase alfa — hypophosphatasia')],
    'PAH':   [('small_molecule', 'approved', 'sapropterin — BH4-responsive'), ('enzyme_substitution', 'approved', 'pegvaliase')],
    'PKLR':  [('small_molecule', 'approved', 'mitapivat — PK activator')],
    'ATP7B': [('chelation', 'approved', 'penicillamine/trientine + zinc — Wilson')],
    'ABCD1': [('gene_therapy', 'approved', 'elivaldogene — cerebral ALD'), ('HSCT', 'approved', 'early cerebral ALD')],
    # ── immune / hematologic ──
    'ADA':   [('gene_therapy', 'approved', 'ADA-SCID'), ('ERT', 'approved', 'pegademase'), ('HSCT', 'approved', '')],
    'IL2RG': [('gene_therapy', 'trial', 'X-SCID'), ('HSCT', 'approved', '')],
    'WAS':   [('gene_therapy', 'trial', ''), ('HSCT', 'approved', '')],
    'PIK3CD':[('small_molecule', 'approved', 'leniolisib — APDS')],
    'HBB':   [('gene_editing', 'approved', 'exa-cel — SCD / β-thalassemia'), ('gene_therapy', 'approved', 'beti-cel')],
    'F8':    [('gene_therapy', 'approved', 'valoctocogene roxaparvovec'), ('biologic', 'approved', 'emicizumab'), ('factor_replacement', 'approved', '')],
    'F9':    [('gene_therapy', 'approved', 'etranacogene dezaparvovec'), ('factor_replacement', 'approved', '')],
    # ── ophthalmologic / other ──
    'RPE65': [('gene_therapy', 'approved', 'voretigene neparvovec')],
    'CFTR':  [('small_molecule', 'approved', 'elexacaftor/tezacaftor/ivacaftor — variant-class dependent')],
    'CEP290':[('ASO', 'approved', 'sepofarsen/IVS26 — Leber congenital amaurosis 10')],
    # ── endocrine genotype-directed ──
    'KCNJ11':[('small_molecule', 'approved', 'sulfonylurea — neonatal diabetes (insulin → SU)')],
    'ABCC8': [('small_molecule', 'approved', 'sulfonylurea (diabetes) / diazoxide (hyperinsulinism)')],
    'HNF1A': [('small_molecule', 'approved', 'sulfonylurea — MODY3')],
    'HNF4A': [('small_molecule', 'approved', 'sulfonylurea — MODY1')],
    # ── urea cycle / liver ──
    'OTC':   [('gene_therapy', 'trial', ''), ('small_molecule', 'approved', 'nitrogen scavengers')],
}

# Consequence keywords → variant-class candidacy (gene-agnostic).
_STOPGAIN = ('stop_gained', 'stopgain', 'nonsense')
_SPLICE = ('splice_donor', 'splice_acceptor', 'splice_region', 'splice_variant')
_FRAMESHIFT = ('frameshift',)


def _is_nonsense(consequence, hgvsp):
    c = (consequence or '').lower()
    p = (hgvsp or '')
    if any(k in c for k in _STOPGAIN):
        return True
    return p.endswith('*') or 'Ter' in p or p.endswith('X')


def _is_splice(consequence, spliceai):
    c = (consequence or '').lower()
    if any(k in c for k in _SPLICE):
        return True
    try:
        return float(spliceai) >= 0.5
    except (TypeError, ValueError):
        return False


def assess(gene, consequence='', hgvsp='', spliceai=None):
    """Return a list of (modality, status, note) feasibility hits for this
    gene+variant, curated-first then variant-class. Empty list if nothing
    applies.
    """
    hits = []
    g = (gene or '').strip().upper()
    curated = GENE_MODALITY.get(g, [])
    hits.extend(curated)

    curated_mods = {m for m, _, _ in curated}
    # Variant-class candidacy — only add when not already covered by a curated
    # ASO/readthrough entry for this gene.
    if _is_nonsense(consequence, hgvsp) and 'nonsense_readthrough' not in curated_mods:
        hits.append(('nonsense_readthrough', 'candidate', 'stop-gain variant — readthrough class (gene-dependent)'))
    if _is_splice(consequence, spliceai) and 'ASO' not in curated_mods:
        hits.append(('splice_ASO', 'candidate', 'splice-affecting variant — splice-modulating ASO class'))
    return hits


def assess_str(gene, consequence='', hgvsp='', spliceai=None, max_hits=4):
    """One-cell summary string of the feasibility hits, e.g.
    'gene_therapy(approved); exon_skip_ASO(approved); nonsense_readthrough(candidate)'.
    Empty string when nothing applies."""
    hits = assess(gene, consequence, hgvsp, spliceai)
    if not hits:
        return ''
    parts = [f'{m}({s})' for m, s, _ in hits[:max_hits]]
    return '; '.join(parts)


def best_status(gene, consequence='', hgvsp='', spliceai=None):
    """Return the strongest status across hits: approved > approved_eu > trial
    > candidate > '' (none)."""
    order = {'approved': 4, 'approved_eu': 3, 'trial': 2, 'candidate': 1}
    hits = assess(gene, consequence, hgvsp, spliceai)
    if not hits:
        return ''
    return max((s for _, s, _ in hits), key=lambda s: order.get(s, 0))
