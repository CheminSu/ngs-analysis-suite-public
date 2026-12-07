"""GO/pathway → system-axis crosswalk for the *automated* classification layer.

The curated `pathway_concept.py` is the authority. This module is the
complementary *auto* layer — it guesses a system axis (病態軸) for ANY gene
from multiple annotation sources, so the ~3,000 disease genes the curated
layer does not reach get a provisional, confidence-flagged axis.

Multi-source voting (v2)
------------------------
Five evidence sources, each proposing axes independently:
  cc  GO cellular_component  — localization        (structure/organelle axes)
  bp  GO biological_process  — process             (metabolism/immunity/...)
  mf  GO molecular_function  — function            (channel/transporter)
  pw  Pathway (ConsensusPathDB) — pathway membership (signaling/metabolism)
  mitocarta — hard localization prior (true mitochondrial genes)

The crucial v2 addition is `pw`: pathway names are *functional*, not
localization-based, so they fix the v1 weakness where signaling genes
(mTOR pathway: TSC1/MTOR/PIK3CA) localize to the lysosome and were wrongly
pulled to the organelle axis. Now their pathway membership ("PI3K-Akt
signaling pathway") votes for developmental_signaling, and agreement across
sources both wins the ranking and raises confidence.

Confidence:
  high   — MitoCarta, OR >=2 distinct sources agree, OR a specific
           disease-defining localization (cilium / sarcomere / nuclear pore)
  medium — a single specific process/pathway/localization term
  low    — only a broad term

Broad keywords that would tag half the genome ("transcription", "signal
transduction", "ion transport") are intentionally excluded. Better to leave
a gene unclassified than to assign it confidently-but-wrongly.
"""
from __future__ import annotations

_CONF_RANK = {'high': 3, 'medium': 2, 'low': 1}

# (axis_key, field, confidence, [keywords]).  field ∈ {'cc','bp','mf','pw'}.
# Keywords are matched case-insensitively as substrings. Keep them SPECIFIC.
_RULES = [
    # ── cilia / cytoskeleton ──
    ('cilia_cytoskeleton', 'cc', 'high', ['cilium', 'ciliary', 'axoneme', 'centriole', 'centrosome', 'basal body', 'spindle pole']),
    ('cilia_cytoskeleton', 'cc', 'medium', ['microtubule', 'flagell']),

    # ── organelle / metabolism-by-compartment ──
    # dbNSFP lists EVERY compartment a protein visits, so generic transit
    # compartments (Golgi/ER/endosome) are NOT used and even mito/lysosome
    # localization is only MEDIUM; true mito genes get HIGH via MitoCarta.
    ('organelle_metabolism', 'cc', 'medium', ['mitochond', 'lysosom', 'peroxisom', 'proteasome complex', 'autophagosome']),
    ('organelle_metabolism', 'bp', 'medium', ['autophagy', 'mitochondrial respiratory chain', 'oxidative phosphorylation', 'lysosomal transport', 'peroxisomal transport']),
    ('organelle_metabolism', 'pw', 'medium', ['lysosome - homo', 'peroxisome - homo', 'oxidative phosphorylation', 'mitophagy', 'autophagy - animal']),

    # ── gene-expression machinery ──
    ('gene_expression', 'cc', 'high', ['nuclear pore', 'spliceosom', 'ribosom', 'nucleolus', 'chromatin', 'nucleosome', 'cohesin complex', 'condensin complex', 'nuclear speck']),
    ('gene_expression', 'bp', 'medium', ['mrna splic', 'rrna processing', 'dna repair', 'histone modification', 'telomere maintenance', 'chromatin remodeling', 'trna aminoacylation', 'nucleocytoplasmic transport']),
    ('gene_expression', 'pw', 'medium', ['spliceosome', 'ribosome biogenesis', 'rna polymerase', 'basal transcription factors', 'mismatch repair', 'nucleotide excision repair', 'homologous recombination', 'non-homologous end-joining']),

    # ── connective tissue / ECM ──
    ('connective_ecm', 'cc', 'high', ['collagen', 'extracellular matrix', 'basement membrane', 'elastic fiber', 'fibrillin']),
    ('connective_ecm', 'bp', 'medium', ['glycosaminoglycan', 'proteoglycan', 'protein glycosylation', 'collagen fibril', 'o-glycan', 'n-glycan', 'gpi anchor']),
    ('connective_ecm', 'pw', 'medium', ['ecm-receptor interaction', 'glycosaminoglycan biosynthesis', 'n-glycan biosynthesis', 'mucin type o-glycan', 'protein digestion and absorption']),

    # ── excitability / contraction ──
    ('excitability_contraction', 'cc', 'high', ['sarcomere', 'myofibril', 'z disc', 'dystrophin-associated', 'desmosome', 'sarcolemma', 'nuclear lamina', 'contractile fiber', 'troponin complex']),
    ('excitability_contraction', 'mf', 'medium', ['voltage-gated', 'ligand-gated', 'gated channel activity']),
    ('excitability_contraction', 'bp', 'medium', ['muscle contraction', 'muscle filament sliding']),
    ('excitability_contraction', 'pw', 'medium', ['cardiac muscle contraction', 'adrenergic signaling in cardiomyocytes', 'dilated cardiomyopathy', 'hypertrophic cardiomyopathy', 'arrhythmogenic right ventricular']),

    # ── developmental signaling ──
    ('developmental_signaling', 'bp', 'medium', ['ras protein signal', 'mapk cascade', 'tor signaling', 'phosphatidylinositol 3-kinase signaling', 'regulation of mtor', 'synaptic', 'synapse assembly', 'synaptic vesicle']),
    ('developmental_signaling', 'pw', 'medium', ['pi3k-akt signaling', 'mapk signaling pathway', 'ras signaling pathway', 'mtor signaling', 'ampk signaling', 'wnt signaling', 'notch signaling', 'hedgehog signaling', 'hippo signaling']),

    # ── small-molecule / intermediary metabolism ──
    ('small_molecule_metabolism', 'bp', 'medium', ['amino acid catabolic', 'amino acid metabolic', 'cellular amino acid', 'organic acid metabolic', 'urea cycle', 'fatty acid beta-oxidation', 'fatty-acid beta-oxidation', 'glycogen metabolic', 'glycogen biosynth', 'gluconeogenesis', 'glycolytic process', 'tricarboxylic acid cycle', 'cofactor metabolic', 'biotin metabolic', 'folic acid metabolic', 'cobalamin metabolic', 'copper ion homeostasis', 'iron ion homeostasis', 'branched-chain amino acid']),
    ('small_molecule_metabolism', 'pw', 'medium', ['phenylalanine metabolism', 'tyrosine metabolism', 'fatty acid degradation', 'glycolysis', 'citrate cycle', 'urea cycle', 'propanoate metabolism', 'butanoate metabolism', 'valine, leucine and isoleucine degradation', 'galactose metabolism', 'fructose and mannose metabolism', 'starch and sucrose metabolism', 'purine metabolism', 'pyrimidine metabolism', 'biotin metabolism', 'one carbon pool by folate', 'glyoxylate', 'phenylketonuria', 'inborn error']),

    # ── membrane transport ──
    ('membrane_transport', 'mf', 'medium', ['solute:', 'symporter activity', 'antiporter activity', 'atpase-coupled transmembrane transporter', 'abc-type', 'transmembrane transporter activity']),
    ('membrane_transport', 'bp', 'low', ['transmembrane transport', 'amino acid transport', 'organic anion transport', 'bile acid']),
    ('membrane_transport', 'pw', 'medium', ['abc transporters', 'bile secretion', 'mineral absorption', 'proximal tubule bicarbonate', 'aldosterone-regulated sodium', 'vasopressin-regulated water', 'sglt']),

    # ── adaptive immunity ──
    ('adaptive_immunity', 'bp', 'medium', ['t cell', 'b cell', 'lymphocyte', 'immunoglobulin', 'antigen processing', 'antigen receptor', 'adaptive immune', 'v(d)j', 'somatic recombination', 'isotype switch', 'mhc class']),
    ('adaptive_immunity', 'pw', 'medium', ['b cell receptor signaling', 't cell receptor signaling', 'primary immunodeficiency', 'th1 and th2 cell', 'th17 cell', 'antigen processing and presentation', 'intestinal immune network']),

    # ── innate immunity / inflammation ──
    ('immune_inflammation', 'bp', 'medium', ['innate immune', 'inflammatory response', 'type i interferon', 'interferon-', 'complement activation', 'inflammasome', 'cytokine-mediated', 'response to interferon']),
    ('immune_inflammation', 'pw', 'medium', ['nod-like receptor signaling', 'rig-i-like receptor', 'toll-like receptor signaling', 'cytosolic dna-sensing', 'c-type lectin receptor', 'necroptosis']),

    # ── hematopoietic / coagulation ──
    ('hematopoietic_coagulation', 'bp', 'medium', ['blood coagulation', 'hemostasis', 'platelet', 'oxygen transport', 'erythrocyte', 'heme biosynth', 'fibrinolysis']),
    ('hematopoietic_coagulation', 'pw', 'medium', ['complement and coagulation cascades', 'platelet activation', 'porphyrin and chlorophyll metabolism']),

    # ── endocrine / hormonal ──
    ('endocrine_hormonal', 'bp', 'medium', ['hormone biosynth', 'hormone metabolic', 'steroid biosynth', 'androgen', 'estrogen', 'thyroid hormone', 'insulin secretion', 'sex differentiation', 'gonad development', 'glucocorticoid']),
    ('endocrine_hormonal', 'pw', 'medium', ['steroid hormone biosynthesis', 'aldosterone synthesis and secretion', 'cortisol synthesis and secretion', 'ovarian steroidogenesis', 'thyroid hormone synthesis', 'insulin secretion', 'maturity onset diabetes', 'gnrh', 'growth hormone synthesis']),

    # ── proteostasis / aggregation ──
    # Pathway-disease names (KEGG "Huntington disease" etc.) tag the whole
    # pathway membership and are too noisy here — rely on process terms only.
    ('proteostasis_aggregation', 'bp', 'medium', ['protein aggregation', 'amyloid', 'protein refolding', 'response to unfolded protein']),
    ('proteostasis_aggregation', 'cc', 'low', ['inclusion body', 'aggresome']),
]


def classify_axes(go_cc='', go_bp='', go_mf='', pathway='', mito=False, max_axes=2):
    """Multi-source axis inference. Returns a ranked list of
    (axis_key, source_summary, confidence), highest first.

    `source_summary` is e.g. "bp+pw:mtor signaling" — the sources that voted
    and the strongest matched keyword — so a reviewer can see WHY.
    Ranking key: (number of agreeing sources, strongest rule confidence).
    """
    fields = {
        'cc': (go_cc or '').lower(),
        'bp': (go_bp or '').lower(),
        'mf': (go_mf or '').lower(),
        'pw': (pathway or '').lower(),
    }
    # axis -> {'sources': set, 'best_rank': int, 'kw': str}
    hits = {}
    for axis, field, conf, kws in _RULES:
        text = fields.get(field, '')
        if not text:
            continue
        for kw in kws:
            if kw in text:
                h = hits.setdefault(axis, {'sources': set(), 'best_rank': 0, 'kw': ''})
                h['sources'].add(field)
                rank = _CONF_RANK[conf]
                if rank > h['best_rank']:
                    h['best_rank'] = rank
                    h['kw'] = kw
                break
    if mito:
        h = hits.setdefault('organelle_metabolism', {'sources': set(), 'best_rank': 0, 'kw': ''})
        h['sources'].add('mitocarta')
        h['best_rank'] = max(h['best_rank'], 3)
        if not h['kw']:
            h['kw'] = 'MitoCarta3.0'

    results = []
    for axis, h in hits.items():
        nsrc = len(h['sources'])
        if 'mitocarta' in h['sources'] or nsrc >= 2 or h['best_rank'] >= 3:
            conf = 'high'
        elif h['best_rank'] == 2:
            conf = 'medium'
        else:
            conf = 'low'
        srcs = '+'.join(sorted(h['sources']))
        results.append((axis, f'{srcs}:{h["kw"]}', conf, nsrc, h['best_rank']))
    results.sort(key=lambda r: (-r[3], -r[4]))
    return [(a, s, c) for a, s, c, _, _ in results[:max_axes]]


# Backwards-compatible alias (v1 callers passed only GO).
def classify_by_go(go_cc='', go_bp='', go_mf='', max_axes=2):
    return classify_axes(go_cc, go_bp, go_mf, max_axes=max_axes)
