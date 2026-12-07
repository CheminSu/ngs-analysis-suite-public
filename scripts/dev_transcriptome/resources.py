"""Age / Tissue / Isoform-aware variant annotation — resource paths & loaders.

The processed resource bundle lives in RES_DIR (default:
/data/extradrive3/reference/dev_transcriptome). `build_dev_resources.py`
creates it from public downloads; this module only *reads* it.

Every table is TSV (gzip). Loaders return pandas DataFrames and cache them per
process. Missing tables are tolerated (loader returns None) so the annotator can
degrade gracefully and report which layer was unavailable.
"""
from __future__ import annotations

import os
import gzip
import json
import functools

import pandas as pd

RES_DIR = os.environ.get('DEV_TRANSCRIPTOME_DIR',
                         '/data/extradrive3/reference/dev_transcriptome')
RAW_DIR = os.path.join(RES_DIR, 'raw')

FILES = {
    'mane':               'mane.tsv.gz',
    'appris':             'appris.tsv.gz',
    'gencode_v44_exons':  'gencode_v44_exons.tsv.gz',
    'gencode_v44_tx':     'gencode_v44_transcripts.tsv.gz',
    'gencode_v26_exons':  'gencode_v26_exons.tsv.gz',
    'gencode_v26_tx':     'gencode_v26_transcripts.tsv.gz',
    'gtex_gene':          'gtex_v8_gene_median_tpm.tsv.gz',
    'gtex_tx':            'gtex_v8_transcript_median_tpm.tsv.gz',
    'brainspan_gene':     'brainspan_gene_stage_rpkm.tsv.gz',
    'brainspan_exon':     'brainspan_exon_stage_rpkm.tsv.gz',
    'evodevo_gene':       'evodevo_gene_organ_stage_rpkm.tsv.gz',
    'hpo_gene_onset':     'hpo_gene_onset.tsv.gz',
    'fetal_celltype':     'fetal_cortex_celltype_pct.tsv.gz',
    'versions':           'versions.json',
}

# ── Developmental stage axis (5 clinical buckets + finer labels) ─────────────
# Clinical axis used for onset matching: fetal / neonatal / infant / child / adult
STAGES = ['fetal', 'neonatal', 'infant', 'child', 'adolescent', 'adult']
STAGE_JA = {'fetal': '胎児', 'neonatal': '新生児', 'infant': '乳児',
            'child': '小児', 'adolescent': '思春期', 'adult': '成人'}

# HPO onset term → stage bucket (patient onset & disease onset both map here)
ONSET_HP_TO_STAGE = {
    'HP:0030674': 'fetal',      # Antenatal onset
    'HP:0011460': 'fetal',      # Embryonal onset
    'HP:0011461': 'fetal',      # Fetal onset
    'HP:0034199': 'fetal',      # Late first trimester onset
    'HP:0034198': 'fetal',      # Second trimester onset
    'HP:0034197': 'fetal',      # Third trimester onset
    'HP:0003577': 'neonatal',   # Congenital onset (present at birth → neonatal expression window)
    'HP:0003623': 'neonatal',   # Neonatal onset
    'HP:0003593': 'infant',     # Infantile onset
    'HP:0011463': 'child',      # Childhood onset
    'HP:0003621': 'adolescent', # Juvenile onset
    'HP:0003581': 'adult',      # Adult onset
    'HP:0011462': 'adult',      # Young adult onset
    'HP:0025708': 'adult',      # Early young adult onset
    'HP:0025709': 'adult',      # Intermediate young adult onset
    'HP:0025710': 'adult',      # Late young adult onset
    'HP:0003596': 'adult',      # Middle age onset
    'HP:0003584': 'adult',      # Late onset
}
STAGE_ORD = {s: i for i, s in enumerate(STAGES)}

# ── Tissue axis: HPO top-level organ system → expression tissue groups ──────
# Each tissue group names the GTEx v8 SMTSD columns, the evodevo organ and the
# BrainSpan flag used to fetch expression.
TISSUE_GROUPS = {
    'brain': {
        'ja': '脳',
        'gtex': ['Brain - Cortex', 'Brain - Frontal Cortex (BA9)', 'Brain - Cerebellum',
                 'Brain - Cerebellar Hemisphere', 'Brain - Hippocampus', 'Brain - Amygdala',
                 'Brain - Anterior cingulate cortex (BA24)', 'Brain - Caudate (basal ganglia)',
                 'Brain - Hypothalamus', 'Brain - Nucleus accumbens (basal ganglia)',
                 'Brain - Putamen (basal ganglia)', 'Brain - Spinal cord (cervical c-1)',
                 'Brain - Substantia nigra'],
        'evodevo': ['Brain', 'Cerebellum'], 'brainspan': True,
    },
    'heart': {'ja': '心臓', 'gtex': ['Heart - Left Ventricle', 'Heart - Atrial Appendage'],
              'evodevo': ['Heart'], 'brainspan': False},
    'liver': {'ja': '肝臓', 'gtex': ['Liver'], 'evodevo': ['Liver'], 'brainspan': False},
    'kidney': {'ja': '腎臓', 'gtex': ['Kidney - Cortex', 'Kidney - Medulla'],
               'evodevo': ['Kidney'], 'brainspan': False},
    'muscle': {'ja': '骨格筋', 'gtex': ['Muscle - Skeletal'], 'evodevo': [], 'brainspan': False},
    'testis': {'ja': '精巣', 'gtex': ['Testis'], 'evodevo': ['Testis'], 'brainspan': False},
    'ovary': {'ja': '卵巣', 'gtex': ['Ovary'], 'evodevo': ['Ovary'], 'brainspan': False},
    'lung': {'ja': '肺', 'gtex': ['Lung'], 'evodevo': [], 'brainspan': False},
    'skin': {'ja': '皮膚', 'gtex': ['Skin - Sun Exposed (Lower leg)', 'Skin - Not Sun Exposed (Suprapubic)'],
             'evodevo': [], 'brainspan': False},
    'blood_immune': {'ja': '血液・免疫', 'gtex': ['Whole Blood', 'Spleen', 'Cells - EBV-transformed lymphocytes'],
                     'evodevo': [], 'brainspan': False},
    'gi': {'ja': '消化管', 'gtex': ['Colon - Transverse', 'Small Intestine - Terminal Ileum', 'Stomach',
                                  'Esophagus - Mucosa'], 'evodevo': [], 'brainspan': False},
    'pancreas': {'ja': '膵臓', 'gtex': ['Pancreas'], 'evodevo': [], 'brainspan': False},
    'endocrine': {'ja': '内分泌', 'gtex': ['Thyroid', 'Adrenal Gland', 'Pituitary'], 'evodevo': [], 'brainspan': False},
    'adipose': {'ja': '脂肪', 'gtex': ['Adipose - Subcutaneous', 'Adipose - Visceral (Omentum)'],
                'evodevo': [], 'brainspan': False},
    'vascular': {'ja': '血管', 'gtex': ['Artery - Aorta', 'Artery - Coronary', 'Artery - Tibial'],
                 'evodevo': [], 'brainspan': False},
    'fibroblast': {'ja': '線維芽細胞(骨格/結合組織の代替)', 'gtex': ['Cells - Cultured fibroblasts'],
                   'evodevo': [], 'brainspan': False},
}

# HPO top-level (children of HP:0000118 Phenotypic abnormality) → tissue groups.
# Multi-mapping is intended (pleiotropy). Systems without a bulk-RNA proxy map to [].
HPO_SYSTEM_TO_TISSUE = {
    'HP:0000707': ['brain'],                 # Abnormality of the nervous system
    'HP:0001626': ['heart', 'vascular'],     # cardiovascular system
    'HP:0000119': ['kidney'],                # genitourinary system
    'HP:0000079': ['kidney'],                # urinary system
    'HP:0000078': ['testis', 'ovary'],       # genital system
    'HP:0025031': ['gi', 'liver', 'pancreas'],  # digestive system
    'HP:0001392': ['liver'],                 # liver
    'HP:0001939': ['liver'],                 # metabolism/homeostasis
    'HP:0003011': ['muscle'],                # musculature
    'HP:0000924': ['fibroblast'],            # skeletal system (no bulk bone in GTEx)
    'HP:0001871': ['blood_immune'],          # blood and blood-forming tissues
    'HP:0002715': ['blood_immune'],          # immune system
    'HP:0002086': ['lung'],                  # respiratory system
    'HP:0001574': ['skin'],                  # integument
    'HP:0000818': ['endocrine'],             # endocrine system
    'HP:0000478': [],                        # eye (no GTEx bulk retina)
    'HP:0000598': [],                        # ear
    'HP:0000152': ['fibroblast'],            # head and neck (craniofacial)
    'HP:0040064': ['fibroblast'],            # limbs
    'HP:0001507': [],                        # growth
    'HP:0001197': [],                        # prenatal development / birth
    'HP:0002664': [],                        # neoplasm
    'HP:0000769': ['skin'],                  # breast
    'HP:0001608': [],                        # voice
    'HP:0045027': ['gi'],                    # thoracic cavity
    'HP:0025354': [],                        # cellular phenotype
    'HP:0025142': [],                        # constitutional symptom
}

# ── Cell-type axis (fetal cortex, Polioudakis 2019 clusters) ────────────────
CELLTYPE_JA = {'vRG': '脳室帯放射状グリア', 'oRG': '外側放射状グリア', 'PgS': '分裂前駆細胞(S)', 'PgG2M': '分裂前駆細胞(G2/M)',
               'IP': '中間前駆細胞', 'ExN': '移動中興奮性ニューロン', 'ExM': '成熟中興奮性ニューロン', 'ExM-U': '上層興奮性ニューロン',
               'ExDp1': '深層興奮性ニューロン1', 'ExDp2': '深層興奮性ニューロン2', 'InMGE': 'MGE 介在ニューロン', 'InCGE': 'CGE 介在ニューロン',
               'OPC': 'オリゴデンドロサイト前駆', 'End': '血管内皮', 'Per': '周皮細胞', 'Mic': 'ミクログリア'}
# phenotype keyword (HPO name, lower-case) → relevant fetal cortical cell types
HPO_KEYWORD_TO_CELLTYPES = [
    (('microcephal', 'macrocephal', 'cortical malformation', 'lissencephal', 'polymicrogyria', 'heterotopia', 'brain morphology',
      'agenesis of the corpus callosum', 'cerebral', 'ventriculomegaly', 'hydrocephal'), ('vRG', 'oRG', 'PgS', 'PgG2M', 'IP', 'ExN')),
    (('seizure', 'epilep', 'encephalopathy', 'infantile spasm', 'hypsarrhythmia'), ('ExM', 'ExM-U', 'ExDp1', 'ExDp2', 'InMGE', 'InCGE')),
    (('intellectual', 'developmental delay', 'autis', 'speech', 'language', 'cognitive', 'regression', 'behavio'),
     ('ExM', 'ExM-U', 'ExDp1', 'ExDp2', 'InMGE', 'InCGE', 'IP')),
    (('hypotonia', 'spastic', 'dystonia', 'ataxia', 'motor'), ('ExDp1', 'ExDp2', 'ExM')),
    (('leukodystrophy', 'white matter', 'myelin', 'hypomyelin'), ('OPC',)),
    (('vascular', 'stroke', 'aneurysm', 'moyamoya', 'hemorrhage', 'calcification'), ('End', 'Per')),
    (('inflamm', 'immune', 'microglia', 'interferon'), ('Mic',)),
    (('tethered cord', 'spinal', 'neural tube', 'spina bifida'), ('vRG', 'ExN')),
]


def celltypes_for_hpo(names):
    """names: iterable of HPO term names → ordered list of relevant fetal cortical cell types."""
    out = []
    for n in names:
        low = (n or '').lower()
        for kws, cts in HPO_KEYWORD_TO_CELLTYPES:
            if any(k in low for k in kws):
                out.extend(c for c in cts if c not in out)
    return out


# GTEx SMTSD → tissue group (reverse index)
GTEX_TISSUE_TO_GROUP = {}
for _g, _d in TISSUE_GROUPS.items():
    for _t in _d['gtex']:
        GTEX_TISSUE_TO_GROUP[_t] = _g


def path(key):
    return os.path.join(RES_DIR, FILES[key])


def available():
    return {k: os.path.exists(path(k)) for k in FILES}


@functools.lru_cache(maxsize=None)
def load(key, **kw):
    p = path(key)
    if not os.path.exists(p):
        return None
    if key == 'versions':
        with open(p) as fh:
            return json.load(fh)
    return pd.read_csv(p, sep='\t', low_memory=False, **kw)


def strip_version(tid):
    if not isinstance(tid, str):
        return tid
    return tid.split('.')[0]
