"""Organ-system axis — the *second* dimension that crosses the病態軸.

`pathway_concept.py` answers "which cellular SYSTEM is broken" (mechanism).
This module answers "which ORGAN does it show up in" (phenotype). Crossing
the two gives the 2-D convergence picture a clinician actually reasons in:
e.g. candidate genes that all break the connective-tissue system AND hit
skeleton + eye + heart → a fibrillinopathy-shaped patient.

Organ is inferred by keyword-matching HPO phenotype text (the gene's
Human_Pheno field, or the patient's HPO terms). A gene legitimately touches
several organs — pleiotropy is the rule in Mendelian disease — so this
returns ALL matching organs, not one.

Kept deliberately coarse (14 organ systems). The goal is a readable
convergence matrix, not fine phenotyping.
"""
from __future__ import annotations

# Ordered so the matrix columns read head-to-toe-ish. label → keywords.
ORGAN_AXES = {
    '神経 (neuro)': [
        'seizure', 'epilep', 'intellectual disab', 'developmental delay', 'brain',
        'cerebral', 'cerebellar', 'neurodevelopment', 'ataxia', 'hypotonia',
        'spastic', 'microcephaly', 'macrocephaly', 'encephalo', 'cognit', 'autis',
        'white matter', 'myelin', 'dystonia', 'neuropathy', 'polymicrogyria',
        'lissencephaly', 'regression', 'psychomotor',
    ],
    '頭蓋顔面 (craniofacial)': [
        'facial dysmorph', 'dysmorphic feature', 'cleft', 'micrognathia', 'palate',
        'craniosynostosis', 'abnormal facial', 'frontal bossing', 'hypertelorism',
        'midface',
    ],
    '眼 (ocular)': [
        'retin', 'ocular', 'cataract', 'optic', 'vision', 'blind', 'cornea',
        'glaucoma', 'nystagmus', 'strabismus', 'microphthalmia', 'coloboma',
        'ectopia lentis',
    ],
    '聴覚 (auditory)': [
        'hearing', 'deaf', 'auditory', 'cochlea', 'sensorineural',
    ],
    '心血管 (cardiovascular)': [
        'cardiomyopathy', 'cardiac', 'heart', 'aort', 'arrhythm', 'ventric',
        'atrial', 'valv', 'vascular', 'aneurysm', 'congenital heart', 'conduction',
        'tachycardia', 'qt',
    ],
    '呼吸 (respiratory)': [
        'pulmonary', 'lung', 'respiratory', 'airway', 'bronch', 'pneumon',
    ],
    '肝消化 (hepatic/GI)': [
        'hepat', 'liver', 'cholestasis', 'gastrointestinal', 'intestin', 'bowel',
        'feeding difficult', 'pancrea', 'diarrhea', 'hernia', 'biliary',
    ],
    '腎・泌尿 (renal/GU)': [
        'renal', 'kidney', 'nephro', 'glomerul', 'proteinuria', 'cystic kidney',
        'tubul', 'urinary', 'hematuria',
    ],
    '骨格 (skeletal)': [
        'skelet', 'bone', 'scoliosis', 'vertebr', 'limb', 'digit', 'dactyly',
        'joint', 'osteo', 'short stature', 'dysplasia', 'contracture',
        'fracture', 'arachnodactyly', 'kyphos', 'metaphys', 'epiphys',
    ],
    '筋 (muscular)': [
        'muscle weak', 'muscular', 'myopathy', 'myasthen', 'dystrophy',
        'rhabdomyo', 'myotonia', 'creatine kinase',
    ],
    '皮膚 (dermatologic)': [
        'skin', 'cutaneous', 'ichthyosis', 'keratoderma', 'nail', 'hair',
        'ectodermal', 'pigment', 'eczema', 'photosensit', 'cutis laxa',
    ],
    '血液 (hematologic)': [
        'anemia', 'anaemia', 'thrombocyt', 'neutropenia', 'pancytopenia',
        'bone marrow', 'bleeding', 'coagul', 'hemolyt', 'leukopenia',
        'thromb', 'petechiae',
    ],
    '免疫 (immune)': [
        'immunodefic', 'recurrent infection', 'immune', 'autoimmun',
        'autoinflamm', 'lymphaden', 'agammaglobulin', 'periodic fever',
    ],
    '内分泌・代謝 (endocrine/metabolic)': [
        'diabetes', 'thyroid', 'adrenal', 'hormone', 'endocrine', 'hypoglycemia',
        'metabolic acidosis', 'hyperammonemia', 'growth hormone', 'puberty',
        'hypogonad', 'obesity', 'genital', 'ambiguous',
    ],
}


def organs_for_text(text, max_organs=None):
    """Return the list of organ-system labels whose keywords appear in `text`
    (HPO phenotype names). Order follows ORGAN_AXES. Empty list if none match.
    """
    if not text:
        return []
    low = str(text).lower()
    out = []
    for organ, kws in ORGAN_AXES.items():
        for kw in kws:
            if kw in low:
                out.append(organ)
                break
    if max_organs is not None:
        out = out[:max_organs]
    return out
