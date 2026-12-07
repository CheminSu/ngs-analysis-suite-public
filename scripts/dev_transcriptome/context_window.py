"""Biological window of pathogenicity — estimated from HPO × onset.

  Age at diagnosis ≠ age of disease onset ≠ biological window of pathogenicity.

A 3-year-old diagnosed with a cortical malformation has a pathogenic window in
fetal weeks 8-25, not at age 3. This module turns the patient's HPO terms
(each optionally carrying its own onset), the stated onset, and the candidate
gene's disease onset into a *set of developmental stages with weights* that the
D (developmental expression) and I (isoform / exon PSI) components are
evaluated over (max over the window).

Per-term default windows come from the HPO hierarchy + term names:
  structural / morphological anomalies (malformation, aplasia, dysplasia,
  microcephaly, cleft, hypospadias, congenital heart ...) → fetal
  neonatal-functional (seizure, hypotonia, encephalopathy, apnea ...) → onset stage (default neonatal)
  neurodevelopmental (developmental delay, ID, autism, regression) → infant + child
  growth (short/tall stature), skeletal dysplasia phenotypes → fetal + child
Users can override any term in patient_context.json: {"hpo_onset": {"HP:0001250": "neonatal"}}.
"""
from __future__ import annotations

import re
from collections import OrderedDict

import resources as R

# keyword → stages (matched against lower-cased HPO term name)
_STRUCTURAL = ('morpholog', 'malformation', 'aplasia', 'hypoplasia', 'agenesis', 'dysplasia', 'dysgenesis',
               'microcephal', 'macrocephal', 'polymicrogyria', 'lissencephal', 'heterotopia', 'cleft', 'atresia',
               'hypospadias', 'congenital', 'tethered', 'coloboma', 'stenosis', 'septal defect', 'fusion',
               'absent', 'absence', 'duplicat', 'ectopic', 'hernia', 'cyst', 'anomaly', 'abnormality of the',
               'polydactyly', 'syndactyly', 'micrognathia', 'hypertelorism', 'dysmorph', 'holoprosencephaly',
               'corpus callosum', 'cerebellar hypoplasia', 'hydronephrosis', 'cryptorchid', 'heterotaxy')
_NEONATAL_FUNC = ('seizure', 'epilep', 'hypotonia', 'encephalopathy', 'apnea', 'feeding', 'respiratory distress',
                  'hypoglyc', 'jaundice', 'lactic', 'acidosis', 'hyperammon', 'infantile spasm', 'neonatal')
_NEURODEV = ('developmental delay', 'intellectual', 'autis', 'regression', 'speech', 'language', 'motor delay',
             'learning', 'behavio', 'attention', 'cognitive', 'psychomotor')
_CHILD = ('short stature', 'tall stature', 'obesity', 'puberty', 'scoliosis', 'ataxia', 'spastic', 'dystonia',
          'cardiomyopathy', 'hearing', 'retin', 'vision', 'nephrotic', 'proteinuria', 'hematuria')

# HPO ancestor → stages (checked before keywords)
_ANCESTOR_STAGES = OrderedDict([
    ('HP:0001197', ('fetal',)),                 # Abnormality of prenatal development or birth
    ('HP:0034057', ('fetal',)),                 # prenatal growth/ultrasound (if present)
    ('HP:0000271', ('fetal',)),                 # Abnormality of the face (dysmorphology)
    ('HP:0001627', ('fetal',)),                 # Abnormal heart morphology
    ('HP:0012443', ('fetal',)),                 # Abnormality of brain morphology
    ('HP:0000119', ('fetal',)),                 # genitourinary system (mostly structural)
    ('HP:0012759', ('infant', 'child')),        # Neurodevelopmental abnormality
    ('HP:0001250', ('neonatal', 'infant')),     # Seizure (refined by patient onset)
])


def term_window(hpo_id, name, onto, patient_stage='', override=None):
    """Return (stages tuple, reason) for one HPO term."""
    if override:
        return (override,), 'ユーザー指定'
    anc = onto.ancestors(hpo_id) if onto and onto.has(hpo_id) else {hpo_id}
    low = (name or '').lower()
    if any(k in low for k in _STRUCTURAL):
        return ('fetal',), '構造異常 → 胎児期 (形態形成の窓)'
    for a, st in _ANCESTOR_STAGES.items():
        if a in anc:
            if a == 'HP:0001250' and patient_stage:
                return (patient_stage,), f'発作: 患者発症時期 {patient_stage}'
            return st, f'HPO 上位 {a} ({onto.name(a) if onto else a})'
    if any(k in low for k in _NEONATAL_FUNC):
        return (patient_stage or 'neonatal',), '新生児期の機能的症状 (患者発症時期優先)'
    if any(k in low for k in _NEURODEV):
        return ('infant', 'child'), '神経発達症状 → 乳児〜小児'
    if any(k in low for k in _CHILD):
        return (patient_stage or 'child',), '小児期に顕在化する症状'
    return ((patient_stage,) if patient_stage else ()), '既定なし (患者発症時期のみ)'


def build_window(hpo_terms, onto, patient_stage='', overrides=None, explicit_window=None):
    """Return dict: stages→weight, plus per-term detail list.

    weight 1.0 for stages named by any term / patient onset; 0.5 for stages adjacent to those;
    explicit_window (list of stages) replaces the inference.
    """
    overrides = overrides or {}
    detail = []
    core = set()
    if explicit_window:
        core = {s for s in explicit_window if s in R.STAGE_ORD}
        detail.append({'hpo_id': '', 'hpo_name': '(explicit window)', 'stages': ','.join(sorted(core, key=R.STAGE_ORD.get)),
                       'reason': 'patient_context.json の window 指定'})
    else:
        for t in hpo_terms:
            name = onto.name(t) if onto else ''
            st, why = term_window(t, name, onto, patient_stage, overrides.get(t))
            core.update(s for s in st if s in R.STAGE_ORD)
            detail.append({'hpo_id': t, 'hpo_name': name, 'stages': ','.join(st), 'reason': why})
        if patient_stage in R.STAGE_ORD:
            core.add(patient_stage)
            detail.append({'hpo_id': '', 'hpo_name': '(patient onset)', 'stages': patient_stage, 'reason': '指定された発症時期'})
    weights = {}
    for s in core:
        weights[s] = 1.0
    for s in list(core):
        o = R.STAGE_ORD[s]
        for s2, o2 in R.STAGE_ORD.items():
            if abs(o2 - o) == 1 and s2 not in weights:
                weights[s2] = 0.5
    return weights, detail


def window_label(weights):
    if not weights:
        return ''
    core = [s for s, w in weights.items() if w >= 1.0]
    adj = [s for s, w in weights.items() if w < 1.0]
    core.sort(key=R.STAGE_ORD.get)
    adj.sort(key=R.STAGE_ORD.get)
    lab = '/'.join(R.STAGE_JA[s] for s in core)
    if adj:
        lab += ' (+隣接 ' + '/'.join(R.STAGE_JA[s] for s in adj) + ')'
    return lab


def window_score(profile, weights):
    """max over window of weight × profile[stage]/peak. Returns (score, stage_used, value)."""
    if not profile or not weights:
        return None, None, None
    mx = max(profile.values())
    best = None
    for s, w in weights.items():
        if s in profile:
            frac = (profile[s] / mx if mx > 0 else 0.0) * w
            if best is None or frac > best[0]:
                best = (frac, s, profile[s])
    if best is None:
        # no stage of the window measured → nearest measured stage to the core window
        core = [s for s, w in weights.items() if w >= 1.0] or list(weights)
        cand = sorted(profile, key=lambda x: min(abs(R.STAGE_ORD[x] - R.STAGE_ORD[c]) for c in core))
        s = cand[0]
        return (profile[s] / mx if mx > 0 else 0.0) * 0.5, s, profile[s]
    return best
