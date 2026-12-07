"""HPO Age-of-Onset axis (HP:0003674 subtree).

Provides:
  ONSET_TERMS         — canonical onset HP id → (label, ord) map
  parse_patient_onset(text)        — "neonatal" / "5y" / "HP:0003593" → HP id
  extract_disease_onset(hpo_text)  — pull onset HP id(s) from a Human_Pheno
                                     pipe-delimited HPO term list
  onset_match(patient_id, disease_id, onto)  — score in [0,1]

Patient onset and disease onset both live on the same axis so the score
collapses to ordinal distance / max_distance.
"""
from __future__ import annotations

import re

# Canonical onset terms, ordered by age. Each entry: HP id → (label, ord).
# ord is the integer used for distance scoring. The "level" column (0..5)
# collapses adult subdivisions back to a single bucket so neonatal vs young
# adult doesn't get penalised the same as neonatal vs late-onset.
ONSET_TERMS = {
    # Congenital sits beside Neonatal in HPO (both are children of Onset).
    # We give it ord=0 so "present at birth" lines up earlier than neonatal.
    'HP:0003577': ('Congenital onset', 0),
    'HP:0003623': ('Neonatal onset',   1),
    'HP:0003593': ('Infantile onset',  2),
    'HP:0011463': ('Childhood onset',  3),
    'HP:0003621': ('Juvenile onset',   4),
    'HP:0003581': ('Adult onset',      5),
    'HP:0011462': ('Young adult onset', 6),
    'HP:0003596': ('Middle age onset', 7),
    'HP:0003584': ('Late onset',       8),
}
ONSET_ROOT = 'HP:0003674'  # Onset (parent of all of the above)
_MAX_ORD = max(o for _, o in ONSET_TERMS.values())

# Reverse: name (lower) → HP id, including a few clinical aliases used in
# samplesheets / talks.
_NAME_TO_ID = {label.lower(): hp for hp, (label, _) in ONSET_TERMS.items()}
_NAME_TO_ID.update({
    'congenital':  'HP:0003577',
    'neonatal':    'HP:0003623',
    'infant':      'HP:0003593',
    'infantile':   'HP:0003593',
    'child':       'HP:0011463',
    'childhood':   'HP:0011463',
    'juvenile':    'HP:0003621',
    'adolescent':  'HP:0003621',
    'adult':       'HP:0003581',
    'young adult': 'HP:0011462',
    'middle age':  'HP:0003596',
    'middle aged': 'HP:0003596',
    'late':        'HP:0003584',
    'late onset':  'HP:0003584',
    'elderly':     'HP:0003584',
})


# Age (years) thresholds — pick the first bucket whose upper bound is exceeded.
# Definitions follow the HPO Age-of-Onset cheat sheet.
def _onset_from_age_years(years: float) -> str:
    if years < 28 / 365:
        return 'HP:0003623'    # Neonatal (<28d)
    if years < 1:
        return 'HP:0003593'    # Infantile
    if years < 5:
        return 'HP:0011463'    # Childhood
    if years < 16:
        return 'HP:0003621'    # Juvenile
    if years < 40:
        return 'HP:0011462'    # Young adult
    if years < 60:
        return 'HP:0003596'    # Middle age
    return 'HP:0003584'        # Late


_AGE_RE = re.compile(r'^\s*(\d+(?:\.\d+)?)\s*(d|day|days|w|wk|wks|week|weeks|m|mo|month|months|y|yr|yrs|year|years)?\s*$',
                     re.IGNORECASE)


def parse_patient_onset(text):
    """Parse a patient onset string into a canonical onset HP id.

    Accepts:
      - HP:0003593 (any onset HP id; alt_ids are NOT resolved here, give primary)
      - "neonatal", "infantile", "childhood", ..., "adult", "late"
      - "5y", "3 months", "21d", "0.5y" → bucketed via _onset_from_age_years
      - "" / None → returns ''

    Returns a primary HP id, or '' if unparseable.
    """
    if not text:
        return ''
    t = str(text).strip()
    # 1. Direct HP id
    if t.upper().startswith('HP:'):
        u = t.upper()
        return u if u in ONSET_TERMS else u  # caller can validate

    # 2. Lexical match (name or alias)
    lower = t.lower()
    if lower in _NAME_TO_ID:
        return _NAME_TO_ID[lower]
    # Try contains-match for free-text inputs like "infantile-onset" or
    # "early childhood".
    for k, hp in _NAME_TO_ID.items():
        if k in lower:
            return hp

    # 3. Numeric age
    m = _AGE_RE.match(t)
    if m:
        n = float(m.group(1))
        unit = (m.group(2) or 'y').lower()
        if unit in ('d', 'day', 'days'):
            years = n / 365.0
        elif unit in ('w', 'wk', 'wks', 'week', 'weeks'):
            years = n / 52.0
        elif unit in ('m', 'mo', 'month', 'months'):
            years = n / 12.0
        else:
            years = n
        return _onset_from_age_years(years)

    return ''


def extract_disease_onset(human_pheno):
    """Return (chosen_hp_id, all_onset_hp_ids) from a Human_Pheno string.

    Human_Pheno is typically pipe-separated names: 'Seizure | Infantile onset
    | Congenital onset | ...'. We pick the *earliest* onset present (smallest
    ord), since most disease summaries cite the youngest documented onset.
    Returns ('', []) if no onset term is found.
    """
    if not human_pheno:
        return '', []
    chunks = [c.strip() for c in str(human_pheno).split('|')]
    found = []
    for chunk in chunks:
        # Match "Neonatal onset" / "Infantile onset" / etc as a *standalone*
        # term. Names like "Neonatal hypotonia" must NOT match — we only
        # accept exact matches against the ONSET_TERMS labels.
        for hp, (label, _) in ONSET_TERMS.items():
            if chunk.lower() == label.lower():
                found.append(hp)
                break
    if not found:
        return '', []
    # Earliest = smallest ord
    chosen = min(found, key=lambda h: ONSET_TERMS[h][1])
    return chosen, found


def onset_match(patient_hp, disease_hp):
    """Return a 0..1 score, 1 == exact match.

    If either side is missing, returns None (caller decides default). For
    adult subdivisions vs the parent 'Adult onset' we count distance only on
    the precise-ord scale, so 'Adult onset' (ord=5) vs 'Late onset' (ord=8)
    is penalised (0.625) — appropriate, since the adult bucket is broad.
    """
    if not patient_hp or not disease_hp:
        return None
    if patient_hp not in ONSET_TERMS or disease_hp not in ONSET_TERMS:
        return None
    if patient_hp == disease_hp:
        return 1.0
    pa = ONSET_TERMS[patient_hp][1]
    da = ONSET_TERMS[disease_hp][1]
    return 1.0 - abs(pa - da) / float(_MAX_ORD)


def onset_label(hp_id):
    if not hp_id:
        return ''
    rec = ONSET_TERMS.get(hp_id)
    return rec[0] if rec else hp_id


def onset_ord(hp_id):
    if not hp_id:
        return None
    rec = ONSET_TERMS.get(hp_id)
    return rec[1] if rec else None
