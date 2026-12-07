"""Minimal OBO parser for HPO / Mondo / similar ontologies.

Returns nodes with id, name, parents (is_a), and provides ancestor closure.
Only the fields we actually need — no rdflib / obonet dependency.
"""
from __future__ import annotations

import re
from collections import defaultdict
from functools import lru_cache


_TERM_BLOCK = re.compile(r'^\[Term\]\s*$', re.MULTILINE)


class Ontology:
    def __init__(self, terms, parents):
        # terms: dict[id] = {'name': str, 'is_obsolete': bool, 'alt_ids': set[str]}
        # parents: dict[child_id] = set[parent_id]
        self.terms = terms
        self.parents = parents
        self._children = None
        self._ancestor_cache = {}

    @property
    def children(self):
        if self._children is None:
            c = defaultdict(set)
            for child, ps in self.parents.items():
                for p in ps:
                    c[p].add(child)
            self._children = c
        return self._children

    def name(self, hpo_id):
        t = self.terms.get(hpo_id)
        return t['name'] if t else ''

    def has(self, hpo_id):
        return hpo_id in self.terms

    def ancestors(self, hpo_id, include_self=True):
        """Return set of ancestor ids (closure of is_a)."""
        if hpo_id in self._ancestor_cache:
            base = self._ancestor_cache[hpo_id]
        else:
            seen = set()
            stack = [hpo_id]
            while stack:
                cur = stack.pop()
                for p in self.parents.get(cur, ()):
                    if p in seen:
                        continue
                    seen.add(p)
                    stack.append(p)
            self._ancestor_cache[hpo_id] = seen
            base = seen
        return (base | {hpo_id}) if include_self else set(base)

    def descendants(self, hpo_id, include_self=True):
        """Return set of descendant ids (closure of inverse is_a)."""
        seen = set()
        stack = [hpo_id]
        while stack:
            cur = stack.pop()
            for ch in self.children.get(cur, ()):
                if ch in seen:
                    continue
                seen.add(ch)
                stack.append(ch)
        return (seen | {hpo_id}) if include_self else seen


def load_obo(path):
    """Parse a .obo file. Returns Ontology object."""
    with open(path, encoding='utf-8') as fh:
        body = fh.read()

    # Resolve alt_id → primary on the fly so callers can use either.
    alt_to_primary = {}
    terms = {}
    parents = defaultdict(set)

    blocks = body.split('\n[Term]\n')
    # First block before any [Term] is the header — skip.
    for block in blocks[1:]:
        # block looks like:
        #   id: HP:...\nname: ...\n... \n\n[Typedef]... — strip at next bracket.
        chunk = block.split('\n[', 1)[0]
        rec = {'id': None, 'name': '', 'is_obsolete': False, 'alt_ids': set(), 'is_a': set()}
        for line in chunk.split('\n'):
            if not line or ':' not in line:
                continue
            key, _, val = line.partition(': ')
            val = val.strip()
            if key == 'id':
                rec['id'] = val
            elif key == 'name':
                rec['name'] = val
            elif key == 'is_obsolete' and val == 'true':
                rec['is_obsolete'] = True
            elif key == 'alt_id':
                rec['alt_ids'].add(val)
            elif key == 'is_a':
                # 'HP:0000118 ! Phenotypic abnormality'
                parent_id = val.split(' ! ')[0].strip()
                rec['is_a'].add(parent_id)
        if not rec['id'] or rec['is_obsolete']:
            continue
        terms[rec['id']] = {
            'name': rec['name'],
            'is_obsolete': False,
            'alt_ids': rec['alt_ids'],
        }
        for aid in rec['alt_ids']:
            alt_to_primary[aid] = rec['id']
        for p in rec['is_a']:
            parents[rec['id']].add(p)

    # Resolve any parent that is actually an alt_id.
    for cid, ps in list(parents.items()):
        new_ps = {alt_to_primary.get(p, p) for p in ps}
        parents[cid] = new_ps

    # Expose alt_to_primary on the Ontology via terms — caller can resolve
    # an alt id by checking alt_to_primary first.
    onto = Ontology(terms, dict(parents))
    onto.alt_to_primary = alt_to_primary
    return onto


def resolve_id(onto, raw_id):
    """Map an alt_id to its primary id; pass through if already primary."""
    if not raw_id:
        return raw_id
    if onto.has(raw_id):
        return raw_id
    return getattr(onto, 'alt_to_primary', {}).get(raw_id, raw_id)
