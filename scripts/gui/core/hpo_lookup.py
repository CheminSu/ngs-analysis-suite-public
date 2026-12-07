#!/usr/bin/env python3
"""
HPO日本語検索エンジン
=====================
日本語/英語/HP:IDからHPO termを検索する。
difflib fuzzy matchと部分文字列マッチを組み合わせて候補を返す。
"""

import csv
import difflib
import os
import re


class HPOTerm:
    """Single HPO term with Japanese translation."""
    __slots__ = ("hpo_id", "name_en", "name_ja", "synonyms_ja")

    def __init__(self, hpo_id, name_en, name_ja, synonyms_ja):
        self.hpo_id = hpo_id
        self.name_en = name_en
        self.name_ja = name_ja
        self.synonyms_ja = synonyms_ja  # list of str

    def __repr__(self):
        return f"HPOTerm({self.hpo_id}, {self.name_ja or self.name_en})"


class HPOJapaneseLookup:
    """Offline Japanese-to-HPO lookup engine."""

    def __init__(self, data_path=None):
        if data_path is None:
            data_path = os.path.join(
                os.path.dirname(__file__), "data", "hpo_ja.tsv"
            )
        self.data_path = data_path
        self.terms = []
        self._id_index = {}       # "HP:XXXXXXX" -> HPOTerm
        self._ja_to_term = {}     # ja_string -> HPOTerm
        self._en_to_term = {}     # en_name_lower -> HPOTerm
        self._all_ja_strings = [] # for difflib fuzzy matching
        self._loaded = False

    def load(self):
        """Load dictionary from TSV file."""
        if self._loaded:
            return True
        if not os.path.exists(self.data_path):
            return False

        with open(self.data_path, "r", encoding="utf-8") as f:
            reader = csv.reader(f, delimiter="\t")
            next(reader)  # skip header
            for row in reader:
                if len(row) < 3:
                    continue
                hpo_id = row[0]
                name_en = row[1]
                name_ja = row[2]
                synonyms_ja = row[3].split("|") if len(row) > 3 and row[3] else []

                term = HPOTerm(hpo_id, name_en, name_ja, synonyms_ja)
                self.terms.append(term)
                self._id_index[hpo_id] = term

                # Index Japanese name
                if name_ja:
                    self._ja_to_term[name_ja] = term
                    self._all_ja_strings.append(name_ja)

                # Index Japanese synonyms
                for syn in synonyms_ja:
                    if syn:
                        self._ja_to_term[syn] = term
                        self._all_ja_strings.append(syn)

                # Index English name
                self._en_to_term[name_en.lower()] = term

        self._loaded = True
        return True

    def get_term(self, hpo_id):
        """Get term by HPO ID."""
        if not self._loaded:
            self.load()
        return self._id_index.get(hpo_id)

    def search(self, query, max_results=10):
        """Search for HPO terms matching query.

        Args:
            query: Japanese text, English text, or HP:ID
            max_results: max number of results

        Returns:
            list of (HPOTerm, score) tuples sorted by relevance
        """
        if not self._loaded:
            self.load()

        query = query.strip()
        if not query:
            return []

        results = []
        seen_ids = set()

        def _add(term, score):
            if term.hpo_id not in seen_ids:
                results.append((term, score))
                seen_ids.add(term.hpo_id)

        # 1. Direct HP:ID match
        if re.match(r"^HP:\d+", query, re.IGNORECASE):
            upper = query.upper()
            # Try exact match
            term = self._id_index.get(upper)
            if term:
                return [(term, 1.0)]
            # Try partial ID match (prefix)
            for hpo_id, term in self._id_index.items():
                if hpo_id.startswith(upper):
                    _add(term, 0.9)
                    if len(results) >= max_results:
                        break
            if results:
                return results[:max_results]

        # 2. Exact Japanese match
        term = self._ja_to_term.get(query)
        if term:
            _add(term, 1.0)

        # 3. Japanese substring match
        query_len = len(query)
        for ja_str, term in self._ja_to_term.items():
            if term.hpo_id in seen_ids:
                continue
            if query in ja_str:
                score = 0.6 + 0.2 * (query_len / len(ja_str))
                _add(term, score)
            elif ja_str in query:
                score = 0.6 + 0.2 * (len(ja_str) / query_len)
                _add(term, score)

        # 4. difflib fuzzy match on Japanese strings
        if len(results) < max_results:
            close = difflib.get_close_matches(
                query, self._all_ja_strings,
                n=max_results * 2, cutoff=0.4
            )
            for match_str in close:
                term = self._ja_to_term[match_str]
                if term.hpo_id not in seen_ids:
                    ratio = difflib.SequenceMatcher(
                        None, query, match_str
                    ).ratio()
                    _add(term, ratio * 0.7)

        # 5. English substring match
        if len(results) < max_results:
            query_lower = query.lower()
            for en_text, term in self._en_to_term.items():
                if term.hpo_id in seen_ids:
                    continue
                if query_lower in en_text:
                    score = 0.3 + 0.2 * (len(query_lower) / len(en_text))
                    _add(term, score)
                    if len(results) >= max_results * 2:
                        break

        results.sort(key=lambda x: x[1], reverse=True)
        return results[:max_results]


if __name__ == "__main__":
    lookup = HPOJapaneseLookup()
    lookup.load()
    print(f"Loaded {len(lookup.terms)} terms")

    test_queries = ["知的障害", "てんかん", "小頭症", "HP:0001250", "seizure", "難聴"]
    for q in test_queries:
        print(f"\n--- Query: {q} ---")
        for term, score in lookup.search(q, max_results=5):
            ja = term.name_ja or ""
            print(f"  {score:.2f}  {term.hpo_id}  {ja}  ({term.name_en})")
