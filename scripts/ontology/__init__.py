"""Ontology-driven variant prioritization modules.

Layers:
  obo_loader     — generic OBO parser (HPO, Mondo, ...)
  onset_axis     — patient/disease onset on HPO Age-of-Onset axis (HP:0003674)
  organ_axis     — patient/disease organ axis on HP:0000118 top-level children
  disease_hierarchy — Mondo path → broad/family/specific/subtype/molecular
  pathway_annotate  — gene → Reactome pathway membership
  score_disease  — ranked disease hypothesis scoring
"""
