"""Additional context layers for spatiotemporal phenotype-to-variant prioritization.

  celltype    — fetal cortical cell types (Polioudakis 2019; % cells expressing)            [OBSERVED]
  mechanism   — variant consequence × known disease mechanism (HI / LoF / DN / GOF / AR)     [PHENOTYPE/MECHANISM]
  hpo_sim     — semantic similarity patient HPO ↔ gene HPO annotations (ancestor Jaccard)    [PHENOTYPE]
  phasing     — cis / trans of ≥2 candidate variants in one gene from WhatsHap phased VCF    [PATIENT]
  trajectory  — fine-grained developmental trajectory (evodevo weeks) + temporal concordance [OBSERVED]
"""
from __future__ import annotations

import glob
import math
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd

import resources as R

FLOOR = 0.25   # "低発現 ≠ 除外": bulk-derived context scores never drop below this


# ───────────────────────── cell type ─────────────────────────
class CellTypeLayer:
    def __init__(self):
        df = R.load('fetal_celltype')
        self.by_gene = {}
        self.cols = []
        if df is not None:
            self.cols = [c for c in df.columns if c not in ('gene_id', 'gene_name')]
            for r in df.to_dict('records'):
                self.by_gene[r['gene_id']] = r
                self.by_gene.setdefault(r['gene_name'], r)

    def available(self):
        return bool(self.by_gene)

    def score(self, gene_id, symbol, celltypes):
        """Return (score 0-1, note, profile dict). None if layer unavailable or no relevant cell types."""
        if not self.by_gene or not celltypes:
            return None, '', {}
        r = self.by_gene.get(gene_id) or self.by_gene.get(symbol)
        prof = {}
        if r is not None:
            for c in self.cols:
                v = r.get(c)
                if v is not None and not (isinstance(v, float) and math.isnan(v)):
                    prof[c] = float(v)
        rel = {c: prof[c] for c in celltypes if c in prof}
        if not prof:
            return None, '胎児皮質 scRNA で全クラスター検出 <10% (未測定扱い; 除外条件にしない)', {}
        if not rel:
            top = max(prof, key=prof.get)
            return FLOOR, f'関連 cell type では <10%; 他: {top} {prof[top]:.0f}%', prof
        best = max(rel, key=rel.get)
        sc = max(FLOOR, min(1.0, rel[best] / 50.0))   # 50% of cells expressing → 1.0
        return sc, f'{best} {rel[best]:.0f}% of cells' + (f' (最大 {max(prof, key=prof.get)} {max(prof.values()):.0f}%)' if max(prof.values()) > rel[best] else ''), prof


# ───────────────────────── disease mechanism ─────────────────────────
LOF_CSQ = ('stop_gained', 'frameshift_variant', 'splice_donor_variant', 'splice_acceptor_variant', 'start_lost', 'transcript_ablation')


def mechanism_score(consequence, nmd_status, carry, csq, zygosity='', phase=''):
    """variant consequence × known gene mechanism → (score 0-1, note).

    Sources: report Gene_Mechanism / Mechanism_Variant / Inheritance_Mechanism / MOI (integrated report),
    ClinGen haploinsufficiency score, gnomAD pLI / LOEUF (VEP dbNSFP gene fields).
    """
    cons = consequence or ''
    gm = (carry.get('Gene_Mechanism') or carry.get('Mechanism_Gene') or '').lower()
    mv = (carry.get('Mechanism_Variant') or '').lower()
    im = (carry.get('Inheritance_Mechanism') or '').lower()
    moi = (carry.get('MOI') or '').upper()
    hi = csq.get('ClinGen_Haploinsufficiency_Score') or ''
    pli = _f(csq.get('gnomAD_pLI'))
    loeuf = _f(csq.get('gnomAD_LOEUF'))
    lof_intolerant = ('3' in str(hi)) or (pli is not None and pli >= 0.9) or (loeuf is not None and loeuf < 0.35) or 'lof-intolerant' in gm or 'haploinsuff' in gm
    dn_gof = any(k in gm for k in ('dn', 'dominant-negative', 'dominant negative', 'gof', 'gain')) or any(k in mv for k in ('dn', 'gof', 'gain'))
    is_lof = any(c in cons for c in LOF_CSQ)
    is_mis = 'missense' in cons or 'inframe' in cons
    ar_only = moi in ('AR', 'XLR') and 'AD' not in moi
    het = str(zygosity).lower().startswith('het') or zygosity in ('0/1', '0|1', '1|0')
    notes = []
    if is_lof:
        if nmd_status and nmd_status.startswith('NMD escape'):
            if dn_gof:
                s = 0.9; notes.append('NMD 回避の短縮蛋白 × DN/GOF 機序 → 毒性短縮蛋白として整合')
            elif lof_intolerant:
                s = 0.6; notes.append('NMD 回避 (短縮蛋白残存) × HI 遺伝子 → HI としては不確実')
            else:
                s = 0.5; notes.append('NMD 回避、機序不明')
        else:
            if lof_intolerant:
                s = 1.0; notes.append('LoF (NMD) × LoF 不耐性/HI 遺伝子 → haploinsufficiency と整合')
            elif dn_gof and not ar_only:
                s = 0.4; notes.append('LoF だが既知機序は DN/GOF → LoF では説明しにくい')
            elif ar_only:
                s = 1.0 if (phase == 'trans' or not het) else 0.5
                notes.append('AR 遺伝子の LoF' + (' (trans/ホモで biallelic)' if s == 1.0 else ' (het; 第 2 ヒット未確認)'))
            else:
                s = 0.7; notes.append('LoF、遺伝子の LoF 機序は未確立')
    elif is_mis:
        if dn_gof:
            s = 1.0; notes.append('missense × DN/GOF 機序 → 整合')
        elif ar_only:
            s = 1.0 if (phase == 'trans' or not het) else 0.5
            notes.append('AR 遺伝子の missense' + (' (biallelic)' if s == 1.0 else ' (het; 第 2 ヒット未確認)'))
        elif lof_intolerant:
            s = 0.7; notes.append('missense × HI 遺伝子 → LoF 型 missense なら整合 (機能喪失の確認要)')
        else:
            s = 0.6; notes.append('missense、機序未確立')
    else:
        s = 0.5; notes.append('非 coding / splice region: 機序は転写産物レベルで評価')
    if 'carrier' in im and s > 0.5:
        s = 0.5; notes.append('レポート判定 carrier')
    return s, '; '.join(notes)


def _f(x):
    try:
        if x is None or x == '' or x == '.':
            return None
        return float(str(x).split('&')[0])
    except ValueError:
        return None


# ───────────────────────── HPO semantic similarity ─────────────────────────
class HpoSimilarity:
    """Best-match-average similarity between patient HPO terms and a gene's HPO annotations.

    term similarity = Jaccard of ancestor sets restricted to the phenotypic abnormality subtree,
    weighted so that sharing deep (specific) ancestors counts more than sharing 'Abnormality of X'.
    """
    ROOT = 'HP:0000118'

    def __init__(self, onto, g2p_path='/data/extradrive3/reference/hpo/genes_to_phenotype.txt'):
        self.onto = onto
        self.gene_terms = defaultdict(set)
        if onto and os.path.exists(g2p_path):
            df = pd.read_csv(g2p_path, sep='\t', dtype=str, usecols=lambda c: c in ('gene_symbol', 'hpo_id'))
            for g, h in zip(df['gene_symbol'], df['hpo_id']):
                self.gene_terms[g].add(h)
        self._anc = {}

    def anc(self, t):
        a = self._anc.get(t)
        if a is None:
            a = {x for x in self.onto.ancestors(t) if x != self.ROOT and self.ROOT in self.onto.ancestors(x)} if self.onto.has(t) else set()
            self._anc[t] = a
        return a

    def available(self):
        return bool(self.gene_terms)

    def score(self, patient_terms, gene):
        gt = self.gene_terms.get(gene)
        if not self.onto or not gt or not patient_terms:
            return None, ''
        pa = {t: self.anc(t) for t in patient_terms}
        ga = {t: self.anc(t) for t in gt}
        best = []
        for t, a in pa.items():
            if not a:
                continue
            m = 0.0
            mt = ''
            for u, b in ga.items():
                if not b:
                    continue
                j = len(a & b) / len(a | b)
                if j > m:
                    m, mt = j, u
            best.append((t, m, mt))
        if not best:
            return None, ''
        s = float(np.mean([m for _, m, _ in best]))
        # 0.15 (unrelated) … 1.0 (identical); rescale so that ≥0.6 → 1
        sc = max(0.1, min(1.0, s / 0.6))
        note = ', '.join(f'{t}~{mt}({m:.2f})' for t, m, mt in best[:4])
        return sc, note


# ───────────────────────── phasing (cis / trans) ─────────────────────────
class PhaseLayer:
    def __init__(self, results_dir):
        self.vf = None
        cands = sorted(glob.glob(os.path.join(results_dir, 'phasing', '*phased.vcf.gz')))
        if cands:
            try:
                import pysam
                self.vf = pysam.VariantFile(cands[0])
                self.path = cands[0]
            except Exception:  # noqa: BLE001
                self.vf = None

    def available(self):
        return self.vf is not None

    def lookup(self, chrom, pos, ref, alt):
        """Return (phased_gt, phase_set) e.g. ('0|1', 12345) or ('', None)."""
        if self.vf is None:
            return '', None
        try:
            it = self.vf.fetch(chrom, pos - 1, pos)
        except ValueError:
            return '', None
        for r in it:
            if r.pos == pos and r.ref == ref and alt in (r.alts or ()):
                s = r.samples[0]
                gt = s.get('GT')
                if gt is None:
                    return '', None
                sep = '|' if s.phased else '/'
                return sep.join('.' if a is None else str(a) for a in gt), s.get('PS')
        return '', None

    @staticmethod
    def relation(a, b):
        """Two (phased_gt, ps) → 'cis' / 'trans' / 'unphased'."""
        (g1, p1), (g2, p2) = a, b
        if '|' not in g1 or '|' not in g2 or p1 is None or p2 is None or p1 != p2:
            return 'unphased'
        h1 = [i for i, x in enumerate(g1.split('|')) if x == '1']
        h2 = [i for i, x in enumerate(g2.split('|')) if x == '1']
        if not h1 or not h2:
            return 'unphased'
        return 'cis' if set(h1) & set(h2) else 'trans'


# ───────────────────────── trajectory ─────────────────────────
_WK = re.compile(r'(\d+)wpc')
STAGE_WEEKS = {'fetal': (4, 40), 'neonatal': (40, 44), 'infant': (44, 92), 'child': (92, 40 + 52 * 12),
               'adolescent': (40 + 52 * 12, 40 + 52 * 20), 'adult': (40 + 52 * 20, 40 + 52 * 100)}
_STAGE_MID = {'newborn': 41, 'infant': 60, 'toddler': 40 + 52 * 2, 'school': 40 + 52 * 8, 'youngteenager': 40 + 52 * 13,
              'teenager': 40 + 52 * 15, 'oldteenager': 40 + 52 * 18, 'youngadult': 40 + 52 * 30, 'youngmidage': 40 + 52 * 40,
              'oldermidage': 40 + 52 * 50, 'senior': 40 + 52 * 65}


def trajectory(evo_row, organ):
    """evodevo fine columns for one organ → list of (weeks_post_conception, RPKM) sorted by time."""
    if evo_row is None:
        return []
    pts = []
    for k, v in evo_row.items():
        if not isinstance(k, str) or not k.startswith(f'fine:{organ}|'):
            continue
        st = k.split('|', 1)[1]
        m = _WK.match(st)
        wk = int(m.group(1)) if m else _STAGE_MID.get(st.lower().replace(' ', ''))
        if wk is None or v is None or (isinstance(v, float) and math.isnan(v)):
            continue
        pts.append((wk, float(v)))
    return sorted(pts)


def temporal_concordance(traj, window_weights):
    """Compare expression peak time with the pathogenic window.
    Returns (label, peak_desc, ratio_window_over_peak)."""
    if not traj or not window_weights:
        return '', '', None
    peak_wk, peak_v = max(traj, key=lambda x: x[1])
    if peak_v <= 0:
        return '発現なし', '', 0.0
    core = [s for s, w in window_weights.items() if w >= 1.0] or list(window_weights)
    lo = min(STAGE_WEEKS[s][0] for s in core)
    hi = max(STAGE_WEEKS[s][1] for s in core)
    inwin = [v for wk, v in traj if lo <= wk <= hi]
    ratio = (max(inwin) / peak_v) if inwin else None
    if peak_wk < 40:
        pdesc = f'胎生 {peak_wk} 週にピーク ({peak_v:.1f})'
    else:
        yrs = (peak_wk - 40) / 52
        pdesc = f'{"生後 " + str(int((peak_wk - 40))) + " 週" if yrs < 1 else f"{yrs:.0f} 歳"}にピーク ({peak_v:.1f})'
    if ratio is None:
        return '窓内に測定なし', pdesc, None
    if ratio >= 0.7 or (lo <= peak_wk <= hi):
        return '一致 (ピークが窓内 / 窓で ≥70%)', pdesc, ratio
    if peak_wk > hi:
        return f'遅延 (ピークは窓より後; 窓では {ratio:.0%})', pdesc, ratio
    return f'先行 (ピークは窓より前; 窓では {ratio:.0%})', pdesc, ratio
