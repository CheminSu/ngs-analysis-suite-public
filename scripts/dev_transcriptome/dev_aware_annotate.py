#!/usr/bin/env python3
"""Age / Tissue / Isoform-aware variant annotation (development-aware layer).

Adds an independent annotation layer on top of the singleton_v2 report that
answers, per variant:

  "この患者の、この組織の、この発達時期に、この variant は実際に機能的影響を与えるか？"

Pipeline (one row per variant, plus per-transcript detail):

  Variant
    ↓ MANE Select / MANE Plus Clinical / APPRIS principal / canonical      (GENE layer)
    ↓ consequence per transcript, exon number, coding / NMD status         (VARIANT layer)
    ↓ disease-relevant tissues (patient HPO → organ system → tissue group) (TISSUE layer)
    ↓ GTEx v8 gene TPM / transcript TPM / isoform fraction / exon PSI proxy (EXPRESSION, adult)
    ↓ evodevo (7 organs) + BrainSpan gene & exon RPKM across development   (DEVELOPMENT layer)
    ↓ fetal / neonatal / infant / child / adolescent / adult
    ↓ disease onset (HPO) vs patient onset                                 (PHENOTYPE layer)
    ↓ Score = V × G × T × D × I × P  (+ consistency label & rationale)

Inputs are auto-detected from a singleton_v2 results directory. Outputs go to
<results_dir>/dev_transcriptome/ as xlsx + tsv + json + md.

Exon PSI here is a *transcript-derived proxy*: PSI(exon, tissue) = Σ TPM of
transcripts that contain the exon / Σ TPM of all transcripts of the gene
(GTEx v8 RSEM, GENCODE v26). BrainSpan exon PSI proxy = exon RPKM / gene RPKM
(both length-normalised, clipped to 1). These are not junction-read PSIs; see
docs/DEV_TRANSCRIPTOME_ANNOTATION.md for limits.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import re
import sys
import time
from collections import defaultdict, OrderedDict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import resources as R  # noqa: E402
from ontology.onset_axis import parse_patient_onset, ONSET_TERMS  # noqa: E402
from ontology.obo_loader import load_obo  # noqa: E402
import insilico  # noqa: E402
import dev_isoform_reannotate as DEVISO  # noqa: E402
import context_layers as CL  # noqa: E402
import alphagenome_layer as AG  # noqa: E402
import svrs as SVRS  # noqa: E402
import svrs_db  # noqa: E402
from context_window import build_window, window_label, window_score  # noqa: E402

HPO_OBO = '/data/extradrive3/reference/hpo/hp.obo'

REPORT_SHEETS = ['Tier_Overview', 'Ranking', 'AD', 'AR', 'XL', 'AR_CompHet', 'AD_Finder', 'AR_Finder',
                 'XL_Finder', 'AR_Hom', 'LoF_Constrained', 'ClinVar P_LP', 'HGMD DM', 'SpliceAI>=0.5',
                 'Exomiser Top', 'T3_NovelGene_Candidates']
CARRY_COLS = ['Gene', 'Consequence', 'HGVSp', 'Disease', 'MOI', 'Zygosity', 'ClinVar', 'HGMD_Class',
              'gnomAD_AF', 'REVEL', 'CADD', 'AlphaMissense', 'SpliceAI', 'SpliceAI_max', 'Tier', 'Rank',
              'Score', 'RankVar_rank', 'Disease_Onset', 'Patient_Onset', 'Pheno_Score', 'Combined_Score',
              'Gene_Validity(軸C)', 'Rationale', 'Inheritance_Mechanism', 'MOI_Warning', 'ToMMo_AF', 'gnomAD_EAS_AF', 'gnomAD_Hom',
              'Gene_Mechanism', 'Mechanism_Gene', 'Mechanism_Variant', 'Pathway_System', 'Pathway_Actionability', 'Pathway_State',
              'Pathway_Evidence']

HPA_BY_GROUP = {
    'brain': ['HPA_consensus_cerebral_cortex', 'HPA_consensus_cerebellum'],
    'heart': ['HPA_consensus_heart_muscle'], 'liver': ['HPA_consensus_liver'],
    'kidney': ['HPA_consensus_kidney'], 'muscle': ['HPA_consensus_skeletal_muscle'],
    'testis': ['HPA_consensus_testis'], 'ovary': ['HPA_consensus_ovary'], 'lung': ['HPA_consensus_lung'],
    'skin': ['HPA_consensus_skin'], 'blood_immune': ['HPA_consensus_bone_marrow', 'HPA_consensus_spleen'],
    'gi': ['HPA_consensus_colon', 'HPA_consensus_small_intestine', 'HPA_consensus_stomach'],
    'pancreas': ['HPA_consensus_pancreas'],
    'endocrine': ['HPA_consensus_thyroid_gland', 'HPA_consensus_adrenal_gland', 'HPA_consensus_pituitary_gland'],
    'adipose': ['HPA_consensus_adipose_tissue'], 'vascular': ['HPA_consensus_smooth_muscle'],
    'fibroblast': ['HPA_consensus_skin'],
}
PEDIATRIC_STAGES = ('fetal', 'neonatal', 'infant', 'child')
LOF_CSQ = ('stop_gained', 'frameshift_variant', 'splice_donor_variant', 'splice_acceptor_variant',
           'start_lost', 'transcript_ablation')


def log(msg):
    print(time.strftime('[%H:%M:%S] ') + str(msg), flush=True)


def fnum(x):
    """float or None; handles '&'-joined dbNSFP lists (take max), '.', ''."""
    if x is None:
        return None
    if isinstance(x, (int, float)) and not (isinstance(x, float) and math.isnan(x)):
        return float(x)
    s = str(x).strip()
    if s in ('', '.', 'nan', 'None', '-'):
        return None
    vals = []
    for part in re.split(r'[&,;|]', s):
        try:
            vals.append(float(part))
        except ValueError:
            continue
    return max(vals) if vals else None


# ───────────────────────── input discovery ─────────────────────────
def detect_inputs(results_dir):
    r = results_dir.rstrip('/')
    info = {'results_dir': r, 'sample': '', 'sex': 'unknown', 'hpo': '', 'vep_vcf': '', 'report': ''}
    ss = sorted(glob.glob(f'{r}/config/samplesheet*.csv'))
    if ss:
        with open(ss[-1]) as fh:
            rows = list(csv.DictReader(fh))
        if rows:
            info['sample'] = rows[0].get('sample', '')
            info['sex'] = rows[0].get('sex', 'unknown')
            info['hpo'] = rows[0].get('hpo_terms', '')
    for cand in (f'{r}/annotation/vep/joint_dv_vep.vcf.gz', f'{r}/annotation/vep/joint_gatk_vep.vcf.gz',
                 f'{r}/annotation/vep/*_vep.vcf.gz'):
        hits = sorted(glob.glob(cand))
        if hits:
            info['vep_vcf'] = hits[0]
            break
    reps = [p for p in sorted(glob.glob(f'{r}/integrated_report/*integrated_clinical_report.xlsx'))
            if not os.path.basename(p).startswith('integrated_clinical_report')]
    if not reps:
        reps = sorted(glob.glob(f'{r}/integrated_report/integrated_clinical_report.xlsx'))
    info['report'] = reps[-1] if reps else ''
    info['clinical_sheet'] = (sorted(glob.glob(f'{r}/excel/*Clinical_sheet.xlsx')) or [''])[0]
    info['rankvar'] = (sorted(glob.glob(f'{r}/reanalysis/rankvar/rank_var.tsv') + glob.glob(f'{r}/rankvar/rank_var.tsv')
                              + glob.glob(f'{r}/reanalysis/rankvar/*/rank_var.tsv')) or [''])[0]
    info['patient_context'] = {}
    pc = os.path.join(r, 'dev_transcriptome', 'patient_context.json')
    if os.path.exists(pc):
        try:
            with open(pc) as fh:
                info['patient_context'] = json.load(fh)
        except Exception:  # noqa: BLE001
            pass
    if not info['sample']:
        info['sample'] = os.path.basename(r)
    return info


def load_rankvar(path):
    """RankVar rank_var.tsv → {gene: (best_rank, phen2gene_score, pathogenicity_score)}."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    try:
        df = pd.read_csv(path, sep='\t', low_memory=False)
    except Exception:  # noqa: BLE001
        return out
    gcol = next((c for c in df.columns if c.lower().startswith('gene')), None)
    if gcol is None or 'rank' not in df.columns:
        return out
    for r in df.to_dict('records'):
        g = str(r[gcol]).split(';')[0]
        rk = fnum(r.get('rank'))
        if rk is None:
            continue
        cur = out.get(g)
        if cur is None or rk < cur[0]:
            out[g] = (rk, fnum(r.get('phen2gene_score')), fnum(r.get('pathogenecity_score')))
    return out


def rankvar_score(rank):
    """RankVar rank → 0..1 (1→1.0, 3→0.48, 10→0.30, 50→0.20, 200→0.16)."""
    if rank is None or rank < 1:
        return None
    return 1.0 / (1.0 + math.log(rank))


def _norm_chr(c):
    c = str(c)
    return c if c.startswith('chr') else 'chr' + c


def load_variants_from_report(path, sheets=None, max_variants=None):
    """Union of prioritised variants across the integrated report sheets."""
    xl = pd.ExcelFile(path)
    sheets = [s for s in (sheets or REPORT_SHEETS) if s in xl.sheet_names]
    recs = OrderedDict()
    for sh in sheets:
        df = xl.parse(sh, dtype=str)
        # Exomiser Top has a 2-line preamble
        if 'Chr' not in df.columns:
            for hdr in range(1, 5):
                df = xl.parse(sh, dtype=str, header=hdr)
                if 'Chr' in df.columns:
                    break
        if not {'Chr', 'Pos', 'Ref', 'Alt'} <= set(df.columns):
            continue
        for _, row in df.iterrows():
            if pd.isna(row['Chr']) or pd.isna(row['Pos']):
                continue
            try:
                key = (_norm_chr(row['Chr']), int(float(row['Pos'])), str(row['Ref']), str(row['Alt']))
            except (ValueError, TypeError):
                continue
            rec = recs.get(key)
            if rec is None:
                rec = {'chr': key[0], 'pos': key[1], 'ref': key[2], 'alt': key[3], 'sources': []}
                recs[key] = rec
            rec['sources'].append(sh)
            for c in CARRY_COLS:
                if c in df.columns and pd.notna(row[c]) and str(row[c]).strip() and not rec.get(c):
                    rec[c] = str(row[c]).strip()
    out = pd.DataFrame(list(recs.values()))
    if out.empty:
        return out
    out['sources'] = out['sources'].map(lambda s: ';'.join(OrderedDict.fromkeys(s)))
    if max_variants and len(out) > max_variants:
        out = out.head(max_variants)
    return out


def upstream_filter_params(results_dir):
    """Read the singleton_v2 run parameters (AF / DP / GQ thresholds) from pipeline_info/report.html."""
    out = {'af_gnomad_max': None, 'min_dp': None, 'gq_strict': None, 'nhomalt_max': 5, 'af_column': 'MAX_AF'}
    for rep_p in glob.glob(os.path.join(results_dir, 'pipeline_info', 'report.html')):
        try:
            txt = open(rep_p, encoding='utf-8', errors='ignore').read()
        except Exception:  # noqa: BLE001
            continue
        for k in ('af_gnomad_max', 'min_dp', 'gq_strict'):
            m = re.search(r'--' + k + r'\s+([0-9.]+)', txt) or re.search(k + r'[^0-9]{0,40}([0-9.]+)', txt)
            if m:
                out[k] = float(m.group(1)) if '.' in m.group(1) else int(m.group(1))
    if out['af_gnomad_max'] is None:
        out['af_gnomad_max'] = 0.005
        out['note'] = 'pipeline_info に閾値記録なし → 既定 0.005 と仮定'
    return out


def load_variants_from_af_vcfs(results_dir, report_df=None, max_variants=None):
    """All rare variants after the pipeline's AF filter (DV ∪ GATK), with report annotations merged where present."""
    import pysam
    r = results_dir.rstrip('/')
    recs = OrderedDict()
    for caller, pat in (('DV', 'joint_dv_af_filtered.vcf.gz'), ('GATK', 'joint_gatk_af_filtered.vcf.gz')):
        path = os.path.join(r, 'filtering', 'af', pat)
        if not os.path.exists(path):
            continue
        with pysam.VariantFile(path) as vf:
            for rec in vf:
                if rec.filter.keys() and 'PASS' not in rec.filter.keys() and '.' not in rec.filter.keys():
                    continue
                for alt in rec.alts or ():
                    if alt in ('*', '<NON_REF>'):
                        continue
                    key = (_norm_chr(rec.chrom), rec.pos, rec.ref, alt)
                    d = recs.get(key)
                    if d is None:
                        d = {'chr': key[0], 'pos': key[1], 'ref': key[2], 'alt': key[3], 'sources': ['AF_VCF'], 'Caller': set()}
                        recs[key] = d
                    d['Caller'].add(caller)
    n_vcf = len(recs)
    if report_df is not None and len(report_df):
        for row in report_df.to_dict('records'):
            key = (row['chr'], int(row['pos']), row['ref'], row['alt'])
            d = recs.get(key)
            if d is None:
                d = {'chr': key[0], 'pos': key[1], 'ref': key[2], 'alt': key[3], 'sources': [], 'Caller': set()}
                recs[key] = d
            d['sources'] += [x for x in str(row.get('sources', '')).split(';') if x]
            for c in CARRY_COLS:
                v = row.get(c)
                if isinstance(v, str) and v and v != 'nan' and not d.get(c):
                    d[c] = v
    rows = []
    for d in recs.values():
        d['Caller'] = ','.join(sorted(d['Caller'])) if d['Caller'] else 'report_only'
        d['sources'] = ';'.join(OrderedDict.fromkeys(d['sources']))
        rows.append(d)
    out = pd.DataFrame(rows)
    out.attrs['n_vcf'] = n_vcf
    out.attrs['n_dv'] = sum(1 for d in recs.values() if 'DV' in d['Caller'])
    out.attrs['n_gatk'] = sum(1 for d in recs.values() if 'GATK' in d['Caller'])
    log(f'AF-filtered VCF: {n_vcf} variants (DV ∪ GATK), {len(out)} after adding report-only rows')
    if max_variants and len(out) > max_variants:
        out = out.head(max_variants)
    return out


def load_variants_from_table(path, max_variants=None):
    if path.endswith('.vcf') or path.endswith('.vcf.gz'):
        import pysam
        rows = []
        with pysam.VariantFile(path) as vf:
            for rec in vf:
                for alt in rec.alts or ():
                    rows.append({'chr': _norm_chr(rec.chrom), 'pos': rec.pos, 'ref': rec.ref, 'alt': alt,
                                 'sources': 'vcf'})
        df = pd.DataFrame(rows)
    else:
        sep = '\t' if path.endswith(('.tsv', '.txt')) else ','
        if path.endswith('.xlsx'):
            df = pd.read_excel(path, dtype=str)
        else:
            df = pd.read_csv(path, sep=sep, dtype=str)
        cmap = {c: c.lower() for c in df.columns}
        df = df.rename(columns=cmap)
        for a, b in (('chrom', 'chr'), ('#chrom', 'chr'), ('position', 'pos'), ('reference', 'ref'),
                     ('alternate', 'alt')):
            if a in df.columns and b not in df.columns:
                df = df.rename(columns={a: b})
        df['chr'] = df['chr'].map(_norm_chr)
        df['pos'] = df['pos'].astype(float).astype(int)
        df['sources'] = 'table'
    if max_variants and len(df) > max_variants:
        df = df.head(max_variants)
    return df


# ───────────────────────── patient context ─────────────────────────
def patient_tissues_from_hpo(hpo_terms, onto):
    """Map patient HPO ids → tissue groups via HPO top-level organ systems."""
    hits = OrderedDict()
    detail = []
    for t in hpo_terms:
        anc = onto.ancestors(t) if onto and onto.has(t) else {t}
        systems = [s for s in R.HPO_SYSTEM_TO_TISSUE if s in anc]
        groups = []
        for s in systems:
            for g in R.HPO_SYSTEM_TO_TISSUE[s]:
                groups.append(g)
                hits.setdefault(g, []).append(t)
        detail.append({'hpo_id': t, 'hpo_name': onto.name(t) if onto else '',
                       'systems': ';'.join(f'{s}({onto.name(s) if onto else s})' for s in systems),
                       'tissue_groups': ';'.join(OrderedDict.fromkeys(groups))})
    return list(hits), detail


def patient_stage(onset_text, hpo_terms, onto):
    """Return (stage, how). Explicit onset text wins; else infer from HPO onset/prenatal terms."""
    if onset_text:
        hp = parse_patient_onset(onset_text)
        if hp in R.ONSET_HP_TO_STAGE:
            return R.ONSET_HP_TO_STAGE[hp], f'指定: {onset_text} → {ONSET_TERMS.get(hp, (hp,))[0]}'
        if onset_text.lower() in R.STAGES:
            return onset_text.lower(), f'指定: {onset_text}'
    for t in hpo_terms:
        if t in R.ONSET_HP_TO_STAGE:
            return R.ONSET_HP_TO_STAGE[t], f'HPO onset term {t}'
    if onto:
        for t in hpo_terms:
            anc = onto.ancestors(t)
            if 'HP:0001197' in anc:      # Abnormality of prenatal development or birth
                return 'neonatal', f'HPO {t} は出生前/周産期異常 → 新生児期と仮定'
    return '', '未指定 (中立 0.5 で評価)'


# ───────────────────────── resource indices ─────────────────────────
class Resources:
    def __init__(self):
        self.avail = R.available()
        self.mane = R.load('mane')
        self.appris = R.load('appris')
        self.tx44 = R.load('gencode_v44_tx')
        ex44 = R.load('gencode_v44_exons')
        ex26 = R.load('gencode_v26_exons')
        tx26 = R.load('gencode_v26_tx')
        self.tx26_span = {} if tx26 is None else {r.transcript_id: (r.start, r.end) for r in tx26.itertuples(index=False)}
        self.gtex_gene = R.load('gtex_gene')
        self.gtex_tx = R.load('gtex_tx')
        self.bs_gene = R.load('brainspan_gene')
        self.bs_exon = R.load('brainspan_exon')
        self.evo = R.load('evodevo_gene')
        self.onset = R.load('hpo_gene_onset')
        self.cohort = {}
        cpath = os.path.join(R.RES_DIR, 'cohort_recurrence.tsv')
        if os.path.exists(cpath):
            for r in pd.read_csv(cpath, sep='\t').to_dict('records'):
                self.cohort[r['variant']] = (int(r['n_samples']), int(r['n_hom']), int(r['n_cohort']))
        log('indexing resources: ' + ', '.join(k for k, v in self.avail.items() if v))
        self.mane_by_tx = {} if self.mane is None else {t: (m if isinstance(m, str) else '')
                                                        for t, m in zip(self.mane['transcript_id'], self.mane['mane_status'])}
        self.appris_by_tx = {}
        if self.appris is not None:
            for r in self.appris.itertuples(index=False):
                ann = r.appris if isinstance(r.appris, str) else ''
                tri = None if (r.trifid_score is None or (isinstance(r.trifid_score, float) and math.isnan(r.trifid_score))) else float(r.trifid_score)
                self.appris_by_tx[r.transcript_id] = (ann, tri)
        self.tx44_by_id = {} if self.tx44 is None else {r.transcript_id: r for r in self.tx44.itertuples(index=False)}
        self.ex44_by_tx = defaultdict(list)
        if ex44 is not None:
            for r in ex44.itertuples(index=False):
                self.ex44_by_tx[r.transcript_id].append(r)
            for k in self.ex44_by_tx:
                self.ex44_by_tx[k].sort(key=lambda e: e.exon_number)
        self.ex26_by_gene = defaultdict(list)
        if ex26 is not None:
            for r in ex26.itertuples(index=False):
                self.ex26_by_gene[r.gene_id].append(r)
        self.gtex_tissues = [] if self.gtex_gene is None else [c for c in self.gtex_gene.columns
                                                                if c not in ('gene_id', 'gene_id_version', 'symbol')]
        self.gtex_gene_by_id = {}
        if self.gtex_gene is not None:
            for r in self.gtex_gene.to_dict('records'):
                self.gtex_gene_by_id.setdefault(r['gene_id'], r)   # keep first (drops PAR_Y duplicates)
        self.gtex_tx_by_gene = defaultdict(list)
        self.gtex_tx_by_id = {}
        if self.gtex_tx is not None:
            for r in self.gtex_tx.itertuples(index=False):
                self.gtex_tx_by_gene[r.gene_id].append(r)
                self.gtex_tx_by_id[r.transcript_id] = r
            self.gtex_tx_cols = [c for c in self.gtex_tx.columns if c not in ('transcript_id', 'gene_id')]
        else:
            self.gtex_tx_cols = []
        self.bs_gene_by_id = {} if self.bs_gene is None else \
            {r['ensembl_gene']: r for r in self.bs_gene.to_dict('records')}
        self.bs_exon_by_gene = defaultdict(list)
        if self.bs_exon is not None:
            for r in self.bs_exon.to_dict('records'):
                self.bs_exon_by_gene[r['ensembl_gene']].append(r)
        self.evo_by_id = {} if self.evo is None else {r['gene_id']: r for r in self.evo.to_dict('records')}
        self.onset_by_gene = defaultdict(list)
        if self.onset is not None:
            for r in self.onset.to_dict('records'):
                self.onset_by_gene[r['gene_symbol']].append(r)

    # ── GENCODE v44 structure ──
    def exon_context(self, tid, pos):
        """Return dict: exon_number, n_exons, exon_start/end, is_last, dist_to_last_junction, cds flags."""
        exs = self.ex44_by_tx.get(tid)
        t = self.tx44_by_id.get(tid)
        if not exs or t is None:
            return None
        n = len(exs)
        strand = t.strand
        hit = None
        for e in exs:
            if e.start <= pos <= e.end:
                hit = e
                break
        out = {'n_exons': n, 'strand': strand, 'in_gencode44': True,
               'cds_start': t.cds_start, 'cds_end': t.cds_end, 'transcript_type': t.transcript_type}
        if hit is None:
            # intronic: nearest exon boundary
            best = None
            for e in exs:
                for edge in (e.start, e.end):
                    d = abs(pos - edge)
                    if best is None or d < best[0]:
                        best = (d, e)
            out.update({'exon_number': None, 'nearest_exon': best[1].exon_number, 'nearest_exon_dist': best[0],
                        'nearest_exon_mid': (best[1].start + best[1].end) // 2})
            return out
        out.update({'exon_number': hit.exon_number, 'exon_start': hit.start, 'exon_end': hit.end,
                    'exon_len': hit.end - hit.start + 1, 'is_last_exon': hit.exon_number == n,
                    'exon_mid': (hit.start + hit.end) // 2})
        # distance from variant to the last exon-exon junction (NMD 50-55 nt rule)
        if n >= 2:
            pen = exs[n - 2]           # penultimate exon (exon_number = n-1)
            junction = pen.end if strand == '+' else pen.start
            # bases between variant and the 3' end of the penultimate exon along the mRNA
            if hit.exon_number == n - 1:
                d = (junction - pos) if strand == '+' else (pos - junction)
                out['nt_upstream_of_last_junction'] = d
            elif hit.exon_number == n:
                out['nt_upstream_of_last_junction'] = -1
            else:
                out['nt_upstream_of_last_junction'] = None
        cs, ce = t.cds_start, t.cds_end
        out['in_cds'] = bool(cs and ce and not (isinstance(cs, float) and math.isnan(cs)) and cs <= pos <= ce)
        return out

    # ── GTEx ──
    def gene_tpm(self, gene_id):
        r = self.gtex_gene_by_id.get(gene_id)
        return None if r is None else {t: r[t] for t in self.gtex_tissues}

    def tx_tpm(self, tid):
        r = self.gtex_tx_by_id.get(tid)
        return None if r is None else dict(zip(self.gtex_tx_cols, r[2:]))

    def gene_tx_sum(self, gene_id):
        rows = self.gtex_tx_by_gene.get(gene_id)
        if not rows:
            return None
        mat = np.array([list(r[2:]) for r in rows], dtype=float)
        return dict(zip(self.gtex_tx_cols, mat.sum(axis=0)))

    def exon_psi_gtex(self, gene_id, chrom, coord):
        """Transcript-derived PSI proxy at a genomic coordinate: ΣTPM(tx with exon ∋ coord)/ΣTPM(gene)."""
        rows = self.gtex_tx_by_gene.get(gene_id)
        exs = self.ex26_by_gene.get(gene_id)
        if not rows or not exs:
            return None, 0, 0
        containing = {e.transcript_id for e in exs if e.start <= coord <= e.end}
        # denominator: only transcripts whose genomic span covers the coordinate (RSEM fragment
        # transcripts that end before the exon must not dilute the PSI)
        spanning = [r for r in rows if (lambda sp: sp is not None and sp[0] <= coord <= sp[1])(self.tx26_span.get(r.transcript_id))]
        if not spanning:
            return None, len(containing), 0
        mat = np.array([list(r[2:]) for r in spanning], dtype=float)
        tot = mat.sum(axis=0)
        inc = np.array([list(r[2:]) for r in spanning if r.transcript_id in containing], dtype=float)
        inc = inc.sum(axis=0) if len(inc) else np.zeros_like(tot)
        with np.errstate(divide='ignore', invalid='ignore'):
            psi = np.where(tot > 0, np.minimum(1.0, inc / tot), np.nan)
        return dict(zip(self.gtex_tx_cols, psi)), len(containing), len(spanning)

    # ── development ──
    def evo_profile(self, gene_id, organ):
        r = self.evo_by_id.get(gene_id)
        if r is None:
            return None
        prof = {}
        for st in R.STAGES:
            v = r.get(f'{organ}|{st}')
            if v is not None and not (isinstance(v, float) and math.isnan(v)):
                prof[st] = float(v)
        return prof or None

    def brainspan_gene_profile(self, gene_id, region='ALL'):
        r = self.bs_gene_by_id.get(gene_id)
        if r is None:
            return None
        prof = {}
        for st in R.STAGES:
            v = r.get(f'{st}|{region}')
            if v is not None and not (isinstance(v, float) and math.isnan(v)):
                prof[st] = float(v)
        return prof or None

    def brainspan_exon_psi(self, gene_id, chrom, coord, region='ALL'):
        exs = self.bs_exon_by_gene.get(gene_id)
        g = self.bs_gene_by_id.get(gene_id)
        if not exs or g is None:
            return None
        hit = [e for e in exs if e['chr'] == chrom and e['start'] <= coord <= e['end']]
        if not hit:
            return None
        e = hit[0]
        prof = {}
        for st in R.STAGES:
            ev, gv = e.get(f'{st}|{region}'), g.get(f'{st}|{region}')
            if ev is None or gv is None or gv <= 0 or (isinstance(ev, float) and math.isnan(ev)):
                continue
            prof[st] = min(1.0, float(ev) / float(gv))
        return {'psi': prof, 'exon_rpkm': {st: e.get(f'{st}|{region}') for st in R.STAGES},
                'exon': f"{e['chr']}:{e['start']}-{e['end']}"} if prof else None

    def gene_onset(self, symbol):
        rows = self.onset_by_gene.get(symbol, [])
        for r in rows:
            for k in ('earliest_stage', 'onset_stages', 'onset_hp_ids', 'disease_name'):
                if not isinstance(r.get(k), str):
                    r[k] = ''
        stages = [r['earliest_stage'] for r in rows if r['earliest_stage'] in R.STAGE_ORD]
        if not stages:
            return '', rows
        return min(stages, key=lambda s: R.STAGE_ORD[s]), rows


# ───────────────────────── VEP CSQ access ─────────────────────────
class VepReader:
    def __init__(self, vcf_path):
        import pysam
        self.vf = pysam.VariantFile(vcf_path)
        desc = self.vf.header.info['CSQ'].description
        self.fields = desc.split('Format: ')[1].split('|')
        self.idx = {f: i for i, f in enumerate(self.fields)}

    @staticmethod
    def vep_allele(ref, alt):
        if len(ref) == 1 and len(alt) == 1:
            return alt
        if len(ref) >= 1 and len(alt) >= 1 and ref[0] == alt[0]:
            a = alt[1:]
            return a if a else '-'
        return alt

    def fetch(self, chrom, pos, ref, alt):
        rec = None
        try:
            it = self.vf.fetch(chrom, pos - 1, pos)
        except ValueError:
            alt_name = chrom.replace('chr', '') if chrom.startswith('chr') else 'chr' + chrom
            if chrom in ('chrMT', 'MT'):
                alt_name = 'chrM'
            try:
                it = self.vf.fetch(alt_name, pos - 1, pos)
            except ValueError:
                return None, []
        for r in it:
            if r.pos == pos and r.ref == ref and alt in (r.alts or ()):
                rec = r
                break
        if rec is None:
            return None, []
        want = self.vep_allele(ref, alt)
        multi = len(rec.alts) > 1
        out = []
        for s in rec.info.get('CSQ', ()):
            f = s.split('|')
            d = {k: (f[i] if i < len(f) else '') for k, i in self.idx.items()}
            if multi and d.get('Allele') not in (want, alt):
                continue
            out.append(d)
        return rec, out


# ───────────────────────── scoring helpers ─────────────────────────
def clip01(x, lo=0.0, hi=1.0):
    return max(lo, min(hi, x))


def tpm_to_score(tpm):
    """TPM → 0..1 (log scale: 0.1→~0.05, 1→0.29, 10→1.0)."""
    if tpm is None or (isinstance(tpm, float) and math.isnan(tpm)):
        return None
    return clip01(math.log10(tpm + 1) / math.log10(11), 0.05, 1.0)


def nearest_stage(profile, stage):
    """Return (stage_used, note). Exact stage if present, else the closest stage with data."""
    if not stage or not profile:
        return None, ''
    if stage in profile:
        return stage, ''
    cand = sorted(profile, key=lambda s: (abs(R.STAGE_ORD[s] - R.STAGE_ORD[stage]), R.STAGE_ORD[s]))
    return (cand[0], f'{R.STAGE_JA[stage]}データ無→{R.STAGE_JA[cand[0]]}で代用') if cand else (None, '')


def stage_dist_score(a, b):
    if not a or not b:
        return None
    return 1.0 - abs(R.STAGE_ORD[a] - R.STAGE_ORD[b]) / float(len(R.STAGES) - 1)


def variant_predictors(csq_primary, carry):
    revel = fnum(carry.get('REVEL')) or fnum(csq_primary.get('REVEL_score'))
    am = fnum(carry.get('AlphaMissense')) or fnum(csq_primary.get('AlphaMissense_score'))
    cadd = fnum(carry.get('CADD')) or fnum(csq_primary.get('CADD_PHRED')) or fnum(csq_primary.get('CADD_phred'))
    sai = fnum(carry.get('SpliceAI_max')) or fnum(carry.get('SpliceAI'))
    if sai is None:
        sai = max([fnum(csq_primary.get(k)) or 0.0 for k in
                   ('SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL')])
    bayesdel = fnum(csq_primary.get('BayesDel_noAF_score'))
    af = fnum(carry.get('gnomAD_AF'))
    if af is None:
        af = max([x for x in (fnum(csq_primary.get('gnomAD4.1_joint_AF')), fnum(csq_primary.get('gnomADe_AF')),
                              fnum(csq_primary.get('gnomADg_AF')), fnum(csq_primary.get('MAX_AF'))) if x is not None] or [None])
    clin = (carry.get('ClinVar') or csq_primary.get('ClinVar_CLNSIG') or '').lower()
    return {'REVEL': revel, 'AlphaMissense': am, 'CADD': cadd, 'SpliceAI': sai, 'BayesDel': bayesdel, 'gnomAD_AF': af, 'clinvar': clin}


def adjust_v(v, preds, carry, cohort=None, use_clinvar=True):
    """Apply the non-in-silico adjustments to a base V: ClinVar, gnomAD AF gate, AR carrier, cohort recurrence."""
    why = []
    clin = preds.get('clinvar', '') if use_clinvar else ''
    if 'conflicting' in clin:
        why.append('ClinVar conflicting (中立)')
    elif 'pathogenic' in clin and 'benign' not in clin:
        v = max(v, 0.9); why.append('ClinVar P/LP→≥0.9')
    elif 'benign' in clin and 'pathogenic' not in clin:
        v = min(v, 0.1); why.append('ClinVar B/LB→≤0.1')
    af = preds.get('gnomAD_AF')
    if af is not None:
        if af > 0.05:
            v *= 0.05; why.append(f'gnomAD AF={af:.3g}>5%→×0.05')
        elif af > 0.01:
            v *= 0.3; why.append(f'gnomAD AF={af:.3g}>1%→×0.3')
        elif af > 0.001:
            v *= 0.7; why.append(f'gnomAD AF={af:.3g}>0.1%→×0.7')
    mech = (carry.get('Inheritance_Mechanism') or '').lower()
    if 'carrier' in mech:
        v *= 0.5; why.append('AR het carrier (第2ヒット未確認)→×0.5')
    if cohort:
        v *= 0.1; why.append(f'コホート再出現 {cohort}→×0.1 (アーティファクト/常在疑い)')
    return clip01(max(v, 0.01)), why


def variant_score(csq_primary, all_csq, carry, nmd_status, cohort=None):
    """Return (V, note, preds). preds carries the base tier so callers can re-derive blind / fetal-isoform variants."""
    cons = csq_primary.get('Consequence', '')
    preds = variant_predictors(csq_primary, carry)
    tier, base, tier_note = insilico.summarize(cons, nmd_status, revel=preds['REVEL'], bayesdel=preds['BayesDel'],
                                               cadd=preds['CADD'], am=preds['AlphaMissense'],
                                               spliceai=preds['SpliceAI'] if preds['SpliceAI'] else None)
    preds.update({'tier': tier, 'tier_note': tier_note, 'base_v': base})
    v, why = adjust_v(base, preds, carry, cohort)
    v_blind, _ = adjust_v(base, preds, carry, cohort, use_clinvar=False)
    preds['v_blind'] = v_blind
    return v, '; '.join([f'{tier} [{tier_note}]'] + why), preds


def gene_disease_score(csq_primary, carry):
    gencc = (csq_primary.get('GenCC_impact_class') or '').lower()
    mim = csq_primary.get('MIM_disease') or ''
    validity = (carry.get('Gene_Validity(軸C)') or '').lower()
    if 'definitive' in gencc or 'strong' in gencc or 'known' in validity:
        return 1.0, 'GenCC definitive/strong or known disease gene'
    if 'moderate' in gencc:
        return 0.7, 'GenCC moderate'
    if mim and mim not in ('.', '-'):
        return 0.9, 'OMIM disease association'
    if 'limited' in gencc or 'disputed' in gencc:
        return 0.4, 'GenCC limited/disputed'
    if gencc or mim:
        return 0.5, f'GenCC={gencc}'
    return 0.2, 'no established gene-disease association (candidate)'


# ───────────────────────── main annotation ─────────────────────────
def annotate(args):
    info = detect_inputs(args.results_dir)
    if args.sample:
        info['sample'] = args.sample
    if args.vep_vcf:
        info['vep_vcf'] = args.vep_vcf
    if args.hpo:
        info['hpo'] = args.hpo
    out_dir = args.out_dir or os.path.join(info['results_dir'], 'dev_transcriptome')
    os.makedirs(out_dir, exist_ok=True)
    log(f'sample={info["sample"]} vep={info["vep_vcf"]} report={info["report"]}')
    if not info['vep_vcf'] or not os.path.exists(info['vep_vcf']):
        sys.exit('VEP VCF not found; use --vep-vcf')

    pctx = info.get('patient_context') or {}
    if args.patient_tsv and os.path.exists(args.patient_tsv):
        pt = pd.read_csv(args.patient_tsv, sep='\t', dtype=str).fillna('')
        pctx = dict(pctx)
        pctx['hpo'] = [h for h in pt['hpo_id'] if h.startswith('HP:')]
        pctx['hpo_onset'] = {h: o for h, o in zip(pt['hpo_id'], pt.get('onset', [''] * len(pt))) if h.startswith('HP:') and o}
        if 'known_gene' in pt.columns:
            pctx['known_genes'] = [g for g in pt['known_gene'] if g]
        if not args.hpo:
            info['hpo'] = ','.join(pctx['hpo'])
        log(f'patient TSV: {len(pctx["hpo"])} HPO terms, {len(pctx["hpo_onset"])} with onset')
    if not args.onset and pctx.get('onset'):
        args.onset = pctx['onset']
    if not args.tissues and pctx.get('tissues'):
        args.tissues = ','.join(pctx['tissues']) if isinstance(pctx['tissues'], list) else str(pctx['tissues'])
    if not args.hpo and pctx.get('hpo'):
        info['hpo'] = ','.join(pctx['hpo']) if isinstance(pctx['hpo'], list) else str(pctx['hpo'])
    report_hpo = [t for t in re.split(r'[,;\s]+', (detect_inputs(args.results_dir).get('hpo') or '')) if t.startswith('HP:')]
    if not report_hpo:
        log('samplesheet had no HPO → Exomiser Pheno_Score / RankVar of the report are phenotype-blind and will not be used')
    rankvar = load_rankvar(info.get('rankvar')) if report_hpo else {}
    log(f'RankVar: {len(rankvar)} genes ({info.get("rankvar") or "none"}); patient_context={bool(pctx)}')
    onto = load_obo(HPO_OBO) if os.path.exists(HPO_OBO) else None
    hpo_terms = [t.strip() for t in re.split(r'[,;\s]+', info['hpo'] or '') if t.strip().startswith('HP:')]
    auto_tissues, hpo_detail = patient_tissues_from_hpo(hpo_terms, onto)
    tissues = [t.strip() for t in (args.tissues or '').split(',') if t.strip()] or auto_tissues
    tissues = [t for t in tissues if t in R.TISSUE_GROUPS]
    stage, stage_how = patient_stage(args.onset, hpo_terms, onto)
    win_w, win_detail = build_window(hpo_terms, onto, stage, pctx.get('hpo_onset') or {}, pctx.get('window'))
    window_review = 'reviewed' if (pctx.get('hpo_onset') or pctx.get('window') or pctx.get('onset') or args.onset) else 'unreviewed(auto)'
    win_core = [s for s, w in win_w.items() if w >= 1.0]
    log(f'HPO={hpo_terms} → tissues={tissues}; patient stage={stage or "NA"} ({stage_how}); window={window_label(win_w) or "none"}')

    # variants
    if args.variants:
        vdf = load_variants_from_table(args.variants, args.max_variants)
    elif args.source == 'af_vcf':
        rep_df = load_variants_from_report(info['report'], max_variants=None) if info.get('report') else None
        vdf = load_variants_from_af_vcfs(info['results_dir'], rep_df, args.max_variants)
    elif args.source == 'clinical_sheet' and info.get('clinical_sheet'):
        cs = pd.read_excel(info['clinical_sheet'], header=1, dtype=str)
        cs = cs.rename(columns={'Chr': 'chr', 'Pos': 'pos', 'Ref': 'ref', 'Alt': 'alt'})
        cs['chr'] = cs['chr'].map(_norm_chr)
        cs['pos'] = cs['pos'].astype(float).astype(int)
        cs['sources'] = 'Clinical_sheet'
        vdf = cs.head(args.max_variants) if args.max_variants else cs
    else:
        if not info['report']:
            sys.exit('integrated report not found; use --variants')
        vdf = load_variants_from_report(info['report'], max_variants=args.max_variants)
    log(f'{len(vdf)} variants to annotate')
    if vdf.empty:
        sys.exit('no variants')
    up = upstream_filter_params(info['results_dir'])
    candidate_set = {'source': args.source, 'n_input': int(len(vdf)),
                     'n_af_vcf_union': vdf.attrs.get('n_vcf'), 'n_dv': vdf.attrs.get('n_dv'), 'n_gatk': vdf.attrs.get('n_gatk'),
                     'upstream_quality_filter': f"DeepVariant: DP≥{up['min_dp'] or 15}; GATK: FILTER=PASS, DP≥{up['min_dp'] or 15}, GQ≥{up['gq_strict'] or 30}; bcftools norm (左寄せ・多アレル分割)",
                     'upstream_af_filter': f"VEP {up['af_column']} (全集団の最大 AF) ≤ {up['af_gnomad_max']} かつ gnomAD ホモ接合 ≤ {up['nhomalt_max']}; AF 未登録 (novel) は通過",
                     'af_gnomad_max': up['af_gnomad_max'], 'note': up.get('note', ''),
                     'description': {'af_vcf': 'AF フィルタ後の希少変異 全件 (DeepVariant ∪ GATK) + 統合レポート優先シートの行 (report_only)',
                                     'report': '統合レポート優先シート (Ranking / Tier / AD / AR / XL / ClinVar / HGMD / SpliceAI / Exomiser) の和集合',
                                     'clinical_sheet': 'Clinical sheet 全件 (exon±10bp, AF 制限なし)'}.get(args.source, args.source)}

    res = Resources()
    cell_layer = CL.CellTypeLayer()
    hpo_sim = CL.HpoSimilarity(onto)
    phase_layer = CL.PhaseLayer(info['results_dir'])
    hpo_names = [onto.name(t) if onto else '' for t in hpo_terms]
    celltypes = R.celltypes_for_hpo(hpo_names) if any(R.TISSUE_GROUPS[g]['brainspan'] for g in tissues) else []
    if pctx.get('celltypes'):
        celltypes = list(pctx['celltypes'])
    log(f'layers: celltype={cell_layer.available()} (relevant {celltypes}), hpo_sim={hpo_sim.available()}, '
        f'phasing={phase_layer.available()}, alphagenome={AG.status()}')
    gene_variant_index = defaultdict(list)     # gene → [(vid, chrom, pos, ref, alt)] for cis/trans
    vep = VepReader(info['vep_vcf'])
    try:
        clen = vep.vf.header.contigs['chr1'].length
        ctx_assembly = 'GRCh38' if clen == 248956422 else ('GRCh37' if clen == 249250621 else f'unknown(chr1={clen})')
    except Exception:  # noqa: BLE001
        ctx_assembly = 'unknown'
    if ctx_assembly == 'GRCh37':
        sys.exit('VEP VCF is GRCh37; this layer is GRCh38-only (no implicit liftover)')
    log(f'assembly check: {ctx_assembly}')
    vep_extra = []
    for cand in sorted(glob.glob(os.path.join(os.path.dirname(info['vep_vcf']), '*_vep.vcf.gz'))):
        if os.path.abspath(cand) != os.path.abspath(info['vep_vcf']):
            try:
                vep_extra.append(VepReader(cand))
            except Exception as e:  # noqa: BLE001
                log(f'  secondary VEP VCF skipped: {cand} ({e})')
    hpa_cols = []
    for g in tissues:
        hpa_cols += HPA_BY_GROUP.get(g, [])
    gtex_cols_rel = []
    for g in tissues:
        gtex_cols_rel += R.TISSUE_GROUPS[g]['gtex']
    evo_organs = []
    for g in tissues:
        evo_organs += R.TISSUE_GROUPS[g]['evodevo']
    brain_relevant = any(R.TISSUE_GROUPS[g]['brainspan'] for g in tissues)

    summary_rows, tx_rows, tissue_rows, dev_rows, onset_rows = [], [], [], [], []
    n_missing = 0
    for i, v in enumerate(vdf.to_dict('records')):
        chrom, pos, ref, alt = v['chr'], int(v['pos']), str(v['ref']), str(v['alt'])
        carry = {c: str(v[c]).strip() for c in CARRY_COLS
                 if isinstance(v.get(c), (str, int, float)) and not (isinstance(v.get(c), float) and math.isnan(v[c]))
                 and str(v[c]).strip() not in ('', 'nan', 'None')}
        rec, csqs = vep.fetch(chrom, pos, ref, alt)
        for vx in vep_extra:
            if rec is not None and csqs:
                break
            rec, csqs = vx.fetch(chrom, pos, ref, alt)
        vid = f'{chrom}:{pos}:{ref}>{alt}'
        if rec is None or not csqs:
            n_missing += 1
            summary_rows.append({'variant': vid, 'chr': chrom, 'pos': pos, 'ref': ref, 'alt': alt,
                                 'gene': carry.get('Gene', ''), 'note': 'VEP VCF に該当レコードなし',
                                 'sources': v.get('sources', '')})
            continue
        gt = ''
        try:
            s0 = rec.samples[0]
            gt = '/'.join('.' if a is None else str(a) for a in s0.get('GT', ()))
        except Exception:  # noqa: BLE001
            pass
        tx_csq = [d for d in csqs if d.get('Feature_type') == 'Transcript']
        symbol = next((d['SYMBOL'] for d in tx_csq if d.get('SYMBOL')), carry.get('Gene', ''))
        gene_id = next((d['Gene'] for d in tx_csq if d.get('Gene', '').startswith('ENSG')), '')
        # restrict to the primary gene when the variant overlaps several genes
        tx_csq_gene = [d for d in tx_csq if d.get('Gene') == gene_id] or tx_csq

        # ── per-transcript rows ──
        per_tx = []
        for d in tx_csq_gene:
            tid = R.strip_version(d.get('Feature', ''))
            ctx = res.exon_context(tid, pos) or {}
            cons = d.get('Consequence', '')
            nmd = ''
            if any(c in cons for c in ('stop_gained', 'frameshift_variant')):
                if ctx.get('is_last_exon'):
                    nmd = 'NMD escape (last exon / ≤50nt rule)'
                elif ctx.get('nt_upstream_of_last_junction') is not None and \
                        0 <= (ctx.get('nt_upstream_of_last_junction') or 999) <= 50:
                    nmd = 'NMD escape (last exon / ≤50nt rule)'
                elif ctx:
                    nmd = 'NMD predicted'
                else:
                    nmd = 'NMD unknown (transcript not in GENCODE v44)'
            elif 'NMD_transcript_variant' in cons:
                nmd = 'transcript is NMD biotype'
            appris_ann, trifid = res.appris_by_tx.get(tid, ('', None))
            mane_status = res.mane_by_tx.get(tid, '')
            txr = res.gtex_tx_by_id.get(tid)
            gsum = res.gene_tx_sum(gene_id)
            iso_frac_rel, tx_tpm_rel = None, None
            if txr is not None and gsum:
                vals = dict(zip(res.gtex_tx_cols, txr[2:]))
                relc = [c for c in gtex_cols_rel if c in vals]
                if relc:
                    tx_tpm_rel = float(np.mean([vals[c] for c in relc]))
                    fr = [vals[c] / gsum[c] for c in relc if gsum[c] > 0]
                    iso_frac_rel = float(np.mean(fr)) if fr else None
                tx_tpm_max = float(max(vals.values()))
                tx_tpm_max_tissue = max(vals, key=vals.get)
            else:
                tx_tpm_max, tx_tpm_max_tissue = None, ''
            per_tx.append({
                'variant': vid, 'gene': symbol, 'transcript_id': tid, 'transcript_version': d.get('Feature', ''),
                'biotype': d.get('BIOTYPE', ''), 'consequence': cons, 'impact': d.get('IMPACT', ''),
                'exon': d.get('EXON', ''), 'intron': d.get('INTRON', ''),
                'exon_number_v44': ctx.get('exon_number'), 'n_exons_v44': ctx.get('n_exons'),
                'is_last_exon': ctx.get('is_last_exon'),
                'nt_upstream_of_last_junction': ctx.get('nt_upstream_of_last_junction'),
                'in_cds': ctx.get('in_cds'), 'nmd_status': nmd,
                'hgvsc': d.get('HGVSc', ''), 'hgvsp': d.get('HGVSp', ''),
                'mane_select': d.get('MANE_SELECT', ''), 'mane_plus_clinical': d.get('MANE_PLUS_CLINICAL', ''),
                'mane_status_v1.5': mane_status, 'canonical': d.get('CANONICAL', ''),
                'appris_vep': d.get('APPRIS', ''), 'appris': appris_ann, 'trifid_score': trifid,
                'tsl': d.get('TSL', ''),
                'gtex_tx_tpm_relevant_tissue_mean': None if tx_tpm_rel is None else round(tx_tpm_rel, 3),
                'gtex_isoform_fraction_relevant_tissue': None if iso_frac_rel is None else round(iso_frac_rel, 3),
                'gtex_tx_tpm_max': None if tx_tpm_max is None else round(tx_tpm_max, 3),
                'gtex_tx_tpm_max_tissue': tx_tpm_max_tissue,
            })
        # primary transcript selection
        def prio(t):
            return (0 if t['mane_select'] else 1, 0 if t['mane_plus_clinical'] else 1,
                    0 if str(t['appris']).startswith('PRINCIPAL') else 1, 0 if t['canonical'] == 'YES' else 1,
                    {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}.get(t['impact'], 4))
        per_tx.sort(key=prio)
        for t in per_tx:
            t['primary'] = ''
        if per_tx:
            per_tx[0]['primary'] = 'YES'
        prim = per_tx[0] if per_tx else {}
        prim_csq = next((d for d in tx_csq_gene if R.strip_version(d.get('Feature', '')) == prim.get('transcript_id')),
                        tx_csq_gene[0] if tx_csq_gene else csqs[0])
        tx_rows.extend(per_tx)

        # isoform-level consequences across all transcripts of the gene
        n_tx = len(per_tx)
        n_coding_hit = sum(1 for t in per_tx if t['impact'] in ('HIGH', 'MODERATE'))
        n_lof = sum(1 for t in per_tx if any(c in t['consequence'] for c in LOF_CSQ))
        n_pc = sum(1 for t in per_tx if t['biotype'] == 'protein_coding')

        # ── tissue expression (adult GTEx + HPA) ──
        gtpm = res.gene_tpm(gene_id)
        group_tpm = {}
        if gtpm:
            for g, dd in R.TISSUE_GROUPS.items():
                vals = [gtpm[c] for c in dd['gtex'] if c in gtpm]
                if vals:
                    group_tpm[g] = float(np.mean(vals))
        rel_tpm = [group_tpm[g] for g in tissues if g in group_tpm]
        gene_tpm_rel = max(rel_tpm) if rel_tpm else None
        gene_tpm_max = max(group_tpm.values()) if group_tpm else None
        gene_tpm_max_group = max(group_tpm, key=group_tpm.get) if group_tpm else ''
        hpa = {c.replace('HPA_consensus_', ''): prim_csq.get(c, '') for c in hpa_cols}
        # exon PSI proxy (GTEx) at the variant exon (or adjacent exon for splice-region variants)
        ctx_p = res.exon_context(prim.get('transcript_id', ''), pos) or {}
        coord = pos if ctx_p.get('exon_number') else (ctx_p.get('nearest_exon_mid')
                                                     if ctx_p.get('nearest_exon_dist', 999) <= 50 else None)
        psi, n_inc, n_all = (None, 0, 0)
        if coord and gene_id:
            psi, n_inc, n_all = res.exon_psi_gtex(gene_id, chrom, coord)
        psi_rel, psi_max_t, psi_min_t = None, ('', None), ('', None)
        if psi:
            relv = [psi[c] for c in gtex_cols_rel if c in psi and not np.isnan(psi[c])]
            psi_rel = float(np.mean(relv)) if relv else None
            clean = {k: x for k, x in psi.items() if not np.isnan(x)}
            if clean:
                psi_max_t = max(clean.items(), key=lambda kv: kv[1])
                psi_min_t = min(clean.items(), key=lambda kv: kv[1])
        for g, tpm in group_tpm.items():
            grp_psi = None
            if psi:
                pv = [psi[c] for c in R.TISSUE_GROUPS[g]['gtex'] if c in psi and not np.isnan(psi[c])]
                grp_psi = float(np.mean(pv)) if pv else None
            iso = None
            if prim.get('transcript_id') in res.gtex_tx_by_id:
                txr = res.gtex_tx_by_id[prim['transcript_id']]
                vals = dict(zip(res.gtex_tx_cols, txr[2:]))
                gsum = res.gene_tx_sum(gene_id) or {}
                fr = [vals[c] / gsum[c] for c in R.TISSUE_GROUPS[g]['gtex'] if c in vals and gsum.get(c, 0) > 0]
                iso = float(np.mean(fr)) if fr else None
            tissue_rows.append({'variant': vid, 'gene': symbol, 'tissue_group': g, 'tissue_ja': R.TISSUE_GROUPS[g]['ja'],
                                'disease_relevant': 'YES' if g in tissues else '',
                                'gene_tpm_gtex_mean': round(tpm, 3),
                                'primary_tx_isoform_fraction': None if iso is None else round(iso, 3),
                                'variant_exon_psi_proxy': None if grp_psi is None else round(grp_psi, 3),
                                'hpa_consensus': ';'.join(f'{c.replace("HPA_consensus_", "")}={prim_csq.get(c, "")}'
                                                          for c in HPA_BY_GROUP.get(g, []))})

        # ── developmental expression ──
        dev_prof = {}         # organ → stage → value
        for org in OrderedDict.fromkeys(evo_organs or ['Brain', 'Heart', 'Liver', 'Kidney']):
            p = res.evo_profile(gene_id, org)
            if p:
                dev_prof[f'evodevo:{org}'] = p
        bsp = res.brainspan_gene_profile(gene_id)
        if bsp:
            dev_prof['BrainSpan:brain'] = bsp
        bs_exon = res.brainspan_exon_psi(gene_id, chrom, coord or pos) if gene_id else None
        for k, p in dev_prof.items():
            src, org = k.split(':', 1)
            relevant = (src == 'evodevo' and org in evo_organs) or (src == 'BrainSpan' and brain_relevant)
            row = {'variant': vid, 'gene': symbol, 'source': src, 'organ': org,
                   'disease_relevant': 'YES' if relevant else '', 'unit': 'RPKM'}
            row.update({st: (None if st not in p else round(p[st], 3)) for st in R.STAGES})
            mx = max(p.values()) if p else 0
            row['peak_stage'] = max(p, key=p.get) if p else ''
            row['fetal_over_adult'] = (round(p['fetal'] / p['adult'], 2) if p.get('adult') and 'fetal' in p
                                       else None)
            st_used, _ = nearest_stage(p, stage) if stage else (max([x for x in PEDIATRIC_STAGES if x in p], key=lambda x: p[x]) if any(x in p for x in PEDIATRIC_STAGES) else None, '')
            row['onset_stage_used'] = st_used or ''
            row['onset_stage_fraction_of_peak'] = (round(p[st_used] / mx, 3) if st_used and mx > 0 else None)
            dev_rows.append(row)
        if bs_exon:
            row = {'variant': vid, 'gene': symbol, 'source': 'BrainSpan', 'organ': f'brain exon PSI proxy {bs_exon["exon"]}',
                   'disease_relevant': 'YES' if brain_relevant else '', 'unit': 'PSI(exon RPKM/gene RPKM)'}
            row.update({st: (None if st not in bs_exon['psi'] else round(bs_exon['psi'][st], 3)) for st in R.STAGES})
            pp = bs_exon['psi']
            row['peak_stage'] = max(pp, key=pp.get)
            row['fetal_over_adult'] = round(pp['fetal'] / pp['adult'], 2) if pp.get('adult') and 'fetal' in pp else None
            st_used, _ = nearest_stage(pp, stage) if stage else (max([x for x in PEDIATRIC_STAGES if x in pp], key=lambda x: pp[x]) if any(x in pp for x in PEDIATRIC_STAGES) else None, '')
            row['onset_stage_used'] = st_used or ''
            row['onset_stage_fraction_of_peak'] = (round(pp[st_used] / max(pp.values()), 3)
                                                   if st_used and max(pp.values()) > 0 else None)
            dev_rows.append(row)

        # D component
        d_vals, d_notes = [], []
        for k, p in dev_prof.items():
            src, org = k.split(':', 1)
            relevant = (src == 'evodevo' and org in evo_organs) or (src == 'BrainSpan' and brain_relevant)
            if not relevant:
                continue
            if win_w:
                frac, st_used, _val = window_score(p, win_w)
                st_note = f'窓={window_label(win_w)}'
            elif stage:
                st_used, st_note = nearest_stage(p, stage)
                mx0 = max(p.values())
                frac = p[st_used] / mx0 if (st_used and mx0 > 0) else 0.0
            else:
                ped = [x for x in PEDIATRIC_STAGES if x in p]
                st_used = max(ped, key=lambda x: p[x]) if ped else None
                st_note = 'onset未指定→小児期(胎児〜小児)の最大'
                mx0 = max(p.values())
                frac = p[st_used] / mx0 if (st_used and mx0 > 0) else 0.0
            if st_used is None:
                continue
            mx = max(p.values())
            sc = frac
            if p[st_used] >= 5:
                sc = max(sc, 0.7)
            if p[st_used] < 0.5:
                sc = min(sc, 0.2)
            d_vals.append(sc)
            d_notes.append(f'{org}@{R.STAGE_JA[st_used]}={p[st_used]:.1f} (peak {max(p, key=p.get)} {mx:.1f}){" " + st_note if st_note else ""}')
        D = float(np.mean(d_vals)) if d_vals else None

        # I component (isoform usage at onset stage if BrainSpan exon PSI available & brain relevant, else GTEx)
        I, i_note = None, ''
        bs_stage, bs_note = (None, '')
        if bs_exon and brain_relevant:
            if win_w:
                _f, bs_stage, _v = window_score(bs_exon['psi'], win_w)
                bs_note = f'窓={window_label(win_w)}'
            elif stage:
                bs_stage, bs_note = nearest_stage(bs_exon['psi'], stage)
            else:
                ped = [x for x in PEDIATRIC_STAGES if x in bs_exon['psi']]
                bs_stage = max(ped, key=lambda x: bs_exon['psi'][x]) if ped else None
                bs_note = 'onset未指定→小児期の最大'
        if bs_stage is not None:
            I = bs_exon['psi'][bs_stage]
            i_note = (f'BrainSpan exon PSI@{R.STAGE_JA[bs_stage]}={I:.2f} (fetal {bs_exon["psi"].get("fetal", float("nan")):.2f}'
                      f' / adult {bs_exon["psi"].get("adult", float("nan")):.2f}){" " + bs_note if bs_note else ""}')
        elif psi_rel is not None:
            I = psi_rel
            i_note = f'GTEx exon PSI proxy (relevant tissue)={I:.2f} [{n_inc}/{n_all} tx contain exon]'
        elif prim.get('gtex_isoform_fraction_relevant_tissue') is not None:
            I = prim['gtex_isoform_fraction_relevant_tissue']
            i_note = f'primary tx isoform fraction={I:.2f}'
        if I is not None:
            I = clip01(max(I, 0.05))

        # T component
        T = tpm_to_score(gene_tpm_rel) if gene_tpm_rel is not None else None
        t_note = (f'GTEx {"/".join(tissues)} TPM={gene_tpm_rel:.1f}' if gene_tpm_rel is not None
                  else 'relevant-tissue TPM unavailable')

        # P component: onset match (+ Exomiser phenotype score if present)
        d_stage, d_rows = res.gene_onset(symbol)
        if win_core and d_stage:
            onset_m = max(stage_dist_score(sx, d_stage) for sx in win_core)
        else:
            onset_m = stage_dist_score(stage, d_stage)
        pheno = fnum(carry.get('Pheno_Score')) if (hpo_terms and report_hpo) else None   # Exomiser ran without HPO → 0 is not evidence
        rv = rankvar.get(symbol)
        rv_rank = rv[0] if rv else None
        rv_score = rankvar_score(rv_rank) if (rv and hpo_terms) else None
        p_parts = [x for x in (onset_m, pheno, rv_score) if x is not None]
        P = max(0.1, float(np.mean(p_parts))) if p_parts else None
        onset_rows.append({'variant': vid, 'gene': symbol, 'patient_stage': stage,
                           'disease_earliest_stage': d_stage, 'onset_match': None if onset_m is None else round(onset_m, 3),
                           'exomiser_pheno_score': pheno, 'rankvar_rank': rv_rank,
                           'rankvar_score': None if rv_score is None else round(rv_score, 3),
                           'diseases': ' | '.join(f"{r['disease_id']} {r['disease_name']} [{r['onset_stages'] or 'onset NA'}]"
                                                  for r in d_rows[:8])})

        # V, G
        coh = res.cohort.get(vid)
        cohort_flag = ''
        if coh and coh[0] >= 3 and coh[0] / max(1, coh[2]) >= 0.2:
            cohort_flag = f'{coh[0]}/{coh[2]} 検体で再出現 (hom {coh[1]})'
        V, v_note, preds = variant_score(prim_csq, tx_csq_gene, carry, prim.get('nmd_status', ''), cohort_flag)
        G, g_note = gene_disease_score(prim_csq, carry)

        # ── "低発現 ≠ 除外": bulk-derived context scores are floored and flagged, not zeroed
        low_flags = []
        if T is not None and T < CL.FLOOR:
            low_flags.append(f'T 低発現 {gene_tpm_rel:.1f} TPM'); T = CL.FLOOR
        if D is not None and D < CL.FLOOR:
            low_flags.append('D 窓内低発現'); D = CL.FLOOR
        if I is not None and I < CL.FLOOR:
            low_flags.append('I 低 PSI/isoform'); I = CL.FLOOR
        # organ network: metabolic genes act in liver → metabolite → brain
        psys = (carry.get('Pathway_System') or '')
        if ('代謝' in psys or 'metabol' in psys.lower()) and 'liver' not in tissues and gtpm:
            liver = float(np.mean([gtpm[c] for c in R.TISSUE_GROUPS['liver']['gtex'] if c in gtpm] or [0]))
            t_liver = tpm_to_score(liver)
            if t_liver is not None and (T is None or t_liver > T):
                T = t_liver
                t_note += f'; 臓器間ネットワーク: 代謝系遺伝子 → 肝 TPM {liver:.1f} で評価 (肝→代謝物→標的臓器)'
        # cell type (OBSERVED, fetal cortex)
        C, c_note, c_prof = cell_layer.score(gene_id, symbol, celltypes) if celltypes else (None, '', {})
        # disease mechanism concordance
        gene_variant_index[symbol].append((vid, chrom, pos, ref, alt))
        M, m_note = CL.mechanism_score(prim.get('consequence', ''), prim.get('nmd_status', ''), carry, prim_csq,
                                       carry.get('Zygosity') or gt)
        # HPO semantic similarity (gene annotations ↔ patient terms)
        hs, hs_note = hpo_sim.score(hpo_terms, symbol)
        if hs is not None:
            p_parts2 = [x for x in (onset_m, pheno, rv_score, hs) if x is not None]
            P = max(0.1, float(np.mean(p_parts2)))
        # developmental trajectory + temporal concordance (first relevant evodevo organ)
        traj_label, traj_peak, traj_ratio, traj_str = '', '', None, ''
        evo_row = res.evo_by_id.get(gene_id)
        for org in evo_organs:
            tr = CL.trajectory(evo_row, org)
            if tr:
                traj_label, traj_peak, traj_ratio = CL.temporal_concordance(tr, win_w)
                traj_str = f'{org}: ' + ' '.join(f'{wk}w{v:.0f}' if wk < 40 else f'{(wk - 40) / 52:.0f}y{v:.0f}' for wk, v in tr)
                break
        # ── discovery categories ①-⑥ (the variant classes this layer is designed to rescue)
        cats = []
        if bs_exon and bs_exon['psi'].get('fetal') is not None:
            pf, pa = bs_exon['psi'].get('fetal'), bs_exon['psi'].get('adult')
            if pf >= 0.5 and (pa is None or pa <= 0.25 or pf / max(pa, 0.01) >= 3):
                cats.append('①発生期特異的exon')
        iso_rel = prim.get('gtex_isoform_fraction_relevant_tissue')
        if iso_rel is not None and iso_rel >= 0.5 and prim.get('transcript_id') in res.gtex_tx_by_id:
            txr0 = res.gtex_tx_by_id[prim['transcript_id']]
            gs0 = res.gene_tx_sum(gene_id) or {}
            vals0 = dict(zip(res.gtex_tx_cols, txr0[2:]))
            other = [vals0[c] / gs0[c] for c in vals0 if c not in gtex_cols_rel and gs0.get(c, 0) > 0]
            if other and iso_rel >= 2 * float(np.median(other)):
                cats.append('②組織特異的isoform')
        if prim.get('impact') in ('MODIFIER', 'LOW') and any(
                t['impact'] in ('HIGH', 'MODERATE') and t['biotype'] == 'protein_coding' for t in per_tx[1:]):
            cats.append('③MANE非codingだが別isoformでcoding')
        if (preds['SpliceAI'] or 0) >= 0.2 or 'splice' in prim.get('consequence', ''):
            cats.append('④splice')
        if n_lof and psi:
            clean = [x for x in psi.values() if not np.isnan(x)]
            if psi_rel is not None and clean:
                if psi_rel >= 0.8 and min(clean) <= 0.3:
                    cats.append('⑤exon usage偏在LoF(関連組織で必須exon)')
                elif psi_rel <= 0.3:
                    cats.append('⑤LoF in minor exon(関連組織で低使用)')
        for k, p in dev_prof.items():
            src, org = k.split(':', 1)
            relevant = (src == 'evodevo' and org in evo_organs) or (src == 'BrainSpan' and brain_relevant)
            if relevant and p.get('fetal') is not None and p['fetal'] >= 5 and p.get('adult') is not None \
                    and p['fetal'] / max(p['adult'], 0.1) >= 3:
                cats.append('⑥胎児期高発現遺伝子')
                break
        cats = list(OrderedDict.fromkeys(cats))
        comps = {'V': V, 'G': G, 'T': T, 'D': D, 'I': I, 'P': P, 'C': C, 'M': M}
        unknown = [k for k, x in comps.items() if x is None and not (k == 'C' and not celltypes)]

        def gmean(vals):
            vals = [x for x in vals if x is not None]
            return float(np.prod(vals) ** (1.0 / len(vals))) if vals else None
        MI = V                                                   # PREDICTED (+ClinVar/AF/cohort adjustments)
        ST = gmean([T, D, I, C])                                 # OBSERVED spatiotemporal relevance
        PM = gmean([G, P, M])                                    # phenotype / mechanism concordance
        blocks = {'MI': MI, 'ST': 0.5 if ST is None else ST, 'PM': 0.5 if PM is None else PM}
        score = blocks['MI'] * blocks['ST'] * blocks['PM']
        geo = score ** (1.0 / 3)
        # blind variant (validation): no ClinVar, no Exomiser/RankVar/report tier → biology + in-silico only
        p_blind = [x for x in (onset_m, hs) if x is not None]
        PM_blind = gmean([max(0.1, float(np.mean(p_blind))) if p_blind else None, M])
        blind_score = preds['v_blind'] * blocks['ST'] * (0.5 if PM_blind is None else PM_blind)
        bio = blocks['ST'] ** 3
        st_avail = [k for k in ('T', 'D', 'I', 'C') if comps[k] is not None]
        if len(st_avail) <= 1:
            consist = '評価不能'
        elif blocks['ST'] >= 0.70:
            consist = '高整合'
        elif blocks['ST'] >= 0.50:
            consist = '中整合'
        else:
            consist = '低整合'
        rationale = ' / '.join(x for x in [
            f'V={V:.2f} ({v_note})', f'G={G:.2f} ({g_note})',
            f'T={"NA" if T is None else f"{T:.2f}"} ({t_note})',
            f'D={"NA" if D is None else f"{D:.2f}"} ({"; ".join(d_notes) if d_notes else "発達期発現データなし/組織未指定"})',
            f'I={"NA" if I is None else f"{I:.2f}"} ({i_note or "isoform データなし"})',
            f'P={"NA" if P is None else f"{P:.2f}"} (onset patient={stage or "NA"} vs disease={d_stage or "NA"}'
            + (f', Exomiser pheno={pheno:.2f}' if pheno is not None else '')
            + (f', RankVar rank={rv_rank:.0f}→{rv_score:.2f}' if rv_score is not None else '')
            + (f', HPO類似={hs:.2f} [{hs_note}]' if hs is not None else '')
            + ('' if hpo_terms else ', HPO無しのため Exomiser/RankVar は不使用') + ')',
            f'C={"NA" if C is None else f"{C:.2f}"} ({c_note or "cell type 層なし"})',
            f'M={M:.2f} ({m_note})',
            (f'時間的一致: {traj_label} — {traj_peak}' if traj_label else ''),
            (f'低発現フロア: {"; ".join(low_flags)} (バルクの低発現は除外条件にしない)' if low_flags else ''),
        ] if x)
        summary_rows.append({
            'variant': vid, 'chr': chrom, 'pos': pos, 'ref': ref, 'alt': alt, 'GT': gt, 'gene': symbol,
            'gene_id': gene_id, 'sources': v.get('sources', ''), 'caller': v.get('Caller', ''), 'report_tier': carry.get('Tier', ''),
            'report_rank': carry.get('Rank', ''), 'disease': carry.get('Disease', ''), 'MOI': carry.get('MOI', ''),
            'zygosity': carry.get('Zygosity', ''), 'ClinVar': carry.get('ClinVar', '') or prim_csq.get('ClinVar_CLNSIG', ''),
            'primary_transcript': prim.get('transcript_version', ''), 'primary_basis': (
                'MANE Select' if prim.get('mane_select') else 'MANE Plus Clinical' if prim.get('mane_plus_clinical')
                else 'APPRIS principal' if str(prim.get('appris', '')).startswith('PRINCIPAL')
                else 'Ensembl canonical' if prim.get('canonical') == 'YES' else 'highest impact'),
            'consequence_primary': prim.get('consequence', ''), 'impact_primary': prim.get('impact', ''),
            'hgvsc': prim.get('hgvsc', ''), 'hgvsp': prim.get('hgvsp', ''),
            'exon': prim.get('exon', ''), 'exon_number_v44': prim.get('exon_number_v44'),
            'n_exons': prim.get('n_exons_v44'), 'is_last_exon': prim.get('is_last_exon'),
            'nmd_status': prim.get('nmd_status', ''), 'appris_primary': prim.get('appris', ''),
            'trifid_primary': prim.get('trifid_score'),
            'n_transcripts_hit': n_tx, 'n_protein_coding_tx': n_pc, 'n_tx_coding_impact': n_coding_hit, 'n_tx_LoF': n_lof,
            'isoform_consequence_summary': '; '.join(
                f"{t['transcript_id']}{'*' if t['primary'] else ''}:{t['consequence'].split('&')[0]}"
                f"{'[' + t['appris'] + ']' if t['appris'] else ''}" for t in per_tx[:12]),
            'disease_relevant_tissues': ','.join(tissues),
            'gene_tpm_relevant_tissue_max': None if gene_tpm_rel is None else round(gene_tpm_rel, 2),
            'gene_tpm_top_tissue_group': gene_tpm_max_group,
            'gene_tpm_top': None if gene_tpm_max is None else round(gene_tpm_max, 2),
            'hpa_relevant': ';'.join(f'{k}={x}' for k, x in hpa.items() if x),
            'primary_tx_tpm_relevant': prim.get('gtex_tx_tpm_relevant_tissue_mean'),
            'primary_tx_isoform_fraction_relevant': prim.get('gtex_isoform_fraction_relevant_tissue'),
            'exon_psi_gtex_relevant': None if psi_rel is None else round(psi_rel, 3),
            'exon_psi_gtex_max': f'{psi_max_t[0]}={psi_max_t[1]:.2f}' if psi_max_t[1] is not None else '',
            'exon_psi_gtex_min': f'{psi_min_t[0]}={psi_min_t[1]:.2f}' if psi_min_t[1] is not None else '',
            'exon_psi_tx_count': f'{n_inc}/{n_all}' if n_all else '',
            'dev_profile_relevant': ' | '.join(
                f'{k}: ' + ' '.join(f'{R.STAGE_JA[st]}{p[st]:.1f}' for st in R.STAGES if st in p)
                for k, p in dev_prof.items()
                if (k.startswith('evodevo:') and k.split(':', 1)[1] in evo_organs) or (k.startswith('BrainSpan') and brain_relevant)),
            'dev_peak_stage_relevant': ';'.join(
                f'{k.split(":", 1)[1]}={max(p, key=p.get)}' for k, p in dev_prof.items()
                if (k.startswith('evodevo:') and k.split(':', 1)[1] in evo_organs) or (k.startswith('BrainSpan') and brain_relevant)),
            'brainspan_exon_psi_fetal': None if not bs_exon else bs_exon['psi'].get('fetal'),
            'brainspan_exon_psi_child': None if not bs_exon else bs_exon['psi'].get('child'),
            'brainspan_exon_psi_adult': None if not bs_exon else bs_exon['psi'].get('adult'),
            'patient_stage': stage, 'bio_window': window_label(win_w), 'disease_onset_stage_earliest': d_stage,
            'insilico_tier': preds.get('tier', ''), 'insilico_note': preds.get('tier_note', ''),
            'BayesDel_noAF': preds.get('BayesDel'), 'discovery_categories': ';'.join(cats),
            'onset_match': None if onset_m is None else round(onset_m, 3),
            'exomiser_pheno_score': pheno, 'rankvar_rank': rv_rank,
            'REVEL': preds['REVEL'], 'AlphaMissense': preds['AlphaMissense'], 'CADD': preds['CADD'],
            'SpliceAI': preds['SpliceAI'], 'gnomAD_AF': preds.get('gnomAD_AF'),
            'gnomAD_EAS_AF': fnum(carry.get('gnomAD_EAS_AF')) if carry.get('gnomAD_EAS_AF') else fnum(prim_csq.get('gnomAD4.1_joint_EAS_AF')),
            'ToMMo_AF': fnum(carry.get('ToMMo_AF')), 'gnomAD_Hom': carry.get('gnomAD_Hom', ''),
            'block_MolecularImpact(PREDICTED)': round(blocks['MI'], 3), 'block_Spatiotemporal(OBSERVED)': round(blocks['ST'], 3),
            'block_PhenotypeMechanism': round(blocks['PM'], 3),
            'C_celltype': None if C is None else round(C, 3), 'celltype_note': c_note,
            'M_mechanism': round(M, 3), 'mechanism_note': m_note,
            'hpo_similarity': None if hs is None else round(hs, 3),
            'temporal_concordance': traj_label, 'expression_peak': traj_peak, 'trajectory': traj_str,
            'low_expression_flags': ';'.join(low_flags),
            'treatability': ' | '.join(str(carry.get(k)) for k in ('Pathway_Actionability', 'Pathway_State') if carry.get(k)),
            'pathway_system': carry.get('Pathway_System', ''),
            'blind_score': round(blind_score, 5), 'V_insilico_blind': round(preds['v_blind'], 3),
            'V_variant': round(V, 3), 'G_gene_disease': round(G, 3),
            'T_tissue': None if T is None else round(T, 3), 'D_development': None if D is None else round(D, 3),
            'I_isoform': None if I is None else round(I, 3), 'P_phenotype': None if P is None else round(P, 3),
            'unknown_components': ','.join(unknown), 'cohort_recurrent': cohort_flag,
            'relevance_score': round(score, 5), 'relevance_geomean': round(geo, 3),
            'bio_time_axis_TxDxI': round(bio, 3), 'consistency': consist, 'rationale': rationale,
            '_chrom': chrom, '_pos': pos, '_ref': ref, '_alt': alt,
        })
        if (i + 1) % 100 == 0:
            log(f'  {i + 1}/{len(vdf)}')

    # ── developing-neocortex isoform re-annotation (Patowary 2024) ──
    deviso = {}
    if not args.no_dev_isoform and DEVISO.available() and summary_rows:
        try:
            cand = [(r['chr'], r['pos'], r['ref'], r['alt']) for r in summary_rows if r.get('gene_id') is not None]
            prim_map = {r['variant']: r.get('consequence_primary', '') for r in summary_rows}
            t0 = time.time()
            deviso = DEVISO.reannotate(cand, prim_map, workdir=os.path.join(out_dir, 'dev_isoform_vep'))
            log(f'fetal cortex isoform re-annotation: {len(deviso)} variants in {time.time() - t0:.0f}s')
        except Exception as e:  # noqa: BLE001
            log(f'  fetal isoform re-annotation failed: {e!r}')
    for r in summary_rows:
        d = deviso.get(r['variant'])
        for k in ('fetal_consequence', 'fetal_impact', 'fetal_transcript', 'fetal_tx_category', 'fetal_tx_novelty',
                  'fetal_tx_counts_VZ/CP', 'fetal_hgvsc', 'fetal_hgvsp', 'fetal_n_tx', 'fetal_n_coding_tx',
                  'fetal_n_expressed_tx', 'fetal_more_severe_than_MANE', 'fetal_novel_isoform_exonic', 'fetal_tx_detail'):
            r[k] = d.get(k) if d else None
        if not d or 'relevance_score' not in r:
            continue
        # re-prioritisation: MANE non-coding/low but fetal isoform coding or splice → V uses the fetal consequence
        if d.get('fetal_more_severe_than_MANE') == 'YES' and d.get('fetal_impact') in ('HIGH', 'MODERATE'):
            tier_f, v_f, note_f = insilico.summarize(d['fetal_consequence'], '', revel=r.get('REVEL'), bayesdel=r.get('BayesDel_noAF'),
                                                     cadd=r.get('CADD'), am=r.get('AlphaMissense'), spliceai=r.get('SpliceAI'))
            pr = {'gnomAD_AF': r.get('gnomAD_AF'), 'clinvar': (r.get('ClinVar') or '').lower()}
            v_adj, _ = adjust_v(v_f * 0.9, pr, {'Inheritance_Mechanism': ''}, r.get('cohort_recurrent') or None)
            v_new = max(r['V_variant'], round(v_adj, 3))
            if v_new > r['V_variant']:
                cats = [c for c in (r.get('discovery_categories') or '').split(';') if c]
                cats.append(f"③胎児isoformで{d['fetal_consequence'].split('&')[0]} ({d['fetal_tx_category'] or 'isoform'})")
                r['discovery_categories'] = ';'.join(OrderedDict.fromkeys(cats))
                r['rationale'] += f" / 胎児皮質 isoform 再アノテ: {d['fetal_transcript']} {d['fetal_consequence'].split('&')[0]} [{tier_f}] → V {r['V_variant']:.2f}→{v_new:.2f}"
                r['V_variant'] = v_new
                r['block_MolecularImpact(PREDICTED)'] = round(v_new, 3)
                sc = v_new * r['block_Spatiotemporal(OBSERVED)'] * r['block_PhenotypeMechanism']
                r['relevance_score'] = round(sc, 5)
                r['relevance_geomean'] = round(sc ** (1.0 / 3), 3)
    # ── patient genetic background: cis / trans for genes with ≥2 candidate variants (WhatsHap)
    if phase_layer.available():
        ph = {}
        for g, lst in gene_variant_index.items():
            if len(lst) < 2:
                continue
            gts = {vid: phase_layer.lookup(c, p, rf, al) for vid, c, p, rf, al in lst}
            for vid, c, p, rf, al in lst:
                rels = []
                for vid2, *_ in lst:
                    if vid2 == vid:
                        continue
                    rels.append(f'{vid2}:{phase_layer.relation(gts[vid], gts[vid2])}')
                ph[vid] = (gts[vid][0], ';'.join(rels))
        for r in summary_rows:
            if r['variant'] in ph:
                r['phased_GT'], r['phase_relation'] = ph[r['variant']]
                if 'trans' in r['phase_relation'] and r.get('M_mechanism') is not None and 'AR' in str(r.get('MOI', '')):
                    r['M_mechanism'] = 1.0
                    r['mechanism_note'] = (r.get('mechanism_note') or '') + '; 同一遺伝子内に trans の第 2 変異 (WhatsHap) → biallelic'
                    r['rationale'] += ' / 位相: ' + r['phase_relation']
    # ── AlphaGenome Atlas (PREDICTED) — optional
    ag = {}
    if not args.no_alphagenome and AG.available() and summary_rows:
        try:
            ag = AG.query([(r['_chrom'], r['_pos'], r['_ref'], r['_alt']) for r in summary_rows if '_chrom' in r], out_dir)
            log(f'AlphaGenome Atlas: {sum(1 for v in ag.values() if v.get("pred_AVI") is not None)} variants scored')
        except Exception as e:  # noqa: BLE001
            log(f'  AlphaGenome layer failed: {e!r}')
    for r in summary_rows:
        a = ag.get(r['variant'], {})
        for k in AG.COLS:
            r[k] = a.get(k)
        if not ag:
            r['pred_ag_note'] = AG.status()
        for k in ('_chrom', '_pos', '_ref', '_alt'):
            r.pop(k, None)
    # blind rank (validation: no ClinVar / Exomiser / RankVar / report tier)
    scored = [r for r in summary_rows if 'blind_score' in r]
    for i, r in enumerate(sorted(scored, key=lambda x: -x['blind_score'])):
        r['blind_rank'] = i + 1
    SVRS.apply(summary_rows)
    summ = pd.DataFrame(summary_rows)
    if 'SVRS' in summ.columns:
        # primary order = SVRS (additive PoC model); multiplicative relevance kept as mult_rank
        summ = summ.sort_values(['SVRS', 'relevance_score'], ascending=False, na_position='last').reset_index(drop=True)
        summ.insert(0, 'dev_rank', range(1, len(summ) + 1))
        summ['mult_rank'] = summ['relevance_score'].rank(ascending=False, method='first').astype('Int64')
    log(f'annotated {len(summ)} variants ({n_missing} not found in VEP VCF)')

    # ── write outputs ──
    sample = info['sample']
    base = os.path.join(out_dir, f'{sample}_dev_aware_annotation')
    ctx = {
        'sample': sample, 'results_dir': info['results_dir'], 'vep_vcf': info['vep_vcf'], 'report': info['report'],
        'hpo_terms': hpo_terms, 'hpo_detail': hpo_detail, 'tissues': tissues, 'tissues_auto': auto_tissues,
        'patient_stage': stage, 'patient_stage_how': stage_how, 'onset_arg': args.onset, 'assembly_check': ctx_assembly,
        'bio_window': window_label(win_w), 'bio_window_weights': win_w, 'bio_window_detail': win_detail,
        'window_review_status': window_review,
        'baseline_contains_alpha_family': True,   # integrated-report Ranking uses AlphaMissense/REVEL/CADD/SpliceAI
        'coverage': {
            'n': int(len(summ)),
            'T_tissue': int(summ['T_tissue'].notna().sum()) if 'T_tissue' in summ else 0,
            'D_development': int(summ['D_development'].notna().sum()) if 'D_development' in summ else 0,
            'I_isoform': int(summ['I_isoform'].notna().sum()) if 'I_isoform' in summ else 0,
            'C_celltype': int(summ['C_celltype'].notna().sum()) if 'C_celltype' in summ else 0,
            'fetal_isoform': int(summ['fetal_consequence'].notna().sum()) if 'fetal_consequence' in summ else 0,
            'pred_AVI': int(summ['pred_AVI'].notna().sum()) if 'pred_AVI' in summ else 0,
            'exact_window_usage': int(summ['usage_metric_used'].astype(str).str.contains('window').sum()) if 'usage_metric_used' in summ else 0,
        },
        'rankvar_file': info.get('rankvar', ''), 'patient_context_used': pctx,
        'n_variants': int(len(summ)), 'n_missing_in_vep': n_missing, 'variant_source': args.source,
        'candidate_set': candidate_set,
        'resources': R.load('versions') or {}, 'resources_available': res.avail,
        'generated': time.strftime('%Y-%m-%d %H:%M'),
        'score_formula': 'Relevance = MolecularImpact[PREDICTED: V (in-silico tier, ClinVar, AF, cohort; +AlphaGenome)] × Spatiotemporal[OBSERVED: gmean(T tissue, D developmental window, I isoform/exon PSI, C fetal cell type)] × PhenotypeMechanism[gmean(G gene-disease, P onset+HPO similarity+Exomiser+RankVar, M mechanism)]; blind_score = V(no ClinVar) × Spatiotemporal × gmean(P onset+HPO only, M)',
        'celltypes': celltypes, 'layers': {'celltype': cell_layer.available(), 'hpo_similarity': hpo_sim.available(),
                                           'phasing': phase_layer.available(), 'alphagenome': AG.status(), 'dev_isoforms': DEVISO.available()},
    }
    tx_df, ti_df, dev_df, on_df = (pd.DataFrame(tx_rows), pd.DataFrame(tissue_rows),
                                   pd.DataFrame(dev_rows), pd.DataFrame(onset_rows))
    summ.to_csv(base + '.tsv', sep='\t', index=False)
    tx_df.to_csv(base + '.transcripts.tsv', sep='\t', index=False)
    with open(base + '.context.json', 'w') as fh:
        json.dump(ctx, fh, ensure_ascii=False, indent=2, default=str)
    # run manifest: SHA-256 of code + resource tables, args, environment (svrs_mvp practice)
    try:
        import hashlib, platform
        def sha(p):
            h = hashlib.sha256()
            with open(p, 'rb') as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b''):
                    h.update(chunk)
            return h.hexdigest()
        code = sorted(glob.glob(os.path.join(HERE, '*.py')))
        resf = [R.path(k) for k in R.FILES if os.path.exists(R.path(k))]
        manifest = {'sample': sample, 'generated': ctx['generated'], 'args': vars(args),
                    'python': platform.python_version(), 'pandas': pd.__version__,
                    'code_sha256': {os.path.basename(p): sha(p) for p in code},
                    'resource_sha256': {os.path.basename(p): sha(p) for p in resf},
                    'inputs': {'vep_vcf': info['vep_vcf'], 'report': info['report'], 'rankvar': info.get('rankvar', '')},
                    'assembly_check': ctx.get('assembly_check', ''), 'window_review_status': window_review,
                    'baseline_contains_alpha_family': True, 'research_use_only': True,
                    'note': 'SVRS is a candidate re-ranking heuristic (untrained); not a pathogenicity probability or diagnostic yield claim'}
        with open(base + '.run_manifest.json', 'w') as fh:
            json.dump(manifest, fh, ensure_ascii=False, indent=2, default=str)
    except Exception as e:  # noqa: BLE001
        log(f'  manifest failed: {e!r}')
    write_xlsx(base + '.xlsx', summ, tx_df, ti_df, dev_df, on_df, ctx)
    write_md(base + '.md', summ, ctx)
    try:
        render_html(base)
    except Exception as e:  # noqa: BLE001
        log(f'  HTML summary failed: {e!r}')
    try:
        svrs_db.write_db(base)
    except Exception as e:  # noqa: BLE001
        log(f'  sqlite export failed: {e!r}')
    log(f'outputs: {base}.xlsx / .html / .sqlite / .tsv / .transcripts.tsv / .context.json / .md')
    return base


README_ROWS = [
    ('目的', 'variant を「患者の組織 × 発達時期 × isoform」の生物学的時間軸で再評価する独立レイヤー。既存の病原性判定 (ACMG/Exomiser/RankVar) を置き換えず、genotype–phenotype 整合性の補助軸を与える。'),
    ('GENE 層', 'MANE Select / MANE Plus Clinical (VEP 115 + MANE v1.5) / APPRIS principal + TRIFID score / Ensembl canonical / 全 isoform。primary transcript はこの優先順位で選択。'),
    ('VARIANT 層', 'transcript ごとの consequence・IMPACT・exon 番号 (GENCODE v44)・CDS 内外・NMD 予測 (最終 exon / 最終 junction 上流 ≤50nt は NMD 回避)。'),
    ('TISSUE 層', '患者 HPO → HPO 上位臓器系 → 組織群 (brain/heart/liver/kidney/muscle/…)。GUI で手動上書き可。'),
    ('EXPRESSION 層 (成人)', 'GTEx v8: 遺伝子 median TPM (54 組織)、transcript median TPM (RSEM)、isoform fraction = tx TPM / 遺伝子 ΣTPM、exon PSI proxy = 変異 exon を含む transcript の ΣTPM / 遺伝子 ΣTPM (GENCODE v26)。HPA consensus は VEP dbNSFP 由来。'),
    ('DEVELOPMENT 層', 'evodevo (Cardoso-Moreira 2019: brain/cerebellum/heart/kidney/liver/testis/ovary, 4wpc→senior) と BrainSpan (脳, 8pcw→40y, 遺伝子 + exon RPKM; exon PSI proxy = exon RPKM / gene RPKM) を fetal/neonatal/infant/child/adolescent/adult に集約。'),
    ('PHENOTYPE 層', '患者発症時期 (指定 or HPO onset 項) と遺伝子の疾患 onset (HPO phenotype.hpoa の最早 onset) の距離、Exomiser phenotype score。'),
    ('SVRS (主順位)', 'Spatiotemporal Variant Relevance Score = A 分子影響 30 (AVI 10 / coding 5 / splicing 5 / regulatory 5 / 保存性 5) + B 時空間 30 (組織 6 / cell type 6 / 発達時期 8 / isoform 5 / exon PSI 5) + C 表現型 20 (HPO 類似 10 / onset 5 / 特異性 5) + D 機序 15 (遺伝形式 5 / 分子機序 5 / 遺伝子–疾患 5) + E 集団・遺伝的背景 5。各小項目はデータ無し = 中立 (40%)、低証拠 = 床 15%、高証拠 = 満点 (非対称)。ablation 列 svrs_baseline → +alphagenome → +tissue → +stage → +isoform → +celltype → svrs_full と blind (ClinVar/Tier/Exomiser/RankVar 伏せ) を併記。'),
    ('3 ブロック構造', 'Relevance = MolecularImpact (PREDICTED: in silico tier・ClinVar・AF・コホート; AlphaGenome があれば追加) × Spatiotemporal (OBSERVED: T 組織・D 発達窓・I isoform/PSI・C 胎児 cell type の幾何平均) × PhenotypeMechanism (G・P・M の幾何平均)。予測 (PREDICTED) と実測 (OBSERVED) は別ブロックで自己補強しない。blind_score / blind_rank は ClinVar・Exomiser・RankVar・Tier を伏せた検証用 (既知病的変異を隠して生物学だけで上がるか)。'),
    ('C (cell type)', 'Polioudakis 2019 胎児皮質 GW17-18 scRNA (16 クラスター、発現細胞率 ≥10% のみ収載)。患者 HPO → 関連 cell type (小頭症/皮質形成 → 前駆細胞 vRG/oRG/IP、てんかん → 興奮性/介在ニューロン、白質 → OPC …)。関連 cell type の発現細胞率 /50% (上限 1)。未検出は 0.25 (希少 cell type 未測定の可能性)。'),
    ('M (mechanism)', 'consequence × 既知機序: LoF(NMD)×HI/LoF 不耐性 = 1.0、NMD 回避短縮蛋白×DN/GOF = 0.9、LoF×DN/GOF 遺伝子 = 0.4、missense×DN/GOF = 1.0、missense×HI = 0.7、AR het = 0.5 (trans の第 2 変異あり/ホモ = 1.0)。ClinGen HI score・pLI・LOEUF・統合レポートの Gene_Mechanism を使用。'),
    ('低発現 ≠ 除外', 'T/D/I/C は 0.25 未満に落とさず low_expression_flags に記録 (バルクで低くても希少 cell type で高い可能性)。'),
    ('時間的一致', 'evodevo の週単位 trajectory から発現ピーク時期を求め、病態成立の窓と比較 (一致 / 先行 / 遅延)。'),
    ('位相 (患者背景)', 'WhatsHap phased VCF から同一遺伝子内 2 変異の cis/trans を判定、AR で trans なら M=1.0。'),
    ('AlphaGenome Atlas', 'API key があれば AVI と splicing/expression/chromatin/polyA スコアを PREDICTED 列 (pred_*) に付加 (venv 隔離、キャッシュ)。無ければ pred_ag_note に理由。'),
    ('整合性ラベル', 'Spatiotemporal ブロック (T,D,I,C の幾何平均) ≥0.70 高整合 / ≥0.50 中整合 / <0.50 低整合 / 利用可能成分 1 以下で評価不能。relevance_geomean は 3 ブロック積の立方根。'),
    ('V (variant / in silico)', 'ClinGen SVI 較正閾値 (Pejaver 2022) で tier 化: REVEL ≥0.644/0.773/0.932、BayesDel_noAF ≥0.13/0.27/0.50、CADD ≥25.3/28.1、AlphaMissense ≥0.792/0.906/0.990 (supporting/moderate/strong)、SpliceAI ≥0.2 supporting・≥0.5 moderate、BP4 は REVEL ≤0.183 等。LoF は NMD 予測で PVS1 相当 1.0、NMD 回避 0.7。tier→ strong 1.0 / moderate 0.85 / supporting 0.7 / 不定 0.45 / BP4 0.2–0.1。ClinVar P/LP で ≥0.9、B/LB で ≤0.1、conflicting は中立。gnomAD AF >5% ×0.05、>1% ×0.3、>0.1% ×0.7。複数ツールの最良 tier を採用 (ACMG 分類本体の single-tool 規則とは別)。'),
    ('生物学的時間窓', '診断年齢 ≠ 発症年齢 ≠ 病態成立の時間窓。HPO 各項目から窓を推定 (構造異常→胎児期、発作/筋緊張低下→発症時期、神経発達→乳児〜小児 …; patient_context.json の hpo_onset / window で上書き) し、D と I は窓内の最大 (隣接時期は重み 0.5) で評価。'),
    ('発生期 isoform 再アノテ', 'Patowary 2024 Science の発生期大脳皮質 long-read isoform (213k transcripts, hg19→hg38 liftover, SQANTI3 CDS) で候補変異を VEP 再アノテーション。fetal_consequence / fetal_transcript / novelty / VZ-CP counts。MANE より重い consequence で HIGH/MODERATE になる変異は V を胎児 isoform の tier×0.9 で再評価 (③ にフラグ)。'),
    ('拾いたい型 (discovery_categories)', '①発生期特異的 exon (BrainSpan PSI 胎児≥0.5 かつ成人≤0.25) ②組織特異的 isoform (関連組織 fraction ≥0.5 かつ他組織中央値の 2 倍) ③MANE では非 coding だが別 isoform で coding ④splice (SpliceAI ≥0.2 or splice consequence) ⑤exon usage の偏った LoF ⑥胎児期高発現遺伝子 (胎児≥5 RPKM かつ胎児/成人≥3)。'),
    ('G (gene-disease)', 'GenCC definitive/strong or 既知疾患遺伝子=1.0、OMIM 関連=0.9、moderate=0.7、limited/disputed=0.4、関連なし=0.2。'),
    ('T (tissue)', '疾患関連組織群の GTEx 遺伝子 TPM (群内平均の最大) を log スケール変換: TPM 10→1.0, 1→0.29, 0.1→0.05。'),
    ('D (development)', '関連臓器の発達期プロファイルで、患者発症時期の発現 / 全時期最大。発症時期 ≥5 RPKM なら ≥0.7、<0.5 RPKM なら ≤0.2。複数臓器・データ源は平均。発症時期未指定なら小児期 (胎児〜小児) の最大で評価 (小児希少疾患コホートの既定)。'),
    ('コホート再出現', 'cohort_recurrence.tsv (cohort_recurrence.py で作成) に載る、コホートの 20% 以上かつ 3 検体以上で再出現する変異は V×0.1 (整列アーティファクト / gnomAD に無い常在 indel 疑い)。cohort_recurrent 列に記録。'),
    ('I (isoform)', '脳関連かつ BrainSpan exon データありなら発症時期の exon PSI proxy、なければ GTEx 関連組織の exon PSI proxy (分母は変異座標をゲノム上で跨ぐ transcript のみ; RSEM の断片 transcript で希釈しない)、なければ primary transcript の isoform fraction。'),
    ('P (phenotype)', 'onset_match = 1 − |患者 stage − 疾患 stage| / 5、Exomiser Pheno_Score、RankVar (rank r → 1/(1+ln r)) の平均 (あるもののみ、下限 0.1)。HPO 未登録なら Exomiser/RankVar は使わない。'),
    ('AR carrier', '統合レポートの Inheritance_Mechanism が carrier (AR het, 第2ヒット未確認) なら V×0.5。'),
    ('整合性ラベル', 'T・D・I のうち値があるものの幾何平均相当で判定 (D が無い骨格・皮膚系でも不利にならない)。'),
    ('一般集団頻度', 'gnomAD (全体・EAS 東アジア) と ToMMo (日本人) の AF を Variant_Summary と HTML に表示。gnomAD AF は V の頻度ゲートにも使用。'),
    ('限界', 'PSI は junction read ベースでなく transcript 定量からの proxy。GTEx は成人 (20–70 歳) のみ。evodevo は 7 臓器、BrainSpan は脳のみで新生児期 (0–1 か月) のサンプルが無い。BrainSpan exon は GENCODE v10/hg19 を liftover。骨格・眼・耳など bulk RNA が無い組織は線維芽細胞などで代替または評価不能。'),
    ('免責', '研究用補助指標。臨床判定は ACMG/AMP ガイドラインと専門医の総合判断に従うこと。'),
]


def write_xlsx(path, summ, tx_df, ti_df, dev_df, on_df, ctx):
    with pd.ExcelWriter(path, engine='openpyxl') as xw:
        readme = pd.DataFrame(README_ROWS, columns=['項目', '説明'])
        meta = pd.DataFrame([
            ('sample', ctx['sample']), ('generated', ctx['generated']), ('HPO', ', '.join(ctx['hpo_terms'])),
            ('disease-relevant tissues', ', '.join(ctx['tissues']) + (' (auto)' if ctx['tissues'] == ctx['tissues_auto'] else ' (manual)')),
            ('patient stage', f"{ctx['patient_stage'] or 'NA'} — {ctx['patient_stage_how']}"),
            ('VEP VCF', ctx['vep_vcf']), ('report', ctx['report']),
            ('variants', ctx['n_variants']), ('not found in VEP', ctx['n_missing_in_vep']),
            ('score formula', ctx['score_formula']),
        ] + [(f'resource: {k}', v) for k, v in ctx['resources'].items() if k != 'files'],
            columns=['項目', '説明'])
        pd.concat([meta, pd.DataFrame([('', '')], columns=['項目', '説明']), readme]).to_excel(
            xw, sheet_name='README_説明', index=False)
        summ.to_excel(xw, sheet_name='Variant_Summary', index=False)
        tx_df.to_excel(xw, sheet_name='Transcript_Detail', index=False)
        ti_df.to_excel(xw, sheet_name='Tissue_Expression', index=False)
        dev_df.to_excel(xw, sheet_name='Developmental_Expression', index=False)
        on_df.to_excel(xw, sheet_name='Onset_Consistency', index=False)
        pcdf = pd.DataFrame(ctx['hpo_detail'])
        wdf = pd.DataFrame(ctx.get('bio_window_detail', []))
        if len(wdf):
            pcdf = pd.concat([pcdf, pd.DataFrame([{}]), pd.DataFrame([{'hpo_id': '生物学的時間窓', 'hpo_name': ctx.get('bio_window', '')}]),
                              wdf.rename(columns={'stages': 'systems', 'reason': 'tissue_groups'})], ignore_index=True)
        pcdf.to_excel(xw, sheet_name='Patient_Context', index=False)
        for ws in xw.book.worksheets:
            ws.freeze_panes = 'A2'
            for col in ws.columns:
                width = max(10, min(60, max(len(str(c.value)) if c.value is not None else 0 for c in col[:200]) + 2))
                ws.column_dimensions[col[0].column_letter].width = width
        # colour consistency column
        try:
            from openpyxl.styles import PatternFill
            ws = xw.book['Variant_Summary']
            hdr = [c.value for c in ws[1]]
            if 'consistency' in hdr:
                ci = hdr.index('consistency') + 1
                fills = {'高整合': 'C6EFCE', '中整合': 'FFEB9C', '低整合': 'FFC7CE', '評価不能': 'D9D9D9'}
                for row in ws.iter_rows(min_row=2, min_col=ci, max_col=ci):
                    f = fills.get(row[0].value)
                    if f:
                        row[0].fill = PatternFill('solid', fgColor=f)
        except Exception:  # noqa: BLE001
            pass


def write_md(path, summ, ctx):
    lines = [f"# Age / Tissue / Isoform-aware annotation — {ctx['sample']}", '',
             f"- 生成: {ctx['generated']}", f"- HPO: {', '.join(ctx['hpo_terms'])}",
             f"- 疾患関連組織: {', '.join(ctx['tissues']) or 'NA'}",
             f"- 患者発症時期: {ctx['patient_stage'] or 'NA'} ({ctx['patient_stage_how']})",
             f"- 変異数: {ctx['n_variants']} (VEP 未検出 {ctx['n_missing_in_vep']})", '',
             f"スコア: {ctx['score_formula']}", '']
    if 'consistency' in summ.columns:
        lines.append('## 整合性の分布')
        for k, n in summ['consistency'].value_counts().items():
            lines.append(f'- {k}: {n}')
        lines += ['', '## 上位 30 (relevance_score 順)', '',
                  '| rank | gene | variant | consequence | primary tx | NMD | T | D | I | P | score | 整合性 |',
                  '|---|---|---|---|---|---|---|---|---|---|---|---|']
        def na(x):
            return 'NA' if x is None or (isinstance(x, float) and math.isnan(x)) else x
        for r in summ.head(30).to_dict('records'):
            r = {k: na(x) for k, x in r.items()}
            lines.append(f"| {r['dev_rank']} | {r['gene']} | {r['variant']} | {r['consequence_primary']} | "
                         f"{r['primary_transcript']} ({r['primary_basis']}) | {r['nmd_status']} | {r['T_tissue']} | "
                         f"{r['D_development']} | {r['I_isoform']} | {r['P_phenotype']} | {r['relevance_geomean']} | {r['consistency']} |")
    with open(path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--results-dir', required=False)
    ap.add_argument('--sample')
    ap.add_argument('--vep-vcf')
    ap.add_argument('--hpo', help='comma-separated HP ids (default: samplesheet)')
    ap.add_argument('--onset', default='', help='patient onset: fetal/neonatal/infant/child/adolescent/adult, HP id, or age like 3m/2y')
    ap.add_argument('--tissues', default='', help='comma-separated tissue groups (default: auto from HPO): ' + ','.join(R.TISSUE_GROUPS))
    ap.add_argument('--source', default='report', choices=['report', 'af_vcf', 'clinical_sheet'],
                    help='report = union of prioritised report sheets; af_vcf = all rare variants after the AF filter (DV ∪ GATK) + report rows; clinical_sheet = exon±10bp all')
    ap.add_argument('--variants', help='custom variant table (tsv/csv/xlsx with chr,pos,ref,alt) or VCF')
    ap.add_argument('--max-variants', type=int, default=6000)
    ap.add_argument('--out-dir')
    ap.add_argument('--patient-tsv', help='time-tagged HPO table: columns hpo_id, onset (fetal/neonatal/infant/child/adolescent/adult), optional known_gene')
    ap.add_argument('--no-dev-isoform', action='store_true', help='skip the fetal cortex isoform VEP re-annotation')
    ap.add_argument('--no-alphagenome', action='store_true', help='skip the AlphaGenome Atlas query even if an API key exists')
    ap.add_argument('--render-html', metavar='BASE', help='re-render <BASE>.html from existing <BASE>.tsv/.context.json/.xlsx only')
    args = ap.parse_args()
    if args.render_html:
        print(render_html(args.render_html))
        return
    annotate(args)



# ───────────────────────── HTML summary ─────────────────────────
def _esc(x):
    import html
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return ''
    return html.escape(str(x))


def _fmt(x, nd=2):
    if x is None or x == '' or (isinstance(x, float) and math.isnan(x)):
        return 'NA'
    try:
        return f'{float(x):.{nd}f}'
    except (TypeError, ValueError):
        return _esc(x)


def _af(x):
    """Allele frequency → readable: 0 / 1.2e-5 / 0.34% / 12%."""
    if x is None or x == '' or (isinstance(x, float) and math.isnan(x)):
        return 'NA'
    try:
        v = float(x)
    except (TypeError, ValueError):
        return _esc(x)
    if v == 0:
        return '0'
    if v < 1e-4:
        return f'{v:.1e}'
    if v < 0.01:
        return f'{v * 100:.2f}%'
    return f'{v * 100:.1f}%'


def _bar(x, color):
    if x is None or x == '' or (isinstance(x, float) and math.isnan(x)):
        return '<span class="bar na"><i style="width:50%;background:#bbb"></i><b>NA</b></span>'
    v = max(0.0, min(1.0, float(x)))
    return f'<span class="bar"><i style="width:{v * 100:.0f}%;background:{color}"></i><b>{v:.2f}</b></span>'


def render_html(base, top_n=40):
    """Build <base>.html from <base>.tsv + <base>.context.json (+ dev/tx tables from xlsx if present)."""
    summ = pd.read_csv(base + '.tsv', sep='\t', low_memory=False)
    with open(base + '.context.json') as fh:
        ctx = json.load(fh)
    try:
        dev = pd.read_excel(base + '.xlsx', sheet_name='Developmental_Expression')
        txd = pd.read_excel(base + '.xlsx', sheet_name='Transcript_Detail')
    except Exception:  # noqa: BLE001
        dev, txd = pd.DataFrame(), pd.DataFrame()
    stage = ctx.get('patient_stage') or ''
    cons_counts = summ['consistency'].value_counts().to_dict() if 'consistency' in summ.columns else {}
    cons_color = {'高整合': '#2e8b57', '中整合': '#d4a017', '低整合': '#c0392b', '評価不能': '#888'}
    total = max(1, int(cons_counts.get('高整合', 0) + cons_counts.get('中整合', 0)
                       + cons_counts.get('低整合', 0) + cons_counts.get('評価不能', 0)))
    dist = ''.join(f'<div class="dist"><span class="lbl">{k}</span><i style="width:{cons_counts.get(k, 0) / total * 100:.1f}%;background:{c}"></i><b>{cons_counts.get(k, 0)}</b></div>'
                   for k, c in cons_color.items())
    hpo_rows = ''.join(f"<tr><td>{_esc(h['hpo_id'])}</td><td>{_esc(h['hpo_name'])}</td><td>{_esc(h['systems'])}</td><td>{_esc(h['tissue_groups']) or '—'}</td></tr>"
                       for h in ctx.get('hpo_detail', []))
    tissues_ja = ', '.join(f"{R.TISSUE_GROUPS[t]['ja']} ({t})" for t in ctx.get('tissues', []) if t in R.TISSUE_GROUPS)

    # top table
    rows_html = []
    for r in summ.head(top_n).to_dict('records'):
        vid = r['variant']
        dsub = dev[(dev['variant'] == vid) & (dev['disease_relevant'] == 'YES')] if len(dev) else pd.DataFrame()
        dev_tbl = ''
        if len(dsub):
            dev_tbl = ('<table class="mini"><tr><th>source</th><th>organ</th>' + ''.join(f'<th>{R.STAGE_JA[s]}</th>' for s in R.STAGES)
                       + '<th>peak</th></tr>'
                       + ''.join('<tr><td>' + _esc(d['source']) + '</td><td>' + _esc(d['organ']) + '</td>'
                                 + ''.join(f'<td class="{"hl" if s == stage else ""}">{_fmt(d.get(s), 1)}</td>' for s in R.STAGES)
                                 + f'<td>{_esc(d.get("peak_stage"))}</td></tr>' for d in dsub.to_dict('records'))
                       + '</table>')
        tsub = txd[txd['variant'] == vid] if len(txd) else pd.DataFrame()
        tx_tbl = ''
        if len(tsub):
            tx_tbl = ('<table class="mini"><tr><th>transcript</th><th>consequence</th><th>exon</th><th>MANE</th><th>APPRIS</th><th>TRIFID</th><th>NMD</th><th>GTEx tx TPM(関連組織)</th><th>isoform fraction</th></tr>'
                      + ''.join(f'<tr class="{"prim" if t.get("primary") == "YES" else ""}"><td>{_esc(t["transcript_id"])}{" ★" if t.get("primary") == "YES" else ""}</td>'
                                f'<td>{_esc(str(t["consequence"]).replace("&", " & "))}</td><td>{_esc(t.get("exon"))}</td>'
                                f'<td>{_esc(t.get("mane_select")) or _esc(t.get("mane_plus_clinical"))}</td><td>{_esc(t.get("appris"))}</td>'
                                f'<td>{_fmt(t.get("trifid_score"))}</td><td>{_esc(t.get("nmd_status"))}</td>'
                                f'<td>{_fmt(t.get("gtex_tx_tpm_relevant_tissue_mean"), 1)}</td><td>{_fmt(t.get("gtex_isoform_fraction_relevant_tissue"))}</td></tr>'
                                for t in tsub.head(15).to_dict('records'))
                      + '</table>')
        c = r.get('consistency', '')
        rows_html.append(f"""
<tr class="v" onclick="tg('d{r['dev_rank']}')">
 <td>{r['dev_rank']}</td>
 <td><b>{_esc(r['gene'])}</b><br><span class="dim">{_esc(vid)}</span></td>
 <td>{_esc(r['consequence_primary'])}<br><span class="dim">{_esc(r['hgvsp']) or _esc(r['hgvsc'])}</span></td>
 <td>{_esc(r['primary_transcript'])}<br><span class="dim">{_esc(r['primary_basis'])} · exon {_esc(r['exon'])}</span></td>
 <td>{_esc(r['nmd_status'])}<br><span class="dim">{_esc(r.get('insilico_tier'))}</span></td>
 <td>{_esc(r['report_tier'])}<br><span class="dim">{_esc(r['ClinVar'])[:40]}</span></td>
 <td>{_af(r['gnomAD_AF']).replace('NA', '未登録')}<br><span class="dim">EAS {_af(r.get('gnomAD_EAS_AF')).replace('NA', '—')} · 日本 {_af(r.get('ToMMo_AF')).replace('NA', '—')}</span></td>
 <td>{_fmt(r['gene_tpm_relevant_tissue_max'], 1)}</td>
 <td>{_fmt(r['exon_psi_gtex_relevant'])}</td>
 <td>{_fmt(r['brainspan_exon_psi_fetal'])} / {_fmt(r['brainspan_exon_psi_adult'])}</td>
 <td>{_esc(r['disease_onset_stage_earliest']) or 'NA'}<br><span class="dim">RankVar {_fmt(r.get('rankvar_rank'), 0)} · Exo {_fmt(r.get('exomiser_pheno_score'))}</span></td>
 <td class="bars">{_bar(r['V_variant'], '#5b6abf')}{_bar(r['G_gene_disease'], '#7f8c8d')}{_bar(r['T_tissue'], '#16a085')}{_bar(r.get('C_celltype'), '#c0392b')}<br>{_bar(r['D_development'], '#e67e22')}{_bar(r['I_isoform'], '#8e44ad')}{_bar(r['P_phenotype'], '#2980b9')}{_bar(r.get('M_mechanism'), '#7d6608')}</td>
 <td><b style="font-size:16px">{_fmt(r.get('SVRS'), 1)}</b><br><span class="dim">A{_fmt(r.get('SVRS_A_molecular'), 0)} B{_fmt(r.get('SVRS_B_spatiotemporal'), 0)} C{_fmt(r.get('SVRS_C_phenotype'), 0)} D{_fmt(r.get('SVRS_D_mechanism'), 0)} E{_fmt(r.get('SVRS_E_population'), 0)}</span><br><span class="dim">blind #{_fmt(r.get('svrs_blind_rank'), 0)} · 従来 #{_esc(r.get('report_rank')) or '—'} · 乗算 #{_fmt(r.get('mult_rank'), 0)}</span></td>
 <td><span class="tag" style="background:{cons_color.get(c, '#888')}">{_esc(c)}</span><br><span class="dim">{_esc(r.get('discovery_categories')) or ''}</span></td>
</tr>
<tr class="det" id="d{r['dev_rank']}"><td colspan="14">
 <p class="rat">{_esc(r['rationale'])}</p>
 <p class="dim">疾患: {_esc(r['disease'])} · MOI {_esc(r['MOI'])} · {_esc(r['zygosity'])} · gnomAD AF {_esc(r['gnomAD_AF'])} · 出典 {_esc(r['sources'])}</p>
 <p class="dim">時間窓: {_esc(r.get('bio_window'))} · 時間的一致: {_esc(r.get('temporal_concordance')) or '—'} {_esc(r.get('expression_peak'))} · 型: {_esc(r.get('discovery_categories')) or '—'}</p>
 <p class="dim">in silico [PREDICTED]: {_esc(r.get('insilico_note'))} · AlphaGenome: {_fmt(r.get('pred_AVI'))} ({_esc(r.get('pred_ag_note'))})</p>
 <p class="dim">cell type [OBSERVED]: {_esc(r.get('celltype_note')) or '—'} · 機序: {_esc(r.get('mechanism_note'))} · 位相: {_esc(r.get('phase_relation')) or '—'} · 治療接続: {_esc(r.get('treatability')) or '—'}{(' · ' + _esc(r.get('low_expression_flags'))) if r.get('low_expression_flags') else ''}</p>
 <p class="dim">胎児皮質 isoform: {_esc(r.get('fetal_consequence')) or '—'} {('(' + _esc(r.get('fetal_transcript')) + ' ' + _esc(r.get('fetal_tx_category')) + ', VZ/CP ' + _esc(r.get('fetal_tx_counts_VZ/CP')) + ')') if r.get('fetal_transcript') else ''}{' <b>MANE より重い</b>' if r.get('fetal_more_severe_than_MANE') == 'YES' else ''} · {_esc(r.get('fetal_tx_detail'))}</p>
 {dev_tbl}{tx_tbl}
</td></tr>""")

    res = ctx.get('resources', {})
    html_doc = f"""<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">
<title>Age/Tissue/Isoform-aware annotation — {_esc(ctx['sample'])}</title>
<style>
body{{font-family:'Noto Sans CJK JP','Noto Sans JP',sans-serif;margin:0;background:#f5f6fa;color:#2c3e50;font-size:14px}}
header{{background:#4a235a;color:#fff;padding:18px 28px}} header h1{{margin:0;font-size:22px}} header p{{margin:4px 0 0;color:#d7bde2}}
main{{padding:18px 28px;max-width:2000px}} .wrap{{overflow-x:auto}} table.top{{table-layout:fixed;min-width:1560px}} table.top td{{word-break:break-word}} td.bars{{width:270px}} section{{background:#fff;border:1px solid #d0d4dc;border-radius:8px;padding:14px 18px;margin-bottom:16px}}
h2{{font-size:17px;color:#6c3483;margin:0 0 10px}} .grid{{display:grid;grid-template-columns:1fr 1fr;gap:16px}}
table{{border-collapse:collapse;width:100%}} th,td{{border-bottom:1px solid #e5e8ee;padding:5px 6px;text-align:left;vertical-align:top}} th{{background:#f0e9f5;font-size:12px}}
tr.v{{cursor:pointer}} tr.v:hover td{{background:#faf5ff}} tr.det{{display:none}} tr.det td{{background:#fbfafc}}
.dim{{color:#7f8c9a;font-size:11px}} .tag{{color:#fff;padding:2px 8px;border-radius:10px;font-size:12px;white-space:nowrap}}
.bar{{display:inline-block;width:58px;height:12px;background:#eee;border-radius:3px;position:relative;margin:1px 2px;vertical-align:middle}}
.bar i{{display:block;height:100%;border-radius:3px}} .bar b{{position:absolute;left:0;top:-1px;width:100%;text-align:center;font-size:10px;color:#222;font-weight:normal}}
.bar.na i{{opacity:.4}} .legend span{{display:inline-block;margin-right:10px;font-size:12px}} .legend i{{display:inline-block;width:12px;height:12px;border-radius:2px;vertical-align:middle;margin-right:3px}}
.dist{{display:flex;align-items:center;margin:3px 0}} .dist .lbl{{width:70px;font-size:13px}} .dist i{{display:block;height:16px;border-radius:3px;min-width:2px}} .dist b{{margin-left:8px}}
table.mini{{margin:6px 0;font-size:12px;width:auto}} table.mini th{{background:#f4f1f8}} td.hl{{background:#fdf2d0;font-weight:bold}} tr.prim td{{font-weight:bold}}
.rat{{font-size:13px;background:#f4f1f8;padding:8px;border-radius:6px;white-space:pre-wrap}} pre{{background:#f4f1f8;padding:10px;border-radius:6px;font-size:12px;overflow-x:auto}}
.formula{{font-family:monospace;background:#f4f1f8;padding:6px 10px;border-radius:6px;display:inline-block}} ul{{margin:4px 0;padding-left:20px}} li{{margin:2px 0}}
</style></head><body>
<header><h1>Advanced Analysis — Spatiotemporal Phenotype-to-Variant Prioritization (SVRS)</h1>
<p>{_esc(ctx['sample'])} · 生成 {_esc(ctx['generated'])} · 変異 {ctx['n_variants']} 件 (VEP 未検出 {ctx['n_missing_in_vep']}) · 候補集合: {_esc({'report': '統合レポートの優先シートの和集合', 'af_vcf': 'AF フィルタ後の希少変異 全件 (DV ∪ GATK) + レポート行', 'clinical_sheet': 'Clinical sheet 全件 (exon±10bp)'}.get(ctx.get('variant_source', 'report'), ctx.get('variant_source', '')))} · 研究用補助指標 (臨床判定は ACMG/AMP と専門医の総合判断に従う)</p></header>
<main>
<div class="grid">
<section><h2>患者コンテキスト</h2>
<p><b>発症時期:</b> {_esc(R.STAGE_JA.get(stage, stage) if stage else '未指定 (中立 0.5)')} <span class="dim">— {_esc(ctx.get('patient_stage_how'))}</span><br>
<b>疾患関連組織:</b> {_esc(tissues_ja) or 'NA'} <span class="dim">({'HPO から自動' if ctx.get('tissues') == ctx.get('tissues_auto') else '手動指定'})</span><br>
<b>候補集合:</b> {_esc((ctx.get('candidate_set') or {}).get('description', ''))} — {ctx['n_variants']} 件{(' (AF フィルタ後 VCF ' + str((ctx.get('candidate_set') or {}).get('n_af_vcf_union')) + ' = DV ' + str((ctx.get('candidate_set') or {}).get('n_dv')) + ' ∪ GATK ' + str((ctx.get('candidate_set') or {}).get('n_gatk')) + ')') if (ctx.get('candidate_set') or {}).get('n_af_vcf_union') else ''}<br>
<span class="dim">上流の絞り込み: {_esc((ctx.get('candidate_set') or {}).get('upstream_quality_filter', ''))} → {_esc((ctx.get('candidate_set') or {}).get('upstream_af_filter', ''))} {_esc((ctx.get('candidate_set') or {}).get('note', ''))}</span><br>
<b>時間窓:</b> {_esc(ctx.get('bio_window'))} <span class="dim">({_esc(ctx.get('window_review_status', ''))})</span> · <b>データ充足 (候補 {ctx.get('coverage', {}).get('n', '')} 件中):</b> <span class="dim">組織 {ctx.get('coverage', {}).get('T_tissue', '')} · 発達期 {ctx.get('coverage', {}).get('D_development', '')} · isoform/PSI {ctx.get('coverage', {}).get('I_isoform', '')} · cell type {ctx.get('coverage', {}).get('C_celltype', '')} · 胎児 isoform 再アノテ {ctx.get('coverage', {}).get('fetal_isoform', '')} · AVI {ctx.get('coverage', {}).get('pred_AVI', '')} — 欠測は中立 (減点しない) だが相対順位には影響する</span></p>
<table><tr><th>HPO</th><th>名称</th><th>上位臓器系</th><th>組織群</th></tr>{hpo_rows}</table></section>
<section><h2>整合性の分布 (Spatiotemporal ブロック = T·D·I·C の幾何平均)</h2>{dist}
<p class="dim">高整合 ≥0.70 / 中整合 ≥0.50 / 低整合 &lt;0.50 / 利用可能成分 1 以下で評価不能。低発現は床 0.25 (除外条件にしない)</p>
<p><span class="formula">SVRS = A molecular (30, PREDICTED) + B spatiotemporal (30, OBSERVED) + C phenotype (20) + D mechanism (15) + E population/genetic (5)</span> <span class="dim">— 加算モデル (PoC 主順位)。乗算モデル Relevance = MI × ST × PM は mult_rank として併記。データ無し = 中立、低証拠 = 小さな減点 (床 15%)、高証拠 = 満点。</span></p>
<p class="legend"><span><i style="background:#5b6abf"></i>V in silico / ClinVar / AF</span><span><i style="background:#7f8c8d"></i>G gene–disease</span><span><i style="background:#16a085"></i>T tissue TPM</span><span><i style="background:#c0392b"></i>C fetal cell type</span><span><i style="background:#e67e22"></i>D developmental window</span><span><i style="background:#8e44ad"></i>I isoform / exon PSI</span><span><i style="background:#2980b9"></i>P onset + HPO + Exomiser + RankVar</span><span><i style="background:#7d6608"></i>M mechanism</span></p>
<p class="dim">V: ClinGen 較正 in silico tier (REVEL/BayesDel/CADD/AlphaMissense/SpliceAI → PP3/BP4; LoF は NMD 予測で PVS1 相当) + ClinVar / gnomAD AF ゲート / コホート再出現 / AR carrier · G: GenCC/既知 1.0, OMIM 0.9, moderate 0.7, limited 0.4, なし 0.2 · T: GTEx TPM (log) · C: 胎児皮質 cell type (% cells / 50) · D: 病態成立の窓での発現 / ピーク · I: BrainSpan exon PSI@窓 → GTEx exon PSI proxy → isoform fraction · P: onset 一致・HPO 意味的類似・Exomiser・RankVar の平均 · M: consequence × 疾患機序 (HI / DN / GOF / AR biallelic)。予測 (V, AVI) と実測 (T, D, I, C) は別ブロック。</p></section>
</div>
<section><h2>上位 {min(top_n, len(summ))} 変異 (SVRS 順) — 行をクリックで rationale・発達期プロファイル・全 isoform を展開</h2>
<div class="wrap"><table class="top"><colgroup><col style="width:32px"><col style="width:150px"><col style="width:150px"><col style="width:140px"><col style="width:90px"><col style="width:120px"><col style="width:100px"><col style="width:55px"><col style="width:55px"><col style="width:70px"><col style="width:90px"><col style="width:270px"><col style="width:150px"><col style="width:90px"></colgroup><tr><th>#</th><th>遺伝子 / 変異</th><th>consequence</th><th>primary transcript</th><th>NMD / in silico tier</th><th>Tier / ClinVar</th><th>一般集団頻度<br>gnomAD 全体 (EAS · 日本 ToMMo)<br><span class="dim">未登録 = gnomAD に無い</span></th><th>関連組織 TPM</th><th>exon PSI (GTEx)</th><th>BrainSpan PSI 胎児/成人</th><th>疾患 onset / RankVar / Exomiser</th><th>V·G·T·C / D·I·P·M</th><th>SVRS (100)</th><th>整合性</th></tr>
{''.join(rows_html)}</table></div></section>
<section><h2>アルゴリズム (この検体に適用した計算)</h2>
<div class="grid">
<div>
<h3 style="margin:6px 0;color:#6c3483">0. 候補集合 (上流パイプラインの絞り込み)</h3>
<pre>{_esc((ctx.get('candidate_set') or {}).get('description', ''))}
品質: {_esc((ctx.get('candidate_set') or {}).get('upstream_quality_filter', ''))}
頻度: {_esc((ctx.get('candidate_set') or {}).get('upstream_af_filter', ''))}
件数: 入力 {ctx['n_variants']}{(' / AF フィルタ後 VCF 和集合 ' + str((ctx.get('candidate_set') or {}).get('n_af_vcf_union'))) if (ctx.get('candidate_set') or {}).get('n_af_vcf_union') else ''}
注意: WES 捕捉領域外 (深部イントロン・プロモーター・エンハンサー) と上流で落ちた変異はここに入らない</pre>
<h3 style="margin:6px 0;color:#6c3483">1. 患者層 (variant を見ずに決める)</h3>
<pre>HPO (+項目別 onset) + 発症時期 [{_esc(ctx.get('patient_stage') or '未指定')}]
  → 病態成立の窓 W = {{{_esc(ctx.get('bio_window') or '—')}}}   ({_esc(ctx.get('window_review_status', ''))})
      構造異常 → 胎児期 / 発作・筋緊張低下 → 発症時期 / 神経発達 → 乳児〜小児
      中核時期 重み 1.0、隣接時期 0.5、明示指定は hpo_onset / window で上書き
  → 臓器 (HPO 上位臓器系 → 組織群) = {_esc(', '.join(ctx.get('tissues', [])))}
  → 胎児皮質 cell type (HPO 語 → クラスター) = {_esc(', '.join(ctx.get('celltypes', [])) or '—')}</pre>
<h3 style="margin:6px 0;color:#6c3483">2. 変異層 (全 transcript)</h3>
<pre>VEP 115: MANE Select → MANE Plus Clinical → APPRIS PRINCIPAL → canonical → 最大 IMPACT (primary transcript)
GENCODE v44 で exon 番号・CDS・NMD (最終 exon / 最終 junction 上流 ≤50 nt は NMD 回避)
発生期皮質 isoform (Patowary 2024, 213k tx) に VEP --gtf で再アノテ → MANE より重ければ ③ にフラグし V を再評価</pre>
<h3 style="margin:6px 0;color:#6c3483">3. PREDICTED — 分子影響 V</h3>
<pre>tier = ClinGen 較正 (REVEL ≥.644/.773/.932, BayesDel ≥.13/.27/.50, CADD ≥25.3/28.1,
       AlphaMissense ≥.792/.906/.990, SpliceAI ≥.2/.5; LoF+NMD = PVS1 1.0, NMD 回避 0.7)
       strong 1.0 / moderate 0.85 / supporting 0.7 / 不定 0.45 / BP4 0.2–0.1
V = tier → ClinVar P/LP ≥0.9, B/LB ≤0.1, conflicting 中立
        → gnomAD AF >5% ×0.05, >1% ×0.3, >0.1% ×0.7 → AR carrier ×0.5 → コホート再出現 ×0.1
AlphaGenome AVI (API key があれば) は同じブロックで表示、独立証拠として二重取りしない</pre>
</div>
<div>
<h3 style="margin:6px 0;color:#6c3483">4. OBSERVED — 時空間 T · D · I · C</h3>
<pre>T = log10(TPM+1)/log10(11)  [GTEx, 関連組織群の平均の最大; 代謝系遺伝子は肝でも評価]
D = max_(t∈W) w(t) · E(t)/max E   [evodevo 7 臓器 + BrainSpan 脳; E(t)≥5 RPKM → ≥0.7, <0.5 → ≤0.2]
I = 使用率 1 指標 (BrainSpan exon PSI@窓 > GTEx exon PSI proxy > transcript fraction)
    exon PSI proxy = ΣTPM(exon を含む tx) / ΣTPM(座標を跨ぐ tx)
C = 関連 cell type の発現細胞率 / 50%  [Polioudakis 2019 胎児皮質]
床 0.25 (低発現 ≠ 除外、low_expression_flags に記録)・未測定は中立で除外しない
時間的一致: 週単位 trajectory のピークが窓内 / 先行 / 遅延</pre>
<h3 style="margin:6px 0;color:#6c3483">5. 表現型・機序 G · P · M</h3>
<pre>G = 遺伝子–疾患 (GenCC/既知 1.0, OMIM 0.9, moderate 0.7, limited 0.4, なし 0.2)
P = mean(onset 一致 1−|Δstage|/5, HPO 意味的類似 (ancestor Jaccard), Exomiser pheno, RankVar 1/(1+ln r))
M = consequence × 機序 (LoF×HI 1.0, NMD 回避×DN/GOF 0.9, LoF×GOF 遺伝子 0.4, missense×GOF 1.0,
    missense×HI 0.7, AR het 0.5 → trans の第 2 変異 (WhatsHap) で 1.0)</pre>
<h3 style="margin:6px 0;color:#6c3483">6. スコア</h3>
<pre>SVRS (主順位, 100 点加算) = A 分子 30 [AVI 10 + coding 5 + splicing 5 + regulatory 5 + 保存性 5]
     + B 時空間 30 [組織 6 + cell type 6 + 発達時期 8 + 使用率 10]
     + C 表現型 20 [HPO 類似 10 + onset 5 + 特異性 5]
     + D 機序 15 [遺伝形式 5 + 分子機序 5 + validity 5] + E 集団 5 [AF, 位相, 分離]
     小項目: データ無し = 40% (中立), 低証拠 = 床 15%, 高証拠 = 満点 (非対称)
     ゲート: 機序 conflict / コホート再出現 → B は中立のみ (候補は保持)、同点は最下位順位
乗算 (参考) = V × gmean(T,D,I,C) × gmean(G,P,M)
blind = ClinVar・Tier・Exomiser・RankVar を伏せた SVRS (検証用)
ablation: baseline → +AVI → +組織 → +時期 → +isoform → +cell type → +onset (= full)</pre>
</div></div>
<p class="dim">SVRS は候補の再順位付けのための研究用 heuristic (学習なし) で、病原性確率でも診断率の主張でもない。ACMG/AMP 分類は下流で別に行う。予測 (V, AVI) と実測 (T, D, I, C) は別ブロックで自己補強しない。</p>
</section>
<section><h2>解析フローと限界</h2>
<pre>Variant → MANE Select / MANE Plus Clinical → 全 isoform (APPRIS / TRIFID / canonical, consequence・exon・NMD)
        → 疾患関連組織 (HPO → 臓器系 → 組織群) → GTEx v8 遺伝子 TPM / transcript TPM / isoform fraction / exon PSI proxy
        → 発達期発現 (evodevo 7 臓器 4wpc→senior, BrainSpan 脳 8pcw→40y 遺伝子+exon) → fetal / neonatal / infant / child / adolescent / adult
        → 疾患 onset (HPO) と患者発症時期の整合 → relevance score</pre>
<ul>
<li>exon PSI は transcript 定量からの proxy (GTEx: 変異 exon を含む transcript の ΣTPM / 遺伝子 ΣTPM; BrainSpan: exon RPKM / gene RPKM)。junction read PSI ではない。第 1 exon は 5'UTR の影響で低く出やすい。</li>
<li>GTEx は成人 (20–70 歳) のみ。BrainSpan は新生児期 (0–1 か月) サンプルが無く最近傍時期で代用 (rationale に明記)。evodevo は 7 臓器 (Kidney は小児まで, Ovary は胎児のみ)。発症時期未指定なら小児期 (胎児〜小児) の最大で D/I を評価。</li>
<li>コホート内で 20% 以上 (3 検体以上) に再出現する変異は V×0.1 (整列アーティファクト / gnomAD に無い常在 indel の疑い; cohort_recurrent 列)。</li>
<li>骨格・眼・耳・craniofacial は bulk RNA が無く線維芽細胞で代替または評価不能。VEP 115 の新規 transcript は GTEx (GENCODE v26) の値が無い。</li>
</ul>
<p class="dim">リソース: {' · '.join(f'{_esc(k)}: {_esc(v)}' for k, v in res.items() if k not in ('files',))}</p>
<p class="dim">ファイル: {_esc(os.path.basename(base))}.xlsx (README_説明 / Variant_Summary / Transcript_Detail / Tissue_Expression / Developmental_Expression / Onset_Consistency / Patient_Context) · .tsv · .transcripts.tsv · .context.json · .md</p>
</section>
</main>
<script>function tg(id){{var e=document.getElementById(id);e.style.display=(e.style.display==='table-row')?'none':'table-row';}}</script>
</body></html>"""
    with open(base + '.html', 'w', encoding='utf-8') as fh:
        fh.write(html_doc)
    return base + '.html'


if __name__ == '__main__':
    main()
