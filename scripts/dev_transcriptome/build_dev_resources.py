#!/usr/bin/env python3
"""Build the developmental-transcriptome resource bundle.

Downloads (if missing) and converts the public resources needed by
`dev_aware_annotate.py` into compact TSVs under RES_DIR:

  MANE v1.5 summary                → mane.tsv.gz
  APPRIS (+TRIFID score)           → appris.tsv.gz
  GENCODE v44 / v26 GTF            → gencode_v{44,26}_{exons,transcripts}.tsv.gz
  GTEx v8 gene median TPM          → gtex_v8_gene_median_tpm.tsv.gz
  GTEx v8 transcript TPM (RSEM)    → gtex_v8_transcript_median_tpm.tsv.gz  (median per SMTSD, streamed)
  BrainSpan RNA-seq genes (RPKM)   → brainspan_gene_stage_rpkm.tsv.gz      (median per stage×region group)
  BrainSpan RNA-seq exons (RPKM)   → brainspan_exon_stage_rpkm.tsv.gz      (hg19→hg38 lifted, per stage)
  evodevo (Cardoso-Moreira 2019)   → evodevo_gene_organ_stage_rpkm.tsv.gz  (7 organs × stage groups)
  HPO phenotype.hpoa + genes_to_phenotype → hpo_gene_onset.tsv.gz (gene → earliest disease onset)

Every step is idempotent (skips if output exists) unless --force. Use
--only STEP[,STEP] to build a subset. Steps that lack their raw file are
skipped with a message so partial bundles remain usable.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import os
import re
import subprocess
import sys
import time
import zipfile
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import resources as R  # noqa: E402

URLS = {
    'MANE.GRCh38.v1.5.summary.txt.gz':
        'https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz',
    'appris_data.appris.txt':
        'https://apprisws.bioinfo.cnio.es/pub/current_release/datafiles/homo_sapiens/GRCh38/appris_data.appris.txt',
    'gencode.v26.annotation.gtf.gz':
        'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz',
    'gencode.v44.annotation.gtf.gz':
        'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz',
    'GTEx_v8_gene_median_tpm.gct.gz':
        'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz',
    'GTEx_v8_SampleAttributesDS.txt':
        'https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt',
    'GTEx_v8_transcript_tpm.gct.gz':
        'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RSEMv1.3.0_transcript_tpm.gct.gz',
    'brainspan_genes_matrix_csv.zip': 'https://www.brainspan.org/api/v2/well_known_file_download/267666525',
    'brainspan_exons_matrix_csv.zip': 'https://www.brainspan.org/api/v2/well_known_file_download/267666524',
    'evodevo_Human.RPKM.txt': 'https://www.ebi.ac.uk/biostudies/files/E-MTAB-6814/Human.RPKM.txt',
    'phenotype.hpoa': 'https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/phenotype.hpoa',
    'genes_to_phenotype.txt': 'https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/genes_to_phenotype.txt',
    'hp.obo': 'https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/hp.obo',
}
LOCAL_FALLBACK = {   # already present elsewhere on this host
    'gencode.v44.annotation.gtf.gz': '/data/extradrive3/reference/gencode/gencode.v44.annotation.gtf.gz',
    'phenotype.hpoa': '/data/extradrive3/reference/hpo/phenotype.hpoa',
    'genes_to_phenotype.txt': '/data/extradrive3/reference/hpo/genes_to_phenotype.txt',
    'hp.obo': '/data/extradrive3/reference/hpo/hp.obo',
}


def log(msg):
    print(time.strftime('[%H:%M:%S] ') + msg, flush=True)


def raw(name, download=True):
    """Return path to a raw file, downloading it if allowed and missing."""
    p = os.path.join(R.RAW_DIR, name)
    if os.path.exists(p) and os.path.getsize(p) > 0:
        return p
    fb = LOCAL_FALLBACK.get(name)
    if fb and os.path.exists(fb):
        return fb
    if not download:
        return None
    url = URLS.get(name)
    if not url:
        return None
    os.makedirs(R.RAW_DIR, exist_ok=True)
    log(f'download {name} ← {url}')
    rc = subprocess.call(['curl', '-sSL', '--retry', '3', '-o', p + '.part', url])
    if rc != 0 or not os.path.exists(p + '.part'):
        log(f'  download failed ({rc})')
        return None
    os.replace(p + '.part', p)
    return p


def write_tsv(df, key):
    out = R.path(key)
    tmp = out + '.tmp'
    df.to_csv(tmp, sep='\t', index=False, compression='gzip')
    os.replace(tmp, out)
    log(f'  wrote {os.path.basename(out)} ({len(df):,} rows)')


def done(key, force):
    return (not force) and os.path.exists(R.path(key))


# ───────────────────────────── MANE ─────────────────────────────
def build_mane(force=False):
    if done('mane', force):
        return
    p = raw('MANE.GRCh38.v1.5.summary.txt.gz')
    if not p:
        return log('MANE raw missing — skip')
    df = pd.read_csv(p, sep='\t')
    df.columns = [c.lstrip('#') for c in df.columns]
    out = pd.DataFrame({
        'symbol': df['symbol'], 'hgnc_id': df['HGNC_ID'],
        'ensembl_gene': df['Ensembl_Gene'].map(R.strip_version),
        'transcript_id': df['Ensembl_nuc'].map(R.strip_version),
        'ensembl_nuc': df['Ensembl_nuc'], 'ensembl_prot': df['Ensembl_prot'],
        'refseq_nuc': df['RefSeq_nuc'], 'refseq_prot': df['RefSeq_prot'],
        'mane_status': df['MANE_status'], 'chr': df['GRCh38_chr'],
        'start': df['chr_start'], 'end': df['chr_end'], 'strand': df['chr_strand'],
    })
    write_tsv(out, 'mane')


# ───────────────────────────── APPRIS ───────────────────────────
def build_appris(force=False):
    if done('appris', force):
        return
    p = raw('appris_data.appris.txt')
    if not p:
        return log('APPRIS raw missing — skip')
    df = pd.read_csv(p, sep='\t', low_memory=False)
    col = {c.lower(): c for c in df.columns}
    out = pd.DataFrame({
        'ensembl_gene': df[col['ensembl gene id']],
        'symbol': df[col['gene name (hgnc)']],
        'transcript_id': df[col['transcript id']].map(R.strip_version),
        'transcript_type': df[col['transcript type']],
        'ccds': df[col['ccds id']],
        'tsl': df[col['transcript support level']],
        'protein_length': df[col['protein length']],
        'trifid_score': pd.to_numeric(df[col['trifid score']], errors='coerce'),
        'appris_score': pd.to_numeric(df[col['appris score']], errors='coerce'),
        'appris': df[col['appris annotation']],
        'mane': df[col['mane']] if 'mane' in col else '',
    })
    write_tsv(out, 'appris')


# ───────────────────────────── GENCODE ──────────────────────────
_ATTR_RE = re.compile(r'(\S+) "([^"]*)"')


def build_gencode(version, force=False):
    ek, tk = f'gencode_v{version}_exons', f'gencode_v{version}_tx'
    if done(ek, force) and done(tk, force):
        return
    p = raw(f'gencode.v{version}.annotation.gtf.gz')
    if not p:
        return log(f'GENCODE v{version} raw missing — skip')
    log(f'parse GENCODE v{version} GTF')
    exons = []
    tx = {}
    with gzip.open(p, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            feat = f[2]
            if feat not in ('exon', 'transcript', 'CDS', 'start_codon', 'stop_codon'):
                continue
            attrs = f[8]
            a = {}
            tags = []
            for m in _ATTR_RE.finditer(attrs):
                k, v = m.group(1), m.group(2)
                if k == 'tag':
                    tags.append(v)
                elif k not in a:
                    a[k] = v
            m = re.search(r'exon_number (\d+)', attrs)
            exon_number = int(m.group(1)) if m else None
            tid = a.get('transcript_id', '').split('.')[0]
            chrom, start, end, strand = f[0], int(f[3]), int(f[4]), f[6]
            if feat == 'transcript':
                tx[tid] = {
                    'transcript_id': tid, 'transcript_version': a.get('transcript_id', ''),
                    'gene_id': a.get('gene_id', '').split('.')[0], 'gene_name': a.get('gene_name', ''),
                    'gene_type': a.get('gene_type', ''), 'transcript_type': a.get('transcript_type', ''),
                    'transcript_name': a.get('transcript_name', ''),
                    'chr': chrom, 'start': start, 'end': end, 'strand': strand,
                    'tsl': a.get('transcript_support_level', ''), 'level': a.get('level', ''),
                    'tags': ','.join(tags), 'n_exons': 0, 'cds_start': None, 'cds_end': None,
                }
            elif feat == 'exon':
                exons.append((chrom, start, end, strand, a.get('gene_id', '').split('.')[0],
                              a.get('gene_name', ''), tid, a.get('transcript_type', ''), exon_number))
                if tid in tx:
                    tx[tid]['n_exons'] += 1
            elif feat == 'CDS':
                t = tx.get(tid)
                if t is not None:
                    t['cds_start'] = start if t['cds_start'] is None else min(t['cds_start'], start)
                    t['cds_end'] = end if t['cds_end'] is None else max(t['cds_end'], end)
    ex = pd.DataFrame(exons, columns=['chr', 'start', 'end', 'strand', 'gene_id', 'gene_name',
                                      'transcript_id', 'transcript_type', 'exon_number'])
    write_tsv(ex, ek)
    write_tsv(pd.DataFrame(list(tx.values())), tk)


# ───────────────────────────── GTEx gene ────────────────────────
def build_gtex_gene(force=False):
    if done('gtex_gene', force):
        return
    p = raw('GTEx_v8_gene_median_tpm.gct.gz')
    if not p:
        return log('GTEx gene median raw missing — skip')
    df = pd.read_csv(p, sep='\t', skiprows=2)
    df = df.rename(columns={'Name': 'gene_id_version', 'Description': 'symbol'})
    df.insert(0, 'gene_id', df['gene_id_version'].map(R.strip_version))
    write_tsv(df, 'gtex_gene')


# ───────────────────────────── GTEx transcript (streamed median) ─
def build_gtex_tx(force=False, chunk_rows=1500):
    if done('gtex_tx', force):
        return
    p = raw('GTEx_v8_transcript_tpm.gct.gz')
    attr = raw('GTEx_v8_SampleAttributesDS.txt')
    if not p or not attr:
        return log('GTEx transcript TPM raw missing — skip (3.6 GB download)')
    sa = pd.read_csv(attr, sep='\t', usecols=['SAMPID', 'SMTSD'])
    samp2tis = dict(zip(sa['SAMPID'], sa['SMTSD']))
    log('stream GTEx transcript TPM (this takes ~10-20 min)')
    with gzip.open(p, 'rt') as fh:
        fh.readline(); fh.readline()
        header = fh.readline().rstrip('\n').split('\t')
        samples = header[2:]
        tissues = sorted(set(samp2tis.get(s, '') for s in samples) - {''})
        tis_idx = {t: np.array([i for i, s in enumerate(samples) if samp2tis.get(s) == t]) for t in tissues}
        out_rows = []
        n = 0
        t0 = time.time()
        dtypes = {0: str, 1: str}
        dtypes.update({i: np.float32 for i in range(2, len(header))})
        for chunk in pd.read_csv(fh, sep='\t', header=None, chunksize=chunk_rows, dtype=dtypes,
                                 engine='c', na_filter=False):
            ids = chunk.iloc[:, 0].map(R.strip_version).values
            gids = chunk.iloc[:, 1].map(R.strip_version).values
            mat = chunk.iloc[:, 2:].to_numpy(dtype=np.float32)
            med = np.column_stack([np.median(mat[:, idx], axis=1) for t, idx in tis_idx.items()])
            block = pd.DataFrame(med, columns=tissues)
            block.insert(0, 'gene_id', gids)
            block.insert(0, 'transcript_id', ids)
            out_rows.append(block)
            n += len(chunk)
            if n % (chunk_rows * 10) == 0:
                log(f'  {n:,} transcripts, {time.time() - t0:.0f}s')
    df = pd.concat(out_rows, ignore_index=True)
    df[tissues] = df[tissues].round(3)
    write_tsv(df, 'gtex_tx')


# ───────────────────────────── BrainSpan ────────────────────────
def _bs_stage(age):
    """BrainSpan age string → (stage bucket, fine period)."""
    m = re.match(r'(\d+)\s*(pcw|mos|yrs)', age)
    if not m:
        return None, None
    n, unit = int(m.group(1)), m.group(2)
    if unit == 'pcw':
        if n < 13:
            return 'fetal', 'early_fetal(<13pcw)'
        if n < 25:
            return 'fetal', 'mid_fetal(13-24pcw)'
        return 'fetal', 'late_fetal(25-38pcw)'
    if unit == 'mos':
        return ('neonatal', 'neonatal(0-1mo)') if n <= 1 else ('infant', 'infant(1-12mo)')
    if n <= 12:
        return 'child', 'childhood(1-12y)'
    if n <= 19:
        return 'adolescent', 'adolescent(13-19y)'
    return 'adult', 'adult(>=20y)'


_BS_REGION = {
    'cortex': {'DFC', 'VFC', 'OFC', 'MFC', 'M1C', 'S1C', 'IPC', 'A1C', 'STC', 'ITC', 'V1C',
               'M1C-S1C', 'Ocx', 'PCx', 'TCx', 'FC'},
    'subcortex': {'AMY', 'HIP', 'STR', 'MD', 'CGE', 'LGE', 'MGE', 'DTH', 'URL', 'STR'},
    'cerebellum': {'CBC', 'CB'},
}


def _bs_region(acr):
    for g, s in _BS_REGION.items():
        if acr in s:
            return g
    return 'other'


def build_brainspan_gene(force=False):
    if done('brainspan_gene', force):
        return
    p = raw('brainspan_genes_matrix_csv.zip')
    if not p:
        return log('BrainSpan genes raw missing — skip')
    z = zipfile.ZipFile(p)
    cols = pd.read_csv(z.open('columns_metadata.csv'))
    rows = pd.read_csv(z.open('rows_metadata.csv'))
    mat = pd.read_csv(z.open('expression_matrix.csv'), header=None).iloc[:, 1:].to_numpy(dtype=np.float32)
    groups = defaultdict(list)
    for i, r in cols.iterrows():
        st, fine = _bs_stage(str(r['age']))
        if not st:
            continue
        reg = _bs_region(r['structure_acronym'])
        groups[f'{st}|ALL'].append(i)
        groups[f'{st}|{reg}'].append(i)
        groups[f'{fine}|ALL'].append(i)
    out = pd.DataFrame({'gene_symbol': rows['gene_symbol'], 'ensembl_gene': rows['ensembl_gene_id']})
    for k, idx in groups.items():
        out[k] = np.median(mat[:, idx], axis=1).round(3)
    write_tsv(out, 'brainspan_gene')


def build_brainspan_exon(force=False, chunk_rows=20000):
    if done('brainspan_exon', force):
        return
    p = raw('brainspan_exons_matrix_csv.zip', download=False)
    if not p:
        return log('BrainSpan exons raw missing — skip (423 MB; download manually or via --download-all)')
    from pyliftover import LiftOver
    lo = LiftOver('hg19', 'hg38')
    z = zipfile.ZipFile(p)
    cols = pd.read_csv(z.open('columns_metadata.csv'))
    rows = pd.read_csv(z.open('rows_metadata.csv'))
    log(f'BrainSpan exon rows: {len(rows):,}; columns: {list(rows.columns)}')
    groups = defaultdict(list)
    for i, r in cols.iterrows():
        st, fine = _bs_stage(str(r['age']))
        if not st:
            continue
        groups[f'{st}|ALL'].append(i)
        groups[f'{st}|{_bs_region(r["structure_acronym"])}'].append(i)
    keys = list(groups)
    # liftover exon coordinates (hg19 → hg38)
    st_col = next(c for c in rows.columns if c.lower() in ('start', 'exon_start'))
    en_col = next(c for c in rows.columns if c.lower() in ('end', 'exon_end'))
    chr_col = next((c for c in rows.columns if c.lower() in ('chromosome', 'chr')), None)
    if chr_col is None:
        # BrainSpan exon rows carry no chromosome → take it from the gene (GENCODE v44; chr names are stable hg19↔hg38)
        tx = pd.read_csv(R.path('gencode_v44_tx'), sep='\t', usecols=['gene_id', 'chr']).drop_duplicates('gene_id')
        g2c = dict(zip(tx['gene_id'], tx['chr']))
        rows['chromosome'] = rows['ensembl_gene_id'].map(g2c).fillna('')
        chr_col = 'chromosome'
    chr38, s38, e38 = [], [], []
    for c, s, e in zip(rows[chr_col], rows[st_col], rows[en_col]):
        c = str(c)
        if not c or c == 'nan':
            chr38.append(''); s38.append(-1); e38.append(-1)
            continue
        c = c if c.startswith('chr') else 'chr' + c
        a = lo.convert_coordinate(c, int(s) - 1)
        b = lo.convert_coordinate(c, int(e) - 1)
        if a and b and a[0][0] == b[0][0] and abs((b[0][1] - a[0][1]) - (int(e) - int(s))) <= 5:
            chr38.append(a[0][0]); s38.append(a[0][1] + 1); e38.append(b[0][1] + 1)
        else:
            chr38.append(''); s38.append(-1); e38.append(-1)
    meta = pd.DataFrame({'chr': chr38, 'start': s38, 'end': e38,
                         'gene_symbol': rows['gene_symbol'], 'ensembl_gene': rows['ensembl_gene_id'],
                         'chr_hg19': rows[chr_col], 'start_hg19': rows[st_col], 'end_hg19': rows[en_col]})
    blocks = []
    n = 0
    for chunk in pd.read_csv(z.open('expression_matrix.csv'), header=None, chunksize=chunk_rows):
        mat = chunk.iloc[:, 1:].to_numpy(dtype=np.float32)
        blk = pd.DataFrame({k: np.median(mat[:, groups[k]], axis=1).round(3) for k in keys})
        blocks.append(blk)
        n += len(chunk)
        log(f'  {n:,} exons')
    expr = pd.concat(blocks, ignore_index=True)
    out = pd.concat([meta, expr], axis=1)
    out = out[out['chr'] != '']
    write_tsv(out, 'brainspan_exon')


# ───────────────────────────── evodevo ──────────────────────────
def _evo_stage(label):
    """Cardoso-Moreira 2019 human stage label → stage bucket."""
    m = re.match(r'(\d+)wpc', label)
    if m:
        return 'fetal'
    l = label.lower()
    if l in ('newborn',):
        return 'neonatal'
    if l in ('infant',):
        return 'infant'
    if l in ('toddler', 'school', 'child'):
        return 'child'
    if 'teen' in l or l in ('adolescent',):
        return 'adolescent'
    return 'adult'   # youngAdult, youngMidAge, olderMidAge, senior


def build_evodevo(force=False):
    if done('evodevo_gene', force):
        return
    p = raw('evodevo_Human.RPKM.txt')
    if not p:
        return log('evodevo raw missing — skip')
    df = pd.read_csv(p, sep=' ', quotechar='"')
    if df.columns[0] not in ('Names', 'gene', 'Gene'):
        df = pd.read_csv(p, sep=r'\s+', quotechar='"', index_col=0)
    else:
        df = df.set_index(df.columns[0])
    groups = defaultdict(list)
    fine = defaultdict(list)
    for i, c in enumerate(df.columns):
        parts = c.split('.')
        if len(parts) < 3:
            continue
        organ, stage = parts[0], parts[1]
        groups[f'{organ}|{_evo_stage(stage)}'].append(i)
        fine[f'{organ}|{stage}'].append(i)
    mat = df.to_numpy(dtype=np.float32)
    out = pd.DataFrame({'gene_id': [R.strip_version(x) for x in df.index]})
    for k, idx in groups.items():
        out[k] = np.median(mat[:, idx], axis=1).round(3)
    for k, idx in fine.items():
        out['fine:' + k] = np.median(mat[:, idx], axis=1).round(3)
    write_tsv(out, 'evodevo_gene')


# ───────────────────────────── HPO onset ────────────────────────
def build_hpo_onset(force=False):
    if done('hpo_gene_onset', force):
        return
    hpoa = raw('phenotype.hpoa')
    g2p = raw('genes_to_phenotype.txt')
    if not hpoa or not g2p:
        return log('HPO raw missing — skip')
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from ontology.onset_axis import ONSET_TERMS
    onset_ids = set(ONSET_TERMS) | set(R.ONSET_HP_TO_STAGE)
    dis_onset = defaultdict(set)
    dis_name = {}
    with open(hpoa, encoding='utf-8') as fh:
        hdr = None
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if hdr is None:
                hdr = f
                continue
            rec = dict(zip(hdr, f))
            d = rec['database_id']
            dis_name[d] = rec['disease_name']
            if rec.get('onset') in onset_ids:
                dis_onset[d].add(rec['onset'])
            if rec.get('aspect') == 'C' and rec.get('hpo_id') in onset_ids:
                dis_onset[d].add(rec['hpo_id'])
    gp = pd.read_csv(g2p, sep='\t', dtype=str)
    gcol = 'gene_symbol' if 'gene_symbol' in gp.columns else gp.columns[1]
    dcol = 'disease_id' if 'disease_id' in gp.columns else gp.columns[-1]
    gene_dis = gp[[gcol, dcol]].drop_duplicates()
    rows = []
    for g, d in gene_dis.itertuples(index=False):
        ons = dis_onset.get(d, set())
        stages = sorted({R.ONSET_HP_TO_STAGE[o] for o in ons if o in R.ONSET_HP_TO_STAGE},
                        key=lambda s: R.STAGE_ORD[s])
        rows.append({'gene_symbol': g, 'disease_id': d, 'disease_name': dis_name.get(d, ''),
                     'onset_hp_ids': ';'.join(sorted(ons)),
                     'onset_stages': ';'.join(stages),
                     'earliest_stage': stages[0] if stages else ''})
    write_tsv(pd.DataFrame(rows), 'hpo_gene_onset')


# ───────────────────────────── fetal cortex cell types (Polioudakis 2019) ─
CELLTYPE_RAW = os.path.join(R.RAW_DIR, 'fetal_celltype', 'TableS4-clusterExpressedTidy.tsv')
CELLTYPE_URL = 'https://raw.githubusercontent.com/gandallab/Dev_Brain_IsoSeq/main/ref/polioudakis_neuron2020/TableS4-clusterExpressedTidy.tsv'
CLUSTER_KEY = {
    'vRG': 'vRG', 'oRG': 'oRG', 'Cycling progenitor S phase (PgS)': 'PgS', 'Cycling progenitor G2/M phase (PgG2M)': 'PgG2M',
    'IP': 'IP', 'Migrating excitatory (ExN)': 'ExN', 'Maturing excitatory (ExM)': 'ExM',
    'Maturing excitatory upper enriched (ExM-U)': 'ExM-U', 'Excitatory deep layer 1 (ExDp1)': 'ExDp1',
    'Excitatory deep layer 2 (ExDp2)': 'ExDp2', 'Interneuron MGE (InMGE)': 'InMGE', 'Interneuron CGE (InCGE)': 'InCGE',
    'Oligodendrocyte precursor (OPC)': 'OPC', 'Endothelial (End)': 'End', 'Pericyte (Per)': 'Per', 'Microglia (Mic)': 'Mic',
}


def build_celltype(force=False):
    if done('fetal_celltype', force):
        return
    if not os.path.exists(CELLTYPE_RAW):
        os.makedirs(os.path.dirname(CELLTYPE_RAW), exist_ok=True)
        subprocess.call(['curl', '-sSL', '-o', CELLTYPE_RAW, CELLTYPE_URL])
    if not os.path.exists(CELLTYPE_RAW):
        return log('fetal cell-type raw missing — skip')
    df = pd.read_csv(CELLTYPE_RAW, sep='\t')
    df['cluster'] = df['Cluster'].map(CLUSTER_KEY).fillna(df['Cluster'])
    wide = df.pivot_table(index=['gene_id', 'gene_name'], columns='cluster', values='Percent_of_Cells', aggfunc='max').reset_index()
    wide.columns.name = None
    write_tsv(wide, 'fetal_celltype')


def write_versions():
    v = {
        'built': time.strftime('%Y-%m-%d %H:%M'),
        'MANE': 'v1.5 (GRCh38)', 'APPRIS': 'current_release (GRCh38) incl. TRIFID score',
        'GENCODE': 'v44 (structure/NMD), v26 (GTEx v8 quantification model)',
        'GTEx': 'v8 (RNASeQC gene median TPM; RSEM transcript TPM → median per SMTSD)',
        'BrainSpan': 'RNA-Seq Gencode v10 genes/exons RPKM (2013-10-04), hg19→hg38 pyliftover',
        'evodevo': 'Cardoso-Moreira et al. 2019 Nature, E-MTAB-6814 Human.RPKM (7 organs)',
        'HPO': 'phenotype.hpoa + genes_to_phenotype (local copy)',
        'fetal_celltype': 'Polioudakis et al. 2019 Neuron (fetal cortex GW17-18 scRNA-seq, 16 clusters; % cells expressing, ≥10% only)',
        'dev_isoforms': 'Patowary et al. 2024 Science (developing neocortex Iso-Seq, SQANTI3 GTF+CDS, hg19→hg38 pyliftover)',
        'files': {k: os.path.exists(R.path(k)) for k in R.FILES if k != 'versions'},
    }
    with open(R.path('versions'), 'w') as fh:
        json.dump(v, fh, indent=2, ensure_ascii=False)
    log('wrote versions.json')


STEPS = {
    'mane': build_mane, 'appris': build_appris,
    'gencode44': lambda force=False: build_gencode(44, force),
    'gencode26': lambda force=False: build_gencode(26, force),
    'gtex_gene': build_gtex_gene, 'gtex_tx': build_gtex_tx,
    'brainspan_gene': build_brainspan_gene, 'brainspan_exon': build_brainspan_exon,
    'evodevo': build_evodevo, 'hpo_onset': build_hpo_onset, 'celltype': build_celltype,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--only', help='comma-separated subset of: ' + ','.join(STEPS))
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--res-dir', default=R.RES_DIR)
    a = ap.parse_args()
    R.RES_DIR = a.res_dir
    R.RAW_DIR = os.path.join(a.res_dir, 'raw')
    os.makedirs(R.RAW_DIR, exist_ok=True)
    steps = a.only.split(',') if a.only else list(STEPS)
    for s in steps:
        log(f'== {s}')
        try:
            STEPS[s](force=a.force)
        except Exception as e:  # noqa: BLE001
            log(f'  FAILED {s}: {e!r}')
    write_versions()


if __name__ == '__main__':
    main()
