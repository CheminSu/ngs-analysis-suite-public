#!/usr/bin/env python3
"""Build the developing-neocortex isoform annotation (Patowary et al. 2024 Science) for VEP.

Source (gandallab/Dev_Brain_IsoSeq, GitHub):
  data/sqanti/cp_vz_0.75_min_7_recovery_talon_corrected.gtf.cds.gtf.gz   (hg19; exon + CDS per TALON isoform)
  data/sqanti/cp_vz_0.75_min_7_recovery_talon_classification.txt.gz      (SQANTI3: structural category, coding, gene)
  data/cp_vz_0.75_min_7_recovery_talon_abundance_filtered.tsv.gz          (TALON counts, 3 donors × VZ/CP × 4 reps)

Output (RES_DIR/dev_isoforms/):
  dev_cortex_isoforms.hg38.gtf.gz (+ .tbi)  — liftover hg19→hg38 (pyliftover), VEP --gtf compatible
  dev_isoform_meta.tsv.gz                    — per transcript: gene, category, coding, novelty, VZ/CP mean counts

Coordinates are lifted per feature; a feature is dropped if either end fails or
the lifted length differs by >5 bp from the original (junction integrity).
"""
from __future__ import annotations

import gzip
import os
import subprocess
import sys
import time
from collections import defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import resources as R  # noqa: E402

RAW = os.path.join(R.RAW_DIR, 'dev_brain_isoseq')
OUT = os.path.join(R.RES_DIR, 'dev_isoforms')
GTF_IN = os.path.join(RAW, 'cp_vz_0.75_min_7_recovery_talon_corrected.gtf.cds.gtf.gz')
CLS_IN = os.path.join(RAW, 'cp_vz_0.75_min_7_recovery_talon_classification.txt.gz')
ABU_IN = os.path.join(RAW, 'cp_vz_0.75_min_7_recovery_talon_abundance_filtered.tsv.gz')
GTF_OUT = os.path.join(OUT, 'dev_cortex_isoforms.hg38.gtf')
META_OUT = os.path.join(OUT, 'dev_isoform_meta.tsv.gz')


def log(m):
    print(time.strftime('[%H:%M:%S] ') + m, flush=True)


def main():
    os.makedirs(OUT, exist_ok=True)
    from pyliftover import LiftOver
    lo = LiftOver('hg19', 'hg38')
    log('classification')
    cls = pd.read_csv(CLS_IN, sep='\t', low_memory=False,
                      usecols=['isoform', 'structural_category', 'subcategory', 'associated_gene',
                               'associated_transcript', 'coding', 'ORF_length', 'CDS_length'])
    cls = cls.set_index('isoform')
    log('abundance')
    ab = pd.read_csv(ABU_IN, sep='\t', low_memory=False)
    vz = [c for c in ab.columns if c.endswith('_VZ')]
    cp = [c for c in ab.columns if c.endswith('_CP')]
    ab['vz_mean'] = ab[vz].mean(axis=1).round(2)
    ab['cp_mean'] = ab[cp].mean(axis=1).round(2)
    abd = ab.set_index('transcript_ID') if ab['transcript_ID'].dtype != object else ab.set_index('annot_transcript_id')
    # TALON transcript ids in GTF are TALONT000xxxxxx ↔ abundance transcript_ID (integer) / annot_transcript_id (ENST or TALONT)
    ab_by_name = {}
    for r in ab.itertuples(index=False):
        tid = str(r.annot_transcript_id)
        ab_by_name[tid] = (r.annot_gene_name, r.gene_novelty, r.transcript_novelty, r.vz_mean, r.cp_mean, r.n_exons)
        ab_by_name[f'TALONT{int(r.transcript_ID):09d}'] = ab_by_name[tid]
    log('liftover GTF')
    feats = defaultdict(list)     # tid → list of (feat, chr, start, end, strand)
    tx_gene = {}
    n_in = n_drop = 0
    with gzip.open(GTF_IN, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            feat = f[2]
            if feat not in ('exon', 'CDS'):
                continue
            n_in += 1
            chrom, s, e, strand = f[0], int(f[3]), int(f[4]), f[6]
            a = lo.convert_coordinate(chrom, s - 1)
            b = lo.convert_coordinate(chrom, e - 1)
            # pyliftover returns (chrom, pos, chain_strand, score); chain strand is not the feature strand
            if not a or not b or a[0][0] != b[0][0] or a[0][0] != chrom or abs((b[0][1] - a[0][1]) - (e - s)) > 5 \
                    or a[0][2] != '+' or b[0][1] < a[0][1]:
                n_drop += 1
                continue
            tid = f[8].split('transcript_id "')[1].split('"')[0]
            gid = f[8].split('gene_id "')[1].split('"')[0]
            tx_gene[tid] = gid
            feats[tid].append((feat, chrom, a[0][1] + 1, b[0][1] + 1, strand))
    log(f'features in={n_in:,} dropped={n_drop:,} transcripts={len(feats):,}')
    rows = []
    meta = []
    for tid, fl in feats.items():
        c = cls.loc[tid] if tid in cls.index else None
        gname = (ab_by_name.get(tid) or ('', '', '', 0, 0, 0))[0] or (c['associated_gene'] if c is not None else tx_gene[tid])
        coding = (c is not None and str(c['coding']) == 'coding')
        biotype = 'protein_coding' if coding and any(x[0] == 'CDS' for x in fl) else 'lncRNA'
        exons = [x for x in fl if x[0] == 'exon']
        if not exons:
            continue
        chrom, strand = exons[0][1], exons[0][4]
        ts, te = min(x[2] for x in exons), max(x[3] for x in exons)
        gid = tx_gene[tid].split('.')[0]
        attr = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gname}"; transcript_biotype "{biotype}"; gene_biotype "{biotype}";'
        rows.append((chrom, ts, te, 'transcript', strand, attr, '.'))
        # CDS phase along the transcript (5'→3')
        cds = sorted([x for x in fl if x[0] == 'CDS'], key=lambda x: x[2], reverse=(strand == '-'))
        phase = {}
        cum = 0
        for x in cds:
            phase[(x[2], x[3])] = (3 - cum % 3) % 3
            cum += x[3] - x[2] + 1
        for x in fl:
            rows.append((x[1], x[2], x[3], x[0], x[4], attr, str(phase.get((x[2], x[3]), 0)) if x[0] == 'CDS' else '.'))
        abm = ab_by_name.get(tid)
        meta.append({'transcript_id': tid, 'gene_id': gid, 'gene_name': gname, 'chr': chrom, 'start': ts, 'end': te,
                     'strand': strand, 'biotype': biotype, 'n_exons': len(exons),
                     'structural_category': c['structural_category'] if c is not None else '',
                     'subcategory': c['subcategory'] if c is not None else '',
                     'associated_transcript': c['associated_transcript'] if c is not None else '',
                     'transcript_novelty': abm[2] if abm else '', 'vz_mean_count': abm[3] if abm else None,
                     'cp_mean_count': abm[4] if abm else None})
    # gene features (VEP wants a parent 'gene' entry for every gene_id)
    gspan = {}
    for chrom, ts, te, feat, strand, attr, _ph in rows:
        if feat != 'transcript':
            continue
        gid = attr.split('gene_id "')[1].split('"')[0]
        gname = attr.split('gene_name "')[1].split('"')[0]
        biotype = attr.split('gene_biotype "')[1].split('"')[0]
        cur = gspan.get(gid)
        if cur is None:
            gspan[gid] = [chrom, ts, te, strand, gname, biotype]
        else:
            cur[1] = min(cur[1], ts); cur[2] = max(cur[2], te)
            if biotype == 'protein_coding':
                cur[5] = biotype
    for gid, (chrom, gs, ge, strand, gname, biotype) in gspan.items():
        rows.append((chrom, gs, ge, 'gene', strand, f'gene_id "{gid}"; gene_name "{gname}"; gene_biotype "{biotype}";', '.'))
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    with open(GTF_OUT, 'w') as fh:
        for chrom, s, e, feat, strand, attr, ph in rows:
            fh.write(f'{chrom}\tDevCortex\t{feat}\t{s}\t{e}\t.\t{strand}\t{ph}\t{attr}\n')
    subprocess.check_call(['bgzip', '-f', GTF_OUT])
    subprocess.check_call(['tabix', '-f', '-p', 'gff', GTF_OUT + '.gz'])
    pd.DataFrame(meta).to_csv(META_OUT, sep='\t', index=False)
    log(f'wrote {GTF_OUT}.gz ({len(rows):,} lines) and meta ({len(meta):,} transcripts)')


if __name__ == '__main__':
    main()
