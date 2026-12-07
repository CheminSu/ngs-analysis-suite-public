#!/usr/bin/env python3
"""Re-annotate candidate variants against the developing-neocortex isoform atlas.

"MANE では intronic / non-coding でも、胎児皮質の isoform では coding / splice" を拾う層。
Runs VEP (custom --gtf) on the candidate variants with the Patowary 2024 fetal
cortex isoforms (hg38-lifted GTF from build_dev_isoforms.py) and summarises, per
variant, the most severe consequence over fetal isoforms, the isoforms involved
(novelty, VZ/CP counts) and whether the fetal annotation is more severe than the
GENCODE/MANE primary consequence.

API:  reannotate(variants: list[(chr,pos,ref,alt)]) → {vid: {...}}
CLI:  dev_isoform_reannotate.py --vcf in.vcf.gz --out out.tsv
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import resources as R  # noqa: E402

GTF = os.path.join(R.RES_DIR, 'dev_isoforms', 'dev_cortex_isoforms.hg38.gtf.gz')
META = os.path.join(R.RES_DIR, 'dev_isoforms', 'dev_isoform_meta.tsv.gz')
FASTA = os.environ.get('DEV_ISO_FASTA', '/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta')
VEP = os.environ.get('DEV_ISO_VEP', os.path.expanduser('~/miniconda3/envs/vep115/bin/vep'))

SEVERITY = ['transcript_ablation', 'splice_acceptor_variant', 'splice_donor_variant', 'stop_gained', 'frameshift_variant',
            'stop_lost', 'start_lost', 'transcript_amplification', 'feature_elongation', 'feature_truncation',
            'inframe_insertion', 'inframe_deletion', 'missense_variant', 'protein_altering_variant',
            'splice_donor_5th_base_variant', 'splice_region_variant', 'splice_donor_region_variant',
            'splice_polypyrimidine_tract_variant', 'incomplete_terminal_codon_variant', 'start_retained_variant',
            'stop_retained_variant', 'synonymous_variant', 'coding_sequence_variant', 'mature_miRNA_variant',
            '5_prime_UTR_variant', '3_prime_UTR_variant', 'non_coding_transcript_exon_variant', 'intron_variant',
            'NMD_transcript_variant', 'non_coding_transcript_variant', 'coding_transcript_variant', 'upstream_gene_variant',
            'downstream_gene_variant', 'TFBS_ablation', 'TFBS_amplification', 'TF_binding_site_variant',
            'regulatory_region_ablation', 'regulatory_region_amplification', 'regulatory_region_variant',
            'intergenic_variant', 'sequence_variant']
SEV_RANK = {c: i for i, c in enumerate(SEVERITY)}
CODING_IMPACT = {'HIGH', 'MODERATE'}


def available():
    return os.path.exists(GTF) and os.path.exists(GTF + '.tbi') and os.path.exists(FASTA) and os.path.exists(VEP)


def sev_rank(cons):
    return min(SEV_RANK.get(c, 99) for c in str(cons).split('&')) if cons else 99


def run_vep(variants, workdir=None):
    """variants: iterable of (chr, pos, ref, alt). Returns path to VEP tab output."""
    workdir = workdir or tempfile.mkdtemp(prefix='deviso_')
    os.makedirs(workdir, exist_ok=True)
    vcf = os.path.join(workdir, 'cand.vcf')
    with open(vcf, 'w') as fh:
        fh.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for c, p, r, a in sorted(set(variants), key=lambda v: (v[0], v[1])):
            fh.write(f'{c}\t{p}\t{c}:{p}:{r}>{a}\t{r}\t{a}\t.\t.\t.\n')
    out = os.path.join(workdir, 'cand.deviso.tsv')
    # no --cache/--offline: VEP then uses the GTF as the only annotation source (auto offline)
    cmd = [VEP, '-i', vcf, '-o', out, '--tab', '--force_overwrite', '--no_stats',
           '--gtf', GTF, '--fasta', FASTA, '--transcript_version', '--symbol', '--biotype',
           '--fields', 'Uploaded_variation,Location,Allele,Feature,Consequence,IMPACT,EXON,INTRON,HGVSc,HGVSp,BIOTYPE,SYMBOL,CDS_position,Protein_position,Amino_acids',
           '--hgvs', '--fork', '4']
    env = dict(os.environ)
    env['PATH'] = os.path.dirname(VEP) + ':' + env.get('PATH', '')
    with open(os.path.join(workdir, 'vep.log'), 'w') as lg:
        subprocess.check_call(cmd, env=env, stdout=lg, stderr=subprocess.STDOUT)
    return out


def reannotate(variants, primary_cons=None, workdir=None):
    """Return {vid: dict(fetal_consequence, fetal_impact, fetal_n_tx, fetal_tx_detail, fetal_more_severe, fetal_novel_exon)}.

    primary_cons: optional {vid: GENCODE/MANE consequence string} to compute 'more severe than MANE'.
    """
    if not available():
        return {}
    meta = pd.read_csv(META, sep='\t', low_memory=False).set_index('transcript_id')
    out = run_vep(variants, workdir)
    res = {}
    with open(out) as fh:
        for line in fh:
            if line.startswith('##'):
                continue
            if line.startswith('#'):
                hdr = line[1:].rstrip('\n').split('\t')
                continue
            d = dict(zip(hdr, line.rstrip('\n').split('\t')))
            vid = d['Uploaded_variation']         # = VCF ID column = chr:pos:ref>alt as given
            tid = d['Feature']
            m = meta.loc[tid] if tid in meta.index else None
            rec = res.setdefault(vid, {'tx': []})
            rec['tx'].append({'tid': tid, 'cons': d['Consequence'], 'impact': d['IMPACT'], 'exon': d.get('EXON', ''),
                              'hgvsc': d.get('HGVSc', ''), 'hgvsp': d.get('HGVSp', ''), 'biotype': d.get('BIOTYPE', ''),
                              'category': m['structural_category'] if m is not None else '',
                              'novelty': m['transcript_novelty'] if m is not None else '',
                              'vz': m['vz_mean_count'] if m is not None else None,
                              'cp': m['cp_mean_count'] if m is not None else None,
                              'gene': m['gene_name'] if m is not None else d.get('SYMBOL', '')})
    summary = {}
    for vid, rec in res.items():
        txs = sorted(rec['tx'], key=lambda t: (sev_rank(t['cons']), -(t['vz'] or 0) - (t['cp'] or 0)))
        best = txs[0]
        pc = (primary_cons or {}).get(vid, '')
        more_severe = bool(pc) and sev_rank(best['cons']) < sev_rank(pc)
        novel_exonic = any(t['impact'] in CODING_IMPACT or 'exon' in t['cons'] or 'UTR' in t['cons']
                           for t in txs if t['category'] in ('novel_not_in_catalog', 'novel_in_catalog'))
        n_coding = sum(1 for t in txs if t['impact'] in CODING_IMPACT)
        expr = [t for t in txs if (t['vz'] or 0) + (t['cp'] or 0) > 0]
        summary[vid] = {
            'fetal_consequence': best['cons'], 'fetal_impact': best['impact'], 'fetal_transcript': best['tid'],
            'fetal_tx_category': best['category'], 'fetal_tx_novelty': best['novelty'],
            'fetal_tx_counts_VZ/CP': f"{best['vz']}/{best['cp']}" if best['vz'] is not None else '',
            'fetal_hgvsc': best['hgvsc'], 'fetal_hgvsp': best['hgvsp'],
            'fetal_n_tx': len(txs), 'fetal_n_coding_tx': n_coding, 'fetal_n_expressed_tx': len(expr),
            'fetal_more_severe_than_MANE': 'YES' if more_severe else '',
            'fetal_novel_isoform_exonic': 'YES' if novel_exonic else '',
            'fetal_tx_detail': '; '.join(f"{t['tid']}[{t['category'][:8]}|VZ{t['vz']}/CP{t['cp']}]:{t['cons'].split('&')[0]}"
                                         for t in txs[:6]),
        }
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    import pysam
    vs = []
    with pysam.VariantFile(a.vcf) as vf:
        for r in vf:
            for alt in r.alts or ():
                vs.append((r.chrom, r.pos, r.ref, alt))
    t0 = time.time()
    s = reannotate(vs)
    pd.DataFrame([dict(variant=k, **v) for k, v in s.items()]).to_csv(a.out, sep='\t', index=False)
    print(f'{len(s)} variants annotated in {time.time() - t0:.0f}s → {a.out}')


if __name__ == '__main__':
    main()
