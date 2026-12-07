#!/usr/bin/env python3
"""annot_lookups.py — 位置ベース注釈の共通ルックアップ (tabix)。

SpliceAI (事前計算) / ToMMo 61KJPN AF / HGMD / OMIM・MOI (遺伝子単位) を
1変異ずつ引くための軽量ヘルパー。run_denovoseer.py・各種Excel生成で共用。
パスは環境変数で上書き可能。
"""
import os

try:
    import pysam
except ImportError:  # pysam無し環境では全ルックアップが空文字を返す
    pysam = None

SPLICEAI_SNV = os.environ.get('SPLICEAI_SNV', '/data/extradrive3/reference/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz')
SPLICEAI_INDEL = os.environ.get('SPLICEAI_INDEL', '/data/extradrive3/reference/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz')
TOMMO_VCF = os.environ.get('TOMMO_VCF', '/data/extradrive21/NGS/reference/JMORP/tommo-61kjpn-20250616-GRCh38-snvindel-af-all.vcf.gz')
HGMD_VCF = os.environ.get('HGMD_VCF', '/data/extradrive21/NGS/reference/HGMD_Pro_2024.3_hg38_chr.vcf.gz')
GENE_ANNOT = os.environ.get('GENE_ANNOT', '/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz')

_tabix_cache = {}


def _tabix(path):
    if pysam is None or not os.path.exists(path):
        return None
    if path not in _tabix_cache:
        try:
            _tabix_cache[path] = pysam.TabixFile(path)
        except OSError:
            _tabix_cache[path] = None
    return _tabix_cache[path]


def _chrom_for(tb, chrom):
    has_chr = tb.contigs[0].startswith('chr')
    if chrom.startswith('chr'):
        return chrom if has_chr else chrom[3:]
    return ('chr' + chrom) if has_chr else chrom


def spliceai_max_ds(chrom, pos, ref, alt):
    """SpliceAI 事前計算スコアの max(DS_AG,DS_AL,DS_DG,DS_DL) を返す。"""
    for path in (SPLICEAI_SNV, SPLICEAI_INDEL):
        tb = _tabix(path)
        if tb is None:
            continue
        try:
            for line in tb.fetch(_chrom_for(tb, chrom), int(pos) - 1, int(pos)):
                c = line.split('\t')
                if c[1] == str(pos) and c[3] == ref and c[4] == alt and 'SpliceAI=' in c[7]:
                    f = c[7].split('SpliceAI=')[1].split(';')[0].split('|')
                    try:
                        return f'{max(float(x) for x in f[2:6]):.2f}'
                    except ValueError:
                        return ''
        except (ValueError, OSError):
            pass
    return ''


def tommo_af(chrom, pos, ref, alt):
    tb = _tabix(TOMMO_VCF)
    if tb is None:
        return ''
    try:
        for line in tb.fetch(_chrom_for(tb, chrom), int(pos) - 1, int(pos)):
            c = line.split('\t')
            if c[1] == str(pos) and c[3] == ref:
                alts = c[4].split(',')
                if alt in alts:
                    i = alts.index(alt)
                    for kv in c[7].split(';'):
                        if kv.startswith('AF='):
                            afs = kv[3:].split(',')
                            return afs[i] if i < len(afs) else afs[0]
    except (ValueError, OSError):
        pass
    return ''


def hgmd_class(chrom, pos, ref, alt):
    tb = _tabix(HGMD_VCF)
    if tb is None:
        return ''
    try:
        for line in tb.fetch(_chrom_for(tb, chrom), int(pos) - 1, int(pos)):
            c = line.split('\t')
            if c[1] == str(pos) and c[3] == ref and c[4] == alt:
                info = dict(kv.split('=', 1) for kv in c[7].split(';') if '=' in kv)
                cls = info.get('CLASS', '')
                phen = info.get('PHEN', '')[:40]
                return f'{cls}:{phen}' if phen else cls
    except (ValueError, OSError):
        pass
    return ''


_gene_annot_cache = None


def gene_omim_moi(gene):
    """(OMIM疾患名, MOI件数加重) を返す。clinical_sheet.load_gene_annot を利用。"""
    global _gene_annot_cache
    if _gene_annot_cache is None:
        try:
            import sys
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            from clinical_sheet import load_gene_annot
            _gene_annot_cache = load_gene_annot(GENE_ANNOT)
        except Exception:  # noqa: BLE001
            _gene_annot_cache = {}
    gm, pm, disease, moi = _gene_annot_cache.get(str(gene).upper(), ('', '', '', ''))
    return disease, moi
