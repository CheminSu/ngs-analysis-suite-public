#!/usr/bin/env python3
"""Prepare the four cnv_wes_pipeline input TSVs from the production pipeline's
existing read-count artefacts, so the standalone read-depth refinement can run
inside the nextflow singleton_v2 workflow.

Inputs (already produced by the pipeline):
  --ref-counts        ExomeDepth reference panel matrix:
                      chromosome,start,end,<S001..S0NN>  (≈100 normals)
  --proband-counts    proband per-interval counts (bedtools multicov over the
                      SAME target BED): chrom,start,end[,name],<count last col>
  --proband-id        proband sample id
  --proband-sex       male|female|unknown (inferred from chrX depth if unknown)
  --target-bed        target BED (col4 = gene/name, optional)
  --fai               <fasta>.fai for chrom_sizes
  --annotated-intervals  GATK AnnotateIntervals TSV (GC, optional mappability) [opt]

Outputs in --outdir: counts.tsv, target_annotation.tsv, sample_metadata.tsv,
chrom_sizes.tsv — exactly the schema cnv_wes_pipeline.py expects.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from typing import Dict, Optional

import numpy as np
import pandas as pd


def _norm_chrom(c: str) -> str:
    c = str(c).strip()
    if not c.lower().startswith('chr'):
        c = 'chr' + c
    return 'chr' + c[3:].upper() if c[3:].upper() in ('X', 'Y', 'M', 'MT') else c


def _tid(chrom: str, start: int, end: int) -> str:
    return f'{chrom}_{start}_{end}'


def _norm_root(name: str) -> str:
    x = re.sub(r'[._-]', '', str(name))
    m = re.match(r'^[A-Za-z]+[0-9]+', x)
    return (m.group(0) if m else x).upper()


def _num_tail(name: str) -> str:
    m = re.search(r'([0-9]+)$', re.sub(r'[._-]', '', str(name)))
    return m.group(1) if m else ''


def same_individual_by_name(case: str, other: str) -> bool:
    """Leave-family-out (xhmm.nf / clincnv.nf / exomedepth.nf / cnv_method_eval と同じ規則)。"""
    if _norm_root(case) == _norm_root(other):
        return True
    cx, ox = re.sub(r'[._-]', '', str(case)), re.sub(r'[._-]', '', str(other))
    return (cx.isdigit() and _num_tail(other) == cx) or (ox.isdigit() and _num_tail(case) == ox)


def load_ref_matrix(path: str) -> pd.DataFrame:
    """Reference panel matrix → long (sample_id, chrom, start, end, raw_count)."""
    df = pd.read_csv(path, sep='\t')
    id_cols = list(df.columns[:3])
    df = df.rename(columns={id_cols[0]: 'chrom', id_cols[1]: 'start', id_cols[2]: 'end'})
    df['chrom'] = df['chrom'].map(_norm_chrom)
    sample_cols = [c for c in df.columns if c not in ('chrom', 'start', 'end')]
    long = df.melt(id_vars=['chrom', 'start', 'end'], value_vars=sample_cols,
                   var_name='sample_id', value_name='raw_count')
    long['raw_count'] = pd.to_numeric(long['raw_count'], errors='coerce').fillna(0.0)
    return long


def load_proband_counts(path: str) -> pd.DataFrame:
    """bedtools multicov / BED+count → (chrom, start, end, raw_count) [last col = count]."""
    df = pd.read_csv(path, sep='\t', header=None, comment='#')
    df = df.rename(columns={0: 'chrom', 1: 'start', 2: 'end'})
    df['chrom'] = df['chrom'].map(_norm_chrom)
    df['raw_count'] = pd.to_numeric(df.iloc[:, -1], errors='coerce').fillna(0.0)
    return df[['chrom', 'start', 'end', 'raw_count']]


def infer_sex(long_counts: pd.DataFrame) -> Dict[str, str]:
    """Infer each sample's sex from chrX:autosome median-count ratio (<0.75→male)."""
    sex = {}
    for sid, g in long_counts.groupby('sample_id'):
        auto = g[~g['chrom'].isin(['chrX', 'chrY'])]['raw_count']
        chx = g[g['chrom'] == 'chrX']['raw_count']
        am = float(np.median(auto)) if len(auto) else 0.0
        xm = float(np.median(chx)) if len(chx) else 0.0
        ratio = (xm / am) if am > 0 else 1.0
        sex[sid] = 'male' if ratio < 0.75 else 'female'
    return sex


def load_gc(path: Optional[str]) -> Dict:
    """GATK AnnotateIntervals → {(chrom,start,end): (gc, mappability)}; tolerates
    1-based GATK vs 0-based BED by indexing both start and start-1."""
    if not path or not os.path.exists(path):
        return {}
    rows, header = [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith('@'):
                continue
            parts = line.rstrip('\n').split('\t')
            if header is None:
                header = parts
                continue
            rows.append(parts)
    if not rows or header is None:
        return {}
    df = pd.DataFrame(rows, columns=header)
    up = {c.upper(): c for c in df.columns}
    cc = up.get('CONTIG') or up.get('CHROM') or df.columns[0]
    sc = up.get('START') or df.columns[1]
    ec = up.get('END') or df.columns[2]
    gcc, mpc = up.get('GC_CONTENT'), up.get('MAPPABILITY')
    out = {}
    for _, r in df.iterrows():
        chrom = _norm_chrom(r[cc]); start = int(r[sc]); end = int(r[ec])
        gc = float(r[gcc]) if gcc and r[gcc] not in ('', 'NA') else 0.45
        mp = float(r[mpc]) if mpc and r[mpc] not in ('', 'NA') else 1.0
        out[(chrom, start, end)] = (gc, mp)
        out[(chrom, start - 1, end)] = (gc, mp)
    return out


def merge_targets(counts: pd.DataFrame, gc_map: Dict, merge_gap: int, min_size: int):
    """近接ターゲットを 1 ビンに統合し、極小ビンを落とす (2026-09-05).

    背景: Nanbyome Sep2024 BED は 1 bp の SNP プローブが 58,871 個 (20%) あり、PTEN/NF1/TCF4 等の
    HI 遺伝子内に数十個が数百 bp に密集する。個別ビンのまま扱うと 1 か所の深度低下が
    「n_targets 数十の High DEL」に化け、ACMG で偽 Pathogenic になる。
    - gap <= merge_gap bp のターゲットを 1 クラスターに統合 (座標=span, raw_count=合計,
      exon_length=捕捉長の合計, gc/mappability=長さ加重平均, gene=構成遺伝子の ';' 結合)
    - 統合後 exon_length < min_size のビンは除外
    戻り値: (counts, ann, stats)"""
    iv = (counts[['chrom', 'start', 'end', 'target_id']].drop_duplicates('target_id')
          .sort_values(['chrom', 'start', 'end']).reset_index(drop=True))
    cid, prev_chrom, prev_end, k = [], None, -1, -1
    for c, s, e in zip(iv['chrom'], iv['start'].astype(int), iv['end'].astype(int)):
        if c != prev_chrom or s > prev_end + merge_gap:
            k += 1; prev_chrom, prev_end = c, e
        else:
            prev_end = max(prev_end, e)
        cid.append(k)
    iv['cluster'] = cid
    iv['length'] = (iv['end'].astype(int) - iv['start'].astype(int)).clip(lower=1)
    gcm = [gc_map.get((c, int(s), int(e)), (0.45, 1.0)) for c, s, e in zip(iv['chrom'], iv['start'], iv['end'])]
    iv['gc'] = [g for g, _ in gcm]; iv['mappability'] = [m for _, m in gcm]
    iv['gc_w'] = iv['gc'] * iv['length']; iv['mp_w'] = iv['mappability'] * iv['length']
    cl = iv.groupby('cluster').agg(chrom=('chrom', 'first'), start=('start', 'min'), end=('end', 'max'),
                                   exon_length=('length', 'sum'), gc_w=('gc_w', 'sum'), mp_w=('mp_w', 'sum'),
                                   n_members=('target_id', 'size')).reset_index()
    cl['gc'] = (cl['gc_w'] / cl['exon_length']).round(4)
    cl['mappability'] = (cl['mp_w'] / cl['exon_length']).round(4)
    cl['new_id'] = [_tid(c, s, e) for c, s, e in zip(cl['chrom'], cl['start'], cl['end'])]
    keep = cl['exon_length'] >= min_size
    stats = {'targets_in': int(len(iv)), 'bins_out': int(keep.sum()), 'merged_into_multi': int((cl['n_members'] > 1).sum()),
             'dropped_small': int((~keep).sum())}
    cl = cl[keep]
    tmap = dict(zip(iv['target_id'], iv['cluster']))
    gene_by_cluster = {}
    for tid, g in zip(counts['target_id'], counts['gene']):
        gene_by_cluster.setdefault(tmap[tid], set()).update(x for x in str(g).split(';') if x and x != '.')
    counts = counts.assign(cluster=counts['target_id'].map(tmap))
    counts = counts[counts['cluster'].isin(cl['cluster'])]
    agg = counts.groupby(['sample_id', 'cluster'], sort=False)['raw_count'].sum().reset_index()
    agg = agg.merge(cl[['cluster', 'chrom', 'start', 'end', 'new_id']], on='cluster')
    agg['gene'] = [';'.join(sorted(gene_by_cluster.get(k, set()))) or '.' for k in agg['cluster']]
    out = agg.rename(columns={'new_id': 'target_id'})[['sample_id', 'chrom', 'start', 'end', 'target_id', 'gene', 'raw_count']]
    out = out.sort_values(['sample_id', 'chrom', 'start']).reset_index(drop=True)
    ann = cl.rename(columns={'new_id': 'target_id'})[['chrom', 'start', 'end', 'target_id', 'gc', 'mappability', 'exon_length']]
    ann = ann.sort_values(['chrom', 'start']).reset_index(drop=True)
    return out, ann, stats


def build(ref_counts: str, proband_counts: str, proband_id: str, proband_sex: str,
          target_bed: Optional[str], fai: str, annotated_intervals: Optional[str],
          outdir: str, merge_gap: int = 0, min_target_size: int = 0,
          gene_bed: Optional[str] = None) -> None:
    os.makedirs(outdir, exist_ok=True)
    ref = load_ref_matrix(ref_counts)
    # 2026-09-07: 参照パネルに検体本人/同一家系が別名で入っていることがある (PoN に検体本人が別名で入っていることがある)。
    #   XHMM/ClinCNV/ExomeDepth と同じ名前規則 (家系ルート + 数字だけの検体名は末尾数字ブロック) で除外し、除外名を記録する
    excl = sorted(s for s in ref['sample_id'].unique() if same_individual_by_name(proband_id, s))
    if excl:
        print('[prep] 参照パネルから検体本人/同一家系を除外: ' + ', '.join(excl), file=sys.stderr)
        ref = ref[~ref['sample_id'].isin(excl)]
    with open(os.path.join(outdir, 'ref_excluded_samples.txt'), 'w') as fh:
        fh.write('\n'.join(excl) + ('\n' if excl else ''))
    prob = load_proband_counts(proband_counts)
    prob['sample_id'] = proband_id

    # ExomeDepth 系の参照行列は start が 1-based のことがある (bedtools multicov の
    # proband BED は 0-based)。座標が 1 ずれると同一ターゲットが別 target_id に割れて
    # 全ターゲットが二重化し (294,637→589,274)、proband と panel が一切突き合わないまま
    # 無言で壊れる。両者の一致率を見て、start-1 で一致が増えるなら参照側を 0-based に揃える。
    prob_keys = set(zip(prob['chrom'], prob['start'].astype(int), prob['end'].astype(int)))
    ref_uniq = ref.drop_duplicates(subset=['chrom', 'start', 'end'])
    as_is = sum((c, int(s), int(e)) in prob_keys
                for c, s, e in zip(ref_uniq['chrom'], ref_uniq['start'], ref_uniq['end']))
    shifted = sum((c, int(s) - 1, int(e)) in prob_keys
                  for c, s, e in zip(ref_uniq['chrom'], ref_uniq['start'], ref_uniq['end']))
    if shifted > as_is:
        ref['start'] = ref['start'].astype(int) - 1
        print(f'[prep_cnv_wes] reference matrix is 1-based (match {as_is}/{len(ref_uniq)} → '
              f'{shifted}/{len(ref_uniq)} after start-1); shifted to 0-based')

    gene_map: Dict = {}
    if target_bed and os.path.exists(target_bed):
        bed = pd.read_csv(target_bed, sep='\t', header=None, comment='#')
        if bed.shape[1] >= 4:
            for _, r in bed.iterrows():
                gene_map[(_norm_chrom(r[0]), int(r[1]), int(r[2]))] = str(r[3])

    counts = pd.concat([ref, prob[['sample_id', 'chrom', 'start', 'end', 'raw_count']]],
                       ignore_index=True)
    counts['target_id'] = [_tid(c, s, e) for c, s, e in
                           zip(counts['chrom'], counts['start'], counts['end'])]
    counts['gene'] = [gene_map.get((c, int(s), int(e)), '.') for c, s, e in
                      zip(counts['chrom'], counts['start'], counts['end'])]
    counts = counts[['sample_id', 'chrom', 'start', 'end', 'target_id', 'gene', 'raw_count']]
    # 2026-09-06: Twist 等の 3 列 BED では gene='.' のままになり、dosage 感受性 (TSC2 等) の ACMG 判定・
    # レスキュー遺伝子・callability が全て空振りする → GENCODE exon BED との重なりで遺伝子名を付与
    if gene_bed and (counts['gene'].astype(str).eq('.').mean() > 0.5):
        counts = assign_genes_from_bed(counts, gene_bed)

    gc_map = load_gc(annotated_intervals)
    if merge_gap > 0 or min_target_size > 0:
        counts, ann, st = merge_targets(counts, gc_map, merge_gap, min_target_size)
        print(f'[prep_cnv_wes] target merge (gap<={merge_gap}bp, min_size>={min_target_size}bp): '
              f'{st["targets_in"]} targets → {st["bins_out"]} bins '
              f'({st["merged_into_multi"]} multi-target bins, {st["dropped_small"]} small bins dropped)')
    else:
        intervals = counts[['chrom', 'start', 'end', 'target_id']].drop_duplicates('target_id')
        gc, mp = [], []
        for c, s, e in zip(intervals['chrom'], intervals['start'], intervals['end']):
            g, m = gc_map.get((c, int(s), int(e)), (0.45, 1.0))
            gc.append(round(g, 4)); mp.append(round(m, 4))
        intervals = intervals.assign(gc=gc, mappability=mp,
                                     exon_length=(intervals['end'] - intervals['start']).clip(lower=1))
        ann = intervals[['chrom', 'start', 'end', 'target_id', 'gc', 'mappability', 'exon_length']]

    sex = infer_sex(counts)
    inferred = sex.get(proband_id, 'unknown')
    sex[proband_id] = proband_sex if proband_sex in ('male', 'female') else sex.get(proband_id, 'female')
    # 性染色体の取り扱い記録 (ガイド §5): 申告と深度推定の不一致は chrX/Y の偽 CNV 源 → 明示して残す
    agree = (proband_sex not in ('male', 'female')) or (proband_sex == inferred)
    pd.DataFrame([{'sample_id': proband_id, 'sex_given': proband_sex, 'sex_inferred_depth': inferred,
                   'sex_used': sex[proband_id], 'agree': agree,
                   'note': ('申告なし → 深度推定を使用' if proband_sex not in ('male', 'female') else
                            ('一致' if agree else '不一致 — chrX/chrY の CNV は保留し検体取り違え/性染色体異数性を確認'))}]) \
        .to_csv(os.path.join(outdir, 'sex_check.tsv'), sep='\t', index=False)
    if not agree:
        print(f'[prep_cnv_wes] WARNING: sex mismatch given={proband_sex} inferred={inferred} for {proband_id}')
    else:
        print(f'[prep_cnv_wes] sex: given={proband_sex} inferred={inferred} used={sex[proband_id]}')
    meta = pd.DataFrame({'sample_id': sorted(counts['sample_id'].unique())})
    meta['batch'] = ['PATIENT' if s == proband_id else 'PANEL' for s in meta['sample_id']]
    meta['sex'] = [sex.get(s, 'female') for s in meta['sample_id']]
    meta['affected_status'] = ['affected' if s == proband_id else 'control' for s in meta['sample_id']]

    fa = pd.read_csv(fai, sep='\t', header=None, usecols=[0, 1], names=['chrom', 'size'])
    fa['chrom'] = fa['chrom'].map(_norm_chrom)
    sizes = fa[fa['chrom'].isin(counts['chrom'].unique())].drop_duplicates('chrom')

    counts.to_csv(os.path.join(outdir, 'counts.tsv'), sep='\t', index=False)
    ann.to_csv(os.path.join(outdir, 'target_annotation.tsv'), sep='\t', index=False)
    meta.to_csv(os.path.join(outdir, 'sample_metadata.tsv'), sep='\t', index=False)
    sizes.to_csv(os.path.join(outdir, 'chrom_sizes.tsv'), sep='\t', index=False)
    print(f'prep_cnv_wes → {outdir} '
          f'({counts["sample_id"].nunique()} samples incl. proband {proband_id}, {len(ann)} targets)')


def assign_genes_from_bed(counts: pd.DataFrame, gene_bed: str) -> pd.DataFrame:
    """target 区間と gene BED (chrom,start,end,gene; 例 GENCODE exon BED, .gz 可) の重なりで gene 列を埋める。
    bedtools intersect を使う (無ければ警告のみ)。複数遺伝子は ';' 連結。"""
    if not gene_bed or not os.path.exists(gene_bed):
        print(f'[prep_cnv_wes] WARN --gene-bed not found: {gene_bed}')
        return counts
    import subprocess
    import tempfile
    tdir = tempfile.mkdtemp(prefix='prep_genes_')
    tb = os.path.join(tdir, 'targets.bed')
    counts[['chrom', 'start', 'end', 'target_id']].drop_duplicates('target_id').to_csv(tb, sep='\t', header=False, index=False)
    try:
        res = subprocess.run(['bedtools', 'intersect', '-a', tb, '-b', gene_bed, '-wa', '-wb'],
                             capture_output=True, text=True, check=True)
    except Exception as e:  # noqa
        print(f'[prep_cnv_wes] WARN gene annotation via bedtools failed: {e}')
        return counts
    g_by_tid: Dict[str, set] = {}
    for line in res.stdout.splitlines():
        f = line.split('\t')
        if len(f) >= 8 and f[7].strip() and f[7] != '.':
            g_by_tid.setdefault(f[3], set()).add(f[7].strip())
    counts = counts.copy()
    counts['gene'] = counts['target_id'].map(lambda t: ';'.join(sorted(g_by_tid.get(t, []))) or '.')
    print(f'[prep_cnv_wes] gene names from --gene-bed: {len(g_by_tid)} / {counts["target_id"].nunique()} targets annotated')
    return counts


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref-counts', required=True)
    ap.add_argument('--proband-counts', required=True)
    ap.add_argument('--proband-id', required=True)
    ap.add_argument('--proband-sex', default='unknown')
    ap.add_argument('--target-bed', default=None)
    ap.add_argument('--fai', required=True)
    ap.add_argument('--annotated-intervals', default=None)
    ap.add_argument('--outdir', default='cnv_wes_inputs')
    ap.add_argument('--merge-gap', type=int, default=0,
                    help='gap がこの bp 以下の隣接ターゲットを 1 ビンに統合 (0=しない)。'
                         'Nanbyome BED (1bp SNP プローブ 58,871 個) は 50 を推奨')
    ap.add_argument('--min-target-size', type=int, default=0,
                    help='統合後の捕捉長がこの bp 未満のビンを除外 (0=しない)。推奨 10 (XHMM minTargetSize と同じ)')
    ap.add_argument('--gene-bed', default=None,
                    help='BED4 (chrom,start,end,gene; 例 GENCODE exon BED)。target BED に遺伝子列が無いとき重なりで遺伝子名を付与')
    a = ap.parse_args()
    build(a.ref_counts, a.proband_counts, a.proband_id, a.proband_sex,
          a.target_bed, a.fai, a.annotated_intervals, a.outdir,
          merge_gap=a.merge_gap, min_target_size=a.min_target_size, gene_bed=a.gene_bed)


if __name__ == '__main__':
    main()
