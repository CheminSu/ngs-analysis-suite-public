#!/usr/bin/env python3
"""cnv_callability.py — 「呼び出しなし」と「正常に評価できた」を区別するための遺伝子単位 callability 集計。

背景 (Exome CNV 解析更新ガイド 2026-09, §1/§5/§12): QC 不適合や難領域で評価できなかった
遺伝子・エクソンは「陰性」に含めず、その事実を報告書まで届ける。

入力
  --inputs   cnv_wes_inputs/  (counts.tsv: sample_id,chrom,start,end,target_id,gene,raw_count / target_annotation.tsv)
  --outdir   cnv_wes_out/     (excluded_targets.tsv: exclusion_reason 付き / cnv_segments.tsv)
  --sample   proband sample_id
  --target-bed  元のターゲット BED (第4列 gene, 任意) — 統合前処理で落ちた極小ターゲットを "dropped_small" として数える
  --genes    注目遺伝子リスト (パネル/HPO 由来; 1行1遺伝子 or BED 第4列; 任意) — 別シート用に status を付ける

出力 (outdir)
  callability_genes.tsv    gene, n_targets_bed, n_bins, n_callable, n_excluded, reasons, callable_frac, status
  callability_summary.json 全体集計 + 報告文 (statement_ja)
  callability_genes_of_interest.tsv (--genes 指定時)

status: CALLABLE (>=90% 評価可) / PARTIAL (>=50%) / MOSTLY_NO_CALL (<50%) / NO_CALL (0%)
"""
import argparse, json, os
from collections import Counter
import pandas as pd


def _tokens(g):
    return [x for x in str(g).replace(',', ';').split(';') if x and x != '.' and x != 'nan']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--inputs', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--target-bed', default=None)
    ap.add_argument('--genes', default=None)
    ap.add_argument('--gene-bed', default=None, help='BED4 (chrom,start,end,gene; 例 GENCODE exon BED) — target BED に遺伝子名が無いとき重なりで遺伝子を付与')
    a = ap.parse_args()

    cnt = pd.read_csv(os.path.join(a.inputs, 'counts.tsv'), sep='\t', low_memory=False, dtype={'sample_id': str, 'target_id': str})
    cnt = cnt[cnt['sample_id'] == a.sample]
    if cnt.empty:
        raise SystemExit(f'ERROR: sample {a.sample} not in counts.tsv')
    excl = pd.read_csv(os.path.join(a.outdir, 'excluded_targets.tsv'), sep='\t', low_memory=False, dtype={'sample_id': str, 'target_id': str}) \
        if os.path.exists(os.path.join(a.outdir, 'excluded_targets.tsv')) else pd.DataFrame(columns=['target_id', 'exclusion_reason'])
    excl = excl[excl['sample_id'] == a.sample] if 'sample_id' in excl.columns else excl
    reason_by_tid = dict(zip(excl['target_id'], excl['exclusion_reason'].astype(str)))

    # 2026-09-06: Twist 等の target BED は遺伝子名列が無く gene='.' だけになる → GENCODE exon BED との重なりで遺伝子を付与
    gene_col = cnt['gene'].astype(str) if 'gene' in cnt.columns else pd.Series(['.'] * len(cnt), index=cnt.index)
    if a.gene_bed and os.path.exists(a.gene_bed) and (gene_col.map(lambda g: len(_tokens(g)) == 0).mean() > 0.5):
        import subprocess, tempfile
        tdir = tempfile.mkdtemp(prefix='callab_')
        tb = os.path.join(tdir, 'targets.bed')
        cnt[['chrom', 'start', 'end', 'target_id']].drop_duplicates('target_id').to_csv(tb, sep='\t', header=False, index=False)
        try:
            res = subprocess.run(['bedtools', 'intersect', '-a', tb, '-b', a.gene_bed, '-wa', '-wb'], capture_output=True, text=True, check=True)
            g_by_tid = {}
            for line in res.stdout.splitlines():
                f = line.split('\t')
                if len(f) >= 8:
                    g_by_tid.setdefault(f[3], set()).update(_tokens(f[7]))
            cnt = cnt.copy(); cnt['gene'] = cnt['target_id'].map(lambda t: ';'.join(sorted(g_by_tid.get(t, []))) or '.')
            print(f'[callability] gene names from --gene-bed: {len(g_by_tid)} targets annotated')
        except Exception as e:  # noqa
            print(f'[callability] WARN --gene-bed annotation failed: {e}')
    rows = {}
    for tid, g in zip(cnt['target_id'], cnt['gene']):
        for gene in _tokens(g):
            r = rows.setdefault(gene, {'n_bins': 0, 'n_excluded': 0, 'reasons': Counter()})
            r['n_bins'] += 1
            if tid in reason_by_tid:
                r['n_excluded'] += 1
                for x in reason_by_tid[tid].split('|'):
                    r['reasons'][x] += 1

    # 元 BED のターゲット数 (統合前処理で落ちた極小ターゲットの把握)
    n_bed = Counter()
    if a.target_bed and os.path.exists(a.target_bed):
        bed = pd.read_csv(a.target_bed, sep='\t', header=None, comment='#')
        if bed.shape[1] >= 4:
            for g in bed[3]:
                for gene in _tokens(g):
                    n_bed[gene] += 1

    out = []
    for gene, r in rows.items():
        n_call = r['n_bins'] - r['n_excluded']
        frac = n_call / r['n_bins'] if r['n_bins'] else 0.0
        status = 'CALLABLE' if frac >= 0.9 else 'PARTIAL' if frac >= 0.5 else 'MOSTLY_NO_CALL' if frac > 0 else 'NO_CALL'
        out.append({'gene': gene, 'n_targets_bed': n_bed.get(gene, ''), 'n_bins': r['n_bins'],
                    'n_callable': n_call, 'n_excluded': r['n_excluded'],
                    'reasons': ';'.join(f'{k}:{v}' for k, v in r['reasons'].most_common(4)),
                    'callable_frac': round(frac, 3), 'status': status})
    # BED にはあるが統合後ビンに 1 つも残らなかった遺伝子 (極小プローブのみ等)
    for gene, nb in n_bed.items():
        if gene not in rows:
            out.append({'gene': gene, 'n_targets_bed': nb, 'n_bins': 0, 'n_callable': 0, 'n_excluded': 0,
                        'reasons': 'dropped_small_targets', 'callable_frac': 0.0, 'status': 'NO_CALL'})
    G_cols = ['gene', 'n_targets_bed', 'n_bins', 'n_callable', 'n_excluded', 'reasons', 'callable_frac', 'status']
    G = pd.DataFrame(out, columns=G_cols)
    G = G.sort_values(['status', 'gene']) if len(G) else G
    if G.empty:
        print('[callability] WARN: 遺伝子名が無いため遺伝子単位の集計は空 (target BED に遺伝子列が無い場合は --gene-bed を指定)')
    G.to_csv(os.path.join(a.outdir, 'callability_genes.tsv'), sep='\t', index=False)

    tot_bins = int(cnt['target_id'].nunique()); tot_excl = int(len(set(reason_by_tid)))
    reason_tot = Counter()
    for v in reason_by_tid.values():
        for x in v.split('|'):
            reason_tot[x] += 1
    st = G['status'].value_counts().to_dict()
    summary = {
        'sample': a.sample, 'bins_total': tot_bins, 'bins_excluded': tot_excl,
        'bins_callable_frac': round(1 - tot_excl / max(tot_bins, 1), 4),
        'exclusion_reasons': dict(reason_tot.most_common()),
        'genes_total': int(len(G)), 'genes_by_status': st,
        'statement_ja': (f'{a.sample}: 評価可能ビン {tot_bins - tot_excl}/{tot_bins} '
                         f'({100 * (1 - tot_excl / max(tot_bins, 1)):.1f}%)。'
                         + (f'遺伝子 {len(G)} 件中 CALLABLE {st.get("CALLABLE", 0)} / PARTIAL {st.get("PARTIAL", 0)} / ' if len(G) else '遺伝子単位の集計なし (target BED に遺伝子名なし)。')
                         + (
                         f'MOSTLY_NO_CALL {st.get("MOSTLY_NO_CALL", 0)} / NO_CALL {st.get("NO_CALL", 0)}。' if len(G) else '')
                         + '「検証された範囲で報告対象 CNV を検出せず」— NO_CALL/PARTIAL 遺伝子は陰性と解釈しないこと。'),
    }
    if a.genes and os.path.exists(a.genes):
        want = set()
        with open(a.genes) as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if not p or p[0].startswith('#'):
                    continue
                want.update(_tokens(p[3] if len(p) >= 4 else p[0]))
        goi = G[G['gene'].isin(want)].copy()
        missing = sorted(want - set(G['gene']))
        if missing:
            goi = pd.concat([goi, pd.DataFrame([{'gene': g, 'n_targets_bed': '', 'n_bins': 0, 'n_callable': 0, 'n_excluded': 0,
                                                 'reasons': 'not_in_target_bed', 'callable_frac': 0.0, 'status': 'NO_CALL'} for g in missing])])
        goi.to_csv(os.path.join(a.outdir, 'callability_genes_of_interest.tsv'), sep='\t', index=False)
        summary['genes_of_interest'] = {'n': int(len(goi)), 'by_status': goi['status'].value_counts().to_dict(),
                                        'not_in_bed': missing[:50]}
    with open(os.path.join(a.outdir, 'callability_summary.json'), 'w') as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)
    print(summary['statement_ja'])


if __name__ == '__main__':
    main()
