#!/usr/bin/env python3
"""cnv_simple_ensemble.py — 複数CNVコーラー結果の軽量アンサンブル。

gCNV / CNVkit / ClinCNV / ExomeDepth / XHMM のコールを型別に50%相互オーバーラップで
クラスタし、n_callers 付きの cnv_ensemble_final.tsv (Nextflow cnv_ensemble 互換の
中核列) を出力する。≥2 caller = 高信頼、単一caller = 要直交確認。

使い方:
  python3 cnv_simple_ensemble.py --out cnv_ensemble_final.tsv \
      [--gcnv seg.vcf.gz] [--cnvkit x.call.cns] [--clincnv calls.tsv] \
      [--exomedepth calls.tsv] [--xhmm cnv.tsv]
"""
import argparse
import gzip
import os


def _open(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def parse_gcnv(path):
    """PostprocessGermlineCNVCalls VCF: SVTYPE/END/CN。CN=2 (中立) は除外。"""
    calls = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            info = dict(kv.split('=', 1) for kv in c[7].split(';') if '=' in kv)
            end = int(info.get('END', c[1]))
            fmt = c[8].split(':')
            vals = c[9].split(':')
            d = dict(zip(fmt, vals))
            gt = d.get('GT', '.')
            cn = d.get('CN', '')
            if gt in ('0', '0/0', '0|0', '.'):
                continue
            try:
                cni = int(cn)
            except ValueError:
                continue
            if cni == 2:
                continue
            typ = 'DEL' if cni < 2 else 'DUP'
            calls.append((c[0], int(c[1]), end, typ, 'gCNV', cni, ''))
    return calls


def parse_cnvkit(path):
    """CNVkit .call.cns: chromosome start end gene log2 cn ..."""
    calls = []
    with _open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        idx = {h: i for i, h in enumerate(header)}
        for line in fh:
            c = line.rstrip('\n').split('\t')
            try:
                cn = int(float(c[idx.get('cn', 5)]))
                log2 = float(c[idx.get('log2', 4)])
            except (ValueError, IndexError):
                continue
            if cn == 2:
                continue
            typ = 'DEL' if cn < 2 else 'DUP'
            calls.append((c[0], int(c[1]), int(c[2]), typ, 'CNVkit', cn, f'{log2:.3f}'))
    return calls


def parse_clincnv(path):
    """ClinCNV結果TSV: #chr start end CN_change loglikelihood ... (列名ゆらぎ対応)"""
    calls = []
    with _open(path) as fh:
        header = None
        for line in fh:
            if line.startswith('##'):
                continue
            c = line.rstrip('\n').split('\t')
            if header is None:
                header = [h.lstrip('#') for h in c]
                idx = {h: i for i, h in enumerate(header)}
                continue
            try:
                chrom = c[idx.get('chr', 0)]
                start = int(c[idx.get('start', 1)])
                end = int(c[idx.get('end', 2)])
                cn_key = 'CN_change' if 'CN_change' in idx else ('copy_number' if 'copy_number' in idx else None)
                cn = int(float(c[idx[cn_key]])) if cn_key else -1
            except (ValueError, IndexError, KeyError):
                continue
            if cn == 2 or cn < 0:
                continue
            typ = 'DEL' if cn < 2 else 'DUP'
            calls.append((chrom, start, end, typ, 'ClinCNV', cn, ''))
    return calls


def parse_exomedepth(path):
    calls = []
    with _open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        idx = {h: i for i, h in enumerate(header)}
        for line in fh:
            c = line.rstrip('\n').split('\t')
            try:
                typ = c[idx['type']].upper()
                bf = float(c[idx.get('BF', len(c) - 1)])
            except (ValueError, IndexError, KeyError):
                continue
            typ = 'DEL' if typ.startswith('DEL') else 'DUP'
            calls.append((c[idx['chromosome']], int(c[idx['start']]), int(c[idx['end']]),
                          typ, 'ExomeDepth', -1, f'BF={bf:.1f}'))
    return calls


def parse_cnvpytor(path):
    """CNVpytor -call 出力: type region size normRD p1 p2 p3 p4 q0 ..."""
    calls = []
    with _open(path) as fh:
        for line in fh:
            c = line.rstrip('\n').split('\t')
            if len(c) < 4:
                c = line.split()
            if len(c) < 4:
                continue
            typ_raw = c[0].lower()
            if 'deletion' in typ_raw:
                typ = 'DEL'
            elif 'duplication' in typ_raw:
                typ = 'DUP'
            else:
                continue
            try:
                chrom, se = c[1].split(':')
                start, end = map(int, se.split('-'))
                rd = float(c[3])
            except (ValueError, IndexError):
                continue
            calls.append((chrom, start, end, typ, 'CNVpytor', -1, f'RD={rd:.2f}'))
    return calls


def parse_conifer(path):
    """CoNIFER-lite: chrom start end type n_targets mean_zrpkm"""
    calls = []
    with _open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        idx = {h: i for i, h in enumerate(header)}
        for line in fh:
            c = line.rstrip('\n').split('\t')
            try:
                calls.append((c[idx['chrom']], int(c[idx['start']]), int(c[idx['end']]),
                              c[idx['type']], 'CoNIFER', -1,
                              f"z={float(c[idx['mean_zrpkm']]):.2f}"))
            except (ValueError, IndexError, KeyError):
                continue
    return calls


def parse_xhmm(path):
    """XHMM cnv tsv: SAMPLE CNV INTERVAL(chr:start-end) ... Q_SOME"""
    calls = []
    with _open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        idx = {h: i for i, h in enumerate(header)}
        for line in fh:
            c = line.rstrip('\n').split('\t')
            try:
                typ = c[idx.get('CNV', 1)].upper()
                interval = c[idx.get('INTERVAL', 2)]
                chrom, se = interval.split(':')
                start, end = se.split('-')
            except (ValueError, IndexError, KeyError):
                continue
            calls.append((chrom, int(start), int(end),
                          'DEL' if typ == 'DEL' else 'DUP', 'XHMM', -1, ''))
    return calls


def reciprocal_overlap(a, b):
    ov = min(a[2], b[2]) - max(a[1], b[1])
    if ov <= 0:
        return 0.0
    return min(ov / (a[2] - a[1] + 1e-9), ov / (b[2] - b[1] + 1e-9))


def size_display(bp):
    if bp >= 1_000_000:
        return f'{bp/1_000_000:.1f} Mb'
    if bp >= 1_000:
        return f'{bp/1_000:.1f} kb'
    return f'{bp} bp'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gcnv'); ap.add_argument('--cnvkit'); ap.add_argument('--clincnv')
    ap.add_argument('--exomedepth'); ap.add_argument('--xhmm'); ap.add_argument('--conifer')
    ap.add_argument('--cnvpytor')
    ap.add_argument('--min-ro', type=float, default=0.5, help='相互オーバーラップ閾値')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    all_calls = []
    for path, parser in ((args.gcnv, parse_gcnv), (args.cnvkit, parse_cnvkit),
                         (args.clincnv, parse_clincnv), (args.exomedepth, parse_exomedepth),
                         (args.xhmm, parse_xhmm), (args.conifer, parse_conifer),
                         (args.cnvpytor, parse_cnvpytor)):
        if path and os.path.exists(path):
            try:
                got = parser(path)
                all_calls.extend(got)
                print(f'[ensemble] {parser.__name__}: {len(got)} calls ({os.path.basename(path)})')
            except Exception as e:  # noqa: BLE001
                print(f'[ensemble] WARN {parser.__name__} failed: {e}')

    # 型・染色体別に50%相互オーバーラップでクラスタ (greedy)
    clusters = []
    by_key = {}
    for call in sorted(all_calls, key=lambda x: (x[0], x[3], x[1])):
        key = (call[0], call[3])
        placed = False
        for cl in by_key.get(key, []):
            if any(reciprocal_overlap(call, m) >= args.min_ro for m in cl):
                cl.append(call)
                placed = True
                break
        if not placed:
            cl = [call]
            by_key.setdefault(key, []).append(cl)
            clusters.append(cl)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w') as out:
        out.write('chrom\tstart\tend\ttype\tcallers\tn_callers\tsize_bp\tsize_display\t'
                  'copy_number\tlog2_ratio\tconfidence\tdetails\n')
        rows = []
        for cl in clusters:
            chrom = cl[0][0]
            start = min(m[1] for m in cl)
            end = max(m[2] for m in cl)
            typ = cl[0][3]
            callers = sorted({m[4] for m in cl})
            cns = [m[5] for m in cl if m[5] >= 0]
            cn = cns[0] if cns else ''
            log2 = next((m[6] for m in cl if m[4] == 'CNVkit' and m[6]), '')
            details = ';'.join(f'{m[4]}:{m[0]}:{m[1]}-{m[2]}' + (f'({m[6]})' if m[6] else '')
                               for m in cl)
            conf = 'High' if len(callers) >= 2 else 'Single_caller'
            rows.append((chrom, start, end, typ, ','.join(callers), len(callers),
                         end - start, size_display(end - start), cn, log2, conf, details))
        rows.sort(key=lambda r: (-r[5], -r[6]))
        for r in rows:
            out.write('\t'.join(str(x) for x in r) + '\n')
    n_hi = sum(1 for cl in clusters if len({m[4] for m in cl}) >= 2)
    print(f'[ensemble] {len(clusters)} merged CNVs ({n_hi} with ≥2 callers) → {args.out}')


if __name__ == '__main__':
    main()
