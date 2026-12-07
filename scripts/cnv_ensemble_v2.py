#!/usr/bin/env python3
"""
CNV Ensemble v2: gCNV + ClinCNV 統合スクリプト
コマンドライン版（Nextflowプロセスからも呼び出し可能）
"""
import argparse
import gzip
import os
import sys


def parse_gcnv(path, min_size=1000):
    calls = []
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            cols = line.strip().split('\t')
            if len(cols) < 10:
                continue
            alt = cols[4]
            if alt == '.' or alt == '<REF>':
                continue
            chrom = cols[0]
            start = int(cols[1])
            end = start
            for field in cols[7].split(';'):
                if field.startswith('END='):
                    end = int(field.split('=')[1])
            size = end - start
            if size < min_size:
                continue
            svtype = 'DEL' if '<DEL>' in alt else 'DUP' if '<DUP>' in alt else 'OTHER'
            fmt = cols[8].split(':')
            vals = cols[9].split(':')
            sd = dict(zip(fmt, vals))
            cn = int(sd.get('CN', '2'))
            qs = 0
            try:
                qs = int(sd.get('QS', '0'))
            except:
                pass
            is_pass = cols[6] == 'PASS'
            calls.append({
                'chrom': chrom, 'start': start, 'end': end,
                'svtype': svtype, 'cn': cn, 'size': size,
                'caller': 'gCNV', 'pass': is_pass, 'score': qs
            })
    return calls


def parse_exomedepth(path, min_size=1000):
    """Parse ExomeDepth VCF output."""
    calls = []
    try:
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                cols = line.strip().split('\t')
                if len(cols) < 8:
                    continue
                alt = cols[4]
                if alt in ('.', '<REF>', ''):
                    continue
                chrom = cols[0]
                start = int(cols[1])
                end = start
                for field in cols[7].split(';'):
                    if field.startswith('END='):
                        end = int(field.split('=')[1])
                size = end - start
                if size < min_size:
                    continue
                svtype = 'DEL' if 'DEL' in alt else 'DUP' if 'DUP' in alt else 'OTHER'
                if svtype == 'OTHER':
                    continue
                # Parse BF (Bayes Factor) from FORMAT if available
                bf = 0
                if len(cols) >= 10:
                    fmt = cols[8].split(':')
                    vals = cols[9].split(':')
                    sd = dict(zip(fmt, vals))
                    try:
                        bf = float(sd.get('BF', '0'))
                    except:
                        pass
                cn = 1 if svtype == 'DEL' else 3
                calls.append({
                    'chrom': chrom, 'start': start, 'end': end,
                    'svtype': svtype, 'cn': cn, 'size': size,
                    'caller': 'ExomeDepth', 'pass': True, 'score': bf
                })
    except Exception as e:
        print(f"WARNING: ExomeDepth parse error: {e}", file=sys.stderr)
    return calls


def parse_cnvkit(path, min_size=1000):
    """Parse CNVkit call.cns output."""
    calls = []
    try:
        with open(path) as f:
            header = f.readline().strip().split('\t')
            cn_idx = header.index('cn') if 'cn' in header else 5
            for line in f:
                cols = line.strip().split('\t')
                if len(cols) <= cn_idx:
                    continue
                try:
                    cn = int(cols[cn_idx])
                except ValueError:
                    continue
                if cn == 2:
                    continue  # diploid = no CNV
                chrom = cols[0]
                start = int(cols[1])
                end = int(cols[2])
                size = end - start
                if size < min_size:
                    continue
                svtype = 'DEL' if cn < 2 else 'DUP'
                calls.append({
                    'chrom': chrom, 'start': start, 'end': end,
                    'svtype': svtype, 'size': size, 'cn': cn,
                    'caller': 'CNVkit', 'pass': True, 'score': abs(float(cols[4])) * 100 if len(cols) > 4 else 50
                })
    except Exception as e:
        print(f"WARNING: CNVkit parse error: {e}", file=sys.stderr)
    return calls


def parse_xhmm(path, min_size=1000, sample_id=None):
    """Parse XHMM TSV output (discover step). Optionally filter to sample_id (col 0)."""
    calls = []
    try:
        with open(path) as f:
            header = f.readline().strip().split('\t')
            if not header or ('INTERVAL' not in header[0:5] and 'CNV' not in header[0:5]):
                return calls
            for line in f:
                cols = line.strip().split('\t')
                if len(cols) < 6:
                    continue
                # XHMM cohort TSV contains all samples in column 0 (SAMPLE).
                # Restrict to the proband sample when sample_id is provided.
                if sample_id and cols[0] != sample_id:
                    continue
                cnv_type = cols[1] if len(cols) > 1 else ''
                interval = cols[2] if len(cols) > 2 else ''
                if ':' not in interval or '-' not in interval:
                    continue
                chrom = interval.split(':')[0]
                coords = interval.split(':')[1]
                start = int(coords.split('-')[0])
                end = int(coords.split('-')[1])
                size = end - start
                if size < min_size:
                    continue
                svtype = 'DEL' if 'DEL' in cnv_type.upper() else 'DUP' if 'DUP' in cnv_type.upper() else 'OTHER'
                if svtype == 'OTHER':
                    continue
                q_some = 0
                try:
                    q_some = float(cols[9]) if len(cols) > 9 else 0
                except:
                    pass
                cn = 1 if svtype == 'DEL' else 3
                calls.append({
                    'chrom': chrom, 'start': start, 'end': end,
                    'svtype': svtype, 'cn': cn, 'size': size,
                    'caller': 'XHMM', 'pass': q_some >= 10, 'score': q_some
                })
    except Exception as e:
        print(f"WARNING: XHMM parse error: {e}", file=sys.stderr)
    return calls


def parse_clincnv(path, min_size=1000):
    calls = []
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            cols = line.strip().split('\t')
            if len(cols) < 5:
                continue
            chrom = cols[0]
            start = int(cols[1])
            end = int(cols[2])
            cn = int(cols[3])
            score = float(cols[4])
            size = end - start
            if size < min_size:
                continue
            svtype = 'DEL' if cn < 2 else 'DUP' if cn > 2 else 'NEUTRAL'
            if svtype == 'NEUTRAL':
                continue
            calls.append({
                'chrom': chrom, 'start': start, 'end': end,
                'svtype': svtype, 'cn': cn, 'size': size,
                'caller': 'ClinCNV', 'pass': True, 'score': score
            })
    return calls


def parse_standalone(path, min_size=1000, sample_id=None, confidences=('High', 'ReviewRequired')):
    """scripts/cnv_wes_pipeline (standalone read-depth) の cnv_segments.tsv を caller 'standalone' として読む (2026-09-06)。
    DEL/DUP かつ指定 confidence の区間のみ。score = significance (検体ノイズ σ 換算 z)。"""
    import csv
    calls = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if sample_id and r.get('sample_id') and str(r['sample_id']) != str(sample_id):
                continue
            svtype = (r.get('cnv_type') or '').upper()
            if svtype not in ('DEL', 'DUP') or (r.get('confidence') or '') not in confidences:
                continue
            try:
                chrom = r['chrom']; start = int(r['start']); end = int(r['end'])
                cn = int(float(r.get('cn_integer') or (1 if svtype == 'DEL' else 3)))
                score = float(r.get('significance') or 0)
            except (KeyError, ValueError):
                continue
            if not chrom.startswith('chr'):
                chrom = 'chr' + chrom
            size = end - start
            if size < min_size:
                continue
            calls.append({'chrom': chrom, 'start': start, 'end': end, 'svtype': svtype, 'cn': cn, 'size': size,
                          'caller': 'standalone', 'pass': True, 'score': score,
                          'confidence': r.get('confidence') or ''})
    return calls


EXTRA_SCORE_WORDS = {'highly_reliable': 1.0, 'relatively_reliable': 0.5, 'low_reliable': 0.2, 'high': 1.0, 'medium': 0.5, 'low': 0.2}


def parse_extra_bed(path, caller, min_size=1000):
    """新規法 (cnv_method_eval の calls.bed: chrom, start, end, type, sample, score, n_targets) を任意の caller 名で読む。"""
    calls = []
    with open(path) as f:
        for line in f:
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 4 or line.startswith('#'):
                continue
            try:
                chrom, start, end = cols[0], int(cols[1]), int(cols[2])
            except ValueError:
                continue
            # 2026-09-07: score 列は数値とは限らない (DECoNT は元の型 'DEL'、ML-ExonCNV は 'highly_reliable' 等)。
            #   以前は float() の ValueError で行ごと捨てていて decont/ml_exoncnv が ensemble に 1 件も入らなかった
            score = 0.0
            if len(cols) > 5 and cols[5] not in ('', 'NA'):
                try:
                    score = float(cols[5])
                except ValueError:
                    score = EXTRA_SCORE_WORDS.get(cols[5].strip().lower(), 0.0)
            svtype = cols[3].upper()
            if svtype not in ('DEL', 'DUP'):
                continue
            if not chrom.startswith('chr'):
                chrom = 'chr' + chrom
            size = end - start
            if size < min_size:
                continue
            calls.append({'chrom': chrom, 'start': start, 'end': end, 'svtype': svtype,
                          'cn': 1 if svtype == 'DEL' else 3, 'size': size, 'caller': caller, 'pass': True, 'score': score, 'extra': True})
    return calls


def reciprocal_overlap(a, b):
    if a['chrom'] != b['chrom'] or a['svtype'] != b['svtype']:
        return 0.0
    ov_start = max(a['start'], b['start'])
    ov_end = min(a['end'], b['end'])
    if ov_start >= ov_end:
        return 0.0
    ov = ov_end - ov_start
    return min(ov / max(a['size'], 1), ov / max(b['size'], 1))


def build_consensus(all_calls, min_callers=2, overlap_frac=0.5, rescue_dup_single=True, extra_need_standard=True):
    """extra_need_standard (2026-09-07): 新規法 (--extra-bed) だけが重なった帯は「複数 caller 一致」にしない。
    ECOLE (院内モデル) は 1 検体 3 万 call 級の雑音を出すことがあり、新規法同士の偶然の重なりが 2-caller 一致として多数出ることがある。標準 caller か standalone が 1 本以上入っているときだけ consensus にする。"""
    chrom_order = {f'chr{i}': i for i in range(1, 23)}
    chrom_order.update({'chrX': 23, 'chrY': 24, 'chrM': 25})
    all_calls.sort(key=lambda x: (chrom_order.get(x['chrom'], 99), x['start']))

    consensus = []
    used = set()
    for i, a in enumerate(all_calls):
        if i in used:
            continue
        supporters = [a]
        callers = {a['caller']}
        for j, b in enumerate(all_calls):
            if j <= i or j in used or b['caller'] in callers:
                continue
            # Merge condition (clinical framework): SVTYPE must match AND reciprocal
            # overlap >= overlap_frac. Without the type check a DEL and a DUP that
            # happen to overlap would collapse into one mistyped consensus event.
            if b['svtype'] != a['svtype']:
                continue
            if reciprocal_overlap(a, b) >= overlap_frac:
                supporters.append(b)
                callers.add(b['caller'])
                used.add(j)
        n_std = sum(1 for s_ in supporters if not s_.get('extra'))
        if len(callers) >= min_callers and (n_std >= 1 or not extra_need_standard):
            used.add(i)
            merged_start = max(s['start'] for s in supporters)
            merged_end = min(s['end'] for s in supporters)
            if merged_end <= merged_start:
                merged_start = min(s['start'] for s in supporters)
                merged_end = max(s['end'] for s in supporters)
            consensus.append({
                'chrom': a['chrom'], 'start': merged_start, 'end': merged_end,
                'svtype': a['svtype'],
                'cn': round(sum(s['cn'] for s in supporters) / len(supporters)),
                'size': merged_end - merged_start,
                'n_callers': len(callers),
                'callers': ','.join(sorted(callers)),
                'max_score': max(s['score'] for s in supporters),
            })

    # ── Duplication rescue ──────────────────────────────────────────────
    # WES read-depth callers severely under-detect DUPLICATIONS (gCNV emits
    # most DUP segments as no-call ./., ExomeDepth often 0 DUP), so requiring a
    # 2-caller consensus drops duplications ENTIRELY — a known 17p13.3 dup then
    # never appears. Keep single-caller DUPs (that survived each caller's own QC
    # = already in all_calls) so duplication syndromes are surfaced for review.
    # Flagged n_callers=1; downstream FP_risk / CNV_Syndrome_Watch handle triage.
    # DELetions keep the strict 2-caller rule (they are reliably co-detected).
    if rescue_dup_single:
        for i, a in enumerate(all_calls):
            if i in used or a['svtype'] != 'DUP':
                continue
            used.add(i)
            consensus.append({
                'chrom': a['chrom'], 'start': a['start'], 'end': a['end'],
                'svtype': 'DUP',
                'cn': a['cn'], 'size': a['size'],
                'n_callers': 1, 'callers': a['caller'],
                'max_score': a['score'],
            })

    consensus.sort(key=lambda x: (chrom_order.get(x['chrom'], 99), x['start']))
    return consensus


def main():
    parser = argparse.ArgumentParser(description='CNV Ensemble v2')
    parser.add_argument('--gcnv-vcf', default='', help='gCNV VCF (optional)')
    parser.add_argument('--clincnv-tsv', default='', help='ClinCNV TSV (optional)')
    parser.add_argument('--exomedepth-vcf', default='', help='ExomeDepth VCF (optional)')
    parser.add_argument('--cnvkit-cns', default='', help='CNVkit call.cns (optional)')
    parser.add_argument('--xhmm-tsv', default='', help='XHMM discover TSV (optional)')
    parser.add_argument('--standalone-tsv', default='', help='cnv_wes_pipeline の cnv_segments.tsv (caller "standalone" として統合; 2026-09-06)')
    parser.add_argument('--standalone-confidence', default='High,ReviewRequired', help='standalone から採る confidence (カンマ区切り)')
    parser.add_argument('--extra-only-consensus', action='store_true', help='新規法だけの重なりも複数 caller 一致として扱う (既定: 標準 caller か standalone が 1 本必要; 2026-09-07)')
    parser.add_argument('--extra-bed', action='append', default=[], help='name=path — 新規法の calls.bed (chrom,start,end,type,...) を caller name で追加。複数可')
    parser.add_argument('--sample-id', required=True)
    parser.add_argument('--outdir', default='.')
    parser.add_argument('--min-size', type=int, default=1000)
    parser.add_argument('--min-callers', type=int, default=2)
    parser.add_argument('--overlap-frac', type=float, default=0.5)
    parser.add_argument('--no-rescue-dup-single', action='store_true',
                        help='disable single-caller DUP rescue (WES under-detects DUPs)')
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    def _valid_file(p):
        return p and os.path.exists(p) and os.path.getsize(p) > 100

    # gCNV (optional)
    gcnv_pass = []
    if _valid_file(args.gcnv_vcf):
        gcnv_calls = parse_gcnv(args.gcnv_vcf, args.min_size)
        gcnv_pass = [c for c in gcnv_calls if c['pass']]

    # ClinCNV (optional)
    clincnv_calls = []
    if _valid_file(args.clincnv_tsv):
        clincnv_calls = parse_clincnv(args.clincnv_tsv, args.min_size)

    # ExomeDepth (optional)
    exomedepth_calls = []
    if _valid_file(args.exomedepth_vcf):
        exomedepth_calls = parse_exomedepth(args.exomedepth_vcf, args.min_size)

    # CNVkit (optional)
    cnvkit_calls = []
    if _valid_file(args.cnvkit_cns):
        cnvkit_calls = parse_cnvkit(args.cnvkit_cns, args.min_size)

    # XHMM (optional) — filter by proband sample_id; cohort TSVs contain all samples
    xhmm_calls = []
    if _valid_file(args.xhmm_tsv):
        xhmm_calls = parse_xhmm(args.xhmm_tsv, args.min_size, sample_id=args.sample_id)
        xhmm_pass = [c for c in xhmm_calls if c['pass']]
    else:
        xhmm_pass = []

    # standalone (cnv_wes_pipeline) — 2026-09-06: 新しい read-depth 解析も ensemble の 1 caller として数える
    standalone_calls = []
    if _valid_file(args.standalone_tsv):
        conf = tuple(x.strip() for x in args.standalone_confidence.split(',') if x.strip())
        standalone_calls = parse_standalone(args.standalone_tsv, args.min_size, sample_id=args.sample_id, confidences=conf)
    # 新規法 (研究用) — name=path で任意に追加
    extra_lists = []
    for spec in args.extra_bed:
        if '=' not in spec:
            continue
        name, path = spec.split('=', 1)
        if _valid_file(path) or (path and os.path.exists(path) and os.path.getsize(path) > 0):
            extra_lists.append(parse_extra_bed(path, name.strip(), args.min_size))

    all_calls = gcnv_pass + clincnv_calls + exomedepth_calls + cnvkit_calls + xhmm_pass + standalone_calls + sum(extra_lists, [])
    n_callers_available = sum(1 for c in [gcnv_pass, clincnv_calls, exomedepth_calls, cnvkit_calls, xhmm_pass, standalone_calls] + extra_lists if c)

    # Adjust min_callers: if only 1 caller available, use single-caller fallback
    effective_min_callers = min(args.min_callers, max(n_callers_available, 1))
    consensus = build_consensus(all_calls, effective_min_callers, args.overlap_frac,
                                rescue_dup_single=not args.no_rescue_dup_single, extra_need_standard=not args.extra_only_consensus)

    # Write BED
    bed_path = os.path.join(args.outdir, "cnv_ensemble_v2.bed")
    with open(bed_path, 'w') as f:
        for c in consensus:
            f.write(f"{c['chrom']}\t{c['start']}\t{c['end']}\t{c['svtype']}\t{c['n_callers']}\t{c['callers']}\t{c['cn']}\t{c['size']}\t{c['max_score']:.1f}\n")

    # Write VCF
    vcf_path = os.path.join(args.outdir, "cnv_ensemble_v2.vcf.gz")
    with gzip.open(vcf_path, 'wt') as f:
        f.write('##fileformat=VCFv4.2\n##source=CNV_Ensemble_v2\n')
        f.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n')
        f.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n')
        f.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\n')
        f.write('##INFO=<ID=N_CALLERS,Number=1,Type=Integer,Description="Callers">\n')
        f.write('##INFO=<ID=CALLERS,Number=1,Type=String,Description="Caller names">\n')
        f.write('##ALT=<ID=DEL,Description="Deletion">\n##ALT=<ID=DUP,Description="Duplication">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write('##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n')
        f.write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{args.sample_id}\n')
        for i, c in enumerate(consensus, 1):
            gt = '0/1' if c['cn'] in (1, 3) else '1/1' if c['cn'] == 0 or c['cn'] >= 4 else './.'
            info = f"SVTYPE={c['svtype']};END={c['end']};SVLEN={c['size']};N_CALLERS={c['n_callers']};CALLERS={c['callers']}"
            f.write(f"{c['chrom']}\t{c['start']}\tENS_{i}\tN\t<{c['svtype']}>\t{c['max_score']:.1f}\tPASS\t{info}\tGT:CN\t{gt}:{c['cn']}\n")

    # Write stats
    n_del = sum(1 for c in consensus if c['svtype'] == 'DEL')
    n_dup = sum(1 for c in consensus if c['svtype'] == 'DUP')
    n_3plus = sum(1 for c in consensus if c['n_callers'] >= 3)
    n_2 = sum(1 for c in consensus if c['n_callers'] == 2)
    n_1 = sum(1 for c in consensus if c['n_callers'] == 1)
    stats_path = os.path.join(args.outdir, "cnv_ensemble_v2_stats.txt")
    with open(stats_path, 'w') as f:
        f.write(f"gCNV_PASS\t{len(gcnv_pass)}\n")
        f.write(f"ClinCNV\t{len(clincnv_calls)}\n")
        f.write(f"ExomeDepth\t{len(exomedepth_calls)}\n")
        f.write(f"CNVkit\t{len(cnvkit_calls)}\n")
        f.write(f"XHMM\t{len(xhmm_pass)}\n")
        f.write(f"Callers_available\t{n_callers_available}\n")
        f.write(f"Min_callers_used\t{effective_min_callers}\n")
        f.write(f"Consensus\t{len(consensus)}\n")
        f.write(f"Total\t{len(consensus)}\n")
        f.write(f"Consensus_3plus\t{n_3plus}\n")
        f.write(f"Consensus_2\t{n_2}\n")
        f.write(f"Single_caller\t{n_1}\n")
        f.write(f"DEL\t{n_del}\nDUP\t{n_dup}\n")

    callers_str = []
    if gcnv_pass: callers_str.append(f"{len(gcnv_pass)} gCNV")
    if clincnv_calls: callers_str.append(f"{len(clincnv_calls)} ClinCNV")
    if exomedepth_calls: callers_str.append(f"{len(exomedepth_calls)} ExomeDepth")
    if cnvkit_calls: callers_str.append(f"{len(cnvkit_calls)} CNVkit")
    if xhmm_pass: callers_str.append(f"{len(xhmm_pass)} XHMM")
    if standalone_calls: callers_str.append(f"{len(standalone_calls)} standalone")
    for spec, lst in zip([x for x in args.extra_bed if '=' in x], extra_lists):
        if lst: callers_str.append(f"{len(lst)} {spec.split('=', 1)[0]}")
    print(f"Ensemble ({n_callers_available} callers, min={effective_min_callers}): {' + '.join(callers_str)} → {len(consensus)} consensus ({n_3plus} 3+, {n_2} 2-caller, {n_1} single, {n_del} DEL, {n_dup} DUP)", file=sys.stderr)


if __name__ == '__main__':
    main()
