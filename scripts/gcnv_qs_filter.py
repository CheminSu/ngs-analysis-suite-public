#!/usr/bin/env python3
"""gCNV QS filter: raw VCF → filtered VCF + QC TSV"""
import argparse, gzip, sys

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--input', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--qc-output', required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--qs-del', type=int, default=100)
    p.add_argument('--qs-dup', type=int, default=50)
    p.add_argument('--min-exons', type=int, default=3)
    p.add_argument('--ref-panel-size', type=int, default=0)
    args = p.parse_args()

    raw_cnvs = qs20_cnvs = pass_cnvs = 0
    out_lines, header_lines = [], []

    with gzip.open(args.input, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                if line.startswith('##'):
                    header_lines.append(line)
                else:
                    header_lines.append('##FILTER=<ID=LOW_QS,Description="Quality score below threshold">\n')
                    header_lines.append(f'##FILTER=<ID=FEW_EXONS,Description="Fewer than {args.min_exons} exons">\n')
                    header_lines.append('##INFO=<ID=NUM_EXONS,Number=1,Type=Integer,Description="Number of exons">\n')
                    header_lines.append('##INFO=<ID=REF_PANEL,Number=1,Type=Integer,Description="Ref panel size">\n')
                    header_lines.append(line)
                continue
            cols = line.strip().split('\t')
            if len(cols) < 10:
                continue
            alt = cols[4]
            if alt == '.' or alt == '<REF>':
                out_lines.append(line)
                continue
            fmt, vals = cols[8].split(':'), cols[9].split(':')
            sd = dict(zip(fmt, vals))
            qs = int(sd.get('QS', sd.get('QA', '0')) or '0')
            cn = int(sd.get('CN', '2') or '2')
            raw_cnvs += 1
            if qs > 20: qs20_cnvs += 1
            is_del = cn < 2 or '<DEL>' in alt
            is_hom_del = cn == 0
            try:
                end = int(cols[1])
                for field in cols[7].split(';'):
                    if field.startswith('END='): end = int(field.split('=')[1])
                num_exons = max(1, (end - int(cols[1])) // 200)
            except:
                num_exons = 1
            qs_pass = True
            if is_hom_del and qs < 400: qs_pass = False
            elif is_del and qs < args.qs_del: qs_pass = False
            elif not is_del and qs < args.qs_dup: qs_pass = False
            exon_pass = num_exons >= args.min_exons
            filters = []
            if not qs_pass: filters.append('LOW_QS')
            if not exon_pass: filters.append('FEW_EXONS')
            cols[6] = ';'.join(filters) if filters else 'PASS'
            cols[7] += f';NUM_EXONS={num_exons};REF_PANEL={args.ref_panel_size}'
            if not filters: pass_cnvs += 1
            out_lines.append('\t'.join(cols) + '\n')

    with gzip.open(args.output, 'wt') as out:
        for h in header_lines: out.write(h)
        for l in out_lines: out.write(l)

    is_outlier = raw_cnvs > 200 or qs20_cnvs > 35
    with open(args.qc_output, 'w') as qc:
        qc.write("sample\traw_cnvs\tqs20_cnvs\tpass_cnvs\tref_panel_size\tis_outlier\n")
        qc.write(f"{args.sample}\t{raw_cnvs}\t{qs20_cnvs}\t{pass_cnvs}\t{args.ref_panel_size}\t{'YES' if is_outlier else 'NO'}\n")

    print(f"{args.sample}: {raw_cnvs} raw -> {pass_cnvs} PASS (QS>20: {qs20_cnvs}, panel={args.ref_panel_size})")

if __name__ == '__main__':
    main()
