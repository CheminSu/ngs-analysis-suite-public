#!/usr/bin/env python3
"""gCNV singleton fallback: called.seg → VCF + QC"""
import argparse, gzip, sys

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--input', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--qc-output', required=True)
    p.add_argument('--sample', required=True)
    args = p.parse_args()

    header = [
        '##fileformat=VCFv4.2', '##source=GATK_ModelSegments',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">',
        '##INFO=<ID=LOG2CR,Number=1,Type=Float,Description="Log2 copy ratio">',
        '##ALT=<ID=DEL,Description="Deletion">', '##ALT=<ID=DUP,Description="Duplication">',
        '##FILTER=<ID=LOW_QS,Description="Low quality">',
        f'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        f'##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
        f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{args.sample}'
    ]
    raw_cnvs = pass_cnvs = 0
    out_lines = []
    try:
        with open(args.input) as f:
            for line in f:
                if line.startswith('@') or line.startswith('CONTIG'): continue
                cols = line.strip().split('\t')
                if len(cols) < 6: continue
                chrom, start, end, num_pts, log2cr, call = cols[0], cols[1], cols[2], cols[3], cols[4], cols[5]
                if call == '0': continue
                raw_cnvs += 1
                svtype = 'DEL' if call == '-' else 'DUP'
                svlen = int(end) - int(start)
                if svlen < 1000: continue
                try:
                    cn = max(0, round(2 * (2 ** float(log2cr))))
                except: cn = 2
                try:
                    qs = int(abs(float(log2cr)) * 100) + int(num_pts)
                except: qs = 0
                filt = 'PASS' if abs(float(log2cr)) >= 0.2 and int(num_pts) >= 3 else 'LOW_QS'
                if filt == 'PASS': pass_cnvs += 1
                info = f"SVTYPE={svtype};END={end};SVLEN={svlen};LOG2CR={log2cr}"
                out_lines.append(f"{chrom}\t{start}\tACNV_{raw_cnvs}\tN\t<{svtype}>\t{qs}\t{filt}\t{info}\tGT:CN\t./0:{cn}\n")
    except Exception as e:
        print(f"Warning: {e}", file=sys.stderr)

    with gzip.open(args.output, 'wt') as out:
        out.write('\n'.join(header) + '\n')
        for l in out_lines: out.write(l)

    with open(args.qc_output, 'w') as qc:
        qc.write("sample\traw_cnvs\tqs20_cnvs\tpass_cnvs\tref_panel_size\tis_outlier\n")
        qc.write(f"{args.sample}\t{raw_cnvs}\t0\t{pass_cnvs}\t0\t{'YES' if raw_cnvs > 200 else 'NO'}\n")
    print(f"{args.sample} (singleton): {raw_cnvs} raw -> {pass_cnvs} PASS")

if __name__ == '__main__':
    main()
