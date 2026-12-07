#!/usr/bin/env python3
"""
terminal_cnv_check.py

Coverage-based terminal CNV detector. Read-depth caller pipelines (CNVkit /
ClinCNV / ExomeDepth / XHMM / gCNV) routinely miss chromosome-end CNVs
because:

  - WES probes thin out at the telomeres
  - Callers exclude probes near edges as low-confidence
  - PCA-based callers (XHMM) can drop whole chromosomes when sample is an
    outlier on that chromosome
  - Whole-chromosome segmenters (CNVkit) lump the entire arm into one segment

This script provides a sanity-check independent of the callers: for each
chromosome it compares the p-tip and q-tip depth (first/last N Mb) against
the chromosome-arm interior, and flags arms whose tip log2-ratio passes a
configurable threshold. Detected events are written to a TSV and to the
"Terminal_CNV_Check" sheet of the integrated clinical report.

This catches recognizable terminal aneuploidies (e.g. 4p16.3 deletion =
Wolf-Hirschhorn syndrome, 10p15.2-pter duplication, 1p36 deletion, etc.)
that would otherwise slip past the per-caller filtering.

Usage:
    python3 terminal_cnv_check.py <output_dir> <sample> [--xlsx PATH]
                                  [--tip-mb 3.0]
                                  [--log2-threshold 0.3]
"""

import os
import sys
import gzip
import math
import csv
import argparse

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter


# Approximate centromere midpoint per chromosome (GRCh38, in bp).
# Used to compute p-arm vs q-arm boundaries for "tip" extraction.
CENTROMERE_GRCH38 = {
    'chr1':  123_400_000, 'chr2':   93_900_000, 'chr3':   90_900_000,
    'chr4':   50_000_000, 'chr5':   48_800_000, 'chr6':   59_800_000,
    'chr7':   60_100_000, 'chr8':   45_200_000, 'chr9':   43_000_000,
    'chr10':  39_800_000, 'chr11':  53_400_000, 'chr12':  35_500_000,
    'chr13':  17_700_000, 'chr14':  17_200_000, 'chr15':  19_000_000,
    'chr16':  36_800_000, 'chr17':  25_100_000, 'chr18':  18_500_000,
    'chr19':  26_200_000, 'chr20':  28_100_000, 'chr21':  12_000_000,
    'chr22':  15_000_000, 'chrX':   61_000_000, 'chrY':   10_400_000,
}

# Chromosome cytoband for terminal-region descriptive labels.
TERMINAL_BAND = {
    'chr1':  ('1p36.33', '1q44'),     'chr2':  ('2p25.3', '2q37.3'),
    'chr3':  ('3p26.3', '3q29'),      'chr4':  ('4p16.3', '4q35.2'),
    'chr5':  ('5p15.33', '5q35.3'),   'chr6':  ('6p25.3', '6q27'),
    'chr7':  ('7p22.3', '7q36.3'),    'chr8':  ('8p23.3', '8q24.3'),
    'chr9':  ('9p24.3', '9q34.3'),    'chr10': ('10p15.3', '10q26.3'),
    'chr11': ('11p15.5', '11q25'),    'chr12': ('12p13.33', '12q24.33'),
    'chr13': ('13p13', '13q34'),      'chr14': ('14p13', '14q32.33'),
    'chr15': ('15p13', '15q26.3'),    'chr16': ('16p13.3', '16q24.3'),
    'chr17': ('17p13.3', '17q25.3'),  'chr18': ('18p11.32', '18q23'),
    'chr19': ('19p13.3', '19q13.43'), 'chr20': ('20p13', '20q13.33'),
    'chr21': ('21p13', '21q22.3'),    'chr22': ('22p13', '22q13.33'),
    'chrX':  ('Xp22.33', 'Xq28'),     'chrY':  ('Yp11.32', 'Yq12'),
}

# Known terminal CNV syndromes — labels added when a tip is flagged.
KNOWN_TERMINAL_SYNDROMES = {
    ('chr1', 'p', 'DEL'):  '1p36 deletion syndrome',
    ('chr4', 'p', 'DEL'):  'Wolf-Hirschhorn syndrome (4p16.3 del)',
    ('chr5', 'p', 'DEL'):  'Cri-du-chat syndrome (5p15.2 del)',
    ('chr5', 'q', 'DEL'):  '5q35 (Sotos region) deletion',
    ('chr7', 'q', 'DEL'):  '7q11.23 (Williams) / 7qter del',
    ('chr8', 'p', 'DEL'):  '8p23.1 deletion / inverted duplication',
    ('chr9', 'p', 'DEL'):  '9p deletion syndrome (Alfi)',
    ('chr10', 'p', 'DUP'): '10p15.2-pter duplication (trisomy 10p)',
    ('chr11', 'q', 'DEL'): 'Jacobsen syndrome (11q23 del)',
    ('chr15', 'q', 'DEL'): 'Prader-Willi/Angelman region (15q11-q13)',
    ('chr16', 'p', 'DEL'): '16p13.3 deletion (Rubinstein-Taybi region)',
    ('chr17', 'p', 'DEL'): 'Miller-Dieker syndrome (17p13.3 del)',
    ('chr18', 'p', 'DEL'): '18p- syndrome',
    ('chr18', 'q', 'DEL'): '18q- syndrome',
    ('chr22', 'q', 'DEL'): 'Phelan-McDermid syndrome (22q13.3 del)',
}

HFILL = PatternFill(start_color='305496', end_color='305496', fill_type='solid')
HFONT = Font(name='Calibri', size=10, bold=True, color='FFFFFF')
T1_FILL = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
T1_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
T2_FILL = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
T2_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')


def _open_regions_bed(output_dir, sample):
    candidates = [
        os.path.join(output_dir, 'qc', 'mosdepth',
                     f'{sample}.regions.bed.gz'),
        os.path.join(output_dir, 'qc', 'mosdepth',
                     f'{sample}_regions.bed.gz'),
    ]
    for p in candidates:
        if os.path.exists(p):
            return p
    return None


def compute_arm_stats(regions_bed_path, tip_mb=3.0):
    """Return per-chromosome: p_tip, p_interior, q_tip, q_interior depth means.

    tip_mb defines the size of the p-tip (0 .. tip_mb*1e6) and q-tip
    (last tip_mb*1e6 of the chromosome's covered targets). Interior is the
    arm between [10 Mb .. centromere - 5 Mb] for the p-arm and
    [centromere + 5 Mb .. last - 10 Mb] for the q-arm.
    """
    tip_bp = int(tip_mb * 1_000_000)

    chrom_data = {}  # chrom -> list of (start, end, depth)
    with gzip.open(regions_bed_path, 'rt') as f:
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 4:
                continue
            try:
                start = int(parts[1])
                end = int(parts[2])
                depth = float(parts[3])
            except ValueError:
                continue
            chrom = parts[0]
            chrom_data.setdefault(chrom, []).append((start, end, depth))

    out = {}
    for chrom, intervals in chrom_data.items():
        if not intervals:
            continue
        intervals.sort()
        total_w = sum(e - s for s, e, _ in intervals)
        if total_w == 0:
            continue
        chrom_max = intervals[-1][1]
        cen = CENTROMERE_GRCH38.get(chrom)

        def _wmean(predicate):
            ws = 0.0; ds = 0.0
            for s, e, d in intervals:
                if predicate(s, e):
                    w = e - s
                    ws += w
                    ds += w * d
            return (ds / ws) if ws else None, ws

        p_tip_mean, p_tip_w = _wmean(lambda s, e: e <= tip_bp)
        q_tip_mean, q_tip_w = _wmean(lambda s, e: s >= chrom_max - tip_bp)

        if cen is None:
            interior_mean, interior_w = _wmean(
                lambda s, e: tip_bp + 10_000_000 <= s and e <= chrom_max - tip_bp - 10_000_000
            )
            p_interior_mean = q_interior_mean = interior_mean
            p_interior_w = q_interior_w = interior_w
        else:
            p_interior_mean, p_interior_w = _wmean(
                lambda s, e: 10_000_000 <= s and e <= cen - 5_000_000
            )
            q_interior_mean, q_interior_w = _wmean(
                lambda s, e: cen + 5_000_000 <= s and e <= chrom_max - 10_000_000
            )

        whole_mean, _ = _wmean(lambda s, e: True)

        out[chrom] = {
            'chrom_max': chrom_max,
            'centromere': cen,
            'p_tip_mean': p_tip_mean, 'p_tip_w': p_tip_w,
            'q_tip_mean': q_tip_mean, 'q_tip_w': q_tip_w,
            'p_interior_mean': p_interior_mean, 'p_interior_w': p_interior_w,
            'q_interior_mean': q_interior_mean, 'q_interior_w': q_interior_w,
            'whole_mean': whole_mean,
        }
    return out


def call_terminal_cnvs(arm_stats, log2_threshold=0.3, tip_mb=3.0):
    """Apply log2(tip/interior) threshold per arm to flag candidates."""
    candidates = []
    rows = []
    for chrom, st in sorted(arm_stats.items(), key=lambda x: _chrom_sort_key(x[0])):
        for arm in ('p', 'q'):
            tip_mean = st[f'{arm}_tip_mean']
            int_mean = st[f'{arm}_interior_mean']
            tip_w = st[f'{arm}_tip_w']
            if not tip_mean or not int_mean or tip_mean <= 0 or int_mean <= 0:
                rows.append(_row(chrom, arm, st, tip_mb, log2_threshold, ''))
                continue
            log2 = math.log2(tip_mean / int_mean)
            if log2 <= -log2_threshold:
                cnv_type = 'DEL'
            elif log2 >= log2_threshold:
                cnv_type = 'DUP'
            else:
                cnv_type = ''
            rows.append(_row(chrom, arm, st, tip_mb, log2_threshold, cnv_type, log2))
            if cnv_type:
                # Estimate copy number from log2 (assuming diploid baseline of 2)
                est_cn = 2 * (2 ** log2)
                syndrome = KNOWN_TERMINAL_SYNDROMES.get((chrom, arm, cnv_type), '')
                band_p, band_q = TERMINAL_BAND.get(chrom, ('', ''))
                band = band_p if arm == 'p' else band_q
                tip_start = 0 if arm == 'p' else max(0, st['chrom_max'] - int(tip_mb * 1_000_000))
                tip_end = int(tip_mb * 1_000_000) if arm == 'p' else st['chrom_max']
                candidates.append({
                    'Tier': 'Tier1',
                    'Priority': 'P2_LikelyPathogenic' if syndrome else 'P3_VUS',
                    'Source': 'Coverage_Anomaly',
                    'SV_type': cnv_type,
                    'Chrom': chrom,
                    'Start': tip_start,
                    'End': tip_end,
                    'Size': tip_end - tip_start,
                    'Size_Display': f'{(tip_end-tip_start)/1_000_000:.1f} Mb',
                    'Arm': arm,
                    'Band': band,
                    'Tip_Mean_Depth': f'{tip_mean:.2f}',
                    'Interior_Mean_Depth': f'{int_mean:.2f}',
                    'Log2_Ratio': f'{log2:.3f}',
                    'Estimated_CN': f'{est_cn:.2f}',
                    'Tip_Width_bp': tip_w,
                    'Known_Syndrome': syndrome,
                    'N_Callers': 0,
                    'Callers': 'mosdepth_terminal_check',
                    'Reason': f'tip-vs-interior log2={log2:+.2f} '
                              f'({"loss" if cnv_type=="DEL" else "gain"})',
                    'Recommendation': (
                        'Confirm by FISH / SNP-array / qPCR. '
                        'Check Manta+Delly raw VCFs for breakpoint signals '
                        'on this arm tip — RD callers often miss terminal CNVs '
                        'due to probe paucity at telomeres.'
                    ),
                })
    return candidates, rows


def _chrom_sort_key(chrom):
    c = chrom.replace('chr', '')
    try:
        return (0, int(c))
    except ValueError:
        return (1, {'X': 23, 'Y': 24, 'M': 25, 'MT': 25}.get(c, 99))


def _row(chrom, arm, st, tip_mb, threshold, flag, log2=None):
    tip_mean = st[f'{arm}_tip_mean']
    int_mean = st[f'{arm}_interior_mean']
    return {
        'chrom': chrom,
        'arm': arm,
        'tip_band': TERMINAL_BAND.get(chrom, ('', ''))[0 if arm == 'p' else 1],
        'tip_mb': tip_mb,
        'tip_mean_depth': f'{tip_mean:.2f}' if tip_mean else 'NA',
        'interior_mean_depth': f'{int_mean:.2f}' if int_mean else 'NA',
        'log2_ratio': f'{log2:+.3f}' if log2 is not None else (
            f'{math.log2(tip_mean/int_mean):+.3f}'
            if (tip_mean and int_mean and tip_mean > 0 and int_mean > 0)
            else 'NA'),
        'tip_width_bp': st[f'{arm}_tip_w'],
        'flag': flag,
        'threshold': f'±{threshold}',
    }


def write_tsv(rows, path):
    if not rows:
        return
    fields = list(rows[0].keys())
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_sheet(wb, all_rows, candidates, sample, tip_mb, threshold):
    if 'Terminal_CNV_Check' in wb.sheetnames:
        del wb['Terminal_CNV_Check']

    # Insert just after CNV_Tier if present, else after Summary.
    insert_idx = None
    for anchor in ('CNV_Tier', 'Summary'):
        if anchor in wb.sheetnames:
            insert_idx = wb.sheetnames.index(anchor) + 1
            break
    ws = wb.create_sheet('Terminal_CNV_Check', index=insert_idx)

    # Header banner
    ws.cell(1, 1, value=(
        f'Terminal CNV Coverage Check — {sample} '
        f'(tip={tip_mb} Mb, |log2|>{threshold} = flagged)'
    )).font = Font(size=14, bold=True, color='1F4E79')
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=9)

    ws.cell(2, 1, value=(
        'Detects chromosome-end CNVs that the read-depth callers '
        '(CNVkit/ClinCNV/ExomeDepth/XHMM/gCNV) routinely miss. Compares '
        'each arm tip vs the arm interior using mosdepth. Confirm flagged '
        'candidates via FISH / SNP-array / parental karyotype.'
    )).font = Font(italic=True, color='808080')
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=9)

    headers = ['chrom', 'arm', 'tip_band', 'tip_mb',
               'tip_mean_depth', 'interior_mean_depth', 'log2_ratio',
               'tip_width_bp', 'flag']
    for j, h in enumerate(headers, 1):
        c = ws.cell(4, j, value=h)
        c.font = HFONT
        c.fill = HFILL

    for ri, row in enumerate(all_rows, 5):
        for ci, h in enumerate(headers, 1):
            cell = ws.cell(ri, ci, value=row.get(h, ''))
            if h == 'flag':
                v = row.get('flag', '')
                if v == 'DEL':
                    cell.fill = T1_FILL
                    cell.font = T1_FONT
                elif v == 'DUP':
                    cell.fill = T2_FILL
                    cell.font = T2_FONT

    last = len(all_rows) + 4 + 2
    ws.cell(last, 1, value='─── Flagged candidates summary ───').font = Font(bold=True)
    last += 1
    cand_headers = ['Chrom', 'Arm', 'Band', 'CNV_Type', 'Start', 'End',
                    'Size_Display', 'Log2', 'Est_CN', 'Known_Syndrome',
                    'Recommendation']
    for j, h in enumerate(cand_headers, 1):
        c = ws.cell(last, j, value=h); c.font = HFONT; c.fill = HFILL
    for ri, c in enumerate(candidates, last + 1):
        ws.cell(ri, 1, value=c['Chrom'])
        ws.cell(ri, 2, value=c['Arm'])
        ws.cell(ri, 3, value=c['Band'])
        cell = ws.cell(ri, 4, value=c['SV_type'])
        if c['SV_type'] == 'DEL':
            cell.fill = T1_FILL; cell.font = T1_FONT
        elif c['SV_type'] == 'DUP':
            cell.fill = T2_FILL; cell.font = T2_FONT
        ws.cell(ri, 5, value=c['Start'])
        ws.cell(ri, 6, value=c['End'])
        ws.cell(ri, 7, value=c['Size_Display'])
        ws.cell(ri, 8, value=c['Log2_Ratio'])
        ws.cell(ri, 9, value=c['Estimated_CN'])
        ws.cell(ri, 10, value=c['Known_Syndrome']).font = Font(bold=True, color='C0392B')
        ws.cell(ri, 11, value=c['Recommendation']).alignment = Alignment(wrap_text=True)

    widths = [8, 6, 12, 8, 16, 18, 12, 12, 8, 28, 50]
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = 'A5'


def append_to_cnv_tier(wb, candidates):
    """Append flagged terminal CNVs as additional rows in CNV_Tier."""
    if not candidates or 'CNV_Tier' not in wb.sheetnames:
        return
    ws = wb['CNV_Tier']
    headers = [c.value for c in ws[1]]
    if not headers:
        return

    next_row = ws.max_row + 1
    for cand in candidates:
        for j, h in enumerate(headers, 1):
            v = ''
            if h == 'Tier':                v = cand['Tier']
            elif h == 'Priority':          v = cand['Priority']
            elif h == 'Source':            v = cand['Source']
            elif h == 'SV_type':           v = cand['SV_type']
            elif h == 'Chrom':             v = cand['Chrom']
            elif h == 'Start':             v = cand['Start']
            elif h == 'End':               v = cand['End']
            elif h == 'Size':              v = cand['Size']
            elif h == 'Size_Display':      v = cand['Size_Display']
            elif h == 'N_Callers':         v = cand['N_Callers']
            elif h == 'Callers':           v = cand['Callers']
            elif h == 'BlacklistFilter':   v = 'PASS'
            elif h == 'Reason':            v = cand['Reason']
            elif h == 'Priority_Reason':
                v = cand['Known_Syndrome'] or 'Terminal coverage anomaly'
            elif h == 'Interpretation_Note':
                v = (f'★ Terminal CNV candidate ({cand["Known_Syndrome"]}). '
                     if cand['Known_Syndrome'] else
                     f'★ Terminal CNV candidate (no known syndrome match). ')
                v += cand['Recommendation']
            elif h == 'ACMG_class':
                v = 'Likely pathogenic' if cand['Known_Syndrome'] else 'Uncertain significance'
            elif h == 'Pop_Common_Filter':
                v = 'NOVEL (terminal CNV — caller blind spot)'
            elif h == 'Sex_Aware_Status':
                v = 'X-linked' if cand['Chrom'] == 'chrX' else (
                    'Y-linked' if cand['Chrom'] == 'chrY' else 'Autosomal')
            cell = ws.cell(next_row, j, value=v)
            if h == 'Tier' and cand['Tier'] == 'Tier1':
                cell.fill = T1_FILL; cell.font = T1_FONT
            elif h == 'Priority':
                if cand['Priority'] == 'P2_LikelyPathogenic':
                    cell.fill = T2_FILL; cell.font = T2_FONT
                elif cand['Priority'] == 'P1_Pathogenic':
                    cell.fill = T1_FILL; cell.font = T1_FONT
        next_row += 1


def run(output_dir, sample, xlsx_path=None, tip_mb=3.0, log2_threshold=0.3):
    if xlsx_path is None:
        xlsx_path = os.path.join(output_dir, 'integrated_report',
                                 f'{sample}_integrated_clinical_report.xlsx')

    bed = _open_regions_bed(output_dir, sample)
    if bed is None:
        print('  [warn] mosdepth regions.bed.gz not found — skipping terminal CNV check',
              file=sys.stderr)
        return

    print(f'Terminal CNV coverage check — {sample}')
    print(f'  mosdepth: {bed}')
    print(f'  tip size: {tip_mb} Mb, log2 threshold: ±{log2_threshold}')

    arm_stats = compute_arm_stats(bed, tip_mb=tip_mb)
    candidates, all_rows = call_terminal_cnvs(arm_stats,
                                              log2_threshold=log2_threshold,
                                              tip_mb=tip_mb)

    out_dir = os.path.join(output_dir, 'cnv', 'terminal_check')
    os.makedirs(out_dir, exist_ok=True)
    write_tsv(all_rows, os.path.join(out_dir, f'{sample}_terminal_arm_stats.tsv'))
    write_tsv(candidates, os.path.join(out_dir, f'{sample}_terminal_cnv_candidates.tsv'))

    print(f'  arms scanned: {len(all_rows)}')
    print(f'  flagged: {len(candidates)}')
    for c in candidates:
        tag = f' — {c["Known_Syndrome"]}' if c['Known_Syndrome'] else ''
        print(f'    {c["Chrom"]}{c["Arm"]} ({c["Band"]}) {c["SV_type"]} '
              f'log2={c["Log2_Ratio"]} CN≈{c["Estimated_CN"]}{tag}')

    if not os.path.exists(xlsx_path):
        print(f'  [info] Excel not found, TSV-only output: {xlsx_path}')
        return

    wb = openpyxl.load_workbook(xlsx_path)
    write_sheet(wb, all_rows, candidates, sample, tip_mb, log2_threshold)
    append_to_cnv_tier(wb, candidates)
    wb.save(xlsx_path)
    print(f'  saved: {xlsx_path}')

    alias = os.path.join(os.path.dirname(xlsx_path), 'integrated_clinical_report.xlsx')
    if alias != xlsx_path and os.path.exists(alias):
        import shutil
        shutil.copy2(xlsx_path, alias)
        print(f'  mirror: {alias}')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('output_dir')
    p.add_argument('sample')
    p.add_argument('--xlsx', default=None)
    p.add_argument('--tip-mb', type=float, default=3.0)
    p.add_argument('--log2-threshold', type=float, default=0.3)
    args = p.parse_args()
    run(args.output_dir, args.sample, args.xlsx,
        tip_mb=args.tip_mb, log2_threshold=args.log2_threshold)


if __name__ == '__main__':
    main()
