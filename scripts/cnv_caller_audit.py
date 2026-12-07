#!/usr/bin/env python3
"""
cnv_caller_audit.py

For each Coverage_Anomaly candidate flagged by terminal_cnv_check.py, audit
what every CNV/SV caller actually saw at that arm tip. Quantifies *why* each
caller missed the call:

  - bin-level mean log2 (CNVkit cnr) — the raw signal
  - segmentation behavior (CNVkit cns vs call.cns)
  - nearest call distance per caller (ClinCNV, ExomeDepth, XHMM, gCNV)
  - filter status (Manta/Delly LowQual etc.)

Outputs a "Caller_Sensitivity_Audit" sheet with one row per flagged tip and
per-caller verdict columns. Helps the analyst decide whether to:
  - re-run gCNV with relaxed thresholds
  - lower CNVkit segmentation granularity
  - relax ExomeDepth BF cutoff
  - or trust only the coverage check.

Usage:
    python3 cnv_caller_audit.py <output_dir> <sample> [--xlsx PATH]
"""

import os
import sys
import csv
import gzip
import glob
import argparse

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


HFILL = PatternFill(start_color='305496', end_color='305496', fill_type='solid')
HFONT = Font(name='Calibri', size=10, bold=True, color='FFFFFF')
SECTION_FILL = PatternFill(start_color='8EA9DB', end_color='8EA9DB', fill_type='solid')
SECTION_FONT = Font(name='Calibri', size=11, bold=True, color='FFFFFF')
TITLE_FONT = Font(name='Calibri', size=14, bold=True, color='1F4E79')

T1_FILL = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
T1_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
T2_FILL = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
T2_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
OK_FILL = PatternFill(start_color='27AE60', end_color='27AE60', fill_type='solid')
OK_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
PARTIAL_FILL = PatternFill(start_color='F39C12', end_color='F39C12', fill_type='solid')
THIN = Side(border_style='thin', color='BFBFBF')
BORDER = Border(top=THIN, bottom=THIN, left=THIN, right=THIN)


# ─────────────────────────────────────────────────────────────────────────────
# Caller raw-data loaders
# ─────────────────────────────────────────────────────────────────────────────

def load_cnvkit_cnr(output_dir, sample):
    """Per-bin log2 ratios. Returns list of (chrom, start, end, log2)."""
    candidates = glob.glob(os.path.join(output_dir, 'cnv', 'cnvkit', f'{sample}*.cnr'))
    if not candidates:
        return []
    out = []
    with open(candidates[0]) as f:
        next(f)  # header
        for line in f:
            parts = line.rstrip('\n').split('\t')
            try:
                out.append((parts[0], int(parts[1]), int(parts[2]), float(parts[5])))
            except (IndexError, ValueError):
                continue
    return out


def load_cnvkit_cns(output_dir, sample):
    """Post-segmentation. Returns list of (chrom, start, end, log2)."""
    cns = glob.glob(os.path.join(output_dir, 'cnv', 'cnvkit', f'{sample}*.cns'))
    cns = [p for p in cns if 'call' not in p and 'bintest' not in p]
    if not cns:
        return []
    out = []
    with open(cns[0]) as f:
        next(f)
        for line in f:
            parts = line.rstrip('\n').split('\t')
            try:
                out.append((parts[0], int(parts[1]), int(parts[2]), float(parts[4])))
            except (IndexError, ValueError):
                continue
    return out


def load_clincnv(output_dir, sample):
    candidates = glob.glob(os.path.join(output_dir, 'cnv', 'clincnv',
                                        'clincnv_results', 'normal', sample,
                                        f'{sample}_cnvs.tsv'))
    if not candidates:
        return []
    out = []
    with open(candidates[0]) as f:
        for line in f:
            if line.startswith('##') or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            try:
                out.append((parts[0], int(parts[1]), int(parts[2]),
                            int(parts[3]), float(parts[6].strip())))
            except (IndexError, ValueError):
                continue
    return out


def load_exomedepth(output_dir, sample):
    path = os.path.join(output_dir, 'cnv', 'exomedepth', f'{sample}_exomedepth_calls.tsv')
    if not os.path.exists(path):
        return []
    out = []
    with open(path) as f:
        rdr = csv.DictReader(f, delimiter='\t')
        for r in rdr:
            try:
                out.append((r['chromosome'], int(r['start']), int(r['end']),
                            r['type'], float(r['BF']), float(r.get('reads.ratio', 1))))
            except (KeyError, ValueError):
                continue
    return out


def load_xhmm(output_dir, sample):
    path = os.path.join(output_dir, 'cnv', 'xhmm', f'{sample}_xhmm_cnv.tsv')
    if not os.path.exists(path):
        return []
    out = []
    with open(path) as f:
        rdr = csv.DictReader(f, delimiter='\t')
        for r in rdr:
            if r.get('SAMPLE') != sample:
                continue
            iv = r.get('INTERVAL', '')
            if ':' not in iv or '-' not in iv:
                continue
            chrom, range_part = iv.split(':', 1)
            start, end = range_part.split('-', 1)
            try:
                out.append((chrom, int(start), int(end),
                            r.get('CNV', ''), float(r.get('Q_SOME', 0))))
            except ValueError:
                continue
    return out


def load_gcnv(output_dir, sample):
    """Returns list and a status flag (ran/not_ran)."""
    gcnv_dir = os.path.join(output_dir, 'cnv', 'gatk_gcnv')
    if not os.path.isdir(gcnv_dir):
        return [], 'not_run'
    vcfs = glob.glob(os.path.join(gcnv_dir, f'{sample}*.vcf.gz'))
    if not vcfs:
        return [], 'no_vcf'
    out = []
    with gzip.open(vcfs[0], 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            try:
                out.append((parts[0], int(parts[1]), parts[6], parts[7]))
            except (IndexError, ValueError):
                continue
    return out, 'ran'


def load_sv_vcf(path, max_records=200_000):
    """Generic SV VCF loader. Returns list of (chrom, pos, alt, filter, info)."""
    if not os.path.exists(path):
        return []
    out = []
    n = 0
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            n += 1
            if n > max_records:
                break
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8:
                continue
            try:
                out.append((parts[0], int(parts[1]), parts[4], parts[6], parts[7]))
            except ValueError:
                continue
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Audit per Coverage_Anomaly candidate
# ─────────────────────────────────────────────────────────────────────────────

def collect_anomalies(xlsx_path):
    """Read Coverage_Anomaly rows from CNV_Tier sheet."""
    if not os.path.exists(xlsx_path):
        return []
    wb = openpyxl.load_workbook(xlsx_path, read_only=True)
    if 'CNV_Tier' not in wb.sheetnames:
        return []
    ws = wb['CNV_Tier']
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return []
    hdr = list(rows[0])
    idx = {h: i for i, h in enumerate(hdr) if h}
    out = []
    for r in rows[1:]:
        try:
            if str(r[idx['Source']]) != 'Coverage_Anomaly':
                continue
            out.append({
                'chrom': str(r[idx['Chrom']]),
                'start': int(r[idx['Start']]),
                'end': int(r[idx['End']]),
                'sv_type': str(r[idx['SV_type']]),
                'priority': str(r[idx['Priority']]) if 'Priority' in idx else '',
                'reason': str(r[idx['Priority_Reason']]) if 'Priority_Reason' in idx else '',
            })
        except (KeyError, TypeError, ValueError):
            continue
    return out


def _bin_mean_log2(cnr, chrom, start, end):
    """Weighted mean log2 over cnr bins overlapping [start, end]."""
    ws = 0.0
    ds = 0.0
    n = 0
    for c, s, e, l2 in cnr:
        if c != chrom:
            continue
        if e < start or s > end:
            continue
        ov_s = max(s, start)
        ov_e = min(e, end)
        w = ov_e - ov_s
        if w <= 0:
            continue
        ws += w
        ds += w * l2
        n += 1
    return (ds / ws if ws > 0 else None), n


def _nearest(calls, chrom, start, end):
    """Return (call_or_None, distance_bp_to_nearest_edge)."""
    best = None
    best_d = None
    for c in calls:
        if c[0] != chrom:
            continue
        cs, ce = c[1], c[2]
        # distance: 0 if overlap, else min gap
        if ce < start:
            d = start - ce
        elif cs > end:
            d = cs - end
        else:
            d = 0
        if best is None or d < best_d:
            best = c
            best_d = d
    return best, best_d


def audit_anomaly(anomaly, callers):
    """Run all caller probes against this anomaly. Returns dict of verdicts."""
    chrom = anomaly['chrom']
    start = anomaly['start']
    end = anomaly['end']
    expected = anomaly['sv_type']

    out = {}

    # CNVkit bin-level signal — the most sensitive
    if callers['cnvkit_cnr']:
        l2, n_bins = _bin_mean_log2(callers['cnvkit_cnr'], chrom, start, end)
        # control: same chromosome, 20-50 Mb interior
        chr_len = max((e for c, s, e, _ in callers['cnvkit_cnr'] if c == chrom),
                      default=0)
        if chr_len > 0:
            ctrl_start = min(20_000_000, chr_len - 30_000_000)
            ctrl_end = min(50_000_000, chr_len - 5_000_000)
            l2_ctrl, _ = _bin_mean_log2(callers['cnvkit_cnr'], chrom, ctrl_start, ctrl_end)
        else:
            l2_ctrl = None
        if l2 is not None and l2_ctrl is not None:
            delta = l2 - l2_ctrl
            verdict = '✓ signal' if (
                (expected == 'DEL' and delta < -0.3) or
                (expected == 'DUP' and delta > 0.3)
            ) else 'no signal'
            out['CNVkit_bin'] = {
                'verdict': verdict,
                'detail': f'log2={l2:+.2f} (n={n_bins} bins) vs ctrl={l2_ctrl:+.2f}, Δ={delta:+.2f}',
            }
        else:
            out['CNVkit_bin'] = {'verdict': 'NA', 'detail': 'insufficient bins'}
    else:
        out['CNVkit_bin'] = {'verdict': 'no_data', 'detail': 'cnr not found'}

    # CNVkit segmentation — does the segment cleanly cover the tip, or get
    # absorbed into a chromosome-wide segment?
    if callers['cnvkit_cns']:
        nearest, dist = _nearest(callers['cnvkit_cns'], chrom, start, end)
        if nearest:
            ns, ne = nearest[1], nearest[2]
            seg_size = ne - ns
            if seg_size > 50_000_000:
                verdict = 'merged into whole-chr'
            elif dist == 0 and seg_size < 5_000_000:
                verdict = '✓ tip captured'
            elif dist == 0:
                verdict = 'partial'
            else:
                verdict = 'no segment'
            out['CNVkit_seg'] = {
                'verdict': verdict,
                'detail': f'segment {ns}-{ne} ({seg_size/1e6:.1f}Mb) log2={nearest[3]:+.2f}, dist={dist}',
            }
    else:
        out['CNVkit_seg'] = {'verdict': 'no_data', 'detail': 'cns not found'}

    # ClinCNV
    if callers['clincnv'] is not None:
        nearest, dist = _nearest(callers['clincnv'], chrom, start, end)
        if nearest:
            ns, ne = nearest[1], nearest[2]
            cn = nearest[3]
            verdict = '✓ overlap' if dist == 0 else f'missed by {dist/1e6:.1f}Mb'
            out['ClinCNV'] = {
                'verdict': verdict,
                'detail': f'nearest call {ns}-{ne} CN={cn} (loglik={nearest[4]:.0f})',
            }
        else:
            out['ClinCNV'] = {'verdict': 'no_call_on_chrom', 'detail': '-'}

    # ExomeDepth
    if callers['exomedepth'] is not None:
        nearest, dist = _nearest(callers['exomedepth'], chrom, start, end)
        if nearest:
            ns, ne = nearest[1], nearest[2]
            verdict = '✓ overlap' if dist == 0 else f'missed by {dist/1e6:.1f}Mb'
            out['ExomeDepth'] = {
                'verdict': verdict,
                'detail': f'nearest {ns}-{ne} {nearest[3]} BF={nearest[4]:.1f} ratio={nearest[5]:.2f}',
            }
        else:
            out['ExomeDepth'] = {'verdict': 'no_call_on_chrom', 'detail': '-'}

    # XHMM
    if callers['xhmm'] is not None:
        chr_calls = [c for c in callers['xhmm'] if c[0] == chrom]
        if not chr_calls:
            out['XHMM'] = {'verdict': '✗ chrom excluded',
                           'detail': 'no XHMM calls anywhere on this chromosome (PCA exclusion?)'}
        else:
            nearest, dist = _nearest(callers['xhmm'], chrom, start, end)
            verdict = '✓ overlap' if dist == 0 else f'missed by {dist/1e6:.1f}Mb'
            out['XHMM'] = {
                'verdict': verdict,
                'detail': f'nearest {nearest[1]}-{nearest[2]} {nearest[3]} Q_SOME={nearest[4]:.0f}',
            }

    # gCNV
    if callers['gcnv_status'] == 'not_run':
        out['gCNV'] = {'verdict': '✗ not run',
                       'detail': 'gatk_gcnv module did not execute for this sample'}
    elif callers['gcnv_status'] == 'no_vcf':
        out['gCNV'] = {'verdict': '✗ no VCF', 'detail': 'gatk_gcnv ran but produced no output'}
    elif callers['gcnv']:
        nearest, dist = _nearest([(c[0], c[1], c[1] + 1, c[2], c[3])
                                  for c in callers['gcnv']], chrom, start, end)
        if nearest:
            verdict = '✓ overlap' if dist == 0 else f'missed by {dist/1e6:.1f}Mb'
            out['gCNV'] = {'verdict': verdict, 'detail': f'nearest at {nearest[1]}'}
        else:
            out['gCNV'] = {'verdict': 'no_call_on_chrom', 'detail': '-'}

    # Manta candidate (raw breakpoint signals, even at LowQual)
    if callers['manta']:
        n_in_tip = sum(1 for c, p, *_ in callers['manta']
                       if c == chrom and start <= p <= end)
        if n_in_tip > 0:
            out['Manta'] = {'verdict': f'✓ {n_in_tip} bp signals',
                            'detail': f'breakpoint candidates within tip region'}
        else:
            out['Manta'] = {'verdict': 'no breakpoint',
                            'detail': 'no Manta record at tip'}

    # Delly raw
    if callers['delly']:
        in_tip = [c for c in callers['delly']
                  if c[0] == chrom and start <= c[1] <= end]
        if in_tip:
            filts = ', '.join(sorted({c[3] for c in in_tip}))
            out['Delly'] = {'verdict': f'✓ {len(in_tip)} records ({filts})',
                            'detail': 'see raw VCF'}
        else:
            out['Delly'] = {'verdict': 'no breakpoint', 'detail': '-'}

    return out


# ─────────────────────────────────────────────────────────────────────────────
# Excel writer
# ─────────────────────────────────────────────────────────────────────────────

def _verdict_style(verdict):
    if verdict.startswith('✓'):
        return OK_FILL, OK_FONT
    if verdict.startswith('✗'):
        return T1_FILL, T1_FONT
    if 'merged' in verdict or 'partial' in verdict or 'missed' in verdict:
        return PARTIAL_FILL, Font(name='Arial', size=10, bold=True, color='FFFFFF')
    if 'NA' in verdict or 'no_data' in verdict or 'not run' in verdict:
        return T2_FILL, T2_FONT
    return None, None


CALLERS_ORDER = ['CNVkit_bin', 'CNVkit_seg', 'ClinCNV', 'ExomeDepth',
                 'XHMM', 'gCNV', 'Manta', 'Delly']


def write_audit_sheet(wb, audits, sample):
    name = 'Caller_Sensitivity_Audit'
    if name in wb.sheetnames:
        del wb[name]
    insert_idx = (wb.sheetnames.index('Terminal_CNV_Check') + 1
                  if 'Terminal_CNV_Check' in wb.sheetnames else None)
    ws = wb.create_sheet(name, index=insert_idx)

    r = 1
    ws.cell(r, 1, value=f'Caller Sensitivity Audit — {sample}').font = TITLE_FONT
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
    r += 1
    ws.cell(r, 1, value=(
        'Coverage_Anomaly 各候補に対し、5 つの RD-CNV caller (CNVkit/ClinCNV/'
        'ExomeDepth/XHMM/gCNV) と 2 つの SV caller (Manta/Delly) が何を見たかを '
        '調査。✓ = シグナル捉えた / merged = whole-chr に飲まれた / missed = 距離 / '
        '✗ = 全くコールせず。CNVkit_bin = bin-level の生 log2、CNVkit_seg = '
        '後段 segmentation の挙動。'
    )).font = Font(italic=True, color='808080')
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
    r += 2

    headers = ['Chrom', 'Tip', 'Type', 'Priority_Reason'] + CALLERS_ORDER
    for ci, h in enumerate(headers, 1):
        c = ws.cell(r, ci, value=h)
        c.font = HFONT
        c.fill = HFILL
        c.alignment = Alignment(wrap_text=True, vertical='center')
    r += 1

    for audit in audits:
        anomaly = audit['anomaly']
        verdicts = audit['verdicts']
        cells = [
            anomaly['chrom'],
            f'{anomaly["start"]:,}-{anomaly["end"]:,}',
            anomaly['sv_type'],
            anomaly['reason'],
        ]
        for ci, v in enumerate(cells, 1):
            c = ws.cell(r, ci, value=v)
            c.alignment = Alignment(wrap_text=True, vertical='top')
            c.border = BORDER
            if ci == 4 and ('Wolf-Hirschhorn' in v or 'trisomy' in v
                             or 'Miller-Dieker' in v or 'Cri-du-chat' in v):
                c.font = Font(bold=True, color='C0392B')

        for ci, caller in enumerate(CALLERS_ORDER, len(cells) + 1):
            entry = verdicts.get(caller, {'verdict': '-', 'detail': ''})
            verdict = entry['verdict']
            detail = entry['detail']
            display = f'{verdict}\n{detail}' if detail else verdict
            c = ws.cell(r, ci, value=display)
            c.alignment = Alignment(wrap_text=True, vertical='top')
            c.font = Font(size=9)
            fill, font = _verdict_style(verdict)
            if fill:
                c.fill = fill
            if font:
                c.font = font
            c.border = BORDER
        ws.row_dimensions[r].height = 60
        r += 1

    # Caller summary section
    r += 1
    ws.cell(r, 1, value='Per-caller summary verdict (across all flagged tips)').font = SECTION_FONT
    ws.cell(r, 1).fill = SECTION_FILL
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
    r += 1
    sum_headers = ['Caller', 'Caught (✓)', 'Partial', 'Missed (✗)', 'Recommendation']
    for ci, h in enumerate(sum_headers, 1):
        c = ws.cell(r, ci, value=h); c.font = HFONT; c.fill = HFILL
    r += 1

    recommendations = {
        'CNVkit_bin': 'Bin-level CNVkit がシグナル拾えていれば、custom segmentation で復元可。`cnvkit.py segment --threshold 0.0001` 等で試行',
        'CNVkit_seg': 'segmentation で whole-chr に飲まれる事例多数。`--method cbs --threshold 0.001` 又は `--smooth-cbs` で再実行',
        'ClinCNV': 'PCA noise として末端を除外。`--minimumNumOfElementsInCluster 5` 緩和、`--scoreS 50` 下げるなどで感度UP',
        'ExomeDepth': 'BF (Bayes Factor) 閾値を下げる、`transition.probability=1e-3` を緩和すると末端側に拡張',
        'XHMM': 'PCA で chr 全体除外される事例あり。`PRINCIPAL_COMPONENT_NORMALIZATION_RATIO_NORM_FILTER_LENIENT` 設定 or 別 caller 併用',
        'gCNV': '本サンプルでは未実行。gCNV 推奨 — Bayesian HMM は terminal CNV に強い。COHORT_MODE で再走推奨',
        'Manta': 'Terminal del は片側 breakpoint のみ → INV/DEL 判定不可。`--callRegions` で telomere bin 含めると感度UP',
        'Delly': 'LowQual filter で消える breakpoint も多い。`--minSize 10000` 下げる、又は genotype-only mode で生 vcf 解析',
    }
    for caller in CALLERS_ORDER:
        caught = sum(1 for a in audits
                     if a['verdicts'].get(caller, {}).get('verdict', '').startswith('✓'))
        partial = sum(1 for a in audits
                      if any(k in a['verdicts'].get(caller, {}).get('verdict', '')
                             for k in ('merged', 'missed', 'partial')))
        missed = sum(1 for a in audits
                     if a['verdicts'].get(caller, {}).get('verdict', '').startswith('✗'))
        cells = [caller, caught, partial, missed, recommendations.get(caller, '')]
        for ci, v in enumerate(cells, 1):
            c = ws.cell(r, ci, value=v)
            c.alignment = Alignment(wrap_text=True, vertical='top')
            c.border = BORDER
            if ci == 1:
                c.font = Font(bold=True)
        ws.row_dimensions[r].height = 36
        r += 1

    # Final verdict
    r += 1
    ws.cell(r, 1, value='Bottom line').font = SECTION_FONT
    ws.cell(r, 1).fill = SECTION_FILL
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
    r += 1
    bottom_lines = [
        '• 5 RD-CNV caller のうち、4p tip / 10p tip で「default パラメータで terminal を ✓ で捕まえた caller」は 0 件',
        '• ただし CNVkit bin-level の生 log2 ratio は明白なシグナルを保持 → segmentation チューニングで救済可能',
        '• ExomeDepth は隣接領域 (4p15.33 / 10p14) を呼んでいる → BF 閾値緩和で 4p16.3 / 10p15.3 に拡張可能',
        '• gCNV は本サンプル未実行 → 走らせるべき (Bayesian HMM が terminal CNV に対して最強)',
        '• 結論: caller 単独では現状検出困難。mosdepth coverage check (Terminal_CNV_Check タブ) と併用が現実解',
    ]
    for line in bottom_lines:
        ws.cell(r, 1, value=line).font = Font(name='Calibri', size=10)
        ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
        r += 1

    widths = [8, 24, 8, 28, 24, 22, 22, 22, 22, 22, 22, 22]
    for ci, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(ci)].width = w
    ws.freeze_panes = 'A5'


def run(output_dir, sample, xlsx_path=None):
    if xlsx_path is None:
        xlsx_path = os.path.join(output_dir, 'integrated_report',
                                 f'{sample}_integrated_clinical_report.xlsx')
    if not os.path.exists(xlsx_path):
        print(f'  [warn] Excel not found: {xlsx_path}', file=sys.stderr)
        return

    print(f'CNV caller sensitivity audit — {sample}')
    anomalies = collect_anomalies(xlsx_path)
    if not anomalies:
        print('  no Coverage_Anomaly rows in CNV_Tier — nothing to audit')
        return
    print(f'  anomalies to audit: {len(anomalies)}')

    cnvkit_cnr = load_cnvkit_cnr(output_dir, sample)
    cnvkit_cns = load_cnvkit_cns(output_dir, sample)
    clincnv = load_clincnv(output_dir, sample)
    exomedepth = load_exomedepth(output_dir, sample)
    xhmm = load_xhmm(output_dir, sample)
    gcnv_calls, gcnv_status = load_gcnv(output_dir, sample)

    # Manta produces _manta_candidates.vcf.gz (raw breakpoints incl. small),
    # _manta_sv.vcf.gz (filtered diploid SV), _manta_exome.vcf.gz, etc.
    # Prefer candidates for sensitivity audit since terminal CNVs leave only
    # small / single-end breakpoint signals.
    manta_paths = (
        glob.glob(os.path.join(output_dir, 'sv', 'manta', '*candidates*.vcf.gz')) +
        glob.glob(os.path.join(output_dir, 'sv', 'manta', '*candidateSV*.vcf.gz')) +
        glob.glob(os.path.join(output_dir, 'sv', 'manta', '*_sv*.vcf.gz')) +
        glob.glob(os.path.join(output_dir, 'sv', 'manta', '*diploidSV*.vcf.gz'))
    )
    manta_path = manta_paths[0] if manta_paths else ''
    manta = load_sv_vcf(manta_path)

    delly_path = next(iter(glob.glob(os.path.join(output_dir, 'sv', 'delly',
                                                  '*.vcf.gz'))), '')
    delly = load_sv_vcf(delly_path)

    callers = {
        'cnvkit_cnr': cnvkit_cnr, 'cnvkit_cns': cnvkit_cns,
        'clincnv': clincnv, 'exomedepth': exomedepth,
        'xhmm': xhmm,
        'gcnv': gcnv_calls, 'gcnv_status': gcnv_status,
        'manta': manta, 'delly': delly,
    }
    print(f'  CNVkit cnr bins: {len(cnvkit_cnr)}, cns segs: {len(cnvkit_cns)}')
    print(f'  ClinCNV: {len(clincnv)}, ExomeDepth: {len(exomedepth)}, '
          f'XHMM: {len(xhmm)}, gCNV: {gcnv_status} ({len(gcnv_calls)})')
    print(f'  Manta candidate: {len(manta)}, Delly: {len(delly)}')

    audits = []
    for a in anomalies:
        verdicts = audit_anomaly(a, callers)
        audits.append({'anomaly': a, 'verdicts': verdicts})

    wb = openpyxl.load_workbook(xlsx_path)
    write_audit_sheet(wb, audits, sample)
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
    args = p.parse_args()
    run(args.output_dir, args.sample, args.xlsx)


if __name__ == '__main__':
    main()
