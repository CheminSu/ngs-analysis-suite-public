#!/usr/bin/env python3
"""Cohort-level 病態軸 aggregation: patients × system axes.

Per-sample, `generate_singleton_v2_report.py` writes a System_Burden
fingerprint (which cellular systems the patient's candidate genes converge
on). This script rolls those fingerprints up ACROSS samples to answer the
population question: *which mechanisms recur in this cohort, and which
patients share a leading mechanism?* — the entry point to cohort-level
hypotheses and shared-therapy / AMED / 企業 routing (8-step, stage 8).

It reads the per-sample sidecar TSVs
  <...>/integrated_report/<SAMPLE>_system_fingerprint.tsv
(falling back to the System_Burden sheet inside the report xlsx if a sidecar
is missing), then writes:
  * cohort_system_matrix.tsv   — patients × axes (burden weight)
  * cohort_system_matrix.xlsx  — Matrix sheet (grouped by leading axis) +
                                 Cohort_Summary sheet (axis recurrence)

Usage:
  python3 build_cohort_system_matrix.py SAMPLES_ROOT [SAMPLES_ROOT ...] \
      [--out-dir DIR] [--glob PATTERN]
SAMPLES_ROOT is a parent directory under which sample folders live (e.g.
/data/extradrive21/BML_WES_Singleton). Multiple roots allowed.
"""
from __future__ import annotations
import argparse
import glob
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
try:
    from ontology.pathway_concept import SYSTEM_AXES, modalities_for_system
    _AXIS_ORDER = [ax['label'] for ax in SYSTEM_AXES.values()]
except Exception:
    SYSTEM_AXES = {}
    _AXIS_ORDER = []
    modalities_for_system = lambda _x: None  # noqa: E731


def _find_fingerprints(roots, pattern):
    """Return list of (sample_id, fingerprint_path_or_xlsx, is_sidecar)."""
    found = {}
    for root in roots:
        # sidecar TSVs first (preferred)
        for p in glob.glob(os.path.join(root, pattern, '*_system_fingerprint.tsv'), recursive=True):
            sid = os.path.basename(p).replace('_system_fingerprint.tsv', '')
            found[sid] = (p, True)
        # also accept deeper nesting
        for p in glob.glob(os.path.join(root, '**', '*_system_fingerprint.tsv'), recursive=True):
            sid = os.path.basename(p).replace('_system_fingerprint.tsv', '')
            found.setdefault(sid, (p, True))
        # xlsx fallback for samples with no sidecar
        for p in glob.glob(os.path.join(root, '**', '*_integrated_clinical_report.xlsx'), recursive=True):
            sid = os.path.basename(p).replace('_integrated_clinical_report.xlsx', '')
            found.setdefault(sid, (p, False))
    return [(sid, path, sc) for sid, (path, sc) in sorted(found.items())]


def _read_sidecar(path):
    """Return {axis_label: {'weight':float,'n_genes':int,'leading':bool}}."""
    rows = {}
    with open(path, 'r', encoding='utf-8') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        pos = {h: i for i, h in enumerate(header)}
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) <= pos.get('burden_weight', 4):
                continue
            ax = p[pos['system_axis']]
            try:
                w = float(p[pos['burden_weight']] or 0)
            except ValueError:
                w = 0.0
            try:
                ng = int(p[pos['n_genes']] or 0)
            except ValueError:
                ng = 0
            rows[ax] = {'weight': w, 'n_genes': ng,
                        'leading': p[pos.get('leading', -1)] == '1' if 'leading' in pos else False}
    return rows


def _read_xlsx_burden(path):
    """Fallback: read the System_Burden sheet from a report xlsx."""
    try:
        import openpyxl
    except Exception:
        return {}
    try:
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    except Exception:
        return {}
    if 'System_Burden' not in wb.sheetnames:
        wb.close()
        return {}
    ws = wb['System_Burden']
    rows = {}
    header = None
    for r in ws.iter_rows(values_only=True):
        if header is None:
            header = [str(c) if c is not None else '' for c in r]
            pos = {h: i for i, h in enumerate(header)}
            continue
        rd = dict(zip(header, r))
        ax = rd.get('system_axis')
        if not ax:
            continue
        try:
            w = float(rd.get('burden_weight') or 0)
        except (ValueError, TypeError):
            w = 0.0
        try:
            ng = int(rd.get('n_genes') or 0)
        except (ValueError, TypeError):
            ng = 0
        rows[str(ax)] = {'weight': w, 'n_genes': ng,
                         'leading': str(rd.get('leading') or '') == '★'}
    wb.close()
    return rows


def build(roots, out_dir, pattern):
    fps = _find_fingerprints(roots, pattern)
    if not fps:
        raise SystemExit(f'No fingerprints found under: {roots}')
    print(f'  samples found: {len(fps)}')

    # sample -> {axis: {...}}
    data = {}
    for sid, path, is_sidecar in fps:
        rows = _read_sidecar(path) if is_sidecar else _read_xlsx_burden(path)
        if rows:
            data[sid] = rows
    if not data:
        raise SystemExit('Fingerprints found but none readable.')
    print(f'  samples with burden data: {len(data)}')

    # axis ordering: ontology order, then any extra (auto labels) by total weight
    seen_axes = set()
    for rows in data.values():
        seen_axes.update(rows)
    extra = [a for a in seen_axes if a not in _AXIS_ORDER]
    extra.sort(key=lambda a: -sum(data[s].get(a, {}).get('weight', 0) for s in data))
    axes = [a for a in _AXIS_ORDER if a in seen_axes] + extra

    # per-axis cohort stats
    summary = []
    for a in axes:
        n_involved = sum(1 for s in data if a in data[s])
        n_leading = sum(1 for s in data if data[s].get(a, {}).get('leading'))
        tot_w = sum(data[s].get(a, {}).get('weight', 0) for s in data)
        summary.append({
            'system_axis': a,
            'n_patients_involved': n_involved,
            'n_patients_leading': n_leading,
            'total_burden': round(tot_w, 1),
            'mean_burden': round(tot_w / max(len(data), 1), 2),
        })
    summary.sort(key=lambda x: (-x['n_patients_leading'], -x['total_burden']))

    # sample ordering: group by leading axis (most common leading first)
    lead_rank = {s['system_axis']: i for i, s in enumerate(summary)}

    def _lead_axis(sid):
        leads = [a for a in data[sid] if data[sid][a].get('leading')]
        if not leads:
            leads = sorted(data[sid], key=lambda a: -data[sid][a]['weight'])[:1]
        return min(leads, key=lambda a: lead_rank.get(a, 999)) if leads else ''

    samples = sorted(data.keys(), key=lambda s: (lead_rank.get(_lead_axis(s), 999), s))

    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'cohort_system_matrix.tsv')
    with open(tsv_path, 'w', encoding='utf-8') as out:
        out.write('sample\tleading_axis\t' + '\t'.join(a.split(' (')[0] for a in axes) + '\n')
        for s in samples:
            cells = '\t'.join(str(data[s].get(a, {}).get('weight', '') or '') for a in axes)
            out.write(f'{s}\t{_lead_axis(s).split(" (")[0]}\t{cells}\n')
    print(f'  written: {tsv_path}')

    _write_xlsx(out_dir, samples, axes, data, summary, _lead_axis)
    # P4 figure: cohort patients × system-axes heatmap.
    try:
        from ontology.system_figures import cohort_heatmap
        png = os.path.join(out_dir, 'cohort_system_matrix.png')
        if cohort_heatmap(samples, axes, data, png):
            print(f'  written: {png}')
    except Exception as _ex:
        print(f'  (cohort figure skipped: {_ex})')
    # console snapshot
    print('  --- cohort leading-axis tally ---')
    for s in summary[:6]:
        if s['n_patients_leading']:
            print(f'    {s["system_axis"].split(" (")[0]:18} leading in {s["n_patients_leading"]}/{len(data)} patients')


def _write_xlsx(out_dir, samples, axes, data, summary, lead_fn):
    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill, Alignment
    except Exception:
        print('  (openpyxl missing — xlsx skipped, TSV only)')
        return
    wb = openpyxl.Workbook()
    hfont = Font(bold=True, color='FFFFFF')
    hfill = PatternFill(start_color='34495E', end_color='34495E', fill_type='solid')

    # Matrix sheet
    ws = wb.active
    ws.title = 'Cohort_Matrix'
    ws.cell(row=1, column=1, value='sample \\ 病態軸').font = hfont
    ws.cell(row=1, column=1).fill = hfill
    ws.cell(row=1, column=2, value='leading_axis').font = hfont
    ws.cell(row=1, column=2).fill = hfill
    for j, a in enumerate(axes, 3):
        c = ws.cell(row=1, column=j, value=a.split(' (')[0])
        c.font = hfont; c.fill = hfill
        c.alignment = Alignment(textRotation=60, vertical='bottom')
    # max weight for heat scaling
    mx = max((data[s].get(a, {}).get('weight', 0) for s in samples for a in axes), default=1) or 1
    for i, s in enumerate(samples, 2):
        ws.cell(row=i, column=1, value=s)
        ws.cell(row=i, column=2, value=lead_fn(s).split(' (')[0]).font = Font(color='117864', bold=True)
        for j, a in enumerate(axes, 3):
            w = data[s].get(a, {}).get('weight', 0)
            cell = ws.cell(row=i, column=j, value=(round(w, 1) if w else ''))
            if w:
                cell.alignment = Alignment(horizontal='center')
                frac = w / mx
                shade = '52BE80' if frac > 0.66 else ('A9DFBF' if frac > 0.33 else 'D5F5E3')
                cell.fill = PatternFill(start_color=shade, end_color=shade, fill_type='solid')
                if data[s].get(a, {}).get('leading'):
                    cell.font = Font(bold=True, color='145A32')
    ws.freeze_panes = 'C2'
    ws.column_dimensions['A'].width = 18
    ws.column_dimensions['B'].width = 18
    ws.row_dimensions[1].height = 90

    # Cohort_Summary sheet
    ws2 = wb.create_sheet('Cohort_Summary')
    headers = ['system_axis', 'n_patients_leading', 'n_patients_involved',
               'total_burden', 'mean_burden', 'modality_class']
    for j, h in enumerate(headers, 1):
        c = ws2.cell(row=1, column=j, value=h)
        c.font = hfont; c.fill = hfill
    for i, srow in enumerate(summary, 2):
        mod = modalities_for_system(srow['system_axis'])
        srow = dict(srow, modality_class=' / '.join(mod['modalities']) if mod else '')
        for j, h in enumerate(headers, 1):
            ws2.cell(row=i, column=j, value=srow.get(h, ''))
    ws2.freeze_panes = 'A2'
    for cl, w in [('A', 34), ('B', 18), ('C', 18), ('D', 12), ('E', 12), ('F', 34)]:
        ws2.column_dimensions[cl].width = w

    xlsx_path = os.path.join(out_dir, 'cohort_system_matrix.xlsx')
    wb.save(xlsx_path)
    print(f'  written: {xlsx_path}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('roots', nargs='+', help='sample parent directories')
    ap.add_argument('--out-dir', default='.', help='output directory')
    ap.add_argument('--glob', default='*/integrated_report',
                    help='sub-pattern under each root for the sidecar TSVs')
    args = ap.parse_args()
    build([os.path.abspath(r) for r in args.roots], os.path.abspath(args.out_dir), args.glob)


if __name__ == '__main__':
    main()
