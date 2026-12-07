#!/usr/bin/env python3
"""
SV/CNV/Repeat/Mosaic/mtDNA 統合 HTML レポート生成
Reads unified_pathogenic_report.xlsx and produces an interactive HTML dashboard.
"""
import argparse, os, sys
from datetime import datetime
from pathlib import Path

import openpyxl

# ---------------------------------------------------------------------------
# Genome browser link helpers
# ---------------------------------------------------------------------------
def ucsc(chrom, start, end):
    s, e = max(0, int(start)), int(end)
    pad = max(int((e - s) * 0.15), 2000)
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={chrom}:{max(0,s-pad)}-{e+pad}"

def igv(chrom, start, end):
    s, e = max(0, int(start)), int(end)
    pad = max(int((e - s) * 0.05), 500)
    return f"http://localhost:60151/goto?locus={chrom}:{max(0,s-pad)}-{e+pad}"

def browser_links(chrom, start, end):
    """Generate UCSC + IGV link HTML for a genomic region."""
    region = f"{chrom}:{int(float(start)):,}-{int(float(end)):,}"
    return (f'<a href="{ucsc(chrom, start, end)}" target="_blank" '
            f'style="font-family:monospace;font-size:.85em;color:#2980b9;text-decoration:none">{region}</a>'
            f' <a href="{igv(chrom, start, end)}" target="_blank" '
            f'style="font-size:.72em;color:#e67e22;text-decoration:none;'
            f'border:1px solid #e67e22;padding:1px 5px;border-radius:8px;margin-left:4px" '
            f'title="IGVで開く (要: IGV起動中)">IGV</a>')

def igv_mtdna(pos):
    """Generate IGV link for a single mtDNA position."""
    p = int(pos)
    return f"http://localhost:60151/goto?locus=chrM:{max(0,p-50)}-{p+50}"


def fmt_size(bp):
    bp = int(float(bp))
    if bp >= 1_000_000: return f"{bp/1_000_000:.2f} Mb"
    if bp >= 1_000: return f"{bp/1_000:.1f} kb"
    return f"{bp} bp"


def fmt_kb(kb_str):
    try:
        kb = float(kb_str)
        if kb >= 1000: return f"{kb/1000:.2f} Mb"
        return f"{kb:.1f} kb"
    except: return kb_str


def inh_badge(inh):
    colors = {
        'de_novo': ('#e74c3c', 'white'), 'de_novo?': ('#e67e22', 'white'),
        'de_novo_mtDNA': ('#e74c3c', 'white'),
        'paternal': ('#3498db', 'white'), 'maternal': ('#9b59b6', 'white'),
        'biparental': ('#95a5a6', 'white'), 'maternal_shift': ('#f39c12', 'white'),
        'absent_in_mother_homopl': ('#bdc3c7', '#555'),
        'absent_in_mother?': ('#bdc3c7', '#555'),
    }
    bg, fg = colors.get(inh, ('#ecf0f1', '#333'))
    label = inh.replace('_', ' ')
    return f'<span style="background:{bg};color:{fg};padding:2px 8px;border-radius:10px;font-size:.78em;font-weight:600;white-space:nowrap">{label}</span>'


def score_bar(score, max_score=15):
    try: s = int(float(score))
    except: return ''
    pct = min(100, int(s / max_score * 100))
    if s >= 10: color = '#e74c3c'
    elif s >= 7: color = '#e67e22'
    elif s >= 4: color = '#f1c40f'
    else: color = '#27ae60'
    return (f'<div style="display:flex;align-items:center;gap:6px">'
            f'<div style="flex:1;height:8px;background:#ecf0f1;border-radius:4px;overflow:hidden">'
            f'<div style="width:{pct}%;height:100%;background:{color};border-radius:4px"></div></div>'
            f'<span style="font-weight:700;font-size:.85em;min-width:20px">{s}</span></div>')


def read_sheet(wb, name):
    ws = wb[name]
    rows = []
    for row in ws.iter_rows(values_only=True):
        rows.append([str(v) if v is not None else '' for v in row])
    return rows


def genes_html(gene_str, disease_str='', pli_str=''):
    if not gene_str or gene_str == '-':
        return '<span style="color:#aaa">-</span>'
    ds = set(g.strip() for g in disease_str.split(';')) if disease_str and disease_str != '-' else set()
    hi = set(g.strip() for g in pli_str.split(';')) if pli_str and pli_str != '-' else set()
    genes = [g.strip() for g in gene_str.split(';')]
    parts = []
    shown = 0
    for g in genes:
        if g in ds:
            parts.insert(0, f'<span style="color:#c0392b;font-weight:700" title="Disease gene">{g}</span>')
            shown += 1
        elif g in hi:
            parts.insert(min(len(ds), len(parts)), f'<span style="color:#d35400;font-weight:600" title="High pLI">{g}</span>')
            shown += 1
        elif shown < 5:
            parts.append(g)
            shown += 1
    if len(genes) > shown:
        parts.append(f'<i style="color:#999">+{len(genes)-shown}</i>')
    return ', '.join(parts)


# ---------------------------------------------------------------------------
# Section builders
# ---------------------------------------------------------------------------
def build_sv_section(rows):
    if len(rows) <= 1:
        return '<p style="color:#999;padding:16px">SV データなし</p>'
    header = rows[0]
    ci = {h: i for i, h in enumerate(header)}
    html = []
    for row in rows[1:]:
        rank = row[ci['Rank']]
        inh = row[ci['Inheritance']]
        svtype = row[ci['SV_Type']]
        chrom = row[ci['Chrom']]
        start = row[ci['Start']]
        end = row[ci['End']]
        size = row[ci['Size_bp']]
        callers = row[ci['Callers']]
        n_callers = row[ci['Caller_Count']]
        filt = row[ci['Filter']]
        gene_str = row[ci['Genes']]
        disease = row[ci.get('Disease_Genes', 0)] if 'Disease_Genes' in ci else ''
        pli = row[ci.get('High_pLI_Genes', 0)] if 'High_pLI_Genes' in ci else ''
        syndrome = row[ci.get('Known_Syndrome', 0)] if 'Known_Syndrome' in ci else ''
        score = row[ci['Priority_Score']]
        evidence = row[ci['Evidence']]

        type_color = '#e74c3c' if svtype in ('DEL',) else '#3498db' if svtype in ('DUP',) else '#8e44ad' if svtype in ('INV',) else '#27ae60'
        links = browser_links(chrom, start, end)

        row_bg = '#fef5f5' if 'de_novo' in inh else ''
        border_color = type_color

        caller_badges = ''.join(
            f'<span style="background:#eaf2f8;color:#2c3e50;padding:1px 6px;border-radius:8px;font-size:.72em;margin:1px">{c.strip()}</span>'
            for c in callers.split(',')
        )

        syndrome_html = ''
        if syndrome and syndrome != '-':
            syndrome_html = f'<div style="margin-top:4px"><span style="background:#f9e79f;color:#7d6608;padding:2px 8px;border-radius:8px;font-size:.75em;font-weight:600">{syndrome}</span></div>'

        html.append(f'''<div class="sv-row" data-inh="{inh}" data-type="{svtype}" style="background:{row_bg};border-left:4px solid {border_color};padding:12px 16px;margin-bottom:6px;border-radius:0 8px 8px 0">
  <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:12px;flex-wrap:wrap">
    <div style="flex:1;min-width:200px">
      <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap">
        <span style="background:{type_color};color:white;padding:2px 10px;border-radius:10px;font-size:.8em;font-weight:700">{svtype}</span>
        {inh_badge(inh)}
        <span style="font-size:.78em;color:#666">{fmt_size(size)}</span>
        <span style="font-size:.75em;color:#888">#{rank}</span>
      </div>
      <div style="margin-top:4px">{links}</div>
      {syndrome_html}
    </div>
    <div style="min-width:120px">{score_bar(score)}</div>
  </div>
  <div style="margin-top:6px;display:flex;gap:20px;flex-wrap:wrap;font-size:.82em">
    <div><span style="color:#888">Callers:</span> {caller_badges}</div>
    <div><span style="color:#888">Filter:</span> <span style="color:{'#27ae60' if filt=='PASS' else '#e67e22'};font-weight:600">{filt}</span></div>
  </div>
  <div style="margin-top:4px;font-size:.8em"><span style="color:#888">Genes:</span> <span class="gene-list">{genes_html(gene_str, disease, pli)}</span></div>
  <div style="margin-top:3px;font-size:.75em;color:#888">{evidence}</div>
</div>''')
    return '\n'.join(html)


def build_cnv_section(rows):
    if len(rows) <= 1:
        return '<p style="color:#999;padding:16px">CNV データなし</p>'
    header = rows[0]
    ci = {h: i for i, h in enumerate(header)}
    html = []
    for row in rows[1:]:
        inh = row[ci['Inheritance']]
        cnv_type = row[ci['CNV_Type']]
        chrom = row[ci['Chrom']]
        start = row[ci['Start']]
        end = row[ci['End']]
        size_kb = row[ci['Size_kb']]
        log2_p = row[ci['Log2_Proband']]
        log2_f = row[ci['Log2_Father']]
        log2_m = row[ci['Log2_Mother']]
        cn = row[ci['CN_Proband']]
        probes = row[ci['Probes']]
        gene_str = row[ci['Genes']]
        disease = row[ci.get('Disease_Genes', 0)] if 'Disease_Genes' in ci else ''
        pli = row[ci.get('High_pLI_Genes', 0)] if 'High_pLI_Genes' in ci else ''
        syndrome = row[ci.get('Known_Syndrome', 0)] if 'Known_Syndrome' in ci else ''
        score = row[ci['Priority_Score']]
        evidence = row[ci['Evidence']]

        type_color = '#e74c3c' if cnv_type == 'DEL' else '#3498db'
        links = browser_links(chrom, start, end)
        row_bg = '#fef5f5' if 'de_novo' in inh else ''

        syndrome_html = ''
        if syndrome and syndrome != '-':
            syndrome_html = f'<span style="background:#f9e79f;color:#7d6608;padding:2px 8px;border-radius:8px;font-size:.75em;font-weight:600;margin-left:6px">{syndrome}</span>'

        html.append(f'''<div class="cnv-row" data-inh="{inh}" data-type="{cnv_type}" style="background:{row_bg};border-left:4px solid {type_color};padding:12px 16px;margin-bottom:6px;border-radius:0 8px 8px 0">
  <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:12px;flex-wrap:wrap">
    <div style="flex:1;min-width:200px">
      <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap">
        <span style="background:{type_color};color:white;padding:2px 10px;border-radius:10px;font-size:.8em;font-weight:700">{cnv_type}</span>
        <span style="font-weight:700;font-size:.9em">CN={cn}</span>
        {inh_badge(inh)}
        <span style="font-size:.78em;color:#666">{fmt_kb(size_kb)}</span>
        {syndrome_html}
      </div>
      <div style="margin-top:4px">{links}</div>
    </div>
    <div style="min-width:120px">{score_bar(score)}</div>
  </div>
  <div style="margin-top:6px;display:grid;grid-template-columns:repeat(auto-fit,minmax(110px,1fr));gap:6px;font-size:.8em">
    <div style="background:#f8f9fa;padding:4px 8px;border-radius:4px"><span style="color:#888">log2 P:</span> <strong>{log2_p}</strong></div>
    <div style="background:#f8f9fa;padding:4px 8px;border-radius:4px"><span style="color:#888">log2 Fa:</span> {log2_f}</div>
    <div style="background:#f8f9fa;padding:4px 8px;border-radius:4px"><span style="color:#888">log2 Mo:</span> {log2_m}</div>
    <div style="background:#f8f9fa;padding:4px 8px;border-radius:4px"><span style="color:#888">Probes:</span> {probes}</div>
  </div>
  <div style="margin-top:4px;font-size:.8em"><span style="color:#888">Genes:</span> <span class="gene-list">{genes_html(gene_str, disease, pli)}</span></div>
  <div style="margin-top:3px;font-size:.75em;color:#888">{evidence}</div>
</div>''')
    return '\n'.join(html)


def build_repeat_section(rows):
    if len(rows) <= 1:
        return '<p style="color:#999;padding:16px">Repeat データなし</p>'
    header = rows[0]
    ci = {h: i for i, h in enumerate(header)}
    html_rows = []
    for row in rows[1:]:
        status = row[ci['Proband_Status']]
        de_novo = row[ci['De_Novo']]
        if status == 'PATHOGENIC':
            bg = '#fadbd8'
        elif status == 'PRE-MUTATION':
            bg = '#fef9e7'
        elif status == 'Intermediate':
            bg = '#fef9e7'
        elif status == 'LowDepth' or status == 'Unknown_locus':
            bg = '#f8f9fa'
        else:
            bg = ''
        status_color = '#e74c3c' if status == 'PATHOGENIC' else '#e67e22' if status == 'PRE-MUTATION' else '#f39c12' if status == 'Intermediate' else '#27ae60' if status == 'Normal' else '#95a5a6'
        html_rows.append(f'''<tr style="background:{bg}">
  <td style="font-weight:600">{row[ci['Gene']]}</td>
  <td style="font-size:.82em">{row[ci['Disease']]}</td>
  <td style="font-family:monospace;font-size:.85em">{row[ci['Repeat_Unit']]}</td>
  <td style="font-weight:700;font-family:monospace">{row[ci['Proband_Alleles']]}</td>
  <td style="font-family:monospace;font-size:.85em">{row[ci['Father_Alleles']]}</td>
  <td style="font-family:monospace;font-size:.85em">{row[ci['Mother_Alleles']]}</td>
  <td style="text-align:center">{row[ci['Normal_Max']]}</td>
  <td style="text-align:center">{row[ci['Pathogenic_Threshold']]}</td>
  <td><span style="color:{status_color};font-weight:700;font-size:.85em">{status}</span></td>
  <td style="text-align:center">{de_novo if de_novo == 'YES' else '<span style="color:#ccc">-</span>'}</td>
</tr>''')
    return f'''<table class="data-table">
<thead><tr><th>Gene</th><th>Disease</th><th>Unit</th><th>Proband</th><th>Father</th><th>Mother</th><th>Normal Max</th><th>Path. Thr.</th><th>Status</th><th>De Novo</th></tr></thead>
<tbody>{''.join(html_rows)}</tbody></table>'''


def build_mtdna_section(rows):
    if len(rows) <= 1:
        return '<p style="color:#999;padding:16px">mtDNA データなし</p>'
    header = rows[0]
    ci = {h: i for i, h in enumerate(header)}
    html_rows = []
    for row in rows[1:]:
        inh = row[ci['Inheritance']]
        mitomap = row[ci['MITOMAP_Disease']]
        score = row[ci['Priority_Score']]
        hetero = row[ci['Heteroplasmy']]
        af_p = row[ci['AF_Proband']]
        af_m = row[ci['AF_Mother']]
        af_f = row[ci['AF_Father']]
        pos = row[ci['Position']]
        ref = row[ci['Ref']]
        alt = row[ci['Alt']]

        if mitomap and mitomap != '-':
            bg = '#fadbd8'
        elif 'de_novo' in inh:
            bg = '#fef5f5'
        elif 'absent' in inh:
            bg = '#f8f9fa'
        else:
            bg = ''

        hetero_color = '#e74c3c' if hetero in ('High_heteroplasmy',) else '#e67e22' if hetero == 'Low_heteroplasmy' else '#27ae60' if hetero == 'Homoplasmic' else '#95a5a6'

        igv_link = igv_mtdna(pos)
        html_rows.append(f'''<tr style="background:{bg}">
  <td style="font-family:monospace;font-weight:600"><a href="{igv_link}" target="_blank" style="color:#333;text-decoration:none" title="IGVで開く">{pos}</a> <a href="{igv_link}" target="_blank" style="font-size:.68em;color:#e67e22;text-decoration:none;border:1px solid #e67e22;padding:0px 4px;border-radius:6px" title="IGVで開く">IGV</a></td>
  <td style="font-family:monospace">{ref}&gt;{alt}</td>
  <td>{inh_badge(inh)}</td>
  <td style="font-family:monospace;font-weight:600">{af_p}</td>
  <td style="font-family:monospace;font-size:.85em">{af_m}</td>
  <td style="font-family:monospace;font-size:.85em">{af_f}</td>
  <td><span style="color:{hetero_color};font-weight:600;font-size:.82em">{hetero.replace("_"," ")}</span></td>
  <td style="font-size:.82em">{mitomap if mitomap and mitomap != "-" else '<span style="color:#ccc">-</span>'}</td>
  <td>{score_bar(score)}</td>
</tr>''')
    return f'''<table class="data-table">
<thead><tr><th>Pos</th><th>Change</th><th>Inheritance</th><th>AF Proband</th><th>AF Mother</th><th>AF Father</th><th>Heteroplasmy</th><th>MITOMAP</th><th>Score</th></tr></thead>
<tbody>{''.join(html_rows)}</tbody></table>'''


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description='SV/CNV/Repeat/Mosaic/mtDNA HTML report')
    ap.add_argument('--xlsx', required=True, help='unified_pathogenic_report.xlsx path')
    ap.add_argument('--output', required=True, help='Output HTML path')
    ap.add_argument('--family-id', default='FAM001')
    args = ap.parse_args()

    wb = openpyxl.load_workbook(args.xlsx)

    sv_priority = read_sheet(wb, 'SV_Priority')
    sv_all = read_sheet(wb, 'SV_All')
    cnv_priority = read_sheet(wb, 'CNV_Priority')
    cnv_all = read_sheet(wb, 'CNV_All')
    repeat = read_sheet(wb, 'Repeat_Expansion')
    mtdna = read_sheet(wb, 'mtDNA')

    # Stats
    n_sv = len(sv_all) - 1 if len(sv_all) > 1 else 0
    n_sv_denovo = sum(1 for r in sv_all[1:] if 'de_novo' in r[1] and '?' not in r[1]) if n_sv > 0 else 0
    n_sv_priority = len(sv_priority) - 1 if len(sv_priority) > 1 else 0
    n_cnv = len(cnv_all) - 1 if len(cnv_all) > 1 else 0
    n_cnv_denovo = sum(1 for r in cnv_all[1:] if 'de_novo' in r[1]) if n_cnv > 0 else 0
    n_cnv_priority = len(cnv_priority) - 1 if len(cnv_priority) > 1 else 0
    n_repeat = len(repeat) - 1 if len(repeat) > 1 else 0
    n_repeat_path = sum(1 for r in repeat[1:] if r[9] in ('PATHOGENIC', 'PRE-MUTATION')) if n_repeat > 0 else 0
    n_mtdna = len(mtdna) - 1 if len(mtdna) > 1 else 0
    n_mtdna_mitomap = sum(1 for r in mtdna[1:] if r[9] != '-' and r[9] != '') if n_mtdna > 0 else 0

    # Overview from sheet
    overview = read_sheet(wb, 'Overview')
    trio_info = ''
    for row in overview:
        if 'トリオ構成' in str(row[0]):
            trio_info = row[1]

    now = datetime.now().strftime('%Y-%m-%d %H:%M')

    sv_priority_html = build_sv_section(sv_priority)
    sv_all_html = build_sv_section(sv_all)
    cnv_priority_html = build_cnv_section(cnv_priority)
    cnv_all_html = build_cnv_section(cnv_all)
    repeat_html = build_repeat_section(repeat)
    mtdna_html = build_mtdna_section(mtdna)

    html = f'''<!DOCTYPE html>
<html lang="ja"><head><meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1.0">
<title>SV/CNV/Repeat/mtDNA 統合レポート — {args.family_id}</title>
<style>
* {{ box-sizing:border-box; margin:0; padding:0; }}
body {{ font-family:'Segoe UI',-apple-system,sans-serif; background:#f0f2f5; color:#333; }}
.header {{ background:linear-gradient(135deg,#1a5276,#2e86c1); color:white; padding:28px 40px; }}
.header h1 {{ font-size:1.7em; margin-bottom:6px; }}
.header .meta {{ opacity:.85; font-size:.88em; }}
.nav {{ background:#1a3c5e; padding:6px 40px; display:flex; gap:0; overflow-x:auto; }}
.nav a {{ color:rgba(255,255,255,.7); text-decoration:none; padding:8px 18px; font-size:.88em;
          border-bottom:3px solid transparent; transition:all .2s; white-space:nowrap; }}
.nav a:hover {{ color:white; background:rgba(255,255,255,.08); }}
.nav a.active {{ color:white; border-bottom-color:#3498db; background:rgba(255,255,255,.06); }}
.content {{ max-width:1400px; margin:0 auto; padding:20px 30px; }}
.metric-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(140px,1fr)); gap:10px; margin-bottom:24px; }}
.metric {{ text-align:center; padding:16px 12px; background:white; border-radius:10px;
           box-shadow:0 1px 4px rgba(0,0,0,.06); }}
.metric .value {{ font-size:1.6em; font-weight:800; }}
.metric .value.alert {{ color:#e74c3c; }}
.metric .value.safe {{ color:#27ae60; }}
.metric .value.info {{ color:#2980b9; }}
.metric .label {{ font-size:.78em; color:#888; margin-top:4px; }}
.section {{ display:none; }}
.section.active {{ display:block; }}
.card {{ background:white; border-radius:12px; box-shadow:0 2px 8px rgba(0,0,0,.06);
         overflow:hidden; margin-bottom:20px; }}
.card-head {{ padding:14px 20px; font-weight:700; font-size:1.05em; border-bottom:1px solid #eee;
              display:flex; align-items:center; gap:10px; }}
.card-body {{ padding:16px 20px; }}
.badge {{ display:inline-block; padding:2px 10px; border-radius:12px; font-size:.78em;
          color:white; font-weight:600; }}
.badge-red {{ background:#e74c3c; }} .badge-blue {{ background:#3498db; }}
.badge-green {{ background:#27ae60; }} .badge-purple {{ background:#8e44ad; }}
.badge-orange {{ background:#e67e22; }} .badge-teal {{ background:#1abc9c; }}
.fbar {{ display:flex; gap:6px; flex-wrap:wrap; margin-bottom:12px; }}
.fbtn {{ padding:5px 14px; border:1px solid #ddd; border-radius:16px; background:white;
         cursor:pointer; font-size:.82em; transition:all .15s; }}
.fbtn:hover {{ background:#f0f0f0; }}
.fbtn.on {{ background:#2980b9; color:white; border-color:#2980b9; }}
.data-table {{ width:100%; border-collapse:collapse; font-size:.84em; }}
.data-table th {{ background:#f0f4f8; padding:8px 10px; text-align:left; font-weight:600;
                  white-space:nowrap; position:sticky; top:0; }}
.data-table td {{ padding:7px 10px; border-bottom:1px solid #f0f0f0; }}
.data-table tbody tr:hover {{ background:#fafafa; }}
.gene-list {{ font-size:.82em; }}
.guide {{ background:white; border-radius:12px; box-shadow:0 2px 8px rgba(0,0,0,.06);
          padding:24px 28px; margin-bottom:24px; }}
.guide h3 {{ color:#1a5276; font-size:.95em; margin:16px 0 6px; border-bottom:1px solid #eee; padding-bottom:4px; }}
.guide h3:first-child {{ margin-top:0; }}
.guide p, .guide li {{ font-size:.86em; line-height:1.7; }}
.guide ul {{ margin:6px 0 10px 20px; }}
.guide table {{ font-size:.82em; margin:8px 0; }}
.guide table th {{ font-size:.8em; padding:6px 10px; }}
.guide table td {{ padding:5px 10px; }}
.footer {{ text-align:center; padding:24px; color:#aaa; font-size:.78em; }}
.color-dot {{ display:inline-block; width:12px; height:12px; border-radius:50%;
              vertical-align:middle; margin-right:4px; }}
@media(max-width:768px) {{
  .header,.content {{ padding-left:16px; padding-right:16px; }}
  .nav {{ padding:4px 8px; }}
  .metric-grid {{ grid-template-columns:repeat(2,1fr); }}
}}
</style></head><body>

<div class="header">
  <h1>SV/CNV/Repeat/Mosaic/mtDNA 統合解析レポート</h1>
  <div class="meta">{args.family_id} &mdash; {trio_info} &mdash; GRCh38 &mdash; {now}</div>
</div>

<div class="nav">
  <a href="#" class="active" onclick="showSec('overview',this);return false">Overview</a>
  <a href="#" onclick="showSec('sv',this);return false">SV ({n_sv})</a>
  <a href="#" onclick="showSec('cnv',this);return false">CNV ({n_cnv})</a>
  <a href="#" onclick="showSec('repeat',this);return false">Repeat ({n_repeat})</a>
  <a href="#" onclick="showSec('mtdna',this);return false">mtDNA ({n_mtdna})</a>
  <a href="#" onclick="showSec('guide',this);return false">見方ガイド</a>
</div>

<div class="content">

<!-- =============== OVERVIEW =============== -->
<div class="section active" id="sec-overview">

<div class="metric-grid">
  <div class="metric"><div class="value alert">{n_sv_denovo}</div><div class="label">SV de novo</div></div>
  <div class="metric"><div class="value alert">{n_cnv_denovo}</div><div class="label">CNV de novo</div></div>
  <div class="metric"><div class="value info">{n_sv}</div><div class="label">SV total</div></div>
  <div class="metric"><div class="value info">{n_cnv}</div><div class="label">CNV total</div></div>
  <div class="metric"><div class="value {'alert' if n_repeat_path > 0 else 'safe'}">{n_repeat_path}</div><div class="label">Repeat expanded</div></div>
  <div class="metric"><div class="value {'alert' if n_mtdna_mitomap > 0 else 'safe'}">{n_mtdna_mitomap}</div><div class="label">mtDNA MITOMAP</div></div>
  <div class="metric"><div class="value info">{n_sv_priority}</div><div class="label">SV priority</div></div>
  <div class="metric"><div class="value info">{n_cnv_priority}</div><div class="label">CNV priority</div></div>
</div>

<div class="card">
  <div class="card-head">解析パイプライン概要</div>
  <div class="card-body">
  <table class="data-table">
  <thead><tr><th>解析</th><th>ツール</th><th>検出数</th><th>De Novo</th><th>優先候補</th><th>状態</th></tr></thead>
  <tbody>
  <tr><td><strong>SV (構造変異)</strong></td><td>Manta + Delly + Smoove → SURVIVOR</td><td>{n_sv}</td><td style="font-weight:700;color:#e74c3c">{n_sv_denovo}</td><td>{n_sv_priority}</td><td><span class="badge badge-green">完了</span></td></tr>
  <tr><td><strong>CNV (コピー数変異)</strong></td><td>CNVkit (WGS) + GATK gCNV</td><td>{n_cnv}</td><td style="font-weight:700;color:#e74c3c">{n_cnv_denovo}</td><td>{n_cnv_priority}</td><td><span class="badge badge-green">完了</span></td></tr>
  <tr><td><strong>Repeat Expansion</strong></td><td>ExpansionHunter v5</td><td>{n_repeat} loci</td><td>-</td><td>{n_repeat_path}</td><td><span class="badge badge-green">完了</span></td></tr>
  <tr><td><strong>Mosaic</strong></td><td>Mutect2 (tumor-only)</td><td>0</td><td>-</td><td>-</td><td><span class="badge badge-orange">要VCF</span></td></tr>
  <tr><td><strong>mtDNA</strong></td><td>bcftools + MITOMAP + MitoTIP</td><td>{n_mtdna}</td><td>-</td><td>{n_mtdna_mitomap}</td><td><span class="badge badge-green">完了</span></td></tr>
  </tbody></table>
  </div>
</div>

<div class="card">
  <div class="card-head">優先度スコアリング基準 <span class="badge badge-blue">SV/CNV共通</span></div>
  <div class="card-body">
  <table class="data-table">
  <thead><tr><th>条件</th><th>スコア</th><th>理由</th></tr></thead>
  <tbody>
  <tr><td><strong>De novo (高信頼)</strong></td><td style="font-weight:700;color:#e74c3c">+5</td><td>両親に見られず、PASS or 2+callersで信頼性が高い</td></tr>
  <tr><td>High pLI遺伝子 overlap (pLI &gt; 0.9)</td><td style="font-weight:700;color:#e67e22">+3</td><td>LoF不耐性遺伝子（ハプロ不全で疾患を起こしやすい）</td></tr>
  <tr><td>既知病原性CNV領域</td><td style="font-weight:700;color:#e67e22">+3</td><td>22q11.2 del, 15q11-13, 7q11.23 等</td></tr>
  <tr><td>既知疾患遺伝子 overlap</td><td>+2</td><td>OMIM登録の疾患原因遺伝子</td></tr>
  <tr><td>2+ caller support</td><td>+2</td><td>複数ツールで検出 → 偽陽性リスク低</td></tr>
  <tr><td>PASS filter</td><td>+2</td><td>品質フィルタ通過</td></tr>
  <tr><td>DEL type</td><td>+1</td><td>欠失は機能喪失に直結しやすい</td></tr>
  <tr><td>サイズ &gt; 10kb</td><td>+1</td><td>大きいSV/CNVは臨床的意義が高い傾向</td></tr>
  </tbody></table>
  </div>
</div>
</div>

<!-- =============== SV =============== -->
<div class="section" id="sec-sv">
<div class="card">
  <div class="card-head">構造変異 (SV) — 優先候補 <span class="badge badge-red">{n_sv_priority}</span></div>
  <div class="card-body">
  <p style="font-size:.84em;color:#666;margin-bottom:12px">Manta, Delly, Smooveの3ツールで検出し、座標重複でマージ後、両親との比較でde novoを同定。遺伝子アノテーション（ENSEMBL）とgnomAD constraint (pLI, LOEUF)でランキング。</p>
  <div class="fbar">
    <button class="fbtn on" onclick="filterRows('sec-sv','sv-row','all',this)">All ({n_sv_priority})</button>
    <button class="fbtn" onclick="filterRows('sec-sv','sv-row','de_novo',this)">De Novo</button>
    <button class="fbtn" onclick="filterRows('sec-sv','sv-row','DEL',this)">DEL</button>
    <button class="fbtn" onclick="filterRows('sec-sv','sv-row','DUP',this)">DUP</button>
    <button class="fbtn" onclick="filterRows('sec-sv','sv-row','INV',this)">INV</button>
    <button class="fbtn" onclick="filterRows('sec-sv','sv-row','INS',this)">INS</button>
  </div>
  {sv_priority_html}
  </div>
</div>
</div>

<!-- =============== CNV =============== -->
<div class="section" id="sec-cnv">
<div class="card">
  <div class="card-head">コピー数変異 (CNV) — 全件 <span class="badge badge-blue">{n_cnv}</span></div>
  <div class="card-body">
  <p style="font-size:.84em;color:#666;margin-bottom:12px">CNVkit WGSモード（PoN参照, drop-outliers=4）でlog2比を算出。|log2|&gt;0.3 かつ probes&ge;3 かつ &ge;1kbを異常セグメントとし、両親のlog2比較でde novoを判定。</p>
  <div class="fbar">
    <button class="fbtn on" onclick="filterRows('sec-cnv','cnv-row','all',this)">All ({n_cnv})</button>
    <button class="fbtn" onclick="filterRows('sec-cnv','cnv-row','de_novo',this)">De Novo</button>
    <button class="fbtn" onclick="filterRows('sec-cnv','cnv-row','DEL',this)">DEL</button>
    <button class="fbtn" onclick="filterRows('sec-cnv','cnv-row','DUP',this)">DUP</button>
  </div>
  {cnv_all_html}
  </div>
</div>
</div>

<!-- =============== REPEAT =============== -->
<div class="section" id="sec-repeat">
<div class="card">
  <div class="card-head">リピート伸長解析 <span class="badge badge-purple">{n_repeat} loci</span></div>
  <div class="card-body">
  <p style="font-size:.84em;color:#666;margin-bottom:12px">ExpansionHunter v5.0で31の既知病原性リピート遺伝子座を解析。各遺伝子座のリピート数をトリオ全員で比較し、正常上限・病原性閾値と照合。De novoの伸長がないか確認。</p>
  <div style="display:flex;gap:16px;flex-wrap:wrap;margin-bottom:12px;font-size:.82em">
    <div><span class="color-dot" style="background:#fadbd8"></span> PATHOGENIC</div>
    <div><span class="color-dot" style="background:#fef9e7"></span> PRE-MUTATION / Intermediate</div>
    <div><span class="color-dot" style="background:#f8f9fa"></span> LowDepth / Unknown</div>
    <div><span class="color-dot" style="background:white;border:1px solid #ddd"></span> Normal</div>
  </div>
  {repeat_html}
  </div>
</div>
</div>

<!-- =============== mtDNA =============== -->
<div class="section" id="sec-mtdna">
<div class="card">
  <div class="card-head">ミトコンドリアDNA解析 <span class="badge badge-teal">{n_mtdna}</span></div>
  <div class="card-body">
  <p style="font-size:.84em;color:#666;margin-bottom:12px">bcftools callでmtDNAバリアントを検出し、MITOMAP・MitoTIP・PON-mt-tRNAでアノテーション。母系遺伝パターンを確認し、heteroplasmy (AF)の変動を評価。</p>
  <div style="display:flex;gap:16px;flex-wrap:wrap;margin-bottom:12px;font-size:.82em">
    <div><span class="color-dot" style="background:#fadbd8"></span> MITOMAP hit</div>
    <div><span class="color-dot" style="background:#fef5f5"></span> De novo mtDNA</div>
    <div><span class="color-dot" style="background:#f8f9fa"></span> Absent in mother</div>
  </div>
  {mtdna_html}
  </div>
</div>
</div>

<!-- =============== GUIDE =============== -->
<div class="section" id="sec-guide">
<div class="guide">
<h3>1. レポート概要</h3>
<p>本レポートは、WGS Trioデータに対してSV（構造変異）、CNV（コピー数変異）、リピート伸長、モザイク変異、ミトコンドリアDNA変異の5種類の解析結果を統合的に表示します。各タブに解析種別ごとの結果がまとめられており、優先度スコアでランキングされています。</p>

<h3>2. 各解析の説明</h3>
<table class="data-table">
<thead><tr><th>解析</th><th>対象</th><th>ツール</th><th>臨床的意義</th></tr></thead>
<tbody>
<tr><td><strong>SV (構造変異)</strong></td><td>50bp以上の欠失・重複・逆位・転座・挿入</td><td>Manta + Delly + Smoove → SURVIVOR merge</td><td>大きなゲノム再構成による遺伝子破壊。Exome解析では検出困難なため、WGSの重要な付加価値。</td></tr>
<tr><td><strong>CNV (コピー数変異)</strong></td><td>リードデプスに基づくコピー数の増減</td><td>CNVkit (WGS, PoN参照)</td><td>遺伝子のハプロ不全や量的効果。微小欠失/重複症候群の原因。</td></tr>
<tr><td><strong>Repeat Expansion</strong></td><td>タンデムリピートの異常伸長</td><td>ExpansionHunter v5</td><td>Huntington病、SCA、ALS/FTD、Fragile X等のリピート病。SNV/SVでは検出不可。</td></tr>
<tr><td><strong>Mosaic</strong></td><td>体細胞モザイク変異 (VAF 5-40%)</td><td>Mutect2 (tumor-only mode)</td><td>発生過程で生じた体細胞変異。低頻度のため通常のジェノタイピングでは検出困難。</td></tr>
<tr><td><strong>mtDNA</strong></td><td>ミトコンドリアゲノム変異</td><td>bcftools + MITOMAP annotation</td><td>母系遺伝のミトコンドリア病（MELAS, MERRF, LHON等）。ヘテロプラスミーの定量評価。</td></tr>
</tbody></table>

<h3>3. 色とバッジの意味</h3>
<table class="data-table">
<thead><tr><th>表示</th><th>意味</th><th>アクション</th></tr></thead>
<tbody>
<tr><td><span style="background:#e74c3c;color:white;padding:2px 8px;border-radius:10px;font-size:.8em">de novo</span></td><td>両親に見られない新規変異</td><td><strong>最優先で確認</strong>。疾患原因の可能性が最も高い。</td></tr>
<tr><td><span style="background:#e67e22;color:white;padding:2px 8px;border-radius:10px;font-size:.8em">de novo?</span></td><td>1 callerのみ/non-PASSのde novo</td><td>偽陽性の可能性あり。IGVで目視確認を推奨。</td></tr>
<tr><td style="border-left:4px solid #e74c3c;padding-left:8px">赤ボーダー (DEL)</td><td>欠失型変異</td><td>遺伝子の機能喪失に直結。pLI &gt; 0.9遺伝子では特に注意。</td></tr>
<tr><td style="border-left:4px solid #3498db;padding-left:8px">青ボーダー (DUP)</td><td>重複型変異</td><td>量的効果や遺伝子融合の可能性。</td></tr>
<tr><td style="border-left:4px solid #8e44ad;padding-left:8px">紫ボーダー (INV)</td><td>逆位型変異</td><td>ブレークポイントが遺伝子を分断する場合に病原性。</td></tr>
<tr><td><span style="color:#c0392b;font-weight:700">赤字遺伝子名</span></td><td>既知疾患遺伝子（OMIM登録）</td><td>表現型との照合が必要。</td></tr>
<tr><td><span style="color:#d35400;font-weight:600">橙字遺伝子名</span></td><td>High pLI遺伝子 (pLI &gt; 0.9)</td><td>LoF不耐性。ヘテロ欠失で疾患リスク。</td></tr>
<tr><td><span style="background:#f9e79f;color:#7d6608;padding:2px 8px;border-radius:8px;font-size:.8em">症候群名</span></td><td>既知の微小欠失/重複症候群領域との重複</td><td>臨床表現型と一致するか確認。</td></tr>
</tbody></table>

<h3>4. 優先度スコアの読み方</h3>
<p>各SV/CNVに0〜15+のスコアが付与されます。スコアバーの色は信頼度を示します:</p>
<ul>
  <li><span style="color:#e74c3c;font-weight:700">赤 (10+)</span>: 複数の強いエビデンス。最優先で臨床評価。</li>
  <li><span style="color:#e67e22;font-weight:700">橙 (7-9)</span>: 中程度のエビデンス。確認推奨。</li>
  <li><span style="color:#f1c40f;font-weight:700">黄 (4-6)</span>: 一部のエビデンス。表現型との照合で判断。</li>
  <li><span style="color:#27ae60;font-weight:700">緑 (0-3)</span>: 低優先度。多くは良性の多型。</li>
</ul>

<h3>5. 臨床的解釈の手順</h3>
<ol style="margin:6px 0 10px 20px;font-size:.86em;line-height:1.8">
  <li><strong>De novo SV/CNV</strong>を優先的に確認（赤バッジ・赤背景）</li>
  <li>既知<strong>症候群領域</strong>（黄色バッジ）との重複を確認</li>
  <li><strong>疾患遺伝子</strong>（赤字）や<strong>High pLI遺伝子</strong>（橙字）への影響を評価</li>
  <li>複数callerで検出されたSVを優先（偽陽性リスクが低い）</li>
  <li>リピート伸長は<strong>PATHOGENIC/PRE-MUTATION</strong>がないか確認</li>
  <li>mtDNAは<strong>MITOMAP登録</strong>変異と<strong>ヘテロプラスミー</strong>変動を確認</li>
  <li>UCSCリンクで周辺ゲノム構造を確認（セグメンタル重複やリピート領域）</li>
  <li><strong><span style="color:#e67e22">IGV</span>ボタン</strong>をクリックしてBAMを目視確認し、アーティファクトを除外</li>
</ol>

<h3>6. IGVリンクの使い方</h3>
<p>各バリアントの座標横にある <span style="font-size:.8em;color:#e67e22;border:1px solid #e67e22;padding:1px 5px;border-radius:8px">IGV</span> ボタンをクリックすると、ローカルで起動中のIGVに直接ジャンプします。</p>
<ul>
  <li><strong>事前準備</strong>: IGVを起動し、<code>View &gt; Preferences &gt; Advanced &gt; Enable port</code> で <strong>ポート 60151</strong> を有効化</li>
  <li>BAMファイル（Proband, Father, Mother）を事前にIGVにロードしておく</li>
  <li>IGVが起動していない場合、ボタンをクリックしても接続エラーになります（ブラウザのポップアップブロッカーが反応する場合あり）</li>
  <li><strong>UCSC</strong>リンク（座標表示部分）はゲノムブラウザで周辺構造を確認するために使用</li>
</ul>

<h3>7. 注意事項</h3>
<ul>
  <li>本データは1%サンプルデータ（WESレベルのカバレッジ）のため、SV/CNV検出数は全ゲノムシーケンスの場合と異なる可能性があります。</li>
  <li>大きなINV (&gt;10Mb) で1 callerのみの場合は偽陽性の可能性が高いです。</li>
  <li>IGH/IGK/IGL遺伝子座（免疫グロブリン領域）のCNVは正常な体細胞再構成の結果であることが多く、通常は病原性ではありません。</li>
  <li>chrXの大きな欠失は男性の場合ヘミ接合（正常）であり、偽陽性ではありません。</li>
  <li>全てのde novo候補は、表現型との照合と必要に応じてaCGH/MLPAでの確認を推奨します。</li>
</ul>
</div>
</div>

</div><!-- /content -->

<div class="footer">
  Manta 1.6.0 &bull; Delly 0.8.3 &bull; Smoove 0.2.8 &bull; SURVIVOR 1.0.7 &bull;
  CNVkit 0.9.12 &bull; ExpansionHunter 5.0 &bull; Mutect2 &bull;
  ENSEMBL genes &bull; gnomAD v4.1 constraint &bull; MITOMAP
</div>

<script>
function showSec(id,el) {{
  document.querySelectorAll('.section').forEach(s => s.classList.remove('active'));
  document.getElementById('sec-'+id).classList.add('active');
  document.querySelectorAll('.nav a').forEach(a => a.classList.remove('active'));
  el.classList.add('active');
}}
function filterRows(secId,cls,val,btn) {{
  var sec = document.getElementById(secId);
  sec.querySelectorAll('.'+cls).forEach(function(r) {{
    if(val==='all') {{ r.style.display=''; return; }}
    var inh = r.getAttribute('data-inh') || '';
    var tp = r.getAttribute('data-type') || '';
    r.style.display = (inh.indexOf(val)>=0 || tp===val) ? '' : 'none';
  }});
  btn.parentElement.querySelectorAll('.fbtn').forEach(b => b.classList.remove('on'));
  btn.classList.add('on');
}}
</script>
</body></html>'''

    outpath = Path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    with open(outpath, 'w') as f:
        f.write(html)
    print(f"Report: {outpath} ({outpath.stat().st_size // 1024} KB)", file=sys.stderr)


if __name__ == '__main__':
    main()
