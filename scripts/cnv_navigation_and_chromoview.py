#!/usr/bin/env python3
"""
cnv_navigation_and_chromoview.py

Adds two tabs to the integrated clinical report:

  1. CNV_Navigation — workflow guide for navigating the 10+ CNV-related tabs.
     Step-by-step recommended filtering order with row counts, decision rules,
     and "what to look at next" pointers.

  2. ChromoView — whole-genome chromosome ideogram with CNV calls overlaid.
     Each chromosome is drawn as a Giemsa-banded rectangle. CNV calls from
     CNV_Tier (incl. Terminal_CNV_Check Coverage_Anomaly rows) are drawn as
     position-tagged colored markers below (DEL) and above (DUP) each
     chromosome line. Color encodes Priority (P1 red, P2 orange, P3 yellow,
     P4 gray). The figure is also saved as PNG/PDF under cnv/chromoview/.

Usage:
    python3 cnv_navigation_and_chromoview.py <output_dir> <sample> [--xlsx PATH]
"""

import os
import sys
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.collections import PatchCollection

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.drawing.image import Image as XlImage


# Giemsa stain colors (UCSC convention)
GIEMSA = {
    'gneg':    '#FFFFFF',
    'gpos25':  '#D9D9D9',
    'gpos50':  '#A6A6A6',
    'gpos75':  '#737373',
    'gpos100': '#000000',
    'acen':    '#C0392B',
    'gvar':    '#E1BEE7',
    'stalk':   '#7F8C8D',
}

PRIORITY_COLOR = {
    'P1_Pathogenic':       '#922B21',
    'P2_LikelyPathogenic': '#E67E22',
    'P3_VUS':              '#F1C40F',
    'P4_LikelyBenign':     '#95A5A6',
}

# CNV-related tabs and what they contain. Used by the CNV_Navigation builder.
CNV_TAB_GUIDE = [
    {
        'step': 1,
        'tab': 'Terminal_CNV_Check',
        'role': '染色体末端の caller 盲点を mosdepth で補完',
        'when': 'まず最初に確認 — RD callers が見逃す terminal CNV (1p36, 4p16.3 / WHS, 5p / Cri-du-chat, 10p15, 11q23 / Jacobsen, 17p13.3 / Miller-Dieker, 22q13 / Phelan-McDermid 等)',
        'filter': '|log2| > 0.3 (~±23%), CN推定値で評価',
        'next': 'flagged 行は FISH / SNP-array / 親 karyotype 確認 → CNV_Tier に Coverage_Anomaly 行として既出',
    },
    {
        'step': 2,
        'tab': 'CNV_Tier',
        'role': 'メインエントリ — Tier1/2/3 + Priority(P1-P4) で評価済',
        'when': '臨床的優先度の俯瞰',
        'filter': 'Tier1+P1_Pathogenic → Tier1+P2_LikelyPathogenic → Tier1+P3_VUS の順で精査。Tier3+P4_LikelyBenign は除外可',
        'next': 'Pop_MatchTier_Best=Coverage-only-NoMatch → 真に novel な候補 (DB 走査済だが carrier 0)。Sex_Aware_Status と Interpretation_Note 参照',
    },
    {
        'step': 3,
        'tab': 'CNV_HI3_Critical',
        'role': 'haploinsufficient critical (HI=3) 遺伝子に hit する CNV のみ抽出',
        'when': 'Tier1 確認後の高純度サブセット',
        'filter': 'HI=3 (ClinGen Dosage Sensitivity Score) AND DEL',
        'next': 'GATAD2B, PKD1 等の dose-sensitive 遺伝子は ACMG Pathogenic に近い',
    },
    {
        'step': 4,
        'tab': 'AR+CNV',
        'role': 'AR 遺伝子で SNV+CNV のコンパウンドヘテロ候補',
        'when': '常染色体劣性疾患を疑う場合',
        'filter': '同一遺伝子で rare SNV (P/LP) + CNV (DEL) の二打',
        'next': 'IGV で両 allele の breakpoint と SNV の cis/trans 確認',
    },
    {
        'step': 5,
        'tab': 'SV_Tier',
        'role': 'Manta+Delly+Smoove からの SV (translocation/inversion/INS)',
        'when': 'バランス型再構成、複雑 SV を疑う場合',
        'filter': '2-caller agreement + size > 50bp + rare',
        'next': 'AnnotSV_*_(manta|delly|smoove) 各タブで raw call を IGV 確認',
    },
    {
        'step': 6,
        'tab': 'CNV Ensemble',
        'role': '5-caller (gCNV/ClinCNV/ExomeDepth/CNVkit/XHMM) ensemble の全件',
        'when': 'CNV_Tier に上がってこない RD-CNV を漏れなく確認したい場合',
        'filter': '生のまま — gnomAD/ToMMo AF, ENCODE blacklist 列で手動絞り込み',
        'next': 'Tier1/Tier3 分類前の raw view',
    },
    {
        'step': 7,
        'tab': 'CNV_PASS',
        'role': 'BlacklistFilter=PASS のみ通過した CNV',
        'when': '迅速確認',
        'filter': 'ENCODE blacklist 等の人工的領域を除外済',
        'next': 'CNV_Tier の filter 前段',
    },
    {
        'step': 8,
        'tab': 'ClassifyCNV',
        'role': 'ACMG/ClinGen 2019 ガイドラインによる pathogenicity スコアリング',
        'when': 'ACMG class / score の詳細根拠を確認したい時',
        'filter': 'Total score / 1A-B / 2A-L / 3 / 4A-O / 5A-H ごとのサブスコア',
        'next': 'CNV_Tier の ACMG_class / ACMG_score 列のソース',
    },
    {
        'step': 9,
        'tab': 'AnnotSV_*_manta / _delly / _smoove',
        'role': 'caller ごとの raw SV annotation (AnnotSV v3.4)',
        'when': 'breakpoint レベルの IGV 確認、共通 / 単独 caller 検証',
        'filter': 'caller ごとに座標オーバーラップ確認',
        'next': '3 caller 共通 = 高信頼、単独 = 要 IGV',
    },
    {
        'step': 10,
        'tab': 'AnnotSV_merged_sv_survivor',
        'role': 'SURVIVOR で merge した SV (consensus 座標)',
        'when': 'SV の最終 consensus を見る時',
        'filter': 'SUPP (support count), SUPP_VEC (caller vector)',
        'next': 'Manta+Delly+Smoove の重複領域を統合',
    },
    {
        'step': 11,
        'tab': 'ChromoView',
        'role': '全染色体イデオグラム + CNV 位置オーバーレイ',
        'when': '俯瞰、症例カンファ用、家系説明用',
        'filter': '視覚で hot-spot 染色体を一目で把握',
        'next': 'クリック箇所を CNV_Tier の該当行で詳細確認',
    },
]


HFILL = PatternFill(start_color='305496', end_color='305496', fill_type='solid')
HFONT = Font(name='Calibri', size=11, bold=True, color='FFFFFF')
SECTION_FILL = PatternFill(start_color='8EA9DB', end_color='8EA9DB', fill_type='solid')
SECTION_FONT = Font(name='Calibri', size=11, bold=True, color='FFFFFF')
TITLE_FONT = Font(name='Calibri', size=14, bold=True, color='1F4E79')
THIN = Side(border_style='thin', color='BFBFBF')
BORDER = Border(top=THIN, bottom=THIN, left=THIN, right=THIN)


def _safe_remove(wb, name):
    if name in wb.sheetnames:
        del wb[name]


# ─────────────────────────────────────────────────────────────────────────────
# Cytoband loading
# ─────────────────────────────────────────────────────────────────────────────

def load_cytoband(output_dir):
    candidates = [
        os.path.join(output_dir, 'cnv', 'ensemble', 'cytoBand_hg38.txt'),
        os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     'data', 'cytoBand_hg38.txt'),
    ]
    for p in candidates:
        if os.path.exists(p):
            bands = {}
            with open(p) as f:
                for line in f:
                    parts = line.rstrip('\n').split('\t')
                    if len(parts) < 5:
                        continue
                    chrom, start, end, name, stain = parts[0], int(parts[1]), int(parts[2]), parts[3], parts[4]
                    bands.setdefault(chrom, []).append((start, end, name, stain))
            return bands
    return {}


# ─────────────────────────────────────────────────────────────────────────────
# CNV row collection from Excel
# ─────────────────────────────────────────────────────────────────────────────

def collect_cnvs_from_xlsx(xlsx_path):
    wb = openpyxl.load_workbook(xlsx_path, read_only=True)
    out = []
    if 'CNV_Tier' not in wb.sheetnames:
        return out
    ws = wb['CNV_Tier']
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return out
    hdr = list(rows[0])
    idx = {h: i for i, h in enumerate(hdr) if h}
    for r in rows[1:]:
        try:
            chrom = str(r[idx['Chrom']]) if 'Chrom' in idx else ''
            start = int(r[idx['Start']]) if r[idx['Start']] not in (None, '') else 0
            end = int(r[idx['End']]) if r[idx['End']] not in (None, '') else 0
            tier = str(r[idx['Tier']]) if 'Tier' in idx else ''
            priority = str(r[idx['Priority']]) if 'Priority' in idx else ''
            sv = str(r[idx['SV_type']]) if 'SV_type' in idx else ''
            source = str(r[idx['Source']]) if 'Source' in idx else ''
            gene = str(r[idx['Gene']]) if 'Gene' in idx else ''
            reason = str(r[idx['Priority_Reason']]) if 'Priority_Reason' in idx else ''
            out.append({
                'chrom': chrom, 'start': start, 'end': end,
                'tier': tier, 'priority': priority, 'sv_type': sv,
                'source': source, 'gene': gene[:60], 'reason': reason[:80],
            })
        except (KeyError, TypeError, ValueError):
            continue
    return out


def count_per_tab(xlsx_path):
    wb = openpyxl.load_workbook(xlsx_path, read_only=True)
    counts = {}
    for sn in wb.sheetnames:
        ws = wb[sn]
        n = ws.max_row - 1 if ws.max_row else 0
        counts[sn] = max(0, n)
    return counts


# ─────────────────────────────────────────────────────────────────────────────
# CNV_Navigation builder
# ─────────────────────────────────────────────────────────────────────────────

def build_cnv_navigation(wb, sample, counts):
    _safe_remove(wb, 'CNV_Navigation')
    # Insert just before CNV_Tier so it's the first thing in the CNV section
    insert_idx = wb.sheetnames.index('CNV_Tier') if 'CNV_Tier' in wb.sheetnames else None
    ws = wb.create_sheet('CNV_Navigation', index=insert_idx)

    r = 1
    ws.cell(r, 1, value=f'CNV Analysis Workflow Navigation — {sample}').font = TITLE_FONT
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=6)
    r += 1
    ws.cell(r, 1, value='10+ ある CNV/SV 関連タブをどの順で開けばよいかのガイド。'
                        'Step 順に上から下へたどると効率よく絞り込めます。').font = Font(italic=True, color='808080')
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=6)
    r += 2

    headers = ['Step', 'Tab', 'Rows', '役割', '使う場面 / Filter', '次に見るべき場所']
    for ci, h in enumerate(headers, 1):
        c = ws.cell(r, ci, value=h)
        c.font = HFONT; c.fill = HFILL
        c.alignment = Alignment(wrap_text=True, vertical='center')
    r += 1

    for entry in CNV_TAB_GUIDE:
        # Resolve tab name (may have wildcard for AnnotSV_* tabs)
        tab_label = entry['tab']
        if '*' in tab_label:
            row_count = sum(v for k, v in counts.items()
                            if k.startswith('AnnotSV_') and not k.endswith('_survivor'))
            row_count_str = f'{row_count} (Σ AnnotSV per-tool)'
        else:
            row_count = counts.get(tab_label, '-')
            row_count_str = str(row_count)
        cells = [
            str(entry['step']),
            tab_label,
            row_count_str,
            entry['role'],
            f'When: {entry["when"]}\nFilter: {entry["filter"]}',
            entry['next'],
        ]
        for ci, v in enumerate(cells, 1):
            cell = ws.cell(r, ci, value=v)
            cell.alignment = Alignment(wrap_text=True, vertical='top')
            cell.border = BORDER
            if ci == 1:  # step number
                cell.font = Font(bold=True, color='305496', size=12)
                cell.alignment = Alignment(horizontal='center', vertical='center')
            elif ci == 2:  # tab name — make it bold
                cell.font = Font(bold=True)
        ws.row_dimensions[r].height = 64
        r += 1

    # ─── Decision tree (text) ───
    r += 1
    ws.cell(r, 1, value='決定木 (Quick Decision Tree)').font = SECTION_FONT
    ws.cell(r, 1).fill = SECTION_FILL
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=6)
    r += 1

    decision_tree = [
        '① 染色体末端 (terminal) を疑う臨床所見 (顔貌異常, IDD, 成長障害) がある',
        '   → Terminal_CNV_Check の |log2|>0.3 行を最優先',
        '   → 該当 Known_Syndrome 列に WHS / Cri-du-chat / Miller-Dieker 等の予測あり',
        '',
        '② 既知の遺伝性疾患の家族歴 / 表現型限定',
        '   → Panel_* (11 disease panels) で関連遺伝子に絞ってから CNV_Tier 確認',
        '',
        '③ De novo / sporadic 発症で原因不明',
        '   → CNV_Tier (Tier1+P1/P2) → CNV_HI3_Critical → AR+CNV',
        '   → 何も出なければ CNV Ensemble の Tier3 でも Pop_AF_Max=0 を再評価',
        '',
        '④ バランス型再構成 (translocation, inversion) を疑う',
        '   → SV_Tier → AnnotSV_*_(manta|delly|smoove) — breakpoint を IGV',
        '',
        '⑤ 全体俯瞰 / 症例カンファ用',
        '   → ChromoView (染色体ごと CNV マップ)',
    ]
    for line in decision_tree:
        font = Font(bold=True, color='305496') if line.startswith(('①','②','③','④','⑤')) else Font(name='Calibri', size=10)
        ws.cell(r, 1, value=line).font = font
        ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=6)
        r += 1

    # ─── Color legend ───
    r += 1
    ws.cell(r, 1, value='色凡例 (Tier / Priority)').font = SECTION_FONT
    ws.cell(r, 1).fill = SECTION_FILL
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=6)
    r += 1
    legend_rows = [
        ('Tier1', 'C0392B', 'FFFFFF', '高優先 — Pathogenic / Likely Pathogenic / VUS のうち rare + multi-caller'),
        ('Tier2', 'E67E22', 'FFFFFF', '中優先 — 1-caller のみ or 中等度 evidence'),
        ('Tier3', 'F4D03F', '000000', '低優先 — common / blacklist / single-gene only'),
        ('P1_Pathogenic',       'C0392B', 'FFFFFF', 'ACMG 5 / 既知 syndrome 一致 / dosage-sensitive gene'),
        ('P2_LikelyPathogenic', 'E67E22', 'FFFFFF', 'OMIM morbid + multi-caller + rare'),
        ('P3_VUS',              'F1C40F', '000000', 'novel/rare, evidence 不足'),
        ('P4_LikelyBenign',     '95A5A6', 'FFFFFF', 'common in DB or blacklisted'),
    ]
    for label, fg, fc, desc in legend_rows:
        c1 = ws.cell(r, 1, value=label)
        c1.fill = PatternFill(start_color=fg, end_color=fg, fill_type='solid')
        c1.font = Font(bold=True, color=fc)
        c1.alignment = Alignment(horizontal='center')
        c2 = ws.cell(r, 2, value=desc)
        ws.merge_cells(start_row=r, start_column=2, end_row=r, end_column=6)
        c2.alignment = Alignment(wrap_text=True, vertical='center')
        ws.row_dimensions[r].height = 22
        r += 1

    # Column widths
    widths = [6, 28, 14, 32, 50, 50]
    for ci, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(ci)].width = w
    ws.freeze_panes = 'A4'


# ─────────────────────────────────────────────────────────────────────────────
# ChromoView ideogram
# ─────────────────────────────────────────────────────────────────────────────

CHROM_ORDER = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
CHROM_LENGTHS_GRCH38 = {
    'chr1': 248_956_422, 'chr2': 242_193_529, 'chr3': 198_295_559,
    'chr4': 190_214_555, 'chr5': 181_538_259, 'chr6': 170_805_979,
    'chr7': 159_345_973, 'chr8': 145_138_636, 'chr9': 138_394_717,
    'chr10': 133_797_422, 'chr11': 135_086_622, 'chr12': 133_275_309,
    'chr13': 114_364_328, 'chr14': 107_043_718, 'chr15': 101_991_189,
    'chr16': 90_338_345, 'chr17': 83_257_441, 'chr18': 80_373_285,
    'chr19': 58_617_616, 'chr20': 64_444_167, 'chr21': 46_709_983,
    'chr22': 50_818_468, 'chrX': 156_040_895, 'chrY': 57_227_415,
}


def _chromoview_priority_color(priority):
    return PRIORITY_COLOR.get(priority, '#34495E')


def render_chromoview(cytoband, cnvs, output_png, output_pdf, sample,
                      figsize=(14, 12)):
    fig, ax = plt.subplots(figsize=figsize, dpi=120)

    bar_height = 0.6
    spacing = 1.0
    label_x = -8_000_000

    chrom_y = {c: i * spacing for i, c in enumerate(reversed(CHROM_ORDER))}

    # Draw cytoband stripes
    for chrom in CHROM_ORDER:
        y = chrom_y[chrom]
        bands = cytoband.get(chrom, [])
        chr_len = CHROM_LENGTHS_GRCH38.get(chrom, 0)
        if not bands and chr_len > 0:
            ax.add_patch(Rectangle((0, y - bar_height/2), chr_len, bar_height,
                                   facecolor='#D9D9D9', edgecolor='#666',
                                   linewidth=0.6))
        for start, end, name, stain in bands:
            color = GIEMSA.get(stain, '#D9D9D9')
            ax.add_patch(Rectangle((start, y - bar_height/2),
                                   end - start, bar_height,
                                   facecolor=color, edgecolor='#888',
                                   linewidth=0.3))
        ax.text(label_x, y, chrom.replace('chr', ''),
                ha='right', va='center', fontsize=9, fontweight='bold')

    # Plot CNV markers
    for cnv in cnvs:
        chrom = cnv['chrom']
        if chrom not in chrom_y:
            continue
        y = chrom_y[chrom]
        midpoint = (cnv['start'] + cnv['end']) / 2
        size = cnv['end'] - cnv['start']
        color = _chromoview_priority_color(cnv['priority'])

        if cnv['sv_type'] == 'DUP':
            offset = bar_height/2 + 0.05
            marker = '^'
        else:
            offset = -(bar_height/2 + 0.05)
            marker = 'v'

        # Marker size: scale by log10(size_bp), capped
        msize = 30 + min(8 * (max(1, size) ** 0.3) / 5, 90)

        # Highlight Coverage_Anomaly findings with star marker + larger size
        if cnv['source'] == 'Coverage_Anomaly':
            marker = '*'
            msize = 250
            ax.scatter(midpoint, y + offset * 1.3, marker=marker, s=msize,
                       facecolor=color, edgecolor='black', linewidth=0.8,
                       zorder=4)
        else:
            ax.scatter(midpoint, y + offset, marker=marker, s=msize,
                       facecolor=color, edgecolor='black', linewidth=0.4,
                       alpha=0.85, zorder=3)

        # Draw extent line for large CNVs (>100 kb)
        if size > 100_000:
            ax.plot([cnv['start'], cnv['end']], [y + offset, y + offset],
                    color=color, linewidth=1.5, alpha=0.6, zorder=2)

    ax.set_xlim(label_x - 2_000_000, max(CHROM_LENGTHS_GRCH38.values()) + 5_000_000)
    ax.set_ylim(-0.6, len(CHROM_ORDER) * spacing + 0.4)
    ax.set_xlabel('Position (bp)')
    ax.set_yticks([])
    for spine in ('top', 'right', 'left'):
        ax.spines[spine].set_visible(False)

    ax.set_title(f'ChromoView — {sample}\n'
                 'CNV positions overlaid on Giemsa-banded ideogram '
                 '(▼ DEL below, ▲ DUP above, ★ Coverage_Anomaly / terminal)',
                 fontsize=11, pad=14)

    # Legend
    from matplotlib.lines import Line2D
    legend_handles = [
        Line2D([0], [0], marker='v', color='w', markerfacecolor=PRIORITY_COLOR['P1_Pathogenic'],
               markersize=10, markeredgecolor='black', label='P1 Pathogenic (DEL)'),
        Line2D([0], [0], marker='^', color='w', markerfacecolor=PRIORITY_COLOR['P1_Pathogenic'],
               markersize=10, markeredgecolor='black', label='P1 Pathogenic (DUP)'),
        Line2D([0], [0], marker='v', color='w', markerfacecolor=PRIORITY_COLOR['P2_LikelyPathogenic'],
               markersize=9, markeredgecolor='black', label='P2 Likely-P (DEL)'),
        Line2D([0], [0], marker='v', color='w', markerfacecolor=PRIORITY_COLOR['P3_VUS'],
               markersize=8, markeredgecolor='black', label='P3 VUS'),
        Line2D([0], [0], marker='v', color='w', markerfacecolor=PRIORITY_COLOR['P4_LikelyBenign'],
               markersize=7, markeredgecolor='black', label='P4 Likely-B'),
        Line2D([0], [0], marker='*', color='w', markerfacecolor='#922B21',
               markersize=14, markeredgecolor='black', label='Coverage_Anomaly (terminal)'),
    ]
    ax.legend(handles=legend_handles, loc='lower right', fontsize=8,
              framealpha=0.9, ncol=2)

    plt.tight_layout()
    plt.savefig(output_png, dpi=150, bbox_inches='tight')
    plt.savefig(output_pdf, bbox_inches='tight')
    plt.close(fig)


def build_chromoview_sheet(wb, sample, png_path, cnvs):
    _safe_remove(wb, 'ChromoView')
    insert_idx = None
    for anchor in ('Terminal_CNV_Check', 'CNV_Tier'):
        if anchor in wb.sheetnames:
            insert_idx = wb.sheetnames.index(anchor) + 1
            break
    ws = wb.create_sheet('ChromoView', index=insert_idx)

    r = 1
    ws.cell(r, 1, value=f'ChromoView — {sample} (whole-genome CNV ideogram)').font = TITLE_FONT
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=10)
    r += 1
    ws.cell(r, 1, value='Each chromosome is drawn with Giemsa banding. CNV calls from CNV_Tier '
                        '(incl. Terminal_CNV_Check Coverage_Anomaly rows) are overlaid: '
                        '▼ below = DEL, ▲ above = DUP, ★ = Terminal/Coverage_Anomaly. '
                        'Color encodes Priority (P1 dark red → P4 grey).').font = Font(italic=True, color='808080')
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=10)
    r += 2

    # Embed image
    if os.path.exists(png_path):
        try:
            img = XlImage(png_path)
            # Scale image so it fits roughly within Excel's preview width
            img.width = 1100
            img.height = int(img.height * (1100 / img.width if img.width else 1))
            anchor = f'A{r}'
            ws.add_image(img, anchor)
        except Exception as e:
            ws.cell(r, 1, value=f'[Image embed failed: {e}]')

    # Per-chromosome summary table below the image
    r_summary = r + 35  # leave room for the embedded image (~35 rows tall)
    ws.cell(r_summary, 1, value='Per-chromosome CNV summary').font = SECTION_FONT
    ws.cell(r_summary, 1).fill = SECTION_FILL
    ws.merge_cells(start_row=r_summary, start_column=1, end_row=r_summary, end_column=10)
    r_summary += 1
    sum_headers = ['Chrom', 'Total CNVs', 'Tier1', 'Tier2', 'Tier3',
                   'P1+P2 (Pathogenic)', 'Coverage_Anomaly',
                   'DEL', 'DUP', 'Top finding']
    for ci, h in enumerate(sum_headers, 1):
        c = ws.cell(r_summary, ci, value=h)
        c.font = HFONT; c.fill = HFILL
    r_summary += 1
    by_chrom = {}
    for cnv in cnvs:
        by_chrom.setdefault(cnv['chrom'], []).append(cnv)
    for chrom in CHROM_ORDER:
        events = by_chrom.get(chrom, [])
        if not events:
            continue
        n_t1 = sum(1 for e in events if e['tier'] == 'Tier1')
        n_t2 = sum(1 for e in events if e['tier'] == 'Tier2')
        n_t3 = sum(1 for e in events if e['tier'] == 'Tier3')
        n_path = sum(1 for e in events if e['priority'] in ('P1_Pathogenic', 'P2_LikelyPathogenic'))
        n_anom = sum(1 for e in events if e['source'] == 'Coverage_Anomaly')
        n_del = sum(1 for e in events if e['sv_type'] == 'DEL')
        n_dup = sum(1 for e in events if e['sv_type'] == 'DUP')
        # Top finding = highest-priority event's reason
        priority_rank = {'P1_Pathogenic': 0, 'P2_LikelyPathogenic': 1, 'P3_VUS': 2, 'P4_LikelyBenign': 3}
        top = sorted(events, key=lambda e: priority_rank.get(e['priority'], 9))[0]
        top_label = f'{top["sv_type"]} {top["start"]}-{top["end"]} ({top["reason"]})'
        cells = [chrom, len(events), n_t1, n_t2, n_t3, n_path, n_anom, n_del, n_dup, top_label]
        for ci, v in enumerate(cells, 1):
            c = ws.cell(r_summary, ci, value=v)
            if ci == 1:
                c.font = Font(bold=True)
            if ci == 7 and n_anom > 0:
                c.font = Font(bold=True, color='C0392B')
        r_summary += 1

    widths = [10, 12, 8, 8, 8, 18, 18, 8, 8, 60]
    for ci, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(ci)].width = w


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def run(output_dir, sample, xlsx_path=None):
    if xlsx_path is None:
        xlsx_path = os.path.join(output_dir, 'integrated_report',
                                 f'{sample}_integrated_clinical_report.xlsx')
    if not os.path.exists(xlsx_path):
        print(f'  [warn] Excel not found: {xlsx_path}', file=sys.stderr)
        return

    cytoband = load_cytoband(output_dir)
    cnvs = collect_cnvs_from_xlsx(xlsx_path)
    counts = count_per_tab(xlsx_path)

    print(f'CNV navigation + ChromoView — {sample}')
    print(f'  cytobands chromosomes: {len(cytoband)}')
    print(f'  CNV_Tier rows: {len(cnvs)}')

    # Render PNG
    chromoview_dir = os.path.join(output_dir, 'cnv', 'chromoview')
    os.makedirs(chromoview_dir, exist_ok=True)
    png_path = os.path.join(chromoview_dir, f'{sample}_chromoview.png')
    pdf_path = os.path.join(chromoview_dir, f'{sample}_chromoview.pdf')
    render_chromoview(cytoband, cnvs, png_path, pdf_path, sample)
    print(f'  saved: {png_path}')
    print(f'  saved: {pdf_path}')

    wb = openpyxl.load_workbook(xlsx_path)
    build_cnv_navigation(wb, sample, counts)
    build_chromoview_sheet(wb, sample, png_path, cnvs)
    wb.save(xlsx_path)
    print(f'  Excel updated: {xlsx_path} (+CNV_Navigation, +ChromoView)')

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
