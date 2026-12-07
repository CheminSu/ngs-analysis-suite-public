#!/usr/bin/env python3
"""
unify_clinical_master.py — 統合臨床マスターExcel生成

入力:
  --integrated   integrated_clinical_report.xlsx (Singleton, ~50シート、ACMG中心)
  --pathogenic   unified_pathogenic_report.xlsx  (Trio比較, 9シート、継承重視)
  --output       出力先 *.xlsx

出力 (clinical_master.xlsx):
  00_Clinical_Summary  — 主要所見トップ層 + 推奨アクション
  01_Decision_Matrix   — 各所見タイプの判断早見表
  10_SNV_AD            — 常染色体優性候補 (LoF/Missense/ClinVar P/LP)
  11_SNV_AR            — 常染色体劣性 (CompHet, ホモ接合, ToMMo稀少)
  12_SNV_XL            — X連鎖
  20_CNV_Master        — Singleton CNV_Tier + Trio CNV_Priority (Artifact Risk付き)
  21_SV_Master         — SV候補 (BP層, gene disrupt + frequency)
  30_mtDNA             — heteroplasmy + MITOMAP + 継承パターン
  40_Repeat            — リピート伸長 (ExpansionHunter)
  50_Exomiser          — HPO表現型優先順位
  90_Glossary          — 臨床用語/カラム解説
  91_Methods           — 解析手法と DBバージョン
  92_INDEX             — シート目録

設計方針:
  - 両レポートのカラム名を canonical 形に揃える (Chrom/Start/End, Gene, Inheritance, Tier)
  - Tier色分け: Tier1/P_LP/de_novo=赤, Tier2/MEDIUM/inherited=橙, Tier3/Benign=緑
  - 各シート冒頭に1-2行の「読み方」コメント (italic + grey)
  - Clinical_Summary は実カウントベース、ハードコードしない
"""

import argparse
import os
import sys
from collections import defaultdict
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


# ── Clinical color palette ──
HFONT = Font(bold=True, color='FFFFFF', size=10)
HFILL = PatternFill(start_color='1A2742', end_color='1A2742', fill_type='solid')
SUBHEADER_FONT = Font(bold=True, size=11, color='1A2742')
COMMENT_FONT = Font(italic=True, size=9, color='666666')
COMMENT_FILL = PatternFill(start_color='F4F6F7', end_color='F4F6F7', fill_type='solid')
THIN_BORDER = Border(bottom=Side(style='thin', color='E0E0E0'))

TIER_PALETTE = {
    # tier_label : (fill_hex, font_color, bold)
    'CRITICAL':    ('C0392B', 'FFFFFF', True),
    'HIGH':        ('F5B041', 'FFFFFF', True),
    'MEDIUM':      ('FCF3CF', '6E2C00', False),
    'LOW':         ('D4EFDF', '145A32', False),
    'Tier1':       ('C0392B', 'FFFFFF', True),
    'Tier2':       ('E67E22', 'FFFFFF', True),
    'Tier3':       ('F4D03F', '7D6608', False),
    'P1_Pathogenic':       ('C0392B', 'FFFFFF', True),
    'P2_LikelyPathogenic': ('E67E22', 'FFFFFF', True),
    'P3_VUS':              ('F4D03F', '7D6608', False),
    'P4_LikelyBenign':     ('D4EFDF', '145A32', False),
    'P5_Benign':           ('D4EFDF', '145A32', False),
    'de_novo':     ('C0392B', 'FFFFFF', True),
    'inherited':   ('F5B041', 'FFFFFF', False),
    'WARN':        ('F5B041', 'FFFFFF', True),
    'MISSING':     ('FCF3CF', '6E2C00', False),
    'INFO':        ('D6EAF8', '1F4E79', False),
}


def style_header(ws, headers, row=1):
    for j, h in enumerate(headers, 1):
        c = ws.cell(row=row, column=j, value=h)
        c.font = HFONT; c.fill = HFILL
        c.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)


def style_tier_cell(cell):
    val = str(cell.value or '')
    if val in TIER_PALETTE:
        bg, fg, bold = TIER_PALETTE[val]
        cell.fill = PatternFill(start_color=bg, end_color=bg, fill_type='solid')
        cell.font = Font(color=fg, bold=bold, size=10)


def write_comment(ws, row, ncols, text):
    """Write an italic grey commentary row spanning ncols columns."""
    ws.cell(row=row, column=1, value=text).font = COMMENT_FONT
    ws.cell(row=row, column=1).fill = COMMENT_FILL
    if ncols > 1:
        ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=ncols)


def autosize(ws, max_cols=None, sample_rows=80, max_width=60):
    if max_cols is None:
        max_cols = ws.max_column
    for j in range(1, max_cols + 1):
        col = get_column_letter(j)
        width = 12
        for r in range(1, min(ws.max_row, sample_rows) + 1):
            v = ws.cell(row=r, column=j).value
            if v is not None:
                width = max(width, min(len(str(v)) + 2, max_width))
        ws.column_dimensions[col].width = width


def read_sheet(wb, name):
    """Yield (header_list, list[dict]) from an openpyxl workbook sheet, or (None, [])."""
    if wb is None or name not in wb.sheetnames:
        return None, []
    ws = wb[name]
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return None, []
    headers = [str(h) if h is not None else f'col_{i}' for i, h in enumerate(rows[0])]
    data = []
    for r in rows[1:]:
        d = {h: r[i] if i < len(r) else None for i, h in enumerate(headers)}
        data.append(d)
    return headers, data


def detect_trio_state(pathogenic_wb):
    """Inspect the Overview sheet to detect whether the pathogenic report was
    actually run as a real trio or as singleton-with-NA-parents.

    Returns (is_real_trio: bool, trio_label: str).
    """
    if pathogenic_wb is None:
        return False, 'Singleton (pathogenic report なし)'
    if 'Overview' not in pathogenic_wb.sheetnames:
        return False, 'Overview sheet missing'
    ws = pathogenic_wb['Overview']
    text = ' '.join(str(v) for r in ws.iter_rows(values_only=True) for v in r if v is not None)
    # Look for the typical "proband / father / mother" string
    has_na_parent = ('NA (father)' in text or 'NA (mother)' in text or 'NA(father)' in text or 'NA(mother)' in text)
    has_trio = 'トリオ構成' in text or 'trio' in text.lower()
    if has_na_parent:
        return False, 'parents=NA (singleton-only run; "de_novo" labels untrustworthy)'
    if has_trio:
        return True, 'real trio (parents present)'
    return False, 'unknown (no trio header detected)'


# ──────────────────────────────────────────────────────────────────────
# Sheet builders
# ──────────────────────────────────────────────────────────────────────

def build_clinical_summary(wb_out, integrated_wb, pathogenic_wb, sample_name, is_real_trio, trio_label):
    ws = wb_out.create_sheet('00_Clinical_Summary')
    ws.sheet_properties.tabColor = 'C0392B'

    # Title
    ws.cell(row=1, column=1, value=f'臨床マスターレポート — {sample_name}').font = Font(size=14, bold=True, color='1A2742')
    ws.merge_cells('A1:F1')
    ws.cell(row=2, column=1, value=f'統合元: integrated_clinical_report.xlsx + unified_pathogenic_report.xlsx').font = COMMENT_FONT
    ws.merge_cells('A2:F2')

    # Trio status banner
    banner = ws.cell(row=3, column=1, value=f'解析モード: {"Trio (両親あり)" if is_real_trio else "Singleton (両親なし)"} — {trio_label}')
    if is_real_trio:
        banner.fill = PatternFill(start_color='D4EFDF', end_color='D4EFDF', fill_type='solid')
        banner.font = Font(bold=True, color='145A32')
    else:
        banner.fill = PatternFill(start_color='F5B041', end_color='F5B041', fill_type='solid')
        banner.font = Font(bold=True, color='FFFFFF')
    ws.merge_cells('A3:F3')

    row = 5

    # Section 1: 所見カウント
    ws.cell(row=row, column=1, value='1. 主要所見の件数').font = SUBHEADER_FONT
    row += 1
    headers = ['カテゴリ', '件数', 'シート', '臨床的解釈', '推奨アクション']
    style_header(ws, headers, row)
    row += 1

    counts = []

    # SNV AD/AR/XL
    for label, sheet, interp, action in [
        ('AD候補 (LoF/Missense)',         'AD_Finder',       'pLI高遺伝子のLoF or LOEUF<0.35の制約遺伝子', '確認: ClinVar review/CADD/SpliceAI'),
        ('AR Comp Het',                    'AR_CompHet',      '同一遺伝子に2つ以上の稀少バリアント',         'Phasing確認 (WhatsHap), 親検体あればtrio化'),
        ('AR ホモ接合候補',                'AR_Finder',       'ToMMo/gnomADで観察ホモ < 期待値',             'Sanger/MLPA確認 + 表現型一致確認'),
        ('XL候補',                         'XL_Finder',       'X染色体LoF (男性=半接合, 女性=ヘテロ)',       '性別と表現型の一致確認'),
        ('LoF制約遺伝子 (LOEUF<0.35)',    'LoF_Constrained', '高機能喪失耐性の遺伝子のLoFは病的可能性大',  '優先確認候補'),
    ]:
        _, data = read_sheet(integrated_wb, sheet)
        n = len(data)
        if n > 0:
            counts.append((label, n, sheet, interp, action))

    # CNV/SV from singleton tier
    _, cnv_tier = read_sheet(integrated_wb, 'CNV_Tier')
    if cnv_tier:
        t1 = sum(1 for r in cnv_tier if str(r.get('Tier','')) == 'Tier1')
        t2 = sum(1 for r in cnv_tier if str(r.get('Tier','')) == 'Tier2')
        if t1: counts.append(('CNV Tier1 (rare+ACMG4/5)', t1, 'CNV_Tier', 'multi-caller一致 + rare + HI3/TS3 or ACMG4/5', '確認試験 (MLPA/array) 推奨'))
        if t2: counts.append(('CNV Tier2 (OMIM gene+rare)', t2, 'CNV_Tier', 'OMIM疾患遺伝子 + 稀少', 'IGV確認 + 表現型一致確認'))

    _, hi3 = read_sheet(integrated_wb, 'CNV_HI3_Critical')
    if hi3: counts.append(('CNV HI3_Critical', len(hi3), 'CNV_HI3_Critical', 'ClinGen Haploinsufficient=3 (高確度) 遺伝子のCNV', '報告候補 (要MLPA/array確認)'))

    # CNV/SV from trio pathogenic — only credible when real trio
    _, cnv_pri = read_sheet(pathogenic_wb, 'CNV_Priority')
    if cnv_pri and is_real_trio:
        denovo_cnv = sum(1 for r in cnv_pri if str(r.get('Inheritance', '')) == 'de_novo')
        if denovo_cnv: counts.append(('CNV de novo (Trio)', denovo_cnv, 'CNV_Priority', '父母に存在しない新規CNV', '最優先確認 — phenotype強一致なら報告'))
    elif cnv_pri:
        # Singleton-with-fake-trio: tag as artefact so the user is not misled
        counts.append(('CNV "de novo" (偽 — 親なし)', len(cnv_pri), 'CNV_Priority',
                       '⚠️ 親検体なしで全CNVが de_novo 誤判定. CNVkit baseline drift由来の腕レベル偽陽性',
                       '無視 — 真の trio化または ensemble singleton CNV (CNV_Master) を見る'))

    _, sv_pri = read_sheet(pathogenic_wb, 'SV_Priority')
    if sv_pri and is_real_trio:
        denovo_sv = sum(1 for r in sv_pri if str(r.get('Inheritance', '')) == 'de_novo')
        if denovo_sv: counts.append(('SV de novo (Trio)', denovo_sv, 'SV_Priority', '父母に存在しないSV', 'Manta/Delly一致で信頼性↑'))
    elif sv_pri:
        denovo_sv_n = sum(1 for r in sv_pri if str(r.get('Inheritance', '')) == 'de_novo')
        if denovo_sv_n:
            counts.append(('SV "de novo" (偽 — 親なし)', denovo_sv_n, 'SV_Priority',
                           '⚠️ 親検体なし. SV inheritance ラベルは信頼できない',
                           '無視 — SV_Master シートで Tier1/PASS+gene disrupt のみ評価'))

    # mtDNA
    _, mt_path = read_sheet(pathogenic_wb, 'mtDNA')
    if mt_path:
        path_mt = sum(1 for r in mt_path if str(r.get('MITOMAP_Status', '')).lower().startswith(('cfrm', 'reported')))
        if path_mt: counts.append(('mtDNA MITOMAP記載', path_mt, 'mtDNA', '既知病的 mtDNAバリアント', 'Heteroplasmy率と組織特異性確認'))

    # Repeat
    _, rpt = read_sheet(pathogenic_wb, 'Repeat_Expansion')
    if rpt:
        expanded = sum(1 for r in rpt if str(r.get('Proband_Status', '')) in ('Expanded', 'Pathogenic', 'Premutation'))
        if expanded: counts.append(('リピート伸長', expanded, 'Repeat_Expansion', 'STRanger pathogenic threshold超', 'Southern blot or長鎖シーケンス確認'))

    for cat, n, sheet, interp, action in counts:
        ws.cell(row=row, column=1, value=cat)
        c_n = ws.cell(row=row, column=2, value=n)
        c_n.alignment = Alignment(horizontal='right')
        if n >= 10:
            c_n.font = Font(bold=True, color='C0392B')
        ws.cell(row=row, column=3, value=sheet)
        ws.cell(row=row, column=4, value=interp)
        ws.cell(row=row, column=5, value=action)
        row += 1

    row += 2

    # Section 2: 推奨フロー
    ws.cell(row=row, column=1, value='2. 臨床判断フロー (推奨)').font = SUBHEADER_FONT
    row += 1
    flow = [
        ('Step 1', 'CNV_Tier=Tier1 / CNV_HI3_Critical / CNV de novo を確認', '症候性が明確な所見を最優先'),
        ('Step 2', 'Exomiser Top10 + AD/AR/XL_Finder を表現型と突き合わせ', 'HPO一致 + ClinVar P/LP がベストエビデンス'),
        ('Step 3', 'AR_CompHet → Phasing (trans確認) 必須', 'cisだと病原性ゼロ、転検体不可なら要メモ'),
        ('Step 4', 'CNV CRITICAL/HIGH artifact tier は別手法確認なしに報告しない', 'MLPA/arrayCGH/long-readで真偽判定'),
        ('Step 5', 'mtDNA heteroplasmy は組織依存 — 血液で低くても疾患組織で高い可能性', 'Muscle biopsy推奨ケースに注意'),
        ('Step 6', 'リピート伸長 PASS は ExpansionHunter単独では確定できない', 'PCR/長鎖シーケンス確認'),
    ]
    for label, what, why in flow:
        ws.cell(row=row, column=1, value=label).font = Font(bold=True)
        ws.cell(row=row, column=2, value=what)
        ws.cell(row=row, column=4, value=why).font = COMMENT_FONT
        row += 1

    row += 2

    # Section 3: アーティファクト警告
    ws.cell(row=row, column=1, value='3. アーティファクト・偽陽性の注意点').font = SUBHEADER_FONT
    row += 1
    warnings = [
        ('CNV CRITICAL tier', 'SegDup/HLA/blacklist領域 — short-read単独で判定困難'),
        ('CNV パラログ干渉', 'depth_ratio≈1だが MAPQ20<0.1 → 別領域からのリード流入で深度が水増し'),
        ('NAHRリカレント領域', '17q12 (HNF1B), 17q21.31 (KANSL1), 22q11.2 (DiGeorge) は MAPQ低下が必然 → 既知症候群なら本物の可能性高'),
        ('SV BND/INV', 'IMPRECISEはbreakpoint不確実 — 通常は除外し、PASS+PE+SR 一致のみ採用'),
        ('mtDNA homoplasmy AF<3%', 'NUMT (核ミトコンドリア配列) 由来のartifact可能性'),
    ]
    for what, detail in warnings:
        ws.cell(row=row, column=1, value=what).font = Font(bold=True)
        ws.cell(row=row, column=2, value=detail)
        ws.merge_cells(start_row=row, start_column=2, end_row=row, end_column=5)
        row += 1

    autosize(ws, max_cols=6)
    ws.column_dimensions['A'].width = 32
    ws.column_dimensions['B'].width = 48
    ws.column_dimensions['D'].width = 40
    ws.column_dimensions['E'].width = 36
    ws.freeze_panes = 'A6'


def build_decision_matrix(wb_out):
    ws = wb_out.create_sheet('01_Decision_Matrix')
    ws.sheet_properties.tabColor = 'E67E22'
    ws.cell(row=1, column=1, value='所見タイプ別 臨床判断早見表').font = Font(size=13, bold=True, color='1A2742')
    ws.merge_cells('A1:F1')
    write_comment(ws, 2, 6,
        '※ 同じ所見でも「単独で報告すべき」と「補強証拠が必要」を分けて評価する。'
        '報告前に必ず HPO一致 / 親検体 (trio) / 確認試験 を1つ以上満たすこと。')

    headers = ['カテゴリ', '所見タイプ', 'ベストエビデンス', '補強証拠', '禁忌/注意', '報告判断']
    style_header(ws, headers, 4)

    rows = [
        ('SNV', 'ClinVar P + ★★以上', 'gnomAD AF=0 + HPO一致', 'HGMD DM + REVEL>0.7', 'ClinVar単一submitterは要再評価', '報告 ⭐'),
        ('SNV', 'LoF in pLI≥0.9 / LOEUF<0.35', 'AD遺伝子 + 表現型一致', 'de novo (trio)', '高頻度LoF (ToMMo>0.001) は除外', '推奨報告 ✅'),
        ('SNV', 'AR CompHet (trans)', 'WhatsHap phasing確認', '両方稀少 + REVEL>0.5', 'cisは病原性ゼロ', '報告 ⭐ (phase確認後)'),
        ('SNV', 'Missense + AlphaMissense≥0.564', 'REVEL>0.7 + SpliceAI併用', 'PrimateAI/popEVE pathogenic', '単独では確定困難', 'VUS → 補強で報告検討'),
        ('SNV', 'SpliceAI≥0.5', 'MaxEntScan併用 + cDNA確認', 'In silico複数一致', '単一スコアでは過剰判定', 'RNA-seq推奨'),
        ('CNV', 'CNV_Tier=Tier1 + LOW Artifact', '3 caller一致 + 既知症候群', 'OMIM morbid + HPO一致', 'CRITICAL artifact は無視', '報告 ⭐'),
        ('CNV', 'CNV de novo (trio)', '父母BAMで欠失/重複なし', '3 caller一致', 'Mosaicism親があれば偽de novo', '報告 ⭐ (要confirm)'),
        ('CNV', 'NAHR領域 + 典型サイズ', 'MLPA/arrayCGH', 'breakpoint LCR内', 'サイズずれは部分欠失疑い', '報告 ✅'),
        ('CNV', 'SegDup/blacklist内', '長鎖シーケンス', 'paralog-specific assay', 'short-readで判定不可', '原則 報告しない ❌'),
        ('SV', 'PE+SR両方 + PASS + 既知症候群', 'Manta+Delly一致', 'IGV breakpoint clean', 'IMPRECISEは除外', '報告 ⭐'),
        ('mtDNA', 'MITOMAP Cfrm + heteroplasmy>10%', '組織特異性確認', 'haplogroup考慮', 'NUMT artifact', '報告 ✅'),
        ('Repeat', 'STRanger Pathogenic', 'PCR or長鎖シーケンス', 'phenotype一致', 'ExpansionHunter単独不可', '確認試験必須'),
    ]
    palette = {
        '報告 ⭐': ('C0392B', 'FFFFFF', True),
        '推奨報告 ✅': ('E67E22', 'FFFFFF', True),
        '報告 ✅': ('F5B041', 'FFFFFF', False),
        'VUS → 補強で報告検討': ('F4D03F', '7D6608', False),
        'RNA-seq推奨': ('FCF3CF', '6E2C00', False),
        '報告 ⭐ (要confirm)': ('C0392B', 'FFFFFF', True),
        '報告 ⭐ (phase確認後)': ('C0392B', 'FFFFFF', True),
        '原則 報告しない ❌': ('566573', 'FFFFFF', True),
        '確認試験必須': ('F5B041', 'FFFFFF', False),
    }
    for i, r in enumerate(rows, 5):
        for j, v in enumerate(r, 1):
            c = ws.cell(row=i, column=j, value=v)
            c.border = THIN_BORDER
            if j == 6 and v in palette:
                bg, fg, bold = palette[v]
                c.fill = PatternFill(start_color=bg, end_color=bg, fill_type='solid')
                c.font = Font(color=fg, bold=bold)
    autosize(ws, max_cols=6)
    ws.column_dimensions['B'].width = 36
    ws.column_dimensions['C'].width = 32
    ws.column_dimensions['D'].width = 28
    ws.column_dimensions['E'].width = 30
    ws.column_dimensions['F'].width = 24
    ws.freeze_panes = 'A5'


def copy_sheet_with_intro(wb_out, src_wb, src_name, dst_name, intro,
                           tier_col=None, tab_color=None, max_rows=2000):
    """Copy an existing sheet into the output workbook with a clinical intro row."""
    if src_wb is None or src_name not in src_wb.sheetnames:
        return False
    src = src_wb[src_name]
    dst = wb_out.create_sheet(dst_name)
    if tab_color:
        dst.sheet_properties.tabColor = tab_color
    rows_iter = list(src.iter_rows(values_only=True))
    if not rows_iter:
        return False
    headers = list(rows_iter[0])
    # Intro row
    write_comment(dst, 1, max(1, len(headers)), intro)
    # Headers row 2
    style_header(dst, headers, row=2)
    # Data
    n_data = 0
    for i, r in enumerate(rows_iter[1:max_rows + 1], 3):
        for j, v in enumerate(r, 1):
            c = dst.cell(row=i, column=j, value=v)
            c.border = THIN_BORDER
        if tier_col and tier_col in headers:
            ti = headers.index(tier_col) + 1
            style_tier_cell(dst.cell(row=i, column=ti))
        n_data += 1
    dst.freeze_panes = 'A3'
    autosize(dst, max_cols=len(headers))
    return n_data


def build_cnv_master(wb_out, integrated_wb, pathogenic_wb, is_real_trio):
    """Merge Singleton CNV_Tier (ACMG) + Trio CNV_Priority (inheritance).

    canonical columns: Source, Inheritance, Tier_Singleton, Priority_Score_Trio,
    SV_type, Chrom, Start, End, Size_kb, Callers, Genes, HI3_genes, ACMG_class,
    ToMMo_AF, gnomAD_AF, Known_Syndrome, Evidence_Trio, Reason_Singleton

    When is_real_trio is False, the trio CNV inheritance tags are flagged as
    unreliable and the trio rows are demoted (not deleted, so they remain
    auditable, but tagged 'TRIO_UNRELIABLE' instead of 'de_novo').
    """
    ws = wb_out.create_sheet('20_CNV_Master')
    ws.sheet_properties.tabColor = '1ABC9C'
    if is_real_trio:
        intro = ('CNV統合: Singleton CNV_Tier (ACMG/HI3) + Trio CNV_Priority (de novo/inherited)。'
                 '同一座位は両側評価をマージ。Tier1/de_novo は最優先確認。')
    else:
        intro = ('CNV統合 — ⚠️ 親検体なし: Trio CNV_Priority の "de_novo" は誤判定 '
                 '(CNVkit baseline driftの腕レベル偽陽性が大半)。Singleton CNV_Tier (ACMG/HI3) を主軸に評価。'
                 'Trio行は TRIO_UNRELIABLE タグで残し参考表示のみ。')
    write_comment(ws, 1, 18, intro)

    headers = ['Source', 'Inheritance', 'Tier_Singleton', 'Priority_Score_Trio',
               'CNV_Type', 'Chrom', 'Start', 'End', 'Size_kb', 'Callers', 'Caller_Count',
               'Genes', 'Disease_Genes', 'High_pLI_Genes', 'ACMG_class', 'HI', 'TS',
               'ToMMo_AF', 'gnomAD_AF', 'Known_Syndrome', 'Evidence', 'Reason']
    style_header(ws, headers, 2)

    # Index trio by chrom/start/end (approximate match)
    _, trio_rows = read_sheet(pathogenic_wb, 'CNV_Priority')
    def _key(r, ck='Chrom', sk='Start', ek='End'):
        try:
            return (str(r.get(ck, '') or ''), int(r.get(sk, 0) or 0) // 10000, int(r.get(ek, 0) or 0) // 10000)
        except Exception:
            return None
    trio_idx = {}
    for r in trio_rows:
        k = _key(r)
        if k: trio_idx[k] = r

    # Singleton CNV_Tier rows (ACMG ranked)
    _, single_rows = read_sheet(integrated_wb, 'CNV_Tier')
    out_rows = []
    matched = set()

    def _trio_inh(t):
        if not t: return ''
        raw = str(t.get('Inheritance', ''))
        if not is_real_trio and raw == 'de_novo':
            return 'TRIO_UNRELIABLE'
        return raw

    for r in single_rows:
        k = _key(r)
        trio = trio_idx.get(k) if k else None
        if trio:
            matched.add(k)
        out_rows.append({
            'Source': 'Singleton+Trio' if trio else 'Singleton',
            'Inheritance': _trio_inh(trio),
            'Tier_Singleton': r.get('Tier', ''),
            'Priority_Score_Trio': trio.get('Priority_Score', '') if trio else '',
            'CNV_Type': r.get('SV_type', '') or (trio.get('CNV_Type', '') if trio else ''),
            'Chrom': r.get('Chrom', ''),
            'Start': r.get('Start', ''),
            'End': r.get('End', ''),
            'Size_kb': (int(r.get('Size', 0) or 0) // 1000) if r.get('Size') else (trio.get('Size_kb', '') if trio else ''),
            'Callers': r.get('Callers', '') or (trio.get('Callers', '') if trio else ''),
            'Caller_Count': r.get('N_Callers', '') or (trio.get('Caller_Count', '') if trio else ''),
            'Genes': r.get('Gene', '') or (trio.get('Genes', '') if trio else ''),
            'Disease_Genes': trio.get('Disease_Genes', '') if trio else '',
            'High_pLI_Genes': trio.get('High_pLI_Genes', '') if trio else '',
            'ACMG_class': r.get('ACMG_class', ''),
            'HI': r.get('HI', ''),
            'TS': r.get('TS', ''),
            'ToMMo_AF': r.get('ToMMo_AF', ''),
            'gnomAD_AF': r.get('gnomAD_AF', ''),
            'Known_Syndrome': trio.get('Known_Syndrome', '') if trio else r.get('OMIM', ''),
            'Evidence': trio.get('Evidence', '') if trio else '',
            'Reason': r.get('Reason', ''),
        })

    # Add trio-only rows (not seen in singleton)
    for k, t in trio_idx.items():
        if k in matched: continue
        out_rows.append({
            'Source': 'Trio_only_UNRELIABLE' if not is_real_trio else 'Trio_only',
            'Inheritance': _trio_inh(t),
            'Tier_Singleton': '',
            'Priority_Score_Trio': t.get('Priority_Score', ''),
            'CNV_Type': t.get('CNV_Type', ''),
            'Chrom': t.get('Chrom', ''),
            'Start': t.get('Start', ''),
            'End': t.get('End', ''),
            'Size_kb': t.get('Size_kb', ''),
            'Callers': t.get('Callers', ''),
            'Caller_Count': t.get('Caller_Count', ''),
            'Genes': t.get('Genes', ''),
            'Disease_Genes': t.get('Disease_Genes', ''),
            'High_pLI_Genes': t.get('High_pLI_Genes', ''),
            'ACMG_class': '', 'HI': '', 'TS': '',
            'ToMMo_AF': '', 'gnomAD_AF': '',
            'Known_Syndrome': t.get('Known_Syndrome', ''),
            'Evidence': t.get('Evidence', ''),
            'Reason': '',
        })

    # Sort: Tier1 / true de_novo first; TRIO_UNRELIABLE rows pushed to bottom.
    def _sort_key(x):
        tier = str(x.get('Tier_Singleton', ''))
        inh = str(x.get('Inheritance', ''))
        src = str(x.get('Source', ''))
        try: ps = -float(x.get('Priority_Score_Trio') or 0)
        except: ps = 0
        try: sz = -float(str(x.get('Size_kb','0') or 0).replace(',', ''))
        except: sz = 0
        if 'UNRELIABLE' in src or inh == 'TRIO_UNRELIABLE':
            rank = 9   # bottom
        elif tier == 'Tier1' or inh == 'de_novo':
            rank = 0
        elif tier == 'Tier2':
            rank = 1
        else:
            rank = 2
        return (rank, ps, sz)
    out_rows.sort(key=_sort_key)

    grey_fill = PatternFill(start_color='D5D8DC', end_color='D5D8DC', fill_type='solid')
    grey_font = Font(color='566573', italic=True)
    for i, rd in enumerate(out_rows, 3):
        is_unrel = ('UNRELIABLE' in str(rd.get('Source', ''))
                    or rd.get('Inheritance') == 'TRIO_UNRELIABLE')
        for j, h in enumerate(headers, 1):
            c = ws.cell(row=i, column=j, value=rd.get(h, ''))
            c.border = THIN_BORDER
            if is_unrel:
                c.fill = grey_fill
                c.font = grey_font
                continue
            if h == 'Tier_Singleton': style_tier_cell(c)
            if h == 'Inheritance' and str(rd.get(h, '')) == 'de_novo':
                c.fill = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
                c.font = Font(color='FFFFFF', bold=True)

    ws.freeze_panes = 'A3'
    autosize(ws, max_cols=len(headers))
    return len(out_rows)


def build_glossary(wb_out):
    ws = wb_out.create_sheet('90_Glossary')
    ws.sheet_properties.tabColor = '566573'
    ws.cell(row=1, column=1, value='臨床用語・カラム解説').font = Font(size=13, bold=True, color='1A2742')
    ws.merge_cells('A1:D1')
    headers = ['用語', 'カテゴリ', '解説 (JP)', '使用場面']
    style_header(ws, headers, 3)

    glossary = [
        ('Tier1 / Tier2 / Tier3', 'CNV/SV分類', 'Tier1: multi-caller一致+ACMG4/5/HI3/TS3+rare. Tier2: OMIM gene+rare. Tier3: common/single-caller', 'CNV_Master / SV_Master シート判定'),
        ('Artifact_Risk_Tier', 'CNV品質', 'LOW(0-1)/MEDIUM(2-3)/HIGH(4-6)/CRITICAL(7+). Region(SegDup/blacklist)+MAPQ評価', 'CNV報告可否の判定'),
        ('NAHR-recurrent', 'CNV領域', '17q12, 17q21.31, 22q11.2 等の SegDup-mediated リカレント領域. MAPQ減点緩和', '既知症候群CNVの保護'),
        ('HI3 / TS3', 'ClinGen', 'Haploinsufficiency=3 / Triplosensitivity=3. 高確度の用量感受性遺伝子', 'CNV病原性判定'),
        ('pLI', '遺伝子制約', 'Loss-of-Function intolerance probability (gnomAD). ≥0.9で LoF不耐', 'AD候補絞り込み'),
        ('LOEUF', '遺伝子制約', 'pLI後継. <0.35で強い LoF制約', 'LoF重要遺伝子の同定'),
        ('MOI / MOI_full', '遺伝形式', 'MOI=生 (priority MOI > GenCC). MOI_full=HPO+Disease タグも加味', 'AD/AR/XL候補の精度向上'),
        ('MOI_Warning', '整合性チェック', 'WARN=HPOと矛盾. MISSING=空だが証拠あり. INFO=dual-mode正常', 'バリアント-疾患不一致の検出'),
        ('ClinVar Stars', 'ClinVar信頼性', '★なし=submitter単独, ★=criteria, ★★=multi+criteria, ★★★=expert panel', '報告判断の参考'),
        ('HGMD DM / DM?', 'HGMD分類', 'DM=確定病的. DM?=疑い (controversy)', '補強証拠として使用'),
        ('SpliceAI Δ', 'スプライス予測', '0.5以上で病的可能性. AG/AL/DG/DL の最大値', 'splice variant評価'),
        ('REVEL', 'Missense統合', '13指標統合スコア (0-1). >0.7で pathogenic likely', 'missense判定'),
        ('AlphaMissense', 'AI予測', '0.564以上=pathogenic (DeepMind). missense特化', 'missense単一スコア'),
        ('CADD', '統合予測', 'Phredスケール. >20=top1%, >25=top0.3%', '汎用病原性指標'),
        ('Heteroplasmy', 'mtDNA', '同一細胞内の野生型/変異型比率. 組織依存', 'mtDNA病評価'),
        ('NUMT', 'mtDNA artifact', '核ミトコンドリア配列。AF<3%は要疑', '低AF mtDNAの除外'),
        ('CompHet', 'AR遺伝形式', '同一遺伝子の異なる対立遺伝子上の2変異 (trans)', 'AR候補の確認'),
        ('Phasing', '位相', 'WhatsHapで read-backed phasing. cis/trans判定', 'CompHet確認に必須'),
        ('De novo', '新生変異', '父母どちらにも存在しない変異 (trio必須)', '最優先候補'),
        ('Mosaicism', '体細胞モザイク', '一部細胞のみ変異. AF 0.05-0.35の範囲', 'Mutect2 tumor-only modeで検出'),
    ]
    for i, (term, cat, desc, use) in enumerate(glossary, 4):
        ws.cell(row=i, column=1, value=term).font = Font(bold=True)
        ws.cell(row=i, column=2, value=cat)
        ws.cell(row=i, column=3, value=desc)
        ws.cell(row=i, column=4, value=use).font = COMMENT_FONT
        for j in range(1, 5):
            ws.cell(row=i, column=j).border = THIN_BORDER
    ws.column_dimensions['A'].width = 22
    ws.column_dimensions['B'].width = 16
    ws.column_dimensions['C'].width = 60
    ws.column_dimensions['D'].width = 32
    ws.freeze_panes = 'A4'


def build_methods(wb_out, integrated_wb, pathogenic_wb):
    ws = wb_out.create_sheet('91_Methods')
    ws.sheet_properties.tabColor = '566573'
    ws.cell(row=1, column=1, value='解析手法サマリー').font = Font(size=13, bold=True, color='1A2742')
    ws.merge_cells('A1:C1')

    row = 3
    sections = [
        ('SNV/Indel', [
            ('Caller', 'DeepVariant + GATK HaplotypeCaller dual-call'),
            ('Annotation', 'VEP + dbNSFP + ClinVar + HGMD + SpliceAI + ToMMo 61KJPN + MetaDome'),
            ('Filtering', 'AF < 1% (gnomAD MAX) + nhomalt ≤ 5'),
            ('Phenotype', 'Exomiser HPO prioritization'),
        ]),
        ('CNV (RD層)', [
            ('Callers', 'GATK gCNV + ClinCNV + ExomeDepth + CNVkit + XHMM (5-caller ensemble)'),
            ('Ensemble', '2+ callers, 50% reciprocal overlap, ≥1kb'),
            ('Frequency', 'gnomAD-SV BED + ToMMo JCNV VCF (CN1=DEL/CN3..5=DUP)'),
            ('Filter', 'Rare-Impactful: gnomAD/ToMMo carrier=0 AND (HI/TS or ≥30 genes)'),
            ('Artifact Risk', 'Region (SegDup/ENCODE/Gap/Repeat/GC) + MAPQ (depth_ratio, MAPQ20_ratio, %MAPQ60)'),
            ('NAHR exemption', '17q12, 17q21.31, 22q11.2, 16p11.2 等で MAPQ減点緩和 (max -3)'),
            ('Classification', 'AnnotSV + ClassifyCNV (ACMG/ClinGen 5-tier)'),
        ]),
        ('SV (BP層)', [
            ('Callers', 'Manta (--exome + WGS dual) + Delly + Smoove'),
            ('Merge', 'SURVIVOR (distance=1kb, min_callers=2)'),
            ('Filter', 'PASS + gene disruption + B_loss/B_gain AF'),
            ('Classification', 'AnnotSV ACMG SV (HI/TS, gnomAD-SV)'),
        ]),
        ('mtDNA', [
            ('Caller', 'Mutect2 mitochondria mode (heteroplasmy >5%)'),
            ('Annotation', 'gnomAD MT (56,434 samples) + MITOMAP + APOGEE2 + Haplogrep3'),
            ('Large DEL', 'eKLIPse (split-read, >1kb)'),
        ]),
        ('Trio比較', [
            ('Inheritance', 'de novo / inherited / recessive 判定 (PED必須)'),
            ('Phasing', 'WhatsHap read-backed phasing (CompHet trans確認)'),
            ('Mendelian', 'Slivar mendelian violation検出'),
        ]),
        ('Repeat / ME', [
            ('STR', 'ExpansionHunter v5 + STRanger (38 pathogenic loci) + REViewer'),
            ('MEI', 'SCRAMble (Alu/L1/SVA) + MEGAnE'),
        ]),
    ]
    for section_name, items in sections:
        ws.cell(row=row, column=1, value=section_name).font = SUBHEADER_FONT
        row += 1
        for k, v in items:
            ws.cell(row=row, column=1, value='  ' + k)
            ws.cell(row=row, column=2, value=v)
            ws.merge_cells(start_row=row, start_column=2, end_row=row, end_column=3)
            row += 1
        row += 1

    ws.column_dimensions['A'].width = 22
    ws.column_dimensions['B'].width = 50
    ws.column_dimensions['C'].width = 30


def build_index(wb_out):
    ws = wb_out.create_sheet('92_INDEX')
    ws.sheet_properties.tabColor = '566573'
    ws.cell(row=1, column=1, value='シート目録').font = Font(size=13, bold=True, color='1A2742')
    ws.merge_cells('A1:C1')
    headers = ['シート名', '内容', '優先度']
    style_header(ws, headers, 3)
    catalog = [
        ('00_Clinical_Summary', '主要所見の件数 + 推奨判断フロー + 警告', '★★★ 最初に見る'),
        ('01_Decision_Matrix',  '所見タイプ別 報告判断早見表',                  '★★★ 判断時参照'),
        ('10_SNV_AD',           'AD候補 (LoF制約 + missense)',                  '★★ AD疾患疑い'),
        ('11_SNV_AR',           'AR Comp Het / ホモ候補',                       '★★ AR疾患疑い'),
        ('12_SNV_XL',           'X連鎖候補',                                    '★ 性別考慮'),
        ('20_CNV_Master',       'Singleton + Trio CNVマージ (Artifact Risk)',  '★★★ CNV判定'),
        ('21_SV_Master',        'BP層SV候補',                                   '★ 大型構造変異'),
        ('30_mtDNA',            'heteroplasmy + MITOMAP',                       '★ 母系疾患疑い'),
        ('40_Repeat',           'リピート伸長',                                 '★ 神経変性疾患疑い'),
        ('50_Exomiser',         'HPO表現型優先順位',                            '★★ 表現型ベース'),
        ('90_Glossary',         '臨床用語・カラム解説',                         '参考'),
        ('91_Methods',          '解析手法 + DBバージョン',                      '参考'),
        ('92_INDEX',            'このシート',                                   '─'),
    ]
    for i, (name, desc, prio) in enumerate(catalog, 4):
        ws.cell(row=i, column=1, value=name).font = Font(bold=True)
        ws.cell(row=i, column=2, value=desc)
        c = ws.cell(row=i, column=3, value=prio)
        if '★★★' in prio: c.font = Font(color='C0392B', bold=True)
        elif '★★' in prio: c.font = Font(color='E67E22', bold=True)
        elif '★' in prio: c.font = Font(color='B9770E')
        for j in range(1, 4):
            ws.cell(row=i, column=j).border = THIN_BORDER
    ws.column_dimensions['A'].width = 24
    ws.column_dimensions['B'].width = 50
    ws.column_dimensions['C'].width = 22
    ws.freeze_panes = 'A4'


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--integrated', required=True, help='integrated_clinical_report.xlsx')
    p.add_argument('--pathogenic', default='', help='unified_pathogenic_report.xlsx '
                   '(任意; 無い場合は integrated 単体で master を作成し、SV/mtDNA/Repeat/'
                   'Trio比較 のシートは省略)')
    p.add_argument('--output', required=True, help='output xlsx path')
    p.add_argument('--sample-name', default='SAMPLE', help='Sample identifier for the title')
    args = p.parse_args()

    print(f'Reading: {args.integrated}')
    integrated_wb = load_workbook(args.integrated, read_only=True, data_only=True)
    if args.pathogenic and os.path.exists(args.pathogenic):
        print(f'Reading: {args.pathogenic}')
        pathogenic_wb = load_workbook(args.pathogenic, read_only=True, data_only=True)
    else:
        print('pathogenic report なし → integrated 単体で master を作成 (SV/mtDNA/Repeat/Trio比較は省略)')
        pathogenic_wb = None

    is_real_trio, trio_label = detect_trio_state(pathogenic_wb)
    print(f'Trio status: {"REAL TRIO" if is_real_trio else "SINGLETON (parents NA)"} — {trio_label}')

    wb_out = Workbook()
    wb_out.remove(wb_out.active)

    print('Building 00_Clinical_Summary')
    build_clinical_summary(wb_out, integrated_wb, pathogenic_wb, args.sample_name, is_real_trio, trio_label)
    print('Building 01_Decision_Matrix')
    build_decision_matrix(wb_out)

    # SNV inheritance views
    print('Building 10_SNV_AD')
    n_ad = copy_sheet_with_intro(wb_out, integrated_wb, 'AD_Finder', '10_SNV_AD',
        'AD候補: LoF in pLI≥0.9 / LOEUF<0.35 制約遺伝子. 表現型一致 + ClinVar/HGMD補強で報告候補.',
        tier_col='Category', tab_color='C0392B')
    print('  AD_Finder rows:', n_ad)

    print('Building 11_SNV_AR')
    n_ar1 = copy_sheet_with_intro(wb_out, integrated_wb, 'AR_CompHet', '11_SNV_AR_CompHet',
        'AR Comp Het候補: 同一遺伝子に2+稀少variant. WhatsHap phasingでtrans確認後に報告.',
        tier_col='Phase', tab_color='E67E22')
    n_ar2 = copy_sheet_with_intro(wb_out, integrated_wb, 'AR_Finder', '11_SNV_AR_Finder',
        'AR ホモ接合候補: ToMMo/gnomAD観察ホモ < 期待値. 表現型一致で報告候補.',
        tier_col=None, tab_color='F5B041')

    print('Building 12_SNV_XL')
    n_xl = copy_sheet_with_intro(wb_out, integrated_wb, 'XL_Finder', '12_SNV_XL',
        'XL候補: X染色体LoF/missense. 男性=半接合, 女性=ヘテロ (X-inactivation考慮).',
        tab_color='F4D03F')

    # CNV/SV
    print('Building 20_CNV_Master')
    n_cnv = build_cnv_master(wb_out, integrated_wb, pathogenic_wb, is_real_trio)
    print(f'  CNV_Master rows: {n_cnv}')

    print('Building 21_SV_Master')
    n_sv = copy_sheet_with_intro(wb_out, pathogenic_wb, 'SV_Priority', '21_SV_Master',
        'SV候補 (BP層): Manta/Delly/Smoove ensemble. de novo + PE+SR一致を最優先.',
        tier_col='Inheritance', tab_color='9B59B6', max_rows=500)

    # mtDNA — pathogenic report has the data; integrated has summary
    print('Building 30_mtDNA')
    n_mt = copy_sheet_with_intro(wb_out, pathogenic_wb, 'mtDNA', '30_mtDNA',
        'mtDNA: heteroplasmy + MITOMAP. AF<3%はNUMT artifact疑い. 組織依存性に注意.',
        tier_col='Filter', tab_color='3498DB', max_rows=500)

    print('Building 40_Repeat')
    n_rpt = copy_sheet_with_intro(wb_out, pathogenic_wb, 'Repeat_Expansion', '40_Repeat',
        'リピート伸長 (ExpansionHunter+STRanger). Pathogenic threshold超は確認試験必須.',
        tier_col='Proband_Status', tab_color='F39C12')

    print('Building 50_Exomiser')
    n_exo = copy_sheet_with_intro(wb_out, integrated_wb, 'Exomiser Top', '50_Exomiser',
        'Exomiser: HPO表現型ベース遺伝子優先順位. ExomiserScore + variant evidence.',
        tab_color='16A085')

    # Closing sheets
    print('Building 90_Glossary')
    build_glossary(wb_out)
    print('Building 91_Methods')
    build_methods(wb_out, integrated_wb, pathogenic_wb)
    print('Building 92_INDEX')
    build_index(wb_out)

    # Reorder so summary is first
    sheet_order = ['00_Clinical_Summary', '01_Decision_Matrix',
                   '10_SNV_AD', '11_SNV_AR_CompHet', '11_SNV_AR_Finder', '12_SNV_XL',
                   '20_CNV_Master', '21_SV_Master', '30_mtDNA', '40_Repeat', '50_Exomiser',
                   '90_Glossary', '91_Methods', '92_INDEX']
    existing = [s for s in sheet_order if s in wb_out.sheetnames]
    others = [s for s in wb_out.sheetnames if s not in existing]
    wb_out._sheets = [wb_out[s] for s in existing + others]

    print(f'Saving: {args.output}')
    wb_out.save(args.output)
    print(f'Done. {len(wb_out.sheetnames)} sheets written.')


if __name__ == '__main__':
    sys.exit(main() or 0)
