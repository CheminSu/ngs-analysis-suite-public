#!/usr/bin/env python3
"""generate_cnv_integrated_report.py — CNV解析の総合統合Excelレポート。

全CNVコーラー (gCNV/CNVkit/ClinCNV/ExomeDepth/XHMM/CoNIFER) の結果と
アンサンブル・AnnotSV注釈・OMIM/MOI遺伝子注釈を1冊のExcelに「読み解ける」形で
まとめる。Trio (bash) / Singleton (Nextflow) / 後付け再解析
(reanalysis/cnv_nanbyome100) の3レイアウトを自動検出する。

シート構成:
  1. Summary          — 実行ツール・コール数・コホート/provenance・アンサンブル統計
  2. High_Confidence  — ≥2 caller一致 (+遺伝子/ACMG/AF注釈)
  3. Single_Caller    — 単一caller (直交確認要フラグ付き)
  4. Genes_Disease    — 高信頼CNV×交差遺伝子×OMIM疾患/MOI(件数加重)
  5. Caller別          — 各コーラーの生コール (上位)
  6. 読み方ガイド      — 解釈の注意 (単一caller/サイズ/blind spot/確認実験)

使い方:
  python3 generate_cnv_integrated_report.py <DIR> [--sample S] [--out X.xlsx]
"""
import argparse
import glob
import os
import sys
from datetime import datetime

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cnv_simple_ensemble import (parse_clincnv, parse_cnvkit, parse_conifer,  # noqa: E402
                                 parse_cnvpytor, parse_exomedepth, parse_gcnv,
                                 parse_xhmm, reciprocal_overlap, size_display)
try:
    from clinical_sheet import load_gene_annot
except Exception:  # noqa: BLE001
    def load_gene_annot(_):
        return {}

HEADER_FILL = PatternFill(start_color="16A085", end_color="16A085", fill_type="solid")
HEADER_FONT = Font(name="Arial", size=11, bold=True, color="FFFFFF")
HI_FILL = PatternFill(start_color="D5F5E3", end_color="D5F5E3", fill_type="solid")
WARN_FILL = PatternFill(start_color="FEF9E7", end_color="FEF9E7", fill_type="solid")
ALERT_FILL = PatternFill(start_color="FDEDEC", end_color="FDEDEC", fill_type="solid")
THIN = Border(*[Side(style="thin")] * 4)
GENE_ANNOT_PATHS = (
    '/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz',
    '/data/extradrive3/reference/dbnsfp/dbNSFP5.3_gene.gz',
)

# レイアウト自動検出: (caller, parser, globパターン群)
CALLER_GLOBS = [
    ('gCNV', parse_gcnv, ['gcnv/segments/*.gcnv.vcf.gz', '*.gcnv.vcf.gz',
                          'cnv/gatk_gcnv/*genotyped_segments*.vcf.gz', 'cnv/gatk_gcnv/*.gcnv.vcf.gz']),
    ('CNVkit', parse_cnvkit, ['cnvkit/segments/*.call.cns', 'cnvkit/*.call.cns',
                              'cnv/cnvkit/*.call.cns']),
    ('ClinCNV', parse_clincnv, ['clincnv/clincnv_*/results/*.tsv', 'clincnv/results/*.tsv',
                                'cnv/clincnv/*results*/**/*.tsv']),
    ('ExomeDepth', parse_exomedepth, ['exomedepth/*_exomedepth_calls.tsv',
                                      'cnv/exomedepth/*_exomedepth_calls.tsv']),
    ('XHMM', parse_xhmm, ['xhmm/*_xhmm_cnv.tsv', 'cnv/xhmm/*_xhmm_cnv.tsv']),
    ('CoNIFER', parse_conifer, ['conifer/*_conifer_calls.tsv', 'cnv/conifer/*_conifer_calls.tsv']),
    ('CNVpytor', parse_cnvpytor, ['cnvpytor/*_cnvpytor_calls.tsv', 'cnv/cnvpytor/*_cnvpytor_calls.tsv']),
]


def find_calls(base, sample):
    """レイアウト自動検出で各コーラーのコールを収集。"""
    per_caller = {}
    sources = {}
    for caller, parser, pats in CALLER_GLOBS:
        for pat in pats:
            hits = sorted(glob.glob(os.path.join(base, pat), recursive=True))
            if sample:
                pref = [h for h in hits if sample in os.path.basename(h)]
                hits = pref or hits
            hits = [h for h in hits if '.bintest.' not in h and '.call.call.' not in h]
            if not hits:
                continue
            try:
                calls = parser(hits[0])
            except Exception as e:  # noqa: BLE001
                print(f'  [warn] {caller} parse failed: {e}')
                continue
            if calls:
                per_caller[caller] = calls
                sources[caller] = os.path.relpath(hits[0], base)
                break
    return per_caller, sources


def cluster(all_calls, min_ro=0.5):
    """型・染色体別 50%相互オーバーラップ greedy クラスタ (ensembleと同一規則)。"""
    clusters, by_key = [], {}
    for call in sorted(all_calls, key=lambda x: (x[0], x[3], x[1])):
        key = (call[0], call[3])
        for cl in by_key.get(key, []):
            if any(reciprocal_overlap(call, m) >= min_ro for m in cl):
                cl.append(call)
                break
        else:
            cl = [call]
            by_key.setdefault(key, []).append(cl)
            clusters.append(cl)
    return clusters


def load_annotsv(base):
    """AnnotSV TSV (split行) → {(chrom,start,end,type)近傍: {genes, acmg, af}}。"""
    rows = []
    pats = ['**/*annotsv*.tsv', '**/*_annotsv.tsv', 'cnv/annotsv/*.tsv']
    seen_files = set()
    for pat in pats:
        for f in glob.glob(os.path.join(base, pat), recursive=True):
            if f in seen_files or os.path.getsize(f) < 100:
                continue
            seen_files.add(f)
            try:
                with open(f, encoding='utf-8', errors='replace') as fh:
                    header = fh.readline().rstrip('\n').split('\t')
                    idx = {h: i for i, h in enumerate(header)}
                    need = ('SV_chrom', 'SV_start', 'SV_end')
                    if not all(k in idx for k in need):
                        continue
                    for line in fh:
                        c = line.rstrip('\n').split('\t')
                        try:
                            if c[idx.get('Annotation_mode', -1)] != 'full' and 'Annotation_mode' in idx:
                                continue
                            rows.append({
                                'chrom': ('chr' + c[idx['SV_chrom']]) if not c[idx['SV_chrom']].startswith('chr') else c[idx['SV_chrom']],
                                'start': int(c[idx['SV_start']]),
                                'end': int(c[idx['SV_end']]),
                                'type': c[idx.get('SV_type', 0)] if 'SV_type' in idx else '',
                                'genes': c[idx['Gene_name']] if 'Gene_name' in idx else '',
                                'acmg': c[idx['ACMG_class']] if 'ACMG_class' in idx else '',
                                'af': c[idx.get('B_loss_AFmax', idx.get('B_gain_AFmax', -1))] if ('B_loss_AFmax' in idx or 'B_gain_AFmax' in idx) else '',
                            })
                        except (ValueError, IndexError):
                            continue
            except OSError:
                continue
    return rows


def annot_lookup(annotsv_rows, chrom, start, end, typ):
    best, best_ro = None, 0.0
    a = (chrom, start, end)
    for r in annotsv_rows:
        if r['chrom'] != chrom:
            continue
        if typ and r['type'] and typ not in r['type'] and r['type'] not in typ:
            continue
        ro = reciprocal_overlap((chrom, start, end), (r['chrom'], r['start'], r['end']))
        if ro > best_ro:
            best, best_ro = r, ro
    return best if best_ro >= 0.5 else None


def style_header(ws, row, n):
    for col in range(1, n + 1):
        c = ws.cell(row=row, column=col)
        c.font = HEADER_FONT
        c.fill = HEADER_FILL
        c.alignment = Alignment(horizontal='center')
        c.border = THIN


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base', help='解析出力ディレクトリ')
    ap.add_argument('--sample', default='')
    ap.add_argument('--out', default='')
    args = ap.parse_args()
    base = os.path.abspath(args.base)
    out = args.out or os.path.join(base, 'cnv', 'CNV_integrated_report.xlsx')
    os.makedirs(os.path.dirname(out), exist_ok=True)

    per_caller, sources = find_calls(base, args.sample)
    if not per_caller:
        print('[cnv-report] コールが見つからない — スキップ')
        return
    all_calls = [c for calls in per_caller.values() for c in calls]
    clusters = cluster(all_calls)
    annotsv_rows = load_annotsv(base)
    gene_annot = {}
    for p in GENE_ANNOT_PATHS:
        if os.path.exists(p):
            gene_annot = load_gene_annot(p)
            if gene_annot:
                break

    # provenance
    prov = []
    for f in glob.glob(os.path.join(base, '*/cnv_methods.txt')) + glob.glob(os.path.join(base, 'cnv_methods.txt')):
        with open(f) as fh:
            prov.append((os.path.relpath(f, base), fh.read().strip()))

    wb = openpyxl.Workbook()

    # ── 1. Summary ──
    ws = wb.active
    ws.title = 'Summary'
    ws.sheet_properties.tabColor = '16A085'
    r = 1
    ws.cell(row=r, column=1, value='CNV解析 総合統合レポート').font = Font(size=15, bold=True, color='16A085')
    r += 1
    ws.cell(row=r, column=1, value=f'対象: {args.sample or os.path.basename(base)}   生成: {datetime.now():%Y-%m-%d %H:%M}   ディレクトリ: {base}')
    r += 2
    ws.cell(row=r, column=1, value='実行コーラーとコール数').font = Font(bold=True, size=12)
    r += 1
    for col, h in enumerate(['Caller', 'コール数', 'DEL', 'DUP', 'ソース'], 1):
        ws.cell(row=r, column=col, value=h)
    style_header(ws, r, 5)
    r += 1
    for caller, _, _ in CALLER_GLOBS:
        calls = per_caller.get(caller, [])
        vals = [caller, len(calls) if calls else '未実行/0',
                sum(1 for c in calls if c[3] == 'DEL'), sum(1 for c in calls if c[3] == 'DUP'),
                sources.get(caller, '-')]
        for col, v in enumerate(vals, 1):
            ws.cell(row=r, column=col, value=v).border = THIN
        r += 1
    r += 1
    n_hi = sum(1 for cl in clusters if len({m[4] for m in cl}) >= 2)
    ws.cell(row=r, column=1, value='アンサンブル統計').font = Font(bold=True, size=12)
    r += 1
    for label, v in [('マージ後CNV総数', len(clusters)),
                     ('高信頼 (≥2 caller一致)', n_hi),
                     ('単一caller (要直交確認)', len(clusters) - n_hi),
                     ('AnnotSV注釈', f'{len(annotsv_rows)}行' if annotsv_rows else '無し (遺伝子列は空になる)')]:
        ws.cell(row=r, column=1, value=label).border = THIN
        ws.cell(row=r, column=2, value=v).border = THIN
        r += 1
    r += 1
    if prov:
        ws.cell(row=r, column=1, value='解析方法・コントロール (provenance)').font = Font(bold=True, size=12)
        r += 1
        for name, text in prov:
            ws.cell(row=r, column=1, value=name).font = Font(bold=True)
            r += 1
            for line in text.splitlines():
                if line.startswith('#'):
                    continue
                ws.cell(row=r, column=1, value=line)
                r += 1
            r += 1
    ws.column_dimensions['A'].width = 46
    for c in 'BCDE':
        ws.column_dimensions[c].width = 16
    ws.column_dimensions['E'].width = 50

    # ── 2/3. High_Confidence / Single_Caller ──
    headers = ['Chr', 'Start', 'End', 'Size', 'Type', 'Callers', 'n', 'CN/score詳細',
               'Genes(AnnotSV)', 'ACMG_class', 'gnomAD_SV_AFmax', 'IGV', '判定メモ']

    def write_cnv_sheet(name, cls, color, note):
        s = wb.create_sheet(name)
        s.sheet_properties.tabColor = color
        s.cell(row=1, column=1, value=note).font = Font(size=10, italic=True, color='7F8C8D')
        for col, h in enumerate(headers, 1):
            s.cell(row=2, column=col, value=h)
        style_header(s, 2, len(headers))
        rr = 3
        rows = []
        for cl in cls:
            chrom = cl[0][0]
            start, end = min(m[1] for m in cl), max(m[2] for m in cl)
            typ = cl[0][3]
            callers = sorted({m[4] for m in cl})
            details = '; '.join(f'{m[4]}' + (f'({m[6]})' if m[6] else (f'(CN={m[5]})' if m[5] >= 0 else ''))
                                for m in cl)
            a = annot_lookup(annotsv_rows, chrom, start, end, typ)
            genes = (a['genes'][:120] if a else '')
            acmg = (a['acmg'] if a else '')
            af = (a['af'] if a else '')
            memo = []
            if len(callers) == 1:
                memo.append('単一caller — MLPA/qPCR等の直交確認要')
            if end - start <= 5000:
                memo.append('小型 — bait/GCノイズ注意')
            try:
                if af and float(af) > 0.01:
                    memo.append('集団AF>1% — 良性寄り')
            except ValueError:
                pass
            rows.append((chrom, start, end, size_display(end - start), typ, ','.join(callers),
                         len(callers), details[:100], genes, acmg, af,
                         f'{chrom}:{start}-{end}', ' / '.join(memo)))
        rows.sort(key=lambda x: (-x[6], -(x[2] - x[1])))
        for row_vals in rows:
            for col, v in enumerate(row_vals, 1):
                c = s.cell(row=rr, column=col, value=v)
                c.border = THIN
            if row_vals[6] >= 3:
                for col in range(1, len(headers) + 1):
                    s.cell(row=rr, column=col).fill = HI_FILL
            acmg_v = str(row_vals[9])
            if acmg_v in ('4', '5', 'full=4', 'full=5') or 'pathogenic' in acmg_v.lower():
                for col in range(1, len(headers) + 1):
                    s.cell(row=rr, column=col).fill = ALERT_FILL
            rr += 1
        if rr == 3:
            s.cell(row=3, column=1, value='該当なし').font = Font(italic=True)
        for col, w in enumerate([8, 12, 12, 10, 7, 30, 5, 40, 46, 11, 14, 24, 40], 1):
            s.column_dimensions[get_column_letter(col)].width = w
        s.freeze_panes = 'A3'
        return rows

    hi_cls = [cl for cl in clusters if len({m[4] for m in cl}) >= 2]
    sg_cls = [cl for cl in clusters if len({m[4] for m in cl}) == 1]
    hi_rows = write_cnv_sheet('High_Confidence', hi_cls, '27AE60',
                              '≥2コーラー一致のCNV。3+一致は緑、AnnotSV ACMG 4/5は赤。')
    write_cnv_sheet('Single_Caller', sg_cls, 'E67E22',
                    '単一コーラーのみのコール。真陽性も混じるが偽陽性率が高い — 報告前に直交確認必須。')

    # ── 4. Genes_Disease ──
    ws4 = wb.create_sheet('Genes_Disease')
    ws4.sheet_properties.tabColor = '8E44AD'
    ws4.cell(row=1, column=1, value='高信頼CNVに交差する遺伝子 × OMIM疾患/MOI (件数加重)').font = Font(bold=True, size=12)
    gd_headers = ['Gene', 'CNV', 'Type', 'Callers', 'OMIM_Disease', 'MOI', '解釈メモ']
    for col, h in enumerate(gd_headers, 1):
        ws4.cell(row=2, column=col, value=h)
    style_header(ws4, 2, len(gd_headers))
    rr = 3
    for row_vals in hi_rows:
        genes = [g for g in str(row_vals[8]).replace(';', ',').split(',') if g.strip()]
        for g in genes[:30]:
            g = g.strip()
            gm, pm, disease, moi = gene_annot.get(g.upper(), ('', '', '', ''))
            if not disease and not moi:
                continue
            memo = ''
            ml = (moi or '').lower()
            if row_vals[4] == 'DEL' and ('ad' in ml or 'dominant' in ml):
                memo = 'AD遺伝子の欠失 — ハプロ不全の可能性を検討'
            elif row_vals[4] == 'DEL' and 'ar' in ml:
                memo = 'AR遺伝子の欠失 — SNVとの複合ヘテロ第2アレル候補として照合'
            vals = [g, row_vals[11], row_vals[4], row_vals[5], disease[:70], moi[:30], memo]
            for col, v in enumerate(vals, 1):
                ws4.cell(row=rr, column=col, value=v).border = THIN
            if memo:
                for col in range(1, len(gd_headers) + 1):
                    ws4.cell(row=rr, column=col).fill = WARN_FILL
            rr += 1
    if rr == 3:
        ws4.cell(row=3, column=1, value='(AnnotSV注釈が無いか、OMIM遺伝子と交差する高信頼CNVなし)').font = Font(italic=True)
    for col, w in enumerate([12, 26, 7, 26, 60, 22, 50], 1):
        ws4.column_dimensions[get_column_letter(col)].width = w
    ws4.freeze_panes = 'A3'

    # ── 5. Caller別生コール ──
    for caller, calls in per_caller.items():
        s = wb.create_sheet(f'raw_{caller}'[:31])
        for col, h in enumerate(['Chr', 'Start', 'End', 'Type', 'CN', 'Score/詳細'], 1):
            s.cell(row=1, column=col, value=h)
        style_header(s, 1, 6)
        for i, c in enumerate(sorted(calls, key=lambda x: (x[0], x[1]))[:1000], 2):
            for col, v in enumerate([c[0], c[1], c[2], c[3], c[5] if c[5] >= 0 else '', c[6]], 1):
                s.cell(row=i, column=col, value=v).border = THIN

    # ── 6. 読み方ガイド ──
    # ── Callability / Sex_Check / Provenance (2026-09-05, Exome CNV 解析更新ガイド 2026-09 §1/§5/§15) ──
    def _find(patterns):
        for pat in patterns:
            hits = sorted(glob.glob(os.path.join(base, pat), recursive=True))
            if hits:
                return hits[0]
        return None
    cal_f = _find(['cnv_wes_out/callability_genes.tsv', '**/cnv_wes_out/callability_genes.tsv', '**/cnv_wes_advanced/**/callability_genes.tsv'])
    cal_j = _find(['cnv_wes_out/callability_summary.json', '**/cnv_wes_out/callability_summary.json', '**/cnv_wes_advanced/**/callability_summary.json'])
    goi_f = _find(['cnv_wes_out/callability_genes_of_interest.tsv', '**/cnv_wes_out/callability_genes_of_interest.tsv'])
    sex_f = _find(['cnv_wes_inputs/sex_check.tsv', '**/cnv_wes_inputs/sex_check.tsv'])
    prov_f = _find(['provenance.json', 'cnv_wes_out/provenance.json', '**/provenance.json'])
    if cal_f:
        wc = wb.create_sheet('Callability')
        wc.sheet_properties.tabColor = '2C3E50'
        wc.cell(row=1, column=1, value='遺伝子単位の評価可能性 — 「検証された範囲で報告対象CNVを検出せず」の範囲を示す。NO_CALL/PARTIAL は陰性と解釈しない').font = Font(size=10, italic=True, color='7F8C8D')
        rr = 2
        if cal_j:
            try:
                import json as _json
                cs = _json.load(open(cal_j))
                wc.cell(row=rr, column=1, value=cs.get('statement_ja', '')).font = Font(bold=True); rr += 1
                wc.cell(row=rr, column=1, value='除外理由: ' + ', '.join(f'{k}={v}' for k, v in cs.get('exclusion_reasons', {}).items())); rr += 1
                if 'genes_of_interest' in cs:
                    wc.cell(row=rr, column=1, value=f"注目遺伝子 (パネル): {cs['genes_of_interest'].get('by_status')}  BED外: {len(cs['genes_of_interest'].get('not_in_bed', []))}"); rr += 1
            except Exception:
                pass
        rr += 1
        import csv as _csv
        src = goi_f or cal_f
        wc.cell(row=rr, column=1, value=('注目遺伝子 (パネル/HPO)' if goi_f else '全遺伝子') + f' — {os.path.relpath(src, base)}').font = Font(bold=True); rr += 1
        with open(src) as fh:
            rd = _csv.reader(fh, delimiter='\t'); hdr = next(rd)
            for col, h in enumerate(hdr, 1):
                wc.cell(row=rr, column=col, value=h)
            style_header(wc, rr, len(hdr)); rr += 1
            rows = [row for row in rd]
        order = {'NO_CALL': 0, 'MOSTLY_NO_CALL': 1, 'PARTIAL': 2, 'CALLABLE': 3}
        rows.sort(key=lambda x: (order.get(x[-1], 9), x[0]))
        for row in rows[:5000]:
            for col, v in enumerate(row, 1):
                c = wc.cell(row=rr, column=col, value=v); c.border = THIN
            if row[-1] in ('NO_CALL', 'MOSTLY_NO_CALL'):
                for col in range(1, len(hdr) + 1):
                    wc.cell(row=rr, column=col).fill = ALERT_FILL
            rr += 1
        wc.freeze_panes = 'A' + str(rr - len(rows[:5000]))
        wc.column_dimensions['A'].width = 16; wc.column_dimensions['F'].width = 46
    sx_f = _find(['cnv_wes_out/single_exon_check.tsv', '**/cnv_wes_out/single_exon_check.tsv'])
    if sx_f:
        wsx1 = wb.create_sheet('Single_Exon_Check')
        wsx1.sheet_properties.tabColor = 'C0392B'
        wsx1.cell(row=1, column=1, value='注目遺伝子の単一エクソン点検 (CBS 最小3ターゲットが拾えない1ターゲット事象)。candidate/weak は 2〜3σ 級の根拠 — MLPA/qPCR で確認し SNV との位相を確認する。呼び出しではなく点検').font = Font(size=10, italic=True, color='7F8C8D')
        import csv as _csv3
        with open(sx_f) as fh:
            rd = _csv3.reader(fh, delimiter='\t'); hdr = next(rd); rows = [r for r in rd]
        for col, h in enumerate(hdr, 1):
            wsx1.cell(row=2, column=col, value=h)
        style_header(wsx1, 2, len(hdr))
        vi = hdr.index('verdict') if 'verdict' in hdr else -1
        for i, row in enumerate(rows[:5000], 3):
            for col, v in enumerate(row, 1):
                wsx1.cell(row=i, column=col, value=v).border = THIN
            if vi >= 0 and row[vi] in ('candidate', 'weak'):
                for col in range(1, len(hdr) + 1):
                    wsx1.cell(row=i, column=col).fill = ALERT_FILL
        wsx1.freeze_panes = 'A3'; wsx1.column_dimensions['B'].width = 14
    if sex_f:
        wsx = wb.create_sheet('Sex_Check')
        wsx.cell(row=1, column=1, value='性染色体の取り扱い (申告 vs 深度推定)。不一致なら chrX/chrY の CNV は保留').font = Font(size=10, italic=True, color='7F8C8D')
        import csv as _csv2
        with open(sex_f) as fh:
            for i, row in enumerate(_csv2.reader(fh, delimiter='\t'), 2):
                for col, v in enumerate(row, 1):
                    wsx.cell(row=i, column=col, value=v).border = THIN
        style_header(wsx, 2, 6); wsx.column_dimensions['F'].width = 70
    if prov_f:
        wp = wb.create_sheet('Provenance')
        wp.cell(row=1, column=1, value=f'来歴 (入力 hash / PoN 版 / ツール版 / パラメータ / コード commit) — {os.path.relpath(prov_f, base)}').font = Font(size=10, italic=True, color='7F8C8D')
        try:
            import json as _json2
            pv = _json2.load(open(prov_f)); rr = 2
            def _emit(prefix, obj):
                nonlocal rr
                if isinstance(obj, dict):
                    for k, v in obj.items():
                        _emit(f'{prefix}.{k}' if prefix else str(k), v)
                elif isinstance(obj, list):
                    wp.cell(row=rr, column=1, value=prefix); wp.cell(row=rr, column=2, value='; '.join(str(x) for x in obj)[:2000]); rr += 1
                else:
                    wp.cell(row=rr, column=1, value=prefix); wp.cell(row=rr, column=2, value=str(obj)[:2000]); rr += 1
            _emit('', pv)
        except Exception as _e:
            wp.cell(row=2, column=1, value=f'読み込み失敗: {_e}')
        wp.column_dimensions['A'].width = 40; wp.column_dimensions['B'].width = 110

    g = wb.create_sheet('読み方ガイド')
    g.sheet_properties.tabColor = '2C3E50'
    guide = [
        ('このレポートの読み方', ''),
        ('1. High_Confidence から見る', '≥2コーラー一致。それでも臨床報告前に IGV 目視と (単一エクソン級なら) MLPA/qPCR を推奨。'),
        ('2. Genes_Disease で表現型と照合', '患者HPOと OMIM疾患の一致、AR遺伝子欠失×SNV複合ヘテロ (第2アレル) を必ず確認。'),
        ('3. Single_Caller は捨てない', '偽陽性率は高いが、単一エクソンDELなど感度限界領域の真陽性も含む。表現型一致なら直交確認へ。'),
        ('4. サイズと確度', 'WESのCNVはexon単位の区間推定 (真のbreakpointではない)。<5kbはノイズ混入が増える。'),
        ('5. WESの盲点', '逆位・挿入・転座・非コードCNV・モザイクは本解析では検出不能 (設計書§1 Q4)。陰性≠CNV無し。'),
        ('6. コントロール整合', 'Summary の provenance を確認 — bait不一致コホートは偽陽性/偽陰性の主因。'),
        ('7. 集団頻度', 'gnomAD-SV AFmax>1% は良性寄り。ただし型・座標一致の粒度に注意。'),
        ('8. パネル互換性の偽DEL', '観測リードほぼ0の大型DEL (必須遺伝子含む巨大ホモ欠失など生物学的にあり得ないもの) は、'
         '検体とパネルのMAPQ挙動差/キャプチャ差による系統誤差の疑い。IGVで生リードとMAPQを確認 — '
         'リードがあるのにMAPQ0ばかりなら多重マップ域の系統差。IGH(chr14q32)/HLA(chr6p21)/セグメント重複域(15q13等)は特に注意。'),
        ('凡例', '緑=3+コーラー一致 / 赤=AnnotSV ACMG 4-5 / 黄=解釈メモあり'),
    ]
    for i, (t, d) in enumerate(guide, 1):
        g.cell(row=i, column=1, value=t).font = Font(bold=True)
        g.cell(row=i, column=2, value=d)
    g.column_dimensions['A'].width = 30
    g.column_dimensions['B'].width = 110

    wb.save(out)
    print(f'[cnv-report] {out}  (callers={len(per_caller)}, merged={len(clusters)}, high_conf={n_hi})')


if __name__ == '__main__':
    main()
