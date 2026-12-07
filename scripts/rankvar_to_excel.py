#!/usr/bin/env python3
"""rankvar_to_excel.py — RankVar の rank_var.tsv を整形 Excel に変換。

候補を rank 順に、遺伝子/変異/機能/Phen2Gene/Pathogenicity/gnomAD + OMIM疾患/MOI で表示。
OMIM/MOI は dbNSFP_gene から遺伝子単位で補完 (clinical_sheet と同じ)。
"""
import sys
import os
import csv
import subprocess
import argparse

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from clinical_sheet import load_gene_annot
except Exception:  # noqa: BLE001
    def load_gene_annot(_):
        return {}

# (rank_var.tsv の列名, 表示名, 幅)
COLS = [
    ('rank', 'Rank', 7),
    ('Gene.refGene', 'Gene', 13),
    ('Chr', 'Chr', 7),
    ('Start', 'Pos', 12),
    ('Ref', 'Ref', 8),
    ('Alt', 'Alt', 8),
    ('Func.refGene', 'Func', 14),
    ('ExonicFunc.refGene', 'ExonicFunc', 22),
    ('phen2gene_score', 'Phen2Gene', 11),
    ('pathogenecity_score', 'Pathogenicity', 13),
    ('gnomad41_exome_AF_grpmax', 'gnomAD_exome', 13),
    ('gnomad41_genome_AF_grpmax', 'gnomAD_genome', 13),
    # DV+GATK 和集合の由来。GATK 専用コールは取りこぼし防止に有用な一方で
    # ALT contig 由来のノイズも混じるため、判断材料として列に残す。
    ('Caller', 'Caller', 11),
]


def is_alt_contig(chrom):
    """ALT/random/Un contig 判定。

    DV+GATK の和集合をとると GATK 側の ALT contig コールが大量に入り込む
    （実測では GATK 専用14件中10件が ALT contig）。ALT contig は主要染色体の
    別ハプロタイプ表現であり、同じ変異の重複計上か偽陽性なので候補から外す。
    """
    c = (chrom or '')
    return ('_alt' in c or '_random' in c or c.startswith('chrUn')
            or '_decoy' in c or c.startswith('HLA-'))


def clinvar_annotate(cands, annovar_dir, humandb, buildver, workdir):
    """候補変異(list of (chr,start,end,ref,alt)) を ANNOVAR clinvar で照会し
    {(chr,start,ref,alt): (CLNSIG, CLNDN)} を返す。rank_var.tsv は ClinVar を含まないため補完。"""
    m = {}
    tav = os.path.join(annovar_dir, 'table_annovar.pl')
    if not (cands and os.path.isfile(tav) and os.path.isdir(humandb)):
        return m
    # ANNOVAR は cwd=annovar_dir で実行するため、workdir/humandb を絶対化しないと
    # 相対 out-dir(nextflow の rankvar_out 等)では出力を解決できず ClinVar 列が空になる。
    workdir = os.path.abspath(workdir)
    humandb = os.path.abspath(humandb)
    os.makedirs(workdir, exist_ok=True)
    avi = os.path.join(workdir, 'rv_cand.avinput')
    with open(avi, 'w') as fh:
        for c in cands:
            fh.write('\t'.join(str(x) for x in c) + '\n')
    out = os.path.join(workdir, 'rv_cv')
    try:
        subprocess.run(['perl', tav, avi, humandb, '-buildver', buildver, '-out', out,
                        '-protocol', 'clinvar_20260728', '-operation', 'f', '-nastring', '.'],
                       cwd=annovar_dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    except Exception:  # noqa: BLE001
        return m
    mult = f'{out}.{buildver}_multianno.txt'
    if not os.path.isfile(mult):
        return m
    with open(mult) as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        idx = {h: i for i, h in enumerate(hdr)}
        ci, di = idx.get('CLNSIG'), idx.get('CLNDN')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) < 5:
                continue
            key = (p[0], p[1], p[3], p[4])
            sig = p[ci] if (ci is not None and ci < len(p)) else '.'
            dn = p[di] if (di is not None and di < len(p)) else '.'
            sig = '' if sig in ('.', '') else sig.replace('_', ' ')
            dn = '' if dn in ('.', '') else dn.replace('_', ' ').replace('|', '; ')
            if sig or dn:
                m[key] = (sig, dn)
    return m


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def load_phen2gene_ranks(tsv_path, explicit):
    """Phen2Gene の associated_gene_list から {Gene: rank} と総遺伝子数を返す。

    Phen2Gene スコアは 1位遺伝子=1.0 の相対値で絶対閾値を持たないため、
    順位を併記しないと低値が誤って除外根拠にされる 
    MMUT ですら 10,766位/0.018 だった)。既定は rank_var.tsv と同階層の
    phen2gene_out/output_file.associated_gene_list を自動探索。"""
    path = explicit or os.path.join(os.path.dirname(os.path.abspath(tsv_path)),
                                    'phen2gene_out', 'output_file.associated_gene_list')
    ranks = {}
    if not os.path.isfile(path):
        return ranks, 0
    with open(path) as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        try:
            gi, ri = hdr.index('Gene'), hdr.index('Rank')
        except ValueError:
            return ranks, 0
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) > max(gi, ri):
                try:
                    ranks[p[gi]] = int(p[ri])
                except ValueError:
                    pass
    return ranks, len(ranks)


# gnomAD-genome grpmax がこれ以上なら common 多型としてフラグ。exome 側 AF は
# ホモポリマー indel 等が gnomAD exome データセット未収載 ('.'→0) のまま
# フィルタをすり抜けるため (例: BBS9 delC は genome AF 75% だが exome '0')。
COMMON_GENOME_AF = 0.01


def main():
    ap = argparse.ArgumentParser(description='RankVar rank_var.tsv → 整形Excel')
    ap.add_argument('tsv', help='rank_var.tsv')
    ap.add_argument('--out', help='出力 .xlsx (既定: 同ディレクトリ/<sample>_RankVar.xlsx)')
    ap.add_argument('--sample', default='', help='検体名 (タイトル/ファイル名用)')
    ap.add_argument('--gene-annot', default='/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz')
    # rank_var.tsv は ClinVar を含まないため ANNOVAR clinvar で補完
    ap.add_argument('--annovar-dir', default='/home/user/NGS/tools/annovar')
    ap.add_argument('--humandb', default='/home/user/NGS/tools/annovar/humandb')
    ap.add_argument('--buildver', default='hg38')
    ap.add_argument('--keep-alt-contig', action='store_true',
                    help='ALT/random/Un contig 由来の行も残す（既定は除外）')
    ap.add_argument('--phen2gene', default='',
                    help='Phen2Gene associated_gene_list (既定: tsv 同階層 phen2gene_out/ を自動探索)')
    args = ap.parse_args()

    if not os.path.isfile(args.tsv):
        sys.exit(f'ERROR: {args.tsv} が無い')
    sample = args.sample or os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(args.tsv)))) or 'sample'
    out = args.out or os.path.join(os.path.dirname(args.tsv), f'{sample}_RankVar.xlsx')

    ga = load_gene_annot(args.gene_annot)
    rows = list(csv.reader(open(args.tsv), delimiter='\t'))
    if len(rows) < 2:
        # 候補ゼロでも空Excelを作る
        rows = rows or [[]]
    hdr = rows[0]
    idx = {c: i for i, c in enumerate(hdr)}

    # ClinVar 補完 (rank_var.tsv に無いので ANNOVAR clinvar で候補を照会)
    def _g0(row, name):
        i = idx.get(name)
        return row[i] if (i is not None and i < len(row)) else ''

    # ALT contig 由来の行を除外（既定）。--keep-alt-contig で保持できる。
    ic = idx.get('Chr')
    if ic is not None and not args.keep_alt_contig:
        body = rows[1:]
        kept = [r for r in body if not (len(r) > ic and is_alt_contig(r[ic]))]
        n_drop = len(body) - len(kept)
        if n_drop:
            print(f'[rankvar_to_excel] ALT contig 由来 {n_drop} 行を除外 '
                  f'(--keep-alt-contig で保持可)')
        rows = [hdr] + kept
    cands = [(_g0(r, 'Chr'), _g0(r, 'Start'), _g0(r, 'End'), _g0(r, 'Ref'), _g0(r, 'Alt'))
             for r in rows[1:] if _g0(r, 'Chr')]
    clinvar = clinvar_annotate(cands, args.annovar_dir, args.humandb, args.buildver,
                               os.path.join(os.path.dirname(out) or '.', '_clinvar_tmp'))
    if clinvar:
        print(f'[rankvar_to_excel] ClinVar 照会: {len(clinvar)}/{len(cands)} 候補にヒット')

    p2g_ranks, p2g_total = load_phen2gene_ranks(args.tsv, args.phen2gene)

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = 'RankVar'
    thin = Side(style='thin', color='D0D0D0')
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    headers = ([d for _, d, _ in COLS] + ['Phen2Gene順位', '注意']
               + ['ClinVar', 'ClinVar_disease', 'OMIM_disease', 'MOI'])
    # タイトル行
    ws.cell(1, 1, f'RankVar 候補ランキング — {sample}  (n={max(0, len(rows) - 1)})')
    ws.cell(1, 1).font = Font(bold=True, size=13, color='FFFFFF')
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(headers))
    for c in range(1, len(headers) + 1):
        ws.cell(1, c).fill = PatternFill('solid', fgColor='2E5A88')
    # ヘッダ行
    for c, h in enumerate(headers, 1):
        cell = ws.cell(2, c, h)
        cell.font = Font(bold=True, color='FFFFFF')
        cell.fill = PatternFill('solid', fgColor='4472C4')
        cell.alignment = Alignment(horizontal='center', vertical='center')
        cell.border = border

    def gv(row, name):
        i = idx.get(name)
        return row[i] if (i is not None and i < len(row)) else ''

    r = 3
    for row in rows[1:]:
        gene = gv(row, 'Gene.refGene')
        gene_info = ga.get(gene.upper()) if gene else None
        omim_dis, moi = '', ''
        if gene_info:
            _, _, dis, m = gene_info if len(gene_info) == 4 else ('', '', '', '')
            omim_dis, moi = dis, m
        cv = clinvar.get((gv(row, 'Chr'), gv(row, 'Start'), gv(row, 'Ref'), gv(row, 'Alt')), ('', ''))
        p2g_rank = p2g_ranks.get(gene)
        p2g_disp = f'{p2g_rank:,}/{p2g_total:,}' if p2g_rank else ('圏外' if p2g_total else '')
        g_af = _f(gv(row, 'gnomad41_genome_AF_grpmax'))
        warn = (f'common多型疑い (genome AF {g_af:.1%}; exome"0"は未収載の意)'
                if g_af is not None and g_af >= COMMON_GENOME_AF else '')
        vals = ([gv(row, k) for k, _, _ in COLS] + [p2g_disp, warn]
                + [cv[0], cv[1], omim_dis, moi])
        patho = _f(gv(row, 'pathogenecity_score'))
        for c, v in enumerate(vals, 1):
            fv = _f(v)
            cell = ws.cell(r, c, fv if fv is not None else (v or ''))
            cell.border = border
            cell.alignment = Alignment(horizontal='center' if c <= len(COLS) else 'left', vertical='center')
        # pathogenicity で行を色分け (高いほど濃い)
        if patho is not None and patho >= 0.5:
            fill = 'F4CCCC'
        elif patho is not None and patho >= 0.1:
            fill = 'FCE5CD'
        elif patho is not None and patho > 0:
            fill = 'FFF2CC'
        else:
            fill = None
        if fill:
            for c in range(1, len(headers) + 1):
                ws.cell(r, c).fill = PatternFill('solid', fgColor=fill)
        if warn:
            wc = ws.cell(r, len(COLS) + 2)
            wc.font = Font(color='9C0006')
            wc.fill = PatternFill('solid', fgColor='FFC7CE')
        r += 1

    for c, (_, _, w) in enumerate(COLS, 1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(c)].width = w
    for off, w in enumerate([14, 36, 24, 34, 34, 8], 1):  # Phen2Gene順位, 注意, ClinVar, ClinVar_disease, OMIM_disease, MOI
        ws.column_dimensions[openpyxl.utils.get_column_letter(len(COLS) + off)].width = w
    ws.freeze_panes = 'A3'

    # 凡例 (シート単体で読んでも誤解しないように)
    r += 1
    ws.cell(r, 1, '※ Phen2Gene列はHPO入力に対する相対スコア (1位遺伝子=1.0)。絶対閾値はなく、'
                  '低値は除外根拠にならない (非特異的HPOでは真の原因遺伝子でも低く出る)。')
    ws.cell(r + 1, 1, '※ gnomAD列 = gnomAD v4.1 AF_grpmax (最大集団頻度)。「0」は未収載を含む。'
                      'genome側が高い行はcommon多型としてフィルタをすり抜けたもので、除外してよい。')

    wb.save(out)
    print(f'[rankvar_to_excel] wrote {out} ({max(0, len(rows) - 1)} candidates)')


if __name__ == '__main__':
    main()
