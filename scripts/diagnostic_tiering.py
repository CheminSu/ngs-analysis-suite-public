#!/usr/bin/env python3
"""diagnostic_tiering.py — 診断トリアージ・フレームワークの落とし込み (post-process)

docs/DIAGNOSTIC_TIERING_FRAMEWORK.md の 3ティア × 変異型 × 遺伝子-疾患妥当性 を、
既存の統合レポート Excel から後処理で具体化する。新規シートを追記する:

  G1  Tier_Overview          : SNV候補を T1/T2/T3 に振り分け + 軸C(遺伝子妥当性)を明示
  G2  T3_NovelGene_Candidates: 既知疾患遺伝子でない × constraint高 × 機能喪失 → GeneMatcher提出用
  G3  Cross_Type_SecondHit   : 同一遺伝子に SNV と CNV/SV が併存 = 二段階/複合ヘテロ候補

軸C(遺伝子-疾患妥当性)は Disease_Gene 列(既知疾患遺伝子の有無)をプロキシに判定する。
GenCC/ClinGen の詳細分類が列挙されている場合はそれを優先する(将来拡張)。

使い方:
  python3 diagnostic_tiering.py <integrated_clinical_report.xlsx> [output.xlsx]
  (output 省略時は入力を上書き更新)
"""
import sys, os
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

# ─── 数値/文字ヘルパ ────────────────────────────────────────────────────────
def f(x):
    try: return float(str(x).replace('%',''))
    except (ValueError, TypeError): return None

def s(x):
    return '' if x is None else str(x).strip()

def nonempty(x):
    v = s(x)
    return v not in ('', '.', '-', 'NA', 'nan', 'None')

# ─── シート読み取り(ヘッダ行を自動検出して list[dict]) ──────────────────────
def read_sheet(wb, name, key_cols=('Gene', 'Chr', 'Pos')):
    if name not in wb.sheetnames:
        return []
    ws = wb[name]
    rows = list(ws.iter_rows(values_only=True))
    hi = None
    for i, r in enumerate(rows[:8]):
        if r and any(s(c) in key_cols for c in r):
            hi = i; break
    if hi is None:
        return []
    hdr = [s(c) for c in rows[hi]]
    out = []
    for r in rows[hi + 1:]:
        if not r or all(c is None for c in r):
            continue
        d = {hdr[j]: r[j] for j in range(min(len(hdr), len(r))) if hdr[j]}
        if any(nonempty(d.get(k)) for k in key_cols):
            out.append(d)
    return out

# ─── 病原性予測が damaging か ────────────────────────────────────────────────
def is_damaging(d):
    if s(d.get('IMPACT')).upper() == 'HIGH':
        return True, 'HIGH_impact(LoF)'
    reasons = []
    am = d.get('AlphaMissense')
    if 'patho' in s(am).lower() or (f(am) is not None and f(am) >= 0.564):
        reasons.append('AlphaMissense')
    if 'patho' in (s(d.get('popEVE_pred')) + s(d.get('popEVE_interp'))).lower():
        reasons.append('popEVE')
    if f(d.get('REVEL')) is not None and f(d.get('REVEL')) >= 0.5:
        reasons.append('REVEL>=0.5')
    if f(d.get('CADD')) is not None and f(d.get('CADD')) >= 25:
        reasons.append('CADD>=25')
    if f(d.get('SpliceAI_max')) is not None and f(d.get('SpliceAI_max')) >= 0.5:
        reasons.append('SpliceAI>=0.5')
    return (len(reasons) > 0), ('+'.join(reasons) if reasons else '')

def is_rare(d, thr=0.01):
    af = f(d.get('gnomAD_AF'))
    return af is None or af < thr

def is_constrained(d):
    pli = f(d.get('pLI')); loeuf = f(d.get('LOEUF'))
    return (pli is not None and pli > 0.9) or (loeuf is not None and loeuf < 0.35)

def known_disease_gene(d):
    """軸C プロキシ: 既知疾患遺伝子か。Disease_Gene 記載 or ClinVar/HGMD 既報。"""
    if nonempty(d.get('Disease_Gene')):
        return True
    if 'patho' in s(d.get('ClinVar')).lower():
        return True
    if s(d.get('HGMD_Class')).upper() in ('DM', 'DM?'):
        return True
    return False

def is_known_pathogenic(d):
    """T1: 変異レベルで既報病的。"""
    cv = s(d.get('ClinVar')).lower()
    if 'pathogenic' in cv and 'conflict' not in cv:
        return True
    if s(d.get('HGMD_Class')).upper() == 'DM':
        return True
    return False

# ─── ティア判定 ─────────────────────────────────────────────────────────────
def assign_tier(d):
    dmg, dmg_why = is_damaging(d)
    if is_known_pathogenic(d):
        return 'T1', 'Known pathogenic (ClinVar P/LP or HGMD DM)'
    if not (dmg and is_rare(d)):
        return '-', 'not rare/impactful'
    if known_disease_gene(d):
        return 'T2', f'Novel variant in established gene [{dmg_why}]'
    if is_constrained(d):
        return 'T3', f'Novel-gene candidate: unestablished gene, constrained [{dmg_why}]'
    return 'T3?', f'Novel-gene(weak): unestablished, low constraint [{dmg_why}]'

def validity_label(d):
    if known_disease_gene(d):
        return 'Known(T2-eligible)'
    if is_constrained(d):
        return 'Unestablished/Constrained(T3-candidate)'
    return 'Unestablished(T3-weak)'

# ─── 出力シート書き込み ─────────────────────────────────────────────────────
HDR_FILL = PatternFill('solid', fgColor='2c3e50')
HDR_FONT = Font(color='FFFFFF', bold=True)
TIER_FILL = {'T1': 'e74c3c', 'T2': 'e67e22', 'T3': '8e44ad', 'T3?': 'b39ddb'}

def write_sheet(wb, name, headers, rows, tier_col=None):
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    ws.append(headers)
    for c in ws[1]:
        c.fill = HDR_FILL; c.font = HDR_FONT; c.alignment = Alignment(horizontal='center')
    for row in rows:
        ws.append(row)
        if tier_col is not None:
            t = s(row[tier_col])
            if t in TIER_FILL:
                ws.cell(row=ws.max_row, column=tier_col + 1).fill = PatternFill('solid', fgColor=TIER_FILL[t])
    ws.freeze_panes = 'A2'
    return ws

# ─── メイン ─────────────────────────────────────────────────────────────────
def load_rankvar(path):
    """RankVar のランクTSV → {GENE_UPPER: rank(int)}。列名は自動検出
    (gene: Gene/gene/symbol/SYMBOL, rank: rank/Rank/RankVar_rank, 無ければ score降順で付番)。"""
    m = {}
    if not path or not os.path.isfile(path):
        return m
    try:
        with open(path) as fh:
            header = fh.readline().rstrip('\n').split('\t')
            idx = {h.strip().lower(): i for i, h in enumerate(header)}
            gcol = next((idx[k] for k in ('gene.refgene', 'gene', 'symbol', 'gene_symbol', 'genename') if k in idx), None)
            rcol = next((idx[k] for k in ('rank', 'rankvar_rank') if k in idx), None)
            scol = next((idx[k] for k in ('pathogenecity_score', 'score', 'rankvar_score', 'probability', 'prob') if k in idx), None)
            if gcol is None:
                return m
            rows = []
            for line in fh:
                c = line.rstrip('\n').split('\t')
                if gcol >= len(c):
                    continue
                g = c[gcol].strip().upper()
                if not g:
                    continue
                rank = None
                if rcol is not None and rcol < len(c):
                    try:
                        rank = int(float(c[rcol]))
                    except ValueError:
                        rank = None
                score = None
                if scol is not None and scol < len(c):
                    try:
                        score = float(c[scol])
                    except ValueError:
                        score = None
                rows.append((g, rank, score))
            if any(r[1] is not None for r in rows):
                for g, rank, _ in rows:
                    if rank is not None and g not in m:
                        m[g] = rank
            else:  # rank 列が無ければ score 降順で付番、無ければ出現順
                order = sorted(rows, key=lambda x: (x[2] is None, -(x[2] or 0)))
                for i, (g, _, _) in enumerate(order, 1):
                    m.setdefault(g, i)
    except OSError:
        pass
    return m


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <integrated_clinical_report.xlsx> [output.xlsx] [--rankvar RANKED.tsv]")
        sys.exit(1)
    argv = [a for a in sys.argv[1:]]
    rankvar_path = ''
    if '--rankvar' in argv:
        i = argv.index('--rankvar')
        rankvar_path = argv[i + 1] if i + 1 < len(argv) else ''
        del argv[i:i + 2]
    inp = argv[0]
    out = argv[1] if len(argv) > 1 else inp
    if not os.path.isfile(inp):
        print(f"Error: {inp} not found"); sys.exit(1)
    rankvar = load_rankvar(rankvar_path)
    if rankvar:
        print(f"  RankVar ranks loaded: {len(rankvar)} genes")

    wb = openpyxl.load_workbook(inp)

    # SNV候補を AD/AR/XL/LoF_Constrained から統合
    snv = []
    seen = set()
    for sheet in ('AD', 'AR', 'XL', 'LoF_Constrained'):
        for d in read_sheet(wb, sheet):
            k = (s(d.get('Chr')), s(d.get('Pos')), s(d.get('Ref')), s(d.get('Alt')), s(d.get('Gene')))
            if k in seen:
                continue
            seen.add(k)
            d['_src'] = sheet
            snv.append(d)

    # ─ G1: Tier_Overview ────────────────────────────────────────────────
    g1_hdr = ['Tier', 'Gene', 'RankVar_rank', 'Gene_Validity(軸C)', 'Chr', 'Pos', 'Ref', 'Alt', 'Name',
              'Consequence', 'IMPACT', 'MOI', 'ClinVar', 'HGMD', 'gnomAD_AF',
              'AlphaMissense', 'popEVE', 'REVEL', 'CADD', 'pLI', 'LOEUF', 'Rationale', 'Source']
    g1_rows = []
    for d in snv:
        tier, why = assign_tier(d)
        if tier == '-':
            continue
        gene = s(d.get('Gene'))
        rv = rankvar.get(gene.upper())            # RankVar が付けた順位 (第2ランカー)
        g1_rows.append([tier, gene, (rv if rv is not None else ''), validity_label(d),
                        s(d.get('Chr')), s(d.get('Pos')),
                        s(d.get('Ref')), s(d.get('Alt')), s(d.get('Name')), s(d.get('Consequence')), s(d.get('IMPACT')),
                        s(d.get('MOI')), s(d.get('ClinVar')), s(d.get('HGMD_Class')), s(d.get('gnomAD_AF')),
                        s(d.get('AlphaMissense')), s(d.get('popEVE')), s(d.get('REVEL')), s(d.get('CADD')),
                        s(d.get('pLI')), s(d.get('LOEUF')), why, d['_src']])
    order = {'T1': 0, 'T2': 1, 'T3': 2, 'T3?': 3}
    # Tier優先、同Tier内は RankVar上位を先頭に (第2ランカーで並べ替え)
    g1_rows.sort(key=lambda r: (order.get(r[0], 9),
                                (r[2] if isinstance(r[2], int) else 10**9), r[1]))
    write_sheet(wb, 'Tier_Overview', g1_hdr, g1_rows, tier_col=0)

    # ─ G2: T3_NovelGene_Candidates (GeneMatcher提出用) ──────────────────
    g2_hdr = ['Gene', 'Chr', 'Pos', 'Ref', 'Alt', 'Consequence', 'IMPACT', 'HGVSp', 'MOI',
              'gnomAD_AF', 'pLI', 'LOEUF', 'AlphaMissense', 'popEVE', 'CADD',
              'Mouse_Pheno', 'Zebrafish_Pheno', 'Why_novel']
    g2_rows = []
    for d in snv:
        tier, why = assign_tier(d)
        if tier not in ('T3', 'T3?'):
            continue
        if not is_rare(d, thr=1e-4):   # 新規遺伝子候補はより厳格な希少性
            continue
        g2_rows.append([s(d.get('Gene')), s(d.get('Chr')), s(d.get('Pos')), s(d.get('Ref')), s(d.get('Alt')),
                        s(d.get('Consequence')), s(d.get('IMPACT')), s(d.get('HGVSp')), s(d.get('MOI')),
                        s(d.get('gnomAD_AF')), s(d.get('pLI')), s(d.get('LOEUF')), s(d.get('AlphaMissense')),
                        s(d.get('popEVE')), s(d.get('CADD')),
                        s(d.get('Mouse_Pheno')), s(d.get('Zebrafish_Pheno')), why])
    g2_rows.sort(key=lambda r: (r[0]))
    write_sheet(wb, 'T3_NovelGene_Candidates', g2_hdr, g2_rows)

    # ─ G3: Cross_Type_SecondHit (SNV × CNV/SV 同一遺伝子) ────────────────
    # 構造変化側の遺伝子集合を Gene 列を持つシートから収集
    struct = {}   # gene -> list of (sheet, desc)
    for sheet in ('SV_Tier', 'CNV_Deletions', 'CNV_Duplications', 'CNV_HI3_Critical', 'AR+CNV'):
        for d in read_sheet(wb, sheet, key_cols=('Gene',)):
            for gv in s(d.get('Gene')).replace(';', ',').split(','):
                g = gv.strip()
                if not g or g in ('.', '-'):
                    continue
                desc = f"{s(d.get('SV_type') or d.get('Type') or 'CNV')} {s(d.get('Chrom') or d.get('Chr'))}:{s(d.get('Start') or d.get('Pos'))} ACMG={s(d.get('ACMG_class'))} HI={s(d.get('HI') or d.get('Gene_HI'))}"
                struct.setdefault(g, []).append((sheet, desc))
    snv_by_gene = {}
    for d in snv:
        dmg, _ = is_damaging(d)
        if not (dmg and is_rare(d)):
            continue
        g = s(d.get('Gene'))
        if g:
            snv_by_gene.setdefault(g, []).append(d)
    g3_hdr = ['Gene', 'Known_disease_gene', 'MOI', 'SNV_hit', 'SNV_ClinVar', 'SNV_gnomAD',
              'Structural_hit', 'Structural_source', 'Interpretation']
    g3_rows = []
    for g in sorted(set(snv_by_gene) & set(struct)):
        d0 = snv_by_gene[g][0]
        for sv_sheet, sv_desc in struct[g]:
            g3_rows.append([g, 'Yes' if known_disease_gene(d0) else 'No', s(d0.get('MOI')),
                            f"{s(d0.get('Consequence'))} {s(d0.get('HGVSp'))} ({s(d0.get('Chr'))}:{s(d0.get('Pos'))})",
                            s(d0.get('ClinVar')), s(d0.get('gnomAD_AF')),
                            sv_desc, sv_sheet,
                            '二段階/複合ヘテロ候補 — SNV+構造変化が同一遺伝子。位相/分離を確認'])
    write_sheet(wb, 'Cross_Type_SecondHit', g3_hdr, g3_rows)

    wb.save(out)
    print(f"diagnostic_tiering: Tier_Overview={len(g1_rows)}  T3_NovelGene={len(g2_rows)}  "
          f"Cross_Type_SecondHit={len(g3_rows)} genes")
    print(f"Saved: {out}")


if __name__ == '__main__':
    main()
