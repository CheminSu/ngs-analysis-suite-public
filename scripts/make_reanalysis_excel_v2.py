#!/usr/bin/env python3
"""
make_reanalysis_excel_v2.py - 再解析レポート Excel Ver2

Exomiser（表現型駆動ランキング）と RankVar（第2ランカー）の結果を
1つの Excel に統合する。両者は独立した根拠でランク付けするため、
「どちらも上位に挙げた遺伝子」が最も確度が高い。Ver2 ではその
合意状況を Consensus 列として明示する。

シート構成:
  1. Summary   … 実行条件(HPO/入力)と両ランカーの合意サマリ
  2. Consensus … 両ランカーの統合ランキング（本命）
  3. Exomiser  … Exomiser 単独の上位
  4. RankVar   … RankVar 単独の上位

使い方:
  python3 make_reanalysis_excel_v2.py \
      --exomiser-genes  <...-exomiser.genes.tsv> \
      --exomiser-variants <...-exomiser.variants.tsv> \
      --rankvar <rank_var.tsv> \
      --sample SAMPLE01 --hpo "HP:0001903" --hpo-label "貧血" \
      --out SAMPLE01_Reanalysis_v2.xlsx
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

try:
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("ERROR: openpyxl が必要です (pip install openpyxl)")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# OMIM疾患名/遺伝形式は dbNSFP_gene から遺伝子単位で、ClinVar は ANNOVAR で
# 変異単位で補完する。RankVar Excel と同じ情報源・同じ列構成に揃える。
try:
    from clinical_sheet import load_gene_annot
except Exception:  # noqa: BLE001
    def load_gene_annot(_):
        return {}
try:
    from rankvar_to_excel import clinvar_annotate
except Exception:  # noqa: BLE001
    def clinvar_annotate(*_a, **_k):
        return {}


HDR_FILL = PatternFill("solid", fgColor="2C3E50")
HDR_FONT = Font(color="FFFFFF", bold=True, size=10)
TITLE_FONT = Font(bold=True, size=13)
THIN = Side(style="thin", color="D0D0D0")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)

# 合意状況の色分け。両ランカーが挙げたものを最優先で目立たせる。
CONSENSUS_FILL = {
    "BOTH": PatternFill("solid", fgColor="FFF2CC"),      # 両方 → 黄
    "Exomiser": PatternFill("solid", fgColor="EAF2F8"),  # Exomiser のみ → 青
    "RankVar": PatternFill("solid", fgColor="F4ECF7"),   # RankVar のみ → 紫
}


def read_tsv(path):
    if not path or not os.path.isfile(path):
        return []
    with open(path, encoding="utf-8") as f:
        rows = [r for r in csv.reader(f, delimiter="\t")
                if r and not r[0].startswith("##")]
    if not rows:
        return []
    hdr = rows[0]
    return [dict(zip(hdr, r)) for r in rows[1:]]


def f(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def gene_omim(ga, gene):
    """dbNSFP_gene から (OMIM疾患名, 遺伝形式) を引く。"""
    gi = ga.get((gene or "").upper())
    if not gi or len(gi) != 4:
        return "", ""
    _, _, dis, moi = gi
    return dis or "", moi or ""


def load_exomiser(genes_tsv, variants_tsv):
    """遺伝子単位のランキングに、その遺伝子の代表バリアントを紐づける。"""
    genes = read_tsv(genes_tsv)
    variants = read_tsv(variants_tsv)

    # 遺伝子ごとに最も変異スコアの高いバリアントを代表とする
    best = {}
    for v in variants:
        g = v.get("GENE_SYMBOL", "")
        if not g:
            continue
        s = f(v.get("EXOMISER_VARIANT_SCORE"))
        if g not in best or s > best[g][0]:
            best[g] = (s, v)

    out = []
    for g in genes:
        sym = g.get("GENE_SYMBOL", "")
        v = best.get(sym, (0, {}))[1]
        out.append({
            "gene": sym,
            "rank": int(f(g.get("#RANK"), 9999)),
            "combined": f(g.get("EXOMISER_GENE_COMBINED_SCORE")),
            "pheno": f(g.get("EXOMISER_GENE_PHENO_SCORE")),
            "varscore": f(g.get("EXOMISER_GENE_VARIANT_SCORE")),
            "moi": g.get("MOI", ""),
            "hgvs": v.get("HGVS", ""),
            "gt": v.get("GENOTYPE", ""),
            "acmg": v.get("EXOMISER_ACMG_CLASSIFICATION", ""),
            "clinvar": v.get("CLINVAR_VARIATION_ID", ""),
            "pos": f"{v.get('CONTIG','')}:{v.get('START','')}" if v.get("CONTIG") else "",
            "conseq": v.get("FUNCTIONAL_CLASS", ""),
            # ClinVar 照会用（ANNOVAR は chr 付き・1-based を要求）
            "chr": (f"chr{v['CONTIG']}" if v.get("CONTIG") and not str(v["CONTIG"]).startswith("chr")
                    else v.get("CONTIG", "")),
            "start": v.get("START", ""),
            "ref": v.get("REF", ""),
            "alt": v.get("ALT", ""),
        })
    out.sort(key=lambda r: r["rank"])
    return out


def load_rankvar(tsv):
    rows = read_tsv(tsv)
    out = []
    for r in rows:
        out.append({
            "gene": r.get("Gene.refGene", ""),
            "rank": f(r.get("rank"), 9999),
            "phen2gene": f(r.get("phen2gene_score")),
            "path": f(r.get("pathogenecity_score")),
            "func": r.get("Func.refGene", ""),
            "exonic": r.get("ExonicFunc.refGene", ""),
            "pos": f"{r.get('Chr','')}:{r.get('Start','')}",
            "ref": r.get("Ref", ""),
            "alt": r.get("Alt", ""),
            "caller": r.get("Caller", ""),
            "gnomad_e": r.get("gnomad41_exome_AF_grpmax", ""),
            "gnomad_g": r.get("gnomad41_genome_AF_grpmax", ""),
        })
    out.sort(key=lambda r: r["rank"])
    return out


def build_consensus(ex, rv, top_n=60):
    """両ランカーの上位を統合し、合意状況を付ける。

    順位の絶対値はランカー間で比較できないため、各ランカー内での
    順位（小さいほど上位）を正規化して合算する。片方にしか出て
    いない遺伝子は、その分だけ不利になるよう最下位扱いで補う。
    """
    ex_rank = {}
    for r in ex:
        g = r["gene"]
        if g and (g not in ex_rank or r["rank"] < ex_rank[g]["rank"]):
            ex_rank[g] = r
    rv_rank = {}
    for r in rv:
        g = r["gene"]
        if g and (g not in rv_rank or r["rank"] < rv_rank[g]["rank"]):
            rv_rank[g] = r

    n_ex = max(len(ex_rank), 1)
    n_rv = max(len(rv_rank), 1)
    genes = set(ex_rank) | set(rv_rank)

    rows = []
    for g in genes:
        e = ex_rank.get(g)
        v = rv_rank.get(g)
        # 正規化順位 (0=最上位, 1=最下位)。欠席は 1.0。
        pe = (e["rank"] - 1) / n_ex if e else 1.0
        pv = (v["rank"] - 1) / n_rv if v else 1.0
        src = "BOTH" if (e and v) else ("Exomiser" if e else "RankVar")
        rows.append({
            "gene": g,
            "consensus": src,
            "score": (pe + pv) / 2,
            "ex_rank": e["rank"] if e else "",
            "ex_combined": e["combined"] if e else "",
            "ex_pheno": e["pheno"] if e else "",
            "moi": e["moi"] if e else "",
            "hgvs": (e["hgvs"] if e else "") or (
                f"{v['pos']} {v['ref']}>{v['alt']}" if v else ""),
            "acmg": e["acmg"] if e else "",
            "rv_rank": v["rank"] if v else "",
            "rv_phen2gene": v["phen2gene"] if v else "",
            "rv_path": v["path"] if v else "",
            "caller": v["caller"] if v else "",
            "conseq": (e["conseq"] if e else "") or (v["exonic"] if v else ""),
        })
    # BOTH を優先し、その中で統合スコア順
    rows.sort(key=lambda r: (0 if r["consensus"] == "BOTH" else 1, r["score"]))
    return rows[:top_n]


def write_sheet(ws, title, headers, rows, widths, fills=None):
    ws.cell(1, 1, title).font = TITLE_FONT
    for c, h in enumerate(headers, 1):
        cell = ws.cell(2, c, h)
        cell.fill, cell.font = HDR_FILL, HDR_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center")
    for r, row in enumerate(rows, 3):
        for c, val in enumerate(row, 1):
            cell = ws.cell(r, c, val)
            cell.border = BORDER
            cell.alignment = Alignment(vertical="center", wrap_text=(c == len(headers)))
            if fills and fills[r - 3]:
                cell.fill = fills[r - 3]
    for c, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(c)].width = w
    ws.freeze_panes = "A3"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exomiser-genes", default="")
    ap.add_argument("--exomiser-variants", default="")
    ap.add_argument("--rankvar", default="")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--hpo", default="")
    ap.add_argument("--hpo-label", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, default=60)
    ap.add_argument("--gene-annot",
                    default="/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz",
                    help="dbNSFP_gene 由来の OMIM疾患名/遺伝形式テーブル")
    ap.add_argument("--annovar-dir", default="/home/user/NGS/tools/annovar")
    ap.add_argument("--humandb", default="/home/user/NGS/tools/annovar/humandb")
    ap.add_argument("--buildver", default="hg38")
    args = ap.parse_args()

    ex = load_exomiser(args.exomiser_genes, args.exomiser_variants)
    rv = load_rankvar(args.rankvar)
    cons = build_consensus(ex, rv, args.top)

    # ---- OMIM / MOI / ClinVar / gnomAD を補完 ----
    # RankVar Excel と同じ情報源に揃える。ClinVar は rank_var.tsv にも
    # Exomiser genes.tsv にも無いため ANNOVAR で変異単位に照会する。
    ga = load_gene_annot(args.gene_annot)
    workdir = os.path.join(os.path.dirname(args.out) or ".", "_clinvar_tmp_v2")
    cands = []
    for r in ex[:args.top * 3]:
        if r["chr"] and r["start"]:
            cands.append((r["chr"], str(r["start"]), str(r["start"]), r["ref"], r["alt"]))
    for r in rv[:args.top * 3]:
        c, _, p = r["pos"].partition(":")
        if c and p:
            cands.append((c, p, p, r["ref"], r["alt"]))
    clinvar = {}
    if cands:
        clinvar = clinvar_annotate(list(dict.fromkeys(cands)), args.annovar_dir,
                                   args.humandb, args.buildver, workdir)
        print(f"[v2] ClinVar 照会: {len(clinvar)}/{len(set(cands))} 変異にヒット")

    ex_by_gene = {}
    for r in ex:
        if r["gene"] and r["gene"] not in ex_by_gene:
            ex_by_gene[r["gene"]] = r

    def cv_of(chrom, pos, ref, alt):
        return clinvar.get((str(chrom), str(pos), str(ref), str(alt)), ("", ""))

    # gnomAD は RankVar 側が変異単位で持っているので遺伝子→AF の索引を作る
    rv_af = {}
    for r in rv:
        if r["gene"] and r["gene"] not in rv_af:
            rv_af[r["gene"]] = (r["gnomad_e"], r["gnomad_g"])

    wb = openpyxl.Workbook()

    # ---- Summary ----
    ws = wb.active
    ws.title = "Summary"
    ws.cell(1, 1, f"再解析レポート Ver2 — {args.sample}").font = Font(bold=True, size=15)
    info = [
        ("検体", args.sample),
        ("HPO", args.hpo),
        ("HPO(内容)", args.hpo_label),
        ("", ""),
        ("Exomiser 遺伝子数", len(ex)),
        ("RankVar 候補数", len(rv)),
        ("両ランカーが挙げた遺伝子", sum(1 for r in cons if r["consensus"] == "BOTH")),
        ("", ""),
        ("読み方", "Consensus シートの BOTH(黄色) が最優先。両ランカーが"
                   "独立した根拠で上位に挙げた遺伝子を意味する。"),
        ("注意", "Exomiser は表現型(HPO)駆動、RankVar は Phen2Gene+ANNOVAR。"
                 "HPO を変えると両者とも順位が変わるため、HPO の妥当性が結果を左右する。"),
    ]
    for i, (k, v) in enumerate(info, 3):
        ws.cell(i, 1, k).font = Font(bold=True)
        ws.cell(i, 2, v).alignment = Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 26
    ws.column_dimensions["B"].width = 90

    # ---- Consensus ----
    ws = wb.create_sheet("Consensus")
    hdr = ["遺伝子", "合意", "Exo順位", "Exo総合", "Exo表現型", "RV順位",
           "RV Phen2Gene", "RV病原性", "gnomAD_exome", "gnomAD_genome",
           "ClinVar", "ClinVar_disease", "OMIM_disease", "MOI",
           "遺伝形式", "Caller", "変異影響", "HGVS/位置"]
    rows, fills = [], []
    for r in cons:
        e = ex_by_gene.get(r["gene"], {})
        cv = cv_of(e.get("chr", ""), e.get("start", ""), e.get("ref", ""), e.get("alt", ""))
        af_e, af_g = rv_af.get(r["gene"], ("", ""))
        omim, moi_db = gene_omim(ga, r["gene"])
        rows.append([
            r["gene"], r["consensus"], r["ex_rank"],
            round(r["ex_combined"], 4) if r["ex_combined"] != "" else "",
            round(r["ex_pheno"], 4) if r["ex_pheno"] != "" else "",
            r["rv_rank"],
            round(r["rv_phen2gene"], 4) if r["rv_phen2gene"] != "" else "",
            round(r["rv_path"], 3) if r["rv_path"] != "" else "",
            af_e, af_g, cv[0], cv[1], omim, moi_db,
            r["moi"], r["caller"], r["conseq"], r["hgvs"],
        ])
        fills.append(CONSENSUS_FILL.get(r["consensus"]))
    write_sheet(ws, f"統合ランキング — {args.sample}（黄=両ランカー合意）",
                hdr, rows,
                [14, 10, 9, 10, 11, 9, 13, 11, 13, 13, 20, 34, 40, 11, 11, 11, 22, 46], fills)

    # ---- Exomiser ----
    ws = wb.create_sheet("Exomiser")
    hdr = ["順位", "遺伝子", "総合", "表現型", "変異", "遺伝形式", "ACMG",
           "gnomAD_exome", "gnomAD_genome", "ClinVar", "ClinVar_disease",
           "OMIM_disease", "MOI", "変異影響", "GT", "位置", "HGVS"]
    rows = []
    for r in ex[:args.top]:
        cv = cv_of(r["chr"], r["start"], r["ref"], r["alt"])
        af_e, af_g = rv_af.get(r["gene"], ("", ""))
        omim, moi_db = gene_omim(ga, r["gene"])
        rows.append([r["rank"], r["gene"], round(r["combined"], 4), round(r["pheno"], 4),
                     round(r["varscore"], 3), r["moi"], r["acmg"],
                     af_e, af_g, cv[0], cv[1], omim, moi_db,
                     r["conseq"], r["gt"], r["pos"], r["hgvs"]])
    write_sheet(ws, f"Exomiser（表現型駆動）— HPO: {args.hpo}",
                hdr, rows,
                [7, 14, 9, 9, 8, 11, 22, 13, 13, 20, 34, 40, 11, 22, 8, 18, 46])

    # ---- 表現型重視 ----
    # 統合ランキングは変異スコアに引きずられ、表現型が合う遺伝子が埋もれる
    # （実測: ある症例で表現型スコア最高(0.78)の遺伝子が統合21位）。
    # 表現型スコア順の一覧を別に置き、疾患概念から候補を拾えるようにする。
    ws = wb.create_sheet("表現型重視")
    hdr = ["表現型順", "遺伝子", "表現型スコア", "変異スコア", "総合", "Exo順位",
           "遺伝形式", "ACMG", "gnomAD_exome", "gnomAD_genome",
           "ClinVar", "ClinVar_disease", "OMIM_disease", "MOI",
           "変異影響", "GT", "HGVS"]
    by_pheno = sorted([r for r in ex if r["pheno"] > 0], key=lambda r: -r["pheno"])
    rows, fills = [], []
    for i, r in enumerate(by_pheno[:args.top], 1):
        cv = cv_of(r["chr"], r["start"], r["ref"], r["alt"])
        af_e, af_g = rv_af.get(r["gene"], ("", ""))
        omim, moi_db = gene_omim(ga, r["gene"])
        rows.append([i, r["gene"], round(r["pheno"], 4), round(r["varscore"], 3),
                     round(r["combined"], 4), r["rank"], r["moi"], r["acmg"],
                     af_e, af_g, cv[0], cv[1], omim, moi_db,
                     r["conseq"], r["gt"], r["hgvs"]])
        # 表現型が高く、かつ変異も damaging なものを強調（＝両条件を満たす候補）
        fills.append(CONSENSUS_FILL["BOTH"]
                     if (r["pheno"] >= 0.6 and r["varscore"] >= 0.5) else None)
    write_sheet(ws, "表現型スコア順（黄=表現型0.6以上かつ変異0.5以上）",
                hdr, rows,
                [9, 14, 12, 11, 9, 9, 11, 22, 13, 13, 20, 34, 40, 11, 22, 8, 46], fills)

    # ---- RankVar ----
    ws = wb.create_sheet("RankVar")
    hdr = ["順位", "遺伝子", "Phen2Gene", "病原性", "領域", "変異影響", "Caller",
           "gnomAD_exome", "gnomAD_genome", "ClinVar", "ClinVar_disease",
           "OMIM_disease", "MOI", "位置", "Ref>Alt"]
    rows = []
    for r in rv[:args.top]:
        c, _, p = r["pos"].partition(":")
        cv = cv_of(c, p, r["ref"], r["alt"])
        omim, moi_db = gene_omim(ga, r["gene"])
        rows.append([r["rank"], r["gene"], round(r["phen2gene"], 4), round(r["path"], 3),
                     r["func"], r["exonic"], r["caller"], r["gnomad_e"], r["gnomad_g"],
                     cv[0], cv[1], omim, moi_db, r["pos"], f"{r['ref']}>{r['alt']}"])
    write_sheet(ws, f"RankVar（第2ランカー, DV+GATK統合）— HPO: {args.hpo}",
                hdr, rows,
                [7, 14, 11, 9, 12, 22, 11, 13, 13, 20, 34, 40, 11, 18, 14])

    wb.save(args.out)
    n_both = sum(1 for r in cons if r["consensus"] == "BOTH")
    print(f"[v2] wrote {args.out} "
          f"(Exomiser {len(ex)} / RankVar {len(rv)} / 合意 {n_both})")


if __name__ == "__main__":
    main()
