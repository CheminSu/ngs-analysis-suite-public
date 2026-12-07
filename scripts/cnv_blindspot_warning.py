#!/usr/bin/env python3
"""
cnv_blindspot_warning.py — build the "WES Read-Depth Blind Spots" warning tab.

Two purposes, per clinical request:
  1. Educate WHY low-MAPQ regions are excluded and why excluding them matters
     (they produce false homozygous deletions; not excluding inflates false
     pathogenic CNVs).
  2. WARN that excluding them creates BLIND SPOTS — clinically important genes
     that this WES read-depth analysis CANNOT assess (low-mappability /
     paralog / pseudogene), PLUS genes that WES inherently sees poorly
     (intron-rich → deep-intronic & intragenic CNV missed; CNV-rich loci;
     repeat expansions). Each row gives the reason + the orthogonal method.

Outputs (under <results_dir>/cnv/blindspots/):
  wes_blindspots.tsv      — data-driven (panel low-MAPQ ∩ clinically important
                            genes) + curated knowledge base, merged.
  wes_blindspots.html     — standalone educational tab (linked from index).
And, if --xlsx given, adds/overwrites the "WES_BlindSpots" sheet.

Usage:
  python3 cnv_blindspot_warning.py <results_dir> <sample> \
      [--xlsx PATH] [--lowmapq empirical_low_mapq.bed] \
      [--exons gencode_exons.bed.gz] [--refgenes refGenes.bed] \
      [--clingen-hi HI.bed] [--clingen-ts TS.bed]
"""
import argparse
import gzip
import os
import sys

# ── Curated knowledge base of genes WES read-depth / short-read sees poorly ──
# category: paralog (pseudogene/paralog → false or missed SNV/CNV),
#           cnv_rich (recurrent/exonic CNV, read-depth unreliable),
#           intronic (intron-rich → deep-intronic + intragenic CNV missed by WES),
#           repeat (repeat expansion → needs ExpansionHunter / long-read).
# Each: gene, disease, category, why_blind, missed_variant, recommended_method
BLINDSPOT_KB = [
    # ── paralog / pseudogene (multi-mapping → MAPQ≈0) ──
    ("PMS2", "Lynch症候群", "paralog", "PMS2CL偽遺伝子とエクソン11-15が高相同→MAPQ低下", "SNV/CNV", "long-read / PMS2特異的LR-PCR / MLPA"),
    ("CYP21A2", "先天性副腎過形成(21-OHD)", "paralog", "CYP21A1P偽遺伝子+RCCXモジュールでCNV/変換多発", "CNV/遺伝子変換", "MLPA / 特異的アッセイ"),
    ("SMN1", "脊髄性筋萎縮症(SMA)", "paralog", "SMN2とほぼ同一→exon7コピー数を深度で判定不可", "CNV(コピー数)", "MLPA / ddPCR"),
    ("NCF1", "慢性肉芽腫症(CGD)", "paralog", "NCF1B/C偽遺伝子→GTGT欠失を短鎖で誤判定", "indel/CNV", "gene-specific PCR"),
    ("STRC", "難聴 DFNB16", "paralog", "STRCP1偽遺伝子→CNV判定困難", "CNV", "MLPA / LR-PCR"),
    ("IKBKG", "無汗性外胚葉異形成/免疫不全(NEMO)", "paralog", "IKBKGP1偽遺伝子・反復→欠失判定困難", "CNV", "特異的アッセイ"),
    ("GBA", "Gaucher病/Parkinson", "paralog", "GBAP1偽遺伝子と組換えアレル", "SNV/組換え", "long-read / 特異的"),
    ("HBA1", "α-サラセミア", "cnv_rich", "HBA1/HBA2高相同+欠失多発", "CNV", "MLPA / gap-PCR"),
    ("HBA2", "α-サラセミア", "cnv_rich", "HBA1/HBA2高相同+欠失多発", "CNV", "MLPA / gap-PCR"),
    ("CYP2D6", "薬理遺伝(PGx)", "paralog", "CYP2D7/2D8偽遺伝子・ハイブリッド・CNV", "CNV/ハイブリッド", "PharmCAT補助 / long-read / TaqMan CNV"),
    ("PKD1", "常染色体顕性多発性嚢胞腎", "paralog", "exon1-33が6偽遺伝子と高相同", "SNV/CNV", "LR-PCR / long-read"),
    ("SBDS", "Shwachman-Diamond症候群", "paralog", "SBDSP1偽遺伝子・遺伝子変換", "SNV/変換", "gene-specific"),
    ("C4A", "補体C4/SLE関連", "cnv_rich", "RCCXモジュールでC4A/C4B CNV", "CNV", "MLPA / Southern"),
    ("OPN1LW", "色覚異常", "paralog", "OPN1LW/MWタンデム高相同", "CNV/再構成", "long-read"),
    ("CFH", "非典型HUS/AMD", "cnv_rich", "CFHR1-5偽遺伝子・ハイブリッド・CNV", "CNV/ハイブリッド", "MLPA"),
    # ── CNV-rich / recurrent del-dup (read-depth or NAHR-mediated) ──
    ("DMD", "Duchenne/Becker型筋ジストロフィー", "cnv_rich", "巨大遺伝子・エクソンCNVが原因の~70%", "exon CNV", "MLPA / aCGH"),
    ("PMP22", "CMT1A / HNPP", "cnv_rich", "17p12反復(LCR)介在の重複/欠失", "CNV", "MLPA"),
    ("HNF1B", "17q12欠失症候群(RCAD/MODY5)", "cnv_rich", "LCR介在の反復欠失", "CNV", "MLPA / CMA"),
    ("MECP2", "Rett症候群", "cnv_rich", "欠失/重複・末端", "CNV", "MLPA"),
    ("SHOX", "Leri-Weill / 低身長", "cnv_rich", "偽常染色体領域・エンハンサー欠失", "CNV", "MLPA"),
    ("NF1", "神経線維腫症1型", "intronic", "巨大・深部イントロン変異+微小欠失", "intronic/CNV", "RNA解析 / MLPA"),
    # ── intron-rich / deep-intronic (WES non-capture) ──
    ("CFTR", "嚢胞性線維症", "intronic", "深部イントロン(3849+10kb等)・poly-T/TG", "intronic", "targeted / RNA"),
    ("ATM", "毛細血管拡張性運動失調症", "intronic", "深部イントロンスプライス変異", "intronic", "RNA / targeted"),
    ("USH2A", "Usher症候群2型/網膜色素変性", "intronic", "深部イントロン c.7595-2144等", "intronic", "targeted / RNA"),
    ("ABCA4", "Stargardt病", "intronic", "深部イントロン変異多数", "intronic", "targeted / RNA"),
    ("BRCA2", "遺伝性乳がん卵巣がん", "intronic", "深部イントロン+大規模再構成", "intronic/CNV", "MLPA / RNA"),
    ("COL4A5", "Alport症候群", "intronic", "深部イントロン・スプライス", "intronic", "RNA"),
    # ── repeat expansion (depth/SNVでは不可視) ──
    ("FMR1", "脆弱X症候群", "repeat", "CGGリピート伸長は深度/SNVで不可視", "repeat", "ExpansionHunter / Southern / TP-PCR"),
    ("HTT", "Huntington病", "repeat", "CAGリピート伸長", "repeat", "TP-PCR / ExpansionHunter"),
    ("DMPK", "筋強直性ジストロフィー1型", "repeat", "CTGリピート伸長", "repeat", "TP-PCR"),
    ("C9orf72", "ALS/FTD", "repeat", "GGGGCCリピート伸長", "repeat", "RP-PCR"),
    ("RFC1", "CANVAS", "repeat", "AAGGGリピート(二アレル)", "repeat", "RP-PCR / long-read"),
]

KB_HEADER = ["Gene", "Disease", "Category", "Why_blind", "Missed_variant",
             "Recommended_method", "Source", "Panel_lowMAPQ_exon_frac",
             "ClinGen_HI", "ClinGen_TS"]

CATEGORY_LABEL = {
    "paralog": "パラログ/偽遺伝子(多重マップ→MAPQ低)",
    "cnv_rich": "CNV多発座位(read-depth困難/NAHR)",
    "intronic": "イントロン豊富(深部イントロン・WES非捕捉)",
    "repeat": "リピート伸長(深度/SNVで不可視)",
    "lowmapq_panel": "本パネルで低MAPQ除外(read-depth評価不能)",
}


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def load_bed_genes(path, name_col):
    """Return {chrom:[(start,end,gene)]} sorted."""
    d = {}
    if not path or not os.path.exists(path):
        return d
    with _open(path) as f:
        for ln in f:
            if ln.startswith(("#", "track")):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) <= name_col:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            d.setdefault(p[0], []).append((s, e, p[name_col]))
    for c in d:
        d[c].sort()
    return d


def load_regions(path):
    d = {}
    if not path or not os.path.exists(path):
        return d
    with _open(path) as f:
        for ln in f:
            if ln.startswith(("#", "track")):
                continue
            p = ln.rstrip("\n").split("\t")
            try:
                d.setdefault(p[0], []).append((int(p[1]), int(p[2])))
            except (ValueError, IndexError):
                continue
    for c in d:
        d[c].sort()
    return d


def _ov(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def gene_lowmapq_fraction(exons_by_gene, low_regions):
    """For each gene: fraction of its exon bp overlapping low-MAPQ regions."""
    frac = {}
    for chrom, exons in exons_by_gene.items():
        lows = low_regions.get(chrom, [])
        if not lows:
            continue
        for (s, e, g) in exons:
            elen = e - s
            if elen <= 0:
                continue
            ov = 0
            for (ls, le) in lows:
                if le <= s:
                    continue
                if ls >= e:
                    break
                ov += _ov(s, e, ls, le)
            if ov > 0:
                tot_ov, tot_len = frac.get(g, (0, 0))
                frac[g] = (tot_ov + ov, tot_len + elen)
    return {g: (o / max(t, 1)) for g, (o, t) in frac.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir")
    ap.add_argument("sample")
    ap.add_argument("--xlsx", default="")
    ap.add_argument("--lowmapq", default="/data/extradrive3/reference/mappability/empirical_low_mapq.bed")
    ap.add_argument("--exons", default="/data/extradrive3/reference/gencode/gencode_v44_exons_hg38.bed.gz")
    ap.add_argument("--clingen-hi", default="/home/user/NGS/tools/ClassifyCNV/Resources/hg38/ClinGen_haploinsufficiency_gene.bed")
    ap.add_argument("--clingen-ts", default="/home/user/NGS/tools/ClassifyCNV/Resources/hg38/ClinGen_triplosensitivity_gene.bed")
    ap.add_argument("--min-frac", type=float, default=0.30,
                    help="min low-MAPQ exon fraction to list a gene as a panel blind spot")
    args = ap.parse_args()

    outdir = os.path.join(args.results_dir, "cnv", "blindspots")
    os.makedirs(outdir, exist_ok=True)

    # ClinGen HI/TS score lookup by gene
    def load_clingen(path):
        d = {}
        if path and os.path.exists(path):
            with _open(path) as f:
                for ln in f:
                    if ln.startswith(("#", "track")):
                        continue
                    p = ln.rstrip("\n").split("\t")
                    if len(p) >= 5:
                        d[p[3]] = p[4]
        return d
    hi = load_clingen(args.clingen_hi)
    ts = load_clingen(args.clingen_ts)

    # ── data-driven: panel low-MAPQ ∩ exons → per-gene low-MAPQ exon fraction ──
    low = load_regions(args.lowmapq)
    exons = load_bed_genes(args.exons, 2 + 1) if args.exons else {}  # gene in col4 (idx3)
    panel_frac = gene_lowmapq_fraction(exons, low) if (exons and low) else {}
    # keep clinically important panel blind spots: HI/TS scored OR high fraction
    panel_rows = []
    for g, fr in sorted(panel_frac.items(), key=lambda x: -x[1]):
        is_clin = g in hi or g in ts
        if fr >= args.min_frac and is_clin:
            panel_rows.append({
                "Gene": g, "Disease": "", "Category": "lowmapq_panel",
                "Why_blind": f"本パネルでエクソンの{fr*100:.0f}%が低MAPQ→read-depth評価不能",
                "Missed_variant": "CNV/SNV(read-depth)", "Recommended_method": "MLPA/qPCR/CMA/long-read",
                "Source": "panel_data", "Panel_lowMAPQ_exon_frac": f"{fr:.2f}",
                "ClinGen_HI": hi.get(g, ""), "ClinGen_TS": ts.get(g, ""),
            })

    # ── curated KB, annotated with panel fraction + ClinGen ──
    kb_rows = []
    for (g, dis, cat, why, missed, method) in BLINDSPOT_KB:
        fr = panel_frac.get(g)
        kb_rows.append({
            "Gene": g, "Disease": dis, "Category": cat, "Why_blind": why,
            "Missed_variant": missed, "Recommended_method": method, "Source": "curated_KB",
            "Panel_lowMAPQ_exon_frac": f"{fr:.2f}" if fr is not None else "",
            "ClinGen_HI": hi.get(g, ""), "ClinGen_TS": ts.get(g, ""),
        })

    all_rows = panel_rows + kb_rows

    # ── write TSV ──
    tsv = os.path.join(outdir, "wes_blindspots.tsv")
    with open(tsv, "w") as f:
        f.write("\t".join(KB_HEADER) + "\n")
        for r in all_rows:
            f.write("\t".join(str(r.get(h, "")) for h in KB_HEADER) + "\n")
    print(f"wes_blindspots.tsv: {len(panel_rows)} panel blind-spot genes + {len(kb_rows)} curated KB → {tsv}")

    # ── write standalone HTML tab ──
    write_html(os.path.join(outdir, "wes_blindspots.html"), args.sample, panel_rows, kb_rows)

    # ── xlsx sheet ──
    if args.xlsx and os.path.exists(args.xlsx):
        add_xlsx_sheet(args.xlsx, all_rows)


def write_html(path, sample, panel_rows, kb_rows):
    def rows_html(rows):
        out = []
        for r in rows:
            cat = CATEGORY_LABEL.get(r["Category"], r["Category"])
            clin = " / ".join(x for x in [
                f"HI={r['ClinGen_HI']}" if r["ClinGen_HI"] else "",
                f"TS={r['ClinGen_TS']}" if r["ClinGen_TS"] else ""] if x)
            out.append(
                f"<tr><td><b>{r['Gene']}</b></td><td>{r['Disease']}</td>"
                f"<td>{cat}</td><td>{r['Why_blind']}</td>"
                f"<td>{r['Missed_variant']}</td><td>{r['Recommended_method']}</td>"
                f"<td>{r['Panel_lowMAPQ_exon_frac']}</td><td>{clin}</td></tr>")
        return "\n".join(out)
    html = f"""<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">
<title>WES Read-Depth 盲点 / 注意喚起 — {sample}</title>
<style>
body{{font-family:sans-serif;margin:24px;color:#222;line-height:1.6}}
h1{{font-size:20px}} h2{{font-size:16px;margin-top:24px;border-left:5px solid #c0392b;padding-left:8px}}
.warn{{background:#fdecea;border:1px solid #e74c3c;padding:12px 16px;border-radius:6px}}
.why{{background:#eaf2fb;border:1px solid #3498db;padding:12px 16px;border-radius:6px}}
table{{border-collapse:collapse;width:100%;font-size:13px;margin-top:8px}}
th,td{{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top}}
th{{background:#34495e;color:#fff}} tr:nth-child(even){{background:#f7f7f7}}
.cat-paralog{{}} small{{color:#666}}
</style></head><body>
<p><a href="../../index.html">&#8592; Index</a></p>
<h1>WES Read-Depth 盲点と注意喚起 — {sample}</h1>

<div class="why">
<b>なぜ低MAPQ領域を除外するのか / 除外が大切な理由</b><br>
リードが反復配列・パラログ・偽遺伝子・ALT contig に<b>多重マッピング(MAPQ≈0)</b>する領域では、
MAPQフィルタ後のread-depthが0に落ち、CNVコーラーが<b>偽のホモ接合欠失</b>を生成します。
低MAPQアーティファクトが DEL の大半を占めることがあり、
除外前は <b>偽の P1×7 / P2×58</b> が「病的CNV」として表示されていました。
これらを除外することで<b>偽陽性を防ぎ</b>、本当に確からしいCNVだけを残せます。
</div>

<div class="warn" style="margin-top:12px">
<b>⚠ ただし「除外＝見えていない盲点」です。</b>
低MAPQで除外した領域や、WESが原理的に苦手とする遺伝子(パラログ/CNV多発/イントロン豊富/
リピート伸長)は、<b>本解析のSNV・CNVでは評価できていません</b>。
これらの遺伝子が臨床的に疑われる場合は、<b>下記の直交検査</b>(MLPA/qPCR/ddPCR/CMA/long-read/
RNA解析/ExpansionHunter等)に進んでください。「変異なし＝陰性」ではなく「<b>本法では評価不能</b>」です。
</div>

<h2>① 本パネルで低MAPQ除外された臨床重要遺伝子(データ駆動)</h2>
<small>本キット(同一条件)のエクソンが30%以上低MAPQ かつ ClinGen HI/TS 登録遺伝子</small>
<table><tr><th>Gene</th><th>疾患</th><th>分類</th><th>盲点の理由</th><th>見落とすvariant</th>
<th>推奨確認法</th><th>低MAPQ exon率</th><th>ClinGen</th></tr>
{rows_html(panel_rows) or '<tr><td colspan="8">該当なし</td></tr>'}
</table>

<h2>② 既知のWES盲点遺伝子(知識ベース) — 本解析で見えにくい代表例</h2>
<small>パラログ/偽遺伝子・CNV多発座位・イントロン豊富・リピート伸長。「低MAPQ exon率」が
入っている遺伝子は本パネルでも実際に低MAPQが確認されたもの。</small>
<table><tr><th>Gene</th><th>疾患</th><th>分類</th><th>盲点の理由</th><th>見落とすvariant</th>
<th>推奨確認法</th><th>低MAPQ exon率</th><th>ClinGen</th></tr>
{rows_html(kb_rows)}
</table>

<p><small>生成: cnv_blindspot_warning.py / 低MAPQ源: empirical_low_mapq.bed(同一キット panel由来)。
</small></p>
</body></html>"""
    with open(path, "w") as f:
        f.write(html)
    print(f"wes_blindspots.html → {path}")


def add_xlsx_sheet(xlsx_path, rows):
    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill, Alignment
    except ImportError:
        print("  openpyxl unavailable — skipping xlsx sheet", file=sys.stderr)
        return
    wb = openpyxl.load_workbook(xlsx_path)
    name = "WES_BlindSpots"
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    # banner
    ws.append(["WES Read-Depth 盲点と注意喚起 — 低MAPQ除外の理由と、本解析で見えない遺伝子"])
    ws.append(["なぜ除外: 低MAPQ(反復/パラログ/ALT多重マップ)→read-depth偽欠失(本検体126件/偽P1×7・P2×58)。除外で偽陽性防止。"])
    ws.append(["⚠盲点: 除外領域・パラログ/CNV多発/イントロン豊富/リピート伸長は本法で評価不能。疑い時は直交検査(MLPA/qPCR/CMA/long-read/RNA/ExpansionHunter)へ。陰性ではなく評価不能。"])
    ws.append([])
    ws.append(KB_HEADER)
    for r in rows:
        ws.append([str(r.get(h, "")) for h in KB_HEADER])
    # style
    ws["A1"].font = Font(bold=True, size=13, color="C0392B")
    for c in range(1, 4):
        ws.cell(row=c, column=1)
    hdr_row = 5
    for col in range(1, len(KB_HEADER) + 1):
        cell = ws.cell(row=hdr_row, column=col)
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="34495E")
    widths = [12, 26, 20, 40, 16, 28, 12, 12, 10, 10]
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = w
    # move sheet near CNV sheets if possible
    try:
        pos = wb.sheetnames.index("CNV_Tier") + 1
        wb.move_sheet(name, offset=-(len(wb.sheetnames) - 1 - pos))
    except (ValueError, Exception):
        pass
    wb.save(xlsx_path)
    print(f"  xlsx sheet '{name}' added ({len(rows)} genes) → {xlsx_path}")


if __name__ == "__main__":
    main()
