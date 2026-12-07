#!/usr/bin/env python3
"""
CNV Notable Calls HTML Report — CNVkit + GATK gCNV
Trio-aware, UCSC-linked, gene-annotated, ClassifyCNV-integrated.
"""
import argparse, gzip, os, sys, re
from collections import defaultdict
from datetime import datetime
from pathlib import Path

# ---------------------------------------------------------------------------
# Gene interval tree (simple, no external deps)
# ---------------------------------------------------------------------------
class GeneIndex:
    """Chromosome-binned gene lookup (bin size = 1 Mb)."""
    BIN = 1_000_000

    def __init__(self):
        self.bins = defaultdict(lambda: defaultdict(list))  # chrom -> bin -> [(s,e,name)]

    def add(self, chrom, start, end, name):
        for b in range(start // self.BIN, end // self.BIN + 1):
            self.bins[chrom][b].append((start, end, name))

    def query(self, chrom, start, end):
        genes = set()
        for b in range(start // self.BIN, end // self.BIN + 1):
            for gs, ge, gn in self.bins[chrom].get(b, []):
                if gs < end and ge > start:
                    genes.add(gn)
        return sorted(genes)

    @classmethod
    def from_gtf(cls, gtf_path):
        idx = cls()
        opener = gzip.open if str(gtf_path).endswith(".gz") else open
        n = 0
        with opener(gtf_path, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 9 or parts[2] != "gene":
                    continue
                chrom = parts[0] if parts[0].startswith("chr") else "chr" + parts[0]
                start, end = int(parts[3]), int(parts[4])
                m = re.search(r'gene_name "([^"]+)"', parts[8])
                if m:
                    idx.add(chrom, start, end, m.group(1))
                    n += 1
        print(f"  Gene index: {n} genes loaded", file=sys.stderr)
        return idx


# ---------------------------------------------------------------------------
# Parse CNVkit call.cns
# ---------------------------------------------------------------------------
def parse_cnvkit_cns(filepath):
    calls = []
    with open(filepath) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            p = line.strip().split("\t")
            rec = dict(zip(header, p))
            cn = int(float(rec["cn"]))
            if cn == 2:
                continue
            calls.append({
                "chrom": rec["chromosome"], "start": int(rec["start"]),
                "end": int(rec["end"]), "cn": cn,
                "log2": float(rec["log2"]),
                "probes": int(float(rec["probes"])),
                "depth": float(rec["depth"]),
                "weight": float(rec["weight"]),
            })
    return calls


# ---------------------------------------------------------------------------
# Parse GATK gCNV VCF
# ---------------------------------------------------------------------------
def parse_gcnv_vcf(filepath):
    calls = []
    opener = gzip.open if str(filepath).endswith(".gz") else open
    with opener(filepath, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            chrom, pos, vid, ref, alt = parts[0], int(parts[1]), parts[2], parts[3], parts[4]
            if alt == ".":
                continue
            qual = float(parts[5]) if parts[5] != "." else 0
            filt = parts[6]
            info = parts[7]
            fmt_keys = parts[8].split(":")
            fmt_vals = parts[9].split(":")
            fmt = dict(zip(fmt_keys, fmt_vals))

            end_m = re.search(r"END=(\d+)", info)
            end = int(end_m.group(1)) if end_m else pos + 1
            nexon_m = re.search(r"NUM_EXONS=(\d+)", info)
            num_exons = int(nexon_m.group(1)) if nexon_m else 0

            cn = int(fmt.get("CN", "2"))
            gt = fmt.get("GT", ".")
            qs = float(fmt.get("QS", "0"))

            svtype = "DEL" if "<DEL>" in alt else "DUP" if "<DUP>" in alt else alt.strip("<>")
            calls.append({
                "chrom": chrom, "start": pos, "end": end,
                "cn": cn, "gt": gt, "qs": qs, "qual": qual,
                "filter": filt, "svtype": svtype,
                "num_exons": num_exons, "id": vid,
            })
    return calls


# ---------------------------------------------------------------------------
# ClassifyCNV loader
# ---------------------------------------------------------------------------
def load_classifycnv(scoresheets):
    """Load ClassifyCNV scoresheets into a lookup dict keyed by (chrom, start, end, type)."""
    db = {}
    for fp in scoresheets:
        if not os.path.exists(fp):
            continue
        with open(fp) as f:
            header = f.readline().strip().split("\t")
            ci = {h: i for i, h in enumerate(header)}
            for line in f:
                p = line.strip().split("\t")
                chrom = p[ci["Chromosome"]]
                start = int(p[ci["Start"]])
                end = int(p[ci["End"]])
                svtype = p[ci["Type"]]
                classify = p[ci["Classification"]]
                score = p[ci["Total score"]]
                ds_genes = p[ci.get("Known or predicted dosage-sensitive genes", -1)] if "Known or predicted dosage-sensitive genes" in ci else ""
                all_genes = p[ci.get("All protein coding genes", -1)] if "All protein coding genes" in ci else ""
                db[(chrom, start, end, svtype)] = {
                    "classification": classify, "score": score,
                    "ds_genes": ds_genes, "all_genes": all_genes,
                }
    return db


# ---------------------------------------------------------------------------
# Trio overlap
# ---------------------------------------------------------------------------
def overlap_frac(a_start, a_end, b_start, b_end):
    ov = max(0, min(a_end, b_end) - max(a_start, b_start))
    size = a_end - a_start
    return ov / size if size > 0 else 0


def find_parent_match(cnv, parent_calls, min_overlap=0.3):
    """Find best matching parent CNV (same direction)."""
    is_del = cnv["cn"] < 2
    best = None
    best_frac = 0
    for pc in parent_calls:
        pc_is_del = pc["cn"] < 2
        if pc_is_del != is_del:
            continue
        if pc["chrom"] != cnv["chrom"]:
            continue
        frac = overlap_frac(cnv["start"], cnv["end"], pc["start"], pc["end"])
        if frac > best_frac:
            best_frac = frac
            best = pc
    if best_frac >= min_overlap:
        return best
    return None


# ---------------------------------------------------------------------------
# Suspicion logic
# ---------------------------------------------------------------------------
def flag_suspicious(cnv, sex="unknown", tool="cnvkit"):
    """Return (is_suspicious, reason) for a CNV call."""
    chrom = cnv["chrom"]
    cn = cnv["cn"]
    size = cnv["end"] - cnv["start"]
    flags = []

    # Male chrX/Y hemizygous is normal
    if sex == "male" and chrom == "chrX" and cn == 1 and size > 50_000_000:
        flags.append("male chrX hemizygous (normal)")
    if sex == "female" and chrom == "chrY" and cn == 0:
        flags.append("female chrY (normal)")

    # Very low probe count
    probes = cnv.get("probes", cnv.get("num_exons", 0))
    if probes <= 4:
        flags.append(f"low probes ({probes})")

    # Extreme log2 with depth — likely mapping artifact
    if tool == "cnvkit":
        log2 = cnv.get("log2", 0)
        if abs(log2) > 15:
            flags.append("extreme log2 (artifact?)")

    # gCNV low QS
    if tool == "gcnv":
        qs = cnv.get("qs", 0)
        if qs < 20:
            flags.append(f"low QS ({qs:.0f})")

    return flags


# ---------------------------------------------------------------------------
# HTML helpers
# ---------------------------------------------------------------------------
def ucsc_link(chrom, start, end):
    size = end - start
    pad = max(int(size * 0.1), 1000)
    s, e = max(0, start - pad), end + pad
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={chrom}:{s}-{e}"

def igv_link(chrom, start, end):
    size = end - start
    pad = max(int(size * 0.05), 500)
    s, e = max(0, start - pad), end + pad
    return f"http://localhost:60151/goto?locus={chrom}:{s}-{e}"


def fmt_size(size):
    if size >= 1_000_000: return f"{size/1_000_000:.2f} Mb"
    if size >= 1_000: return f"{size/1_000:.1f} kb"
    return f"{size} bp"


def fmt_cn_type(cn):
    if cn == 0: return "HomDel"
    if cn == 1: return "HetDel"
    if cn == 3: return "Dup"
    if cn >= 4: return f"Amp(CN{cn})"
    return f"CN{cn}"


def fmt_gt(gt):
    if not gt or gt == ".":
        return "-"
    return gt


# ---------------------------------------------------------------------------
# Build HTML
# ---------------------------------------------------------------------------
CSS = """
:root { --bg:#f8f9fa; --card:#fff; --border:#dee2e6; --text:#212529; --muted:#6c757d; }
* { box-sizing:border-box; margin:0; padding:0; }
body { font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;
       background:var(--bg); color:var(--text); line-height:1.5; padding:24px; }
h1 { font-size:1.6rem; margin-bottom:4px; }
h2 { font-size:1.25rem; margin:28px 0 8px; border-bottom:2px solid var(--border); padding-bottom:6px; }
h3 { font-size:1.05rem; margin:16px 0 6px; }
.sub { color:var(--muted); font-size:.9rem; margin-bottom:16px; }
.grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(120px,1fr)); gap:10px; margin-bottom:20px; }
.card { background:var(--card); border:1px solid var(--border); border-radius:8px; padding:10px 14px; text-align:center; }
.card .n { font-size:1.7rem; font-weight:700; }
.card .l { font-size:.78rem; color:var(--muted); }
.card.dn { border-color:#e8590c; background:#fff4e6; }
.card.dn .n { color:#e8590c; }
table { width:100%; border-collapse:collapse; font-size:.82rem; background:var(--card);
        border-radius:8px; overflow:hidden; box-shadow:0 1px 3px rgba(0,0,0,.08); margin-bottom:16px; }
thead { background:#f1f3f5; }
th { padding:7px 10px; text-align:left; font-weight:600; white-space:nowrap; }
td { padding:6px 10px; border-top:1px solid #f1f3f5; }
tbody tr:hover { background:#f8f9fa; }
a { color:#1971c2; text-decoration:none; font-family:Consolas,'SFMono-Regular',monospace; font-size:.8rem; }
a:hover { text-decoration:underline; }
tr.del { border-left:3px solid #e03131; }
tr.dup { border-left:3px solid #364fc7; }
tr.suspect { background:#f1f3f5 !important; color:#868e96; }
tr.suspect td { color:#868e96; }
tr.suspect a { color:#868e96; }
tr.denovo { background:#fff3bf !important; }
tr.denovo:hover { background:#ffe8a3 !important; }
.type-c { font-weight:700; }
tr.del .type-c { color:#e03131; }
tr.dup .type-c { color:#364fc7; }
tr.suspect .type-c { color:#868e96; }
.inh { font-weight:600; }
.genes { font-size:.75rem; max-width:280px; word-break:break-all; }
.ds { color:#d9480f; font-weight:600; }
.igv-btn { font-size:.65rem; color:#e67e22; text-decoration:none; border:1px solid #e67e22; padding:1px 5px; border-radius:8px; margin-left:4px; white-space:nowrap; }
.igv-btn:hover { background:#e67e22; color:white; }
.badge { display:inline-block; font-size:.7rem; padding:1px 6px; border-radius:10px; font-weight:600; margin-left:6px; }
.b-prob { background:#d0ebff; color:#1864ab; }
.b-mom  { background:#ffe3e3; color:#c92a2a; }
.b-dad  { background:#d3f9d8; color:#2b8a3e; }
.legend { display:flex; gap:14px; flex-wrap:wrap; font-size:.78rem; color:var(--muted); margin-bottom:10px; }
.leg-s { width:14px; height:14px; border-radius:3px; border:1px solid #ccc; display:inline-block; vertical-align:middle; margin-right:3px; }
.fbar { margin-bottom:10px; display:flex; gap:6px; flex-wrap:wrap; }
.fbtn { padding:3px 10px; border:1px solid var(--border); border-radius:14px; background:var(--card);
        cursor:pointer; font-size:.78rem; }
.fbtn.on { background:#228be6; color:#fff; border-color:#228be6; }
footer { margin-top:36px; font-size:.73rem; color:var(--muted); text-align:center; }
.tab-bar { display:flex; gap:0; margin-bottom:0; }
.tab { padding:8px 20px; cursor:pointer; border:1px solid var(--border); border-bottom:none;
       background:#f1f3f5; font-size:.85rem; border-radius:8px 8px 0 0; }
.tab.active { background:var(--card); font-weight:600; border-bottom:1px solid var(--card); margin-bottom:-1px; }
.tab-content { border:1px solid var(--border); border-radius:0 8px 8px 8px; background:var(--card); padding:16px; }
.tab-pane { display:none; }
.tab-pane.active { display:block; }
/* Guide section */
.guide-toggle { cursor:pointer; display:inline-flex; align-items:center; gap:6px; padding:8px 16px;
                 background:#e7f5ff; border:1px solid #74c0fc; border-radius:8px; font-size:.88rem;
                 font-weight:600; color:#1864ab; margin-bottom:16px; user-select:none; }
.guide-toggle:hover { background:#d0ebff; }
.guide-toggle .arrow { transition:transform .2s; display:inline-block; }
.guide-toggle.open .arrow { transform:rotate(90deg); }
.guide-box { display:none; background:var(--card); border:1px solid var(--border); border-radius:8px;
             padding:20px 24px; margin-bottom:20px; box-shadow:0 1px 4px rgba(0,0,0,.06); }
.guide-box.open { display:block; }
.guide-box h3 { color:#1864ab; margin:18px 0 6px; font-size:.95rem; border-bottom:1px solid #e9ecef; padding-bottom:4px; }
.guide-box h3:first-child { margin-top:0; }
.guide-box p, .guide-box li { font-size:.84rem; line-height:1.6; }
.guide-box ul { margin:6px 0 10px 20px; }
.guide-box table { font-size:.8rem; }
.guide-box th { font-size:.78rem; }
.guide-box td { font-size:.8rem; }
.status-ok  { color:#2b8a3e; font-weight:700; }
.status-warn { color:#e8590c; font-weight:700; }
.status-err { color:#c92a2a; font-weight:700; }
.color-sample { display:inline-block; width:40px; height:16px; border-radius:3px; vertical-align:middle; margin-right:4px; }
"""

JS = """
function filterTbl(id,cls,btn){
  var rows=document.querySelectorAll('#'+id+' tbody tr');
  rows.forEach(function(r){r.style.display=(cls==='all'||r.classList.contains(cls))?'':'none';});
  btn.parentElement.querySelectorAll('.fbtn').forEach(function(b){b.classList.remove('on');});
  btn.classList.add('on');
}
function showTab(group,idx){
  document.querySelectorAll('.tp-'+group).forEach(function(p,i){
    p.classList.toggle('active',i===idx);
  });
  document.querySelectorAll('.tb-'+group).forEach(function(t,i){
    t.classList.toggle('active',i===idx);
  });
}
function toggleGuide(){
  var btn=document.getElementById('guide-btn');
  var box=document.getElementById('guide-box');
  btn.classList.toggle('open');
  box.classList.toggle('open');
}
"""


def build_cnv_row(cnv, proband_sex, parent_m_match, parent_f_match, gene_idx, classifycnv_db, tool):
    chrom, start, end, cn = cnv["chrom"], cnv["start"], cnv["end"], cnv["cn"]
    size = end - start
    svtype = "DEL" if cn < 2 else "DUP"
    link = ucsc_link(chrom, start, end)
    region = f"{chrom}:{start:,}-{end:,}"

    # Flags
    flags = flag_suspicious(cnv, sex=proband_sex, tool=tool)
    is_suspect = len(flags) > 0

    # Inheritance
    m_match = find_parent_match(cnv, parent_m_match)
    f_match = find_parent_match(cnv, parent_f_match)
    if m_match is None and f_match is None:
        inh = "de novo"
    elif m_match and f_match:
        inh = "both"
    elif m_match:
        inh = "mat"
    else:
        inh = "pat"

    # Parent GT/CN
    m_cn = f"CN{m_match['cn']}" if m_match else "-"
    f_cn = f"CN{f_match['cn']}" if f_match else "-"
    if tool == "gcnv":
        m_gt = fmt_gt(m_match["gt"]) if m_match else "-"
        f_gt = fmt_gt(f_match["gt"]) if f_match else "-"
        m_info = f"{m_gt} ({m_cn})" if m_match else "-"
        f_info = f"{f_gt} ({f_cn})" if f_match else "-"
    else:
        m_info = m_cn
        f_info = f_cn

    # Genes
    genes = gene_idx.query(chrom, start, end) if gene_idx else []
    # ClassifyCNV lookup
    ccnv = classifycnv_db.get((chrom, start, end, svtype))
    ds_genes_str = ""
    classify_str = ""
    if ccnv:
        classify_str = ccnv["classification"]
        ds_genes_str = ccnv["ds_genes"]

    # Top 5 genes for display, DS genes highlighted
    ds_set = set(g.strip() for g in ds_genes_str.split(",")) if ds_genes_str else set()
    gene_display = []
    # DS genes first
    for g in genes:
        if g in ds_set:
            gene_display.insert(0, f'<span class="ds">{g}</span>')
        elif len(gene_display) < 8:
            gene_display.append(g)
    if len(genes) > 8:
        gene_display.append(f"<i>+{len(genes)-8}</i>")
    gene_html = ", ".join(gene_display) if gene_display else "-"

    # Row classes
    cls = []
    cls.append("del" if cn < 2 else "dup")
    if is_suspect:
        cls.append("suspect")
    elif inh == "de novo":
        cls.append("denovo")

    # Tool-specific columns
    if tool == "cnvkit":
        extra_cols = f'<td>{cnv["probes"]}</td><td>{cnv.get("log2",0):+.2f}</td>'
    else:
        extra_cols = f'<td>{cnv["num_exons"]}</td><td>{cnv.get("qs",0):.0f}</td><td>{cnv.get("filter",".")}</td>'

    note_parts = []
    if classify_str:
        note_parts.append(classify_str)
    if flags:
        note_parts.append("; ".join(flags))
    note = "; ".join(note_parts) if note_parts else ""

    igv = igv_link(chrom, start, end)
    return f"""<tr class="{' '.join(cls)}">
  <td><a href="{link}" target="_blank">{region}</a> <a href="{igv}" target="_blank" class="igv-btn" title="IGVで開く">IGV</a></td>
  <td class="type-c">{fmt_cn_type(cn)}</td>
  <td>{cn}</td>
  <td>{fmt_size(size)}</td>
  {extra_cols}
  <td>{m_info}</td>
  <td>{f_info}</td>
  <td class="inh">{inh}</td>
  <td class="genes">{gene_html}</td>
  <td>{note}</td>
</tr>"""


def build_tool_section(proband_calls, mother_calls, father_calls, proband_sex,
                       gene_idx, ccnv_db, tool, table_id):
    if not proband_calls:
        return "<p>No notable CNV calls.</p>"

    # Sort: de novo first, then by size desc
    def sort_key(c):
        m = find_parent_match(c, mother_calls)
        f2 = find_parent_match(c, father_calls)
        dn = 0 if (m is None and f2 is None) else 1
        suspect = 1 if flag_suspicious(c, proband_sex, tool) else 0
        return (suspect, dn, -(c["end"] - c["start"]))

    proband_calls.sort(key=sort_key)

    if tool == "cnvkit":
        extra_th = "<th>Probes</th><th>log2</th>"
    else:
        extra_th = "<th>Exons</th><th>QS</th><th>Filter</th>"

    rows = "\n".join(
        build_cnv_row(c, proband_sex, mother_calls, father_calls, gene_idx, ccnv_db, tool)
        for c in proband_calls
    )

    n_dn = sum(1 for c in proband_calls
               if find_parent_match(c, mother_calls) is None and find_parent_match(c, father_calls) is None
               and not flag_suspicious(c, proband_sex, tool))

    return f"""<div class="fbar">
  <button class="fbtn on" onclick="filterTbl('{table_id}','all',this)">All ({len(proband_calls)})</button>
  <button class="fbtn" onclick="filterTbl('{table_id}','denovo',this)">De Novo ({n_dn})</button>
  <button class="fbtn" onclick="filterTbl('{table_id}','del',this)">DEL</button>
  <button class="fbtn" onclick="filterTbl('{table_id}','dup',this)">DUP</button>
  <button class="fbtn" onclick="filterTbl('{table_id}','suspect',this)">Suspect</button>
</div>
<table id="{table_id}">
<thead><tr>
  <th>Region (UCSC)</th><th>Type</th><th>CN</th><th>Size</th>
  {extra_th}
  <th>Mother</th><th>Father</th><th>Inh</th><th>Genes</th><th>Note</th>
</tr></thead>
<tbody>
{rows}
</tbody>
</table>"""


# ---------------------------------------------------------------------------
# PARENT section: simple table for mother/father CNVs
# ---------------------------------------------------------------------------
def build_parent_table(calls, gene_idx, tool, label):
    if not calls:
        return f"<p>{label}: no notable calls.</p>"
    calls.sort(key=lambda c: (-(c["end"]-c["start"]),))
    rows = []
    for c in calls:
        chrom, start, end, cn = c["chrom"], c["start"], c["end"], c["cn"]
        link = ucsc_link(chrom, start, end)
        region = f"{chrom}:{start:,}-{end:,}"
        genes = gene_idx.query(chrom, start, end) if gene_idx else []
        gene_str = ", ".join(genes[:5]) + (f" +{len(genes)-5}" if len(genes) > 5 else "") if genes else "-"
        cls = "del" if cn < 2 else "dup"
        if tool == "cnvkit":
            extra = f'<td>{c["probes"]}</td><td>{c.get("log2",0):+.2f}</td>'
        else:
            extra = f'<td>{c["num_exons"]}</td><td>{c.get("qs",0):.0f}</td>'
        igv = igv_link(chrom, start, end)
        rows.append(f'<tr class="{cls}"><td><a href="{link}" target="_blank">{region}</a> <a href="{igv}" target="_blank" class="igv-btn" title="IGVで開く">IGV</a></td>'
                    f'<td class="type-c">{fmt_cn_type(cn)}</td><td>{cn}</td>'
                    f'<td>{fmt_size(end-start)}</td>{extra}<td class="genes">{gene_str}</td></tr>')
    extra_th = "<th>Probes</th><th>log2</th>" if tool == "cnvkit" else "<th>Exons</th><th>QS</th>"
    return f"""<table><thead><tr><th>Region (UCSC)</th><th>Type</th><th>CN</th><th>Size</th>{extra_th}<th>Genes</th></tr></thead>
<tbody>{"".join(rows)}</tbody></table>"""


# ---------------------------------------------------------------------------
# Guide section
# ---------------------------------------------------------------------------
def build_guide_section(args, ck_t, ck_dn, ck_s, gn_t, gn_dn, gn_s,
                        cnvkit_data, gcnv_data):
    """Build the collapsible CNV解析の見方ガイド section."""

    # CN distribution for gCNV (proband)
    gcnv_proband = gcnv_data.get(args.proband, [])
    cn_dist = defaultdict(int)
    for c in gcnv_proband:
        cn_dist[c["cn"]] += 1
    cn_dist_rows = ""
    for cn_val in sorted(cn_dist.keys()):
        label = {0: "HomDel", 1: "HetDel", 3: "Dup", 4: "Amp"}.get(cn_val, f"CN{cn_val}")
        cn_dist_rows += f"<tr><td>CN={cn_val} ({label})</td><td>{cn_dist[cn_val]}</td></tr>\n"

    # CN distribution for gCNV mother/father
    gcnv_mother = gcnv_data.get(args.mother, [])
    gcnv_father = gcnv_data.get(args.father, [])
    cn_m_dist = defaultdict(int)
    cn_f_dist = defaultdict(int)
    for c in gcnv_mother:
        cn_m_dist[c["cn"]] += 1
    for c in gcnv_father:
        cn_f_dist[c["cn"]] += 1

    # Tool status rows
    has_cnvkit = bool(cnvkit_data)
    has_gcnv = bool(gcnv_data)
    ck_m = len(cnvkit_data.get(args.mother, [])) if cnvkit_data else 0
    ck_f = len(cnvkit_data.get(args.father, [])) if cnvkit_data else 0

    return f"""
<div class="guide-toggle" id="guide-btn" onclick="toggleGuide()">
  <span class="arrow">&#9654;</span> CNV解析の見方ガイド
</div>
<div class="guide-box" id="guide-box">

<h3>1. パイプライン概要</h3>
<p>本レポートは、WGS Trioデータに対して複数のCNV検出ツールを実行した結果を統合的に表示します。
各ツールは異なるアルゴリズムを用いており、得意とするCNVサイズや種類が異なります。</p>

<table>
<thead><tr><th>ツール</th><th>状態</th><th>検出数 (proband)</th><th>説明</th></tr></thead>
<tbody>
<tr>
  <td><strong>CNVkit 0.9.12</strong></td>
  <td class="{'status-ok' if has_cnvkit else 'status-err'}">{'実行済' if has_cnvkit else '未実行'}</td>
  <td>{ck_t if has_cnvkit else '-'}</td>
  <td>WES/WGS両対応。リードデプスベースのCNV検出。PoN(Panel of Normals)参照で偽陽性を低減。
  segment --drop-outliers=4 で外れ値を除外。segmetrics --ci で信頼区間付き。</td>
</tr>
<tr>
  <td><strong>GATK gCNV 4.6.2</strong></td>
  <td class="{'status-ok' if has_gcnv else 'status-err'}">{'実行済' if has_gcnv else '未実行'}</td>
  <td>{gn_t if has_gcnv else '-'}</td>
  <td>GATKスタック統合のCNV検出。ベイズモデルでコピー数推定。コホート解析で精度向上。
  セグメンタル重複領域を除外してノイズ低減。</td>
</tr>
<tr>
  <td><strong>ClinCNV</strong></td>
  <td class="status-warn">別レポート</td>
  <td>-</td>
  <td>臨床向けCNV検出。TSV出力のためAnnotSV非対応。結果は別途確認。</td>
</tr>
<tr>
  <td><strong>ExomeDepth</strong></td>
  <td class="status-warn">0検出</td>
  <td>0</td>
  <td>WES特化、ベータ-二項分布モデル。WGSデータでは感度が低い場合あり。</td>
</tr>
<tr>
  <td><strong>CNV Ensemble</strong></td>
  <td class="status-ok">実行済</td>
  <td>-</td>
  <td>複数ツール結果の統合。2つ以上のツールで検出された領域を高信頼とする。</td>
</tr>
<tr>
  <td><strong>ClassifyCNV</strong></td>
  <td class="status-ok">実行済</td>
  <td>-</td>
  <td>ACMG基準に基づくCNVの臨床的意義分類（Pathogenic, Likely Pathogenic, VUS, Benign等）。</td>
</tr>
</tbody>
</table>

<h3>2. レポートの読み方</h3>
<p>このレポートは <strong>CNVkit</strong> と <strong>GATK gCNV</strong> の2つのタブで構成されています。
各タブにはProband（発端者）のCNVコール一覧と、両親のCNVコールが表示されます。</p>

<h3>3. 色の意味</h3>
<table>
<thead><tr><th>色</th><th>意味</th><th>説明</th></tr></thead>
<tbody>
<tr><td><span class="color-sample" style="background:#fff3bf;border:1px solid #e8590c"></span></td>
    <td><strong>黄色（De novo）</strong></td>
    <td>両親のいずれにも見られない新規CNV。臨床的に最も重要。両親と30%以上の相互オーバーラップがない場合にde novoと判定。</td></tr>
<tr><td><span class="color-sample" style="background:#f1f3f5;border:1px solid #adb5bd"></span></td>
    <td><strong>灰色（Suspect）</strong></td>
    <td>偽陽性の疑いがあるコール。以下の条件で判定: プローブ数≦4、極端なlog2値(|log2|&gt;15)、低品質スコア(QS&lt;20)、男性chrX/Yの正常ヘミ接合。</td></tr>
<tr><td><span class="color-sample" style="background:#fff5f5;border:2px solid #e03131"></span></td>
    <td><strong>赤ボーダー（DEL）</strong></td>
    <td>コピー数喪失（Deletion）。CN=0はホモ接合型欠失、CN=1はヘテロ接合型欠失。</td></tr>
<tr><td><span class="color-sample" style="background:#f0f4ff;border:2px solid #364fc7"></span></td>
    <td><strong>青ボーダー（DUP）</strong></td>
    <td>コピー数増加（Duplication）。CN=3は1コピー増、CN≧4は増幅（Amplification）。</td></tr>
</tbody>
</table>

<h3>4. カラムの説明</h3>
<table>
<thead><tr><th>カラム</th><th>説明</th></tr></thead>
<tbody>
<tr><td><strong>Region (UCSC)</strong></td><td>CNVのゲノム座標（chr:start-end）。クリックするとUCSC Genome Browserで該当領域を表示。前後10%のパディング付き。</td></tr>
<tr><td><strong>Type</strong></td><td>CNVの種類。HomDel=ホモ欠失, HetDel=ヘテロ欠失, Dup=重複, Amp=増幅。</td></tr>
<tr><td><strong>CN</strong></td><td>推定コピー数。正常=2（常染色体）。0-1=欠失、3+=重複/増幅。</td></tr>
<tr><td><strong>Size</strong></td><td>CNV領域のサイズ。bp, kb, Mb単位で表示。</td></tr>
<tr><td><strong>Probes/Exons</strong></td><td>CNVkit: 領域内のプローブ数。gCNV: 領域内のエクソン数。多いほど信頼性が高い。</td></tr>
<tr><td><strong>log2 (CNVkit)</strong></td><td>log2比。正常=0、DEL&lt;0、DUP&gt;0。|log2|&gt;15は偽陽性の疑い。</td></tr>
<tr><td><strong>QS (gCNV)</strong></td><td>品質スコア（Quality Score）。高いほど信頼性が高い。QS&lt;20は低品質。</td></tr>
<tr><td><strong>Filter (gCNV)</strong></td><td>GATKフィルタ結果。PASSが理想。</td></tr>
<tr><td><strong>Mother / Father</strong></td><td>母親/父親に同様のCNVがあればそのCN（とGT）を表示。「-」は親に同等のCNVなし。</td></tr>
<tr><td><strong>Inh（遺伝形式）</strong></td><td>de novo=新規、mat=母由来、pat=父由来、both=両親共有。</td></tr>
<tr><td><strong>Genes</strong></td><td>GENCODE v44に基づく重複遺伝子。<span class="ds">オレンジ太字</span>=用量感受性遺伝子（dosage-sensitive）。最大8遺伝子表示。</td></tr>
<tr><td><strong>Note</strong></td><td>ClassifyCNV分類結果（Pathogenic等）や偽陽性フラグの理由。</td></tr>
</tbody>
</table>

<h3>5. フィルタボタンの使い方</h3>
<p>各テーブル上部のボタンで表示をフィルタできます:</p>
<ul>
  <li><strong>All</strong>: 全コールを表示</li>
  <li><strong>De Novo</strong>: 両親に見られない新規CNVのみ（黄色行）</li>
  <li><strong>DEL</strong>: 欠失（Deletion）のみ</li>
  <li><strong>DUP</strong>: 重複（Duplication）のみ</li>
  <li><strong>Suspect</strong>: 偽陽性疑いのコールのみ（灰色行）</li>
</ul>

<h3>6. 検出サマリー</h3>
<table>
<thead><tr><th>ツール</th><th>サンプル</th><th>総コール数</th><th>De Novo</th><th>Suspect</th></tr></thead>
<tbody>
<tr><td rowspan="3"><strong>CNVkit</strong></td>
    <td>Proband ({args.proband})</td><td>{ck_t}</td><td>{ck_dn}</td><td>{ck_s}</td></tr>
<tr><td>Mother ({args.mother})</td><td>{ck_m}</td><td>-</td><td>-</td></tr>
<tr><td>Father ({args.father})</td><td>{ck_f}</td><td>-</td><td>-</td></tr>
<tr><td rowspan="3"><strong>GATK gCNV</strong></td>
    <td>Proband ({args.proband})</td><td>{gn_t}</td><td>{gn_dn}</td><td>{gn_s}</td></tr>
<tr><td>Mother ({args.mother})</td><td>{len(gcnv_mother)}</td><td>-</td><td>-</td></tr>
<tr><td>Father ({args.father})</td><td>{len(gcnv_father)}</td><td>-</td><td>-</td></tr>
</tbody>
</table>

{"<h3>7. GATK gCNV コピー数分布 (Proband)</h3><table><thead><tr><th>コピー数</th><th>検出数</th></tr></thead><tbody>" + cn_dist_rows + "</tbody></table>" if cn_dist_rows else ""}

<h3>{"8" if cn_dist_rows else "7"}. 臨床的な解釈の注意点</h3>
<ul>
  <li><strong>De novoコールを優先的に確認</strong>してください。特に用量感受性遺伝子（オレンジ太字）を含むものは臨床的意義が高い可能性があります。</li>
  <li><strong>灰色のSuspectコール</strong>は偽陽性の可能性が高いため、他のエビデンスがない限り低優先度としてください。</li>
  <li><strong>CNVkitとGATK gCNVの両方で検出</strong>されたCNVは信頼性が高いです。片方のみの場合はツール固有のアーティファクトの可能性があります。</li>
  <li>小さなCNV（&lt;1kb）やプローブ数が少ないコールは偽陽性率が高い傾向があります。</li>
  <li>UCSC Genome Browserリンクで周辺のゲノム構造（セグメンタル重複、リピート領域等）を確認すると、偽陽性の判断に役立ちます。</li>
  <li>ClassifyCNVの分類は参考情報です。最終的な臨床判断は、表現型や家族歴との照合が必要です。</li>
</ul>

</div>
"""


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--cnvkit-dir", default=None)
    ap.add_argument("--gcnv-dir", default=None)
    ap.add_argument("--classifycnv-dir", default=None)
    ap.add_argument("--gtf", default=None)
    ap.add_argument("--proband", required=True)
    ap.add_argument("--mother", required=True)
    ap.add_argument("--father", required=True)
    ap.add_argument("--proband-sex", default="unknown")
    ap.add_argument("--family-id", default="FAM001")
    args = ap.parse_args()

    # Load gene index
    gene_idx = None
    if args.gtf and os.path.exists(args.gtf):
        print("Loading gene index...", file=sys.stderr)
        gene_idx = GeneIndex.from_gtf(args.gtf)

    # Load ClassifyCNV
    ccnv_db = {}
    if args.classifycnv_dir:
        sheets = list(Path(args.classifycnv_dir).rglob("Scoresheet.txt"))
        if sheets:
            ccnv_db = load_classifycnv(sheets)
            print(f"  ClassifyCNV: {len(ccnv_db)} entries", file=sys.stderr)

    # --- CNVkit ---
    cnvkit_data = {}
    if args.cnvkit_dir and os.path.isdir(args.cnvkit_dir):
        for sid in [args.proband, args.mother, args.father]:
            # Try exact match first, then glob for sample ID substring
            fp = Path(args.cnvkit_dir) / f"{sid}.call.cns"
            if not fp.exists():
                matches = sorted(Path(args.cnvkit_dir).glob(f"*{sid}*.call.cns"),
                                 key=lambda p: len(p.name))
                fp = matches[0] if matches else fp
            if fp.exists():
                cnvkit_data[sid] = parse_cnvkit_cns(fp)
                print(f"  CNVkit {sid}: {len(cnvkit_data[sid])} notable ({fp.name})", file=sys.stderr)

    # --- GATK gCNV ---
    gcnv_data = {}
    if args.gcnv_dir and os.path.isdir(args.gcnv_dir):
        for sid in [args.proband, args.mother, args.father]:
            fp = Path(args.gcnv_dir) / f"{sid}_gcnv_segments.vcf.gz"
            if not fp.exists():
                matches = sorted(Path(args.gcnv_dir).glob(f"*{sid}*_gcnv_segments.vcf.gz"),
                                 key=lambda p: len(p.name))
                fp = matches[0] if matches else fp
            if fp.exists():
                gcnv_data[sid] = parse_gcnv_vcf(fp)
                print(f"  gCNV   {sid}: {len(gcnv_data[sid])} notable ({fp.name})", file=sys.stderr)

    now = datetime.now().strftime("%Y-%m-%d %H:%M")

    # Build sections
    cnvkit_proband_html = ""
    cnvkit_parents_html = ""
    gcnv_proband_html = ""
    gcnv_parents_html = ""

    if cnvkit_data:
        cnvkit_proband_html = build_tool_section(
            cnvkit_data.get(args.proband, []),
            cnvkit_data.get(args.mother, []),
            cnvkit_data.get(args.father, []),
            args.proband_sex, gene_idx, ccnv_db, "cnvkit", "tbl-cnvkit")
        cnvkit_parents_html = (
            f'<h3>Mother<span class="badge b-mom">{args.mother.split("_")[0] if "_" in args.mother else "mother"}</span></h3>'
            + build_parent_table(cnvkit_data.get(args.mother, []), gene_idx, "cnvkit", "Mother")
            + f'<h3>Father<span class="badge b-dad">{args.father.split("_")[0] if "_" in args.father else "father"}</span></h3>'
            + build_parent_table(cnvkit_data.get(args.father, []), gene_idx, "cnvkit", "Father")
        )

    if gcnv_data:
        gcnv_proband_html = build_tool_section(
            gcnv_data.get(args.proband, []),
            gcnv_data.get(args.mother, []),
            gcnv_data.get(args.father, []),
            args.proband_sex, gene_idx, ccnv_db, "gcnv", "tbl-gcnv")
        gcnv_parents_html = (
            f'<h3>Mother<span class="badge b-mom">{args.mother.split("_")[0] if "_" in args.mother else "mother"}</span></h3>'
            + build_parent_table(gcnv_data.get(args.mother, []), gene_idx, "gcnv", "Mother")
            + f'<h3>Father<span class="badge b-dad">{args.father.split("_")[0] if "_" in args.father else "father"}</span></h3>'
            + build_parent_table(gcnv_data.get(args.father, []), gene_idx, "gcnv", "Father")
        )

    # Summary stats
    def count_stats(calls, parent_m, parent_f, sex, tool):
        total = len(calls)
        dn = sum(1 for c in calls if find_parent_match(c, parent_m) is None
                 and find_parent_match(c, parent_f) is None
                 and not flag_suspicious(c, sex, tool))
        suspect = sum(1 for c in calls if flag_suspicious(c, sex, tool))
        return total, dn, suspect

    ck_t, ck_dn, ck_s = count_stats(cnvkit_data.get(args.proband, []),
                                      cnvkit_data.get(args.mother, []),
                                      cnvkit_data.get(args.father, []),
                                      args.proband_sex, "cnvkit") if cnvkit_data else (0,0,0)
    gn_t, gn_dn, gn_s = count_stats(gcnv_data.get(args.proband, []),
                                      gcnv_data.get(args.mother, []),
                                      gcnv_data.get(args.father, []),
                                      args.proband_sex, "gcnv") if gcnv_data else (0,0,0)

    guide_html = build_guide_section(args, ck_t, ck_dn, ck_s, gn_t, gn_dn, gn_s,
                                      cnvkit_data, gcnv_data)

    html = f"""<!DOCTYPE html>
<html lang="ja"><head><meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1.0">
<title>CNV Notable Calls — {args.family_id}</title>
<style>{CSS}</style></head><body>

<h1>CNV Notable Calls</h1>
<div class="sub">{args.family_id} Trio &mdash; GRCh38 &mdash; {now}</div>

<div class="grid">
  <div class="card dn"><div class="n">{ck_dn + gn_dn}</div><div class="l">De Novo (total)</div></div>
  <div class="card"><div class="n">{ck_t}</div><div class="l">CNVkit proband</div></div>
  <div class="card"><div class="n">{gn_t}</div><div class="l">gCNV proband</div></div>
  <div class="card"><div class="n">{ck_s + gn_s}</div><div class="l">Suspect</div></div>
</div>

<div class="legend">
  <span><span class="leg-s" style="background:#fff3bf;border-color:#e8590c"></span> De novo</span>
  <span><span class="leg-s" style="background:#fff5f5;border-color:#e03131"></span> DEL</span>
  <span><span class="leg-s" style="background:#f0f4ff;border-color:#364fc7"></span> DUP</span>
  <span><span class="leg-s" style="background:#f1f3f5;border-color:#adb5bd"></span> Suspect (grey)</span>
</div>

{guide_html}

<div class="tab-bar">
  <div class="tab tb-main active" onclick="showTab('main',0)">CNVkit</div>
  <div class="tab tb-main" onclick="showTab('main',1)">GATK gCNV</div>
</div>
<div class="tab-content">

  <div class="tab-pane tp-main active">
    <h3>Proband<span class="badge b-prob">{args.proband.split("_")[0] if "_" in args.proband else "proband"}</span></h3>
    {cnvkit_proband_html if cnvkit_proband_html else "<p>No CNVkit data.</p>"}
    {cnvkit_parents_html}
  </div>

  <div class="tab-pane tp-main">
    <h3>Proband<span class="badge b-prob">{args.proband.split("_")[0] if "_" in args.proband else "proband"}</span></h3>
    {gcnv_proband_html if gcnv_proband_html else "<p>No GATK gCNV data.</p>"}
    {gcnv_parents_html}
  </div>

</div>

<footer>
  CNVkit 0.9.12 (PoN 10 normals, drop-outliers=4) &bull; GATK gCNV 4.6.2 &bull;
  GENCODE v44 gene annotation &bull; ClassifyCNV ACMG
</footer>

<script>{JS}</script>
</body></html>"""

    outpath = Path(args.outdir) / "cnv_notable_calls.html"
    outpath.parent.mkdir(parents=True, exist_ok=True)
    with open(outpath, "w") as f:
        f.write(html)
    print(f"\nReport: {outpath}", file=sys.stderr)


if __name__ == "__main__":
    main()
