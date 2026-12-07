#!/usr/bin/env python3
"""
cnv_igv_capture.py — 疑わしい CNV 候補を IGV バッチで自動キャプチャし、ギャラリー HTML にまとめる

目的: CNV 候補 (cnv_candidates_verified.tsv など) を「目で確認できる形」で残す。
      IGV の既定表示では MAPQ 0 のリードが白抜き (透明) になるため、
      低マッピング性 (ALT 由来) の偽ホモ欠失は「リードはあるのに白い」として一目で分かる。

トラック構成 (上から):
  1. 患者 BAM (元の整列)                — 問題の見え方そのもの
  2. 患者 BAM (alt-rescue 後, 任意)      — 整列を直すと埋まるか
  3. PoN 対照 BAM (任意)                — 対照でも同じ見え方なら系統的アーティファクト
  4. ALT 被覆領域 BED (任意)            — hg38 ALT コンティグと重複する区間
  5. ターゲット BED (任意)

使い方:
  cnv_igv_capture.py --sample FAM01 --candidates cnv/ensemble/cnv_candidates_verified.tsv \
      --bam alignment/SAMPLE01.bam [--alt-bam ...altrescue.bam] [--control-bam ...] \
      [--alt-bed alt_merged.bed] [--targets-bed Twist.bed] --outdir cnv/igv_captures \
      [--igv-sh ~/デスクトップ/IGV/igv.sh] [--display :1] [--flank 0.2] [--max-mb 3]
  --extra-region chr:start-end:label  を複数指定可 (候補 TSV に無い領域の追加)
  --no-run で IGV を起動せずバッチとギャラリーのみ生成 (後で IGV の File>Run Batch Script)
"""
import argparse
import csv
import html
import os
import subprocess
import sys


def read_candidates(path):
    rows = []
    if not path or not os.path.exists(path):
        return rows
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                rows.append({
                    "chrom": r["chrom"], "start": int(r["start"]), "end": int(r["end"]),
                    "type": r.get("type", ""), "size": r.get("size_display", ""),
                    "callers": r.get("callers", ""), "mapq": r.get("mean_MAPQ", ""),
                    "flag": r.get("Mappability_flag", ""), "acmg": r.get("ACMG_class", ""),
                    "genes": r.get("HI3_gene_names", "") or r.get("gene_names", ""),
                    "verdict": r.get("verify_verdict", ""), "cn": r.get("verify_CN_median", ""),
                    "z": r.get("verify_z_median", ""), "priority": r.get("Priority", ""),
                })
            except (KeyError, ValueError):
                continue
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--candidates", default="")
    ap.add_argument("--bam", required=True)
    ap.add_argument("--alt-bam", default="")
    ap.add_argument("--control-bam", default="")
    ap.add_argument("--alt-bed", default="")
    ap.add_argument("--alt-file", default="", help="<ref>.alt (bwa ALT SAM) から ALT 被覆 BED を生成して --alt-bed の代わりに使う")
    ap.add_argument("--targets-bed", default="")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--igv-sh", default=os.path.expanduser("~/デスクトップ/IGV/igv.sh"))
    ap.add_argument("--display", default=os.environ.get("DISPLAY", ":1"))
    ap.add_argument("--genome", default="hg38")
    ap.add_argument("--flank", type=float, default=0.2, help="領域の前後に付ける余白 (領域長に対する比率)")
    ap.add_argument("--max-mb", type=float, default=3.0, help="これより大きい領域はリードを読まず (視認性のため) 両端 50kb を別撮り")
    ap.add_argument("--extra-region", action="append", default=[], help="chr:start-end:label")
    ap.add_argument("--no-run", action="store_true")
    ap.add_argument("--timeout", type=int, default=3600)
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    snapdir = os.path.abspath(os.path.join(a.outdir, "png"))

    # <ref>.alt の CIGAR から ALT コンティグ被覆プライマリ区間を作る (マージ済み BED)
    if not a.alt_bed and a.alt_file and os.path.exists(a.alt_file):
        import re as _re
        ivs = []
        with open(a.alt_file) as f:
            for line in f:
                if line.startswith("@"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6 or p[2] == "*":
                    continue
                L = sum(int(n) for n, op in _re.findall(r"(\d+)([MDN=X])", p[5]))
                ivs.append((p[2], int(p[3]) - 1, int(p[3]) - 1 + L))
        ivs.sort()
        merged = []
        for c, s0, e0 in ivs:
            if merged and merged[-1][0] == c and s0 <= merged[-1][2]:
                merged[-1][2] = max(merged[-1][2], e0)
            else:
                merged.append([c, s0, e0])
        a.alt_bed = os.path.join(a.outdir, "alt_contig_regions.bed")
        with open(a.alt_bed, "w") as f:
            f.write('track name="hg38 ALT contig regions" color=150,0,150\n')
            for c, s0, e0 in merged:
                f.write(f"{c}\t{s0}\t{e0}\n")
    os.makedirs(snapdir, exist_ok=True)

    regions = read_candidates(a.candidates)
    for spec in a.extra_region:
        try:
            loc, label = spec.rsplit(":", 1) if spec.count(":") >= 2 else (spec, "")
            chrom, se = loc.split(":"); s, e = se.replace(",", "").split("-")
            regions.append({"chrom": chrom, "start": int(s), "end": int(e), "type": "", "size": "",
                            "callers": "", "mapq": "", "flag": "", "acmg": "", "genes": label,
                            "verdict": "(追加領域)", "cn": "", "z": "", "priority": ""})
        except ValueError:
            print(f"[WARN] --extra-region の書式不正: {spec}", file=sys.stderr)
    if not regions:
        print("[ERROR] 候補領域がありません", file=sys.stderr)
        sys.exit(1)

    # ── IGV バッチ ──
    lines = ["new", f"genome {a.genome}", f"snapshotDirectory {snapdir}",
             "preference SAM.MAX_VISIBLE_RANGE 3000",      # kb: 大きめの CNV でもリードを読む
             "preference SAM.DOWNSAMPLE_READS true",
             "preference SAM.SHOW_SOFT_CLIPPED false",
             "maxPanelHeight 350"]
    for p in [a.bam, a.alt_bam, a.control_bam, a.alt_bed, a.targets_bed]:
        if p:
            lines.append(f"load {os.path.abspath(p)}")
    lines.append("collapse")
    shots = []
    for i, r in enumerate(regions, 1):
        L = r["end"] - r["start"]
        pad = int(L * a.flank) + 500
        tag = f"cand_{i:02d}_{r['chrom']}_{r['start']}_{r['end']}_{r['type'] or 'REG'}"
        if L / 1e6 <= a.max_mb:
            png = f"{tag}.png"
            lines += [f"goto {r['chrom']}:{max(1, r['start']-pad)}-{r['end']+pad}", "collapse", f"snapshot {png}"]
            shots.append((r, [png]))
        else:
            pngs = []
            for side, c in (("L", r["start"]), ("R", r["end"])):
                png = f"{tag}_{side}.png"
                lines += [f"goto {r['chrom']}:{max(1, c-50000)}-{c+50000}", "collapse", f"snapshot {png}"]
                pngs.append(png)
            # 全景 (リードは読まれないがカバレッジ/注釈は出る)
            png = f"{tag}_overview.png"
            lines += [f"goto {r['chrom']}:{max(1, r['start']-pad)}-{r['end']+pad}", f"snapshot {png}"]
            pngs.append(png)
            shots.append((r, pngs))
    lines.append("exit")
    batch = os.path.join(a.outdir, "igv_capture_batch.txt")
    with open(batch, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[igv_capture] 領域 {len(regions)} / スナップショット {sum(len(p) for _, p in shots)} → {batch}")

    # ── IGV 実行 ──
    ran = False
    if not a.no_run:
        if not os.path.exists(a.igv_sh):
            print(f"[WARN] IGV が見つかりません: {a.igv_sh} (バッチのみ生成)", file=sys.stderr)
        else:
            env = dict(os.environ, DISPLAY=a.display)
            try:
                res = subprocess.run(["bash", a.igv_sh, "-b", batch], env=env, capture_output=True, text=True, timeout=a.timeout)
                ran = res.returncode == 0
                if not ran:
                    print(f"[WARN] IGV 終了コード {res.returncode}: {res.stderr[-500:]}", file=sys.stderr)
            except subprocess.TimeoutExpired:
                print("[WARN] IGV がタイムアウトしました", file=sys.stderr)
    n_png = sum(1 for _, pngs in shots for p in pngs if os.path.exists(os.path.join(snapdir, p)))

    # ── ギャラリー HTML ──
    tracks = [("患者 BAM (元の整列)", a.bam), ("患者 BAM (alt-rescue 後)", a.alt_bam),
              ("PoN 対照 BAM", a.control_bam), ("ALT 被覆領域", a.alt_bed), ("ターゲット", a.targets_bed)]
    tr_html = "".join(f"<li><b>{html.escape(n)}</b>: <code>{html.escape(p)}</code></li>" for n, p in tracks if p)
    rows_html = []
    for r, pngs in shots:
        imgs = "".join(
            f'<a href="png/{p}" target="_blank"><img src="png/{p}" loading="lazy" style="max-width:100%;border:1px solid #ccc;margin:4px 0"></a>'
            if os.path.exists(os.path.join(snapdir, p)) else f'<div style="color:#999">({p} 未生成)</div>'
            for p in pngs)
        meta = (f"<b>{r['chrom']}:{r['start']:,}-{r['end']:,}</b> {r['type']} {r['size']} | callers: {r['callers']} | "
                f"mean MAPQ: {r['mapq']} | {r['flag']} | ACMG: {r['acmg']} | {r['priority']}<br>"
                f"genes: {r['genes']} | PoN深度検証: CN={r['cn']} z={r['z']} → <b>{r['verdict']}</b>")
        rows_html.append(f'<div class="card"><div class="meta">{meta}</div>{imgs}</div>')
    doc = f"""<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8"><title>{html.escape(a.sample)} CNV IGV captures</title>
<style>body{{font-family:sans-serif;margin:20px;max-width:1500px}} .card{{border:1px solid #ddd;border-radius:8px;padding:10px;margin:14px 0}}
.meta{{font-size:0.9em;margin-bottom:6px}} .how{{background:#f6f8fa;padding:10px 14px;border-radius:8px;font-size:0.9em}}</style></head><body>
<h1>{html.escape(a.sample)} — 疑わしい CNV の IGV キャプチャ ({n_png} 枚)</h1>
<div class="how"><b>見方</b>: IGV はMAPQ 0 のリードを<b>白抜き</b>で描く。「リードはあるのに白い」領域は低マッピング性 (多くは hg38 ALT コンティグ重複) で、
read-depth 系コーラーには「深度 0 = ホモ欠失」に見える。対照 BAM でも同じなら系統的アーティファクト。alt-rescue 後の BAM で色が付けば整列設定で回復する領域。
真の欠失なら alt-rescue 後も対照に比べてリードが少ない。<br>
<b>トラック</b>:<ul>{tr_html}</ul>
バッチ: <code>{html.escape(os.path.basename(batch))}</code> (IGV の File &gt; Run Batch Script で再現可) / IGV 実行: {"成功" if ran else "未実行または失敗 (png は既存分のみ)"}</div>
{''.join(rows_html)}
</body></html>"""
    idx = os.path.join(a.outdir, "index.html")
    with open(idx, "w") as f:
        f.write(doc)
    print(f"[igv_capture] PNG {n_png} 枚, ギャラリー → {idx}")


if __name__ == "__main__":
    main()
