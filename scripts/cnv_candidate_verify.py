#!/usr/bin/env python3
# =============================================================================
# cnv_candidate_verify.py — 臨床候補CNVの PoN深度検証 + スナップショット + IGV連携
#
# cnv_clinical_candidates.tsv の各候補について:
#  1. 患者 per-target 深度 vs PoN (leave-family-out相当の25検体行列) を直接比較し、
#     推定CN中央値・z-score中央値・|z|>=3ターゲット数から
#     verdict (裏付けあり / 裏付けなし(偽陽性疑い) / 要確認 / 判定不能) を付与
#     → cnv_candidates_verified.tsv
#  2. XHMM論文Fig.10型のスナップショットPNG (灰=PoN各検体, 赤=患者) を自動生成
#     → snapshots/cand_XX_*.png + candidates_gallery.html (一覧)
#  3. IGVでワンクリック閲覧できる igv/igv_batch.txt (File>Run Batch Script) と
#     igv/candidates_regions.bed (Regions>Import Regions) を生成
#
# generate_singleton_v2_report.py から自動呼び出し (単独実行も可)
# =============================================================================
import argparse
import bisect
import html
import os
import statistics
import sys

AUTO_PON_MATRICES = [
    "/data/extradrive1/reference/twist/pon_v2/xhmm/pon_depth_matrix.txt",
    "/data/extradrive1/reference/ssv6/pon_v6/xhmm/pon_depth_matrix.txt",
    "/data/extradrive1/reference/ssv6/pon_v6b/xhmm/pon_depth_matrix.txt",
    "/data/extradrive3/reference/twist/pon/xhmm/pon_depth_matrix.txt",
]
FLANK = 25


def read_counts_tsv(path):
    d = {}
    with open(path) as f:
        for line in f:
            if line[:1] in ("@", "#") or line.startswith("CONTIG"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                try:
                    d.setdefault(p[0], []).append((int(p[1]), int(p[2]), int(p[3])))
                except ValueError:
                    pass
    for c in d:
        d[c].sort()
    return d


def read_pon_matrix(path):
    d = {}
    with open(path) as f:
        names = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            t, *vals = line.rstrip("\n").split("\t")
            try:
                c, rng = t.split(":")
                s, e = rng.split("-")
                d.setdefault(c, []).append((int(s), int(e), [float(x) for x in vals]))
            except ValueError:
                continue
    for c in d:
        d[c].sort()
    return names, d


def autodetect_pon(case_counts, explicit):
    if explicit and explicit != "auto":
        return explicit
    keys = set()
    for c, rows in case_counts.items():
        for (s, e, _) in rows[:200]:
            keys.add((c, s, e))
        if len(keys) >= 200:
            break
    for path in AUTO_PON_MATRICES:
        if not os.path.exists(path):
            continue
        hits = 0
        with open(path) as f:
            f.readline()
            for i, line in enumerate(f):
                if i >= 5000:
                    break
                t = line.split("\t", 1)[0]
                try:
                    c, rng = t.split(":")
                    s, e = rng.split("-")
                    if (c, int(s), int(e)) in keys:
                        hits += 1
                except ValueError:
                    continue
        if hits >= len(keys) * 0.5:
            return path
    return None


def read_candidates(path):
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    return header, rows


def verify_region(chrom, start, end, cnv_type, case_counts, case_mean,
                  pon, pon_means):
    rows = pon.get(chrom, [])
    if not rows:
        return None
    starts = [r[0] for r in rows]
    lo = bisect.bisect_left(starts, start)
    hi = bisect.bisect_right(starts, end)
    cmap = {(r[0], r[1]): r[2] for r in case_counts.get(chrom, [])}
    ratios, zs, win = [], [], []
    lo_f, hi_f = max(0, lo - FLANK), min(len(rows), hi + FLANK)
    for i in range(lo_f, hi_f):
        ts, te, vals = rows[i]
        cv = cmap.get((ts, te))
        nds = [vals[j] / pon_means[j] for j in range(len(pon_means))]
        mu = statistics.mean(nds)
        sd = statistics.pstdev(nds) if len(nds) > 1 else 0.0
        cn_case = cv / case_mean if cv is not None else None
        inside = start <= ts and te <= end
        win.append((ts, te, cn_case, nds, mu, sd, inside))
        if inside and cn_case is not None and mu > 0.05:
            ratios.append(2 * cn_case / mu)
            zs.append((cn_case - mu) / (sd or 1e-9))
    if len(ratios) < 2:
        return {"targets": len(ratios), "cn_med": None, "z_med": None,
                "n_z3": 0, "verdict": "判定不能(ターゲット不足)", "win": win}
    cn_med = statistics.median(ratios)
    z_med = statistics.median(zs)
    n_z3 = sum(1 for z in zs if abs(z) >= 3)
    frac3 = n_z3 / len(zs)
    if cnv_type == "DEL" and cn_med <= 1.4 and (z_med <= -2.5 or frac3 >= 0.5):
        verdict = "裏付けあり"
    elif cnv_type == "DUP" and cn_med >= 2.6 and (z_med >= 2.5 or frac3 >= 0.5):
        verdict = "裏付けあり"
    elif 1.7 <= cn_med <= 2.3 and abs(z_med) < 1.5:
        verdict = "裏付けなし(偽陽性疑い)"
    else:
        verdict = "要確認(部分的シグナル)"
    return {"targets": len(ratios), "cn_med": round(cn_med, 2),
            "z_med": round(z_med, 1), "n_z3": n_z3, "verdict": verdict, "win": win}


def snapshot_png(out_png, sample, chrom, start, end, cnv_type, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as _fm
    _ja = [f.name for f in _fm.fontManager.ttflist
           if any(k in f.name for k in ("Noto Sans CJK", "BIZ UD", "IPA", "TakaoGothic"))]
    if _ja:
        plt.rcParams["font.family"] = _ja[0]
    win = res["win"]
    if not win:
        return False
    n = len(win)
    xs = list(range(n))
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 6.4), sharex=True,
                                   gridspec_kw={"height_ratios": [3, 2]})
    in_x = [i for i, w in enumerate(win) if w[6]]
    for ax in (ax1, ax2):
        if in_x:
            ax.axvspan(min(in_x) - .5, max(in_x) + .5, color=("#1f77b4" if cnv_type == "DEL" else "#d62728"), alpha=.12)
    # 上段: XHMM Fig.10型 (灰=PoN各検体, 赤=患者)
    npon = len(win[0][3])
    for j in range(npon):
        ax1.plot(xs, [w[3][j] for w in win], color="#7d828a", alpha=.4, lw=.9, zorder=1)
    cx = [i for i, w in enumerate(win) if w[2] is not None]
    cy = [win[i][2] for i in cx]
    ax1.plot(cx, cy, color="#d62728", lw=2.2, marker="o", ms=3.5, zorder=3, label=f"患者 {sample}")
    ax1.axhline(1.0, color="#999", lw=1)
    ax1.axhline(0.5, color="#bbb", lw=.8, ls="--")
    ax1.set_ylabel("正規化深度\n(1.0=2コピー)")
    ax1.set_ylim(0, max(2.2, max(cy or [2]) * 1.15))
    ax1.legend(loc="upper right", fontsize=9)
    ax1.set_title(f"{sample}  {chrom}:{start:,}-{end:,}  {cnv_type}  "
                  f"— 推定CN中央値={res['cn_med']}  z中央値={res['z_med']}  "
                  f"判定: {res['verdict']}", fontsize=11)
    # 下段: per-target 推定CN
    for i, w in enumerate(win):
        ts, te, cn_case, nds, mu, sd, inside = w
        if cn_case is None or mu <= 0.05:
            continue
        cn = 2 * cn_case / mu
        col = "#1f77b4" if cn <= 1.4 else "#d62728" if cn >= 2.6 else "#7b8394"
        ax2.bar(i, cn, width=.75, color=col)
    for y in (1, 2, 3):
        ax2.axhline(y, color="#999" if y == 2 else "#ddd", lw=1 if y == 2 else .8)
    ax2.set_ylabel("推定CN")
    ax2.set_ylim(0, 4)
    st = max(1, n // 12)
    ax2.set_xticks(xs[::st])
    ax2.set_xticklabels([f"{win[i][0]/1e6:.2f}" for i in xs[::st]], fontsize=8)
    ax2.set_xlabel(f"{chrom} (Mb) — 棒/点1つ = 1ターゲット(≒エクソン), 等間隔")
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--case-counts", required=True)
    ap.add_argument("--pon-matrix", default="auto")
    ap.add_argument("--bam", default=None)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()
    outdir = a.outdir or os.path.dirname(os.path.abspath(a.candidates))
    snapdir = os.path.join(outdir, "snapshots")
    igvdir = os.path.join(outdir, "igv")
    os.makedirs(snapdir, exist_ok=True)
    os.makedirs(igvdir, exist_ok=True)

    case_counts = read_counts_tsv(a.case_counts)
    if not case_counts:
        sys.exit("ERROR: case-counts を読めません")
    pon_path = autodetect_pon(case_counts, a.pon_matrix)
    if not pon_path:
        sys.exit("ERROR: 適合するPoN行列が見つかりません (--pon-matrix で指定してください)")
    print(f"PoN行列: {pon_path}")
    pon_names, pon = read_pon_matrix(pon_path)
    case_mean = statistics.mean(v[2] for c in case_counts.values() for v in c)
    nall = sum(len(v) for v in pon.values())
    pon_means = [statistics.mean(r[2][j] for c in pon.values() for r in c) or 1.0
                 for j in range(len(pon_names))]

    header, rows = read_candidates(a.candidates)
    ci = {k: i for i, k in enumerate(header)}
    out_rows, gallery, igv_lines, bed_lines = [], [], [], []
    if a.bam:
        igv_lines += ["new", "genome hg38", f"load {os.path.abspath(a.bam)}",
                      f"snapshotDirectory {os.path.abspath(os.path.join(igvdir, 'snapshots'))}"]
    for k, r in enumerate(rows, 1):
        chrom = r[ci["chrom"]]
        start, end = int(r[ci["start"]]), int(r[ci["end"]])
        t = r[ci["type"]].upper()
        t = "DEL" if "DEL" in t else "DUP" if "DUP" in t else t
        res = verify_region(chrom, start, end, t, case_counts, case_mean, pon, pon_means)
        if res is None:
            res = {"targets": 0, "cn_med": None, "z_med": None, "n_z3": 0,
                   "verdict": "判定不能(PoN対象外領域)", "win": []}
        png = f"cand_{k:02d}_{chrom}_{start}_{t}.png"
        ok = res["win"] and snapshot_png(os.path.join(snapdir, png), a.sample,
                                         chrom, start, end, t, res)
        out_rows.append(r + [str(res["targets"]), str(res["cn_med"]),
                             str(res["z_med"]), str(res["n_z3"]), res["verdict"]])
        gallery.append((k, chrom, start, end, t, res, png if ok else None,
                        r[ci["callers"]] if "callers" in ci else ""))
        pad = max(int((end - start) * 0.3), 10000)
        igv_lines += [f"goto {chrom}:{max(0, start-pad)}-{end+pad}",
                      "sort base", "collapse", f"snapshot igv_{png}"]
        bed_lines.append(f"{chrom}\t{start}\t{end}\tcand{k:02d}_{t}_{res['verdict']}")

    vpath = os.path.join(outdir, "cnv_candidates_verified.tsv")
    with open(vpath, "w") as f:
        f.write("\t".join(header + ["verify_targets", "verify_CN_median",
                                    "verify_z_median", "verify_n_z3", "verify_verdict"]) + "\n")
        for r in out_rows:
            f.write("\t".join(r) + "\n")

    if a.bam:
        with open(os.path.join(igvdir, "igv_batch.txt"), "w") as f:
            f.write("\n".join(igv_lines) + "\n")
    with open(os.path.join(igvdir, "candidates_regions.bed"), "w") as f:
        f.write("\n".join(bed_lines) + "\n")

    # ギャラリーHTML
    rows_html = []
    for (k, c, s, e, t, res, png, callers) in gallery:
        color = {"裏付けあり": "#c62828", "裏付けなし(偽陽性疑い)": "#2e7d32"}.get(res["verdict"], "#e65100")
        img = f'<img src="snapshots/{png}" style="max-width:100%">' if png else "(スナップショットなし)"
        rows_html.append(
            f'<div style="border:1px solid #ddd;border-radius:8px;padding:12px;margin:14px 0">'
            f'<h3 style="margin:0 0 6px">#{k}  {c}:{s:,}-{e:,}  {t}  '
            f'<span style="color:{color}">判定: {html.escape(res["verdict"])}</span></h3>'
            f'<div style="font-size:13px;color:#555">callers: {html.escape(callers)} / '
            f'領域内targets={res["targets"]} / 推定CN中央値={res["cn_med"]} / '
            f'z中央値={res["z_med"]} / |z|≥3: {res["n_z3"]}個</div>{img}</div>')
    with open(os.path.join(outdir, "candidates_gallery.html"), "w") as f:
        f.write(f"""<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">
<title>{a.sample} CNV候補検証</title></head>
<body style="font-family:system-ui,sans-serif;max-width:1100px;margin:20px auto;padding:0 16px">
<h1 style="font-size:20px">{a.sample} — 臨床候補CNVの深度検証 (PoN {len(pon_names)}検体, {nall:,}ターゲット)</h1>
<p style="font-size:13px;color:#555">上段: XHMM Fig.10型 (灰=PoN各検体・赤=患者の正規化深度)。
ヘテロ欠失なら赤線が連続して0.5へ、重複なら1.5+へ離れる。灰の雲に埋まっていれば偽陽性疑い。<br>
IGVで見る場合: IGVを開き File &gt; Run Batch Script → <code>igv/igv_batch.txt</code>
（自動で各候補に移動しスクリーンショット保存）、または Regions &gt; Import Regions →
<code>igv/candidates_regions.bed</code></p>
{"".join(rows_html)}</body></html>""")
    print(f"OK: {vpath}")
    print(f"    gallery={os.path.join(outdir,'candidates_gallery.html')} 候補={len(rows)}件")


if __name__ == "__main__":
    main()
