#!/usr/bin/env python3
# =============================================================================
# cnv_freec_style_viewer.py — 4段階CNV可視化 (単一HTML出力・依存ゼロ)
#
# ① Genome View      : 大きなCNVを見る (Control-FREEC Viewer型, Mastrorosa 2024 Fig.2)
#                       A: 23染色体色分け全ゲノム / B: マーカーサイズ / C: Customize Colors
# ② Chromosome View  : 染色体内の位置・周囲を見る (クリックズーム, Mb目盛)
# ③ Gene/Exon View   : 1〜数exon欠失を見る (CNVコールごと, エクソン等間隔表示)
# ④ Read-depth View  : single/partial exonの確認 (XHMM論文 Fig.10型 —
#                       PoN検体を灰色, 患者を赤で per-target 正規化深度を重ね描き)
#   配色規約 (2026-08-24): 赤帯 = DEL(欠失) / 青帯 = DUP(重複) / 紫 = hg38 ALT重複区間 / 赤線 = 患者
#
# 入力: CNVkit .cnr [必須] / .call.cns [任意] / アンサンブルTSV・BED [任意]
#       GATK CollectReadCounts TSV (患者, twist_targets座標) [③④に必要]
#       XHMM PoN深度行列 (Target\t検体...) [④に必要]
#       ALT被覆領域BED (hg38 ALTコンティグと重複する区間) [任意: ②③④で紫帯=MAPQ盲点を明示]
# =============================================================================
import argparse
import bisect
import gzip
import json
import os
import re
import statistics
import sys

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_LEN = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
}
FLANK_TARGETS = 60          # ③④でCNVの左右に保持するターゲット数 (表示はJS側で±25基点にズーム可)
MAX_REGION_TARGETS = 400    # 1領域の最大ターゲット数 (超過分は間引き)
PON_EMBED_CELLS = 15000     # 1領域に埋め込むPoNセル数 (targets×検体) の予算。
                            # 予算内に収まるようPoN検体を等間隔に間引き、④は常にXHMM型の個別線で表示

def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)

def read_cnr(path, max_points):
    bins = {c: [] for c in CHROMS}
    with _open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {k: header.index(k) for k in ("chromosome", "start", "end", "log2")}
        di = header.index("depth") if "depth" in header else None
        for line in f:
            p = line.rstrip("\n").split("\t")
            c = p[idx["chromosome"]]
            if c not in bins:
                continue
            try:
                log2 = float(p[idx["log2"]])
            except ValueError:
                continue
            s, e = int(p[idx["start"]]), int(p[idx["end"]])
            cn = 2.0 * (2.0 ** log2)
            depth = float(p[di]) if di is not None and p[di] not in (".", "") else 0.0
            bins[c].append(((s + e) // 2, round(cn, 3), round(log2, 3), round(depth, 1)))
    n = sum(len(v) for v in bins.values())
    if n > max_points:
        step = max(1, round(n / max_points))
        for c in bins:
            bins[c] = bins[c][::step]
    return bins

def read_cns(path):
    segs = {c: [] for c in CHROMS}
    if not path:
        return segs
    with _open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        ci, si, ei = header.index("chromosome"), header.index("start"), header.index("end")
        cni = header.index("cn") if "cn" in header else None
        l2i = header.index("log2") if "log2" in header else None
        for line in f:
            p = line.rstrip("\n").split("\t")
            c = p[ci]
            if c not in segs:
                continue
            if cni is not None and p[cni] not in (".", ""):
                cn = float(p[cni])
            elif l2i is not None:
                cn = 2.0 * (2.0 ** float(p[l2i]))
            else:
                continue
            segs[c].append((int(p[si]), int(p[ei]), round(cn, 2)))
    return segs

def read_ensemble(path):
    bands = {c: [] for c in CHROMS}
    if not path:
        return bands
    with _open(path) as f:
        first = f.readline()
        if not first:
            return bands
        header = first.rstrip("\n").split("\t")
        has_header = not (header[1].isdigit() if len(header) > 1 else False)
        rows = [] if has_header else [header]
        cols = {k.lower(): i for i, k in enumerate(header)} if has_header else {}
        for line in f:
            rows.append(line.rstrip("\n").split("\t"))
        for p in rows:
            if len(p) < 3:
                continue
            c = p[cols.get("chrom", cols.get("chromosome", 0)) if has_header else 0]
            if not c.startswith("chr"):
                c = "chr" + c
            if c not in bands:
                continue
            try:
                s = int(p[cols.get("start", 1) if has_header else 1])
                e = int(p[cols.get("end", 2) if has_header else 2])
            except ValueError:
                continue
            tcol = cols.get("type", cols.get("svtype", cols.get("cnv_type", 3))) if has_header else 3
            t = p[tcol].upper() if tcol is not None and len(p) > tcol else "CNV"
            t = "DEL" if ("DEL" in t or "LOSS" in t) else ("DUP" if ("DUP" in t or "GAIN" in t) else "CNV")
            lab = p[cols["callers"]] if has_header and "callers" in cols and len(p) > cols["callers"] else ""
            if not lab and not has_header and len(p) > 5 and re.match(r"[A-Za-z]", p[5] or ""):
                lab = p[5]   # cnv_ensemble_v2.bed (ヘッダ無し): 第 6 列 = caller 名 (例 ClinCNV,gCNV) 2026-09-06
            bands[c].append((s, e, t, lab))
    for c in bands:
        bands[c].sort()
    return bands

def read_counts_tsv(path):
    """GATK CollectReadCounts TSV → {chrom: [(start,end,count),...]} (座標ソート)"""
    d = {c: [] for c in CHROMS}
    if not path:
        return d
    with _open(path) as f:
        for line in f:
            if line.startswith(("@", "#", "CONTIG")):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4 and p[0] in d:
                try:
                    d[p[0]].append((int(p[1]), int(p[2]), int(p[3])))
                except ValueError:
                    pass
    for c in d:
        d[c].sort()
    return d

def read_pon_matrix(path):
    """XHMM PoN行列 → (names, {chrom: [(start,end,[counts...]),...]})"""
    if not path:
        return [], {c: [] for c in CHROMS}
    d = {c: [] for c in CHROMS}
    with _open(path) as f:
        names = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            p = line.rstrip("\n").split("\t")
            t = p[0]
            try:
                c, rng = t.split(":")
                s, e = rng.split("-")
                if c in d:
                    d[c].append((int(s), int(e), [float(x) for x in p[1:]]))
            except ValueError:
                continue
    for c in d:
        d[c].sort()
    return names, d

def align_case_to_pon(case_counts, pon_matrix):
    """case_counts と pon_matrix の座標系を整合させる (start の 0/1-based ズレ自動補正)。

    XHMM 行列のターゲットは "chr:start-end" (1-based)、CollectReadCounts/multicov 由来の
    counts は 0-based のことがある。完全一致 join のため、start オフセット {0,+1,-1} を
    試して一致率が最大のものを採用する。一致率が低いままなら③④は空になるので警告する。"""
    pon_keys = set()
    for c in pon_matrix:
        for (s0, e0, _) in pon_matrix[c]:
            pon_keys.add((c, s0, e0))
    if not pon_keys:
        return case_counts
    best_off, best_hit = 0, -1
    for off in (0, 1, -1):
        hit = 0
        for c in case_counts:
            for (s0, e0, _) in case_counts[c]:
                if (c, s0 + off, e0) in pon_keys:
                    hit += 1
        if hit > best_hit:
            best_off, best_hit = off, hit
    total = sum(len(v) for v in case_counts.values())
    if best_off != 0 and best_hit > 0:
        case_counts = {c: sorted((s0 + best_off, e0, v) for (s0, e0, v) in rows)
                       for c, rows in case_counts.items()}
        print(f"[viewer] case-counts を start{best_off:+d} で PoN 行列座標に整合 "
              f"(一致 {best_hit}/{total})")
    elif total and best_hit < 0.1 * total:
        print(f"[viewer] WARNING: case-counts と PoN 行列のターゲットがほぼ一致しません "
              f"(一致 {best_hit}/{total})。③④の患者系列が描けません — case-counts は PoN 行列と"
              f"同じターゲット定義で数えたものを渡してください")
    return case_counts


def read_gene_bed(path):
    """BED4 (chrom,start,end,gene; gencode exon 等) → {chrom: (starts, [(s,e,gene),...])}。
    ③④の横軸に遺伝子名を座標位置で表示するための参照。"""
    d = {c: [] for c in CHROMS}
    if not path or not os.path.exists(path):
        if path:
            print(f"[viewer] gene-bed が見つからないため遺伝子軸は省略: {path}")
        return {}
    with _open(path) as f:
        for line in f:
            pfx = line.split("\t")
            if len(pfx) >= 4 and pfx[0] in d:
                try:
                    d[pfx[0]].append((int(pfx[1]), int(pfx[2]), pfx[3].strip().split(",")[0]))
                except ValueError:
                    pass
    out = {}
    for c in d:
        rows = sorted(d[c])
        out[c] = ([r[0] for r in rows], rows)
    return out


def gene_at(gmap, c, s, e):
    """ターゲット(s,e)に重なる遺伝子名 (ソート済み区間へ二分探索; ENSG系より記号名を優先)"""
    if not gmap or c not in gmap:
        return ""
    starts, rows = gmap[c]
    i = bisect.bisect_right(starts, e)
    best = ""
    scan = 0
    while i > 0 and scan < 200:
        i -= 1; scan += 1
        g_s, g_e, g = rows[i]
        if g_e < s - 1_000_000:
            break
        if g_s <= e and g_e >= s and g and g != ".":
            if not g.startswith("ENSG"):
                return g
            best = best or g
    return best


def read_ensemble_meta(path):
    """cnv_ensemble_final.tsv からコール毎のラベルを読む → {(chrom,start,end,type): meta}
    候補の並べ替え/絞り込み (⚠ALT 以外の軸) に使う。refine 後なら EXCLUDE/検証列も拾える。"""
    meta = {}
    if not path:
        return meta
    import csv as _csv
    with _open(path) as f:
        for r in _csv.DictReader(f, delimiter="\t"):
            try:
                c = r.get("chrom") or r.get("chromosome")
                key = (c, int(r["start"]), int(r["end"]), (r.get("type") or "").upper())
            except (KeyError, ValueError, TypeError):
                continue
            reason = r.get("Priority_Reason") or ""
            acmg = r.get("ACMG_class") or ""
            _t = (r.get("type") or "").upper()
            _dos = (r.get("TS3_gene_names") if ("DUP" in _t or "GAIN" in _t) else r.get("HI3_gene_names")) or ""
            _dos = ";".join(g for g in _dos.replace(",", ";").split(";") if g.strip())
            meta[key] = {
                # 2026-09-06: ensemble 行も dosage 感受性遺伝子 (ClinGen HI3 / TS3) を太字にする (099 の TSC2 が ensemble 行では太字でなかった)
                "dosage": _dos, "acmg_class": acmg, "acmg_score": r.get("ACMG_score") or "",
                "ens_callers": r.get("callers") or "", "ens_nc": int(r.get("n_callers") or 0),
                "n_genes_hi3": r.get("N_HI3_genes") or "",
                "acmg": {"Pathogenic": "P", "Likely pathogenic": "LP", "Benign": "B", "Likely benign": "LB"}.get(acmg, "VUS" if acmg else ""),
                "prio": (r.get("Priority") or "")[:2],              # P1/P2/P3/P4
                "mapp": (r.get("Mappability_flag") or ""),
                "nc": int(r.get("n_callers") or 0),
                "cn": r.get("copy_number") or "",
                "genes": (r.get("HI3_gene_names") or r.get("TS3_gene_names") or "")[:30],
                "excl": 1 if "EXCLUDE" in reason else 0,
                "verd": (r.get("verify_verdict") or ""),
            }
    return meta

def read_segments(path, confidences=("High", "ReviewRequired", "LowConfidence"), sample=None):
    """standalone cnv_wes_pipeline の cnv_segments.tsv → (bands, meta)。2026-09-05: run_one.sh 系は --ensemble を
    渡さないため ③④ が空 (regions=0) になっていた。DEL/DUP かつ指定 confidence の行だけを ③④ の候補にする。
    prio は confidence を P1(High)/P2(ReviewRequired)/P3(LowConfidence) に写像 (並べ替え・「臨床候補」絞込が効くように)。"""
    bands = {c: [] for c in CHROMS}
    meta = {}
    if not path:
        return bands, meta
    import csv as _csv
    pmap = {"High": "P1", "ReviewRequired": "P2", "LowConfidence": "P3", "HardFail": "P4"}
    with _open(path) as f:
        for r in _csv.DictReader(f, delimiter="\t"):
            t = (r.get("cnv_type") or "").upper()
            conf = r.get("confidence") or ""
            if t not in ("DEL", "DUP") or conf not in confidences:
                continue
            if sample and r.get("sample_id") and str(r.get("sample_id")) != str(sample):
                continue   # 2026-09-06: 複数検体の segments (PoN 同居) から対象検体だけを採る
            c = r.get("chrom") or ""
            if not c.startswith("chr"):
                c = "chr" + c
            if c not in bands:
                continue
            try:
                s_, e_ = int(r["start"]), int(r["end"])
            except (KeyError, ValueError):
                continue
            lab = f"standalone:{conf}"
            if r.get("filter_reason") and r.get("filter_reason") != "PASS":
                lab += f" ({r['filter_reason'][:40]})"
            bands[c].append((s_, e_, t, lab))
            acmg = r.get("acmg_cnv_class") or ""
            gl = [g for g in (r.get("gene_list") or "").split(";") if g and g != "."]
            meta[(c, s_, e_, t)] = {
                "acmg": {"Pathogenic": "P", "Likely pathogenic": "LP", "Benign": "B", "Likely benign": "LB"}.get(acmg, "VUS" if acmg else ""),
                "prio": pmap.get(conf, ""), "mapp": "low_mappability" if "low_map" in (r.get("region_flags") or "") else "",
                "nc": 1 + len([x for x in (r.get("confirm_source") or "").split(";") if x]),
                "cn": r.get("cn_integer") or "",
                "genes": (r.get("dosage_genes") or ";".join(gl))[:30],
                "excl": 1 if conf == "HardFail" else 0,
                "verd": (r.get("baf_state") or ""),
                # ⓪ Summary 用 (2026-09-05): 領域・遺伝子・ACMG・BAF・根拠を一覧に出す
                "kind": "segment", "conf": conf, "reason": r.get("filter_reason") or "",
                "ntg": r.get("n_targets") or "", "score": r.get("quality_score") or "", "sig": r.get("significance") or "",
                "log2": r.get("median_log2_ratio") or "", "acmg_class": acmg, "acmg_score": r.get("acmg_cnv_score") or "",
                "dosage": r.get("dosage_genes") or "", "genes_full": ";".join(gl)[:300], "n_genes": len(gl),
                "baf": r.get("baf_state") or "", "baf_ok": r.get("baf_supports_cnv") or "", "n_het": r.get("n_het") or "",
                "src": r.get("confirm_source") or "", "flags": r.get("region_flags") or "",
                "ortho": r.get("needs_orthogonal_confirmation") or "", "rescue": r.get("clinical_rescue") or "",
            }
    for c in bands:
        bands[c].sort()
    return bands, meta

def read_single_exon(path):
    """cnv_single_exon_check.py の single_exon_check.tsv → candidate/weak を ③④ の候補に追加 (1 ターゲット領域)。"""
    bands = {c: [] for c in CHROMS}
    meta = {}
    if not path or not os.path.exists(path):
        return bands, meta
    import csv as _csv
    with _open(path) as f:
        for r in _csv.DictReader(f, delimiter="\t"):
            if r.get("verdict") not in ("candidate", "weak"):
                continue
            c = r.get("chrom") or ""
            if c not in bands:
                continue
            try:
                s_, e_ = int(r["start"]), int(r["end"])
            except (KeyError, ValueError):
                continue
            t = r.get("direction") or "CNV"
            bands[c].append((s_, e_, t, f"single_exon:{r.get('verdict')} {r.get('gene','')} log2={r.get('log2','')} cohort_z={r.get('cohort_z','')}"))
            meta[(c, s_, e_, t)] = {"acmg": "", "prio": "P2" if r.get("verdict") == "candidate" else "P3", "mapp": "", "nc": 1,
                                   "cn": "", "genes": (r.get("gene") or "")[:30], "excl": 0, "verd": f"single_exon_{r.get('verdict')}",
                                   "kind": "single_exon", "conf": "SingleExon", "verdict": r.get("verdict") or "", "gene": r.get("gene") or "",
                                   "log2": r.get("log2") or "", "sig_sample": r.get("sig_sample") or "", "cohort_z": r.get("cohort_z") or "",
                                   "n_cohort_same_dir": r.get("n_cohort_same_dir") or "", "ntg": 1,
                                   "reason": "single_exon|orthogonal_confirmation_advised", "ortho": "True", "genes_full": r.get("gene") or ""}
    for c in bands:
        bands[c].sort()
    return bands, meta

def read_excluded_targets(path, sample=None, reason_key="low_mappability"):
    """standalone excluded_targets.tsv → {chrom: sorted [(start, end)]} (指定理由のターゲットのみ)。
    2026-09-06: IKBKG (分節重複, MAPQ<20 で深度 0) が ensemble 行では High/LP のまま出ていた → 領域内の
    低マッピング性ターゲット率を各候補に付け、ensemble 行は 50% 以上で ReviewRequired 相当に降格する。"""
    d = {c: [] for c in CHROMS}
    if not path or not os.path.exists(path):
        return d
    import csv as _csv
    with _open(path) as f:
        for r in _csv.DictReader(f, delimiter="\t"):
            if sample and r.get("sample_id") and str(r.get("sample_id")) != str(sample):
                continue
            if reason_key not in (r.get("exclusion_reason") or ""):
                continue
            c = r.get("chrom") or ""
            if c not in d:
                continue
            try:
                d[c].append((int(r["start"]), int(r["end"])))
            except (KeyError, ValueError):
                continue
    for c in d:
        d[c].sort()
    return d


def read_method_eval(dirpath):
    """CNV_METHOD_EVAL の method_eval/<method>/ (status.json, calls.bed) をまとめて読む。
    戻り値: (statuses: [{method,status,reason,n_calls}], calls: {method: {chrom: [(s,e,type)]}})。"""
    statuses, calls = [], {}
    if not dirpath or not os.path.isdir(dirpath):
        return statuses, calls
    for name in sorted(os.listdir(dirpath)):
        d = os.path.join(dirpath, name)
        sj = os.path.join(d, "status.json")
        if not os.path.isdir(d) or not os.path.exists(sj):
            continue
        try:
            st = json.load(open(sj))
        except Exception:
            st = {"method": name, "status": "failed", "reason": "status.json unreadable"}
        st.setdefault("method", name)
        statuses.append({k: st.get(k) for k in ("method", "status", "reason", "n_calls", "n_controls", "controls_excluded")})
        cb = os.path.join(d, "calls.bed")
        if os.path.exists(cb):
            per = {c: [] for c in CHROMS}
            for line in open(cb):
                p = line.rstrip("\n").split("\t")
                if len(p) < 4 or p[0] not in per:
                    continue
                try:
                    per[p[0]].append((int(p[1]), int(p[2]), p[3].upper()))
                except ValueError:
                    continue
            calls[st["method"]] = per
    return statuses, calls


def _frac_overlap(chrom, s, e, ivs):
    """区間 [s,e) が ivs (sorted (start,end)) と重なる塩基割合。"""
    tot = 0
    for a, b in ivs.get(chrom, []):
        if b <= s:
            continue
        if a >= e:
            break
        tot += min(e, b) - max(s, a)
    return tot / max(1, e - s)


def read_normalized_bins(path, sample=None):
    """standalone の normalized_bins.tsv (per-target log2_ratio_gc_corrected / z_score) → {chrom: [(start, end, log2, z)]} (2026-09-08)。
    standalone が呼ばなかった区間 (ensemble 側だけの行) にも「standalone が見た値」を出すために使う。"""
    out = {}
    if not path or not os.path.exists(path):
        return out
    import csv
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if sample and str(r.get("sample_id", sample)) != str(sample):
                continue
            try:
                c = r["chrom"] if str(r["chrom"]).startswith("chr") else "chr" + str(r["chrom"])
                l2 = float(r.get("log2_ratio_gc_corrected") or r.get("log2_ratio_raw") or "nan"); z = float(r.get("z_score") or "nan")
                out.setdefault(c, []).append((int(r["start"]), int(r["end"]), l2, z))
            except (KeyError, ValueError):
                continue
    for c in out:
        out[c].sort()
    return out


def annotate_standalone_stats(regions, nbins):
    """standalone 由来の統計 (sig/log2) が無い行に、区間内ターゲットの中央値 log2・平均 z・ターゲット数を m.sa_stat として付ける。"""
    if not nbins:
        return
    import bisect, statistics, math
    for r in regions:
        m = r.get("m") or {}
        if m.get("sig") not in ("", None) or m.get("kind") == "single_exon":
            continue
        arr = nbins.get(r["chrom"]) or []
        if not arr:
            continue
        starts = [x[0] for x in arr]
        i = bisect.bisect_left(starts, r["start"] - 1)
        vals = [(l2, z) for (s_, e_, l2, z) in arr[i:] if s_ < r["end"]] if i < len(arr) else []
        vals = [(l2, z) for l2, z in vals if not (math.isnan(l2) or math.isnan(z))]
        if not vals:
            continue
        m["sa_stat"] = {"n": len(vals), "log2": round(statistics.median(v[0] for v in vals), 2),
                        "z": round(sum(v[1] for v in vals) / len(vals), 1)}
        r["m"] = m


def annotate_regions_extra(regions, excluded=None, me_calls=None, min_ro=0.5):
    """各候補に 低マッピング性ターゲット率 (lowmapFrac) と 新規法ごとの一致 (m.me = {method: 1/0}) を付ける。"""
    for r in regions:
        tg = r.get("targets") or []
        lo, hi = r.get("inLo", 0), r.get("inHi", 0)
        inside = tg[lo:hi] if hi > lo else tg
        if excluded and inside:
            n_low = sum(1 for ts, te in inside if _frac_overlap(r["chrom"], ts, te, excluded) >= 0.5)
            r["lowmapFrac"] = round(n_low / len(inside), 2)
        else:
            r["lowmapFrac"] = 0.0
        if me_calls:
            hits = {}
            for method, per in me_calls.items():
                hit = 0
                for cs, ce, ct in per.get(r["chrom"], []):
                    if ct not in ("CNV", r["type"]) and r["type"] != "CNV":
                        continue
                    ov = min(r["end"], ce) - max(r["start"], cs)
                    if ov > 0 and (ov >= min_ro * (r["end"] - r["start"]) or ov >= min_ro * (ce - cs)):
                        hit = 1
                        break
                hits[method] = hit
            r.setdefault("m", {})["me"] = hits
    return regions


def read_sample_qc(path, sample=None):
    """cnv_wes_pipeline の sample_qc.tsv → dict (⓪ Summary の QC バナー)。"""
    if not path or not os.path.exists(path):
        return {}
    import csv as _csv
    with _open(path) as f:
        rows = list(_csv.DictReader(f, delimiter="\t"))
    if not rows:
        return {}
    r = next((x for x in rows if sample and x.get("sample_id") == sample), rows[0])
    return {k: r.get(k, "") for k in ("sample_id", "sex", "sample_noise", "noise_warn", "noise_fail", "n_reference", "n_ref_same_sex", "qc_status", "note")}

def merge_ensemble_into_segments(bands, ens_meta, seg_bands, seg_meta, min_ro=0.5):
    """2026-09-06: 同じ事象が「ensemble の帯」と「standalone の segment」で 2 行になっていた (099 の TSC2 欠失など)。
    standalone segment と相互 ≥min_ro 重複する同型の ensemble 帯は segment 側へ統合 (他 caller 名・n_callers・
    ensemble の ACMG/Priority を meta に付記) し、ensemble 帯を落とす。戻り値: 統合した件数。"""
    merged = 0
    for c in CHROMS:
        keep = []
        segs = seg_bands.get(c, [])
        for (s, e, t, lab) in bands.get(c, []):
            hit = None
            for (ss, se, st, _sl) in segs:
                if t != "CNV" and st != t:
                    continue
                ov = min(e, se) - max(s, ss)
                if ov > 0 and ov >= min_ro * (e - s) and ov >= min_ro * (se - ss):
                    hit = (c, ss, se, st)
                    break
            if hit is None:
                keep.append((s, e, t, lab))
                continue
            em = ens_meta.pop((c, s, e, t), {}) if ens_meta else {}
            sm = seg_meta.get(hit)
            # 2026-09-06: ensemble に standalone 自身が caller として入るようになった → 「他 caller」からは除いて数える
            _others = [x.strip() for x in (lab or "").replace(";", ",").split(",") if x.strip() and not x.strip().lower().startswith("standalone")]
            lab = ",".join(_others)
            if sm is not None:
                sm["ens_callers"] = lab or ""
                sm["ens_nc"] = len(_others)
                sm["ens_acmg"] = em.get("acmg", "")
                sm["ens_prio"] = em.get("prio", "")
                sm["ens_region"] = f"{c}:{s}-{e}"
                sm["nc"] = max(int(sm.get("nc") or 1), 1 + sm["ens_nc"])
                if not sm.get("src"):
                    sm["src"] = f"ensemble:{lab}" if lab else "ensemble"
                else:
                    sm["src"] = f"{sm['src']};ensemble:{lab}" if lab else sm["src"]
            merged += 1
        bands[c] = keep
    return merged


def read_clingen_dosage(path):
    """ClinGen gene curation list → {"HI": [genes with HI score 3], "TS": [genes with TS score 3]} (列 5 = HI, 列 13 = TS; '#' ヘッダ)。"""
    out = {"HI": [], "TS": []}
    if not path or not os.path.exists(path):
        return out
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 13:
                continue
            if p[4].strip() == "3":
                out["HI"].append(p[0].strip())
            if p[12].strip() == "3":
                out["TS"].append(p[0].strip())
    return out


def read_bait_check(path):
    """cnv_bait_check.py の JSON (status / expected_kit / inferred_kit / message_ja) → dict or None。"""
    if not path or not os.path.exists(path):
        return None
    try:
        d = json.load(open(path))
    except Exception:
        return None
    if not isinstance(d, dict) or not d.get("status"):
        return None
    return {"status": d.get("status"), "expected_kit": d.get("expected_kit"), "inferred_kit": d.get("inferred_kit"),
            "supported": d.get("supported_kits") or [], "message_ja": d.get("message_ja", ""),
            "pon_match": (d.get("pon") or {}).get("match_fraction"),
            "kits": [{k: r.get(k) for k in ("kit", "verdict", "ratio_exclusive_vs_shared", "ratio_kit_vs_shared", "exclusive_bp")}
                     for r in (d.get("kits") or [])]}


def build_summary(sample, regions, callability_json=None, sex_check=None, npon=0, sample_qc=None, bait=None, n_merged=0, method_eval=None, xhmm_ran=False, clingen=None):
    """⓪ Summary タブ用の集計 (confidence×DEL/DUP, 単一エクソン, ACMG P/LP, dosage 遺伝子) + callability 文 + 性別整合。"""
    from collections import Counter
    cnt = Counter()
    for r in regions:
        m = r.get("m") or {}
        if m.get("kind") == "single_exon":
            cnt[f"単一エクソン {m.get('verdict', '')}"] += 1
        elif m.get("conf"):
            cnt[f"{m['conf']} {r['type']}"] += 1
        else:
            cnt[f"ensemble {r['type']}"] += 1
        if r.get("acmg") in ("P", "LP"):
            cnt["ACMG P/LP"] += 1
        if m.get("dosage"):
            cnt["dosage 感受性遺伝子を含む"] += 1
        if m.get("rescue") == "True":
            cnt["臨床レスキュー遺伝子"] += 1
    order = ["High DEL", "High DUP", "ReviewRequired DEL", "ReviewRequired DUP", "LowConfidence DEL", "LowConfidence DUP",
             "単一エクソン candidate", "単一エクソン weak", "ACMG P/LP", "dosage 感受性遺伝子を含む", "臨床レスキュー遺伝子"]
    counts = [[k, cnt[k]] for k in order if cnt.get(k)] + [[k, v] for k, v in cnt.items() if k not in order]
    src = Counter()
    for r in regions:
        m = r.get("m") or {}
        src["single_exon" if m.get("kind") == "single_exon" else ("standalone" if m.get("conf") else "ensemble_only")] += 1
        if not m.get("conf") and m.get("kind") != "single_exon" and int(r.get("nc") or 0) <= 1:
            src["ensemble_single_caller"] += 1
    callers = set()
    import re as _re
    for r in regions:
        m = r.get("m") or {}
        # ensemble 行の callers 列 (例 "ClinCNV,gCNV") と、統合された standalone 行の ens_callers だけを caller 名の母集団にする
        src_lab = "" if m.get("conf") or m.get("kind") == "single_exon" else (r.get("callers") or "")
        for x in (src_lab + "," + (m.get("ens_callers") or "")).replace(";", ",").split(","):
            x = _re.sub(r"\s*\(.*$", "", x.strip())
            if x and _re.match(r"^[A-Za-z][A-Za-z0-9_+-]*$", x) and not x.startswith(("standalone", "single_exon", "ensemble")):
                callers.add(x)
    out = {"sample": sample, "counts": counts, "n_regions": len(regions), "npon": npon,
           "sources": dict(src), "n_merged": n_merged,
           "callers_run": (["standalone"] if src.get("standalone") else []) + sorted(callers | ({"XHMM"} if xhmm_ran else set()))}
    if bait:
        out["bait"] = bait
    if method_eval:
        out["method_eval"] = method_eval
    if clingen and (clingen.get("HI") or clingen.get("TS")):
        out["dosage_map"] = clingen
    if sample_qc:
        out["qc"] = sample_qc
    if callability_json and os.path.exists(callability_json):
        try:
            cj = json.load(open(callability_json))
            out["callability"] = cj.get("statement_ja", "")
            # 2026-09-06: 除外した基準と件数を Summary に明記 (cnv_wes_pipeline.py の一次セグメント化前フィルタ)
            out["exclusion"] = {"bins_total": cj.get("bins_total"), "bins_excluded": cj.get("bins_excluded"),
                                "reasons": cj.get("exclusion_reasons") or {}}
        except Exception:
            pass
    if sex_check and os.path.exists(sex_check):
        try:
            rows = [l.rstrip("\n").split("\t") for l in open(sex_check) if l.strip()]
            if len(rows) >= 2:
                out["sex"] = "; ".join(f"{k}={v}" for k, v in zip(rows[0], rows[1]))
        except Exception:
            pass
    return out

def read_baf(path, max_points=200000):
    """het-SNP BAF TSV (sample_id, chrom, pos, baf; make_baf.py / bcftools query 由来) → {chrom: [(pos, baf), ...]}。
    ②の下段と ③④ の領域内に描く (0.5 のまま=2 コピー / 1/3・2/3 に分裂=CN3 / 消失=ヘテロ欠失・LOH)。"""
    d = {c: [] for c in CHROMS}
    if not path or not os.path.exists(path):
        return d
    with _open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        if "chrom" in hdr and "pos" in hdr and "baf" in hdr:
            ci, pi, bi = hdr.index("chrom"), hdr.index("pos"), hdr.index("baf")
        else:
            ci, pi, bi = 1, 2, 3
            f.seek(0)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(ci, pi, bi) or p[ci] not in d:
                continue
            try:
                d[p[ci]].append((int(p[pi]), round(float(p[bi]), 3)))
            except ValueError:
                continue
    n = sum(len(v) for v in d.values())
    if n > max_points:
        step = -(-n // max_points)
        d = {c: v[::step] for c, v in d.items()}
    for c in d:
        d[c].sort()
    return d

def read_alt_bed(path):
    """ALT被覆領域 BED → {chrom: [(s,e),...]} (座標ソート)。2026-08-21: 非alt-aware整列では
    この区間のリードが MAPQ 0 になり深度 0 (偽ホモ欠失) に見えるため、ビューアで明示する。"""
    d = {c: [] for c in CHROMS}
    if not path:
        return d
    with _open(path) as f:
        for line in f:
            if line.startswith(("track", "#", "browser")):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3 and p[0] in d:
                try:
                    d[p[0]].append((int(p[1]), int(p[2])))
                except ValueError:
                    pass
    for c in d:
        d[c].sort()
    return d

def _overlaps_alt(alt_rows, alt_starts, s, e):
    """ターゲット(s,e)が ALT 区間と重なるか (ソート済み区間に対する二分探索)"""
    if not alt_rows:
        return 0
    i = bisect.bisect_right(alt_starts, e)
    while i > 0:
        i -= 1
        a_s, a_e = alt_rows[i]
        if a_e < s:
            break
        if a_s <= e and a_e >= s:
            return 1
    return 0

def build_regions(bands, case_counts, pon_names, pon_matrix, alt=None, gmap=None, case0_counts=None, caseR_counts=None, ens_meta=None):
    """アンサンブルCNVごとに ③④用のper-targetウィンドウを構築"""
    if not any(case_counts.values()) or not pon_names:
        return [], []
    # 検体・PoN各検体の全ゲノム平均 (正規化係数)
    case_all = [x[2] for c in CHROMS for x in case_counts[c]]
    case_mean = statistics.mean(case_all) if case_all else 1.0
    # MAPQ≥0 (全リード) の患者深度: 赤線(MAPQ≥20)が0のとき橙線が回復するか=ALT/multi-mapping判定用
    case0_counts = case0_counts or {}
    case0_all = [x[2] for c in CHROMS for x in case0_counts.get(c, [])]
    case0_mean = statistics.mean(case0_all) if case0_all else 1.0
    # ALT-rescue後 MAPQ≥20 (緑線): 整列を直した「修復結果」。rescue後も0のままなら真の欠失側
    caseR_counts = caseR_counts or {}
    caseR_all = [x[2] for c in CHROMS for x in caseR_counts.get(c, [])]
    caseR_mean = statistics.mean(caseR_all) if caseR_all else 1.0
    npon = len(pon_names)
    sums = [0.0] * npon
    cnt = 0
    for c in CHROMS:
        for _, _, vals in pon_matrix[c]:
            cnt += 1
            for i in range(min(npon, len(vals))):
                sums[i] += vals[i]
    pon_means = [(s / cnt if cnt else 1.0) or 1.0 for s in sums]

    regions = []
    for c in CHROMS:
        ponrows = pon_matrix[c]
        caserows = case_counts[c]
        if not ponrows or not caserows:
            continue
        pon_starts = [r[0] for r in ponrows]
        case_map = {(r[0], r[1]): r[2] for r in caserows}
        case0_map = {(r[0], r[1]): r[2] for r in case0_counts.get(c, [])}
        caseR_map = {(r[0], r[1]): r[2] for r in caseR_counts.get(c, [])}
        alt_rows = (alt or {}).get(c, [])
        alt_starts = [r[0] for r in alt_rows]
        for (s, e, t, lab) in bands[c]:
            lo = bisect.bisect_left(pon_starts, s)
            hi = bisect.bisect_right(pon_starts, e)
            lo_f = max(0, lo - FLANK_TARGETS)
            hi_f = min(len(ponrows), hi + FLANK_TARGETS)
            rows = ponrows[lo_f:hi_f]
            if len(rows) < 2:
                continue
            step = max(1, len(rows) // MAX_REGION_TARGETS)
            rows = rows[::step]
            targets, case_nd, case0_nd, caseR_nd, pon_nd, pon_stats, alt_flags, genes = [], [], [], [], [], [], [], []
            # PoN個別線: 広い領域でも表示スタイルを変えないため、常に埋め込む。
            # セル予算を超える場合は検体を等間隔に間引く (凡例に「n本を表示」と明示)。
            n_show = min(npon, max(8, PON_EMBED_CELLS // max(1, len(rows))))
            stride = max(1, npon // n_show)
            sel = list(range(0, npon, stride))[:n_show]
            for (ts, te, vals) in rows:
                cv = case_map.get((ts, te))
                cn_case = round(cv / case_mean, 3) if cv is not None else None
                cv0 = case0_map.get((ts, te))
                cn_case0 = round(cv0 / case0_mean, 3) if cv0 is not None else None
                cvR = caseR_map.get((ts, te))
                cn_caseR = round(cvR / caseR_mean, 3) if cvR is not None else None
                nds = [round(vals[i] / pon_means[i], 3) for i in range(min(npon, len(vals)))]
                mu = statistics.mean(nds)
                sd = statistics.pstdev(nds) if len(nds) > 1 else 0.0
                targets.append([ts, te])
                genes.append(gene_at(gmap, c, ts, te))
                case_nd.append(cn_case)
                case0_nd.append(cn_case0)
                caseR_nd.append(cn_caseR)
                alt_flags.append(_overlaps_alt(alt_rows, alt_starts, ts, te))
                pon_stats.append([round(mu, 3), round(sd, 3),
                                  round(min(nds), 3), round(max(nds), 3)])
                pon_nd.append([nds[i] for i in sel])
            m = (ens_meta or {}).get((c, s, e, t), {})
            regions.append({
                "chrom": c, "start": s, "end": e, "type": t, "callers": lab,
                "acmg": m.get("acmg", ""), "prio": m.get("prio", ""),
                "mapp": m.get("mapp", ""), "nc": m.get("nc", 0), "cnv": m.get("cn", ""),
                "genes2": m.get("genes", ""), "excl": m.get("excl", 0), "verd": m.get("verd", ""),
                "inLo": max(0, (lo - lo_f) // step), "inHi": max(0, (hi - lo_f)) // step,
                "targets": targets, "case": case_nd, "case0": case0_nd, "caseR": caseR_nd, "genes": genes,
                "ponStats": pon_stats, "pon": pon_nd, "ponShown": len(sel),
                "alt": alt_flags, "m": m,
                "altFrac": round(sum(alt_flags[max(0,(lo-lo_f)//step):max(0,(hi-lo_f))//step or 1]) / max(1, (max(0,(hi-lo_f))//step) - max(0,(lo-lo_f)//step)), 2),
            })
    order = {c: i for i, c in enumerate(CHROMS)}
    regions.sort(key=lambda r: (order[r["chrom"]], r["start"]))
    return regions, pon_names

def pattern_svg():
    """①〜④ の陽性/陰性 典型パターン模式図 (SVG, 依存ゼロ)。docs にも同じ図を出力できる。
    配色: 赤=DEL / 青=DUP / 紫=ALT重複 / 黒=患者 / 灰=PoN"""
    seed = [12345]
    def rnd():
        seed[0] = (seed[0] * 1103515245 + 12345) % 2**31
        return seed[0] / 2**31 - 0.5
    PW, PH = 300, 150; ML, MT = 34, 26
    RED, BLUE, PURPLE = "rgba(214,39,40,.16)", "rgba(31,119,180,.16)", "rgba(150,0,150,.15)"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="940" height="690" viewBox="0 0 940 690" font-family="sans-serif" font-size="10">']
    def panel(k, row, title, caption, body):
        ox, oy = 8 + (k % 3) * 312, 20 + row * 166
        g = [f'<g transform="translate({ox},{oy})">',
             f'<rect x="0" y="0" width="{PW}" height="{PH+8}" fill="#fff" stroke="#d6d9de" rx="6"/>',
             f'<text x="6" y="13" font-size="11" font-weight="bold">{title}</text>']
        g += body
        g.append(f'<text x="6" y="{PH-3}" fill="#333">{caption}</text>')
        g.append('</g>')
        out.extend(g)
    def axis(ymax, ticks, yf):
        g = []
        for v in ticks:
            g.append(f'<line x1="{ML}" y1="{yf(v):.1f}" x2="{PW-8}" y2="{yf(v):.1f}" stroke="{"#999" if v in (2, 1.0) and ymax != 2.0 or (ymax == 2.0 and v == 1.0) else "#eceef2"}"/>')
            g.append(f'<text x="{ML-6}" y="{yf(v)+3:.1f}" text-anchor="end" fill="#555">{v:g}</text>')
        return g
    def rowlabel(row, text):
        out.append(f'<text x="8" y="{14 + row * 166}" font-size="12" font-weight="bold" fill="#3f51b5">{text}</text>')

    # ── 行0: ① Genome View (点=ビンのCN, 24染色体) ──
    rowlabel(0, "① Genome View — 数Mb以上・染色体腕レベル")
    NCH = 24
    def xg(ci, f): return ML + (ci + f) / NCH * (PW - ML - 8)
    def yc(v, ymax=4): return MT + (PH - MT - 22) * (1 - max(0, min(v, ymax)) / ymax)
    def genome_body(cn_of, bands, wave=0.0):
        g = axis(4, [0, 1, 2, 3, 4], yc)
        for (ci0, f0, ci1, f1, col) in bands:
            g.append(f'<rect x="{xg(ci0,f0):.1f}" y="{MT}" width="{xg(ci1,f1)-xg(ci0,f0):.1f}" height="{PH-MT-22}" fill="{col}"/>')
        for ci in range(NCH):
            col = "#e6194b" if ci % 2 == 0 else "#4363d8"
            for j in range(14):
                f = (j + 0.5) / 14
                v = cn_of(ci, f) + rnd() * 0.35 + (wave * __import__("math").sin((ci + f) * 1.3) if wave else 0)
                g.append(f'<circle cx="{xg(ci,f):.1f}" cy="{yc(v):.1f}" r="1.3" fill="{col}" opacity=".75"/>')
        g.append(f'<text x="{PW/2:.0f}" y="{PH-12}" text-anchor="middle" fill="#888" font-size="9">chr1 … chr22 X Y →</text>')
        return g
    panel(0, 0, "陽性: トリソミー (染色体全体が CN=3)", "1本の染色体の点が丸ごと 3 に上がる → 21/18/13 トリソミー等",
          genome_body(lambda ci, f: 3.0 if ci == 20 else 2.0, [(20, 0, 21, 0, BLUE)]))
    panel(1, 0, "陽性: 腕レベル欠失 (CN=1)", "染色体の半分 (腕) が連続して 1 へ → 大きな欠失。②で境界確認",
          genome_body(lambda ci, f: 1.0 if (ci == 4 and f > 0.5) else 2.0, [(4, 0.5, 5, 0, RED)]))
    panel(2, 0, "陰性/注意: 全体がうねる・chrX=1", "波打ち=GC偏り等の品質問題。男性なら chrX=1・chrY あり は正常",
          genome_body(lambda ci, f: 1.0 if ci == 22 else (1.0 if ci == 23 else 2.0), [], wave=0.45))

    # ── 行1: ② Chromosome View (1染色体内の点 + セグメント線) ──
    rowlabel(1, "② Chromosome View — 0.1〜0.5 Mb 以上・位置と周囲")
    NP = 90
    def xc(i): return ML + (i + 0.5) / NP * (PW - ML - 8)
    def chrom_body(cn_of, bands, gap=None, alt=None):
        g = axis(4, [0, 1, 2, 3, 4], yc)
        if alt:
            g.append(f'<rect x="{xc(alt[0]):.1f}" y="{MT}" width="{xc(alt[1])-xc(alt[0]):.1f}" height="{PH-MT-22}" fill="{PURPLE}"/>')
        for (i0, i1, col) in bands:
            g.append(f'<rect x="{xc(i0):.1f}" y="{MT}" width="{xc(i1)-xc(i0):.1f}" height="{PH-MT-22}" fill="{col}"/>')
        segs = []
        for i in range(NP):
            if gap and gap[0] <= i < gap[1]:
                continue
            v = cn_of(i)
            if alt and alt[0] <= i < alt[1]:
                v = 0.05
            g.append(f'<circle cx="{xc(i):.1f}" cy="{yc(v + rnd()*0.3):.1f}" r="1.6" fill="#4363d8" opacity=".7"/>')
        # セグメント線 (平均)
        i = 0
        while i < NP:
            j = i
            while j + 1 < NP and abs(cn_of(j + 1) - cn_of(i)) < 0.01 and not (gap and gap[0] <= j + 1 < gap[1]):
                j += 1
            if not (gap and gap[0] <= i < gap[1]):
                v = 0.05 if (alt and alt[0] <= i < alt[1]) else cn_of(i)
                g.append(f'<line x1="{xc(i):.1f}" y1="{yc(v):.1f}" x2="{xc(j):.1f}" y2="{yc(v):.1f}" stroke="#111" stroke-width="2"/>')
            i = j + 1
        g.append(f'<text x="{PW/2:.0f}" y="{PH-12}" text-anchor="middle" fill="#888" font-size="9">染色体上の位置 (Mb) →</text>')
        return g
    panel(0, 1, "陽性: 大欠失 (数百kb〜Mb, CN=1)", "点とセグメント線(黒)が連続して 1 へ → ③で遺伝子確認",
          chrom_body(lambda i: 1.0 if 35 <= i < 55 else 2.0, [(35, 55, RED)]))
    panel(1, 1, "陽性/注意: モザイク (CN≈1.5 や 2.5)", "中間値に揃う = モザイク、または細胞混在。BAF と併せて判断",
          chrom_body(lambda i: 2.5 if 30 <= i < 60 else 2.0, [(30, 60, BLUE)]))
    panel(2, 1, "偽陽性: セントロメア欠落・ALT 区間", "点が無い=ターゲット無し(判定不能)。紫帯の 0 は整列起因",
          chrom_body(lambda i: 2.0, [(62, 75, RED)], gap=(40, 50), alt=(62, 75)))

    # ── 行2: ③ Gene/Exon View (棒=エクソン推定CN) ──
    rowlabel(2, "③ Gene/Exon View — 1〜数エクソン (棒1本=1ターゲット)")
    NB = 22
    def xb(i): return ML + (i + 0.15) / NB * (PW - ML - 8)
    bw = (PW - ML - 8) / NB * 0.7
    def exon_body(cn_of, band, alt=None, noisy=False):
        g = axis(4, [0, 1, 2, 3, 4], yc)
        if alt:
            g.append(f'<rect x="{xb(alt[0])-2:.1f}" y="{MT}" width="{xb(alt[1])-xb(alt[0]):.1f}" height="{PH-MT-22}" fill="{PURPLE}"/>')
        if band:
            g.append(f'<rect x="{xb(band[0])-2:.1f}" y="{MT}" width="{xb(band[1])-xb(band[0]):.1f}" height="{PH-MT-22}" fill="{band[2]}"/>')
        for i in range(NB):
            v = cn_of(i) + rnd() * (0.9 if noisy else 0.25)
            if alt and alt[0] <= i < alt[1]:
                v = 0.05 + abs(rnd()) * 0.1
            v = max(0.03, v)
            col = "#d62728" if v <= 1.4 else ("#1f77b4" if v >= 2.6 else "#7b8394")
            g.append(f'<rect x="{xb(i):.1f}" y="{yc(v):.1f}" width="{bw:.1f}" height="{yc(0)-yc(v):.1f}" fill="{col}"/>')
        g.append(f'<text x="{PW/2:.0f}" y="{PH-12}" text-anchor="middle" fill="#888" font-size="9">エクソン (等間隔) →</text>')
        return g
    panel(0, 2, "陽性: 複数エクソン欠失 (CN=1)", "連続する数本が揃って 1 (赤) → 本物の可能性大。④で最終確認",
          exon_body(lambda i: 1.0 if 8 <= i < 14 else 2.0, (8, 14, RED)))
    panel(1, 2, "陽性: 重複 (CN=3) / 要確認: 1エクソンのみ", "左: 連続して 3 (青) は本物。右端: 1本だけ 1 → IGV・④で確認",
          exon_body(lambda i: 3.0 if 3 <= i < 9 else (1.0 if i == 18 else 2.0), (3, 9, BLUE)))
    panel(2, 2, "偽陽性: ALT 区間で 0 / 低深度でばらつく", "紫帯の 0 は整列起因。上下にばらつく=低深度で判定不能",
          exon_body(lambda i: 2.0, None, alt=(12, 18), noisy=True))

    # ── 行3: ④ Read-depth View (XHMM型) ──
    rowlabel(3, "④ Read-depth View (XHMM型) — 赤線=患者, 灰線=PoN各検体")
    N = 24
    def x4(i): return ML + (i + 0.5) / N * (PW - ML - 8)
    def y4(v): return MT + (PH - MT - 22) * (1 - max(0, min(v, 2.0)) / 2.0)
    def poly(vals, color, width):
        pts = " ".join(f"{x4(i):.1f},{y4(v):.1f}" for i, v in enumerate(vals))
        return f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="{width}"/>'
    def rd_body(fpat, typ, band, noise, alt=None, band2=None):
        g = []
        if band2:
            g.append(f'<rect x="{x4(band2[0])-4:.1f}" y="{MT}" width="{x4(band2[1]-1)-x4(band2[0])+8:.1f}" height="{PH-MT-22}" fill="{BLUE}"/>')
        if alt:
            g.append(f'<rect x="{x4(alt[0])-4:.1f}" y="{MT}" width="{x4(alt[1]-1)-x4(alt[0])+8:.1f}" height="{PH-MT-22}" fill="{PURPLE}"/>')
        g.append(f'<rect x="{x4(band[0])-4:.1f}" y="{MT}" width="{x4(band[1]-1)-x4(band[0])+8:.1f}" height="{PH-MT-22}" fill="{RED if typ == "DEL" else BLUE}"/>')
        for v, lab in ((0, "0"), (0.5, "0.5"), (1.0, "1"), (1.5, "1.5"), (2.0, "2")):
            g.append(f'<line x1="{ML}" y1="{y4(v):.1f}" x2="{PW-8}" y2="{y4(v):.1f}" stroke="{"#999" if v == 1.0 else "#eceef2"}"/>')
            g.append(f'<text x="{ML-6}" y="{y4(v)+3:.1f}" text-anchor="end" fill="#555">{lab}</text>')
        for j in range(12):
            base = [1.0 + rnd() * 2 * noise for _ in range(N)]
            if alt:
                base = [0.02 + abs(rnd()) * 0.03 if alt[0] <= i < alt[1] else v for i, v in enumerate(base)]
            g.append(poly(base, "rgba(120,125,138,.55)", 1))
        g.append(poly([fpat(i) + rnd() * 0.08 for i in range(N)], "#e02020", 2.2))
        g.append(f'<text x="{PW/2:.0f}" y="{PH-12}" text-anchor="middle" fill="#888" font-size="9">ターゲット(エクソン) →</text>')
        return g
    panel(0, 3, "陽性: ヘテロ欠失 0.5 / 重複 1.5", "黒線だけが連続して雲から離れる (PoN は 1.0 のまま) → 本物",
          rd_body(lambda i: 0.5 if 5 <= i < 11 else (1.5 if 15 <= i < 21 else 1.0), "DEL", (5, 11), 0.07, band2=(15, 21)))
    panel(1, 3, "偽陽性: 誰でも乱れる領域", "灰色の雲が上下に大きく暴れ、患者はその中 → 信用しない",
          rd_body(lambda i: 1.0, "DEL", (8, 16), 0.35))
    panel(2, 3, "偽陽性: ALT 区間 / ノイズ: 単発", "紫帯で患者も PoN も 0 = MAPQ0 盲点。右の単発はノイズ",
          rd_body(lambda i: 0.02 if 4 <= i < 11 else (0.4 if i == 19 else 1.0), "DEL", (4, 11), 0.07, alt=(4, 11)))
    out.append('</svg>')
    return "\n".join(out)

HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="ja"><head><meta charset="utf-8">
<title>__SAMPLE__ — CNV 4-Level Viewer</title>
<style>
* { box-sizing:border-box; margin:0; padding:0; }
body { font-family:'Segoe UI',system-ui,sans-serif; background:#fff; color:#1a1a2e; padding:14px 18px; }
h1 { font-size:19px; margin-bottom:2px; }
.sub { color:#666; font-size:12px; margin-bottom:8px; }
.tabs { display:flex; gap:6px; margin-bottom:8px; flex-wrap:wrap; }
.tabs button { border:1px solid #cfd3da; background:#f4f5f7; border-radius:7px 7px 0 0;
  padding:7px 14px; font-size:13px; cursor:pointer; }
.tabs button.on { background:#3f51b5; color:#fff; border-color:#3f51b5; font-weight:600; }
.toolbar { display:flex; flex-wrap:wrap; gap:13px; align-items:center; background:#f4f5f7;
  border:1px solid #d6d9de; border-radius:8px; padding:8px 12px; margin-bottom:8px; font-size:12.5px; }
.toolbar label { display:flex; align-items:center; gap:5px; }
.toolbar input[type=range] { width:100px; }
select,button.small { border:1px solid #cfd3da; background:#fff; border-radius:6px;
  padding:3px 8px; font-size:12px; cursor:pointer; }
button.small:hover { background:#eef1ff; }
#wrap { position:relative; border:1px solid #d6d9de; border-radius:8px; background:#fff; }
canvas { display:block; width:100%; }
#tip { position:absolute; pointer-events:none; background:rgba(20,22,40,.92); color:#fff;
  font-size:11.5px; padding:5px 8px; border-radius:5px; display:none; white-space:nowrap; z-index:5; }
#colorPanel { display:none; background:#f4f5f7; border:1px solid #d6d9de; border-radius:8px; padding:10px 12px; margin-top:8px; }
.cgrid { display:grid; grid-template-columns:repeat(auto-fill,minmax(86px,1fr)); gap:6px; }
.cgrid label { display:flex; align-items:center; gap:4px; font-size:11.5px; }
.cgrid input[type=color] { width:26px; height:20px; border:none; background:none; cursor:pointer; }
.presets { margin-top:8px; display:flex; gap:8px; align-items:center; font-size:12px; }
#help { background:#f8f9fb; border:1px solid #e2e4ea; border-radius:8px; padding:10px 14px;
  margin-top:10px; font-size:12.5px; line-height:1.75; }
#help b { color:#3f51b5; }
.legend { display:inline-block; width:22px; height:3px; vertical-align:middle; border-radius:2px; }
#summaryPanel { display:none; }
.sumhead { background:#f4f5f7; border:1px solid #d6d9de; border-radius:8px; padding:10px 14px; margin-bottom:8px; font-size:12.5px; line-height:1.6; }
.stats { display:flex; flex-wrap:wrap; gap:10px; margin:6px 0; }
.stat { background:#fff; border:1px solid #d6d9de; border-radius:6px; padding:3px 9px; }
.note { margin-top:4px; } .muted { color:#777; }
.qc-FAIL { background:#f8d7da; border:1px solid #f1aeb5; border-radius:6px; padding:6px 10px; color:#721c24; }
.qc-WARN { background:#fff3cd; border:1px solid #ffe08a; border-radius:6px; padding:6px 10px; color:#856404; }
.qc-OK { color:#155724; }
details.fold summary { cursor:pointer; font-weight:600; list-style:disclosure-closed; }
details.fold[open] summary { margin-bottom:4px; }
details.fold[open] summary .fold-hint { display:none; }
details.fold .fold-hint { font-weight:400; }
details.fold .fold-body { font-weight:400; }
details.sumtitle summary { font-size:14px; }
.ck { color:#155724; white-space:nowrap; } .cx { color:#999; white-space:nowrap; } .cn { color:#856404; white-space:nowrap; }
.sumfilters { margin-bottom:6px; font-size:12.5px; display:flex; flex-wrap:wrap; gap:6px; align-items:center; }
.sumfilters button.on { background:#3f51b5; color:#fff; border-color:#3f51b5; }
.tblwrap { overflow-x:auto; border:1px solid #d6d9de; border-radius:8px; max-height:640px; overflow-y:auto; }
table.sum { border-collapse:collapse; font-size:12px; width:100%; }
table.sum th, table.sum td { border-bottom:1px solid #e6e8ee; padding:5px 7px; text-align:left; vertical-align:top; }
table.sum th { background:#f4f5f7; position:sticky; top:0; z-index:1; white-space:nowrap; }
th.sortable { cursor:pointer; } th.sortable.on { color:#3f51b5; }
td.mono { font-family:ui-monospace,Menlo,monospace; white-space:nowrap; }
td.DEL { color:#d62728; font-weight:600; white-space:nowrap; } td.DUP { color:#1f77b4; font-weight:600; white-space:nowrap; }
.conf { padding:1px 6px; border-radius:4px; font-size:11px; font-weight:600; white-space:nowrap; }
.conf.High { background:#d4edda; color:#155724; } .conf.ReviewRequired { background:#fff3cd; color:#856404; }
.conf.LowConfidence { background:#e2e3e5; color:#383d41; } .conf.SingleExon { background:#f8d7da; color:#721c24; }
.gl { color:#444; word-break:break-all; } td.ev { color:#666; max-width:320px; }
details.howto { background:#fff; border:1px solid #d6d9de; border-radius:8px; padding:8px 14px; margin-bottom:8px; font-size:12.5px; line-height:1.7; }
details.howto summary { cursor:pointer; font-weight:600; color:#3f51b5; }
details.howto h4 { font-size:12.5px; margin:8px 0 2px; color:#1a1a2e; }
details.howto ol, details.howto ul { padding-left:20px; }
details.howto code { background:#f1f3f7; padding:0 4px; border-radius:3px; }
.kw-del { color:#d62728; font-weight:600; } .kw-dup { color:#1f77b4; font-weight:600; } .kw-alt { color:#960096; font-weight:600; }
tr.c-High td:first-child { border-left:4px solid #28a745; } tr.c-ReviewRequired td:first-child { border-left:4px solid #ffc107; }
tr.c-SingleExon td:first-child { border-left:4px solid #dc3545; }
tr.exrow td { background:#fbfbfe; border-bottom:2px solid #d6d9de; }
ul.explain { margin:2px 0 2px 18px; line-height:1.6; font-size:12px; color:#333; }
</style></head><body>
<h1>__SAMPLE__ — CNV Viewer（4段階）</h1>
<div class="sub">ビン=__NBINS__ / セグメント=__NSEGS__ / CNV候補=__NBANDS__ / PoN=__NPON__検体 / ALT被覆区間=__NALT__ / BAF SNP (het+hom-alt)=__NBAF__ __IGVLINK__</div>

<div class="tabs">
  <button id="tab0">⓪ Summary（候補一覧）</button>
  <button id="tab1" class="on">① Genome View</button>
  <button id="tab2">② Chromosome View</button>
  <button id="tab3">③ Gene/Exon View</button>
  <button id="tab4">④ Read-depth View (XHMM型)</button>
</div>

<div class="toolbar">
  <span id="ctl12s" style="display:contents">
    <label>マーカー <input type="range" id="msize" min="0.5" max="6" step="0.25" value="1.6"><span id="msizeVal">1.6</span>px</label>
    <label>配色 <select id="colorMode"><option value="chrom">染色体別</option><option value="state">Gain/Loss別</option></select></label>
    <label><input type="checkbox" id="showSeg" checked> セグメント</label>
    <label><input type="checkbox" id="showBand" checked> CNV帯</label>
    <label>帯の範囲 <select id="bandMode" title="①②に描く候補区間の範囲。既定は ⓪ Summary の絞込と同じ (単一 caller の ensemble 帯や LowConfidence は描かない)"><option value="sum" selected>⓪の絞込と同じ</option><option value="high">High のみ</option><option value="hr">High + ReviewRequired</option><option value="all">すべて (単一 caller・LowConfidence 含む)</option></select></label>
    <label>Y上限 <select id="ymax"><option>4</option><option selected>6</option><option>8</option></select></label>
    <button class="small" id="btnColors">🎨 Colors</button>
    <label id="chromSelWrap" style="display:none">染色体 <select id="chromSel"></select></label>
  </span>
  <span id="ctl34s" style="display:none">
    <label>CNVコール <select id="regionSel" style="max-width:390px"></select></label>
    <label>並替 <select id="regionSort"><option value="pos">位置</option><option value="attn">注目度(P/LP→P2/P3)</option><option value="size">サイズ大→小</option><option value="nc">caller数</option><option value="nonalt">ALT以外を先に</option><option value="conf">信頼度 (High→ReviewRequired→LowConfidence)</option></select></label>
    <label>絞込 <select id="regionFilter"><option value="hr">High + ReviewRequired</option><option value="high">High のみ</option><option value="rr">ReviewRequired のみ</option><option value="lc">LowConfidence のみ</option><option value="se">単一エクソン点検</option><option value="all">すべて</option><option value="noalt">⚠ALT以外</option><option value="altonly">⚠ALTのみ</option><option value="noexcl">除外(EXCLUDE)を隠す</option><option value="clin">P/LP・P2/P3のみ</option><option value="nomap">低マップ以外</option></select></label>
    <button class="small" id="prevR">◀ 前</button><button class="small" id="nextR">次 ▶</button>
    <label id="rdModeWrap" style="display:none">表示 <select id="rdMode"><option value="depth">正規化深度</option><option value="z">z-score</option></select></label>
    <button class="small" id="zoomIn34" title="コール周辺に寄る (クリックでも可)">🔍＋拡大</button>
    <button class="small" id="zoomOut34">🔍－縮小</button>
    <button class="small" id="zoomAll34">全幅</button>
  </span>
  <button class="small" id="btnPng">PNG保存</button>
  <button class="small" id="btnPattern">📐 模式図(陽性/陰性)</button>
  <span id="zoomLabel" style="color:#3f51b5;font-weight:600"></span>
</div>

<div id="summaryPanel"></div>
<div id="wrap"><canvas id="cv"></canvas><div id="tip"></div></div>

<div id="colorPanel">
  <div class="cgrid" id="cgrid"></div>
  <div class="presets">プリセット:
    <button class="small" data-p="default">Default</button><button class="small" data-p="rainbow">Rainbow</button>
    <button class="small" data-p="alternating">2色交互</button><button class="small" data-p="dark">Dark</button>
    Gain(DUP) <input type="color" id="gainC" value="#1f77b4"> Loss(DEL) <input type="color" id="lossC" value="#d62728">
  </div>
</div>

<div id="help"></div>
<div id="patternPanel" style="display:none;margin-top:10px;border:1px solid #e2e4ea;border-radius:8px;padding:10px 14px;background:#fff">
<div style="font-weight:600;margin-bottom:6px">①〜④ の典型パターン（模式図）— 赤=DEL(欠失)、青=DUP(重複)、紫=ALT重複区間、赤線=患者、灰=PoN各検体</div>
__PATTERN_SVG__
</div>

<script>
const DATA = __DATA__;
const CHROMS = DATA.chroms, LEN = DATA.len, REGIONS = DATA.regions;
const PALETTES = {
 default: ["#e6194b","#3cb44b","#4363d8","#f58231","#911eb4","#42d4f4","#f032e6","#bfef45",
  "#fabed4","#469990","#dcbeff","#9a6324","#800000","#aaffc3","#808000","#ffd8b1",
  "#000075","#a9a9a9","#e6beff","#2f4f4f","#ff7f0e","#17becf","#8c564b","#7f7f7f"],
 rainbow: Array.from({length:24},(_,i)=>`hsl(${Math.round(i*360/24)},72%,45%)`),
 alternating: Array.from({length:24},(_,i)=> i%2 ? "#ff8c00" : "#3f51b5"),
 dark: Array.from({length:24},(_,i)=>`hsl(${Math.round(i*360/24)},48%,30%)`),
};
let colors = PALETTES.default.slice();
let view = 1, zoomChrom = null, regionIdx = 0, flank34 = 25;  // ③④で表示するコール左右のターゲット数 (null=全幅)

const BAF = DATA.baf||{}, HAS_BAF = Object.keys(BAF).some(c=>BAF[c]&&BAF[c].length);
const BAF_H = HAS_BAF ? 132 : 0;   // ②③④ の下段に BAF トラック (het SNP) を追加 (2026-09-05)
const cv = document.getElementById("cv"), ctx = cv.getContext("2d");
const tip = document.getElementById("tip");
const H = 500, PAD_L = 56, PAD_R = 14, PAD_T = 16; let PAD_B = 50;  // ③④は draw() で 84 に広げ遺伝子軸を置く

function genomeLayout(){ const gap = .006*CHROMS.reduce((a,c)=>a+LEN[c],0);
  let off={},x=0; for(const c of CHROMS){off[c]=x;x+=LEN[c]+gap;} return {off,total:x-gap}; }
const GL = genomeLayout();

function setupCanvas(){ const W=cv.parentElement.clientWidth, dpr=window.devicePixelRatio||1;
  const HT=H+(view>=1&&view<=4?BAF_H:0);
  cv.width=W*dpr; cv.height=HT*dpr; cv.style.height=HT+"px"; ctx.setTransform(dpr,0,0,dpr,0,0);
  ctx.clearRect(0,0,W,HT); return W; }
// ── BAF トラック (het SNP のアレル比): 0.5=2コピー / 1/3・2/3=重複 / 消失=ヘテロ欠失・LOH ──
function bafStrip(W, pts, bands, note){
  if(!BAF_H) return; const top=H+4, h=BAF_H-30, plotW=W-PAD_L-PAD_R;
  ctx.fillStyle="#fafbfc"; ctx.fillRect(PAD_L,top,plotW,h);
  const y=v=>top+h-v*h;
  for(const [x1,x2,col] of bands){ ctx.fillStyle=col; ctx.fillRect(x1,top,Math.max(x2-x1,2),h); }
  for(const [v,col,dash] of [[0,"#e6e8ee",[]],[1,"#e6e8ee",[]],[1/3,"#b9c0cf",[3,3]],[2/3,"#b9c0cf",[3,3]],[0.5,"#999",[]]]){
    ctx.strokeStyle=col; ctx.lineWidth=v===0.5?1.2:1; ctx.setLineDash(dash);
    ctx.beginPath(); ctx.moveTo(PAD_L,y(v)); ctx.lineTo(W-PAD_R,y(v)); ctx.stroke(); }
  ctx.setLineDash([]);
  ctx.font="10.5px sans-serif"; ctx.fillStyle="#555"; ctx.textAlign="end";
  for(const [v,l] of [[0,"0"],[1/3,"1/3"],[0.5,"0.5"],[2/3,"2/3"],[1,"1"]]) ctx.fillText(l,PAD_L-6,y(v)+3.5);
  ctx.textAlign="start";
  ctx.save(); ctx.translate(13, top+h/2); ctx.rotate(-Math.PI/2); ctx.textAlign="center"; ctx.fillText("BAF (het SNP)",0,0); ctx.restore(); ctx.textAlign="start";
  ctx.fillStyle="rgba(50,55,90,.78)";
  for(const [x,b] of pts){ ctx.beginPath(); ctx.arc(x,y(b),pts.length>20000?1.1:1.7,0,6.284); ctx.fill(); }
  ctx.fillStyle="#666"; ctx.font="10.5px sans-serif";
  const BS0=(DATA.summary||{}).baf_stats||{}; const normalTxt=BS0.het_frac?"  【この検体の正常な見え方】常染色体の変異サイト "+(BS0.n_auto||0).toLocaleString()+" 個のうち het "+Math.round(BS0.het_frac*100)+"% (BAF 中央 "+BS0.het_p50+"、90% が "+BS0.het_p05+"〜"+BS0.het_p95+" の帯)、hom-alt "+Math.round(BS0.hom_frac*100)+"% (1.0 の線)。約 "+BS0.sites_per_mb+" サイト/Mb (エクソン周辺のみ)"+(BS0.chrX_het_frac!==undefined?"; chrX het "+Math.round(BS0.chrX_het_frac*100)+"% (男性なら ≈0)":"")+"。":"";
  if(normalTxt){ ctx.fillText(normalTxt.trim(), PAD_L+4, H+BAF_H-20); }
  ctx.fillText((note?note+"  ":"")+"BAF ("+pts.length.toLocaleString()+" 点; het と hom-alt): 0.5 のまま=2コピー / 1/3・2/3 に分裂=重複(CN3) / 0.5 の点が消えて 1.0 だけ残る=ヘテロ欠失・LOH / 点自体が無い=SNP 無し (無情報)", PAD_L+4, H+BAF_H-7); }
function regionBafPts(R,n,plotW){ // ③④: 領域内 het SNP をターゲット等間隔軸へ線形写像
  const arr=BAF[R.chrom]||[]; if(!arr.length||!n) return [];
  const s0=R.targets[0][0], e1=R.targets[n-1][1];
  let lo=0, hi=arr.length; while(lo<hi){ const m=(lo+hi)>>1; if(arr[m][0]<s0) lo=m+1; else hi=m; }
  const pts=[]; let ti=0;
  for(let k=lo;k<arr.length && arr[k][0]<=e1;k++){ const p=arr[k][0];
    while(ti<n-1 && R.targets[ti+1][0]<=p) ti++;
    const a=R.targets[ti][0], b=(ti<n-1)?R.targets[ti+1][0]:R.targets[ti][1]+1;
    const f=ti+Math.max(0,Math.min(1,(p-a)/Math.max(1,b-a)));
    pts.push([PAD_L+(f+.5)/n*plotW, arr[k][1]]); }
  return pts; }
function regionBafNote(R,n,pts){ if(!n) return ""; const s=R.targets[R.inLo]?R.targets[R.inLo][0]:R.start, e=R.targets[Math.max(R.inHi-1,0)]?R.targets[Math.max(R.inHi-1,0)][1]:R.end;
  const inside=(BAF[R.chrom]||[]).filter(([p])=>p>=s&&p<=e); const nh=inside.filter(([,b])=>b>0.15&&b<0.85).length, na=inside.length-nh;
  const BS=(DATA.summary||{}).baf_stats||{}; const pH=BS.het_frac; let txt="コール内 SNP "+inside.length+" 個 (het "+nh+" / hom-alt "+na+")。";
  if(inside.length&&pH){ if(nh===0){ const pr=Math.pow(1-pH,inside.length); txt+=" 2 コピーならこの検体では変異サイトの約 "+Math.round(pH*100)+"% が het (0.5) に出るはず。"+inside.length+" 個すべて hom-alt になる偶然の確率 ≈ "+(pr<0.001?"<0.001":pr.toFixed(pr<0.01?3:2))+(pr<0.01?" → ヘテロ欠失/LOH を強く支持":pr<0.1?" → 支持 (弱〜中)":" → SNP が少なく無情報に近い")+"。"; }
    else if(R.type==="DEL") txt+=" CN1 なら het は存在できないはず → het "+nh+" 個は矛盾 (偽陽性・モザイク・区間の取り過ぎを疑う)。"; }
  // 2026-09-07: 隣接 ±100 kb の het 数を併記 (表示窓 ±25 ターゲットでは捕捉配列が数 kb しかなく het が 0 でも偶然の範囲。
  //   欠失内だけ het が抜けているか、周囲まで LOH が続くかをその場で区別できるように)
  const FL=100000, all=BAF[R.chrom]||[];
  const cnt=(a,b)=>{ const q=all.filter(([p])=>p>=a&&p<=b); return [q.filter(([,v])=>v>0.15&&v<0.85).length, q.length]; };
  const L=cnt(s-FL,s-1), Rr=cnt(e+1,e+FL);
  const fl=" 隣接 ±100 kb: 左 het "+L[0]+"/"+L[1]+" サイト・右 het "+Rr[0]+"/"+Rr[1]+" サイト";
  txt+=fl+((L[0]+Rr[0])>0?" (周囲には het があり、LOH はコール内に限られる)。":((L[1]+Rr[1])>0?" (周囲にサイトはあるが het 無し → より広い LOH の可能性。窓を広げて確認)。":" (周囲に SNP サイト自体が無い = 情報無し。表示窓 ±25 ターゲットは捕捉配列が数 kb で het 0 でも偶然の範囲)。"));
  return txt; }
function yAxis(W, ymax, label, ticks){ const plotH=H-PAD_T-PAD_B;
  ctx.font="11px sans-serif"; ctx.fillStyle="#555";
  for(const v of ticks){ const y=PAD_T+plotH-v/ymax*plotH;
    ctx.strokeStyle = (label.startsWith("Copy")&&v===2)||(label.startsWith("正規")&&v===1)?"#999":"#eceef2";
    ctx.lineWidth = ((label.startsWith("Copy")&&v===2)||(label.startsWith("正規")&&v===1))?1.2:1;
    ctx.beginPath(); ctx.moveTo(PAD_L,y); ctx.lineTo(W-PAD_R,y); ctx.stroke();
    ctx.fillText(v, PAD_L-24, y+4); }
  ctx.save(); ctx.translate(13,PAD_T+(H-PAD_T-PAD_B)/2); ctx.rotate(-Math.PI/2);
  ctx.textAlign="center"; ctx.fillText(label,0,0); ctx.restore(); ctx.textAlign="start"; }

// ── ①② ゲノム/染色体ビュー ──────────────────────────────────────────────
function drawGenome(){
  const W=setupCanvas(), plotW=W-PAD_L-PAD_R, plotH=H-PAD_T-PAD_B;
  const ymax=+document.getElementById("ymax").value, msize=+document.getElementById("msize").value;
  const mode=document.getElementById("colorMode").value;
  const showSeg=document.getElementById("showSeg").checked, showBand=document.getElementById("showBand").checked;
  const gainC=document.getElementById("gainC").value, lossC=document.getElementById("lossC").value;
  const x2px = zoomChrom ? (c,p)=>PAD_L+p/LEN[zoomChrom]*plotW : (c,p)=>PAD_L+(GL.off[c]+p)/GL.total*plotW;
  const y2px = cn=>PAD_T+plotH-Math.min(cn,ymax)/ymax*plotH;
  yAxis(W,ymax,"Copy number",Array.from({length:ymax+1},(_,i)=>i));
  const chroms = zoomChrom?[zoomChrom]:CHROMS;
  if(zoomChrom){ // ALT-rescue後の per-target CN (緑点, CNVコール周辺のみデータ保持)
    let drewR=false;
    for(const R of REGIONS){ if(R.chrom!==zoomChrom || !(R.caseR||[]).some(v=>v!==null)) continue;
      for(let i=0;i<R.targets.length;i++){ const v=R.caseR[i], mu=R.ponStats[i][0];
        if(v===null||mu<=0.05) continue; drewR=true;
        ctx.fillStyle="rgba(10,143,60,.85)";
        ctx.beginPath(); ctx.arc(x2px(zoomChrom,(R.targets[i][0]+R.targets[i][1])/2), y2px(2*v/mu), 1.8, 0, 6.283); ctx.fill(); } }
    if(drewR){ ctx.fillStyle="#0a8f3c"; ctx.font="10.5px sans-serif";
      ctx.fillText("緑点 = ALT-rescue後の推定CN (CNVコール周辺のみ)", PAD_L+4, PAD_T+10); } }
  if(zoomChrom && DATA.alt && DATA.alt[zoomChrom]){ // hg38 ALT 被覆区間 (紫帯) = 非alt-aware整列では MAPQ0 → 深度0に見える
    ctx.fillStyle="rgba(150,0,150,.35)";
    for(const [s,e] of DATA.alt[zoomChrom]){ const x1=x2px(zoomChrom,s), x2=x2px(zoomChrom,e);
      ctx.fillRect(x1, PAD_T+plotH-7, Math.max(x2-x1,1), 7); }
    ctx.font="10.5px sans-serif"; ctx.fillStyle="#960096"; ctx.fillText("紫帯 = hg38 ALTコンティグ重複区間 (非alt-aware整列では深度0=偽ホモ欠失に見える)", PAD_L+4, PAD_T+plotH-10); }
  const bandKeys=visibleBandKeys();
  if(showBand) for(const c of chroms) for(const [s,e,t] of (DATA.bands[c]||[])){
    if(bandKeys && !bandKeys.has(`${c}:${s}-${e}:${t}`)) continue;
    ctx.fillStyle = t==="DEL"?"rgba(214,39,40,.16)":t==="DUP"?"rgba(31,119,180,.16)":"rgba(120,120,120,.12)";
    const x1=x2px(c,s),x2=x2px(c,e); ctx.fillRect(x1,PAD_T,Math.max(x2-x1,2),plotH); }
  ctx.textAlign="center";
  chroms.forEach((c,i)=>{ const x1=x2px(c,0),x2=x2px(c,LEN[c]);
    if(!zoomChrom&&i>0){ctx.strokeStyle="#e2e4ea";ctx.beginPath();ctx.moveTo(x1-1,PAD_T);ctx.lineTo(x1-1,PAD_T+plotH);ctx.stroke();}
    ctx.fillStyle=colors[CHROMS.indexOf(c)]; ctx.fillText(c.replace("chr",""),(x1+x2)/2,H-PAD_B+16); });
  ctx.fillStyle="#555"; ctx.fillText(zoomChrom?zoomChrom+" (Mb)":"Chromosome",PAD_L+plotW/2,H-8);
  if(zoomChrom){ const st=LEN[zoomChrom]>1.5e8?20:10;
    for(let mb=0;mb*1e6<LEN[zoomChrom];mb+=st){ const x=x2px(zoomChrom,mb*1e6);
      ctx.strokeStyle="#eceef2";ctx.beginPath();ctx.moveTo(x,PAD_T);ctx.lineTo(x,PAD_T+plotH);ctx.stroke();
      ctx.fillStyle="#888";ctx.fillText(mb,x,H-PAD_B+30);} }
  ctx.textAlign="start";
  for(const c of chroms){ const ci=CHROMS.indexOf(c);
    for(const [p,cn] of DATA.bins[c]){
      ctx.fillStyle = mode==="state"?(cn>=2.5?gainC:cn<=1.5?lossC:"#b9bdc9"):colors[ci];
      ctx.beginPath(); ctx.arc(x2px(c,p),y2px(cn),msize,0,6.284); ctx.fill(); } }
  if(showSeg){ ctx.lineWidth=2.4; ctx.strokeStyle="#111";
    for(const c of chroms) for(const [s,e,cn] of (DATA.segs[c]||[])){
      ctx.beginPath(); ctx.moveTo(x2px(c,s),y2px(cn)); ctx.lineTo(x2px(c,e),y2px(cn)); ctx.stroke(); } }
  if(BAF_H){ const pts=[]; for(const c of chroms) for(const [p,b] of (BAF[c]||[])) pts.push([x2px(c,p),b]);
    const bb=[]; if(showBand) for(const c of chroms) for(const [s,e,t] of (DATA.bands[c]||[]))
      if(!bandKeys || bandKeys.has(`${c}:${s}-${e}:${t}`)) bb.push([x2px(c,s),x2px(c,e), t==="DEL"?"rgba(214,39,40,.16)":t==="DUP"?"rgba(31,119,180,.16)":"rgba(120,120,120,.12)"]);
    bafStrip(W,pts,bb,""); }
}

// ── ③ Gene/Exon ビュー (エクソン等間隔・per-target CN) ────────────────────
function sliceRegion(R0){  // flank34 に応じてコール周辺だけを切り出す (③④ズーム)
  const n0=R0.targets.length;
  let v0=0, v1=n0;
  if(flank34!==null){ v0=Math.max(0,R0.inLo-flank34); v1=Math.min(n0,R0.inHi+flank34);
    if(v1-v0<2){ v0=0; v1=n0; } }
  return Object.assign({}, R0, {targets:R0.targets.slice(v0,v1), case:R0.case.slice(v0,v1),
    ponStats:R0.ponStats.slice(v0,v1), alt:R0.alt.slice(v0,v1),
    genes:(R0.genes||[]).slice(v0,v1), case0:(R0.case0||[]).slice(v0,v1),
    caseR:(R0.caseR||[]).slice(v0,v1),
    pon:R0.pon.length?R0.pon.slice(v0,v1):[], inLo:R0.inLo-v0, inHi:R0.inHi-v0});
}
function zoomLabel34(){ document.getElementById("zoomLabel").textContent =
  view>=3 ? (flank34===null?"表示: 全幅":`表示: コール±${flank34}ターゲット`) : ""; }
function axis34(R,n,x2px,plotW,caption){
  // Mb 目盛
  ctx.fillStyle="#666"; ctx.font="10.5px sans-serif"; ctx.textAlign="center";
  const st=Math.max(1,Math.round(n/9));
  for(let i=0;i<n;i+=st) ctx.fillText((R.targets[i][0]/1e6).toFixed(2), x2px(i), H-PAD_B+14);
  // 遺伝子名を座標位置に (連続する同一遺伝子ターゲットをまとめ、区間線+斜めラベル)
  const genes=R.genes||[];
  if(genes.some(g=>g)){
    const runs=[]; let g0=null,i0=0;
    for(let i=0;i<=n;i++){ const g=i<n?(genes[i]||""):null;
      if(g!==g0){ if(g0) runs.push([i0,i-1,g0]); g0=g; i0=i; } }
    const step=Math.max(1,Math.ceil(runs.length/26));
    ctx.font="10px sans-serif";
    runs.forEach((r,k)=>{ if(k%step) return; const [a,b,g]=r;
      const x1=x2px(a)-plotW/n*.4, x2=x2px(b)+plotW/n*.4, xm=(x1+x2)/2;
      ctx.strokeStyle="#9aa0ae"; ctx.lineWidth=1.6;
      ctx.beginPath(); ctx.moveTo(x1,H-PAD_B+21); ctx.lineTo(x2,H-PAD_B+21); ctx.stroke();
      ctx.save(); ctx.translate(xm,H-PAD_B+26); ctx.rotate(-0.55);
      ctx.textAlign="right"; ctx.fillStyle="#3f51b5"; ctx.fillText(g,2,9); ctx.restore(); });
    ctx.textAlign="center";
  }
  ctx.fillStyle="#666"; ctx.font="10.5px sans-serif";
  ctx.fillText(R.chrom+" (Mb) — "+caption, PAD_L+plotW/2, H-4);
  ctx.textAlign="start"; header3(R,n);
}
function drawExon(){
  const W=setupCanvas(), plotW=W-PAD_L-PAD_R, plotH=H-PAD_T-PAD_B;
  const R0=REGIONS[regionIdx]; if(!R0){noData("③に必要なデータ(患者counts/PoN行列)がありません");return;}
  const R=sliceRegion(R0); zoomLabel34();
  const n=R.targets.length, ymax=4;
  const x2px=i=>PAD_L+(i+.5)/n*plotW, y2px=cn=>PAD_T+plotH-Math.min(cn,ymax)/ymax*plotH;
  yAxis(W,ymax,"Copy number (推定)",[0,1,2,3,4]);
  // CNVコール範囲の背景
  ctx.fillStyle = R.type==="DEL"?"rgba(214,39,40,.14)":"rgba(31,119,180,.14)";
  ctx.fillRect(PAD_L+R.inLo/n*plotW, PAD_T, Math.max((R.inHi-R.inLo)/n*plotW,3), plotH);
  if(R.alt && R.alt.some(v=>v)){ ctx.fillStyle="rgba(150,0,150,.13)";
    for(let i=0;i<n;i++) if(R.alt[i]) ctx.fillRect(PAD_L+i/n*plotW, PAD_T, plotW/n+.6, plotH);
    ctx.font="11px sans-serif"; ctx.fillStyle="#960096";
    ctx.fillText(`紫 = hg38 ALT重複ターゲット ${R.alt.reduce((a,b)=>a+b,0)}/${n} (非alt-aware整列ではMAPQ0→深度0。alt-rescue後BAMか IGVキャプチャで確認)`, PAD_L+4, PAD_T+plotH-6); }
  // per-target CN = 2 × (患者正規化深度 / PoN平均正規化深度)
  for(let i=0;i<n;i++){
    const c=R.case[i], mu=R.ponStats[i][0];
    if(c===null||mu<=0.05) continue;
    const cn=2*c/mu, x=x2px(i);
    ctx.fillStyle = cn<=1.4?"#d62728":cn>=2.6?"#1f77b4":"#7b8394";
    ctx.fillRect(x-Math.max(plotW/n*.34,1.4), y2px(cn), Math.max(plotW/n*.68,2.8), PAD_T+plotH-y2px(cn));
    // ALT-rescue後の推定CN (緑の枠バー) — 紫帯領域で緑が2に戻れば整列起因、緑も低いままなら真の欠失候補
    if(R.caseR && R.caseR[i]!==null && mu>0.05){ const cnR=2*R.caseR[i]/mu, w=Math.max(plotW/n*.68,2.8);
      ctx.strokeStyle="#0a8f3c"; ctx.lineWidth=1.6;
      ctx.strokeRect(x-w/2, y2px(cnR), w, Math.max(PAD_T+plotH-y2px(cnR),1)); }
  }
  axis34(R,n,x2px,plotW,"棒1本 = 1ターゲット(≒エクソン), 等間隔表示 / 青字=遺伝子");
  if(BAF_H){ const pts=regionBafPts(R,n,plotW);
    bafStrip(W,pts,[[PAD_L+R.inLo/n*plotW, PAD_L+R.inHi/n*plotW, R.type==="DEL"?"rgba(214,39,40,.14)":"rgba(31,119,180,.14)"]], regionBafNote(R,n,pts)); }
}
function header3(R,n){ ctx.fillStyle="#333"; ctx.font="12px sans-serif";
  if(view===3 && (R.caseR||[]).some(v=>v!==null)){ const W=cv.clientWidth;   // 緑枠凡例は ③ のみ (④ は独自凡例と重なる)
    ctx.strokeStyle="#0a8f3c"; ctx.lineWidth=1.6; ctx.strokeRect(W-238,PAD_T+4,16,9);
    ctx.fillStyle="#333"; ctx.font="11px sans-serif"; ctx.fillText("緑枠 = ALT-rescue後の推定CN", W-216, PAD_T+12); }
  ctx.fillText(`${R.chrom}:${R.start.toLocaleString()}-${R.end.toLocaleString()}  ${R.type}  `+
    `(領域内ターゲット${R.inHi-R.inLo}個 / 表示${n}個)  callers: ${R.callers||"-"}`, PAD_L, 12); }

// ── ④ Read-depth ビュー (XHMM Fig.10型) ──────────────────────────────────
function drawDepth(){
  const W=setupCanvas(), plotW=W-PAD_L-PAD_R, plotH=H-PAD_T-PAD_B;
  const R0=REGIONS[regionIdx]; if(!R0){noData("④に必要なデータ(患者counts/PoN行列)がありません");return;}
  const R=sliceRegion(R0); zoomLabel34();
  const n=R.targets.length, zmode=document.getElementById("rdMode").value==="z";
  const x2px=i=>PAD_L+(i+.5)/n*plotW;
  let ymax, y2v;
  if(zmode){ ymax=8; y2v=z=>PAD_T+plotH/2-Math.max(-ymax,Math.min(z,ymax))/ymax*plotH/2;
    yAxis(W,1,"z-score",[]); ctx.font="11px sans-serif"; ctx.fillStyle="#555";
    for(const z of [-8,-4,-2,0,2,4,8]){ const y=y2v(z);
      ctx.strokeStyle=z===0?"#999":"#eceef2"; ctx.beginPath();ctx.moveTo(PAD_L,y);ctx.lineTo(W-PAD_R,y);ctx.stroke();
      ctx.fillText(z,PAD_L-24,y+4);} }
  else { ymax=2.2; y2v=v=>PAD_T+plotH-Math.min(v,ymax)/ymax*plotH;
    yAxis(W,ymax,"正規化深度 (1.0=平均的2コピー)",[0,0.5,1,1.5,2]); }
  ctx.fillStyle = R.type==="DEL"?"rgba(214,39,40,.14)":"rgba(31,119,180,.14)";
  ctx.fillRect(PAD_L+R.inLo/n*plotW, PAD_T, Math.max((R.inHi-R.inLo)/n*plotW,3), plotH);
  if(R.alt && R.alt.some(v=>v)){ ctx.fillStyle="rgba(150,0,150,.13)";
    for(let i=0;i<n;i++) if(R.alt[i]) ctx.fillRect(PAD_L+i/n*plotW, PAD_T, plotW/n+.6, plotH);
    ctx.font="11px sans-serif"; ctx.fillStyle="#960096";
    ctx.fillText(`紫 = hg38 ALT重複ターゲット ${R.alt.reduce((a,b)=>a+b,0)}/${n} (非alt-aware整列ではMAPQ0→深度0。alt-rescue後BAMか IGVキャプチャで確認)`, PAD_L+4, PAD_T+plotH-6); }
  if(!zmode){
    if(R.pon.length){ // PoN各検体 = 灰色の細線 (XHMM Fig.10)
      ctx.lineWidth=1; ctx.strokeStyle="rgba(120,125,138,.45)";
      const npon=R.pon[0].length;
      for(let s=0;s<npon;s++){ ctx.beginPath();
        for(let i=0;i<n;i++){ const y=y2v(R.pon[i][s]); i?ctx.lineTo(x2px(i),y):ctx.moveTo(x2px(i),y); }
        ctx.stroke(); }
    } else { // 領域が広い場合: PoNをmean±2SD帯で表示
      ctx.fillStyle="rgba(120,125,138,.22)"; ctx.beginPath();
      for(let i=0;i<n;i++){ const [mu,sd]=R.ponStats[i]; const y=y2v(mu+2*sd);
        i?ctx.lineTo(x2px(i),y):ctx.moveTo(x2px(i),y); }
      for(let i=n-1;i>=0;i--){ const [mu,sd]=R.ponStats[i]; ctx.lineTo(x2px(i),y2v(Math.max(mu-2*sd,0))); }
      ctx.closePath(); ctx.fill();
      ctx.strokeStyle="#888"; ctx.lineWidth=1.2; ctx.beginPath();
      for(let i=0;i<n;i++){ const y=y2v(R.ponStats[i][0]); i?ctx.lineTo(x2px(i),y):ctx.moveTo(x2px(i),y); }
      ctx.stroke();
    }
    // 患者 MAPQ≥0 (全リード) = 橙の破線。赤(MAPQ≥20)が0でも橙が0.5〜1へ回復するなら
    // ALT/multi-mapping アーティファクトを強く疑う。両方0なら真の欠失を支持。
    const hasQ0 = (R.case0||[]).some(v=>v!==null);
    if(hasQ0){ ctx.lineWidth=2; ctx.strokeStyle="#ff8f00"; ctx.setLineDash([6,4]);
      ctx.beginPath(); let st0=false;
      for(let i=0;i<n;i++){ if(R.case0[i]===null) continue; const y=y2v(R.case0[i]);
        st0?ctx.lineTo(x2px(i),y):ctx.moveTo(x2px(i),y); st0=true; }
      ctx.stroke(); ctx.setLineDash([]); }
    // ALT-rescue後 MAPQ≥20 = 緑の実線 (修復結果; rescue後も0なら真の欠失側)
    const hasR = (R.caseR||[]).some(v=>v!==null);
    if(hasR){ ctx.lineWidth=2; ctx.strokeStyle="#0a8f3c"; ctx.beginPath(); let stR=false;
      for(let i=0;i<n;i++){ if(R.caseR[i]===null) continue; const y=y2v(R.caseR[i]);
        stR?ctx.lineTo(x2px(i),y):ctx.moveTo(x2px(i),y); stR=true; }
      ctx.stroke(); }
    // 患者 = 赤の太線 + 点 (灰のPoN雲から視認しやすい色)
    ctx.lineWidth=2.6; ctx.strokeStyle="#e02020"; ctx.beginPath(); let started=false;
    for(let i=0;i<n;i++){ if(R.case[i]===null) continue; const y=y2v(R.case[i]);
      started?ctx.lineTo(x2px(i),y):ctx.moveTo(x2px(i),y); started=true; }
    ctx.stroke();
    ctx.fillStyle="#e02020";
    for(let i=0;i<n;i++){ if(R.case[i]===null) continue;
      ctx.beginPath(); ctx.arc(x2px(i),y2v(R.case[i]),2.6,0,6.284); ctx.fill(); }
  } else { // z-score棒
    for(let i=0;i<n;i++){ const [mu,sd]=R.ponStats[i];
      if(R.case[i]===null||sd<=0.001) continue;
      const z=(R.case[i]-mu)/sd, y0=y2v(0), y1=y2v(z);
      ctx.fillStyle = z<=-3?"#d62728":z>=3?"#1f77b4":"#aab0bd";
      ctx.fillRect(x2px(i)-Math.max(plotW/n*.34,1.4), Math.min(y0,y1),
        Math.max(plotW/n*.68,2.8), Math.abs(y1-y0)); }
    ctx.strokeStyle="#e39"; ctx.setLineDash([4,3]);
    for(const z of [-3,3]){ const y=y2v(z); ctx.beginPath();ctx.moveTo(PAD_L,y);ctx.lineTo(W-PAD_R,y);ctx.stroke(); }
    ctx.setLineDash([]);
  }
  axis34(R,n,x2px,plotW,"ターゲット等間隔表示 / 青字=遺伝子");
  if(BAF_H){ const pts=regionBafPts(R,n,plotW);
    bafStrip(W,pts,[[PAD_L+R.inLo/n*plotW, PAD_L+R.inHi/n*plotW, R.type==="DEL"?"rgba(214,39,40,.14)":"rgba(31,119,180,.14)"]], regionBafNote(R,n,pts)); }
  // 凡例
  ctx.font="12px sans-serif";
  if(!zmode){ const hasQ0L=(R.case0||[]).some(v=>v!==null);
    ctx.fillStyle="#e02020"; ctx.fillRect(W-250,PAD_T+6,22,3);
    ctx.fillStyle="#333"; ctx.fillText(hasQ0L?"患者 __SAMPLE__ (MAPQ≥20)":"患者 __SAMPLE__", W-222, PAD_T+11);
    if(hasQ0L){ ctx.strokeStyle="#ff8f00"; ctx.lineWidth=2; ctx.setLineDash([6,4]);
      ctx.beginPath(); ctx.moveTo(W-250,PAD_T+43); ctx.lineTo(W-228,PAD_T+43); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle="#333"; ctx.fillText("患者 MAPQ≥0 (QC: artifact確認用)", W-222, PAD_T+47); }
    if((R.caseR||[]).some(v=>v!==null)){ ctx.strokeStyle="#0a8f3c"; ctx.lineWidth=2;
      ctx.beginPath(); ctx.moveTo(W-250,PAD_T+61); ctx.lineTo(W-228,PAD_T+61); ctx.stroke();
      ctx.fillStyle="#333"; ctx.fillText("患者 ALT-rescue後 MAPQ≥20", W-222, PAD_T+65); }
    ctx.fillStyle="rgba(120,125,138,.8)"; ctx.fillRect(W-250,PAD_T+24,22,3);
    ctx.fillStyle="#333";
    ctx.fillText(!R.pon.length ? "PoN mean±2SD (fallback)"
      : (R.ponShown && R.ponShown<__NPON__ ? "PoN "+__NPON__+"検体中 "+R.ponShown+"本を表示"
                                           : "PoN "+__NPON__+"検体 (各1本)"), W-222, PAD_T+29); }
}
function noData(msg){ ctx.fillStyle="#888"; ctx.font="14px sans-serif";
  ctx.fillText(msg, PAD_L, H/2); }

// ── タブ/コントロール ─────────────────────────────────────────────────────
const HELP = {
 0:"<b>⓪ Summary — 疑わしい CNV の一覧。</b> standalone の DEL/DUP (High / ReviewRequired / LowConfidence) と注目遺伝子の単一エクソン点検候補を、領域・サイズ・CN・遺伝子 (dosage 感受性遺伝子を太字)・ACMG 分類/点数・BAF・有意性・根拠 (filter_reason / 領域フラグ / 直交確認) 付きで並べる。絞込ボタンと列見出しクリックで並べ替え。行末の ③ / ④ でその領域のエクソン表示・深度波形に飛ぶ。<b>read-depth の候補は独立確認 (MLPA/qPCR/array) を経て報告する</b>。",
 1:"<b>① Genome View — 大きなCNVを見る。</b> 点=1ビンのコピー数(CN)。CN=2線が正常、<span style=\"color:#d62728\">赤帯=DEL(欠失)候補</span>・<span style=\"color:#1f77b4\">青帯=DUP(重複)候補</span>、黒線=セグメント平均。<b>数Mb以上</b>の異常(トリソミー・腕欠失など)はここで一目でわかります。染色体クリックで②へ。配色を「Gain/Loss別」にすると異常だけが色づきます。",
 2:"<b>② Chromosome View — 染色体内の位置・周囲を見る。</b> Mb目盛付きで<b>おおよそ0.1〜0.5Mb以上</b>の変化を確認。CNV帯の位置関係(セントロメア近傍か、遺伝子密集帯か)を把握し、怪しい帯があれば③へ。ダブルクリックで①へ戻る。",
 3:"<b>③ Gene/Exon View — 1〜数exonの欠失/重複を見る。</b> CNVコールを選ぶと、その領域±25ターゲット(既定)を<b>エクソン等間隔</b>で表示。🔍ボタンかチャートのクリックで拡大、ダブルクリックで既定に戻る。棒1本=1ターゲット(≒1エクソン)の推定CN(=2×患者深度/PoN平均)。赤=CN≲1.4(欠失)、青=CN≳2.6(重複)。<b>連続する数本が揃って1や3に落ちる/上がる</b>のが本物のサインで、1本だけの外れはノイズが多い。<b>紫の帯</b>=ALT重複ターゲット(MAPQ盲点)。<b>緑の枠バー</b>=ALT-rescue後の推定CN: 紫帯で緑が2に戻れば整列起因の偽欠失、緑も低いままなら真の欠失候補。セレクタの『⚠ALT』は領域の30%以上がALT重複。横軸下段の<b>青字=遺伝子名</b>(その座標に位置するGENCODE遺伝子)。",
 4:"<b>④ Read-depth View (XHMM論文 Fig.10型) — single/partial exonの最終確認。</b> 灰色線=PoN各検体の正規化深度(=正常のばらつき)、<b>赤線=患者</b>。ヘテロ欠失なら患者線が灰色の雲から<b>連続して約半分(0.5)へ</b>離れ、ホモ欠失なら0へ落ちます。灰色の雲自体が上下に暴れる場所は「誰でも乱れる領域」=偽陽性を疑う。z-score表示に切替えると±3線(点線)を超えるかで統計的に判定できます。広い領域ではPoN検体を等間隔に間引いて表示します(凡例に本数を明示)。灰線(PoN)と赤線(患者)はどちらも<b>MAPQ≥20</b>で数えた深度＝同一条件の比較。<br>4本構成: <b>赤=患者MAPQ≥20 (CN判定の主トラック)</b> / <b>橙破線=患者MAPQ≥0 (QC専用・原因確認用)</b> / <b>緑=ALT-rescue後MAPQ≥20 (修復結果)</b> / 灰=同一条件PoN。赤0→橙回復は「readはあるがprimary/ALTを決められない」= mapping artifactのQC所見 (<b>橙が0.5だからヘテロ欠失、とは読まない</b> — ALT/primaryへのread分散で正常でも0.5前後になり得る)。CNの主判定は赤(と緑)のみで行い、緑まで0のままなら真の欠失を支持。<br><b>紫の帯</b>=hg38 ALTコンティグと重複するターゲット。非alt-aware整列(Parabricks)ではリードが MAPQ 0 になり患者もPoNも深度0に見えるため、ここでの『ホモ欠失』はまず整列アーティファクトを疑う(alt-rescue後BAM・IGVキャプチャで確認)。",
};
function updateHelp(){ document.getElementById("help").innerHTML = HELP[view]; }
function switchView(v){ view=v;
  for(let i=0;i<=4;i++){ const t=document.getElementById("tab"+i); if(t) t.classList.toggle("on",i===v); }
  const isSum = (v===0);
  document.getElementById("summaryPanel").style.display = isSum?"block":"none";
  document.getElementById("wrap").style.display = isSum?"none":"block";
  document.querySelector(".toolbar").style.display = isSum?"none":"flex";
  if(isSum){ renderSummary(); updateHelp(); return; }
  document.getElementById("ctl12s").style.display = v<=2?"contents":"none";
  document.getElementById("ctl34s").style.display = v>=3?"contents":"none";
  document.getElementById("chromSelWrap").style.display = v===2?"flex":"none";
  document.getElementById("rdModeWrap").style.display = v===4?"flex":"none";
  document.getElementById("zoomLabel").textContent = "";
  if(v===1) zoomChrom=null;
  if(v===2&&!zoomChrom){ zoomChrom=document.getElementById("chromSel").value||CHROMS[0]; }
  draw(); updateHelp(); }
function draw(){ PAD_B = view>=3 ? 84 : 50; if(view<=2) drawGenome(); else if(view===3) drawExon(); else drawDepth(); }
for(let i=0;i<=4;i++) document.getElementById("tab"+i).onclick=()=>switchView(i);

// ── ⓪ Summary (2026-09-05): 疑わしい CNV の一覧 + 絞込/並べ替え + ③④ へのジャンプ ──
function confOf(r){ const m=r.m||{}; if(m.conf) return m.conf;
  // 2026-09-06: ensemble 行でも区間の 50% 以上が低マッピング性ターゲット (standalone が除外) なら High にしない (IKBKG 型の偽 CN0)
  if((r.lowmapFrac||0)>=0.5 && r.prio==="P1") return "ReviewRequired";
  return (r.prio==="P1"?"High":r.prio==="P2"?"ReviewRequired":r.prio==="P3"?"LowConfidence":""); }
function callerCount(r){ // その候補を呼んだ caller の総数 (standalone + ensemble 側の他 caller + 実行した新規法)
  const m=r.m||{}; const hit=new Set(); if(m.conf) hit.add("standalone");
  for(const x of String(m.ens_callers||((!m.conf)?r.callers:"")||"").replace(/;/g,",").split(",")) if(x.trim()) hit.add(x.trim());
  for(const [k,v] of Object.entries(m.me||{})) if(v) hit.add(k);
  return hit.size; }
function callerCells(r){ // ⓪ の「一致 caller」列: 走った caller ごとに ✓ / ✗、新規法は status に応じて ✓ / ✗ / 未実行
  const S=DATA.summary||{}, m=r.m||{}, run=S.callers_run||[]; const hit=new Set();
  if(m.conf&&m.kind!=="single_exon") hit.add("standalone");
  if(m.kind==="single_exon") hit.add("standalone");
  for(const x of String(m.ens_callers||((!m.conf)?r.callers:"")||"").replace(/;/g,",").split(",")) if(x.trim()) hit.add(x.trim());
  const me=(m.me||{}); const ran=(S.method_eval||[]).filter(st=>st.status==="ran"), notRun=(S.method_eval||[]).filter(st=>st.status!=="ran");
  const meNames=new Set((S.method_eval||[]).map(st=>st.method));   // 2026-09-07: 新規法は ensemble の callers_run にも入るので二重表示しない (判定は calls.bed の重なり)
  const parts=run.filter(c=>!meNames.has(c)).map(c=>`<span class="${hit.has(c)?"ck":"cx"}">${esc(c)} ${hit.has(c)?"✓":"✗"}</span>`);
  for(const st of ran) parts.push(`<span class="${me[st.method]?"ck":"cx"}">${esc(st.method)} ${me[st.method]?"✓":"✗"}</span>`);
  if(notRun.length) parts.push(`<span class="cn muted" title="${esc(notRun.map(x=>x.method+": "+(x.reason||x.status)).join("\n"))}">(新規法 未実行 ${notRun.length}: 見出し参照)</span>`);
  // 2026-09-07: 「走った caller のうち何本が呼んだか」を先頭に出す (例: 7/12 一致)。標準 caller (callers_run) と実行した新規法を分けて数える
  const stdList=run.filter(c=>!meNames.has(c)), stdHit=stdList.filter(c=>hit.has(c)).length, meHitN=ran.filter(st=>me[st.method]).length;
  const tot=stdList.length+ran.length, hitN=stdHit+meHitN;
  const head=`<b class="${hitN>=2?"ck":hitN===1?"":"cx"}">${hitN}/${tot} 一致</b> <span class="muted">(標準 ${stdHit}/${stdList.length}${ran.length?`・新規法 ${meHitN}/${ran.length}`:""})</span><br>`;
  return head+parts.join(" "); }
// 2026-09-08: ensemble 側だけの単一 caller 行のうち「2 Mb 以上」または「性染色体」は既定の絞込から外す (★P/LP でも)。
//   BML v3 で CN-RNN の 10〜40 Mb DUP と、女性検体に男性中心の参照が付いた ExomeDepth の chrX 全体 DUP が ★P/LP として 4〜15 行/検体 出た。
//   本物の巨大 CNV は複数 caller が呼ぶ。「すべて」「臨床」の絞込では表示され、タグ ⚠単一caller で理由が分かる。
function weakEns(r){ const m=r.m||{}; if(m.conf) return false; const nc=(r.nc!==undefined&&r.nc!==null)?+r.nc:callerCount(r); if(nc>=2) return false;
  const size=(r.end||0)-(r.start||0); return size>=2000000 || r.chrom==="chrX" || r.chrom==="chrY"; }   // 2 Mb 以上: CN-RNN の 2〜5 Mb 単独 DUP も ★LP に出ていた
function weakEnsWhy(r){ const size=(r.end||0)-(r.start||0); return size>=2000000?`単一caller ${(size/1e6).toFixed(1)}Mb`:"単一caller 性染色体 (参照の性別不一致の疑い)"; }
function confScore(r){ const c=confOf(r); return c==="High"?300:c==="ReviewRequired"?200:c==="SingleExon"?150:c==="LowConfidence"?50:0; }
let sumFilter="hr", sumSort="attn", sumAsc=false;
// 2026-09-06: ①② の CNV 帯は既定で ⓪ Summary の絞込と同じ候補だけ描く (単一 caller の ensemble 帯 149 件・LowConfidence を全部描くと色だらけになる)
function visibleBandKeys(){
  const mode=(document.getElementById("bandMode")||{}).value||"sum";
  if(mode==="all") return null;
  let idx;
  if(mode==="sum") idx=sumRows();
  else idx=REGIONS.map((_,i)=>i).filter(i=>{ const c=confOf(REGIONS[i]); return mode==="high"?c==="High":(c==="High"||c==="ReviewRequired"||c==="SingleExon"); });
  return new Set(idx.map(i=>{ const r=REGIONS[i]; return `${r.chrom}:${r.start}-${r.end}:${r.type}`; }));
}
const CONF_LABEL={High:"High",ReviewRequired:"ReviewRequired",LowConfidence:"LowConfidence",SingleExon:"単一エクソン"};
function sumRows(){
  let idx=REGIONS.map((_,i)=>i);
  idx=idx.filter(i=>{ const r=REGIONS[i], c=confOf(r), m=r.m||{};
    if(sumFilter==="hr") return c==="High"||c==="ReviewRequired"||c==="SingleExon"||(!m.conf&&m.kind!=="single_exon"&&(r.acmg==="P"||r.acmg==="LP")&&!weakEns(r));
    if(sumFilter==="ens") return callerCount(r)>=2;
    if(sumFilter==="high") return c==="High";
    if(sumFilter==="rr") return c==="ReviewRequired";
    if(sumFilter==="lc") return c==="LowConfidence";
    if(sumFilter==="se") return c==="SingleExon";
    if(sumFilter==="clin") return r.acmg==="P"||r.acmg==="LP"||!!m.dosage||m.rescue==="True";
    return true; });
  const keys={attn:r=>attnScore(r)+confScore(r), pos:r=>CHROMS.indexOf(r.chrom)*1e10+r.start, size:r=>r.end-r.start,
    acmg:r=>+((r.m||{}).acmg_score||0), sig:r=>Math.abs(+((r.m||{}).sig||(r.m||{}).cohort_z||0)), genes:r=>((r.m||{}).dosage||(r.m||{}).genes_full||r.genes2||"")};
  const key=keys[sumSort]||(r=>0);
  idx.sort((a,b)=>{ const ka=key(REGIONS[a]), kb=key(REGIONS[b]); const c=(typeof ka==="string")?ka.localeCompare(kb):(ka-kb); return sumAsc?c:-c; });
  return idx; }
function esc(x){ return String(x==null?"":x).replace(/&/g,"&amp;").replace(/</g,"&lt;"); }
// ── 候補 1 件の「考え方」を規則ベースで文章化 (2026-09-05) ──
function explainRegion(r){
  const m=r.m||{}, S=DATA.summary||{}, qc=S.qc||{}, c=confOf(r), out=[]; let score=0;
  const l2=parseFloat(m.log2), n=parseInt(m.ntg||(r.inHi-r.inLo)), z=parseFloat(m.sig), kb=(r.end-r.start)/1000;
  const single=m.kind==="single_exon";
  // 1) 深度シグナル
  if(single){ out.push(`<b>深度</b>: 1 ターゲット (エクソン) の log2 ${esc(m.log2)}、検体ノイズ換算 ${esc(m.sig_sample)}σ、コホート内 z ${esc(m.cohort_z)}。単一エクソンは WES では 2〜3σ 級にしか出ないため、注目遺伝子だからこそ点検している候補。`); score+= (Math.abs(parseFloat(m.cohort_z)||0)>=3.5?1:0); }
  else if(!isNaN(l2)){
    if(r.type==="DEL"){ if(l2<=-0.8){ out.push(`<b>深度</b>: log2 ${l2.toFixed(2)} は理論値 −1 (CN1 ヘテロ欠失) に近く整合。`); score+=2; }
      else if(l2<=-0.6){ out.push(`<b>深度</b>: log2 ${l2.toFixed(2)}。CN1 の理論値 −1 よりやや浅いが、捕捉希釈を考えれば整合範囲。`); score+=1; }
      else { out.push(`<b>深度</b>: log2 ${l2.toFixed(2)} は <b>中間値</b> (CN≈${(2*Math.pow(2,l2)).toFixed(1)})。ヘテロ欠失なら −1 付近になるはずで、検体内の捕捉効率のうねり (正規化の波) かモザイクの可能性。BML コホートではこの帯の候補は他 caller・OFF-PEAK の支持が無かった。`); score-=1; } }
    else { if(l2>=0.5){ out.push(`<b>深度</b>: log2 ${l2.toFixed(2)} は理論値 +0.58 (CN3) に整合。`); score+=2; }
      else if(l2>=0.42){ out.push(`<b>深度</b>: log2 ${l2.toFixed(2)}。CN3 の理論値 +0.58 よりやや低いが整合範囲。`); score+=1; }
      else { out.push(`<b>深度</b>: log2 ${l2.toFixed(2)} は <b>中間値</b> (CN≈${(2*Math.pow(2,l2)).toFixed(1)})。CN3 なら +0.58 付近になるはずで、うねりかモザイクの可能性。`); score-=1; } }
  }
  // 2) 有意性・区間
  if(!single && !isNaN(z)){ out.push(`<b>有意性</b>: z ${z.toFixed(1)} (検体ノイズ σ で補正した区間平均のずれ)${z>=8?" — 統計的には非常に強い":z>=4?" — 採用基準 4 を満たす":" — 弱い"}${m.score?`、品質点 Q ${esc(m.score)}`:""}。ただしノイズが波状の検体では隣接ターゲットが独立でないため z は過大になる。`); score+=(z>=8?1:0); }
  if(!single){ out.push(`<b>区間</b>: ${n} ターゲット / ${kb.toFixed(1)} kb。${n>=5?"連続する多ターゲットで揃っており本物のサイン (③で棒が揃うか確認)。":n>=3?"数ターゲット。③で連続性を確認。":"1〜2 ターゲットの小区間はノイズが多い。"}`); score+=(n>=5?1:0); }
  // 3) BAF
  const het=parseInt(m.n_het||0), bs=m.baf||"";
  if(bs==="DUP_supported"||bs==="DEL_supported"){ out.push(`<b>BAF</b>: ${bs} — het SNP ${het} 個のアレル比が ${r.type==="DUP"?"1/3・2/3 に分裂":"消失/偏り"}しており、深度とは独立に支持。`); score+=2; }
  else if(bs==="DEL_contradicted"){ out.push(`<b>BAF</b>: DEL_contradicted — het SNP ${het} 個が 0.5 のまま残っており、ヘテロ欠失 (LOH になるはず) と矛盾。<b>反証</b>。`); score-=2; }
  else if(single||het===0){ out.push(`<b>BAF</b>: 区間内に het SNP が無く無情報 (反証でも支持でもない)。${r.type==="DEL"?"欠失なら het が消えるので矛盾はしない。":""}`); }
  else if(r.type==="DUP"&&het>=5){ out.push(`<b>BAF</b>: neutral — het SNP ${het} 個が 0.5 のまま (1/3・2/3 に分裂していない)。重複には不利な材料。`); score-=1; }
  else { out.push(`<b>BAF</b>: neutral (het ${het} 個) — SNP が少なく判定に足りない。`); }
  // 4) 領域・整列
  if((r.altFrac||0)>=0.3){ out.push(`<b>ALT 区間</b>: 区間の ${(r.altFrac*100).toFixed(0)}% が hg38 ALT 重複区間。非 alt-aware 整列では MAPQ0 で深度 0 に見える。④の緑線 (ALT-rescue 後) / 橙破線 (MAPQ≥0) で回復するなら整列アーティファクト。`); score-=2; }
  if(m.flags){ const f=String(m.flags); if(/segdup|polymorphic/.test(f)) { out.push(`<b>領域フラグ</b>: ${esc(f)} — 分節重複・多型 CNV 領域は read-depth が不安定で偽陽性が多い。`); score-=1; } else if(/low_map/.test(f)) { out.push(`<b>領域フラグ</b>: ${esc(f)} — 低マッピング性。`); score-=1; } else out.push(`<b>領域フラグ</b>: ${esc(f)}`); }
  // 5) 確認元・フィルタ理由
  if((r.lowmapFrac||0)>=0.5){ out.push(`<b>低マッピング性</b>: 区間のターゲットの ${Math.round(r.lowmapFrac*100)}% を standalone が低マッピング性 (mappability < 0.9) として除外している。分節重複・偽遺伝子 (例 IKBKG/IKBKGP1、CTAG1A/B) では MAPQ<20 のリードが捨てられ、患者も参照も深度 0 に見えるため、read-depth caller の「CN0」はまず整列アーティファクトを疑う。④ の橙破線 (MAPQ≥0) が回復するなら偽陽性。`); score-=3; }
  { const S0=DATA.summary||{}; const run=S0.callers_run||[]; const hit=new Set(); if(m.conf) hit.add("standalone"); for(const x of String(m.ens_callers||((!m.conf)?r.callers:"")||"").replace(/;/g,",").split(",")) if(x.trim()) hit.add(x.trim());
    const ran=(S0.method_eval||[]).filter(x=>x.status==="ran").map(x=>x.method); const meHit=ran.filter(x=>(m.me||{})[x]); const notRun=(S0.method_eval||[]).filter(x=>x.status!=="ran").map(x=>x.method);
    const runU=run.filter(c=>!ran.includes(c)&&!notRun.includes(c));   // 2026-09-07: 新規法は ensemble にも入るので callers_run と二重に出さない (判定は calls.bed 重なりの方を使う)
    const _all=[...runU,...ran], _hitN=_all.filter(c=>hit.has(c)||meHit.includes(c)).length;
    if(run.length||ran.length) out.push(`<b>caller 一致 ${_hitN}/${_all.length}</b> (走った ${_all.length} 本のうち ${_hitN} 本が呼んだ): ${_all.filter(c=>hit.has(c)||meHit.includes(c)).join(", ")||"なし"} が呼び、${[...runU,...ran].filter(c=>!(hit.has(c)||meHit.includes(c))).join(", ")||"なし"} は呼ばず${notRun.length?`。${notRun.join(", ")} は未実行 (理由は見出しの「新規法の評価」)`:""}。read-depth 同士の一致は誤りも相関するため独立確認の代わりにはならないが、アルゴリズム固有の偽陽性の可能性は下がる。`); }
  if(m.conf&&m.ens_callers){ out.push(`<b>他 caller</b>: ensemble の ${esc(m.ens_callers)} (${esc(m.ens_nc)} 本) が同じ領域を呼んでおり${m.ens_acmg?`、ensemble 側の ACMG は ${esc(m.ens_acmg)}`:""}。同じ深度データを別アルゴリズムで見た一致なので独立確認ではないが、アルゴリズム固有の偽陽性である可能性は下がる。`); score+=1; }
  else if(m.src){ const src=String(m.src); out.push(`<b>確認元</b>: ${esc(src)} — ${/insilico/.test(src)?"「insilico」はパイプライン内の in silico 確認モデル (深度パターンの学習判定) で、<b>実験的確認ではない</b>。":"他 caller の一致。read-depth caller 同士は誤りが相関するので独立確認の代わりにはならない。"}`); }
  if(m.reason&&m.reason!=="PASS"){ out.push(`<b>判定理由</b>: ${esc(m.reason)}${/sample_qc_fail/.test(m.reason)?" — 検体ノイズが QC 不適合のため High から降格。":/sex_reference/.test(m.reason)?" — 同性の参照検体が足りず chrX/Y の参照が成立しない。":/intermediate_cn/.test(m.reason)?" — 中間値 (理論値から遠い)。":/clinical_rescue/.test(m.reason)?" — 臨床レスキュー遺伝子 (SMN1/STRC 等の難領域) のため常に要レビュー。":/baf_contradicts/.test(m.reason)?" — BAF が欠失と矛盾。":""}`); }
  // 6) 臨床的意義
  if(m.acmg_class||r.acmg){ out.push(`<b>ACMG</b>: ${esc(m.acmg_class||r.acmg)}${m.acmg_score!==""&&m.acmg_score!==undefined?` (点数 ${esc(m.acmg_score)})`:""} — 簡易実装 (2A/3/一部 4)。${m.dosage?`dosage 感受性遺伝子 <b>${esc(m.dosage)}</b> を含む。`:"dosage 感受性遺伝子を含まないため点数 0 = 臨床的意義不明 (VUS)。"}遺伝子ごとの疾患関連 (OMIM/遺伝形式) は報告書の Genes_Disease シートで確認。`); }
  if(m.rescue==="True") out.push(`<b>レスキュー遺伝子</b>: 臨床的に重要だが read-depth で評価しにくい遺伝子。陰性も陽性も別法 (MLPA 等) で確認する前提。`);
  // 7) 検体 QC
  if(qc.qc_status==="FAIL"){ out.push(`<b>検体 QC</b>: FAIL (σ=${esc(qc.sample_noise)}) — この検体は候補全体が膨らんでおり、個々の候補の実在確度は一段低く見積もる。`); score-=1; }
  else if(qc.qc_status==="WARN"){ out.push(`<b>検体 QC</b>: WARN (σ=${esc(qc.sample_noise)}) — 候補が多めに出る検体。`); }
  if((r.chrom==="chrX"||r.chrom==="chrY") && qc.n_ref_same_sex!==undefined && qc.n_ref_same_sex!=="" && +qc.n_ref_same_sex<3){ out.push(`<b>性染色体</b>: 同性参照 ${esc(qc.n_ref_same_sex)} 検体しか無く、chrX/Y の深度比は参照が成立していない (女性検体では chrX 全域が浮く)。`); score-=2; }
  // 8) 総合
  const real = score>=4?"高":score>=2?"中":"低";
  const clin = (r.acmg==="P"||r.acmg==="LP")?"高 (ACMG P/LP)":(m.dosage||m.rescue==="True")?"要評価 (dosage / レスキュー遺伝子)":"不明 (VUS)";
  const next = single?"MLPA / qPCR / ddPCR で該当エクソンのコピー数を確認。劣性遺伝子なら同じ遺伝子の SNV との位相 (cis/trans) を確認":
    (r.type==="DEL"?"MLPA / qPCR で欠失を確認。劣性遺伝子を含むなら反対アレルの SNV を照合":"MLPA / qPCR / array で重複を確認。遺伝子内重複は向き・挿入先が不明なため機能喪失と断定しない");
  out.push(`<b>総合</b>: 実在の可能性 <b>${real}</b> (根拠点 ${score}) / 臨床的意義 <b>${clin}</b> / 次の一手: ${next}。`);
  return out;
}
// 2026-09-06: ⓪ の見出し下の説明ブロック (除外基準 / 新規法 / bait / 検体 QC / 評価可能範囲 / 性別 / 信頼度) は
//   普段は題名 1 行だけにし、クリックで全文 (FAIL / WARN のものは最初から開く)
function foldNotes(html){
  return html.replace(/<div class="note([^"]*)">((?:(?!<div class="note)[\s\S])*?<div class="stats"[\s\S]*?<\/div>|[\s\S]*?)<\/div>/g,(m0,cls,body)=>{
    let title="", rest=body;
    const b=body.match(/^\s*<b>([\s\S]*?)<\/b>\s*(?:—|-|:|：)?\s*([\s\S]*)$/);
    if(b){ title=b[1]; rest=b[2]; }
    else { const c=body.match(/^\s*([^:：<]{2,24})(?::|：)\s*([\s\S]*)$/); if(c){ title=c[1]; rest=c[2]; } else { title=body.replace(/<[^>]+>/g,"").slice(0,40)+"…"; } }
    const plain=rest.replace(/<[^>]+>/g,"").replace(/\s+/g," ").trim();
    const hint=plain?` <span class="muted fold-hint">${plain.slice(0,70)}${plain.length>70?"…":""}</span>`:"";   // plain はタグ除去済み (実体参照はそのまま)
    const open=/qc-(FAIL|WARN)/.test(cls)?" open":"";
    return `<details class="note fold${cls}"${open}><summary>${title}${hint}</summary><div class="fold-body">${rest}</div></details>`; });
}
function renderSummary(){
  const S=DATA.summary||{}, el=document.getElementById("summaryPanel"), idx=sumRows();
  const stat=(S.counts||[]).filter(([k,v])=>!/^ensemble /.test(k)).map(([k,v])=>`<span class="stat"><b>${v}</b> ${esc(k)}</span>`).join("");
  // (低マッピング性による ensemble 行の降格は confOf() と ⚠低マップ タグで表示)
  const EXC_LABEL={low_mappability:"低マッピング性 (mappability < 0.9; GATK AnnotateIntervals の 100-mer 値)",uninformative_depth:"深度不足 (参照群の平均カウント < 10)",segdup:"分節重複 (UCSC segdup と重なる)",polymorphic:"多型 CNV 領域 (DGV common)",baseline_excluded:"参照中央値が定義できない (参照群で 0 カウント)",low_mappability_uninformative_depth:"低マッピング性 + 深度不足"};
  const EX=S.exclusion; const exHtml=EX&&EX.reasons?`<div class="note"><b>解析から除外して記録したターゲット: ${(EX.bins_excluded||0).toLocaleString()} / ${(EX.bins_total||0).toLocaleString()} (${EX.bins_total?((EX.bins_excluded/EX.bins_total)*100).toFixed(1):"?"}%)</b> — 基準: ${Object.entries(EX.reasons).map(([k,v])=>`${esc(EXC_LABEL[k]||EXC_LABEL[k.replace(/\|/g,"_")]||k)} ${(+v).toLocaleString()}`).join(" / ")}。除外ターゲットは CNV の区間計算に使わず <code>excluded_targets.tsv</code> に理由付きで残す (無言で捨てない)。除外が多い遺伝子は評価可能範囲の NO_CALL / PARTIAL に数える。MAPQ は計数時に ≥ 20 (重複リード除外)、ALT 重複区間は紫帯 + ALT-rescue 深度 (④ 緑線) で別途確認。</div>`:"";
  const fb=[["hr","High + ReviewRequired (+単一エクソン, ensemble P/LP)"],["high","High"],["rr","ReviewRequired"],["lc","LowConfidence"],["se","単一エクソン点検"],["clin","ACMG P/LP・dosage・レスキュー遺伝子"],["ens","複数 caller 一致 (2 本以上)"],["all","すべて"]]
    .map(([v,l])=>`<button class="small ${sumFilter===v?"on":""}" data-f="${v}">${l}</button>`).join("");
  const cols=[["attn","#/注目"],["pos","領域 (hg38)"],["size","サイズ"],["","種類/CN"],["","信頼度"],["","ターゲット"],["genes","遺伝子 (太字=dosage 感受性)"],["acmg","ACMG"],["sig","有意性 / 品質 / log2"],["","BAF"],["","一致 caller (呼んだ数/走った数)"],["","根拠・フラグ"],["","表示"]];
  const th=cols.map(([k,l])=>`<th ${k?`data-s="${k}" class="sortable ${sumSort===k?"on":""}"`:""}>${l}${k&&sumSort===k?(sumAsc?" ▲":" ▼"):""}</th>`).join("");
  const tr=idx.map((i,rank)=>{ const r=REGIONS[i], m=r.m||{}, c=confOf(r), kb=((r.end-r.start)/1000).toFixed(1);
    const tags=[]; if(r.acmg==="P"||r.acmg==="LP") tags.push("★"+r.acmg); if(weakEns(r)) tags.push("⚠"+weakEnsWhy(r)); if((r.altFrac||0)>=0.3) tags.push("⚠ALT"); if((r.lowmapFrac||0)>=0.5) tags.push(`⚠低マップ${Math.round(r.lowmapFrac*100)}%`); if(r.excl) tags.push("除外"); if(m.rescue==="True") tags.push("レスキュー遺伝子");
    const genes = m.kind==="single_exon" ? `<b>${esc(m.gene)}</b> 単一エクソン (${esc(m.verdict)})`
      : (()=>{ const rest=(m.genes_full||r.genes2||""); let dos=m.dosage||"";
          // 2026-09-07: ensemble 行 (standalone の dosage 列が無い) でも ClinGen で判定: DEL は HI=3、DUP は TS=3 の遺伝子を太字
          if(!dos && rest){ const DM=(DATA.summary||{}).dosage_map||{}; const set=new Set(r.type==="DEL"?(DM.HI||[]):r.type==="DUP"?(DM.TS||[]):[]);
            const hit=[...new Set(rest.split(/[;,\/ ]+/).map(g=>g.replace(/\(partial\)$/,"").trim()).filter(g=>g&&set.has(g)))]; if(hit.length) dos=hit.join(";"); }
          const showRest=rest&&rest!==dos; return `${dos?`<b>${esc(dos)}</b>`:""}${dos&&showRest?" / ":""}${showRest?`<span class="gl">${esc(rest)}</span>`:""}${m.n_genes?` <span class="muted">(${m.n_genes}遺伝子)</span>`:""}`; })();
    const acmg = m.acmg_class ? `${esc(m.acmg_class)}${m.acmg_score!==""&&m.acmg_score!==undefined?` (${esc(m.acmg_score)})`:""}` : esc(r.acmg||"");
    const sig = m.kind==="single_exon" ? `log2 ${esc(m.log2)} / 検体σ換算 ${esc(m.sig_sample)} / cohort z ${esc(m.cohort_z)}`
      : (m.sa_stat&&(m.sig===""||m.sig===undefined)) ? `<span class="muted" title="standalone はこの区間を呼んでいない。値は standalone の per-target 統計 (区間内ターゲットの中央値 log2 / 平均 z)">未コール: log2 ${(+m.sa_stat.log2).toFixed(2)} / z ${(+m.sa_stat.z).toFixed(1)} (${m.sa_stat.n}t)</span>`
      : [m.sig!==""&&m.sig!==undefined?`z ${(+m.sig).toFixed(1)}`:"", m.score!==""&&m.score!==undefined?`Q ${(+m.score).toFixed(0)}`:"", m.log2!==""&&m.log2!==undefined?`log2 ${(+m.log2).toFixed(2)}`:""].filter(x=>x).join(" / ");
    const baf = m.baf ? `${esc(m.baf)}${m.baf_ok==="True"?" ✓":""}${m.n_het?` (het ${esc(m.n_het)})`:""}` : "";
    const ev = [m.reason&&m.reason!=="PASS"?m.reason:"", m.flags||"", (m.conf&&m.ens_callers)?`他 caller 一致: ${m.ens_callers}${m.ens_acmg?` (ensemble ${m.ens_acmg}${m.ens_prio?"/"+m.ens_prio:""})`:""}`:(m.src?`確認: ${m.src}`:""), (!m.conf&&m.kind!=="single_exon"&&r.callers)?`ensemble: ${r.callers} (${r.nc||0} caller)`:"", m.ortho==="True"?"直交確認推奨":""].filter(x=>x).map(esc).join(" | ");
    return `<tr class="c-${c}"><td>${rank+1}${tags.length?"<br>"+tags.join(","):""}</td><td class="mono">${r.chrom}:${r.start.toLocaleString()}-${r.end.toLocaleString()}</td><td>${kb} kb</td><td class="${r.type}">${r.type}${m.cn!==""&&m.cn!==undefined?` CN${esc(m.cn)}`:""}</td><td><span class="conf ${c}">${CONF_LABEL[c]||esc(c)||"ensemble"}</span></td><td>${esc(m.ntg||(r.inHi-r.inLo))}</td><td>${genes}</td><td>${acmg}</td><td>${sig}</td><td>${baf}</td><td class="ev">${callerCells(r)}</td><td class="ev">${ev}</td><td><button class="small" data-go="3" data-i="${i}">③</button> <button class="small" data-go="4" data-i="${i}">④</button> <button class="small" data-ex="${i}" title="この候補の考え方">解釈</button></td></tr><tr class="exrow" id="ex-${i}" style="display:none"><td colspan="13"><ul class="explain">${explainRegion(r).map(x=>`<li>${x}</li>`).join("")}</ul></td></tr>`; }).join("");
  const howto = `<details class="howto" ${REGIONS.length?"":"open"}><summary>📖 CNV View の使い方（読み方・手順・判断の目安）</summary>
<h4>目的</h4>
<p>read-depth (エクソン捕捉深度) から推定した CNV 候補を、<b>⓪ 一覧 → ③ エクソン単位 → ④ 深度波形 → ①② 全体像</b> の順に確認し、確認検査 (MLPA / qPCR / array) に回す候補を決めるための画面です。ここに出るのは「候補」であり、確定診断ではありません。</p>
<h4>推奨手順</h4>
<ol>
<li><b>⓪ Summary</b> で絞込「High + ReviewRequired (+単一エクソン)」のまま上から見る。<b>遺伝子列の太字 (dosage 感受性遺伝子)</b>、ACMG 列、レスキュー遺伝子タグ、患者の表現型に合う遺伝子を優先する。</li>
<li>気になる行の <b>③</b> を押す。棒 1 本が 1 ターゲット (≒エクソン)。<span class="kw-del">赤 (CN≦1.4)</span> / <span class="kw-dup">青 (CN≧2.6)</span> の棒が<b>連続して</b> 1 や 3 に揃えば本物らしい。1 本だけの外れはノイズが多い。</li>
<li>同じ行の <b>④</b> で深度波形を見る。<b>赤線=患者</b>、灰線=PoN 各検体 (正常のばらつき)。患者線が灰色の雲から<b>連続して</b>約 0.5 (ヘテロ欠失) / 約 1.5 (重複) へ離れていれば支持。雲自体が上下に暴れる場所は「誰でも乱れる領域」で信用しない。表示を z-score に切り替えると ±3 線で統計的に見られる。</li>
<li>画面下段の <b>BAF</b> (het と hom-alt の SNP) を見る。0.5 のまま=2 コピーの証拠、1/3・2/3 に分裂=重複 (CN3) の支持、0.5 の点が消えて 1.0 の点だけ残る=ヘテロ欠失・LOH の支持、点そのものが無い=SNP が無く無情報。WES は SNP 密度が低いので「証拠不足」も多い。DUP なのに het が多くて 0.5 のままなら実在を疑う。</li>
<li><b>②</b> で染色体全体、<b>①</b> でゲノム全体を見て、腕全体の偏り (性染色体の性別不整合、ノイズ検体の波打ち) や大きな CNV の位置関係を確認する。</li>
<li>報告前に必ず独立確認 (MLPA / qPCR / ddPCR / array)。劣性遺伝子では同じ遺伝子の SNV との位相 (cis/trans) を確認する。</li>
</ol>
<h4>各列・各表示の意味</h4>
<ul>
<li><b>信頼度</b>: High=自動判定で高信頼 (理論値に整合する多ターゲット区間、有意性 z≥4、検体 QC 良好、同性参照あり) / ReviewRequired=臨床レスキュー遺伝子・BAF 矛盾・検体 QC 不適合・同性参照不足・BAF が支持する中間値 (モザイク疑い) など要レビュー / LowConfidence=弱い候補 (2 ターゲット以下・ノイズ・中間値) / 単一エクソン=注目遺伝子の 1 ターゲット点検 (2〜3σ 級。log2・検体σ換算・cohort z を併記)。</li>
<li><b>中間値</b>: ヘテロ欠失は log2 ≈ −1、1 コピー重複は ≈ +0.58 が理論値。多ターゲット区間で DEL が −0.6 より浅い / DUP が +0.42 より低い場合は、検体内の捕捉効率のうねり (正規化の波) かモザイクであり自動採用しない。BML コホートではこの帯が候補の 7 割を占め、他 caller・OFF-PEAK の支持は無かった。</li>
<li><b>解釈ボタン</b>: 各行の「解釈」で、深度・有意性・区間・BAF・領域/整列・確認元・ACMG・検体 QC を 1 つずつ評価し、実在の可能性 (高/中/低) と臨床的意義、次の一手を示す。規則ベースの補助であり最終判断は専門家が行う。</li>
<li><b>ターゲット</b>=区間内の捕捉ターゲット数。<b>CN</b>=推定コピー数。<b>有意性 z</b>=検体ノイズで補正した z (4 以上で自動採用)。<b>log2</b>=深度比。</li>
<li><b>Q (品質点, 0〜100)</b>: 候補の「見た目の良さ」を 1 つの数にした並べ替え用の点数で、統計的な確からしさ (z) とは別物。加点 = 深度のずれの大きさ (1.5×|log2|) と区間のターゲット数 (0.3×log(1+n))。減点 = 区間内の log2 のばらつき (2×MAD)、低マッピング性ターゲットの割合 (1.5×)、低深度ターゲットの割合 (1.5×)、分節重複との重なり (1.5×)、多型 CNV との重なり (1×)、コホート内の再発率 (2×)。これをシグモイド関数で 0〜100 に写す。目安: 80 以上=はっきりしたずれで難領域を含まない、50 前後=ずれが小さいか領域に難がある、20 以下=難領域・ばらつき大。Q が高くても z が低い (ノイズ検体)、あるいは中間値 (log2 が理論値から遠い) なら採用しない。</li>
<li><b>ACMG</b>=簡易 ACMG/ClinGen CNV 点数 (2A/3/一部 4 のみ)。最終分類は専門家が行う。<b>BAF</b>=上記の状態と区間内 het SNP 数。</li>
<li><b>根拠・フラグ</b>: filter_reason (PASS 以外の理由)、領域フラグ (segdup / polymorphic_CNV / low_mappability / single_exon)、確認元 (他 caller・in silico)、直交確認推奨。</li>
<li><span class="kw-alt">紫帯 (hg38 ALT コンティグ重複区間)</span>: 参照ゲノム hg38 には、主要な染色体配列 (primary) の他に、集団で配列が大きく異なる領域の「別バージョン」が ALT コンティグとして 261 本入っている (HLA、KIR、SMN、CYP21A2、SYNGAP1、SMARCB1 周辺など)。整列ソフトが ALT を知らずに動く (非 alt-aware) と、そこ由来のリードは primary と ALT の 2 か所に同じ精度で置けてしまい「どちらか決められない」= MAPQ 0 になる。CNV 解析は MAPQ ≥ 20 のリードだけ数えるので、この区間の深度が 0 に見え、患者にも参照群にも「ホモ欠失」があるように写る。つまり生物学ではなく整列設定の産物。
  <br>見分け方: ④ で<b>赤線 (MAPQ≥20)</b> が 0 でも、<b>橙破線 (MAPQ≥0 = 全リード)</b> が 0.5〜1 に戻るなら「リードはあるが行き先が決められなかった」= 整列アーティファクト。<b>緑線 (ALT-rescue 後)</b> は ALT 該当リードだけを alt-aware の bwa-mem2 で当て直した結果で、緑が 2 コピー相当に戻れば偽欠失、緑も 0 のままなら真の欠失を支持する。参照群も同じ方式で揃えていないと (患者だけ rescue すると) 今度は偽の重複に見えるので、PoN v2/v3 は全検体 rescue 済み。ALT 区間に真の候補が残った場合も read-depth では確定せず、primary 特異的なプライマーで MLPA/qPCR を行う。</li>
<li>①② の点=1 ビンの CN、黒線=セグメント、<span class="kw-del">赤帯</span>/<span class="kw-dup">青帯</span>=候補区間。既定では <b>⓪ の絞込と同じ候補だけ</b> を帯にする (「帯の範囲」で High のみ / すべて に切替)。「すべて」は単一 caller の ensemble 帯と LowConfidence を含むので色だらけになる。</li>
</ul>
<h4>操作</h4>
<ul>
<li>⓪ の絞込ボタンと列見出しクリック (注目度 / 位置 / サイズ / 遺伝子 / ACMG / 有意性) で並べ替え。③④ の「絞込」「並替」でも信頼度・ALT・低マップで絞れる。</li>
<li>③④ は「◀ 前 / 次 ▶」で候補を順送り、🔍 で拡大 (チャートのクリックでも可、ダブルクリックで既定)、「全幅」で領域全体。「PNG保存」で現在の図を保存。「模式図」で陽性/陰性の典型パターンを表示。</li>
</ul>
<h4>限界 (必ず読む)</h4>
<ul>
<li>ヘッダの評価可能範囲 (callability) の外や NO_CALL/PARTIAL 遺伝子は「陰性」ではない。単一エクソン・偽遺伝子領域 (SMN1/STRC/PMS2 等)・均衡転座・モザイクは WES read-depth では原理的に弱い。</li>
<li>感度・PPV の院内値は確定 CNV セットで未検証。複数 caller の一致は独立確認の代わりにならない。</li>
</ul></details>`;
  const gloss = `<details class="howto"><summary>📚 用語・判定理由の意味（信頼度 / レスキュー遺伝子 / 根拠・フラグ / ACMG / BAF / 確認元）</summary>
<h4>信頼度 (confidence) — 自動判定の段階</h4>
<ul>
<li><b>High</b>: 自動判定で高信頼。理論値に整合する多ターゲット区間 (DEL ≤ −0.6 / DUP ≥ +0.42)、有意性 z ≥ 4、分節重複・多型・低マッピング性に支配されず、検体 QC 良好、性染色体なら同性参照 ≥ 3。それでも報告前に独立確認は必要。</li>
<li><b>ReviewRequired</b>: 「自動では信用しないが、人が必ず見る箱」。理由は根拠列に書かれる: レスキュー遺伝子 (forced_review / clinical_rescue_gene)、検体 QC 不適合 (sample_qc_fail)、同性参照不足 (sex_reference&lt;3)、BAF が欠失と矛盾 (baf_contradicts_DEL)、BAF が支持する中間値 (モザイク疑い)。</li>
<li><b>LowConfidence</b>: 弱い候補。2 ターゲット以下 (n_targets&lt;3)、区間内のばらつき大 (mad&gt;0.25)、低深度・高変動ターゲットが多い、コホートで再発 (batch_recurrence)、中間値 (intermediate_cn)。臨床的に重要な遺伝子なら③④で目視する価値はある。</li>
<li><b>HardFail</b> (Summary には出さない; 報告書 raw に残る): 分節重複/多型領域が半分以上、コホートの 20% 超で再発、低マッピング性が半分超、有意性 z &lt; 4、弱い単一エクソン。</li>
<li><b>単一エクソン (SingleExon)</b>: 注目遺伝子 (パネル/疑い遺伝子) に限った 1 ターゲット点検。candidate = |log2| ≥ 0.4 かつ検体σ換算 ≥ 2 かつ両隣が静かでコホートに同方向の再現なし / weak = それより弱い / recurrent_in_cohort = 他検体にも同じ外れがあり領域固有のアーティファクト疑い。</li>
</ul>
<h4>レスキュー遺伝子 (clinical rescue gene)</h4>
<p>臨床的に重要なのに、偽遺伝子・相同配列・多型 CNV のせいで read-depth では評価しにくい遺伝子の固定リスト: SMN1 / SMN2 / HBA1 / HBA2 / HBB / HBD / STRC / PMS2 / CYP21A2 / NEB / GBA / GBAP1 / NCF1 / CYP2D6 / OPN1LW / OPN1MW / SBDS / IKBKG / CFC1 / PKD1 / TTN / F8 / NPHP1 / CES1 / CEL。これらのエクソンは一次解析から除外 (excluded-but-recorded) したうえで別枠で評価し、<b>結果の良し悪しに関わらず常に ReviewRequired として表示</b>する (見落としを防ぐため)。ここに出る候補の多くは領域の性質によるアーティファクトで、SMN1/SMN2・HBA・CYP2D6 のコピー数は MLPA や専用検査で決める。陰性も陽性も read-depth だけでは決めない。</p>
<h4>根拠・フラグ列に出る語</h4>
<ul>
<li><b>forced_review</b>: レスキュー遺伝子の別枠評価で作られた行 (一次解析から除外されたエクソンの集計)。<b>clinical_rescue_gene</b>: 区間にレスキュー遺伝子を含む。</li>
<li><b>orthogonal_confirmation_advised / 直交確認推奨</b>: 報告前に MLPA・qPCR・ddPCR・array など read-depth と独立な方法での確認を推奨。</li>
<li><b>segdup</b>: 区間の半分以上が分節重複 (segmental duplication) と重なる。リードの由来が決まらず深度が不安定。<b>polymorphic_CNV</b>: 半分以上が DGV の一般集団 CNV と重なる (健常人でもコピー数が変わる領域)。<b>low_mappability</b>: 低マッピング性ターゲットが 30% 超。</li>
<li><b>⚠ALT</b>: 区間の 30% 以上が hg38 ALT コンティグ重複区間。非 alt-aware 整列では MAPQ0 で深度 0 に見える (偽ホモ欠失)。④の緑線 (ALT-rescue 後) で確認。</li>
<li><b>single_exon</b>: 1 ターゲットのみ。<b>weak_single_exon</b>: 単一エクソンで |log2| &lt; 0.5。<b>n_targets&lt;3</b>: 2 ターゲット以下。<b>mad&gt;0.25</b>: 区間内の log2 のばらつきが大きい。<b>low_depth / high_cv</b>: 深度不足・高変動ターゲットの割合が大きい。</li>
<li><b>intermediate_cn(log2=…)</b>: 多ターゲット区間なのに log2 が理論値 (CN1 −1 / CN3 +0.58) から遠い中間値。検体内の捕捉効率のうねり (正規化の波) かモザイク。<b>baf_supported(mosaic?)</b> が付けば BAF が支持しており、モザイクとして要レビュー。</li>
<li><b>sample_qc_fail(noise=…)</b>: 検体ノイズ σ ≥ 0.25 の QC 不適合検体の High を降格したもの。<b>sex_reference&lt;3(n=…)</b>: 同性参照が 3 検体未満で chrX/chrY の参照が成立しない。<b>baf_contradicts_DEL</b>: het SNP が 10 個以上 0.5 のまま残り、ヘテロ欠失と矛盾。<b>low_significance</b>: z &lt; 4。<b>batch_recurrence</b>: コホート内で同じ区間が繰り返し出る (系統的アーティファクト)。</li>
</ul>
<h4>確認元 (確認: …)</h4>
<ul>
<li><b>insilico</b>: パイプライン内の in silico 確認モデル (深度パターンを学習した確認確率 confirm_prob)。<b>実験的な確認ではない</b>。<b>XHMM / ExomeDepth / CNVkit / gCNV / ClinCNV</b>: 他の read-depth caller も同じ場所を呼んだ。誤りは相関するので独立確認の代わりにならない。</li>
</ul>
<h4>ACMG 列 (簡易 ACMG/ClinGen CNV 点数; Riggs 2020 の一部のみ)</h4>
<ul>
<li>+1.0 = 確立した dosage 感受性遺伝子 (HI: 欠失 / TS: 重複) を<b>遺伝子全体</b>含む (2A)、+0.45 = 部分的に含む、+0.45 / +0.30 = 遺伝子数が 35 / 25 以上、+0.15 = レスキュー遺伝子を含む、+0.30 = StrVCTVRE ≥ 0.5、−0.90 = 分節重複・多型領域が半分以上。</li>
<li>≥ 0.99 Pathogenic / ≥ 0.90 Likely pathogenic / それ未満は VUS、負の値は良性寄り。例: <b>VUS (−0.75)</b> = レスキュー遺伝子 +0.15 と分節重複/多型 −0.90 の合計で「領域の性質から偽陽性が疑われる」。最終分類は ClassifyCNV / AnnotSV と専門家レビューで行う。</li>
</ul>
<h4>BAF 列 — 深度と独立な「アレル比」の証拠</h4>
<p><b>BAF (B allele frequency)</b> = その SNP の位置で、変異アレルを持つリードの割合。SNV 解析の VCF から、両アレルを持つ SNP (het) と変異アレルだけの SNP (hom-alt) を取り (biallelic SNP、深度 ≥ 15、GQ ≥ 20)、各区間について次を数える: <b>n_all</b>=区間内の SNP 総数、<b>n_het</b>=そのうち BAF が 0.15〜0.85 のもの (= ヘテロ)、<b>偏り (baf_dev)</b>=het SNP の |BAF − 0.5| の中央値、<b>het 率</b>=n_het / n_all。</p>
<p>理屈: 2 コピーならヘテロ SNP は 1:1 で 0.5 に並ぶ。3 コピー (1 コピー増) なら 1:2 か 2:1 になり 0.33 と 0.67 に分裂する (偏り ≈ 0.17)。1 コピー (ヘテロ欠失) なら片方のアレルしか無いので「ヘテロ SNP そのものが消え」、残る SNP は 0 か 1.0 (hom) だけになる。深度とは独立の情報なので、深度が本物か偽物かの判定に効く。</p>
<ul>
<li><b>neutral (het n)</b>: どの条件にも当てはまらない状態。het SNP n 個が 0.5 付近のまま、または SNP が少なくて判定できない。<b>n = 0 なら「無情報」</b> (反証でも支持でもない)。WES はエクソンしか読まないので SNP が疎で、小さな CNV では neutral がふつう。DUP なのに het が 5 個以上あって分裂していない (neutral のまま) なら重複に不利。</li>
<li><b>DUP_supported</b>: het ≥ 5 個で偏りが 0.10〜0.25 = 1/3・2/3 に分裂している。3 コピーを独立に支持する。例: het SNP が 1/3・2/3 に分裂する遺伝子 — ただしこれは座位の重複ではなく retrocopy 挿入で、余分なコピーがあること自体は本物だった。</li>
<li><b>DEL_supported</b>: 区間内に SNP が 5 個以上あり、(a) het 率が 15% 未満 (ヘテロがほぼ消え hom だけ残る) か、(b) 残った het の偏りが 0.25 超 (アレル比が大きく崩れている) のどちらか。ヘテロ欠失 (LOH) を支持する。hom-alt を含めて数えるようにしたので、「SNP が無い」と「SNP はあるが全部 hom」を区別できる。</li>
<li><b>DEL_contradicted</b>: het が 10 個以上あって偏りが 0.15 以下 (0.5 のまま) = 両アレルが確かに存在する → CN1 のヘテロ欠失と矛盾する<b>反証</b>。この状態の High DEL は自動で ReviewRequired に降格される (ノイズ検体の数百 kb 偽 DEL に het が 100 個以上残っていた経験から)。</li>
<li><b>CNN-LOH</b> (copy-neutral LOH): 深度は正常 (|log2| < 0.2、DEL/DUP ではない区間) なのに、SNP が 10 個以上あって het 率が 10% 未満 = 広い範囲でヘテロが消えている。片親性ダイソミー (UPD) や血縁婚による長いホモ接合 (ROH) の可能性。CNV ではないが劣性疾患やインプリンティングの手掛かりになるので別枠で確認する (ROH 解析・両親検体)。</li>
<li><b>NA</b>: BAF 入力 (VCF) が無く判定していない。</li>
</ul>
<h4>BAF を例で理解する</h4>
<p><b>例 1: 正常 (2 コピー)</b>。ある SNP を 40 本のリードが覆い、参照アレル 21 本・変異アレル 19 本 → BAF = 19/40 = 0.48。母由来と父由来の 1 本ずつを同じ割合で読んでいるので 0.5 前後。区間に het SNP が 8 個あればどれも 0.4〜0.6 に並び、偏りの中央値は 0.05 程度 → neutral (het 8)。</p>
<p><b>例 2: 1 コピー増 (重複、3 コピー)</b>。重複したのが父由来のコピーだと、父アレル 2 本 : 母アレル 1 本。父が参照アレルなら BAF = 1/3 ≈ 0.33、父が変異アレルなら 2/3 ≈ 0.67。区間内の het SNP は SNP ごとにどちらかになるので、点が 0.33 と 0.67 の 2 本の帯に分かれ、0.5 には残らない。偏りの中央値 ≈ 0.17 → het ≥ 5 で偏り 0.10〜0.25 なら DUP_supported。</p>
<p><b>例 3: ヘテロ欠失 (1 コピー)</b>。母由来のコピーが無いので、どの SNP も父アレルだけ。もともと父母で違っていた SNP (本来 het) は BAF 0 か 1.0 に見える = <b>ヘテロ SNP が消える</b>。区間に SNP が 6 個あって全部 1.0 なら het 率 0% → DEL_supported。逆に、深度が半分に落ちているのに het が 12 個 0.5 のまま並んでいたら、両アレルが両方読めている = 2 コピーある証拠なので DEL_contradicted (反証)。</p>
<p><b>例 4: copy-neutral LOH</b>。深度は 2 コピー相当のまま (log2 ≈ 0) なのに、広い区間の SNP が全部 0 か 1.0 で het が無い。両方のコピーが同じ親由来 (片親性ダイソミー) か、両親が近縁で同じハプロタイプを受け継いだ (ROH) 状態。CNV ではないが、その区間の劣性変異はホモ接合になり得るので見逃さない。</p>
<p><b>なぜ閾値がこうなっているか</b>: 深度 20〜40 の 1 点の BAF は二項分布で ±0.1〜0.15 揺れるので、「0.5 のまま」の判定は偏り ≤ 0.15、「分裂」は 0.10〜0.25 に置いている (理論値 0.17 の周り)。SNP 数の下限 (5 個・10 個) は、少数の点では揺れと本物の分裂を区別できないため。DEL_contradicted を 10 個以上にしているのは、反証は強い結論なので慎重にするため。</p>
<p><b>画面での見方</b>: ④ の下段に区間内 SNP を点で描く。0.5 の線に沿って点が並べば neutral、上下 2 本の帯 (1/3・2/3 の破線) に割れれば重複、0.5 付近の点が無く 1.0 の点だけなら欠失。「点がそもそも無い」は無情報なので、その候補は深度だけで判断せざるを得ない (→ MLPA/qPCR)。</p>
<p>注意: (1) 各 SNP の BAF は深度 15〜50 ではかなり揺れる (深度 20 で 0.5 が 0.3〜0.7 に見える) ので、点 1 個ではなく分布で読む。(2) モザイク (細胞の一部だけの CNV) では分裂や消失が中途半端になり、BAF だけでは判定できない。(3) 男性の chrX にヘテロ SNP は無いはず。女性検体の chrX に het が多いのに「chrX 重複」が並ぶなら、参照の性別不整合を疑う。(4) 分節重複・偽遺伝子領域では別の場所由来のリードが混ざり、見かけの het が現れる (BAF も信用できない)。</p></details>`;
  const algo = `<details class="howto"><summary>🧮 使っているアルゴリズムと根拠論文（工程ごと）</summary>
<div class="tblwrap" style="max-height:none"><table class="sum"><thead><tr><th>工程</th><th>アルゴリズム / 実装</th><th>根拠</th></tr></thead><tbody><tr><td><b>整列 / ALT 処理</b></td><td>Parabricks fq2bam (bwa-mem 互換) で hg38 + ALT-aware。既存 BAM は ALT 領域のみ bwa-mem2 で部分再整列 (ALT-rescue)。ALT 重複区間は紫帯で明示</td><td>R2, R23</td></tr><tr><td><b>リード計数</b></td><td>bedtools multicov、MAPQ ≥ 20、重複リード除外、ターゲット BED (Nanbyome)。低マッピング性 (< 0.9) は除外して記録</td><td>R1, R22, R13</td></tr><tr><td><b>参照群 (PoN)</b></td><td>同キット・同レシピ (alt-rescue 済) の BML PoN v2 10 検体、leave-one-out。常染色体は全参照の中央値、性染色体は同性参照の中央値 (同性 < 3 なら自動採用しない)</td><td>R13, R6, R28 §5</td></tr><tr><td><b>正規化</b></td><td>ライブラリサイズ正規化 → log2(患者 / 参照中央値) → 検体ごとに LOWESS で GC 補正 → SVD デノイズ (CoNIFER/XHMM 型。参加率で「多検体に広がる密な系統成分」だけ除去。10 検体では条件を満たさず無効)</td><td>R3, R4, R5, R6</td></tr><tr><td><b>ターゲット z</b></td><td>各ターゲットの log2 を参照群の中央値と MAD (×1.4826) で標準化</td><td>R8</td></tr><tr><td><b>分割 (セグメンテーション)</b></td><td>CBS 型の再帰二分 (最小 3 ターゲット)、平均差 0.15 未満の隣接区間は併合。レスキュー遺伝子は別枠で遺伝子単位に集計</td><td>R7, R13</td></tr><tr><td><b>コール</b></td><td>median log2 ≤ −0.35 → DEL / ≥ +0.25 → DUP。中間値ゲート: 3 ターゲット以上で DEL > −0.6 / DUP < +0.42 は理論値 (−1 / +0.58) から遠いため自動採用しない</td><td>R28 §7</td></tr><tr><td><b>有意性 z</b></td><td>|median log2| × √(ターゲット数) ÷ 検体ノイズ σ (σ = 1.4826·MAD of 全ターゲット log2)。4 以上で採用。隣接ターゲットの相関 (波状ノイズ) では過大になる</td><td>R6, R8</td></tr><tr><td><b>品質点 Q</b></td><td>sigmoid(1.5·|log2| + ターゲット数・重み・ばらつきの項) × 100 (院内定義、並べ替え用)</td><td>院内</td></tr><tr><td><b>検体 QC</b></td><td>σ ≥ 0.25 → FAIL (High → ReviewRequired)、0.20〜0.25 → WARN。同性参照 < 3 → chrX/Y は ReviewRequired</td><td>R28 §5</td></tr><tr><td><b>BAF</b></td><td>bcftools で SNP (biallelic, DP ≥ 15, GQ ≥ 20, het + hom-alt) のアレル比。区間内 het の |BAF−0.5| の中央値で DUP_supported (0.10〜0.25, het ≥ 5) / DEL_contradicted (het ≥ 10 が 0.5 のまま) / CNN-LOH を判定</td><td>R20</td></tr><tr><td><b>領域注釈</b></td><td>分節重複 (UCSC segdup)、DGV common CNV、gnomAD SV v4.1、ToMMo jMorp JCNV、コホート再発率 (同一バッチで 50% 重複)</td><td>R16, R17</td></tr><tr><td><b>ACMG 点数</b></td><td>ClinGen dosage map (HI/TS) を用いた簡易 Riggs 2020 点数 (2A 全体含有 +1.0 / 部分 +0.45 / 遺伝子数 / レスキュー +0.15 / StrVCTVRE +0.30 / segdup・多型 −0.90)。最終分類は ClassifyCNV・AnnotSV・専門家</td><td>R14, R15, R18, R19</td></tr><tr><td><b>in silico 確認</b></td><td>深度分離と BAF 整合から透明な確率 confirm_prob を計算 (confirm_source=insilico)。外部モデル (DECoNT / CNV-espresso / ECOLE) があれば置換。実験的確認ではない</td><td>R28 §8</td></tr><tr><td><b>単一エクソン点検</b></td><td>注目遺伝子限定。|log2| ≥ 0.4、検体σ換算 ≥ 2、両隣が |log2| < 0.25、コホートに同方向の再現なし → candidate。全ゲノムでは 1 検体 5,000〜33,000 個の外れ値が出るため限定する</td><td>R28 §12/§16, R13</td></tr><tr><td><b>他 caller (報告書に併載)</b></td><td>ExomeDepth (β 二項分布、相関参照選択)、XHMM (PCA + HMM)、CNVkit (haar 分割、PoN 参照)、gCNV (Twist/V6 は固定モデル)、ClinCNV</td><td>R9, R6, R10, R11, R12</td></tr><tr><td><b>新規法の評価枠</b></td><td>OFF-PEAK (on+off-target, LOO-PCA) を同コホートで実行し standalone とイベント単位で突合。感度/PPV は truth set + Wilson 95% CI (未整備)</td><td>R21, R26, R28 §13/§14-E</td></tr><tr><td><b>参照の同族性</b></td><td>正規化深度の残差相関 (ターゲット効果除去後) で参照群の適合を判定 (BML 検体同士 0.84、外部 S001-100 とは −0.10)</td><td>R13 の原則</td></tr><tr><td><b>retrocopy の見分け</b></td><td>エクソン限定のコピー数増 + BAF 1/3・2/3 + エクソン境界の split read (SA が隣エクソンへ) + 挿入部位への discordant mate。タンデム重複なら everted pair</td><td>R24, R25</td></tr><tr><td><b>ビューア</b></td><td>Control-FREEC viewer 型の①②、エクソン等間隔の③、XHMM Fig.10 型の④ (患者線 vs 参照各検体の波形)、下段 BAF</td><td>R27, R6, R20</td></tr></tbody></table></div>
<h4>参考文献</h4><ol style="padding-left:22px;font-size:11.5px;line-height:1.55"><li><b>R1</b> Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics 2010;26:841–842.</li><li><b>R2</b> Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997 (2013). bwa-mem2: Vasimuddin M et al. IEEE IPDPS 2019.</li><li><b>R3</b> Benjamini Y, Speed TP. Summarizing and correcting the GC content bias in high-throughput sequencing. Nucleic Acids Res 2012;40:e72.</li><li><b>R4</b> Cleveland WS. Robust locally weighted regression and smoothing scatterplots (LOWESS). J Am Stat Assoc 1979;74:829–836.</li><li><b>R5</b> Krumm N et al. Copy number variation detection and genotyping from exome sequence data (CoNIFER). Genome Res 2012;22:1525–1532.</li><li><b>R6</b> Fromer M et al. Discovery and statistical genotyping of copy-number variation from whole-exome sequencing depth (XHMM). Am J Hum Genet 2012;91:597–607.</li><li><b>R7</b> Olshen AB et al. Circular binary segmentation for the analysis of array-based DNA copy number data. Biostatistics 2004;5:557–572.</li><li><b>R8</b> Rousseeuw PJ, Croux C. Alternatives to the median absolute deviation. J Am Stat Assoc 1993;88:1273–1283 (MAD×1.4826 の頑健 σ).</li><li><b>R9</b> Plagnol V et al. A robust model for read count data in exome sequencing experiments and implications for copy number variant calling (ExomeDepth). Bioinformatics 2012;28:2747–2754.</li><li><b>R10</b> Talevich E et al. CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. PLoS Comput Biol 2016;12:e1004873.</li><li><b>R11</b> Babadi M et al. GATK-gCNV enables the discovery of rare copy number variants from exome sequencing data. Nat Genet 2023;55:1589–1597.</li><li><b>R12</b> Demidov G, Ossowski S. ClinCNV: multi-sample germline CNV detection in NGS data. bioRxiv 2019.</li><li><b>R13</b> Rajagopalan R et al. A highly sensitive and specific workflow for detecting rare copy-number variants from exome sequencing data. Genome Med 2020;12:14 (低マッピング性エクソンの exclude-but-record、臨床的盲点遺伝子).</li><li><b>R14</b> Riggs ER et al. Technical standards for the interpretation and reporting of constitutional copy-number variants (ACMG/ClinGen). Genet Med 2020;22:245–257.</li><li><b>R15</b> Raca G et al. Points to consider in the detection of germline structural variants using NGS (ACMG). Genet Med 2023;25:100316.</li><li><b>R16</b> MacDonald JR et al. The Database of Genomic Variants (DGV). Nucleic Acids Res 2014;42:D986–D992.</li><li><b>R17</b> Collins RL et al. A structural variation reference for medical and population genetics (gnomAD-SV). Nature 2020;581:444–451 (本パイプラインは v4.1 を使用).</li><li><b>R18</b> Sharo AG et al. StrVCTVRE: a supervised learning method to predict the pathogenicity of human genome structural variants. Am J Hum Genet 2022;109:195–209.</li><li><b>R19</b> Kleinert P, Kircher M. A framework to score the effects of structural variants in health and disease (CADD-SV). Genome Res 2022;32:1768–1779.</li><li><b>R20</b> Conlin LK et al. Mechanisms of mosaicism, chimerism and uniparental disomy identified by SNP array analysis (BAF の読み方). Hum Mol Genet 2010;19:1263–1275.</li><li><b>R21</b> Quinodoz M et al. OFF-PEAK: on/off-target read-depth CNV caller for exome/panel. Am J Hum Genet 2024 (院内ガイド [20]).</li><li><b>R22</b> Derrien T et al. Fast computation and applications of genome mappability. PLoS One 2012;7:e30377.</li><li><b>R23</b> Schneider VA et al. Evaluation of GRCh38 and de novo haploid genome assemblies demonstrates the enduring quality of the reference assembly. Genome Res 2017;27:849–864 (ALT コンティグ).</li><li><b>R24</b> Ewing AD et al. Retrotransposition of gene transcripts leads to structural variation in mammalian genomes (retrocopy). Genome Biol 2013;14:R22.</li><li><b>R25</b> Abyzov A et al. Analysis of variable retroduplications in human populations suggests coupling of retrotransposition to cell division. Genome Res 2013;23:2042–2052.</li><li><b>R26</b> Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc 1927;22:209–212 (感度/PPV の信頼区間).</li><li><b>R27</b> Mastrorosa FK et al. Control-FREEC viewer 型の全ゲノム CNV 表示 (2024) Fig.2 — ①②ビューの設計元 (docs/CNV_VIEWER_MANUAL.md 参照).</li><li><b>R28</b> Exome CNV 解析更新ガイド 2026-09 (院内文書; Lemire 2024 / Demidov 2024 / Babadi 2023 / GATK 公式 / Yang 2026 ML-ExonCNV 等を収載) — §5 QC 不適合の扱い、§7 理論値、§12 難領域、§13 検証計画、§14-E 新規法評価。</li></ol></details>`;
  const SR=S.sources||{}; const srcTxt=`内訳: standalone ${SR.standalone||0} 件 + 単一エクソン ${SR.single_exon||0} 件 + ensemble のみ ${SR.ensemble_only||0} 件 (うち単一 caller ${SR.ensemble_single_caller||0} 件)${S.n_merged?`、standalone と同一事象の ensemble 帯 ${S.n_merged} 件は 1 行に統合`:""}`;
  const ME=S.method_eval||[]; const meHtml=ME.length?`<div class="note"><b>新規法の評価 (研究用; 本番判定には使わない)</b>: ${ME.map(x=>x.status==="ran"?`<span class="ck">${esc(x.method)} 実行 (${x.n_calls!==null&&x.n_calls!==undefined?x.n_calls+" calls":"calls 無し"})</span>`:`<span class="cn">${esc(x.method)} 未実行</span> <span class="muted">— ${esc(x.reason||x.status)}</span>`).join(" / ")}。実行した法は各行の「一致 caller」列に ✓/✗ で出る。${(()=>{const m=ME.find(x=>x.controls_excluded&&x.controls_excluded.length)||ME.find(x=>x.n_controls); if(!m) return ""; const ex=(m.controls_excluded||[]); return ` 対照 ${m.n_controls||"?"} 本`+(ex.length?`、<b>検体本人/同一家系として除外: ${ex.map(e=>esc(e.id)+" ["+esc(e.reason)+"]").join(", ")}</b> (2026-09-07: Twist PoN の PON_099 は 099 本人と同じライブラリだった。除外は名前規則 + BAM の read 名一致で自動判定)`:"、除外なし")+"。";})()}</div>`:"";
  // 2026-09-06: standalone (新しい read-depth 解析) の構造と ensemble との関係を ⓪ に明記 (折りたたみ)
  const Q=S.qc||{}; const saHtml=`<div class="note"><b>standalone (新しい read-depth 解析) の構造と ensemble との関係</b> — <b>① 計数</b>: ターゲット BED ごとに bedtools multicov (MAPQ≥20, 重複除外) で患者と PoN ${S.npon||"?"} 検体を同じ条件で数える → <b>② 除外して記録</b>: mappability &lt; 0.9・参照平均カウント &lt; 10・分節重複は区間計算から外し excluded_targets.tsv に残す → <b>③ 正規化</b>: ライブラリサイズ → log2(患者 / 参照中央値; 性染色体は同性参照) → LOWESS GC 補正 → SVD デノイズ (多検体に広がる系統成分だけ除去) → <b>④ 分割</b>: CBS 型の再帰二分 (最小 3 ターゲット) → median log2 ≤ −0.35 で DEL / ≥ +0.25 で DUP → <b>⑤ 有意性</b>: z = |log2| × √(ターゲット数) ÷ 検体ノイズ σ${Q.sample_noise?` (この検体 σ=${esc(Q.sample_noise)})`:""}、4 以上で採用 → <b>⑥ ゲート</b>: 中間値 (DEL &gt; −0.6 / DUP &lt; +0.42 は LowConfidence)、検体 QC (σ ≥ 0.25 で High → ReviewRequired)、同性参照 &lt; 3 の chrX/Y、bait/BED 不一致、BAF 矛盾 → <b>⑦ 注釈</b>: BAF (het/hom-alt SNP)、ClinGen dosage (HI/TS) → 簡易 ACMG 点数、レスキュー遺伝子は別枠で ReviewRequired → 信頼度 High / ReviewRequired / LowConfidence / HardFail。<br><b>ensemble との関係</b>: ensemble は ClinCNV・ExomeDepth・gCNV・XHMM・CNVkit${(S.method_eval||[]).some(x=>x.status==="ran")?"・新規法 ("+(S.method_eval||[]).filter(x=>x.status==="ran").map(x=>x.method).join("/")+")":""} と <b>standalone (High + ReviewRequired)</b> を 1 caller ずつとして 50% 相互重複で統合し、n_callers・ClinGen HI/TS・頻度から優先度 P1〜P4 を付ける。この一覧では standalone の区間と ensemble の帯が重なれば 1 行に統合し、「一致 caller」列に caller ごとの ✓/✗、「他 caller 一致」に ensemble 側の分類 (LP/P1 等) を示す。standalone と ensemble の ACMG は別計算 (前者は遺伝子スパン基準、後者は ClassifyCNV)。詳細と根拠論文は上の「使っているアルゴリズムと根拠論文」。</div>`;
  const B=S.bait; const baitHtml=(saHtml)+(meHtml)+(B?`<div class="note ${B.status==="PASS"?"qc-OK":"qc-"+esc(B.status)}"><b>捕捉キット / 参照 BED / PoN の整合: ${esc(B.status)}</b> — 期待キット ${esc(B.expected_kit||"?")} / BAM から推定 ${esc(B.inferred_kit||"?")}${B.pon_match!==undefined&&B.pon_match!==null?` / PoN 区間一致 ${(B.pon_match*100).toFixed(1)}%`:""}<br>${esc(B.message_ja||"")}${(B.kits||[]).length?`<br><span class="muted">キット固有領域の深度比 (共通領域=1): ${B.kits.map(k=>`${esc(k.kit)} ${k.ratio_exclusive_vs_shared!==""&&k.ratio_exclusive_vs_shared!==null&&k.ratio_exclusive_vs_shared!==undefined?(+k.ratio_exclusive_vs_shared).toFixed(2):"(固有領域なし; 全体 "+(+k.ratio_kit_vs_shared).toFixed(2)+")"} → ${esc(k.verdict)}`).join(" / ")}</span>`:""}</div>`:"");
  const filtLabel=(fb.match(/class="small on" data-f="[a-z]+">([^<]+)</)||[])[1]||"";
  el.innerHTML=howto+gloss+algo+foldNotes(`<div class="sumhead"><details class="note fold sumtitle"${(/FAIL|WARN/.test(String((S.qc||{}).qc_status||""))||/FAIL|WARN/.test(String((S.bait||{}).status||"")))?" open":""}><summary><b>__SAMPLE__</b> — CNV サマリー: <b>絞込「${esc(filtLabel)}」で ${idx.length} 件</b> <span class="muted">(全候補 ${REGIONS.length} 件 — クリックで内訳)</span></summary><div class="fold-body">${srcTxt}; PoN ${S.npon||0} 検体<div class="stats" style="margin-top:6px">${stat}</div>${exHtml}${baitHtml}${S.qc&&S.qc.qc_status?`<div class="note qc-${esc(S.qc.qc_status)}"><b>検体 QC: ${esc(S.qc.qc_status)}</b> — ノイズ σ=${esc(S.qc.sample_noise)} (警告 ≥${esc(S.qc.noise_warn)} / 不適合 ≥${esc(S.qc.noise_fail)})、性別 ${esc(S.qc.sex)}、参照 ${esc(S.qc.n_reference)} 検体 (同性 ${esc(S.qc.n_ref_same_sex)})${S.qc.note?`<br>${esc(S.qc.note)}`:""}${S.qc.qc_status==="FAIL"||S.qc.qc_status==="WARN"?`<br><b>候補が多い主因はこの検体のノイズです</b>: 有意性 z は検体 σ で補正済みですが、ノイズが波状 (隣接ターゲット間で相関) のため多ターゲット区間が閾値を超えます。良好な検体では High は 0〜数件です。`:""}</div>`:""}${S.callability?`<div class="note">評価可能範囲: ${esc(S.callability)}</div>`:""}${S.sex?`<div class="note">性別整合: ${esc(S.sex)}</div>`:""}<div class="note muted">信頼度: High=自動判定で高信頼 / ReviewRequired=臨床レスキュー遺伝子・BAF 矛盾など要レビュー / LowConfidence=弱い候補 (2 ターゲット以下・ノイズ・<b>中間値</b>=log2 が理論値 CN1 −1 / CN3 +0.58 から遠く、うねりかモザイク) / 単一エクソン=注目遺伝子の 1 ターゲット点検 (2〜3σ 級)。いずれも read-depth 由来の候補であり、独立確認 (MLPA/qPCR/array) を経て報告する。各行の「解釈」ボタンで、その候補の考え方 (深度・有意性・BAF・領域・確認元・ACMG・検体 QC → 総合) を表示。</div></div></details></div><div class="sumfilters">絞込: ${fb} <span style="margin-left:auto"><button class="small" id="exAll">全行の解釈を開閉</button></span></div><div class="tblwrap"><table class="sum"><thead><tr>${th}</tr></thead><tbody>${tr||`<tr><td colspan="13" class="muted">該当する候補なし</td></tr>`}</tbody></table></div>`);
  el.querySelectorAll("button[data-f]").forEach(b=>b.onclick=()=>{ sumFilter=b.dataset.f; renderSummary(); });
  el.querySelectorAll("button[data-ex]").forEach(b=>b.onclick=()=>{ const x=document.getElementById("ex-"+b.dataset.ex); x.style.display=x.style.display==="none"?"table-row":"none"; });
  const allBtn=document.getElementById("exAll"); if(allBtn) allBtn.onclick=()=>{ const rows=el.querySelectorAll("tr.exrow"); const show=[...rows].some(x=>x.style.display==="none"); rows.forEach(x=>x.style.display=show?"table-row":"none"); };
  el.querySelectorAll("th.sortable").forEach(h=>h.onclick=()=>{ if(sumSort===h.dataset.s) sumAsc=!sumAsc; else { sumSort=h.dataset.s; sumAsc=false; } renderSummary(); });
  el.querySelectorAll("button[data-go]").forEach(b=>b.onclick=()=>{ regionIdx=+b.dataset.i; document.getElementById("regionFilter").value="all"; switchView(+b.dataset.go); rebuildRegionSel(); rs.value=regionIdx; draw(); });
}

// CNVコールセレクタ
const rs=document.getElementById("regionSel");
function regionLabel(r){
  const kb=((r.end-r.start)/1000).toFixed(1);
  const tags=[]; const cf=confOf(r);
  if(cf) tags.push(cf==="ReviewRequired"?"RR":cf==="LowConfidence"?"LC":cf==="SingleExon"?"1exon":cf);
  if((r.altFrac||0)>=0.3) tags.push("⚠ALT");
  if(r.acmg==="P"||r.acmg==="LP") tags.push("★"+r.acmg);
  if(!cf && (r.prio==="P1"||r.prio==="P2")) tags.push(r.prio);
  if(r.excl) tags.push("除外");
  if((r.mapp||"").startsWith("low_mappability")) tags.push("低マップ");
  if(!cf && r.nc===1) tags.push("単独");
  const g=(r.m&&r.m.kind==="single_exon")?` ${r.m.gene} exon`:(r.genes2?` ${r.genes2}`:"");
  return `${tags.length?tags.join(",")+" ":""}${r.chrom}:${(r.start/1e6).toFixed(2)}Mb ${r.type} ${kb}kb (${r.inHi-r.inLo}t${r.nc?","+r.nc+"c":""})${g}`;
}
let regionOrder = REGIONS.map((_,i)=>i);
function attnScore(r){ let sc=0;
  if(r.acmg==="P") sc+=400; else if(r.acmg==="LP") sc+=300;
  if(r.prio==="P1") sc+=250; else if(r.prio==="P2") sc+=200; else if(r.prio==="P3") sc+=100;
  if(r.excl) sc-=500; if((r.altFrac||0)>=0.3) sc-=150; if((r.mapp||"").startsWith("low_mappability")) sc-=100;
  sc+=Math.min((r.nc||0)*20,60); sc+=Math.min((r.end-r.start)/1e5,50);
  return sc; }
function rebuildRegionSel(){
  const srt=document.getElementById("regionSort").value, flt=document.getElementById("regionFilter").value;
  let idx = REGIONS.map((_,i)=>i);
  idx = idx.filter(i=>{ const r=REGIONS[i], isAlt=(r.altFrac||0)>=0.3;
    if(flt==="noalt") return !isAlt;
    if(flt==="altonly") return isAlt;
    if(flt==="noexcl") return !r.excl;
    if(flt==="clin") return r.acmg==="P"||r.acmg==="LP"||r.prio==="P1"||r.prio==="P2"||r.prio==="P3";
    if(flt==="nomap") return !(r.mapp||"").startsWith("low_mappability");
    const cf=confOf(r);
    if(flt==="hr") return cf==="High"||cf==="ReviewRequired";
    if(flt==="high") return cf==="High";
    if(flt==="rr") return cf==="ReviewRequired";
    if(flt==="lc") return cf==="LowConfidence";
    if(flt==="se") return cf==="SingleExon";
    return true; });
  if(srt==="attn") idx.sort((a,b)=>attnScore(REGIONS[b])-attnScore(REGIONS[a]));
  else if(srt==="size") idx.sort((a,b)=>(REGIONS[b].end-REGIONS[b].start)-(REGIONS[a].end-REGIONS[a].start));
  else if(srt==="nc") idx.sort((a,b)=>(REGIONS[b].nc||0)-(REGIONS[a].nc||0));
  else if(srt==="conf") idx.sort((a,b)=>(confScore(REGIONS[b])+attnScore(REGIONS[b]))-(confScore(REGIONS[a])+attnScore(REGIONS[a])));
  else if(srt==="nonalt") idx.sort((a,b)=>((REGIONS[a].altFrac||0)>=0.3?1:0)-((REGIONS[b].altFrac||0)>=0.3?1:0));
  regionOrder = idx;
  rs.innerHTML="";
  idx.forEach(i=>{ const o=document.createElement("option"); o.value=i; o.textContent=regionLabel(REGIONS[i]); rs.appendChild(o); });
  if(idx.length){ if(!idx.includes(regionIdx)) regionIdx=idx[0]; rs.value=regionIdx; } }
rebuildRegionSel();
document.getElementById("regionSort").onchange=()=>{ rebuildRegionSel(); draw(); };
document.getElementById("regionFilter").onchange=()=>{ rebuildRegionSel(); draw(); };
rs.onchange=()=>{ regionIdx=+rs.value; draw(); };
document.getElementById("prevR").onclick=()=>{ const k=regionOrder.indexOf(regionIdx); if(k>0){regionIdx=regionOrder[k-1]; rs.value=regionIdx; draw();} };
document.getElementById("nextR").onclick=()=>{ const k=regionOrder.indexOf(regionIdx); if(k>=0&&k<regionOrder.length-1){regionIdx=regionOrder[k+1]; rs.value=regionIdx; draw();} };
document.getElementById("rdMode").onchange=draw;
document.getElementById("zoomIn34").onclick=()=>{ flank34 = flank34===null?25:Math.max(2,Math.floor(flank34/2)); draw(); };
document.getElementById("zoomOut34").onclick=()=>{ flank34 = flank34===null?null:Math.min(999,flank34*2); if(flank34>=200) flank34=null; draw(); };
document.getElementById("zoomAll34").onclick=()=>{ flank34=null; draw(); };

// 染色体セレクタ (②用)
const cs=document.getElementById("chromSel");
CHROMS.forEach(c=>{ const o=document.createElement("option"); o.value=c; o.textContent=c; cs.appendChild(o); });
cs.onchange=()=>{ zoomChrom=cs.value; draw(); };

// ①でのクリック→②, ①②でCNV帯クリック→③
function chromAt(px){ const W=cv.clientWidth,plotW=W-PAD_L-PAD_R;
  const g=(px-PAD_L)/plotW*GL.total;
  for(const c of CHROMS) if(g>=GL.off[c]&&g<=GL.off[c]+LEN[c]) return [c,g-GL.off[c]];
  return [null,0]; }
cv.addEventListener("click",e=>{
  if(view===1){ const [c]=chromAt(e.offsetX); if(c){ zoomChrom=c; cs.value=c; switchView(2);} }
  else if(view===2){ // CNV帯クリック→③
    const W=cv.clientWidth,plotW=W-PAD_L-PAD_R;
    const pos=(e.offsetX-PAD_L)/plotW*LEN[zoomChrom];
    const hit=REGIONS.findIndex(r=>r.chrom===zoomChrom&&pos>=r.start-5e4&&pos<=r.end+5e4);
    if(hit>=0){ regionIdx=hit; rs.value=hit; switchView(3); } }
  else if(view>=3){ flank34 = flank34===null?25:Math.max(2,Math.floor(flank34/2)); draw(); } });
cv.addEventListener("dblclick",()=>{ if(view===2) switchView(1); else if(view>=3){ flank34=25; draw(); } });

// ホバー (①②のみ)
cv.addEventListener("mousemove",e=>{
  if(view>2){ tip.style.display="none"; return; }
  const W=cv.clientWidth,plotW=W-PAD_L-PAD_R,plotH=H-PAD_T-PAD_B;
  const ymax=+document.getElementById("ymax").value;
  const chroms=zoomChrom?[zoomChrom]:CHROMS; let best=null,bestD=144;
  for(const c of chroms) for(const [p,cn,l2,dp] of DATA.bins[c]){
    const x=zoomChrom?PAD_L+p/LEN[c]*plotW:PAD_L+(GL.off[c]+p)/GL.total*plotW;
    const y=PAD_T+plotH-Math.min(cn,ymax)/ymax*plotH;
    const d=(x-e.offsetX)**2+(y-e.offsetY)**2;
    if(d<bestD){bestD=d;best=[c,p,cn,l2,dp,x,y];} }
  if(best){ tip.style.display="block"; tip.style.left=Math.min(best[5]+12,W-190)+"px";
    tip.style.top=(best[6]-34)+"px";
    tip.innerHTML=`${best[0]}:${best[1].toLocaleString()}<br>CN=${best[2]} log2=${best[3]} depth=${best[4]}`; }
  else tip.style.display="none"; });
cv.addEventListener("mouseleave",()=>tip.style.display="none");

// Colors パネル
const cgrid=document.getElementById("cgrid");
function toHex(col){ if(col.startsWith("#")) return col;
  const m=col.match(/hsl\((\d+),(\d+)%,(\d+)%\)/); if(!m) return "#888888";
  const [h,s,l]=[+m[1],+m[2]/100,+m[3]/100], a=s*Math.min(l,1-l);
  const f=x=>{const k=(x+h/30)%12;return Math.round(255*(l-a*Math.max(Math.min(k-3,9-k,1),-1))).toString(16).padStart(2,"0");};
  return "#"+f(0)+f(8)+f(4); }
function buildColorPanel(){ cgrid.innerHTML="";
  CHROMS.forEach((c,i)=>{ const l=document.createElement("label");
    l.innerHTML=`<input type="color" value="${toHex(colors[i])}" data-i="${i}"> ${c}`;
    cgrid.appendChild(l); }); }
cgrid.addEventListener("input",e=>{ if(e.target.dataset.i!==undefined){colors[+e.target.dataset.i]=e.target.value;draw();} });
document.querySelectorAll(".presets button").forEach(b=>b.onclick=()=>{colors=PALETTES[b.dataset.p].slice();buildColorPanel();draw();});
document.getElementById("btnColors").onclick=()=>{ const p=document.getElementById("colorPanel");
  p.style.display=p.style.display==="block"?"none":"block"; };
["gainC","lossC"].forEach(id=>document.getElementById(id).addEventListener("input",draw));
document.getElementById("btnPattern").onclick=()=>{ const p=document.getElementById("patternPanel"); p.style.display = p.style.display==="none"?"block":"none"; };
document.getElementById("msize").addEventListener("input",e=>{document.getElementById("msizeVal").textContent=e.target.value;draw();});
["colorMode","showSeg","showBand","bandMode","ymax"].forEach(id=>document.getElementById(id).addEventListener("change",draw));
document.getElementById("btnPng").onclick=()=>{ const a=document.createElement("a");
  a.download="__SAMPLE___cnv_view"+view+".png"; a.href=cv.toDataURL("image/png"); a.click(); };
window.addEventListener("resize",draw);
buildColorPanel(); draw(); updateHelp();
if(REGIONS.length) switchView(0);
</script></body></html>
"""

def main():
    ap = argparse.ArgumentParser(description="4段階CNV可視化HTML生成 (Genome/Chromosome/Exon/Read-depth)")
    ap.add_argument("--cnr", required=True)
    ap.add_argument("--cns", default=None)
    ap.add_argument("--ensemble", default=None)
    ap.add_argument("--case-counts", default=None, help="患者のCollectReadCounts TSV (③④に必要)")
    ap.add_argument("--pon-matrix", default=None, help="XHMM PoN深度行列 (④に必要)")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--max-points", type=int, default=150000)
    ap.add_argument("--case-counts-q0", default=None,
                    help="患者の MAPQ≥0 (全リード) counts。④で橙破線として重ね描きし、"
                         "MAPQ≥20で深度0でも全リードで回復するか (=ALT/multi-mapping artifact) を判定する")
    ap.add_argument("--case-counts-rescue", default=None,
                    help="患者の ALT-rescue後 MAPQ≥20 counts。④で緑実線として重ね描き (修復結果の確認)")
    ap.add_argument("--gene-bed",
                    default="/data/extradrive3/reference/gencode/gencode_v44_exons_hg38.bed.gz",
                    help="BED4 (chrom,start,end,gene) — ③④の横軸に遺伝子名を表示 (gencode exon等)")
    ap.add_argument("--ensemble-tsv", default=None,
                    help="cnv_ensemble_final.tsv (ACMG/Priority/低マップ/EXCLUDE 等のラベル → 候補の並べ替え/絞り込み)")
    ap.add_argument("--alt-bed", default=None, help="hg38 ALTコンティグ被覆領域BED (②③④で紫帯表示)")
    ap.add_argument("--segments", default=None, help="standalone cnv_wes_pipeline の cnv_segments.tsv (③④の候補; --ensemble の代替/併用)")
    ap.add_argument("--segments-confidence", default="High,ReviewRequired,LowConfidence", help="--segments から採る confidence (カンマ区切り)")
    ap.add_argument("--single-exon", default=None, help="cnv_single_exon_check.py の single_exon_check.tsv (candidate/weak を③④の候補に追加)")
    ap.add_argument("--callability-json", default=None, help="cnv_callability.py の callability_summary.json (⓪ Summary に評価可能範囲の文を表示)")
    ap.add_argument("--sex-check", default=None, help="prep_cnv_wes.py の sex_check.tsv (⓪ Summary に性別整合を表示)")
    ap.add_argument("--baf", default=None, help="het-SNP BAF TSV (sample_id, chrom, pos, baf) — ②下段と③④に BAF トラックを描く")
    ap.add_argument("--sample-qc", default=None, help="cnv_wes_pipeline の sample_qc.tsv (検体ノイズ σ / 同性参照数 / QC 状態を ⓪ Summary に表示)")
    ap.add_argument("--normalized-bins", default=None, help="standalone normalized_bins.tsv (standalone が呼ばなかった行にも区間の log2/z を出す; 2026-09-08)")
    ap.add_argument("--clingen-dosage", default=None, help="ClinGen gene curation TSV (HI=3 / TS=3 の遺伝子を ensemble 行でも太字にする; 2026-09-07)")
    ap.add_argument("--bait-check", default=None, help="cnv_bait_check.py の bait_check.json (捕捉キット / 参照 BED / PoN の整合を ⓪ Summary に表示)")
    ap.add_argument("--excluded-targets", default=None, help="standalone の excluded_targets.tsv — 低マッピング性ターゲット率を各候補に付け、ensemble 行を降格 (IKBKG 型の偽 CN0 対策)")
    ap.add_argument("--method-eval-dir", default=None, help="CNV_METHOD_EVAL の method_eval/ (各 <method>/status.json, calls.bed) — 走った/走らなかった と候補ごとの一致を ⓪ Summary に表示")
    ap.add_argument("--igv-gallery", default=None, help="IGVキャプチャギャラリーへの相対リンク (例 igv_captures/index.html)")
    ap.add_argument("--pattern-svg-out", default=None, help="模式図 SVG をこのパスにも書き出す (docs 用)")
    ap.add_argument("-o", "--output", required=True)
    a = ap.parse_args()

    if a.pattern_svg_out:
        with open(a.pattern_svg_out, "w") as f:
            f.write(pattern_svg())
        print(f"pattern svg → {a.pattern_svg_out}")
    bins = read_cnr(a.cnr, a.max_points)
    segs = read_cns(a.cns)
    bands = read_ensemble(a.ensemble)
    case_counts = read_counts_tsv(a.case_counts)
    pon_names, pon_matrix = read_pon_matrix(a.pon_matrix)
    case_counts = align_case_to_pon(case_counts, pon_matrix)
    case0_counts = None
    if a.case_counts_q0:
        case0_counts = align_case_to_pon(read_counts_tsv(a.case_counts_q0), pon_matrix)
        print("[viewer] MAPQ≥0 患者深度を④に重ね描き (--case-counts-q0)")
    caseR_counts = None
    if a.case_counts_rescue:
        caseR_counts = align_case_to_pon(read_counts_tsv(a.case_counts_rescue), pon_matrix)
        print("[viewer] ALT-rescue後 MAPQ≥20 患者深度を④に重ね描き (--case-counts-rescue)")
    alt = read_alt_bed(a.alt_bed)
    gmap = read_gene_bed(a.gene_bed)
    ens_meta = read_ensemble_meta(a.ensemble_tsv)
    if ens_meta:
        print(f"[viewer] ensemble-tsv ラベル {len(ens_meta)} 件 (並べ替え/絞り込み有効)")
    n_merged = 0
    if a.segments:
        sb, sm = read_segments(a.segments, tuple(x.strip() for x in a.segments_confidence.split(",") if x.strip()), sample=a.sample)
        n_merged = merge_ensemble_into_segments(bands, ens_meta, sb, sm)
        for c in CHROMS:
            bands[c] = sorted(set(bands[c]) | set(sb[c]))
        ens_meta = {**sm, **(ens_meta or {})}
        print(f"[viewer] --segments から ③④ 候補 {sum(len(v) for v in sb.values())} 件 ({a.segments_confidence}); "
              f"standalone と一致した ensemble 帯 {n_merged} 件を統合 (重複行を除去)")
    if a.single_exon:
        xb, xm = read_single_exon(a.single_exon)
        for c in CHROMS:
            bands[c] = sorted(set(bands[c]) | set(xb[c]))
        ens_meta = {**xm, **(ens_meta or {})}
        print(f"[viewer] --single-exon から ③④ 候補 {sum(len(v) for v in xb.values())} 件 (candidate/weak)")
    regions, pon_names = build_regions(bands, case_counts, pon_names, pon_matrix, alt, gmap, case0_counts, caseR_counts, ens_meta) \
        if pon_names else ([], pon_names)

    n_bins = sum(len(v) for v in bins.values())
    if n_bins == 0:
        sys.exit("ERROR: .cnr からビンを読めませんでした")
    length = dict(CHROM_LEN)
    for c in CHROMS:
        if bins[c]:
            length[c] = max(length[c], bins[c][-1][0] + 1)

    excluded = read_excluded_targets(a.excluded_targets, sample=a.sample)
    me_status, me_calls = read_method_eval(a.method_eval_dir)
    if me_status:
        print("[viewer] 新規法の評価: " + ", ".join(f"{x['method']}={x['status']}" + (f"({x['n_calls']} calls)" if x.get('n_calls') is not None else "") for x in me_status))
    annotate_regions_extra(regions, excluded if any(excluded.values()) else None, me_calls or None)
    annotate_standalone_stats(regions, read_normalized_bins(a.normalized_bins, sample=a.sample))
    if a.pon_matrix and pon_names:
        for r in regions:   # XHMM は PoN 行列を渡した時点で走っている (ensemble に 1 件も無くても「呼ばず」を表示する)
            r.setdefault("m", {})
        _xh = "XHMM"
    else:
        _xh = None
    if any(excluded.values()):
        n_low = sum(1 for r in regions if (r.get("lowmapFrac") or 0) >= 0.5)
        print(f"[viewer] 低マッピング性ターゲットが 50% 以上の候補 {n_low} 件 (ensemble 行は ReviewRequired 相当に降格)")
    bait = read_bait_check(a.bait_check)
    if bait:
        print(f"[viewer] bait/BED 点検: {bait['status']} (expected={bait['expected_kit']}, inferred={bait['inferred_kit']})")
    summary = build_summary(a.sample, regions, a.callability_json, a.sex_check, len(pon_names), read_sample_qc(a.sample_qc, a.sample),
                            bait=bait, n_merged=n_merged, method_eval=me_status or None, xhmm_ran=bool(_xh), clingen=read_clingen_dosage(a.clingen_dosage))
    baf = read_baf(a.baf)
    n_baf = sum(len(v) for v in baf.values())
    # 2026-09-06: 「普通の BAF はどう見えるか」を検体自身から出す (常染色体の het 率・het の BAF 分布・hom-alt の位置)
    _auto = [b for c, v in baf.items() if c not in ("chrX", "chrY") for _, b in v]
    if _auto:
        _het = sorted(b for b in _auto if 0.15 < b < 0.85)
        _hom = [b for b in _auto if b >= 0.85]
        _q = lambda arr, q: arr[min(len(arr) - 1, int(q * len(arr)))] if arr else None
        summary["baf_stats"] = {"n_auto": len(_auto), "het_frac": round(len(_het) / len(_auto), 3),
                                "het_p05": _q(_het, 0.05), "het_p50": _q(_het, 0.5), "het_p95": _q(_het, 0.95),
                                "hom_frac": round(len(_hom) / len(_auto), 3),
                                "sites_per_mb": round(len(_auto) / 36.5, 0) if len(_auto) else None}
        _x = [b for _, b in baf.get("chrX", [])]
        if _x:
            summary["baf_stats"]["chrX_het_frac"] = round(sum(1 for b in _x if 0.15 < b < 0.85) / len(_x), 3)
    if n_baf:
        print(f"[viewer] BAF: het SNP {n_baf:,} 点を ②③④ に描画 (--baf)")
    data = {"chroms": CHROMS, "len": length, "bins": bins, "segs": segs,
            "bands": bands, "regions": regions, "alt": alt, "summary": summary, "baf": baf}
    html = (HTML_TEMPLATE
            .replace("__SAMPLE__", a.sample)
            .replace("__NBINS__", f"{n_bins:,}")
            .replace("__NSEGS__", str(sum(len(v) for v in segs.values())))
            .replace("__NBANDS__", str(sum(len(v) for v in bands.values())))
            .replace("__NBAF__", f"{n_baf:,}")
            .replace("__NPON__", str(len(pon_names)))
            .replace("__PATTERN_SVG__", pattern_svg())
            .replace("__NALT__", str(sum(len(v) for v in alt.values())))
            .replace("__IGVLINK__", f'/ <a href="{a.igv_gallery}" target="_blank">IGVキャプチャ一覧</a>' if a.igv_gallery else "")
            .replace("__DATA__", json.dumps(data, separators=(",", ":"))))
    with open(a.output, "w") as f:
        f.write(html)
    print(f"OK: {a.output} (bins={n_bins:,}, regions={len(regions)}, pon={len(pon_names)})")

if __name__ == "__main__":
    main()
