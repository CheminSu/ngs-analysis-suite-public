#!/usr/bin/env python3
"""
repeat_expansion_summary.py — ExpansionHunter + Stranger 結果の臨床判定 TSV / 要約 JSON 生成

入力:
  - Stranger 注釈済み VCF (STR_STATUS / STR_NORMAL_MAX / STR_PATHOLOGIC_MIN / Disease ...)
  - ExpansionHunter JSON (座位ごとの Coverage / リード支持 / ReadLength / Sex)
  - リピートカタログ JSON (stranger 同梱 variant_catalog_hg38.json 等)

出力 TSV の先頭 12 列は旧 stranger.tsv と互換 (Sample, Locus, Gene, Disease, Status,
RefSize, Genotype(REPCN), RepeatUnit, NormalMax, PathologicMin, Inheritance, Expanded)。
これに加えて WES での解釈に必須な以下を付与する:
  Coverage        : 座位の局所深度 (EH LC)
  SpanningReads   : 各アレルを完全に跨ぐリード数 (ADSP)
  FlankingReads   : 片側のみ跨ぐリード数 (ADFL)
  InrepeatReads   : リピート内部のみのリード数 (ADIR)
  REPCI           : 反復数の信頼区間
  Assessability   : ASSESSABLE / LOW_DEPTH / NOT_COVERED (WES ではイントロン座位が未カバー)
  Confidence      : 伸長コールの信頼度 (HIGH/MEDIUM/LOW、根拠を Note に記載)
  Sex             : EH に渡した性別 (X 連鎖座位の倍数性に影響)
  Note            : 判定根拠・注意点 (GC リッチ座位、read 長超など)

判定ロジックの要点:
  * 反復数は FORMAT の REPCN を用いる (GT は 1/2 等でリピート数ではない)
  * full_mutation: max(REPCN) >= PathologicMin, pre_mutation: NormalMax < max < PathologicMin
  * 伸長アレルを支持する spanning リードが 0 本の場合、read 長を超えるアレル
    (物理的に spanning 不可) と、read 長内なのに spanning が無い (アーティファクト疑い)
    を区別して Confidence を下げる
  * 深度 0 の座位は「未検出」ではなく「評価不能」として明示する
"""
import argparse
import gzip
import json
import os
import subprocess
import sys

LOW_DEPTH_THRESHOLD = 10.0   # これ未満は参考値扱い
NOT_COVERED_THRESHOLD = 1.0  # これ未満はカバーなし

# GC リッチ・ポリアラニン系モチーフ (EH で偽伸長が出やすい)
GC_RICH_UNITS = {"GCN", "NGC", "GCC", "CCG", "GCG", "CGC", "GGC", "CGG", "CCGGGG", "GGGGCC"}

STATUS_LABEL = {
    "full_mutation": "EXPANDED",
    "pre_mutation": "PREMUTATION",
    "normal": "",
}


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def to_int(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def parse_counts(spec):
    """EH の CountsOfSpanningReads 形式 "(17, 47), (18, 45)" → {17:47, 18:45}"""
    out = {}
    if not spec:
        return out
    for chunk in spec.replace("(", "").split(")"):
        chunk = chunk.strip().strip(",").strip()
        if not chunk:
            continue
        parts = [p.strip() for p in chunk.split(",")]
        if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
            out[int(parts[0])] = int(parts[1])
    return out


def load_catalog(path):
    cat = {}
    with open(path) as f:
        for entry in json.load(f):
            lid = entry.get("LocusId")
            if lid:
                cat[lid] = entry
            # 複数バリアントを持つ座位 (VariantId リスト)
            vids = entry.get("VariantId")
            if isinstance(vids, list):
                for v in vids:
                    cat.setdefault(v, entry)
    return cat


def load_eh_json(path):
    """variant_id → (locus_id, locus_coverage, variant dict), sample params"""
    variants = {}
    params = {}
    if not path or not os.path.exists(path):
        return variants, params
    with open(path) as f:
        d = json.load(f)
    params = d.get("SampleParameters", {})
    for locus_id, loc in d.get("LocusResults", {}).items():
        cov = to_float(loc.get("Coverage"))
        for vid, v in loc.get("Variants", {}).items():
            variants[vid] = (locus_id, cov, v)
    return variants, params


def read_sex_file(path):
    """EH モジュールが出力する sex.txt (used_sex=male / source=...)"""
    info = {"sex": "", "source": ""}
    if not path or not os.path.exists(path):
        return info
    with open(path) as f:
        for line in f:
            if "=" in line:
                k, v = line.strip().split("=", 1)
                if k.strip() == "used_sex":
                    info["sex"] = v.strip()
                elif k.strip() == "source":
                    info["source"] = v.strip()
    return info


def classify(max_rep, normal_max, path_min):
    if max_rep is None:
        return ""
    if path_min is not None and max_rep >= path_min:
        return "full_mutation"
    if normal_max is not None and max_rep > normal_max:
        return "pre_mutation"
    return "normal"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--stranger-vcf", required=True)
    ap.add_argument("--eh-json", default="")
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--sex-file", default="")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--read-length", type=int, default=0, help="0 = EH JSON から取得 (無ければ 150)")
    # REViewer (任意)
    ap.add_argument("--reviewer-bin", default="")
    ap.add_argument("--realigned-bam", default="")
    ap.add_argument("--reference", default="")
    ap.add_argument("--eh-vcf", default="", help="REViewer 用 (非圧縮 EH VCF)。未指定なら stranger VCF を展開して使う")
    ap.add_argument("--reviewer-dir", default="")
    args = ap.parse_args()

    catalog = load_catalog(args.catalog)
    eh_variants, eh_params = load_eh_json(args.eh_json)
    sex_info = read_sex_file(args.sex_file)
    sex_used = sex_info["sex"] or str(eh_params.get("Sex", "")).lower()
    read_len = args.read_length or to_int(eh_params.get("ReadLength")) or 150

    header = [
        "Sample", "Locus", "Gene", "Disease", "Status", "RefSize",
        "Genotype(REPCN)", "RepeatUnit", "NormalMax", "PathologicMin",
        "Inheritance", "Expanded",
        "Coverage", "SpanningReads", "FlankingReads", "InrepeatReads", "REPCI",
        "Assessability", "Confidence", "Sex", "Note",
    ]
    rows = []
    n_records = 0
    with open_text(args.stranger_vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10:
                continue
            n_records += 1
            info = dict(x.split("=", 1) for x in cols[7].split(";") if "=" in x)
            fmt = dict(zip(cols[8].split(":"), cols[9].split(":")))

            varid = info.get("VARID", cols[2])
            locus_id, cov_json, vdata = eh_variants.get(varid, (varid, None, {}))
            # 疾患判定の対象は Stranger が注釈した (= カタログに閾値を持つ) VARID のみ。
            # HTT_CCG / CNBP_CAGA 等の構造補助バリアントは座位エントリへフォールバックしない
            # (親座位の閾値を誤って適用して偽の「疾患座位」を増やさないため)。
            annotated = ("STR_STATUS" in info) or ("STR_PATHOLOGIC_MIN" in info)
            cat = catalog.get(varid, {}) if annotated else {}

            disease = info.get("Disease", cat.get("Disease", "")) if annotated else ""
            inherit = info.get("InheritanceMode", cat.get("InheritanceMode", "")) if annotated else ""
            normal_max = to_int(info.get("STR_NORMAL_MAX", cat.get("NormalMax"))) if annotated else None
            path_min = to_int(info.get("STR_PATHOLOGIC_MIN", cat.get("PathologicMin"))) if annotated else None
            ru = info.get("RU", vdata.get("RepeatUnit", ""))
            ref_size = info.get("REF", "")

            repcn = fmt.get("REPCN", ".")
            repci = fmt.get("REPCI", ".")
            cov = to_float(fmt.get("LC"))
            if cov is None:
                cov = cov_json
            counts = []
            if repcn and repcn != ".":
                counts = [to_int(x) for x in repcn.replace("|", "/").split("/")]
                counts = [c for c in counts if c is not None]
            max_rep = max(counts) if counts else None

            adsp = fmt.get("ADSP", ".")
            adfl = fmt.get("ADFL", ".")
            adir = fmt.get("ADIR", ".")

            # ── 評価可否 ──
            if cov is None or cov < NOT_COVERED_THRESHOLD or (max_rep is None and (cov or 0) < LOW_DEPTH_THRESHOLD):
                assess = "NOT_COVERED"
            elif cov < LOW_DEPTH_THRESHOLD:
                assess = "LOW_DEPTH"
            else:
                assess = "ASSESSABLE"

            # ── 判定 (Stranger の STR_STATUS を優先、無ければ再計算) ──
            status = info.get("STR_STATUS", "")
            is_disease_locus = bool(disease or path_min is not None)
            if not status and is_disease_locus:
                status = classify(max_rep, normal_max, path_min)
            if max_rep is None:
                status = "" if not is_disease_locus else "no_call"
            expanded = STATUS_LABEL.get(status, "")

            notes = []
            confidence = ""
            if not is_disease_locus:
                notes.append("構造補助バリアント(疾患閾値なし・判定対象外)")
            if assess == "NOT_COVERED":
                notes.append("深度不足で評価不能(WESでは非コード座位は通常未カバー)")
            elif assess == "LOW_DEPTH":
                notes.append(f"低深度({cov:.1f}x)のため参考値")

            if expanded:
                # 伸長アレルの支持リード
                idx = counts.index(max_rep) if counts else 0
                sp_list = [to_int(x) for x in adsp.split("/")] if adsp != "." else []
                fl_list = [to_int(x) for x in adfl.split("/")] if adfl != "." else []
                ir_list = [to_int(x) for x in adir.split("/")] if adir != "." else []
                sp = sp_list[idx] if idx < len(sp_list) and sp_list[idx] is not None else 0
                fl = fl_list[idx] if idx < len(fl_list) and fl_list[idx] is not None else 0
                ir = ir_list[idx] if idx < len(ir_list) and ir_list[idx] is not None else 0
                allele_bp = max_rep * max(len(ru), 1)
                if sp >= 2:
                    confidence = "HIGH"
                    notes.append(f"伸長アレルを跨ぐリード{sp}本で支持")
                elif sp == 1:
                    confidence = "MEDIUM"
                    notes.append("伸長アレルを跨ぐリードが1本のみ")
                else:
                    confidence = "LOW"
                    if allele_bp > read_len - 20:
                        notes.append(
                            f"伸長アレル({allele_bp}bp)がread長({read_len}bp)を超えspanning不可; "
                            f"flanking{fl}/in-repeat{ir}本からの推定で誤差大(REPCI={repci})")
                    else:
                        notes.append(
                            f"read長内({allele_bp}bp)なのにspanningリード0本(flanking{fl}/in-repeat{ir}); "
                            "アーティファクト疑い")
                if ru.upper() in GC_RICH_UNITS:
                    notes.append("GCリッチ/ポリアラニン座位: short-readでは偽伸長が多く確認検査(フラグメント解析/Sanger/long-read)必須")
                if assess != "ASSESSABLE":
                    confidence = "LOW"
                if inherit.upper().startswith("X") and sex_used == "male" and len(counts) > 1:
                    notes.append("男性X連鎖座位で二倍体コール: 性別設定を確認")
            elif status == "normal" and assess == "ASSESSABLE":
                confidence = "HIGH" if (to_int(adsp.split("/")[0]) or 0) >= 3 else "MEDIUM"

            rows.append([
                args.sample,
                f"{cols[0]}:{cols[1]}",
                locus_id,
                disease,
                status,
                ref_size,
                repcn,
                ru,
                "" if normal_max is None else normal_max,
                "" if path_min is None else path_min,
                inherit,
                expanded,
                "" if cov is None else f"{cov:.1f}",
                adsp, adfl, adir, repci,
                assess,
                confidence,
                sex_used,
                "; ".join(notes),
            ])

    if n_records == 0:
        print("[ERROR] Stranger VCF にレコードがありません", file=sys.stderr)
        sys.exit(1)

    # 伸長 → 前変異 → 正常 → 評価不能 → 判定対象外 の順に並べる
    order = {"EXPANDED": 0, "PREMUTATION": 1}
    def sort_key(r):
        if r[11] in order:
            return (order[r[11]], r[1])
        if r[4] == "normal":
            return (2, r[1])
        if r[4] in ("no_call",):
            return (3, r[1])
        return (4, r[1])
    rows.sort(key=sort_key)

    with open(args.out_tsv, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows:
            out.write("\t".join(str(x) for x in r) + "\n")

    disease_rows = [r for r in rows if r[3] or r[9] != ""]
    summary = {
        "sample": args.sample,
        "sex_used": sex_used,
        "sex_source": sex_info["source"],
        "read_length": read_len,
        "catalog": os.path.basename(args.catalog),
        "n_records": n_records,
        "n_disease_loci": len(disease_rows),
        "n_assessable": sum(1 for r in disease_rows if r[17] == "ASSESSABLE"),
        "n_low_depth": sum(1 for r in disease_rows if r[17] == "LOW_DEPTH"),
        "n_not_covered": sum(1 for r in disease_rows if r[17] == "NOT_COVERED"),
        "n_expanded": sum(1 for r in disease_rows if r[11] == "EXPANDED"),
        "n_premutation": sum(1 for r in disease_rows if r[11] == "PREMUTATION"),
        "n_normal": sum(1 for r in disease_rows if r[4] == "normal"),
        "flagged": [
            {"locus": r[2], "disease": r[3], "status": r[4], "repcn": r[6], "normal_max": r[8],
             "pathologic_min": r[9], "coverage": r[12], "spanning": r[13], "confidence": r[18], "note": r[20]}
            for r in disease_rows if r[11]
        ],
        "not_covered": sorted({r[2] for r in disease_rows if r[17] == "NOT_COVERED"}),
        "low_depth": sorted({r[2] for r in disease_rows if r[17] == "LOW_DEPTH"}),
    }

    # ── REViewer: 伸長/前変異かつ深度のある座位のみ描画 ──
    reviewer_out = []
    if args.reviewer_bin and args.realigned_bam and args.reference and args.reviewer_dir:
        os.makedirs(args.reviewer_dir, exist_ok=True)
        eh_vcf = args.eh_vcf
        tmp_vcf = None
        if not eh_vcf:
            tmp_vcf = os.path.join(args.reviewer_dir, "_eh_for_reviewer.vcf")
            with open_text(args.stranger_vcf) as fin, open(tmp_vcf, "w") as fout:
                fout.write(fin.read())
            eh_vcf = tmp_vcf
        targets = sorted({r[2] for r in disease_rows if r[11] and r[17] != "NOT_COVERED"})
        for locus in targets:
            prefix = os.path.join(args.reviewer_dir, f"{args.sample}_{locus}")
            cmd = [args.reviewer_bin, "--reads", args.realigned_bam, "--vcf", eh_vcf,
                   "--reference", args.reference, "--catalog", args.catalog,
                   "--locus", locus, "--output-prefix", prefix]
            try:
                res = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
                svg = f"{prefix}.{locus}.svg"
                if res.returncode == 0 and os.path.exists(svg):
                    reviewer_out.append(os.path.basename(svg))
                else:
                    print(f"[WARN] REViewer 失敗 ({locus}): {res.stderr[-300:]}", file=sys.stderr)
            except Exception as e:  # noqa: BLE001
                print(f"[WARN] REViewer 実行エラー ({locus}): {e}", file=sys.stderr)
        if tmp_vcf and os.path.exists(tmp_vcf):
            os.remove(tmp_vcf)
    summary["reviewer_svgs"] = reviewer_out

    with open(args.out_summary, "w") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print(f"[repeat_expansion_summary] {args.sample}: 疾患座位 {summary['n_disease_loci']} "
          f"(評価可 {summary['n_assessable']} / 低深度 {summary['n_low_depth']} / 未カバー {summary['n_not_covered']}), "
          f"伸長 {summary['n_expanded']} / 前変異 {summary['n_premutation']}, sex={sex_used}, REViewer {len(reviewer_out)} 枚")


if __name__ == "__main__":
    main()
