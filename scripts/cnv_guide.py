#!/usr/bin/env python3
"""
cnv_guide.py — "CNV解析の見方" ガイドタブを生成する。

複数のCNV出力(ensemble / CNVkit / 個別caller / 盲点)があり「結局どれを見ればよいか」
が分かりにくいため、(1) 見るべきファイルの順番、(2) Priority/補正フラグの意味、
(3) どのツールを信じるか、(4) やってはいけない読み方、(5) 直交確認の選び方を、
検体固有の件数付きで1枚にまとめる。

出力(<results_dir>/cnv/guide/):
  cnv_guide.html        — 教育タブ(indexからリンク)
And, if --xlsx given: "CNV_Guide" シートを追加。
"""
import argparse
import os
import sys
from collections import Counter


def _read_tsv(path):
    if not path or not os.path.exists(path):
        return [], []
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        rows = [ln.rstrip('\n').split('\t') for ln in f if ln.strip()]
    return header, rows


def _col(header, rows, name):
    if name not in header:
        return []
    i = header.index(name)
    return [r[i] if i < len(r) else '' for r in rows]


def collect(results_dir):
    ens = os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_final.tsv')
    cand = os.path.join(results_dir, 'cnv/ensemble/cnv_clinical_candidates.tsv')
    indet = os.path.join(results_dir, 'cnv/ensemble/cnv_indeterminate_orthogonal.tsv')
    bs = os.path.join(results_dir, 'cnv/blindspots/wes_blindspots.tsv')

    eh, er = _read_tsv(ens)
    pri = Counter(_col(eh, er, 'Priority'))
    mapflag = Counter(_col(eh, er, 'Mappability_flag'))
    _, cr = _read_tsv(cand)
    _, ir = _read_tsv(indet)
    _, br = _read_tsv(bs)

    return {
        'n_total': len(er),
        'P1': pri.get('P1_Pathogenic', 0),
        'P2': pri.get('P2_LikelyPathogenic', 0),
        'P3': pri.get('P3_VUS', 0),
        'P4': pri.get('P4_LikelyBenign', 0),
        'n_artifact': mapflag.get('low_mappability_artifact', 0),
        'n_candidates': len(cr),
        'n_indeterminate': len(ir),
        'n_blindspots': len(br),
        'has_ensemble': bool(er),
    }


# ガイド本文(検体固有の件数は {..} で後から埋め込み)
def build_sections(c):
    return [
        ("① まず見る順番（迷ったらこれ）", [
            (f"1. cnv_clinical_candidates.tsv", f"read-depthで確実な actionable候補。【本検体: {c['n_candidates']}件】ここに出たものが最優先で精査・報告検討。"),
            (f"2. cnv_indeterminate_orthogonal.tsv", f"疾患遺伝子を含むが低MAPQ等で評価不能なCNV。【本検体: {c['n_indeterminate']}件】→ MLPA/CMA等の直交検査へ。「陰性」ではなく「本法では判定不能」。"),
            (f"3. xlsx「CNV_Tier」シート", f"全CNVの最終Priority＋補正フラグ。【本検体: 計{c['n_total']}件 / P1={c['P1']} P2={c['P2']} P3={c['P3']} P4={c['P4']}】"),
            (f"4. xlsx「WES_BlindSpots」シート", f"そもそもWESで見えない遺伝子。【{c['n_blindspots']}遺伝子】該当遺伝子が疑われるなら別法必須。"),
        ]),
        ("② Priority の意味", [
            ("P1_Pathogenic", "病的。read-depthが確実なら即対応(ただし直交確認は推奨)。"),
            ("P2_LikelyPathogenic", "病的疑い。要精査＋直交確認。"),
            ("P3_VUS", "意義不明。Priority_Reason が INDETERMINATE なら『低MAPQで評価不能→直交確認要』の意味。"),
            ("P4_LikelyBenign", "良性/アーティファクト(低MAPQ偽欠失・深度否定・高頻度)。原則対応不要。"),
        ]),
        ("③ 補正フラグの読み方（Priority_Reason / Mappability_flag 列）", [
            (f"low_mappability_artifact (mean_MAPQ<10)", f"偽ホモ欠失。リードが反復/パラログ/ALT contigに多重マップしread-depthが0に落ちただけ。信用しない。【本検体: {c['n_artifact']}件】"),
            ("INDETERMINATE:...needs_orthogonal(MLPA/CMA)", "疾患遺伝子を含む低MAPQ域。WESでは判定不能→直交確認。"),
            ("EXCLUDE:depth_refutes_call", "深度がコールを否定(例: DUPだがmedian CR≈2=増加なし)。偽。"),
            ("Tier_C:single_caller_large", "単一callerの巨大CNV(WESのGC/segmentation波)。要直交確認、単独で病的判断しない。"),
        ]),
        ("④ どの出力/ツールを信じるか（重要）", [
            ("★正本 = ensemble (cnv_ensemble_final.tsv → CNV_Tier)", "5-caller統合＋集団頻度(gnomAD/ToMMo/DGV)＋ACMG(ClassifyCNV)＋低MAPQ/depth/性別補正済み。CNV判断はこれを見る。"),
            ("CNVkit単体 (sv_cnv_integrated, IGV .cnr)", "arm-level・補助用。巨大DEL/DUPはWESアーティファクトが多い→単独で病的判断しない。"),
            ("gCNV/ClinCNV/ExomeDepth/XHMM 個別VCF", "ensembleの構成部品。個別は偽陽性が多く、単独参照しない。"),
            ("★mappability補正版PoN使用時", "低MAPQ偽欠失をモデルレベルでも除去済み(GUIで選択時)。"),
        ]),
        ("⑤ やってはいけない読み方", [
            ("低MAPQ(MAPQ<10)のCN=0を『ホモ欠失』と読む", "✗ 反復/ALT多重マップの偽欠失。本検体では当初DEL 126/129件がこれだった。"),
            ("巨大な単一caller CNVを病的と即断", "✗ WESのarm-levelアーティファクト。直交確認まで保留。"),
            ("『CNVなし』を『正常』と解釈", "✗ WES盲点・低MAPQ除外域・パラログ/CNV多発/イントロン/リピート遺伝子は評価対象外。WES_BlindSpots参照。"),
            ("CNVkitの巨大CNVをそのまま採用", "✗ ensembleとClassifyCNV/集団頻度で再評価された CNV_Tier を正とする。"),
        ]),
        ("⑥ 直交確認(orthogonal)の選び方（size別）", [
            ("単一〜数エクソン", "MLPA / qPCR / ddPCR"),
            ("遺伝子全体〜複数遺伝子 (~0.1–1Mb)", "MLPA / CMA"),
            ("大型・染色体腕 (>5Mb) / 異数性", "CMA・SNP-array / low-pass GS"),
            ("正確なbreakpoint", "short-read WGS / breakpoint PCR / long-read"),
        ]),
    ]


def write_html(path, sample, c):
    secs = build_sections(c)
    body = []
    for title, items in secs:
        rows = "\n".join(
            f"<tr><td style='white-space:nowrap'><b>{k}</b></td><td>{v}</td></tr>"
            for k, v in items)
        body.append(f"<h2>{title}</h2><table>{rows}</table>")
    html = f"""<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">
<title>CNV解析の見方 — {sample}</title>
<style>
body{{font-family:sans-serif;margin:24px;color:#222;line-height:1.6;max-width:1000px}}
h1{{font-size:20px}} h2{{font-size:15px;margin-top:22px;border-left:5px solid #1abc9c;padding-left:8px}}
table{{border-collapse:collapse;width:100%;font-size:13px;margin-top:6px}}
td{{border:1px solid #ccc;padding:6px 8px;vertical-align:top}}
td:first-child{{background:#f3f9f7;width:34%}}
.tldr{{background:#eafaf1;border:1px solid #1abc9c;padding:12px 16px;border-radius:6px}}
.warn{{background:#fdecea;border:1px solid #e74c3c;padding:10px 14px;border-radius:6px;margin-top:10px}}
</style></head><body>
<p><a href="../../index.html">&#8592; Index</a></p>
<h1>CNV解析の見方ガイド — {sample}</h1>
<div class="tldr">
<b>結論：CNV判断は ensemble (cnv_ensemble_final.tsv → xlsx「CNV_Tier」) を正本として見る。</b><br>
まず <b>cnv_clinical_candidates.tsv</b>(actionable候補 {c['n_candidates']}件) と
<b>cnv_indeterminate_orthogonal.tsv</b>(疾患遺伝子・直交確認要 {c['n_indeterminate']}件) を確認。
CNVkit単体の巨大CNVや低MAPQのCN=0欠失は<b>単独で病的判断しない</b>。
</div>
<div class="warn">
本検体の要点: 当初「病的」とされたCNVの多く(DEL 126/129件)は<b>低MAPQ偽欠失</b>で、補正後
P1={c['P1']}/P2={c['P2']}。SYNGAP1/HNF1B/SMARCB1等は『良性』ではなく<b>『WESでは評価不能→直交確認要』</b>として
cnv_indeterminate_orthogonal.tsv に分離済み。
</div>
{''.join(body)}
<p><small>生成: cnv_guide.py。
関連タブ: WES_BlindSpots(評価不能遺伝子), cnv/blindspots/wes_blindspots.html</small></p>
</body></html>"""
    with open(path, 'w') as f:
        f.write(html)
    print(f"cnv_guide.html → {path}")


def add_xlsx_sheet(xlsx_path, sample, c):
    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill, Alignment
    except ImportError:
        print("  openpyxl unavailable — skip xlsx sheet", file=sys.stderr)
        return
    wb = openpyxl.load_workbook(xlsx_path)
    name = "CNV_Guide"
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    ws.append(["CNV解析の見方ガイド — 結局どれを見ればよいか"])
    ws.append([f"結論: 正本 = ensemble (cnv_ensemble_final.tsv → CNV_Tier シート)。"
               f"まず candidates({c['n_candidates']}件) と indeterminate/直交確認要({c['n_indeterminate']}件)。"])
    ws.append([f"本検体: 計{c['n_total']}件 P1={c['P1']} P2={c['P2']} P3={c['P3']} P4={c['P4']} / "
               f"低MAPQ偽欠失={c['n_artifact']} / WES盲点遺伝子={c['n_blindspots']}"])
    ws.append([])
    for title, items in build_sections(c):
        ws.append([title])
        ws.cell(row=ws.max_row, column=1).font = Font(bold=True, color="148F77")
        for k, v in items:
            ws.append([k, v])
        ws.append([])
    ws["A1"].font = Font(bold=True, size=13, color="148F77")
    ws.column_dimensions['A'].width = 42
    ws.column_dimensions['B'].width = 95
    for row in ws.iter_rows():
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical='top')
    # place right after CNV_Tier if present
    try:
        pos = wb.sheetnames.index("CNV_Tier") + 1
        wb.move_sheet(name, offset=-(len(wb.sheetnames) - 1 - pos))
    except (ValueError, Exception):
        pass
    wb.save(xlsx_path)
    print(f"  xlsx sheet '{name}' added → {xlsx_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir")
    ap.add_argument("sample")
    ap.add_argument("--xlsx", default="")
    args = ap.parse_args()
    outdir = os.path.join(args.results_dir, "cnv", "guide")
    os.makedirs(outdir, exist_ok=True)
    c = collect(args.results_dir)
    if not c['has_ensemble']:
        print("  cnv_ensemble_final.tsv not found — guide uses zero counts", file=sys.stderr)
    write_html(os.path.join(outdir, "cnv_guide.html"), args.sample, c)
    if args.xlsx and os.path.exists(args.xlsx):
        add_xlsx_sheet(args.xlsx, args.sample, c)
    print(f"CNV guide: total={c['n_total']} P1={c['P1']} P2={c['P2']} cand={c['n_candidates']} indet={c['n_indeterminate']}")


if __name__ == "__main__":
    main()
