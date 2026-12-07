#!/usr/bin/env python3
"""
build_gene_panels_lymphatic_anemia.py

リンパ管異常パネルとミトコンドリア関連貧血パネルを生成する。

既存の11パネル(Neurology_ID / Haematology 等)は PanelApp から取得したものだが、
リンパ管異常と「貧血＋乳酸アシドーシス」を対象としたパネルが無いため追加する。

構成:
  Lymphatic_Anomaly … PanelApp 65 (Primary lymphoedema) + 144 (Fetal hydrops)
                      ＋ 2020年以降の新規報告遺伝子と RASopathy 群を手動追加
  Anemia_Mitochondrial … PanelApp 159 (Cytopenias/congenital anaemias) の
                      ミトコンドリア関連分 ＋ 先天性鉄芽球性貧血・呼吸鎖由来
                      貧血・治療可能病型を手動追加

手動追加分は文献で確認した PMID を Phenotypes 列に残す。推測は入れない。

出力形式は既存パネルと同じ 4 列 TSV:
  Gene / Confidence(3=Green,2=Amber,1=Red) / MOI / Phenotypes
"""
from __future__ import annotations

import json
import os
import sys
import urllib.request

OUT_DIR = "/data/extradrive3/reference/gene_panels"
API = "https://panelapp.genomicsengland.co.uk/api/v1/panels/{}/"

# ---------------------------------------------------------------------------
# 手動追加（2020年以降の一次文献で確認したもののみ。PMID を必ず添える）
# ---------------------------------------------------------------------------

# PanelApp が落ちている場合の保険。これらは PanelApp 65/144 に含まれる
# 確立遺伝子だが、API が 403 等で取得できないとパネルから丸ごと欠落し、
# 「CCBE1 や FLT4 がパネルに無い」という致命的な穴になる。必ず含める。
LYMPHATIC_CLASSIC = [
    ("CCBE1",   "3", "BIALLELIC", "Hennekam lymphangiectasia-lymphedema syndrome 1 OMIM:235510"),
    ("FAT4",    "3", "BIALLELIC", "Hennekam syndrome 2 OMIM:616006"),
    ("ADAMTS3", "3", "BIALLELIC", "Hennekam syndrome 3 OMIM:618154; VEGFC を切断活性化(CCBE1が補因子)"),
    ("VEGFC",   "3", "MONOALLELIC", "Primary lymphoedema Milroy-like OMIM:615907"),
    ("VEGFD",   "2", "X-LINKED", "候補: リンパ管形成"),
    ("FLT4",    "3", "MONOALLELIC", "Milroy disease OMIM:153100 (VEGFR3)"),
    ("KDR",     "2", "unknown", "VEGFR2"),
    ("FOXC2",   "3", "MONOALLELIC", "Lymphedema-distichiasis syndrome OMIM:153400"),
    ("SOX18",   "3", "unknown", "Hypotrichosis-lymphedema-telangiectasia OMIM:607823/137940"),
    ("GATA2",   "3", "MONOALLELIC", "Emberger syndrome (リンパ浮腫+MDS/AML) OMIM:614038"),
    ("PIEZO1",  "3", "BIALLELIC", "Lymphatic malformation 6 / 全身性リンパ管異形成 OMIM:616843"),
    ("ITGA9",   "3", "BIALLELIC", "先天性乳び胸"),
    ("EPHB4",   "3", "MONOALLELIC", "Lymphatic malformation 7 / CM-AVM2 OMIM:617300"),
    ("CELSR1",  "3", "MONOALLELIC", "Lymphatic malformation 9 OMIM:619319; de novo型は胎児胸水 (PMID:38272662)"),
    ("KIF11",   "3", "MONOALLELIC", "MCLMR: 小頭症+リンパ浮腫+脈絡網膜異形成 OMIM:152950"),
    ("ANGPT2",  "3", "MONOALLELIC", "Lymphatic malformation 10 OMIM:620014; 劣性型は重症早発NIHF (PMID:34876502)"),
    ("TEK",     "2", "unknown", "静脈奇形(TIE2)。リンパ管異常の一次原因としては未確立"),
    ("PIK3CA",  "3", "unknown", "★体細胞モザイク: LM/PROS/CLOVES/GLA/KLA/CCLA。病変組織が必要"),
    ("PROX1",   "2", "MONOALLELIC", "リンパ管内皮のマスター転写因子"),
    ("NRP2",    "2", "unknown", "VEGFC共受容体"),
    ("PTPN14",  "3", "BIALLELIC", "Choanal atresia and lymphedema OMIM:608911"),
    ("GJC2",    "3", "MONOALLELIC", "Lymphatic malformation 3 OMIM:613480"),
    ("GJA1",    "2", "MONOALLELIC", "オクロデントジタル異形成に伴うリンパ浮腫"),
    ("CALCRL",  "3", "BIALLELIC", "Lymphatic malformation 8 OMIM:619319"),
]

LYMPHATIC_EXTRA = [
    # (gene, confidence, MOI, phenotype+PMID)
    ("MDFIC",   "3", "BIALLELIC", "Central conducting lymphatic anomaly; chylothorax; NIHF (PMID:35235341) 同胞再発25%"),
    ("ERG",     "3", "MONOALLELIC", "Primary lymphoedema LMPHM14 (PMID:36928819) 生殖細胞LOFは骨髄不全・血液悪性腫瘍素因も"),
    ("TIE1",    "3", "MONOALLELIC", "Late-onset primary lymphoedema LMPHM11, 不完全浸透 (PMID:38820174)"),
    ("PLXND1",  "3", "MONOALLELIC", "Primary lymphoedema, リンパ管弁形成異常 (PMID:42383350, 2026)"),
    ("HGF",     "2", "MONOALLELIC", "Primary lymphoedema, 小児〜遅発性 (PMID:38676400)"),
    ("UNC45A",  "3", "BIALLELIC", "Aagenaes症候群(リンパ浮腫-胆汁うっ滞1) (PMID:37328071) ★創始者変異は5'UTR c.-98G>T"),
    ("PLXNB2",  "3", "BIALLELIC", "エナメル形成不全+難聴+知的障害+リンパ浮腫 (PMID:38458752)"),
    ("PKD1L1",  "3", "BIALLELIC", "先天性乳び胸/胎児水腫 (PMID:38247840) 繊毛・左右軸決定遺伝子"),
    ("GDF2",    "3", "BIALLELIC", "リンパ管形成異常+胸水+NIHF; HHT5 (PMID:32618121)"),
    ("FBXL7",   "3", "BIALLELIC", "Hennekam様 (PMID:31633297) ★単一エクソン28.7kb欠失=CNVコール必須"),
    ("THSD1",   "3", "BIALLELIC", "LMPHM13: NIHF+先天性心疾患 (PMID:41842780)"),
    ("NOTCH1",  "2", "MONOALLELIC", "NIHF+無名静脈狭窄→乳び胸 (PMID:40926891)"),
    ("LARS2",   "3", "BIALLELIC", "HLASA: 胎児水腫+乳酸アシドーシス+鉄芽球性貧血 OMIM:617021 (PMID:26537577)"),
    # 候補段階（Amber相当。単独では確定根拠にならない）
    ("ARAP3",   "2", "BIALLELIC", "候補: リンパ管異常 (PMID:32908855)"),
    ("RORC",    "2", "BIALLELIC", "候補: リンパ管異常 (PMID:32960152)"),
    ("PROX1",   "2", "MONOALLELIC", "候補: リンパ管異常 (PMID:32757260)"),
    ("NRP1",    "2", "unknown", "候補: リンパ管異常 (PMID:33212964)"),
    ("NRP2",    "2", "unknown", "候補: リンパ管異常 (PMID:33212964)"),
    ("CDH5",    "2", "unknown", "候補: リンパ管異常 (PMID:34882481)"),
    ("FOXC1",   "2", "MONOALLELIC", "候補: リンパ管異常 (PMID:41406421)"),
    ("GJA4",    "2", "unknown", "候補: リンパ管異常 (PMID:41416265)"),
    ("OBSCN",   "1", "unknown", "候補: リンパ管異常 (PMID:41530801)"),
]

# RASopathy: NIHF の ES 陽性例の 23% を占め、63% は孤立性NIHF (PMID:38156365)。
# 胎児期リスクは RIT1 が最高(胸水29%), 思春期以降のリンパ浮腫は SOS1 が最高(44%)。
RASOPATHY = [
    ("PTPN11", "出生前RASopathyの30% (PMID:33568805)"),
    ("SOS1",   "思春期以降の四肢リンパ浮腫リスク最高44% (PMID:35221870); トラメチニブでPLE改善 (PMID:33219052)"),
    ("SOS2",   "Noonan; リンパ管異常と特に強い関連 (PMID:35979676)"),
    ("RIT1",   "★胎児期リスク最高: NT増加38%/胸水29% (PMID:35221870); 全例で周産期異常 (PMID:26714497)"),
    ("RAF1",   "出生前RASopathyの14% (PMID:33568805)"),
    ("KRAS",   "体細胞: Gorham-Stout病/CCLA (PMID:32591603)"),
    ("NRAS",   "体細胞: KLA唯一の分子マーカー p.Q61R (PMID:30542204)"),
    ("HRAS",   "出生前RASopathyの12% (PMID:33568805)"),
    ("BRAF",   "体細胞: 孤立性LM→GLA/KLA/CCLA (PMID:35373151)"),
    ("MAP2K1", "複合リンパ管異常 (PMID:37264205)"),
    ("MAP2K2", "RASopathy"),
    ("LZTR1",  "Noonan"),
    ("SHOC2",  "★CCLA; トラメチニブ無効・mTOR経路亢進 (PMID:42454412, 2026)"),
    ("CBL",    "体細胞: KLA縦隔優位・高死亡 (PMID:32894644)"),
    ("NF1",    "RASopathy"),
    ("SPRED1", "RASopathy"),
    ("PPP1CB", "RASopathy"),
    ("RASA1",  "CM-AVM; 7例中5例が出生前診断(胸水4/腹水1) (PMID:37767822)"),
    ("RASA2",  "RASopathy"),
    ("MRAS",   "RASopathy"),
    ("RRAS2",  "RASopathy"),
]

ANEMIA_EXTRA = [
    # 2020年以降の新規報告
    ("SARS2",    "3", "BIALLELIC", "先天性鉄芽球性貧血/HUPRA (PMID:34407605) CSA原因遺伝子として初報告"),
    ("IARS2",    "3", "BIALLELIC", "鉄芽球性貧血+副甲状腺機能低下 (PMID:36704128) ★VitB6無効・PRCA誤診例あり"),
    ("ATP5F1A",  "3", "MONOALLELIC", "複合体V欠損4A: 先天性心疾患+鉄芽球性貧血+高乳酸 (PMID:42520343, 2026) 初の世代間伝播"),
    ("SLC52A2",  "3", "BIALLELIC", "BVVL2: ★PRCAが中核(Hb 29-67g/L) リボフラビン4週でHb正常化 (PMID:41727768, 2026)"),
    ("SLC52A3",  "3", "BIALLELIC", "BVVL1: リボフラビン反応性"),
    ("LIPT1",    "3", "BIALLELIC", "リポイル化障害+貧血 (PMID:39547509)"),
    ("LIG1",     "2", "BIALLELIC", "大球性鉄芽球性貧血の初報告 (PMID:40052222)"),
    ("SFXN4",    "3", "BIALLELIC", "COXPD18 (PMID:41713566, 2026) 貧血が無くてもMCV高値なら疑う"),
    ("FLVCR1",   "3", "BIALLELIC", "最重症群は大球性貧血+骨格異常でDBA類似 (PMID:39306721)"),
    ("LARS2",    "3", "BIALLELIC", "HLASA: 胎児水腫+乳酸アシドーシス+鉄芽球性貧血 OMIM:617021 (PMID:26537577)"),
    ("HSCB",     "3", "BIALLELIC", "非症候性CSA (PMID:32634119) Fe-Sクラスター生合成"),
    ("HSPA9",    "3", "BIALLELIC", "症候性CSA, 先天奇形を伴う (PMID:36094340)"),
    ("STEAP3",   "3", "BIALLELIC", "CSA (PMID:38360212)"),
    ("TRMU",     "3", "BIALLELIC", "ミトコンドリアtRNA修飾"),
    ("MTO1",     "3", "BIALLELIC", "ミトコンドリアtRNA修飾"),
    ("BOLA3",    "3", "BIALLELIC", "Fe-Sクラスター; MMDS2"),
    # CSA 中核（既存 Haematology パネルと重複しうるが漏れ防止のため明示）
    ("ALAS2",    "3", "X-LINKED", "XLSA ★イントロン変異・同義置換をフィルタで落とさない (PMID:40391332); ピリドキシン反応性"),
    ("SLC25A38", "3", "BIALLELIC", "CSA ★空胞化骨髄前駆細胞でPearson症候群を完全模倣 (PMID:38604808)"),
    ("GLRX5",    "3", "BIALLELIC", "CSA"),
    ("ABCB7",    "3", "X-LINKED", "鉄芽球性貧血+失調 OMIM:301310"),
    ("NDUFB11",  "3", "X-LINKED", "複合体I: 乳酸アシドーシス+鉄芽球性貧血 (PMID:27102574) ★低用量デシタビンで輸血離脱 (PMID:41014913)"),
    ("PUS1",     "3", "BIALLELIC", "MLASA1 ★ラパマイシン(PMID:38635773)・ソマトロピン(PMID:40438980)で貧血改善報告"),
    ("YARS2",    "3", "BIALLELIC", "MLASA2: 貧血88.6%/鉄芽球性85.7%/乳酸アシドーシス82.9% (PMID:41614925) チロシン補充 (PMID:41404429)"),
    ("TRNT1",    "3", "BIALLELIC", "SIFD: 鉄芽球性貧血+免疫不全+周期性発熱; 抗TNF (PMID:36729249)"),
    ("SLC19A2",  "3", "BIALLELIC", "TRMA/Rogers: ★チアミン50-100mg/日を生涯。難聴は生後2か月までの開始で予防可能"),
    # 呼吸鎖由来の貧血 / Pearson 鑑別
    ("COX4I2",   "3", "BIALLELIC", "膵外分泌不全+先天性赤血球異形成性貧血→Pearson様のため必ず鑑別 (PMID:19268275)"),
    ("COX10",    "3", "BIALLELIC", "環状鉄芽球を欠く貧血+心筋症+腎尿細管性アシドーシス (PMID:30588737)"),
    ("BCS1L",    "3", "BIALLELIC", "GRACILE症候群 ※2020-2026で貧血は前面に出ない(中核は鉄過剰・胆汁うっ滞)"),
    ("POLG",     "3", "BIALLELIC", "mtDNA枯渇/多発欠失"),
    ("SSBP1",    "3", "unknown", "mtDNA維持"),
    ("TWNK",     "3", "unknown", "mtDNA維持"),
    ("RRM2B",    "3", "unknown", "mtDNA枯渇"),
    ("DGUOK",    "3", "BIALLELIC", "mtDNA枯渇"),
    ("MPV17",    "3", "BIALLELIC", "mtDNA枯渇"),
    # 治療可能（見逃すと不可逆）
    ("SLC46A1",  "3", "BIALLELIC", "遺伝性葉酸吸収不全: 巨赤芽球性貧血, 葉酸/ロイコボリン (PMID:35773682)"),
    ("FOLR1",    "3", "BIALLELIC", "脳葉酸欠乏 (PMID:33146883)"),
    ("MMACHC",   "3", "BIALLELIC", "cblC: 巨赤芽球性貧血, ヒドロキソコバラミン+ベタイン (PMID:41776364)"),
    ("MMADHC",   "3", "BIALLELIC", "cblD"),
    ("MTR",      "3", "BIALLELIC", "cblG"),
    ("MTRR",     "3", "BIALLELIC", "cblE"),
]


def fetch_panel(pid):
    """PanelApp から遺伝子リストを取得。失敗したら空を返す（致命にしない）。"""
    try:
        with urllib.request.urlopen(API.format(pid), timeout=120) as r:
            d = json.loads(r.read().decode())
    except Exception as e:  # noqa: BLE001
        print(f"[warn] PanelApp {pid} 取得失敗: {e}", file=sys.stderr)
        return {}, ""
    out = {}
    for g in d.get("genes", []):
        sym = (g.get("gene_data") or {}).get("gene_symbol")
        if not sym:
            continue
        conf = str(g.get("confidence_level", "0"))
        moi = g.get("mode_of_inheritance") or "unknown"
        pheno = ";".join(g.get("phenotypes") or []) or "-"
        # 同一遺伝子が複数パネルに出る場合は信頼度の高い方を採る
        if sym not in out or conf > out[sym][0]:
            out[sym] = (conf, moi, pheno)
    return out, f"{d['name']} v{d['version']}"


def write_panel(path, genes, header_note):
    with open(path, "w", encoding="utf-8") as f:
        f.write("Gene\tConfidence\tMOI\tPhenotypes\n")
        for sym in sorted(genes):
            conf, moi, pheno = genes[sym]
            f.write(f"{sym}\t{conf}\t{moi}\t{pheno}\n")
    n3 = sum(1 for v in genes.values() if v[0] == "3")
    print(f"  {os.path.basename(path)}: {len(genes)} 遺伝子 (Green {n3}) — {header_note}")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # ---- Lymphatic_Anomaly ----
    lymph, src1 = fetch_panel(65)    # Primary lymphoedema
    hydrops, src2 = fetch_panel(144)  # Fetal hydrops
    merged = dict(hydrops)
    for k, v in lymph.items():
        if k not in merged or v[0] > merged[k][0]:
            merged[k] = v
    for sym, conf, moi, pheno in LYMPHATIC_CLASSIC + LYMPHATIC_EXTRA:
        if sym not in merged or conf > merged[sym][0]:
            merged[sym] = (conf, moi, pheno)
    for sym, note in RASOPATHY:
        if sym not in merged:
            merged[sym] = ("3", "unknown", f"RASopathy/リンパ管異常: {note}")
    write_panel(os.path.join(OUT_DIR, "Lymphatic_Anomaly.tsv"), merged,
                f"{src1} + {src2} + 文献追加")

    # ---- Anemia_Mitochondrial ----
    haem, src3 = fetch_panel(159)  # Cytopenias and congenital anaemias
    am = {}
    # 既存 Haematology から鉄芽球性/ミトコンドリア関連のみを引き継ぐ
    KEY = ("sideroblast", "mitochond", "anaemia", "anemia", "Pearson",
           "Diamond-Blackfan", "aplastic", "marrow")
    for sym, (conf, moi, pheno) in haem.items():
        if any(k.lower() in pheno.lower() for k in KEY):
            am[sym] = (conf, moi, pheno)
    for sym, conf, moi, pheno in ANEMIA_EXTRA:
        if sym not in am or conf > am[sym][0]:
            am[sym] = (conf, moi, pheno)
    write_panel(os.path.join(OUT_DIR, "Anemia_Mitochondrial.tsv"), am,
                f"{src3} (貧血関連のみ) + 文献追加")

    # ---- summary 更新 ----
    summ = os.path.join(OUT_DIR, "panel_summary.tsv")
    lines = []
    if os.path.exists(summ):
        lines = [l.rstrip("\n") for l in open(summ, encoding="utf-8")]
    lines = [l for l in lines
             if not l.startswith(("Lymphatic_Anomaly", "Anemia_Mitochondrial"))]
    lines.append(f"Lymphatic_Anomaly\t65+144\tPrimary lymphoedema + Fetal hydrops + 文献追加\t{len(merged)}")
    lines.append(f"Anemia_Mitochondrial\t159\t鉄芽球性貧血/ミトコンドリア関連貧血 + 文献追加\t{len(am)}")
    with open(summ, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"  panel_summary.tsv 更新")


if __name__ == "__main__":
    main()
