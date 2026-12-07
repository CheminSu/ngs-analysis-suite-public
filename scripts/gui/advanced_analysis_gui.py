#!/usr/bin/env python3
"""
advanced_analysis_gui.py — Advanced Analysis: Age / Tissue / Isoform-aware Variant Annotation (PyQt5)
=====================================================================================================

「LoF だから PVS1」だけでは粗すぎる場面を補う独立レイヤー。
既存 singleton_v2 の結果ディレクトリを指定すると、優先変異 (統合レポートの
Tier/Ranking/AD/AR/XL/ClinVar/HGMD/SpliceAI/Exomiser) を

  Variant → MANE Select/Plus Clinical → 全 isoform → 疾患関連組織 →
  tissue-specific transcript expression → exon PSI → developmental-stage expression
  (fetal/neonatal/infant/child/adolescent/adult) → disease onset 整合 → relevance score

で再評価し、<results>/dev_transcriptome/ に xlsx / tsv / json / md を出力する。

タブ:  ① 入力・実行   ② 説明   ③ 出力
"""
import sys
import os
import glob
import json
import csv
import subprocess

from PyQt5.QtWidgets import (
    QApplication, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout, QLabel, QLineEdit,
    QPushButton, QPlainTextEdit, QFileDialog, QMessageBox, QGroupBox, QTabWidget,
    QComboBox, QCheckBox, QSpinBox, QTextBrowser, QTableWidget, QTableWidgetItem,
    QScrollArea, QRadioButton, QButtonGroup, QHeaderView
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QFontDatabase

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS_DIR = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(SCRIPTS_DIR, 'dev_transcriptome'))
try:
    import resources as DEVRES
except Exception:  # noqa: BLE001
    DEVRES = None

PYTHON = os.environ.get('NGS_PYTHON', '/home/user/miniconda3/envs/wes/bin/python')
ANNOTATE = os.path.join(SCRIPTS_DIR, 'dev_transcriptome', 'dev_aware_annotate.py')
BUILD = os.path.join(SCRIPTS_DIR, 'dev_transcriptome', 'build_dev_resources.py')

C = {
    'bg': '#f5f6fa', 'card': '#ffffff', 'edge': '#d0d4dc', 'text': '#2c3e50', 'dim': '#7f8c9a',
    'accent': '#6c3483', 'accent_hi': '#8e44ad', 'green': '#1e8449', 'green_hi': '#27ae60',
    'log_bg': '#1e1e2e', 'log_fg': '#e0e0e0',
}

STAGE_CHOICES = [('未指定 (中立 0.5)', ''), ('胎児 (fetal / 出生前)', 'fetal'), ('新生児 (neonatal, <28日 / 先天性)', 'neonatal'),
                 ('乳児 (infant, <1歳)', 'infant'), ('小児 (child, 1–12歳)', 'child'),
                 ('思春期 (adolescent, 13–19歳)', 'adolescent'), ('成人 (adult)', 'adult')]


def pick_jp_font():
    fams = set(QFontDatabase().families())
    for c in ['Noto Sans CJK JP', 'Noto Sans JP', 'BIZ UDPGothic', 'IPAexGothic', 'IPAGothic',
              'VL PGothic', 'TakaoPGothic']:
        if c in fams:
            return c
    return 'Sans Serif'


def detect_inputs(results_dir):
    r = results_dir.rstrip('/')
    info = {'sample': '', 'sex': '', 'hpo': '', 'vep': '', 'report': '', 'clinical_sheet': ''}
    ss = sorted(glob.glob(f'{r}/config/samplesheet*.csv'))
    if ss:
        try:
            with open(ss[-1]) as fh:
                rows = list(csv.DictReader(fh))
            if rows:
                info['sample'] = rows[0].get('sample', '')
                info['sex'] = rows[0].get('sex', '')
                info['hpo'] = rows[0].get('hpo_terms', '')
        except Exception:  # noqa: BLE001
            pass
    for cand in (f'{r}/annotation/vep/joint_dv_vep.vcf.gz', f'{r}/annotation/vep/joint_gatk_vep.vcf.gz'):
        if os.path.exists(cand):
            info['vep'] = cand
            break
    reps = [p for p in sorted(glob.glob(f'{r}/integrated_report/*integrated_clinical_report.xlsx'))
            if not os.path.basename(p).startswith('integrated_clinical_report')]
    info['report'] = reps[-1] if reps else (glob.glob(f'{r}/integrated_report/integrated_clinical_report.xlsx') or [''])[0]
    info['clinical_sheet'] = (sorted(glob.glob(f'{r}/excel/*Clinical_sheet.xlsx')) or [''])[0]
    if not info['sample']:
        info['sample'] = os.path.basename(r)
    return info


def context_path(results_dir):
    return os.path.join(results_dir.rstrip('/'), 'dev_transcriptome', 'patient_context.json')


def load_context(results_dir):
    p = context_path(results_dir)
    if os.path.exists(p):
        try:
            with open(p) as fh:
                return json.load(fh)
        except Exception:  # noqa: BLE001
            return {}
    return {}


def save_context(results_dir, ctx):
    p = context_path(results_dir)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p + '.tmp', 'w') as fh:
        json.dump(ctx, fh, ensure_ascii=False, indent=2)
    os.replace(p + '.tmp', p)
    return p


class RunThread(QThread):
    log = pyqtSignal(str)
    done = pyqtSignal(int)

    def __init__(self, cmd, cwd=None):
        super().__init__()
        self.cmd = cmd
        self.cwd = cwd

    def run(self):
        self.log.emit('$ ' + ' '.join(self.cmd))
        try:
            p = subprocess.Popen(self.cmd, cwd=self.cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 text=True, bufsize=1)
        except FileNotFoundError as e:
            self.log.emit(f'起動失敗: {e}')
            self.done.emit(127)
            return
        for line in p.stdout:
            self.log.emit(line.rstrip('\n'))
        self.done.emit(p.wait())


EXPLAIN_HTML = """
<h2 style="color:#6c3483">Advanced Analysis — Age / Tissue / Isoform-aware Variant Annotation</h2>
<p><b>目的:</b> 「この variant は病的か？」ではなく
<b>「この患者の、この組織の、この発達時期に、この variant が実際に機能的影響を与えるか？」</b>
を評価する独立レイヤーを、既存の病原性判定 (ACMG / Exomiser / RankVar / Clinical sheet) の上に重ねる。
ClinGen の splicing recommendation が示すとおり、MANE Select という単一 reference transcript だけでは
疾患生物学の複雑性を表現しきれない。特に小児・新生児疾患では <b>成人 GTEx だけでは足りず</b>、
胎児 → 新生児 → 乳児 → 小児 → 成人 の developmental transcriptome を持たせる必要がある。</p>

<h3>解析フロー</h3>
<pre style="background:#f4f1f8;padding:8px;border-radius:6px">
Variant
  ↓ MANE Select / MANE Plus Clinical (VEP 115 + MANE v1.5)
  ↓ 全 isoform への annotation (APPRIS principal / TRIFID / canonical / 全 transcript の consequence・exon・NMD)
  ↓ 疾患関連組織を決定 (患者 HPO → HPO 上位臓器系 → brain / heart / liver / kidney / muscle …; 手動上書き可)
  ↓ tissue-specific transcript expression (GTEx v8: 遺伝子 TPM・transcript TPM・isoform fraction)
  ↓ exon PSI (変異 exon を含む transcript の ΣTPM / 遺伝子 ΣTPM; BrainSpan は exon RPKM / gene RPKM)
  ↓ developmental-stage expression (evodevo 7 臓器 4wpc→senior, BrainSpan 8pcw→40y)
  ↓ fetal / neonatal / infant / child / adolescent / adult
  ↓ disease onset との整合性 (HPO phenotype.hpoa の疾患 onset vs 患者発症時期, Exomiser phenotype score)
  ↓ 最終 variant interpretation の補助: relevance score と整合性ラベル
</pre>

<h3>データレイヤー (Variant DB に別レイヤーとして保持)</h3>
<table border="1" cellpadding="4" cellspacing="0" style="border-collapse:collapse">
<tr style="background:#e8daef"><th>層</th><th>内容</th><th>データ源</th></tr>
<tr><td>GENE</td><td>MANE Select / MANE Plus Clinical / APPRIS principal / alternative isoforms</td><td>MANE v1.5, APPRIS (+TRIFID), GENCODE v44</td></tr>
<tr><td>VARIANT</td><td>transcript ごとの consequence, exon number, coding / NMD status, splice consequence</td><td>VEP 115 CSQ + GENCODE v44 構造 (最終 exon・≤50nt 規則)</td></tr>
<tr><td>TISSUE</td><td>brain / heart / liver / kidney / muscle / testis / ovary / lung / skin / blood-immune / GI / …</td><td>HPO 臓器系 → 組織群マッピング</td></tr>
<tr><td>DEVELOPMENT</td><td>fetal / neonatal / infant / child / adolescent / adult</td><td>evodevo (Cardoso-Moreira 2019 Nature), BrainSpan</td></tr>
<tr><td>EXPRESSION</td><td>gene TPM, transcript TPM, exon PSI, isoform proportion</td><td>GTEx v8 (RNASeQC gene / RSEM transcript), BrainSpan exon RPKM, HPA consensus (VEP dbNSFP)</td></tr>
<tr><td>PHENOTYPE</td><td>affected tissue, age at onset, HPO</td><td>samplesheet HPO, GUI 指定 onset, phenotype.hpoa, Exomiser</td></tr>
</table>

<h3>スコア</h3>
<p style="font-family:monospace;background:#f4f1f8;padding:6px">Score = V(variant) × G(gene–disease) × T(tissue expression) × D(developmental expression) × I(isoform usage / exon PSI) × P(phenotype: onset match + Exomiser)</p>
<ul>
<li><b>V</b>: LoF = 1.0 (NMD 回避なら 0.7) / missense = max(REVEL, AlphaMissense, CADD/40) / splice = max(SpliceAI, 0.3) / その他 = max(SpliceAI, 0.1); ClinVar P/LP ≥0.9, B/LB ≤0.1, conflicting は中立; gnomAD AF &gt;5% ×0.05, &gt;1% ×0.3, &gt;0.1% ×0.7 (希少疾患の頻度ゲート)</li>
<li><b>G</b>: GenCC definitive/strong・既知疾患遺伝子 1.0 / OMIM 0.9 / moderate 0.7 / limited 0.4 / 関連なし 0.2</li>
<li><b>T</b>: 疾患関連組織の GTEx 遺伝子 TPM を log スケール (TPM 10 → 1.0, 1 → 0.29, 0.1 → 0.05)</li>
<li><b>D</b>: 関連臓器で「患者発症時期の発現 / 全時期最大」。発症時期に ≥5 RPKM なら ≥0.7、&lt;0.5 RPKM なら ≤0.2。該当時期のサンプルが無い場合は最も近い時期で代用し rationale に明記</li>
<li><b>I</b>: 脳関連なら BrainSpan の発症時期 exon PSI、なければ GTEx 関連組織の exon PSI proxy、なければ primary transcript の isoform fraction</li>
<li><b>P</b>: onset_match = 1 − |患者 stage − 疾患 stage| / 5、Exomiser Pheno_Score、<b>RankVar</b> (reanalysis/rankvar/rank_var.tsv の遺伝子 rank r → 1/(1+ln r)) の平均 (下限 0.1)。HPO 未登録の検体では Exomiser/RankVar は使わない (0 点で消えるのを防ぐ)</li>
<li><b>AR carrier</b>: 統合レポートの Inheritance_Mechanism が carrier (AR het で第 2 ヒット未確認) なら V×0.5。<b>コホート再出現</b>: cohort_recurrence.tsv で 20% 以上・3 検体以上に出る変異は V×0.1</li>
<li><b>患者コンテキスト</b>: ②タブで検体ごとの発症時期・HPO・組織を保存 (dev_transcriptome/patient_context.json)。CLI 引数が無いときの既定になる。発症時期未指定なら小児期 (胎児〜小児) の最大で D/I を評価</li>
<li>不明な成分は 0.5 で補完し <code>unknown_components</code> に記録。<b>bio_time_axis_TxDxI = T×D×I</b> が「患者の生物学的時間軸での整合性」で、≥0.5 高整合 / 0.2–0.5 中整合 / &lt;0.2 低整合 / T,D,I のうち 2 つ以上不明で評価不能</li>
</ul>

<h3>例</h3>
<pre style="background:#f4f1f8;padding:8px;border-radius:6px">
Variant A: MANE coding LoF / fetal brain PSI 0.96 / neonatal brain high / adult brain PSI 0.12 /
           fetal cortex expression high / disease onset = neonatal            → 非常に整合的 (高整合)
Variant B: MANE LoF / fetal brain PSI 0.01 / neonatal brain PSI 0.02 / adult testis PSI 0.94 /
           phenotype = neonatal encephalopathy                                 → genotype–phenotype 整合性は低い
</pre>
<p>つまり「LoF だから PVS1」だけでは粗すぎる場合を、患者の <b>生物学的時間軸</b> で絞り込む。
Exomiser / RankVar の次のレイヤーとして、HPO × 発症年齢 × tissue × developmental transcript × isoform × PSI × consequence を一緒に ranking へ入れる。</p>

<h3>生物学的時間窓 (biological window of pathogenicity)</h3>
<p>診断年齢 ≠ 発症年齢 ≠ 病態が成立した時間窓。3 歳で診断された皮質形成異常の窓は胎生 8–25 週です。
HPO 各項目から窓を推定 (構造異常 → 胎児期、発作・筋緊張低下 → 発症時期、神経発達 → 乳児〜小児) し、①タブの「HPO × 時間」表で上書きできます。
D と I は窓内の最大 (隣接時期は重み 0.5) で評価します。</p>
<h3>in silico 層 (ClinGen 較正)</h3>
<p>REVEL / BayesDel / CADD / AlphaMissense は Pejaver 2022 の較正閾値で supporting / moderate / strong (PP3) と BP4 に tier 化し、SpliceAI は ≥0.2 supporting・≥0.5 moderate、LoF は NMD 予測で PVS1 相当 (回避なら moderate)。tier が V になります。ACMG 分類本体とは混ぜず、候補 prioritization 層として使います。</p>
<h3>発生期 isoform 再アノテーション (Patowary 2024 Science)</h3>
<p>発生期大脳皮質 long-read (214,516 isoform、72.6% が GENCODE 未登録) の hg38 GTF で候補変異を VEP 再アノテーションし、MANE より重い consequence になる変異 (intronic → 胎児 isoform では coding/splice) と、novel isoform の exon に載る変異にフラグを付けます。</p>
<h3>拾いたい型 (discovery_categories)</h3>
<p>①発生期特異的 exon ②組織特異的 isoform ③MANE 非 coding だが別 isoform で coding ④splice ⑤exon usage の偏った LoF ⑥胎児期高発現遺伝子 — Variant_Summary の列でフィルタできます。</p>
<h3>SVRS — Spatiotemporal Variant Relevance Score (主順位, 100 点加算)</h3>
<table border="1" cellpadding="4" cellspacing="0" style="border-collapse:collapse">
<tr style="background:#e8daef"><th>ブロック</th><th>配点</th><th>小項目</th><th>区分</th></tr>
<tr><td>A 分子影響</td><td>30</td><td>AVI 0–10 · coding/protein consequence 0–5 · splicing 0–5 · regulatory/expression 0–5 · 保存性/制約 0–5</td><td>PREDICTED</td></tr>
<tr><td>B 時空間</td><td>30</td><td>組織 0–6 · cell type 0–6 · 発達時期 (病態成立の窓) 0–8 · isoform 0–5 · exon/junction PSI 0–5</td><td>OBSERVED</td></tr>
<tr><td>C 表現型</td><td>20</td><td>HPO 類似 (HPO 意味的類似 / Exomiser / RankVar の最大) 0–10 · onset 一致 0–5 · 表現型特異性 0–5</td><td>患者</td></tr>
<tr><td>D 疾患機序</td><td>15</td><td>遺伝形式 0–5 · 分子機序 0–5 · 遺伝子–疾患 validity 0–5</td><td>疾患</td></tr>
<tr><td>E 集団・遺伝的背景</td><td>5</td><td>AF · 分離 (singleton は中立) · 位相 (cis/trans)</td><td>患者</td></tr>
</table>
<p>各小項目: データ無し = 中立 (満点の 40%)、低証拠 = 床 15% (除外しない)、高証拠 = 満点。|正の重み| &gt; |負の重み|。コホート再出現変異は A を 6 点に上限。ClinVar P/LP は A ≥24、B/LB は A ≤8 (blind では不使用)。</p>
<p><b>ablation</b> (svrs_baseline → +alphagenome → +tissue → +stage → +isoform → +celltype → svrs_full) と <b>blind</b> (ClinVar / Tier / Exomiser / RankVar を伏せる) を列として併記。<code>validate_hidden.py</code> が既知診断例で Top-1/3/5/10・MRR・中央順位を方法別に集計、<code>compare_rankings.py</code> が従来 ranking との差を出す。</p>
<p>出力に <b>.sqlite</b> (patient / hpo_time / variant_predicted / variant_observed / transcript / context_atlas / tissue_expression / svrs / run) を追加。時間付き HPO は <code>--patient-tsv</code> (hpo_id, onset, known_gene) でも投入可。SVRS は ranking 用で、ACMG/AMP 分類はその下流。</p>
<h3>3 ブロック構造 (乗算モデル, 参考 = mult_rank)</h3>
<p style="font-family:monospace;background:#f4f1f8;padding:6px">Relevance = MolecularImpact [PREDICTED] × Spatiotemporal [OBSERVED] × PhenotypeMechanism</p>
<ul>
<li><b>MolecularImpact (PREDICTED)</b>: V = ClinGen 較正 in silico tier (+ClinVar, gnomAD AF ゲート, コホート再出現, AR carrier)。AlphaGenome Atlas の AVI / splicing / expression / chromatin は API key があれば pred_* 列に付加 (~/.alphagenome_api_key; venv 隔離)。</li>
<li><b>Spatiotemporal (OBSERVED)</b>: T 組織 TPM (GTEx) · D 病態成立の時間窓での発現 (evodevo/BrainSpan) · I isoform/exon PSI · <b>C 胎児皮質 cell type</b> (Polioudakis 2019; HPO → 小頭症=前駆細胞、てんかん=ニューロン、白質=OPC…) の幾何平均。<b>低発現は 0.25 で床</b>を付け low_expression_flags に記録 (バルク低発現 ≠ 除外)。週単位 trajectory から <b>時間的一致</b> (一致 / 先行 / 遅延) を表示。</li>
<li><b>PhenotypeMechanism</b>: G 遺伝子–疾患 · P (onset 一致 + <b>HPO 意味的類似</b> + Exomiser + RankVar) · <b>M 疾患機序</b> (LoF×HI、NMD 回避短縮蛋白×DN/GOF、missense×GOF、AR は trans の第 2 変異で biallelic; WhatsHap 位相を使用)。</li>
<li><b>blind_rank</b>: ClinVar・Exomiser・RankVar・Tier を伏せた順位 (既知病的変異を隠して生物学だけで上がるかの検証用)。</li>
<li>予測と実測は別ブロックにして AI 予測同士で自己補強しない。臓器間ネットワーク: 代謝系遺伝子は肝 TPM でも T を評価。治療接続 (Pathway_Actionability) を列に保持。</li>
</ul>
<h3>PoC の評価 (compare_rankings.py)</h3>
<p>従来 ranking (統合レポート Ranking / Exomiser / RankVar) と development-aware ranking を検体ごとに比較し、top-10 overlap・Spearman ρ・rescued (従来 &gt;20 位 → 10 位以内)・demoted・既知遺伝子の順位を cohort_ranking_summary.md に出します。Primary endpoint = top-10 の変化、secondary = strong candidate 数、exploratory = 追加診断率。</p>
<h3>出力 (&lt;results&gt;/dev_transcriptome/)</h3>
<ul>
<li><b>&lt;sample&gt;_dev_aware_annotation.xlsx</b> — README_説明 / Variant_Summary (1 行 1 variant, スコア・整合性・rationale) / Transcript_Detail (1 行 1 transcript: MANE・APPRIS・TRIFID・exon・NMD・GTEx tx TPM・isoform fraction) / Tissue_Expression (variant × 組織群) / Developmental_Expression (variant × 臓器 × 時期, exon PSI 行を含む) / Onset_Consistency / Patient_Context</li>
<li><b>&lt;sample&gt;_dev_aware_annotation.html</b> — ブラウザで見るまとめ (患者コンテキスト / 整合性分布 / 上位 40 変異: 行クリックで rationale・発達期プロファイル・全 isoform を展開)</li>
<li>同名 .tsv / .transcripts.tsv / .context.json / .md (上位 30 の要約)</li>
</ul>

<h3>限界と注意</h3>
<ul>
<li>PSI は junction read ベースでなく transcript 定量からの proxy。GTEx は成人 (20–70 歳) のみ、evodevo は 7 臓器、BrainSpan は脳のみで新生児期 (0–1 か月) サンプルが無い</li>
<li>BrainSpan exon は GENCODE v10 / hg19 を liftover。GTEx transcript は GENCODE v26 で、VEP 115 の新規 transcript は GTEx 値が無い</li>
<li>骨格・眼・耳など bulk RNA が無い臓器は線維芽細胞で代替、または評価不能 (unknown)</li>
<li>研究用の補助指標であり、臨床判定は ACMG/AMP と専門医の総合判断に従う</li>
</ul>
<p style="color:#7f8c9a">リソース構築: build_dev_resources.py (MANE / APPRIS / GENCODE / GTEx / BrainSpan / evodevo / HPO をダウンロードして
/data/extradrive3/reference/dev_transcriptome/ に集約)。詳細は docs/DEV_TRANSCRIPTOME_ANNOTATION.md。</p>
"""


class AdvancedAnalysisGUI(QWidget):
    def __init__(self):
        super().__init__()
        self._thread = None
        self._last_out = ''
        self._build()

    # ── UI ──
    def _build(self):
        self.setWindowTitle('Advanced Analysis — Age / Tissue / Isoform-aware Variant Annotation')
        self.resize(1700, 1080)
        fam = pick_jp_font()
        self.setFont(QFont(fam, 12))
        self.setStyleSheet(f"""
            QWidget {{ background: {C['bg']}; color: {C['text']}; font-family: '{fam}'; font-size: 16px; }}
            QLabel {{ background: transparent; }}
            QGroupBox {{ background: {C['card']}; border: 1px solid {C['edge']}; border-radius: 10px;
                         margin-top: 18px; padding: 16px 14px 12px 14px; font-weight: bold; font-size: 17px; }}
            QGroupBox::title {{ subcontrol-origin: margin; left: 14px; padding: 0 8px; color: {C['accent']}; }}
            QLineEdit, QComboBox, QSpinBox {{ background: #fff; border: 1px solid {C['edge']}; border-radius: 5px; padding: 7px; font-size: 16px; min-height: 22px; }}
            QCheckBox, QRadioButton {{ font-size: 16px; spacing: 8px; padding: 3px; background: #fff; }}
            QWidget#tissues {{ background: #fff; }}
            QPushButton {{ background: {C['accent']}; color: white; border: none; border-radius: 7px; padding: 10px 20px; font-weight: bold; font-size: 16px; }}
            QPushButton:hover {{ background: {C['accent_hi']}; }}
            QPushButton#run {{ background: {C['green']}; font-size: 19px; padding: 12px 30px; }}
            QPushButton#run:hover {{ background: {C['green_hi']}; }}
            QPushButton:disabled {{ background: #b0b7c3; }}
            QPlainTextEdit#log {{ background: {C['log_bg']}; color: {C['log_fg']}; font-family: 'DejaVu Sans Mono', monospace; font-size: 14px; }}
            QTabBar::tab {{ padding: 12px 30px; }}
            QTabBar::tab:selected {{ color: {C['accent']}; border-bottom: 3px solid {C['accent']}; }}
            QTableWidget {{ background: #fff; font-size: 15px; gridline-color: #e3e6ec; alternate-background-color: #f8f6fb; }}
            QHeaderView::section {{ background: #efe6f5; color: {C['accent']}; font-weight: bold; font-size: 15px; padding: 6px; border: none; border-bottom: 1px solid {C['edge']}; }}
            QTextBrowser {{ font-size: 16px; }}
        """)
        root = QVBoxLayout(self)
        root.setSpacing(10)
        title = QLabel('Advanced Analysis — 発達時期 × 組織 × isoform を考慮した variant 再評価')
        title.setStyleSheet(f'font-size: 24px; font-weight: bold; color: {C["accent"]}; padding: 8px 4px;')
        root.addWidget(title)
        tabs = QTabWidget()
        tabs.setElideMode(Qt.ElideNone)
        tabs.tabBar().setElideMode(Qt.ElideNone)
        tabs.tabBar().setExpanding(False)
        tabs.tabBar().setFont(QFont(fam, 13, QFont.Bold))
        root.addWidget(tabs)
        t1, t2, t3, t4 = QWidget(), QWidget(), QWidget(), QWidget()
        tabs.addTab(t1, '① 入力・実行')
        tabs.addTab(t4, '② 発症時期・HPO 一括')
        tabs.addTab(t2, '③ 説明')
        tabs.addTab(t3, '④ 出力')
        self.tabs = tabs
        self._build_run_tab(t1)
        self._build_cohort_tab(t4)
        self._build_explain_tab(t2)
        self._build_output_tab(t3)

    def _build_run_tab(self, w):
        outer = QVBoxLayout(w)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        inner = QWidget()
        lay = QVBoxLayout(inner)
        scroll.setWidget(inner)
        outer.addWidget(scroll)

        # input
        g = QGroupBox('① 入力 (singleton_v2 results ディレクトリ)')
        gl = QGridLayout(g)
        gl.addWidget(QLabel('results_dir:'), 0, 0)
        self.results_dir = QLineEdit()
        self.results_dir.setPlaceholderText('/media/.../<sample>/Result')
        self.results_dir.editingFinished.connect(self._detect)
        gl.addWidget(self.results_dir, 0, 1)
        b = QPushButton('参照…')
        b.clicked.connect(self._pick_results)
        gl.addWidget(b, 0, 2)
        self.info_label = QLabel('（results_dir を指定すると sample / VEP VCF / 統合レポート / HPO を自動検出）')
        self.info_label.setStyleSheet(f'color: {C["dim"]}; font-size: 14px; padding: 4px 0;')
        self.info_label.setWordWrap(True)
        gl.addWidget(self.info_label, 1, 0, 1, 3)
        gl.addWidget(QLabel('HPO (上書き可):'), 2, 0)
        self.hpo_edit = QLineEdit()
        self.hpo_edit.setPlaceholderText('HP:0001250,HP:0001263 …')
        self.hpo_edit.editingFinished.connect(self._auto_tissues)
        self.hpo_edit.editingFinished.connect(lambda: self._refresh_hpo_onset_table())
        gl.addWidget(self.hpo_edit, 2, 1, 1, 2)
        lay.addWidget(g)

        # patient context
        g = QGroupBox('② 患者コンテキスト (発症時期 / 疾患関連組織)')
        gl = QGridLayout(g)
        gl.addWidget(QLabel('発症時期:'), 0, 0)
        self.stage_combo = QComboBox()
        for label, _ in STAGE_CHOICES:
            self.stage_combo.addItem(label)
        self.stage_combo.currentIndexChanged.connect(lambda _i: self._refresh_hpo_onset_table())
        gl.addWidget(self.stage_combo, 0, 1)
        gl.addWidget(QLabel('または年齢 (例 3m, 2y, 21d):'), 0, 2)
        self.age_edit = QLineEdit()
        self.age_edit.setMaximumWidth(120)
        gl.addWidget(self.age_edit, 0, 3)
        hint = QLabel('※ 未指定なら samplesheet HPO の onset 項 / 周産期異常から推定、無ければ中立 0.5')
        hint.setStyleSheet(f'color: {C["dim"]}; font-size: 14px;')
        gl.addWidget(hint, 1, 0, 1, 4)
        gl.addWidget(QLabel('疾患関連組織 (HPO から自動チェック、編集可):'), 2, 0, 1, 4)
        self.tissue_cbs = {}
        row_w = QWidget()
        row_w.setObjectName('tissues')
        row_l = QGridLayout(row_w)
        groups = list(DEVRES.TISSUE_GROUPS.items()) if DEVRES else []
        for i, (key, d) in enumerate(groups):
            cb = QCheckBox(f'{d["ja"]} ({key})')
            self.tissue_cbs[key] = cb
            row_l.addWidget(cb, i // 5, i % 5)
        gl.addWidget(row_w, 3, 0, 1, 4)
        b = QPushButton('HPO から再推定')
        b.clicked.connect(self._auto_tissues)
        gl.addWidget(b, 4, 0)
        b = QPushButton('この患者コンテキストを保存 (dev_transcriptome/patient_context.json)')
        b.clicked.connect(self._save_context_single)
        gl.addWidget(b, 4, 1, 1, 3)
        self.celltype_label = QLabel('')
        self.celltype_label.setStyleSheet(f'color: {C["dim"]}; font-size: 14px;')
        self.celltype_label.setWordWrap(True)
        gl.addWidget(self.celltype_label, 9, 0, 1, 4)
        gl.addWidget(QLabel('HPO × 時間 (各症状がいつ成立したか = 生物学的時間窓の推定に使う。空欄なら自動推定: 構造異常→胎児期、発作→発症時期、神経発達→乳児〜小児):'), 6, 0, 1, 4)
        self.hpo_onset_table = QTableWidget()
        self.hpo_onset_table.setColumnCount(4)
        self.hpo_onset_table.setHorizontalHeaderLabels(['HPO', '名称', '自動推定の窓', 'この症状の時期 (上書き)'])
        self.hpo_onset_table.horizontalHeader().setStretchLastSection(True)
        self.hpo_onset_table.setMaximumHeight(230)
        self.hpo_onset_table.verticalHeader().setDefaultSectionSize(34)
        gl.addWidget(self.hpo_onset_table, 7, 0, 1, 4)
        b = QPushButton('HPO 表を更新')
        b.clicked.connect(self._refresh_hpo_onset_table)
        gl.addWidget(b, 8, 0)
        self.window_label = QLabel('')
        self.window_label.setStyleSheet(f'color: {C["accent"]}; font-weight: bold;')
        gl.addWidget(self.window_label, 8, 1, 1, 3)
        self.ctx_note = QLabel('※ 保存すると次回以降 (GUI/CLI/一括実行) はこの発症時期・HPO・組織が既定になります')
        self.ctx_note.setStyleSheet(f'color: {C["dim"]}; font-size: 14px;')
        gl.addWidget(self.ctx_note, 5, 0, 1, 4)
        lay.addWidget(g)

        # variant set
        g = QGroupBox('③ 対象 variant / 出力')
        gl = QGridLayout(g)
        self.src_group = QButtonGroup(self)
        self.src_report = QRadioButton('統合レポートの優先変異 (Tier/Ranking/AD/AR/XL/ClinVar/HGMD/SpliceAI/Exomiser の和集合; 約 500–1,200 件)')
        self.src_af = QRadioButton('AF フィルタ後の希少変異 全件 (DV ∪ GATK, 約 3–4 千件) + レポート行 — 推奨: MANE 非 coding→胎児 isoform coding (③型) の探索')
        self.src_sheet = QRadioButton('Clinical sheet 全件 (exon±10bp 全変異; 数万件・時間がかかる)')
        self.src_custom = QRadioButton('カスタム表 / VCF (chr,pos,ref,alt):')
        self.src_af.setChecked(True)
        for i, rb in enumerate((self.src_report, self.src_af, self.src_sheet, self.src_custom)):
            self.src_group.addButton(rb)
            gl.addWidget(rb, i, 0, 1, 2)
        self.custom_path = QLineEdit()
        gl.addWidget(self.custom_path, 3, 2)
        b = QPushButton('参照…')
        b.clicked.connect(lambda: self._pick_file(self.custom_path))
        gl.addWidget(b, 3, 3)
        gl.addWidget(QLabel('最大 variant 数:'), 4, 0)
        self.max_var = QSpinBox()
        self.max_var.setRange(10, 100000)
        self.max_var.setValue(6000)
        gl.addWidget(self.max_var, 4, 1)
        gl.addWidget(QLabel('出力先 (既定: <results>/dev_transcriptome):'), 5, 0)
        self.out_dir = QLineEdit()
        gl.addWidget(self.out_dir, 5, 1, 1, 2)
        b = QPushButton('参照…')
        b.clicked.connect(lambda: self._pick_dir(self.out_dir))
        gl.addWidget(b, 5, 3)
        lay.addWidget(g)

        # resources
        g = QGroupBox('④ リソース (developmental transcriptome bundle)')
        gl = QGridLayout(g)
        self.res_label = QLabel('')
        self.res_label.setWordWrap(True)
        self.res_label.setStyleSheet('font-family: monospace; font-size: 14px;')
        gl.addWidget(self.res_label, 0, 0, 1, 3)
        b = QPushButton('状態を更新')
        b.clicked.connect(self._refresh_resources)
        gl.addWidget(b, 1, 0)
        b = QPushButton('不足リソースを構築 (ダウンロード; GTEx transcript 3.6GB 含む)')
        b.clicked.connect(self._build_resources)
        gl.addWidget(b, 1, 1)
        lay.addWidget(g)

        # run
        hb = QHBoxLayout()
        self.run_btn = QPushButton('▶ 解析実行')
        self.run_btn.setObjectName('run')
        self.run_btn.clicked.connect(self._run)
        hb.addWidget(self.run_btn)
        self.status = QLabel('')
        hb.addWidget(self.status)
        hb.addStretch()
        lay.addLayout(hb)
        self.log = QPlainTextEdit()
        self.log.setObjectName('log')
        self.log.setReadOnly(True)
        self.log.setMinimumHeight(300)
        lay.addWidget(self.log)
        self._refresh_resources()

    def _build_explain_tab(self, w):
        lay = QVBoxLayout(w)
        tb = QTextBrowser()
        tb.setOpenExternalLinks(True)
        tb.setHtml(EXPLAIN_HTML)
        tb.setStyleSheet('background: #fff; border: 1px solid #d0d4dc; border-radius: 8px; padding: 12px; font-size: 14px;')
        lay.addWidget(tb)

    def _build_output_tab(self, w):
        lay = QVBoxLayout(w)
        hb = QHBoxLayout()
        self.out_label = QLabel('（解析後にここへ出力ファイルが表示されます）')
        hb.addWidget(self.out_label)
        hb.addStretch()
        b = QPushButton('出力フォルダを開く')
        b.clicked.connect(lambda: self._open(self._last_out))
        hb.addWidget(b)
        b = QPushButton('HTML まとめを開く')
        b.clicked.connect(lambda: self._open(self._find_out('.html')))
        hb.addWidget(b)
        b = QPushButton('xlsx を開く')
        b.clicked.connect(lambda: self._open(self._find_out('.xlsx')))
        hb.addWidget(b)
        b = QPushButton('md 要約を開く')
        b.clicked.connect(lambda: self._open(self._find_out('.md')))
        hb.addWidget(b)
        lay.addLayout(hb)
        self.ctx_label = QLabel('')
        self.ctx_label.setWordWrap(True)
        self.ctx_label.setStyleSheet(f'color: {C["dim"]}; font-size: 14px;')
        lay.addWidget(self.ctx_label)
        self.table = QTableWidget()
        self.table.setSortingEnabled(True)
        self.table.setAlternatingRowColors(True)
        self.table.verticalHeader().setDefaultSectionSize(34)
        lay.addWidget(self.table)

    # ── helpers ──
    def _pick_results(self):
        d = QFileDialog.getExistingDirectory(self, 'results ディレクトリ', self.results_dir.text() or os.path.expanduser('~'))
        if d:
            self.results_dir.setText(d)
            self._detect()

    def _pick_file(self, edit):
        f, _ = QFileDialog.getOpenFileName(self, 'ファイル', os.path.expanduser('~'))
        if f:
            edit.setText(f)

    def _pick_dir(self, edit):
        d = QFileDialog.getExistingDirectory(self, 'ディレクトリ', os.path.expanduser('~'))
        if d:
            edit.setText(d)

    def _detect(self):
        r = self.results_dir.text().strip()
        if not r or not os.path.isdir(r):
            return
        info = detect_inputs(r)
        self.info_label.setText(
            f"sample: {info['sample']}   sex: {info['sex'] or '?'}\n"
            f"VEP VCF: {info['vep'] or '見つかりません'}\n"
            f"統合レポート: {info['report'] or '見つかりません'}\n"
            f"Clinical sheet: {info['clinical_sheet'] or '—'}")
        if info['hpo'] and not self.hpo_edit.text().strip():
            self.hpo_edit.setText(info['hpo'])
        self._auto_tissues()
        pc = load_context(r)
        if pc:
            if pc.get('hpo'):
                self.hpo_edit.setText(','.join(pc['hpo']) if isinstance(pc['hpo'], list) else str(pc['hpo']))
            if pc.get('onset'):
                idx = next((i for i, (_, v) in enumerate(STAGE_CHOICES) if v == pc['onset']), -1)
                if idx >= 0:
                    self.stage_combo.setCurrentIndex(idx)
                    self.age_edit.setText('')
                else:
                    self.age_edit.setText(str(pc['onset']))
            if pc.get('tissues'):
                for k, cb in self.tissue_cbs.items():
                    cb.setChecked(k in pc['tissues'])
            self.ctx_note.setText(f"保存済みコンテキストを読み込みました: onset={pc.get('onset') or '未指定'} / 組織={','.join(pc.get('tissues', []))}")
        self._refresh_hpo_onset_table(pc.get('hpo_onset') or {} if pc else {})

    def _auto_tissues(self):
        if not DEVRES:
            return
        hpo = [t.strip() for t in self.hpo_edit.text().replace(';', ',').replace(' ', ',').split(',') if t.strip()]
        try:
            sys.path.insert(0, SCRIPTS_DIR)
            from ontology.obo_loader import load_obo
            obo = '/data/extradrive3/reference/hpo/hp.obo'
            onto = load_obo(obo) if os.path.exists(obo) else None
        except Exception:  # noqa: BLE001
            onto = None
        groups = []
        for t in hpo:
            anc = onto.ancestors(t) if onto and onto.has(t) else {t}
            for s, gs in DEVRES.HPO_SYSTEM_TO_TISSUE.items():
                if s in anc:
                    groups += gs
        for k, cb in self.tissue_cbs.items():
            cb.setChecked(k in groups)

    def _hpo_list(self):
        return [t.strip() for t in self.hpo_edit.text().replace(';', ',').replace(' ', ',').split(',') if t.strip()]

    def _onto(self):
        if getattr(self, '_onto_cache', None) is None:
            try:
                sys.path.insert(0, SCRIPTS_DIR)
                from ontology.obo_loader import load_obo
                obo = '/data/extradrive3/reference/hpo/hp.obo'
                self._onto_cache = load_obo(obo) if os.path.exists(obo) else False
            except Exception:  # noqa: BLE001
                self._onto_cache = False
        return self._onto_cache or None

    def _refresh_hpo_onset_table(self, overrides=None):
        """Fill the HPO × onset table; keep existing user choices unless overrides given."""
        onto = self._onto()
        hpo = self._hpo_list()
        prev = overrides if overrides is not None else self._collect_hpo_onset()
        t = self.hpo_onset_table
        for i in range(t.rowCount()):
            t.removeCellWidget(i, 3)
        t.clearContents()
        t.setRowCount(0)
        t.setRowCount(len(hpo))
        stage = self._current_onset()
        stage = stage if stage in [v for _, v in STAGE_CHOICES] else ''
        try:
            import context_window as CW
        except Exception:  # noqa: BLE001
            CW = None
        for i, h in enumerate(hpo):
            name = onto.name(h) if onto else ''
            auto = ''
            if CW:
                st, why = CW.term_window(h, name, onto, stage)
                auto = ('/'.join(DEVRES.STAGE_JA.get(x, x) for x in st) if st else '—') + f'  ({why})'
            t.setItem(i, 0, QTableWidgetItem(h))
            t.setItem(i, 1, QTableWidgetItem(name))
            t.setItem(i, 2, QTableWidgetItem(auto))
            combo = QComboBox()
            combo.addItem('自動', '')
            for label, v in STAGE_CHOICES[1:]:
                combo.addItem(label, v)
            if prev.get(h):
                idx = combo.findData(prev[h])
                combo.setCurrentIndex(idx if idx >= 0 else 0)
            t.setCellWidget(i, 3, combo)
            for c in (0, 1, 2):
                t.item(i, c).setFlags(Qt.ItemIsEnabled)
        t.resizeColumnsToContents()
        if CW and DEVRES:
            w, _ = CW.build_window(hpo, onto, stage, self._collect_hpo_onset())
            self.window_label.setText('推定される生物学的時間窓: ' + (CW.window_label(w) or '（HPO/発症時期なし）'))
            cts = DEVRES.celltypes_for_hpo([onto.name(h) if onto else '' for h in hpo])
            self.celltype_label.setText('関連する胎児皮質 cell type (HPO から): ' + (', '.join(f'{c} ({DEVRES.CELLTYPE_JA.get(c, c)})' for c in cts) if cts else '（脳の HPO なし → cell type 層は不使用）'))

    def _collect_hpo_onset(self):
        out = {}
        t = getattr(self, 'hpo_onset_table', None)
        if t is None:
            return out
        for i in range(t.rowCount()):
            h = t.item(i, 0).text() if t.item(i, 0) else ''
            combo = t.cellWidget(i, 3)
            if h and combo and combo.currentData():
                out[h] = combo.currentData()
        return out

    def _current_onset(self):
        age = self.age_edit.text().strip()
        return age or STAGE_CHOICES[self.stage_combo.currentIndex()][1]

    def _save_context_single(self):
        r = self.results_dir.text().strip()
        if not r or not os.path.isdir(r):
            QMessageBox.warning(self, '入力', 'results ディレクトリを指定してください')
            return
        hpo = [t.strip() for t in self.hpo_edit.text().replace(';', ',').replace(' ', ',').split(',') if t.strip()]
        ctx = {'onset': self._current_onset(), 'hpo': hpo,
               'tissues': [k for k, cb in self.tissue_cbs.items() if cb.isChecked()],
               'hpo_onset': self._collect_hpo_onset()}
        prev = load_context(r)
        for k in ('known_genes', 'window'):
            if prev.get(k):
                ctx[k] = prev[k]
        p = save_context(r, ctx)
        self.ctx_note.setText(f'保存しました: {p}')

    # ── cohort tab ──
    def _build_cohort_tab(self, w):
        lay = QVBoxLayout(w)
        top = QHBoxLayout()
        top.addWidget(QLabel('コホート dir (検体ディレクトリの親):'))
        self.cohort_dir = QLineEdit('/data/extradrive21/BML_WES_Singleton')
        top.addWidget(self.cohort_dir)
        b = QPushButton('参照…')
        b.clicked.connect(lambda: self._pick_dir(self.cohort_dir))
        top.addWidget(b)
        b = QPushButton('検体を読み込む')
        b.clicked.connect(self._load_cohort)
        top.addWidget(b)
        lay.addLayout(top)
        hint = QLabel('各検体の発症時期 (プルダウン or 年齢 3m/2y)・HPO・疾患関連組織を編集 → 「保存」で各検体の dev_transcriptome/patient_context.json に書き込み → 「保存して全件実行」。'
                      '組織は空欄なら HPO から自動。tissue キー: ' + ', '.join(DEVRES.TISSUE_GROUPS) if DEVRES else '')
        hint.setWordWrap(True)
        hint.setStyleSheet(f'color: {C["dim"]}; font-size: 14px;')
        lay.addWidget(hint)
        self.cohort_table = QTableWidget()
        self.cohort_table.setAlternatingRowColors(True)
        self.cohort_table.verticalHeader().setDefaultSectionSize(40)
        self.cohort_cols = ['検体 dir', 'sample', '発症時期', '年齢(任意)', 'HPO', '組織 (カンマ区切り; 空=自動)', '既存出力', '状態']
        self.cohort_table.setColumnCount(len(self.cohort_cols))
        self.cohort_table.setHorizontalHeaderLabels(self.cohort_cols)
        self.cohort_table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.cohort_table.horizontalHeader().setStretchLastSection(True)
        lay.addWidget(self.cohort_table)
        hb = QHBoxLayout()
        b = QPushButton('保存 (patient_context.json)')
        b.clicked.connect(self._save_cohort)
        hb.addWidget(b)
        b = QPushButton('▶ 保存して全件実行')
        b.setObjectName('run')
        b.clicked.connect(self._run_cohort)
        hb.addWidget(b)
        self.cohort_status = QLabel('')
        hb.addWidget(self.cohort_status)
        hb.addStretch()
        lay.addLayout(hb)
        self.cohort_log = QPlainTextEdit()
        self.cohort_log.setObjectName('log')
        self.cohort_log.setReadOnly(True)
        self.cohort_log.setMaximumHeight(220)
        lay.addWidget(self.cohort_log)
        self._cohort_rows = []

    def _cohort_results_dir(self, d):
        return os.path.join(d, 'Result') if os.path.isdir(os.path.join(d, 'Result')) else d

    def _load_cohort(self):
        base = self.cohort_dir.text().strip()
        if not os.path.isdir(base):
            QMessageBox.warning(self, '入力', 'コホート dir が見つかりません')
            return
        rows = []
        for d in sorted(os.listdir(base)):
            full = os.path.join(base, d)
            if not os.path.isdir(full):
                continue
            r = self._cohort_results_dir(full)
            if not glob.glob(os.path.join(r, 'annotation', 'vep', '*_vep.vcf.gz')):
                continue
            info = detect_inputs(r)
            pc = load_context(r)
            out = glob.glob(os.path.join(r, 'dev_transcriptome', '*_dev_aware_annotation.html'))
            rows.append({'dir': d, 'results': r, 'sample': info['sample'],
                         'onset': pc.get('onset', ''), 'hpo': ','.join(pc['hpo']) if pc.get('hpo') else info['hpo'],
                         'tissues': ','.join(pc.get('tissues', [])), 'out': 'あり' if out else ''})
        self._cohort_rows = rows
        t = self.cohort_table
        t.setRowCount(len(rows))
        for i, r in enumerate(rows):
            t.setItem(i, 0, QTableWidgetItem(r['dir']))
            t.setItem(i, 1, QTableWidgetItem(r['sample']))
            combo = QComboBox()
            for label, _ in STAGE_CHOICES:
                combo.addItem(label)
            idx = next((k for k, (_, v) in enumerate(STAGE_CHOICES) if v == r['onset']), 0)
            combo.setCurrentIndex(idx)
            t.setCellWidget(i, 2, combo)
            t.setItem(i, 3, QTableWidgetItem(r['onset'] if idx == 0 and r['onset'] else ''))
            t.setItem(i, 4, QTableWidgetItem(r['hpo']))
            t.setItem(i, 5, QTableWidgetItem(r['tissues']))
            t.setItem(i, 6, QTableWidgetItem(r['out']))
            t.setItem(i, 7, QTableWidgetItem(''))
            for c in (0, 1, 6, 7):
                t.item(i, c).setFlags(Qt.ItemIsEnabled)
        t.resizeColumnsToContents()
        for c, wdt in ((0, 300), (1, 170), (2, 300), (3, 110), (4, 420), (5, 260), (6, 90)):
            t.setColumnWidth(c, max(t.columnWidth(c), wdt) if c in (0, 4) else wdt)
        self.cohort_status.setText(f'{len(rows)} 検体')

    def _collect_cohort(self):
        t = self.cohort_table
        out = []
        for i, r in enumerate(self._cohort_rows):
            combo = t.cellWidget(i, 2)
            stage = STAGE_CHOICES[combo.currentIndex()][1] if combo else ''
            age = (t.item(i, 3).text() if t.item(i, 3) else '').strip()
            hpo = [x.strip() for x in (t.item(i, 4).text() if t.item(i, 4) else '').replace(';', ',').replace(' ', ',').split(',') if x.strip()]
            tis = [x.strip() for x in (t.item(i, 5).text() if t.item(i, 5) else '').split(',') if x.strip()]
            out.append({'results': r['results'], 'dir': r['dir'], 'onset': age or stage, 'hpo': hpo, 'tissues': tis, 'row': i})
        return out

    def _save_cohort(self):
        n = 0
        for c in self._collect_cohort():
            prev = load_context(c['results'])
            ctx = {'onset': c['onset'], 'hpo': c['hpo'], 'tissues': c['tissues']}
            for k in ('hpo_onset', 'known_genes', 'window'):
                if prev.get(k):
                    ctx[k] = prev[k]
            save_context(c['results'], ctx)
            self.cohort_table.setItem(c['row'], 7, QTableWidgetItem('保存'))
            n += 1
        self.cohort_status.setText(f'{n} 検体の patient_context.json を保存')
        return n

    def _run_cohort(self):
        if self._thread and self._thread.isRunning():
            QMessageBox.information(self, '実行中', '別の解析が実行中です')
            return
        self._save_cohort()
        self._cohort_queue = self._collect_cohort()
        self.cohort_log.clear()
        self._run_next_cohort()

    def _run_next_cohort(self):
        if not self._cohort_queue:
            self.cohort_status.setText('全件完了')
            self.run_btn.setEnabled(True)
            self._load_cohort()
            return
        c = self._cohort_queue.pop(0)
        self.cohort_status.setText(f"実行中: {c['dir']} (残り {len(self._cohort_queue)})")
        self.cohort_table.setItem(c['row'], 7, QTableWidgetItem('実行中'))
        cmd = [PYTHON, ANNOTATE, '--results-dir', c['results'], '--max-variants', str(self.max_var.value())]
        if self.src_af.isChecked():
            cmd += ['--source', 'af_vcf']
        elif self.src_sheet.isChecked():
            cmd += ['--source', 'clinical_sheet']
        if c['onset']:
            cmd += ['--onset', c['onset']]
        if c['hpo']:
            cmd += ['--hpo', ','.join(c['hpo'])]
        if c['tissues']:
            cmd += ['--tissues', ','.join(c['tissues'])]
        self.run_btn.setEnabled(False)
        self._thread = RunThread(cmd)
        self._thread.log.connect(self.cohort_log.appendPlainText)
        self._thread.done.connect(lambda rc, row=c['row']: self._cohort_done(rc, row))
        self._thread.start()

    def _cohort_done(self, rc, row):
        self.cohort_table.setItem(row, 7, QTableWidgetItem('完了' if rc == 0 else f'失敗 ({rc})'))
        self._run_next_cohort()

    def _refresh_resources(self):
        if not DEVRES:
            self.res_label.setText('resources.py を読み込めません')
            return
        av = DEVRES.available()
        lines = [f'RES_DIR: {DEVRES.RES_DIR}']
        for k, ok in av.items():
            if k == 'versions':
                continue
            lines.append(f"{'✅' if ok else '❌'} {k:<18} {DEVRES.FILES[k]}")
        self.res_label.setText('\n'.join(lines))

    def _build_resources(self):
        if self._thread and self._thread.isRunning():
            return
        self._start([PYTHON, BUILD], 'リソース構築')

    def _run(self):
        if self._thread and self._thread.isRunning():
            QMessageBox.information(self, '実行中', '解析が実行中です')
            return
        r = self.results_dir.text().strip()
        if not r or not os.path.isdir(r):
            QMessageBox.warning(self, '入力', 'results ディレクトリを指定してください')
            return
        cmd = [PYTHON, ANNOTATE, '--results-dir', r, '--max-variants', str(self.max_var.value())]
        hpo = self.hpo_edit.text().strip()
        if hpo:
            cmd += ['--hpo', hpo]
        age = self.age_edit.text().strip()
        stage = STAGE_CHOICES[self.stage_combo.currentIndex()][1]
        if age:
            cmd += ['--onset', age]
        elif stage:
            cmd += ['--onset', stage]
        tissues = [k for k, cb in self.tissue_cbs.items() if cb.isChecked()]
        if tissues:
            cmd += ['--tissues', ','.join(tissues)]
        if self.src_af.isChecked():
            cmd += ['--source', 'af_vcf']
        elif self.src_sheet.isChecked():
            cmd += ['--source', 'clinical_sheet']
        elif self.src_custom.isChecked():
            if not self.custom_path.text().strip():
                QMessageBox.warning(self, '入力', 'カスタム表 / VCF を指定してください')
                return
            cmd += ['--variants', self.custom_path.text().strip()]
        out = self.out_dir.text().strip() or os.path.join(r, 'dev_transcriptome')
        cmd += ['--out-dir', out]
        self._last_out = out
        self._start(cmd, '解析')

    def _start(self, cmd, what):
        self.log.clear()
        self.status.setText(f'{what} 実行中…')
        self.run_btn.setEnabled(False)
        self._thread = RunThread(cmd)
        self._thread.log.connect(self.log.appendPlainText)
        self._thread.done.connect(lambda rc: self._finished(rc, what))
        self._thread.start()

    def _finished(self, rc, what):
        self.run_btn.setEnabled(True)
        self.status.setText(f'{what} 完了 (exit {rc})' if rc == 0 else f'{what} 失敗 (exit {rc})')
        if what == 'リソース構築':
            self._refresh_resources()
            return
        if rc == 0:
            self._load_outputs()
            self.tabs.setCurrentIndex(2)

    def _find_out(self, suffix):
        hits = sorted(glob.glob(os.path.join(self._last_out, f'*_dev_aware_annotation{suffix}')))
        return hits[-1] if hits else ''

    def _open(self, path):
        if path and os.path.exists(path):
            subprocess.Popen(['xdg-open', path])
        else:
            QMessageBox.information(self, '出力', 'ファイルが見つかりません')

    def _load_outputs(self):
        tsv = self._find_out('.tsv')
        files = sorted(glob.glob(os.path.join(self._last_out, '*_dev_aware_annotation*')))
        self.out_label.setText('出力: ' + ('  |  '.join(os.path.basename(f) for f in files) if files else '（なし）'))
        ctx = self._find_out('.context.json')
        if ctx:
            try:
                with open(ctx) as fh:
                    c = json.load(fh)
                self.ctx_label.setText(
                    f"sample {c['sample']} / HPO {', '.join(c['hpo_terms'])} / 組織 {', '.join(c['tissues'])} / "
                    f"発症時期 {c['patient_stage'] or 'NA'} ({c['patient_stage_how']}) / variants {c['n_variants']}")
            except Exception:  # noqa: BLE001
                pass
        if not tsv:
            return
        show = ['dev_rank', 'SVRS', 'SVRS_A_molecular', 'SVRS_B_spatiotemporal', 'SVRS_C_phenotype', 'SVRS_D_mechanism', 'SVRS_E_population',
                'svrs_blind_rank', 'svrs_baseline_rank', 'mult_rank', 'gene', 'variant', 'consequence_primary', 'insilico_tier', 'nmd_status', 'report_tier',
                'ClinVar', 'gnomAD_AF', 'gnomAD_EAS_AF', 'ToMMo_AF', 'rankvar_rank', 'discovery_categories',
                'fetal_consequence', 'fetal_more_severe_than_MANE', 'bio_window', 'temporal_concordance',
                'disease_relevant_tissues', 'gene_tpm_relevant_tissue_max', 'exon_psi_gtex_relevant',
                'brainspan_exon_psi_fetal', 'brainspan_exon_psi_adult', 'celltype_note', 'mechanism_note', 'phase_relation',
                'block_MolecularImpact(PREDICTED)', 'block_Spatiotemporal(OBSERVED)', 'block_PhenotypeMechanism',
                'V_variant', 'G_gene_disease', 'T_tissue', 'D_development', 'I_isoform', 'C_celltype', 'P_phenotype', 'M_mechanism',
                'relevance_geomean', 'consistency', 'treatability', 'rationale']
        with open(tsv) as fh:
            rd = csv.DictReader(fh, delimiter='\t')
            rows = list(rd)
        cols = [c for c in show if rd.fieldnames and c in rd.fieldnames]
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(rows))
        self.table.setColumnCount(len(cols))
        self.table.setHorizontalHeaderLabels(cols)
        for i, r in enumerate(rows):
            for j, c in enumerate(cols):
                it = QTableWidgetItem(r.get(c, ''))
                if c == 'consistency':
                    from PyQt5.QtGui import QColor
                    it.setBackground(QColor({'高整合': '#C6EFCE', '中整合': '#FFEB9C', '低整合': '#FFC7CE',
                                             '評価不能': '#D9D9D9'}.get(r.get(c, ''), '#ffffff')))
                self.table.setItem(i, j, it)
        self.table.resizeColumnsToContents()
        self.table.setSortingEnabled(True)


def main():
    app = QApplication(sys.argv)
    w = AdvancedAnalysisGUI()
    if len(sys.argv) > 1 and os.path.isdir(sys.argv[1]):
        w.results_dir.setText(sys.argv[1])
        w._detect()
    w.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
