#!/usr/bin/env python3
"""手法台帳 (Exome CNV 解析更新ガイド 2026-09 §4/§8/§9 準拠)。
status は check() で実機確認して埋める。'inhouse' = 本リポジトリに実装済、'installed' = 外部ツール実行可、
'cloned' = コード取得済で環境未構築、'code_unavailable' = CLI 無し/ノートブックのみ。"""
import os, shutil, subprocess

TOOLS = os.environ.get('NGS_TOOLS_DIR', '/home/user/NGS/tools')
CONDA = os.environ.get('CONDA_ROOT', '/home/user/miniconda3')


def _conda_env(name):
    return os.path.isdir(os.path.join(CONDA, 'envs', name))


def _docker_image(tag):
    try:
        r = subprocess.run(['docker', 'image', 'inspect', tag], capture_output=True, text=True, timeout=30)
        return r.returncode == 0
    except Exception:
        return False


def _r_pkg(pkg, rscript=f'{CONDA}/bin/Rscript'):
    try:
        r = subprocess.run([rscript, '-e', f'cat(requireNamespace("{pkg}", quietly=TRUE))'], capture_output=True, text=True, timeout=120)
        return 'TRUE' in r.stdout
    except Exception:
        return False


METHODS = {
    # ── 標準構成 (§4) — 本リポジトリ実装済 ──
    'gcnv': dict(name='GATK-gCNV', year=2023, kind='caller (確率モデル)', peer='査読済', refs=[3, 4, 29],
                 role='標準第一候補。COHORT≥100 検体が前提。BML PoN v2 (10 検体) は未学習 → BML は ExomeDepth/standalone 主体',
                 inhouse='nextflow/modules/local/gatk_gcnv.nf (COHORT/CASE_SCATTERED; Twist v3 / S001-100 モデルのみ)',
                 check=lambda: 'inhouse'),
    'exomedepth': dict(name='ExomeDepth', year=2012, kind='caller (beta-binomial, 参照相関選択)', peer='査読済', refs=[7],
                       role='少数参照で運用可 → BML の主 caller の一つ', inhouse='scripts/run_exomedepth.R / modules/local/exomedepth.nf', check=lambda: 'inhouse'),
    'clincnv': dict(name='ClinCNV', year=2019, kind='caller (多検体深度)', peer='査読済', refs=[13, 18],
                    role='比較 caller。推奨 ~40 検体同一条件 → BML v2 では OFF', inhouse='modules/local/clincnv.nf', check=lambda: 'inhouse'),
    'cnvkit': dict(name='CNVkit', year=2016, kind='caller/可視化', peer='査読済', refs=[10],
                   role='波形・広域の補助。2026-09-05 参照を coverage 由来に修正', inhouse='modules/local/cnvkit.nf', check=lambda: 'inhouse'),
    'xhmm': dict(name='XHMM', year=2012, kind='caller (PCA+HMM)', peer='査読済', refs=[6],
                 role='補助。10 検体パネルでは PCA が信号を吸う (CNV 0 件が多い)', inhouse='scripts/run_xhmm_case.sh / modules/local/xhmm.nf', check=lambda: 'inhouse'),
    'standalone': dict(name='cnv_wes_pipeline (院内 read-depth)', year=2026, kind='caller (SVD denoise + CBS + BAF + ACMG)', peer='院内', refs=[],
                       role='BML 主解析。1bp プローブ統合・遺伝子スパン ACMG・BAF 矛盾降格 (2026-09-05)', inhouse='scripts/cnv_wes_pipeline/', check=lambda: 'inhouse'),
    # ── 2022–2025 (§8) ──
    'decont': dict(name='DECoNT', year=2022, kind='polisher (Bi-LSTM; 既存 caller の候補を補正)', peer='査読済', refs=[15],
                   role='偽陽性・目視負担の削減。評価軸: 確認に回す候補数・PPV・見逃し',
                   repo='https://github.com/ciceklab/DECoNT', license='学術無償 / 商用は要契約',
                   tool_dir=f'{TOOLS}/DECoNT', env='DECoNT_linux (Python 3.7 + TensorFlow 1.14 — 旧環境)',
                   inputs='XHMM .xcnv (run_xhmm_case.sh の *_xhmm_cnv_all.tsv) + 検体ごとの 1kb 窓深度 (sambamba depth window; utils/ に同梱バイナリ)',
                   install='conda env create -f {tool_dir}/DECoNT_linux.yml',
                   caveat='in silico confirmation は実験的確認の同義語ではない。pretrained は 1000G (Illumina) 由来',
                   check=lambda: 'installed' if _conda_env('DECoNT_linux') else ('cloned' if os.path.isdir(f'{TOOLS}/DECoNT') else 'not_installed')),
    'cnv_espresso': dict(name='CNV-espresso', year=2022, kind='in-silico 確認 (深度画像 + 転移学習 MobileNet)', peer='査読済', refs=[16],
                         role='小さな候補 (少数ターゲット) の確認。評価軸: PPV・見逃し',
                         repo='https://github.com/ShenLab/CNV-Espresso', license='GitHub LICENSE 参照',
                         tool_dir=f'{TOOLS}/CNV-Espresso', env='cnv_espresso (tensorflow, keras, sklearn, pysam, mosdepth)',
                         inputs='mosdepth --by windows (MAPQ30) → normalization → reference (相関参照) → images (XHMM .xcnv) → predict (model/*.h5)',
                         install='conda create -n cnv_espresso python=3.9 "tensorflow=2.15" "numpy=1.23" "pandas<2" scikit-learn matplotlib seaborn pillow pysam mosdepth pyvcf3 lockfile -c conda-forge -c bioconda  (pandas 2 は DataFrame.append 削除で参照が描かれず全 DUP 誤判定; TF 2.18/Keras3 は h5 不可)',
                         caveat='親子トリオ (遺伝/メンデルエラー) で学習。キット非依存とされるが院内確認が必要',
                         check=lambda: 'installed' if _conda_env('cnv_espresso') else ('cloned' if os.path.isdir(f'{TOOLS}/CNV-Espresso') else 'not_installed')),
    'ecole': dict(name='ECOLE', year=2024, kind='caller (Transformer, エクソン単位)', peer='査読済', refs=[19],
                  role='エクソン状態推定。評価軸: 未使用検体の DEL/DUP 別・exon 数別性能',
                  repo='https://github.com/ciceklab/ECOLE (公式) / 院内再実装 scripts/cnv_wes_pipeline/ecole_cnv.py', license='公式: 学術無償',
                  inhouse='ecole_cnv.py (PyTorch; 高信頼セグメントをラベルに院内学習が前提, 公式重みは未取込)',
                  inputs='normalized_bins.tsv (standalone 出力) + labels', install='pip install torch (院内版) / 公式: ECOLE リポジトリ + Zenodo 8202814 の重み',
                  caveat='真値定義 (matched WGS)・capture 差・単一 exon/未見領域への汎化を院内で確認',
                  check=lambda: 'inhouse'),
    'savvycnv': dict(name='SavvyCNV', year=2022, kind='off-target reads (大きな CNV)', peer='査読済', refs=[14],
                     role='広い領域・非コード部の救済。評価軸: off-target 量・領域別感度・境界不確かさ',
                     repo='https://github.com/rdemolgen/SavvySuite', inhouse='modules/local/savvycnv.nf (params.savvycnv_cohort_bincounts_dir 必須, 既定 OFF)',
                     inputs='コホートの bin counts (同一キット)', install='SavvySuite jar + Java',
                     caveat='off-target 量はキット依存 (Nanbyome BED 外は少ない)。WGS 相当にはならない',
                     tool_dir=f'{TOOLS}/SavvySuite',
                     check=lambda: 'installed' if (os.path.exists(f'{TOOLS}/SavvySuite/SavvyCNV.class') and os.path.exists(f'{TOOLS}/SavvySuite/htsjdk-2.24.1.jar')) else 'not_installed'),
    'offpeak': dict(name='OFF-PEAK', year=2024, kind='caller (on+off-target, LOO-PCA)', peer='査読済', refs=[20],
                    role='大きな CNV・標的外の手掛かり。評価軸: off-target 量・領域別感度',
                    repo='https://github.com/mquinodo/OFF-PEAK', license='GitHub 参照',
                    tool_dir=f'{TOOLS}/OFF-PEAK', env='bash + mosdepth + R (optparse, gplots, ExomeDepth, pROC, caTools)',
                    inputs='01 targets-processing (BED+FASTA) → 02 coverage-count (BAM リスト, mosdepth) → 03 OFF-PEAK.R (--databasefile data/data-hg38.RData)',
                    install='R パッケージ optparse gplots pROC caTools (ExomeDepth は導入済)',
                    caveat='~1 時間/10 検体。対照は同一キット (BML PoN v2 の 10 BAM を使用)。'
                           '【院内結果 2026-09-05】BML 13 検体: HQ 52〜153 件/検体 (96% が 1〜2 ターゲット, 他検体重複 0, ClinVar 病的 0)、'
                           '現行 High/ReviewRequired 320 件との一致 4 件 (≥10 ターゲットのみ)。注目遺伝子の単一エクソン欠失候補を HQ で検出 → '
                           'cnv_single_exon_check.py の契機。標準法の置換ではなく注目遺伝子の単一エクソン点検・大型 CNV の補助 (compare_offpeak.py)',
                    check=lambda: ('installed' if (os.path.isdir(f'{TOOLS}/OFF-PEAK') and _r_pkg('optparse') and _r_pkg('pROC') and _r_pkg('caTools') and _r_pkg('gplots'))
                                   else ('cloned' if os.path.isdir(f'{TOOLS}/OFF-PEAK') else 'not_installed'))),
    # ── 2026 (§9) ──
    'ml_exoncnv': dict(name='ML-ExonCNV', year=2026, kind='caller (XGBoost 多専門家アンサンブル, 14 特徴)', peer='査読済 (Brief Bioinform 2026-03-12)', refs=[22],
                       role='今年の新法で最優先の再現評価候補 (ガイド §9)。評価軸: 単一 exon DEL/DUP 内訳・院内 capture 移植性',
                       repo='https://github.com/chigenelaby/ML-ExonCNV', license='CC BY-NC 4.0 (非商用限定; 臨床検査の商用利用は別契約)',
                       tool_dir=f'{TOOLS}/ML-ExonCNV', env='Docker chigenelaby/mlexoncnv:1.0.0',
                       inputs='TSV: samplename / XX|XY / BAM / VCF.gz → control-build (対照 BAM 群) → CNV_calling (Manta 情報も内部利用)',
                       install='docker pull chigenelaby/mlexoncnv:1.0.0 (scripts/setup/install_mlexoncnv.sh)',
                       caveat='学習は qPCR 検証 22,364 exCNV (施設・キット非公開)。NA12878 は IDT v2 + DNBSEQ-T7。モザイク/breakpoint 報告を一般化しない。'
                              '【院内制約 2026-09-05】control-build は同性の対照が 12 検体以上ないと exon_lib1.txt を書かない '
                              '(scripts/mk_deplib_new.py: corr>=0.9 が 10 未満なら len(controls)>11 が必要)。BML PoN v2 (男 8/女 2) では構築不可 → '
                              '同一レシピ (alt-rescue) の対照を性別ごとに 12 以上集めてから再評価',
                       check=lambda: 'installed' if _docker_image('chigenelaby/mlexoncnv:1.0.0') else ('cloned' if os.path.isdir(f'{TOOLS}/ML-ExonCNV') else 'not_installed')),
    'cnn_att': dict(name='CNN-Att', year=2026, kind='classifier (CNN+attention, エクソン窓)', peer='査読済 (Sci Rep 2026-03-20)', refs=[23],
                    role='探索的比較。macro F1=0.83 はエクソン窓分類値で臨床イベント感度/PPV ではない',
                    repo='https://github.com/Ouhmouk-Maryem/CNN-Att', license='GitHub 参照',
                    tool_dir=f'{TOOLS}/CNN-Att', env='Python 3.9+ TensorFlow 2.x (Notebook のみ, CLI 無し)',
                    inputs='ECOLE 形式エクソン窓 (1002 深度トークン + 座標 + 染色体 one-hot); 重み model_checkpoint_*.weights.h5 同梱',
                    install='Notebook.ipynb を CLI 化する必要あり (未実装)',
                    caveat='論文本文: held-out に Rare (0–5%) 層の真 CNV 窓が存在しない → 稀な病的 CNV への適用は院内独立評価が必須',
                    check=lambda: 'code_unavailable(notebook_only)' if os.path.isdir(f'{TOOLS}/CNN-Att') else 'not_installed'),
    'cnrnn': dict(name='CN-RNN', year=2026, kind='caller (BiLSTM 深度 + MLP 領域特徴)', peer='プレプリント (bioRxiv 2026-05-15)', refs=[24],
                  role='探索的比較に留める (査読前)', repo='https://github.com/FeifeiXiao-lab/CN-RNN', license='GitHub 参照',
                  tool_dir=f'{TOOLS}/CN-RNN', env='cnrnn_env (conda: R/Bioconductor + TensorFlow 2.15)',
                  inputs='design matrix (SampleID, BamFileName, Type C/T) + FASTA + 100-mer mappability BigWig (zenodo 5521424); run_cnrnn.sh の CONFIG を置換',
                  install='conda env create -f {tool_dir}/cnrnn_full_environment.yml; wget hg38.fa.mappability_100bp.bw',
                  caveat='ASC 親子トリオで学習 (Mendelian rule)。査読前',
                  check=lambda: 'installed' if _conda_env('cnrnn_env') else ('cloned' if os.path.isdir(f'{TOOLS}/CN-RNN') else 'not_installed')),
}

NEW_METHOD_KEYS = ['decont', 'cnv_espresso', 'ecole', 'savvycnv', 'offpeak', 'ml_exoncnv', 'cnn_att', 'cnrnn']
EVAL_PRIORITY = ['ml_exoncnv', 'ecole', 'decont', 'cnv_espresso', 'offpeak', 'savvycnv', 'cnrnn', 'cnn_att']   # ガイド §9/§14-E


def status_table():
    rows = []
    for k, m in METHODS.items():
        try:
            st = m['check']()
        except Exception as e:  # noqa
            st = f'check_error:{e}'
        rows.append(dict(key=k, name=m['name'], year=m['year'], peer=m['peer'], kind=m['kind'], status=st, role=m['role']))
    return rows


if __name__ == '__main__':
    for r in status_table():
        print(f"{r['key']:13s} {r['name']:22s} {r['year']}  {r['status']:32s} {r['peer']}")
