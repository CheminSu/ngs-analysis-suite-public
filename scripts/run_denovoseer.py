#!/usr/bin/env python3
"""run_denovoseer.py — DeNovoSeer (de novo変異病原性予測) の推論アダプタ。

DeNovoSeer (Qiu R, et al. Brief Bioinform 2026;
https://github.com/dadaxiaoxiao2333/DeNovoSeer) の学習済みチェックポイント
(10 seed ensemble) で、de novo 変異の病原性スコアを付与する。

⚠ EXPERIMENTAL — 臨床報告への直接使用禁止:
  公式実装は前処理の MinMaxScaler を学習データ上で fit しており保存していない。
  本アダプタは (A) 事前構築済み305特徴量CSVを渡す --features モード (忠実) と、
  (B) ANNOVAR multianno から dbNSFP 系特徴量サブセットを構築しバッチ内で
  min-max スケールする --annovar-txt モード (近似; 欠損特徴量は0.5補完) を提供する。
  (B) は原論文の特徴量パリティが未検証であり、スコアは候補の粗い優先順位付け
  以上の意味を持たない。出力に特徴量カバレッジ率を必ず併記する。

使い方:
  # トリオ: slivar de novo VCF を ANNOVAR 注釈してからスコアリング
  conda run -n denovoseer python3 run_denovoseer.py \
      --annovar-txt denovo.hg38_multianno.txt --out-dir out/ --sample SAMPLE01
  # 事前構築済み特徴量CSV (305列, 学習時と同順) がある場合
  conda run -n denovoseer python3 run_denovoseer.py --features feats.csv --out-dir out/
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

DNS_DIR = os.environ.get('DENOVOSEER_DIR', '/home/user/NGS/tools/DeNovoSeer')
FEATURE_DIM = 304  # チェックポイント実測 (reconstructor出力304; notebook既定305は学習時と不一致)


class SemiSupervisedHybridCNNIDCNN(nn.Module):
    """公式実装 (DeNovoSeer.ipynb) のモデル定義の忠実コピー。"""

    def __init__(self, input_channels=1, num_classes=2, feature_dim=FEATURE_DIM):
        super().__init__()
        self.feature_extractor = nn.Sequential(
            nn.Conv1d(input_channels, 64, 3, padding=1), nn.BatchNorm1d(64), nn.ReLU(), nn.MaxPool1d(2),
            nn.Conv1d(64, 128, 3, padding=1), nn.BatchNorm1d(128), nn.ReLU(), nn.MaxPool1d(2),
            nn.Conv1d(128, 256, 3, padding=1, dilation=1), nn.BatchNorm1d(256), nn.ReLU(),
            nn.Conv1d(256, 256, 3, padding=2, dilation=2), nn.BatchNorm1d(256), nn.ReLU(),
            nn.Conv1d(256, 256, 3, padding=4, dilation=4), nn.BatchNorm1d(256), nn.ReLU(),
            nn.Conv1d(256, 256, 3, padding=8, dilation=8), nn.BatchNorm1d(256), nn.ReLU(),
            nn.AdaptiveAvgPool1d(1), nn.Flatten(), nn.Linear(256, 128), nn.ReLU())
        self.classifier = nn.Sequential(nn.Dropout(0.5), nn.Linear(128, num_classes))
        self.reconstructor = nn.Sequential(
            nn.Linear(128, 256), nn.ReLU(), nn.Linear(256, input_channels * feature_dim))
        self.projection_head = nn.Sequential(
            nn.Linear(128, 128), nn.ReLU(), nn.Linear(128, 64))

    def forward(self, x):
        return self.classifier(self.feature_extractor(x))


def load_ensemble(dns_dir):
    ckpts = sorted(glob.glob(os.path.join(dns_dir, 'best_model', 'best_model_seed*.pth')))
    if not ckpts:
        sys.exit(f'ERROR: チェックポイントが無い ({dns_dir}/best_model) — install_denovoseer.sh を実行')
    models = []
    for c in ckpts:
        m = SemiSupervisedHybridCNNIDCNN()
        m.load_state_dict(torch.load(c, map_location='cpu', weights_only=True))
        m.eval()
        models.append(m)
    return models


def predict(models, X):
    """X: (n, 305) float32 [0,1]スケール想定 → ensemble平均の病原性確率 (n,)"""
    t = torch.tensor(X, dtype=torch.float32).unsqueeze(1)
    probs = []
    with torch.no_grad():
        for m in models:
            probs.append(torch.softmax(m(t), dim=1)[:, 1].numpy())
    return np.mean(probs, axis=0), np.std(probs, axis=0)


def features_from_annovar(txt, feature_list_path):
    """ANNOVAR multianno (dbnsfp47a + gnomad41 プロトコル) から利用可能な
    特徴量サブセットを構築する。原論文305特徴量のうち multianno に存在する
    列のみ使用し、残りは 0.5 補完。バッチ内 min-max スケール (近似)。"""
    df = pd.read_csv(txt, sep='\t', low_memory=False)
    wanted = []
    with open(feature_list_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.endswith(':'):
                continue
            wanted.extend([w.strip() for w in line.split(',') if w.strip()])
    # multianno 側の列名ゆらぎ吸収 (例: CADD_raw ↔ CADD_raw)
    present = [w for w in wanted if w in df.columns]
    X = np.full((len(df), FEATURE_DIM), 0.5, dtype=np.float32)
    for j, w in enumerate(wanted[:FEATURE_DIM]):
        if w not in df.columns:
            continue
        col = pd.to_numeric(df[w].replace('.', np.nan), errors='coerce')
        lo, hi = col.min(), col.max()
        if pd.isna(lo) or hi == lo:
            continue
        X[:, j] = ((col - lo) / (hi - lo)).fillna(0.5).to_numpy(dtype=np.float32)
    coverage = len(present) / max(1, len(wanted))
    meta_cols = [c for c in ('Chr', 'Start', 'End', 'Ref', 'Alt', 'Gene.refGene',
                             'Func.refGene', 'ExonicFunc.refGene', 'AAChange.refGene',
                             'REVEL_score', 'AM_score', 'AlphaMissense_score',
                             'gnomad41_exome_AF', 'gnomad41_genome_AF',
                             'CLNSIG', 'CLNDN') if c in df.columns]
    meta = df[meta_cols].copy()
    return X, meta, coverage, len(present), len(wanted)


def main():
    ap = argparse.ArgumentParser(description='DeNovoSeer inference adapter (EXPERIMENTAL)')
    ap.add_argument('--features', help='事前構築済み305特徴量CSV (忠実モード)')
    ap.add_argument('--annovar-txt', help='ANNOVAR multianno.txt (近似モード)')
    ap.add_argument('--out-dir', default='denovoseer_out')
    ap.add_argument('--sample', default='sample')
    ap.add_argument('--dns-dir', default=DNS_DIR)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    models = load_ensemble(args.dns_dir)
    print(f'[denovoseer] ensemble: {len(models)} checkpoints')

    if args.features:
        df = pd.read_csv(args.features)
        num = df.select_dtypes(include=[np.number])
        if num.shape[1] != FEATURE_DIM:
            sys.exit(f'ERROR: 数値特徴量 {num.shape[1]} 列 (要 {FEATURE_DIM})')
        X = num.to_numpy(dtype=np.float32)
        meta = df[[c for c in df.columns if c not in num.columns]]
        mode, coverage = 'faithful', 1.0
    elif args.annovar_txt:
        flist = os.path.join(args.dns_dir, 'Feature categories used in DeNovoSeer.txt')
        X, meta, coverage, n_present, n_wanted = features_from_annovar(args.annovar_txt, flist)
        mode = 'approx'
        print(f'[denovoseer] ⚠ 近似モード: 特徴量カバレッジ {n_present}/{n_wanted} ({coverage:.0%})')
    else:
        sys.exit('ERROR: --features か --annovar-txt を指定')

    prob, std = predict(models, X)
    out = meta.copy()
    # 位置/遺伝子ベース注釈 (SpliceAI事前計算・ToMMo 61KJPN・HGMD・OMIM/MOI)
    try:
        import annot_lookups as AL
        if {'Chr', 'Start', 'Ref', 'Alt'} <= set(out.columns):
            out['SpliceAI'] = [AL.spliceai_max_ds(r['Chr'], r['Start'], r['Ref'], r['Alt'])
                               for _, r in out.iterrows()]
            out['ToMMo_AF'] = [AL.tommo_af(r['Chr'], r['Start'], r['Ref'], r['Alt'])
                               for _, r in out.iterrows()]
            out['HGMD'] = [AL.hgmd_class(r['Chr'], r['Start'], r['Ref'], r['Alt'])
                           for _, r in out.iterrows()]
        if 'Gene.refGene' in out.columns:
            omim_moi = [AL.gene_omim_moi(g) for g in out['Gene.refGene']]
            out['OMIM_Disease'] = [d[:60] for d, _ in omim_moi]
            out['MOI'] = [m[:30] for _, m in omim_moi]
    except Exception as e:  # noqa: BLE001
        print(f'[denovoseer] 注釈ルックアップスキップ: {e}')
    out['DeNovoSeer_score'] = np.round(prob, 4)
    out['DeNovoSeer_sd'] = np.round(std, 4)
    out['DeNovoSeer_mode'] = mode
    out['Feature_coverage'] = f'{coverage:.0%}'
    out = out.sort_values('DeNovoSeer_score', ascending=False)
    tsv = os.path.join(args.out_dir, f'{args.sample}_denovoseer.tsv')
    out.to_csv(tsv, sep='\t', index=False)
    try:
        out.to_excel(os.path.join(args.out_dir, f'{args.sample}_DeNovoSeer.xlsx'), index=False)
    except Exception:
        pass
    print(f'[denovoseer] wrote {tsv} ({len(out)} variants)')
    if mode == 'approx':
        print('[denovoseer] ⚠ EXPERIMENTAL: 特徴量パリティ未検証。候補の粗い優先順位付け用途に限る')


if __name__ == '__main__':
    main()
