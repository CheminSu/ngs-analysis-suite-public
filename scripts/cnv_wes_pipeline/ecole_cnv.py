#!/usr/bin/env python3
"""ECOLE-style per-exon transformer CNV caller for WES read-depth.

Faithful re-implementation of the inductive bias of ECOLE (Mandiracioglu,
Ozden, Kaynar, Yilmaz, Alkan & Cicek, *Nat Commun* 2024;15:132): treat the
ordered exons of a chromosome as a sequence, let a Transformer encoder attend
across neighbouring exons (CNVs span consecutive exons), and classify EACH exon
into {neutral, deletion, duplication}. ECOLE trains on high-confidence calls
(the paper uses matched WGS); here labels come from a labels TSV — in the
pipeline, the high-confidence read-depth consensus segments serve as the label
source, exactly mirroring "train on high-confidence calls".

This module is OPTIONAL and the only part of the package that needs PyTorch; the
core pipeline stays torch-free and simply ingests ECOLE *output* through the
existing confirmation/verdict interface. Two entry points:

  * train / predict on normalized_bins.tsv (architecture below), and
  * load_ecole_calls(): adapter for a real (published/trained) ECOLE per-exon
    output file, converted to the pipeline's verdict schema.

CLI:
    python ecole_cnv.py train   --bins bins.tsv --labels labels.tsv --out model.pt
    python ecole_cnv.py predict --bins bins.tsv --model model.pt --out ecole_calls.tsv
"""
from __future__ import annotations

import argparse
import logging
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

log = logging.getLogger('cnv_wes.ecole')

# Per-exon features taken from normalized_bins.tsv (the signals ECOLE derives
# from read depth). Order is fixed — the model's input projection depends on it.
FEATURES = ['log2_ratio_gc_corrected', 'log2_ratio_raw', 'z_score', 'weight', 'log_norm_count']
CLASSES = ['neutral', 'DEL', 'DUP']          # 0, 1, 2
WINDOW = 64                                   # exons attended jointly
_CHR_ORDER = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']


def _require_torch():
    try:
        import torch  # noqa: F401
        return __import__('torch')
    except Exception as ex:  # pragma: no cover
        raise ImportError(
            'ecole_cnv needs PyTorch (`pip install torch`). The core pipeline does '
            'not; only ECOLE train/predict do.') from ex


def resolve_device(device: Optional[str] = None):
    """Pick the compute device: explicit > CUDA GPU > Apple MPS > CPU."""
    torch = _require_torch()
    if device:
        return torch.device(device)
    if torch.cuda.is_available():
        return torch.device('cuda')
    if getattr(torch.backends, 'mps', None) is not None and torch.backends.mps.is_available():
        return torch.device('mps')
    return torch.device('cpu')


def _norm_chrom(c: str) -> str:
    c = str(c).strip()
    if not c.lower().startswith('chr'):
        c = 'chr' + c
    return 'chr' + c[3:].upper() if c[3:].upper() in ('X', 'Y', 'M', 'MT') else c


# ════════════════════════════════════════════════════════════════════════════
# Featurization
# ════════════════════════════════════════════════════════════════════════════
def featurize_bins(bins: pd.DataFrame) -> pd.DataFrame:
    """Add derived feature columns; fill missing with neutral values."""
    df = bins.copy()
    df['chrom'] = df['chrom'].map(_norm_chrom)
    if 'norm_count' in df.columns:
        df['log_norm_count'] = np.log1p(pd.to_numeric(df['norm_count'], errors='coerce').fillna(0.0))
    else:
        df['log_norm_count'] = 0.0
    for c in FEATURES:
        if c not in df.columns:
            df[c] = 0.0
        df[c] = pd.to_numeric(df[c], errors='coerce').fillna(0.0)
    return df


def _standardize(mat: np.ndarray, stats: Optional[Tuple[np.ndarray, np.ndarray]] = None
                 ) -> Tuple[np.ndarray, Tuple[np.ndarray, np.ndarray]]:
    if stats is None:
        mu = mat.mean(axis=0)
        sd = mat.std(axis=0)
        sd[sd < 1e-6] = 1.0
        stats = (mu, sd)
    mu, sd = stats
    return (mat - mu) / sd, stats


def _sequences(df: pd.DataFrame, label_map: Optional[Dict] = None
               ) -> List[Tuple[pd.DataFrame, np.ndarray, Optional[np.ndarray]]]:
    """Yield (exon_rows, feature_matrix, label_vector|None) per (sample, chrom),
    sorted by genomic position."""
    out = []
    for (sid, chrom), g in df.groupby(['sample_id', 'chrom']):
        g = g.sort_values('start').reset_index(drop=True)
        feats = g[FEATURES].to_numpy(dtype=np.float32)
        labels = None
        if label_map is not None:
            labels = np.array([label_map.get((sid, chrom, int(s), int(e)), 0)
                               for s, e in zip(g['start'], g['end'])], dtype=np.int64)
        out.append((g, feats, labels))
    return out


def _label_map_from_segments(seg: pd.DataFrame, bins: pd.DataFrame) -> Dict:
    """Per-exon labels from segment calls: every exon inside a DEL/DUP segment
    inherits that class (ECOLE-style high-confidence labels)."""
    lab: Dict = {}
    if seg is None or seg.empty:
        return lab
    b = bins.copy()
    b['chrom'] = b['chrom'].map(_norm_chrom)
    for _, s in seg.iterrows():
        if s.get('cnv_type') not in ('DEL', 'DUP'):
            continue
        cls = 1 if s['cnv_type'] == 'DEL' else 2
        m = b[(b['sample_id'] == s['sample_id']) & (b['chrom'] == _norm_chrom(s['chrom'])) &
              (b['start'] >= s['start']) & (b['end'] <= s['end'])]
        for _, r in m.iterrows():
            lab[(s['sample_id'], _norm_chrom(s['chrom']), int(r['start']), int(r['end']))] = cls
    return lab


# ════════════════════════════════════════════════════════════════════════════
# Model
# ════════════════════════════════════════════════════════════════════════════
def build_model(d_model: int = 32, nhead: int = 2, nlayers: int = 2, dim_ff: int = 64):
    """ECOLE-style Transformer encoder over an exon sequence → per-exon 3 classes."""
    torch = _require_torch()
    import torch.nn as nn

    class ECOLETransformer(nn.Module):
        def __init__(self):
            super().__init__()
            self.proj = nn.Linear(len(FEATURES), d_model)
            self.pos = nn.Parameter(torch.zeros(1, WINDOW, d_model))
            enc = nn.TransformerEncoderLayer(d_model=d_model, nhead=nhead,
                                             dim_feedforward=dim_ff, batch_first=True,
                                             dropout=0.1)
            self.encoder = nn.TransformerEncoder(enc, num_layers=nlayers,
                                                 enable_nested_tensor=False)
            self.head = nn.Linear(d_model, len(CLASSES))

        def forward(self, x, mask=None):                    # x: (B, L, F)
            h = self.proj(x) + self.pos[:, :x.shape[1], :]
            h = self.encoder(h, src_key_padding_mask=mask)  # mask: (B, L) True=pad
            return self.head(h)                             # (B, L, 3)

    return ECOLETransformer()


def _windows(feats: np.ndarray, labels: Optional[np.ndarray], window: int = WINDOW):
    """Split an exon sequence into non-overlapping padded windows."""
    n = len(feats)
    for a in range(0, max(n, 1), window):
        b = min(a + window, n)
        f = np.zeros((window, len(FEATURES)), dtype=np.float32)
        f[:b - a] = feats[a:b]
        pad = np.ones(window, dtype=bool)
        pad[:b - a] = False
        lab = None
        if labels is not None:
            lab = np.zeros(window, dtype=np.int64)
            lab[:b - a] = labels[a:b]
        yield a, b, f, pad, lab


# ════════════════════════════════════════════════════════════════════════════
# Train / Predict
# ════════════════════════════════════════════════════════════════════════════
def train_ecole(bins: pd.DataFrame, label_map: Dict, epochs: int = 40,
                lr: float = 1e-3, seed: int = 0, model=None, device: Optional[str] = None):
    """Supervised training over exon-windows. Returns (model, feature_stats).
    Uses GPU (CUDA/MPS) automatically when available; pass device to override."""
    torch = _require_torch()
    import torch.nn as nn
    torch.manual_seed(seed)
    dev = resolve_device(device)
    log.info('ECOLE training on device: %s', dev)
    df = featurize_bins(bins)
    seqs = _sequences(df, label_map)
    all_feat = np.concatenate([f for _, f, _ in seqs], axis=0) if seqs else np.zeros((1, len(FEATURES)), np.float32)
    _, stats = _standardize(all_feat)

    X, M, Y = [], [], []
    for _, feats, labels in seqs:
        feats_std, _ = _standardize(feats, stats)
        for _, _, f, pad, lab in _windows(feats_std, labels):
            X.append(f); M.append(pad); Y.append(lab)
    X = torch.tensor(np.stack(X)).to(dev)
    M = torch.tensor(np.stack(M)).to(dev)
    Y = torch.tensor(np.stack(Y)).to(dev)

    # class weights — CNV exons are rare
    counts = np.bincount(Y[~M].cpu().numpy(), minlength=3).astype(np.float64)
    w = torch.tensor((counts.sum() / (3 * np.maximum(counts, 1))), dtype=torch.float32).to(dev)

    model = (model or build_model()).to(dev)
    opt = torch.optim.Adam(model.parameters(), lr=lr)
    lossf = nn.CrossEntropyLoss(weight=w, reduction='none')
    model.train()
    # ミニバッチ学習 — 全window一括 (~46万window) はattentionでOOMする
    # (100検体コホート学習で実測: 10.67GiB確保失敗)
    bs = 8192
    n = X.shape[0]
    for ep in range(epochs):
        perm = torch.randperm(n, device=X.device)
        ep_loss, n_steps = 0.0, 0
        for i in range(0, n, bs):
            idx = perm[i:i + bs]
            xb, mb, yb = X[idx], M[idx], Y[idx]
            opt.zero_grad()
            logits = model(xb, mask=mb)                 # (b, L, 3)
            loss = lossf(logits.reshape(-1, 3), yb.reshape(-1))
            loss = (loss * (~mb).reshape(-1).float()).sum() / (~mb).sum().clamp(min=1)
            loss.backward(); opt.step()
            ep_loss += float(loss); n_steps += 1
        logging.info('epoch %d/%d loss=%.4f', ep + 1, epochs, ep_loss / max(1, n_steps))
    model.eval()
    return model.to('cpu'), stats


def predict_ecole(bins: pd.DataFrame, model, stats, device: Optional[str] = None) -> pd.DataFrame:
    """Per-exon predictions: returns bins rows + pred_class / p_neutral/p_del/p_dup.
    Runs on GPU automatically when available."""
    torch = _require_torch()
    dev = resolve_device(device)
    model = model.to(dev)
    df = featurize_bins(bins)
    rows = []
    with torch.no_grad():
        for g, feats, _ in _sequences(df):
            feats_std, _ = _standardize(feats, stats)
            preds = np.zeros(len(g), dtype=np.int64)
            probs = np.zeros((len(g), 3), dtype=np.float32)
            for a, b, f, pad, _ in _windows(feats_std, None):
                logits = model(torch.tensor(f[None]).to(dev), mask=torch.tensor(pad[None]).to(dev))
                p = torch.softmax(logits[0], dim=-1).cpu().numpy()
                preds[a:b] = p[:b - a].argmax(axis=1)
                probs[a:b] = p[:b - a]
            gg = g.copy()
            gg['pred_class'] = [CLASSES[i] for i in preds]
            gg['p_neutral'], gg['p_del'], gg['p_dup'] = probs[:, 0], probs[:, 1], probs[:, 2]
            rows.append(gg)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def predictions_to_verdicts(pred: pd.DataFrame) -> pd.DataFrame:
    """Merge consecutive same-class DEL/DUP exons into segments and emit the
    pipeline verdict schema: sample_id, chrom, start, end, verdict, prob, caller."""
    cols = ['sample_id', 'chrom', 'start', 'end', 'cnv_type', 'verdict', 'prob', 'caller']
    if pred is None or pred.empty:
        return pd.DataFrame(columns=cols)
    out = []
    for (sid, chrom), g in pred.groupby(['sample_id', 'chrom']):
        g = g.sort_values('start').reset_index(drop=True)
        run = None
        for _, r in g.iterrows():
            cls = r['pred_class']
            p = r['p_del'] if cls == 'DEL' else r['p_dup'] if cls == 'DUP' else 0.0
            if cls in ('DEL', 'DUP'):
                if run and run['cnv_type'] == cls:
                    run['end'] = int(r['end']); run['probs'].append(float(p))
                else:
                    if run:
                        out.append(run)
                    run = {'sample_id': sid, 'chrom': chrom, 'start': int(r['start']),
                           'end': int(r['end']), 'cnv_type': cls, 'probs': [float(p)]}
            elif run:
                out.append(run); run = None
        if run:
            out.append(run)
    recs = [{'sample_id': r['sample_id'], 'chrom': r['chrom'], 'start': r['start'],
             'end': r['end'], 'cnv_type': r['cnv_type'], 'verdict': 'keep',
             'prob': round(float(np.mean(r['probs'])), 3), 'caller': 'ecole'} for r in out]
    return pd.DataFrame(recs, columns=cols)


def load_ecole_calls(path: str) -> pd.DataFrame:
    """Adapter for an ECOLE output file → pipeline verdict schema. Accepts BOTH
    the raw per-exon ECOLE prediction format (flexible column names) AND an
    already-merged verdict table (this module's `predict` output)."""
    df = pd.read_csv(path, sep='\t')
    cols = set(df.columns)
    # already in verdict form (merged blocks) → pass through, just normalise
    if 'pred_class' not in cols and {'chrom', 'start', 'end'} <= cols and ('cnv_type' in cols or 'verdict' in cols):
        df['chrom'] = df['chrom'].map(_norm_chrom)
        if 'verdict' not in cols:
            df['verdict'] = 'keep'
        if 'prob' not in cols:
            df['prob'] = 1.0
        if 'caller' not in cols:
            df['caller'] = 'ecole'
        return df
    ren = {}
    for cand, dst in [('sample', 'sample_id'), ('Sample', 'sample_id'),
                      ('Chr', 'chrom'), ('chr', 'chrom'), ('chromosome', 'chrom'),
                      ('Start', 'start'), ('End', 'end'),
                      ('prediction', 'pred_class'), ('Prediction', 'pred_class'),
                      ('call', 'pred_class'), ('score', 'prob'), ('Probability', 'prob')]:
        if cand in df.columns and dst not in df.columns:
            ren[cand] = dst
    df = df.rename(columns=ren)
    if 'chrom' in df.columns:
        df['chrom'] = df['chrom'].map(_norm_chrom)
    # normalize prediction labels → DEL/DUP/neutral
    if 'pred_class' in df.columns:
        def _m(v):
            s = str(v).upper()
            if 'DEL' in s or s in ('1', 'LOSS'):
                return 'DEL'
            if 'DUP' in s or s in ('2', 'GAIN'):
                return 'DUP'
            return 'neutral'
        df['pred_class'] = df['pred_class'].map(_m)
        for c, p in [('p_del', 'DEL'), ('p_dup', 'DUP'), ('p_neutral', 'neutral')]:
            if c not in df.columns:
                df[c] = (df['pred_class'] == p).astype(float)
    return predictions_to_verdicts(df)


# ════════════════════════════════════════════════════════════════════════════
# CLI
# ════════════════════════════════════════════════════════════════════════════
def _save(model, stats, path):
    torch = _require_torch()
    torch.save({'state_dict': model.state_dict(), 'mu': stats[0], 'sd': stats[1]}, path)


def _load(path):
    torch = _require_torch()
    ckpt = torch.load(path, weights_only=False)
    model = build_model()
    model.load_state_dict(ckpt['state_dict']); model.eval()
    return model, (np.asarray(ckpt['mu']), np.asarray(ckpt['sd']))


def main() -> None:
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')
    ap = argparse.ArgumentParser(description='ECOLE-style per-exon transformer CNV caller')
    sub = ap.add_subparsers(dest='cmd', required=True)
    t = sub.add_parser('train'); t.add_argument('--bins', required=True)
    t.add_argument('--labels', required=True, help='TSV: sample_id,chrom,start,end,state(DEL/DUP/neutral)')
    t.add_argument('--out', required=True); t.add_argument('--epochs', type=int, default=40)
    t.add_argument('--device', default=None, help='cuda / mps / cpu (auto-detect if omitted)')
    p = sub.add_parser('predict'); p.add_argument('--bins', required=True)
    p.add_argument('--model', required=True); p.add_argument('--out', required=True)
    p.add_argument('--device', default=None, help='cuda / mps / cpu (auto-detect if omitted)')
    args = ap.parse_args()
    log.info('compute device: %s', resolve_device(args.device))
    if args.cmd == 'train':
        bins = pd.read_csv(args.bins, sep='\t', dtype={'sample_id': str, 'target_id': str}, low_memory=False)
        lab = pd.read_csv(args.labels, sep='\t', dtype={'sample_id': str})
        lab['chrom'] = lab['chrom'].map(_norm_chrom)
        lm = {(r['sample_id'], r['chrom'], int(r['start']), int(r['end'])):
              (1 if str(r['state']).upper().startswith('DEL') else 2 if str(r['state']).upper().startswith('DUP') else 0)
              for _, r in lab.iterrows()}
        model, stats = train_ecole(bins, lm, epochs=args.epochs, device=args.device)
        _save(model, stats, args.out)
        log.info('Trained ECOLE model → %s', args.out)
    else:
        bins = pd.read_csv(args.bins, sep='\t', dtype={'sample_id': str, 'target_id': str}, low_memory=False)
        model, stats = _load(args.model)
        pred = predict_ecole(bins, model, stats, device=args.device)
        predictions_to_verdicts(pred).to_csv(args.out, sep='\t', index=False)
        log.info('ECOLE predictions → %s', args.out)


if __name__ == '__main__':
    main()
