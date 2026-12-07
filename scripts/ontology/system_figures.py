"""Figures for the 病態軸 layer — heatmaps of the system×organ matrix, the
patient burden fingerprint, and the cohort matrix.

matplotlib only (no plotly). Uses the 'Agg' backend so it runs headless in
the pipeline, and picks up an installed CJK font so Japanese axis labels
render instead of tofu. Every entry point is defensive: a missing font or a
matplotlib import error returns None rather than raising, so figure
generation never breaks report generation.
"""
from __future__ import annotations
import os

_READY = None  # tri-state: None=untried, True/False=outcome


def _setup():
    """Configure matplotlib (Agg + CJK font). Returns the pyplot module or None."""
    global _READY
    if _READY is False:
        return None
    try:
        import matplotlib
        matplotlib.use('Agg')
        from matplotlib import font_manager
        import matplotlib.pyplot as plt
        # Find a CJK-capable font already on the system.
        candidates = [
            'Noto Sans CJK JP', 'Noto Serif CJK JP', 'BIZ UDGothic',
            'BIZ UDPGothic', 'IPAGothic', 'TakaoGothic', 'VL Gothic',
        ]
        have = {f.name for f in font_manager.fontManager.ttflist}
        chosen = next((c for c in candidates if c in have), None)
        if chosen is None:
            # try registering common font files directly
            for path in ('/home/user/.local/share/fonts/BIZUDGothic-Bold.ttf',
                         '/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc',
                         '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'):
                if os.path.exists(path):
                    try:
                        font_manager.fontManager.addfont(path)
                        chosen = font_manager.FontProperties(fname=path).get_name()
                        break
                    except Exception:
                        continue
        if chosen:
            plt.rcParams['font.family'] = chosen
        plt.rcParams['axes.unicode_minus'] = False
        _READY = True
        return plt
    except Exception:
        _READY = False
        return None


def _short(label):
    """'結合組織・細胞外基質系 (collagen / ...)' → '結合組織・細胞外基質系'."""
    return str(label).split(' (')[0]


def organ_matrix_heatmap(cells, out_png, title='病態軸 × 臓器 収束マップ'):
    """cells: {system_label: {organ_label: set(genes)}} → heatmap PNG.
    Rows = system axes, Cols = organs, value = unique gene count."""
    plt = _setup()
    if plt is None or not cells:
        return None
    import numpy as np
    systems = sorted(cells.keys(),
                     key=lambda s: -len(set().union(*cells[s].values())) if cells[s] else 0)
    organs = []
    for row in cells.values():
        for o in row:
            if o not in organs:
                organs.append(o)
    mat = np.array([[len(cells[s].get(o, ())) for o in organs] for s in systems], dtype=float)
    fig, ax = plt.subplots(figsize=(max(6, 0.8 * len(organs) + 3), max(3, 0.6 * len(systems) + 1.5)))
    im = ax.imshow(mat, cmap='YlGn', aspect='auto')
    ax.set_xticks(range(len(organs)))
    ax.set_xticklabels([_short(o) for o in organs], rotation=45, ha='right', fontsize=8)
    ax.set_yticks(range(len(systems)))
    ax.set_yticklabels([_short(s) for s in systems], fontsize=8)
    for i in range(len(systems)):
        for j in range(len(organs)):
            v = int(mat[i, j])
            if v:
                ax.text(j, i, v, ha='center', va='center', fontsize=8,
                        color='white' if v >= mat.max() * 0.6 else 'black')
    ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.7, label='candidate genes')
    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    return out_png


def burden_barh(burden_rows, out_png, title='病態軸 負荷フィンガープリント'):
    """burden_rows: list of dicts with system_axis/burden_weight/leading → barh PNG."""
    plt = _setup()
    if plt is None or not burden_rows:
        return None
    rows = sorted(burden_rows, key=lambda r: r.get('burden_weight', 0))
    labels = [_short(r['system_axis']) for r in rows]
    weights = [r.get('burden_weight', 0) for r in rows]
    colors = ['#B7950B' if r.get('leading') else '#117864' for r in rows]
    fig, ax = plt.subplots(figsize=(7, max(2.5, 0.5 * len(rows) + 1)))
    ax.barh(range(len(rows)), weights, color=colors)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel('burden weight (evidence-weighted)', fontsize=8)
    ax.set_title(title, fontsize=10)
    for i, (w, r) in enumerate(zip(weights, rows)):
        tag = ' ★' if r.get('leading') else ''
        ax.text(w, i, f' {w}{tag}', va='center', fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    return out_png


def cohort_heatmap(samples, axes, data, out_png, title='コホート: 患者 × 病態軸'):
    """samples: list of ids; axes: list of axis labels;
    data: {sample: {axis: {'weight':float,'leading':bool}}} → heatmap PNG."""
    plt = _setup()
    if plt is None or not samples or not axes:
        return None
    import numpy as np
    mat = np.array([[data.get(s, {}).get(a, {}).get('weight', 0) for a in axes]
                    for s in samples], dtype=float)
    fig, ax = plt.subplots(figsize=(max(6, 0.7 * len(axes) + 3), max(3, 0.4 * len(samples) + 1.5)))
    im = ax.imshow(mat, cmap='YlGnBu', aspect='auto')
    ax.set_xticks(range(len(axes)))
    ax.set_xticklabels([_short(a) for a in axes], rotation=45, ha='right', fontsize=8)
    ax.set_yticks(range(len(samples)))
    ax.set_yticklabels(samples, fontsize=7)
    for i, s in enumerate(samples):
        for j, a in enumerate(axes):
            if data.get(s, {}).get(a, {}).get('leading'):
                ax.text(j, i, '★', ha='center', va='center', fontsize=8, color='#922B21')
    ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.7, label='burden weight')
    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    return out_png
