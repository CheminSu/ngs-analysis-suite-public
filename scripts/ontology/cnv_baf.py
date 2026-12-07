"""B-allele-frequency (BAF) integration for CNV calls — VizCNV-style.

Read-depth callers (gCNV / ClinCNV / ExomeDepth / CNVkit) miss an orthogonal
signal that genotype data carries for free: the allele fraction of
heterozygous SNPs.

  * A real DELETION removes one allele → the region loses heterozygosity
    (het SNPs disappear, or the few called ones skew off 0.5). LOH ⇒ DEL
    confirmed.
  * A real DUPLICATION makes the region 3-copy → het SNPs split into two
    bands at ~1/3 and ~2/3 instead of 1/2. Banded BAF ⇒ DUP confirmed.
  * A read-depth call whose region keeps normal het SNPs at ~0.5 is NOT
    confirmed by BAF and is a stronger false-positive candidate.

This module loads genome-wide het-SNP BAF from the (pre-AF-filter) sample
VCF and scores each CNV region against it, adding an orthogonal confidence
layer. Methodology follows VizCNV (Du et al., Genome Medicine 2025) and the
read-depth + BAF integration it formalises.
"""
from __future__ import annotations
import bisect
import gzip

_HET_GT = {'0/1', '0|1', '1|0'}


def load_het_baf(vcf_path, min_dp=10, max_variants=4000000):
    """Parse a bgzipped VCF → ({chrom: sorted [(pos, baf)]}, het_per_Mb_genome).

    Only biallelic SNPs with a heterozygous genotype and total depth ≥ min_dp
    are kept. BAF = alt_AD / (ref_AD + alt_AD). Returns ({}, 0.0) on failure.
    """
    het = {}
    n_read = 0
    try:
        with gzip.open(vcf_path, 'rt') as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                n_read += 1
                if n_read > max_variants:
                    break
                f = line.rstrip('\n').split('\t')
                if len(f) < 10:
                    continue
                ref, alt = f[3], f[4]
                if len(ref) != 1 or len(alt) != 1:
                    continue  # SNPs only — indels are unreliable for BAF
                smp = f[9].split(':')
                if not smp or smp[0] not in _HET_GT:
                    continue
                fmt = f[8].split(':')
                try:
                    ad = smp[fmt.index('AD')].split(',')
                    r, a = int(ad[0]), int(ad[1])
                    if r + a < min_dp:
                        continue
                    baf = a / (r + a)
                except (ValueError, IndexError, ZeroDivisionError):
                    continue
                het.setdefault(f[0], []).append((int(f[1]), round(baf, 3)))
    except (OSError, EOFError):
        return {}, 0.0
    span_mb = 0.0
    total = 0
    for c in het:
        het[c].sort()
        total += len(het[c])
        span_mb += (het[c][-1][0] - het[c][0][0]) / 1e6 if len(het[c]) > 1 else 0
    density = total / span_mb if span_mb > 0 else 0.0
    return het, round(density, 2)


def baf_support(chrom, start, end, het_by_chrom, genome_density=0.0, svtype='', min_het=3):
    """Return (n_het, label) describing the BAF evidence for a CNV region.

    NOTE: tuned for EXOME data, where het SNPs are sparse (only in captured
    exons). The reliable WES signal is *contradiction* — a region carrying
    several clean het SNPs at ~0.5 is NOT hemizygous, so a DEL call there is a
    false-positive candidate. Absence of het SNPs is uninformative in WES (no
    capture ≠ LOH), so it is NOT scored as LOH (that over-calls on exome data;
    it would only be valid on WGS / VizCNV-style dense genotyping).

    Labels:
      'LOH-skew'     het SNPs skewed off 0.5 → consistent with DELETION
      '3copy'        het SNPs banded ~1/3 & ~2/3 → supports a DUPLICATION
      'het-retained' ≥min_het clean het at ~0.5 over a DEL → CONTRADICTS (FP)
      'neutral'      DUP region with het at ~0.5 → not confirmed
      'few_het'/'no_het' too few informative SNPs (uninformative in WES)
    """
    arr = het_by_chrom.get(chrom, [])
    lo = bisect.bisect_left(arr, (start, -1.0))
    hi = bisect.bisect_right(arr, (end, 2.0))
    sub = arr[lo:hi]
    n = len(sub)
    is_del = 'DEL' in (svtype or '').upper()

    if n == 0:
        return n, 'no_het'
    if n < min_het:
        return n, 'few_het'

    mean_dev = sum(abs(b - 0.5) for (_, b) in sub) / n
    if is_del:
        if mean_dev > 0.20:
            return n, 'LOH-skew'      # remaining het allele fractions pushed off 0.5
        if mean_dev < 0.10:
            return n, 'het-retained'  # clean 0.5 het → region is diploid → FP
        return n, 'ambiguous'
    # DUP: 3-copy het SNPs sit near 1/3 and 2/3 → |BAF-0.5| ≈ 0.17
    if 0.08 < mean_dev < 0.32:
        return n, '3copy'
    if mean_dev <= 0.08:
        return n, 'neutral'
    return n, 'ambiguous'


# Labels that positively corroborate the read-depth call vs contradict it.
CONFIRMING = {'LOH-skew', '3copy'}
CONTRADICTING = {'het-retained', 'neutral'}


# hg38 chromosome sizes (bp) for genome-wide layout.
_HG38 = {
    'chr1': 248956422, 'chr2': 242193529, 'chr3': 198295559, 'chr4': 190214555,
    'chr5': 181538259, 'chr6': 170805979, 'chr7': 159345973, 'chr8': 145138636,
    'chr9': 138394717, 'chr10': 133797422, 'chr11': 135086622, 'chr12': 133275309,
    'chr13': 114364328, 'chr14': 107043718, 'chr15': 101991189, 'chr16': 90338345,
    'chr17': 83257441, 'chr18': 80373285, 'chr19': 58617616, 'chr20': 64444167,
    'chr21': 46709983, 'chr22': 50818468, 'chrX': 156040895, 'chrY': 57227415,
}
_CHR_ORDER = list(_HG38.keys())


def _setup_plt():
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        return plt
    except Exception:
        return None


def load_cnr_log2(cnr_path, max_bins=400000):   # Nanbyome WES は 294,637 ビン (旧上限 200k では chr20-22/X/Y が欠けた, 2026-09-05)
    """Load CNVkit .cnr per-bin (chrom, midpos, log2). Returns [] on failure."""
    out = []
    try:
        with open(cnr_path) as fh:
            hdr = fh.readline().rstrip('\n').split('\t')
            ci = {n: i for i, n in enumerate(hdr)}
            for line in fh:
                p = line.rstrip('\n').split('\t')
                try:
                    out.append((p[ci['chromosome']],
                                (int(p[ci['start']]) + int(p[ci['end']])) // 2,
                                float(p[ci['log2']])))
                except (ValueError, KeyError, IndexError):
                    continue
                if len(out) >= max_bins:
                    break
    except OSError:
        return []
    return out


def load_cns(cns_path, max_segs=200000):
    """Load CNVkit .cns segments → [(chrom, start, end, log2, cn)]."""
    out = []
    try:
        with open(cns_path) as fh:
            hdr = [h.strip() for h in fh.readline().rstrip('\n').split('\t')]
            ci = {n: i for i, n in enumerate(hdr)}
            for line in fh:
                p = line.rstrip('\n').split('\t')
                try:
                    out.append((p[ci['chromosome']], int(p[ci['start']]), int(p[ci['end']]),
                                float(p[ci['log2']]), p[ci['cn']] if 'cn' in ci and ci['cn'] < len(p) else ''))
                except (ValueError, KeyError, IndexError):
                    continue
                if len(out) >= max_segs:
                    break
    except OSError:
        return []
    return out


def readdepth_chromosome_view(cnr_bins, cns_segs, cnv_calls, out_png,
                              title='WES read-depth CNV — chromosome view'):
    """CNVkit-style (Talevich et al. 2016) whole-genome read-depth view:
    bin-level log2 scatter (.cnr) + segment-level calls (.cns) overlaid with
    the ensemble consensus CNV calls, across all chromosomes. Read-depth only
    (no BAF). cnv_calls / cns_segs: (chrom, start, end, [type/log2], ...).
    Returns the path or None.
    """
    plt = _setup_plt()
    if plt is None:
        return None
    offset, cum = {}, 0
    for c in _CHR_ORDER:
        offset[c] = cum
        cum += _HG38[c]
    total = cum

    def gx(c, p):
        return offset.get(c, 0) + p

    fig, ax = plt.subplots(figsize=(15, 4.6))
    for i, c in enumerate(_CHR_ORDER):
        if i % 2 == 0:
            ax.axvspan(offset[c], offset[c] + _HG38[c], color='#f4f6f7', zorder=0)
        ax.text(offset[c] + _HG38[c] / 2, -2.85, c.replace('chr', ''),
                ha='center', va='top', fontsize=6)

    # ensemble consensus calls as shaded spans (the actionable WES CNVs)
    for (c, s, e, t) in (cnv_calls or []):
        if c not in offset:
            continue
        col = '#e74c3c' if 'DEL' in str(t).upper() else '#2980b9'
        ax.axvspan(gx(c, s), gx(c, e), color=col, alpha=0.18, zorder=1)

    # bin-level log2 scatter, coloured by gain / loss / neutral
    if cnr_bins:
        xs, ys, cs = [], [], []
        for (c, p, l) in cnr_bins:
            yv = max(-2.7, min(2.7, l))
            xs.append(gx(c, p)); ys.append(yv)
            cs.append('#c0392b' if yv < -0.4 else ('#2471a3' if yv > 0.3 else '#bdc3c7'))
        ax.scatter(xs, ys, s=3, c=cs, alpha=0.55, zorder=2, linewidths=0)

    # segment-level calls as thick horizontal lines
    for (c, s, e, l, _cn) in (cns_segs or []):
        if c not in offset:
            continue
        yv = max(-2.7, min(2.7, l))
        col = '#c0392b' if l < -0.3 else ('#2471a3' if l > 0.2 else '#27ae60')
        ax.plot([gx(c, s), gx(c, e)], [yv, yv], color=col, lw=2.6,
                solid_capstyle='butt', zorder=3)

    ax.axhline(0, color='#888', lw=0.6)
    ax.axhline(-0.4, color='#c0392b', lw=0.5, ls='--')
    ax.axhline(0.3, color='#2471a3', lw=0.5, ls='--')
    ax.set_ylim(-3.0, 3.0)
    ax.set_xlim(0, total)
    ax.set_xticks([])
    ax.set_ylabel('log2 (read depth)', fontsize=8)
    ax.set_title(title, fontsize=10)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0], [0], color='#c0392b', lw=2.6, label='loss segment'),
                       Line2D([0], [0], color='#2471a3', lw=2.6, label='gain segment'),
                       Line2D([0], [0], marker='o', color='w', markerfacecolor='#bdc3c7',
                              markersize=4, label='bin log2')],
              loc='upper right', fontsize=7, ncol=3, framealpha=0.7)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.92, bottom=0.07)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    return out_png


def genome_cnv_view(cnr_bins, het_by_chrom, cnv_calls, out_png,
                    title='Genome-wide CNV view (read-depth log2 + BAF)'):
    """VizCNV-style whole-genome figure: read-depth log2 track (top) + het-SNP
    BAF track (bottom) with consensus CNV calls overlaid, across all
    chromosomes. cnv_calls: list of (chrom, start, end, type). Returns the path
    or None.
    """
    plt = _setup_plt()
    if plt is None:
        return None
    # cumulative offsets
    offset, cum = {}, 0
    for c in _CHR_ORDER:
        offset[c] = cum
        cum += _HG38[c]
    total = cum

    def gx(c, p):
        return offset.get(c, 0) + p

    fig, (axL, axB) = plt.subplots(2, 1, figsize=(15, 6), sharex=True,
                                   gridspec_kw={'height_ratios': [1.4, 1]})
    # chromosome alternating shading + labels
    for i, c in enumerate(_CHR_ORDER):
        if i % 2 == 0:
            for ax in (axL, axB):
                ax.axvspan(offset[c], offset[c] + _HG38[c], color='#f4f6f7', zorder=0)
        mid = offset[c] + _HG38[c] / 2
        axB.text(mid, -0.07, c.replace('chr', ''), ha='center', va='top', fontsize=6)

    # read-depth log2 track
    if cnr_bins:
        xs = [gx(c, p) for (c, p, _l) in cnr_bins]
        ys = [max(-2.5, min(2.5, l)) for (_c, _p, l) in cnr_bins]
        axL.scatter(xs, ys, s=2, c='#34495e', alpha=0.5, zorder=2, linewidths=0)
    axL.axhline(0, color='#888', lw=0.6)
    axL.axhline(-0.4, color='#c0392b', lw=0.5, ls='--')   # DEL threshold
    axL.axhline(0.3, color='#2980b9', lw=0.5, ls='--')    # DUP threshold
    axL.set_ylim(-2.6, 2.6)
    axL.set_ylabel('log2 (read depth)', fontsize=8)
    axL.set_title(title, fontsize=10)

    # BAF track
    bxs, bys = [], []
    for c, arr in het_by_chrom.items():
        for (p, b) in arr:
            bxs.append(gx(c, p)); bys.append(b)
    if bxs:
        axB.scatter(bxs, bys, s=1.5, c='#7f8c8d', alpha=0.45, zorder=2, linewidths=0)
    axB.axhline(0.5, color='#888', lw=0.6)
    axB.set_ylim(-0.02, 1.02)
    axB.set_ylabel('BAF (het SNP)', fontsize=8)
    axB.set_xlim(0, total)
    axB.set_xticks([])

    # CNV call overlays (both panels)
    for (c, s, e, t) in (cnv_calls or []):
        if c not in offset:
            continue
        col = '#e74c3c' if 'DEL' in (t or '').upper() else '#2980b9'
        for ax in (axL, axB):
            ax.axvspan(gx(c, s), gx(c, e), color=col, alpha=0.25, zorder=1)
    from matplotlib.patches import Patch
    axL.legend(handles=[Patch(color='#e74c3c', alpha=0.5, label='DEL'),
                        Patch(color='#2980b9', alpha=0.5, label='DUP')],
               loc='upper right', fontsize=7, ncol=2, framealpha=0.7)
    fig.subplots_adjust(hspace=0.05, left=0.05, right=0.99, top=0.93, bottom=0.06)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    return out_png
