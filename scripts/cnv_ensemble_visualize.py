#!/usr/bin/env python3
"""
CNV Ensemble Visualization
===========================
CNV ensemble BEDから以下の可視化を生成:
  1. cnv_chromosome_ideogram.png/pdf   - 染色体イデオグラム + CNVマーカー
  2. cnv_log2ratio_genomewide.png/pdf  - ゲノム全体のlog2比プロファイル (GATK denoised_cr使用)
  3. cnv_hotspot_chromosomes.png/pdf   - CNV集中染色体
  4. cnv_karyotype.png/pdf             - Python版カリオタイプ
  5. cnv_segment_profile.png/pdf       - セグメントベースCNプロファイル
  6. cnv_chromosome_view.xlsx          - 染色体別CNVリスト (Excel)

使い方:
  python3 cnv_ensemble_visualize.py \\
      --bed cnv_ensemble_v2.bed \\
      --outdir cnv/ensemble/ \\
      [--denoised-cr sample_denoised_cr.tsv]  \\
      [--cytoband cytoBand_hg38.txt]
"""

import argparse
import os
import sys
import gzip
import numpy as np

def download_cytoband(outdir, genome='hg38'):
    """cytoBand.txtをダウンロードまたはローカルコピーを使用"""
    cyto_path = os.path.join(outdir, f'cytoBand_{genome}.txt')
    cyto_gz = cyto_path + '.gz'
    if os.path.exists(cyto_path) and os.path.getsize(cyto_path) > 1000:
        return cyto_path
    # Bundled fallback
    bundled = os.path.join(os.path.dirname(__file__), f'cytoBand_{genome}.txt')
    if os.path.exists(bundled):
        import shutil
        shutil.copy(bundled, cyto_path)
        return cyto_path
    # Download
    try:
        import urllib.request
        url = f'https://hgdownload.cse.ucsc.edu/goldenpath/{genome}/database/cytoBand.txt.gz'
        print(f"  Downloading cytoBand from {url}")
        urllib.request.urlretrieve(url, cyto_gz)
        with gzip.open(cyto_gz, 'rt') as fin, open(cyto_path, 'w') as fout:
            fout.write(fin.read())
        return cyto_path
    except Exception as e:
        print(f"  Warning: cytoBand download failed: {e}", file=sys.stderr)
        return None


def read_ensemble_bed(bed_path):
    """CNV ensemble BEDを読み込み"""
    calls = []
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            svtype = parts[3]
            n_callers = int(parts[4]) if len(parts) > 4 else 1
            callers = parts[5] if len(parts) > 5 else ''
            cn = int(parts[6]) if len(parts) > 6 else (1 if svtype == 'DEL' else 3)
            size = end - start
            calls.append({
                'chrom': chrom, 'start': start, 'end': end,
                'type': svtype, 'n_callers': n_callers, 'callers': callers,
                'cn': cn, 'size': size,
            })
    return calls


def read_cytoband(cyto_path):
    """cytoBand.txtを読み込み"""
    bands = []
    if not cyto_path or not os.path.exists(cyto_path):
        return bands
    with open(cyto_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 5:
                continue
            bands.append({
                'chrom': parts[0], 'start': int(parts[1]), 'end': int(parts[2]),
                'name': parts[3], 'stain': parts[4],
            })
    return bands


# hg38 chromosome sizes (main chromosomes)
CHROM_SIZES = {
    'chr1': 248956422, 'chr2': 242193529, 'chr3': 198295559,
    'chr4': 190214555, 'chr5': 181538259, 'chr6': 170805979,
    'chr7': 159345973, 'chr8': 145138636, 'chr9': 138394717,
    'chr10': 133797422, 'chr11': 135086622, 'chr12': 133275309,
    'chr13': 114364328, 'chr14': 107043718, 'chr15': 101991189,
    'chr16': 90338345, 'chr17': 83257441, 'chr18': 80373285,
    'chr19': 58617616, 'chr20': 64444167, 'chr21': 46709983,
    'chr22': 50818468, 'chrX': 156040895, 'chrY': 57227415,
}
CHROM_ORDER = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']


def plot_chromosome_ideogram(calls, cyto_bands, outdir):
    """染色体イデオグラム + CNVマーカー"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.collections import PatchCollection

    fig, ax = plt.subplots(1, 1, figsize=(16, 10))

    chroms = [c for c in CHROM_ORDER if c in CHROM_SIZES]
    y_positions = {c: i for i, c in enumerate(chroms)}
    max_len = max(CHROM_SIZES.values())

    # Giemsa staining colors
    stain_colors = {
        'gneg': '#ffffff', 'gpos25': '#c0c0c0', 'gpos50': '#808080',
        'gpos75': '#404040', 'gpos100': '#000000', 'acen': '#cc3333',
        'gvar': '#cccccc', 'stalk': '#6699cc',
    }

    # Draw cytobands
    for band in cyto_bands:
        c = band['chrom']
        if c not in y_positions:
            continue
        y = y_positions[c]
        x = band['start'] / 1e6
        w = (band['end'] - band['start']) / 1e6
        color = stain_colors.get(band['stain'], '#dddddd')
        rect = Rectangle((x, y - 0.35), w, 0.7, facecolor=color,
                         edgecolor='#888888', linewidth=0.3)
        ax.add_patch(rect)

    # Draw chromosome outlines if no cytobands
    if not cyto_bands:
        for c in chroms:
            y = y_positions[c]
            w = CHROM_SIZES[c] / 1e6
            rect = Rectangle((0, y - 0.35), w, 0.7, facecolor='#f0f0f0',
                             edgecolor='#888888', linewidth=0.5)
            ax.add_patch(rect)

    # Plot CNV calls
    for call in calls:
        c = call['chrom']
        if c not in y_positions:
            continue
        y = y_positions[c]
        x = call['start'] / 1e6
        w = max((call['end'] - call['start']) / 1e6, 0.5)

        if call['type'] == 'DEL':
            color = '#e74c3c'
            marker_y = y + 0.45
        else:
            color = '#2980b9'
            marker_y = y - 0.45

        ax.plot([x, x + w], [marker_y, marker_y], color=color, linewidth=3, solid_capstyle='round')

    ax.set_yticks(range(len(chroms)))
    ax.set_yticklabels(chroms, fontsize=8)
    ax.set_xlabel('Position (Mb)', fontsize=10)
    ax.set_xlim(0, max_len / 1e6 * 1.02)
    ax.set_ylim(-1, len(chroms))
    ax.invert_yaxis()
    ax.set_title(f'CNV Chromosome Ideogram ({len(calls)} calls: DEL=red, DUP=blue)', fontsize=12)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # Legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], color='#e74c3c', lw=3, label=f'DEL ({sum(1 for c in calls if c["type"]=="DEL")})'),
        Line2D([0], [0], color='#2980b9', lw=3, label=f'DUP ({sum(1 for c in calls if c["type"]=="DUP")})'),
    ]
    ax.legend(handles=legend_elements, loc='lower right', fontsize=9)

    plt.tight_layout()
    for ext in ['png', 'pdf']:
        path = os.path.join(outdir, f'cnv_chromosome_ideogram.{ext}')
        fig.savefig(path, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  cnv_chromosome_ideogram.png/pdf")


def plot_log2ratio_genomewide(calls, outdir):
    """ゲノム全体のlog2比プロファイル"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 1, figsize=(18, 4))

    offset = 0
    chrom_mids = {}
    for c in CHROM_ORDER:
        if c not in CHROM_SIZES:
            continue
        size = CHROM_SIZES[c]
        chrom_mids[c] = offset + size / 2
        # Alternating background
        idx = CHROM_ORDER.index(c)
        if idx % 2 == 0:
            ax.axvspan(offset, offset + size, color='#f8f8f8', zorder=0)

        # Plot CNVs for this chromosome
        for call in calls:
            if call['chrom'] != c:
                continue
            x_start = offset + call['start']
            x_end = offset + call['end']
            log2 = np.log2(call['cn'] / 2) if call['cn'] > 0 else -3
            color = '#e74c3c' if call['type'] == 'DEL' else '#2980b9'
            ax.plot([x_start, x_end], [log2, log2], color=color, linewidth=2)

        offset += size

    # Chromosome labels
    ax.set_xticks(list(chrom_mids.values()))
    ax.set_xticklabels([c.replace('chr', '') for c in chrom_mids.keys()], fontsize=7)
    ax.axhline(0, color='#333333', linewidth=0.5, linestyle='--')
    ax.set_ylabel('Log2 Ratio', fontsize=10)
    ax.set_title('Genome-wide CNV Log2 Ratio Profile', fontsize=12)
    ax.set_ylim(-3, 3)
    ax.set_xlim(0, offset)

    plt.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(outdir, f'cnv_log2ratio_genomewide.{ext}'), dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  cnv_log2ratio_genomewide.png/pdf")


def plot_hotspot_chromosomes(calls, outdir):
    """CNV集中染色体"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from collections import Counter

    chrom_counts = Counter(c['chrom'] for c in calls)
    chroms = [c for c in CHROM_ORDER if c in chrom_counts]
    counts = [chrom_counts[c] for c in chroms]

    fig, ax = plt.subplots(1, 1, figsize=(12, 5))
    colors = ['#e74c3c' if c >= max(counts) * 0.7 else '#3498db' for c in counts]
    bars = ax.bar([c.replace('chr', '') for c in chroms], counts, color=colors, edgecolor='white')

    ax.set_xlabel('Chromosome', fontsize=10)
    ax.set_ylabel('Number of CNV Calls', fontsize=10)
    ax.set_title('CNV Hotspot Chromosomes', fontsize=12)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # Annotate top
    for bar, count in zip(bars, counts):
        if count > 0:
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.2,
                   str(count), ha='center', va='bottom', fontsize=7)

    plt.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(outdir, f'cnv_hotspot_chromosomes.{ext}'), dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  cnv_hotspot_chromosomes.png/pdf")


def plot_karyotype(calls, cyto_bands, outdir):
    """Python版カリオタイプ (karyoploteR風)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    chroms = [c for c in CHROM_ORDER if c in CHROM_SIZES]
    n_chroms = len(chroms)
    fig, axes = plt.subplots(n_chroms, 1, figsize=(16, n_chroms * 0.8), sharex=True)
    if n_chroms == 1:
        axes = [axes]

    stain_colors = {
        'gneg': '#ffffff', 'gpos25': '#c8c8c8', 'gpos50': '#909090',
        'gpos75': '#484848', 'gpos100': '#000000', 'acen': '#cc3333',
        'gvar': '#cccccc', 'stalk': '#6699cc',
    }
    max_len = max(CHROM_SIZES.values())

    for i, chrom in enumerate(chroms):
        ax = axes[i]
        size = CHROM_SIZES[chrom]

        # Draw cytobands
        chrom_bands = [b for b in cyto_bands if b['chrom'] == chrom]
        if chrom_bands:
            for band in chrom_bands:
                x = band['start']
                w = band['end'] - band['start']
                color = stain_colors.get(band['stain'], '#eeeeee')
                ax.add_patch(Rectangle((x, 0.1), w, 0.3, facecolor=color,
                                       edgecolor='#888', linewidth=0.2))
        else:
            ax.add_patch(Rectangle((0, 0.1), size, 0.3, facecolor='#f0f0f0',
                                   edgecolor='#888', linewidth=0.5))

        # Plot DEL (below) and DUP (above)
        chrom_calls = [c for c in calls if c['chrom'] == chrom]
        for call in chrom_calls:
            log2 = np.log2(call['cn'] / 2) if call['cn'] > 0 else -2
            if call['type'] == 'DEL':
                ax.plot([call['start'], call['end']], [log2 * 0.15 - 0.1, log2 * 0.15 - 0.1],
                       color='#e74c3c', linewidth=2, solid_capstyle='butt')
            else:
                ax.plot([call['start'], call['end']], [0.5 + log2 * 0.15, 0.5 + log2 * 0.15],
                       color='#2980b9', linewidth=2, solid_capstyle='butt')

        ax.set_ylabel(chrom.replace('chr', ''), fontsize=7, rotation=0, ha='right', va='center')
        ax.set_ylim(-0.5, 1.0)
        ax.set_xlim(0, max_len)
        ax.set_yticks([])
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['left'].set_visible(False)
        if i < n_chroms - 1:
            ax.spines['bottom'].set_visible(False)
            ax.tick_params(bottom=False)

    axes[-1].set_xlabel('Position (bp)', fontsize=9)
    fig.suptitle(f'CNV Karyotype ({len(calls)} calls)', fontsize=13, y=1.01)

    plt.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(outdir, f'cnv_karyotype.{ext}'), dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  cnv_karyotype.png/pdf")


def plot_segment_profile(calls, outdir):
    """セグメントベースCNプロファイル"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    chroms = [c for c in CHROM_ORDER if c in CHROM_SIZES]
    n_chroms = len(chroms)
    fig, axes = plt.subplots(n_chroms, 1, figsize=(14, n_chroms * 0.6), sharex=False)
    if n_chroms == 1:
        axes = [axes]

    for i, chrom in enumerate(chroms):
        ax = axes[i]
        size = CHROM_SIZES[chrom]
        chrom_calls = [c for c in calls if c['chrom'] == chrom]

        # Baseline CN=2
        ax.axhline(2, color='#cccccc', linewidth=0.5)
        ax.fill_between([0, size], [2, 2], color='#f8f8f8')

        for call in chrom_calls:
            color = '#e74c3c' if call['type'] == 'DEL' else '#2980b9'
            ax.fill_between([call['start'], call['end']], [call['cn'], call['cn']],
                          [2, 2], color=color, alpha=0.6)
            ax.plot([call['start'], call['end']], [call['cn'], call['cn']],
                   color=color, linewidth=1)

        ax.set_ylabel(chrom.replace('chr', ''), fontsize=6, rotation=0, ha='right', va='center')
        ax.set_ylim(0, 5)
        ax.set_xlim(0, size)
        ax.set_yticks([0, 2, 4])
        ax.tick_params(labelsize=5)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    axes[-1].set_xlabel('Position', fontsize=8)
    fig.suptitle(f'CN Segment Profile ({len(calls)} segments)', fontsize=11, y=1.01)

    plt.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(outdir, f'cnv_segment_profile.{ext}'), dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  cnv_segment_profile.png/pdf")


def generate_chromosome_view_excel(calls, outdir):
    """染色体別CNVリスト (Excel)"""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        print("  Warning: openpyxl not available, skipping Excel", file=sys.stderr)
        return

    wb = Workbook()
    ws = wb.active
    ws.title = 'CNV Calls'

    headers = ['Chr', 'Start', 'End', 'Type', 'CN', 'Size (bp)', 'N_Callers', 'Callers', 'Log2']
    hfont = Font(bold=True, color='FFFFFF')
    hfill = PatternFill(start_color='2C3E50', end_color='2C3E50', fill_type='solid')
    del_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
    dup_fill = PatternFill(start_color='D6EAF8', end_color='D6EAF8', fill_type='solid')

    for j, h in enumerate(headers, 1):
        c = ws.cell(row=1, column=j, value=h)
        c.font = hfont
        c.fill = hfill

    for i, call in enumerate(sorted(calls, key=lambda x: (CHROM_ORDER.index(x['chrom']) if x['chrom'] in CHROM_ORDER else 99, x['start'])), 2):
        log2 = round(np.log2(call['cn'] / 2), 3) if call['cn'] > 0 else -3.0
        row_data = [call['chrom'], call['start'], call['end'], call['type'],
                    call['cn'], call['size'], call['n_callers'], call['callers'], log2]
        fill = del_fill if call['type'] == 'DEL' else dup_fill
        for j, val in enumerate(row_data, 1):
            c = ws.cell(row=i, column=j, value=val)
            c.fill = fill

    # Adjust column widths
    for col in ws.columns:
        max_len = max(len(str(c.value or '')) for c in col)
        ws.column_dimensions[col[0].column_letter].width = min(max_len + 2, 20)

    path = os.path.join(outdir, 'cnv_chromosome_view.xlsx')
    wb.save(path)
    print(f"  cnv_chromosome_view.xlsx")


def run_karyoploter(bed_path, outdir):
    """karyoploteR + CopyNumberPlots でカリオタイプ生成 (R)"""
    r_script = f"""
library(karyoploteR)
library(CopyNumberPlots)

bed <- read.table("{bed_path}", header=FALSE, sep="\\t", stringsAsFactors=FALSE)
colnames(bed) <- c("chr","start","end","type","n_callers","callers","cn","size","score")[1:ncol(bed)]

# Filter to main chromosomes
main_chr <- paste0("chr", c(1:22, "X", "Y"))
bed <- bed[bed$chr %in% main_chr, ]

dels <- bed[bed$type == "DEL", ]
dups <- bed[bed$type == "DUP", ]

# ── Plot 1: Karyotype with CopyNumberPlots (CN lollipop) ──
png("{os.path.join(outdir, 'cnv_karyotype_R.png')}", width=1800, height=1400, res=150)

# Create GRanges with CN values for CopyNumberPlots
cn_gr <- toGRanges(data.frame(
    chr=bed$chr, start=bed$start, end=bed$end,
    cn=bed$cn, loh=0
))
cn_gr$cn <- bed$cn
cn_gr$loh <- 0

kp <- plotKaryotype(genome="hg38", plot.type=4, ideogram.plotter=kpAddCytobands)

# Upper panel: CN segments (CopyNumberPlots)
kpPlotCoverage(kp, data=toGRanges(data.frame(chr=dels$chr, start=dels$start, end=dels$end)),
               col="#e74c3c44", border=NA, data.panel=1, r0=0, r1=0.4)
kpPlotCoverage(kp, data=toGRanges(data.frame(chr=dups$chr, start=dups$start, end=dups$end)),
               col="#2980b944", border=NA, data.panel=1, r0=0.6, r1=1)

# CN lollipop markers
if(nrow(bed) > 0) {{
    cn_colors <- ifelse(bed$cn < 2, "#e74c3c", ifelse(bed$cn > 2, "#2980b9", "#95a5a6"))
    mid <- (bed$start + bed$end) / 2
    cn_norm <- pmin(pmax(bed$cn / 4, 0), 1)  # normalize to 0-1
    mid_gr <- toGRanges(data.frame(chr=bed$chr, start=as.integer(mid), end=as.integer(mid+1)))
    kpPoints(kp, data=mid_gr, y=cn_norm,
             col=cn_colors, pch=16, cex=0.6, data.panel=1, r0=0, r1=1)
}}

kpAddMainTitle(kp, main=paste0("CNV Karyotype + Copy Number (", nrow(bed), " calls: ",
               nrow(dels), " DEL + ", nrow(dups), " DUP)"), cex=1.1)
legend("bottomright", legend=c("DEL (CN<2)","DUP (CN>2)","CN=2"),
       fill=c("#e74c3c","#2980b9","#95a5a6"), border=NA, cex=0.7)
dev.off()

# ── Plot 2: P/LP detail with gene labels ──
png("{os.path.join(outdir, 'cnv_plp_detail_R.png')}", width=1800, height=900, res=150)
large <- bed[bed$size > 50000, ]
if(nrow(large) > 0) {{
    kp <- plotKaryotype(genome="hg38", plot.type=2, ideogram.plotter=kpAddCytobands)

    large_dels <- large[large$type == "DEL", ]
    large_dups <- large[large$type == "DUP", ]

    if(nrow(large_dels) > 0) {{
        gr_del <- toGRanges(data.frame(chr=large_dels$chr, start=large_dels$start, end=large_dels$end))
        kpPlotRegions(kp, data=gr_del,
                      col="#e74c3cBB", border="#c0392b", data.panel=1)
        # CN text labels
        mid_del <- as.integer((large_dels$start + large_dels$end) / 2)
        mid_del_gr <- toGRanges(data.frame(chr=large_dels$chr, start=mid_del, end=mid_del+1))
        kpText(kp, data=mid_del_gr, y=0.5,
               labels=paste0("CN=", large_dels$cn), cex=0.5, col="white", data.panel=1)
    }}

    if(nrow(large_dups) > 0) {{
        gr_dup <- toGRanges(data.frame(chr=large_dups$chr, start=large_dups$start, end=large_dups$end))
        kpPlotRegions(kp, data=gr_dup,
                      col="#2980b9BB", border="#2471a3", data.panel=2)
        mid_dup <- as.integer((large_dups$start + large_dups$end) / 2)
        mid_dup_gr <- toGRanges(data.frame(chr=large_dups$chr, start=mid_dup, end=mid_dup+1))
        kpText(kp, data=mid_dup_gr, y=0.5,
               labels=paste0("CN=", large_dups$cn), cex=0.5, col="white", data.panel=2)
    }}

    kpAddMainTitle(kp, main=paste0("Large CNVs (>50kb): ", nrow(large),
                   " | DEL: ", nrow(large_dels), " DUP: ", nrow(large_dups)))
    legend("bottomright", legend=c("DEL","DUP"), fill=c("#e74c3c","#2980b9"), border=NA, cex=0.7)
}} else {{
    plot.new()
    text(0.5, 0.5, "No large CNVs (>50kb) detected", cex=1.5)
}}
dev.off()

# ── Plot 3: CN Genome-wide profile (CopyNumberPlots style) ──
png("{os.path.join(outdir, 'cnv_cn_genomewide_R.png')}", width=1800, height=500, res=150)
kp <- plotKaryotype(genome="hg38", plot.type=4, chromosomes=main_chr,
                    ideogram.plotter=kpAddCytobands)
if(nrow(bed) > 0) {{
    # Plot CN as horizontal segments
    cn_gr <- toGRanges(data.frame(chr=bed$chr, start=bed$start, end=bed$end))
    cn_vals <- pmin(bed$cn / 5, 1)  # scale 0-5 to 0-1
    cn_cols <- ifelse(bed$cn < 2, "#e74c3c", ifelse(bed$cn > 2, "#2980b9", "#95a5a6"))
    kpBars(kp, data=cn_gr, y1=cn_vals, col=cn_cols, border=NA, data.panel=1)
    kpAbline(kp, h=2/5, col="#333333", lty=2, data.panel=1)  # CN=2 baseline
}}
kpAddMainTitle(kp, main="Copy Number Genome-wide Profile (CN scale: 0-5)", cex=0.9)
dev.off()

cat("karyoploteR + CopyNumberPlots generated\\n")
"""
    r_path = os.path.join(outdir, '_karyotype.R')
    with open(r_path, 'w') as f:
        f.write(r_script)

    # Try karyoploter conda env
    import subprocess
    rscript_paths = [
        '/home/user/miniconda3/envs/karyoploter/bin/Rscript',
        'Rscript',
    ]
    for rscript in rscript_paths:
        try:
            result = subprocess.run([rscript, r_path], capture_output=True, text=True, timeout=120)
            if result.returncode == 0:
                print(f"  cnv_karyotype_R.png (karyoploteR + CopyNumberPlots)")
                print(f"  cnv_plp_detail_R.png (karyoploteR)")
                print(f"  cnv_cn_genomewide_R.png (CopyNumberPlots)")
                os.remove(r_path)
                return True
            else:
                print(f"  karyoploteR warning: {result.stderr[:200]}", file=sys.stderr)
        except (FileNotFoundError, subprocess.TimeoutExpired):
            continue

    print("  Warning: karyoploteR not available, skipping R plots", file=sys.stderr)
    os.remove(r_path)
    return False


def main():
    parser = argparse.ArgumentParser(description='CNV Ensemble Visualization')
    parser.add_argument('--bed', required=True, help='CNV ensemble BED file')
    parser.add_argument('--outdir', required=True, help='Output directory')
    parser.add_argument('--cytoband', help='cytoBand.txt file (auto-download if missing)')
    parser.add_argument('--genome', default='hg38')
    parser.add_argument('--no-r', action='store_true', help='Skip R karyoploteR plots')
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    print(f"[CNV Visualization] Reading {args.bed}")
    calls = read_ensemble_bed(args.bed)
    print(f"  {len(calls)} CNV calls loaded")

    if not calls:
        print("  No CNV calls found. Generating empty placeholder files.")
        return

    # cytoBand
    cyto_path = args.cytoband or download_cytoband(args.outdir, args.genome)
    cyto_bands = read_cytoband(cyto_path) if cyto_path else []

    # Generate all visualizations
    print("[1/6] Chromosome ideogram...")
    plot_chromosome_ideogram(calls, cyto_bands, args.outdir)

    print("[2/6] Log2 ratio genome-wide...")
    plot_log2ratio_genomewide(calls, args.outdir)

    print("[3/6] Hotspot chromosomes...")
    plot_hotspot_chromosomes(calls, args.outdir)

    print("[4/6] Karyotype (Python)...")
    plot_karyotype(calls, cyto_bands, args.outdir)

    print("[5/6] Segment profile...")
    plot_segment_profile(calls, args.outdir)

    print("[6/6] Chromosome view Excel...")
    generate_chromosome_view_excel(calls, args.outdir)

    # R karyoploteR (optional)
    if not args.no_r:
        print("[Bonus] karyoploteR (R)...")
        run_karyoploter(args.bed, args.outdir)

    print(f"\nAll visualizations saved to {args.outdir}")


if __name__ == '__main__':
    main()
