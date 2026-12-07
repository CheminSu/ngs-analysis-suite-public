#!/usr/bin/env python3
"""
CNV IGV Session Generator
=========================
サンプルCNVデータとコントロールパネルからIGV用トラック＋セッションXMLを生成

トラック順序:
  1. Alignment      (BAM)
  2. CNV Ensemble   (DEL/DUP BED)
  3. Sample CN      (log2 bedGraph)
  4. Control Median (bedGraph)
  5. Control Q25    (bedGraph)
  6. Control Q75    (bedGraph)
  7. Z-score        (bedGraph)

使い方:
  # コントロール.cnrファイル群からパネル統計を構築し、IGVセッション生成
  python generate_cnv_igv_session.py \\
      --sample-cnr results/SAMPLE/cnvkit/SAMPLE.cnr \\
      --control-cnrs results/controls/*.cnr \\
      --bam results/SAMPLE/SAMPLE.bqsr.bam \\
      --ensemble-bed results/SAMPLE/cnv/ensemble/SAMPLE_cnv_ensemble.bed \\
      --output-dir results/SAMPLE/igv_session \\
      --sample-name SAMPLE

  # 事前計算済みパネル統計を使用
  python generate_cnv_igv_session.py \\
      --sample-cnr results/SAMPLE/cnvkit/SAMPLE.cnr \\
      --panel-stats panel/control_panel_stats.tsv.gz \\
      --bam results/SAMPLE/SAMPLE.bqsr.bam \\
      --output-dir results/SAMPLE/igv_session

作成日: 2026-03-28
"""

import argparse
import gzip
import os
import sys
import numpy as np
from collections import defaultdict, OrderedDict
from xml.etree.ElementTree import Element, SubElement, tostring
from xml.dom.minidom import parseString

try:
    import pyBigWig
    HAS_PYBIGWIG = True
except ImportError:
    HAS_PYBIGWIG = False


def read_cnr(cnr_path):
    """
    CNVkit .cnr / GATK denoisedCR.tsv / ClinCNV .cov を自動判別して読み込み
    Returns: list of (chromosome, start, end, log2)

    対応形式:
      - CNVkit .cnr: chromosome, start, end, gene, depth, log2, weight
      - GATK denoisedCR.tsv: SAMヘッダ(@HD/@SQ) + CONTIG, START, END, LOG2_COPY_RATIO
      - ClinCNV .cov: #chr, start, end, coverage → log2(cov/median_cov) に変換
    """
    bins = []
    opener = gzip.open if cnr_path.endswith('.gz') else open
    with opener(cnr_path, 'rt') as f:
        lines = f.readlines()

    # SAMヘッダ (@HD/@SQ) をスキップ (GATK形式)
    data_lines = [l for l in lines if not l.startswith('@')]
    if not data_lines:
        return bins

    header = data_lines[0].strip().split('\t')
    header_lower = [h.lower().strip('#') for h in header]

    # カラムマッピングを自動判別
    col = {h: i for i, h in enumerate(header)}

    # GATK denoisedCR.tsv 形式
    if 'CONTIG' in col and 'LOG2_COPY_RATIO' in col:
        for line in data_lines[1:]:
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom = parts[col['CONTIG']]
            start = int(parts[col['START']])
            end = int(parts[col['END']])
            log2 = float(parts[col['LOG2_COPY_RATIO']])
            bins.append((chrom, start, end, log2))

    # CNVkit .cnr 形式
    elif 'chromosome' in col and 'log2' in col:
        for line in data_lines[1:]:
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom = parts[col['chromosome']]
            start = int(parts[col['start']])
            end = int(parts[col['end']])
            log2 = float(parts[col['log2']])
            bins.append((chrom, start, end, log2))

    # ClinCNV .cov 形式 (coverage → log2変換)
    elif 'chr' in header_lower and len(header) >= 4:
        chr_idx = header_lower.index('chr')
        start_idx = header_lower.index('start') if 'start' in header_lower else 1
        end_idx = header_lower.index('end') if 'end' in header_lower else 2
        cov_idx = 3  # 4列目がカバレッジ
        raw_covs = []
        raw_coords = []
        for line in data_lines[1:]:
            parts = line.strip().split('\t')
            if len(parts) <= cov_idx:
                continue
            try:
                raw_covs.append(float(parts[cov_idx]))
                raw_coords.append((parts[chr_idx], int(parts[start_idx]), int(parts[end_idx])))
            except (ValueError, IndexError):
                continue
        # coverage → log2(cov / median_cov)
        if raw_covs:
            median_cov = float(np.median(raw_covs)) if raw_covs else 1.0
            if median_cov <= 0:
                median_cov = 1.0
            for (chrom, start, end), cov in zip(raw_coords, raw_covs):
                ratio = cov / median_cov if cov > 0 else 0.001
                log2 = float(np.log2(ratio))
                bins.append((chrom, start, end, log2))
    else:
        print(f"  警告: 不明なファイル形式: {cnr_path} (ヘッダ: {header[:5]})", file=sys.stderr)

    return bins


def build_control_panel(control_cnr_paths, sample_bins):
    """
    コントロールの.cnrファイル群から、サンプルのbin座標に合わせて
    median, Q25, Q75, SD を計算する

    Returns: dict[(chrom, start, end)] -> (median, q25, q75, sd)
    """
    # サンプルのbin座標をキーにする
    bin_keys = [(b[0], b[1], b[2]) for b in sample_bins]
    bin_set = set(bin_keys)

    # コントロールのlog2値を収集
    control_values = defaultdict(list)

    for cnr_path in control_cnr_paths:
        try:
            bins = read_cnr(cnr_path)
            for chrom, start, end, log2 in bins:
                key = (chrom, start, end)
                if key in bin_set:
                    control_values[key].append(log2)
        except Exception as e:
            print(f"  警告: {cnr_path} の読み込み失敗: {e}", file=sys.stderr)
            continue

    # 統計量を計算
    stats = {}
    for key in bin_keys:
        values = control_values.get(key, [])
        if len(values) >= 3:
            arr = np.array(values)
            stats[key] = (
                float(np.median(arr)),
                float(np.percentile(arr, 25)),
                float(np.percentile(arr, 75)),
                float(np.std(arr, ddof=1)) if len(values) > 1 else 0.01
            )
        else:
            # コントロールデータ不足時のフォールバック
            stats[key] = (0.0, -0.2, 0.2, 0.3)

    return stats


def save_panel_stats(stats, output_path):
    """パネル統計をTSV.gzで保存（再利用用）"""
    with gzip.open(output_path, 'wt') as f:
        f.write("chromosome\tstart\tend\tmedian\tq25\tq75\tsd\n")
        for (chrom, start, end), (median, q25, q75, sd) in sorted(stats.items()):
            f.write(f"{chrom}\t{start}\t{end}\t{median:.6f}\t{q25:.6f}\t{q75:.6f}\t{sd:.6f}\n")


def load_panel_stats(stats_path):
    """事前計算済みパネル統計を読み込み"""
    stats = {}
    opener = gzip.open if stats_path.endswith('.gz') else open
    with opener(stats_path, 'rt') as f:
        f.readline()  # skip header
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 7:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            median = float(parts[3])
            q25 = float(parts[4])
            q75 = float(parts[5])
            sd = float(parts[6])
            stats[(chrom, start, end)] = (median, q25, q75, sd)
    return stats


def _chrom_sort_key(chrom):
    """chr1, chr2, ..., chr22, chrX, chrY, chrM のソート用キー"""
    c = chrom.replace('chr', '')
    if c.isdigit():
        return (0, int(c))
    return (1, c)


def write_bigwig(bins, output_path, track_name, chrom_sizes):
    """BigWigファイルを出力（IGVでの高速読み込み用）"""
    # chrom_sizes をソート
    sorted_chroms = sorted(chrom_sizes.keys(), key=_chrom_sort_key)
    header = [(c, chrom_sizes[c]) for c in sorted_chroms]

    # データをchrom → start でソート
    valid_chroms = set(chrom_sizes.keys())
    sorted_bins = sorted(
        ((c, s, min(e, chrom_sizes[c]), v if np.isfinite(v) else 0.0)
         for c, s, e, v in bins if c in valid_chroms and s < e),
        key=lambda x: (_chrom_sort_key(x[0]), x[1])
    )

    # 重複・逆順を除去
    filtered = []
    prev_chrom, prev_end = None, 0
    for chrom, start, end, value in sorted_bins:
        if chrom != prev_chrom:
            prev_chrom = chrom
            prev_end = 0
        if start >= prev_end and start < end:
            filtered.append((chrom, start, end, value))
            prev_end = end

    bw = pyBigWig.open(output_path, "w")
    bw.addHeader(header)

    if filtered:
        chroms = [b[0] for b in filtered]
        starts = [b[1] for b in filtered]
        ends = [b[2] for b in filtered]
        values = [float(b[3]) for b in filtered]
        bw.addEntries(chroms, starts, ends=ends, values=values)

    bw.close()


def write_bedgraph(bins, output_path, track_name, color="0,0,0", description=""):
    """bedGraphファイルを出力（pyBigWigがない場合のフォールバック）"""
    with open(output_path, 'w') as f:
        for chrom, start, end, value in bins:
            if not np.isfinite(value):
                value = 0.0
            f.write(f"{chrom}\t{start}\t{end}\t{value:.4f}\n")


def get_chrom_sizes(bins, fasta_fai=None):
    """bin座標からchrom sizesを推定、またはFASTA .faiから読み込み"""
    sizes = OrderedDict()
    if fasta_fai and os.path.exists(fasta_fai):
        with open(fasta_fai) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 2:
                    sizes[parts[0]] = int(parts[1])
    else:
        # binの最大end座標から推定
        for chrom, start, end, _ in bins:
            if chrom not in sizes or end > sizes[chrom]:
                sizes[chrom] = end
        # 推定値に余裕を持たせる
        for chrom in sizes:
            sizes[chrom] = sizes[chrom] + 10000
    return sizes


def generate_igv_session_xml(
    bam_path,
    ensemble_bed_path,
    sample_cn_path,
    control_median_path,
    control_q25_path,
    control_q75_path,
    zscore_path,
    dv_vcf_path=None,
    gatk_vcf_path=None,
    clinvar_vcf_path=None,
    gcnv_vcf_path=None,
    extra_vcf_paths=None,
    genome="hg38",
    locus="chr1:1-248956422",
    sample_name="SAMPLE"
):
    """IGVセッションXMLを生成"""

    session = Element("Session")
    session.set("genome", genome)
    session.set("locus", locus)
    session.set("version", "8")

    # Resources — 全ファイルをリストアップ
    resources = SubElement(session, "Resources")
    all_vcfs = [dv_vcf_path, gatk_vcf_path, clinvar_vcf_path, gcnv_vcf_path]
    all_vcfs += (extra_vcf_paths or [])
    all_files = [
        bam_path, ensemble_bed_path,
        sample_cn_path, control_median_path,
        control_q25_path, control_q75_path, zscore_path,
    ] + all_vcfs
    for path in all_files:
        if path and os.path.exists(path):
            r = SubElement(resources, "Resource")
            r.set("path", os.path.abspath(path))

    has_bam = bam_path and os.path.exists(bam_path)

    # ── Helper: VCFトラックを追加 ──
    def add_vcf_track(panel, path, name, color="0,0,178", height=60):
        if not (path and os.path.exists(path)):
            return
        t = SubElement(panel, "Track")
        abs_path = os.path.abspath(path)
        t.set("attributeKey", os.path.basename(path))
        t.set("clazz", "org.broad.igv.variant.VariantTrack")
        t.set("displayMode", "COLLAPSED")
        t.set("featureVisibilityWindow", "1000000")
        t.set("fontSize", "10")
        t.set("groupByStrand", "false")
        t.set("height", str(height))
        t.set("id", abs_path)
        t.set("name", name)
        t.set("siteColorMode", "ALLELE_FREQUENCY")
        t.set("visible", "true")

    # ── Helper: bedGraph用 data track を追加 ──
    def add_data_track(panel, path, name, height, color,
                       data_min=-3.0, data_max=3.0):
        if not (path and os.path.exists(path)):
            return
        t = SubElement(panel, "Track")
        abs_path = os.path.abspath(path)
        t.set("attributeKey", os.path.basename(path))
        t.set("autoScale", "false")
        t.set("clazz", "org.broad.igv.track.DataSourceTrack")
        t.set("color", color)
        t.set("fontSize", "10")
        t.set("height", str(height))
        t.set("id", abs_path)
        t.set("name", name)
        t.set("normalize", "false")
        t.set("visible", "true")
        t.set("windowFunction", "mean")
        dr = SubElement(t, "DataRange")
        dr.set("baseline", "0.0")
        dr.set("drawBaseline", "true")
        dr.set("flipAxis", "false")
        dr.set("maximum", str(data_max))
        dr.set("minimum", str(data_min))
        dr.set("type", "LINEAR")

    # ══════════════════════════════════════════════════════════════════════
    # Panel 1: BAM Alignment (上段)
    # ══════════════════════════════════════════════════════════════════════
    if has_bam:
        align_panel = SubElement(session, "Panel")
        align_panel.set("name", "Panel_Alignment")
        align_panel.set("height", "500")
        align_panel.set("width", "1900")

        # Coverage track (Depthの積み上げヒストグラム)
        cov = SubElement(align_panel, "Track")
        cov.set("attributeKey", f"{sample_name} Coverage")
        cov.set("autoScale", "true")
        cov.set("clazz", "org.broad.igv.sam.CoverageTrack")
        cov.set("fontSize", "10")
        cov.set("height", "150")
        cov.set("id", os.path.abspath(bam_path) + "_coverage")
        cov.set("name", f"{sample_name} Coverage")
        cov.set("snpThreshold", "0.2")
        cov.set("visible", "true")
        dr = SubElement(cov, "DataRange")
        dr.set("baseline", "0.0")
        dr.set("drawBaseline", "true")
        dr.set("flipAxis", "false")
        dr.set("maximum", "200.0")
        dr.set("minimum", "0.0")
        dr.set("type", "LINEAR")

        # Junction track (hidden)
        junc = SubElement(align_panel, "Track")
        junc.set("attributeKey", f"{sample_name} Junctions")
        junc.set("autoScale", "true")
        junc.set("clazz", "org.broad.igv.sam.SpliceJunctionTrack")
        junc.set("fontSize", "10")
        junc.set("groupByStrand", "false")
        junc.set("height", "60")
        junc.set("id", os.path.abspath(bam_path) + "_junctions")
        junc.set("maxdepth", "50")
        junc.set("name", f"{sample_name} Junctions")
        junc.set("visible", "false")

        # Alignment track
        align = SubElement(align_panel, "Track")
        align.set("attributeKey", f"{sample_name}")
        align.set("clazz", "org.broad.igv.sam.AlignmentTrack")
        align.set("color", "185,185,185")
        align.set("experimentType", "OTHER")
        align.set("fontSize", "10")
        align.set("id", os.path.abspath(bam_path))
        align.set("name", f"{sample_name}")
        align.set("visible", "true")
        ro = SubElement(align, "RenderOptions")
        ro.set("duplicatesOption", "FILTER")

    # ══════════════════════════════════════════════════════════════════════
    # Panel 2: VCF Variant tracks (DV / GATK / ClinVar / gCNV)
    # ══════════════════════════════════════════════════════════════════════
    has_any_vcf = any(p and os.path.exists(p) for p in all_vcfs)
    if has_any_vcf:
        vcf_panel = SubElement(session, "Panel")
        vcf_panel.set("name", "Panel_Variants")
        vcf_panel.set("height", "300")
        vcf_panel.set("width", "1900")

        add_vcf_track(vcf_panel, dv_vcf_path, "DeepVariant", color="0,128,0")
        add_vcf_track(vcf_panel, gatk_vcf_path, "GATK HC", color="0,0,178")
        add_vcf_track(vcf_panel, clinvar_vcf_path, "ClinVar P/LP", color="255,0,0")
        add_vcf_track(vcf_panel, gcnv_vcf_path, "GATK gCNV Segments", color="200,100,0")
        for extra in (extra_vcf_paths or []):
            add_vcf_track(vcf_panel, extra, os.path.basename(extra))

    # ══════════════════════════════════════════════════════════════════════
    # Panel 3: CNV Data tracks
    #   [CNV Ensemble] [Sample CN] [Control Median] [Q25] [Q75] [Z-score]
    # ══════════════════════════════════════════════════════════════════════
    data_panel = SubElement(session, "Panel")
    data_panel.set("name", "Panel_CNV")
    data_panel.set("height", "500")
    data_panel.set("width", "1900")

    # Track: CNV Ensemble (BED)
    if ensemble_bed_path and os.path.exists(ensemble_bed_path):
        t = SubElement(data_panel, "Track")
        t.set("attributeKey", os.path.basename(ensemble_bed_path))
        t.set("clazz", "org.broad.igv.track.FeatureTrack")
        t.set("colorScale", "ContinuousColorScale;0.0;9.0;255,255,255;255,0,0")
        t.set("displayMode", "EXPANDED")
        t.set("fontSize", "10")
        t.set("groupByStrand", "false")
        t.set("height", "40")
        t.set("id", os.path.abspath(ensemble_bed_path))
        t.set("name", "CNV Ensemble (DEL/DUP)")
        t.set("visible", "true")

    # Track: Sample CN (log2 copy ratio)
    add_data_track(data_panel, sample_cn_path,
                   f"Sample CN ({sample_name})", 80, "0,100,200")

    # Track: Control Median
    add_data_track(data_panel, control_median_path,
                   "Control Median", 60, "50,50,50")

    # Track: Control Q25
    add_data_track(data_panel, control_q25_path,
                   "Control Q25", 50, "150,150,150")

    # Track: Control Q75
    add_data_track(data_panel, control_q75_path,
                   "Control Q75", 50, "150,150,150")

    # Track: Z-score
    add_data_track(data_panel, zscore_path,
                   "Z-score (vs Controls)", 80, "200,0,100",
                   data_min=-5.0, data_max=5.0)

    # ══════════════════════════════════════════════════════════════════════
    # Panel 3: Feature panel (下段 - Reference + Gene)
    # ══════════════════════════════════════════════════════════════════════
    feature_panel = SubElement(session, "Panel")
    feature_panel.set("name", "FeaturePanel")
    feature_panel.set("height", "160")
    feature_panel.set("width", "1900")

    # Reference sequence (塩基配列 A/T/G/C)
    seq = SubElement(feature_panel, "Track")
    seq.set("attributeKey", "Reference sequence")
    seq.set("clazz", "org.broad.igv.track.SequenceTrack")
    seq.set("fontSize", "10")
    seq.set("height", "14")
    seq.set("id", "Reference sequence")
    seq.set("name", "Reference sequence")
    seq.set("sequenceTranslationStrandValue", "+")
    seq.set("shouldShowTranslation", "false")
    seq.set("visible", "true")

    # Refseq All (全転写産物 — 常時表示)
    gene_url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/database/ncbiRefSeq.txt.gz"
    gene = SubElement(feature_panel, "Track")
    gene.set("attributeKey", "Refseq All")
    gene.set("clazz", "org.broad.igv.track.FeatureTrack")
    gene.set("colorScale", "ContinuousColorScale;0.0;135.0;255,255,255;0,0,178")
    gene.set("displayMode", "SQUISHED")
    gene.set("fontSize", "10")
    gene.set("groupByStrand", "false")
    gene.set("height", "80")
    gene.set("id", gene_url)
    gene.set("name", "Refseq All")
    gene.set("visible", "true")

    # Panel layout dividers (パネル数に応じた分割比率)
    n_panels = 1  # FeaturePanel (always)
    if has_bam:
        n_panels += 1
    if has_any_vcf:
        n_panels += 1
    n_panels += 1  # CNV panel (always)

    layout = SubElement(session, "PanelLayout")
    if n_panels == 4:
        # BAM(Coverage+Reads) | VCF(DV/GATK/ClinVar) | CNV(Ensemble+CN+Z) | Feature(Ref+Gene)
        layout.set("dividerFractions", "0.22,0.38,0.78")
    elif n_panels == 3 and has_bam:
        # BAM | CNV | Feature
        layout.set("dividerFractions", "0.28,0.78")
    elif n_panels == 3 and has_any_vcf:
        # VCF | CNV | Feature
        layout.set("dividerFractions", "0.22,0.78")
    else:
        # CNV | Feature
        layout.set("dividerFractions", "0.78")

    # Hidden attributes
    hidden = SubElement(session, "HiddenAttributes")
    for attr_name in ["DATA FILE", "DATA TYPE", "NAME"]:
        a = SubElement(hidden, "Attribute")
        a.set("name", attr_name)

    # Prettify
    xml_str = tostring(session, encoding="unicode")
    dom = parseString(xml_str)
    pretty_xml = dom.toprettyxml(indent="  ", encoding="UTF-8")
    # Remove extra XML declaration line and blank lines
    lines = pretty_xml.decode("utf-8").split("\n")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description="CNV IGV Session Generator - 7トラック構成",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
トラック順序:
  1. Alignment      (BAM reads)
  2. CNV Ensemble   (DEL/DUP calls)
  3. Sample CN      (log2 copy ratio)
  4. Control Median (100検体の中央値)
  5. Control Q25    (25パーセンタイル)
  6. Control Q75    (75パーセンタイル)
  7. Z-score        (コントロールからの偏差)
        """
    )

    parser.add_argument("--sample-cnr", default=None,
                        help="サンプルの CNVkit .cnr / GATK denoisedCR.tsv (自動検出可)")
    parser.add_argument("--control-cnrs", nargs="*", default=[],
                        help="コントロールの .cnr / denoisedCR.tsv 群")
    parser.add_argument("--panel-stats",
                        help="事前計算済みパネル統計TSV(.gz)")
    parser.add_argument("--bam",
                        help="サンプルBAMファイルパス")
    parser.add_argument("--ensemble-bed",
                        help="CNV Ensemble BED ファイル")
    parser.add_argument("--dv-vcf",
                        help="DeepVariant VCF (.vcf.gz)")
    parser.add_argument("--gatk-vcf",
                        help="GATK HaplotypeCaller VCF (.vcf.gz)")
    parser.add_argument("--clinvar-vcf",
                        help="ClinVar P/LP VCF (.vcf.gz)")
    parser.add_argument("--gcnv-vcf",
                        help="GATK gCNV segments VCF (.vcf.gz)")
    parser.add_argument("--extra-vcfs", nargs="*", default=[],
                        help="追加VCFファイル群")
    parser.add_argument("--output-dir", required=True,
                        help="出力ディレクトリ")
    parser.add_argument("--sample-name", default=None,
                        help="サンプル名 (デフォルト: .cnrファイル名)")
    parser.add_argument("--genome", default="hg38",
                        help="リファレンスゲノム (hg19/hg38)")
    parser.add_argument("--locus", default="chr1:1000000-2000000",
                        help="初期表示位置 (デフォルト: chr1 1Mb幅)")
    parser.add_argument("--results-dir",
                        help="パイプライン結果ディレクトリ (自動検出用)")
    parser.add_argument("--save-panel-stats", action="store_true",
                        help="パネル統計を保存 (再利用用)")

    # Snakemake互換
    try:
        args = parser.parse_args()
    except SystemExit:
        # Snakemake から呼ばれた場合
        if 'snakemake' in dir():
            args = argparse.Namespace(
                sample_cnr=snakemake.input.sample_cnr,
                control_cnrs=snakemake.input.get("control_cnrs", []),
                panel_stats=snakemake.input.get("panel_stats", None),
                bam=snakemake.input.get("bam", None),
                ensemble_bed=snakemake.input.get("ensemble_bed", None),
                output_dir=snakemake.output.output_dir,
                sample_name=snakemake.params.get("sample_name", None),
                genome=snakemake.params.get("genome", "hg38"),
                locus=snakemake.params.get("locus", "All"),
                save_panel_stats=snakemake.params.get("save_panel_stats", False),
            )
        else:
            raise

    # サンプル名の推論
    if args.sample_name is None:
        if args.sample_cnr:
            args.sample_name = os.path.basename(args.sample_cnr).replace(".cnr", "").replace(".bqsr", "").replace(".denoisedCR", "").replace("_gcnv_denoised_cr", "")
        elif args.bam:
            args.sample_name = os.path.basename(args.bam).replace(".bam", "").replace("_fixed", "")
        else:
            args.sample_name = "SAMPLE"

    os.makedirs(args.output_dir, exist_ok=True)

    # Step 1: サンプルCNR読み込み
    sample_bins = []
    if args.sample_cnr and os.path.exists(args.sample_cnr):
        print(f"[1/5] サンプル CN 読み込み: {args.sample_cnr}")
        sample_bins = read_cnr(args.sample_cnr)
        print(f"  {len(sample_bins):,} bins loaded")
    else:
        print("[1/5] サンプル CN データなし (CNVトラックはスキップ)")

    # Step 2: コントロールパネル統計
    if args.panel_stats:
        print(f"[2/5] パネル統計読み込み: {args.panel_stats}")
        panel_stats = load_panel_stats(args.panel_stats)
        print(f"  {len(panel_stats):,} bins loaded from pre-computed stats")
    elif args.control_cnrs:
        print(f"[2/5] コントロールパネル構築: {len(args.control_cnrs)} サンプル")
        panel_stats = build_control_panel(args.control_cnrs, sample_bins)
        print(f"  {len(panel_stats):,} bins with control data")
        if args.save_panel_stats:
            stats_path = os.path.join(args.output_dir, "control_panel_stats.tsv.gz")
            save_panel_stats(panel_stats, stats_path)
            print(f"  パネル統計を保存: {stats_path}")
    else:
        print("[2/5] コントロールパネルなし: フラット参照を使用 (median=0, Q25=-0.2, Q75=0.2)")
        panel_stats = {}
        for chrom, start, end, _ in sample_bins:
            panel_stats[(chrom, start, end)] = (0.0, -0.2, 0.2, 0.3)

    # Step 3: トラック生成 (BigWig優先、フォールバックbedGraph)
    sample_cn_path = None
    control_median_path = None
    control_q25_path = None
    control_q75_path = None
    zscore_path = None

    if not sample_bins:
        print("[3/5] CNVトラック生成スキップ (サンプルCNデータなし)")
    else:
        use_bigwig = HAS_PYBIGWIG
        ext = ".bw" if use_bigwig else ".bedgraph"
        fmt_name = "BigWig" if use_bigwig else "bedGraph"
        print(f"[3/5] {fmt_name} トラック生成中...")

        # chrom sizes (BigWig用)
        chrom_sizes = None
        if use_bigwig:
            fai_path = getattr(args, 'fasta_fai', None)
            chrom_sizes = get_chrom_sizes(sample_bins, fai_path)

        def write_track(bins, path, name):
            if use_bigwig:
                write_bigwig(bins, path, name, chrom_sizes)
            else:
                write_bedgraph(bins, path, name)

        # 3a: Sample CN
        sample_cn_path = os.path.join(args.output_dir, f"{args.sample_name}.sample_cn{ext}")
        write_track(sample_bins, sample_cn_path, f"Sample CN ({args.sample_name})")

        # 3b-d: Control Median, Q25, Q75
        ctrl_median_bins = []
        ctrl_q25_bins = []
        ctrl_q75_bins = []
        zscore_bins = []

        for chrom, start, end, sample_log2 in sample_bins:
            key = (chrom, start, end)
            median, q25, q75, sd = panel_stats.get(key, (0.0, -0.2, 0.2, 0.3))
            ctrl_median_bins.append((chrom, start, end, median))
            ctrl_q25_bins.append((chrom, start, end, q25))
            ctrl_q75_bins.append((chrom, start, end, q75))

            if sd > 0.001:
                z = (sample_log2 - median) / sd
            else:
                z = 0.0
            z = max(-10.0, min(10.0, z))
            zscore_bins.append((chrom, start, end, z))

        control_median_path = os.path.join(args.output_dir, f"{args.sample_name}.control_median{ext}")
        write_track(ctrl_median_bins, control_median_path, "Control Median")

        control_q25_path = os.path.join(args.output_dir, f"{args.sample_name}.control_q25{ext}")
        write_track(ctrl_q25_bins, control_q25_path, "Control Q25")

        control_q75_path = os.path.join(args.output_dir, f"{args.sample_name}.control_q75{ext}")
        write_track(ctrl_q75_bins, control_q75_path, "Control Q75")

        zscore_path = os.path.join(args.output_dir, f"{args.sample_name}.zscore{ext}")
        write_track(zscore_bins, zscore_path, "Z-score (vs Controls)")

        print(f"  {sample_cn_path}")
        print(f"  {control_median_path}")
        print(f"  {control_q25_path}")
        print(f"  {control_q75_path}")
        print(f"  {zscore_path}")

    # Step 3.5: --results-dir からファイルを自動検出
    rdir = getattr(args, 'results_dir', None)
    if rdir and os.path.isdir(rdir):
        import glob as g
        def _find(pattern):
            matches = sorted(g.glob(os.path.join(rdir, pattern)))
            return matches[0] if matches else None
        def _find_all(pattern):
            return sorted(g.glob(os.path.join(rdir, pattern)))

        if not args.bam:
            args.bam = _find("alignment/*.bam") or _find("bam/*.bam")
        if not args.sample_cnr:
            # GATK gCNV denoised_cr (gVCFと同じディレクトリ)
            args.sample_cnr = _find("cnv/gatk_gcnv/*_gcnv_denoised_cr.tsv") or \
                              _find("cnv/gatk_gcnv/*denoisedCR.tsv") or \
                              _find("cnv/cnvkit/*.cnr") or \
                              _find("gcnv/segments/*denoised_cr.tsv")
        if not args.ensemble_bed:
            args.ensemble_bed = _find("cnv/ensemble/*_ensemble*.bed")
        if not getattr(args, 'dv_vcf', None):
            # joint VCF優先 (gVCFは巨大すぎてIGVがフリーズする — 絶対に使わない)
            args.dv_vcf = _find("variant_calling/glnexus/*_dv_joint.vcf.gz") or \
                          _find("variant_calling/glnexus/joint_dv_*.vcf.gz")
        if not getattr(args, 'gatk_vcf', None):
            args.gatk_vcf = _find("variant_calling/gatk/joint_gatk_*.vcf.gz")
        if not getattr(args, 'clinvar_vcf', None):
            args.clinvar_vcf = _find("clinvar/*_clinvar_PLP.vcf.gz")
        if not getattr(args, 'gcnv_vcf', None):
            args.gcnv_vcf = _find("cnv/gatk_gcnv/*_gcnv_segments.vcf.gz")
        # コントロールパネル: 100-ref denoised_cr.tsv の自動検出
        if not args.control_cnrs and not args.panel_stats:
            # gcnv_ref_panel_dir 内の denoised_cr.tsv を探す
            for ref_dir in [
                '/data/extradrive3/reference/20260318_ReadCount/gcnv_denoised_cr',
                '/data/extradrive3/reference/20260318_ReadCount/gCNV_denoised_cr',
            ]:
                if os.path.isdir(ref_dir):
                    ctrl_files = _find_all(os.path.join(ref_dir, "*.tsv"))
                    if ctrl_files:
                        args.control_cnrs = ctrl_files
                        print(f"  コントロールパネル自動検出: {len(ctrl_files)} サンプル ({ref_dir})")
                        break

    # Step 4: IGVセッションXML生成
    print("[4/5] IGV セッション XML 生成中...")

    session_xml = generate_igv_session_xml(
        bam_path=args.bam,
        ensemble_bed_path=args.ensemble_bed,
        sample_cn_path=sample_cn_path,
        control_median_path=control_median_path,
        control_q25_path=control_q25_path,
        control_q75_path=control_q75_path,
        zscore_path=zscore_path,
        dv_vcf_path=getattr(args, 'dv_vcf', None),
        gatk_vcf_path=getattr(args, 'gatk_vcf', None),
        clinvar_vcf_path=getattr(args, 'clinvar_vcf', None),
        gcnv_vcf_path=getattr(args, 'gcnv_vcf', None),
        extra_vcf_paths=getattr(args, 'extra_vcfs', []),
        genome=args.genome,
        locus=args.locus,
        sample_name=args.sample_name,
    )

    session_path = os.path.join(args.output_dir, f"{args.sample_name}_cnv_igv_session.xml")
    with open(session_path, "w") as f:
        f.write(session_xml)

    print(f"  {session_path}")

    # Step 5: サマリー
    print("[5/5] 完了!")
    print()
    print("=" * 60)
    print("IGV セッション構成:")
    print("=" * 60)
    print(f"  [1] Alignment      : {args.bam or '(なし)'}")
    print(f"  [2] DeepVariant    : {getattr(args, 'dv_vcf', None) or '(なし)'}")
    print(f"  [3] GATK HC        : {getattr(args, 'gatk_vcf', None) or '(なし)'}")
    print(f"  [4] ClinVar P/LP   : {getattr(args, 'clinvar_vcf', None) or '(なし)'}")
    print(f"  [5] CNV Ensemble   : {args.ensemble_bed or '(なし)'}")
    print(f"  [6] GATK gCNV      : {getattr(args, 'gcnv_vcf', None) or '(なし)'}")
    print(f"  [7] Sample CN      : {sample_cn_path}")
    print(f"  [8] Control Median : {control_median_path}")
    print(f"  [9] Control Q25    : {control_q25_path}")
    print(f"  [10] Control Q75   : {control_q75_path}")
    print(f"  [11] Z-score       : {zscore_path}")
    print()
    print(f"Session XML: {session_path}")
    print()
    print("IGVでの使い方:")
    print(f"  File > Open Session... > {session_path}")
    print()

    # Z-scoreの異常値サマリー
    zscore_bins_final = zscore_bins if sample_bins else []
    abnormal = [(c, s, e, z) for c, s, e, z in zscore_bins_final if abs(z) >= 3.0]
    if abnormal:
        print(f"Z-score |z| >= 3.0 の異常領域: {len(abnormal):,} bins")
        # 連続領域をマージして表示
        merged = []
        for c, s, e, z in sorted(abnormal):
            if merged and merged[-1][0] == c and s - merged[-1][2] <= 10000:
                merged[-1] = (c, merged[-1][1], e, max(abs(merged[-1][3]), abs(z)))
            else:
                merged.append((c, s, e, z))
        print(f"  ({len(merged)} 連続領域にマージ)")
        for c, s, e, z in merged[:20]:
            size = e - s
            print(f"  {c}:{s:,}-{e:,} ({size:,}bp) max|z|={z:.1f}")
        if len(merged) > 20:
            print(f"  ... 他 {len(merged) - 20} 領域")
    else:
        print("Z-score |z| >= 3.0 の異常領域: なし")


if __name__ == "__main__":
    main()
