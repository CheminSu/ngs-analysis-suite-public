#!/usr/bin/env python3
"""
mtDNA Trio Family Report Generator

Generates an Excel report combining per-sample mtDNA analysis results
for trio (proband + parents) family-level interpretation.

Sheets:
  1. Family Summary - Coverage, haplogroup, variant counts, maternal inheritance check
  2. De Novo Variants - Proband-specific variants absent in both parents
  3. Heteroplasmy Comparison - AF side-by-side comparison across family members
  4. All Variants - Full variant table with per-sample AF columns
"""

import argparse
import glob
import os
import sys
from collections import defaultdict

try:
    import pysam
except ImportError:
    pysam = None

try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    print("ERROR: openpyxl is required. Install with: pip install openpyxl", file=sys.stderr)
    sys.exit(1)


# ── mtDNA gene map (GRCh38/rCRS coordinates) ────────────────────────────────
MTDNA_GENES = [
    (577, 647, "MT-TF", "tRNA"),
    (648, 1601, "MT-RNR1", "rRNA"),
    (1602, 1670, "MT-TV", "tRNA"),
    (1671, 3229, "MT-RNR2", "rRNA"),
    (3230, 3304, "MT-TL1", "tRNA"),
    (3307, 4262, "MT-ND1", "protein"),
    (4263, 4331, "MT-TI", "tRNA"),
    (4329, 4400, "MT-TQ", "tRNA"),
    (4402, 4469, "MT-TM", "tRNA"),
    (4470, 5511, "MT-ND2", "protein"),
    (5512, 5579, "MT-TW", "tRNA"),
    (5587, 5655, "MT-TA", "tRNA"),
    (5657, 5729, "MT-TN", "tRNA"),
    (5730, 5891, "MT-TC", "tRNA"),
    (5892, 5960, "MT-TY", "tRNA"),
    (5904, 7445, "MT-CO1", "protein"),
    (7446, 7514, "MT-TS1", "tRNA"),
    (7518, 7585, "MT-TD", "tRNA"),
    (7586, 8269, "MT-CO2", "protein"),
    (8295, 8364, "MT-TK", "tRNA"),
    (8366, 8572, "MT-ATP8", "protein"),
    (8527, 9207, "MT-ATP6", "protein"),
    (9207, 9990, "MT-CO3", "protein"),
    (9991, 10058, "MT-TG", "tRNA"),
    (10059, 10404, "MT-ND3", "protein"),
    (10405, 10469, "MT-TR", "tRNA"),
    (10470, 10766, "MT-ND4L", "protein"),
    (10760, 12137, "MT-ND4", "protein"),
    (12138, 12206, "MT-TH", "tRNA"),
    (12207, 12265, "MT-TS2", "tRNA"),
    (12266, 12336, "MT-TL2", "tRNA"),
    (12337, 14148, "MT-ND5", "protein"),
    (14149, 14673, "MT-ND6", "protein"),
    (14674, 14742, "MT-TE", "tRNA"),
    (14747, 15887, "MT-CYB", "protein"),
    (15888, 15953, "MT-TT", "tRNA"),
    (15956, 16023, "MT-TP", "tRNA"),
    (16024, 16569, "D-loop", "regulatory"),
    (1, 576, "D-loop", "regulatory"),
]


def get_gene(pos):
    """Look up mtDNA gene by position."""
    for start, end, gene, gtype in MTDNA_GENES:
        if start <= pos <= end:
            return gene, gtype
    return "intergenic", "intergenic"


def parse_role_map(role_map_str):
    """Parse 'sampleA:proband,sampleB:mother,sampleC:father' into dict."""
    mapping = {}
    for item in role_map_str.split(","):
        item = item.strip()
        if ":" in item:
            sample_id, role = item.split(":", 1)
            mapping[sample_id.strip()] = role.strip()
    return mapping


def strip_prefix(filename, prefix):
    """Remove sample_prefix from filename to get sample ID."""
    base = os.path.basename(filename)
    if prefix and base.startswith(prefix):
        base = base[len(prefix):]
    return base


def find_sample_files(results_dir, sample_prefix=""):
    """Discover per-sample mtDNA output files in results directory."""
    samples = {}

    # Find stats files to identify samples
    stats_pattern = os.path.join(results_dir, "*_mtdna_stats.txt")
    for stats_file in glob.glob(stats_pattern):
        basename = os.path.basename(stats_file)
        sample_id = basename.replace("_mtdna_stats.txt", "")
        if sample_prefix:
            sample_id = sample_id.replace(sample_prefix, "", 1)

        sample_dir = os.path.dirname(stats_file)
        full_prefix = basename.replace("_mtdna_stats.txt", "")

        samples[sample_id] = {
            "full_prefix": full_prefix,
            "stats": stats_file,
            "haplogrep": os.path.join(sample_dir, f"{full_prefix}_haplogrep.txt"),
            "acmg": os.path.join(sample_dir, f"{full_prefix}_mtdna_acmg.tsv"),
            "vcf_annotated": os.path.join(sample_dir, f"{full_prefix}_mtdna_annotated.vcf.gz"),
            "vcf": os.path.join(sample_dir, f"{full_prefix}_mtdna.vcf.gz"),
        }

    return samples


def parse_stats(stats_file):
    """Parse mtDNA stats file into dict."""
    stats = {}
    if not os.path.exists(stats_file):
        return stats
    with open(stats_file) as f:
        for line in f:
            line = line.strip()
            if ":" in line:
                key, val = line.split(":", 1)
                stats[key.strip()] = val.strip()
    return stats


def parse_haplogrep(haplogrep_file):
    """Parse Haplogrep3 output file."""
    if not os.path.exists(haplogrep_file):
        return {"haplogroup": "N/A", "quality": "N/A"}
    with open(haplogrep_file) as f:
        lines = f.readlines()
    if len(lines) < 2:
        return {"haplogroup": "N/A", "quality": "N/A"}
    # Header: "SampleID" "Haplogroup" "Rank" "Quality" ...
    fields = lines[1].strip().split("\t")
    return {
        "haplogroup": fields[1].strip('"') if len(fields) > 1 else "N/A",
        "quality": fields[3].strip('"') if len(fields) > 3 else "N/A",
    }


def parse_acmg(acmg_file):
    """Parse ACMG classification TSV (skip ## comment lines)."""
    variants = []
    if not os.path.exists(acmg_file):
        return variants
    with open(acmg_file) as f:
        header = None
        for line in f:
            line = line.strip()
            if line.startswith("##"):
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
                continue
            if len(fields) >= len(header):
                row = dict(zip(header, fields))
                variants.append(row)
    return variants


def load_vcf_variants(vcf_file):
    """Load variants from VCF using pysam. Returns list of dicts."""
    variants = []
    if not os.path.exists(vcf_file):
        return variants

    if pysam is None:
        # Fallback: parse VCF manually
        return load_vcf_manual(vcf_file)

    try:
        vcf = pysam.VariantFile(vcf_file)
        for rec in vcf:
            for alt in rec.alts or []:
                af = None
                # Try FORMAT/AF first (Mutect2 mtDNA mode)
                if rec.samples:
                    sample = list(rec.samples.keys())[0]
                    if "AF" in rec.samples[sample]:
                        af_vals = rec.samples[sample]["AF"]
                        if isinstance(af_vals, tuple):
                            af = af_vals[0] if af_vals else None
                        else:
                            af = af_vals
                # Fallback to INFO/AF
                if af is None and "AF" in rec.info:
                    af_vals = rec.info["AF"]
                    if isinstance(af_vals, tuple):
                        af = af_vals[0] if af_vals else None
                    else:
                        af = af_vals

                gene, gtype = get_gene(rec.pos)
                filt = ";".join(rec.filter.keys()) if rec.filter else "."

                # Extract annotation INFO fields
                def _safe_info(k):
                    try:
                        v = rec.info.get(k)
                        if v is None:
                            return None
                        if isinstance(v, tuple):
                            return v[0] if v else None
                        return v
                    except (KeyError, TypeError):
                        return None

                variants.append({
                    "chrom": rec.chrom,
                    "pos": rec.pos,
                    "ref": rec.ref,
                    "alt": alt,
                    "af": float(af) if af is not None else None,
                    "filter": filt,
                    "gene": gene,
                    "gene_type": gtype,
                    "qual": rec.qual,
                    "mitomap_disease": _safe_info("MITOMAP_DISEASE"),
                    "mitomap_status": _safe_info("MITOMAP_STATUS"),
                    "mitotip_prediction": _safe_info("mitotip_trna_prediction"),
                    "pon_mt_trna": _safe_info("pon_mt_trna_prediction"),
                    "pon_ml_prob": _safe_info("pon_ml_probability_of_pathogenicity"),
                    "apogee2_score": _safe_info("APOGEE2_score"),
                    "apogee2_class": _safe_info("APOGEE2_class"),
                })
        vcf.close()
    except Exception as e:
        print(f"WARNING: Failed to parse VCF {vcf_file}: {e}", file=sys.stderr)

    return variants


def load_vcf_manual(vcf_file):
    """Fallback VCF parser without pysam (handles .vcf.gz via gzip)."""
    import gzip
    variants = []
    try:
        opener = gzip.open if vcf_file.endswith(".gz") else open
        with opener(vcf_file, "rt") as f:
            header_fields = []
            for line in f:
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    header_fields = line.strip().split("\t")
                    continue
                fields = line.strip().split("\t")
                if len(fields) < 8:
                    continue

                chrom = fields[0]
                pos = int(fields[1])
                ref = fields[3]
                alts = fields[4].split(",")
                filt = fields[6]

                # Parse AF from FORMAT field
                af = None
                if len(fields) > 9 and len(header_fields) > 9:
                    fmt_keys = fields[8].split(":")
                    fmt_vals = fields[9].split(":")
                    fmt_dict = dict(zip(fmt_keys, fmt_vals))
                    if "AF" in fmt_dict:
                        try:
                            af = float(fmt_dict["AF"].split(",")[0])
                        except ValueError:
                            pass

                for alt in alts:
                    if alt == "." or alt == "*":
                        continue
                    gene, gtype = get_gene(pos)
                    variants.append({
                        "chrom": chrom,
                        "pos": pos,
                        "ref": ref,
                        "alt": alt,
                        "af": af,
                        "filter": filt,
                        "gene": gene,
                        "gene_type": gtype,
                        "qual": None,
                    })
    except Exception as e:
        print(f"WARNING: Manual VCF parse failed for {vcf_file}: {e}", file=sys.stderr)

    return variants


# ── Excel styling ────────────────────────────────────────────────────────────
HEADER_FONT = Font(bold=True, color="FFFFFF", size=11)
HEADER_FILL = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
HEADER_ALIGN = Alignment(horizontal="center", vertical="center", wrap_text=True)
THIN_BORDER = Border(
    left=Side(style="thin"),
    right=Side(style="thin"),
    top=Side(style="thin"),
    bottom=Side(style="thin"),
)

ROLE_LABELS = {"proband": "Proband (発端者)", "mother": "Mother (母)", "father": "Father (父)"}
ROLE_ORDER = ["proband", "mother", "father"]

PASS_FILL = PatternFill(start_color="C6EFCE", end_color="C6EFCE", fill_type="solid")
WARN_FILL = PatternFill(start_color="FFC7CE", end_color="FFC7CE", fill_type="solid")
INFO_FILL = PatternFill(start_color="BDD7EE", end_color="BDD7EE", fill_type="solid")
# Pathogenicity color scale
PATHO_FILL = PatternFill(start_color="FF4444", end_color="FF4444", fill_type="solid")  # Red - pathogenic
PATHO_FONT = Font(bold=True, color="FFFFFF")
LP_FILL = PatternFill(start_color="FF8C00", end_color="FF8C00", fill_type="solid")     # Orange - likely pathogenic
LP_FONT = Font(bold=True, color="FFFFFF")
VUS_FILL = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")    # Light yellow - VUS
CONFIRMED_FILL = PatternFill(start_color="FF6666", end_color="FF6666", fill_type="solid")  # Red for MITOMAP Confirmed


def style_header(ws, ncols):
    """Apply header styling to first row."""
    for col in range(1, ncols + 1):
        cell = ws.cell(row=1, column=col)
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.alignment = HEADER_ALIGN
        cell.border = THIN_BORDER


def auto_width(ws):
    """Auto-adjust column widths."""
    for col in ws.columns:
        max_len = 0
        col_letter = get_column_letter(col[0].column)
        for cell in col:
            if cell.value:
                max_len = max(max_len, len(str(cell.value)))
        ws.column_dimensions[col_letter].width = min(max_len + 3, 40)


# ── Sheet generators ─────────────────────────────────────────────────────────
def write_family_summary(wb, sample_data, role_map):
    """Sheet 1: Family summary with maternal inheritance check."""
    ws = wb.active
    ws.title = "ファミリーサマリー"

    # Header
    headers = [
        "サンプルID", "ロール", "平均カバレッジ", "コピー数",
        "ハプログループ", "ハプログループ品質",
        "総バリアント数", "PASSバリアント数",
        "P/LP変異数", "VUS変異数"
    ]
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    # Data rows
    row = 2
    haplogroups = {}
    for role in ROLE_ORDER:
        for sample_id, data in sample_data.items():
            if data.get("role") != role:
                continue

            stats = data.get("stats", {})
            haplo = data.get("haplogrep", {})

            haplogroups[role] = haplo.get("haplogroup", "N/A")

            ws.cell(row=row, column=1, value=sample_id)
            ws.cell(row=row, column=2, value=ROLE_LABELS.get(role, role))
            ws.cell(row=row, column=3, value=stats.get("Mean mtDNA coverage", "N/A"))
            ws.cell(row=row, column=4, value=stats.get("mtDNA copy number", "N/A"))
            ws.cell(row=row, column=5, value=haplo.get("haplogroup", "N/A"))
            ws.cell(row=row, column=6, value=haplo.get("quality", "N/A"))
            ws.cell(row=row, column=7, value=stats.get("Total variants", "N/A"))
            ws.cell(row=row, column=8, value=stats.get("PASS variants", "N/A"))
            # ACMG counts: prefer actual ACMG TSV data over stats file
            acmg_list = data.get("acmg", [])
            if acmg_list:
                plp_count = sum(1 for a in acmg_list if a.get("Classification", "") in ("Pathogenic", "Likely_Pathogenic"))
                vus_count = sum(1 for a in acmg_list if a.get("Classification", "") == "VUS")
            else:
                plp_count = int(stats.get("ACMG P/LP variants", "0"))
                vus_count = int(stats.get("ACMG VUS variants", "0"))
            ws.cell(row=row, column=9, value=plp_count)
            ws.cell(row=row, column=10, value=vus_count)
            if plp_count > 0:
                ws.cell(row=row, column=9).fill = WARN_FILL
                ws.cell(row=row, column=9).font = Font(bold=True)

            for col in range(1, len(headers) + 1):
                ws.cell(row=row, column=col).border = THIN_BORDER

            row += 1

    # Maternal inheritance check
    row += 1
    ws.cell(row=row, column=1, value="母系遺伝チェック")
    ws.cell(row=row, column=1).font = Font(bold=True, size=12)
    row += 1

    mother_haplo = haplogroups.get("mother", "N/A")
    proband_haplo = haplogroups.get("proband", "N/A")
    father_haplo = haplogroups.get("father", "N/A")

    ws.cell(row=row, column=1, value="Mother ハプログループ")
    ws.cell(row=row, column=2, value=mother_haplo)
    row += 1
    ws.cell(row=row, column=1, value="Proband ハプログループ")
    ws.cell(row=row, column=2, value=proband_haplo)
    row += 1
    ws.cell(row=row, column=1, value="Father ハプログループ")
    ws.cell(row=row, column=2, value=father_haplo)
    row += 1

    # Inheritance verdict
    if mother_haplo != "N/A" and proband_haplo != "N/A":
        if mother_haplo == proband_haplo:
            ws.cell(row=row, column=1, value="判定")
            ws.cell(row=row, column=2, value=f"一致 (正常な母系遺伝)")
            ws.cell(row=row, column=2).fill = PASS_FILL
        else:
            ws.cell(row=row, column=1, value="判定")
            ws.cell(row=row, column=2, value=f"不一致 — 要確認 ({mother_haplo} ≠ {proband_haplo})")
            ws.cell(row=row, column=2).fill = WARN_FILL
    else:
        ws.cell(row=row, column=1, value="判定")
        ws.cell(row=row, column=2, value="ハプログループ情報不十分")
        ws.cell(row=row, column=2).fill = INFO_FILL

    row += 1
    if father_haplo != "N/A" and proband_haplo != "N/A":
        if father_haplo != proband_haplo:
            ws.cell(row=row, column=1, value="父系チェック")
            ws.cell(row=row, column=2, value=f"不一致 (正常: 父系mtDNAは遺伝しない)")
            ws.cell(row=row, column=2).fill = PASS_FILL
        else:
            ws.cell(row=row, column=1, value="父系チェック")
            ws.cell(row=row, column=2, value=f"一致 — 異常 (父系mtDNA遺伝の可能性)")
            ws.cell(row=row, column=2).fill = WARN_FILL

    auto_width(ws)


def write_acmg_classification(wb, sample_data):
    """Sheet 2: ACMG/AMP classification results (McCormick 2020)."""
    ws = wb.create_sheet("ACMG分類")

    headers = [
        "サンプルID", "ロール", "POS", "REF", "ALT", "遺伝子",
        "Consequence", "FILTER", "AF(heteroplasmy)", "gnomAD_AF",
        "MITOMAP疾患", "MITOMAPステータス", "APOGEE2スコア", "APOGEE2分類",
        "ACMGエビデンス", "ACMG分類", "信頼度注記"
    ]
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    row = 2
    for role in ROLE_ORDER:
        for sid, data in sample_data.items():
            if data.get("role") != role:
                continue
            acmg_list = data.get("acmg", [])
            # Only show P/LP/VUS (skip Benign/Likely_Benign)
            for a in acmg_list:
                cls = a.get("Classification", "")
                if cls in ("Benign", "Likely_Benign"):
                    continue

                ws.cell(row=row, column=1, value=sid)
                ws.cell(row=row, column=2, value=ROLE_LABELS.get(role, role))
                ws.cell(row=row, column=3, value=a.get("POS", ""))
                ws.cell(row=row, column=4, value=a.get("REF", ""))
                ws.cell(row=row, column=5, value=a.get("ALT", ""))
                ws.cell(row=row, column=6, value=a.get("Gene", ""))
                ws.cell(row=row, column=7, value=a.get("Consequence", ""))
                ws.cell(row=row, column=8, value=a.get("FILTER", ""))
                ws.cell(row=row, column=9, value=a.get("AF(heteroplasmy)", ""))
                ws.cell(row=row, column=10, value=a.get("gnomAD_AF", ""))
                ws.cell(row=row, column=11, value=a.get("MITOMAP_disease", ""))

                status_val = a.get("MITOMAP_status", "")
                ws.cell(row=row, column=12, value=status_val)
                _color_pathogenicity(ws.cell(row=row, column=12), status_val)

                ws.cell(row=row, column=13, value=a.get("APOGEE2_score", ""))
                ws.cell(row=row, column=14, value=a.get("APOGEE2_class", ""))
                ws.cell(row=row, column=15, value=a.get("Criteria_met", ""))

                cls_cell = ws.cell(row=row, column=16, value=cls)
                _color_pathogenicity(cls_cell, cls)

                ws.cell(row=row, column=17, value=a.get("Confidence_note", ""))

                for col in range(1, len(headers) + 1):
                    ws.cell(row=row, column=col).border = THIN_BORDER
                row += 1

    if row == 2:
        ws.cell(row=2, column=1, value="ACMG P/LP/VUSバリアントは検出されませんでした")
        ws.cell(row=2, column=1).font = Font(italic=True)

    auto_width(ws)


def write_denovo_variants(wb, sample_data):
    """Sheet 2: De novo variants (proband-only, absent in both parents)."""
    ws = wb.create_sheet("De Novo変異")

    headers = [
        "CHROM", "POS", "REF", "ALT", "遺伝子", "遺伝子タイプ",
        "Proband AF", "Filter", "QUAL"
    ]
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    # Collect variant keys per role
    role_variants = {}
    for sample_id, data in sample_data.items():
        role = data.get("role", "unknown")
        variants = data.get("variants", [])
        var_set = set()
        for v in variants:
            var_set.add((v["chrom"], v["pos"], v["ref"], v["alt"]))
        role_variants[role] = {"set": var_set, "variants": {
            (v["chrom"], v["pos"], v["ref"], v["alt"]): v for v in variants
        }}

    proband_vars = role_variants.get("proband", {"set": set(), "variants": {}})
    mother_vars = role_variants.get("mother", {"set": set()})
    father_vars = role_variants.get("father", {"set": set()})

    denovo = proband_vars["set"] - mother_vars["set"] - father_vars["set"]

    row = 2
    for key in sorted(denovo, key=lambda x: x[1]):
        v = proband_vars["variants"].get(key)
        if v is None:
            continue
        ws.cell(row=row, column=1, value=v["chrom"])
        ws.cell(row=row, column=2, value=v["pos"])
        ws.cell(row=row, column=3, value=v["ref"])
        ws.cell(row=row, column=4, value=v["alt"])
        ws.cell(row=row, column=5, value=v["gene"])
        ws.cell(row=row, column=6, value=v["gene_type"])
        ws.cell(row=row, column=7, value=f"{v['af']:.4f}" if v["af"] is not None else "N/A")
        ws.cell(row=row, column=8, value=v["filter"])
        ws.cell(row=row, column=9, value=v["qual"])

        for col in range(1, len(headers) + 1):
            ws.cell(row=row, column=col).border = THIN_BORDER
        row += 1

    if row == 2:
        ws.cell(row=2, column=1, value="De novo変異は検出されませんでした")
        ws.cell(row=2, column=1).font = Font(italic=True)

    auto_width(ws)


def write_heteroplasmy_comparison(wb, sample_data):
    """Sheet 3: Heteroplasmy (AF) comparison across family members."""
    ws = wb.create_sheet("ヘテロプラスミー比較")

    # Determine sample order
    ordered_samples = []
    for role in ROLE_ORDER:
        for sid, data in sample_data.items():
            if data.get("role") == role:
                ordered_samples.append((sid, role))

    headers = ["CHROM", "POS", "REF", "ALT", "遺伝子"]
    for sid, role in ordered_samples:
        headers.append(f"{sid}\n({ROLE_LABELS.get(role, role)})\nAF")
    headers.append("母子AF差")

    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    # Collect all variant positions
    all_positions = set()
    sample_var_map = {}
    for sid, data in sample_data.items():
        var_dict = {}
        for v in data.get("variants", []):
            key = (v["chrom"], v["pos"], v["ref"], v["alt"])
            all_positions.add(key)
            var_dict[key] = v
        sample_var_map[sid] = var_dict

    # Find proband and mother sample IDs
    proband_sid = None
    mother_sid = None
    for sid, role in ordered_samples:
        if role == "proband":
            proband_sid = sid
        elif role == "mother":
            mother_sid = sid

    row = 2
    for key in sorted(all_positions, key=lambda x: x[1]):
        chrom, pos, ref, alt = key
        gene, _ = get_gene(pos)

        ws.cell(row=row, column=1, value=chrom)
        ws.cell(row=row, column=2, value=pos)
        ws.cell(row=row, column=3, value=ref)
        ws.cell(row=row, column=4, value=alt)
        ws.cell(row=row, column=5, value=gene)

        proband_af = None
        mother_af = None

        for col_idx, (sid, role) in enumerate(ordered_samples):
            v = sample_var_map.get(sid, {}).get(key)
            if v and v["af"] is not None:
                af_val = v["af"]
                ws.cell(row=row, column=6 + col_idx, value=round(af_val, 4))
                if sid == proband_sid:
                    proband_af = af_val
                if sid == mother_sid:
                    mother_af = af_val
            else:
                ws.cell(row=row, column=6 + col_idx, value=0 if v else "-")

        # Mother-child AF difference
        diff_col = 6 + len(ordered_samples)
        if proband_af is not None and mother_af is not None:
            diff = abs(proband_af - mother_af)
            ws.cell(row=row, column=diff_col, value=round(diff, 4))
            if diff > 0.1:
                ws.cell(row=row, column=diff_col).fill = WARN_FILL
        else:
            ws.cell(row=row, column=diff_col, value="-")

        for col in range(1, len(headers) + 1):
            ws.cell(row=row, column=col).border = THIN_BORDER

        row += 1

    auto_width(ws)


def write_all_variants(wb, sample_data):
    """Sheet 4: All variants across all samples."""
    ws = wb.create_sheet("全バリアント一覧")

    ordered_samples = []
    for role in ROLE_ORDER:
        for sid, data in sample_data.items():
            if data.get("role") == role:
                ordered_samples.append((sid, role))

    headers = ["CHROM", "POS", "REF", "ALT", "遺伝子", "遺伝子タイプ"]
    for sid, role in ordered_samples:
        headers.append(f"{sid}\nAF")
        headers.append(f"{sid}\nFilter")
    headers.append("共有パターン")

    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    # Collect all positions
    all_positions = set()
    sample_var_map = {}
    for sid, data in sample_data.items():
        var_dict = {}
        for v in data.get("variants", []):
            key = (v["chrom"], v["pos"], v["ref"], v["alt"])
            all_positions.add(key)
            var_dict[key] = v
        sample_var_map[sid] = var_dict

    row = 2
    for key in sorted(all_positions, key=lambda x: x[1]):
        chrom, pos, ref, alt = key
        gene, gtype = get_gene(pos)

        ws.cell(row=row, column=1, value=chrom)
        ws.cell(row=row, column=2, value=pos)
        ws.cell(row=row, column=3, value=ref)
        ws.cell(row=row, column=4, value=alt)
        ws.cell(row=row, column=5, value=gene)
        ws.cell(row=row, column=6, value=gtype)

        # Per-sample AF and filter
        present_roles = set()
        for col_idx, (sid, role) in enumerate(ordered_samples):
            base_col = 7 + col_idx * 2
            v = sample_var_map.get(sid, {}).get(key)
            if v:
                present_roles.add(role)
                af_str = f"{v['af']:.4f}" if v["af"] is not None else "N/A"
                ws.cell(row=row, column=base_col, value=af_str)
                ws.cell(row=row, column=base_col + 1, value=v["filter"])
            else:
                ws.cell(row=row, column=base_col, value="-")
                ws.cell(row=row, column=base_col + 1, value="-")

        # Sharing pattern
        pattern_col = 7 + len(ordered_samples) * 2
        if len(present_roles) == 3:
            pattern = "全員共有"
        elif present_roles == {"proband", "mother"}:
            pattern = "母子共有"
        elif present_roles == {"proband", "father"}:
            pattern = "父子共有 (異常)"
        elif present_roles == {"mother", "father"}:
            pattern = "両親共有"
        elif present_roles == {"proband"}:
            pattern = "Proband固有 (de novo候補)"
        elif present_roles == {"mother"}:
            pattern = "母のみ"
        elif present_roles == {"father"}:
            pattern = "父のみ"
        else:
            pattern = ",".join(sorted(present_roles))

        ws.cell(row=row, column=pattern_col, value=pattern)

        for col in range(1, len(headers) + 1):
            ws.cell(row=row, column=col).border = THIN_BORDER

        row += 1

    auto_width(ws)


def _color_pathogenicity(cell, value):
    """Apply color based on pathogenicity prediction string."""
    if value is None:
        return
    v = str(value).lower()
    if "pathogenic" in v and "likely" not in v and "benign" not in v:
        cell.fill = PATHO_FILL
        cell.font = PATHO_FONT
    elif "likely_pathogenic" in v or "likely-pathogenic" in v:
        cell.fill = LP_FILL
        cell.font = LP_FONT
    elif "vus" in v:
        cell.fill = VUS_FILL
    elif "confirmed" in v:
        cell.fill = CONFIRMED_FILL
        cell.font = PATHO_FONT


def write_mitomap_disease(wb, sample_data):
    """Sheet 5: MITOMAP disease associations."""
    ws = wb.create_sheet("MITOMAP疾患関連")

    headers = [
        "サンプルID", "ロール", "バリアント", "POS", "REF", "ALT",
        "AF", "遺伝子", "疾患", "ステータス", "Filter"
    ]
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    row = 2
    for role in ROLE_ORDER:
        for sid, data in sample_data.items():
            if data.get("role") != role:
                continue
            for v in data.get("variants", []):
                if not v.get("mitomap_disease"):
                    continue
                ws.cell(row=row, column=1, value=sid)
                ws.cell(row=row, column=2, value=ROLE_LABELS.get(role, role))
                ws.cell(row=row, column=3, value=f"m.{v['pos']}{v['ref']}>{v['alt']}")
                ws.cell(row=row, column=4, value=v["pos"])
                ws.cell(row=row, column=5, value=v["ref"])
                ws.cell(row=row, column=6, value=v["alt"])
                ws.cell(row=row, column=7, value=f"{v['af']:.3f}" if v["af"] is not None else "N/A")
                ws.cell(row=row, column=8, value=v["gene"])
                ws.cell(row=row, column=9, value=str(v["mitomap_disease"]))
                status_val = str(v.get("mitomap_status", ""))
                ws.cell(row=row, column=10, value=status_val)
                _color_pathogenicity(ws.cell(row=row, column=10), status_val)
                ws.cell(row=row, column=11, value=v["filter"])

                # Color entire row if Confirmed
                if "confirmed" in status_val.lower():
                    for col in range(1, len(headers) + 1):
                        if col != 10:
                            ws.cell(row=row, column=col).fill = PatternFill(
                                start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")

                for col in range(1, len(headers) + 1):
                    ws.cell(row=row, column=col).border = THIN_BORDER
                row += 1

    if row == 2:
        ws.cell(row=2, column=1, value="MITOMAP疾患関連バリアントは検出されませんでした")
        ws.cell(row=2, column=1).font = Font(italic=True)

    auto_width(ws)


def write_trna_predictions(wb, sample_data):
    """Sheet 6: tRNA pathogenicity predictions (MitoTIP + PON-mt-tRNA)."""
    ws = wb.create_sheet("tRNA病原性予測")

    headers = [
        "サンプルID", "ロール", "バリアント", "POS", "REF", "ALT",
        "AF", "遺伝子", "MitoTIP予測", "PON-mt-tRNA予測",
        "PON-ml確率", "Filter"
    ]
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    row = 2
    for role in ROLE_ORDER:
        for sid, data in sample_data.items():
            if data.get("role") != role:
                continue
            for v in data.get("variants", []):
                mitotip = v.get("mitotip_prediction")
                pon_trna = v.get("pon_mt_trna")
                if not mitotip and not pon_trna:
                    continue
                ws.cell(row=row, column=1, value=sid)
                ws.cell(row=row, column=2, value=ROLE_LABELS.get(role, role))
                ws.cell(row=row, column=3, value=f"m.{v['pos']}{v['ref']}>{v['alt']}")
                ws.cell(row=row, column=4, value=v["pos"])
                ws.cell(row=row, column=5, value=v["ref"])
                ws.cell(row=row, column=6, value=v["alt"])
                ws.cell(row=row, column=7, value=f"{v['af']:.3f}" if v["af"] is not None else "N/A")
                ws.cell(row=row, column=8, value=v["gene"])

                mitotip_str = str(mitotip) if mitotip else "-"
                ws.cell(row=row, column=9, value=mitotip_str)
                _color_pathogenicity(ws.cell(row=row, column=9), mitotip_str)

                pon_str = str(pon_trna) if pon_trna else "-"
                ws.cell(row=row, column=10, value=pon_str)
                _color_pathogenicity(ws.cell(row=row, column=10), pon_str)

                pon_ml = v.get("pon_ml_prob")
                ws.cell(row=row, column=11, value=f"{float(pon_ml):.3f}" if pon_ml is not None else "-")

                ws.cell(row=row, column=12, value=v["filter"])

                for col in range(1, len(headers) + 1):
                    ws.cell(row=row, column=col).border = THIN_BORDER
                row += 1

    if row == 2:
        ws.cell(row=2, column=1, value="tRNA病原性予測バリアントは検出されませんでした")
        ws.cell(row=2, column=1).font = Font(italic=True)

    auto_width(ws)


def write_apogee2_pathogenic(wb, sample_data):
    """Sheet 7: APOGEE2 pathogenic/VUS+ predictions."""
    ws = wb.create_sheet("APOGEE2病原性予測")

    headers = [
        "サンプルID", "ロール", "バリアント", "POS", "REF", "ALT",
        "AF", "遺伝子", "APOGEE2スコア", "APOGEE2分類", "Filter"
    ]
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, len(headers))

    row = 2
    for role in ROLE_ORDER:
        for sid, data in sample_data.items():
            if data.get("role") != role:
                continue
            for v in data.get("variants", []):
                apogee_class = v.get("apogee2_class")
                if not apogee_class:
                    continue
                # Only include pathogenic, likely-pathogenic, VUS+, VUS
                cl = str(apogee_class).lower()
                if cl in ("benign", "likely-benign", "likely_benign"):
                    continue

                ws.cell(row=row, column=1, value=sid)
                ws.cell(row=row, column=2, value=ROLE_LABELS.get(role, role))
                ws.cell(row=row, column=3, value=f"m.{v['pos']}{v['ref']}>{v['alt']}")
                ws.cell(row=row, column=4, value=v["pos"])
                ws.cell(row=row, column=5, value=v["ref"])
                ws.cell(row=row, column=6, value=v["alt"])
                ws.cell(row=row, column=7, value=f"{v['af']:.3f}" if v["af"] is not None else "N/A")
                ws.cell(row=row, column=8, value=v["gene"])

                score = v.get("apogee2_score")
                ws.cell(row=row, column=9, value=f"{float(score):.3f}" if score is not None else "-")

                class_str = str(apogee_class)
                ws.cell(row=row, column=10, value=class_str)
                _color_pathogenicity(ws.cell(row=row, column=10), class_str)

                ws.cell(row=row, column=11, value=v["filter"])

                for col in range(1, len(headers) + 1):
                    ws.cell(row=row, column=col).border = THIN_BORDER
                row += 1

    if row == 2:
        ws.cell(row=2, column=1, value="APOGEE2病原性/VUS+バリアントは検出されませんでした")
        ws.cell(row=2, column=1).font = Font(italic=True)

    auto_width(ws)


# ── Main ─────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="mtDNA Trio Family Report Generator"
    )
    parser.add_argument(
        "--results-dir", required=True,
        help="Directory containing per-sample mtDNA results"
    )
    parser.add_argument(
        "--role-map", required=True,
        help="Sample:role mapping (e.g., '108A:proband,109A:mother,110A:father')"
    )
    parser.add_argument(
        "--output", default="mtdna_family_report.xlsx",
        help="Output Excel file path"
    )
    parser.add_argument(
        "--sample-prefix", default="",
        help="Common sample prefix to strip from filenames"
    )
    args = parser.parse_args()

    role_map = parse_role_map(args.role_map)
    if not role_map:
        print("ERROR: No valid role mappings provided", file=sys.stderr)
        sys.exit(1)

    print(f"[mtDNA Family Report] Results dir: {args.results_dir}")
    print(f"[mtDNA Family Report] Role map: {role_map}")
    print(f"[mtDNA Family Report] Sample prefix: '{args.sample_prefix}'")

    # Discover sample files
    sample_files = find_sample_files(args.results_dir, args.sample_prefix)
    print(f"[mtDNA Family Report] Found {len(sample_files)} samples: {list(sample_files.keys())}")

    if not sample_files:
        print("WARNING: No mtDNA output files found", file=sys.stderr)
        sys.exit(0)

    # Match samples to roles
    sample_data = {}
    for sample_id, files in sample_files.items():
        # Try to match sample_id to role_map
        matched_role = None
        for map_id, role in role_map.items():
            if map_id in sample_id or sample_id in map_id:
                matched_role = role
                break

        if matched_role is None:
            print(f"WARNING: Could not determine role for sample {sample_id}", file=sys.stderr)
            matched_role = "unknown"

        print(f"[mtDNA Family Report] {sample_id} -> {matched_role}")

        # Load data
        stats = parse_stats(files["stats"])
        haplo = parse_haplogrep(files["haplogrep"])

        # Use haplogroup from stats if haplogrep file is missing
        if haplo["haplogroup"] == "N/A" and "Haplogroup" in stats:
            haplo["haplogroup"] = stats["Haplogroup"]

        # Load VCF (prefer annotated, fallback to base)
        vcf_path = files["vcf_annotated"] if os.path.exists(files["vcf_annotated"]) else files["vcf"]
        variants = load_vcf_variants(vcf_path) if os.path.exists(vcf_path) else []
        print(f"  Loaded {len(variants)} variants from {os.path.basename(vcf_path)}")

        # Load ACMG
        acmg = parse_acmg(files["acmg"])

        sample_data[sample_id] = {
            "role": matched_role,
            "stats": stats,
            "haplogrep": haplo,
            "variants": variants,
            "acmg": acmg,
        }

    # Generate Excel
    wb = Workbook()
    write_family_summary(wb, sample_data, role_map)
    write_acmg_classification(wb, sample_data)
    write_denovo_variants(wb, sample_data)
    write_mitomap_disease(wb, sample_data)
    write_trna_predictions(wb, sample_data)
    write_apogee2_pathogenic(wb, sample_data)
    write_heteroplasmy_comparison(wb, sample_data)
    write_all_variants(wb, sample_data)

    # Save
    output_dir = os.path.dirname(args.output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    wb.save(args.output)
    print(f"[mtDNA Family Report] Report saved: {args.output}")


if __name__ == "__main__":
    main()
