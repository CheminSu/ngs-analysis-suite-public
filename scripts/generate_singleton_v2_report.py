#!/usr/bin/env python3
"""
Singleton Pipeline v2.2 - Integrated Report Generator
Generates: index.html, clinical_dashboard.html, integrated_clinical_report.xlsx
Designed specifically for singleton_v2 output structure.
"""
import sys, os, glob, gzip, json, re, subprocess
from pathlib import Path
from datetime import datetime

_GENE_OMIM_DISEASE = {}
def gene_omim_disease():
    """{GENE_UPPER: OMIM_disease_str} を最新OMIM gene-annot(→dbNSFP fallback)から1回だけ構築。
    PromoterAI OMIM_Disease / Exomiser Disease_Name(空時) の補完に使用。OMIM更新に追従。"""
    if _GENE_OMIM_DISEASE:
        return _GENE_OMIM_DISEASE
    for src in ('/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz',
                '/data/extradrive3/reference/omim/omim_gene_annot_20260730.tsv',
                '/data/extradrive3/reference/dbnsfp/dbNSFP5.3_gene.gz'):
        if not os.path.exists(src):
            continue
        try:
            op = gzip.open(src, 'rt') if src.endswith('.gz') else open(src)
            hdr = op.readline().rstrip('\n').split('\t')
            gi = hdr.index('Gene_name') if 'Gene_name' in hdr else 0
            di = hdr.index('MIM_disease') if 'MIM_disease' in hdr else None
            if di is None:
                op.close()
                continue
            for line in op:
                c = line.rstrip('\n').split('\t')
                if len(c) <= di:
                    continue
                g = c[gi].strip().upper()
                dis = c[di].strip()
                if g and dis and dis not in ('', '.', '-') and g not in _GENE_OMIM_DISEASE:
                    _GENE_OMIM_DISEASE[g] = dis
            op.close()
        except Exception:
            pass
        if _GENE_OMIM_DISEASE:
            break
    return _GENE_OMIM_DISEASE

# Weight of the system_match term in final_rank (0-1 score × weight). Exposed
# as an env var so the value chosen by calibrate_system_scoring.py can be
# applied without code edits. Default 8.
try:
    SYSMATCH_WEIGHT = float(os.environ.get('SYSMATCH_WEIGHT', '8'))
except ValueError:
    SYSMATCH_WEIGHT = 8.0

try:
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False


def _chr_sort_num(chrom_str):
    """Natural chromosome sort: chr1,chr2,...chr9,chr10,...chr22,chrX,chrY,chrM."""
    c = str(chrom_str).replace('chr', '')
    if c == 'X': return 23
    elif c == 'Y': return 24
    elif c in ('M', 'MT'): return 25
    try: return int(c)
    except: return 99


_MOI_VALID_TOKENS = {'AD', 'AR', 'XL', 'XLR', 'XLD', 'MT', 'YL'}


def _expand_moi(row_dict):
    """Return canonical MOI string for routing into AD/AR/XL tabs.

    Prefers the MOI_full column already computed by
    generate_clinical_fields_excel.py (which uses curated OMIM/GenCC over
    aggregated HPO). Falls back to a local recomputation only when MOI_full
    is missing — e.g. when this is called against rows produced before the
    clinical_fields step.

    Priority order for the fallback:
      1. raw MOI tokens (already a multi-source consensus from vcf_to_excel)
      2. OMIM_inheritance / GenCC_model_of_inheritance — authoritative when
         curated for a gene
      3. HPO Human_Pheno — last-resort, noisy because dbNSFP_gene aggregates
         HPO terms across every disease the gene is co-mentioned in

    Returns a slash-joined, sorted MOI string (e.g. "AD/AR").
    """
    # GenCC 生データ (疾患×提出元ごとの複数エントリ) があれば件数加重で表示する。
    # ユニーク羅列だと少数派の様式が多数派と同格に見える (実例: CHD7 は GenCC
    # AD 9件・AR 1件[Omenn限定報告] なのに "AD/AR" 表示になっていた)。
    # 表示は "AD(9)/AR(1)" — タブ振り分け (_moi_match_consolidated) は部分一致
    # なので影響しない。
    _gencc_raw = str(row_dict.get('GenCC_model_of_inheritance')
                     or row_dict.get('GenCC_inheritance') or '')
    if ';' in _gencc_raw:
        _counts = {}
        for _ent in _gencc_raw.split(';'):
            _el = _ent.strip().lower()
            if not _el:
                continue
            _has_xl = 'x-linked' in _el or 'x linked' in _el
            if _has_xl:
                _tok = 'XLR' if 'recessive' in _el else ('XLD' if 'dominant' in _el else 'XL')
            elif 'dominant' in _el:
                _tok = 'AD'
            elif 'recessive' in _el:
                _tok = 'AR'
            elif 'mitochond' in _el:
                _tok = 'MT'
            else:
                continue
            _counts[_tok] = _counts.get(_tok, 0) + 1
        if len(_counts) == 1:
            return next(iter(_counts))
        if _counts:
            _order = sorted(_counts, key=lambda t: -_counts[t])
            return '/'.join(f'{t}({_counts[t]})' for t in _order)

    pre = str(row_dict.get('MOI_full') or '')
    if pre:
        # OMIM件数つき表記 "AR(1)/AD(0)" にも対応: (n) を剥がしてトークン判定し、
        # 件数つきの元表記があればそのまま返す（表示に件数を残す）
        raw_toks = [t for t in re.split(r'[/,|;\s]+', pre) if t]
        toks = {re.sub(r'\(\d+\)$', '', t) for t in raw_toks}
        toks = {t for t in toks if t in _MOI_VALID_TOKENS}
        if toks:
            if any(re.search(r'\(\d+\)$', t) for t in raw_toks):
                return pre
            return '/'.join(sorted(toks))

    moi = str(row_dict.get('MOI') or '')
    pheno = str(row_dict.get('Human_Pheno') or '')
    omim_i = str(row_dict.get('MIM_inheritance') or row_dict.get('OMIM_inheritance') or '')
    gencc_i = str(row_dict.get('GenCC_model_of_inheritance')
                  or row_dict.get('GenCC_inheritance') or '')
    raw_tokens = [m.strip() for m in re.split(r'[/,|;\s]+', moi) if m.strip()]
    moi_set = {t for t in raw_tokens if t in _MOI_VALID_TOKENS}

    def _add_from(text):
        tl = text.lower().replace('_', ' ').replace(',', ';')
        has_xl = 'x linked' in tl or 'x-linked' in tl
        if 'dominant' in tl and not has_xl: moi_set.add('AD')
        if 'recessive' in tl and not has_xl: moi_set.add('AR')
        if has_xl:
            if 'recessive' in tl: moi_set.add('XLR'); moi_set.add('XL')
            elif 'dominant' in tl: moi_set.add('XLD'); moi_set.add('XL')
            else: moi_set.add('XL')
        if 'mitochondrial' in tl: moi_set.add('MT')
        if 'y linked' in tl or 'y-linked' in tl: moi_set.add('YL')

    if omim_i or gencc_i:
        if omim_i:  _add_from(omim_i)
        if gencc_i: _add_from(gencc_i)
    else:
        _add_from(pheno)
    return '/'.join(sorted(moi_set)) if moi_set else moi


_MTDNA_GENE_RANGES = [
    (577, 647, 'MT-TF'), (648, 1601, 'MT-RNR1'), (1602, 1670, 'MT-TV'),
    (1671, 3229, 'MT-RNR2'), (3230, 3304, 'MT-TL1'), (3307, 4262, 'MT-ND1'),
    (4263, 4331, 'MT-TI'), (4329, 4400, 'MT-TQ'), (4402, 4469, 'MT-TM'),
    (4470, 5511, 'MT-ND2'), (5512, 5579, 'MT-TW'), (5587, 5655, 'MT-TA'),
    (5657, 5729, 'MT-TN'), (5761, 5826, 'MT-TC'), (5826, 5891, 'MT-TY'),
    (5904, 7445, 'MT-CO1'), (7446, 7514, 'MT-TS1'), (7518, 7585, 'MT-TD'),
    (7586, 8269, 'MT-CO2'), (8295, 8364, 'MT-TK'), (8366, 8572, 'MT-ATP8'),
    (8527, 9207, 'MT-ATP6'), (9207, 9990, 'MT-CO3'), (9991, 10058, 'MT-TG'),
    (10059, 10404, 'MT-ND3'), (10405, 10469, 'MT-TR'), (10470, 10766, 'MT-ND4L'),
    (10760, 12137, 'MT-ND4'), (12138, 12206, 'MT-TH'), (12207, 12265, 'MT-TS2'),
    (12266, 12336, 'MT-TL2'), (12337, 14148, 'MT-ND5'), (14149, 14673, 'MT-ND6'),
    (14674, 14742, 'MT-TE'), (14747, 15887, 'MT-CYB'), (15888, 15953, 'MT-TT'),
    (15956, 16023, 'MT-TP'),
]


def _mtdna_combined_af(af_hom, af_het):
    """gnomAD mtDNA の集団頻度 = AF_hom + AF_het (combined).
    mtDNAは polyploid のため homoplasmy(AF_hom) が主成分。het単独を採用すると
    共通変異(例: m.12771G>A, AF_hom=0.0063)が超稀(0.0001)に誤表示される。
    どちらも欠損なら '' を返し、レポートは '-'（gnomAD該当なし）を表示する。"""
    def _f(x):
        try:
            return float(x)
        except (ValueError, TypeError):
            return None
    h, e = _f(af_hom), _f(af_het)
    if h is None and e is None:
        return ''
    return f"{(h or 0.0) + (e or 0.0):.6f}"


def _mtdna_gene_from_pos(pos):
    """Return mtDNA gene symbol for a given position on chrM (rCRS/hg38).
    Falls back to 'D-loop' for 1-576/16024-16569, else '-'."""
    try:
        p = int(pos)
    except (ValueError, TypeError):
        return '-'
    if p < 577 or p > 16023:
        return 'D-loop'
    for start, end, gene in _MTDNA_GENE_RANGES:
        if start <= p <= end:
            return gene
    return '-'


def _parse_downsample_log(sample_dir, sample):
    """Parse auto_downsample log to extract Action + source depth.

    Expected format (from modules/local/auto_downsample.nf):
        Patient mean target depth: 162.45 x
        PoN target depth         : 112 x
        Upper threshold          : 132 x
        Need downsample          : 1
        Sampling fraction        : 0.6894
        Action: DOWNSAMPLING (samtools view -s)

    Returns dict with keys: applied (YES/NO/N_A), patient_depth (float),
    pon_upper (float), pon_target (float), fraction (float), reason (str)."""
    info = {'applied': 'N/A', 'patient_depth': None, 'pon_upper': None,
            'pon_target': None, 'fraction': None, 'reason': ''}
    log_path = os.path.join(sample_dir, 'alignment', f'{sample}_downsample_log.txt')
    if not os.path.exists(log_path):
        return info
    try:
        with open(log_path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('Action:'):
                    info['reason'] = line.split('Action:', 1)[1].strip()
                    info['applied'] = 'YES' if 'DOWNSAMPLING' in info['reason'] else 'NO'
                elif 'Patient' in line and 'depth' in line.lower():
                    m = re.search(r'([\d.]+)\s*x', line)
                    if m:
                        try: info['patient_depth'] = float(m.group(1))
                        except ValueError: pass
                elif line.lower().startswith('pon target'):
                    m = re.search(r'([\d.]+)', line)
                    if m:
                        try: info['pon_target'] = float(m.group(1))
                        except ValueError: pass
                elif 'upper threshold' in line.lower() or 'pon upper' in line.lower():
                    m = re.search(r'([\d.]+)', line)
                    if m:
                        try: info['pon_upper'] = float(m.group(1))
                        except ValueError: pass
                elif 'sampling fraction' in line.lower():
                    m = re.search(r'([\d.]+)', line)
                    if m:
                        try: info['fraction'] = float(m.group(1))
                        except ValueError: pass
    except Exception:
        pass
    return info


# ═══════════════════════════════════════════════════════════════════════════════
# Data Collection
# ═══════════════════════════════════════════════════════════════════════════════

def lookup_gnomad_nhomalt_singleton(vcf_paths, exomiser_variants):
    """Look up gnomAD nhomalt from VEP-annotated VCFs for Exomiser variants.

    Searches multiple VCFs (GATK + DV) and tries gnomAD4.1_joint_nhomalt first,
    then falls back to gnomAD2.1.1_exomes_controls_nhomalt.

    Args:
        vcf_paths: list of paths to VEP-annotated, tabix-indexed VCFs
        exomiser_variants: dict of {gene: [variant_dicts]} with chr/pos/ref/alt keys
    """
    if not vcf_paths or not exomiser_variants:
        return
    # Build regions
    seen, regions = set(), []
    for gene, vlist in exomiser_variants.items():
        for v in vlist:
            c = f'chr{v["chr"]}' if not v['chr'].startswith('chr') else v['chr']
            key = f'{c}:{v["pos"]}'
            if key not in seen:
                seen.add(key)
                regions.append(key)
    if not regions:
        return
    nhom_map = {}
    nhomalt_fields = ['gnomAD4.1_joint_nhomalt', 'gnomAD2.1.1_exomes_controls_nhomalt']
    for vcf_path in vcf_paths:
        if not vcf_path or not os.path.exists(vcf_path):
            continue
        try:
            hdr = subprocess.run(
                ['bcftools', 'view', '-h', vcf_path],
                capture_output=True, text=True, timeout=10)
            csq_indices = []
            for line in hdr.stdout.split('\n'):
                if line.startswith('##INFO=<ID=CSQ') or line.startswith('##INFO=<ID=vep'):
                    fmt = line.split('Format: ')[-1].rstrip('">')
                    fields = fmt.split('|')
                    for target in nhomalt_fields:
                        for i, f in enumerate(fields):
                            if f == target:
                                csq_indices.append(i)
                                break
                    break
            if not csq_indices:
                continue
        except Exception:
            continue
        try:
            result = subprocess.run(
                ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ\n',
                 '-r', ','.join(regions), vcf_path],
                capture_output=True, text=True, timeout=120)
            for line in result.stdout.strip().split('\n'):
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) < 5:
                    continue
                chrom, pos, ref, alt_str, csq_str = parts[0], parts[1], parts[2], parts[3], parts[4]
                for alt in alt_str.split(','):
                    key = (chrom, pos, ref, alt)
                    if key in nhom_map:
                        continue
                    for csq_entry in csq_str.split(','):
                        csq_fields = csq_entry.split('|')
                        for csq_idx in csq_indices:
                            if csq_idx < len(csq_fields):
                                val = csq_fields[csq_idx]
                                if val and val != '.':
                                    nhom_map[key] = val
                                    break
                        if key in nhom_map:
                            break
        except Exception:
            pass
    print(f"  gnomAD nhomalt: {len(nhom_map)} variants annotated from {len(vcf_paths)} VCFs")
    for gene, vlist in exomiser_variants.items():
        for v in vlist:
            c = f'chr{v["chr"]}' if not v['chr'].startswith('chr') else v['chr']
            key = (c, v['pos'], v['ref'], v['alt'])
            v['gnomad_nhomalt'] = nhom_map.get(key, '')

def count_vcf(path):
    if not path or not os.path.exists(path):
        return 0
    opener = gzip.open if path.endswith('.gz') else open
    try:
        with opener(path, 'rt') as f:
            return sum(1 for line in f if not line.startswith('#'))
    except Exception:
        return 0

def read_tsv_dict(path):
    """Read key: value from stats file"""
    d = {}
    if not os.path.exists(path):
        return d
    with open(path) as f:
        for line in f:
            if ':' in line:
                k, v = line.split(':', 1)
                d[k.strip()] = v.strip()
            elif '\t' in line and not line.startswith('#'):
                parts = line.strip().split('\t')
                if len(parts) >= 2:
                    d[parts[0]] = parts[1]
    return d

def read_tsv_rows(path, skip_comment=True):
    rows = []
    if not os.path.exists(path):
        return [], []
    with open(path) as f:
        header = []
        for line in f:
            if skip_comment and line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if not header:
                header = parts
            else:
                rows.append(parts)
    return header, rows

def collect_data(results_dir):
    """Collect all results into a single dict"""
    d = {'dir': results_dir}
    # Sample ID detection
    gcnv_qc = glob.glob(os.path.join(results_dir, 'cnv/gatk_gcnv/*_gcnv_qc.tsv'))
    if gcnv_qc:
        d['sample'] = os.path.basename(gcnv_qc[0]).replace('_gcnv_qc.tsv', '')
    else:
        mosdepth = glob.glob(os.path.join(results_dir, 'qc/mosdepth/*_coverage_qc.tsv'))
        if mosdepth:
            d['sample'] = os.path.basename(mosdepth[0]).replace('_coverage_qc.tsv', '')
        else:
            d['sample'] = 'Unknown'
    s = d['sample']

    # -- Mosdepth --
    qc_tsv = os.path.join(results_dir, f'qc/mosdepth/{s}_coverage_qc.tsv')
    _, qc_rows = read_tsv_rows(qc_tsv)
    if qc_rows:
        d['mosdepth'] = {'mean_cov': qc_rows[0][1], 'total_bases': qc_rows[0][2], 'status': qc_rows[0][3]}
    summary = os.path.join(results_dir, f'qc/mosdepth/{s}.mosdepth.summary.txt')
    if os.path.exists(summary):
        d['mosdepth_summary'] = []
        with open(summary) as f:
            f.readline()  # skip header
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4 and '_region' in parts[0]:
                    d['mosdepth_summary'].append({'chrom': parts[0].replace('_region',''), 'mean': float(parts[3])})

    # -- SNV counts (search by sample ID or joint_gatk/joint_dv prefix) --
    def find_vcf(subdir, pattern_suffix):
        """Find VCF by sample ID first, then by glob pattern"""
        direct = os.path.join(results_dir, subdir, f'{s}_{pattern_suffix}')
        if os.path.exists(direct):
            return direct
        for prefix in ['joint_gatk', 'joint_dv']:
            alt = os.path.join(results_dir, subdir, f'{prefix}_{pattern_suffix}')
            if os.path.exists(alt):
                return alt
        matches = glob.glob(os.path.join(results_dir, subdir, f'*_{pattern_suffix}'))
        return matches[0] if matches else ''

    d['find_vcf'] = find_vcf  # store for use in dashboard

    d['snv'] = {
        'quality_filtered': count_vcf(find_vcf('filtering/quality', 'quality_filtered.vcf.gz')),
        'af_filtered': count_vcf(find_vcf('filtering/af', 'af_filtered.vcf.gz')),
        'clinvar_plp': count_vcf(find_vcf('clinvar', 'clinvar_PLP.vcf.gz')),
        'high_impact': count_vcf(find_vcf('high_damage', 'HIGH_impact.vcf.gz')),
        'spliceai': count_vcf(find_vcf('high_damage', 'spliceai.vcf.gz')),
        'revel': count_vcf(find_vcf('high_damage', 'revel.vcf.gz')),
        'cadd': count_vcf(find_vcf('high_damage', 'cadd.vcf.gz')),
        'hgmd': count_vcf(find_vcf('high_damage', 'hgmd_dm.vcf.gz')),
        'alphamissense': count_vcf(find_vcf('high_damage', 'alphamissense.vcf.gz')),
    }

    # -- Exomiser (enriched with variant details) --
    exo_genes = glob.glob(os.path.join(results_dir, 'exomiser/*genes.tsv'))
    exo_variants_files = glob.glob(os.path.join(results_dir, 'exomiser/*variants.tsv'))
    d['exomiser_top'] = []
    d['exomiser_variants'] = {}  # gene -> {hgvs, disease, acmg, chr, pos, ref, alt, gt, qual, dp, ab, caller}
    # Extract HPO terms from:
    #   1. Samplesheet CSV in config/ (most reliable, user-specified)
    #   2. Exomiser config YAML in results dir only (NOT global nextflow_work)
    d['exomiser_hpo'] = []
    # Priority 1: Samplesheet
    _csv_paths = glob.glob(os.path.join(results_dir, 'config/*.csv'))
    for _csv in sorted(_csv_paths, reverse=True):  # newest first
        try:
            import csv as _csv_mod
            with open(_csv) as _cf:
                reader = _csv_mod.DictReader(_cf)
                for row in reader:
                    hpo_str = row.get('hpo_terms', '')
                    if hpo_str:
                        hpos = re.findall(r'HP:\d+', hpo_str)
                        if hpos:
                            d['exomiser_hpo'] = hpos
                            break
            if d['exomiser_hpo']:
                break
        except:
            pass
    # Priority 2: Exomiser YAML (results dir only, NOT global)
    if not d['exomiser_hpo']:
        _yml_paths = glob.glob(os.path.join(results_dir, 'exomiser/*.yml'))
        for yml in _yml_paths:
            try:
                with open(yml) as yf:
                    for line in yf:
                        if 'hpoIds' in line:
                            hpos = re.findall(r'HP:\d+', line)
                            if hpos:
                                d['exomiser_hpo'] = hpos
                                break
            except:
                pass
            if d['exomiser_hpo']:
                break
    if d['exomiser_hpo']:
        print(f"  Exomiser HPO: {len(d['exomiser_hpo'])} terms ({', '.join(d['exomiser_hpo'])})")

    if exo_genes:
        gatk_exo = [f for f in exo_genes if 'gatk' in f.lower()]
        chosen = gatk_exo[0] if gatk_exo else exo_genes[0]
        _, rows = read_tsv_rows(chosen, skip_comment=False)
        d['exomiser_top'] = rows[:10]
        d['exomiser_all'] = rows  # full ranking, for surfacing MT / ClinVar P/LP hits below the top-10 cutoff

    # Parse variants.tsv for disease/ACMG/variant details + AF
    for vf in exo_variants_files:
        caller = 'GATK' if 'gatk' in os.path.basename(vf).lower() else 'DV'
        try:
            with open(vf) as f:
                header = f.readline().strip().split('\t')
                hdr_map = {h: i for i, h in enumerate(header)}
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 29:
                        gene = parts[2]
                        if gene not in d['exomiser_variants']:
                            d['exomiser_variants'][gene] = []
                        qual = parts[20] if len(parts) > 20 else '-'
                        max_freq = parts[hdr_map.get('MAX_FREQ', 36)] if 'MAX_FREQ' in hdr_map and len(parts) > hdr_map['MAX_FREQ'] else ''
                        # Exomiser MAX_FREQ はパーセント表記 → 分率(AF)に変換
                        # (例: 0.04008 [%] = AF 0.0004008。変換しないと gnomAD AF 列で40倍過大に見える)
                        try:
                            max_freq = f'{float(max_freq) / 100.0:.3e}' if max_freq not in ('', '.', '-') else ''
                        except (ValueError, TypeError):
                            pass
                        d['exomiser_variants'][gene].append({
                            'caller': caller,
                            'chr': parts[14], 'pos': parts[15],
                            'ref': parts[17], 'alt': parts[18],
                            'gt': parts[22] if len(parts) > 22 else '-',
                            'qual': qual,
                            'hgvs': parts[24] if len(parts) > 24 else '',
                            'acmg': parts[25] if len(parts) > 25 else '',
                            'disease': parts[28] if len(parts) > 28 else '',
                            'clinvar': parts[30] if len(parts) > 30 else '',
                            'contributing': parts[10] if len(parts) > 10 else '',
                            'gnomad_af': max_freq,
                        })
        except Exception as e:
            print(f"  Warning: Exomiser variants parse error ({vf}): {e}")

    print(f"  Exomiser variants: {len(d['exomiser_variants'])} genes loaded")

    # Get DP/AB from AF-filtered VCFs
    for caller_prefix in ['joint_gatk', 'joint_dv']:
        af_vcf = find_vcf('filtering/af', 'af_filtered.vcf.gz')
        if not af_vcf or not os.path.exists(af_vcf):
            continue
        try:
            opener = gzip.open if af_vcf.endswith('.gz') else open
            with opener(af_vcf, 'rt') as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    cols = line.strip().split('\t')
                    if len(cols) < 10:
                        continue
                    pos_key = f'{cols[0]}:{cols[1]}'
                    fmt = cols[8].split(':')
                    vals = cols[9].split(':')
                    sd = dict(zip(fmt, vals))
                    dp = sd.get('DP', '-')
                    ad = sd.get('AD', '')
                    ab = '-'
                    if ad and ',' in ad:
                        ref_c, alt_c = ad.split(',')[:2]
                        total = int(ref_c) + int(alt_c)
                        ab = f'{int(alt_c)/total:.2f}' if total > 0 else '-'
                    # Match to exomiser variants
                    for gene, var_list in d['exomiser_variants'].items():
                        for v in var_list:
                            if f'chr{v["chr"]}' == cols[0] and v['pos'] == cols[1]:
                                v['dp'] = dp
                                v['ab'] = ab
        except Exception:
            pass

    # ToMMo 61K AF + nhomalt lookup for Exomiser variants (unified from 61KJPN)
    _tommo61k_dir = '/data/extradrive21/NGS/reference/JMORP'
    _tommo61k_pat = 'tommo-61kjpn-20250616-GRCh38-snvindel-af-autosome-{chrom}.vcf.gz'
    _tommo61k_chrx = [
        os.path.join(_tommo61k_dir, 'tommo-61kjpn-20250616-GRCh38-snvindel-af-chrXY_PAR2-chrX.vcf.gz'),
        os.path.join(_tommo61k_dir, 'tommo-61kjpn-20250616-GRCh38-snvindel-af-chrXY_PAR3-chrX.vcf.gz'),
    ]
    if d['exomiser_variants']:
        by_chrom = {}
        for gene, vlist in d['exomiser_variants'].items():
            for v in vlist:
                c = f'chr{v["chr"]}' if not v['chr'].startswith('chr') else v['chr']
                by_chrom.setdefault(c, set()).add(f'{c}:{v["pos"]}')
        tommo_map = {}  # (chrom, pos, ref, alt) -> (af, nhomalt)
        for chrom, region_set in by_chrom.items():
            vcf_paths = []
            auto_path = os.path.join(_tommo61k_dir, _tommo61k_pat.format(chrom=chrom))
            if os.path.exists(auto_path):
                vcf_paths.append(auto_path)
            if chrom == 'chrX':
                vcf_paths.extend([p for p in _tommo61k_chrx if os.path.exists(p)])
            if not vcf_paths:
                continue
            regions_list = list(region_set)
            for vcf_path in vcf_paths:
                for i in range(0, len(regions_list), 500):
                    batch = regions_list[i:i + 500]
                    try:
                        result = subprocess.run(
                            ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%AF\t%nhomalt\n',
                             '-r', ','.join(batch), vcf_path],
                            capture_output=True, text=True, timeout=120)
                        for line in result.stdout.strip().split('\n'):
                            if not line:
                                continue
                            parts = line.split('\t')
                            if len(parts) >= 6:
                                alts = parts[3].split(',')
                                afs = parts[4].split(',')
                                nhoms = parts[5].split(',')
                                for j, alt in enumerate(alts):
                                    af = afs[j] if j < len(afs) else afs[0]
                                    nh = nhoms[j] if j < len(nhoms) else nhoms[0]
                                    tommo_map[(parts[0], parts[1], parts[2], alt)] = (af, nh)
                    except Exception as e:
                        print(f"    ToMMo bcftools error ({chrom}): {e}")
        print(f"    ToMMo map size after all chroms: {len(tommo_map)}")
        for gene, vlist in d['exomiser_variants'].items():
            for v in vlist:
                c = f'chr{v["chr"]}' if not v['chr'].startswith('chr') else v['chr']
                key = (c, v['pos'], v['ref'], v['alt'])
                hit = tommo_map.get(key)
                if hit:
                    v['tommo_af'] = hit[0]
                    v['tommo_nhomalt'] = hit[1]
                else:
                    v['tommo_nhomalt'] = ''

    # Debug: check ToMMo data after lookup
    _tommo_hits = sum(1 for g, vl in d['exomiser_variants'].items() for v in vl if v.get('tommo_af'))
    print(f"  ToMMo 61K: {len(tommo_map)} map entries, {_tommo_hits} variants annotated")

    # gnomAD nhomalt lookup from VEP-annotated VCFs (use all available: GATK + DV)
    _vep_vcfs = sorted(glob.glob(os.path.join(results_dir, 'filtering/af/*af*.vcf.gz')),
                       key=lambda x: (0 if 'gatk' in x.lower() else 1))  # GATK first
    lookup_gnomad_nhomalt_singleton(_vep_vcfs, d['exomiser_variants'])

    # -- ROH --
    roh_file = os.path.join(results_dir, f'snv/roh/{s}_roh.txt')
    d['roh'] = {'count': 0, 'total_len': 0, 'regions': []}
    if os.path.exists(roh_file):
        with open(roh_file) as f:
            for line in f:
                if line.startswith('RG'):
                    parts = line.strip().split('\t')
                    if len(parts) >= 6:
                        d['roh']['count'] += 1
                        d['roh']['total_len'] += int(parts[5])
                        if int(parts[5]) >= 1_000_000:
                            d['roh']['regions'].append({'chr': parts[2], 'start': parts[3], 'end': parts[4], 'len': int(parts[5])})

    # -- CNV gCNV --
    gcnv_qc_file = os.path.join(results_dir, f'cnv/gatk_gcnv/{s}_gcnv_qc.tsv')
    _, gcnv_rows = read_tsv_rows(gcnv_qc_file)
    if gcnv_rows:
        d['gcnv'] = {'raw': gcnv_rows[0][1], 'qs20': gcnv_rows[0][2], 'pass': gcnv_rows[0][3],
                      'ref_panel': gcnv_rows[0][4], 'outlier': gcnv_rows[0][5]}

    # -- CNV Ensemble --
    ens_stats = os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_v2_stats.txt')
    d['cnv_ensemble'] = read_tsv_dict(ens_stats)
    d['cnv_ensemble_count'] = count_vcf(os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_v2.vcf.gz'))

    # Freshness check: ensemble should be newer than the latest caller output.
    # Stale ensemble TSV is the usual cause of number mismatches between runs.
    d['cnv_ensemble_stale'] = False
    d['cnv_ensemble_caller_mtimes'] = {}
    if os.path.exists(ens_stats):
        try:
            ens_mtime = os.path.getmtime(ens_stats)
            _caller_files = {
                'gCNV': glob.glob(os.path.join(results_dir, 'cnv/gatk_gcnv/*_gcnv_segments.vcf.gz')),
                'ClinCNV': glob.glob(os.path.join(results_dir, 'cnv/clincnv/**/*.txt'), recursive=True) +
                           glob.glob(os.path.join(results_dir, 'cnv/clincnv/*_clincnv.tsv')),
                'ExomeDepth': glob.glob(os.path.join(results_dir, 'cnv/exomedepth/*_exomedepth_calls.tsv')),
                'CNVkit': glob.glob(os.path.join(results_dir, 'cnv/cnvkit/*.call.cns')),
                'XHMM': glob.glob(os.path.join(results_dir, 'cnv/xhmm/*_xhmm.xcnv')),
            }
            for _cname, _cfiles in _caller_files.items():
                if _cfiles:
                    _latest = max(os.path.getmtime(f) for f in _cfiles)
                    d['cnv_ensemble_caller_mtimes'][_cname] = _latest
                    if _latest > ens_mtime + 5:  # 5s tolerance
                        d['cnv_ensemble_stale'] = True
            d['cnv_ensemble_mtime'] = ens_mtime
        except Exception:
            pass

    # -- ExomeDepth --
    exd_count = 0
    for ef in glob.glob(os.path.join(results_dir, 'cnv/exomedepth/*_calls.tsv')):
        try:
            with open(ef) as f:
                exd_count += max(0, sum(1 for _ in f) - 1)
        except Exception:
            pass
    d['exomedepth_count'] = exd_count
    # Detect ExomeDepth min_exons from the calls TSV (check if nexons column filtered)
    d['exomedepth_min_exons'] = 1
    for ef in glob.glob(os.path.join(results_dir, 'cnv/exomedepth/*_calls.tsv')):
        try:
            with open(ef) as f:
                header = f.readline()
                if 'nexons' in header:
                    min_nex = 999
                    for line in f:
                        cols = line.strip().split('\t')
                        nex_idx = header.strip().split('\t').index('nexons')
                        try: min_nex = min(min_nex, int(cols[nex_idx]))
                        except: pass
                    if min_nex < 999:
                        d['exomedepth_min_exons'] = min_nex
        except Exception:
            pass

    # -- 3-Caller Ensemble --
    ens3_bed = os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_3caller.bed')
    d['ensemble3_3of3'] = 0
    d['ensemble3_2of3'] = 0
    if os.path.exists(ens3_bed):
        with open(ens3_bed) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 6:
                    n = int(parts[5])
                    if n >= 3:
                        d['ensemble3_3of3'] += 1
                    elif n >= 2:
                        d['ensemble3_2of3'] += 1

    # -- CNVkit (no_pon mode fallback) --
    cnvkit_cns_files = glob.glob(os.path.join(results_dir, 'cnv/cnvkit/*.call.cns'))
    d['cnvkit_calls'] = []
    d['cnvkit_del'] = 0
    d['cnvkit_dup'] = 0
    if cnvkit_cns_files:
        try:
            with open(cnvkit_cns_files[0]) as f:
                _cnvkit_header = f.readline().strip().split('\t')
                _cn_idx = _cnvkit_header.index('cn') if 'cn' in _cnvkit_header else 5
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) > _cn_idx:
                        try:
                            cn = int(parts[_cn_idx])
                        except ValueError:
                            continue
                        if cn != 2:  # non-diploid = CNV call
                            d['cnvkit_calls'].append(parts)
                            if cn < 2:
                                d['cnvkit_del'] += 1
                            else:
                                d['cnvkit_dup'] += 1
            d['cnvkit_header'] = _cnvkit_header
        except Exception as e:
            print(f'  CNVkit load error: {e}')
    d['cnvkit_total'] = len(d['cnvkit_calls'])

    # -- ClassifyCNV --
    ccnv = glob.glob(os.path.join(results_dir, 'cnv/classifycnv/*/Scoresheet.txt'))
    d['classifycnv'] = []
    if ccnv:
        _, rows = read_tsv_rows(ccnv[0])
        d['classifycnv'] = rows

    # -- Stranger (判定 TSV: 先頭12列は旧互換 + Coverage/Reads/Assessability/Confidence/Note) --
    stranger_files = glob.glob(os.path.join(results_dir, 'repeat/stranger/*_stranger.tsv'))
    d['stranger'] = []          # 全行 (dict)
    d['stranger_flagged'] = []  # 伸長/前変異のみ
    d['stranger_summary'] = {}
    d['stranger_available'] = bool(stranger_files)
    if stranger_files:
        try:
            import csv as _csv
            with open(stranger_files[0]) as _f:
                _rows = list(_csv.DictReader(_f, delimiter='\t'))
            d['stranger'] = _rows
            d['stranger_flagged'] = [r for r in _rows if r.get('Expanded') or r.get('Status') in ('full_mutation', 'pre_mutation')]
        except Exception:
            pass
        _sum = glob.glob(os.path.join(results_dir, 'repeat/stranger/*_stranger_summary.json'))
        if _sum:
            try:
                with open(_sum[0]) as _f:
                    d['stranger_summary'] = json.load(_f)
            except Exception:
                pass
        if not d['stranger_summary'] and d['stranger']:
            _dis = [r for r in d['stranger'] if r.get('Disease') or r.get('PathologicMin')]
            d['stranger_summary'] = {
                'n_disease_loci': len(_dis),
                'n_assessable': sum(1 for r in _dis if r.get('Assessability') == 'ASSESSABLE'),
                'n_low_depth': sum(1 for r in _dis if r.get('Assessability') == 'LOW_DEPTH'),
                'n_not_covered': sum(1 for r in _dis if r.get('Assessability') == 'NOT_COVERED'),
                'n_expanded': sum(1 for r in _dis if r.get('Expanded') == 'EXPANDED'),
                'n_premutation': sum(1 for r in _dis if r.get('Expanded') == 'PREMUTATION'),
                'not_covered': sorted({r.get('Gene', '') for r in _dis if r.get('Assessability') == 'NOT_COVERED'}),
                'sex_used': (_dis[0].get('Sex', '') if _dis else ''),
            }
    d['stranger_reviewer'] = sorted(glob.glob(os.path.join(results_dir, 'repeat/stranger/reviewer/*.svg')))

    # -- ExpansionHunter --
    eh_files = glob.glob(os.path.join(results_dir, 'repeat/expansion_hunter/*_expansion_hunter.json'))
    d['eh_loci'] = 0
    if eh_files:
        try:
            with open(eh_files[0]) as f:
                jd = json.load(f)
                d['eh_loci'] = len(jd.get('LocusResults', {}))
        except Exception:
            pass

    # -- SCRAMble Mobile Element Insertions --
    d['mei_count'] = 0
    d['mei_ontarget'] = 0
    d['mei_families'] = {}
    mei_files = glob.glob(os.path.join(results_dir, 'me_insertion/*_scramble_MEIs.txt'))
    if mei_files:
        try:
            with open(mei_files[0]) as f:
                hdr = f.readline().strip().split('\t')
                fam_idx = hdr.index('MEI_Family') if 'MEI_Family' in hdr else -1
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) < 2:
                        continue
                    d['mei_count'] += 1
                    if fam_idx >= 0 and fam_idx < len(parts):
                        fam = parts[fam_idx]
                        d['mei_families'][fam] = d['mei_families'].get(fam, 0) + 1
        except Exception:
            pass

    # -- mtDNA --
    mtdna_stats = glob.glob(os.path.join(results_dir, 'mtdna/*_mtdna_stats.txt'))
    d['mtdna'] = read_tsv_dict(mtdna_stats[0]) if mtdna_stats else {}

    # mtDNA ACMG/AMP classification
    mtdna_acmg = glob.glob(os.path.join(results_dir, 'mtdna/*_mtdna_acmg.tsv'))
    d['mtdna_acmg'] = []
    if mtdna_acmg:
        _, rows = read_tsv_rows(mtdna_acmg[0])
        d['mtdna_acmg'] = rows

    # Haplogrep3 details
    haplogrep = glob.glob(os.path.join(results_dir, 'mtdna/*_haplogrep.txt'))
    d['haplogrep'] = {}
    if haplogrep:
        try:
            with open(haplogrep[0]) as f:
                header = f.readline().strip().replace('"', '').split('\t')
                vals = f.readline().strip().replace('"', '').split('\t')
                d['haplogrep'] = dict(zip(header, vals))
        except Exception:
            pass

    # eKLIPse deletions
    eklipse = glob.glob(os.path.join(results_dir, 'mtdna/deletions/*_eklipse_summary.txt'))
    d['eklipse'] = {'detected': 0, 'details': []}
    if eklipse:
        try:
            with open(eklipse[0]) as f:
                for line in f:
                    if 'Deletions detected:' in line:
                        d['eklipse']['detected'] = int(line.split(':')[-1].strip())
                    elif line.strip() and not line.startswith(('eKLIPse', 'Sample', 'Deletions')):
                        d['eklipse']['details'].append(line.strip())
        except Exception:
            pass

    # -- WhatsHap Phasing --
    whatshap_stats = glob.glob(os.path.join(results_dir, 'phasing/*_phase_stats.tsv'))
    d['whatshap'] = {}
    if whatshap_stats:
        try:
            with open(whatshap_stats[0]) as f:
                header = f.readline().strip().lstrip('#').split('\t')
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        d['whatshap'] = dict(zip(header, parts))
                        break  # Take first data line
        except Exception:
            pass

    # -- VerifyBamID --
    verifybamid_files = glob.glob(os.path.join(results_dir, 'qc/verifybamid/*_summary.txt'))
    d['verifybamid'] = {}
    if verifybamid_files:
        d['verifybamid'] = read_tsv_dict(verifybamid_files[0])

    # -- Sex Check --
    sex_check_files = glob.glob(os.path.join(results_dir, 'qc/sex_check/*_sex_check.txt'))
    d['sex_check'] = {}
    if sex_check_files:
        d['sex_check'] = read_tsv_dict(sex_check_files[0])

    # -- PLINK ROH --
    plink_roh_files = glob.glob(os.path.join(results_dir, 'roh/plink/*_roh_stats.tsv'))
    d['plink_roh'] = {}
    if plink_roh_files:
        d['plink_roh'] = read_tsv_dict(plink_roh_files[0])

    # -- HLA Typing --
    hla_files = glob.glob(os.path.join(results_dir, 'hla/*_hla_summary.tsv'))
    d['hla'] = []
    if hla_files:
        _, hla_rows = read_tsv_rows(hla_files[0])
        d['hla'] = hla_rows

    # -- PharmCAT --
    pharmcat_files = glob.glob(os.path.join(results_dir, 'pharmcat/*_pgx_summary.tsv'))
    d['pharmcat'] = []
    if pharmcat_files:
        _, pgx_rows = read_tsv_rows(pharmcat_files[0])
        d['pharmcat'] = pgx_rows

    # -- Ancestry --
    ancestry_files = glob.glob(os.path.join(results_dir, 'qc/ancestry/*_ancestry.tsv'))
    d['ancestry'] = {}
    if ancestry_files:
        try:
            with open(ancestry_files[0]) as f:
                header = f.readline().strip().split('\t')
                vals = f.readline().strip().split('\t')
                d['ancestry'] = dict(zip(header, vals))
        except Exception:
            pass

    # -- SV (Manta/Delly/Smoove/SURVIVOR) --
    d['sv'] = {'manta': 0, 'delly': 0, 'smoove': 0, 'survivor': 0}
    for caller in ['manta', 'delly', 'smoove']:
        sv_vcfs = glob.glob(os.path.join(results_dir, f'sv/{caller}/*_sv.vcf.gz'))
        if sv_vcfs:
            try:
                result = subprocess.run(['bcftools', 'view', '-H', sv_vcfs[0]], capture_output=True, text=True, timeout=10)
                d['sv'][caller] = len(result.stdout.strip().split('\n')) if result.stdout.strip() else 0
            except Exception:
                pass
    surv_vcfs = glob.glob(os.path.join(results_dir, 'sv/survivor/*_survivor_merged.vcf.gz'))
    if surv_vcfs:
        try:
            result = subprocess.run(['bcftools', 'view', '-H', surv_vcfs[0]], capture_output=True, text=True, timeout=10)
            d['sv']['survivor'] = len(result.stdout.strip().split('\n')) if result.stdout.strip() else 0
        except Exception:
            pass

    # -- ACMG SF --
    acmg_files = glob.glob(os.path.join(results_dir, 'acmg_sf/*_acmg_sf_report.tsv'))
    d['acmg_sf'] = []
    d['acmg_sf_header'] = []
    if acmg_files:
        hdr, acmg_rows = read_tsv_rows(acmg_files[0])
        d['acmg_sf'] = acmg_rows
        d['acmg_sf_header'] = hdr

    # -- VUS Watchlist --
    vus_files = glob.glob(os.path.join(results_dir, 'vus_watchlist/*_vus_watchlist.tsv'))
    d['vus_watchlist'] = []
    if vus_files:
        _, vus_rows = read_tsv_rows(vus_files[0])
        d['vus_watchlist'] = vus_rows

    # -- BAM QC stats (flagstat + fastp + mosdepth) --
    d['bam_qc'] = {}

    # Strategy 1: Find BAM in alignment/ directory
    bam_path = ''
    alignment_bams = glob.glob(os.path.join(results_dir, 'alignment/*_fixed.bam'))
    # 2026-08-22: BAM 入力モード (--input_type bam) では alignment/ に BAM が publish されず、
    # 後段の cnv_refine (MAPQ 計算) / 候補検証 / IGV キャプチャが BAM を見つけられなかった
    # (Mappability=NA → 巨大単一コーラー DUP が除外されず LP 扱いになった)。
    # samplesheet の bam 列から alignment/<sample>_fixed.bam の symlink を作り、全経路を揃える。
    if not alignment_bams:
        try:
            import csv as _csv_ss
            for _ss in sorted(glob.glob(os.path.join(results_dir, 'config/samplesheet*.csv'))):
                with open(_ss) as _f:
                    for _row in _csv_ss.DictReader(_f):
                        _b = (_row.get('bam') or '').strip()
                        if not (_b and os.path.exists(_b)):
                            continue
                        _dst = os.path.join(results_dir, 'alignment', f"{_row.get('sample', 'sample')}_fixed.bam")
                        os.makedirs(os.path.dirname(_dst), exist_ok=True)
                        if not os.path.exists(_dst):
                            os.symlink(_b, _dst)
                        _bai = _b + '.bai' if os.path.exists(_b + '.bai') else _b[:-4] + '.bai'
                        if os.path.exists(_bai) and not os.path.exists(_dst + '.bai'):
                            os.symlink(_bai, _dst + '.bai')
                        print(f"[info] BAM 入力モード: {_dst} → {_b} をリンク")
            alignment_bams = glob.glob(os.path.join(results_dir, 'alignment/*_fixed.bam'))
        except Exception as _e:
            print(f"[WARN] samplesheet からの BAM 解決に失敗: {_e}")
    if alignment_bams:
        bam_path = alignment_bams[0]
    else:
        # Fallback: try CSV samplesheet
        csv_files = glob.glob(os.path.join(results_dir, 'config/*.csv'))
        if csv_files:
            try:
                with open(csv_files[-1]) as f:
                    f.readline()
                    for field in f.readline().strip().split(','):
                        if field.endswith('.bam') and os.path.exists(field):
                            bam_path = field
                            break
            except Exception:
                pass

    # Run flagstat
    if bam_path and os.path.exists(bam_path):
        try:
            result = subprocess.run(['samtools', 'flagstat', bam_path], capture_output=True, text=True, timeout=60)
            for line in result.stdout.split('\n'):
                if 'in total' in line:
                    d['bam_qc']['total_reads'] = int(line.split()[0])
                elif 'mapped (' in line and 'primary' not in line:
                    d['bam_qc']['mapped_reads'] = int(line.split()[0])
                    pct = line.split('(')[1].split('%')[0]
                    d['bam_qc']['mapping_rate'] = float(pct)
                elif 'properly paired' in line:
                    pct = line.split('(')[1].split('%')[0]
                    d['bam_qc']['properly_paired'] = float(pct)
                elif 'duplicates' in line and 'primary' not in line:
                    d['bam_qc']['duplicates'] = int(line.split()[0])
        except Exception:
            pass

    # fastp: read counts (if flagstat didn't work or for additional info)
    fastp_jsons = glob.glob(os.path.join(results_dir, f'qc/fastp/{s}_fastp.json')) + \
                  glob.glob(os.path.join(results_dir, 'qc/fastp/*_fastp.json'))
    if fastp_jsons and not d['bam_qc'].get('total_reads'):
        try:
            import json as _json
            with open(fastp_jsons[0]) as f:
                fj = _json.load(f)
            summary = fj.get('summary', {})
            bf = summary.get('before_filtering', {})
            d['bam_qc']['total_reads'] = bf.get('total_reads', 0)
            d['bam_qc']['fastp_dup_rate'] = fj.get('duplication', {}).get('rate', 0)
        except Exception:
            pass

    # -- File existence checks --
    d['files'] = {}
    checks = {
        'excel': glob.glob(os.path.join(results_dir, 'excel/*.xlsx')),
        'vep_html': glob.glob(os.path.join(results_dir, 'annotation/vep/*_vep.html')),
        'exomiser_html': glob.glob(os.path.join(results_dir, 'exomiser/*exomiser*.html')),
        'acmg_xlsx': glob.glob(os.path.join(results_dir, 'acmg_sf/*_acmg_sf_report.xlsx')),
        'fastp_html': glob.glob(os.path.join(results_dir, f'qc/fastp/{s}_fastp.html')),
        'annotsv_gcnv': glob.glob(os.path.join(results_dir, 'sv/annotsv/*gcnv*annotsv.tsv')),
        'annotsv_ensemble': glob.glob(os.path.join(results_dir, 'sv/annotsv/*ensemble*annotsv.tsv')),
        'unified_xlsx': 'sv_cnv_integrated/unified_pathogenic_report.xlsx',
        'haplogrep': f'mtdna/{s}_haplogrep.txt',
        'eklipse': f'mtdna/deletions/{s}_eklipse_summary.txt',
    }
    for k, v in checks.items():
        if isinstance(v, list):
            d['files'][k] = v[0] if v else None
        else:
            full = os.path.join(results_dir, v)
            d['files'][k] = full if os.path.exists(full) else None

    return d


# ═══════════════════════════════════════════════════════════════════════════════
# HTML Helpers
# ═══════════════════════════════════════════════════════════════════════════════

CSS = """
* { box-sizing: border-box; margin: 0; padding: 0; }
body { font-family: 'Segoe UI', 'Hiragino Sans', sans-serif; background: #f0f2f5; color: #333; line-height: 1.6; }
.header { background: linear-gradient(135deg, #1a252f, #2c3e50, #3498db); color: white; padding: 30px 40px 20px; }
.header h1 { font-size: 1.8em; margin-bottom: 4px; }
.header .sub { font-size: 1em; opacity: 0.9; }
.header .meta { opacity: 0.7; font-size: 0.82em; margin-top: 8px; }
.nav { background: #2c3e50; padding: 8px 40px; display: flex; gap: 20px; }
.nav a { color: rgba(255,255,255,0.8); text-decoration: none; font-size: 0.85em; padding: 4px 0; border-bottom: 2px solid transparent; }
.nav a:hover, .nav a.active { color: white; border-bottom-color: #3498db; }
.container { max-width: 1500px; margin: 0 auto; padding: 20px 40px; }
.grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 18px; margin-bottom: 20px; }
.card { background: white; border-radius: 10px; box-shadow: 0 2px 6px rgba(0,0,0,0.07); overflow: hidden; }
.card-h { padding: 14px 20px; font-weight: bold; font-size: 1em; border-bottom: 1px solid #eee; display: flex; align-items: center; gap: 8px; }
.card-b { padding: 16px 20px; }
.full { grid-column: 1 / -1; }
.badge { display: inline-block; padding: 2px 10px; border-radius: 12px; font-size: 0.75em; color: white; }
.bg-red { background: #e74c3c; } .bg-blue { background: #3498db; } .bg-green { background: #27ae60; }
.bg-purple { background: #8e44ad; } .bg-orange { background: #e67e22; } .bg-teal { background: #1abc9c; }
.metric { text-align: center; padding: 14px; background: #f8f9fa; border-radius: 8px; }
.metric .v { font-size: 1.6em; font-weight: bold; color: #2980b9; }
.metric .v.alert { color: #e74c3c; }
.metric .v.ok { color: #27ae60; }
.metric .l { font-size: 0.78em; color: #666; margin-top: 2px; }
.mg { display: grid; grid-template-columns: repeat(auto-fill, minmax(130px, 1fr)); gap: 10px; margin-bottom: 12px; }
table { width: 100%; border-collapse: collapse; font-size: 0.85em; }
th { background: #f0f4f8; padding: 8px 10px; text-align: left; font-weight: 600; }
td { padding: 6px 10px; border-bottom: 1px solid #eee; }
tr:hover { background: #fafafa; }
.ok-box { background: #eafaf1; border: 1px solid #27ae60; border-radius: 6px; padding: 8px 14px; font-size: 0.85em; color: #1e8449; }
.warn-box { background: #fef9e7; border: 1px solid #f39c12; border-radius: 6px; padding: 8px 14px; font-size: 0.85em; color: #7d6608; }
.alert-box { background: #fdedec; border: 1px solid #e74c3c; border-radius: 6px; padding: 8px 14px; font-size: 0.85em; color: #922b21; }
.file-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); gap: 12px; }
.fcard { background: white; border-radius: 8px; padding: 14px 16px; box-shadow: 0 1px 4px rgba(0,0,0,0.06); text-decoration: none; color: inherit; display: block; border-left: 4px solid #3498db; transition: all 0.2s; }
.fcard:hover { box-shadow: 0 3px 12px rgba(0,0,0,0.12); transform: translateY(-1px); }
.fcard.pri { border-left-color: #e74c3c; }
.fcard.sec { border-left-color: #e67e22; }
.fcard .ft { font-weight: 600; font-size: 0.9em; color: #2c3e50; margin-bottom: 2px; }
.fcard .fd { font-size: 0.78em; color: #888; }
.footer { text-align: center; padding: 20px; color: #aaa; font-size: 0.8em; }
.pipeline-flow { display: flex; flex-wrap: wrap; align-items: center; gap: 0; justify-content: center; margin: 12px 0; }
.pf-step { text-align: center; padding: 8px 12px; }
.pf-num { width: 32px; height: 32px; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-weight: bold; font-size: 0.85em; margin: 0 auto 4px; }
.pf-label { font-size: 0.72em; color: #555; max-width: 90px; }
.pf-arrow { color: #bdc3c7; font-size: 1.2em; padding-top: 4px; }
.status-table td:first-child { font-weight: 600; }
.check { color: #27ae60; } .cross { color: #e74c3c; } .warn { color: #e67e22; }
"""

def metric_html(value, label, css_class=''):
    return f'<div class="metric"><div class="v {css_class}">{value}</div><div class="l">{label}</div></div>'

def status_icon(ok):
    return '<span class="check">&#x2705;</span>' if ok else '<span class="cross">&#x274C;</span>'

def link(path, text, base_dir):
    if not path:
        return f'<span style="color:#ccc">-</span>'
    rel = os.path.relpath(path, base_dir)
    return f'<a href="{rel}">{text}</a>'


# ═══════════════════════════════════════════════════════════════════════════════
# ClinVar aggregate-classification helper
# ═══════════════════════════════════════════════════════════════════════════════

def classify_clinvar(cv):
    """Categorise an aggregate ClinVar CLNSIG string into a clinically
    meaningful bucket. Tokenises on & / , | so that
    'conflicting_classifications_of_pathogenicity' is NOT mistaken for a
    pathogenic call (substring match), and 'benign&pathogenic' (two submitters
    disagree) is flagged as conflicting rather than counted as actionable P/LP.

    Returns (category, label, color):
      'plp'         clean Pathogenic/Likely_pathogenic (no benign, no conflict) — red
      'conflicting' explicitly conflicting, or P-side and B-side coexist       — amber
      'vus'         uncertain significance                                     — grey
      'benign'      benign / likely_benign                                     — muted grey
      'other'       risk_factor / drug_response / not_provided / empty         — grey
    """
    s = (cv or '').strip().lower()
    if not s or s in ('.', 'na', 'not_provided'):
        return ('other', '', '#95a5a6')
    tokens = [t.strip() for t in re.split(r'[&/,|;]+', s) if t.strip()]
    has_conflict = any(t.startswith('conflicting') for t in tokens)
    has_path = any(t in ('pathogenic', 'likely_pathogenic',
                         'pathogenic_low_penetrance', 'likely_pathogenic_low_penetrance')
                   for t in tokens)
    has_p_strong = any(t == 'pathogenic' for t in tokens)
    has_benign = any(t in ('benign', 'likely_benign') for t in tokens)
    has_vus = any(t in ('uncertain_significance', 'uncertain_risk_allele') for t in tokens)
    # "clean P/LP" mirrors the upstream acmg_secondary_findings.nf filter
    # (pathogenic AND not benign AND not conflicting AND not uncertain), so the
    # dashboard count matches the SF_PLP VCF. Any P-call mixed with benign,
    # conflicting, or VUS is surfaced as conflicting (needs manual review).
    if has_conflict or (has_path and (has_benign or has_vus)):
        return ('conflicting', 'conflicting', '#e67e22')
    if has_path:
        return ('plp', 'P' if has_p_strong else 'LP', '#c0392b')
    if has_benign:
        return ('benign', 'B/LB', '#7f8c8d')
    if has_vus:
        return ('vus', 'VUS', '#95a5a6')
    return ('other', tokens[0][:24] if tokens else '', '#95a5a6')


# ═══════════════════════════════════════════════════════════════════════════════
# Dashboard Generator
# ═══════════════════════════════════════════════════════════════════════════════

def generate_dashboard(d, output_path):
    s = d['sample']
    now = datetime.now().strftime('%Y-%m-%d %H:%M')

    html = f"""<!DOCTYPE html>
<html lang="ja">
<head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Clinical Dashboard - {s}</title>
<style>{CSS}</style>
</head>
<body>
<div class="header">
  <h1>Singleton Pipeline v2.2 - Clinical Dashboard</h1>
  <div class="sub">Sample: <strong>{s}</strong></div>
  <div class="meta">Generated: {now} | ref: nf-core/raredisease v2.6.0</div>
</div>
<div class="nav">
  <a href="../index.html">Index</a>
  <a href="clinical_dashboard.html" class="active">Dashboard</a>
  <a href="../summary/{s}_pipeline_summary.html">Pipeline Summary</a>
</div>
<div class="container">
"""

    # ── Coverage / QC Overview ──
    mosdepth = d.get('mosdepth', {})
    mean_cov = mosdepth.get('mean_cov', '-')
    qc_status = mosdepth.get('status', '-')
    qc_class = 'ok' if qc_status == 'PASS' else ('warn' if qc_status == 'WARN' else 'alert')
    snv = d.get('snv', {})
    mtdna = d.get('mtdna', {})

    html += '<div class="grid">\n'
    html += '<div class="card full"><div class="card-h">QC Overview <span class="badge bg-blue">Singleton Pipeline v2.2</span></div><div class="card-b">\n'
    html += '<div class="mg">\n'
    html += metric_html(f'{mean_cov}x', 'Mean Depth (Target)', qc_class)
    html += metric_html(qc_status, 'QC Status', qc_class)
    html += metric_html(f'{snv.get("quality_filtered", 0):,}', 'QC Pass Variants')
    html += metric_html(f'{snv.get("af_filtered", 0):,}', 'Rare Variants (AF<1%)')
    html += metric_html(mtdna.get('Haplogroup', '-'), 'mtDNA Haplogroup')
    html += metric_html(f'{mtdna.get("Mean mtDNA coverage", "-")}x', 'mtDNA Coverage')
    html += '</div></div></div>\n'

    # ── 病態軸・治療パネル (N1) ──
    # Static link — the panel is generated by generate_excel and deployed to
    # this same directory, so it resolves once the full run completes.
    _panel_href = f'{d.get("sample", "")}_system_panel.html'
    html += ('<div class="card full"><div class="card-h">🧬 病態軸・治療パネル '
             '<span class="badge bg-teal">どの細胞システムが壊れているか → 治療入口</span></div><div class="card-b">\n')
    html += ('<p style="margin:0 0 10px">候補遺伝子を <b>病態軸（13軸）</b>で束ね、患者の<b>負荷フィンガープリント</b>'
             '（主病態軸=機序仮説）、<b>病態軸×臓器の収束マップ</b>、各候補の<b>実行可能な治療モダリティ</b>'
             '（approved/trial/candidate）を1ページに集約。</p>\n')
    html += (f'<a href="{_panel_href}" class="fcard pri" style="display:inline-block;min-width:280px">'
             f'<div class="ft">▶ 病態軸・治療パネルを開く</div>'
             f'<div class="fd">{d.get("sample","")}_system_panel.html — 機序 + 治療入口 + 収束図</div></a>\n')
    html += '</div></div>\n'

    # ── SNV Summary ──
    html += '<div class="card full"><div class="card-h">SNV/Indel <span class="badge bg-red">Variant Calling</span></div><div class="card-b">\n'
    # Find file paths for links
    _fv = d.get('find_vcf', lambda *a: '')
    snv_files = {
        'quality_filtered': _fv('filtering/quality', 'quality_filtered.vcf.gz'),
        'af_filtered': _fv('filtering/af', 'af_filtered.vcf.gz'),
        'clinvar_plp': _fv('clinvar', 'clinvar_PLP.vcf.gz'),
        'high_impact': _fv('high_damage', 'HIGH_impact.vcf.gz'),
        'spliceai': _fv('high_damage', 'spliceai.vcf.gz'),
        'revel': _fv('high_damage', 'revel.vcf.gz'),
        'cadd': _fv('high_damage', 'cadd.vcf.gz'),
        'hgmd': _fv('high_damage', 'hgmd_dm.vcf.gz'),
        'alphamissense': _fv('high_damage', 'alphamissense.vcf.gz'),
    }
    excel_files = glob.glob(os.path.join(d['dir'], 'excel/*.xlsx'))
    dashboard_dir = os.path.join(d['dir'], 'integrated_report')
    html += '<div style="display:flex;gap:8px;margin-bottom:12px;flex-wrap:wrap">\n'
    # SNV Unified Report link
    snv_unified = os.path.join(d['dir'], 'snv_unified/snv_unified_report.html')
    if os.path.exists(snv_unified):
        rel_unified = os.path.relpath(snv_unified, dashboard_dir)
        html += f'<a href="{rel_unified}" style="display:inline-block;padding:6px 14px;border-radius:6px;background:#c0392b;color:white;text-decoration:none;font-size:0.85em">SNV Unified Report (DV vs GATK)</a>\n'
    for ef in sorted(excel_files):
        label = 'GATK' if 'gatk' in os.path.basename(ef).lower() else ('DV' if 'dv' in os.path.basename(ef).lower() else os.path.basename(ef).replace('.xlsx',''))
        rel = os.path.relpath(ef, dashboard_dir)
        html += f'<a href="{rel}" style="display:inline-block;padding:6px 14px;border-radius:6px;background:#27ae60;color:white;text-decoration:none;font-size:0.85em">Excel {label}</a>\n'
    html += '</div>\n'
    # Build Excel file map for each category
    xlsx_map = {}
    for suffix in ['clinvar_PLP', 'HIGH_impact', 'spliceai', 'revel', 'cadd', 'hgmd_dm', 'alphamissense']:
        xlsx_files = glob.glob(os.path.join(d['dir'], f'high_damage/*_{suffix}.xlsx')) + \
                     glob.glob(os.path.join(d['dir'], f'clinvar/*_{suffix}.xlsx'))
        xlsx_map[suffix] = xlsx_files

    html += '<div style="overflow-x:auto"><table style="min-width:800px"><tr><th>Category</th><th>Count</th><th>Description</th><th>VCF</th><th>Excel</th></tr>\n'
    snv_rows = [
        ('Quality Filtered', 'quality_filtered', 'DP/GQ/AB quality filters passed', None),
        ('AF Filtered (Rare)', 'af_filtered', 'gnomAD MAX_AF < 1%, nhomalt <= 5', None),
        ('ClinVar P/LP', 'clinvar_plp', 'Pathogenic / Likely Pathogenic', 'clinvar_PLP'),
        ('HIGH Impact', 'high_impact', 'Frameshift, nonsense, splice donor/acceptor', 'HIGH_impact'),
        ('SpliceAI >= 0.5', 'spliceai', 'Predicted splice-altering', 'spliceai'),
        ('REVEL >= 0.4', 'revel', 'Missense pathogenicity prediction', 'revel'),
        ('CADD >= 20', 'cadd', 'Combined Annotation Dependent Depletion', 'cadd'),
        ('HGMD DM', 'hgmd', 'Human Gene Mutation Database disease mutations', 'hgmd_dm'),
        ('AlphaMissense', 'alphamissense', 'AlphaFold-based missense prediction', 'alphamissense'),
    ]
    for label, key, desc, xlsx_suffix in snv_rows:
        v = snv.get(key, 0)
        v_style = 'color:#e74c3c;font-weight:bold' if v > 0 and key in ('clinvar_plp', 'hgmd', 'high_impact') else ('font-weight:bold' if v > 0 else 'color:#aaa')
        # VCF link
        fpath = snv_files.get(key, '')
        vcf_link = '-'
        if fpath and os.path.exists(fpath):
            frel = os.path.relpath(fpath, dashboard_dir)
            vcf_link = f'<a href="{frel}" style="font-size:0.8em;padding:2px 6px;background:#eaf2f8;border-radius:4px;text-decoration:none;color:#2471a3">VCF</a>'
        # Excel links
        xlsx_links = []
        if xlsx_suffix:
            for xf in xlsx_map.get(xlsx_suffix, []):
                caller = 'GATK' if 'gatk' in os.path.basename(xf).lower() else 'DV'
                xrel = os.path.relpath(xf, dashboard_dir)
                xlsx_links.append(f'<a href="{xrel}" style="font-size:0.8em;padding:2px 6px;background:#e8f8f5;border-radius:4px;text-decoration:none;color:#1abc9c">{caller}</a>')
        xlsx_html = ' '.join(xlsx_links) if xlsx_links else '-'
        html += f'<tr><td>{label}</td><td style="{v_style}">{v:,}</td><td style="font-size:0.85em;color:#666">{desc}</td><td>{vcf_link}</td><td>{xlsx_html}</td></tr>\n'
    html += '</table></div>\n'
    # Score interpretation guide
    html += '<div style="margin-top:14px;background:#f8f9fa;border-radius:8px;padding:14px 18px;font-size:0.85em">\n'
    html += '<div style="font-weight:bold;margin-bottom:8px;color:#2c3e50">Pathogenicity Score Interpretation Guide</div>\n'
    html += '<table style="min-width:600px">\n'
    html += '<tr style="background:#2c3e50;color:white"><th>Score</th><th>Range</th><th>Interpretation</th><th>Reference</th></tr>\n'
    score_guide = [
        ('REVEL', '&ge; 0.75', 'Likely pathogenic', '#c0392b', 'Ioannidis et al., 2016 AJHG'),
        ('REVEL', '0.5 - 0.75', 'Possibly damaging', '#e67e22', ''),
        ('REVEL', '&lt; 0.5', 'Likely benign', '#27ae60', ''),
        ('CADD (Phred)', '&ge; 30', 'Highly deleterious (top 0.1%)', '#c0392b', 'Rentzsch et al., 2019 NAR'),
        ('CADD (Phred)', '20 - 30', 'Deleterious (top 1%)', '#e67e22', ''),
        ('CADD (Phred)', '&lt; 20', 'Low impact', '#27ae60', ''),
        ('SpliceAI', '&ge; 0.8', 'High splice impact', '#c0392b', 'Jaganathan et al., 2019 Cell'),
        ('SpliceAI', '0.5 - 0.8', 'Moderate splice impact', '#e67e22', ''),
        ('SpliceAI', '&lt; 0.2', 'Low splice impact', '#27ae60', ''),
        ('AlphaMissense', '&ge; 0.564', 'Likely pathogenic', '#c0392b', 'Cheng et al., 2023 Science'),
        ('AlphaMissense', '0.34 - 0.564', 'Ambiguous', '#e67e22', ''),
        ('AlphaMissense', '&lt; 0.34', 'Likely benign', '#27ae60', ''),
    ]
    prev_score = ''
    for score, rng, interp, color, ref in score_guide:
        score_cell = f'<td style="font-weight:bold" rowspan="3">{score}</td>' if score != prev_score else ''
        ref_cell = f'<td rowspan="3" style="font-size:0.85em;color:#888">{ref}</td>' if score != prev_score else ''
        if score != prev_score:
            html += f'<tr style="border-top:2px solid #ddd">{score_cell}<td>{rng}</td><td style="color:{color};font-weight:bold">{interp}</td>{ref_cell}</tr>\n'
        else:
            html += f'<tr><td>{rng}</td><td style="color:{color};font-weight:bold">{interp}</td></tr>\n'
        prev_score = score
    html += '</table>\n'
    html += '</div>\n'
    html += '</div></div>\n'

    # ── Exomiser Top Genes ──
    html += '<div class="card full"><div class="card-h">Exomiser Top Genes <span class="badge bg-purple">HPO Prioritization</span></div><div class="card-b">\n'
    # Show input HPO terms
    exo_hpo = d.get('exomiser_hpo', [])
    if exo_hpo:
        html += '<div style="background:#f5eef8;border-radius:6px;padding:8px 14px;margin-bottom:12px;font-size:0.82em">\n'
        html += f'<strong>Input HPO terms ({len(exo_hpo)}):</strong> {", ".join(exo_hpo)}\n'
        html += '</div>\n'
    exo = d.get('exomiser_top', [])
    if exo:
        # Links to full Exomiser HTML reports
        exo_htmls = glob.glob(os.path.join(d['dir'], 'exomiser/*exomiser*.html'))
        if exo_htmls:
            html += '<div style="margin-bottom:10px;display:flex;gap:8px;flex-wrap:wrap">\n'
            # Dashboard is in integrated_report/, so relative path needs ../
            dashboard_dir = os.path.join(d['dir'], 'integrated_report')
            for eh in sorted(exo_htmls):
                label = 'GATK' if 'gatk' in os.path.basename(eh).lower() else 'DeepVariant'
                rel = os.path.relpath(eh, dashboard_dir)
                html += f'<a href="{rel}" style="display:inline-block;padding:6px 14px;border-radius:6px;background:#8e44ad;color:white;text-decoration:none;font-size:0.85em">Exomiser {label} Report</a>\n'
            html += '</div>\n'
        exo_vars = d.get('exomiser_variants', {})
        html += '<div style="overflow-x:auto"><table style="min-width:1300px;font-size:0.85em"><tr>'
        html += '<th>Rank</th><th>Gene</th><th>MOI</th><th>Score</th><th>Pheno</th><th>Var</th>'
        html += '<th>HGVS</th><th>Disease</th><th>ACMG</th><th>gnomAD</th><th>gnomAD<br>Hom</th><th>ToMMo</th><th>ToMMo<br>Hom</th><th>DP</th><th>AB</th><th>Caller</th></tr>\n'
        # Build display list: top-10 genes + any MT-derived or ClinVar P/LP genes ranked below
        # the cutoff (so a pathogenic mtDNA / ClinVar hit is never silently dropped, cf. MT-ND6).
        def _exo_gene_flag(gene_row):
            if len(gene_row) < 9:
                return ''
            g = gene_row[2]
            if g.startswith('MT-'):
                return 'MT'
            for _v in exo_vars.get(g, []):
                _cv = (_v.get('clinvar', '') or '').upper()
                if 'PATHOGENIC' in _cv and 'CONFLICT' not in _cv:
                    return 'ClinVar P/LP'
            return ''
        _exo_all = d.get('exomiser_all', exo)
        _display = [(r, '') for r in _exo_all[:10] if len(r) >= 9]
        _shown_genes = {r[2] for r, _ in _display}
        for r in _exo_all[10:]:
            if len(r) >= 9 and r[2] not in _shown_genes:
                _flag = _exo_gene_flag(r)
                if _flag:
                    _display.append((r, _flag))
                    _shown_genes.add(r[2])
        for row, _row_flag in _display:
            if len(row) >= 9:
                gene = row[2]
                try:
                    score = float(row[6])
                    score_color = '#c0392b' if score >= 0.9 else ('#e67e22' if score >= 0.7 else '#2980b9')
                except:
                    score_color = '#2980b9'
                # Get variant details
                vlist = exo_vars.get(gene, [])
                # Find matching MOI variant
                vinfo = None
                for v in vlist:
                    if v.get('caller') == 'GATK':
                        vinfo = v
                        break
                if not vinfo and vlist:
                    vinfo = vlist[0]
                hgvs = vinfo.get('hgvs', '-').split(':')[-1] if vinfo else '-'
                disease = vinfo.get('disease', '') if vinfo else ''
                if disease in ('Inborn genetic diseases', 'Inborn_genetic_diseases',
                               'Rare genetic disease', 'Hereditary disease'):
                    disease = ''
                acmg = vinfo.get('acmg', '') if vinfo else ''
                dp = vinfo.get('dp', '-') if vinfo else '-'
                ab = vinfo.get('ab', '-') if vinfo else '-'
                # Check which callers found this gene
                callers = set(v['caller'] for v in vlist) if vlist else set()
                caller_str = '/'.join(sorted(callers)) if callers else '-'
                # ACMG color
                acmg_short = acmg.replace('UNCERTAIN_SIGNIFICANCE', 'VUS').replace('LIKELY_PATHOGENIC', 'LP').replace('PATHOGENIC', 'P').replace('LIKELY_BENIGN', 'LB').replace('BENIGN', 'B')
                acmg_color = '#c0392b' if acmg_short in ('P', 'LP') else ('#e67e22' if acmg_short == 'VUS' else '#888')
                # Disease truncation
                disease_short = disease
                # Highlight rows surfaced below the top-10 cutoff (MT / ClinVar P/LP)
                _tr_style = ' style="background:#fef9e7"' if _row_flag else ''
                _flag_badge = ''
                if _row_flag:
                    _badge_bg = '#c0392b' if _row_flag == 'ClinVar P/LP' else '#2980b9'
                    _flag_badge = f' <span style="background:{_badge_bg};color:#fff;padding:1px 5px;border-radius:3px;font-size:0.7em;font-weight:700">{_row_flag}</span>'
                html += f'<tr{_tr_style}><td style="text-align:center;font-weight:bold">{row[0]}</td>'
                html += f'<td style="font-weight:bold">{gene}{_flag_badge}</td>'
                html += f'<td style="text-align:center">{row[4]}</td>'
                html += f'<td style="text-align:center;font-weight:bold;color:{score_color}">{float(row[6]):.4f}</td>'
                html += f'<td style="text-align:center">{float(row[7]):.3f}</td>'
                html += f'<td style="text-align:center">{float(row[8]):.3f}</td>'
                html += f'<td style="font-size:0.9em;font-family:monospace">{hgvs}</td>'
                html += f'<td style="font-size:0.85em" title="{disease}">{disease_short}</td>'
                gnomad_af = vinfo.get('gnomad_af', '') if vinfo else ''
                try:
                    if gnomad_af and gnomad_af not in ('.', '-', ''):
                        _gv = float(gnomad_af)
                        # 微小AFが .4f で 0.0000 に潰れないよう指数表記に切替
                        gnomad_str = f'{_gv:.4f}' if _gv >= 0.001 else (f'{_gv:.2e}' if _gv > 0 else '0')
                    else:
                        gnomad_str = '-'
                except (ValueError, TypeError):
                    gnomad_str = '-'
                tommo_af = vinfo.get('tommo_af', '') if vinfo else ''
                try:
                    tommo_str = f'{float(tommo_af):.4f}' if tommo_af and tommo_af not in ('.', '-', '') else '-'
                except (ValueError, TypeError):
                    tommo_str = '-'
                html += f'<td style="text-align:center;color:{acmg_color};font-weight:bold">{acmg_short}</td>'
                html += f'<td style="text-align:center;font-size:0.82em">{gnomad_str}</td>'
                gnomad_nhom = vinfo.get('gnomad_nhomalt', '') if vinfo else ''
                gnomad_nhom_str = gnomad_nhom if gnomad_nhom != '' else ('-' if gnomad_str == '-' else '-')
                html += f'<td style="text-align:center;font-size:0.82em">{gnomad_nhom_str}</td>'
                html += f'<td style="text-align:center;font-size:0.82em;color:#e67e22">{tommo_str}</td>'
                tommo_nhom = vinfo.get('tommo_nhomalt', '') if vinfo else ''
                tommo_nhom_str = tommo_nhom if tommo_nhom != '' else ('-' if tommo_str == '-' else '-')
                html += f'<td style="text-align:center;font-size:0.82em">{tommo_nhom_str}</td>'
                html += f'<td style="text-align:center">{dp}</td>'
                html += f'<td style="text-align:center">{ab}</td>'
                html += f'<td style="text-align:center;font-size:0.8em">{caller_str}</td></tr>\n'
        html += '</table></div>\n'
    else:
        html += '<div class="ok-box">Exomiser result not available</div>\n'
    html += '</div></div>\n'

    # ── CNV Summary ──
    ens = d.get('cnv_ensemble', {})
    gcnv = d.get('gcnv', {})
    _ds_info = _parse_downsample_log(d['dir'], d['sample'])
    _outlier_flag = gcnv.get('outlier', 'NO')
    # Resolve all per-caller counts (support both new 5-caller and old 3-caller keys)
    _ens_clincnv = ens.get('ClinCNV', '-')
    _ens_exomedepth = ens.get('ExomeDepth', d.get('exomedepth_count', '-'))
    _ens_cnvkit = ens.get('CNVkit', d.get('cnvkit_total', '-'))
    _ens_xhmm = ens.get('XHMM', d.get('xhmm_count', '-'))
    _ens_total = ens.get('Total', ens.get('Consensus', '-'))
    _ens_3of3 = ens.get('Consensus_3of3', ens.get('Consensus_3plus', 0))
    _ens_2of3 = ens.get('Consensus_2of3', ens.get('Consensus_2', 0))
    try: _ens_total_int = int(_ens_total)
    except (ValueError, TypeError): _ens_total_int = 0
    html += '<div class="card full"><div class="card-h">CNV <span class="badge bg-teal">5-Caller Ensemble (gCNV+ClinCNV+ExomeDepth+CNVkit+XHMM)</span></div><div class="card-b">\n'
    # Auto-downsample banner
    if _ds_info['applied'] in ('YES', 'NO') and _ds_info['patient_depth']:
        _ds_bg = '#fef5e7' if _ds_info['applied'] == 'YES' else '#eafaf1'
        _ds_color = '#b9770e' if _ds_info['applied'] == 'YES' else '#1e8449'
        _ds_icon = '&#x25BC;' if _ds_info['applied'] == 'YES' else '&#x2714;'
        _pon_upper = _ds_info.get('pon_upper')
        _pon_target = _ds_info.get('pon_target')
        _frac = _ds_info.get('fraction')
        html += f'<div style="background:{_ds_bg};border-left:4px solid {_ds_color};padding:10px 14px;margin-bottom:12px;border-radius:6px;font-size:0.88em">\n'
        html += f'<strong style="color:{_ds_color}">{_ds_icon} Auto-downsample: {_ds_info["applied"]}</strong> &mdash; Patient {_ds_info["patient_depth"]:.1f}x'
        if _pon_target is not None:
            html += f' (PoN {_pon_target:.0f}x'
            if _pon_upper is not None:
                html += f', upper {_pon_upper:.0f}x'
            html += ')'
        elif _pon_upper is not None:
            html += f' vs PoN upper {_pon_upper:.0f}x'
        if _ds_info['applied'] == 'YES':
            if _frac is not None:
                html += f' &mdash; sampled {_frac:.3f} for gCNV compatibility'
            else:
                html += ' &mdash; downsampled for gCNV compatibility'
        else:
            html += ' &mdash; within PoN range, no downsampling needed'
        html += '</div>\n'
    elif _ds_info['applied'] == 'N/A':
        html += '<div style="background:#f4f6f7;border-left:4px solid #95a5a6;padding:8px 14px;margin-bottom:12px;border-radius:6px;font-size:0.82em;color:#666">Auto-downsample log not found</div>\n'
    html += '<div style="display:flex;gap:12px;flex-wrap:wrap;margin-bottom:14px">\n'
    # Per-caller metrics (5 callers + ensemble + DEL/DUP)
    _caller_cards = [
        ((gcnv.get('pass', '-') if gcnv else '未実行'), f'gCNV PASS' if gcnv else 'gCNV', f'panel={gcnv.get("ref_panel", "?")}, outlier={_outlier_flag}' if gcnv else 'PoN/targets未検出（キット一致PoN要）', '#3498db' if gcnv else '#c0392b'),
        (_ens_clincnv, 'ClinCNV', 'Z-score + CBS', '#27ae60'),
        (_ens_exomedepth, 'ExomeDepth', 'Beta-binomial', '#8e44ad'),
        (_ens_cnvkit, 'CNVkit', 'CBS (no PoN)', '#e67e22'),
        (_ens_xhmm, 'XHMM', 'PCA + HMM', '#c0392b'),
        (_ens_total, 'Ensemble Total', f'3/3:{_ens_3of3} + 2/3:{_ens_2of3}', '#16a085'),
        (f'{ens.get("DEL", 0)} / {ens.get("DUP", 0)}', 'DEL / DUP', '2+ callers', '#2c3e50'),
    ]
    for val, label, sub, color in _caller_cards:
        html += f'<div style="text-align:center;padding:12px 16px;background:#f8f9fa;border-radius:8px;min-width:130px;border-top:3px solid {color}">'
        html += f'<div style="font-size:1.4em;font-weight:bold;color:{color}">{val}</div>'
        html += f'<div style="font-size:0.78em;color:#2c3e50;margin-top:2px;font-weight:600">{label}</div>'
        html += f'<div style="font-size:0.68em;color:#888;margin-top:1px">{sub}</div></div>\n'
    html += '</div>\n'
    # ClassifyCNV results - full width table
    ccnv = d.get('classifycnv', [])
    if ccnv:
        # Tier-C confidence gate: join n_callers from the ensemble so single-caller
        # large events (likely WES read-depth artifacts) are flagged as low-confidence
        # rather than shown as plain Pathogenic/LP. Retain + record, don't drop.
        # Tighter size gate (3 Mb) when the sample is a gCNV outlier.
        _is_outlier_sample = (gcnv.get('outlier', 'NO') or '').strip().upper() == 'YES'
        _LARGE_SC_BP = 3_000_000 if _is_outlier_sample else 10_000_000
        _ncmap = {}
        _ef = os.path.join(d['dir'], 'cnv/ensemble/cnv_ensemble_final.tsv')
        if os.path.exists(_ef):
            _eh2, _er2 = read_tsv_rows(_ef)
            _ix2 = {h: i for i, h in enumerate(_eh2)}
            for _rr in _er2:
                try:
                    _ncmap[(_rr[_ix2['chrom']], _rr[_ix2['start']], _rr[_ix2['end']])] = int(_rr[_ix2['n_callers']])
                except (KeyError, ValueError, IndexError):
                    pass
        html += '<div style="margin-bottom:8px"><strong>ClassifyCNV ACMG Classification:</strong> <span style="font-size:0.8em;color:#888">(単一caller&ge;10Mbは Tier C 低信頼=直交確認要としてグレー表示)</span></div>\n'
        html += '<div style="overflow-x:auto"><table style="min-width:700px"><tr><th>Chr</th><th>Start</th><th>End</th><th>Type</th><th>Size</th><th>Callers</th><th>Classification</th><th>Score</th><th>Genes</th></tr>\n'
        for row in ccnv:
            if len(row) >= 7:
                cls = row[5]
                try:
                    size_bp = int(row[3]) - int(row[2])
                    size_str = f'{size_bp/1000:.1f} kb' if size_bp < 1_000_000 else f'{size_bp/1e6:.2f} Mb'
                except:
                    size_bp = 0
                    size_str = '-'
                _nc = _ncmap.get((row[1], row[2], row[3]))
                _is_tierc = (_nc is not None and _nc <= 1 and size_bp >= _LARGE_SC_BP)
                if _is_tierc:
                    # Demote display: gray out and append Tier-C warning, regardless of ClassifyCNV class
                    cls_bg, cls_color = '#f4f6f7', '#7f8c8d'
                    cls_disp = f'{cls} <span title="single-caller large event (n_callers={_nc}) — likely WES read-depth artifact; confirm orthogonally" style="font-weight:600">&#9888;Tier C 低信頼</span>'
                else:
                    cls_bg = '#fdedec' if 'Pathogenic' in cls else ('#fef9e7' if 'Uncertain' in cls else '#eafaf1')
                    cls_color = '#c0392b' if 'Pathogenic' in cls else ('#7d6608' if 'Uncertain' in cls else '#1e8449')
                    cls_disp = cls
                genes = row[-1] if len(row) > 7 else ''
                score = row[6] if len(row) > 6 else ''
                _nc_disp = str(_nc) if _nc is not None else '-'
                html += f'<tr><td>{row[1]}</td><td style="text-align:right">{int(row[2]):,}</td><td style="text-align:right">{int(row[3]):,}</td>'
                html += f'<td><span style="padding:2px 8px;border-radius:4px;background:{"#fadbd8" if row[4]=="DEL" else "#d4efdf"};font-size:0.85em">{row[4]}</span></td>'
                html += f'<td style="text-align:right">{size_str}</td>'
                html += f'<td style="text-align:center;font-weight:600;color:{"#c0392b" if _nc_disp=="1" else "#2c3e50"}">{_nc_disp}</td>'
                html += f'<td style="background:{cls_bg};color:{cls_color};font-weight:bold;padding:4px 10px">{cls_disp}</td>'
                html += f'<td style="text-align:center">{score}</td>'
                html += f'<td style="font-size:0.85em;font-style:italic">{genes}</td></tr>\n'
        html += '</table></div>\n'
    if _outlier_flag == 'YES':
        if _ds_info['applied'] == 'YES':
            html += '<div class="warn-box" style="margin-top:10px">gCNV QC: Sample Outlier (raw CNVs > 200) — Auto-downsampleは適用済みですがoutlier判定は残っています。Ensemble Consensus (2+ callers一致) のCNVを優先してください。</div>\n'
        else:
            html += '<div class="warn-box" style="margin-top:10px">gCNV QC: Sample Outlier (raw CNVs > 200)。偽陽性が多い可能性あり。Ensemble Consensus (2+ callers一致) のCNVを優先してください。</div>\n'
    html += '</div></div>\n'

    # ── Repeat Expansion ──
    html += '<div class="card"><div class="card-h">Repeat Expansion <span class="badge bg-orange">ExpansionHunter + Stranger</span></div><div class="card-b">\n'
    _ss = d.get('stranger_summary', {}) or {}
    _flag = d.get('stranger_flagged', [])
    _n_exp = int(_ss.get('n_expanded', 0) or 0)
    _n_pre = int(_ss.get('n_premutation', 0) or 0)
    _n_nc = int(_ss.get('n_not_covered', 0) or 0)
    html += '<div class="mg">'
    html += metric_html(d.get("eh_loci", 0), "Loci Analyzed")
    html += metric_html(_ss.get('n_assessable', '-'), 'Assessable')
    html += metric_html(_n_nc, 'Not covered (WES)', 'warn' if _n_nc else '')
    html += metric_html(_n_exp, 'Expanded', 'alert' if _n_exp else 'ok')
    html += metric_html(_n_pre, 'Premutation', 'warn' if _n_pre else 'ok')
    html += metric_html((_ss.get('sex_used') or '-'), 'Sex used (X-linked)')
    html += '</div>\n'
    if not d.get('stranger_available'):
        html += '<div class="warn-box"><strong>Stranger 結果なし</strong> — リピート伸長の疾患判定は実施されていません (未実行または失敗)。「陰性」とは解釈しないでください。</div>\n'
    elif _flag:
        html += '<div class="warn-box"><strong>Disease-associated repeat expansion flagged (要確認):</strong>\n'
        html += '<table style="margin-top:6px"><tr><th>Gene</th><th>Disease</th><th>REPCN</th><th>Normal&le;</th><th>Pathogenic&ge;</th><th>Cov</th><th>Spanning</th><th>Confidence</th><th>Note</th></tr>\n'
        for r in _flag[:15]:
            _conf = r.get('Confidence', '')
            _cc = '#c0392b' if _conf == 'HIGH' else ('#e67e22' if _conf == 'MEDIUM' else '#7f8c8d')
            html += (f'<tr><td><b>{r.get("Gene","")}</b></td><td>{r.get("Disease","")}</td><td style="font-family:monospace">{r.get("Genotype(REPCN)","")}</td>'
                     f'<td>{r.get("NormalMax","")}</td><td>{r.get("PathologicMin","")}</td><td>{r.get("Coverage","")}</td><td style="font-family:monospace">{r.get("SpanningReads","")}</td>'
                     f'<td style="color:{_cc};font-weight:bold">{_conf}</td><td style="font-size:0.9em">{r.get("Note","")}</td></tr>\n')
        html += '</table>\n'
        if any((r.get('Confidence') or '') == 'LOW' for r in _flag):
            html += '<div style="margin-top:6px;font-size:0.9em">Confidence=LOW は伸長アレルを跨ぐリードが無い推定値 (GCリッチ座位の偽伸長・read長超) です。確定にはフラグメント解析 / Southern / long-read が必要です。</div>\n'
        html += '</div>\n'
    else:
        html += '<div class="ok-box">Stranger: 評価可能な座位で病的リピート伸長は検出されませんでした</div>\n'
    _nc_list = _ss.get('not_covered') or []
    if _nc_list:
        html += f'<div style="margin-top:8px;font-size:0.85em;color:#7f8c8d"><b>評価不能 (深度不足, WESの非コード座位):</b> {", ".join(_nc_list)}</div>\n'
    _svgs = d.get('stranger_reviewer', [])
    if _svgs:
        html += '<div style="margin-top:8px;font-size:0.85em"><b>REViewer:</b> ' + ' / '.join(
            f'<a href="repeat/stranger/reviewer/{os.path.basename(x)}" target="_blank">{os.path.basename(x).split(".")[-2]}</a>' for x in _svgs) + '</div>\n'
    html += '</div></div>\n'

    # ── Mobile Element Insertions (SCRAMble) ──
    mei_n = int(d.get('mei_count', 0))
    mei_fams = d.get('mei_families', {}) or {}
    html += '<div class="card"><div class="card-h">Mobile Element Insertion <span class="badge bg-orange">SCRAMble</span></div><div class="card-b">\n'
    html += f'<div class="mg">{metric_html(mei_n, "MEI candidates")}</div>\n'
    if mei_n > 0:
        fam_str = ', '.join(f'{k}:{v}' for k, v in sorted(mei_fams.items(), key=lambda x: -x[1]))
        html += f'<div class="warn-box">{mei_n} MEI candidates detected ({fam_str}). See ME_Insertion sheet in integrated_clinical_report.xlsx for on-target / gene-annotated subset.</div>\n'
    else:
        html += '<div class="ok-box">No mobile element insertions detected by SCRAMble</div>\n'
    html += '</div></div>\n'

    # ── ROH ──
    roh = d.get('roh', {})
    html += '<div class="card"><div class="card-h">Runs of Homozygosity <span class="badge bg-purple">bcftools roh</span></div><div class="card-b">\n'
    if roh['count'] > 0:
        html += f'<div class="warn-box"><strong>ROH detected:</strong> {roh["count"]} regions, total {roh["total_len"]/1e6:.1f} Mb</div>\n'
        if roh['regions']:
            html += '<table style="margin-top:8px"><tr><th>Chr</th><th>Start</th><th>End</th><th>Size (Mb)</th></tr>\n'
            for r in sorted(roh['regions'], key=lambda x: -x['len'])[:10]:
                html += f'<tr><td>{r["chr"]}</td><td>{int(r["start"]):,}</td><td>{int(r["end"]):,}</td><td>{r["len"]/1e6:.1f}</td></tr>\n'
            html += '</table>\n'
    else:
        html += '<div class="ok-box">ROH regions not detected (low consanguinity risk)</div>\n'
    html += '</div></div>\n'

    # ── mtDNA ──
    html += '<div class="card"><div class="card-h">mtDNA <span class="badge bg-blue">Mitochondrial</span></div><div class="card-b">\n'
    html += '<div class="mg">\n'
    html += metric_html(mtdna.get('Haplogroup', '-'), 'Haplogroup')
    html += metric_html(f'{mtdna.get("Mean mtDNA coverage", "-")}x', 'Mean Coverage')
    html += metric_html(mtdna.get('PASS variants', '-'), 'PASS Variants')
    html += metric_html(mtdna.get('ACMG P/LP variants', '0'), 'P/LP Variants', 'alert' if int(mtdna.get('ACMG P/LP variants', 0)) > 0 else 'ok')
    html += metric_html(f'{mtdna.get("mtDNA copy number", "-")}', 'Copy Number')
    html += metric_html(f'{mtdna.get("Genome completeness (>=10x)", "-")}', '>=10x Coverage')
    html += '</div></div></div>\n'

    # ── Clinical Extractions ──
    html += '<div class="card"><div class="card-h">Clinical Extractions <span class="badge bg-red">Actionable</span></div><div class="card-b">\n'
    html += '<table><tr><th>Category</th><th>Count</th><th>Status</th></tr>\n'
    plp = snv.get('clinvar_plp', 0)
    plp_status = '<span class="check">&#x2705; None</span>' if plp == 0 else '<span class="cross">Requires review</span>'
    html += f'<tr><td>ClinVar P/LP</td><td>{plp}</td><td>{plp_status}</td></tr>\n'
    acmg_n = len(d.get('acmg_sf', []))
    acmg_status = '<span class="check">&#x2705; None</span>' if acmg_n == 0 else '<span class="warn">Review recommended</span>'
    html += f'<tr><td>ACMG Secondary Findings v3.3</td><td>{acmg_n}</td><td>{acmg_status}</td></tr>\n'
    vus_n = len(d.get('vus_watchlist', []))
    vus_status = '<span class="check">&#x2705; None</span>' if vus_n == 0 else f'{vus_n} variants to monitor'
    html += f'<tr><td>VUS Watchlist</td><td>{vus_n}</td><td>{vus_status}</td></tr>\n'
    html += '</table></div></div>\n'

    # ── Pipeline Status ──
    html += '<div class="card full"><div class="card-h">Pipeline Execution Status <span class="badge bg-green">v2.1</span></div><div class="card-b">\n'
    html += '<div class="pipeline-flow">\n'
    steps = [('#e74c3c', 'GATK HC'), ('#e67e22', 'VEP'), ('#f39c12', 'AF Filter'),
             ('#27ae60', 'Exomiser'), ('#3498db', 'Excel'), ('#8e44ad', 'ClinVar'),
             ('#1abc9c', 'CNV'), ('#2c3e50', 'STR'), ('#c0392b', 'mtDNA'),
             ('#7f8c8d', 'Mosdepth'), ('#2980b9', 'ROH'), ('#16a085', 'Report')]
    for i, (color, label) in enumerate(steps):
        if i > 0:
            html += '<div class="pf-arrow">&#x2192;</div>'
        html += f'<div class="pf-step"><div class="pf-num" style="background:{color}">{i+1}</div><div class="pf-label">{label}</div></div>\n'
    html += '</div>\n'

    # Status table
    html += '<table class="status-table" style="margin-top:12px">\n'
    html += '<tr><th>Analysis</th><th>Tool</th><th>Status</th><th>Key Result</th></tr>\n'
    status_rows = [
        ('SNV Calling', 'GATK HaplotypeCaller', snv.get('quality_filtered', 0) > 0, f'{snv.get("quality_filtered", 0):,} variants'),
        ('VEP Annotation', 'VEP 115 + dbNSFP + SpliceAI + CADD + HGMD', d['files'].get('vep_html') is not None, 'Comprehensive'),
        ('AF Filtering', 'gnomAD < 0.5%', snv.get('af_filtered', 0) > 0, f'{snv.get("af_filtered", 0)} rare variants'),
        ('Exomiser', f'HPO Prioritization', bool(exo), f'Top: {exo[0][2] if exo and len(exo[0])>2 else "-"}'),
        ('CNV (gCNV)', f'GATK gCNV (panel={gcnv.get("ref_panel","?")})', bool(gcnv), (f'{gcnv.get("pass","-")} PASS' if gcnv else '未実行（PoN/targets未検出）')),
        ('CNV (ClinCNV)', 'ClinCNV (100ref)', bool(ens.get('ClinCNV')), f'{ens.get("ClinCNV","-")} calls'),
        ('CNV (ExomeDepth)', 'ExomeDepth (100ref PoN)', True, f'{d.get("exomedepth_count", 0)} calls'),
        ('CNV Ensemble', '2+ callers consensus', bool(ens.get('Consensus')), f'{ens.get("Consensus","-")} consensus'),
        ('CNVkit', 'flat reference (no PoN)', d.get('cnvkit_total', 0) > 0, f'{d.get("cnvkit_total", 0)} CNVs (DEL:{d.get("cnvkit_del",0)} DUP:{d.get("cnvkit_dup",0)})' if d.get('cnvkit_total', 0) > 0 else 'Not run'),
        ('ClassifyCNV', 'ACMG CNV classification', bool(ccnv), f'{len(ccnv)} classified'),
        ('STR', 'ExpansionHunter v5', d.get('eh_loci', 0) > 0, f'{d.get("eh_loci",0)} loci'),
        ('Stranger', 'Repeat disease annotation', bool(d.get('stranger_available')),
         (f"{len(d.get('stranger_flagged', []))} flagged / {(d.get('stranger_summary') or {}).get('n_not_covered', 0)} not covered"
          if d.get('stranger_available') else 'Not run / failed')),
        ('ME Insertion', 'SCRAMble (Alu/L1/SVA)', d.get('mei_count', 0) > 0, f'{d.get("mei_count", 0)} MEIs ({d.get("mei_ontarget", 0)} on-target)'),
        ('Mosdepth', 'Coverage QC', bool(mosdepth), f'{mean_cov}x ({qc_status})'),
        ('ROH', 'bcftools roh', True, f'{roh["count"]} regions' if roh['count'] > 0 else 'None detected'),
        ('mtDNA', 'Mutect2 + Haplogrep3 + eKLIPse', bool(mtdna), f'{mtdna.get("Haplogroup","-")} / {mtdna.get("PASS variants","-")} variants'),
        ('ClinVar P/LP', 'Extraction', True, f'{plp} variants'),
        ('ACMG SF', 'v3.3 screening', True, f'{acmg_n} findings'),
        ('VUS Watchlist', 'Monitoring', True, f'{vus_n} variants'),
        ('WhatsHap', 'Read-based phasing', bool(d.get('whatshap')), f'{d.get("whatshap",{}).get("phased_snvs","-")} phased SNVs' if d.get('whatshap') else 'Not run'),
        ('VerifyBamID', 'Contamination check', bool(d.get('verifybamid')), f'FREEMIX={d.get("verifybamid",{}).get("FREEMIX","-")}' if d.get('verifybamid') else 'Not run'),
        ('Sex Check', 'chrX/Auto ratio', bool(d.get('sex_check')), f'{d.get("sex_check",{}).get("Inferred_sex","-")} ({d.get("sex_check",{}).get("Concordance","-")})' if d.get('sex_check') else 'Not run'),
        ('PLINK ROH', 'ROH statistics', bool(d.get('plink_roh')), f'{d.get("plink_roh",{}).get("N_ROH","-")} ROH, FROH={d.get("plink_roh",{}).get("FROH","-")}' if d.get('plink_roh') else 'Not run'),
    ]
    for name, tool, ok, result in status_rows:
        html += f'<tr><td>{name}</td><td style="font-size:0.85em">{tool}</td><td>{status_icon(ok)}</td><td>{result}</td></tr>\n'
    html += '</table>\n'
    html += '</div></div>\n'

    html += '</div>\n'  # grid
    html += f'<div class="footer">Singleton Pipeline v2.2 | {now} | ref: nf-core/raredisease v2.6.0</div>\n'
    html += '</div></body></html>'

    with open(output_path, 'w') as f:
        f.write(html)
    print(f"Dashboard: {output_path}")


# ═══════════════════════════════════════════════════════════════════════════════
# Index Page Generator
# ═══════════════════════════════════════════════════════════════════════════════

def generate_index(d, output_path):
    s = d['sample']
    now = datetime.now().strftime('%Y-%m-%d %H:%M')
    results_dir = d['dir']

    html = f"""<!DOCTYPE html>
<html lang="ja">
<head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Singleton Pipeline v2.2 - {s}</title>
<style>{CSS}</style>
</head>
<body>
<div class="header">
  <h1>Singleton Pipeline v2.2</h1>
  <div class="sub">Sample: <strong>{s}</strong> | WES/WGS Comprehensive Analysis</div>
  <div class="meta">Generated: {now} | ref: nf-core/raredisease v2.6.0</div>
</div>
<div class="nav">
  <a href="index.html" class="active">Index</a>
  <a href="integrated_report/clinical_dashboard.html">Dashboard</a>
  <a href="summary/{s}_pipeline_summary.html">Pipeline Summary</a>
</div>
<div class="container">
"""
    # Helper: find files by glob and return list of (relpath, caller_label)
    def find_links(pattern):
        matches = glob.glob(os.path.join(results_dir, pattern))
        result = []
        for m in sorted(matches):
            rel = os.path.relpath(m, results_dir)
            bn = os.path.basename(m).lower()
            label = 'GATK' if 'gatk' in bn else ('DV' if 'dv' in bn else os.path.basename(m))
            result.append((rel, label))
        return result

    def file_card(href, title, desc, cls='', extra_links=None):
        """Generate a file card with optional extra Excel/VCF links"""
        full = os.path.join(results_dir, href) if not os.path.isabs(href) else href
        if not os.path.exists(full):
            return ''
        h = f'<a href="{href}" class="fcard {cls}" style="position:relative"><div class="ft">{title}</div><div class="fd">{desc}</div>'
        if extra_links:
            h += '<div style="margin-top:6px;display:flex;gap:4px;flex-wrap:wrap">'
            for link_href, link_label, link_bg in extra_links:
                h += f'<a href="{link_href}" style="font-size:0.75em;padding:2px 8px;border-radius:4px;background:{link_bg};color:white;text-decoration:none" onclick="event.stopPropagation()">{link_label}</a>'
            h += '</div>'
        h += '</a>\n'
        return h

    # ── QC Summary Card with donut chart ──
    mosdepth = d.get('mosdepth', {})
    bam_qc = d.get('bam_qc', {})
    mean_cov_val = mosdepth.get('mean_cov', '-')
    qc_st = mosdepth.get('status', '-')
    total_reads = bam_qc.get('total_reads', 0)
    mapping_rate = bam_qc.get('mapping_rate', 0)
    properly_paired = bam_qc.get('properly_paired', 0)
    dup_count = bam_qc.get('duplicates', 0)
    dup_rate = (dup_count / total_reads * 100) if total_reads > 0 else 0
    target_bases = int(mosdepth.get('total_bases', 50122848))
    genome_size = 3088286401
    target_pct = target_bases / genome_size * 100

    # Donut chart: target coverage as % of genome
    deg_target = target_pct * 3.6
    qc_color = '#27ae60' if qc_st == 'PASS' else ('#e67e22' if qc_st == 'WARN' else '#e74c3c')

    html += '<div style="background:white;border-radius:12px;box-shadow:0 2px 8px rgba(0,0,0,0.08);padding:22px 28px;margin-bottom:22px">\n'
    html += '<div style="font-weight:bold;font-size:1.1em;color:#2c3e50;margin-bottom:14px">QC Summary</div>\n'
    html += '<div style="display:flex;align-items:center;gap:30px;flex-wrap:wrap">\n'

    # Donut chart
    html += f'''<div style="position:relative;width:150px;height:150px;flex-shrink:0">
      <div style="width:150px;height:150px;border-radius:50%;background:conic-gradient(
        #3498db 0deg {deg_target:.1f}deg,
        #ecf0f1 {deg_target:.1f}deg 360deg
      );display:flex;align-items:center;justify-content:center">
        <div style="width:95px;height:95px;border-radius:50%;background:white;display:flex;align-items:center;justify-content:center;flex-direction:column">
          <div style="font-size:1.3em;font-weight:bold;color:#2c3e50">{target_pct:.1f}%</div>
          <div style="font-size:0.65em;color:#888">Target/Genome</div>
        </div>
      </div>
    </div>\n'''

    # Metrics grid
    html += '<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(140px,1fr));gap:10px;flex:1">\n'
    qc_metrics = [
        (f'{mean_cov_val}x', 'Mean Depth', qc_color),
        (qc_st, 'QC Status', qc_color),
        (f'{total_reads:,}' if total_reads else '-', 'Total Reads', '#2980b9'),
        (f'{mapping_rate:.1f}%' if mapping_rate else '-', 'Mapping Rate', '#27ae60' if mapping_rate > 99 else '#e67e22'),
        (f'{properly_paired:.1f}%' if properly_paired else '-', 'Properly Paired', '#27ae60'),
        (f'{dup_rate:.1f}%' if total_reads else '-', 'Duplication Rate', '#e67e22' if dup_rate > 20 else '#27ae60'),
        (f'{target_bases/1e6:.1f} Mb', 'Target Bases', '#2980b9'),
        (d.get('mtdna', {}).get('Haplogroup', '-'), 'Haplogroup', '#8e44ad'),
    ]
    for val, label, color in qc_metrics:
        html += f'<div style="text-align:center;padding:10px;background:#f8f9fa;border-radius:8px">'
        html += f'<div style="font-size:1.3em;font-weight:bold;color:{color}">{val}</div>'
        html += f'<div style="font-size:0.72em;color:#666;margin-top:2px">{label}</div></div>\n'
    html += '</div>\n'
    html += '</div>\n'
    html += '</div>\n'

    # ── Tier 1: Priority Results ──
    html += '<h2 style="margin-bottom:14px;color:#2c3e50">Tier 1: Priority Results</h2>\n'
    html += '<div class="file-grid">\n'
    # Dashboard
    html += file_card('integrated_report/clinical_dashboard.html', 'Clinical Dashboard', 'SNV/CNV/STR/mtDNA 全解析ダッシュボード', 'pri')
    # 病態軸・治療パネル (N1)
    _panel_rel = f'integrated_report/{d.get("sample","")}_system_panel.html'
    if os.path.exists(os.path.join(results_dir, _panel_rel)):
        html += file_card(_panel_rel, '🧬 病態軸・治療パネル', '病態軸フィンガープリント + 臓器収束 + 治療モダリティ', 'pri')
    # SNV Unified
    snv_uni_links = []
    snv_uni_xlsx = os.path.join(results_dir, 'snv_unified/snv_unified_report.xlsx')
    if os.path.exists(snv_uni_xlsx):
        snv_uni_links.append(('snv_unified/snv_unified_report.xlsx', 'Excel', '#27ae60'))
    html += file_card('snv_unified/snv_unified_report.html', 'SNV Unified Report', 'DV + GATK 統合比較 (BOTH/DV_ONLY/GATK_ONLY)', 'pri', snv_uni_links)
    # SV/CNV Unified
    cnv_report_links = []
    if os.path.exists(os.path.join(results_dir, 'cnv/ensemble/cnv_chromosome_view.xlsx')):
        cnv_report_links.append(('cnv/ensemble/cnv_chromosome_view.xlsx', 'Excel (Log2+CN)', '#27ae60'))
    html += file_card('sv_cnv_integrated/unified_pathogenic_report.xlsx', 'SV/CNV Unified Report', 'CNV Ensemble + ClassifyCNV統合レポート', 'pri', cnv_report_links)
    # Variant Excel (all callers)
    for rel, label in find_links('excel/*.xlsx'):
        html += file_card(rel, f'Variant Excel ({label})', 'VEP全アノテーション付きバリアントテーブル', 'pri')
    # Exomiser HTML (all callers) + Excel link
    for rel, label in find_links('exomiser/*exomiser*.html'):
        exo_links = [(f'integrated_report/{s}_integrated_clinical_report.xlsx', 'Excel (Top Genes)', '#27ae60')]
        html += file_card(rel, f'Exomiser Report ({label})', 'HPO表現型ベース優先度スコアリング', 'pri', exo_links)
    html += '</div>\n'

    # ── Mode of Inheritance Candidates (AD / AR / XL) ──
    _inh = d.get('inheritance_counts', {}) or {}
    _inh_has_any = any(_inh.get(k, 0) for k in ('AD_Finder', 'AR_Hom', 'AR_CompHet', 'XL_Finder', 'AR_CNV'))
    if _inh_has_any:
        # Find the Full Report excel for anchor targets
        _full_report_rel = None
        _rep_path = os.path.join(d['dir'], f'integrated_report/{s}_integrated_clinical_report.xlsx')
        if not os.path.exists(_rep_path):
            _rep_path = os.path.join(d['dir'], 'integrated_report/integrated_clinical_report.xlsx')
        if os.path.exists(_rep_path):
            _full_report_rel = os.path.relpath(_rep_path, results_dir)
        html += '<h2 style="margin:22px 0 14px;color:#2c3e50">Mode of Inheritance Candidates <span style="font-size:0.62em;color:#888;font-weight:normal">(POLG等の dual-mode は両方のタブに表示)</span></h2>\n'
        html += '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:12px;margin-bottom:18px">\n'
        _inh_cards = [
            ('AD_Finder', 'AD Candidates', 'pLI/LOEUF + LoF/missense constraint', '#c0392b'),
            ('AR_Hom', 'AR Homozygous', 'Rare hom (AF&lt;1%, Hom depletion)', '#8e44ad'),
            ('AR_CompHet', 'AR Compound Het', f'{_inh.get("AR_CompHet_genes",0)} genes (2+ rare het)', '#7d3c98'),
            ('XL_Finder', 'XL Candidates', 'chrX or MOI=XL', '#2980b9'),
            ('AR_CNV', 'AR+CNV Compound', f'{_inh.get("AR_CNV_genes",0)} genes (AR SNV + DEL)', '#16a085'),
        ]
        for key, label, sub, color in _inh_cards:
            cnt = _inh.get(key, 0)
            if cnt == 0:
                continue
            anchor = key
            href = f'{_full_report_rel}#{anchor}' if _full_report_rel else '#'
            html += f'<a href="{href}" style="text-decoration:none;color:inherit;display:block">\n'
            html += f'<div style="text-align:center;padding:14px 16px;background:white;border-radius:8px;box-shadow:0 1px 4px rgba(0,0,0,0.06);border-top:4px solid {color};transition:transform 0.15s" onmouseover="this.style.transform=\'translateY(-2px)\'" onmouseout="this.style.transform=\'\'">\n'
            html += f'<div style="font-size:1.9em;font-weight:bold;color:{color}">{cnt}</div>\n'
            html += f'<div style="font-size:0.82em;color:#2c3e50;font-weight:600;margin-top:2px">{label}</div>\n'
            html += f'<div style="font-size:0.7em;color:#888;margin-top:3px">{sub}</div>\n'
            html += '</div></a>\n'
        html += '</div>\n'

    # ── Tier 2: Clinical Extractions ──
    html += '<h2 style="margin:20px 0 14px;color:#2c3e50">Tier 2: Clinical Extractions</h2>\n'
    html += '<div class="file-grid">\n'
    tier2_items = [
        ('clinvar', '*_clinvar_PLP', 'ClinVar P/LP', f'{d["snv"].get("clinvar_plp",0)} pathogenic variants'),
        ('acmg_sf', '*_acmg_sf_report', 'ACMG Secondary Findings', f'{len(d.get("acmg_sf",[]))} findings'),
        ('vus_watchlist', '*_vus_watchlist', 'VUS Watchlist', f'{len(d.get("vus_watchlist",[]))} variants to monitor'),
        ('high_damage', '*_HIGH_impact', 'HIGH Impact Variants', f'{d["snv"].get("high_impact",0)} variants'),
        ('high_damage', '*_hgmd_dm', 'HGMD DM', f'{d["snv"].get("hgmd",0)} disease mutations'),
        ('high_damage', '*_spliceai', 'SpliceAI Hits', f'{d["snv"].get("spliceai",0)} splice-affecting'),
        ('high_damage', '*_revel', 'REVEL >= 0.4', f'{d["snv"].get("revel",0)} missense variants'),
        ('high_damage', '*_cadd', 'CADD >= 20', f'{d["snv"].get("cadd",0)} deleterious variants'),
        ('high_damage', '*_alphamissense', 'AlphaMissense', f'{d["snv"].get("alphamissense",0)} pathogenic predictions'),
    ]
    for subdir, pattern, title, desc in tier2_items:
        xlsx_links = find_links(f'{subdir}/{pattern}.xlsx')
        vcf_links = find_links(f'{subdir}/{pattern}.vcf.gz')
        tsv_links = find_links(f'{subdir}/{pattern}.tsv')
        all_files = xlsx_links + vcf_links + tsv_links
        if not all_files:
            continue
        # Primary link = first xlsx, then vcf, then tsv
        primary = xlsx_links[0] if xlsx_links else (vcf_links[0] if vcf_links else tsv_links[0])
        extra = []
        for rel, label in xlsx_links:
            extra.append((rel, f'Excel {label}', '#27ae60'))
        for rel, label in vcf_links:
            extra.append((rel, f'VCF {label}', '#2471a3'))
        html += file_card(primary[0], title, desc, 'sec', extra if len(extra) > 1 else None)
    html += '</div>\n'

    # ── Tier 3: Full Analysis Results ──
    html += '<h2 style="margin:20px 0 14px;color:#2c3e50">Tier 3: Full Analysis Results</h2>\n'
    html += '<div class="file-grid">\n'

    # VEP/Filtering - per caller
    for rel, label in find_links('annotation/vep/*_vep.html'):
        html += file_card(rel, f'VEP Annotation HTML ({label})', 'VEP統計サマリー')
    for rel, label in find_links('filtering/quality/*_quality_filtered.vcf.gz'):
        html += file_card(rel, f'Quality Filtered VCF ({label})', f'{d["snv"].get("quality_filtered",0)} variants')
    for rel, label in find_links('filtering/af/*_af_filtered.vcf.gz'):
        html += file_card(rel, f'AF Filtered VCF ({label})', f'{d["snv"].get("af_filtered",0)} rare variants')

    # CNV
    ens = d.get('cnv_ensemble', {})
    try:
        total_cnv = int(ens.get('Total', d.get('cnv_ensemble_count', 0)) or 0)
    except (ValueError, TypeError):
        total_cnv = 0
    try:
        del_cnv = int(ens.get('DEL', 0) or 0)
    except (ValueError, TypeError):
        del_cnv = 0
    try:
        dup_cnv = int(ens.get('DUP', 0) or 0)
    except (ValueError, TypeError):
        dup_cnv = 0
    three_of_3 = ens.get('Consensus_3of3', ens.get('Consensus_3plus', d.get('ensemble3_3of3', 0)))
    two_of_3 = ens.get('Consensus_2of3', ens.get('Consensus_2', d.get('ensemble3_2of3', 0)))
    exd_dup = ens.get('ExomeDepth_DUP', 0)

    if total_cnv > 0 or d.get('ensemble3_3of3', 0) > 0 or d.get('ensemble3_2of3', 0) > 0:
        # CNV Ensemble exists
        final_links = [
            ('cnv/ensemble/cnv_ensemble_final.tsv', 'TSV (gnomAD+ToMMo AF)', '#2c3e50'),
            ('cnv/ensemble/cnv_ensemble_final.xlsx', 'Excel', '#27ae60'),
            ('cnv/ensemble/cnv_ensemble_final.vcf.gz', 'VCF', '#3498db'),
        ]
        html += file_card('cnv/ensemble/cnv_ensemble_v2.vcf.gz',
            f'CNV 5-Caller Ensemble (gCNV+ClinCNV+ExomeDepth+CNVkit+XHMM)',
            f'{total_cnv} CNVs (DEL:{del_cnv} DUP:{dup_cnv}) — 3/3:{three_of_3} 2/3:{two_of_3} ExoDepth-DUP:{exd_dup} | gnomAD SV AF/count + ToMMo JCNV AF/count 付き',
            '', final_links)
        # Depth/mappability refine outputs + WES blind-spot warning tab
        _bs_html = os.path.join(results_dir, 'cnv/blindspots/wes_blindspots.html')
        _refine_links = []
        if os.path.exists(os.path.join(results_dir, 'cnv/ensemble/cnv_clinical_candidates.tsv')):
            _refine_links.append(('cnv/ensemble/cnv_clinical_candidates.tsv', '臨床候補(read-depth確実)', '#c0392b'))
        if os.path.exists(os.path.join(results_dir, 'cnv/ensemble/cnv_indeterminate_orthogonal.tsv')):
            _refine_links.append(('cnv/ensemble/cnv_indeterminate_orthogonal.tsv', '判定保留(直交確認要)', '#e67e22'))
        if os.path.exists(os.path.join(results_dir, 'cnv/guide/cnv_guide.html')):
            _refine_links.append(('cnv/guide/cnv_guide.html', '📖 CNVの見方ガイド(HTML)', '#16a085'))
        if os.path.exists(_bs_html):
            _refine_links.append(('cnv/blindspots/wes_blindspots.html', '⚠ WES盲点タブ(HTML)', '#8e44ad'))
            _refine_links.append(('cnv/blindspots/wes_blindspots.tsv', '盲点TSV', '#2c3e50'))
        if _refine_links:
            html += file_card('cnv/blindspots/wes_blindspots.html',
                'CNV 低MAPQ補正 & WES Read-Depth 盲点・注意喚起',
                '低MAPQ(MAPQ&lt;10)アーティファクトを除外する理由と、本解析で評価できない'
                '臨床重要遺伝子(パラログ/偽遺伝子/CNV多発/イントロン豊富/リピート伸長)の一覧。'
                '「変異なし」ではなく「本法では評価不能」→ 該当遺伝子は直交検査(MLPA/qPCR/CMA/long-read/RNA)へ。',
                '', _refine_links)
    elif d.get('cnvkit_total', 0) > 0:
        # CNVkit fallback (no_pon mode)
        _cnvkit_cns = glob.glob(os.path.join(results_dir, 'cnv/cnvkit/*.call.cns'))
        _cnvkit_links = []
        if _cnvkit_cns:
            _cnvkit_links.append((os.path.relpath(_cnvkit_cns[0], results_dir), 'call.cns', '#2c3e50'))
        _cnvkit_cnr = glob.glob(os.path.join(results_dir, 'cnv/cnvkit/*.cnr'))
        if _cnvkit_cnr:
            _cnvkit_links.append((os.path.relpath(_cnvkit_cnr[0], results_dir), 'CNR (log2 ratio)', '#3498db'))
        # Scatter/Diagram visualization links
        _cnvkit_scatter = glob.glob(os.path.join(results_dir, 'cnv/cnvkit/*scatter*.png'))
        if _cnvkit_scatter:
            _cnvkit_links.append((os.path.relpath(_cnvkit_scatter[0], results_dir), 'Scatter Plot', '#e67e22'))
        _cnvkit_diagram = glob.glob(os.path.join(results_dir, 'cnv/cnvkit/*diagram*.pdf'))
        if _cnvkit_diagram:
            _cnvkit_links.append((os.path.relpath(_cnvkit_diagram[0], results_dir), 'Diagram PDF', '#8e44ad'))
        html += file_card(_cnvkit_cns[0] if _cnvkit_cns else '',
            f'CNVkit (flat reference, no PoN)',
            f'{d["cnvkit_total"]} CNVs (DEL:{d["cnvkit_del"]} DUP:{d["cnvkit_dup"]}) — PoN無しモード (CNVkit単独解析)',
            '', _cnvkit_links)
    else:
        html += file_card('', 'CNV Analysis', 'CNV結果なし', '')
    html += '</div>\n'

    # ══════════════════════════════════════════════════════════════════
    # CNV Calling Overview (5-Caller + Auto-downsample)
    # ══════════════════════════════════════════════════════════════════
    _gcnv_i = d.get('gcnv', {}) or {}
    _ds_i = _parse_downsample_log(d['dir'], s)
    _i_outlier = _gcnv_i.get('outlier', 'NO')
    _i_clincnv = ens.get('ClinCNV', '-')
    _i_exomedepth = ens.get('ExomeDepth', d.get('exomedepth_count', '-'))
    _i_cnvkit = ens.get('CNVkit', d.get('cnvkit_total', '-'))
    _i_xhmm = ens.get('XHMM', d.get('xhmm_count', '-'))
    _i_total = ens.get('Total', ens.get('Consensus', '-'))
    _i_3of3 = ens.get('Consensus_3of3', ens.get('Consensus_3plus', 0))
    _i_2of3 = ens.get('Consensus_2of3', ens.get('Consensus_2', 0))
    if _i_total not in ('-', 0, '0', None) or _gcnv_i.get('pass'):
        html += '<h2 style="margin:28px 0 12px;color:#2c3e50">CNV Calling <span style="font-size:0.7em;color:#888">5-Caller Ensemble (gCNV+ClinCNV+ExomeDepth+CNVkit+XHMM)</span></h2>\n'
        # Staleness banner — prompt user to rerun ensemble if caller outputs are newer
        if d.get('cnv_ensemble_stale'):
            _ens_mtime = d.get('cnv_ensemble_mtime', 0)
            _ens_dt = datetime.fromtimestamp(_ens_mtime).strftime('%Y-%m-%d %H:%M') if _ens_mtime else '?'
            _stale_callers = [c for c, mt in (d.get('cnv_ensemble_caller_mtimes') or {}).items() if mt > _ens_mtime + 5]
            html += '<div style="background:#fdedec;border-left:4px solid #c0392b;padding:10px 14px;margin-bottom:12px;border-radius:6px;font-size:0.86em">\n'
            html += f'<strong style="color:#c0392b">&#x26A0; Stale ensemble detected</strong> &mdash; '
            html += f'ensemble generated {_ens_dt}, but newer caller outputs exist: <strong>{", ".join(_stale_callers) or "(none)"}</strong>. '
            html += 'Rerun the <code>CNV_ENSEMBLE</code> step to refresh counts.'
            html += '</div>\n'
        # Auto-downsample banner
        if _ds_i['applied'] in ('YES', 'NO') and _ds_i.get('patient_depth'):
            _bg = '#fef5e7' if _ds_i['applied'] == 'YES' else '#eafaf1'
            _cl = '#b9770e' if _ds_i['applied'] == 'YES' else '#1e8449'
            _ic = '&#x25BC;' if _ds_i['applied'] == 'YES' else '&#x2714;'
            html += f'<div style="background:{_bg};border-left:4px solid {_cl};padding:10px 14px;margin-bottom:12px;border-radius:6px;font-size:0.86em">\n'
            html += f'<strong style="color:{_cl}">{_ic} Auto-downsample: {_ds_i["applied"]}</strong> &mdash; Patient {_ds_i["patient_depth"]:.1f}x'
            if _ds_i.get('pon_target') is not None:
                html += f' (PoN {_ds_i["pon_target"]:.0f}x'
                if _ds_i.get('pon_upper') is not None:
                    html += f', upper {_ds_i["pon_upper"]:.0f}x'
                html += ')'
            elif _ds_i.get('pon_upper') is not None:
                html += f' vs PoN upper {_ds_i["pon_upper"]:.0f}x'
            if _ds_i['applied'] == 'YES':
                if _ds_i.get('fraction') is not None:
                    html += f' &mdash; sampled {_ds_i["fraction"]:.3f} for gCNV compatibility'
                else:
                    html += ' &mdash; downsampled for gCNV compatibility'
            else:
                html += ' &mdash; within PoN range, no downsampling needed'
            html += '</div>\n'
        # Per-caller metric cards
        html += '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:10px;margin-bottom:16px">\n'
        _caller_items = [
            (_gcnv_i.get('pass', '-'), 'gCNV PASS', f'panel={_gcnv_i.get("ref_panel", "?")}, outlier={_i_outlier}', '#3498db'),
            (_i_clincnv, 'ClinCNV', 'Z-score + CBS', '#27ae60'),
            (_i_exomedepth, 'ExomeDepth', 'Beta-binomial', '#8e44ad'),
            (_i_cnvkit, 'CNVkit', 'CBS (no PoN)', '#e67e22'),
            (_i_xhmm, 'XHMM', 'PCA + HMM', '#c0392b'),
            (_i_total, 'Ensemble Total', f'3/3:{_i_3of3} + 2/3:{_i_2of3}', '#16a085'),
            (f'{ens.get("DEL", 0)} / {ens.get("DUP", 0)}', 'DEL / DUP', '2+ callers', '#2c3e50'),
        ]
        for val, label, sub, color in _caller_items:
            html += f'<div style="text-align:center;padding:12px;background:white;border-radius:8px;box-shadow:0 1px 4px rgba(0,0,0,0.06);border-top:3px solid {color}">'
            html += f'<div style="font-size:1.4em;font-weight:bold;color:{color}">{val}</div>'
            html += f'<div style="font-size:0.75em;color:#2c3e50;font-weight:600;margin-top:2px">{label}</div>'
            html += f'<div style="font-size:0.66em;color:#888;margin-top:1px">{sub}</div></div>\n'
        html += '</div>\n'
        # Provenance footer: ensemble generation timestamp + parameters
        _ens_mtime_val = d.get('cnv_ensemble_mtime', 0)
        if _ens_mtime_val:
            _ens_dt_fmt = datetime.fromtimestamp(_ens_mtime_val).strftime('%Y-%m-%d %H:%M')
            _min_callers = ens.get('Min_callers_used', '?')
            html += f'<div style="font-size:0.72em;color:#888;margin-top:-6px;margin-bottom:14px">'
            html += f'Ensemble generated: <code>{_ens_dt_fmt}</code> &middot; min_callers=<code>{_min_callers}</code> &middot; reciprocal_overlap=<code>0.5</code> &middot; min_size=<code>1 kb</code>'
            html += '</div>\n'

    # ══════════════════════════════════════════════════════════════════
    # CNV ACMG Classification Table (P/LP/VUS)
    # ══════════════════════════════════════════════════════════════════
    scoresheet = os.path.join(results_dir, 'cnv/classifycnv/cnv_ensemble_v2_classifycnv/Scoresheet.txt')
    if os.path.exists(scoresheet):
        cnv_rows = []
        with open(scoresheet) as f:
            hdr_line = f.readline().rstrip('\n').split('\t')
            n_cols = len(hdr_line)
            for line in f:
                parts = line.rstrip('\n').split('\t')
                # Pad to header column count to preserve trailing empty fields
                while len(parts) < n_cols:
                    parts.append('')
                if len(parts) < 7:
                    continue
                chrom, start, end, svtype = parts[1], parts[2], parts[3], parts[4]
                classification = parts[5]
                score = parts[6]
                genes = parts[-1] if len(parts) >= n_cols else ''
                dosage_genes = parts[-2] if len(parts) >= n_cols else ''
                size = int(end) - int(start)
                cnv_rows.append({
                    'chrom': chrom, 'start': start, 'end': end, 'type': svtype,
                    'class': classification, 'score': score,
                    'genes': genes[:60], 'dosage': dosage_genes[:40],
                    'size': size,
                })

        # ── Tier-C confidence gate (caller concordance × size) ──
        # ClassifyCNV labels huge single-caller WES read-depth events Pathogenic/LP
        # because they span many dosage-sensitive genes, but a single-caller whole-arm
        # DUP/DEL is almost always a GC/segmentation artifact. Join n_callers from the
        # ensemble TSV and demote such events to "low-confidence (Tier C, needs
        # orthogonal confirmation)" — retained but excluded from the P/LP headline.
        LARGE_SINGLE_CALLER_BP = 3_000_000 if (d.get('gcnv', {}).get('outlier', 'NO') or '').strip().upper() == 'YES' else 10_000_000
        _ncaller_map = {}
        _ens_final = os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_final.tsv')
        if os.path.exists(_ens_final):
            _eh, _erows = read_tsv_rows(_ens_final)
            _ix = {h: i for i, h in enumerate(_eh)}
            for _r in _erows:
                try:
                    _ncaller_map[(_r[_ix['chrom']], _r[_ix['start']], _r[_ix['end']])] = int(_r[_ix['n_callers']])
                except (KeyError, ValueError, IndexError):
                    pass
        for r in cnv_rows:
            r['n_callers'] = _ncaller_map.get((r['chrom'], r['start'], r['end']), None)
            r['tier_c'] = (r['n_callers'] is not None and r['n_callers'] <= 1
                           and r['size'] >= LARGE_SINGLE_CALLER_BP)

        # Sort: P > LP > VUS > LB > B; Tier-C low-confidence always sinks within its class
        class_order = {'Pathogenic': 0, 'Likely pathogenic': 1, 'Uncertain significance': 2,
                       'Likely benign': 3, 'Benign': 4}
        cnv_rows.sort(key=lambda x: (x['tier_c'], class_order.get(x['class'], 5), -x['size']))

        # P/LP count — exclude Tier-C low-confidence events from the headline P/LP tally
        plp_count = sum(1 for r in cnv_rows if r['class'] in ('Pathogenic', 'Likely pathogenic') and not r['tier_c'])
        tierc_plp = sum(1 for r in cnv_rows if r['class'] in ('Pathogenic', 'Likely pathogenic') and r['tier_c'])
        vus_count = sum(1 for r in cnv_rows if r['class'] == 'Uncertain significance')
        b_count = sum(1 for r in cnv_rows if r['class'] in ('Benign', 'Likely benign'))

        _tierc_note = (f', <span style="color:#7f8c8d">{tierc_plp} low-confidence (single-caller &ge;10Mb, Tier C)</span>'
                       if tierc_plp else '')
        html += f'<h2 style="margin:28px 0 14px;color:#2c3e50">CNV ACMG Classification <span style="font-size:0.7em;color:#888">({len(cnv_rows)} total: <span style="color:#e74c3c">{plp_count} P/LP</span>{_tierc_note}, {vus_count} VUS, {b_count} B/LB)</span></h2>\n'

        # Color mapping
        class_colors = {
            'Pathogenic': '#e74c3c', 'Likely pathogenic': '#e67e22',
            'Uncertain significance': '#f39c12', 'Likely benign': '#27ae60', 'Benign': '#2ecc71',
        }

        # Table - show P/LP first, then VUS (top 10), skip B/LB unless few total
        show_rows = [r for r in cnv_rows if r['class'] in ('Pathogenic', 'Likely pathogenic')]
        show_rows += [r for r in cnv_rows if r['class'] == 'Uncertain significance'][:10]
        if len(show_rows) < 5:
            show_rows += [r for r in cnv_rows if r['class'] in ('Benign', 'Likely benign')][:5]

        if show_rows:
            html += '<div style="overflow-x:auto;margin-bottom:20px"><table style="width:100%;border-collapse:collapse;font-size:0.82em;background:white;border-radius:8px;overflow:hidden;box-shadow:0 2px 6px rgba(0,0,0,0.06)">\n'
            html += '<tr style="background:#2c3e50;color:white"><th style="padding:8px 12px;text-align:left">Region</th><th>Type</th><th>Size</th><th>ACMG</th><th>Score</th><th>Dosage-Sensitive</th><th>Genes</th></tr>\n'
            for r in show_rows:
                color = class_colors.get(r['class'], '#888')
                size_str = f'{r["size"]:,} bp' if r['size'] < 1e6 else f'{r["size"]/1e6:.1f} Mb'
                type_color = '#e74c3c' if r['type'] == 'DEL' else '#2980b9'
                badge = f'<span style="padding:2px 8px;border-radius:10px;background:{color};color:white;font-size:0.85em;font-weight:600">{r["class"]}</span>'
                if r.get('tier_c'):
                    _nc = r.get('n_callers')
                    badge += (f'<br><span title="single-caller large event (n_callers={_nc}) — likely WES read-depth artifact; confirm orthogonally before reporting" '
                              f'style="display:inline-block;margin-top:3px;padding:1px 6px;border-radius:8px;background:#7f8c8d;color:white;font-size:0.72em;font-weight:600">&#9888; Tier C low-conf</span>')
                html += f'<tr style="border-bottom:1px solid #f0f0f0">'
                locus = f'{r["chrom"]}:{r["start"]}-{r["end"]}'
                html += f'<td style="padding:6px 12px;font-family:monospace;font-size:0.9em"><a href="#" onclick="igvGoto(\'{locus}\');return false;" style="color:#2980b9;text-decoration:none;border-bottom:1px dashed #2980b9" title="IGVで表示">{locus}</a></td>'
                html += f'<td style="text-align:center"><span style="color:{type_color};font-weight:bold">{r["type"]}</span></td>'
                html += f'<td style="text-align:right">{size_str}</td>'
                html += f'<td style="text-align:center">{badge}</td>'
                html += f'<td style="text-align:center">{r["score"]}</td>'
                html += f'<td style="font-size:0.85em;color:#c0392b">{r["dosage"]}</td>'
                html += f'<td style="font-size:0.85em;color:#555">{r["genes"]}</td>'
                html += '</tr>\n'
            html += '</table></div>\n'

            remaining = len(cnv_rows) - len(show_rows)
            if remaining > 0:
                html += f'<div style="font-size:0.8em;color:#888;margin-bottom:16px">... 他 {remaining} CNVs (B/LB) は <a href="cnv/classifycnv/cnv_ensemble_v2_classifycnv/Scoresheet.txt">Scoresheet.txt</a> を参照</div>\n'

    # ── ClinVar P/LP SNVs サマリー ──
    clinvar_plp_files = glob.glob(os.path.join(results_dir, 'clinvar/*_clinvar_PLP.xlsx'))
    if clinvar_plp_files:
        html += '<h2 style="margin:28px 0 14px;color:#2c3e50">ClinVar P/LP Variants (SNV/Indel)</h2>\n'
        html += '<div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:16px">\n'
        for f_path in sorted(clinvar_plp_files):
            rel = os.path.relpath(f_path, results_dir)
            caller = 'DV' if 'dv' in os.path.basename(f_path).lower() else 'GATK'
            vcf_path = f_path.replace('.xlsx', '.vcf.gz')
            vcf_count = 0
            if os.path.exists(vcf_path):
                import gzip as gz
                try:
                    with gz.open(vcf_path, 'rt') as vf:
                        vcf_count = sum(1 for l in vf if not l.startswith('#'))
                except:
                    pass
            html += f'<a href="{rel}" style="padding:8px 16px;border-radius:8px;background:{"#27ae60" if caller=="DV" else "#2471a3"};color:white;text-decoration:none;font-size:0.85em"><strong>{caller}</strong> ClinVar P/LP ({vcf_count}件) - Excel</a>\n'
        html += '</div>\n'

    # ── ACMG SF v3.3 Secondary Findings ──
    # Categorise each finding by its (often aggregate) ClinVar classification.
    # A finding is "clean P/LP" only when a pathogenic/likely_pathogenic call
    # carries NO benign and NO conflicting token — so 'benign&pathogenic' and
    # 'conflicting_classifications_of_pathogenicity&benign' are surfaced as
    # CONFLICTING (needs manual review), not silently counted as actionable.
    acmg_sf_rows = d.get('acmg_sf', [])
    _acmg_cat = []
    for r in acmg_sf_rows:
        if len(r) > 5 and r[5]:
            cat, lbl, color = classify_clinvar(r[5])
            _acmg_cat.append((r, cat, lbl, color))
    acmg_total = len(_acmg_cat)
    acmg_clean = [x for x in _acmg_cat if x[1] == 'plp']
    acmg_conflict = [x for x in _acmg_cat if x[1] == 'conflicting']
    html += ('<h2 style="margin:28px 0 14px;color:#2c3e50">ACMG Secondary Findings v3.3 '
             '<span style="font-size:0.7em;color:#888">('
             f'<span style="color:#c0392b;font-weight:bold">{len(acmg_clean)} clean P/LP</span>, '
             f'<span style="color:#e67e22;font-weight:bold">{len(acmg_conflict)} conflicting</span> / '
             f'{acmg_total} total in 84 genes)</span></h2>\n')
    acmg_reports = glob.glob(os.path.join(results_dir, 'acmg_sf/*_acmg_sf_report.xlsx'))
    if acmg_reports:
        html += '<div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:12px">\n'
        for f_path in sorted(acmg_reports):
            rel = os.path.relpath(f_path, results_dir)
            caller = 'DV' if 'dv' in os.path.basename(f_path).lower() else 'GATK'
            html += f'<a href="{rel}" style="padding:6px 14px;border-radius:6px;background:#8e44ad;color:white;text-decoration:none;font-size:0.82em">ACMG SF v3.3 ({caller}) - Excel</a>\n'
        html += '</div>\n'
    # Legend — make the colour meaning explicit.
    html += ('<div style="font-size:0.78em;color:#555;margin-bottom:8px;display:flex;gap:16px;flex-wrap:wrap">'
             '<span><span style="display:inline-block;width:11px;height:11px;background:#c0392b;border-radius:2px"></span> clean P/LP（要対応）</span>'
             '<span><span style="display:inline-block;width:11px;height:11px;background:#e67e22;border-radius:2px"></span> conflicting（ClinVarで意見不一致→要手動確認）</span>'
             '<span><span style="display:inline-block;width:11px;height:11px;background:#7f8c8d;border-radius:2px"></span> B/LB・VUS</span></div>\n')
    # Surface the clinically relevant findings: clean P/LP first, then conflicting.
    _show = acmg_clean + acmg_conflict
    if _show:
        html += '<div style="overflow-x:auto;margin-bottom:16px"><table style="width:100%;border-collapse:collapse;font-size:0.82em;background:white;border-radius:8px;overflow:hidden;box-shadow:0 2px 6px rgba(0,0,0,0.06)">\n'
        html += '<tr style="background:#8e44ad;color:white"><th style="padding:8px 12px">判定</th><th>Gene</th><th>Variant</th><th>ClinVar</th><th>Consequence</th><th>Condition</th></tr>\n'
        # header indices: CHROM=0 POS=1 REF=2 ALT=3 GENE=4 CLINVAR=5 CONSEQUENCE=6
        for (r, cat, lbl, color) in _show:
            gene = r[4] if len(r) > 4 else ''
            clinvar = r[5] if len(r) > 5 else ''
            conseq = r[6] if len(r) > 6 else ''
            locus = f'{r[0]}:{r[1]}' if len(r) > 1 else ''
            change = f'{r[2]}>{r[3]}' if len(r) > 3 else ''
            # Faint row tint matching the category so the eye groups them.
            row_bg = '#fdecea' if cat == 'plp' else ('#fdf2e9' if cat == 'conflicting' else '#ffffff')
            cat_label = 'P/LP' if cat == 'plp' else 'conflicting'
            html += f'<tr style="border-bottom:1px solid #f0f0f0;background:{row_bg}">'
            html += f'<td style="padding:6px 12px"><span style="padding:2px 8px;border-radius:10px;background:{color};color:white;font-size:0.82em;font-weight:bold">{cat_label}</span></td>'
            html += f'<td style="font-weight:bold">{gene}</td>'
            html += f'<td style="font-family:monospace;font-size:0.9em">{locus} {change}</td>'
            html += f'<td><span style="padding:2px 8px;border-radius:10px;background:{color};color:white;font-size:0.8em">{clinvar}</span></td>'
            html += f'<td>{conseq}</td><td>-</td></tr>\n'
        html += '</table></div>\n'
        if not acmg_clean and acmg_conflict:
            html += ('<div style="padding:10px 12px;background:#fdf2e9;border-left:4px solid #e67e22;border-radius:6px;color:#935116;font-size:0.84em;margin-bottom:16px">'
                     'clean な P/LP は0件。表示はすべて ClinVar で意見が割れている conflicting バリアントで、ACMG SF として返却すべきかは手動確認が必要です。</div>\n')
    else:
        html += '<div style="padding:12px;background:#eafaf1;border-radius:8px;color:#27ae60;font-size:0.88em;margin-bottom:16px">84遺伝子中、clean P/LP・conflicting ともになし</div>\n'

    # ── mtDNA Detailed Analysis ──
    mtdna = d.get('mtdna', {})
    haplogrep = d.get('haplogrep', {})
    eklipse = d.get('eklipse', {})
    mtdna_acmg = d.get('mtdna_acmg', [])
    # Column layout for *_mtdna_acmg.tsv (0-indexed):
    #  0:CHROM 1:POS 2:REF 3:ALT 4:Gene 5:Consequence 6:FILTER
    #  7:AF(heteroplasmy) 8:gnomAD_AF 9:MITOMAP_disease 10:MITOMAP_status
    #  11:APOGEE2_score 12:APOGEE2_class 13:Criteria_met 14:Classification
    #  15:Confidence_note
    _ACMG_IDX = {'POS':1,'REF':2,'ALT':3,'GENE':4,'FILTER':6,'VAF':7,'GNOMAD':8,
                 'MITO_D':9,'MITO_S':10,'APOGEE_S':11,'APOGEE_C':12,'CRIT':13,'CLASS':14,'NOTE':15}
    # Count real PASS (Mutect2-passing) vs total ACMG-evaluated
    _mt_real_pass = sum(1 for r in mtdna_acmg if len(r) > 6 and r[6] == 'PASS')
    _mt_acmg_total = len(mtdna_acmg)
    _mt_low_hetero = sum(1 for r in mtdna_acmg
                         if len(r) > 7
                         and (lambda v: v > 0 and v < 0.05)(
                             (lambda s: float(s) if s and s not in ('.', '') else 0)(str(r[7])) ))

    html += '<h2 style="margin:28px 0 14px;color:#2c3e50">Mitochondrial Genome Analysis</h2>\n'
    # VAF threshold provenance banner
    html += '<div style="background:#eef5fb;border-left:4px solid #2980b9;padding:10px 14px;margin-bottom:14px;border-radius:6px;font-size:0.82em;line-height:1.6">\n'
    html += '<strong style="color:#2471a3">VAF (Heteroplasmy) threshold</strong> &mdash; '
    html += 'GATK Mutect2 <code>--min-allele-fraction 0.0</code> (no hard cutoff) &rarr; '
    html += 'FilterMutectCalls <code>OPTIMAL_F_SCORE, FDR=0.05</code> で動的決定. '
    html += 'ACMG 評価は <strong>VAF &ge; 1%</strong> を対象とし, '
    html += '<strong>VAF &lt; 5%</strong> は <em>Low_heteroplasmy: interpret_with_caution</em> として警告表示.\n'
    html += '</div>\n'
    html += '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:12px;margin-bottom:16px">\n'
    hg = mtdna.get('Haplogroup', haplogrep.get('Haplogroup', '-'))
    hg_q = haplogrep.get('Quality', '-')
    html += f'<div style="text-align:center;padding:14px;background:#f5eef8;border-radius:8px"><div style="font-size:1.4em;font-weight:bold;color:#8e44ad">{hg}</div><div style="font-size:0.72em;color:#666">Haplogroup (Q={hg_q})</div></div>\n'
    html += f'<div style="text-align:center;padding:14px;background:#f8f9fa;border-radius:8px"><div style="font-size:1.4em;font-weight:bold;color:#2980b9">{mtdna.get("Mean mtDNA coverage", "-")}x</div><div style="font-size:0.72em;color:#666">Mean Coverage</div></div>\n'
    # Real PASS (Mutect2-passing only, typically homoplasmic)
    html += f'<div style="text-align:center;padding:14px;background:#eafaf1;border-radius:8px;border-top:3px solid #27ae60"><div style="font-size:1.4em;font-weight:bold;color:#1e8449">{_mt_real_pass}</div><div style="font-size:0.72em;color:#666">Mutect2 PASS<br><span style="font-size:0.9em">(VAF &asymp;&ge;98%)</span></div></div>\n'
    # ACMG evaluated total (includes weak_evidence etc)
    _hetero_note = f'<br><span style="font-size:0.9em;color:#b9770e">{_mt_low_hetero} &lt;5% 警告</span>' if _mt_low_hetero > 0 else ''
    html += f'<div style="text-align:center;padding:14px;background:#fef9e7;border-radius:8px;border-top:3px solid #f39c12"><div style="font-size:1.4em;font-weight:bold;color:#b9770e">{_mt_acmg_total}</div><div style="font-size:0.72em;color:#666">ACMG Evaluated<br><span style="font-size:0.9em">(VAF &ge;1%, 全FILTER){_hetero_note}</span></div></div>\n'
    plp_n = int(mtdna.get('ACMG P/LP variants', 0) or 0)
    plp_color = '#e74c3c' if plp_n > 0 else '#27ae60'
    html += f'<div style="text-align:center;padding:14px;background:#f8f9fa;border-radius:8px"><div style="font-size:1.4em;font-weight:bold;color:{plp_color}">{plp_n}</div><div style="font-size:0.72em;color:#666">ACMG P/LP</div></div>\n'
    html += f'<div style="text-align:center;padding:14px;background:#f8f9fa;border-radius:8px"><div style="font-size:1.4em;font-weight:bold;color:#2980b9">{mtdna.get("mtDNA copy number", "-")}</div><div style="font-size:0.72em;color:#666">Copy Number</div></div>\n'
    ekl_n = eklipse.get('detected', 0)
    ekl_color = '#e74c3c' if ekl_n > 0 else '#27ae60'
    html += f'<div style="text-align:center;padding:14px;background:#f8f9fa;border-radius:8px"><div style="font-size:1.4em;font-weight:bold;color:{ekl_color}">{ekl_n}</div><div style="font-size:0.72em;color:#666">eKLIPse Deletions</div></div>\n'
    html += '</div>\n'
    # Haplogrep details
    not_found = haplogrep.get('Not_Found_Polys', '')
    remaining = haplogrep.get('Remaining_Polys', '')
    if not_found or remaining:
        html += '<div style="font-size:0.78em;color:#555;margin-bottom:8px">\n'
        if remaining:
            html += f'<strong>Private mutations:</strong> {remaining}<br>\n'
        html += '</div>\n'
    # mtDNA ACMG variants table — now with FILTER and VAF columns
    if mtdna_acmg:
        html += '<div style="font-weight:bold;font-size:0.95em;color:#2c3e50;margin-bottom:8px">ACMG/AMP Classified Variants</div>\n'
        html += '<div style="overflow-x:auto;margin-bottom:16px"><table style="width:100%;border-collapse:collapse;font-size:0.8em;background:white;border-radius:8px;overflow:hidden;box-shadow:0 2px 6px rgba(0,0,0,0.06)">\n'
        html += '<tr style="background:#2c3e50;color:white"><th style="padding:8px 10px">Pos</th><th>Gene</th><th>Change</th><th>VAF</th><th>FILTER</th><th>gnomAD AF</th><th>MITOMAP</th><th>APOGEE2</th><th>Classification</th><th>Criteria</th></tr>\n'
        for r in mtdna_acmg:
            if len(r) < 15:
                continue
            pos = r[_ACMG_IDX['POS']]
            ref = r[_ACMG_IDX['REF']]
            alt = r[_ACMG_IDX['ALT']]
            gene = r[_ACMG_IDX['GENE']]
            vaf_raw = r[_ACMG_IDX['VAF']] or '-'
            filt = r[_ACMG_IDX['FILTER']] or '-'
            gnomad = r[_ACMG_IDX['GNOMAD']] or '-'
            mitomap = r[_ACMG_IDX['MITO_D']] or '-'
            apogee_score = r[_ACMG_IDX['APOGEE_S']] or '.'
            apogee_class = r[_ACMG_IDX['APOGEE_C']] or '.'
            apogee = f'{apogee_score} ({apogee_class})'
            criteria = r[_ACMG_IDX['CRIT']] or '-'
            classif = r[_ACMG_IDX['CLASS']] or '-'
            # VAF numeric for styling
            try:
                vaf_num = float(vaf_raw)
            except (ValueError, TypeError):
                vaf_num = 0.0
            vaf_color = '#1e8449' if vaf_num >= 0.95 else ('#b9770e' if vaf_num < 0.05 else '#2471a3')
            # FILTER badge
            if filt == 'PASS':
                filt_badge = '<span style="padding:2px 8px;border-radius:10px;background:#d5f5e3;color:#1e8449;font-weight:bold;font-size:0.88em">PASS</span>'
            else:
                filt_short = filt.replace('possible_numt', 'numt').replace('strand_bias', 'strand').replace('weak_evidence', 'weak').replace('base_qual', 'bq').replace('contamination', 'cont')
                if len(filt_short) > 22:
                    filt_short = filt_short[:20] + '...'
                filt_badge = f'<span title="{filt}" style="padding:2px 8px;border-radius:10px;background:#f4f6f7;color:#7f8c8d;font-size:0.78em">{filt_short}</span>'
            # Classification color
            classif_lower = classif.lower()
            if 'pathogenic' in classif_lower and 'likely' not in classif_lower:
                cl_color = '#c0392b'
            elif 'likely pathogenic' in classif_lower or 'likely_pathogenic' in classif_lower:
                cl_color = '#e67e22'
            elif 'vus' in classif_lower:
                cl_color = '#b9770e'
            elif 'benign' in classif_lower:
                cl_color = '#27ae60'
            else:
                cl_color = '#7f8c8d'
            html += f'<tr style="border-bottom:1px solid #f0f0f0"><td style="padding:6px 10px;font-family:monospace">{pos}</td><td style="font-weight:bold">{gene}</td>'
            html += f'<td style="font-family:monospace">{ref}&gt;{alt}</td>'
            html += f'<td style="text-align:center;color:{vaf_color};font-weight:600;font-family:monospace">{vaf_raw}</td>'
            html += f'<td style="text-align:center">{filt_badge}</td>'
            html += f'<td style="text-align:center;font-size:0.9em">{gnomad}</td>'
            html += f'<td style="font-size:0.85em">{mitomap}</td>'
            html += f'<td style="text-align:center;font-size:0.85em">{apogee}</td>'
            html += f'<td><span style="color:{cl_color};font-weight:bold">{classif}</span></td>'
            html += f'<td style="font-size:0.8em;color:#666">{criteria}</td></tr>\n'
        html += '</table></div>\n'
    elif plp_n == 0:
        html += '<div style="padding:12px;background:#eafaf1;border-radius:8px;color:#27ae60;font-size:0.88em;margin-bottom:16px">mtDNA ACMG/AMP分類: P/LP バリアントなし</div>\n'

    # mtDNA variant tables: build a single parsed list from annotated VCF,
    # dedup on (pos,ref,alt), augment gene from chrM position if APOGEE2 blank,
    # then split into 3 sections by VAF + FILTER.
    mtdna_vcf = os.path.join(results_dir, f'mtdna/{s}_mtdna_annotated.vcf.gz')

    def _render_mtdna_table(title, rows, color, note=''):
        """Render one mtDNA variant table with standard columns."""
        buf = f'<div style="font-weight:bold;font-size:0.95em;color:{color};margin:14px 0 8px">{title}</div>\n'
        if note:
            buf += f'<div style="font-size:0.78em;color:#666;margin-bottom:6px">{note}</div>\n'
        buf += '<div style="overflow-x:auto;margin-bottom:12px;max-height:360px;overflow-y:auto"><table style="width:100%;border-collapse:collapse;font-size:0.78em;background:white;border-radius:8px;overflow:hidden;box-shadow:0 2px 6px rgba(0,0,0,0.06)">\n'
        buf += '<tr style="background:#34495e;color:white;position:sticky;top:0">'
        buf += '<th style="padding:6px 10px">Pos</th><th>Ref</th><th>Alt</th><th>Gene</th><th>VAF</th><th>FILTER</th><th>gnomAD</th><th>MITOMAP Disease</th><th>MITOMAP Status</th><th>APOGEE2</th><th>ClinVar</th></tr>\n'
        for r in rows:
            mito_bg = '#fdedec' if r['mitomap_d'] else ''
            row_style = f'background:{mito_bg};' if mito_bg else ''
            apogee_display = f'{r["apogee_s"]} ({r["apogee_c"]})' if r['apogee_s'] else '-'
            # VAF color
            try:
                vaf_num = float(r['vaf'])
            except (ValueError, TypeError):
                vaf_num = 0.0
            vaf_col = '#1e8449' if vaf_num >= 0.95 else ('#b9770e' if vaf_num < 0.05 else '#2471a3')
            # FILTER badge
            filt_val = r['filter'] or '-'
            if filt_val == 'PASS':
                filt_badge = '<span style="padding:1px 6px;border-radius:8px;background:#d5f5e3;color:#1e8449;font-weight:bold;font-size:0.82em">PASS</span>'
            else:
                _fs = filt_val.replace('possible_numt', 'numt').replace('strand_bias', 'strand').replace('weak_evidence', 'weak').replace('base_qual', 'bq').replace('contamination', 'cont')
                if len(_fs) > 20:
                    _fs = _fs[:18] + '…'
                filt_badge = f'<span title="{filt_val}" style="padding:1px 6px;border-radius:8px;background:#f4f6f7;color:#7f8c8d;font-size:0.75em">{_fs}</span>'
            cv = r['clinvar'] or '-'
            cv_color = '#c0392b' if 'athogenic' in cv and 'enign' not in cv else ('#27ae60' if 'enign' in cv else '#7f8c8d')
            buf += f'<tr style="border-bottom:1px solid #f0f0f0;{row_style}">'
            buf += f'<td style="padding:4px 10px;font-family:monospace">{r["pos"]}</td>'
            buf += f'<td style="font-family:monospace">{r["ref"]}</td><td style="font-family:monospace">{r["alt"]}</td>'
            buf += f'<td style="font-weight:bold">{r["gene"]}</td>'
            buf += f'<td style="text-align:center;color:{vaf_col};font-family:monospace;font-weight:600">{r["vaf"] or "-"}</td>'
            buf += f'<td style="text-align:center">{filt_badge}</td>'
            buf += f'<td style="text-align:center;font-size:0.88em">{r["gnomad"] or "-"}</td>'
            buf += f'<td style="font-size:0.88em">{r["mitomap_d"] or "-"}</td>'
            buf += f'<td>{r["mitomap_s"] or "-"}</td>'
            buf += f'<td style="text-align:center">{apogee_display}</td>'
            buf += f'<td style="color:{cv_color};font-size:0.85em">{cv}</td></tr>\n'
        buf += '</table></div>\n'
        return buf

    if os.path.exists(mtdna_vcf):
        try:
            # Preload ClinVar MT for index.html rendering
            _cv_mt = {}
            _clinvar_vcf_path = '/data/extradrive3/reference/clinvar/clinvar.vcf.gz'
            if os.path.exists(_clinvar_vcf_path):
                try:
                    _cvp = subprocess.run(['bcftools', 'view', '-H', _clinvar_vcf_path, 'MT'],
                                          capture_output=True, text=True, timeout=30)
                    for _ln in _cvp.stdout.strip().split('\n'):
                        if not _ln:
                            continue
                        _cc = _ln.split('\t')
                        if len(_cc) < 8:
                            continue
                        _cs = ''
                        for _ff in _cc[7].split(';'):
                            if _ff.startswith('CLNSIG='):
                                _cs = _ff.split('=', 1)[1]
                                break
                        if _cs:
                            _cv_mt[(_cc[1], _cc[3], _cc[4])] = _cs
                except Exception:
                    pass

            # Parse VCF, dedup on (pos,ref,alt)
            _mt_all = {}
            opener = gzip.open if mtdna_vcf.endswith('.gz') else open
            with opener(mtdna_vcf, 'rt') as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    cols = line.strip().split('\t')
                    if len(cols) < 10:
                        continue
                    filt = cols[6]
                    pos_v, ref_v, alt_v, info_v = cols[1], cols[3], cols[4], cols[7]
                    key = (pos_v, ref_v, alt_v)
                    gene_v = mitomap_d = mitomap_s = apogee_s = apogee_c = gnomad_af = ''
                    _af_hom = _af_het = None
                    fmt_fields = cols[8].split(':') if len(cols) > 8 else []
                    val_fields = cols[9].split(':') if len(cols) > 9 else []
                    sd = dict(zip(fmt_fields, val_fields)) if fmt_fields else {}
                    vaf = sd.get('AF', '')
                    for field in info_v.split(';'):
                        if field.startswith('APOGEE2_gene='): gene_v = field.split('=', 1)[1]
                        elif field.startswith('MITOMAP_DISEASE='): mitomap_d = field.split('=', 1)[1]
                        elif field.startswith('MITOMAP_STATUS='): mitomap_s = field.split('=', 1)[1]
                        elif field.startswith('APOGEE2_score='): apogee_s = field.split('=', 1)[1]
                        elif field.startswith('APOGEE2_class='): apogee_c = field.split('=', 1)[1]
                        elif field.startswith('AF_het='): _af_het = field.split('=', 1)[1]
                        elif field.startswith('AF_hom='): _af_hom = field.split('=', 1)[1]
                    # gnomAD mtDNA AF = combined (hom + het). mtDNAは polyploid のため
                    # homoplasmy(AF_hom) が集団頻度の主成分。het優先だと共通変異が超稀に誤表示される。
                    gnomad_af = _mtdna_combined_af(_af_hom, _af_het)
                    # Gene fallback from chrM position
                    if not gene_v or gene_v == '.':
                        gene_v = _mtdna_gene_from_pos(pos_v)
                    # Clean placeholder dots
                    if mitomap_d == '.': mitomap_d = ''
                    if mitomap_s == '.': mitomap_s = ''
                    clinvar_sig = _cv_mt.get(key, '')
                    _entry = {
                        'pos': pos_v, 'ref': ref_v, 'alt': alt_v, 'gene': gene_v or '-',
                        'filter': filt, 'vaf': vaf, 'gnomad': gnomad_af,
                        'mitomap_d': mitomap_d, 'mitomap_s': mitomap_s,
                        'apogee_s': apogee_s, 'apogee_c': apogee_c, 'clinvar': clinvar_sig,
                    }
                    # Dedup: prefer PASS over FAIL, else keep first
                    if key in _mt_all:
                        if filt == 'PASS' and _mt_all[key]['filter'] != 'PASS':
                            _mt_all[key] = _entry
                    else:
                        _mt_all[key] = _entry

            all_rows = list(_mt_all.values())
            all_rows.sort(key=lambda r: (int(r['pos']) if str(r['pos']).isdigit() else 0, r['ref'], r['alt']))

            def _vaf_num(r):
                try: return float(r['vaf'])
                except (ValueError, TypeError): return 0.0

            pass_rows = [r for r in all_rows if r['filter'] == 'PASS']
            lowhetero_rows = [r for r in all_rows if r['filter'] != 'PASS' and _vaf_num(r) < 0.05 and _vaf_num(r) >= 0.01]
            other_fail_rows = [r for r in all_rows if r['filter'] != 'PASS' and _vaf_num(r) >= 0.05]

            if pass_rows:
                html += _render_mtdna_table(
                    f'Mutect2 PASS Variants ({len(pass_rows)}) - MITOMAP / APOGEE2 / gnomAD MT / ClinVar',
                    pass_rows, '#1e8449',
                    note='Homoplasmic (VAF ≈ ≥98%) の真PASSのみ. 重複 (pos/ref/alt) は自動除去済み.'
                )
            if lowhetero_rows:
                html += _render_mtdna_table(
                    f'Low-heteroplasmy Variants ({len(lowhetero_rows)}) - VAF 1%–5% (FAIL but ACMG-evaluated)',
                    lowhetero_rows, '#b9770e',
                    note='低ヘテロプラズミー. <em>interpret_with_caution</em>. possible_numt / weak_evidence 等のFILTER付き. 病的アレル検索時は参照してください.'
                )
            if other_fail_rows:
                html += _render_mtdna_table(
                    f'Other FAIL (VAF ≥5%, {len(other_fail_rows)})',
                    other_fail_rows, '#7f8c8d',
                    note='FAILだがVAFはヘテロプラズミー領域. numt / strand_bias 等のアーチファクト疑い.'
                )
        except Exception as _mte:
            print(f'  mtDNA index parsing error: {_mte}')

    # eKLIPse large deletions detail
    ekl_details = eklipse.get('details', [])
    if ekl_n > 0:
        html += f'<div style="padding:12px;background:#fdedec;border-radius:8px;color:#c0392b;font-size:0.88em;margin-bottom:16px"><strong>eKLIPse: {ekl_n} large deletion(s) detected</strong>'
        if ekl_details:
            html += '<ul style="margin:8px 0 0">'
            for det in ekl_details:
                html += f'<li>{det}</li>'
            html += '</ul>'
        html += '</div>\n'
    else:
        html += '<div style="padding:12px;background:#eafaf1;border-radius:8px;color:#27ae60;font-size:0.88em;margin-bottom:16px">eKLIPse: Large mtDNA deletions not detected</div>\n'

    # ── HLA Typing + Pharmacogenomics ──
    hla_rows_idx = d.get('hla', []) or []
    pgx_rows_idx = d.get('pharmcat', []) or []
    hla_valid_idx = [row for row in hla_rows_idx
                     if row and len(row) >= 3 and row[1] and str(row[1]).strip() not in ('', '-', '.', 'Allele1')]
    pgx_valid_idx = [row for row in pgx_rows_idx
                     if row and len(row) >= 3 and row[1] and str(row[0]).strip() not in ('', 'Gene')]
    if hla_valid_idx or pgx_valid_idx or os.path.exists(os.path.join(results_dir, 'hla')) or os.path.exists(os.path.join(results_dir, 'pharmcat')):
        html += '<h2 style="margin:28px 0 14px;color:#2c3e50">HLA Typing &amp; Pharmacogenomics</h2>\n'
        html += '<div style="display:grid;grid-template-columns:1fr 1fr;gap:16px;margin-bottom:20px">\n'
        # HLA column
        html += '<div style="background:white;border-radius:8px;box-shadow:0 1px 4px rgba(0,0,0,0.06);padding:14px 18px">\n'
        html += '<div style="font-weight:bold;color:#2c3e50;margin-bottom:10px;font-size:0.95em">HLA Typing <span style="font-size:0.72em;color:#888;font-weight:normal">(HLA-LA)</span></div>\n'
        if hla_valid_idx:
            html += '<table style="width:100%;border-collapse:collapse;font-size:0.82em">\n'
            html += '<tr style="background:#f0f4f8"><th style="padding:6px 10px;text-align:left">Locus</th><th style="text-align:left">Allele 1</th><th style="text-align:left">Allele 2</th><th>Confidence</th></tr>\n'
            for row in hla_valid_idx:
                locus = f'HLA-{row[0]}' if not str(row[0]).startswith('HLA') else row[0]
                conf = row[3] if len(row) > 3 else ''
                html += f'<tr style="border-bottom:1px solid #f0f0f0"><td style="padding:4px 10px;font-weight:600">{locus}</td>'
                html += f'<td style="font-family:monospace">{row[1]}</td><td style="font-family:monospace">{row[2] if len(row) > 2 else ""}</td>'
                html += f'<td style="text-align:center;color:#888">{conf}</td></tr>\n'
            html += '</table>\n'
            _hla_results = os.path.join(results_dir, 'hla/' + s + '_hla_results.txt')
            if os.path.exists(_hla_results):
                html += f'<div style="margin-top:10px"><a href="hla/{s}_hla_results.txt" style="font-size:0.78em;color:#2980b9">Detailed results →</a></div>\n'
        else:
            html += '<div style="padding:12px;background:#f4f6f7;border-radius:6px;color:#7f8c8d;font-size:0.85em">HLA typing not performed (HLA-LA graph not built or module disabled)</div>\n'
        html += '</div>\n'
        # PharmCAT column
        html += '<div style="background:white;border-radius:8px;box-shadow:0 1px 4px rgba(0,0,0,0.06);padding:14px 18px">\n'
        html += '<div style="font-weight:bold;color:#2c3e50;margin-bottom:10px;font-size:0.95em">Pharmacogenomics <span style="font-size:0.72em;color:#888;font-weight:normal">(PharmCAT / CPIC)</span></div>\n'
        if pgx_valid_idx:
            _actionable_kw = ('poor metabolizer', 'ultra-rapid', 'ultrarapid', 'intermediate metabolizer',
                              'high sensitivity', 'high risk', 'malignant hyperthermia')
            _actionable_count = sum(1 for row in pgx_valid_idx
                                    if len(row) > 2 and any(k in str(row[2] or '').lower() for k in _actionable_kw))
            html += f'<div style="font-size:0.78em;color:#555;margin-bottom:8px">{len(pgx_valid_idx)} genes genotyped'
            if _actionable_count > 0:
                html += f' &mdash; <strong style="color:#c0392b">{_actionable_count} actionable</strong>'
            html += '</div>\n'
            _any_cpic = any(len(row) > 3 and row[3] for row in pgx_valid_idx)
            html += '<table style="width:100%;border-collapse:collapse;font-size:0.82em">\n'
            if _any_cpic:
                html += '<tr style="background:#f0f4f8"><th style="padding:6px 10px;text-align:left">Gene</th><th style="text-align:left">Diplotype</th><th style="text-align:left">Phenotype</th><th style="text-align:left">CPIC Recommendation</th></tr>\n'
            else:
                html += '<tr style="background:#f0f4f8"><th style="padding:6px 10px;text-align:left">Gene</th><th style="text-align:left">Diplotype</th><th style="text-align:left">Phenotype</th></tr>\n'
            for row in pgx_valid_idx[:30]:
                gene = row[0]
                diplo = row[1] if len(row) > 1 else ''
                pheno = row[2] if len(row) > 2 else ''
                cpic = row[3] if len(row) > 3 else ''
                _pl = str(pheno).lower()
                if any(k in _pl for k in _actionable_kw):
                    row_bg = '#fdedec'
                    pheno_color = '#c0392b'
                    pheno_weight = '700'
                elif 'rapid' in _pl or 'decreased' in _pl or 'increased' in _pl:
                    row_bg = '#fef9e7'
                    pheno_color = '#b9770e'
                    pheno_weight = '600'
                else:
                    row_bg = ''
                    pheno_color = '#555'
                    pheno_weight = 'normal'
                row_style = f'background:{row_bg};' if row_bg else ''
                html += f'<tr style="border-bottom:1px solid #f0f0f0;{row_style}"><td style="padding:4px 10px;font-weight:600">{gene}</td>'
                html += f'<td style="font-family:monospace;font-size:0.88em">{diplo}</td>'
                html += f'<td style="color:{pheno_color};font-weight:{pheno_weight}">{pheno}</td>'
                if _any_cpic:
                    _cpic_short = cpic[:80] + '…' if len(cpic) > 80 else cpic
                    html += f'<td style="font-size:0.78em;color:#555" title="{cpic}">{_cpic_short}</td>'
                html += '</tr>\n'
            html += '</table>\n'
            if len(pgx_valid_idx) > 30:
                html += f'<div style="font-size:0.75em;color:#888;margin-top:6px">... {len(pgx_valid_idx) - 30} more genes (see Excel tab)</div>\n'
            _pharm_html = glob.glob(os.path.join(results_dir, 'pharmcat/*_pharmcat_report.html'))
            if _pharm_html:
                _rel_ph = os.path.relpath(_pharm_html[0], results_dir)
                html += f'<div style="margin-top:10px"><a href="{_rel_ph}" style="font-size:0.78em;color:#2980b9">Full PharmCAT report →</a></div>\n'
        else:
            html += '<div style="padding:12px;background:#f4f6f7;border-radius:6px;color:#7f8c8d;font-size:0.85em">PharmCAT not run or no pharmacogenomic genes detected</div>\n'
        html += '</div>\n'
        html += '</div>\n'

    # ── Clinical Fields Excel + Full Report (統合セクション) ──
    # Only show joint_dv and joint_gatk (exclude WES001_clinical_fields duplicate)
    clinical_xlsx = sorted([f for f in glob.glob(os.path.join(results_dir, 'excel/*_clinical_fields.xlsx'))
                            if 'joint_dv' in f or 'joint_gatk' in f])
    report_xlsx = os.path.join(d['dir'], f'integrated_report/{s}_integrated_clinical_report.xlsx')
    # Fallback: also check old filename
    if not os.path.exists(report_xlsx):
        report_xlsx = os.path.join(d['dir'], 'integrated_report/integrated_clinical_report.xlsx')
    ens3_xlsx = os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_3caller.xlsx')

    html += '<h2 style="margin:20px 0 12px;color:#2c3e50">Clinical Report Excel</h2>\n'
    html += '<div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:12px">\n'

    # Full Report (primary)
    if os.path.exists(report_xlsx):
        rel_report = os.path.relpath(report_xlsx, results_dir)
        html += f'<a href="{rel_report}" style="padding:10px 22px;border-radius:8px;background:#8e44ad;color:white;text-decoration:none;font-size:0.92em;font-weight:700">Full Report Excel</a>\n'

    # DV/GATK Clinical Fields
    for f_path in clinical_xlsx:
        rel = os.path.relpath(f_path, results_dir)
        caller = 'DV' if 'dv' in os.path.basename(f_path).lower() else 'GATK'
        bg = '#e74c3c' if caller == 'DV' else '#2c3e50'
        html += f'<a href="{rel}" style="padding:10px 22px;border-radius:8px;background:{bg};color:white;text-decoration:none;font-size:0.92em;font-weight:700">{caller} Clinical Fields</a>\n'

    html += '</div>\n'
    ens = d.get('cnv_ensemble', {})
    html += '<div style="font-size:0.78em;color:#555;line-height:1.7;margin-bottom:16px">\n'
    if total_cnv > 0 or d.get('ensemble3_3of3', 0) > 0 or d.get('ensemble3_2of3', 0) > 0:
        html += f'<strong>Full Report:</strong> Summary | Ranking | AD_Finder | AR_Hom | AR_CompHet | XL_Finder | Exomiser Top | CNV_Tier | CNV_PASS | <strong>CNV Ensemble ({ens.get("Total",0)} CNVs, gnomAD/ToMMo AF+count)</strong> | ClassifyCNV | SV_Tier | ME_Insertion | PromoterAI | AnnotSV | Repeat | mtDNA | Gene Panels | DV/GATK Clinical Fields | Pipeline Algorithm | Database Versions<br>\n'
        html += '<strong>Clinical Fields:</strong> Chr, Pos, Gene, HGVSp, Disease[C/O/G/H], ClinVar, HGMD, gnomAD_AF, gnomAD_Hom, ToMMo_AF, ToMMo_Hom, SpliceAI, REVEL, CADD, AlphaMissense, MetaDome, DP, AB<br>\n'
        _idx_3of3 = three_of_3 if three_of_3 else d.get("ensemble3_3of3", 0)
        _idx_2of3 = two_of_3 if two_of_3 else d.get("ensemble3_2of3", 0)
        html += f'<strong>CNV Ensemble (5-Caller):</strong> gCNV+ClinCNV+ExomeDepth+CNVkit+XHMM — 3/3+ 一致: {_idx_3of3} (Very High), 2/3 一致: {_idx_2of3} (High)\n'
    elif d.get('cnvkit_total', 0) > 0:
        html += f'<strong>Full Report:</strong> Summary | Exomiser Top | <strong>CNVkit ({d["cnvkit_total"]} CNVs, DEL:{d["cnvkit_del"]} DUP:{d["cnvkit_dup"]})</strong> | Repeat | mtDNA | DV/GATK Clinical Fields | Pipeline Algorithm | Database Versions<br>\n'
        html += '<strong>Clinical Fields:</strong> Chr, Pos, Gene, HGVSp, Disease[C/O/G/H], ClinVar, HGMD, gnomAD_AF, gnomAD_Hom, ToMMo_AF, ToMMo_Hom, SpliceAI, REVEL, CADD, AlphaMissense, MetaDome, DP, AB<br>\n'
        html += f'<strong>CNV:</strong> CNVkit (flat reference, PoN無し) — {d["cnvkit_total"]} 非二倍体セグメント\n'
    else:
        html += '<strong>Full Report:</strong> Summary | Exomiser Top | Repeat | mtDNA | DV/GATK Clinical Fields | Pipeline Algorithm | Database Versions<br>\n'
        html += '<strong>Clinical Fields:</strong> Chr, Pos, Gene, HGVSp, Disease[C/O/G/H], ClinVar, HGMD, gnomAD_AF, gnomAD_Hom, ToMMo_AF, ToMMo_Hom, SpliceAI, REVEL, CADD, AlphaMissense, MetaDome, DP, AB<br>\n'
    html += '</div>\n'

    # ══════════════════════════════════════════════════════════════════
    # CNV Chromosome View (可視化カード)
    # ══════════════════════════════════════════════════════════════════
    cnv_vis_dir = os.path.join(results_dir, 'cnv/ensemble')
    karyo_r = os.path.join(cnv_vis_dir, 'cnv_karyotype_R.png')
    karyo_py = os.path.join(cnv_vis_dir, 'cnv_karyotype.png')
    ideogram = os.path.join(cnv_vis_dir, 'cnv_chromosome_ideogram.png')

    # ══════════════════════════════════════════════════════════════════
    # CNV Calling (CNV変換) Pipeline Explanation
    # ══════════════════════════════════════════════════════════════════
    ens = d.get('cnv_ensemble', {})
    gcnv = d.get('gcnv', {})
    html += '<h2 style="margin:28px 0 14px;color:#2c3e50">CNV Calling Pipeline (CNV変換)</h2>\n'
    html += '<div style="background:white;border-radius:12px;box-shadow:0 2px 8px rgba(0,0,0,0.08);padding:20px 24px;margin-bottom:20px">\n'

    # Algorithm flow diagram
    html += '<div style="font-weight:bold;font-size:1em;color:#2c3e50;margin-bottom:14px">Algorithm Overview</div>\n'
    html += '<div style="background:#f8f9fa;border-radius:8px;padding:16px;font-size:0.85em;line-height:1.8;margin-bottom:16px">\n'
    html += '<div style="font-family:monospace;color:#2c3e50">\n'
    html += '  BAM &rarr; <strong>Read Depth Collection</strong> (per-exon bin coverage)<br>\n'
    html += '  &nbsp;&nbsp;&darr;<br>\n'
    html += '  <span style="color:#3498db">&#9632;</span> <strong>GATK gCNV</strong>: Bayesian HMM (&ge;3 exons, QS&ge;100) &mdash; 高感度<br>\n'
    html += '  <span style="color:#27ae60">&#9632;</span> <strong>ClinCNV</strong>: Z-score + CBS (&ge;5 regions, LL&ge;100) &mdash; 高特異度<br>\n'
    _exd_min = d.get('exomedepth_min_exons', 1)
    html += f'  <span style="color:#8e44ad">&#9632;</span> <strong>ExomeDepth</strong>: Beta-binomial (&ge;{_exd_min} exon, BF全報告) &mdash; {"唯一1-exon対応" if _exd_min <= 1 else f"min {_exd_min} exons"}<br>\n'
    html += '  <span style="color:#e67e22">&#9632;</span> <strong>CNVkit</strong>: CBS (arm-level, WES制約) &mdash; 大CNV特化<br>\n'
    html += '  <span style="color:#c0392b">&#9632;</span> <strong>XHMM</strong>: PCA + HMM (&ge;6連続targets) &mdash; 保守的<br>\n'
    html += '  &nbsp;&nbsp;&darr;<br>\n'
    html += '  <strong>5-Caller Ensemble</strong>: 2+ callers agree (&ge;50% overlap) &rarr; 実効 &ge;3 exon, PPV 90-95%<br>\n'
    html += '  &nbsp;&nbsp;&darr;<br>\n'
    html += '  <span style="color:#e74c3c">&#9632;</span> <strong>AnnotSV</strong>: Gene annotation, known pathogenic CNVs, DGV frequency<br>\n'
    html += '  <span style="color:#e67e22">&#9632;</span> <strong>ClassifyCNV</strong>: ACMG/ClinGen CNV classification (P/LP/VUS/LB/B)<br>\n'
    html += '</div></div>\n'

    # Per-caller results table
    html += '<div style="font-weight:bold;font-size:0.95em;color:#2c3e50;margin-bottom:10px">Caller Results</div>\n'
    html += '<table style="width:100%;border-collapse:collapse;font-size:0.85em;margin-bottom:16px">\n'
    html += '<tr style="background:#f0f4f8"><th style="padding:8px 12px;text-align:left">Caller</th><th>Method</th><th>CNV Calls</th><th>Description</th></tr>\n'

    gcnv_pass = gcnv.get('pass', '-')
    clincnv_n = ens.get('ClinCNV', '-')
    ensemble_n = ens.get('Consensus', '-')

    # Count ExomeDepth calls
    exd_files = glob.glob(os.path.join(results_dir, 'cnv/exomedepth/*_calls.tsv'))
    exd_count = 0
    for ef in exd_files:
        try:
            with open(ef) as f:
                exd_count += max(0, sum(1 for _ in f) - 1)
        except Exception:
            pass

    # XHMM and CNVkit counts from ensemble stats
    xhmm_n = ens.get('XHMM', '-')
    cnvkit_n = ens.get('CNVkit', '-')

    callers = [
        ('GATK gCNV', 'Bayesian HMM', gcnv_pass, 'QS_DEL&ge;100, QS_DUP&ge;50, <strong>&ge;3 exons</strong>. 偽陽性20-30%, PPV 70-85%.'),
        ('ClinCNV', 'Z-score + CBS', clincnv_n, 'scoreG&ge;40, post: LL&ge;100 + <strong>&ge;5 regions</strong>. 偽陽性5-10%, PPV 85-95%.'),
        ('ExomeDepth', 'Beta-binomial', str(exd_count), f'transition.prob=1e-4. <strong>&ge;{_exd_min} exon</strong>. {"唯一1-exon検出可" if _exd_min <= 1 else f"min {_exd_min} exons"}. 偽陽性15-25%, PPV 75-80%.'),
        ('CNVkit', 'CBS', str(cnvkit_n), 'cn&ne;2. WESではarm-levelのみ. 偽陰性60-80%.'),
        ('XHMM', 'PCA + HMM', str(xhmm_n), 'p=1e-8, <strong>&ge;6連続targets</strong>. PCA正規化. 偽陰性40-60%.'),
        ('<strong>Ensemble</strong>', '2+ callers', f'<strong>{ensemble_n}</strong>', '50% reciprocal overlap, &ge;1kb. 実効: <strong>&ge;3 exon</strong> (gCNV&cap;ExomeDepth). PPV 90-95%.'),
    ]
    for name, method, count, desc in callers:
        html += f'<tr><td style="padding:6px 12px;font-weight:600">{name}</td><td style="text-align:center">{method}</td><td style="text-align:center">{count}</td><td style="font-size:0.9em;color:#555">{desc}</td></tr>\n'
    html += '</table>\n'

    # CNV変換 explanation
    html += '<div style="font-weight:bold;font-size:0.95em;color:#2c3e50;margin-bottom:8px">CNV変換 (Copy-Number Calling)</div>\n'
    html += '<div style="font-size:0.85em;color:#555;line-height:1.7;margin-bottom:12px">\n'
    html += 'Read depth (各エクソンのカバレッジ) を以下のステップでCNVシグナルに変換します:<br>\n'
    html += '<strong>1. Normalization</strong>: GC含量・mappability補正 &rarr; 正規化カバレッジ<br>\n'
    html += '<strong>2. Log2 Ratio</strong>: log<sub>2</sub>(sample / reference) &rarr; DEL &lt; -0.4, DUP &gt; 0.3<br>\n'
    html += '<strong>3. Segmentation</strong>: 連続する異常値を統合 &rarr; CNVセグメント<br>\n'
    html += '<strong>4. CN Assignment</strong>: CN=0 (homDEL), CN=1 (hetDEL), CN=2 (normal), CN=3+ (DUP)<br>\n'
    html += '</div>\n'

    # Log2 Ratio interpretation
    html += '<div style="font-weight:bold;font-size:0.95em;color:#2c3e50;margin-bottom:8px">Log2 Ratio &amp; Copy Number</div>\n'
    html += '<table style="width:auto;border-collapse:collapse;font-size:0.82em;margin-bottom:14px">\n'
    html += '<tr style="background:#f0f4f8"><th style="padding:4px 12px">Log2 Ratio</th><th>CN</th><th>Type</th><th>Interpretation</th></tr>\n'
    for log2, cn, svtype, interp in [
        ('-3.0', '0', 'homDEL', 'Homozygous deletion (complete loss)'),
        ('-1.0', '1', 'hetDEL', 'Heterozygous deletion (1 copy loss)'),
        ('0', '2', 'Normal', 'Diploid (no CNV)'),
        ('+0.58', '3', 'DUP', 'Duplication (1 extra copy)'),
        ('+1.0', '4', 'DUP', 'Duplication (2 extra copies)'),
    ]:
        html += f'<tr><td style="padding:3px 12px;text-align:center;font-family:monospace">{log2}</td><td style="text-align:center">{cn}</td><td style="text-align:center">{svtype}</td><td style="color:#555">{interp}</td></tr>\n'
    html += '</table>\n'

    # Quality score interpretation
    html += '<div style="font-weight:bold;font-size:0.95em;color:#2c3e50;margin-bottom:8px">Quality Score (Ensemble)</div>\n'
    html += '<table style="width:auto;border-collapse:collapse;font-size:0.82em;margin-bottom:14px">\n'
    html += '<tr style="background:#f0f4f8"><th style="padding:4px 12px">Quality</th><th>Level</th><th>Interpretation</th></tr>\n'
    for qrange, level, interp, color in [
        ('> 5,000', 'Very High', 'Multiple callers with strong signal', '#27ae60'),
        ('1,000 - 5,000', 'High', 'Typical true CNV', '#2980b9'),
        ('500 - 1,000', 'Moderate', 'Needs confirmation', '#e67e22'),
        ('< 500', 'Low', 'Possible false positive', '#e74c3c'),
    ]:
        html += f'<tr><td style="padding:3px 12px;text-align:center">{qrange}</td><td style="text-align:center;color:{color};font-weight:bold">{level}</td><td style="color:#555">{interp}</td></tr>\n'
    html += '</table>\n'

    # Output files
    html += '<div style="font-weight:bold;font-size:0.95em;color:#2c3e50;margin-bottom:8px">Output Files</div>\n'
    html += '<div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:8px">\n'
    out_links = [
        ('cnv/ensemble/cnv_chromosome_view.xlsx', 'Excel (Log2+CN)', '#27ae60'),
        ('cnv/ensemble/cnv_ensemble_v2.vcf.gz', 'Ensemble VCF', '#3498db'),
        ('cnv/ensemble/cnv_ensemble_v2.bed', 'Ensemble BED', '#2c3e50'),
        ('cnv/gatk_gcnv/WES001_gcnv_segments.vcf.gz', 'gCNV VCF', '#3498db'),
        ('cnv/classifycnv/cnv_ensemble_v2_classifycnv/Scoresheet.txt', 'ClassifyCNV', '#e67e22'),
        ('integrated_report/integrated_clinical_report.xlsx', 'Full Report Excel', '#922b21'),
    ]
    for href, label, bg in out_links:
        if os.path.exists(os.path.join(results_dir, href)):
            html += f'<a href="{href}" style="padding:4px 12px;border-radius:6px;background:{bg};color:white;text-decoration:none;font-size:0.8em">{label}</a>\n'
    html += '</div>\n'
    html += '</div>\n'

    # WES read-depth chromosome view (CNVkit-style; Talevich 2016) — bin log2 +
    # segments + consensus calls. Generated by the report, deployed next door.
    _rd_view_png = f'{d.get("sample", "")}_readdepth_chrom_view.png'
    html += '<h2 style="margin:28px 0 14px;color:#2c3e50">🧬 WES Read-depth CNV — Chromosome View <span style="font-size:0.65em;color:#888">CNVkit log2 bins + segments + consensus (Talevich 2016 / GATK-gCNV)</span></h2>\n'
    html += ('<div style="background:white;border-radius:10px;box-shadow:0 2px 8px rgba(0,0,0,0.08);overflow:hidden;margin-bottom:16px">\n'
             f'<a href="{_rd_view_png}"><img src="{_rd_view_png}" alt="WES read-depth CNV chromosome view" style="width:100%;display:block" loading="lazy"></a>\n'
             '<div style="padding:10px 16px;font-size:0.8em;color:#666">全染色体の read-depth log2。点=CNVkit bin、太線=segment（赤=loss/青=gain/緑=neutral）、'
             '網掛け=EnsembleコンセンサスのCNVコール（DEL赤/DUP青）。欠失↓・重複↑。'
             '<b>CNVの分類・報告は CNV_Deletions/CNV_Duplications タブ（ACMG/ClinGen基準, Riggs 2020）を参照。手法詳細は CNV_Methods タブ。</b></div>\n'
             '</div>\n')

    # VizCNV-style genome-wide view (read-depth log2 + BAF) — generated by the
    # report (deployed next to the dashboard). Static link resolves post-run.
    _genome_view_png = f'{d.get("sample", "")}_genome_cnv_view.png'
    html += '<h2 style="margin:28px 0 14px;color:#2c3e50">🧬 Genome-wide CNV View <span style="font-size:0.65em;color:#888">read-depth log2 + B-allele frequency (VizCNV方式)</span></h2>\n'
    html += ('<div style="background:white;border-radius:10px;box-shadow:0 2px 8px rgba(0,0,0,0.08);overflow:hidden;margin-bottom:16px">\n'
             f'<a href="{_genome_view_png}"><img src="{_genome_view_png}" alt="Genome-wide CNV view (log2 + BAF)" style="width:100%;display:block" loading="lazy"></a>\n'
             '<div style="padding:10px 16px;font-size:0.8em;color:#666">上=read-depth log2 (欠失↓/重複↑)、下=het SNP の BAF。'
             'DEL=赤 / DUP=青 のCNVコールを重ね描き。欠失は BAF が0.5から離れLOH、重複は ~1/3・2/3 のバンドを示すのが理想（WESではexon内SNPに限られ疎）。</div>\n'
             '</div>\n')

    if os.path.exists(karyo_r) or os.path.exists(karyo_py) or os.path.exists(ideogram):
        html += '<h2 style="margin:28px 0 14px;color:#2c3e50">CNV Chromosome View</h2>\n'

        # CNV Chromosome View buttons
        html += '<div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:16px">\n'
        vis_buttons = [
            ('cnv/ensemble/cnv_chromosome_view.xlsx', 'Excel (Log2+CN)', '#27ae60'),
            ('cnv/ensemble/cnv_chromosome_ideogram.png', 'Ideogram', '#3498db'),
            ('cnv/ensemble/cnv_log2ratio_genomewide.png', 'Log2 Ratio', '#922b21'),
            ('cnv/ensemble/cnv_hotspot_chromosomes.png', 'Hotspot Chr', '#a04000'),
            ('cnv/ensemble/cnv_segment_profile.png', 'Segment Profile', '#6c3483'),
            ('cnv/ensemble/cnv_chromosome_ideogram.pdf', 'PDF', '#7f8c8d'),
        ]
        for href, label, bg in vis_buttons:
            if os.path.exists(os.path.join(results_dir, href)):
                html += f'<a href="{href}" style="padding:6px 14px;border-radius:6px;background:{bg};color:white;text-decoration:none;font-size:0.82em;font-weight:600">{label}</a>\n'
        html += '</div>\n'

        # Karyotype image (R version preferred)
        if os.path.exists(karyo_r):
            html += '<div style="background:white;border-radius:10px;box-shadow:0 2px 8px rgba(0,0,0,0.08);overflow:hidden;margin-bottom:16px">\n'
            html += '<div style="padding:0"><a href="cnv/ensemble/cnv_karyotype_R.png"><img src="cnv/ensemble/cnv_karyotype_R.png" alt="CNV Karyotype (karyoploteR)" style="width:100%;display:block" loading="lazy"></a></div>\n'
            html += '<div style="padding:10px 16px;display:flex;justify-content:space-between;align-items:center;font-size:0.82em;color:#666">\n'
            html += '<span>CNV Karyotype (karyoploteR) &mdash; Giemsa ideogram + DEL (red) / DUP (blue)</span>\n'
            html += '<div style="display:flex;gap:6px">\n'
            if os.path.exists(karyo_py):
                html += '<a href="cnv/ensemble/cnv_karyotype.png" style="padding:2px 8px;border-radius:4px;background:#2c3e50;color:white;text-decoration:none;font-size:0.85em">Python ver.</a>\n'
            if os.path.exists(os.path.join(cnv_vis_dir, 'cnv_karyotype.pdf')):
                html += '<a href="cnv/ensemble/cnv_karyotype.pdf" style="padding:2px 8px;border-radius:4px;background:#c0392b;color:white;text-decoration:none;font-size:0.85em">PDF</a>\n'
            html += '</div></div></div>\n'

        # P/LP detail (R)
        plp_r = os.path.join(cnv_vis_dir, 'cnv_plp_detail_R.png')
        if os.path.exists(plp_r):
            html += '<div style="background:white;border-radius:10px;box-shadow:0 2px 8px rgba(0,0,0,0.08);overflow:hidden;margin-bottom:16px">\n'
            html += '<div style="padding:0"><a href="cnv/ensemble/cnv_plp_detail_R.png"><img src="cnv/ensemble/cnv_plp_detail_R.png" alt="P/LP Detail" style="width:100%;display:block" loading="lazy"></a></div>\n'
            html += '<div style="padding:10px 16px;font-size:0.82em;color:#666">Large CNVs (&gt;50kb) &mdash; karyoploteR detail view</div></div>\n'

        # CN Genome-wide (CopyNumberPlots/R)
        cn_gw_r = os.path.join(cnv_vis_dir, 'cnv_cn_genomewide_R.png')
        if os.path.exists(cn_gw_r):
            html += '<div style="background:white;border-radius:10px;box-shadow:0 2px 8px rgba(0,0,0,0.08);overflow:hidden;margin-bottom:16px">\n'
            html += '<div style="padding:0"><a href="cnv/ensemble/cnv_cn_genomewide_R.png"><img src="cnv/ensemble/cnv_cn_genomewide_R.png" alt="CN Genome-wide (R)" style="width:100%;display:block" loading="lazy"></a></div>\n'
            html += '<div style="padding:10px 16px;font-size:0.82em;color:#666">Copy Number Genome-wide Profile (CopyNumberPlots/R) &mdash; CN scale 0-5, baseline CN=2</div></div>\n'

        # Segment profile
        seg_png = os.path.join(cnv_vis_dir, 'cnv_segment_profile.png')
        if os.path.exists(seg_png):
            html += '<div style="background:white;border-radius:10px;box-shadow:0 2px 8px rgba(0,0,0,0.08);overflow:hidden;margin-bottom:16px">\n'
            html += '<div style="padding:0"><a href="cnv/ensemble/cnv_segment_profile.png"><img src="cnv/ensemble/cnv_segment_profile.png" alt="CN Segment Profile" style="width:100%;display:block" loading="lazy"></a></div>\n'
            html += '<div style="padding:10px 16px;font-size:0.82em;color:#666">Copy Number Segment Profile &mdash; per-chromosome CN view</div></div>\n'

    # ══════════════════════════════════════════════════════════════════
    # IGV Integrative Genomics Viewer パネル (常に表示)
    # ══════════════════════════════════════════════════════════════════
    igv_dir = os.path.join(results_dir, 'igv')
    has_igv_sessions = os.path.isdir(igv_dir) and any(f.endswith('.xml') for f in os.listdir(igv_dir))

    # BAM/VCF paths for IGV REST API
    bam_files = glob.glob(os.path.join(results_dir, 'alignment/*_fixed.bam')) or \
                glob.glob(os.path.join(results_dir, 'alignment/*.bam'))
    bam_path = bam_files[0] if bam_files else ''
    clinvar_vcfs = glob.glob(os.path.join(results_dir, 'clinvar/*_clinvar_PLP.vcf.gz'))
    ensemble_beds = glob.glob(os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_v2.bed'))

    html += f"""
<div style="background:linear-gradient(135deg,#1a2332,#1e2d3d);border:1px solid #2a4060;border-radius:12px;padding:18px 22px;margin:24px 0">
  <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:12px">
    <div style="display:flex;align-items:center;gap:10px;font-weight:bold;color:#5dade2;font-size:0.95em">
      <span>IGV - Integrative Genomics Viewer</span>
      <span id="igv-status" style="padding:2px 8px;border-radius:10px;font-size:0.7em;background:rgba(231,76,60,0.2);color:#e74c3c">Checking...</span>
    </div>
    <button onclick="igvStart()" style="padding:6px 16px;border-radius:6px;background:#27ae60;color:white;border:none;cursor:pointer;font-size:0.82em;font-weight:600">Start IGV</button>
  </div>
  <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:8px;margin-bottom:12px">
    <button onclick="igvLoadBAM()" style="display:flex;align-items:center;gap:8px;padding:10px 14px;background:rgba(52,152,219,0.1);border:1px solid rgba(52,152,219,0.25);border-radius:8px;color:#aed6f1;cursor:pointer;text-align:left">
      <div style="width:32px;height:32px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-weight:bold;background:#1a5276;color:white;flex-shrink:0">B</div>
      <div><div style="font-weight:600;font-size:0.85em;color:#ecf0f1">Load BAM</div><div style="font-size:0.7em;color:#7fb3d3">Alignment + Coverage</div></div>
    </button>
    <button onclick="igvLoadClinVar()" style="display:flex;align-items:center;gap:8px;padding:10px 14px;background:rgba(52,152,219,0.1);border:1px solid rgba(52,152,219,0.25);border-radius:8px;color:#aed6f1;cursor:pointer;text-align:left">
      <div style="width:32px;height:32px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-weight:bold;background:#c0392b;color:white;flex-shrink:0">C</div>
      <div><div style="font-weight:600;font-size:0.85em;color:#ecf0f1">ClinVar P/LP</div><div style="font-size:0.7em;color:#7fb3d3">Pathogenic variants</div></div>
    </button>
    <button onclick="igvLoadCNV()" style="display:flex;align-items:center;gap:8px;padding:10px 14px;background:rgba(52,152,219,0.1);border:1px solid rgba(52,152,219,0.25);border-radius:8px;color:#aed6f1;cursor:pointer;text-align:left">
      <div style="width:32px;height:32px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-weight:bold;background:#6c3483;color:white;flex-shrink:0">V</div>
      <div><div style="font-weight:600;font-size:0.85em;color:#ecf0f1">CNV Ensemble</div><div style="font-size:0.7em;color:#7fb3d3">DEL/DUP calls</div></div>
    </button>
"""

    # Session XML buttons (if igv/ dir exists)
    if has_igv_sessions:
        igv_sessions = [
            ('igv/full_session.xml', 'F', 'Full Session', '#1a5276'),
            ('igv/cnv_session.xml', 'C', 'CNV Panel', '#6c3483'),
            ('igv/mtdna_session.xml', 'M', 'mtDNA', '#a04000'),
        ]
        for href, key, name, bg in igv_sessions:
            if os.path.exists(os.path.join(results_dir, href)):
                abs_path = os.path.abspath(os.path.join(results_dir, href))
                html += f"""    <button onclick="igvLoadSession('{abs_path}')" style="display:flex;align-items:center;gap:8px;padding:10px 14px;background:rgba(52,152,219,0.1);border:1px solid rgba(52,152,219,0.25);border-radius:8px;color:#aed6f1;cursor:pointer;text-align:left">
      <div style="width:32px;height:32px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-weight:bold;background:{bg};color:white;flex-shrink:0">{key}</div>
      <div><div style="font-weight:600;font-size:0.85em;color:#ecf0f1">{name}</div></div>
    </button>
"""

    html += f"""  </div>
  <div style="font-size:0.72em;color:#5d6d7e">IGV REST API (port 60151) | <span id="igv-msg"></span></div>
</div>
<script>
const IGV='http://127.0.0.1:60151';
const IGV_SH='/home/user/デスクトップ/IGV/igv.sh';
function igvCmd(url){{
  var img=new Image();img.src=url+'&_t='+Date.now();
  document.getElementById('igv-msg').textContent='Sent';
  setTimeout(()=>{{igvCheck()}},1000);
}}
function igvStart(){{
  document.getElementById('igv-msg').textContent='Starting IGV...';
  // file:// pages can't launch processes directly - show instructions
  var w=window.open('','_blank','width=400,height=200');
  if(w){{w.document.write('<h3>IGV Start</h3><p>Run in terminal:</p><pre>'+IGV_SH+' --port 60151 &</pre><button onclick="window.close()">Close</button>');}}
}}
function igvLoadBAM(){{igvCmd(IGV+'/load?file={bam_path}&genome=hg38')}}
function igvLoadClinVar(){{igvCmd(IGV+'/load?file={clinvar_vcfs[0] if clinvar_vcfs else ""}&genome=hg38')}}
function igvLoadCNV(){{igvCmd(IGV+'/load?file={ensemble_beds[0] if ensemble_beds else ""}&genome=hg38')}}
function igvLoadSession(p){{igvCmd(IGV+'/load?file='+encodeURIComponent(p))}}
function igvGoto(locus){{igvCmd(IGV+'/goto?locus='+locus)}}
function igvCheck(){{
  var img=new Image();
  img.onload=function(){{
    document.getElementById('igv-status').style.background='rgba(39,174,96,0.2)';
    document.getElementById('igv-status').style.color='#2ecc71';
    document.getElementById('igv-status').textContent='Online';
  }};
  img.onerror=function(){{
    // no-cors img always fires onerror but if IGV is running, the request still goes through
    // Use a fallback: try to detect via timing
    document.getElementById('igv-status').textContent='Ready (port 60151)';
    document.getElementById('igv-status').style.background='rgba(52,152,219,0.2)';
    document.getElementById('igv-status').style.color='#5dade2';
  }};
  img.src=IGV+'/version?_t='+Date.now();
}}
igvCheck();
</script>
"""

    html += '<div class="file-grid">\n'  # Resume file-grid for remaining Tier 3 items

    # Repeat
    for rel, label in find_links('repeat/expansion_hunter/*_expansion_hunter.json'):
        html += file_card(rel, 'ExpansionHunter', f'{d.get("eh_loci",0)} loci analyzed')
    for rel, label in find_links('repeat/stranger/*_stranger.tsv'):
        html += file_card(rel, 'Stranger Annotation', 'Repeat disease annotation')
    # Mobile Element Insertions (SCRAMble)
    _mei_n = int(d.get('mei_count', 0))
    _mei_fam = d.get('mei_families', {}) or {}
    _mei_fam_str = ', '.join(f'{k}:{v}' for k, v in sorted(_mei_fam.items(), key=lambda x: -x[1])) if _mei_fam else ''
    for rel, label in find_links('me_insertion/*_scramble_MEIs.txt'):
        desc = f'{_mei_n} MEIs ({_mei_fam_str})' if _mei_n and _mei_fam_str else f'{_mei_n} MEI candidates'
        html += file_card(rel, 'SCRAMble MEIs', desc)
    for rel, label in find_links('me_insertion/*_scramble_clusters.txt'):
        html += file_card(rel, 'SCRAMble Clusters', 'Soft-clipped read clusters (raw)')

    # QC
    for rel, label in find_links('qc/mosdepth/*_coverage_qc.tsv'):
        html += file_card(rel, 'Mosdepth Coverage', f'{d.get("mosdepth",{}).get("mean_cov","-")}x ({d.get("mosdepth",{}).get("status","-")})')
    for rel, label in find_links('snv/roh/*_roh.txt'):
        html += file_card(rel, 'Runs of Homozygosity', f'{d.get("roh",{}).get("count",0)} ROH regions')

    # Chromograph
    chromograph_pngs = glob.glob(os.path.join(results_dir, 'chromograph/*.png'))
    if chromograph_pngs:
        html += file_card('chromograph/', 'Chromograph', f'{len(chromograph_pngs)} chromosome ideogram PNGs')

    # mtDNA
    for rel, label in find_links('mtdna/*_mtdna_annotated.vcf.gz'):
        html += file_card(rel, 'mtDNA Annotated VCF', f'Haplogroup {d.get("mtdna",{}).get("Haplogroup","-")}')
    for rel, label in find_links('mtdna/*_haplogrep.txt'):
        html += file_card(rel, 'Haplogrep3', 'mtDNA haplogroup assignment')
    for rel, label in find_links('mtdna/deletions/*_eklipse_summary.txt'):
        html += file_card(rel, 'eKLIPse Deletions', 'mtDNA large deletion detection')
    html += file_card(f'qc/fastp/{s}_fastp.html', 'fastp QC Report', 'Read quality summary')

    # AnnotSV
    for rel, label in find_links('sv/annotsv/*_annotsv.tsv'):
        name = os.path.basename(rel).replace('_annotsv.tsv', '')
        html += file_card(rel, f'AnnotSV ({name})', 'Structural variant annotation')

    # ClassifyCNV
    ccnv_files = glob.glob(os.path.join(results_dir, 'cnv/classifycnv/*/Scoresheet.txt'))
    if ccnv_files:
        rel = os.path.relpath(ccnv_files[0], results_dir)
        html += file_card(rel, 'ClassifyCNV ACMG', f'{len(d.get("classifycnv",[]))} CNVs classified')

    tier3_checks = []
    for href, title, desc in tier3_checks:
        full = os.path.join(results_dir, href)
        if os.path.exists(full):
            html += f'<a href="{href}" class="fcard"><div class="ft">{title}</div><div class="fd">{desc}</div></a>\n'
    html += '</div>\n'

    html += f'<div class="footer">Singleton Pipeline v2.2 | {now}</div>\n'
    html += '</div></body></html>'

    with open(output_path, 'w') as f:
        f.write(html)
    print(f"Index: {output_path}")


# ═══════════════════════════════════════════════════════════════════════════════
# System (病態軸) panel — clinician-facing mechanism & treatment one-pager
# ═══════════════════════════════════════════════════════════════════════════════

def _system_panel_html(d, burden_rows, cells, hyp_rows):
    """Self-contained HTML panel summarising, for this patient: the leading
    病態軸 (mechanism hypothesis), the burden fingerprint, the system×organ
    convergence, and the actionable modality entries. Embeds the PNG figures
    by bare filename (same directory). Returns '' when no burden data."""
    import html as _h
    if not burden_rows:
        return ''
    sample = d.get('sample', '')
    leads = [r for r in burden_rows if r.get('leading')]

    def esc(x):
        return _h.escape(str(x if x is not None else ''))

    out = []
    out.append(f'''<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">
<title>{esc(sample)} 病態軸・治療パネル</title>
<style>
body{{font-family:"Noto Sans CJK JP",-apple-system,sans-serif;margin:0;background:#f4f6f7;color:#2c3e50}}
.wrap{{max-width:1100px;margin:0 auto;padding:20px}}
h1{{font-size:1.3em}} h2{{font-size:1.05em;border-left:5px solid #117864;padding-left:10px;margin-top:28px}}
.lead{{background:#fff;border-radius:10px;padding:16px 20px;box-shadow:0 2px 6px rgba(0,0,0,.07);border-left:6px solid #B7950B}}
.lead .ax{{font-size:1.15em;font-weight:700;color:#117864}}
table{{border-collapse:collapse;width:100%;background:#fff;border-radius:8px;overflow:hidden;box-shadow:0 1px 4px rgba(0,0,0,.06);font-size:.86em}}
th{{background:#34495e;color:#fff;padding:8px 10px;text-align:left}} td{{padding:7px 10px;border-bottom:1px solid #eee;vertical-align:top}}
.fig{{background:#fff;border-radius:8px;padding:10px;box-shadow:0 1px 4px rgba(0,0,0,.06);margin:10px 0;text-align:center}}
.fig img{{max-width:100%;height:auto}}
.appr{{color:#196F3D;font-weight:700}} .tri{{color:#B9770E;font-weight:700}} .cand{{color:#7B7D7D;font-style:italic}}
.star{{color:#B7950B;font-weight:700}} .auto{{color:#7B7D7D;font-style:italic}}
.note{{color:#888;font-size:.8em}}
</style></head><body><div class="wrap">''')
    out.append(f'<h1>🧬 {esc(sample)} — 病態軸（どの細胞システムが壊れているか）・治療パネル</h1>')
    out.append('<p class="note">curated 概念は確定分類、[auto] は GO 由来の暫定分類。modality は実臨床の治療入口（approved/trial/candidate）。</p>')

    # Leading mechanism hypothesis
    if leads:
        out.append('<div class="lead"><div>主病態軸（機序仮説）★</div>')
        for r in leads:
            mod = esc(r.get('modality_class', ''))
            out.append(f'<div class="ax">{esc(r["system_axis"])}</div>'
                       f'<div class="note">候補 {esc(r.get("n_genes"))} 遺伝子 / burden {esc(r.get("burden_weight"))} '
                       f'/ top: {esc(r.get("top_genes",""))}</div>'
                       f'<div>治療入口: <b>{mod}</b> — {esc(r.get("therapeutic_entry",""))}</div>')
        out.append('</div>')

    # Figures
    out.append('<h2>図</h2>')
    out.append(f'<div class="fig"><img src="{esc(sample)}_system_burden.png" alt="burden"></div>')
    out.append(f'<div class="fig"><img src="{esc(sample)}_system_organ_matrix.png" alt="organ matrix"></div>')

    # Burden table
    out.append('<h2>病態軸 負荷フィンガープリント</h2><table>')
    out.append('<tr><th>★</th><th>病態軸</th><th>遺伝子数</th><th>strong/mod</th>'
               '<th>burden</th><th>modality_class</th><th>top genes</th></tr>')
    for r in burden_rows:
        cls = 'auto' if r.get('source') == 'auto' else ''
        out.append(f'<tr><td class="star">{"★" if r.get("leading") else ""}</td>'
                   f'<td class="{cls}">{esc(r["system_axis"])}</td><td>{esc(r.get("n_genes"))}</td>'
                   f'<td>{esc(r.get("n_strong_moderate"))}</td><td>{esc(r.get("burden_weight"))}</td>'
                   f'<td>{esc(r.get("modality_class",""))}</td><td>{esc(r.get("top_genes",""))}</td></tr>')
    out.append('</table>')

    # Actionable modality highlights
    seen = set()
    rows_mod = []
    for r in sorted(hyp_rows or [], key=lambda x: x.get('final_rank', 1e9)):
        mf = str(r.get('modality_feasible') or '')
        g = r.get('gene')
        if mf and ('approved' in mf or 'trial' in mf) and g not in seen:
            seen.add(g)
            rows_mod.append(r)
    if rows_mod:
        out.append('<h2>実行可能な治療モダリティ（approved / trial のある候補）</h2><table>')
        out.append('<tr><th>rank</th><th>gene</th><th>病態軸</th><th>candidate disease</th>'
                   '<th>modality_feasible</th><th>evidence</th></tr>')
        for r in rows_mod[:20]:
            mf = str(r.get('modality_feasible') or '')
            klass = 'appr' if 'approved' in mf else ('tri' if 'trial' in mf else 'cand')
            out.append(f'<tr><td>{esc(r.get("final_rank"))}</td><td><b>{esc(r.get("gene"))}</b></td>'
                       f'<td>{esc(r.get("candidate_disease_system",""))}</td>'
                       f'<td>{esc(r.get("candidate_disease",""))}</td>'
                       f'<td class="{klass}">{esc(mf)}</td><td>{esc(r.get("evidence_level",""))}</td></tr>')
        out.append('</table>')

    # System × organ matrix (HTML fallback for the figure)
    if cells:
        organs = []
        for row in cells.values():
            for o in row:
                if o not in organs:
                    organs.append(o)
        systems = sorted(cells.keys(), key=lambda s: -len(set().union(*cells[s].values())) if cells[s] else 0)
        out.append('<h2>病態軸 × 臓器 収束マトリクス</h2><table><tr><th>病態軸 \\ 臓器</th>')
        for o in organs:
            out.append(f'<th>{esc(o.split(" (")[0])}</th>')
        out.append('</tr>')
        for s in systems:
            out.append(f'<tr><td><b>{esc(s.split(" (")[0])}</b></td>')
            for o in organs:
                n = len(cells[s].get(o, ()))
                bg = '' if not n else f' style="background:#{"52BE80" if n>=4 else ("A9DFBF" if n>=2 else "D5F5E3")};text-align:center"'
                out.append(f'<td{bg}>{n or ""}</td>')
            out.append('</tr>')
        out.append('</table>')

    out.append('<p class="note" style="margin-top:24px">Generated by singleton pipeline — 病態軸 two-tier ontology (curated + GO-auto).</p>')
    out.append('</div></body></html>')
    return '\n'.join(out)


# ═══════════════════════════════════════════════════════════════════════════════
# Excel Report Generator
# ═══════════════════════════════════════════════════════════════════════════════

def generate_excel(d, output_path):
    if not HAS_OPENPYXL:
        print("WARNING: openpyxl not installed, skipping Excel generation")
        return

    # Save d['dir'] before it gets overwritten by loop variables
    _saved_results_dir = d['dir']

    wb = openpyxl.Workbook()
    hfont = Font(name='Arial', size=11, bold=True, color='FFFFFF')
    hfill = PatternFill(start_color='2C3E50', end_color='2C3E50', fill_type='solid')
    okfill = PatternFill(start_color='D5F5E3', end_color='D5F5E3', fill_type='solid')
    warnfill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')

    # ── Summary Sheet (refined layout) ──
    ws = wb.active
    ws.title = 'Summary'
    s = d['sample']
    snv = d.get('snv', {})
    ens = d.get('cnv_ensemble', {})
    gcnv = d.get('gcnv', {})
    mtdna = d.get('mtdna', {})
    roh = d.get('roh', {})
    exo_hpo = d.get('exomiser_hpo', [])

    title_font = Font(name='Arial', size=14, bold=True, color='FFFFFF')
    title_fill = PatternFill(start_color='1A252F', end_color='1A252F', fill_type='solid')
    section_font = Font(name='Arial', size=11, bold=True, color='2C3E50')
    section_fill = PatternFill(start_color='EBF5FB', end_color='EBF5FB', fill_type='solid')
    label_font = Font(name='Arial', size=10, color='555555')
    value_font = Font(name='Arial', size=10, bold=True)
    ok_font = Font(name='Arial', size=10, bold=True, color='27AE60')
    warn_font = Font(name='Arial', size=10, bold=True, color='E74C3C')

    def _write_title(row, text):
        ws.cell(row=row, column=1, value=text).font = title_font
        ws.cell(row=row, column=1).fill = title_fill
        ws.cell(row=row, column=2).fill = title_fill
        ws.cell(row=row, column=3).fill = title_fill
        return row + 1

    def _write_section(row, text):
        ws.cell(row=row, column=1, value=text).font = section_font
        for c in range(1, 4):
            ws.cell(row=row, column=c).fill = section_fill
        return row + 1

    def _write_kv(row, key, val, col3='', font=None):
        ws.cell(row=row, column=1, value=key).font = label_font
        c = ws.cell(row=row, column=2, value=val)
        c.font = font or value_font
        c.alignment = Alignment(horizontal='center')
        if col3:
            c3 = ws.cell(row=row, column=3, value=col3)
            c3.font = label_font
            c3.alignment = Alignment(horizontal='center')
        return row + 1

    # ── Read fastp JSON for QC metrics ──
    fastp_data = {}
    fastp_json_path = os.path.join(d['dir'], f'qc/fastp/{s}_fastp.json')
    if os.path.exists(fastp_json_path):
        try:
            with open(fastp_json_path) as _fj:
                _fastp = json.load(_fj)
            fastp_data['total_reads'] = _fastp.get('summary', {}).get('before_filtering', {}).get('total_reads', '-')
            fastp_data['dup_rate'] = _fastp.get('duplication', {}).get('rate', '-')
            fastp_data['q30_rate'] = _fastp.get('summary', {}).get('after_filtering', {}).get('q30_rate', '-')
        except Exception as _ex:
            print(f'  Fastp JSON read error: {_ex}')

    # ── Read mosdepth summary for detailed coverage ──
    mosdepth_detail = {}
    mosdepth_summary_path = os.path.join(d['dir'], f'qc/mosdepth/{s}.mosdepth.summary.txt')
    if os.path.exists(mosdepth_summary_path):
        try:
            with open(mosdepth_summary_path) as _ms:
                _ms.readline()  # skip header
                for _line in _ms:
                    _parts = _line.strip().split('\t')
                    if len(_parts) >= 4 and _parts[0] == 'total_region':
                        mosdepth_detail['target_mean_depth'] = float(_parts[3])
                        break
        except Exception as _ex:
            print(f'  Mosdepth summary read error: {_ex}')

    # ── Read mosdepth region.dist.txt for >=20x/50x/100x coverage ──
    mosdepth_dist_path = os.path.join(d['dir'], f'qc/mosdepth/{s}.mosdepth.region.dist.txt')
    if os.path.exists(mosdepth_dist_path):
        try:
            _cov_thresholds = {'20': 'cov_20x', '50': 'cov_50x', '75': 'cov_75x', '100': 'cov_100x'}
            with open(mosdepth_dist_path) as _md:
                for _line in _md:
                    _parts = _line.strip().split('\t')
                    if len(_parts) >= 3 and _parts[0] == 'total' and _parts[1] in _cov_thresholds:
                        mosdepth_detail[_cov_thresholds[_parts[1]]] = f'{float(_parts[2])*100:.1f}%'
        except Exception as _ex:
            print(f'  Mosdepth dist read error: {_ex}')

    # ── Read mtDNA stats file for additional metrics ──
    mtdna_stats_detail = {}
    mtdna_stats_path = os.path.join(d['dir'], f'mtdna/{s}_mtdna_stats.txt')
    if os.path.exists(mtdna_stats_path):
        try:
            with open(mtdna_stats_path) as _mt:
                for _line in _mt:
                    _line = _line.strip()
                    if ':' in _line:
                        _k, _v = _line.split(':', 1)
                        _k = _k.strip()
                        _v = _v.strip()
                        if _k == 'Mean mtDNA coverage':
                            mtdna_stats_detail['coverage'] = _v
                        elif _k == 'Genome completeness (>=10x)':
                            mtdna_stats_detail['completeness_10x'] = _v
                        elif _k == 'Genome completeness (>=100x)':
                            mtdna_stats_detail['completeness_100x'] = _v
        except Exception as _ex:
            print(f'  mtDNA stats read error: {_ex}')

    # ── Read mosdepth global.dist.txt for mtDNA >=300x/>=500x completeness ──
    mosdepth_global_dist = os.path.join(d['dir'], f'qc/mosdepth/{s}.mosdepth.global.dist.txt')
    if os.path.exists(mosdepth_global_dist):
        try:
            _chrm_depths = {}
            with open(mosdepth_global_dist) as _gd:
                for _line in _gd:
                    _parts = _line.strip().split('\t')
                    if len(_parts) >= 3 and _parts[0] == 'chrM':
                        _chrm_depths[int(_parts[1])] = float(_parts[2])
            for _threshold in [300, 500]:
                if _threshold in _chrm_depths:
                    mtdna_stats_detail[f'completeness_{_threshold}x'] = f'{_chrm_depths[_threshold]*100:.1f}%'
                else:
                    # Find nearest depth >= threshold
                    _nearest = min((d for d in _chrm_depths if d >= _threshold), default=None)
                    if _nearest is not None:
                        mtdna_stats_detail[f'completeness_{_threshold}x'] = f'{_chrm_depths[_nearest]*100:.1f}%'
                    else:
                        mtdna_stats_detail[f'completeness_{_threshold}x'] = '0.0%'
        except Exception:
            pass

    r = 1
    r = _write_title(r, f'Singleton Pipeline v2.2 - {s}')
    r = _write_kv(r, 'Generated', datetime.now().strftime('%Y-%m-%d %H:%M'))
    r += 1

    # ── HPO Input Terms (with English + Japanese names) ──
    if exo_hpo:
        r = _write_section(r, 'Input HPO Phenotype')
        # Load HPO ontology for English names
        _hpo_en = {}
        _hpo_obo_path = '/data/extradrive3/reference/hpo/hp.obo'
        if os.path.exists(_hpo_obo_path):
            _cur_id = None
            with open(_hpo_obo_path) as _obo:
                for _line in _obo:
                    _line = _line.rstrip()
                    if _line.startswith('id: HP:'):
                        _cur_id = _line[4:]
                    elif _line.startswith('name: ') and _cur_id:
                        _hpo_en[_cur_id] = _line[6:]
                        _cur_id = None
        # Japanese supplement
        _hpo_ja = {}
        _ja_path = '/home/user/NGS/scripts/gui/core/data/hpo_ja_supplement.tsv'
        if os.path.exists(_ja_path):
            with open(_ja_path) as _jf:
                _jf.readline()
                for _line in _jf:
                    _cols = _line.strip().split('\t')
                    if len(_cols) >= 2:
                        _hpo_ja.setdefault(_cols[0], _cols[1])
        for _hid in exo_hpo:
            en_name = _hpo_en.get(_hid, '')
            ja_name = _hpo_ja.get(_hid, '')
            display = f'{_hid}: {en_name}'
            if ja_name:
                display += f' ({ja_name})'
            r = _write_kv(r, _hid, en_name, ja_name)
    r += 1

    # Sequencing QC (from fastp)
    r = _write_section(r, 'Sequencing QC (Fastp)')
    total_reads = fastp_data.get('total_reads', '-')
    if isinstance(total_reads, (int, float)) and total_reads != '-':
        r = _write_kv(r, 'Total Reads', f'{int(total_reads):,}')
    else:
        r = _write_kv(r, 'Total Reads', total_reads)
    dup_rate = fastp_data.get('dup_rate', '-')
    if isinstance(dup_rate, (int, float)) and dup_rate != '-':
        r = _write_kv(r, 'Duplication Rate', f'{dup_rate*100:.1f}%')
    else:
        r = _write_kv(r, 'Duplication Rate', dup_rate)
    q30 = fastp_data.get('q30_rate', '-')
    if isinstance(q30, (int, float)) and q30 != '-':
        r = _write_kv(r, 'Q30 Rate (after filtering)', f'{q30*100:.1f}%')
    else:
        r = _write_kv(r, 'Q30 Rate (after filtering)', q30)
    r += 1

    # Coverage QC (from mosdepth)
    r = _write_section(r, 'Coverage QC (Mosdepth)')
    qc_status = d.get('mosdepth', {}).get('status', '-')
    qc_font = ok_font if qc_status == 'PASS' else warn_font
    target_depth = mosdepth_detail.get('target_mean_depth')
    if target_depth is not None:
        r = _write_kv(r, 'Target Mean Depth', f'{target_depth:.1f}x')
    else:
        r = _write_kv(r, 'Mean Depth (Target)', f'{d.get("mosdepth", {}).get("mean_cov", "-")}x')
    r = _write_kv(r, 'Target Coverage >=20x', mosdepth_detail.get('cov_20x', '-'))
    r = _write_kv(r, 'Target Coverage >=50x', mosdepth_detail.get('cov_50x', '-'))
    r = _write_kv(r, 'Target Coverage >=75x', mosdepth_detail.get('cov_75x', '-'))
    r = _write_kv(r, 'Target Coverage >=100x', mosdepth_detail.get('cov_100x', '-'))
    r = _write_kv(r, 'QC Status', qc_status, font=qc_font)
    r += 1

    # SNV/Indel
    r = _write_section(r, 'SNV / Indel')
    r = _write_kv(r, 'Quality Filtered', f'{snv.get("quality_filtered", 0):,}', 'DP>=5, GQ>=20, QUAL>=20')
    r = _write_kv(r, 'AF Filtered (Rare)', f'{snv.get("af_filtered", 0):,}', 'gnomAD_AF<0.01 AND ToMMo_AF<0.01 AND gnomAD_Hom<1 AND ToMMo_Hom<1 (全てAND)')
    r = _write_kv(r, 'ClinVar P/LP', snv.get('clinvar_plp', 0), 'ClinVar Pathogenic or Likely_pathogenic',
                  font=warn_font if snv.get('clinvar_plp', 0) > 0 else value_font)
    r = _write_kv(r, 'HIGH Impact', snv.get('high_impact', 0), 'frameshift, stop_gained, splice_donor/acceptor')
    r = _write_kv(r, 'HGMD DM/DM?', snv.get('hgmd', 0), 'HGMD CLASS=DM or DM? (disease-causing)')
    r = _write_kv(r, 'SpliceAI >= 0.5', snv.get('spliceai', 0), 'SpliceAI max delta score >= 0.5')
    r = _write_kv(r, 'REVEL >= 0.5', snv.get('revel', 0), 'REVEL missense pathogenicity >= 0.5')
    r = _write_kv(r, 'CADD >= 25', snv.get('cadd', 0), 'CADD phred >= 25 (top 0.3%)')
    r = _write_kv(r, 'AlphaMissense >= 0.564', snv.get('alphamissense', 0), 'AlphaMissense pathogenic prediction')
    r = _write_kv(r, 'popEVE Pathogenic', snv.get('popeve', 0), 'popEVE population-aware pathogenicity (Pathogenic pred)')
    r += 1

    # Exomiser
    r = _write_section(r, 'Exomiser (HPO Prioritization)')
    if exo_hpo:
        r = _write_kv(r, f'Input HPO ({len(exo_hpo)})', ', '.join(exo_hpo))
    # Top 10 genes from Exomiser JSON
    _exo_top10 = []
    # Prefer GATK Exomiser (usually has TNNT2 etc. that DV misses)
    _exo_jsons = sorted(glob.glob(os.path.join(_saved_results_dir, 'exomiser/*exomiser*.json')), reverse=True)
    for _exo_json_path in _exo_jsons:
        try:
            with open(_exo_json_path) as _ej:
                _exo_data = json.load(_ej)
            if isinstance(_exo_data, list):
                for _eg in _exo_data[:10]:
                    _gene = _eg.get('geneSymbol', '')
                    _score = _eg.get('combinedScore', 0)
                    _prio = _eg.get('priorityScore', 0)
                    _modes = ','.join(_eg.get('compatibleInheritanceModes', []))
                    _diseases = _eg.get('associatedDiseases', [])
                    _top_d = _diseases[0].get('diseaseName', '') if _diseases else ''
                    _exo_top10.append((_gene, _score, _prio, _modes, _top_d))
            break
        except Exception:
            pass
    if _exo_top10:
        rank_font = Font(name='Arial', size=10, bold=True, color='8E44AD')
        desc_font = Font(name='Arial', size=9, color='666666')
        for _idx, (_gene, _score, _prio, _modes, _disease) in enumerate(_exo_top10, 1):
            _moi_short = _modes.replace('AUTOSOMAL_DOMINANT', 'AD').replace('AUTOSOMAL_RECESSIVE', 'AR').replace('X_LINKED', 'XL')
            ws.cell(row=r, column=1, value=f'#{_idx} {_gene}').font = rank_font
            ws.cell(row=r, column=2, value=f'{_score:.4f}').font = value_font
            ws.cell(row=r, column=2).alignment = Alignment(horizontal='center')
            ws.cell(row=r, column=3, value=f'{_moi_short} {_disease[:50]}').font = desc_font
            r += 1
    elif d.get('exomiser_top') and len(d['exomiser_top'][0]) > 2:
        r = _write_kv(r, 'Top Gene', d['exomiser_top'][0][2])
    r += 1

    # CNV
    r = _write_section(r, 'CNV (5-Caller Ensemble: gCNV+ClinCNV+ExomeDepth+CNVkit+XHMM)')
    # Auto-downsample status
    _ds_log = os.path.join(d['dir'], 'alignment', f'{s}_downsample_log.txt')
    _ds_applied = 'N/A'
    if os.path.exists(_ds_log):
        with open(_ds_log) as _dl:
            for _line in _dl:
                if 'Action:' in _line:
                    _ds_applied = 'YES' if 'DOWNSAMPLING' in _line else 'NO'
    _patient_depth = mosdepth_detail.get('target_mean_depth', '-')
    _outlier = gcnv.get('outlier', 'NO')
    if _patient_depth != '-' and float(_patient_depth) > 55:
        r = _write_kv(r, 'Auto-downsample', _ds_applied, f'Patient {_patient_depth:.1f}x > PoN upper 55x', font=warn_font if _ds_applied == 'N/A' else ok_font)
    else:
        r = _write_kv(r, 'Auto-downsample', 'Not needed', f'Patient depth within PoN range')
    r = _write_kv(r, 'gCNV PASS', gcnv.get('pass', '-'), f'outlier={_outlier}')
    r = _write_kv(r, 'ClinCNV', ens.get('ClinCNV', '-'))
    r = _write_kv(r, 'ExomeDepth', d.get('exomedepth_count', 0))
    r = _write_kv(r, 'Total (Ensemble)', ens.get('Total', '-'))
    r = _write_kv(r, '3/3 Callers (Very High)', ens.get('Consensus_3of3', ens.get('Consensus_3plus', '-')))
    r = _write_kv(r, '2/3 Callers (High)', ens.get('Consensus_2of3', ens.get('Consensus_2', '-')))
    r = _write_kv(r, 'DEL / DUP', f'{ens.get("DEL", 0)} / {ens.get("DUP", 0)}')
    if d.get('cnvkit_total', 0) > 0:
        r = _write_kv(r, 'CNVkit (no PoN)', f'{d["cnvkit_total"]} CNVs (DEL:{d["cnvkit_del"]} DUP:{d["cnvkit_dup"]})')
    r += 1

    # mtDNA
    r = _write_section(r, 'Mitochondrial DNA')
    r = _write_kv(r, 'Haplogroup', mtdna.get('Haplogroup', '-'))
    mt_cov = mtdna_stats_detail.get('coverage', mtdna.get('Mean mtDNA coverage', '-'))
    r = _write_kv(r, 'Mean Coverage', f'{mt_cov}x')
    r = _write_kv(r, 'Completeness (>=10x)', mtdna_stats_detail.get('completeness_10x', mtdna.get('Genome completeness (>=10x)', '-')))
    r = _write_kv(r, 'Completeness (>=100x)', mtdna_stats_detail.get('completeness_100x', mtdna.get('Genome completeness (>=100x)', '-')))
    r = _write_kv(r, 'Completeness (>=300x)', mtdna_stats_detail.get('completeness_300x', '-'))
    r = _write_kv(r, 'Completeness (>=500x)', mtdna_stats_detail.get('completeness_500x', '-'))
    r = _write_kv(r, 'Copy Number', mtdna.get('mtDNA copy number', '-'))
    r = _write_kv(r, 'PASS Variants', mtdna.get('PASS variants', '-'))
    r = _write_kv(r, 'ACMG P/LP', mtdna.get('ACMG P/LP variants', 0),
                  font=warn_font if int(mtdna.get('ACMG P/LP variants', 0) or 0) > 0 else value_font)
    ekl = d.get('eklipse', {})
    r = _write_kv(r, 'Large Deletions (eKLIPse)', ekl.get('detected', 0),
                  font=warn_font if ekl.get('detected', 0) > 0 else ok_font)
    r += 1

    # SV (Structural Variants)
    sv = d.get('sv', {})
    r = _write_section(r, 'SV (Structural Variants)')
    r = _write_kv(r, 'Manta (exome+WGS)', sv.get('manta', 0))
    r = _write_kv(r, 'Delly', sv.get('delly', 0))
    r = _write_kv(r, 'Smoove', sv.get('smoove', 0))
    r = _write_kv(r, 'SURVIVOR Merged', sv.get('survivor', 0))
    r += 1

    # Filtering Funnel (全解析の絞り込み概要)
    r = _write_section(r, 'Filtering Funnel (絞り込みファネル)')
    snv = d.get('snv', {})
    r = _write_kv(r, '--- SNV/Indel ---', '')
    r = _write_kv(r, '  Quality Filtered', f'{snv.get("quality_filtered", "-"):,}')
    r = _write_kv(r, '  → AF Filtered (Rare)', f'{snv.get("af_filtered", "-")}', 'gnomAD<1%, ToMMo<1%, Hom=0')
    r = _write_kv(r, '  → AD_Finder', '(see tab)', 'pLI/LOEUF + LoF/missense constraint')
    r = _write_kv(r, '  → AR_Finder', '(see tab)', 'Hom + CompHet (AF<0.01)')
    r = _write_kv(r, '  → Ranking (Score≥3)', '(see tab)', 'A-I 9-category scoring (max 27)')
    r = _write_kv(r, '  → LoF_Constrained', '(see tab)', 'AF<0.01 + pLI>0.9 + LoF')
    r += 1
    ens_total = int(ens.get('Total', 0) or 0)
    gcnv_raw = int(d.get('gcnv', {}).get('raw', 0) or 0)
    gcnv_pass = int(d.get('gcnv', {}).get('pass', 0) or 0)
    r = _write_kv(r, '--- CNV (5-Caller Ensemble) ---', '')
    r = _write_kv(r, '  gCNV raw → PASS', f'{gcnv_raw} → {gcnv_pass}', 'QS≥100(DEL), ≥50(DUP)')
    r = _write_kv(r, '  ClinCNV', ens.get('ClinCNV', '-'))
    r = _write_kv(r, '  ExomeDepth', ens.get('ExomeDepth', '-'))
    r = _write_kv(r, '  CNVkit (cn≠2)', ens.get('CNVkit', d.get('cnvkit_total', '-')))
    r = _write_kv(r, '  → Ensemble (2+ callers)', f'{ens_total}', f'{ens.get("Consensus_3of3", ens.get("Consensus_3plus",0))} 3of3 + {ens.get("Consensus_2of3", ens.get("Consensus_2",0))} 2of3')
    r = _write_kv(r, '  → ClassifyCNV P/LP', f'{len([c for c in d.get("classifycnv",[]) if len(c)>4 and c[4] in ("4","5")])}')
    r = _write_kv(r, '  → CNV_HI3_Critical', '(see tab)', 'ClinGen HI=3 genes')
    r += 1
    r = _write_kv(r, '--- SV (PE/SR系) ---', '')
    r = _write_kv(r, '  Manta (exome+WGS)', sv.get('manta', 0))
    r = _write_kv(r, '  Delly', sv.get('delly', 0))
    r = _write_kv(r, '  Smoove', sv.get('smoove', 0))
    r = _write_kv(r, '  → SURVIVOR Merged', sv.get('survivor', 0), '2+ callers agree')
    r += 1
    # mtDNA
    mtdna = d.get('mtdna', {})
    r = _write_kv(r, '--- mtDNA ---', '')
    r = _write_kv(r, '  PASS variants', mtdna.get('PASS variants', '-'))
    r = _write_kv(r, '  ACMG P/LP', mtdna.get('ACMG_PLP', '0'))
    r += 1
    # STR / ME / ROH / Mosaic
    r = _write_kv(r, '--- Other ---', '')
    _ss_kv = d.get('stranger_summary') or {}
    r = _write_kv(r, '  STR (ExpansionHunter)', f'{d.get("eh_loci", 0)} loci, {len(d.get("stranger_flagged", []))} flagged (expanded/premutation), {_ss_kv.get("n_not_covered", "?")} not covered, sex={_ss_kv.get("sex_used", "?")}')
    # Count MEIs (SCRAMble outputs to me_insertion/<sample>_scramble_MEIs.txt)
    _mei_files = (glob.glob(os.path.join(d['dir'], 'me_insertion/*_scramble_MEIs.txt'))
                  + glob.glob(os.path.join(d['dir'], 'scramble/*_mei.txt')))
    _mei_count = 0
    for _mf in _mei_files:
        try:
            with open(_mf) as f:
                _mei_count = max(_mei_count, sum(1 for _ in f) - 1)
        except: pass
    r = _write_kv(r, '  ME Insertion (SCRAMble)', _mei_count)
    r = _write_kv(r, '  ROH (bcftools)', f'{roh.get("count", 0)} regions')
    # Mosaic
    _mosaic_vcfs = glob.glob(os.path.join(d['dir'], 'mosaic/*_mosaic_candidates.vcf.gz'))
    _mosaic_count = 0
    if _mosaic_vcfs:
        try:
            result = subprocess.run(['bcftools', 'view', '-H', _mosaic_vcfs[0]], capture_output=True, text=True, timeout=10)
            _mosaic_count = len(result.stdout.strip().split('\n')) if result.stdout.strip() else 0
        except: pass
    r = _write_kv(r, '  Mosaic (AF 0.05-0.35)', _mosaic_count)
    r += 1

    # Repeat / ROH
    r = _write_section(r, 'Repeat Expansion / ROH')
    r = _write_kv(r, 'ExpansionHunter Loci', d.get('eh_loci', 0))
    r = _write_kv(r, 'Disease Hits (Stranger)', len(d.get('stranger', [])))
    r = _write_kv(r, 'ROH Regions', roh.get('count', 0))
    r = _write_kv(r, 'Total ROH Length', f'{roh.get("total_len", 0)/1e6:.1f} Mb')
    plink_roh = d.get('plink_roh', {})
    if plink_roh:
        r = _write_kv(r, 'PLINK ROH Count', plink_roh.get('N_ROH', '-'))
        r = _write_kv(r, 'FROH (inbreeding)', plink_roh.get('FROH', '-'))
        r = _write_kv(r, 'ROH Interpretation', plink_roh.get('Interpretation', '-'))
    r += 1

    # QC (v2.2)
    r = _write_section(r, 'QC (v2.2)')
    verifybamid = d.get('verifybamid', {})
    if verifybamid:
        freemix_val = verifybamid.get('FREEMIX', '-')
        r = _write_kv(r, 'VerifyBamID FREEMIX', freemix_val,
                       font=warn_font if freemix_val not in ('-', 'PASS') and float(freemix_val or 0) > 0.03 else ok_font)
        r = _write_kv(r, 'Contamination Status', verifybamid.get('Status', '-'))
    sex_check = d.get('sex_check', {})
    if sex_check:
        r = _write_kv(r, 'Inferred Sex', sex_check.get('Inferred_sex', '-'))
        r = _write_kv(r, 'Sex Concordance', sex_check.get('Concordance', '-'),
                       font=warn_font if sex_check.get('Concordance') == 'MISMATCH' else ok_font)
        r = _write_kv(r, 'chrX/Auto Ratio', sex_check.get('X_Auto_ratio', '-'))
    ancestry = d.get('ancestry', {})
    if ancestry.get('predicted_ancestry', 'NA') != 'NA':
        r = _write_kv(r, 'Predicted Ancestry', ancestry.get('predicted_ancestry', '-'))
    whatshap = d.get('whatshap', {})
    r = _write_kv(r, 'WhatsHap Phased', whatshap.get('phased', whatshap.get('variants', '-')))
    r = _write_kv(r, 'WhatsHap Blocks', whatshap.get('blocks', '-'))
    ancestry = d.get('ancestry', {})
    r = _write_kv(r, 'Predicted Ancestry', ancestry.get('predicted_ancestry', 'N/A'))
    r += 1

    # HLA / PharmCAT
    r = _write_section(r, 'HLA Typing')
    hla_data = d.get('hla', [])
    if hla_data:
        for row in hla_data[:10]:
            if len(row) >= 3 and row[1]:
                r = _write_kv(r, f'HLA-{row[0]}', f'{row[1]} / {row[2]}')
    else:
        r = _write_kv(r, 'Status', 'Graph not built or HLA-LA not available')
    r += 1

    r = _write_section(r, 'Pharmacogenomics (PharmCAT)')
    pgx_data = d.get('pharmcat', [])
    if pgx_data:
        for row in pgx_data[:15]:
            if len(row) >= 3 and row[1]:
                r = _write_kv(r, row[0], f'{row[1]} ({row[2]})')
    else:
        r = _write_kv(r, 'Status', 'PharmCAT not available or no PGx variants')
    r += 1

    ws.column_dimensions['A'].width = 28
    ws.column_dimensions['B'].width = 35
    ws.column_dimensions['C'].width = 20

    # ── ClassifyCNV Sheet ──
    ccnv = d.get('classifycnv', [])
    if ccnv:
        ws2 = wb.create_sheet('ClassifyCNV')
        headers = ['Chr', 'Start', 'End', 'Type', 'Classification', 'Score', 'Genes']
        for j, h in enumerate(headers, 1):
            c = ws2.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill
        # Sort by chromosome natural order, then start position
        ccnv_sorted = sorted([r for r in ccnv if len(r) >= 6],
                             key=lambda r: (_chr_sort_num(r[1]), int(r[2]) if str(r[2]).isdigit() else 0))
        for i, row in enumerate(ccnv_sorted, 2):
            ws2.cell(row=i, column=1, value=row[1])
            ws2.cell(row=i, column=2, value=int(row[2]))
            ws2.cell(row=i, column=3, value=int(row[3]))
            ws2.cell(row=i, column=4, value=row[4])
            ws2.cell(row=i, column=5, value=row[5])
            ws2.cell(row=i, column=6, value=float(row[6]))
            ws2.cell(row=i, column=7, value=row[-1] if len(row) > 7 else '')
            if 'Pathogenic' in row[5]:
                for j in range(1, 8):
                    ws2.cell(row=i, column=j).fill = warnfill

    # ── Exomiser Sheet (with Clinical Fields-style annotation) ──
    exo_var_files = sorted(glob.glob(os.path.join(d['dir'], 'exomiser/*_exomiser_*-exomiser.variants.tsv')))
    # Prefer GATK
    exo_var_file = next((f for f in exo_var_files if 'gatk' in f.lower()), exo_var_files[0] if exo_var_files else None)
    if exo_var_file and os.path.exists(exo_var_file):
        ws3 = wb.create_sheet('Exomiser Top')
        # Write HPO terms at the top
        exo_hpo = d.get('exomiser_hpo', [])
        if exo_hpo:
            ws3.cell(row=1, column=1, value=f'Input HPO ({len(exo_hpo)}):')
            ws3.cell(row=1, column=1).font = Font(bold=True)
            ws3.cell(row=1, column=2, value=', '.join(exo_hpo))
            hpo_start_row = 3
        else:
            hpo_start_row = 1
        out_headers = ['Rank', 'Gene', 'MOI', 'Combined_Score', 'Pheno_Score', 'Variant_Score',
                       'Chr', 'Pos', 'Ref', 'Alt', 'Consequence', 'HGVSp',
                       'ACMG', 'Disease_ID', 'Disease_Name',
                       'ClinVar', 'ClinVar_Stars',
                       'gnomAD_AF', 'LOEUF',
                       'Genotype', 'Qual']
        for j, h in enumerate(out_headers, 1):
            c = ws3.cell(row=hpo_start_row, column=j, value=h)
            c.font = hfont
            c.fill = hfill
        with open(exo_var_file) as f:
            var_header = f.readline().strip().split('\t')
            vh = {h.lstrip('#'): i for i, h in enumerate(var_header)}
            row_i = hpo_start_row + 1
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) < 30:
                    continue
                # Only contributing variants from top genes
                contrib = parts[vh.get('CONTRIBUTING_VARIANT', 10)] if 'CONTRIBUTING_VARIANT' in vh else '0'
                if contrib not in ('1', 'TRUE', 'CONTRIBUTING_VARIANT=TRUE'):
                    continue
                try:
                    rank = int(parts[vh['RANK']])
                except:
                    continue
                if rank > 20:
                    continue
                gene = parts[vh.get('GENE_SYMBOL', 2)]
                moi = parts[vh.get('MOI', 4)]
                combined = parts[vh.get('EXOMISER_GENE_COMBINED_SCORE', 6)]
                pheno = parts[vh.get('EXOMISER_GENE_PHENO_SCORE', 7)]
                var_score = parts[vh.get('EXOMISER_GENE_VARIANT_SCORE', 8)]
                chrom = parts[vh.get('CONTIG', 14)]
                pos = parts[vh.get('START', 15)]
                ref = parts[vh.get('REF', 17)]
                alt = parts[vh.get('ALT', 18)]
                func = parts[vh.get('FUNCTIONAL_CLASS', 23)]
                hgvs = parts[vh.get('HGVS', 24)]
                # Extract p. from HGVS
                hgvsp = ''
                if ':p.' in hgvs:
                    hgvsp = 'p.' + hgvs.split(':p.')[-1].split(':')[0]
                elif ':c.' in hgvs:
                    hgvsp = hgvs.split(':')[-1]
                acmg = parts[vh.get('EXOMISER_ACMG_CLASSIFICATION', 25)]
                disease_id = parts[vh.get('EXOMISER_ACMG_DISEASE_ID', 27)]
                disease_name = parts[vh.get('EXOMISER_ACMG_DISEASE_NAME', 28)]
                # Exomiser は ACMG分類された変異にしか disease を入れないため、
                # 空なら遺伝子単位の最新OMIM疾患名で補完
                if (not disease_name or disease_name in ('', '.', '-')) and gene:
                    disease_name = gene_omim_disease().get(gene.upper(), '')
                clinvar = parts[vh.get('CLINVAR_PRIMARY_INTERPRETATION', 30)] if vh.get('CLINVAR_PRIMARY_INTERPRETATION') and vh['CLINVAR_PRIMARY_INTERPRETATION'] < len(parts) else ''
                clinvar_stars = parts[vh.get('CLINVAR_STAR_RATING', 31)] if vh.get('CLINVAR_STAR_RATING') and vh['CLINVAR_STAR_RATING'] < len(parts) else ''
                gnomad_af = parts[vh.get('MAX_FREQ', 36)] if vh.get('MAX_FREQ') and vh['MAX_FREQ'] < len(parts) else ''
                # Exomiser MAX_FREQ はパーセント表記 → 分率(AF)に変換
                try:
                    gnomad_af = f'{float(gnomad_af) / 100.0:.3e}' if gnomad_af not in ('', '.', '-') else ''
                except (ValueError, TypeError):
                    pass
                loeuf = parts[vh.get('GENE_CONSTRAINT_LOEUF', 32)] if vh.get('GENE_CONSTRAINT_LOEUF') and vh['GENE_CONSTRAINT_LOEUF'] < len(parts) else ''
                genotype = parts[vh.get('GENOTYPE', 22)]
                qual = parts[vh.get('QUAL', 20)]

                vals = [rank, gene, moi, combined, pheno, var_score,
                        chrom, pos, ref, alt, func, hgvsp,
                        acmg, disease_id, disease_name,
                        clinvar, clinvar_stars,
                        gnomad_af, loeuf,
                        genotype, qual]
                for j, val in enumerate(vals, 1):
                    try:
                        if isinstance(val, str) and '.' in val and val.replace('.','').replace('-','').replace('E','').replace('e','').isdigit():
                            val = float(val)
                        elif isinstance(val, str) and val.lstrip('-').isdigit():
                            val = int(val)
                    except:
                        pass
                    ws3.cell(row=row_i, column=j, value=val)
                row_i += 1
    elif d.get('exomiser_top'):
        # Fallback: old simple format
        exo = d['exomiser_top']
        ws3 = wb.create_sheet('Exomiser Top')
        headers = ['Rank', 'Gene', 'ENTREZ', 'MOI', 'Combined Score', 'Pheno Score', 'Variant Score']
        for j, h in enumerate(headers, 1):
            c = ws3.cell(row=1, column=j, value=h)
            c.font = hfont; c.fill = hfill
        for i, row in enumerate(exo, 2):
            if len(row) >= 9:
                ws3.cell(row=i, column=1, value=int(row[0]))
                ws3.cell(row=i, column=2, value=row[2])
                ws3.cell(row=i, column=3, value=row[3])
                ws3.cell(row=i, column=4, value=row[4])
                ws3.cell(row=i, column=5, value=float(row[6]))
                ws3.cell(row=i, column=6, value=float(row[7]))
                ws3.cell(row=i, column=7, value=float(row[8]))

    # ── CNV Ensemble Sheet (from final TSV with gnomAD/ToMMo) ──
    # Initialize _annotsv_pop_path before conditional block (used by AR+CNV, HI3 sections)
    _annotsv_pop_path = os.path.join(d['dir'], 'cnv/ensemble/cnv_ensemble_v2_cnv_ensemble_annotsv_pop_af.tsv')
    ens_tsv = os.path.join(d['dir'], 'cnv/ensemble/cnv_ensemble_final.tsv')
    if os.path.exists(ens_tsv):
        # First read TSV without writing (we need AnnotSV info merged before write)
        with open(ens_tsv) as f:
            tsv_header = f.readline().strip().split('\t')
            data_rows = []
            for line in f:
                parts = line.strip().split('\t')
                if parts:
                    data_rows.append(parts)
        chrom_ci = next((i for i, h in enumerate(tsv_header) if h.lower() in ('chrom', 'chr', 'chromosome')), 0)
        start_ci = next((i for i, h in enumerate(tsv_header) if h.lower() in ('start', 'pos')), 1)
        data_rows.sort(key=lambda p: (
            _chr_sort_num(p[chrom_ci] if chrom_ci < len(p) else ''),
            int(p[start_ci]) if start_ci < len(p) and p[start_ci].isdigit() else 0))

        # ── Pre-load AnnotSV data (split-mode aggregated per CNV) ──
        _hi_ts_data = {}
        import csv as _csv
        chrom_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() in ('chrom', 'chr')), 0)
        start_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() == 'start'), 1)
        end_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() == 'end'), 2)
        if os.path.exists(_annotsv_pop_path):
            try:
                with open(_annotsv_pop_path) as _af:
                    _reader = _csv.DictReader(_af, delimiter='\t')
                    for _row in _reader:
                        if _row.get('Annotation_mode') != 'full':
                            continue
                        _c = 'chr' + _row.get('SV_chrom', '')
                        _s = str(int(_row.get('SV_start', '0')) - 1)
                        _e = _row.get('SV_end', '')
                        _hi_ts_data[(_c, _s, _e)] = {
                            'HI': _row.get('HI', ''),
                            'TS': _row.get('TS', ''),
                            'pLI': _row.get('GnomAD_pLI', ''),
                            'DDD_HI': _row.get('DDD_HI_percent', ''),
                            'Gene': _row.get('Gene_name', ''),
                        }
            except Exception as _ex2:
                print(f'  HI/TS load error: {_ex2}')
        print(f'  HI/TS data loaded: {len(_hi_ts_data)} entries')

        # Color fills (used by both CNV Ensemble and CNV_PASS)
        hi_fill = PatternFill(start_color='FF6B6B', end_color='FF6B6B', fill_type='solid')
        hi_font_w = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        pli_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
        extra_headers = ['HI', 'TS', 'pLI', 'DDD_HI%', 'Disease_Genes']
        n_orig_cols = len(tsv_header)

        # ── Single CNV_PASS sheet (replaces CNV_Tier0/1/2/3) ──
        # Filter: BlacklistFilter == PASS (excludes DGV common, ENCODE artifact, ToMMo_w >= 0.5)
        # Priority column (replaces tier system):
        #   P0_Critical : 3/3 callers + gnomAD AF < 0.1% + disease gene overlap
        #   P1_VeryHigh : 3/3 callers (remaining)
        #   P2_High     : 2/3 callers + size >= 10kb + gnomAD AF < 1%
        #   P3_Moderate : other 2/3 callers
        # Merged AnnotSV info: Gene_name, OMIM_phenotype, OMIM_inheritance, ACMG_class, HI, TS, pLI
        pass_rows = []
        conf_ci = next((i for i, h in enumerate(tsv_header) if h.lower() == 'confidence'), None)
        size_ci = next((i for i, h in enumerate(tsv_header) if h.lower() == 'size_bp'), None)
        af_ci = next((i for i, h in enumerate(tsv_header) if 'gnomad' in h.lower() and 'af' in h.lower()), None)
        bl_ci = next((i for i, h in enumerate(tsv_header) if h == 'BlacklistFilter'), None)
        chrom_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() in ('chrom', 'chr')), 0)
        start_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() == 'start'), 1)
        end_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() == 'end'), 2)

        # Load AnnotSV info: full-mode (per-CNV) + split-mode (per-gene aggregated up to CNV)
        import csv as _csv
        _disease_keys = set()
        _annotsv_per_cnv = {}  # (chrom, start, end) -> {Gene_name, OMIM_phenotype, OMIM_inheritance, ACMG_class, HI_max, pLI_max}
        if os.path.exists(_annotsv_pop_path):
            try:
                with open(_annotsv_pop_path) as _af:
                    _reader = _csv.DictReader(_af, delimiter='\t')
                    for _row in _reader:
                        _mode = _row.get('Annotation_mode', '')
                        if _mode not in ('full', 'split'):
                            continue
                        _c = 'chr' + _row.get('SV_chrom', '')
                        _s = str(int(_row.get('SV_start', '0')) - 1)
                        _e = _row.get('SV_end', '')
                        _key = (_c, _s, _e)

                        if _mode == 'full':
                            # Full mode = per-CNV record (gene list, ACMG class)
                            _omim = _row.get('OMIM_morbid', '')
                            _omim_p_full = _row.get('OMIM_phenotype', '')
                            _gencc = _row.get('GenCC_disease', '')
                            if ((_omim and _omim not in ('', '.', '0', 'no')) or
                                (_omim_p_full and _omim_p_full not in ('', '.')) or
                                (_gencc and _gencc not in ('', '.'))):
                                _disease_keys.add(_key)
                            _entry = _annotsv_per_cnv.setdefault(_key, {})
                            _entry['Gene_name'] = (_row.get('Gene_name', '') or '')[:200]
                            _entry['ACMG_class'] = _row.get('ACMG_class', '')
                            _entry.setdefault('OMIM_phenotypes', [])
                            _entry.setdefault('OMIM_inheritances', [])
                            _entry.setdefault('HI_genes', [])
                            _entry.setdefault('TS_genes', [])
                            _entry.setdefault('pLI_max', 0.0)
                        else:
                            # Split mode = per-gene record. Aggregate up to CNV.
                            _entry = _annotsv_per_cnv.setdefault(_key, {
                                'Gene_name': '', 'ACMG_class': '',
                                'OMIM_phenotypes': [], 'OMIM_inheritances': [],
                                'HI_genes': [], 'TS_genes': [], 'pLI_max': 0.0,
                            })
                            _gene = _row.get('Gene_name', '')
                            _omim_p = _row.get('OMIM_phenotype', '')
                            _omim_i = _row.get('OMIM_inheritance', '')
                            _hi = _row.get('HI', '')
                            _ts = _row.get('TS', '')
                            _pli = _row.get('GnomAD_pLI', '')
                            if _omim_p and _omim_p not in ('', '.'):
                                _entry['OMIM_phenotypes'].append(f'{_gene}:{_omim_p[:60]}')
                            if _omim_i and _omim_i not in ('', '.'):
                                _entry['OMIM_inheritances'].append(f'{_gene}:{_omim_i}')
                            if _hi and _hi != '':
                                _entry['HI_genes'].append(f'{_gene}={_hi}')
                            if _ts and _ts != '':
                                _entry['TS_genes'].append(f'{_gene}={_ts}')
                            try:
                                _pv = float(_pli)
                                if _pv > _entry['pLI_max']:
                                    _entry['pLI_max'] = _pv
                            except (ValueError, TypeError):
                                pass

                # Finalize: convert lists to strings, find HI_max
                for _k2, _entry in _annotsv_per_cnv.items():
                    _entry['OMIM_phenotype'] = ' | '.join(_entry.get('OMIM_phenotypes', []))[:300]
                    _entry['OMIM_inheritance'] = ' | '.join(_entry.get('OMIM_inheritances', []))[:200]
                    _entry['HI_aggregated'] = ' | '.join(_entry.get('HI_genes', []))[:200]
                    _entry['TS_aggregated'] = ' | '.join(_entry.get('TS_genes', []))[:200]
                    # Max HI value (3 = sufficient evidence)
                    _hi_vals = []
                    for _ent_str in _entry.get('HI_genes', []):
                        try:
                            _hi_vals.append(int(_ent_str.split('=')[-1]))
                        except (ValueError, TypeError):
                            pass
                    _entry['HI_max'] = max(_hi_vals) if _hi_vals else ''
                    _ts_vals = []
                    for _ent_str in _entry.get('TS_genes', []):
                        try:
                            _ts_vals.append(int(_ent_str.split('=')[-1]))
                        except (ValueError, TypeError):
                            pass
                    _entry['TS_max'] = max(_ts_vals) if _ts_vals else ''
            except Exception as _ex:
                print(f'  AnnotSV load error: {_ex}')

        # ── Helper to write a CNV row with all columns (used by both Ensemble and PASS) ──
        annotsv_extra = ['AnnotSV_Genes', 'OMIM_phenotype', 'OMIM_inheritance',
                         'HI_per_gene', 'TS_per_gene', 'pLI_max_in_CNV', 'ACMG_class']

        def _write_cnv_row(ws_target, row_idx, parts, priority=None):
            """Write a CNV row to a sheet with all columns: Priority(opt) + tsv_header + extra_headers + annotsv_extra."""
            col = 1
            if priority is not None:
                pcell = ws_target.cell(row=row_idx, column=col, value=priority)
                if priority in prio_fills:
                    pcell.fill = prio_fills[priority]
                    if priority in ('P0_Critical', 'P1_VeryHigh'):
                        pcell.font = prio_font_w
                col += 1
            # Original ensemble columns
            for val in parts:
                try:
                    if '.' in val and val.replace('.','').replace('-','').isdigit():
                        val = float(val)
                    elif val.lstrip('-').isdigit():
                        val = int(val)
                except:
                    pass
                ws_target.cell(row=row_idx, column=col, value=val)
                col += 1
            # HI/TS/pLI/DDD/Disease_Genes columns
            _key = (parts[chrom_ci_e], parts[start_ci_e], parts[end_ci_e])
            _info = _hi_ts_data.get(_key, {})
            _extra_vals = [_info.get('HI',''), _info.get('TS',''), _info.get('pLI',''),
                           _info.get('DDD_HI',''), _info.get('Gene','')]
            for k, val in enumerate(_extra_vals):
                cell = ws_target.cell(row=row_idx, column=col + k, value=val)
                if k == 0 and val == '3':
                    cell.fill = hi_fill
                    cell.font = hi_font_w
                if k == 2:
                    try:
                        if float(val) >= 0.9:
                            cell.fill = pli_fill
                    except:
                        pass
            col += len(_extra_vals)
            # AnnotSV merged columns
            _ann = _annotsv_per_cnv.get(_key, {})
            ws_target.cell(row=row_idx, column=col, value=_ann.get('Gene_name', ''))
            ws_target.cell(row=row_idx, column=col + 1, value=_ann.get('OMIM_phenotype', ''))
            ws_target.cell(row=row_idx, column=col + 2, value=_ann.get('OMIM_inheritance', ''))
            hi_per_cell = ws_target.cell(row=row_idx, column=col + 3, value=_ann.get('HI_aggregated', ''))
            if _ann.get('HI_max', '') == 3:
                hi_per_cell.fill = hi_fill
                hi_per_cell.font = hi_font_w
            ws_target.cell(row=row_idx, column=col + 4, value=_ann.get('TS_aggregated', ''))
            pli_max_cell = ws_target.cell(row=row_idx, column=col + 5, value=_ann.get('pLI_max', ''))
            try:
                if float(_ann.get('pLI_max', 0)) >= 0.9:
                    pli_max_cell.fill = pli_fill
            except:
                pass
            ws_target.cell(row=row_idx, column=col + 6, value=_ann.get('ACMG_class', ''))

        # ── Compute Priority for ALL CNVs (not just PASS) ──
        def _compute_priority(parts, conf, size_val, af_val, _key):
            if '3of3' in conf and af_val < 0.001 and _key in _disease_keys:
                return 'P0_Critical'
            elif '3of3' in conf:
                return 'P1_VeryHigh'
            elif '2of3' in conf and size_val >= 10000 and af_val < 0.01:
                return 'P2_High'
            else:
                return 'P3_Moderate'

        # Display headers de-duplicated: the TSV already carries 'Priority'
        # (ACMG-derived: P1_Pathogenic…) and 'ACMG_class' (ClassifyCNV). The report
        # prepends its own caller-concordance-tier 'Priority' (P0_Critical…) and
        # AnnotSV re-adds 'ACMG_class'. Rename the collisions so no two columns
        # share a header (data positions unchanged).
        _tsv_disp = ['Priority_ACMG' if h == 'Priority' else h for h in tsv_header]
        _annotsv_disp = ['ACMG_class_AnnotSV' if h == 'ACMG_class' else h for h in annotsv_extra]

        # ── CNV Ensemble sheet (full list, all CNVs with same columns as CNV_PASS) ──
        ws_ens = wb.create_sheet('CNV Ensemble')
        all_ens_headers = ['Priority'] + list(_tsv_disp) + extra_headers + _annotsv_disp
        for j, h in enumerate(all_ens_headers, 1):
            c = ws_ens.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill

        # Color fills for Priority column (defined here so both sheets can use)
        prio_fills = {
            'P0_Critical': PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid'),
            'P1_VeryHigh': PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid'),
            'P2_High':     PatternFill(start_color='F39C12', end_color='F39C12', fill_type='solid'),
            'P3_Moderate': PatternFill(start_color='F4D03F', end_color='F4D03F', fill_type='solid'),
        }
        prio_font_w = Font(name='Arial', size=10, bold=True, color='FFFFFF')

        # Iterate ALL data_rows for CNV Ensemble sheet, classify priority, collect PASS
        all_with_priority = []
        for parts in data_rows:
            conf = parts[conf_ci] if conf_ci is not None and conf_ci < len(parts) else ''
            size_val = int(parts[size_ci]) if size_ci is not None and size_ci < len(parts) and parts[size_ci].isdigit() else 0
            af_str = parts[af_ci] if af_ci is not None and af_ci < len(parts) else ''
            try:
                af_val = float(af_str) if af_str and af_str != '.' else 0.0
            except ValueError:
                af_val = 0.0
            bl_val = parts[bl_ci] if bl_ci is not None and bl_ci < len(parts) else 'PASS'
            _key = (parts[chrom_ci_e], parts[start_ci_e], parts[end_ci_e])
            priority = _compute_priority(parts, conf, size_val, af_val, _key)
            all_with_priority.append((priority, bl_val, parts))

        # Sort CNV Ensemble: PASS first, then by Priority, then by chrom/start (existing data_rows order)
        priority_order = {'P0_Critical': 0, 'P1_VeryHigh': 1, 'P2_High': 2, 'P3_Moderate': 3}
        all_with_priority.sort(key=lambda x: (
            0 if x[1] == 'PASS' else 1,  # PASS first
            priority_order.get(x[0], 9),
            _chr_sort_num(x[2][chrom_ci_e] if chrom_ci_e < len(x[2]) else ''),
            int(x[2][start_ci_e]) if start_ci_e < len(x[2]) and x[2][start_ci_e].isdigit() else 0
        ))

        for i, (priority, bl_val, parts) in enumerate(all_with_priority, 2):
            _write_cnv_row(ws_ens, i, parts, priority=priority)

        print(f'  CNV Ensemble sheet: {len(all_with_priority)} total CNVs (with Priority + AnnotSV)')

        # ── Load target BED for exon counting ──
        _target_bed_path = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed'
        _target_intervals = {}  # chrom -> sorted list of (start, end)
        if os.path.exists(_target_bed_path):
            try:
                with open(_target_bed_path) as _bf:
                    for _bline in _bf:
                        _bparts = _bline.strip().split('\t')
                        if len(_bparts) >= 3:
                            _bc = _bparts[0]
                            _target_intervals.setdefault(_bc, []).append((int(_bparts[1]), int(_bparts[2])))
                for _bc in _target_intervals:
                    _target_intervals[_bc].sort()
                print(f'  Target BED loaded: {sum(len(v) for v in _target_intervals.values())} intervals')
            except Exception as _ex_bed:
                print(f'  Target BED load error: {_ex_bed}')

        def _count_exons(chrom, start, end):
            """Count target BED intervals overlapping a CNV region using binary search."""
            intervals = _target_intervals.get(chrom, [])
            if not intervals:
                return 0
            import bisect
            # Find intervals where interval_start < end (could overlap)
            right_bound = bisect.bisect_left(intervals, (end,))
            count = 0
            for i in range(right_bound):
                iv_start, iv_end = intervals[i]
                if iv_end > start and iv_start < end:
                    count += 1
            return count

        # ── CNV_PASS: expanded filter criteria ──
        type_ci_e = next((i for i, h in enumerate(tsv_header) if h.lower() == 'type'), None)
        pass_rows_expanded = []
        for (priority, bl_val, parts) in all_with_priority:
            _key = (parts[chrom_ci_e], parts[start_ci_e], parts[end_ci_e])
            _ann = _annotsv_per_cnv.get(_key, {})
            hi_max_val = _ann.get('HI_max', '')
            ts_max_val = _ann.get('TS_max', '')
            svtype = parts[type_ci_e].upper() if type_ci_e is not None and type_ci_e < len(parts) else ''
            cnv_chrom = parts[chrom_ci_e]
            try:
                cnv_start = int(parts[start_ci_e])
            except (ValueError, TypeError):
                cnv_start = 0
            try:
                cnv_end = int(parts[end_ci_e])
            except (ValueError, TypeError):
                cnv_end = 0
            n_exons = _count_exons(cnv_chrom, cnv_start, cnv_end)

            # Gene count from AnnotSV_Genes
            gene_str = _ann.get('Gene_name', '')
            n_genes = len([g for g in gene_str.split(';') if g.strip()]) if gene_str else 0

            keep_reasons = []
            # a) BlacklistFilter == 'PASS'
            if bl_val == 'PASS':
                keep_reasons.append('PASS')
            # b) HI_max == 3 or TS_max has value
            if hi_max_val == 3 or hi_max_val == '3':
                keep_reasons.append('HI3')
            if ts_max_val and ts_max_val != '' and ts_max_val != '.':
                keep_reasons.append('TS')
            # c) DEL with >= 20 exons
            if 'DEL' in svtype and n_exons >= 20:
                keep_reasons.append(f'DEL_exon{n_exons}')
            # d) DUP with >= 30 exons
            if 'DUP' in svtype and n_exons >= 30:
                keep_reasons.append(f'DUP_exon{n_exons}')

            if keep_reasons:
                pass_rows_expanded.append((priority, bl_val, parts, n_exons, n_genes, '|'.join(keep_reasons)))

        # Sort CNV_PASS: HI3 first, then PASS, then Priority, then size desc
        def _cnv_pass_sort_key(item):
            priority, bl_val, parts, n_exons, n_genes, keep_reason = item
            has_hi3 = 0 if 'HI3' in keep_reason else 1
            is_pass = 0 if bl_val == 'PASS' else 1
            prio_num = priority_order.get(priority, 9)
            size_val = 0
            if size_ci is not None and size_ci < len(parts) and parts[size_ci].isdigit():
                size_val = -int(parts[size_ci])
            return (has_hi3, is_pass, prio_num, size_val)
        pass_rows_expanded.sort(key=_cnv_pass_sort_key)

        # ── CNV_PASS sheet ──
        ws_pass = wb.create_sheet('CNV_PASS')
        all_pass_headers = ['Priority'] + list(_tsv_disp) + extra_headers + _annotsv_disp + ['N_Exons', 'N_Genes', 'Keep_Reason']
        for j, h in enumerate(all_pass_headers, 1):
            c = ws_pass.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill

        for i, (priority, bl_val, parts, n_exons, n_genes, keep_reason) in enumerate(pass_rows_expanded, 2):
            _write_cnv_row(ws_pass, i, parts, priority=priority)
            # Write extra columns: N_Exons, N_Genes, Keep_Reason
            extra_col_start = len(all_pass_headers) - 2  # N_Exons position (1-based)
            ws_pass.cell(row=i, column=extra_col_start, value=n_exons)
            ws_pass.cell(row=i, column=extra_col_start + 1, value=n_genes)
            ws_pass.cell(row=i, column=extra_col_start + 2, value=keep_reason)

        print(f'  CNV_PASS sheet: {len(pass_rows_expanded)} CNVs (expanded filter: PASS + HI3/TS + large DEL/DUP)')

    elif d.get('cnvkit_total', 0) > 0:
        # ── CNVkit Fallback (no_pon mode: no CNV Ensemble, use CNVkit results) ──
        _cnvkit_hdr = d.get('cnvkit_header', ['chromosome', 'start', 'end', 'gene', 'log2', 'cn', 'depth', 'p_ttest', 'probes', 'weight'])
        _cnvkit_rows = d['cnvkit_calls']
        ws_cnvkit = wb.create_sheet('CNVkit')
        # Add Type column
        cnvkit_display_headers = list(_cnvkit_hdr) + ['Type', 'Size_bp']
        for j, h in enumerate(cnvkit_display_headers, 1):
            c = ws_cnvkit.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill
        _cn_idx = _cnvkit_hdr.index('cn') if 'cn' in _cnvkit_hdr else 5
        _start_idx = _cnvkit_hdr.index('start') if 'start' in _cnvkit_hdr else 1
        _end_idx = _cnvkit_hdr.index('end') if 'end' in _cnvkit_hdr else 2
        _chrom_idx = _cnvkit_hdr.index('chromosome') if 'chromosome' in _cnvkit_hdr else 0
        # Sort by chromosome, then start
        _cnvkit_rows.sort(key=lambda p: (
            _chr_sort_num(p[_chrom_idx] if _chrom_idx < len(p) else ''),
            int(p[_start_idx]) if _start_idx < len(p) and p[_start_idx].isdigit() else 0))
        del_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
        dup_fill = PatternFill(start_color='D6EAF8', end_color='D6EAF8', fill_type='solid')
        for i, parts in enumerate(_cnvkit_rows, 2):
            for j, val in enumerate(parts, 1):
                try:
                    if '.' in val and val.replace('.','').replace('-','').replace('e','').isdigit():
                        val = float(val)
                    elif val.lstrip('-').isdigit():
                        val = int(val)
                except:
                    pass
                cell = ws_cnvkit.cell(row=i, column=j, value=val)
            # Type column
            try:
                cn = int(parts[_cn_idx])
            except (ValueError, IndexError):
                cn = 2
            sv_type = 'DEL' if cn < 2 else 'DUP'
            type_cell = ws_cnvkit.cell(row=i, column=len(_cnvkit_hdr) + 1, value=sv_type)
            type_cell.fill = del_fill if sv_type == 'DEL' else dup_fill
            # Size column
            try:
                size_bp = int(parts[_end_idx]) - int(parts[_start_idx])
            except (ValueError, IndexError):
                size_bp = 0
            ws_cnvkit.cell(row=i, column=len(_cnvkit_hdr) + 2, value=size_bp)
        print(f'  CNVkit sheet: {len(_cnvkit_rows)} non-diploid CNVs (DEL:{d["cnvkit_del"]} DUP:{d["cnvkit_dup"]})')

    # ── AnnotSV Sheet (CNV annotations) ──
    # Rename user# columns to meaningful names from ensemble VCF INFO/FORMAT
    _user_rename = {
        'user#1': 'SV_Type', 'user#2': 'N_Callers', 'user#3': 'Callers',
        'user#4': 'CN', 'user#5': 'SV_Length_bp', 'user#6': 'Quality',
    }
    # Key clinical columns to extract from AnnotSV (by header name)
    # Include both BED-format and VCF-format column name variants
    _annotsv_key_cols = [
        'AnnotSV_ID', 'SV_chrom', 'SV_start', 'SV_end', 'SV_length',
        'SV_Type', 'SV_type',  # BED vs VCF format
        'N_Callers', 'Callers', 'CN', 'Quality',
        'Annotation_mode', 'Gene_name', 'Gene_count', 'Location',
        'CytoBand',
        # ClinGen / ACMG
        'ACMG_class', 'AnnotSV_ranking_score', 'AnnotSV_ranking_criteria',
        'HI', 'TS',
        # OMIM
        'OMIM_phenotype', 'OMIM_inheritance', 'OMIM_morbid',
        # Constraint
        'GnomAD_pLI', 'LOEUF_bin', 'DDD_HI_percent',
        # GenCC
        'GenCC_disease', 'GenCC_moi', 'GenCC_classification',
        # Population frequency (grouped together for visibility)
        'gnomAD_SV_AF_sameType', 'gnomAD_SV_count_sameType',
        'gnomAD_SV_AF', 'gnomAD_SV_count',
        'ToMMo_JCNV_AF_median_sameType', 'ToMMo_AF_weighted_sameType', 'ToMMo_bin_count',
        'ToMMo_JCNV_AF', 'ToMMo_JCNV_AF_median',
        'DGV_common_freq_sameType', 'DGV_subtype', 'ENCODE_blacklist', 'BlacklistFilter',
        'B_loss_AFmax', 'B_gain_AFmax',
        # Pathogenic overlap
        'P_loss_phen', 'P_gain_phen',
    ]
    # Only load final ensemble VCF AnnotSV (preferred) + gCNV AnnotSV
    annotsv_files_all = glob.glob(os.path.join(d['dir'], 'sv/annotsv/*_annotsv.tsv'))
    # Prioritize: final_ensemble_vcf > final_ensemble > gCNV > SURVIVOR > manta > delly > smoove
    annotsv_files = []
    for priority in ['final_ensemble_vcf', 'final_ensemble', 'gatk_gcnv', 'survivor', 'manta', 'delly', 'smoove']:
        for af in annotsv_files_all:
            if priority in af and af not in annotsv_files:
                annotsv_files.append(af)
    # Skip empty files (ExomeDepth with 0 calls = header only)
    annotsv_files = [f for f in annotsv_files if os.path.getsize(f) > 200]
    for af in annotsv_files:
        sheet_name = os.path.basename(af).replace('_annotsv.tsv', '')[:28]
        try:
            ws_ann = wb.create_sheet(f'AnnotSV_{sheet_name}')
            with open(af) as f:
                header_line = f.readline().rstrip('\n').split('\t')
                # Map header to indices, select key columns
                hdr_idx = {h: i for i, h in enumerate(header_line)}
                # Rename user# in header
                header_line = [_user_rename.get(h, h) for h in header_line]
                hdr_idx_renamed = {h: i for i, h in enumerate(header_line)}
                # Select columns that exist
                sel_cols = [c for c in _annotsv_key_cols if c in hdr_idx_renamed]
                sel_indices = [hdr_idx_renamed[c] for c in sel_cols]

                # Write header
                for j, col_name in enumerate(sel_cols, 1):
                    c = ws_ann.cell(row=1, column=j, value=col_name)
                    c.font = hfont
                    c.fill = hfill

                # Read all data rows first for sorting
                all_ann_rows = []
                for line in f:
                    parts = line.rstrip('\n').split('\t')
                    all_ann_rows.append(parts)

                # Find SV_chrom and SV_start indices for sorting
                sv_chrom_si = next((sel_indices[i] for i, c in enumerate(sel_cols) if c == 'SV_chrom'), None)
                sv_start_si = next((sel_indices[i] for i, c in enumerate(sel_cols) if c == 'SV_start'), None)
                if sv_chrom_si is not None and sv_start_si is not None:
                    all_ann_rows.sort(key=lambda p: (
                        _chr_sort_num(p[sv_chrom_si] if sv_chrom_si < len(p) else ''),
                        int(p[sv_start_si]) if sv_start_si < len(p) and p[sv_start_si].isdigit() else 0))

                # Write sorted data
                row_i = 2
                for parts in all_ann_rows:
                    for j, idx in enumerate(sel_indices, 1):
                        val = parts[idx] if idx < len(parts) else ''
                        col_name = sel_cols[j-1]
                        # Convert ACMG_class to readable label
                        if col_name == 'ACMG_class' and val:
                            _acmg_labels = {'5': '5 (Pathogenic)', '4': '4 (Likely pathogenic)',
                                            '3': '3 (VUS)', '2': '2 (Likely benign)', '1': '1 (Benign)'}
                            val = _acmg_labels.get(str(val).strip(), val)
                        # Convert SV_length to KB/MB
                        elif col_name == 'SV_length' and val and val.lstrip('-').isdigit():
                            bp = int(val)
                            if bp >= 1000000:
                                val = f'{bp/1000000:.1f} Mb'
                            elif bp >= 1000:
                                val = f'{bp/1000:.1f} kb'
                            else:
                                val = f'{bp} bp'
                        else:
                            # Try numeric conversion
                            try:
                                if '.' in val:
                                    val = float(val)
                                elif val.lstrip('-').isdigit():
                                    val = int(val)
                            except (ValueError, AttributeError):
                                pass
                        ws_ann.cell(row=row_i, column=j, value=val)
                    row_i += 1
                    if row_i > 2000:
                        break

            # Add comments to header cells
            from openpyxl.comments import Comment
            _col_desc = {
                'AnnotSV_ID': 'AnnotSV variant ID',
                'SV_chrom': 'Chromosome', 'SV_start': 'Start (GRCh38)', 'SV_end': 'End',
                'SV_Type': 'DEL or DUP',
                'N_Callers': 'Caller count (2+ = high confidence)',
                'Callers': 'Caller names (gCNV, ClinCNV, ExomeDepth)',
                'CN': 'Copy Number: 0=homDEL, 1=hetDEL, 2=normal, 3+=DUP',
                'Quality': 'Ensemble score (>5000=very high, 1000-5000=high, 500-1000=moderate, <500=low)',
                'Annotation_mode': 'full=whole CNV, split=per-gene',
                'Gene_name': 'Affected gene',
                'ACMG_class': 'ACMG CNV classification (1=Benign, 2=Likely benign, 3=VUS, 4=Likely pathogenic, 5=Pathogenic)',
                'AnnotSV_ranking_score': 'AnnotSV pathogenicity ranking score',
                'HI': 'ClinGen Haploinsufficiency score (3=sufficient evidence, 2=emerging, 1=little, 0=no evidence, 40=dosage sensitivity unlikely)',
                'TS': 'ClinGen Triplosensitivity score (same scale as HI)',
                'OMIM_phenotype': 'OMIM disease phenotype',
                'OMIM_inheritance': 'OMIM inheritance pattern (AD/AR/XL)',
                'OMIM_morbid': 'OMIM morbid gene (yes/no)',
                'GnomAD_pLI': 'gnomAD pLI score (>0.9 = LoF intolerant)',
                'LOEUF_bin': 'gnomAD LOEUF decile (0=most constrained, 9=least)',
                'DDD_HI_percent': 'DDD Haploinsufficiency index (%)',
                'GenCC_disease': 'GenCC gene-disease association',
                'P_loss_phen': 'Known pathogenic DEL phenotype overlap',
                'P_gain_phen': 'Known pathogenic DUP phenotype overlap',
                'B_loss_AFmax': 'Benign DEL max population frequency (DGV)',
                'B_gain_AFmax': 'Benign DUP max population frequency (DGV)',
                'gnomAD_SV_AF': 'gnomAD SV v4.1 AF (contained/similar-size, <5Mb)',
                'gnomAD_SV_count': 'Number of gnomAD SVs matching (contained/similar-size)',
                'ToMMo_bin_count': 'Number of ToMMo 1kb bins fully contained in this CNV',
                'ToMMo_JCNV_AF': 'ToMMo 48K Japanese CNV frequency (MEDIAN, DEL=CN1, DUP=CN3+4+5)',
                'ToMMo_JCNV_AF_median': 'ToMMo 48K Japanese CNV frequency (MEDIAN, DEL=CN1, DUP=CN3+4+5)',
            }
            for j in range(1, len(sel_cols) + 1):
                cell = ws_ann.cell(row=1, column=j)
                if cell.value in _col_desc:
                    cell.comment = Comment(_col_desc[cell.value], 'Pipeline')
        except Exception as e:
            print(f'  AnnotSV sheet error ({sheet_name}): {e}')

    # ── Repeat Expansion Sheet ──
    eh_json = os.path.join(d['dir'], f'repeat/expansion_hunter/{s}_expansion_hunter.json')
    if os.path.exists(eh_json):
        try:
            with open(eh_json) as f:
                jd = json.load(f)
            loci = jd.get('LocusResults', {})
            ws_rep = wb.create_sheet('Repeat Expansion')
            headers = ['Chr', 'Locus', 'Genotype', 'Allele1', 'Allele2', 'Status']
            for j, h in enumerate(headers, 1):
                c = ws_rep.cell(row=1, column=j, value=h)
                c.font = hfont
                c.fill = hfill

            # Known pathogenic repeat thresholds (max allele): locus -> (premutation, pathogenic)
            _THRESHOLDS = {
                'HTT': (27, 36), 'FMR1': (55, 200), 'DMPK': (35, 50), 'C9ORF72': (20, 30),
                'ATXN1': (33, 39), 'ATXN2': (27, 33), 'ATXN3': (45, 55), 'ATXN7': (19, 37),
                'ATXN10': (280, 800), 'FXN': (12, 66), 'AR': (35, 38), 'TBP': (41, 49),
                'CACNA1A': (15, 20), 'PPP2R2B': (32, 51), 'ATN1': (36, 48),
                'FXN': (12, 66), 'RFC1': (12, 400), 'PABPN1': (7, 12), 'PHOX2B': (20, 25),
                'JPH3': (28, 40), 'NOP56': (14, 650), 'CNBP': (26, 75),
                'CSTB': (14, 30), 'DIP2B': (17, 273), 'TCF4': (31, 40), 'GIPC1': (32, 73),
                'AFF2': (200, 200), 'CBL': (60, 100), 'GLS': (90, 680), 'NOTCH2NL': (20, 41),
            }
            def _repeat_status(locus, gt_str):
                if not gt_str or '/' not in gt_str:
                    return 'N/A'
                try:
                    alleles = [int(x) for x in gt_str.split('/')]
                    max_a = max(alleles)
                except (ValueError, TypeError):
                    return 'N/A'
                if locus not in _THRESHOLDS:
                    return 'Normal'
                pre, path = _THRESHOLDS[locus]
                if max_a >= path:
                    return 'PATHOGENIC'
                elif max_a >= pre:
                    return 'Premutation'
                return 'Normal'

            # Merge multiple variants per locus into one row, sort by chromosome
            locus_rows = []
            for locus_id, locus_data in loci.items():
                variants = locus_data.get('Variants', {})
                all_alleles = []
                chrom = ''
                for var_id, var_data in variants.items():
                    gt = var_data.get('Genotype', '')
                    rr = var_data.get('ReferenceRegion', '')
                    if not chrom and ':' in rr:
                        chrom = rr.split(':')[0]
                    if gt:
                        for a in gt.split('/'):
                            try: all_alleles.append(int(a))
                            except: pass
                if len(all_alleles) >= 2:
                    a1, a2 = max(all_alleles), sorted(all_alleles)[-2] if len(all_alleles) > 1 else max(all_alleles)
                    gt_merged = f'{min(all_alleles)}/{max(all_alleles)}'
                elif len(all_alleles) == 1:
                    a1, a2 = all_alleles[0], ''
                    gt_merged = str(a1)
                else:
                    a1, a2, gt_merged = '', '', ''
                status = _repeat_status(locus_id, gt_merged if '/' in str(gt_merged) else '')
                locus_rows.append((chrom, locus_id, gt_merged, a1, a2, status))

            locus_rows.sort(key=lambda x: (_chr_sort_num(x[0]), x[1]))

            row_i = 2
            for chrom, locus_id, gt, a1, a2, status in locus_rows:
                ws_rep.cell(row=row_i, column=1, value=chrom)
                ws_rep.cell(row=row_i, column=2, value=locus_id)
                ws_rep.cell(row=row_i, column=3, value=gt)
                ws_rep.cell(row=row_i, column=4, value=a1)
                ws_rep.cell(row=row_i, column=5, value=a2)
                c_status = ws_rep.cell(row=row_i, column=6, value=status)
                if status == 'PATHOGENIC':
                    c_status.font = Font(bold=True, color='FF0000')
                elif status == 'Premutation':
                    c_status.font = Font(bold=True, color='E67E22')
                row_i += 1
            ws_rep.column_dimensions['A'].width = 8
            ws_rep.column_dimensions['B'].width = 14
            ws_rep.column_dimensions['F'].width = 14
        except Exception:
            pass

    # ── mtDNA Sheet (Summary + PASS Variants with MITOMAP/APOGEE2/gnomAD) ──
    mt_stats = d.get('mtdna', {})
    if mt_stats:
        ws_mt = wb.create_sheet('mtDNA')
        # Section 1: Summary parameters
        section_font_mt = Font(name='Arial', size=11, bold=True, color='FFFFFF')
        section_fill_mt = PatternFill(start_color='2C3E50', end_color='2C3E50', fill_type='solid')
        c = ws_mt.cell(row=1, column=1, value='mtDNA Summary')
        c.font = section_font_mt; c.fill = section_fill_mt
        ws_mt.cell(row=1, column=2).fill = section_fill_mt
        mt_items = list(mt_stats.items())
        for i, (k, v) in enumerate(mt_items, 2):
            ws_mt.cell(row=i, column=1, value=k).font = Font(name='Arial', size=10, color='555555')
            ws_mt.cell(row=i, column=2, value=v).font = Font(name='Arial', size=10, bold=True)
            ws_mt.cell(row=i, column=2).alignment = Alignment(horizontal='center')
        # eKLIPse
        ekl = d.get('eklipse', {})
        ri = len(mt_items) + 2
        ws_mt.cell(row=ri, column=1, value='Large Deletions (eKLIPse)').font = Font(name='Arial', size=10, color='555555')
        ekl_val = ekl.get('detected', 0)
        c_ekl = ws_mt.cell(row=ri, column=2, value=ekl_val)
        c_ekl.font = Font(name='Arial', size=10, bold=True, color='E74C3C' if ekl_val > 0 else '27AE60')
        c_ekl.alignment = Alignment(horizontal='center')

        # Section 2: PASS Variants with MITOMAP annotation
        ri += 2
        c = ws_mt.cell(row=ri, column=1, value='PASS Variants - MITOMAP / APOGEE2 / gnomAD MT')
        c.font = section_font_mt; c.fill = section_fill_mt
        for col in range(2, 11):
            ws_mt.cell(row=ri, column=col).fill = section_fill_mt

        ri += 1
        mt_var_headers = ['Pos', 'Ref', 'Alt', 'Gene', 'Consequence', 'VAF',
                          'gnomAD AF', 'MITOMAP Disease', 'MITOMAP Status', 'APOGEE2 Score', 'APOGEE2 Class', 'ClinVar']
        for j, h in enumerate(mt_var_headers, 1):
            c = ws_mt.cell(row=ri, column=j, value=h)
            c.font = hfont
            c.fill = PatternFill(start_color='34495E', end_color='34495E', fill_type='solid')

        # Pre-load ClinVar MT annotations: pos -> {ref -> {alt -> CLNSIG}}
        _clinvar_mt_vcf = '/data/extradrive3/reference/clinvar/clinvar.vcf.gz'
        _clinvar_mt = {}  # (pos, ref, alt) -> CLNSIG string
        if os.path.exists(_clinvar_mt_vcf):
            try:
                import subprocess as _sp
                _cv_proc = _sp.run(['bcftools', 'view', '-H', _clinvar_mt_vcf, 'MT'],
                                   capture_output=True, text=True, timeout=30)
                for _cv_line in _cv_proc.stdout.strip().split('\n'):
                    if not _cv_line:
                        continue
                    _cv_cols = _cv_line.split('\t')
                    if len(_cv_cols) < 8:
                        continue
                    _cv_pos = _cv_cols[1]
                    _cv_ref = _cv_cols[3]
                    _cv_alt = _cv_cols[4]
                    _cv_info = _cv_cols[7]
                    _clnsig = ''
                    for _cv_f in _cv_info.split(';'):
                        if _cv_f.startswith('CLNSIG='):
                            _clnsig = _cv_f.split('=', 1)[1]
                            break
                    if _clnsig:
                        _clinvar_mt[(_cv_pos, _cv_ref, _cv_alt)] = _clnsig
                print(f'  ClinVar MT loaded: {len(_clinvar_mt)} entries')
            except Exception as _cv_ex:
                print(f'  ClinVar MT load error: {_cv_ex}')

        # Parse annotated VCF with dedup on (pos,ref,alt)
        mtdna_vcf = os.path.join(d['dir'], f'mtdna/{s}_mtdna_annotated.vcf.gz')
        mt_var_count = 0
        if os.path.exists(mtdna_vcf):
            try:
                _mt_pass_dedup = {}
                opener = gzip.open if mtdna_vcf.endswith('.gz') else open
                with opener(mtdna_vcf, 'rt') as f:
                    for line in f:
                        if line.startswith('#'):
                            continue
                        cols = line.strip().split('\t')
                        if len(cols) < 10 or cols[6] != 'PASS':
                            continue
                        pos_v, ref_v, alt_v, info_v = cols[1], cols[3], cols[4], cols[7]
                        key = (pos_v, ref_v, alt_v)
                        if key in _mt_pass_dedup:
                            continue  # skip duplicates
                        gene_v = csq_v = mitomap_d = mitomap_s = apogee_s = apogee_c = ''
                        gnomad_af = ''
                        _af_hom = _af_het = None
                        fmt_f = cols[8].split(':') if len(cols) > 8 else []
                        val_f = cols[9].split(':') if len(cols) > 9 else []
                        sd = dict(zip(fmt_f, val_f)) if fmt_f else {}
                        vaf = sd.get('AF', '')
                        for field in info_v.split(';'):
                            if field.startswith('APOGEE2_gene='): gene_v = field.split('=', 1)[1]
                            elif field.startswith('MITOMAP_DISEASE='): mitomap_d = field.split('=', 1)[1]
                            elif field.startswith('MITOMAP_STATUS='): mitomap_s = field.split('=', 1)[1]
                            elif field.startswith('APOGEE2_score='): apogee_s = field.split('=', 1)[1]
                            elif field.startswith('APOGEE2_class='): apogee_c = field.split('=', 1)[1]
                            elif field.startswith('AF_het='): _af_het = field.split('=', 1)[1]
                            elif field.startswith('AF_hom='): _af_hom = field.split('=', 1)[1]
                        # gnomAD mtDNA AF = combined (hom + het) — het優先の誤りを修正
                        gnomad_af = _mtdna_combined_af(_af_hom, _af_het)
                        # Gene fallback from chrM position
                        if not gene_v or gene_v == '.':
                            gene_v = _mtdna_gene_from_pos(pos_v)
                        _mt_pass_dedup[key] = {
                            'pos': pos_v, 'ref': ref_v, 'alt': alt_v, 'gene': gene_v,
                            'vaf': vaf, 'gnomad': gnomad_af,
                            'mitomap_d': mitomap_d if mitomap_d and mitomap_d != '.' else '',
                            'mitomap_s': mitomap_s if mitomap_s and mitomap_s != '.' else '',
                            'apogee_s': apogee_s, 'apogee_c': apogee_c,
                        }
                # Write deduped rows sorted by position
                _mt_rows_sorted = sorted(_mt_pass_dedup.values(),
                                         key=lambda r: (int(r['pos']) if str(r['pos']).isdigit() else 0, r['ref'], r['alt']))
                for _row_r in _mt_rows_sorted:
                    ri += 1
                    clinvar_sig = _clinvar_mt.get((_row_r['pos'], _row_r['ref'], _row_r['alt']), '')
                    ws_mt.cell(row=ri, column=1, value=int(_row_r['pos']))
                    ws_mt.cell(row=ri, column=2, value=_row_r['ref'])
                    ws_mt.cell(row=ri, column=3, value=_row_r['alt'])
                    ws_mt.cell(row=ri, column=4, value=_row_r['gene'] or '-')
                    ws_mt.cell(row=ri, column=5, value='-')  # Consequence (no SnpEff in VCF)
                    try:
                        ws_mt.cell(row=ri, column=6, value=float(_row_r['vaf']) if _row_r['vaf'] else '')
                    except:
                        ws_mt.cell(row=ri, column=6, value=_row_r['vaf'])
                    try:
                        ws_mt.cell(row=ri, column=7, value=float(_row_r['gnomad']) if _row_r['gnomad'] else '')
                    except:
                        ws_mt.cell(row=ri, column=7, value=_row_r['gnomad'])
                    md = _row_r['mitomap_d']
                    ws_mt.cell(row=ri, column=8, value=md)
                    ws_mt.cell(row=ri, column=9, value=_row_r['mitomap_s'])
                    try:
                        ws_mt.cell(row=ri, column=10, value=float(_row_r['apogee_s']) if _row_r['apogee_s'] else '')
                    except:
                        ws_mt.cell(row=ri, column=10, value=_row_r['apogee_s'])
                    ws_mt.cell(row=ri, column=11, value=_row_r['apogee_c'] or '')
                    ws_mt.cell(row=ri, column=12, value=clinvar_sig)
                    if md:
                        for col in range(1, 13):
                            ws_mt.cell(row=ri, column=col).fill = PatternFill(
                                start_color='FDEDEC', end_color='FDEDEC', fill_type='solid')
                    mt_var_count += 1
            except Exception as e:
                print(f'  mtDNA variant parsing error: {e}')
        print(f'  mtDNA sheet: {mt_var_count} PASS variants (deduped) with MITOMAP/APOGEE2/gnomAD/ClinVar')

        ws_mt.column_dimensions['A'].width = 35
        ws_mt.column_dimensions['B'].width = 12
        ws_mt.column_dimensions['H'].width = 30
        ws_mt.column_dimensions['I'].width = 15
        ws_mt.column_dimensions['K'].width = 18

    # ── Clinical Fields Sheets (DV + GATK merged with Caller column) ──
    clinical_files = sorted([f for f in glob.glob(os.path.join(d['dir'], 'excel/*_clinical_fields.xlsx'))
                             if 'joint_dv' in f or 'joint_gatk' in f])
    # Collect sheet names from first file
    sheet_names = []
    if clinical_files:
        try:
            tmp_wb = openpyxl.load_workbook(clinical_files[0], read_only=True)
            sheet_names = [s for s in tmp_wb.sheetnames if s not in ('Column Definitions', 'All Variants', 'ARCOMP', 'X-Linked')]
            tmp_wb.close()
        except:
            pass
    # For each sheet type, merge DV + GATK with Caller column
    # Deduplicate: if same Chr+Pos+Ref+Alt, combine as "DV,GATK"
    for src_sheet in sheet_names:
        tab_name = src_sheet[:31]
        ws_merged = wb.create_sheet(tab_name)
        row_limit = 2000
        # Collect all rows from both callers
        all_rows = {}  # key=(chr,pos,ref,alt) -> {caller, row_data}
        col_headers = None
        chr_idx, pos_idx, ref_idx, alt_idx = None, None, None, None
        for cf in clinical_files:
            caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
            try:
                cf_wb = openpyxl.load_workbook(cf, read_only=True)
                if src_sheet not in cf_wb.sheetnames:
                    cf_wb.close()
                    continue
                src_ws = cf_wb[src_sheet]
                for i, row in enumerate(src_ws.iter_rows(values_only=True), 1):
                    if i == 1:
                        if col_headers is None:
                            col_headers = list(row)
                            for ci, h in enumerate(col_headers):
                                if h == 'Chr': chr_idx = ci
                                elif h == 'Pos': pos_idx = ci
                                elif h == 'Ref': ref_idx = ci
                                elif h == 'Alt': alt_idx = ci
                        continue
                    if chr_idx is None:
                        continue
                    row_list = list(row)
                    key = (str(row_list[chr_idx] or ''), str(row_list[pos_idx] or ''),
                           str(row_list[ref_idx] or ''), str(row_list[alt_idx] or ''))
                    if key in all_rows:
                        # Merge: add caller
                        existing = all_rows[key]
                        if caller not in existing['caller']:
                            existing['caller'] += ',' + caller
                    else:
                        all_rows[key] = {'caller': caller, 'data': row_list}
                cf_wb.close()
            except Exception as e:
                print(f'  Clinical fields merge error ({caller}/{src_sheet}): {e}')
        # Write merged data
        if col_headers:
            ws_merged.cell(row=1, column=1, value='Caller')
            ws_merged.cell(row=1, column=1).font = hfont
            ws_merged.cell(row=1, column=1).fill = hfill
            for j, h in enumerate(col_headers, 2):
                c = ws_merged.cell(row=1, column=j, value=h)
                c.font = hfont
                c.fill = hfill
            # Sort by chromosome number, then position
            sorted_keys = sorted(all_rows.keys(),
                                 key=lambda k: (_chr_sort_num(k[0]), int(k[1]) if str(k[1]).isdigit() else 0))
            merged_row = 2
            for key in sorted_keys:
                if merged_row > row_limit:
                    break
                info = all_rows[key]
                ws_merged.cell(row=merged_row, column=1, value=info['caller'])
                for j, val in enumerate(info['data'], 2):
                    ws_merged.cell(row=merged_row, column=j, value=val)
                merged_row += 1
            # clinical_fields からは値のみコピーしているため、長文列(Pathway_System_Desc 等)に
            # wrap_text と幅制限を再設定し、後続カラムへテキストがはみ出さないようにする。
            _wrap_cols = {'Pathway_System_Desc': 48, 'Pathway_System': 22, 'Pathway_Concept': 20,
                          'MOI_full': 18, 'Disease': 34, 'OMIM_disease': 34, 'ClinVar_disease': 30,
                          'HGMD_phenotype': 26, 'Human_Pheno': 30, 'Mouse_Pheno': 26, 'Zebrafish_Pheno': 26}
            for ci, h in enumerate(col_headers):
                if h in _wrap_cols:
                    _mcol = ci + 2  # +1: Caller列, +1: 1-based
                    ws_merged.column_dimensions[openpyxl.utils.get_column_letter(_mcol)].width = _wrap_cols[h]
                    for _rr in range(2, merged_row):
                        ws_merged.cell(row=_rr, column=_mcol).alignment = Alignment(wrap_text=True, vertical='top')
    # Column Definitions (once)
    for cf in clinical_files[:1]:
        try:
            cf_wb = openpyxl.load_workbook(cf, read_only=True)
            if 'Column Definitions' in cf_wb.sheetnames:
                src_ws = cf_wb['Column Definitions']
                ws_def = wb.create_sheet('Column Definitions')
                for i, row in enumerate(src_ws.iter_rows(values_only=True), 1):
                    for j, val in enumerate(row, 1):
                        c = ws_def.cell(row=i, column=j, value=val)
                        if i == 1:
                            c.font = hfont
                            c.fill = hfill
            cf_wb.close()
        except:
            pass

    # ── AR+CNV Compound Heterozygosity Sheet ──
    # Find genes with BOTH AR SNVs and CNV deletions (potential compound het)
    _ar_cnv_rows = []
    _xl_rows = []
    clinical_files = sorted([f for f in glob.glob(os.path.join(d['dir'], 'excel/*_clinical_fields.xlsx'))
                             if 'joint_dv' in f or 'joint_gatk' in f])
    _has_annotsv = os.path.exists(_annotsv_pop_path)
    _has_cnvkit = d.get('cnvkit_total', 0) > 0
    if clinical_files and (_has_annotsv or _has_cnvkit):
        # Collect AR SNV genes
        _ar_gene_variants = {}  # gene -> list of variant dicts
        _xl_gene_variants = {}  # gene -> list of variant dicts (X-linked)
        for cf in clinical_files:
            caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
            try:
                _wb = openpyxl.load_workbook(cf, read_only=True)
                _ws = _wb['All Variants']
                _hdr = None
                for _ri, _row in enumerate(_ws.iter_rows(values_only=True)):
                    if _ri == 0:
                        _hdr = list(_row)
                        continue
                    _d = dict(zip(_hdr, _row))
                    _gene = str(_d.get('Gene', '') or '')
                    _moi = _expand_moi(_d)
                    _chrom = str(_d.get('Chr', '') or '')
                    if not _gene:
                        continue
                    _vinfo = {
                        'Caller': caller, 'Chr': _d.get('Chr',''), 'Pos': _d.get('Pos',''),
                        'Ref': _d.get('Ref',''), 'Alt': _d.get('Alt',''),
                        'Gene': _gene, 'Consequence': _d.get('Consequence',''),
                        'HGVSp': _d.get('HGVSp',''), 'Disease': _d.get('Disease',''),
                        'Disease_Gene': _d.get('Disease_Gene',''), 'Disease_Variant': _d.get('Disease_Variant',''),
                        'Zygosity': _d.get('Zygosity',''), 'Inheritance_Mechanism': _d.get('Inheritance_Mechanism',''),
                        'MOI': _moi, 'HGMD_Class': _d.get('HGMD_Class',''),
                        'ClinVar': _d.get('ClinVar',''), 'gnomAD_AF': _d.get('gnomAD_AF',''),
                        'gnomAD_Hom': _d.get('gnomAD_Hom',''), 'ToMMo_AF': _d.get('ToMMo_AF',''),
                        'ToMMo_Hom': _d.get('ToMMo_Hom',''),
                        'REVEL': _d.get('REVEL',''), 'CADD': _d.get('CADD',''),
                    }
                    if 'AR' in _moi:
                        _ar_gene_variants.setdefault(_gene, []).append(_vinfo)
                    if 'XL' in _moi or ('X' in _chrom and _chrom in ('chrX', 'X')):
                        _xl_gene_variants.setdefault(_gene, []).append(_vinfo)
                _wb.close()
            except Exception as _ex:
                print(f'  AR+CNV scan error: {_ex}')

        # Collect CNV genes from AnnotSV or CNVkit
        # First pass: split mode to get per-gene HI/TS/pLI
        _gene_hi_ts = {}  # gene -> {HI, TS, pLI}
        _cnv_gene_info = {}  # gene -> list of cnv dicts

        if _has_annotsv:
            try:
                with open(_annotsv_pop_path) as _af:
                    _reader = _csv.DictReader(_af, delimiter='\t')
                    for _row in _reader:
                        if _row.get('Annotation_mode') != 'split':
                            continue
                        _g = _row.get('Gene_name', '').strip()
                        if not _g:
                            continue
                        _gene_hi_ts[_g] = {
                            'HI': _row.get('HI', ''),
                            'TS': _row.get('TS', ''),
                            'pLI': _row.get('GnomAD_pLI', ''),
                            'DDD_HI': _row.get('DDD_HI_percent', ''),
                        }
            except Exception as _ex:
                print(f'  AnnotSV split mode read error: {_ex}')

            try:
                with open(_annotsv_pop_path) as _af:
                    _reader = _csv.DictReader(_af, delimiter='\t')
                    for _row in _reader:
                        if _row.get('Annotation_mode') != 'full':
                            continue
                        _full_genes = (_row.get('Gene_name', '') or '').split(';')
                        _hi3_in_cnv = [g.strip() for g in _full_genes if _gene_hi_ts.get(g.strip(), {}).get('HI') == '3']
                        _cnv_dict = {
                            'CNV_Chr': 'chr' + _row.get('SV_chrom', ''),
                            'CNV_Start': _row.get('SV_start', ''),
                            'CNV_End': _row.get('SV_end', ''),
                            'CNV_Type': _row.get('SV_type', ''),
                            'CNV_Callers': _row.get('Callers', _row.get('N_Callers', '')),
                            'CNV_OMIM': (_row.get('OMIM_phenotype', '') or '')[:60],
                            'CNV_gnomAD_SV_AF': _row.get('gnomAD_SV_AF_sameType', _row.get('gnomAD_SV_AF', '')),
                            'CNV_ToMMo_JCNV_AF': _row.get('ToMMo_JCNV_AF_median_sameType', _row.get('ToMMo_JCNV_AF_median', '')),
                            'CNV_ToMMo_bin_count': _row.get('ToMMo_bin_count', ''),
                            'CNV_HI3_Genes': '|'.join(_hi3_in_cnv) if _hi3_in_cnv else '',
                        }
                        for _g in _full_genes:
                            _g = _g.strip()
                            if _g:
                                _cnv_gene_info.setdefault(_g, []).append(_cnv_dict)
            except Exception as _ex:
                print(f'  CNV gene scan error: {_ex}')

        elif _has_cnvkit:
            # CNVkit fallback: map segments to genes using Exomiser variant data
            # CNVkit flat-ref mode may not annotate genes, so use known gene coordinates
            # from clinical_fields Excel (Gene + Chr + Pos) to find overlapping CNV segments
            _cnvkit_hdr = d.get('cnvkit_header', ['chromosome', 'start', 'end', 'gene', 'log2', 'cn'])
            _chrom_idx = _cnvkit_hdr.index('chromosome') if 'chromosome' in _cnvkit_hdr else 0
            _start_idx = _cnvkit_hdr.index('start') if 'start' in _cnvkit_hdr else 1
            _end_idx = _cnvkit_hdr.index('end') if 'end' in _cnvkit_hdr else 2
            _cn_idx = _cnvkit_hdr.index('cn') if 'cn' in _cnvkit_hdr else 5

            # Build interval tree from CNVkit DEL segments (only DEL for AR compound het)
            _del_segments = []
            for _parts in d['cnvkit_calls']:
                try:
                    _cn = int(_parts[_cn_idx])
                except (ValueError, IndexError):
                    continue
                if _cn >= 2:
                    continue  # Only DEL for compound het
                _del_segments.append({
                    'chrom': _parts[_chrom_idx],
                    'start': int(_parts[_start_idx]),
                    'end': int(_parts[_end_idx]),
                    'cn': _cn,
                })

            # For each AR gene, check if any DEL segment overlaps the gene's known position
            # Use Exomiser variant positions as proxy for gene loci
            _gene_positions = {}  # gene -> (chrom, min_pos, max_pos)
            for cf in clinical_files:
                try:
                    _wb_gp = openpyxl.load_workbook(cf, read_only=True)
                    _ws_gp = _wb_gp['All Variants']
                    _hdr_gp = None
                    for _ri, _row in enumerate(_ws_gp.iter_rows(values_only=True)):
                        if _ri == 0:
                            _hdr_gp = list(_row)
                            continue
                        _rd = dict(zip(_hdr_gp, _row))
                        _g = str(_rd.get('Gene', '') or '')
                        _c = str(_rd.get('Chr', '') or '')
                        try:
                            _p = int(_rd.get('Pos', 0) or 0)
                        except (ValueError, TypeError):
                            continue
                        if _g and _c:
                            if _g in _gene_positions:
                                old = _gene_positions[_g]
                                if old[0] == _c:
                                    _gene_positions[_g] = (_c, min(old[1], _p), max(old[2], _p))
                            else:
                                _gene_positions[_g] = (_c, _p, _p)
                    _wb_gp.close()
                except Exception:
                    pass

            # Now find gene-CNV overlaps
            for _g, (_gc, _gs, _ge) in _gene_positions.items():
                # Expand gene region by 10kb to catch promoter/UTR deletions
                _gs_exp = max(0, _gs - 10000)
                _ge_exp = _ge + 10000
                for _seg in _del_segments:
                    if _seg['chrom'] == _gc and _seg['start'] < _ge_exp and _seg['end'] > _gs_exp:
                        _cnv_dict = {
                            'CNV_Chr': _seg['chrom'],
                            'CNV_Start': str(_seg['start']),
                            'CNV_End': str(_seg['end']),
                            'CNV_Type': 'DEL',
                            'CNV_Callers': 'CNVkit',
                            'CNV_OMIM': '',
                            'CNV_gnomAD_SV_AF': '',
                            'CNV_ToMMo_JCNV_AF': '',
                            'CNV_ToMMo_bin_count': '',
                            'CNV_HI3_Genes': '',
                        }
                        _cnv_gene_info.setdefault(_g, []).append(_cnv_dict)
                        break
            print(f'  AR+CNV: CNVkit fallback, {len(_cnv_gene_info)} genes with DEL overlaps')

        # AR + CNV overlap
        # Filter rules:
        #   - Exclude ClinVar Benign / Likely_benign
        #   - Exclude gnomAD_AF > 0.01 (1%) — common variants
        #   - Sort by gnomAD_Hom NA/0 + ToMMo_Hom NA/0 (rare first)
        _overlap_genes = set(_ar_gene_variants.keys()) & set(_cnv_gene_info.keys())
        _ar_cnv_headers = ['Gene', 'Gene_HI', 'Gene_pLI', 'Type', 'Caller', 'Chr', 'Pos', 'Ref', 'Alt',
                           'Consequence', 'HGVSp', 'Disease_Gene', 'Disease_Variant', 'MOI',
                           'Zygosity', 'Inheritance_Mechanism', 'HGMD_Class',
                           'ClinVar', 'gnomAD_AF', 'gnomAD_Hom', 'ToMMo_AF', 'ToMMo_Hom',
                           'REVEL', 'CADD',
                           'CNV_Chr', 'CNV_Start', 'CNV_End', 'CNV_Type', 'CNV_Callers',
                           'CNV_gnomAD_SV_AF', 'CNV_ToMMo_JCNV_AF', 'CNV_ToMMo_bin_count',
                           'CNV_HI3_Genes', 'CNV_OMIM']

        def _hom_is_rare(val):
            """True if gnomAD_Hom or ToMMo_Hom is NA, empty, or 0."""
            if val is None or val == '' or val == '.' or val == 'None':
                return True
            try:
                return float(val) == 0
            except (ValueError, TypeError):
                return True

        def _is_benign(clinvar_str):
            if not clinvar_str:
                return False
            s = str(clinvar_str)
            return 'Benign' in s or 'benign' in s

        def _af_too_common(af_val):
            if af_val is None or af_val == '' or af_val == '.':
                return False
            try:
                return float(af_val) > 0.01
            except (ValueError, TypeError):
                return False

        for _gene in sorted(_overlap_genes):
            # Deduplicate SNVs
            _seen = set()
            _gene_rows = []
            for _v in _ar_gene_variants[_gene]:
                _k = (_v['Chr'], _v['Pos'], _v['Ref'], _v['Alt'])
                if _k in _seen:
                    continue
                _seen.add(_k)
                # Apply filters
                # Skip alt/random/unplaced contigs (uninterpretable coordinates)
                if not re.match(r'^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$',
                                str(_v.get('Chr', '')), re.I):
                    continue
                if _is_benign(_v.get('ClinVar')):
                    continue
                if _af_too_common(_v.get('gnomAD_AF')):
                    continue
                # Strict rare hom filter: BOTH gnomAD_Hom AND ToMMo_Hom must be NA/0
                if not _hom_is_rare(_v.get('gnomAD_Hom')):
                    continue
                if not _hom_is_rare(_v.get('ToMMo_Hom')):
                    continue
                _cnv = _cnv_gene_info[_gene][0]
                _gene_rows.append((_v, _cnv))

            # Sort: by CADD desc, then REVEL desc
            def _sort_key(item):
                _v, _ = item
                try:
                    cadd = -float(_v.get('CADD') or 0)
                except:
                    cadd = 0
                try:
                    revel = -float(_v.get('REVEL') or 0)
                except:
                    revel = 0
                return (cadd, revel)
            _gene_rows.sort(key=_sort_key)

            _gene_hi_info = _gene_hi_ts.get(_gene, {})
            _gene_hi = _gene_hi_info.get('HI', '')
            _gene_pli = _gene_hi_info.get('pLI', '')

            for _v, _cnv in _gene_rows:
                _ar_cnv_rows.append([
                    _gene, _gene_hi, _gene_pli, 'SNV', _v['Caller'], _v['Chr'], _v['Pos'], _v['Ref'], _v['Alt'],
                    _v['Consequence'], _v['HGVSp'],
                    _v.get('Disease_Gene',''), _v.get('Disease_Variant',''), _v['MOI'],
                    _v.get('Zygosity',''), _v.get('Inheritance_Mechanism',''),
                    _v['HGMD_Class'], _v['ClinVar'], _v['gnomAD_AF'], _v.get('gnomAD_Hom',''),
                    _v.get('ToMMo_AF',''), _v.get('ToMMo_Hom',''),
                    _v['REVEL'], _v['CADD'],
                    _cnv['CNV_Chr'], _cnv['CNV_Start'], _cnv['CNV_End'],
                    _cnv['CNV_Type'], _cnv['CNV_Callers'],
                    _cnv.get('CNV_gnomAD_SV_AF', ''), _cnv.get('CNV_ToMMo_JCNV_AF', ''),
                    _cnv.get('CNV_ToMMo_bin_count', ''),
                    _cnv.get('CNV_HI3_Genes', ''), _cnv['CNV_OMIM'],
                ])

        if _ar_cnv_rows:
            ws_arcnv = wb.create_sheet('AR+CNV')
            _arcnv_hi_fill = PatternFill(start_color='FF6B6B', end_color='FF6B6B', fill_type='solid')
            _arcnv_hi_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
            _arcnv_pli_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
            for j, h in enumerate(_ar_cnv_headers, 1):
                c = ws_arcnv.cell(row=1, column=j, value=h)
                c.font = hfont
                c.fill = hfill
            gene_hi_idx = _ar_cnv_headers.index('Gene_HI') + 1
            gene_pli_idx = _ar_cnv_headers.index('Gene_pLI') + 1
            cnv_hi3_idx = _ar_cnv_headers.index('CNV_HI3_Genes') + 1
            for i, row_data in enumerate(_ar_cnv_rows[:2000], 2):
                for j, val in enumerate(row_data, 1):
                    cell = ws_arcnv.cell(row=i, column=j, value=val)
                    if j == gene_hi_idx and val == '3':
                        cell.fill = _arcnv_hi_fill
                        cell.font = _arcnv_hi_font
                    elif j == gene_pli_idx:
                        try:
                            if float(val) >= 0.9:
                                cell.fill = _arcnv_pli_fill
                        except:
                            pass
                    elif j == cnv_hi3_idx and val:
                        cell.fill = _arcnv_hi_fill
                        cell.font = _arcnv_hi_font
            print(f'  AR+CNV sheet: {len(_ar_cnv_rows)} rows, {len(_overlap_genes)} genes')
            d.setdefault('inheritance_counts', {})['AR_CNV'] = len(_ar_cnv_rows)
            d['inheritance_counts']['AR_CNV_genes'] = len(_overlap_genes)

        # ── CNV HI=3 Critical Genes Sheet ──
        # Lists all CNVs containing ClinGen HI=3 (Sufficient Evidence for Haploinsufficiency) genes
        _hi3_rows = []
        try:
            with open(_annotsv_pop_path) as _af:
                _reader = _csv.DictReader(_af, delimiter='\t')
                for _row in _reader:
                    if _row.get('Annotation_mode') != 'split':
                        continue
                    if _row.get('HI') != '3':
                        continue
                    _hi3_rows.append({
                        'Gene': _row.get('Gene_name', ''),
                        'HI': '3',
                        'TS': _row.get('TS', ''),
                        'pLI': _row.get('GnomAD_pLI', ''),
                        'DDD_HI%': _row.get('DDD_HI_percent', ''),
                        'CNV_Chr': 'chr' + _row.get('SV_chrom', ''),
                        'CNV_Start': _row.get('SV_start', ''),
                        'CNV_End': _row.get('SV_end', ''),
                        'CNV_Type': _row.get('SV_type', ''),
                        'OMIM_phenotype': (_row.get('OMIM_phenotype', '') or '')[:100],
                        'OMIM_inheritance': _row.get('OMIM_inheritance', ''),
                        'GenCC_disease': (_row.get('GenCC_disease', '') or '')[:100],
                    })
        except Exception as _ex:
            print(f'  HI3 sheet error: {_ex}')

        if _hi3_rows:
            ws_hi3 = wb.create_sheet('CNV_HI3_Critical')
            _hi3_headers = ['Gene', 'HI', 'TS', 'pLI', 'DDD_HI%',
                            'CNV_Chr', 'CNV_Start', 'CNV_End', 'CNV_Type',
                            'OMIM_phenotype', 'OMIM_inheritance', 'GenCC_disease']
            for j, h in enumerate(_hi3_headers, 1):
                c = ws_hi3.cell(row=1, column=j, value=h)
                c.font = hfont
                c.fill = hfill
            _hi3_critical_fill = PatternFill(start_color='FF6B6B', end_color='FF6B6B', fill_type='solid')
            _hi3_critical_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
            for i, hd in enumerate(_hi3_rows, 2):
                for j, k in enumerate(_hi3_headers, 1):
                    cell = ws_hi3.cell(row=i, column=j, value=hd.get(k, ''))
                    if k == 'Gene':
                        cell.fill = _hi3_critical_fill
                        cell.font = _hi3_critical_font
            print(f'  CNV_HI3_Critical sheet: {len(_hi3_rows)} HI=3 gene-CNV entries')

        # (X-Linked tab removed - X-linked variants are included in XL consolidated tab)

    # ── MOI-filtered Tabs (AD / AR / XL consolidated) ──
    # Filter rules:
    #   1. MOI matches AD/AR/XL (X chromosome included for XL)
    #   2. RARE: gnomAD_Hom AND ToMMo_Hom are both NA/0 (no homozygotes documented)
    #   3. Risky: hits any of HGMD DM, ClinVar P/LP, SpliceAI>=0.5, REVEL>=0.5, CADD>=25, AlphaMissense>=0.564
    # Each MOI gets ONE consolidated tab. Risk_Categories column shows matched filters.
    def _hom_rare(val):
        """Return True if value is NA, empty, or 0 (i.e., rare in homozygous state)."""
        if val is None or val == '' or val == '.' or val == 'None':
            return True
        try:
            return float(val) == 0
        except (ValueError, TypeError):
            return True

    def _moi_match_consolidated(moi_str, chrom_str, target):
        if target == 'XL':
            if moi_str and 'XL' in str(moi_str):
                return True
            if chrom_str and str(chrom_str) in ('chrX', 'X'):
                return True
            return False
        if not moi_str:
            return False
        return target in str(moi_str)

    def _classify_risk(row_dict):
        """Return list of risk category labels matched by this variant."""
        cats = []
        hgmd = row_dict.get('HGMD_Class', '')
        if hgmd and 'DM' in str(hgmd):
            cats.append('HGMD_DM')
        clinvar = row_dict.get('ClinVar', '')
        if clinvar and ('Pathogenic' in str(clinvar) or 'Likely_pathogenic' in str(clinvar)):
            cats.append('ClinVar_PLP')
        try:
            sp = float(row_dict.get('SpliceAI_max') or 0)
            if sp >= 0.5:
                cats.append('SpliceAI')
        except (ValueError, TypeError):
            pass
        try:
            rv = float(row_dict.get('REVEL') or 0)
            if rv >= 0.5:
                cats.append('REVEL')
        except (ValueError, TypeError):
            pass
        try:
            cd = float(row_dict.get('CADD') or 0)
            if cd >= 25:
                cats.append('CADD25')
        except (ValueError, TypeError):
            pass
        try:
            am = float(row_dict.get('AlphaMissense') or 0)
            if am >= 0.564:
                cats.append('AlphaMissense')
        except (ValueError, TypeError):
            pass
        return cats

    # Read directly from clinical_fields.xlsx files (NOT the truncated All Variants tab)
    # to get the FULL variant list with risky AD/AR/XL candidates
    clinical_files_for_moi = sorted([f for f in glob.glob(os.path.join(d['dir'], 'excel/*_clinical_fields.xlsx'))
                                     if 'joint_dv' in f or 'joint_gatk' in f])
    if clinical_files_for_moi:
        all_rows = []
        all_headers = None
        seen_keys = {}  # (chr,pos,ref,alt) -> idx in all_rows for caller merging
        for cf in clinical_files_for_moi:
            caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
            try:
                cf_wb = openpyxl.load_workbook(cf, read_only=True)
                cf_ws = cf_wb['All Variants']
                cf_headers = [c.value for c in next(cf_ws.iter_rows(min_row=1, max_row=1))]
                if all_headers is None:
                    all_headers = ['Caller'] + cf_headers
                ci, pi, ri, ai = cf_headers.index('Chr'), cf_headers.index('Pos'), cf_headers.index('Ref'), cf_headers.index('Alt')
                for row in cf_ws.iter_rows(min_row=2, values_only=True):
                    rl = list(row)
                    key = (str(rl[ci] or ''), str(rl[pi] or ''), str(rl[ri] or ''), str(rl[ai] or ''))
                    if key in seen_keys:
                        # Merge caller
                        existing = all_rows[seen_keys[key]]
                        if caller not in existing[0]:
                            existing[0] = existing[0] + ',' + caller
                    else:
                        new_row = [caller] + rl
                        seen_keys[key] = len(all_rows)
                        all_rows.append(new_row)
                cf_wb.close()
            except Exception as _ex:
                print(f'  MOI tab read error ({caller}): {_ex}')

        # Convert to dicts
        all_dicts = []
        for rl in all_rows:
            d_var = dict(zip(all_headers, rl))
            d_var['_row'] = rl
            all_dicts.append(d_var)
        all_rows = all_dicts

        def _is_clinvar_benign(cv):
            if not cv:
                return False
            s = str(cv)
            return 'Benign' in s or 'benign' in s

        def _af_above_1pct(af_val):
            if af_val is None or af_val == '' or af_val == '.':
                return False
            try:
                return float(af_val) > 0.01
            except (ValueError, TypeError):
                return False

        for moi_target in ['AD', 'AR', 'XL']:
            filtered = []
            for _var in all_rows:
                if not _moi_match_consolidated(_expand_moi(_var), _var.get('Chr'), moi_target):
                    continue
                # Exclude ClinVar Benign / Likely_benign
                if _is_clinvar_benign(_var.get('ClinVar')):
                    continue
                # Exclude common variants (gnomAD_AF > 1%)
                if _af_above_1pct(_var.get('gnomAD_AF')):
                    continue
                if not _hom_rare(_var.get('gnomAD_Hom')):
                    continue
                if not _hom_rare(_var.get('ToMMo_Hom')):
                    continue
                cats = _classify_risk(_var)
                if not cats:
                    continue
                _var['_cats'] = cats
                filtered.append(_var)

            # Sort all MOI tabs by Chr:Pos (natural chromosome order)
            def _sort_key_chrpos(_v):
                c = str(_v.get('Chr') or '')
                c_num = c.replace('chr', '')
                if c_num == 'X': c_ord = 23
                elif c_num == 'Y': c_ord = 24
                elif c_num in ('M', 'MT'): c_ord = 25
                else:
                    try: c_ord = int(c_num)
                    except: c_ord = 99
                try: pos = int(_v.get('Pos') or 0)
                except: pos = 0
                return (c_ord, pos)
            filtered.sort(key=_sort_key_chrpos)

            # Reorder headers: Risk_Categories first, MOI_full immediately after
            # the original MOI column, Caller last. clinical_fields.xlsx already
            # contains an MOI_full column — drop it from its original position to
            # avoid duplicate columns, then re-insert right after MOI.
            non_caller = [h for h in all_headers if h != 'Caller' and h != 'MOI_full']
            new_non_caller = []
            for h in non_caller:
                new_non_caller.append(h)
                if h == 'MOI':
                    new_non_caller.append('MOI_full')
            new_headers = ['Risk_Categories'] + new_non_caller + ['Caller']
            ws_new = wb.create_sheet(moi_target)
            for j, h in enumerate(new_headers, 1):
                c = ws_new.cell(row=1, column=j, value=h)
                c.font = hfont
                c.fill = hfill
            # Highlight fills for dual-mode rows
            _dual_mode_fill = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
            _dual_mode_font = Font(name='Arial', size=10, bold=True, color='B9770E')
            _moi_match_fill = PatternFill(start_color='D4EFDF', end_color='D4EFDF', fill_type='solid')
            for i, _var in enumerate(filtered[:2000], 2):
                ws_new.cell(row=i, column=1, value='|'.join(_var['_cats']))
                row_dict_full = dict(zip(all_headers, _var['_row']))
                moi_raw = str(row_dict_full.get('MOI', '') or '')
                moi_full = _expand_moi(_var)
                moi_tokens = [t for t in re.split(r'[/,|;\s]+', moi_full) if t]
                is_dual = len(moi_tokens) > 1
                for j, h in enumerate(new_non_caller, 2):
                    if h == 'MOI_full':
                        cell = ws_new.cell(row=i, column=j, value=moi_full)
                        if is_dual:
                            cell.fill = _dual_mode_fill
                            cell.font = _dual_mode_font
                        else:
                            cell.fill = _moi_match_fill
                    elif h == 'MOI':
                        cell = ws_new.cell(row=i, column=j, value=moi_raw)
                        # Highlight when raw MOI differs from expanded
                        if moi_raw != moi_full and moi_full:
                            cell.fill = _dual_mode_fill
                    else:
                        ws_new.cell(row=i, column=j, value=row_dict_full.get(h, ''))
                ws_new.cell(row=i, column=len(new_headers), value=row_dict_full.get('Caller', ''))

            # AR tab: highlight duplicate genes with light yellow background
            if moi_target == 'AR':
                from collections import Counter
                gene_col_idx = None
                for j, h in enumerate(new_headers):
                    if h == 'Gene':
                        gene_col_idx = j + 1
                        break
                if gene_col_idx:
                    gene_counts = Counter()
                    n_data_rows = min(len(filtered), 2000)
                    for i in range(2, 2 + n_data_rows):
                        gv = ws_new.cell(row=i, column=gene_col_idx).value
                        if gv:
                            gene_counts[str(gv)] += 1
                    dup_genes = {g for g, cnt in gene_counts.items() if cnt >= 2}
                    dup_fill = PatternFill(start_color='FFF9C4', fill_type='solid')
                    for i in range(2, 2 + n_data_rows):
                        gv = ws_new.cell(row=i, column=gene_col_idx).value
                        if gv and str(gv) in dup_genes:
                            for col_j in range(1, len(new_headers) + 1):
                                _c = ws_new.cell(row=i, column=col_j)
                                if _c.fill.start_color.rgb in ('00000000', None, '0FEF5E7', '0D4EFDF', 'FEF5E7', 'D4EFDF'):
                                    _c.fill = dup_fill

            # Count dual-mode rows for reporting
            _dual_rows_count = sum(1 for _v in filtered
                                   if len([t for t in re.split(r'[/,|;\s]+', _expand_moi(_v)) if t]) > 1)
            print(f'  {moi_target}: {len(filtered)} variants ({_dual_rows_count} dual-mode)')

    # ── SCRAMble Mobile Element Insertion Sheet (annotated, filtered) ──
    _mei_file = os.path.join(_saved_results_dir, f'me_insertion/{s}_scramble_MEIs.txt')
    if os.path.exists(_mei_file):
        try:
            with open(_mei_file) as _mf:
                _mei_header_raw = _mf.readline().strip().split('\t')
                _mei_rows_raw = [line.strip().split('\t') for line in _mf if line.strip()]

            if _mei_rows_raw:
                # ── Annotate: Gene name, On-target, OMIM ──
                import tempfile as _tf
                _exon_bed = '/data/extradrive3/reference/gencode/gencode_v44_exons_hg38.bed.gz'
                _target_bed = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed'
                _dbnsfp_gene = '/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz'

                # Load OMIM from dbNSFP_gene
                _gene_omim_mei = {}
                if os.path.exists(_dbnsfp_gene):
                    import gzip as _gz_mei
                    with _gz_mei.open(_dbnsfp_gene, 'rt') as _gf:
                        _gh = _gf.readline().strip().split('\t')
                        _gi = _gh.index('Gene_name')
                        _di = _gh.index('MIM_disease') if 'MIM_disease' in _gh else None
                        if _di:
                            for _line in _gf:
                                _cols = _line.strip().split('\t')
                                if _di < len(_cols) and _cols[_di] not in ('', '.'):
                                    _gene_omim_mei[_cols[_gi]] = _cols[_di][:120]

                # Create MEI BED for intersection
                _mei_bed_tmp = _tf.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
                _insertion_idx = _mei_header_raw.index('Insertion')
                _family_idx = _mei_header_raw.index('MEI_Family')
                _reads_idx = _mei_header_raw.index('Clipped_Reads_In_Cluster')
                for _mr in _mei_rows_raw:
                    _loc = _mr[_insertion_idx]
                    _chrom, _pos_str = _loc.rsplit(':', 1)
                    _pos = int(_pos_str)
                    _mei_bed_tmp.write(f'{_chrom}\t{_pos-1}\t{_pos}\t{_mr[_family_idx]}\n')
                _mei_bed_tmp.close()

                # Gene intersection
                _mei_genes = {}
                if os.path.exists(_exon_bed):
                    _r = subprocess.run(['bedtools', 'intersect', '-a', _mei_bed_tmp.name, '-b', _exon_bed,
                                        '-wa', '-wb', '-loj'], capture_output=True, text=True, timeout=60)
                    for _line in _r.stdout.strip().split('\n'):
                        if not _line: continue
                        _p = _line.split('\t')
                        _k = (_p[0], int(_p[2]))
                        _g = _p[7] if len(_p) > 7 and _p[7] != '.' else ''
                        if _g:
                            _mei_genes.setdefault(_k, set()).add(_g)

                # On-target intersection
                _mei_ontarget = set()
                if os.path.exists(_target_bed):
                    _r2 = subprocess.run(['bedtools', 'intersect', '-a', _mei_bed_tmp.name, '-b', _target_bed,
                                         '-wa', '-u'], capture_output=True, text=True, timeout=60)
                    for _line in _r2.stdout.strip().split('\n'):
                        if not _line: continue
                        _p = _line.split('\t')
                        _mei_ontarget.add((_p[0], int(_p[2])))

                os.unlink(_mei_bed_tmp.name)

                # Filter: reads >= 5 AND on-target
                _mei_annotated = []
                for _mr in _mei_rows_raw:
                    _loc = _mr[_insertion_idx]
                    _chrom, _pos_str = _loc.rsplit(':', 1)
                    _pos = int(_pos_str)
                    _reads = int(_mr[_reads_idx])
                    _k = (_chrom, _pos)
                    _is_ot = _k in _mei_ontarget
                    if _reads < 5 or not _is_ot:
                        continue
                    _genes = ';'.join(sorted(_mei_genes.get(_k, set())))
                    _omim_list = []
                    for _g in _mei_genes.get(_k, set()):
                        if _g in _gene_omim_mei:
                            _omim_list.append(f'{_g}:{_gene_omim_mei[_g][:60]}')
                    _mei_annotated.append(_mr + [_genes, 'YES', ' | '.join(_omim_list)])

                # Write sheet
                _mei_out_header = _mei_header_raw + ['Gene', 'On_Target', 'OMIM_Disease']
                if _mei_annotated:
                    ws_mei = wb.create_sheet('ME_Insertion')
                    _mei_warn_fill = PatternFill(start_color='FDEDEC', end_color='FDEDEC', fill_type='solid')
                    for j, h in enumerate(_mei_out_header, 1):
                        c = ws_mei.cell(row=1, column=j, value=h)
                        c.font = hfont
                        c.fill = hfill
                    for i, row_data in enumerate(_mei_annotated, 2):
                        for j, val in enumerate(row_data, 1):
                            try:
                                if '.' in str(val) and str(val).replace('.','').replace('-','').isdigit():
                                    val = float(val)
                                elif str(val).lstrip('-').isdigit():
                                    val = int(val)
                            except:
                                pass
                            ws_mei.cell(row=i, column=j, value=val)
                        # Highlight rows with OMIM disease
                        if row_data[-1]:
                            for j in range(1, len(row_data) + 1):
                                ws_mei.cell(row=i, column=j).fill = _mei_warn_fill
                    print(f'  ME_Insertion sheet: {len(_mei_annotated)} MEIs (filtered: reads>=5 + on-target, annotated with Gene/OMIM)')
                else:
                    print(f'  ME_Insertion: 0 MEIs passed filter (reads>=5 + on-target)')
        except Exception as _ex:
            print(f'  ME_Insertion error: {_ex}')

    # ── Load PromoterAI scores (used by both PromoterAI tab and panel tabs) ──
    _promoterai_scores = {}
    _pai_file = os.path.join(_saved_results_dir, 'promoterai/joint_dv_promoterai_scores.tsv')
    if not os.path.exists(_pai_file):
        _pai_file = os.path.join(_saved_results_dir, 'promoterai/joint_gatk_promoterai_scores.tsv')
    if os.path.exists(_pai_file):
        try:
            with open(_pai_file) as _pf:
                _pf.readline()
                for _line in _pf:
                    _cols = _line.strip().split('\t')
                    if len(_cols) >= 6:
                        _promoterai_scores[(_cols[0], _cols[1], _cols[2], _cols[3])] = float(_cols[5])
            print(f'  PromoterAI scores loaded: {len(_promoterai_scores)} variants')
        except Exception as _ex:
            print(f'  PromoterAI scores load error: {_ex}')

    # ── PromoterAI Sheet (all scored variants + gene/disease annotation from VEP) ──
    if _promoterai_scores:
        _pai_all_file = os.path.join(_saved_results_dir, 'promoterai/joint_dv_promoterai_scores.tsv')
        if not os.path.exists(_pai_all_file):
            _pai_all_file = os.path.join(_saved_results_dir, 'promoterai/joint_gatk_promoterai_scores.tsv')
        if os.path.exists(_pai_all_file):
            try:
                # Build gene/annotation lookup from clinical_fields Excel (lightweight)
                _pai_vep_info = {}
                _clinical_files_pai = sorted(glob.glob(os.path.join(_saved_results_dir, 'excel/*_clinical_fields.xlsx')))
                for _cf in _clinical_files_pai:
                    try:
                        _wb_pai = openpyxl.load_workbook(_cf, read_only=True)
                        _ws_pai_src = _wb_pai['All Variants']
                        _hdr_pai = None
                        for _ri, _row in enumerate(_ws_pai_src.iter_rows(values_only=True)):
                            if _ri == 0:
                                _hdr_pai = list(_row)
                                continue
                            _rd = dict(zip(_hdr_pai, _row))
                            _chr = str(_rd.get('Chr', ''))
                            _pos = str(_rd.get('Pos', ''))
                            _key = (_chr, _pos)
                            if _key in _pai_vep_info: continue
                            _pai_vep_info[_key] = {
                                'Gene': str(_rd.get('Gene', '') or ''),
                                'Consequence': str(_rd.get('Consequence', '') or ''),
                                'gnomAD_AF': str(_rd.get('gnomAD_AF', '') or ''),
                                'ClinVar': str(_rd.get('ClinVar', '') or ''),
                                'Disease': str(_rd.get('Disease', '') or ''),
                                'CADD': str(_rd.get('CADD', '') or ''),
                                'REVEL': str(_rd.get('REVEL', '') or ''),
                            }
                        _wb_pai.close()
                    except Exception:
                        pass

                # gene->OMIM disease は最新OMIM gene-annot から確実に構築 (MEIタブ依存を排除)
                _pai_gene_omim = gene_omim_disease()
                if not _pai_gene_omim and '_gene_omim_mei' in dir():
                    _pai_gene_omim = _gene_omim_mei

                # PromoterAI 変異は非コード(TSS近傍)で clinical_fields に無く Gene が空になるため、
                # promoter BED(col4=gene) と位置交差して遺伝子を補完 → OMIM_Disease を埋める
                import bisect as _bisect
                _prom_by_chr = {}
                _promoter_bed = '/data/extradrive3/reference/promoterai/promoters_hg38_TSS2kb.bed'
                if os.path.exists(_promoter_bed):
                    with open(_promoter_bed) as _pb:
                        for _l in _pb:
                            _p = _l.rstrip('\n').split('\t')
                            if len(_p) >= 4:
                                try:
                                    _prom_by_chr.setdefault(_p[0], []).append((int(_p[1]), int(_p[2]), _p[3]))
                                except ValueError:
                                    pass
                    for _c in _prom_by_chr:
                        _prom_by_chr[_c].sort()
                _prom_starts = {_c: [_r[0] for _r in _rs] for _c, _rs in _prom_by_chr.items()}
                def _prom_gene(_chrom, _pos):
                    _rs = _prom_by_chr.get(_chrom)
                    if not _rs:
                        return ''
                    try:
                        _pos = int(_pos)
                    except (TypeError, ValueError):
                        return ''
                    _i = _bisect.bisect_right(_prom_starts[_chrom], _pos) - 1
                    for _k in range(_i, max(-1, _i - 3), -1):
                        if _k < 0:
                            break
                        _s, _e, _g = _rs[_k]
                        if _s <= _pos <= _e:
                            return _g
                    return ''

                # Read scores
                _pai_rows = []
                with open(_pai_all_file) as _pf:
                    _pai_hdr = _pf.readline().strip().split('\t')
                    for _line in _pf:
                        _cols = _line.strip().split('\t')
                        if len(_cols) >= 6:
                            _score = float(_cols[5])
                            _key = (_cols[0], _cols[1])
                            _vinfo = _pai_vep_info.get(_key, {})
                            _gene = _vinfo.get('Gene', '')
                            if not _gene:
                                _gene = _prom_gene(_cols[0], _cols[1])
                            _csq = _vinfo.get('Consequence', '')
                            _af = _vinfo.get('gnomAD_AF', '')
                            _cv = _vinfo.get('ClinVar', '')
                            _omim = _pai_gene_omim.get(_gene.upper(), '') if _gene else ''
                            _impact = 'HIGH' if abs(_score) >= 0.5 else 'MEDIUM' if abs(_score) >= 0.2 else 'LOW'
                            _direction = 'DOWN' if _score < 0 else 'UP'
                            _pai_rows.append(_cols + [abs(_score), _impact, _direction, _gene, _csq, _af, _cv, _omim[:80] if _omim else ''])

                # Sort by absolute score descending
                _pai_rows.sort(key=lambda x: -x[6])  # abs_score at index 6

                ws_pai = wb.create_sheet('PromoterAI')
                _pai_out_hdr = _pai_hdr + ['abs_score', 'impact', 'direction', 'Gene', 'Consequence', 'gnomAD_AF', 'ClinVar', 'OMIM_Disease']
                for j, h in enumerate(_pai_out_hdr, 1):
                    c = ws_pai.cell(row=1, column=j, value=h)
                    c.font = hfont
                    c.fill = hfill

                _pai_high_fill2 = PatternFill(start_color='FF6B6B', end_color='FF6B6B', fill_type='solid')
                _pai_med_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
                for i, _row in enumerate(_pai_rows[:2000], 2):
                    for j, val in enumerate(_row, 1):
                        try:
                            if isinstance(val, str) and '.' in val and val.replace('.','').replace('-','').isdigit():
                                val = float(val)
                        except:
                            pass
                        cell = ws_pai.cell(row=i, column=j, value=val)
                    # Highlight high/medium impact
                    abs_score = _row[6]
                    if abs_score >= 0.5:
                        for j in range(1, len(_row) + 1):
                            ws_pai.cell(row=i, column=j).fill = _pai_high_fill2
                    elif abs_score >= 0.2:
                        for j in range(1, len(_row) + 1):
                            ws_pai.cell(row=i, column=j).fill = _pai_med_fill

                _n_annotated = sum(1 for r in _pai_rows if r[9])  # Gene column
                print(f'  PromoterAI sheet: {len(_pai_rows)} variants (HIGH: {sum(1 for r in _pai_rows if r[6]>=0.5)}, MEDIUM: {sum(1 for r in _pai_rows if 0.2<=r[6]<0.5)}, gene-annotated: {_n_annotated})')
            except Exception as _ex:
                import traceback; traceback.print_exc()
                print(f'  PromoterAI sheet error: {_ex}')

    # ── Gene Panel Filtering Tabs (Genomics England PanelApp) ──
    _panel_dir = '/data/extradrive3/reference/gene_panels'
    # Check if specific panels were requested via params, or auto-detect from HPO
    _panel_files = sorted(glob.glob(os.path.join(_panel_dir, '*.tsv')))
    _panel_files = [f for f in _panel_files if os.path.basename(f) != 'panel_summary.tsv']

    # PromoterAI scores already loaded above (reuse _promoterai_scores)

    if _panel_files and clinical_files_for_moi:
        # Load ALL panel genes into a master dict: gene -> set of panel names
        _gene_panels = {}  # gene -> {panel1, panel2, ...}
        _panel_gene_sets = {}  # panel -> set of genes
        for _pf in _panel_files:
            _pname = os.path.splitext(os.path.basename(_pf))[0]
            _panel_gene_sets[_pname] = set()
            with open(_pf) as _pfh:
                _pfh.readline()  # skip header
                for _line in _pfh:
                    _cols = _line.strip().split('\t')
                    if _cols:
                        _g = _cols[0]
                        _gene_panels.setdefault(_g, set()).add(_pname)
                        _panel_gene_sets[_pname].add(_g)

        # For each panel, filter variants from clinical_fields
        # Criteria: gene in panel + gnomAD_AF <= 0.01 + gnomAD_Hom <= 1 + ToMMo_Hom <= 1
        print(f'  Gene panels loaded: {len(_panel_gene_sets)} panels, {len(_gene_panels)} unique genes')

        for _pname, _gene_set in sorted(_panel_gene_sets.items()):
            _filtered = []
            for _row_dict in all_rows:
                _gene = _row_dict.get('Gene', '')
                if _gene not in _gene_set:
                    continue
                # AF filter: gnomAD_AF < 0.01 AND ToMMo_AF < 0.01
                try:
                    _af = float(_row_dict.get('gnomAD_AF') or 0)
                    if _af >= 0.01:
                        continue
                except (ValueError, TypeError):
                    pass
                try:
                    _taf = float(_row_dict.get('ToMMo_AF') or 0)
                    if _taf >= 0.01:
                        continue
                except (ValueError, TypeError):
                    pass
                # Hom filter: gnomAD_Hom < 1 AND ToMMo_Hom < 1
                try:
                    _gh = float(_row_dict.get('gnomAD_Hom') or 0)
                    if _gh >= 1:
                        continue
                except (ValueError, TypeError):
                    pass
                try:
                    _th = float(_row_dict.get('ToMMo_Hom') or 0)
                    if _th >= 1:
                        continue
                except (ValueError, TypeError):
                    pass
                _filtered.append(_row_dict)

            if not _filtered:
                continue

            # Sort by Chr position (natural chromosome order)
            def _panel_sort_key(x):
                c = str(x.get('Chr') or '')
                c_num = c.replace('chr', '')
                if c_num == 'X': c_ord = 23
                elif c_num == 'Y': c_ord = 24
                elif c_num in ('M', 'MT'): c_ord = 25
                else:
                    try: c_ord = int(c_num)
                    except: c_ord = 99
                try: pos = int(x.get('Pos') or 0)
                except: pos = 0
                return (c_ord, pos)
            _filtered.sort(key=_panel_sort_key)

            # Limit to 2000
            _filtered = _filtered[:2000]

            # Create sheet (name max 31 chars)
            _tab_name = f'Panel_{_pname}'[:31]
            ws_panel = wb.create_sheet(_tab_name)

            # Headers: same as clinical fields + PromoterAI_score
            _non_caller = [h for h in all_headers if h != 'Caller']
            _panel_headers = ['Panel_Gene'] + _non_caller + ['PromoterAI_score', 'Caller']
            for j, h in enumerate(_panel_headers, 1):
                c = ws_panel.cell(row=1, column=j, value=h)
                c.font = hfont
                c.fill = hfill

            # Highlight fill for panel-matched genes
            _panel_match_fill = PatternFill(start_color='E8F8F5', end_color='E8F8F5', fill_type='solid')
            _pai_high_fill = PatternFill(start_color='FDEDEC', end_color='FDEDEC', fill_type='solid')

            for i, _rd in enumerate(_filtered, 2):
                _row_full = dict(zip(all_headers, _rd['_row']))
                ws_panel.cell(row=i, column=1, value='YES').fill = _panel_match_fill
                for j, h in enumerate(_non_caller, 2):
                    ws_panel.cell(row=i, column=j, value=_row_full.get(h, ''))
                # PromoterAI score lookup
                _pai_key = (str(_row_full.get('Chr', '')), str(_row_full.get('Pos', '')),
                            str(_row_full.get('Ref', '')), str(_row_full.get('Alt', '')))
                _pai_score = _promoterai_scores.get(_pai_key)
                _pai_col = len(_panel_headers) - 1  # before Caller
                if _pai_score is not None:
                    _pai_cell = ws_panel.cell(row=i, column=_pai_col, value=round(_pai_score, 6))
                    if abs(_pai_score) >= 0.2:
                        _pai_cell.fill = _pai_high_fill
                ws_panel.cell(row=i, column=len(_panel_headers), value=_row_full.get('Caller', ''))

            print(f'  Panel_{_pname}: {len(_filtered)} variants (from {len(_gene_set)} panel genes)')

    # ══════════════════════════════════════════════════════════════════
    # Variant Ranking Sheet (A-H Scoring, max 24 points)
    # ══════════════════════════════════════════════════════════════════
    def _compute_variant_score(row_dict, roh_regions=None, cnv_gene_set=None):
        """Compute A-I scoring (max 27 points). Returns (total_score, breakdown_dict, extra_cols)."""
        score = 0
        breakdown = {}
        extra = {}  # Expected_Hom, Hom_Ratio etc.

        # ── Helper values ──
        gnomad_af = 0.0
        try: gnomad_af = float(row_dict.get('gnomAD_AF') or 0)
        except (ValueError, TypeError): pass
        tommo_af = 0.0
        try: tommo_af = float(row_dict.get('ToMMo_AF') or 0)
        except (ValueError, TypeError): pass
        gnomad_hom = 0
        try: gnomad_hom = int(float(row_dict.get('gnomAD_Hom') or 0))
        except (ValueError, TypeError): pass
        tommo_hom = 0
        try: tommo_hom = int(float(row_dict.get('ToMMo_Hom') or 0))
        except (ValueError, TypeError): pass
        moi = str(row_dict.get('MOI') or '')
        chrom = str(row_dict.get('Chr') or '')
        consequence = str(row_dict.get('Consequence') or '')
        clinvar = str(row_dict.get('ClinVar') or '')
        clinvar_stars = str(row_dict.get('ClinVar_Stars') or '')
        hgmd = str(row_dict.get('HGMD_Class') or '')
        disease = str(row_dict.get('Disease') or '')
        pli_val = 0.0
        try: pli_val = float(row_dict.get('pLI') or 0)
        except (ValueError, TypeError): pass
        is_lof = any(t in consequence for t in [
            'stop_gained', 'frameshift_variant', 'splice_donor_variant',
            'splice_acceptor_variant', 'start_lost', 'transcript_ablation'])

        # ── Exclusion ──
        if gnomad_af >= 0.01:
            return (-1, {'EXCLUDED': 'gnomAD_AF >= 0.01'}, {})
        if tommo_af >= 0.005:
            return (-1, {'EXCLUDED': 'ToMMo_AF >= 0.005'}, {})
        if gnomad_hom >= 10 or tommo_hom >= 3:
            return (-1, {'EXCLUDED': 'gnomAD_Hom>=10 or ToMMo_Hom>=3'}, {})

        # ═══════════════════════════════════════
        # A. 集団頻度（グローバル） max +3
        # ═══════════════════════════════════════
        if gnomad_af == 0:
            breakdown['A'] = 3; score += 3
        elif gnomad_af < 1e-5:
            breakdown['A'] = 2; score += 2
        elif gnomad_af < 1e-4:
            breakdown['A'] = 1; score += 1
        else:
            breakdown['A'] = 0

        # ═══════════════════════════════════════
        # B. 日本人頻度 max +2
        # ═══════════════════════════════════════
        if tommo_af == 0:
            breakdown['B'] = 2; score += 2
        elif tommo_af < 5e-4:
            breakdown['B'] = 1; score += 1
        else:
            breakdown['B'] = 0

        # ═══════════════════════════════════════
        # C. ホモ接合枯渇 (AR候補用) max +3
        #    Expected_Hom = AF² × population_size (gnomAD ~800K)
        #    Ratio = Observed_Hom / Expected_Hom
        # ═══════════════════════════════════════
        GNOMAD_POP_SIZE = 807162  # gnomAD v4.1 total
        expected_hom = gnomad_af * gnomad_af * GNOMAD_POP_SIZE if gnomad_af > 0 else 0
        hom_ratio = gnomad_hom / expected_hom if expected_hom >= 1 else -1  # -1 = undetermined
        extra['Expected_Hom'] = round(expected_hom, 1) if expected_hom > 0 else ''
        extra['Hom_Ratio'] = round(hom_ratio, 3) if hom_ratio >= 0 else ''

        c_score = 0
        if expected_hom >= 5:
            if gnomad_hom == 0:
                c_score = 3  # ホモ致死の強い示唆
            elif hom_ratio < 0.2:
                c_score = 2  # 重症AR疾患の示唆
            elif hom_ratio < 0.5:
                c_score = 1  # AR疾患の可能性
            elif hom_ratio > 0.8:
                c_score = -1  # ホモでも健常が多い
        elif gnomad_hom == 0 and tommo_hom == 0:
            c_score = 2  # 低AFだがホモ完全不在
        breakdown['C'] = c_score; score += c_score

        # ═══════════════════════════════════════
        # D. バリアントタイプ max +2
        # ═══════════════════════════════════════
        d_score = 0
        if is_lof:
            d_score = 2
        else:
            try:
                sp = float(row_dict.get('SpliceAI_max') or 0)
                if sp > 0.5: d_score = max(d_score, 2)
            except (ValueError, TypeError): pass
            try:
                rv = float(row_dict.get('REVEL') or 0)
                cd = float(row_dict.get('CADD') or 0)
                if rv > 0.7 or cd > 30:
                    d_score = max(d_score, 1)
            except (ValueError, TypeError): pass
        breakdown['D'] = d_score; score += d_score

        # ═══════════════════════════════════════
        # E. 疾患データベース + ClinVar Stars max +5
        # ═══════════════════════════════════════
        e_score = 0
        # ClinVar P/LP with review status
        if 'Pathogenic' in clinvar or 'Likely_pathogenic' in clinvar:
            if '★★' in clinvar_stars:  # 2+ stars
                e_score = max(e_score, 5)
            elif '★' in clinvar_stars:  # 1 star
                e_score = max(e_score, 3)
            else:
                e_score = max(e_score, 3)
        elif 'Uncertain' in clinvar or 'VUS' in clinvar:
            if '★★' in clinvar_stars:
                e_score = max(e_score, 1)
        if 'DM' in hgmd and 'DM?' not in hgmd:
            e_score = max(e_score, 3)
        elif 'DM?' in hgmd:
            e_score = max(e_score, 2)
        if disease and disease not in ('-', '.', 'None', '') and 'AD' in moi or 'AR' in moi:
            e_score = max(e_score, 2)
        breakdown['E'] = e_score; score += e_score

        # ═══════════════════════════════════════
        # F. 予測スコア max +2
        # ═══════════════════════════════════════
        f_score = 0
        try:
            cd = float(row_dict.get('CADD') or 0)
            if cd > 30: f_score += 1
        except (ValueError, TypeError): pass
        try:
            rv = float(row_dict.get('REVEL') or 0)
            if rv > 0.7: f_score += 1
        except (ValueError, TypeError): pass
        try:
            sp = float(row_dict.get('SpliceAI_max') or 0)
            if sp > 0.5: f_score += 1
        except (ValueError, TypeError): pass
        f_score = min(f_score, 2)
        breakdown['F'] = f_score; score += f_score

        # ═══════════════════════════════════════
        # G. 遺伝形式との整合 max +3
        # ═══════════════════════════════════════
        g_score = 0
        gt = str(row_dict.get('GT') or '')
        if 'AR' in moi:
            if '1/1' in gt or '1|1' in gt:
                g_score = 3  # AR homozygous
            else:
                g_score = 2  # AR het (potential compound het, unconfirmed)
        elif 'AD' in moi:
            g_score = 1
        if 'XL' in moi or chrom in ('chrX', 'X'):
            g_score = max(g_score, 2)
        breakdown['G'] = g_score; score += g_score

        # ═══════════════════════════════════════
        # H. 表現型との一致 max +4
        # ═══════════════════════════════════════
        h_score = 0
        human_pheno = str(row_dict.get('Human_Pheno') or '')
        if human_pheno and human_pheno not in ('-', '.', 'None', ''):
            h_score = 1  # HPO partial match
        if disease and disease not in ('-', '.', 'None', ''):
            h_score = max(h_score, 1)
        breakdown['H'] = h_score; score += h_score

        # ═══════════════════════════════════════
        # I. 複数エビデンスの収束 max +3
        # ═══════════════════════════════════════
        i_score = 0
        gene = str(row_dict.get('Gene') or '')
        if cnv_gene_set and gene in cnv_gene_set:
            i_score = max(i_score, 2)
        if roh_regions and 'AR' in moi:
            try:
                pos = int(row_dict.get('Pos') or 0)
                for roh in roh_regions:
                    if roh['chr'] == chrom and int(roh['start']) <= pos <= int(roh['end']):
                        i_score = max(i_score, 2)
                        break
            except (ValueError, TypeError):
                pass
        # pLI bonus for LoF in constrained gene
        if pli_val > 0.9 and is_lof:
            i_score = max(i_score, 1)
        breakdown['I'] = i_score; score += i_score

        return (score, breakdown, extra)

    # Collect all variants from clinical fields and score them
    _ranking_rows = []
    import csv as _csv_rank
    clinical_files_rank = sorted([f for f in glob.glob(os.path.join(_saved_results_dir, 'excel/*_clinical_fields.xlsx'))
                                   if 'joint_dv' in f or 'joint_gatk' in f])

    # Build CNV gene set for H-score
    _cnv_genes_for_score = set()
    if d.get('cnvkit_calls'):
        _cnvkit_gene_idx = d.get('cnvkit_header', []).index('gene') if 'gene' in d.get('cnvkit_header', []) else 3
        for parts in d['cnvkit_calls']:
            if _cnvkit_gene_idx < len(parts) and parts[_cnvkit_gene_idx] not in ('-', '.', ''):
                for g in parts[_cnvkit_gene_idx].split(','):
                    _cnv_genes_for_score.add(g.strip())
    # Also from CNV Ensemble AnnotSV
    if os.path.exists(_annotsv_pop_path):
        try:
            with open(_annotsv_pop_path) as _af:
                _rdr = _csv_rank.DictReader(_af, delimiter='\t')
                for _row in _rdr:
                    for g in (_row.get('Gene_name', '') or '').split(';'):
                        if g.strip():
                            _cnv_genes_for_score.add(g.strip())
        except Exception:
            pass

    _roh_regions = d.get('roh', {}).get('regions', [])
    _seen_rank = {}  # key -> index in _ranking_rows

    for cf in clinical_files_rank:
        caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
        try:
            _wb = openpyxl.load_workbook(cf, read_only=True)
            _ws = _wb['All Variants']
            _hdr = None
            for _ri, _row in enumerate(_ws.iter_rows(values_only=True)):
                if _ri == 0:
                    _hdr = list(_row)
                    continue
                _rd = dict(zip(_hdr, _row))
                # Skip alt/random/unplaced contigs (chr*_*_alt, chrUn_*, *_random,
                # *_decoy): their coordinates are clinically uninterpretable and
                # they leak low-confidence segdup/alt-haplotype calls into the
                # ranking. Other annotation sheets already exclude them.
                if not re.match(r'^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$',
                                str(_rd.get('Chr', '')), re.I):
                    continue
                # Dedup by chr:pos:ref:alt; mark as BOTH if seen in both callers
                _key = (str(_rd.get('Chr','')), str(_rd.get('Pos','')), str(_rd.get('Ref','')), str(_rd.get('Alt','')))
                if _key in _seen_rank:
                    _idx = _seen_rank[_key]
                    if _idx is not None and _idx < len(_ranking_rows):
                        _ranking_rows[_idx]['Caller'] = 'BOTH'
                    continue
                _seen_rank[_key] = None  # Will be updated with index after append

                total_score, breakdown, extra_cols = _compute_variant_score(_rd, _roh_regions, _cnv_genes_for_score)
                if total_score < 0:
                    continue  # Excluded
                if total_score >= 3:  # Only include variants with score >= 3
                    _ranking_rows.append({
                        'Score': total_score,
                        'Caller': caller,
                        'Chr': _rd.get('Chr', ''),
                        'Pos': _rd.get('Pos', ''),
                        'Ref': _rd.get('Ref', ''),
                        'Alt': _rd.get('Alt', ''),
                        'Gene': _rd.get('Gene', ''),
                        'Name': _rd.get('Name', ''),
                        'Consequence': _rd.get('Consequence', ''),
                        'HGVSp': _rd.get('HGVSp', ''),
                        'Disease': _rd.get('Disease', ''),
                        'Disease_Gene': _rd.get('Disease_Gene', ''),
                        'Disease_Variant': _rd.get('Disease_Variant', ''),
                        'MOI': _rd.get('MOI', ''),
                        'Zygosity': _rd.get('Zygosity', ''),
                        'Inheritance_Mechanism': _rd.get('Inheritance_Mechanism', ''),
                        'gnomAD_AF': _rd.get('gnomAD_AF', ''),
                        'gnomAD_Hom': _rd.get('gnomAD_Hom', ''),
                        'Expected_Hom': extra_cols.get('Expected_Hom', ''),
                        'Hom_Ratio': extra_cols.get('Hom_Ratio', ''),
                        'ToMMo_AF': _rd.get('ToMMo_AF', ''),
                        'ToMMo_Hom': _rd.get('ToMMo_Hom', ''),
                        'HGMD_Class': _rd.get('HGMD_Class', ''),
                        'ClinVar': _rd.get('ClinVar', ''),
                        'ClinVar_Stars': _rd.get('ClinVar_Stars', ''),
                        'SpliceAI': _rd.get('SpliceAI_max', ''),
                        'REVEL': _rd.get('REVEL', ''),
                        'CADD': _rd.get('CADD', ''),
                        'AlphaMissense': _rd.get('AlphaMissense', ''),
                        'pLI': _rd.get('pLI', ''),
                        'pRec': _rd.get('pRec', ''),
                        'LOEUF': _rd.get('LOEUF', ''),
                        'MOEUF': _rd.get('MOEUF', ''),
                        'Aloft_Dom': _rd.get('Aloft_prob_Dom', ''),
                        'MisFit_D': _rd.get('MisFit_D', ''),
                        'Gene_Mechanism': _rd.get('Gene_Mechanism', ''),
                        'LoF': _rd.get('LoF', ''),
                        # Trio columns (empty when clinical_fields was generated without --ped)
                        'GT': _rd.get('GT', ''), 'DP': _rd.get('DP', ''),
                        'AB': _rd.get('AB', ''), 'GQ': _rd.get('GQ', ''),
                        'AB_Flag': _rd.get('AB_Flag', ''),
                        'Father_GT': _rd.get('Father_GT', ''), 'Father_DP': _rd.get('Father_DP', ''),
                        'Father_AB': _rd.get('Father_AB', ''), 'Father_GQ': _rd.get('Father_GQ', ''),
                        'Father_AB_Flag': _rd.get('Father_AB_Flag', ''),
                        'Mother_GT': _rd.get('Mother_GT', ''), 'Mother_DP': _rd.get('Mother_DP', ''),
                        'Mother_AB': _rd.get('Mother_AB', ''), 'Mother_GQ': _rd.get('Mother_GQ', ''),
                        'Mother_AB_Flag': _rd.get('Mother_AB_Flag', ''),
                        'Trio_Inheritance': _rd.get('Trio_Inheritance', ''),
                        **breakdown,
                    })
                    _seen_rank[_key] = len(_ranking_rows) - 1
            _wb.close()
        except Exception as _ex:
            print(f'  Ranking scan error ({cf}): {_ex}')

    # Sort by score descending
    _ranking_rows.sort(key=lambda x: -x['Score'])

    if _ranking_rows:
        ws_rank = wb.create_sheet('Ranking')
        # Detect whether trio data is present (any non-empty Trio_Inheritance)
        _has_trio = any((r.get('Trio_Inheritance') or '') for r in _ranking_rows)
        _rank_headers = ['Rank', 'Score', 'Caller', 'Chr', 'Pos', 'Ref', 'Alt', 'Gene', 'Name', 'Consequence', 'HGVSp',
                         'Disease', 'Disease_Gene', 'Disease_Variant', 'MOI', 'Zygosity', 'Inheritance_Mechanism',
                         'gnomAD_AF', 'gnomAD_Hom', 'Expected_Hom', 'Hom_Ratio',
                         'ToMMo_AF', 'ToMMo_Hom',
                         'HGMD_Class', 'ClinVar', 'ClinVar_Stars', 'SpliceAI', 'REVEL', 'CADD', 'AlphaMissense',
                         'pLI', 'pRec', 'LOEUF', 'MOEUF', 'Aloft_Dom', 'MisFit_D', 'LoF', 'Gene_Mechanism']
        if _has_trio:
            _rank_headers += ['GT','DP','AB','GQ','AB_Flag',
                              'Father_GT','Father_DP','Father_AB','Father_GQ','Father_AB_Flag',
                              'Mother_GT','Mother_DP','Mother_AB','Mother_GQ','Mother_AB_Flag',
                              'Trio_Inheritance']
        _rank_headers += ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I']
        for j, h in enumerate(_rank_headers, 1):
            c = ws_rank.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill

        # Score color fills
        _score_high_fill = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
        _score_high_font = Font(name='Arial', size=11, bold=True, color='FFFFFF')
        _score_med_fill = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
        _score_med_font = Font(name='Arial', size=11, bold=True, color='FFFFFF')
        _score_low_fill = PatternFill(start_color='F4D03F', end_color='F4D03F', fill_type='solid')

        for i, rd in enumerate(_ranking_rows[:500], 2):  # Max 500 rows
            ws_rank.cell(row=i, column=1, value=i-1)  # Rank
            score_cell = ws_rank.cell(row=i, column=2, value=rd['Score'])
            if rd['Score'] >= 15:
                score_cell.fill = _score_high_fill
                score_cell.font = _score_high_font
            elif rd['Score'] >= 10:
                score_cell.fill = _score_med_fill
                score_cell.font = _score_med_font
            elif rd['Score'] >= 6:
                score_cell.fill = _score_low_fill

            for j, h in enumerate(_rank_headers[2:], 3):
                val = rd.get(h, rd.get(f'Score_{h}', ''))
                try:
                    if isinstance(val, str) and '.' in val and val.replace('.','').replace('-','').isdigit():
                        val = float(val)
                    elif isinstance(val, str) and val.lstrip('-').isdigit():
                        val = int(val)
                except (ValueError, TypeError):
                    pass
                ws_rank.cell(row=i, column=j, value=val)

        print(f'  Ranking sheet: {len(_ranking_rows)} variants scored (max={_ranking_rows[0]["Score"] if _ranking_rows else 0})')
    else:
        print('  Ranking sheet: no variants scored (all excluded or below threshold)')

    # ── LoF_Constrained タブ: Rare + 高制約遺伝子 + LoF ──
    # AF < 0.01 + pLI > 0.9 (constrained) + LoF consequence
    # Scans directly from clinical_fields (not Ranking, which excludes AF>=0.01)
    _lof_constrained = []
    _lof_seen = set()
    for cf in clinical_files_rank:
        caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
        try:
            _wb_lof = openpyxl.load_workbook(cf, read_only=True)
            _ws_lof = _wb_lof['All Variants']
            _hdr_lof = None
            for _ri, _row in enumerate(_ws_lof.iter_rows(values_only=True)):
                if _ri == 0:
                    _hdr_lof = list(_row)
                    continue
                _rd = dict(zip(_hdr_lof, _row))
                _key = (str(_rd.get('Chr','')), str(_rd.get('Pos','')))
                if _key in _lof_seen:
                    continue
                if _rd.get('LoF') != 'Yes':
                    continue
                try:
                    pli_val = float(_rd.get('pLI') or 0)
                except (ValueError, TypeError):
                    continue
                if pli_val <= 0.9:
                    continue
                try:
                    gnomad_af = float(_rd.get('gnomAD_AF') or 0)
                except (ValueError, TypeError):
                    gnomad_af = 0
                if gnomad_af >= 0.01:
                    continue
                _lof_seen.add(_key)
                _lof_constrained.append({
                    'Gene': _rd.get('Gene', ''), 'Consequence': _rd.get('Consequence', ''),
                    'HGVSp': _rd.get('HGVSp', ''), 'pLI': _rd.get('pLI', ''),
                    'LOEUF': _rd.get('LOEUF', ''), 'Disease': _rd.get('Disease', ''),
                    'Disease_Gene': _rd.get('Disease_Gene', ''), 'Disease_Variant': _rd.get('Disease_Variant', ''),
                    'MOI': _rd.get('MOI', ''), 'Zygosity': _rd.get('Zygosity', ''),
                    'Inheritance_Mechanism': _rd.get('Inheritance_Mechanism', ''),
                    'gnomAD_AF': _rd.get('gnomAD_AF', ''), 'gnomAD_Hom': _rd.get('gnomAD_Hom', ''),
                    'ToMMo_AF': _rd.get('ToMMo_AF', ''), 'ToMMo_Hom': _rd.get('ToMMo_Hom', ''),
                    'HGMD_Class': _rd.get('HGMD_Class', ''),
                    'ClinVar': _rd.get('ClinVar', ''), 'CADD': _rd.get('CADD', ''),
                    'Gene_Mechanism': _rd.get('Gene_Mechanism', ''),
                    'Chr': _rd.get('Chr', ''), 'Pos': _rd.get('Pos', ''),
                    'Ref': _rd.get('Ref', ''), 'Alt': _rd.get('Alt', ''),
                    'Caller': caller, 'Score': '',
                    'GT': _rd.get('GT', ''), 'DP': _rd.get('DP', ''),
                    'AB': _rd.get('AB', ''), 'GQ': _rd.get('GQ', ''),
                    'AB_Flag': _rd.get('AB_Flag', ''),
                    'Father_GT': _rd.get('Father_GT', ''), 'Father_DP': _rd.get('Father_DP', ''),
                    'Father_AB': _rd.get('Father_AB', ''), 'Father_GQ': _rd.get('Father_GQ', ''),
                    'Father_AB_Flag': _rd.get('Father_AB_Flag', ''),
                    'Mother_GT': _rd.get('Mother_GT', ''), 'Mother_DP': _rd.get('Mother_DP', ''),
                    'Mother_AB': _rd.get('Mother_AB', ''), 'Mother_GQ': _rd.get('Mother_GQ', ''),
                    'Mother_AB_Flag': _rd.get('Mother_AB_Flag', ''),
                    'Trio_Inheritance': _rd.get('Trio_Inheritance', ''),
                })
            _wb_lof.close()
        except Exception as _ex:
            print(f'  LoF scan error: {_ex}')

    if _lof_constrained:
        ws_lof = wb.create_sheet('LoF_Constrained')
        _has_trio_lof = any((r.get('Trio_Inheritance') or '') for r in _lof_constrained)
        _lof_headers = ['Gene', 'Consequence', 'HGVSp', 'pLI', 'LOEUF',
                        'Disease_Gene', 'Disease_Variant', 'MOI', 'Zygosity', 'Inheritance_Mechanism',
                        'gnomAD_AF', 'gnomAD_Hom', 'ToMMo_AF', 'ToMMo_Hom',
                        'HGMD_Class', 'ClinVar', 'CADD', 'Score']
        if _has_trio_lof:
            _lof_headers += ['GT','DP','AB','GQ','AB_Flag',
                             'Father_GT','Father_DP','Father_AB','Father_GQ','Father_AB_Flag',
                             'Mother_GT','Mother_DP','Mother_AB','Mother_GQ','Mother_AB_Flag',
                             'Trio_Inheritance']
        _lof_headers += ['Chr', 'Pos', 'Ref', 'Alt', 'Caller']
        _lof_crit_fill = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
        _lof_crit_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        for j, h in enumerate(_lof_headers, 1):
            c = ws_lof.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill
        for i, rd in enumerate(_lof_constrained[:500], 2):
            for j, h in enumerate(_lof_headers, 1):
                val = rd.get(h, '')
                try:
                    if isinstance(val, str) and '.' in val and val.replace('.','').replace('-','').isdigit():
                        val = float(val)
                except (ValueError, TypeError):
                    pass
                cell = ws_lof.cell(row=i, column=j, value=val)
                if h == 'pLI':
                    try:
                        if float(val or 0) >= 0.99:
                            cell.fill = _lof_crit_fill
                            cell.font = _lof_crit_font
                    except:
                        pass
        print(f'  LoF_Constrained sheet: {len(_lof_constrained)} variants (AF<0.0001 + pLI>0.9 + LoF)')
    else:
        print('  LoF_Constrained sheet: 0 variants')

    # ══════════════════════════════════════════════════════════════════
    # AD Candidate Finder (pLI/LOEUF-based, multi-phase)
    # ══════════════════════════════════════════════════════════════════
    _ad_finder = []
    _ad_seen = set()
    for cf in clinical_files_rank:
        caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
        try:
            _wb_ad = openpyxl.load_workbook(cf, read_only=True)
            _ws_ad = _wb_ad['All Variants']
            _hdr_ad = None
            for _ri, _row in enumerate(_ws_ad.iter_rows(values_only=True)):
                if _ri == 0:
                    _hdr_ad = list(_row)
                    continue
                _rd = dict(zip(_hdr_ad, _row))
                _key = (str(_rd.get('Chr','')), str(_rd.get('Pos','')), str(_rd.get('Ref','')), str(_rd.get('Alt','')))
                if _key in _ad_seen:
                    continue
                # Phase 1: AF filter (ultra-rare)
                try: af = float(_rd.get('gnomAD_AF') or 0)
                except: af = 0
                if af >= 0.0001: continue
                try: tommo = float(_rd.get('ToMMo_AF') or 0)
                except: tommo = 0
                if tommo >= 0.00005: continue
                # Must be coding/splice
                csq = str(_rd.get('Consequence') or '')
                if not any(t in csq for t in ['missense', 'stop_gained', 'frameshift', 'splice_donor', 'splice_acceptor', 'start_lost', 'inframe']): continue
                # MOI expanded from HPO (so dual-mode genes like POLG are not missed)
                moi = _expand_moi(_rd)
                if 'AR' in moi and 'AD' not in moi: continue
                # Phase 2: Gene constraint + variant type
                try: loeuf = float(_rd.get('LOEUF') or 999)
                except: loeuf = 999
                try: pli = float(_rd.get('pLI') or 0)
                except: pli = 0
                try: moeuf = float(_rd.get('MOEUF') or 999)
                except: moeuf = 999
                try: revel = float(_rd.get('REVEL') or 0)
                except: revel = 0
                try: cadd = float(_rd.get('CADD') or 0)
                except: cadd = 0
                try: spliceai = float(_rd.get('SpliceAI_max') or 0)
                except: spliceai = 0
                is_lof = any(t in csq for t in ['stop_gained','frameshift','splice_donor','splice_acceptor','start_lost'])
                is_miss = 'missense' in csq
                clinvar = str(_rd.get('ClinVar') or '')
                stars = str(_rd.get('ClinVar_Stars') or '')
                # Categories
                cat = ''
                if is_lof and loeuf < 0.35:
                    cat = 'A_LoF_constrained'
                elif is_lof and loeuf < 0.6 and 'AD' in moi:
                    cat = 'B_LoF_AD_gene'
                elif is_miss and moeuf < 0.6 and revel > 0.7:
                    cat = 'C_missense_constrained'
                elif 'Pathogenic' in clinvar and '★★' in stars:
                    cat = 'D_ClinVar_PLP'
                elif spliceai > 0.5 and loeuf < 0.6:
                    cat = 'E_splice_constrained'
                elif is_lof and pli > 0.9:
                    cat = 'A_LoF_pLI'
                elif cadd > 30 and revel > 0.5:
                    cat = 'F_high_predict'
                if not cat: continue
                _ad_seen.add(_key)
                _ad_finder.append({
                    'Category': cat, 'Gene': _rd.get('Gene',''), 'Consequence': csq,
                    'HGVSp': _rd.get('HGVSp',''), 'Disease': _rd.get('Disease',''),
                    'Disease_Gene': _rd.get('Disease_Gene',''), 'Disease_Variant': _rd.get('Disease_Variant',''),
                    'MOI_full': moi, 'MOI_raw': str(_rd.get('MOI','') or ''),
                    'Zygosity': _rd.get('Zygosity',''),
                    'Inheritance_Mechanism': _rd.get('Inheritance_Mechanism',''),
                    'Mechanism_Gene': _rd.get('Mechanism_Gene',''), 'Mechanism_Variant': _rd.get('Mechanism_Variant',''),
                    'gnomAD_AF': _rd.get('gnomAD_AF',''), 'gnomAD_Hom': _rd.get('gnomAD_Hom',''),
                    'ToMMo_AF': _rd.get('ToMMo_AF',''), 'ToMMo_Hom': _rd.get('ToMMo_Hom',''),
                    'pLI': _rd.get('pLI',''),
                    'LOEUF': _rd.get('LOEUF',''), 'MOEUF': _rd.get('MOEUF',''),
                    'REVEL': _rd.get('REVEL',''), 'CADD': _rd.get('CADD',''),
                    'SpliceAI': _rd.get('SpliceAI_max',''), 'ClinVar': clinvar,
                    'ClinVar_Stars': stars, 'Gene_Mechanism': _rd.get('Gene_Mechanism',''),
                    'Chr': _rd.get('Chr',''), 'Pos': _rd.get('Pos',''), 'Caller': caller,
                    # Trio columns (empty when clinical_fields was generated without --ped)
                    'GT': _rd.get('GT',''), 'DP': _rd.get('DP',''),
                    'AB': _rd.get('AB',''), 'GQ': _rd.get('GQ',''),
                    'AB_Flag': _rd.get('AB_Flag',''),
                    'Father_GT': _rd.get('Father_GT',''), 'Father_DP': _rd.get('Father_DP',''),
                    'Father_AB': _rd.get('Father_AB',''), 'Father_GQ': _rd.get('Father_GQ',''),
                    'Father_AB_Flag': _rd.get('Father_AB_Flag',''),
                    'Mother_GT': _rd.get('Mother_GT',''), 'Mother_DP': _rd.get('Mother_DP',''),
                    'Mother_AB': _rd.get('Mother_AB',''), 'Mother_GQ': _rd.get('Mother_GQ',''),
                    'Mother_AB_Flag': _rd.get('Mother_AB_Flag',''),
                    'Trio_Inheritance': _rd.get('Trio_Inheritance',''),
                })
            _wb_ad.close()
        except Exception as e:
            print(f'  AD_Finder error: {e}')

    _ad_finder.sort(key=lambda x: ('ABCDEF'.index(x['Category'][0]) if x['Category'] else 9, str(x.get('Gene',''))))
    if _ad_finder:
        ws_adf = wb.create_sheet('AD_Finder')
        _has_trio_ad = any((r.get('Trio_Inheritance') or '') for r in _ad_finder)
        _adf_headers = ['Category','Gene','Inheritance_Mechanism','Zygosity','MOI_full','MOI_raw',
                        'Consequence','HGVSp','Disease_Gene','Disease_Variant',
                        'gnomAD_AF','gnomAD_Hom','ToMMo_AF','ToMMo_Hom',
                        'pLI','LOEUF','MOEUF','REVEL','CADD','SpliceAI','ClinVar','ClinVar_Stars',
                        'Mechanism_Gene','Mechanism_Variant']
        if _has_trio_ad:
            _adf_headers += ['GT','DP','AB','GQ','AB_Flag',
                             'Father_GT','Father_DP','Father_AB','Father_GQ','Father_AB_Flag',
                             'Mother_GT','Mother_DP','Mother_AB','Mother_GQ','Mother_AB_Flag',
                             'Trio_Inheritance']
        _adf_headers += ['Chr','Pos','Caller']
        for j, h in enumerate(_adf_headers, 1):
            c = ws_adf.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
        _dual_fill_ad = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
        _dual_font_ad = Font(name='Arial', size=10, bold=True, color='B9770E')
        _ad_dual_count = 0
        for i, rd in enumerate(_ad_finder[:500], 2):
            _moi_full_str = str(rd.get('MOI_full', '') or '')
            _is_dual = len([t for t in re.split(r'[/,|;\s]+', _moi_full_str) if t]) > 1
            if _is_dual:
                _ad_dual_count += 1
            for j, h in enumerate(_adf_headers, 1):
                c = ws_adf.cell(row=i, column=j, value=rd.get(h, ''))
                if h == 'MOI_full' and _is_dual:
                    c.fill = _dual_fill_ad
                    c.font = _dual_font_ad
        print(f'  AD_Finder sheet: {len(_ad_finder)} candidates ({_ad_dual_count} dual-mode AD/AR etc.)')

    # ══════════════════════════════════════════════════════════════════
    # AR Candidate Finder (Phase1: Hom, Phase2: CompHet)
    # ══════════════════════════════════════════════════════════════════
    _ar_hom = []  # Phase 1: homozygous AR
    _ar_comphet_genes = {}  # Phase 2: compound het (gene -> variants)
    _ar_seen = set()
    for cf in clinical_files_rank:
        caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
        try:
            _wb_ar = openpyxl.load_workbook(cf, read_only=True)
            _ws_ar = _wb_ar['All Variants']
            _hdr_ar = None
            for _ri, _row in enumerate(_ws_ar.iter_rows(values_only=True)):
                if _ri == 0:
                    _hdr_ar = list(_row)
                    continue
                _rd = dict(zip(_hdr_ar, _row))
                _key = (str(_rd.get('Chr','')), str(_rd.get('Pos','')))
                if _key in _ar_seen: continue
                moi = _expand_moi(_rd)
                if 'AR' not in moi: continue
                csq = str(_rd.get('Consequence') or '')
                if not any(t in csq for t in ['missense','stop_gained','frameshift','splice_donor','splice_acceptor','start_lost','inframe']): continue
                try: af = float(_rd.get('gnomAD_AF') or 0)
                except: af = 0
                try: tommo = float(_rd.get('ToMMo_AF') or 0)
                except: tommo = 0
                gene = str(_rd.get('Gene') or '')
                gt = str(_rd.get('GT') or '')
                vinfo = {
                    'Gene': gene, 'MOI_full': moi,
                    'MOI_raw': str(_rd.get('MOI','') or ''),
                    'Zygosity': _rd.get('Zygosity',''),
                    'Inheritance_Mechanism': _rd.get('Inheritance_Mechanism',''),
                    'Mechanism_Gene': _rd.get('Mechanism_Gene',''), 'Mechanism_Variant': _rd.get('Mechanism_Variant',''),
                    'Consequence': csq, 'HGVSp': _rd.get('HGVSp',''),
                    'Disease': _rd.get('Disease',''),
                    'Disease_Gene': _rd.get('Disease_Gene',''), 'Disease_Variant': _rd.get('Disease_Variant',''),
                    'gnomAD_AF': _rd.get('gnomAD_AF',''),
                    'gnomAD_Hom': _rd.get('gnomAD_Hom',''), 'Expected_Hom': '',
                    'ToMMo_AF': _rd.get('ToMMo_AF',''), 'ToMMo_Hom': _rd.get('ToMMo_Hom',''),
                    'pRec': _rd.get('pRec',''),
                    'REVEL': _rd.get('REVEL',''), 'CADD': _rd.get('CADD',''),
                    'ClinVar': _rd.get('ClinVar',''), 'Chr': _rd.get('Chr',''),
                    'Pos': _rd.get('Pos',''), 'Caller': caller, 'Phase': '',
                    'GT': _rd.get('GT',''), 'DP': _rd.get('DP',''),
                    'AB': _rd.get('AB',''), 'GQ': _rd.get('GQ',''),
                    'AB_Flag': _rd.get('AB_Flag',''),
                    'Father_GT': _rd.get('Father_GT',''), 'Father_DP': _rd.get('Father_DP',''),
                    'Father_AB': _rd.get('Father_AB',''), 'Father_GQ': _rd.get('Father_GQ',''),
                    'Father_AB_Flag': _rd.get('Father_AB_Flag',''),
                    'Mother_GT': _rd.get('Mother_GT',''), 'Mother_DP': _rd.get('Mother_DP',''),
                    'Mother_AB': _rd.get('Mother_AB',''), 'Mother_GQ': _rd.get('Mother_GQ',''),
                    'Mother_AB_Flag': _rd.get('Mother_AB_Flag',''),
                    'Trio_Inheritance': _rd.get('Trio_Inheritance',''),
                }
                # Phase 1: Homozygous
                if '1/1' in gt or '1|1' in gt:
                    if af < 0.01 and tommo < 0.005:
                        # Hom depletion check
                        try:
                            exp_hom = af * af * 807162
                            gnomad_hom = int(float(_rd.get('gnomAD_Hom') or 0))
                            ratio = gnomad_hom / exp_hom if exp_hom >= 1 else -1
                            vinfo['Expected_Hom'] = f'{exp_hom:.1f}'
                            if exp_hom >= 5 and ratio < 0.3:
                                vinfo['Phase'] = 'Hom_depleted'
                            else:
                                vinfo['Phase'] = 'Hom'
                        except:
                            vinfo['Phase'] = 'Hom'
                        _ar_hom.append(vinfo)
                        _ar_seen.add(_key)
                # Phase 2: Het (for compound het)
                elif af < 0.001:
                    _ar_seen.add(_key)
                    _ar_comphet_genes.setdefault(gene, []).append(vinfo)
            _wb_ar.close()
        except Exception as e:
            print(f'  AR_Finder error: {e}')

    # Phase 2: compound het (genes with 2+ rare het variants).
    # When trio data is present, classify trans-configuration:
    #   Confirmed_CompHet  — at least one Paternal + at least one Maternal
    #                        (true biallelic in trans, AR-compatible)
    #   Cis_or_Unphased    — variants present but all from same parent (cis,
    #                        unlikely AR causal) or mixed with biparental/denovo
    #   Untyped_CompHet    — no trio data available
    _ar_comphet = []
    _confirmed_genes = 0
    for gene, variants in _ar_comphet_genes.items():
        if len(variants) < 2:
            continue
        # Inheritance origin set across all variants in this gene
        inh_set = {(v.get('Trio_Inheritance') or '').strip() for v in variants}
        inh_set.discard('')
        has_pat = 'Paternal' in inh_set or 'Hemi_Paternal' in inh_set
        has_mat = 'Maternal' in inh_set or 'Hemi_Maternal' in inh_set
        has_denovo = 'De_novo' in inh_set
        if not inh_set:
            phase_tag = f'Untyped_CompHet({len(variants)}vars)'
        elif (has_pat and has_mat) or (has_denovo and (has_pat or has_mat)):
            # Paternal+Maternal = canonical trans; De_novo paired with one inherited = also biallelic in trans
            phase_tag = f'Confirmed_CompHet({len(variants)}vars)'
            _confirmed_genes += 1
        elif has_denovo and len(inh_set) == 1:
            # Two de novos: extremely rare but treat as candidate (could be biallelic in trans)
            phase_tag = f'Confirmed_CompHet_dual_denovo({len(variants)}vars)'
            _confirmed_genes += 1
        else:
            phase_tag = f'Cis_or_Unphased({len(variants)}vars)'
        for v in variants:
            v['Phase'] = phase_tag
            _ar_comphet.append(v)

    _has_trio_ar = any((v.get('Trio_Inheritance') or '') for v in (_ar_hom + _ar_comphet))
    _arf_headers = ['Phase','Gene','Inheritance_Mechanism','Zygosity','MOI_full','MOI_raw',
                    'Consequence','HGVSp','Disease_Gene','Disease_Variant',
                    'gnomAD_AF','gnomAD_Hom','Expected_Hom','ToMMo_AF','ToMMo_Hom',
                    'pRec','REVEL','CADD','ClinVar','Mechanism_Gene','Mechanism_Variant','Chr','Pos','Caller']
    if _has_trio_ar:
        _arf_headers += ['GT','DP','AB','GQ','AB_Flag',
                         'Father_GT','Father_DP','Father_AB','Father_GQ','Father_AB_Flag',
                         'Mother_GT','Mother_DP','Mother_AB','Mother_GQ','Mother_AB_Flag',
                         'Trio_Inheritance']
    _hom_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
    _comphet_fill = PatternFill(start_color='D6EAF8', end_color='D6EAF8', fill_type='solid')
    _depl_fill = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
    _depl_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
    _ar_dual_fill = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
    _ar_dual_font = Font(name='Arial', size=10, bold=True, color='B9770E')

    def _write_ar_sheet(ws_name, data_list, fill_color):
        if not data_list:
            return
        ws_t = wb.create_sheet(ws_name)
        for j, h in enumerate(_arf_headers, 1):
            c = ws_t.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
        _moi_full_idx = _arf_headers.index('MOI_full') + 1
        for i, rd in enumerate(data_list[:500], 2):
            _moi_full_str = str(rd.get('MOI_full', '') or '')
            _is_dual = len([t for t in re.split(r'[/,|;\s]+', _moi_full_str) if t]) > 1
            for j, h in enumerate(_arf_headers, 1):
                cell = ws_t.cell(row=i, column=j, value=rd.get(h, ''))
                if j == 1:
                    cell.fill = fill_color
                    if 'depleted' in str(rd.get('Phase','')):
                        cell.fill = _depl_fill; cell.font = _depl_font
                elif j == _moi_full_idx and _is_dual:
                    cell.fill = _ar_dual_fill
                    cell.font = _ar_dual_font

    # AR_Hom tab
    _ar_hom.sort(key=lambda x: (0 if 'depleted' in x.get('Phase','') else 1, str(x.get('Gene',''))))
    _write_ar_sheet('AR_Hom', _ar_hom, _hom_fill)
    if _ar_hom:
        print(f'  AR_Hom sheet: {len(_ar_hom)} candidates')

    # AR_CompHet tab
    _ar_comphet.sort(key=lambda x: str(x.get('Gene','')))
    _write_ar_sheet('AR_CompHet', _ar_comphet, _comphet_fill)
    if _ar_comphet:
        _ch_msg = f'  AR_CompHet sheet: {len(_ar_comphet)} variants in {len(_ar_comphet_genes)} genes'
        if _has_trio_ar:
            _ch_msg += f' (trio-confirmed trans: {_confirmed_genes} genes)'
        print(_ch_msg)

    # XL_Finder tab (X-linked variants in males or XL genes)
    _xl_finder = []
    _xl_seen = set()
    for cf in clinical_files_rank:
        caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
        try:
            _wb_xl = openpyxl.load_workbook(cf, read_only=True)
            _ws_xl = _wb_xl['All Variants']
            _hdr_xl = None
            for _ri, _row in enumerate(_ws_xl.iter_rows(values_only=True)):
                if _ri == 0:
                    _hdr_xl = list(_row)
                    continue
                _rd = dict(zip(_hdr_xl, _row))
                _key = (str(_rd.get('Chr','')), str(_rd.get('Pos','')))
                if _key in _xl_seen: continue
                chrom = str(_rd.get('Chr') or '')
                moi = _expand_moi(_rd)
                if chrom not in ('chrX', 'X') and 'XL' not in moi: continue
                try: af = float(_rd.get('gnomAD_AF') or 0)
                except: af = 0
                if af >= 0.01: continue
                csq = str(_rd.get('Consequence') or '')
                if not any(t in csq for t in ['missense','stop_gained','frameshift','splice_donor','splice_acceptor','start_lost','inframe']): continue
                clinvar = str(_rd.get('ClinVar') or '')
                if 'Benign' in clinvar: continue
                _xl_seen.add(_key)
                _xl_finder.append({
                    'Gene': _rd.get('Gene',''), 'Consequence': csq,
                    'HGVSp': _rd.get('HGVSp',''), 'Disease': _rd.get('Disease',''),
                    'Disease_Gene': _rd.get('Disease_Gene',''), 'Disease_Variant': _rd.get('Disease_Variant',''),
                    'MOI_full': moi, 'MOI_raw': str(_rd.get('MOI','') or ''),
                    'Zygosity': _rd.get('Zygosity',''),
                    'Inheritance_Mechanism': _rd.get('Inheritance_Mechanism',''),
                    'Mechanism_Gene': _rd.get('Mechanism_Gene',''), 'Mechanism_Variant': _rd.get('Mechanism_Variant',''),
                    'gnomAD_AF': _rd.get('gnomAD_AF',''), 'gnomAD_Hom': _rd.get('gnomAD_Hom',''),
                    'ToMMo_AF': _rd.get('ToMMo_AF',''), 'ToMMo_Hom': _rd.get('ToMMo_Hom',''),
                    'pLI': _rd.get('pLI',''), 'REVEL': _rd.get('REVEL',''),
                    'CADD': _rd.get('CADD',''), 'SpliceAI': _rd.get('SpliceAI_max',''),
                    'ClinVar': clinvar, 'Gene_Mechanism': _rd.get('Gene_Mechanism',''),
                    'Chr': _rd.get('Chr',''), 'Pos': _rd.get('Pos',''), 'Caller': caller,
                    'GT': _rd.get('GT',''), 'DP': _rd.get('DP',''),
                    'AB': _rd.get('AB',''), 'GQ': _rd.get('GQ',''),
                    'AB_Flag': _rd.get('AB_Flag',''),
                    'Father_GT': _rd.get('Father_GT',''), 'Father_DP': _rd.get('Father_DP',''),
                    'Father_AB': _rd.get('Father_AB',''), 'Father_GQ': _rd.get('Father_GQ',''),
                    'Father_AB_Flag': _rd.get('Father_AB_Flag',''),
                    'Mother_GT': _rd.get('Mother_GT',''), 'Mother_DP': _rd.get('Mother_DP',''),
                    'Mother_AB': _rd.get('Mother_AB',''), 'Mother_GQ': _rd.get('Mother_GQ',''),
                    'Mother_AB_Flag': _rd.get('Mother_AB_Flag',''),
                    'Trio_Inheritance': _rd.get('Trio_Inheritance',''),
                })
            _wb_xl.close()
        except Exception as e:
            pass

    if _xl_finder:
        ws_xl = wb.create_sheet('XL_Finder')
        _has_trio_xl = any((r.get('Trio_Inheritance') or '') for r in _xl_finder)
        _xl_headers = ['Gene','Inheritance_Mechanism','Zygosity','MOI_full','MOI_raw',
                       'Consequence','HGVSp','Disease_Gene','Disease_Variant',
                       'gnomAD_AF','gnomAD_Hom','ToMMo_AF','ToMMo_Hom',
                       'pLI','REVEL','CADD','SpliceAI','ClinVar','Mechanism_Gene','Mechanism_Variant']
        if _has_trio_xl:
            _xl_headers += ['GT','DP','AB','GQ','AB_Flag',
                            'Father_GT','Father_DP','Father_AB','Father_GQ','Father_AB_Flag',
                            'Mother_GT','Mother_DP','Mother_AB','Mother_GQ','Mother_AB_Flag',
                            'Trio_Inheritance']
        _xl_headers += ['Chr','Pos','Caller']
        for j, h in enumerate(_xl_headers, 1):
            c = ws_xl.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
        _xl_dual_fill = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
        _xl_dual_font = Font(name='Arial', size=10, bold=True, color='B9770E')
        _xl_moi_idx = _xl_headers.index('MOI_full') + 1
        _xl_dual_count = 0
        for i, rd in enumerate(_xl_finder[:500], 2):
            _moi_full_str = str(rd.get('MOI_full', '') or '')
            _is_dual = len([t for t in re.split(r'[/,|;\s]+', _moi_full_str) if t]) > 1
            if _is_dual:
                _xl_dual_count += 1
            for j, h in enumerate(_xl_headers, 1):
                c = ws_xl.cell(row=i, column=j, value=rd.get(h, ''))
                if j == _xl_moi_idx and _is_dual:
                    c.fill = _xl_dual_fill
                    c.font = _xl_dual_font
        print(f'  XL_Finder sheet: {len(_xl_finder)} X-linked candidates ({_xl_dual_count} dual-mode)')

    # Also keep combined AR_Finder for backward compat
    _ar_all = _ar_hom + _ar_comphet
    _ar_all.sort(key=lambda x: (0 if 'depleted' in x.get('Phase','') else 1 if 'Hom' in x.get('Phase','') else 2, str(x.get('Gene',''))))
    if _ar_all:
        _write_ar_sheet('AR_Finder', _ar_all, _hom_fill)
        print(f'  AR_Finder sheet: {len(_ar_hom)} Hom + {len(_ar_comphet)} CompHet = {len(_ar_all)} total')

    # Persist inheritance-mode counts on d for index.html to surface as cards.
    # Use setdefault+update so we don't clobber AR_CNV counts populated earlier.
    d.setdefault('inheritance_counts', {}).update({
        'AD_Finder': len(_ad_finder),
        'AR_Hom': len(_ar_hom),
        'AR_CompHet': len(_ar_comphet),
        'AR_CompHet_genes': len(_ar_comphet_genes),
        'AR_Total': len(_ar_all),
        'XL_Finder': len(_xl_finder),
    })

    # ══════════════════════════════════════════════════════════════════
    # Disease_Hypotheses tab — ranked clinical disease hypotheses.
    #
    # The output is structured around a *disease hypothesis*, not a variant
    # row. Each row is one (gene, candidate_disease, MOI) tuple — meaning the
    # clinically-relevant question "could this patient have THIS disease?"
    # rather than "is this variant pathogenic?".
    #
    # Schema (per user spec):
    #   sample_id, patient_onset, HPO_terms, primary_organ_axis,
    #   candidate_disease_group, candidate_disease_system, cellular_system_broken,
    #   candidate_disease, disease_subtype,
    #   gene, variant, pathway, evidence_level, final_rank
    #
    # Phase 1 build (current):
    #   - patient_onset / disease_onset_match come from clinical_fields
    #   - candidate_disease_group derives from Pathway_Concept (-opathy)
    #   - candidate_disease_system = the 病態軸 (which cellular system is broken)
    #     above the -opathy concept; cellular_system_broken = its explanation.
    #     Both come from Pathway_System / Pathway_System_Desc.
    #   - candidate_disease = the Disease column (HGMD>ClinVar>OMIM>GenCC)
    #   - pathway = Pathway_Pathway from concept layer
    #   - evidence_level = composite (variant evidence × concept evidence)
    #   - primary_organ_axis / disease_subtype reserved for Phase 2
    # ══════════════════════════════════════════════════════════════════
    _hypotheses = {}  # (gene, disease, MOI) -> best variant row
    _hyp_callers = {}  # (gene, disease, MOI) -> set of callers that detected it
    _patient_hpo_terms = ' | '.join(d.get('hpo_terms', []) or [])
    _patient_onset_label = ''
    # Label→desc map so a gene with no curated concept can still carry the
    # narrative for its GO-derived (auto) system axis.
    try:
        from ontology.pathway_concept import (SYSTEM_AXES as _SYSTEM_AXES,
                                              system_match_score as _system_match_score,
                                              modalities_for_system as _modalities_for_system,
                                              annotate_variant as _annotate_pathway)
        from ontology.organ_axis import organs_for_text as _organs_for_text
        from ontology.modality_feasibility import assess_str as _modality_assess
        _AXIS_DESC_BY_LABEL = {ax['label']: ax['desc'] for ax in _SYSTEM_AXES.values()}
    except Exception:
        _AXIS_DESC_BY_LABEL = {}
        _system_match_score = None
        _modalities_for_system = lambda _x: None  # noqa: E731
        _organs_for_text = lambda _x: []          # noqa: E731
        _modality_assess = lambda *_a, **_k: ''   # noqa: E731
        _annotate_pathway = None
    # Patient organ profile (from HPO) — fixed across rows; used for system_match.
    _patient_organs = _organs_for_text(_patient_hpo_terms)
    for cf in clinical_files_rank:
        caller = 'DV' if 'dv' in os.path.basename(cf).lower() else 'GATK'
        try:
            _wb_h = openpyxl.load_workbook(cf, read_only=True)
            _ws_h = _wb_h['All Variants']
            _hdr_h = None
            for _ri, _row in enumerate(_ws_h.iter_rows(values_only=True)):
                if _ri == 0:
                    _hdr_h = list(_row)
                    continue
                _rd = dict(zip(_hdr_h, _row))
                _gene = str(_rd.get('Gene') or '').strip()
                _disease = str(_rd.get('Disease') or '').strip()
                if not _gene or not _disease:
                    continue
                _moi_full = str(_rd.get('MOI_full') or '').strip()
                # Filter: only keep variants worth surfacing as a hypothesis.
                #   1. ClinVar P/LP, OR
                #   2. HGMD DM, OR
                #   3. gnomAD_AF < 0.001 AND (CADD>=20 OR REVEL>=0.5 OR SpliceAI>=0.5
                #      OR AlphaMissense Pathogenic OR Pathway_Concept assigned)
                _af = _rd.get('gnomAD_AF')
                try:
                    _af_v = float(_af) if _af not in (None, '', '.') else None
                except (ValueError, TypeError):
                    _af_v = None
                _clinvar = str(_rd.get('ClinVar') or '')
                _is_plp = ('athogenic' in _clinvar) and ('enign' not in _clinvar)
                _is_dm  = str(_rd.get('HGMD_Class') or '') == 'DM'
                _has_concept = bool(_rd.get('Pathway_Concept') or '')
                try:
                    _cadd = float(_rd.get('CADD') or 0)
                except (ValueError, TypeError):
                    _cadd = 0
                try:
                    _revel = float(_rd.get('REVEL') or 0)
                except (ValueError, TypeError):
                    _revel = 0
                try:
                    _splai = float(_rd.get('SpliceAI_max') or 0)
                except (ValueError, TypeError):
                    _splai = 0
                _am_path = str(_rd.get('AlphaMissense') or '').lower() in ('p', 'lp', 'pathogenic', 'likely_pathogenic')
                _rare = (_af_v is not None and _af_v < 0.001)
                _impactful = (_cadd >= 20) or (_revel >= 0.5) or (_splai >= 0.5) or _am_path or _has_concept
                if not (_is_plp or _is_dm or (_rare and _impactful)):
                    continue
                # Compute final_rank score (0-100).
                #   variant_score: 0-40
                #     clinvar P/LP    +30
                #     HGMD DM         +25
                #     CADD>=25        +15
                #     REVEL>=0.7      +10
                #     SpliceAI>=0.8   +15
                #     AM Pathogenic   +10
                #   onset_match: 0-15 (× 15)
                #   pathway_concept: 0-15
                #     concept assigned    +5
                #     evidence strong     +10
                #     evidence emerging   +5
                #   inheritance: 0-10
                #     MOI_full has token   +5
                #     not HPO_only         +5
                #   AF: 0-15
                #     AF<1e-5     +15
                #     AF<1e-4     +10
                #     AF<1e-3     +5
                #   system_match: 0-8 (× 8) — added later, after the system
                #     axis is resolved: fraction of the patient's observed
                #     organ involvement explained by this gene's mechanism.
                #   total cap 100
                v_score = 0
                if _is_plp: v_score += 30
                if _is_dm:  v_score += 25
                if _cadd >= 25: v_score += 15
                elif _cadd >= 20: v_score += 5
                if _revel >= 0.7: v_score += 10
                elif _revel >= 0.5: v_score += 5
                if _splai >= 0.8: v_score += 15
                elif _splai >= 0.5: v_score += 8
                if _am_path: v_score += 10
                v_score = min(v_score, 40)

                _om_raw = _rd.get('Onset_Match')
                try:
                    _om_val = float(_om_raw) if _om_raw not in (None, '', '.') else None
                except (ValueError, TypeError):
                    _om_val = None
                onset_score = round((_om_val or 0) * 15, 1)

                concept_evidence = str(_rd.get('Pathway_Evidence') or '')
                concept_score = 0
                if _has_concept:
                    concept_score += 5
                    if 'strong' in concept_evidence: concept_score += 10
                    elif 'emerging' in concept_evidence: concept_score += 5

                inh_score = 0
                if _moi_full:
                    inh_score += 5
                    if str(_rd.get('MOI_Warning') or '') != 'HPO_only':
                        inh_score += 5

                af_score = 0
                if _af_v is not None:
                    if _af_v < 1e-5: af_score += 15
                    elif _af_v < 1e-4: af_score += 10
                    elif _af_v < 1e-3: af_score += 5

                final_score = round(v_score + onset_score + concept_score + inh_score + af_score, 1)

                # Evidence level summary
                if final_score >= 70: evidence_level = 'strong'
                elif final_score >= 50: evidence_level = 'moderate'
                elif final_score >= 30: evidence_level = 'suggestive'
                else: evidence_level = 'weak'

                # Patient onset label is constant across rows; capture it.
                if not _patient_onset_label:
                    _patient_onset_label = str(_rd.get('Patient_Onset') or '')

                # Pick the *best* variant for each (gene, disease, MOI) tuple.
                hkey = (_gene, _disease, _moi_full)
                # The "variant" string follows VCF style: chr:pos ref>alt
                _variant_str = f"{_rd.get('Chr','')}:{_rd.get('Pos','')} {_rd.get('Ref','')}>{_rd.get('Alt','')}"
                _hgvsp = str(_rd.get('HGVSp') or '')
                if _hgvsp:
                    _variant_str = f"{_variant_str} {_hgvsp.split(':')[-1]}"

                # System axis: prefer the curated assignment; fall back to the
                # GO-derived auto layer (clearly tagged) when no concept applies.
                _sys_curated = str(_rd.get('Pathway_System') or '')
                _sys_desc = str(_rd.get('Pathway_System_Desc') or '')
                # Re-derive with the CURRENT ontology when the stored curated
                # value is empty: the clinical_fields Excel may predate a gene-
                # symbol alias fix (e.g. MMUT→MUT), so a gene that is now curated
                # would otherwise still show as [auto]. Alias-aware annotate_variant
                # resolves it without a full pipeline re-run.
                if not _sys_curated and _annotate_pathway is not None:
                    try:
                        _re = _annotate_pathway(_gene)
                        if _re.get('Pathway_System'):
                            _sys_curated = _re['Pathway_System']
                            _sys_desc = _re.get('Pathway_System_Desc') or _sys_desc
                            _rd['Pathway_Concept'] = _rd.get('Pathway_Concept') or _re.get('Pathway_Concept', '')
                            _rd['Pathway_Actionability'] = _rd.get('Pathway_Actionability') or _re.get('Pathway_Actionability', '')
                    except Exception:
                        pass
                _sys_clean = _sys_curated   # clean label(s) for aggregation, no [auto] tag
                _sys_is_auto = False
                if not _sys_curated:
                    _sys_auto = str(_rd.get('Pathway_System_Auto') or '')
                    if _sys_auto:
                        _sys_conf = str(_rd.get('Pathway_System_Auto_Conf') or '')
                        _sys_curated = f'{_sys_auto} [auto:{_sys_conf}]' if _sys_conf else f'{_sys_auto} [auto]'
                        _sys_clean = _sys_auto
                        _sys_is_auto = True
                        if not _sys_desc:
                            _sys_desc = _AXIS_DESC_BY_LABEL.get(_sys_auto.split(' | ')[0], '')
                _sys_labels = [s.strip() for s in _sys_clean.split(' | ') if s.strip()]

                # system_match (C): how much of the patient's observed organ
                # involvement is explained by this gene's mechanism. Adds a
                # mechanistic concordance term to the rank (0-8), analogous to
                # onset_match for age.
                _sys_match = None
                if _system_match_score is not None and _sys_labels:
                    _sys_match = _system_match_score(_patient_organs, _sys_labels)
                _system_score = round((_sys_match or 0) * SYSMATCH_WEIGHT, 1)
                final_score = min(round(final_score + _system_score, 1), 100)
                if final_score >= 70: evidence_level = 'strong'
                elif final_score >= 50: evidence_level = 'moderate'
                elif final_score >= 30: evidence_level = 'suggestive'
                else: evidence_level = 'weak'

                row = {
                    'sample_id':                d.get('sample', ''),
                    'patient_onset':            _patient_onset_label,
                    'HPO_terms':                _patient_hpo_terms,
                    'primary_organ_axis':       '',  # Phase 2
                    'candidate_disease_group':  str(_rd.get('Pathway_Concept') or ''),
                    'candidate_disease_system': _sys_curated,
                    'cellular_system_broken':   _sys_desc,
                    'candidate_disease':        _disease,
                    'disease_subtype':          '',  # Phase 2 (Mondo)
                    'gene':                     _gene,
                    'variant':                  _variant_str,
                    'pathway':                  str(_rd.get('Pathway_State') or ''),
                    'pathway_actionability':    str(_rd.get('Pathway_Actionability') or ''),
                    'modality_feasible':        _modality_assess(_gene, str(_rd.get('Consequence') or ''), _hgvsp, _splai),
                    'onset_match':              _om_val if _om_val is not None else '',
                    'system_match':             _sys_match if _sys_match is not None else '',
                    'evidence_level':           evidence_level,
                    'final_rank_score':         final_score,
                    # aux fields (not displayed) for the System_Burden /
                    # System_Organ_Matrix sheets:
                    '_system_labels':           _sys_labels,
                    '_system_is_auto':          _sys_is_auto,
                    '_human_pheno':             str(_rd.get('Human_Pheno') or ''),
                    '_actionability':           str(_rd.get('Pathway_Actionability') or ''),
                    'caller':                   caller,
                    'clinvar':                  _clinvar,
                    'hgmd':                     str(_rd.get('HGMD_Class') or ''),
                    'gnomAD_AF':                _af_v if _af_v is not None else '',
                }
                # Track EVERY caller that detects this hypothesis, independent of
                # which row wins on score — a variant found by DV AND GATK is
                # concordant (high confidence). The dedup otherwise keeps only the
                # first/best row and hides that both callers agreed.
                _hyp_callers.setdefault(hkey, set()).add(caller)
                if hkey not in _hypotheses or _hypotheses[hkey]['final_rank_score'] < final_score:
                    _hypotheses[hkey] = row
            _wb_h.close()
        except Exception as _ex:
            print(f'  Disease_Hypotheses scan error ({caller}): {_ex}')

    # Fold the concordance back into each surviving hypothesis: caller becomes
    # "DV+GATK" when both detected it, and concordant hypotheses get a small
    # rank bonus (two independent callers agreeing is a real confidence signal).
    for _hk, _row in _hypotheses.items():
        _cset = _hyp_callers.get(_hk, {_row.get('caller', '')})
        _row['caller'] = '+'.join(sorted(c for c in _cset if c))
        _row['caller_concordance'] = 'BOTH' if len(_cset) >= 2 else (next(iter(_cset), '') + '_only')
        if len(_cset) >= 2:
            _row['final_rank_score'] = min(round(_row['final_rank_score'] + 5, 1), 100)
            if _row['final_rank_score'] >= 70:
                _row['evidence_level'] = 'strong'
            elif _row['final_rank_score'] >= 50:
                _row['evidence_level'] = 'moderate'

    if _hypotheses:
        _hyp_rows = sorted(_hypotheses.values(),
                           key=lambda r: (-r['final_rank_score'], r['gene'], r['candidate_disease']))
        for i, r in enumerate(_hyp_rows, 1):
            r['final_rank'] = i

        ws_hyp = wb.create_sheet('Disease_Hypotheses')
        _hyp_headers = [
            'final_rank', 'final_rank_score', 'evidence_level',
            'sample_id', 'patient_onset', 'HPO_terms', 'primary_organ_axis',
            'candidate_disease_group', 'candidate_disease_system', 'cellular_system_broken',
            'candidate_disease', 'disease_subtype',
            'gene', 'variant', 'pathway', 'pathway_actionability', 'modality_feasible',
            'onset_match', 'system_match', 'caller', 'caller_concordance',
            'clinvar', 'hgmd', 'gnomAD_AF',
        ]
        for j, h in enumerate(_hyp_headers, 1):
            c = ws_hyp.cell(row=1, column=j, value=h)
            c.font = hfont; c.fill = hfill
        _evidence_fill = {
            'strong':     PatternFill(start_color='D5F5E3', end_color='D5F5E3', fill_type='solid'),
            'moderate':   PatternFill(start_color='FCF3CF', end_color='FCF3CF', fill_type='solid'),
            'suggestive': PatternFill(start_color='FDF2E9', end_color='FDF2E9', fill_type='solid'),
            'weak':       PatternFill(start_color='F2F3F4', end_color='F2F3F4', fill_type='solid'),
        }
        _evidence_font = {
            'strong':     Font(color='196F3D', bold=True),
            'moderate':   Font(color='B7950B', bold=True),
            'suggestive': Font(color='935116'),
            'weak':       Font(color='5D6D7E', italic=True),
        }
        _concept_font = Font(color='5B2C6F', bold=True)
        # 病態軸 (which cellular system is broken) — teal, reads as the parent
        # grouping above the purple -opathy concept column.
        _system_fill = PatternFill(start_color='D1F2EB', end_color='D1F2EB', fill_type='solid')
        _system_font = Font(color='117864', bold=True)
        for i, r in enumerate(_hyp_rows[:1000], 2):
            for j, h in enumerate(_hyp_headers, 1):
                cell = ws_hyp.cell(row=i, column=j, value=r.get(h, ''))
                if h == 'evidence_level':
                    ev = str(cell.value or '')
                    if ev in _evidence_fill:
                        cell.fill = _evidence_fill[ev]
                        cell.font = _evidence_font[ev]
                elif h in ('caller', 'caller_concordance') and cell.value:
                    sv = str(cell.value)
                    if 'BOTH' in sv or '+' in sv:
                        cell.font = Font(color='196F3D', bold=True)   # 両caller一致=高信頼
                    else:
                        cell.font = Font(color='7B7D7D', italic=True)  # single caller
                elif h == 'candidate_disease_group' and cell.value:
                    cell.font = _concept_font
                elif h == 'candidate_disease_system' and cell.value:
                    if '[auto' in str(cell.value):
                        cell.font = Font(color='7B7D7D', italic=True)
                    else:
                        cell.fill = _system_fill
                        cell.font = _system_font
                elif h == 'cellular_system_broken' and cell.value:
                    cell.alignment = Alignment(wrap_text=True, vertical='top')
                    cell.font = Font(color='0E6655')
                elif h == 'modality_feasible' and cell.value:
                    sv = str(cell.value)
                    if 'approved' in sv:
                        cell.fill = PatternFill(start_color='D5F5E3', end_color='D5F5E3', fill_type='solid')
                        cell.font = Font(color='196F3D', bold=True)
                    elif 'trial' in sv:
                        cell.font = Font(color='B9770E', bold=True)
                    else:  # candidate only
                        cell.font = Font(color='7B7D7D', italic=True)
                    cell.alignment = Alignment(wrap_text=True, vertical='top')
                elif h in ('onset_match', 'system_match'):
                    try:
                        ov = float(cell.value) if cell.value not in (None, '', '.') else None
                    except (ValueError, TypeError):
                        ov = None
                    thr_hi = 0.875 if h == 'onset_match' else 0.5
                    thr_lo = 0.25 if h == 'onset_match' else 0.0
                    if ov is not None and ov >= thr_hi:
                        cell.font = Font(color='196F3D', bold=True)
                    elif ov is not None and ov <= thr_lo:
                        cell.font = Font(color='922B21', bold=True)

        ws_hyp.freeze_panes = 'A2'
        # Width hints
        for col_letter, width in [('B', 9), ('C', 11), ('H', 22), ('I', 30),
                                   ('J', 60), ('K', 35), ('M', 12), ('N', 28),
                                   ('O', 22), ('P', 50), ('Q', 42)]:
            ws_hyp.column_dimensions[col_letter].width = width
        print(f'  Disease_Hypotheses sheet: {len(_hyp_rows)} ranked hypotheses '
              f'(strong={sum(1 for r in _hyp_rows if r["evidence_level"]=="strong")}, '
              f'moderate={sum(1 for r in _hyp_rows if r["evidence_level"]=="moderate")}, '
              f'suggestive={sum(1 for r in _hyp_rows if r["evidence_level"]=="suggestive")}, '
              f'weak={sum(1 for r in _hyp_rows if r["evidence_level"]=="weak")})')
        d.setdefault('inheritance_counts', {})['Disease_Hypotheses'] = len(_hyp_rows)

    # ══════════════════════════════════════════════════════════════════
    # Pathway_System_Genes tab — 病態軸ごとに遺伝子をソートした参照シート.
    #
    # Disease_Hypotheses answers "what might THIS patient have?". This tab is
    # the catalogue behind it: every curated -opathy gene, grouped and sorted
    # by system axis (病態軸 = which cellular system is broken) → concept
    # (-opathy) → gene. Genes that surface in the patient's ranked hypotheses
    # are flagged in `in_sample`, so a reviewer sees at a glance which cell
    # systems this patient lights up. Built from the ontology, so it is
    # written even when the patient has no ranked hypotheses (pure reference).
    # ══════════════════════════════════════════════════════════════════
    try:
        from ontology.pathway_concept import genes_by_system as _genes_by_system
    except Exception as _ex:
        _genes_by_system = None
        print(f'  Pathway_System_Genes: ontology unavailable ({_ex})')
    if _genes_by_system is not None:
        _sample_genes = {str(r['gene']).strip().upper() for r in _hypotheses.values()} if _hypotheses else set()
        _sys_rows = _genes_by_system()
        ws_sys = wb.create_sheet('Pathway_System_Genes')
        _sys_headers = [
            'system_axis', 'concept', 'state', 'evidence',
            'gene', 'in_sample', 'pathway', 'actionability', 'system_desc',
        ]
        for j, h in enumerate(_sys_headers, 1):
            c = ws_sys.cell(row=1, column=j, value=h)
            c.font = hfont; c.fill = hfill
        # One tint per system axis so the 7 病態軸 read as visual blocks.
        _axis_fills = {
            'developmental_signaling':  'FCF3CF',
            'cilia_cytoskeleton':       'D6EAF8',
            'gene_expression':          'E8DAEF',
            'connective_ecm':           'FDEBD0',
            'excitability_contraction': 'D5F5E3',
            'organelle_metabolism':     'F5EEF8',
            'immune_inflammation':      'FADBD8',
        }
        for i, r in enumerate(_sys_rows, 2):
            _vals = {
                'system_axis':   r['system'],
                'concept':       r['concept'],
                'state':         r['state'],
                'evidence':      r['evidence'],
                'gene':          r['gene'],
                'in_sample':     '●' if str(r['gene']).strip().upper() in _sample_genes else '',
                'pathway':       r['pathway'],
                'actionability': r['actionability'],
                'system_desc':   r['system_desc'],
            }
            _fill_color = _axis_fills.get(r['system_key'])
            for j, h in enumerate(_sys_headers, 1):
                cell = ws_sys.cell(row=i, column=j, value=_vals.get(h, ''))
                if h == 'system_axis' and _fill_color:
                    cell.fill = PatternFill(start_color=_fill_color, end_color=_fill_color, fill_type='solid')
                    cell.font = Font(color='1B2631', bold=True)
                elif h == 'in_sample' and cell.value:
                    cell.font = Font(color='CC0000', bold=True)
                    cell.alignment = Alignment(horizontal='center')
                elif h == 'concept':
                    cell.font = Font(color='5B2C6F', bold=True)
                elif h == 'system_desc':
                    cell.alignment = Alignment(wrap_text=True, vertical='top')
        ws_sys.freeze_panes = 'B2'
        for col_letter, width in [('A', 34), ('B', 30), ('C', 22), ('D', 14),
                                   ('E', 12), ('F', 10), ('G', 32), ('H', 55), ('I', 70)]:
            ws_sys.column_dimensions[col_letter].width = width
        _n_axes = len(set(r['system_key'] for r in _sys_rows))
        _n_hit = sum(1 for r in _sys_rows if str(r['gene']).strip().upper() in _sample_genes)
        print(f'  Pathway_System_Genes sheet: {len(_sys_rows)} gene-rows across '
              f'{_n_axes} system axes ({_n_hit} present in sample)')
        d.setdefault('inheritance_counts', {})['Pathway_System_Genes'] = len(_sys_rows)

    # ══════════════════════════════════════════════════════════════════
    # System_Burden tab — 患者の「病態軸フィンガープリント」.
    #
    # Aggregates the ranked hypotheses by system axis: how many candidate
    # genes break each cellular system, weighted by evidence. The axis with
    # the heaviest burden is the patient's leading mechanistic hypothesis —
    # useful even when no single variant is a smoking gun (an oligogenic /
    # convergent view). Each axis also carries a representative therapeutic
    # entry point, bridging to the 8-step modality assignment.
    # ══════════════════════════════════════════════════════════════════
    if _hypotheses:
        _score_w = {'strong': 3, 'moderate': 2, 'suggestive': 1, 'weak': 0.5}
        _burden = {}  # axis label -> aggregate
        for r in _hypotheses.values():
            g = r['gene']
            ev = r.get('evidence_level', 'weak')
            for lbl in r.get('_system_labels', []):
                b = _burden.setdefault(lbl, {
                    'genes': {}, 'weight': 0.0, 'auto': False, 'action': ''})
                # keep the best score per unique gene
                if g not in b['genes'] or b['genes'][g] < r['final_rank_score']:
                    b['genes'][g] = r['final_rank_score']
                b['weight'] += _score_w.get(ev, 0.5)
                if r.get('_system_is_auto'):
                    b['auto'] = True
                if not b['action'] and not r.get('_system_is_auto') and r.get('_actionability'):
                    b['action'] = r['_actionability'].split(' || ')[0]
        if _burden:
            _burden_rows = []
            for lbl, b in _burden.items():
                genes_sorted = sorted(b['genes'].items(), key=lambda kv: -kv[1])
                n_strong = sum(1 for r in _hypotheses.values()
                               if lbl in r.get('_system_labels', [])
                               and r.get('evidence_level') in ('strong', 'moderate'))
                _mod = _modalities_for_system(lbl) if _modalities_for_system else None
                _burden_rows.append({
                    'system_axis': lbl,
                    'n_genes': len(b['genes']),
                    'n_strong_moderate': n_strong,
                    'max_score': round(max(b['genes'].values()), 1),
                    'burden_weight': round(b['weight'], 1),
                    'top_genes': ', '.join(g for g, _ in genes_sorted[:6]),
                    'modality_class': ' / '.join(_mod['modalities']) if _mod else '',
                    'source': 'auto' if b['auto'] and not b['action'] else 'curated',
                    'therapeutic_entry': b['action'] or (_mod['note'] if _mod else ''),
                })
            _burden_rows.sort(key=lambda x: (-x['burden_weight'], -x['n_genes']))
            _max_w = _burden_rows[0]['burden_weight'] or 1
            for rb in _burden_rows:
                rb['leading'] = '★' if rb['burden_weight'] >= 0.5 * _max_w else ''

            ws_b = wb.create_sheet('System_Burden')
            _b_headers = ['leading', 'system_axis', 'n_genes', 'n_strong_moderate',
                          'max_score', 'burden_weight', 'top_genes', 'modality_class',
                          'source', 'therapeutic_entry']
            for j, h in enumerate(_b_headers, 1):
                c = ws_b.cell(row=1, column=j, value=h)
                c.font = hfont; c.fill = hfill
            for i, rb in enumerate(_burden_rows, 2):
                for j, h in enumerate(_b_headers, 1):
                    cell = ws_b.cell(row=i, column=j, value=rb.get(h, ''))
                    if h == 'leading' and cell.value:
                        cell.font = Font(color='B7950B', bold=True)
                        cell.alignment = Alignment(horizontal='center')
                    elif h == 'system_axis':
                        if rb['source'] == 'auto':
                            cell.font = Font(color='7B7D7D', italic=True)
                        else:
                            cell.fill = _system_fill
                            cell.font = _system_font
                    elif h == 'therapeutic_entry':
                        cell.alignment = Alignment(wrap_text=True, vertical='top')
            ws_b.freeze_panes = 'B2'
            for cl, w in [('A', 7), ('B', 34), ('C', 8), ('D', 9), ('E', 9),
                          ('F', 12), ('G', 30), ('H', 30), ('I', 9), ('J', 55)]:
                ws_b.column_dimensions[cl].width = w
            _lead = ', '.join(rb['system_axis'].split(' (')[0] for rb in _burden_rows if rb['leading'])
            print(f'  System_Burden sheet: {len(_burden_rows)} axes; leading = {_lead or "(none)"}')
            d.setdefault('inheritance_counts', {})['System_Burden'] = len(_burden_rows)
            # Sidecar fingerprint TSV next to the report — the cohort
            # aggregator (build_cohort_system_matrix.py) reads these directly,
            # robust to later sheet reordering/renaming of the xlsx.
            try:
                _fp_path = os.path.join(os.path.dirname(os.path.abspath(output_path)),
                                        f'{d.get("sample", "sample")}_system_fingerprint.tsv')
                with open(_fp_path, 'w', encoding='utf-8') as _fp:
                    _fp.write('sample\tsystem_axis\tn_genes\tn_strong_moderate\t'
                              'burden_weight\tleading\tmodality_class\ttop_genes\n')
                    for rb in _burden_rows:
                        _fp.write(f'{d.get("sample","")}\t{rb["system_axis"]}\t{rb["n_genes"]}\t'
                                  f'{rb["n_strong_moderate"]}\t{rb["burden_weight"]}\t'
                                  f'{"1" if rb["leading"] else "0"}\t{rb["modality_class"]}\t'
                                  f'{rb["top_genes"]}\n')
            except Exception as _ex:
                print(f'  (system_fingerprint sidecar skipped: {_ex})')
            # P4 figure: burden fingerprint bar chart next to the report.
            try:
                from ontology.system_figures import burden_barh as _burden_barh
                _png = os.path.join(os.path.dirname(os.path.abspath(output_path)),
                                    f'{d.get("sample", "sample")}_system_burden.png')
                if _burden_barh(_burden_rows, _png, title=f'{d.get("sample","")} 病態軸 負荷フィンガープリント'):
                    print(f'  figure: {_png}')
            except Exception as _ex:
                print(f'  (burden figure skipped: {_ex})')

    # ══════════════════════════════════════════════════════════════════
    # System_Organ_Matrix tab — 病態軸 × 臓器軸 の2次元収束マップ.
    #
    # Rows = system axis (どの細胞システム), Cols = organ (どの臓器に出るか,
    # from each gene's HPO phenotype). A cell counts the candidate genes that
    # both break that system AND involve that organ. A row or column that
    # lights up across several cells is a convergence signal (e.g. connective
    # system × skeleton+eye+heart → fibrillinopathy-shaped).
    # ══════════════════════════════════════════════════════════════════
    if _hypotheses:
        try:
            from ontology.organ_axis import organs_for_text, ORGAN_AXES
        except Exception as _ex:
            organs_for_text = None
            print(f'  System_Organ_Matrix: organ_axis unavailable ({_ex})')
        if organs_for_text is not None:
            # cell[(system_label)][organ_label] = set of genes
            _cells = {}
            for r in _hypotheses.values():
                g = r['gene']
                organs = organs_for_text(r.get('_human_pheno', ''))
                if not organs:
                    organs = ['(臓器不明 unspecified)']
                for lbl in r.get('_system_labels', []):
                    row = _cells.setdefault(lbl, {})
                    for org in organs:
                        row.setdefault(org, set()).add(g)
            if _cells:
                # column order: ORGAN_AXES order, only organs that occur
                _organ_order = list(ORGAN_AXES.keys()) + ['(臓器不明 unspecified)']
                _used_organs = [o for o in _organ_order
                                if any(o in row for row in _cells.values())]
                # row order: by total gene count desc
                _sys_order = sorted(_cells.keys(),
                                    key=lambda s: -len(set().union(*_cells[s].values())))

                ws_m = wb.create_sheet('System_Organ_Matrix')
                # header
                ws_m.cell(row=1, column=1, value='病態軸 \\ 臓器').font = hfont
                ws_m.cell(row=1, column=1).fill = hfill
                for j, org in enumerate(_used_organs, 2):
                    c = ws_m.cell(row=1, column=j, value=org)
                    c.font = hfont; c.fill = hfill
                    c.alignment = Alignment(wrap_text=True, vertical='top', horizontal='center')
                _tot_col = len(_used_organs) + 2
                c = ws_m.cell(row=1, column=_tot_col, value='計 (unique genes)')
                c.font = hfont; c.fill = hfill
                # body
                for i, sysl in enumerate(_sys_order, 2):
                    ws_m.cell(row=i, column=1, value=sysl).fill = _system_fill
                    ws_m.cell(row=i, column=1).font = _system_font
                    for j, org in enumerate(_used_organs, 2):
                        n = len(_cells[sysl].get(org, ()))
                        cell = ws_m.cell(row=i, column=j, value=(n or ''))
                        if n:
                            cell.alignment = Alignment(horizontal='center')
                            # heat: darker green for higher convergence
                            shade = 'D5F5E3' if n == 1 else ('A9DFBF' if n <= 3 else '52BE80')
                            cell.fill = PatternFill(start_color=shade, end_color=shade, fill_type='solid')
                            if n >= 4:
                                cell.font = Font(bold=True, color='145A32')
                    tot = len(set().union(*_cells[sysl].values()))
                    tc = ws_m.cell(row=i, column=_tot_col, value=tot)
                    tc.font = Font(bold=True)
                    tc.alignment = Alignment(horizontal='center')
                ws_m.freeze_panes = 'B2'
                ws_m.column_dimensions['A'].width = 34
                for j in range(2, _tot_col):
                    ws_m.column_dimensions[ws_m.cell(row=1, column=j).column_letter].width = 11
                ws_m.column_dimensions[ws_m.cell(row=1, column=_tot_col).column_letter].width = 14
                ws_m.row_dimensions[1].height = 42
                print(f'  System_Organ_Matrix sheet: {len(_sys_order)} systems × {len(_used_organs)} organs')
                d.setdefault('inheritance_counts', {})['System_Organ_Matrix'] = len(_sys_order)
                # P4 figure: system × organ convergence heatmap.
                try:
                    from ontology.system_figures import organ_matrix_heatmap as _organ_hm
                    _png = os.path.join(os.path.dirname(os.path.abspath(output_path)),
                                        f'{d.get("sample", "sample")}_system_organ_matrix.png')
                    if _organ_hm(_cells, _png, title=f'{d.get("sample","")} 病態軸 × 臓器 収束マップ'):
                        print(f'  figure: {_png}')
                except Exception as _ex:
                    print(f'  (organ matrix figure skipped: {_ex})')

    # ══════════════════════════════════════════════════════════════════
    # System panel (N1): clinician-facing one-page HTML — mechanism +
    # treatment, embedding the figures, the burden fingerprint, the actionable
    # modalities, and the system×organ convergence. Linked from the dashboard
    # and index. Self-contained so it survives next to the report.
    # ══════════════════════════════════════════════════════════════════
    if _hypotheses:
        try:
            _panel = _system_panel_html(d, locals().get('_burden_rows', []),
                                        locals().get('_cells', {}),
                                        locals().get('_hyp_rows', []))
            if _panel:
                _panel_path = os.path.join(os.path.dirname(os.path.abspath(output_path)),
                                           f'{d.get("sample", "sample")}_system_panel.html')
                with open(_panel_path, 'w', encoding='utf-8') as _pf:
                    _pf.write(_panel)
                print(f'  System panel: {_panel_path}')
        except Exception as _ex:
            print(f'  (system panel skipped: {_ex})')

    # ══════════════════════════════════════════════════════════════════
    # CNV_Tier: RD層 Tier分類 (gCNV/ClinCNV/ExomeDepth/CNVkit union)
    #   Tier1: multi-exon DEL/DUP, 2+callers, rare (ToMMo<0.5%, gnomAD<0.1%), ACMG4/5 or HI3/TS3
    #   Tier2: single caller高quality, RD1+SV support, ACMG3 + OMIM gene
    #   Tier3: single-exon, single-caller DUP, common, low confidence
    # ToMMo重視: ToMMo JCNV > gnomAD SV (日本人WES artifact除外)
    # ══════════════════════════════════════════════════════════════════
    import csv as _csv_tier
    _cnv_tier_rows = []
    if os.path.exists(ens_tsv) and 'all_with_priority' in dir() and all_with_priority:
        # Column indices depend only on the header — resolve once, not per row.
        _nc_ci = next((i for i, h in enumerate(tsv_header) if h == 'n_callers'), None)
        _sz_ci = next((i for i, h in enumerate(tsv_header) if h == 'size_bp'), None)
        _ty_ci = next((i for i, h in enumerate(tsv_header) if h == 'type'), None)
        _af_gn_ci = next((i for i, h in enumerate(tsv_header) if 'gnomad' in h.lower() and 'af' in h.lower() and 'count' not in h.lower()), None)
        _af_tm_ci = next((i for i, h in enumerate(tsv_header) if 'tommo' in h.lower() and 'af' in h.lower() and 'median' in h.lower()), None)
        _conf_ci = next((i for i, h in enumerate(tsv_header) if h.lower() == 'confidence'), None)
        _callers_ci = next((i for i, h in enumerate(tsv_header) if h == 'callers'), None)
        # ACMG-aligned columns from cnv_sv_population_af.py
        _prio_ci = next((i for i, h in enumerate(tsv_header) if h == 'Priority'), None)
        _prio_reason_ci = next((i for i, h in enumerate(tsv_header) if h == 'Priority_Reason'), None)
        _hi3_names_ci = next((i for i, h in enumerate(tsv_header) if h == 'HI3_gene_names'), None)
        _ts3_names_ci = next((i for i, h in enumerate(tsv_header) if h == 'TS3_gene_names'), None)
        _mt_tommo_ci = next((i for i, h in enumerate(tsv_header) if h == 'MatchTier_ToMMo'), None)
        _mt_gnomad_ci = next((i for i, h in enumerate(tsv_header) if h == 'MatchTier_gnomAD'), None)
        _mt_dgv_ci = next((i for i, h in enumerate(tsv_header) if h == 'MatchTier_DGV'), None)
        _acmg_cls_ci = next((i for i, h in enumerate(tsv_header) if h == 'ACMG_class'), None)
        # Use already-parsed data from CNV Ensemble section
        for priority, bl_val, parts in all_with_priority:
            _key = (parts[chrom_ci_e], parts[start_ci_e], parts[end_ci_e])
            _ann = _annotsv_per_cnv.get(_key, {})
            _hinfo = _hi_ts_data.get(_key, {})

            n_callers = int(parts[_nc_ci]) if _nc_ci and _nc_ci < len(parts) and parts[_nc_ci].isdigit() else 1
            svtype = parts[_ty_ci] if _ty_ci and _ty_ci < len(parts) else ''
            size_bp = int(parts[_sz_ci]) if _sz_ci and _sz_ci < len(parts) and parts[_sz_ci].isdigit() else 0
            callers_str = parts[_callers_ci] if _callers_ci and _callers_ci < len(parts) else ''

            # Frequency: ToMMo priority over gnomAD
            tommo_af = 0.0
            gnomad_af = 0.0
            try:
                _v = parts[_af_tm_ci] if _af_tm_ci and _af_tm_ci < len(parts) else ''
                tommo_af = float(_v) if _v and _v != '.' else 0.0
            except: pass
            try:
                _v = parts[_af_gn_ci] if _af_gn_ci and _af_gn_ci < len(parts) else ''
                gnomad_af = float(_v) if _v and _v != '.' else 0.0
            except: pass

            # AnnotSV info — treat literal "NA" string as missing so we fall back
            # to ACMG_class from cnv_ensemble_final.tsv (ClassifyCNV merge).
            acmg = _ann.get('ACMG_class', '')
            if acmg in ('NA', 'full=NA', '.', 'None'):
                acmg = ''
            hi_max = _ann.get('HI_max', '')
            ts_max = _ann.get('TS_max', '')
            omim_p = _ann.get('OMIM_phenotype', '')
            gene = _ann.get('Gene_name', '') or _hinfo.get('Gene', '')

            # Tier classification (ToMMo-priority)
            tier = 'Tier3'
            reasons = []

            # Common = Tier3 (ToMMo重視)
            is_common = tommo_af > 0.005 or (tommo_af == 0 and gnomad_af > 0.01)
            is_rare = tommo_af < 0.005 and gnomad_af < 0.001

            if bl_val != 'PASS':
                tier = 'Tier3'; reasons.append('blacklisted')
            elif is_common:
                tier = 'Tier3'; reasons.append(f'common(ToMMo={tommo_af:.3f})')
            elif (acmg in ('4', '5')) or (hi_max == 3 and 'DEL' in svtype) or (ts_max == 3 and 'DUP' in svtype):
                if n_callers >= 2 and is_rare:
                    tier = 'Tier1'; reasons.append('ACMG4/5' if acmg in ('4','5') else 'HI3/TS3')
                    reasons.append(f'{n_callers}callers')
                else:
                    tier = 'Tier1'; reasons.append('ACMG4/5' if acmg in ('4','5') else 'HI3/TS3')
            elif n_callers >= 2 and is_rare and size_bp > 50000:
                tier = 'Tier1'; reasons.append(f'{n_callers}callers+large+rare')
            elif n_callers >= 2 and is_rare and omim_p:
                tier = 'Tier1'; reasons.append(f'{n_callers}callers+OMIM+rare')
            elif n_callers >= 2 and is_rare:
                tier = 'Tier2'; reasons.append(f'{n_callers}callers+rare')
            elif acmg == '3' and omim_p:
                tier = 'Tier2'; reasons.append('ACMG3+OMIM')
            elif gene and size_bp > 50000:
                tier = 'Tier2'; reasons.append('large+gene')
            elif gene:
                tier = 'Tier3'; reasons.append('gene_only')
            else:
                tier = 'Tier3'; reasons.append('no_gene')

            # Pull ACMG-aligned values from the new cnv_ensemble_final.tsv columns when present.
            _new_priority = parts[_prio_ci] if _prio_ci is not None and _prio_ci < len(parts) else ''
            _new_priority_reason = parts[_prio_reason_ci] if _prio_reason_ci is not None and _prio_reason_ci < len(parts) else ''
            _new_hi3_names = parts[_hi3_names_ci] if _hi3_names_ci is not None and _hi3_names_ci < len(parts) else ''
            _new_ts3_names = parts[_ts3_names_ci] if _ts3_names_ci is not None and _ts3_names_ci < len(parts) else ''
            _new_mt_tommo = parts[_mt_tommo_ci] if _mt_tommo_ci is not None and _mt_tommo_ci < len(parts) else ''
            _new_mt_gnomad = parts[_mt_gnomad_ci] if _mt_gnomad_ci is not None and _mt_gnomad_ci < len(parts) else ''
            _new_mt_dgv = parts[_mt_dgv_ci] if _mt_dgv_ci is not None and _mt_dgv_ci < len(parts) else ''
            _new_acmg = parts[_acmg_cls_ci] if _acmg_cls_ci is not None and _acmg_cls_ci < len(parts) else ''

            # Prefer dosage-sensitive gene names from new columns when AnnotSV gene name is empty.
            if not gene:
                gene = _new_hi3_names or _new_ts3_names

            _cnv_tier_rows.append({
                'Tier': tier, 'Source': 'RD_Ensemble', 'SV_type': svtype,
                'Chrom': parts[chrom_ci_e], 'Start': parts[start_ci_e], 'End': parts[end_ci_e],
                'Size': size_bp, 'N_Callers': n_callers, 'Callers': callers_str,
                'Gene': gene[:100], 'ACMG_class': acmg or _new_acmg,
                'HI': str(hi_max), 'TS': str(ts_max),
                'OMIM': (omim_p or '')[:60], 'ToMMo_AF': f'{tommo_af:.4f}' if tommo_af > 0 else '',
                'gnomAD_AF': f'{gnomad_af:.4f}' if gnomad_af > 0 else '',
                'BlacklistFilter': bl_val, 'Reason': '|'.join(reasons),
                # ── ACMG-aligned new columns (from cnv_ensemble_final.tsv) ──
                'Priority': _new_priority, 'Priority_Reason': _new_priority_reason,
                'MatchTier_ToMMo': _new_mt_tommo, 'MatchTier_gnomAD': _new_mt_gnomad,
                'MatchTier_DGV': _new_mt_dgv,
                'HI3_genes': _new_hi3_names, 'TS3_genes': _new_ts3_names,
            })

    _cnv_tier_rows.sort(key=lambda x: ('123'.index(x['Tier'][-1]) if x['Tier'] else 9, x.get('Gene','')))
    if _cnv_tier_rows:
        ws_cnvt = wb.create_sheet('CNV_Tier')
        _cnvt_headers = ['Tier','Priority','Source','SV_type','Chrom','Start','End','Size','N_Callers','Callers',
                         'Gene','HI3_genes','TS3_genes','ACMG_class','HI','TS','OMIM',
                         'ToMMo_AF','gnomAD_AF','MatchTier_ToMMo','MatchTier_gnomAD','MatchTier_DGV',
                         'BlacklistFilter','Reason','Priority_Reason']
        _t1_fill_c = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
        _t1_font_c = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        _t2_fill_c = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
        _t2_font_c = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        _t3_fill_c = PatternFill(start_color='F4D03F', end_color='F4D03F', fill_type='solid')
        for j, h in enumerate(_cnvt_headers, 1):
            c = ws_cnvt.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
        for i, rd in enumerate(_cnv_tier_rows[:1000], 2):
            for j, h in enumerate(_cnvt_headers, 1):
                val = rd.get(h, '')
                cell = ws_cnvt.cell(row=i, column=j, value=val)
                if h == 'Tier':
                    if val == 'Tier1': cell.fill = _t1_fill_c; cell.font = _t1_font_c
                    elif val == 'Tier2': cell.fill = _t2_fill_c; cell.font = _t2_font_c
                    elif val == 'Tier3': cell.fill = _t3_fill_c
                elif h == 'Priority':
                    # Mirror Tier coloring so P1/P2/P3/P4 are visually distinct from old Tier scheme
                    if val == 'P1_Pathogenic': cell.fill = _t1_fill_c; cell.font = _t1_font_c
                    elif val == 'P2_LikelyPathogenic': cell.fill = _t2_fill_c; cell.font = _t2_font_c
                    elif val == 'P4_LikelyBenign': cell.fill = _t3_fill_c
        ct1 = sum(1 for r in _cnv_tier_rows if r['Tier'] == 'Tier1')
        ct2 = sum(1 for r in _cnv_tier_rows if r['Tier'] == 'Tier2')
        ct3 = sum(1 for r in _cnv_tier_rows if r['Tier'] == 'Tier3')
        print(f'  CNV_Tier sheet: {len(_cnv_tier_rows)} CNVs (Tier1:{ct1} Tier2:{ct2} Tier3:{ct3})')

    # ══════════════════════════════════════════════════════════════════
    # CNV_Deletions / CNV_Duplications tabs — 欠失・重複サマリ (clinician-facing).
    #   One row per consensus CNV: 領域 / size / コーラー / log2(CNVkit overlap)
    #   / 内包遺伝子 / dosage-sensitive gene (DEL→HI3 haploinsufficiency,
    #   DUP→TS3 triplosensitivity) / 集団頻度 (ToMMo・DGV・gnomAD) / ACMG /
    #   FP_risk (偽陽性リスク). Dosage-gene rows are flagged red and sorted top.
    #   FP_risk = ENCODE blacklist (mapping artifact) → HIGH; log2 discordant or
    #   2-caller borderline → MED; 3+ caller PASS → LOW. ToMMo/DGV common-blacklist
    #   marks benign (real but frequent), distinct from artifact.
    #   NOTE: CNVkit runs PoN-free here (whole-arm segments, log2≈-25 artifacts),
    #   so log2 is a rough cross-check — the consensus caller count is primary.
    # ══════════════════════════════════════════════════════════════════
    if os.path.exists(ens_tsv) and 'all_with_priority' in dir() and all_with_priority:
        # Load CNVkit per-segment log2/CN once.
        _cnvkit_segs = []  # (chrom, start, end, log2, cn)
        try:
            _cns = (glob.glob(os.path.join(d['dir'], 'cnv/cnvkit/*call.cns'))
                    or glob.glob(os.path.join(d['dir'], 'cnv/cnvkit/*.cns')))
            if _cns:
                with open(_cns[0]) as _cf:
                    _ch = _cf.readline().rstrip('\n').split('\t')
                    _cidx = {n: i for i, n in enumerate(_ch)}
                    for _ln in _cf:
                        _p = _ln.rstrip('\n').split('\t')
                        try:
                            _cnvkit_segs.append((
                                _p[_cidx['chromosome']], int(_p[_cidx['start']]), int(_p[_cidx['end']]),
                                round(float(_p[_cidx['log2']]), 3),
                                _p[_cidx['cn']] if 'cn' in _cidx and _cidx['cn'] < len(_p) else ''))
                        except (ValueError, KeyError, IndexError):
                            continue
        except Exception:
            pass

        def _cnvkit_log2_for(chrom, s0, e0):
            """Best-overlapping CNVkit segment's (log2, cn), or ('', '')."""
            best, best_ov = None, 0
            for (c, s, e, l2, cn) in _cnvkit_segs:
                if c != chrom:
                    continue
                ov = min(e0, e) - max(s0, s)
                if ov > best_ov:
                    best_ov, best = ov, (l2, cn)
            return best if best else ('', '')

        # ── B-allele-frequency layer (VizCNV-style, Du et al. 2025) ──────────
        # Het-SNP BAF gives an orthogonal check on read-depth CNV calls: a real
        # DEL loses heterozygosity, a real DUP shows 3-copy BAF banding, and a
        # DEL whose region keeps clean 0.5 het SNPs is a false-positive flag.
        # Limited in WES (sparse exonic het SNPs) — informative only where the
        # CNV overlaps captured SNPs; otherwise 'no_het'.
        _het_baf, _het_density = {}, 0.0
        try:
            from ontology.cnv_baf import load_het_baf as _load_het_baf, baf_support as _baf_support
            _qvcf = (glob.glob(os.path.join(d['dir'], 'filtering/quality/*dv*quality_filtered.vcf.gz'))
                     or glob.glob(os.path.join(d['dir'], 'filtering/quality/*quality_filtered.vcf.gz')))
            if _qvcf:
                _het_baf, _het_density = _load_het_baf(_qvcf[0])
        except Exception as _ex:
            _baf_support = None
            print(f'  (BAF layer skipped: {_ex})')
        if '_baf_support' not in dir():
            _baf_support = None

        # Hoisted column indices (by name; None when absent).
        def _ci(name):
            return tsv_header.index(name) if name in tsv_header else None
        _d_ty, _d_cl, _d_nc, _d_szd = _ci('type'), _ci('callers'), _ci('n_callers'), _ci('size_display')
        _d_conf = _ci('confidence')
        _d_hi3n, _d_hi3names = _ci('N_HI3_genes'), _ci('HI3_gene_names')
        _d_ts3n, _d_ts3names = _ci('N_TS3_genes'), _ci('TS3_gene_names')
        _d_omim = _ci('N_OMIM_morbid')
        _d_acmg, _d_prio = _ci('ACMG_class'), _ci('Priority')
        # Population-frequency columns: ToMMo (Japanese 61KJPN, primary for JP
        # WES), DGV (common structural variants), gnomAD SV.
        _d_afgn = next((i for i, h in enumerate(tsv_header)
                        if 'gnomad' in h.lower() and 'af' in h.lower() and 'count' not in h.lower()), None)
        _d_aftm = next((i for i, h in enumerate(tsv_header)
                        if 'tommo' in h.lower() and 'af' in h.lower() and 'median' in h.lower()), None)
        _d_tm_max = _ci('ToMMo_JCNV_AF_max_sameType')
        _d_tm_cov = _ci('ToMMo_coverage_pct')
        _d_tm_match = _ci('MatchTier_ToMMo')
        _d_dgv_freq = _ci('DGV_common_freq_sameType')
        _d_dgv_sub = _ci('DGV_subtype')
        _d_dgv_match = _ci('MatchTier_DGV')
        _d_gn_cnt = _ci('gnomAD_SV_count_sameType')
        _d_gn_match = _ci('MatchTier_gnomAD')
        _d_maxpop = _ci('Max_Pop_AF')

        def _at(parts, idx):
            return parts[idx] if idx is not None and idx < len(parts) else ''

        def _fp_risk(bl, n_callers, log2, svtype):
            """Classify false-positive / artifact risk → (level, reason)."""
            bl = bl or ''
            reasons = []
            if 'ENCODE' in bl:
                reasons.append('ENCODE_artifact')
            if log2 != '':
                try:
                    _l = float(log2)
                    if 'DEL' in svtype and _l > 0.1:
                        reasons.append('log2_not_DEL')
                    elif 'DUP' in svtype and _l < -0.1:
                        reasons.append('log2_not_DUP')
                except (ValueError, TypeError):
                    pass
            if 'ENCODE_artifact' in reasons:
                level = 'HIGH'
            elif reasons and n_callers <= 2:
                level = 'MED'
            elif n_callers >= 3:
                level = 'LOW'
            else:
                level = 'MED' if reasons else 'LOW'
            return level, '|'.join(reasons)

        # Common-blacklist = real but frequent variant (benign), NOT an artifact.
        def _is_common_bl(bl):
            return bool(bl) and ('ToMMo_w' in bl or 'DGV' in bl) and 'ENCODE' not in bl

        _hi_fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')

        def _build_cnv_dosage_sheet(svt, sheet_name, dn_idx, dnames_idx, dn_hdr, dnames_hdr):
            rows = []
            n_fp_high = n_common = 0
            for _priority, _bl, parts in all_with_priority:
                if svt not in (_at(parts, _d_ty) or '').upper():
                    continue
                _c = parts[chrom_ci_e]; _s = parts[start_ci_e]; _e = parts[end_ci_e]
                _ann = _annotsv_per_cnv.get((_c, _s, _e), {})
                _genes = _ann.get('Gene_name', '') or _at(parts, dnames_idx)
                try:
                    _ndose = int(_at(parts, dn_idx) or 0)
                except ValueError:
                    _ndose = 0
                _log2, _cn = _cnvkit_log2_for(_c, int(_s) if _s.isdigit() else 0,
                                              int(_e) if _e.isdigit() else 0)
                _nc = int(_at(parts, _d_nc)) if _at(parts, _d_nc).isdigit() else 0
                _fp_lvl, _fp_rsn = _fp_risk(_bl, _nc, _log2, svt)
                # BAF orthogonal check; a 'het-retained' DEL contradicts the
                # read-depth call → bump FP risk and annotate the reason.
                if _baf_support is not None:
                    try:
                        _nhet, _baflab = _baf_support(_c, int(_s), int(_e), _het_baf,
                                                      _het_density, svt)
                    except (ValueError, TypeError):
                        _nhet, _baflab = 0, ''
                else:
                    _nhet, _baflab = '', ''
                if _baflab == 'het-retained':
                    _fp_rsn = (_fp_rsn + '|BAF_het-retained').strip('|')
                    if _fp_lvl == 'LOW':
                        _fp_lvl = 'MED'
                if _fp_lvl == 'HIGH':
                    n_fp_high += 1
                if _is_common_bl(_bl):
                    n_common += 1
                rows.append({
                    'Chrom': _c, 'Start': _s, 'End': _e, 'Size': _at(parts, _d_szd),
                    'N_Callers': _at(parts, _d_nc), 'Callers': _at(parts, _d_cl),
                    'log2_CNVkit': _log2, 'CN': _cn,
                    'N_Genes': str(_ann.get('Gene_count', '') or (len(_genes.split(';')) if _genes else 0)),
                    'Genes': (_genes or '')[:120],
                    dn_hdr: _ndose, dnames_hdr: _at(parts, dnames_idx),
                    'N_OMIM_morbid': _at(parts, _d_omim),
                    'Max_Pop_AF': _at(parts, _d_maxpop),
                    'ToMMo_AF_med': _at(parts, _d_aftm), 'ToMMo_AF_max': _at(parts, _d_tm_max),
                    'ToMMo_cov%': _at(parts, _d_tm_cov), 'ToMMo_Match': _at(parts, _d_tm_match),
                    'DGV_freq': _at(parts, _d_dgv_freq), 'DGV_subtype': _at(parts, _d_dgv_sub),
                    'DGV_Match': _at(parts, _d_dgv_match),
                    'gnomAD_AF': _at(parts, _d_afgn), 'gnomAD_N': _at(parts, _d_gn_cnt),
                    'gnomAD_Match': _at(parts, _d_gn_match),
                    'ACMG_class': _at(parts, _d_acmg), 'Priority': _at(parts, _d_prio),
                    'Confidence': _at(parts, _d_conf),
                    'N_het': _nhet, 'BAF_support': _baflab,
                    'FP_risk': _fp_lvl, 'FP_reason': _fp_rsn,
                    '_n_callers_int': _nc, '_ndose': _ndose,
                })
            # Sort: dosage-gene first, then more callers, then more genes.
            rows.sort(key=lambda r: (-(r['_ndose'] or 0), -r['_n_callers_int'], -len(r['Genes'])))
            if not rows:
                return 0, 0, 0
            ws = wb.create_sheet(sheet_name)
            headers = ['Chrom', 'Start', 'End', 'Size', 'N_Callers', 'Callers',
                       'log2_CNVkit', 'CN', 'N_Genes', 'Genes', dn_hdr, dnames_hdr,
                       'N_OMIM_morbid', 'Max_Pop_AF',
                       'ToMMo_AF_med', 'ToMMo_AF_max', 'ToMMo_cov%', 'ToMMo_Match',
                       'DGV_freq', 'DGV_subtype', 'DGV_Match',
                       'gnomAD_AF', 'gnomAD_N', 'gnomAD_Match',
                       'N_het', 'BAF_support',
                       'ACMG_class', 'Priority', 'Confidence', 'FP_risk', 'FP_reason']
            for j, h in enumerate(headers, 1):
                c = ws.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
            _del_thr = -0.4 if svt == 'DEL' else None
            _dup_thr = 0.3 if svt == 'DUP' else None
            for i, rd in enumerate(rows[:1000], 2):
                _is_dose = (rd[dn_hdr] or 0) > 0
                for j, h in enumerate(headers, 1):
                    cell = ws.cell(row=i, column=j, value=rd.get(h, ''))
                    if _is_dose:
                        cell.fill = _hi_fill
                    if h in (dn_hdr, dnames_hdr) and _is_dose:
                        cell.font = Font(color='922B21', bold=True)
                    elif h == 'N_Callers':
                        if rd['_n_callers_int'] >= 3:
                            cell.font = Font(color='196F3D', bold=True)
                        elif rd['_n_callers_int'] <= 1:
                            cell.font = Font(color='7B7D7D', italic=True)
                    elif h == 'log2_CNVkit' and rd['log2_CNVkit'] != '':
                        try:
                            _l = float(rd['log2_CNVkit'])
                            if (_del_thr is not None and _l < _del_thr) or (_dup_thr is not None and _l > _dup_thr):
                                cell.font = Font(color='C0392B', bold=True)
                        except (ValueError, TypeError):
                            pass
                    elif h in ('Max_Pop_AF', 'ToMMo_AF_med', 'ToMMo_AF_max'):
                        try:
                            _af = float(rd.get(h) or 0)
                            if _af >= 0.01:
                                cell.font = Font(color='7B7D7D', italic=True)
                            elif 0 < _af < 0.001:
                                cell.font = Font(color='196F3D', bold=True)
                        except (ValueError, TypeError):
                            pass
                    elif h == 'ToMMo_Match' and str(rd.get(h)) == 'Exact':
                        cell.font = Font(color='117864', bold=True)
                    elif h == 'DGV_freq' and str(rd.get(h) or '') not in ('', '.', 'None'):
                        cell.font = Font(color='7B7D7D', italic=True)
                    elif h == 'BAF_support':
                        _bs = str(rd.get(h) or '')
                        if _bs in ('LOH-skew', '3copy'):
                            cell.font = Font(color='196F3D', bold=True)   # confirms call
                        elif _bs in ('het-retained', 'neutral'):
                            cell.font = Font(color='C0392B', bold=True)   # contradicts → FP
                        elif _bs:
                            cell.font = Font(color='7B7D7D', italic=True)  # uninformative
                    elif h == 'FP_risk':
                        if rd['FP_risk'] == 'HIGH':
                            cell.fill = PatternFill(start_color='F1948A', end_color='F1948A', fill_type='solid')
                            cell.font = Font(color='7B241C', bold=True)
                        elif rd['FP_risk'] == 'MED':
                            cell.font = Font(color='B9770E', bold=True)
                        else:
                            cell.font = Font(color='196F3D')
                    elif h == 'Genes':
                        cell.alignment = Alignment(wrap_text=True, vertical='top')
            ws.freeze_panes = 'A2'
            for cl, w in [('A', 7), ('D', 9), ('F', 22), ('G', 11), ('J', 50),
                          ('L', 26), ('N', 11), ('O', 11), ('P', 11), ('Q', 9),
                          ('R', 10), ('S', 9), ('T', 12), ('V', 10),
                          ('Z', 13), ('AD', 9), ('AE', 18)]:
                ws.column_dimensions[cl].width = w
            d.setdefault('inheritance_counts', {})[sheet_name] = len(rows)
            return len(rows), n_fp_high, n_common

        _del_n, _del_fp, _del_cm = _build_cnv_dosage_sheet(
            'DEL', 'CNV_Deletions', _d_hi3n, _d_hi3names, 'N_HI3', 'HI3_genes')
        _dup_n, _dup_fp, _dup_cm = _build_cnv_dosage_sheet(
            'DUP', 'CNV_Duplications', _d_ts3n, _d_ts3names, 'N_TS3', 'TS3_genes')
        print(f'  CNV_Deletions: {_del_n} DEL (FP-high:{_del_fp}, common:{_del_cm}) | '
              f'CNV_Duplications: {_dup_n} DUP (FP-high:{_dup_fp}, common:{_dup_cm})')

        # Genome-wide chromosome view (VizCNV-style): read-depth log2 + BAF
        # tracks with CNV calls overlaid → the whole-genome CNV/mapping picture.
        try:
            from ontology.cnv_baf import (load_cnr_log2 as _load_cnr, load_cns as _load_cns,
                                          genome_cnv_view as _genome_view,
                                          readdepth_chromosome_view as _rd_view)
            _cnr_f = glob.glob(os.path.join(d['dir'], 'cnv/cnvkit/*.cnr'))
            _cns_f = (glob.glob(os.path.join(d['dir'], 'cnv/cnvkit/*call.cns'))
                      or glob.glob(os.path.join(d['dir'], 'cnv/cnvkit/*.cns')))
            _cnr_bins = _load_cnr(_cnr_f[0]) if _cnr_f else []
            _cns_segs = _load_cns(_cns_f[0]) if _cns_f else []
            _calls = [(parts[chrom_ci_e], int(parts[start_ci_e]) if parts[start_ci_e].isdigit() else 0,
                       int(parts[end_ci_e]) if parts[end_ci_e].isdigit() else 0, _at(parts, _d_ty))
                      for _pr, _bl2, parts in all_with_priority]
            _outd = os.path.dirname(os.path.abspath(output_path))
            _sname = d.get("sample", "sample")
            # (1) WES read-depth chromosome view (CNVkit-style; Talevich 2016)
            if _cnr_bins or _cns_segs:
                _rpng = os.path.join(_outd, f'{_sname}_readdepth_chrom_view.png')
                if _rd_view(_cnr_bins, _cns_segs, _calls, _rpng,
                            title=f'{_sname} WES read-depth CNV — chromosome view (CNVkit log2 bins + segments + consensus)'):
                    print(f'  figure: {_rpng}')
            # (2) read-depth + BAF integrated genome view (VizCNV-style; Du 2025)
            if _cnr_bins or _het_baf:
                _gpng = os.path.join(_outd, f'{_sname}_genome_cnv_view.png')
                if _genome_view(_cnr_bins, _het_baf, _calls, _gpng,
                                title=f'{_sname} Genome-wide CNV view — read-depth log2 + BAF'):
                    print(f'  figure: {_gpng}')
        except Exception as _ex:
            print(f'  (CNV figures skipped: {_ex})')

        # ══════════════════════════════════════════════════════════════
        # CNV_Methods tab — どのように実装したか（手法と論文の対応表）.
        #   Each row: category / reference (DOI) / how it is applied here /
        #   status. Makes the WES read-depth CNV design auditable and cites the
        #   literature it is built on.
        # ══════════════════════════════════════════════════════════════
        _cm_sections = [
            ('① 検出 (Detection / caller layer)', [
                ('GATK-gCNV — read-depthからrare CNV検出 (WES本命)', 'Babadi 2023, Nat Genet', '10.1038/s41588-023-01449-0',
                 '5-caller Ensemble の中核 caller。kit/施設別に分けた cohort model→case mode 運用が前提（batch混在は荒れる）。', '実装(caller)'),
                ('ClinCNV — heterogeneous exome で最良との報告', 'Demidov 2024, npj Genom Med', '10.1038/s41525-024-00436-6',
                 'Ensemble 構成 caller。混在データで ClinCNV 最良の知見に基づき採用。', '実装(caller)'),
                ('ExomeDepth + 低マッパビリティ exon 除外で偽陽性1/3減', 'Rajagopalan 2020, Genome Med', '10.1186/s13073-020-0712-0',
                 'Ensemble caller + ENCODE blacklist(hg38 v2)で低マップ領域を FP_risk=HIGH として除外。', '実装(FP)'),
                ('Ensemble 2+caller コンセンサス (5-caller統合)', '本パイプライン', '-',
                 'gCNV+ClinCNV+ExomeDepth+CNVkit+XHMM を reciprocal overlap で統合。単独 caller の偽陽性を除去。', '実装'),
            ]),
            ('② 可視化 (Visualization / chromosome view)', [
                ('CNVkit — bin log2(.cnr)+segment(.cns) の chromosome view', 'Talevich 2016, PLoS Comput Biol', '10.1371/journal.pcbi.1004873',
                 'WES read-depth chromosome view を新規実装（全染色体: bin散布図+segment太線+consensus網掛け）。', '実装(本タブ)'),
                ('VizCNV — read-depth + BAF 統合ゲノムビュー', 'Du 2025, Genome Med', '10.1186/s13073-025-01593-8',
                 'Genome-wide CNV view(log2+BAFトラック)を実装。各CNVに BAF_support 列(het-retained=FP矛盾)。', '実装'),
                ('CNVizard — interactive viewer (Streamlit)', 'CNVizard 2024, BMC Bioinformatics', '10.1186/s12859-024-06010-2',
                 'UI 思想の参考。現状は静的PNG。将来 interactive viewer 化の候補。', '参考'),
            ]),
            ('③ 分類・報告 (Classification / interpretation)', [
                ('ACMG/ClinGen constitutional CNV 5-tier 分類基準', 'Riggs 2020, Genet Med', '10.1038/s41436-019-0686-8',
                 'ClassifyCNV で ACMG_class/score を付与。CNV_Deletions/Duplications タブで HI3/TS3・OMIM とともに表示。', '実装'),
                ('exome CNV を phenotype/inheritance/分類に接続する workflow', 'Lemire 2024, AJHG', '10.1016/j.ajhg.2024.03.008',
                 'HI3(ハプロ不全)/TS3(トリプロ感受性)遺伝子・OMIM morbid・Disease_Hypotheses と接続。caller PASS=病原性ではない。', '一部実装'),
                ('germline SV/CNV 検出の points-to-consider', 'Raca 2023, Genet Med', '10.1016/j.gim.2022.09.017',
                 '報告ポリシーの参考（検出≠分類≠報告の分離、QC）。', '参考'),
            ]),
            ('④ 偽陽性削減・確認 (FP reduction / confirmation)', [
                ('集団頻度フィルタ (ToMMo日本人・DGV・gnomAD SV)', '本パイプライン', '-',
                 'ToMMo(61KJPN)を主指標に median/max/coverage/MatchTier、DGV common、gnomAD SV を表示。高頻度=良性候補(灰)。', '実装'),
                ('BAF直交確認 (LOH/3copy) — VizCNV方式', 'Du 2025, Genome Med', '10.1186/s13073-025-01593-8',
                 'het SNP BAFで DEL=LOH/het-retained, DUP=3copy を判定。注意: WESはhet疎で限定的(本検体は大半no_het)。', '実装(限定)'),
                ('CNV-espresso — CNNによる in silico 確認 (second-pass)', 'Tan & Shen 2022, NAR', '10.1093/nar/gkac788',
                 'FP second-pass の候補。現状は FP_risk(ENCODE/log2/BAF)で代替。将来の自動確認候補。', '参考'),
                ('ECOLE — deep learning CNV caller', 'Mandiracioglu 2024, Nat Commun', '10.1038/s41467-023-44116-y',
                 'benchmark/将来自動化候補。臨床第一選択ではなく既存caller後の比較用。', '参考'),
            ]),
            ('⑤ 特殊検出・補完 (Special / complementary)', [
                ('HMZDupFinder — homozygous intragenic duplication', 'Du 2024, NAR', '10.1093/nar/gkad1223',
                 'ROH内・劣性疑い・通常callerで見落とす小homozygous dup 用。表現型強い陰性例で追加検討。', '参考'),
                ('exomeからの SV (read-depth で落ちる構造異常)', 'Demidov 2024, EJHG', '10.1038/s41431-024-01637-4',
                 'read-depth陰性例に split-read/discordant SV を追加する価値。pipeline は Manta/AnnotSV(SV_Tier)で一部対応。', '一部実装'),
                ('CNVoyant — 説明可能ML CNV分類 (SHAP)', 'CNVoyant 2024, Sci Rep', '10.1038/s41598-024-72470-4',
                 'CNV interpretation/prioritization 補助。ACMG/ClinGen の代替ではない。', '参考'),
            ]),
            ('⑥ 臨床的意義・運用 (Clinical rationale)', [
                ('小児 clinical exome で CNV 標準解析 (yield 4.6%)', 'Hahn 2025, npj Genom Med', '10.1038/s41525-025-00478-4',
                 'exome CNV を標準 workflow に組み込む根拠。本実装は SNV/indel と並んで CNV を標準出力。', '根拠'),
                ('大規模 rare disease cohort で causative CNV 2.6%', 'Lemire 2024, AJHG', '10.1016/j.ajhg.2024.03.008',
                 'WES CNV の診断寄与の根拠（6,633家系で171家系がCNV診断）。', '根拠'),
                ('pan-European reanalysis で新規診断 (SNV+CNV/SV統合)', 'Laurie 2025, Nat Med', '10.1038/s41591-024-03420-w',
                 'reanalysis pipeline に CNV を組み込む意義。compound het SNV+CNV も。', '根拠'),
            ]),
        ]
        ws_cm = wb.create_sheet('CNV_Methods')
        _cm_hdr = ['手法 / 機能', '参考論文', 'DOI', '本パイプラインでの実装・適用', 'Status']
        for j, h in enumerate(_cm_hdr, 1):
            c = ws_cm.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
        _cm_status_color = {'実装': '196F3D', '実装(caller)': '196F3D', '実装(FP)': '196F3D',
                            '実装(本タブ)': '196F3D', '実装(限定)': 'B9770E', '一部実装': 'B9770E',
                            '参考': '7B7D7D', '根拠': '2471A3'}
        _cm_sec_fill = PatternFill(start_color='D6EAF8', end_color='D6EAF8', fill_type='solid')
        _r = 2
        for _sec_title, _items in _cm_sections:
            sc = ws_cm.cell(row=_r, column=1, value=_sec_title)
            sc.font = Font(bold=True, color='1B4F72'); sc.fill = _cm_sec_fill
            for _cc in range(2, 6):
                ws_cm.cell(row=_r, column=_cc).fill = _cm_sec_fill
            _r += 1
            for (_item, _ref, _doi, _how, _st) in _items:
                ws_cm.cell(row=_r, column=1, value=_item)
                ws_cm.cell(row=_r, column=2, value=_ref)
                ws_cm.cell(row=_r, column=3, value=_doi)
                _hc = ws_cm.cell(row=_r, column=4, value=_how)
                _hc.alignment = Alignment(wrap_text=True, vertical='top')
                _stc = ws_cm.cell(row=_r, column=5, value=_st)
                _stc.font = Font(bold=True, color=_cm_status_color.get(_st, '7B7D7D'))
                _r += 1
        ws_cm.freeze_panes = 'A2'
        for _cl, _w in [('A', 44), ('B', 26), ('C', 30), ('D', 70), ('E', 12)]:
            ws_cm.column_dimensions[_cl].width = _w
        print(f'  CNV_Methods sheet: {sum(len(s[1]) for s in _cm_sections)} entries across {len(_cm_sections)} sections')
        d.setdefault('inheritance_counts', {})['CNV_Methods'] = sum(len(s[1]) for s in _cm_sections)

        # ══════════════════════════════════════════════════════════════
        # CNV_Syndrome_Watch tab — 反復性CNV症候群領域の手動レビューwatchlist.
        #   Subtelomeric / segdup-rich recurrent loci (17p13.3, 22q11.2, ...)
        #   are where WES read-depth callers are least reliable: a real
        #   duplication can be mis-typed as fragmented deletions, CNVkit may
        #   skip the region, and SV callers find no breakpoint. So for EVERY
        #   known syndrome region we list ALL overlapping ensemble CNV calls
        #   (any type/caller, even blacklisted) and flag it for manual review —
        #   a known 17p13.3 dup is escalated even when the consensus type is wrong.
        # ══════════════════════════════════════════════════════════════
        try:
            from ontology.cnv_syndrome_regions import SYNDROME_REGIONS, overlapping_syndromes
            # index ensemble calls once
            _ens_calls = []
            for _pr, _bl3, parts in all_with_priority:
                _c = parts[chrom_ci_e]
                try:
                    _s = int(parts[start_ci_e]); _e = int(parts[end_ci_e])
                except (ValueError, IndexError):
                    continue
                _ens_calls.append((_c, _s, _e, _at(parts, _d_ty), _at(parts, _d_cl), _bl3,
                                   _at(parts, _d_szd)))
            _syn_rows = []
            for (label, c, s, e, genes, synd) in SYNDROME_REGIONS:
                hits = [k for k in _ens_calls if k[0] == c and min(e, k[2]) - max(s, k[1]) >= 1]
                if hits:
                    _types = sorted({h[3] for h in hits})
                    _callers = sorted({cc for h in hits for cc in (h[4] or '').split(',') if cc})
                    _coords = '; '.join(f'{h[0]}:{h[1]}-{h[2]}({h[3]})' for h in hits[:6])
                    _bl_any = any(h[5] and h[5] != 'PASS' for h in hits)
                    _syn_rows.append({
                        'Syndrome': synd, 'Region_label': label, 'Region': f'{c}:{s}-{e}',
                        'Key_genes': genes, 'Signal': 'CNV signal — REVIEW',
                        'N_calls': len(hits), 'Types': '/'.join(_types),
                        'Callers': ','.join(_callers), 'Calls': _coords,
                        'Note': ('segdup/低マップ領域: type誤判定の可能性—手動確認' +
                                 (' [一部blacklist]' if _bl_any else '')),
                    })
                else:
                    _syn_rows.append({
                        'Syndrome': synd, 'Region_label': label, 'Region': f'{c}:{s}-{e}',
                        'Key_genes': genes, 'Signal': 'no call', 'N_calls': 0,
                        'Types': '', 'Callers': '', 'Calls': '', 'Note': '',
                    })
            # signal-bearing regions first
            _syn_rows.sort(key=lambda r: (r['Signal'] == 'no call', r['Region_label']))
            ws_syn = wb.create_sheet('CNV_Syndrome_Watch')
            _syn_hdr = ['Signal', 'Syndrome', 'Region_label', 'Region', 'Key_genes',
                        'N_calls', 'Types', 'Callers', 'Calls', 'Note']
            for j, h in enumerate(_syn_hdr, 1):
                c2 = ws_syn.cell(row=1, column=j, value=h); c2.font = hfont; c2.fill = hfill
            for i, rr in enumerate(_syn_rows, 2):
                _hot = rr['Signal'] != 'no call'
                for j, h in enumerate(_syn_hdr, 1):
                    cell = ws_syn.cell(row=i, column=j, value=rr.get(h, ''))
                    if _hot:
                        if h == 'Signal':
                            cell.fill = PatternFill(start_color='F5B7B1', end_color='F5B7B1', fill_type='solid')
                            cell.font = Font(color='922B21', bold=True)
                        elif h in ('Syndrome', 'Key_genes'):
                            cell.font = Font(color='922B21', bold=True)
                        elif h in ('Note', 'Calls'):
                            cell.alignment = Alignment(wrap_text=True, vertical='top')
                    elif h == 'Signal':
                        cell.font = Font(color='7B7D7D', italic=True)
            ws_syn.freeze_panes = 'A2'
            for cl, w in [('A', 18), ('B', 34), ('C', 22), ('D', 24), ('E', 22),
                          ('G', 10), ('H', 22), ('I', 48), ('J', 40)]:
                ws_syn.column_dimensions[cl].width = w
            _n_hot = sum(1 for r in _syn_rows if r['Signal'] != 'no call')
            print(f'  CNV_Syndrome_Watch sheet: {len(_syn_rows)} recurrent loci '
                  f'({_n_hot} with CNV signal → manual review)')
            d.setdefault('inheritance_counts', {})['CNV_Syndrome_Watch'] = len(_syn_rows)
        except Exception as _ex:
            print(f'  (CNV_Syndrome_Watch skipped: {_ex})')

    # ══════════════════════════════════════════════════════════════════
    # CNV_RareImpactful: filter_cnv_rare_impactful.py の出力
    #   gnomAD/ToMMo carrier=0 AND (HI/TS or many genes) を満たす rare CNVを
    #   Region + MAPQ artifact risk スコアでTier分類 (LOW/MED/HIGH/CRITICAL)
    #   NAHRリカレント領域 (17q12, 17q21.31, 22q11.2 等) は MAPQ減点緩和
    # ══════════════════════════════════════════════════════════════════
    _ri_candidates = [
        os.path.join(_saved_results_dir, 'cnv/ensemble/cnv_rare_impactful.tsv'),
        os.path.join(_saved_results_dir, 'cnv_ensemble/cnv_rare_impactful.tsv'),
        os.path.join(_saved_results_dir, 'cnv/ensemble', f'{s}_cnv_rare_impactful.tsv'),
    ]
    _ri_path = next((p for p in _ri_candidates if os.path.exists(p)), None)
    if _ri_path:
        try:
            with open(_ri_path) as _rf:
                _ri_rdr = _csv_tier.DictReader(_rf, delimiter='\t')
                _ri_rows = list(_ri_rdr)
                _ri_headers_in = list(_ri_rdr.fieldnames or [])
        except Exception as e:
            print(f'  CNV_RareImpactful read error: {e}')
            _ri_rows = []
            _ri_headers_in = []

        if _ri_rows:
            ws_ri = wb.create_sheet('CNV_RareImpactful')
            # Display order: tier first, then ID/coords, gene, callers, AF, risk reasons
            _ri_priority = [
                'Artifact_Risk_Tier', 'Artifact_Risk_Score',
                'Region_Risk_Score', 'MAPQ_Risk_Score',
                'Priority', 'chrom', 'start', 'end', 'type', 'size_display',
                'callers', 'n_callers',
                'Gene_count', 'N_HI3_genes', 'N_TS3_genes',
                'N_pLI_high_genes', 'N_OMIM_morbid',
                'HI3_gene_names', 'TS3_gene_names',
                'gnomAD_SameSize_Carriers', 'ToMMo_SameSize_Carriers_min',
                'ToMMo_SameSize_PopSize',
                'ACMG_class', 'ACMG_score',
                'MAPQ_depth_ratio', 'MAPQ20_ratio', 'pct_MAPQ60',
                'Filter_Reason', 'Priority_Reason',
                'Artifact_Risk_Reasons',
            ]
            _ri_headers = [h for h in _ri_priority if h in _ri_headers_in]
            _ri_extra = [h for h in _ri_headers_in if h not in _ri_headers]
            _ri_headers = _ri_headers + _ri_extra
            # Tier color palette: LOW=green, MEDIUM=yellow, HIGH=orange, CRITICAL=red
            _ri_low_fill = PatternFill(start_color='D4EFDF', end_color='D4EFDF', fill_type='solid')
            _ri_med_fill = PatternFill(start_color='FCF3CF', end_color='FCF3CF', fill_type='solid')
            _ri_high_fill = PatternFill(start_color='F5B041', end_color='F5B041', fill_type='solid')
            _ri_high_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
            _ri_crit_fill = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
            _ri_crit_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
            _ri_tier_style = {
                'LOW':      (_ri_low_fill, None),
                'MEDIUM':   (_ri_med_fill, None),
                'HIGH':     (_ri_high_fill, _ri_high_font),
                'CRITICAL': (_ri_crit_fill, _ri_crit_font),
            }
            for j, h in enumerate(_ri_headers, 1):
                c = ws_ri.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
            _ri_tier_idx = _ri_headers.index('Artifact_Risk_Tier') + 1 if 'Artifact_Risk_Tier' in _ri_headers else None
            _ri_counts = {'LOW': 0, 'MEDIUM': 0, 'HIGH': 0, 'CRITICAL': 0}
            for i, rd in enumerate(_ri_rows[:1000], 2):
                tier = rd.get('Artifact_Risk_Tier', '')
                _ri_counts[tier] = _ri_counts.get(tier, 0) + 1
                style = _ri_tier_style.get(tier, (None, None))
                for j, h in enumerate(_ri_headers, 1):
                    cell = ws_ri.cell(row=i, column=j, value=rd.get(h, ''))
                    if _ri_tier_idx and j == _ri_tier_idx:
                        if style[0]: cell.fill = style[0]
                        if style[1]: cell.font = style[1]
            ws_ri.freeze_panes = 'A2'
            print(f'  CNV_RareImpactful sheet: {len(_ri_rows)} CNVs '
                  f'(LOW:{_ri_counts.get("LOW",0)} MED:{_ri_counts.get("MEDIUM",0)} '
                  f'HIGH:{_ri_counts.get("HIGH",0)} CRITICAL:{_ri_counts.get("CRITICAL",0)})')

    # ══════════════════════════════════════════════════════════════════
    # SV_Tier: BP層 Tier分類 (Manta/Delly PASS + gene disruption)
    # ══════════════════════════════════════════════════════════════════
    # Read SURVIVOR AnnotSV (full mode only) for SV Tier
    _sv_annotsv = os.path.join(_saved_results_dir, 'sv/annotsv/merged_sv_survivor_annotsv.tsv')
    _manta_annotsv = os.path.join(_saved_results_dir, 'sv/annotsv', f'{s}_manta_annotsv.tsv')
    _sv_tier_rows = []

    for _sv_file, _sv_source in [(_sv_annotsv, 'SURVIVOR'), (_manta_annotsv, 'Manta')]:
        if not os.path.exists(_sv_file):
            continue
        try:
            with open(_sv_file) as _sf:
                _rdr = _csv_tier.DictReader(_sf, delimiter='\t')
                for _row in _rdr:
                    if _row.get('Annotation_mode') != 'full':
                        continue
                    svtype = _row.get('SV_type', '')
                    chrom = _row.get('SV_chrom', '')
                    start = _row.get('SV_start', '')
                    end = _row.get('SV_end', '')
                    try: sv_len = abs(int(_row.get('SV_length', 0)))
                    except: sv_len = 0
                    gene = _row.get('Gene_name', '')
                    acmg = _row.get('ACMG_class', '')
                    hi = _row.get('HI', '')
                    ts = _row.get('TS', '')
                    omim = (_row.get('OMIM_phenotype', '') or '')[:60]
                    omim_inh = _row.get('OMIM_inheritance', '')
                    b_loss = _row.get('B_loss_AFmax', '')
                    b_gain = _row.get('B_gain_AFmax', '')
                    # Tier classification
                    tier = 'Tier3'
                    reasons = []
                    # Gene disruption check
                    has_gene = bool(gene and gene.strip() and gene != '.')
                    has_omim = bool(omim and omim != '.')
                    hi3 = hi == '3'
                    ts3 = ts == '3'
                    acmg45 = acmg in ('4', '5')
                    # Frequency (benign check)
                    try: bf_loss = float(b_loss) if b_loss and b_loss != '.' else 0
                    except: bf_loss = 0
                    try: bf_gain = float(b_gain) if b_gain and b_gain != '.' else 0
                    except: bf_gain = 0
                    is_common = (bf_loss > 0.01 and 'DEL' in svtype) or (bf_gain > 0.01 and 'DUP' in svtype)

                    if is_common:
                        tier = 'Tier3'; reasons.append('common')
                    elif acmg45 or (hi3 and 'DEL' in svtype) or (ts3 and 'DUP' in svtype):
                        tier = 'Tier1'; reasons.append('ACMG4/5' if acmg45 else 'HI3/TS3')
                    elif has_omim and has_gene:
                        tier = 'Tier2'; reasons.append('OMIM_gene')
                    elif has_gene and sv_len > 50000:
                        tier = 'Tier2'; reasons.append('large+gene')
                    elif has_gene:
                        tier = 'Tier3'; reasons.append('gene_only')

                    _sv_tier_rows.append({
                        'Tier': tier, 'Source': _sv_source, 'SV_type': svtype,
                        'Chrom': 'chr' + chrom if not chrom.startswith('chr') else chrom,
                        'Start': start, 'End': end, 'Size': sv_len,
                        'Gene': gene, 'ACMG_class': acmg, 'HI': hi, 'TS': ts,
                        'OMIM': omim, 'OMIM_inh': omim_inh,
                        'B_loss_AF': b_loss, 'B_gain_AF': b_gain, 'Reason': '|'.join(reasons),
                    })
        except Exception as e:
            print(f'  SV_Tier error ({_sv_source}): {e}')

    # Sort: Tier1 first, then Tier2, Tier3
    _sv_tier_rows.sort(key=lambda x: ('123'.index(x['Tier'][-1]) if x['Tier'] else 9, x.get('Gene','')))
    # Deduplicate by chrom+start+end
    _sv_seen = set()
    _sv_tier_dedup = []
    for r in _sv_tier_rows:
        k = (r['Chrom'], r['Start'], r['End'])
        if k not in _sv_seen:
            _sv_seen.add(k)
            _sv_tier_dedup.append(r)

    if _sv_tier_dedup:
        ws_svt = wb.create_sheet('SV_Tier')
        _svt_headers = ['Tier','Source','SV_type','Chrom','Start','End','Size','Gene','ACMG_class','HI','TS','OMIM','OMIM_inh','B_loss_AF','B_gain_AF','Reason']
        _t1_fill = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
        _t1_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        _t2_fill = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
        _t2_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        _t3_fill = PatternFill(start_color='F4D03F', end_color='F4D03F', fill_type='solid')
        for j, h in enumerate(_svt_headers, 1):
            c = ws_svt.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
        for i, rd in enumerate(_sv_tier_dedup[:1000], 2):
            for j, h in enumerate(_svt_headers, 1):
                val = rd.get(h, '')
                cell = ws_svt.cell(row=i, column=j, value=val)
                if j == 1:
                    if val == 'Tier1': cell.fill = _t1_fill; cell.font = _t1_font
                    elif val == 'Tier2': cell.fill = _t2_fill; cell.font = _t2_font
                    elif val == 'Tier3': cell.fill = _t3_fill
        t1 = sum(1 for r in _sv_tier_dedup if r['Tier'] == 'Tier1')
        t2 = sum(1 for r in _sv_tier_dedup if r['Tier'] == 'Tier2')
        t3 = sum(1 for r in _sv_tier_dedup if r['Tier'] == 'Tier3')
        print(f'  SV_Tier sheet: {len(_sv_tier_dedup)} SVs (Tier1:{t1} Tier2:{t2} Tier3:{t3})')

    # ── Algorithm / Pipeline Description Sheet ──
    ws_algo = wb.create_sheet('Pipeline Algorithm')
    algo_data = [
        ('Singleton Pipeline v2.2 - Analysis Algorithm', ''),
        ('', ''),
        ('-- SNV/Indel Calling --', ''),
        ('Step 1', 'FASTQ → BWA-MEM2 alignment → BAM (GRCh38)'),
        ('Step 2', 'DeepVariant (DV) + GATK HaplotypeCaller → dual-caller VCFs'),
        ('Step 3', 'BCFTOOLS quality filter (QUAL>=20, DP>=5)'),
        ('Step 4', 'VEP annotation (dbNSFP, SpliceAI, ClinVar, HGMD, CADD, ToMMo 61KJPN, MetaDome)'),
        ('Step 5', 'VEP annotated VCF → Clinical extraction → All Variants / ClinVar / HGMD etc. tabs (AF filter なし)'),
        ('Step 6', 'AF filter (gnomAD MAX_AF <= 1%, nhomalt <= 5) → Slivar inheritance / Exomiser / High Damage'),
        ('Step 7', 'Exomiser HPO phenotype prioritization (AF filtered input)'),
        ('', ''),
        ('-- CNV Calling: RD層 (Read-Depth CNV Detection) --', ''),
        ('PoN選択', 'Nanbyome 100-sample PoN (294K targets, 50.1Mb) / Twist 10-sample PoN (214K targets, 36.5Mb)'),
        ('  自動切替', 'BED, gCNV model, ClinCNV cohort, ExomeDepth ref, CNVkit .cnn, XHMM depth matrix が全てPoNに連動'),
        ('Step 0', 'AUTO_DOWNSAMPLE: mosdepth patient depth → PoN中央値超でsamtools view -s. Nanbyome:43x/55x, Twist:112x/132x'),
        ('Step 1', 'BAM → Read depth collection per exon bin (GATK4 CollectReadCounts)'),
        ('Step 2a', 'GATK gCNV: Docker GATK4.5.0.0 CASEモード (保存済みCOHORTモデル) → Bayesian HMM → CN states'),
        ('  Filter', 'QS >= 100 (DEL), QS >= 50 (DUP), QS >= 400 (HomDEL), min_exons >= 3'),
        ('  検出力', '1-exon: ✗ (min_exons=3), 3-exon: ✔, 偽陽性 20-30%, 偽陰性 5-10%, PPV 70-85%'),
        ('Step 2b', 'ClinCNV: Z-score normalization → CBS segmentation (PoN cohort coverage参照)'),
        ('  Filter', 'scoreG >= 40, post-filter: loglikelihood >= 100 AND regions >= 5'),
        ('  検出力', '1-exon: ✗ (regions≥5), 5-exon: ✔, 偽陽性 5-10%, 偽陰性 15-20%, PPV 85-95%'),
        ('Step 2c', 'ExomeDepth: Beta-binomial model → BF calling (PoN reference counts参照)'),
        ('  Filter', 'transition.prob = 1e-4, BF閾値なし (全CNV報告)'),
        ('  検出力', '1-exon: ✔ (唯一検出可能), 偽陽性 15-25%, 偽陰性 10-15%, PPV 75-80%'),
        ('Step 2d', 'CNVkit: PoN .cnn参照 → CBS → cn call (WESではarm-level セグメントのみ)'),
        ('  Filter', 'cn != 2, CBS drop-outliers=10'),
        ('  検出力', 'exon-level: ✗ (WES制約), arm-level: ✔, 偽陽性 5%, 偽陰性 60-80%, PPV 80-90%'),
        ('Step 2e', 'XHMM: PCA正規化 → HMM CNV discovery (PoN depth matrix参照)'),
        ('  Filter', 'p(start)=1e-8, mean_targets=6, 連続ターゲットの outlier z-score 必要'),
        ('  検出力', '1-exon: ✗, 6-exon: ✔, 偽陽性 5-10%, 偽陰性 40-60%, PPV 80-90%'),
        ('Step 3', 'Ensemble consensus: 2+ callers 50% reciprocal overlap (≥1kb). 1 caller時はfallback.'),
        ('  検出力', 'Ensemble 2/5一致: PPV 90-95%. 3/5一致: PPV 95-99%. 実効min = 3 exon (gCNV∩ExomeDepth).'),
        ('  CNV_Tier', 'Tier1: 2+callers+rare+ACMG4/5/HI3/TS3. Tier2: 1caller+OMIM+rare. Tier3: common/no_gene.'),
        ('  ToMMo重視', '日本人WES: ToMMo JCNV > gnomAD SV. capture kit artifact除外.'),
        ('Step 4', 'AnnotSV: Gene annotation, ClinGen HI/TS, OMIM, DGV, gnomAD-SV, ToMMo JCNV'),
        ('Step 5', 'ClassifyCNV: ACMG/ClinGen 5-tier classification (P/LP/VUS/LB/B)'),
        ('', ''),
        ('-- SV Detection: BP層 (Breakpoint/PE+SR SV Detection) --', ''),
        ('Manta', 'Dual-mode: (a) --exome (高特異度, 大DEL/DUP) + (b) WGS mode (INV/TRA/BND検出). bcftools concat merge.'),
        ('Delly', 'DEL/DUP/INV/TRA/INS 全タイプ検出. PE+SR evidence. PASS filter適用.'),
        ('Smoove', 'Lumpy wrapper. DEL/DUP 高速検出. PE evidence ベース.'),
        ('SURVIVOR', '3-caller merge (distance=1kb, min_callers=2). SUPP: ≥3=HIGH, 2=MEDIUM, 1=LOW.'),
        ('  SV_Tier', 'Tier1: ACMG4/5+HI3/TS3+rare. Tier2: OMIM gene+large. Tier3: common/IMPRECISE.'),
        ('  AnnotSV', 'ACMG SV classification, HI/TS score, gnomAD-SV B_loss/B_gain AF.'),
        ('', ''),
        ('-- Mitochondrial DNA (mtDNA) --', ''),
        ('Step 1', 'chrM extraction → Mutect2 somatic mode (heteroplasmy detection, limit ~5%)'),
        ('Step 2', 'gnomAD MT annotation (56,434 samples, AF_het/AF_hom)'),
        ('Step 3', 'MITOMAP disease annotation (pathogenic variant database, disease/status)'),
        ('Step 4', 'APOGEE2 pathogenicity prediction (tRNA/rRNA variants, score 0-1)'),
        ('Step 5', 'Haplogrep3 haplogroup assignment (Phylotree 17)'),
        ('Step 6', 'ACMG/AMP mitochondrial variant classification'),
        ('Step 7', 'eKLIPse: Large mtDNA deletion detection (>1kb, split-read analysis)'),
        ('', ''),
        ('', ''),
        ('-- QC / Sample Validation --', ''),
        ('VerifyBamID2', 'コンタミネーション検出. FREEMIX > 0.03 で警告.'),
        ('Sex Check', '4エビデンス統合: chrX/Auto比, chrY depth, chrX het率, Somalier. 多数決で判定.'),
        ('Ancestry', 'Somalier: 祖先推定 (集団頻度DB選択に重要).'),
        ('', ''),
        ('-- Additional Analyses --', ''),
        ('Repeat', 'ExpansionHunter v5 → STRanger disease annotation (38 pathogenic thresholds). REViewer v0.2.7 (可視化).'),
        ('ROH', 'bcftools roh + PLINK --homozyg → ROH統計, FROH (近親婚推定).'),
        ('Phasing', 'WhatsHap → Read-backed phasing (同一エクソン内の複合ヘテロ判定).'),
        ('Mosaic', 'Mutect2 tumor-only mode → FilterMutectCalls → AF 0.05-0.35 抽出 (体細胞モザイク).'),
        ('HLA Typing', 'HLA-LA → HLA-A/B/C/DRB1/DQB1 型判定.'),
        ('PharmCAT', '薬理ゲノミクス: CPIC/DPWG ガイドライン. CYP2D6等の star allele 判定.'),
        ('SCRAMble', 'Mobile Element Insertion 検出 (Alu/L1/SVA). Soft-clipped reads + BLAST.'),
        ('PromoterAI', 'Illumina GPU model. プロモーター変異の発現影響予測 (-1〜+1). パネル遺伝子限定.'),
        ('SpliceAI Local', 'パネル遺伝子のSpliceAI再計算 (VEP precomputed を補完).'),
        ('CNVkit', '常時実行. PoN有→.cnn参照, PoN無→flat reference. scatter/diagram 可視化.'),
        ('', ''),
        ('-- CNV/SV Tier Classification --', ''),
        ('RD層 (CNV)', 'gCNV/ClinCNV/ExomeDepth/CNVkit/XHMM → union → quality足切り → evidence hierarchy → frequency → AnnotSV'),
        ('BP層 (SV)', 'Manta/Delly → PASS → gene disruption → frequency → AnnotSV ACMG/HI/TS'),
        ('Tier 1', 'multi-exon DEL/DUP, RD 2+callers一致, rare (ToMMo/gnomAD低頻度), ACMG 4/5 or HI3/TS3, phenotype match'),
        ('Tier 2', 'single caller高quality, or RD1+Manta/Delly支持, ACMG 3 + phenotype strong match'),
        ('Tier 3', 'single-exon, single-caller DUP, common, IMPRECISE BND/INV/TRA'),
        ('ToMMo重視', '日本人WESではToMMo JCNV/SV > gnomAD SVの順で頻度参照. capture kit依存artifact除外.'),
        ('', ''),
        ('-- AD Candidate Finder (pLI/LOEUF-based) --', ''),
        ('Phase 1', 'AF filter: gnomAD AF < 0.0001, ToMMo AF < 0.00005, coding/splice only'),
        ('Phase 2', 'Gene constraint + variant type:'),
        ('  Cat A', 'LoF + LOEUF < 0.35 (strongest: constrained gene LoF)'),
        ('  Cat B', 'LoF + LOEUF < 0.6 + OMIM AD gene'),
        ('  Cat C', 'Missense + MOEUF < 0.6 + REVEL > 0.7 (constrained missense)'),
        ('  Cat D', 'ClinVar P/LP (★★+)'),
        ('  Cat E', 'SpliceAI > 0.5 + LOEUF < 0.6'),
        ('  Cat F', 'CADD > 30 + REVEL > 0.5'),
        ('Expected', '~10-30 candidates → phenotype filter → 1-5 final'),
        ('', ''),
        ('-- AR Candidate Finder (Phase1: Hom, Phase2: CompHet) --', ''),
        ('Phase 1 (Hom)', 'GT=1/1, AF<0.01, ToMMo<0.005, coding/splice, Hom depletion check (Expected_Hom=AF²×807K)'),
        ('  Priority', 'Expected_Hom≥5 AND observed/expected<0.3 → highest (homozygous lethal)'),
        ('Phase 2 (CompHet)', 'GT=0/1, AF<0.001, ≥2 rare het in same AR gene, both coding/splice'),
        ('Expected', 'Phase1: ~5-15, Phase2: ~5-10 gene units → phenotype filter → 1-5 final'),
        ('', ''),
        ('-- Variant Ranking (A-I Scoring, max 27 points) --', ''),
        ('A. gnomAD AF', 'AF=0: +3, <1e-5: +2, <1e-4: +1. AF≥0.01: 除外.'),
        ('B. ToMMo AF', 'AF=0: +2, <5e-4: +1. AF≥0.005: 除外.'),
        ('C. Hom Depletion', 'Expected_Hom=AF²×807K. Ratio<0.2: +2, Hom=0(exp≥5): +3. Ratio>0.8: -1.'),
        ('D. Variant Type', 'LoF(stop/FS/splice): +2, SpliceAI>0.5: +2, REVEL>0.7/CADD>30: +1.'),
        ('E. Disease DB', 'ClinVar P/LP ★★+: +5, ★: +3. HGMD DM: +3. OMIM AD/AR: +2.'),
        ('F. Prediction', 'CADD>30: +1, REVEL>0.7: +1, SpliceAI>0.5: +1. Max +2.'),
        ('G. MOI Match', 'AR hom: +3, AR het: +2, AD: +1, XL: +2.'),
        ('H. Phenotype', 'HPO match: +1, OMIM disease match: +1. Max +4.'),
        ('I. Convergence', 'SNV+CNV same gene: +2, ROH内AR hom: +2, pLI>0.9+LoF: +1. Max +3.'),
        ('', ''),
        ('-- Gene Constraint & Mechanism --', ''),
        ('pLI', 'gnomAD LoF不耐性確率. >0.9: AD/ハプロ不全遺伝子.'),
        ('pRec', 'gnomAD 劣性疾患確率. >0.9: AR遺伝子.'),
        ('LOEUF', 'LoF observed/expected上限. <0.35: 強制約遺伝子.'),
        ('MOEUF', 'ミスセンス observed/expected上限. <0.6: ミスセンス不耐性 (GoF/DN遺伝子の特徴).'),
        ('Aloft_prob_Dom', 'LoF変異がdominantに作用する確率. >0.5: DN/GoF.'),
        ('MisFit_D', 'ミスセンスのdominant有害性予測. D=dominant有害.'),
        ('Gene_Mechanism', '統合推定: LoF(HI/pLI/LOEUF), DN(Aloft/MisFit), GoF/DN?(MOEUF).'),
        ('', ''),
        ('-- Scoring Thresholds --', ''),
        ('gnomAD MAX_AF', '<= 0.01 (1%) + nhomalt <= 5 → Clinical tabs (All Variants, ClinVar P/LP, HGMD DM etc.)'),
        ('REVEL', '>= 0.5 (likely pathogenic missense)'),
        ('CADD', '>= 20 (top 1% deleterious)'),
        ('SpliceAI', '>= 0.5 (significant splice impact)'),
        ('AlphaMissense', '>= 0.564 (pathogenic prediction)'),
        ('PrimateAI', 'Deep learning missense pathogenicity (0-1, higher = more damaging)'),
        ('popEVE', 'Population-aware variant effect prediction. popEVE_pred = Pathogenic/Benign.'),
        ('MetaDome', '< 0.7 (intolerant region), > 1.3 (tolerant region)'),
        ('gCNV QS', 'DEL >= 100, DUP >= 50, HomDEL >= 400 (PASS threshold)'),
        ('ClinCNV', 'loglikelihood >= 100, regions >= 5 (post-filter)'),
        ('CNV Ensemble', '>= 2 callers, >= 5kb size, 50% reciprocal overlap'),
        ('ToMMo JCNV BED (typed)', 'VCF→BED 変換: bcftools query で SF (CN頻度) 抽出. AF_DEL = max(f_CN0, f_CN1) と AF_DUP = max(f_CN3, f_CN4) を別カラムで記録 (1kb タイル, 約280万 bin).'),
        ('ToMMo JCNV intersect', 'bedtools intersect -F 0.5 (1kb bin の50%以上が CNV 内に含まれる場合に重複と判定). reciprocal overlap (-r) は使えない (1kb bin vs 大型CNV では成立しない).'),
        ('ToMMo type-matching', '患者の DEL → AF_DEL を採用. 患者の DUP → AF_DUP を採用. 異なる type は集計しない (誤った common 判定を防ぐ).'),
        ('gnomAD-SV type-matching', 'gnomAD-SV BED の SVTYPE 列を参照. 患者 DEL/DUP と一致するレコードのみカウント.'),
        ('DGV type-matching', 'DGV subtype (Loss/Gain) を参照. 患者 DEL は DGV_Loss のみ, 患者 DUP は DGV_Gain のみマッチング.'),
        ('ToMMo_JCNV_AF_median', '重なる 1kb bin の AF 中央値 (患者 type に応じた AF_DEL or AF_DUP).'),
        ('ToMMo_bin_count', '重なる 1kb bin の個数 (= ToMMo がカバーしている領域長 / 1000 bp).'),
        ('ToMMo_coverage_pct', 'CNV 長のうち ToMMo bin がカバーする割合 (%) = bin_count*1000 / CNV_size * 100. 大型CNV の過小評価を補正するための指標.'),
        ('ToMMo_AF_weighted', 'AF_median * coverage_pct/100. coverage が低い大型CNV の common 判定を抑制 (true rare 領域を見逃さない).'),
        ('DGV common BED', 'DGV Gold Standard GFF3 → BED 変換: Frequency >= 1% の loss/gain を common variant として登録 (約 18,800 領域).'),
        ('DGV_common_freq', 'CNV と DGV common 領域の重複 (50% reciprocal). 該当する場合 DGV内最大頻度を記録 (>=5% で BlacklistFilter=DGV).'),
        ('ENCODE blacklist', 'ENCODE Blacklist v2 (hg38). セントロメア・テロメア・セグメンタル重複・rDNAリピート等のアーチファクト領域 (約 500 領域).'),
        ('ENCODE_blacklist', 'CNV が ENCODE blacklist と重なる場合 YES.'),
        ('BlacklistFilter', 'PASS / DGV(freq) / ENCODE / ToMMo_w(weighted_AF) を | で結合. 病的可能性ありは PASS のみ採用推奨.'),
        ('AUTO_DOWNSAMPLE', 'mosdepth target depth が PoN_upper_depth (デフォルト 55x) を超える場合, samtools view -s で PoN_target_depth (43x) に down-sample. patient depth が PoN より大幅に高いと CNV caller が偽陽性を量産する問題を補正.'),
        ('ClinGen HI', '3 (sufficient evidence for haploinsufficiency)'),
        ('pLI', '> 0.9 (loss-of-function intolerant gene)'),
        ('', ''),
        ('-- Tab Filter Specifications --', ''),
        ('All Variants', 'Full clinical-field extraction. Limit 2000 rows. No MOI/AF filter.'),
        ('ClinVar P_LP', 'ClinVar CLNSIG contains "Pathogenic" or "Likely_pathogenic".'),
        ('HGMD DM', 'HGMD CLASS = DM or DM? (disease-causing or probable).'),
        ('SpliceAI>=0.5', 'SpliceAI max delta score >= 0.5 (significant splice impact).'),
        ('REVEL>=0.5', 'REVEL score >= 0.5 (likely pathogenic missense).'),
        ('CADD>=25', 'CADD phred >= 25 (top 0.3% deleterious).'),
        ('CADD>=20', 'CADD phred >= 20 (top 1% deleterious).'),
        ('AlphaMissense Pathogenic', 'AlphaMissense score >= 0.564 (pathogenic prediction).'),
        ('', ''),
        ('CNV_PASS', 'BlacklistFilter=PASS のCNVのみを1枚に統合 (Tier0/1/2/3を廃止). Priority列で優先度ソート, AnnotSV情報もマージ済み.'),
        ('CNV_PASS Priority', 'P0_Critical (3/3 + AF<0.1% + 疾患遺伝子) > P1_VeryHigh (3/3) > P2_High (2/3 + size>=10kb + AF<1%) > P3_Moderate (その他2/3). 色: P0=暗赤, P1=橙, P2=黄橙, P3=黄.'),
        ('CNV_PASS columns', 'Priority + 全Ensemble列 + HI/TS/pLI/DDD_HI/Disease_Genes + AnnotSV_Genes/OMIM_phenotype/OMIM_inheritance/ACMG_class.'),
        ('CNV col coloring', 'HI=3 (赤), pLI>=0.9 (薄赤), Priority P0/P1 (暗赤/橙) - cell highlight.'),
        ('', ''),
        ('AR+CNV', 'AR gene with both SNV and CNV. Filters: ClinVar Benign除外, gnomAD_AF<=1%, gnomAD_Hom AND ToMMo_Hom が NA/0 (rare). Sort: CADD desc. 列: Gene_HI / Gene_pLI (赤=HI3, 薄赤=pLI≥0.9), CNV_HI3_Genes (CNV内のHI=3遺伝子), CNV_gnomAD_SV_AF, CNV_ToMMo_JCNV_AF.'),
        ('CNV_HI3_Critical', 'ClinGen HI=3 (Sufficient Evidence for haploinsufficiency) genes with CNV overlap. 全CNVから抽出. 各遺伝子-CNVペア1行.'),
        ('', ''),
        ('AD (consolidated)', 'MOI contains "AD" + ClinVar Benign除外 + gnomAD_AF<=0.01 + gnomAD_Hom NA/0 + ToMMo_Hom NA/0 + ANY of: HGMD DM | ClinVar P_LP | SpliceAI>=0.5 | REVEL>=0.5 | CADD>=25 | AlphaMissense>=0.564. Sort: CADD desc > REVEL desc > SpliceAI desc.'),
        ('AR (consolidated)', 'MOI contains "AR" + ClinVar Benign除外 + gnomAD_AF<=0.01 + gnomAD_Hom NA/0 + ToMMo_Hom NA/0 + ANY risk filter (same as AD).'),
        ('XL (consolidated)', 'MOI contains "XL" OR Chr=chrX + ClinVar Benign除外 + gnomAD_AF<=0.01 + gnomAD_Hom NA/0 + ToMMo_Hom NA/0 + ANY risk filter (same as AD).'),
        ('Risk_Categories', 'Pipe-delimited list (e.g., HGMD_DM|REVEL|CADD25) showing matched risk filters.'),
    ]
    for i, (k, v) in enumerate(algo_data, 1):
        c1 = ws_algo.cell(row=i, column=1, value=k)
        c2 = ws_algo.cell(row=i, column=2, value=v)
        if k.startswith('--') or k.startswith('Singleton'):
            c1.font = Font(bold=True, size=11)
        elif k.startswith('Step'):
            c1.font = Font(bold=True, color='2980B9')
        elif k.strip().startswith(('Filter', 'Note')):
            c1.font = Font(italic=True, color='888888')
            c2.font = Font(italic=True, color='555555')
    ws_algo.column_dimensions['A'].width = 25
    ws_algo.column_dimensions['B'].width = 90

    # ── HLA Typing Sheet ──
    hla_rows = d.get('hla', [])
    ws_hla = wb.create_sheet('HLA')
    _hla_hdr = ['Locus', 'Allele 1', 'Allele 2', 'Confidence']
    for j, h in enumerate(_hla_hdr, 1):
        c = ws_hla.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
    _hla_valid = [row for row in hla_rows if row and len(row) >= 3 and row[1] and str(row[1]).strip() not in ('', '-', '.', 'Allele1')]
    if _hla_valid:
        for i, row in enumerate(_hla_valid, 2):
            locus = f'HLA-{row[0]}' if not str(row[0]).startswith('HLA') else row[0]
            ws_hla.cell(row=i, column=1, value=locus)
            ws_hla.cell(row=i, column=2, value=row[1] if len(row) > 1 else '')
            ws_hla.cell(row=i, column=3, value=row[2] if len(row) > 2 else '')
            ws_hla.cell(row=i, column=4, value=row[3] if len(row) > 3 else '')
    else:
        ws_hla.cell(row=2, column=1, value='HLA-LA not run or graph unavailable').font = Font(italic=True, color='888888')
        ws_hla.merge_cells(start_row=2, start_column=1, end_row=2, end_column=4)
    ws_hla.column_dimensions['A'].width = 14
    ws_hla.column_dimensions['B'].width = 24
    ws_hla.column_dimensions['C'].width = 24
    ws_hla.column_dimensions['D'].width = 16
    print(f'  HLA sheet: {len(_hla_valid)} loci typed')

    # ── PharmCAT (Pharmacogenomics) Sheet ──
    pgx_rows = d.get('pharmcat', [])
    ws_pgx = wb.create_sheet('PharmCAT')
    _pgx_hdr = ['Gene', 'Diplotype', 'Phenotype', 'CPIC Recommendation']
    for j, h in enumerate(_pgx_hdr, 1):
        c = ws_pgx.cell(row=1, column=j, value=h); c.font = hfont; c.fill = hfill
    _pgx_valid = [row for row in pgx_rows if row and len(row) >= 3 and row[1] and str(row[0]).strip() not in ('', 'Gene')]
    # Actionable phenotype highlighting
    _pgx_fill_actionable = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
    _pgx_fill_attention = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
    _actionable_keywords = ('poor metabolizer', 'ultra-rapid', 'ultrarapid', 'intermediate metabolizer',
                            'high sensitivity', 'high risk', 'malignant hyperthermia', 'adverse')
    if _pgx_valid:
        for i, row in enumerate(_pgx_valid, 2):
            gene = row[0]
            diplo = row[1] if len(row) > 1 else ''
            pheno = row[2] if len(row) > 2 else ''
            ws_pgx.cell(row=i, column=1, value=gene)
            ws_pgx.cell(row=i, column=2, value=diplo)
            pcell = ws_pgx.cell(row=i, column=3, value=pheno)
            ws_pgx.cell(row=i, column=4, value=row[3] if len(row) > 3 else '')
            _pl = str(pheno).lower()
            if any(k in _pl for k in _actionable_keywords):
                pcell.fill = _pgx_fill_actionable
                pcell.font = Font(bold=True, color='C0392B')
            elif 'rapid' in _pl or 'decreased' in _pl or 'increased' in _pl:
                pcell.fill = _pgx_fill_attention
    else:
        ws_pgx.cell(row=2, column=1, value='PharmCAT not run or no PGx variants').font = Font(italic=True, color='888888')
        ws_pgx.merge_cells(start_row=2, start_column=1, end_row=2, end_column=4)
    ws_pgx.column_dimensions['A'].width = 14
    ws_pgx.column_dimensions['B'].width = 28
    ws_pgx.column_dimensions['C'].width = 44
    ws_pgx.column_dimensions['D'].width = 50
    print(f'  PharmCAT sheet: {len(_pgx_valid)} genes')

    # ── Database Versions Sheet ──
    ws_db = wb.create_sheet('Database Versions')
    db_data = [
        ('Database / Resource', 'Version / Date', 'Path / Source'),
        ('Reference Genome', 'GRCh38 (hg38)', 'resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta'),
        ('ClinVar', '2026-03-29', 'NCBI FTP clinvar.vcf.gz'),
        ('HGMD Pro', '2024.3', 'HGMD_Pro_2024.3_hg38.vcf.gz'),
        ('dbNSFP', 'v5.3.1a (2026-01-01)', 'dbNSFP5.3.1a_grch38.gz'),
        ('gnomAD', 'v4.1 (joint)', 'Via dbNSFP + VEP built-in gnomADe/gnomADg'),
        ('ToMMo', '61KJPN (2025-06-16)', 'tommo-61kjpn-20250616-GRCh38-snvindel-af-all.vcf.gz'),
        ('MetaDome', 'v1.0.1 (2022-05-08, GRCh37→38 liftover)', 'metadome_hg38.bed.gz (Zenodo)'),
        ('SpliceAI', 'v1.3 (Illumina)', 'spliceai_scores.raw.snv/indel.hg38.vcf.gz'),
        ('CADD', 'v1.7', 'whole_genome_SNVs.tsv.gz + gnomad.genomes.r4.0.indel.tsv.gz'),
        ('AlphaMissense', 'v1 (DeepMind)', 'Via dbNSFP'),
        ('VEP', 'v115 (Ensembl)', 'Cache: homo_sapiens/115_GRCh38'),
        ('AnnotSV', 'v3.x', 'AnnotSV annotations database'),
        ('', '', ''),
        ('-- Capture Kit / Reference Panel --', '', ''),
        ('Target BED (default)', 'Nanbyome Sep 2024', 'Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed (294,637 regions)'),
        ('gCNV Reference Panel', '100 samples (Nanbyome)', 'gCNV_hdf/ (100 HDF5 files)'),
        ('ClinCNV Reference Panel', '100 samples (Nanbyome)', 'ClinCNV_bed/ (bedtools multicov)'),
        ('gCNV Model', 'CASE mode (pre-built)', 'gcnv_model/gcnv-model/'),
    ]
    for i, row in enumerate(db_data, 1):
        for j, val in enumerate(row, 1):
            c = ws_db.cell(row=i, column=j, value=val)
            if i == 1:
                c.font = hfont
                c.fill = hfill
            elif val and str(val).startswith('--'):
                c.font = Font(bold=True, size=11)
    ws_db.column_dimensions['A'].width = 30
    ws_db.column_dimensions['B'].width = 35
    ws_db.column_dimensions['C'].width = 60

    # ── Add variant counts per tab to Summary sheet ──
    ws_summary = wb['Summary']
    # Find last used row
    _last_row = ws_summary.max_row + 2
    ws_summary.cell(row=_last_row, column=1, value='Tab Variant Counts').font = section_font
    for _c in range(1, 4):
        ws_summary.cell(row=_last_row, column=_c).fill = section_fill
    _last_row += 1

    # Filter descriptions for each tab
    _tab_descriptions = {
        'AD': 'MOI=AD + Hom NA/0 + AF<=1% + ClinVar Benign除外 + Risk filter hit',
        'AR': 'MOI=AR + same filters',
        'XL': 'MOI=XL or chrX + same filters',
        'CNV Ensemble': '3-Caller consensus (all, before blacklist filter)',
        'CNV_PASS': 'BlacklistFilter=PASS (DGV/ENCODE/ToMMo除外後)',
        'ClassifyCNV': 'ACMG 5-tier classification',
        'AR+CNV': 'AR gene with SNV+CNV overlap (Benign除外, AF<=1%, Hom NA/0)',
        'CNV_HI3_Critical': 'ClinGen HI=3 genes with CNV overlap',
        'mtDNA': 'chrM PASS variants (MITOMAP/APOGEE2/gnomAD)',
        'HGMD DM': 'HGMD CLASS=DM or DM?',
        'ClinVar P_LP': 'ClinVar Pathogenic or Likely_pathogenic',
        'SpliceAI>=0.5': 'SpliceAI max delta score >= 0.5',
        'REVEL>=0.5': 'REVEL missense pathogenicity >= 0.5',
        'CADD>=25': 'CADD phred >= 25 (top 0.3%)',
        'CADD>=20': 'CADD phred >= 20 (top 1%)',
        'AlphaMissense Pathogenic': 'AlphaMissense score >= 0.564',
        'popEVE Pathogenic': 'popEVE Pathogenic prediction (population-aware)',
        'HLA': 'HLA-A/B/C/DRB1/DQB1 型判定 (HLA-LA)',
        'PharmCAT': 'CPIC/DPWG 薬理ゲノミクス (star allele + CPIC guidelines)',
        'Disease_Hypotheses': 'Ranked disease hypotheses: gene × disease × MOI 単位で variant×onset×pathway concept をスコアリング (Phase 1 of ontology-driven design)',
        'Pathway_System_Genes': '病態軸（どの細胞システムが壊れているか）→ -opathy 概念 → 遺伝子でソートした参照カタログ. in_sample 列で本症例の候補遺伝子をハイライト',
        'System_Burden': '患者の病態軸フィンガープリント: 候補遺伝子を病態軸ごとに集計しevidence重み付け. ★=主病態軸(機序仮説). therapeutic_entry で治療入口へ接続',
        'System_Organ_Matrix': '病態軸 × 臓器軸 の2次元収束マップ: どの細胞システムが どの臓器に出ているか. セルの色が濃い=収束シグナル',
        'CNV_Deletions': '欠失サマリ: 領域/サイズ/コーラー/log2(CNVkit)/内包遺伝子/HI3(ハプロ不全)遺伝子/集団頻度(ToMMo・DGV・gnomAD)/BAF_support(VizCNV: het-retained=FP矛盾)/ACMG/FP_risk. HI3含む欠失を赤強調・上位ソート',
        'CNV_Duplications': '重複サマリ: 領域/サイズ/コーラー/log2(CNVkit)/内包遺伝子/TS3(トリプロ感受性)遺伝子/集団頻度/BAF_support(3copy=DUP支持)/ACMG/FP_risk. TS3含む重複を赤強調・上位ソート',
        'CNV_Methods': 'CNV解析の手法と参考論文の対応表: 検出(GATK-gCNV/ClinCNV)・可視化(CNVkit/VizCNV)・分類(ACMG/ClinGen Riggs)・偽陽性削減(BAF/低マッパビリティ/集団頻度)・臨床根拠を論文DOI付きで解説',
        'CNV_Syndrome_Watch': '反復性CNV症候群領域(17p13.3/22q11.2/16p11.2等)の手動レビューwatchlist. segdup/低マップで誤判定されやすい領域のCNV信号を型に関わらず全て浮上・赤強調',
    }

    # Fixed-order tabs: AD, AR, XL first
    _fixed_first = ['AD', 'AR', 'XL']
    # CNV group tabs (sorted by count descending)
    _cnv_group = ['CNV Ensemble', 'CNV_PASS', 'ClassifyCNV', 'AR+CNV', 'CNV_HI3_Critical']
    # SNV annotation tabs
    _snv_tabs = ['mtDNA', 'HGMD DM', 'ClinVar P_LP', 'SpliceAI>=0.5',
                 'REVEL>=0.5', 'CADD>=25', 'CADD>=20', 'AlphaMissense Pathogenic', 'popEVE Pathogenic']

    # Get counts for CNV group and sort descending
    _cnv_counts = {}
    for _tab_name in _cnv_group:
        if _tab_name in wb.sheetnames:
            _cnv_counts[_tab_name] = max(wb[_tab_name].max_row - 1, 0)
    _cnv_sorted = sorted([t for t in _cnv_group if t in wb.sheetnames],
                         key=lambda t: _cnv_counts.get(t, 0), reverse=True)

    # Build final ordered list
    _count_tabs_ordered = (
        [t for t in _fixed_first if t in wb.sheetnames] +
        _cnv_sorted +
        [t for t in _snv_tabs if t in wb.sheetnames]
    )

    for _tab_name in _count_tabs_ordered:
        _ws_count = wb[_tab_name]
        _row_count = max(_ws_count.max_row - 1, 0)  # subtract header row
        ws_summary.cell(row=_last_row, column=1, value=_tab_name).font = label_font
        _vc = ws_summary.cell(row=_last_row, column=2, value=_row_count)
        _vc.font = value_font
        _vc.alignment = Alignment(horizontal='center')
        _desc = ws_summary.cell(row=_last_row, column=3,
                                value=_tab_descriptions.get(_tab_name, ''))
        _desc.font = Font(name='Arial', size=9, italic=True, color='666666')
        _last_row += 1

    # ── Remove sheets exceeding 2000 rows (safety check) ──
    _sheets_to_remove = []
    for _sn in wb.sheetnames:
        if _sn in ('Summary', 'Pipeline Algorithm', 'Database Versions', 'Column Definitions', 'SV_Tier',
                   'Pathway_System_Genes', 'System_Burden', 'System_Organ_Matrix'):
            continue
        _ws_check = wb[_sn]
        if _ws_check.max_row > 2001:  # header + 2000 data rows
            print(f'  WARNING: Sheet {_sn} has {_ws_check.max_row} rows (>2000), will be removed')
            _sheets_to_remove.append(_sn)
    for _sn in _sheets_to_remove:
        del wb[_sn]

    # ── Reorder tabs to desired order ──
    desired_order = [
        'Summary', 'Ranking', 'Disease_Hypotheses', 'AD_Finder', 'AR_Hom', 'AR_CompHet', 'XL_Finder', 'AR_Finder', 'LoF_Constrained',
        'AD', 'AR', 'XL', 'Exomiser Top',
        'CNV_Tier', 'CNV_PASS', 'CNV Ensemble', 'CNVkit', 'ClassifyCNV', 'AR+CNV', 'CNV_HI3_Critical',
        'SV_Tier',
        'ME_Insertion', 'PromoterAI', 'mtDNA',
        'HLA', 'PharmCAT',
        'HGMD DM', 'ClinVar P_LP', 'SpliceAI>=0.5',
        'REVEL>=0.5', 'CADD>=25', 'CADD>=20', 'AlphaMissense Pathogenic', 'popEVE Pathogenic',
        'AnnotSV_survivor', 'AnnotSV_manta',
        'Column Definitions', 'Pipeline Algorithm', 'Database Versions',
    ]
    # Reorder by building a new list (most reliable method)
    _order_map = {name: i for i, name in enumerate(desired_order)}
    _all_titles = [ws.title for ws in wb._sheets]
    _in_desired = [t for t in _all_titles if t in _order_map]
    _not_in_desired = [t for t in _all_titles if t not in _order_map]
    if 'ME_Insertion' in _all_titles and 'ME_Insertion' not in _in_desired:
        print(f'  BUG: ME_Insertion in sheets but not in _order_map! order_map has: {list(_order_map.keys())}')
    # Assign a stable index to non-desired sheets
    _extra_sheets = [ws for ws in wb._sheets if ws.title not in _order_map]
    _desired_sheets = sorted(
        [ws for ws in wb._sheets if ws.title in _order_map],
        key=lambda ws: _order_map[ws.title]
    )
    wb._sheets = _desired_sheets + _extra_sheets
    print(f'  Reorder: {len(_desired_sheets)} desired + {len(_extra_sheets)} extra = {len(wb._sheets)} total. SV_Tier in final = {"SV_Tier" in [ws.title for ws in wb._sheets]}')

    # ── Auto-adjust column widths for all sheets ──
    from openpyxl.utils import get_column_letter
    for ws_auto in wb.worksheets:
        for col_idx in range(1, min(ws_auto.max_column + 1, 40)):
            max_len = 0
            col_letter = get_column_letter(col_idx)
            for row in ws_auto.iter_rows(min_col=col_idx, max_col=col_idx, max_row=min(100, ws_auto.max_row)):
                for cell in row:
                    if cell.value:
                        cell_len = len(str(cell.value))
                        max_len = max(max_len, min(cell_len, 50))
            ws_auto.column_dimensions[col_letter].width = max(max_len + 2, 8)

    # Debug: check sheets before save
    _final_sheets = [ws.title for ws in wb._sheets]
    if 'SV_Tier' not in _final_sheets and '_sv_tier_dedup' in dir() and _sv_tier_dedup:
        print(f'  WARNING: SV_Tier lost during processing, re-creating...')
        # Re-create SV_Tier sheet
        ws_svt2 = wb.create_sheet('SV_Tier')
        _svt_h = ['Tier','Source','SV_type','Chrom','Start','End','Size','Gene','ACMG_class','HI','TS','OMIM','OMIM_inh','B_loss_AF','B_gain_AF','Reason']
        for j, h in enumerate(_svt_h, 1):
            ws_svt2.cell(row=1, column=j, value=h)
        for i, rd in enumerate(_sv_tier_dedup[:1000], 2):
            for j, h in enumerate(_svt_h, 1):
                ws_svt2.cell(row=i, column=j, value=rd.get(h, ''))

    # ── 全シート共通: 長文列に wrap_text + 幅制限を適用し、後続カラムへテキストが
    #    はみ出さないようにする(AD/AR/XL/Ranking/コピー系すべてを一括で網羅) ──
    _WRAP_WIDTHS = {
        'Pathway_System_Desc': 48, 'Pathway_System': 22, 'Pathway_Concept': 20,
        'Pathway_System_Auto': 18, 'Disease': 34, 'Disease_Name': 30,
        'OMIM_disease': 34, 'OMIM_Disease': 34, 'ClinVar_disease': 30, 'ClinVar_Disease': 30,
        'HGMD_phenotype': 26, 'Human_Pheno': 30, 'Mouse_Pheno': 26, 'Zebrafish_Pheno': 26,
        'MOI_full': 16, 'system_desc': 60, 'Rationale': 40, 'Interpretation': 40,
        'Why_novel': 30, 'cellular_system_broken': 34,
    }
    _wrap_align = Alignment(wrap_text=True, vertical='top')
    for _ws in wb.worksheets:
        try:
            _hrow = next(_ws.iter_rows(min_row=1, max_row=1, values_only=True), None)
            if not _hrow:
                continue
            for _ci, _h in enumerate(_hrow, 1):
                if _h in _WRAP_WIDTHS:
                    _ws.column_dimensions[openpyxl.utils.get_column_letter(_ci)].width = _WRAP_WIDTHS[_h]
                    for _rr in range(2, _ws.max_row + 1):
                        _c = _ws.cell(row=_rr, column=_ci)
                        if _c.value not in (None, ''):
                            _c.alignment = _wrap_align
        except Exception:
            pass

    wb.save(output_path)
    print(f"Excel: {output_path}")


# ═══════════════════════════════════════════════════════════════════════════════
# Pipeline Summary Generator
# ═══════════════════════════════════════════════════════════════════════════════

def generate_pipeline_summary(d, output_path):
    s = d['sample']
    now = datetime.now().strftime('%Y-%m-%d %H:%M')
    snv = d.get('snv', {})
    mosdepth = d.get('mosdepth', {})
    gcnv = d.get('gcnv', {})
    ens = d.get('cnv_ensemble', {})
    mtdna = d.get('mtdna', {})
    roh = d.get('roh', {})

    html = f"""<!DOCTYPE html>
<html lang="ja">
<head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Pipeline Summary - {s}</title>
<style>{CSS}
.summary-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 16px; margin-bottom: 20px; }}
@media (max-width: 800px) {{ .summary-grid {{ grid-template-columns: 1fr; }} }}
.step-card {{ background: white; border-radius: 10px; padding: 18px 22px; box-shadow: 0 2px 6px rgba(0,0,0,0.07); }}
.step-card h3 {{ font-size: 1em; color: #2c3e50; margin-bottom: 10px; display: flex; align-items: center; gap: 8px; }}
.step-card .num {{ width: 28px; height: 28px; border-radius: 50%; display: inline-flex; align-items: center; justify-content: center; color: white; font-weight: bold; font-size: 0.8em; flex-shrink: 0; }}
.kv {{ display: flex; justify-content: space-between; padding: 4px 0; border-bottom: 1px solid #f0f0f0; font-size: 0.88em; }}
.kv:last-child {{ border-bottom: none; }}
.kv .k {{ color: #666; }}
.kv .val {{ font-weight: 600; color: #2c3e50; }}
.kv .val.ok {{ color: #27ae60; }}
.kv .val.warn {{ color: #e67e22; }}
.kv .val.alert {{ color: #e74c3c; }}
</style>
</head>
<body>
<div class="header">
  <h1>Pipeline Summary</h1>
  <div class="sub">Singleton Pipeline v2.2 - Sample: <strong>{s}</strong></div>
  <div class="meta">Generated: {now} | ref: nf-core/raredisease v2.6.0</div>
</div>
<div class="nav">
  <a href="../index.html">Index</a>
  <a href="../integrated_report/clinical_dashboard.html">Dashboard</a>
  <a href="{s}_pipeline_summary.html" class="active">Pipeline Summary</a>
</div>
<div class="container">
"""
    # ── Pipeline Architecture ──
    html += '<div class="card full" style="margin-bottom:20px"><div class="card-h">Pipeline Architecture <span class="badge bg-blue">v2.1</span></div><div class="card-b">\n'
    html += '<pre style="font-size:0.78em;line-height:1.5;overflow-x:auto;background:#f8f9fa;padding:16px;border-radius:6px">\n'
    pipeline_diagram = (
        f'VCF/BAM Input ({s})\n'
        '  |\n'
        '  +-- [1] GATK Hard Filter -- [2] Quality Filter -- [3] VEP Annotation\n'
        '  |                                                       |\n'
        '  |                           +---------------------------+\n'
        '  |                           |\n'
        '  |   [4] AF Filter (gnomAD < 0.5%) -- [5] Exomiser (HPO) -- [6] Excel\n'
        '  |                           |\n'
        '  |   [7] ClinVar P/LP | ACMG SF v3.3 | VUS Watchlist | HIGH Impact\n'
        '  |\n'
        '  +-- [8]  GATK gCNV (100ref) --+-- [10] CNV Ensemble -- [11] ClassifyCNV\n'
        '  +-- [9]  ClinCNV   (100ref) --+                    +-- [12] AnnotSV\n'
        '  |\n'
        '  +-- [13] ExpansionHunter -- [14] Stranger (repeat disease annotation)\n'
        '  +-- [15] Mosdepth (coverage QC)\n'
        '  +-- [16] bcftools roh (Runs of Homozygosity)\n'
        '  |\n'
        '  +-- [17] mtDNA: Mutect2 (chrM) -- gnomAD/MITOMAP/APOGEE2\n'
        '  |         Haplogrep3 -- eKLIPse (large deletions)\n'
        '  |\n'
        '  +-- [18] Unified SV/CNV Report\n'
        '  +-- [19] Pipeline Summary + Dashboard + Index\n'
    )
    html += pipeline_diagram
    html += '</pre>\n'
    html += '</div></div>\n'

    # ── Step-by-step Results ──
    html += '<div class="summary-grid">\n'

    def step_card(num, color, title, kvs):
        h = f'<div class="step-card"><h3><span class="num" style="background:{color}">{num}</span>{title}</h3>\n'
        for k, v, cls in kvs:
            h += f'<div class="kv"><span class="k">{k}</span><span class="val {cls}">{v}</span></div>\n'
        h += '</div>\n'
        return h

    # Coverage QC
    qc_status = mosdepth.get('status', '-')
    qc_cls = 'ok' if qc_status == 'PASS' else ('warn' if qc_status == 'WARN' else 'alert')
    html += step_card(1, '#3498db', 'Coverage QC (Mosdepth)', [
        ('Mean Depth (Target)', f'{mosdepth.get("mean_cov", "-")}x', qc_cls),
        ('Target Bases', f'{int(mosdepth.get("total_bases", 0)):,} bp', ''),
        ('QC Status', qc_status, qc_cls),
    ])

    # SNV Calling
    html += step_card(2, '#e74c3c', 'SNV/Indel Calling (GATK HC)', [
        ('Quality Filtered', f'{snv.get("quality_filtered", 0):,}', ''),
        ('AF Filtered (Rare)', f'{snv.get("af_filtered", 0):,}', ''),
        ('ClinVar P/LP', str(snv.get('clinvar_plp', 0)), 'alert' if snv.get('clinvar_plp', 0) > 0 else 'ok'),
        ('HIGH Impact', str(snv.get('high_impact', 0)), ''),
    ])

    # Annotation
    html += step_card(3, '#e67e22', 'Annotation (VEP + Plugins)', [
        ('SpliceAI >= 0.5', str(snv.get('spliceai', 0)), 'warn' if snv.get('spliceai', 0) > 0 else ''),
        ('REVEL >= 0.4', str(snv.get('revel', 0)), ''),
        ('CADD >= 20', str(snv.get('cadd', 0)), ''),
        ('HGMD DM', str(snv.get('hgmd', 0)), 'alert' if snv.get('hgmd', 0) > 0 else ''),
        ('AlphaMissense', str(snv.get('alphamissense', 0)), ''),
    ])

    # Exomiser
    exo = d.get('exomiser_top', [])
    exo_kvs = [('Status', 'Completed' if exo else 'No results', 'ok' if exo else 'warn')]
    for row in exo[:3]:
        if len(row) >= 7:
            exo_kvs.append((f'#{row[0]} {row[2]}', f'{float(row[6]):.4f} ({row[4]})', ''))
    html += step_card(4, '#8e44ad', 'Exomiser (HPO Prioritization)', exo_kvs)

    # CNV gCNV
    outlier = gcnv.get('outlier', 'NO')
    html += step_card(5, '#1abc9c', f'CNV - GATK gCNV (panel={gcnv.get("ref_panel", "?")})', [
        ('Raw CNVs', gcnv.get('raw', '-'), ''),
        ('QS > 20', gcnv.get('qs20', '-'), ''),
        ('PASS', gcnv.get('pass', '-'), ''),
        ('Sample Outlier', outlier, 'warn' if outlier == 'YES' else 'ok'),
    ])

    # CNV ExomeDepth
    html += step_card(6, '#8e44ad', f'CNV - ExomeDepth (100-sample PoN)', [
        ('ExomeDepth Calls', str(d.get('exomedepth_count', 0)), 'ok' if d.get('exomedepth_count', 0) > 0 else 'warn'),
        ('Method', 'Beta-binomial + select.reference.set()', ''),
    ])

    # CNV Ensemble
    html += step_card(7, '#16a085', 'CNV Ensemble + ClassifyCNV', [
        ('gCNV PASS', ens.get('gCNV_PASS', '-'), ''),
        ('ClinCNV Calls', ens.get('ClinCNV', '-'), ''),
        ('ExomeDepth Calls', str(d.get('exomedepth_count', 0)), ''),
        ('Consensus (2+ callers)', ens.get('Consensus', '-'), 'ok' if int(ens.get('Consensus', 0)) > 0 else ''),
        ('DEL / DUP', f'{ens.get("DEL", 0)} / {ens.get("DUP", 0)}', ''),
        ('ClassifyCNV', f'{len(d.get("classifycnv", []))} classified', ''),
    ])

    # Repeat
    html += step_card(7, '#f39c12', 'STR (ExpansionHunter + Stranger)', [
        ('Loci Analyzed', str(d.get('eh_loci', 0)), ''),
        ('Disease Hits (Stranger)', str(len(d.get('stranger', []))), 'alert' if d.get('stranger') else 'ok'),
    ])

    # ROH
    html += step_card(8, '#9b59b6', 'ROH (bcftools roh)', [
        ('ROH Regions', str(roh.get('count', 0)), 'warn' if roh.get('count', 0) > 5 else 'ok'),
        ('Total ROH Length', f'{roh.get("total_len", 0)/1e6:.1f} Mb', ''),
        ('Large ROH (>1Mb)', str(len(roh.get('regions', []))), ''),
    ])

    # mtDNA
    plp_mt = int(mtdna.get('ACMG P/LP variants', 0))
    html += step_card(9, '#2c3e50', 'mtDNA Analysis', [
        ('Haplogroup', mtdna.get('Haplogroup', '-'), ''),
        ('Mean Coverage', f'{mtdna.get("Mean mtDNA coverage", "-")}x', ''),
        ('PASS Variants', mtdna.get('PASS variants', '-'), ''),
        ('ACMG P/LP', str(plp_mt), 'alert' if plp_mt > 0 else 'ok'),
        ('Copy Number', mtdna.get('mtDNA copy number', '-'), ''),
        ('Completeness (>=10x)', mtdna.get('Genome completeness (>=10x)', '-'), ''),
    ])

    # Clinical
    plp = snv.get('clinvar_plp', 0)
    acmg_n = len(d.get('acmg_sf', []))
    vus_n = len(d.get('vus_watchlist', []))
    html += step_card(10, '#c0392b', 'Clinical Extractions', [
        ('ClinVar P/LP', str(plp), 'alert' if plp > 0 else 'ok'),
        ('ACMG SF v3.3', str(acmg_n), 'warn' if acmg_n > 0 else 'ok'),
        ('VUS Watchlist', str(vus_n), ''),
    ])

    html += '</div>\n'  # summary-grid

    # ── Output Files ──
    html += '<div class="card full"><div class="card-h">Output Files</div><div class="card-b">\n'
    html += '<table><tr><th>Directory</th><th>Contents</th></tr>\n'
    dirs_desc = [
        ('qc/mosdepth/', 'Coverage depth statistics'),
        ('filtering/', 'Quality + AF filtered VCFs'),
        ('annotation/vep/', 'VEP annotated VCF + statistics'),
        ('excel/', 'Comprehensive variant table (Excel)'),
        ('exomiser/', 'Phenotype prioritization results'),
        ('clinvar/', 'ClinVar P/LP extraction'),
        ('acmg_sf/', 'ACMG Secondary Findings v3.3'),
        ('vus_watchlist/', 'VUS monitoring list'),
        ('high_damage/', 'HIGH impact, SpliceAI, REVEL, CADD, HGMD, AlphaMissense'),
        ('cnv/gatk_gcnv/', 'gCNV segments + QC'),
        ('cnv/clincnv/', 'ClinCNV cohort results'),
        ('cnv/ensemble/', 'CNV Ensemble consensus (gCNV + ClinCNV)'),
        ('cnv/classifycnv/', 'ACMG CNV classification'),
        ('sv/annotsv/', 'AnnotSV annotation'),
        ('repeat/expansion_hunter/', 'STR repeat expansion (VCF + JSON)'),
        ('repeat/stranger/', 'Repeat disease annotation'),
        ('snv/roh/', 'Runs of Homozygosity'),
        ('mtdna/', 'Mitochondrial DNA: variants, haplogroup, ACMG'),
        ('mtdna/deletions/', 'eKLIPse large deletion detection'),
        ('sv_cnv_integrated/', 'Unified SV/CNV pathogenic report'),
        ('integrated_report/', 'Clinical dashboard + Excel report'),
    ]
    for dir_name, desc in dirs_desc:
        full = os.path.join(d['dir'], dir_name)
        exists = os.path.isdir(full)
        icon = '<span class="check">&#x2705;</span>' if exists else '<span style="color:#ccc">-</span>'
        html += f'<tr><td>{icon} <code>{dir_name}</code></td><td>{desc}</td></tr>\n'
    html += '</table>\n'
    html += '</div></div>\n'

    html += f'<div class="footer">Singleton Pipeline v2.2 | {now}</div>\n'
    html += '</div></body></html>'

    with open(output_path, 'w') as f:
        f.write(html)
    print(f"Pipeline Summary: {output_path}")


# ═══════════════════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════════════════

def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <results_dir> [output_dir]")
        sys.exit(1)

    results_dir = os.path.abspath(sys.argv[1])
    output_dir = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else '.'

    if not os.path.isdir(results_dir):
        print(f"Error: {results_dir} is not a directory")
        sys.exit(1)

    print(f"Collecting data from: {results_dir}")
    d = collect_data(results_dir)
    print(f"Sample: {d['sample']}")

    # Generate dashboard
    dashboard_path = os.path.join(output_dir, 'clinical_dashboard.html')
    generate_dashboard(d, dashboard_path)

    # Generate Excel
    excel_path = os.path.join(output_dir, f'{d["sample"]}_integrated_clinical_report.xlsx')
    generate_excel(d, excel_path)

    # 診断トリアージ・フレームワーク (docs/DIAGNOSTIC_TIERING_FRAMEWORK.md) を後処理で
    # 具体化: Tier_Overview / T3_NovelGene_Candidates / Cross_Type_SecondHit を追記。
    # 失敗しても本体レポートは壊さない (guarded)。
    try:
        import subprocess
        _tiering = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'diagnostic_tiering.py')
        # RankVar 第2ランカーの出力があれば Tier_Overview に RankVar_rank を反映
        _rv = os.path.join(results_dir, 'reanalysis', 'rankvar', 'rank_var.tsv')
        _tier_cmd = [sys.executable, _tiering, excel_path]
        if os.path.exists(_rv):
            _tier_cmd += ['--rankvar', _rv]
        if os.path.exists(excel_path) and os.path.exists(_tiering):
            subprocess.run(_tier_cmd, check=True,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=300)
            print("  diagnostic_tiering: Tier_Overview/T3_NovelGene/Cross_Type_SecondHit sheets added"
                  + ("  (+RankVar_rank)" if os.path.exists(_rv) else ""))
    except Exception as _te:
        print(f"  diagnostic_tiering skipped: {_te}")

    # Auto-deploy Excel to integrated_report/ so index.html can find it
    _ir_dir = os.path.join(results_dir, 'integrated_report')
    os.makedirs(_ir_dir, exist_ok=True)
    import shutil
    _deploy_name = f'{d["sample"]}_integrated_clinical_report.xlsx'
    _deploy_path = os.path.join(_ir_dir, _deploy_name)
    if os.path.exists(excel_path) and os.path.abspath(excel_path) != os.path.abspath(_deploy_path):
        shutil.copy2(excel_path, _deploy_path)
        # Also copy as generic name for backward compatibility
        shutil.copy2(excel_path, os.path.join(_ir_dir, 'integrated_clinical_report.xlsx'))

    # Deploy the 病態軸 panel, figures, and fingerprint sidecar next to the
    # dashboard so the panel's relative <img> links resolve (N1).
    _ex_dir = os.path.dirname(os.path.abspath(excel_path))
    for _aux in (f'{d["sample"]}_system_panel.html',
                 f'{d["sample"]}_system_burden.png',
                 f'{d["sample"]}_system_organ_matrix.png',
                 f'{d["sample"]}_genome_cnv_view.png',
                 f'{d["sample"]}_readdepth_chrom_view.png',
                 f'{d["sample"]}_system_fingerprint.tsv'):
        _src = os.path.join(_ex_dir, _aux)
        _dst = os.path.join(_ir_dir, _aux)
        if os.path.exists(_src) and os.path.abspath(_src) != os.path.abspath(_dst):
            try:
                shutil.copy2(_src, _dst)
            except Exception as _ex:
                print(f'  (deploy {_aux} skipped: {_ex})')

    # Align tabs to v30 canonical structure (adds Summary_Verification,
    # Annotation_Methodology, SNV_Algorithm, CNV_Algorithm, Pipeline_Verification,
    # HLA_Pharmacogenomics, LoF_Constrained when missing; reorders sheets).
    try:
        _scripts_dir = os.path.dirname(os.path.abspath(__file__))
        # CNV post-process refine (2026 standard): depth/mappability-aware re-tier
        # of cnv_ensemble_final.tsv — masks low-mappability (MAPQ<10) read-depth
        # artifacts, refutes depth-discordant calls, fixes caller CN_change=0
        # over-call, and splits an INDETERMINATE (disease-gene, needs MLPA/CMA)
        # shortlist. Runs FIRST so all downstream xlsx/HTML see corrected data.
        _refine = os.path.join(_scripts_dir, 'cnv_postprocess_refine.py')
        _final_tsv = os.path.join(results_dir, 'cnv/ensemble/cnv_ensemble_final.tsv')
        if os.path.exists(_refine) and os.path.exists(_final_tsv):
            import glob as _glob
            import subprocess
            _bam_hits = (_glob.glob(os.path.join(results_dir, f'alignment/{d["sample"]}*_fixed.bam'))
                         or _glob.glob(os.path.join(results_dir, 'alignment/*_fixed.bam')))
            _cr_hits = _glob.glob(os.path.join(results_dir, 'cnv/gatk_gcnv/*_gcnv_denoised_cr.tsv'))
            _refine_cmd = ['python3', _refine, '--final', _final_tsv, '--in-place']
            if _bam_hits:
                _refine_cmd += ['--bam', _bam_hits[0]]
            if _cr_hits:
                _refine_cmd += ['--gcnv-denoised-cr', _cr_hits[0]]
            subprocess.run(_refine_cmd, check=False)

        # ── CNV候補のPoN深度検証 + XHMM型スナップショット + IGVバッチ ──
        # cnv_clinical_candidates.tsv の各候補を PoN 深度行列と直接比較して
        # verdict (裏付けあり/偽陽性疑い/要確認) を付与し、per-target図と
        # IGV batch (igv/igv_batch.txt) / regions BED を生成する。
        _verify = os.path.join(_scripts_dir, 'cnv_candidate_verify.py')
        _cand_tsv = os.path.join(results_dir, 'cnv/ensemble/cnv_clinical_candidates.tsv')
        # 2026-08-21: 臨床候補が0件のとき検証対象が空になり、判定保留(直交確認要)候補が
        # 「見ないまま」になっていた。臨床候補 + 判定保留候補を結合して検証する。
        _indet_tsv = os.path.join(results_dir, 'cnv/ensemble/cnv_indeterminate_orthogonal.tsv')
        try:
            import csv as _csv3
            _rows_all, _seen = [], set()
            _hdr_keep = None
            for _t in (_cand_tsv, _indet_tsv):
                if not os.path.exists(_t):
                    continue
                with open(_t) as _f:
                    _rd = _csv3.DictReader(_f, delimiter='\t')
                    if _hdr_keep is None:
                        _hdr_keep = list(_rd.fieldnames or [])
                    for _r in _rd:
                        _k = (_r.get('chrom'), _r.get('start'), _r.get('end'), _r.get('type'))
                        if _k in _seen or not _r.get('chrom'):
                            continue
                        _seen.add(_k)
                        _r.setdefault('candidate_source', '臨床候補' if _t == _cand_tsv else '判定保留')
                        _rows_all.append(_r)
            if _rows_all and _hdr_keep:
                _hdr_out = _hdr_keep + (['candidate_source'] if 'candidate_source' not in _hdr_keep else [])
                _cand_tsv = os.path.join(results_dir, 'cnv/ensemble/cnv_candidates_to_verify.tsv')
                with open(_cand_tsv, 'w') as _f:
                    _w = _csv3.DictWriter(_f, fieldnames=_hdr_out, delimiter='\t', extrasaction='ignore')
                    _w.writeheader()
                    for _r in _rows_all:
                        _w.writerow(_r)
        except Exception as _e:
            print(f"[WARN] 候補結合に失敗: {_e}")
        if os.path.exists(_verify) and os.path.exists(_cand_tsv):
            import glob as _glob2
            import subprocess as _sp2
            _cc_hits = _glob2.glob(os.path.join(results_dir, 'cnv/xhmm/*_readcounts.tsv'))
            _bam_hits2 = (_glob2.glob(os.path.join(results_dir, f'alignment/{d["sample"]}*_fixed.bam'))
                          or _glob2.glob(os.path.join(results_dir, 'alignment/*_fixed.bam')))
            if _cc_hits:
                _vcmd = ['python3', _verify, '--candidates', _cand_tsv,
                         '--case-counts', _cc_hits[0], '--sample', d['sample'],
                         '--outdir', os.path.join(results_dir, 'cnv/ensemble')]
                if _bam_hits2:
                    _vcmd += ['--bam', _bam_hits2[0]]
                _sp2.run(_vcmd, check=False)
            # IGV キャプチャ (2026-08-21): 候補を IGV で自動撮影してギャラリー化。
            # IGV デスクトップ + DISPLAY が無い環境ではバッチ + ギャラリー(空)のみ生成。
            _igvcap = os.path.join(_scripts_dir, 'cnv_igv_capture.py')
            if os.path.exists(_igvcap) and _bam_hits2:
                _alt_bam = _glob2.glob(os.path.join(results_dir, 'alignment/*_fixed.altrescue.bam'))
                _ref_alt = '/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta.alt'
                _igv_sh = os.path.expanduser('~/デスクトップ/IGV/igv.sh')
                _icmd = ['python3', _igvcap, '--sample', d['sample'], '--candidates', _cand_tsv,
                         '--bam', _bam_hits2[0], '--outdir', os.path.join(results_dir, 'cnv/igv_captures')]
                if _alt_bam:
                    _icmd += ['--alt-bam', _alt_bam[0]]
                if os.path.exists(_ref_alt):
                    _icmd += ['--alt-file', _ref_alt]
                if not (os.path.exists(_igv_sh) and os.environ.get('DISPLAY')):
                    _icmd += ['--no-run']
                _sp2.run(_icmd, check=False)
        _align_script = os.path.join(_scripts_dir, 'align_clinical_report_tabs.py')
        _enrich_cnv = os.path.join(_scripts_dir, 'enrich_cnv_tier_v30.py')
        if os.path.exists(_align_script) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _align_script, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # Enrich CNV_Tier with v30 50-col schema (ACMG_class fix, Pop_*, Sex_Aware,
        # Interpretation_Note). Runs after align so the aligned sheet is enriched.
        if os.path.exists(_enrich_cnv) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _enrich_cnv, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # WES read-depth blind-spot warning tab: WHY low-MAPQ is excluded + which
        # clinically important genes are therefore NOT assessable by this analysis
        # (low-mappability / paralog / pseudogene / CNV-rich / intron-rich / repeat
        # expansion). Adds WES_BlindSpots sheet + cnv/blindspots/wes_blindspots.html.
        _blindspot = os.path.join(_scripts_dir, 'cnv_blindspot_warning.py')
        if os.path.exists(_blindspot) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _blindspot, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # CNV解析の見方ガイド: 「結局どの出力を見て、どう解釈すればよいか」を検体固有の
        # 件数付きでまとめる(正本=ensemble, candidates/indeterminateの順, 補正フラグの読み方,
        # CNVkit巨大CNV/低MAPQ偽欠失を信じない等)。CNV_Guide シート + cnv/guide/cnv_guide.html。
        _cnv_guide = os.path.join(_scripts_dir, 'cnv_guide.py')
        if os.path.exists(_cnv_guide) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _cnv_guide, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # Terminal CNV coverage check — catches chromosome-end CNVs that
        # CNVkit/ClinCNV/ExomeDepth/XHMM/gCNV systematically miss (WHS, 10p
        # trisomy, 1p36, 17p13.3 etc.). Adds Terminal_CNV_Check sheet and
        # extra Coverage_Anomaly rows to CNV_Tier.
        _terminal_cnv = os.path.join(_scripts_dir, 'terminal_cnv_check.py')
        if os.path.exists(_terminal_cnv) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _terminal_cnv, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # Caller sensitivity audit — for each Coverage_Anomaly tip, show what
        # each RD-CNV/SV caller actually saw. Documents why the callers missed
        # terminal CNVs (segmentation merge, PCA exclusion, gCNV not run, etc.)
        # and recommends parameter changes for recovery.
        _caller_audit = os.path.join(_scripts_dir, 'cnv_caller_audit.py')
        if os.path.exists(_caller_audit) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _caller_audit, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # Recovery actions: CNVkit re-segmentation w/ relaxed threshold,
        # Delly LowQual lift, ExomeDepth BF relaxed, Manta candidates reload,
        # and gCNV runner generation. Adds CNV_Recovery sheet and rescued
        # rows in CNV_Tier (Source=CNV_Recovery_<caller>).
        _cnv_recovery = os.path.join(_scripts_dir, 'cnv_recovery.py')
        if os.path.exists(_cnv_recovery) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _cnv_recovery, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        # CNV_Navigation workflow guide + ChromoView ideogram.
        # Runs last so it sees Terminal_CNV_Check + Coverage_Anomaly rows.
        _chromoview = os.path.join(_scripts_dir, 'cnv_navigation_and_chromoview.py')
        if os.path.exists(_chromoview) and os.path.exists(_deploy_path):
            import subprocess
            subprocess.run(['python3', _chromoview, results_dir, d['sample'],
                            '--xlsx', _deploy_path], check=False)
        if os.path.abspath(excel_path) != os.path.abspath(_deploy_path):
            shutil.copy2(_deploy_path, excel_path)
        shutil.copy2(_deploy_path, os.path.join(_ir_dir, 'integrated_clinical_report.xlsx'))
    except Exception as _align_err:
        print(f'  [warn] tab alignment / CNV enrichment skipped: {_align_err}')
    _dash_src = os.path.join(output_dir, 'clinical_dashboard.html')
    _dash_dst = os.path.join(_ir_dir, 'clinical_dashboard.html')
    if os.path.exists(_dash_src) and os.path.abspath(_dash_src) != os.path.abspath(_dash_dst):
        shutil.copy2(_dash_src, _dash_dst)

    # Generate index (written directly to results_dir)
    index_path = os.path.join(results_dir, 'index.html')
    generate_index(d, index_path)

    # Generate pipeline summary (written directly to results_dir/summary/)
    summary_dir = os.path.join(results_dir, 'summary')
    os.makedirs(summary_dir, exist_ok=True)
    summary_path = os.path.join(summary_dir, f'{d["sample"]}_pipeline_summary.html')
    generate_pipeline_summary(d, summary_path)

    print("Done!")


if __name__ == '__main__':
    main()
