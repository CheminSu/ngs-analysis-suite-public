#!/usr/bin/env python3
"""
SV/CNV/Repeat/Mosaic/mtDNA 統合トリオ解析・病因バリアント同定スクリプト

トリオ (proband, father, mother) の各種構造変異解析結果を統合し、
病因バリアント候補を優先度付きで一元的なExcelレポートに出力する。

Usage:
    python unified_sv_cnv_analysis.py --results-dir /path/to/results/SAMPLE01 \
        --output /path/to/output/unified_pathogenic_report.xlsx
"""

import sys
import os
import json
import gzip
import argparse
from pathlib import Path
from datetime import datetime
from collections import defaultdict

import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

# ─── Excel styling ───────────────────────────────────────────────────────
HEADER_FILL = PatternFill(start_color="2C3E50", end_color="2C3E50", fill_type="solid")
HEADER_FONT = Font(name="Arial", size=11, bold=True, color="FFFFFF")
ALERT_FILL = PatternFill(start_color="FADBD8", end_color="FADBD8", fill_type="solid")
DENOVO_FILL = PatternFill(start_color="F1948A", end_color="F1948A", fill_type="solid")
DISEASE_FILL = PatternFill(start_color="F9E79F", end_color="F9E79F", fill_type="solid")
GOOD_FILL = PatternFill(start_color="D5F5E3", end_color="D5F5E3", fill_type="solid")
LIGHT_GRAY = PatternFill(start_color="F2F3F4", end_color="F2F3F4", fill_type="solid")
THIN_BORDER = Border(
    left=Side(style="thin"), right=Side(style="thin"),
    top=Side(style="thin"), bottom=Side(style="thin")
)

# ─── Disease gene database (from annotate_sv_cnv.py) ────────────────────
KNOWN_DISEASE_GENES = {
    'TP53': {'disease': 'Li-Fraumeni syndrome', 'mechanism': 'Tumor suppressor'},
    'BRCA1': {'disease': 'Breast/Ovarian cancer', 'mechanism': 'DNA repair'},
    'BRCA2': {'disease': 'Breast/Ovarian cancer', 'mechanism': 'DNA repair'},
    'PTEN': {'disease': 'Cowden syndrome', 'mechanism': 'Tumor suppressor'},
    'APC': {'disease': 'Familial adenomatous polyposis', 'mechanism': 'Tumor suppressor'},
    'RB1': {'disease': 'Retinoblastoma', 'mechanism': 'Tumor suppressor'},
    'VHL': {'disease': 'Von Hippel-Lindau disease', 'mechanism': 'Tumor suppressor'},
    'NF1': {'disease': 'Neurofibromatosis type 1', 'mechanism': 'Tumor suppressor'},
    'NF2': {'disease': 'Neurofibromatosis type 2', 'mechanism': 'Tumor suppressor'},
    'MLH1': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair'},
    'MSH2': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair'},
    'MSH6': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair'},
    'PMS2': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair'},
    'MYH7': {'disease': 'Hypertrophic cardiomyopathy', 'mechanism': 'Sarcomere protein'},
    'MYBPC3': {'disease': 'Hypertrophic cardiomyopathy', 'mechanism': 'Sarcomere protein'},
    'TNNT2': {'disease': 'Hypertrophic cardiomyopathy', 'mechanism': 'Sarcomere protein'},
    'LMNA': {'disease': 'Dilated cardiomyopathy', 'mechanism': 'Nuclear envelope'},
    'SCN5A': {'disease': 'Long QT/Brugada syndrome', 'mechanism': 'Ion channel'},
    'KCNQ1': {'disease': 'Long QT syndrome', 'mechanism': 'Ion channel'},
    'HTT': {'disease': 'Huntington disease', 'mechanism': 'Repeat expansion'},
    'PARK2': {'disease': 'Parkinson disease', 'mechanism': 'Ubiquitin ligase'},
    'PINK1': {'disease': 'Parkinson disease', 'mechanism': 'Mitochondrial kinase'},
    'DMD': {'disease': 'Duchenne/Becker muscular dystrophy', 'mechanism': 'Structural protein'},
    'SMN1': {'disease': 'Spinal muscular atrophy', 'mechanism': 'RNA processing'},
    'CFTR': {'disease': 'Cystic fibrosis', 'mechanism': 'Ion channel'},
    'HBB': {'disease': 'Sickle cell/Thalassemia', 'mechanism': 'Hemoglobin'},
    'F8': {'disease': 'Hemophilia A', 'mechanism': 'Coagulation factor'},
    'MECP2': {'disease': 'Rett syndrome', 'mechanism': 'Transcription regulator'},
    'SCN1A': {'disease': 'Dravet syndrome', 'mechanism': 'Ion channel'},
    'TSC1': {'disease': 'Tuberous sclerosis', 'mechanism': 'Tumor suppressor'},
    'TSC2': {'disease': 'Tuberous sclerosis', 'mechanism': 'Tumor suppressor'},
    'FGFR3': {'disease': 'Achondroplasia', 'mechanism': 'Growth factor receptor'},
    'PKD1': {'disease': 'Polycystic kidney disease', 'mechanism': 'Mechanosensor'},
    'PKD2': {'disease': 'Polycystic kidney disease', 'mechanism': 'Ion channel'},
    'DYNC1H1': {'disease': 'Neurodevelopmental disorder', 'mechanism': 'Motor protein'},
    'FOXG1': {'disease': 'FOXG1 syndrome', 'mechanism': 'Transcription factor'},
    'CDKL5': {'disease': 'CDKL5 deficiency disorder', 'mechanism': 'Kinase'},
    'STXBP1': {'disease': 'Epileptic encephalopathy', 'mechanism': 'Synaptic vesicle'},
    'KCNQ2': {'disease': 'Neonatal epilepsy', 'mechanism': 'Ion channel'},
    'SLC6A1': {'disease': 'Myoclonic-atonic epilepsy', 'mechanism': 'Transporter'},
    'GABRA1': {'disease': 'Epilepsy', 'mechanism': 'Neurotransmitter receptor'},
    'GABRG2': {'disease': 'Epilepsy/Febrile seizures', 'mechanism': 'Neurotransmitter receptor'},
    'ARX': {'disease': 'West syndrome/Lissencephaly', 'mechanism': 'Transcription factor'},
    'KCNA2': {'disease': 'Epileptic encephalopathy', 'mechanism': 'Ion channel'},
    'SCN2A': {'disease': 'Epileptic encephalopathy', 'mechanism': 'Ion channel'},
    'SCN8A': {'disease': 'Epileptic encephalopathy', 'mechanism': 'Ion channel'},
    'ARID1B': {'disease': 'Coffin-Siris syndrome', 'mechanism': 'Chromatin remodeling'},
    'KMT2A': {'disease': 'Wiedemann-Steiner syndrome', 'mechanism': 'Histone methyltransferase'},
    'CHD2': {'disease': 'Epileptic encephalopathy', 'mechanism': 'Chromatin remodeling'},
    'SYNGAP1': {'disease': 'Intellectual disability/Epilepsy', 'mechanism': 'Synaptic signaling'},
    'GRIN2A': {'disease': 'Epilepsy-aphasia spectrum', 'mechanism': 'Glutamate receptor'},
    'GRIN2B': {'disease': 'West syndrome/ID', 'mechanism': 'Glutamate receptor'},
    'DNM1': {'disease': 'Epileptic encephalopathy', 'mechanism': 'GTPase'},
    'WDR45': {'disease': 'BPAN', 'mechanism': 'Autophagy'},
    'PCDH19': {'disease': 'Epilepsy in females', 'mechanism': 'Cell adhesion'},
    'UBE3A': {'disease': 'Angelman syndrome', 'mechanism': 'Ubiquitin ligase'},
    'SNRPN': {'disease': 'Prader-Willi syndrome', 'mechanism': 'RNA processing'},
}

# Pathogenic CNV regions (from annotate_sv_cnv.py)
PATHOGENIC_CNV_REGIONS = {
    'chr22:18900000-21900000': 'DiGeorge syndrome (22q11.2 del)',
    'chr15:23600000-28500000': 'Prader-Willi/Angelman syndrome',
    'chr7:72700000-74200000': 'Williams-Beuren syndrome',
    'chr5:15000000-15500000': 'Cri-du-chat syndrome',
    'chr17:16500000-20200000': 'Smith-Magenis syndrome',
    'chr17:34500000-36100000': 'Charcot-Marie-Tooth (17p12 dup)',
    'chr22:28600000-30200000': 'Neurofibromatosis type 2',
    'chr1:143000000-148700000': '1q21.1 microdel/dup syndrome',
    'chr16:29500000-30200000': '16p11.2 deletion syndrome',
    'chr3:319000-375000': '3p deletion syndrome',
    'chr15:30900000-33400000': '15q13.3 microdeletion',
    'chr1:145000000-147000000': '1q21.1 recurrent del/dup',
    'chr2:148500000-149100000': '2q23.1 microdeletion (MBD5)',
    'chr17:29100000-30300000': '17q12 deletion syndrome',
    'chr8:8000000-12000000': '8p23.1 deletion syndrome',
}

# Repeat expansion pathogenic thresholds
REPEAT_THRESHOLDS = {
    'HTT': {'gene': 'HTT', 'disease': 'Huntington disease', 'unit': 'CAG', 'normal_max': 35, 'premutation': 39, 'pathogenic': 40},
    'FMR1': {'gene': 'FMR1', 'disease': 'Fragile X syndrome', 'unit': 'CGG', 'normal_max': 44, 'premutation': 200, 'pathogenic': 200},
    'DMPK': {'gene': 'DMPK', 'disease': 'Myotonic dystrophy type 1', 'unit': 'CTG', 'normal_max': 34, 'premutation': 49, 'pathogenic': 50},
    'ATXN1': {'gene': 'ATXN1', 'disease': 'SCA1', 'unit': 'TGC', 'normal_max': 35, 'premutation': 44, 'pathogenic': 45},
    'ATXN2': {'gene': 'ATXN2', 'disease': 'SCA2', 'unit': 'GCT', 'normal_max': 31, 'premutation': 34, 'pathogenic': 35},
    'ATXN3': {'gene': 'ATXN3', 'disease': 'SCA3/MJD', 'unit': 'GCT', 'normal_max': 44, 'premutation': 54, 'pathogenic': 55},
    'ATXN7': {'gene': 'ATXN7', 'disease': 'SCA7', 'unit': 'GCC', 'normal_max': 19, 'premutation': 36, 'pathogenic': 37},
    'ATXN10': {'gene': 'ATXN10', 'disease': 'SCA10', 'unit': 'ATTCT', 'normal_max': 29, 'premutation': 799, 'pathogenic': 800},
    'C9ORF72': {'gene': 'C9ORF72', 'disease': 'ALS/FTD', 'unit': 'GGCCCC', 'normal_max': 23, 'premutation': 29, 'pathogenic': 30},
    'FXN': {'gene': 'FXN', 'disease': 'Friedreich ataxia', 'unit': 'GAA', 'normal_max': 33, 'premutation': 65, 'pathogenic': 66},
    'AR': {'gene': 'AR', 'disease': 'SBMA (Kennedy)', 'unit': 'GCA', 'normal_max': 36, 'premutation': 37, 'pathogenic': 38},
    'ATN1': {'gene': 'ATN1', 'disease': 'DRPLA', 'unit': 'CAG', 'normal_max': 35, 'premutation': 47, 'pathogenic': 48},
    'CACNA1A': {'gene': 'CACNA1A', 'disease': 'SCA6', 'unit': 'GCT', 'normal_max': 18, 'premutation': 19, 'pathogenic': 20},
    'PPP2R2B': {'gene': 'PPP2R2B', 'disease': 'SCA12', 'unit': 'GCT', 'normal_max': 32, 'premutation': 42, 'pathogenic': 43},
    'TBP': {'gene': 'TBP', 'disease': 'SCA17', 'unit': 'GCA', 'normal_max': 40, 'premutation': 48, 'pathogenic': 49},
    'RFC1': {'gene': 'RFC1', 'disease': 'CANVAS', 'unit': 'AARRG', 'normal_max': 11, 'premutation': 399, 'pathogenic': 400},
    'CNBP': {'gene': 'CNBP', 'disease': 'Myotonic dystrophy type 2', 'unit': 'CCTG', 'normal_max': 26, 'premutation': 74, 'pathogenic': 75},
    'PHOX2B': {'gene': 'PHOX2B', 'disease': 'CCHS', 'unit': 'GCN', 'normal_max': 20, 'premutation': 24, 'pathogenic': 25},
    'AFF2': {'gene': 'AFF2', 'disease': 'FRAXE intellectual disability', 'unit': 'GCC', 'normal_max': 25, 'premutation': 200, 'pathogenic': 200},
    'NOP56': {'gene': 'NOP56', 'disease': 'SCA36', 'unit': 'GGCCTG', 'normal_max': 14, 'premutation': 649, 'pathogenic': 650},
    'PABPN1': {'gene': 'PABPN1', 'disease': 'OPMD', 'unit': 'GCN', 'normal_max': 10, 'premutation': 11, 'pathogenic': 12},
}

# Known pathogenic mtDNA positions
KNOWN_MTDNA_PATHOGENIC = {
    3243: {'disease': 'MELAS/Diabetes/Deafness', 'change': 'A>G'},
    8344: {'disease': 'MERRF', 'change': 'A>G'},
    1555: {'disease': 'Aminoglycoside-induced deafness', 'change': 'A>G'},
    8993: {'disease': 'NARP/Leigh syndrome', 'change': 'T>G/T>C'},
    3460: {'disease': 'LHON', 'change': 'G>A'},
    11778: {'disease': 'LHON', 'change': 'G>A'},
    14484: {'disease': 'LHON', 'change': 'T>C'},
    7445: {'disease': 'Sensorineural deafness', 'change': 'A>G'},
    14459: {'disease': 'LHON + dystonia', 'change': 'G>A'},
    10191: {'disease': 'Leigh syndrome', 'change': 'T>C'},
    13513: {'disease': 'Leigh/MELAS overlap', 'change': 'G>A'},
    3256: {'disease': 'MELAS', 'change': 'C>T'},
    8356: {'disease': 'MERRF', 'change': 'T>C'},
}


# ═══════════════════════════════════════════════════════════════════════════
#  Annotation Engine
# ═══════════════════════════════════════════════════════════════════════════

class AnnotationEngine:
    """Gene-level annotation using BED + gnomAD constraint scores."""

    def __init__(self, gene_bed_path, constraint_path):
        self.genes_by_chrom = defaultdict(list)  # chrom -> [(start, end, gene_name)]
        self.constraint = {}  # gene_name -> {pLI, loeuf}
        self._load_gene_bed(gene_bed_path)
        self._load_constraint(constraint_path)
        log(f"AnnotationEngine: {sum(len(v) for v in self.genes_by_chrom.values())} gene intervals, "
            f"{len(self.constraint)} constraint scores loaded")

    def _load_gene_bed(self, path):
        """Load gene BED (chrom, start, end, strand, gene_name, ...)"""
        seen = set()
        with open(path) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 5:
                    continue
                chrom = parts[0]
                if not chrom.startswith('chr'):
                    chrom = 'chr' + chrom
                start, end = int(parts[1]), int(parts[2])
                gene = parts[4]
                key = (chrom, start, end, gene)
                if key not in seen:
                    seen.add(key)
                    self.genes_by_chrom[chrom].append((start, end, gene))
        # Sort by start position for binary search
        for chrom in self.genes_by_chrom:
            self.genes_by_chrom[chrom].sort()

    def _load_constraint(self, path):
        """Load gnomAD constraint metrics (pLI, LOEUF)."""
        with open(path) as f:
            header = f.readline().strip().split('\t')
            gene_idx = header.index('gene')
            # Find pLI and LOEUF columns
            pli_idx = None
            loeuf_idx = None
            for i, col in enumerate(header):
                if col == 'lof.pLI':
                    pli_idx = i
                if col == 'lof.oe_ci.upper':
                    loeuf_idx = i
            if pli_idx is None or loeuf_idx is None:
                log("WARNING: Could not find pLI/LOEUF columns in constraint file")
                return
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) <= max(gene_idx, pli_idx, loeuf_idx):
                    continue
                gene = parts[gene_idx]
                try:
                    pli = float(parts[pli_idx])
                    loeuf = float(parts[loeuf_idx])
                except (ValueError, IndexError):
                    continue
                # Keep highest pLI per gene
                if gene not in self.constraint or pli > self.constraint[gene]['pLI']:
                    self.constraint[gene] = {'pLI': pli, 'LOEUF': loeuf}

    def find_overlapping_genes(self, chrom, start, end):
        """Find genes overlapping the given region."""
        if not chrom.startswith('chr'):
            chrom = 'chr' + chrom
        genes = set()
        for g_start, g_end, g_name in self.genes_by_chrom.get(chrom, []):
            if g_start > end:
                break
            if g_end >= start and g_start <= end:
                genes.add(g_name)
        return sorted(genes)

    def get_constraint(self, gene):
        """Get constraint scores for a gene."""
        return self.constraint.get(gene, {'pLI': 0.0, 'LOEUF': 999.0})

    def check_pathogenic_region(self, chrom, start, end):
        """Check overlap with known pathogenic CNV regions."""
        if not chrom.startswith('chr'):
            chrom = 'chr' + chrom
        matches = []
        for region_key, disease in PATHOGENIC_CNV_REGIONS.items():
            r_chrom, r_coords = region_key.split(':')
            r_start, r_end = map(int, r_coords.split('-'))
            if chrom == r_chrom and start <= r_end and end >= r_start:
                matches.append(disease)
        return matches

    def annotate_region(self, chrom, start, end):
        """Full annotation for a genomic region."""
        genes = self.find_overlapping_genes(chrom, start, end)
        disease_genes = []
        high_pli_genes = []
        max_pli = 0.0
        min_loeuf = 999.0

        for g in genes:
            c = self.get_constraint(g)
            if c['pLI'] > max_pli:
                max_pli = c['pLI']
            if c['LOEUF'] < min_loeuf:
                min_loeuf = c['LOEUF']
            if c['pLI'] > 0.9:
                high_pli_genes.append(g)
            if g in KNOWN_DISEASE_GENES:
                disease_genes.append(g)

        syndromes = self.check_pathogenic_region(chrom, start, end)

        return {
            'genes': genes,
            'disease_genes': disease_genes,
            'high_pli_genes': high_pli_genes,
            'max_pli': max_pli,
            'min_loeuf': min_loeuf,
            'syndromes': syndromes,
        }


# ═══════════════════════════════════════════════════════════════════════════
#  VCF Parsing Utilities
# ═══════════════════════════════════════════════════════════════════════════

def parse_vcf_records(vcf_path, max_records=0):
    """Parse VCF file, returning header info and records."""
    records = []
    samples = []
    opener = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'
    with opener(vcf_path, mode) as f:
        for line in f:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                cols = line.strip().split('\t')
                samples = cols[9:] if len(cols) > 9 else []
                continue
            parts = line.strip().split('\t')
            if len(parts) < 8:
                continue
            info = {}
            for item in parts[7].split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    info[k] = v
                else:
                    info[item] = True
            rec = {
                'chrom': parts[0],
                'pos': int(parts[1]),
                'id': parts[2],
                'ref': parts[3],
                'alt': parts[4],
                'qual': parts[5],
                'filter': parts[6],
                'info': info,
                'format': parts[8] if len(parts) > 8 else '',
                'sample_data': {},
            }
            # Parse sample genotypes
            if len(parts) > 9 and rec['format']:
                fmt_keys = rec['format'].split(':')
                for i, sname in enumerate(samples):
                    if i + 9 < len(parts):
                        vals = parts[i + 9].split(':')
                        rec['sample_data'][sname] = dict(zip(fmt_keys, vals))
            records.append(rec)
            if max_records and len(records) >= max_records:
                break
    return samples, records


def get_sv_info(rec):
    """Extract SV type, end, size from a VCF record."""
    info = rec['info']
    svtype = info.get('SVTYPE', 'UNKNOWN')
    try:
        end = int(info.get('END', rec['pos']))
    except (ValueError, TypeError):
        end = rec['pos']
    try:
        svlen = abs(int(info.get('SVLEN', str(end - rec['pos']))))
    except (ValueError, TypeError):
        svlen = abs(end - rec['pos'])
    return svtype, end, svlen


# ═══════════════════════════════════════════════════════════════════════════
#  SV Trio Analysis
# ═══════════════════════════════════════════════════════════════════════════

def find_file_glob(directory, patterns):
    """Find the first existing file matching any of the given glob patterns."""
    import glob
    for pat in patterns:
        matches = glob.glob(os.path.join(directory, pat))
        if matches:
            return matches[0]
    return None


def detect_sample_prefix(results_dir, sample_ids):
    """Auto-detect sample_prefix from actual file names in results dir."""
    search_dirs = [
        os.path.join(results_dir, 'sv', 'manta'),
        os.path.join(results_dir, 'sv', 'delly'),
        os.path.join(results_dir, 'cnv', 'cnvkit'),
    ]
    for sdir in search_dirs:
        if not os.path.isdir(sdir):
            continue
        for fname in os.listdir(sdir):
            for sid in sample_ids:
                # Look for pattern like *{sid}_H1_L008* or *{sid}.*
                idx = fname.find(sid)
                if idx > 0:
                    prefix = fname[:idx]
                    log(f"  Auto-detected sample_prefix: '{prefix}'")
                    return prefix
    return ''


def _is_singleton(father_id, mother_id):
    """Singleton判定: father/mother IDが空・'NA'・'-'なら singleton モード。"""
    return (not father_id or father_id.upper() in ('NA', 'NONE', '-', '')
            or not mother_id or mother_id.upper() in ('NA', 'NONE', '-', ''))


def analyze_sv_trio(annotator, sv_dir, integrated_dir, sample_prefix,
                    proband_id='108A', father_id='109A', mother_id='110A'):
    """Analyze SV calls across trio using per-caller VCFs.

    Strategy: Parse each caller's VCF for all 3 samples,
    then find proband SVs absent in parents using coordinate overlap.
    """
    log("=== SV Trio Analysis ===")
    sample_ids = [proband_id, father_id, mother_id]
    roles = {proband_id: 'proband', father_id: 'father', mother_id: 'mother'}
    callers = ['manta', 'delly', 'smoove']
    caller_dirs = {
        'manta': os.path.join(sv_dir, 'manta'),
        'delly': os.path.join(sv_dir, 'delly'),
        'smoove': os.path.join(sv_dir, 'smoove'),
    }

    # Load all SVs per sample per caller
    all_svs = {}  # (sample, caller) -> [records]
    for sid in sample_ids:
        for caller in callers:
            cdir = caller_dirs[caller]
            # Try multiple naming patterns for robustness
            vcf_path = None
            if caller == 'manta':
                patterns = [f"*{sid}*_manta_sv.vcf.gz"]
            else:
                patterns = [f"*{sid}*_{caller}.vcf.gz"]
            vcf_path = find_file_glob(cdir, patterns)
            if not vcf_path:
                log(f"  WARNING: No {caller} VCF found for {sid} in {cdir}")
                all_svs[(sid, caller)] = []
                continue
            _, recs = parse_vcf_records(vcf_path)
            # Filter to standard chromosomes
            recs = [r for r in recs if r['chrom'].replace('chr', '') in
                    [str(i) for i in range(1, 23)] + ['X', 'Y']]
            all_svs[(sid, caller)] = recs
            log(f"  {sid}/{caller}: {len(recs)} SVs (from {os.path.basename(vcf_path)})")

    # Build proband SV inventory with caller support
    proband_svs = []
    for caller in callers:
        for rec in all_svs.get((proband_id, caller), []):
            svtype, end, svlen = get_sv_info(rec)
            if svlen < 50:
                continue
            proband_svs.append({
                'chrom': rec['chrom'],
                'pos': rec['pos'],
                'end': end,
                'svtype': svtype,
                'svlen': svlen,
                'filter': rec['filter'],
                'caller': caller,
                'qual': rec['qual'],
            })

    # Merge nearby calls from different callers (same type, within 1000bp)
    merged = []
    used = set()
    proband_svs.sort(key=lambda x: (x['chrom'], x['pos']))
    for i, sv in enumerate(proband_svs):
        if i in used:
            continue
        group = [sv]
        used.add(i)
        for j in range(i + 1, len(proband_svs)):
            if j in used:
                continue
            sv2 = proband_svs[j]
            if (sv2['chrom'] == sv['chrom'] and
                sv2['svtype'] == sv['svtype'] and
                abs(sv2['pos'] - sv['pos']) < 1000 and
                abs(sv2['end'] - sv['end']) < 1000):
                group.append(sv2)
                used.add(j)
        callers_set = set(g['caller'] for g in group)
        best = max(group, key=lambda x: 1 if x['filter'] == 'PASS' else 0)
        best['callers'] = ','.join(sorted(callers_set))
        best['caller_count'] = len(callers_set)
        best['filter'] = 'PASS' if any(g['filter'] == 'PASS' for g in group) else best['filter']
        merged.append(best)

    log(f"  Proband merged SVs: {len(merged)}")

    # Check each proband SV against parents
    def sv_present_in_sample(chrom, pos, end, svtype, sample_id, tolerance=1000):
        for caller in callers:
            for rec in all_svs.get((sample_id, caller), []):
                rt, re, rs = get_sv_info(rec)
                if (rec['chrom'] == chrom and rt == svtype and
                    abs(rec['pos'] - pos) < tolerance and
                    abs(re - end) < tolerance):
                    return True
        return False

    singleton = _is_singleton(father_id, mother_id)
    results = []
    for sv in merged:
        # De novo requires PASS or 2+ callers to reduce false positives
        is_reliable = sv['filter'] == 'PASS' or sv['caller_count'] >= 2

        if singleton:
            # Singleton mode: parents not available → cannot determine inheritance
            inheritance = 'singleton'
        else:
            in_father = sv_present_in_sample(sv['chrom'], sv['pos'], sv['end'], sv['svtype'], father_id)
            in_mother = sv_present_in_sample(sv['chrom'], sv['pos'], sv['end'], sv['svtype'], mother_id)

            if not in_father and not in_mother:
                inheritance = 'de_novo' if is_reliable else 'de_novo?'
            elif in_father and not in_mother:
                inheritance = 'paternal'
            elif not in_father and in_mother:
                inheritance = 'maternal'
            else:
                inheritance = 'biparental'

        # Annotate
        ann = annotator.annotate_region(sv['chrom'], sv['pos'], sv['end'])

        # Priority score
        score = 0
        evidence = []
        if inheritance == 'de_novo':
            score += 5
            evidence.append('de novo (reliable)')
        elif inheritance == 'de_novo?':
            score += 2
            evidence.append('de novo? (single caller, non-PASS)')
        elif inheritance == 'singleton':
            # Singleton mode: cannot apply de novo bonus, use evidence-based scoring only
            evidence.append('singleton (no parents)')
        if ann['high_pli_genes']:
            score += 3
            evidence.append(f"high-pLI: {','.join(ann['high_pli_genes'][:3])}")
        if ann['syndromes']:
            score += 3
            evidence.append(f"syndrome: {ann['syndromes'][0]}")
        if ann['disease_genes']:
            score += 2
            evidence.append(f"disease gene: {','.join(ann['disease_genes'][:3])}")
        if sv['caller_count'] >= 2:
            score += 2
            evidence.append(f"{sv['caller_count']} callers")
        if sv['filter'] == 'PASS':
            score += 2
            evidence.append('PASS')
        if sv['svtype'] == 'DEL':
            score += 1
        if sv['svlen'] > 10000:
            score += 1
            evidence.append(f">{sv['svlen']//1000}kb")

        results.append({
            'Rank': 0,
            'Inheritance': inheritance,
            'SV_Type': sv['svtype'],
            'Chrom': sv['chrom'],
            'Start': sv['pos'],
            'End': sv['end'],
            'Size_bp': sv['svlen'],
            'Callers': sv['callers'],
            'Caller_Count': sv['caller_count'],
            'Filter': sv['filter'],
            'Genes': '; '.join(ann['genes'][:10]) if ann['genes'] else '-',
            'Disease_Genes': '; '.join(ann['disease_genes']) if ann['disease_genes'] else '-',
            'High_pLI_Genes': '; '.join(ann['high_pli_genes'][:5]) if ann['high_pli_genes'] else '-',
            'Max_pLI': f"{ann['max_pli']:.3f}",
            'Min_LOEUF': f"{ann['min_loeuf']:.3f}" if ann['min_loeuf'] < 999 else '-',
            'Known_Syndrome': '; '.join(ann['syndromes']) if ann['syndromes'] else '-',
            'Priority_Score': score,
            'Evidence': '; '.join(evidence),
        })

    # Sort by priority
    results.sort(key=lambda x: (-x['Priority_Score'], x['Chrom'], x['Start']))
    for i, r in enumerate(results):
        r['Rank'] = i + 1

    if singleton:
        log(f"  SV results: {len(results)} total (singleton mode - inheritance unavailable)")
    else:
        log(f"  SV results: {len(results)} total, "
            f"{sum(1 for r in results if r['Inheritance'] == 'de_novo')} de novo")

    return results


# ═══════════════════════════════════════════════════════════════════════════
#  CNV Trio Analysis
# ═══════════════════════════════════════════════════════════════════════════

def analyze_cnv_trio(annotator, cnv_dir, sample_prefix,
                     proband_id='108A', father_id='109A', mother_id='110A'):
    """Analyze CNVkit .call.cns files across trio."""
    log("=== CNV Trio Analysis ===")

    # Load call.cns files
    def load_cns(sample_id):
        import glob
        cnvkit_dir = os.path.join(cnv_dir, 'cnvkit')
        # Try glob pattern to find the file regardless of prefix format
        matches = glob.glob(os.path.join(cnvkit_dir, f"*{sample_id}*.call.cns"))
        if not matches:
            log(f"  WARNING: No .call.cns found for {sample_id} in {cnvkit_dir}")
            return pd.DataFrame()
        # Prefer shorter filename (non-double-prefixed)
        matches.sort(key=lambda x: len(x))
        path = matches[0]
        log(f"  Loading CNVkit: {os.path.basename(path)}")
        df = pd.read_csv(path, sep='\t')
        df = df[df['chromosome'].str.match(r'^chr[\dXY]+$')]
        return df

    singleton = _is_singleton(father_id, mother_id)
    proband = load_cns(proband_id)
    father = load_cns(father_id) if not singleton else pd.DataFrame()
    mother = load_cns(mother_id) if not singleton else pd.DataFrame()

    if proband.empty:
        log("  ERROR: No proband CNV data")
        return [], []

    if singleton:
        log(f"  Proband: {len(proband)} segments (singleton mode)")
    else:
        log(f"  Proband: {len(proband)} segments, Father: {len(father)}, Mother: {len(mother)}")

    # Find proband segments with aberrant log2
    aberrant = proband[proband['log2'].abs() > 0.3].copy()
    aberrant = aberrant[aberrant['probes'] >= 3]
    size = aberrant['end'] - aberrant['start']
    aberrant = aberrant[size >= 1000]
    log(f"  Proband aberrant segments (|log2|>0.3, probes>=3, >=1kb): {len(aberrant)}")

    def find_parent_log2(chrom, start, end, parent_df):
        """Find overlapping segments in parent and return mean log2."""
        if parent_df.empty:
            return 0.0
        overlap = parent_df[
            (parent_df['chromosome'] == chrom) &
            (parent_df['start'] <= end) &
            (parent_df['end'] >= start)
        ]
        if overlap.empty:
            return 0.0
        # Weighted mean by overlap size
        total_weight = 0
        total_log2 = 0
        for _, seg in overlap.iterrows():
            ov_start = max(start, seg['start'])
            ov_end = min(end, seg['end'])
            weight = ov_end - ov_start
            total_weight += weight
            total_log2 += weight * seg['log2']
        return total_log2 / total_weight if total_weight > 0 else 0.0

    results_priority = []
    results_all = []

    for _, seg in aberrant.iterrows():
        chrom = seg['chromosome']
        start = seg['start']
        end = seg['end']
        log2 = seg['log2']
        cn = seg.get('cn', '-')
        probes = seg.get('probes', 0)

        if singleton:
            inheritance = 'singleton'
            father_log2 = 0.0
            mother_log2 = 0.0
        else:
            father_log2 = find_parent_log2(chrom, start, end, father)
            mother_log2 = find_parent_log2(chrom, start, end, mother)

            # Determine inheritance
            proband_aberrant = abs(log2) > 0.3
            father_normal = abs(father_log2) < 0.2
            mother_normal = abs(mother_log2) < 0.2

            if proband_aberrant and father_normal and mother_normal:
                inheritance = 'de_novo'
            elif proband_aberrant and not father_normal and mother_normal:
                inheritance = 'paternal'
            elif proband_aberrant and father_normal and not mother_normal:
                inheritance = 'maternal'
            else:
                inheritance = 'biparental'

        cnv_type = 'DEL' if log2 < 0 else 'DUP'
        size_kb = (end - start) / 1000

        # Annotate
        ann = annotator.annotate_region(chrom, start, end)

        # Priority score
        score = 0
        evidence = []
        if inheritance == 'de_novo':
            score += 5
            evidence.append('de novo')
        elif inheritance == 'singleton':
            evidence.append('singleton (no parents)')
        if ann['high_pli_genes']:
            score += 3
            evidence.append(f"high-pLI: {','.join(ann['high_pli_genes'][:3])}")
        if ann['syndromes']:
            score += 3
            evidence.append(f"syndrome: {ann['syndromes'][0]}")
        if ann['disease_genes']:
            score += 2
            evidence.append(f"disease gene: {','.join(ann['disease_genes'][:3])}")
        if size_kb > 100:
            score += 2
            evidence.append(f"large ({size_kb:.0f}kb)")
        elif size_kb > 10:
            score += 1
        if cnv_type == 'DEL':
            score += 1

        rec = {
            'Rank': 0,
            'Inheritance': inheritance,
            'CNV_Type': cnv_type,
            'Chrom': chrom,
            'Start': start,
            'End': end,
            'Size_kb': f"{size_kb:.1f}",
            'Log2_Proband': f"{log2:.3f}",
            'Log2_Father': f"{father_log2:.3f}",
            'Log2_Mother': f"{mother_log2:.3f}",
            'CN_Proband': cn,
            'Probes': probes,
            'Genes': '; '.join(ann['genes'][:10]) if ann['genes'] else '-',
            'Disease_Genes': '; '.join(ann['disease_genes']) if ann['disease_genes'] else '-',
            'High_pLI_Genes': '; '.join(ann['high_pli_genes'][:5]) if ann['high_pli_genes'] else '-',
            'Known_Syndrome': '; '.join(ann['syndromes']) if ann['syndromes'] else '-',
            'Priority_Score': score,
            'Evidence': '; '.join(evidence),
        }

        results_all.append(rec)
        # Priority: de novo (trio), singleton+sufficient evidence, known syndrome, or high score
        # In singleton mode, lower score threshold since de novo cannot be confirmed.
        score_threshold = 5 if singleton else 8
        if (inheritance == 'de_novo' or ann['syndromes'] or score >= score_threshold
                or (singleton and (ann['disease_genes'] or ann['high_pli_genes']))):
            results_priority.append(rec)

    # Sort
    results_priority.sort(key=lambda x: (-x['Priority_Score'], x['Chrom']))
    results_all.sort(key=lambda x: (x['Chrom'], int(x['Start']) if isinstance(x['Start'], int) else 0))
    for i, r in enumerate(results_priority):
        r['Rank'] = i + 1

    if singleton:
        log(f"  CNV results: {len(results_all)} aberrant total, {len(results_priority)} priority "
            f"(singleton mode - inheritance unavailable)")
    else:
        log(f"  CNV results: {len(results_all)} aberrant total, {len(results_priority)} priority, "
            f"{sum(1 for r in results_all if r['Inheritance'] == 'de_novo')} de novo")

    return results_priority, results_all


# ═══════════════════════════════════════════════════════════════════════════
#  Repeat Expansion Trio Analysis
# ═══════════════════════════════════════════════════════════════════════════

def analyze_repeat_trio(repeat_dir, sample_prefix,
                        proband_id='108A', father_id='109A', mother_id='110A'):
    """Compare ExpansionHunter results across trio."""
    log("=== Repeat Expansion Trio Analysis ===")

    def load_eh_json(sample_id):
        import glob
        eh_dir = os.path.join(repeat_dir, 'expansion_hunter')
        matches = glob.glob(os.path.join(eh_dir, f"*{sample_id}*_expansion_hunter.json"))
        if not matches:
            log(f"  WARNING: No ExpansionHunter JSON found for {sample_id} in {eh_dir}")
            return {}
        path = matches[0]
        log(f"  Loading EH: {os.path.basename(path)}")
        with open(path) as f:
            return json.load(f)

    proband_data = load_eh_json(proband_id)
    father_data = load_eh_json(father_id)
    mother_data = load_eh_json(mother_id)

    def extract_genotype(data, locus_id):
        """Extract repeat counts from ExpansionHunter JSON for a locus."""
        locus = data.get('LocusResults', {}).get(locus_id, {})
        variants = locus.get('Variants', {})
        for vid, vdata in variants.items():
            gt = vdata.get('Genotype', '')
            if gt and gt != './.':
                alleles = gt.split('/')
                try:
                    return [int(a) for a in alleles]
                except ValueError:
                    return None
        return None

    results = []
    all_loci = set()
    for d in [proband_data, father_data, mother_data]:
        all_loci.update(d.get('LocusResults', {}).keys())

    for locus_id in sorted(all_loci):
        p_gt = extract_genotype(proband_data, locus_id)
        f_gt = extract_genotype(father_data, locus_id)
        m_gt = extract_genotype(mother_data, locus_id)

        # Get threshold info
        thresh = REPEAT_THRESHOLDS.get(locus_id, {})
        disease = thresh.get('disease', '-')
        gene = thresh.get('gene', locus_id)
        unit = thresh.get('unit', '-')
        normal_max = thresh.get('normal_max', '-')
        pathogenic_thresh = thresh.get('pathogenic', '-')
        premutation_thresh = thresh.get('premutation', '-')

        # Classify
        def classify_alleles(alleles):
            if alleles is None:
                return 'LowDepth'
            if not thresh:
                return 'Unknown_locus'
            max_allele = max(alleles)
            if isinstance(pathogenic_thresh, int) and max_allele >= pathogenic_thresh:
                return 'PATHOGENIC'
            if isinstance(premutation_thresh, int) and max_allele >= premutation_thresh:
                return 'PRE-MUTATION'
            if isinstance(normal_max, int) and max_allele <= normal_max:
                return 'Normal'
            return 'Intermediate'

        p_status = classify_alleles(p_gt)
        f_status = classify_alleles(f_gt)
        m_status = classify_alleles(m_gt)

        # Check for de novo expansion
        de_novo = False
        if p_gt and f_gt and m_gt and thresh:
            p_max = max(p_gt) if p_gt else 0
            f_max = max(f_gt) if f_gt else 0
            m_max = max(m_gt) if m_gt else 0
            nm = normal_max if isinstance(normal_max, int) else 999
            if p_max > nm and f_max <= nm and m_max <= nm:
                de_novo = True

        def fmt_gt(alleles):
            if alleles is None:
                return 'N/A'
            return '/'.join(str(a) for a in alleles)

        results.append({
            'Locus': locus_id,
            'Gene': gene,
            'Disease': disease,
            'Repeat_Unit': unit,
            'Proband_Alleles': fmt_gt(p_gt),
            'Father_Alleles': fmt_gt(f_gt),
            'Mother_Alleles': fmt_gt(m_gt),
            'Normal_Max': normal_max,
            'Pathogenic_Threshold': pathogenic_thresh,
            'Proband_Status': p_status,
            'Father_Status': f_status,
            'Mother_Status': m_status,
            'De_Novo': 'YES' if de_novo else '-',
        })

    # Sort: pathogenic first, then premutation, then others
    status_order = {'PATHOGENIC': 0, 'PRE-MUTATION': 1, 'Intermediate': 2,
                    'Normal': 3, 'LowDepth': 4, 'Unknown_locus': 5}
    results.sort(key=lambda x: status_order.get(x['Proband_Status'], 99))

    pathogenic_count = sum(1 for r in results if r['Proband_Status'] == 'PATHOGENIC')
    premut_count = sum(1 for r in results if r['Proband_Status'] == 'PRE-MUTATION')
    log(f"  Repeat results: {len(results)} loci, {pathogenic_count} pathogenic, {premut_count} pre-mutation")

    return results


# ═══════════════════════════════════════════════════════════════════════════
#  Mosaic Variant Analysis
# ═══════════════════════════════════════════════════════════════════════════

def analyze_me_singleton(me_dir, sample_prefix, proband_id='108A',
                          target_bed_path=None, gene_bed_path=None):
    """SCRAMble Mobile Element Insertion analysis (singleton-friendly).

    Reads me_insertion/<prefix>_scramble_MEIs.txt, optionally annotates with
    on-target flag (target_bed) and overlapping gene symbols (gene_bed)."""
    log("=== Mobile Element Insertion Analysis (SCRAMble) ===")
    import glob
    import subprocess
    import tempfile

    # SCRAMble output is per-sample; pick the proband's MEI file (or the only one)
    matches = (glob.glob(os.path.join(me_dir, f"*{proband_id}*_scramble_MEIs.txt"))
               or glob.glob(os.path.join(me_dir, "*_scramble_MEIs.txt")))
    if not matches:
        log("  WARNING: No SCRAMble MEI file found")
        return []
    matches.sort(key=lambda p: len(os.path.basename(p)))
    mei_file = matches[0]
    log(f"  Loading SCRAMble: {os.path.basename(mei_file)}")

    try:
        with open(mei_file) as f:
            header = f.readline().strip().split('\t')
            rows = [line.rstrip('\n').split('\t') for line in f if line.strip()]
    except Exception as e:
        log(f"  ERROR reading MEI file: {e}")
        return []

    if not rows:
        log("  No MEIs detected")
        return []

    try:
        ins_idx = header.index('Insertion')
        fam_idx = header.index('MEI_Family')
        rd_idx  = header.index('Clipped_Reads_In_Cluster')
    except ValueError:
        log(f"  WARNING: unexpected MEI header: {header}")
        return []

    # Build BED for intersect (chrom \t pos-1 \t pos)
    bed_lines = []
    coords = []
    for r in rows:
        ins = r[ins_idx] if ins_idx < len(r) else ''
        if ':' not in ins:
            continue
        c, p = ins.split(':', 1)
        try:
            p = int(p)
        except ValueError:
            continue
        bed_lines.append(f"{c}\t{p-1}\t{p}\t{r[fam_idx] if fam_idx < len(r) else ''}\n")
        coords.append((c, p))

    on_target = set()
    gene_map = {}
    if bed_lines and (target_bed_path or gene_bed_path):
        with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False) as tmp:
            tmp.writelines(bed_lines)
            tmp_path = tmp.name
        # Some annotation BEDs (AnnotSV) use chrom names without "chr" prefix,
        # so build a sibling BED with chr stripped for chrom-name-agnostic intersect.
        nochr_path = tmp_path + '.nochr.bed'
        with open(nochr_path, 'w') as fout:
            for ln in bed_lines:
                if ln.startswith('chr'):
                    fout.write(ln[3:])
                else:
                    fout.write(ln)

        def _peek_chr(path):
            try:
                with open(path) as fh:
                    for line in fh:
                        if line.startswith('#') or not line.strip():
                            continue
                        return line.split('\t', 1)[0].startswith('chr')
            except Exception:
                return True
            return True

        try:
            if target_bed_path and os.path.exists(target_bed_path):
                try:
                    qry = tmp_path if _peek_chr(target_bed_path) else nochr_path
                    res = subprocess.run(
                        ['bedtools', 'intersect', '-a', qry, '-b', target_bed_path, '-u'],
                        capture_output=True, text=True, timeout=60)
                    for ln in res.stdout.strip().splitlines():
                        p = ln.split('\t')
                        if len(p) >= 3:
                            chrom = p[0] if p[0].startswith('chr') else f'chr{p[0]}'
                            on_target.add((chrom, int(p[2])))
                except Exception as e:
                    log(f"  WARNING: bedtools target intersect failed: {e}")
            if gene_bed_path and os.path.exists(gene_bed_path):
                try:
                    qry = tmp_path if _peek_chr(gene_bed_path) else nochr_path
                    res = subprocess.run(
                        ['bedtools', 'intersect', '-a', qry, '-b', gene_bed_path, '-wa', '-wb'],
                        capture_output=True, text=True, timeout=60)
                    for ln in res.stdout.strip().splitlines():
                        p = ln.split('\t')
                        if len(p) >= 9:
                            chrom = p[0] if p[0].startswith('chr') else f'chr{p[0]}'
                            key = (chrom, int(p[2]))
                            # AnnotSV gene BED: cols 0..3 are query, 4..N are reference;
                            # gene symbol is typically in column 8 (4 query + 4 ref-prefix => col 8 = name).
                            gene = p[8] if len(p) > 8 else ''
                            if gene:
                                gene_map.setdefault(key, set()).add(gene)
                except Exception as e:
                    log(f"  WARNING: bedtools gene intersect failed: {e}")
        finally:
            for p in (tmp_path, nochr_path):
                try:
                    os.unlink(p)
                except OSError:
                    pass

    results = []
    for r in rows:
        ins = r[ins_idx] if ins_idx < len(r) else ''
        if ':' not in ins:
            continue
        c, p = ins.split(':', 1)
        try:
            p = int(p)
        except ValueError:
            continue
        try:
            reads = int(r[rd_idx]) if rd_idx < len(r) else 0
        except ValueError:
            reads = 0
        key = (c, p)
        is_ot = key in on_target if on_target else None
        genes = ';'.join(sorted(gene_map.get(key, []))) if gene_map else ''
        family = r[fam_idx] if fam_idx < len(r) else ''
        # Priority: on-target + clipped reads + gene overlap
        score = 0
        if is_ot:
            score += 3
        if reads >= 10:
            score += 2
        elif reads >= 5:
            score += 1
        if genes:
            score += 2
        results.append({
            'Insertion': ins,
            'MEI_Family': family,
            'Clipped_Reads': reads,
            'On_Target': 'YES' if is_ot else ('NO' if is_ot is not None else '-'),
            'Genes': genes if genes else '-',
            'Priority_Score': score,
        })

    results.sort(key=lambda x: -x['Priority_Score'])
    log(f"  ME results: {len(results)} insertions, "
        f"{sum(1 for r in results if r['On_Target']=='YES')} on-target, "
        f"{sum(1 for r in results if r['Genes']!='-')} gene-overlapping")
    return results


def analyze_mosaic(annotator, integrated_dir, proband_id='108A'):
    """Analyze pre-filtered proband-unique mosaic variants."""
    log("=== Mosaic Variant Analysis ===")

    import glob
    # Try to find mosaic VCF with glob pattern
    mosaic_vcf = None
    for pattern in [f"*{proband_id}*mosaic*proband_unique*.vcf.gz",
                    f"*{proband_id}*mosaic*filtered*.vcf.gz",
                    f"*mosaic*proband_unique*.vcf.gz"]:
        matches = glob.glob(os.path.join(integrated_dir, pattern))
        if matches:
            mosaic_vcf = matches[0]
            break
    if not mosaic_vcf:
        log("  WARNING: No filtered mosaic VCF found")
        return []

    _, records = parse_vcf_records(mosaic_vcf)
    log(f"  Input mosaic variants: {len(records)}")

    results = []
    for rec in records:
        chrom = rec['chrom']
        pos = rec['pos']

        # Get VAF and DP from sample data
        sd = list(rec['sample_data'].values())[0] if rec['sample_data'] else {}
        af_str = sd.get('AF', '0')
        try:
            vaf = float(af_str)
        except (ValueError, TypeError):
            vaf = 0.0
        dp_str = sd.get('DP', '0')
        try:
            dp = int(dp_str)
        except (ValueError, TypeError):
            dp = 0

        # Annotate with genes
        ann = annotator.annotate_region(chrom, pos, pos + len(rec['ref']))

        # Only include if overlaps a gene of interest
        has_disease_gene = len(ann['disease_genes']) > 0
        has_high_pli = len(ann['high_pli_genes']) > 0

        # Priority score
        score = 0
        evidence = []
        if has_disease_gene:
            score += 3
            evidence.append(f"disease gene: {','.join(ann['disease_genes'][:2])}")
        if has_high_pli:
            score += 2
            evidence.append(f"high-pLI: {','.join(ann['high_pli_genes'][:2])}")
        if 0.10 <= vaf <= 0.35:
            score += 1
            evidence.append(f"VAF={vaf:.2f}")
        if dp >= 30:
            score += 1

        # Only keep variants overlapping disease genes or high-pLI genes
        if has_disease_gene or (has_high_pli and score >= 3):
            results.append({
                'Chrom': chrom,
                'Pos': pos,
                'Ref': rec['ref'][:20],
                'Alt': rec['alt'][:20],
                'VAF': f"{vaf:.3f}",
                'DP': dp,
                'Filter': rec['filter'],
                'Genes': '; '.join(ann['genes'][:5]) if ann['genes'] else '-',
                'Disease_Genes': '; '.join(ann['disease_genes']) if ann['disease_genes'] else '-',
                'High_pLI_Genes': '; '.join(ann['high_pli_genes'][:3]) if ann['high_pli_genes'] else '-',
                'Priority_Score': score,
                'Evidence': '; '.join(evidence),
            })

    results.sort(key=lambda x: -x['Priority_Score'])
    log(f"  Mosaic candidates (disease gene/high-pLI): {len(results)}")

    return results


# ═══════════════════════════════════════════════════════════════════════════
#  mtDNA Analysis
# ═══════════════════════════════════════════════════════════════════════════

def analyze_mtdna(mtdna_dir, sample_prefix,
                  proband_id='108A', father_id='109A', mother_id='110A'):
    """Analyze mtDNA variants across trio with MITOMAP annotation."""
    log("=== mtDNA Trio Analysis ===")

    def load_mtdna(sample_id):
        import glob
        # Try annotated VCF first, then raw
        for suffix in ['_mtdna_annotated.vcf.gz', '_mtdna.vcf.gz']:
            matches = glob.glob(os.path.join(mtdna_dir, f"*{sample_id}*{suffix}"))
            if matches:
                path = matches[0]
                log(f"  Loading mtDNA: {os.path.basename(path)}")
                break
        else:
            log(f"  WARNING: No mtDNA VCF found for {sample_id}")
            return {}
        _, recs = parse_vcf_records(path)
        variants = {}
        for r in recs:
            sd = list(r['sample_data'].values())[0] if r['sample_data'] else {}
            af_str = sd.get('AF', '1.0')
            try:
                af = float(af_str.split(',')[0])
            except (ValueError, TypeError):
                af = 1.0
            dp_str = sd.get('DP', '0')
            try:
                dp = int(dp_str)
            except (ValueError, TypeError):
                dp = 0
            # Extract MITOMAP/tRNA annotations from INFO dict
            info = r.get('info', {}) if isinstance(r.get('info'), dict) else {}
            mitomap_disease = info.get('MITOMAP_DISEASE', '')
            mitomap_status = info.get('MITOMAP_STATUS', '')
            mitotip = info.get('mitotip_trna_prediction', '')
            pon_trna = info.get('pon_mt_trna_prediction', '')
            gnomad_ac_hom = info.get('AC_hom', '')
            gnomad_ac_het = info.get('AC_het', '')
            # Key by (pos, alt) to handle multiple alleles at same position
            key = (r['pos'], r['alt'])
            variants[key] = {
                'ref': r['ref'],
                'alt': r['alt'],
                'af': af,
                'dp': dp,
                'filter': r['filter'],
                'mitomap_disease': mitomap_disease,
                'mitomap_status': mitomap_status,
                'mitotip': mitotip,
                'pon_trna': pon_trna,
                'gnomad_ac_hom': gnomad_ac_hom,
                'gnomad_ac_het': gnomad_ac_het,
            }
        return variants

    proband = load_mtdna(proband_id)
    father = load_mtdna(father_id)
    mother = load_mtdna(mother_id)

    # Load coverage stats
    def load_coverage(sample_id):
        import glob
        matches = glob.glob(os.path.join(mtdna_dir, f"*{sample_id}*_mtdna_stats.txt"))
        path = matches[0] if matches else None
        if path is None:
            return 0.0
        if os.path.exists(path):
            with open(path) as f:
                text = f.read().strip()
                # Handle formats like "Mean mtDNA coverage: 227.606" or just "227.606"
                import re
                m = re.search(r'[\d.]+', text)
                if m:
                    try:
                        return float(m.group())
                    except ValueError:
                        return 0.0
        return 0.0

    cov_proband = load_coverage(proband_id)
    cov_father = load_coverage(father_id)
    cov_mother = load_coverage(mother_id)
    log(f"  mtDNA coverage: proband={cov_proband:.1f}x, father={cov_father:.1f}x, mother={cov_mother:.1f}x")
    log(f"  Proband variants: {len(proband)}, Father: {len(father)}, Mother: {len(mother)}")

    results = []
    # Keys are now (pos, alt) tuples
    all_keys = sorted(set(list(proband.keys()) + list(mother.keys())))

    for key in all_keys:
        pos = key[0]  # Extract position from (pos, alt) tuple
        p = proband.get(key)
        m = mother.get(key)
        f = father.get(key)

        if p is None:
            continue  # Focus on proband variants

        p_af = p['af']
        m_af = m['af'] if m else 0.0
        f_af = f['af'] if f else 0.0

        # Skip very low AF variants (likely noise/NuMT) unless known pathogenic
        is_known = pos in KNOWN_MTDNA_PATHOGENIC
        if p_af < 0.02 and not is_known:
            continue

        # Heteroplasmy classification
        if p_af > 0.95:
            hetero_class = 'Homoplasmic'
        elif p_af > 0.50:
            hetero_class = 'High_heteroplasmy'
        elif p_af > 0.05:
            hetero_class = 'Low_heteroplasmy'
        else:
            hetero_class = 'Trace'

        # Maternal inheritance check (mtDNA is maternally inherited)
        # Homoplasmic de novo is extremely rare - likely Mutect2 calling inconsistency
        in_mother = m is not None
        if not in_mother and p['filter'] == 'PASS' and p_af < 0.95:
            inheritance = 'de_novo_mtDNA'  # Heteroplasmic de novo - more believable
        elif not in_mother and p['filter'] == 'PASS':
            inheritance = 'absent_in_mother_homopl'  # Likely VCF calling artifact
        elif not in_mother:
            inheritance = 'absent_in_mother?'
        elif abs(p_af - m_af) > 0.2:
            inheritance = 'maternal_shift'
        else:
            inheritance = 'maternal'

        # MITOMAP check: prefer VCF annotation, fallback to hardcoded list
        known = KNOWN_MTDNA_PATHOGENIC.get(pos)
        vcf_mitomap = p.get('mitomap_disease', '')
        vcf_mitomap_status = p.get('mitomap_status', '')
        if vcf_mitomap:
            mitomap_disease = vcf_mitomap
        elif known:
            mitomap_disease = known['disease']
        else:
            mitomap_disease = '-'
        mitomap_status = vcf_mitomap_status if vcf_mitomap_status else ('-' if not known else 'Reported')

        # tRNA predictions from VCF
        mitotip_pred = p.get('mitotip', '')
        pon_trna_pred = p.get('pon_trna', '')
        gnomad_hom = p.get('gnomad_ac_hom', '')
        gnomad_het = p.get('gnomad_ac_het', '')

        # Priority
        score = 0
        evidence = []
        if vcf_mitomap or known:
            score += 5
            evidence.append(f"MITOMAP: {mitomap_disease}")
        if inheritance == 'de_novo_mtDNA':
            score += 3
            evidence.append('de novo (not in mother)')
        if inheritance == 'maternal_shift' and p_af > m_af:
            score += 2
            evidence.append(f'heteroplasmy shift +{p_af - m_af:.2f}')
        if p['filter'] == 'PASS':
            score += 1
        if hetero_class in ['Low_heteroplasmy', 'High_heteroplasmy']:
            score += 1
            evidence.append(hetero_class)

        results.append({
            'Position': pos,
            'Ref': p['ref'],
            'Alt': p['alt'],
            'AF_Proband': f"{p_af:.4f}",
            'AF_Mother': f"{m_af:.4f}" if m else '-',
            'AF_Father': f"{f_af:.4f}" if f else '-',
            'DP_Proband': p['dp'],
            'Heteroplasmy': hetero_class,
            'Inheritance': inheritance,
            'MITOMAP_Disease': mitomap_disease,
            'MITOMAP_Status': mitomap_status,
            'MitoTIP': mitotip_pred if mitotip_pred else '-',
            'PON_mt_tRNA': pon_trna_pred if pon_trna_pred else '-',
            'gnomAD_AC_hom': gnomad_hom if gnomad_hom else '-',
            'gnomAD_AC_het': gnomad_het if gnomad_het else '-',
            'Filter': p['filter'],
            'Priority_Score': score,
            'Evidence': '; '.join(evidence) if evidence else '-',
        })

    results.sort(key=lambda x: -x['Priority_Score'])
    mitomap_hits = sum(1 for r in results if r['MITOMAP_Disease'] != '-')
    denovo_count = sum(1 for r in results if r['Inheritance'] == 'de_novo_mtDNA')
    log(f"  mtDNA results: {len(results)} variants, {mitomap_hits} MITOMAP hits, {denovo_count} de novo")

    return results


# ═══════════════════════════════════════════════════════════════════════════
#  Excel Report Generation
# ═══════════════════════════════════════════════════════════════════════════

def style_header(ws, row, ncols):
    """Apply header styling."""
    for col in range(1, ncols + 1):
        cell = ws.cell(row=row, column=col)
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = THIN_BORDER


def write_sheet(ws, records, highlight_col=None, highlight_vals=None):
    """Write records to worksheet with formatting."""
    if not records:
        ws.cell(row=1, column=1, value="No data available")
        return

    headers = list(records[0].keys())
    for col, h in enumerate(headers, 1):
        ws.cell(row=1, column=col, value=h)
    style_header(ws, 1, len(headers))

    # Find priority/inheritance columns for highlighting
    inheritance_col = None
    priority_col = None
    for i, h in enumerate(headers):
        if h == 'Inheritance':
            inheritance_col = i
        if h == 'Priority_Score':
            priority_col = i
        if h == 'Proband_Status':
            inheritance_col = i  # reuse for repeat status
        if h == 'De_Novo':
            priority_col = i

    for row_idx, rec in enumerate(records):
        row = row_idx + 2
        for col, h in enumerate(headers, 1):
            val = rec.get(h, '')
            cell = ws.cell(row=row, column=col, value=val)
            cell.border = THIN_BORDER

            # Alternating row color
            if row_idx % 2 == 1:
                cell.fill = LIGHT_GRAY

        # Highlight based on inheritance/priority
        fill = None
        if inheritance_col is not None:
            inh_val = str(rec.get(headers[inheritance_col], ''))
            if inh_val in ('de_novo', 'de_novo_mtDNA', 'PATHOGENIC', 'YES'):
                fill = DENOVO_FILL
            elif inh_val in ('PRE-MUTATION', 'maternal_shift'):
                fill = DISEASE_FILL
            elif inh_val == 'Normal':
                fill = GOOD_FILL
        # Highlight MITOMAP disease hits and pathogenic tRNA predictions
        if fill is None:
            mitomap_d = str(rec.get('MITOMAP_Disease', '-'))
            mitomap_s = str(rec.get('MITOMAP_Status', '-'))
            mitotip = str(rec.get('MitoTIP', '-')).lower()
            pon_trna = str(rec.get('PON_mt_tRNA', '-')).lower()
            if mitomap_d not in ('-', '', 'None'):
                # Confirmed MITOMAP = red (same as de novo), Reported = yellow
                fill = DENOVO_FILL if mitomap_s == 'Confirmed' else DISEASE_FILL
            elif 'pathogenic' in pon_trna and 'benign' not in pon_trna:
                fill = DISEASE_FILL
            elif 'pathogenic' in mitotip and 'benign' not in mitotip:
                fill = DISEASE_FILL
        if fill:
            for col in range(1, len(headers) + 1):
                ws.cell(row=row, column=col).fill = fill

    # Auto-width
    for col in range(1, len(headers) + 1):
        max_len = len(str(headers[col - 1]))
        for r in range(2, min(22, len(records) + 2)):
            val = ws.cell(row=r, column=col).value
            if val:
                max_len = max(max_len, min(len(str(val)), 50))
        ws.column_dimensions[get_column_letter(col)].width = max_len + 2

    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{len(records) + 1}"


def generate_overview_sheet(ws, sv_results, cnv_priority, cnv_all, repeat_results,
                           mosaic_results, mtdna_results,
                           trio_ids=None, me_results=None):
    """Generate the overview summary sheet."""
    ws.merge_cells('A1:F1')
    title_cell = ws['A1']
    title_cell.value = 'SV/CNV/Repeat/Mosaic/mtDNA 統合解析レポート'
    title_cell.font = Font(name='Arial', size=16, bold=True, color='FFFFFF')
    title_cell.fill = PatternFill(start_color="1A5276", end_color="1A5276", fill_type="solid")
    title_cell.alignment = Alignment(horizontal="center")

    is_singleton_overview = bool(trio_ids and _is_singleton(
        trio_ids.get('father', ''), trio_ids.get('mother', '')))

    row = 3
    ws.cell(row=row, column=1, value='解析日時').font = Font(bold=True)
    ws.cell(row=row, column=2, value=datetime.now().strftime('%Y-%m-%d %H:%M'))
    row += 1
    ws.cell(row=row, column=1, value='解析モード').font = Font(bold=True)
    if is_singleton_overview:
        ws.cell(row=row, column=2, value=f'Singleton ({trio_ids["proband"]}) - 親不在のため de novo判定不可')
    else:
        ws.cell(row=row, column=2, value='Trio')
        row += 1
        ws.cell(row=row, column=1, value='トリオ構成').font = Font(bold=True)
        ws.cell(row=row, column=2, value=f'{trio_ids["proband"]} (proband) / {trio_ids["father"]} (father) / {trio_ids["mother"]} (mother)')

    row += 2
    ws.cell(row=row, column=1, value='解析タイプ').font = Font(bold=True)
    ws.cell(row=row, column=2, value='全件数').font = Font(bold=True)
    ws.cell(row=row, column=3, value='優先候補').font = Font(bold=True)
    inheritance_col_label = '判定不可' if is_singleton_overview else 'De Novo'
    ws.cell(row=row, column=4, value=inheritance_col_label).font = Font(bold=True)
    style_header(ws, row, 4)

    row += 1
    me_results = me_results or []
    if is_singleton_overview:
        # Singleton: de_novo column shows "-" (cannot determine)
        summaries = [
            ('SV (構造変異)', len(sv_results), sum(1 for r in sv_results if r['Priority_Score'] >= 5), '-'),
            ('CNV (コピー数変異)', len(cnv_all), len(cnv_priority), '-'),
            ('Repeat Expansion', len(repeat_results),
             sum(1 for r in repeat_results if r['Proband_Status'] in ('PATHOGENIC', 'PRE-MUTATION')),
             '-'),
            ('ME Insertion (SCRAMble)', len(me_results),
             sum(1 for r in me_results if r['Priority_Score'] >= 3), '-'),
            ('Mosaic', len(mosaic_results), sum(1 for r in mosaic_results if r['Priority_Score'] >= 3), '-'),
            ('mtDNA', len(mtdna_results),
             sum(1 for r in mtdna_results if r['Priority_Score'] >= 3),
             sum(1 for r in mtdna_results if r.get('Inheritance') == 'de_novo_mtDNA')),
        ]
    else:
        summaries = [
            ('SV (構造変異)', len(sv_results), sum(1 for r in sv_results if r['Priority_Score'] >= 5),
             sum(1 for r in sv_results if r['Inheritance'] == 'de_novo')),
            ('CNV (コピー数変異)', len(cnv_all), len(cnv_priority),
             sum(1 for r in cnv_all if r['Inheritance'] == 'de_novo')),
            ('Repeat Expansion', len(repeat_results),
             sum(1 for r in repeat_results if r['Proband_Status'] in ('PATHOGENIC', 'PRE-MUTATION')),
             sum(1 for r in repeat_results if r.get('De_Novo') == 'YES')),
            ('ME Insertion (SCRAMble)', len(me_results),
             sum(1 for r in me_results if r['Priority_Score'] >= 3), '-'),
            ('Mosaic', len(mosaic_results), sum(1 for r in mosaic_results if r['Priority_Score'] >= 3), '-'),
            ('mtDNA', len(mtdna_results),
             sum(1 for r in mtdna_results if r['Priority_Score'] >= 3),
             sum(1 for r in mtdna_results if r.get('Inheritance') == 'de_novo_mtDNA')),
        ]
    for name, total, priority, denovo in summaries:
        ws.cell(row=row, column=1, value=name)
        ws.cell(row=row, column=2, value=total)
        ws.cell(row=row, column=3, value=priority)
        ws.cell(row=row, column=4, value=denovo)
        for c in range(1, 5):
            ws.cell(row=row, column=c).border = THIN_BORDER
        row += 1

    # Color legend
    row += 2
    ws.cell(row=row, column=1, value='カラー凡例').font = Font(bold=True, size=12)
    row += 1
    ws.cell(row=row, column=1, value='De novo / MITOMAP Confirmed / 病原性高')
    ws.cell(row=row, column=1).fill = DENOVO_FILL
    row += 1
    ws.cell(row=row, column=1, value='疾患遺伝子 / Pre-mutation / MITOMAP / tRNA病原性予測')
    ws.cell(row=row, column=1).fill = DISEASE_FILL
    row += 1
    ws.cell(row=row, column=1, value='正常範囲')
    ws.cell(row=row, column=1).fill = GOOD_FILL

    ws.column_dimensions['A'].width = 25
    ws.column_dimensions['B'].width = 15
    ws.column_dimensions['C'].width = 15
    ws.column_dimensions['D'].width = 15


def generate_methods_sheet(ws, is_singleton_mode=False):
    """Generate the methods description sheet."""
    if is_singleton_mode:
        sv_method = 'Per-sample consensus merge (SURVIVOR 1.0.7); singleton (親不在のため遺伝形式判定不可)'
        cnv_method = ('5-caller ensemble (gCNV / ClinCNV / ExomeDepth / CNVkit / XHMM), '
                      '50% reciprocal overlap, ≥2 caller consensus, ToMMo/gnomAD/DGV同型同サイズ照合, ClassifyCNV ACMG分類')
        repeat_method = '31 lociについて proband のみ判定, 既知病原性閾値との照合'
        mosaic_method = 'PASS + VAF 5-40% + DP≥20 → 疾患遺伝子フィルタ (singleton)'
        mtdna_method = 'MITOMAP照合, ヘテロプラスミー解析 (母系不在のため遺伝形式判定不可)'
    else:
        sv_method = 'Per-sample consensus merge (SURVIVOR 1.0.7), then trio comparison'
        cnv_method = ('5-caller ensemble (gCNV / ClinCNV / ExomeDepth / CNVkit / XHMM), '
                      '50% reciprocal overlap, ≥2 caller consensus, then trio比較 (|log2|>0.3 をaberrant)')
        repeat_method = '31 lociのtrio比較, 既知病原性閾値との照合'
        mosaic_method = 'PASS + VAF 5-40% + DP≥20 → proband-unique → 疾患遺伝子フィルタ'
        mtdna_method = 'MITOMAP照合, ヘテロプラスミー解析, 母系遺伝確認'

    methods = [
        ('解析モード', 'Singleton' if is_singleton_mode else 'Trio',
         '親なし - de novo判定不可' if is_singleton_mode else '親あり - de novo判定可能'),
        ('SV検出', 'Manta 1.6.0 + Delly 0.8.3 + Smoove 0.2.8 + AnnotSV', sv_method),
        ('CNV解析', 'gCNV + ClinCNV + ExomeDepth + CNVkit + XHMM (ensemble) + AnnotSV + ClassifyCNV', cnv_method),
        ('CNV集団頻度', 'gnomAD SV v4 + ToMMo JCNV (1kb bin) + DGV', '同SVTYPE・複数閾値reciprocal overlap (Exact≥95%, Standard≥70%, Partial≥50%)'),
        ('リピート伸長', 'ExpansionHunter v5.0.0 + Stranger', repeat_method),
        ('モザイク', 'Mutect2 (tumor-only mode)', mosaic_method),
        ('mtDNA', 'bcftools call + MITOMAP + McCormick 2020 ACMG/AMP', mtdna_method),
        ('遺伝子アノテーション', 'ENSEMBL gene BED + gnomAD v4.1 constraint + ClinGen HI/TS', 'pLI, LOEUF, 既知疾患遺伝子, 病原性CNV領域'),
    ]

    ws.cell(row=1, column=1, value='解析タイプ')
    ws.cell(row=1, column=2, value='ツール')
    ws.cell(row=1, column=3, value='方法')
    style_header(ws, 1, 3)

    for i, (analysis, tool, method) in enumerate(methods, 2):
        ws.cell(row=i, column=1, value=analysis).border = THIN_BORDER
        ws.cell(row=i, column=2, value=tool).border = THIN_BORDER
        ws.cell(row=i, column=3, value=method).border = THIN_BORDER

    row = len(methods) + 3
    ws.cell(row=row, column=1, value='SV/CNV 優先度スコア').font = Font(bold=True, size=12)
    row += 1
    if is_singleton_mode:
        scores = [
            ('Singleton (親不在のため de novo +5 適用不可)', '0'),
            ('高pLI遺伝子 overlap (>0.9)', '+3'),
            ('既知病原性領域 overlap', '+3'),
            ('疾患遺伝子 overlap', '+2'),
            ('2+ caller support', '+2'),
            ('PASS filter', '+2'),
            ('DEL type', '+1'), ('>10kb', '+1'),
        ]
    else:
        scores = [
            ('De novo', '+5'), ('高pLI遺伝子 overlap (>0.9)', '+3'),
            ('既知病原性領域 overlap', '+3'), ('疾患遺伝子 overlap', '+2'),
            ('2+ caller support', '+2'), ('PASS filter', '+2'),
            ('DEL type', '+1'), ('>10kb', '+1'),
        ]
    for desc, val in scores:
        ws.cell(row=row, column=1, value=desc).border = THIN_BORDER
        ws.cell(row=row, column=2, value=val).border = THIN_BORDER
        row += 1

    ws.column_dimensions['A'].width = 30
    ws.column_dimensions['B'].width = 40
    ws.column_dimensions['C'].width = 60


def generate_excel_report(output_path, sv_results, cnv_priority, cnv_all,
                          repeat_results, mosaic_results, mtdna_results,
                          trio_ids=None, me_results=None):
    """Generate unified Excel workbook."""
    log("=== Generating Excel Report ===")
    wb = openpyxl.Workbook()
    me_results = me_results or []

    # Determine singleton vs trio mode from trio_ids
    is_singleton_mode = bool(trio_ids and _is_singleton(
        trio_ids.get('father', ''), trio_ids.get('mother', '')))

    # Overview
    ws_overview = wb.active
    ws_overview.title = 'Overview'
    generate_overview_sheet(ws_overview, sv_results, cnv_priority, cnv_all,
                          repeat_results, mosaic_results, mtdna_results,
                          trio_ids=trio_ids, me_results=me_results)

    # SV Priority: filter depending on singleton vs trio
    if is_singleton_mode:
        # Singleton: cannot use de_novo. Use evidence-based priority.
        sv_priority = [r for r in sv_results
                       if r['Priority_Score'] >= 5
                       or r['Known_Syndrome'] != '-'
                       or r['Disease_Genes'] != '-']
    else:
        # Trio: only reliable de novo + disease gene/syndrome overlap
        sv_priority = [r for r in sv_results
                       if r['Inheritance'] == 'de_novo'
                       or (r['Priority_Score'] >= 7 and r['Inheritance'] != 'biparental')
                       or r['Known_Syndrome'] != '-']
    # Remove obvious artifacts: single-caller DEL > 50Mb
    sv_priority = [r for r in sv_priority
                   if not (r['Size_bp'] > 50000000 and r['Caller_Count'] == 1)]
    ws = wb.create_sheet('SV_Priority')
    write_sheet(ws, sv_priority if sv_priority else sv_results[:20])

    # SV All (exclude obvious artifacts: single-caller > 50Mb)
    sv_all_filtered = [r for r in sv_results
                       if not (r['Size_bp'] > 50000000 and r['Caller_Count'] == 1)]
    ws = wb.create_sheet('SV_All')
    write_sheet(ws, sv_all_filtered)

    # CNV Priority
    ws = wb.create_sheet('CNV_Priority')
    write_sheet(ws, cnv_priority)

    # CNV All
    ws = wb.create_sheet('CNV_All')
    write_sheet(ws, cnv_all)

    # Repeat Expansion
    ws = wb.create_sheet('Repeat_Expansion')
    write_sheet(ws, repeat_results)

    # Mobile Element Insertion (SCRAMble)
    ws = wb.create_sheet('ME_Insertion')
    write_sheet(ws, me_results)

    # Mosaic
    ws = wb.create_sheet('Mosaic')
    write_sheet(ws, mosaic_results)

    # mtDNA
    ws = wb.create_sheet('mtDNA')
    write_sheet(ws, mtdna_results)

    # Methods
    ws = wb.create_sheet('Methods')
    generate_methods_sheet(ws, is_singleton_mode=is_singleton_mode)

    wb.save(output_path)
    log(f"  Excel report saved: {output_path}")
    log(f"  Sheets: {', '.join(wb.sheetnames)}")


# ═══════════════════════════════════════════════════════════════════════════
#  Main
# ═══════════════════════════════════════════════════════════════════════════

def log(msg):
    ts = datetime.now().strftime('%H:%M:%S')
    print(f"[{ts}] {msg}")


def analyze_cnv_ensemble(results_dir):
    """補正済み ensemble (cnv_ensemble_final.tsv) からCNVを読み、CNVkit版と同じ
    dict形式で (cnv_priority, cnv_all) を返す。低MAPQ補正・depth否定・ACMG・直交確認の
    フラグを反映するため、CNVkitのarm-levelアーティファクトより正本として優先する。
    ファイルが無ければ None を返し、呼び出し側はCNVkit版にフォールバック。"""
    path = os.path.join(results_dir, 'cnv', 'ensemble', 'cnv_ensemble_final.tsv')
    if not os.path.exists(path):
        return None
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        idx = {h: i for i, h in enumerate(header)}
        rows = [ln.rstrip('\n').split('\t') for ln in f if ln.strip()]

    def g(r, name, d=''):
        i = idx.get(name)
        return r[i] if (i is not None and i < len(r)) else d

    pri_rank = {'P1_Pathogenic': 10, 'P2_LikelyPathogenic': 8,
                'P3_VUS': 4, 'P4_LikelyBenign': 1}
    all_rows, prio_rows = [], []
    for r in rows:
        priority = g(r, 'Priority')
        reason = g(r, 'Priority_Reason')
        try:
            size_kb = (int(g(r, 'end')) - int(g(r, 'start'))) / 1000.0
        except (ValueError, TypeError):
            size_kb = 0.0
        hi = g(r, 'HI3_gene_names'); tsg = g(r, 'TS3_gene_names')
        genes = '; '.join([x for x in [hi, tsg] if x]) or '-'
        rec = {
            'Rank': 0, 'Inheritance': 'singleton',
            'CNV_Type': g(r, 'type'),
            'Chrom': g(r, 'chrom'), 'Start': g(r, 'start'), 'End': g(r, 'end'),
            'Size_kb': f"{size_kb:.1f}",
            'Log2_Proband': g(r, 'log2_ratio') or '0.000',
            'CN_Proband': g(r, 'copy_number'),
            'Zygosity': g(r, 'Zygosity'),
            'Callers': g(r, 'callers'), 'N_Callers': g(r, 'n_callers'),
            'mean_MAPQ': g(r, 'mean_MAPQ'),
            'Probes': g(r, 'number_of_targets'),
            'Genes': genes, 'Disease_Genes': genes,
            'OMIM_morbid': g(r, 'N_OMIM_morbid'),
            'Max_Pop_AF': g(r, 'Max_Pop_AF'),
            'ACMG_class': g(r, 'ACMG_class'),
            'Priority': priority,
            'Mappability_flag': g(r, 'Mappability_flag'),
            'Confirmation_method': g(r, 'Confirmation_method'),
            'Priority_Score': pri_rank.get(priority, 0),
            'Evidence': reason,
        }
        all_rows.append(rec)
        # 優先 = 病的/疑い、または 疾患遺伝子で直交確認要(INDETERMINATE)
        if priority in ('P1_Pathogenic', 'P2_LikelyPathogenic') or 'INDETERMINATE' in reason:
            prio_rows.append(rec)
    all_rows.sort(key=lambda x: (-x['Priority_Score'], x['Chrom']))
    prio_rows.sort(key=lambda x: (-x['Priority_Score'], x['Chrom']))
    for i, rec in enumerate(prio_rows, 1):
        rec['Rank'] = i
    log(f"  CNV(ensemble正本): {len(all_rows)} CNV, priority/直交確認要 {len(prio_rows)} "
        f"(低MAPQ偽欠失は除外済み・CNVkit arm-levelではなく補正済みensembleを使用)")
    return prio_rows, all_rows


def main():
    parser = argparse.ArgumentParser(
        description='SV/CNV/Repeat/Mosaic/mtDNA 統合トリオ解析')
    parser.add_argument('--results-dir', required=True,
                        help='Results directory (e.g., /path/to/results/SAMPLE01)')
    parser.add_argument('--integrated-dir', default=None,
                        help='Pre-processed files directory (default: results-dir/sv_cnv_integrated)')
    parser.add_argument('--output', required=True,
                        help='Output Excel file path')
    parser.add_argument('--gene-bed',
                        default='/home/user/NGS/tools/AnnotSV/share/AnnotSV/Annotations_Human/Genes/GRCh38/genes.ENSEMBL.sorted.bed',
                        help='Gene BED file')
    parser.add_argument('--constraint',
                        default='/home/user/NGS/tools/ensembl-vep/.vep/PluginData/gnomAD/gnomad.v4.1.constraint_metrics.tsv',
                        help='gnomAD constraint metrics file')
    parser.add_argument('--sample-prefix', default='',
                        help='Sample name prefix (auto-detected if empty)')
    parser.add_argument('--proband-id', default='108A',
                        help='Proband sample ID suffix (e.g., 108A)')
    parser.add_argument('--father-id', default='109A',
                        help='Father sample ID suffix')
    parser.add_argument('--mother-id', default='110A',
                        help='Mother sample ID suffix')
    parser.add_argument('--target-bed', default=None,
                        help='WES target BED for ME on-target annotation')

    args = parser.parse_args()

    results_dir = args.results_dir
    integrated_dir = args.integrated_dir or os.path.join(results_dir, 'sv_cnv_integrated')
    output_dir = os.path.dirname(args.output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    proband_id = args.proband_id
    father_id = args.father_id
    mother_id = args.mother_id

    log("=" * 70)
    if _is_singleton(father_id, mother_id):
        log("SV/CNV/Repeat/Mosaic/mtDNA 統合 Singleton 解析")
    else:
        log("SV/CNV/Repeat/Mosaic/mtDNA 統合トリオ解析")
    log("=" * 70)
    log(f"Results: {results_dir}")
    log(f"Output: {args.output}")
    if _is_singleton(father_id, mother_id):
        log(f"Singleton: proband={proband_id} (no parents)")
    else:
        log(f"Trio: proband={proband_id}, father={father_id}, mother={mother_id}")

    # Auto-detect sample prefix if not provided
    sample_prefix = args.sample_prefix
    if not sample_prefix:
        sample_prefix = detect_sample_prefix(results_dir, [proband_id, father_id, mother_id])
    log(f"Sample prefix: '{sample_prefix}'")

    # Initialize annotation engine
    log("Loading annotation databases...")
    annotator = AnnotationEngine(args.gene_bed, args.constraint)

    # 1. SV Trio Analysis
    sv_results = analyze_sv_trio(
        annotator,
        os.path.join(results_dir, 'sv'),
        integrated_dir,
        sample_prefix,
        proband_id, father_id, mother_id
    )

    # 2. CNV Analysis — 補正済み ensemble を正本として優先(低MAPQ偽欠失除去/ACMG/直交確認
    #    反映)。無い場合のみ CNVkit版(arm-level)にフォールバック。
    _ens = analyze_cnv_ensemble(results_dir)
    if _ens is not None:
        cnv_priority, cnv_all = _ens
    else:
        cnv_priority, cnv_all = analyze_cnv_trio(
            annotator,
            os.path.join(results_dir, 'cnv'),
            sample_prefix,
            proband_id, father_id, mother_id
        )

    # 3. Repeat Expansion Analysis
    repeat_results = analyze_repeat_trio(
        os.path.join(results_dir, 'repeat'),
        sample_prefix,
        proband_id, father_id, mother_id
    )

    # 4. Mosaic Analysis
    mosaic_results = analyze_mosaic(annotator, integrated_dir, proband_id)

    # 5. mtDNA Analysis
    mtdna_results = analyze_mtdna(
        os.path.join(results_dir, 'mtdna'),
        sample_prefix,
        proband_id, father_id, mother_id
    )

    # 6. Mobile Element Insertion (SCRAMble)
    me_results = analyze_me_singleton(
        os.path.join(results_dir, 'me_insertion'),
        sample_prefix,
        proband_id,
        target_bed_path=args.target_bed,
        gene_bed_path=args.gene_bed,
    )

    # 7. Generate unified Excel report
    trio_ids = {'proband': proband_id, 'father': father_id, 'mother': mother_id}
    generate_excel_report(
        args.output,
        sv_results, cnv_priority, cnv_all,
        repeat_results, mosaic_results, mtdna_results,
        trio_ids=trio_ids, me_results=me_results,
    )

    # Summary
    log("=" * 70)
    log("解析完了サマリー")
    log("=" * 70)
    is_singleton_summary = _is_singleton(father_id, mother_id)
    if is_singleton_summary:
        log(f"  Mode: Singleton (proband={proband_id}, parents unavailable)")
        log(f"  SV: {len(sv_results)} variants (singleton - inheritance unavailable)")
        log(f"  CNV: {len(cnv_all)} aberrant segments (singleton - inheritance unavailable)")
    else:
        log(f"  SV: {len(sv_results)} variants "
            f"({sum(1 for r in sv_results if r['Inheritance'] == 'de_novo')} de novo)")
        log(f"  CNV: {len(cnv_all)} aberrant segments "
            f"({sum(1 for r in cnv_all if r['Inheritance'] == 'de_novo')} de novo)")
    log(f"  Repeat: {len(repeat_results)} loci "
        f"({sum(1 for r in repeat_results if r['Proband_Status'] in ('PATHOGENIC', 'PRE-MUTATION'))} expanded)")
    log(f"  Mosaic: {len(mosaic_results)} candidates")
    log(f"  ME: {len(me_results)} insertions "
        f"({sum(1 for r in me_results if r['On_Target']=='YES')} on-target, "
        f"{sum(1 for r in me_results if r['Genes']!='-')} gene-overlapping)")
    log(f"  mtDNA: {len(mtdna_results)} variants "
        f"({sum(1 for r in mtdna_results if r['MITOMAP_Disease'] != '-')} MITOMAP hits)")
    log(f"  Report: {args.output}")

    return 0


if __name__ == '__main__':
    sys.exit(main())
