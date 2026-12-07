#!/usr/bin/env python3
"""
VCF to Excel Converter with Tier-based Column Ordering and Color Coding (v3.0)

Tier Structure:
  Tier 1: Basic Info (Position, Gene, Variant) - Blue
  Tier 2: Clinical Significance (ClinVar, HGMD) - Red
  Tier 3: Sample Info (GT, DP, GQ) - Green
  Tier 4: Pathogenicity Scores (REVEL, CADD, AlphaMissense) - Orange
  Tier 5: Splicing (SpliceAI) - Yellow
  Tier 6: Population Frequency (gnomAD, AllofUs) - Purple
  Tier 7: Gene Constraint (pLI, LOEUF) - Cyan
  Tier 8: Disease Related (OMIM, HPO, Orphanet) - Magenta
  Tier 9+: Additional Predictions, Conservation, Function - Gray

Row Highlighting:
  - P/LP (Pathogenic/Likely Pathogenic): Red background
  - HGMD DM (Disease Mutation): Pink background
  - AlphaMissense > 0.9: Orange background
  - SpliceAI > 0.8: Yellow background

Usage:
  python vcf_to_excel.py input.vcf.gz output.xlsx
  python vcf_to_excel.py input.vcf.gz  # output will be input.xlsx
"""

import sys
import gzip
import re
from pathlib import Path

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
except ImportError:
    print("Error: openpyxl not installed. Run: pip install openpyxl")
    sys.exit(1)

# ============================================================================
# Tier Header Color Definitions
# ============================================================================
TIER_COLORS = {
    1: PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid"),   # Blue - Basic
    2: PatternFill(start_color="C00000", end_color="C00000", fill_type="solid"),   # Red - Clinical
    3: PatternFill(start_color="548235", end_color="548235", fill_type="solid"),   # Green - Sample
    4: PatternFill(start_color="ED7D31", end_color="ED7D31", fill_type="solid"),   # Orange - Pathogenicity
    5: PatternFill(start_color="BF9000", end_color="BF9000", fill_type="solid"),   # Gold - Splicing
    6: PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),   # Purple - Frequency
    7: PatternFill(start_color="00B0F0", end_color="00B0F0", fill_type="solid"),   # Cyan - Constraint
    8: PatternFill(start_color="C55A11", end_color="C55A11", fill_type="solid"),   # Brown - Disease
    9: PatternFill(start_color="767171", end_color="767171", fill_type="solid"),   # Gray - Others
}

# Row highlighting colors
FILL_PLP = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")      # Light Red
FILL_HGMD = PatternFill(start_color="FFCCFF", end_color="FFCCFF", fill_type="solid")     # Light Pink
FILL_AM = PatternFill(start_color="FFE6CC", end_color="FFE6CC", fill_type="solid")       # Light Orange
FILL_SPLICEAI = PatternFill(start_color="FFFFCC", end_color="FFFFCC", fill_type="solid") # Light Yellow

FONT_HEADER = Font(color="FFFFFF", bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'),
    right=Side(style='thin'),
    top=Side(style='thin'),
    bottom=Side(style='thin')
)

# ============================================================================
# Tier Column Definitions
# ============================================================================

# Tier 1: Basic Info (Position, Gene, Variant)
TIER1_BASIC = [
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT',
    'HGVSc', 'HGVSp', 'HGVSg',
    'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'MANE',
    'Feature', 'Feature_type', 'BIOTYPE',
    'EXON', 'INTRON', 'Protein_position', 'Amino_acids', 'Codons',
    'CDS_position', 'cDNA_position',
    'STRAND', 'TSL', 'APPRIS', 'CCDS', 'FLAGS',
    'ENSP', 'SWISSPROT', 'TREMBL', 'UNIPARC', 'UNIPROT_ISOFORM',
    'HGNC_ID', 'SYMBOL_SOURCE',
    'VARIANT_CLASS', 'ZYG', 'Allele',
]

# Tier 2: Clinical Significance (ClinVar, HGMD)
TIER2_CLINICAL = [
    # ClinVar
    'clinvar_clnsig', 'clinvar_trait', 'clinvar_review', 'clinvar_id', 'clinvar_hgvs',
    'clinvar_OMIM_id', 'clinvar_Orphanet_id',
    'CLIN_SIG', 'ClinVar', 'ClinVar_CLNSIG', 'ClinVar_CLNREVSTAT', 'ClinVar_CLNDN',
    # HGMD
    'HGMD_CLASS', 'HGMD_PHEN', 'HGMD', 'HGMD_RANKSCORE', 'HGMD_ID',
    # Calculated
    'P/LP', 'HGMD_DM',
]

# Tier 3: Sample Info (will be dynamically populated)
# Format: {sample}_GT, {sample}_DP, {sample}_GQ, {sample}_AD, {sample}_AB, {sample}_VAF

# Tier 4: Pathogenicity Scores
TIER4_PATHOGENICITY = [
    # Main scores (most important first)
    'REVEL_score', 'REVEL_rankscore',
    'CADD_phred', 'CADD_raw',
    'AlphaMissense_score', 'AlphaMissense_pred', 'AlphaMissense_rankscore', 'AlphaMissense_calc',
    'popEVE_score', 'popEVE_pred',
    'MVP_score', 'gMVP_score',
    'MPC_score',
    # Integrated predictors
    'BayesDel_addAF_score', 'BayesDel_addAF_pred', 'BayesDel_noAF_score',
    'MetaRNN_score', 'MetaRNN_pred',
    'MetaSVM_score', 'MetaSVM_pred',
    'MetaLR_score', 'MetaLR_pred',
    'ClinPred_score', 'ClinPred_pred',
    # AI/ML predictors
    'MutPred2_score', 'MutPred2_pred',
    'ESM1b_score', 'ESM1b_pred',
    'PrimateAI_score', 'PrimateAI_pred',
    'DEOGEN2_score', 'DEOGEN2_pred',
    # Traditional predictors
    'SIFT_score', 'SIFT_pred', 'SIFT4G_score', 'SIFT4G_pred', 'SIFT',
    'Polyphen2_HDIV_score', 'Polyphen2_HDIV_pred',
    'Polyphen2_HVAR_score', 'Polyphen2_HVAR_pred', 'PolyPhen',
    'MutationTaster_score', 'MutationTaster_pred',
    'MutationAssessor_score', 'MutationAssessor_pred',
    'PROVEAN_score', 'PROVEAN_pred',
    'M-CAP_score', 'M-CAP_pred',
    'VEST4_score',
    'MisFit_D_score', 'MisFit_S_score',
]

# Tier 5: Splicing
TIER5_SPLICING = [
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
    'SpliceAI_pred_SYMBOL', 'SpliceAI_max',
]

# Tier 6: Population Frequency
TIER6_FREQUENCY = [
    # gnomAD 4.1 (main)
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_nhomalt',
    'gnomAD4.1_joint_AC', 'gnomAD4.1_joint_AN', 'gnomAD4.1_joint_flag',
    'gnomAD4.1_joint_AFR_AF', 'gnomAD4.1_joint_AMR_AF', 'gnomAD4.1_joint_ASJ_AF',
    'gnomAD4.1_joint_EAS_AF', 'gnomAD4.1_joint_FIN_AF', 'gnomAD4.1_joint_NFE_AF',
    'gnomAD4.1_joint_SAS_AF', 'gnomAD4.1_joint_POPMAX_nhomalt',
    # Other databases
    'AllofUs_ALL_AF', 'AllofUs_POPMAX_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    # gnomAD exome/genome
    'gnomADe_AF', 'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF',
    'gnomADe_EAS_AF', 'gnomADe_FIN_AF', 'gnomADe_MID_AF', 'gnomADe_NFE_AF',
    'gnomADe_REMAINING_AF', 'gnomADe_SAS_AF',
    'gnomADg_AF', 'gnomADg_AFR_AF', 'gnomADg_AMI_AF', 'gnomADg_AMR_AF',
    'gnomADg_ASJ_AF', 'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_MID_AF',
    'gnomADg_NFE_AF', 'gnomADg_REMAINING_AF', 'gnomADg_SAS_AF',
    # 1000 Genomes / ExAC
    'AF', 'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF', 'MAX_AF', 'MAX_AF_POPS',
]

# Tier 7: Gene Constraint
TIER7_CONSTRAINT = [
    'gnomAD_pLI', 'gnomAD_LOEUF', 'gnomAD_MOEUF',
    'gnomAD_pNull', 'gnomAD_pRec',
    'gnomAD_lof_oe', 'gnomAD_mis_oe',
    'ExAC_pLI', 'ExAC_pNull', 'ExAC_pRec',
    'LoFtool_score', 'RVIS_ExAC', 'RVIS_percentile_ExAC', 'RVIS_EVS',
    'Essential_gene', 'Essential_gene_CRISPR', 'Essential_gene_CRISPR2',
    'P_HI_', 'P_rec_', 'HIPred', 'HIPred_score',
    'GDI', 'GDI_Phred', 'GHIS',
    'ClinGen_Haploinsufficiency_Score', 'ClinGen_Haploinsufficiency_Description',
]

# Tier 8: Disease Related
TIER8_DISEASE = [
    # OMIM
    'OMIM_id', 'MIM_id', 'MIM_phenotype_id', 'MIM_disease', 'Disease_description',
    # HPO
    'HPO_id', 'HPO_name',
    # Orphanet
    'Orphanet_disorder', 'Orphanet_disorder_id', 'Orphanet_association_type',
    # GenCC
    'GenCC_disease_title', 'GenCC_id', 'GenCC_impact_class', 'GenCC_model_of_inheritance',
    # G2P
    'G2P_complete', 'G2P_flag', 'G2P_gene_req',
]

# Tier 9: Additional (Conservation, Function, etc.)
TIER9_ADDITIONAL = [
    # Conservation
    'GERP++_RS',
    'phastCons100way_vertebrate', 'phastCons470way_mammalian',
    'phyloP100way_vertebrate', 'phyloP470way_mammalian',
    # Domains / Function
    'DOMAINS', 'Interpro_domain', 'Function_description',
    'GO_biological_process', 'GO_cellular_component', 'GO_molecular_function',
    'Pathway_KEGG__full', 'Pathway_KEGG__id', 'Pathway_Uniprot_',
    # Model organisms
    'MGI_mouse_gene', 'MGI_mouse_phenotype',
    'ZFIN_zebrafish_gene', 'ZFIN_zebrafish_phenotype_quality',
    # Others
    'Existing_variation', 'PUBMED', 'Known_rec_info', 'miRNA',
    'TRANSCRIPTION_FACTORS', 'MOTIF_NAME', 'MOTIF_POS', 'MOTIF_SCORE_CHANGE',
    'HIGH_INF_POS', 'HGVS_OFFSET', 'Ancestral_allele',
    'DISTANCE', 'SOURCE', 'GENE_PHENO', 'PHENO', 'SOMATIC', 'IND',
]


def parse_csq_header(header_line):
    """Parse VEP CSQ header to get field names"""
    match = re.search(r'Format: ([^"]+)', header_line)
    if match:
        return match.group(1).split('|')
    return []


def clean_dbnsfp_value(value):
    """Clean up dbNSFP values"""
    if not value:
        return ''

    cleaned = re.sub(r'^[.&]+$', '', value)
    cleaned = re.sub(r'\.&(?=\.&|\.?$)', '', cleaned)
    cleaned = re.sub(r'^\.&', '', cleaned)
    cleaned = re.sub(r'&\.(?=&|$)', '&', cleaned)
    cleaned = re.sub(r'^\.+$', '', cleaned)
    cleaned = re.sub(r'&+$', '', cleaned)
    cleaned = re.sub(r'^&+', '', cleaned)

    if cleaned and not re.match(r'^[\d.&]+$', cleaned):
        if len(cleaned) > 20 and '_' in cleaned:
            cleaned = cleaned.replace('_', ' ')
        cleaned = cleaned.replace('&', '; ')
        cleaned = re.sub(r'\s+', ' ', cleaned)

    return cleaned.strip()


def parse_csq(csq_str, csq_fields):
    """Parse CSQ annotation and return dict for canonical transcript"""
    result = {}
    if not csq_str or not csq_fields:
        return result

    transcripts = csq_str.split(',')

    chosen = transcripts[0]
    for t in transcripts:
        parts = t.split('|')
        canonical_idx = None
        for i, field in enumerate(csq_fields):
            if field == 'CANONICAL':
                canonical_idx = i
                break
        if canonical_idx and len(parts) > canonical_idx and parts[canonical_idx] == 'YES':
            chosen = t
            break

    parts = chosen.split('|')
    for i, field in enumerate(csq_fields):
        if i < len(parts):
            result[field] = clean_dbnsfp_value(parts[i])
        else:
            result[field] = ''

    return result


def get_spliceai_max(info_str, csq_data):
    """Get maximum SpliceAI score"""
    max_score = 0.0

    spliceai_match = re.search(r'SpliceAI[^=]*=([^;]+)', info_str)
    if spliceai_match:
        parts = spliceai_match.group(1).split('|')
        for p in parts:
            try:
                score = float(p)
                max_score = max(max_score, score)
            except ValueError:
                pass

    spliceai_fields = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                       'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']
    for field in spliceai_fields:
        if field in csq_data and csq_data[field]:
            try:
                score = float(csq_data[field])
                max_score = max(max_score, score)
            except ValueError:
                pass

    return max_score


def get_alphamissense(csq_data):
    """Get AlphaMissense score"""
    am_fields = ['AlphaMissense_score', 'am_pathogenicity', 'AlphaMissense_pred',
                 'AM_score', 'AlphaMissense']
    for field in am_fields:
        if field in csq_data and csq_data[field]:
            try:
                val = csq_data[field]
                if val.replace('.', '').replace('-', '').isdigit() or '.' in val:
                    return float(val)
            except ValueError:
                pass
    return 0.0


def is_pathogenic(info_str, csq_data):
    """Check if variant is Pathogenic or Likely Pathogenic"""
    clinvar_fields = ['CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig', 'CLNSIG']
    for field in clinvar_fields:
        if field in csq_data and csq_data[field]:
            val = csq_data[field].lower()
            if ('pathogenic' in val or 'likely_pathogenic' in val) and 'conflicting' not in val:
                return True

    clinvar_match = re.search(r'CLNSIG=([^;]+)', info_str)
    if clinvar_match:
        val = clinvar_match.group(1).lower()
        if ('pathogenic' in val or 'likely_pathogenic' in val) and 'conflicting' not in val:
            return True

    return False


def is_hgmd_dm(info_str, csq_data):
    """Check if variant is HGMD DM"""
    hgmd_match = re.search(r'HGMD[^=]*=([^;]+)', info_str)
    if hgmd_match:
        val = hgmd_match.group(1).upper()
        if val == 'DM' or 'DM|' in val or '|DM' in val:
            return True

    if 'HGMD_CLASS' in csq_data and csq_data['HGMD_CLASS']:
        val = csq_data['HGMD_CLASS'].upper().strip()
        if val == 'DM':
            return True

    if 'HGMD' in csq_data and csq_data['HGMD']:
        val = csq_data['HGMD'].upper()
        if val == 'DM' or 'DM|' in val or '|DM' in val:
            return True

    return False


def parse_vcf(vcf_path):
    """Parse VCF file and return list of records"""
    records = {}
    csq_fields = []
    sample_names = []

    opener = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'

    with opener(vcf_path, mode) as f:
        for line in f:
            line = line.strip()

            if line.startswith('##INFO=<ID=CSQ'):
                csq_fields = parse_csq_header(line)
                continue

            if line.startswith('#CHROM'):
                header_parts = line[1:].split('\t')
                if len(header_parts) > 9:
                    sample_names = header_parts[9:]
                continue

            if line.startswith('#'):
                continue

            fields = line.split('\t')
            if len(fields) < 8:
                continue

            chrom, pos, vid, ref, alt, qual, filt, info = fields[:8]
            variant_key = f"{chrom}:{pos}:{ref}:{alt}"

            if variant_key in records:
                existing = records[variant_key]
                if len(fields) > 9:
                    format_fields = fields[8].split(':')
                    gt_idx = format_fields.index('GT') if 'GT' in format_fields else 0
                    dp_idx = format_fields.index('DP') if 'DP' in format_fields else -1
                    gq_idx = format_fields.index('GQ') if 'GQ' in format_fields else -1
                    ad_idx = format_fields.index('AD') if 'AD' in format_fields else -1

                    for i, sample_data in enumerate(fields[9:]):
                        sample_values = sample_data.split(':')
                        sample_name = sample_names[i] if i < len(sample_names) else f'Sample_{i+1}'

                        if f'{sample_name}_GT' not in existing:
                            gt = sample_values[gt_idx] if gt_idx < len(sample_values) else './.'
                            dp = sample_values[dp_idx] if dp_idx >= 0 and dp_idx < len(sample_values) else ''
                            gq = sample_values[gq_idx] if gq_idx >= 0 and gq_idx < len(sample_values) else ''
                            ad = sample_values[ad_idx] if ad_idx >= 0 and ad_idx < len(sample_values) else ''

                            ab, vaf = '', ''
                            if ad and ',' in ad:
                                try:
                                    ad_values = [int(x) for x in ad.split(',')]
                                    if len(ad_values) >= 2:
                                        total = ad_values[0] + ad_values[1]
                                        if total > 0:
                                            ab = f'{ad_values[1] / total:.3f}'
                                            vaf = f'{ad_values[1] / total * 100:.1f}%'
                                except (ValueError, IndexError):
                                    pass

                            existing[f'{sample_name}_GT'] = gt
                            existing[f'{sample_name}_DP'] = dp
                            existing[f'{sample_name}_GQ'] = gq
                            existing[f'{sample_name}_AD'] = ad
                            existing[f'{sample_name}_AB'] = ab
                            existing[f'{sample_name}_VAF'] = vaf
                continue

            csq_data = {}
            csq_match = re.search(r'CSQ=([^;]+)', info)
            if csq_match and csq_fields:
                csq_data = parse_csq(csq_match.group(1), csq_fields)

            spliceai_max = get_spliceai_max(info, csq_data)
            am_score = get_alphamissense(csq_data)
            plp = is_pathogenic(info, csq_data)
            hgmd_dm = is_hgmd_dm(info, csq_data)

            genotypes = {}
            if len(fields) > 9:
                format_fields = fields[8].split(':')
                gt_idx = format_fields.index('GT') if 'GT' in format_fields else 0
                dp_idx = format_fields.index('DP') if 'DP' in format_fields else -1
                gq_idx = format_fields.index('GQ') if 'GQ' in format_fields else -1
                ad_idx = format_fields.index('AD') if 'AD' in format_fields else -1

                for i, sample_data in enumerate(fields[9:]):
                    sample_values = sample_data.split(':')
                    sample_name = sample_names[i] if i < len(sample_names) else f'Sample_{i+1}'

                    gt = sample_values[gt_idx] if gt_idx < len(sample_values) else './.'
                    dp = sample_values[dp_idx] if dp_idx >= 0 and dp_idx < len(sample_values) else ''
                    gq = sample_values[gq_idx] if gq_idx >= 0 and gq_idx < len(sample_values) else ''
                    ad = sample_values[ad_idx] if ad_idx >= 0 and ad_idx < len(sample_values) else ''

                    ab, vaf = '', ''
                    if ad and ',' in ad:
                        try:
                            ad_values = [int(x) for x in ad.split(',')]
                            if len(ad_values) >= 2:
                                total = ad_values[0] + ad_values[1]
                                if total > 0:
                                    ab = f'{ad_values[1] / total:.3f}'
                                    vaf = f'{ad_values[1] / total * 100:.1f}%'
                        except (ValueError, IndexError):
                            pass

                    genotypes[sample_name] = {'GT': gt, 'DP': dp, 'GQ': gq, 'AD': ad, 'AB': ab, 'VAF': vaf}

            record = {
                'CHROM': chrom,
                'POS': pos,
                'ID': vid if vid != '.' else '',
                'REF': ref,
                'ALT': alt,
                'QUAL': qual,
                'FILTER': filt,
            }

            for field, value in csq_data.items():
                record[field] = value

            record['SpliceAI_max'] = f'{spliceai_max:.3f}' if spliceai_max > 0 else ''
            record['AlphaMissense_calc'] = f'{am_score:.3f}' if am_score > 0 else ''
            record['P/LP'] = 'Yes' if plp else ''
            record['HGMD_DM'] = 'Yes' if hgmd_dm else ''

            record['_is_plp'] = plp
            record['_is_hgmd_dm'] = hgmd_dm
            record['_am_score'] = am_score
            record['_spliceai_score'] = spliceai_max

            for sample_name, gt_data in genotypes.items():
                record[f'{sample_name}_GT'] = gt_data['GT']
                record[f'{sample_name}_DP'] = gt_data['DP']
                record[f'{sample_name}_GQ'] = gt_data['GQ']
                record[f'{sample_name}_AD'] = gt_data['AD']
                record[f'{sample_name}_AB'] = gt_data['AB']
                record[f'{sample_name}_VAF'] = gt_data['VAF']

            records[variant_key] = record

    return list(records.values()), sample_names


def build_column_order(records, sample_names):
    """Build column order by Tier with tier mapping"""

    # Get all columns from records
    all_cols = set()
    for record in records:
        for key in record.keys():
            if not key.startswith('_'):
                all_cols.add(key)

    # Build sample columns (Tier 3)
    tier3_sample = []
    for sample in sample_names:
        tier3_sample.extend([
            f'{sample}_GT', f'{sample}_DP', f'{sample}_GQ',
            f'{sample}_AD', f'{sample}_AB', f'{sample}_VAF'
        ])

    # Define tier order
    tier_definitions = [
        (1, TIER1_BASIC),
        (2, TIER2_CLINICAL),
        (3, tier3_sample),
        (4, TIER4_PATHOGENICITY),
        (5, TIER5_SPLICING),
        (6, TIER6_FREQUENCY),
        (7, TIER7_CONSTRAINT),
        (8, TIER8_DISEASE),
        (9, TIER9_ADDITIONAL),
    ]

    ordered_cols = []
    col_to_tier = {}
    added = set()

    for tier_num, tier_cols in tier_definitions:
        for col in tier_cols:
            if col in all_cols and col not in added:
                ordered_cols.append(col)
                col_to_tier[col] = tier_num
                added.add(col)

    # Add remaining columns as Tier 9
    remaining = sorted([c for c in all_cols if c not in added])
    for col in remaining:
        ordered_cols.append(col)
        col_to_tier[col] = 9

    return ordered_cols, col_to_tier


def write_excel(records, output_path, sample_names):
    """Write records to Excel with Tier-based header colors"""

    if not records:
        print("Warning: No variants to write")
        return

    # Build column order
    ordered_cols, col_to_tier = build_column_order(records, sample_names)

    print(f"  Output columns: {len(ordered_cols)}")

    # Count columns per tier
    tier_counts = {}
    for col, tier in col_to_tier.items():
        tier_counts[tier] = tier_counts.get(tier, 0) + 1

    print(f"  Tier distribution:")
    tier_names = {
        1: "Basic Info", 2: "Clinical", 3: "Sample",
        4: "Pathogenicity", 5: "Splicing", 6: "Frequency",
        7: "Constraint", 8: "Disease", 9: "Additional"
    }
    for tier in sorted(tier_counts.keys()):
        print(f"    Tier {tier} ({tier_names.get(tier, 'Other')}): {tier_counts[tier]} cols")

    # Create workbook
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = 'Variants'

    # Write header with tier colors
    for col_idx, col_name in enumerate(ordered_cols, 1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        tier = col_to_tier.get(col_name, 9)
        cell.fill = TIER_COLORS.get(tier, TIER_COLORS[9])
        cell.font = FONT_HEADER
        cell.alignment = Alignment(horizontal='center')
        cell.border = THIN_BORDER

    # Write data with row highlighting
    for row_idx, record in enumerate(records, 2):
        row_fill = None
        if record.get('_is_plp', False):
            row_fill = FILL_PLP
        elif record.get('_is_hgmd_dm', False):
            row_fill = FILL_HGMD
        elif record.get('_am_score', 0) > 0.9:
            row_fill = FILL_AM
        elif record.get('_spliceai_score', 0) > 0.8:
            row_fill = FILL_SPLICEAI

        for col_idx, col_name in enumerate(ordered_cols, 1):
            value = record.get(col_name, '')
            cell = ws.cell(row=row_idx, column=col_idx, value=value)
            cell.border = THIN_BORDER

            if row_fill:
                cell.fill = row_fill

    # Adjust column widths
    for col_idx, col_name in enumerate(ordered_cols, 1):
        max_length = len(str(col_name))
        for row in ws.iter_rows(min_row=2, max_row=min(ws.max_row, 100), min_col=col_idx, max_col=col_idx):
            for cell in row:
                try:
                    if cell.value:
                        max_length = max(max_length, len(str(cell.value)))
                except:
                    pass
        adjusted_width = min(max_length + 2, 50)
        ws.column_dimensions[openpyxl.utils.get_column_letter(col_idx)].width = adjusted_width

    # Freeze header row
    ws.freeze_panes = 'A2'

    # Add auto-filter
    ws.auto_filter.ref = ws.dimensions

    # Save
    wb.save(output_path)
    print(f"Saved: {output_path}")

    # Print summary
    total = len(records)
    plp_count = sum(1 for r in records if r.get('_is_plp', False))
    hgmd_count = sum(1 for r in records if r.get('_is_hgmd_dm', False))
    am_count = sum(1 for r in records if r.get('_am_score', 0) > 0.9)
    spliceai_count = sum(1 for r in records if r.get('_spliceai_score', 0) > 0.8)

    print(f"  Total variants: {total}")
    print(f"  P/LP (red row): {plp_count}")
    print(f"  HGMD DM (pink row): {hgmd_count}")
    print(f"  AlphaMissense>0.9 (orange row): {am_count}")
    print(f"  SpliceAI>0.8 (yellow row): {spliceai_count}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python vcf_to_excel.py <input.vcf.gz> [output.xlsx]")
        print("\nTier Header Colors:")
        print("  Tier 1 (Blue):    Basic Info (Position, Gene, Variant)")
        print("  Tier 2 (Red):     Clinical (ClinVar, HGMD)")
        print("  Tier 3 (Green):   Sample Info (GT, DP, GQ)")
        print("  Tier 4 (Orange):  Pathogenicity Scores")
        print("  Tier 5 (Gold):    Splicing (SpliceAI)")
        print("  Tier 6 (Purple):  Population Frequency")
        print("  Tier 7 (Cyan):    Gene Constraint")
        print("  Tier 8 (Brown):   Disease Related")
        print("  Tier 9 (Gray):    Additional")
        print("\nRow Highlighting:")
        print("  Red:    P/LP (Pathogenic/Likely Pathogenic)")
        print("  Pink:   HGMD DM (Disease Mutation)")
        print("  Orange: AlphaMissense > 0.9")
        print("  Yellow: SpliceAI > 0.8")
        sys.exit(1)

    vcf_path = Path(sys.argv[1])
    if not vcf_path.exists():
        print(f"Error: VCF file not found: {vcf_path}")
        sys.exit(1)

    if len(sys.argv) >= 3:
        output_path = sys.argv[2]
    else:
        output_path = str(vcf_path).replace('.vcf.gz', '.xlsx').replace('.vcf', '.xlsx')

    print(f"Parsing: {vcf_path}")
    records, sample_names = parse_vcf(vcf_path)

    if not records:
        print("Warning: No variants found in VCF")
        return

    write_excel(records, output_path, sample_names)


if __name__ == '__main__':
    main()
