#!/usr/bin/env python3
"""
Slivar VCF to Excel Converter using pysam (v2.1)

Fast C-based VCF parsing with full CSQ field extraction.
Tier-based column ordering with pathogenicity highlighting.
Supports MINIMAL, STANDARD, and COMPREHENSIVE output modes.

Usage:
  python slivar_to_excel_pysam.py input.vcf.gz [output.xlsx] [--mode minimal|standard|comprehensive]

Output Modes:
  minimal       - Essential clinical columns only (~50 columns)
  standard      - Balanced clinical columns (default, ~100 columns)
  comprehensive - All available columns (~250+ columns)
"""

import sys
import os
import re
import subprocess
from pathlib import Path

try:
    import pysam
except ImportError:
    print("Error: pysam not installed. Run: pip install pysam", file=sys.stderr)
    sys.exit(1)

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    print("Error: openpyxl not installed. Run: pip install openpyxl", file=sys.stderr)
    sys.exit(1)

# =============================================================================
# Tier Color Definitions (臨床的重要度順)
# =============================================================================
# Tier 1: 遺伝子・影響 (Gene & Consequence) - 青
# Tier 2: 遺伝形式・表現型 (Inheritance & Phenotype) - マゼンタ
# Tier 3: 臨床的病原性 (Clinical Pathogenicity) - 赤
# Tier 4: サンプル情報 (Sample Genotypes) - 緑
# Tier 5: 病原性予測 (In-silico Predictions) - オレンジ
# Tier 6: スプライシング (Splicing) - ゴールド
# Tier 7: 集団頻度 (Population Frequency) - 紫
# Tier 8: 遺伝子制約 (Gene Constraint) - シアン
# Tier 9: 変異詳細 (Variant Details) - グレー
# =============================================================================

TIER_COLORS = {
    1: PatternFill(start_color="2E75B6", end_color="2E75B6", fill_type="solid"),  # 青 - Gene
    2: PatternFill(start_color="C00080", end_color="C00080", fill_type="solid"),  # マゼンタ - Phenotype
    3: PatternFill(start_color="C00000", end_color="C00000", fill_type="solid"),  # 赤 - ClinVar/HGMD
    4: PatternFill(start_color="548235", end_color="548235", fill_type="solid"),  # 緑 - Sample GT
    5: PatternFill(start_color="ED7D31", end_color="ED7D31", fill_type="solid"),  # オレンジ - Predictions
    6: PatternFill(start_color="BF9000", end_color="BF9000", fill_type="solid"),  # ゴールド - SpliceAI
    7: PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),  # 紫 - Population AF
    8: PatternFill(start_color="00B0F0", end_color="00B0F0", fill_type="solid"),  # シアン - Gene Constraint
    9: PatternFill(start_color="767171", end_color="767171", fill_type="solid"),  # グレー - Details
}

# Tier name descriptions for legend
TIER_NAMES = {
    1: "Gene & Consequence (遺伝子・影響)",
    2: "Inheritance & Phenotype (遺伝形式・表現型)",
    3: "Clinical Pathogenicity (臨床的病原性)",
    4: "Sample Genotypes (サンプル情報)",
    5: "In-silico Predictions (病原性予測)",
    6: "Splicing (スプライシング)",
    7: "Population Frequency (集団頻度)",
    8: "Gene Constraint (遺伝子制約)",
    9: "Variant Details (変異詳細)",
}

# Row highlighting for pathogenic variants
FILL_PLP = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")     # 薄赤 - ClinVar P/LP
FILL_HGMD = PatternFill(start_color="FFCCFF", end_color="FFCCFF", fill_type="solid")    # 薄紫 - HGMD DM
FILL_AM = PatternFill(start_color="FFE6CC", end_color="FFE6CC", fill_type="solid")      # 薄橙 - AlphaMissense > 0.9
FILL_SPLICE = PatternFill(start_color="FFFFCC", end_color="FFFFCC", fill_type="solid")  # 薄黄 - SpliceAI > 0.8
FONT_HEADER = Font(color="FFFFFF", bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'), right=Side(style='thin'),
    top=Side(style='thin'), bottom=Side(style='thin')
)

# =============================================================================
# Output Mode Definitions (出力モード定義)
# =============================================================================

# MINIMAL mode: Essential clinical columns only (~50 columns)
MINIMAL_COLUMNS = [
    # Variant Details (基本情報)
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    # Gene & Consequence (遺伝子・影響)
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
    'EXON', 'INTRON', 'CANONICAL', 'MANE_SELECT',
    # Inheritance & Phenotype (遺伝形式・表現型)
    'MIM_disease', 'MIM_inheritance', 'Orphanet_disorder',
    # Clinical Pathogenicity (臨床的病原性)
    'CLIN_SIG', 'clinvar_clnsig', 'clinvar_id', 'clinvar_trait', 'clinvar_review',
    'HGMD_CLASS', 'HGMD_PHEN',
    # Key Predictions (主要予測スコア)
    'REVEL_score', 'AlphaMissense_score', 'AlphaMissense_pred',
    'CADD_phred', 'SIFT', 'PolyPhen',
    # Splicing (スプライシング)
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    # Key Population Frequency (主要集団頻度)
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_EAS_AF',
    'ToMMo_AF', 'ToMMo_nhomalt', 'MAX_AF',
    # Gene Constraint (遺伝子制約)
    'gnomAD_pLI', 'gnomAD_LOEUF',
    # Other
    'Existing_variation', 'PUBMED',
]

# Sample columns to include for each sample (added dynamically)
SAMPLE_COLUMNS = ['GT', 'DP', 'GQ', 'AD', 'AB', 'VAF']

# STANDARD mode: Balanced clinical columns (~100 columns)
STANDARD_COLUMNS = [
    # === Variant Details (基本情報) ===
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    # === Gene & Consequence (遺伝子・影響) ===
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'BIOTYPE',
    'HGVSc', 'HGVSp', 'Protein_position', 'Amino_acids', 'Codons',
    'EXON', 'INTRON', 'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL',
    # === Inheritance & Phenotype (遺伝形式・表現型) ===
    'MIM_disease', 'MIM_inheritance', 'MIM_phenotype', 'OMIM_id',
    'Orphanet_disorder', 'Orphanet_inheritance',
    'GenCC_disease_title', 'GenCC_classification', 'GenCC_moi',
    'HPO_id', 'HPO_name',
    # === Clinical Pathogenicity (臨床的病原性) ===
    'CLIN_SIG', 'clinvar_clnsig', 'clinvar_id', 'clinvar_trait', 'clinvar_review',
    'clinvar_hgvs', 'ClinVar_stars',
    'HGMD_CLASS', 'HGMD_PHEN', 'HGMD_ID',
    # === Key Predictions (主要予測スコア) ===
    'REVEL_score', 'REVEL_rankscore',
    'AlphaMissense_score', 'AlphaMissense_pred',
    'CADD_phred', 'CADD_raw',
    'MetaRNN_score', 'MetaRNN_pred',
    'BayesDel_addAF_score', 'BayesDel_addAF_pred',
    'SIFT_score', 'SIFT_pred', 'SIFT',
    'Polyphen2_HDIV_score', 'Polyphen2_HDIV_pred', 'PolyPhen',
    'MutationTaster_pred',
    'popEVE_score', 'popEVE_pred',
    # === Splicing (スプライシング) ===
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
    'MaxEntScan_alt', 'MaxEntScan_ref', 'MaxEntScan_diff',
    # === Population Frequency (集団頻度) ===
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_nhomalt',
    'gnomAD4.1_joint_EAS_AF', 'gnomAD4.1_joint_NFE_AF', 'gnomAD4.1_joint_AFR_AF',
    'gnomADg_AF', 'gnomADe_AF',
    'AllofUs_ALL_AF', 'AllofUs_EAS_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    'ToMMo_AF', 'ToMMo54KJPN_AF', 'ToMMo_nhomalt',
    'AF', 'MAX_AF',
    # === Gene Constraint (遺伝子制約) ===
    'gnomAD_pLI', 'gnomAD_LOEUF', 'gnomAD_oe_lof', 'gnomAD_oe_mis',
    'LoFtool_score', 'RVIS_ExAC',
    # === Other ===
    'Existing_variation', 'PUBMED', 'Feature', 'STRAND',
]

# =============================================================================
# Column Order Definition (番号で順序を制御) - vcf_to_excel_pysam.pyと同じ
# =============================================================================
# 番号を変更することでカラムの順序を変更できます
# 説明シートの番号を変更すると、次回実行時にカラム順序が反映されます

COLUMN_ORDER = {
    # Tier 1: 基本バリアント情報 (1-50)
    1: 'CHROM', 2: 'POS', 3: 'ID', 4: 'REF', 5: 'ALT', 6: 'QUAL', 7: 'FILTER',
    8: 'SYMBOL', 9: 'Gene', 10: 'Consequence', 11: 'IMPACT', 12: 'HGVSc', 13: 'HGVSp', 14: 'HGVSg',
    15: 'CANONICAL', 16: 'MANE_SELECT', 17: 'MANE_PLUS_CLINICAL', 18: 'MANE',
    19: 'Feature', 20: 'Feature_type', 21: 'BIOTYPE', 22: 'EXON', 23: 'INTRON',
    24: 'Protein_position', 25: 'Amino_acids', 26: 'Codons', 27: 'CDS_position', 28: 'cDNA_position',
    29: 'STRAND', 30: 'TSL', 31: 'APPRIS', 32: 'FLAGS', 33: 'ENSP', 34: 'SWISSPROT', 35: 'TREMBL', 36: 'UNIPARC',
    
    # Tier 2: 臨床的病原性情報 (51-100)
    51: 'CLIN_SIG', 52: 'ClinVar_CLNSIG', 53: 'clinvar_clnsig', 54: 'CLNDN', 55: 'CLNSIGCONF',
    56: 'ClinVar', 57: 'ClinVar_ID', 58: 'ClinVar_AF', 59: 'clinvar_id', 60: 'clinvar_trait', 
    61: 'clinvar_review', 62: 'clinvar_hgvs', 63: 'ClinVar_stars',
    # ClinVar VCFからの追加フィールド
    64: 'CLNSIG', 65: 'CLNREVSTAT', 66: 'CLNHGVS', 67: 'CLNVC', 68: 'CLNDISDB', 69: 'ALLELEID',
    70: 'HGMD', 71: 'HGMD_CLASS', 72: 'HGMD_ID', 73: 'HGMDmut', 74: 'HGMD_PHEN',
    75: 'P/LP', 76: 'HGMD_DM',
    
    # Tier 3: サンプルジェノタイプ (101-200) - 動的に追加
    # サンプルごとに GT, DP, GQ, AD, AB, VAF が追加されます
    
    # Tier 4: 病原性予測スコア (201-300)
    201: 'REVEL_score', 202: 'REVEL_rankscore',
    203: 'AlphaMissense_score', 204: 'AlphaMissense_pred', 205: 'AlphaMissense_rankscore', 206: 'AlphaMissense_calc',
    207: 'CADD_phred', 208: 'CADD_raw',
    209: 'popEVE_score', 210: 'popEVE_pred',
    211: 'MVP_score', 212: 'gMVP_score', 213: 'MPC_score',
    214: 'BayesDel_addAF_score', 215: 'BayesDel_addAF_pred',
    216: 'MetaRNN_score', 217: 'MetaRNN_pred',
    218: 'SIFT_score', 219: 'SIFT_pred', 220: 'SIFT4G_score', 221: 'SIFT4G_pred', 222: 'SIFT',
    223: 'Polyphen2_HDIV_score', 224: 'Polyphen2_HDIV_pred',
    225: 'Polyphen2_HVAR_score', 226: 'Polyphen2_HVAR_pred', 227: 'PolyPhen',
    228: 'MutationTaster_score', 229: 'MutationTaster_pred',
    
    # Tier 5: スプライシング予測 (301-350)
    301: 'SpliceAI_pred_DS_AG', 302: 'SpliceAI_pred_DS_AL',
    303: 'SpliceAI_pred_DS_DG', 304: 'SpliceAI_pred_DS_DL',
    305: 'SpliceAI_pred_DP_AG', 306: 'SpliceAI_pred_DP_AL',
    307: 'SpliceAI_pred_DP_DG', 308: 'SpliceAI_pred_DP_DL',
    309: 'SpliceAI_max',
    310: 'MaxEntScan_alt', 311: 'MaxEntScan_ref', 312: 'MaxEntScan_diff',
    
    # Tier 6: 集団頻度 (401-500)
    401: 'gnomAD4.1_joint_AF', 402: 'gnomAD4.1_joint_POPMAX_AF', 403: 'gnomAD4.1_joint_nhomalt',
    404: 'gnomAD4.1_joint_EAS_AF', 405: 'gnomAD4.1_joint_NFE_AF', 406: 'gnomAD4.1_joint_AFR_AF',
    407: 'gnomADe_AF', 408: 'gnomADg_AF',
    409: 'AllofUs_ALL_AF', 410: 'AllofUs_POPMAX_AF', 411: 'AllofUs_EAS_AF',
    412: 'RegeneronME_ALL_AF', 413: 'RegeneronME_EAS_AF',
    414: 'ToMMo_AF', 415: 'ToMMo54KJPN_AF', 416: 'ToMMo_nhomalt',
    417: 'AF', 418: 'MAX_AF',
    
    # Tier 7: 遺伝子制約 (501-550)
    501: 'gnomAD_pLI', 502: 'gnomAD_LOEUF', 503: 'gnomAD_MOEUF',
    504: 'gnomAD_oe_lof', 505: 'gnomAD_oe_mis',
    506: 'LoFtool_score', 507: 'RVIS_ExAC',
    
    # Tier 8: 疾患・表現型 (601-700)
    601: 'OMIM_id', 602: 'MIM_disease', 603: 'MIM_inheritance', 604: 'MIM_phenotype',
    605: 'HPO_id', 606: 'HPO_name',
    607: 'Orphanet_disorder', 608: 'Orphanet_inheritance',
    609: 'GenCC_disease_title', 610: 'GenCC_classification', 611: 'GenCC_moi',
    
    # Tier 9: その他 (701-800)
    701: 'Existing_variation', 702: 'PUBMED',
}

# サンプルカラムの番号範囲（動的に追加）
SAMPLE_COLUMN_START = 101
SAMPLE_COLUMN_STEP = 10  # 各サンプルで10番号ずつ使用

# =============================================================================
# Column Tier Definitions (後方互換性のため保持)
# =============================================================================

# Tier 1: 基本情報 + 遺伝子・影響 (Basic + Gene & Consequence)
TIER1_BASIC = [
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp', 'HGVSg',
    'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'MANE',
    'Feature', 'Feature_type', 'BIOTYPE', 'EXON', 'INTRON',
    'Protein_position', 'Amino_acids', 'Codons', 'CDS_position', 'cDNA_position',
    'STRAND', 'TSL', 'APPRIS', 'FLAGS', 'ENSP', 'SWISSPROT', 'TREMBL', 'UNIPARC',
]

# Tier 2: 臨床的病原性 (Clinical Pathogenicity)
TIER2_CLINICAL = [
    'CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig', 'CLNDN', 'CLNSIGCONF',
    'ClinVar', 'ClinVar_ID', 'ClinVar_AF',
    'clinvar_trait', 'clinvar_review', 'clinvar_id',
    'clinvar_hgvs', 'clinvar_var_source', 'clinvar_OMIM_id', 'clinvar_Orphanet_id',
    'ClinVar_stars',
    # ClinVar VCFからの追加フィールド
    'CLNSIG', 'CLNREVSTAT', 'CLNHGVS', 'CLNVC', 'CLNDISDB', 'ALLELEID', 'GENEINFO',
    'HGMD', 'HGMD_CLASS', 'HGMD_ID', 'HGMDmut',
    'HGMD_PHEN', 'HGMD_RANKSCORE',
]

# Tier 3: Sample genotypes (suffix list)
TIER3_SUFFIXES = ['_GT', '_DP', '_GQ', '_AD', '_AB', '_VAF']

# Tier 4: 病原性予測スコア (In-silico Predictions)
TIER4_PATHOGENICITY = [
    'REVEL_score', 'REVEL_rankscore',
    'AlphaMissense_score', 'AlphaMissense_pred', 'AlphaMissense_rankscore',
    'CADD_phred', 'CADD_raw', 'CADD_raw_rankscore',
    'MetaRNN_score', 'MetaRNN_pred', 'MetaRNN_rankscore',
    'BayesDel_addAF_score', 'BayesDel_addAF_pred', 'BayesDel_addAF_rankscore',
    'ClinPred_score', 'ClinPred_pred', 'ClinPred_rankscore',
    'MVP_score', 'MVP_rankscore',
    'gMVP_score', 'gMVP_rankscore',
    'popEVE_score', 'popEVE_pred',
    'MutPred2_score', 'MutPred2_rankscore',
    'SIFT_score', 'SIFT_pred',
    'Polyphen2_HDIV_score', 'Polyphen2_HDIV_pred',
    'Polyphen2_HVAR_score', 'Polyphen2_HVAR_pred',
    'MutationTaster_score', 'MutationTaster_pred',
    'PROVEAN_score', 'PROVEAN_pred',
    'FATHMM_score', 'FATHMM_pred',
    'LRT_score', 'LRT_pred',
]

# Tier 5: スプライシング (SpliceAI)
TIER5_SPLICING = [
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
    'SpliceAI_pred_SYMBOL',
    'MaxEntScan_alt', 'MaxEntScan_ref', 'MaxEntScan_diff',
    'dbscSNV_ADA_SCORE', 'dbscSNV_RF_SCORE',
]

# Tier 6: 集団頻度 (Population Frequency)
TIER6_FREQUENCY = [
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_nhomalt',
    'gnomAD4.1_joint_EAS_AF', 'gnomAD4.1_joint_NFE_AF', 'gnomAD4.1_joint_AFR_AF',
    'gnomADg_AF', 'gnomADe_AF', 'gnomAD_AF', 'gnomAD_AF_popmax',
    'AllofUs_ALL_AF', 'AllofUs_POPMAX_AF', 'AllofUs_EAS_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    'ToMMo_AF', 'ToMMo54KJPN_AF', 'ToMMo_nhomalt',
    'AF', 'MAX_AF', 'ESP_AF', 'ExAC_AF',
]

# Tier 7: 遺伝子制約スコア (Gene Constraint)
TIER7_CONSTRAINT = [
    'gnomAD_pLI', 'gnomAD_LOEUF', 'gnomAD_MOEUF',
    'gnomAD_oe_lof', 'gnomAD_oe_lof_upper', 'gnomAD_oe_mis',
    'LoFtool_score', 'RVIS_ExAC', 'RVIS_percentile',
    'ExAC_pLI', 'ExAC_pRec', 'ExAC_pNull',
    'HIPred_score', 'Haploinsufficiency',
]

# Tier 8: 疾患・表現型 (Disease & Phenotype)
TIER8_DISEASE = [
    'OMIM_id', 'MIM_disease', 'HPO_id', 'HPO_name',
    'Orphanet_disorder', 'GenCC_disease_title',
    'MIM_inheritance', 'MIM_phenotype',
    'HPO_terms', 'Orphanet_id', 'Orphanet_inheritance',
    'GenCC_classification', 'GenCC_moi',
    'G2P_complete', 'G2P_flag', 'G2P_gene_req', 'G2P_phenotypes',
    'DDG2P_disease', 'DDG2P_inheritance',
]

# Tier 9: その他の詳細 (Other Details)
TIER9_COLS = [
    'Feature', 'Feature_type', 'Existing_variation',
    'VARIANT_CLASS', 'DISTANCE',
    'PUBMED', 'SOMATIC', 'PHENO',
]


def get_csq_fields(vcf_path):
    """Extract CSQ field names from VCF header using pysam (fast, pure Python)"""
    try:
        vcf = pysam.VariantFile(str(vcf_path))
        for record in vcf.header.records:
            if record.type == 'INFO' and record.get('ID') == 'CSQ':
                desc = record.get('Description', '')
                match = re.search(r'Format:\s*([^"]+)', desc)
                if match:
                    vcf.close()
                    return match.group(1).split('|')
        vcf.close()
    except Exception as e:
        print(f"Warning: Could not parse CSQ header: {e}", file=sys.stderr)
    return []


def clean_value(value):
    """Clean dbNSFP/VEP values"""
    if not value or value == '.' or value == '-':
        return ''
    cleaned = re.sub(r'^[.&]+$', '', str(value))
    return cleaned.strip()


def parse_csq(csq_str, csq_fields):
    """Parse CSQ and return MANE/canonical transcript data"""
    if not csq_str or not csq_fields:
        return {}

    result = {}
    field_idx = {f: i for i, f in enumerate(csq_fields)}
    transcripts = csq_str.split(',')

    # Find best transcript: MANE_SELECT > MANE > CANONICAL
    chosen = transcripts[0]
    mane_select_idx = field_idx.get('MANE_SELECT')
    mane_idx = field_idx.get('MANE')
    canonical_idx = field_idx.get('CANONICAL')

    if mane_select_idx is not None:
        for t in transcripts:
            parts = t.split('|')
            if mane_select_idx < len(parts) and parts[mane_select_idx]:
                chosen = t
                break

    if chosen == transcripts[0] and mane_idx is not None:
        for t in transcripts:
            parts = t.split('|')
            if mane_idx < len(parts) and parts[mane_idx]:
                chosen = t
                break

    if chosen == transcripts[0] and canonical_idx is not None:
        for t in transcripts:
            parts = t.split('|')
            if canonical_idx < len(parts) and parts[canonical_idx] == 'YES':
                chosen = t
                break

    parts = chosen.split('|')
    for field, idx in field_idx.items():
        if idx < len(parts):
            result[field] = clean_value(parts[idx])

    return result


def get_spliceai_max(csq_data):
    """Get max SpliceAI score"""
    max_score = 0.0
    for field in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                  'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
        val = csq_data.get(field, '')
        if val:
            try:
                max_score = max(max_score, float(val))
            except ValueError:
                pass
    return max_score


def get_alphamissense(csq_data):
    """Get AlphaMissense score"""
    val = csq_data.get('AlphaMissense_score', '')
    if val:
        try:
            return float(val.split(';')[0].strip() if ';' in val else val)
        except ValueError:
            pass
    return 0.0


def is_pathogenic(csq_data):
    """Check if variant is P/LP"""
    for field in ['clinvar_clnsig', 'CLIN_SIG']:
        val = csq_data.get(field, '').lower()
        if ('pathogenic' in val or 'likely_pathogenic' in val) and 'conflicting' not in val:
            return True
    return False


def is_hgmd_dm(csq_data):
    """Check if HGMD DM"""
    for field in ['HGMD_CLASS', 'HGMD']:
        val = csq_data.get(field, '').upper()
        if val == 'DM':
            return True
    return False


def parse_vcf(vcf_path):
    """Parse VCF using pysam"""
    csq_fields = get_csq_fields(vcf_path)
    print(f"  CSQ fields: {len(csq_fields)}")

    try:
        vcf = pysam.VariantFile(str(vcf_path))
    except Exception as e:
        print(f"Error opening VCF: {e}", file=sys.stderr)
        sys.exit(1)

    samples = list(vcf.header.samples)
    print(f"  Samples: {samples}")

    records = []
    seen_variants = set()
    total_read = 0
    duplicates_skipped = 0

    for variant in vcf:
        total_read += 1
        # Deduplicate by CHROM:POS:REF:ALT key
        var_key = f"{variant.chrom}:{variant.pos}:{variant.ref}:{','.join(str(a) for a in variant.alts) if variant.alts else ''}"
        if var_key in seen_variants:
            duplicates_skipped += 1
            continue
        seen_variants.add(var_key)

        record = {
            'CHROM': variant.chrom,
            'POS': variant.pos,
            'ID': variant.id if variant.id else '',
            'REF': variant.ref,
            'ALT': ','.join(str(a) for a in variant.alts) if variant.alts else '',
            'QUAL': variant.qual if variant.qual else '',
            'FILTER': ','.join(variant.filter.keys()) if variant.filter else 'PASS',
        }

        # Parse CSQ
        csq_data = {}
        if csq_fields:
            try:
                csq_str = variant.info.get('CSQ', '')
                if isinstance(csq_str, tuple):
                    csq_str = csq_str[0] if csq_str else ''
                csq_data = parse_csq(csq_str, csq_fields)
            except (ValueError, KeyError):
                pass
        record.update(csq_data)

        # Add Gene alias
        if 'SYMBOL' in record and not record.get('Gene'):
            record['Gene'] = record['SYMBOL']

        # Computed fields
        spliceai_max = get_spliceai_max(csq_data)
        am_score = get_alphamissense(csq_data)
        plp = is_pathogenic(csq_data)
        hgmd_dm = is_hgmd_dm(csq_data)

        record['_is_plp'] = plp
        record['_is_hgmd_dm'] = hgmd_dm
        record['_am_score'] = am_score
        record['_spliceai_score'] = spliceai_max

        # Sample genotypes
        for sample in samples:
            gt_data = variant.samples[sample]
            gt = '/'.join(str(a) if a is not None else '.' for a in gt_data['GT']) if 'GT' in gt_data else './.'
            dp = gt_data.get('DP', '')
            gq = gt_data.get('GQ', '')
            ad = ','.join(str(a) for a in gt_data['AD']) if 'AD' in gt_data and gt_data['AD'] else ''

            ab, vaf = '', ''
            if ad and ',' in str(ad):
                try:
                    ad_vals = [int(x) for x in str(ad).split(',')]
                    if len(ad_vals) >= 2 and sum(ad_vals) > 0:
                        ab = f'{ad_vals[1] / sum(ad_vals):.3f}'
                        vaf = f'{ad_vals[1] / sum(ad_vals) * 100:.1f}%'
                except (ValueError, IndexError):
                    pass

            record[f'{sample}_GT'] = gt
            record[f'{sample}_DP'] = dp if dp else ''
            record[f'{sample}_GQ'] = gq if gq else ''
            record[f'{sample}_AD'] = ad
            record[f'{sample}_AB'] = ab
            record[f'{sample}_VAF'] = vaf

        records.append(record)

    vcf.close()

    # Report deduplication stats
    if duplicates_skipped > 0:
        print(f"  WARNING: Skipped {duplicates_skipped} duplicate variants (total read: {total_read}, unique: {len(records)})")
    else:
        print(f"  Variants: {len(records)} (no duplicates)")

    return records, samples


def get_column_tier(col, samples):
    """Get tier number for column (臨床的重要度順) - vcf_to_excel_pysam.pyと同じロジック"""
    if col in TIER1_BASIC or col.startswith('CHROM') or col.startswith('POS'):
        return 1  # Basic + Gene & Consequence
    if col in TIER2_CLINICAL or 'CLIN' in col.upper() or 'HGMD' in col.upper():
        return 2  # Clinical Pathogenicity
    # Tier 3 - Sample genotypes
    for sample in samples:
        for suffix in TIER3_SUFFIXES:
            if col == f'{sample}{suffix}':
                return 3
    if col in TIER4_PATHOGENICITY or 'score' in col.lower():
        return 4  # In-silico Predictions
    if col in TIER5_SPLICING or 'SpliceAI' in col:
        return 5  # Splicing
    if col in TIER6_FREQUENCY or 'AF' in col or 'gnomAD' in col:
        return 6  # Population Frequency
    if col in TIER7_CONSTRAINT or 'pLI' in col or 'LOEUF' in col:
        return 7  # Gene Constraint
    if col in TIER8_DISEASE or 'OMIM' in col or 'HPO' in col:
        return 8  # Disease & Phenotype
    if col in TIER9_COLS:
        return 9  # Other Details
    return 9  # Default to details tier


def order_columns(records, samples):
    """Order columns by COLUMN_ORDER definition (番号順) - vcf_to_excel_pysam.pyと同じ"""
    all_cols = set()
    for rec in records:
        all_cols.update(k for k in rec.keys() if not k.startswith('_'))

    ordered = []
    col_tiers = {}
    seen = set()
    
    # 番号順にカラムを並べ替え
    column_order_list = sorted(COLUMN_ORDER.items())
    
    # 定義された順序でカラムを追加
    for order_num, col_name in column_order_list:
        if col_name in all_cols and col_name not in seen:
            ordered.append(col_name)
            col_tiers[col_name] = get_column_tier(col_name, samples)
            seen.add(col_name)
    
    # サンプルカラムを追加（動的）
    sample_order = 0
    for sample in samples:
        sample_base = SAMPLE_COLUMN_START + sample_order * SAMPLE_COLUMN_STEP
        for idx, suffix in enumerate(['_GT', '_DP', '_GQ', '_AD', '_AB', '_VAF']):
            col = f'{sample}{suffix}'
            if col in all_cols and col not in seen:
                ordered.append(col)
                col_tiers[col] = 3
                seen.add(col)
        sample_order += 1
    
    # 残りのカラムを追加（Tier定義に基づいて順序付け）
    remaining = []
    for col in all_cols:
        if col not in seen and not col.startswith('_'):
            tier = get_column_tier(col, samples)
            remaining.append((tier, col))
    
    # Tier順にソートして追加
    remaining.sort(key=lambda x: (x[0], x[1]))
    for tier, col in remaining:
        ordered.append(col)
        col_tiers[col] = tier
        seen.add(col)
    
    return ordered, col_tiers


def get_column_order_number(col_name, samples):
    """Get order number for column (説明シート用)"""
    # COLUMN_ORDERから検索
    for order_num, col in COLUMN_ORDER.items():
        if col == col_name:
            return order_num
    
    # サンプルカラムの場合
    for sample_idx, sample in enumerate(samples):
        for idx, suffix in enumerate(['_GT', '_DP', '_GQ', '_AD', '_AB', '_VAF']):
            if col_name == f'{sample}{suffix}':
                return SAMPLE_COLUMN_START + sample_idx * SAMPLE_COLUMN_STEP + idx
    
    # 見つからない場合は9999（最後に配置）
    return 9999


def create_column_descriptions():
    """Create column descriptions dictionary"""
    descriptions = {
        # Basic variant information
        'CHROM': '染色体番号 (Chromosome)',
        'POS': '位置 (Position) - GRCh38座標',
        'ID': 'バリアントID (Variant ID) - dbSNP IDなど',
        'REF': 'リファレンスアレル (Reference allele)',
        'ALT': '代替アレル (Alternate allele)',
        'QUAL': '品質スコア (Quality score)',
        'FILTER': 'フィルタリング結果 (Filter status)',
        
        # Gene & Consequence
        'SYMBOL': '遺伝子シンボル (Gene symbol)',
        'Gene': '遺伝子名 (Gene name)',
        'Consequence': 'バリアントの影響 (Consequence type) - missense_variant, frameshift_variantなど',
        'IMPACT': '影響度 (Impact) - HIGH, MODERATE, LOW, MODIFIER',
        'HGVSc': 'cDNA表記 (HGVS cDNA notation)',
        'HGVSp': 'タンパク質表記 (HGVS protein notation)',
        'HGVSg': 'ゲノム表記 (HGVS genomic notation)',
        'CANONICAL': '標準転写産物 (Canonical transcript) - YES/NO',
        'MANE_SELECT': 'MANE Select転写産物 (MANE Select transcript)',
        'MANE_PLUS_CLINICAL': 'MANE Plus Clinical転写産物',
        'EXON': 'エクソン番号 (Exon number)',
        'INTRON': 'イントロン番号 (Intron number)',
        'Protein_position': 'タンパク質位置 (Protein position)',
        'Amino_acids': 'アミノ酸変化 (Amino acid change)',
        'Codons': 'コドン変化 (Codon change)',
        
        # Clinical Pathogenicity
        'CLIN_SIG': '臨床的意義 (Clinical significance) - Pathogenic, Likely_pathogenicなど',
        'clinvar_clnsig': 'ClinVar臨床的意義 (ClinVar clinical significance)',
        'clinvar_id': 'ClinVar ID',
        'clinvar_trait': 'ClinVar疾患名 (ClinVar disease name)',
        'clinvar_review': 'ClinVarレビューステータス (ClinVar review status)',
        # ClinVar VCFからの追加フィールド（より完全な情報）
        'CLNSIG': 'ClinVar臨床的意義 (ClinVar VCF) - Pathogenic, Likely_pathogenic, Benign, Likely_benign, Uncertain_significance, Conflicting_pathogenicity',
        'CLNREVSTAT': 'ClinVarレビューステータス (ClinVar review status) - practice_guideline, reviewed_by_expert_panel, criteria_provided, no_assertion_criteria_provided',
        'CLNHGVS': 'ClinVar HGVS表記 (ClinVar VCF) - 一次アセンブリでのHGVS表記',
        'CLNVC': 'ClinVarバリアントタイプ (ClinVar variant type) - single_nucleotide_variant, deletion, insertion, duplication',
        'CLNDISDB': 'ClinVar疾患データベース (ClinVar disease database) - OMIM:NNNNNN, MedGen:NNNNNN などの形式',
        'ALLELEID': 'ClinVar Allele ID (ClinVar Allele ID) - ClinVarのアレルID',
        'GENEINFO': 'ClinVar遺伝子情報 (ClinVar gene info) - 遺伝子シンボル:遺伝子IDの形式',
        'HGMD_CLASS': 'HGMD分類 (HGMD classification) - DM (disease-causing mutation)',
        'HGMD_PHEN': 'HGMD表現型 (HGMD phenotype)',
        'HGMD_ID': 'HGMD ID',
        
        # Pathogenicity Predictions
        'REVEL_score': 'REVELスコア (REVEL score) - 0-1, 高いほど病原性',
        'REVEL_rankscore': 'REVELランクスコア (REVEL rank score)',
        'AlphaMissense_score': 'AlphaMissenseスコア (AlphaMissense score) - 0-1, 高いほど病原性',
        'AlphaMissense_pred': 'AlphaMissense予測 (AlphaMissense prediction)',
        'CADD_phred': 'CADD Phredスコア (CADD Phred score) - 高いほど病原性',
        'CADD_raw': 'CADD Rawスコア (CADD raw score)',
        'popEVE_score': 'popEVEスコア (popEVE score) - 高いほど病原性',
        'popEVE_pred': 'popEVE予測 (popEVE prediction)',
        'MetaRNN_score': 'MetaRNNスコア (MetaRNN score)',
        'MetaRNN_pred': 'MetaRNN予測 (MetaRNN prediction)',
        'BayesDel_addAF_score': 'BayesDel addAFスコア',
        'BayesDel_addAF_pred': 'BayesDel addAF予測',
        'SIFT_score': 'SIFTスコア (SIFT score) - 低いほど病原性',
        'SIFT_pred': 'SIFT予測 (SIFT prediction) - Deleterious/Tolerated',
        'Polyphen2_HDIV_score': 'PolyPhen-2 HDIVスコア',
        'Polyphen2_HDIV_pred': 'PolyPhen-2 HDIV予測 - Probably_damaging/Benign',
        'MutationTaster_pred': 'MutationTaster予測 (MutationTaster prediction)',
        
        # Splicing
        'SpliceAI_pred_DS_AG': 'SpliceAI Acceptor Gain (SpliceAI acceptor gain score)',
        'SpliceAI_pred_DS_AL': 'SpliceAI Acceptor Loss (SpliceAI acceptor loss score)',
        'SpliceAI_pred_DS_DG': 'SpliceAI Donor Gain (SpliceAI donor gain score)',
        'SpliceAI_pred_DS_DL': 'SpliceAI Donor Loss (SpliceAI donor loss score)',
        'SpliceAI_max': 'SpliceAI最大スコア (SpliceAI max score) - 0-1, 高いほどスプライシング影響',
        
        # Population Frequency
        'gnomAD4.1_joint_AF': 'gnomAD v4.1 全人口頻度 (gnomAD v4.1 joint allele frequency)',
        'gnomAD4.1_joint_POPMAX_AF': 'gnomAD v4.1 最大人口頻度 (gnomAD v4.1 POPMAX AF)',
        'gnomAD4.1_joint_nhomalt': 'gnomAD v4.1 ホモ接合体数 (gnomAD v4.1 homozygous count)',
        'gnomAD4.1_joint_EAS_AF': 'gnomAD v4.1 東アジア人口頻度 (gnomAD v4.1 East Asian AF)',
        'gnomADe_AF': 'gnomAD exome頻度 (gnomAD exome AF)',
        'gnomADg_AF': 'gnomAD genome頻度 (gnomAD genome AF)',
        'ToMMo_AF': 'ToMMo頻度 (ToMMo allele frequency) - 日本人集団',
        'ToMMo_nhomalt': 'ToMMo 61K ホモ接合体数 (実データ)',
        'MAX_AF': '最大アレル頻度 (Maximum allele frequency)',
        'AF': 'アレル頻度 (Allele frequency)',
        
        # Gene Constraint
        'gnomAD_pLI': 'gnomAD pLI (probability of Loss-of-Function Intolerance) - 高いほどLOF不耐性',
        'gnomAD_LOEUF': 'gnomAD LOEUF (Loss-of-Function Observed/Expected Upper bound Fraction)',
        'LoFtool_score': 'LoFtoolスコア (LoFtool score)',
        
        # Disease & Phenotype
        'OMIM_id': 'OMIM ID (Online Mendelian Inheritance in Man)',
        'MIM_disease': 'OMIM疾患名 (OMIM disease name)',
        'MIM_inheritance': 'OMIM遺伝形式 (OMIM inheritance pattern)',
        'HPO_id': 'HPO ID (Human Phenotype Ontology)',
        'HPO_name': 'HPO名 (HPO term name)',
        'Orphanet_disorder': 'Orphanet疾患名 (Orphanet disorder)',
        
        # Sample Genotypes
        '_GT': 'ジェノタイプ (Genotype) - 0/0, 0/1, 1/1など',
        '_DP': 'リード深度 (Read depth)',
        '_GQ': 'ジェノタイプ品質 (Genotype quality)',
        '_AD': 'アレル深度 (Allele depth) - リファレンス,代替アレルのリード数',
        '_AB': 'アレルバランス (Allele balance) - 代替アレルの割合',
        '_VAF': 'バリアントアレル頻度 (Variant allele frequency) - 代替アレルの割合(%)',
        
        # Computed fields
        'P/LP': 'Pathogenic/Likely Pathogenic (ClinVar) - Yes/空欄',
        'HGMD_DM': 'HGMD Disease-causing Mutation - Yes/空欄',
        'SpliceAI_max': 'SpliceAI最大スコア (計算値)',
        'AlphaMissense_calc': 'AlphaMissenseスコア (計算値)',
    }
    return descriptions


def create_marker_descriptions():
    """Create marker/row color descriptions"""
    return {
        '行の色分け (Row Color Coding)': [
            ('赤色 (Red)', 'ClinVar Pathogenic/Likely Pathogenic (P/LP) バリアント'),
            ('ピンク色 (Pink)', 'HGMD Disease-causing Mutation (DM) バリアント'),
            ('オレンジ色 (Orange)', 'AlphaMissenseスコア > 0.9 のバリアント'),
            ('黄色 (Yellow)', 'SpliceAI最大スコア > 0.8 のバリアント'),
        ],
        'カラムの色分け (Column Color Coding)': [
            ('青色 (Blue)', 'Tier 1: 基本バリアント情報 + 遺伝子・影響 (Basic variant info + Gene & Consequence)'),
            ('赤色 (Red)', 'Tier 2: 臨床的病原性情報 (Clinical pathogenicity)'),
            ('緑色 (Green)', 'Tier 3: サンプルジェノタイプ (Sample genotypes)'),
            ('オレンジ色 (Orange)', 'Tier 4: 病原性予測スコア (Pathogenicity predictions)'),
            ('黄色 (Yellow)', 'Tier 5: スプライシング予測 (Splicing predictions)'),
            ('紫色 (Purple)', 'Tier 6: 集団頻度 (Population frequencies)'),
            ('水色 (Cyan)', 'Tier 7: 遺伝子制約 (Gene constraint)'),
            ('茶色 (Brown)', 'Tier 8: 疾患・表現型 (Disease & phenotype)'),
            ('灰色 (Gray)', 'Tier 9: その他 (Other)'),
        ]
    }


def write_excel(records, output_path, samples, mode='standard'):
    """Write to Excel with tier styling

    Args:
        records: List of variant records
        output_path: Output Excel file path
        samples: List of sample names
        mode: 'minimal', 'standard' (default), or 'comprehensive'
    """
    if not records:
        print("Warning: No variants to write")
        return

    columns, col_tiers = order_columns(records, samples)

    # Filter columns based on mode
    if mode == 'minimal':
        base_cols = set(MINIMAL_COLUMNS)
        # Add sample columns
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                base_cols.add(f'{sample}_{suffix}')
        # Filter columns
        filtered_columns = []
        filtered_col_tiers = {}
        for col in columns:
            if col in base_cols:
                filtered_columns.append(col)
                filtered_col_tiers[col] = col_tiers.get(col, 9)
        columns = filtered_columns
        col_tiers = filtered_col_tiers
        print(f"  Mode: {mode.upper()} ({len(columns)} columns)")
    elif mode == 'standard':
        # STANDARD mode: Include STANDARD_COLUMNS + all CSQ fields from records
        base_cols = set(STANDARD_COLUMNS)
        # Add sample columns
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                base_cols.add(f'{sample}_{suffix}')
        # Include all CSQ fields that are in records (all CSQ fields are already parsed)
        for rec in records:
            base_cols.update(k for k in rec.keys() if not k.startswith('_'))
        # Filter columns (includes all CSQ fields)
        filtered_columns = []
        filtered_col_tiers = {}
        for col in columns:
            if col in base_cols:
                filtered_columns.append(col)
                filtered_col_tiers[col] = col_tiers.get(col, 9)
        columns = filtered_columns
        col_tiers = filtered_col_tiers
        print(f"  Mode: {mode.upper()} ({len(columns)} columns, includes all CSQ fields)")
    # comprehensive mode: no filtering, all columns included

    # Franklin リンクカラムを末尾に追加
    columns.append('Franklin')
    col_tiers['Franklin'] = 9

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = 'Variants'

    # Header
    for col_idx, col in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col)
        tier = col_tiers.get(col, 9)
        cell.fill = TIER_COLORS.get(tier, TIER_COLORS[9])
        cell.font = FONT_HEADER
        cell.alignment = Alignment(horizontal='center')
        cell.border = THIN_BORDER

    # Data
    stats = {'plp': 0, 'hgmd': 0, 'am': 0, 'splice': 0}

    for row_idx, rec in enumerate(records, 2):
        row_fill = None
        if rec.get('_is_plp'):
            row_fill = FILL_PLP
            stats['plp'] += 1
        elif rec.get('_is_hgmd_dm'):
            row_fill = FILL_HGMD
            stats['hgmd'] += 1
        elif rec.get('_am_score', 0) > 0.9:
            row_fill = FILL_AM
            stats['am'] += 1
        elif rec.get('_spliceai_score', 0) > 0.8:
            row_fill = FILL_SPLICE
            stats['splice'] += 1

        for col_idx, col in enumerate(columns, 1):
            if col == 'Franklin':
                # Franklin ハイパーリンク生成
                chrom = str(rec.get('CHROM', ''))
                pos = str(rec.get('POS', ''))
                ref = str(rec.get('REF', ''))
                alt = str(rec.get('ALT', ''))
                # Multiallelic: use first ALT allele only
                if ',' in alt:
                    alt = alt.split(',')[0]
                if chrom and pos and ref and alt:
                    if not chrom.startswith('chr'):
                        chrom = f'chr{chrom}'
                    url = f"https://franklin.genoox.com/clinical-db/variant/snp/{chrom}-{pos}-{ref}-{alt}-hg38"
                    cell = ws.cell(row=row_idx, column=col_idx, value="Franklin")
                    cell.hyperlink = url
                    cell.font = Font(color="0563C1", underline="single", size=10)
                else:
                    cell = ws.cell(row=row_idx, column=col_idx, value='')
                cell.border = THIN_BORDER
                if row_fill:
                    cell.fill = row_fill
                continue
            val = rec.get(col, '')
            # VEP CSQフィールドの & 区切りを ", " に置換して読みやすくする
            if isinstance(val, str) and '&' in val:
                val = val.replace('&', ', ')
            cell = ws.cell(row=row_idx, column=col_idx, value=val)
            cell.border = THIN_BORDER
            if row_fill:
                cell.fill = row_fill

    # Column widths
    for col_idx, col in enumerate(columns, 1):
        ws.column_dimensions[get_column_letter(col_idx)].width = min(20, max(8, len(col) + 2))

    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = ws.dimensions

    # === Add Legend Sheet (凡例シート) ===
    legend_ws = wb.create_sheet(title='Legend (凡例)')

    row = 1

    # ===== Section 1: Tier Color Legend =====
    legend_ws.cell(row=row, column=1, value='1. カラム色の凡例 (Column Color Legend)').font = Font(bold=True, size=14)
    legend_ws.merge_cells(f'A{row}:D{row}')
    row += 2

    # Header
    for col, header in enumerate(['Tier', 'カテゴリ', '説明', '含まれるカラム例'], 1):
        cell = legend_ws.cell(row=row, column=col, value=header)
        cell.font = Font(bold=True)
        cell.border = THIN_BORDER
    row += 1

    tier_descriptions = [
        (1, "Gene & Consequence", "遺伝子と変異の影響",
         "SYMBOL, Gene, Consequence, IMPACT, HGVSc, HGVSp, EXON, CANONICAL, MANE_SELECT"),
        (2, "Inheritance & Phenotype", "遺伝形式と表現型",
         "OMIM_id, MIM_disease, MIM_inheritance, HPO_id, HPO_name, Orphanet_disorder, GenCC_disease_title"),
        (3, "Clinical Pathogenicity", "臨床的病原性評価",
         "clinvar_clnsig, clinvar_trait, clinvar_review, HGMD_CLASS, HGMD_PHEN"),
        (4, "Sample Genotypes", "サンプルのジェノタイプ情報",
         "[Sample]_GT, [Sample]_DP, [Sample]_GQ, [Sample]_AD, [Sample]_AB, [Sample]_VAF"),
        (5, "In-silico Predictions", "計算機予測スコア",
         "REVEL_score, AlphaMissense_score, CADD_phred, MetaRNN_score, BayesDel_addAF_score"),
        (6, "Splicing", "スプライシング予測",
         "SpliceAI_pred_DS_AG/AL/DG/DL, SpliceAI_pred_DP_*, MaxEntScan_alt/ref/diff"),
        (7, "Population Frequency", "集団頻度",
         "gnomAD4.1_joint_AF, gnomAD4.1_joint_EAS_AF, AllofUs_ALL_AF, ToMMo_AF"),
        (8, "Gene Constraint", "遺伝子制約スコア",
         "gnomAD_pLI, gnomAD_LOEUF, gnomAD_oe_lof, LoFtool_score, RVIS_ExAC"),
        (9, "Variant Details", "変異の基本情報",
         "CHROM, POS, ID, REF, ALT, QUAL, FILTER, Existing_variation"),
    ]

    for tier, name, desc, examples in tier_descriptions:
        legend_ws.cell(row=row, column=1, value=f"Tier {tier}").fill = TIER_COLORS[tier]
        legend_ws.cell(row=row, column=1).font = FONT_HEADER
        legend_ws.cell(row=row, column=1).border = THIN_BORDER
        legend_ws.cell(row=row, column=2, value=name).border = THIN_BORDER
        legend_ws.cell(row=row, column=3, value=desc).border = THIN_BORDER
        legend_ws.cell(row=row, column=4, value=examples).border = THIN_BORDER
        row += 1

    row += 2

    # ===== Section 2: Row Highlighting Legend =====
    legend_ws.cell(row=row, column=1, value='2. 行ハイライトの凡例 (Row Highlighting Legend)').font = Font(bold=True, size=14)
    legend_ws.merge_cells(f'A{row}:D{row}')
    row += 2

    for col, header in enumerate(['色', '条件', '説明', '判定基準'], 1):
        cell = legend_ws.cell(row=row, column=col, value=header)
        cell.font = Font(bold=True)
        cell.border = THIN_BORDER
    row += 1

    row_highlights = [
        (FILL_PLP, "ClinVar P/LP", "ClinVar Pathogenic/Likely Pathogenic",
         "clinvar_clnsig または CLIN_SIG に 'pathogenic' を含み 'conflicting' を含まない"),
        (FILL_HGMD, "HGMD DM", "HGMD Disease Mutation (疾患原因変異)",
         "HGMD_CLASS = 'DM'"),
        (FILL_AM, "AlphaMissense > 0.9", "AlphaMissense高病原性予測",
         "AlphaMissense_score > 0.9 (Likely pathogenic)"),
        (FILL_SPLICE, "SpliceAI > 0.8", "スプライシングへの高影響",
         "SpliceAI_pred_DS_AG/AL/DG/DL のいずれかが > 0.8"),
    ]

    for fill, condition, desc, criteria in row_highlights:
        legend_ws.cell(row=row, column=1, value="  ").fill = fill
        legend_ws.cell(row=row, column=1).border = THIN_BORDER
        legend_ws.cell(row=row, column=2, value=condition).border = THIN_BORDER
        legend_ws.cell(row=row, column=3, value=desc).border = THIN_BORDER
        legend_ws.cell(row=row, column=4, value=criteria).border = THIN_BORDER
        row += 1

    row += 2

    # ===== Section 3: Key Column Descriptions =====
    legend_ws.cell(row=row, column=1, value='3. 主要カラムの詳細説明 (Key Column Descriptions)').font = Font(bold=True, size=14)
    legend_ws.merge_cells(f'A{row}:D{row}')
    row += 2

    for col, header in enumerate(['#', 'カラム名', '説明', '値の例 / 解釈'], 1):
        cell = legend_ws.cell(row=row, column=col, value=header)
        cell.font = Font(bold=True)
        cell.border = THIN_BORDER
    row += 1

    column_descriptions = [
        # ===== Tier 9: Variant Details (基本情報) =====
        (1, "CHROM", "染色体", "chr1, chr2, ..., chrX, chrY, chrM"),
        (2, "POS", "ゲノム位置 (1-based)", "12345678"),
        (3, "ID", "バリアントID", "rs123456, COSV12345 (dbSNP, COSMIC等)"),
        (4, "REF", "リファレンスアレル", "A, G, ACGT (欠失の場合は複数塩基)"),
        (5, "ALT", "代替アレル", "T, C, - (挿入/欠失)"),
        (6, "QUAL", "バリアントコール品質", "数値が高いほど信頼性高い"),
        (7, "FILTER", "フィルターステータス", "PASS = 全フィルター通過"),

        # ===== Tier 1: Gene & Consequence (遺伝子・影響) =====
        (8, "SYMBOL", "遺伝子シンボル (HGNC)", "BRCA1, TP53, CFTR"),
        (9, "Gene", "Ensembl遺伝子ID", "ENSG00000012048"),
        (10, "Feature", "転写産物ID", "ENST00000357654"),
        (11, "Feature_type", "フィーチャータイプ", "Transcript, RegulatoryFeature"),
        (12, "Consequence", "変異の影響タイプ", "missense_variant, frameshift_variant, splice_donor_variant, stop_gained"),
        (13, "IMPACT", "影響の重大度", "HIGH (LoF), MODERATE (ミスセンス), LOW (同義), MODIFIER (非コード)"),
        (14, "cDNA_position", "cDNA上の位置", "1234/5678 (位置/全長)"),
        (15, "CDS_position", "CDS上の位置", "123/456"),
        (16, "Protein_position", "タンパク質上の位置", "41/789"),
        (17, "Amino_acids", "アミノ酸変化", "R/G (Arg→Gly)"),
        (18, "Codons", "コドン変化", "cGt/cAt"),
        (19, "HGVSc", "cDNA HGVS表記", "c.123A>G, c.456delT, c.789_790insACG"),
        (20, "HGVSp", "タンパク質HGVS表記", "p.Arg41Gly, p.Ter123, p.Lys456fs"),
        (21, "EXON", "エクソン番号", "3/10 (3番目/全10エクソン)"),
        (22, "INTRON", "イントロン番号", "2/9"),
        (23, "STRAND", "転写方向", "1 (順方向), -1 (逆方向)"),
        (24, "CANONICAL", "Canonical転写産物", "YES = 代表的転写産物"),
        (25, "MANE_SELECT", "MANE Select転写産物", "NM_007294.4 (臨床標準RefSeq)"),
        (26, "MANE_PLUS_CLINICAL", "MANE Plus Clinical", "臨床的に重要な追加転写産物"),
        (27, "BIOTYPE", "転写産物タイプ", "protein_coding, lncRNA, pseudogene"),
        (28, "TSL", "Transcript Support Level", "1 (最高) - 5 (最低), NA"),
        (29, "APPRIS", "主要アイソフォーム", "P1 (principal1, 最優先)"),
        (30, "CCDS", "CCDS ID", "CCDS12345.1"),
        (31, "ENSP", "Ensemblタンパク質ID", "ENSP00000350283"),
        (32, "SWISSPROT", "UniProt/SwissProt ID", "P38398"),
        (33, "TREMBL", "UniProt/TrEMBL ID", "A0A0A0MRZ8"),
        (34, "UNIPARC", "UniParc ID", "UPI0000000001"),
        (35, "REFSEQ_MATCH", "RefSeq一致情報", "rseq_ens_match_wt"),
        (36, "SOURCE", "アノテーションソース", "Ensembl, RefSeq"),
        (37, "GIVEN_REF", "入力REFアレル", "A"),
        (38, "USED_REF", "使用REFアレル", "A"),
        (39, "BAM_EDIT", "BAM編集情報", "OK, FAILED"),
        (40, "SIFT", "SIFT予測", "deleterious(0.01), tolerated(0.5)"),
        (41, "PolyPhen", "PolyPhen-2予測", "probably_damaging(0.99), benign(0.1)"),
        (42, "Existing_variation", "既知バリアントID", "rs123&COSV456 (複数は&区切り)"),
        (43, "DISTANCE", "遺伝子からの距離", "500 (上流/下流の場合)"),
        (44, "FLAGS", "転写産物フラグ", "cds_start_NF (開始コドン不完全)"),
        (45, "VARIANT_CLASS", "バリアントクラス", "SNV, insertion, deletion, indel"),
        (46, "SYMBOL_SOURCE", "遺伝子シンボルソース", "HGNC, EntrezGene"),
        (47, "HGNC_ID", "HGNC ID", "HGNC:1100"),
        (48, "DOMAINS", "タンパク質ドメイン", "Pfam:PF00069&SMART:SM00220"),

        # ===== Tier 2: Inheritance & Phenotype (遺伝形式・表現型) =====
        (49, "OMIM_id", "OMIM遺伝子ID", "113705"),
        (50, "MIM_disease", "OMIM疾患名", "Breast-ovarian cancer, familial, 1"),
        (51, "MIM_inheritance", "OMIM遺伝形式", "AD (常染色体優性), AR (劣性), XL (X連鎖), Mt (ミトコンドリア)"),
        (52, "HPO_id", "HPO ID", "HP:0000001"),
        (53, "HPO_name", "HPO表現型名", "Intellectual disability, Seizures"),
        (54, "Orphanet_id", "Orphanet ID", "ORPHA:123"),
        (55, "Orphanet_disorder", "Orphanet疾患名", "Cystic fibrosis"),
        (56, "GenCC_disease_title", "GenCC疾患名", "臨床的遺伝子-疾患関連"),
        (57, "GenCC_classification", "GenCC分類", "Definitive, Strong, Moderate"),
        (58, "G2P_data", "G2P疾患データ", "遺伝子-表現型関連情報"),

        # ===== Tier 3: Clinical Pathogenicity (臨床的病原性) =====
        (59, "CLIN_SIG", "VEP臨床的意義", "pathogenic, likely_pathogenic, uncertain_significance, benign"),
        (60, "clinvar_clnsig", "ClinVar臨床的意義 (dbNSFP)", "Pathogenic, Likely_pathogenic, VUS"),
        (61, "clinvar_id", "ClinVar ID", "12345"),
        (62, "clinvar_trait", "ClinVar関連疾患", "Breast cancer susceptibility"),
        (63, "clinvar_review", "ClinVarレビューステータス", "practice_guideline (最高), reviewed_by_expert_panel, criteria_provided"),
        (64, "clinvar_hgvs", "ClinVar HGVS", "NM_007294.4:c.5266dupC"),
        (65, "clinvar_OMIM_id", "ClinVar OMIM ID", "113705"),
        (66, "clinvar_Orphanet_id", "ClinVar Orphanet ID", "ORPHA:227535"),
        (67, "HGMD_CLASS", "HGMD分類", "DM (確定), DM? (疑い), DP (多型), FP (機能多型)"),
        (68, "HGMD_PHEN", "HGMD表現型", "疾患名"),
        (69, "HGMD_RANKSCORE", "HGMDランクスコア", "0-1 (1が最も病原性高い)"),

        # ===== Tier 4: Sample Genotypes (サンプル情報) =====
        (70, "[Sample]_GT", "ジェノタイプ", "0/0 (ホモRef), 0/1 (ヘテロ), 1/1 (ホモAlt), ./. (No call)"),
        (71, "[Sample]_DP", "リード深度 (Depth)", "30以上推奨、10未満は低信頼"),
        (72, "[Sample]_GQ", "ジェノタイプ品質", "0-99、20以上推奨"),
        (73, "[Sample]_AD", "アレル深度", "Ref,Alt形式 例: 15,12"),
        (74, "[Sample]_AB", "アレルバランス", "Het: 0.3-0.7が正常、偏りは注意"),
        (75, "[Sample]_VAF", "変異アレル頻度 (%)", "Het: 30-70%、Hom: >90%"),

        # ===== Tier 5: In-silico Predictions (計算機予測) =====
        (76, "REVEL_score", "REVELメタ予測スコア", ">0.7 高病原性、0.5-0.7 中、<0.3 良性傾向"),
        (77, "AlphaMissense_score", "AlphaMissense予測", ">0.564 病原性、0.34-0.564 不明、<0.34 良性"),
        (78, "AlphaMissense_pred", "AlphaMissense判定", "likely_pathogenic, ambiguous, likely_benign"),
        (79, "CADD_phred", "CADD Phredスコア", ">20 有害可能性高、>30 非常に高い"),
        (80, "CADD_raw", "CADD生スコア", "高いほど有害"),
        (81, "MetaRNN_score", "MetaRNN予測スコア", ">0.5 有害傾向"),
        (82, "MetaRNN_pred", "MetaRNN判定", "D (Damaging), T (Tolerated)"),
        (83, "BayesDel_addAF_score", "BayesDel AFスコア", ">0.0692 有害、<-0.0570 良性"),
        (84, "BayesDel_addAF_pred", "BayesDel AF判定", "D (Damaging), T (Tolerated)"),
        (85, "BayesDel_noAF_score", "BayesDel noAFスコア", "頻度情報なし版"),
        (86, "DANN_score", "DANNスコア", ">0.9 高有害性"),
        (87, "FATHMM_score", "FATHMMスコア", "<-1.5 有害"),
        (88, "FATHMM_pred", "FATHMM判定", "D (Damaging), T (Tolerated)"),
        (89, "MutationTaster_score", "MutationTasterスコア", "0-1"),
        (90, "MutationTaster_pred", "MutationTaster判定", "D (Disease causing), N (Neutral), P (Polymorphism)"),
        (91, "MutationAssessor_score", "MutationAssessorスコア", ">1.9 高、>0.65 中"),
        (92, "MutationAssessor_pred", "MutationAssessor判定", "H (High), M (Medium), L (Low), N (Neutral)"),
        (93, "PROVEAN_score", "PROVEANスコア", "<-2.5 有害"),
        (94, "PROVEAN_pred", "PROVEAN判定", "D (Deleterious), N (Neutral)"),
        (95, "VEST4_score", "VEST4スコア", ">0.5 有害傾向"),
        (96, "M-CAP_score", "M-CAPスコア", ">0.025 病原性可能性"),
        (97, "M-CAP_pred", "M-CAP判定", "D (Damaging), T (Tolerated)"),
        (98, "PrimateAI_score", "PrimateAIスコア", ">0.803 病原性"),
        (99, "PrimateAI_pred", "PrimateAI判定", "D (Damaging), T (Tolerated)"),
        (100, "MPC_score", "MPCスコア", ">2 高、>1 中（ミスセンス制約）"),
        (101, "MVP_score", "MVPスコア", "ミスセンス病原性予測"),
        (102, "Polyphen2_HDIV_score", "PolyPhen2 HDIVスコア", ">0.908 有害"),
        (103, "Polyphen2_HDIV_pred", "PolyPhen2 HDIV判定", "D (Probably damaging), P (Possibly), B (Benign)"),
        (104, "Polyphen2_HVAR_score", "PolyPhen2 HVARスコア", ">0.909 有害"),
        (105, "Polyphen2_HVAR_pred", "PolyPhen2 HVAR判定", "D, P, B"),
        (106, "SIFT_score", "SIFTスコア", "<0.05 有害 (低いほど有害)"),
        (107, "SIFT_pred", "SIFT判定", "D (Deleterious), T (Tolerated)"),
        (108, "SIFT4G_score", "SIFT4Gスコア", "<0.05 有害"),
        (109, "SIFT4G_pred", "SIFT4G判定", "D (Deleterious), T (Tolerated)"),
        (110, "LRT_score", "LRTスコア", "尤度比検定"),
        (111, "LRT_pred", "LRT判定", "D (Deleterious), N (Neutral), U (Unknown)"),
        (112, "ClinPred_score", "ClinPredスコア", ">0.5 病原性"),
        (113, "ClinPred_pred", "ClinPred判定", "D (Damaging), T (Tolerated)"),
        (114, "DEOGEN2_score", "DEOGEN2スコア", ">0.5 有害"),
        (115, "DEOGEN2_pred", "DEOGEN2判定", "D (Disease), T (Tolerated)"),
        (116, "Eigen_raw", "Eigen生スコア", "統合有害性スコア"),
        (117, "Eigen-PC_raw", "Eigen-PC生スコア", "タンパク質コード用Eigen"),
        (118, "GenoCanyon_score", "GenoCanyonスコア", "機能的重要性"),
        (119, "integrated_fitCons_score", "fitConsスコア", "適応度影響"),
        (120, "phastCons100way_vertebrate", "phastCons保存スコア", "0-1 (1=高保存)"),
        (121, "phyloP100way_vertebrate", "phyloP保存スコア", ">0 保存、<0 加速進化"),
        (122, "GERP++_RS", "GERP++スコア", ">2 高保存"),

        # ===== Tier 6: Splicing (スプライシング) =====
        (123, "SpliceAI_pred_DS_AG", "SpliceAI アクセプターゲイン", ">0.8 高影響、>0.5 中、>0.2 弱"),
        (124, "SpliceAI_pred_DS_AL", "SpliceAI アクセプターロス", ">0.8 高影響"),
        (125, "SpliceAI_pred_DS_DG", "SpliceAI ドナーゲイン", ">0.8 高影響"),
        (126, "SpliceAI_pred_DS_DL", "SpliceAI ドナーロス", ">0.8 高影響"),
        (127, "SpliceAI_pred_DP_AG", "SpliceAI AGの位置", "スプライスサイトからの距離"),
        (128, "SpliceAI_pred_DP_AL", "SpliceAI ALの位置", "スプライスサイトからの距離"),
        (129, "SpliceAI_pred_DP_DG", "SpliceAI DGの位置", "スプライスサイトからの距離"),
        (130, "SpliceAI_pred_DP_DL", "SpliceAI DLの位置", "スプライスサイトからの距離"),
        (131, "SpliceAI_pred_SYMBOL", "SpliceAI遺伝子", "予測対象遺伝子"),
        (132, "MaxEntScan_alt", "MaxEntScan ALTスコア", "変異後スプライスサイト強度"),
        (133, "MaxEntScan_ref", "MaxEntScan REFスコア", "変異前スプライスサイト強度"),
        (134, "MaxEntScan_diff", "MaxEntScan差分", "負 = スプライスサイト弱化"),
        (135, "dbscSNV_ADA_score", "dbscSNV ADAスコア", ">0.6 スプライシング影響"),
        (136, "dbscSNV_RF_score", "dbscSNV RFスコア", ">0.6 スプライシング影響"),
        (137, "ada_score", "ADAスコア", "スプライシング予測"),
        (138, "rf_score", "RFスコア", "スプライシング予測"),

        # ===== Tier 7: Population Frequency (集団頻度) =====
        (139, "gnomAD4.1_joint_AF", "gnomAD v4.1 全体頻度", "<0.001 稀少、<0.0001 超稀少"),
        (140, "gnomAD4.1_joint_EAS_AF", "gnomAD v4.1 東アジア頻度", "日本人参照に有用"),
        (141, "gnomAD4.1_joint_NFE_AF", "gnomAD v4.1 ヨーロッパ頻度", "Non-Finnish European"),
        (142, "gnomAD4.1_joint_AFR_AF", "gnomAD v4.1 アフリカ頻度", "African/African American"),
        (143, "gnomAD4.1_joint_AMR_AF", "gnomAD v4.1 ラテン頻度", "Latino/Admixed American"),
        (144, "gnomAD4.1_joint_SAS_AF", "gnomAD v4.1 南アジア頻度", "South Asian"),
        (145, "gnomADe4.1_AF", "gnomAD v4.1 エクソーム全体", "エクソーム限定頻度"),
        (146, "gnomADe4.1_EAS_AF", "gnomAD v4.1 エクソーム東アジア", "エクソーム限定"),
        (147, "gnomADg4.1_AF", "gnomAD v4.1 ゲノム全体", "WGS限定頻度"),
        (148, "gnomADg4.1_EAS_AF", "gnomAD v4.1 ゲノム東アジア", "WGS限定"),
        (149, "gnomAD_AF", "gnomAD 全体頻度 (旧)", "gnomAD v2.1/v3"),
        (150, "gnomAD_EAS_AF", "gnomAD 東アジア頻度 (旧)", "gnomAD v2.1/v3"),
        (151, "AllofUs_ALL_AF", "All of Us 全体頻度", "米国多様性コホート"),
        (152, "AllofUs_EAS_AF", "All of Us 東アジア頻度", "米国コホート"),
        (153, "ToMMo_AF", "ToMMo 全体頻度", "東北メディカル・メガバンク (日本人)"),
        (154, "ToMMo14K_AF", "ToMMo14K頻度", "14,000人日本人"),
        (155, "HGVD_AF", "HGVD頻度", "Human Genetic Variation Database (日本人)"),
        (156, "ExAC_AF", "ExAC全体頻度", "Exome Aggregation Consortium"),
        (157, "ExAC_EAS_AF", "ExAC東アジア頻度", "ExAC"),
        (158, "1000Gp3_AF", "1000G Phase3 全体頻度", "1000 Genomes Project"),
        (159, "1000Gp3_EAS_AF", "1000G Phase3 東アジア頻度", "1000 Genomes"),
        (160, "AF", "VCF INFO AF", "このVCF内のアレル頻度"),
        (161, "MAX_AF", "最大集団頻度", "全集団中の最大頻度"),
        (162, "MAX_AF_POPS", "最大頻度集団", "MAXを示した集団名"),

        # ===== Tier 8: Gene Constraint (遺伝子制約) =====
        (163, "gnomAD_pLI", "pLI (LoF不耐性確率)", ">0.9 高いLoF不耐性 (ハプロ不全可能性)"),
        (164, "gnomAD_LOEUF", "LOEUF (LoF観察/期待比上限)", "<0.35 強いLoF不耐性"),
        (165, "gnomAD_oe_lof", "LoF observed/expected", "観察/期待比 (低いほど不耐性)"),
        (166, "gnomAD_oe_lof_upper", "LoF o/e 上限", "90% CI上限"),
        (167, "gnomAD_oe_mis", "ミスセンス observed/expected", "ミスセンス不耐性指標"),
        (168, "gnomAD_oe_syn", "同義置換 observed/expected", "同義置換率 (対照)"),
        (169, "ExAC_pLI", "ExAC pLI", "ExACベースpLI"),
        (170, "LoFtool_score", "LoFtoolスコア", "低いほどLoF不耐性"),
        (171, "RVIS_ExAC", "RVISスコア", "Residual Variation Intolerance Score"),
        (172, "Gene_indispensability_score", "遺伝子不可欠スコア", "高いほど必須遺伝子"),
        (173, "Essential_gene", "必須遺伝子", "E (Essential), N (Non-essential)"),

        # ===== Tier 2: Additional Phenotype/Disease (追加表現型情報) =====
        (174, "ClinGen_Haploinsufficiency_Score", "ClinGenハプロ不全スコア", "0-3 (3=十分な証拠)"),
        (175, "ClinGen_Haploinsufficiency_Description", "ClinGenハプロ不全説明", "Sufficient/Some/Little evidence"),
        (176, "ClinGen_Triplosensitivity_Score", "ClinGenトリプロ感受性スコア", "0-3"),
        (177, "ClinGen_Triplosensitivity_Description", "ClinGenトリプロ感受性説明", "用量感受性説明"),
        (178, "Gene_full_name", "遺伝子フルネーム", "正式遺伝子名"),
        (179, "Function_description", "機能説明", "UniProtからの機能記述"),
        (180, "Disease_description", "疾患説明", "関連疾患の詳細説明"),
        (181, "Pathway", "パスウェイ", "関連する生物学的経路"),

        # ===== その他重要カラム =====
        (182, "PICK", "VEP PICK選択", "1 = VEPが選択した代表アノテーション"),
        (183, "PUBMED", "PubMed ID", "関連文献のPMID"),
        (184, "SOMATIC", "体細胞変異フラグ", "既知の体細胞変異"),
        (185, "PHENO", "表現型フラグ", "表現型関連"),
        (186, "MOTIF_NAME", "モチーフ名", "転写因子結合モチーフ"),
        (187, "MOTIF_POS", "モチーフ内位置", "モチーフ内の変異位置"),
        (188, "HIGH_INF_POS", "高情報量位置", "モチーフ内の情報量"),
        (189, "MOTIF_SCORE_CHANGE", "モチーフスコア変化", "結合能への影響"),
    ]

    for num, col_name, desc, example in column_descriptions:
        legend_ws.cell(row=row, column=1, value=num).border = THIN_BORDER
        legend_ws.cell(row=row, column=2, value=col_name).border = THIN_BORDER
        legend_ws.cell(row=row, column=3, value=desc).border = THIN_BORDER
        legend_ws.cell(row=row, column=4, value=example).border = THIN_BORDER
        row += 1

    # Column widths for legend
    legend_ws.column_dimensions['A'].width = 8
    legend_ws.column_dimensions['B'].width = 28
    legend_ws.column_dimensions['C'].width = 35
    legend_ws.column_dimensions['D'].width = 60

    # Create description sheet (2nd sheet, after Variants)
    ws_desc = wb.create_sheet("説明 (Description)")
    
    # Write column descriptions with order numbers
    row = 1
    ws_desc.cell(row=row, column=1, value="カラム説明 (Column Descriptions)").font = Font(bold=True, size=14)
    row += 1
    ws_desc.cell(row=row, column=1, value="※ 番号を変更すると、次回実行時にカラムの順序が変更されます").font = Font(italic=True, color="FF0000")
    row += 2
    
    col_descriptions = create_column_descriptions()
    
    # Write header
    ws_desc.cell(row=row, column=1, value="番号 (Order)").font = Font(bold=True)
    ws_desc.cell(row=row, column=2, value="カラム名 (Column Name)").font = Font(bold=True)
    ws_desc.cell(row=row, column=3, value="説明 (Description)").font = Font(bold=True)
    ws_desc.cell(row=row, column=1).fill = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
    ws_desc.cell(row=row, column=2).fill = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
    ws_desc.cell(row=row, column=3).fill = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
    ws_desc.cell(row=row, column=1).font = FONT_HEADER
    ws_desc.cell(row=row, column=2).font = FONT_HEADER
    ws_desc.cell(row=row, column=3).font = FONT_HEADER
    row += 1
    
    # Write column descriptions with order numbers
    for col in columns:
        order_num = get_column_order_number(col, samples)
        desc = ""
        
        if col in col_descriptions:
            desc = col_descriptions[col]
        elif col.endswith('_GT'):
            sample = col.replace('_GT', '')
            desc = f'{sample}のジェノタイプ (Genotype for {sample}) - 0/0: ホモ接合リファレンス, 0/1: ヘテロ接合, 1/1: ホモ接合代替'
        elif col.endswith('_DP'):
            sample = col.replace('_DP', '')
            desc = f'{sample}のリード深度 (Read depth for {sample})'
        elif col.endswith('_GQ'):
            sample = col.replace('_GQ', '')
            desc = f'{sample}のジェノタイプ品質 (Genotype quality for {sample})'
        elif col.endswith('_AD'):
            sample = col.replace('_AD', '')
            desc = f'{sample}のアレル深度 (Allele depth for {sample}) - リファレンス,代替アレルのリード数'
        elif col.endswith('_AB'):
            sample = col.replace('_AB', '')
            desc = f'{sample}のアレルバランス (Allele balance for {sample}) - 代替アレルの割合'
        elif col.endswith('_VAF'):
            sample = col.replace('_VAF', '')
            desc = f'{sample}のバリアントアレル頻度 (Variant allele frequency for {sample}) - 代替アレルの割合(%)'
        else:
            # デフォルト説明
            tier = get_column_tier(col, samples)
            tier_names = {
                1: "基本バリアント情報",
                2: "臨床的病原性情報",
                3: "サンプルジェノタイプ",
                4: "病原性予測スコア",
                5: "スプライシング予測",
                6: "集団頻度",
                7: "遺伝子制約",
                8: "疾患・表現型",
                9: "その他"
            }
            desc = f'{tier_names.get(tier, "その他")} ({col})'
        
        ws_desc.cell(row=row, column=1, value=order_num)
        ws_desc.cell(row=row, column=2, value=col)
        ws_desc.cell(row=row, column=3, value=desc)
        row += 1
    
    # Add spacing
    row += 2
    
    # Write marker descriptions
    marker_descriptions = create_marker_descriptions()
    
    for section_title, items in marker_descriptions.items():
        ws_desc.cell(row=row, column=1, value=section_title).font = Font(bold=True, size=12)
        row += 1
        
        # Write header
        ws_desc.cell(row=row, column=1, value="色 (Color)").font = Font(bold=True)
        ws_desc.cell(row=row, column=2, value="説明 (Description)").font = Font(bold=True)
        ws_desc.cell(row=row, column=1).fill = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
        ws_desc.cell(row=row, column=2).fill = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
        ws_desc.cell(row=row, column=1).font = FONT_HEADER
        ws_desc.cell(row=row, column=2).font = FONT_HEADER
        row += 1
        
        for color, desc in items:
            ws_desc.cell(row=row, column=1, value=color)
            ws_desc.cell(row=row, column=2, value=desc)
            row += 1
        
        row += 1
    
    # Set column widths for description sheet
    ws_desc.column_dimensions['A'].width = 12  # 番号
    ws_desc.column_dimensions['B'].width = 30  # カラム名
    ws_desc.column_dimensions['C'].width = 80  # 説明
    
    # Freeze header row
    ws_desc.freeze_panes = 'A2'

    wb.save(output_path)

    print(f"Saved: {output_path}")
    print(f"  Total: {len(records)} variants, {len(columns)} columns")
    print(f"  P/LP: {stats['plp']}, HGMD DM: {stats['hgmd']}, AM>0.9: {stats['am']}, SpliceAI>0.8: {stats['splice']}")


_TOMMO61K_DIR = '/data/extradrive21/NGS/reference/JMORP'
_TOMMO61K_PATTERN = 'tommo-61kjpn-20250616-GRCh38-snvindel-af-autosome-{chrom}.vcf.gz'


def _annotate_tommo_nhomalt(records):
    """Annotate parsed VCF records with ToMMo 61KJPN nhomalt (real data)."""
    if not records:
        return
    by_chrom = {}
    for rec in records:
        chrom = rec.get('CHROM', '')
        pos = rec.get('POS', '')
        if chrom and pos:
            by_chrom.setdefault(chrom, set()).add(f'{chrom}:{pos}')
    nhom_map = {}
    for chrom, region_set in by_chrom.items():
        vcf_path = os.path.join(_TOMMO61K_DIR, _TOMMO61K_PATTERN.format(chrom=chrom))
        if not os.path.exists(vcf_path):
            continue
        regions = list(region_set)
        for i in range(0, len(regions), 1000):
            batch = regions[i:i + 1000]
            try:
                result = subprocess.run(
                    ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%nhomalt\n',
                     '-r', ','.join(batch), vcf_path],
                    capture_output=True, text=True, timeout=60)
                for line in result.stdout.strip().split('\n'):
                    if not line:
                        continue
                    parts = line.split('\t')
                    if len(parts) >= 5:
                        alts = parts[3].split(',')
                        nhoms = parts[4].split(',')
                        for j, alt in enumerate(alts):
                            nh = nhoms[j] if j < len(nhoms) else nhoms[0]
                            nhom_map[(parts[0], parts[1], parts[2], alt)] = nh
            except Exception:
                pass
    for rec in records:
        key = (rec.get('CHROM', ''), rec.get('POS', ''),
               rec.get('REF', ''), rec.get('ALT', ''))
        rec['ToMMo_nhomalt'] = nhom_map.get(key, '')


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description='Convert VCF to Excel with tier-based column ordering',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Output Modes:
  minimal       Essential clinical columns only (~50 columns)
                Includes: Gene, Consequence, ClinVar, HGMD, key predictions,
                          SpliceAI, key gnomAD frequencies, sample genotypes

  standard      Balanced clinical columns (default, ~100 columns)
                Includes: All minimal columns + detailed predictions,
                          more population frequencies, gene constraint scores

  comprehensive All available columns (~250+ columns)
                Includes: All VEP annotations, dbNSFP scores, all population
                          frequencies, gene constraint metrics, etc.

Examples:
  %(prog)s input.vcf.gz                              # Standard mode (default)
  %(prog)s input.vcf.gz output.xlsx                  # Standard mode
  %(prog)s input.vcf.gz output.xlsx --mode minimal   # Minimal mode
  %(prog)s input.vcf.gz --mode comprehensive         # Comprehensive mode
"""
    )
    parser.add_argument('input_vcf', help='Input VCF file (can be gzipped)')
    parser.add_argument('output_xlsx', nargs='?', help='Output Excel file (default: input.xlsx)')
    parser.add_argument('--mode', '-m', choices=['minimal', 'standard', 'comprehensive'],
                        default='standard',
                        help='Output mode: minimal (~50), standard (default, ~100), or comprehensive (~250 cols)')

    args = parser.parse_args()

    input_vcf = args.input_vcf
    output_xlsx = args.output_xlsx if args.output_xlsx else str(Path(input_vcf).stem) + '.xlsx'
    mode = args.mode

    if not Path(input_vcf).exists():
        print(f"Error: File not found: {input_vcf}")
        sys.exit(1)

    print(f"Input:  {input_vcf}")
    print(f"Output: {output_xlsx}")
    print(f"Mode:   {mode.upper()}")

    records, samples = parse_vcf(input_vcf)
    _annotate_tommo_nhomalt(records)
    write_excel(records, output_xlsx, samples, mode=mode)


if __name__ == '__main__':
    main()
