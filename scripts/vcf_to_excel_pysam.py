#!/usr/bin/env python3
"""
VCF to Excel Converter using pysam (Fast C-based parsing) v2.1

Uses pysam's VariantFile for 5-10x faster parsing than pure Python gzip.
Tier-based column organization with MINIMAL/STANDARD/COMPREHENSIVE modes.

Usage:
  python vcf_to_excel_pysam.py input.vcf.gz [output.xlsx] [--mode minimal|standard|comprehensive]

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
except ImportError:
    print("Error: openpyxl not installed. Run: pip install openpyxl", file=sys.stderr)
    sys.exit(1)

# ============================================================================
# Tier Color Definitions
# ============================================================================
TIER_COLORS = {
    1: PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid"),
    2: PatternFill(start_color="C00000", end_color="C00000", fill_type="solid"),
    3: PatternFill(start_color="548235", end_color="548235", fill_type="solid"),
    4: PatternFill(start_color="ED7D31", end_color="ED7D31", fill_type="solid"),
    5: PatternFill(start_color="BF9000", end_color="BF9000", fill_type="solid"),
    6: PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),
    7: PatternFill(start_color="00B0F0", end_color="00B0F0", fill_type="solid"),
    8: PatternFill(start_color="C55A11", end_color="C55A11", fill_type="solid"),
    9: PatternFill(start_color="767171", end_color="767171", fill_type="solid"),
}

FILL_PLP = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")
FILL_HGMD = PatternFill(start_color="FFCCFF", end_color="FFCCFF", fill_type="solid")
FILL_AM = PatternFill(start_color="FFE6CC", end_color="FFE6CC", fill_type="solid")
FILL_SPLICEAI = PatternFill(start_color="FFFFCC", end_color="FFFFCC", fill_type="solid")

FONT_HEADER = Font(color="FFFFFF", bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'), right=Side(style='thin'),
    top=Side(style='thin'), bottom=Side(style='thin')
)

# Tier definitions (same as original vcf_to_excel.py)
TIER1_BASIC = [
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp', 'HGVSg',
    'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'MANE',
    'Feature', 'Feature_type', 'BIOTYPE', 'EXON', 'INTRON',
    'Protein_position', 'Amino_acids', 'Codons', 'CDS_position', 'cDNA_position',
    'STRAND', 'TSL', 'APPRIS', 'FLAGS', 'ENSP', 'SWISSPROT', 'TREMBL', 'UNIPARC',
]

TIER2_CLINICAL = [
    'CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig', 'CLNDN', 'CLNSIGCONF',
    'ClinVar', 'ClinVar_ID', 'ClinVar_AF',
    # ClinVar VCFからの追加フィールド
    'CLNSIG', 'CLNREVSTAT', 'CLNHGVS', 'CLNVC', 'CLNDISDB', 'ALLELEID', 'GENEINFO',
    'HGMD', 'HGMD_CLASS', 'HGMD_ID', 'HGMDmut',
]

TIER4_PATHOGENICITY = [
    'REVEL_score', 'REVEL_rankscore', 'CADD_phred', 'CADD_raw',
    'AlphaMissense_score', 'AlphaMissense_pred', 'AlphaMissense_rankscore',
    'popEVE_score', 'popEVE_pred', 'MVP_score', 'gMVP_score', 'MPC_score',
    'BayesDel_addAF_score', 'BayesDel_addAF_pred', 'MetaRNN_score', 'MetaRNN_pred',
    'SIFT_score', 'SIFT_pred', 'SIFT4G_score', 'SIFT4G_pred',
    'Polyphen2_HDIV_score', 'Polyphen2_HDIV_pred',
    'Polyphen2_HVAR_score', 'Polyphen2_HVAR_pred',
    'MutationTaster_score', 'MutationTaster_pred',
]

TIER5_SPLICING = [
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
]

TIER6_FREQUENCY = [
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_nhomalt',
    'AllofUs_ALL_AF', 'AllofUs_POPMAX_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    'gnomADe_AF', 'gnomADg_AF',
    'ToMMo_AF', 'ToMMo54KJPN_AF', 'ToMMo_nhomalt',
    'AF', 'MAX_AF',
]

TIER7_CONSTRAINT = [
    'gnomAD_pLI', 'gnomAD_LOEUF', 'gnomAD_MOEUF',
    'LoFtool_score', 'RVIS_ExAC',
]

TIER8_DISEASE = [
    'OMIM_id', 'MIM_disease', 'HPO_id', 'HPO_name',
    'Orphanet_disorder', 'GenCC_disease_title',
]

# ============================================================================
# Column Order Definition (番号で順序を制御)
# ============================================================================
# 番号を変更することでカラムの順序を変更できます
# 説明シートの番号を変更すると、次回実行時にカラム順序が反映されます

COLUMN_ORDER = {
    # Tier 1: バリアント同定 + 遺伝子・機能 (1-14)
    1: 'CHROM', 2: 'POS', 3: 'ID', 4: 'REF', 5: 'ALT', 6: 'QUAL', 7: 'FILTER',
    8: 'SYMBOL', 9: 'Gene', 10: 'Consequence', 11: 'IMPACT', 12: 'HGVSc', 13: 'HGVSp', 14: 'HGVSg',

    # Tier 1.5: サンプルジェノタイプ・品質 (15-30) - 動的に追加
    # QUAL/FILTERの直後に配置し、品質情報を一目で確認可能にする
    # サンプルごとに GT, DP, GQ, AD, AB, VAF が追加されます

    # Tier 2: 転写産物詳細 (31-50)
    31: 'EXON', 32: 'INTRON', 33: 'CANONICAL', 34: 'MANE_SELECT', 35: 'MANE_PLUS_CLINICAL', 36: 'MANE',
    37: 'Feature', 38: 'Feature_type', 39: 'BIOTYPE',
    40: 'Protein_position', 41: 'Amino_acids', 42: 'Codons', 43: 'CDS_position', 44: 'cDNA_position',
    45: 'STRAND', 46: 'TSL', 47: 'APPRIS', 48: 'FLAGS', 49: 'ENSP', 50: 'SWISSPROT',

    # Tier 3: 臨床的病原性情報 (51-100)
    51: 'CLIN_SIG', 52: 'ClinVar_CLNSIG', 53: 'clinvar_clnsig', 54: 'CLNDN', 55: 'CLNSIGCONF',
    56: 'ClinVar', 57: 'ClinVar_ID', 58: 'ClinVar_AF', 59: 'clinvar_id', 60: 'clinvar_trait',
    61: 'clinvar_review', 62: 'clinvar_hgvs', 63: 'ClinVar_stars',
    # ClinVar VCFからの追加フィールド
    64: 'CLNSIG', 65: 'CLNREVSTAT', 66: 'CLNHGVS', 67: 'CLNVC', 68: 'CLNDISDB', 69: 'ALLELEID',
    70: 'HGMD', 71: 'HGMD_CLASS', 72: 'HGMD_ID', 73: 'HGMDmut', 74: 'HGMD_PHEN',
    75: 'P/LP', 76: 'HGMD_DM',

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
    # Tier 2旧メンバー (使用頻度低)
    703: 'TREMBL', 704: 'UNIPARC',
}

# サンプルカラムの番号範囲（動的に追加）
# Tier 1.5: QUAL/FILTER直後、遺伝子詳細の前
SAMPLE_COLUMN_START = 15
SAMPLE_COLUMN_STEP = 10  # 各サンプルで10番号ずつ使用

# ============================================================================
# Output Mode Column Definitions
# ============================================================================

# Sample columns to include for each sample (added dynamically)
SAMPLE_COLUMNS = ['GT', 'DP', 'GQ', 'AD', 'AB', 'VAF']

# MINIMAL mode: Essential clinical columns only (~50 columns)
# 順序: バリアント → 遺伝子 → サンプル品質(動的) → 臨床 → 予測 → 頻度 → その他
MINIMAL_COLUMNS = [
    # Variant Details
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    # Gene & Consequence
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
    'EXON', 'INTRON',
    # (Sample GT/DP/GQ/AD/AB/VAF columns inserted here dynamically)
    # Transcript
    'CANONICAL', 'MANE_SELECT',
    # Clinical Pathogenicity
    'CLIN_SIG', 'clinvar_clnsig', 'clinvar_id', 'clinvar_trait', 'clinvar_review',
    'HGMD_CLASS', 'HGMD_PHEN',
    # Key Predictions
    'REVEL_score', 'AlphaMissense_score', 'AlphaMissense_pred',
    'CADD_phred', 'SIFT', 'PolyPhen',
    # Splicing
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    # Key Population Frequency
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_EAS_AF',
    'ToMMo_AF', 'ToMMo_nhomalt', 'MAX_AF',
    # Inheritance & Phenotype
    'MIM_disease', 'MIM_inheritance', 'Orphanet_disorder',
    # Gene Constraint
    'gnomAD_pLI', 'gnomAD_LOEUF',
    # Other
    'Existing_variation', 'PUBMED',
]

# STANDARD mode: Balanced clinical columns (~100 columns)
# 順序: バリアント → 遺伝子 → サンプル品質(動的) → 臨床 → 予測 → スプライシング → 頻度 → 制約 → 疾患 → その他
STANDARD_COLUMNS = [
    # === Variant Details ===
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    # === Gene & Consequence ===
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT',
    'HGVSc', 'HGVSp', 'Protein_position', 'Amino_acids', 'Codons',
    'EXON', 'INTRON',
    # (Sample GT/DP/GQ/AD/AB/VAF columns inserted here dynamically)
    # === Transcript Details ===
    'BIOTYPE', 'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL',
    # === Clinical Pathogenicity ===
    'CLIN_SIG', 'clinvar_clnsig', 'clinvar_id', 'clinvar_trait', 'clinvar_review',
    'clinvar_hgvs', 'ClinVar_stars',
    'ClinVar', 'ClinVar_CLNSIG', 'ClinVar_CLNDN', 'ClinVar_CLNHGVS',
    'ClinVar_CLNREVSTAT', 'ClinVar_CLNSIGCONF', 'ClinVar_CLNVC',
    'ClinVar_CLNDISDB', 'ClinVar_ALLELEID', 'ClinVar_GENEINFO',
    'clinvar_OMIM_id', 'clinvar_Orphanet_id',
    'ClinGen_Haploinsufficiency_Description', 'ClinGen_Haploinsufficiency_Score',
    'HGMD_CLASS', 'HGMD_PHEN', 'HGMD_ID', 'HGMD_GENE',
    # === Key Predictions ===
    'REVEL_score', 'REVEL_rankscore',
    'AlphaMissense_score', 'AlphaMissense_pred',
    'CADD_phred', 'CADD_raw',
    'MetaRNN_score', 'MetaRNN_pred',
    'BayesDel_addAF_score', 'BayesDel_addAF_pred',
    'BayesDel_noAF_score',
    'SIFT_score', 'SIFT_pred', 'SIFT',
    'Polyphen2_HDIV_score', 'Polyphen2_HDIV_pred', 'PolyPhen',
    'MutationTaster_pred',
    'popEVE_score', 'popEVE_pred',
    'ClinPred_pred', 'ClinPred_score',
    'DEOGEN2_score',
    'ESM1b_score',
    'HIPred_score',
    'M-CAP_score',
    'MetaLR_score', 'MetaSVM_score',
    'MisFit_D_score', 'MisFit_S_score',
    'MutPred2_score',
    'MutationAssessor_score',
    'PROVEAN_pred', 'PROVEAN_score',
    'PrimateAI_score',
    'VEST4_score',
    'MOTIF_SCORE_CHANGE',
    # === Splicing ===
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
    'MaxEntScan_alt', 'MaxEntScan_ref', 'MaxEntScan_diff',
    # === Population Frequency ===
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_POPMAX_AF', 'gnomAD4.1_joint_nhomalt',
    'gnomAD4.1_joint_EAS_AF', 'gnomAD4.1_joint_NFE_AF', 'gnomAD4.1_joint_AFR_AF',
    'gnomADg_AF', 'gnomADe_AF',
    'AllofUs_ALL_AF', 'AllofUs_EAS_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    'ToMMo_AF', 'ToMMo54KJPN_AF', 'ToMMo_nhomalt',
    'AF', 'MAX_AF',
    # === Gene Constraint ===
    'gnomAD_pLI', 'gnomAD_LOEUF', 'gnomAD_oe_lof', 'gnomAD_oe_mis',
    'gnomAD_pNull', 'gnomAD_pRec',
    'LoFtool_score', 'RVIS_ExAC',
    # === Inheritance & Phenotype ===
    'MIM_disease', 'MIM_inheritance', 'MIM_phenotype', 'OMIM_id',
    'Orphanet_disorder', 'Orphanet_inheritance',
    'GenCC_disease_title', 'GenCC_classification', 'GenCC_moi',
    'GenCC_model_of_inheritance',
    'HPO_id', 'HPO_name',
    # === Other ===
    'Existing_variation', 'PUBMED', 'Feature', 'STRAND',
]


def get_csq_fields_from_header(vcf_path):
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


def parse_csq(csq_str, csq_fields):
    """Parse CSQ and return the most clinically relevant transcript data.

    Selection priority:
    1. MANE_SELECT transcripts, ranked by IMPACT (HIGH > MODERATE > LOW > MODIFIER)
    2. MANE_PLUS_CLINICAL transcripts, ranked by IMPACT
    3. CANONICAL=YES transcripts, ranked by IMPACT
    4. If none of the above, highest IMPACT transcript overall
    5. Fallback: first transcript
    """
    if not csq_str or not csq_fields:
        return {}

    IMPACT_RANK = {'HIGH': 4, 'MODERATE': 3, 'LOW': 2, 'MODIFIER': 1}

    result = {}
    field_idx = {f: i for i, f in enumerate(csq_fields)}
    transcripts = csq_str.split(',')

    mane_select_idx = field_idx.get('MANE_SELECT')
    mane_plus_idx = field_idx.get('MANE_PLUS_CLINICAL')
    canonical_idx = field_idx.get('CANONICAL')
    impact_idx = field_idx.get('IMPACT')

    mane_select_transcripts = []
    mane_plus_transcripts = []
    canonical_transcripts = []
    best_any = None
    best_any_rank = -1

    for t in transcripts:
        parts = t.split('|')
        impact_val = parts[impact_idx] if (impact_idx is not None and impact_idx < len(parts)) else ''
        rank = IMPACT_RANK.get(impact_val, 0)

        has_mane_select = (mane_select_idx is not None and mane_select_idx < len(parts)
                           and parts[mane_select_idx] and parts[mane_select_idx] != '.')
        has_mane_plus = (mane_plus_idx is not None and mane_plus_idx < len(parts)
                         and parts[mane_plus_idx] and parts[mane_plus_idx] != '.')
        is_canonical = (canonical_idx is not None and canonical_idx < len(parts)
                        and parts[canonical_idx] == 'YES')

        if has_mane_select:
            mane_select_transcripts.append((rank, parts))
        if has_mane_plus:
            mane_plus_transcripts.append((rank, parts))
        if is_canonical:
            canonical_transcripts.append((rank, parts))
        if rank > best_any_rank:
            best_any_rank = rank
            best_any = parts

    # Pick best transcript by priority: MANE_SELECT > MANE_PLUS > CANONICAL > best IMPACT
    chosen = None
    for candidates in [mane_select_transcripts, mane_plus_transcripts, canonical_transcripts]:
        if candidates:
            candidates.sort(key=lambda x: x[0], reverse=True)
            chosen = candidates[0][1]
            break
    if chosen is None:
        chosen = best_any if best_any is not None else transcripts[0].split('|')

    # Extract all fields, collapsing &-separated values to a single representative
    for field, idx in field_idx.items():
        if idx < len(chosen):
            val = chosen[idx]
            if val and val != '.':
                result[field] = _collapse_ampersand(field, val)

    # Derive MOI from multiple sources
    _derive_moi(result)

    return result


def _derive_moi(result):
    """Derive Mode of Inheritance by AGGREGATING across GenCC, ClinVar, OMIM,
    Orphanet, and HPO phenotype fields.

    Previous behavior used fallback logic (source 2 only consulted when source
    1 was empty). This missed dual-mode genes like POLG (OMIM has both
    "Progressive external ophthalmoplegia, AD" and "Alpers syndrome, AR" but
    GenCC may only record AR). We now union all sources so downstream AD/AR/
    XL tabs correctly receive every variant on a dual-mode gene.

    Also records the per-source contribution in MOI_sources so downstream
    consumers can see where each mode came from.
    """
    moi_values = set()
    sources = {}  # mode -> set of source names

    def _add(mode, src):
        moi_values.add(mode)
        sources.setdefault(mode, set()).add(src)

    def _scan(text, src):
        if not text:
            return
        tl = text.lower().replace('_', ' ')
        if 'dominant' in tl and 'x linked' not in tl and 'x-linked' not in tl:
            _add('AD', src)
        if 'recessive' in tl and 'x linked' not in tl and 'x-linked' not in tl:
            _add('AR', src)
        if 'x linked' in tl or 'x-linked' in tl:
            if 'recessive' in tl:
                _add('XLR', src); _add('XL', src)
            elif 'dominant' in tl:
                _add('XLD', src); _add('XL', src)
            else:
                _add('XL', src)
        if 'mitochondrial' in tl:
            _add('MT', src)
        if 'y linked' in tl or 'y-linked' in tl:
            _add('YL', src)

    # Source 1: GenCC (most reliable, per-entry)
    gencc = result.get('GenCC_model_of_inheritance', '')
    if gencc:
        for part in gencc.split('&'):
            _scan(part, 'GenCC')

    # Source 2: ClinVar disease DB (always consulted, not fallback)
    _scan(result.get('ClinVar_CLNDISDB', ''), 'ClinVar')

    # Source 3: Orphanet association type (always consulted)
    _scan(result.get('Orphanet_association_type', ''), 'Orphanet')

    # Source 4: HPO phenotype terms (Human_Pheno column, if already present)
    pheno = result.get('Human_Pheno', '') or result.get('HPO_Phenotypes', '')
    if pheno:
        if 'Autosomal dominant inheritance' in pheno:
            _add('AD', 'HPO')
        if 'Autosomal recessive inheritance' in pheno:
            _add('AR', 'HPO')
        if 'X-linked recessive inheritance' in pheno:
            _add('XLR', 'HPO'); _add('XL', 'HPO')
        if 'X-linked dominant inheritance' in pheno:
            _add('XLD', 'HPO'); _add('XL', 'HPO')
        if 'X-linked inheritance' in pheno and 'X-linked' not in pheno.replace('X-linked inheritance', ''):
            _add('XL', 'HPO')
        if 'Mitochondrial inheritance' in pheno:
            _add('MT', 'HPO')

    # Source 5: OMIM morbid inheritance (if dbNSFP_gene MIM_disease_inheritance
    # or similar column present in clinical_fields)
    omim_i = result.get('OMIM_inheritance', '') or result.get('MIM_inheritance', '')
    _scan(omim_i, 'OMIM')

    if moi_values:
        result['MOI'] = '/'.join(sorted(moi_values))
        # Per-mode source attribution: e.g. "AD:GenCC,HPO | AR:GenCC,OMIM"
        result['MOI_sources'] = ' | '.join(
            f'{m}:{",".join(sorted(sources[m]))}' for m in sorted(sources)
        )


def _collapse_ampersand(field, val):
    """Collapse &-separated dbNSFP values to a single representative value.

    For numeric scores (_score, _phred, _raw, _rankscore): pick max absolute value.
    For predictions (_pred): pick the most damaging category.
    For other fields: pick first non-missing value.
    """
    if '&' not in val:
        return val

    parts = [v.strip() for v in val.split('&')]
    non_missing = [v for v in parts if v and v != '.' and v != '_']

    if not non_missing:
        return '.'  # all missing → single dot

    field_lower = field.lower()

    # Inheritance fields: a gene with multiple disease entries (e.g. MSH2 =
    # Lynch syndrome [AD] + constitutional MMR deficiency [AR]) carries an
    # &-joined list of per-disease modes such as
    # "Autosomal_recessive&Autosomal_dominant&...". Collapsing to the first
    # token silently drops every other mode, which downstream _derive_moi /
    # compute_moi_full then read as single-mode — turning dual-mode genes into
    # the wrong MOI. Preserve the distinct modes (order-stable, deduplicated).
    if 'inheritance' in field_lower:
        seen = []
        for v in non_missing:
            if v not in seen:
                seen.append(v)
        return '&'.join(seen)

    # Numeric score fields: return max (most damaging)
    if any(kw in field_lower for kw in ('_score', '_phred', '_raw', '_rankscore')):
        best = None
        for v in non_missing:
            try:
                fv = float(v)
                if best is None or abs(fv) > abs(best):
                    best = fv
            except ValueError:
                continue
        if best is not None:
            # Preserve original precision
            for v in non_missing:
                try:
                    if float(v) == best:
                        return v
                except ValueError:
                    continue
            return str(best)

    # Prediction fields: return most damaging
    if '_pred' in field_lower or field in ('SIFT', 'PolyPhen'):
        PRED_RANK = {
            'D': 5, 'A': 5,                    # Damaging / Ambiguous(high)
            'P': 4,                             # Possibly damaging / Pathogenic
            'H': 4,                             # High (AlphaMissense)
            'M': 3,                             # Medium
            'L': 2,                             # Low
            'T': 1, 'B': 1, 'N': 1,            # Tolerated / Benign / Neutral
        }
        best_rank = -1
        best_val = non_missing[0]
        for v in non_missing:
            r = PRED_RANK.get(v[0].upper(), 0) if v else 0
            if r > best_rank:
                best_rank = r
                best_val = v
        return best_val

    # Default: first non-missing value
    return non_missing[0]


def get_spliceai_max(csq_data):
    """Get max SpliceAI score"""
    spliceai_fields = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                       'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']
    max_score = 0.0
    for field in spliceai_fields:
        val = csq_data.get(field, '')
        if val:
            try:
                for v in str(val).split('&'):
                    if v and v != '.':
                        max_score = max(max_score, float(v))
            except ValueError:
                pass
    return max_score


def get_alphamissense(csq_data):
    """Get AlphaMissense score"""
    for field in ['AlphaMissense_score', 'am_pathogenicity']:
        val = csq_data.get(field, '')
        if val:
            try:
                for v in str(val).split('&'):
                    if v and v != '.':
                        return float(v)
            except ValueError:
                pass
    return 0.0


def is_pathogenic(csq_data):
    """Check if variant is P/LP"""
    # CLIN_SIG: VEP annotation, ClinVar_CLNSIG: custom ClinVar annotation,
    # clinvar_clnsig: dbNSFP ClinVar, CLNSIG: INFO field from ClinVar VCF
    for field in ['CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig', 'CLNSIG']:
        val = csq_data.get(field, '').lower()
        if 'pathogenic' in val and 'conflicting' not in val:
            return True
    return False


def is_hgmd_dm(csq_data):
    """Check if HGMD DM"""
    for field in ['HGMD_CLASS', 'HGMDmut_CLASS', 'HGMD']:
        val = csq_data.get(field, '').upper()
        if val in ['DM', 'DM?']:
            return True
    return False


def parse_vcf_pysam(vcf_path):
    """Parse VCF using pysam (fast C-based parsing)"""
    csq_fields = get_csq_fields_from_header(vcf_path)
    print(f"CSQ fields: {len(csq_fields)}")

    if not csq_fields:
        print("[WARN] VCF does not contain CSQ/VEP annotations.")
        print("[WARN] Excel output will have limited columns (no VEP annotations).")

    try:
        vcf = pysam.VariantFile(str(vcf_path))
    except Exception as e:
        print(f"[ERROR] Failed to open VCF file: {e}")
        sys.exit(1)

    samples = list(vcf.header.samples)
    print(f"Samples: {samples}")

    records = []
    seen_variants = set()  # 重複チェック用
    count = 0
    dup_count = 0

    for variant in vcf:
        count += 1
        if count % 50000 == 0:
            print(f"  Processed {count} variants...")

        # 重複チェック: CHROM+POS+REF+ALT
        alt_str = ','.join(str(a) for a in variant.alts) if variant.alts else ''
        variant_key = (variant.chrom, variant.pos, variant.ref, alt_str)
        if variant_key in seen_variants:
            dup_count += 1
            continue
        seen_variants.add(variant_key)

        # Basic fields
        record = {
            'CHROM': variant.chrom,
            'POS': variant.pos,
            'ID': variant.id if variant.id else '',
            'REF': variant.ref,
            'ALT': alt_str,
            'QUAL': variant.qual if variant.qual else '',
            'FILTER': ','.join(variant.filter.keys()) if variant.filter else 'PASS',
        }

        # Parse CSQ (only if present in header)
        csq_str = ''
        csq_data = {}
        if csq_fields:
            try:
                csq_str = variant.info.get('CSQ', '')
                if isinstance(csq_str, tuple):
                    csq_str = ','.join(csq_str) if csq_str else ''
                csq_data = parse_csq(csq_str, csq_fields)
            except (ValueError, KeyError):
                pass
        record.update(csq_data)

        # Computed fields
        spliceai_max = get_spliceai_max(csq_data)
        am_score = get_alphamissense(csq_data)
        plp = is_pathogenic(csq_data)
        hgmd_dm = is_hgmd_dm(csq_data)

        record['SpliceAI_max'] = f'{spliceai_max:.3f}' if spliceai_max > 0 else ''
        record['AlphaMissense_calc'] = f'{am_score:.3f}' if am_score > 0 else ''
        record['P/LP'] = 'Yes' if plp else ''
        record['HGMD_DM'] = 'Yes' if hgmd_dm else ''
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
    print(f"  Parsed: {count} variants, Unique: {len(records)}, Duplicates skipped: {dup_count}")
    return records, samples


def get_column_tier(col):
    """Get tier number for column"""
    if col in TIER1_BASIC or col.startswith('CHROM') or col.startswith('POS'):
        return 1
    if col in TIER2_CLINICAL or 'CLIN' in col.upper() or 'HGMD' in col.upper():
        return 2
    if '_GT' in col or '_DP' in col or '_GQ' in col or '_AD' in col or '_AB' in col or '_VAF' in col:
        return 3
    if col in TIER4_PATHOGENICITY or 'score' in col.lower():
        return 4
    if col in TIER5_SPLICING or 'SpliceAI' in col:
        return 5
    if col in TIER6_FREQUENCY or 'AF' in col or 'gnomAD' in col:
        return 6
    if col in TIER7_CONSTRAINT or 'pLI' in col or 'LOEUF' in col:
        return 7
    if col in TIER8_DISEASE or 'OMIM' in col or 'HPO' in col:
        return 8
    return 9


def order_columns(all_cols, samples):
    """Order columns by COLUMN_ORDER definition (番号順)

    サンプルカラム (GT/DP/GQ/AD/AB/VAF) は SAMPLE_COLUMN_START の番号位置に
    挿入されるため、COLUMN_ORDER の定義カラムとインターリーブされます。
    """
    ordered = []
    seen = set()

    # 全カラム（定義済み + サンプル）を番号付きリストに統合
    all_numbered = []

    # COLUMN_ORDERの定義カラム
    for order_num, col_name in sorted(COLUMN_ORDER.items()):
        if col_name in all_cols:
            all_numbered.append((order_num, col_name))

    # サンプルカラムを番号付きで追加
    for sample_idx, sample in enumerate(samples):
        sample_base = SAMPLE_COLUMN_START + sample_idx * SAMPLE_COLUMN_STEP
        for idx, suffix in enumerate(['_GT', '_DP', '_GQ', '_AD', '_AB', '_VAF']):
            col = f'{sample}{suffix}'
            if col in all_cols:
                all_numbered.append((sample_base + idx, col))

    # 番号順にソートして追加
    all_numbered.sort(key=lambda x: x[0])
    for order_num, col_name in all_numbered:
        if col_name not in seen:
            ordered.append(col_name)
            seen.add(col_name)
    
    # 残りのカラムを追加（Tier定義に基づいて順序付け）
    remaining = []
    for col in all_cols:
        if col not in seen and not col.startswith('_'):
            tier = get_column_tier(col)
            remaining.append((tier, col))
    
    # Tier順にソートして追加
    remaining.sort(key=lambda x: (x[0], x[1]))
    for tier, col in remaining:
        ordered.append(col)
        seen.add(col)
    
    return ordered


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
    """Create column descriptions dictionary - すべてのカラムに説明を追加"""
    descriptions = {
        # Basic variant information (Tier 1)
        'CHROM': '染色体番号 (Chromosome) - 1-22, X, Y, MT',
        'POS': '位置 (Position) - GRCh38座標系でのバリアント位置',
        'ID': 'バリアントID (Variant ID) - dbSNP ID (例: rs123456) など',
        'REF': 'リファレンスアレル (Reference allele) - リファレンスゲノムの塩基',
        'ALT': '代替アレル (Alternate allele) - バリアントの塩基',
        'QUAL': '品質スコア (Quality score) - Phredスケールでの品質値',
        'FILTER': 'フィルタリング結果 (Filter status) - PASS またはフィルタ名',
        
        # Gene & Consequence (Tier 1)
        'SYMBOL': '遺伝子シンボル (Gene symbol) - HGNC承認遺伝子名',
        'Gene': '遺伝子名 (Gene name) - 正式な遺伝子名',
        'Consequence': 'バリアントの影響 (Consequence type) - missense_variant, frameshift_variant, stop_gainedなど',
        'IMPACT': '影響度 (Impact) - HIGH: 高影響, MODERATE: 中影響, LOW: 低影響, MODIFIER: 修飾',
        'HGVSc': 'cDNA表記 (HGVS cDNA notation) - cDNAレベルでのHGVS表記',
        'HGVSp': 'タンパク質表記 (HGVS protein notation) - タンパク質レベルでのHGVS表記',
        'HGVSg': 'ゲノム表記 (HGVS genomic notation) - ゲノムレベルでのHGVS表記',
        'CANONICAL': '標準転写産物 (Canonical transcript) - YES: 標準転写産物, NO: 非標準',
        'MANE_SELECT': 'MANE Select転写産物 (MANE Select transcript) - 臨床的に推奨される転写産物',
        'MANE_PLUS_CLINICAL': 'MANE Plus Clinical転写産物 - 臨床的に重要な追加転写産物',
        'MANE': 'MANE転写産物情報',
        'Feature': '特徴 (Feature) - 転写産物ID (例: ENST00000123456)',
        'Feature_type': '特徴タイプ (Feature type) - Transcript, RegulatoryFeatureなど',
        'BIOTYPE': 'バイオタイプ (Biotype) - protein_coding, lncRNAなど',
        'EXON': 'エクソン番号 (Exon number) - エクソン番号/総エクソン数',
        'INTRON': 'イントロン番号 (Intron number) - イントロン番号/総イントロン数',
        'Protein_position': 'タンパク質位置 (Protein position) - アミノ酸位置',
        'Amino_acids': 'アミノ酸変化 (Amino acid change) - リファレンス/代替アミノ酸',
        'Codons': 'コドン変化 (Codon change) - リファレンス/代替コドン',
        'CDS_position': 'CDS位置 (CDS position) - コーディング配列内の位置',
        'cDNA_position': 'cDNA位置 (cDNA position) - cDNA内の位置',
        'STRAND': '鎖 (Strand) - 1: 正鎖, -1: 負鎖',
        'TSL': '転写産物サポートレベル (Transcript Support Level) - 1-5, 1が最も信頼性が高い',
        'APPRIS': 'APPRIS注釈 - principal, alternative, candidateなど',
        'FLAGS': 'フラグ (Flags) - 転写産物に関する追加情報',
        'ENSP': 'Ensembl Protein ID',
        'SWISSPROT': 'SwissProt ID',
        'TREMBL': 'TrEMBL ID',
        'UNIPARC': 'UniParc ID',
        
        # Clinical Pathogenicity (Tier 2)
        'CLIN_SIG': '臨床的意義 (Clinical significance) - Pathogenic, Likely_pathogenic, Benign, Likely_benign, Uncertain_significance',
        'ClinVar_CLNSIG': 'ClinVar臨床的意義 (ClinVar clinical significance)',
        'clinvar_clnsig': 'ClinVar臨床的意義 (小文字版)',
        'CLNDN': 'ClinVar疾患名 (ClinVar disease name)',
        'CLNSIGCONF': 'ClinVar信頼度 (ClinVar confidence)',
        'ClinVar': 'ClinVar情報',
        'ClinVar_ID': 'ClinVar ID',
        'ClinVar_AF': 'ClinVarアレル頻度 (ClinVar allele frequency)',
        'clinvar_id': 'ClinVar ID (小文字版)',
        'clinvar_trait': 'ClinVar疾患名 (ClinVar trait)',
        'clinvar_review': 'ClinVarレビューステータス (ClinVar review status) - 星の数で評価',
        'clinvar_hgvs': 'ClinVar HGVS表記',
        'ClinVar_stars': 'ClinVar星評価 (ClinVar stars) - 0-4星',
        # ClinVar VCFからの追加フィールド（より完全な情報）
        'CLNSIG': 'ClinVar臨床的意義 (ClinVar VCF) - Pathogenic, Likely_pathogenic, Benign, Likely_benign, Uncertain_significance, Conflicting_pathogenicity',
        'CLNREVSTAT': 'ClinVarレビューステータス (ClinVar review status) - practice_guideline, reviewed_by_expert_panel, criteria_provided, no_assertion_criteria_provided, no_assertion_provided',
        'CLNHGVS': 'ClinVar HGVS表記 (ClinVar VCF) - 一次アセンブリでのHGVS表記',
        'CLNVC': 'ClinVarバリアントタイプ (ClinVar variant type) - single_nucleotide_variant, deletion, insertion, duplication, etc.',
        'CLNDISDB': 'ClinVar疾患データベース (ClinVar disease database) - OMIM:NNNNNN, MedGen:NNNNNN などの形式',
        'ALLELEID': 'ClinVar Allele ID (ClinVar Allele ID) - ClinVarのアレルID',
        'GENEINFO': 'ClinVar遺伝子情報 (ClinVar gene info) - 遺伝子シンボル:遺伝子IDの形式',
        'HGMD': 'HGMD情報',
        'HGMD_CLASS': 'HGMD分類 (HGMD classification) - DM: disease-causing mutation, DM?: 可能性あり',
        'HGMD_ID': 'HGMD ID',
        'HGMDmut': 'HGMD変異情報',
        'HGMD_PHEN': 'HGMD表現型 (HGMD phenotype) - 関連する疾患・表現型',
        'P/LP': 'Pathogenic/Likely Pathogenic (ClinVar) - Yes: P/LP, 空欄: それ以外',
        'HGMD_DM': 'HGMD Disease-causing Mutation - Yes: DM/DM?, 空欄: それ以外',
        
        # Pathogenicity Predictions (Tier 4)
        'REVEL_score': 'REVELスコア (REVEL score) - 0-1, 高いほど病原性が高い',
        'REVEL_rankscore': 'REVELランクスコア (REVEL rank score) - 0-1, パーセンタイル',
        'AlphaMissense_score': 'AlphaMissenseスコア (AlphaMissense score) - 0-1, 高いほど病原性が高い',
        'AlphaMissense_pred': 'AlphaMissense予測 (AlphaMissense prediction) - pathogenic, benign',
        'AlphaMissense_rankscore': 'AlphaMissenseランクスコア',
        'AlphaMissense_calc': 'AlphaMissenseスコア (計算値) - 最大値を計算',
        'CADD_phred': 'CADD Phredスコア (CADD Phred score) - 高いほど病原性が高い, 通常>20で病原性',
        'CADD_raw': 'CADD Rawスコア (CADD raw score)',
        'popEVE_score': 'popEVEスコア (popEVE score) - 高いほど病原性が高い',
        'popEVE_pred': 'popEVE予測 (popEVE prediction)',
        'MVP_score': 'MVPスコア (MVP score)',
        'gMVP_score': 'gMVPスコア (gMVP score)',
        'MPC_score': 'MPCスコア (MPC score)',
        'BayesDel_addAF_score': 'BayesDel addAFスコア - アレル頻度を考慮したBayesDelスコア',
        'BayesDel_addAF_pred': 'BayesDel addAF予測',
        'MetaRNN_score': 'MetaRNNスコア (MetaRNN score)',
        'MetaRNN_pred': 'MetaRNN予測 (MetaRNN prediction)',
        'SIFT_score': 'SIFTスコア (SIFT score) - 0-1, 低いほど病原性が高い (<0.05でdeleterious)',
        'SIFT_pred': 'SIFT予測 (SIFT prediction) - Deleterious/Tolerated',
        'SIFT4G_score': 'SIFT4Gスコア (SIFT4G score)',
        'SIFT4G_pred': 'SIFT4G予測 (SIFT4G prediction)',
        'SIFT': 'SIFT情報 (統合)',
        'Polyphen2_HDIV_score': 'PolyPhen-2 HDIVスコア - 0-1, 高いほど病原性',
        'Polyphen2_HDIV_pred': 'PolyPhen-2 HDIV予測 - Probably_damaging/Possibly_damaging/Benign',
        'Polyphen2_HVAR_score': 'PolyPhen-2 HVARスコア',
        'Polyphen2_HVAR_pred': 'PolyPhen-2 HVAR予測',
        'PolyPhen': 'PolyPhen情報 (統合)',
        'MutationTaster_score': 'MutationTasterスコア',
        'MutationTaster_pred': 'MutationTaster予測 (MutationTaster prediction) - disease_causing/polymorphism',
        
        # Splicing (Tier 5)
        'SpliceAI_pred_DS_AG': 'SpliceAI Acceptor Gain (SpliceAI acceptor gain score) - 0-1, 高いほど影響',
        'SpliceAI_pred_DS_AL': 'SpliceAI Acceptor Loss (SpliceAI acceptor loss score) - 0-1, 高いほど影響',
        'SpliceAI_pred_DS_DG': 'SpliceAI Donor Gain (SpliceAI donor gain score) - 0-1, 高いほど影響',
        'SpliceAI_pred_DS_DL': 'SpliceAI Donor Loss (SpliceAI donor loss score) - 0-1, 高いほど影響',
        'SpliceAI_pred_DP_AG': 'SpliceAI Acceptor Gain Distance (距離情報)',
        'SpliceAI_pred_DP_AL': 'SpliceAI Acceptor Loss Distance (距離情報)',
        'SpliceAI_pred_DP_DG': 'SpliceAI Donor Gain Distance (距離情報)',
        'SpliceAI_pred_DP_DL': 'SpliceAI Donor Loss Distance (距離情報)',
        'SpliceAI_max': 'SpliceAI最大スコア (SpliceAI max score) - 0-1, 高いほどスプライシング影響 (>0.8で高影響)',
        'MaxEntScan_alt': 'MaxEntScan代替アレルスコア',
        'MaxEntScan_ref': 'MaxEntScanリファレンスアレルスコア',
        'MaxEntScan_diff': 'MaxEntScan差分スコア',
        
        # Population Frequency (Tier 6)
        'gnomAD4.1_joint_AF': 'gnomAD v4.1 全人口頻度 (gnomAD v4.1 joint allele frequency) - 全人口でのアレル頻度',
        'gnomAD4.1_joint_POPMAX_AF': 'gnomAD v4.1 最大人口頻度 (gnomAD v4.1 POPMAX AF) - 最大頻度の人口集団',
        'gnomAD4.1_joint_nhomalt': 'gnomAD v4.1 ホモ接合体数 (gnomAD v4.1 homozygous count) - ホモ接合体の数',
        'gnomAD4.1_joint_EAS_AF': 'gnomAD v4.1 東アジア人口頻度 (gnomAD v4.1 East Asian AF)',
        'gnomAD4.1_joint_NFE_AF': 'gnomAD v4.1 非フィンランド系ヨーロッパ人口頻度',
        'gnomAD4.1_joint_AFR_AF': 'gnomAD v4.1 アフリカ系人口頻度',
        'gnomADe_AF': 'gnomAD exome頻度 (gnomAD exome AF) - エクソームデータからの頻度',
        'gnomADg_AF': 'gnomAD genome頻度 (gnomAD genome AF) - ゲノムデータからの頻度',
        'AllofUs_ALL_AF': 'All of Us全人口頻度',
        'AllofUs_POPMAX_AF': 'All of Us最大人口頻度',
        'AllofUs_EAS_AF': 'All of Us東アジア人口頻度',
        'RegeneronME_ALL_AF': 'Regeneron Million Exomes全人口頻度',
        'RegeneronME_EAS_AF': 'Regeneron Million Exomes東アジア人口頻度',
        'ToMMo_AF': 'ToMMo頻度 (ToMMo allele frequency) - 日本人集団データ',
        'ToMMo54KJPN_AF': 'ToMMo 54KJPN頻度 - 日本人54Kサンプル',
        'ToMMo_nhomalt': 'ToMMo 61K ホモ接合体数 (実データ)',
        'AF': 'アレル頻度 (Allele frequency) - 一般的なアレル頻度',
        'MAX_AF': '最大アレル頻度 (Maximum allele frequency) - すべての集団での最大頻度',
        
        # Gene Constraint (Tier 7)
        'gnomAD_pLI': 'gnomAD pLI (probability of Loss-of-Function Intolerance) - 0-1, 高いほどLOF不耐性 (>0.9で不耐性)',
        'gnomAD_LOEUF': 'gnomAD LOEUF (Loss-of-Function Observed/Expected Upper bound Fraction) - 低いほど不耐性 (<0.35で不耐性)',
        'gnomAD_MOEUF': 'gnomAD MOEUF (Missense Observed/Expected Upper bound Fraction)',
        'gnomAD_oe_lof': 'gnomAD observed/expected LOF - LOF変異の観測/期待比',
        'gnomAD_oe_mis': 'gnomAD observed/expected missense - ミスセンス変異の観測/期待比',
        'LoFtool_score': 'LoFtoolスコア (LoFtool score) - 遺伝子のLOF不耐性スコア',
        'RVIS_ExAC': 'RVIS ExAC (Residual Variation Intolerance Score) - 低いほど不耐性',
        
        # Disease & Phenotype (Tier 8)
        'OMIM_id': 'OMIM ID (Online Mendelian Inheritance in Man) - 疾患ID',
        'MIM_disease': 'OMIM疾患名 (OMIM disease name)',
        'MIM_inheritance': 'OMIM遺伝形式 (OMIM inheritance pattern) - Autosomal dominant/recessive, X-linkedなど',
        'MIM_phenotype': 'OMIM表現型 (OMIM phenotype)',
        'HPO_id': 'HPO ID (Human Phenotype Ontology) - 表現型ID',
        'HPO_name': 'HPO名 (HPO term name) - 表現型名',
        'Orphanet_disorder': 'Orphanet疾患名 (Orphanet disorder)',
        'Orphanet_inheritance': 'Orphanet遺伝形式',
        'GenCC_disease_title': 'GenCC疾患タイトル',
        'GenCC_classification': 'GenCC分類',
        'GenCC_moi': 'GenCC遺伝形式 (GenCC mode of inheritance)',
        
        # Other (Tier 9)
        'Existing_variation': '既存バリアント (Existing variation) - dbSNP, COSMIC IDなど',
        'PUBMED': 'PubMed ID - 関連する文献ID',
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
            ('青色 (Blue)', 'Tier 1: 基本バリアント情報 (Basic variant information)'),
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


def write_excel(records, samples, output_path, mode='standard', custom_columns=None):
    """Write records to Excel with styling

    Args:
        records: List of variant records
        samples: List of sample names
        output_path: Output Excel file path
        mode: 'minimal', 'standard' (default), or 'comprehensive'
        custom_columns: Optional list of column names to include (overrides mode)
    """
    if not records:
        print("Warning: No variants to write")
        return

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Variants"

    # Get all columns
    all_cols = set()
    for rec in records:
        all_cols.update(k for k in rec.keys() if not k.startswith('_'))

    columns = order_columns(all_cols, samples)

    # Filter columns based on custom_columns or mode
    if custom_columns:
        # Custom column selection overrides mode
        custom_set = set(custom_columns)
        # Always include sample columns if not explicitly listed
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                custom_set.add(f'{sample}_{suffix}')
        columns = [col for col in columns if col in custom_set]
        print(f"  Custom columns: {len(columns)} columns selected")
    elif mode == 'minimal':
        base_cols = set(MINIMAL_COLUMNS)
        # Add sample columns
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                base_cols.add(f'{sample}_{suffix}')
        # Filter columns
        columns = [col for col in columns if col in base_cols]
        print(f"  Mode: {mode.upper()} ({len(columns)} columns)")
    elif mode == 'standard':
        # STANDARD mode: Include STANDARD_COLUMNS + sample columns only
        base_cols = set(STANDARD_COLUMNS)
        # Add sample columns
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                base_cols.add(f'{sample}_{suffix}')
        # Filter columns
        columns = [col for col in columns if col in base_cols]
        print(f"  Mode: {mode.upper()} ({len(columns)} columns)")
    # comprehensive mode: remove columns that are entirely empty across all records
    if mode == 'comprehensive':
        non_empty_cols = set()
        # Always keep essential columns
        for col in ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
                     'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'HGVSc', 'HGVSp', 'HGVSg',
                     'CANONICAL', 'MANE_SELECT', 'Feature', 'Feature_type', 'BIOTYPE',
                     'EXON', 'INTRON', 'Franklin']:
            non_empty_cols.add(col)
        # Keep sample columns
        for sample in samples:
            for suffix in SAMPLE_COLUMNS:
                non_empty_cols.add(f'{sample}_{suffix}')
        # Scan records for non-empty values
        for rec in records:
            for col in columns:
                if col not in non_empty_cols:
                    val = rec.get(col, '')
                    if val is not None and str(val).strip() not in ('', '.', 'None'):
                        non_empty_cols.add(col)
        before_count = len(columns)
        columns = [col for col in columns if col in non_empty_cols]
        print(f"  Mode: COMPREHENSIVE (removed {before_count - len(columns)} empty columns, {len(columns)} remaining)")

    # Franklin リンクカラムを末尾に追加
    columns.append('Franklin')

    # Write header
    for col_idx, col in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col)
        tier = get_column_tier(col)
        cell.fill = TIER_COLORS.get(tier, TIER_COLORS[9])
        cell.font = FONT_HEADER
        cell.border = THIN_BORDER
        cell.alignment = Alignment(horizontal='center')

    # Write data
    plp_count = hgmd_count = am_count = splice_count = 0

    for row_idx, rec in enumerate(records, 2):
        row_fill = None
        if rec.get('_is_plp'):
            row_fill = FILL_PLP
            plp_count += 1
        elif rec.get('_is_hgmd_dm'):
            row_fill = FILL_HGMD
            hgmd_count += 1
        elif rec.get('_am_score', 0) > 0.9:
            row_fill = FILL_AM
            am_count += 1
        elif rec.get('_spliceai_score', 0) > 0.8:
            row_fill = FILL_SPLICEAI
            splice_count += 1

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
            # VEP CSQフィールドの & 区切り → 代表値に集約
            if isinstance(val, str) and '&' in val:
                val = _collapse_ampersand(col, val)
            cell = ws.cell(row=row_idx, column=col_idx, value=val)
            cell.border = THIN_BORDER
            if row_fill:
                cell.fill = row_fill

    # Freeze header row and enable AutoFilter for sorting
    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = ws.dimensions

    # Auto-width (limited)
    for col_idx, col in enumerate(columns, 1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(col_idx)].width = min(20, max(8, len(col) + 2))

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
            tier = get_column_tier(col)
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
    print(f"  P/LP (red row): {plp_count}")
    print(f"  HGMD DM (pink row): {hgmd_count}")
    print(f"  AlphaMissense>0.9 (orange row): {am_count}")
    print(f"  SpliceAI>0.8 (yellow row): {splice_count}")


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
  %(prog)s input.vcf.gz --columns-file cols.txt      # Custom columns from file
  %(prog)s input.vcf.gz --columns CHROM,POS,SYMBOL   # Custom columns inline
  %(prog)s input.vcf.gz --list-columns               # List all available columns
"""
    )
    parser.add_argument('input_vcf', help='Input VCF file (can be gzipped)')
    parser.add_argument('output_xlsx', nargs='?', help='Output Excel file (default: input.xlsx)')
    parser.add_argument('--mode', '-m', choices=['minimal', 'standard', 'comprehensive'],
                        default='standard',
                        help='Output mode: minimal (~50), standard (default, ~100), or comprehensive (~250 cols)')
    parser.add_argument('--columns-file', '-cf',
                        help='File with column names to include (one per line). Overrides --mode.')
    parser.add_argument('--columns', '-c',
                        help='Comma-separated column names to include. Overrides --mode.')
    parser.add_argument('--list-columns', '-l', action='store_true',
                        help='List all available columns in the VCF and exit')

    args = parser.parse_args()

    input_vcf = args.input_vcf
    output_xlsx = args.output_xlsx if args.output_xlsx else str(Path(input_vcf).stem) + '.xlsx'
    mode = args.mode

    if not Path(input_vcf).exists():
        print(f"Error: File not found: {input_vcf}")
        sys.exit(1)

    # --list-columns: show available columns and exit
    if args.list_columns:
        print(f"Scanning columns in: {input_vcf}")
        records, samples = parse_vcf_pysam(input_vcf)
        all_cols = set()
        for rec in records:
            all_cols.update(k for k in rec.keys() if not k.startswith('_'))
        ordered = order_columns(all_cols, samples)
        print(f"\nAvailable columns ({len(ordered)}):")
        print("=" * 60)
        for i, col in enumerate(ordered, 1):
            tier = get_column_tier(col)
            tier_names = {1: 'Basic', 2: 'Clinical', 3: 'Sample', 4: 'Prediction',
                          5: 'Splicing', 6: 'Frequency', 7: 'Constraint', 8: 'Disease', 9: 'Other'}
            print(f"  {i:3d}. {col:<45s} [Tier {tier}: {tier_names.get(tier, 'Other')}]")
        # Write column list to file for easy editing
        cols_file = str(Path(input_vcf).stem) + '_columns.txt'
        with open(cols_file, 'w') as f:
            f.write("# Available columns from: {}\n".format(input_vcf))
            f.write("# Uncomment (remove #) columns you want to include\n")
            f.write("# Then use: --columns-file {}\n\n".format(cols_file))
            for col in ordered:
                tier = get_column_tier(col)
                tier_names = {1: 'Basic', 2: 'Clinical', 3: 'Sample', 4: 'Prediction',
                              5: 'Splicing', 6: 'Frequency', 7: 'Constraint', 8: 'Disease', 9: 'Other'}
                f.write(f"# {col}  # Tier {tier}: {tier_names.get(tier, 'Other')}\n")
        print(f"\nColumn list saved to: {cols_file}")
        print("Edit this file (uncomment desired columns) and use --columns-file")
        sys.exit(0)

    # Parse custom columns
    custom_columns = None
    if args.columns_file:
        cf_path = Path(args.columns_file)
        if not cf_path.exists():
            print(f"Error: Columns file not found: {args.columns_file}")
            sys.exit(1)
        custom_columns = []
        with open(cf_path) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    # Support "COLUMN_NAME  # comment" format
                    col = line.split('#')[0].strip().split()[0]
                    if col:
                        custom_columns.append(col)
        print(f"Custom columns from file: {len(custom_columns)} columns")
    elif args.columns:
        custom_columns = [c.strip() for c in args.columns.split(',') if c.strip()]
        print(f"Custom columns from argument: {len(custom_columns)} columns")

    print(f"Input:  {input_vcf}")
    print(f"Output: {output_xlsx}")
    if custom_columns:
        print(f"Columns: {len(custom_columns)} custom columns")
    else:
        print(f"Mode:   {mode.upper()}")

    records, samples = parse_vcf_pysam(input_vcf)
    _annotate_tommo_nhomalt(records)
    write_excel(records, samples, output_xlsx, mode=mode, custom_columns=custom_columns)


if __name__ == '__main__':
    main()
