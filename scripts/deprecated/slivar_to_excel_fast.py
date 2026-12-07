#!/usr/bin/env python3
"""
Fast SLIVAR VCF to Excel Converter (v2.0 - Full Tier Support)

Comprehensive parsing with Tier-based column ordering.
All CSQ fields are extracted with proper ClinVar/HGMD support.

Tier Order:
  1. Basic Info (Blue) - CHROM, POS, Gene, Consequence
  2. Clinical (Red) - ClinVar, HGMD
  3. Sample Info (Green) - GT, DP, GQ, AD
  4. Pathogenicity (Orange) - REVEL, CADD, AlphaMissense
  5. Splicing (Gold) - SpliceAI
  6. Frequency (Purple) - gnomAD, AllofUs
  7. Constraint (Cyan) - pLI, LOEUF
  8. Disease (Brown) - OMIM, HPO
  9. Additional (Gray) - Conservation, other

Usage:
  python slivar_to_excel_fast.py input.vcf.gz output.xlsx
"""

import sys
import subprocess
import re
import os
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    print("Error: pandas not installed. Run: pip install pandas", file=sys.stderr)
    sys.exit(1)

try:
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False

# Tier color definitions (same as full version)
TIER_COLORS = {
    1: "4472C4",   # Blue - Basic
    2: "C00000",   # Red - Clinical
    3: "548235",   # Green - Sample
    4: "ED7D31",   # Orange - Pathogenicity
    5: "BF9000",   # Gold - Splicing
    6: "7030A0",   # Purple - Frequency
    7: "00B0F0",   # Cyan - Constraint
    8: "C55A11",   # Brown - Disease
    9: "767171",   # Gray - Additional
}

# Row highlight colors
ROW_COLORS = {
    'plp': "FFCCCC",      # Light Red - P/LP
    'hgmd': "FFCCFF",     # Light Pink - HGMD DM
    'am': "FFE6CC",       # Light Orange - AlphaMissense high
    'splice': "FFFFCC",   # Light Yellow - SpliceAI high
}

# Tier 1: Basic Info
TIER1_COLS = [
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    'SYMBOL', 'Gene', 'Consequence', 'IMPACT', 'BIOTYPE',
    'HGVSc', 'HGVSp', 'Protein_position', 'Amino_acids', 'Codons',
    'EXON', 'INTRON', 'Feature', 'Feature_type',
    'CANONICAL', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'MANE',
    'Existing_variation', 'STRAND', 'FLAGS', 'VARIANT_CLASS',
    'cDNA_position', 'CDS_position', 'DISTANCE',
]

# Tier 2: Clinical
TIER2_COLS = [
    'clinvar_clnsig', 'clinvar_trait', 'clinvar_review', 'clinvar_id',
    'clinvar_hgvs', 'clinvar_var_source', 'clinvar_OMIM_id', 'clinvar_Orphanet_id',
    'CLIN_SIG',  # Also include VEP default
    'HGMD', 'HGMD_CLASS', 'HGMD_PHEN', 'HGMD_RANKSCORE',
    'G2P_complete', 'G2P_flag', 'G2P_gene_req',
]

# Tier 3: Sample Info (dynamically populated with sample names)
TIER3_SUFFIXES = ['_GT', '_DP', '_GQ', '_AD', '_AB', '_VAF']

# Tier 4: Pathogenicity
TIER4_COLS = [
    'REVEL_score', 'REVEL_rankscore', 'CADD_phred', 'CADD_raw',
    'AlphaMissense_score', 'AlphaMissense_pred', 'AlphaMissense_rankscore',
    'MVP_score', 'gMVP_score', 'popEVE_score', 'popEVE_pred',
    'MutPred2_score', 'MutPred2_pred',
    'BayesDel_addAF_score', 'BayesDel_addAF_pred', 'BayesDel_noAF_score',
    'MetaRNN_score', 'MetaRNN_pred',
    'MisFit_D_score', 'MisFit_S_score',
    'ClinPred_score', 'ClinPred_pred',
    'VEST4_score', 'MetaSVM_score', 'MetaSVM_pred',
    'MetaLR_score', 'MetaLR_pred', 'M-CAP_score', 'M-CAP_pred',
    'MPC_score', 'PrimateAI_score', 'PrimateAI_pred',
    'DEOGEN2_score', 'DEOGEN2_pred', 'ESM1b_score', 'ESM1b_pred',
    'SIFT_score', 'SIFT_pred', 'SIFT4G_score', 'SIFT4G_pred',
    'Polyphen2_HDIV_score', 'Polyphen2_HDIV_pred',
    'Polyphen2_HVAR_score', 'Polyphen2_HVAR_pred',
    'MutationTaster_score', 'MutationTaster_pred',
    'MutationAssessor_score', 'MutationAssessor_pred',
    'PROVEAN_score', 'PROVEAN_pred',
    'SIFT', 'PolyPhen',  # VEP defaults
]

# Tier 5: Splicing
TIER5_COLS = [
    'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL',
    'SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL',
    'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
    'SpliceAI_pred_SYMBOL', 'MaxEntScan_alt', 'MaxEntScan_diff', 'MaxEntScan_ref',
]

# Tier 6: Frequency
TIER6_COLS = [
    'gnomADg_AF', 'gnomADg_AC', 'gnomADg_AN', 'gnomADg_nhomalt',
    'gnomADe_AF', 'gnomADe_AC', 'gnomADe_AN', 'gnomADe_nhomalt',
    'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_AC', 'gnomAD4.1_joint_AN',
    'gnomAD4.1_joint_nhomalt', 'gnomAD4.1_joint_POPMAX_AF',
    'gnomAD4.1_joint_AFR_AF', 'gnomAD4.1_joint_AMR_AF',
    'gnomAD4.1_joint_ASJ_AF', 'gnomAD4.1_joint_EAS_AF',
    'gnomAD4.1_joint_FIN_AF', 'gnomAD4.1_joint_NFE_AF',
    'gnomAD4.1_joint_SAS_AF', 'gnomAD4.1_joint_flag',
    'AllofUs_ALL_AF', 'AllofUs_POPMAX_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    'AF', 'AC', 'AN', 'MAX_AF', 'MAX_AF_POPS',
    'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF',
    'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF', 'gnomADe_EAS_AF',
    'gnomADe_FIN_AF', 'gnomADe_MID_AF', 'gnomADe_NFE_AF', 'gnomADe_REMAINING_AF', 'gnomADe_SAS_AF',
    'gnomADg_AFR_AF', 'gnomADg_AMI_AF', 'gnomADg_AMR_AF', 'gnomADg_ASJ_AF',
    'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_MID_AF', 'gnomADg_NFE_AF',
    'gnomADg_REMAINING_AF', 'gnomADg_SAS_AF',
]

# Tier 7: Constraint
TIER7_COLS = [
    'gnomAD_pLI', 'gnomAD_pRec', 'gnomAD_pNull',
    'gnomAD_lof_oe', 'gnomAD_mis_oe', 'gnomAD_LOEUF', 'gnomAD_MOEUF',
    'P_HI_', 'HIPred_score', 'HIPred', 'GHIS',
    'ClinGen_Haploinsufficiency_Score', 'ClinGen_Haploinsufficiency_Description',
    'P_rec_', 'Known_rec_info',
    'RVIS_EVS', 'RVIS_ExAC', 'RVIS_percentile_ExAC',
    'ExAC_pLI', 'ExAC_pRec', 'ExAC_pNull',
    'Essential_gene', 'Essential_gene_CRISPR', 'Essential_gene_CRISPR2',
    'GDI', 'GDI_Phred', 'LoFtool_score',
]

# Tier 8: Disease
TIER8_COLS = [
    'OMIM_id', 'MIM_id', 'MIM_phenotype_id', 'MIM_disease',
    'Disease_description', 'Function_description',
    'Orphanet_disorder_id', 'Orphanet_disorder', 'Orphanet_association_type',
    'GenCC_id', 'GenCC_disease_title', 'GenCC_impact_class', 'GenCC_model_of_inheritance',
    'HPO_id', 'HPO_name',
    'GO_biological_process', 'GO_cellular_component', 'GO_molecular_function',
    'MGI_mouse_gene', 'MGI_mouse_phenotype',
    'ZFIN_zebrafish_gene', 'ZFIN_zebrafish_phenotype_quality',
    'Pathway_Uniprot_', 'Pathway_KEGG__id', 'Pathway_KEGG__full',
]

# Tier 9: Additional
TIER9_COLS = [
    'GERP++_RS', 'phyloP100way_vertebrate', 'phyloP470way_mammalian',
    'phastCons100way_vertebrate', 'phastCons470way_mammalian',
    'Interpro_domain', 'Ancestral_allele',
    'PUBMED', 'SOMATIC', 'PHENO', 'SOURCE', 'DOMAINS',
]


def clean_value(value):
    """Clean up dbNSFP/VEP values"""
    if not value or value == '.':
        return ''
    # Remove dot-only patterns
    cleaned = re.sub(r'^[.&]+$', '', value)
    cleaned = re.sub(r'^\.+$', '', cleaned)
    return cleaned.strip()


def get_csq_fields(vcf_path):
    """Extract CSQ field names from VCF header"""
    cmd = f"bcftools view -h '{vcf_path}' 2>/dev/null | grep '##INFO=<ID=CSQ'"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.stdout:
        match = re.search(r'Format: ([^"]+)', result.stdout)
        if match:
            return match.group(1).split('|')
    return []


def get_sample_names(vcf_path):
    """Get sample names from VCF"""
    cmd = f"bcftools query -l '{vcf_path}' 2>/dev/null"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return result.stdout.strip().split('\n') if result.stdout.strip() else []


def extract_slivar_data(vcf_path, csq_fields, samples):
    """Extract Slivar VCF data using bcftools"""

    # Build query format
    fmt = '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%INFO/CSQ'
    if samples:
        fmt += '\\t[%GT\\t%DP\\t%GQ\\t%AD]'
    fmt += '\\n'

    cmd = f"bcftools query -f '{fmt}' '{vcf_path}' 2>/dev/null"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)

    if not result.stdout.strip():
        return []

    field_idx = {field: i for i, field in enumerate(csq_fields)}
    rows = []

    for line in result.stdout.strip().split('\n'):
        if not line:
            continue

        parts = line.split('\t')
        if len(parts) < 8:
            continue

        chrom, pos, vid, ref, alt, qual, filt, csq_str = parts[:8]

        # Base record
        record = {
            'CHROM': chrom,
            'POS': pos,
            'ID': vid if vid != '.' else '',
            'REF': ref,
            'ALT': alt,
            'QUAL': qual,
            'FILTER': filt,
        }

        # Parse CSQ - choose MANE/canonical transcript
        if csq_str and csq_str != '.':
            transcripts = csq_str.split(',')
            chosen = transcripts[0]

            # Priority: MANE_SELECT > MANE_PLUS_CLINICAL > CANONICAL
            mane_select_idx = field_idx.get('MANE_SELECT')
            mane_plus_idx = field_idx.get('MANE_PLUS_CLINICAL')
            mane_idx = field_idx.get('MANE')
            canonical_idx = field_idx.get('CANONICAL')

            # Find MANE_SELECT
            if mane_select_idx is not None:
                for t in transcripts:
                    t_parts = t.split('|')
                    if mane_select_idx < len(t_parts) and t_parts[mane_select_idx]:
                        chosen = t
                        break

            # Fallback to MANE
            if chosen == transcripts[0] and mane_idx is not None:
                for t in transcripts:
                    t_parts = t.split('|')
                    if mane_idx < len(t_parts) and t_parts[mane_idx]:
                        chosen = t
                        break

            # Fallback to CANONICAL
            if chosen == transcripts[0] and canonical_idx is not None:
                for t in transcripts:
                    t_parts = t.split('|')
                    if canonical_idx < len(t_parts) and t_parts[canonical_idx] == 'YES':
                        chosen = t
                        break

            # Extract all CSQ fields
            csq_parts = chosen.split('|')
            for field, idx in field_idx.items():
                if idx < len(csq_parts):
                    record[field] = clean_value(csq_parts[idx])

        # Add Gene alias for SYMBOL
        if 'SYMBOL' in record and not record.get('Gene'):
            record['Gene'] = record['SYMBOL']

        # Sample data
        if len(parts) > 8 and samples:
            sample_data = parts[8:]
            for i, sample in enumerate(samples):
                base_idx = i * 4
                if base_idx + 3 < len(sample_data):
                    gt = sample_data[base_idx] if sample_data[base_idx] != '.' else ''
                    dp = sample_data[base_idx + 1] if sample_data[base_idx + 1] != '.' else ''
                    gq = sample_data[base_idx + 2] if sample_data[base_idx + 2] != '.' else ''
                    ad = sample_data[base_idx + 3] if sample_data[base_idx + 3] != '.' else ''

                    record[f'{sample}_GT'] = gt
                    record[f'{sample}_DP'] = dp
                    record[f'{sample}_GQ'] = gq
                    record[f'{sample}_AD'] = ad

                    # Calculate AB and VAF
                    ab, vaf = '', ''
                    if ad and ',' in ad:
                        try:
                            ad_values = [int(x) for x in ad.split(',')]
                            if len(ad_values) >= 2:
                                ref_reads, alt_reads = ad_values[0], ad_values[1]
                                total_reads = ref_reads + alt_reads
                                if total_reads > 0:
                                    ab = f'{alt_reads / total_reads:.3f}'
                                    vaf = f'{alt_reads / total_reads * 100:.1f}%'
                        except (ValueError, IndexError):
                            pass
                    record[f'{sample}_AB'] = ab
                    record[f'{sample}_VAF'] = vaf

        rows.append(record)

    return rows


def get_column_tier(col_name, sample_names):
    """Determine which tier a column belongs to"""
    if col_name in TIER1_COLS:
        return 1
    if col_name in TIER2_COLS:
        return 2
    for sample in sample_names:
        for suffix in TIER3_SUFFIXES:
            if col_name == f'{sample}{suffix}':
                return 3
    if col_name in TIER4_COLS:
        return 4
    if col_name in TIER5_COLS:
        return 5
    if col_name in TIER6_COLS:
        return 6
    if col_name in TIER7_COLS:
        return 7
    if col_name in TIER8_COLS:
        return 8
    if col_name in TIER9_COLS:
        return 9
    return 9  # Default


def order_columns_by_tier(records, sample_names):
    """Order columns by tier"""
    if not records:
        return [], {}

    all_cols = set()
    for record in records:
        all_cols.update(record.keys())

    ordered = []
    col_tiers = {}

    # Tier 1
    for col in TIER1_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 1
            all_cols.discard(col)

    # Tier 2
    for col in TIER2_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 2
            all_cols.discard(col)

    # Tier 3 - Sample columns
    for sample in sample_names:
        for suffix in TIER3_SUFFIXES:
            col = f'{sample}{suffix}'
            if col in all_cols:
                ordered.append(col)
                col_tiers[col] = 3
                all_cols.discard(col)

    # Tier 4
    for col in TIER4_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 4
            all_cols.discard(col)

    # Tier 5
    for col in TIER5_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 5
            all_cols.discard(col)

    # Tier 6
    for col in TIER6_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 6
            all_cols.discard(col)

    # Tier 7
    for col in TIER7_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 7
            all_cols.discard(col)

    # Tier 8
    for col in TIER8_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 8
            all_cols.discard(col)

    # Tier 9 + remaining
    for col in TIER9_COLS:
        if col in all_cols:
            ordered.append(col)
            col_tiers[col] = 9
            all_cols.discard(col)

    # Remaining columns (Tier 9)
    for col in sorted(all_cols):
        ordered.append(col)
        col_tiers[col] = 9

    return ordered, col_tiers


def check_pathogenicity(record):
    """Check pathogenicity flags for row highlighting"""
    # P/LP check - look at clinvar_clnsig first, then CLIN_SIG
    clinvar_val = str(record.get('clinvar_clnsig', '') or record.get('CLIN_SIG', '')).lower()
    is_plp = ('pathogenic' in clinvar_val or 'likely_pathogenic' in clinvar_val) and 'conflicting' not in clinvar_val

    # HGMD DM check
    hgmd_class = str(record.get('HGMD_CLASS', '') or record.get('HGMD', '')).upper()
    is_hgmd_dm = hgmd_class == 'DM'

    # AlphaMissense check
    am_score = 0
    am_val = record.get('AlphaMissense_score', '')
    try:
        if am_val:
            first_val = am_val.split(';')[0].strip() if ';' in am_val else am_val
            am_score = float(first_val) if first_val else 0
    except (ValueError, TypeError):
        pass
    is_am_high = am_score > 0.9

    # SpliceAI check
    splice_max = 0
    for splice_col in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                       'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
        try:
            val = record.get(splice_col, '')
            if val:
                splice_max = max(splice_max, float(val))
        except (ValueError, TypeError):
            pass
    is_splice_high = splice_max > 0.8

    return is_plp, is_hgmd_dm, is_am_high, is_splice_high


def write_excel(rows, output_path, columns, col_tiers, sample_names):
    """Write to Excel with tier-based styling"""
    if not rows:
        print("Warning: No variants to write")
        return

    os.makedirs(os.path.dirname(output_path) or '.', exist_ok=True)

    # Create DataFrame
    df = pd.DataFrame(rows)
    df = df.reindex(columns=columns)

    with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
        df.to_excel(writer, index=False, sheet_name='Variants')

        if HAS_OPENPYXL:
            ws = writer.sheets['Variants']

            # Header styling with tier colors
            for col_idx, col_name in enumerate(columns, 1):
                cell = ws.cell(row=1, column=col_idx)
                tier = col_tiers.get(col_name, 9)
                color = TIER_COLORS.get(tier, TIER_COLORS[9])
                cell.fill = PatternFill(start_color=color, end_color=color, fill_type="solid")
                cell.font = Font(color="FFFFFF", bold=True)
                cell.alignment = Alignment(horizontal='center')

            # Row highlighting based on pathogenicity
            stats = {'plp': 0, 'hgmd': 0, 'am': 0, 'splice': 0}

            for row_idx, record in enumerate(rows, 2):
                is_plp, is_hgmd_dm, is_am_high, is_splice_high = check_pathogenicity(record)

                if is_plp:
                    stats['plp'] += 1
                if is_hgmd_dm:
                    stats['hgmd'] += 1
                if is_am_high:
                    stats['am'] += 1
                if is_splice_high:
                    stats['splice'] += 1

                fill = None
                if is_plp:
                    fill = PatternFill(start_color=ROW_COLORS['plp'], fill_type="solid")
                elif is_hgmd_dm:
                    fill = PatternFill(start_color=ROW_COLORS['hgmd'], fill_type="solid")
                elif is_am_high:
                    fill = PatternFill(start_color=ROW_COLORS['am'], fill_type="solid")
                elif is_splice_high:
                    fill = PatternFill(start_color=ROW_COLORS['splice'], fill_type="solid")

                if fill:
                    for col_idx in range(1, len(columns) + 1):
                        ws.cell(row=row_idx, column=col_idx).fill = fill

            # Adjust column widths
            for col_idx, col_name in enumerate(columns, 1):
                max_length = len(str(col_name))
                for row in ws.iter_rows(min_row=2, max_row=min(ws.max_row, 100),
                                         min_col=col_idx, max_col=col_idx):
                    for cell in row:
                        if cell.value:
                            max_length = max(max_length, min(len(str(cell.value)), 50))
                adjusted_width = min(max_length + 2, 50)
                ws.column_dimensions[get_column_letter(col_idx)].width = adjusted_width

            ws.freeze_panes = 'A2'
            ws.auto_filter.ref = ws.dimensions

    # Print statistics
    tier_counts = {}
    for col, tier in col_tiers.items():
        tier_counts[tier] = tier_counts.get(tier, 0) + 1

    tier_names = {
        1: "Basic Info", 2: "Clinical", 3: "Sample",
        4: "Pathogenicity", 5: "Splicing", 6: "Frequency",
        7: "Constraint", 8: "Disease", 9: "Additional"
    }

    print(f"Saved: {output_path}")
    print(f"  Total variants: {len(rows)}")
    print(f"  Total columns: {len(columns)}")
    print("  Tier distribution:")
    for tier in sorted(tier_counts.keys()):
        print(f"    Tier {tier} ({tier_names.get(tier, 'Other')}): {tier_counts[tier]} cols")
    print("  Pathogenicity highlights:")
    print(f"    P/LP (red row): {stats['plp']}")
    print(f"    HGMD DM (pink row): {stats['hgmd']}")
    print(f"    AlphaMissense>0.9 (orange row): {stats['am']}")
    print(f"    SpliceAI>0.8 (yellow row): {stats['splice']}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python slivar_to_excel_fast.py <input.vcf.gz> [output.xlsx]")
        sys.exit(1)

    vcf_path = sys.argv[1]
    if not Path(vcf_path).exists():
        print(f"Error: VCF not found: {vcf_path}", file=sys.stderr)
        sys.exit(1)

    output_path = sys.argv[2] if len(sys.argv) >= 3 else vcf_path.replace('.vcf.gz', '.xlsx').replace('.vcf', '.xlsx')

    print(f"Parsing: {vcf_path}")
    csq_fields = get_csq_fields(vcf_path)
    samples = get_sample_names(vcf_path)

    print(f"  CSQ fields: {len(csq_fields)}")
    print(f"  Samples: {samples}")

    rows = extract_slivar_data(vcf_path, csq_fields, samples)

    if not rows:
        print("Warning: No variants found")
        return

    print(f"  Extracted {len(rows)} variants")

    columns, col_tiers = order_columns_by_tier(rows, samples)
    write_excel(rows, output_path, columns, col_tiers, samples)


if __name__ == '__main__':
    main()
