#!/usr/bin/env python3
"""
Convert Slivar VCF output to Excel-friendly format (v3.0 - Tier-based)

v3.0 Changes:
- Tier-based column ordering with color-coded headers
- Same formatting as vcf_to_excel.py for consistency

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
  python slivar_to_excel.py input.vcf.gz output.xlsx
"""

import sys
import gzip
import re
from pathlib import Path

try:
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False

# Tier color definitions
TIER_COLORS = {
    1: PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid"),   # Blue - Basic
    2: PatternFill(start_color="C00000", end_color="C00000", fill_type="solid"),   # Red - Clinical
    3: PatternFill(start_color="548235", end_color="548235", fill_type="solid"),   # Green - Sample
    4: PatternFill(start_color="ED7D31", end_color="ED7D31", fill_type="solid"),   # Orange - Pathogenicity
    5: PatternFill(start_color="BF9000", end_color="BF9000", fill_type="solid"),   # Gold - Splicing
    6: PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),   # Purple - Frequency
    7: PatternFill(start_color="00B0F0", end_color="00B0F0", fill_type="solid"),   # Cyan - Constraint
    8: PatternFill(start_color="C55A11", end_color="C55A11", fill_type="solid"),   # Brown - Disease
    9: PatternFill(start_color="767171", end_color="767171", fill_type="solid"),   # Gray - Additional
}

# Row highlight colors for pathogenic variants
FILL_PLP = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")      # Light Red
FILL_HGMD = PatternFill(start_color="FFCCFF", end_color="FFCCFF", fill_type="solid")     # Light Pink
FILL_AM = PatternFill(start_color="FFE6CC", end_color="FFE6CC", fill_type="solid")       # Light Orange
FILL_SPLICE = PatternFill(start_color="FFFFCC", end_color="FFFFCC", fill_type="solid")   # Light Yellow
FONT_HEADER = Font(color="FFFFFF", bold=True)
THIN_BORDER = Border(
    left=Side(style='thin'),
    right=Side(style='thin'),
    top=Side(style='thin'),
    bottom=Side(style='thin')
)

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
    'CLIN_SIG',  # VEP default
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
    'gnomAD4.1_joint_SAS_AF',
    'AllofUs_ALL_AF', 'AllofUs_POPMAX_AF',
    'RegeneronME_ALL_AF', 'RegeneronME_EAS_AF',
    'AF', 'AC', 'AN', 'MAX_AF', 'MAX_AF_POPS',
]

# Tier 7: Constraint
TIER7_COLS = [
    'gnomAD_pLI', 'gnomAD_pRec', 'gnomAD_pNull',
    'gnomAD_lof.oe', 'gnomAD_mis.oe', 'gnomAD_LOEUF', 'gnomAD_MOEUF',
    'P(HI)', 'HIPred_score', 'HIPred', 'GHIS',
    'ClinGen_Haploinsufficiency_Score', 'ClinGen_Haploinsufficiency_Description',
    'P(rec)', 'Known_rec_info',
    'RVIS_EVS', 'RVIS_ExAC', 'RVIS_percentile_ExAC',
    'ExAC_pLI', 'ExAC_pRec', 'ExAC_pNull',
    'Essential_gene', 'Essential_gene_CRISPR', 'Essential_gene_CRISPR2',
    'GDI', 'GDI-Phred', 'LoFtool_score',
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
    'Pathway(Uniprot)', 'Pathway(KEGG)_id', 'Pathway(KEGG)_full',
]

# Tier 9: Additional
TIER9_COLS = [
    'GERP++_RS', 'phyloP100way_vertebrate', 'phyloP470way_mammalian',
    'phastCons100way_vertebrate', 'phastCons470way_mammalian',
    'Interpro_domain', 'Ancestral_allele',
    'PUBMED', 'SOMATIC', 'PHENO', 'SOURCE', 'DOMAINS',
]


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


def parse_csq_header(header_lines):
    """Parse VEP CSQ header to get field names"""
    for line in header_lines:
        if 'ID=CSQ' in line:
            match = re.search(r'Format: ([^"]+)', line)
            if match:
                return match.group(1).split('|')
    return []


def parse_csq(csq_str, csq_fields):
    """Parse CSQ annotation and return dict for MANE/canonical transcript"""
    result = {}
    if not csq_str or not csq_fields:
        return result

    transcripts = csq_str.split(',')

    mane_select_idx = None
    mane_plus_idx = None
    canonical_idx = None

    for i, field in enumerate(csq_fields):
        if field == 'MANE_SELECT':
            mane_select_idx = i
        elif field == 'MANE_PLUS_CLINICAL':
            mane_plus_idx = i
        elif field == 'CANONICAL':
            canonical_idx = i

    chosen = transcripts[0]

    if mane_select_idx is not None:
        for t in transcripts:
            parts = t.split('|')
            if len(parts) > mane_select_idx and parts[mane_select_idx]:
                chosen = t
                break

    if chosen == transcripts[0] and mane_plus_idx is not None:
        for t in transcripts:
            parts = t.split('|')
            if len(parts) > mane_plus_idx and parts[mane_plus_idx]:
                chosen = t
                break

    if chosen == transcripts[0] and canonical_idx is not None:
        for t in transcripts:
            parts = t.split('|')
            if len(parts) > canonical_idx and parts[canonical_idx] == 'YES':
                chosen = t
                break

    parts = chosen.split('|')
    for i, field in enumerate(csq_fields):
        if i < len(parts):
            result[field] = clean_dbnsfp_value(parts[i])
        else:
            result[field] = ''

    return result


def parse_vcf(vcf_path):
    """Parse Slivar VCF and extract variant information"""
    records = {}
    sample_names = []
    header_lines = []
    csq_fields = []

    opener = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'

    with opener(vcf_path, mode) as f:
        for line in f:
            line = line.strip()

            if line.startswith('##'):
                header_lines.append(line)
                continue

            if line.startswith('#CHROM'):
                parts = line[1:].split('\t')
                if len(parts) > 9:
                    sample_names = parts[9:]
                csq_fields = parse_csq_header(header_lines)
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
                                        ref_reads, alt_reads = ad_values[0], ad_values[1]
                                        total_reads = ref_reads + alt_reads
                                        if total_reads > 0:
                                            ab = f'{alt_reads / total_reads:.3f}'
                                            vaf = f'{alt_reads / total_reads * 100:.1f}%'
                                except (ValueError, IndexError):
                                    pass

                            existing[f'{sample_name}_GT'] = gt
                            existing[f'{sample_name}_DP'] = dp
                            existing[f'{sample_name}_GQ'] = gq
                            existing[f'{sample_name}_AD'] = ad
                            existing[f'{sample_name}_AB'] = ab
                            existing[f'{sample_name}_VAF'] = vaf
                continue

            info_dict = {}
            csq_str = ''
            for item in info.split(';'):
                if '=' in item:
                    key, val = item.split('=', 1)
                    if key == 'CSQ':
                        csq_str = val
                    else:
                        info_dict[key] = val
                else:
                    info_dict[item] = True

            record = {
                'CHROM': chrom,
                'POS': pos,
                'ID': vid if vid != '.' else '',
                'REF': ref,
                'ALT': alt,
                'QUAL': qual,
                'FILTER': filt,
            }

            for key in ['AF', 'AC', 'AN', 'HGMD', 'HGMD_CLASS', 'HGMD_PHEN', 'HGMD_RANKSCORE']:
                if key in info_dict:
                    record[key] = info_dict[key]

            if csq_str and csq_fields:
                csq_data = parse_csq(csq_str, csq_fields)
                record.update(csq_data)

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
                                ref_reads, alt_reads = ad_values[0], ad_values[1]
                                total_reads = ref_reads + alt_reads
                                if total_reads > 0:
                                    ab = f'{alt_reads / total_reads:.3f}'
                                    vaf = f'{alt_reads / total_reads * 100:.1f}%'
                        except (ValueError, IndexError):
                            pass

                    record[f'{sample_name}_GT'] = gt
                    record[f'{sample_name}_DP'] = dp
                    record[f'{sample_name}_GQ'] = gq
                    record[f'{sample_name}_AD'] = ad
                    record[f'{sample_name}_AB'] = ab
                    record[f'{sample_name}_VAF'] = vaf

            records[variant_key] = record

    return list(records.values()), sample_names, csq_fields


def get_column_tier(col_name, sample_names):
    """Determine which tier a column belongs to"""
    if col_name in TIER1_COLS:
        return 1
    if col_name in TIER2_COLS:
        return 2
    # Check if sample column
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
    return 9  # Default to tier 9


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


def write_tsv(records, output_path, columns):
    """Write records to TSV"""
    if not records:
        with open(output_path, 'w') as f:
            f.write("# No variants\n")
        return

    with open(output_path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for record in records:
            values = [str(record.get(h, '')) for h in columns]
            f.write('\t'.join(values) + '\n')

    print(f"Saved TSV: {output_path} ({len(records)} variants)")


def write_excel(records, output_path, columns, col_tiers, sample_names):
    """Write records to Excel with tier-based color coding"""
    if not HAS_OPENPYXL:
        print("Warning: openpyxl not installed, saving as TSV instead")
        write_tsv(records, str(output_path).replace('.xlsx', '.tsv'), columns)
        return

    if not records:
        print("Warning: No variants to write")
        return

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = 'Variants'

    # Write header with tier colors
    for col_idx, col_name in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        tier = col_tiers.get(col_name, 9)
        cell.fill = TIER_COLORS.get(tier, TIER_COLORS[9])
        cell.font = FONT_HEADER
        cell.alignment = Alignment(horizontal='center')
        cell.border = THIN_BORDER

    # Count for statistics
    stats = {'plp': 0, 'hgmd': 0, 'am': 0, 'splice': 0}

    # Write data with row highlighting
    for row_idx, record in enumerate(records, 2):
        # Check ClinVar - try clinvar_clnsig first, then CLIN_SIG
        clinvar_val = str(record.get('clinvar_clnsig', '') or record.get('CLIN_SIG', '')).lower()
        # Check HGMD - try HGMD_CLASS first, then HGMD
        hgmd_val = str(record.get('HGMD_CLASS', '') or record.get('HGMD', '')).upper()
        am_val = record.get('AlphaMissense_score', '')

        # Check SpliceAI scores
        splice_max = 0
        for splice_col in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                           'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
            try:
                val = record.get(splice_col, '')
                if val:
                    splice_max = max(splice_max, float(val))
            except:
                pass

        is_plp = ('pathogenic' in clinvar_val or 'likely_pathogenic' in clinvar_val) and 'conflicting' not in clinvar_val
        is_hgmd_dm = hgmd_val == 'DM'
        try:
            first_val = am_val.split(';')[0].strip() if ';' in am_val else am_val
            is_am_high = float(first_val) > 0.9 if first_val else False
        except:
            is_am_high = False
        is_splice_high = splice_max > 0.8

        if is_plp:
            stats['plp'] += 1
        if is_hgmd_dm:
            stats['hgmd'] += 1
        if is_am_high:
            stats['am'] += 1
        if is_splice_high:
            stats['splice'] += 1

        row_fill = None
        if is_plp:
            row_fill = FILL_PLP
        elif is_hgmd_dm:
            row_fill = FILL_HGMD
        elif is_am_high:
            row_fill = FILL_AM
        elif is_splice_high:
            row_fill = FILL_SPLICE

        for col_idx, col_name in enumerate(columns, 1):
            value = record.get(col_name, '')
            cell = ws.cell(row=row_idx, column=col_idx, value=value)
            cell.border = THIN_BORDER
            if row_fill:
                cell.fill = row_fill

    # Adjust column widths
    for col_idx, col_name in enumerate(columns, 1):
        max_length = len(str(col_name))
        for row in ws.iter_rows(min_row=2, max_row=min(ws.max_row, 100),
                                 min_col=col_idx, max_col=col_idx):
            for cell in row:
                if cell.value:
                    max_length = max(max_length, min(len(str(cell.value)), 50))
        adjusted_width = min(max_length + 2, 50)
        ws.column_dimensions[openpyxl.utils.get_column_letter(col_idx)].width = adjusted_width

    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = ws.dimensions

    wb.save(output_path)

    # Print tier distribution
    tier_counts = {}
    for col, tier in col_tiers.items():
        tier_counts[tier] = tier_counts.get(tier, 0) + 1

    print(f"Saved: {output_path}")
    print(f"  Output columns: {len(columns)}")
    print("  Tier distribution:")
    tier_names = {
        1: "Basic Info", 2: "Clinical", 3: "Sample",
        4: "Pathogenicity", 5: "Splicing", 6: "Frequency",
        7: "Constraint", 8: "Disease", 9: "Additional"
    }
    for tier in sorted(tier_counts.keys()):
        print(f"    Tier {tier} ({tier_names.get(tier, 'Other')}): {tier_counts[tier]} cols")
    print(f"  Total variants: {len(records)}")
    print(f"  P/LP (red row): {stats['plp']}")
    print(f"  HGMD DM (pink row): {stats['hgmd']}")
    print(f"  AlphaMissense>0.9 (orange row): {stats['am']}")
    print(f"  SpliceAI>0.8 (yellow row): {stats['splice']}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python slivar_to_excel.py <input.vcf.gz> [output.xlsx|output.tsv]")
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
    records, sample_names, csq_fields = parse_vcf(vcf_path)

    if not records:
        print("Warning: No variants found in VCF")
        if output_path.endswith('.xlsx') and HAS_OPENPYXL:
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.cell(row=1, column=1, value="No variants found")
            wb.save(output_path)
        return

    print(f"  Found {len(records)} variants")
    if csq_fields:
        print(f"  VEP CSQ fields: {len(csq_fields)}")

    columns, col_tiers = order_columns_by_tier(records, sample_names)

    if output_path.endswith('.xlsx'):
        write_excel(records, output_path, columns, col_tiers, sample_names)
    else:
        write_tsv(records, output_path, columns)


if __name__ == '__main__':
    main()
