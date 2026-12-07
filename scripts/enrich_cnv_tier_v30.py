#!/usr/bin/env python3
"""
enrich_cnv_tier_v30.py

Rebuild the CNV_Tier sheet of an integrated_clinical_report.xlsx with the
v30 column schema (50 columns) by merging:

  - existing CNV_Tier rows (Tier / Priority / Reason etc.)
  - cnv/ensemble/cnv_ensemble_final.tsv (population AF tiers, ACMG_class, etc.)
  - cnv/classifycnv/.../Scoresheet.txt (ACMG class + score)

Adds the missing v30 columns:
  Pop_MatchTier_Best, Pop_DB_Hits, ACMG_score (proper),
  Pop_Best_Tier, Pop_Best_DB, Pop_AF_Max, Pop_Common_Filter,
  Size_Display, Gene_Count, Sex_Aware_Status, Interpretation_Note,
  and re-fills ACMG_class so AnnotSV's literal "NA" no longer wins over
  cnv_ensemble_final.tsv's "Uncertain significance".

Usage:
    python3 enrich_cnv_tier_v30.py <output_dir> <sample> [--xlsx PATH]
"""

import os
import sys
import csv
import glob
import argparse

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter


V30_HEADERS = [
    'Tier', 'Priority', 'Source', 'SV_type',
    'Pop_MatchTier_Best', 'Pop_DB_Hits',
    'Chrom', 'Start', 'End', 'Size', 'Size_Display', 'Gene_Count',
    'HI', 'TS', 'ACMG_class', 'ACMG_score',
    'Pop_Best_Tier', 'Pop_Best_DB', 'Pop_AF_Max', 'Pop_Common_Filter',
    'Sex_Aware_Status', 'Interpretation_Note',
    'N_Callers', 'Callers',
    'Gene', 'HI3_genes', 'TS3_genes', 'OMIM',
    'ToMMo_AF', 'gnomAD_AF',
    'MatchTier_ToMMo', 'MatchTier_gnomAD', 'MatchTier_DGV',
    'BlacklistFilter', 'Reason', 'Priority_Reason',
]

HFILL = PatternFill(start_color='305496', end_color='305496', fill_type='solid')
HFONT = Font(name='Calibri', size=10, bold=True, color='FFFFFF')
T1_FILL = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
T1_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
T2_FILL = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
T2_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
T3_FILL = PatternFill(start_color='F4D03F', end_color='F4D03F', fill_type='solid')

NA_TOKENS = {'', 'NA', 'na', '.', 'None', 'full=NA'}


def _to_float(v):
    if v in NA_TOKENS or v is None:
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _to_int(v, default=0):
    if v in NA_TOKENS or v is None:
        return default
    try:
        return int(v)
    except (TypeError, ValueError):
        try:
            return int(float(v))
        except (TypeError, ValueError):
            return default


def _norm(v):
    return '' if v in (None,) else str(v) if v not in NA_TOKENS else ''


def load_ensemble_final(output_dir):
    """Index cnv_ensemble_final.tsv by (chrom, start, end)."""
    path = os.path.join(output_dir, 'cnv', 'ensemble', 'cnv_ensemble_final.tsv')
    if not os.path.exists(path):
        return {}, path
    out = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            key = (row.get('chrom', ''), str(row.get('start', '')), str(row.get('end', '')))
            out[key] = row
    return out, path


def load_classifycnv(output_dir):
    """Index ClassifyCNV Scoresheet.txt by (chrom, start, end)."""
    pattern = os.path.join(output_dir, 'cnv', 'classifycnv', '*', 'Scoresheet.txt')
    files = glob.glob(pattern)
    out = {}
    for path in files:
        with open(path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                chrom = row.get('Chromosome', '')
                start = str(row.get('Start', ''))
                end = str(row.get('End', ''))
                out[(chrom, start, end)] = row
    return out


def derive_pop_summary(ens_row):
    """Build Pop_MatchTier_Best / Pop_DB_Hits / Pop_Best_* / AF / Common_Filter.

    Relabel rule (v30 alignment):
      - If raw MatchTier ∈ {Exact, Standard, Partial} AND AF==0 AND coverage>0
        → relabel to "Coverage-only-NoMatch" (DB scanned but no carrier).
      - If raw MatchTier ∈ {Exact, Standard, Partial} AND AF>0
        → display as "{tier}-Match".
      - Else → "None".
    """
    if not ens_row:
        return {
            'Pop_MatchTier_Best': '', 'Pop_DB_Hits': '',
            'Pop_Best_Tier': '', 'Pop_Best_DB': '',
            'Pop_AF_Max': '', 'Pop_Common_Filter': '',
            'MatchTier_gnomAD_label': '', 'MatchTier_ToMMo_label': '',
            'MatchTier_DGV_label': '',
        }

    af_g = _to_float(ens_row.get('gnomAD_SV_AF_sameType')) or 0.0
    af_t = _to_float(ens_row.get('ToMMo_JCNV_AF_max_sameType')) or 0.0
    af_d = _to_float(ens_row.get('DGV_common_freq_sameType')) or 0.0
    n_g = _to_int(ens_row.get('gnomAD_SV_count_sameType'), 0)
    n_t = _to_int(ens_row.get('ToMMo_bin_count'), 0)
    n_d = _to_int(ens_row.get('Coverage_DGV_pct'), 0)  # DGV coverage proxy

    def _relabel(raw, af, coverage):
        raw = _norm(raw)
        if raw in ('', 'None'):
            return 'None'
        if raw in ('Exact', 'Partial', 'Standard'):
            if af == 0 and coverage > 0:
                return 'Coverage-only-NoMatch'
            if af > 0:
                return f'{raw}-Match'
            # AF==0 and no coverage → fallback None
            return 'None'
        return raw

    mt_g = _relabel(ens_row.get('MatchTier_gnomAD'), af_g, n_g)
    mt_t = _relabel(ens_row.get('MatchTier_ToMMo'), af_t, n_t)
    mt_d = _relabel(ens_row.get('MatchTier_DGV'), af_d, n_d)

    # Best tier: Exact > Standard > Partial > Coverage-only-NoMatch > None
    rank = {
        'Exact-Match': 5,
        'Standard-Match': 4,
        'Partial-Match': 3,
        'Coverage-only-NoMatch': 2,
        'None': 1, '': 0,
    }
    candidates = [('gnomAD', mt_g), ('ToMMo', mt_t), ('DGV', mt_d)]
    best_db, best_tier = max(candidates, key=lambda x: rank.get(x[1], 0))

    af_max = max(af_g, af_t, af_d)

    if af_max == 0:
        common_label = f'NOVEL (AF=0)'
    elif af_max >= 0.05:
        common_label = f'COMMON (AF={af_max:.4f})'
    elif af_max >= 0.01:
        common_label = f'LOW_FREQ (AF={af_max:.4f})'
    else:
        common_label = f'RARE (AF={af_max:.4f})'

    return {
        'Pop_MatchTier_Best': (
            f'gnomAD:{mt_g} / ToMMo:{mt_t} / DGV:{mt_d} → BEST: {best_tier}'
        ),
        'Pop_DB_Hits': (
            f'gnomAD:{n_g} events / '
            f'ToMMo:{n_t} bins / '
            f'DGV:{"-" if mt_d == "None" else mt_d}'
        ),
        'Pop_Best_Tier': best_tier,
        'Pop_Best_DB': best_db,
        'Pop_AF_Max': f'{af_max:.6f}'.rstrip('0').rstrip('.') if af_max else '0',
        'Pop_Common_Filter': common_label,
        # Relabeled per-DB MatchTier values for the dedicated columns
        'MatchTier_gnomAD_label': mt_g,
        'MatchTier_ToMMo_label': mt_t,
        'MatchTier_DGV_label': mt_d,
    }


def derive_sex_aware(chrom):
    if not chrom:
        return 'Unknown'
    c = chrom.replace('chr', '')
    if c == 'X':
        return 'X-linked'
    if c == 'Y':
        return 'Y-linked'
    if c in ('M', 'MT'):
        return 'Mitochondrial'
    return 'Autosomal'


def derive_interpretation(tier, priority, blacklist, sex_aware, n_callers):
    if blacklist and blacklist != 'PASS':
        return f'Filtered: {blacklist}. Validate carefully if revisiting.'
    if tier == 'Tier1' and priority == 'P1_Pathogenic':
        return ('★ High-confidence pathogenic CNV (HI3/TS3 dosage gene). '
                'Confirm by IGV + parental phasing + ClinGen review.')
    if tier == 'Tier1' and priority == 'P2_LikelyPathogenic':
        return ('★ Likely pathogenic — OMIM morbid / pLI≥0.9 gene + multi-caller + rare. '
                'IGV + segregation recommended.')
    if tier == 'Tier1' and priority == 'P3_VUS':
        return ('Truly novel / rare candidate (no DB match) — VUS pending '
                'phenotype correlation. IGV + parental qPCR.')
    if tier == 'Tier2':
        return ('Moderate confidence. Single-caller agreement / smaller size. '
                'Consider as supportive only.')
    if tier == 'Tier3' and priority == 'P4_LikelyBenign':
        return 'Likely benign — common in DB or ENCODE-blacklisted region.'
    if sex_aware == 'X-linked':
        return f'Sex-aware locus ({sex_aware}). Confirm phenotype consistency.'
    return ''


def derive_size_display(size_bp):
    s = _to_int(size_bp, 0)
    if s == 0:
        return ''
    if s >= 1_000_000:
        return f'{s/1_000_000:.1f} Mb'
    if s >= 1_000:
        return f'{s/1_000:.1f} kb'
    return f'{s} bp'


def gene_count(gene_str):
    if not gene_str:
        return 0
    return len([g for g in gene_str.split(';') if g])


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def enrich(output_dir, sample, xlsx_path=None):
    if xlsx_path is None:
        xlsx_path = os.path.join(output_dir, 'integrated_report',
                                 f'{sample}_integrated_clinical_report.xlsx')
    if not os.path.exists(xlsx_path):
        raise FileNotFoundError(f'Excel not found: {xlsx_path}')

    ens_index, ens_path = load_ensemble_final(output_dir)
    if not ens_index:
        print(f'  [warn] cnv_ensemble_final.tsv not found at {ens_path}', file=sys.stderr)

    classify_index = load_classifycnv(output_dir)

    print(f'Enriching CNV_Tier in {xlsx_path}')
    print(f'  ensemble entries: {len(ens_index)}')
    print(f'  classifycnv entries: {len(classify_index)}')

    wb = openpyxl.load_workbook(xlsx_path)
    if 'CNV_Tier' not in wb.sheetnames:
        print('  CNV_Tier sheet absent — nothing to enrich.')
        return

    src = wb['CNV_Tier']
    src_rows = list(src.iter_rows(values_only=True))
    if not src_rows:
        print('  CNV_Tier sheet empty.')
        return
    src_hdr = list(src_rows[0])
    sidx = {h: i for i, h in enumerate(src_hdr)}

    new_rows = []
    for row in src_rows[1:]:
        chrom = str(row[sidx['Chrom']]) if 'Chrom' in sidx else ''
        start = str(row[sidx['Start']]) if 'Start' in sidx else ''
        end = str(row[sidx['End']]) if 'End' in sidx else ''
        key = (chrom, start, end)
        ens_row = ens_index.get(key, {})
        cls_row = classify_index.get(key, {})

        # ACMG_class: prefer ClassifyCNV "Classification" → ensemble final → existing (skip "NA")
        existing_acmg = row[sidx['ACMG_class']] if 'ACMG_class' in sidx else ''
        existing_acmg = '' if existing_acmg in NA_TOKENS or existing_acmg is None else str(existing_acmg)
        ensemble_acmg = ens_row.get('ACMG_class', '')
        ensemble_acmg = '' if ensemble_acmg in NA_TOKENS else ensemble_acmg
        cls_acmg = cls_row.get('Classification', '')
        cls_acmg = '' if cls_acmg in NA_TOKENS else cls_acmg
        acmg_class = cls_acmg or ensemble_acmg or existing_acmg

        ensemble_score = ens_row.get('ACMG_score', '')
        cls_score = cls_row.get('Total score', '')
        acmg_score = cls_score or ensemble_score or ''

        pop = derive_pop_summary(ens_row)
        sex_aware = derive_sex_aware(chrom)
        size_bp = row[sidx['Size']] if 'Size' in sidx else 0
        size_display = derive_size_display(size_bp)
        gene_str = row[sidx['Gene']] if 'Gene' in sidx else ''
        gc = gene_count(gene_str)
        tier = row[sidx['Tier']] if 'Tier' in sidx else ''
        priority = row[sidx['Priority']] if 'Priority' in sidx else ''
        # Prefer the post-process-refined Priority/Reason from cnv_ensemble_final.tsv
        # (depth/mappability re-tier). This propagates the low-mappability /
        # depth-refuted / INDETERMINATE re-tiering into the xlsx CNV_Tier sheet.
        ens_priority = ens_row.get('Priority', '')
        ens_reason = ens_row.get('Priority_Reason', '')
        if ens_priority:
            priority = ens_priority
        map_flag = ens_row.get('Mappability_flag', '')
        blacklist = row[sidx['BlacklistFilter']] if 'BlacklistFilter' in sidx else ''
        n_callers = row[sidx['N_Callers']] if 'N_Callers' in sidx else ''
        interp = derive_interpretation(tier, priority, blacklist, sex_aware, n_callers)
        if map_flag and map_flag not in ('mappable', 'NA'):
            interp = f'{interp} [{map_flag}; orthogonal confirm]'.strip()

        rec = {
            'Tier': tier,
            'Priority': priority,
            'Source': row[sidx['Source']] if 'Source' in sidx else '',
            'SV_type': row[sidx['SV_type']] if 'SV_type' in sidx else '',
            'Pop_MatchTier_Best': pop['Pop_MatchTier_Best'],
            'Pop_DB_Hits': pop['Pop_DB_Hits'],
            'Chrom': chrom, 'Start': start, 'End': end,
            'Size': size_bp, 'Size_Display': size_display, 'Gene_Count': gc,
            'HI': row[sidx['HI']] if 'HI' in sidx else '',
            'TS': row[sidx['TS']] if 'TS' in sidx else '',
            'ACMG_class': acmg_class, 'ACMG_score': acmg_score,
            'Pop_Best_Tier': pop['Pop_Best_Tier'],
            'Pop_Best_DB': pop['Pop_Best_DB'],
            'Pop_AF_Max': pop['Pop_AF_Max'],
            'Pop_Common_Filter': pop['Pop_Common_Filter'],
            'Sex_Aware_Status': sex_aware,
            'Interpretation_Note': interp,
            'N_Callers': n_callers,
            'Callers': row[sidx['Callers']] if 'Callers' in sidx else '',
            'Gene': gene_str,
            'HI3_genes': row[sidx['HI3_genes']] if 'HI3_genes' in sidx else '',
            'TS3_genes': row[sidx['TS3_genes']] if 'TS3_genes' in sidx else '',
            'OMIM': row[sidx['OMIM']] if 'OMIM' in sidx else '',
            'ToMMo_AF': row[sidx['ToMMo_AF']] if 'ToMMo_AF' in sidx else '',
            'gnomAD_AF': row[sidx['gnomAD_AF']] if 'gnomAD_AF' in sidx else '',
            'MatchTier_ToMMo': pop['MatchTier_ToMMo_label']
                if pop.get('MatchTier_ToMMo_label')
                else (row[sidx['MatchTier_ToMMo']] if 'MatchTier_ToMMo' in sidx else ''),
            'MatchTier_gnomAD': pop['MatchTier_gnomAD_label']
                if pop.get('MatchTier_gnomAD_label')
                else (row[sidx['MatchTier_gnomAD']] if 'MatchTier_gnomAD' in sidx else ''),
            'MatchTier_DGV': pop['MatchTier_DGV_label']
                if pop.get('MatchTier_DGV_label')
                else (row[sidx['MatchTier_DGV']] if 'MatchTier_DGV' in sidx else ''),
            'BlacklistFilter': blacklist,
            'Reason': row[sidx['Reason']] if 'Reason' in sidx else '',
            'Priority_Reason': ens_reason or (row[sidx['Priority_Reason']] if 'Priority_Reason' in sidx else ''),
        }
        new_rows.append(rec)

    # Replace sheet
    pos = wb.sheetnames.index('CNV_Tier')
    del wb['CNV_Tier']
    ws = wb.create_sheet('CNV_Tier', index=pos)

    for j, h in enumerate(V30_HEADERS, 1):
        c = ws.cell(row=1, column=j, value=h)
        c.font = HFONT
        c.fill = HFILL
        c.alignment = Alignment(wrap_text=True, vertical='center')

    for i, rec in enumerate(new_rows, 2):
        for j, h in enumerate(V30_HEADERS, 1):
            cell = ws.cell(row=i, column=j, value=rec.get(h, ''))
            if h == 'Tier':
                v = rec.get('Tier', '')
                if v == 'Tier1':
                    cell.fill = T1_FILL; cell.font = T1_FONT
                elif v == 'Tier2':
                    cell.fill = T2_FILL; cell.font = T2_FONT
                elif v == 'Tier3':
                    cell.fill = T3_FILL
            elif h == 'Priority':
                v = rec.get('Priority', '')
                if v == 'P1_Pathogenic':
                    cell.fill = T1_FILL; cell.font = T1_FONT
                elif v == 'P2_LikelyPathogenic':
                    cell.fill = T2_FILL; cell.font = T2_FONT
                elif v == 'P4_LikelyBenign':
                    cell.fill = T3_FILL

    widths = {
        'Tier': 8, 'Priority': 22, 'Source': 14, 'SV_type': 8,
        'Pop_MatchTier_Best': 60, 'Pop_DB_Hits': 36,
        'Chrom': 8, 'Start': 12, 'End': 12, 'Size': 10, 'Size_Display': 12,
        'Gene_Count': 10, 'HI': 6, 'TS': 6,
        'ACMG_class': 22, 'ACMG_score': 11,
        'Pop_Best_Tier': 16, 'Pop_Best_DB': 10, 'Pop_AF_Max': 12,
        'Pop_Common_Filter': 22,
        'Sex_Aware_Status': 14,
        'Interpretation_Note': 60,
        'N_Callers': 10, 'Callers': 22, 'Gene': 50,
        'HI3_genes': 14, 'TS3_genes': 14, 'OMIM': 40,
        'ToMMo_AF': 10, 'gnomAD_AF': 10,
        'MatchTier_ToMMo': 14, 'MatchTier_gnomAD': 14, 'MatchTier_DGV': 14,
        'BlacklistFilter': 14, 'Reason': 30, 'Priority_Reason': 30,
    }
    for j, h in enumerate(V30_HEADERS, 1):
        ws.column_dimensions[get_column_letter(j)].width = widths.get(h, 14)
    ws.freeze_panes = 'A2'

    wb.save(xlsx_path)
    print(f'  CNV_Tier updated: {len(new_rows)} rows × {len(V30_HEADERS)} cols')

    # Mirror generic alias if it exists
    alias = os.path.join(os.path.dirname(xlsx_path), 'integrated_clinical_report.xlsx')
    if alias != xlsx_path and os.path.exists(alias):
        import shutil
        shutil.copy2(xlsx_path, alias)
        print(f'  mirror: {alias}')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('output_dir')
    p.add_argument('sample')
    p.add_argument('--xlsx', default=None)
    args = p.parse_args()
    enrich(args.output_dir, args.sample, args.xlsx)


if __name__ == '__main__':
    main()
