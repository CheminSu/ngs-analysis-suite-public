#!/usr/bin/env python3
"""
Generate Integrated Clinical Report
Combines all NGS analysis results (SNV, SV, CNV, Repeat, Mosaic, mtDNA,
Exomiser, Inheritance) into a single Excel workbook and HTML dashboard.
"""

import sys
import os
import glob
import gzip
import json
import re
import shutil
import subprocess
from pathlib import Path
from datetime import datetime
from collections import OrderedDict

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


# ─── Color palette ──────────────────────────────────────────────────────────
HEADER_FILL = PatternFill(start_color="2C3E50", end_color="2C3E50", fill_type="solid")
HEADER_FONT = Font(name="Arial", size=11, bold=True, color="FFFFFF")
SECTION_FILL = PatternFill(start_color="3498DB", end_color="3498DB", fill_type="solid")
SECTION_FONT = Font(name="Arial", size=12, bold=True, color="FFFFFF")
ALERT_FILL = PatternFill(start_color="FADBD8", end_color="FADBD8", fill_type="solid")
GOOD_FILL = PatternFill(start_color="D5F5E3", end_color="D5F5E3", fill_type="solid")
LIGHT_GRAY = PatternFill(start_color="F2F3F4", end_color="F2F3F4", fill_type="solid")
THIN_BORDER = Border(
    left=Side(style="thin"), right=Side(style="thin"),
    top=Side(style="thin"), bottom=Side(style="thin")
)


def read_ped(ped_path):
    """Parse PED file into list of dicts"""
    members = []
    if not os.path.exists(ped_path):
        return members
    with open(ped_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                sex_map = {'1': 'Male', '2': 'Female', '0': 'Unknown'}
                aff_map = {'1': 'Unaffected', '2': 'Affected', '0': 'Unknown'}
                members.append({
                    'family': parts[0],
                    'individual': parts[1],
                    'father': parts[2],
                    'mother': parts[3],
                    'sex': sex_map.get(parts[4], parts[4]),
                    'affected': aff_map.get(parts[5], parts[5]),
                })
    return members


def count_vcf(path):
    """Count non-header lines in VCF"""
    if not path or not os.path.exists(path):
        return 0
    opener = gzip.open if path.endswith('.gz') else open
    mode = 'rt' if path.endswith('.gz') else 'r'
    count = 0
    try:
        with opener(path, mode) as f:
            for line in f:
                if not line.startswith('#'):
                    count += 1
    except Exception:
        pass
    return count


def parse_vcf_records(path, max_records=5000):
    """Parse VCF into list of dicts with basic fields"""
    records = []
    if not path or not os.path.exists(path):
        return records
    opener = gzip.open if path.endswith('.gz') else open
    mode = 'rt' if path.endswith('.gz') else 'r'
    header_cols = []
    samples = []
    csq_field_names = []  # VEP CSQ field names parsed from header
    try:
        with opener(path, mode) as f:
            for line in f:
                if line.startswith('##'):
                    # Parse CSQ Format from VEP header
                    if 'ID=CSQ' in line and 'Format:' in line:
                        fmt_str = line.split('Format: ')[-1].rstrip().rstrip('">').rstrip('"')
                        csq_field_names = fmt_str.split('|')
                    continue
                if line.startswith('#CHROM'):
                    header_cols = line.strip().split('\t')
                    samples = header_cols[9:] if len(header_cols) > 9 else []
                    continue
                if len(records) >= max_records:
                    break
                parts = line.strip().split('\t')
                if len(parts) < 8:
                    continue
                info = parts[7]
                rec = {
                    'CHROM': parts[0],
                    'POS': parts[1],
                    'ID': parts[2],
                    'REF': parts[3][:50],
                    'ALT': parts[4][:50],
                    'QUAL': parts[5],
                    'FILTER': parts[6],
                }
                # Extract key INFO fields
                for tag in ['CSQ', 'CLNSIG', 'SVTYPE', 'SVLEN', 'END', 'CIPOS', 'CIEND']:
                    val = _extract_info(info, tag)
                    if val:
                        rec[tag] = val
                # Extract gnomAD AF from INFO if present
                for _af_tag in ['gnomADe_AF', 'gnomAD_AF', 'gnomad_popmax_af']:
                    _gaf = _extract_info(info, _af_tag)
                    if _gaf:
                        rec['gnomAD_AF'] = _gaf
                        break
                # Extract gene from CSQ if present
                if 'CSQ' in rec:
                    # Select best transcript: MANE_SELECT > MANE_PLUS > CANONICAL, ranked by IMPACT
                    IMPACT_RANK = {'HIGH': 4, 'MODERATE': 3, 'LOW': 2, 'MODIFIER': 1}
                    all_transcripts = rec['CSQ'].split(',')
                    csq = all_transcripts[0]
                    if csq_field_names:
                        _mane_sel_idx = csq_field_names.index('MANE_SELECT') if 'MANE_SELECT' in csq_field_names else -1
                        _mane_plus_idx = csq_field_names.index('MANE_PLUS_CLINICAL') if 'MANE_PLUS_CLINICAL' in csq_field_names else -1
                        _canon_idx = csq_field_names.index('CANONICAL') if 'CANONICAL' in csq_field_names else -1
                        _impact_idx = csq_field_names.index('IMPACT') if 'IMPACT' in csq_field_names else -1

                        mane_sel_list = []
                        mane_plus_list = []
                        canon_list = []
                        best_any = None
                        best_any_rank = -1

                        for t in all_transcripts:
                            _tf = t.split('|')
                            _rank = IMPACT_RANK.get(_tf[_impact_idx], 0) if 0 <= _impact_idx < len(_tf) else 0
                            _has_mane_sel = (0 <= _mane_sel_idx < len(_tf) and _tf[_mane_sel_idx] and _tf[_mane_sel_idx] != '.')
                            _has_mane_plus = (0 <= _mane_plus_idx < len(_tf) and _tf[_mane_plus_idx] and _tf[_mane_plus_idx] != '.')
                            _is_canon = (0 <= _canon_idx < len(_tf) and _tf[_canon_idx] == 'YES')
                            if _has_mane_sel:
                                mane_sel_list.append((_rank, t))
                            if _has_mane_plus:
                                mane_plus_list.append((_rank, t))
                            if _is_canon:
                                canon_list.append((_rank, t))
                            if _rank > best_any_rank:
                                best_any_rank = _rank
                                best_any = t

                        chosen_t = None
                        for cands in [mane_sel_list, mane_plus_list, canon_list]:
                            if cands:
                                cands.sort(key=lambda x: x[0], reverse=True)
                                chosen_t = cands[0][1]
                                break
                        csq = chosen_t if chosen_t else (best_any if best_any else csq)

                    csq_fields = csq.split('|')
                    # Extract population AF from CSQ
                    if csq_field_names:
                        csq_map_af = dict(zip(csq_field_names, csq_fields))
                        # gnomAD AF (global)
                        if 'gnomAD_AF' not in rec:
                            for _csq_af_tag in ['gnomADe_AF', 'gnomAD_AF', 'gnomADg_AF']:
                                _gaf = csq_map_af.get(_csq_af_tag, '')
                                if _gaf and _gaf != '.' and _gaf != '':
                                    rec['gnomAD_AF'] = _gaf
                                    break
                        # gnomAD East Asian AF (Japanese proxy)
                        for _eas_tag in ['gnomADe_EAS_AF', 'gnomADg_EAS_AF', 'EAS_AF']:
                            _eas = csq_map_af.get(_eas_tag, '')
                            if _eas and _eas != '.' and _eas != '':
                                rec['gnomAD_EAS_AF'] = _eas
                                break
                        # Pathogenicity scores
                        _score_tags = [
                            ('REVEL_score', 'REVEL_score'),
                            ('CADD_phred', 'CADD_phred'),
                            ('CADD_PHRED', 'CADD_phred'),  # fallback name
                            ('AlphaMissense_score', 'AlphaMissense_score'),
                            ('AlphaMissense_pred', 'AlphaMissense_pred'),
                            ('SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AG'),
                            ('SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_AL'),
                            ('SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DG'),
                            ('SpliceAI_pred_DS_DL', 'SpliceAI_pred_DS_DL'),
                            ('popEVE_score', 'popEVE_score'),
                            ('popEVE_pred', 'popEVE_pred'),
                        ]
                        for csq_name, rec_name in _score_tags:
                            _sv = csq_map_af.get(csq_name, '')
                            if _sv and _sv != '.' and _sv != '':
                                # collapse &-separated values
                                if '&' in _sv:
                                    _nums = []
                                    _texts = []
                                    for _p in _sv.split('&'):
                                        if _p and _p != '.':
                                            _texts.append(_p)
                                            try:
                                                _nums.append(float(_p))
                                            except (ValueError, TypeError):
                                                pass
                                    if _nums:
                                        _sv = str(max(_nums))  # numeric: take max
                                    elif _texts:
                                        _sv = _texts[0]  # text (pred): first non-empty
                                    else:
                                        _sv = '.'
                                if rec_name not in rec and _sv != '.':
                                    rec[rec_name] = _sv
                        # Compute SpliceAI max delta score
                        _sai_vals = []
                        for _sk in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                                    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
                            try:
                                _sai_vals.append(float(rec.get(_sk, 0)))
                            except (ValueError, TypeError):
                                pass
                        if _sai_vals:
                            rec['SpliceAI_max'] = str(max(_sai_vals))
                        # Remove individual SpliceAI DS columns (keep only max)
                        for _sk in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                                    'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
                            rec.pop(_sk, None)
                        # HGMD classification
                        for _hgmd_tag in ['HGMD_CLASS', 'HGMD']:
                            _hv = csq_map_af.get(_hgmd_tag, '')
                            if _hv and _hv != '.' and _hv != '':
                                rec['HGMD_CLASS'] = _hv
                                break
                    if len(csq_fields) > 3:
                        rec['GENE'] = csq_fields[3]
                    if len(csq_fields) > 1:
                        rec['CONSEQUENCE'] = csq_fields[1]
                    # Extract Existing_variation from CSQ by field name
                    if csq_field_names:
                        _ev_idx = csq_field_names.index('Existing_variation') if 'Existing_variation' in csq_field_names else -1
                        if 0 <= _ev_idx < len(csq_fields) and csq_fields[_ev_idx] and csq_fields[_ev_idx] != '.':
                            rec['EXISTING'] = csq_fields[_ev_idx]
                    elif len(csq_fields) > 6:
                        rec['EXISTING'] = csq_fields[6]
                    # Always use positional ID format: chr_pos_ref_alt
                    rec['ID'] = f"{parts[0]}_{parts[1]}_{parts[3][:50]}_{parts[4][:50]}"
                    # Extract clinical annotation columns from CSQ
                    _clinical_csq_tags = [
                        'ClinVar_CLNSIG', 'ClinVar_CLNDN', 'ClinVar_CLNREVSTAT',
                        'GenCC_model_of_inheritance', 'clinvar_trait',
                        'MIM_disease', 'Orphanet_disorder', 'Orphanet_association_type',
                        'ClinVar_CLNDISDB',
                        'Orphanet_disorder_id', 'MIM_id', 'HGMD_PHEN',
                    ]
                    if csq_field_names:
                        csq_map = dict(zip(csq_field_names, csq_fields))
                        # HGVSc/HGVSp: VEP uses 'HGVSc'/'HGVSp', map to 'HGVS_c'/'HGVS_p'
                        for vep_name, rec_name in [('HGVSc', 'HGVS_c'), ('HGVSp', 'HGVS_p')]:
                            val = csq_map.get(vep_name, '')
                            if val and val != '.':
                                # Strip transcript prefix (e.g. ENST00000xxx.x:c.123A>G -> c.123A>G)
                                if ':' in val:
                                    val = val.split(':', 1)[1]
                                # Decode VEP URL encoding (%3D -> =, %3B -> ;, etc.)
                                if '%' in val:
                                    try:
                                        from urllib.parse import unquote
                                        val = unquote(val)
                                    except Exception:
                                        val = val.replace('%3D', '=').replace('%3B', ';').replace('%2C', ',')
                                rec[rec_name] = val
                            else:
                                rec.setdefault(rec_name, '')
                        for csq_tag in _clinical_csq_tags:
                            val = csq_map.get(csq_tag, '')
                            if val and val != '.':
                                # Strip quotes and URL-decode
                                val = val.strip('"')
                                if '%' in val:
                                    try:
                                        from urllib.parse import unquote
                                        val = unquote(val)
                                    except Exception:
                                        val = val.replace('%2C', ',').replace('%3D', '=')
                                rec[csq_tag] = val
                            else:
                                rec.setdefault(csq_tag, '')
                        # Populate CLNSIG from CSQ if not already set from INFO
                        if 'CLNSIG' not in rec or not rec['CLNSIG']:
                            rec['CLNSIG'] = rec.get('ClinVar_CLNSIG', '')
                        # Derive MOI from multiple sources
                        _moi_values = set()
                        gencc_val = rec.get('GenCC_model_of_inheritance', '')
                        if gencc_val:
                            for _gpart in gencc_val.split('&'):
                                _gl = _gpart.strip().lower().replace('_', ' ')
                                if 'dominant' in _gl:
                                    _moi_values.add('AD')
                                if 'recessive' in _gl:
                                    _moi_values.add('AR')
                                if 'x linked' in _gl or 'x-linked' in _gl:
                                    if 'recessive' in _gl:
                                        _moi_values.add('XLR')
                                    elif 'dominant' in _gl:
                                        _moi_values.add('XLD')
                                    else:
                                        _moi_values.add('XL')
                                if 'mitochondrial' in _gl:
                                    _moi_values.add('MT')
                        if not _moi_values:
                            _disdb = rec.get('ClinVar_CLNDISDB', '').lower()
                            if 'dominant' in _disdb:
                                _moi_values.add('AD')
                            if 'recessive' in _disdb:
                                _moi_values.add('AR')
                            if 'x-linked' in _disdb:
                                _moi_values.add('XL')
                        if not _moi_values:
                            _orphanet = rec.get('Orphanet_association_type', '').lower()
                            if 'dominant' in _orphanet:
                                _moi_values.add('AD')
                            if 'recessive' in _orphanet:
                                _moi_values.add('AR')
                        rec['MOI'] = '/'.join(sorted(_moi_values)) if _moi_values else ''
                    del rec['CSQ']  # Too long for Excel
                # Sample genotypes, DP, AB
                if len(parts) > 9:
                    fmt = parts[8].split(':')
                    _gt_idx = fmt.index('GT') if 'GT' in fmt else 0
                    _dp_idx = fmt.index('DP') if 'DP' in fmt else -1
                    _ad_idx = fmt.index('AD') if 'AD' in fmt else -1
                    for i, sample in enumerate(samples):
                        if i + 9 < len(parts):
                            gt_fields = parts[i + 9].split(':')
                            gt = gt_fields[_gt_idx] if _gt_idx < len(gt_fields) else '.'
                            rec[f'GT_{sample}'] = gt
                            # DP and AB from first variant carrier (non-ref GT)
                            if 'DP' not in rec and gt not in ('./.', '0/0', '0|0', '.'):
                                if 0 <= _dp_idx < len(gt_fields):
                                    dp_val = gt_fields[_dp_idx]
                                    if dp_val and dp_val != '.':
                                        rec['DP'] = dp_val
                                if 0 <= _ad_idx < len(gt_fields):
                                    ad_val = gt_fields[_ad_idx]
                                    if ad_val and ad_val != '.' and ',' in ad_val:
                                        try:
                                            ad_parts = [int(x) for x in ad_val.split(',')]
                                            if len(ad_parts) >= 2 and sum(ad_parts) > 0:
                                                rec['AB'] = f'{ad_parts[1] / sum(ad_parts):.3f}'
                                        except (ValueError, IndexError):
                                            pass
                records.append(rec)
    except Exception:
        pass
    return records


def parse_vcf_records_from_regions(vcf_path, regions, max_records=5000):
    """Parse VCF records for specific regions using bcftools view for speed.

    Args:
        vcf_path: path to tabix-indexed VCF
        regions: list of region strings (e.g., ['chr1:12345-12345', ...])
        max_records: safety limit
    Returns:
        list of dicts (same format as parse_vcf_records)
    """
    import subprocess, tempfile
    if not regions or not vcf_path or not os.path.exists(vcf_path):
        return []
    # Write regions to temp file for bcftools -R
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as tf:
        for r in regions:
            # Convert chr1:123-123 to tab-delimited BED-like for -R
            chrom_pos = r.replace('-', '\t').replace(':', '\t')
            tf.write(chrom_pos + '\n')
        regions_file = tf.name
    try:
        # Use bcftools view -R to extract only target regions, then parse
        proc = subprocess.run(
            ['bcftools', 'view', '-R', regions_file, vcf_path],
            capture_output=True, text=True, timeout=120
        )
        if proc.returncode != 0:
            return []
        # Parse the output like parse_vcf_records but from string
        lines = proc.stdout.split('\n')
        # Feed into parse_vcf_records logic via temp file
        with tempfile.NamedTemporaryFile(mode='w', suffix='.vcf', delete=False) as vf:
            for line in lines:
                vf.write(line + '\n')
            tmp_vcf = vf.name
        records = parse_vcf_records(tmp_vcf, max_records=max_records)
        os.unlink(tmp_vcf)
        return records
    except Exception:
        return []
    finally:
        try:
            os.unlink(regions_file)
        except Exception:
            pass


def annotate_tommo_af(records, tommo_vcf=None):
    """Annotate records with ToMMo 61KJPN AF + nhomalt via per-chrom VCFs.

    Args:
        records: list of dicts from parse_vcf_records
        tommo_vcf: ignored (kept for backward compatibility), uses 61K per-chrom VCFs
    Returns:
        records (modified in-place)
    """
    if not records:
        return records
    by_chrom = {}
    for rec in records:
        chrom = rec.get('CHROM', '')
        pos = rec.get('POS', '')
        if chrom and pos:
            c = chrom if chrom.startswith('chr') else f'chr{chrom}'
            by_chrom.setdefault(c, set()).add(f'{c}:{pos}')
    tommo_map = {}  # (chrom, pos, ref, alt) -> (AF, nhomalt)
    for chrom, region_set in by_chrom.items():
        vcf_path = _tommo61k_vcf_for_chrom(chrom)
        if not vcf_path:
            continue
        regions = list(region_set)
        for i in range(0, len(regions), 1000):
            batch = regions[i:i + 1000]
            try:
                result = subprocess.run(
                    ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%AF\t%nhomalt\n',
                     '-r', ','.join(batch), vcf_path],
                    capture_output=True, text=True, timeout=60)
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
            except Exception:
                pass
    for rec in records:
        chrom = rec.get('CHROM', '')
        c = chrom if chrom.startswith('chr') else f'chr{chrom}'
        key = (c, rec.get('POS', ''), rec.get('REF', ''), rec.get('ALT', ''))
        hit = tommo_map.get(key)
        if hit:
            rec['ToMMo_AF'] = hit[0]
            rec['ToMMo_nhomalt'] = hit[1]
        else:
            rec['ToMMo_AF'] = ''
            rec['ToMMo_nhomalt'] = ''
    return records


# ToMMo 61K per-chromosome VCF directory (has nhomalt field)
_TOMMO61K_DIR = '/data/extradrive21/NGS/reference/JMORP'
_TOMMO61K_PATTERN = 'tommo-61kjpn-20250616-GRCh38-snvindel-af-autosome-{chrom}.vcf.gz'


def _tommo61k_vcf_for_chrom(chrom):
    """Return ToMMo 61K VCF path for a given chromosome."""
    c = chrom if chrom.startswith('chr') else f'chr{chrom}'
    path = os.path.join(_TOMMO61K_DIR, _TOMMO61K_PATTERN.format(chrom=c))
    return path if os.path.exists(path) else None


def annotate_tommo_nhomalt(records, chrom_key='CHROM', pos_key='POS',
                           ref_key='REF', alt_key='ALT', out_key='ToMMo_nhomalt'):
    """Annotate records with ToMMo 61KJPN nhomalt (real data)."""
    if not records:
        return records
    by_chrom = {}
    for rec in records:
        chrom = rec.get(chrom_key, '')
        pos = rec.get(pos_key, '')
        if chrom and pos:
            c = chrom if chrom.startswith('chr') else f'chr{chrom}'
            by_chrom.setdefault(c, set()).add(f'{c}:{pos}')
    nhom_map = {}
    for chrom, region_set in by_chrom.items():
        vcf_path = _tommo61k_vcf_for_chrom(chrom)
        if not vcf_path:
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
        chrom = rec.get(chrom_key, '')
        c = chrom if chrom.startswith('chr') else f'chr{chrom}'
        key = (c, rec.get(pos_key, ''), rec.get(ref_key, ''), rec.get(alt_key, ''))
        rec[out_key] = nhom_map.get(key, '')
    return records




# Standard column order for clinical VCF sheets (DV/GATK consistent)
_STANDARD_COLUMNS = [
    'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
    'GENE', 'CONSEQUENCE', 'HGVS_c', 'HGVS_p',
    # GT_* columns are inserted here dynamically (after HGVS_p, before DP)
    'DP', 'AB',
    'ClinVar_CLNSIG', 'ClinVar_CLNDN', 'ClinVar_CLNREVSTAT',
    'HGMD_CLASS', 'HGMD_PHEN',
    'REVEL_score', 'AlphaMissense_score', 'AlphaMissense_pred',
    'CADD_phred', 'SpliceAI_max',
    'popEVE_score', 'popEVE_pred',
    'MOI', 'gnomAD_AF', 'gnomAD_EAS_AF', 'gnomAD4.1_joint_nhomalt',
    'ToMMo_AF',
    'EXISTING',
    'GenCC_model_of_inheritance',
    'MIM_disease', 'Orphanet_disorder',
    'IGV',
]

# Columns extracted for internal use but not displayed
_HIDDEN_COLUMNS = {
    'Orphanet_association_type', 'ClinVar_CLNDISDB',
    'clinvar_trait', 'CLNSIG', 'Orphanet_disorder_id', 'MIM_id', 'CSQ',
}


def write_records_ordered(ws, records, start_row=1, add_checkbox=False):
    """Write records with standardized column order (DV/GATK consistent).
    Uses _STANDARD_COLUMNS first, then any remaining columns (GT_* etc.).
    If add_checkbox=True, column A is a ✓ checkbox; data starts from column B.
    Adds hyperlinks for GENE (GeneReviews), MIM_disease (OMIM),
    Orphanet_disorder, and IGV (localhost)."""
    col_off = 1 if add_checkbox else 0
    if not records:
        ws.cell(row=start_row, column=1 + col_off, value="No data available")
        return start_row + 1
    # Build ordered header list: ALL standard columns always present
    headers = list(_STANDARD_COLUMNS)
    std_set = set(_STANDARD_COLUMNS)
    # Insert GT_* columns right before DP (after HGVS_p)
    gt_cols = []
    _gt_seen = set()
    for rec in records:
        for k in rec.keys():
            if k.startswith('GT_') and k not in _gt_seen:
                _gt_seen.add(k)
                gt_cols.append(k)
    if gt_cols:
        _dp_idx = headers.index('DP') if 'DP' in headers else len(headers)
        for i, gc in enumerate(gt_cols):
            headers.insert(_dp_idx + i, gc)
            std_set.add(gc)
    for rec in records:
        for k in rec.keys():
            if k not in std_set and k not in headers and k not in _HIDDEN_COLUMNS:
                headers.append(k)
    # Checkbox header
    if add_checkbox:
        cell = ws.cell(row=start_row, column=1, value="✓")
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.border = THIN_BORDER
        cell.alignment = Alignment(horizontal='center')
        ws.column_dimensions['A'].width = 4
    # Write data headers
    for col, h in enumerate(headers, 1 + col_off):
        ws.cell(row=start_row, column=col, value=h)
    style_header_row(ws, start_row, len(headers) + col_off)
    # Hyperlink font style: use HYPERLINK formula so LibreOffice respects cell font color
    _link_font = Font(color="FF000000", size=10)
    # Write data rows
    for i, rec in enumerate(records):
        row = start_row + 1 + i
        if add_checkbox:
            cell = ws.cell(row=row, column=1)
            cell.border = THIN_BORDER
            cell.alignment = Alignment(horizontal='center')
        for col, h in enumerate(headers, 1 + col_off):
            val = rec.get(h, '')
            if isinstance(val, dict):
                val = str(val)
            cell = ws.cell(row=row, column=col)
            # Hyperlink logic: use =HYPERLINK() formula for black text in LibreOffice
            if h == 'GENE' and val:
                _url = f"https://www.ncbi.nlm.nih.gov/books/NBK1116/?term={val}"
                cell.value = f'=HYPERLINK("{_url}","{val}")'
                cell.font = _link_font
            elif h == 'MIM_disease' and val:
                display_val = val.replace('&', '; ').replace('_', ' ').replace('"', "'")
                _mim_id = rec.get('MIM_id', '')
                if not _mim_id or _mim_id == '.':
                    _mim_match = re.search(r'\[MIM:(\d+)\]', val)
                    _mim_id = _mim_match.group(1) if _mim_match else ''
                if _mim_id and _mim_id != '.':
                    _first_mim = _mim_id.split('&')[0]
                    _url = f"https://omim.org/entry/{_first_mim}"
                    cell.value = f'=HYPERLINK("{_url}","{display_val}")'
                    cell.font = _link_font
                else:
                    cell.value = display_val
            elif h == 'Orphanet_disorder' and val:
                display_val = val.replace('&', '; ').replace('_', ' ').replace('"', "'")
                _orpha_id = rec.get('Orphanet_disorder_id', '')
                if _orpha_id and _orpha_id != '.':
                    _first_id = _orpha_id.split('&')[0]
                    if _first_id.isdigit():
                        _url = f"https://www.orpha.net/en/disease/detail/{_first_id}"
                        cell.value = f'=HYPERLINK("{_url}","{display_val}")'
                        cell.font = _link_font
                    else:
                        cell.value = display_val
                else:
                    cell.value = display_val
            elif h == 'IGV':
                chrom = rec.get('CHROM', '')
                pos = rec.get('POS', '')
                if chrom and pos:
                    _url = f"http://localhost:60151/goto?locus={chrom}:{pos}"
                    cell.value = f'=HYPERLINK("{_url}","{chrom}:{pos}")'
                    cell.font = _link_font
            else:
                cell.value = val
            cell.border = THIN_BORDER
            if i % 2 == 1:
                cell.fill = LIGHT_GRAY
    # Auto-width
    for col in range(1 + col_off, len(headers) + 1 + col_off):
        max_len = len(str(headers[col - 1 - col_off]))
        for row in range(start_row + 1, min(start_row + 20, start_row + len(records) + 1)):
            val = ws.cell(row=row, column=col).value
            if val:
                max_len = max(max_len, min(len(str(val)), 50))
        ws.column_dimensions[get_column_letter(col)].width = max_len + 3
    return start_row + len(records) + 1


def _extract_info(info_str, tag):
    """Extract a tag value from INFO field"""
    for field in info_str.split(';'):
        if field.startswith(f'{tag}='):
            return field[len(tag) + 1:]
    return None


def parse_exomiser_genes(tsv_path, top_n=50):
    """Parse Exomiser genes TSV"""
    genes = []
    if not os.path.exists(tsv_path):
        return genes
    with open(tsv_path) as f:
        header = f.readline().strip().split('\t')
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 7:
                continue
            genes.append({
                'Rank': parts[0],
                'Gene_MOI': parts[1],
                'Gene': parts[2],
                'Entrez_ID': parts[3],
                'MOI': parts[4],
                'P-value': parts[5],
                'Combined_Score': parts[6],
                'Pheno_Score': parts[7] if len(parts) > 7 else '',
                'Variant_Score': parts[8] if len(parts) > 8 else '',
            })
            if len(genes) >= top_n:
                break
    return genes


def _exo_pct_to_af(pct_str):
    """Exomiser の頻度フィールド（MAX_FREQ 等）はパーセント表記。
    分率(AF)に変換した文字列を返す（例: '0.04008' [%] → '4.008e-04'）。
    変換不能な値はそのまま返す。"""
    if pct_str in ('', '.', '-', None):
        return ''
    try:
        return f'{float(pct_str) / 100.0:.3e}'
    except (ValueError, TypeError):
        return pct_str


def parse_exomiser_variants(tsv_path, top_n=50):
    """Parse Exomiser variants TSV with full variant details"""
    variants = []
    if not tsv_path or not os.path.exists(tsv_path):
        return variants
    with open(tsv_path) as f:
        header_line = f.readline().strip()
        # Remove leading # if present
        if header_line.startswith('#'):
            header_line = header_line[1:]
        headers = header_line.split('\t')
        col_idx = {h: i for i, h in enumerate(headers)}
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 20:
                continue
            def _get(name, default=''):
                idx = col_idx.get(name)
                if idx is not None and idx < len(parts):
                    return parts[idx]
                return default
            variants.append({
                'Rank': _get('RANK'),
                'Gene': _get('GENE_SYMBOL'),
                'MOI': _get('MOI'),
                'Combined_Score': _get('EXOMISER_GENE_COMBINED_SCORE'),
                'Pheno_Score': _get('EXOMISER_GENE_PHENO_SCORE'),
                'Variant_Score': _get('EXOMISER_VARIANT_SCORE'),
                'Contributing': _get('CONTRIBUTING_VARIANT', '0'),
                'Contig': _get('CONTIG'),
                'Start': _get('START'),
                'Ref': _get('REF'),
                'Alt': _get('ALT'),
                'Genotype': _get('GENOTYPE'),
                'Functional_Class': _get('FUNCTIONAL_CLASS'),
                'HGVS': _get('HGVS'),
                'ACMG': _get('EXOMISER_ACMG_CLASSIFICATION'),
                'ACMG_Evidence': _get('EXOMISER_ACMG_EVIDENCE'),
                'Disease_ID': _get('EXOMISER_ACMG_DISEASE_ID'),
                'Disease_Name': _get('EXOMISER_ACMG_DISEASE_NAME'),
                'ClinVar': _get('CLINVAR_PRIMARY_INTERPRETATION'),
                # Exomiser MAX_FREQ はパーセント表記 → 分率(AF)に変換して保持
                'Max_Freq': _exo_pct_to_af(_get('MAX_FREQ')),
            })
            if len(variants) >= top_n:
                break
    return variants


def parse_acmg_sf_plp(tsv_path):
    """Parse ACMG SF report TSV and return list of P/LP variants."""
    plp = []
    if not tsv_path or not os.path.exists(tsv_path):
        return plp
    with open(tsv_path) as f:
        headers = None
        for line in f:
            if line.startswith('#'):
                continue
            if headers is None:
                headers = line.strip().split('\t')
                continue
            parts = line.strip().split('\t')
            rec = {}
            for i, h in enumerate(headers):
                rec[h] = parts[i] if i < len(parts) else ''
            clinsig = rec.get('CLINVAR', '').lower()
            if 'pathogenic' in clinsig and 'benign' not in clinsig and 'conflicting' not in clinsig and 'uncertain' not in clinsig:
                plp.append(rec)
    return plp


def lookup_parent_genotypes(vcf_path, positions):
    """Query a VCF for genotypes at given positions using bcftools.

    Args:
        vcf_path: Path to tabix-indexed VCF file
        positions: List of dicts with 'Contig', 'Start', 'Ref', 'Alt' keys

    Returns:
        Dict of {(chr_contig, start, ref, alt): GT_string}
    """
    if not vcf_path or not os.path.exists(vcf_path):
        return {}
    if not positions:
        return {}
    # Build unique regions
    seen = set()
    regions = []
    for v in positions:
        contig = v.get('Contig', '')
        start = v.get('Start', '')
        if not contig or not start:
            continue
        chr_contig = contig if contig.startswith('chr') else f'chr{contig}'
        key = f'{chr_contig}:{start}'
        if key not in seen:
            seen.add(key)
            regions.append(key)
    if not regions:
        return {}
    try:
        result = subprocess.run(
            ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n',
             '-r', ','.join(regions), vcf_path],
            capture_output=True, text=True, timeout=30
        )
        gt_map = {}
        for line in result.stdout.strip().split('\n'):
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 5:
                gt_map[(parts[0], parts[1], parts[2], parts[3])] = parts[4]
        return gt_map
    except Exception:
        return {}


def lookup_gnomad_nhomalt(vcf_path, exo_variants):
    """Look up gnomAD4.1_joint_nhomalt from VEP-annotated VCF for Exomiser variants.

    Args:
        vcf_path: Path to VEP-annotated, tabix-indexed VCF
        exo_variants: List of Exomiser variant dicts with Contig/Start/Ref/Alt keys
    Returns:
        Dict of {(chr_contig, start, ref, alt): nhomalt_string}
    """
    if not vcf_path or not os.path.exists(vcf_path):
        return {}
    if not exo_variants:
        return {}
    # Determine CSQ field index for gnomAD4.1_joint_nhomalt
    try:
        hdr = subprocess.run(
            ['bcftools', 'view', '-h', vcf_path],
            capture_output=True, text=True, timeout=10)
        csq_idx = None
        for line in hdr.stdout.split('\n'):
            if line.startswith('##INFO=<ID=CSQ') or line.startswith('##INFO=<ID=vep'):
                fmt = line.split('Format: ')[-1].rstrip('">')
                fields = fmt.split('|')
                for i, f in enumerate(fields):
                    if f == 'gnomAD4.1_joint_nhomalt':
                        csq_idx = i
                        break
                break
        if csq_idx is None:
            return {}
    except Exception:
        return {}
    # Build regions
    seen = set()
    regions = []
    for v in exo_variants:
        contig = v.get('Contig', '')
        start = v.get('Start', '')
        if not contig or not start:
            continue
        c = contig if contig.startswith('chr') else f'chr{contig}'
        key = f'{c}:{start}'
        if key not in seen:
            seen.add(key)
            regions.append(key)
    if not regions:
        return {}
    nhom_map = {}
    try:
        result = subprocess.run(
            ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ\n',
             '-r', ','.join(regions), vcf_path],
            capture_output=True, text=True, timeout=60)
        for line in result.stdout.strip().split('\n'):
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 5:
                continue
            chrom, pos, ref, alt_str, csq_str = parts[0], parts[1], parts[2], parts[3], parts[4]
            # Take first CSQ entry
            for csq_entry in csq_str.split(','):
                csq_fields = csq_entry.split('|')
                if csq_idx < len(csq_fields):
                    val = csq_fields[csq_idx]
                    if val and val != '.':
                        for alt in alt_str.split(','):
                            nhom_map[(chrom, pos, ref, alt)] = val
                        break
    except Exception:
        pass
    return nhom_map


def count_variants_by_region(vcf_path):
    """Count variants by genomic region (exonic/intronic/UTR/etc) from VEP CSQ"""
    counts = OrderedDict([
        ('Exonic', 0), ('Splicing', 0), ('Intronic', 0),
        ('UTR', 0), ('Intergenic', 0), ('Non-coding', 0), ('Other', 0),
    ])
    if not vcf_path or not os.path.exists(vcf_path):
        return counts
    # Map VEP consequences to categories
    exonic_terms = {
        'missense_variant', 'synonymous_variant', 'stop_gained', 'stop_lost',
        'start_lost', 'frameshift_variant', 'inframe_insertion', 'inframe_deletion',
        'protein_altering_variant', 'coding_sequence_variant', 'stop_retained_variant',
        'incomplete_terminal_codon_variant',
    }
    splicing_terms = {
        'splice_donor_variant', 'splice_acceptor_variant', 'splice_region_variant',
        'splice_donor_5th_base_variant', 'splice_donor_region_variant',
        'splice_polypyrimidine_tract_variant',
    }
    intronic_terms = {'intron_variant'}
    utr_terms = {'5_prime_UTR_variant', '3_prime_UTR_variant'}
    intergenic_terms = {'intergenic_variant', 'upstream_gene_variant', 'downstream_gene_variant'}
    noncoding_terms = {
        'non_coding_transcript_exon_variant', 'non_coding_transcript_variant',
        'regulatory_region_variant', 'TF_binding_site_variant', 'mature_miRNA_variant',
    }
    # Find CSQ index from header
    csq_idx = -1
    opener = gzip.open if vcf_path.endswith('.gz') else open
    mode = 'rt' if vcf_path.endswith('.gz') else 'r'
    csq_format = []
    try:
        with opener(vcf_path, mode) as f:
            for line in f:
                if line.startswith('##INFO=<ID=CSQ'):
                    fmt = line.split('Format: ')[-1].rstrip('">\n')
                    csq_format = fmt.split('|')
                    break
        if not csq_format:
            return counts
        consequence_idx = csq_format.index('Consequence') if 'Consequence' in csq_format else -1
        if consequence_idx < 0:
            return counts
        seen = set()
        with opener(vcf_path, mode) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.split('\t', 9)
                if len(parts) < 8:
                    continue
                # Use CHROM:POS:REF:ALT as variant key to avoid double-counting
                var_key = f'{parts[0]}:{parts[1]}:{parts[3]}:{parts[4]}'
                if var_key in seen:
                    continue
                seen.add(var_key)
                info = parts[7]
                csq_start = info.find('CSQ=')
                if csq_start < 0:
                    counts['Other'] += 1
                    continue
                csq_end = info.find(';', csq_start)
                csq_str = info[csq_start + 4:csq_end] if csq_end > 0 else info[csq_start + 4:]
                # Get the most severe consequence from first transcript
                first_tx = csq_str.split(',')[0]
                csq_fields = first_tx.split('|')
                if consequence_idx < len(csq_fields):
                    consequences = set(csq_fields[consequence_idx].split('&'))
                else:
                    counts['Other'] += 1
                    continue
                # Categorize by priority
                if consequences & exonic_terms:
                    counts['Exonic'] += 1
                elif consequences & splicing_terms:
                    counts['Splicing'] += 1
                elif consequences & intronic_terms:
                    counts['Intronic'] += 1
                elif consequences & utr_terms:
                    counts['UTR'] += 1
                elif consequences & intergenic_terms:
                    counts['Intergenic'] += 1
                elif consequences & noncoding_terms:
                    counts['Non-coding'] += 1
                else:
                    counts['Other'] += 1
    except Exception:
        pass
    return counts


def parse_cns_calls(cns_path):
    """Parse CNVkit .call.cns file"""
    calls = []
    if not os.path.exists(cns_path):
        return calls
    with open(cns_path) as f:
        header = f.readline().strip().split('\t')
        col_idx = {h: i for i, h in enumerate(header)}
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 5:
                continue
            rec = {}
            for h, i in col_idx.items():
                if i < len(parts):
                    rec[h] = parts[i]
            calls.append(rec)
    return calls


def parse_expansion_hunter(json_path):
    """Parse ExpansionHunter JSON"""
    results = []
    if not os.path.exists(json_path):
        return results
    with open(json_path) as f:
        data = json.load(f)
    for locus_id, locus_data in data.get('LocusResults', {}).items():
        for variant_id, variant_data in locus_data.get('Variants', {}).items():
            gt = variant_data.get('Genotype', '')
            ref_size = variant_data.get('ReferenceRegion', {})
            results.append({
                'Locus': locus_id,
                'Variant': variant_id,
                'Genotype': gt,
                'RepeatUnit': variant_data.get('RepeatUnit', ''),
                'CountRange': variant_data.get('CountRange', {}),
                'Coverage': locus_data.get('Coverage', ''),
            })
    return results


# Known disease thresholds for repeat expansion loci
_EH_THRESHOLDS = {
    'AFF2': {'disease': 'FRAXE知的障害', 'normal': 25, 'pathogenic': 200},
    'AR': {'disease': 'SBMA(球脊髄性筋萎縮症)', 'normal': 34, 'pathogenic': 38},
    'ATN1': {'disease': 'DRPLA', 'normal': 35, 'pathogenic': 48},
    'ATXN1': {'disease': 'SCA1', 'normal': 35, 'pathogenic': 39},
    'ATXN10': {'disease': 'SCA10', 'normal': 32, 'pathogenic': 800},
    'ATXN2': {'disease': 'SCA2', 'normal': 31, 'pathogenic': 33},
    'ATXN3': {'disease': 'SCA3/MJD', 'normal': 44, 'pathogenic': 56},
    'ATXN7': {'disease': 'SCA7', 'normal': 33, 'pathogenic': 37},
    'ATXN8OS': {'disease': 'SCA8', 'normal': 50, 'pathogenic': 80},
    'C9ORF72': {'disease': 'ALS/FTD', 'normal': 24, 'pathogenic': 30},
    'CACNA1A': {'disease': 'SCA6', 'normal': 18, 'pathogenic': 21},
    'CBL': {'disease': 'CBL症候群', 'normal': 79, 'pathogenic': 100},
    'CNBP': {'disease': '筋強直性ジストロフィー2型', 'normal': 26, 'pathogenic': 75},
    'CSTB': {'disease': 'PME1', 'normal': 3, 'pathogenic': 30},
    'DIP2B': {'disease': 'FRA12A知的障害', 'normal': 23, 'pathogenic': 273},
    'DMPK': {'disease': '筋強直性ジストロフィー1型', 'normal': 34, 'pathogenic': 50},
    'FMR1': {'disease': 'フラジャイルX症候群', 'normal': 44, 'premutation': 55, 'pathogenic': 200},
    'FXN': {'disease': 'フリードライヒ運動失調症', 'normal': 33, 'pathogenic': 66},
    'GIPC1': {'disease': 'CANVAS関連', 'normal': 32, 'pathogenic': 70},
    'GLS': {'disease': 'GDPAG', 'normal': 20, 'pathogenic': 90},
    'HTT': {'disease': 'ハンチントン病', 'normal': 26, 'premutation': 36, 'pathogenic': 40},
    'JPH3': {'disease': 'HDL2', 'normal': 28, 'pathogenic': 41},
    'NIPA1': {'disease': 'ALS関連', 'normal': 24, 'pathogenic': 1000},
    'NOP56': {'disease': 'SCA36', 'normal': 14, 'pathogenic': 650},
    'NOTCH2NL': {'disease': '1q21.1関連', 'normal': 40, 'pathogenic': 100},
    'PABPN1': {'disease': '眼咽頭型筋ジストロフィー', 'normal': 6, 'pathogenic': 12},
    'PHOX2B': {'disease': 'CCHS', 'normal': 20, 'pathogenic': 25},
    'PPP2R2B': {'disease': 'SCA12', 'normal': 32, 'pathogenic': 43},
    'RFC1': {'disease': 'CANVAS', 'normal': 11, 'pathogenic': 400},
    'TBP': {'disease': 'SCA17/HDL4', 'normal': 40, 'pathogenic': 43},
    'TCF4': {'disease': 'フックス角膜内皮ジストロフィー', 'normal': 31, 'pathogenic': 50},
}



def _merge_catalog_thresholds():
    """stranger 同梱カタログ (51座位) の NormalMax/PathologicMin で _EH_THRESHOLDS を補完する。
    未登録座位は pathogenic=9999 となり常に normal 判定になる (偽陰性) ため必須。"""
    cands = []
    try:
        import stranger as _st
        cands.append(os.path.join(os.path.dirname(_st.__file__), 'resources', 'variant_catalog_hg38.json'))
    except Exception:
        pass
    cands.append('/home/user/miniconda3/envs/wes/lib/python3.11/site-packages/stranger/resources/variant_catalog_hg38.json')
    for c in cands:
        if not os.path.exists(c):
            continue
        try:
            with open(c) as f:
                for e in json.load(f):
                    lid = e.get('LocusId')
                    if not lid or 'PathologicMin' not in e:
                        continue
                    cur = _EH_THRESHOLDS.setdefault(lid, {})
                    cur.setdefault('disease', e.get('Disease', ''))
                    cur.setdefault('normal', int(e.get('NormalMax', 999)))
                    cur.setdefault('pathogenic', int(e.get('PathologicMin', 9999)))
                    cur.setdefault('inheritance', e.get('InheritanceMode', ''))
            break
        except Exception:
            continue


_merge_catalog_thresholds()


def classify_expansion(locus, genotype):
    """Classify repeat expansion as normal/intermediate/premutation/expanded"""
    if not genotype or genotype in ('.', '', './.'):
        return 'no_call', 0
    # Treat all-zero as no_call (insufficient coverage)
    parts_raw = genotype.replace('/', ',').split(',')
    nums = [int(p) for p in parts_raw if p.isdigit()]
    if not nums or max(nums) == 0:
        return 'no_call', 0
    parts = genotype.replace('/', ',').split(',')
    max_repeat = max((int(p) for p in parts if p.isdigit()), default=0)
    info = _EH_THRESHOLDS.get(locus, {})
    pathogenic_min = info.get('pathogenic', 9999)
    premutation_min = info.get('premutation', pathogenic_min)
    normal_max = info.get('normal', 999)
    if max_repeat >= pathogenic_min:
        return 'expanded', max_repeat
    elif max_repeat >= premutation_min:
        return 'premutation', max_repeat
    elif max_repeat > normal_max:
        return 'intermediate', max_repeat
    return 'normal', max_repeat


def count_mosaic_pass(vcf_path):
    """Count PASS and total variants in mosaic VCF, return (total, pass_count)"""
    total = 0
    passed = 0
    if not vcf_path or not os.path.exists(vcf_path):
        return 0, 0
    opener = gzip.open if vcf_path.endswith('.gz') else open
    try:
        with opener(vcf_path, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                total += 1
                cols = line.split('\t', 8)
                if len(cols) > 6 and (cols[6] == 'PASS' or cols[6] == '.'):
                    passed += 1
    except Exception:
        pass
    return total, passed


def parse_slivar_vcf(path, max_records=2000):
    """Parse Slivar trio VCF, extracting inheritance mode from INFO"""
    records = []
    if not path or not os.path.exists(path):
        return records
    opener = gzip.open if path.endswith('.gz') else open
    mode = 'rt' if path.endswith('.gz') else 'r'
    samples = []
    try:
        with opener(path, mode) as f:
            for line in f:
                if line.startswith('##'):
                    continue
                if line.startswith('#CHROM'):
                    cols = line.strip().split('\t')
                    samples = cols[9:] if len(cols) > 9 else []
                    continue
                if len(records) >= max_records:
                    break
                parts = line.strip().split('\t')
                if len(parts) < 8:
                    continue
                info = parts[7]
                rec = {
                    'CHROM': parts[0],
                    'POS': parts[1],
                    'REF': parts[3][:50],
                    'ALT': parts[4][:50],
                    'FILTER': parts[6],
                }
                # Extract inheritance mode tags from INFO
                modes = []
                info_tags = set(f.split('=')[0] for f in info.split(';'))
                for tag in ['denovo', 'recessive', 'compound_het', 'x_denovo',
                            'x_recessive', 'dominant', 'uniparental']:
                    if tag in info_tags:
                        modes.append(tag)
                rec['Inheritance'] = ','.join(modes) if modes else 'unknown'
                # Extract gene from CSQ
                csq = _extract_info(info, 'CSQ')
                if csq:
                    fields = csq.split(',')[0].split('|')
                    rec['GENE'] = fields[3] if len(fields) > 3 else ''
                    rec['CONSEQUENCE'] = fields[1] if len(fields) > 1 else ''
                # Genotypes
                if len(parts) > 9:
                    fmt = parts[8].split(':')
                    for i, sample in enumerate(samples):
                        if i + 9 < len(parts):
                            gt_fields = parts[i + 9].split(':')
                            rec[f'GT_{sample}'] = gt_fields[0] if gt_fields else '.'
                records.append(rec)
    except Exception:
        pass
    return records


# ─── ACMG SF v3.3 (Lee et al. Genet Med 2025;27:101454; 84遺伝子) ───────────
# (gene, category, condition, MOI, biallelic_only)
# biallelic_only=True: P/LP 2バリアント(またはホモ)で初めて報告対象 (ACMG脚注)。
# HFE は p.C282Y ホモのみ報告対象。
ACMG_SF_V33 = [
    # がんリスク (28)
    ('APC', 'がん', 'Familial adenomatous polyposis', 'AD', False),
    ('BMPR1A', 'がん', 'Juvenile polyposis syndrome', 'AD', False),
    ('BRCA1', 'がん', 'Hereditary breast/ovarian cancer', 'AD', False),
    ('BRCA2', 'がん', 'Hereditary breast/ovarian cancer', 'AD', False),
    ('MAX', 'がん', 'Hereditary paraganglioma-pheochromocytoma', 'AD', False),
    ('MEN1', 'がん', 'Multiple endocrine neoplasia type 1', 'AD', False),
    ('MLH1', 'がん', 'Lynch syndrome', 'AD', False),
    ('MSH2', 'がん', 'Lynch syndrome', 'AD', False),
    ('MSH6', 'がん', 'Lynch syndrome', 'AD', False),
    ('MUTYH', 'がん', 'MUTYH-associated polyposis', 'AR', True),
    ('NF2', 'がん', 'Neurofibromatosis type 2', 'AD', False),
    ('PALB2', 'がん', 'Hereditary breast/ovarian cancer', 'AD', False),
    ('PMS2', 'がん', 'Lynch syndrome', 'AD', False),
    ('PTEN', 'がん', 'PTEN hamartoma tumor syndrome', 'AD', False),
    ('RB1', 'がん', 'Retinoblastoma', 'AD', False),
    ('RET', 'がん', 'MEN2 / Familial medullary thyroid cancer', 'AD', False),
    ('SDHAF2', 'がん', 'Hereditary paraganglioma-pheochromocytoma', 'AD', False),
    ('SDHB', 'がん', 'Hereditary paraganglioma-pheochromocytoma', 'AD', False),
    ('SDHC', 'がん', 'Hereditary paraganglioma-pheochromocytoma', 'AD', False),
    ('SDHD', 'がん', 'Hereditary paraganglioma-pheochromocytoma', 'AD', False),
    ('SMAD4', 'がん', 'Juvenile polyposis syndrome', 'AD', False),
    ('STK11', 'がん', 'Peutz-Jeghers syndrome', 'AD', False),
    ('TMEM127', 'がん', 'Hereditary paraganglioma-pheochromocytoma', 'AD', False),
    ('TP53', 'がん', 'Li-Fraumeni syndrome', 'AD', False),
    ('TSC1', 'がん', 'Tuberous sclerosis complex', 'AD', False),
    ('TSC2', 'がん', 'Tuberous sclerosis complex', 'AD', False),
    ('VHL', 'がん', 'von Hippel-Lindau syndrome', 'AD', False),
    ('WT1', 'がん', 'WT1-related Wilms tumor', 'AD', False),
    # 心血管疾患 (41)
    ('ACTA2', '心血管', 'Thoracic aortic aneurysms and dissections', 'AD', False),
    ('ACTC1', '心血管', 'Cardiomyopathy', 'AD', False),
    ('APOB', '心血管', 'Familial hypercholesterolemia', 'AD', False),
    ('BAG3', '心血管', 'Cardiomyopathy', 'AD', False),
    ('CALM1', '心血管', 'Long QT syndrome', 'AD', False),
    ('CALM2', '心血管', 'Long QT syndrome / CPVT', 'AD', False),
    ('CALM3', '心血管', 'Long QT syndrome / CPVT', 'AD', False),
    ('CASQ2', '心血管', 'CPVT', 'AR', True),
    ('COL3A1', '心血管', 'Vascular Ehlers-Danlos syndrome', 'AD', False),
    ('DES', '心血管', 'Cardiomyopathy', 'AD', False),
    ('DSC2', '心血管', 'Arrhythmogenic right ventricular cardiomyopathy', 'AD', False),
    ('DSG2', '心血管', 'Arrhythmogenic right ventricular cardiomyopathy', 'AD', False),
    ('DSP', '心血管', 'Arrhythmogenic right ventricular cardiomyopathy', 'AD', False),
    ('FBN1', '心血管', 'Marfan syndrome', 'AD', False),
    ('FLNC', '心血管', 'Cardiomyopathy', 'AD', False),
    ('KCNH2', '心血管', 'Long QT syndrome', 'AD', False),
    ('KCNQ1', '心血管', 'Long QT syndrome', 'AD', False),
    ('LDLR', '心血管', 'Familial hypercholesterolemia', 'AD', False),
    ('LMNA', '心血管', 'Cardiomyopathy', 'AD', False),
    ('MYBPC3', '心血管', 'Cardiomyopathy', 'AD', False),
    ('MYH11', '心血管', 'Thoracic aortic aneurysms and dissections', 'AD', False),
    ('MYH7', '心血管', 'Cardiomyopathy', 'AD', False),
    ('MYL2', '心血管', 'Cardiomyopathy', 'AD', False),
    ('MYL3', '心血管', 'Cardiomyopathy', 'AD', False),
    ('PCSK9', '心血管', 'Familial hypercholesterolemia', 'AD', False),
    ('PKP2', '心血管', 'Arrhythmogenic right ventricular cardiomyopathy', 'AD', False),
    ('PLN', '心血管', 'ARVC / dilated / hypertrophic cardiomyopathy [v3.3新規]', 'AD', False),
    ('PRKAG2', '心血管', 'Cardiomyopathy', 'AD', False),
    ('RBM20', '心血管', 'Cardiomyopathy', 'AD', False),
    ('RYR2', '心血管', 'CPVT', 'AD', False),
    ('SCN5A', '心血管', 'Long QT / Brugada syndrome', 'AD', False),
    ('SMAD3', '心血管', 'Loeys-Dietz syndrome', 'AD', False),
    ('TGFBR1', '心血管', 'Loeys-Dietz syndrome', 'AD', False),
    ('TGFBR2', '心血管', 'Loeys-Dietz syndrome', 'AD', False),
    ('TMEM43', '心血管', 'Arrhythmogenic right ventricular cardiomyopathy', 'AD', False),
    ('TNNC1', '心血管', 'Cardiomyopathy', 'AD', False),
    ('TNNI3', '心血管', 'Cardiomyopathy', 'AD', False),
    ('TNNT2', '心血管', 'Cardiomyopathy', 'AD', False),
    ('TPM1', '心血管', 'Cardiomyopathy', 'AD', False),
    ('TRDN', '心血管', 'CPVT', 'AR', True),
    ('TTN', '心血管', 'Cardiomyopathy', 'AD', False),
    # 先天代謝異常 (6)
    ('ABCD1', '代謝', 'X-linked adrenoleukodystrophy [v3.3新規]', 'XL', False),
    ('BTD', '代謝', 'Biotinidase deficiency', 'AR', True),
    ('CYP27A1', '代謝', 'Cerebrotendinous xanthomatosis [v3.3新規]', 'AR', True),
    ('GAA', '代謝', 'Pompe disease', 'AR', True),
    ('GLA', '代謝', 'Fabry disease', 'XL', False),
    ('OTC', '代謝', 'Ornithine transcarbamylase deficiency', 'XL', False),
    # その他 (9)
    ('ACVRL1', 'その他', 'Hereditary hemorrhagic telangiectasia', 'AD', False),
    ('ATP7B', 'その他', 'Wilson disease', 'AR', True),
    ('CACNA1S', 'その他', 'Malignant hyperthermia susceptibility', 'AD', False),
    ('ENG', 'その他', 'Hereditary hemorrhagic telangiectasia', 'AD', False),
    ('HFE', 'その他', 'Hereditary hemochromatosis (p.C282Yホモのみ)', 'AR', True),
    ('HNF1A', 'その他', 'Maturity-onset diabetes of the young', 'AD', False),
    ('RPE65', 'その他', 'RPE65-related retinopathy', 'AR', True),
    ('RYR1', 'その他', 'Malignant hyperthermia susceptibility', 'AD', False),
    ('TTR', 'その他', 'Hereditary transthyretin amyloidosis', 'AD', False),
]


def parse_slivar_vcf_moi(path, max_records=1000):
    """Slivar VCF から MOI タブ用のフル情報を抽出する。

    parse_slivar_vcf との違い: VEP CSQ をヘッダの Format 定義に基づいて解析し
    (CANONICAL 優先)、HGVSc/HGVSp/ClinVar/gnomAD とサンプル別 GT を持つ dict を返す。
    """
    records = []
    if not path or not os.path.exists(path):
        return records
    opener = gzip.open if path.endswith('.gz') else open
    csq_fields = []
    samples = []
    try:
        with opener(path, 'rt') as f:
            for line in f:
                if line.startswith('##'):
                    if line.startswith('##INFO=<ID=CSQ') and 'Format:' in line:
                        fmt = line.split('Format:')[1].strip().rstrip('">').strip()
                        csq_fields = fmt.split('|')
                    continue
                if line.startswith('#CHROM'):
                    cols = line.rstrip('\n').split('\t')
                    samples = cols[9:] if len(cols) > 9 else []
                    continue
                if len(records) >= max_records:
                    break
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 8:
                    continue
                info = parts[7]
                info_map = {}
                for kv in info.split(';'):
                    if '=' in kv:
                        k, v = kv.split('=', 1)
                        info_map[k] = v
                    else:
                        info_map[kv] = True
                rec = {
                    'CHROM': parts[0], 'POS': parts[1],
                    'REF': parts[3][:50], 'ALT': parts[4][:50],
                }
                # CSQ: CANONICAL=YES のエントリを優先、無ければ先頭
                csq_raw = info_map.get('CSQ', '')
                best = {}
                if csq_raw and csq_fields:
                    entries = []
                    for ent in str(csq_raw).split(','):
                        vals = ent.split('|')
                        d = {csq_fields[i]: vals[i] for i in range(min(len(csq_fields), len(vals)))}
                        entries.append(d)
                    best = next((d for d in entries if d.get('CANONICAL') == 'YES'), entries[0])
                rec['GENE'] = best.get('SYMBOL', '')
                rec['CONSEQUENCE'] = best.get('Consequence', '')
                rec['IMPACT'] = best.get('IMPACT', '')
                rec['HGVSc'] = best.get('HGVSc', '')
                rec['HGVSp'] = best.get('HGVSp', '')
                rec['MAX_AF'] = best.get('MAX_AF', '')
                rec['gnomAD_popmax_AF'] = info_map.get('gnomad_popmax_af', '')
                rec['gnomAD_nhomalt'] = info_map.get('gnomad_nhomalt', '')
                rec['ClinVar'] = str(info_map.get('ClinVar_CLNSIG', '')).replace('&', ' ')[:40]
                for i, s in enumerate(samples):
                    if i + 9 < len(parts):
                        rec[f'GT::{s}'] = parts[i + 9].split(':')[0]
                records.append(rec)
    except Exception:
        pass
    return records


def add_moi_sheets(wb, output_dir, caller_specs, roles, anchor='Inheritance'):
    """AD / AR_Hom / AR_CompHet / XL の遺伝形式別タブを追加する。

    シングルトン版 (generate_singleton_v2_report) の AD/AR/XL タブに相当。トリオでは
    slivar のモード別結果が根拠になる: AD=de novo, AR_Hom=劣性ホモ,
    AR_CompHet=複合ヘテロ, XL=X連鎖 (+他モードの chrX 行)。
    遺伝子単位の OMIM 疾患/MOI を dbNSFP_gene から補完し、タブと遺伝子 MOI の
    一致行 (MOI_Match=YES) を緑でハイライトする。

    caller_specs: [(表示名, globキー)] 例 [('DeepVariant','dv'), ('GATK','gatk')]
    roles: {'proband': id, 'father': id, 'mother': id} (無い役割は '')
    """
    # 遺伝子単位 OMIM/MOI (clinical_sheet.load_gene_annot と同じソース)
    gene_annot = {}
    try:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from clinical_sheet import load_gene_annot
        for p in ('/data/extradrive3/reference/omim/gene_annot_dbnsfp_omim20260730.tsv.gz',
                  '/data/extradrive3/reference/dbnsfp/dbNSFP5.3_gene.gz'):
            if os.path.exists(p):
                gene_annot = load_gene_annot(p)
                if gene_annot:
                    break
    except Exception:
        pass

    def _first(pattern):
        m = glob.glob(os.path.join(output_dir, pattern))
        return m[0] if m else ''

    def _moi_match(tab, moi):
        ml = (moi or '').lower()
        if not ml:
            return ''
        if tab == 'XL':
            return 'YES' if ('x-linked' in ml or 'x linked' in ml) else ''
        if tab == 'AD':
            return 'YES' if 'dominant' in ml and 'x-linked' not in ml else ''
        return 'YES' if 'recessive' in ml and 'x-linked' not in ml else ''  # AR系

    # タブ → slivar モード。XL は他モードの chrX 行も収載 (専用ファイルが空でも拾う)
    tab_specs = [
        ('AD', ['denovo'], 'De novo (両親に無い変異) — 未報告AD遺伝子も含む'),
        ('AR_Hom', ['recessive'], '劣性ホモ接合 (両親ヘテロ×2)'),
        ('AR_CompHet', ['compound_het'], '複合ヘテロ (父由来+母由来)'),
        ('XL', ['x_denovo', 'x_recessive'], 'X連鎖 (+他モードの chrX 変異)'),
    ]
    # 収集: key=(tab, chrom,pos,ref,alt) → rec + callers set
    collected = {}
    for tab, modes, _ in tab_specs:
        for label, key in caller_specs:
            for m in modes:
                vcf = _first(f'inheritance/slivar/*{key}*slivar_{m}.vcf.gz') or \
                      _first(f'inheritance/slivar/{key}*slivar_{m}.vcf.gz')
                for rec in parse_slivar_vcf_moi(vcf):
                    k = (tab, rec['CHROM'], rec['POS'], rec['REF'], rec['ALT'])
                    if k not in collected:
                        collected[k] = {'rec': rec, 'callers': set(), 'mode': m}
                    collected[k]['callers'].add(label)
    # 他モードの chrX 行を XL にも転載
    for (tab, c, p, r, a), v in list(collected.items()):
        if tab in ('AD', 'AR_Hom', 'AR_CompHet') and c in ('chrX', 'X'):
            k = ('XL', c, p, r, a)
            if k not in collected:
                collected[k] = {'rec': dict(v['rec']), 'callers': set(v['callers']),
                                'mode': f"chrX({v['mode']})"}

    anchor_idx = wb.sheetnames.index(anchor) + 1 if anchor in wb.sheetnames else len(wb.sheetnames)
    tab_colors = {'AD': 'E74C3C', 'AR_Hom': '8E44AD', 'AR_CompHet': '9B59B6', 'XL': '2980B9'}
    gt_cols = [(role.capitalize(), rid) for role, rid in
               (('proband', roles.get('proband', '')), ('father', roles.get('father', '')),
                ('mother', roles.get('mother', ''))) if rid]

    for ti, (tab, modes, desc) in enumerate(tab_specs):
        ws = wb.create_sheet(tab, anchor_idx + ti)
        ws.sheet_properties.tabColor = tab_colors[tab]
        ws.cell(row=1, column=1, value=f"{tab} 候補 — {desc}").font = Font(size=12, bold=True, color="2C3E50")
        headers = (['Mode', 'Caller', 'Chr', 'Pos', 'Ref', 'Alt', 'Gene', 'Consequence',
                    'IMPACT', 'HGVSc', 'HGVSp'] +
                   [f'GT_{lbl}' for lbl, _ in gt_cols] +
                   ['gnomAD_popmax_AF', 'gnomAD_nhomalt', 'ClinVar',
                    'OMIM_Disease', 'Gene_MOI', 'MOI_Match'])
        for col, h in enumerate(headers, 1):
            ws.cell(row=2, column=col, value=h)
        style_header_row(ws, 2, len(headers))
        rows = [(k, v) for k, v in collected.items() if k[0] == tab]
        # IMPACT 順 (HIGH→MODERATE→…) → 染色体位置 でソート
        _imp_order = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}
        rows.sort(key=lambda kv: (_imp_order.get(kv[1]['rec'].get('IMPACT', ''), 4),
                                  kv[0][1], int(kv[0][2]) if str(kv[0][2]).isdigit() else 0))
        r = 3
        for (t, chrom, pos, ref, alt), v in rows:
            rec = v['rec']
            gene = rec.get('GENE', '')
            gm, pm, disease, moi = gene_annot.get(gene.upper(), ('', '', '', ''))
            match = _moi_match(tab, moi)
            vals = ([v['mode'], '+'.join(sorted(v['callers'])), chrom, pos, ref, alt,
                     gene, rec.get('CONSEQUENCE', ''), rec.get('IMPACT', ''),
                     rec.get('HGVSc', ''), rec.get('HGVSp', '')] +
                    [rec.get(f'GT::{rid}', '') for _, rid in gt_cols] +
                    [rec.get('gnomAD_popmax_AF', '') or rec.get('MAX_AF', ''),
                     rec.get('gnomAD_nhomalt', ''), rec.get('ClinVar', ''),
                     disease[:80], moi[:40], match])
            for col, val in enumerate(vals, 1):
                cell = ws.cell(row=r, column=col, value=val)
                cell.border = THIN_BORDER
                if match == 'YES':
                    cell.fill = GOOD_FILL
            if rec.get('ClinVar', '') and 'athogenic' in rec.get('ClinVar', ''):
                for col in range(1, len(vals) + 1):
                    ws.cell(row=r, column=col).fill = ALERT_FILL
            r += 1
        if r == 3:
            ws.cell(row=3, column=1, value="該当バリアントなし").font = Font(italic=True, color="7F8C8D")
        for col, w in enumerate([16, 10, 8, 12, 10, 10, 12, 24, 10, 26, 26] +
                                [10] * len(gt_cols) + [14, 12, 22, 40, 22, 10], 1):
            ws.column_dimensions[get_column_letter(col)].width = w
        ws.freeze_panes = 'A3'


def add_cnv_methods_sheet(wb, output_dir, anchor=None):
    """CNV解析の方法・使用コントロールを記録するシート (CNV_Methods)。

    各CNVステップが出力する provenance ファイル (<tooldir>/cnv_methods.txt,
    「キー: 値」形式) を最優先で表示する。無い場合は出力ディレクトリの実在から
    実行状況を推定して記録する (推定である旨を明記)。
    """
    idx = (wb.sheetnames.index(anchor) + 1) if (anchor and anchor in wb.sheetnames) else len(wb.sheetnames)
    ws = wb.create_sheet("CNV_Methods", idx)
    ws.sheet_properties.tabColor = "16A085"
    row = 1
    ws.cell(row=row, column=1, value="CNV解析 実施内容・コントロール記録").font = Font(size=13, bold=True, color="16A085")
    row += 2

    def _read_provenance(path):
        kv = []
        if os.path.exists(path):
            with open(path) as fh:
                for line in fh:
                    line = line.rstrip('\n')
                    if not line or line.startswith('#'):
                        continue
                    if ':' in line:
                        k, v = line.split(':', 1)
                        kv.append((k.strip(), v.strip()))
        return kv

    tools = [
        ('CNVkit', ['cnvkit/cnv_methods.txt', 'cnv/cnvkit/cnv_methods.txt'],
         ['cnvkit/segments/*.call.cns', 'cnv/cnvkit/*.call.cns'],
         'read-depthベース。batch(カバレッジ→リファレンス構築→セグメンテーション)→call(絶対コピー数)→VCF/図出力'),
        ('ClinCNV', ['clincnv/cnv_methods.txt', 'cnv/clincnv/cnv_methods.txt'],
         ['clincnv/clincnv_*/results/*.tsv', 'cnv/clincnv/*results*'],
         '多検体正規化ベース。検体カバレッジを正常コホートcovにマージ→GC/長さ正規化→尤度ベースCNVコール'),
        ('GATK gCNV', ['gcnv/cnv_methods.txt', 'cnv/gatk_gcnv/cnv_methods.txt'],
         ['cnv/gatk_gcnv/*_gcnv_denoised_cr.tsv', 'gcnv/*denoised*'],
         'コホートPCA denoise + HMM (DetermineGermlineContigPloidy→GermlineCNVCaller)'),
        ('Excavator2', ['excavator2/cnv_methods.txt'], ['excavator2/results/*'],
         'WES read-depth (要TARGET_BED)'),
    ]
    for name, prov_paths, out_pats, desc in tools:
        prov = []
        for p in prov_paths:
            prov = _read_provenance(os.path.join(output_dir, p))
            if prov:
                break
        outputs = []
        for pat in out_pats:
            outputs = glob.glob(os.path.join(output_dir, pat))
            if outputs:
                break
        status = '実行' if (prov or outputs) else '未実行'
        ws.cell(row=row, column=1, value=f"{name}  [{status}]").font = Font(
            size=11, bold=True, color='16A085' if status == '実行' else '95A5A6')
        row += 1
        ws.cell(row=row, column=1, value='手法')
        ws.cell(row=row, column=2, value=desc)
        row += 1
        if prov:
            for k, v in prov:
                ws.cell(row=row, column=1, value=k)
                # コンマ区切りの長い値 (コントロールBAM等) は読みやすく改行
                if ',' in v and len(v) > 80:
                    ws.cell(row=row, column=2, value='\n'.join(x.strip() for x in v.split(',')))
                    ws.cell(row=row, column=2).alignment = Alignment(wrap_text=True, vertical='top')
                else:
                    ws.cell(row=row, column=2, value=v)
                row += 1
        elif outputs:
            ws.cell(row=row, column=1, value='注記')
            ws.cell(row=row, column=2,
                    value='provenanceファイル (cnv_methods.txt) 無し — 出力の実在から実行と推定。'
                          'コントロール等の詳細は実行時ログを参照')
            row += 1
            ws.cell(row=row, column=1, value='出力例')
            ws.cell(row=row, column=2, value=os.path.relpath(outputs[0], output_dir))
            row += 1
        row += 1
    for col, w in [(1, 22), (2, 110)]:
        ws.column_dimensions[get_column_letter(col)].width = w


def style_header_row(ws, row, ncols):
    """Apply header styling to a row"""
    for col in range(1, ncols + 1):
        cell = ws.cell(row=row, column=col)
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.border = THIN_BORDER


def write_records_to_sheet(ws, records, start_row=1):
    """Write list of dicts to worksheet with headers"""
    if not records:
        ws.cell(row=start_row, column=1, value="No data available")
        return start_row + 1
    # Collect ALL unique keys across all records (preserving insertion order)
    seen = set()
    headers = []
    for rec in records:
        for k in rec.keys():
            if k not in seen:
                seen.add(k)
                headers.append(k)
    for col, h in enumerate(headers, 1):
        ws.cell(row=start_row, column=col, value=h)
    style_header_row(ws, start_row, len(headers))
    for i, rec in enumerate(records):
        row = start_row + 1 + i
        for col, h in enumerate(headers, 1):
            val = rec.get(h, '')
            if isinstance(val, dict):
                val = str(val)
            ws.cell(row=row, column=col, value=val)
            ws.cell(row=row, column=col).border = THIN_BORDER
            if i % 2 == 1:
                ws.cell(row=row, column=col).fill = LIGHT_GRAY
    # Auto-width
    for col in range(1, len(headers) + 1):
        max_len = len(str(headers[col - 1]))
        for row in range(start_row + 1, min(start_row + 20, start_row + len(records) + 1)):
            val = ws.cell(row=row, column=col).value
            if val:
                max_len = max(max_len, min(len(str(val)), 50))
        ws.column_dimensions[get_column_letter(col)].width = max_len + 3
    return start_row + len(records) + 1


def short_sample(long_name):
    """Shorten sample name: 23FLTNLT4_PG5939_108A_H1_L008 → 108A"""
    parts = long_name.split('_')
    for p in parts:
        if p.endswith('A') and len(p) <= 4 and p[:-1].isdigit():
            return p
    return long_name[-10:]


def generate_excel(output_dir, output_path):
    """Generate the integrated Excel report"""
    wb = openpyxl.Workbook()
    samples_long = sorted(glob.glob(os.path.join(output_dir, 'alignment', '*.bam')))
    samples_long = [os.path.basename(s).replace('.bam', '') for s in samples_long]
    sample_short = {s: short_sample(s) for s in samples_long}

    # Find PED file
    ped_files = glob.glob(os.path.join(output_dir, '*.ped'))
    ped_members = read_ped(ped_files[0]) if ped_files else []

    family_id = ped_members[0]['family'] if ped_members else 'Unknown'

    # Detect per-sample mode (VCF_TRIO) vs joint mode
    has_joint_excel = bool(glob.glob(os.path.join(output_dir, 'clinvar/joint_*')) or
                          glob.glob(os.path.join(output_dir, 'excel/joint_*')))
    is_per_sample_excel = not has_joint_excel

    # In per-sample mode, derive samples from PED if alignment/*.bam not found
    if is_per_sample_excel and not samples_long and ped_members:
        samples_long = [m['individual'] for m in ped_members]
        sample_short = {s: short_sample(s) for s in samples_long}

    # Identify proband for per-sample mode
    _proband_id = None
    for m in ped_members:
        if m['affected'] == 'Affected' and m['father'] != '0':
            _proband_id = m['individual']
            break
    if not _proband_id and samples_long:
        _proband_id = samples_long[0]

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 1: Overview
    # ════════════════════════════════════════════════════════════════════════
    ws = wb.active
    ws.title = "Overview"
    ws.sheet_properties.tabColor = "2C3E50"

    row = 1
    ws.cell(row=row, column=1, value="Integrated Clinical Report").font = Font(size=16, bold=True, color="2C3E50")
    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=6)
    row += 1
    ws.cell(row=row, column=1, value=f"Family: {family_id}").font = Font(size=12, bold=True)
    row += 1
    ws.cell(row=row, column=1, value=f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    row += 1
    ws.cell(row=row, column=1, value=f"Output: {output_dir}")
    row += 2

    # Family members
    ws.cell(row=row, column=1, value="Family Members").font = Font(size=12, bold=True, color="2C3E50")
    row += 1
    fam_headers = ['Individual', 'Role', 'Sex', 'Affected']
    for col, h in enumerate(fam_headers, 1):
        ws.cell(row=row, column=col, value=h)
    style_header_row(ws, row, len(fam_headers))
    row += 1
    for m in ped_members:
        role = 'Proband' if m['affected'] == 'Affected' and m['father'] != '0' else \
               'Father' if m['sex'] == 'Male' and m['father'] == '0' else \
               'Mother' if m['sex'] == 'Female' and m['father'] == '0' else 'Other'
        ws.cell(row=row, column=1, value=short_sample(m['individual']))
        ws.cell(row=row, column=2, value=role)
        ws.cell(row=row, column=3, value=m['sex'])
        ws.cell(row=row, column=4, value=m['affected'])
        for col in range(1, 5):
            ws.cell(row=row, column=col).border = THIN_BORDER
        row += 1
    row += 1

    # Variant count summary
    ws.cell(row=row, column=1, value="Analysis Summary").font = Font(size=12, bold=True, color="2C3E50")
    row += 1
    def _first(pattern):
        m = glob.glob(os.path.join(output_dir, pattern))
        return m[0] if m else ''

    if is_per_sample_excel and _proband_id:
        _p = _proband_id
        summary_headers = ['Analysis'] + samples_long + ['Notes']
        for col, h in enumerate(summary_headers, 1):
            ws.cell(row=row, column=col, value=h)
        style_header_row(ws, row, len(summary_headers))
        row += 1

        analysis_patterns = [
            ('VEP Annotated', 'annotation/vep/{s}*vep*.vcf.gz', ''),
            ('AF Filtered (Rare)', 'filtering/af/{s}*af*.vcf.gz', 'gnomAD AF < 1%'),
            ('ClinVar P/LP', 'clinvar/{s}*PLP*.vcf.gz', ''),
            ('HIGH Impact (LOF)', 'high_damage/{s}*HIGH*.vcf.gz', 'frameshift/nonsense/splice'),
            ('SpliceAI High', 'high_damage/{s}*spliceai*.vcf.gz', 'delta score > 0.5'),
            ('AlphaMissense', 'high_damage/{s}*alphamissense*.vcf.gz', 'score > 0.564 (LP)'),
            ('REVEL High', 'high_damage/{s}*revel*.vcf.gz', 'score > 0.5 (LP), > 0.75 (P)'),
            ('CADD High', 'high_damage/{s}*cadd*.vcf.gz', 'PHRED > 20 (top 1%)'),
            ('HGMD DM', 'high_damage/{s}*hgmd*.vcf.gz', 'Disease Mutation'),
        ]
        for label, pat_tmpl, note in analysis_patterns:
            ws.cell(row=row, column=1, value=label)
            for si, sn in enumerate(samples_long):
                val = count_vcf(_first(pat_tmpl.replace('{s}', sn)))
                ws.cell(row=row, column=si + 2, value=val)
                ws.cell(row=row, column=si + 2).border = THIN_BORDER
                if val > 0 and label in ('ClinVar P/LP', 'HGMD DM'):
                    ws.cell(row=row, column=si + 2).fill = ALERT_FILL
            ws.cell(row=row, column=len(samples_long) + 2, value=note)
            for col in range(1, len(summary_headers) + 1):
                ws.cell(row=row, column=col).border = THIN_BORDER
            row += 1
    else:
        summary_headers = ['Analysis', 'DeepVariant', 'GATK', 'Notes']
        for col, h in enumerate(summary_headers, 1):
            ws.cell(row=row, column=col, value=h)
        style_header_row(ws, row, len(summary_headers))
        row += 1

        def _slivar_total(key):
            """モード別 slivar VCF の合計。glob 先頭の1ファイルだけ数えると
            空の compound_het に当たって 0 と誤表示されるため全モードを合算。"""
            modes = ['denovo', 'recessive', 'compound_het', 'x_denovo', 'x_recessive']
            total, found = 0, False
            for m in modes:
                v = _first(f'inheritance/slivar/*{key}*slivar_{m}.vcf.gz')
                if v:
                    found = True
                    total += count_vcf(v)
            if not found:
                return count_vcf(_first(f'inheritance/slivar/*{key}*trio*.vcf.gz'))
            return total

        summary_data = [
            ('VEP Annotated', count_vcf(_first('annotation/vep/*dv*vep*.vcf.gz')),
             count_vcf(_first('annotation/vep/*gatk*vep*.vcf.gz')), ''),
            ('AF Filtered (Rare)', count_vcf(_first('filtering/af/*dv*af*.vcf.gz')),
             count_vcf(_first('filtering/af/*gatk*af*.vcf.gz')), 'gnomAD AF < 1%'),
            ('ClinVar P/LP', count_vcf(_first('clinvar/*dv*PLP*.vcf.gz')),
             count_vcf(_first('clinvar/*gatk*PLP*.vcf.gz')), ''),
            ('HIGH Impact (LOF)', count_vcf(_first('high_damage/*dv*HIGH*.vcf.gz')),
             count_vcf(_first('high_damage/*gatk*HIGH*.vcf.gz')), 'frameshift/nonsense/splice'),
            ('SpliceAI High', count_vcf(_first('high_damage/*dv*spliceai*.vcf.gz')),
             count_vcf(_first('high_damage/*gatk*spliceai*.vcf.gz')), 'delta score > 0.5'),
            ('AlphaMissense', count_vcf(_first('high_damage/*dv*alphamissense*.vcf.gz')),
             count_vcf(_first('high_damage/*gatk*alphamissense*.vcf.gz')), 'score > 0.564 (LP)'),
            ('REVEL High', count_vcf(_first('high_damage/*dv*revel*.vcf.gz')),
             count_vcf(_first('high_damage/*gatk*revel*.vcf.gz')), 'score > 0.5 (LP), > 0.75 (P)'),
            ('CADD High', count_vcf(_first('high_damage/*dv*cadd*.vcf.gz')),
             count_vcf(_first('high_damage/*gatk*cadd*.vcf.gz')), 'PHRED > 20 (top 1%)'),
            ('HGMD DM', count_vcf(_first('high_damage/*dv*hgmd*.vcf.gz')),
             count_vcf(_first('high_damage/*gatk*hgmd*.vcf.gz')), 'Disease Mutation'),
            ('Trio Inheritance', _slivar_total('dv'), _slivar_total('gatk'), 'Slivar'),
        ]

        for label, dv, gatk, note in summary_data:
            ws.cell(row=row, column=1, value=label)
            ws.cell(row=row, column=2, value=dv)
            ws.cell(row=row, column=3, value=gatk)
            ws.cell(row=row, column=4, value=note)
            for col in range(1, 5):
                ws.cell(row=row, column=col).border = THIN_BORDER
            if dv > 0 and label in ('ClinVar P/LP', 'HGMD DM'):
                ws.cell(row=row, column=2).fill = ALERT_FILL
            if gatk > 0 and label in ('ClinVar P/LP', 'HGMD DM'):
                ws.cell(row=row, column=3).fill = ALERT_FILL
            row += 1
    row += 1

    # SV summary
    ws.cell(row=row, column=1, value="Structural Variant Counts").font = Font(size=12, bold=True, color="2C3E50")
    row += 1
    sv_headers = ['Caller'] + [sample_short[s] for s in samples_long]
    for col, h in enumerate(sv_headers, 1):
        ws.cell(row=row, column=col, value=h)
    style_header_row(ws, row, len(sv_headers))
    row += 1
    for caller in ['manta', 'delly', 'smoove']:
        ws.cell(row=row, column=1, value=caller.capitalize())
        for i, s in enumerate(samples_long):
            suffix = f'_{caller}_sv' if caller == 'manta' else f'_{caller}'
            vcf = os.path.join(output_dir, f'sv/{caller}/{s}{suffix}.vcf.gz')
            ws.cell(row=row, column=i + 2, value=count_vcf(vcf))
            ws.cell(row=row, column=i + 2).border = THIN_BORDER
        ws.cell(row=row, column=1).border = THIN_BORDER
        row += 1
    ws.cell(row=row, column=1, value='SURVIVOR (merged)')
    surv = os.path.join(output_dir, 'sv/survivor/merged_sv_survivor_merged.vcf.gz')
    ws.cell(row=row, column=2, value=count_vcf(surv))
    ws.cell(row=row, column=1).border = THIN_BORDER
    ws.cell(row=row, column=2).border = THIN_BORDER
    row += 2

    # Other analyses
    ws.cell(row=row, column=1, value="Other Analyses").font = Font(size=12, bold=True, color="2C3E50")
    row += 1
    other_headers = ['Analysis'] + [sample_short[s] for s in samples_long]
    for col, h in enumerate(other_headers, 1):
        ws.cell(row=row, column=col, value=h)
    style_header_row(ws, row, len(other_headers))
    row += 1

    # CNVkit
    ws.cell(row=row, column=1, value='CNVkit Calls')
    for i, s in enumerate(samples_long):
        cns = glob.glob(os.path.join(output_dir, f'cnv/cnvkit/{s}*.call.cns'))
        ws.cell(row=row, column=i + 2, value=len(parse_cns_calls(cns[0])) if cns else 0)
        ws.cell(row=row, column=i + 2).border = THIN_BORDER
    ws.cell(row=row, column=1).border = THIN_BORDER
    row += 1

    # ExpansionHunter
    ws.cell(row=row, column=1, value='ExpansionHunter Loci')
    for i, s in enumerate(samples_long):
        ej = os.path.join(output_dir, f'repeat/expansion_hunter/{s}_expansion_hunter.json')
        ws.cell(row=row, column=i + 2, value=len(parse_expansion_hunter(ej)))
        ws.cell(row=row, column=i + 2).border = THIN_BORDER
    ws.cell(row=row, column=1).border = THIN_BORDER
    row += 1

    # Mosaic
    ws.cell(row=row, column=1, value='Mosaic Variants')
    for i, s in enumerate(samples_long):
        mv = os.path.join(output_dir, f'mosaic/{s}_mosaic.vcf.gz')
        ws.cell(row=row, column=i + 2, value=count_vcf(mv))
        ws.cell(row=row, column=i + 2).border = THIN_BORDER
    ws.cell(row=row, column=1).border = THIN_BORDER
    row += 1

    # mtDNA coverage
    ws.cell(row=row, column=1, value='mtDNA Coverage')
    for i, s in enumerate(samples_long):
        stats = os.path.join(output_dir, f'mtdna/{s}_mtdna_stats.txt')
        cov = ''
        if os.path.exists(stats):
            with open(stats) as f:
                for line in f:
                    if 'coverage' in line.lower():
                        cov = line.split(':')[-1].strip()
                        break
        ws.cell(row=row, column=i + 2, value=cov)
        ws.cell(row=row, column=i + 2).border = THIN_BORDER
    ws.cell(row=row, column=1).border = THIN_BORDER
    row += 1

    # Exomiser top genes count
    if is_per_sample_excel:
        ws.cell(row=row, column=1, value='Exomiser Genes')
        for i, s in enumerate(samples_long):
            eg = glob.glob(os.path.join(output_dir, f'exomiser/{s}*genes.tsv'))
            n = len(parse_exomiser_genes(eg[0], 9999)) if eg else 0
            ws.cell(row=row, column=i + 2, value=n)
            ws.cell(row=row, column=i + 2).border = THIN_BORDER
    else:
        ws.cell(row=row, column=1, value='Exomiser Genes (DV/GATK)')
        dv_genes = glob.glob(os.path.join(output_dir, 'exomiser/*dv*genes.tsv'))
        gatk_genes = glob.glob(os.path.join(output_dir, 'exomiser/*gatk*genes.tsv'))
        dv_n = len(parse_exomiser_genes(dv_genes[0], 9999)) if dv_genes else 0
        gatk_n = len(parse_exomiser_genes(gatk_genes[0], 9999)) if gatk_genes else 0
        ws.cell(row=row, column=2, value=f'{dv_n} / {gatk_n}')
        ws.cell(row=row, column=2).border = THIN_BORDER
    ws.cell(row=row, column=1).border = THIN_BORDER
    row += 1

    ws.column_dimensions['A'].width = 25
    ws.column_dimensions['B'].width = 18
    ws.column_dimensions['C'].width = 18
    ws.column_dimensions['D'].width = 20

    # ToMMo annotation (uses 61K per-chrom VCFs internally)
    _tommo_vcf = None  # annotate_tommo_af now uses 61K per-chrom VCFs

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 2: Variant Findings (ClinVar + High Damage unified, with checkbox)
    # ════════════════════════════════════════════════════════════════════════
    ws3 = wb.create_sheet("Variant_Findings")
    ws3.sheet_properties.tabColor = "E74C3C"
    row = 1

    # All categories: ClinVar first, then damage categories
    _all_categories = [
        ('ClinVar Pathogenic/Likely Pathogenic', 'clinvar_PLP', 'clinvar'),
        ('HIGH Impact (LOF) - frameshift, nonsense, splice donor/acceptor', 'HIGH_impact', 'high_damage'),
        ('SpliceAI (delta score > 0.5)', 'spliceai', 'high_damage'),
        ('AlphaMissense (score > 0.564 = likely pathogenic, > 0.932 = pathogenic)', 'alphamissense', 'high_damage'),
        ('HGMD DM/DM? (Disease Mutation / Likely DM)', 'hgmd_dm', 'high_damage'),
        ('REVEL (score > 0.5 = likely pathogenic, > 0.75 = pathogenic)', 'revel', 'high_damage'),
        ('CADD (PHRED > 20 = top 1%, > 30 = top 0.1%)', 'cadd', 'high_damage'),
    ]

    if is_per_sample_excel:
        for category, file_key, subdir in _all_categories:
            ws3.cell(row=row, column=2, value=category).font = Font(size=11, bold=True, color="D35400")
            row += 1
            for s in samples_long:
                if subdir == 'clinvar':
                    vcf = _first(f'clinvar/{s}*PLP*.vcf.gz')
                else:
                    vcf = _first(f'high_damage/{s}_{file_key}*.vcf.gz') or _first(f'high_damage/{s}*{file_key}*.vcf.gz')
                recs = parse_vcf_records(vcf, max_records=200)
                annotate_tommo_af(recs, _tommo_vcf)
                if recs:
                    ws3.cell(row=row, column=2, value=f"  {short_sample(s)}").font = Font(size=10, italic=True)
                    row += 1
                    row = write_records_ordered(ws3, recs, start_row=row, add_checkbox=True)
            row += 1
    else:
        for category, file_key, subdir in _all_categories:
            ws3.cell(row=row, column=2, value=category).font = Font(size=11, bold=True, color="D35400")
            row += 1
            for caller_label, caller_key in [('DV', 'dv'), ('GATK', 'gatk')]:
                if subdir == 'clinvar':
                    pattern = f'clinvar/*{caller_key}*PLP*.vcf.gz'
                else:
                    pattern = f'high_damage/*{caller_key}*{file_key}*.vcf.gz'
                recs = parse_vcf_records(_first(pattern), max_records=500)
                annotate_tommo_af(recs, _tommo_vcf)
                if recs:
                    ws3.cell(row=row, column=2, value=f"  {caller_label}").font = Font(size=10, italic=True, color="7F8C8D")
                    row += 1
                    row = write_records_ordered(ws3, recs, start_row=row, add_checkbox=True)
            row += 1
    _findings_max_row = row

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 4: Exomiser Top Genes
    # ════════════════════════════════════════════════════════════════════════
    ws4 = wb.create_sheet("Exomiser_Top")
    ws4.sheet_properties.tabColor = "8E44AD"
    row = 1
    if is_per_sample_excel:
        for s in samples_long:
            ws4.cell(row=row, column=1, value=f"Exomiser Top Genes - {short_sample(s)}").font = Font(size=11, bold=True, color="8E44AD")
            row += 1
            tsv = _first(f'exomiser/{s}*genes.tsv')
            genes = parse_exomiser_genes(tsv, top_n=50)
            row = write_records_to_sheet(ws4, genes, start_row=row)
            row += 1
    else:
        for caller_label, pattern in [('DeepVariant', 'exomiser/*dv*genes.tsv'),
                                       ('GATK', 'exomiser/*gatk*genes.tsv')]:
            ws4.cell(row=row, column=1, value=f"Exomiser Top Genes ({caller_label})").font = Font(size=11, bold=True, color="8E44AD")
            row += 1
            tsv = _first(pattern)
            genes = parse_exomiser_genes(tsv, top_n=50)
            row = write_records_to_sheet(ws4, genes, start_row=row)
            row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 4b: Exomiser Variants (ACMG Classification)
    # ════════════════════════════════════════════════════════════════════════
    ws4b = wb.create_sheet("Exomiser_ACMG")
    ws4b.sheet_properties.tabColor = "E74C3C"
    row = 1

    # Build ACMG SF P/LP cross-reference: {(chrom, pos, ref, alt): clinvar_sig}
    acmg_sf_xref = {}
    if is_per_sample_excel:
        for s in samples_long:
            sf_tsv = _first(f'acmg_sf/{s}_acmg_sf_report.tsv')
            for plp in parse_acmg_sf_plp(sf_tsv):
                key = (plp.get('CHROM', ''), plp.get('POS', ''), plp.get('REF', ''), plp.get('ALT', ''))
                acmg_sf_xref[key] = plp.get('CLINVAR', '')

    acmg_sf_alert_fill = PatternFill(start_color='FDEDEC', end_color='FDEDEC', fill_type='solid')

    if is_per_sample_excel:
        _acmg_iter = [(short_sample(s), f'exomiser/{s}*variants.tsv') for s in samples_long]
    else:
        _acmg_iter = [('DeepVariant', 'exomiser/*dv*variants.tsv'),
                      ('GATK', 'exomiser/*gatk*variants.tsv')]
    for caller_label, pattern in _acmg_iter:
        ws4b.cell(row=row, column=1, value=f"Exomiser ACMG Variants ({caller_label})").font = Font(size=11, bold=True, color="E74C3C")
        row += 1
        tsv = _first(pattern)
        variants = parse_exomiser_variants(tsv, top_n=500)
        if variants:
            # Write header (with ACMG_SF_Note column)
            acmg_headers = ['Rank', 'Gene', 'MOI', 'ACMG', 'ACMG_Evidence', 'Disease_Name',
                           'HGVS', 'Functional_Class', 'ClinVar', 'Contig', 'Start', 'Ref', 'Alt',
                           'Genotype', 'Max_Freq', 'Combined_Score', 'Pheno_Score', 'Variant_Score', 'Contributing']
            all_headers = acmg_headers + ['ACMG_SF_Note']
            for ci, h in enumerate(all_headers, 1):
                cell = ws4b.cell(row=row, column=ci, value=h)
                cell.font = Font(bold=True, color="FFFFFF")
                cell.fill = PatternFill(start_color="8E44AD", end_color="8E44AD", fill_type="solid")
            row += 1
            # Write variant rows with ACMG coloring
            for v in variants:
                for ci, h in enumerate(acmg_headers, 1):
                    ws4b.cell(row=row, column=ci, value=v.get(h, ''))
                # Color-code ACMG classification
                acmg_val = v.get('ACMG', '')
                if 'PATHOGENIC' == acmg_val:
                    ws4b.cell(row=row, column=4).fill = PatternFill(start_color="FFCCCC", end_color="FFCCCC", fill_type="solid")
                elif 'LIKELY_PATHOGENIC' == acmg_val:
                    ws4b.cell(row=row, column=4).fill = PatternFill(start_color="FFE0CC", end_color="FFE0CC", fill_type="solid")
                elif 'UNCERTAIN_SIGNIFICANCE' == acmg_val:
                    ws4b.cell(row=row, column=4).fill = PatternFill(start_color="CCE5FF", end_color="CCE5FF", fill_type="solid")
                # ACMG SF cross-reference check
                contig = v.get('Contig', '')
                chr_contig = contig if contig.startswith('chr') else f'chr{contig}'
                sf_key = (chr_contig, str(v.get('Start', '')), v.get('Ref', ''), v.get('Alt', ''))
                if sf_key in acmg_sf_xref:
                    note = f"ACMG SF P/LP: {acmg_sf_xref[sf_key]}"
                    note_col = len(all_headers)
                    ws4b.cell(row=row, column=note_col, value=note)
                    ws4b.cell(row=row, column=note_col).font = Font(bold=True, color="C0392B")
                    # Highlight entire row
                    for c in range(1, note_col + 1):
                        ws4b.cell(row=row, column=c).fill = acmg_sf_alert_fill
                row += 1
        else:
            ws4b.cell(row=row, column=1, value="No Exomiser results available")
            row += 1
        row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 5: Inheritance (Slivar)
    # ════════════════════════════════════════════════════════════════════════
    ws5 = wb.create_sheet("Inheritance")
    ws5.sheet_properties.tabColor = "27AE60"
    row = 1
    inheritance_modes = ['denovo', 'recessive', 'compound_het', 'x_denovo', 'x_recessive']
    if is_per_sample_excel:
        _inh_iter = [(short_sample(s), s) for s in samples_long]
    else:
        _inh_iter = [('DeepVariant', 'dv'), ('GATK', 'gatk')]
    # Check if Slivar was run on single-sample VCFs (denovo will be 0)
    _slivar_single_sample_warn = False
    if is_per_sample_excel:
        # If proband denovo=0 but recessive>0, likely single-sample issue
        _proband_dn = _first(f'inheritance/slivar/{_proband_id}*slivar_denovo.vcf.gz') if _proband_id else None
        _proband_rec = _first(f'inheritance/slivar/{_proband_id}*slivar_recessive.vcf.gz') if _proband_id else None
        if _proband_dn and count_vcf(_proband_dn) == 0 and _proband_rec and count_vcf(_proband_rec) > 0:
            _slivar_single_sample_warn = True

    for caller_label, caller_key in _inh_iter:
        ws5.cell(row=row, column=1, value=f"Trio Inheritance ({caller_label})").font = Font(size=11, bold=True, color="27AE60")
        row += 1
        if _slivar_single_sample_warn and caller_key == _proband_id:
            ws5.cell(row=row, column=1,
                     value="⚠ 注意: Slivarがシングルサンプルで実行されたため、de novo/compound_het が検出されていない可能性があります。マルチサンプルVCFでの再実行を推奨します。"
                     ).font = Font(italic=True, color="E67E22")
            row += 1
        # Try per-mode VCFs first (new format)
        mode_counts = {}
        has_per_mode = False
        for mode in inheritance_modes:
            if is_per_sample_excel:
                vcf = _first(f'inheritance/slivar/{caller_key}*slivar_{mode}.vcf.gz')
            else:
                vcf = _first(f'inheritance/slivar/*{caller_key}*slivar_{mode}.vcf.gz')
            cnt = count_vcf(vcf)
            mode_counts[mode] = cnt
            if cnt > 0:
                has_per_mode = True
        if has_per_mode:
            summary_recs = [{'Mode': k, 'Count': v} for k, v in mode_counts.items()]
            row = write_records_to_sheet(ws5, summary_recs, start_row=row)
            row += 1
            # Write records per mode
            for mode in inheritance_modes:
                if is_per_sample_excel:
                    vcf = _first(f'inheritance/slivar/{caller_key}*slivar_{mode}.vcf.gz')
                else:
                    vcf = _first(f'inheritance/slivar/*{caller_key}*slivar_{mode}.vcf.gz')
                recs = parse_slivar_vcf(vcf, max_records=500)
                if recs:
                    ws5.cell(row=row, column=1, value=f"── {mode} ({len(recs)}) ──").font = Font(bold=True)
                    row += 1
                    row = write_records_to_sheet(ws5, recs, start_row=row)
                    row += 1
        else:
            # Fallback: combined VCF (old format)
            if is_per_sample_excel:
                vcf = _first(f'inheritance/slivar/{caller_key}*trio*.vcf.gz')
            else:
                vcf = _first(f'inheritance/slivar/*{caller_key}*trio*.vcf.gz')
            recs = parse_slivar_vcf(vcf, max_records=2000)
            mc = {}
            for rec in recs:
                for m in rec.get('Inheritance', 'unknown').split(','):
                    mc[m] = mc.get(m, 0) + 1
            if mc:
                summary_recs = [{'Mode': k, 'Count': v} for k, v in sorted(mc.items(), key=lambda x: -x[1])]
                row = write_records_to_sheet(ws5, summary_recs, start_row=row)
                row += 1
            row = write_records_to_sheet(ws5, recs, start_row=row)
            row += 1

    # ── AD / AR_Hom / AR_CompHet / XL 遺伝形式別タブ ──
    # (シングルトン版 integrated_clinical_report の AD/AR/XL タブに相当)
    try:
        _roles = {'proband': _proband_id or ''}
        for m in ped_members:
            if m['father'] == '0' and m['sex'] == 'Male':
                _roles['father'] = m['individual']
            elif m['father'] == '0' and m['sex'] == 'Female':
                _roles['mother'] = m['individual']
        _moi_specs = ([(short_sample(s), s) for s in samples_long] if is_per_sample_excel
                      else [('DV', 'dv'), ('GATK', 'gatk')])
        add_moi_sheets(wb, output_dir, _moi_specs, _roles, anchor='Inheritance')
    except Exception as _moi_err:
        print(f'  [warn] MOI sheets (AD/AR/XL) skipped: {_moi_err}')

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 6: SV Summary
    # ════════════════════════════════════════════════════════════════════════
    ws6 = wb.create_sheet("SV_Summary")
    ws6.sheet_properties.tabColor = "2980B9"
    row = 1
    # SURVIVOR merged first
    ws6.cell(row=row, column=1, value="SURVIVOR Merged SVs (consensus ≥2 callers)").font = Font(size=11, bold=True, color="2980B9")
    row += 1
    surv_vcf = os.path.join(output_dir, 'sv/survivor/merged_sv_survivor_merged.vcf.gz')
    surv_recs = parse_vcf_records(surv_vcf, max_records=1000)
    row = write_records_to_sheet(ws6, surv_recs, start_row=row)
    row += 1

    # Per-caller SVs for proband
    proband = None
    for m in ped_members:
        if m['affected'] == 'Affected' and m['father'] != '0':
            proband = m['individual']
            break
    if proband:
        for caller in ['manta', 'delly', 'smoove']:
            suffix = f'_{caller}_sv' if caller == 'manta' else f'_{caller}'
            vcf = os.path.join(output_dir, f'sv/{caller}/{proband}{suffix}.vcf.gz')
            ws6.cell(row=row, column=1, value=f"{caller.capitalize()} - {short_sample(proband)}").font = Font(size=11, bold=True)
            row += 1
            recs = parse_vcf_records(vcf, max_records=500)
            row = write_records_to_sheet(ws6, recs, start_row=row)
            row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 7: CNV Calls
    # ════════════════════════════════════════════════════════════════════════
    ws7 = wb.create_sheet("CNV_Calls")
    ws7.sheet_properties.tabColor = "1ABC9C"
    row = 1
    for s in samples_long:
        cns_files = glob.glob(os.path.join(output_dir, f'cnv/cnvkit/{s}*.call.cns'))
        if cns_files:
            ws7.cell(row=row, column=1, value=f"CNVkit - {short_sample(s)}").font = Font(size=11, bold=True, color="1ABC9C")
            row += 1
            calls = parse_cns_calls(cns_files[0])
            row = write_records_to_sheet(ws7, calls, start_row=row)
            row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 7b: CNV Rare-Impactful (Artifact Risk Tier)
    #   filter_cnv_rare_impactful.py の出力をTier別にハイライト表示
    #   LOW=報告候補 / MEDIUM=IGV確認推奨 / HIGH=MLPA等で確認 / CRITICAL=偽陽性疑い
    #   NAHRリカレント領域 (17q12, 17q21.31, 22q11.2 等) は MAPQ減点緩和済
    # ════════════════════════════════════════════════════════════════════════
    import csv as _csv_ri
    _ri_tsv_paths = []
    for s in samples_long:
        for cand in (
            os.path.join(output_dir, 'cnv/ensemble/cnv_rare_impactful.tsv'),
            os.path.join(output_dir, f'cnv/ensemble/{s}/cnv_rare_impactful.tsv'),
            os.path.join(output_dir, f'cnv_ensemble/{s}_cnv_rare_impactful.tsv'),
        ):
            if os.path.exists(cand) and cand not in _ri_tsv_paths:
                _ri_tsv_paths.append(cand)
                break
    # Fallback: any matching path under output_dir
    if not _ri_tsv_paths:
        _ri_tsv_paths = sorted(glob.glob(os.path.join(output_dir, '**/cnv_rare_impactful.tsv'), recursive=True))[:3]

    if _ri_tsv_paths:
        ws_ri = wb.create_sheet("CNV_RareImpactful")
        ws_ri.sheet_properties.tabColor = "C0392B"
        _ri_priority_cols = [
            'Sample', 'Artifact_Risk_Tier', 'Artifact_Risk_Score',
            'Region_Risk_Score', 'MAPQ_Risk_Score',
            'Priority', 'chrom', 'start', 'end', 'type', 'size_display',
            'callers', 'n_callers', 'Gene_count', 'N_HI3_genes', 'N_TS3_genes',
            'N_pLI_high_genes', 'N_OMIM_morbid', 'HI3_gene_names', 'TS3_gene_names',
            'gnomAD_SameSize_Carriers', 'ToMMo_SameSize_Carriers_min',
            'ACMG_class', 'ACMG_score',
            'MAPQ_depth_ratio', 'MAPQ20_ratio', 'pct_MAPQ60',
            'Filter_Reason', 'Priority_Reason', 'Artifact_Risk_Reasons',
        ]
        _ri_rows_all = []
        _ri_extra_cols = []
        for _tsv in _ri_tsv_paths:
            try:
                with open(_tsv) as _rf:
                    _rdr = _csv_ri.DictReader(_rf, delimiter='\t')
                    _hdrs = list(_rdr.fieldnames or [])
                    for h in _hdrs:
                        if h not in _ri_priority_cols and h not in _ri_extra_cols:
                            _ri_extra_cols.append(h)
                    # Derive sample label from path
                    _smp_lbl = os.path.basename(os.path.dirname(_tsv)) or os.path.basename(_tsv).replace('cnv_rare_impactful.tsv', '').rstrip('_-')
                    for _r in _rdr:
                        _r['Sample'] = _smp_lbl
                        _ri_rows_all.append(_r)
            except Exception as e:
                print(f'  CNV_RareImpactful read error ({_tsv}): {e}')
        _ri_headers = [h for h in _ri_priority_cols if any(h == 'Sample' or h in (r.keys()) for r in _ri_rows_all)] + _ri_extra_cols
        # Stable order
        _ri_headers = [h for h in _ri_priority_cols if h == 'Sample' or any(h in r for r in _ri_rows_all)] + _ri_extra_cols
        # Sort: tier rank, then size desc
        _tier_rank = {'LOW': 0, 'MEDIUM': 1, 'HIGH': 2, 'CRITICAL': 3}
        def _ri_size(r):
            try: return -int(r.get('size_bp', 0) or 0)
            except: return 0
        _ri_rows_all.sort(key=lambda x: (_tier_rank.get(x.get('Artifact_Risk_Tier', ''), 9), _ri_size(x)))
        # Header row
        for j, h in enumerate(_ri_headers, 1):
            c = ws_ri.cell(row=1, column=j, value=h)
            c.font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
            c.fill = PatternFill(start_color='2C3E50', end_color='2C3E50', fill_type='solid')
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
        _ri_tier_idx = (_ri_headers.index('Artifact_Risk_Tier') + 1) if 'Artifact_Risk_Tier' in _ri_headers else None
        _ri_counts = {'LOW': 0, 'MEDIUM': 0, 'HIGH': 0, 'CRITICAL': 0}
        for i, rd in enumerate(_ri_rows_all[:2000], 2):
            tier = rd.get('Artifact_Risk_Tier', '')
            _ri_counts[tier] = _ri_counts.get(tier, 0) + 1
            for j, h in enumerate(_ri_headers, 1):
                cell = ws_ri.cell(row=i, column=j, value=rd.get(h, ''))
                if _ri_tier_idx and j == _ri_tier_idx:
                    style = _ri_tier_style.get(tier, (None, None))
                    if style[0]: cell.fill = style[0]
                    if style[1]: cell.font = style[1]
        ws_ri.freeze_panes = 'A2'
        print(f'  CNV_RareImpactful sheet: {len(_ri_rows_all)} CNVs from {len(_ri_tsv_paths)} sample(s) '
              f'(LOW:{_ri_counts.get("LOW",0)} MED:{_ri_counts.get("MEDIUM",0)} '
              f'HIGH:{_ri_counts.get("HIGH",0)} CRITICAL:{_ri_counts.get("CRITICAL",0)})')

    # ── CNV_Methods: CNV解析の方法・コントロール記録 ──
    try:
        add_cnv_methods_sheet(wb, output_dir, anchor=None)
    except Exception as _cnvm_err:
        print(f'  [warn] CNV_Methods sheet skipped: {_cnvm_err}')

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 8: Repeat Expansion
    # ════════════════════════════════════════════════════════════════════════
    ws8 = wb.create_sheet("Repeat_Expansion")
    ws8.sheet_properties.tabColor = "F39C12"
    row = 1
    for s in samples_long:
        ej = os.path.join(output_dir, f'repeat/expansion_hunter/{s}_expansion_hunter.json')
        if os.path.exists(ej):
            ws8.cell(row=row, column=1, value=f"ExpansionHunter - {short_sample(s)}").font = Font(size=11, bold=True, color="F39C12")
            row += 1
            results = parse_expansion_hunter(ej)
            row = write_records_to_sheet(ws8, results, start_row=row)
            row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 9: Mosaic / mtDNA
    # ════════════════════════════════════════════════════════════════════════
    ws9 = wb.create_sheet("Mosaic_mtDNA")
    ws9.sheet_properties.tabColor = "95A5A6"
    row = 1
    ws9.cell(row=row, column=1, value="mtDNA Statistics").font = Font(size=11, bold=True)
    row += 1
    mtdna_recs = []
    for s in samples_long:
        stats_file = os.path.join(output_dir, f'mtdna/{s}_mtdna_stats.txt')
        stats = {}
        if os.path.exists(stats_file):
            with open(stats_file) as f:
                for line in f:
                    if ':' in line:
                        k, v = line.strip().split(':', 1)
                        stats[k.strip()] = v.strip()
        # Role from PED
        role = ''
        for m in ped_members:
            if m['individual'] == s:
                if m['affected'] == 'Affected' and m['father'] != '0':
                    role = 'Proband'
                elif m['sex'] == 'Male' and m['father'] == '0':
                    role = 'Father'
                elif m['sex'] == 'Female' and m['father'] == '0':
                    role = 'Mother'
                break
        mtdna_vcf = os.path.join(output_dir, f'mtdna/{s}_mtdna.vcf.gz')
        rec = OrderedDict()
        rec['Sample'] = short_sample(s)
        rec['Role'] = role
        rec['Mean_mtDNA_Coverage'] = stats.get('Mean mtDNA coverage', '')
        rec['Autosomal_Coverage'] = stats.get('Autosomal coverage', '')
        rec['mtCN'] = stats.get('mtDNA copy number', '')
        rec['Completeness_10x'] = stats.get('Genome completeness (>=10x)', '')
        rec['Heteroplasmy_Limit'] = stats.get('Heteroplasmy detection limit', '')
        rec['Haplogroup'] = stats.get('Haplogroup', '')
        rec['Haplo_Quality'] = stats.get('Haplogroup quality', '')
        rec['PASS_Variants'] = stats.get('PASS variants', '')
        rec['Total_Variants'] = stats.get('Total variants', '')
        rec['mtDNA_Variants_VCF'] = count_vcf(mtdna_vcf)
        rec['Mosaic_Variants'] = count_vcf(os.path.join(output_dir, f'mosaic/{s}_mosaic.vcf.gz'))
        mtdna_recs.append(rec)
    row = write_records_to_sheet(ws9, mtdna_recs, start_row=row)
    row += 1

    # mtDNA clinical variants (from annotated VCFs) with trio AF comparison
    ws9.cell(row=row, column=1, value="mtDNA Clinical Variants (MITOMAP / tRNA predictions)").font = Font(size=11, bold=True, color="E74C3C")
    row += 1

    # Build role mapping from PED: sample_long -> role label
    _role_map = {}  # sample_long -> 'Proband' / 'Father' / 'Mother'
    _role_short = {}  # role -> short sample name
    for m in ped_members:
        role = 'Proband' if m['affected'] == 'Affected' and m['father'] != '0' else \
               'Father' if m['sex'] == 'Male' and m['father'] == '0' else \
               'Mother' if m['sex'] == 'Female' and m['father'] == '0' else 'Other'
        _role_map[m['individual']] = role
        _role_short[role] = short_sample(m['individual'])

    # Load AF at every position from all samples' mtDNA VCFs (pos+alt -> {role: AF})
    import gzip
    _all_af = {}  # (pos, ref, alt) -> {role: af_str}
    for s in samples_long:
        role = _role_map.get(s, short_sample(s))
        for vcf_candidate in [
            os.path.join(output_dir, f'mtdna/{s}_mtdna_annotated.vcf.gz'),
            os.path.join(output_dir, f'mtdna/{s}_mtdna.vcf.gz'),
        ]:
            if os.path.exists(vcf_candidate):
                try:
                    opener = gzip.open if vcf_candidate.endswith('.gz') else open
                    with opener(vcf_candidate, 'rt') as fh:
                        for line in fh:
                            if line.startswith('#'):
                                continue
                            parts = line.strip().split('\t')
                            if len(parts) < 10:
                                continue
                            pos = parts[1]
                            ref = parts[3]
                            alts = parts[4].split(',')
                            fmt = parts[8].split(':')
                            vals = parts[9].split(':')
                            sd = dict(zip(fmt, vals))
                            af_str = sd.get('AF', '')
                            af_list = af_str.split(',') if af_str else []
                            for i, alt in enumerate(alts):
                                af_val = af_list[i] if i < len(af_list) else ''
                                key = (pos, ref, alt)
                                if key not in _all_af:
                                    _all_af[key] = {}
                                _all_af[key][role] = af_val
                except Exception:
                    pass
                break  # use first found VCF

    # Collect clinical variants from annotated VCFs (or raw VCFs with annotation INFO)
    mtdna_clin_recs = []
    _seen_keys = set()
    for s in samples_long:
        ann_vcf = os.path.join(output_dir, f'mtdna/{s}_mtdna_annotated.vcf.gz')
        if not os.path.exists(ann_vcf):
            ann_vcf = os.path.join(output_dir, f'mtdna/{s}_mtdna.vcf.gz')
        if not os.path.exists(ann_vcf):
            continue
        try:
            opener = gzip.open if ann_vcf.endswith('.gz') else open
            with opener(ann_vcf, 'rt') as fh:
                for line in fh:
                    if line.startswith('#'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) < 8:
                        continue
                    pos = parts[1]
                    ref = parts[3]
                    alt = parts[4]
                    filt = parts[6]
                    info_str = parts[7]
                    info = {}
                    for item in info_str.split(';'):
                        if '=' in item:
                            k, v = item.split('=', 1)
                            info[k] = v
                    mitomap_d = info.get('MITOMAP_DISEASE', '')
                    mitomap_s = info.get('MITOMAP_STATUS', '')
                    mitotip = info.get('mitotip_trna_prediction', '')
                    pon_trna = info.get('pon_mt_trna_prediction', '')
                    ac_hom = info.get('AC_hom', '')
                    ac_het = info.get('AC_het', '')
                    af_val = ''
                    if len(parts) > 9:
                        fmt = parts[8].split(':')
                        vals = parts[9].split(':')
                        sd = dict(zip(fmt, vals))
                        af_val = sd.get('AF', '')
                    is_clinical = bool(mitomap_d) or (mitotip and 'pathogenic' in mitotip.lower()) or (pon_trna and 'pathogenic' in pon_trna.lower())
                    if is_clinical:
                        # For multi-allelic, process each alt separately
                        for single_alt in alt.split(','):
                            key = (pos, ref, single_alt)
                            if key in _seen_keys:
                                continue
                            _seen_keys.add(key)
                            # Look up AF for all family members
                            family_af = _all_af.get(key, {})
                            proband_af = family_af.get('Proband', '-')
                            father_af = family_af.get('Father', '-')
                            mother_af = family_af.get('Mother', '-')
                            rec = OrderedDict([
                                ('Sample', short_sample(s)),
                                ('Variant', f'm.{pos}{ref}>{single_alt}'),
                                ('AF', af_val),
                                (f'Proband({_role_short.get("Proband","")})_AF', proband_af if proband_af else '-'),
                                (f'Father({_role_short.get("Father","")})_AF', father_af if father_af else '-'),
                                (f'Mother({_role_short.get("Mother","")})_AF', mother_af if mother_af else '-'),
                                ('Filter', filt),
                                ('MITOMAP_Disease', mitomap_d if mitomap_d else '-'),
                                ('MITOMAP_Status', mitomap_s if mitomap_s else '-'),
                                ('MitoTIP', mitotip if mitotip else '-'),
                                ('PON_mt_tRNA', pon_trna if pon_trna else '-'),
                                ('gnomAD_AC_hom', ac_hom if ac_hom else '-'),
                                ('gnomAD_AC_het', ac_het if ac_het else '-'),
                            ])
                            mtdna_clin_recs.append(rec)
        except Exception:
            pass
    if mtdna_clin_recs:
        row = write_records_to_sheet(ws9, mtdna_clin_recs, start_row=row)
        # Highlight clinical rows: MITOMAP = red, tRNA pathogenic = orange
        mitomap_fill = PatternFill(start_color='FDEDEC', end_color='FDEDEC', fill_type='solid')  # light red
        trna_fill = PatternFill(start_color='FEF9E7', end_color='FEF9E7', fill_type='solid')     # light yellow
        ncols = len(mtdna_clin_recs[0])
        for r_idx, rec in zip(range(row - len(mtdna_clin_recs), row), mtdna_clin_recs):
            fill = None
            if rec.get('MITOMAP_Disease', '-') not in ('-', ''):
                fill = mitomap_fill
            elif 'pathogenic' in str(rec.get('PON_mt_tRNA', '')).lower() and 'benign' not in str(rec.get('PON_mt_tRNA', '')).lower():
                fill = trna_fill
            elif 'pathogenic' in str(rec.get('MitoTIP', '')).lower() and 'benign' not in str(rec.get('MitoTIP', '')).lower():
                fill = trna_fill
            if fill:
                for c in range(1, ncols + 1):
                    ws9.cell(row=r_idx, column=c).fill = fill
    else:
        ws9.cell(row=row, column=1, value="(MITOMAP/tRNA病原性予測なし)").font = Font(italic=True, color="999999")
    row += 2

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 10: ACMG SF (from report TSV - includes all ACMG gene variants)
    # ════════════════════════════════════════════════════════════════════════
    ws10 = wb.create_sheet("ACMG_SF")
    ws10.sheet_properties.tabColor = "C0392B"
    row = 1
    plp_fill = PatternFill(start_color='FDEDEC', end_color='FDEDEC', fill_type='solid')
    plp_font = Font(bold=True, color="C0392B")

    # ── ACMG SF v3.3 チェックリスト (84遺伝子 × 該当/非該当) ──
    # 判定ソース: ①acmg_sf レポートTSVのP/LP ②ClinVar P/LP VCF (CSQ SYMBOL +
    # proband GT)。旧リスト(v3.2相当)で抽出されたランでも、②が全ゲノム対象なので
    # v3.3 追加遺伝子 (ABCD1/CYP27A1/PLN 等) の P/LP を取りこぼさない。
    def _clnsig_is_plp(sig):
        s = (sig or '').lower()
        return ('pathogenic' in s and 'benign' not in s and
                'conflicting' not in s and 'uncertain' not in s)

    _sf_hits = {}  # gene -> list of {variant, gt, source, clnsig}
    # ① acmg_sf レポートTSV (P/LPのみ)
    _sf_tsv_pats = ([f'acmg_sf/{s}_acmg_sf_report.tsv' for s in samples_long]
                    if is_per_sample_excel else
                    ['acmg_sf/*dv*_report.tsv', 'acmg_sf/*gatk*_report.tsv'])
    for _pat in _sf_tsv_pats:
        for _plp in parse_acmg_sf_plp(_first(_pat)):
            g = _plp.get('GENE', '')
            if g:
                _sf_hits.setdefault(g, []).append({
                    'variant': f"{_plp.get('CHROM','')}:{_plp.get('POS','')} {_plp.get('REF','')}>{_plp.get('ALT','')}",
                    'gt': '', 'source': 'ACMG_SF', 'clnsig': _plp.get('CLINVAR', '')})
    # ② ClinVar P/LP VCF (proband GT が alt を持つもののみ)
    _sf_clinvar_pats = ([f'clinvar/{s}*PLP*.vcf.gz' for s in samples_long]
                        if is_per_sample_excel else
                        ['clinvar/*dv*PLP*.vcf.gz', 'clinvar/*gatk*PLP*.vcf.gz'])
    for _pat in _sf_clinvar_pats:
        for rec in parse_slivar_vcf_moi(_first(_pat), max_records=5000):
            g = rec.get('GENE', '')
            gt = rec.get(f'GT::{_proband_id}', '') if _proband_id else ''
            if not g:
                continue
            # PLP VCF は上流で P/LP 抽出済み — CLNSIG が INFO に残っていない場合
            # (空) は P/LP として受け入れ、残っている場合のみ再検証する
            _sig = rec.get('ClinVar', '')
            if _sig and not _clnsig_is_plp(_sig):
                continue
            if gt and not any(ch in gt for ch in '123456789'):
                continue  # probandが変異アリルを持たない
            key = f"{rec['CHROM']}:{rec['POS']} {rec['REF']}>{rec['ALT']}"
            if not any(h['variant'] == key for h in _sf_hits.get(g, [])):
                _sf_hits.setdefault(g, []).append({
                    'variant': key, 'gt': gt, 'source': 'ClinVar_PLP',
                    'clnsig': rec.get('ClinVar', '')})

    ws10.cell(row=row, column=1,
              value="ACMG SF v3.3 チェックリスト (84遺伝子; Lee et al. Genet Med 2025;27:101454)"
              ).font = Font(size=12, bold=True, color="C0392B")
    row += 1
    ws10.cell(row=row, column=1,
              value="該当 = proband に ClinVar P/LP バリアントあり。※印遺伝子は2バリアント(またはホモ)で報告対象 — "
                    "単一ヘテロは『保因(報告対象外)』。HFE は p.C282Y ホモのみ報告対象。"
              ).font = Font(size=9, italic=True, color="7F8C8D")
    row += 1
    _cl_headers = ['Gene', 'カテゴリ', 'Condition', 'MOI', '報告条件', '判定', 'P/LP検出', '検出バリアント (GT)']
    for col, h in enumerate(_cl_headers, 1):
        ws10.cell(row=row, column=col, value=h)
    style_header_row(ws10, row, len(_cl_headers))
    row += 1
    _n_hit = 0
    for gene, cat, cond, moi, biallelic in ACMG_SF_V33:
        hits = _sf_hits.get(gene, [])
        n = len(hits)
        if n == 0:
            verdict = '非該当'
        elif biallelic:
            _hom = any(h['gt'] and h['gt'].replace('|', '/') in ('1/1',) for h in hits)
            verdict = '該当(要確認)' if (n >= 2 or _hom) else '保因(単一ヘテロ)'
        else:
            verdict = '該当(要確認)'
        if verdict.startswith('該当'):
            _n_hit += 1
        detail = '; '.join(f"{h['variant']}" + (f" [{h['gt']}]" if h['gt'] else '') for h in hits[:3])
        vals = [gene, cat, cond, moi, '2変異/ホモで報告' if biallelic else 'P/LP 1変異で報告',
                verdict, n if n else '', detail]
        for col, val in enumerate(vals, 1):
            cell = ws10.cell(row=row, column=col, value=val)
            cell.border = THIN_BORDER
            if verdict.startswith('該当'):
                cell.fill = plp_fill
                if col == 6:
                    cell.font = plp_font
            elif verdict.startswith('保因'):
                cell.fill = PatternFill(start_color='FEF9E7', end_color='FEF9E7', fill_type='solid')
        row += 1
    ws10.cell(row=row, column=1,
              value=f"該当(要確認): {_n_hit} / 84 遺伝子 — 該当行は原本VCF/IGVでの確認と遺伝カウンセリング対応を推奨"
              ).font = Font(size=10, bold=True)
    row += 2
    for col, w in enumerate([10, 9, 44, 7, 16, 15, 9, 46], 1):
        ws10.column_dimensions[get_column_letter(col)].width = w
    ws10.freeze_panes = 'A4'

    def _read_acmg_tsv(tsv_path):
        recs = []
        if not tsv_path or not os.path.exists(tsv_path):
            return recs
        with open(tsv_path) as f:
            headers = None
            for line in f:
                if line.startswith('#'):
                    continue
                if headers is None:
                    headers = line.strip().split('\t')
                    continue
                parts = line.strip().split('\t')
                rec = {}
                for i, h in enumerate(headers):
                    rec[h] = parts[i] if i < len(parts) else ''
                clinsig = rec.get('CLINVAR', '').lower()
                if clinsig and 'benign' not in clinsig:
                    recs.append(rec)
        return recs

    def _load_acmg_recs(label, tsv_pattern, vcf_pattern):
        """Load ACMG SF records: prefer VCF (full annotations) over TSV (basic)"""
        vcf = _first(vcf_pattern)
        if vcf:
            return parse_vcf_records(vcf, max_records=2000)
        tsv = _first(tsv_pattern)
        return _read_acmg_tsv(tsv)

    if is_per_sample_excel:
        for s in samples_long:
            role = 'Proband'
            for m in ped_members:
                if m['individual'] == s:
                    role = 'Proband' if m.get('affected') == 'Affected' and m.get('father', '0') != '0' else \
                           ('Father' if m.get('sex') == 'Male' and m.get('father', '0') == '0' else 'Mother')
                    break
            ws10.cell(row=row, column=1, value=f"ACMG 二次的所見 ({role}: {s})").font = Font(size=11, bold=True, color="C0392B")
            row += 1
            acmg_recs = _load_acmg_recs(s, f'acmg_sf/{s}_acmg_sf_report.tsv', f'acmg_sf/{s}_acmg_sf.vcf.gz')
            if not acmg_recs:
                ws10.cell(row=row, column=1, value="(P/LP・VUSバリアントなし — 全て Benign)").font = Font(italic=True, color="999999")
                row += 2
                continue
            start_row = row
            row = write_records_to_sheet(ws10, acmg_recs, start_row=row)
            # Highlight P/LP rows
            for r_idx, rec in zip(range(start_row + 1, row), acmg_recs):
                clinsig = (rec.get('CLINVAR', '') or rec.get('ClinVar_CLNSIG', '') or rec.get('CLNSIG', '')).lower()
                if 'pathogenic' in clinsig and 'benign' not in clinsig and 'conflicting' not in clinsig and 'uncertain' not in clinsig:
                    for c in range(1, len(list(acmg_recs[0].keys())) + 2):
                        ws10.cell(row=r_idx, column=c).fill = plp_fill
                        ws10.cell(row=r_idx, column=c).font = plp_font
            row += 1
    else:
        for caller_label, tsv_pat, vcf_pat in [
                ('DeepVariant', 'acmg_sf/*dv*_report.tsv', 'acmg_sf/*dv*_acmg_sf.vcf.gz'),
                ('GATK', 'acmg_sf/*gatk*_report.tsv', 'acmg_sf/*gatk*_acmg_sf.vcf.gz')]:
            ws10.cell(row=row, column=1, value=f"ACMG 二次的所見 ({caller_label})").font = Font(size=11, bold=True, color="C0392B")
            row += 1
            acmg_recs = _load_acmg_recs(caller_label, tsv_pat, vcf_pat)
            if not acmg_recs:
                ws10.cell(row=row, column=1, value=f"(P/LP・VUSバリアントなし — {caller_label})").font = Font(italic=True, color="999999")
                row += 2
                continue
            start_row = row
            row = write_records_to_sheet(ws10, acmg_recs, start_row=row)
            for r_idx, rec in zip(range(start_row + 1, row), acmg_recs):
                clinsig = (rec.get('CLINVAR', '') or rec.get('ClinVar_CLNSIG', '') or rec.get('CLNSIG', '')).lower()
                if 'pathogenic' in clinsig and 'benign' not in clinsig and 'conflicting' not in clinsig and 'uncertain' not in clinsig:
                    for c in range(1, len(list(acmg_recs[0].keys())) + 2):
                        ws10.cell(row=r_idx, column=c).fill = plp_fill
                        ws10.cell(row=r_idx, column=c).font = plp_font
            row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 11: VUS Watchlist
    # ════════════════════════════════════════════════════════════════════════
    ws11 = wb.create_sheet("VUS_Watchlist")
    ws11.sheet_properties.tabColor = "F39C12"
    row = 1

    def _read_vus_tsv(tsv_path):
        recs = []
        if not tsv_path or not os.path.exists(tsv_path):
            return recs
        with open(tsv_path) as f:
            headers = None
            for line in f:
                if line.startswith('#'):
                    continue
                if headers is None:
                    headers = line.strip().split('\t')
                    continue
                parts = line.strip().split('\t')
                rec = {}
                for i, h in enumerate(headers):
                    rec[h] = parts[i] if i < len(parts) else ''
                recs.append(rec)
        return recs

    def _load_vus_recs(label, tsv_pattern, vcf_pattern):
        """Load VUS records: prefer VCF (full annotations) over TSV (basic)"""
        vcf = _first(vcf_pattern)
        if vcf:
            return parse_vcf_records(vcf, max_records=2000)
        tsv = _first(tsv_pattern)
        return _read_vus_tsv(tsv)

    if is_per_sample_excel:
        for s in samples_long:
            role = 'Proband'
            for m in ped_members:
                if m['individual'] == s:
                    role = 'Proband' if m.get('affected') == 'Affected' and m.get('father', '0') != '0' else \
                           ('Father' if m.get('sex') == 'Male' and m.get('father', '0') == '0' else 'Mother')
                    break
            ws11.cell(row=row, column=1, value=f"VUS Watchlist ({role}: {s})").font = Font(size=11, bold=True, color="F39C12")
            row += 1
            vus_recs = _load_vus_recs(s, f'vus_watchlist/{s}_vus_watchlist.tsv', f'vus_watchlist/{s}_vus_watchlist.vcf.gz')
            if not vus_recs:
                ws11.cell(row=row, column=1, value="(VUSバリアントなし)").font = Font(italic=True, color="999999")
                row += 2
                continue
            row = write_records_to_sheet(ws11, vus_recs, start_row=row)
            row += 1
    else:
        for caller_label, tsv_pat, vcf_pat in [
                ('DeepVariant', 'vus_watchlist/*dv*watchlist.tsv', 'vus_watchlist/*dv*watchlist.vcf.gz'),
                ('GATK', 'vus_watchlist/*gatk*watchlist.tsv', 'vus_watchlist/*gatk*watchlist.vcf.gz')]:
            ws11.cell(row=row, column=1, value=f"VUS Watchlist ({caller_label})").font = Font(size=11, bold=True, color="F39C12")
            row += 1
            vus_recs = _load_vus_recs(caller_label, tsv_pat, vcf_pat)
            if not vus_recs:
                ws11.cell(row=row, column=1, value="(VUSバリアントなし)").font = Font(italic=True, color="999999")
                row += 2
                continue
            row = write_records_to_sheet(ws11, vus_recs, start_row=row)
            row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Sheet 0: SNV_Priority (inserted at front)
    # ════════════════════════════════════════════════════════════════════════
    ws_snv = wb.create_sheet("SNV_Priority")
    ws_snv.sheet_properties.tabColor = "C0392B"

    # --- Collect data from all SNV sources ---
    # Use proband data only (primary clinical focus)
    _snv_merged = {}  # key=(chrom, pos, ref, alt) -> merged dict

    # 1. Exomiser variants (richest data source)
    if is_per_sample_excel and _proband_id:
        _exo_tsv = _first(f'exomiser/{_proband_id}*variants.tsv')
    else:
        _exo_tsv = _first('exomiser/*dv*variants.tsv')
    for v in parse_exomiser_variants(_exo_tsv, top_n=500):
        contig = v.get('Contig', '')
        chrom = contig if contig.startswith('chr') else f'chr{contig}'
        key = (chrom, str(v.get('Start', '')), v.get('Ref', ''), v.get('Alt', ''))
        _snv_merged[key] = {
            'Chr': chrom, 'Pos': v.get('Start', ''), 'Ref': v.get('Ref', ''), 'Alt': v.get('Alt', ''),
            'Gene': v.get('Gene', ''), 'HGVS': v.get('HGVS', ''),
            'Consequence': v.get('Functional_Class', ''),
            'ClinVar': v.get('ClinVar', ''), 'ACMG': v.get('ACMG', ''),
            'ACMG_Evidence': v.get('ACMG_Evidence', ''),
            'Disease': v.get('Disease_Name', ''),
            'Exomiser_Score': v.get('Combined_Score', ''),
            'Exomiser_Rank': v.get('Rank', ''),
            'Max_Freq': v.get('Max_Freq', ''),
            'Contributing': v.get('Contributing', '0'),
            'Proband_GT': v.get('Genotype', ''),
            'Father_GT': '', 'Mother_GT': '',
            'Inheritance': '', 'ACMG_SF': '',
            '_source': 'exomiser',
        }

    # 2. ClinVar P/LP variants (merge DV + GATK)
    _cv_vcfs = []
    if is_per_sample_excel and _proband_id:
        _cv_vcfs = [_first(f'clinvar/{_proband_id}*PLP*.vcf.gz')]
    else:
        _cv_vcfs = [_first('clinvar/*dv*PLP*.vcf.gz'), _first('clinvar/*gatk*PLP*.vcf.gz')]
    _all_cv_recs = []
    for _cv_vcf in _cv_vcfs:
        _all_cv_recs.extend(parse_vcf_records(_cv_vcf, max_records=200))
    # Deduplicate by (CHROM, POS, REF, ALT)
    _cv_seen = set()
    _cv_deduped = []
    for v in _all_cv_recs:
        _ck = (v.get('CHROM', ''), v.get('POS', ''), v.get('REF', ''), v.get('ALT', ''))
        if _ck not in _cv_seen:
            _cv_seen.add(_ck)
            _cv_deduped.append(v)
    for v in _cv_deduped:
        chrom = v.get('CHROM', '')
        key = (chrom, str(v.get('POS', '')), v.get('REF', ''), v.get('ALT', ''))
        if key in _snv_merged:
            # Supplement existing record
            if v.get('CLNSIG'):
                _snv_merged[key]['ClinVar'] = v['CLNSIG']
            if v.get('ClinVar_CLNREVSTAT'):
                _snv_merged[key]['ClinVar_CLNREVSTAT'] = v['ClinVar_CLNREVSTAT']
            if not _snv_merged[key]['Gene'] and v.get('GENE'):
                _snv_merged[key]['Gene'] = v['GENE']
            # Propagate DP/AB/scores if missing
            for _fld in ['DP', 'AB', 'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
                         'SpliceAI_max', 'HGMD_CLASS', 'popEVE_score']:
                if not _snv_merged[key].get(_fld) and v.get(_fld):
                    _snv_merged[key][_fld] = v[_fld]
        else:
            # New record from ClinVar
            gt_cols = {k: v2 for k, v2 in v.items() if k.startswith('GT_')}
            proband_gt = ''
            father_gt = ''
            mother_gt = ''
            for col_name, gt_val in gt_cols.items():
                sample = col_name[3:]
                for m in ped_members:
                    if m['individual'] == sample:
                        if m['affected'] == 'Affected' and m['father'] != '0':
                            proband_gt = gt_val
                        elif m['sex'] == 'Male' and m['father'] == '0':
                            father_gt = gt_val
                        elif m['sex'] == 'Female' and m['father'] == '0':
                            mother_gt = gt_val
            _snv_merged[key] = {
                'Chr': chrom, 'Pos': v.get('POS', ''), 'Ref': v.get('REF', ''), 'Alt': v.get('ALT', ''),
                'Gene': v.get('GENE', ''), 'HGVS': '',
                'Consequence': v.get('CONSEQUENCE', ''),
                'ClinVar': v.get('CLNSIG', ''), 'ClinVar_CLNREVSTAT': v.get('ClinVar_CLNREVSTAT', ''),
                'ACMG': '', 'ACMG_Evidence': '',
                'Disease': '', 'Exomiser_Score': '', 'Exomiser_Rank': '',
                'Max_Freq': '', 'Contributing': '',
                'Proband_GT': proband_gt, 'Father_GT': father_gt, 'Mother_GT': mother_gt,
                'Inheritance': '', 'ACMG_SF': '',
                'DP': v.get('DP', ''), 'AB': v.get('AB', ''),
                'REVEL_score': v.get('REVEL_score', ''), 'CADD_phred': v.get('CADD_phred', ''),
                'AlphaMissense_score': v.get('AlphaMissense_score', ''),
                'SpliceAI_max': v.get('SpliceAI_max', ''), 'HGMD_CLASS': v.get('HGMD_CLASS', ''),
                '_source': 'clinvar',
            }

    # 3. Slivar inheritance (de novo, compound_het, recessive)
    _slivar_lookup = {}  # (chrom, pos, ref, alt) -> {inheritance, GTs}
    slivar_modes_to_scan = ['denovo', 'recessive', 'compound_het', 'x_denovo', 'x_recessive']
    for mode in slivar_modes_to_scan:
        if is_per_sample_excel and _proband_id:
            slivar_vcf = _first(f'inheritance/slivar/{_proband_id}*slivar_{mode}.vcf.gz')
        else:
            slivar_vcf = _first(f'inheritance/slivar/*dv*slivar_{mode}.vcf.gz')
        if not slivar_vcf:
            # Fallback: combined VCF
            if is_per_sample_excel and _proband_id:
                slivar_vcf = _first(f'inheritance/slivar/{_proband_id}*trio*.vcf.gz')
            else:
                slivar_vcf = _first(f'inheritance/slivar/*dv*trio*.vcf.gz')
        for v in parse_slivar_vcf(slivar_vcf, max_records=2000):
            chrom = v.get('CHROM', '')
            key = (chrom, str(v.get('POS', '')), v.get('REF', ''), v.get('ALT', ''))
            inh = v.get('Inheritance', '')
            if key not in _slivar_lookup:
                gt_cols = {k: v2 for k, v2 in v.items() if k.startswith('GT_')}
                proband_gt = father_gt = mother_gt = ''
                for col_name, gt_val in gt_cols.items():
                    sample = col_name[3:]
                    for m in ped_members:
                        if m['individual'] == sample:
                            if m['affected'] == 'Affected' and m['father'] != '0':
                                proband_gt = gt_val
                            elif m['sex'] == 'Male' and m['father'] == '0':
                                father_gt = gt_val
                            elif m['sex'] == 'Female' and m['father'] == '0':
                                mother_gt = gt_val
                _slivar_lookup[key] = {'Inheritance': inh, 'Proband_GT': proband_gt,
                                       'Father_GT': father_gt, 'Mother_GT': mother_gt,
                                       'Gene': v.get('GENE', ''), 'Consequence': v.get('CONSEQUENCE', '')}
            else:
                # Append inheritance mode if new
                existing = _slivar_lookup[key]['Inheritance']
                if inh and inh not in existing:
                    _slivar_lookup[key]['Inheritance'] = f"{existing},{inh}" if existing else inh

    # Merge Slivar data into _snv_merged
    for key, sl in _slivar_lookup.items():
        if key in _snv_merged:
            if sl['Inheritance']:
                _snv_merged[key]['Inheritance'] = sl['Inheritance']
            if sl['Proband_GT'] and not _snv_merged[key]['Proband_GT']:
                _snv_merged[key]['Proband_GT'] = sl['Proband_GT']
            if sl['Father_GT']:
                _snv_merged[key]['Father_GT'] = sl['Father_GT']
            if sl['Mother_GT']:
                _snv_merged[key]['Mother_GT'] = sl['Mother_GT']
        else:
            # Add Slivar-only variants (de novo etc not in Exomiser/ClinVar)
            _snv_merged[key] = {
                'Chr': key[0], 'Pos': key[1], 'Ref': key[2], 'Alt': key[3],
                'Gene': sl['Gene'], 'HGVS': '', 'Consequence': sl['Consequence'],
                'ClinVar': '', 'ACMG': '', 'ACMG_Evidence': '',
                'Disease': '', 'Exomiser_Score': '', 'Exomiser_Rank': '',
                'Max_Freq': '', 'Contributing': '',
                'Proband_GT': sl['Proband_GT'], 'Father_GT': sl['Father_GT'], 'Mother_GT': sl['Mother_GT'],
                'Inheritance': sl['Inheritance'], 'ACMG_SF': '',
                '_source': 'slivar',
            }

    # 4. ACMG SF flag
    _acmg_sf_keys = set()
    if is_per_sample_excel:
        for s in samples_long:
            sf_tsv = _first(f'acmg_sf/{s}_acmg_sf_report.tsv')
            for plp in parse_acmg_sf_plp(sf_tsv):
                sf_key = (plp.get('CHROM', ''), plp.get('POS', ''), plp.get('REF', ''), plp.get('ALT', ''))
                _acmg_sf_keys.add(sf_key)
    for key in _acmg_sf_keys:
        if key in _snv_merged:
            _snv_merged[key]['ACMG_SF'] = 'Yes'

    # 5. Enrich with DP/AB/prediction scores from VEP-annotated VCF
    # Use targeted bcftools query for speed (VEP VCF can be 100K+ records)
    _quality_fields = ['DP', 'AB', 'REVEL_score', 'CADD_phred', 'AlphaMissense_score',
                       'SpliceAI_max', 'HGMD_CLASS', 'popEVE_score']
    _vep_vcf = None
    if is_per_sample_excel and _proband_id:
        _vep_vcf = _first(f'annotation/vep/{_proband_id}*vep*.vcf.gz')
    if not _vep_vcf:
        _vep_vcf = _first('annotation/vep/*dv*vep*.vcf.gz')
    if _vep_vcf and _snv_merged:
        # Build regions list from merged variants
        _regions = []
        for (chrom, pos, ref, alt) in _snv_merged.keys():
            if chrom and pos:
                _regions.append(f'{chrom}:{pos}-{pos}')
        if _regions:
            # Query in batches via bcftools to get DP/AD + CSQ for target positions
            import subprocess, tempfile
            _vep_lookup = {}
            _BATCH = 500
            for _bi in range(0, len(_regions), _BATCH):
                _batch_regions = _regions[_bi:_bi + _BATCH]
                _regions_str = ','.join(_batch_regions)
                try:
                    _recs = parse_vcf_records_from_regions(_vep_vcf, _batch_regions)
                    for vr in _recs:
                        vk = (vr.get('CHROM', ''), str(vr.get('POS', '')),
                              vr.get('REF', ''), vr.get('ALT', ''))
                        _vep_lookup[vk] = vr
                except Exception:
                    pass
            for key, merged in _snv_merged.items():
                if key in _vep_lookup:
                    vr = _vep_lookup[key]
                    for fld in _quality_fields:
                        if not merged.get(fld) and vr.get(fld):
                            merged[fld] = vr[fld]
                    # Fill Proband_GT from VCF if missing
                    if not merged.get('Proband_GT'):
                        for gt_key in [k for k in vr if k.startswith('GT_')]:
                            merged['Proband_GT'] = vr[gt_key]
                            break

    # --- Calculate Priority Score ---
    HIGH_IMPACT_TERMS = {'frameshift_variant', 'stop_gained', 'splice_donor_variant',
                         'splice_acceptor_variant', 'stop_lost', 'start_lost',
                         'FRAMESHIFT', 'STOP_GAINED', 'SPLICE_DONOR', 'SPLICE_ACCEPTOR',
                         'NONSENSE', 'frameshift', 'nonsense'}
    for key, rec in _snv_merged.items():
        score = 0
        clinvar = rec.get('ClinVar', '').lower().replace(' ', '_')
        # ClinVar review status: multiple_submitters(★2)=高信頼, single(★1)=中, no_assertion(★0)=低
        _revstat = rec.get('ClinVar_CLNREVSTAT', '').lower().replace('&', ' ')
        _is_multi = 'multiple_submitters' in _revstat or 'expert_panel' in _revstat or 'practice_guideline' in _revstat
        _is_single = 'single_submitter' in _revstat
        # _is_no_assertion = neither multi nor single (no_assertion_criteria_provided or empty)
        if 'pathogenic' in clinvar and 'likely' not in clinvar and 'benign' not in clinvar and 'conflicting' not in clinvar:
            if _is_multi:
                score += 5   # ★2+: 多施設一致 Pathogenic
            elif _is_single:
                score += 3   # ★1: 単施設 Pathogenic
            else:
                score += 1   # ★0: 基準なし
        elif 'likely_pathogenic' in clinvar:
            if _is_multi:
                score += 4   # ★2+: 多施設一致 Likely Pathogenic
            elif _is_single:
                score += 2   # ★1: 単施設 Likely Pathogenic
            else:
                score += 1   # ★0: 基準なし
        acmg = rec.get('ACMG', '')
        if acmg == 'PATHOGENIC':
            score += 4
        elif acmg == 'LIKELY_PATHOGENIC':
            score += 3
        if rec.get('ACMG_SF') == 'Yes':
            score += 3
        inh = rec.get('Inheritance', '').lower()
        if 'denovo' in inh:
            score += 3
        consequence = rec.get('Consequence', '')
        if any(t in consequence for t in HIGH_IMPACT_TERMS):
            score += 2
        if 'compound_het' in inh or 'recessive' in inh:
            score += 2
        try:
            _exo_s = float(rec.get('Exomiser_Score', 0))
            if _exo_s >= 0.9:
                score += 5   # Exomiser top hit
            elif _exo_s >= 0.8:
                score += 4
            elif _exo_s >= 0.6:
                score += 3
            elif _exo_s >= 0.4:
                score += 2
            elif _exo_s >= 0.2:
                score += 1
        except (ValueError, TypeError):
            pass
        if rec.get('Contributing', '') == '1':
            score += 2
        rec['Priority'] = score

    # --- Sort by priority descending, then by Exomiser rank ---
    sorted_variants = sorted(_snv_merged.values(), key=lambda r: (
        -r.get('Priority', 0),
        int(r.get('Exomiser_Rank', '9999') or '9999'),
    ))

    # Filter: only include variants with Priority >= 1
    sorted_variants = [v for v in sorted_variants if v.get('Priority', 0) >= 1]

    # --- Write to sheet ---
    snv_columns = ['Priority', 'Gene', 'HGVS', 'Consequence',
                   'Proband_GT', 'DP', 'AB',   # Quality metrics right after variant info
                   'ClinVar', 'ACMG', 'ACMG_Evidence', 'Inheritance',
                   'Father_GT', 'Mother_GT',
                   'REVEL_score', 'CADD_phred', 'AlphaMissense_score', 'SpliceAI_max',
                   'HGMD_CLASS',
                   'Disease', 'Exomiser_Score', 'Max_Freq', 'ACMG_SF',
                   'Chr', 'Pos', 'Ref', 'Alt']
    snv_row = 1
    ws_snv.cell(row=snv_row, column=1,
                value=f"SNV Priority Report - {family_id}").font = Font(size=14, bold=True, color="C0392B")
    snv_row += 1
    ws_snv.cell(row=snv_row, column=1,
                value=f"ClinVar P/LP + Exomiser ACMG + Slivar遺伝形式 + ACMG SF を統合、Priority Score降順").font = Font(size=10, italic=True, color="555555")
    snv_row += 1
    ws_snv.cell(row=snv_row, column=1,
                value=f"Total: {len(sorted_variants)} prioritized variants").font = Font(size=10, color="555555")
    snv_row += 1

    if sorted_variants:
        # Header
        for ci, h in enumerate(snv_columns, 1):
            cell = ws_snv.cell(row=snv_row, column=ci, value=h)
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill(start_color="C0392B", end_color="C0392B", fill_type="solid")
            cell.alignment = Alignment(horizontal="center", vertical="center")
            cell.border = THIN_BORDER
        snv_row += 1

        # Priority color fills
        _fill_high = PatternFill(start_color="FADBD8", end_color="FADBD8", fill_type="solid")
        _fill_med = PatternFill(start_color="FFE0CC", end_color="FFE0CC", fill_type="solid")
        _fill_low = PatternFill(start_color="FFF9C4", end_color="FFF9C4", fill_type="solid")
        _fill_sf = PatternFill(start_color="FDEDEC", end_color="FDEDEC", fill_type="solid")

        for v in sorted_variants:
            for ci, h in enumerate(snv_columns, 1):
                val = v.get(h, '')
                if h == 'Priority':
                    val = v.get('Priority', 0)
                cell = ws_snv.cell(row=snv_row, column=ci, value=val)
                cell.border = THIN_BORDER
            # Row coloring by priority
            priority = v.get('Priority', 0)
            if priority >= 7:
                row_fill = _fill_high
            elif priority >= 5:
                row_fill = _fill_med
            elif priority >= 3:
                row_fill = _fill_low
            else:
                row_fill = None
            # ACMG SF override
            if v.get('ACMG_SF') == 'Yes':
                row_fill = _fill_sf
            if row_fill:
                for ci in range(1, len(snv_columns) + 1):
                    ws_snv.cell(row=snv_row, column=ci).fill = row_fill
            snv_row += 1

        # Auto-width
        for ci, h in enumerate(snv_columns, 1):
            max_len = len(h)
            for r in range(5, min(25, snv_row)):
                val = ws_snv.cell(row=r, column=ci).value
                if val:
                    max_len = max(max_len, min(len(str(val)), 50))
            ws_snv.column_dimensions[get_column_letter(ci)].width = max_len + 3
    else:
        ws_snv.cell(row=snv_row, column=1, value="No prioritized variants found")
        snv_row += 1

    # ════════════════════════════════════════════════════════════════════════
    # Selected sheet: auto-collects ✓ checked rows via FILTER formula
    # ════════════════════════════════════════════════════════════════════════
    ws_sel = wb.create_sheet("Selected")
    ws_sel.sheet_properties.tabColor = "27AE60"
    # Title and instructions
    ws_sel.cell(row=1, column=1, value="Selected Variants").font = Font(
        name="Arial", size=14, bold=True, color="27AE60")
    ws_sel.cell(row=2, column=1, value=(
        "Variant_Findings シートの ✓ 列に何か入力 → 以下のいずれかの方法で更新"
    )).font = Font(size=10, italic=True, color="7F8C8D")
    ws_sel.cell(row=3, column=1, value=(
        "方法A (自動): ターミナルで watch_report.py を起動 → "
        "LibreOffice で保存するだけで自動更新 (更新後 Edit > Reload)"
    )).font = Font(size=9, color="3498DB")
    ws_sel.cell(row=4, column=1, value=(
        f"  python3 /home/user/NGS/scripts/watch_report.py {output_path}"
    )).font = Font(size=9, color="2980B9")
    ws_sel.cell(row=5, column=1, value=(
        "方法B (マクロ): Tools > Macros > My Macros > refresh_selected_macro > refresh_selected"
    )).font = Font(size=9, color="3498DB")
    ws_sel.cell(row=6, column=1, value=(
        f"方法C (手動): python3 /home/user/NGS/scripts/refresh_selected.py {output_path}"
    )).font = Font(size=9, color="3498DB")
    ws_sel.cell(row=8, column=1, value=(
        "← Variant_Findings シートでチェック後、上記いずれかの方法で更新するとここに表示されます"
    )).font = Font(size=11, color="95A5A6")
    ws_sel.column_dimensions['A'].width = 120

    # Move Selected to first, SNV_Priority to first (pushes Selected to second)
    _n_sheets = len(wb.sheetnames)
    _sel_idx = wb.sheetnames.index("Selected")
    wb.move_sheet("Selected", offset=-_sel_idx)
    _snv_idx = wb.sheetnames.index("SNV_Priority")
    wb.move_sheet("SNV_Priority", offset=-_snv_idx)

    # Save
    wb.save(output_path)
    print(f"Excel saved: {output_path}")
    return wb


def generate_dashboard_html(output_dir, html_path):
    """Generate HTML dashboard linking to all reports"""
    timestamp = datetime.now().strftime('%Y-%m-%d %H:%M:%S')

    # Collect counts
    def _first(pattern):
        m = glob.glob(os.path.join(output_dir, pattern))
        return m[0] if m else ''

    ped_files = glob.glob(os.path.join(output_dir, '*.ped'))
    ped_members = read_ped(ped_files[0]) if ped_files else []
    family_id = ped_members[0]['family'] if ped_members else 'Unknown'

    samples_long = sorted(glob.glob(os.path.join(output_dir, 'alignment', '*.bam')))
    samples_long = [os.path.basename(s).replace('.bam', '') for s in samples_long]

    # Detect per-sample mode (VCF_TRIO) vs joint mode
    has_joint_dash = bool(glob.glob(os.path.join(output_dir, 'clinvar/joint_*')) or
                         glob.glob(os.path.join(output_dir, 'excel/joint_*')))
    is_per_sample_dash = not has_joint_dash

    # Identify proband name for per-sample mode
    proband_dash = None
    for m in ped_members:
        if m['affected'] == 'Affected' and m['father'] != '0':
            proband_dash = m['individual']
            break
    if not proband_dash and ped_members:
        proband_dash = ped_members[0]['individual']

    # Exomiser top 10 genes + variants (DV primary, GATK secondary)
    if is_per_sample_dash and proband_dash:
        exo_tsv = _first(f'exomiser/{proband_dash}_exomiser*genes.tsv')
        exo_var_tsv = _first(f'exomiser/{proband_dash}_exomiser*variants.tsv')
        exo_tsv_gatk = ''
        exo_var_tsv_gatk = ''
    else:
        exo_tsv = _first('exomiser/*dv*genes.tsv')
        exo_var_tsv = _first('exomiser/*dv*variants.tsv')
        exo_tsv_gatk = _first('exomiser/*gatk*genes.tsv')
        exo_var_tsv_gatk = _first('exomiser/*gatk*variants.tsv')
    exo_genes = parse_exomiser_genes(exo_tsv, top_n=10)
    exo_variants = parse_exomiser_variants(exo_var_tsv, top_n=200)
    # Tag DV variants
    for _ev in exo_variants:
        _ev['_caller'] = 'DV'
    # Load GATK Exomiser and merge
    _exo_gatk_genes = parse_exomiser_genes(exo_tsv_gatk, top_n=10) if exo_tsv_gatk else []
    _exo_gatk_vars = parse_exomiser_variants(exo_var_tsv_gatk, top_n=200) if exo_var_tsv_gatk else []
    _exo_dv_keys = {(v.get('Contig', ''), v.get('Start', ''), v.get('Ref', ''), v.get('Alt', '')) for v in exo_variants}
    for _gv in _exo_gatk_vars:
        _gk = (_gv.get('Contig', ''), _gv.get('Start', ''), _gv.get('Ref', ''), _gv.get('Alt', ''))
        if _gk in _exo_dv_keys:
            # Mark existing DV variant as both
            for _ev in exo_variants:
                if (_ev.get('Contig', ''), _ev.get('Start', ''), _ev.get('Ref', ''), _ev.get('Alt', '')) == _gk:
                    _ev['_caller'] = 'DV+GATK'
                    break
        else:
            _gv['_caller'] = 'GATK'
            exo_variants.append(_gv)
    # Also merge GATK genes
    _exo_dv_gene_keys = {g.get('Gene', '') for g in exo_genes}
    for _gg in _exo_gatk_genes:
        if _gg.get('Gene', '') not in _exo_dv_gene_keys:
            _gg['_caller'] = 'GATK'
            exo_genes.append(_gg)
        else:
            for _eg in exo_genes:
                if _eg.get('Gene', '') == _gg.get('Gene', ''):
                    _eg['_caller'] = _eg.get('_caller', 'DV') + '+GATK' if 'GATK' not in _eg.get('_caller', '') else _eg.get('_caller', 'DV')
                    break
    _has_gatk_exo = bool(_exo_gatk_vars)

    # Annotate Exomiser variants with ToMMo AF and nhomalt
    _exo_tommo_records = [
        {'CHROM': v.get('Contig', ''), 'POS': v.get('Start', ''),
         'REF': v.get('Ref', ''), 'ALT': v.get('Alt', '')}
        for v in exo_variants
    ]
    annotate_tommo_af(_exo_tommo_records)
    for _ev, _tr in zip(exo_variants, _exo_tommo_records):
        _ev['ToMMo_AF'] = _tr.get('ToMMo_AF', '')
        _ev['ToMMo_nhomalt'] = _tr.get('ToMMo_nhomalt', '')

    # Lookup gnomAD nhomalt from VEP-annotated VCF
    _vep_vcf = _first('filtering/af/*dv*af*.vcf.gz') or _first('filtering/af/*af*.vcf.gz')
    _gnomad_nhom_map = lookup_gnomad_nhomalt(_vep_vcf, exo_variants)
    for _ev in exo_variants:
        _contig = _ev.get('Contig', '')
        _chr = _contig if _contig.startswith('chr') else f'chr{_contig}'
        _key = (_chr, _ev.get('Start', ''), _ev.get('Ref', ''), _ev.get('Alt', ''))
        _ev['gnomAD_nhomalt'] = _gnomad_nhom_map.get(_key, '')

    # Lookup parent genotypes for Exomiser variants
    father_id = None
    mother_id = None
    for m in ped_members:
        if m['sex'] == 'Male' and m['father'] == '0':
            father_id = m['individual']
        elif m['sex'] == 'Female' and m['father'] == '0':
            mother_id = m['individual']
    # Use quality-filtered VCF (pre-AF filter) for broader GT coverage
    father_vcf = _first(f'filtering/quality/{father_id}*quality*.vcf.gz') if father_id else ''
    mother_vcf = _first(f'filtering/quality/{mother_id}*quality*.vcf.gz') if mother_id else ''
    if not father_vcf:
        father_vcf = _first('filtering/quality/*father*quality*.vcf.gz')
    if not mother_vcf:
        mother_vcf = _first('filtering/quality/*mother*quality*.vcf.gz')
    # Fallback to AF-filtered
    if not father_vcf:
        father_vcf = _first(f'filtering/af/{father_id}*af*.vcf.gz') if father_id else ''
    if not mother_vcf:
        mother_vcf = _first(f'filtering/af/{mother_id}*af*.vcf.gz') if mother_id else ''
    father_gt_map = lookup_parent_genotypes(father_vcf, exo_variants)
    mother_gt_map = lookup_parent_genotypes(mother_vcf, exo_variants)

    # Variant region breakdown (Exonic/Intronic/etc) - both DV and GATK
    if is_per_sample_dash and proband_dash:
        region_counts = count_variants_by_region(_first(f'filtering/af/{proband_dash}*af*.vcf.gz'))
        region_counts_gatk = {}
    else:
        region_counts = count_variants_by_region(_first('filtering/af/*dv*af*.vcf.gz'))
        region_counts_gatk = count_variants_by_region(_first('filtering/af/*gatk*af*.vcf.gz'))

    # Inheritance mode counts (from separate per-mode VCFs) - both DV and GATK
    inh_counts = {}
    inh_counts_gatk = {}
    for mode in ['denovo', 'recessive', 'compound_het', 'x_denovo', 'x_recessive']:
        if is_per_sample_dash and proband_dash:
            vcf_path = _first(f'inheritance/slivar/{proband_dash}*slivar_{mode}.vcf.gz')
        else:
            vcf_path = _first(f'inheritance/slivar/*dv*slivar_{mode}.vcf.gz')
        inh_counts[mode] = count_vcf(vcf_path)
        _gatk_slivar = _first(f'inheritance/slivar/*gatk*slivar_{mode}.vcf.gz')
        inh_counts_gatk[mode] = count_vcf(_gatk_slivar)
    # Fallback: try combined VCF if no per-mode files found
    if sum(inh_counts.values()) == 0:
        slivar_recs = parse_slivar_vcf(_first('inheritance/slivar/*dv*trio*.vcf.gz'), 5000)
        for rec in slivar_recs:
            for mode in rec.get('Inheritance', 'unknown').split(','):
                inh_counts[mode] = inh_counts.get(mode, 0) + 1

    abs_dir = os.path.abspath(output_dir)

    # ── Compute genome coverage stats from BAM/CNVkit ──
    _cov_stats = []
    GENOME_SIZE = 3_088_286_401  # GRCh38 total autosomal + X + Y
    for s in samples_long:
        stat = {'sample': short_sample(s), 'total_reads': 0, 'mapped_reads': 0,
                'mean_depth': 0, 'covered_1x': 0, 'covered_5x': 0, 'covered_10x': 0,
                'covered_20x': 0, 'covered_30x': 0, 'covered_90x': 0, 'total_bases': 0, 'dup_rate': 0}
        # Read fastp JSON for total reads/bases
        # Try exact sample name first, then strip common suffixes (_fixed, _sorted, etc.)
        fastp_json = glob.glob(os.path.join(output_dir, f'qc/fastp/{s}*fastp.json'))
        if not fastp_json:
            s_base = re.sub(r'_(fixed|sorted|dedup|markdup|recal)$', '', s)
            if s_base != s:
                fastp_json = glob.glob(os.path.join(output_dir, f'qc/fastp/{s_base}*fastp.json'))
        if fastp_json:
            try:
                import json as _json
                with open(fastp_json[0]) as fj:
                    fdata = _json.load(fj)
                    stat['total_reads'] = fdata.get('summary', {}).get('after_filtering', {}).get('total_reads', 0)
                    stat['total_bases'] = fdata.get('summary', {}).get('after_filtering', {}).get('total_bases', 0)
                    stat['dup_rate'] = fdata.get('duplication', {}).get('rate', 0)
            except Exception:
                pass
        # Compute depth from CNVkit .cnr (bin-level data) for coverage distribution
        cnr_files = glob.glob(os.path.join(output_dir, f'cnv/cnvkit/{s}*.cnr'))
        if cnr_files:
            try:
                _depths_1x = _depths_5x = _depths_10x = _depths_20x = _depths_30x = _depths_90x = 0
                _total_bin_bp = 0
                _total_depth_bp = 0
                with open(cnr_files[0]) as cf:
                    hdr = cf.readline().strip().split('\t')
                    ci = {h: i for i, h in enumerate(hdr)}
                    for line in cf:
                        parts = line.strip().split('\t')
                        try:
                            chrom = parts[ci.get('chromosome', 0)]
                            if '_' in chrom or chrom == 'chrM':
                                continue
                            start = int(parts[ci.get('start', 1)])
                            end = int(parts[ci.get('end', 2)])
                            depth = float(parts[ci.get('depth', 4)]) if 'depth' in ci else 0
                            log2 = float(parts[ci.get('log2', 3)]) if 'log2' in ci else 0
                            size = end - start
                            _total_bin_bp += size
                            _total_depth_bp += depth * size
                            if depth >= 1: _depths_1x += size
                            if depth >= 5: _depths_5x += size
                            if depth >= 10: _depths_10x += size
                            if depth >= 20: _depths_20x += size
                            if depth >= 30: _depths_30x += size
                            if depth >= 90: _depths_90x += size
                        except (ValueError, IndexError):
                            continue
                if _total_bin_bp > 0:
                    stat['mean_depth'] = _total_depth_bp / _total_bin_bp
                    stat['covered_1x'] = _depths_1x
                    stat['covered_5x'] = _depths_5x
                    stat['covered_10x'] = _depths_10x
                    stat['covered_20x'] = _depths_20x
                    stat['covered_30x'] = _depths_30x
                    stat['covered_90x'] = _depths_90x
            except Exception:
                pass
        _cov_stats.append(stat)

    # Compute averages for pie chart
    _avg_cov_10x = sum(s['covered_10x'] for s in _cov_stats) / len(_cov_stats) if _cov_stats else 0
    _avg_cov_5x = sum(s['covered_5x'] for s in _cov_stats) / len(_cov_stats) if _cov_stats else 0
    _avg_cov_30x = sum(s['covered_30x'] for s in _cov_stats) / len(_cov_stats) if _cov_stats else 0
    _avg_cov_90x = sum(s['covered_90x'] for s in _cov_stats) / len(_cov_stats) if _cov_stats else 0
    _pct_10x = _avg_cov_10x / GENOME_SIZE * 100 if GENOME_SIZE else 0
    _pct_5x = _avg_cov_5x / GENOME_SIZE * 100 if GENOME_SIZE else 0
    _pct_30x = _avg_cov_30x / GENOME_SIZE * 100 if GENOME_SIZE else 0
    _pct_90x = _avg_cov_90x / GENOME_SIZE * 100 if GENOME_SIZE else 0
    _pct_uncovered = 100 - _pct_5x
    _seq_type = 'WES / クリニカルエクソーム' if _pct_10x < 50 else 'WGS（全ゲノム）'

    html = f'''<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>臨床ダッシュボード - {family_id}</title>
    <style>
        * {{ box-sizing: border-box; margin: 0; padding: 0; }}
        body {{ font-family: 'Segoe UI', sans-serif; background: #f0f2f5; color: #333; }}
        .header {{ background: linear-gradient(135deg, #2c3e50, #3498db); color: white; padding: 30px 40px; }}
        .header h1 {{ font-size: 1.8em; margin-bottom: 8px; }}
        .header .meta {{ opacity: 0.85; font-size: 0.9em; }}
        .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(350px, 1fr)); gap: 20px; padding: 25px 40px; max-width: 1600px; margin: 0 auto; }}
        .card {{ background: white; border-radius: 12px; box-shadow: 0 2px 8px rgba(0,0,0,0.08); overflow: hidden; }}
        .card-header {{ padding: 15px 20px; font-weight: bold; font-size: 1.05em; border-bottom: 1px solid #eee; display: flex; align-items: center; gap: 10px; }}
        .card-body {{ padding: 18px 20px; }}
        .badge {{ display: inline-block; padding: 2px 10px; border-radius: 12px; font-size: 0.8em; color: white; }}
        .badge-red {{ background: #e74c3c; }}
        .badge-blue {{ background: #3498db; }}
        .badge-green {{ background: #27ae60; }}
        .badge-purple {{ background: #8e44ad; }}
        .badge-orange {{ background: #e67e22; }}
        .badge-teal {{ background: #1abc9c; }}
        .metric-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(145px, 1fr)); gap: 10px; }}
        .metric {{ text-align: center; padding: 12px 12px; background: #f8f9fa; border-radius: 8px; }}
        .metric .value {{ font-size: 1.5em; font-weight: bold; color: #2980b9; }}
        .metric .value.alert {{ color: #e74c3c; }}
        .metric .label {{ font-size: 0.82em; color: #666; margin-top: 4px; }}
        table {{ width: 100%; border-collapse: collapse; font-size: 0.9em; }}
        th {{ background: #f0f4f8; padding: 8px 10px; text-align: left; font-weight: 600; }}
        td {{ padding: 7px 10px; border-bottom: 1px solid #eee; }}
        tr:hover {{ background: #fafafa; }}
        .btn {{ display: inline-block; padding: 6px 14px; border-radius: 6px; text-decoration: none;
                color: white; font-size: 0.85em; margin: 3px; transition: opacity 0.2s; }}
        .btn:hover {{ opacity: 0.85; }}
        .btn-blue {{ background: #3498db; }}
        .btn-green {{ background: #27ae60; }}
        .btn-red {{ background: #e74c3c; }}
        .btn-purple {{ background: #8e44ad; }}
        .btn-orange {{ background: #e67e22; }}
        .family-member {{ display: flex; align-items: center; gap: 12px; padding: 8px 0; border-bottom: 1px solid #f0f0f0; }}
        .family-member:last-child {{ border-bottom: none; }}
        .avatar {{ width: 40px; height: 40px; border-radius: 50%; display: flex; align-items: center;
                   justify-content: center; color: white; font-weight: bold; font-size: 1.1em; }}
        .full-width {{ grid-column: 1 / -1; }}
        .footer {{ text-align: center; padding: 20px; color: #999; font-size: 0.85em; }}
        .nav-bar {{ background: #2c3e50; padding: 8px 40px; display: flex; gap: 20px; align-items: center; }}
        .nav-bar a {{ color: rgba(255,255,255,0.8); text-decoration: none; font-size: 0.85em; padding: 4px 0; border-bottom: 2px solid transparent; transition: all 0.2s; }}
        .nav-bar a:hover {{ color: white; border-bottom-color: #3498db; }}
        .nav-bar a.active {{ color: white; border-bottom-color: #3498db; }}
        .tier-section {{ margin-bottom: 8px; }}
        .tier-label {{ display: flex; align-items: center; gap: 10px; margin-bottom: 10px; padding-top: 6px; }}
        .tier-tag {{ padding: 3px 12px; border-radius: 12px; color: white; font-size: 0.75em; font-weight: 600; }}
        .tier-title-text {{ font-weight: 600; font-size: 0.92em; color: #2c3e50; }}
        .tier-desc-text {{ font-size: 0.78em; color: #999; }}
        .link-table {{ width: 100%; border-collapse: collapse; font-size: 0.85em; margin-bottom: 12px; }}
        .link-table th {{ padding: 6px 10px; font-size: 0.8em; font-weight: 600; }}
        .link-table th.col-cat {{ background: #f8f9fa; text-align: left; width: 24%; }}
        .link-table th.col-dv {{ background: #eaf2f8; text-align: center; width: 16%; }}
        .link-table th.col-gatk {{ background: #f4ecf7; text-align: center; width: 16%; }}
        .link-table th.col-desc {{ background: #f8f9fa; text-align: left; width: 44%; }}
        .link-table td {{ padding: 5px 10px; border-bottom: 1px solid #f0f0f0; }}
        .link-table td:nth-child(2), .link-table td:nth-child(3) {{ text-align: center; }}
        .link-table a {{ color: #2980b9; text-decoration: none; font-weight: 500; font-size: 0.9em; }}
        .link-table a:hover {{ text-decoration: underline; }}
        .link-table .section-sep td {{ background: #f8f9fa; font-weight: 600; color: #555; font-size: 0.82em; border-bottom: 2px solid #e0e0e0; padding: 8px 10px; }}
        .tier-cards {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 10px; margin-bottom: 10px; }}
        .tier-card-link {{ display: block; padding: 10px 14px; background: #f8f9fa; border-radius: 8px; text-decoration: none; color: inherit; transition: all 0.15s; border-left: 3px solid transparent; }}
        .tier-card-link:hover {{ background: #eaf2f8; transform: translateY(-1px); }}
        .tier-card-link.red {{ border-left-color: #e74c3c; }}
        .tier-card-link.blue {{ border-left-color: #3498db; }}
        .tier-card-link.gray {{ border-left-color: #95a5a6; }}
        .tier-card-link .tcl-title {{ font-weight: 600; font-size: 0.85em; color: #2c3e50; }}
        .tier-card-link .tcl-desc {{ font-size: 0.75em; color: #999; margin-top: 2px; }}
    </style>
</head>
<body>
    <div class="header">
        <h1>臨床ダッシュボード - {family_id}</h1>
        <div class="meta">Generated: {timestamp} | Output: {abs_dir}</div>
    </div>
    <div class="nav-bar">
        <a href="../index.html">&#8592; Index</a>
        <a href="#" class="active">Dashboard</a>
        <a href="../README_使い方.html">使い方ガイド</a>
    </div>
    <div class="grid">
'''

    # ── Genome Coverage Card (top of dashboard, full-width) ──
    html += '        <div class="card full-width">\n'
    html += '            <div class="card-header">ゲノムカバレッジ <span class="badge badge-blue">解析範囲</span></div>\n'
    html += '            <div class="card-body">\n'
    html += '            <div style="display:flex;align-items:center;gap:40px;flex-wrap:wrap">\n'
    # CSS Donut chart (5-tier: ≥90x, 30-89x, 10-29x, 5-9x, <5x)
    _deg_90x = _pct_90x * 3.6
    _deg_30x = _pct_30x * 3.6
    _deg_10x = _pct_10x * 3.6
    _deg_5x = _pct_5x * 3.6
    html += f'''            <div style="position:relative;width:180px;height:180px;flex-shrink:0">
                <div style="width:180px;height:180px;border-radius:50%;background:conic-gradient(
                    #1a5276 0deg {_deg_90x:.1f}deg,
                    #2980b9 {_deg_90x:.1f}deg {_deg_30x:.1f}deg,
                    #e74c3c {_deg_30x:.1f}deg {_deg_10x:.1f}deg,
                    #f39c12 {_deg_10x:.1f}deg {_deg_5x:.1f}deg,
                    #ecf0f1 {_deg_5x:.1f}deg 360deg
                );display:flex;align-items:center;justify-content:center">
                    <div style="width:110px;height:110px;border-radius:50%;background:white;display:flex;align-items:center;justify-content:center;flex-direction:column">
                        <div style="font-size:1.6em;font-weight:bold;color:#1a5276">{_pct_30x:.1f}%</div>
                        <div style="font-size:0.7em;color:#888">≥30x カバー</div>
                    </div>
                </div>
            </div>\n'''
    # Legend and key metrics
    html += '            <div style="flex:1;min-width:250px">\n'
    html += f'              <div style="font-size:1.1em;font-weight:bold;color:#2c3e50;margin-bottom:10px">推定シーケンス種別: <span style="color:#e74c3c">{_seq_type}</span></div>\n'
    html += '              <div style="display:flex;gap:6px;align-items:center;margin-bottom:4px"><span style="display:inline-block;width:14px;height:14px;border-radius:3px;background:#1a5276"></span> '
    html += f'≥90x: <strong>{_avg_cov_90x/1e6:.0f} Mb</strong> ({_pct_90x:.1f}%)</div>\n'
    _pct_30_89 = _pct_30x - _pct_90x
    html += '              <div style="display:flex;gap:6px;align-items:center;margin-bottom:4px"><span style="display:inline-block;width:14px;height:14px;border-radius:3px;background:#2980b9"></span> '
    html += f'30x–89x: <strong>{(_avg_cov_30x - _avg_cov_90x)/1e6:.0f} Mb</strong> ({_pct_30_89:.1f}%)</div>\n'
    _pct_10_29 = _pct_10x - _pct_30x
    html += '              <div style="display:flex;gap:6px;align-items:center;margin-bottom:4px"><span style="display:inline-block;width:14px;height:14px;border-radius:3px;background:#e74c3c"></span> '
    html += f'10x–29x: <strong>{(_avg_cov_10x - _avg_cov_30x)/1e6:.0f} Mb</strong> ({_pct_10_29:.1f}%)</div>\n'
    _pct_5x_only = _pct_5x - _pct_10x
    html += '              <div style="display:flex;gap:6px;align-items:center;margin-bottom:4px"><span style="display:inline-block;width:14px;height:14px;border-radius:3px;background:#f39c12"></span> '
    html += f'5x–9x: <strong>{(_avg_cov_5x - _avg_cov_10x)/1e6:.0f} Mb</strong> ({_pct_5x_only:.1f}%)</div>\n'
    html += '              <div style="display:flex;gap:6px;align-items:center;margin-bottom:6px"><span style="display:inline-block;width:14px;height:14px;border-radius:3px;background:#ecf0f1;border:1px solid #ddd"></span> '
    html += f'<5x: <strong>{(GENOME_SIZE - _avg_cov_5x)/1e6:.0f} Mb</strong> ({_pct_uncovered:.1f}%)</div>\n'
    html += f'              <div style="font-size:0.85em;color:#888">ゲノムサイズ (GRCh38): {GENOME_SIZE/1e9:.2f} Gb</div>\n'
    html += '            </div>\n'
    # Per-sample table
    html += '            <div style="flex:1;min-width:300px">\n'
    html += '              <table style="width:100%;border-collapse:collapse;font-size:0.82em">\n'
    _qth = 'padding:8px 8px;font-weight:700;color:#fff;text-shadow:0 1px 2px rgba(0,0,0,0.3)'
    html += f'              <tr><th style="{_qth};background:#1a5276">検体</th><th style="{_qth};background:#1a5276">総リード</th><th style="{_qth};background:#1a5276">総塩基</th><th style="{_qth};background:#922b21">平均深度</th><th style="{_qth};background:#6c3483">≥10x</th><th style="{_qth};background:#6c3483">≥20x</th><th style="{_qth};background:#6c3483">≥30x</th><th style="{_qth};background:#117a65">≥90x</th><th style="{_qth};background:#b9770e">重複率</th></tr>\n'
    for cs in _cov_stats:
        _gb = cs['total_bases'] / 1e9 if cs['total_bases'] else 0
        _c10 = cs['covered_10x'] / 1e6 if cs['covered_10x'] else 0
        _c20 = cs['covered_20x'] / 1e6 if cs['covered_20x'] else 0
        _c30 = cs['covered_30x'] / 1e6 if cs.get('covered_30x') else 0
        _c90 = cs['covered_90x'] / 1e6 if cs.get('covered_90x') else 0
        _dup = cs['dup_rate'] * 100 if cs['dup_rate'] else 0
        html += f'              <tr style="border-bottom:1px solid #eee"><td style="padding:4px 8px;font-weight:bold">{cs["sample"]}</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{cs["total_reads"]:,}</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{_gb:.1f} Gb</td>'
        html += f'<td style="padding:4px 8px;text-align:right;font-weight:bold">{cs["mean_depth"]:.1f}x</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{_c10:.0f} Mb</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{_c20:.0f} Mb</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{_c30:.0f} Mb</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{_c90:.0f} Mb</td>'
        html += f'<td style="padding:4px 8px;text-align:right">{_dup:.1f}%</td></tr>\n'
    html += '              </table>\n'
    html += '            </div>\n'
    html += '            </div>\n'  # end flex container
    # Clinical note
    if _pct_10x < 50:
        html += f'            <div style="background:#fef9e7;border:1px solid #f39c12;border-radius:8px;padding:10px 14px;margin-top:12px;font-size:0.85em;color:#7d6608">\n'
        html += f'              <strong>&#9888; 注意:</strong> 本解析はエクソーム（ゲノムの約{_pct_10x:.0f}%）をカバーしています。'
        html += f'イントロン深部、反復配列領域、構造変異のブレークポイントは検出対象外です。'
        html += f'臨床的に陰性の場合、WGS（全ゲノム）での再解析を検討してください。\n'
        html += '            </div>\n'
    html += '            </div>\n        </div>\n'

    # ── Family Card ──
    html += '        <div class="card">\n'
    html += '            <div class="card-header">家系メンバー</div>\n'
    html += '            <div class="card-body">\n'
    colors = {'発端者': '#e74c3c', '父': '#3498db', '母': '#e67e22'}
    _role_map = {'Proband': '発端者', 'Father': '父', 'Mother': '母', 'Other': 'その他'}
    for m in ped_members:
        _role_en = 'Proband' if m['affected'] == 'Affected' and m['father'] != '0' else \
               'Father' if m['sex'] == 'Male' and m['father'] == '0' else \
               'Mother' if m['sex'] == 'Female' and m['father'] == '0' else 'Other'
        role = _role_map.get(_role_en, _role_en)
        color = colors.get(role, '#95a5a6')
        initial = role[0]
        html += f'''                <div class="family-member">
                    <div class="avatar" style="background:{color}">{initial}</div>
                    <div><strong>{short_sample(m['individual'])}</strong> - {role}{f" ({'男' if m['sex']=='Male' else '女' if m['sex']=='Female' else ''})" if m['sex'] not in ('Unknown', '') else ''} <span class="badge {'badge-red' if m['affected']=='Affected' else 'badge-green'}">{'罹患' if m['affected']=='Affected' else '非罹患'}</span></div>
                </div>
'''
    html += '            </div>\n        </div>\n'

    # ── Kinship Card (PLINK IBD) ──
    _kinship_files = glob.glob(os.path.join(output_dir, 'kinship', '*.genome'))
    if _kinship_files:
        html += '        <div class="card">\n'
        html += '            <div class="card-header">家族QC (Kinship) <span class="badge badge-green">PLINK IBD</span></div>\n'
        html += '            <div class="card-body">\n'
        html += '            <p style="font-size:0.85em;color:#555;margin-bottom:8px">PLINK IBD解析によりサンプル間の血縁関係を検証。PEDファイルで定義された家族構成と一致するか確認します。</p>\n'
        html += '            <table style="width:100%;border-collapse:collapse;font-size:0.85em">\n'
        html += '            <tr style="background:#1a5276;color:#fff;font-weight:700;text-shadow:0 1px 2px rgba(0,0,0,0.3)"><th style="padding:10px 12px">サンプル1</th><th style="padding:10px 12px">サンプル2</th><th style="padding:10px 12px">PI_HAT</th><th style="padding:10px 12px">期待</th><th style="padding:10px 12px">判定</th></tr>\n'
        try:
            with open(_kinship_files[0]) as _kfh:
                for _kline in _kfh:
                    _kline = _kline.strip()
                    if not _kline or 'FID1' in _kline:
                        continue
                    _kparts = _kline.split()
                    if len(_kparts) >= 10:
                        _kiid1, _kiid2 = _kparts[1], _kparts[3]
                        _kpi = float(_kparts[9])
                        _ks1 = short_sample(_kiid1)
                        _ks2 = short_sample(_kiid2)
                        _kr1 = _kr2 = ''
                        for _km in ped_members:
                            if _km['individual'] == _kiid1:
                                _kr1 = '発端者' if _km['father'] != '0' and _km['mother'] != '0' else ('父' if _km['sex'] == 'Male' else ('母' if _km['sex'] == 'Female' else ''))
                            if _km['individual'] == _kiid2:
                                _kr2 = '発端者' if _km['father'] != '0' and _km['mother'] != '0' else ('父' if _km['sex'] == 'Male' else ('母' if _km['sex'] == 'Female' else ''))
                        if _kpi >= 0.9:
                            _krel, _kstyle = '同一人物', 'color:#e74c3c;font-weight:bold'
                        elif _kpi >= 0.35:
                            _krel, _kstyle = '親子関係 &#x2705;', 'color:#27ae60;font-weight:bold'
                        elif _kpi >= 0.17:
                            _krel, _kstyle = '2度近親', 'color:#2980b9'
                        elif _kpi >= 0.05:
                            _krel, _kstyle = '遠縁', 'color:#8e44ad'
                        else:
                            _krel, _kstyle = '非血縁 &#x2705;', 'color:#27ae60'
                        _kexpected = '?'
                        _kis_pc = False
                        for _km in ped_members:
                            if _km['individual'] == _kiid1 and (_km['father'] == _kiid2 or _km['mother'] == _kiid2):
                                _kexpected, _kis_pc = '親子', True; break
                            if _km['individual'] == _kiid2 and (_km['father'] == _kiid1 or _km['mother'] == _kiid1):
                                _kexpected, _kis_pc = '親子', True; break
                        if not _kis_pc:
                            _kpids = [_km['individual'] for _km in ped_members if _km['father'] == '0' and _km['mother'] == '0']
                            if _kiid1 in _kpids and _kiid2 in _kpids:
                                _kexpected = '非血縁 (両親)'
                        _kbg = '#f0fdf4' if '&#x2705;' in _krel else '#fffff0'
                        html += f'            <tr style="background:{_kbg};border-bottom:1px solid #e0e0e0"><td style="padding:6px 10px;font-weight:600">{_ks1} ({_kr1})</td><td style="padding:6px 10px;font-weight:600">{_ks2} ({_kr2})</td><td style="padding:6px 10px;text-align:center;font-weight:bold">{_kpi:.4f}</td><td style="padding:6px 10px;text-align:center">{_kexpected}</td><td style="padding:6px 10px;text-align:center;{_kstyle}">{_krel}</td></tr>\n'
        except Exception:
            html += '            <tr><td colspan="5" style="padding:8px;color:#999">Kinshipファイル読み取りエラー</td></tr>\n'
        html += '            </table>\n'
        html += '            <div style="margin-top:8px;font-size:0.78em;color:#888">PI_HAT: ~1.0=同一人物 / ~0.5=親子・同胞 / ~0.25=祖父母-孫 / ~0=非血縁</div>\n'
        html += '            </div>\n        </div>\n'

    # ── Chromosome View Card ──
    html += '        <div class="card">\n'
    html += '            <div class="card-header">染色体ビュー <span class="badge badge-blue">Proband CNV</span></div>\n'
    html += '            <div class="card-body">\n'
    # Chromosome lengths (hg38, approximate Mb)
    _chr_len = {'chr1': 249, 'chr2': 243, 'chr3': 198, 'chr4': 191, 'chr5': 182,
                'chr6': 171, 'chr7': 159, 'chr8': 146, 'chr9': 138, 'chr10': 134,
                'chr11': 135, 'chr12': 134, 'chr13': 114, 'chr14': 107, 'chr15': 102,
                'chr16': 90, 'chr17': 84, 'chr18': 80, 'chr19': 59, 'chr20': 65,
                'chr21': 47, 'chr22': 51, 'chrX': 156, 'chrY': 57}
    _max_len = max(_chr_len.values())
    # Collect proband CNV calls
    _proband_cnvs = []
    if proband_dash:
        _pcns = glob.glob(os.path.join(output_dir, f'cnv/cnvkit/{proband_dash}*.call.cns'))
        if _pcns:
            for c in parse_cns_calls(_pcns[0]):
                try:
                    cn = int(float(c.get('cn', '2')))
                    if cn != 2:
                        _proband_cnvs.append({
                            'chrom': c.get('chromosome', ''),
                            'start': int(c.get('start', 0)),
                            'end': int(c.get('end', 0)),
                            'cn': cn,
                        })
                except (ValueError, TypeError):
                    pass
    # SVG ideogram
    _svg_w = 680
    _chr_h = 12
    _chr_gap = 3
    _label_w = 45
    _bar_w = _svg_w - _label_w - 10
    _svg_h = (_chr_h + _chr_gap) * len(_chr_len) + 20
    html += f'            <svg viewBox="0 0 {_svg_w} {_svg_h}" style="width:100%;max-width:{_svg_w}px;font-family:sans-serif">\n'
    for ci, (chrom, clen) in enumerate(_chr_len.items()):
        _y = ci * (_chr_h + _chr_gap) + 5
        _w = clen / _max_len * _bar_w
        _label = chrom.replace('chr', '')
        html += f'              <text x="{_label_w - 4}" y="{_y + _chr_h - 2}" text-anchor="end" font-size="9" fill="#555">{_label}</text>\n'
        html += f'              <rect x="{_label_w}" y="{_y}" width="{_w:.1f}" height="{_chr_h}" rx="3" fill="#e8e8e8" stroke="#ccc" stroke-width="0.5"/>\n'
        # Overlay CNVs on this chromosome
        for cnv in _proband_cnvs:
            if cnv['chrom'] == chrom:
                _cx = _label_w + cnv['start'] / 1e6 / _max_len * _bar_w
                _cw = max(1.5, (cnv['end'] - cnv['start']) / 1e6 / _max_len * _bar_w)
                if cnv['cn'] == 0:
                    _cc = '#c0392b'  # homo del = red
                elif cnv['cn'] == 1:
                    _cc = '#e67e22'  # het del = orange
                elif cnv['cn'] == 3:
                    _cc = '#2980b9'  # dup = blue
                else:
                    _cc = '#8e44ad'  # amplification = purple
                html += f'              <rect x="{_cx:.1f}" y="{_y}" width="{_cw:.1f}" height="{_chr_h}" fill="{_cc}" opacity="0.7"><title>{chrom}:{cnv["start"]:,}-{cnv["end"]:,} CN={cnv["cn"]}</title></rect>\n'
    # Legend
    _ly = _svg_h - 12
    html += f'              <rect x="{_label_w}" y="{_ly}" width="10" height="8" fill="#c0392b" opacity="0.7"/><text x="{_label_w+13}" y="{_ly+7}" font-size="8" fill="#555">CN=0</text>\n'
    html += f'              <rect x="{_label_w+55}" y="{_ly}" width="10" height="8" fill="#e67e22" opacity="0.7"/><text x="{_label_w+68}" y="{_ly+7}" font-size="8" fill="#555">CN=1</text>\n'
    html += f'              <rect x="{_label_w+110}" y="{_ly}" width="10" height="8" fill="#2980b9" opacity="0.7"/><text x="{_label_w+123}" y="{_ly+7}" font-size="8" fill="#555">CN=3</text>\n'
    html += f'              <rect x="{_label_w+165}" y="{_ly}" width="10" height="8" fill="#8e44ad" opacity="0.7"/><text x="{_label_w+178}" y="{_ly+7}" font-size="8" fill="#555">CN≥4</text>\n'
    html += '            </svg>\n'
    if not _proband_cnvs:
        html += '            <div style="font-size:0.85em;color:#999;text-align:center">CNVkitデータなし</div>\n'
    html += '            </div>\n        </div>\n'

    # ── SNV Summary Card (DeepVariant + GATK) ──
    html += '        <div class="card full-width">\n'
    if is_per_sample_dash:
        html += f'            <div class="card-header">SNV/InDel サマリー <span class="badge badge-blue">発端者 ({proband_dash})</span></div>\n'
        _p = proband_dash
        snv_metrics = [
            ('VEP注釈', count_vcf(_first(f'annotation/vep/{_p}*vep*.vcf.gz')), False),
            ('AF絞込み', count_vcf(_first(f'filtering/af/{_p}*af*.vcf.gz')), False),
            ('ClinVar P/LP', count_vcf(_first(f'clinvar/{_p}*PLP*.vcf.gz')), True),
            ('高インパクト', count_vcf(_first(f'high_damage/{_p}*HIGH*.vcf.gz')), True),
            ('SpliceAI', count_vcf(_first(f'high_damage/{_p}*spliceai*.vcf.gz')), True),
            ('AlphaMissense', count_vcf(_first(f'high_damage/{_p}*alphamissense*.vcf.gz')), True),
            ('HGMD DM', count_vcf(_first(f'high_damage/{_p}*hgmd*.vcf.gz')), True),
            ('REVEL', count_vcf(_first(f'high_damage/{_p}*revel*.vcf.gz')), False),
        ]
        html += '            <div class="card-body"><div class="metric-grid">\n'
        for label, val, is_alert in snv_metrics:
            css = 'alert' if is_alert and val > 0 else ''
            html += f'                <div class="metric"><div class="value {css}">{val:,}</div><div class="label">{label}</div></div>\n'
        html += '            </div></div>\n'
    else:
        html += '            <div class="card-header">SNV/InDel サマリー <span class="badge badge-blue">DeepVariant</span> <span class="badge badge-purple">GATK</span></div>\n'
        _snv_compare = [
            ('VEP注釈', 'annotation/vep/*dv*vep*.vcf.gz', 'annotation/vep/*gatk*vep*.vcf.gz', False),
            ('AF絞込み', 'filtering/af/*dv*af*.vcf.gz', 'filtering/af/*gatk*af*.vcf.gz', False),
            ('ClinVar P/LP', 'clinvar/*dv*PLP*.vcf.gz', 'clinvar/*gatk*PLP*.vcf.gz', True),
            ('高インパクト', 'high_damage/*dv*HIGH*.vcf.gz', 'high_damage/*gatk*HIGH*.vcf.gz', True),
            ('SpliceAI', 'high_damage/*dv*spliceai*.vcf.gz', 'high_damage/*gatk*spliceai*.vcf.gz', True),
            ('AlphaMissense', 'high_damage/*dv*alphamissense*.vcf.gz', 'high_damage/*gatk*alphamissense*.vcf.gz', True),
            ('HGMD DM', 'high_damage/*dv*hgmd*.vcf.gz', 'high_damage/*gatk*hgmd*.vcf.gz', True),
            ('REVEL', 'high_damage/*dv*revel*.vcf.gz', 'high_damage/*gatk*revel*.vcf.gz', False),
            ('Trio 遺伝形式', 'inheritance/slivar/*dv*trio*.vcf.gz', 'inheritance/slivar/*gatk*trio*.vcf.gz', False),
        ]
        html += '            <div class="card-body">\n'
        html += '            <table style="width:100%;border-collapse:collapse;font-size:0.85em">\n'
        html += '            <tr style="color:#fff;font-weight:700;text-shadow:0 1px 2px rgba(0,0,0,0.3)"><th style="padding:10px 12px;text-align:left;background:#1a5276">カテゴリ</th><th style="padding:10px 12px;text-align:center;background:#1f618d">DeepVariant</th><th style="padding:10px 12px;text-align:center;background:#6c3483">GATK</th></tr>\n'
        for _si, (_slabel, _sdv_pat, _sgatk_pat, _sis_alert) in enumerate(_snv_compare):
            _sdv_count = count_vcf(_first(_sdv_pat))
            _sgatk_count = count_vcf(_first(_sgatk_pat))
            _sbg = '#f8f9fa' if _si % 2 == 1 else '#ffffff'
            _sdv_css = 'font-weight:bold;color:#c0392b' if _sis_alert and _sdv_count > 0 else ''
            _sgatk_css = 'font-weight:bold;color:#c0392b' if _sis_alert and _sgatk_count > 0 else ''
            html += f'            <tr style="background:{_sbg};border-bottom:1px solid #eee"><td style="padding:6px 10px;font-weight:600">{_slabel}</td><td style="padding:6px 10px;text-align:center;{_sdv_css}">{_sdv_count:,}</td><td style="padding:6px 10px;text-align:center;{_sgatk_css}">{_sgatk_count:,}</td></tr>\n'
        html += '            </table>\n'
        html += '            </div>\n'
    html += '        </div>\n'

    # ── Variant Region Card (DV + GATK) ──
    html += '        <div class="card">\n'
    html += '            <div class="card-header">バリアント分布 <span class="badge badge-orange">領域別</span></div>\n'
    html += '            <div class="card-body">\n'
    region_colors = {'Exonic': '#e74c3c', 'Splicing': '#e67e22', 'Intronic': '#3498db', 'UTR': '#27ae60', 'Intergenic': '#95a5a6', 'Non-coding': '#7f8c8d', 'Other': '#bdc3c7'}
    total_region_dv = sum(region_counts.values())
    total_region_gatk = sum(region_counts_gatk.values()) if region_counts_gatk else 0
    _has_gatk_region = total_region_gatk > 0
    if _has_gatk_region:
        html += '            <table style="width:100%;border-collapse:collapse;font-size:0.82em;margin-bottom:4px">\n'
        _rth = 'padding:5px 8px;font-weight:700;color:#fff;text-shadow:0 1px 2px rgba(0,0,0,0.3)'
        html += f'            <tr><th style="{_rth};background:#1a5276">領域</th><th style="{_rth};background:#e74c3c">DV</th><th style="{_rth};background:#2980b9">GATK</th></tr>\n'
        all_regions = list(region_counts.keys()) or list(region_counts_gatk.keys())
        for region_name in all_regions:
            dv_cnt = region_counts.get(region_name, 0)
            gatk_cnt = region_counts_gatk.get(region_name, 0)
            dv_pct = f' ({dv_cnt*100//total_region_dv}%)' if total_region_dv > 0 else ''
            gatk_pct = f' ({gatk_cnt*100//total_region_gatk}%)' if total_region_gatk > 0 else ''
            html += f'            <tr style="border-bottom:1px solid #eee"><td style="padding:4px 8px;font-weight:600;color:{region_colors.get(region_name, "#333")}">{region_name}</td>'
            html += f'<td style="padding:4px 8px;text-align:right">{dv_cnt:,}{dv_pct}</td>'
            html += f'<td style="padding:4px 8px;text-align:right">{gatk_cnt:,}{gatk_pct}</td></tr>\n'
        html += '            </table>\n'
    else:
        html += '            <div class="metric-grid">\n'
        for region_name, cnt in region_counts.items():
            pct = f'({cnt*100//total_region_dv}%)' if total_region_dv > 0 else ''
            html += f'                <div class="metric"><div class="value" style="color:{region_colors.get(region_name, "#333")}">{cnt:,}</div><div class="label">{region_name} {pct}</div></div>\n'
        html += '            </div>\n'
    html += '            </div>\n        </div>\n'

    # ── Inheritance Card (DV + GATK) ──
    _has_gatk_inh = sum(inh_counts_gatk.values()) > 0
    html += '        <div class="card">\n'
    html += '            <div class="card-header">トリオ遺伝形式 <span class="badge badge-green">Slivar</span></div>\n'
    html += '            <div class="card-body">\n'
    if _has_gatk_inh:
        html += '            <table style="width:100%;border-collapse:collapse;font-size:0.82em;margin-bottom:4px">\n'
        _ith = 'padding:5px 8px;font-weight:700;color:#fff;text-shadow:0 1px 2px rgba(0,0,0,0.3)'
        html += f'            <tr><th style="{_ith};background:#1a5276">遺伝形式</th><th style="{_ith};background:#e74c3c">DV</th><th style="{_ith};background:#2980b9">GATK</th></tr>\n'
        for mode_name in ['denovo', 'compound_het', 'recessive', 'x_denovo', 'x_recessive', 'dominant']:
            dv_cnt = inh_counts.get(mode_name, 0)
            gatk_cnt = inh_counts_gatk.get(mode_name, 0)
            _alert_css = 'font-weight:bold;color:#c0392b' if (dv_cnt > 0 or gatk_cnt > 0) and mode_name in ('denovo', 'x_denovo') else ''
            html += f'            <tr style="border-bottom:1px solid #eee"><td style="padding:4px 8px;font-weight:600">{mode_name}</td>'
            html += f'<td style="padding:4px 8px;text-align:center;{_alert_css}">{dv_cnt:,}</td>'
            html += f'<td style="padding:4px 8px;text-align:center;{_alert_css}">{gatk_cnt:,}</td></tr>\n'
        html += '            </table>\n'
    else:
        html += '            <div class="metric-grid">\n'
        for mode_name in ['denovo', 'compound_het', 'recessive', 'x_denovo', 'x_recessive', 'dominant']:
            cnt = inh_counts.get(mode_name, 0)
            css = 'alert' if cnt > 0 and mode_name in ('denovo', 'x_denovo') else ''
            html += f'                <div class="metric"><div class="value {css}">{cnt:,}</div><div class="label">{mode_name}</div></div>\n'
        html += '            </div>\n'
    # Warn if denovo=0 but recessive>0 (likely single-sample VCF issue)
    if inh_counts.get('denovo', 0) == 0 and inh_counts.get('recessive', 0) > 0 and is_per_sample_dash:
        html += '            <div style="background:#fef9e7;border:1px solid #f39c12;border-radius:6px;padding:8px 12px;margin-top:8px;font-size:0.85em;color:#7d6608">\n'
        html += '              &#9888; Slivarがシングルサンプルで実行されたため、de novo / compound_het が検出されていない可能性があります。マルチサンプルVCFでの再実行を推奨します。\n'
        html += '            </div>\n'
    html += '            </div>\n        </div>\n'

    # ── Exomiser Card (with variant details) ──
    # Group variants by gene rank for display
    exo_var_by_gene = {}
    for v in exo_variants:
        key = f'{v["Rank"]}_{v["Gene"]}_{v["MOI"]}'
        if key not in exo_var_by_gene:
            exo_var_by_gene[key] = []
        exo_var_by_gene[key].append(v)

    # ── SNV Priority Top 10 ──
    # Determine VCF sample order for splitting Exomiser trio GENOTYPE
    # Exomiser GENOTYPE follows VCF sample order (Proband:Sample2:Sample3)
    _vcf_sample_order = []  # list of role strings: 'proband', 'father', 'mother'
    _joint_vcf = _first('filtering/af/*dv*af*.vcf.gz') or _first('filtering/af/*af*.vcf.gz')
    if _joint_vcf:
        try:
            _opener = gzip.open if _joint_vcf.endswith('.gz') else open
            with _opener(_joint_vcf, 'rt') as _svf:
                for _sline in _svf:
                    if _sline.startswith('#CHROM'):
                        _vcf_samples = _sline.strip().split('\t')[9:]
                        for _vs in _vcf_samples:
                            _role = 'other'
                            for _pm in ped_members:
                                if _pm['individual'] == _vs:
                                    if _pm['father'] != '0' and _pm['mother'] != '0':
                                        _role = 'proband'
                                    elif _pm['sex'] == 'Male' and _pm['father'] == '0':
                                        _role = 'father'
                                    elif _pm['sex'] == 'Female' and _pm['father'] == '0':
                                        _role = 'mother'
                            _vcf_sample_order.append(_role)
                        break
        except Exception:
            pass

    # Reuse same merge logic as SNV_Priority Excel sheet (lightweight version)
    _dash_snv = {}
    # Exomiser variants
    for v in exo_variants:
        contig = v.get('Contig', '')
        chrom = contig if contig.startswith('chr') else f'chr{contig}'
        key = (chrom, str(v.get('Start', '')), v.get('Ref', ''), v.get('Alt', ''))
        # Split trio GENOTYPE into individual GTs
        _exo_gt = v.get('Genotype', '')
        _gt_parts = _exo_gt.split(':') if _exo_gt else []
        _proband_gt = ''
        _father_gt = ''
        _mother_gt = ''
        if _vcf_sample_order and len(_gt_parts) == len(_vcf_sample_order):
            for _gi, _grole in enumerate(_vcf_sample_order):
                if _grole == 'proband':
                    _proband_gt = _gt_parts[_gi]
                elif _grole == 'father':
                    _father_gt = _gt_parts[_gi]
                elif _grole == 'mother':
                    _mother_gt = _gt_parts[_gi]
        elif len(_gt_parts) >= 1:
            _proband_gt = _gt_parts[0]  # fallback: first is proband
        # Use bcftools lookup as fallback
        if not _father_gt:
            _father_gt = father_gt_map.get(key, '')
        if not _mother_gt:
            _mother_gt = mother_gt_map.get(key, '')
        _dash_snv[key] = {
            'Gene': v.get('Gene', ''), 'HGVS': v.get('HGVS', ''),
            'Consequence': v.get('Functional_Class', ''),
            'ClinVar': v.get('ClinVar', ''), 'ACMG': v.get('ACMG', ''),
            'Inheritance': '', 'Exomiser_Score': v.get('Combined_Score', ''),
            'Contributing': v.get('Contributing', '0'),
            'Proband_GT': _proband_gt,
            'Father_GT': _father_gt, 'Mother_GT': _mother_gt,
            'Chr': chrom, 'Pos': str(v.get('Start', '')), 'Ref': v.get('Ref', ''), 'Alt': v.get('Alt', ''),
            'Disease': v.get('Disease_Name', ''),
            'MOI': v.get('MOI', ''),
            '_caller': v.get('_caller', 'DV'),
        }
    # ClinVar P/LP
    if is_per_sample_dash and proband_dash:
        _cv_vcf_dash = _first(f'clinvar/{proband_dash}*PLP*.vcf.gz')
    else:
        _cv_vcf_dash = _first('clinvar/*dv*PLP*.vcf.gz')
    for v in parse_vcf_records(_cv_vcf_dash, max_records=100):
        chrom = v.get('CHROM', '')
        key = (chrom, str(v.get('POS', '')), v.get('REF', ''), v.get('ALT', ''))
        if key in _dash_snv:
            if v.get('CLNSIG'):
                _dash_snv[key]['ClinVar'] = v['CLNSIG']
            if v.get('ClinVar_CLNREVSTAT'):
                _dash_snv[key]['ClinVar_CLNREVSTAT'] = v['ClinVar_CLNREVSTAT']
            if v.get('ClinVar_CLNDN') and not _dash_snv[key].get('Disease'):
                _dash_snv[key]['Disease'] = v['ClinVar_CLNDN'].replace('_', ' ').replace('&', '; ')
            if v.get('MOI') and not _dash_snv[key].get('MOI'):
                _dash_snv[key]['MOI'] = v['MOI']
        else:
            # Extract GTs from VCF sample columns
            _cv_proband_gt = _cv_father_gt = _cv_mother_gt = ''
            for _gtk, _gtv in v.items():
                if _gtk.startswith('GT_'):
                    _gt_sample = _gtk[3:]
                    for _pm in ped_members:
                        if _pm['individual'] == _gt_sample:
                            if _pm['father'] != '0' and _pm['mother'] != '0':
                                _cv_proband_gt = _gtv
                            elif _pm['sex'] == 'Male' and _pm['father'] == '0':
                                _cv_father_gt = _gtv
                            elif _pm['sex'] == 'Female' and _pm['father'] == '0':
                                _cv_mother_gt = _gtv
            _dash_snv[key] = {
                'Gene': v.get('GENE', ''), 'HGVS': '',
                'Consequence': v.get('CONSEQUENCE', ''),
                'ClinVar': v.get('CLNSIG', ''), 'ClinVar_CLNREVSTAT': v.get('ClinVar_CLNREVSTAT', ''),
                'ACMG': '',
                'Inheritance': '', 'Exomiser_Score': '',
                'Contributing': '',
                'Proband_GT': _cv_proband_gt, 'Father_GT': _cv_father_gt, 'Mother_GT': _cv_mother_gt,
                'Chr': chrom, 'Pos': str(v.get('POS', '')), 'Ref': v.get('REF', ''), 'Alt': v.get('ALT', ''),
                'Disease': v.get('ClinVar_CLNDN', '').replace('_', ' ').replace('&', '; '),
                'MOI': v.get('MOI', ''),
            }
    # Enrich disease from AF-filtered VCF CSQ for variants still missing Disease
    _need_disease = {k for k, v in _dash_snv.items() if not v.get('Disease')}
    if _need_disease:
        if is_per_sample_dash and proband_dash:
            _af_vcf = _first(f'filtering/af/{proband_dash}*af*.vcf.gz')
        else:
            _af_vcf = _first('filtering/af/*dv*af*.vcf.gz')
        for v in parse_vcf_records(_af_vcf, max_records=5000):
            chrom = v.get('CHROM', '')
            key = (chrom, str(v.get('POS', '')), v.get('REF', ''), v.get('ALT', ''))
            if key in _need_disease:
                _disease_val = v.get('ClinVar_CLNDN', '') or v.get('clinvar_trait', '') or v.get('MIM_disease', '') or v.get('Orphanet_disorder', '')
                if _disease_val:
                    _dash_snv[key]['Disease'] = _disease_val.replace('_', ' ').replace('&', '; ')
                    _need_disease.discard(key)
            if not _need_disease:
                break

    # Slivar inheritance
    for mode in ['denovo', 'compound_het', 'recessive', 'x_denovo', 'x_recessive']:
        if is_per_sample_dash and proband_dash:
            _sl_vcf = _first(f'inheritance/slivar/{proband_dash}*slivar_{mode}.vcf.gz')
        else:
            _sl_vcf = _first(f'inheritance/slivar/*dv*slivar_{mode}.vcf.gz')
        for v in parse_slivar_vcf(_sl_vcf, max_records=500):
            chrom = v.get('CHROM', '')
            key = (chrom, str(v.get('POS', '')), v.get('REF', ''), v.get('ALT', ''))
            inh = v.get('Inheritance', '')
            if key in _dash_snv:
                existing = _dash_snv[key].get('Inheritance', '')
                if inh and inh not in existing:
                    _dash_snv[key]['Inheritance'] = f"{existing},{inh}" if existing else inh
            else:
                _dash_snv[key] = {
                    'Gene': v.get('GENE', ''), 'HGVS': '',
                    'Consequence': v.get('CONSEQUENCE', ''),
                    'ClinVar': '', 'ACMG': '', 'Inheritance': inh,
                    'Exomiser_Score': '', 'Contributing': '',
                    'Proband_GT': '', 'Father_GT': '', 'Mother_GT': '',
                    'Chr': chrom, 'Pos': str(v.get('POS', '')), 'Ref': v.get('REF', ''), 'Alt': v.get('ALT', ''),
                }
    # Score and sort
    _HIGH = {'frameshift_variant', 'stop_gained', 'splice_donor_variant', 'splice_acceptor_variant',
             'FRAMESHIFT', 'STOP_GAINED', 'SPLICE_DONOR', 'SPLICE_ACCEPTOR', 'NONSENSE', 'nonsense'}
    for rec in _dash_snv.values():
        s = 0
        cv = rec.get('ClinVar', '').lower().replace(' ', '_')
        _rv2 = rec.get('ClinVar_CLNREVSTAT', '').lower().replace('&', ' ')
        _is_multi2 = 'multiple_submitters' in _rv2 or 'expert_panel' in _rv2 or 'practice_guideline' in _rv2
        _is_single2 = 'single_submitter' in _rv2
        if 'pathogenic' in cv and 'likely' not in cv and 'benign' not in cv and 'conflicting' not in cv:
            if _is_multi2: s += 5
            elif _is_single2: s += 3
            else: s += 1
        elif 'likely_pathogenic' in cv:
            if _is_multi2: s += 4
            elif _is_single2: s += 2
            else: s += 1
        a = rec.get('ACMG', '')
        if a == 'PATHOGENIC': s += 4
        elif a == 'LIKELY_PATHOGENIC': s += 3
        inh = rec.get('Inheritance', '').lower()
        if 'denovo' in inh: s += 3
        if any(t in rec.get('Consequence', '') for t in _HIGH): s += 2
        if 'compound_het' in inh or 'recessive' in inh: s += 2
        try:
            _exo_s2 = float(rec.get('Exomiser_Score', 0))
            if _exo_s2 >= 0.9: s += 5
            elif _exo_s2 >= 0.8: s += 4
            elif _exo_s2 >= 0.6: s += 3
            elif _exo_s2 >= 0.4: s += 2
            elif _exo_s2 >= 0.2: s += 1
        except (ValueError, TypeError):
            pass
        if rec.get('Contributing', '') == '1': s += 2
        rec['_score'] = s
    _dash_snv_sorted = sorted(_dash_snv.values(), key=lambda r: -r.get('_score', 0))
    _dash_snv_top = [v for v in _dash_snv_sorted if v.get('_score', 0) >= 1][:15]

    # Exomiser HTML report link (used in SNV Priority and Exomiser sections)
    _exo_html_rel = ''
    for _ep in glob.glob(os.path.join(output_dir, 'exomiser/*dv*exomiser.html')) + glob.glob(os.path.join(output_dir, 'exomiser/*exomiser.html')):
        _exo_html_rel = '../exomiser/' + os.path.basename(_ep)
        break

    if _dash_snv_top:
        html += '        <div class="card full-width">\n'
        html += '            <div class="card-header">SNV 優先候補 <span class="badge badge-red">優先度スコア</span></div>\n'
        html += '            <div class="card-body">\n'
        html += '            <div style="overflow-x:auto"><table style="width:100%;min-width:1200px;border-collapse:collapse;font-size:0.85em">\n'
        _th = 'padding:10px 12px;font-weight:700;text-shadow:0 1px 2px rgba(0,0,0,0.3);border-right:1px solid rgba(255,255,255,0.2)'
        html += f'            <tr style="color:#fff"><th style="{_th};background:#7b241c">スコア</th><th style="{_th};background:#1a5276">遺伝子</th><th style="{_th};background:#117a65">Caller</th><th style="{_th};background:#1a5276">遺伝形式</th><th style="{_th};background:#1a5276">変異種別</th><th style="{_th};background:#922b21">ClinVar</th><th style="{_th};background:#922b21">ACMG</th><th style="{_th};background:#1a5276">継承</th><th style="{_th};background:#943126">発端者</th><th style="{_th};background:#1a5276">父</th><th style="{_th};background:#b9770e">母</th><th style="{_th};background:#6c3483">Exomiser</th><th style="{_th};background:#1a5276">疾患</th><th style="padding:10px 12px;font-weight:700;background:#1a5276">詳細</th></tr>\n'
        for i, v in enumerate(_dash_snv_top):
            bg = '#fdf2f2' if v['_score'] >= 7 else ('#fff5ee' if v['_score'] >= 5 else ('#fffff0' if v['_score'] >= 3 else '#ffffff'))
            if i % 2 == 1 and v['_score'] < 3:
                bg = '#f8f9fa'
            acmg_color = '#c0392b' if v.get('ACMG') == 'PATHOGENIC' else ('#e67e22' if v.get('ACMG') == 'LIKELY_PATHOGENIC' else '#555')
            cv_disp = v.get('ClinVar', '').replace('_', ' ')
            # Add review star indicator
            _rv = v.get('ClinVar_CLNREVSTAT', '').lower().replace('&', ' ')
            if 'expert_panel' in _rv or 'practice_guideline' in _rv:
                cv_disp += ' ★3'
            elif 'multiple_submitters' in _rv:
                cv_disp += ' ★2'
            elif 'single_submitter' in _rv:
                cv_disp += ' ★1'
            elif cv_disp.strip() and 'no_assertion' in _rv:
                cv_disp += ' ★0'
            inh_disp = v.get('Inheritance', '').replace(',', ', ')
            # Infer parent-of-origin from GTs
            _p_gt = v.get('Proband_GT', ''); _f_gt = v.get('Father_GT', ''); _m_gt = v.get('Mother_GT', '')
            _HET_GTS = ('0/1', '0|1', '1/0', '1|0')
            _REF_GTS = ('0/0', '0|0')
            _HOM_GTS = ('1/1', '1|1')
            _NOCALL_GTS = ('./.', '.|.', '.', '')
            if not inh_disp:
                if _p_gt in _HET_GTS:
                    if _f_gt in _HET_GTS and _m_gt in _REF_GTS:
                        inh_disp = '父由来'
                    elif _m_gt in _HET_GTS and _f_gt in _REF_GTS:
                        inh_disp = '母由来'
                    elif _f_gt in _REF_GTS and _m_gt in _REF_GTS:
                        inh_disp = 'de novo候補'
                    elif _f_gt in _HET_GTS and _m_gt in _HET_GTS:
                        inh_disp = '両親ヘテロ'
                    elif _f_gt in _NOCALL_GTS and _m_gt in _REF_GTS:
                        inh_disp = '母REF (父NC)'
                    elif _m_gt in _NOCALL_GTS and _f_gt in _REF_GTS:
                        inh_disp = '父REF (母NC)'
                    elif _f_gt in _HET_GTS and _m_gt in _NOCALL_GTS:
                        inh_disp = '父ヘテロ (母NC)'
                    elif _m_gt in _HET_GTS and _f_gt in _NOCALL_GTS:
                        inh_disp = '母ヘテロ (父NC)'
                    elif _f_gt in _NOCALL_GTS and _m_gt in _NOCALL_GTS:
                        inh_disp = '両親NC'
                elif _p_gt in _HOM_GTS:
                    if _f_gt in _HET_GTS and _m_gt in _HET_GTS:
                        inh_disp = 'AR (両親キャリア)'
                    elif _f_gt in _HET_GTS and _m_gt in _NOCALL_GTS:
                        inh_disp = 'AR? (父キャリア, 母NC)'
                    elif _m_gt in _HET_GTS and _f_gt in _NOCALL_GTS:
                        inh_disp = 'AR? (母キャリア, 父NC)'
                    elif _f_gt in _REF_GTS and _m_gt in _REF_GTS:
                        inh_disp = 'de novo HOM?'
                elif _p_gt in _REF_GTS:
                    inh_disp = '非罹患'
            _snv_chr = v.get('Chr', ''); _snv_pos = v.get('Pos', ''); _snv_ref = v.get('Ref', ''); _snv_alt = v.get('Alt', '')
            # Gene links to filtered Excel (ClinVar P/LP or HIGH impact - small files)
            if not hasattr(generate_dashboard_html, '_gene_xlsx_rel'):
                generate_dashboard_html._gene_xlsx_rel = ''
                _small_xlsx = (
                    glob.glob(os.path.join(output_dir, 'clinvar/*dv*PLP*.xlsx'))
                    + glob.glob(os.path.join(output_dir, 'high_damage/*dv*HIGH*.xlsx'))
                    + glob.glob(os.path.join(output_dir, 'high_damage/*dv*clinvar*.xlsx'))
                )
                if _small_xlsx:
                    generate_dashboard_html._gene_xlsx_rel = '../' + os.path.relpath(_small_xlsx[0], output_dir)
            _vep_xlsx = generate_dashboard_html._gene_xlsx_rel
            _snv_gene_td = f'<a href="{_vep_xlsx}" style="color:#1a5276;text-decoration:none;border-bottom:2px solid #2980b9;font-weight:700" title="ClinVar P/LP Excel で確認">{v["Gene"]}</a>' if _vep_xlsx else v["Gene"]
            # Caller badge
            _snv_caller = v.get('_caller', '')
            _caller_bg = '#27ae60' if _snv_caller == 'DV+GATK' else ('#e74c3c' if _snv_caller == 'DV' else '#2980b9')
            _caller_label = _snv_caller if _snv_caller else '-'
            html += f'            <tr style="background:{bg};border-bottom:1px solid #eee">'
            html += f'<td style="padding:6px 10px;text-align:center;font-weight:bold;color:#c0392b">{v["_score"]}</td>'
            html += f'<td style="padding:6px 10px;font-weight:bold">{_snv_gene_td}</td>'
            html += f'<td style="padding:6px 10px;text-align:center"><span style="background:{_caller_bg};color:#fff;padding:2px 6px;border-radius:3px;font-size:0.75em;font-weight:700">{_caller_label}</span></td>'
            _moi = v.get('MOI', '')
            _moi_color = '#e74c3c' if _moi == 'AD' else '#2980b9' if _moi == 'AR' else '#8e44ad' if _moi.startswith('X') else '#555'
            html += f'<td style="padding:6px 10px;text-align:center;font-weight:600;color:{_moi_color}">{_moi}</td>'
            html += f'<td style="padding:6px 10px;font-size:0.9em">{v["Consequence"]}</td>'
            html += f'<td style="padding:6px 10px;color:#c0392b;font-weight:600">{cv_disp}</td>'
            html += f'<td style="padding:6px 10px;color:{acmg_color};font-weight:600">{v.get("ACMG", "")}</td>'
            _inh_c = '#e74c3c' if 'de novo' in inh_disp.lower() or 'denovo' in inh_disp.lower() else '#27ae60' if '父由来' in inh_disp or '母由来' in inh_disp else '#8e44ad' if 'AR' in inh_disp or '両親' in inh_disp else '#95a5a6' if 'NC' in inh_disp else '#2980b9' if inh_disp else '#ccc'
            html += f'<td style="padding:6px 10px;color:{_inh_c};font-weight:600;font-size:0.85em">{inh_disp}</td>'
            def _gt_cell(gt_val, role=''):
                """Format GT cell with color coding and no-call tooltip"""
                if not gt_val or gt_val in ('./.', '.|.', '.'):
                    return f'<td style="padding:6px 10px;font-family:monospace;color:#bbb" title="{role}: ジェノタイプ未判定 (カバレッジ不足またはクオリティ不足)"><span style="cursor:help;border-bottom:1px dashed #ccc">./.</span></td>'
                elif '1/1' in gt_val:
                    return f'<td style="padding:6px 10px;font-family:monospace;color:#c0392b;font-weight:bold">{gt_val}</td>'
                elif '0/1' in gt_val or '1/0' in gt_val:
                    return f'<td style="padding:6px 10px;font-family:monospace;color:#e67e22;font-weight:bold">{gt_val}</td>'
                elif '0/0' in gt_val:
                    return f'<td style="padding:6px 10px;font-family:monospace;color:#27ae60">{gt_val}</td>'
                else:
                    return f'<td style="padding:6px 10px;font-family:monospace">{gt_val}</td>'
            html += _gt_cell(v.get('Proband_GT', ''), '発端者')
            html += _gt_cell(v.get('Father_GT', ''), '父')
            html += _gt_cell(v.get('Mother_GT', ''), '母')
            html += f'<td style="padding:6px 10px;text-align:center">{v.get("Exomiser_Score", "")}</td>'
            # Disease column
            _disease_disp = v.get('Disease', '')
            if _disease_disp and len(_disease_disp) > 40:
                _disease_disp = _disease_disp[:38] + '...'
            html += f'<td style="padding:6px 10px;font-size:0.85em" title="{v.get("Disease", "")}">{_disease_disp}</td>'
            # Details links (annotation Excel files)
            _detail_links = []
            _snv_franklin = f'https://franklin.genoox.com/clinical-db/variant/snp/{_snv_chr}-{_snv_pos}-{_snv_ref}-{_snv_alt}-hg38' if _snv_chr and _snv_pos and _snv_ref and _snv_alt else ''
            if _snv_franklin:
                _detail_links.append(f'<a href="{_snv_franklin}" target="_blank" style="color:#2980b9;text-decoration:none" title="Franklin">F</a>')
            if _exo_html_rel:
                _detail_links.append(f'<a href="{_exo_html_rel}" target="_blank" style="color:#8e44ad;text-decoration:none" title="Exomiser HTML">E</a>')
            # Link to ClinVar PLP Excel
            _cv_xlsx_rel = ''
            for _cp in glob.glob(os.path.join(output_dir, 'clinvar/*dv*PLP*.xlsx')) + glob.glob(os.path.join(output_dir, 'high_damage/*dv*clinvar*.xlsx')):
                _cv_xlsx_rel = '../' + os.path.relpath(_cp, output_dir)
                break
            if _cv_xlsx_rel and v.get('ClinVar') and 'athogenic' in v.get('ClinVar', '').lower():
                _detail_links.append(f'<a href="{_cv_xlsx_rel}" style="color:#e74c3c;text-decoration:none" title="ClinVar P/LP Excel">C</a>')
            html += f'<td style="padding:6px 10px;text-align:center">{" ".join(_detail_links)}</td></tr>\n'
        html += '            </table></div>\n'
        html += '            <div style="margin-top:10px;font-size:0.8em;color:#666;background:#f8f9fa;padding:8px 12px;border-radius:6px;border-left:3px solid #2980b9">\n'
        html += '            <div style="margin-bottom:4px"><strong>凡例:</strong></div>\n'
        html += '            <div style="margin-bottom:3px"><strong>継承:</strong> 父由来 = 発端者ヘテロ+父ヘテロ+母REF | 母由来 = 発端者ヘテロ+母ヘテロ+父REF | de novo候補 = 発端者ヘテロ+両親REF | 両親ヘテロ = AR候補</div>\n'
        html += '            <div style="margin-bottom:3px"><strong>GT:</strong> <span style="color:#e67e22;font-weight:bold">0/1</span>=ヘテロ <span style="color:#c0392b;font-weight:bold">1/1</span>=ホモ <span style="color:#27ae60">0/0</span>=REF <span style="color:#bbb;border-bottom:1px dashed #ccc">./.</span>=No Call (カバレッジ不足またはクオリティ不足でジェノタイプ未判定)</div>\n'
        html += '            <div style="margin-bottom:3px"><strong>NC (No Call):</strong> 該当ポジションで親のシーケンスカバレッジが不足 (DP&lt;{0}) またはGQ&lt;{1}のため、バリアントコーラーが信頼性のあるジェノタイプを出力できなかった。de novoの可能性を否定できない。</div>\n'.format(10, 20)
        html += '            <div><strong>Caller:</strong> <span style="background:#e74c3c;color:#fff;padding:1px 5px;border-radius:3px;font-size:0.85em">DV</span>=DeepVariant <span style="background:#2980b9;color:#fff;padding:1px 5px;border-radius:3px;font-size:0.85em">GATK</span>=HaplotypeCaller <span style="background:#27ae60;color:#fff;padding:1px 5px;border-radius:3px;font-size:0.85em">DV+GATK</span>=両方で検出</div>\n'
        html += '            </div>\n'
        html += '            <div style="margin-top:6px;font-size:0.8em;color:#888">スコア = ClinVar P★2+(+5/+4) ★1(+3/+2) ★0(+1) + ACMG(+4/+3) + Exomiser≥0.9(+5) ≥0.8(+4) ≥0.6(+3) ≥0.4(+2) ≥0.2(+1) + de novo(+3) + 高インパクト(+2) + 劣性/複合ヘテロ(+2) + Contributing(+2)</div>\n'
        html += '            </div>\n        </div>\n'

    html += '        <div class="card full-width">\n'
    _exo_html_gatk_rel = ''
    for _ep in glob.glob(os.path.join(output_dir, 'exomiser/*gatk*exomiser.html')):
        _exo_html_gatk_rel = '../exomiser/' + os.path.basename(_ep)
        break
    html += '            <div class="card-header">Exomiser 上位遺伝子 + バリアント <span class="badge badge-purple">hiPhive</span>'
    if _exo_html_rel:
        html += f' <a href="{_exo_html_rel}" target="_blank" style="font-size:0.75em;font-weight:normal;color:#e74c3c;margin-left:8px">DV Exomiser HTML →</a>'
    if _exo_html_gatk_rel:
        html += f' <a href="{_exo_html_gatk_rel}" target="_blank" style="font-size:0.75em;font-weight:normal;color:#2980b9;margin-left:8px">GATK Exomiser HTML →</a>'
    html += '</div>\n'
    html += '            <div class="card-body">\n'
    gene_idx = 0
    for g in exo_genes:
        gene_idx += 1
        if gene_idx == 4 and len(exo_genes) > 3:
            remaining = len(exo_genes) - 3
            html += f'                <details style="margin-top:12px"><summary style="cursor:pointer;font-weight:600;color:#8e44ad;font-size:0.9em;padding:8px 0">残り {remaining} 遺伝子を表示</summary>\n'
        score = float(g['Combined_Score']) if g['Combined_Score'] else 0
        pheno = float(g['Pheno_Score']) if g['Pheno_Score'] else 0
        var_score = float(g['Variant_Score']) if g['Variant_Score'] else 0
        gene_key = f'{g["Rank"]}_{g["Gene"]}_{g["MOI"]}'
        gene_vars = exo_var_by_gene.get(gene_key, [])
        # Gene header row
        _gcaller = g.get('_caller', 'DV')
        _gcaller_bg = '#27ae60' if '+' in _gcaller else ('#e74c3c' if 'DV' in _gcaller else '#2980b9')
        html += f'                <div style="background:#f5eef8;padding:10px 14px;margin-top:8px;border-radius:6px;border-left:4px solid #8e44ad">\n'
        html += f'                  <strong>#{g["Rank"]} {g["Gene"]}</strong> ({g["MOI"]}) '
        html += f'<span style="background:{_gcaller_bg};color:#fff;padding:1px 5px;border-radius:3px;font-size:0.7em;font-weight:700;margin-left:4px">{_gcaller}</span> &nbsp; '
        html += f'統合: <strong>{score:.4f}</strong> | 表現型: {pheno:.4f} | バリアント: {var_score:.4f}\n'
        html += f'                </div>\n'
        # Variant details table - full-width, horizontal scrollable
        if gene_vars:
            html += '                <div style="overflow-x:auto;margin-left:4px">\n'
            html += '                <table style="width:100%;min-width:1100px;font-size:0.82em;border-collapse:collapse">\n'
            _exth = 'padding:6px 8px;font-weight:700;color:#fff;text-shadow:0 1px 2px rgba(0,0,0,0.3);white-space:nowrap'
            html += f'                <tr><th style="{_exth};background:#b9770e;width:2%">CV</th><th style="{_exth};background:#1a5276;width:14%">HGVS</th><th style="{_exth};background:#1a5276;width:6%">分類</th><th style="{_exth};background:#922b21;width:5%">ACMG</th><th style="{_exth};background:#1a5276;width:5%">根拠</th><th style="{_exth};background:#922b21;width:5%">ClinVar</th><th style="{_exth};background:#6c3483;width:3%">継承</th><th style="{_exth};background:#943126;width:3%">発端者</th><th style="{_exth};background:#1a5276;width:3%">父</th><th style="{_exth};background:#b9770e;width:3%">母</th><th style="{_exth};background:#117a65;width:3%">Caller</th><th style="{_exth};background:#1a5276;width:4%">頻度</th><th style="{_exth};background:#943126;width:3%">gnomAD<br>Hom</th><th style="{_exth};background:#117a65;width:4%">ToMMo</th><th style="{_exth};background:#117a65;width:3%">ToMMo<br>Hom</th><th style="{_exth};background:#1a5276;width:12%">疾患</th><th style="{_exth};background:#1a5276;width:3%">リンク</th></tr>\n'
            for v in gene_vars:
                # Contributing variant indicator
                cv_icon = '&#9733;' if v['Contributing'] == '1' else ''
                # ACMG color coding
                acmg = v['ACMG'].replace('_', ' ').title() if v['ACMG'] else ''
                acmg_color = '#e74c3c' if 'PATHOGENIC' in v['ACMG'].upper() else '#e67e22' if 'LIKELY' in v['ACMG'].upper() and 'PATHOGENIC' in v['ACMG'].upper() else '#95a5a6' if 'BENIGN' in v['ACMG'].upper() else '#3498db'
                # Functional class cleanup
                func = v['Functional_Class'].replace('_', ' ') if v['Functional_Class'] else ''
                # HGVS - truncate if too long
                hgvs = v['HGVS']
                if hgvs and ':' in hgvs:
                    # Show gene:cDNA:protein format, truncated
                    hgvs_parts = hgvs.split(':')
                    if len(hgvs_parts) >= 4:
                        hgvs_short = f'{hgvs_parts[2]}:{hgvs_parts[3]}'
                    elif len(hgvs_parts) >= 3:
                        hgvs_short = f'{hgvs_parts[1]}:{hgvs_parts[2]}'
                    else:
                        hgvs_short = hgvs
                else:
                    hgvs_short = hgvs or f'chr{v["Contig"]}:{v["Start"]} {v["Ref"]}>{v["Alt"]}'
                hgvs_display = hgvs_short[:45] + '...' if len(hgvs_short) > 45 else hgvs_short
                # Genotype - split trio GT using VCF sample order
                _full_gt = v['Genotype'] if v['Genotype'] else ''
                _gt_parts = _full_gt.split(':') if _full_gt else []
                gt = ''
                _exo_f_gt = ''
                _exo_m_gt = ''
                if _vcf_sample_order and len(_gt_parts) == len(_vcf_sample_order):
                    for _gi, _grole in enumerate(_vcf_sample_order):
                        if _grole == 'proband':
                            gt = _gt_parts[_gi]
                        elif _grole == 'father':
                            _exo_f_gt = _gt_parts[_gi]
                        elif _grole == 'mother':
                            _exo_m_gt = _gt_parts[_gi]
                elif _gt_parts:
                    gt = _gt_parts[0]
                # Frequency
                freq = v['Max_Freq']  # 既に分率(AF)へ変換済み
                if freq:
                    try:
                        freq_val = float(freq)
                        if freq_val <= 0:
                            freq = '新規'
                        elif freq_val >= 0.001:
                            freq = f'{freq_val:.4f}'
                        else:
                            freq = f'{freq_val:.2e}'  # 微小AFは指数表記（.4fだと0.0000に潰れる）
                    except ValueError:
                        pass
                else:
                    freq = '新規'
                # ClinVar
                clinvar = v['ClinVar'].replace('_', ' ').title() if v['ClinVar'] else ''
                # Disease - truncate
                disease = v['Disease_Name'][:35] + '...' if v['Disease_Name'] and len(v['Disease_Name']) > 35 else (v['Disease_Name'] or '')
                # ACMG evidence
                evidence = v['ACMG_Evidence'] if v['ACMG_Evidence'] else ''
                html += f'                <tr><td style="color:#e67e22;font-size:1.2em">{cv_icon}</td>'
                html += f'<td title="{hgvs or ""}" style="font-family:monospace;font-size:0.9em">{hgvs_display}</td>'
                html += f'<td>{func}</td>'
                html += f'<td style="color:{acmg_color};font-weight:bold">{acmg}</td>'
                html += f'<td style="font-family:monospace;font-size:0.8em">{evidence}</td>'
                html += f'<td>{clinvar}</td>'
                # Inheritance mode from Slivar data + parent-of-origin inference
                contig_lookup = v.get('Contig', '')
                chr_contig_lookup = contig_lookup if contig_lookup.startswith('chr') else f'chr{contig_lookup}'
                parent_key = (chr_contig_lookup, str(v.get('Start', '')), v.get('Ref', ''), v.get('Alt', ''))
                _exo_inh = _dash_snv.get(parent_key, {}).get('Inheritance', '')
                # Infer parent-of-origin from GTs if no Slivar inheritance
                if not _exo_inh and gt:
                    _ef = _exo_f_gt or father_gt_map.get(parent_key, '')
                    _em = _exo_m_gt or mother_gt_map.get(parent_key, '')
                    _HET = ('0/1', '0|1', '1/0', '1|0')
                    _REF = ('0/0', '0|0')
                    _NC = ('./.', '.|.', '.', '')
                    if gt in _HET:
                        if _ef in _HET and _em in _REF:
                            _exo_inh = '父由来'
                        elif _em in _HET and _ef in _REF:
                            _exo_inh = '母由来'
                        elif _ef in _REF and _em in _REF:
                            _exo_inh = 'de novo候補'
                        elif _ef in _HET and _em in _HET:
                            _exo_inh = '両親ヘテロ'
                        elif _ef in _NC and _em in _REF:
                            _exo_inh = '母REF (父NC)'
                        elif _em in _NC and _ef in _REF:
                            _exo_inh = '父REF (母NC)'
                        elif _ef in _HET and _em in _NC:
                            _exo_inh = '父ヘテロ (母NC)'
                        elif _em in _HET and _ef in _NC:
                            _exo_inh = '母ヘテロ (父NC)'
                        elif _ef in _NC and _em in _NC:
                            _exo_inh = '両親NC'
                _inh_color = '#e74c3c' if 'denovo' in _exo_inh.lower() or 'de novo' in _exo_inh else '#27ae60' if '父由来' in _exo_inh or '母由来' in _exo_inh else '#8e44ad' if 'AR' in _exo_inh or '両親' in _exo_inh else '#95a5a6' if 'NC' in _exo_inh else ('#2980b9' if _exo_inh else '#999')
                html += f'<td style="font-size:0.8em;color:{_inh_color};font-weight:{"bold" if _exo_inh else "normal"}">{_exo_inh}</td>'
                # GT cells with color coding and no-call tooltip
                def _exo_gt_cell(gv, role=''):
                    if not gv or gv in ('./.', '.|.', '.'):
                        return f'<td style="font-family:monospace;color:#bbb" title="{role}: ジェノタイプ未判定 (カバレッジ不足/クオリティ不足)"><span style="cursor:help;border-bottom:1px dashed #ccc">./.</span></td>'
                    gc = '#c0392b' if '1/1' in gv else '#e67e22' if '0/1' in gv or '1/0' in gv else '#27ae60' if '0/0' in gv else '#95a5a6'
                    return f'<td style="font-family:monospace;color:{gc};font-weight:{"bold" if "1" in gv else "normal"}">{gv}</td>'
                html += _exo_gt_cell(gt, '発端者')
                # Parent genotypes - prefer from Exomiser GENOTYPE split, fallback to bcftools
                f_gt = _exo_f_gt or father_gt_map.get(parent_key, '')
                m_gt = _exo_m_gt or mother_gt_map.get(parent_key, '')
                html += _exo_gt_cell(f_gt, '父')
                html += _exo_gt_cell(m_gt, '母')
                # Caller badge
                _vcaller = v.get('_caller', 'DV')
                _vcaller_bg = '#27ae60' if _vcaller == 'DV+GATK' else ('#e74c3c' if _vcaller == 'DV' else '#2980b9')
                html += f'<td style="text-align:center"><span style="background:{_vcaller_bg};color:#fff;padding:1px 5px;border-radius:3px;font-size:0.7em;font-weight:700">{_vcaller}</span></td>'
                html += f'<td>{freq}</td>'
                # gnomAD nhomalt
                _gnomad_nhom = v.get('gnomAD_nhomalt', '')
                html += f'<td style="font-size:0.85em;text-align:center">{_gnomad_nhom}</td>'
                # ToMMo AF
                _tommo_val = v.get('ToMMo_AF', '')
                if _tommo_val:
                    try:
                        _tv = float(_tommo_val)
                        _tommo_display = f'{_tv:.4f}' if _tv > 0 else ''
                    except ValueError:
                        _tommo_display = _tommo_val
                else:
                    _tommo_display = ''
                html += f'<td style="font-size:0.85em">{_tommo_display}</td>'
                _tommo_nhom = v.get('ToMMo_nhomalt', '')
                html += f'<td style="font-size:0.85em;text-align:center">{_tommo_nhom}</td>'
                # Disease - enrich from dashboard merged data if Exomiser Disease_Name is empty
                if not disease:
                    disease = _dash_snv.get(parent_key, {}).get('Disease', '')
                    if disease and len(disease) > 35:
                        disease = disease[:33] + '...'
                html += f'<td style="font-size:0.85em" title="{v.get("Disease_Name", "") or _dash_snv.get(parent_key, {}).get("Disease", "")}">{disease}</td>'
                # Franklin link
                contig = v.get('Contig', '')
                start = v.get('Start', '')
                ref_a = v.get('Ref', '')
                alt_a = v.get('Alt', '')
                if contig and start and ref_a and alt_a:
                    chr_prefix = contig if contig.startswith('chr') else f'chr{contig}'
                    franklin_url = f'https://franklin.genoox.com/clinical-db/variant/snp/{chr_prefix}-{start}-{ref_a}-{alt_a}-hg38'
                    html += f'<td><a href="{franklin_url}" target="_blank" style="color:#2980b9;text-decoration:none" title="Franklin で確認">Franklin</a></td>'
                else:
                    html += '<td></td>'
                html += '</tr>\n'
            html += '                </table>\n'
            html += '                </div>\n'
    if gene_idx >= 4:
        html += '                </details>\n'
    if not exo_genes:
        html += '                <p style="color:#999">Exomiser結果がありません</p>\n'
    html += '            </div>\n        </div>\n'

    # ── Exomiser ACMG Summary Card ──
    if exo_variants:
        acmg_counts = {}
        for v in exo_variants:
            cls = v.get('ACMG', '')
            if cls:
                acmg_counts[cls] = acmg_counts.get(cls, 0) + 1
        p_cnt = acmg_counts.get('PATHOGENIC', 0)
        lp_cnt = acmg_counts.get('LIKELY_PATHOGENIC', 0)
        vus_cnt = acmg_counts.get('UNCERTAIN_SIGNIFICANCE', 0)
        lb_cnt = acmg_counts.get('LIKELY_BENIGN', 0)
        b_cnt = acmg_counts.get('BENIGN', 0)
        html += '        <div class="card">\n'
        html += '            <div class="card-header">Exomiser ACMG 分類 <span class="badge badge-purple">Jannovar</span></div>\n'
        html += '            <div class="card-body"><div class="metric-grid">\n'
        for label, val, color in [
            ('病的', p_cnt, '#e74c3c'),
            ('病的疑い', lp_cnt, '#e67e22'),
            ('VUS', vus_cnt, '#3498db'),
            ('良性疑い', lb_cnt, '#27ae60'),
            ('良性', b_cnt, '#95a5a6'),
        ]:
            css = 'alert' if val > 0 and label in ('病的', '病的疑い') else ''
            html += f'                <div class="metric"><div class="value {css}" style="color:{color}">{val}</div><div class="label">{label}</div></div>\n'
        html += '            </div>\n'
        # Top P/LP variants detail
        plp_variants = [v for v in exo_variants if v.get('ACMG', '') in ('PATHOGENIC', 'LIKELY_PATHOGENIC')]
        if plp_variants:
            html += '            <div style="margin-top:10px;font-size:0.85em">\n'
            html += '            <strong>P/LP バリアント:</strong>\n'
            html += '            <table style="width:100%;font-size:0.9em"><tr><th>遺伝子</th><th>HGVS</th><th>ACMG</th><th>根拠</th><th>疾患</th></tr>\n'
            for v in plp_variants[:20]:
                acmg_label = v['ACMG'].replace('_', ' ').title()
                acmg_color = '#e74c3c' if v['ACMG'] == 'PATHOGENIC' else '#e67e22'
                hgvs = v.get('HGVS', '')
                if hgvs and len(hgvs) > 50:
                    hgvs = hgvs[:50] + '...'
                _plp_contig = v.get('Contig', '')
                _plp_chr = _plp_contig if _plp_contig.startswith('chr') else f'chr{_plp_contig}'
                _plp_franklin = f'https://franklin.genoox.com/clinical-db/variant/snp/{_plp_chr}-{v.get("Start","")}-{v.get("Ref","")}-{v.get("Alt","")}-hg38' if _plp_chr and v.get('Start') and v.get('Ref') and v.get('Alt') else ''
                _plp_gene_td = f'<a href="{_plp_franklin}" target="_blank" style="color:#2c3e50;text-decoration:none;border-bottom:1px dashed #e74c3c" title="Franklin で詳細を確認">{v["Gene"]}</a>' if _plp_franklin else v["Gene"]
                html += f'            <tr><td><strong>{_plp_gene_td}</strong></td>'
                html += f'<td style="font-family:monospace;font-size:0.9em">{hgvs}</td>'
                html += f'<td style="color:{acmg_color};font-weight:bold">{acmg_label}</td>'
                html += f'<td style="font-family:monospace;font-size:0.8em">{v.get("ACMG_Evidence", "")}</td>'
                html += f'<td>{v.get("Disease_Name", "")[:40]}</td></tr>\n'
            html += '            </table></div>\n'
        html += '            </div>\n        </div>\n'

    # ── SV Card ──
    html += '        <div class="card">\n'
    html += '            <div class="card-header">構造変異 <span class="badge badge-teal">3ツール</span></div>\n'
    html += '            <div class="card-body">\n'
    html += '                <table><tr><th>ツール</th>'
    for s in samples_long:
        html += f'<th>{short_sample(s)}</th>'
    html += '</tr>\n'
    for caller in ['manta', 'delly', 'smoove']:
        html += f'                <tr><td>{caller.capitalize()}</td>'
        for s in samples_long:
            suffix = f'_{caller}_sv' if caller == 'manta' else f'_{caller}'
            vcf = os.path.join(output_dir, f'sv/{caller}/{s}{suffix}.vcf.gz')
            html += f'<td>{count_vcf(vcf)}</td>'
        html += '</tr>\n'
    html += f'                <tr><td><strong>SURVIVOR</strong></td><td colspan="{len(samples_long)}">{count_vcf(os.path.join(output_dir, "sv/survivor/merged_sv_survivor_merged.vcf.gz"))}</td></tr>\n'
    html += '                </table>\n'
    html += '            </div>\n        </div>\n'

    # ── CNV Summary Card (Comprehensive) ──
    html += '        <div class="card full-width">\n'
    html += '            <div class="card-header">CNV 解析サマリー <span class="badge badge-teal">コピー数変異</span></div>\n'
    html += '            <div class="card-body">\n'

    # --- 1. Pipeline tool status table ---
    _cnv_tools = []
    # CNVkit
    _cnvkit_counts = {}
    for s in samples_long:
        cns = glob.glob(os.path.join(output_dir, f'cnv/cnvkit/{s}*.call.cns'))
        _cnvkit_counts[short_sample(s)] = len(parse_cns_calls(cns[0])) if cns else 0
    _cnvkit_total = sum(_cnvkit_counts.values())
    _cnvkit_status = '&#9989;' if _cnvkit_total > 0 else '&#9888;'
    _cnv_tools.append(('CNVkit', _cnvkit_status, ', '.join(f'{k}:{v}' for k, v in _cnvkit_counts.items()),
                        'WGS/WES対応のリードデプス法CNV検出。log2比で欠失/重複を検出',
                        'Talevich et al., 2016'))
    # GATK gCNV
    _gcnv_counts = {}
    for s in samples_long:
        gcnv = glob.glob(os.path.join(output_dir, f'cnv/gatk_gcnv/{s}*_gcnv_segments.vcf.gz'))
        _gcnv_counts[short_sample(s)] = count_vcf(gcnv[0]) if gcnv else 0
    _gcnv_total = sum(_gcnv_counts.values())
    _gcnv_status = '&#9989;' if _gcnv_total > 0 else '&#9888;'
    _cnv_tools.append(('GATK gCNV', _gcnv_status, ', '.join(f'{k}:{v}' for k, v in _gcnv_counts.items()),
                        'GATK生殖細胞系CNV検出。ベイズモデルでコピー数セグメンテーション',
                        'GATK Best Practices'))
    # ExomeDepth
    _exdepth_counts = {}
    for s in samples_long:
        ed = glob.glob(os.path.join(output_dir, f'cnv/exomedepth/{s}*_exomedepth.vcf.gz'))
        _exdepth_counts[short_sample(s)] = count_vcf(ed[0]) if ed else -1
    _exdepth_total = sum(max(0, v) for v in _exdepth_counts.values())
    _exdepth_ran = any(v >= 0 for v in _exdepth_counts.values())
    _exdepth_status = '&#9989;' if _exdepth_total > 0 else ('&#9888; 0件' if _exdepth_ran else '&#10060;')
    _cnv_tools.append(('ExomeDepth', _exdepth_status,
                        ', '.join(f'{k}:{max(0,v)}' for k, v in _exdepth_counts.items()) if _exdepth_ran else '-',
                        'ベータ二項モデルによる欠失/重複検出。WES最適化',
                        'Plagnol et al., 2012'))
    # Excavator2
    _exc2_counts = {}
    for s in samples_long:
        exc2 = glob.glob(os.path.join(output_dir, f'cnv/excavator2/{s}*_excavator2.vcf.gz'))
        _exc2_counts[short_sample(s)] = count_vcf(exc2[0]) if exc2 else -1
    _exc2_total = sum(max(0, v) for v in _exc2_counts.values())
    _exc2_ran = any(v >= 0 for v in _exc2_counts.values())
    _exc2_status = '&#9989;' if _exc2_total > 0 else ('&#9888; 0件' if _exc2_ran else '&#10060;')
    _cnv_tools.append(('Excavator2', _exc2_status,
                        ', '.join(f'{k}:{max(0,v)}' for k, v in _exc2_counts.items()) if _exc2_ran else '-',
                        'WES特化CNV caller。リードカウントベースの欠失/重複検出',
                        'Magi et al., 2013'))
    # clinCNV
    _clincnv_done = glob.glob(os.path.join(output_dir, 'cnv/clincnv/*.done'))
    _clincnv_results = glob.glob(os.path.join(output_dir, 'cnv/clincnv/*results*'))
    _clincnv_status = '&#9989;' if _clincnv_results else ('&#9888; 結果なし' if _clincnv_done else '&#10060;')
    _cnv_tools.append(('clinCNV', _clincnv_status, '-',
                        '臨床用CNV caller。WGS/WES両対応、トリオ解析可能',
                        'Demidov et al., 2022'))
    # CNV Ensemble
    ensemble_vcf = os.path.join(output_dir, 'cnv/ensemble/cnv_ensemble_v2.vcf.gz')
    if not os.path.exists(ensemble_vcf):
        ensemble_vcf = os.path.join(output_dir, 'cnv/ensemble/cnv_ensemble_merged.vcf.gz')
    if not os.path.exists(ensemble_vcf):
        ensemble_vcf = os.path.join(output_dir, 'cnv/ensemble/cnv_ensemble_cnv_ensemble.vcf.gz')
    ensemble_count = count_vcf(ensemble_vcf)
    _ens_status = '&#9989;' if ensemble_count > 0 else '&#9888; 0件'
    _cnv_tools.append(('CNV Ensemble', _ens_status, f'{ensemble_count} 一致',
                        '複数ツール統合（≥2ツール一致で信頼度向上）',
                        ''))
    # ClassifyCNV
    classifycnv_dir = os.path.join(output_dir, 'cnv/classifycnv')
    classifycnv_tsv = glob.glob(os.path.join(classifycnv_dir, '*/ClassifyCNV_results.tsv'))
    _classify_summary = ''
    _classify_p = _classify_lp = _classify_vus = _classify_b = 0
    if classifycnv_tsv:
        try:
            with open(classifycnv_tsv[0]) as f:
                for line in f:
                    if line.startswith('#') or line.startswith('chr\t') or line.startswith('CHROM'):
                        continue
                    parts = line.strip().split('\t')
                    cls_field = parts[-1] if parts else ''
                    if 'Pathogenic' in cls_field and 'Likely' not in cls_field: _classify_p += 1
                    elif 'Likely Pathogenic' in cls_field or 'Likely pathogenic' in cls_field: _classify_lp += 1
                    elif 'VUS' in cls_field or 'Uncertain' in cls_field: _classify_vus += 1
                    elif 'Benign' in cls_field: _classify_b += 1
        except Exception:
            pass
        _classify_total = _classify_p + _classify_lp + _classify_vus + _classify_b
        _classify_summary = f'P:{_classify_p} LP:{_classify_lp} VUS:{_classify_vus} B:{_classify_b}' if _classify_total > 0 else '分類対象なし'
    _classify_status = '&#9989;' if _classify_p + _classify_lp > 0 else ('&#9888;' if classifycnv_tsv else '&#10060;')
    _cnv_tools.append(('ClassifyCNV', _classify_status, _classify_summary,
                        'ACMG/ClinGen基準でCNVを5段階分類（P/LP/VUS/LB/B）',
                        'Gurbich & Ilinsky, 2020'))
    # AnnotSV
    _annotsv_files = glob.glob(os.path.join(output_dir, 'cnv/annotsv/*_annotsv.tsv')) + glob.glob(os.path.join(output_dir, 'sv/annotsv/*_annotsv.tsv'))
    _annotsv_has_data = False
    for af in _annotsv_files:
        try:
            with open(af) as fh:
                lines = fh.readlines()
                if len(lines) > 1:
                    _annotsv_has_data = True
                    break
        except Exception:
            pass
    _annotsv_status = '&#9989;' if _annotsv_has_data else ('&#9888; ヘッダのみ' if _annotsv_files else '&#10060;')
    _cnv_tools.append(('AnnotSV', _annotsv_status, f'{len(_annotsv_files)} files',
                        'SV/CNV臨床注釈付与（OMIM, ClinGen, DGV, gnomAD-SV）',
                        'Geoffroy et al., 2018'))

    # Render pipeline table
    html += '                <div style="font-weight:bold;margin-bottom:8px;font-size:0.95em">CNV 解析パイプライン</div>\n'
    html += '                <table style="width:100%;border-collapse:collapse;font-size:0.85em">\n'
    html += '                <tr style="color:#fff;font-weight:700;text-shadow:0 1px 2px rgba(0,0,0,0.3)"><th style="padding:8px 10px;background:#1a5276">ツール</th><th style="padding:8px 10px;background:#1a5276">状態</th><th style="padding:8px 10px;background:#1a5276">検出数</th><th style="padding:8px 10px;background:#1a5276">説明</th><th style="padding:8px 10px;background:#1a5276">文献</th></tr>\n'
    for i, (name, status, calls, desc, ref) in enumerate(_cnv_tools):
        bg = '#f8f9fa' if i % 2 == 1 else '#ffffff'
        html += f'                <tr style="background:{bg};border-bottom:1px solid #eee"><td style="padding:5px 8px;font-weight:bold">{name}</td><td style="padding:5px 8px;text-align:center">{status}</td><td style="padding:5px 8px;font-family:monospace;font-size:0.9em">{calls}</td><td style="padding:5px 8px;font-size:0.9em">{desc}</td><td style="padding:5px 8px;font-size:0.8em;color:#888">{ref}</td></tr>\n'
    html += '                </table>\n'

    # --- 2. CNVkit significant calls per sample ---
    # Known disease-related CNV genes (OMIM, ClinGen HI/TS)
    _CNV_DISEASE_GENES = {
        'DMD', 'SMN1', 'SMN2', 'PMP22', 'MECP2', 'NF1', 'NF2', 'RB1', 'TP53', 'BRCA1', 'BRCA2',
        'APC', 'MLH1', 'MSH2', 'MSH6', 'STK11', 'PTEN', 'VHL', 'WT1', 'CFTR', 'PKD1', 'PKD2',
        'SHOX', 'SRY', 'SOX9', 'NIPBL', 'EHMT1', 'FOXP2', 'TCF4', 'MEF2C', 'KANSL1',
        'ELN', 'RAI1', 'MBD5', 'SATB2', 'FOXG1', 'CDKL5', 'ARX', 'SLC6A3',
        'NRXN1', 'CNTN4', 'PARK2', 'LINGO2', 'DLG2', 'AUTS2', 'CNTNAP2',
        'NPHP1', 'GJB2', 'GJB6', 'SLC26A4', 'OTOF', 'STRC',
        'CYP21A2', 'HBA1', 'HBA2', 'HBB', 'IKBKG', 'IL7R',
        'ATM', 'CHEK2', 'PALB2', 'RAD51C', 'RAD51D', 'CDH1',
        'FANCA', 'FANCB', 'FANCC', 'FANCD2', 'FANCE', 'FANCF', 'FANCG',
        'TSC1', 'TSC2', 'FLCN', 'FBN1', 'COL1A1', 'COL1A2',
    }

    _all_cnv_calls = []  # collect for later highlighting

    # --- Build AnnotSV gene lookup: (chrom, start, end) -> {gene, OMIM, ClinGen_HI, ClinGen_TS} ---
    _annotsv_lookup = {}
    for s in samples_long:
        for _asv_f in glob.glob(os.path.join(output_dir, f'sv/annotsv/{s}*cnvkit*annotsv.tsv')):
            try:
                with open(_asv_f) as _af:
                    _asv_hdr = _af.readline().strip().split('\t')
                    _asv_idx = {h: i for i, h in enumerate(_asv_hdr)}
                    for _al in _af:
                        _ac = _al.strip().split('\t')
                        if len(_ac) < 5:
                            continue
                        _a_chr = _ac[_asv_idx.get('SV_chrom', 1)]
                        _a_start = _ac[_asv_idx.get('SV_start', 2)]
                        _a_end = _ac[_asv_idx.get('SV_end', 3)]
                        _a_gene = _ac[_asv_idx.get('Gene_name', 7)] if 'Gene_name' in _asv_idx and _asv_idx['Gene_name'] < len(_ac) else ''
                        _a_hi = _ac[_asv_idx.get('ClinGen_HI', 8)] if 'ClinGen_HI' in _asv_idx and _asv_idx['ClinGen_HI'] < len(_ac) else ''
                        _a_ts = _ac[_asv_idx.get('ClinGen_TS', 9)] if 'ClinGen_TS' in _asv_idx and _asv_idx['ClinGen_TS'] < len(_ac) else ''
                        if _a_gene:
                            _annotsv_lookup[(_a_chr, _a_start, _a_end)] = {'gene': _a_gene, 'HI': _a_hi, 'TS': _a_ts}
            except Exception:
                pass

    # --- Build sex map from PED for FP detection ---
    _sample_sex = {}  # sample_id -> 'Male'/'Female'/'Unknown'
    for m in ped_members:
        _sample_sex[m['individual']] = m.get('sex', 'Unknown')

    html += '                <div style="font-weight:bold;margin:14px 0 6px;font-size:0.95em">CNVkit 注目コール</div>\n'
    html += '                <div style="font-size:0.8em;color:#555;margin-bottom:6px">臨床的に重要な可能性があるCNVを優先表示。偽陽性疑いは灰色で表示。</div>\n'
    html += '                <table style="width:100%;border-collapse:collapse;font-size:0.82em">\n'
    _cth = 'padding:8px 6px;font-weight:700;text-shadow:0 1px 2px rgba(0,0,0,0.3)'
    html += f'                <tr style="color:#fff"><th style="{_cth};background:#1a5276">検体</th><th style="{_cth};background:#1a5276">染色体</th><th style="{_cth};background:#1a5276">開始</th><th style="{_cth};background:#1a5276">終了</th><th style="{_cth};background:#1a5276">サイズ</th><th style="{_cth};background:#922b21">CN</th><th style="{_cth};background:#1a5276">log2</th><th style="{_cth};background:#922b21">種別</th><th style="{_cth};background:#6c3483">遺伝子</th><th style="{_cth};background:#1a5276">プローブ</th><th style="{_cth};background:#7d6608">臨床メモ</th></tr>\n'
    _cnv_row_count = 0
    for s in samples_long:
        cns_files = glob.glob(os.path.join(output_dir, f'cnv/cnvkit/{s}*.call.cns'))
        if not cns_files:
            continue
        calls = parse_cns_calls(cns_files[0])
        _sex = _sample_sex.get(s, 'Unknown')
        # Infer sex from chrX CN when PED says Unknown
        if _sex == 'Unknown' and calls:
            _chrx_segs = [c for c in calls if c.get('chromosome', '') in ('chrX', 'X')]
            if _chrx_segs:
                _chrx_cn0 = sum(1 for c in _chrx_segs if int(float(c.get('cn', '2'))) <= 1)
                if _chrx_cn0 / len(_chrx_segs) > 0.5:
                    _sex = 'Male'  # majority chrX CN≤1 → male
        _is_male = _sex == 'Male'
        # Filter significant calls
        sig_calls = []
        for c in calls:
            try:
                cn = int(float(c.get('cn', '2')))
                start = int(c.get('start', 0))
                end = int(c.get('end', 0))
                size = end - start
                log2 = float(c.get('log2', 0))
                chrom = c.get('chromosome', '')
                genes_str = c.get('gene', '-')
                gene_list = [g.strip() for g in genes_str.split(',') if g.strip() and g.strip() != '-']
                # Enrich from AnnotSV
                _asv_data = _annotsv_lookup.get((chrom, str(start), str(end)), {})
                if not gene_list and _asv_data.get('gene'):
                    genes_str = _asv_data['gene']
                    gene_list = [g.strip() for g in genes_str.split(',') if g.strip() and g.strip() != '-']
                has_disease_gene = any(g in _CNV_DISEASE_GENES for g in gene_list)
                probes = int(c.get('probes', c.get('weight', 0))) if 'probes' in c else 0
                # Detect false positives
                fp_reasons = []
                _is_sex_chrom = chrom in ('chrX', 'chrY', 'X', 'Y')
                if _is_male and chrom in ('chrX', 'X') and cn == 0:
                    fp_reasons.append('男性chrX正常')
                if _is_male and chrom in ('chrY', 'Y') and cn == 0:
                    fp_reasons.append('男性chrY正常')
                if not _is_male and chrom in ('chrY', 'Y') and cn == 0:
                    fp_reasons.append('女性chrY正常')
                if cn == 0 and abs(log2) < 2.0 and size > 5000000 and not _is_sex_chrom:
                    fp_reasons.append('log2浅い(偽陽性疑い)')
                # Autosomal CN=0 >10Mb is incompatible with life → artifact
                if cn == 0 and not _is_sex_chrom and size > 10000000:
                    fp_reasons.append('常染色体>10Mbホモ欠失(生存不能)')
                if probes < 5 and size > 100000:
                    fp_reasons.append('プローブ不足')
                is_fp = len(fp_reasons) > 0
                # Selection criteria
                is_significant = (
                    cn == 0 or cn >= 4 or size >= 1000000 or
                    has_disease_gene or (cn != 2 and size >= 500000)
                )
                if is_significant and cn != 2:
                    cnv_type = 'ホモ欠失' if cn == 0 else ('ヘテロ欠失' if cn == 1 else ('重複' if cn == 3 else f'増幅(CN{cn})'))
                    # Clinical memo
                    _memo = ''
                    if is_fp:
                        cnv_type = f'{cnv_type}*'
                        _memo = '; '.join(fp_reasons)
                    elif has_disease_gene:
                        _memo = '疾患遺伝子含む'
                    elif cn == 0 and not _is_sex_chrom and abs(log2) >= 2.0:
                        _memo = '真のホモ欠失の可能性'
                    elif size >= 5000000:
                        _memo = '微小欠失/重複症候群の可能性'
                    sig_calls.append({
                        'chrom': chrom, 'start': start, 'end': end,
                        'size': size, 'cn': cn, 'log2': log2, 'type': cnv_type,
                        'genes': genes_str[:60], 'gene_list': gene_list,
                        'has_disease_gene': has_disease_gene, 'probes': probes,
                        'sample': short_sample(s), 'is_fp': is_fp, 'memo': _memo,
                        'hi': _asv_data.get('HI', ''), 'ts': _asv_data.get('TS', ''),
                    })
            except (ValueError, TypeError):
                continue
        # Sort: real calls first (not FP), then CN=0, then by size
        sig_calls.sort(key=lambda x: (1 if x['is_fp'] else 0, 0 if x['cn'] == 0 else 1, -x['size']))
        _all_cnv_calls.extend(sig_calls)
        # Show top 8 real calls + up to 3 FP calls
        _real = [c for c in sig_calls if not c['is_fp']][:8]
        _fp = [c for c in sig_calls if c['is_fp']][:3]
        for c in _real + _fp:
            _cnv_row_count += 1
            if c['is_fp']:
                bg = '#eee'  # gray - suspected FP
            elif c['cn'] == 0:
                bg = '#fadbd8'
            elif c['cn'] == 1 and c['size'] >= 1000000:
                bg = '#fdebd0'
            elif c['cn'] >= 4:
                bg = '#d4efdf'
            elif c['has_disease_gene']:
                bg = '#fdedec'
            else:
                bg = '#f8f9fa'
            size_str = f'{c["size"]/1000000:.2f} Mb' if c['size'] >= 1000000 else f'{c["size"]/1000:.0f} kb'
            genes_disp = c['genes'] if c['genes'] != '-' else '<span style="color:#bbb">-</span>'
            for dg in c['gene_list']:
                if dg in _CNV_DISEASE_GENES:
                    genes_disp = genes_disp.replace(dg, f'<strong style="color:#c0392b">{dg}</strong>')
            type_color = '#999' if c['is_fp'] else ('#c0392b' if '欠失' in c['type'] else '#2980b9')
            _txt_style = 'color:#999;' if c['is_fp'] else ''
            _memo_td = f'<span style="color:#e67e22;font-size:0.85em">{c["memo"]}</span>' if c['memo'] and not c['is_fp'] else (f'<span style="color:#999;font-size:0.85em">{c["memo"]}</span>' if c['memo'] else '')
            html += f'                <tr style="background:{bg};border-bottom:1px solid #ddd;{_txt_style}">'
            html += f'<td style="padding:4px 6px">{c["sample"]}</td>'
            html += f'<td style="padding:4px 6px">{c["chrom"]}</td>'
            html += f'<td style="padding:4px 6px;font-family:monospace;font-size:0.9em">{c["start"]:,}</td>'
            html += f'<td style="padding:4px 6px;font-family:monospace;font-size:0.9em">{c["end"]:,}</td>'
            html += f'<td style="padding:4px 6px;font-weight:bold">{size_str}</td>'
            html += f'<td style="padding:4px 6px;text-align:center;font-weight:bold;color:{type_color}">{c["cn"]}</td>'
            html += f'<td style="padding:4px 6px;font-family:monospace">{c["log2"]:.2f}</td>'
            html += f'<td style="padding:4px 6px;font-weight:bold;color:{type_color}">{c["type"]}</td>'
            html += f'<td style="padding:4px 6px;font-size:0.85em">{genes_disp}</td>'
            html += f'<td style="padding:4px 6px;text-align:center">{c.get("probes", "")}</td>'
            html += f'<td style="padding:4px 6px">{_memo_td}</td></tr>\n'
    if _cnv_row_count == 0:
        html += f'                <tr><td colspan="11" style="padding:10px;color:#999;text-align:center">有意なCNVコールなし（全てCN=2 or 小規模）</td></tr>\n'
    html += '                </table>\n'
    html += '                <div style="font-size:0.78em;color:#888;margin-top:4px">* 偽陽性疑い（灰色行）: 男性chrX/Y CN=0は正常半接合, log2浅い大規模CN=0はセグメンテーションノイズの可能性</div>\n'

    # --- 3. GATK gCNV CN distribution summary ---
    html += '                <div style="font-weight:bold;margin:14px 0 6px;font-size:0.95em">GATK gCNV コピー数分布</div>\n'
    html += '                <table style="width:100%;border-collapse:collapse;font-size:0.85em">\n'
    html += '                <tr style="color:#fff;font-weight:700;text-shadow:0 1px 2px rgba(0,0,0,0.3)"><th style="padding:8px;background:#1a5276">検体</th><th style="padding:8px;background:#1a5276">合計</th><th style="padding:8px;background:#922b21">CN=0</th><th style="padding:8px;background:#b9770e">CN=1</th><th style="padding:8px;background:#1a5276">CN=2</th><th style="padding:8px;background:#1f618d">CN=3</th><th style="padding:8px;background:#6c3483">CN≥4</th></tr>\n'
    for s in samples_long:
        gcnv = glob.glob(os.path.join(output_dir, f'cnv/gatk_gcnv/{s}*_gcnv_segments.vcf.gz'))
        if not gcnv:
            continue
        cn_dist = {}
        try:
            import gzip as _gz
            with _gz.open(gcnv[0], 'rt') as fh:
                for line in fh:
                    if line.startswith('#'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) > 9:
                        fmt = parts[8].split(':')
                        vals = parts[9].split(':')
                        sd = dict(zip(fmt, vals))
                        cn_val = sd.get('CN', '2')
                        try:
                            cn_int = int(cn_val)
                            cn_key = str(cn_int) if cn_int <= 3 else '4+'
                            cn_dist[cn_key] = cn_dist.get(cn_key, 0) + 1
                        except ValueError:
                            pass
        except Exception:
            pass
        total = sum(cn_dist.values())
        cn0 = cn_dist.get('0', 0)
        cn1 = cn_dist.get('1', 0)
        cn2 = cn_dist.get('2', 0)
        cn3 = cn_dist.get('3', 0)
        cn4p = cn_dist.get('4+', 0)
        cn0_bg = 'background:#fadbd8;font-weight:bold' if cn0 > 0 else ''
        cn4_bg = 'background:#d5f5e3;font-weight:bold' if cn4p > 0 else ''
        html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:5px 8px">{short_sample(s)}</td>'
        html += f'<td style="padding:5px 8px;font-weight:bold">{total}</td>'
        html += f'<td style="padding:5px 8px;{cn0_bg}">{cn0}</td>'
        html += f'<td style="padding:5px 8px">{cn1}</td>'
        html += f'<td style="padding:5px 8px;color:#999">{cn2}</td>'
        html += f'<td style="padding:5px 8px">{cn3}</td>'
        html += f'<td style="padding:5px 8px;{cn4_bg}">{cn4p}</td></tr>\n'
    html += '                </table>\n'

    # --- 4. CNV analysis guide ---
    html += '                <details style="margin-top:14px"><summary style="cursor:pointer;font-weight:bold;font-size:0.9em;color:#2c3e50;padding:6px 0">CNV 解析の見方ガイド</summary>\n'
    html += '                <div style="font-size:0.83em;color:#555;line-height:1.6;padding:8px 12px;background:#f8f9fa;border-radius:6px;margin-top:4px">\n'
    html += '                <p><strong>1. まず確認すべき項目</strong></p>\n'
    html += '                <ul style="margin:4px 0 8px">\n'
    html += '                <li><strong style="color:#c0392b">CN=0（ホモ欠失）</strong>: 両アレル欠損。劣性疾患遺伝子と一致すれば病的の可能性大</li>\n'
    html += '                <li><strong style="color:#e67e22">大規模欠失/重複（>1 Mb）</strong>: ゲノム異常症候群（微小欠失/重複症候群）の可能性。ClinGenリストと照合</li>\n'
    html += '                <li><strong style="color:#8e44ad">疾患遺伝子を含むCNV</strong>: OMIM, ClinGen HI/TSスコアを確認。HI=3（ハプロ不全）やTS=3（トリプロ感受性）は臨床的に重要</li>\n'
    html += '                <li><strong>de novo CNV</strong>: Probandのみに存在し両親にないCNV。疾患原因の可能性が高い</li>\n'
    html += '                </ul>\n'
    html += '                <p><strong>2. ツール間の比較</strong></p>\n'
    html += '                <ul style="margin:4px 0 8px">\n'
    html += '                <li><strong>CNV Ensemble ≥2ツール一致</strong>: 複数ツールが一致したCNVは信頼性が高い</li>\n'
    html += '                <li><strong>CNVkit vs GATK gCNV</strong>: 両方で検出されたCNVは真陽性の可能性大。片方のみは要確認</li>\n'
    html += '                <li><strong>ClassifyCNV 病的/病的疑い</strong>: ACMG/ClinGen基準で自動分類された病的（P）/病的疑い（LP）は最優先確認</li>\n'
    html += '                </ul>\n'
    html += '                <p><strong>3. 注意点</strong></p>\n'
    html += '                <ul style="margin:4px 0 8px">\n'
    html += '                <li>WES/WGSでCNV検出感度が異なる。WESはエクソン領域のみ、WGSは全ゲノムカバー</li>\n'
    html += '                <li>小さいCNV（<10 kb）はread-depth法では偽陽性が多い。SV caller（Manta/Delly）の結果と照合</li>\n'
    html += '                <li>CNVkitのlog2 ratioが-0.4～+0.3の範囲はノイズの可能性。probes数が少ないセグメントも注意</li>\n'
    html += '                </ul>\n'
    html += '                <p><strong>色の凡例:</strong> <span style="background:#fadbd8;padding:2px 8px;border-radius:3px">CN=0 ホモ欠失</span> <span style="background:#fdebd0;padding:2px 8px;border-radius:3px">大規模ヘテロ欠失</span> <span style="background:#d4efdf;padding:2px 8px;border-radius:3px">高コピー増幅</span> <span style="background:#fdedec;padding:2px 8px;border-radius:3px">疾患遺伝子</span> <span style="background:#eee;padding:2px 8px;border-radius:3px;color:#999">偽陽性疑い</span></p>\n'
    html += '                <p style="margin-top:4px"><strong>偽陽性の判断基準:</strong> 男性chrX/Y CN=0は正常（半接合）、log2 > -2.0の大規模CN=0はセグメンテーションノイズ、常染色体>10Mbホモ欠失は生存不能（アーティファクト）、プローブ < 5の大規模CNVは信頼性低い</p>\n'
    html += '                </div></details>\n'

    html += '            </div>\n        </div>\n'

    # ── Repeat Expansion Card ──
    html += '        <div class="card">\n'
    html += '            <div class="card-header">リピート伸長解析</div>\n'
    html += '            <div class="card-body">\n'

    # --- ExpansionHunter detailed ---
    html += '                <div style="font-weight:bold;margin-bottom:6px;font-size:0.95em">ExpansionHunter リピート伸長解析</div>\n'
    # Collect per-sample results with classification
    _eh_all = {}  # sample -> list of (locus, status, max_repeat, disease)
    _eh_abnormal = []  # (sample, locus, status, max_repeat, disease, genotype)
    _eh_abnormal_seen = set()  # deduplicate (sample, locus)
    for s in samples_long:
        ej = os.path.join(output_dir, f'repeat/expansion_hunter/{s}_expansion_hunter.json')
        loci = parse_expansion_hunter(ej)
        _eh_all[s] = []
        for loc in loci:
            status, max_r = classify_expansion(loc['Locus'], loc['Genotype'])
            try:
                if float(loc.get('Coverage') or 0) < 1.0:
                    status = 'no_call'   # 深度なし = 評価不能 (正常ではない)
            except (TypeError, ValueError):
                pass
            disease = _EH_THRESHOLDS.get(loc['Locus'], {}).get('disease', '')
            _eh_all[s].append((loc['Locus'], status, max_r, disease))
            if status not in ('normal', 'no_call'):
                _dedup_key = (short_sample(s), loc['Locus'])
                if _dedup_key not in _eh_abnormal_seen:
                    _eh_abnormal_seen.add(_dedup_key)
                    _eh_abnormal.append((short_sample(s), loc['Locus'], status, max_r, disease, loc['Genotype']))

    # Summary table
    _ehth = 'padding:6px 8px;font-weight:700;color:#fff;text-shadow:0 1px 2px rgba(0,0,0,0.3)'
    html += '                <table style="width:100%;border-collapse:collapse;font-size:0.82em;margin-bottom:8px">\n'
    html += f'                <tr><th style="{_ehth};background:#1a5276">検体</th><th style="{_ehth};background:#1a5276">解析座位</th><th style="{_ehth};background:#27ae60">正常</th><th style="{_ehth};background:#e67e22">中間</th><th style="{_ehth};background:#c0392b">伸長</th><th style="{_ehth};background:#1a5276">判定</th></tr>\n'
    for s in samples_long:
        results = _eh_all.get(s, [])
        n_total = len(results)
        n_normal = sum(1 for _, st, _, _ in results if st == 'normal')
        n_intermediate = sum(1 for _, st, _, _ in results if st in ('intermediate', 'premutation'))
        n_expanded = sum(1 for _, st, _, _ in results if st == 'expanded')
        if n_expanded > 0:
            verdict = '<span style="color:#c0392b;font-weight:bold">異常伸長あり</span>'
        elif n_intermediate > 0:
            verdict = '<span style="color:#e67e22;font-weight:bold">中間域あり</span>'
        else:
            verdict = '<span style="color:#27ae60">全て正常範囲</span>'
        html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:4px 8px;font-weight:bold">{short_sample(s)}</td>'
        html += f'<td style="padding:4px 8px;text-align:center">{n_total}</td>'
        html += f'<td style="padding:4px 8px;text-align:center;color:#27ae60">{n_normal}</td>'
        html += f'<td style="padding:4px 8px;text-align:center;color:#e67e22;font-weight:{"bold" if n_intermediate > 0 else "normal"}">{n_intermediate}</td>'
        html += f'<td style="padding:4px 8px;text-align:center;color:#c0392b;font-weight:{"bold" if n_expanded > 0 else "normal"}">{n_expanded}</td>'
        html += f'<td style="padding:4px 8px">{verdict}</td></tr>\n'
    html += '                </table>\n'

    # Show abnormal loci if any
    if _eh_abnormal:
        html += '                <div style="background:#fef9e7;border:1px solid #f39c12;border-radius:6px;padding:8px 12px;margin-bottom:10px">\n'
        html += '                <div style="font-weight:bold;color:#7d6608;margin-bottom:4px">注意: 異常リピート伸長検出</div>\n'
        html += '                <table style="width:100%;border-collapse:collapse;font-size:0.82em">\n'
        html += '                <tr style="background:#f39c12;color:#fff"><th style="padding:4px 6px">検体</th><th style="padding:4px 6px">遺伝子</th><th style="padding:4px 6px">GT</th><th style="padding:4px 6px">最大</th><th style="padding:4px 6px">状態</th><th style="padding:4px 6px">関連疾患</th></tr>\n'
        for sn, locus, status, max_r, disease, gt in _eh_abnormal:
            st_label = {'expanded': '伸長', 'premutation': '前変異', 'intermediate': '中間域'}.get(status, status)
            st_color = '#c0392b' if status == 'expanded' else '#e67e22'
            html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:3px 6px">{sn}</td><td style="padding:3px 6px;font-weight:bold">{locus}</td><td style="padding:3px 6px;font-family:monospace">{gt}</td><td style="padding:3px 6px;text-align:center">{max_r}</td><td style="padding:3px 6px;color:{st_color};font-weight:bold">{st_label}</td><td style="padding:3px 6px;font-size:0.9em">{disease}</td></tr>\n'
        html += '                </table></div>\n'
    else:
        html += '                <div style="background:#eafaf1;border:1px solid #27ae60;border-radius:6px;padding:6px 12px;margin-bottom:10px;font-size:0.85em;color:#1e8449">\n'
        html += '                全検体・全座位で既知の病的リピート伸長は検出されませんでした。\n'
        html += '                </div>\n'

    html += '            </div>\n        </div>\n'

    # ── Stranger Repeat Disease Annotation Card [v2.1] ──
    _stranger_tsv = glob.glob(os.path.join(output_dir, 'repeat/stranger/*_stranger.tsv'))
    if _stranger_tsv:
        html += '        <div class="card">\n'
        html += '            <div class="card-header">リピート疾患アノテーション <span class="badge badge-teal">Stranger v2.1</span></div>\n'
        html += '            <div class="card-body">\n'
        _stranger_rows = []
        _stranger_not_covered = set()
        for tsv in _stranger_tsv:
            try:
                with open(tsv) as f:
                    hdr = f.readline().rstrip('\n').split('\t')
                    _i_exp = hdr.index('Expanded') if 'Expanded' in hdr else -1
                    _i_as = hdr.index('Assessability') if 'Assessability' in hdr else -1
                    for line in f:
                        parts = line.rstrip('\n').split('\t')
                        if len(parts) < 5:
                            continue
                        if _i_as >= 0 and len(parts) > _i_as and parts[_i_as] == 'NOT_COVERED' and (parts[3] or (len(parts) > 9 and parts[9])):
                            _stranger_not_covered.add(parts[2])
                        _is_flag = (parts[_i_exp] if (_i_exp >= 0 and len(parts) > _i_exp) else '') or parts[4] in ('full_mutation', 'pre_mutation')
                        if _is_flag:
                            _stranger_rows.append(parts)
            except Exception:
                pass
        if _stranger_rows:
            html += '                <div style="background:#fef9e7;border:1px solid #f39c12;border-radius:6px;padding:8px 12px;margin-bottom:10px">\n'
            html += '                <div style="font-weight:bold;color:#7d6608;margin-bottom:4px">疾患関連リピート検出</div>\n'
            html += '                <table style="width:100%;border-collapse:collapse;font-size:0.82em">\n'
            html += '                <tr style="background:#f39c12;color:#fff"><th style="padding:4px 6px">検体</th><th style="padding:4px 6px">座位</th><th style="padding:4px 6px">遺伝子</th><th style="padding:4px 6px">疾患</th><th style="padding:4px 6px">状態</th></tr>\n'
            for r in _stranger_rows[:20]:
                html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:3px 6px">{r[0]}</td><td style="padding:3px 6px">{r[1]}</td><td style="padding:3px 6px;font-weight:bold">{r[2]}</td><td style="padding:3px 6px">{r[3]}</td><td style="padding:3px 6px">{r[4] if len(r)>4 else ""}</td></tr>\n'
            html += '                </table></div>\n'
        else:
            html += '                <div style="background:#eafaf1;border:1px solid #27ae60;border-radius:6px;padding:6px 12px;font-size:0.85em;color:#1e8449">\n'
            html += '                Stranger解析完了: 評価可能な座位で疾患関連リピート伸長は検出されませんでした。\n'
            html += '                </div>\n'
        if _stranger_not_covered:
            html += f'                <div style="margin-top:6px;font-size:0.8em;color:#7f8c8d"><b>評価不能 (深度不足・WES非コード座位):</b> {", ".join(sorted(_stranger_not_covered))}</div>\n'
        html += '            </div>\n        </div>\n'

    # ── Mosdepth Coverage QC Card [v2.1] ──
    _mosdepth_qc = glob.glob(os.path.join(output_dir, 'qc/mosdepth/*_coverage_qc.tsv'))
    _mosdepth_summary = glob.glob(os.path.join(output_dir, 'qc/mosdepth/*.mosdepth.summary.txt'))
    if _mosdepth_qc or _mosdepth_summary:
        html += '        <div class="card">\n'
        html += '            <div class="card-header">カバレッジ品質 <span class="badge badge-blue">Mosdepth v2.1</span></div>\n'
        html += '            <div class="card-body">\n'
        if _mosdepth_qc:
            html += '                <table style="width:100%;border-collapse:collapse;font-size:0.85em;margin-bottom:8px">\n'
            html += '                <tr style="background:#1a5276;color:#fff"><th style="padding:6px">検体</th><th style="padding:6px">平均深度</th><th style="padding:6px">ターゲット塩基</th><th style="padding:6px">QCステータス</th></tr>\n'
            for qc in _mosdepth_qc:
                try:
                    with open(qc) as f:
                        f.readline()
                        for line in f:
                            parts = line.strip().split('\t')
                            if len(parts) >= 4:
                                _qc_color = '#27ae60' if parts[3] == 'PASS' else ('#e67e22' if parts[3] == 'WARN' else '#c0392b')
                                html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:4px 8px;font-weight:bold">{parts[0]}</td><td style="padding:4px 8px;text-align:center;font-weight:bold">{parts[1]}x</td><td style="padding:4px 8px;text-align:center">{int(parts[2]):,} bp</td><td style="padding:4px 8px;text-align:center;color:{_qc_color};font-weight:bold">{parts[3]}</td></tr>\n'
                except Exception:
                    pass
            html += '                </table>\n'
        html += '            </div>\n        </div>\n'

    # ── ROH (Runs of Homozygosity) Card [v2.1] ──
    _roh_files = glob.glob(os.path.join(output_dir, 'snv/roh/*_roh.txt'))
    if _roh_files:
        html += '        <div class="card">\n'
        html += '            <div class="card-header">Runs of Homozygosity <span class="badge badge-purple">bcftools roh v2.1</span></div>\n'
        html += '            <div class="card-body">\n'
        for roh_file in _roh_files:
            _roh_count = 0
            _roh_total_len = 0
            _roh_regions = []
            try:
                with open(roh_file) as f:
                    for line in f:
                        if line.startswith('RG'):
                            parts = line.strip().split('\t')
                            if len(parts) >= 6:
                                _roh_count += 1
                                _roh_total_len += int(parts[5])
                                if int(parts[5]) >= 1000000:
                                    _roh_regions.append((parts[2], parts[3], parts[4], int(parts[5])))
            except Exception:
                pass
            if _roh_count > 0:
                html += f'                <div style="background:#fef9e7;border:1px solid #f39c12;border-radius:6px;padding:8px 12px;margin-bottom:8px">\n'
                html += f'                <div style="font-weight:bold;color:#7d6608">ROH検出: {_roh_count}領域, 合計 {_roh_total_len/1e6:.1f} Mb</div>\n'
                if _roh_regions:
                    html += '                <table style="width:100%;border-collapse:collapse;font-size:0.82em;margin-top:6px">\n'
                    html += '                <tr style="background:#7d6608;color:#fff"><th style="padding:4px">Chr</th><th style="padding:4px">Start</th><th style="padding:4px">End</th><th style="padding:4px">Size</th></tr>\n'
                    for chrom, start, end, size in sorted(_roh_regions, key=lambda x: -x[3])[:10]:
                        html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:3px">{chrom}</td><td style="padding:3px">{int(start):,}</td><td style="padding:3px">{int(end):,}</td><td style="padding:3px;font-weight:bold">{size/1e6:.1f} Mb</td></tr>\n'
                    html += '                </table>\n'
                html += '                </div>\n'
            else:
                html += '                <div style="background:#eafaf1;border:1px solid #27ae60;border-radius:6px;padding:6px 12px;font-size:0.85em;color:#1e8449">\n'
                html += '                ROH領域は検出されませんでした（近親婚の可能性は低い）。\n'
                html += '                </div>\n'
        html += '            </div>\n        </div>\n'

    # ── Mosaic Card (full-width for better readability) ──
    html += '        <div class="card full-width">\n'
    html += '            <div class="card-header">モザイク変異検出 <span class="badge badge-purple">Mutect2</span></div>\n'
    html += '            <div class="card-body">\n'
    # Mosaic summary table
    _mosth = 'padding:8px 12px;font-weight:700;color:#fff;text-shadow:0 1px 2px rgba(0,0,0,0.3)'
    html += '                <table style="width:100%;border-collapse:collapse;font-size:0.85em;margin-bottom:12px">\n'
    html += f'                <tr><th style="{_mosth};background:#1a5276">検体</th><th style="{_mosth};background:#1a5276">総変異数</th><th style="{_mosth};background:#27ae60">PASS</th><th style="{_mosth};background:#922b21">フィルター済</th><th style="{_mosth};background:#6c3483">PASS率</th>'
    html += f'<th style="{_mosth};background:#e67e22">AF&lt;0.3 候補</th><th style="{_mosth};background:#e74c3c">AF&lt;0.1 候補</th><th style="{_mosth};background:#1a5276">判定</th></tr>\n'
    for s in samples_long:
        _mos_path = os.path.join(output_dir, f'mosaic/{s}_mosaic.vcf.gz')
        _mos_total, _mos_pass = count_mosaic_pass(_mos_path)
        _mos_filt = _mos_total - _mos_pass
        _mos_pct = (_mos_pass / _mos_total * 100) if _mos_total > 0 else 0
        # Count AF<0.3 and AF<0.1 candidates (true mosaic candidates)
        _mos_low_af = 0
        _mos_very_low_af = 0
        if os.path.exists(_mos_path):
            try:
                import gzip as _gzip
                with _gzip.open(_mos_path, 'rt') as _mf:
                    for _ml in _mf:
                        if _ml.startswith('#'):
                            continue
                        _mc = _ml.strip().split('\t')
                        if len(_mc) < 10 or _mc[6] != 'PASS':
                            continue
                        try:
                            _fmt = _mc[8].split(':')
                            _vals = _mc[9].split(':')
                            _sd = dict(zip(_fmt, _vals))
                            _af_str = _sd.get('AF', '0.5')
                            _af = float(_af_str.split(',')[0]) if ',' in _af_str else float(_af_str)
                            if _af < 0.3:
                                _mos_low_af += 1
                            if _af < 0.1:
                                _mos_very_low_af += 1
                        except (ValueError, IndexError):
                            pass
            except Exception:
                pass
        _mos_verdict = ''
        if _mos_very_low_af > 0:
            _mos_verdict = f'<span style="color:#e74c3c;font-weight:bold">要確認 ({_mos_very_low_af}件 AF&lt;0.1)</span>'
        elif _mos_low_af > 0:
            _mos_verdict = f'<span style="color:#e67e22;font-weight:bold">候補あり ({_mos_low_af}件)</span>'
        elif _mos_pass > 0:
            _mos_verdict = '<span style="color:#27ae60">真のモザイク候補なし</span>'
        else:
            _mos_verdict = '<span style="color:#999">データなし</span>'
        html += f'                <tr style="border-bottom:1px solid #eee"><td style="padding:6px 12px;font-weight:bold">{short_sample(s)}</td>'
        html += f'<td style="padding:6px 12px;text-align:right">{_mos_total:,}</td>'
        html += f'<td style="padding:6px 12px;text-align:right;color:#27ae60;font-weight:bold">{_mos_pass:,}</td>'
        html += f'<td style="padding:6px 12px;text-align:right;color:#999">{_mos_filt:,}</td>'
        html += f'<td style="padding:6px 12px;text-align:center">{_mos_pct:.1f}%</td>'
        html += f'<td style="padding:6px 12px;text-align:center;color:#e67e22;font-weight:bold">{_mos_low_af:,}</td>'
        html += f'<td style="padding:6px 12px;text-align:center;color:#e74c3c;font-weight:bold">{_mos_very_low_af:,}</td>'
        html += f'<td style="padding:6px 12px">{_mos_verdict}</td></tr>\n'
    html += '                </table>\n'
    html += '                <div style="background:#f8f9fa;border-radius:6px;padding:8px 12px;font-size:0.8em;color:#555;border-left:3px solid #6c3483">\n'
    html += '                <strong>解釈ガイド:</strong> Mutect2モザイクモードで検出。PASS変異の大部分は生殖細胞系変異 (AF≈0.5/1.0)。\n'
    html += '                <strong>AF&lt;0.3</strong> の変異がモザイク候補、<strong>AF&lt;0.1</strong> が低頻度モザイク候補。\n'
    html += '                真のモザイク判定には IGV での目視確認 + 独立手法 (ddPCR等) での検証を推奨。\n'
    html += '                </div>\n'
    html += '            </div>\n        </div>\n'

    # ── Mitochondrial DNA Card (full-width) ──
    html += '        <div class="card full-width">\n'
    html += '            <div class="card-header">ミトコンドリアDNA</div>\n'
    html += '            <div class="card-body">\n'
    html += '                <table><tr><th>解析項目</th>'
    for s in samples_long:
        html += f'<th>{short_sample(s)}</th>'
    html += '</tr>\n'
    # mtDNA Coverage
    html += '                <tr><td>mtDNAカバレッジ</td>'
    for s in samples_long:
        stats = os.path.join(output_dir, f'mtdna/{s}_mtdna_stats.txt')
        cov = ''
        if os.path.exists(stats):
            with open(stats) as f:
                for line in f:
                    if 'coverage' in line.lower():
                        cov = line.split(':')[-1].strip()
                        try:
                            cov = f'{float(cov):.1f}x'
                        except ValueError:
                            pass
        html += f'<td>{cov}</td>'
    html += '</tr>\n'
    # mtDNA Haplogroup
    html += '                <tr><td>ハプログループ</td>'
    for s in samples_long:
        stats_file = os.path.join(output_dir, f'mtdna/{s}_mtdna_stats.txt')
        haplo = ''
        if os.path.exists(stats_file):
            with open(stats_file) as f:
                for line in f:
                    if line.startswith('Haplogroup:'):
                        haplo = line.split(':')[-1].strip()
        html += f'<td>{haplo}</td>'
    html += '</tr>\n'
    # mtDNA ACMG/AMP Classification
    html += '                <tr><td>mtDNA ACMG/AMP</td>'
    for s in samples_long:
        acmg_file = os.path.join(output_dir, f'mtdna/{s}_acmg_classification.tsv')
        acmg_summary = ''
        if os.path.exists(acmg_file):
            p_count = lp_count = vus_count = 0
            with open(acmg_file) as f:
                for line in f:
                    if line.startswith('#') or line.startswith('CHROM'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) >= 14:
                        cls = parts[13]
                        if cls == 'Pathogenic':
                            p_count += 1
                        elif cls == 'Likely_Pathogenic':
                            lp_count += 1
                        elif cls.startswith('VUS'):
                            vus_count += 1
            if p_count + lp_count > 0:
                acmg_summary = f'<span style="color:#e74c3c;font-weight:bold">P:{p_count} LP:{lp_count}</span> VUS:{vus_count}'
            else:
                acmg_summary = f'VUS:{vus_count}'
        html += f'<td>{acmg_summary}</td>'
    html += '</tr>\n'
    # eKLIPse Deletions
    html += '                <tr><td>eKLIPse 欠失</td>'
    for s in samples_long:
        eklipse_summary = os.path.join(output_dir, f'mtdna/deletions/{s}_eklipse_summary.txt')
        del_count = ''
        if os.path.exists(eklipse_summary):
            with open(eklipse_summary) as f:
                for line in f:
                    if 'Deletions detected:' in line:
                        del_count = line.split(':')[-1].strip()
        html += f'<td>{del_count}</td>'
    html += '</tr>\n'
    # mtDNA MITOMAP / pathogenic tRNA variants
    # Build role map and AF lookup for trio comparison
    _mt_role_map = {}  # sample_long -> role label
    _mt_role_short = {}  # role -> short name
    for m in ped_members:
        if m['affected'] == 'Affected' and m['father'] != '0':
            _mt_role_map[m['individual']] = 'Proband'
            _mt_role_short['Proband'] = short_sample(m['individual'])
        elif m['sex'] == 'Male' and m['father'] == '0':
            _mt_role_map[m['individual']] = 'Father'
            _mt_role_short['Father'] = short_sample(m['individual'])
        elif m['sex'] == 'Female' and m['father'] == '0':
            _mt_role_map[m['individual']] = 'Mother'
            _mt_role_short['Mother'] = short_sample(m['individual'])

    # Load AF from all samples' mtDNA VCFs: (pos, ref, alt) -> {role: af}
    _mt_all_af = {}
    for s in samples_long:
        role = _mt_role_map.get(s, short_sample(s))
        for vcf_candidate in [
            os.path.join(output_dir, f'mtdna/{s}_mtdna_annotated.vcf.gz'),
            os.path.join(output_dir, f'mtdna/{s}_mtdna.vcf.gz'),
        ]:
            if os.path.exists(vcf_candidate):
                try:
                    import gzip as _gzip2
                    with _gzip2.open(vcf_candidate, 'rt') as fh:
                        for line in fh:
                            if line.startswith('#'):
                                continue
                            parts = line.strip().split('\t')
                            if len(parts) < 10:
                                continue
                            fmt = parts[8].split(':')
                            vals = parts[9].split(':')
                            sd = dict(zip(fmt, vals))
                            af_str = sd.get('AF', '')
                            af_list = af_str.split(',') if af_str else []
                            alts = parts[4].split(',')
                            for i, alt in enumerate(alts):
                                af_v = af_list[i] if i < len(af_list) else ''
                                key = (parts[1], parts[3], alt)
                                if key not in _mt_all_af:
                                    _mt_all_af[key] = {}
                                _mt_all_af[key][role] = af_v
                except Exception:
                    pass
                break

    # Trio AF column headers
    _proband_label = f'発端者({_mt_role_short.get("Proband", "")})' if 'Proband' in _mt_role_short else '発端者'
    _father_label = f'父({_mt_role_short.get("Father", "")})' if 'Father' in _mt_role_short else '父'
    _mother_label = f'母({_mt_role_short.get("Mother", "")})' if 'Mother' in _mt_role_short else '母'

    mtdna_mitomap_html = ''
    mtdna_mitomap_count = 0
    mtdna_trna_html = ''
    mtdna_trna_count = 0
    for s in samples_long:
        ann_vcf = os.path.join(output_dir, f'mtdna/{s}_mtdna_annotated.vcf.gz')
        if not os.path.exists(ann_vcf):
            continue
        try:
            import gzip as _gzip
            with _gzip.open(ann_vcf, 'rt') as fh:
                for line in fh:
                    if line.startswith('#'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) < 8:
                        continue
                    info_str = parts[7]
                    mitomap_d = ''
                    mitomap_s = ''
                    mitotip = ''
                    pon_trna = ''
                    for item in info_str.split(';'):
                        if item.startswith('MITOMAP_DISEASE='):
                            mitomap_d = item.split('=', 1)[1]
                        elif item.startswith('MITOMAP_STATUS='):
                            mitomap_s = item.split('=', 1)[1]
                        elif item.startswith('mitotip_trna_prediction='):
                            mitotip = item.split('=', 1)[1]
                        elif item.startswith('pon_mt_trna_prediction='):
                            pon_trna = item.split('=', 1)[1]
                    pos = parts[1]
                    ref = parts[3]
                    alt = parts[4]
                    filt = parts[6]
                    af_val = ''
                    if len(parts) > 9:
                        fmt = parts[8].split(':')
                        vals = parts[9].split(':')
                        sd = dict(zip(fmt, vals))
                        af_val = sd.get('AF', '')
                    # Trio AF lookup
                    af_key = (pos, ref, alt)
                    af_trio = _mt_all_af.get(af_key, {})
                    p_af = af_trio.get('Proband', '-')
                    f_af = af_trio.get('Father', '-')
                    m_af = af_trio.get('Mother', '-')
                    _mt_var_label = f'm.{pos}{ref}>{alt}'
                    _mt_family_xlsx = '../mtdna/mtdna_family_report.xlsx'
                    _mt_var_link = f'<a href="{_mt_family_xlsx}" style="color:#2c3e50;text-decoration:none;border-bottom:1px dashed #2980b9" title="mtDNA Family Report で詳細を確認">{_mt_var_label}</a>' if os.path.exists(os.path.join(output_dir, 'mtdna/mtdna_family_report.xlsx')) else _mt_var_label
                    if mitomap_d:
                        color = '#e74c3c' if mitomap_s == 'Confirmed' else '#e67e22'
                        mtdna_mitomap_html += f'<tr><td>{short_sample(s)}</td><td>{_mt_var_link}</td><td>{af_val}</td><td style="color:{color};font-weight:bold">{mitomap_d}</td><td>{mitomap_s}</td><td style="font-family:monospace">{p_af}</td><td style="font-family:monospace">{f_af}</td><td style="font-family:monospace">{m_af}</td><td>{filt}</td></tr>\n'
                        mtdna_mitomap_count += 1
                    elif (pon_trna and 'pathogenic' in pon_trna.lower() and 'benign' not in pon_trna.lower()) or \
                         (mitotip and 'pathogenic' in mitotip.lower() and 'benign' not in mitotip.lower()):
                        mtdna_trna_html += f'<tr><td>{short_sample(s)}</td><td>{_mt_var_link}</td><td>{af_val}</td><td style="color:#e67e22">{mitotip or "-"}</td><td style="color:#e67e22">{pon_trna or "-"}</td><td style="font-family:monospace">{p_af}</td><td style="font-family:monospace">{f_af}</td><td style="font-family:monospace">{m_af}</td><td>{filt}</td></tr>\n'
                        mtdna_trna_count += 1
        except Exception:
            pass
    total_clin = mtdna_mitomap_count + mtdna_trna_count
    if total_clin > 0:
        html += f'                <tr><td colspan="{len(samples_long) + 1}" style="background:#fdedec;border-top:2px solid #e74c3c"><strong>mtDNA 臨床バリアント ({total_clin}件)</strong></td></tr>\n'
        html += '                </table>\n'
        if mtdna_mitomap_count > 0:
            html += f'                <div style="margin:6px 0 2px;font-size:0.85em;font-weight:bold;color:#e74c3c">MITOMAP 疾患関連 ({mtdna_mitomap_count}件)</div>\n'
            html += f'                <table style="width:100%;font-size:0.85em"><tr><th>検体</th><th>バリアント</th><th>AF</th><th>疾患</th><th>状態</th><th>{_proband_label}</th><th>{_father_label}</th><th>{_mother_label}</th><th>フィルター</th></tr>\n'
            html += mtdna_mitomap_html
            html += '                </table>\n'
        if mtdna_trna_count > 0:
            html += f'                <div style="margin:6px 0 2px;font-size:0.85em;font-weight:bold;color:#e67e22">tRNA 病原性予測 ({mtdna_trna_count}件)</div>\n'
            html += f'                <table style="width:100%;font-size:0.85em"><tr><th>検体</th><th>バリアント</th><th>AF</th><th>MitoTIP</th><th>PON-mt-tRNA</th><th>{_proband_label}</th><th>{_father_label}</th><th>{_mother_label}</th><th>フィルター</th></tr>\n'
            html += mtdna_trna_html
            html += '                </table>\n'
    else:
        html += '                </table>\n'
    html += '            </div>\n        </div>\n'

    # ── Tiered Reports & Data Files (full width) ──
    html += '        <div class="card full-width">\n'
    html += '            <div class="card-header">レポート &amp; データファイル</div>\n'
    html += '            <div class="card-body">\n'

    # Helper: check file exists and return link or empty
    def _link(rel_path, label='Excel'):
        if os.path.exists(os.path.join(output_dir, rel_path)):
            return f'<a href="../{rel_path}">{label}</a>'
        return '<span style="color:#ccc;font-size:0.85em">0件</span>'

    def _size_str(rel_path):
        full = os.path.join(output_dir, rel_path)
        if os.path.exists(full):
            sz = os.path.getsize(full)
            if sz > 100_000_000:
                return f'{sz / 1_000_000:.0f} MB'
            elif sz > 1_000_000:
                return f'{sz / 1_000_000:.1f} MB'
            elif sz > 1_000:
                return f'{sz / 1_000:.0f} KB'
        return ''

    # Tier 1: Integrated Reports
    html += '                <div class="tier-section">\n'
    html += '                    <div class="tier-label"><span class="tier-tag" style="background:#e74c3c">Tier 1</span>'
    html += '<span class="tier-title-text">最初に見る - 統合レポート</span></div>\n'
    html += '                    <div class="tier-cards" style="grid-template-columns:repeat(auto-fit,minmax(250px,1fr))">\n'
    if os.path.exists(os.path.join(output_dir, 'integrated_report/integrated_clinical_report.xlsx')):
        html += '                        <a href="integrated_clinical_report.xlsx" class="tier-card-link red">'
        html += '<div class="tcl-title">統合臨床レポート (Excel)</div>'
        html += f'<div class="tcl-desc">Overview, ClinVar P/LP, Exomiser | {_size_str("integrated_report/integrated_clinical_report.xlsx")}</div></a>\n'
    if os.path.exists(os.path.join(output_dir, 'sv_cnv_integrated/unified_pathogenic_report.xlsx')):
        html += '                        <a href="../sv_cnv_integrated/unified_pathogenic_report.xlsx" class="tier-card-link red">'
        html += '<div class="tcl-title">SV/CNV/Repeat/Mosaic/mtDNA 統合</div>'
        html += f'<div class="tcl-desc">de novo SV/CNV, Repeat, モザイク, mtDNA | {_size_str("sv_cnv_integrated/unified_pathogenic_report.xlsx")}</div></a>\n'
    html += '                    </div>\n'
    html += '                </div>\n'

    # Tier 2: Pathogenic Detail Table
    # ── ACMG SF P/LP Alert Banner ──
    acmg_sf_alerts = []
    _role_jp_map = {'Proband': '発端者', 'Father': '父', 'Mother': '母'}
    if is_per_sample_dash:
        for m in ped_members:
            sid = m['individual']
            role_en = 'Proband' if m.get('affected') == 'Affected' and m.get('father', '0') != '0' else \
                   ('Father' if m.get('sex') == 'Male' and m.get('father', '0') == '0' else 'Mother')
            plp_vars = parse_acmg_sf_plp(_first(f'acmg_sf/{sid}_acmg_sf_report.tsv'))
            for v in plp_vars:
                acmg_sf_alerts.append({
                    'role': _role_jp_map.get(role_en, role_en), 'sample': short_sample(sid),
                    'gene': v.get('GENE', ''), 'chrom': v.get('CHROM', ''),
                    'pos': v.get('POS', ''), 'ref': v.get('REF', ''),
                    'alt': v.get('ALT', ''), 'clinvar': v.get('CLINVAR', ''),
                    'consequence': v.get('CONSEQUENCE', ''),
                })

    html += '                <div class="tier-section">\n'
    html += '                    <div class="tier-label"><span class="tier-tag" style="background:#e67e22">Tier 2</span>'
    html += '<span class="tier-title-text">疑ったら確認 - 病的バリアント詳細</span>'

    if acmg_sf_alerts:
        html += '</div>\n'
        html += '                    <div style="background:#fdedec;border:2px solid #c0392b;border-radius:10px;padding:16px 20px;margin:8px 0 14px 0;box-shadow:0 2px 8px rgba(192,57,43,0.15)">\n'
        html += '                      <div style="font-weight:bold;color:#922b21;font-size:1.15em;margin-bottom:10px">&#9888; ACMG SF v3.3 Pathogenic/Likely Pathogenic バリアント検出</div>\n'
        html += '                      <table style="width:100%;border-collapse:separate;border-spacing:0;font-size:0.9em;border-radius:8px;overflow:hidden">\n'
        html += '                      <tr><th style="padding:8px 12px;background:#922b21;color:white;text-align:left">対象者</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">遺伝子</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">位置</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">変異</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">ClinVar</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">変異タイプ</th></tr>\n'
        for a in acmg_sf_alerts:
            if a['role'] == '発端者':
                role_color, row_bg, badge_bg, badge_border = '#922b21', '#f9e0de', '#c0392b', '#a93226'
            elif a['role'] == '父':
                role_color, row_bg, badge_bg, badge_border = '#154360', '#d4e6f1', '#2471a3', '#1a5276'
            else:
                role_color, row_bg, badge_bg, badge_border = '#5b2c6f', '#e8daef', '#7d3c98', '#6c3483'
            clinvar_disp = a['clinvar'].replace('&', ' / ').replace('_', ' ').title()
            cons_disp = a['consequence'].replace('_', ' ').replace('&', ', ')
            cons_lower = a['consequence'].lower()
            if 'stop_gained' in cons_lower or 'frameshift' in cons_lower or 'splice_donor' in cons_lower or 'splice_acceptor' in cons_lower:
                cons_style = f'color:#922b21;font-weight:bold;background:#fadbd8;padding:2px 8px;border-radius:4px'
            elif 'missense' in cons_lower:
                cons_style = f'color:#b9770e;font-weight:bold;background:#fdebd0;padding:2px 8px;border-radius:4px'
            else:
                cons_style = 'color:#555'
            html += f'                      <tr style="background:{row_bg};border-bottom:2px solid white">'
            html += f'<td style="padding:8px 12px"><span style="display:inline-block;background:{badge_bg};border:1px solid {badge_border};color:white;padding:3px 14px;border-radius:14px;font-size:0.85em;font-weight:700;letter-spacing:0.3px">{a["role"]}</span><br><span style="font-size:0.75em;color:#777;margin-top:2px;display:inline-block">{a["sample"]}</span></td>'
            _sf_franklin = f'https://franklin.genoox.com/clinical-db/variant/snp/{a["chrom"]}-{a["pos"]}-{a["ref"]}-{a["alt"]}-hg38' if a.get('chrom') and a.get('pos') and a.get('ref') and a.get('alt') else ''
            _sf_gene_td = f'<a href="{_sf_franklin}" target="_blank" style="color:{role_color};text-decoration:none;border-bottom:1px dashed {role_color}" title="Franklin で詳細を確認">{a["gene"]}</a>' if _sf_franklin else a["gene"]
            html += f'<td style="font-weight:bold;font-size:1.1em;padding:8px 12px">{_sf_gene_td}</td>'
            html += f'<td style="font-family:monospace;font-size:0.85em;color:#555;padding:8px 12px">{a["chrom"]}:{a["pos"]}</td>'
            html += f'<td style="font-family:monospace;font-weight:600;padding:8px 12px">{a["ref"]}<span style="color:#c0392b">→</span>{a["alt"]}</td>'
            html += f'<td style="color:#922b21;font-weight:bold;padding:8px 12px">{clinvar_disp}</td>'
            html += f'<td style="{cons_style};padding:8px 12px">{cons_disp}</td></tr>\n'
        html += '                      </table>\n'
        html += '                    </div>\n'
        html += '                    <div class="tier-label">'  # re-open for the if block below

    if is_per_sample_dash:
        # Per-sample mode: columns per family member
        dash_samples = [m['individual'] for m in ped_members] if ped_members else [proband_dash or 'proband']
        ncol_dash = len(dash_samples) + 2
        html += '</div>\n'
        html += '                    <table class="link-table"><thead>\n'
        sample_th = ''.join(f'<th class="col-dv">{sn}</th>' for sn in dash_samples)
        html += f'                        <tr><th class="col-cat">カテゴリ</th>{sample_th}<th class="col-desc">説明</th></tr>\n'
        html += '                    </thead><tbody>\n'

        def _link_ps(tmpl, sn, label='Excel'):
            rel = tmpl.replace('{sample}', sn)
            if os.path.exists(os.path.join(output_dir, rel)):
                return f'<a href="../{rel}">{label}</a>'
            return '<span style="color:#ccc">-</span>'

        def _row_ps(label, tmpl, desc):
            cells = ''.join(f'<td>{_link_ps(tmpl, sn)}</td>' for sn in dash_samples)
            return f'<tr><td><strong>{label}</strong></td>{cells}<td>{desc}</td></tr>\n'

        html += f'                        <tr class="section-sep"><td colspan="{ncol_dash}">病的バリアントDB</td></tr>\n'
        for label, tmpl, desc in [
            ('ClinVar P/LP', 'clinvar/{sample}_clinvar_PLP.xlsx', 'ClinVar Pathogenic / Likely Pathogenic'),
            ('HGMD DM', 'high_damage/{sample}_hgmd_dm.xlsx', 'HGMD Disease Mutation'),
            ('ACMG SF v3.3', 'acmg_sf/{sample}_acmg_sf_report.xlsx', 'ACMG二次的所見（84遺伝子）'),
        ]:
            html += f'                        {_row_ps(label, tmpl, desc)}'
        html += f'                        <tr class="section-sep"><td colspan="{ncol_dash}">予測スコア</td></tr>\n'
        for label, tmpl, desc in [
            ('HIGH Impact', 'high_damage/{sample}_HIGH_impact.xlsx', 'VEP HIGH (frameshift, nonsense, splice等)'),
            ('SpliceAI', 'high_damage/{sample}_spliceai.xlsx', 'スプライシング異常予測'),
            ('AlphaMissense', 'high_damage/{sample}_alphamissense.xlsx', 'ミスセンス病原性予測'),
            ('REVEL', 'high_damage/{sample}_revel.xlsx', '統合ミスセンス病原性スコア'),
            ('CADD', 'high_damage/{sample}_cadd.xlsx', '統合有害性スコア'),
        ]:
            html += f'                        {_row_ps(label, tmpl, desc)}'
        html += f'                        <tr class="section-sep"><td colspan="{ncol_dash}">遺伝形式別（トリオ - Slivar）</td></tr>\n'
        for label, tmpl, desc in [
            ('De novo', 'excel/{sample}_slivar_denovo.xlsx', '新生突然変異'),
            ('Recessive', 'excel/{sample}_slivar_recessive.xlsx', '常染色体劣性'),
            ('Compound Het', 'excel/{sample}_slivar_compound_het.xlsx', '複合ヘテロ接合'),
            ('X-linked De novo', 'excel/{sample}_slivar_x_denovo.xlsx', 'X連鎖 新生突然変異'),
            ('X-linked Recessive', 'excel/{sample}_slivar_x_recessive.xlsx', 'X連鎖 劣性'),
        ]:
            html += f'                        {_row_ps(label, tmpl, desc)}'
        html += f'                        <tr class="section-sep"><td colspan="{ncol_dash}">経過観察</td></tr>\n'
        html += f'                        {_row_ps("VUS Watchlist", "vus_watchlist/{sample}_vus_watchlist.xlsx", "意義不明バリアント（要再評価）")}'
    else:
        html += '<span class="tier-desc-text">DV = DeepVariant (推奨) / GATK = HaplotypeCaller</span></div>\n'
        html += '                    <table class="link-table"><thead>\n'
        html += '                        <tr><th class="col-cat">カテゴリ</th><th class="col-dv">DV</th><th class="col-gatk">GATK</th><th class="col-desc">説明</th></tr>\n'
        html += '                    </thead><tbody>\n'
        html += '                        <tr class="section-sep"><td colspan="4">病的バリアントDB</td></tr>\n'
        for label, dv, gatk, desc in [
            ('ClinVar P/LP', 'clinvar/joint_dv_clinvar_PLP.xlsx', 'clinvar/joint_gatk_clinvar_PLP.xlsx', 'ClinVar Pathogenic / Likely Pathogenic'),
            ('HGMD DM', 'high_damage/joint_dv_hgmd_dm.xlsx', 'high_damage/joint_gatk_hgmd_dm.xlsx', 'HGMD Disease Mutation'),
            ('ACMG SF v3.3', 'acmg_sf/joint_dv_acmg_sf_report.xlsx', 'acmg_sf/joint_gatk_acmg_sf_report.xlsx', 'ACMG二次的所見（84遺伝子）'),
        ]:
            html += f'                        <tr><td><strong>{label}</strong></td><td>{_link(dv)}</td><td>{_link(gatk)}</td><td>{desc}</td></tr>\n'
        html += '                        <tr class="section-sep"><td colspan="4">予測スコア</td></tr>\n'
        for label, dv, gatk, desc in [
            ('HIGH Impact', 'high_damage/joint_dv_HIGH_impact.xlsx', 'high_damage/joint_gatk_HIGH_impact.xlsx', 'VEP HIGH (frameshift, nonsense, splice等)'),
            ('SpliceAI', 'high_damage/joint_dv_spliceai.xlsx', 'high_damage/joint_gatk_spliceai.xlsx', 'スプライシング異常予測'),
            ('AlphaMissense', 'high_damage/joint_dv_alphamissense.xlsx', 'high_damage/joint_gatk_alphamissense.xlsx', 'ミスセンス病原性予測 (DeepMind)'),
            ('REVEL', 'high_damage/joint_dv_revel.xlsx', 'high_damage/joint_gatk_revel.xlsx', '統合ミスセンス病原性スコア'),
            ('CADD', 'high_damage/joint_dv_cadd.xlsx', 'high_damage/joint_gatk_cadd.xlsx', '統合有害性スコア'),
        ]:
            html += f'                        <tr><td><strong>{label}</strong></td><td>{_link(dv)}</td><td>{_link(gatk)}</td><td>{desc}</td></tr>\n'
        html += '                        <tr class="section-sep"><td colspan="4">遺伝形式別（トリオ - Slivar）</td></tr>\n'
        for label, dv, gatk, desc in [
            ('De novo', 'excel/joint_dv_slivar_denovo.xlsx', 'excel/joint_gatk_slivar_denovo.xlsx', '新生突然変異'),
            ('Recessive', 'excel/joint_dv_slivar_recessive.xlsx', 'excel/joint_gatk_slivar_recessive.xlsx', '常染色体劣性'),
            ('Compound Het', 'excel/joint_dv_slivar_compound_het.xlsx', 'excel/joint_gatk_slivar_compound_het.xlsx', '複合ヘテロ接合'),
        ]:
            html += f'                        <tr><td><strong>{label}</strong></td><td>{_link(dv)}</td><td>{_link(gatk)}</td><td>{desc}</td></tr>\n'
        html += '                        <tr class="section-sep"><td colspan="4">経過観察</td></tr>\n'
        html += f'                        <tr><td><strong>VUS Watchlist</strong></td><td>{_link("vus_watchlist/joint_dv_vus_watchlist.xlsx")}</td><td>{_link("vus_watchlist/joint_gatk_vus_watchlist.xlsx")}</td><td>意義不明バリアント（要再評価）</td></tr>\n'

    html += '                    </tbody></table>\n'
    html += '                </div>\n'

    # Tier 3: Full Data
    html += '                <div class="tier-section">\n'
    html += '                    <div class="tier-label"><span class="tier-tag" style="background:#3498db">Tier 3</span>'
    html += '<span class="tier-title-text">さらに掘り下げ - 全データ・HTMLレポート</span></div>\n'
    if is_per_sample_dash:
        # Per-sample: table format with proband/father/mother columns
        html += '                    <table class="link-table"><thead>\n'
        html += '                        <tr><th class="col-cat">カテゴリ</th>'
        for sn in dash_samples:
            html += f'<th class="col-dv">{sn}</th>'
        html += '<th class="col-desc">説明</th></tr>\n'
        html += '                    </thead><tbody>\n'
        html += '                        <tr class="section-sep"><td colspan="{0}">Exomiser（表現型優先度）</td></tr>\n'.format(len(dash_samples) + 2)
        # Exomiser HTML
        html += '                        <tr><td><strong>Exomiser HTML</strong></td>'
        for sn in dash_samples:
            exo = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*exomiser*.html'))
            if exo:
                rel = os.path.relpath(exo[0], output_dir)
                html += f'<td><a href="../{rel}">HTML</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>Exomiser 表現型優先度スコアリング</td></tr>\n'
        # Exomiser genes TSV
        html += '                        <tr><td><strong>Exomiser Genes TSV</strong></td>'
        for sn in dash_samples:
            tsv = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*genes.tsv'))
            if tsv:
                rel = os.path.relpath(tsv[0], output_dir)
                html += f'<td><a href="../{rel}">TSV</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>遺伝子ランキング（タブ区切り）</td></tr>\n'
        # Exomiser variants TSV
        html += '                        <tr><td><strong>Exomiser Variants TSV</strong></td>'
        for sn in dash_samples:
            tsv = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*variants.tsv'))
            if tsv:
                rel = os.path.relpath(tsv[0], output_dir)
                html += f'<td><a href="../{rel}">TSV</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>ACMG/AMP分類バリアント一覧</td></tr>\n'
        # Exomiser JSON
        html += '                        <tr><td><strong>Exomiser JSON</strong></td>'
        for sn in dash_samples:
            jsn = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*exomiser*.json'))
            if jsn:
                rel = os.path.relpath(jsn[0], output_dir)
                html += f'<td><a href="../{rel}">JSON</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>プログラム解析用 全結果</td></tr>\n'
        html += '                        <tr class="section-sep"><td colspan="{0}">VEPアノテーション</td></tr>\n'.format(len(dash_samples) + 2)
        # VEP HTML
        html += '                        <tr><td><strong>VEP Summary HTML</strong></td>'
        for sn in dash_samples:
            vep_path = f'annotation/vep/{sn}_vep.html'
            if os.path.exists(os.path.join(output_dir, vep_path)):
                html += f'<td><a href="../{vep_path}">HTML</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>VEPアノテーション統計サマリー</td></tr>\n'
        html += '                        <tr class="section-sep"><td colspan="{0}">全バリアント</td></tr>\n'.format(len(dash_samples) + 2)
        # Full Excel
        html += '                        <tr><td><strong>全バリアント Excel</strong></td>'
        for sn in dash_samples:
            xlsx = f'excel/{sn}.xlsx'
            if os.path.exists(os.path.join(output_dir, xlsx)):
                sz = _size_str(xlsx)
                html += f'<td><a href="../{xlsx}">Excel ({sz})</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>全バリアントの完全データ</td></tr>\n'
        html += '                    </tbody></table>\n'
    else:
        html += '                    <div class="tier-cards">\n'
        # Exomiser
        for caller, label_suffix in [('dv', 'DV'), ('gatk', 'GATK')]:
            exo_html = glob.glob(os.path.join(output_dir, f'exomiser/*{caller}*html'))
            if exo_html:
                rel = exo_html[0].replace(output_dir + '/', '')
                html += f'                        <a href="../{rel}" class="tier-card-link blue"><div class="tcl-title">Exomiser ({label_suffix})</div><div class="tcl-desc">表現型優先度スコア HTML</div></a>\n'
        # VEP
        for caller, label_suffix in [('dv', 'DV'), ('gatk', 'GATK')]:
            vep_html = f'annotation/vep/joint_{caller}_vep.html'
            if os.path.exists(os.path.join(output_dir, vep_html)):
                html += f'                        <a href="../{vep_html}" class="tier-card-link blue"><div class="tcl-title">VEP Summary ({label_suffix})</div><div class="tcl-desc">VEPアノテーション統計</div></a>\n'
        # Full Excel
        for caller, label_suffix in [('dv', 'DV'), ('gatk', 'GATK')]:
            xlsx = f'excel/joint_{caller}.xlsx'
            if os.path.exists(os.path.join(output_dir, xlsx)):
                sz = _size_str(xlsx)
                warn = f' style="color:#d35400"' if sz and 'MB' in sz else ''
                html += f'                        <a href="../{xlsx}" class="tier-card-link blue"><div class="tcl-title">全バリアント Excel ({label_suffix})</div><div class="tcl-desc"{warn}>{sz} - 開くのに時間がかかります</div></a>\n' if sz else ''
        html += '                    </div>\n'
    html += '                </div>\n'

    # Tier 4: QC
    html += '                <div class="tier-section">\n'
    html += '                    <div class="tier-label"><span class="tier-tag" style="background:#95a5a6">Tier 4</span>'
    html += '<span class="tier-title-text">品質管理・技術情報</span></div>\n'
    html += '                    <div class="tier-cards" style="grid-template-columns:repeat(auto-fit,minmax(180px,1fr))">\n'
    tier4 = [
        ('multiqc/pipeline_multiqc_report.html', 'MultiQC', 'QC統合ダッシュボード'),
        ('pipeline_info/report.html', 'Pipeline Report', '実行詳細・リソース'),
        ('pipeline_info/timeline.html', 'Timeline', '実行タイムライン'),
        ('phasing/joint_dv_phase_stats.tsv', 'Phasing Stats', 'WhatsHap統計'),
    ]
    for rel, title, desc in tier4:
        if os.path.exists(os.path.join(output_dir, rel)):
            html += f'                        <a href="../{rel}" class="tier-card-link gray"><div class="tcl-title">{title}</div><div class="tcl-desc">{desc}</div></a>\n'
    html += '                    </div>\n'
    html += '                </div>\n'

    html += '            </div>\n        </div>\n'

    html += f'''    </div>
    <div class="footer">
        NGS Pipeline v6 臨床ダッシュボード | {timestamp}
    </div>
</body>
</html>
'''

    # Generate filtered variant Excel with only priority variants (all columns, styled)
    _priority_xlsx_path = os.path.join(os.path.dirname(html_path), 'priority_variants.xlsx')
    try:
        _full_xlsx = sorted(
            glob.glob(os.path.join(output_dir, 'excel/*dv*.xlsx')),
            key=lambda p: (0 if 'slivar' not in os.path.basename(p) else 1, len(os.path.basename(p)))
        )
        if _full_xlsx and _dash_snv:
            import openpyxl
            from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
            _src_wb = openpyxl.load_workbook(_full_xlsx[0], read_only=True)
            _src_ws = _src_wb.active
            _priority_positions = {(v['Chr'].replace('chr', ''), v['Pos']) for v in _dash_snv.values() if v.get('Pos')}
            _priority_positions |= {(v['Chr'], v['Pos']) for v in _dash_snv.values() if v.get('Pos')}
            _dst_wb = openpyxl.Workbook()
            _dst_ws = _dst_wb.active
            _dst_ws.title = 'Priority Variants'
            # Copy header row
            _header_row = list(_src_ws.iter_rows(min_row=1, max_row=1, values_only=True))[0]
            _dst_ws.append(list(_header_row))
            # Style header row
            _hdr_fill = PatternFill(start_color='1A5276', end_color='1A5276', fill_type='solid')
            _hdr_font = Font(bold=True, color='FFFFFF', size=10)
            _thin_border = Border(
                left=Side(style='thin', color='D5D8DC'),
                right=Side(style='thin', color='D5D8DC'),
                top=Side(style='thin', color='D5D8DC'),
                bottom=Side(style='thin', color='D5D8DC')
            )
            for _ci in range(1, len(_header_row) + 1):
                _cell = _dst_ws.cell(row=1, column=_ci)
                _cell.fill = _hdr_fill
                _cell.font = _hdr_font
                _cell.alignment = Alignment(horizontal='center', wrap_text=True)
                _cell.border = _thin_border
            # Find key columns for styling
            _chrom_idx = _pos_idx = _gene_idx = _clinvar_idx = _consequence_idx = None
            for _ci, _ch in enumerate(_header_row):
                if not _ch:
                    continue
                _ch_upper = str(_ch).upper()
                if _ch_upper in ('CHROM', '#CHROM', 'CHR'):
                    _chrom_idx = _ci
                elif _ch_upper in ('POS', 'START', 'POSITION'):
                    _pos_idx = _ci
                elif _ch_upper in ('GENE', 'SYMBOL', 'GENE_SYMBOL'):
                    _gene_idx = _ci
                elif 'CLNSIG' in _ch_upper or 'CLINVAR' in _ch_upper or _ch_upper == 'CLIN_SIG':
                    if _clinvar_idx is None:
                        _clinvar_idx = _ci
                elif _ch_upper in ('CONSEQUENCE', 'IMPACT', 'EFFECT'):
                    _consequence_idx = _ci
            # Copy matching data rows
            _copied = 0
            _fill_alt = PatternFill(start_color='F8F9FA', end_color='F8F9FA', fill_type='solid')
            _fill_pathogenic = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
            _fill_lp = PatternFill(start_color='FFE0CC', end_color='FFE0CC', fill_type='solid')
            _fill_vus = PatternFill(start_color='FFF9C4', end_color='FFF9C4', fill_type='solid')
            if _chrom_idx is not None and _pos_idx is not None:
                for _row in _src_ws.iter_rows(min_row=2, values_only=True):
                    _rc = str(_row[_chrom_idx]) if _row[_chrom_idx] else ''
                    _rp = str(_row[_pos_idx]) if _row[_pos_idx] else ''
                    if (_rc, _rp) in _priority_positions or (_rc.replace('chr', ''), _rp) in _priority_positions:
                        _dst_ws.append(list(_row))
                        _copied += 1
                        _rn = _copied + 1  # row number (1-indexed, header is row 1)
                        # Determine row color based on ClinVar significance
                        _cv_val = str(_row[_clinvar_idx]).lower() if _clinvar_idx is not None and _row[_clinvar_idx] else ''
                        if 'pathogenic' in _cv_val and 'likely' not in _cv_val and 'benign' not in _cv_val:
                            _row_fill = _fill_pathogenic
                        elif 'likely_pathogenic' in _cv_val or 'likely pathogenic' in _cv_val:
                            _row_fill = _fill_lp
                        elif 'uncertain' in _cv_val:
                            _row_fill = _fill_vus
                        elif _copied % 2 == 0:
                            _row_fill = _fill_alt
                        else:
                            _row_fill = None
                        for _ci in range(1, len(_row) + 1):
                            _cell = _dst_ws.cell(row=_rn, column=_ci)
                            _cell.border = _thin_border
                            if _row_fill:
                                _cell.fill = _row_fill
                            # Bold gene column
                            if _gene_idx is not None and _ci == _gene_idx + 1:
                                _cell.font = Font(bold=True, size=10)
            _src_wb.close()
            if _copied > 0:
                # Auto-fit column widths (estimate)
                for _ci in range(1, min(len(_header_row) + 1, 50)):
                    _col_letter = openpyxl.utils.get_column_letter(_ci)
                    _max_len = len(str(_header_row[_ci - 1] or ''))
                    for _rn in range(2, min(_copied + 2, 20)):
                        _cv = _dst_ws.cell(row=_rn, column=_ci).value
                        _max_len = max(_max_len, len(str(_cv or '')[:30]))
                    _dst_ws.column_dimensions[_col_letter].width = min(max(_max_len + 2, 8), 35)
                # Freeze header + auto-filter
                _dst_ws.freeze_panes = 'A2'
                _dst_ws.auto_filter.ref = _dst_ws.dimensions
                _dst_ws.sheet_properties.tabColor = 'C0392B'
                _dst_wb.save(_priority_xlsx_path)
                # Update gene links in HTML to use filtered Excel
                _rel_priority = os.path.basename(_priority_xlsx_path)
                html = html.replace(generate_dashboard_html._gene_xlsx_rel, _rel_priority) if hasattr(generate_dashboard_html, '_gene_xlsx_rel') and generate_dashboard_html._gene_xlsx_rel else html
            _dst_wb.close()
    except Exception as _pxe:
        print(f"Warning: priority_variants.xlsx generation error: {_pxe}")

    os.makedirs(os.path.dirname(html_path), exist_ok=True)
    with open(html_path, 'w', encoding='utf-8') as f:
        f.write(html)
    print(f"Dashboard saved: {html_path}")


def generate_index_html(output_dir, index_path):
    """Generate top-level index.html navigation hub at the output_dir root."""
    timestamp = datetime.now().strftime('%Y-%m-%d')

    ped_files = glob.glob(os.path.join(output_dir, '*.ped'))
    ped_members = read_ped(ped_files[0]) if ped_files else []
    family_id = ped_members[0]['family'] if ped_members else 'Unknown'

    # Identify roles
    proband = father = mother = None
    for m in ped_members:
        if m['affected'] == 'Affected' and m['father'] != '0':
            proband = m
        elif m['sex'] == 'Male' and m['father'] == '0':
            father = m
        elif m['sex'] == 'Female' and m['father'] == '0':
            mother = m

    def _exists(rel):
        return os.path.exists(os.path.join(output_dir, rel))

    def _link_card(rel, title, desc, css_class='blue', size_info=''):
        if not _exists(rel):
            return ''
        size_tag = f'<span class="tag size-warn">{size_info}</span>' if size_info else ''
        ext = rel.rsplit('.', 1)[-1].lower()
        ext_css = {'html': 'html', 'xlsx': 'xlsx', 'pdf': 'pdf'}.get(ext, '')
        ext_tag = f'<span class="tag {ext_css}">{ext.upper()}</span>' if ext_css else ''
        return (f'<a href="{rel}" class="file-card {css_class}">'
                f'<div class="card-title">{title}</div>'
                f'<div class="card-desc">{desc}</div>'
                f'<div class="card-meta">{ext_tag}{size_tag}</div></a>\n')

    def _size_str(rel):
        full = os.path.join(output_dir, rel)
        if os.path.exists(full):
            sz = os.path.getsize(full)
            if sz > 100_000_000:
                return f'{sz / 1_000_000:.0f} MB'
            elif sz > 1_000:
                return f'{sz / 1_000:.0f} KB'
        return ''

    def _tier2_row(label, dv_rel, gatk_rel, desc):
        dv_link = f'<a href="{dv_rel}">Excel</a>' if _exists(dv_rel) else '<span style="color:#ccc">-</span>'
        gatk_link = f'<a href="{gatk_rel}">Excel</a>' if _exists(gatk_rel) else '<span style="color:#ccc">-</span>'
        return f'<tr><td><strong>{label}</strong></td><td>{dv_link}</td><td>{gatk_link}</td><td>{desc}</td></tr>\n'

    def _tier2_row_persample(label, path_template, desc):
        """Generate a table row with per-sample columns (Proband/Father/Mother)."""
        cells = ''
        for sn in sample_names:
            rel = path_template.replace('{sample}', sn)
            if _exists(rel):
                cells += f'<td><a href="{rel}">Excel</a></td>'
            else:
                cells += '<td><span style="color:#ccc">-</span></td>'
        return f'<tr><td><strong>{label}</strong></td>{cells}<td>{desc}</td></tr>\n'

    # Build member info
    members_html = ''
    for label, m, color in [('発端者', proband, '#e74c3c'), ('父', father, '#3498db'), ('母', mother, '#e67e22')]:
        if m:
            badge = '罹患' if m['affected'] == 'Affected' else '非罹患'
            sex_part = f" {'男' if m['sex']=='Male' else '女' if m['sex']=='Female' else m['sex']}" if m['sex'] not in ('Unknown', '') else ''
            members_html += f'<div class="member"><div class="dot" style="background:{color}"></div> <strong>{short_sample(m["individual"])}</strong> {label}{sex_part} ({badge})</div>'

    # Exomiser HTML paths (dynamic)
    exo_dv = glob.glob(os.path.join(output_dir, 'exomiser/*dv*html'))
    exo_gatk = glob.glob(os.path.join(output_dir, 'exomiser/*gatk*html'))
    exo_dv_rel = os.path.relpath(exo_dv[0], output_dir) if exo_dv else ''
    exo_gatk_rel = os.path.relpath(exo_gatk[0], output_dir) if exo_gatk else ''

    # CNVkit diagrams
    cnvkit_pdfs = sorted(glob.glob(os.path.join(output_dir, 'cnv/cnvkit/*-diagram.pdf')))

    # Detect per-sample mode (VCF_TRIO) vs joint-VCF mode (TRIO)
    has_joint = bool(glob.glob(os.path.join(output_dir, 'clinvar/joint_*')) or
                     glob.glob(os.path.join(output_dir, 'excel/joint_*')))
    is_per_sample = not has_joint
    if is_per_sample:
        sample_names = [m['individual'] for m in ped_members] if ped_members else []
        if not sample_names:
            # Fallback: scan clinvar dir for sample names
            for f in sorted(glob.glob(os.path.join(output_dir, 'clinvar/*_clinvar_PLP.xlsx'))):
                sn = os.path.basename(f).replace('_clinvar_PLP.xlsx', '')
                sample_names.append(sn)
        proband_name = proband['individual'] if proband else (sample_names[0] if sample_names else 'proband')

    html = f'''<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>WGS Trio Analysis - {family_id}</title>
    <style>
        * {{ box-sizing: border-box; margin: 0; padding: 0; }}
        body {{ font-family: 'Segoe UI', 'Hiragino Sans', sans-serif; background: #f0f2f5; color: #333; line-height: 1.6; }}
        .header {{ background: linear-gradient(135deg, #1a252f, #2c3e50, #3498db); color: white; padding: 35px 40px 25px; }}
        .header h1 {{ font-size: 1.9em; margin-bottom: 6px; }}
        .header .subtitle {{ font-size: 1.05em; opacity: 0.9; margin-bottom: 12px; }}
        .header .meta {{ opacity: 0.7; font-size: 0.85em; }}
        .header .family-info {{ display: flex; gap: 18px; margin-top: 14px; flex-wrap: wrap; }}
        .header .member {{ display: flex; align-items: center; gap: 8px; background: rgba(255,255,255,0.12); padding: 6px 14px; border-radius: 20px; font-size: 0.9em; }}
        .header .dot {{ width: 10px; height: 10px; border-radius: 50%; }}
        .nav-links {{ background: #2c3e50; padding: 8px 40px; display: flex; gap: 20px; }}
        .nav-links a {{ color: rgba(255,255,255,0.8); text-decoration: none; font-size: 0.85em; padding: 4px 0; border-bottom: 2px solid transparent; transition: all 0.2s; }}
        .nav-links a:hover {{ color: white; border-bottom-color: #3498db; }}
        .nav-links a.active {{ color: white; border-bottom-color: #3498db; }}
        .container {{ max-width: 1400px; margin: 0 auto; padding: 25px 40px; }}
        .workflow {{ background: white; border-radius: 12px; padding: 24px 28px; margin-bottom: 25px; box-shadow: 0 2px 6px rgba(0,0,0,0.06); }}
        .workflow h2 {{ font-size: 1.15em; color: #2c3e50; margin-bottom: 16px; }}
        .workflow-steps {{ display: flex; align-items: flex-start; gap: 0; flex-wrap: wrap; justify-content: center; }}
        .step {{ text-align: center; padding: 12px 16px; }}
        .step-num {{ width: 36px; height: 36px; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-weight: bold; font-size: 0.95em; margin: 0 auto 8px; }}
        .step-label {{ font-size: 0.8em; color: #555; max-width: 110px; }}
        .step-arrow {{ display: flex; align-items: center; padding-top: 8px; color: #bdc3c7; font-size: 1.4em; }}
        .tier {{ margin-bottom: 25px; }}
        .tier-header {{ display: flex; align-items: center; gap: 12px; margin-bottom: 14px; }}
        .tier-badge {{ padding: 4px 14px; border-radius: 16px; color: white; font-size: 0.8em; font-weight: 600; }}
        .tier-title {{ font-size: 1.1em; font-weight: 600; color: #2c3e50; }}
        .tier-desc {{ font-size: 0.85em; color: #888; }}
        .tier-grid {{ display: grid; gap: 14px; }}
        .tier-grid.t1 {{ grid-template-columns: repeat(auto-fit, minmax(300px, 1fr)); }}
        .tier-grid.t2 {{ grid-template-columns: 1fr; }}
        .tier-grid.t3 {{ grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); }}
        .tier-grid.t4 {{ grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); }}
        .file-card {{ background: white; border-radius: 10px; padding: 18px 20px; box-shadow: 0 2px 6px rgba(0,0,0,0.06); text-decoration: none; color: inherit; transition: all 0.2s; display: block; border-left: 4px solid transparent; }}
        .file-card:hover {{ box-shadow: 0 4px 16px rgba(0,0,0,0.12); transform: translateY(-1px); }}
        .file-card.primary {{ border-left-color: #e74c3c; }}
        .file-card.secondary {{ border-left-color: #e67e22; }}
        .file-card.tertiary {{ border-left-color: #3498db; }}
        .file-card.qc {{ border-left-color: #95a5a6; }}
        .file-card .card-title {{ font-weight: 600; font-size: 0.95em; color: #2c3e50; margin-bottom: 4px; }}
        .file-card .card-desc {{ font-size: 0.8em; color: #888; margin-bottom: 8px; }}
        .file-card .card-meta {{ display: flex; gap: 8px; flex-wrap: wrap; }}
        .file-card .tag {{ font-size: 0.7em; padding: 2px 8px; border-radius: 10px; background: #ecf0f1; color: #555; }}
        .file-card .tag.html {{ background: #eaf2f8; color: #2980b9; }}
        .file-card .tag.xlsx {{ background: #e8f8f5; color: #1abc9c; }}
        .file-card .tag.pdf {{ background: #fdedec; color: #e74c3c; }}
        .file-card .tag.size-warn {{ background: #fef9e7; color: #d35400; }}
        .dv-gatk-table {{ width: 100%; background: white; border-radius: 10px; overflow: hidden; box-shadow: 0 2px 6px rgba(0,0,0,0.06); }}
        .dv-gatk-table th {{ padding: 10px 14px; font-size: 0.85em; font-weight: 600; }}
        .dv-gatk-table th.cat-col {{ background: #f8f9fa; text-align: left; width: 22%; }}
        .dv-gatk-table th.dv-col {{ background: #eaf2f8; text-align: center; width: 20%; }}
        .dv-gatk-table th.gatk-col {{ background: #f4ecf7; text-align: center; width: 20%; }}
        .dv-gatk-table th.desc-col {{ background: #f8f9fa; text-align: left; width: 38%; }}
        .dv-gatk-table td {{ padding: 8px 14px; border-bottom: 1px solid #f0f0f0; font-size: 0.85em; }}
        .dv-gatk-table tr:hover {{ background: #fafafa; }}
        .dv-gatk-table td:nth-child(2), .dv-gatk-table td:nth-child(3) {{ text-align: center; }}
        .dv-gatk-table a {{ color: #2980b9; text-decoration: none; font-weight: 500; }}
        .dv-gatk-table a:hover {{ text-decoration: underline; }}
        .dv-gatk-table .section-row td {{ background: #f8f9fa; font-weight: 600; color: #555; padding: 10px 14px; border-bottom: 2px solid #e0e0e0; }}
        details {{ background: white; border-radius: 10px; padding: 18px 24px; margin-bottom: 20px; box-shadow: 0 2px 6px rgba(0,0,0,0.06); }}
        summary {{ cursor: pointer; font-weight: 600; font-size: 0.95em; color: #2c3e50; }}
        summary:hover {{ color: #3498db; }}
        .raw-paths {{ font-family: monospace; font-size: 0.78em; color: #777; background: #f8f9fa; padding: 14px 18px; border-radius: 8px; line-height: 1.8; }}
        .raw-paths .path-label {{ color: #555; font-weight: 600; display: inline-block; width: 140px; font-family: 'Segoe UI', sans-serif; }}
        .footer {{ text-align: center; padding: 25px; color: #999; font-size: 0.82em; }}
    </style>
</head>
<body>
    <div class="header">
        <h1>WGS Trio Analysis Results</h1>
        <div class="subtitle">{family_id}</div>
        <div class="family-info">{members_html}</div>
        <div class="meta" style="margin-top:12px">Generated: {timestamp} | Pipeline: NGS Pipeline v6 | Reference: GRCh38</div>
    </div>
    <div class="nav-links">
        <a href="#" class="active">Index</a>
        <a href="integrated_report/clinical_dashboard.html">臨床ダッシュボード</a>
        <a href="README_使い方.html">使い方ガイド</a>
    </div>
    <div class="container">
        <div class="workflow">
            <h2>&#9654; 推奨ワークフロー</h2>
            <div class="workflow-steps">
                <div class="step"><div class="step-num" style="background:#e74c3c">1</div><div class="step-label"><strong>Dashboard</strong><br>全体像を把握</div></div>
                <div class="step-arrow">&#8594;</div>
                <div class="step"><div class="step-num" style="background:#e74c3c">2</div><div class="step-label"><strong>統合Excel</strong><br>臨床サマリー</div></div>
                <div class="step-arrow">&#8594;</div>
                <div class="step"><div class="step-num" style="background:#e67e22">3</div><div class="step-label"><strong>病的バリアント</strong><br>ClinVar/HGMD</div></div>
                <div class="step-arrow">&#8594;</div>
                <div class="step"><div class="step-num" style="background:#e67e22">4</div><div class="step-label"><strong>遺伝形式</strong><br>de novo/recessive</div></div>
                <div class="step-arrow">&#8594;</div>
                <div class="step"><div class="step-num" style="background:#3498db">5</div><div class="step-label"><strong>全データ</strong><br>Exomiser/VEP</div></div>
                <div class="step-arrow">&#8594;</div>
                <div class="step"><div class="step-num" style="background:#95a5a6">6</div><div class="step-label"><strong>QC確認</strong><br>必要に応じて</div></div>
            </div>
        </div>
'''

    # Tier 1
    html += '        <div class="tier"><div class="tier-header"><span class="tier-badge" style="background:#e74c3c">Tier 1</span><span class="tier-title">最初に見る - 臨床サマリー</span></div>\n'
    html += '        <div class="tier-grid t1">\n'
    html += _link_card('integrated_report/clinical_dashboard.html', '臨床ダッシュボード',
                        '家系情報、Kinship、バリアント数、Exomiser上位候補、SV/CNV de novo結果', 'primary')
    html += _link_card('integrated_report/integrated_clinical_report.xlsx', '統合臨床レポート (Excel)',
                        '全解析結果の臨床サマリー。★SNV_Priority（優先度順トップ候補）, Overview, ClinVar P/LP, Exomiser候補', 'primary',
                        _size_str('integrated_report/integrated_clinical_report.xlsx'))
    html += _link_card('sv_cnv_integrated/unified_pathogenic_report.xlsx', 'SV/CNV/Repeat/Mosaic/mtDNA 統合レポート',
                        '構造変異・コピー数変異・リピート伸長・モザイク・ミトコンドリアのトリオ解析', 'primary',
                        _size_str('sv_cnv_integrated/unified_pathogenic_report.xlsx'))
    html += _link_card('mtdna/mtdna_family_report.xlsx', 'mtDNA ファミリーレポート (Excel)',
                        'トリオmtDNA統合: 母系遺伝チェック、De Novo変異、ヘテロプラスミー比較、全バリアント一覧', 'primary',
                        _size_str('mtdna/mtdna_family_report.xlsx'))
    # Per-sample integrated variant files
    integrated_per_sample = sorted(glob.glob(os.path.join(output_dir, 'integrated_per_sample/*_integrated_variants.xlsx')))
    if integrated_per_sample:
        for f in integrated_per_sample:
            sn = os.path.basename(f).replace('_integrated_variants.xlsx', '')
            role_label = {'proband': 'Proband', 'father': 'Father', 'mother': 'Mother'}.get(sn, sn)
            rel = os.path.relpath(f, output_dir)
            html += _link_card(rel, f'{role_label} 統合バリアントレポート',
                               f'{sn} の全カテゴリ統合 (ClinVar/ACMG SF/HIGH/CADD/Slivar等) + Trio GT + 遺伝形式', 'primary',
                               _size_str(rel))
    html += '        </div></div>\n'

    # Tier 2
    # ── Build ACMG SF P/LP alerts for index.html ──
    acmg_sf_alerts = []
    _role_jp_map2 = {'Proband': '発端者', 'Father': '父', 'Mother': '母'}
    if is_per_sample:
        for m in ped_members:
            sid = m['individual']
            role_en = 'Proband' if m.get('affected') == 'Affected' and m.get('father', '0') != '0' else \
                   ('Father' if m.get('sex') == 'Male' and m.get('father', '0') == '0' else 'Mother')
            tsv_path = os.path.join(output_dir, f'acmg_sf/{sid}_acmg_sf_report.tsv')
            plp_vars = parse_acmg_sf_plp(tsv_path)
            for v in plp_vars:
                acmg_sf_alerts.append({
                    'role': _role_jp_map2.get(role_en, role_en), 'sample': short_sample(sid),
                    'gene': v.get('GENE', ''), 'chrom': v.get('CHROM', ''),
                    'pos': v.get('POS', ''), 'ref': v.get('REF', ''),
                    'alt': v.get('ALT', ''), 'clinvar': v.get('CLINVAR', ''),
                    'consequence': v.get('CONSEQUENCE', ''),
                })

    html += '        <div class="tier"><div class="tier-header"><span class="tier-badge" style="background:#e67e22">Tier 2</span><span class="tier-title">疑ったら確認 - 病的バリアント詳細</span></div>\n'

    # ACMG SF P/LP Alert Banner (index.html)
    if acmg_sf_alerts:
        html += '        <div style="background:#fdedec;border:2px solid #c0392b;border-radius:10px;padding:16px 20px;margin:0 0 14px 0;box-shadow:0 2px 8px rgba(192,57,43,0.15)">\n'
        html += '          <div style="font-weight:bold;color:#922b21;font-size:1.15em;margin-bottom:10px">&#9888; ACMG SF v3.3 Pathogenic/Likely Pathogenic バリアント検出</div>\n'
        html += '          <table style="width:100%;border-collapse:separate;border-spacing:0;font-size:0.9em;border-radius:8px;overflow:hidden">\n'
        html += '          <tr><th style="padding:8px 12px;background:#922b21;color:white;text-align:left">対象者</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">遺伝子</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">位置</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">変異</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">ClinVar</th><th style="background:#922b21;color:white;padding:8px 12px;text-align:left">変異タイプ</th></tr>\n'
        for a in acmg_sf_alerts:
            if a['role'] == '発端者':
                role_color, row_bg, badge_bg, badge_border = '#922b21', '#f9e0de', '#c0392b', '#a93226'
            elif a['role'] == '父':
                role_color, row_bg, badge_bg, badge_border = '#154360', '#d4e6f1', '#2471a3', '#1a5276'
            else:
                role_color, row_bg, badge_bg, badge_border = '#5b2c6f', '#e8daef', '#7d3c98', '#6c3483'
            clinvar_disp = a['clinvar'].replace('&', ' / ').replace('_', ' ').title()
            cons_disp = a['consequence'].replace('_', ' ').replace('&', ', ')
            cons_lower = a['consequence'].lower()
            if 'stop_gained' in cons_lower or 'frameshift' in cons_lower or 'splice_donor' in cons_lower or 'splice_acceptor' in cons_lower:
                cons_style = f'color:#922b21;font-weight:bold;background:#fadbd8;padding:2px 8px;border-radius:4px'
            elif 'missense' in cons_lower:
                cons_style = f'color:#b9770e;font-weight:bold;background:#fdebd0;padding:2px 8px;border-radius:4px'
            else:
                cons_style = 'color:#555'
            html += f'          <tr style="background:{row_bg};border-bottom:2px solid white">'
            html += f'<td style="padding:8px 12px"><span style="display:inline-block;background:{badge_bg};border:1px solid {badge_border};color:white;padding:3px 14px;border-radius:14px;font-size:0.85em;font-weight:700;letter-spacing:0.3px">{a["role"]}</span><br><span style="font-size:0.75em;color:#777;margin-top:2px;display:inline-block">{a["sample"]}</span></td>'
            _sf2_franklin = f'https://franklin.genoox.com/clinical-db/variant/snp/{a["chrom"]}-{a["pos"]}-{a["ref"]}-{a["alt"]}-hg38' if a.get('chrom') and a.get('pos') and a.get('ref') and a.get('alt') else ''
            _sf2_gene_td = f'<a href="{_sf2_franklin}" target="_blank" style="color:{role_color};text-decoration:none;border-bottom:1px dashed {role_color}" title="Franklin で詳細を確認">{a["gene"]}</a>' if _sf2_franklin else a["gene"]
            html += f'<td style="font-weight:bold;font-size:1.1em;padding:8px 12px">{_sf2_gene_td}</td>'
            html += f'<td style="font-family:monospace;font-size:0.85em;color:#555;padding:8px 12px">{a["chrom"]}:{a["pos"]}</td>'
            html += f'<td style="font-family:monospace;font-weight:600;padding:8px 12px">{a["ref"]}<span style="color:#c0392b">→</span>{a["alt"]}</td>'
            html += f'<td style="color:#922b21;font-weight:bold;padding:8px 12px">{clinvar_disp}</td>'
            html += f'<td style="{cons_style};padding:8px 12px">{cons_disp}</td></tr>\n'
        html += '          </table>\n'
        html += '        </div>\n'

    html += '        <div class="tier-grid t2"><table class="dv-gatk-table"><thead>\n'

    if is_per_sample:
        # Per-sample mode (VCF_TRIO): columns = sample names
        ncol = len(sample_names) + 2  # category + samples + desc
        sample_headers = ''.join(f'<th class="dv-col">{sn}</th>' for sn in sample_names)
        html += f'            <tr><th class="cat-col">カテゴリ</th>{sample_headers}<th class="desc-col">説明</th></tr></thead><tbody>\n'
        html += f'            <tr class="section-row"><td colspan="{ncol}">病的バリアントDB</td></tr>\n'
        for label, tmpl, desc in [
            ('ClinVar P/LP', 'clinvar/{sample}_clinvar_PLP.xlsx', 'ClinVar Pathogenic / Likely Pathogenic'),
            ('HGMD DM', 'high_damage/{sample}_hgmd_dm.xlsx', 'HGMD Disease Mutation'),
            ('ACMG SF v3.3', 'acmg_sf/{sample}_acmg_sf_report.xlsx', 'ACMG二次的所見（84遺伝子）'),
        ]:
            html += f'            {_tier2_row_persample(label, tmpl, desc)}'
        html += f'            <tr class="section-row"><td colspan="{ncol}">予測スコア</td></tr>\n'
        for label, tmpl, desc in [
            ('HIGH Impact', 'high_damage/{sample}_HIGH_impact.xlsx', 'VEP HIGH (frameshift, nonsense, splice等)'),
            ('SpliceAI', 'high_damage/{sample}_spliceai.xlsx', 'スプライシング異常予測'),
            ('AlphaMissense', 'high_damage/{sample}_alphamissense.xlsx', 'ミスセンス病原性予測'),
            ('REVEL', 'high_damage/{sample}_revel.xlsx', '統合ミスセンス病原性スコア'),
            ('CADD', 'high_damage/{sample}_cadd.xlsx', '統合有害性スコア'),
        ]:
            html += f'            {_tier2_row_persample(label, tmpl, desc)}'
        html += f'            <tr class="section-row"><td colspan="{ncol}">遺伝形式別（トリオ - Slivar）</td></tr>\n'
        for label, tmpl, desc in [
            ('De novo', 'excel/{sample}_slivar_denovo.xlsx', '新生突然変異'),
            ('Recessive', 'excel/{sample}_slivar_recessive.xlsx', '常染色体劣性'),
            ('Compound Het', 'excel/{sample}_slivar_compound_het.xlsx', '複合ヘテロ接合'),
            ('X-linked De novo', 'excel/{sample}_slivar_x_denovo.xlsx', 'X連鎖 新生突然変異'),
            ('X-linked Recessive', 'excel/{sample}_slivar_x_recessive.xlsx', 'X連鎖 劣性'),
        ]:
            html += f'            {_tier2_row_persample(label, tmpl, desc)}'
        html += f'            <tr class="section-row"><td colspan="{ncol}">経過観察</td></tr>\n'
        html += f'            {_tier2_row_persample("VUS Watchlist", "vus_watchlist/{sample}_vus_watchlist.xlsx", "意義不明バリアント（要再評価）")}'
        html += f'            <tr class="section-row"><td colspan="{ncol}">ACMG/AMP 分類</td></tr>\n'
        # Exomiser per-sample
        exo_var_files = sorted(glob.glob(os.path.join(output_dir, 'exomiser/*variants.tsv')))
        if exo_var_files:
            cells = ''
            for sn in sample_names:
                matches = [f for f in exo_var_files if os.path.basename(f).startswith(sn + '_')]
                if matches:
                    rel = os.path.relpath(matches[0], output_dir)
                    cells += f'<td><a href="{rel}">TSV</a></td>'
                else:
                    cells += '<td><span style="color:#ccc">-</span></td>'
            html += f'            <tr><td>Exomiser ACMG</td>{cells}<td>Jannovar ACMG/AMP分類 (P/LP/VUS/B) + エビデンスコード</td></tr>\n'
    else:
        # Joint mode (TRIO): DV/GATK columns
        html += '            <tr><th class="cat-col">カテゴリ</th><th class="dv-col">DeepVariant</th><th class="gatk-col">GATK</th><th class="desc-col">説明</th></tr></thead><tbody>\n'
        html += '            <tr class="section-row"><td colspan="4">病的バリアントDB</td></tr>\n'
        for label, dv, gatk, desc in [
            ('ClinVar P/LP', 'clinvar/joint_dv_clinvar_PLP.xlsx', 'clinvar/joint_gatk_clinvar_PLP.xlsx', 'ClinVar Pathogenic / Likely Pathogenic'),
            ('HGMD DM', 'high_damage/joint_dv_hgmd_dm.xlsx', 'high_damage/joint_gatk_hgmd_dm.xlsx', 'HGMD Disease Mutation'),
            ('ACMG SF v3.3', 'acmg_sf/joint_dv_acmg_sf_report.xlsx', 'acmg_sf/joint_gatk_acmg_sf_report.xlsx', 'ACMG二次的所見（84遺伝子）'),
        ]:
            html += f'            {_tier2_row(label, dv, gatk, desc)}'
        html += '            <tr class="section-row"><td colspan="4">予測スコア</td></tr>\n'
        for label, dv, gatk, desc in [
            ('HIGH Impact', 'high_damage/joint_dv_HIGH_impact.xlsx', 'high_damage/joint_gatk_HIGH_impact.xlsx', 'VEP HIGH (frameshift, nonsense, splice等)'),
            ('SpliceAI', 'high_damage/joint_dv_spliceai.xlsx', 'high_damage/joint_gatk_spliceai.xlsx', 'スプライシング異常予測'),
            ('AlphaMissense', 'high_damage/joint_dv_alphamissense.xlsx', 'high_damage/joint_gatk_alphamissense.xlsx', 'ミスセンス病原性予測'),
            ('REVEL', 'high_damage/joint_dv_revel.xlsx', 'high_damage/joint_gatk_revel.xlsx', '統合ミスセンス病原性スコア'),
            ('CADD', 'high_damage/joint_dv_cadd.xlsx', 'high_damage/joint_gatk_cadd.xlsx', '統合有害性スコア'),
        ]:
            html += f'            {_tier2_row(label, dv, gatk, desc)}'
        html += '            <tr class="section-row"><td colspan="4">遺伝形式別（トリオ - Slivar）</td></tr>\n'
        for label, dv, gatk, desc in [
            ('De novo', 'excel/joint_dv_slivar_denovo.xlsx', 'excel/joint_gatk_slivar_denovo.xlsx', '新生突然変異'),
            ('Recessive', 'excel/joint_dv_slivar_recessive.xlsx', 'excel/joint_gatk_slivar_recessive.xlsx', '常染色体劣性'),
            ('Compound Het', 'excel/joint_dv_slivar_compound_het.xlsx', 'excel/joint_gatk_slivar_compound_het.xlsx', '複合ヘテロ接合'),
        ]:
            html += f'            {_tier2_row(label, dv, gatk, desc)}'
        html += '            <tr class="section-row"><td colspan="4">経過観察</td></tr>\n'
        html += f'            {_tier2_row("VUS Watchlist", "vus_watchlist/joint_dv_vus_watchlist.xlsx", "vus_watchlist/joint_gatk_vus_watchlist.xlsx", "意義不明バリアント（要再評価）")}'
        html += '            <tr class="section-row"><td colspan="4">ACMG/AMP 分類</td></tr>\n'
        # Exomiser ACMG - variants.tsv
        exo_dv_var = glob.glob(os.path.join(output_dir, 'exomiser/*dv*variants.tsv'))
        exo_gatk_var = glob.glob(os.path.join(output_dir, 'exomiser/*gatk*variants.tsv'))
        if exo_dv_var or exo_gatk_var:
            dv_link = f'<a href="{os.path.relpath(exo_dv_var[0], output_dir)}">TSV</a>' if exo_dv_var else '-'
            gatk_link = f'<a href="{os.path.relpath(exo_gatk_var[0], output_dir)}">TSV</a>' if exo_gatk_var else '-'
            html += f'            <tr><td>Exomiser ACMG</td><td>{dv_link}</td><td>{gatk_link}</td><td>Jannovar ACMG/AMP分類 (P/LP/VUS/B) + エビデンスコード</td></tr>\n'
    # mtDNA ACMG - only DV column (mtDNA is caller-independent)
    mtdna_acmg_files = glob.glob(os.path.join(output_dir, 'mtdna/*_acmg_classification.tsv'))
    if mtdna_acmg_files:
        mtdna_rel = os.path.relpath(mtdna_acmg_files[0], output_dir)
        html += f'            <tr><td>mtDNA ACMG/AMP</td><td><a href="{mtdna_rel}">TSV</a></td><td>-</td><td>McCormick 2020 ACMG/AMP mtDNA 5段階分類</td></tr>\n'
    # ClassifyCNV
    classifycnv_results = glob.glob(os.path.join(output_dir, 'cnv/classifycnv/*/ClassifyCNV_results.tsv'))
    if classifycnv_results:
        ccnv_rel = os.path.relpath(classifycnv_results[0], output_dir)
        html += f'            <tr><td>ClassifyCNV ACMG</td><td><a href="{ccnv_rel}">TSV</a></td><td>-</td><td>ACMG CNV分類 (ClinGen Dosage Sensitivity)</td></tr>\n'
    # mtDNA per-sample results
    mtdna_annotated = sorted(glob.glob(os.path.join(output_dir, 'mtdna/*_mtdna_annotated.vcf.gz')))
    mtdna_haplogrep = sorted(glob.glob(os.path.join(output_dir, 'mtdna/*_haplogrep.txt')))
    mtdna_stats = sorted(glob.glob(os.path.join(output_dir, 'mtdna/*_mtdna_stats.txt')))
    # mtDNA section
    mtdna_family_report = os.path.join(output_dir, 'mtdna/mtdna_family_report.xlsx')
    has_mtdna_family = os.path.exists(mtdna_family_report)
    ncol_mtdna = len(sample_names) + 2 if is_per_sample else 4
    if has_mtdna_family or mtdna_annotated or mtdna_haplogrep:
        html += f'            <tr class="section-row"><td colspan="{ncol_mtdna}">ミトコンドリアDNA</td></tr>\n'
    # mtDNA QC summary with mtCN
    if mtdna_stats:
        _mtdna_summary = []
        for sf in mtdna_stats:
            sn = os.path.basename(sf).replace('_mtdna_stats.txt', '')
            st = {}
            try:
                with open(sf) as fh:
                    for line in fh:
                        if ':' in line:
                            k, v = line.strip().split(':', 1)
                            st[k.strip()] = v.strip()
            except Exception:
                pass
            parts = sn.split('_')
            short = parts[-3] if len(parts) >= 3 else sn
            role_label = ''
            for m in ped_members:
                if m['individual'] == sn:
                    if m['affected'] == 'Affected' and m['father'] != '0':
                        role_label = 'Proband'
                    elif m['sex'] == 'Male' and m['father'] == '0':
                        role_label = 'Father'
                    elif m['sex'] == 'Female' and m['father'] == '0':
                        role_label = 'Mother'
                    break
            _mtdna_summary.append({
                'short': short, 'role': role_label,
                'cov': st.get('Mean mtDNA coverage', '?'),
                'auto_cov': st.get('Autosomal coverage', '?'),
                'mtcn': st.get('mtDNA copy number', '?'),
                'completeness': st.get('Genome completeness (>=10x)', '?'),
                'det_limit': st.get('Heteroplasmy detection limit', '?'),
                'haplo': st.get('Haplogroup', '?'),
                'pass_vars': st.get('PASS variants', '?'),
            })
        mtcn_table = ('<table style="width:100%;border-collapse:collapse;font-size:0.85em;margin:4px 0">'
                      '<tr style="background:#1a252f;color:white">'
                      '<th style="padding:6px 10px;text-align:left">検体</th>'
                      '<th style="padding:6px 10px;text-align:left">役割</th>'
                      '<th style="padding:6px 10px;text-align:right">mtDNAカバレッジ</th>'
                      '<th style="padding:6px 10px;text-align:right">常染色体カバレッジ</th>'
                      '<th style="padding:6px 10px;text-align:right;font-weight:bold;color:#f1c40f">mtCN</th>'
                      '<th style="padding:6px 10px;text-align:right">完全性</th>'
                      '<th style="padding:6px 10px;text-align:right">ヘテロ検出限界</th>'
                      '<th style="padding:6px 10px;text-align:left">ハプログループ</th>'
                      '<th style="padding:6px 10px;text-align:right">PASSバリアント</th></tr>')
        for i, s in enumerate(_mtdna_summary):
            bg = '#f8f9fa' if i % 2 == 0 else 'white'
            # Highlight mtCN: red if <50 or >500 (abnormal range)
            try:
                mtcn_val = float(s['mtcn'])
                if mtcn_val < 50:
                    mtcn_style = 'color:#e74c3c;font-weight:bold'
                elif mtcn_val > 500:
                    mtcn_style = 'color:#e67e22;font-weight:bold'
                else:
                    mtcn_style = 'color:#27ae60;font-weight:bold'
            except (ValueError, TypeError):
                mtcn_style = 'color:#888'
            mtcn_table += (f'<tr style="background:{bg}">'
                           f'<td style="padding:5px 10px;font-weight:600">{s["short"]}</td>'
                           f'<td style="padding:5px 10px">{s["role"]}</td>'
                           f'<td style="padding:5px 10px;text-align:right">{s["cov"]}x</td>'
                           f'<td style="padding:5px 10px;text-align:right">{s["auto_cov"]}x</td>'
                           f'<td style="padding:5px 10px;text-align:right;{mtcn_style}">{s["mtcn"]}</td>'
                           f'<td style="padding:5px 10px;text-align:right">{s["completeness"]}</td>'
                           f'<td style="padding:5px 10px;text-align:right">{s["det_limit"]}</td>'
                           f'<td style="padding:5px 10px"><strong>{s["haplo"]}</strong></td>'
                           f'<td style="padding:5px 10px;text-align:right">{s["pass_vars"]}</td></tr>')
        mtcn_table += '</table>'
        html += f'            <tr><td colspan="{ncol_mtdna}" style="padding:8px 12px">{mtcn_table}</td></tr>\n'
    if has_mtdna_family:
        html += f'            <tr><td><strong>mtDNA ファミリーレポート</strong></td><td><a href="mtdna/mtdna_family_report.xlsx">Excel</a></td><td>-</td><td>トリオ統合: 母系遺伝、De Novo変異、ヘテロプラスミー比較</td></tr>\n'
    if mtdna_annotated or mtdna_haplogrep:
        # Build per-sample rows
        sample_mtdna = {}  # sample_short -> {annotated, haplogrep, stats, raw}
        for f in mtdna_annotated:
            sn = os.path.basename(f).replace('_mtdna_annotated.vcf.gz', '')
            parts = sn.split('_')
            short = parts[-3] if len(parts) >= 3 else sn
            if short not in sample_mtdna:
                sample_mtdna[short] = {'name': sn}
            sample_mtdna[short]['annotated'] = os.path.relpath(f, output_dir)
        for f in mtdna_haplogrep:
            sn = os.path.basename(f).replace('_haplogrep.txt', '')
            parts = sn.split('_')
            short = parts[-3] if len(parts) >= 3 else sn
            if short not in sample_mtdna:
                sample_mtdna[short] = {'name': sn}
            sample_mtdna[short]['haplogrep'] = os.path.relpath(f, output_dir)
        for f in mtdna_stats:
            sn = os.path.basename(f).replace('_mtdna_stats.txt', '')
            parts = sn.split('_')
            short = parts[-3] if len(parts) >= 3 else sn
            if short not in sample_mtdna:
                sample_mtdna[short] = {'name': sn}
            sample_mtdna[short]['stats'] = os.path.relpath(f, output_dir)
        # Also add raw VCFs
        for f in sorted(glob.glob(os.path.join(output_dir, 'mtdna/*_mtdna.vcf.gz'))):
            sn = os.path.basename(f).replace('_mtdna.vcf.gz', '')
            parts = sn.split('_')
            short = parts[-3] if len(parts) >= 3 else sn
            if short not in sample_mtdna:
                sample_mtdna[short] = {'name': sn}
            sample_mtdna[short]['raw'] = os.path.relpath(f, output_dir)
        for short in sorted(sample_mtdna.keys()):
            info = sample_mtdna[short]
            ann_link = f'<a href="{info["annotated"]}">VCF</a>' if 'annotated' in info else '-'
            haplo_link = f'<a href="{info["haplogrep"]}">TXT</a>' if 'haplogrep' in info else '-'
            stats_link = f'<a href="{info["stats"]}">Stats</a>' if 'stats' in info else ''
            extra = f' / {stats_link}' if stats_link else ''
            html += f'            <tr><td><strong>mtDNA ({short})</strong></td><td>{ann_link} / {haplo_link}{extra}</td><td>-</td><td>Mutect2 + gnomAD/MITOMAP + Haplogrep3</td></tr>\n'
    html += '        </tbody></table></div></div>\n'

    # Tier 3
    html += '        <div class="tier"><div class="tier-header"><span class="tier-badge" style="background:#3498db">Tier 3</span><span class="tier-title">さらに掘り下げ - 全データ</span></div>\n'
    if is_per_sample:
        # Per-sample: table with proband/father/mother columns
        html += '        <div class="tier-grid t2"><table class="dv-gatk-table"><thead>\n'
        html += '            <tr><th class="cat-col">カテゴリ</th>'
        for sn in sample_names:
            html += f'<th class="dv-col">{sn}</th>'
        html += '<th class="desc-col">説明</th></tr></thead><tbody>\n'
        # Exomiser section
        html += f'            <tr class="section-row"><td colspan="{len(sample_names) + 2}">Exomiser（表現型優先度）</td></tr>\n'
        # Exomiser HTML
        html += '            <tr><td><strong>Exomiser HTML</strong></td>'
        for sn in sample_names:
            exo = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*exomiser*.html'))
            if exo:
                rel = os.path.relpath(exo[0], output_dir)
                html += f'<td><a href="{rel}">HTML</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>表現型優先度スコアリング</td></tr>\n'
        # Exomiser Genes TSV
        html += '            <tr><td><strong>Exomiser Genes TSV</strong></td>'
        for sn in sample_names:
            tsv = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*genes.tsv'))
            if tsv:
                rel = os.path.relpath(tsv[0], output_dir)
                html += f'<td><a href="{rel}">TSV</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>遺伝子ランキング（タブ区切り）</td></tr>\n'
        # Exomiser Variants TSV
        html += '            <tr><td><strong>Exomiser Variants TSV</strong></td>'
        for sn in sample_names:
            tsv = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*variants.tsv'))
            if tsv:
                rel = os.path.relpath(tsv[0], output_dir)
                html += f'<td><a href="{rel}">TSV</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>ACMG/AMP分類バリアント一覧</td></tr>\n'
        # Exomiser JSON
        html += '            <tr><td><strong>Exomiser JSON</strong></td>'
        for sn in sample_names:
            jsn = glob.glob(os.path.join(output_dir, f'exomiser/{sn}*exomiser*.json'))
            if jsn:
                rel = os.path.relpath(jsn[0], output_dir)
                html += f'<td><a href="{rel}">JSON</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>プログラム解析用 全結果</td></tr>\n'
        # VEP section
        html += f'            <tr class="section-row"><td colspan="{len(sample_names) + 2}">VEPアノテーション</td></tr>\n'
        html += '            <tr><td><strong>VEP Summary HTML</strong></td>'
        for sn in sample_names:
            vep_path = f'annotation/vep/{sn}_vep.html'
            if os.path.exists(os.path.join(output_dir, vep_path)):
                html += f'<td><a href="{vep_path}">HTML</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>VEPアノテーション統計サマリー</td></tr>\n'
        # Full Excel section
        html += f'            <tr class="section-row"><td colspan="{len(sample_names) + 2}">全バリアント</td></tr>\n'
        html += '            <tr><td><strong>全バリアント Excel</strong></td>'
        for sn in sample_names:
            xlsx = f'excel/{sn}.xlsx'
            if os.path.exists(os.path.join(output_dir, xlsx)):
                sz = _size_str(xlsx)
                html += f'<td><a href="{xlsx}">Excel ({sz})</a></td>'
            else:
                html += '<td><span style="color:#ccc">-</span></td>'
        html += '<td>全バリアントの完全データ</td></tr>\n'
        html += '        </tbody></table></div>\n'
        # Additional cards (CNV, mtDNA, Franklin) still as grid
        html += '        <div class="tier-grid t3">\n'
    else:
        html += '        <div class="tier-grid t3">\n'
        if exo_dv_rel:
            html += _link_card(exo_dv_rel, 'Exomiser (DV)', '表現型優先度スコアリング HTML', 'tertiary')
        if exo_gatk_rel:
            html += _link_card(exo_gatk_rel, 'Exomiser (GATK)', '表現型優先度スコアリング HTML', 'tertiary')
        html += _link_card('annotation/vep/joint_dv_vep.html', 'VEP Summary (DV)', 'VEPアノテーション統計', 'tertiary')
        html += _link_card('annotation/vep/joint_gatk_vep.html', 'VEP Summary (GATK)', 'VEPアノテーション統計', 'tertiary')
        for xlsx, label in [('excel/joint_dv.xlsx', 'DV'), ('excel/joint_gatk.xlsx', 'GATK')]:
            sz = _size_str(xlsx)
            html += _link_card(xlsx, f'全バリアント Excel ({label})', '全バリアントの完全データ', 'tertiary', sz)
    for pdf in cnvkit_pdfs:
        # ファイル名の "_" 区切りが3要素未満でも落ちないように (トリオレイアウト等)
        _base = os.path.basename(pdf).split('-')[0]
        _parts = _base.split('_')
        sample = _parts[-3] if len(_parts) >= 3 else _base
        html += _link_card(os.path.relpath(pdf, output_dir), f'CNVkit 染色体図 ({sample})', '全染色体CNVダイアグラム', 'tertiary')
    # CNV Ensemble
    ensemble_vcfs = glob.glob(os.path.join(output_dir, 'cnv/ensemble/*.vcf.gz'))
    if ensemble_vcfs:
        html += _link_card('cnv/ensemble/', 'CNV Ensemble', 'マルチツール統合CNV (>=2 callers一致)', 'tertiary')
    # ClassifyCNV
    classifycnv_dirs = glob.glob(os.path.join(output_dir, 'cnv/classifycnv/*/ClassifyCNV_results.tsv'))
    if classifycnv_dirs:
        ccnv_rel = os.path.relpath(classifycnv_dirs[0], output_dir)
        html += _link_card(ccnv_rel, 'ClassifyCNV ACMG', 'CNV ACMG分類結果', 'tertiary')
    # mtDNA per-sample annotated VCFs
    for f in sorted(glob.glob(os.path.join(output_dir, 'mtdna/*_mtdna_annotated.vcf.gz'))):
        sn = os.path.basename(f).replace('_mtdna_annotated.vcf.gz', '')
        parts = sn.split('_')
        short = parts[-3] if len(parts) >= 3 else sn
        rel = os.path.relpath(f, output_dir)
        html += _link_card(rel, f'mtDNA Annotated VCF ({short})', 'gnomAD mtDNA + MITOMAP アノテーション付き', 'tertiary')
    # mtDNA haplogrep per-sample
    for f in sorted(glob.glob(os.path.join(output_dir, 'mtdna/*_haplogrep.txt'))):
        sn = os.path.basename(f).replace('_haplogrep.txt', '')
        parts = sn.split('_')
        short = parts[-3] if len(parts) >= 3 else sn
        rel = os.path.relpath(f, output_dir)
        html += _link_card(rel, f'Haplogrep3 ({short})', 'PhyloTree17 ハプログループ詳細', 'tertiary')
    # eKLIPse
    eklipse_csvs = glob.glob(os.path.join(output_dir, 'mtdna/deletions/*/*.csv'))
    if eklipse_csvs:
        html += _link_card('mtdna/deletions/', 'eKLIPse 欠失検出', 'mtDNA大規模欠失/重複 Circos図', 'tertiary')
    # mtDNA ACMG
    mtdna_acmg = glob.glob(os.path.join(output_dir, 'mtdna/*_acmg_classification.tsv'))
    if mtdna_acmg:
        acmg_rel = os.path.relpath(mtdna_acmg[0], output_dir)
        html += _link_card(acmg_rel, 'mtDNA ACMG/AMP', 'McCormick 2020 mtDNA分類', 'tertiary')
    # Stranger repeat annotation [v2.1]
    stranger_files = glob.glob(os.path.join(output_dir, 'repeat/stranger/*_stranger.tsv'))
    if stranger_files:
        rel = os.path.relpath(stranger_files[0], output_dir)
        html += _link_card(rel, 'Stranger リピート疾患アノテーション', 'ExpansionHunter結果の疾患紐付け (FMR1, HTT, DMPK等)', 'tertiary')
    # Mosdepth coverage QC [v2.1]
    mosdepth_files = glob.glob(os.path.join(output_dir, 'qc/mosdepth/*_coverage_qc.tsv'))
    if mosdepth_files:
        html += _link_card('qc/mosdepth/', 'Mosdepth カバレッジ品質', 'ターゲット領域のdepth統計・QC判定', 'tertiary')
    # ROH [v2.1]
    roh_files = glob.glob(os.path.join(output_dir, 'snv/roh/*_roh.txt'))
    if roh_files:
        rel = os.path.relpath(roh_files[0], output_dir)
        html += _link_card(rel, 'Runs of Homozygosity', 'bcftools roh - ホモ接合領域検出 (近親婚・AR疾患)', 'tertiary')
    # Franklin 外部リンク
    html += ('        <a href="https://franklin.genoox.com/clinical-db/home" target="_blank" '
             'class="file-card tertiary" style="border-left-color:#27ae60">'
             '<div class="card-title">Franklin (外部)</div>'
             '<div class="card-desc">バリアント解釈ハブ - ACMG自動分類。Excelの各行にFranklinリンクあり</div>'
             '<div class="card-meta"><span class="tag" style="background:#e8f8f5;color:#27ae60">外部サイト</span></div></a>\n')
    html += '        </div></div>\n'

    # ── VEP Annotation Reference Table ──────────────────────────────────────────
    # Define annotation sources and which output files include them
    vep_ann_table = [
        # (category, database, fields, clinical_significance, files_with_annotation)
        # files: integrated=統合レポート, full=全バリアントExcel, slivar=Slivar Excel,
        #        clinvar=ClinVar P/LP, high=HIGH Impact, alpha=AlphaMissense, revel=REVEL,
        #        cadd=CADD, acmg=ACMG SF, vus=VUS Watchlist
        ('コアVEP', 'Ensembl VEP 115', 'Consequence, IMPACT, HGVSc/p, EXON',
         '機能的影響の基本評価',
         ['integrated','full','slivar','clinvar','high','alpha','revel','cadd','acmg','vus']),
        ('遺伝子情報', 'Ensembl / HGNC', 'SYMBOL, CANONICAL, MANE_SELECT',
         '遺伝子同定・転写産物選択',
         ['integrated','full','slivar','clinvar','high','alpha','revel','cadd','acmg','vus']),
        ('病原性予測 (dbNSFP)', 'dbNSFP v5.3', 'REVEL, AlphaMissense, SIFT, PolyPhen, MutationTaster',
         'ミスセンス病原性統合評価',
         ['integrated','full','slivar','clinvar','alpha','revel','acmg','vus']),
        ('スプライシング', 'SpliceAI v1.3', 'SpliceAI DS_AG/AL/DG/DL',
         '深層学習スプライシング予測',
         ['full','slivar','clinvar','acmg','vus']),
        ('臨床分類 (ClinVar)', 'ClinVar (VEP plugin)', 'ClinVar_CLNSIG, CLNDN, CLNREVSTAT, ALLELEID',
         'P/LP/VUS/B/LB分類',
         ['integrated','full','slivar','clinvar','high','alpha','revel','cadd','acmg','vus']),
        ('疾患変異 (HGMD)', 'HGMD Pro', 'CLASS, PHEN',
         '既知疾患原因変異',
         ['full','slivar','clinvar','acmg','vus']),
        ('有害性スコア', 'CADD v1.7', 'CADD_phred',
         '統合有害性 (≥20=上位1%)',
         ['integrated','full','slivar','clinvar','cadd','acmg','vus']),
        ('集団頻度', 'gnomAD v4.1 / gnomADe / 1000G', 'gnomAD4.1_joint_AF, POPMAX_AF, MAX_AF, EAS_AF',
         '稀少変異同定',
         ['integrated','full','slivar','clinvar','high','alpha','revel','cadd','acmg','vus']),
        ('遺伝子制約', 'gnomAD', 'pLI, LOEUF, pRec',
         '機能喪失不耐性',
         ['integrated','full','slivar','clinvar','high','alpha','revel','cadd','acmg','vus']),
        ('疾患DB', 'OMIM / HPO / GenCC', 'OMIM_id, HPO_name, Disease_description',
         '遺伝子-疾患関連',
         ['integrated','full','slivar','clinvar','acmg','vus']),
        ('遺伝形式', 'OMIM (Disease_description)', 'OMIM_Inheritance (AD/AR/XL)',
         'OMIM既知遺伝形式',
         ['integrated']),
        ('トリオ解析', 'Slivar', 'Inheritance (De novo/AR/AD等), Trio GT',
         'トリオGTベース遺伝形式',
         ['integrated','slivar']),
        ('既知バリアント', 'dbSNP / COSMIC', 'Existing_variation (rs#)',
         'バリアントID',
         ['integrated','full','slivar','clinvar','high','acmg','vus']),
        ('外部リンク', 'Franklin / OMIM', 'Franklin URL, OMIM URL',
         'クリック可能リンク',
         ['integrated','clinvar','acmg','vus']),
    ]
    file_labels = {
        'integrated': '統合レポート',
        'full': '全バリアント',
        'slivar': 'Slivar',
        'clinvar': 'ClinVar',
        'high': 'HIGH',
        'alpha': 'AlphaMissense',
        'revel': 'REVEL',
        'cadd': 'CADD',
        'acmg': 'ACMG SF',
        'vus': 'VUS',
    }
    all_file_keys = ['integrated','full','slivar','clinvar','high','alpha','revel','cadd','acmg','vus']

    html += '        <div class="tier" style="margin-top:10px"><div class="tier-header"><span class="tier-badge" style="background:#16a085">Ref</span><span class="tier-title">VEPアノテーション情報一覧</span><span class="tier-desc" style="margin-left:8px">各出力ファイルのアノテーション内容</span></div>\n'
    html += '        <div style="overflow-x:auto"><table style="width:100%;border-collapse:separate;border-spacing:0;font-size:0.82em;border-radius:8px;overflow:hidden;box-shadow:0 2px 6px rgba(0,0,0,0.06)">\n'
    # Header row
    html += '        <tr><th style="background:#1a252f;color:white;padding:8px 10px;text-align:left;min-width:130px">カテゴリ</th>'
    html += '<th style="background:#1a252f;color:white;padding:8px 10px;text-align:left;min-width:140px">データベース</th>'
    html += '<th style="background:#1a252f;color:white;padding:8px 10px;text-align:left;min-width:200px">主なフィールド</th>'
    html += '<th style="background:#1a252f;color:white;padding:8px 10px;text-align:left;min-width:150px">臨床的意義</th>'
    for fk in all_file_keys:
        bg = '#154360' if fk == 'integrated' else '#1a252f'
        html += f'<th style="background:{bg};color:white;padding:8px 6px;text-align:center;font-size:0.8em;min-width:60px;white-space:nowrap">{file_labels[fk]}</th>'
    html += '</tr>\n'
    # Data rows
    for i, (cat, db, fields, sig, files) in enumerate(vep_ann_table):
        row_bg = '#f8f9fa' if i % 2 == 0 else 'white'
        html += f'        <tr style="background:{row_bg};border-bottom:1px solid #eee">'
        html += f'<td style="padding:6px 10px;font-weight:600;color:#2c3e50">{cat}</td>'
        html += f'<td style="padding:6px 10px;color:#555;font-size:0.95em">{db}</td>'
        html += f'<td style="padding:6px 10px;font-family:monospace;font-size:0.9em;color:#444">{fields}</td>'
        html += f'<td style="padding:6px 10px;color:#666">{sig}</td>'
        for fk in all_file_keys:
            if fk in files:
                html += '<td style="text-align:center;padding:4px"><span style="display:inline-block;width:18px;height:18px;border-radius:50%;background:#27ae60;color:white;font-size:0.75em;line-height:18px;text-align:center">&#10003;</span></td>'
            else:
                html += '<td style="text-align:center;padding:4px;color:#ddd">-</td>'
        html += '</tr>\n'
    html += '        </table></div>\n'
    html += '        <div style="margin-top:8px;font-size:0.78em;color:#888">VEP 115 (GRCh38) + dbNSFP v5.3 + ClinVar plugin + HGMD Pro + CADD v1.7 + SpliceAI v1.3 | CSQ 755フィールド | Excel: comprehensive mode (全カラム出力)</div>\n'
    html += '        </div>\n'

    # Tier 4
    html += '        <div class="tier"><div class="tier-header"><span class="tier-badge" style="background:#95a5a6">Tier 4</span><span class="tier-title">品質管理・技術情報</span></div>\n'
    html += '        <div class="tier-grid t4">\n'
    for rel, title, desc in [
        ('multiqc/pipeline_multiqc_report.html', 'MultiQC', 'QC統合ダッシュボード'),
        ('pipeline_info/report.html', 'Pipeline Report', '実行詳細'),
        ('pipeline_info/timeline.html', 'Timeline', '実行タイムライン'),
        ('phasing/joint_dv_phase_stats.tsv', 'Phasing Stats', 'WhatsHap統計'),
    ]:
        html += _link_card(rel, title, desc, 'qc')
    html += '        </div></div>\n'

    # Tier 5
    html += '        <div class="tier"><div class="tier-header"><span class="tier-badge" style="background:#bdc3c7">Tier 5</span><span class="tier-title">生データ（バイオインフォマティクス向け）</span></div>\n'
    html += '        <div class="raw-paths">\n'
    html += '            <div><span class="path-label">BAM:</span> alignment/*.bam</div>\n'
    html += '            <div><span class="path-label">gVCF (DV):</span> variant_calling/deepvariant/*.g.vcf.gz</div>\n'
    html += '            <div><span class="path-label">gVCF (GATK):</span> variant_calling/gatk/*.g.vcf.gz</div>\n'
    html += '            <div><span class="path-label">Joint VCF:</span> variant_calling/glnexus/ / variant_calling/gatk/</div>\n'
    html += '            <div><span class="path-label">Phased VCF:</span> phasing/joint_dv_phased.vcf.gz</div>\n'
    html += '            <div><span class="path-label">Mosaic VCF:</span> mosaic/*.vcf.gz</div>\n'
    html += '            <div><span class="path-label">mtDNA VCF:</span> mtdna/*.vcf.gz</div>\n'
    html += '            <div><span class="path-label">mtDNA ACMG:</span> mtdna/*_acmg_classification.tsv</div>\n'
    html += '            <div><span class="path-label">mtDNA Deletions:</span> mtdna/deletions/*/</div>\n'
    html += '            <div><span class="path-label">SV VCF:</span> sv/{manta,delly,smoove}/*.vcf.gz</div>\n'
    html += '            <div><span class="path-label">CNV Ensemble:</span> cnv/ensemble/*.vcf.gz</div>\n'
    html += '            <div><span class="path-label">ClassifyCNV:</span> cnv/classifycnv/*/ClassifyCNV_results.tsv</div>\n'
    html += '        </div></div>\n'

    # VEPアノテーション情報（折りたたみ）
    html += '''        <details>
            <summary>VEPアノテーション情報</summary>
            <table style="width:100%; font-size:0.85em; margin:12px 0;">
                <tr><th>カテゴリ</th><th>データベース</th><th>主なフィールド</th><th>臨床的意義</th></tr>
                <tr><td>コアVEP</td><td>Ensembl VEP 115</td><td>Consequence, IMPACT, HGVSc/p</td><td>機能的影響の基本評価</td></tr>
                <tr><td>病原性予測</td><td>dbNSFP v5.3</td><td>REVEL, AlphaMissense, MetaRNN等</td><td>ミスセンス病原性統合評価</td></tr>
                <tr><td>スプライシング</td><td>SpliceAI</td><td>DS_AG/AL/DG/DL</td><td>深層学習スプライシング予測</td></tr>
                <tr><td>臨床分類</td><td>ClinVar</td><td>CLNSIG, CLNDN</td><td>P/LP/VUS/B/LB分類</td></tr>
                <tr><td>疾患変異</td><td>HGMD Pro</td><td>CLASS, PHEN</td><td>既知疾患原因変異</td></tr>
                <tr><td>有害性スコア</td><td>CADD v1.7</td><td>CADD_phred</td><td>統合有害性 (≥20=上位1%)</td></tr>
                <tr><td>集団頻度</td><td>gnomAD4.1, ToMMo等</td><td>AF, EAS_AF</td><td>稀少変異同定</td></tr>
                <tr><td>遺伝子制約</td><td>gnomAD</td><td>pLI, LOEUF</td><td>機能喪失不耐性</td></tr>
                <tr><td>疾患DB</td><td>OMIM, HPO, GenCC</td><td>OMIM_id, HPO_name</td><td>遺伝子-疾患関連</td></tr>
            </table>
            <div style="font-size:0.85em; color:#555; margin-top:8px;">
                <strong>Excelカラムモード:</strong> Minimal (~50), Standard (~100), Comprehensive (~250+)<br>
                GUIまたは <code>--mode</code> オプションで切り替え可能
            </div>
        </details>

        <details>
            <summary>Excel再生成コマンド</summary>
            <p style="font-size:0.85em; color:#555;">既存のVCFからカラム設定を変えてExcelを再生成できます:</p>
            <pre style="background:#f8f9fa; padding:12px; border-radius:6px; font-size:0.82em; overflow-x:auto;">
# 全カラム出力
python3 ~/NGS/scripts/vcf_to_excel_pysam.py \\
    annotation/vep/joint_dv_vep.vcf.gz output.xlsx --mode comprehensive

# 最小限カラム
python3 ~/NGS/scripts/vcf_to_excel_pysam.py \\
    annotation/vep/joint_dv_vep.vcf.gz output.xlsx --mode minimal

# Slivar結果
python3 ~/NGS/scripts/slivar_to_excel_pysam.py \\
    excel/joint_dv_slivar_denovo.vcf.gz output.xlsx --mode comprehensive

# カスタムカラムファイル
python3 ~/NGS/scripts/vcf_to_excel_pysam.py \\
    annotation/vep/joint_dv_vep.vcf.gz output.xlsx --columns-file my_columns.txt</pre>
        </details>
\n'''

    html += f'''    </div>
    <div class="footer">NGS Pipeline v6 | WGS Trio Analysis | {family_id} | {timestamp}</div>
</body></html>'''

    with open(index_path, 'w', encoding='utf-8') as f:
        f.write(html)
    print(f"Index saved: {index_path}")


def generate_readme_html(output_dir, readme_path):
    """Generate README usage guide HTML at the output_dir root."""
    ped_files = glob.glob(os.path.join(output_dir, '*.ped'))
    ped_members = read_ped(ped_files[0]) if ped_files else []
    family_id = ped_members[0]['family'] if ped_members else 'Unknown'

    # --- Build analysis status table ---
    analysis_checks = [
        ('QC', 'FastQC', 'FastQC', 'qc/fastqc'),
        ('QC', 'アダプタートリミング', 'fastp', 'qc/fastp'),
        ('QC', 'MultiQC統合レポート', 'MultiQC', 'multiqc'),
        ('アライメント', 'リードマッピング・BQSR', 'BWA-MEM2 / GATK', 'alignment'),
        ('バリアントコール', 'SNV/Indel (DeepVariant)', 'DeepVariant', 'variant_calling/deepvariant'),
        ('バリアントコール', 'SNV/Indel (GATK)', 'GATK HaplotypeCaller', 'variant_calling/gatk'),
        ('バリアントコール', 'Joint Genotyping (DV)', 'GLnexus', 'variant_calling/glnexus'),
        ('フィルタリング', '品質フィルター', 'bcftools', 'filtering/quality'),
        ('フィルタリング', 'AFフィルター', 'bcftools', 'filtering/af'),
        ('アノテーション', 'VEPアノテーション', 'Ensembl VEP 115', 'annotation/vep'),
        ('遺伝形式', 'トリオ解析 (Slivar)', 'Slivar', 'inheritance/slivar'),
        ('フェージング', 'ハプロタイプフェージング', 'WhatsHap', 'phasing'),
        ('優先順位付け', 'Exomiser', 'Exomiser 14.0', 'exomiser'),
        ('構造変異', 'SV検出 (Manta)', 'Manta', 'sv/manta'),
        ('構造変異', 'SV検出 (Delly)', 'Delly', 'sv/delly'),
        ('構造変異', 'SV検出 (Smoove)', 'Smoove', 'sv/smoove'),
        ('構造変異', 'SV統合', 'SURVIVOR', 'sv/survivor'),
        ('構造変異', 'SV/CNVアノテーション', 'AnnotSV', 'sv/annotsv'),
        ('CNV', 'コピー数変異解析', 'CNVkit', 'cnv/cnvkit'),
        ('CNV', 'GATK gCNV', 'GATK gCNV', 'cnv/gatk_gcnv'),
        ('CNV', 'CNV解析 (Excavator2)', 'Excavator2', 'cnv/excavator2'),
        ('CNV', 'CNV Ensemble統合', 'CNV Ensemble', 'cnv/ensemble'),
        ('CNV', 'CNV ACMG分類', 'ClassifyCNV', 'cnv/classifycnv'),
        ('リピート', 'リピート伸長解析', 'ExpansionHunter', 'repeat/expansion_hunter'),
        ('リピート', 'リピート疾患アノテーション', 'Stranger', 'repeat/stranger'),
        ('QC', 'カバレッジ深度統計', 'Mosdepth', 'qc/mosdepth'),
        ('SNV', 'Runs of Homozygosity', 'bcftools roh', 'snv/roh'),
        ('mtDNA', 'ミトコンドリアDNA変異', 'Mutect2 + Shifted Ref', 'mtdna'),
        ('mtDNA', 'mtDNA ACMG/AMP分類', 'McCormick 2020', 'mtdna'),
        ('mtDNA', 'mtDNA大規模欠失', 'eKLIPse v2.1', 'mtdna/deletions'),
        ('家族QC', 'Kinship検証', 'PLINK', 'kinship'),
        ('臨床フィルター', 'ClinVar P/LP抽出', 'VEP/カスタム', 'clinvar'),
        ('臨床フィルター', 'HGMD DM / 高インパクト', 'VEP/カスタム', 'high_damage'),
        ('臨床フィルター', 'ACMG 二次的所見', 'カスタム', 'acmg_sf'),
        ('臨床フィルター', 'VUS Watchlist', 'カスタム', 'vus_watchlist'),
        ('統合レポート', 'SV/CNV統合レポート', 'カスタム', 'sv_cnv_integrated'),
        ('統合レポート', '統合臨床レポート', 'カスタム', 'integrated_report'),
        ('Mobile Elements', 'モバイルエレメント解析', 'MEGAnE', 'megane'),
        ('モザイク', 'モザイクバリアント検出', 'GATK Mutect2', 'mosaic'),
    ]

    status_rows_html = ''
    done_count = 0
    total_count = len(analysis_checks)
    prev_cat = ''
    for cat, name, tool, check_path in analysis_checks:
        full_path = os.path.join(output_dir, check_path)
        has_results = os.path.isdir(full_path) and bool(os.listdir(full_path))
        if has_results:
            status_icon = '&#x2705;'
            status_text = '実施済み'
            status_style = 'color:#27ae60; font-weight:bold;'
            done_count += 1
        else:
            status_icon = '&#x274C;'
            status_text = '未実施'
            status_style = 'color:#e74c3c;'
        cat_display = f'<strong>{cat}</strong>' if cat != prev_cat else ''
        prev_cat = cat
        status_rows_html += f'            <tr><td>{cat_display}</td><td>{name}</td><td><code>{tool}</code></td><td style="{status_style}">{status_icon} {status_text}</td></tr>\n'

    # --- Build mtDNA section HTML ---
    mtdna_stats_files = sorted(glob.glob(os.path.join(output_dir, 'mtdna', '*_mtdna_stats.txt')))
    if mtdna_stats_files:
        mtdna_rows_html = ''
        haplo_rows_html = ''
        haplo_warning = ''
        for sf in mtdna_stats_files:
            sample_name = os.path.basename(sf).replace('_mtdna_stats.txt', '')
            stats = {}
            try:
                with open(sf) as fh:
                    for line in fh:
                        if ':' in line:
                            key, val = line.strip().split(':', 1)
                            stats[key.strip()] = val.strip()
            except Exception:
                pass
            coverage = stats.get('Mean mtDNA coverage', '?')
            copy_num = stats.get('mtDNA copy number', '?')
            det_limit = stats.get('Heteroplasmy detection limit', '?')
            completeness = stats.get('Genome completeness (>=10x)', '?')
            haplo = stats.get('Haplogroup', '?')
            haplo_q = stats.get('Haplogroup quality', '?')
            pass_vars = stats.get('PASS variants', '?')
            total_vars = stats.get('Total variants', '?')
            role = ''
            for m in ped_members:
                if m['individual'] == sample_name:
                    if m['father'] != '0' and m['mother'] != '0':
                        role = 'プロバンド'
                    elif m['sex'] == 'Male':
                        role = '父'
                    elif m['sex'] == 'Female':
                        role = '母'
                    break
            parts = sample_name.split('_')
            short = parts[-3] if len(parts) >= 3 else sample_name
            mtdna_rows_html += f'            <tr><td>{short} ({role})</td><td>{coverage}x</td><td>{completeness}</td><td>{copy_num}</td><td>{det_limit}</td><td>{pass_vars} / {total_vars}</td></tr>\n'
            haplo_rows_html += f'            <tr><td>{short} ({role})</td><td><strong>{haplo}</strong></td><td>{haplo_q}</td></tr>\n'
        # Check maternal inheritance consistency
        proband_haplo = mother_haplo = None
        for sf in mtdna_stats_files:
            sn = os.path.basename(sf).replace('_mtdna_stats.txt', '')
            h = '?'
            try:
                with open(sf) as fh:
                    for line in fh:
                        if line.startswith('Haplogroup:'):
                            h = line.strip().split(':')[1].strip()
            except Exception:
                pass
            for m in ped_members:
                if m['individual'] == sn:
                    if m['father'] != '0' and m['mother'] != '0':
                        proband_haplo = h
                    elif m['sex'] == 'Female' and m['father'] == '0':
                        mother_haplo = h
        if proband_haplo and mother_haplo and proband_haplo != '?' and mother_haplo != '?':
            if proband_haplo != mother_haplo:
                haplo_warning = f'''<div class="info-box orange" style="border-left-color:#e74c3c;"><strong>&#x26A0; QC警告: mtDNAハプログループ不一致</strong><br>
                    プロバンド ({proband_haplo}) と母親 ({mother_haplo}) のハプログループが一致しません。
                    mtDNAは母系遺伝のため、通常は一致するはずです。<strong>サンプルスワップまたはPEDファイルの確認が必要です。</strong></div>'''
            else:
                haplo_warning = f'<div class="info-box green"><strong>&#x2705; mtDNA母系遺伝確認:</strong> プロバンドと母親のハプログループが一致 ({proband_haplo})</div>'
        mtdna_body = f'''<p>GATK Mutect2 ミトコンドリアモード + Haplogrep3 ハプログループ分類 + gnomAD/MITOMAP アノテーションを実施しました。</p>
            <h3>ハプログループ分類 (Haplogrep3 / PhyloTree 17)</h3>
            <table>
                <tr><th>サンプル</th><th>ハプログループ</th><th>品質スコア</th></tr>
{haplo_rows_html}            </table>
            {haplo_warning}
            <h3>サンプル別QC指標</h3>
            <table>
                <tr><th>サンプル</th><th>平均カバレッジ</th><th>完全性(&#x2265;10x)</th><th>コピー数</th><th>検出限界</th><th>バリアント数</th></tr>
{mtdna_rows_html}            </table>
            <h3>アノテーションデータベース</h3>
            <table>
                <tr><th>データベース</th><th>内容</th><th>用途</th></tr>
                <tr><td><strong>gnomAD mtDNA v3.1</strong></td><td>56,434サンプルの集団頻度</td><td>一般的多型の除外</td></tr>
                <tr><td><strong>MITOMAP</strong></td><td>既知の疾患関連mtDNA変異</td><td>病原性バリアント同定</td></tr>
                <tr><td><strong>MitoTIP</strong></td><td>tRNA変異の病原性予測</td><td>tRNA領域の評価</td></tr>
                <tr><td><strong>PON-mt-tRNA</strong></td><td>tRNA変異のML病原性分類</td><td>tRNA領域の評価</td></tr>
                <tr><td><strong>Haplogrep3</strong></td><td>PhyloTree 17ベースのハプログループ</td><td>母系系統・QC検証</td></tr>
            </table>
            <div class="info-box blue"><strong>ヘテロプラスミー:</strong> VCFの AF (Allele Fraction) で確認。AF &lt; 0.95 はヘテロプラスミーを示唆。
                gnomADの AC_hom/AC_het でホモプラスミー/ヘテロプラスミーの集団頻度を確認できます。</div>'''
        # Build dynamic file links for mtDNA results
        mtdna_file_links = '<h3>結果ファイル</h3>\n<table>\n<tr><th>サンプル</th><th>アノテーション付きVCF</th><th>Haplogrep3</th><th>Stats</th></tr>\n'
        for sf in mtdna_stats_files:
            sn = os.path.basename(sf).replace('_mtdna_stats.txt', '')
            parts = sn.split('_')
            short = parts[-3] if len(parts) >= 3 else sn
            role = ''
            for m in ped_members:
                if m['individual'] == sn:
                    if m['father'] != '0' and m['mother'] != '0':
                        role = 'プロバンド'
                    elif m['sex'] == 'Male':
                        role = '父'
                    elif m['sex'] == 'Female':
                        role = '母'
                    break
            ann_vcf = f'mtdna/{sn}_mtdna_annotated.vcf.gz'
            haplo_f = f'mtdna/{sn}_haplogrep.txt'
            stats_f = f'mtdna/{sn}_mtdna_stats.txt'
            ann_exists = os.path.isfile(os.path.join(output_dir, ann_vcf))
            haplo_exists = os.path.isfile(os.path.join(output_dir, haplo_f))
            stats_exists = os.path.isfile(os.path.join(output_dir, stats_f))
            ann_link = f'<a href="{ann_vcf}" style="color:#2980b9">VCF (gnomAD+MITOMAP)</a>' if ann_exists else '-'
            haplo_link = f'<a href="{haplo_f}" style="color:#2980b9">Haplogrep TXT</a>' if haplo_exists else '-'
            stats_link = f'<a href="{stats_f}" style="color:#2980b9">Stats TXT</a>' if stats_exists else '-'
            mtdna_file_links += f'<tr><td>{short} ({role})</td><td>{ann_link}</td><td>{haplo_link}</td><td>{stats_link}</td></tr>\n'
        mtdna_file_links += '</table>'
        mtdna_body += mtdna_file_links
    else:
        mtdna_body = '<p>mtDNA解析は実施されていません。</p>'

    # --- Build Kinship section HTML ---
    kinship_files = glob.glob(os.path.join(output_dir, 'kinship', '*.genome'))
    if kinship_files:
        kinship_rows_html = ''
        try:
            with open(kinship_files[0]) as fh:
                for line in fh:
                    line = line.strip()
                    if not line or 'FID1' in line:
                        continue
                    parts = line.split()
                    if len(parts) >= 10:
                        iid1, iid2 = parts[1], parts[3]
                        pi_hat = float(parts[9])
                        p1 = iid1.split('_')
                        p2 = iid2.split('_')
                        s1 = p1[-3] if len(p1) >= 3 else iid1
                        s2 = p2[-3] if len(p2) >= 3 else iid2
                        role1 = role2 = ''
                        for m in ped_members:
                            if m['individual'] == iid1:
                                role1 = 'プロバンド' if m['father'] != '0' and m['mother'] != '0' else ('父' if m['sex'] == 'Male' else ('母' if m['sex'] == 'Female' else ''))
                            if m['individual'] == iid2:
                                role2 = 'プロバンド' if m['father'] != '0' and m['mother'] != '0' else ('父' if m['sex'] == 'Male' else ('母' if m['sex'] == 'Female' else ''))
                        if pi_hat >= 0.9:
                            rel, rel_style = '同一人物', 'color:#e74c3c; font-weight:bold;'
                        elif pi_hat >= 0.35:
                            rel, rel_style = '親子関係 &#x2705;', 'color:#27ae60; font-weight:bold;'
                        elif pi_hat >= 0.17:
                            rel, rel_style = '2度近親', 'color:#2980b9;'
                        elif pi_hat >= 0.05:
                            rel, rel_style = '遠縁', 'color:#8e44ad;'
                        else:
                            rel, rel_style = '非血縁 &#x2705;', 'color:#27ae60;'
                        expected = '?'
                        is_pc = False
                        for m in ped_members:
                            if m['individual'] == iid1 and (m['father'] == iid2 or m['mother'] == iid2):
                                expected, is_pc = '親子', True
                                break
                            if m['individual'] == iid2 and (m['father'] == iid1 or m['mother'] == iid1):
                                expected, is_pc = '親子', True
                                break
                        if not is_pc:
                            parent_ids = [m['individual'] for m in ped_members if m['father'] == '0' and m['mother'] == '0']
                            if iid1 in parent_ids and iid2 in parent_ids:
                                expected = '非血縁 (両親)'
                        kinship_rows_html += f'            <tr><td>{s1} ({role1})</td><td>{s2} ({role2})</td><td><strong>{pi_hat:.4f}</strong></td><td>{expected}</td><td style="{rel_style}">{rel}</td></tr>\n'
        except Exception:
            kinship_rows_html = '            <tr><td colspan="5">kinshipファイルの読み取りエラー</td></tr>\n'
        kinship_body = f'''<p>PLINK IBD解析によりサンプル間の血縁関係を検証しました。PEDファイルで定義された家族構成と一致するか確認します。</p>
            <table>
                <tr><th>サンプル1</th><th>サンプル2</th><th>PI_HAT</th><th>期待</th><th>判定</th></tr>
{kinship_rows_html}            </table>
            <div class="info-box blue"><strong>PI_HAT値の解釈:</strong><br>
                <code>~1.0</code> = 同一人物 / <code>~0.5</code> = 親子 or 同胞 / <code>~0.25</code> = 祖父母-孫 / <code>~0</code> = 非血縁<br>
                トリオ解析ではプロバンド-各親 &asymp; 0.5、父-母 &asymp; 0 が期待されます。</div>'''
    else:
        kinship_body = '<p>Kinship解析は実施されていません。</p>'

    # Static usage guide with dynamic family info
    html = f'''<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>使い方ガイド - WGS Trio Analysis ({family_id})</title>
    <style>
        * {{ box-sizing: border-box; margin: 0; padding: 0; }}
        body {{ font-family: 'Segoe UI', 'Hiragino Sans', sans-serif; background: #f0f2f5; color: #333; line-height: 1.7; }}
        .header {{ background: linear-gradient(135deg, #1a252f, #2c3e50, #3498db); color: white; padding: 30px 40px 20px; }}
        .header h1 {{ font-size: 1.7em; margin-bottom: 4px; }}
        .header .meta {{ opacity: 0.7; font-size: 0.85em; }}
        .nav-links {{ background: #2c3e50; padding: 8px 40px; display: flex; gap: 20px; }}
        .nav-links a {{ color: rgba(255,255,255,0.8); text-decoration: none; font-size: 0.85em; padding: 4px 0; border-bottom: 2px solid transparent; transition: all 0.2s; }}
        .nav-links a:hover {{ color: white; border-bottom-color: #3498db; }}
        .nav-links a.active {{ color: white; border-bottom-color: #3498db; }}
        .container {{ max-width: 900px; margin: 0 auto; padding: 30px 40px; }}
        .toc {{ background: white; border-radius: 10px; padding: 20px 28px; margin-bottom: 30px; box-shadow: 0 2px 6px rgba(0,0,0,0.06); }}
        .toc h2 {{ font-size: 1.05em; color: #2c3e50; margin-bottom: 12px; }}
        .toc ol {{ padding-left: 22px; }}
        .toc a {{ color: #2980b9; text-decoration: none; font-size: 0.9em; }}
        section {{ background: white; border-radius: 10px; padding: 24px 28px; margin-bottom: 20px; box-shadow: 0 2px 6px rgba(0,0,0,0.06); }}
        h2 {{ font-size: 1.15em; color: #2c3e50; margin-bottom: 14px; padding-bottom: 8px; border-bottom: 2px solid #eee; }}
        h3 {{ font-size: 1.0em; color: #34495e; margin: 16px 0 8px; }}
        p {{ margin-bottom: 10px; font-size: 0.92em; }}
        .step-box {{ display: flex; gap: 14px; padding: 14px 16px; background: #f8f9fa; border-radius: 8px; margin: 10px 0; border-left: 4px solid #3498db; }}
        .step-box.primary {{ border-left-color: #e74c3c; background: #fef5f5; }}
        .step-box.secondary {{ border-left-color: #e67e22; background: #fef9f0; }}
        .step-box .step-num {{ flex: 0 0 36px; height: 36px; border-radius: 50%; background: #3498db; color: white; display: flex; align-items: center; justify-content: center; font-weight: bold; }}
        .step-box.primary .step-num {{ background: #e74c3c; }}
        .step-box.secondary .step-num {{ background: #e67e22; }}
        .step-box .step-content {{ flex: 1; }}
        .step-box .step-title {{ font-weight: 600; font-size: 0.95em; margin-bottom: 4px; }}
        .step-box .step-desc {{ font-size: 0.85em; color: #666; }}
        .info-box {{ padding: 12px 16px; border-radius: 8px; margin: 12px 0; font-size: 0.88em; }}
        .info-box.blue {{ background: #eaf2f8; border-left: 4px solid #3498db; }}
        .info-box.green {{ background: #e8f8f5; border-left: 4px solid #27ae60; }}
        .info-box.orange {{ background: #fef9e7; border-left: 4px solid #e67e22; }}
        table {{ width: 100%; border-collapse: collapse; font-size: 0.88em; margin: 10px 0; }}
        th {{ background: #f0f4f8; padding: 8px 12px; text-align: left; font-weight: 600; }}
        td {{ padding: 7px 12px; border-bottom: 1px solid #eee; }}
        code {{ background: #f0f0f0; padding: 1px 6px; border-radius: 3px; font-size: 0.88em; font-family: monospace; }}
        .footer {{ text-align: center; padding: 25px; color: #999; font-size: 0.82em; }}
    </style>
</head>
<body>
    <div class="header"><h1>使い方ガイド</h1><div class="meta">WGS Trio Analysis - {family_id}</div></div>
    <div class="nav-links">
        <a href="index.html">Index</a>
        <a href="integrated_report/clinical_dashboard.html">臨床ダッシュボード</a>
        <a href="#" class="active">使い方ガイド</a>
    </div>
    <div class="container">
        <div class="toc"><h2>目次</h2><ol>
            <li><a href="#workflow">推奨ワークフロー</a></li>
            <li><a href="#dv-gatk">DeepVariant vs GATK</a></li>
            <li><a href="#sheets">Excelシートの見方</a></li>
            <li><a href="#formats">ファイル形式</a></li>
            <li><a href="#glossary">用語集</a></li>
            <li><a href="#vep-annotation">VEPアノテーション詳細</a></li>
            <li><a href="#excel-columns">Excelカラムモード</a></li>
            <li><a href="#analysis-status">解析実施ステータス</a></li>
            <li><a href="#mtdna">ミトコンドリアDNA解析</a></li>
            <li><a href="#kinship">家族QC (Kinship)</a></li>
        </ol></div>

        <section id="workflow"><h2>1. 推奨ワークフロー</h2>
            <div class="step-box primary"><div class="step-num">1</div><div class="step-content"><div class="step-title">臨床ダッシュボード で全体像を把握</div><div class="step-desc"><a href="integrated_report/clinical_dashboard.html" style="color:#2980b9">clinical_dashboard.html</a> をブラウザで開く。家族構成 → Kinship → バリアント数 → Exomiser上位候補 → SV/CNV de novo</div></div></div>
            <div class="step-box primary"><div class="step-num">2</div><div class="step-content"><div class="step-title">統合臨床レポート (Excel)</div><div class="step-desc"><a href="integrated_report/integrated_clinical_report.xlsx" style="color:#2980b9">integrated_clinical_report.xlsx</a> Overviewシート → ClinVar_PLPシート → Exomiserシート</div></div></div>
            <div class="step-box primary"><div class="step-num">3</div><div class="step-content"><div class="step-title">SV/CNV/Repeat 統合レポート</div><div class="step-desc"><a href="sv_cnv_integrated/unified_pathogenic_report.xlsx" style="color:#2980b9">unified_pathogenic_report.xlsx</a> SV_Priority → CNV_Priority → Repeat_Expansion → mtDNA</div></div></div>
            <div class="info-box blue"><strong>ここまでがTier 1（最初に見るファイル）。</strong>多くの場合これで主要所見は把握できます。</div>
            <div class="step-box secondary"><div class="step-num">4</div><div class="step-content"><div class="step-title">病的バリアント詳細</div><div class="step-desc">ClinVar P/LP, HIGH Impact, HGMD DM の各Excelで詳細データを確認</div></div></div>
            <div class="step-box secondary"><div class="step-num">5</div><div class="step-content"><div class="step-title">遺伝形式で絞り込み</div><div class="step-desc">De novo（最重要）, Recessive, Compound Het の各Excelを確認</div></div></div>
            <div class="step-box"><div class="step-num">6</div><div class="step-content"><div class="step-title">全データ・QC（必要に応じて）</div><div class="step-desc">Exomiser HTML, 全バリアントExcel, MultiQC</div></div></div>
        </section>

        <section id="dv-gatk"><h2>2. DeepVariant vs GATK</h2>
            <table><tr><th>項目</th><th>DeepVariant</th><th>GATK</th></tr>
            <tr><td>手法</td><td>深層学習（CNN）</td><td>統計モデル（HMM）</td></tr>
            <tr><td>SNP精度</td><td style="color:#27ae60"><strong>高精度</strong></td><td>高精度</td></tr>
            <tr><td>臨床実績</td><td>増加中</td><td style="color:#27ae60"><strong>豊富</strong></td></tr></table>
            <div class="info-box green"><strong>推奨:</strong> まずDV結果を確認 → 両方で検出 = 高信頼 → 一方のみ = 要検証</div>
            <div class="info-box orange"><strong>ファイル名:</strong> <code>joint_dv_*</code> = DeepVariant / <code>joint_gatk_*</code> = GATK</div>
        </section>

        <section id="sheets"><h2>3. Excelシートの見方</h2>
            <h3>統合臨床レポート</h3>
            <table><tr><th>シート</th><th>内容</th></tr>
            <tr><td>Overview</td><td>解析サマリー・バリアント数</td></tr>
            <tr><td>ClinVar_PLP</td><td>ClinVar P/LP 一覧</td></tr>
            <tr><td>Exomiser</td><td>Exomiser上位遺伝子</td></tr></table>
            <h3>SV/CNV統合レポート</h3>
            <table><tr><th>シート</th><th>内容</th></tr>
            <tr><td>SV_Priority</td><td>de novo + 疾患遺伝子overlap SV</td></tr>
            <tr><td>CNV_Priority</td><td>de novo / 症候群領域 CNV</td></tr>
            <tr><td>Repeat_Expansion</td><td>リピート伸長トリオ比較</td></tr>
            <tr><td>Mosaic</td><td>モザイクバリアント候補</td></tr>
            <tr><td>mtDNA</td><td>ミトコンドリアDNA変異</td></tr></table>
            <h3>共通カラム</h3>
            <table><tr><th>カラム</th><th>説明</th></tr>
            <tr><td>Gene</td><td>遺伝子シンボル</td></tr>
            <tr><td>Consequence</td><td>機能的影響 (missense, frameshift等)</td></tr>
            <tr><td>ClinVar</td><td>ClinVar分類</td></tr>
            <tr><td>gnomAD_AF</td><td>集団頻度 (&lt;0.01 = 稀)</td></tr>
            <tr><td>GT</td><td>遺伝型 (0/1=ヘテロ, 1/1=ホモ)</td></tr></table>
        </section>

        <section id="formats"><h2>4. ファイル形式</h2>
            <table><tr><th>拡張子</th><th>開き方</th><th>用途</th></tr>
            <tr><td><code>.html</code></td><td>ブラウザ</td><td>レポート閲覧</td></tr>
            <tr><td><code>.xlsx</code></td><td>Excel / LibreOffice</td><td>バリアントフィルタリング</td></tr>
            <tr><td><code>.vcf.gz</code></td><td>bcftools / IGV</td><td>バリアントデータ</td></tr>
            <tr><td><code>.bam</code></td><td>IGV</td><td>リード目視確認</td></tr>
            <tr><td><code>.pdf</code></td><td>PDFビューア</td><td>CNVkit染色体図</td></tr></table>
        </section>

        <section id="glossary"><h2>5. 用語集</h2>
            <table><tr><th>用語</th><th>説明</th></tr>
            <tr><td>P/LP</td><td>Pathogenic / Likely Pathogenic</td></tr>
            <tr><td>VUS</td><td>意義不明バリアント</td></tr>
            <tr><td>De novo</td><td>新生突然変異（プロバンドのみ、両親に無い）</td></tr>
            <tr><td>Compound het</td><td>複合ヘテロ（同一遺伝子に2変異、各親から1つ）</td></tr>
            <tr><td>SV</td><td>構造変異（50bp以上のゲノム再編成）</td></tr>
            <tr><td>CNV</td><td>コピー数変異</td></tr>
            <tr><td>pLI</td><td>機能喪失不耐性スコア（>0.9=重要遺伝子）</td></tr>
            <tr><td>gnomAD AF</td><td>集団アレル頻度（低頻度ほど病的の可能性）</td></tr></table>
        </section>

        <section id="vep-annotation"><h2>6. VEPアノテーション詳細</h2>
            <p>本パイプラインでは Ensembl VEP 115 をベースに、複数のプラグイン/カスタムアノテーションを使用しています。</p>
            <h3>使用データベース一覧</h3>
            <table>
                <tr><th>カテゴリ</th><th>データベース</th><th>主なフィールド</th><th>臨床的意義</th></tr>
                <tr><td>コアVEP</td><td>Ensembl VEP 115</td><td>Consequence, IMPACT, HGVSc/p, SIFT, PolyPhen</td><td>変異の機能的影響の基本評価</td></tr>
                <tr><td>病原性予測</td><td>dbNSFP v5.3</td><td>REVEL, AlphaMissense, MetaRNN, BayesDel等</td><td>ミスセンス病原性の統合評価</td></tr>
                <tr><td>スプライシング</td><td>SpliceAI (Illumina)</td><td>DS_AG/AL/DG/DL, DP_AG/AL/DG/DL</td><td>深層学習スプライシング予測</td></tr>
                <tr><td>臨床分類</td><td>ClinVar (NCBI)</td><td>CLNSIG, CLNDN, CLNREVSTAT</td><td>臨床的変異分類 (P/LP/VUS/B/LB)</td></tr>
                <tr><td>疾患変異</td><td>HGMD Pro</td><td>CLASS, GENE, PHEN</td><td>既知の疾患原因変異</td></tr>
                <tr><td>有害性スコア</td><td>CADD v1.7</td><td>CADD_phred, CADD_raw</td><td>63アノテーション統合の有害性スコア</td></tr>
                <tr><td>集団頻度</td><td>gnomAD4.1, AllofUs, ToMMo等</td><td>AF, EAS_AF, POPMAX_AF</td><td>稀少変異の同定</td></tr>
                <tr><td>遺伝子制約</td><td>gnomAD pLI/LOEUF, RVIS</td><td>gnomAD_pLI, LOEUF</td><td>機能喪失不耐性の評価</td></tr>
                <tr><td>疾患DB</td><td>OMIM, HPO, GenCC, Orphanet</td><td>OMIM_id, HPO_name</td><td>遺伝子-疾患関連</td></tr>
            </table>
            <h3>臨床閾値ガイド</h3>
            <table>
                <tr><th>スコア</th><th>閾値</th><th>意味</th></tr>
                <tr><td>REVEL</td><td>&ge; 0.5</td><td>病原性の可能性が高い</td></tr>
                <tr><td>AlphaMissense</td><td>&ge; 0.9</td><td>病原性 (Likely pathogenic)</td></tr>
                <tr><td>CADD_phred</td><td>&ge; 20</td><td>上位1%有害バリアント</td></tr>
                <tr><td>SpliceAI</td><td>&ge; 0.5</td><td>スプライシング異常の可能性</td></tr>
                <tr><td>gnomAD_pLI</td><td>&ge; 0.9</td><td>機能喪失に不耐性の遺伝子</td></tr>
                <tr><td>gnomAD AF</td><td>&le; 0.01</td><td>稀少バリアント (1%未満)</td></tr>
            </table>
            <div class="info-box blue"><strong>dbNSFPフィールド数:</strong>
                MINIMAL: 20+ fields / STANDARD: 130+ fields / COMPREHENSIVE: 650+ fields<br>
                GUIの「VEPアノテーションプリセット」で切り替え可能です。</div>
        </section>

        <section id="excel-columns"><h2>7. Excelカラムモード</h2>
            <p>Excel出力に含まれるカラム数は、<b>Excelカラムモード</b>で制御します（VEPプリセットとは独立）。</p>
            <table>
                <tr><th>モード</th><th>カラム数</th><th>内容</th><th>推奨用途</th></tr>
                <tr><td><strong>Minimal</strong></td><td>~50</td><td>基本情報 + ClinVar + REVEL + CADD + SpliceAI + gnomAD AF + pLI</td><td>迅速な臨床スクリーニング</td></tr>
                <tr><td><strong>Standard</strong></td><td>~100</td><td>Minimal + MetaRNN + BayesDel + PolyPhen2 + MaxEntScan + OMIM + HPO等</td><td>標準的な臨床解析 (推奨)</td></tr>
                <tr><td><strong>Comprehensive</strong></td><td>~250+</td><td>VCF内の全フィールドを出力</td><td>研究・詳細検討</td></tr>
            </table>
            <div class="info-box green"><strong>ポイント:</strong> VEP=COMPREHENSIVE + Excel=Standard にすると、全アノテーションを計算しつつ、
                Excelは見やすいカラム数に絞れます。後から全カラムが必要になった場合は、下記コマンドで再生成可能です。</div>
            <h3>Excel再生成コマンド</h3>
            <div class="info-box orange">
                <code style="display:block; white-space:pre; font-size:0.85em;">
# 全カラム出力
python3 ~/NGS/scripts/vcf_to_excel_pysam.py \\
    annotation/vep/joint_dv_vep.vcf.gz output.xlsx --mode comprehensive

# 最小限カラム
python3 ~/NGS/scripts/vcf_to_excel_pysam.py \\
    annotation/vep/joint_dv_vep.vcf.gz output.xlsx --mode minimal

# Slivar結果も同様
python3 ~/NGS/scripts/slivar_to_excel_pysam.py \\
    excel/joint_dv_slivar_denovo.vcf.gz output.xlsx --mode comprehensive

# カスタムカラムファイルを指定
python3 ~/NGS/scripts/vcf_to_excel_pysam.py \\
    annotation/vep/joint_dv_vep.vcf.gz output.xlsx --columns-file my_columns.txt</code>
            </div>
        </section>

        <section id="analysis-status"><h2>8. 解析実施ステータス</h2>
            <p>本解析で実施した/未実施のモジュール一覧です（<strong>{done_count}/{total_count}</strong> モジュール実施済み）。</p>
            <table>
                <tr><th>カテゴリ</th><th>解析モジュール</th><th>ツール</th><th>ステータス</th></tr>
{status_rows_html}            </table>
            <div class="info-box orange"><strong>未実施の解析について:</strong> パイプライン設定やサンプル要件により一部の解析がスキップされている場合があります。
                必要に応じてパイプラインを再実行することで追加解析が可能です。</div>
        </section>

        <section id="mtdna"><h2>9. ミトコンドリアDNA解析</h2>
            {mtdna_body}
        </section>

        <section id="kinship"><h2>10. 家族QC (Kinship)</h2>
            {kinship_body}
        </section>
    </div>
    <div class="footer">NGS Pipeline v6 | WGS Trio Analysis | {family_id}</div>
</body></html>'''

    with open(readme_path, 'w', encoding='utf-8') as f:
        f.write(html)
    print(f"Usage guide saved: {readme_path}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python generate_integrated_report.py <output_dir> [report_dir]")
        print("  output_dir: pipeline results directory to read data from")
        print("  report_dir: where to write reports (default: <output_dir>/integrated_report)")
        sys.exit(1)

    output_dir = sys.argv[1]
    if not os.path.isdir(output_dir):
        print(f"Error: {output_dir} is not a directory")
        sys.exit(1)

    report_dir = sys.argv[2] if len(sys.argv) >= 3 else os.path.join(output_dir, 'integrated_report')
    os.makedirs(report_dir, exist_ok=True)

    # Determine html_subdir for relative links
    # If report_dir is a subdir of output_dir, compute relative depth
    abs_output = os.path.abspath(output_dir)
    abs_report = os.path.abspath(report_dir)
    if abs_report.startswith(abs_output + '/'):
        html_subdir = os.path.relpath(abs_report, abs_output)
    else:
        html_subdir = 'integrated_report'  # default assumption for Nextflow publishDir

    # Generate Excel
    excel_path = os.path.join(report_dir, 'integrated_clinical_report.xlsx')
    generate_excel(output_dir, excel_path)

    # ── CNV 後処理 (singleton と整合): depth/mappability 補正 → CNV_Tier 再tier →
    #    WES盲点タブ → CNV見方ガイド。trio でも proband BAM/denoised_cr で適用。
    try:
        import glob as _glob
        import subprocess as _sp
        _sd = os.path.dirname(os.path.abspath(__file__))
        # proband sample: gCNV denoised_cr / fixed.bam から推定 (なければ basename)
        _cr = (_glob.glob(os.path.join(output_dir, 'cnv/gatk_gcnv/*_gcnv_denoised_cr.tsv')) or [])
        _bam = (_glob.glob(os.path.join(output_dir, 'alignment/*_fixed.bam')) or [])
        _sample = (os.path.basename(_cr[0]).replace('_gcnv_denoised_cr.tsv', '') if _cr
                   else (os.path.basename(_bam[0]).replace('_fixed.bam', '') if _bam
                         else os.path.basename(os.path.normpath(output_dir))))
        _final_tsv = os.path.join(output_dir, 'cnv/ensemble/cnv_ensemble_final.tsv')
        if os.path.exists(_final_tsv):
            _ref = os.path.join(_sd, 'cnv_postprocess_refine.py')
            if os.path.exists(_ref):
                _cmd = ['python3', _ref, '--final', _final_tsv, '--in-place']
                if _bam:
                    _cmd += ['--bam', _bam[0]]
                if _cr:
                    _cmd += ['--gcnv-denoised-cr', _cr[0]]
                _sp.run(_cmd, check=False)
        for _scr in ('enrich_cnv_tier_v30.py', 'cnv_blindspot_warning.py', 'cnv_guide.py'):
            _p = os.path.join(_sd, _scr)
            if os.path.exists(_p) and os.path.exists(excel_path):
                _sp.run(['python3', _p, output_dir, _sample, '--xlsx', excel_path], check=False)
    except Exception as _cnv_err:
        print(f'  [warn] CNV postprocess/guide/blindspot skipped: {_cnv_err}')

    # Generate HTML dashboard (in report_dir, e.g. integrated_report/)
    html_path = os.path.join(report_dir, 'clinical_dashboard.html')
    generate_dashboard_html(output_dir, html_path)

    # Ensure integrated_report/ exists in output_dir for status check
    # (Nextflow publishDir copies AFTER process completes, so we pre-populate)
    ir_in_output = os.path.join(output_dir, 'integrated_report')
    os.makedirs(ir_in_output, exist_ok=True)
    for src in [excel_path, html_path]:
        if os.path.isfile(src):
            dst = os.path.join(ir_in_output, os.path.basename(src))
            if not os.path.isfile(dst):
                shutil.copy2(src, dst)

    # Generate top-level index.html and usage guide (in output_dir root)
    index_path = os.path.join(output_dir, 'index.html')
    generate_index_html(output_dir, index_path)

    readme_path = os.path.join(output_dir, 'README_使い方.html')
    generate_readme_html(output_dir, readme_path)

    print(f"\nIntegrated report generated in: {report_dir}/")
    print(f"  - {excel_path}")
    print(f"  - {html_path}")
    print(f"  - {index_path}")
    print(f"  - {readme_path}")


if __name__ == '__main__':
    main()
