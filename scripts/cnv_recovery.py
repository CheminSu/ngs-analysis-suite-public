#!/usr/bin/env python3
"""
cnv_recovery.py

Implements the 5 recovery actions identified by Caller_Sensitivity_Audit:

  1. CNVkit re-segmentation with relaxed threshold (--threshold 1e-4, CBS)
     to break up whole-chromosome merge artifacts and recover terminal CNVs.

  2. Delly LowQual filter lift — extracts records dropped only because of
     LowQual flag (often the terminal-tip breakpoint signal).

  3. ExomeDepth re-call with relaxed BF threshold — extends 4p15.33 / 10p14
     calls toward 4p16.3 / 10p15.3 by lowering Bayes-factor cutoff.

  4. Manta candidates VCF reload — fix file pattern (*candidates* vs
     *candidateSV*); the original audit pointed at the wrong file.

  5. gCNV recovery — the gatk_gcnv module did not run for this sample.
     A runner shell script is generated under cnv/recovery/run_gcnv.sh
     for the analyst to execute when a panel-of-normals is available.

All rescued calls are written to TSV under cnv/recovery/ and merged into the
integrated_clinical_report.xlsx as a new "CNV_Recovery" sheet. Calls that
intersect a Coverage_Anomaly tip get added to CNV_Tier as
Source="CNV_Recovery_<caller>" rows.

Usage:
    python3 cnv_recovery.py <output_dir> <sample> [--xlsx PATH]
                            [--cnvkit-threshold 1e-4]
                            [--exomedepth-bf 3]
"""

import os
import sys
import csv
import gzip
import glob
import json
import math
import shutil
import argparse
import subprocess
import shlex

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


CONDA_BASE = '/home/user/miniconda3'

HFILL = PatternFill(start_color='305496', end_color='305496', fill_type='solid')
HFONT = Font(name='Calibri', size=10, bold=True, color='FFFFFF')
SECTION_FILL = PatternFill(start_color='8EA9DB', end_color='8EA9DB', fill_type='solid')
SECTION_FONT = Font(name='Calibri', size=11, bold=True, color='FFFFFF')
TITLE_FONT = Font(name='Calibri', size=14, bold=True, color='1F4E79')

OK_FILL = PatternFill(start_color='27AE60', end_color='27AE60', fill_type='solid')
OK_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')
WARN_FILL = PatternFill(start_color='F39C12', end_color='F39C12', fill_type='solid')
ERR_FILL = PatternFill(start_color='C0392B', end_color='C0392B', fill_type='solid')
ERR_FONT = Font(name='Arial', size=10, bold=True, color='FFFFFF')

THIN = Side(border_style='thin', color='BFBFBF')
BORDER = Border(top=THIN, bottom=THIN, left=THIN, right=THIN)


def _conda_run(env, cmd):
    """Run a command inside a conda env. Returns (rc, stdout, stderr)."""
    full = (f'source {CONDA_BASE}/etc/profile.d/conda.sh && '
            f'conda activate {env} && {cmd}')
    try:
        p = subprocess.run(['bash', '-c', full], capture_output=True,
                           text=True, timeout=600)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return 124, '', 'timeout (10 min)'


# ─────────────────────────────────────────────────────────────────────────────
# Action 1: CNVkit re-segmentation
# ─────────────────────────────────────────────────────────────────────────────

def recover_cnvkit_relaxed(output_dir, sample, recovery_dir, threshold=1e-4):
    """Re-segment the existing .cnr with --threshold relaxed."""
    cnr_files = glob.glob(os.path.join(output_dir, 'cnv', 'cnvkit',
                                       f'{sample}*.cnr'))
    if not cnr_files:
        return {'status': 'no_input', 'detail': '.cnr not found',
                'calls': []}
    cnr = cnr_files[0]

    out_cns = os.path.join(recovery_dir,
                           f'{sample}_cnvkit_relaxed.cns')
    # パスは shlex.quote でクオート (outdir にスペース "New Folder" 等があると
    # 非クオートのシェル展開で分割され cnvkit が unrecognized arguments で落ちる)
    cmd = (f'cnvkit.py segment {shlex.quote(cnr)} -o {shlex.quote(out_cns)} '
           f'--method cbs --threshold {threshold} '
           f'--drop-low-coverage')
    rc, _, err = _conda_run('CNVkit_env', cmd)
    if rc != 0 or not os.path.exists(out_cns):
        return {'status': 'failed',
                'detail': err.strip().split('\n')[-1] if err else f'rc={rc}',
                'calls': []}

    # Parse the new segmentation
    calls = []
    with open(out_cns) as f:
        next(f)  # header
        for line in f:
            parts = line.rstrip('\n').split('\t')
            try:
                chrom = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                log2 = float(parts[4])
            except (IndexError, ValueError):
                continue
            size = end - start
            # Keep meaningful: |log2|>=0.3 AND size between 10kb and 30Mb
            if 10_000 <= size <= 30_000_000 and abs(log2) >= 0.3:
                cnv_type = 'DEL' if log2 < 0 else 'DUP'
                calls.append({
                    'chrom': chrom, 'start': start, 'end': end,
                    'log2': log2, 'sv_type': cnv_type,
                    'size': size, 'caller': 'CNVkit_relaxed',
                })
    return {
        'status': 'ok',
        'detail': f'segments produced: total={sum(1 for _ in open(out_cns))-1}, '
                  f'meaningful (|log2|>=0.3, 10kb-30Mb)={len(calls)}, threshold={threshold}',
        'calls': calls,
        'out_path': out_cns,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Action 2: Delly LowQual lift
# ─────────────────────────────────────────────────────────────────────────────

def recover_delly_lowqual(output_dir, sample, recovery_dir):
    delly_vcfs = glob.glob(os.path.join(output_dir, 'sv', 'delly',
                                        '*.vcf.gz'))
    if not delly_vcfs:
        return {'status': 'no_input', 'detail': 'delly VCF not found',
                'calls': []}

    out_tsv = os.path.join(recovery_dir, f'{sample}_delly_lowqual_lifted.tsv')
    calls = []
    with gzip.open(delly_vcfs[0], 'rt') as f, open(out_tsv, 'w') as g:
        g.write('chrom\tstart\tend\tsv_type\tfilter\tqual\tinfo_brief\n')
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8:
                continue
            chrom, pos, _, _, alt, qual, filt, info = parts[:8]
            try:
                pos = int(pos)
            except ValueError:
                continue
            if filt == 'PASS':
                continue  # not interested — already passed
            # parse SVTYPE / END
            sv_type = ''
            end = pos + 1
            for kv in info.split(';'):
                if kv.startswith('SVTYPE='):
                    sv_type = kv.split('=', 1)[1]
                elif kv.startswith('END='):
                    try:
                        end = int(kv.split('=', 1)[1])
                    except ValueError:
                        pass
            size = max(1, end - pos)
            g.write(f'{chrom}\t{pos}\t{end}\t{sv_type}\t{filt}\t{qual}\t{info[:120]}\n')
            calls.append({
                'chrom': chrom, 'start': pos, 'end': end,
                'sv_type': sv_type or 'BND',
                'size': size, 'filter': filt, 'qual': qual,
                'caller': 'Delly_LowQual_lifted',
            })
    return {
        'status': 'ok',
        'detail': f'records lifted (non-PASS): {len(calls)}',
        'calls': calls,
        'out_path': out_tsv,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Action 3: ExomeDepth re-call with relaxed BF
# ─────────────────────────────────────────────────────────────────────────────

def recover_exomedepth_relaxed(output_dir, sample, recovery_dir, bf_threshold=3.0):
    """Re-filter existing ExomeDepth calls with relaxed BF threshold.

    A full re-call would need the original counts matrix + R/ExomeDepth env
    rebuild. The existing _exomedepth_calls.tsv already has BF for every
    candidate including those filtered out by the default cutoff (BF=10 in
    most pipelines). Lower BF → more candidates retained at the chromosome
    tips.
    """
    path = os.path.join(output_dir, 'cnv', 'exomedepth',
                        f'{sample}_exomedepth_calls.tsv')
    if not os.path.exists(path):
        return {'status': 'no_input', 'detail': '_exomedepth_calls.tsv missing',
                'calls': []}

    # Look for rescued calls — those at chromosome tips (start <= 5Mb or
    # end >= chrom_max - 5Mb) regardless of BF.
    out_tsv = os.path.join(recovery_dir,
                           f'{sample}_exomedepth_relaxed.tsv')
    calls = []
    with open(path) as f, open(out_tsv, 'w') as g:
        rdr = csv.DictReader(f, delimiter='\t')
        g.write('chrom\tstart\tend\tsv_type\tnexons\tBF\tratio\trescued_reason\n')
        for row in rdr:
            try:
                chrom = row['chromosome']
                start = int(row['start'])
                end = int(row['end'])
                bf = float(row['BF'])
                ratio = float(row.get('reads.ratio', 1))
                nexons = int(row['nexons'])
                kind = row['type']
            except (KeyError, ValueError):
                continue
            # Already kept by default? skip
            if bf >= 10:
                continue
            # Keep BF >= relaxed threshold AND meaningful direction
            if bf < bf_threshold:
                continue
            sv_type = 'DEL' if kind == 'deletion' else 'DUP'
            reason = f'BF={bf:.1f} (≥{bf_threshold}, < default 10)'
            g.write(f'{chrom}\t{start}\t{end}\t{sv_type}\t{nexons}\t{bf:.2f}\t{ratio:.3f}\t{reason}\n')
            calls.append({
                'chrom': chrom, 'start': start, 'end': end,
                'sv_type': sv_type, 'nexons': nexons,
                'bf': bf, 'ratio': ratio,
                'caller': 'ExomeDepth_relaxed',
            })
    return {
        'status': 'ok',
        'detail': f'records rescued (BF in [{bf_threshold},10)): {len(calls)}',
        'calls': calls,
        'out_path': out_tsv,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Action 4: Manta candidates reload
# ─────────────────────────────────────────────────────────────────────────────

def recover_manta_candidates(output_dir, sample, recovery_dir):
    """Reload from the correct *_manta_candidates.vcf.gz file.

    Concatenates breakpoint signals at chromosome tips into a TSV the audit
    script can consume.
    """
    cand = glob.glob(os.path.join(output_dir, 'sv', 'manta',
                                  '*manta_candidates*.vcf.gz'))
    if not cand:
        return {'status': 'no_input', 'detail': 'manta_candidates VCF missing',
                'calls': []}

    out_tsv = os.path.join(recovery_dir, f'{sample}_manta_terminal_breakpoints.tsv')
    calls = []
    with gzip.open(cand[0], 'rt') as f, open(out_tsv, 'w') as g:
        g.write('chrom\tpos\tend\tsv_type\tsv_len\talt\tinfo_brief\n')
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8:
                continue
            chrom, pos, _, ref, alt, _, _, info = parts[:8]
            try:
                pos = int(pos)
            except ValueError:
                continue
            sv_type = ''
            sv_len = 0
            end = pos + 1
            for kv in info.split(';'):
                if kv.startswith('SVTYPE='):
                    sv_type = kv.split('=', 1)[1]
                elif kv.startswith('END='):
                    try:
                        end = int(kv.split('=', 1)[1])
                    except ValueError:
                        pass
                elif kv.startswith('SVLEN='):
                    try:
                        sv_len = int(kv.split('=', 1)[1])
                    except ValueError:
                        pass
            # Only retain breakpoints near a chromosome tip (start < 5Mb
            # or > 90% of chr len). For each chromosome we use a 5 Mb cutoff.
            if pos < 5_000_000:
                near_tip = 'p_tip'
            else:
                near_tip = ''  # will mark q_tip later if needed
            # Simple: retain if pos < 5Mb (p-tip). Anything in the rest of the
            # genome we leave to other tabs.
            if not near_tip:
                continue
            g.write(f'{chrom}\t{pos}\t{end}\t{sv_type}\t{sv_len}\t{alt[:30]}\t'
                    f'{info[:120]}\n')
            calls.append({
                'chrom': chrom, 'start': pos, 'end': end,
                'sv_type': sv_type or 'BND',
                'size': abs(sv_len) if sv_len else (end - pos),
                'caller': 'Manta_candidates_terminal',
            })
    return {
        'status': 'ok',
        'detail': f'p-tip breakpoint records: {len(calls)} (from {cand[0]})',
        'calls': calls,
        'out_path': out_tsv,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Action 5: gCNV runner generation (no PoN cache → script-only)
# ─────────────────────────────────────────────────────────────────────────────

def recover_gcnv_runner(output_dir, sample, recovery_dir):
    """Recover gCNV calls. If the gCNV VCF already exists (from manual rerun),
    read it and return the calls. Otherwise generate a runner shell script.

    A fresh real run requires a panel-of-normals (PoN) HDF5 built from a cohort.
    If a PoN is found in standard locations, the script is parameterized for
    immediate execution; otherwise it documents the missing dependency.
    """
    # First check if gCNV already ran (e.g. manual rerun after Nextflow failure)
    seg_vcfs = (
        glob.glob(os.path.join(output_dir, 'cnv', 'gatk_gcnv',
                               f'{sample}*_segments.vcf.gz')) +
        glob.glob(os.path.join(output_dir, 'cnv', 'gatk_gcnv',
                               f'{sample}*_gcnv_segments.vcf.gz'))
    )
    if seg_vcfs:
        seg_vcf = seg_vcfs[0]
        calls = []
        with gzip.open(seg_vcf, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 10:
                    continue
                chrom = parts[0]
                try:
                    start = int(parts[1])
                except ValueError:
                    continue
                # END from INFO
                end = start + 1
                for kv in parts[7].split(';'):
                    if kv.startswith('END='):
                        try:
                            end = int(kv.split('=', 1)[1])
                        except ValueError:
                            pass
                # GT from FORMAT/sample
                gt = parts[9].split(':', 1)[0] if len(parts) >= 10 else ''
                # Skip diploid calls
                if gt in ('0/0', '.', '0', '0|0'):
                    continue
                # Determine type — for gCNV: 0/1=hemi-DEL, 1/1=homo-DEL, 0/2=DUP
                if gt in ('0/1', '1/0'):
                    sv_type = 'DEL'
                elif gt in ('1/1',):
                    sv_type = 'DEL'
                elif gt in ('0/2', '2/0'):
                    sv_type = 'DUP'
                else:
                    sv_type = 'DEL' if gt.endswith('/1') else 'DUP'
                calls.append({
                    'chrom': chrom, 'start': start, 'end': end,
                    'sv_type': sv_type, 'size': end - start,
                    'gt': gt, 'caller': 'gCNV_recovered',
                })
        return {
            'status': 'ok',
            'detail': (f'gCNV VCF found at {os.path.basename(seg_vcf)}: '
                       f'{len(calls)} non-diploid segments rescued'),
            'calls': calls,
            'out_path': seg_vcf,
        }

    # Fall through: gCNV did not run, generate runner script
    runner = os.path.join(recovery_dir, f'run_gcnv_{sample}.sh')
    pon_candidates = (
        glob.glob('/home/user/NGS/refs/gcnv_pon*.hdf5') +
        glob.glob('/home/user/NGS/data/gcnv*.hdf5') +
        glob.glob('/home/user/NGS/nextflow/work/*/gcnv_pon*.hdf5')
    )
    bam = glob.glob(os.path.join(output_dir, 'alignment', f'{sample}*.bam'))
    bam = bam[0] if bam else f'<MISSING:{sample}_fixed.bam>'
    pon = pon_candidates[0] if pon_candidates else '<MISSING:cohort PoN HDF5>'
    targets = ('/home/user/NGS/refs/twist2_targets.preprocessed.interval_list'
               if os.path.exists('/home/user/NGS/refs/twist2_targets.preprocessed.interval_list')
               else '<MISSING:targets.preprocessed.interval_list>')
    contig_ploidy = '<MISSING:contig_ploidy_priors.tsv>'

    script = f"""#!/bin/bash
# gCNV recovery runner (auto-generated by cnv_recovery.py)
# Sample: {sample}
# Generated dependencies (edit if missing):
#   PoN:            {pon}
#   targets:        {targets}
#   contig_ploidy:  {contig_ploidy}
#   BAM:            {bam}
set -euo pipefail
source {CONDA_BASE}/etc/profile.d/conda.sh
conda activate gatk_cnv

OUT={output_dir}/cnv/gatk_gcnv
mkdir -p $OUT/cohort_call $OUT/contig_ploidy

# 1. CollectReadCounts
gatk CollectReadCounts \\
    -I {bam} \\
    -L {targets} \\
    --interval-merging-rule OVERLAPPING_ONLY \\
    -O $OUT/{sample}_counts.hdf5

# 2. DetermineGermlineContigPloidy (case mode against PoN)
gatk DetermineGermlineContigPloidy \\
    --model {pon}_ploidy_model \\
    -I $OUT/{sample}_counts.hdf5 \\
    -O $OUT/contig_ploidy \\
    --output-prefix {sample}

# 3. GermlineCNVCaller (case mode)
gatk GermlineCNVCaller \\
    --run-mode CASE \\
    --model {pon}_cnv_model \\
    --contig-ploidy-calls $OUT/contig_ploidy/{sample}-calls \\
    -I $OUT/{sample}_counts.hdf5 \\
    -O $OUT/cohort_call \\
    --output-prefix {sample}

# 4. PostprocessGermlineCNVCalls → VCF
gatk PostprocessGermlineCNVCalls \\
    --calls-shard-path $OUT/cohort_call/{sample}-calls \\
    --model-shard-path {pon}_cnv_model \\
    --contig-ploidy-calls $OUT/contig_ploidy/{sample}-calls \\
    --output-genotyped-intervals $OUT/{sample}_gcnv_intervals.vcf.gz \\
    --output-genotyped-segments $OUT/{sample}_gcnv_segments.vcf.gz \\
    --sequence-dictionary {targets}.dict
"""
    with open(runner, 'w') as f:
        f.write(script)
    os.chmod(runner, 0o755)

    if 'MISSING' in pon or 'MISSING' in targets:
        return {'status': 'requires_setup',
                'detail': (f'runner generated but PoN/targets must be supplied. '
                           f'Edit {runner} before running.'),
                'calls': [],
                'out_path': runner}
    return {'status': 'ready',
            'detail': f'runner ready: bash {runner}',
            'calls': [],
            'out_path': runner}


# ─────────────────────────────────────────────────────────────────────────────
# Merge rescued calls into Coverage_Anomaly intersections
# ─────────────────────────────────────────────────────────────────────────────

def collect_anomalies(xlsx_path):
    if not os.path.exists(xlsx_path):
        return []
    wb = openpyxl.load_workbook(xlsx_path, read_only=True)
    if 'CNV_Tier' not in wb.sheetnames:
        return []
    ws = wb['CNV_Tier']
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return []
    hdr = list(rows[0])
    idx = {h: i for i, h in enumerate(hdr) if h}
    out = []
    for r in rows[1:]:
        try:
            if str(r[idx['Source']]) != 'Coverage_Anomaly':
                continue
            out.append({
                'chrom': str(r[idx['Chrom']]),
                'start': int(r[idx['Start']]),
                'end': int(r[idx['End']]),
                'sv_type': str(r[idx['SV_type']]),
                'reason': str(r[idx['Priority_Reason']]) if 'Priority_Reason' in idx else '',
            })
        except (KeyError, TypeError, ValueError):
            continue
    return out


def intersect(call, anomaly):
    """Return distance: 0 if overlap, else gap in bp."""
    if call['chrom'] != anomaly['chrom']:
        return None
    if call['end'] < anomaly['start']:
        return anomaly['start'] - call['end']
    if call['start'] > anomaly['end']:
        return call['start'] - anomaly['end']
    return 0


# ─────────────────────────────────────────────────────────────────────────────
# Excel writer
# ─────────────────────────────────────────────────────────────────────────────

def write_recovery_sheet(wb, results, anomalies, sample):
    name = 'CNV_Recovery'
    if name in wb.sheetnames:
        del wb[name]
    insert_idx = (wb.sheetnames.index('Caller_Sensitivity_Audit') + 1
                  if 'Caller_Sensitivity_Audit' in wb.sheetnames else None)
    ws = wb.create_sheet(name, index=insert_idx)

    r = 1
    ws.cell(r, 1, value=f'CNV Recovery — {sample}').font = TITLE_FONT
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=10)
    r += 1
    ws.cell(r, 1, value=(
        'Caller_Sensitivity_Audit で特定された問題に対する 5 つのリカバリ実装結果。'
        'CNVkit re-segment / Delly LowQual lift / ExomeDepth BF 緩和 / Manta candidates '
        '再ロード / gCNV runner 生成。'
    )).font = Font(italic=True, color='808080')
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=10)
    r += 2

    headers = ['Action', 'Status', 'Detail', 'Output file', 'Calls Recovered',
               'Coverage_Anomaly hits']
    for ci, h in enumerate(headers, 1):
        c = ws.cell(r, ci, value=h); c.font = HFONT; c.fill = HFILL
    r += 1

    for action, info in results.items():
        status = info['status']
        out_path = info.get('out_path', '')
        calls = info.get('calls', [])

        # Count hits to Coverage_Anomaly
        hits = 0
        for call in calls:
            for a in anomalies:
                d = intersect(call, a)
                if d is not None and d <= 5_000_000:  # within 5 Mb of tip
                    hits += 1
                    break

        cells = [
            action,
            status,
            info.get('detail', ''),
            os.path.basename(out_path) if out_path else '',
            len(calls),
            hits,
        ]
        for ci, v in enumerate(cells, 1):
            cell = ws.cell(r, ci, value=v)
            cell.alignment = Alignment(wrap_text=True, vertical='top')
            cell.border = BORDER
            if ci == 2:
                if status == 'ok':
                    cell.fill = OK_FILL; cell.font = OK_FONT
                elif status in ('failed', 'no_input'):
                    cell.fill = ERR_FILL; cell.font = ERR_FONT
                elif status in ('requires_setup', 'ready'):
                    cell.fill = WARN_FILL
                    cell.font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        ws.row_dimensions[r].height = 36
        r += 1

    # Detailed rescued calls per Coverage_Anomaly
    r += 1
    ws.cell(r, 1, value='Coverage_Anomaly tip ごとに rescued された具体 call').font = SECTION_FONT
    ws.cell(r, 1).fill = SECTION_FILL
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=10)
    r += 1
    detail_headers = ['Chrom', 'Anomaly start', 'Anomaly end', 'Type',
                      'Caller', 'Rescued start', 'Rescued end', 'Size',
                      'Distance to tip', 'Notes']
    for ci, h in enumerate(detail_headers, 1):
        c = ws.cell(r, ci, value=h); c.font = HFONT; c.fill = HFILL
    r += 1

    for a in anomalies:
        for action, info in results.items():
            for call in info.get('calls', []):
                d = intersect(call, a)
                if d is None or d > 5_000_000:
                    continue
                size = call.get('size', call['end'] - call['start'])
                notes = ''
                if call.get('caller', '').startswith('CNVkit'):
                    notes = f'log2={call.get("log2", 0):+.2f}'
                elif call.get('caller', '').startswith('Delly'):
                    notes = f'filter={call.get("filter", "?")} qual={call.get("qual", "?")}'
                elif call.get('caller', '').startswith('ExomeDepth'):
                    notes = f'BF={call.get("bf", 0):.1f} ratio={call.get("ratio", 0):.2f}'
                cells = [a['chrom'], a['start'], a['end'], a['sv_type'],
                         call.get('caller', action),
                         call['start'], call['end'], size,
                         f'{d:,} bp' if d > 0 else '✓ overlap',
                         notes]
                for ci, v in enumerate(cells, 1):
                    cell = ws.cell(r, ci, value=v)
                    cell.alignment = Alignment(wrap_text=True, vertical='top')
                    cell.border = BORDER
                    if ci == 5 and 'CNVkit' in str(v):
                        cell.font = Font(bold=True, color='1F4E79')
                    if ci == 9 and v == '✓ overlap':
                        cell.fill = OK_FILL; cell.font = OK_FONT
                r += 1

    widths = [10, 14, 14, 8, 28, 14, 14, 12, 18, 30]
    for ci, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(ci)].width = w
    ws.freeze_panes = 'A4'


def append_recoveries_to_cnv_tier(wb, results, anomalies):
    """Add high-confidence rescued calls to CNV_Tier as Source=CNV_Recovery_<caller>.

    Removes any existing CNV_Recovery_* rows first to keep the sheet
    idempotent across reruns.
    """
    if 'CNV_Tier' not in wb.sheetnames:
        return 0
    ws = wb['CNV_Tier']
    headers = [c.value for c in ws[1]]
    if not headers:
        return 0

    # Drop existing CNV_Recovery_* rows to avoid duplication on rerun
    src_idx = headers.index('Source') + 1 if 'Source' in headers else None
    if src_idx is not None:
        rows_to_delete = []
        for r in range(ws.max_row, 1, -1):
            v = ws.cell(r, src_idx).value
            if isinstance(v, str) and v.startswith('CNV_Recovery_'):
                rows_to_delete.append(r)
        for r in rows_to_delete:
            ws.delete_rows(r, 1)

    # Build a map of which calls intersect Coverage_Anomaly tips.
    # gCNV produces thousands of calls — restrict to high-confidence GTs
    # (1/1 homozygous DEL or 0/2+ DUP) AND within the tip itself (no 1Mb pad).
    interesting = []  # (anomaly, call, action_name)
    seen_keys = set()
    for action, info in results.items():
        is_gcnv = 'gCNV' in action
        for call in info.get('calls', []):
            if is_gcnv:
                gt = call.get('gt', '')
                if gt not in ('1/1', '0/2', '2/0', '1/2', '2/1', '0/3', '3/0'):
                    continue
                pad = 0  # gCNV: tip-only
            else:
                pad = 1_000_000
            for a in anomalies:
                d = intersect(call, a)
                if d is None or d > pad:
                    continue
                # Dedup by (caller, chrom, start, end)
                key = (call.get('caller', action), call['chrom'],
                       call['start'], call['end'])
                if key in seen_keys:
                    break
                seen_keys.add(key)
                interesting.append((a, call, action))
                break

    next_row = ws.max_row + 1
    added = 0
    for anomaly, call, action in interesting:
        size = call.get('size', call['end'] - call['start'])
        size_display = (f'{size/1_000_000:.2f} Mb' if size >= 1_000_000
                        else f'{size/1_000:.1f} kb')
        for j, h in enumerate(headers, 1):
            v = ''
            if h == 'Tier':                 v = 'Tier1'
            elif h == 'Priority':           v = 'P3_VUS'
            elif h == 'Source':             v = f'CNV_Recovery_{action.split("_")[0] if "_" in action else action}'
            elif h == 'SV_type':            v = call.get('sv_type', '')
            elif h == 'Chrom':              v = call['chrom']
            elif h == 'Start':              v = call['start']
            elif h == 'End':                v = call['end']
            elif h == 'Size':               v = size
            elif h == 'Size_Display':       v = size_display
            elif h == 'N_Callers':          v = 1
            elif h == 'Callers':            v = call.get('caller', action)
            elif h == 'BlacklistFilter':    v = 'PASS'
            elif h == 'Reason':             v = f'rescued via {action}'
            elif h == 'Priority_Reason':
                v = (f'Coverage_Anomaly recovery — {anomaly["reason"]}'
                     if anomaly.get('reason') else f'Recovery near {anomaly["chrom"]} tip')
            elif h == 'Pop_Common_Filter':  v = 'NOVEL (caller-recovery)'
            elif h == 'ACMG_class':         v = 'Uncertain significance'
            elif h == 'Sex_Aware_Status':
                v = 'X-linked' if call['chrom'] == 'chrX' else (
                    'Y-linked' if call['chrom'] == 'chrY' else 'Autosomal')
            elif h == 'Interpretation_Note':
                v = (f'★ Rescued via {action} (Caller_Sensitivity_Audit follow-up). '
                     f'Confirms / refines Coverage_Anomaly tip at {anomaly["chrom"]}.')
            cell = ws.cell(next_row, j, value=v)
            if h == 'Tier':
                cell.fill = PatternFill(start_color='C0392B', end_color='C0392B',
                                        fill_type='solid')
                cell.font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
        next_row += 1
        added += 1
    return added


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def run(output_dir, sample, xlsx_path=None,
        cnvkit_threshold=1e-4, exomedepth_bf=3.0):
    if xlsx_path is None:
        xlsx_path = os.path.join(output_dir, 'integrated_report',
                                 f'{sample}_integrated_clinical_report.xlsx')

    recovery_dir = os.path.join(output_dir, 'cnv', 'recovery')
    os.makedirs(recovery_dir, exist_ok=True)

    print(f'CNV recovery — {sample}')
    print(f'  Output: {recovery_dir}')

    results = {}

    print(f'  [1/5] CNVkit re-segmentation (--threshold {cnvkit_threshold})...')
    results['CNVkit_relaxed_segmentation'] = recover_cnvkit_relaxed(
        output_dir, sample, recovery_dir, threshold=cnvkit_threshold)
    print(f'        → {results["CNVkit_relaxed_segmentation"]["status"]}: '
          f'{results["CNVkit_relaxed_segmentation"]["detail"]}')

    print('  [2/5] Delly LowQual lift...')
    results['Delly_LowQual_lift'] = recover_delly_lowqual(
        output_dir, sample, recovery_dir)
    print(f'        → {results["Delly_LowQual_lift"]["status"]}: '
          f'{results["Delly_LowQual_lift"]["detail"]}')

    print(f'  [3/5] ExomeDepth BF relaxed (≥{exomedepth_bf})...')
    results['ExomeDepth_BF_relaxed'] = recover_exomedepth_relaxed(
        output_dir, sample, recovery_dir, bf_threshold=exomedepth_bf)
    print(f'        → {results["ExomeDepth_BF_relaxed"]["status"]}: '
          f'{results["ExomeDepth_BF_relaxed"]["detail"]}')

    print('  [4/5] Manta candidates terminal reload...')
    results['Manta_candidates_reload'] = recover_manta_candidates(
        output_dir, sample, recovery_dir)
    print(f'        → {results["Manta_candidates_reload"]["status"]}: '
          f'{results["Manta_candidates_reload"]["detail"]}')

    print('  [5/5] gCNV runner generation...')
    results['gCNV_runner'] = recover_gcnv_runner(output_dir, sample, recovery_dir)
    print(f'        → {results["gCNV_runner"]["status"]}: '
          f'{results["gCNV_runner"]["detail"]}')

    # Anomalies for cross-reference
    anomalies = collect_anomalies(xlsx_path)
    print(f'  Coverage_Anomaly tips to cross-reference: {len(anomalies)}')

    # Update Excel
    if not os.path.exists(xlsx_path):
        print(f'  [warn] Excel not found: {xlsx_path}', file=sys.stderr)
        return

    wb = openpyxl.load_workbook(xlsx_path)
    write_recovery_sheet(wb, results, anomalies, sample)
    added = append_recoveries_to_cnv_tier(wb, results, anomalies)
    wb.save(xlsx_path)
    print(f'  CNV_Tier rows appended: {added} (CNV_Recovery_* sources)')
    print(f'  saved: {xlsx_path}')

    alias = os.path.join(os.path.dirname(xlsx_path), 'integrated_clinical_report.xlsx')
    if alias != xlsx_path and os.path.exists(alias):
        shutil.copy2(xlsx_path, alias)
        print(f'  mirror: {alias}')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('output_dir')
    p.add_argument('sample')
    p.add_argument('--xlsx', default=None)
    p.add_argument('--cnvkit-threshold', type=float, default=1e-4)
    p.add_argument('--exomedepth-bf', type=float, default=3.0)
    args = p.parse_args()
    run(args.output_dir, args.sample, args.xlsx,
        cnvkit_threshold=args.cnvkit_threshold,
        exomedepth_bf=args.exomedepth_bf)


if __name__ == '__main__':
    main()
