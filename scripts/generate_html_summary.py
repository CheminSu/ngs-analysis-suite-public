#!/usr/bin/env python3
"""
Generate HTML Summary Report for NGS Pipeline
Includes variant counts, timing, clickable links to all output files.
Supports both Bash pipeline and Nextflow output directory structures.
"""

import sys
import os
import glob
import gzip
from pathlib import Path
from datetime import datetime


def count_vcf_variants(vcf_path):
    """Count variants in VCF file"""
    if not os.path.exists(vcf_path):
        return 0

    opener = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'

    count = 0
    try:
        with opener(vcf_path, mode) as f:
            for line in f:
                if not line.startswith('#'):
                    count += 1
    except:
        pass
    return count


def count_clinvar_plp(vcf_path):
    """Count Pathogenic/Likely Pathogenic variants"""
    if not os.path.exists(vcf_path):
        return 0

    opener = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'

    count = 0
    try:
        with opener(vcf_path, mode) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                line_lower = line.lower()
                if 'pathogenic' in line_lower and 'conflicting' not in line_lower:
                    count += 1
    except:
        pass
    return count


def count_tsv_rows(tsv_path):
    """Count data rows in TSV file (skip header/comment lines)"""
    if not os.path.exists(tsv_path):
        return 0
    count = 0
    try:
        with open(tsv_path, 'r') as f:
            for line in f:
                if not line.startswith('#') and not line.startswith('CHROM') and not line.startswith('GENE'):
                    count += 1
    except:
        pass
    return count


def read_timing_file(timing_path):
    """Read step timing TSV file"""
    timings = []
    if not os.path.exists(timing_path):
        return timings

    with open(timing_path, 'r') as f:
        for line in f:
            if line.startswith('Step\t'):
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 3:
                timings.append({
                    'step': parts[0],
                    'description': parts[1],
                    'time': parts[2]
                })
    return timings


def find_files(base_dir, pattern):
    """Find files matching glob pattern relative to base_dir"""
    results = []
    full_pattern = os.path.join(base_dir, pattern)
    for f in sorted(glob.glob(full_pattern)):
        rel = os.path.relpath(f, base_dir)
        results.append((os.path.basename(f), rel))
    return results


def _detect_nextflow_structure(output_dir):
    """Detect if this is a Nextflow output directory structure"""
    nf_indicators = [
        'pipeline_info',
        'filtering/af',
        'annotation/vep',
    ]
    for indicator in nf_indicators:
        if os.path.isdir(os.path.join(output_dir, indicator)):
            return True
    return False


def _detect_callers(output_dir, is_nextflow):
    """Detect which variant callers produced output"""
    callers = []
    if is_nextflow:
        # Nextflow: check for VCF files in variant_calling/
        for caller in ['deepvariant', 'gatk']:
            if glob.glob(os.path.join(output_dir, 'variant_calling', f'*{caller}*')) or \
               glob.glob(os.path.join(output_dir, '**', f'*{caller}*'), recursive=True):
                callers.append(caller)
        if not callers:
            callers = ['deepvariant']
    else:
        # Bash: check for caller-specific directories
        for caller in ['deepvariant', 'gatk']:
            if os.path.isdir(os.path.join(output_dir, caller)):
                callers.append(caller)
    return callers if callers else ['deepvariant']


def collect_file_links(output_dir, sample_id):
    """Scan output directory and collect all linkable files organized by section"""
    sections = {}
    is_nf = _detect_nextflow_structure(output_dir)

    # ── QC Section ──────────────────────────────────────────────────────────
    qc_files = []
    for pattern in [
        'qc/fastqc_raw/*.html', 'qc/fastqc_clean/*.html',
        'fastp/*.html', 'multiqc/*.html',
        'qc/*_fastqc.html', 'qc/*_fastp.html',
    ]:
        qc_files.extend(find_files(output_dir, pattern))
    if qc_files:
        sections['QC Reports'] = qc_files

    # ── Variant Counts / VEP ────────────────────────────────────────────────
    vep_files = []
    for pattern in [
        'annotation/vep/*.vcf.gz', 'annotation/vep/*_summary.html',
        '*/vep/*.vcf.gz', '*/vep/*_summary.html',
    ]:
        vep_files.extend(find_files(output_dir, pattern))
    if vep_files:
        sections['VEP Annotation'] = vep_files

    # ── AF Filtered ─────────────────────────────────────────────────────────
    af_files = []
    for pattern in [
        'filtering/af/*.vcf.gz', 'filtering/*.vcf.gz',
        '*/vep/*_af_filtered.vcf.gz',
    ]:
        af_files.extend(find_files(output_dir, pattern))
    if af_files:
        sections['AF Filtered (Rare Variants)'] = af_files

    # ── ClinVar P/LP ────────────────────────────────────────────────────────
    clinvar_files = []
    for pattern in [
        'clinvar/*.vcf.gz', 'clinvar/*.xlsx',
        '*/clinvar/*.vcf.gz', '*/clinvar/*.xlsx',
    ]:
        clinvar_files.extend(find_files(output_dir, pattern))
    if clinvar_files:
        sections['ClinVar Pathogenic/Likely Pathogenic'] = clinvar_files

    # ── High Damage ─────────────────────────────────────────────────────────
    hd_files = []
    for pattern in [
        'high_damage/*.vcf.gz',
        '*/high_damage/*.vcf.gz',
    ]:
        hd_files.extend(find_files(output_dir, pattern))
    if hd_files:
        sections['High Damage Variants'] = hd_files

    # ── ACMG Secondary Findings ─────────────────────────────────────────────
    acmg_files = []
    for pattern in [
        'acmg_sf/*.vcf.gz', 'acmg_sf/*.tsv',
        '*/acmg_sf/*.vcf.gz', '*/acmg_sf/*.tsv',
    ]:
        acmg_files.extend(find_files(output_dir, pattern))
    if acmg_files:
        sections['ACMG Secondary Findings (v3.2)'] = acmg_files

    # ── VUS Watchlist ───────────────────────────────────────────────────────
    vus_files = []
    for pattern in [
        'vus_watchlist/*.tsv',
        '*/vus_watchlist/*.tsv',
    ]:
        vus_files.extend(find_files(output_dir, pattern))
    if vus_files:
        sections['VUS Watchlist'] = vus_files

    # ── Inheritance (Slivar) ────────────────────────────────────────────────
    inh_files = []
    for pattern in [
        'inheritance/*.vcf.gz', 'inheritance/*.tsv',
        '*/inheritance/*slivar*.vcf.gz',
    ]:
        inh_files.extend(find_files(output_dir, pattern))
    if inh_files:
        sections['Inheritance Analysis (Slivar)'] = inh_files

    # ── Excel ───────────────────────────────────────────────────────────────
    excel_files = []
    for pattern in [
        'excel/*.xlsx',
        '*/excel/*.xlsx',
    ]:
        excel_files.extend(find_files(output_dir, pattern))
    if excel_files:
        sections['Excel Reports'] = excel_files

    # ── Exomiser ────────────────────────────────────────────────────────────
    exo_files = []
    for pattern in [
        'exomiser/*.html', 'exomiser/*.json', 'exomiser/*_TSV_GENE*.tsv',
        '*/exomiser/*.html',
    ]:
        exo_files.extend(find_files(output_dir, pattern))
    if exo_files:
        sections['Exomiser'] = exo_files

    # ── SV Analysis ─────────────────────────────────────────────────────────
    sv_files = []
    for pattern in [
        'sv/*.vcf.gz', 'sv/*.tsv',
        'sv/manta/*.vcf.gz', 'sv/delly/*.vcf.gz', 'sv/smoove/*.vcf.gz',
        'sv/survivor/*.vcf.gz', 'sv/annotsv/*.tsv',
    ]:
        sv_files.extend(find_files(output_dir, pattern))
    if sv_files:
        sections['Structural Variants'] = sv_files

    # ── CNV Analysis ────────────────────────────────────────────────────────
    cnv_files = []
    for pattern in [
        'cnv/*.tsv', 'cnv/*.png', 'cnv/*/*.tsv',
        'cnv/cnvkit/*.tsv', 'cnv/gcnv/*.tsv',
    ]:
        cnv_files.extend(find_files(output_dir, pattern))
    if cnv_files:
        sections['Copy Number Variants'] = cnv_files

    # ── Phasing ─────────────────────────────────────────────────────────────
    phase_files = []
    for pattern in [
        'phasing/*.vcf.gz', 'phasing/*.stats',
    ]:
        phase_files.extend(find_files(output_dir, pattern))
    if phase_files:
        sections['Phasing (WhatsHap)'] = phase_files

    # ── Repeat / ME ─────────────────────────────────────────────────────────
    repeat_files = []
    for pattern in [
        'repeat/*.vcf.gz', 'repeat/*.json',
        'expansion_hunter/*.vcf.gz', 'expansion_hunter/*.json',
        'megane/*.vcf.gz',
    ]:
        repeat_files.extend(find_files(output_dir, pattern))
    if repeat_files:
        sections['Repeat / Mobile Element Analysis'] = repeat_files

    # ── Mosaic / mtDNA ──────────────────────────────────────────────────────
    mosaic_files = []
    for pattern in [
        'mosaic/*.vcf.gz', 'mosaic/*.tsv',
        'mtdna/*.vcf.gz', 'mtdna/*.tsv',
    ]:
        mosaic_files.extend(find_files(output_dir, pattern))
    if mosaic_files:
        sections['Mosaic / mtDNA'] = mosaic_files

    # ── Pipeline Info ───────────────────────────────────────────────────────
    info_files = []
    for pattern in [
        'pipeline_info/*.html', 'pipeline_info/trace.txt',
    ]:
        info_files.extend(find_files(output_dir, pattern))
    if info_files:
        sections['Pipeline Info'] = info_files

    return sections


def generate_html(sample_id, output_dir, callers=None, html_subdir='summary'):
    """Generate HTML summary report with clickable file links

    Args:
        html_subdir: subdirectory (relative to output_dir) where the HTML will live.
                     Used to compute correct relative paths for links.
    """

    timestamp = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    is_nf = _detect_nextflow_structure(output_dir)
    # Compute prefix to navigate from HTML location back to output_dir
    if html_subdir:
        _depth = len(Path(html_subdir).parts)
        _link_prefix = '/'.join(['..'] * _depth) + '/'
    else:
        _link_prefix = ''
    abs_output_dir = os.path.abspath(output_dir)

    if callers is None:
        callers = _detect_callers(output_dir, is_nf)

    # Collect variant counts
    variant_counts = {}
    for caller in callers:
        if is_nf:
            base = output_dir
            variant_counts[caller] = {
                'quality_filtered': count_vcf_variants(
                    _first_match(output_dir, f'filtering/qf/*_quality_filtered.vcf.gz')),
                'vep_full': count_vcf_variants(
                    _first_match(output_dir, f'annotation/vep/*_vep*.vcf.gz')),
                'af_filtered': count_vcf_variants(
                    _first_match(output_dir, f'filtering/af/*_af_filtered.vcf.gz')),
                'clinvar_plp': count_vcf_variants(
                    _first_match(output_dir, f'clinvar/*_clinvar_PLP.vcf.gz')),
            }
        else:
            base = os.path.join(output_dir, caller)
            variant_counts[caller] = {
                'raw': count_vcf_variants(os.path.join(base, 'vcf', f'{sample_id}.vcf.gz')),
                'quality_filtered': count_vcf_variants(os.path.join(base, 'vcf', f'{sample_id}_quality_filtered.vcf.gz')),
                'gq10': count_vcf_variants(os.path.join(base, 'vcf', f'{sample_id}_filtered_GQ10.vcf.gz')),
                'gq20': count_vcf_variants(os.path.join(base, 'vcf', f'{sample_id}_filtered_GQ20.vcf.gz')),
                'vep_full': count_vcf_variants(os.path.join(base, 'vep', f'{sample_id}_vep_full.vcf.gz')),
                'af_filtered': count_vcf_variants(os.path.join(base, 'vep', f'{sample_id}_af_filtered.vcf.gz')),
                'clinvar_plp': count_vcf_variants(os.path.join(base, 'clinvar', f'{sample_id}_clinvar_PLP.vcf.gz')),
            }

    # Count clinical outputs
    clinical_counts = {}
    hd_pattern = _first_match(output_dir, 'high_damage/*_HIGH_impact.vcf.gz')
    if hd_pattern:
        clinical_counts['HIGH Impact (LOF)'] = count_vcf_variants(hd_pattern)
    for cat, label in [
        ('alphamissense', 'AlphaMissense'), ('spliceai', 'SpliceAI'),
        ('popeve', 'popEVE'), ('hgmd_dm', 'HGMD DM'),
        ('revel', 'REVEL'), ('cadd', 'CADD'),
    ]:
        p = _first_match(output_dir, f'high_damage/*_{cat}.vcf.gz')
        if p:
            clinical_counts[label] = count_vcf_variants(p)

    acmg_plp = _first_match(output_dir, 'acmg_sf/*_acmg_sf_PLP.vcf.gz')
    if acmg_plp:
        clinical_counts['ACMG SF P/LP'] = count_vcf_variants(acmg_plp)

    vus_tsv = _first_match(output_dir, 'vus_watchlist/*_vus_watchlist.tsv')
    if vus_tsv:
        clinical_counts['VUS Watchlist'] = count_tsv_rows(vus_tsv)

    # Read timing
    timing_path = os.path.join(output_dir, 'summary', 'step_timing.tsv')
    timings = read_timing_file(timing_path)

    # Collect all file links
    file_sections = collect_file_links(output_dir, sample_id)

    # Generate HTML
    html = f'''<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Pipeline Summary - {sample_id}</title>
    <style>
        body {{
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            margin: 0;
            padding: 20px;
            background: #f5f5f5;
        }}
        .container {{
            max-width: 1200px;
            margin: 0 auto;
            background: white;
            padding: 30px;
            border-radius: 10px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #2c3e50;
            border-bottom: 3px solid #3498db;
            padding-bottom: 10px;
        }}
        h2 {{
            color: #34495e;
            margin-top: 30px;
        }}
        h3 {{
            color: #2c3e50;
            margin-top: 20px;
            margin-bottom: 10px;
        }}
        .info-box {{
            background: #ecf0f1;
            padding: 15px;
            border-radius: 5px;
            margin: 15px 0;
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin: 15px 0;
        }}
        th, td {{
            padding: 12px;
            text-align: left;
            border-bottom: 1px solid #ddd;
        }}
        th {{
            background: #3498db;
            color: white;
        }}
        tr:hover {{
            background: #f5f5f5;
        }}
        .count {{
            font-weight: bold;
            color: #2980b9;
        }}
        .count-high {{
            color: #e74c3c;
            font-weight: bold;
        }}
        .count-zero {{
            color: #95a5a6;
        }}
        .report-link {{
            display: inline-block;
            padding: 8px 15px;
            margin: 5px;
            background: #3498db;
            color: white;
            text-decoration: none;
            border-radius: 5px;
            transition: background 0.3s;
            font-size: 0.9em;
        }}
        .report-link:hover {{
            background: #2980b9;
        }}
        .report-link.vcf {{
            background: #27ae60;
        }}
        .report-link.vcf:hover {{
            background: #229954;
        }}
        .report-link.excel {{
            background: #217346;
        }}
        .report-link.excel:hover {{
            background: #1a5c38;
        }}
        .report-link.tsv {{
            background: #8e44ad;
        }}
        .report-link.tsv:hover {{
            background: #7d3c98;
        }}
        .report-link.html-report {{
            background: #e67e22;
        }}
        .report-link.html-report:hover {{
            background: #d35400;
        }}
        .file-section {{
            background: #fafafa;
            border: 1px solid #eee;
            border-radius: 8px;
            padding: 15px;
            margin: 10px 0;
        }}
        .file-section h3 {{
            margin-top: 0;
            display: flex;
            align-items: center;
            gap: 10px;
        }}
        .file-count {{
            font-size: 0.8em;
            color: #7f8c8d;
            font-weight: normal;
        }}
        .footer {{
            margin-top: 30px;
            text-align: center;
            color: #7f8c8d;
            font-size: 0.9em;
        }}
        .caller-section {{
            background: #fff;
            border: 1px solid #ddd;
            border-radius: 5px;
            padding: 15px;
            margin: 10px 0;
        }}
        .caller-title {{
            font-weight: bold;
            color: #2c3e50;
            margin-bottom: 10px;
        }}
        .copy-btn {{
            cursor: pointer;
            background: #95a5a6;
            color: white;
            border: none;
            border-radius: 3px;
            padding: 2px 8px;
            font-size: 0.75em;
            margin-left: 5px;
            vertical-align: middle;
        }}
        .copy-btn:hover {{
            background: #7f8c8d;
        }}
        .clinical-summary {{
            display: grid;
            grid-template-columns: repeat(auto-fill, minmax(200px, 1fr));
            gap: 10px;
            margin: 15px 0;
        }}
        .clinical-card {{
            background: #f8f9fa;
            border: 1px solid #dee2e6;
            border-radius: 8px;
            padding: 12px;
            text-align: center;
        }}
        .clinical-card .value {{
            font-size: 1.8em;
            font-weight: bold;
            color: #2980b9;
        }}
        .clinical-card .value.alert {{
            color: #e74c3c;
        }}
        .clinical-card .label {{
            font-size: 0.85em;
            color: #666;
            margin-top: 5px;
        }}
        .nav-toc {{
            background: #f0f4f8;
            border-radius: 8px;
            padding: 15px 20px;
            margin: 20px 0;
        }}
        .nav-toc a {{
            color: #3498db;
            text-decoration: none;
            margin-right: 15px;
            white-space: nowrap;
        }}
        .nav-toc a:hover {{
            text-decoration: underline;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>NGS Pipeline Summary Report</h1>

        <div class="info-box">
            <strong>Sample ID:</strong> {sample_id}<br>
            <strong>Output Directory:</strong> {output_dir}<br>
            <strong>Pipeline:</strong> {"Nextflow" if is_nf else "Bash"}<br>
            <strong>Report Generated:</strong> {timestamp}
        </div>
'''

    # Table of contents
    toc_items = ['Variant Counts']
    if clinical_counts:
        toc_items.append('Clinical Highlights')
    for section_name in file_sections:
        toc_items.append(section_name)
    if timings:
        toc_items.append('Pipeline Timing')

    html += '        <nav class="nav-toc">\n'
    for item in toc_items:
        anchor = item.lower().replace(' ', '-').replace('/', '-').replace('(', '').replace(')', '')
        html += f'            <a href="#{anchor}">{item}</a>\n'
    html += '        </nav>\n'

    # Variant counts
    html += '        <h2 id="variant-counts">Variant Counts</h2>\n'

    for caller in callers:
        counts = variant_counts.get(caller, {})
        caller_name = 'DeepVariant' if caller == 'deepvariant' else 'GATK HaplotypeCaller'
        # DeepVariant vs GATK フィルタリング戦略の説明
        if caller == 'deepvariant':
            filter_note = '<span style="color:#27ae60;font-size:11px;">ML品質モデル内蔵 - サイトレベルHard Filter不要</span>'
        else:
            filter_note = '<span style="color:#8e44ad;font-size:11px;">GATK Best Practices Hard Filter適用 (QD/FS/SOR/MQ/MQRankSum/ReadPosRankSum)</span>'

        html += f'''
        <div class="caller-section">
            <div class="caller-title">{caller_name}</div>
            <div style="margin:2px 0 8px 0;">{filter_note}</div>
            <table>
                <tr><th>Step</th><th>Variant Count</th><th>Description</th></tr>
'''
        if not is_nf:
            html += f'''                <tr><td>Raw Variants</td><td class="count">{counts.get('raw', 0):,}</td><td>Initial variant calls</td></tr>
'''
        # GATK Hard Filter row (GATK only)
        if caller == 'gatk':
            html += f'''                <tr><td>Hard Filtered</td><td class="count">{counts.get('hard_filtered', counts.get('quality_filtered', 0)):,}</td><td>GATK Best Practices (SNP+Indel site-level filters)</td></tr>
'''
        html += f'''                <tr><td>Quality Filtered</td><td class="count">{counts.get('quality_filtered', 0):,}</td><td>After quality filters (DP, GQ)</td></tr>
'''
        if not is_nf:
            html += f'''                <tr><td>GQ >= 10</td><td class="count">{counts.get('gq10', 0):,}</td><td>Genotype quality >= 10</td></tr>
                <tr><td>GQ >= 20</td><td class="count">{counts.get('gq20', 0):,}</td><td>Genotype quality >= 20</td></tr>
'''
        html += f'''                <tr><td>VEP Annotated</td><td class="count">{counts.get('vep_full', 0):,}</td><td>Full VEP annotation</td></tr>
                <tr><td>AF Filtered (Rare)</td><td class="count">{counts.get('af_filtered', 0):,}</td><td>gnomAD AF &lt; 1%</td></tr>
                <tr>
                    <td>ClinVar P/LP</td>
                    <td class="{'count-high' if counts.get('clinvar_plp', 0) > 0 else 'count-zero'}">{counts.get('clinvar_plp', 0):,}</td>
                    <td>Pathogenic/Likely Pathogenic</td>
                </tr>
            </table>
        </div>
'''

    # Clinical highlights
    if clinical_counts:
        html += '        <h2 id="clinical-highlights">Clinical Highlights</h2>\n'
        html += '        <div class="clinical-summary">\n'
        for label, count in clinical_counts.items():
            css_class = 'alert' if count > 0 else ''
            html += f'''            <div class="clinical-card">
                <div class="value {css_class}">{count:,}</div>
                <div class="label">{label}</div>
            </div>
'''
        html += '        </div>\n'

    # File sections with clickable links
    for section_name, files in file_sections.items():
        anchor = section_name.lower().replace(' ', '-').replace('/', '-').replace('(', '').replace(')', '')
        html += f'''
        <div class="file-section">
            <h3 id="{anchor}">{section_name} <span class="file-count">({len(files)} files)</span></h3>
            <div>
'''
        for fname, rel_path in files:
            css_class = _file_css_class(fname)
            href_path = f'{_link_prefix}{rel_path}'
            abs_path = os.path.join(abs_output_dir, rel_path)
            html += f'                <a href="{href_path}" class="report-link {css_class}" title="{rel_path}">{fname}</a>\n'
            html += f'                <button class="copy-btn" onclick="copyPath(\'{abs_path}\')">Copy</button>\n'
        html += '''            </div>
        </div>
'''

    # Timing section
    if timings:
        html += '''
        <h2 id="pipeline-timing">Pipeline Timing</h2>
        <table>
            <tr><th>Step</th><th>Description</th><th>Time</th></tr>
'''
        for t in timings:
            html += f'''            <tr><td>{t['step']}</td><td>{t['description']}</td><td>{t['time']}</td></tr>
'''
        html += '        </table>\n'

    html += f'''
        <div class="footer">
            Generated by NGS Pipeline v6 | {timestamp}
        </div>
    </div>

    <script>
    function copyPath(path) {{
        navigator.clipboard.writeText(path).then(function() {{
            // Brief visual feedback
            event.target.textContent = 'Copied!';
            setTimeout(function() {{ event.target.textContent = 'Copy'; }}, 1500);
        }}).catch(function() {{
            // Fallback: select and copy
            var temp = document.createElement('textarea');
            temp.value = path;
            document.body.appendChild(temp);
            temp.select();
            document.execCommand('copy');
            document.body.removeChild(temp);
            event.target.textContent = 'Copied!';
            setTimeout(function() {{ event.target.textContent = 'Copy'; }}, 1500);
        }});
    }}
    </script>
</body>
</html>
'''

    return html


def _first_match(base_dir, pattern):
    """Return first matching file or empty string"""
    matches = glob.glob(os.path.join(base_dir, pattern))
    return matches[0] if matches else ''


def _file_css_class(filename):
    """Return CSS class based on file extension"""
    if filename.endswith('.vcf.gz') or filename.endswith('.vcf'):
        return 'vcf'
    elif filename.endswith('.xlsx') or filename.endswith('.xls'):
        return 'excel'
    elif filename.endswith('.tsv') or filename.endswith('.csv') or filename.endswith('.txt'):
        return 'tsv'
    elif filename.endswith('.html'):
        return 'html-report'
    return ''


def main():
    if len(sys.argv) < 3:
        print("Usage: python generate_html_summary.py <sample_id> <output_dir> [output_html]")
        sys.exit(1)

    sample_id = sys.argv[1]
    output_dir = sys.argv[2]

    if len(sys.argv) >= 4:
        output_html = sys.argv[3]
    else:
        output_html = os.path.join(output_dir, 'summary', f'{sample_id}_pipeline_summary.html')

    # Create summary directory if needed
    output_dir_path = os.path.dirname(output_html)
    if output_dir_path:
        os.makedirs(output_dir_path, exist_ok=True)

    print(f"Generating HTML summary for {sample_id}...")

    html = generate_html(sample_id, output_dir)

    with open(output_html, 'w', encoding='utf-8') as f:
        f.write(html)

    print(f"Summary saved to: {output_html}")


if __name__ == '__main__':
    main()
