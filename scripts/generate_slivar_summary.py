#!/usr/bin/env python3
"""
Generate HTML Summary for Slivar Analysis Results
"""

import sys
import os
import gzip
from datetime import datetime

def count_vcf_variants(vcf_path):
    """Count variants in VCF file"""
    if not os.path.exists(vcf_path):
        return 0, 0

    opener = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'

    count = 0
    plp_count = 0
    try:
        with opener(vcf_path, mode) as f:
            for line in f:
                if not line.startswith('#'):
                    count += 1
                    line_lower = line.lower()
                    if 'pathogenic' in line_lower and 'conflicting' not in line_lower:
                        plp_count += 1
    except Exception as e:
        print(f"Error reading {vcf_path}: {e}")
    return count, plp_count


def find_vcf(slivar_dir, patterns):
    """Find VCF file matching any of the patterns"""
    for pattern in patterns:
        path = os.path.join(slivar_dir, pattern)
        if os.path.exists(path):
            return path
    return None


def generate_html(sample_id, slivar_dir, is_trio=True):
    """Generate HTML summary"""

    timestamp = datetime.now().strftime('%Y-%m-%d %H:%M:%S')

    # VCF files to check
    analysis_types = []
    if is_trio:
        analysis_types = [
            ('De novo', 'denovo'),
            ('AR Homo', 'ar_homo'),
            ('Compound Het', 'compound_het'),
            ('XL De novo', 'xl_denovo'),
            ('XL Recessive', 'xl_recessive'),
        ]
    else:
        analysis_types = [
            ('AR Homo', 'ar_homo'),
            ('Compound Het', 'compound_het'),
        ]

    # Collect counts
    results = []
    for label, prefix in analysis_types:
        # AFフィルター前の結果ファイル (VEP完全版からSLIVAR実行した結果)
        before_af_patterns = [
            f'{sample_id}_{prefix}_full.vcf.gz',          # 新命名規則: Pedigree3_trio.denovo_full.vcf.gz
            f'{sample_id}_trio.{prefix}_full.vcf.gz',     # 旧命名規則
            f'{prefix}_full.vcf.gz',                       # シンプル版
        ]
        before_af_vcf = find_vcf(slivar_dir, before_af_patterns)
        before_af_count, before_af_plp = count_vcf_variants(before_af_vcf) if before_af_vcf else (0, 0)

        # AFフィルター後の結果ファイル (AFフィルター済みVCFからSLIVAR実行した結果)
        after_af_patterns = [
            f'{sample_id}_{prefix}.vcf.gz',               # 新命名規則: Pedigree3_trio.denovo.vcf.gz
            f'{sample_id}_trio.{prefix}.vcf.gz',          # 旧命名規則
            f'{prefix}.vcf.gz',                            # シンプル版
        ]
        after_af_vcf = find_vcf(slivar_dir, after_af_patterns)
        after_af_count, after_af_plp = count_vcf_variants(after_af_vcf) if after_af_vcf else (0, 0)

        # Excel files
        full_xlsx_patterns = [
            f'{sample_id}_{prefix}_full.xlsx',
            f'{sample_id}_trio.{prefix}_full.xlsx',
        ]
        af_xlsx_patterns = [
            f'{sample_id}_{prefix}.xlsx',
            f'{sample_id}_trio.{prefix}.xlsx',
        ]
        full_xlsx = find_vcf(slivar_dir, full_xlsx_patterns)
        af_xlsx = find_vcf(slivar_dir, af_xlsx_patterns)

        results.append({
            'label': label,
            'prefix': prefix,
            'full_count': before_af_count,   # AFフィルター前 (絞り込み前)
            'full_plp': before_af_plp,
            'af_count': after_af_count,      # AFフィルター後 (絞り込み後)
            'af_plp': after_af_plp,
            'full_xlsx': full_xlsx,
            'af_xlsx': af_xlsx,
        })

    # Generate HTML
    html = f'''<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Slivar Analysis Summary - {sample_id}</title>
    <style>
        body {{
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            margin: 0;
            padding: 20px;
            background: #f5f5f5;
        }}
        .container {{
            max-width: 1200px;
            margin: 0 auto;
            background: white;
            padding: 30px;
            border-radius: 8px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #333;
            border-bottom: 3px solid #2196F3;
            padding-bottom: 10px;
        }}
        h2 {{
            color: #2196F3;
            margin-top: 30px;
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
        }}
        th, td {{
            padding: 12px;
            text-align: left;
            border-bottom: 1px solid #ddd;
        }}
        th {{
            background: #2196F3;
            color: white;
        }}
        tr:hover {{
            background: #f5f5f5;
        }}
        .plp {{
            color: #d32f2f;
            font-weight: bold;
        }}
        .count {{
            font-size: 1.2em;
            font-weight: bold;
        }}
        .file-link {{
            color: #1976D2;
            text-decoration: none;
        }}
        .file-link:hover {{
            text-decoration: underline;
        }}
        .timestamp {{
            color: #666;
            font-size: 0.9em;
        }}
        .summary-box {{
            background: #e3f2fd;
            padding: 15px;
            border-radius: 5px;
            margin: 20px 0;
        }}
        .summary-item {{
            display: inline-block;
            margin: 10px 20px;
            text-align: center;
        }}
        .summary-value {{
            font-size: 2em;
            font-weight: bold;
            color: #1976D2;
        }}
        .summary-label {{
            font-size: 0.9em;
            color: #666;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>🧬 Slivar Analysis Summary</h1>
        <p>Sample ID: <strong>{sample_id}</strong></p>
        <p class="timestamp">Generated: {timestamp}</p>

        <div class="summary-box">
            <h3>Quick Summary</h3>
'''

    total_variants = sum(r['full_count'] for r in results)
    total_af_variants = sum(r['af_count'] for r in results)
    total_plp = sum(r['full_plp'] for r in results)
    total_af_plp = sum(r['af_plp'] for r in results)

    # 減少率の計算
    reduction_pct = 0
    if total_variants > 0:
        reduction_pct = round((total_variants - total_af_variants) * 100 / total_variants, 1)

    html += f'''
            <div class="summary-item">
                <div class="summary-value">{total_variants}</div>
                <div class="summary-label">AF前 (絞り込み前)</div>
            </div>
            <div class="summary-item">
                <div class="summary-value">{total_af_variants}</div>
                <div class="summary-label">AF後 (絞り込み後)</div>
            </div>
            <div class="summary-item">
                <div class="summary-value" style="color: #27ae60;">{reduction_pct}%</div>
                <div class="summary-label">減少率</div>
            </div>
            <div class="summary-item">
                <div class="summary-value" style="color: #d32f2f;">{total_af_plp}</div>
                <div class="summary-label">P/LP (AF後)</div>
            </div>
        </div>

        <h2>📊 Variant Counts by Inheritance</h2>
        <table>
            <tr>
                <th>Analysis Type</th>
                <th>AFフィルター前<br/>(絞り込み前)</th>
                <th>AFフィルター後<br/>(絞り込み後)</th>
                <th>P/LP (前)</th>
                <th>P/LP (後)</th>
                <th>Excel Files</th>
            </tr>
'''

    for r in results:
        excel_links = []
        if r['full_xlsx']:
            excel_links.append(f'<a class="file-link" href="file://{r["full_xlsx"]}">All</a>')
        if r['af_xlsx']:
            excel_links.append(f'<a class="file-link" href="file://{r["af_xlsx"]}">AF&lt;0.01</a>')
        excel_html = ' | '.join(excel_links) if excel_links else 'N/A'

        html += f'''
            <tr>
                <td><strong>{r['label']}</strong></td>
                <td class="count">{r['full_count']}</td>
                <td class="count">{r['af_count']}</td>
                <td class="plp">{r['full_plp']}</td>
                <td class="plp">{r['af_plp']}</td>
                <td>{excel_html}</td>
            </tr>
'''

    html += '''
        </table>

        <h2>📁 Output Files</h2>
        <ul>
'''

    for r in results:
        if r['full_xlsx']:
            html += f'            <li><a class="file-link" href="file://{r["full_xlsx"]}">{os.path.basename(r["full_xlsx"])}</a> - {r["label"]} (All variants)</li>\n'
        if r['af_xlsx']:
            html += f'            <li><a class="file-link" href="file://{r["af_xlsx"]}">{os.path.basename(r["af_xlsx"])}</a> - {r["label"]} (AF &lt; 0.01)</li>\n'

    html += '''
        </ul>

        <h2>ℹ️ Analysis Methods</h2>
        <ul>
            <li><strong>De novo</strong>: De novo variants - Present in proband but not in either parent</li>
            <li><strong>AR Homo</strong>: Autosomal Recessive Homozygous - Proband is homozygous, both parents are heterozygous carriers</li>
            <li><strong>Compound Het</strong>: Compound Heterozygous - Two different variants in the same gene, one from each parent</li>
            <li><strong>XL De novo</strong>: X-Linked De novo - De novo variants on the X chromosome</li>
            <li><strong>XL Recessive</strong>: X-Linked Recessive - Male proband hemizygous, mother is heterozygous carrier</li>
        </ul>

        <h2>🔧 Filter Settings</h2>
        <ul>
            <li>Allele Balance (Het): 0.15 - 0.85</li>
            <li>Allele Balance (Hom Alt): ≥ 0.75</li>
            <li>Minimum GQ: 20</li>
            <li>Minimum DP: 6</li>
            <li>AF filter: gnomAD &lt; 0.01 (1%)</li>
        </ul>
    </div>
</body>
</html>
'''

    return html


def main():
    if len(sys.argv) < 3:
        print("Usage: python generate_slivar_summary.py <sample_id> <slivar_dir> [output_html] [--singleton]")
        sys.exit(1)

    sample_id = sys.argv[1]
    slivar_dir = sys.argv[2]

    is_trio = '--singleton' not in sys.argv

    if len(sys.argv) >= 4 and not sys.argv[3].startswith('--'):
        output_html = sys.argv[3]
    else:
        output_html = os.path.join(slivar_dir, f'{sample_id}_slivar_summary.html')

    print(f"Generating Slivar summary for {sample_id}...")

    html = generate_html(sample_id, slivar_dir, is_trio)

    with open(output_html, 'w', encoding='utf-8') as f:
        f.write(html)

    print(f"Summary saved to: {output_html}")


if __name__ == '__main__':
    main()
