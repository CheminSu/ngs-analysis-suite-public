#!/usr/bin/env python3
"""
ミトコンドリアゲノム変異のMITOMAPアノテーション

使い方:
    python annotate_mtdna_with_mitomap.py \
        --vcf sample.vcf.gz \
        --mitomap mitomap_pathogenic.tsv \
        --output annotated_variants.tsv

機能:
    - mtDNA変異とMITOMAP病原性変異のマッチング
    - 疾患情報、病原性、臨床的意義の付加
    - HTMLレポート生成
"""

import sys
import gzip
import argparse
from pathlib import Path
from collections import defaultdict

def parse_mitomap(mitomap_file):
    """MITOMAPデータベースをパース"""
    pathogenic_variants = {}

    with open(mitomap_file, 'r') as f:
        header = f.readline().strip().split('\t')

        for line in f:
            fields = line.strip().split('\t')
            if len(fields) < 7:
                continue

            pos = int(fields[0])
            ref = fields[1]
            alt = fields[2]
            gene = fields[3]
            disease = fields[4]
            pathogenicity = fields[5]
            reference = fields[6]
            clinical_sig = fields[7] if len(fields) > 7 else ""

            key = (pos, ref, alt)
            pathogenic_variants[key] = {
                'gene': gene,
                'disease': disease,
                'pathogenicity': pathogenicity,
                'reference': reference,
                'clinical_significance': clinical_sig
            }

    return pathogenic_variants

def parse_vcf(vcf_file):
    """VCFファイルをパース"""
    variants = []

    open_func = gzip.open if vcf_file.endswith('.gz') else open
    mode = 'rt' if vcf_file.endswith('.gz') else 'r'

    with open_func(vcf_file, mode) as f:
        for line in f:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            chrom = fields[0]
            pos = int(fields[1])
            ref = fields[3]
            alt = fields[4]
            qual = fields[5]
            filter_field = fields[6]
            info = fields[7]

            # INFO フィールドからDP抽出
            dp = "."
            for item in info.split(';'):
                if item.startswith('DP='):
                    dp = item.split('=')[1]

            # Genotype情報
            format_field = fields[8] if len(fields) > 8 else ""
            sample_field = fields[9] if len(fields) > 9 else ""

            # ADフィールドを抽出（Allele Depth）
            ad = "."
            if format_field and sample_field:
                format_list = format_field.split(':')
                sample_list = sample_field.split(':')
                if 'AD' in format_list:
                    ad_idx = format_list.index('AD')
                    ad = sample_list[ad_idx]

            variants.append({
                'chrom': chrom,
                'pos': pos,
                'ref': ref,
                'alt': alt,
                'qual': qual,
                'filter': filter_field,
                'dp': dp,
                'ad': ad,
                'info': info
            })

    return variants

def annotate_variants(variants, pathogenic_db):
    """変異にMITOMAPアノテーションを付加"""
    annotated = []

    for var in variants:
        pos = var['pos']
        ref = var['ref']

        # 複数のALTアレルを処理
        alts = var['alt'].split(',')

        for alt in alts:
            key = (pos, ref, alt)

            annotation = {
                'chrom': var['chrom'],
                'pos': pos,
                'ref': ref,
                'alt': alt,
                'qual': var['qual'],
                'filter': var['filter'],
                'dp': var['dp'],
                'ad': var['ad']
            }

            # MITOMAPにマッチするか確認
            if key in pathogenic_db:
                match = pathogenic_db[key]
                annotation.update({
                    'gene': match['gene'],
                    'disease': match['disease'],
                    'pathogenicity': match['pathogenicity'],
                    'reference': match['reference'],
                    'clinical_significance': match['clinical_significance'],
                    'in_mitomap': 'YES'
                })
            else:
                # マッチしない場合
                annotation.update({
                    'gene': 'Unknown',
                    'disease': 'Not in MITOMAP',
                    'pathogenicity': 'Unknown',
                    'reference': '-',
                    'clinical_significance': '-',
                    'in_mitomap': 'NO'
                })

            annotated.append(annotation)

    return annotated

def write_tsv(annotated_variants, output_file):
    """TSV形式で出力"""
    header = [
        'Chrom', 'Position', 'Ref', 'Alt', 'Quality', 'Filter', 'Depth',
        'Allele_Depth', 'Gene', 'Disease', 'Pathogenicity', 'Reference',
        'Clinical_Significance', 'In_MITOMAP'
    ]

    with open(output_file, 'w') as f:
        f.write('\t'.join(header) + '\n')

        for var in annotated_variants:
            row = [
                var['chrom'],
                str(var['pos']),
                var['ref'],
                var['alt'],
                var['qual'],
                var['filter'],
                var['dp'],
                var['ad'],
                var['gene'],
                var['disease'],
                var['pathogenicity'],
                var['reference'],
                var['clinical_significance'],
                var['in_mitomap']
            ]
            f.write('\t'.join(row) + '\n')

def generate_html_report(annotated_variants, output_html):
    """HTMLレポート生成"""

    # 統計情報
    total_variants = len(annotated_variants)
    pathogenic_count = sum(1 for v in annotated_variants if v['pathogenicity'] == 'Pathogenic')
    likely_pathogenic_count = sum(1 for v in annotated_variants if v['pathogenicity'] == 'Likely Pathogenic')
    in_mitomap_count = sum(1 for v in annotated_variants if v['in_mitomap'] == 'YES')

    # 疾患ごとの集計
    disease_counts = defaultdict(int)
    for v in annotated_variants:
        if v['in_mitomap'] == 'YES':
            disease_counts[v['disease']] += 1

    # 遺伝子ごとの集計
    gene_counts = defaultdict(int)
    for v in annotated_variants:
        if v['in_mitomap'] == 'YES':
            gene_counts[v['gene']] += 1

    html_content = f"""<!DOCTYPE html>
<html>
<head>
    <title>mtDNA MITOMAP Annotation Report</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 20px; }}
        h1 {{ color: #2c3e50; }}
        h2 {{ color: #34495e; border-bottom: 2px solid #e74c3c; }}
        table {{ border-collapse: collapse; width: 100%; margin: 20px 0; }}
        th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
        th {{ background-color: #e74c3c; color: white; }}
        .metric {{ background-color: #ecf0f1; padding: 10px; margin: 10px 0; border-radius: 5px; }}
        .pathogenic {{ background-color: #ffe5e5; border-left: 4px solid #e74c3c; }}
        .likely-pathogenic {{ background-color: #fff3e5; border-left: 4px solid #f39c12; }}
        .benign {{ background-color: #e5ffe5; border-left: 4px solid #27ae60; }}
        .summary-box {{ display: inline-block; width: 200px; margin: 10px; padding: 15px;
                        background: #3498db; color: white; border-radius: 10px; text-align: center; }}
    </style>
</head>
<body>
    <h1>ミトコンドリアゲノム MITOMAP アノテーションレポート</h1>

    <div class="metric">
        <h3>解析サマリー</h3>
        <div class="summary-box">
            <h2>{total_variants}</h2>
            <p>Total Variants</p>
        </div>
        <div class="summary-box" style="background: #e74c3c;">
            <h2>{pathogenic_count}</h2>
            <p>Pathogenic</p>
        </div>
        <div class="summary-box" style="background: #f39c12;">
            <h2>{likely_pathogenic_count}</h2>
            <p>Likely Pathogenic</p>
        </div>
        <div class="summary-box" style="background: #27ae60;">
            <h2>{in_mitomap_count}</h2>
            <p>In MITOMAP</p>
        </div>
    </div>

    <h2>疾患別サマリー</h2>
    <div class="metric">
        <table>
            <tr><th>疾患名</th><th>変異数</th></tr>
"""

    for disease, count in sorted(disease_counts.items(), key=lambda x: x[1], reverse=True):
        html_content += f"            <tr><td>{disease}</td><td>{count}</td></tr>\n"

    html_content += """        </table>
    </div>

    <h2>遺伝子別サマリー</h2>
    <div class="metric">
        <table>
            <tr><th>遺伝子</th><th>変異数</th></tr>
"""

    for gene, count in sorted(gene_counts.items(), key=lambda x: x[1], reverse=True):
        html_content += f"            <tr><td>{gene}</td><td>{count}</td></tr>\n"

    html_content += """        </table>
    </div>

    <h2>病原性変異の詳細</h2>
    <table>
        <tr>
            <th>Position</th>
            <th>Ref</th>
            <th>Alt</th>
            <th>Gene</th>
            <th>Disease</th>
            <th>Pathogenicity</th>
            <th>Clinical Significance</th>
        </tr>
"""

    # 病原性変異のみを表示
    pathogenic_variants = [v for v in annotated_variants if v['in_mitomap'] == 'YES']
    pathogenic_variants.sort(key=lambda x: x['pos'])

    for var in pathogenic_variants:
        css_class = ""
        if var['pathogenicity'] == 'Pathogenic':
            css_class = "pathogenic"
        elif var['pathogenicity'] == 'Likely Pathogenic':
            css_class = "likely-pathogenic"
        else:
            css_class = "benign"

        html_content += f"""        <tr class="{css_class}">
            <td>{var['pos']}</td>
            <td>{var['ref']}</td>
            <td>{var['alt']}</td>
            <td>{var['gene']}</td>
            <td>{var['disease']}</td>
            <td>{var['pathogenicity']}</td>
            <td>{var['clinical_significance']}</td>
        </tr>
"""

    html_content += """    </table>

    <h2>全変異リスト</h2>
    <table>
        <tr>
            <th>Position</th>
            <th>Ref</th>
            <th>Alt</th>
            <th>Quality</th>
            <th>Depth</th>
            <th>Gene</th>
            <th>Disease</th>
            <th>In MITOMAP</th>
        </tr>
"""

    for var in sorted(annotated_variants, key=lambda x: x['pos']):
        html_content += f"""        <tr>
            <td>{var['pos']}</td>
            <td>{var['ref']}</td>
            <td>{var['alt']}</td>
            <td>{var['qual']}</td>
            <td>{var['dp']}</td>
            <td>{var['gene']}</td>
            <td>{var['disease']}</td>
            <td>{var['in_mitomap']}</td>
        </tr>
"""

    html_content += """    </table>

    <h2>ミトコンドリア病について</h2>
    <div class="metric">
        <h3>主要なミトコンドリア病</h3>
        <ul>
            <li><strong>MELAS</strong>: Mitochondrial Encephalopathy, Lactic Acidosis, and Stroke-like episodes</li>
            <li><strong>MERRF</strong>: Myoclonic Epilepsy with Ragged-Red Fibers</li>
            <li><strong>LHON</strong>: Leber Hereditary Optic Neuropathy</li>
            <li><strong>NARP</strong>: Neuropathy, Ataxia, and Retinitis Pigmentosa</li>
            <li><strong>Leigh syndrome</strong>: Subacute necrotizing encephalomyelopathy</li>
            <li><strong>CPEO</strong>: Chronic Progressive External Ophthalmoplegia</li>
        </ul>
    </div>

    <h2>参考データベース</h2>
    <ul>
        <li><a href="https://www.mitomap.org/">MITOMAP</a> - ミトコンドリアゲノム変異データベース</li>
        <li><a href="https://www.ncbi.nlm.nih.gov/clinvar/">ClinVar</a> - 臨床的に重要な変異</li>
        <li><a href="https://mitimpact.css-mendel.it/">MitImpact</a> - mtDNA変異の病原性予測</li>
    </ul>

    <p><em>Generated: """ + f"{Path(output_html).name}" + """</em></p>
</body>
</html>
"""

    with open(output_html, 'w') as f:
        f.write(html_content)

def main():
    parser = argparse.ArgumentParser(
        description='Annotate mtDNA variants with MITOMAP database'
    )
    parser.add_argument('--vcf', required=True, help='Input VCF file (can be gzipped)')
    parser.add_argument('--mitomap', required=True, help='MITOMAP pathogenic variants TSV')
    parser.add_argument('--output', required=True, help='Output annotated TSV file')
    parser.add_argument('--html', help='Output HTML report (optional)')

    args = parser.parse_args()

    print("=" * 60)
    print("  mtDNA MITOMAP Annotation Pipeline")
    print("=" * 60)
    print(f"VCF: {args.vcf}")
    print(f"MITOMAP: {args.mitomap}")
    print(f"Output: {args.output}")
    if args.html:
        print(f"HTML: {args.html}")
    print("=" * 60)

    # MITOMAPデータベースをロード
    print("\n[1/4] Loading MITOMAP database...")
    pathogenic_db = parse_mitomap(args.mitomap)
    print(f"Loaded {len(pathogenic_db)} pathogenic variants")

    # VCFをパース
    print("\n[2/4] Parsing VCF file...")
    variants = parse_vcf(args.vcf)
    print(f"Found {len(variants)} variants")

    # アノテーション
    print("\n[3/4] Annotating variants...")
    annotated = annotate_variants(variants, pathogenic_db)
    print(f"Annotated {len(annotated)} variant entries")

    # 統計
    in_mitomap = sum(1 for v in annotated if v['in_mitomap'] == 'YES')
    pathogenic = sum(1 for v in annotated if v['pathogenicity'] == 'Pathogenic')
    likely_pathogenic = sum(1 for v in annotated if v['pathogenicity'] == 'Likely Pathogenic')

    print(f"\nResults:")
    print(f"  - In MITOMAP: {in_mitomap}")
    print(f"  - Pathogenic: {pathogenic}")
    print(f"  - Likely Pathogenic: {likely_pathogenic}")

    # TSV出力
    print("\n[4/4] Writing output files...")
    write_tsv(annotated, args.output)
    print(f"TSV output: {args.output}")

    # HTML出力
    if args.html:
        generate_html_report(annotated, args.html)
        print(f"HTML report: {args.html}")

    print("\n" + "=" * 60)
    print("  Annotation Complete!")
    print("=" * 60)

if __name__ == '__main__':
    main()
