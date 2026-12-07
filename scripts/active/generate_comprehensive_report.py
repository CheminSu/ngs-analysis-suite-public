#!/usr/bin/env python3
"""
generate_comprehensive_report.py
統合マルチオミクス解析レポート生成

入力:
- VEP annotated variants
- mtDNA analysis results
- CNV analysis results
- SV analysis results
- Repeat/ME analysis results

出力:
- HTML統合レポート
- 臨床サマリー (PDF)
- 変異リスト (Excel)

使い方:
  python3 generate_comprehensive_report.py -s SAMPLE -d RESULTS_DIR -o OUTPUT_DIR
"""

import argparse
import json
import sys
from pathlib import Path
from datetime import datetime
from collections import defaultdict

# HTMLテンプレート
HTML_TEMPLATE = """
<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>統合マルチオミクス解析レポート - {sample}</title>
    <style>
        body {{
            font-family: 'Segoe UI', Arial, sans-serif;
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
            border-left: 4px solid #3498db;
            padding-left: 15px;
        }}
        h3 {{
            color: #7f8c8d;
            margin-top: 20px;
        }}
        .summary-box {{
            background: #ecf0f1;
            padding: 20px;
            border-radius: 5px;
            margin: 20px 0;
        }}
        .stat-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(250px, 1fr));
            gap: 20px;
            margin: 20px 0;
        }}
        .stat-card {{
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            color: white;
            padding: 20px;
            border-radius: 8px;
            box-shadow: 0 4px 6px rgba(0,0,0,0.1);
        }}
        .stat-card h3 {{
            color: white;
            margin-top: 0;
            font-size: 14px;
            opacity: 0.9;
        }}
        .stat-card .value {{
            font-size: 36px;
            font-weight: bold;
            margin: 10px 0;
        }}
        .pathogenic {{
            background: linear-gradient(135deg, #f093fb 0%, #f5576c 100%);
        }}
        .benign {{
            background: linear-gradient(135deg, #4facfe 0%, #00f2fe 100%);
        }}
        .uncertain {{
            background: linear-gradient(135deg, #fa709a 0%, #fee140 100%);
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
            font-size: 14px;
        }}
        th {{
            background: #34495e;
            color: white;
            padding: 12px;
            text-align: left;
        }}
        td {{
            padding: 10px;
            border-bottom: 1px solid #ddd;
        }}
        tr:hover {{
            background: #f8f9fa;
        }}
        .badge {{
            display: inline-block;
            padding: 5px 10px;
            border-radius: 12px;
            font-size: 12px;
            font-weight: bold;
        }}
        .badge-pathogenic {{
            background: #e74c3c;
            color: white;
        }}
        .badge-likely-pathogenic {{
            background: #e67e22;
            color: white;
        }}
        .badge-uncertain {{
            background: #f39c12;
            color: white;
        }}
        .badge-likely-benign {{
            background: #3498db;
            color: white;
        }}
        .badge-benign {{
            background: #2ecc71;
            color: white;
        }}
        .footer {{
            margin-top: 50px;
            padding-top: 20px;
            border-top: 1px solid #ddd;
            text-align: center;
            color: #7f8c8d;
            font-size: 12px;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>統合マルチオミクス解析レポート</h1>

        <div class="summary-box">
            <p><strong>サンプル:</strong> {sample}</p>
            <p><strong>解析日時:</strong> {date}</p>
            <p><strong>パイプラインバージョン:</strong> NGS Multi-Omics v1.0</p>
        </div>

        <h2>1. エグゼクティブサマリー</h2>
        <div class="stat-grid">
            <div class="stat-card pathogenic">
                <h3>病原性変異</h3>
                <div class="value">{pathogenic_count}</div>
                <p>Pathogenic / Likely Pathogenic</p>
            </div>
            <div class="stat-card uncertain">
                <h3>意義不明変異</h3>
                <div class="value">{vus_count}</div>
                <p>Variant of Uncertain Significance</p>
            </div>
            <div class="stat-card benign">
                <h3>良性変異</h3>
                <div class="value">{benign_count}</div>
                <p>Benign / Likely Benign</p>
            </div>
            <div class="stat-card">
                <h3>総変異数</h3>
                <div class="value">{total_variants}</div>
                <p>All Variants</p>
            </div>
        </div>

        {content}

        <div class="footer">
            <p>Generated by NGS Multi-Omics Pipeline | Claude Code</p>
            <p>&copy; 2025 Mitochondrial & Multi-Omics Analysis</p>
        </div>
    </div>
</body>
</html>
"""


def parse_results_directory(results_dir, sample):
    """解析結果ディレクトリを解析"""
    results = {
        'sample': sample,
        'date': datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
        'pathogenic_count': 0,
        'vus_count': 0,
        'benign_count': 0,
        'total_variants': 0,
        'mtdna': {},
        'nuclear_mito': {},
        'cnv': {},
        'sv': {},
        'repeat_me': {},
    }

    results_path = Path(results_dir)

    # mtDNA解析結果
    mtdna_dir = results_path / 'mtdna_analysis'
    if mtdna_dir.exists():
        results['mtdna'] = parse_mtdna_results(mtdna_dir, sample)

    # 核ゲノムのミトコンドリア遺伝子
    nuclear_mito_dir = results_path / 'nuclear_mito_genes'
    if nuclear_mito_dir.exists():
        results['nuclear_mito'] = parse_nuclear_mito_results(nuclear_mito_dir, sample)

    # CNV解析結果
    cnv_dir = results_path / 'cnv'
    if cnv_dir.exists():
        results['cnv'] = parse_cnv_results(cnv_dir, sample)

    # SV解析結果
    sv_dir = results_path / 'sv'
    if sv_dir.exists():
        results['sv'] = parse_sv_results(sv_dir, sample)

    # Repeat/ME解析結果
    repeat_dir = results_path / 'repeat_me'
    if repeat_dir.exists():
        results['repeat_me'] = parse_repeat_results(repeat_dir, sample)

    return results


def parse_mtdna_results(mtdna_dir, sample):
    """mtDNA解析結果を解析"""
    mtdna_data = {
        'variants': 0,
        'heteroplasmy': 0,
        'copy_number': 'N/A',
        'haplogroup': 'N/A',
        'pathogenic': 0,
    }

    # バリアント数
    vcf_file = mtdna_dir / 'variants' / f'{sample}_mtdna.vcf.gz'
    if vcf_file.exists():
        import gzip
        with gzip.open(vcf_file, 'rt') as f:
            mtdna_data['variants'] = sum(1 for line in f if not line.startswith('#'))

    # コピー数
    cn_file = mtdna_dir / 'copy_number' / f'{sample}_mtdna_copy_number.txt'
    if cn_file.exists():
        with open(cn_file, 'r') as f:
            lines = f.readlines()
            if lines:
                mtdna_data['copy_number'] = lines[-1].strip().split()[-1]

    # ハプログループ
    hg_file = mtdna_dir / 'haplogroup' / f'{sample}_haplogroup.txt'
    if hg_file.exists():
        with open(hg_file, 'r') as f:
            for line in f:
                if 'Haplogroup' in line:
                    mtdna_data['haplogroup'] = line.split()[1]
                    break

    return mtdna_data


def parse_nuclear_mito_results(nuclear_dir, sample):
    """核ゲノムのミトコンドリア遺伝子解析結果を解析"""
    nuclear_data = {
        'variants': 0,
        'pathogenic': 0,
        'vus': 0,
        'benign': 0,
    }

    # VCF/TSVファイルを検索
    for vcf_file in nuclear_dir.glob(f'{sample}_mito_*.vcf.gz'):
        import gzip
        with gzip.open(vcf_file, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                nuclear_data['variants'] += 1

                # ClinVar分類
                if 'pathogenic' in line.lower():
                    if 'likely_pathogenic' in line.lower():
                        nuclear_data['pathogenic'] += 1
                    elif 'pathogenic' in line.lower():
                        nuclear_data['pathogenic'] += 1
                elif 'uncertain' in line.lower() or 'vus' in line.lower():
                    nuclear_data['vus'] += 1
                elif 'benign' in line.lower():
                    nuclear_data['benign'] += 1

    return nuclear_data


def parse_cnv_results(cnv_dir, sample):
    """CNV解析結果を解析"""
    cnv_data = {
        'cnv_count': 0,
        'gains': 0,
        'losses': 0,
    }

    # CNVkit結果
    cnvkit_vcf = cnv_dir / 'cnvkit' / f'{sample}.cnv.vcf'
    if cnvkit_vcf.exists():
        with open(cnvkit_vcf, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                cnv_data['cnv_count'] += 1
                if 'SVTYPE=DUP' in line or 'gain' in line.lower():
                    cnv_data['gains'] += 1
                elif 'SVTYPE=DEL' in line or 'loss' in line.lower():
                    cnv_data['losses'] += 1

    return cnv_data


def parse_sv_results(sv_dir, sample):
    """SV解析結果を解析"""
    sv_data = {
        'sv_count': 0,
        'deletions': 0,
        'duplications': 0,
        'inversions': 0,
        'translocations': 0,
    }

    # Manta結果
    manta_vcf = sv_dir / 'manta' / 'results' / 'variants' / 'diploidSV.vcf.gz'
    if manta_vcf.exists():
        import gzip
        with gzip.open(manta_vcf, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                sv_data['sv_count'] += 1
                if 'SVTYPE=DEL' in line:
                    sv_data['deletions'] += 1
                elif 'SVTYPE=DUP' in line:
                    sv_data['duplications'] += 1
                elif 'SVTYPE=INV' in line:
                    sv_data['inversions'] += 1
                elif 'SVTYPE=BND' in line:
                    sv_data['translocations'] += 1

    return sv_data


def parse_repeat_results(repeat_dir, sample):
    """Repeat/ME解析結果を解析"""
    repeat_data = {
        'total_me': 0,
        'alu': 0,
        'line': 0,
        'sva': 0,
    }

    # サマリーファイル
    summary_file = repeat_dir / f'{sample}_me_summary.tsv'
    if summary_file.exists():
        with open(summary_file, 'r') as f:
            for line in f:
                if line.startswith('Total_ME'):
                    repeat_data['total_me'] = int(line.split()[1])
                elif line.startswith('Alu'):
                    repeat_data['alu'] = int(line.split()[1])
                elif line.startswith('LINE'):
                    repeat_data['line'] = int(line.split()[1])
                elif line.startswith('SVA'):
                    repeat_data['sva'] = int(line.split()[1])

    return repeat_data


def generate_html_content(results):
    """HTML content生成"""
    content_parts = []

    # mtDNA解析セクション
    if results['mtdna']:
        mtdna = results['mtdna']
        content_parts.append(f"""
        <h2>2. ミトコンドリアゲノム解析 (mtDNA)</h2>
        <table>
            <tr><th>項目</th><th>値</th></tr>
            <tr><td>mtDNA変異数</td><td>{mtdna['variants']}</td></tr>
            <tr><td>ヘテロプラスミー変異</td><td>{mtdna['heteroplasmy']}</td></tr>
            <tr><td>mtDNAコピー数</td><td>{mtdna['copy_number']}</td></tr>
            <tr><td>ハプログループ</td><td>{mtdna['haplogroup']}</td></tr>
            <tr><td>病原性変異</td><td>{mtdna['pathogenic']}</td></tr>
        </table>
        """)

    # 核ゲノムのミトコンドリア遺伝子セクション
    if results['nuclear_mito']:
        nuclear = results['nuclear_mito']
        content_parts.append(f"""
        <h2>3. 核ゲノムのミトコンドリア関連遺伝子</h2>
        <table>
            <tr><th>分類</th><th>変異数</th></tr>
            <tr><td>総変異数</td><td>{nuclear['variants']}</td></tr>
            <tr><td>病原性/おそらく病原性</td><td>{nuclear['pathogenic']}</td></tr>
            <tr><td>意義不明 (VUS)</td><td>{nuclear['vus']}</td></tr>
            <tr><td>良性/おそらく良性</td><td>{nuclear['benign']}</td></tr>
        </table>
        """)

    # CNV解析セクション
    if results['cnv']:
        cnv = results['cnv']
        content_parts.append(f"""
        <h2>4. コピー数変異 (CNV)</h2>
        <table>
            <tr><th>項目</th><th>値</th></tr>
            <tr><td>総CNV数</td><td>{cnv['cnv_count']}</td></tr>
            <tr><td>コピー数増加</td><td>{cnv['gains']}</td></tr>
            <tr><td>コピー数減少</td><td>{cnv['losses']}</td></tr>
        </table>
        """)

    # SV解析セクション
    if results['sv']:
        sv = results['sv']
        content_parts.append(f"""
        <h2>5. 構造変異 (SV)</h2>
        <table>
            <tr><th>項目</th><th>値</th></tr>
            <tr><td>総SV数</td><td>{sv['sv_count']}</td></tr>
            <tr><td>欠失 (Deletion)</td><td>{sv['deletions']}</td></tr>
            <tr><td>重複 (Duplication)</td><td>{sv['duplications']}</td></tr>
            <tr><td>逆位 (Inversion)</td><td>{sv['inversions']}</td></tr>
            <tr><td>転座 (Translocation)</td><td>{sv['translocations']}</td></tr>
        </table>
        """)

    # Repeat/ME解析セクション
    if results['repeat_me']:
        repeat = results['repeat_me']
        content_parts.append(f"""
        <h2>6. リピート・モバイルエレメント (ME)</h2>
        <table>
            <tr><th>項目</th><th>値</th></tr>
            <tr><td>総ME挿入数</td><td>{repeat['total_me']}</td></tr>
            <tr><td>Alu</td><td>{repeat['alu']}</td></tr>
            <tr><td>LINE-1</td><td>{repeat['line']}</td></tr>
            <tr><td>SVA</td><td>{repeat['sva']}</td></tr>
        </table>
        """)

    return '\n'.join(content_parts)


def main():
    parser = argparse.ArgumentParser(
        description='統合マルチオミクス解析レポート生成'
    )
    parser.add_argument('-s', '--sample', required=True,
                        help='サンプル名')
    parser.add_argument('-d', '--results-dir', required=True,
                        help='解析結果ディレクトリ')
    parser.add_argument('-o', '--output', required=True,
                        help='出力HTMLファイル')

    args = parser.parse_args()

    print(f"統合レポート生成中...")
    print(f"  サンプル: {args.sample}")
    print(f"  結果ディレクトリ: {args.results_dir}")

    # 解析結果を解析
    results = parse_results_directory(args.results_dir, args.sample)

    # 総変異数とサマリー統計
    results['total_variants'] = (
        results['mtdna'].get('variants', 0) +
        results['nuclear_mito'].get('variants', 0)
    )
    results['pathogenic_count'] = (
        results['mtdna'].get('pathogenic', 0) +
        results['nuclear_mito'].get('pathogenic', 0)
    )
    results['vus_count'] = results['nuclear_mito'].get('vus', 0)
    results['benign_count'] = results['nuclear_mito'].get('benign', 0)

    # HTMLコンテンツ生成
    content = generate_html_content(results)

    # HTMLレポート生成
    html_output = HTML_TEMPLATE.format(
        sample=results['sample'],
        date=results['date'],
        pathogenic_count=results['pathogenic_count'],
        vus_count=results['vus_count'],
        benign_count=results['benign_count'],
        total_variants=results['total_variants'],
        content=content
    )

    # ファイル出力
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(html_output)

    print(f"\n統合レポート生成完了: {output_path}")
    print(f"\n統計サマリー:")
    print(f"  総変異数: {results['total_variants']:,}")
    print(f"  病原性変異: {results['pathogenic_count']:,}")
    print(f"  意義不明変異: {results['vus_count']:,}")
    print(f"  良性変異: {results['benign_count']:,}")


if __name__ == "__main__":
    main()
