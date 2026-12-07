#!/usr/bin/env python3
"""
filter_mitochondrial_variants.py
VEP出力からミトコンドリア関連変異をフィルタリング

入力:
- VEP annotated VCF/TSV
- ミトコンドリア遺伝子リスト

出力:
- ミトコンドリア関連変異のみのVCF/TSV
- 統計サマリー

使い方:
  python3 filter_mitochondrial_variants.py -i input.vcf.gz -o output_mito.vcf.gz -g mitochondrial_genes_all.txt
"""

import argparse
import gzip
import sys
from pathlib import Path
from collections import defaultdict

# デフォルトパス
NGS_ROOT = Path("/home/user/NGS")
DB_DIR = NGS_ROOT / "work" / "mitochondrial_databases"


def load_mitochondrial_genes(gene_file):
    """ミトコンドリア遺伝子リストを読み込む"""
    genes = set()
    with open(gene_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                genes.add(line)
    return genes


def open_file(filename, mode='r'):
    """gzip対応ファイルオープン"""
    if filename.endswith('.gz'):
        return gzip.open(filename, mode + 't')
    else:
        return open(filename, mode)


def filter_vcf(input_vcf, output_vcf, mito_genes):
    """VCFファイルからミトコンドリア関連変異をフィルタ"""

    stats = {
        'total': 0,
        'mitochondrial': 0,
        'chr_mt': 0,
        'nuclear_mito_genes': 0,
    }

    with open_file(input_vcf, 'r') as fin, open_file(output_vcf, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                # ヘッダー行はそのまま出力
                fout.write(line)
                continue

            stats['total'] += 1

            # VCF行解析
            fields = line.strip().split('\t')
            chrom = fields[0]
            info = fields[7] if len(fields) > 7 else ""

            # mtDNA (chrM, chrMT, MT)の変異
            if chrom in ['chrM', 'chrMT', 'MT', 'M']:
                stats['chr_mt'] += 1
                stats['mitochondrial'] += 1
                fout.write(line)
                continue

            # INFOフィールドから遺伝子名を抽出（VEP形式）
            # CSQ=... または ANN=... 形式を想定
            genes_in_variant = set()

            # CSQ形式 (VEP)
            if 'CSQ=' in info:
                csq_start = info.find('CSQ=') + 4
                csq_end = info.find(';', csq_start)
                if csq_end == -1:
                    csq_end = len(info)
                csq_field = info[csq_start:csq_end]

                # 各CSQエントリから遺伝子名を抽出（4番目のフィールドと仮定）
                for entry in csq_field.split(','):
                    parts = entry.split('|')
                    if len(parts) > 3:
                        gene = parts[3]  # SYMBOL field
                        if gene:
                            genes_in_variant.add(gene)

            # GENE= フィールドもチェック
            if 'GENE=' in info:
                gene_start = info.find('GENE=') + 5
                gene_end = info.find(';', gene_start)
                if gene_end == -1:
                    gene_end = len(info)
                gene_field = info[gene_start:gene_end]
                genes_in_variant.add(gene_field)

            # ミトコンドリア遺伝子にヒットするかチェック
            if genes_in_variant & mito_genes:
                stats['nuclear_mito_genes'] += 1
                stats['mitochondrial'] += 1
                fout.write(line)

    return stats


def filter_tsv(input_tsv, output_tsv, mito_genes):
    """TSVファイルからミトコンドリア関連変異をフィルタ"""

    stats = {
        'total': 0,
        'mitochondrial': 0,
        'chr_mt': 0,
        'nuclear_mito_genes': 0,
    }

    with open_file(input_tsv, 'r') as fin, open_file(output_tsv, 'w') as fout:
        # ヘッダー行を処理
        header = fin.readline()
        fout.write(header)

        # カラムインデックスを取得
        columns = header.strip().split('\t')

        # 必要なカラムのインデックスを検索
        chrom_idx = None
        symbol_idx = None
        gene_idx = None

        for idx, col in enumerate(columns):
            col_lower = col.lower()
            if col_lower in ['#chrom', 'chrom', 'chr', 'chromosome']:
                chrom_idx = idx
            elif col_lower in ['symbol', 'gene_symbol', 'hgnc_symbol']:
                symbol_idx = idx
            elif col_lower in ['gene', 'gene_name', 'gene_id']:
                gene_idx = idx

        # データ行を処理
        for line in fin:
            stats['total'] += 1

            fields = line.strip().split('\t')

            # 染色体チェック
            if chrom_idx is not None and chrom_idx < len(fields):
                chrom = fields[chrom_idx]
                if chrom in ['chrM', 'chrMT', 'MT', 'M']:
                    stats['chr_mt'] += 1
                    stats['mitochondrial'] += 1
                    fout.write(line)
                    continue

            # 遺伝子名チェック
            gene_found = False
            if symbol_idx is not None and symbol_idx < len(fields):
                if fields[symbol_idx] in mito_genes:
                    gene_found = True

            if not gene_found and gene_idx is not None and gene_idx < len(fields):
                if fields[gene_idx] in mito_genes:
                    gene_found = True

            if gene_found:
                stats['nuclear_mito_genes'] += 1
                stats['mitochondrial'] += 1
                fout.write(line)

    return stats


def main():
    parser = argparse.ArgumentParser(
        description='VEP出力からミトコンドリア関連変異をフィルタリング'
    )
    parser.add_argument('-i', '--input', required=True,
                        help='入力VCF/TSVファイル (.gz対応)')
    parser.add_argument('-o', '--output', required=True,
                        help='出力VCF/TSVファイル (.gz対応)')
    parser.add_argument('-g', '--gene-list', default=None,
                        help='ミトコンドリア遺伝子リストファイル (デフォルト: mitochondrial_genes_all.txt)')
    parser.add_argument('--category', default='all',
                        choices=['all', 'oxphos', 'disease', 'metabolism', 'mtdna'],
                        help='遺伝子カテゴリ (デフォルト: all)')

    args = parser.parse_args()

    # 遺伝子リストファイルを決定
    if args.gene_list:
        gene_file = Path(args.gene_list)
    else:
        gene_file = DB_DIR / f"mitochondrial_genes_{args.category}.txt"

    if not gene_file.exists():
        print(f"エラー: 遺伝子リストファイルが見つかりません: {gene_file}", file=sys.stderr)
        sys.exit(1)

    # 遺伝子リスト読み込み
    print(f"遺伝子リスト読み込み: {gene_file}")
    mito_genes = load_mitochondrial_genes(gene_file)
    print(f"  ミトコンドリア遺伝子数: {len(mito_genes)}")

    # ファイルタイプを判定
    input_path = Path(args.input)
    if input_path.suffix == '.gz':
        base_suffix = input_path.stem.split('.')[-1]
    else:
        base_suffix = input_path.suffix[1:]

    print(f"\n入力ファイル: {args.input}")
    print(f"出力ファイル: {args.output}")
    print(f"ファイル形式: {base_suffix}")
    print("\nフィルタリング中...")

    # フィルタリング実行
    if base_suffix in ['vcf', 'vcf.gz']:
        stats = filter_vcf(args.input, args.output, mito_genes)
    elif base_suffix in ['tsv', 'txt', 'tsv.gz', 'txt.gz']:
        stats = filter_tsv(args.input, args.output, mito_genes)
    else:
        print(f"エラー: 未対応のファイル形式: {base_suffix}", file=sys.stderr)
        sys.exit(1)

    # 統計出力
    print("\n=== フィルタリング結果 ===")
    print(f"総変異数: {stats['total']:,}")
    print(f"ミトコンドリア関連変異数: {stats['mitochondrial']:,} ({stats['mitochondrial']/stats['total']*100:.2f}%)")
    print(f"  - mtDNA変異: {stats['chr_mt']:,}")
    print(f"  - 核ゲノムのミトコンドリア遺伝子変異: {stats['nuclear_mito_genes']:,}")
    print(f"\n出力完了: {args.output}")


if __name__ == "__main__":
    main()
