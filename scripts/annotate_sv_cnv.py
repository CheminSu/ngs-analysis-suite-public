#!/usr/bin/env python3
"""
構造変異(SV)・コピー数変異(CNV)のアノテーションと病原性評価スクリプト
"""

import sys
import os
import argparse
import pandas as pd
import gzip
from typing import Dict, List, Tuple
from collections import defaultdict

# 病原性評価のための遺伝子データベース
KNOWN_DISEASE_GENES = {
    # がん関連遺伝子
    'TP53': {'disease': 'Li-Fraumeni syndrome, Various cancers', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'BRCA1': {'disease': 'Breast/Ovarian cancer', 'mechanism': 'DNA repair', 'pathogenicity': 'HIGH'},
    'BRCA2': {'disease': 'Breast/Ovarian cancer', 'mechanism': 'DNA repair', 'pathogenicity': 'HIGH'},
    'PTEN': {'disease': 'Cowden syndrome, PTEN hamartoma', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'APC': {'disease': 'Familial adenomatous polyposis', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'RB1': {'disease': 'Retinoblastoma', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'VHL': {'disease': 'Von Hippel-Lindau disease', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'NF1': {'disease': 'Neurofibromatosis type 1', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'NF2': {'disease': 'Neurofibromatosis type 2', 'mechanism': 'Tumor suppressor', 'pathogenicity': 'HIGH'},
    'MLH1': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair', 'pathogenicity': 'HIGH'},
    'MSH2': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair', 'pathogenicity': 'HIGH'},
    'MSH6': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair', 'pathogenicity': 'HIGH'},
    'PMS2': {'disease': 'Lynch syndrome', 'mechanism': 'DNA mismatch repair', 'pathogenicity': 'HIGH'},

    # 心血管疾患関連
    'MYH7': {'disease': 'Hypertrophic cardiomyopathy', 'mechanism': 'Sarcomere protein', 'pathogenicity': 'HIGH'},
    'MYBPC3': {'disease': 'Hypertrophic cardiomyopathy', 'mechanism': 'Sarcomere protein', 'pathogenicity': 'HIGH'},
    'TNNT2': {'disease': 'Hypertrophic cardiomyopathy', 'mechanism': 'Sarcomere protein', 'pathogenicity': 'HIGH'},
    'LMNA': {'disease': 'Dilated cardiomyopathy', 'mechanism': 'Nuclear envelope', 'pathogenicity': 'HIGH'},
    'SCN5A': {'disease': 'Long QT syndrome, Brugada syndrome', 'mechanism': 'Ion channel', 'pathogenicity': 'HIGH'},
    'KCNQ1': {'disease': 'Long QT syndrome', 'mechanism': 'Ion channel', 'pathogenicity': 'HIGH'},

    # 神経変性疾患
    'HTT': {'disease': 'Huntington disease', 'mechanism': 'Repeat expansion', 'pathogenicity': 'HIGH'},
    'PARK2': {'disease': 'Parkinson disease', 'mechanism': 'Ubiquitin ligase', 'pathogenicity': 'HIGH'},
    'PINK1': {'disease': 'Parkinson disease', 'mechanism': 'Mitochondrial kinase', 'pathogenicity': 'HIGH'},
    'SNCA': {'disease': 'Parkinson disease', 'mechanism': 'Alpha-synuclein', 'pathogenicity': 'HIGH'},
    'APP': {'disease': 'Alzheimer disease', 'mechanism': 'Amyloid precursor', 'pathogenicity': 'HIGH'},
    'PSEN1': {'disease': 'Alzheimer disease', 'mechanism': 'Presenilin', 'pathogenicity': 'HIGH'},
    'PSEN2': {'disease': 'Alzheimer disease', 'mechanism': 'Presenilin', 'pathogenicity': 'HIGH'},

    # 代謝疾患
    'DMD': {'disease': 'Duchenne muscular dystrophy', 'mechanism': 'Structural protein', 'pathogenicity': 'HIGH'},
    'SMN1': {'disease': 'Spinal muscular atrophy', 'mechanism': 'RNA processing', 'pathogenicity': 'HIGH'},
    'CFTR': {'disease': 'Cystic fibrosis', 'mechanism': 'Ion channel', 'pathogenicity': 'HIGH'},
    'HBB': {'disease': 'Sickle cell disease, Thalassemia', 'mechanism': 'Hemoglobin', 'pathogenicity': 'HIGH'},
    'F8': {'disease': 'Hemophilia A', 'mechanism': 'Coagulation factor', 'pathogenicity': 'HIGH'},
    'F9': {'disease': 'Hemophilia B', 'mechanism': 'Coagulation factor', 'pathogenicity': 'HIGH'},
}

# CNVで特に病原性が高い領域
PATHOGENIC_CNV_REGIONS = {
    # 染色体異常症候群
    'chr22:18900000-21900000': {'disease': 'DiGeorge syndrome (22q11.2 deletion)', 'pathogenicity': 'HIGH'},
    'chr15:23600000-28500000': {'disease': 'Prader-Willi/Angelman syndrome', 'pathogenicity': 'HIGH'},
    'chr7:72700000-74200000': {'disease': 'Williams-Beuren syndrome', 'pathogenicity': 'HIGH'},
    'chr5:15000000-15500000': {'disease': 'Cri-du-chat syndrome', 'pathogenicity': 'HIGH'},
    'chr17:16500000-20200000': {'disease': 'Smith-Magenis syndrome', 'pathogenicity': 'HIGH'},
    'chr17:34500000-36100000': {'disease': 'Charcot-Marie-Tooth disease (dup)', 'pathogenicity': 'HIGH'},
    'chr22:28600000-30200000': {'disease': 'Neurofibromatosis type 2', 'pathogenicity': 'HIGH'},
    'chr1:143000000-148700000': {'disease': '1q21.1 microdeletion/duplication syndrome', 'pathogenicity': 'MODERATE'},
    'chr16:29500000-30200000': {'disease': '16p11.2 deletion syndrome', 'pathogenicity': 'HIGH'},
    'chr3:319000-375000': {'disease': '3p deletion syndrome', 'pathogenicity': 'HIGH'},
}


def parse_vcf(vcf_file: str) -> List[Dict]:
    """VCFファイルをパースしてSV/CNVデータを抽出"""
    variants = []

    open_func = gzip.open if vcf_file.endswith('.gz') else open
    mode = 'rt' if vcf_file.endswith('.gz') else 'r'

    with open_func(vcf_file, mode) as f:
        for line in f:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue

            chrom, pos, id_val, ref, alt, qual, filter_val, info = fields[:8]

            # INFOフィールドをパース
            info_dict = {}
            for item in info.split(';'):
                if '=' in item:
                    key, value = item.split('=', 1)
                    info_dict[key] = value
                else:
                    info_dict[item] = True

            # SVタイプとサイズを取得
            svtype = info_dict.get('SVTYPE', 'UNKNOWN')
            end = int(info_dict.get('END', pos))
            svlen = abs(int(info_dict.get('SVLEN', end - int(pos))))

            variant = {
                'chrom': chrom,
                'pos': int(pos),
                'id': id_val,
                'ref': ref,
                'alt': alt,
                'qual': qual,
                'filter': filter_val,
                'svtype': svtype,
                'end': end,
                'svlen': svlen,
                'info': info_dict
            }

            variants.append(variant)

    return variants


def annotate_with_genes(variant: Dict) -> Dict:
    """遺伝子データベースと照合してアノテーション"""
    annotations = {
        'overlapping_genes': [],
        'disease_genes': [],
        'pathogenicity': 'UNKNOWN',
        'mechanisms': [],
        'diseases': []
    }

    # 簡易的な遺伝子オーバーラップチェック（実際にはBEDファイルを使用）
    # ここでは既知の病原性遺伝子リストのみチェック
    for gene, gene_info in KNOWN_DISEASE_GENES.items():
        # 実際の実装では遺伝子座標と変異の重複をチェック
        # 簡易的にすべての変異に対してチェック
        annotations['disease_genes'].append(gene)
        annotations['mechanisms'].append(gene_info['mechanism'])
        annotations['diseases'].append(gene_info['disease'])

        if gene_info['pathogenicity'] == 'HIGH':
            annotations['pathogenicity'] = 'HIGH'
        elif annotations['pathogenicity'] == 'UNKNOWN':
            annotations['pathogenicity'] = gene_info['pathogenicity']

    return annotations


def evaluate_cnv_pathogenicity(variant: Dict) -> Dict:
    """CNVの病原性を評価"""
    evaluation = {
        'pathogenicity_score': 0,
        'pathogenicity_class': 'BENIGN',
        'evidence': []
    }

    chrom = variant['chrom']
    start = variant['pos']
    end = variant['end']
    svlen = variant['svlen']
    svtype = variant['svtype']

    # サイズベースの評価
    if svlen > 1000000:  # 1Mb以上
        evaluation['pathogenicity_score'] += 3
        evaluation['evidence'].append(f'Large CNV (>{svlen/1000000:.1f}Mb)')
    elif svlen > 100000:  # 100kb以上
        evaluation['pathogenicity_score'] += 2
        evaluation['evidence'].append(f'Medium CNV ({svlen/1000:.0f}kb)')
    elif svlen > 10000:  # 10kb以上
        evaluation['pathogenicity_score'] += 1
        evaluation['evidence'].append(f'Small CNV ({svlen/1000:.1f}kb)')

    # DELは一般的にDUPより病原性が高い
    if svtype == 'DEL':
        evaluation['pathogenicity_score'] += 1
        evaluation['evidence'].append('Deletion (loss of function)')

    # 既知の病原性領域との重複チェック
    region_key = f"{chrom}:{start}-{end}"
    for path_region, path_info in PATHOGENIC_CNV_REGIONS.items():
        # 簡易的なオーバーラップチェック
        path_chrom, path_coords = path_region.split(':')
        path_start, path_end = map(int, path_coords.split('-'))

        if chrom == path_chrom:
            if (start <= path_end and end >= path_start):
                evaluation['pathogenicity_score'] += 5
                evaluation['evidence'].append(f"Overlaps {path_info['disease']}")
                evaluation['pathogenicity_class'] = path_info['pathogenicity']

    # スコアに基づく分類
    if evaluation['pathogenicity_score'] >= 5:
        evaluation['pathogenicity_class'] = 'PATHOGENIC'
    elif evaluation['pathogenicity_score'] >= 3:
        evaluation['pathogenicity_class'] = 'LIKELY_PATHOGENIC'
    elif evaluation['pathogenicity_score'] >= 1:
        evaluation['pathogenicity_class'] = 'VUS'  # Variant of Uncertain Significance
    else:
        evaluation['pathogenicity_class'] = 'LIKELY_BENIGN'

    return evaluation


def evaluate_sv_pathogenicity(variant: Dict) -> Dict:
    """SVの病原性を評価"""
    evaluation = {
        'pathogenicity_score': 0,
        'pathogenicity_class': 'BENIGN',
        'evidence': []
    }

    svtype = variant['svtype']
    svlen = variant['svlen']
    filter_val = variant['filter']

    # FILTERチェック
    if filter_val == 'PASS':
        evaluation['pathogenicity_score'] += 1
        evaluation['evidence'].append('PASS filter')
    else:
        evaluation['evidence'].append(f'Failed filter: {filter_val}')

    # SVタイプによる評価
    if svtype in ['DEL', 'DUP']:
        if svlen > 1000:
            evaluation['pathogenicity_score'] += 1
            evaluation['evidence'].append(f'{svtype} >1kb')
    elif svtype == 'INV':
        evaluation['pathogenicity_score'] += 2
        evaluation['evidence'].append('Inversion (potential gene disruption)')
    elif svtype == 'BND':
        evaluation['pathogenicity_score'] += 2
        evaluation['evidence'].append('Translocation (gene fusion potential)')

    # スコアに基づく分類
    if evaluation['pathogenicity_score'] >= 4:
        evaluation['pathogenicity_class'] = 'LIKELY_PATHOGENIC'
    elif evaluation['pathogenicity_score'] >= 2:
        evaluation['pathogenicity_class'] = 'VUS'
    else:
        evaluation['pathogenicity_class'] = 'LIKELY_BENIGN'

    return evaluation


def create_report(sv_variants: List[Dict], cnv_variants: List[Dict], output_file: str):
    """統合レポートを作成"""

    # データフレームの作成
    sv_records = []
    for var in sv_variants:
        eval_result = evaluate_sv_pathogenicity(var)
        record = {
            'Type': 'SV',
            'Chromosome': var['chrom'],
            'Position': var['pos'],
            'End': var['end'],
            'SV_Type': var['svtype'],
            'Size': var['svlen'],
            'Filter': var['filter'],
            'Pathogenicity': eval_result['pathogenicity_class'],
            'Score': eval_result['pathogenicity_score'],
            'Evidence': '; '.join(eval_result['evidence'])
        }
        sv_records.append(record)

    cnv_records = []
    for var in cnv_variants:
        eval_result = evaluate_cnv_pathogenicity(var)
        record = {
            'Type': 'CNV',
            'Chromosome': var['chrom'],
            'Position': var['pos'],
            'End': var['end'],
            'SV_Type': var['svtype'],
            'Size': var['svlen'],
            'Filter': var['filter'],
            'Pathogenicity': eval_result['pathogenicity_class'],
            'Score': eval_result['pathogenicity_score'],
            'Evidence': '; '.join(eval_result['evidence'])
        }
        cnv_records.append(record)

    # 統合
    all_records = sv_records + cnv_records

    if all_records:
        df = pd.DataFrame(all_records)

        # 病原性でソート
        pathogenicity_order = {'PATHOGENIC': 0, 'LIKELY_PATHOGENIC': 1, 'VUS': 2, 'LIKELY_BENIGN': 3, 'BENIGN': 4}
        df['path_order'] = df['Pathogenicity'].map(pathogenicity_order)
        df = df.sort_values(['path_order', 'Score'], ascending=[True, False])
        df = df.drop('path_order', axis=1)

        # TSV保存
        df.to_csv(output_file, sep='\t', index=False)

        # サマリー統計
        print("\n" + "="*80)
        print("SV/CNV 病原性評価サマリー")
        print("="*80)
        print(f"\n総変異数: {len(all_records)}")
        print(f"  - SV: {len(sv_records)}")
        print(f"  - CNV: {len(cnv_records)}")

        print("\n病原性分類:")
        for path_class in ['PATHOGENIC', 'LIKELY_PATHOGENIC', 'VUS', 'LIKELY_BENIGN', 'BENIGN']:
            count = len(df[df['Pathogenicity'] == path_class])
            if count > 0:
                print(f"  - {path_class}: {count}")

        print(f"\n高病原性変異 (PATHOGENIC/LIKELY_PATHOGENIC): {len(df[df['Pathogenicity'].isin(['PATHOGENIC', 'LIKELY_PATHOGENIC'])])}")

        # 高病原性変異の詳細
        high_path = df[df['Pathogenicity'].isin(['PATHOGENIC', 'LIKELY_PATHOGENIC'])]
        if len(high_path) > 0:
            print("\n高病原性変異の詳細:")
            print("-" * 80)
            for idx, row in high_path.head(10).iterrows():
                print(f"\n{row['Type']} - {row['Pathogenicity']}")
                print(f"  位置: {row['Chromosome']}:{row['Position']}-{row['End']}")
                print(f"  タイプ: {row['SV_Type']}, サイズ: {row['Size']:,} bp")
                print(f"  スコア: {row['Score']}")
                print(f"  根拠: {row['Evidence']}")

        print("\n" + "="*80)
        print(f"レポート保存: {output_file}")
        print("="*80 + "\n")

        return df
    else:
        print("変異が見つかりませんでした。")
        return None


def main():
    parser = argparse.ArgumentParser(
        description='SV/CNVアノテーションと病原性評価',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument('-s', '--sv-vcf', help='SV VCFファイル')
    parser.add_argument('-c', '--cnv-vcf', help='CNV VCFファイル')
    parser.add_argument('-o', '--output', required=True, help='出力TSVファイル')

    args = parser.parse_args()

    sv_variants = []
    cnv_variants = []

    if args.sv_vcf and os.path.exists(args.sv_vcf):
        print(f"SV VCFファイル読み込み: {args.sv_vcf}")
        sv_variants = parse_vcf(args.sv_vcf)
        print(f"  - {len(sv_variants)} SVs検出")

    if args.cnv_vcf and os.path.exists(args.cnv_vcf):
        print(f"CNV VCFファイル読み込み: {args.cnv_vcf}")
        cnv_variants = parse_vcf(args.cnv_vcf)
        print(f"  - {len(cnv_variants)} CNVs検出")

    if not sv_variants and not cnv_variants:
        print("エラー: 有効なSVまたはCNVデータが見つかりません")
        return 1

    # レポート作成
    df = create_report(sv_variants, cnv_variants, args.output)

    return 0


if __name__ == '__main__':
    sys.exit(main())
