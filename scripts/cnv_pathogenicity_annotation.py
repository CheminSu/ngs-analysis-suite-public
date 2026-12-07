#!/usr/bin/env python3
"""
CNV病原性アノテーションスクリプト
既知の病原性CNV領域と遺伝子を参照してアノテーションを行います
"""

import sys

# 既知の病原性CNV領域(染色体微小欠失/重複症候群)
pathogenic_regions = [
    {'chrom': 'chr1', 'start': 143000000, 'end': 149000000, 'name': '1q21.1微小欠失/重複症候群', 'pathogenic_type': 'DEL/DUP', 'significance': 'Pathogenic'},
    {'chrom': 'chr3', 'start': 49000000, 'end': 53500000, 'name': '3q29微小欠失症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr4', 'start': 1, 'end': 5000000, 'name': 'Wolf-Hirschhorn症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr5', 'start': 1, 'end': 20000000, 'name': 'Cri-du-chat症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr7', 'start': 72000000, 'end': 74500000, 'name': 'Williams-Beuren症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr7', 'start': 58000000, 'end': 61000000, 'name': '7q11.23重複症候群', 'pathogenic_type': 'DUP', 'significance': 'Pathogenic'},
    {'chrom': 'chr15', 'start': 22000000, 'end': 30000000, 'name': 'Prader-Willi/Angelman症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr15', 'start': 28000000, 'end': 32000000, 'name': '15q11-q13重複症候群', 'pathogenic_type': 'DUP', 'significance': 'Pathogenic'},
    {'chrom': 'chr15', 'start': 18000000, 'end': 20000000, 'name': '15q13.3微小欠失症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr16', 'start': 1, 'end': 10000000, 'name': '16p欠失症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr16', 'start': 29500000, 'end': 30200000, 'name': '16p11.2微小欠失/重複症候群', 'pathogenic_type': 'DEL/DUP', 'significance': 'Pathogenic'},
    {'chrom': 'chr17', 'start': 16500000, 'end': 20500000, 'name': 'Smith-Magenis症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr17', 'start': 33000000, 'end': 36000000, 'name': 'NF1微小欠失症候群', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr22', 'start': 18000000, 'end': 21500000, 'name': '22q11.2欠失症候群(DiGeorge)', 'pathogenic_type': 'DEL', 'significance': 'Pathogenic'},
    {'chrom': 'chr22', 'start': 21500000, 'end': 23500000, 'name': '22q11.2重複症候群', 'pathogenic_type': 'DUP', 'significance': 'Pathogenic'},
]

def parse_vcf(vcf_file):
    """VCFファイルをパース"""
    cnvs = []
    with open(vcf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            chrom = fields[0]
            pos = int(fields[1])
            info = fields[7]

            # INFO フィールドから情報を抽出
            info_dict = {}
            for item in info.split(';'):
                if '=' in item:
                    key, value = item.split('=', 1)
                    info_dict[key] = value
                else:
                    info_dict[item] = True

            svtype = info_dict.get('SVTYPE', 'CNV')
            end = int(info_dict.get('END', pos))
            svlen = abs(int(info_dict.get('SVLEN', end - pos)))
            fold_change = float(info_dict.get('FOLD_CHANGE', 1.0))
            fold_change_log = float(info_dict.get('FOLD_CHANGE_LOG', 0.0))
            probes = int(info_dict.get('PROBES', 0))

            cnv = {
                'chrom': chrom,
                'start': pos,
                'end': end,
                'svtype': svtype,
                'svlen': svlen,
                'fold_change': fold_change,
                'fold_change_log': fold_change_log,
                'probes': probes
            }
            cnvs.append(cnv)

    return cnvs

def overlap(start1, end1, start2, end2):
    """2つの領域の重複を計算"""
    return max(0, min(end1, end2) - max(start1, start2))

def annotate_cnv(cnv):
    """CNVに病原性アノテーションを追加"""

    # 1. サイズベースの評価
    size_mb = cnv['svlen'] / 1_000_000
    if size_mb > 10:
        size_class = 'Large (>10Mb)'
        size_significance = 'Likely_pathogenic' if cnv['svtype'] == 'DEL' else 'Uncertain_significance'
    elif size_mb > 5:
        size_class = 'Medium (5-10Mb)'
        size_significance = 'Uncertain_significance'
    elif size_mb > 1:
        size_class = 'Small (1-5Mb)'
        size_significance = 'Uncertain_significance'
    else:
        size_class = 'Very_small (<1Mb)'
        size_significance = 'Likely_benign'

    # 2. 既知の病原性領域との重複チェック
    region_annotations = []
    for region in pathogenic_regions:
        if cnv['chrom'] == region['chrom']:
            overlap_bp = overlap(cnv['start'], cnv['end'], region['start'], region['end'])
            if overlap_bp > 0:
                overlap_pct = (overlap_bp / (region['end'] - region['start'])) * 100
                cnv_overlap_pct = (overlap_bp / cnv['svlen']) * 100
                if overlap_pct > 30 or cnv_overlap_pct > 50:  # 領域の30%以上 OR CNVの50%以上の重複
                    region_annotations.append({
                        'region': region['name'],
                        'overlap_pct': overlap_pct,
                        'cnv_overlap_pct': cnv_overlap_pct,
                        'significance': region['significance'],
                        'pathogenic_type': region['pathogenic_type']
                    })

    # 3. Fold changeによる評価
    if cnv['svtype'] == 'DEL':
        if cnv['fold_change'] < 0.5:  # ホモ欠失
            copy_number = 0
            cn_significance = 'Likely_pathogenic'
        elif cnv['fold_change'] < 0.75:  # ヘテロ欠失
            copy_number = 1
            cn_significance = 'Uncertain_significance'
        else:
            copy_number = 1
            cn_significance = 'Uncertain_significance'
    elif cnv['svtype'] == 'DUP':
        if cnv['fold_change'] > 2.0:  # 高度増幅
            copy_number = 4
            cn_significance = 'Likely_pathogenic'
        elif cnv['fold_change'] > 1.5:
            copy_number = 3
            cn_significance = 'Uncertain_significance'
        else:
            copy_number = 3
            cn_significance = 'Uncertain_significance'

    # 4. 総合評価
    if region_annotations:
        # 病原性領域との重複がある場合、タイプが一致するかチェック
        matching_type = any(
            cnv['svtype'] in ann['pathogenic_type']
            for ann in region_annotations
        )
        if matching_type:
            overall_significance = 'Pathogenic'
        else:
            overall_significance = 'Uncertain_significance'
    elif size_significance == 'Likely_pathogenic' or cn_significance == 'Likely_pathogenic':
        overall_significance = 'Likely_pathogenic'
    elif size_mb < 0.5 and cnv['svtype'] == 'DUP':
        overall_significance = 'Likely_benign'
    else:
        overall_significance = 'Uncertain_significance'

    return {
        'size_mb': round(size_mb, 2),
        'size_class': size_class,
        'copy_number': copy_number,
        'region_annotations': region_annotations,
        'overall_significance': overall_significance
    }

def main():
    vcf_file = '/home/user/NGS/results/20251107/cnv/cnvkit/20251107.cnv.vcf'

    print("=" * 100)
    print("CNV 病原性アノテーション結果")
    print("=" * 100)
    print()

    cnvs = parse_vcf(vcf_file)

    # 病原性の可能性があるCNVをフィルタリング
    pathogenic_cnvs = []
    uncertain_cnvs = []
    benign_cnvs = []

    for cnv in cnvs:
        annotation = annotate_cnv(cnv)
        cnv_with_annotation = {**cnv, **annotation}

        if annotation['overall_significance'] in ['Pathogenic', 'Likely_pathogenic']:
            pathogenic_cnvs.append(cnv_with_annotation)
        elif annotation['overall_significance'] == 'Uncertain_significance':
            uncertain_cnvs.append(cnv_with_annotation)
        else:
            benign_cnvs.append(cnv_with_annotation)

    # 結果サマリー
    print(f"検出されたCNV総数: {len(cnvs)}")
    print(f"  - 病原性/病原性の可能性が高い: {len(pathogenic_cnvs)}")
    print(f"  - 意義不明: {len(uncertain_cnvs)}")
    print(f"  - 良性の可能性が高い: {len(benign_cnvs)}")
    print()

    # 病原性CNVの詳細
    if pathogenic_cnvs:
        print("=" * 100)
        print("【病原性/病原性の可能性が高いCNV】")
        print("=" * 100)
        for i, cnv in enumerate(pathogenic_cnvs, 1):
            print(f"\n{i}. {cnv['chrom']}:{cnv['start']:,}-{cnv['end']:,}")
            print(f"   タイプ: {cnv['svtype']}")
            print(f"   サイズ: {cnv['size_mb']:.2f} Mb ({cnv['size_class']})")
            print(f"   コピー数: {cnv['copy_number']}")
            print(f"   Fold Change: {cnv['fold_change']:.3f} (log2: {cnv['fold_change_log']:.3f})")
            print(f"   プローブ数: {cnv['probes']}")
            print(f"   病原性評価: {cnv['overall_significance']}")

            if cnv['region_annotations']:
                print(f"   既知の病原性領域:")
                for region in cnv['region_annotations']:
                    print(f"     - {region['region']}")
                    print(f"       病原性領域の重複率: {region['overlap_pct']:.1f}%")
                    print(f"       CNVの重複率: {region['cnv_overlap_pct']:.1f}%")
                    print(f"       病原性タイプ: {region['pathogenic_type']}")

    # 意義不明CNV(サイズが大きいもののみ)
    large_uncertain = [c for c in uncertain_cnvs if c['size_mb'] > 1.0]
    if large_uncertain:
        print("\n" + "=" * 100)
        print("【意義不明の大型CNV (>1Mb)】")
        print("=" * 100)
        for i, cnv in enumerate(large_uncertain, 1):
            print(f"\n{i}. {cnv['chrom']}:{cnv['start']:,}-{cnv['end']:,}")
            print(f"   タイプ: {cnv['svtype']}")
            print(f"   サイズ: {cnv['size_mb']:.2f} Mb")
            print(f"   コピー数: {cnv['copy_number']}")
            print(f"   Fold Change: {cnv['fold_change']:.3f}")
            print(f"   病原性評価: {cnv['overall_significance']}")

    # 性染色体の異常
    sex_chr_cnvs = [c for c in cnvs if c['chrom'] in ['chrX', 'chrY']]
    if sex_chr_cnvs:
        print("\n" + "=" * 100)
        print("【性染色体のCNV】")
        print("=" * 100)
        print("注記: 性染色体の変異は、サンプルの性別により正常な場合があります")
        print("      特にchrXの大規模な欠失は男性サンプルで正常です")
        print()
        for i, cnv in enumerate(sex_chr_cnvs, 1):
            annotation = annotate_cnv(cnv)
            print(f"{i}. {cnv['chrom']}:{cnv['start']:,}-{cnv['end']:,}")
            print(f"   タイプ: {cnv['svtype']}")
            print(f"   サイズ: {annotation['size_mb']:.2f} Mb")
            print(f"   Fold Change: {cnv['fold_change']:.3f}")
            if cnv['chrom'] == 'chrX' and cnv['svtype'] == 'DEL' and annotation['size_mb'] > 10:
                print(f"   推定: 男性サンプル (chrX全体が片方のコピーのみ)")
            print()

    print("=" * 100)
    print("推奨事項:")
    print("=" * 100)
    print("1. 病原性/病原性の可能性が高いCNVは、独立した手法(MLPA、アレイCGHなど)で確認することを推奨")
    print("2. 意義不明の大型CNVは、両親のサンプルで segregation 解析を検討")
    print("3. 臨床症状との関連を評価")
    print("4. より詳細なアノテーションには AnnotSV (現在ダウンロード中) や ClinGen の使用を推奨")
    print("=" * 100)

if __name__ == '__main__':
    main()
