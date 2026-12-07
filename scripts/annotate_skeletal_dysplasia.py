#!/usr/bin/env python3
"""
骨系統疾患（Skeletal Dysplasia）関連遺伝子とSV/CNVの照合スクリプト
"""

import sys
import pandas as pd
from typing import Dict, List, Tuple

# 骨系統疾患関連遺伝子データベース
# 染色体位置情報はGRCh38/hg38基準
SKELETAL_DYSPLASIA_GENES = {
    # Type II Collagenopathies (2型コラーゲン病)
    'COL2A1': {
        'chr': 'chr12',
        'start': 48367227,
        'end': 48398282,
        'diseases': [
            'Achondrogenesis type 2 (ACG2)',
            'Hypochondrogenesis',
            'Spondyloepiphyseal dysplasia congenita (SEDC)',
            'Kniest dysplasia',
            'Stickler syndrome type 1',
            'Czech dysplasia'
        ],
        'severity': 'HIGH',
        'mechanism': 'Type II collagen defect'
    },

    # FGFR3関連骨系統疾患
    'FGFR3': {
        'chr': 'chr4',
        'start': 1793479,
        'end': 1808986,
        'diseases': [
            'Achondroplasia (最も一般的な骨系統疾患)',
            'Hypochondroplasia',
            'Thanatophoric dysplasia type I/II (致死性)',
            'SADDAN dysplasia',
            'Muenke syndrome'
        ],
        'severity': 'HIGH',
        'mechanism': 'FGFR3 gain-of-function'
    },

    # 軟骨無形成症関連
    'SHOX': {
        'chr': 'chrX',
        'start': 624187,
        'end': 659020,
        'diseases': [
            'Leri-Weill dyschondrosteosis',
            'Langer mesomelic dysplasia',
            'Idiopathic short stature'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Short stature homeobox'
    },

    # Type I Collagenopathies (1型コラーゲン病)
    'COL1A1': {
        'chr': 'chr17',
        'start': 50184096,
        'end': 50201632,
        'diseases': [
            'Osteogenesis imperfecta type I-IV (骨形成不全症)',
            'Ehlers-Danlos syndrome arthrochalasia type',
            'Caffey disease'
        ],
        'severity': 'HIGH',
        'mechanism': 'Type I collagen alpha-1 chain'
    },

    'COL1A2': {
        'chr': 'chr7',
        'start': 94394542,
        'end': 94431227,
        'diseases': [
            'Osteogenesis imperfecta type II-IV',
            'Ehlers-Danlos syndrome arthrochalasia type'
        ],
        'severity': 'HIGH',
        'mechanism': 'Type I collagen alpha-2 chain'
    },

    # Type X Collagenopathies
    'COL10A1': {
        'chr': 'chr6',
        'start': 116213963,
        'end': 116218174,
        'diseases': [
            'Schmid metaphyseal chondrodysplasia',
            'Japanese type spondylometaphyseal dysplasia'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Type X collagen'
    },

    # Type XI Collagenopathies
    'COL11A1': {
        'chr': 'chr1',
        'start': 103343136,
        'end': 103575382,
        'diseases': [
            'Stickler syndrome type 2',
            'Marshall syndrome',
            'Fibrochondrogenesis'
        ],
        'severity': 'HIGH',
        'mechanism': 'Type XI collagen alpha-1'
    },

    'COL11A2': {
        'chr': 'chr6',
        'start': 33152861,
        'end': 33177838,
        'diseases': [
            'Stickler syndrome type 3',
            'Otospondylomegaepiphyseal dysplasia (OSMED)',
            'Weissenbacher-Zweymuller syndrome'
        ],
        'severity': 'HIGH',
        'mechanism': 'Type XI collagen alpha-2'
    },

    # 硫酸化異常症
    'SLC26A2': {
        'chr': 'chr5',
        'start': 150192123,
        'end': 150205223,
        'diseases': [
            'Diastrophic dysplasia (DTD)',
            'Achondrogenesis type 1B',
            'Atelosteogenesis type 2',
            'Multiple epiphyseal dysplasia 4'
        ],
        'severity': 'HIGH',
        'mechanism': 'Sulfate transporter'
    },

    # COMP関連
    'COMP': {
        'chr': 'chr19',
        'start': 18830862,
        'end': 18839586,
        'diseases': [
            'Pseudoachondroplasia',
            'Multiple epiphyseal dysplasia type 1'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Cartilage oligomeric matrix protein'
    },

    # TRPV4関連
    'TRPV4': {
        'chr': 'chr12',
        'start': 109680178,
        'end': 109717878,
        'diseases': [
            'Brachyolmia type 3',
            'Spondylometaphyseal dysplasia Kozlowski type',
            'Metatropic dysplasia',
            'Parastremmatic dysplasia'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Calcium channel'
    },

    # RUNX2 - Cleidocranial dysplasia
    'RUNX2': {
        'chr': 'chr6',
        'start': 45420597,
        'end': 45687361,
        'diseases': [
            'Cleidocranial dysplasia (鎖骨頭蓋異形成症)',
            'Metaphyseal dysplasia with maxillary hypoplasia'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Osteoblast differentiation'
    },

    # SOX9 - Campomelic dysplasia
    'SOX9': {
        'chr': 'chr17',
        'start': 72120223,
        'end': 72126303,
        'diseases': [
            'Campomelic dysplasia (カンポメリック骨異形成症)',
            'Acampomelic campomelic dysplasia'
        ],
        'severity': 'HIGH',
        'mechanism': 'Chondrogenesis transcription factor'
    },

    # EVC/EVC2 - Ellis-van Creveld syndrome
    'EVC': {
        'chr': 'chr4',
        'start': 5689844,
        'end': 5784253,
        'diseases': [
            'Ellis-van Creveld syndrome',
            'Weyers acrofacial dysostosis'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Hedgehog signaling'
    },

    'EVC2': {
        'chr': 'chr4',
        'start': 5652297,
        'end': 5689823,
        'diseases': [
            'Ellis-van Creveld syndrome',
            'Weyers acrofacial dysostosis'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Hedgehog signaling'
    },

    # ARSE - Chondrodysplasia punctata
    'ARSE': {
        'chr': 'chrX',
        'start': 2935933,
        'end': 2981390,
        'diseases': [
            'Chondrodysplasia punctata 1 (X-linked recessive)',
            'Brachytelephalangic chondrodysplasia punctata'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Arylsulfatase E'
    },

    # RMRP - Cartilage-hair hypoplasia
    'RMRP': {
        'chr': 'chr9',
        'start': 35657749,
        'end': 35658013,
        'diseases': [
            'Cartilage-hair hypoplasia (軟骨毛髪低形成症)',
            'Metaphyseal dysplasia without hypotrichosis',
            'Anauxetic dysplasia'
        ],
        'severity': 'MODERATE',
        'mechanism': 'RNA component of RNase MRP'
    },

    # IHH - Acrocapitofemoral dysplasia
    'IHH': {
        'chr': 'chr2',
        'start': 219115554,
        'end': 219123948,
        'diseases': [
            'Acrocapitofemoral dysplasia',
            'Brachydactyly type A1'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Indian hedgehog signaling'
    },

    # PTHLH (PTHrP)
    'PTHLH': {
        'chr': 'chr12',
        'start': 27963806,
        'end': 27979134,
        'diseases': [
            'Brachydactyly type E2',
            'Eiken syndrome'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Parathyroid hormone-related protein'
    },

    # NPR2 - Acromesomelic dysplasia
    'NPR2': {
        'chr': 'chr9',
        'start': 35787023,
        'end': 35869135,
        'diseases': [
            'Acromesomelic dysplasia Maroteaux type',
            'Short stature with nonspecific skeletal abnormalities'
        ],
        'severity': 'MODERATE',
        'mechanism': 'CNP receptor'
    },

    # FLNB - Larsen syndrome, Atelosteogenesis
    'FLNB': {
        'chr': 'chr3',
        'start': 58054285,
        'end': 58139619,
        'diseases': [
            'Larsen syndrome',
            'Atelosteogenesis type I/III',
            'Boomerang dysplasia',
            'Spondylocarpotarsal synostosis'
        ],
        'severity': 'HIGH',
        'mechanism': 'Filamin B, actin-binding'
    },

    # XYLT1 - Desbuquois dysplasia
    'XYLT1': {
        'chr': 'chr16',
        'start': 17270986,
        'end': 17330780,
        'diseases': [
            'Desbuquois dysplasia type 2',
            'Baratela-Scott syndrome'
        ],
        'severity': 'MODERATE',
        'mechanism': 'Xylosyltransferase'
    },

    # LIFR - Stuve-Wiedemann syndrome
    'LIFR': {
        'chr': 'chr5',
        'start': 38517645,
        'end': 38569717,
        'diseases': [
            'Stuve-Wiedemann syndrome (致死性)',
            'Schwartz-Jampel syndrome type 2'
        ],
        'severity': 'HIGH',
        'mechanism': 'Leukemia inhibitory factor receptor'
    },

    # AMER1 (WTX) - Osteopathia striata with cranial sclerosis
    'AMER1': {
        'chr': 'chrX',
        'start': 63465608,
        'end': 63512540,
        'diseases': [
            'Osteopathia striata with cranial sclerosis (OSCS)'
        ],
        'severity': 'MODERATE',
        'mechanism': 'WNT signaling inhibitor'
    },
}


def check_overlap(var_chr: str, var_start: int, var_end: int,
                  gene_chr: str, gene_start: int, gene_end: int) -> bool:
    """変異と遺伝子の重複をチェック"""
    if var_chr != gene_chr:
        return False

    # オーバーラップ判定
    return not (var_end < gene_start or var_start > gene_end)


def annotate_skeletal_genes(report_file: str, output_file: str):
    """SV/CNVレポートに骨系統疾患遺伝子アノテーションを追加"""

    # レポート読み込み
    df = pd.read_csv(report_file, sep='\t')

    print("\n" + "="*80)
    print("骨系統疾患関連遺伝子とのマッチング解析")
    print("="*80)

    matches = []

    for idx, row in df.iterrows():
        var_chr = row['Chromosome']
        var_start = row['Position']
        var_end = row['End']
        var_type = row['Type']
        var_sv_type = row['SV_Type']
        var_size = row['Size']
        var_pathogenicity = row['Pathogenicity']

        # 各骨系統疾患遺伝子との重複チェック
        overlapping_genes = []

        for gene_name, gene_info in SKELETAL_DYSPLASIA_GENES.items():
            if check_overlap(var_chr, var_start, var_end,
                           gene_info['chr'], gene_info['start'], gene_info['end']):
                overlapping_genes.append({
                    'gene': gene_name,
                    'diseases': gene_info['diseases'],
                    'severity': gene_info['severity'],
                    'mechanism': gene_info['mechanism']
                })

        if overlapping_genes:
            for gene_match in overlapping_genes:
                match_record = {
                    'Variant_Type': var_type,
                    'Chromosome': var_chr,
                    'Start': var_start,
                    'End': var_end,
                    'SV_Type': var_sv_type,
                    'Size_bp': var_size,
                    'Pathogenicity': var_pathogenicity,
                    'Gene': gene_match['gene'],
                    'Gene_Severity': gene_match['severity'],
                    'Mechanism': gene_match['mechanism'],
                    'Associated_Diseases': '; '.join(gene_match['diseases'][:3]),  # 最初の3疾患
                    'All_Diseases': '\n'.join(gene_match['diseases'])
                }
                matches.append(match_record)

    # 結果出力
    if matches:
        result_df = pd.DataFrame(matches)
        result_df = result_df.sort_values(['Gene_Severity', 'Size_bp'],
                                          ascending=[True, False])

        # 重症度の順序
        severity_order = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2}
        result_df['severity_order'] = result_df['Gene_Severity'].map(severity_order)
        result_df = result_df.sort_values(['severity_order', 'Size_bp'],
                                          ascending=[True, False])
        result_df = result_df.drop('severity_order', axis=1)

        # TSV保存
        result_df.to_csv(output_file, sep='\t', index=False)

        # サマリー表示
        print(f"\n骨系統疾患関連遺伝子に重複する変異: {len(matches)}件")
        print(f"関与する遺伝子数: {len(set([m['Gene'] for m in matches]))}")

        print("\n" + "-"*80)
        print("重症度別内訳:")
        print("-"*80)
        severity_counts = result_df['Gene_Severity'].value_counts()
        for severity in ['HIGH', 'MODERATE', 'LOW']:
            count = severity_counts.get(severity, 0)
            if count > 0:
                print(f"  {severity}: {count}件")

        print("\n" + "-"*80)
        print("検出された骨系統疾患関連遺伝子:")
        print("-"*80)

        for gene in sorted(set([m['Gene'] for m in matches])):
            gene_matches = [m for m in matches if m['Gene'] == gene]
            gene_info = SKELETAL_DYSPLASIA_GENES[gene]

            print(f"\n【{gene}】 - {gene_info['severity']}")
            print(f"  メカニズム: {gene_info['mechanism']}")
            print(f"  関連疾患:")
            for disease in gene_info['diseases'][:3]:
                print(f"    - {disease}")

            print(f"  検出変異:")
            for match in gene_matches[:3]:  # 最大3件表示
                print(f"    - {match['SV_Type']} ({match['Size_bp']:,} bp) at {match['Chromosome']}:{match['Start']}-{match['End']}")
                print(f"      病原性: {match['Pathogenicity']}")

        print("\n" + "="*80)
        print(f"詳細レポート保存: {output_file}")
        print("="*80)

        # 臨床的に重要な所見のハイライト
        high_severity = result_df[result_df['Gene_Severity'] == 'HIGH']
        if len(high_severity) > 0:
            print("\n" + "!"*80)
            print("⚠️  高重症度 (HIGH) の骨系統疾患遺伝子に変異が検出されました")
            print("!"*80)
            print("\n以下の遺伝子が影響を受けている可能性があります:\n")

            for _, row in high_severity.head(10).iterrows():
                print(f"遺伝子: {row['Gene']}")
                print(f"  変異: {row['SV_Type']} ({row['Size_bp']:,} bp)")
                print(f"  位置: {row['Chromosome']}:{row['Start']}-{row['End']}")
                print(f"  病原性: {row['Pathogenicity']}")
                print(f"  関連疾患: {row['Associated_Diseases']}")
                print()

            print("⚠️  これらの変異は以下の疾患と関連する可能性があります:")
            print("    - 骨形成不全症 (Osteogenesis imperfecta)")
            print("    - スティックラー症候群 (Stickler syndrome)")
            print("    - 軟骨無形成症 (Achondroplasia)")
            print("    - 致死性骨異形成症 (Lethal skeletal dysplasias)")
            print("\n推奨: 臨床遺伝専門医への相談を強く推奨します")

        return result_df
    else:
        print("\n骨系統疾患関連遺伝子に重複する変異は検出されませんでした。")
        print("\n注意: このサンプルは1%サンプルデータであるため、")
        print("      実際の変異が見逃されている可能性があります。")
        print("      フルゲノムデータでの再解析を推奨します。")
        return None


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(
        description='骨系統疾患関連遺伝子とSV/CNVの照合'
    )
    parser.add_argument('-i', '--input', required=True,
                       help='SV/CNV病原性評価レポート(TSV)')
    parser.add_argument('-o', '--output', required=True,
                       help='出力ファイル(TSV)')

    args = parser.parse_args()

    annotate_skeletal_genes(args.input, args.output)
