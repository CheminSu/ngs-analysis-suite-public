#!/usr/bin/env python3
"""
骨系統疾患関連遺伝子とSV/CNVのオーバーラップを検出
"""

import sys

# 主要な骨系統疾患関連遺伝子とその染色体位置 (GRCh38)
SKELETAL_GENES = {
    # 軟骨無形成症・軟骨低形成症
    'FGFR3': {'chr': 'chr4', 'start': 1793306, 'end': 1808872, 'disease': 'Achondroplasia, Hypochondroplasia'},
    
    # 骨形成不全症
    'COL1A1': {'chr': 'chr17', 'start': 50184130, 'end': 50201685, 'disease': 'Osteogenesis Imperfecta'},
    'COL1A2': {'chr': 'chr7', 'start': 94394287, 'end': 94431227, 'disease': 'Osteogenesis Imperfecta'},
    
    # 多発性外骨腫
    'EXT1': {'chr': 'chr8', 'start': 117794683, 'end': 118112473, 'disease': 'Multiple Exostoses'},
    'EXT2': {'chr': 'chr11', 'start': 44292878, 'end': 44412123, 'disease': 'Multiple Exostoses'},
    
    # 骨幹端骨異形成症
    'COL10A1': {'chr': 'chr6', 'start': 116198184, 'end': 116205357, 'disease': 'Metaphyseal Chondrodysplasia'},
    
    # 鎖骨頭蓋異形成症
    'RUNX2': {'chr': 'chr6', 'start': 45420000, 'end': 45635000, 'disease': 'Cleidocranial Dysplasia'},
    
    # ムコ多糖症
    'IDS': {'chr': 'chrX', 'start': 149455563, 'end': 149514394, 'disease': 'Mucopolysaccharidosis II (Hunter)'},
    
    # Marfan症候群
    'FBN1': {'chr': 'chr15', 'start': 48408309, 'end': 48645709, 'disease': 'Marfan Syndrome'},
    
    # Ellis-van Creveld症候群
    'EVC': {'chr': 'chr4', 'start': 5504047, 'end': 5631517, 'disease': 'Ellis-van Creveld Syndrome'},
    'EVC2': {'chr': 'chr4', 'start': 5519247, 'end': 5632247, 'disease': 'Ellis-van Creveld Syndrome'},
    
    # SHOX関連低身長症
    'SHOX': {'chr': 'chrX', 'start': 636889, 'end': 659970, 'disease': 'Short Stature, Leri-Weill Dyschondrosteosis'},
    
    # 骨硬化症
    'LRP5': {'chr': 'chr11', 'start': 68109602, 'end': 68299451, 'disease': 'Osteopetrosis, High Bone Mass'},
    
    # Campomelic dysplasia
    'SOX9': {'chr': 'chr17', 'start': 72120281, 'end': 72124186, 'disease': 'Campomelic Dysplasia'},
}

def check_overlap(cnv_chr, cnv_start, cnv_end, gene_chr, gene_start, gene_end):
    """CNVと遺伝子のオーバーラップをチェック"""
    if cnv_chr != gene_chr:
        return False
    
    # オーバーラップの判定
    return not (cnv_end < gene_start or cnv_start > gene_end)

def analyze_cnv_file(vcf_file):
    """CNV VCFファイルを解析"""
    overlaps = []
    
    with open(vcf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue
            
            chrom = fields[0]
            pos = int(fields[1])
            info = fields[7]
            
            # ENDとSVTYPEを抽出
            end_pos = pos
            sv_type = 'UNKNOWN'
            svlen = 0
            fold_change = 1.0
            
            for item in info.split(';'):
                if item.startswith('END='):
                    end_pos = int(item.split('=')[1])
                elif item.startswith('SVTYPE='):
                    sv_type = item.split('=')[1]
                elif item.startswith('SVLEN='):
                    svlen = abs(int(item.split('=')[1]))
                elif item.startswith('FOLD_CHANGE='):
                    fold_change = float(item.split('=')[1])
            
            # 各遺伝子とのオーバーラップをチェック
            for gene_name, gene_info in SKELETAL_GENES.items():
                if check_overlap(chrom, pos, end_pos, 
                               gene_info['chr'], gene_info['start'], gene_info['end']):
                    overlaps.append({
                        'gene': gene_name,
                        'disease': gene_info['disease'],
                        'chr': chrom,
                        'cnv_start': pos,
                        'cnv_end': end_pos,
                        'gene_start': gene_info['start'],
                        'gene_end': gene_info['end'],
                        'sv_type': sv_type,
                        'size': svlen if svlen > 0 else (end_pos - pos),
                        'fold_change': fold_change
                    })
    
    return overlaps

def analyze_sv_file(vcf_file):
    """SV VCFファイルを解析 (圧縮ファイル対応)"""
    import gzip
    overlaps = []
    
    open_func = gzip.open if vcf_file.endswith('.gz') else open
    mode = 'rt' if vcf_file.endswith('.gz') else 'r'
    
    with open_func(vcf_file, mode) as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue
            
            chrom = fields[0]
            pos = int(fields[1])
            info = fields[7]
            
            # SVTYPEとENDを抽出
            sv_type = 'UNKNOWN'
            end_pos = pos
            mate_chr = None
            
            for item in info.split(';'):
                if item.startswith('SVTYPE='):
                    sv_type = item.split('=')[1]
                elif item.startswith('END='):
                    end_pos = int(item.split('=')[1])
            
            # BNDの場合は特別処理
            if sv_type == 'BND':
                # ALTフィールドからmate染色体を抽出
                alt = fields[4]
                for mate_chrom_name in ['chr' + str(i) for i in range(1, 23)] + ['chrX', 'chrY']:
                    if mate_chrom_name in alt:
                        mate_chr = mate_chrom_name
                        break
            
            # 各遺伝子とのオーバーラップをチェック
            for gene_name, gene_info in SKELETAL_GENES.items():
                # 通常のオーバーラップ
                if check_overlap(chrom, pos, end_pos,
                               gene_info['chr'], gene_info['start'], gene_info['end']):
                    overlaps.append({
                        'gene': gene_name,
                        'disease': gene_info['disease'],
                        'chr': chrom,
                        'sv_start': pos,
                        'sv_end': end_pos,
                        'gene_start': gene_info['start'],
                        'gene_end': gene_info['end'],
                        'sv_type': sv_type,
                        'size': end_pos - pos,
                        'mate_chr': mate_chr
                    })
                
                # BNDのmate側もチェック
                if sv_type == 'BND' and mate_chr == gene_info['chr']:
                    overlaps.append({
                        'gene': gene_name,
                        'disease': gene_info['disease'],
                        'chr': mate_chr,
                        'sv_start': pos,
                        'sv_end': end_pos,
                        'gene_start': gene_info['start'],
                        'gene_end': gene_info['end'],
                        'sv_type': 'BND(mate)',
                        'size': 0,
                        'mate_chr': chrom
                    })
    
    return overlaps

if __name__ == '__main__':
    print("=" * 80)
    print("骨系統疾患関連遺伝子とSV/CNVのオーバーラップ解析")
    print("=" * 80)
    print()
    
    # CNV解析
    cnv_file = '/home/user/NGS/results/20251107/cnv/cnvkit/20251107.cnv.vcf'
    print(f"CNVファイル解析: {cnv_file}")
    cnv_overlaps = analyze_cnv_file(cnv_file)
    
    print(f"  → {len(cnv_overlaps)}件のオーバーラップを検出")
    print()
    
    # SV解析
    sv_file = '/home/user/NGS/scripts/results/20251107/manta/20251107.manta.diploidSV.vcf.gz'
    print(f"SVファイル解析: {sv_file}")
    sv_overlaps = analyze_sv_file(sv_file)
    
    print(f"  → {len(sv_overlaps)}件のオーバーラップを検出")
    print()
    
    # 結果出力
    if cnv_overlaps or sv_overlaps:
        print("=" * 80)
        print("⚠️ 骨系統疾患関連遺伝子に影響するSV/CNVが検出されました")
        print("=" * 80)
        print()
        
        if cnv_overlaps:
            print("【CNVによる影響】")
            print("-" * 80)
            for overlap in cnv_overlaps:
                print(f"遺伝子: {overlap['gene']}")
                print(f"  疾患: {overlap['disease']}")
                print(f"  染色体: {overlap['chr']}")
                print(f"  CNV領域: {overlap['cnv_start']:,} - {overlap['cnv_end']:,} ({overlap['size']:,} bp)")
                print(f"  遺伝子位置: {overlap['gene_start']:,} - {overlap['gene_end']:,}")
                print(f"  タイプ: {overlap['sv_type']}")
                print(f"  Fold Change: {overlap['fold_change']:.3f}")
                print()
        
        if sv_overlaps:
            print("【SVによる影響】")
            print("-" * 80)
            for overlap in sv_overlaps:
                print(f"遺伝子: {overlap['gene']}")
                print(f"  疾患: {overlap['disease']}")
                print(f"  染色体: {overlap['chr']}")
                print(f"  SV位置: {overlap['sv_start']:,} - {overlap['sv_end']:,}")
                print(f"  遺伝子位置: {overlap['gene_start']:,} - {overlap['gene_end']:,}")
                print(f"  タイプ: {overlap['sv_type']}")
                if overlap['mate_chr']:
                    print(f"  Mate染色体: {overlap['mate_chr']}")
                print()
        
        # TSVファイル出力
        output_file = '/home/user/NGS/results/20251107_full/skeletal_dysplasia_sv_cnv.tsv'
        with open(output_file, 'w') as f:
            f.write("Type\tGene\tDisease\tChromosome\tVariant_Start\tVariant_End\tGene_Start\tGene_End\tSV_Type\tSize\tFold_Change_or_Mate\n")
            
            for overlap in cnv_overlaps:
                f.write(f"CNV\t{overlap['gene']}\t{overlap['disease']}\t{overlap['chr']}\t"
                       f"{overlap['cnv_start']}\t{overlap['cnv_end']}\t"
                       f"{overlap['gene_start']}\t{overlap['gene_end']}\t"
                       f"{overlap['sv_type']}\t{overlap['size']}\t{overlap['fold_change']:.3f}\n")
            
            for overlap in sv_overlaps:
                mate_info = overlap['mate_chr'] if overlap['mate_chr'] else 'N/A'
                f.write(f"SV\t{overlap['gene']}\t{overlap['disease']}\t{overlap['chr']}\t"
                       f"{overlap['sv_start']}\t{overlap['sv_end']}\t"
                       f"{overlap['gene_start']}\t{overlap['gene_end']}\t"
                       f"{overlap['sv_type']}\t{overlap['size']}\t{mate_info}\n")
        
        print(f"結果をTSVファイルに出力: {output_file}")
        print()
    else:
        print("=" * 80)
        print("✓ 骨系統疾患関連遺伝子に直接影響するSV/CNVは検出されませんでした")
        print("=" * 80)
        print()
    
    print("解析対象遺伝子リスト:")
    print("-" * 80)
    for gene, info in sorted(SKELETAL_GENES.items()):
        print(f"{gene:12s} ({info['chr']:5s}) - {info['disease']}")
    print()
