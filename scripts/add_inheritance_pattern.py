#!/usr/bin/env python3
"""
既存のVEP解析結果に遺伝形式情報を追加するスクリプト
OMIM、G2P、染色体位置から遺伝形式を推定
"""

import pandas as pd
import sys
import os
import requests
import time

def get_inheritance_from_omim_api(omim_id):
    """OMIM APIから遺伝形式を取得（認証が必要な場合あり）"""
    # OMIM APIは認証が必要なため、一般的なパターンを返す
    # 実際の使用では、OMIM APIキーが必要
    return None

def infer_inheritance_from_chromosome(chromosome):
    """染色体位置から遺伝形式を推定"""
    if pd.isna(chromosome) or chromosome == '':
        return None
    
    chrom = str(chromosome).upper()
    
    # X染色体の場合はX連鎖の可能性
    if chrom.startswith('X') or chrom == 'X':
        return 'X-Linked (suspected)'
    
    # Y染色体の場合はY連鎖
    if chrom.startswith('Y') or chrom == 'Y':
        return 'Y-Linked'
    
    # ミトコンドリアDNA
    if chrom.startswith('MT') or chrom == 'M':
        return 'Mitochondrial'
    
    # 常染色体の場合は追加情報が必要
    return None

def get_inheritance_from_g2p(g2p_flag, g2p_complete):
    """G2P情報から遺伝形式を取得"""
    inheritance_map = {
        'AD': 'Autosomal Dominant',
        'AR': 'Autosomal Recessive',
        'XL': 'X-Linked',
        'XD': 'X-Linked Dominant',
        'XR': 'X-Linked Recessive',
        'MT': 'Mitochondrial',
        'DIG': 'Digenic',
        'OLIG': 'Oligogenic',
        'MULT': 'Multifactorial'
    }
    
    # G2P_flagから遺伝形式を取得
    if pd.notna(g2p_flag) and g2p_flag != '':
        g2p_str = str(g2p_flag).upper()
        for key, value in inheritance_map.items():
            if key in g2p_str:
                return {
                    'inheritance_pattern': value,
                    'inheritance_mode': key,
                    'source': 'G2P'
                }
    
    return None

def add_inheritance_pattern(input_file, output_file):
    """VEP解析結果に遺伝形式情報を追加"""
    print(f"読み込み中: {input_file}")
    df = pd.read_csv(input_file, sep='\t', low_memory=False)
    print(f"総バリアント数: {len(df):,}")
    
    # 新しいカラムを追加
    if 'Inheritance_Pattern' not in df.columns:
        df['Inheritance_Pattern'] = ''
    if 'Inheritance_Mode_Detailed' not in df.columns:
        df['Inheritance_Mode_Detailed'] = ''
    if 'Inheritance_Source' not in df.columns:
        df['Inheritance_Source'] = ''
    
    # 遺伝子ごとに処理
    unique_genes = df['SYMBOL'].dropna().unique()
    print(f"ユニークな遺伝子数: {len(unique_genes)}")
    
    for idx, gene in enumerate(unique_genes):
        if pd.isna(gene) or gene == '':
            continue
        
        if idx % 100 == 0:
            print(f"処理中: {idx}/{len(unique_genes)} ({gene})")
        
        mask = df['SYMBOL'] == gene
        
        # 1. G2P情報から遺伝形式を取得（優先度: 高）
        if 'G2P_flag' in df.columns:
            g2p_flag = df.loc[mask, 'G2P_flag'].iloc[0] if mask.any() else None
            g2p_complete = df.loc[mask, 'G2P_complete'].iloc[0] if 'G2P_complete' in df.columns and mask.any() else None
            
            g2p_inheritance = get_inheritance_from_g2p(g2p_flag, g2p_complete)
            if g2p_inheritance:
                df.loc[mask, 'Inheritance_Pattern'] = g2p_inheritance['inheritance_pattern']
                df.loc[mask, 'Inheritance_Mode_Detailed'] = g2p_inheritance['inheritance_mode']
                df.loc[mask, 'Inheritance_Source'] = g2p_inheritance['source']
                continue
        
        # 2. 染色体位置から推定（優先度: 中）
        if 'CHROM' in df.columns:
            chrom = df.loc[mask, 'CHROM'].iloc[0] if mask.any() else None
            chrom_inheritance = infer_inheritance_from_chromosome(chrom)
            if chrom_inheritance:
                df.loc[mask, 'Inheritance_Pattern'] = chrom_inheritance
                df.loc[mask, 'Inheritance_Source'] = 'Chromosome_location'
        
        # 3. OMIM情報から取得（優先度: 低、実装が必要）
        # OMIM APIを使用する場合はここに実装
    
    # 既存のInheritance_Modeカラムがある場合は、それも活用
    if 'Inheritance_Mode' in df.columns:
        # Inheritance_Modeを詳細な遺伝形式に変換
        mode_map = {
            'DE_NOVO': 'Autosomal Dominant (de novo)',
            'RECESSIVE_HOM': 'Autosomal Recessive (homozygous)',
            'RECESSIVE_COMP_HET': 'Autosomal Recessive (compound heterozygous)',
            'DOMINANT_PARENT1': 'Autosomal Dominant (paternal)',
            'DOMINANT_PARENT2': 'Autosomal Dominant (maternal)',
            'X_LINKED': 'X-Linked',
            'OTHER': ''
        }
        
        for mode, pattern in mode_map.items():
            mask = df['Inheritance_Mode'] == mode
            if pattern and df.loc[mask, 'Inheritance_Pattern'].iloc[0] == '' if mask.any() else True:
                df.loc[mask, 'Inheritance_Pattern'] = pattern
                df.loc[mask, 'Inheritance_Mode_Detailed'] = mode
                df.loc[mask, 'Inheritance_Source'] = 'VEP_Inheritance_Mode'
    
    # 結果を保存
    print(f"保存中: {output_file}")
    df.to_csv(output_file, sep='\t', index=False)
    print(f"完了！ 出力ファイル: {output_file}")
    print(f"追加されたカラム: Inheritance_Pattern, Inheritance_Mode_Detailed, Inheritance_Source")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("使用方法: python add_inheritance_pattern.py <入力ファイル> <出力ファイル>")
        print("例: python add_inheritance_pattern.py input.tsv output.tsv")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    if not os.path.exists(input_file):
        print(f"エラー: ファイルが見つかりません: {input_file}")
        sys.exit(1)
    
    add_inheritance_pattern(input_file, output_file)
































































