#!/usr/bin/env python3
"""
VEP解析結果にOMIM、G2P、GO、発現情報を追加するスクリプト
"""

import pandas as pd
import sys
import os
import requests
import json
from collections import defaultdict
import time

def get_omim_info(gene_symbol):
    """OMIM情報を取得（APIまたはローカルデータベース）"""
    # OMIM APIは認証が必要なため、ローカルデータベースまたはファイルから取得
    # ここでは例として、事前にダウンロードしたOMIMデータを使用
    omim_file = "/home/user/NGS/data/omim_gene_map.txt"
    if os.path.exists(omim_file):
        with open(omim_file, 'r') as f:
            for line in f:
                if gene_symbol in line:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        return parts[1]  # OMIM ID
    return ""

def get_g2p_info(gene_symbol):
    """G2P（Gene2Phenotype）情報を取得"""
    # G2Pデータベースから取得
    g2p_file = "/home/user/NGS/data/g2p.csv"
    if os.path.exists(g2p_file):
        df = pd.read_csv(g2p_file, sep=',')
        gene_info = df[df['gene_symbol'] == gene_symbol]
        if not gene_info.empty:
            return {
                'disease': gene_info['disease_name'].values[0],
                'mode': gene_info['mode'].values[0],
                'confidence': gene_info['confidence'].values[0]
            }
    return {}

def get_go_info(gene_symbol):
    """GO（Gene Ontology）情報を取得"""
    # Ensembl APIまたはローカルデータベースから取得
    try:
        # Ensembl REST APIを使用
        url = f"https://rest.ensembl.org/overlap/id/{gene_symbol}?feature=gene;content-type=application/json"
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            if data:
                gene_id = data[0].get('id', '')
                # GO情報を取得
                go_url = f"https://rest.ensembl.org/ontology/id/{gene_id}?content-type=application/json"
                go_response = requests.get(go_url, timeout=10)
                if go_response.status_code == 200:
                    return go_response.json()
    except:
        pass
    
    # ローカルデータベースから取得
    go_file = "/home/user/NGS/data/go_annotations.txt"
    if os.path.exists(go_file):
        with open(go_file, 'r') as f:
            for line in f:
                if gene_symbol in line:
                    parts = line.strip().split('\t')
                    if len(parts) >= 4:
                        return {
                            'biological_process': parts[1],
                            'molecular_function': parts[2],
                            'cellular_component': parts[3]
                        }
    return {}

def get_expression_info(gene_symbol):
    """発現情報（組織、発達段階）を取得"""
    # GTEx、Human Protein Atlas、またはEnsemblから取得
    expression_info = {
        'tissues': [],
        'developmental_stages': [],
        'expression_level': {}
    }
    
    # GTExデータから取得（ローカルファイル）
    gtex_file = "/home/user/NGS/data/gtex_expression.txt"
    if os.path.exists(gtex_file):
        with open(gtex_file, 'r') as f:
            for line in f:
                if gene_symbol in line:
                    parts = line.strip().split('\t')
                    if len(parts) >= 3:
                        expression_info['tissues'].append(parts[1])
                        expression_info['expression_level'][parts[1]] = parts[2]
    
    # Human Protein Atlasから取得
    hpa_file = "/home/user/NGS/data/hpa_tissue_expression.txt"
    if os.path.exists(hpa_file):
        with open(hpa_file, 'r') as f:
            for line in f:
                if gene_symbol in line:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        expression_info['tissues'].append(parts[1])
    
    # Ensembl Expression Atlasから取得
    try:
        url = f"https://rest.ensembl.org/expression/id/{gene_symbol}?content-type=application/json"
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            if 'tissues' in data:
                expression_info['tissues'].extend(data['tissues'])
            if 'developmental_stages' in data:
                expression_info['developmental_stages'] = data['developmental_stages']
    except:
        pass
    
    return expression_info

def add_annotations(input_file, output_file):
    """VEP解析結果にアノテーション情報を追加"""
    print(f"読み込み中: {input_file}")
    df = pd.read_csv(input_file, sep='\t', low_memory=False)
    print(f"総バリアント数: {len(df):,}")
    
    # 新しいカラムを追加
    df['OMIM_ID'] = ''
    df['OMIM_Phenotype'] = ''
    df['G2P_Disease'] = ''
    df['G2P_Mode'] = ''
    df['G2P_Confidence'] = ''
    df['GO_Biological_Process'] = ''
    df['GO_Molecular_Function'] = ''
    df['GO_Cellular_Component'] = ''
    df['Expression_Tissues'] = ''
    df['Expression_Developmental_Stage'] = ''
    df['Expression_Level'] = ''
    
    # 遺伝子ごとに情報を取得（重複を避ける）
    unique_genes = df['SYMBOL'].dropna().unique()
    print(f"ユニークな遺伝子数: {len(unique_genes)}")
    
    gene_info_cache = {}
    
    for idx, gene in enumerate(unique_genes):
        if pd.isna(gene) or gene == '':
            continue
        
        if idx % 100 == 0:
            print(f"処理中: {idx}/{len(unique_genes)} ({gene})")
        
        # キャッシュをチェック
        if gene not in gene_info_cache:
            gene_info_cache[gene] = {
                'omim': get_omim_info(gene),
                'g2p': get_g2p_info(gene),
                'go': get_go_info(gene),
                'expression': get_expression_info(gene)
            }
            time.sleep(0.1)  # APIレート制限を避ける
        
        info = gene_info_cache[gene]
        
        # 該当する行に情報を追加
        mask = df['SYMBOL'] == gene
        if info['omim']:
            df.loc[mask, 'OMIM_ID'] = info['omim']
        
        if info['g2p']:
            df.loc[mask, 'G2P_Disease'] = info['g2p'].get('disease', '')
            df.loc[mask, 'G2P_Mode'] = info['g2p'].get('mode', '')
            df.loc[mask, 'G2P_Confidence'] = info['g2p'].get('confidence', '')
        
        if info['go']:
            if isinstance(info['go'], dict):
                df.loc[mask, 'GO_Biological_Process'] = info['go'].get('biological_process', '')
                df.loc[mask, 'GO_Molecular_Function'] = info['go'].get('molecular_function', '')
                df.loc[mask, 'GO_Cellular_Component'] = info['go'].get('cellular_component', '')
        
        if info['expression']:
            tissues = info['expression'].get('tissues', [])
            if tissues:
                df.loc[mask, 'Expression_Tissues'] = ';'.join(tissues[:10])  # 最大10個
            stages = info['expression'].get('developmental_stages', [])
            if stages:
                df.loc[mask, 'Expression_Developmental_Stage'] = ';'.join(stages)
            expr_level = info['expression'].get('expression_level', {})
            if expr_level:
                df.loc[mask, 'Expression_Level'] = str(expr_level)
    
    # 結果を保存
    print(f"保存中: {output_file}")
    df.to_csv(output_file, sep='\t', index=False)
    print("完了！")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("使用方法: python add_annotation_info.py <入力ファイル> <出力ファイル>")
        print("例: python add_annotation_info.py input.tsv output.tsv")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    if not os.path.exists(input_file):
        print(f"エラー: ファイルが見つかりません: {input_file}")
        sys.exit(1)
    
    add_annotations(input_file, output_file)
































































