#!/usr/bin/env python3
"""
Ensembl REST APIを使用してOMIM、GO、発現情報を追加するスクリプト
（データベースファイルが不要な方法）
"""

import pandas as pd
import sys
import os
import requests
import json
import time
from collections import defaultdict

def get_ensembl_gene_id(gene_symbol):
    """遺伝子シンボルからEnsembl Gene IDを取得"""
    try:
        url = f"https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{gene_symbol}?content-type=application/json"
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            for item in data:
                if item.get('type') == 'gene':
                    return item.get('id', '')
    except Exception as e:
        print(f"エラー (get_ensembl_gene_id): {e}")
    return None

def get_omim_from_ensembl(gene_id):
    """EnsemblからOMIM情報を取得"""
    if not gene_id:
        return {}
    
    try:
        url = f"https://rest.ensembl.org/xrefs/id/{gene_id}?external_db=HGNC_MIM_GENE;content-type=application/json"
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            omim_ids = []
            for item in data:
                if 'primary_id' in item:
                    omim_ids.append(item['primary_id'])
            return {'omim_ids': ';'.join(omim_ids)} if omim_ids else {}
    except Exception as e:
        print(f"エラー (get_omim_from_ensembl): {e}")
    return {}

def get_go_from_ensembl(gene_id):
    """EnsemblからGO情報を取得"""
    if not gene_id:
        return {}
    
    try:
        url = f"https://rest.ensembl.org/overlap/id/{gene_id}?feature=transcript;content-type=application/json"
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            go_terms = {
                'biological_process': [],
                'molecular_function': [],
                'cellular_component': []
            }
            
            # GOタームを取得
            for transcript in data:
                if 'Transcript' in transcript.get('biotype', ''):
                    transcript_id = transcript.get('id', '')
                    go_url = f"https://rest.ensembl.org/ontology/id/{transcript_id}?content-type=application/json"
                    go_response = requests.get(go_url, timeout=10)
                    if go_response.status_code == 200:
                        go_data = go_response.json()
                        # GOタームを分類
                        for term in go_data:
                            namespace = term.get('namespace', '')
                            name = term.get('name', '')
                            if namespace == 'biological_process':
                                go_terms['biological_process'].append(name)
                            elif namespace == 'molecular_function':
                                go_terms['molecular_function'].append(name)
                            elif namespace == 'cellular_component':
                                go_terms['cellular_component'].append(name)
            
            # 重複を除去
            for key in go_terms:
                go_terms[key] = list(set(go_terms[key]))[:10]  # 最大10個
            
            return go_terms
    except Exception as e:
        print(f"エラー (get_go_from_ensembl): {e}")
    return {}

def get_expression_from_ensembl(gene_id):
    """Ensembl Expression Atlasから発現情報を取得"""
    if not gene_id:
        return {}
    
    try:
        # Expression Atlas API
        url = f"https://www.ebi.ac.uk/gxa/api/v2/genes/{gene_id}/expression"
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            tissues = []
            developmental_stages = []
            
            if 'expression' in data:
                for expr in data['expression']:
                    if 'tissue' in expr:
                        tissues.append(expr['tissue'])
                    if 'developmentalStage' in expr:
                        developmental_stages.append(expr['developmentalStage'])
            
            return {
                'tissues': list(set(tissues))[:20],  # 最大20個
                'developmental_stages': list(set(developmental_stages))
            }
    except Exception as e:
        print(f"エラー (get_expression_from_ensembl): {e}")
    return {}

def get_g2p_info(gene_symbol):
    """G2P情報を取得（既存のカラムから、またはAPI）"""
    # 既存のG2Pカラムがある場合はそれを使用
    # ここでは例として空の辞書を返す
    return {}

def add_annotations(input_file, output_file):
    """VEP解析結果にアノテーション情報を追加"""
    print(f"読み込み中: {input_file}")
    df = pd.read_csv(input_file, sep='\t', low_memory=False)
    print(f"総バリアント数: {len(df):,}")
    
    # 新しいカラムを追加
    if 'OMIM_ID' not in df.columns:
        df['OMIM_ID'] = ''
    if 'OMIM_Phenotype' not in df.columns:
        df['OMIM_Phenotype'] = ''
    if 'GO_Biological_Process' not in df.columns:
        df['GO_Biological_Process'] = ''
    if 'GO_Molecular_Function' not in df.columns:
        df['GO_Molecular_Function'] = ''
    if 'GO_Cellular_Component' not in df.columns:
        df['GO_Cellular_Component'] = ''
    if 'Expression_Tissues' not in df.columns:
        df['Expression_Tissues'] = ''
    if 'Expression_Developmental_Stage' not in df.columns:
        df['Expression_Developmental_Stage'] = ''
    if 'Expression_Level' not in df.columns:
        df['Expression_Level'] = ''
    
    # 遺伝子ごとに情報を取得（重複を避ける）
    unique_genes = df['SYMBOL'].dropna().unique()
    print(f"ユニークな遺伝子数: {len(unique_genes)}")
    
    gene_info_cache = {}
    gene_id_cache = {}
    
    for idx, gene in enumerate(unique_genes):
        if pd.isna(gene) or gene == '':
            continue
        
        if idx % 50 == 0:
            print(f"処理中: {idx}/{len(unique_genes)} ({gene})")
        
        # Ensembl Gene IDを取得
        if gene not in gene_id_cache:
            gene_id_cache[gene] = get_ensembl_gene_id(gene)
            time.sleep(0.2)  # APIレート制限を避ける
        
        gene_id = gene_id_cache[gene]
        
        # キャッシュをチェック
        if gene not in gene_info_cache:
            gene_info_cache[gene] = {
                'omim': get_omim_from_ensembl(gene_id),
                'go': get_go_from_ensembl(gene_id),
                'expression': get_expression_from_ensembl(gene_id)
            }
            time.sleep(0.2)  # APIレート制限を避ける
        
        info = gene_info_cache[gene]
        
        # 該当する行に情報を追加
        mask = df['SYMBOL'] == gene
        
        if info['omim']:
            df.loc[mask, 'OMIM_ID'] = info['omim'].get('omim_ids', '')
        
        if info['go']:
            df.loc[mask, 'GO_Biological_Process'] = ';'.join(info['go'].get('biological_process', []))
            df.loc[mask, 'GO_Molecular_Function'] = ';'.join(info['go'].get('molecular_function', []))
            df.loc[mask, 'GO_Cellular_Component'] = ';'.join(info['go'].get('cellular_component', []))
        
        if info['expression']:
            tissues = info['expression'].get('tissues', [])
            if tissues:
                df.loc[mask, 'Expression_Tissues'] = ';'.join(tissues)
            stages = info['expression'].get('developmental_stages', [])
            if stages:
                df.loc[mask, 'Expression_Developmental_Stage'] = ';'.join(stages)
    
    # 結果を保存
    print(f"保存中: {output_file}")
    df.to_csv(output_file, sep='\t', index=False)
    print("完了！")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("使用方法: python add_annotations_ensembl_api.py <入力ファイル> <出力ファイル>")
        print("例: python add_annotations_ensembl_api.py input.tsv output.tsv")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    if not os.path.exists(input_file):
        print(f"エラー: ファイルが見つかりません: {input_file}")
        sys.exit(1)
    
    add_annotations(input_file, output_file)
































































