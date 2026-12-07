#!/usr/bin/env python3
"""
OMIM IDから疾患名を取得して追加するスクリプト
BioMart APIとOMIM APIを使用
"""

import pandas as pd
import sys
import os
import requests
import time
import json

def get_omim_disease_name_from_biomart(omim_id):
    """BioMart APIからOMIM疾患名を取得"""
    if not omim_id or pd.isna(omim_id) or omim_id == '':
        return None
    
    # OMIM IDを文字列に変換
    omim_str = str(omim_id).strip()
    if not omim_str or omim_str == 'nan':
        return None
    
    # 複数のOMIM IDがセミコロンで区切られている場合
    omim_ids = [id.strip() for id in omim_str.split(';') if id.strip()]
    if not omim_ids:
        return None
    
    url = "https://www.ensembl.org/biomart/martservice"
    
    # 最初のOMIM IDを使用
    omim_id = omim_ids[0]
    
    query = f"""<?xml version="1.0" encoding="UTF-8"?>
    <!DOCTYPE Query>
    <Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
        <Dataset name="hsapiens_gene_ensembl" interface="default">
            <Filter name="mim_morbid_accession" value="{omim_id}"/>
            <Attribute name="mim_morbid_accession"/>
            <Attribute name="mim_morbid_description"/>
        </Dataset>
    </Query>"""
    
    try:
        response = requests.post(url, data={'query': query}, timeout=30)
        if response.status_code == 200:
            lines = response.text.strip().split('\n')
            if len(lines) > 1:
                # ヘッダーをスキップ
                for line in lines[1:]:
                    parts = line.split('\t')
                    if len(parts) >= 2 and parts[0] == omim_id:
                        return parts[1]  # 疾患名を返す
    except Exception as e:
        print(f"BioMartエラー (OMIM {omim_id}): {e}")
    
    return None

def get_omim_disease_name_from_api(omim_id):
    """OMIM APIから疾患名を取得（認証が必要な場合あり）"""
    if not omim_id or pd.isna(omim_id) or omim_id == '':
        return None
    
    omim_str = str(omim_id).strip()
    if not omim_str or omim_str == 'nan':
        return None
    
    # OMIM APIエンドポイント（認証が必要な場合あり）
    # 注意: OMIM APIは認証キーが必要な場合があります
    url = f"https://api.omim.org/api/entry?mimNumber={omim_str}&include=text:description&format=json"
    
    try:
        # APIキーが必要な場合は環境変数から取得
        api_key = os.environ.get('OMIM_API_KEY', '')
        headers = {}
        if api_key:
            headers['Authorization'] = f'Bearer {api_key}'
        
        response = requests.get(url, headers=headers, timeout=10)
        if response.status_code == 200:
            data = response.json()
            if 'omim' in data and 'entryList' in data['omim']:
                entries = data['omim']['entryList']
                if entries and len(entries) > 0:
                    entry = entries[0]['entry']
                    if 'titles' in entry and 'preferredTitle' in entry['titles']:
                        return entry['titles']['preferredTitle']
    except Exception as e:
        # APIが利用できない場合はNoneを返す
        pass
    
    return None

def get_omim_disease_name_from_local_db(omim_id):
    """ローカルOMIMデータベースから疾患名を取得"""
    if not omim_id or pd.isna(omim_id) or omim_id == '':
        return None
    
    omim_str = str(omim_id).strip()
    if not omim_str or omim_str == 'nan':
        return None
    
    # ローカルOMIMファイルを検索
    omim_file = "/home/user/NGS/data/omim_phenotype_map.txt"
    if os.path.exists(omim_file):
        try:
            with open(omim_file, 'r') as f:
                for line in f:
                    if line.startswith(omim_str + '\t'):
                        parts = line.strip().split('\t')
                        if len(parts) >= 2:
                            return parts[1]  # 疾患名
        except Exception as e:
            print(f"ローカルファイル読み込みエラー: {e}")
    
    return None

def get_omim_disease_name(omim_id):
    """OMIM IDから疾患名を取得（複数の方法を試行）"""
    if not omim_id or pd.isna(omim_id) or omim_id == '':
        return None
    
    # 1. ローカルデータベースから取得（最速）
    disease_name = get_omim_disease_name_from_local_db(omim_id)
    if disease_name:
        return disease_name
    
    # 2. BioMart APIから取得
    disease_name = get_omim_disease_name_from_biomart(omim_id)
    if disease_name:
        return disease_name
    
    # 3. OMIM APIから取得（認証が必要な場合あり）
    disease_name = get_omim_disease_name_from_api(omim_id)
    if disease_name:
        return disease_name
    
    return None

def add_omim_disease_names(input_file, output_file):
    """VEP解析結果にOMIM疾患名を追加"""
    print(f"読み込み中: {input_file}")
    df = pd.read_csv(input_file, sep='\t', low_memory=False)
    print(f"総バリアント数: {len(df):,}")
    
    # 新しいカラムを追加
    if 'OMIM_Disease_Name' not in df.columns:
        df['OMIM_Disease_Name'] = ''
    
    # OMIM_Morbidカラムがあるか確認
    if 'OMIM_Morbid' not in df.columns:
        print("警告: OMIM_Morbidカラムが見つかりません")
        print("利用可能なカラム:", [col for col in df.columns if 'OMIM' in col])
        return
    
    # ユニークなOMIM IDを取得
    unique_omim_ids = set()
    for idx, row in df.iterrows():
        omim_morbid = row.get('OMIM_Morbid', '')
        if pd.notna(omim_morbid) and omim_morbid != '':
            # セミコロンで区切られた複数のOMIM IDを処理
            omim_ids = [id.strip() for id in str(omim_morbid).split(';') if id.strip()]
            unique_omim_ids.update(omim_ids)
    
    print(f"ユニークなOMIM ID数: {len(unique_omim_ids)}")
    
    # OMIM IDごとに疾患名を取得（キャッシュ）
    omim_name_cache = {}
    
    for idx, omim_id in enumerate(sorted(unique_omim_ids)):
        if idx % 10 == 0:
            print(f"処理中: {idx}/{len(unique_omim_ids)} (OMIM: {omim_id})")
        
        if omim_id not in omim_name_cache:
            omim_name_cache[omim_id] = get_omim_disease_name(omim_id)
            time.sleep(0.3)  # APIレート制限を避ける
    
    # 各行に疾患名を追加
    for idx, row in df.iterrows():
        omim_morbid = row.get('OMIM_Morbid', '')
        if pd.notna(omim_morbid) and omim_morbid != '':
            omim_ids = [id.strip() for id in str(omim_morbid).split(';') if id.strip()]
            disease_names = []
            
            for omim_id in omim_ids:
                if omim_id in omim_name_cache and omim_name_cache[omim_id]:
                    disease_names.append(omim_name_cache[omim_id])
            
            if disease_names:
                df.at[idx, 'OMIM_Disease_Name'] = ';'.join(disease_names)
    
    # 結果を保存
    print(f"保存中: {output_file}")
    df.to_csv(output_file, sep='\t', index=False)
    print(f"完了！ 出力ファイル: {output_file}")
    
    # 統計情報
    filled_count = df['OMIM_Disease_Name'].notna().sum()
    print(f"疾患名が追加された行数: {filled_count}/{len(df)}")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("使用方法: python add_omim_disease_names.py <入力ファイル> <出力ファイル>")
        print("例: python add_omim_disease_names.py input.tsv output.tsv")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    if not os.path.exists(input_file):
        print(f"エラー: ファイルが見つかりません: {input_file}")
        sys.exit(1)
    
    add_omim_disease_names(input_file, output_file)

