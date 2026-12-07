#!/usr/bin/env bash
set -Eeuo pipefail

# OMIMデータベースをVEP用にセットアップするスクリプト
# VEPの--customオプションで使用可能なVCF形式のOMIMデータベースを準備

BASE_DIR="/home/user/NGS"
OMIM_DIR="${BASE_DIR}/work/annotation/OMIM"
mkdir -p "${OMIM_DIR}"

OMIM_GENEMAP="${OMIM_DIR}/genemap2.txt"
OMIM_MORBIDMAP="${OMIM_DIR}/morbidmap.txt"
OMIM_TSV="${OMIM_DIR}/omim_gene_disease.txt"
OMIM_VCF="${OMIM_DIR}/omim.vcf.gz"
OMIM_VCF_UNCOMPRESSED="${OMIM_DIR}/omim.vcf"

echo "=========================================="
echo "OMIM Database Setup for VEP"
echo "=========================================="
echo "Date: $(date)"
echo "OMIM directory: ${OMIM_DIR}"
echo ""

# Step 1: OMIMデータのダウンロード方法を案内
echo "=========================================="
echo "Step 1: OMIMデータの取得"
echo "=========================================="
echo ""

if [ -f "$OMIM_GENEMAP" ] && [ -f "$OMIM_MORBIDMAP" ]; then
    echo "✓ OMIMデータファイルが見つかりました"
    ls -lh "$OMIM_GENEMAP" "$OMIM_MORBIDMAP"
    echo ""
else
    echo "⚠ OMIMデータファイルが見つかりません"
    echo ""
    echo "OMIMデータの取得方法:"
    echo ""
    echo "【方法1】OMIM公式サイトから手動ダウンロード（推奨）"
    echo "  1. https://omim.org/downloads にアクセス"
    echo "  2. アカウントを作成（無料アカデミックライセンス利用可能）"
    echo "  3. 以下のファイルをダウンロード:"
    echo "     - genemap2.txt (遺伝子マップ)"
    echo "     - morbidmap.txt (疾患マップ)"
    echo "  4. ダウンロードしたファイルを以下の場所に配置:"
    echo "     ${OMIM_GENEMAP}"
    echo "     ${OMIM_MORBIDMAP}"
    echo ""
    echo "【方法2】OMIM APIを使用（APIキーが必要）"
    echo "  OMIM APIキーを取得後、以下のコマンドでデータを取得:"
    echo ""
    echo "  # genemapの取得"
    echo "  curl -H 'Accept: application/json' \\"
    echo "    'https://api.omim.org/api/geneMap?mimNumber=*&include=geneMap&apiKey=YOUR_API_KEY' \\"
    echo "    > ${OMIM_DIR}/genemap.json"
    echo ""
    echo "  # morbidmapの取得"
    echo "  curl -H 'Accept: application/json' \\"
    echo "    'https://api.omim.org/api/morbidMap?mimNumber=*&include=morbidMap&apiKey=YOUR_API_KEY' \\"
    echo "    > ${OMIM_DIR}/morbidmap.json"
    echo ""
    echo "【方法3】既存のOMIMデータベースを使用"
    echo "  他のソースからOMIMデータベースファイルを取得し、"
    echo "  上記のパスに配置してください。"
    echo ""
    
    read -p "OMIMデータファイルを準備しましたか？ (y/n): " -n 1 -r
    echo ""
    if [[ ! $REPLY =~ ^[Yy]$ ]]; then
        echo ""
        echo "OMIMデータファイルを準備してから、このスクリプトを再実行してください。"
        exit 1
    fi
fi

# Step 2: OMIMデータをTSV形式に変換
echo "=========================================="
echo "Step 2: OMIMデータのTSV形式への変換"
echo "=========================================="
echo ""

if [ ! -f "$OMIM_GENEMAP" ] || [ ! -f "$OMIM_MORBIDMAP" ]; then
    echo "❌ ERROR: OMIMデータファイルが見つかりません"
    exit 1
fi

echo "genemap2.txtとmorbidmap.txtから遺伝子-疾患関連データを抽出中..."
echo ""

# genemap2.txtとmorbidmap.txtを結合してTSV形式の遺伝子-疾患関連データを作成
# genemap2.txtの形式: Chromosome | Genomic Position Start | Genomic Position End | Cyto Location | Computed Cyto Location | Mim Number | Gene Symbols | Gene Name | Approved Symbol | Entrez Gene ID | Ensembl Gene ID | Comments | Phenotypes | Mouse Gene Symbol/ID
# morbidmap.txtの形式: Phenotype | Gene Symbols | Mim Number | Cyto Location

# PythonスクリプトでTSV形式に変換（後で作成）
PYTHON_SCRIPT="${OMIM_DIR}/convert_omim_to_tsv.py"

if [ ! -f "$PYTHON_SCRIPT" ]; then
    echo "Python変換スクリプトを作成中..."
    cat > "$PYTHON_SCRIPT" << 'PYTHON_EOF'
#!/usr/bin/env python3
"""
OMIM genemap2.txtとmorbidmap.txtをTSV形式に変換
遺伝子名、OMIM ID、疾患名を含むTSVファイルを生成
"""
import sys
import os
import gzip

def parse_genemap(genemap_file):
    """genemap2.txtをパースして遺伝子-疾患情報を抽出"""
    gene_disease = {}
    
    with open(genemap_file, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('\t')
            if len(fields) < 13:
                continue
            
            mim_number = fields[5].strip()
            gene_symbols = fields[6].strip()
            gene_name = fields[7].strip()
            phenotypes = fields[12].strip()
            
            if not mim_number or mim_number == '':
                continue
            
            # 遺伝子シンボルを分割
            symbols = [s.strip() for s in gene_symbols.split(',') if s.strip()]
            
            for symbol in symbols:
                if symbol not in gene_disease:
                    gene_disease[symbol] = []
                
                # Phenotype情報を抽出
                if phenotypes:
                    # 形式: "phenotype1, phenotype2 (MIM:123456)"
                    phenotype_parts = phenotypes.split('(')
                    for part in phenotype_parts:
                        if 'MIM:' in part:
                            disease_mim = part.split('MIM:')[1].split(')')[0].strip()
                            disease_name = part.split(')')[0].split('MIM:')[0].strip()
                            if disease_mim:
                                gene_disease[symbol].append({
                                    'mim_number': mim_number,
                                    'disease_mim': disease_mim,
                                    'disease_name': disease_name,
                                    'gene_name': gene_name
                                })
    
    return gene_disease

def parse_morbidmap(morbidmap_file):
    """morbidmap.txtをパースして疾患-遺伝子情報を抽出"""
    disease_gene = {}
    
    with open(morbidmap_file, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('|')
            if len(fields) < 3:
                continue
            
            phenotype = fields[0].strip()
            gene_symbols = fields[1].strip()
            mim_number = fields[2].strip()
            
            if not mim_number or mim_number == '':
                continue
            
            # 遺伝子シンボルを分割
            symbols = [s.strip() for s in gene_symbols.split(',') if s.strip()]
            
            for symbol in symbols:
                if symbol not in disease_gene:
                    disease_gene[symbol] = []
                
                disease_gene[symbol].append({
                    'mim_number': mim_number,
                    'phenotype': phenotype
                })
    
    return disease_gene

def merge_data(gene_disease, disease_gene):
    """genemapとmorbidmapのデータをマージ"""
    merged = {}
    
    # genemapのデータを追加
    for symbol, diseases in gene_disease.items():
        if symbol not in merged:
            merged[symbol] = []
        merged[symbol].extend(diseases)
    
    # morbidmapのデータを追加
    for symbol, diseases in disease_gene.items():
        if symbol not in merged:
            merged[symbol] = []
        for disease in diseases:
            merged[symbol].append({
                'mim_number': disease['mim_number'],
                'disease_mim': disease['mim_number'],
                'disease_name': disease['phenotype'],
                'gene_name': ''
            })
    
    return merged

def write_tsv(merged_data, output_file):
    """マージしたデータをTSV形式で書き出し"""
    with open(output_file, 'w', encoding='utf-8') as f:
        # ヘッダー
        f.write("Gene_Symbol\tGene_Name\tGene_MIM\tDisease_MIM\tDisease_Name\n")
        
        # データ
        for symbol, diseases in sorted(merged_data.items()):
            for disease in diseases:
                f.write(f"{symbol}\t{disease.get('gene_name', '')}\t{disease.get('mim_number', '')}\t{disease.get('disease_mim', '')}\t{disease.get('disease_name', '')}\n")

if __name__ == '__main__':
    if len(sys.argv) != 4:
        print("Usage: python3 convert_omim_to_tsv.py <genemap2.txt> <morbidmap.txt> <output.tsv>")
        sys.exit(1)
    
    genemap_file = sys.argv[1]
    morbidmap_file = sys.argv[2]
    output_file = sys.argv[3]
    
    if not os.path.exists(genemap_file):
        print(f"ERROR: {genemap_file} not found")
        sys.exit(1)
    
    if not os.path.exists(morbidmap_file):
        print(f"ERROR: {morbidmap_file} not found")
        sys.exit(1)
    
    print(f"Parsing {genemap_file}...")
    gene_disease = parse_genemap(genemap_file)
    print(f"  Found {len(gene_disease)} genes")
    
    print(f"Parsing {morbidmap_file}...")
    disease_gene = parse_morbidmap(morbidmap_file)
    print(f"  Found {len(disease_gene)} genes")
    
    print("Merging data...")
    merged = merge_data(gene_disease, disease_gene)
    print(f"  Total unique genes: {len(merged)}")
    
    print(f"Writing TSV to {output_file}...")
    write_tsv(merged, output_file)
    
    # 統計情報
    total_associations = sum(len(diseases) for diseases in merged.values())
    print(f"\nDone!")
    print(f"  Total genes: {len(merged)}")
    print(f"  Total gene-disease associations: {total_associations}")
PYTHON_EOF
    chmod +x "$PYTHON_SCRIPT"
    echo "✓ Python変換スクリプトを作成しました"
fi

# Pythonスクリプトを実行してTSV形式に変換
if [ ! -f "$OMIM_TSV" ]; then
    echo "OMIMデータをTSV形式に変換中..."
    python3 "$PYTHON_SCRIPT" "$OMIM_GENEMAP" "$OMIM_MORBIDMAP" "$OMIM_TSV"
    
    if [ -f "$OMIM_TSV" ]; then
        echo "✓ TSV形式のOMIMデータベースを作成しました"
        echo "  ファイル: ${OMIM_TSV}"
        echo "  行数: $(wc -l < "$OMIM_TSV")"
    else
        echo "❌ ERROR: TSV形式への変換に失敗しました"
        exit 1
    fi
else
    echo "✓ TSV形式のOMIMデータベースは既に存在します"
    echo "  ファイル: ${OMIM_TSV}"
    echo "  行数: $(wc -l < "$OMIM_TSV")"
fi

echo ""

# Step 3: TSV形式をVCF形式に変換（簡易版）
echo "=========================================="
echo "Step 3: VCF形式への変換（注意）"
echo "=========================================="
echo ""
echo "⚠ 重要: VEPの--customオプションでOMIMを使用するには、"
echo "  位置情報（CHROM, POS）を含むVCF形式が必要です。"
echo ""
echo "  TSV形式（遺伝子名ベース）では、VEPの--customオプションは"
echo "  直接使用できません。以下の方法を検討してください:"
echo ""
echo "【方法1】遺伝子名ベースのマッチング（推奨）"
echo "  VEP実行後に、VEP出力の遺伝子名とOMIM TSVをマッチング"
echo "  するスクリプトを使用します。"
echo ""
echo "【方法2】VCF形式への変換"
echo "  OMIMデータに位置情報を追加してVCF形式に変換する必要が"
echo "  あります。これは複雑な作業です。"
echo ""
echo "【方法3】既存のOMIM VCFデータベースを使用"
echo "  他のソースから位置情報を含むOMIM VCFデータベースを"
echo "  取得して使用します。"
echo ""

# VCF形式のファイルが存在するか確認
if [ -f "$OMIM_VCF" ]; then
    echo "✓ VCF形式のOMIMデータベースが見つかりました"
    echo "  ファイル: ${OMIM_VCF}"
    ls -lh "$OMIM_VCF"
    echo ""
    echo "このファイルはVEPの--customオプションで使用できます:"
    echo "  --custom ${OMIM_VCF},OMIM,vcf,exact,0"
else
    echo "⚠ VCF形式のOMIMデータベースは見つかりませんでした"
    echo ""
    echo "TSV形式のOMIMデータベースは準備できています:"
    echo "  ${OMIM_TSV}"
    echo ""
    echo "このTSVファイルを使用して、VEP実行後に"
    echo "遺伝子名ベースでOMIM情報を追加するスクリプトを作成できます。"
fi

echo ""
echo "=========================================="
echo "セットアップ完了"
echo "=========================================="
echo ""
echo "準備されたファイル:"
if [ -f "$OMIM_TSV" ]; then
    echo "  ✓ TSV形式: ${OMIM_TSV}"
fi
if [ -f "$OMIM_VCF" ]; then
    echo "  ✓ VCF形式: ${OMIM_VCF}"
fi
echo ""
echo "次のステップ:"
echo "  1. TSV形式を使用する場合:"
echo "     VEP実行後に遺伝子名ベースでOMIM情報を追加する"
echo "     スクリプトを作成します。"
echo ""
echo "  2. VCF形式を使用する場合:"
echo "     VEPコマンドに以下を追加:"
echo "     --custom ${OMIM_VCF},OMIM,vcf,exact,0"
echo ""

exit 0



































































