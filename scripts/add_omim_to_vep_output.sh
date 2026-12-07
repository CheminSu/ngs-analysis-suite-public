#!/usr/bin/env bash
set -Eeuo pipefail

# VEP出力にOMIM情報を追加するスクリプト
# TSV形式のOMIMデータベースを使用して、遺伝子名ベースでマッチング

BASE_DIR="/home/user/NGS"
OMIM_DIR="${BASE_DIR}/work/annotation/OMIM"
OMIM_TSV="${OMIM_DIR}/omim_gene_disease.txt"

if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <vep_output.vcf.gz> <output_prefix>"
    echo ""
    echo "VEP出力VCFファイルにOMIM情報を追加します。"
    echo ""
    echo "Arguments:"
    echo "  vep_output.vcf.gz  : VEPアノテーション済みVCFファイル"
    echo "  output_prefix      : 出力ファイルのプレフィックス"
    echo ""
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"
OUTPUT_VCF="${OUTPUT_PREFIX}.omim.vcf.gz"

if [ ! -f "$INPUT_VCF" ]; then
    echo "❌ ERROR: Input VCF not found: ${INPUT_VCF}"
    exit 1
fi

if [ ! -f "$OMIM_TSV" ]; then
    echo "❌ ERROR: OMIM TSV database not found: ${OMIM_TSV}"
    echo "  先に setup_omim_database.sh を実行してください。"
    exit 1
fi

echo "=========================================="
echo "Adding OMIM Annotations to VEP Output"
echo "=========================================="
echo "Input VCF: ${INPUT_VCF}"
echo "OMIM DB: ${OMIM_TSV}"
echo "Output: ${OUTPUT_VCF}"
echo ""

# PythonスクリプトでOMIM情報を追加
PYTHON_SCRIPT="${OMIM_DIR}/add_omim_to_vcf.py"

if [ ! -f "$PYTHON_SCRIPT" ]; then
    echo "Pythonスクリプトを作成中..."
    cat > "$PYTHON_SCRIPT" << 'PYTHON_EOF'
#!/usr/bin/env python3
"""
VEP出力VCFにOMIM情報を追加
遺伝子名（SYMBOL）を基にOMIMデータベースとマッチング
"""
import sys
import gzip
import re
from collections import defaultdict

def load_omim_db(omim_tsv):
    """OMIM TSVデータベースを読み込む"""
    omim_db = defaultdict(list)
    
    with open(omim_tsv, 'r', encoding='utf-8') as f:
        header = f.readline().strip()
        
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) < 5:
                continue
            
            gene_symbol = fields[0].strip()
            gene_name = fields[1].strip()
            gene_mim = fields[2].strip()
            disease_mim = fields[3].strip()
            disease_name = fields[4].strip()
            
            if gene_symbol:
                omim_db[gene_symbol.upper()].append({
                    'gene_name': gene_name,
                    'gene_mim': gene_mim,
                    'disease_mim': disease_mim,
                    'disease_name': disease_name
                })
    
    return omim_db

def extract_gene_symbols(csq_field):
    """CSQフィールドから遺伝子シンボルを抽出"""
    symbols = set()
    
    # CSQ形式: Allele|Consequence|...|SYMBOL|...
    for transcript in csq_field.split(','):
        fields = transcript.split('|')
        # SYMBOLは通常13番目のフィールド（VEPのデフォルト設定）
        # 実際の位置はVEPの設定によって異なる可能性がある
        if len(fields) > 13:
            symbol = fields[13].strip()
            if symbol and symbol != '':
                symbols.add(symbol)
    
    return symbols

def add_omim_to_info(info_field, gene_symbols, omim_db):
    """INFOフィールドにOMIM情報を追加"""
    omim_info = []
    
    for symbol in gene_symbols:
        symbol_upper = symbol.upper()
        if symbol_upper in omim_db:
            for omim_data in omim_db[symbol_upper]:
                disease_mim = omim_data['disease_mim']
                disease_name = omim_data['disease_name']
                gene_mim = omim_data['gene_mim']
                
                if disease_mim:
                    omim_entry = f"OMIM_DISEASE={disease_mim}"
                    if disease_name:
                        # 疾患名の特殊文字をエスケープ
                        disease_name_escaped = disease_name.replace(';', ',').replace('=', '_')
                        omim_entry += f":{disease_name_escaped}"
                    omim_info.append(omim_entry)
                
                if gene_mim and gene_mim not in [d['gene_mim'] for d in omim_info if 'gene_mim' in d]:
                    omim_info.append(f"OMIM_GENE={gene_mim}")
    
    if omim_info:
        if info_field and info_field != '.':
            return f"{info_field};{';'.join(omim_info)}"
        else:
            return ';'.join(omim_info)
    
    return info_field

def process_vcf(input_vcf, output_vcf, omim_db):
    """VCFファイルを処理してOMIM情報を追加"""
    open_func = gzip.open if input_vcf.endswith('.gz') else open
    mode = 'rt' if input_vcf.endswith('.gz') else 'r'
    
    output_open_func = gzip.open if output_vcf.endswith('.gz') else open
    output_mode = 'wt' if output_vcf.endswith('.gz') else 'w'
    
    csq_field_idx = None
    processed = 0
    annotated = 0
    
    with open_func(input_vcf, mode) as f_in, \
         output_open_func(output_vcf, output_mode) as f_out:
        
        for line in f_in:
            if line.startswith('##'):
                # ヘッダー行
                if 'CSQ=' in line or 'ANN=' in line:
                    # CSQ/ANNフィールドの定義を更新
                    if 'CSQ=' in line:
                        csq_def = line.split('CSQ=')[1].strip()
                        fields = csq_def.split('|')
                        try:
                            csq_field_idx = fields.index('SYMBOL')
                        except ValueError:
                            pass
                
                f_out.write(line)
                continue
            
            if line.startswith('#CHROM'):
                # カラムヘッダー
                f_out.write(line)
                continue
            
            # データ行
            fields = line.strip().split('\t')
            if len(fields) < 8:
                f_out.write(line)
                continue
            
            info_field = fields[7]
            
            # CSQフィールドから遺伝子シンボルを抽出
            gene_symbols = set()
            if 'CSQ=' in info_field:
                csq_match = re.search(r'CSQ=([^;]+)', info_field)
                if csq_match:
                    csq_value = csq_match.group(1)
                    if csq_field_idx is not None:
                        for transcript in csq_value.split(','):
                            transcript_fields = transcript.split('|')
                            if len(transcript_fields) > csq_field_idx:
                                symbol = transcript_fields[csq_field_idx].strip()
                                if symbol:
                                    gene_symbols.add(symbol)
                    else:
                        # フォールバック: 全フィールドをチェック
                        for transcript in csq_value.split(','):
                            transcript_fields = transcript.split('|')
                            for field in transcript_fields:
                                field_upper = field.strip().upper()
                                if field_upper in omim_db:
                                    gene_symbols.add(field.strip())
            
            # OMIM情報を追加
            if gene_symbols:
                new_info = add_omim_to_info(info_field, gene_symbols, omim_db)
                if new_info != info_field:
                    fields[7] = new_info
                    annotated += 1
            
            f_out.write('\t'.join(fields) + '\n')
            processed += 1
            
            if processed % 10000 == 0:
                print(f"  Processed {processed} variants, annotated {annotated}...", file=sys.stderr)
    
    return processed, annotated

if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python3 add_omim_to_vcf.py <input.vcf.gz> <output.vcf.gz> <omim.tsv>")
        sys.exit(1)
    
    input_vcf = sys.argv[1]
    output_vcf = sys.argv[2]
    omim_tsv = sys.argv[3]
    
    print(f"Loading OMIM database from {omim_tsv}...")
    omim_db = load_omim_db(omim_tsv)
    print(f"  Loaded {len(omim_db)} genes")
    
    print(f"Processing VCF: {input_vcf} -> {output_vcf}")
    processed, annotated = process_vcf(input_vcf, output_vcf, omim_db)
    
    print(f"\nDone!")
    print(f"  Processed variants: {processed}")
    print(f"  Annotated variants: {annotated}")
PYTHON_EOF
    chmod +x "$PYTHON_SCRIPT"
    echo "✓ Pythonスクリプトを作成しました"
fi

# Pythonスクリプトを実行
echo "VEP出力にOMIM情報を追加中..."
python3 "$PYTHON_SCRIPT" "$INPUT_VCF" "$OUTPUT_VCF" "$OMIM_TSV"

if [ -f "$OUTPUT_VCF" ]; then
    echo ""
    echo "✓ OMIM情報の追加が完了しました"
    echo "  出力ファイル: ${OUTPUT_VCF}"
    
    # インデックスを作成
    if command -v tabix &> /dev/null; then
        echo "  インデックスを作成中..."
        tabix -p vcf -f "$OUTPUT_VCF"
        echo "  ✓ インデックスを作成しました"
    fi
    
    echo ""
    echo "=========================================="
    echo "完了"
    echo "=========================================="
else
    echo "❌ ERROR: 出力ファイルの作成に失敗しました"
    exit 1
fi

exit 0



































































