#!/bin/bash

#=============================================================================
# VEP アノテーション統合スクリプト
#=============================================================================
# 目的: ローカルVEPアノテーションとオンラインVEPアノテーションを統合
#
# 使用方法:
#   bash merge_vep_annotations.sh <ローカルVCF> <オンラインVCF> <出力VCF>
#
# 例:
#   bash merge_vep_annotations.sh \
#     results/sample.vep.vcf.gz \
#     results/sample_online.vcf.gz \
#     results/sample.vep_merged.vcf.gz
#
#=============================================================================

set -euo pipefail

# 引数チェック
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <local_vcf> <online_vcf> <output_vcf>"
    echo ""
    echo "例:"
    echo "  $0 results/sample.vep.vcf.gz \\"
    echo "     results/sample_online.vcf.gz \\"
    echo "     results/sample.vep_merged.vcf.gz"
    exit 1
fi

LOCAL_VCF="$1"
ONLINE_VCF="$2"
OUTPUT_VCF="$3"

# ファイル存在確認
if [ ! -f "$LOCAL_VCF" ]; then
    echo "エラー: ローカルVCFファイルが見つかりません: $LOCAL_VCF"
    exit 1
fi

if [ ! -f "$ONLINE_VCF" ]; then
    echo "エラー: オンラインVCFファイルが見つかりません: $ONLINE_VCF"
    exit 1
fi

# 出力ディレクトリ作成
OUTPUT_DIR=$(dirname "$OUTPUT_VCF")
mkdir -p "$OUTPUT_DIR"

# 作業用一時ディレクトリ
TEMP_DIR="${OUTPUT_DIR}/temp_merge_$$"
mkdir -p "$TEMP_DIR"

echo "=========================================="
echo "VEPアノテーション統合開始"
echo "=========================================="
echo "ローカルVCF: $LOCAL_VCF"
echo "オンラインVCF: $ONLINE_VCF"
echo "出力VCF: $OUTPUT_VCF"
echo "開始時刻: $(date)"
echo ""

#=============================================================================
# 統合戦略
#=============================================================================
# 1. 両方のVCFからCSQフィールドを抽出
# 2. Pythonスクリプトで INFO/CSQ フィールドをマージ
# 3. 統合VCFを生成
#
# CSQフィールドの構造:
#   INFO/CSQ=Allele|Consequence|...|LocalAnnotation|...|OnlineAnnotation
#
# オンライン専用フィールド:
#   - GO
#   - PHENOTYPES
#   - PARALOGUES
#   - neXtProt
#   - LD
#   - NearestGene
#=============================================================================

echo "Step 1: VCFファイルの検証とインデックス確認..."

# インデックス確認・作成
if [ ! -f "${LOCAL_VCF}.tbi" ]; then
    echo "  ローカルVCFインデックス作成中..."
    tabix -p vcf "$LOCAL_VCF"
fi

if [ ! -f "${ONLINE_VCF}.tbi" ]; then
    echo "  オンラインVCFインデックス作成中..."
    tabix -p vcf "$ONLINE_VCF"
fi

echo "✅ インデックス確認完了"
echo ""

echo "Step 2: Pythonマージスクリプト実行..."

# Pythonマージスクリプト作成
cat > "${TEMP_DIR}/merge_csq.py" << 'PYTHON_SCRIPT'
#!/usr/bin/env python3
"""
VEP CSQフィールドマージスクリプト
ローカルとオンラインのCSQアノテーションを統合
"""

import sys
import gzip
import re
from collections import defaultdict

def open_file(filename):
    """圧縮/非圧縮ファイルを開く"""
    if filename.endswith('.gz'):
        return gzip.open(filename, 'rt')
    return open(filename, 'r')

def parse_csq_header(vcf_file):
    """CSQヘッダーからフィールド名を取得"""
    with open_file(vcf_file) as f:
        for line in f:
            if line.startswith('##INFO=<ID=CSQ'):
                match = re.search(r'Format: (.+)">', line)
                if match:
                    return match.group(1).split('|')
    return None

def parse_vcf_line(line):
    """VCF行をパース"""
    fields = line.strip().split('\t')
    if len(fields) < 8:
        return None
    return {
        'chrom': fields[0],
        'pos': fields[1],
        'id': fields[2],
        'ref': fields[3],
        'alt': fields[4],
        'qual': fields[5],
        'filter': fields[6],
        'info': fields[7],
        'rest': fields[8:] if len(fields) > 8 else []
    }

def extract_csq(info_field):
    """INFOフィールドからCSQを抽出"""
    for item in info_field.split(';'):
        if item.startswith('CSQ='):
            return item[4:].split(',')
    return []

def merge_csq_entries(local_csq_list, online_csq_list, local_fields, online_fields):
    """CSQエントリをマージ"""
    # オンライン専用フィールドのインデックスを取得
    online_only_fields = ['GO', 'PHENOTYPES', 'PARALOGUES', 'neXtProt', 'LD', 'NearestGene']

    online_field_indices = {}
    for field in online_only_fields:
        if field in online_fields:
            online_field_indices[field] = online_fields.index(field)

    # ローカルCSQをベースに、オンライン情報を追加
    merged = []
    for local_entry in local_csq_list:
        local_values = local_entry.split('|')

        # マッチするオンラインエントリを探す（AlleleとConsequenceで照合）
        if len(local_values) >= 2:
            allele = local_values[0]
            consequence = local_values[1]

            # オンラインから追加情報を取得
            online_additions = {}
            for online_entry in online_csq_list:
                online_values = online_entry.split('|')
                if len(online_values) >= 2 and \
                   online_values[0] == allele and \
                   online_values[1] == consequence:
                    # オンライン専用フィールドを抽出
                    for field, idx in online_field_indices.items():
                        if idx < len(online_values) and online_values[idx]:
                            online_additions[field] = online_values[idx]
                    break

            # ローカルエントリにオンライン情報を追加
            if online_additions:
                # 末尾に追加
                extra_info = '|'.join([f"{k}:{v}" for k, v in online_additions.items()])
                merged.append(f"{local_entry}|ONLINE:{extra_info}")
            else:
                merged.append(local_entry)
        else:
            merged.append(local_entry)

    return merged

def merge_vcfs(local_vcf, online_vcf, output_vcf):
    """VCFファイルをマージ"""
    # CSQヘッダー取得
    local_csq_fields = parse_csq_header(local_vcf)
    online_csq_fields = parse_csq_header(online_vcf)

    if not local_csq_fields:
        print("エラー: ローカルVCFにCSQフィールドが見つかりません", file=sys.stderr)
        sys.exit(1)

    if not online_csq_fields:
        print("警告: オンラインVCFにCSQフィールドが見つかりません", file=sys.stderr)
        print("ローカルVCFをそのまま出力します", file=sys.stderr)
        # ローカルVCFをコピー
        import shutil
        shutil.copy(local_vcf, output_vcf)
        return

    print(f"ローカルCSQフィールド数: {len(local_csq_fields)}")
    print(f"オンラインCSQフィールド数: {len(online_csq_fields)}")

    # オンラインVCFを辞書に読み込み
    online_variants = {}
    with open_file(online_vcf) as f:
        for line in f:
            if line.startswith('#'):
                continue
            variant = parse_vcf_line(line)
            if variant:
                key = (variant['chrom'], variant['pos'], variant['ref'], variant['alt'])
                online_variants[key] = extract_csq(variant['info'])

    print(f"オンラインバリアント数: {len(online_variants)}")

    # マージVCF作成
    out_file = gzip.open(output_vcf, 'wt') if output_vcf.endswith('.gz') else open(output_vcf, 'w')

    merged_count = 0
    with open_file(local_vcf) as f:
        for line in f:
            if line.startswith('##'):
                out_file.write(line)
                continue

            if line.startswith('#CHROM'):
                # CSQヘッダーを更新
                out_file.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations merged from local and online VEP. Format: ' + '|'.join(local_csq_fields) + '|ONLINE:field1:value1|field2:value2...">\n')
                out_file.write(line)
                continue

            variant = parse_vcf_line(line)
            if not variant:
                out_file.write(line)
                continue

            # オンライン情報があればマージ
            key = (variant['chrom'], variant['pos'], variant['ref'], variant['alt'])
            local_csq = extract_csq(variant['info'])

            if key in online_variants and local_csq:
                online_csq = online_variants[key]
                merged_csq = merge_csq_entries(local_csq, online_csq, local_csq_fields, online_csq_fields)

                # INFO フィールドを更新
                info_parts = []
                for item in variant['info'].split(';'):
                    if not item.startswith('CSQ='):
                        info_parts.append(item)

                info_parts.append('CSQ=' + ','.join(merged_csq))
                variant['info'] = ';'.join(info_parts)
                merged_count += 1

            # 出力
            output_line = '\t'.join([
                variant['chrom'], variant['pos'], variant['id'],
                variant['ref'], variant['alt'], variant['qual'],
                variant['filter'], variant['info']
            ] + variant['rest']) + '\n'

            out_file.write(output_line)

    out_file.close()
    print(f"マージ完了: {merged_count} バリアントにオンライン情報を統合")

if __name__ == '__main__':
    if len(sys.argv) != 4:
        print("Usage: merge_csq.py <local_vcf> <online_vcf> <output_vcf>")
        sys.exit(1)

    merge_vcfs(sys.argv[1], sys.argv[2], sys.argv[3])
PYTHON_SCRIPT

chmod +x "${TEMP_DIR}/merge_csq.py"

# Pythonスクリプト実行
python3 "${TEMP_DIR}/merge_csq.py" "$LOCAL_VCF" "$ONLINE_VCF" "$OUTPUT_VCF"

echo "✅ マージ完了"
echo ""

echo "Step 3: VCFインデックス作成..."
if [ -f "$OUTPUT_VCF" ]; then
    tabix -p vcf "$OUTPUT_VCF"
    echo "✅ インデックス作成完了"
fi

echo ""
echo "Step 4: クリーンアップ..."
rm -rf "$TEMP_DIR"
echo "✅ 一時ファイル削除完了"

echo ""
echo "=========================================="
echo "統合完了"
echo "=========================================="
echo "終了時刻: $(date)"
echo ""
echo "出力ファイル:"
echo "  統合VCF: $OUTPUT_VCF"
echo "  インデックス: ${OUTPUT_VCF}.tbi"
echo ""
echo "統計情報確認:"
echo "  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ\n' $OUTPUT_VCF | head"
echo ""
