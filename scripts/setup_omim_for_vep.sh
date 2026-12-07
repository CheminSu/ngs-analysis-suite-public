#!/bin/bash
set -eo pipefail

# OMIMデータベースをVEP用にセットアップするスクリプト
# OMIMデータはVEPの--customオプションで使用可能

BASE_DIR="/home/user/NGS"
OMIM_DIR="${BASE_DIR}/work/annotation/OMIM"
mkdir -p "${OMIM_DIR}"

echo "=========================================="
echo "OMIM Database Setup for VEP"
echo "=========================================="
echo ""

# OMIMデータベースのダウンロード方法を説明
echo "OMIMデータベースの取得方法:"
echo ""
echo "1. OMIM APIを使用する方法（推奨）:"
echo "   - OMIM APIキーが必要です（https://omim.org/api）"
echo "   - APIキーを取得後、以下のコマンドでデータを取得できます"
echo ""
echo "2. 手動ダウンロード:"
echo "   - OMIM公式サイトから遺伝子-疾患関連データをダウンロード"
echo "   - ファイル形式: TSV, VCF, またはBED"
echo ""
echo "3. 既存のOMIMデータベースファイルを使用:"
echo "   - 他のソースからOMIMデータベースファイルを取得"
echo ""

# OMIMデータベースファイルのパス
OMIM_FILE="${OMIM_DIR}/omim_gene_disease.txt"
OMIM_VCF="${OMIM_DIR}/omim.vcf.gz"

echo "OMIMデータベースファイルの期待される場所:"
echo "  TSV形式: ${OMIM_FILE}"
echo "  VCF形式: ${OMIM_VCF}"
echo ""

# ファイルが存在するか確認
if [ -f "$OMIM_FILE" ] || [ -f "$OMIM_VCF" ]; then
    echo "✓ OMIMデータベースファイルが見つかりました"
    if [ -f "$OMIM_FILE" ]; then
        echo "  TSV形式: ${OMIM_FILE}"
        ls -lh "$OMIM_FILE"
    fi
    if [ -f "$OMIM_VCF" ]; then
        echo "  VCF形式: ${OMIM_VCF}"
        ls -lh "$OMIM_VCF"
    fi
else
    echo "⚠ OMIMデータベースファイルが見つかりません"
    echo ""
    echo "OMIMデータベースの準備方法:"
    echo ""
    echo "方法1: OMIM APIを使用（推奨）"
    echo "  curl -H 'Accept: application/json' \\"
    echo "    'https://api.omim.org/api/geneMap?mimNumber=*&include=geneMap&apiKey=YOUR_API_KEY' \\"
    echo "    > ${OMIM_DIR}/omim_gene_map.json"
    echo ""
    echo "方法2: 手動ダウンロード"
    echo "  - OMIM公式サイト（https://omim.org/downloads）から遺伝子-疾患関連データをダウンロード"
    echo "  - ファイルを ${OMIM_DIR}/ に配置"
    echo ""
    echo "方法3: 既存のOMIMデータベースを使用"
    echo "  - 他のソースからOMIMデータベースファイルを取得"
    echo "  - VCF形式またはTSV形式で ${OMIM_DIR}/ に配置"
    echo ""
fi

echo ""
echo "OMIMデータベースの形式要件:"
echo "  - VCF形式: CHROM, POS, ID, REF, ALT, INFO列を含む"
echo "  - TSV形式: 遺伝子名、OMIM ID、疾患名を含む"
echo "  - BED形式: CHROM, START, END, NAME列を含む"
echo ""






