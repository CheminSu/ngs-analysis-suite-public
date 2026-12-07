#!/bin/bash
# OMIM、G2P、GO、発現データベースをダウンロードするスクリプト

DATA_DIR="/home/user/NGS/data"
mkdir -p "$DATA_DIR"

echo "=== アノテーションデータベースのダウンロード ==="

# 1. OMIM Gene Map
echo "1. OMIM Gene Mapをダウンロード..."
if [ ! -f "$DATA_DIR/omim_gene_map.txt" ]; then
    echo "OMIM Gene Mapは手動でダウンロードが必要です:"
    echo "https://www.omim.org/downloads"
    echo "genemap2.txtを$DATA_DIR/omim_gene_map.txtに配置してください"
fi

# 2. G2P (Gene2Phenotype)
echo "2. G2Pデータベースをダウンロード..."
if [ ! -f "$DATA_DIR/g2p.csv" ]; then
    wget -O "$DATA_DIR/g2p.csv" "https://www.ebi.ac.uk/gene2phenotype/downloads/DDG2P.csv.gz" 2>/dev/null
    if [ -f "$DATA_DIR/g2p.csv.gz" ]; then
        gunzip "$DATA_DIR/g2p.csv.gz"
    fi
fi

# 3. GO (Gene Ontology) Annotations
echo "3. GOアノテーションをダウンロード..."
if [ ! -f "$DATA_DIR/go_annotations.txt" ]; then
    wget -O "$DATA_DIR/goa_human.gaf.gz" "http://geneontology.org/gene-associations/goa_human.gaf.gz" 2>/dev/null
    if [ -f "$DATA_DIR/goa_human.gaf.gz" ]; then
        gunzip "$DATA_DIR/goa_human.gaf.gz"
        # GAFファイルをパースして遺伝子シンボルとGOタームを抽出
        awk -F'\t' 'NR>5 {print $3"\t"$5"\t"$9"\t"$10}' "$DATA_DIR/goa_human.gaf" > "$DATA_DIR/go_annotations.txt"
    fi
fi

# 4. GTEx Expression Data
echo "4. GTEx発現データをダウンロード..."
if [ ! -f "$DATA_DIR/gtex_expression.txt" ]; then
    echo "GTExデータは手動でダウンロードが必要です:"
    echo "https://gtexportal.org/home/datasets"
    echo "Gene TPMデータを$DATA_DIR/gtex_expression.txtに配置してください"
fi

# 5. Human Protein Atlas
echo "5. Human Protein Atlasデータをダウンロード..."
if [ ! -f "$DATA_DIR/hpa_tissue_expression.txt" ]; then
    wget -O "$DATA_DIR/hpa_tissue.tsv" "https://www.proteinatlas.org/download/normal_tissue.tsv.zip" 2>/dev/null
    if [ -f "$DATA_DIR/normal_tissue.tsv.zip" ]; then
        unzip -o "$DATA_DIR/normal_tissue.tsv.zip" -d "$DATA_DIR/"
        # 遺伝子シンボルと組織発現を抽出
        awk -F'\t' 'NR>1 {print $1"\t"$3"\t"$4}' "$DATA_DIR/normal_tissue.tsv" > "$DATA_DIR/hpa_tissue_expression.txt"
    fi
fi

echo "=== ダウンロード完了 ==="
echo "データディレクトリ: $DATA_DIR"
































































