#!/usr/bin/env bash
###############################################################################
# GO Online Annotation Script
# Add Gene Ontology terms using online mode
#
# 使い方:
#   ./annotate_go_online.sh <入力TSV> <出力TSV>
###############################################################################

set -Eeuo pipefail

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <input_tsv> <output_tsv>"
  exit 1
fi

INPUT_TSV="$1"
OUTPUT_TSV="$2"

if [ ! -f "$INPUT_TSV" ]; then
  echo "ERROR: Input TSV not found: $INPUT_TSV"
  exit 1
fi

echo "==========================================="
echo "GO Online Annotation"
echo "==========================================="
echo "Input TSV:  $INPUT_TSV"
echo "Output TSV: $OUTPUT_TSV"
echo "==========================================="
echo ""

# Check if GO column already exists
if head -1 "$INPUT_TSV" | grep -q "GO"; then
  echo "⚠ GO column already exists in input TSV"
  echo "Skipping GO annotation..."
  cp "$INPUT_TSV" "$OUTPUT_TSV"
  exit 0
fi

echo "Adding GO annotations using Ensembl REST API..."
echo ""

# Python script to add GO annotations
python3 << 'PYTHON_SCRIPT'
import sys
import csv
import requests
import time
from collections import defaultdict

input_tsv = sys.argv[1] if len(sys.argv) > 1 else 'input.tsv'
output_tsv = sys.argv[2] if len(sys.argv) > 2 else 'output.tsv'

print(f"Reading: {input_tsv}")

# Read TSV
with open(input_tsv, 'r', encoding='utf-8') as f:
    reader = csv.DictReader(f, delimiter='\t')
    headers = reader.fieldnames
    rows = list(reader)

print(f"Total rows: {len(rows)}")

# Get unique genes
unique_genes = set()
for row in rows:
    gene_symbol = row.get('SYMBOL', '')
    if gene_symbol and gene_symbol != '.':
        unique_genes.add(gene_symbol)

print(f"Unique genes: {len(unique_genes)}")

# Fetch GO terms from Ensembl REST API
gene_go_map = {}
print("\nFetching GO terms from Ensembl...")

for i, gene in enumerate(sorted(unique_genes), 1):
    print(f"  [{i}/{len(unique_genes)}] {gene}", end='', flush=True)

    try:
        # Ensembl REST API
        url = f"https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{gene}?content-type=application/json;external_db=GO"
        response = requests.get(url, timeout=10)

        if response.status_code == 200:
            data = response.json()
            go_terms = []

            for item in data:
                if 'dbname' in item and item['dbname'] == 'GO':
                    go_id = item.get('primary_id', '')
                    go_desc = item.get('description', '').replace(',', '').replace('&', 'and')
                    if go_id and go_desc:
                        go_terms.append(f"{go_id}:{go_desc}")

            if go_terms:
                gene_go_map[gene] = '; '.join(go_terms[:10])  # Limit to 10 terms
                print(f" - {len(go_terms)} GO terms")
            else:
                print(" - No GO terms")

            time.sleep(0.1)  # Rate limiting
        else:
            print(f" - Error {response.status_code}")

    except Exception as e:
        print(f" - Exception: {str(e)[:50]}")

    time.sleep(0.1)  # Rate limiting

print(f"\nFetched GO terms for {len(gene_go_map)} genes")

# Add GO column and write output
new_headers = list(headers) + ['GO']

with open(output_tsv, 'w', encoding='utf-8', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=new_headers, delimiter='\t', extrasaction='ignore')
    writer.writeheader()

    for row in rows:
        gene_symbol = row.get('SYMBOL', '')
        row['GO'] = gene_go_map.get(gene_symbol, '')
        writer.writerow(row)

print(f"\n✅ GO annotations added")
print(f"Output: {output_tsv}")

PYTHON_SCRIPT "$INPUT_TSV" "$OUTPUT_TSV"

echo ""
echo "==========================================="
echo "✅ GO Annotation Complete"
echo "==========================================="
echo "Output: $OUTPUT_TSV"
echo "==========================================="
