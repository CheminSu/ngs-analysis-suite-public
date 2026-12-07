#!/bin/bash
# No-Call (./.) で ALTリード=0 の場合、0/0 に変換

INPUT=$1
OUTPUT=$2

if [ -z "$INPUT" ] || [ -z "$OUTPUT" ]; then
    echo "Usage: $0 input.vcf.gz output.vcf.gz"
    exit 1
fi

echo "Fixing No-Call genotypes where ALT reads = 0..."

zcat "$INPUT" | awk -F'\t' 'BEGIN{OFS="\t"} 
/^#/ {print; next}
{
    for (i=10; i<=NF; i++) {
        n = split($i, fields, ":");
        gt = fields[1];
        ad = fields[3];
        
        # GT=./. かつ AD=X,0 (ALTリード=0) → 0/0に変換
        if (gt == "./." && ad ~ /,[0]$/) {
            fields[1] = "0/0";
            $i = fields[1];
            for (j=2; j<=n; j++) {
                $i = $i ":" fields[j];
            }
        }
    }
    print
}' | bgzip -c > "$OUTPUT"

tabix -p vcf "$OUTPUT"
echo "Done: $OUTPUT"
