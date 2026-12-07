#!/bin/bash
#===============================================================================
# Annotate existing mosaic results with VEP
# Usage: ./annotate_mosaic_with_vep.sh <mosaic_dir>
#===============================================================================

set -e

MOSAIC_DIR="${1:-/path/to/results/mosaic}"
REF="${REF:-/data/extradrive3/reference/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
VEP_BIN="${VEP_BIN:-/home/user/NGS/tools/ensembl-vep/vep}"
VEP_CACHE="${VEP_CACHE:-$HOME/.vep}"
VEP_FORK="${VEP_FORK:-8}"

echo "==============================================================================="
echo " Mosaic VEP Annotation"
echo "==============================================================================="
echo " Input directory: $MOSAIC_DIR"
echo " Reference: $REF"
echo " VEP: $VEP_BIN"
echo "==============================================================================="

# Activate VEP environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_clean

# Create VEP output directory
mkdir -p "$MOSAIC_DIR/vep"

# Find and process mosaic candidate VCFs
for vcf in "$MOSAIC_DIR"/*.mosaic_candidates.vcf.gz; do
    [[ -f "$vcf" ]] || continue

    sample_id=$(basename "$vcf" .mosaic_candidates.vcf.gz)
    vep_output="$MOSAIC_DIR/vep/${sample_id}.mosaic_vep.vcf"

    echo ""
    echo "Processing: $sample_id"
    echo "  Input:  $vcf"
    echo "  Output: ${vep_output}.gz"

    # Check if already processed
    if [[ -f "${vep_output}.gz" ]]; then
        echo "  Already processed, skipping..."
        continue
    fi

    # Get variant count
    variant_count=$(zcat "$vcf" | grep -v "^#" | wc -l)
    echo "  Variants: $variant_count"

    if [[ $variant_count -eq 0 ]]; then
        echo "  No variants to annotate, skipping..."
        continue
    fi

    # Run VEP
    echo "  Running VEP..."
    $VEP_BIN \
        --input_file "$vcf" \
        --output_file "$vep_output" \
        --format vcf \
        --vcf \
        --offline \
        --cache \
        --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --fasta "$REF" \
        --fork $VEP_FORK \
        --symbol \
        --biotype \
        --canonical \
        --hgvs \
        --protein \
        --af \
        --af_gnomade \
        --max_af \
        --pubmed \
        --variant_class \
        --sift b \
        --polyphen b \
        --gene_phenotype \
        --force_overwrite \
        2>&1 | tail -5

    # Compress and index
    if [[ -f "$vep_output" ]]; then
        echo "  Compressing..."
        bgzip -f "$vep_output"
        tabix -p vcf "${vep_output}.gz"
        echo "  Done: ${vep_output}.gz"
    fi
done

# Also process mutect2 VCFs directly if mosaic_candidates doesn't exist
for vcf in "$MOSAIC_DIR"/*.mutect2.vcf.gz; do
    [[ -f "$vcf" ]] || continue

    sample_id=$(basename "$vcf" .mutect2.vcf.gz)
    # Skip if already have mosaic_candidates for this sample
    [[ -f "$MOSAIC_DIR/${sample_id}.mosaic_candidates.vcf.gz" ]] && continue

    vep_output="$MOSAIC_DIR/vep/${sample_id}.mutect2_vep.vcf"

    echo ""
    echo "Processing mutect2 directly: $sample_id"
    echo "  Input:  $vcf"

    # Check if already processed
    if [[ -f "${vep_output}.gz" ]]; then
        echo "  Already processed, skipping..."
        continue
    fi

    # Filter to mosaic range (VAF 0.05-0.40, DP >= 20)
    filtered_vcf="$MOSAIC_DIR/vep/${sample_id}.filtered_for_vep.vcf"
    echo "  Filtering to mosaic VAF range..."

    bcftools view "$vcf" | \
    bcftools filter -i 'FORMAT/AF >= 0.05 && FORMAT/AF <= 0.40 && FORMAT/DP >= 20' \
        -o "$filtered_vcf"

    variant_count=$(grep -v "^#" "$filtered_vcf" | wc -l)
    echo "  Filtered variants: $variant_count"

    if [[ $variant_count -eq 0 ]]; then
        echo "  No variants in mosaic range, skipping..."
        rm -f "$filtered_vcf"
        continue
    fi

    # Run VEP
    echo "  Running VEP..."
    $VEP_BIN \
        --input_file "$filtered_vcf" \
        --output_file "$vep_output" \
        --format vcf \
        --vcf \
        --offline \
        --cache \
        --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --fasta "$REF" \
        --fork $VEP_FORK \
        --symbol \
        --biotype \
        --canonical \
        --hgvs \
        --protein \
        --af \
        --af_gnomade \
        --max_af \
        --pubmed \
        --variant_class \
        --sift b \
        --polyphen b \
        --gene_phenotype \
        --force_overwrite \
        2>&1 | tail -5

    # Compress and index
    if [[ -f "$vep_output" ]]; then
        echo "  Compressing..."
        bgzip -f "$vep_output"
        tabix -p vcf "${vep_output}.gz"
        rm -f "$filtered_vcf"
        echo "  Done: ${vep_output}.gz"
    fi
done

echo ""
echo "==============================================================================="
echo " Generating annotated reports"
echo "==============================================================================="

# Generate annotated TSV reports
for vep_vcf in "$MOSAIC_DIR/vep"/*.vcf.gz; do
    [[ -f "$vep_vcf" ]] || continue

    sample_id=$(basename "$vep_vcf" .vcf.gz | sed 's/_vep$//' | sed 's/.mosaic//' | sed 's/.mutect2//')
    report_out="$MOSAIC_DIR/vep/${sample_id}_annotated_report.tsv"

    echo "Generating report: $report_out"

    python3 - "$vep_vcf" "$report_out" "$sample_id" << 'PYEOF'
import sys
import gzip
import re

vcf_path = sys.argv[1]
output_path = sys.argv[2]
sample_id = sys.argv[3]

csq_fields = []

def parse_csq(csq_str, fields):
    if not csq_str or csq_str == '.':
        return {}
    first_csq = csq_str.split(',')[0]
    values = first_csq.split('|')
    result = {}
    for i, field in enumerate(fields):
        if i < len(values):
            result[field] = values[i]
    return result

f = gzip.open(vcf_path, 'rt')

header = ['Sample', 'CHROM', 'POS', 'REF', 'ALT', 'VAF', 'DP', 'Gene', 'Consequence',
          'IMPACT', 'HGVSc', 'HGVSp', 'SIFT', 'PolyPhen', 'gnomAD_AF', 'MAX_AF',
          'BIOTYPE', 'CANONICAL', 'ClinVar']

results = []

for line in f:
    line = line.strip()

    if line.startswith('##INFO=<ID=CSQ'):
        match = re.search(r'Format: ([^"]+)', line)
        if match:
            csq_fields = match.group(1).split('|')
        continue

    if line.startswith('#'):
        continue

    fields = line.split('\t')
    if len(fields) < 10:
        continue

    chrom, pos, vid, ref, alt, qual, filt, info, fmt, *samples = fields

    fmt_fields = fmt.split(':')
    sample_data = samples[0].split(':') if samples else []
    fmt_dict = {fmt_fields[i]: sample_data[i] if i < len(sample_data) else '.'
                for i in range(len(fmt_fields))}

    vaf = fmt_dict.get('AF', '.')
    dp = fmt_dict.get('DP', '.')

    csq_data = {}
    for info_field in info.split(';'):
        if info_field.startswith('CSQ='):
            csq_str = info_field[4:]
            csq_data = parse_csq(csq_str, csq_fields)
            break

    gene = csq_data.get('SYMBOL', '.')
    consequence = csq_data.get('Consequence', '.').replace('_', ' ')
    impact = csq_data.get('IMPACT', '.')
    hgvsc = csq_data.get('HGVSc', '.').split(':')[-1] if csq_data.get('HGVSc') else '.'
    hgvsp = csq_data.get('HGVSp', '.').split(':')[-1] if csq_data.get('HGVSp') else '.'
    sift = csq_data.get('SIFT', '.')
    polyphen = csq_data.get('PolyPhen', '.')
    gnomad_af = csq_data.get('gnomADe_AF', csq_data.get('AF', '.'))
    max_af = csq_data.get('MAX_AF', '.')
    biotype = csq_data.get('BIOTYPE', '.')
    canonical = csq_data.get('CANONICAL', '.')
    clinvar = csq_data.get('ClinVar_CLNSIG', csq_data.get('CLIN_SIG', '.'))

    results.append([
        sample_id, chrom, pos, ref, alt, vaf, dp, gene, consequence,
        impact, hgvsc, hgvsp, sift, polyphen, gnomad_af, max_af,
        biotype, canonical, clinvar
    ])

f.close()

impact_order = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3, '.': 4}
results.sort(key=lambda x: (impact_order.get(x[9], 4), x[1], int(x[2]) if x[2].isdigit() else 0))

with open(output_path, 'w') as out:
    out.write('\t'.join(header) + '\n')
    for row in results:
        out.write('\t'.join(str(x) for x in row) + '\n')

# Print summary
high_impact = sum(1 for r in results if r[9] == 'HIGH')
moderate_impact = sum(1 for r in results if r[9] == 'MODERATE')
print(f"  Total: {len(results)} variants (HIGH: {high_impact}, MODERATE: {moderate_impact})")
PYEOF
done

echo ""
echo "==============================================================================="
echo " VEP annotation complete!"
echo " Results in: $MOSAIC_DIR/vep/"
echo "==============================================================================="
ls -la "$MOSAIC_DIR/vep/"
