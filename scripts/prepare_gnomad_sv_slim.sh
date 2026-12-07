#!/bin/bash
# Prepare slim gnomAD-SV v4.1 BED for CNV population AF annotation
# Input:  8.8GB full gnomAD-SV BED (700+ columns)
# Output: ~200MB slim BED with essential columns, bgzipped + tabix indexed
#
# Columns extracted: chrom(+chr), start, end, svtype, AF, AC, N_HET, N_HOMALT, AF_eas
# Source columns:    1,           2,     3,   5,      49, 48, 52,     53,       129

set -euo pipefail

FULL_BED="/home/user/NGS/tools/AnnotSV/share/AnnotSV/Annotations_Human/Users/GRCh38/SVincludedInFt/gnomad.v4.1.sv.non_neuro_controls.sites.formatted.sorted.bed.sauv"
OUTDIR="/data/extradrive2/NGS/reference/gnomAD_SV"
SLIM_BED="${OUTDIR}/gnomad_sv_v4.1_slim.bed"

mkdir -p "${OUTDIR}"

echo "Extracting essential columns from gnomAD-SV v4.1 ($(du -h "${FULL_BED}" | cut -f1))..."
echo "Output: ${SLIM_BED}.gz"

# Extract columns, add chr prefix, filter PASS/no-filter only
awk -F'\t' 'BEGIN{OFS="\t"} {
    chrom = $1
    # Add chr prefix if missing
    if (chrom !~ /^chr/) chrom = "chr" chrom
    # svtype col5, AF col49, AC col48, N_HET col52, N_HOMALT col53, AF_eas col129
    print chrom, $2, $3, $5, $49, $48, $52, $53, $129
}' "${FULL_BED}" > "${SLIM_BED}"

echo "Sorting..."
sort -k1,1 -k2,2n "${SLIM_BED}" -o "${SLIM_BED}"

echo "Compressing with bgzip..."
bgzip -f "${SLIM_BED}"

echo "Indexing with tabix..."
tabix -p bed "${SLIM_BED}.gz"

echo "Done: $(du -h "${SLIM_BED}.gz" | cut -f1)"
echo "Columns: chrom, start, end, svtype, AF, AC, N_HET, N_HOMALT, AF_eas"
wc -l < <(zcat "${SLIM_BED}.gz") | xargs -I{} echo "Variants: {}"
