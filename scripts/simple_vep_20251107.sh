#!/bin/bash
###############################################################################
# Simple VEP annotation without FASTA (to avoid Bio::DB::HTS issues)
###############################################################################

set -e

INPUT_VCF="/home/user/NGS/results/vcf/20251107.deepvariant.vcf.gz"
OUTPUT_VCF="/home/user/NGS/results/annotation/20251107.vep.vcf"
OUTPUT_HTML="/home/user/NGS/results/annotation/20251107.vep_stats.html"

echo "========================================================================="
echo "VEP Annotation - Simple Mode"
echo "========================================================================="
echo "Input:  $INPUT_VCF"
echo "Output: $OUTPUT_VCF"
echo ""

# Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env

# Run VEP with essential annotations (no FASTA to avoid Bio::DB::HTS issues)
/home/user/NGS/tools/ensembl-vep/vep \
  --input_file "$INPUT_VCF" \
  --output_file "$OUTPUT_VCF" \
  --vcf --compress_output bgzip \
  --stats_file "$OUTPUT_HTML" \
  --cache --offline \
  --dir_cache "$HOME/.vep" \
  --assembly GRCh38 \
  --species homo_sapiens \
  --fork 8 \
  --buffer_size 5000 \
  --pick \
  --symbol \
  --canonical \
  --gene_phenotype \
  --regulatory \
  --ccds \
  --uniprot \
  --tsl \
  --appris \
  --biotype \
  --af \
  --af_gnomade \
  --af_gnomadg \
  --max_af \
  --pubmed \
  --var_synonyms \
  --variant_class \
  --sift b \
  --polyphen b \
  --check_existing \
  --force_overwrite

echo ""
echo "========================================================================="
echo "VEP Annotation Complete"
echo "========================================================================="
echo "Output files:"
echo "  - VCF: ${OUTPUT_VCF}.gz"
echo "  - Stats: $OUTPUT_HTML"
echo ""

# Index the output VCF
if [ -f "${OUTPUT_VCF}.gz" ]; then
    echo "Creating VCF index..."
    tabix -p vcf "${OUTPUT_VCF}.gz"
    echo "Done!"
fi

exit 0
