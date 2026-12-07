#!/usr/bin/env bash
# Prepare the JSV1 (Japanese long-read WGS SV, ToMMo/jMorp) slim BED used by
# cnv_sv_population_af.py  (--jsv1).
#
# JSV1 = structural variation panel from long-read WGS of Japanese individuals
#        (ToMMo / jMorp). Communications Biology 2022.
#   Source VCF : https://zenodo.org/records/7039938   (also browsable on jMorp)
#   Paper data : https://zenodo.org/records/7049276
#
# Target slim BED layout consumed by cnv_sv_population_af.py (0-based, type-aware):
#   col1 chrom   col2 start(0-based)  col3 end   col4 SVTYPE(DEL/DUP/...)
#   col5 AF      col6 AC              col7 AN
#
# Usage:
#   bash prepare_jsv1_bed.sh <jsv1.vcf.gz> <out_dir>
# Produces: <out_dir>/jsv1_sv_slim.bed.gz (+ .tbi)
# then set  jsv1_sv_bed = '<out_dir>/jsv1_sv_slim.bed.gz'  in nextflow.config.
#
# NB: verify the INFO field names in your JSV1 VCF first — adjust the bcftools
#     query format string below if AF/AC/AN/SVTYPE use different tags.
#       bcftools view -h jsv1.vcf.gz | grep -E '##INFO'
set -euo pipefail
VCF="${1:?usage: prepare_jsv1_bed.sh <jsv1.vcf.gz> <out_dir>}"
OUT="${2:?usage: prepare_jsv1_bed.sh <jsv1.vcf.gz> <out_dir>}"
mkdir -p "$OUT"
BED="$OUT/jsv1_sv_slim.bed"

# Chr naming: add 'chr' prefix if the VCF is GRCh38 without it (pipeline uses chr*).
need_chr=$(bcftools view -h "$VCF" | grep -m1 '^##contig' | grep -c 'ID=chr' || true)

# Extract: CHROM, POS(->0-based start), END(INFO/END or POS+SVLEN), SVTYPE, AF, AC, AN.
bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/AF\t%INFO/AC\t%INFO/AN\n' "$VCF" 2>/dev/null \
  | awk -F'\t' -v needchr="$need_chr" 'BEGIN{OFS="\t"}
    {
      chrom=$1; if(needchr==0 && chrom !~ /^chr/) chrom="chr"chrom;
      start=$2-1; end=($3=="." || $3=="")? $2 : $3;
      svt=$4; af=($5=="."?"":$5); ac=($6=="."?"":$6); an=($7=="."?"":$7);
      if(svt=="" || svt==".") next;
      if(end<=start) end=start+1;
      print chrom, start, end, svt, af, ac, an;
    }' \
  | sort -k1,1 -k2,2n > "$BED"

bgzip -f "$BED"
tabix -p bed "$BED.gz"
echo "Wrote $BED.gz ($(zcat "$BED.gz" | wc -l) records)"
echo "Set in nextflow.config:  jsv1_sv_bed = '$BED.gz'"
