#!/usr/bin/env bash
# Re-run the CORRECTED mtDNA module for one sample, fixing the dropout bug
# (chrM:4142-12425 truncation) + broken MITOMAP annotation + stats column/PASS bug.
# Mirrors nextflow/modules/local/mtdna_analysis.nf (USE_SHIFTED branch).
#
# Usage: rerun_mtdna_fixed.sh <sample_dir> [--report]
#   <sample_dir>: pipeline results dir containing alignment/ and mtdna/
#   --report:     also regenerate the integrated singleton report (vep115 env)
# NB: no `-u` — conda activate.d scripts (openjdk/LD_LIBRARY_PATH) reference unbound vars
set -eo pipefail

SAMPLE_DIR="${1:?usage: rerun_mtdna_fixed.sh <sample_dir> [--report]}"
DO_REPORT="${2:-}"
SAMPLE_DIR="$(realpath "$SAMPLE_DIR")"

d=/data/extradrive3/reference/gatk_chrM
mt_fasta=$d/chrM.fasta
mt_shifted=$d/chrM_shifted.fasta
chain=$d/ShiftBack.chain
NON_CTR=$(cat "$d/non_control_region.interval_list.intervals")
CTR_SHIFTED=$(cat "$d/control_region_shifted.interval_list.intervals")
haplogrep=/home/user/tools/haplogrep3/haplogrep3
classify_script=/home/user/NGS/scripts/classify_mtdna_acmg.py
gnomad_mt_vcf=/data/extradrive3/reference/gnomad_mtdna/gnomad.genomes.v3.1.sites.chrM.vcf.bgz
mitomap_vcf=/data/extradrive3/reference/mitomap/mtdna_pathogenic_combined.vcf.gz
apogee2_vcf=/data/extradrive3/reference/mitimpact/apogee2_annotation.vcf.gz
CPUS=4

# Guard against conda activate.d scripts that reference LD_LIBRARY_PATH under `set -u`
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate wes

bam=$(ls "$SAMPLE_DIR"/alignment/*_fixed.bam 2>/dev/null | head -1)
[ -z "$bam" ] && { echo "[SKIP] no *_fixed.bam in $SAMPLE_DIR/alignment"; exit 2; }
mtout="$SAMPLE_DIR/mtdna"
[ -d "$mtout" ] || { echo "[SKIP] no mtdna/ dir in $SAMPLE_DIR"; exit 2; }
prefix=$(ls "$mtout"/*_mtdna.vcf.gz 2>/dev/null | head -1 | xargs -r basename | sed 's/_mtdna.vcf.gz//')
[ -z "$prefix" ] && prefix=$(basename "$SAMPLE_DIR")
echo "[$prefix] BAM=$bam"

work=$(mktemp -d /tmp/mtdna_rerun.XXXXXX); cd "$work"

samtools view -b "$bam" chrM > x.bam 2>/dev/null || samtools view -b "$bam" MT > x.bam
samtools index x.bam
AUTO_COV=$(samtools depth -r chr1:1-1000000 "$bam" | awk '{s+=$3;n++}END{if(n>0)printf "%.0f",s/n; else print "30"}')

echo "Pipeline mode: Shifted reference (D-loop dual alignment)" > ${prefix}_mtdna_stats.txt
samtools collate -u -O x.bam tmp_c | samtools fastq -1 R1.fq.gz -2 R2.fq.gz -s s.fq.gz -0 /dev/null -
bwa-mem2 mem -t $CPUS -R "@RG\tID:${prefix}\tSM:${prefix}\tPL:ILLUMINA\tLB:lib1" "$mt_fasta" R1.fq.gz R2.fq.gz 2>/dev/null | samtools sort -@2 -o ${prefix}_chrM.bam
samtools index ${prefix}_chrM.bam
bwa-mem2 mem -t $CPUS -R "@RG\tID:${prefix}\tSM:${prefix}\tPL:ILLUMINA\tLB:lib1" "$mt_shifted" R1.fq.gz R2.fq.gz 2>/dev/null | samtools sort -@2 -o sh.bam
samtools index sh.bam

gatk Mutect2 -R "$mt_fasta" -I ${prefix}_chrM.bam -L $NON_CTR --mitochondria-mode --max-mnp-distance 0 --max-reads-per-alignment-start 75 -O o_raw.vcf.gz 2>/dev/null
gatk Mutect2 -R "$mt_shifted" -I sh.bam -L $CTR_SHIFTED --mitochondria-mode --max-mnp-distance 0 --max-reads-per-alignment-start 75 -O s_raw.vcf.gz 2>/dev/null
gatk FilterMutectCalls -R "$mt_fasta" -V o_raw.vcf.gz --mitochondria-mode -O o_ft.vcf.gz 2>/dev/null
gatk FilterMutectCalls -R "$mt_shifted" -V s_raw.vcf.gz --mitochondria-mode -O s_ft.vcf.gz 2>/dev/null
gatk NuMTFilterTool -V o_ft.vcf.gz --autosomal-coverage $AUTO_COV -O o_f.vcf.gz 2>/dev/null
gatk NuMTFilterTool -V s_ft.vcf.gz --autosomal-coverage $AUTO_COV -O s_f.vcf.gz 2>/dev/null
gatk LiftoverVcf -I s_f.vcf.gz -O s_lift.vcf.gz -CHAIN "$chain" -R "$mt_fasta" --REJECT s_rej.vcf.gz 2>/dev/null
gatk MergeVcfs -I o_f.vcf.gz -I s_lift.vcf.gz -O ${prefix}_mtdna.vcf.gz 2>/dev/null

samtools depth -a ${prefix}_chrM.bam | awk -v ac="$AUTO_COV" '
BEGIN{mn=9e9;mx=0}{s+=$3;n++;if($3<mn)mn=$3;if($3>mx)mx=$3;if($3>=10)c10++;if($3>=100)c100++}
END{m=(n?s/n:0);print "Mean mtDNA coverage:",m;print "Min mtDNA coverage:",mn;print "Max mtDNA coverage:",mx;
printf "Genome completeness (>=10x): %.1f%%\n",(n?c10/n*100:0);printf "Genome completeness (>=100x): %.1f%%\n",(n?c100/n*100:0);
print "Total positions:",n;print "Autosomal coverage:",ac;printf "mtDNA copy number: %.1f\n",(ac>0?m/ac*2:0);
printf "Heteroplasmy detection limit: %.1f%%\n",(m>0?10/m*100:100)}' >> ${prefix}_mtdna_stats.txt

$haplogrep classify --tree phylotree-rcrs@17.2 --in ${prefix}_mtdna.vcf.gz --out ${prefix}_haplogrep.txt --extend-report 2>/dev/null \
  || printf '"SampleID"\t"Haplogroup"\t"Rank"\t"Quality"\n"%s"\t"N/A"\t"1"\t"0"\n' "$prefix" > ${prefix}_haplogrep.txt
HAPLO=$(tail -1 ${prefix}_haplogrep.txt | cut -f2 | tr -d '"'); HQ=$(tail -1 ${prefix}_haplogrep.txt | cut -f4 | tr -d '"')
echo "Haplogroup: $HAPLO" >> ${prefix}_mtdna_stats.txt
echo "Haplogroup quality: $HQ" >> ${prefix}_mtdna_stats.txt

bcftools index -tf ${prefix}_mtdna.vcf.gz
# 多アレル分割+左寄せ（annotate前）。無いと multiallelic (例 chrM:12771 G A,C) が
# gnomAD一致アレル G>A に潰れ、非一致 G>C が消失/誤ってAFを継承する。
bcftools norm -m- -f "$mt_fasta" ${prefix}_mtdna.vcf.gz -Oz -o ${prefix}_mtdna_norm.vcf.gz
bcftools index -tf ${prefix}_mtdna_norm.vcf.gz
bcftools annotate -a "$gnomad_mt_vcf" -c CHROM,POS,REF,ALT,INFO/AN,INFO/AC_hom,INFO/AC_het,INFO/AF_hom,INFO/AF_het,INFO/mitotip_score,INFO/mitotip_trna_prediction,INFO/pon_mt_trna_prediction,INFO/pon_ml_probability_of_pathogenicity,INFO/hap_defining_variant,INFO/common_low_heteroplasmy ${prefix}_mtdna_norm.vcf.gz -Oz -o t1.vcf.gz 2>/dev/null
bcftools index -t t1.vcf.gz
bcftools annotate -a "$mitomap_vcf" -c CHROM,POS,REF,ALT,INFO/MITOMAP_DISEASE,INFO/MITOMAP_STATUS t1.vcf.gz -Oz -o t2.vcf.gz 2>/dev/null
bcftools index -t t2.vcf.gz
bcftools annotate -a "$apogee2_vcf" -c CHROM,POS,REF,ALT,INFO/APOGEE2_score,INFO/APOGEE2_prob,INFO/APOGEE2_class,INFO/APOGEE2_gene t2.vcf.gz -Oz -o ${prefix}_mtdna_annotated.vcf.gz 2>/dev/null
bcftools index -t ${prefix}_mtdna_annotated.vcf.gz

python3 "$classify_script" ${prefix}_mtdna_annotated.vcf.gz ${prefix}_mtdna_acmg.tsv --min-af 0.01 2>/dev/null \
  || printf "CHROM\tPOS\tREF\tALT\tGene\tConsequence\tAF\tgnomAD_AF\tMITOMAP_disease\tMITOMAP_status\tAPOGEE2_score\tAPOGEE2_class\tCriteria_met\tClassification\tConfidence_note\n" > ${prefix}_mtdna_acmg.tsv

TOTAL=$(bcftools view -H ${prefix}_mtdna.vcf.gz | wc -l); PASS_N=$(bcftools view -f PASS -H ${prefix}_mtdna.vcf.gz | wc -l)
echo "Total variants: $TOTAL" >> ${prefix}_mtdna_stats.txt
echo "PASS variants: $PASS_N" >> ${prefix}_mtdna_stats.txt
P=$(awk -F'\t' '!/^#/ && $7=="PASS" && ($15=="Pathogenic"||$15=="Likely_Pathogenic")' ${prefix}_mtdna_acmg.tsv | wc -l)
V=$(awk -F'\t' '!/^#/ && $7=="PASS" && $15=="VUS"' ${prefix}_mtdna_acmg.tsv | wc -l)
echo "ACMG P/LP variants: $P" >> ${prefix}_mtdna_stats.txt
echo "ACMG VUS variants: $V" >> ${prefix}_mtdna_stats.txt

# Deploy with backup
bk="$mtout/backup_pre_intervalfix_20260618"; mkdir -p "$bk"
for f in ${prefix}_mtdna.vcf.gz ${prefix}_mtdna_annotated.vcf.gz ${prefix}_mtdna_annotated.vcf.gz.tbi ${prefix}_mtdna_stats.txt ${prefix}_haplogrep.txt ${prefix}_mtdna_acmg.tsv ${prefix}_chrM.bam ${prefix}_chrM.bam.bai; do
  [ -f "$mtout/$f" ] && [ ! -f "$bk/$f" ] && cp -p "$mtout/$f" "$bk/" 2>/dev/null || true
done
samtools index ${prefix}_chrM.bam 2>/dev/null || true
[ -f ${prefix}_mtdna.vcf.gz.tbi ] || bcftools index -tf ${prefix}_mtdna.vcf.gz
cp -f ${prefix}_mtdna.vcf.gz ${prefix}_mtdna.vcf.gz.tbi ${prefix}_mtdna_annotated.vcf.gz ${prefix}_mtdna_annotated.vcf.gz.tbi \
      ${prefix}_mtdna_stats.txt ${prefix}_haplogrep.txt ${prefix}_mtdna_acmg.tsv ${prefix}_chrM.bam ${prefix}_chrM.bam.bai "$mtout/" 2>/dev/null || true

echo "[$prefix] DONE: Haplo=$HAPLO(Q=$HQ) PASS=$PASS_N P/LP(PASS)=$P VUS(PASS)=$V range=$(bcftools view -H ${prefix}_mtdna.vcf.gz|awk 'BEGIN{mn=9e9;mx=0}{if($2<mn)mn=$2;if($2>mx)mx=$2}END{print mn"-"mx}')"
cd /; rm -rf "$work"

if [ "$DO_REPORT" = "--report" ]; then
  ir="$SAMPLE_DIR/integrated_report"
  if [ -f "$SAMPLE_DIR/index.html" ] || [ -d "$ir" ]; then
    /home/user/miniconda3/envs/vep115/bin/python3 /home/user/NGS/scripts/generate_singleton_v2_report.py "$SAMPLE_DIR" "$ir" >/dev/null 2>&1 \
      && echo "[$prefix] report regenerated" || echo "[$prefix] report regen FAILED (non-fatal)"
  fi
fi
