#!/bin/bash
docker run --rm --gpus all \
    -v /home/user/NGS:/data \
    -v /data/extradrive1:/extradrive1 \
    nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1 \
    pbrun deepvariant_germline \
    --ref /data/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta \
    --in-fq /extradrive1/GUH_1_20251126/results/fastp_cleaned/GUH_1_00046_R1_clean.fastq.gz \
            /extradrive1/GUH_1_20251126/results/fastp_cleaned/GUH_1_00046_R2_clean.fastq.gz \
            "@RG\tID:GUH_1_00046\tSM:GUH_1_00046\tLB:lib1\tPL:ILLUMINA\tPU:unit1" \
    --out-variants /extradrive1/GUH_1_20251126/results/deeptrio/GUH_1_00046.g.vcf.gz \
    --out-bam /extradrive1/GUH_1_20251126/results/deeptrio/GUH_1_00046.bam \
    --gvcf \
    --num-gpus 1
