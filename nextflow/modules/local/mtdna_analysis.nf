/*
 * mtDNA Analysis Module - Enhanced with GATK Best Practices
 *
 * Features:
 *   1. Shifted reference dual-alignment (D-loop variant rescue)
 *   2. APOGEE2 mtDNA-specific missense pathogenicity annotation
 *   3. gnomAD mtDNA + MITOMAP annotation
 *   4. ACMG/AMP mtDNA classification (McCormick 2020)
 *   5. Haplogrep3 haplogroup classification
 *   6. NuMT-aware filtering with autosomal coverage
 *
 * References:
 *   - GATK mtDNA Best Practices (Broad Institute)
 *   - McCormick EM et al. Human Mutation, 2020
 *   - MitImpact / APOGEE2 (Castellana et al.)
 */

process MTDNA_ANALYSIS {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_gatk'
    publishDir "${params.outdir}/mtdna", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  gnomad_mt_vcf
    path  gnomad_mt_tbi
    path  mitomap_vcf
    path  mitomap_tbi
    path  apogee2_vcf
    path  apogee2_tbi

    output:
    tuple val(meta), path("*_mtdna.vcf.gz"),               emit: vcf
    tuple val(meta), path("*_mtdna_annotated.vcf.gz"),     emit: annotated_vcf
    tuple val(meta), path("*_mtdna_annotated.vcf.gz.tbi"), emit: annotated_tbi
    tuple val(meta), path("*_mtdna_stats.txt"),            emit: stats
    tuple val(meta), path("*_haplogrep.txt"),              emit: haplogroup
    tuple val(meta), path("*_mtdna_acmg.tsv"),             emit: acmg_classification
    tuple val(meta), path("*_chrM.bam"),                   emit: chrm_bam
    tuple val(meta), path("*_chrM.bam.bai"),               emit: chrm_bai
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def haplogrep = params.haplogrep3_path ?: '/home/user/tools/haplogrep3/haplogrep3'
    def mt_fasta = params.mt_fasta
    def mt_shifted = params.mt_fasta_shifted
    def chain = params.mt_shift_back_chain
    def mt_intervals_file = params.mt_non_control_intervals
    def mt_control_shifted_file = params.mt_control_shifted
    def classify_script = '/home/user/NGS/scripts/classify_mtdna_acmg.py'
    """
    set -euo pipefail

    # ═══════════════════════════════════════════════════════════════════════════
    # 1. Extract chrM reads
    # ═══════════════════════════════════════════════════════════════════════════
    samtools view -b ${bam} chrM > ${prefix}_chrM_extracted.bam 2>/dev/null \\
        || samtools view -b ${bam} MT > ${prefix}_chrM_extracted.bam
    samtools index ${prefix}_chrM_extracted.bam

    READS=\$(samtools view -c ${prefix}_chrM_extracted.bam)
    if [ "\$READS" -eq 0 ]; then
        echo "Mean mtDNA coverage: 0" > ${prefix}_mtdna_stats.txt
        echo "Haplogroup: N/A" >> ${prefix}_mtdna_stats.txt
        echo "" | bgzip > ${prefix}_mtdna.vcf.gz
        cp ${prefix}_mtdna.vcf.gz ${prefix}_mtdna_annotated.vcf.gz
        tabix -p vcf ${prefix}_mtdna_annotated.vcf.gz || true
        printf '"SampleID"\\t"Haplogroup"\\t"Rank"\\t"Quality"\\n"${prefix}"\\t"N/A"\\t"1"\\t"0"\\n' > ${prefix}_haplogrep.txt
        printf "CHROM\\tPOS\\tREF\\tALT\\tGene\\tConsequence\\tAF\\tgnomAD_AF\\tMITOMAP_disease\\tMITOMAP_status\\tAPOGEE2_score\\tAPOGEE2_class\\tCriteria_met\\tClassification\\tConfidence_note\\n" > ${prefix}_mtdna_acmg.tsv
        cp ${prefix}_chrM_extracted.bam ${prefix}_chrM.bam
        cp ${prefix}_chrM_extracted.bam.bai ${prefix}_chrM.bam.bai
cat <<-END_VERSIONS > versions.yml
"${task.process}":
    gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    samtools: \$(samtools --version | head -1 | sed 's/samtools //')
END_VERSIONS
        exit 0
    fi

    # ═══════════════════════════════════════════════════════════════════════════
    # 2. Calculate autosomal coverage for NuMT filtering
    # ═══════════════════════════════════════════════════════════════════════════
    AUTO_COV=\$(samtools depth -r chr1:1-1000000 ${bam} \\
        | awk '{sum+=\$3; n++} END {if(n>0) printf "%.0f", sum/n; else print "30"}')

    # ═══════════════════════════════════════════════════════════════════════════
    # 3. Variant calling with shifted reference dual-alignment
    # ═══════════════════════════════════════════════════════════════════════════
    USE_SHIFTED=false
    if [ -f "${mt_shifted}" ] && command -v bwa-mem2 &>/dev/null && [ -f "${mt_fasta}" ]; then
        USE_SHIFTED=true
    fi

    if [ "\$USE_SHIFTED" = true ]; then
        echo "Pipeline mode: Shifted reference (D-loop dual alignment)" > ${prefix}_mtdna_stats.txt

        # 3a. Convert chrM reads to FASTQ (maintain proper pairing)
        samtools collate -u -O ${prefix}_chrM_extracted.bam tmp_collate_${prefix} | \\
            samtools fastq -1 ${prefix}_R1.fq.gz -2 ${prefix}_R2.fq.gz \\
            -s ${prefix}_singleton.fq.gz -0 /dev/null -

        # 3b. Align to chrM-only reference (realignment for better edge mapping)
        bwa-mem2 mem -t ${task.cpus} \\
            -R "@RG\\tID:${prefix}\\tSM:${prefix}\\tPL:ILLUMINA\\tLB:lib1" \\
            ${mt_fasta} ${prefix}_R1.fq.gz ${prefix}_R2.fq.gz 2>/dev/null | \\
            samtools sort -@ 2 -o ${prefix}_chrM.bam
        samtools index ${prefix}_chrM.bam

        # 3c. Align to shifted reference (D-loop region now in center)
        bwa-mem2 mem -t ${task.cpus} \\
            -R "@RG\\tID:${prefix}\\tSM:${prefix}\\tPL:ILLUMINA\\tLB:lib1" \\
            ${mt_shifted} ${prefix}_R1.fq.gz ${prefix}_R2.fq.gz 2>/dev/null | \\
            samtools sort -@ 2 -o ${prefix}_shifted.bam
        samtools index ${prefix}_shifted.bam

        # 3d. Load calling intervals (GATK mtDNA best-practice)
        #   - non-control region in ORIGINAL coords (e.g. chrM:576-16024) → original alignment
        #   - control region (D-loop) in SHIFTED coords (e.g. chrM:7741-8860) → shifted alignment
        # The shifted reference rotates the genome so the D-loop sits in the CENTRE; the
        # control region is therefore a single contiguous interval in shifted coordinates,
        # computed directly from ShiftBack.chain (NOT as the complement of the non-control
        # region, which would incorrectly target the two ends = the non-control region again).
        NON_CTR=\$(cat ${mt_intervals_file})
        CTR_SHIFTED=\$(cat ${mt_control_shifted_file})

        # 3e. Mutect2: original alignment → non-control region only
        gatk Mutect2 \\
            -R ${mt_fasta} \\
            -I ${prefix}_chrM.bam \\
            -L \$NON_CTR \\
            --mitochondria-mode \\
            --max-mnp-distance 0 \\
            --max-reads-per-alignment-start 75 \\
            -O ${prefix}_orig_raw.vcf.gz

        # 3f. Mutect2: shifted alignment → control/D-loop region (in shifted coords)
        gatk Mutect2 \\
            -R ${mt_shifted} \\
            -I ${prefix}_shifted.bam \\
            -L \$CTR_SHIFTED \\
            --mitochondria-mode \\
            --max-mnp-distance 0 \\
            --max-reads-per-alignment-start 75 \\
            -O ${prefix}_shifted_raw.vcf.gz

        # 3g. FilterMutectCalls（ミトコンドリアモード）
        gatk FilterMutectCalls \\
            -R ${mt_fasta} \\
            -V ${prefix}_orig_raw.vcf.gz \\
            --mitochondria-mode \\
            -O ${prefix}_orig_filt_tmp.vcf.gz

        gatk FilterMutectCalls \\
            -R ${mt_shifted} \\
            -V ${prefix}_shifted_raw.vcf.gz \\
            --mitochondria-mode \\
            -O ${prefix}_shifted_filt_tmp.vcf.gz

        # 3g2. NuMTFilterTool: 常染色体カバレッジに基づくNuMTフィルタリング
        gatk NuMTFilterTool \\
            -V ${prefix}_orig_filt_tmp.vcf.gz \\
            --autosomal-coverage \$AUTO_COV \\
            -O ${prefix}_orig_filtered.vcf.gz

        gatk NuMTFilterTool \\
            -V ${prefix}_shifted_filt_tmp.vcf.gz \\
            --autosomal-coverage \$AUTO_COV \\
            -O ${prefix}_shifted_filtered.vcf.gz

        # 3h. LiftoverVcf: shifted → original coordinates
        gatk LiftoverVcf \\
            -I ${prefix}_shifted_filtered.vcf.gz \\
            -O ${prefix}_shifted_lifted.vcf.gz \\
            -CHAIN ${chain} \\
            -R ${mt_fasta} \\
            --REJECT ${prefix}_shifted_rejected.vcf.gz

        # 3i. MergeVcfs: combine non-control + lifted control variants
        gatk MergeVcfs \\
            -I ${prefix}_orig_filtered.vcf.gz \\
            -I ${prefix}_shifted_lifted.vcf.gz \\
            -O ${prefix}_mtdna.vcf.gz

        # 中間ファイルの削除
        rm -f ${prefix}_R1.fq.gz ${prefix}_R2.fq.gz ${prefix}_singleton.fq.gz \\
              ${prefix}_shifted.bam ${prefix}_shifted.bam.bai \\
              ${prefix}_orig_raw.vcf.gz* ${prefix}_shifted_raw.vcf.gz* \\
              ${prefix}_orig_filt_tmp.vcf.gz* ${prefix}_shifted_filt_tmp.vcf.gz* \\
              ${prefix}_orig_filtered.vcf.gz* ${prefix}_shifted_filtered.vcf.gz* \\
              ${prefix}_shifted_lifted.vcf.gz* ${prefix}_shifted_rejected.vcf.gz* \\
              ${prefix}_chrM_extracted.bam ${prefix}_chrM_extracted.bam.bai

    else
        echo "Pipeline mode: Single alignment (shifted reference not available)" > ${prefix}_mtdna_stats.txt

        # Fallback: original single-alignment approach
        cp ${prefix}_chrM_extracted.bam ${prefix}_chrM.bam
        cp ${prefix}_chrM_extracted.bam.bai ${prefix}_chrM.bam.bai
        rm -f ${prefix}_chrM_extracted.bam ${prefix}_chrM_extracted.bam.bai

        gatk Mutect2 \\
            -R ${fasta} \\
            -I ${prefix}_chrM.bam \\
            -L chrM \\
            --mitochondria-mode \\
            --max-mnp-distance 0 \\
            --max-reads-per-alignment-start 75 \\
            -O ${prefix}_mtdna_raw.vcf.gz

        gatk FilterMutectCalls \\
            -R ${fasta} \\
            -V ${prefix}_mtdna_raw.vcf.gz \\
            --mitochondria-mode \\
            -O ${prefix}_mtdna_filt_tmp.vcf.gz

        # NuMTFilterTool: 常染色体カバレッジに基づくNuMTフィルタリング
        gatk NuMTFilterTool \\
            -V ${prefix}_mtdna_filt_tmp.vcf.gz \\
            --autosomal-coverage \$AUTO_COV \\
            -O ${prefix}_mtdna.vcf.gz

        rm -f ${prefix}_mtdna_raw.vcf.gz* ${prefix}_mtdna_filt_tmp.vcf.gz*
    fi

    # ═══════════════════════════════════════════════════════════════════════════
    # 4. Enhanced coverage statistics
    # ═══════════════════════════════════════════════════════════════════════════
    samtools depth -a ${prefix}_chrM.bam | awk -v auto_cov="\$AUTO_COV" '
    BEGIN {min=999999; max=0; n=0; sum=0; cov10=0; cov100=0}
    {
        sum+=\$3; n++
        if (\$3 < min) min=\$3
        if (\$3 > max) max=\$3
        if (\$3 >= 10) cov10++
        if (\$3 >= 100) cov100++
    }
    END {
        mean = (n>0) ? sum/n : 0
        pct10 = (n>0) ? (cov10/n)*100 : 0
        pct100 = (n>0) ? (cov100/n)*100 : 0
        cn = (auto_cov > 0) ? (mean/auto_cov)*2 : 0
        det = (mean > 0) ? (10/mean)*100 : 100
        print "Mean mtDNA coverage:", mean
        print "Min mtDNA coverage:", min
        print "Max mtDNA coverage:", max
        printf "Genome completeness (>=10x): %.1f%%\\n", pct10
        printf "Genome completeness (>=100x): %.1f%%\\n", pct100
        print "Total positions:", n
        print "Autosomal coverage:", auto_cov
        printf "mtDNA copy number: %.1f\\n", cn
        printf "Heteroplasmy detection limit: %.1f%%\\n", det
    }' >> ${prefix}_mtdna_stats.txt

    # ═══════════════════════════════════════════════════════════════════════════
    # 5. Haplogrep3 haplogroup classification
    # ═══════════════════════════════════════════════════════════════════════════
    ${haplogrep} classify \\
        --tree phylotree-rcrs@17.2 \\
        --in ${prefix}_mtdna.vcf.gz \\
        --out ${prefix}_haplogrep.txt \\
        --extend-report 2>/dev/null \\
        || printf '"SampleID"\\t"Haplogroup"\\t"Rank"\\t"Quality"\\n"${prefix}"\\t"N/A"\\t"1"\\t"0"\\n' > ${prefix}_haplogrep.txt

    HAPLO=\$(tail -1 ${prefix}_haplogrep.txt | cut -f2 | tr -d '"')
    HAPLO_Q=\$(tail -1 ${prefix}_haplogrep.txt | cut -f4 | tr -d '"')
    echo "Haplogroup: \$HAPLO" >> ${prefix}_mtdna_stats.txt
    echo "Haplogroup quality: \$HAPLO_Q" >> ${prefix}_mtdna_stats.txt

    # ═══════════════════════════════════════════════════════════════════════════
    # 6. Annotation: gnomAD mtDNA + MITOMAP + APOGEE2
    # ═══════════════════════════════════════════════════════════════════════════
    bcftools index -tf ${prefix}_mtdna.vcf.gz

    # 6-pre. 多アレル分割 + 左寄せ正規化。
    #   これをしないと multiallelic (例: chrM:12771 G A,C) の annotate 時に
    #   bcftools が gnomAD一致アレル(G>A)へレコードを潰し、非一致アレル(G>C)が
    #   消失/誤ってgnomAD AFを継承する。アレル単位で正しく照合するため必須。
    bcftools norm -m- -f ${mt_fasta} ${prefix}_mtdna.vcf.gz -Oz -o ${prefix}_mtdna_norm.vcf.gz
    bcftools index -tf ${prefix}_mtdna_norm.vcf.gz

    # 6a. gnomAD mtDNA (population frequency + tRNA predictions)
    bcftools annotate \\
        -a ${gnomad_mt_vcf} \\
        -c CHROM,POS,REF,ALT,INFO/AN,INFO/AC_hom,INFO/AC_het,INFO/AF_hom,INFO/AF_het,INFO/mitotip_score,INFO/mitotip_trna_prediction,INFO/pon_mt_trna_prediction,INFO/pon_ml_probability_of_pathogenicity,INFO/hap_defining_variant,INFO/common_low_heteroplasmy \\
        ${prefix}_mtdna_norm.vcf.gz \\
        -Oz -o ${prefix}_mtdna_tmp1.vcf.gz
    bcftools index -t ${prefix}_mtdna_tmp1.vcf.gz

    # 6b. MITOMAP (disease associations + confirmation status)
    bcftools annotate \\
        -a ${mitomap_vcf} \\
        -c CHROM,POS,REF,ALT,INFO/MITOMAP_DISEASE,INFO/MITOMAP_STATUS \\
        ${prefix}_mtdna_tmp1.vcf.gz \\
        -Oz -o ${prefix}_mtdna_tmp2.vcf.gz
    bcftools index -t ${prefix}_mtdna_tmp2.vcf.gz

    # 6c. APOGEE2 (mtDNA-specific missense pathogenicity meta-predictor)
    bcftools annotate \\
        -a ${apogee2_vcf} \\
        -c CHROM,POS,REF,ALT,INFO/APOGEE2_score,INFO/APOGEE2_prob,INFO/APOGEE2_class,INFO/APOGEE2_gene \\
        ${prefix}_mtdna_tmp2.vcf.gz \\
        -Oz -o ${prefix}_mtdna_annotated.vcf.gz
    bcftools index -t ${prefix}_mtdna_annotated.vcf.gz

    rm -f ${prefix}_mtdna_tmp1.vcf.gz* ${prefix}_mtdna_tmp2.vcf.gz* ${prefix}_mtdna_norm.vcf.gz*

    # ═══════════════════════════════════════════════════════════════════════════
    # 7. ACMG/AMP mtDNA Classification (McCormick 2020)
    # ═══════════════════════════════════════════════════════════════════════════
    python3 ${classify_script} \\
        ${prefix}_mtdna_annotated.vcf.gz \\
        ${prefix}_mtdna_acmg.tsv \\
        --min-af 0.01 2>/dev/null \\
        || printf "CHROM\\tPOS\\tREF\\tALT\\tGene\\tConsequence\\tAF\\tgnomAD_AF\\tMITOMAP_disease\\tMITOMAP_status\\tAPOGEE2_score\\tAPOGEE2_class\\tCriteria_met\\tClassification\\tConfidence_note\\n" > ${prefix}_mtdna_acmg.tsv

    # ═══════════════════════════════════════════════════════════════════════════
    # 8. Variant count summary
    # ═══════════════════════════════════════════════════════════════════════════
    TOTAL=\$(bcftools view -H ${prefix}_mtdna.vcf.gz | wc -l)
    PASS_N=\$(bcftools view -f PASS -H ${prefix}_mtdna.vcf.gz | wc -l)
    echo "Total variants: \$TOTAL" >> ${prefix}_mtdna_stats.txt
    echo "PASS variants: \$PASS_N" >> ${prefix}_mtdna_stats.txt

    # ACMG classification summary
    # acmg.tsv columns (1-indexed): 7=FILTER, 15=Classification (col 14 is Criteria_met).
    # Headline P/LP and VUS counts are restricted to Mutect2 PASS calls — non-PASS rows
    # (possible_numt / weak_evidence low-heteroplasmy artifacts) are not clinically actionable
    # and otherwise flood the count with false P/LP. Full per-FILTER detail is in the report table.
    if [ -s "${prefix}_mtdna_acmg.tsv" ]; then
        P_COUNT=\$(awk -F'\\t' '!/^#/ && \$7=="PASS" && (\$15=="Pathogenic" || \$15=="Likely_Pathogenic")' ${prefix}_mtdna_acmg.tsv | wc -l)
        VUS_COUNT=\$(awk -F'\\t' '!/^#/ && \$7=="PASS" && \$15=="VUS"' ${prefix}_mtdna_acmg.tsv | wc -l)
        echo "ACMG P/LP variants: \$P_COUNT" >> ${prefix}_mtdna_stats.txt
        echo "ACMG VUS variants: \$VUS_COUNT" >> ${prefix}_mtdna_stats.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
        haplogrep3: 3.2.2
        bwa-mem2: \$(bwa-mem2 version 2>&1 | head -1 || echo "N/A")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | bgzip > ${prefix}_mtdna.vcf.gz
    cp ${prefix}_mtdna.vcf.gz ${prefix}_mtdna_annotated.vcf.gz
    tabix -p vcf ${prefix}_mtdna_annotated.vcf.gz || true
    echo "Mean mtDNA coverage: 0" > ${prefix}_mtdna_stats.txt
    printf '"SampleID"\\t"Haplogroup"\\t"Rank"\\t"Quality"\\n"${prefix}"\\t"N/A"\\t"1"\\t"0"\\n' > ${prefix}_haplogrep.txt
    printf "CHROM\\tPOS\\tREF\\tALT\\tGene\\tConsequence\\tAF\\tgnomAD_AF\\tMITOMAP_disease\\tMITOMAP_status\\tAPOGEE2_score\\tAPOGEE2_class\\tCriteria_met\\tClassification\\tConfidence_note\\n" > ${prefix}_mtdna_acmg.tsv
    touch ${prefix}_chrM.bam ${prefix}_chrM.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
        samtools: stub
        bcftools: stub
        haplogrep3: stub
        bwa-mem2: stub
    END_VERSIONS
    """
}
