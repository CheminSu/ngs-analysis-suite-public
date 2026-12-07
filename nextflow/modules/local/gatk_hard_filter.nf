/*
 * GATK Best Practices Hard Filtering for Germline Short Variants
 *
 * Applies recommended hard filters separately for SNPs and Indels,
 * then merges back into a single VCF with FILTER tags.
 *
 * References:
 *   - DePristo et al., Nature Genetics 43:491-498, 2011 (VQSR/filtering framework)
 *   - Van der Auwera et al., Curr Protoc Bioinformatics 43:11.10.1-33, 2013
 *   - https://gatk.broadinstitute.org/hc/en-us/articles/360035890471
 */

process GATK_HARD_FILTER {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'

    input:
    tuple val(meta), path(vcf)
    path  fasta
    path  fasta_fai
    path  fasta_dict

    output:
    tuple val(meta), path("*_hard_filtered.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_hard_filtered.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml",                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def snp_filter = "QD < ${params.gatk_snp_qd} || FS > ${params.gatk_snp_fs} || SOR > ${params.gatk_snp_sor} || MQ < ${params.gatk_snp_mq} || MQRankSum < ${params.gatk_snp_mqrs} || ReadPosRankSum < ${params.gatk_snp_rprs}"
    def indel_filter = "QD < ${params.gatk_indel_qd} || FS > ${params.gatk_indel_fs} || SOR > ${params.gatk_indel_sor} || ReadPosRankSum < ${params.gatk_indel_rprs}"
    """
    # 入力VCFにインデックスがない場合に備えて生成
    gatk IndexFeatureFile -I ${vcf}

    # Step 1: Select and filter SNPs
    gatk SelectVariants \\
        -R ${fasta} \\
        -V ${vcf} \\
        --select-type-to-include SNP \\
        -O ${prefix}_snps_raw.vcf.gz

    gatk VariantFiltration \\
        -R ${fasta} \\
        -V ${prefix}_snps_raw.vcf.gz \\
        --filter-expression "${snp_filter}" \\
        --filter-name "GATK_SNP_HardFilter" \\
        -O ${prefix}_snps_filtered.vcf.gz

    # Step 2: Select and filter Indels
    gatk SelectVariants \\
        -R ${fasta} \\
        -V ${vcf} \\
        --select-type-to-include INDEL \\
        --select-type-to-include MIXED \\
        --select-type-to-include MNP \\
        --select-type-to-include SYMBOLIC \\
        -O ${prefix}_indels_raw.vcf.gz

    gatk VariantFiltration \\
        -R ${fasta} \\
        -V ${prefix}_indels_raw.vcf.gz \\
        --filter-expression "${indel_filter}" \\
        --filter-name "GATK_Indel_HardFilter" \\
        -O ${prefix}_indels_filtered.vcf.gz

    # Step 3: Merge filtered SNPs + Indels
    gatk MergeVcfs \\
        -I ${prefix}_snps_filtered.vcf.gz \\
        -I ${prefix}_indels_filtered.vcf.gz \\
        -O ${prefix}_hard_filtered.vcf.gz

    # Cleanup intermediate files
    rm -f ${prefix}_snps_raw.vcf.gz* ${prefix}_indels_raw.vcf.gz*
    rm -f ${prefix}_snps_filtered.vcf.gz* ${prefix}_indels_filtered.vcf.gz*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cp ${vcf} ${prefix}_hard_filtered.vcf.gz
    touch ${prefix}_hard_filtered.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
    END_VERSIONS
    """
}
