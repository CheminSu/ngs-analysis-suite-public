process GATK_GENOTYPEGVCFS {
    tag "joint_gatk"
    label 'process_medium'
    label 'conda_gatk'
    publishDir "${params.outdir}/variant_calling/gatk", mode: 'copy'

    input:
    tuple val(meta), path(gvcfs), path(tbis)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  known_sites
    path  known_sites_idx

    output:
    tuple val(meta), path("*_joint_gatk.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_joint_gatk.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def gvcf_args = gvcfs.collect { "-V ${it}" }.join(' ')
    """
    # Step 1: CombineGVCFs
    gatk CombineGVCFs \\
        -R ${fasta} \\
        ${gvcf_args} \\
        -O ${prefix}_combined.g.vcf.gz

    # Step 2: GenotypeGVCFs
    gatk GenotypeGVCFs \\
        -R ${fasta} \\
        -V ${prefix}_combined.g.vcf.gz \\
        -D ${known_sites} \\
        -O ${prefix}_joint_gatk.vcf.gz

    # Clean up intermediate
    rm -f ${prefix}_combined.g.vcf.gz ${prefix}_combined.g.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_joint_gatk.vcf.gz ${prefix}_joint_gatk.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
    END_VERSIONS
    """
}
