process GATK_HAPLOTYPECALLER {
    tag "$meta.id"
    label 'process_high'
    label 'conda_gatk'
    publishDir "${params.outdir}/variant_calling/gatk", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  known_sites
    path  known_sites_idx

    output:
    tuple val(meta), path("*.g.vcf.gz"),     emit: gvcf
    tuple val(meta), path("*.g.vcf.gz.tbi"), emit: gvcf_tbi
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    gatk HaplotypeCaller \\
        -R ${fasta} \\
        -I ${bam} \\
        -O ${prefix}_gatk.g.vcf.gz \\
        -ERC GVCF \\
        --native-pair-hmm-threads ${task.cpus} \\
        -D ${known_sites}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_gatk.g.vcf.gz ${prefix}_gatk.g.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
    END_VERSIONS
    """
}
