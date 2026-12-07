process AF_FILTER {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_vep'
    publishDir "${params.outdir}/filtering/af", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*_af_filtered.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_af_filtered.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def af_max     = params.af_gnomad_max ?: 0.01
    """
    python3 /home/user/NGS/scripts/filter_vep_by_af.py \\
        ${vcf} \\
        ${prefix}_af_filtered.vcf \\
        --af-max ${af_max} \\
        --af-column MAX_AF

    bgzip -@ ${task.cpus} ${prefix}_af_filtered.vcf
    tabix -p vcf ${prefix}_af_filtered.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_af_filtered.vcf.gz ${prefix}_af_filtered.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
