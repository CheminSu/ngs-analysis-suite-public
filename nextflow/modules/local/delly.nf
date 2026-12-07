process DELLY {
    tag "$meta.id"
    label 'process_high'
    label 'conda_delly'
    publishDir "${params.outdir}/sv/delly", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  exclude_regions

    output:
    tuple val(meta), path("*_delly.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_delly.vcf.gz.tbi"), emit: vcf_tbi, optional: true
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def exclude = exclude_regions ? "-x ${exclude_regions}" : ''
    """
    delly call \\
        -g ${fasta} \\
        ${exclude} \\
        -o ${prefix}_delly.bcf \\
        ${bam}

    bcftools view ${prefix}_delly.bcf \\
        -Oz -o ${prefix}_delly.vcf.gz
    tabix -p vcf ${prefix}_delly.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        delly: \$(delly --version 2>&1 | head -1 | sed 's/DELLY //' || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_delly.vcf.gz
    touch ${prefix}_delly.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        delly: stub
    END_VERSIONS
    """
}
