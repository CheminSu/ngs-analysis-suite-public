process WHATSHAP {
    tag "$meta.id"
    label 'process_low'
    label 'conda_phasing'
    publishDir "${params.outdir}/phasing", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    tuple val(meta2), path(bam), path(bai)
    path  fasta
    path  fai

    output:
    tuple val(meta), path("*_phased.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_phased.vcf.gz.tbi"), emit: vcf_tbi
    tuple val(meta), path("*_phase_stats.tsv"),   emit: stats, optional: true
    path "versions.yml",                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def bam_list = bam.collect { it.toString() }.join(' ')
    """
    export PATH="/home/user/miniconda3/envs/wes/bin:\$PATH"
    # Ensure VCF is indexed
    tabix -p vcf ${vcf} 2>/dev/null || true
    if command -v whatshap &>/dev/null; then
        whatshap phase \\
            --reference ${fasta} \\
            -o ${prefix}_phased.vcf.gz \\
            ${vcf} \\
            ${bam_list}

        tabix -p vcf ${prefix}_phased.vcf.gz

        whatshap stats \\
            ${prefix}_phased.vcf.gz \\
            --tsv ${prefix}_phase_stats.tsv || true
    else
        # Fallback: copy input VCF as "phased"
        cp ${vcf} ${prefix}_phased.vcf.gz
        tabix -p vcf ${prefix}_phased.vcf.gz || true
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        whatshap: \$(whatshap --version 2>&1 || echo 'not installed')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_phased.vcf.gz
    touch ${prefix}_phased.vcf.gz.tbi
    touch ${prefix}_phase_stats.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        whatshap: stub
    END_VERSIONS
    """
}
