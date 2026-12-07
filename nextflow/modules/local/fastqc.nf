process FASTQC {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/qc/fastqc", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip"),  emit: zip
    path "versions.yml",             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    fastqc \\
        --threads ${task.cpus} \\
        --outdir . \\
        ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$(fastqc --version | sed -e 's/FastQC v//')
    END_VERSIONS
    """

    stub:
    // FastQC names its output after each input file; mirror that so raw and
    // trimmed reads of the same sample do not collide downstream (MultiQC).
    def names = (reads instanceof List ? reads : [reads]).collect { it.name.replaceAll(/\.(fastq|fq)(\.gz)?$/, '') }
    def outs  = names.collect { "${it}_fastqc.html ${it}_fastqc.zip" }.join(' ')
    """
    touch ${outs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: stub
    END_VERSIONS
    """
}
