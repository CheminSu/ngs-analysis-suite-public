process PARABRICKS_FQ2BAM {
    tag "$meta.id"
    label 'process_gpu'
    label 'container_parabricks'
    // publishDir removed: SAMTOOLS_FIXMATE publishes the final corrected BAM

    input:
    tuple val(meta), path(reads)
    path  fasta
    path  known_sites

    output:
    tuple val(meta), path("*.bam"),     emit: bam
    tuple val(meta), path("*.bam.bai"), emit: bai
    tuple val(meta), path("*.recal"),   emit: recal
    path "versions.yml",                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    pbrun fq2bam \\
        --ref ${fasta} \\
        --in-fq ${reads[0]} ${reads[1]} "@RG\\tID:${prefix}\\tSM:${prefix}\\tPL:ILLUMINA\\tLB:lib1\\tPU:${prefix}" \\
        --knownSites ${known_sites} \\
        --out-bam ${prefix}.bam \\
        --out-recal-file ${prefix}.recal \\
        --low-memory \\
        --num-gpus 1

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        parabricks: \$(pbrun version 2>&1 | grep 'pbrun' | sed 's/.*version //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam ${prefix}.bam.bai ${prefix}.recal

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        parabricks: stub
    END_VERSIONS
    """
}
