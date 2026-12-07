process SMOOVE {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_smoove'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/sv/smoove", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai

    output:
    tuple val(meta), path("*_smoove.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_smoove.vcf.gz.tbi"), emit: vcf_tbi, optional: true
    path "versions.yml",                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Sanitize sample name: replace non-ASCII characters with ASCII equivalents
    SAFE_NAME=\$(echo "${prefix}" | sed 's/[０-９]/0123456789/g; s/[Ａ-Ｚ]/ABCDEFGHIJKLMNOPQRSTUVWXYZ/g; s/[ａ-ｚ]/abcdefghijklmnopqrstuvwxyz/g' | tr -cd '[:print:]' | sed 's/[^A-Za-z0-9._-]/_/g')
    if [ "\$SAFE_NAME" != "${prefix}" ]; then
        echo "WARNING: Sample name sanitized for smoove: '${prefix}' -> '\$SAFE_NAME'" >&2
    fi

    smoove call \\
        --name \$SAFE_NAME \\
        --fasta ${fasta} \\
        --processes ${task.cpus} \\
        --genotype \\
        --outdir . \\
        ${bam}

    # Rename output to original prefix
    mv \${SAFE_NAME}-smoove.genotyped.vcf.gz ${prefix}_smoove.vcf.gz || true
    tabix -p vcf ${prefix}_smoove.vcf.gz || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        smoove: \$(smoove --version 2>&1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_smoove.vcf.gz
    touch ${prefix}_smoove.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        smoove: stub
    END_VERSIONS
    """
}
