/*
 * Ancestry Estimation: Somalier for relatedness + ancestry
 *
 * Uses somalier extract + relate for ancestry PCA against 1000 Genomes
 * Critical for Singleton: correct population frequency DB selection
 */
process ANCESTRY_ESTIMATION {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/qc/ancestry", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  somalier_sites  // sites.hg38.vcf.gz

    output:
    tuple val(meta), path("*.somalier"),         emit: extract
    tuple val(meta), path("*_ancestry.tsv"),     emit: ancestry
    tuple val(meta), path("*.html"),             emit: html, optional: true
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def ancestry_labels = params.somalier_ancestry_labels ?: ''
    """
    export PATH="/home/user/NGS/tools/somalier:\$PATH"
    if command -v somalier &>/dev/null && [ "${somalier_sites}" != "NO_FILE" ]; then
        # Extract informative sites from BAM
        somalier extract \\
            -d . \\
            --sites ${somalier_sites} \\
            -f ${fasta} \\
            ${bam} || true

        # Run ancestry estimation if 1000G labels available
        if [ -n "${ancestry_labels}" ] && [ -f "${ancestry_labels}" ]; then
            somalier ancestry \\
                --labels ${ancestry_labels} \\
                -o ${prefix}_ancestry \\
                *.somalier || true

            if [ -f ${prefix}_ancestry.somalier-ancestry.tsv ]; then
                mv ${prefix}_ancestry.somalier-ancestry.tsv ${prefix}_ancestry.tsv
            fi
        fi
    fi

    # Fallback
    if [ ! -f ${prefix}_ancestry.tsv ]; then
        echo -e "sample_id\\tpredicted_ancestry\\tprobability" > ${prefix}_ancestry.tsv
        echo -e "${prefix}\\tNA\\tNA" >> ${prefix}_ancestry.tsv
    fi
    touch ${prefix}.somalier

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        somalier: \$(somalier version 2>&1 | head -1 || echo 'not installed')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.somalier
    echo -e "sample_id\\tpredicted_ancestry\\tprobability" > ${prefix}_ancestry.tsv
    echo -e "${prefix}\\tEAS\\t0.95" >> ${prefix}_ancestry.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        somalier: stub
    END_VERSIONS
    """
}
