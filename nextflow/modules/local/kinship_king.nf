process KINSHIP_KING {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/kinship", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*_kinship*"), emit: results
    path "versions.yml",                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def plink_bin = params.plink_bin
    """
    # Convert VCF to PLINK format
    ${plink_bin} --vcf ${vcf} \\
        --vcf-half-call missing \\
        --make-bed \\
        --out ${prefix}_plink \\
        --allow-extra-chr \\
        --double-id

    # Run IBD/kinship analysis (PLINK1.9 --genome)
    ${plink_bin} --bfile ${prefix}_plink \\
        --genome \\
        --out ${prefix}_kinship \\
        --allow-extra-chr

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: \$(${plink_bin} --version 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_kinship.kin0

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: stub
    END_VERSIONS
    """
}
