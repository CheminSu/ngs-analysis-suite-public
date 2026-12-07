process VCF_TO_EXCEL {
    tag "$meta.id"
    label 'process_high'
    label 'conda_vep'
    publishDir "${params.outdir}/excel", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.xlsx"), emit: excel
    path "versions.yml",             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def mode   = params.excel_mode ?: 'standard'
    def script = params.vcf_to_excel_script
    """
    python3 ${script} \\
        --mode ${mode} \\
        ${vcf} ${prefix}.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vcf_to_excel: "pysam-based"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vcf_to_excel: stub
    END_VERSIONS
    """
}
