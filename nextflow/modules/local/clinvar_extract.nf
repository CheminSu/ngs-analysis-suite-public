process CLINVAR_EXTRACT {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_vep'
    publishDir "${params.outdir}/clinvar", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*_clinvar_PLP.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_clinvar_PLP.vcf.gz.tbi"), emit: vcf_tbi
    tuple val(meta), path("*_clinvar_PLP.xlsx"),        emit: excel, optional: true
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def excel_mode = params.excel_mode ?: 'comprehensive'
    """
    # Step 1: Filter ClinVar P/LP variants (VCF only, no Excel)
    python3 /home/user/NGS/scripts/extract_clinvar_plp_fast.py \\
        ${vcf} \\
        ${prefix}_clinvar_PLP.vcf.gz \\
        --threads ${task.cpus}

    # Ensure tabix index exists
    if [ ! -f "${prefix}_clinvar_PLP.vcf.gz.tbi" ]; then
        tabix -f -p vcf ${prefix}_clinvar_PLP.vcf.gz || true
    fi

    # Step 2: Generate comprehensive Excel with all annotations
    VARIANT_COUNT=\$(bcftools view -H ${prefix}_clinvar_PLP.vcf.gz 2>/dev/null | wc -l || echo "0")
    if [ "\$VARIANT_COUNT" -gt 0 ]; then
        python3 ${params.vcf_to_excel_script} \\
            ${prefix}_clinvar_PLP.vcf.gz \\
            ${prefix}_clinvar_PLP.xlsx \\
            --mode ${excel_mode}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clinvar_extract: "pysam-based"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_clinvar_PLP.vcf.gz ${prefix}_clinvar_PLP.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clinvar_extract: stub
    END_VERSIONS
    """
}
