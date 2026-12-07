process SLIVAR_TO_EXCEL {
    tag "$meta.id"
    label 'process_low'
    label 'conda_vep'
    publishDir "${params.outdir}/excel", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*_slivar_*.xlsx"), emit: excel
    path "versions.yml",                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def mode   = params.excel_mode ?: 'standard'
    def script = params.slivar_to_excel_script
    """
    for v in ${vcf}; do
        base=\$(basename "\$v" .vcf.gz)
        # Skip empty VCFs (no header = invalid for pysam)
        if ! bcftools view -h "\$v" > /dev/null 2>&1; then
            python3 -c "import openpyxl; wb=openpyxl.Workbook(); wb.active.append(['No variants found']); wb.save('\${base}.xlsx')"
            continue
        fi
        python3 ${script} --mode ${mode} "\$v" "\${base}.xlsx"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar_to_excel: "pysam-based"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_slivar_trio.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar_to_excel: stub
    END_VERSIONS
    """
}
