process MULTIQC {
    tag "multiqc"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path multiqc_files

    output:
    path "*_multiqc_report.html", emit: report
    path "*_multiqc_report_data",  emit: data
    path "versions.yml",          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    multiqc \\
        --force \\
        --title "NGS Pipeline QC Report" \\
        --filename pipeline_multiqc_report \\
        .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/.*version //')
    END_VERSIONS
    """

    stub:
    """
    touch pipeline_multiqc_report.html
    mkdir -p pipeline_multiqc_report_data

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: stub
    END_VERSIONS
    """
}
