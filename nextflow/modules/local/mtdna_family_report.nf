/*
 * mtDNA Family Report - Trio-level mtDNA analysis summary
 * Combines per-sample mtDNA results into a single Excel report.
 * Includes: maternal inheritance check, de novo variants,
 * heteroplasmy comparison, and full variant table.
 */
process MTDNA_FAMILY_REPORT {
    tag "mtdna_family_report"
    label 'process_low'
    label 'conda_vep'
    publishDir "${params.outdir}/mtdna", mode: 'copy'

    input:
    val trigger      // synchronization signal from MOSAIC_MTDNA
    val role_map     // "sampleA:proband,sampleB:mother,sampleC:father"

    output:
    path "mtdna_family_report.xlsx", emit: report, optional: true
    path "versions.yml",            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def script_path = params.mtdna_family_report_script
    def outdir      = params.outdir
    def prefix      = params.sample_prefix ?: ''
    """
    python3 "${script_path}" \\
        --results-dir "${outdir}/mtdna" \\
        --role-map "${role_map}" \\
        --output mtdna_family_report.xlsx \\
        --sample-prefix "${prefix}" \\
        || echo "WARNING: mtDNA family report generation failed (non-fatal)"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mtdna_family_report: "v1.0"
    END_VERSIONS
    """

    stub:
    """
    touch mtdna_family_report.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mtdna_family_report: stub
    END_VERSIONS
    """
}
