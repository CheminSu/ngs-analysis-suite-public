process UNIFIED_SV_CNV_REPORT {
    tag "unified_report"
    label 'process_low'
    label 'conda_vep'
    publishDir "${params.outdir}/sv_cnv_integrated", mode: 'copy'

    input:
    val trigger     // synchronization signal from upstream processes
    val proband_id
    val father_id
    val mother_id
    val family_id

    output:
    path "unified_pathogenic_report.xlsx", emit: report, optional: true
    path "sv_cnv_dashboard.html",          emit: dashboard, optional: true
    path "versions.yml",                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def script_path = params.unified_sv_cnv_script
    def outdir      = params.outdir
    def prefix      = params.sample_prefix ?: ''
    def prefix_arg  = prefix ? "--sample-prefix \"${prefix}\"" : ''
    """
    python3 "${script_path}" \\
        --results-dir "${outdir}" \\
        --output unified_pathogenic_report.xlsx \\
        ${prefix_arg} \\
        --proband-id "${proband_id}" \\
        --father-id "${father_id}" \\
        --mother-id "${mother_id}" \\
        || echo "WARNING: Unified SV/CNV report generation failed (non-fatal)"

    # Generate interactive HTML dashboard from XLSX
    if [ -f unified_pathogenic_report.xlsx ]; then
        python3 ${projectDir}/bin/sv_cnv_report.py \\
            --xlsx unified_pathogenic_report.xlsx \\
            --output sv_cnv_dashboard.html \\
            --family-id "${family_id}" \\
            || echo "WARNING: SV/CNV HTML dashboard generation failed (non-fatal)"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        unified_sv_cnv_analysis: "v1.2"
    END_VERSIONS
    """

    stub:
    """
    touch unified_pathogenic_report.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        unified_sv_cnv_analysis: stub
    END_VERSIONS
    """
}
