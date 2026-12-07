/*
 * Reporting Subworkflow: Step 11 (MultiQC)
 * Aggregates all QC outputs into a unified report.
 */

include { MULTIQC } from '../modules/local/multiqc'

workflow REPORTING {
    take:
    multiqc_files   // channel: path (collected QC files)

    main:
    ch_versions = Channel.empty()

    MULTIQC( multiqc_files )
    ch_versions = ch_versions.mix( MULTIQC.out.versions )

    emit:
    report   = MULTIQC.out.report
    data     = MULTIQC.out.data
    versions = ch_versions
}
