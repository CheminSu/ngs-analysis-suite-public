/*
 * QC Subworkflow: Step 1a-1c
 * FastQC (raw) → fastp → FastQC (clean)
 */

include { FASTQC as FASTQC_RAW   } from '../modules/local/fastqc'
include { FASTQC as FASTQC_CLEAN } from '../modules/local/fastqc'
include { FASTP                  } from '../modules/local/fastp'

workflow QC {
    take:
    reads   // channel: [ val(meta), [ reads ] ]

    main:
    ch_versions = Channel.empty()

    // Step 1a: FastQC on raw reads
    FASTQC_RAW( reads )
    ch_versions = ch_versions.mix( FASTQC_RAW.out.versions )

    // Step 1b: fastp trimming
    FASTP( reads )
    ch_versions = ch_versions.mix( FASTP.out.versions )

    // Step 1c: FastQC on clean reads
    FASTQC_CLEAN( FASTP.out.reads )
    ch_versions = ch_versions.mix( FASTQC_CLEAN.out.versions )

    emit:
    clean_reads     = FASTP.out.reads           // channel: [ val(meta), [ reads ] ]
    fastqc_raw_html = FASTQC_RAW.out.html       // channel: [ val(meta), [ html ] ]
    fastqc_raw_zip  = FASTQC_RAW.out.zip        // channel: [ val(meta), [ zip ] ]
    fastp_json      = FASTP.out.json            // channel: [ val(meta), json ]
    fastp_html      = FASTP.out.html            // channel: [ val(meta), html ]
    fastqc_clean_html = FASTQC_CLEAN.out.html   // channel: [ val(meta), [ html ] ]
    fastqc_clean_zip  = FASTQC_CLEAN.out.zip    // channel: [ val(meta), [ zip ] ]
    versions        = ch_versions               // channel: [ versions.yml ]
}
