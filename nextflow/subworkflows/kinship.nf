/*
 * Kinship Subworkflow: Step 23 (Trio only)
 * PLINK/KING kinship verification
 */

include { KINSHIP_KING } from '../modules/local/kinship_king'

workflow KINSHIP {
    take:
    vcf_tbi   // channel: [ val(meta), vcf, tbi ]

    main:
    ch_versions = Channel.empty()

    KINSHIP_KING( vcf_tbi )
    ch_versions = ch_versions.mix( KINSHIP_KING.out.versions )

    emit:
    results  = KINSHIP_KING.out.results
    versions = ch_versions
}
