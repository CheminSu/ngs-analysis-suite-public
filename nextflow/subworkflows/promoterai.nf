/*
 * PromoterAI Subworkflow: Step 22
 * Promoter variant expression impact prediction (GPU-accelerated)
 */

include { PROMOTERAI_PREDICT } from '../modules/local/promoterai_predict'

workflow PROMOTERAI {
    take:
    vcf          // channel: [ val(meta), vcf ]
    model_dir    // path: PromoterAI model directory
    promoter_bed // path: promoter regions BED
    gencode_gtf  // path: GENCODE GTF annotation

    main:
    ch_versions = Channel.empty()

    PROMOTERAI_PREDICT( vcf, model_dir, promoter_bed, gencode_gtf )
    ch_versions = ch_versions.mix( PROMOTERAI_PREDICT.out.versions )

    emit:
    predictions = PROMOTERAI_PREDICT.out.predictions
    versions    = ch_versions
}
