/*
 * Phasing Subworkflow: Step 20
 * WhatsHap read-based phasing
 */

include { WHATSHAP } from '../modules/local/whatshap'

workflow PHASING {
    take:
    vcf_tbi   // channel: [ val(meta), vcf, tbi ]
    bam_bai   // channel: [ val(meta), bam, bai ]
    fasta     // path: reference fasta
    fasta_fai // path: reference fasta index

    main:
    ch_versions = Channel.empty()

    // Step 20: WhatsHap phasing
    WHATSHAP( vcf_tbi, bam_bai, fasta, fasta_fai )
    ch_versions = ch_versions.mix( WHATSHAP.out.versions )

    emit:
    phased_vcf = WHATSHAP.out.vcf
    stats      = WHATSHAP.out.stats
    versions   = ch_versions
}
