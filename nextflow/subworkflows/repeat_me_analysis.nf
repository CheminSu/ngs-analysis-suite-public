/*
 * Repeat & Mobile Element Analysis Subworkflow: Steps 13, 21
 * ExpansionHunter + Stranger + MEGAnE + SCRAMble
 * Tools run in parallel on BAM input.
 */

include { EXPANSION_HUNTER } from '../modules/local/expansion_hunter'
include { STRANGER         } from '../modules/local/stranger'
include { MEGANE           } from '../modules/local/megane'
include { SCRAMBLE         } from '../modules/local/scramble'

workflow REPEAT_ME_ANALYSIS {
    take:
    bam_bai   // channel: [ val(meta), bam, bai ]
    fasta     // path: reference fasta

    main:
    ch_versions = Channel.empty()
    ch_meis     = Channel.empty()

    // Step 13: ExpansionHunter (parallel) → Stranger annotation
    if ( params.run_expansion_hunter ) {
        // 性別は PED/meta.sex を使う (SEX_CHECK 連携はシングルトン v2 のみ)。
        // カタログ既定 = stranger 同梱 hg38 (EH/Stranger 共有)
        ch_repeat_catalog = params.expansion_hunter_catalog
            ? Channel.value(file(params.expansion_hunter_catalog))
            : Channel.value(file('NO_FILE'))
        ch_eh_input = bam_bai.map { meta, bam, bai -> [ meta, bam, bai, file('NO_SEX_CHECK') ] }
        EXPANSION_HUNTER( ch_eh_input, fasta, ch_repeat_catalog )
        ch_versions = ch_versions.mix( EXPANSION_HUNTER.out.versions )

        if ( params.run_stranger != false ) {
            ch_stranger_input = EXPANSION_HUNTER.out.vcf
                .join( EXPANSION_HUNTER.out.json )
                .join( EXPANSION_HUNTER.out.realigned_bam )
                .join( EXPANSION_HUNTER.out.sex )
            STRANGER( ch_stranger_input, fasta, ch_repeat_catalog )
            ch_versions = ch_versions.mix( STRANGER.out.versions )
        }
    }

    // Step 21a: MEGAnE (parallel) — k-mer based mobile element detection
    if ( params.run_megane ) {
        MEGANE( bam_bai, fasta )
        ch_versions = ch_versions.mix( MEGANE.out.versions )
    }

    // Step 21b: SCRAMble (parallel) — soft-clip based MEI detection (WES-friendly)
    if ( params.run_scramble != false ) {
        SCRAMBLE( bam_bai, fasta )
        ch_versions = ch_versions.mix( SCRAMBLE.out.versions )
        ch_meis     = SCRAMBLE.out.meis
    }

    emit:
    versions = ch_versions
    meis     = ch_meis
}
