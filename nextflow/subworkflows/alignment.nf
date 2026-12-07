/*
 * Alignment Subworkflow: Step 2
 * Parabricks fq2bam (GPU) with BQSR + samtools fixmate for BAM compatibility
 */

include { PARABRICKS_FQ2BAM } from '../modules/local/parabricks_fq2bam'
include { SAMTOOLS_FIXMATE   } from '../modules/local/samtools_fixmate'
include { ALT_RESCUE         } from '../modules/local/alt_rescue'

workflow ALIGNMENT {
    take:
    reads        // channel: [ val(meta), [ reads ] ]
    fasta        // path: reference fasta
    known_sites  // path: known sites VCF

    main:
    ch_versions = Channel.empty()

    // Step 2: GPU-accelerated alignment + BQSR
    PARABRICKS_FQ2BAM( reads, fasta, known_sites )
    ch_versions = ch_versions.mix( PARABRICKS_FQ2BAM.out.versions )

    // Fix Parabricks BAM mate reference index corruption (PBBinBamFile bug)
    ch_pb_bam = PARABRICKS_FQ2BAM.out.bam
        .join( PARABRICKS_FQ2BAM.out.bai )
    SAMTOOLS_FIXMATE( ch_pb_bam )
    ch_versions = ch_versions.mix( SAMTOOLS_FIXMATE.out.versions )

    // ALT rescue (2026-08-21): Parabricks は hg38 .alt を無視し ALT 重複領域が MAPQ 0 になる。
    // ALT 該当リードだけ bwa-mem2 alt-aware で再整列してマージ (CNV/SNV の盲点を回復)。
    // PoN (pon_v3_altrescue) と同時に有効化すること。
    if ( params.run_alt_rescue ) {
        ALT_RESCUE( SAMTOOLS_FIXMATE.out.bam.join( SAMTOOLS_FIXMATE.out.bai ), fasta )
        ch_versions = ch_versions.mix( ALT_RESCUE.out.versions )
        ch_final_bam = ALT_RESCUE.out.bam
        ch_final_bai = ALT_RESCUE.out.bai
    } else {
        ch_final_bam = SAMTOOLS_FIXMATE.out.bam
        ch_final_bai = SAMTOOLS_FIXMATE.out.bai
    }

    emit:
    bam      = ch_final_bam                  // channel: [ val(meta), bam ]
    bai      = ch_final_bai                  // channel: [ val(meta), bai ]
    versions = ch_versions                   // channel: [ versions.yml ]
}
