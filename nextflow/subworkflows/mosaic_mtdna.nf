/*
 * Mosaic & mtDNA Analysis Subworkflow: Steps 14-15
 * Mutect2 somatic mosaic detection + mtDNA variant calling + deletion detection
 */

include { MOSAIC_MUTECT   } from '../modules/local/mosaic_mutect'
include { MTDNA_ANALYSIS  } from '../modules/local/mtdna_analysis'
include { MTDNA_DELETIONS } from '../modules/local/mtdna_deletions'

workflow MOSAIC_MTDNA {
    take:
    bam_bai         // channel: [ val(meta), bam, bai ]
    fasta           // path: reference fasta
    fasta_fai       // path: reference fasta index
    fasta_dict      // path: reference sequence dictionary
    gnomad_mt_vcf   // path: gnomAD mtDNA VCF
    gnomad_mt_tbi   // path: gnomAD mtDNA VCF index
    mitomap_vcf     // path: MITOMAP pathogenic VCF
    mitomap_tbi     // path: MITOMAP VCF index
    apogee2_vcf     // path: APOGEE2 annotation VCF
    apogee2_tbi     // path: APOGEE2 VCF index

    main:
    ch_versions = Channel.empty()

    // Step 14: Mosaic detection
    if ( params.run_mosaic ) {
        MOSAIC_MUTECT( bam_bai, fasta, fasta_fai, fasta_dict )
        ch_versions = ch_versions.mix( MOSAIC_MUTECT.out.versions )
    }

    // Step 15: mtDNA analysis (shifted ref + APOGEE2 + ACMG/AMP)
    if ( params.run_mtdna ) {
        MTDNA_ANALYSIS(
            bam_bai, fasta, fasta_fai, fasta_dict,
            gnomad_mt_vcf, gnomad_mt_tbi,
            mitomap_vcf, mitomap_tbi,
            apogee2_vcf, apogee2_tbi
        )
        ch_versions = ch_versions.mix( MTDNA_ANALYSIS.out.versions )

        // Step 15b: Large deletion detection (eKLIPse)
        MTDNA_DELETIONS( MTDNA_ANALYSIS.out.chrm_bam.join(MTDNA_ANALYSIS.out.chrm_bai) )
        ch_versions = ch_versions.mix( MTDNA_DELETIONS.out.versions )
    }

    emit:
    versions = ch_versions
}
