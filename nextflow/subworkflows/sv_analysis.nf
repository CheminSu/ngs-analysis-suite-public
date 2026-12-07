/*
 * SV Analysis Subworkflow: Steps 16-19
 * Manta + Delly + Smoove → SURVIVOR merge
 * Individual SV callers run in parallel; SURVIVOR merges results.
 */

include { MANTA          } from '../modules/local/manta'
include { DELLY          } from '../modules/local/delly'
include { SMOOVE         } from '../modules/local/smoove'
include { SURVIVOR_MERGE } from '../modules/local/survivor_merge'
include { GRIDSS         } from '../modules/local/gridss'
include { ANNOTSV as ANNOTSV_MANTA    } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_DELLY    } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_SMOOVE   } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_SURVIVOR } from '../modules/local/annotsv'

workflow SV_ANALYSIS {
    take:
    bam_bai          // channel: [ val(meta), bam, bai ]
    fasta            // path: reference fasta
    fasta_fai        // path: reference fasta index
    delly_exclude    // path: Delly exclude regions

    main:
    ch_versions    = Channel.empty()
    ch_sv_vcfs     = Channel.empty()

    // GRIDSS2 (WGS: 局所アセンブリ, BP精度最良 — 既定OFF, run_gridss=true で有効)
    if ( params.containsKey('run_gridss') && params.run_gridss ) {
        GRIDSS( bam_bai, fasta, fasta_fai )
        ch_versions = ch_versions.mix( GRIDSS.out.versions )
    }

    // Step 16: Manta (parallel)
    if ( params.run_manta ) {
        MANTA( bam_bai, fasta, fasta_fai )
        ch_versions = ch_versions.mix( MANTA.out.versions )
        ch_sv_vcfs  = ch_sv_vcfs.mix( MANTA.out.sv_vcf )

        if ( params.run_annotsv ) {
            ANNOTSV_MANTA( MANTA.out.sv_vcf, 'manta' )
        }
    }

    // Step 17: Delly (parallel)
    if ( params.run_delly ) {
        DELLY( bam_bai, fasta, delly_exclude )
        ch_versions = ch_versions.mix( DELLY.out.versions )
        ch_sv_vcfs  = ch_sv_vcfs.mix( DELLY.out.vcf )

        if ( params.run_annotsv ) {
            ANNOTSV_DELLY( DELLY.out.vcf, 'delly' )
        }
    }

    // Step 18: Smoove (parallel)
    if ( params.run_smoove ) {
        SMOOVE( bam_bai, fasta, fasta_fai )
        ch_versions = ch_versions.mix( SMOOVE.out.versions )
        ch_sv_vcfs  = ch_sv_vcfs.mix( SMOOVE.out.vcf )

        if ( params.run_annotsv ) {
            ANNOTSV_SMOOVE( SMOOVE.out.vcf, 'smoove' )
        }
    }

    // Step 19: SURVIVOR merge (after individual callers)
    if ( params.run_survivor ) {
        ch_survivor_input = ch_sv_vcfs
            .map { meta, vcf -> vcf }
            .collect()
            .map { vcfs ->
                def meta = [id: 'merged_sv']
                [ meta, vcfs ]
            }

        SURVIVOR_MERGE( ch_survivor_input )
        ch_versions = ch_versions.mix( SURVIVOR_MERGE.out.versions )

        if ( params.run_annotsv ) {
            ANNOTSV_SURVIVOR( SURVIVOR_MERGE.out.vcf, 'survivor' )
        }
    }

    emit:
    versions = ch_versions
}
