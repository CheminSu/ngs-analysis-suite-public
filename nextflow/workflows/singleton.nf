/*
 * Singleton Analysis Workflow
 * 20-step single-sample analysis pipeline.
 *
 * Wraps the logic from run_singleton_pipeline_v6_optimized.sh into Nextflow DSL2
 * with automatic parallelization of independent steps.
 */

include { QC                  } from '../subworkflows/qc'
include { ALIGNMENT           } from '../subworkflows/alignment'
include { VARIANT_CALLING     } from '../subworkflows/variant_calling'
include { DOWNSTREAM_ANALYSIS as DV_DOWNSTREAM   } from '../subworkflows/downstream_analysis'
include { DOWNSTREAM_ANALYSIS as GATK_DOWNSTREAM } from '../subworkflows/downstream_analysis'
include { CNV_ANALYSIS        } from '../subworkflows/cnv_analysis'
include { SV_ANALYSIS         } from '../subworkflows/sv_analysis'
include { REPEAT_ME_ANALYSIS  } from '../subworkflows/repeat_me_analysis'
include { PHASING             } from '../subworkflows/phasing'
include { MOSAIC_MTDNA        } from '../subworkflows/mosaic_mtdna'
include { PROMOTERAI          } from '../subworkflows/promoterai'
include { REPORTING           } from '../subworkflows/reporting'
include { GATK_HARD_FILTER      } from '../modules/local/gatk_hard_filter'
include { MERGE_GATK_DV         } from '../modules/local/merge_callers'
include { UNIFIED_SV_CNV_REPORT } from '../modules/local/unified_sv_cnv_report'
include { PIPELINE_SUMMARY   } from '../modules/local/pipeline_summary'

workflow SINGLETON {
    take:
    samplesheet   // channel: parsed samplesheet rows

    main:
    ch_versions = Channel.empty()

    // ── Parse samplesheet ────────────────────────────────────────────────────
    ch_reads = samplesheet
        .map { row ->
            def meta = [
                id:          row.sample,
                sex:         row.sex ?: 'unknown',
                proband_id:  row.sample
            ]
            [ meta, [ file(row.fastq_1), file(row.fastq_2) ] ]
        }

    // Reference file channels
    ch_fasta       = file( params.fasta, checkIfExists: true )
    ch_fasta_fai   = file( "${params.fasta}.fai", checkIfExists: true )
    ch_fasta_dict  = file( params.fasta.replaceAll(/\.fasta$/, '.dict'), checkIfExists: true )
    ch_known_sites     = file( params.known_sites, checkIfExists: true )
    ch_known_sites_idx = file( "${params.known_sites}.idx", checkIfExists: true )
    ch_vep_cache   = file( params.vep_cache, checkIfExists: true )
    ch_dbnsfp      = file( params.dbnsfp, checkIfExists: true )
    ch_dbnsfp_gene = file( params.dbnsfp_gene, checkIfExists: true )
    ch_spliceai_snv   = file( params.spliceai_snv, checkIfExists: true )
    ch_spliceai_indel = file( params.spliceai_indel, checkIfExists: true )
    ch_clinvar_vcf = file( params.clinvar_vcf, checkIfExists: true )
    ch_hgmd_vcf    = file( params.hgmd_vcf, checkIfExists: true )
    ch_cadd_snv    = file( params.cadd_snv, checkIfExists: true )
    ch_cadd_indel  = file( params.cadd_indel, checkIfExists: true )
    ch_slivar_gnomad = file( params.slivar_gnomad, checkIfExists: true )
    ch_slivar_js   = file( params.slivar_js, checkIfExists: true )
    ch_delly_exclude = params.delly_exclude ? file( params.delly_exclude ) : []
    ch_target_bed = params.target_bed ? file( params.target_bed, checkIfExists: true ) : file('NO_TARGET_BED')

    // mtDNA database channels
    ch_gnomad_mt_vcf = params.gnomad_mt_vcf ? file( params.gnomad_mt_vcf, checkIfExists: true ) : []
    ch_gnomad_mt_tbi = params.gnomad_mt_vcf ? file( "${params.gnomad_mt_vcf}.tbi", checkIfExists: true ) : []
    ch_mitomap_vcf   = params.mitomap_vcf ? file( params.mitomap_vcf, checkIfExists: true ) : []
    ch_mitomap_tbi   = params.mitomap_vcf ? file( "${params.mitomap_vcf}.tbi", checkIfExists: true ) : []
    ch_apogee2_vcf   = params.apogee2_vcf ? file( params.apogee2_vcf, checkIfExists: true ) : []
    ch_apogee2_tbi   = params.apogee2_vcf ? file( "${params.apogee2_vcf}.tbi", checkIfExists: true ) : []

    // PED file (optional for singleton)
    // Use dummy PED for singleton so Exomiser/Slivar processes are not skipped
    // (Exomiser module removes ped line for single-sample VCFs automatically)
    ch_ped = params.ped ? file( params.ped, checkIfExists: true ) : file('NO_PED')

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 1: QC
    // ═══════════════════════════════════════════════════════════════════════════
    QC( ch_reads )
    ch_versions = ch_versions.mix( QC.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 2: Alignment
    // ═══════════════════════════════════════════════════════════════════════════
    ALIGNMENT( QC.out.clean_reads, ch_fasta, ch_known_sites )
    ch_versions = ch_versions.mix( ALIGNMENT.out.versions )

    ch_bam_bai = ALIGNMENT.out.bam
        .join( ALIGNMENT.out.bai )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 3: Variant Calling
    // ═══════════════════════════════════════════════════════════════════════════
    VARIANT_CALLING( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_known_sites, ch_known_sites_idx )
    ch_versions = ch_versions.mix( VARIANT_CALLING.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Steps 4-7: Downstream Analysis (DV + GATK in parallel)
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_deepvariant ) {
        ch_dv_vcf_tbi = VARIANT_CALLING.out.dv_vcf
            .map { meta, vcf ->
                [ meta, vcf, file("${vcf}.tbi") ]
            }
        DV_DOWNSTREAM(
            ch_dv_vcf_tbi,
            ch_fasta, ch_vep_cache, ch_dbnsfp, ch_dbnsfp_gene,
            ch_spliceai_snv, ch_spliceai_indel,
            ch_clinvar_vcf, ch_hgmd_vcf,
            ch_cadd_snv, ch_cadd_indel,
            ch_ped, ch_slivar_gnomad, ch_slivar_js
        )
        ch_versions = ch_versions.mix( DV_DOWNSTREAM.out.versions )
    }

    if ( params.run_gatk ) {
        // ── GATK Best Practices Hard Filtering ─────────────────────────────
        // GATK HaplotypeCaller requires explicit site-level quality filters
        // (QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum) per GATK Best Practices.
        // DeepVariant uses its own ML-based quality model → no hard filter needed.
        // Reference: DePristo et al., Nat Genet 43:491-498, 2011
        if ( params.run_gatk_hard_filter ) {
            GATK_HARD_FILTER(
                VARIANT_CALLING.out.gatk_vcf,
                ch_fasta, ch_fasta_fai, ch_fasta_dict
            )
            ch_versions = ch_versions.mix( GATK_HARD_FILTER.out.versions )
            ch_gatk_vcf_tbi = GATK_HARD_FILTER.out.vcf
                .join( GATK_HARD_FILTER.out.vcf_tbi )
        } else {
            ch_gatk_vcf_tbi = VARIANT_CALLING.out.gatk_vcf
                .map { meta, vcf ->
                    [ meta, vcf, file("${vcf}.tbi") ]
                }
        }
        GATK_DOWNSTREAM(
            ch_gatk_vcf_tbi,
            ch_fasta, ch_vep_cache, ch_dbnsfp, ch_dbnsfp_gene,
            ch_spliceai_snv, ch_spliceai_indel,
            ch_clinvar_vcf, ch_hgmd_vcf,
            ch_cadd_snv, ch_cadd_indel,
            ch_ped, ch_slivar_gnomad, ch_slivar_js
        )
        ch_versions = ch_versions.mix( GATK_DOWNSTREAM.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 7b: GATK + DeepVariant バリアント統合（caller識別付き）
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_deepvariant && params.run_gatk ) {
        ch_dv_af_vcf = DV_DOWNSTREAM.out.af_filtered_vcf
        ch_gatk_af_vcf = GATK_DOWNSTREAM.out.af_filtered_vcf
        MERGE_GATK_DV( ch_dv_af_vcf, ch_gatk_af_vcf )
        ch_versions = ch_versions.mix( MERGE_GATK_DV.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Steps 8-19: Parallel analysis branches
    // ═══════════════════════════════════════════════════════════════════════════
    // CNV Analysis: CNVkit + GATK gCNV + ClinCNV (+ ExomeDepth for WES)
    CNV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_target_bed )
    ch_versions = ch_versions.mix( CNV_ANALYSIS.out.versions )

    if ( params.run_sv_analysis ) {
        SV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_delly_exclude )
        ch_versions = ch_versions.mix( SV_ANALYSIS.out.versions )
    }

    REPEAT_ME_ANALYSIS( ch_bam_bai, ch_fasta )
    ch_versions = ch_versions.mix( REPEAT_ME_ANALYSIS.out.versions )

    MOSAIC_MTDNA(
        ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict,
        ch_gnomad_mt_vcf, ch_gnomad_mt_tbi,
        ch_mitomap_vcf, ch_mitomap_tbi,
        ch_apogee2_vcf, ch_apogee2_tbi
    )
    ch_versions = ch_versions.mix( MOSAIC_MTDNA.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 17a: Unified SV/CNV/Repeat/Mosaic/mtDNA Pathogenic Report
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_unified_sv_cnv_report ) {
        ch_unified_trigger = Channel.empty()
        ch_unified_trigger = ch_unified_trigger.mix( CNV_ANALYSIS.out.versions )
        if ( params.run_sv_analysis ) {
            ch_unified_trigger = ch_unified_trigger.mix( SV_ANALYSIS.out.versions )
        }
        ch_unified_trigger = ch_unified_trigger.mix( REPEAT_ME_ANALYSIS.out.versions )
        ch_unified_trigger = ch_unified_trigger.mix( MOSAIC_MTDNA.out.versions )

        ch_unified_ready = ch_unified_trigger.collect()
            .map { items -> items.size() }

        // Singleton: proband only, father/mother set to 'NA'
        ch_sample_id = ch_reads.map { meta, reads -> meta.id }.first()
        UNIFIED_SV_CNV_REPORT( ch_unified_ready, ch_sample_id,
                               Channel.value('NA'), Channel.value('NA'),
                               Channel.value('Singleton') )
        ch_versions = ch_versions.mix( UNIFIED_SV_CNV_REPORT.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 18: Phasing
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_whatshap && params.run_deepvariant ) {
        ch_phase_vcf = DV_DOWNSTREAM.out.vep_vcf
            .map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }
        PHASING( ch_phase_vcf, ch_bam_bai, ch_fasta, ch_fasta_fai )
        ch_versions = ch_versions.mix( PHASING.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 20: PromoterAI (optional)
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_promoterai && params.run_deepvariant ) {
        ch_promoterai_vcf = DV_DOWNSTREAM.out.af_filtered_vcf
        PROMOTERAI(
            ch_promoterai_vcf,
            file(params.promoterai_model_dir),
            file(params.promoter_bed),
            file(params.gencode_gtf)
        )
        ch_versions = ch_versions.mix( PROMOTERAI.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 9: MultiQC
    // ═══════════════════════════════════════════════════════════════════════════
    ch_multiqc = Channel.empty()
    ch_multiqc = ch_multiqc.mix( QC.out.fastqc_raw_zip.map { meta, zip -> zip } )
    ch_multiqc = ch_multiqc.mix( QC.out.fastp_json.map { meta, json -> json } )
    ch_multiqc = ch_multiqc.mix( QC.out.fastqc_clean_zip.map { meta, zip -> zip } )

    REPORTING( ch_multiqc.collect() )
    ch_versions = ch_versions.mix( REPORTING.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Final Step: Pipeline Summary HTML (waits for all outputs to be published)
    // ═══════════════════════════════════════════════════════════════════════════
    ch_summary_trigger = ch_versions.collect()
        .map { items -> [ [id: 'pipeline'], items.size() ] }
    PIPELINE_SUMMARY( ch_summary_trigger )

    emit:
    versions = ch_versions
}
