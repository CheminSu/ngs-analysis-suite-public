/*
 * Trio Analysis Workflow
 * 23-step family-based analysis pipeline.
 *
 * Wraps the logic from run_trio_pipeline_v6_optimized.sh into Nextflow DSL2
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
include { PHASING as PHASING_DV   } from '../subworkflows/phasing'
include { PHASING as PHASING_GATK } from '../subworkflows/phasing'
include { MOSAIC_MTDNA        } from '../subworkflows/mosaic_mtdna'
include { PROMOTERAI          } from '../subworkflows/promoterai'
include { KINSHIP as KINSHIP_DV   } from '../subworkflows/kinship'
include { KINSHIP as KINSHIP_GATK } from '../subworkflows/kinship'
include { REPORTING           } from '../subworkflows/reporting'
include { MOSDEPTH            } from '../modules/local/mosdepth'
include { GATK_HARD_FILTER      } from '../modules/local/gatk_hard_filter'
include { UNIFIED_SV_CNV_REPORT } from '../modules/local/unified_sv_cnv_report'
include { MTDNA_FAMILY_REPORT  } from '../modules/local/mtdna_family_report'
include { PIPELINE_SUMMARY   } from '../modules/local/pipeline_summary'

workflow TRIO {
    take:
    samplesheet   // channel: parsed samplesheet rows

    main:
    ch_versions = Channel.empty()

    // ── Parse samplesheet into channels ──────────────────────────────────────
    ch_reads = samplesheet
        .map { row ->
            def meta = [
                id:          row.sample,
                family_id:   row.family_id ?: row.sample,
                role:        row.role ?: 'proband',   // proband, father, mother
                sex:         row.sex ?: 'unknown',
                proband_id:  row.proband_id ?: row.sample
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

    // PED file (auto-detect from samplesheet directory or params)
    ch_ped = params.ped ? file( params.ped, checkIfExists: true ) : Channel.empty()

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 1: QC (FastQC raw → fastp → FastQC clean)
    // ═══════════════════════════════════════════════════════════════════════════
    QC( ch_reads )
    ch_versions = ch_versions.mix( QC.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 2: Alignment (Parabricks fq2bam)
    // ═══════════════════════════════════════════════════════════════════════════
    ALIGNMENT( QC.out.clean_reads, ch_fasta, ch_known_sites )
    ch_versions = ch_versions.mix( ALIGNMENT.out.versions )

    // Combine BAM + BAI for downstream
    ch_bam_bai = ALIGNMENT.out.bam
        .join( ALIGNMENT.out.bai )

    // ═══════════════════════════════════════════════════════════════════════════
    // Coverage QC (Mosdepth) — per-sample depth metrics for the integrated report
    // ═══════════════════════════════════════════════════════════════════════════
    MOSDEPTH( ch_bam_bai, ch_target_bed )
    ch_versions = ch_versions.mix( MOSDEPTH.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Steps 3-4: Variant Calling (DV + GATK in parallel)
    // ═══════════════════════════════════════════════════════════════════════════
    VARIANT_CALLING( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_known_sites, ch_known_sites_idx )
    ch_versions = ch_versions.mix( VARIANT_CALLING.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Steps 5-9: Downstream Analysis (DV path + GATK path in parallel)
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
    // Steps 10-19: Parallel analysis branches (all run concurrently after BAM)
    // ═══════════════════════════════════════════════════════════════════════════

    // CNV Analysis: CNVkit + GATK gCNV + ClinCNV (+ ExomeDepth for WES)
    CNV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_target_bed )
    ch_versions = ch_versions.mix( CNV_ANALYSIS.out.versions )

    // SV Analysis: Manta + Delly + Smoove → SURVIVOR merge
    if ( params.run_sv_analysis ) {
        SV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_delly_exclude )
        ch_versions = ch_versions.mix( SV_ANALYSIS.out.versions )
    }

    // Repeat & ME: ExpansionHunter + MEGAnE
    REPEAT_ME_ANALYSIS( ch_bam_bai, ch_fasta )
    ch_versions = ch_versions.mix( REPEAT_ME_ANALYSIS.out.versions )

    // Mosaic & mtDNA (shifted ref + APOGEE2 + ACMG/AMP + eKLIPse)
    MOSAIC_MTDNA(
        ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict,
        ch_gnomad_mt_vcf, ch_gnomad_mt_tbi,
        ch_mitomap_vcf, ch_mitomap_tbi,
        ch_apogee2_vcf, ch_apogee2_tbi
    )
    ch_versions = ch_versions.mix( MOSAIC_MTDNA.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 15c: mtDNA Family Report (Trio-level mtDNA summary)
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_mtdna_family_report && params.run_mtdna ) {
        // サンプル:ロールのマッピングを構築
        ch_role_map = ch_reads
            .map { meta, reads -> "${meta.id}:${meta.role}" }
            .collect()
            .map { items -> items.join(',') }

        ch_mtdna_trigger = MOSAIC_MTDNA.out.versions.collect()
            .map { items -> items.size() }

        MTDNA_FAMILY_REPORT( ch_mtdna_trigger, ch_role_map )
        ch_versions = ch_versions.mix( MTDNA_FAMILY_REPORT.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 19a: Unified SV/CNV/Repeat/Mosaic/mtDNA Pathogenic Report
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

        // Extract sample IDs by role from samplesheet
        ch_proband_id = ch_reads.filter { meta, reads -> meta.role == 'proband' }
            .map { meta, reads -> meta.id }.first()
        ch_father_id = ch_reads.filter { meta, reads -> meta.role == 'father' }
            .map { meta, reads -> meta.id }.first()
        ch_mother_id = ch_reads.filter { meta, reads -> meta.role == 'mother' }
            .map { meta, reads -> meta.id }.first()
        ch_family_id = ch_reads.filter { meta, reads -> meta.role == 'proband' }
            .map { meta, reads -> meta.family_id ?: 'FAM001' }.first()

        UNIFIED_SV_CNV_REPORT( ch_unified_ready, ch_proband_id, ch_father_id, ch_mother_id, ch_family_id )
        ch_versions = ch_versions.mix( UNIFIED_SV_CNV_REPORT.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 20: Phasing (WhatsHap) — runs on both DV and GATK paths
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_whatshap ) {
        // Collect all BAMs into single tuple for joint VCF phasing
        ch_all_bams = ch_bam_bai
            .map { meta, bam, bai -> [ bam, bai ] }
            .collect( flat: false )
            .map { items ->
                def bams = items.collect { it[0] }
                def bais = items.collect { it[1] }
                [ bams, bais ]
            }

        if ( params.run_deepvariant ) {
            ch_dv_phase_vcf = DV_DOWNSTREAM.out.vep_vcf
                .map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }
            ch_dv_bams = ch_all_bams.map { bams, bais -> [ [id: 'joint_dv'], bams, bais ] }
            PHASING_DV( ch_dv_phase_vcf, ch_dv_bams, ch_fasta, ch_fasta_fai )
            ch_versions = ch_versions.mix( PHASING_DV.out.versions )
        }
        if ( params.run_gatk ) {
            ch_gatk_phase_vcf = GATK_DOWNSTREAM.out.vep_vcf
                .map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }
            ch_gatk_bams = ch_all_bams.map { bams, bais -> [ [id: 'joint_gatk'], bams, bais ] }
            PHASING_GATK( ch_gatk_phase_vcf, ch_gatk_bams, ch_fasta, ch_fasta_fai )
            ch_versions = ch_versions.mix( PHASING_GATK.out.versions )
        }
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 22: PromoterAI (optional, GPU)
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
    // Step 23: Kinship (Trio-specific) — runs on both DV and GATK paths
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_kinship_analysis ) {
        if ( params.run_deepvariant ) {
            ch_kinship_dv_vcf = DV_DOWNSTREAM.out.quality_filtered_vcf
                .map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }
            KINSHIP_DV( ch_kinship_dv_vcf )
            ch_versions = ch_versions.mix( KINSHIP_DV.out.versions )
        }
        if ( params.run_gatk ) {
            ch_kinship_gatk_vcf = GATK_DOWNSTREAM.out.quality_filtered_vcf
                .map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }
            KINSHIP_GATK( ch_kinship_gatk_vcf )
            ch_versions = ch_versions.mix( KINSHIP_GATK.out.versions )
        }
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 11: MultiQC (last, collects all QC outputs)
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
    // Collect all versions as trigger to ensure summary runs last
    ch_summary_trigger = ch_versions.collect()
        .map { items -> [ [id: 'pipeline'], items.size() ] }
    PIPELINE_SUMMARY( ch_summary_trigger )

    emit:
    versions = ch_versions
}
