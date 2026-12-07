/*
 * Downstream Analysis Subworkflow: Steps 5-9 + Clinical Outputs
 * Quality Filter → VEP → AF Filter → Slivar → Exomiser → Excel
 *                    ├→ ClinVar Extract
 *                    ├→ ACMG Secondary Findings
 *                    ├→ VUS Watchlist
 *                    └→ AF → High Damage Extract
 *
 * Used by both DeepVariant and GATK paths (instantiated twice in workflows).
 *
 * Filtering Strategy Differences:
 *   DeepVariant: ML-based quality model (no site-level hard filter needed)
 *     → bcftools quality filter (DP, GQ) → VEP → AF → Slivar → Exomiser
 *   GATK HaplotypeCaller: Requires GATK Best Practices Hard Filtering
 *     → GATK_HARD_FILTER (QD/FS/SOR/MQ/MQRankSum/ReadPosRankSum)
 *     → bcftools quality filter → VEP → AF → Slivar → Exomiser
 *   Ref: DePristo et al., Nat Genet 43:491-498, 2011
 */

include { BCFTOOLS_QUALITY_FILTER  } from '../modules/local/bcftools_quality_filter'
include { VEP_ANNOTATE             } from '../modules/local/vep_annotate'
include { AF_FILTER                } from '../modules/local/af_filter'
include { SLIVAR_INHERITANCE       } from '../modules/local/slivar_inheritance'
include { EXOMISER                 } from '../modules/local/exomiser'
include { VCF_TO_EXCEL             } from '../modules/local/vcf_to_excel'
include { SLIVAR_TO_EXCEL         } from '../modules/local/slivar_to_excel'
include { HIGH_DAMAGE_EXTRACT      } from '../modules/local/high_damage_extract'
include { CLINVAR_EXTRACT          } from '../modules/local/clinvar_extract'
include { ACMG_SECONDARY_FINDINGS  } from '../modules/local/acmg_secondary_findings'
include { VUS_WATCHLIST            } from '../modules/local/vus_watchlist'

workflow DOWNSTREAM_ANALYSIS {
    take:
    vcf_tbi         // channel: [ val(meta), vcf, tbi ]
    fasta           // path: reference fasta
    vep_cache       // path: VEP cache directory
    dbnsfp          // path: dbNSFP database
    dbnsfp_gene     // path: dbNSFP gene database
    spliceai_snv    // path: SpliceAI SNV scores
    spliceai_indel  // path: SpliceAI Indel scores
    clinvar_vcf     // path: ClinVar VCF
    hgmd_vcf        // path: HGMD VCF
    cadd_snv        // path: CADD SNV
    cadd_indel      // path: CADD Indel
    ped             // path: PED file (optional, for slivar/exomiser)
    slivar_gnomad   // path: slivar gnomAD zip
    slivar_js       // path: slivar JS functions

    main:
    ch_versions = Channel.empty()

    // Step 5: Quality filter (norm + DP/GQ + AB)
    BCFTOOLS_QUALITY_FILTER( vcf_tbi, fasta )
    ch_versions = ch_versions.mix( BCFTOOLS_QUALITY_FILTER.out.versions )

    // Step 6: VEP annotation
    ch_qf_vcf = BCFTOOLS_QUALITY_FILTER.out.vcf
        .join( BCFTOOLS_QUALITY_FILTER.out.vcf_tbi )
    VEP_ANNOTATE(
        ch_qf_vcf,
        fasta, vep_cache, dbnsfp, dbnsfp_gene,
        spliceai_snv, spliceai_indel,
        clinvar_vcf, hgmd_vcf,
        cadd_snv, cadd_indel
    )
    ch_versions = ch_versions.mix( VEP_ANNOTATE.out.versions )

    // Step 7: AF filter
    ch_vep_vcf = VEP_ANNOTATE.out.vcf
        .join( VEP_ANNOTATE.out.vcf_tbi )
    AF_FILTER( ch_vep_vcf )
    ch_versions = ch_versions.mix( AF_FILTER.out.versions )

    // Step 8: Slivar inheritance analysis
    // Slivar requires trio genotypes (denovo/recessive/comphet) - only run in trio mode
    // vcf_trio: handled separately in VCF_START workflow with merged multi-sample VCF
    // singleton/vcf_singleton: skipped (no trio data)
    ch_slivar_vcf   = Channel.empty()
    ch_slivar_excel = Channel.empty()
    ch_af_vcf = AF_FILTER.out.vcf
        .join( AF_FILTER.out.vcf_tbi )
    if ( params.mode == 'trio' ) {
        SLIVAR_INHERITANCE( ch_af_vcf, ped, slivar_gnomad, slivar_js )
        ch_versions = ch_versions.mix( SLIVAR_INHERITANCE.out.versions )
        ch_slivar_vcf = SLIVAR_INHERITANCE.out.vcf

        // Slivar VCF → Excel conversion
        SLIVAR_TO_EXCEL( SLIVAR_INHERITANCE.out.vcf )
        ch_versions = ch_versions.mix( SLIVAR_TO_EXCEL.out.versions )
        ch_slivar_excel = SLIVAR_TO_EXCEL.out.excel
    }

    // Step 9: Exomiser
    if ( params.run_exomiser ) {
        ch_exomiser_vcf = AF_FILTER.out.vcf
        EXOMISER( ch_exomiser_vcf, ped )
        ch_versions = ch_versions.mix( EXOMISER.out.versions )
    }

    // Excel generation. Use the AF-filtered VCF (rare variants only), NOT the
    // full VEP VCF: on WGS-scale data the comprehensive all-variant Excel
    // accumulates millions of records in RAM (OOM) and exceeds Excel's 1,048,576
    // row limit. AF_FILTER output keeps every VEP annotation column but only
    // gnomAD-rare variants, yielding a usable comprehensive Excel. (2026-06-25)
    VCF_TO_EXCEL( AF_FILTER.out.vcf )
    ch_versions = ch_versions.mix( VCF_TO_EXCEL.out.versions )

    // ── Clinical Output Modules (parallel from VEP / AF outputs) ────────────

    // ClinVar P/LP extraction (from VEP output, before AF filter)
    if ( params.run_clinvar_extract ) {
        CLINVAR_EXTRACT( VEP_ANNOTATE.out.vcf )
        ch_versions = ch_versions.mix( CLINVAR_EXTRACT.out.versions )
    }

    // ACMG Secondary Findings v3.2 (from VEP output)
    if ( params.run_acmg_sf ) {
        ACMG_SECONDARY_FINDINGS( VEP_ANNOTATE.out.vcf )
        ch_versions = ch_versions.mix( ACMG_SECONDARY_FINDINGS.out.versions )
    }

    // VUS Watchlist (from VEP output)
    if ( params.run_vus_watchlist ) {
        VUS_WATCHLIST( VEP_ANNOTATE.out.vcf )
        ch_versions = ch_versions.mix( VUS_WATCHLIST.out.versions )
    }

    // High Damage variant extraction (from AF-filtered output)
    if ( params.run_high_damage ) {
        HIGH_DAMAGE_EXTRACT( AF_FILTER.out.vcf )
        ch_versions = ch_versions.mix( HIGH_DAMAGE_EXTRACT.out.versions )
    }

    emit:
    quality_filtered_vcf     = BCFTOOLS_QUALITY_FILTER.out.vcf
    quality_filtered_vcf_tbi = BCFTOOLS_QUALITY_FILTER.out.vcf_tbi
    vep_vcf              = VEP_ANNOTATE.out.vcf
    vep_vcf_tbi          = VEP_ANNOTATE.out.vcf_tbi
    af_filtered_vcf      = AF_FILTER.out.vcf
    af_filtered_vcf_tbi  = AF_FILTER.out.vcf_tbi
    slivar_vcf           = ch_slivar_vcf
    excel                = VCF_TO_EXCEL.out.excel
    slivar_excel         = ch_slivar_excel
    vep_html             = VEP_ANNOTATE.out.html
    versions             = ch_versions
}
