/*
 * Variant Calling Subworkflow: Steps 3-4
 * DeepVariant (GPU) + Parabricks/GATK HaplotypeCaller → GLnexus/GATK Joint
 */

include { DEEPVARIANT                } from '../modules/local/deepvariant'
include { PARABRICKS_HAPLOTYPECALLER } from '../modules/local/parabricks_haplotypecaller'
include { GATK_HAPLOTYPECALLER       } from '../modules/local/gatk_haplotypecaller'
include { GATK_GENOTYPEGVCFS         } from '../modules/local/gatk_genotypegvcfs'
include { GLNEXUS                    } from '../modules/local/glnexus'

workflow VARIANT_CALLING {
    take:
    bam_bai          // channel: [ val(meta), bam, bai ]
    fasta            // path: reference fasta
    fasta_fai        // path: reference fasta index
    fasta_dict       // path: reference sequence dictionary
    known_sites      // path: known sites VCF
    known_sites_idx  // path: known sites VCF index

    main:
    ch_versions  = Channel.empty()
    ch_dv_vcf    = Channel.empty()
    ch_gatk_vcf  = Channel.empty()

    // Step 3-DV: DeepVariant (GPU)
    if ( params.run_deepvariant ) {
        DEEPVARIANT( bam_bai, fasta, fasta_fai )
        ch_versions = ch_versions.mix( DEEPVARIANT.out.versions )

        // Step 4-DV: GLnexus joint genotyping
        // Group all gVCFs for joint calling
        ch_dv_gvcfs = DEEPVARIANT.out.gvcf
            .map { meta, gvcf -> gvcf }
            .collect()
            .map { gvcfs ->
                def meta = [id: 'joint_dv']
                [ meta, gvcfs ]
            }

        GLNEXUS( ch_dv_gvcfs )
        ch_dv_vcf   = GLNEXUS.out.vcf
        ch_versions = ch_versions.mix( GLNEXUS.out.versions )
    }

    // Step 3-GATK: HaplotypeCaller (GPU via Parabricks, CPU fallback via GATK)
    // Wait for DeepVariant to finish before starting HaplotypeCaller (GPU memory sharing)
    if ( params.run_gatk ) {
        ch_gatk_gvcf     = Channel.empty()
        ch_gatk_gvcf_tbi = Channel.empty()

        if ( params.use_gpu_gatk != false ) {
            // Serialize GPU: wait for DeepVariant to release GPU before starting HC
            ch_bam_after_dv = bam_bai
            if ( params.run_deepvariant ) {
                ch_bam_after_dv = bam_bai
                    .join( DEEPVARIANT.out.gvcf.map { meta, gvcf -> [ meta, true ] }, remainder: true )
                    .map { meta, bam, bai, done -> [ meta, bam, bai ] }
            }
            PARABRICKS_HAPLOTYPECALLER( ch_bam_after_dv, fasta, fasta_fai, fasta_dict, known_sites, known_sites_idx )
            ch_gatk_gvcf     = PARABRICKS_HAPLOTYPECALLER.out.gvcf
            ch_gatk_gvcf_tbi = PARABRICKS_HAPLOTYPECALLER.out.gvcf_tbi
            ch_versions      = ch_versions.mix( PARABRICKS_HAPLOTYPECALLER.out.versions )
        } else {
            GATK_HAPLOTYPECALLER( bam_bai, fasta, fasta_fai, fasta_dict, known_sites, known_sites_idx )
            ch_gatk_gvcf     = GATK_HAPLOTYPECALLER.out.gvcf
            ch_gatk_gvcf_tbi = GATK_HAPLOTYPECALLER.out.gvcf_tbi
            ch_versions      = ch_versions.mix( GATK_HAPLOTYPECALLER.out.versions )
        }

        // Step 4-GATK: CombineGVCFs + GenotypeGVCFs joint genotyping
        // Join gvcf+tbi by meta, collect pairs without flattening
        ch_gatk_gvcfs = ch_gatk_gvcf
            .join( ch_gatk_gvcf_tbi )
            .map { meta, gvcf, tbi -> [ gvcf, tbi ] }
            .collect( flat: false )
            .map { items ->
                def gvcfs = items.collect { it[0] }
                def tbis  = items.collect { it[1] }
                def meta  = [id: 'joint_gatk']
                [ meta, gvcfs, tbis ]
            }

        GATK_GENOTYPEGVCFS( ch_gatk_gvcfs, fasta, fasta_fai, fasta_dict, known_sites, known_sites_idx )
        ch_gatk_vcf = GATK_GENOTYPEGVCFS.out.vcf
        ch_versions = ch_versions.mix( GATK_GENOTYPEGVCFS.out.versions )
    }

    emit:
    dv_vcf      = ch_dv_vcf       // channel: [ val(meta), vcf, tbi ]
    gatk_vcf    = ch_gatk_vcf     // channel: [ val(meta), vcf, tbi ]
    versions    = ch_versions     // channel: [ versions.yml ]
}
