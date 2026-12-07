/*
 * VCF Start Workflow
 * VCFファイルから解析を開始するワークフロー。
 *
 * QC・アライメント・バリアントコールをスキップし、
 * アノテーション以降の全解析を実行する。
 *
 * 入力:
 *   - VCF (必須): バリアントコール済みVCFファイル
 *   - BAM (任意): 提供時はSV/CNV/Repeat/ME/Mosaic/mtDNA解析も実行
 *
 * サンプルシートフォーマット (CSV):
 *   sample,vcf,bam,bai,family_id,role,sex
 *   proband,/path/to/proband.vcf.gz,/path/to/proband.bam,/path/to/proband.bai,FAM001,proband,male
 *   father,/path/to/father.vcf.gz,,,,father,male
 *   mother,/path/to/mother.vcf.gz,,,,mother,female
 */

include { DOWNSTREAM_ANALYSIS as VCF_DOWNSTREAM } from '../subworkflows/downstream_analysis'
include { CNV_ANALYSIS        } from '../subworkflows/cnv_analysis'
include { SV_ANALYSIS         } from '../subworkflows/sv_analysis'
include { REPEAT_ME_ANALYSIS  } from '../subworkflows/repeat_me_analysis'
include { MOSAIC_MTDNA        } from '../subworkflows/mosaic_mtdna'
include { PHASING             } from '../subworkflows/phasing'
include { KINSHIP             } from '../subworkflows/kinship'
include { BCFTOOLS_MERGE_VCF as MERGE_AF_FOR_SLIVAR } from '../modules/local/bcftools_merge_vcf'
include { BCFTOOLS_REHEADER_SAMPLE                   } from '../modules/local/bcftools_reheader_sample'
include { SLIVAR_INHERITANCE as SLIVAR_TRIO          } from '../modules/local/slivar_inheritance'
include { SLIVAR_TO_EXCEL    as SLIVAR_TRIO_EXCEL    } from '../modules/local/slivar_to_excel'
include { REPORTING           } from '../subworkflows/reporting'
include { GATK_HARD_FILTER      } from '../modules/local/gatk_hard_filter'
include { UNIFIED_SV_CNV_REPORT } from '../modules/local/unified_sv_cnv_report'
include { MTDNA_FAMILY_REPORT  } from '../modules/local/mtdna_family_report'
include { PIPELINE_SUMMARY   } from '../modules/local/pipeline_summary'

workflow VCF_START {
    take:
    samplesheet   // channel: parsed samplesheet rows

    main:
    ch_versions = Channel.empty()

    // ── Parse samplesheet into channels ──────────────────────────────────────
    // VCF mode: vcf is required, bam/bai are optional
    ch_samples = samplesheet
        .map { row ->
            def meta = [
                id:          row.sample,
                family_id:   row.family_id ?: row.sample,
                role:        row.role ?: 'proband',
                sex:         row.sex ?: 'unknown',
                proband_id:  row.proband_id ?: row.sample
            ]
            def vcf = file(row.vcf)
            def bam = (row.bam && row.bam.trim()) ? file(row.bam) : null
            def bai = (row.bai && row.bai.trim()) ? file(row.bai) : null
            [ meta, vcf, bam, bai ]
        }

    // VCF channel (required)
    // TBI index auto-detection: .vcf.gz.tbi or .vcf.gz.csi
    // If missing, pass empty list [] so processes can index on-the-fly
    ch_vcf = ch_samples
        .map { meta, vcf, bam, bai ->
            def tbi_path = file("${vcf}.tbi")
            def tbi = tbi_path.exists() ? tbi_path : []
            [ meta, vcf, tbi ]
        }

    // BAM channel (optional, only samples with BAM)
    ch_bam_bai = ch_samples
        .filter { meta, vcf, bam, bai -> bam != null && bai != null }
        .map { meta, vcf, bam, bai -> [ meta, bam, bai ] }

    // Flag: do we have BAM files?
    ch_has_bam = ch_bam_bai.count().map { it > 0 }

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

    // PED file (use dummy for singleton so Exomiser is not skipped)
    ch_ped = params.ped ? file( params.ped, checkIfExists: true ) : file('NO_PED')

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 1: Downstream Analysis (VEP → AF Filter → Slivar → Exomiser → Excel)
    // VCFから直接アノテーション・フィルタリング・優先順位付けを実行
    // ═══════════════════════════════════════════════════════════════════════════
    VCF_DOWNSTREAM(
        ch_vcf,
        ch_fasta, ch_vep_cache, ch_dbnsfp, ch_dbnsfp_gene,
        ch_spliceai_snv, ch_spliceai_indel,
        ch_clinvar_vcf, ch_hgmd_vcf,
        ch_cadd_snv, ch_cadd_indel,
        ch_ped, ch_slivar_gnomad, ch_slivar_js
    )
    ch_versions = ch_versions.mix( VCF_DOWNSTREAM.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 1b: Slivar Trio Analysis (vcf_trio mode only)
    // 個別VCFではトリオ解析不可 → VEP VCFsをReheader・マージ → マージVCFでSlivar実行
    // 注: VEP-annotated VCFを使用（AF filter前、CSQフィールド付き）
    //   - CSQがあるためSlivarの出力に遺伝子名・変異タイプが含まれる
    //   - --missing-to-ref + FORMAT fill で親の未コール位置が正常な 0/0 になる
    //   - --info に gnomad_popmax_af < 0.01 フィルタを追加でcommon variants除外
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.mode == 'vcf_trio' ) {
        // Step 1: Reheader each VEP-annotated VCF so sample name matches PED
        // (VCF has hospital IDs like HOSP000000000001, PED has proband/father/mother)
        ch_vep_for_reheader = VCF_DOWNSTREAM.out.vep_vcf
            .join( VCF_DOWNSTREAM.out.vep_vcf_tbi )
        BCFTOOLS_REHEADER_SAMPLE( ch_vep_for_reheader )
        ch_versions = ch_versions.mix( BCFTOOLS_REHEADER_SAMPLE.out.versions )

        // Step 2: Collect reheadered VCFs and merge into multi-sample VCF
        ch_vep_vcfs_for_merge = BCFTOOLS_REHEADER_SAMPLE.out.vcf
            .map { meta, vcf -> vcf }
            .collect()
        ch_vep_tbis_for_merge = BCFTOOLS_REHEADER_SAMPLE.out.tbi
            .map { meta, tbi -> tbi }
            .collect()

        // Identify proband name for output prefix
        ch_proband_id = ch_samples
            .filter { meta, vcf, bam, bai -> meta.role == 'proband' }
            .map { meta, vcf, bam, bai -> meta.id }
            .first()

        // Merge into multi-sample VCF (proband + father + mother)
        // bcftools merge --missing-to-ref ensures absent variants become 0/0
        ch_slivar_merge_meta = ch_proband_id.map { pid -> [id: "${pid}_vep_merged"] }
        MERGE_AF_FOR_SLIVAR( ch_slivar_merge_meta, ch_vep_vcfs_for_merge, ch_vep_tbis_for_merge )
        ch_versions = ch_versions.mix( MERGE_AF_FOR_SLIVAR.out.versions )

        // Step 3: Run Slivar trio on merged VCF; use proband prefix for output
        ch_slivar_input = MERGE_AF_FOR_SLIVAR.out.vcf
            .join( MERGE_AF_FOR_SLIVAR.out.tbi )
            .combine( ch_proband_id )
            .map { meta, vcf, tbi, pid -> [ [id: pid], vcf, tbi ] }

        SLIVAR_TRIO( ch_slivar_input, ch_ped, ch_slivar_gnomad, ch_slivar_js )
        ch_versions = ch_versions.mix( SLIVAR_TRIO.out.versions )

        // Step 4: Slivar VCF → Excel
        SLIVAR_TRIO_EXCEL( SLIVAR_TRIO.out.vcf )
        ch_versions = ch_versions.mix( SLIVAR_TRIO_EXCEL.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Steps 2-5: BAM-dependent analyses (only if BAM files provided)
    // SV/CNV/Repeat/ME/Mosaic/mtDNA はBAMが必要
    // ═══════════════════════════════════════════════════════════════════════════

    // CNV Analysis
    CNV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_target_bed )
    ch_versions = ch_versions.mix( CNV_ANALYSIS.out.versions )

    // SV Analysis
    if ( params.run_sv_analysis ) {
        SV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_delly_exclude )
        ch_versions = ch_versions.mix( SV_ANALYSIS.out.versions )
    }

    // Repeat & ME Analysis
    REPEAT_ME_ANALYSIS( ch_bam_bai, ch_fasta )
    ch_versions = ch_versions.mix( REPEAT_ME_ANALYSIS.out.versions )

    // Mosaic & mtDNA Analysis
    MOSAIC_MTDNA(
        ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict,
        ch_gnomad_mt_vcf, ch_gnomad_mt_tbi,
        ch_mitomap_vcf, ch_mitomap_tbi,
        ch_apogee2_vcf, ch_apogee2_tbi
    )
    ch_versions = ch_versions.mix( MOSAIC_MTDNA.out.versions )

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 6: mtDNA Family Report (Trio mode + BAM available)
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_mtdna_family_report && params.run_mtdna && params.mode == 'vcf_trio' ) {
        ch_role_map = ch_samples
            .map { meta, vcf, bam, bai -> "${meta.id}:${meta.role}" }
            .collect()
            .map { items -> items.join(',') }

        ch_mtdna_trigger = MOSAIC_MTDNA.out.versions.collect()
            .map { items -> items.size() }

        MTDNA_FAMILY_REPORT( ch_mtdna_trigger, ch_role_map )
        ch_versions = ch_versions.mix( MTDNA_FAMILY_REPORT.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 7: Unified SV/CNV Report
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

        // Extract sample IDs by role
        ch_proband_id = ch_samples.filter { meta, vcf, bam, bai -> meta.role == 'proband' }
            .map { meta, vcf, bam, bai -> meta.id }.first()
        ch_father_id = ch_samples.filter { meta, vcf, bam, bai -> meta.role == 'father' }
            .map { meta, vcf, bam, bai -> meta.id }
            .ifEmpty('NA').first()
        ch_mother_id = ch_samples.filter { meta, vcf, bam, bai -> meta.role == 'mother' }
            .map { meta, vcf, bam, bai -> meta.id }
            .ifEmpty('NA').first()
        ch_family_id = ch_samples.filter { meta, vcf, bam, bai -> meta.role == 'proband' }
            .map { meta, vcf, bam, bai -> meta.family_id ?: 'FAM001' }.first()

        UNIFIED_SV_CNV_REPORT( ch_unified_ready, ch_proband_id, ch_father_id, ch_mother_id, ch_family_id )
        ch_versions = ch_versions.mix( UNIFIED_SV_CNV_REPORT.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 8: Phasing (WhatsHap, requires BAM)
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.run_whatshap ) {
        ch_phase_vcf = VCF_DOWNSTREAM.out.vep_vcf
            .map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }

        ch_all_bams = ch_bam_bai
            .map { meta, bam, bai -> [ bam, bai ] }
            .collect( flat: false )
            .map { items ->
                def bams = items.collect { it[0] }
                def bais = items.collect { it[1] }
                [ [id: 'joint_vcf_start'], bams, bais ]
            }

        PHASING( ch_phase_vcf, ch_all_bams, ch_fasta, ch_fasta_fai )
        ch_versions = ch_versions.mix( PHASING.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Step 9: Kinship (Trio mode)
    // Slivar用に作成済みのマージVCF (VEP merged) を再利用してKINSHIP実行
    // ═══════════════════════════════════════════════════════════════════════════
    if ( params.mode == 'vcf_trio' ) {
        ch_merged_for_kinship = MERGE_AF_FOR_SLIVAR.out.vcf
            .join( MERGE_AF_FOR_SLIVAR.out.tbi )
        KINSHIP( ch_merged_for_kinship )
        ch_versions = ch_versions.mix( KINSHIP.out.versions )
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Final: Pipeline Summary
    // ═══════════════════════════════════════════════════════════════════════════
    ch_summary_trigger = ch_versions.collect()
        .map { items -> [ [id: 'pipeline'], items.size() ] }
    PIPELINE_SUMMARY( ch_summary_trigger )

    emit:
    versions = ch_versions
}
