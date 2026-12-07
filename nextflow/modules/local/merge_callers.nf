/*
 * GATK + DeepVariant バリアント統合モジュール
 *
 * 両callerのAFフィルタ済みVCFを統合し、caller識別タグ付きの
 * Excel/TSV/VCFを出力する。
 *
 * CALLER列: BOTH (concordant), DV_ONLY, GATK_ONLY
 */

process MERGE_GATK_DV {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'
    publishDir "${params.outdir}/variant_calling/merged", mode: 'copy'

    input:
    tuple val(meta), path(dv_vcf)
    tuple val(meta2), path(gatk_vcf)

    output:
    path "merged_gatk_dv.xlsx",       emit: excel
    path "merged_gatk_dv.tsv",        emit: tsv
    path "merged_gatk_dv.vcf.gz",     emit: vcf
    path "merged_gatk_dv_stats.txt",  emit: stats
    path "versions.yml",              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def sample_id = meta.id
    """
    python3 ${projectDir}/scripts/merge_gatk_dv_variants.py \\
        --dv-vcf ${dv_vcf} \\
        --gatk-vcf ${gatk_vcf} \\
        --output-dir . \\
        --sample-id ${sample_id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch merged_gatk_dv.xlsx merged_gatk_dv.tsv merged_gatk_dv_stats.txt
    echo "" | gzip > merged_gatk_dv.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
