/*
 * bcftools reheader: VCFのサンプル名をmeta.idにリネーム
 * VCF_TRIOモードでSlivarトリオ解析前に使用
 * (個別VCFのサンプル名をPEDファイルの名前に合わせる)
 */
process BCFTOOLS_REHEADER_SAMPLE {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.id}_reheadered.vcf.gz"),     emit: vcf
    tuple val(meta), path("${meta.id}_reheadered.vcf.gz.tbi"), emit: tbi
    path "versions.yml",                                        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    echo "${meta.id}" > new_sample_name.txt
    bcftools reheader --samples new_sample_name.txt -o ${meta.id}_reheadered.vcf.gz ${vcf}
    tabix -p vcf ${meta.id}_reheadered.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_reheadered.vcf.gz ${meta.id}_reheadered.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
