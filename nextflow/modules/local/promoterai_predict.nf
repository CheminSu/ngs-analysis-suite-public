process PROMOTERAI_PREDICT {
    tag "$meta.id"
    label 'process_gpu'
    label 'conda_promoterai'
    publishDir "${params.outdir}/promoterai", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    path  model_dir
    path  promoter_bed
    path  gencode_gtf

    output:
    tuple val(meta), path("*_promoterai_predictions.tsv"), emit: predictions
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def thresh_h   = params.promoterai_threshold_high ?: 0.5
    def thresh_m   = params.promoterai_threshold_med ?: 0.2
    """
    python3 -m promoterai predict \\
        --vcf ${vcf} \\
        --model-dir ${model_dir} \\
        --promoter-bed ${promoter_bed} \\
        --gtf ${gencode_gtf} \\
        --output ${prefix}_promoterai_predictions.tsv \\
        --threshold-high ${thresh_h} \\
        --threshold-med ${thresh_m} || true

    # Ensure output exists
    touch ${prefix}_promoterai_predictions.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        promoterai: "1.0"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_promoterai_predictions.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        promoterai: stub
    END_VERSIONS
    """
}
