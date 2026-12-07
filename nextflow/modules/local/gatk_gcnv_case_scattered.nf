/*
 * GATK gCNV CASE mode against a SCATTERED PoN model (2026-06-22).
 *
 * Used when params.gcnv_scattered_model_dir points to a rebuilt, mappability /
 * low-MAPQ-aware model whose GermlineCNVCaller COHORT was scattered into shards
 * (shard_0..N/gcnv-model). Such a model cannot be merged into one dir, so CASE
 * calling must loop the shards and PostprocessGermlineCNVCalls over all of them.
 *
 * Inputs come from the model dir (built by scripts/rebuild_gcnv_pon_scatter.sh):
 *   <dir>/shard_N/gcnv-model, ploidy-model/, filtered_intervals.interval_list
 *
 * Produces the same per-sample outputs the ensemble consumes:
 *   ${prefix}_gcnv_segments.vcf.gz, ${prefix}_gcnv_denoised_cr.tsv, *_gcnv_qc.tsv
 */
process GATK_GCNV_CASE_SCATTERED {
    tag "$meta.id"
    label 'process_high'
    container 'broadinstitute/gatk:4.5.0.0'
    containerOptions '--env THEANO_FLAGS=base_compiledir=/tmp/theano_compile --env HOME=/tmp'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/cnv/gatk_gcnv", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    val   scattered_model_dir

    output:
    tuple val(meta), path("${prefix}_gcnv_segments.vcf.gz"), emit: vcf,         optional: true
    tuple val(meta), path("${prefix}_gcnv_denoised_cr.tsv"), emit: denoised_cr, optional: true
    tuple val(meta), path("${prefix}_gcnv_qc.tsv"),          emit: qc,          optional: true
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def qs_del = params.gcnv_qs_del ?: 100
    def qs_dup = params.gcnv_qs_dup ?: 50
    def min_exons = params.gcnv_min_exons ?: 3
    """
    set -euo pipefail
    MODEL_DIR=${scattered_model_dir}
    INTERVALS=\$MODEL_DIR/filtered_intervals.interval_list
    PLOIDY_MODEL=\$MODEL_DIR/ploidy-model
    NSHARD=\$(ls -d \$MODEL_DIR/shard_*/gcnv-model 2>/dev/null | wc -l)
    echo "INFO: scattered CASE — \$NSHARD model shards" >&2

    # 1) CollectReadCounts on the model's filtered intervals
    gatk CollectReadCounts -I ${bam} -R ${fasta} -L "\$INTERVALS" \\
        --interval-merging-rule OVERLAPPING_ONLY --format HDF5 \\
        -O ${prefix}_counts.hdf5

    # 2) DetermineGermlineContigPloidy CASE (against saved ploidy-model)
    gatk DetermineGermlineContigPloidy \\
        -I ${prefix}_counts.hdf5 --model "\$PLOIDY_MODEL" \\
        --output . --output-prefix ploidy_case
    PLOIDY_CALLS=ploidy_case-calls

    # 3) GermlineCNVCaller CASE per shard
    MODEL_ARGS=""; CALLS_ARGS=""
    for k in \$(seq 0 \$((NSHARD-1))); do
        gatk GermlineCNVCaller --run-mode CASE \\
            -I ${prefix}_counts.hdf5 \\
            --contig-ploidy-calls \$PLOIDY_CALLS \\
            --model \$MODEL_DIR/shard_\$k/gcnv-model \\
            --output case_\$k --output-prefix gcnv_case
        MODEL_ARGS="\$MODEL_ARGS --model-shard-path \$MODEL_DIR/shard_\$k/gcnv-model"
        CALLS_ARGS="\$CALLS_ARGS --calls-shard-path case_\$k/gcnv_case-calls"
    done

    # 4) Postprocess across all shards
    gatk PostprocessGermlineCNVCalls \$MODEL_ARGS \$CALLS_ARGS \\
        --contig-ploidy-calls \$PLOIDY_CALLS --sample-index 0 \\
        --output-genotyped-intervals ${prefix}_gcnv_intervals.vcf.gz \\
        --output-genotyped-segments ${prefix}_gcnv_raw.vcf.gz \\
        --output-denoised-copy-ratios ${prefix}_gcnv_denoised_cr.tsv

    # 5) QS filter (same as COHORT path)
    python3 /home/user/NGS/scripts/gcnv_qs_filter.py \\
        --input ${prefix}_gcnv_raw.vcf.gz \\
        --output ${prefix}_gcnv_segments.vcf.gz \\
        --qc-output ${prefix}_gcnv_qc.tsv \\
        --sample ${prefix} \\
        --qs-del ${qs_del} --qs-dup ${qs_dup} --min-exons ${min_exons} --ref-panel-size \$NSHARD

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_gcnv_segments.vcf.gz ${prefix}_gcnv_denoised_cr.tsv ${prefix}_gcnv_qc.tsv
    echo '"${task.process}": {gatk: stub}' > versions.yml
    """
}
