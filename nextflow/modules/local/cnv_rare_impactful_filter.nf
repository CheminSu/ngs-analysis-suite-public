/*
 * CNV Rare-Impactful Filter
 *
 * Apply post-ensemble filter to keep only:
 *   gnomAD_SameSize_Carriers == 0
 *   AND ToMMo_SameSize_Carriers_min == 0
 *   AND (HI/TS gene present OR Gene_count >= min_genes)
 *
 * Output:
 *   cnv_rare_impactful.tsv  - Filtered CNVs with Gene_count + Filter_Reason columns
 *   cnv_rare_impactful.bed  - Filtered BED for IGV / downstream tools
 */
process CNV_RARE_IMPACTFUL_FILTER {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv/ensemble", mode: 'copy'

    input:
    tuple val(meta), path(ensemble_tsv)
    tuple val(meta2), path(annotsv_tsv)
    path bam
    path bai

    output:
    tuple val(meta), path("cnv_rare_impactful.tsv"), emit: tsv
    tuple val(meta), path("cnv_rare_impactful.bed"), emit: bed
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def min_genes = params.cnv_filter_min_genes ?: 30
    def bam_arg = bam.name.startsWith('NO_FILE') ? '' : "--bam ${bam}"
    """
    python3 /home/user/NGS/scripts/filter_cnv_rare_impactful.py \\
        --ensemble-tsv ${ensemble_tsv} \\
        --annotsv-tsv ${annotsv_tsv} \\
        ${bam_arg} \\
        --output-tsv cnv_rare_impactful.tsv \\
        --output-bed cnv_rare_impactful.bed \\
        --min-genes ${min_genes}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
        samtools: \$(samtools --version 2>/dev/null | head -1 | sed 's/samtools //' || echo unknown)
    END_VERSIONS
    """

    stub:
    """
    echo -e "chrom\\tstart\\tend\\ttype" > cnv_rare_impactful.tsv
    echo -e "#chrom\\tstart\\tend\\ttype" > cnv_rare_impactful.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
