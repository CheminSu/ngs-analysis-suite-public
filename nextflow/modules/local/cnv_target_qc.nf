process CNV_TARGET_QC {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/cnv/target_qc", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  target_bed

    output:
    tuple val(meta), path("${meta.id}_target_qc.tsv"), emit: qc
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def qc_script = '/home/user/NGS/scripts/cnv_target_qc.py'
    """
    # WES CNV低マッパビリティ対策ガイド①: per-target カバレッジ + MAPQ0割合。
    # mosdepth を2回 (全リード / MAPQ>=1) 回し、差分から MAPQ0割合(多重マップ=segdup由来ノイズ)を算出。
    mosdepth --threads ${task.cpus} --fast-mode --no-per-base \\
        --by ${target_bed} ${prefix}.all ${bam}
    mosdepth --threads ${task.cpus} --fast-mode --no-per-base -Q 1 \\
        --by ${target_bed} ${prefix}.mapq1 ${bam}

    python3 ${qc_script} \\
        --all   ${prefix}.all.regions.bed.gz \\
        --mapq1 ${prefix}.mapq1.regions.bed.gz \\
        -o ${prefix}_target_qc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/mosdepth //')
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "chrom\\tstart\\tend\\tmean_norm_depth\\tcv\\tmapq0_frac_median\\tflag_lowcov\\tflag_unstable\\tflag_multimap\\tunreliable\\tn_samples" > ${prefix}_target_qc.tsv
    touch versions.yml
    """
}
