/*
 * GRIDSS2: 局所アセンブリベースSV検出 (WGS)
 * Cameron DL, et al. Genome Biol 2021;22:202
 * BP解像度最良クラス。複雑再構成の検出に強い。conda env: gridss_env
 */
process GRIDSS {
    tag "$meta.id"
    label 'process_high'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/sv/gridss", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai

    output:
    tuple val(meta), path("*_gridss.vcf.gz"),     emit: vcf, optional: true
    tuple val(meta), path("*_gridss.vcf.gz.tbi"), emit: vcf_tbi, optional: true
    path "versions.yml",                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export PATH="/home/user/miniconda3/envs/gridss_env/bin:\$PATH"
    gridss \\
        --reference ${fasta} \\
        --output ${prefix}_gridss.vcf.gz \\
        --assembly ${prefix}_assembly.bam \\
        --threads ${task.cpus} \\
        --workingdir gridss_work \\
        ${bam}
    if [ -f ${prefix}_gridss.vcf.gz ] && [ ! -f ${prefix}_gridss.vcf.gz.tbi ]; then
        tabix -p vcf ${prefix}_gridss.vcf.gz || true
    fi

    cat <<-'END_VERSIONS' > versions.yml
    "${task.process}":
        gridss: "2.13"
END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_gridss.vcf.gz
    touch ${prefix}_gridss.vcf.gz.tbi versions.yml
    """
}
