process MEGANE {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_megane'
    publishDir "${params.outdir}/repeat/megane", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta

    output:
    tuple val(meta), path("*_megane_*"),  emit: results
    path "versions.yml",                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix      = task.ext.prefix ?: "${meta.id}"
    def megane_dir  = params.megane_dir
    def mk_file     = params.megane_mk
    def fadb        = params.megane_fadb
    def rep         = params.megane_rep
    def repout      = params.megane_repout
    def repremove   = params.megane_repremove
    def pA_ME       = params.megane_pA_ME
    def mainchr     = params.megane_mainchr
    """
    # MEGAnE: Mobile Element Genotype Analysis (GRCh38)
    python3 ${megane_dir}/1_indiv_call_genotype.py \\
        -i ${bam} \\
        -fa ${fasta} \\
        -fadb ${fadb} \\
        -mk ${mk_file} \\
        -rep ${rep} \\
        -repout ${repout} \\
        -repremove ${repremove} \\
        -pA_ME ${pA_ME} \\
        -mainchr ${mainchr} \\
        -sample_name ${prefix} \\
        -outdir ${prefix}_megane_out \\
        -p ${task.cpus} || true

    # Collect results
    if [ -d "${prefix}_megane_out" ] && [ "\$(ls -A ${prefix}_megane_out 2>/dev/null)" ]; then
        for f in ${prefix}_megane_out/*; do
            cp "\$f" "${prefix}_megane_\$(basename \$f)"
        done
    fi

    # Ensure at least one output exists
    touch ${prefix}_megane_results.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megane: \$(python3 ${megane_dir}/1_indiv_call_genotype.py -v 2>&1 | head -1 || echo "1.0.0")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_megane_results.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megane: stub
    END_VERSIONS
    """

}
