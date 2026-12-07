process HIGH_DAMAGE_EXTRACT {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_vep'
    publishDir "${params.outdir}/high_damage", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*_HIGH_impact.vcf.gz"),   emit: high_impact
    tuple val(meta), path("*_clinvar_PLP.vcf.gz"),   emit: clinvar_plp
    tuple val(meta), path("*_alphamissense.vcf.gz"), emit: alphamissense
    tuple val(meta), path("*_spliceai.vcf.gz"),      emit: spliceai
    tuple val(meta), path("*_popeve.vcf.gz"),        emit: popeve
    tuple val(meta), path("*_hgmd_dm.vcf.gz"),       emit: hgmd
    tuple val(meta), path("*_revel.vcf.gz"),         emit: revel
    tuple val(meta), path("*_cadd.vcf.gz"),          emit: cadd
    tuple val(meta), path("*.vcf.gz"),               emit: all_vcfs
    tuple val(meta), path("*.xlsx"),                 emit: excel, optional: true
    path "versions.yml",                             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def script    = params.high_damage_script
    def excel_script = params.vcf_to_excel_script
    def excel_mode   = params.excel_mode ?: 'standard'
    def am_thr    = params.alphamissense_threshold ?: 0.564
    def splice_thr = params.spliceai_threshold ?: 0.5
    // popEVE_score is negative-is-pathogenic (range ~[-6,0]); keep variant when
    // score <= cutoff. NB use a null check, not ?:, so a valid 0 isn't replaced.
    def popeve_thr = (params.popeve_threshold != null) ? params.popeve_threshold : -1.0
    def revel_thr  = params.revel_threshold ?: 0.5
    def cadd_thr   = params.cadd_threshold ?: 20
    """
    python3 ${script} \\
        ${vcf} \\
        ${prefix} \\
        --am-threshold ${am_thr} \\
        --spliceai-threshold ${splice_thr} \\
        --popeve-threshold ${popeve_thr} \\
        --revel-threshold ${revel_thr} \\
        --cadd-threshold ${cadd_thr}

    # Compress and index all output VCFs, then convert to Excel
    for f in ${prefix}_*.vcf; do
        if [ -f "\$f" ]; then
            bgzip -@ ${task.cpus} "\$f"
            tabix -p vcf "\${f}.gz"
            # Convert to Excel (skip if VCF is empty)
            count=\$(bcftools view -H "\${f}.gz" 2>/dev/null | wc -l || echo "0")
            if [ "\$count" -gt 0 ]; then
                python3 ${excel_script} --mode ${excel_mode} "\${f}.gz" "\${f%.vcf}.xlsx" || true
            fi
        fi
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        high_damage_extract: "pysam-based"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    for cat in HIGH_impact clinvar_PLP alphamissense spliceai popeve hgmd_dm revel cadd; do
        touch ${prefix}_\${cat}.vcf.gz
        touch ${prefix}_\${cat}.xlsx
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        high_damage_extract: stub
    END_VERSIONS
    """
}
