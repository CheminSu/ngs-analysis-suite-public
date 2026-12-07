process SLIVAR_INHERITANCE {
    tag "$meta.id"
    label 'process_low'
    label 'conda_slivar'
    publishDir "${params.outdir}/inheritance/slivar", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path  ped
    path  gnomad_zip
    path  slivar_js

    output:
    tuple val(meta), path("*_slivar_*.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_slivar_*.vcf.gz.tbi"),  emit: tbi, optional: true
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def slivar_bin = params.slivar_bin ?: 'slivar'
    """
    # ── Step 1: De novo ──
    ${slivar_bin} expr \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --js ${slivar_js} \\
        -g ${gnomad_zip} \\
        --pass-only \\
        --info '(variant.FILTER=="PASS" || variant.FILTER==".") && variant.INFO.gnomad_popmax_af < 0.01' \\
        --trio 'denovo:denovo(kid, mom, dad)' \\
    | bgzip -c > ${prefix}_slivar_denovo.vcf.gz
    tabix -p vcf ${prefix}_slivar_denovo.vcf.gz

    # ── Step 2: Autosomal Recessive ──
    ${slivar_bin} expr \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --js ${slivar_js} \\
        -g ${gnomad_zip} \\
        --pass-only \\
        --info '(variant.FILTER=="PASS" || variant.FILTER==".") && variant.INFO.gnomad_popmax_af < 0.01' \\
        --trio 'recessive:recessive(kid, mom, dad)' \\
    | bgzip -c > ${prefix}_slivar_recessive.vcf.gz
    tabix -p vcf ${prefix}_slivar_recessive.vcf.gz

    # ── Step 3: Compound Het (2-step) ──
    # Step 3a: Identify compound het candidates
    ${slivar_bin} expr \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --js ${slivar_js} \\
        -g ${gnomad_zip} \\
        --pass-only \\
        --info '(variant.FILTER=="PASS" || variant.FILTER==".") && variant.INFO.gnomad_popmax_af < 0.01' \\
        --trio 'comphet_side:comphet_side(kid, mom, dad)' \\
    | bgzip -c > ${prefix}_slivar_comphet_candidates.vcf.gz
    tabix -p vcf ${prefix}_slivar_comphet_candidates.vcf.gz

    # Step 3b: Pair candidates into true compound hets per gene
    ${slivar_bin} compound-hets \\
        --vcf ${prefix}_slivar_comphet_candidates.vcf.gz \\
        --ped ${ped} \\
        --sample-field comphet_side \\
    | bgzip -c > ${prefix}_slivar_compound_het.vcf.gz
    tabix -p vcf ${prefix}_slivar_compound_het.vcf.gz

    # ── Step 4: X-linked De novo ──
    ${slivar_bin} expr \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --js ${slivar_js} \\
        -g ${gnomad_zip} \\
        --pass-only \\
        --info '(variant.FILTER=="PASS" || variant.FILTER==".") && variant.INFO.gnomad_popmax_af < 0.01' \\
        --trio 'x_denovo:x_denovo(kid, mom, dad)' \\
    | bgzip -c > ${prefix}_slivar_x_denovo.vcf.gz
    tabix -p vcf ${prefix}_slivar_x_denovo.vcf.gz

    # ── Step 5: X-linked Recessive ──
    ${slivar_bin} expr \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --js ${slivar_js} \\
        -g ${gnomad_zip} \\
        --pass-only \\
        --info '(variant.FILTER=="PASS" || variant.FILTER==".") && variant.INFO.gnomad_popmax_af < 0.01' \\
        --trio 'x_recessive:x_recessive(kid, mom, dad)' \\
    | bgzip -c > ${prefix}_slivar_x_recessive.vcf.gz
    tabix -p vcf ${prefix}_slivar_x_recessive.vcf.gz

    # Clean up intermediate candidates file
    rm -f ${prefix}_slivar_comphet_candidates.vcf.gz ${prefix}_slivar_comphet_candidates.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar: \$(${slivar_bin} --help 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    for mode in denovo recessive compound_het x_denovo x_recessive; do
        touch ${prefix}_slivar_\${mode}.vcf.gz
        touch ${prefix}_slivar_\${mode}.vcf.gz.tbi
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar: stub
    END_VERSIONS
    """
}
