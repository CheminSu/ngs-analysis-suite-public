process EXOMISER {
    tag "$meta.id"
    label 'process_high'
    label 'conda_exomiser'
    publishDir "${params.outdir}/exomiser", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    path  ped

    output:
    tuple val(meta), path("*_exomiser*"), emit: results
    path "versions.yml",                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def exomiser_dir = params.exomiser_dir
    def exomiser_jar = params.exomiser_jar
    def exomiser_java = params.exomiser_java
    def hpo_terms_str = params.hpo_terms ?: ''
    def hpo_ids_line  = ''
    def hiphive_line  = ''
    if (hpo_terms_str) {
        def hpo_list = hpo_terms_str.split(',').collect { '"' + it.trim() + '"' }.join(', ')
        hpo_ids_line = "\n        hpoIds: [${hpo_list}]"
        hiphive_line = "\n            - hiPhivePrioritiser: {}"
    }
    """
    # Detect single vs multi-sample VCF
    NUM_SAMPLES=\$(bcftools query -l ${vcf} | wc -l)

    if [ "\$NUM_SAMPLES" -eq 1 ]; then
        # Single-sample VCF: use actual VCF sample name as proband
        PROBAND_ID=\$(bcftools query -l ${vcf} | head -1)
    else
        # Multi-sample VCF: extract proband from PED file
        if [ -f "${ped}" ] && [ "${ped}" != "NO_PED" ]; then
            PROBAND_ID=\$(grep -v '^#' ${ped} | awk -F'\\t' '\$3 != "0" && \$3 != "" {print \$2; exit}')
            if [ -z "\$PROBAND_ID" ]; then
                PROBAND_ID=\$(grep -v '^#' ${ped} | head -1 | awk -F'\\t' '{print \$2}')
            fi
        else
            PROBAND_ID=\$(bcftools query -l ${vcf} | head -1)
        fi
    fi

    # 2026-09-06: proband は引用符必須 — 検体名が数字のみ (例 099) だと YAML が 8 進数 (11) に解釈し Exomiser が停止する
    cat > exomiser_config.yml << EXOMISER_EOF
    analysis:
        vcf: ${vcf}
        ped: ${ped}
        proband: "\$PROBAND_ID"${hpo_ids_line}
        genomeAssembly: hg38
        inheritanceModes:
            AUTOSOMAL_DOMINANT: 0.1
            AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1
            AUTOSOMAL_RECESSIVE_COMP_HET: 2.0
            X_RECESSIVE_HOM_ALT: 0.1
            X_RECESSIVE_COMP_HET: 2.0
            MITOCHONDRIAL: 0.2
        frequencySources:
            - THOUSAND_GENOMES
            - GNOMAD_E_AFR
            - GNOMAD_E_AMR
            - GNOMAD_E_EAS
            - GNOMAD_E_NFE
            - GNOMAD_E_SAS
            - GNOMAD_G_AFR
            - GNOMAD_G_AMR
            - GNOMAD_G_EAS
            - GNOMAD_G_NFE
            - GNOMAD_G_SAS
        analysisMode: PASS_ONLY
        pathogenicitySources:
            - POLYPHEN
            - MUTATION_TASTER
            - SIFT
            - REVEL
            - MVP
        steps:
            - variantEffectFilter:
                remove:
                    - UPSTREAM_GENE_VARIANT
                    - DOWNSTREAM_GENE_VARIANT
                    - INTERGENIC_VARIANT
                    - REGULATORY_REGION_VARIANT
                    - NON_CODING_TRANSCRIPT_VARIANT
                    - NON_CODING_TRANSCRIPT_EXON_VARIANT
            - frequencyFilter:
                maxFrequency: 1.0
            - pathogenicityFilter:
                keepNonPathogenic: true
            - inheritanceFilter: {}
            - omimPrioritiser: {}${hiphive_line}
    outputOptions:
        outputContributingVariantsOnly: false
        numGenes: 0
        outputDirectory: .
        outputFormats:
            - HTML
            - JSON
            - TSV_GENE
            - TSV_VARIANT
            - VCF
    EXOMISER_EOF

    # Single-sample VCF or no PED: remove ped line
    if [ "\$NUM_SAMPLES" -eq 1 ] || [ ! -f "${ped}" ] || [ "${ped}" = "NO_PED" ]; then
        sed -i '/^[[:space:]]*ped:/d' exomiser_config.yml
    fi

    HEAP_MB=\$(( ${task.memory.toMega()} - 1024 ))
    ${exomiser_java} -Xmx\${HEAP_MB}m \\
        -jar ${exomiser_dir}/${exomiser_jar} \\
        --analysis exomiser_config.yml \\
        --spring.config.location=${exomiser_dir}/application.properties

    # Rename outputs with prefix
    for f in *.html *.json *.tsv *.vcf; do
        [ -f "\$f" ] && mv "\$f" "${prefix}_exomiser_\$f" || true
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        exomiser: "14.0.2"
        java: \$(${exomiser_java} -version 2>&1 | head -1)
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_exomiser_results.html
    touch ${prefix}_exomiser_results.json
    touch ${prefix}_exomiser_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        exomiser: stub
    END_VERSIONS
    """
}
