process BCFTOOLS_QUALITY_FILTER {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'
    publishDir "${params.outdir}/filtering/quality", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta

    output:
    tuple val(meta), path("*_quality_filtered.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_quality_filtered.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def min_dp = params.min_dp ?: 10
    def gq     = params.gq_strict ?: 20
    def ab_min = params.ab_min ?: 0.25
    def ab_max = params.ab_max ?: 0.75
    // Caller-specific filtering strategy:
    //   DeepVariant: ML-based quality model → DP filter only, no site-level filter
    //   GATK HC:     Gold standard Best Practices → PASS only + DP + GQ
    //     Ref: DePristo et al., Nat Genet 43:491-498, 2011
    //     Ref: Van der Auwera et al., Curr Protoc Bioinformatics 43:11.10.1-33, 2013
    def is_dv       = task.process.contains('DV_DOWNSTREAM')
    def pass_flag   = is_dv ? '' : '-f .,PASS'
    def filter_expr = is_dv ? "FORMAT/DP>=${min_dp}" : "FORMAT/DP>=${min_dp} && FORMAT/GQ>=${gq}"
    def filter_desc = is_dv ? "DP>=${min_dp} (DeepVariant: ML QC, no site/GQ filter)" : "FILTER=PASS + DP>=${min_dp} + GQ>=${gq} (GATK Gold Standard)"
    """
    echo "[QF] Filter: ${filter_desc}"
    echo "[QF] AB filter: het calls with AB in [${ab_min}, ${ab_max}]"

    # Step 1: Variant normalization (multiallelic split + left-alignment)
    bcftools norm \\
        --threads ${task.cpus} \\
        -m-both \\
        -f ${fasta} \\
        ${vcf} \\
        -Oz -o ${prefix}_normalized.vcf.gz
    tabix -p vcf ${prefix}_normalized.vcf.gz

    NORM_COUNT=\$(bcftools view -H ${prefix}_normalized.vcf.gz | wc -l)
    echo "[QF] After normalization: \${NORM_COUNT} variants"

    # Step 2: DP/GQ filtering (caller-specific)
    bcftools view \\
        ${pass_flag} \\
        -i '${filter_expr}' \\
        --threads ${task.cpus} \\
        -Oz -o ${prefix}_dpgq_filtered.vcf.gz \\
        ${prefix}_normalized.vcf.gz
    tabix -p vcf ${prefix}_dpgq_filtered.vcf.gz

    DPGQ_COUNT=\$(bcftools view -H ${prefix}_dpgq_filtered.vcf.gz | wc -l)
    echo "[QF] After DP/GQ filter: \${DPGQ_COUNT} variants (${filter_desc})"

    # Step 3: AB filtering (heterozygous calls only)
    # Ref: Li 2011, Bioinformatics — standard clinical AB thresholds
    bcftools view \\
        --threads ${task.cpus} \\
        -i 'GT="het"' \\
        ${prefix}_dpgq_filtered.vcf.gz \\
    | bcftools view \\
        --threads ${task.cpus} \\
        -i "FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) >= ${ab_min} && FORMAT/AD[*:1]/(FORMAT/AD[*:0]+FORMAT/AD[*:1]) <= ${ab_max}" \\
        -Oz -o ${prefix}_het_ab_filtered.vcf.gz \\
    || true

    bcftools view \\
        --threads ${task.cpus} \\
        -i 'GT!="het"' \\
        ${prefix}_dpgq_filtered.vcf.gz \\
        -Oz -o ${prefix}_nonhet.vcf.gz \\
    || true

    tabix -p vcf ${prefix}_het_ab_filtered.vcf.gz 2>/dev/null || true
    tabix -p vcf ${prefix}_nonhet.vcf.gz 2>/dev/null || true

    # Step 4: Recombine het (AB-filtered) + non-het, sort, deduplicate
    bcftools concat \\
        --threads ${task.cpus} \\
        -a ${prefix}_het_ab_filtered.vcf.gz ${prefix}_nonhet.vcf.gz \\
    | bcftools sort \\
    | bcftools norm -d none \\
        -Oz -o ${prefix}_quality_filtered.vcf.gz

    tabix -p vcf ${prefix}_quality_filtered.vcf.gz

    # Report filtering stats
    INPUT_COUNT=\$(bcftools view -H ${vcf} | wc -l)
    OUTPUT_COUNT=\$(bcftools view -H ${prefix}_quality_filtered.vcf.gz | wc -l)
    HET_KEPT=\$(bcftools view -H ${prefix}_het_ab_filtered.vcf.gz 2>/dev/null | wc -l || echo 0)
    HET_TOTAL=\$(bcftools view -H -i 'GT="het"' ${prefix}_dpgq_filtered.vcf.gz 2>/dev/null | wc -l || echo 0)
    echo "[QF] Input: \${INPUT_COUNT} → Norm: \${NORM_COUNT} → DP/GQ: \${DPGQ_COUNT} → Final: \${OUTPUT_COUNT}"
    echo "[QF] AB filter: \${HET_TOTAL} het variants → \${HET_KEPT} kept (AB ${ab_min}-${ab_max})"

    # Clean up intermediate files
    rm -f ${prefix}_normalized.vcf.gz* ${prefix}_dpgq_filtered.vcf.gz* \\
          ${prefix}_het_ab_filtered.vcf.gz* ${prefix}_nonhet.vcf.gz*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_quality_filtered.vcf.gz ${prefix}_quality_filtered.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
