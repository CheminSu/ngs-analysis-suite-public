/*
 * REViewer: Visual Verification of Repeat Expansions
 *
 * Generates read pileup images for ExpansionHunter loci
 * Useful for visual confirmation of pathogenic repeat expansions
 *
 * Requires: REViewer binary + ExpansionHunter output
 */
process REVIEWER {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/repeat/reviewer", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  eh_vcf        // ExpansionHunter VCF output
    path  variant_catalog  // ExpansionHunter variant catalog JSON

    output:
    tuple val(meta), path("*.svg"),  emit: images, optional: true
    path "versions.yml",             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reviewer_bin = params.reviewer_bin ?: '/home/user/NGS/tools/REViewer'
    def loci = params.reviewer_loci ?: ''  // comma-separated: FMR1,HTT,ATXN1,...
    """
    if command -v ${reviewer_bin} &>/dev/null; then
        if [ -n "${loci}" ]; then
            # Run for specific loci
            for locus in \$(echo "${loci}" | tr ',' ' '); do
                ${reviewer_bin} \\
                    --reads ${bam} \\
                    --reference ${fasta} \\
                    --catalog ${variant_catalog} \\
                    --vcf ${eh_vcf} \\
                    --locus \$locus \\
                    --output-prefix ${prefix}_\$locus || true
            done
        else
            # Run for all loci in catalog with non-reference genotypes
            ${reviewer_bin} \\
                --reads ${bam} \\
                --reference ${fasta} \\
                --catalog ${variant_catalog} \\
                --vcf ${eh_vcf} \\
                --output-prefix ${prefix} || true
        fi
    else
        echo "REViewer not installed, skipping visualization"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        reviewer: \$(${reviewer_bin} --version 2>&1 || echo 'not installed')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_FMR1.svg
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        reviewer: stub
    END_VERSIONS
    """
}
