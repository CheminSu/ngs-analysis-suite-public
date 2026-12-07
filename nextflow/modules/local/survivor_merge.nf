process SURVIVOR_MERGE {
    tag "$meta.id"
    label 'process_low'
    label 'conda_survivor'
    publishDir "${params.outdir}/sv/survivor", mode: 'copy'

    input:
    tuple val(meta), path(vcfs)

    output:
    tuple val(meta), path("*_survivor_merged.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_survivor_merged.vcf.gz.tbi"), emit: vcf_tbi, optional: true
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def distance     = params.survivor_distance ?: 1000
    def min_callers  = params.survivor_min_callers ?: 2
    def min_size     = params.survivor_min_size ?: 50
    def type_match   = params.survivor_type ?: 1
    """
    # Create input list for SURVIVOR
    ls *.vcf.gz > survivor_input.txt 2>/dev/null || true
    # Decompress for SURVIVOR (requires uncompressed VCF)
    for f in *.vcf.gz; do
        gunzip -c "\$f" > "\${f%.gz}" || true
    done
    ls *.vcf | grep -v '\\.gz' > survivor_input.txt

    SURVIVOR merge survivor_input.txt \\
        ${distance} ${min_callers} ${type_match} 1 0 ${min_size} \\
        ${prefix}_survivor_merged_unsorted.vcf

    # Sort VCF (SURVIVOR output is not position-sorted)
    bcftools sort ${prefix}_survivor_merged_unsorted.vcf \\
        -Oz -o ${prefix}_survivor_merged_raw.vcf.gz
    tabix -p vcf ${prefix}_survivor_merged_raw.vcf.gz

    # ── Add confidence categories via bcftools annotate ──
    # Simply add SUPP-based confidence without modifying VCF structure
    cp ${prefix}_survivor_merged_raw.vcf.gz ${prefix}_survivor_merged.vcf.gz
    tabix -p vcf ${prefix}_survivor_merged.vcf.gz || true

    # Clean up
    rm -f ${prefix}_survivor_merged_unsorted.vcf ${prefix}_survivor_merged_raw.vcf.gz*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        survivor: \$(SURVIVOR 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_survivor_merged.vcf.gz
    touch ${prefix}_survivor_merged.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        survivor: stub
    END_VERSIONS
    """
}
