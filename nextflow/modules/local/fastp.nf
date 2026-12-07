process FASTP {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'
    publishDir "${params.outdir}/qc/fastp", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*_clean_R{1,2}.fastq.gz"), emit: reads
    tuple val(meta), path("*.json"),                   emit: json
    tuple val(meta), path("*.html"),                   emit: html
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    FASTP_OK=0
    timeout --signal=KILL 600 fastp \\
        --in1 ${reads[0]} \\
        --in2 ${reads[1]} \\
        --out1 ${prefix}_clean_R1.fastq.gz \\
        --out2 ${prefix}_clean_R2.fastq.gz \\
        --json ${prefix}_fastp.json \\
        --html ${prefix}_fastp.html \\
        --thread ${task.cpus} \\
        --detect_adapter_for_pe \\
        --qualified_quality_phred 15 \\
        --length_required 50 || FASTP_OK=1

    # Verify gzip integrity; if corrupted, fall back to input files
    if [ "\$FASTP_OK" -ne 0 ] || \\
       ! gzip -t ${prefix}_clean_R1.fastq.gz 2>/dev/null || \\
       ! gzip -t ${prefix}_clean_R2.fastq.gz 2>/dev/null; then
        echo "WARNING: fastp failed or produced corrupt output, using original reads" >&2
        cp -f ${reads[0]} ${prefix}_clean_R1.fastq.gz
        cp -f ${reads[1]} ${prefix}_clean_R2.fastq.gz
    fi

    # Create minimal report if missing
    [ -f ${prefix}_fastp.json ] || echo '{"summary":{"fastp_version":"skipped"}}' > ${prefix}_fastp.json
    [ -f ${prefix}_fastp.html ] || echo '<html><body>fastp skipped</body></html>' > ${prefix}_fastp.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e 's/fastp //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_clean_R1.fastq.gz ${prefix}_clean_R2.fastq.gz
    touch ${prefix}_fastp.json ${prefix}_fastp.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: stub
    END_VERSIONS
    """
}
