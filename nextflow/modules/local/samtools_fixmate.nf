process SAMTOOLS_FIXMATE {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'
    // ALT_RESCUE 有効時は最終 BAM をそちらが公開する (同名 *_fixed.bam の二重公開を回避)
    publishDir "${params.outdir}/alignment", mode: 'copy', enabled: !(params.run_alt_rescue ?: false)

    // Retry up to 2 times on transient I/O errors (BGZF CRC mismatch from flaky disks)
    errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*_fixed.bam"),     emit: bam
    tuple val(meta), path("*_fixed.bam.bai"), emit: bai
    path "versions.yml",                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail

    samtools sort -n -@ ${task.cpus} ${bam} -o ${prefix}_namesorted.bam
    samtools fixmate -m -@ ${task.cpus} ${prefix}_namesorted.bam ${prefix}_fixmate.bam
    samtools sort -@ ${task.cpus} ${prefix}_fixmate.bam -o ${prefix}_fixed.bam
    samtools index ${prefix}_fixed.bam
    rm -f ${prefix}_namesorted.bam ${prefix}_fixmate.bam

    # ── Deep BAM integrity check ──────────────────────────────────────────────
    # samtools quickcheck only validates EOF marker. A BGZF block CRC mismatch
    # (e.g. from a flaky USB disk during write) will pass quickcheck but fail
    # downstream tools like Manta that do a full scan. Force a full-file read so
    # every BGZF block CRC32 is verified; non-zero exit triggers retry.
    echo "[FIXMATE] Verifying BAM block CRCs for ${prefix}_fixed.bam ..."
    if ! samtools view -@ ${task.cpus} ${prefix}_fixed.bam > /dev/null 2> bam_check.err ; then
        echo "[FIXMATE] BAM CRC verification FAILED (attempt ${task.attempt}):" >&2
        cat bam_check.err >&2
        exit 1
    fi
    echo "[FIXMATE] BAM CRC verification PASSED"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_fixed.bam ${prefix}_fixed.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
