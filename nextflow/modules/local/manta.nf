/*
 * Manta SV Detection (Dual-mode: exome + WGS)
 *
 * Runs Manta twice:
 *   (a) --exome: High-specificity DEL/DUP detection in target regions
 *   (b) no --exome: WGS-mode to capture balanced SVs from off-target reads
 * Both diploidSV outputs are merged with SURVIVOR-style deduplication
 */
process MANTA {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_manta'
    publishDir "${params.outdir}/sv/manta", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai

    output:
    tuple val(meta), path("*_manta_sv.vcf.gz"),              emit: sv_vcf
    tuple val(meta), path("*_manta_sv.vcf.gz.tbi"),          emit: sv_vcf_tbi, optional: true
    tuple val(meta), path("*_manta_exome.vcf.gz"),           emit: exome_vcf, optional: true
    tuple val(meta), path("*_manta_wgs.vcf.gz"),             emit: wgs_vcf, optional: true
    tuple val(meta), path("*_manta_candidates.vcf.gz"),      emit: candidates, optional: true
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bam_args = bam.collect { "--bam $it" }.join(' ')
    def bam_list = bam.collect { "$it" }.join(' ')
    def dual_mode = params.manta_dual_mode != false
    """
    # ── Pre-flight BAM integrity scan ─────────────────────────────────────────
    # Manta does a full-genome BGZF scan, so a single corrupted block (e.g. from
    # a flaky disk during fixmate) terminates the whole pipeline. Detect that
    # here and emit empty VCFs instead of crashing — downstream SV merging will
    # simply lack this sample's Manta calls.
    bam_corrupt=0
    for b in ${bam_list}; do
        echo "[MANTA] Pre-flight CRC scan: \$b"
        if ! samtools view -@ ${task.cpus} \$b > /dev/null 2> manta_bam_check.err ; then
            echo "[MANTA][WARN] BAM CRC failed for \$b — skipping Manta for this sample" >&2
            cat manta_bam_check.err >&2
            bam_corrupt=1
            break
        fi
    done

    if [ "\$bam_corrupt" = "1" ]; then
        echo "##fileformat=VCFv4.2" | bgzip > ${prefix}_manta_sv.vcf.gz
        tabix -p vcf ${prefix}_manta_sv.vcf.gz || true
        cp ${prefix}_manta_sv.vcf.gz ${prefix}_manta_exome.vcf.gz
        cp ${prefix}_manta_sv.vcf.gz ${prefix}_manta_wgs.vcf.gz
        cp ${prefix}_manta_sv.vcf.gz ${prefix}_manta_candidates.vcf.gz
        printf '%s\\n' '"${task.process}":' '    manta: skipped_due_to_corrupt_bam' > versions.yml
        exit 0
    fi

    # ── Run 1: Exome mode (high specificity) ──
    configManta.py \\
        ${bam_args} \\
        --referenceFasta ${fasta} \\
        --exome \\
        --runDir manta_exome

    python2 manta_exome/runWorkflow.py \\
        -j ${task.cpus} \\
        -g ${task.memory.toGiga()}

    if [ -f manta_exome/results/variants/diploidSV.vcf.gz ]; then
        cp manta_exome/results/variants/diploidSV.vcf.gz ${prefix}_manta_exome.vcf.gz
    else
        cp manta_exome/results/variants/candidateSV.vcf.gz ${prefix}_manta_exome.vcf.gz
    fi
    tabix -p vcf ${prefix}_manta_exome.vcf.gz || true

    if [ "${dual_mode}" = "true" ]; then
        # ── Run 2: WGS mode (balanced SV from off-target reads) ──
        configManta.py \\
            ${bam_args} \\
            --referenceFasta ${fasta} \\
            --runDir manta_wgs

        python2 manta_wgs/runWorkflow.py \\
            -j ${task.cpus} \\
            -g ${task.memory.toGiga()}

        if [ -f manta_wgs/results/variants/diploidSV.vcf.gz ]; then
            cp manta_wgs/results/variants/diploidSV.vcf.gz ${prefix}_manta_wgs.vcf.gz
        else
            cp manta_wgs/results/variants/candidateSV.vcf.gz ${prefix}_manta_wgs.vcf.gz
        fi
        tabix -p vcf ${prefix}_manta_wgs.vcf.gz || true

        # ── Merge: Combine exome + WGS, deduplicate by position ──
        bcftools concat -a -D \\
            ${prefix}_manta_exome.vcf.gz \\
            ${prefix}_manta_wgs.vcf.gz \\
            | bcftools sort -Oz -o ${prefix}_manta_sv.vcf.gz
    else
        cp ${prefix}_manta_exome.vcf.gz ${prefix}_manta_sv.vcf.gz
    fi
    tabix -p vcf ${prefix}_manta_sv.vcf.gz || true

    cp manta_exome/results/variants/candidateSV.vcf.gz ${prefix}_manta_candidates.vcf.gz || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        manta: \$(configManta.py --version 2>&1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_manta_sv.vcf.gz
    touch ${prefix}_manta_sv.vcf.gz.tbi
    echo "" | gzip > ${prefix}_manta_exome.vcf.gz
    echo "" | gzip > ${prefix}_manta_wgs.vcf.gz
    echo "" | gzip > ${prefix}_manta_candidates.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        manta: stub
    END_VERSIONS
    """
}
