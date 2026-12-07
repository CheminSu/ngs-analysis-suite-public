/*
 * Auto-downsampling for CNV PoN matching
 *
 * Detects if patient BAM has significantly higher read depth than the
 * gCNV PoN's expected depth, and downsamples it to match.
 *
 * Why?
 *   GATK gCNV / ClinCNV / ExomeDepth all use relative read depth comparison
 *   against a Panel of Normals (PoN). If the patient is sequenced at much
 *   higher depth than the PoN samples, every region looks like a duplication
 *   and the caller produces hundreds of false positives.
 *
 *   Auto-downsample brings the patient depth to ~PoN_target depth (default 43x)
 *   so that gCNV's HMM can correctly identify CN states.
 *
 * Inputs:
 *   - meta + bam + bai
 *   - mosdepth summary file (to extract patient mean target depth)
 *
 * Outputs:
 *   - meta + (possibly downsampled) bam + bai
 *   - downsample_log.txt
 */
process AUTO_DOWNSAMPLE {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/alignment", mode: 'copy', pattern: '*_downsample_log.txt'

    input:
    tuple val(meta), path(bam), path(bai)
    path mosdepth_summary

    output:
    tuple val(meta), path("*.downsampled.bam"), path("*.downsampled.bam.bai"), emit: bam
    path "*_downsample_log.txt", emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def target_depth = params.gcnv_pon_target_depth ?: 43.0
    def upper_threshold = params.gcnv_pon_upper_depth ?: 55.0
    """
    # Extract patient's total target depth from mosdepth summary
    PATIENT_DEPTH=\$(awk -F'\\t' '\$1 == "total_region" {print \$4}' ${mosdepth_summary})
    if [ -z "\$PATIENT_DEPTH" ]; then
        PATIENT_DEPTH=\$(awk -F'\\t' '\$1 == "total" {print \$4}' ${mosdepth_summary})
    fi

    TARGET_DEPTH=${target_depth}
    UPPER_THRESHOLD=${upper_threshold}

    # Determine if downsample needed
    NEED_DS=\$(awk -v p="\$PATIENT_DEPTH" -v u="\$UPPER_THRESHOLD" 'BEGIN{print (p > u) ? 1 : 0}')
    FRACTION=\$(awk -v p="\$PATIENT_DEPTH" -v t="\$TARGET_DEPTH" 'BEGIN{f = t/p; if (f > 1) f = 1; printf "%.4f", f}')

    echo "=== Auto-downsample log ===" > ${prefix}_downsample_log.txt
    echo "Patient mean target depth: \$PATIENT_DEPTH x" >> ${prefix}_downsample_log.txt
    echo "PoN target depth         : \$TARGET_DEPTH x" >> ${prefix}_downsample_log.txt
    echo "Upper threshold          : \$UPPER_THRESHOLD x" >> ${prefix}_downsample_log.txt
    echo "Need downsample          : \$NEED_DS" >> ${prefix}_downsample_log.txt
    echo "Sampling fraction        : \$FRACTION" >> ${prefix}_downsample_log.txt
    echo "" >> ${prefix}_downsample_log.txt

    if [ "\$NEED_DS" = "1" ]; then
        echo "Action: DOWNSAMPLING (samtools view -s)" >> ${prefix}_downsample_log.txt
        # samtools view -s : seed.fraction (seed=42)
        SEED_FRAC="42.\${FRACTION#0.}"
        samtools view -@ ${task.cpus ?: 4} -b -s \${SEED_FRAC} -o ${prefix}.downsampled.bam ${bam}
        samtools index -@ ${task.cpus ?: 4} ${prefix}.downsampled.bam
        echo "Downsampled BAM created: ${prefix}.downsampled.bam" >> ${prefix}_downsample_log.txt
    else
        echo "Action: NO_OP (depth within tolerance)" >> ${prefix}_downsample_log.txt
        # Just create a symlink with the expected name to keep downstream consistent
        ln -sf ${bam} ${prefix}.downsampled.bam
        ln -sf ${bai} ${prefix}.downsampled.bam.bai
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.downsampled.bam ${prefix}.downsampled.bam.bai ${prefix}_downsample_log.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
