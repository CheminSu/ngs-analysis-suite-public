/*
 * CNV Post-process Refine (2026 standard, ACMG/ClinGen aligned)
 *
 * Applies the depth/mappability-aware refinements to cnv_ensemble_final.tsv:
 *   A. copy_number re-estimated from robust median denoised copy-ratio
 *      (sex-aware baseline) instead of trusting the caller CN_change.
 *   B. low-mappability (mean MAPQ < 10) / depth-refuted / hard-region /
 *      single-target calls are down-tiered (exclude-but-record). Calls over
 *      dosage-sensitive / OMIM-morbid genes become P3 "INDETERMINATE — needs
 *      orthogonal confirmation" instead of being dismissed as benign.
 *   C. emits cnv_clinical_candidates.tsv (actionable, read-depth-confident) and
 *      cnv_indeterminate_orthogonal.tsv (disease-gene calls needing MLPA/CMA),
 *      each with a per-CNV confirmation recommendation.
 *
 * Output (overwrites cnv_ensemble_final.tsv in place; .bak kept):
 *   cnv_ensemble_final.tsv               - refined table (extra QC columns)
 *   cnv_clinical_candidates.tsv
 *   cnv_indeterminate_orthogonal.tsv
 */
process CNV_POSTPROCESS_REFINE {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv/ensemble", mode: 'copy'

    input:
    tuple val(meta), path(final_tsv)
    path bam
    path bai
    path gcnv_denoised_cr
    path problematic_bed
    path target_qc

    output:
    tuple val(meta), path("cnv_ensemble_final.tsv"),        emit: final_tsv
    tuple val(meta), path("cnv_clinical_candidates.tsv"),   emit: candidates
    tuple val(meta), path("cnv_indeterminate_orthogonal.tsv"), emit: indeterminate
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def bam_arg = bam.name.startsWith('NO_FILE') ? '' : "--bam ${bam}"
    def cr_arg  = gcnv_denoised_cr.name.startsWith('NO_FILE') ? '' : "--gcnv-denoised-cr ${gcnv_denoised_cr}"
    def prob_arg = problematic_bed.name.startsWith('NO_FILE') ? '' : "--problematic-bed ${problematic_bed}"
    def tqc_arg = target_qc.name.startsWith('NO_FILE') ? '' : "--target-qc ${target_qc}"
    """
    # work on a local copy so --in-place produces cnv_ensemble_final.tsv here
    cp ${final_tsv} cnv_ensemble_final.input.tsv
    python3 /home/user/NGS/scripts/cnv_postprocess_refine.py \\
        --final cnv_ensemble_final.input.tsv \\
        --outdir . \\
        ${bam_arg} \\
        ${cr_arg} \\
        ${prob_arg} \\
        ${tqc_arg}
    # refined table becomes the canonical cnv_ensemble_final.tsv
    mv cnv_ensemble_final.refined.tsv cnv_ensemble_final.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
        samtools: \$(samtools --version 2>&1 | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch cnv_ensemble_final.tsv cnv_clinical_candidates.tsv cnv_indeterminate_orthogonal.tsv
    echo '"${task.process}": {python: stub}' > versions.yml
    """
}
