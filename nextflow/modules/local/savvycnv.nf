/*
 * SavvyCNV — genome-wide CNV calling from OFF-TARGET reads (Laver et al. 2022).
 *
 * Role in the 2026 standard WES-CNV stack (complements, does NOT replace, the
 * exon-resolution callers):
 *   GATK-gCNV (primary, on-target) + ExomeDepth (independent 2nd, on-target)
 *   + SavvyCNV (off-target → large CNV / chromosome-arm / aneuploidy).
 *
 * SavvyCNV bins off-target reads genome-wide, SVD-corrects against a panel of
 * samples processed identically, then HMM-segments. It is strong for CNVs
 * >~1 Mb (the paper: ~20% of WES reads are off-target) and for aneuploidy, but
 * is NOT for precise exon boundaries or small intragenic CNVs.
 *
 * REQUIREMENT (why this is gated): SavvyCNV needs the CoverageBinner output for
 * a COHORT of samples (same capture kit + SOP), not just the proband — the SVD
 * noise model is built across the panel. Provide cohort BinCounts via
 *   params.savvycnv_cohort_bincounts_dir
 * (a directory of *.coverageBinner files from the reference panel). Without it
 * the process is skipped. See cnv/STANDARD_CONFIG_2026.md.
 */
process SAVVYCNV {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/cnv/savvycnv", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  cohort_bincounts_dir   // dir of reference-panel *.coverageBinner files
    val   bin_size               // e.g. 200000 (200 kb) for large-CNV/aneuploidy

    output:
    tuple val(meta), path("${meta.id}.savvycnv.cnvs.tsv"), emit: cnvs, optional: true
    tuple val(meta), path("${meta.id}.savvycnv.*"),        emit: all,  optional: true
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def jar = params.containsKey('savvycnv_jar') ? params.savvycnv_jar : 'SavvyCNV'
    def bs  = bin_size ?: 200000
    """
    set -euo pipefail

    # 1) bin the proband's off-target coverage
    java -cp ${jar} CoverageBinner ${bam} > ${meta.id}.coverageBinner

    if [ ! -d "${cohort_bincounts_dir}" ] || [ -z "\$(ls -A ${cohort_bincounts_dir}/*.coverageBinner 2>/dev/null)" ]; then
        echo "WARN: no cohort coverageBinner panel provided — SavvyCNV needs a same-kit panel for SVD denoising. Skipping segmentation." >&2
    else
        # 2) SVD-denoise + HMM-segment proband against the panel
        java -cp ${jar} SavvyCNV -d ${bs} \\
            ${cohort_bincounts_dir}/*.coverageBinner ${meta.id}.coverageBinner \\
            > ${meta.id}.savvycnv.cnvs.tsv 2> ${meta.id}.savvycnv.log || true
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        savvycnv: \$(java -cp ${jar} SavvyCNV --help 2>&1 | head -1 || echo 'SavvyCNV')
        java: \$(java -version 2>&1 | head -1 | sed 's/.*version //;s/"//g')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.savvycnv.cnvs.tsv
    echo '"${task.process}": {savvycnv: stub}' > versions.yml
    """
}
