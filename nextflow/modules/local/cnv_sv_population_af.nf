/*
 * CNV/SV Population AF Annotation
 *
 * Output:
 *   cnv_ensemble_final.tsv          - CNV Ensemble tab (BED + gnomAD/ToMMo AF)
 *   {prefix}_annotsv_pop_af.tsv     - AnnotSV + gnomAD/ToMMo columns
 */
process CNV_SV_POPULATION_AF {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv/ensemble", mode: 'copy'

    input:
    tuple val(meta), path(annotsv_tsv)
    tuple val(meta2), path(ensemble_bed)
    path gnomad_sv_bed
    path gnomad_sv_tbi
    path tommo_jcnv_bed
    path tommo_jcnv_tbi
    path tommo_vcf
    path tommo_vcf_tbi
    path dgv_blacklist_bed
    path encode_blacklist_bed
    path classifycnv_scoresheet
    path gcnv_qc
    path jsv1_bed
    path jsv1_tbi
    path target_bed
    path cnvkit_cns
    path gcnv_denoised_cr
    path kjpn83_bed
    path kjpn83_tbi
    val  hpo_terms
    path hpo_genemap
    path snv_vcf

    output:
    tuple val(meta), path("cnv_ensemble_final.tsv"), emit: final_tsv
    tuple val(meta), path("*_annotsv_pop_af.tsv"),   emit: annotsv_tsv
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def gnomad_arg = gnomad_sv_bed.name.startsWith('NO_FILE') ? '' : "--gnomad-sv ${gnomad_sv_bed}"
    def tommo_arg  = tommo_jcnv_bed.name.startsWith('NO_FILE') ? '' : "--tommo-jcnv ${tommo_jcnv_bed}"
    def tommo_vcf_arg = tommo_vcf.name.startsWith('NO_FILE') ? '' : "--tommo-vcf ${tommo_vcf}"
    def dgv_arg    = dgv_blacklist_bed.name.startsWith('NO_FILE') ? '' : "--dgv-blacklist ${dgv_blacklist_bed}"
    def encode_arg = encode_blacklist_bed.name.startsWith('NO_FILE') ? '' : "--encode-blacklist ${encode_blacklist_bed}"
    def ccnv_arg   = classifycnv_scoresheet.name.startsWith('NO_FILE') ? '' : "--classifycnv-scoresheet ${classifycnv_scoresheet}"
    def gcnv_qc_arg = gcnv_qc.name.startsWith('NO_FILE') ? '' : "--gcnv-qc ${gcnv_qc}"
    def jsv1_arg   = jsv1_bed.name.startsWith('NO_FILE') ? '' : "--jsv1 ${jsv1_bed}"
    def target_arg = target_bed.name.startsWith('NO_FILE') ? '' : "--target-bed ${target_bed}"
    def cnvkit_arg = cnvkit_cns.name.startsWith('NO_FILE') ? '' : "--cnvkit-cns ${cnvkit_cns}"
    def denoised_arg = gcnv_denoised_cr.name.startsWith('NO_FILE') ? '' : "--gcnv-denoised-cr ${gcnv_denoised_cr}"
    def kjpn83_arg = kjpn83_bed.name.startsWith('NO_FILE') ? '' : "--kjpn83-sv ${kjpn83_bed}"
    // 余分なクオート/改行(CR/LF)を除去し、必ずシングルクオートで囲む（カンマ区切りHPOでもシェルが壊れない）
    def hpo_clean = hpo_terms ? hpo_terms.toString().replaceAll(/["\r\n]/, '').trim() : ''
    def hpo_arg = hpo_clean ? "--hpo '${hpo_clean}'" : ''
    def hpo_gm_arg = hpo_genemap.name.startsWith('NO_FILE') ? '' : "--hpo-genemap ${hpo_genemap}"
    def snv_arg = snv_vcf.name.startsWith('NO_FILE') ? '' : "--snv-vcf ${snv_vcf}"
    """
    python3 /home/user/NGS/scripts/cnv_sv_population_af.py \\
        --annotsv-tsv ${annotsv_tsv} \\
        --ensemble-bed ${ensemble_bed} \\
        ${gnomad_arg} \\
        ${tommo_arg} \\
        ${tommo_vcf_arg} \\
        ${dgv_arg} \\
        ${encode_arg} \\
        ${ccnv_arg} \\
        ${gcnv_qc_arg} \\
        ${jsv1_arg} \\
        ${target_arg} \\
        ${cnvkit_arg} \\
        ${denoised_arg} \\
        ${kjpn83_arg} \\
        ${hpo_arg} \\
        ${hpo_gm_arg} \\
        ${snv_arg} \\
        --prefix ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/bedtools v//')
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "chrom\\tstart\\tend\\ttype" > cnv_ensemble_final.tsv
    touch ${prefix}_cnv_ensemble_annotsv_pop_af.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: stub
    END_VERSIONS
    """
}
