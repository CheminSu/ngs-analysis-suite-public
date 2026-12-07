process CLINICAL_SHEET {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_vep'
    publishDir "${params.outdir}/excel", mode: 'copy'

    input:
    tuple val(meta), path(dv_vcf), path(dv_tbi), path(gatk_vcf), path(gatk_tbi)
    path tommo_vcf
    path tommo_tbi

    output:
    tuple val(meta), path("*_Clinical_sheet.xlsx"), emit: excel
    path "versions.yml",                            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def script     = params.clinical_sheet_script
    def pad        = params.clinical_sheet_pad ?: 10
    // GATK VCF is optional: fall back to DV-only if not provided
    def gatk_arg   = gatk_vcf.name != 'NO_FILE_GATK' ? "--vcf GATK=${gatk_vcf}" : ""
    def tommo_arg  = tommo_vcf.name != 'NO_FILE_TOMMO' ? "--tommo-vcf ${tommo_vcf}" : ""
    // 遺伝子単位で OMIM/MOI を補完 (dbNSFP_gene: MIM_phenotype_id/MIM_disease/GenCC_MOI)
    // gene-annot(OMIM/MOI): clinical_gene_annot(dbNSFP+最新OMIMマージ)を優先、無ければ dbnsfp_gene。
    // VEP の dbNSFP_gene プラグインは params.dbnsfp_gene のまま(こちらは変更しない)。
    def _ga_src    = (params.containsKey('clinical_gene_annot') && params.clinical_gene_annot) ? params.clinical_gene_annot : (params.containsKey('dbnsfp_gene') ? params.dbnsfp_gene : '')
    def gene_arg   = _ga_src ? "--gene-annot ${_ga_src}" : ""
    """
    python3 ${script} \\
        --out ${prefix}_Clinical_sheet.xlsx \\
        --vcf DV=${dv_vcf} \\
        ${gatk_arg} \\
        ${tommo_arg} \\
        ${gene_arg} \\
        --pad ${pad}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clinical_sheet: "exon+/-${pad}bp, DV+GATK combine, ToMMo AF fill (pysam/openpyxl)"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_Clinical_sheet.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clinical_sheet: stub
    END_VERSIONS
    """
}
