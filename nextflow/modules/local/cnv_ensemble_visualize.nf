/*
 * CNV Ensemble Visualization
 * CNV ensemble BEDからkaryotype, ideogram, log2ratio等の可視化を生成
 * + karyoploteR (R) によるGiemsa染色体図
 */
process CNV_ENSEMBLE_VISUALIZE {
    tag "cnv_vis"
    label 'process_low'
    publishDir "${params.outdir}/cnv/ensemble", mode: 'copy'

    input:
    path ensemble_bed

    output:
    path "cnv_chromosome_ideogram.png",  emit: ideogram_png, optional: true
    path "cnv_chromosome_ideogram.pdf",  emit: ideogram_pdf, optional: true
    path "cnv_log2ratio_genomewide.png", emit: log2_png,     optional: true
    path "cnv_log2ratio_genomewide.pdf", emit: log2_pdf,     optional: true
    path "cnv_hotspot_chromosomes.png",  emit: hotspot_png,  optional: true
    path "cnv_hotspot_chromosomes.pdf",  emit: hotspot_pdf,  optional: true
    path "cnv_karyotype.png",            emit: karyo_png,    optional: true
    path "cnv_karyotype.pdf",            emit: karyo_pdf,    optional: true
    path "cnv_karyotype_R.png",          emit: karyo_r,      optional: true
    path "cnv_plp_detail_R.png",         emit: plp_r,        optional: true
    path "cnv_cn_genomewide_R.png",      emit: cn_gw_r,      optional: true
    path "cnv_segment_profile.png",      emit: seg_png,      optional: true
    path "cnv_segment_profile.pdf",      emit: seg_pdf,      optional: true
    path "cnv_chromosome_view.xlsx",     emit: excel,        optional: true
    path "cytoBand_hg38.txt",            emit: cytoband,     optional: true
    path "cytoBand_hg38.txt.gz",         emit: cytoband_gz,  optional: true
    path "versions.yml",                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    /home/user/miniconda3/bin/python3 /home/user/NGS/scripts/cnv_ensemble_visualize.py \\
        --bed ${ensemble_bed} \\
        --outdir . \\
        --genome hg38

    # Compress cytoband for archival (skip if .gz already exists)
    if [ -f cytoBand_hg38.txt ] && [ ! -f cytoBand_hg38.txt.gz ]; then
        gzip -k cytoBand_hg38.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_ensemble_visualize: "1.0.0"
        python: \$(python3 --version 2>&1 | sed 's/Python //')
        matplotlib: \$(python3 -c "import matplotlib; print(matplotlib.__version__)" 2>/dev/null || echo 'N/A')
    END_VERSIONS
    """

    stub:
    """
    touch cnv_chromosome_ideogram.png cnv_karyotype.png cnv_segment_profile.png
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_ensemble_visualize: stub
    END_VERSIONS
    """
}
