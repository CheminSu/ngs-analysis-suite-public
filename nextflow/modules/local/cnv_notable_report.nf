/*
 * CNV Notable Calls HTML Report
 * Generates a trio-aware interactive report from CNVkit + GATK gCNV results
 * with UCSC Genome Browser links, parent GT, gene annotation, and ClassifyCNV integration.
 */

process CNV_NOTABLE_REPORT {
    tag "cnv_report"
    label 'process_low'
    publishDir "${params.outdir}/cnv", mode: 'copy'

    input:
    path cnvkit_calls       // collected .call.cns files (or NO_FILE)
    path gcnv_vcfs          // collected _gcnv_segments.vcf.gz files (or NO_FILE)
    path classifycnv_dir    // ClassifyCNV output directory (or NO_FILE)
    val  proband_id
    val  mother_id
    val  father_id
    val  proband_sex
    val  family_id

    output:
    path "cnv_notable_calls.html", emit: html
    path "versions.yml",           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def gtf = params.gencode_gtf ?: ''
    def gtf_arg = gtf ? "--gtf ${gtf}" : ''
    def cnvkit_arg = cnvkit_calls.name != 'NO_FILE' ? "--cnvkit-dir cnvkit_dir" : ''
    def gcnv_arg = gcnv_vcfs.name != 'NO_FILE' ? "--gcnv-dir gcnv_dir" : ''
    def ccnv_arg = classifycnv_dir.name != 'NO_FILE' ? "--classifycnv-dir classifycnv_out" : ''
    """
    # Stage input files into subdirectories for the script
    mkdir -p cnvkit_dir gcnv_dir classifycnv_out

    # Link CNVkit call.cns files
    for f in *.call.cns; do
        [ -f "\$f" ] && ln -sf "\$(readlink -f \$f)" cnvkit_dir/\$f
    done

    # Link gCNV VCF files
    for f in *_gcnv_segments.vcf.gz; do
        [ -f "\$f" ] && ln -sf "\$(readlink -f \$f)" gcnv_dir/\$f
    done

    # Link ClassifyCNV scoresheets
    if [ -d "${classifycnv_dir}" ] && [ "${classifycnv_dir}" != "NO_FILE" ]; then
        find ${classifycnv_dir} -name "Scoresheet.txt" -exec ln -sf {} classifycnv_out/ \\;
    fi

    python3 ${projectDir}/bin/cnv_notable_report.py \\
        --outdir . \\
        ${cnvkit_arg} \\
        ${gcnv_arg} \\
        ${ccnv_arg} \\
        ${gtf_arg} \\
        --proband ${proband_id} \\
        --mother ${mother_id} \\
        --father ${father_id} \\
        --proband-sex ${proband_sex} \\
        --family-id ${family_id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_notable_report: "1.0.0"
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo "<html><body>stub</body></html>" > cnv_notable_calls.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_notable_report: stub
    END_VERSIONS
    """
}
