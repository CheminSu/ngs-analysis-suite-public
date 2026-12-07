/*
 * ClassifyCNV - ACMG-based CNV classification
 * Implements the 2020 ACMG/ClinGen CNV interpretation guidelines.
 * Input: BED file with CNV calls (chr, start, end, type[DEL/DUP])
 * Output: Classification results with ACMG scores
 */
process CLASSIFYCNV {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv/classifycnv", mode: 'copy'

    input:
    tuple val(meta), path(cnv_bed)

    output:
    tuple val(meta), path("*_classifycnv", type: 'dir'),  emit: results
    tuple val(meta), path("*_classifycnv/Scoresheet.txt"), emit: scoresheet, optional: true
    path "versions.yml",                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def classifycnv_path = '/home/user/NGS/tools/ClassifyCNV'
    """
    # Check if input BED has any CNV calls (beyond header)
    CNV_COUNT=\$(grep -v "^#" ${cnv_bed} | grep -v "^chr\\b" | wc -l || echo "0")

    if [ "\$CNV_COUNT" -gt 0 ]; then
        python3 ${classifycnv_path}/ClassifyCNV.py \\
            --infile ${cnv_bed} \\
            --GenomeBuild hg38 \\
            --cores ${task.cpus} \\
            --outdir ${prefix}_classifycnv
    else
        mkdir -p ${prefix}_classifycnv
        echo "No CNV calls to classify" > ${prefix}_classifycnv/Scoresheet.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        classifycnv: \$(python3 ${classifycnv_path}/ClassifyCNV.py --help 2>&1 | grep -o 'v[0-9.]*' || echo '1.1.1')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}_classifycnv
    echo "No CNV calls to classify" > ${prefix}_classifycnv/Scoresheet.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        classifycnv: stub
    END_VERSIONS
    """
}
