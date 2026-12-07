process BCFTOOLS_ROH {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/snv/roh", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    path  fasta

    output:
    tuple val(meta), path("*_roh.txt"),       emit: roh
    tuple val(meta), path("*_roh_regions.bed"), emit: bed
    path "versions.yml",                      emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def af_tag = params.roh_af_tag ?: 'AF'
    """
    # ROH (Runs of Homozygosity) 検出
    bcftools roh \
        --AF-tag ${af_tag} \
        --threads ${task.cpus} \
        ${vcf} \
        > ${prefix}_roh.txt 2>/dev/null || true

    # ROH領域をBEDに変換 (RGタグ行のみ抽出)
    grep "^RG" ${prefix}_roh.txt | \
        awk -v OFS='\\t' '{print \$3, \$4, \$5, \$6, \$8}' \
        > ${prefix}_roh_regions.bed || true

    # サマリー統計
    ROH_COUNT=\$(grep -c "^RG" ${prefix}_roh.txt || echo 0)
    TOTAL_LEN=\$(awk '/^RG/{sum+=\$6}END{print sum+0}' ${prefix}_roh.txt)
    echo "Sample: ${prefix}" >> ${prefix}_roh.txt
    echo "ROH regions: \${ROH_COUNT}" >> ${prefix}_roh.txt
    echo "Total ROH length: \${TOTAL_LEN} bp" >> ${prefix}_roh.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """
}
