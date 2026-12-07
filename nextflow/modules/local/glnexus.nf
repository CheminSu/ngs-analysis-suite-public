process GLNEXUS {
    tag "$meta.id"
    label 'process_medium'
    label 'container_glnexus'
    publishDir "${params.outdir}/variant_calling/glnexus", mode: 'copy'

    input:
    tuple val(meta), path(gvcfs)

    output:
    tuple val(meta), path("*.vcf.gz"),     emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml",                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def gvcf_list = gvcfs.collect { it.toString() }.join(' ')
    def bcftools_bin = '/home/user/miniconda3/envs/wes/bin/bcftools'
    def bgzip_bin    = '/home/user/miniconda3/envs/wes/bin/bgzip'
    def tabix_bin    = '/home/user/miniconda3/envs/wes/bin/tabix'
    """
    # Clean up any leftover DB from previous runs
    rm -rf /tmp/GLnexus.DB

    # GLnexus does not support non-ASCII in sample names
    # Reheader gVCFs to use ASCII-safe sample names, then restore after joint calling
    SAFE_GVCFS=""
    declare -A SAMPLE_MAP
    IDX=0
    for gvcf in ${gvcf_list}; do
        ORIG_SAMPLE=\$(${bcftools_bin} query -l \$gvcf | head -1)
        SAFE_SAMPLE=\$(echo "\$ORIG_SAMPLE" | sed 's/[^a-zA-Z0-9._-]/_/g')
        SAFE_FNAME="sample_\${IDX}.g.vcf.gz"
        if [ "\$ORIG_SAMPLE" != "\$SAFE_SAMPLE" ]; then
            echo "\$SAFE_SAMPLE" > safe_header_\$\$.txt
            ${bcftools_bin} reheader --samples safe_header_\$\$.txt -o \${SAFE_FNAME} \$gvcf
            ${tabix_bin} -fp vcf \${SAFE_FNAME} 2>/dev/null || true
            SAFE_GVCFS="\${SAFE_GVCFS} \${SAFE_FNAME}"
            SAMPLE_MAP["\$SAFE_SAMPLE"]="\$ORIG_SAMPLE"
        else
            SAFE_GVCFS="\${SAFE_GVCFS} \$gvcf"
        fi
        IDX=\$((IDX + 1))
    done

    # GLnexus joint genotyping
    glnexus_cli \\
        --config DeepVariant_unfiltered \\
        --threads ${task.cpus} \\
        --dir /tmp/GLnexus.DB \\
        \${SAFE_GVCFS} \\
        > ${prefix}_dv_joint_safe.bcf

    # Restore original sample names in output
    NMAP=\$(echo "\${!SAMPLE_MAP[@]}" | wc -w)
    if [ "\$NMAP" -gt 0 ]; then
        ${bcftools_bin} query -l ${prefix}_dv_joint_safe.bcf | while read s; do
            orig="\${SAMPLE_MAP[\$s]:-\$s}"
            echo "\$orig"
        done > restore_samples.txt
        ${bcftools_bin} reheader --samples restore_samples.txt -o ${prefix}_dv_joint.bcf ${prefix}_dv_joint_safe.bcf
    else
        mv ${prefix}_dv_joint_safe.bcf ${prefix}_dv_joint.bcf
    fi

    # Convert BCF to VCF.gz
    ${bcftools_bin} view ${prefix}_dv_joint.bcf \\
        -Oz -o ${prefix}_dv_joint.vcf.gz --threads ${task.cpus}
    ${tabix_bin} -p vcf ${prefix}_dv_joint.vcf.gz

    # Clean up
    rm -f ${prefix}_dv_joint.bcf ${prefix}_dv_joint_safe.bcf sample_*.g.vcf.gz*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        glnexus: \$(glnexus_cli --version 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_dv_joint.vcf.gz ${prefix}_dv_joint.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        glnexus: stub
    END_VERSIONS
    """
}
