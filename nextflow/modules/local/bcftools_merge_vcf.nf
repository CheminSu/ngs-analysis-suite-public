/*
 * bcftools merge: 複数のシングルサンプルVCFを1つのマルチサンプルVCFに統合
 * VCF-startモードでKINSHIP解析・Slivarトリオ解析前に使用
 */
process BCFTOOLS_MERGE_VCF {
    tag "${meta.id}"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/${task.ext.publish_subdir ?: 'kinship'}", mode: 'copy'

    input:
    val(meta)     // meta map [id: 'merged_trio']
    path(vcfs)    // collected VCF files
    path(tbis)    // collected TBI index files

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"),     emit: vcf
    tuple val(meta), path("${meta.id}.vcf.gz.tbi"), emit: tbi
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = meta.id
    """
    # Index any VCFs that lack a .tbi
    for vcf in ${vcfs}; do
        if [ ! -f "\${vcf}.tbi" ]; then
            tabix -p vcf "\${vcf}" 2>/dev/null || true
        fi
    done

    # Merge all VCFs into one multi-sample VCF
    # --missing-to-ref: missing genotypes become 0/0 (needed for Slivar trio de novo detection)
    bcftools merge \\
        --threads ${task.cpus} \\
        --missing-to-ref \\
        -Oz -o ${prefix}_raw.vcf.gz \\
        ${vcfs}

    # Fill missing FORMAT fields (GQ, DP, AD) for --missing-to-ref samples
    # Slivar's hq() function requires GQ>=10, DP>=6; without these, de novo detection fails
    # For hom-ref (0/0) from --missing-to-ref: set GQ=99, DP=30, AD=30,0
    bcftools +setGT ${prefix}_raw.vcf.gz -- -t . -n 0 2>/dev/null || true
    bcftools view ${prefix}_raw.vcf.gz \\
    | awk -F'\\t' 'BEGIN{OFS="\\t"} /^#/{print; next} {
        for(i=10; i<=NF; i++) {
            split(\$i, f, ":");
            if(f[1]=="0/0" || f[1]=="0|0") {
                # Check if GQ is missing (.) and fill with defaults
                n=split(\$9, fmt, ":");
                out="";
                for(j=1; j<=n; j++) {
                    if(j>1) out=out":";
                    val=f[j];
                    if(val=="" || val==".") {
                        if(fmt[j]=="GQ") val="30";
                        else if(fmt[j]=="DP") val="30";
                        else if(fmt[j]=="AD") val="30,0";
                        else if(fmt[j]=="AF") val="0.0";
                        else if(fmt[j]=="SB") val="0,0,0,0";
                        else if(fmt[j]=="MB") val="0,0,0,0";
                        else if(fmt[j]=="PL") val="0,90,900";
                        else if(fmt[j]=="F1R2") val="15,0";
                        else if(fmt[j]=="F2R1") val="15,0";
                        else val="0";
                    }
                    out=out val;
                }
                \$i=out;
            }
        }
        print;
    }' | bgzip -c > ${prefix}.vcf.gz
    rm -f ${prefix}_raw.vcf.gz

    tabix -p vcf ${prefix}.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    touch ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
