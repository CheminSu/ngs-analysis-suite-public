process PARABRICKS_HAPLOTYPECALLER {
    tag "$meta.id"
    label 'process_gpu'
    label 'container_parabricks'
    publishDir "${params.outdir}/variant_calling/gatk", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  known_sites
    path  known_sites_idx

    output:
    tuple val(meta), path("*.g.vcf.gz"),     emit: gvcf
    tuple val(meta), path("*.g.vcf.gz.tbi"), emit: gvcf_tbi
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Remove non-reference contigs from BAM header to avoid Parabricks errors
    samtools view -H ${bam} | grep "^@SQ" | awk '{print \$2}' | sed 's/SN://' > bam_contigs.txt
    cut -f1 ${fasta}.fai > ref_contigs.txt
    comm -12 <(sort bam_contigs.txt) <(sort ref_contigs.txt) > valid_contigs.txt

    if [ \$(wc -l < bam_contigs.txt) -ne \$(wc -l < valid_contigs.txt) ]; then
        echo "INFO: Removing non-reference contigs from BAM header" >&2
        samtools view -h ${bam} | awk -v f=valid_contigs.txt '
            BEGIN { while((getline c < f) > 0) ok[c]=1 }
            /^@SQ/ { split(\$2,a,":"); if(!(a[2] in ok)) next }
            { print }
        ' | samtools view -b -o clean.bam
        samtools index clean.bam
        INPUT_BAM=clean.bam
    else
        INPUT_BAM=${bam}
    fi

    # Wait for GPU memory to be available (in case DeepVariant just finished)
    sleep 5

    pbrun haplotypecaller \\
        --ref ${fasta} \\
        --in-bam \$INPUT_BAM \\
        --out-variants ${prefix}_gatk.g.vcf.gz \\
        --gvcf \\
        --num-gpus 1

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        parabricks: \$(pbrun version 2>&1 | grep -oP '\\d+\\.\\d+\\.\\d+' | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_gatk.g.vcf.gz ${prefix}_gatk.g.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        parabricks: stub
    END_VERSIONS
    """
}
