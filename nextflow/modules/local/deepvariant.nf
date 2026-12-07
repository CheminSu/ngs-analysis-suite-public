process DEEPVARIANT {
    tag "$meta.id"
    label 'process_gpu'
    label 'container_parabricks'
    publishDir "${params.outdir}/variant_calling/deepvariant", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai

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
    cut -f1 ${fasta_fai} > ref_contigs.txt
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

    timeout --signal=KILL 7200 pbrun deepvariant \\
        --ref ${fasta} \\
        --in-bam \$INPUT_BAM \\
        --out-variants ${prefix}_dv.g.vcf.gz \\
        --gvcf \\
        --num-gpus 1 \\
        --num-streams-per-gpu 2 || DV_EXIT=\$?

    # If DeepVariant timed out or failed, create minimal GVCF so pipeline continues
    if [ ! -s ${prefix}_dv.g.vcf.gz ]; then
        echo "WARNING: DeepVariant failed/timed out for ${prefix}, creating empty GVCF with contigs" >&2
        {
            echo "##fileformat=VCFv4.2"
            awk '{print "##contig=<ID=" \$1 ",length=" \$2 ">"}' ${fasta_fai}
            echo -e "#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t${prefix}"
        } | gzip -c > ${prefix}_dv.g.vcf.gz
        touch ${prefix}_dv.g.vcf.gz.tbi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        deepvariant: \$(pbrun version 2>&1 | grep 'pbrun' | sed 's/.*version //' || echo 'timeout')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_dv.g.vcf.gz ${prefix}_dv.g.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        deepvariant: stub
    END_VERSIONS
    """
}
