process MOSAIC_MUTECT {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_gatk'
    publishDir "${params.outdir}/mosaic", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict

    output:
    tuple val(meta), path("*_mosaic.vcf.gz"),         emit: vcf
    tuple val(meta), path("*_mosaic.vcf.gz.tbi"),     emit: vcf_tbi, optional: true
    tuple val(meta), path("*_mosaic_candidates.vcf.gz"), emit: candidates, optional: true
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def target_bed = params.target_bed ?: ''
    def bed_arg = target_bed ? "-L ${target_bed}" : ''
    """
    # Mutect2 tumor-only mode (germline sample treated as tumor)
    gatk Mutect2 \\
        -R ${fasta} \\
        -I ${bam} \\
        ${bed_arg} \\
        --max-mnp-distance 0 \\
        -O ${prefix}_mosaic_raw.vcf.gz

    gatk FilterMutectCalls \\
        -R ${fasta} \\
        -V ${prefix}_mosaic_raw.vcf.gz \\
        -O ${prefix}_mosaic.vcf.gz

    tabix -p vcf ${prefix}_mosaic.vcf.gz || true

    # Extract mosaic candidates: PASS + AF 0.05-0.35 (somatic mosaic range)
    bcftools view -f PASS ${prefix}_mosaic.vcf.gz \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AF]\\n' \\
        | awk -F'\\t' '\$5 >= 0.05 && \$5 <= 0.35' > ${prefix}_mosaic_af_filtered.tsv || true

    if [ -s ${prefix}_mosaic_af_filtered.tsv ]; then
        # Create candidate VCF from filtered variants
        bcftools view -f PASS -i 'FORMAT/AF >= 0.05 && FORMAT/AF <= 0.35' \\
            ${prefix}_mosaic.vcf.gz \\
            -Oz -o ${prefix}_mosaic_candidates.vcf.gz || true
        tabix -p vcf ${prefix}_mosaic_candidates.vcf.gz || true
        echo "Mosaic candidates (AF 0.05-0.35): \$(wc -l < ${prefix}_mosaic_af_filtered.tsv)"
    else
        echo "No mosaic candidates found in AF 0.05-0.35 range"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_mosaic.vcf.gz
    touch ${prefix}_mosaic.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
    END_VERSIONS
    """
}
