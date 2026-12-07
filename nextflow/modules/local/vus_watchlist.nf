process VUS_WATCHLIST {
    tag "$meta.id"
    label 'process_low'
    label 'conda_vep'
    publishDir "${params.outdir}/vus_watchlist", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*_vus_watchlist.tsv"),     emit: tsv
    tuple val(meta), path("*_vus_watchlist.vcf.gz"),  emit: vcf, optional: true
    tuple val(meta), path("*_vus_watchlist.xlsx"),     emit: excel, optional: true
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    #!/bin/bash
    set -euo pipefail

    # Get SYMBOL index from CSQ header dynamically
    SYM_IDX=\$(bcftools view -h ${vcf} 2>/dev/null | \\
        grep '##INFO=<ID=CSQ' | grep -oP 'Format: \\K[^"]+' | \\
        tr '|' '\\n' | grep -n '^SYMBOL\$' | cut -d: -f1)
    [ -z "\$SYM_IDX" ] && SYM_IDX=4

    # Header for summary TSV
    echo -e "CHROM\\tPOS\\tREF\\tALT\\tGENE\\tCLINVAR\\tHGVSc\\tHGVSp\\tDATE_EXTRACTED" > ${prefix}_vus_watchlist.tsv

    # Extract VUS in disease-associated genes as filtered VCF (preserving all annotations)
    {
        bcftools view -h ${vcf}
        bcftools view -H ${vcf} 2>/dev/null | \\
            grep -i "uncertain_significance" | \\
            grep -iE "OMIM_morbid|disease_causing" || true
    } | bgzip -c > ${prefix}_vus_watchlist.vcf.gz 2>/dev/null
    tabix -f -p vcf ${prefix}_vus_watchlist.vcf.gz 2>/dev/null || true

    # Generate summary TSV (backwards-compatible)
    bcftools view -H ${prefix}_vus_watchlist.vcf.gz 2>/dev/null | \\
        awk -F'\\t' -v date="\$(date +%Y-%m-%d)" -v sidx="\$SYM_IDX" '{
            gene="."
            clinvar="VUS"
            n = split(\$8, info, ";")
            for (i = 1; i <= n; i++) {
                if (info[i] ~ /^CSQ=/ || info[i] ~ /CSQ=/) {
                    sub(/.*CSQ=/, "", info[i])
                    split(info[i], transcripts, ",")
                    split(transcripts[1], fields, "|")
                    if (sidx in fields && fields[sidx] != "") {
                        gene = fields[sidx]
                    }
                }
            }
            print \$1"\\t"\$2"\\t"\$4"\\t"\$5"\\t"gene"\\t"clinvar"\\t.\\t.\\t"date
        }' >> ${prefix}_vus_watchlist.tsv 2>/dev/null || true

    VUS_COUNT=\$(tail -n +2 ${prefix}_vus_watchlist.tsv | wc -l || echo "0")
    echo "VUS Watchlist: \$VUS_COUNT VUS in disease-associated genes"

    # Generate comprehensive Excel from filtered VCF (all annotations preserved)
    if [ "\$VUS_COUNT" -gt 0 ]; then
        python3 ${params.vcf_to_excel_script} \\
            ${prefix}_vus_watchlist.vcf.gz \\
            ${prefix}_vus_watchlist.xlsx \\
            --mode ${params.excel_mode ?: 'comprehensive'}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "CHROM\\tPOS\\tREF\\tALT\\tGENE\\tCLINVAR\\tHGVSc\\tHGVSp\\tDATE_EXTRACTED" > ${prefix}_vus_watchlist.tsv
    touch ${prefix}_vus_watchlist.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
