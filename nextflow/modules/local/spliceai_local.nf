/*
 * SpliceAI Local: Re-score variants using local SpliceAI model
 *
 * Runs SpliceAI locally (CPU) on panel-filtered variants.
 * Provides more accurate scores than pre-computed lookup tables,
 * especially for novel variants not in Illumina's database.
 *
 * Input: VCF (panel-filtered or AF-filtered)
 * Output: VCF with SpliceAI annotations
 */
process SPLICEAI_LOCAL {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/spliceai_local", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    path fasta
    path gene_panel_tsv  // optional: panel gene list for filtering

    output:
    tuple val(meta), path("*_spliceai_local.vcf"), emit: vcf
    tuple val(meta), path("*_spliceai_local_summary.tsv"), emit: summary
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def annotation = params.spliceai_annotation ?: 'grch38'
    def distance = params.spliceai_distance ?: '500'
    """
    # Filter VCF by panel genes if provided
    if [ -s "${gene_panel_tsv}" ] && [ "${gene_panel_tsv}" != "NO_FILE_PANEL" ]; then
        echo "Filtering VCF by panel genes..."
        cut -f1 ${gene_panel_tsv} | tail -n +2 | sort -u > panel_genes.txt
        GENE_COUNT=\$(wc -l < panel_genes.txt)
        echo "Panel genes: \$GENE_COUNT"

        # Extract panel gene variants using bcftools + VEP SYMBOL
        bcftools view -H ${vcf} | grep -wFf panel_genes.txt > panel_variants.tmp || true
        bcftools view -h ${vcf} > ${prefix}_panel.vcf
        cat panel_variants.tmp >> ${prefix}_panel.vcf || true
        rm -f panel_variants.tmp
        INPUT_VCF=${prefix}_panel.vcf
    else
        INPUT_VCF=${vcf}
    fi

    VARIANT_COUNT=\$(grep -cv '^#' \$INPUT_VCF || echo "0")
    echo "Variants for SpliceAI: \$VARIANT_COUNT"

    if [ "\$VARIANT_COUNT" -gt 0 ] && [ "\$VARIANT_COUNT" -lt 10000 ]; then
        # Run SpliceAI locally
        spliceai -I \$INPUT_VCF \\
                 -O ${prefix}_spliceai_local.vcf \\
                 -R ${fasta} \\
                 -A ${annotation} \\
                 -D ${distance}

        # Generate summary TSV
        echo -e "CHROM\\tPOS\\tREF\\tALT\\tSpliceAI_DS_AG\\tSpliceAI_DS_AL\\tSpliceAI_DS_DG\\tSpliceAI_DS_DL\\tSpliceAI_MAX\\tGENE" > ${prefix}_spliceai_local_summary.tsv
        grep -v '^#' ${prefix}_spliceai_local.vcf | awk -F'\\t' '{
            split(\$8, info, ";")
            for (i in info) {
                if (info[i] ~ /^SpliceAI=/) {
                    split(info[i], sa, "=")
                    split(sa[2], fields, "|")
                    gene = fields[2]
                    ag = fields[3]; al = fields[4]; dg = fields[5]; dl = fields[6]
                    max = ag; if (al > max) max = al; if (dg > max) max = dg; if (dl > max) max = dl
                    print \$1"\\t"\$2"\\t"\$4"\\t"\$5"\\t"ag"\\t"al"\\t"dg"\\t"dl"\\t"max"\\t"gene
                }
            }
        }' >> ${prefix}_spliceai_local_summary.tsv
        echo "SpliceAI local scoring complete"
    else
        echo "Skipping SpliceAI: \$VARIANT_COUNT variants (too many or none)"
        touch ${prefix}_spliceai_local.vcf
        echo -e "CHROM\\tPOS\\tREF\\tALT\\tSpliceAI_MAX\\tGENE" > ${prefix}_spliceai_local_summary.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spliceai: \$(spliceai --help 2>&1 | grep Version | sed 's/Version: //' || echo "1.3.1")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_spliceai_local.vcf
    echo -e "CHROM\\tPOS\\tREF\\tALT\\tSpliceAI_MAX\\tGENE" > ${prefix}_spliceai_local_summary.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spliceai: stub
    END_VERSIONS
    """
}
