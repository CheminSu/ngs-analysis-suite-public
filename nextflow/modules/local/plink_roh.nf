/*
 * PLINK ROH: Runs of Homozygosity Detection
 *
 * Complements bcftools roh with PLINK --homozyg for:
 * - ROH statistics (count, total length, average length)
 * - FROH (inbreeding coefficient estimate)
 * - Individual ROH segment details
 * Important for AR disease gene candidate detection in consanguineous families
 */
process PLINK_ROH {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/roh/plink", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.hom"),          emit: hom
    tuple val(meta), path("*.hom.summary"),  emit: summary
    tuple val(meta), path("*_roh_stats.tsv"), emit: stats
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def min_snp = params.plink_roh_min_snp ?: 50
    def min_kb  = params.plink_roh_min_kb ?: 1000
    """
    export PATH="/home/user/miniconda3/envs/ngs_advanced2/bin:\$PATH"
    # Convert VCF to PLINK format (only autosomes)
    if command -v plink2 &>/dev/null; then
        plink2 \\
            --vcf ${vcf} \\
            --autosome \\
            --make-bed \\
            --out ${prefix}_plink \\
            --allow-extra-chr || true
    elif command -v plink &>/dev/null; then
        plink \\
            --vcf ${vcf} \\
            --autosome \\
            --make-bed \\
            --out ${prefix}_plink \\
            --allow-extra-chr || true
    fi

    # Run ROH detection (PLINK 1.9 only - plink2 does not support --homozyg)
    PLINK19=\$(which plink 2>/dev/null || echo "/home/user/miniconda3/envs/ngs_advanced2/bin/plink")
    if [ -f ${prefix}_plink.bed ]; then
        \$PLINK19 \\
            --bfile ${prefix}_plink \\
            --homozyg \\
            --homozyg-snp ${min_snp} \\
            --homozyg-kb ${min_kb} \\
            --homozyg-density 50 \\
            --homozyg-gap 1000 \\
            --homozyg-window-snp 50 \\
            --homozyg-window-het 1 \\
            --homozyg-window-missing 5 \\
            --allow-extra-chr \\
            --out ${prefix}_roh || true
    fi

    # Generate summary statistics using awk (avoids Python/Nextflow escaping issues)
    echo -e "Metric\\tValue" > ${prefix}_roh_stats.tsv
    if [ -f ${prefix}_roh.hom ] && [ -s ${prefix}_roh.hom ]; then
        awk 'NR>1 && NF>=8{n++; kb+=\$8; if(\$8>mx) mx=\$8} END{
            if(n>0) avg=kb/n; else avg=0;
            froh=kb/2800000;
            print "N_ROH\\t"n;
            printf "Total_ROH_Mb\\t%.1f\\n", kb/1000;
            printf "Max_ROH_Mb\\t%.1f\\n", mx/1000;
            printf "Avg_ROH_kb\\t%.0f\\n", avg;
            printf "FROH\\t%.4f\\n", froh;
            if(froh>0.0625) print "Interpretation\\tConsistent with first-cousin consanguinity";
            else if(froh>0.01) print "Interpretation\\tModerate ROH (possible distant consanguinity)";
            else print "Interpretation\\tLow ROH (no evidence of consanguinity)";
        }' ${prefix}_roh.hom >> ${prefix}_roh_stats.tsv
    else
        echo -e "N_ROH\\t0" >> ${prefix}_roh_stats.tsv
        echo -e "FROH\\t0" >> ${prefix}_roh_stats.tsv
        echo -e "Interpretation\\tNo ROH data (PLINK failed or no variants)" >> ${prefix}_roh_stats.tsv
    fi

    # Ensure output files exist
    touch ${prefix}_roh.hom ${prefix}_roh.hom.summary

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: \$(plink --version 2>&1 | head -1 || echo 'unknown')
        plink2: \$(plink2 --version 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_roh.hom ${prefix}_roh.hom.summary
    echo -e "Metric\\tValue\\nN_ROH\\t5\\nTotal_ROH_Mb\\t12.5\\nFROH\\t0.0045" > ${prefix}_roh_stats.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: stub
    END_VERSIONS
    """
}
