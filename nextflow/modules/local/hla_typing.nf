/*
 * HLA Typing: HLA-LA for MHC region HLA allele determination
 *
 * Determines HLA-A, -B, -C, -DRB1, -DQB1 types from WES/WGS BAM
 * Important for immune-related disease diagnosis
 */
process HLA_TYPING {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/hla", mode: 'copy'
    time '4h'

    input:
    tuple val(meta), path(bam), path(bai)
    path  hla_graph  // PRG_MHC_GRCh38_withIMGT directory

    output:
    tuple val(meta), path("*_hla_results.txt"),  emit: results
    tuple val(meta), path("*_hla_summary.tsv"),  emit: summary
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Bake the ABSOLUTE graph path into the script (not the staged input's
    // basename). Both the old and new graph locations share the basename
    // `PRG_MHC_GRCh38_withIMGT`, so using the staged input meant a config path
    // change did NOT change the task hash → `-resume` reused a stale (empty)
    // result. Using params.hla_graph_dir renders it into .command.sh, so any
    // path change invalidates the cache. The `hla_graph` input is still
    // declared so the auto-download marker can gate execution order.
    def graph_dir = params.hla_graph_dir ?: (hla_graph.name != 'NO_FILE' ? hla_graph : '/data/extradrive3/reference/HLA-LA/graphs/PRG_MHC_GRCh38_withIMGT')
    """
    mkdir -p hla_work

    export PATH="/home/user/miniconda3/envs/hla_env/bin:\$PATH"

    # Validate graph: must contain serializedGRAPH (created by prepareGraph).
    # Presence of only .txt reference files means graph was never downloaded/prepared.
    GRAPH_READY=0
    if [ -d "${graph_dir}" ] && [ -f "${graph_dir}/serializedGRAPH" ] && [ -s "${graph_dir}/serializedGRAPH" ]; then
        GRAPH_READY=1
    fi

    if [ \$GRAPH_READY -eq 1 ] && command -v HLA-LA.pl &>/dev/null; then
        # HLA-LA.pl resolves --graph as a NAME under its install graphs/ dir
        # (a symlink to graph_dir). Passing the full path breaks resolution and
        # yields no result → empty fallback. Use the basename.
        GRAPH_NAME=\$(basename ${graph_dir})
        # HLA-LA's bundled Picard 3.0 needs Java 17+, but hla_env ships Java 11
        # → SamToFastq fails with UnsupportedClassVersionError and HLA-LA aborts
        # with an empty result. Point --java_bin at a Java 17+ if hla_env's is old.
        JAVA_ARG=""
        if ! java -version 2>&1 | grep -qE 'version "(1[7-9]|2[0-9])'; then
            for cand in /home/user/miniconda3/envs/gatk_cnv/bin/java /home/user/miniconda3/envs/pharmcat_env/bin/java; do
                if [ -x "\$cand" ] && "\$cand" -version 2>&1 | grep -qE 'version "(1[7-9]|2[0-9])'; then
                    JAVA_ARG="--java_bin \$cand"; break
                fi
            done
        fi
        HLA-LA.pl \\
            --BAM ${bam} \\
            --graph \$GRAPH_NAME \\
            --sampleID ${prefix} \\
            --maxThreads ${task.cpus} \\
            \$JAVA_ARG \\
            --workingDir hla_work/ 2>&1 | tee ${prefix}_hla.log || true

        RESULT_FILE=hla_work/${prefix}/hla/R1_bestguess_G.txt
        if [ -f "\$RESULT_FILE" ]; then
            cp "\$RESULT_FILE" ${prefix}_hla_results.txt
            # Pivot two-rows-per-locus bestguess → one row per locus
            # (Locus, Allele1, Allele2, Confidence). Raw awk gave 2 mislabelled
            # rows per locus (26 for 13 loci).
            python3 /home/user/NGS/scripts/hla_summary_pivot.py \\
                "\$RESULT_FILE" ${prefix}_hla_summary.tsv \\
                || { echo -e "Locus\\tAllele1\\tAllele2\\tConfidence" > ${prefix}_hla_summary.tsv; \\
                     awk 'NR>1{print \$1"\\t"\$2"\\t"\$3"\\t"\$6}' "\$RESULT_FILE" >> ${prefix}_hla_summary.tsv; }
        fi
    else
        if [ \$GRAPH_READY -eq 0 ]; then
            echo "[HLA_TYPING] SKIPPED: graph not prepared at ${graph_dir}"
            echo "[HLA_TYPING]   Expected serializedGRAPH file (created by HLA-LA.pl --action prepareGraph)"
            echo "[HLA_TYPING]   Run the HLA_LA_DOWNLOAD_GRAPH process first, or set params.hla_graph_dir"
        else
            echo "[HLA_TYPING] SKIPPED: HLA-LA.pl not in PATH"
        fi
    fi

    # Ensure outputs exist
    if [ ! -f ${prefix}_hla_results.txt ]; then
        echo "HLA-LA: not installed or graph not available" > ${prefix}_hla_results.txt
    fi
    if [ ! -f ${prefix}_hla_summary.tsv ]; then
        echo -e "Locus\\tAllele1\\tAllele2\\tConfidence" > ${prefix}_hla_summary.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hla_la: \$(HLA-LA.pl --version 2>&1 | head -1 || echo 'not installed')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "Locus\\tAllele1\\tAllele2\\tConfidence" > ${prefix}_hla_summary.tsv
    echo -e "A\\tA*02:01\\tA*24:02\\t1.0" >> ${prefix}_hla_summary.tsv
    echo "stub" > ${prefix}_hla_results.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hla_la: stub
    END_VERSIONS
    """
}
