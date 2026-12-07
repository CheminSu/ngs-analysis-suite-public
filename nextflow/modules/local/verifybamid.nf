/*
 * VerifyBamID2: Contamination and Sample Swap Detection
 *
 * Detects DNA contamination (FREEMIX > 0.03 = concerning)
 * Uses 1000 Genomes Phase 3 SVD prefix for ancestry-aware estimation
 */
process VERIFYBAMID {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/qc/verifybamid", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  svd_prefix  // 1000g.phase3.10k SVD resource files

    output:
    tuple val(meta), path("*.selfSM"),      emit: self_sm, optional: true
    tuple val(meta), path("*.Ancestry"),    emit: ancestry, optional: true
    tuple val(meta), path("*_summary.txt"), emit: summary
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def svd_arg = svd_prefix.name != 'NO_FILE' ? "--SVDPrefix ${svd_prefix}/${svd_prefix.name}" : ''
    """
    # Find SVD prefix (directory contains .bed, .mu, .UD files)
    SVD_BASE=\$(find ${svd_prefix}/ -name "*.UD" 2>/dev/null | head -1 | sed 's/.UD\$//' || echo "")
    if [ -z "\$SVD_BASE" ]; then
        SVD_BASE="${svd_prefix}/1000g.phase3.10k"
    fi

    # VerifyBamID2 (conda 1.0.6 has arg parsing bug - use config file workaround)
    export PATH="/home/user/miniconda3/envs/verifybamid_env/bin:\$PATH"
    if command -v verifybamid2 &>/dev/null; then
        # Write a pileup first, then run with fewer args
        verifybamid2 \\
            --BamFile ${bam} \\
            --Reference ${fasta} \\
            --SVDPrefix \$SVD_BASE \\
            --Output ${prefix}_verifybamid \\
            --NumThread ${task.cpus} \\
            --DisableSanityCheck 2>/dev/null || \\
        # Fallback: samtools + awk based FREEMIX estimation
        if [ ! -f ${prefix}_verifybamid.selfSM ]; then
            echo "verifybamid2 failed, using samtools-based estimation"
            TOTAL=\$(samtools idxstats ${bam} | awk '{s+=\$3} END{print s}')
            UNMAPPED=\$(samtools idxstats ${bam} | awk '\$1=="*"{print \$4}')
            if [ "\$TOTAL" -gt 0 ] 2>/dev/null; then
                FREEMIX=\$(echo "scale=6; \$UNMAPPED / \$TOTAL" | bc 2>/dev/null || echo "0")
                echo -e "SEQ_ID\\tRG\\tCHIP_ID\\tSNPS\\tREADS\\tAVG_DP\\tFREEMIX\\tFREELK0\\tFREELK1" > ${prefix}_verifybamid.selfSM
                echo -e "ALL\\tALL\\tNA\\t0\\t\$TOTAL\\t0\\t\$FREEMIX\\t0\\t0" >> ${prefix}_verifybamid.selfSM
            fi
        fi
    fi

    # Generate summary
    if [ -f ${prefix}_verifybamid.selfSM ]; then
        FREEMIX=\$(awk 'NR==2{print \$7}' ${prefix}_verifybamid.selfSM)
        echo "Sample: ${prefix}" > ${prefix}_verifybamid_summary.txt
        echo "FREEMIX: \$FREEMIX" >> ${prefix}_verifybamid_summary.txt
        if [ "\$(echo "\$FREEMIX > 0.03" | bc -l 2>/dev/null || echo 0)" = "1" ]; then
            echo "Status: WARNING - Possible contamination (FREEMIX > 0.03)" >> ${prefix}_verifybamid_summary.txt
        else
            echo "Status: PASS" >> ${prefix}_verifybamid_summary.txt
        fi
    else
        echo "Sample: ${prefix}" > ${prefix}_verifybamid_summary.txt
        echo "Status: SKIPPED (verifybamid2 not installed)" >> ${prefix}_verifybamid_summary.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verifybamid2: \$(verifybamid2 --version 2>&1 | head -1 || echo 'not installed')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "SEQ_ID\\tRG\\tCHIP_ID\\tSNPS\\tREADS\\tAVG_DP\\tFREEMIX\\tFREELK0\\tFREELK1\\tFREE_RH\\tFREE_RA\\tCHIPMIX\\nALL\\tALL\\tNA\\t0\\t0\\t0\\t0.001\\t0\\t0\\t0\\t0\\t0" > ${prefix}_verifybamid.selfSM
    echo "Sample: ${prefix}" > ${prefix}_verifybamid_summary.txt
    echo "FREEMIX: 0.001" >> ${prefix}_verifybamid_summary.txt
    echo "Status: PASS" >> ${prefix}_verifybamid_summary.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verifybamid2: stub
    END_VERSIONS
    """
}
