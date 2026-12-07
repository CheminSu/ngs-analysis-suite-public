/*
 * SCRAMble: Mobile Element Insertion Detection (WES-optimized)
 *
 * Detects Alu, L1, SVA, HERV insertions from soft-clipped reads.
 * Reference: https://github.com/GeneDx/scramble
 *
 * Two-stage pipeline:
 *   1. cluster_identifier: Identify soft-clipped clusters from BAM
 *   2. SCRAMble.R: Classify clusters as ME insertions
 */
process SCRAMBLE {
    tag "$meta.id"
    label 'process_high'
    publishDir "${params.outdir}/me_insertion", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta

    output:
    tuple val(meta), path("*_scramble_MEIs.txt"), emit: meis
    tuple val(meta), path("*_scramble_clusters.txt"), emit: clusters
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def scramble_dir = params.scramble_dir ?: '/home/user/NGS/tools/scramble'
    """
    # Set LD_LIBRARY_PATH for htslib
    export LD_LIBRARY_PATH=/home/user/miniconda3/pkgs/htslib-1.22.1-h566b1c6_0/lib:\${LD_LIBRARY_PATH:-}

    # Stage 1: Identify soft-clipped clusters
    ${scramble_dir}/cluster_identifier/src/build/cluster_identifier \\
        ${bam} \\
        > ${prefix}_scramble_clusters.txt

    # Create BLAST DB in work dir (symlinked FASTA doesn't have .ndb/.nhr files)
    WORK_DIR=\$(pwd)
    cp -L ${fasta} \${WORK_DIR}/ref_blast.fa
    makeblastdb -in \${WORK_DIR}/ref_blast.fa -dbtype nucl -parse_seqids 2>/dev/null || true

    # Stage 2: Classify MEIs (use absolute paths)
    Rscript --vanilla ${scramble_dir}/cluster_analysis/bin/SCRAMble.R \\
        --out-name \${WORK_DIR}/${prefix}_scramble \\
        --cluster-file \${WORK_DIR}/${prefix}_scramble_clusters.txt \\
        --install-dir ${scramble_dir}/cluster_analysis/bin \\
        --mei-refs ${scramble_dir}/cluster_analysis/resources/MEI_consensus_seqs.fa \\
        --ref \${WORK_DIR}/ref_blast.fa \\
        --eval-meis \\
        --no-vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scramble: "1.0.2"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "chrom\tstart\tend\tMEI_type\tMEI_family" > ${prefix}_scramble_MEIs.txt
    touch ${prefix}_scramble_clusters.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scramble: stub
    END_VERSIONS
    """
}
