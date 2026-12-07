/*
 * PharmCAT VCF preparation: left-merge a reference PGx positions BED
 *
 * Exome captures often miss pharmacogenomic loci (e.g. CYP2D6, DPYD, TPMT)
 * because they fall outside the target BED or in low-mappability regions.
 * PharmCAT requires *all* PGx positions to be present in the input VCF, and
 * treats missing loci as "no-call" — yielding the empty pgx_summary.tsv we
 * observe on Twist exome data.
 *
 * This module:
 *   1. Takes the caller's af_filtered VCF
 *   2. Synthesizes reference (0/0) calls for any PGx positions not already
 *      present, using the reference FASTA to fill REF
 *   3. Emits a merged VCF ready for PharmCAT
 *
 * The PGx positions BED ships with PharmCAT:
 *   pharmcat_positions.vcf.bgz → bcftools view -H | awk '{print $1,$2-1,$2,$3,$4,$5}' > pharmcat_positions.bed
 *
 * If the BED is unavailable, the module passes the VCF through unchanged.
 */
process PHARMCAT_PREP_VCF {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/pharmcat/prep", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    path  fasta
    path  fasta_fai
    path  pgx_bed

    output:
    tuple val(meta), path("*_pgx_merged.vcf.gz"), path("*_pgx_merged.vcf.gz.tbi"), emit: vcf
    path "*_pgx_prep.log",                                                          emit: log
    path "versions.yml",                                                            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail
    export LC_ALL=C

    IN_VCF="${vcf}"
    OUT_VCF="${prefix}_pgx_merged.vcf.gz"
    LOG="${prefix}_pgx_prep.log"

    echo "[PHARMCAT_PREP_VCF] input VCF : \$IN_VCF" | tee \$LOG
    echo "[PHARMCAT_PREP_VCF] PGx BED   : ${pgx_bed}" | tee -a \$LOG
    echo "[PHARMCAT_PREP_VCF] reference : ${fasta}" | tee -a \$LOG

    # Ensure input is tabix-indexed
    if [ ! -f "\${IN_VCF}.tbi" ] && [ ! -f "\${IN_VCF}.csi" ]; then
        tabix -p vcf "\$IN_VCF" 2>/dev/null || bcftools index -t "\$IN_VCF"
    fi

    # Get sample name from input VCF
    SAMPLE=\$(bcftools view -h "\$IN_VCF" | grep -m1 '^#CHROM' | cut -f10)
    echo "[PHARMCAT_PREP_VCF] sample    : \$SAMPLE" | tee -a \$LOG

    if [ ! -s "${pgx_bed}" ]; then
        echo "[PHARMCAT_PREP_VCF] PGx BED missing or empty — passing VCF through unchanged" | tee -a \$LOG
        cp "\$IN_VCF" "\$OUT_VCF"
        tabix -p vcf "\$OUT_VCF" 2>/dev/null || bcftools index -t "\$OUT_VCF"
    else
        # Count PGx positions already covered by the variant VCF
        PRESENT=\$(bcftools view -R "${pgx_bed}" "\$IN_VCF" 2>/dev/null | grep -vc '^#' || echo 0)
        TOTAL=\$(wc -l < "${pgx_bed}" | awk '{print \$1}')
        MISSING=\$((TOTAL - PRESENT))
        echo "[PHARMCAT_PREP_VCF] PGx positions: \$PRESENT / \$TOTAL present, \$MISSING missing" | tee -a \$LOG

        if [ "\$MISSING" -eq 0 ]; then
            echo "[PHARMCAT_PREP_VCF] All PGx positions covered — no merge needed" | tee -a \$LOG
            cp "\$IN_VCF" "\$OUT_VCF"
            tabix -p vcf "\$OUT_VCF" 2>/dev/null || bcftools index -t "\$OUT_VCF"
        else
            # Build a reference-call VCF for the missing positions
            # Each row in pgx_bed: CHROM \\t START0 \\t END \\t [name] — use END as 1-based POS
            REF_VCF="pgx_ref_fill.vcf"
            {
                echo "##fileformat=VCFv4.2"
                echo "##INFO=<ID=PGX_REF_FILL,Number=0,Type=Flag,Description=\\"Synthetic reference call injected by PHARMCAT_PREP_VCF\\">"
                echo "##FORMAT=<ID=GT,Number=1,Type=String,Description=\\"Genotype\\">"
                bcftools view -h "\$IN_VCF" | grep '^##contig' || true
                echo -e "#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t\$SAMPLE"
            } > \$REF_VCF

            # For each PGx position, if not already in input VCF, emit a 0/0 line.
            # comm compares WHOLE LINES in the locale collation (LC_ALL=C → byte
            # order), so both inputs must use the SAME plain lexicographic sort.
            # A numeric `sort -k2,2n` (e.g. 1000000 < 999999 numerically but the
            # reverse byte-wise) breaks comm with "input is not in sorted order".
            bcftools query -f '%CHROM\\t%POS\\n' "\$IN_VCF" | LC_ALL=C sort > present_positions.txt

            awk -v OFS='\\t' '{
                chrom=\$1; pos=\$3;  # BED END == 1-based POS for SNV
                if (chrom !~ /^chr/) chrom="chr"chrom;
                print chrom, pos
            }' "${pgx_bed}" | LC_ALL=C sort -u > pgx_all_positions.txt

            comm -23 pgx_all_positions.txt present_positions.txt > pgx_missing_positions.txt
            N_MISSING=\$(wc -l < pgx_missing_positions.txt | awk '{print \$1}')
            echo "[PHARMCAT_PREP_VCF] synthesizing \$N_MISSING reference calls" | tee -a \$LOG

            # Fetch REF base for each missing position
            while IFS=\$'\\t' read -r chrom pos; do
                REF=\$(samtools faidx "${fasta}" "\${chrom}:\${pos}-\${pos}" 2>/dev/null | tail -n +2 | tr -d '\\n' | tr '[:lower:]' '[:upper:]')
                if [ -n "\$REF" ]; then
                    echo -e "\${chrom}\\t\${pos}\\t.\\t\${REF}\\t.\\t.\\tPASS\\tPGX_REF_FILL\\tGT\\t0/0"
                fi
            done < pgx_missing_positions.txt >> \$REF_VCF

            # Sort by coordinate before indexing. pgx_missing_positions.txt was
            # sorted LEXICOGRAPHICALLY (required by comm above), so positions
            # within a contig are NOT in numeric order (e.g. 201091993 precedes
            # 97078987). tabix requires numeric coordinate order, so re-sort the
            # synthesized VCF with bcftools sort (uses the ##contig header lines).
            bcftools sort -O z -o "\${REF_VCF}.gz" "\$REF_VCF"
            tabix -p vcf "\${REF_VCF}.gz"

            bcftools concat -a -D "\$IN_VCF" "\${REF_VCF}.gz" 2>/dev/null | \\
                bcftools sort -O z -o "\$OUT_VCF" 2>/dev/null || \\
                bcftools concat -a "\$IN_VCF" "\${REF_VCF}.gz" | \\
                bcftools sort -O z -o "\$OUT_VCF"
            tabix -p vcf "\$OUT_VCF"

            FINAL_COUNT=\$(bcftools view -R "${pgx_bed}" "\$OUT_VCF" 2>/dev/null | grep -vc '^#' || echo 0)
            echo "[PHARMCAT_PREP_VCF] final PGx coverage: \$FINAL_COUNT / \$TOTAL" | tee -a \$LOG
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | awk '{print \$2}' || echo 'unknown')
        samtools: \$(samtools --version 2>&1 | head -1 | awk '{print \$2}' || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "stub" > ${prefix}_pgx_prep.log
    touch ${prefix}_pgx_merged.vcf.gz ${prefix}_pgx_merged.vcf.gz.tbi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
        samtools: stub
    END_VERSIONS
    """
}
