/*
 * PharmCAT: Pharmacogenomics Clinical Annotation Tool
 *
 * Predicts drug response from VCF genotypes
 * Reports CPIC/DPWG guidelines for PGx star alleles
 */
process PHARMCAT {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/pharmcat", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    path  fasta

    output:
    tuple val(meta), path("*.html"),             emit: report
    tuple val(meta), path("*_pharmcat.json"),    emit: json, optional: true
    tuple val(meta), path("*_pgx_summary.tsv"),  emit: summary
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    PHARMCAT_JAR="/home/user/NGS/tools/pharmcat/pharmcat.jar"
    JAVA17="/home/user/miniconda3/envs/exomiser/bin/java"

    # PharmCAT only understands the primary-assembly contigs — alt/random/decoy
    # contigs (e.g. chr1_KI270706v1_random) make its ChromosomePositionComparator
    # throw "not in the expected chromosomal position format". Restrict the input
    # to chr1-22,X,Y,M (all PGx loci live there anyway) before calling the jar.
    PGX_VCF="${prefix}_pgx_std.vcf.gz"
    STD_CHR="chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY,chrM"
    if [ ! -f "${vcf}.tbi" ] && [ ! -f "${vcf}.csi" ]; then
        tabix -p vcf "${vcf}" 2>/dev/null || bcftools index -t "${vcf}"
    fi
    bcftools view -r "\$STD_CHR" "${vcf}" -O z -o "\$PGX_VCF" 2>/dev/null || cp "${vcf}" "\$PGX_VCF"
    tabix -p vcf "\$PGX_VCF" 2>/dev/null || bcftools index -t "\$PGX_VCF"

    # NOTE: PharmCAT 3.x matcher does NOT accept -refFasta (it is a preprocessor
    # option) — passing it errors with "Unrecognized option" and produces no report.
    if [ -f "\$PHARMCAT_JAR" ]; then
        \$JAVA17 -jar \$PHARMCAT_JAR \\
            -vcf "\$PGX_VCF" \\
            -o . \\
            -bf ${prefix} 2>&1 | tee ${prefix}_pharmcat.log || true
    elif command -v pharmcat_pipeline &>/dev/null; then
        pharmcat_pipeline \\
            "\$PGX_VCF" \\
            -o . \\
            -bf ${prefix} 2>&1 | tee ${prefix}_pharmcat.log || true
    fi

    # Rename outputs
    if [ -f ${prefix}.report.html ]; then
        mv ${prefix}.report.html ${prefix}_pharmcat_report.html
    elif ls *.report.html 1>/dev/null 2>&1; then
        mv *.report.html ${prefix}_pharmcat_report.html
    else
        echo "<html><body><h1>PharmCAT: not installed or no results</h1></body></html>" > ${prefix}_pharmcat_report.html
    fi

    if [ -f ${prefix}.report.json ]; then
        mv ${prefix}.report.json ${prefix}_pharmcat.json
    fi

    # Create summary TSV from JSON — includes CPIC/DPWG drug recommendations
    # NOTE: Python script is written via heredoc (not python3 -c) so that \\n/\\t
    #       in the source are not pre-expanded by Groovy's GString interpreter.
    cat > _pgx_summary.py <<'PYEOF'
import json, os, sys
json_file = sys.argv[1]
out_tsv   = sys.argv[2]
summary = []
if os.path.exists(json_file):
    with open(json_file) as f:
        data = json.load(f)
    gene_dip = {}
    for gr in data.get('reportResults', {}).get('geneReports', []):
        g = gr.get('gene', '')
        diplotypes = gr.get('diplotypes', [{}])
        if diplotypes:
            dip = diplotypes[0]
            gene_dip[g] = (dip.get('printDisplay', ''), dip.get('phenotype', ''))
    gene_recs = {}
    for dr in data.get('reportResults', {}).get('drugReports', []) + data.get('drugReports', []):
        drug_name = dr.get('name') or dr.get('drug') or ''
        for guide in dr.get('guidelines', []) + dr.get('annotations', []):
            anns = guide.get('annotations') if isinstance(guide.get('annotations'), list) else []
            for ann in anns:
                gs = ann.get('genotypes') or ann.get('genes') or []
                if isinstance(gs, dict):
                    gs = list(gs.keys())
                for g in gs:
                    if isinstance(g, dict):
                        g = g.get('gene') or g.get('name') or ''
                    if not g or not drug_name:
                        continue
                    imp = ann.get('implications') or ann.get('implication') or ann.get('phenotype') or ''
                    if isinstance(imp, list):
                        imp = '; '.join(str(x) for x in imp if x)
                    entry = f'{drug_name}:{imp}' if imp else drug_name
                    gene_recs.setdefault(g, []).append(entry)
    for g, (dip, pheno) in gene_dip.items():
        seen = []
        for r in gene_recs.get(g, []):
            if r not in seen:
                seen.append(r)
        summary.append((g, dip, pheno, ' | '.join(seen[:10])))
with open(out_tsv, 'w') as out:
    out.write('Gene\tDiplotype\tPhenotype\tCPIC_Recommendation\n')
    for gene, dip, pheno, rec in summary:
        out.write(f'{gene}\t{dip}\t{pheno}\t{rec}\n')
PYEOF
    python3 _pgx_summary.py "${prefix}_pharmcat.json" "${prefix}_pgx_summary.tsv" \\
        || printf 'Gene\\tDiplotype\\tPhenotype\\tCPIC_Recommendation\\n' > ${prefix}_pgx_summary.tsv

    # Fallback: if no JSON was produced (HTML-only PharmCAT invocations), the
    # summary above is header-only — parse the HTML report's Genotype Summary via
    # the standalone helper (a Python heredoc here suffers Groovy double-escaping).
    if [ "\$(wc -l < ${prefix}_pgx_summary.tsv)" -le 1 ] && [ -f ${prefix}_pharmcat_report.html ]; then
        echo "[PHARMCAT] no JSON — extracting Genotype Summary from HTML report"
        python3 /home/user/NGS/scripts/pharmcat_html_summary.py \\
            ${prefix}_pharmcat_report.html ${prefix}_pgx_summary.tsv || true
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: \$(pharmcat_pipeline --version 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "<html><body>PharmCAT stub</body></html>" > ${prefix}_pharmcat_report.html
    echo -e "Gene\\tDiplotype\\tPhenotype" > ${prefix}_pgx_summary.tsv
    echo -e "CYP2D6\\t*1/*1\\tNormal Metabolizer" >> ${prefix}_pgx_summary.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: stub
    END_VERSIONS
    """
}
