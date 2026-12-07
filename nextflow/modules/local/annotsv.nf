process ANNOTSV {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'
    publishDir "${params.outdir}/sv/annotsv", mode: 'copy'

    input:
    tuple val(meta), path(vcf)
    val   source_tool

    output:
    tuple val(meta), path("*_annotsv.tsv"), emit: tsv
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix      = task.ext.prefix ?: "${meta.id}"
    def annotsv_bin = params.annotsv_bin
    """
    # Unset conda library path to avoid libtinfo.so.6 conflict with AnnotSV (Tcl)
    unset LD_LIBRARY_PATH

    INPUT_FILE="${vcf}"

    # Handle CNVkit .cns files: convert to BED for AnnotSV
    if [[ "${vcf}" == *.cns ]]; then
        echo "Converting CNVkit .cns to BED for AnnotSV..." >&2
        python3 -c "
import sys
with open('${vcf}') as f:
    header = f.readline().strip().split('\\t')
    ci = {h: i for i, h in enumerate(header)}
    bed = open('${prefix}_cnvkit_for_annotsv.bed', 'w')
    for line in f:
        p = line.strip().split('\\t')
        try:
            cn = int(float(p[ci.get('cn', 5)]))
            if cn == 2: continue
            chrom = p[ci.get('chromosome', 0)]
            start = p[ci.get('start', 1)]
            end = p[ci.get('end', 2)]
            svtype = 'DEL' if cn < 2 else 'DUP'
            bed.write(f'{chrom}\\t{start}\\t{end}\\t{svtype}\\n')
        except: continue
    bed.close()
"
        INPUT_FILE="${prefix}_cnvkit_for_annotsv.bed"
    fi

    # Handle gCNV / SV VCFs: pre-filter to remove ALT="." (reference) entries that crash AnnotSV
    if [[ "\${INPUT_FILE}" == *.vcf.gz ]] || [[ "\${INPUT_FILE}" == *.vcf ]]; then
        if zcat "\${INPUT_FILE}" 2>/dev/null | grep -v '^#' | head -1 | grep -q '\\.' 2>/dev/null; then
            echo "Pre-filtering VCF to remove reference-only entries..." >&2
            python3 -c "
import gzip, sys
inp = '\${INPUT_FILE}'
out = '${prefix}_filtered_for_annotsv.vcf'
opener = gzip.open if inp.endswith('.gz') else open
with opener(inp, 'rt') as fin, open(out, 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            fout.write(line)
        else:
            cols = line.split('\\t', 8)
            if len(cols) > 6:
                alt = cols[4]
                filt = cols[6].strip()
                # Skip reference-only AND filtered entries (LOW_QS, FEW_EXONS, etc.)
                if alt not in ('.', '<REF>', '') and filt in ('PASS', '.', ''):
                    fout.write(line)
"
            # Only use filtered file if it has data rows
            if grep -v '^#' ${prefix}_filtered_for_annotsv.vcf | head -1 | grep -q '.'; then
                INPUT_FILE="${prefix}_filtered_for_annotsv.vcf"
            fi
        fi
    fi

    # AnnotSV requires FORMAT column in VCF header. Merged/ensemble VCFs that
    # only carry INFO (no samples) fail with: "VCF header file badly formatted...
    # (FORMAT not present) Exit with error". Inject a dummy FORMAT/SAMPLE.
    if [[ "\${INPUT_FILE}" == *.vcf.gz ]] || [[ "\${INPUT_FILE}" == *.vcf ]]; then
        opener=cat
        if [[ "\${INPUT_FILE}" == *.gz ]]; then opener=zcat; fi
        chrom_line=\$(\${opener} "\${INPUT_FILE}" 2>/dev/null | grep -m1 '^#CHROM' || true)
        if [ -n "\$chrom_line" ] && ! echo "\$chrom_line" | grep -qP '\\tFORMAT'; then
            echo "VCF header lacks FORMAT column — injecting dummy FORMAT/SAMPLE for AnnotSV..." >&2
            patched=${prefix}_format_patched.vcf
            \${opener} "\${INPUT_FILE}" 2>/dev/null | python3 -c "
import sys
have_format_meta = False
for line in sys.stdin:
    if line.startswith('#CHROM') and '\\tFORMAT' not in line:
        if not have_format_meta:
            sys.stdout.write('##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\\n')
        sys.stdout.write(line.rstrip('\\n') + '\\tFORMAT\\tSAMPLE\\n')
    elif line.startswith('##FORMAT='):
        have_format_meta = True
        sys.stdout.write(line)
    elif line.startswith('#'):
        sys.stdout.write(line)
    else:
        sys.stdout.write(line.rstrip('\\n') + '\\tGT\\t0/1\\n')
" > "\$patched"
            INPUT_FILE="\$patched"
        fi
    fi

    # Run AnnotSV; allow failure (incomplete annotation DB should not crash pipeline)
    # AnnotSV writes output to a date-stamped subdirectory (YYYYMMDD_AnnotSV/)
    # so we need to find and move the actual output file after execution
    set +e
    ${annotsv_bin} \\
        -SVinputFile \${INPUT_FILE} \\
        -genomeBuild GRCh38 \\
        -outputFile ${prefix}_${source_tool}_annotsv.tsv \\
        -annotationsDir ${params.annotsv_data}
    ANNOTSV_EXIT=\$?
    set -e

    # AnnotSV outputs to a date-stamped subdir; recover the real output
    ANNOTSV_OUTDIR=\$(find . -maxdepth 1 -name "*_AnnotSV" -type d 2>/dev/null | head -1)
    if [ -n "\$ANNOTSV_OUTDIR" ] && [ -f "\${ANNOTSV_OUTDIR}/${prefix}_${source_tool}_annotsv.tsv" ]; then
        mv "\${ANNOTSV_OUTDIR}/${prefix}_${source_tool}_annotsv.tsv" .
        # Also recover unannotated file if present
        if [ -f "\${ANNOTSV_OUTDIR}/${prefix}_${source_tool}_annotsv.unannotated.tsv" ]; then
            mv "\${ANNOTSV_OUTDIR}/${prefix}_${source_tool}_annotsv.unannotated.tsv" .
        fi
    fi

    # If AnnotSV failed or produced no results, create header-only TSV
    if [ \$ANNOTSV_EXIT -ne 0 ] || [ ! -s ${prefix}_${source_tool}_annotsv.tsv ]; then
        echo "WARNING: AnnotSV exited with code \$ANNOTSV_EXIT for ${prefix}_${source_tool}. Creating fallback output." >&2
        echo -e "AnnotSV_ID\\tSV_chrom\\tSV_start\\tSV_end\\tSV_length\\tSV_type\\tAnnotation_mode\\tGene_name\\tClinGen_HI\\tClinGen_TS" \\
            > ${prefix}_${source_tool}_annotsv.tsv
    fi

    # Rename user# columns to meaningful names (VCF INFO/FORMAT field mapping)
    if [ -s ${prefix}_${source_tool}_annotsv.tsv ]; then
        sed -i '1s/\\tuser#1\\t/\\tSV_Type\\t/; 1s/\\tuser#2\\t/\\tN_Callers\\t/; 1s/\\tuser#3\\t/\\tCallers\\t/; 1s/\\tuser#4\\t/\\tCN\\t/; 1s/\\tuser#5\\t/\\tSV_Length_bp\\t/; 1s/\\tuser#6\\t/\\tQuality\\t/' \\
            ${prefix}_${source_tool}_annotsv.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: \$(${annotsv_bin} -help 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_stub_annotsv.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: stub
    END_VERSIONS
    """
}
