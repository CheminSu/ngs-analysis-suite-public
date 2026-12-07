process EXCAVATOR2 {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_excavator2'
    publishDir "${params.outdir}/cnv/excavator2", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  target_bed

    output:
    tuple val(meta), path("*_excavator2.vcf.gz"),     emit: vcf,   optional: true
    tuple val(meta), path("*_excavator2.vcf.gz.tbi"), emit: vcf_tbi, optional: true
    tuple val(meta), path("*_excavator2_calls.tsv"),   emit: calls
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def exc2_path  = params.excavator2_path ?: '/home/user/NGS/tools/EXCAVATOR2'
    """
    # Excavator2 requires a target BED; skip for WGS without targets
    if [ "${target_bed.name}" = "NO_TARGET_BED" ]; then
        echo "Excavator2 requires target BED for WES analysis, skipping" >&2
        echo -e "chromosome\\tstart\\tend\\tcopy_number\\tprobability" > ${prefix}_excavator2_calls.tsv
    else
        mkdir -p exc2_work/{data,results,targets}

        # 1. SourceTarget.txt
        TARGET_NAME="exome_target"
        TARGET_DIR="\$(pwd)/exc2_work/targets/\${TARGET_NAME}"
        mkdir -p "\$TARGET_DIR"
        echo "\${TARGET_NAME} ${target_bed} \${TARGET_DIR}" > exc2_work/SourceTarget.txt

        # 2. EXCAVATORDataPrepare.pl
        perl ${exc2_path}/EXCAVATORDataPrepare.pl \\
            exc2_work/SourceTarget.txt \\
            ${fasta} \\
            --assembly hg38 \\
            --target "\${TARGET_NAME}" \\
            --window 50000 \\
            2>exc2_work/dataprepare.log || echo "DataPrepare warning (non-fatal)"

        # 3. ExperimentalFilePrepare.txt
        echo -e "${prefix} ${bam} T \${TARGET_NAME}" > exc2_work/ExperimentalFilePrepare.txt

        # 4. TargetPerla.pl
        perl ${exc2_path}/TargetPerla.pl \\
            exc2_work/data \\
            exc2_work/ExperimentalFilePrepare.txt \\
            ${fasta} \\
            ${task.cpus} \\
            2>exc2_work/targetperla.log || echo "TargetPerla warning (non-fatal)"

        # 5. ExperimentalFileAnalysis.txt
        echo -e "${prefix} exc2_work/data \${TARGET_NAME} T" > exc2_work/ExperimentalFileAnalysis.txt

        # 6. EXCAVATORDataAnalysis.pl
        perl ${exc2_path}/EXCAVATORDataAnalysis.pl \\
            exc2_work/ExperimentalFileAnalysis.txt \\
            --processors ${task.cpus} \\
            --target "\${TARGET_NAME}" \\
            --mode pooling \\
            --output exc2_work/results \\
            --assembly hg38 \\
            2>exc2_work/dataanalysis.log || echo "DataAnalysis warning (non-fatal)"

        # Find result file
        RESULT_FILE=""
        for p in exc2_work/results/${prefix}/${prefix}.cnv exc2_work/results/${prefix}/*.cnv exc2_work/results/*/${prefix}*.cnv exc2_work/results/*.cnv; do
            if [ -f "\$p" ]; then
                RESULT_FILE="\$p"
                break
            fi
        done

        if [ -n "\$RESULT_FILE" ] && [ -s "\$RESULT_FILE" ]; then
            # Copy calls
            cp "\$RESULT_FILE" ${prefix}_excavator2_calls.tsv

            # Convert to VCF
            python3 - <<'PYEOF'
import gzip, sys

calls_file = "${prefix}_excavator2_calls.tsv"
vcf_file = "${prefix}_excavator2.vcf.gz"

header = [
    '##fileformat=VCFv4.2',
    '##source=Excavator2',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End coordinate">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">',
    '##INFO=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    '##INFO=<ID=EXC2_PROB,Number=1,Type=Float,Description="Excavator2 probability">',
    '##ALT=<ID=DEL,Description="Deletion">',
    '##ALT=<ID=DUP,Description="Duplication">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t${prefix}'
]

with gzip.open(vcf_file, 'wt') as out:
    out.write('\\n'.join(header) + '\\n')
    try:
        with open(calls_file) as f:
            hdr = f.readline().strip().split('\\t')
            if len(hdr) < 3:
                sys.exit(0)
            idx = {h.lower(): i for i, h in enumerate(hdr)}
            vid = 0
            for line in f:
                cols = line.strip().split('\\t')
                if len(cols) < 3:
                    continue
                vid += 1
                chrom = cols[idx.get('chromosome', idx.get('chr', 0))]
                start = cols[idx.get('start', 1)]
                end = cols[idx.get('end', 2)]
                cn = int(float(cols[idx.get('copy_number', idx.get('cn', 3))])) if 'copy_number' in idx or 'cn' in idx else 2
                prob = cols[idx.get('probability', idx.get('prob', -1))] if ('probability' in idx or 'prob' in idx) else '.'

                svtype = 'DEL' if cn < 2 else ('DUP' if cn > 2 else 'CNV')
                alt = f'<{svtype}>'
                svlen = int(end) - int(start)
                qual = str(round(float(prob) * 100, 1)) if prob != '.' else '.'

                info = f"SVTYPE={svtype};END={end};SVLEN={svlen};CN={cn}"
                if prob != '.':
                    info += f";EXC2_PROB={prob}"
                out.write(f"{chrom}\\t{start}\\tExcavator2_{vid}\\tN\\t{alt}\\t{qual}\\tPASS\\t{info}\\tGT:CN\\t./0:{cn}\\n")
    except Exception as e:
        print(f"Warning: {e}", file=sys.stderr)

print("Excavator2 VCF conversion completed")
PYEOF

            tabix -p vcf ${prefix}_excavator2.vcf.gz || true
        else
            echo "Excavator2: no results found, writing empty output" >&2
            echo -e "chromosome\\tstart\\tend\\tcopy_number\\tprobability" > ${prefix}_excavator2_calls.tsv
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        excavator2: \$(perl ${exc2_path}/EXCAVATORDataAnalysis.pl --version 2>&1 | head -1 || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "chromosome\\tstart\\tend\\tcopy_number\\tprobability" > ${prefix}_excavator2_calls.tsv
    echo '##fileformat=VCFv4.2' | bgzip > ${prefix}_excavator2.vcf.gz
    tabix -p vcf ${prefix}_excavator2.vcf.gz || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        excavator2: stub
    END_VERSIONS
    """
}
