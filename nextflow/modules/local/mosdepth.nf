process MOSDEPTH {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/qc/mosdepth", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  target_bed

    output:
    tuple val(meta), path("*.mosdepth.global.dist.txt"),   emit: global_dist
    tuple val(meta), path("*.mosdepth.region.dist.txt"),   emit: region_dist, optional: true
    tuple val(meta), path("*.mosdepth.summary.txt"),       emit: summary
    tuple val(meta), path("*.per-base.bed.gz"),            emit: per_base, optional: true
    tuple val(meta), path("*.regions.bed.gz"),             emit: regions, optional: true
    tuple val(meta), path("*_coverage_qc.tsv"),            emit: qc_stats
    path "versions.yml",                                   emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bed_arg = target_bed.name != 'NO_FILE' ? "--by ${target_bed}" : ""
    """
    mosdepth \\
        --threads ${task.cpus} \\
        --fast-mode \\
        --no-per-base \\
        ${bed_arg} \\
        --thresholds 1,10,15,20,30,50,100 \\
        ${prefix} \\
        ${bam}

    # QCサマリー生成
    python3 - <<'PYEOF'
import sys

summary_file = "${prefix}.mosdepth.summary.txt"
qc_file = "${prefix}_coverage_qc.tsv"
sample = "${prefix}"

total_bases = 0
covered_bases = 0
mean_cov = 0.0
regions = []

try:
    with open(summary_file) as f:
        header = f.readline()
        for line in f:
            cols = line.strip().split('\\t')
            if len(cols) >= 4:
                chrom = cols[0]
                length = int(cols[1])
                bases = int(cols[2])
                mean = float(cols[3])
                if chrom == 'total' or chrom == 'total_region':
                    total_bases = length
                    mean_cov = mean
                elif not chrom.startswith('chrM') and not chrom.startswith('chrUn'):
                    regions.append((chrom, mean))
except Exception as e:
    print(f"Warning: {e}", file=sys.stderr)

with open(qc_file, 'w') as out:
    out.write("sample\\tmean_coverage\\ttotal_bases\\tqc_status\\n")
    status = "PASS" if mean_cov >= 20 else ("WARN" if mean_cov >= 10 else "FAIL")
    out.write(f"{sample}\\t{mean_cov:.1f}\\t{total_bases}\\t{status}\\n")

print(f"{sample}: mean coverage = {mean_cov:.1f}x, status = {status}")
PYEOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/mosdepth //')
    END_VERSIONS
    """
}
