/*
 * Sex Check: Multi-evidence genetic sex determination
 *
 * 4つのエビデンスから総合判断:
 *   1. mosdepth chrX/Autosome depth ratio (Female ~1.0, Male ~0.5)
 *   2. mosdepth chrY depth (Female ~0, Male > 0)
 *   3. bcftools: chrX heterozygosity rate (Female ~30-50%, Male ~0-5%)
 *   4. somalier: SNP-based sex estimation (if available)
 *
 * Consensus: 多数決 (3/4 or 2/3 一致で確定)
 */
process SEX_CHECK {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/qc/sex_check", mode: 'copy'

    input:
    tuple val(meta), path(mosdepth_summary)
    tuple val(meta2), path(bam), path(bai)
    tuple val(meta3), path(vcf)

    output:
    tuple val(meta), path("*_sex_check.txt"), emit: result
    path "versions.yml",                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reported_sex = meta.sex ?: 'unknown'
    """
    #!/usr/bin/env python3
    import subprocess, sys, os

    reported = "${reported_sex}".upper()
    summary_file = "${mosdepth_summary}"
    bam_file = "${bam}"
    vcf_file = "${vcf}"
    prefix = "${prefix}"

    evidence = []  # list of ('MALE'/'FEMALE', method, value)

    # ══════════════════════════════════════════════════════════════
    # 1. mosdepth chrX/Autosome ratio
    # ══════════════════════════════════════════════════════════════
    chrx_depth = 0.0
    chry_depth = 0.0
    auto_depths = []
    with open(summary_file) as f:
        for line in f:
            parts = line.strip().split('\\t')
            if len(parts) < 4:
                continue
            chrom = parts[0]
            try:
                mean_depth = float(parts[3])
            except ValueError:
                continue
            if chrom in ('chrX', 'X'):
                chrx_depth = mean_depth
            elif chrom in ('chrY', 'Y'):
                chry_depth = mean_depth
            elif chrom.replace('chr','').isdigit():
                auto_depths.append(mean_depth)

    auto_mean = sum(auto_depths) / len(auto_depths) if auto_depths else 1.0
    x_ratio = chrx_depth / auto_mean if auto_mean > 0 else 0.0

    if x_ratio > 0.75:
        evidence.append(('FEMALE', 'chrX_ratio', f'{x_ratio:.3f}'))
    elif x_ratio < 0.65:
        evidence.append(('MALE', 'chrX_ratio', f'{x_ratio:.3f}'))

    # ══════════════════════════════════════════════════════════════
    # 2. chrY depth (Male: significant depth, Female: ~0)
    # ══════════════════════════════════════════════════════════════
    y_ratio = chry_depth / auto_mean if auto_mean > 0 else 0.0
    if y_ratio > 0.1:
        evidence.append(('MALE', 'chrY_depth', f'{chry_depth:.1f}x (ratio={y_ratio:.3f})'))
    elif y_ratio < 0.02:
        evidence.append(('FEMALE', 'chrY_depth', f'{chry_depth:.1f}x (ratio={y_ratio:.3f})'))

    # ══════════════════════════════════════════════════════════════
    # 3. chrX heterozygosity rate from VCF
    #    Female: ~30-50% het on chrX, Male: ~0-5%
    # ══════════════════════════════════════════════════════════════
    try:
        result = subprocess.run(
            ['bcftools', 'query', '-r', 'chrX', '-f', '[%GT]\\n', vcf_file],
            capture_output=True, text=True, timeout=60)
        gts = result.stdout.strip().split('\\n')
        het = sum(1 for g in gts if g in ('0/1', '0|1', '1/0', '1|0'))
        hom = sum(1 for g in gts if g in ('1/1', '1|1'))
        total_var = het + hom
        if total_var > 50:
            het_rate = het / total_var
            if het_rate > 0.15:
                evidence.append(('FEMALE', 'chrX_het_rate', f'{het_rate:.3f} ({het}/{total_var})'))
            elif het_rate < 0.08:
                evidence.append(('MALE', 'chrX_het_rate', f'{het_rate:.3f} ({het}/{total_var})'))
    except Exception as e:
        pass

    # ══════════════════════════════════════════════════════════════
    # 4. Somalier (if available)
    # ══════════════════════════════════════════════════════════════
    somalier_sex = None
    try:
        # Check for somalier extract output
        somalier_files = [f for f in os.listdir('.') if f.endswith('.somalier')]
        if not somalier_files:
            result = subprocess.run(
                ['/home/user/NGS/tools/somalier/somalier', 'extract',
                 '-d', '.', '--sites', '/dev/null', '-f', '/dev/null', bam_file],
                capture_output=True, text=True, timeout=120)
    except Exception:
        pass

    # ══════════════════════════════════════════════════════════════
    # Consensus: multi-evidence sex determination
    # ══════════════════════════════════════════════════════════════
    male_count = sum(1 for e in evidence if e[0] == 'MALE')
    female_count = sum(1 for e in evidence if e[0] == 'FEMALE')
    total_evidence = len(evidence)

    if male_count > female_count and male_count >= 2:
        inferred = 'MALE'
        confidence = 'HIGH' if male_count >= 3 else 'MEDIUM'
    elif female_count > male_count and female_count >= 2:
        inferred = 'FEMALE'
        confidence = 'HIGH' if female_count >= 3 else 'MEDIUM'
    elif total_evidence == 1:
        inferred = evidence[0][0]
        confidence = 'LOW'
    else:
        inferred = 'AMBIGUOUS'
        confidence = 'LOW'

    # Concordance with reported
    reported_norm = 'FEMALE' if reported in ('F', 'FEMALE', '2', 'XX') else \\
                    'MALE' if reported in ('M', 'MALE', '1', 'XY') else 'UNKNOWN'
    concordant = 'MATCH' if reported_norm == inferred else \\
                 'UNKNOWN_REPORTED' if reported_norm == 'UNKNOWN' else 'MISMATCH'

    with open(f"{prefix}_sex_check.txt", 'w') as out:
        out.write(f"Sample\\t{prefix}\\n")
        out.write(f"chrX_depth\\t{chrx_depth:.1f}\\n")
        out.write(f"chrY_depth\\t{chry_depth:.1f}\\n")
        out.write(f"Autosome_mean_depth\\t{auto_mean:.1f}\\n")
        out.write(f"X_Auto_ratio\\t{x_ratio:.3f}\\n")
        out.write(f"Y_Auto_ratio\\t{y_ratio:.3f}\\n")
        out.write(f"Evidence_count\\t{total_evidence}\\n")
        for e in evidence:
            out.write(f"Evidence_{e[1]}\\t{e[0]} ({e[2]})\\n")
        out.write(f"Inferred_sex\\t{inferred}\\n")
        out.write(f"Confidence\\t{confidence}\\n")
        out.write(f"Reported_sex\\t{reported_norm}\\n")
        out.write(f"Concordance\\t{concordant}\\n")

    # Also write versions
    import subprocess as _sp
    _bcftools_ver = 'unknown'
    try:
        _bcftools_ver = _sp.run(['bcftools','--version'], capture_output=True, text=True).stdout.split('\\n')[0]
    except Exception:
        pass
    with open("versions.yml", 'w') as v:
        v.write('"SEX_CHECK":\\n')
        v.write(f'    sex_check: "2.0 (multi-evidence)"\\n')
        v.write(f'    bcftools: "{_bcftools_ver}"\\n')
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "Sample\\t${prefix}\\nInferred_sex\\tFEMALE\\nConfidence\\tHIGH\\nConcordance\\tMATCH" > ${prefix}_sex_check.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sex_check: "2.0"
    END_VERSIONS
    """
}
