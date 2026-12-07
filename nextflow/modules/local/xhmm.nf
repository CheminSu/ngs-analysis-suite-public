/*
 * XHMM: eXome Hidden Markov Model - Read-Depth based CNV Detection
 *
 * RD系CNV caller (gCNV, ClinCNV, ExomeDepth と並列)
 * PoN (正常参照パネル) の depth matrix を使用して
 * PCA正規化 → HMM → CNV calling
 *
 * 入力: BAM + PoN depth matrix (or individual depth files)
 * 出力: VCF + TSV (detected CNVs)
 */
process XHMM {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_gatk_cnv'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/cnv/xhmm", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  target_interval_list
    path  pon_depth_matrix  // Combined read-depth matrix from PoN samples (or NO_FILE)
    path  panel_gene_bed    // Panel gene BED for restricting XHMM targets (or NO_FILE)

    output:
    tuple val(meta), path("*_xhmm.vcf.gz"),      emit: vcf, optional: true
    tuple val(meta), path("*_xhmm.vcf.gz.tbi"),   emit: vcf_tbi, optional: true
    tuple val(meta), path("*_xhmm_cnv.tsv"),       emit: cnv_tsv, optional: true
    tuple val(meta), path("*_xhmm_depth.txt"),     emit: depth, optional: true
    tuple val(meta), path("*_readcounts.tsv"),     emit: readcounts, optional: true
    path "versions.yml",                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def gatk3_jar = params.gatk3_jar ?: '/home/user/NGS/tools/GenomeAnalysisTK-3.8-1-0/GenomeAnalysisTK.jar'
    def xhmm_bin = params.xhmm_bin ?: '/home/user/miniconda3/envs/xhmm_env/bin/xhmm'
    def has_pon = !pon_depth_matrix.name.startsWith('NO_FILE')
    def count_method = params.xhmm_count_method ?: 'collectreadcounts'   // PoN 行列と同じ計数法 (nextflow.config 参照)
    """
    # ── Step 0: Restrict to panel genes if BED provided ──
    export PATH="/home/user/miniconda3/envs/xhmm_env/bin:/home/user/miniconda3/envs/gatk_cnv/bin:\$PATH"
    XHMM_INTERVALS="${target_interval_list}"
    if [ "${panel_gene_bed}" != "NO_FILE" ] && [ -f "${panel_gene_bed}" ]; then
        echo "XHMM: Filtering intervals to panel genes"
        # Convert interval_list to BED, intersect with panel, convert back
        grep -v "^@" ${target_interval_list} | awk 'OFS="\\t" {print \$1,\$2-1,\$3}' > _all_targets.bed
        bedtools intersect -a _all_targets.bed -b ${panel_gene_bed} -wa | sort -u > _panel_targets.bed
        N_PANEL=\$(wc -l < _panel_targets.bed)
        N_ALL=\$(wc -l < _all_targets.bed)
        echo "XHMM: \$N_PANEL panel targets (from \$N_ALL total)"
        if [ \$N_PANEL -gt 100 ]; then
            # Convert back to interval_list format
            grep "^@" ${target_interval_list} > _panel.interval_list
            awk 'OFS="\\t" {print \$1,\$2+1,\$3,"+","."}' _panel_targets.bed >> _panel.interval_list
            XHMM_INTERVALS="_panel.interval_list"
        else
            echo "XHMM: Too few panel targets (\$N_PANEL), using all targets"
        fi
    fi

    # ── Step 1: 検体深度 (PoN 行列と同じ計数法で数える — 2026-09-05) ──
    #   collectreadcounts: GATK4 CollectReadCounts (リード開始位置計数; Twist/SSV6/S001-100 行列と同一)
    #   multicov_q20    : bedtools multicov -q 20 (重複リード計数; BML PoN v2 行列と同一)
    #   計数法が違うと ≤50bp ターゲットが検体側だけ 0 になり (BML v2 で 36,223 件) 偽ドロップアウト/偽DEL になる
    echo "XHMM: count_method=${count_method}"
    if [ "${count_method}" = "multicov_q20" ]; then
        BEDTOOLS=\$(command -v bedtools || echo /home/user/miniconda3/bin/bedtools)
        grep -v "^@" \$XHMM_INTERVALS | awk 'OFS="\\t" {print \$1,\$2-1,\$3}' > _count_targets.bed
        \$BEDTOOLS multicov -q 20 -bams ${bam} -bed _count_targets.bed > ${prefix}_readcounts.tsv || rm -f ${prefix}_readcounts.tsv
        if [ ! -s ${prefix}_readcounts.tsv ]; then
            echo "XHMM: multicov failed, skipping"
            touch ${prefix}_xhmm_depth.txt
            cat <<-'END_VERSIONS' > versions.yml
            "${task.process}":
                xhmm: "skipped"
END_VERSIONS
            exit 0
        fi
        # multicov BED (0-based) → XHMM Target (chr:start1-end)
        echo -e "Target\\t${prefix}" > ${prefix}_xhmm_depth.txt
        awk -F'\\t' 'OFS="\\t" {print \$1":"(\$2+1)"-"\$3, \$4}' ${prefix}_readcounts.tsv >> ${prefix}_xhmm_depth.txt
    else
        gatk CollectReadCounts \\
            -I ${bam} \\
            -R ${fasta} \\
            -L \$XHMM_INTERVALS \\
            --interval-merging-rule OVERLAPPING_ONLY \\
            --format TSV \\
            -O ${prefix}_readcounts.tsv || true

        if [ ! -f ${prefix}_readcounts.tsv ]; then
            echo "XHMM: CollectReadCounts failed, skipping"
            touch ${prefix}_xhmm_depth.txt
            cat <<-'END_VERSIONS' > versions.yml
            "${task.process}":
                xhmm: "skipped"
END_VERSIONS
            exit 0
        fi

        # Convert GATK4 CollectReadCounts TSV to XHMM-compatible depth format
        # GATK4 TSV has @-header lines, then CONTIG START END COUNT
        # XHMM expects: Target(chr:start-end) as first column, then sample counts
        echo -e "Target\\t${prefix}" > ${prefix}_xhmm_depth.txt
        awk -F'\\t' '/^[^@#]/ && NF>=4 && \$1 !~ /^CONTIG/ {print \$1":"\$2"-"\$3"\\t"\$4}' \\
            ${prefix}_readcounts.tsv >> ${prefix}_xhmm_depth.txt
    fi

    # Create XHMM params file BEFORE any xhmm calls
    cat > xhmm_params.txt << 'PARAMS'
1e-8	6	70	-3	1	0	1	3	1
PARAMS

    if [ "${has_pon}" = "true" ]; then
        # ── Step 2: Combine with PoN matrix ──
        # Join sample depth into PoN matrix and TRANSPOSE to samples×targets format
        # XHMM expects rows=samples, columns=targets
        cat > _merge_transpose.py << 'PYEOF'
import sys, re
TAB = chr(9)
NL = chr(10)
sample_file, pon_file, out_file, sample_name = sys.argv[1:5]

def norm_root(name):
    # Leave-family-out: 記号除去+大文字化し、先頭の英字+数字ブロックを家系ルートとする
    x = re.sub(r'[._-]', '', name)
    m = re.match(r'^[A-Za-z]+[0-9]+', x)
    return (m.group(0) if m else x).upper()

def num_tail(name):
    x = re.sub(r'[._-]', '', name)
    m = re.search(r'([0-9]+)\$', x)
    return m.group(1) if m else ''

def same_individual(case, pon):
    # 2026-09-07: 数字だけの検体名 (099) は PoN 名の末尾数字ブロックと比較 (PoN に検体本人が別名で入っていた例がある)
    if norm_root(case) == norm_root(pon):
        return True
    cx, px = re.sub(r'[._-]', '', case), re.sub(r'[._-]', '', pon)
    return (cx.isdigit() and num_tail(pon) == cx) or (px.isdigit() and num_tail(case) == px)

case_root = norm_root(sample_name)
depth = {}
with open(sample_file) as f:
    next(f)
    for line in f:
        parts = line.strip().split(TAB)
        if len(parts) >= 2:
            depth[parts[0]] = parts[1]
targets = []
sample_names = []
sample_data = {}
with open(pon_file) as fin:
    header = fin.readline().strip().split(TAB)
    pon_all = header[1:]
    # 解析検体・同一家系のPoN列を除外（同名列による行列破損も防ぐ）
    excluded = [s for s in pon_all if same_individual(sample_name, s)]
    keep_idx = [i for i, s in enumerate(pon_all) if not same_individual(sample_name, s)]
    if excluded:
        print(f'PoN EXCLUSION (case/family match, root={case_root}): ' + ','.join(excluded))
    sample_names = [pon_all[i] for i in keep_idx]
    for s in sample_names:
        sample_data[s] = []
    sample_data[sample_name] = []
    for line in fin:
        parts = line.strip().split(TAB)
        target = parts[0]
        targets.append(target)
        vals = parts[1:]
        for i, s in zip(keep_idx, sample_names):
            sample_data[s].append(vals[i] if i < len(vals) else '0')
        sample_data[sample_name].append(depth.get(target, '0'))
all_samples = sample_names + [sample_name]
with open(out_file, 'w') as fout:
    fout.write(TAB.join(['Sample'] + targets) + NL)
    for s in all_samples:
        fout.write(TAB.join([s] + sample_data[s]) + NL)
print(f'Transposed: {len(all_samples)} samples x {len(targets)} targets')
PYEOF
        python3 _merge_transpose.py ${prefix}_xhmm_depth.txt ${pon_depth_matrix} combined_depth.txt ${prefix}
        echo "Combined depth: \$(wc -l < combined_depth.txt) rows, \$(head -1 combined_depth.txt | awk '{print NF}') columns"

        # ── Step 3: Filter targets (extreme GC, low mappability) ──
        ${xhmm_bin} --matrix -r combined_depth.txt \\
            --centerData --centerType target \\
            -o filtered_centered.txt \\
            --outputExcludedTargets filtered_excluded.txt \\
            --outputExcludedSamples filtered_excluded_samples.txt \\
            --maxSdTargetRD 30 \\
            --minTargetSize 10 --maxTargetSize 10000 \\
            --minMeanTargetRD 10 --maxMeanTargetRD 500 \\
            --minMeanSampleRD 25 --maxMeanSampleRD 200 || true

        # ── Step 4: PCA normalization ──
        if [ -f filtered_centered.txt ]; then
            ${xhmm_bin} --PCA -r filtered_centered.txt \\
                --PCAfiles pca_output || true

            if [ -f pca_output.PC.txt ]; then
                ${xhmm_bin} --normalize -r filtered_centered.txt \\
                    --PCAfiles pca_output \\
                    --normalizeOutput normalized.txt \\
                    --PCnormalizeMethod PVE_mean --PVE_mean_factor 0.7 || true

                # ── Step 5: Filter original depth matrix to match filtered targets ──
                # XHMM discover requires -R (orig depth) to have SAME targets as -r (z-scored)
                if [ -f normalized.txt ]; then
                    # Extract target names from filtered_centered.txt and filter combined_depth.txt
                    head -1 filtered_centered.txt | tr '\\t' '\\n' | tail -n+2 > _filtered_targets.txt
                    python3 - combined_depth.txt _filtered_targets.txt combined_depth_filtered.txt << 'PYFILTER'
import sys
depth_file, targets_file, out_file = sys.argv[1:4]
with open(targets_file) as f:
    keep = set(line.strip() for line in f if line.strip())
with open(depth_file) as fin, open(out_file, 'w') as fout:
    header = fin.readline().strip().split('\\t')
    keep_idx = [0] + [i for i, h in enumerate(header) if h in keep]
    fout.write('\\t'.join(header[i] for i in keep_idx) + '\\n')
    for line in fin:
        cols = line.strip().split('\\t')
        fout.write('\\t'.join(cols[i] for i in keep_idx if i < len(cols)) + '\\n')
print(f'Filtered: {len(header)-1} -> {len(keep_idx)-1} targets')
PYFILTER

                    ${xhmm_bin} --matrix -r normalized.txt \\
                        --centerData --centerType sample \\
                        --zScoreData -o zscored.txt || true

                    # ── Step 6: HMM CNV discovery ──
                    if [ -f zscored.txt ]; then
                        ${xhmm_bin} --discover -p xhmm_params.txt \\
                            -r zscored.txt \\
                            -R combined_depth_filtered.txt \\
                            -c ${prefix}_xhmm_cnv.tsv \\
                            -a ${prefix}_xhmm_aux.tsv \\
                            -s ${prefix}_xhmm || true

                        # ── Step 7: Genotype (VCF output) ──
                        if [ -f ${prefix}_xhmm_cnv.tsv ] && [ \$(wc -l < ${prefix}_xhmm_cnv.tsv) -gt 1 ]; then
                            ${xhmm_bin} --genotype -p xhmm_params.txt \\
                                -r zscored.txt \\
                                -R combined_depth_filtered.txt \\
                                -g ${prefix}_xhmm_cnv.tsv \\
                                -F ${fasta} \\
                                -v ${prefix}_xhmm.vcf || true

                            if [ -f ${prefix}_xhmm.vcf ]; then
                                bgzip ${prefix}_xhmm.vcf
                                tabix -p vcf ${prefix}_xhmm.vcf.gz
                            fi
                        fi
                    fi
                fi
            fi
        fi
    else
        echo "XHMM: No PoN provided, skipping (XHMM requires reference panel)"
    fi

    # params file already created at top

    # Ensure output files exist
    touch ${prefix}_xhmm_cnv.tsv

    cat <<-'END_VERSIONS' > versions.yml
    "${task.process}":
        xhmm: "1.0"
END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_xhmm_cnv.tsv ${prefix}_xhmm_depth.txt
    echo "" | gzip > ${prefix}_xhmm.vcf.gz
    touch ${prefix}_xhmm.vcf.gz.tbi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        xhmm: stub
    END_VERSIONS
    """
}
