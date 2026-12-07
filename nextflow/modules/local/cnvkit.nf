/*
 * CNVkit: QC・可視化・補助的CNV検出
 *
 * 役割: 主にQCとgenome-wide scatter/ideogram図の生成。
 * 偽陽性対策: CBS → segmetrics --ci → call --filter ci (公式推奨)
 * WESでの注意: gene labelが多すぎるので .cns segments のみで diagram -s を描く。
 * PoN: 同じcapture panel/library prepの正常サンプルで作った pooled reference を使用。
 *       --drop-low-coverage は germline では使わない (deep deletion を消すため)。
 *       drop-outliers: default 10 → 4 に厳しく (2025ベンチマーク推奨)。
 *       注: --drop-outliers は segment サブコマンドのオプション。batch後に再segmentで適用。
 */

process CNVKIT {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_cnvkit'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/cnv/cnvkit", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  target_bed
    path  pon_reference   // Panel of normals .cnn file (or NO_FILE placeholder)

    output:
    tuple val(meta), path("*.cnr"),               emit: cnr
    tuple val(meta), path("*.cns"),               emit: cns
    tuple val(meta), path("*.call.cns"),          emit: call
    tuple val(meta), path("*_metrics.tsv"),       emit: metrics, optional: true
    tuple val(meta), path("*.{png,pdf}"),         emit: plots, optional: true
    tuple val(meta), path("*_qc_summary.txt"),    emit: qc_summary, optional: true
    tuple val(meta), path("*_cnvkit_cnv.bed"),    emit: cnv_bed, optional: true
    path "versions.yml",                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def method = target_bed.name != 'NO_TARGET_BED' ? 'hybrid' : 'wgs'
    def has_pon = pon_reference.name != 'NO_FILE' && pon_reference.name.endsWith('.cnn')
    def targets = has_pon ? '' : (target_bed.name != 'NO_TARGET_BED' ? "--targets ${target_bed}" : '')
    def normal_arg = has_pon ? "--reference ${pon_reference}" : '--normal'
    def fasta_arg = has_pon ? '' : "--fasta ${fasta}"
    def method_arg = has_pon ? '' : "--method ${method}"
    def sex_arg = meta.sex == 'male' ? '--male-reference' : ''
    def min_mapq = ((params.cnvkit_min_mapq ?: 0) as int)   // PoN 参照と同じ MAPQ 閾値 (0 = batch 既定)
    """
    # ──────────────────────────────────────────────────────────
    # Step 1: .cnr 作成
    #  (a) min_mapq>0 & PoN あり: coverage -q N → fix  (batch は -q 非対応。PoN 参照が
    #      cnvkit coverage -q N で作られている場合、検体側も同じ閾値で数えないと
    #      低MAPQ領域で検体だけ深度が高く見えて偽DUPになる — BML PoN v2, 2026-09-05)
    #  (b) それ以外: batch (CBS segmentation, default drop-outliers=10)
    #      When PoN is provided, --fasta and --method are already embedded in it
    # ──────────────────────────────────────────────────────────
    if [ "${has_pon}" = "true" ] && [ ${min_mapq} -gt 0 ]; then
        echo "CNVkit: coverage -q ${min_mapq} (PoN と同一 MAPQ 閾値) → fix"
        awk -F'\\t' 'NR>1 && \$4!="Antitarget" {print \$1"\\t"\$2"\\t"\$3"\\t"\$4}' ${pon_reference} > _targets.bed
        awk -F'\\t' 'NR>1 && \$4=="Antitarget" {print \$1"\\t"\$2"\\t"\$3"\\t"\$4}' ${pon_reference} > _antitargets.bed
        cnvkit.py coverage ${bam} _targets.bed -q ${min_mapq} -p ${task.cpus} -o ${prefix}.targetcoverage.cnn
        if [ -s _antitargets.bed ]; then
            cnvkit.py coverage ${bam} _antitargets.bed -q ${min_mapq} -p ${task.cpus} -o ${prefix}.antitargetcoverage.cnn
        else
            printf 'chromosome\\tstart\\tend\\tgene\\tlog2\\n' > ${prefix}.antitargetcoverage.cnn
        fi
        cnvkit.py fix ${prefix}.targetcoverage.cnn ${prefix}.antitargetcoverage.cnn ${pon_reference} \\
            -i ${prefix} -o ${prefix}.cnr
    else
        cnvkit.py batch \\
            ${bam} \\
            ${normal_arg} \\
            ${fasta_arg} \\
            ${method_arg} \\
            ${targets} \\
            ${sex_arg} \\
            --processes ${task.cpus} \\
            --output-dir .

        # Remove batch-generated extras to avoid duplicate glob matches on *.cns / *.call.cns
        rm -f ${prefix}.call.cns ${prefix}.bintest.cns
    fi

    # ──────────────────────────────────────────────────────────
    # Step 1.5: re-segment with stricter outlier filter
    # --drop-outliers is a segment option, not a batch option
    # default=10 → 4 (2025 benchmark recommendation)
    # ──────────────────────────────────────────────────────────
    if [ -f "${prefix}.cnr" ]; then
        cnvkit.py segment \\
            ${prefix}.cnr \\
            --drop-outliers 4 \\
            -p ${task.cpus} \\
            -o ${prefix}.cns
    fi

    # ──────────────────────────────────────────────────────────
    # Step 2: segmetrics --ci → confidence interval 付き
    # ──────────────────────────────────────────────────────────
    if [ -f "${prefix}.cnr" ] && [ -f "${prefix}.cns" ]; then
        cnvkit.py segmetrics \\
            ${prefix}.cnr \\
            -s ${prefix}.cns \\
            --ci \\
            -o ${prefix}_segmetrics.cns || echo "segmetrics warning (non-fatal)"

        # ──────────────────────────────────────────────────────
        # Step 3: call --filter ci (偽陽性削減の定番)
        # germline なので --drop-low-coverage は使わない
        # ──────────────────────────────────────────────────────
        if [ -f "${prefix}_segmetrics.cns" ]; then
            cnvkit.py call \\
                ${prefix}_segmetrics.cns \\
                --filter ci \\
                -o ${prefix}.call.cns || echo "call warning (non-fatal)"
        else
            cnvkit.py call ${prefix}.cns -o ${prefix}.call.cns || true
        fi

        # Clean up intermediate segmetrics file (already consumed by call)
        rm -f ${prefix}_segmetrics.cns

        # ──────────────────────────────────────────────────────
        # Step 4: QC metrics (sample quality check)
        # spread/noise が大きいサンプルは outlier 候補
        # ──────────────────────────────────────────────────────
        cnvkit.py metrics \\
            ${prefix}.cnr \\
            -s ${prefix}.cns \\
            -o ${prefix}_metrics.tsv || echo "metrics warning (non-fatal)"

        # ──────────────────────────────────────────────────────
        # Step 5: scatter (genome-wide, array-CGH 風)
        # ──────────────────────────────────────────────────────
        cnvkit.py scatter \\
            ${prefix}.cnr \\
            -s ${prefix}.cns \\
            -o ${prefix}_scatter.png || echo "scatter warning (non-fatal)"

        # ──────────────────────────────────────────────────────
        # Step 6: diagram -s (segment ベースのみ。exon-level は載せない)
        # WES で gene label が多すぎて読みにくくなるのを回避
        # ──────────────────────────────────────────────────────
        cnvkit.py diagram \\
            -s ${prefix}.call.cns \\
            -o ${prefix}_diagram.pdf || echo "diagram warning (non-fatal)"

        # ──────────────────────────────────────────────────────
        # Step 7: QC summary — sample outlier 判定
        # segment 数が多すぎるサンプルは variant を疑う前に sample 自体を疑う
        # ──────────────────────────────────────────────────────
        python3 - <<'QCEOF'
import sys
try:
    # Read metrics
    with open("${prefix}_metrics.tsv") as f:
        header = f.readline().strip().split('\\t')
        vals = f.readline().strip().split('\\t')
        metrics = dict(zip(header, vals))

    # Count segments in call.cns (non-header, cn != 2)
    n_segs = 0
    with open("${prefix}.call.cns") as f:
        f.readline()  # skip header
        for line in f:
            parts = line.strip().split('\\t')
            try:
                cn = int(float(parts[5])) if len(parts) > 5 else 2
                if cn != 2:
                    n_segs += 1
            except (ValueError, IndexError):
                pass

    spread = float(metrics.get('spread', 0))
    with open("${prefix}_qc_summary.txt", 'w') as out:
        out.write(f"sample\\t${prefix}\\n")
        out.write(f"spread\\t{spread}\\n")
        out.write(f"total_cnv_segments\\t{n_segs}\\n")
        # Outlier criteria: segment count > 200 is suspicious
        is_outlier = n_segs > 200 or spread > 0.5
        out.write(f"sample_outlier\\t{'YES' if is_outlier else 'NO'}\\n")
        if is_outlier:
            out.write(f"warning\\tHigh segment count ({n_segs}) or spread ({spread}). Check sample quality.\\n")
except Exception as e:
    print(f"QC summary warning: {e}", file=sys.stderr)
QCEOF
    fi

    # ──────────────────────────────────────────────────────
    # Step 8: Convert call.cns → BED for ClassifyCNV
    # Format: chr, start, end, DEL/DUP (cn!=2 only)
    # ──────────────────────────────────────────────────────
    if [ -f "${prefix}.call.cns" ]; then
        awk 'BEGIN{OFS="\\t"} NR>1 {cn=int(\$6+0.5); if(cn!=2) {type=(cn<2)?"DEL":"DUP"; print \$1,\$2,\$3,type}}' \\
            ${prefix}.call.cns > ${prefix}_cnvkit_cnv.bed || true
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version 2>&1 | sed 's/cnvkit //')
        pon_used: "${has_pon ? pon_reference.name : 'none'}"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.cnr
    touch ${prefix}.cns
    touch ${prefix}.call.cns
    touch ${prefix}_metrics.tsv
    touch ${prefix}.png
    touch ${prefix}_cnvkit_cnv.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: stub
    END_VERSIONS
    """
}
