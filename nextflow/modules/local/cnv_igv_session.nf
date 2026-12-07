/*
 * CNV IGV Session Generator
 *
 * GATK gCNV denoised_cr.tsv (またはCNVkit .cnr) + コントロールパネルから
 * IGV用7トラックセッションを生成
 *
 * トラック順序:
 *   1. Alignment      (BAM reads)
 *   2. CNV Ensemble   (DEL/DUP calls)
 *   3. Sample CN      (log2 copy ratio)
 *   4. Control Median (コントロール中央値)
 *   5. Control Q25    (25パーセンタイル)
 *   6. Control Q75    (75パーセンタイル)
 *   7. Z-score        (コントロールからの偏差)
 *
 * 入力: GATK gCNV denoised_cr.tsv / CNVkit .cnr (自動判別)
 * コントロール: リファレンスパネルの denoised_cr.tsv 群 / .cnr 群 / 事前計算済みパネル統計
 * 出力: bedGraph x5 + IGV session XML
 */
process CNV_IGV_SESSION {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv/igv_session", mode: 'copy'

    input:
    tuple val(meta), path(sample_cr), path(bam), path(bai), path(ensemble_bed)
    path  control_crs    // コントロールの denoised_cr.tsv / .cnr 群 (or NO_CTRL_DIR)
    path  panel_stats    // 事前計算済みパネル統計 (or NO_PANEL_STATS)

    output:
    tuple val(meta), path("*_cnv_igv_session.xml"),     emit: session
    tuple val(meta), path("*.sample_cn.{bw,bedgraph}"),      emit: sample_cn
    tuple val(meta), path("*.control_median.{bw,bedgraph}"), emit: control_median
    tuple val(meta), path("*.control_q25.{bw,bedgraph}"),    emit: control_q25
    tuple val(meta), path("*.control_q75.{bw,bedgraph}"),    emit: control_q75
    tuple val(meta), path("*.zscore.{bw,bedgraph}"),         emit: zscore
    tuple val(meta), path("control_panel_stats.tsv.gz"), emit: panel_stats_out, optional: true
    path "versions.yml",                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def has_controls = control_crs.name != 'NO_CTRL_DIR'
    def has_panel = panel_stats.name != 'NO_PANEL_STATS'
    def genome = params.genome ?: 'hg38'
    // コントロール引数: パネル統計 > 個別CRファイル群 > なし(フラット参照)
    def control_arg = has_panel ? "--panel-stats ${panel_stats}" : \
                      (has_controls ? "--control-cnrs ${control_crs}/*.tsv ${control_crs}/*.cnr" : "")
    def save_panel = has_controls && !has_panel ? "--save-panel-stats" : ""
    """
    # コントロールファイルの展開 (ディレクトリの場合)
    CTRL_ARG=""
    if [ "${has_panel}" = "true" ]; then
        CTRL_ARG="--panel-stats ${panel_stats}"
    elif [ "${has_controls}" = "true" ]; then
        CTRL_FILES=""
        shopt -s nullglob
        for f in ${control_crs}/*.tsv ${control_crs}/*.cnr; do
            [ -f "\$f" ] && CTRL_FILES="\$CTRL_FILES \$f"
        done
        shopt -u nullglob
        # ディレクトリではなく直接ファイルの場合
        if [ -z "\$CTRL_FILES" ]; then
            for f in ${control_crs}; do
                [ -f "\$f" ] && CTRL_FILES="\$CTRL_FILES \$f"
            done
        fi
        if [ -n "\$CTRL_FILES" ]; then
            CTRL_ARG="--control-cnrs \$CTRL_FILES"
        fi
    fi

    python3 ${projectDir}/../scripts/generate_cnv_igv_session.py \\
        --sample-cnr ${sample_cr} \\
        \$CTRL_ARG \\
        --bam ${bam} \\
        --ensemble-bed ${ensemble_bed} \\
        --output-dir . \\
        --sample-name ${prefix} \\
        --genome ${genome} \\
        ${save_panel}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_igv_session: "1.0.0"
        python: \$(python3 --version 2>&1 | sed 's/Python //')
        numpy: \$(python3 -c "import numpy; print(numpy.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_cnv_igv_session.xml
    touch ${prefix}.sample_cn.bedgraph
    touch ${prefix}.control_median.bedgraph
    touch ${prefix}.control_q25.bedgraph
    touch ${prefix}.control_q75.bedgraph
    touch ${prefix}.zscore.bedgraph

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_igv_session: stub
    END_VERSIONS
    """
}
