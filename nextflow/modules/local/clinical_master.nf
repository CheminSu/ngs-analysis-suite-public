process CLINICAL_MASTER {
    tag "clinical_master"
    label 'process_low'
    label 'conda_vep'
    publishDir "${params.outdir}/integrated_report", mode: 'copy', pattern: '*_clinical_master.xlsx'

    input:
    val trigger

    output:
    path "*_clinical_master.xlsx", emit: master, optional: true
    path "versions.yml",           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def outdir = params.outdir
    def unify  = '/home/user/NGS/scripts/unify_clinical_master.py'
    """
    ir_dir="${outdir}/integrated_report"
    # integrated_clinical_report を解決 (<sample>_ 優先 → 汎用名)
    INTEGRATED=""
    for f in "\$ir_dir"/*_integrated_clinical_report.xlsx "\$ir_dir"/integrated_clinical_report.xlsx; do
        [ -f "\$f" ] && { INTEGRATED="\$f"; break; }
    done
    # unified_pathogenic_report (Trio比較/継承) を解決
    PATHOGENIC=""
    for f in "${outdir}"/sv_cnv_integrated/unified_pathogenic_report.xlsx \
             "${outdir}"/sv_cnv_integrated/*_unified_pathogenic_report.xlsx; do
        [ -f "\$f" ] && { PATHOGENIC="\$f"; break; }
    done
    SID=\$(basename "\$INTEGRATED" 2>/dev/null | sed 's/_integrated_clinical_report.xlsx//; s/^integrated_clinical_report.xlsx\$/SAMPLE/')
    [ -z "\$SID" ] && SID="SAMPLE"

    # integrated があれば master を生成 (pathogenic は任意: 無ければ SV/mtDNA/Repeat/Trio 省略)
    # NOTE: 変数は必ずクオート。outdir にスペース(例 "New Folder")があると
    #       PAT_ARG="--pathogenic \$PATHOGENIC" の非クオート展開が分割され argparse が落ちる。
    if [ -n "\$INTEGRATED" ]; then
        echo "CLINICAL_MASTER: integrated=\$INTEGRATED pathogenic='\${PATHOGENIC:-なし}' → \${SID}_clinical_master.xlsx"
        if [ -n "\$PATHOGENIC" ]; then
            python3 ${unify} \\
                --integrated "\$INTEGRATED" \\
                --pathogenic "\$PATHOGENIC" \\
                --output "\${SID}_clinical_master.xlsx" \\
                --sample-name "\$SID" \\
                || echo "WARNING: unify_clinical_master failed (non-fatal)"
        else
            python3 ${unify} \\
                --integrated "\$INTEGRATED" \\
                --output "\${SID}_clinical_master.xlsx" \\
                --sample-name "\$SID" \\
                || echo "WARNING: unify_clinical_master failed (non-fatal)"
        fi
    else
        echo "CLINICAL_MASTER skipped: integrated_clinical_report.xlsx が見つかりません"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch SAMPLE_clinical_master.xlsx versions.yml
    """
}
