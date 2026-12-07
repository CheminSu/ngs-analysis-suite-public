process PIPELINE_SUMMARY {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_vep'
    publishDir "${params.outdir}/summary",            mode: 'copy', pattern: '*_pipeline_summary.html'
    publishDir "${params.outdir}/integrated_report",  mode: 'copy', pattern: 'integrated_*'
    publishDir "${params.outdir}/integrated_report",  mode: 'copy', pattern: 'clinical_dashboard.html'
    publishDir "${params.outdir}/integrated_report",  mode: 'copy', pattern: 'CNV_integrated_report.xlsx'

    input:
    tuple val(meta), val(trigger)

    output:
    tuple val(meta), path("*_pipeline_summary.html"),        emit: html
    path "integrated_clinical_report.xlsx",                   emit: excel,     optional: true
    path "clinical_dashboard.html",                           emit: dashboard, optional: true
    path "versions.yml",                                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def outdir = params.outdir
    def summary_script = params.vcf_to_excel_script.replace('vcf_to_excel_pysam.py', 'generate_html_summary.py')
    def integrated_script = params.integrated_report_script
    """
    # Step 1: Pipeline summary HTML (existing)
    python3 "${summary_script}" \\
        "${prefix}" \\
        "${outdir}" \\
        "${prefix}_pipeline_summary.html"

    # Step 1b: CNV総合統合レポート (全CNVコーラー + アンサンブル + AnnotSV + OMIM/MOI)
    python3 /home/user/ngs-analysis-suite/scripts/generate_cnv_integrated_report.py \\
        "${outdir}" --sample "${prefix}" \\
        --out "${outdir}/cnv/CNV_integrated_report.xlsx" \\
        || echo "WARNING: CNV integrated report failed (non-fatal)"
    if [ -f "${outdir}/cnv/CNV_integrated_report.xlsx" ]; then
        cp -f "${outdir}/cnv/CNV_integrated_report.xlsx" . || true
    fi

    # Step 2: Mode-specific report generation
    if [ "${params.mode}" = "trio" ] || [ "${params.mode}" = "vcf_trio" ]; then
        # Trio mode:
        #   (a) inheritance-focused trio report (existing)
        #   (b) proband-focused Singleton v2 rich report (≥60 sheets, matches singleton pipeline)
        python3 /home/user/NGS/scripts/generate_trio_report.py \\
            "${outdir}" . \\
            || echo "WARNING: Trio report generation failed (non-fatal)"

        # Identify proband + parents from PED (row with both parents non-zero, affected=2).
        # Fallback: auto-detect proband from xxx_DP header; parents stay blank.
        PED_FILE="${params.ped ?: ''}"
        PROBAND=""
        FATHER=""
        MOTHER=""
        if [ -n "\$PED_FILE" ] && [ -f "\$PED_FILE" ]; then
            read PROBAND FATHER MOTHER < <(awk 'BEGIN{FS="\\t";OFS=" "} !/^#/ && \$3!="0" && \$4!="0" && \$6=="2" {print \$2,\$3,\$4; exit}' "\$PED_FILE")
        fi
        if [ -z "\$PROBAND" ]; then
            PROBAND=\$(python3 -c "
import openpyxl,sys
try:
    wb=openpyxl.load_workbook('${outdir}/excel/joint_dv.xlsx',read_only=True)
    ws=wb['Variants']
    for c in next(ws.iter_rows(min_row=1,max_row=1)):
        if c.value and str(c.value).endswith('_DP') and not str(c.value).startswith('gnomAD'):
            print(str(c.value).replace('_DP',''));break
    wb.close()
except Exception as e:
    print('SAMPLE')
" 2>/dev/null || echo "SAMPLE")
        fi
        echo "[trio] Proband=\$PROBAND  Father=\${FATHER:-(none)}  Mother=\${MOTHER:-(none)}"

        # Clinical Fields Excel for proband (drives Ranking/ClinVar/HGMD/Panel sheets).
        # When PED is present, --father-sample / --mother-sample / --ped add
        # Father_GT/Mother_GT/Trio_Inheritance columns that propagate to every
        # filtered sheet (ClinVar P/LP, HGMD DM, SpliceAI, REVEL, CADD, ...).
        TRIO_ARGS=""
        if [ -n "\$FATHER" ]; then TRIO_ARGS="\$TRIO_ARGS --father-sample \$FATHER"; fi
        if [ -n "\$MOTHER" ]; then TRIO_ARGS="\$TRIO_ARGS --mother-sample \$MOTHER"; fi
        if [ -n "\$PED_FILE" ] && [ -f "\$PED_FILE" ]; then TRIO_ARGS="\$TRIO_ARGS --ped \$PED_FILE"; fi
        for caller_xlsx in "${outdir}"/excel/joint_dv.xlsx "${outdir}"/excel/joint_gatk.xlsx; do
            if [ -f "\$caller_xlsx" ]; then
                caller_tag=\$(basename "\$caller_xlsx" .xlsx)
                python3 /home/user/NGS/scripts/generate_clinical_fields_excel.py \\
                    --input "\$caller_xlsx" \\
                    --output "${outdir}/excel/\${caller_tag}_clinical_fields.xlsx" \\
                    --sample-name "\$PROBAND" \\
                    --moi-source curated \\
                    \$TRIO_ARGS \\
                    || echo "WARNING: Clinical fields Excel failed for \$caller_tag (non-fatal)"
            fi
        done

        # Singleton v2 integrated report (≥60 sheets, proband-focused)
        python3 /home/user/NGS/scripts/generate_singleton_v2_report.py \\
            "${outdir}" . \\
            || echo "WARNING: Integrated clinical report (singleton_v2) generation failed (non-fatal)"
    else
        # Singleton mode: SNV Unified Report (DV vs GATK comparison)
        python3 /home/user/NGS/scripts/generate_snv_unified_report.py \\
            "${outdir}" \\
            || echo "WARNING: SNV Unified Report generation failed (non-fatal)"

        # Clinical Fields Excel (DV + GATK) — must run BEFORE singleton report
        # Sample name: Excelヘッダーから自動検出 (xxx_DP パターン)
        REAL_SAMPLE=\$(python3 -c "
import openpyxl,sys
wb=openpyxl.load_workbook('${outdir}/excel/joint_dv.xlsx',read_only=True)
ws=wb['Variants']
for c in next(ws.iter_rows(min_row=1,max_row=1)):
    if c.value and str(c.value).endswith('_DP'):
        print(str(c.value).replace('_DP',''));break
wb.close()
" 2>/dev/null || echo "SAMPLE")

        for caller_xlsx in "${outdir}"/excel/joint_dv.xlsx "${outdir}"/excel/joint_gatk.xlsx; do
            if [ -f "\$caller_xlsx" ]; then
                caller_tag=\$(basename "\$caller_xlsx" .xlsx)
                python3 /home/user/NGS/scripts/generate_clinical_fields_excel.py \\
                    --input "\$caller_xlsx" \\
                    --output "${outdir}/excel/\${caller_tag}_clinical_fields.xlsx" \\
                    --sample-name "\$REAL_SAMPLE" \\
                    --moi-source curated \\
                    || echo "WARNING: Clinical fields Excel failed for \$caller_tag (non-fatal)"
            fi
        done

        # Singleton mode: original Singleton v2.1 report (index.html + clinical dashboard)
        # Runs after clinical_fields Excel so AD_Finder/AR_Hom/AR_CompHet/XL_Finder/LoF_Constrained/Ranking tabs are available
        python3 /home/user/NGS/scripts/generate_singleton_v2_report.py \\
            "${outdir}" . \\
            || echo "WARNING: Singleton report generation failed (non-fatal)"
    fi

    cat <<-'ENDVERSIONS' > versions.yml
    "PIPELINE_SUMMARY":
        pipeline_summary: "v9-mtdna-mitomap-chr-sort"
        integrated_report: "v12-trio-mosdepth-coverage-qc"
        moi_full_omim_priority: "v3-curated-no-hpo-fallback"
ENDVERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_pipeline_summary.html
    touch integrated_clinical_report.xlsx
    touch clinical_dashboard.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pipeline_summary: stub
        integrated_report: stub
    END_VERSIONS
    """
}
