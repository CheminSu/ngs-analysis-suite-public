process RANKVAR {
    tag "rankvar"
    label 'process_medium'
    publishDir "${params.outdir}/reanalysis/rankvar", mode: 'copy'

    input:
    path dv_vcf
    path gatk_vcf
    val  hpo

    output:
    path "rank_var.tsv", emit: ranked, optional: true
    path "*_RankVar.xlsx", emit: excel, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // WGLab/RankVar を第2ランカーとして実行 (要 install_rankvar.sh 導入)。
    // 実CLIは run_rankvar.py が自動検出/複数テンプレ試行。失敗しても非致命 (最適化補助)。
    def rk_dir = params.containsKey('rankvar_dir') ? (params.rankvar_dir ?: '') : ''
    def rk_py  = params.containsKey('rankvar_python') ? (params.rankvar_python ?: 'python3') : 'python3'
    def anv    = params.containsKey('rankvar_annovar_dir') ? (params.rankvar_annovar_dir ?: '') : ''
    def hdb    = params.containsKey('rankvar_humandb') ? (params.rankvar_humandb ?: '') : ''
    def p2g    = params.containsKey('rankvar_phen2gene_dir') ? (params.rankvar_phen2gene_dir ?: '') : ''
    def anv_arg = anv ? "--annovar-dir ${anv}" : ''
    def hdb_arg = hdb ? "--humandb ${hdb}" : ''
    def p2g_arg = p2g ? "--phen2gene-dir ${p2g}" : ''
    // 品質/頻度閾値。パイプラインが上流で品質フィルタ済みのため RankVar 既定の GQ>20 は
    // 厳しすぎ(GQ~13 の真の候補=例 MYH7 を落とす)。パラメータ化して既定を緩める。
    def rv_gq  = params.containsKey('rankvar_gq') ? params.rankvar_gq : 10
    def rv_ad  = params.containsKey('rankvar_ad') ? params.rankvar_ad : 15
    def rv_af  = params.containsKey('rankvar_gnomad') ? params.rankvar_gnomad : 0.0001
    // DV + GATK 両方を和集合(caller専用コール=例GATK専用SH2D1A を取りこぼさない)。gatkは任意。
    def gatk_vcf_arg = (gatk_vcf && gatk_vcf.name != 'NO_FILE_SNV_VCF_GATK') ? "--vcf ${gatk_vcf}" : ''
    // Excel タイトル/ファイル名用の検体名。
    // 中身は DV+GATK の和集合なのに joint_dv_RankVar.xlsx という名前だと
    // 「DV だけの結果」と誤読される（実際 GATK 専用コールが含まれている）。
    // GATK を併用した場合は joint_dv_gatk と明示する。
    def sample_base = dv_vcf.name.replace('.vcf.gz', '').replace('.vcf', '').replace('_quality_filtered', '')
    def sample = gatk_vcf_arg ? "${sample_base}_gatk" : sample_base
    """
    if [ -n "${rk_dir}" ] && [ -f "${rk_dir}/RankVar.py" ]; then
        python3 /home/user/NGS/scripts/run_rankvar.py \\
            --rankvar-dir "${rk_dir}" \\
            --vcf ${dv_vcf} ${gatk_vcf_arg} \\
            --hpo "${hpo}" \\
            --python "${rk_py}" \\
            --sample "${sample}" \\
            --out-dir rankvar_out \\
            --gq ${rv_gq} --ad ${rv_ad} --gnomad ${rv_af} \\
            ${anv_arg} ${hdb_arg} ${p2g_arg} \\
            || echo "WARNING: RankVar 実行に失敗 (非致命). ANNOVAR/Phen2Gene 前提を確認"
        # 出力 rank_var.tsv を直下へ (diagnostic_tiering が拾う)
        [ -f rankvar_out/rank_var.tsv ] && cp rankvar_out/rank_var.tsv rank_var.tsv || true
        # 整形 Excel (<sample>_RankVar.xlsx) を直下へ → publishDir が reanalysis/rankvar に配置
        cp rankvar_out/*_RankVar.xlsx . 2>/dev/null || true
    else
        echo "RANKVAR skipped: RankVar.py が ${rk_dir} に無い. install_rankvar.sh で導入してください"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        rankvar: "WGLab/RankVar via run_rankvar.py adapter"
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch rank_var.tsv versions.yml
    """
}
