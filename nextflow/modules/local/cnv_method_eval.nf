// ─────────────────────────────────────────────────────────────────────────────
// CNV_METHOD_EVAL — 新規 CNV 法 (2022–2026) の研究評価アダプタ (scripts/cnv_method_eval)
//   ML-ExonCNV / ECOLE / DECoNT / CNV-espresso / OFF-PEAK / CN-RNN / CNN-Att / SavvyCNV
// 本番判定には使わない (ガイド §14-E: 最終評価セットで追加真陽性と追加負担を測る)。
// 未導入の手法は必要手順を出力して skip (errorStrategy ignore)。
// ─────────────────────────────────────────────────────────────────────────────
process CNV_METHOD_EVAL {
    tag "${meta.id}:${method}"
    label 'process_medium'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/cnv/method_eval", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    each method
    path fasta
    path fasta_fai
    path target_bed
    path vcf            // joint VCF (ML-ExonCNV 用) or NO_FILE
    path controls_tsv   // BAM\tID (同一キット対照) or NO_FILE
    path xhmm_xcnv      // XHMM .xcnv (DECoNT / CNV-espresso 用) or NO_FILE
    path normalized_bins // standalone normalized_bins.tsv (ECOLE 用) or NO_FILE 2026-09-06
    path standalone_tsv  // standalone cnv_segments.tsv (DECoNT / CNV-Espresso の確認対象) or NO_FILE 2026-09-07

    output:
    path "method_eval/${method}", emit: results, optional: true   // status.json (ran / not_run + 理由) と calls.bed を含む
    path "method_eval/${method}.log", emit: log

    script:
    def sex = meta.sex ?: 'unknown'
    def vcf_arg = !vcf.name.startsWith('NO_FILE') ? "--vcf ${vcf}" : ''
    def ctl_arg = !controls_tsv.name.startsWith('NO_FILE') ? "--controls ${controls_tsv}" : ''
    def xcnv_arg = !xhmm_xcnv.name.startsWith('NO_FILE') ? "--xhmm-xcnv ${xhmm_xcnv}" : ''
    def nb_arg   = !normalized_bins.name.startsWith('NO_FILE') ? "--normalized-bins ${normalized_bins}" : ''
    def sa_arg   = !standalone_tsv.name.startsWith('NO_FILE') ? "--standalone-tsv ${standalone_tsv} --polish-source ${params.cnv_method_eval_polish_source ?: 'standalone'}" : ''
    def em_arg   = (params.containsKey('cnv_method_eval_ecole_model') && params.cnv_method_eval_ecole_model) ? "--ecole-model ${params.cnv_method_eval_ecole_model}" : ''
    // 2026-09-06: ML-ExonCNV の対照ライブラリはキット別 (既定 bml_pon_v2 = Nanbyome を Twist 検体に使わない)。PoN dir 名を ID にする
    def _pf = params.exomedepth_ref_counts ? new File(params.exomedepth_ref_counts.toString()).parentFile : null
    def ctl_id = _pf ? ((_pf.name == 'exomedepth') ? _pf.parentFile.name : _pf.name) : 'bml_pon_v2'
    def cid_arg = "--control-id ${ctl_id}"
    def cvp_arg = (params.containsKey('cnv_method_eval_control_vcf_pattern') && params.cnv_method_eval_control_vcf_pattern) ? "--control-vcf-pattern '${params.cnv_method_eval_control_vcf_pattern}'" : ''
    // SavvyCNV: コホート coverageBinner は PoN dir の savvycnv/bincounts (params.savvycnv_cohort_bincounts_dir で上書き) 2026-09-06
    def _pon_root = _pf ? ((_pf.name == 'exomedepth') ? _pf.parentFile : _pf) : null
    def _sv_dir = (params.containsKey('savvycnv_cohort_bincounts_dir') && params.savvycnv_cohort_bincounts_dir) ? params.savvycnv_cohort_bincounts_dir : (_pon_root ? new File(_pon_root, 'savvycnv/bincounts').path : '')
    def sv_arg = _sv_dir ? "--savvy-bincounts ${_sv_dir}" : ''
    // 2026-09-06: 前回 publish した出力 (最終ファイルがあるもの) は再実行せず正規化だけ行う (OFF-PEAK 2 時間の再計算を避ける)
    def reuse_arg = (!params.containsKey('cnv_method_eval_reuse') || params.cnv_method_eval_reuse) ? "--reuse-dir ${params.outdir}/cnv/method_eval/method_eval/${method}" : ''
    // 2026-09-06: 法ごとの改訂タグ (params.cnv_method_eval_rev = [cnrnn:'b']) をスクリプトに埋めて、その法のタスクだけを再実行させる
    def _rev = (params.containsKey('cnv_method_eval_rev') && params.cnv_method_eval_rev instanceof Map) ? (params.cnv_method_eval_rev[method] ?: '') : ''
    """
    mkdir -p method_eval   # adapter-rev 2026-09-07c ${method}:${_rev}   (07c: 対照除外を status.json / controls.excluded.tsv に記録)
    # 2026-09-06: run_method.py は method_eval/${method}/status.json (ran / not_run / not_installed / failed + 理由) と
    #             calls.bed (正規化コール) を必ず残す → ビューア ⓪ Summary と統合レポートに「走った / 走らなかった」を表示
    python ${params.cnv_wes_pipeline_dir}/../cnv_method_eval/run_method.py run --method ${method} \\
        --sample ${meta.id} --bam ${bam} --sex ${sex} --fasta ${fasta} --target-bed ${target_bed} \\
        ${vcf_arg} ${ctl_arg} ${xcnv_arg} ${nb_arg} ${sa_arg} ${em_arg} ${cid_arg} ${cvp_arg} ${sv_arg} ${reuse_arg} --outdir method_eval --threads ${task.cpus} \\
        > method_eval/${method}.log 2>&1 || echo "[${method}] not run (see log)" >> method_eval/${method}.log
    # publishDir (copy) は切れた symlink で落ちる (2026-09-06 ML-ExonCNV) → 念のため process 側でも消す
    find method_eval/${method} -xtype l -delete 2>/dev/null || true
    if [ ! -s method_eval/${method}/status.json ]; then
        mkdir -p method_eval/${method}
        printf '{"method": "%s", "status": "failed", "reason": "run_method.py が status.json を書かずに終了 (log 参照)", "calls": "", "n_calls": null}\n' "${method}" > method_eval/${method}/status.json
    fi
    """

    stub:
    """
    mkdir -p method_eval/${method}; echo stub > method_eval/${method}.log
    """
}
