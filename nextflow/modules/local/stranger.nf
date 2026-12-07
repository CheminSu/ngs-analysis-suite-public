/*
 * STRANGER — ExpansionHunter VCF にリピート疾患注釈を付与し、臨床判定 TSV を生成
 *
 * ── 2026-08-06 修正 (出力が常に空だった問題) ──
 *  1. stranger は VCF をファイル引数で受け取る (標準入力不可)
 *  2. --repeats-file には病的閾値 (NormalMax/PathologicMin) を持つ stranger 同梱
 *     カタログが必要。EH 付属カタログでは注釈が付かない
 *  3. リピート数は FORMAT の REPCN (GT は 1/2 等でリピート数ではない)
 *
 * ── 2026-08-21 改修 ──
 *  4. 実行コピー (~/NGS) に上記修正が未同期で、実データでも空出力だった
 *     → 修正を同期し、判定ロジックを scripts/repeat_expansion_summary.py に集約
 *  5. WES では非コード座位 (RFC1/FXN/C9orf72/FMR1 等) の深度が 0 で「正常」ではなく
 *     「評価不能」。深度・spanning/flanking/in-repeat リード数・信頼度を TSV に出す
 *  6. 伸長/前変異コールは REViewer で自動描画 (repeat/stranger/reviewer/*.svg)
 *  7. EH と同じカタログを使う (VARID で注釈を突き合わせるため不一致は致命的)
 */
process STRANGER {
    tag "$meta.id"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/repeat/stranger", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(eh_json), path(realigned_bam), path(realigned_bai), path(sex_txt)
    path  fasta
    path  catalog                                            // NO_FILE なら stranger 同梱カタログ

    output:
    tuple val(meta), path("*_stranger.vcf.gz"),       emit: vcf
    tuple val(meta), path("*_stranger.tsv"),          emit: tsv
    tuple val(meta), path("*_stranger_summary.json"), emit: summary
    path "reviewer/*.svg",                            emit: reviewer, optional: true
    path "versions.yml",                              emit: versions

    script:
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def reviewer_bin = params.reviewer_bin ?: '/home/user/NGS/tools/REViewer'
    def summary_py   = params.repeat_summary_script ?: '/home/user/NGS/scripts/repeat_expansion_summary.py'
    """
    set -euo pipefail

    # ── カタログ解決 (EXPANSION_HUNTER と同一ロジック) ──
    CATALOG="${catalog}"
    if [ "\$CATALOG" = "NO_FILE" ] || [ ! -s "\$CATALOG" ]; then
        CATALOG=\$(python3 -c "import stranger,os;print(os.path.join(os.path.dirname(stranger.__file__),'resources','variant_catalog_hg38.json'))")
    fi
    [ -s "\$CATALOG" ] || { echo "[ERROR] リピートカタログが見つかりません: \$CATALOG" >&2; exit 1; }
    # 閾値情報を持たないカタログ (EH 付属版) は注釈が空になるため拒否
    python3 -c "import json,sys;d=json.load(open('\$CATALOG'));sys.exit(0 if any('PathologicMin' in x for x in d) else 1)" \\
        || { echo "[ERROR] カタログに PathologicMin がありません: \$CATALOG" >&2; exit 1; }

    # stranger は標準入力を受け付けない → ファイルに展開して渡す
    zcat ${vcf} > eh_input.vcf
    stranger --repeats-file "\$CATALOG" eh_input.vcf > ${prefix}_stranger.vcf 2> stranger.log

    N_REC=\$(grep -vc '^#' ${prefix}_stranger.vcf || true)
    N_ANNOT=\$(grep -v '^#' ${prefix}_stranger.vcf | grep -c 'STR_STATUS' || true)
    if [ "\$N_REC" -eq 0 ]; then
        echo "[ERROR] stranger がレコードを出力しませんでした" >&2; tail -20 stranger.log >&2 || true; exit 1
    fi
    if [ "\$N_ANNOT" -eq 0 ]; then
        echo "[ERROR] STR_STATUS 注釈が 0 件です (EH とカタログの VARID 不一致を疑う)" >&2; tail -20 stranger.log >&2 || true; exit 1
    fi
    bgzip -c ${prefix}_stranger.vcf > ${prefix}_stranger.vcf.gz

    # ── 臨床判定 TSV + 要約 JSON + REViewer ──
    REVIEWER_ARGS=""
    if [ -x "${reviewer_bin}" ] && [ -s "${realigned_bam}" ]; then
        REVIEWER_ARGS="--reviewer-bin ${reviewer_bin} --realigned-bam ${realigned_bam} --reference ${fasta} --eh-vcf eh_input.vcf --reviewer-dir reviewer"
    fi
    python3 ${summary_py} \\
        --sample "${prefix}" \\
        --stranger-vcf ${prefix}_stranger.vcf \\
        --eh-json ${eh_json} \\
        --catalog "\$CATALOG" \\
        --sex-file ${sex_txt} \\
        --out-tsv ${prefix}_stranger.tsv \\
        --out-summary ${prefix}_stranger_summary.json \\
        \$REVIEWER_ARGS

    [ -s ${prefix}_stranger.tsv ] || { echo "[ERROR] 判定 TSV が生成されませんでした" >&2; exit 1; }
    # REViewer の補助ファイルは残さない (svg のみ publish)
    rm -f reviewer/*.metrics.tsv reviewer/*.phasing.tsv 2>/dev/null || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        stranger: \$(stranger --version 2>&1 | grep -oP '[0-9.]+' | head -1 || echo 'unknown')
        reviewer: \$(${reviewer_bin} --version 2>&1 | grep -oP 'v[0-9.]+' | head -1 || echo 'unknown')
        catalog: \$(basename "\$CATALOG")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | bgzip -c > ${prefix}_stranger.vcf.gz
    echo "stub" > ${prefix}_stranger.tsv
    echo '{}' > ${prefix}_stranger_summary.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        stranger: stub
    END_VERSIONS
    """
}
