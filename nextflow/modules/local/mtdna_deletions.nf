/*
 * mtDNA Large Deletion Detection Module
 *
 * Uses eKLIPse v2.1 for split-read based detection of large-scale
 * mitochondrial DNA deletions and duplications.
 *
 * Reference: Goudenège D et al. BMC Bioinformatics, 2019
 * Tool: https://github.com/dooguypapua/eKLIPse
 *
 * 単一大欠失 (SLSMD) は CPEO / Kearns-Sayre / Pearson 症候群の原因であり、
 * SNV caller では原理的に検出できない (split-read / discordant pair でしか現れない)。
 * このレーンが黙って落ちると「欠失なし」と誤読される。
 *
 * ── 2026-08-05 修正: 3つの独立したバグで全35検体が偽陰性だった ──
 *  1. circos が PATH に無く eKLIPse が起動直後に異常終了していた。
 *     circos は eKLIPse の必須依存でスキップ不可。conda env で提供する。
 *     circos 本体は `#!/usr/bin/env perl` なので、env の perl を PATH 先頭に
 *     置かないと Perl モジュールが見つからず失敗する点に注意。
 *  2. BAM リストの書式誤り。eKLIPse は "パス<TAB>検体名" を要求するが
 *     パスのみを書いていたため "bad syntax" で終了していた。
 *  3. 出力パスの glob 誤り。eKLIPse は ${prefix}/eKLIPse_<hash>/eKLIPse_deletions.csv
 *     に書くが ${prefix}/*_eKLIPse_deletions.csv を探していたため、
 *     仮に成功していても CSV を見つけられず 0 件と記録していた。
 *
 *  さらに `|| true` がエラーを握りつぶし、CSV 不在時の else 分岐が
 *  「Deletions detected: 0」と書いていたため、失敗と真の陰性が
 *  出力上まったく区別できなかった。本版では失敗時に exit 1 で明示的に落とす。
 */

process MTDNA_DELETIONS {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/mtdna/deletions", mode: 'copy'

    input:
    tuple val(meta), path(chrm_bam), path(chrm_bai)

    output:
    tuple val(meta), path("${prefix}_eKLIPse_*.csv"),      emit: deletions,    optional: true
    tuple val(meta), path("${prefix}_eKLIPse_circos.png"), emit: circos_plot,  optional: true
    tuple val(meta), path("${prefix}_eklipse_summary.txt"), emit: summary
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def eklipse_dir = params.eklipse_dir ?: '/home/user/NGS/tools/eKLIPse'
    def eklipse_ref = params.eklipse_ref ?: "${eklipse_dir}/data/NC_012920.1.gb"
    // circos を含む conda env の bin。perl ごと PATH 先頭に置く必要がある。
    def circos_bin  = params.circos_bin  ?: '/home/user/miniconda3/envs/circos_env/bin'
    """
    set -euo pipefail

    # circos は eKLIPse の必須依存。無い状態で進めると全検体が偽陰性になるため
    # ここで先に落とす。
    if [ ! -x "${circos_bin}/circos" ]; then
        echo "[ERROR] circos not found at ${circos_bin}/circos" >&2
        echo "        eKLIPse requires circos; install with:" >&2
        echo "        conda create -n circos_env -c conda-forge -c bioconda circos=0.69.9" >&2
        exit 1
    fi
    # circos 本体は env perl を必要とするので bin を PATH 先頭に置く
    export PATH="${circos_bin}:\$PATH"

    # chrM にリードが無い検体は解析対象外（真の欠測として記録し、成功扱い）
    READS=\$(samtools view -c ${chrm_bam})
    if [ "\$READS" -eq 0 ]; then
        {
            echo "eKLIPse deletion analysis: ${prefix}"
            echo "Sample: ${meta.id}"
            echo "Status: SKIPPED (no chrM reads)"
        } > ${prefix}_eklipse_summary.txt
cat <<-END_VERSIONS > versions.yml
"${task.process}":
    eklipse: "2.1"
    circos: \$(circos -v 2>&1 | sed -n 's/.*v \\([0-9.-]*\\).*/\\1/p' | head -1)
END_VERSIONS
        exit 0
    fi

    # eKLIPse は内部で sh にパスを未クォートで渡すため、括弧・空白・コロン等を
    # 含むパスだと "Syntax error" で落ちる（検体ディレクトリを HGVS 表記で
    # 命名している場合に実際に発生した）。サニタイズしたリンク経由で渡す。
    ln -sf "\$(realpath ${chrm_bam})" ./ek_input.bam
    ln -sf "\$(realpath ${chrm_bai})" ./ek_input.bam.bai

    # eKLIPse の入力は "BAMパス<TAB>検体名" のタブ区切り。検体名の欠落は
    # "bad syntax" で即座に失敗する。
    printf '%s\\t%s\\n' "\$(pwd)/ek_input.bam" "${prefix}" > ${prefix}_bam_list.txt

    # eKLIPse 実行。終了コードを捕まえる（握りつぶさない）。
    # 末尾の PDF 生成は wkhtmltopdf 依存でしばしば失敗するが、CSV/PNG は
    # その前に書き出されるため解析結果には影響しない。よってここでは
    # 終了コードではなく CSV の実在で成否を判定する。
    set +e
    python3 ${eklipse_dir}/eKLIPse.py \\
        -in ${prefix}_bam_list.txt \\
        -ref ${eklipse_ref} \\
        -out eklipse_out \\
        -scsize 25 \\
        -minq 20 \\
        -minlen 100 \\
        -downcov 500000 \\
        -thread ${task.cpus} \\
        -gapopen 5 \\
        -gapext 2 \\
        --nocolor > ${prefix}_eklipse.log 2>&1
    EK_RC=\$?
    set -e

    # eKLIPse は eklipse_out/eKLIPse_<hash>/ 配下に出力する。
    DEL_CSV=\$(find eklipse_out -name "eKLIPse_deletions.csv" -type f 2>/dev/null | head -1)

    # CSV が無い＝解析が成立していない。ここを 0 件として記録すると
    # 偽陰性が臨床判断に流れるため、明示的に失敗させる。
    if [ -z "\$DEL_CSV" ]; then
        echo "[ERROR] eKLIPse produced no deletions CSV (exit=\$EK_RC)" >&2
        echo "        This is a FAILURE, not a negative result." >&2
        tail -30 ${prefix}_eklipse.log >&2 || true
        exit 1
    fi

    DUP_CSV=\$(find eklipse_out -name "eKLIPse_duplications.csv" -type f 2>/dev/null | head -1)
    GENE_CSV=\$(find eklipse_out -name "eKLIPse_genes_del.csv" -type f 2>/dev/null | head -1)
    PNG=\$(find eklipse_out -name "*.png" -type f 2>/dev/null | head -1)

    # 結果を検体名付きで直下へ取り出す（publishDir を平坦に保つ）
    cp "\$DEL_CSV" ${prefix}_eKLIPse_deletions.csv
    [ -n "\$DUP_CSV" ]  && cp "\$DUP_CSV"  ${prefix}_eKLIPse_duplications.csv || true
    [ -n "\$GENE_CSV" ] && cp "\$GENE_CSV" ${prefix}_eKLIPse_genes_del.csv    || true
    [ -n "\$PNG" ]      && cp "\$PNG"      ${prefix}_eKLIPse_circos.png       || true

    # CSV はヘッダ1行 + データ行。区切りは ';'、かつ Freq は小数点が
    # カンマ表記（例 "1,0519938312403614" = 1.05%）である点に注意。
    DEL_COUNT=\$(tail -n +2 ${prefix}_eKLIPse_deletions.csv | grep -c . || true)
    DUP_COUNT=0
    if [ -f ${prefix}_eKLIPse_duplications.csv ]; then
        DUP_COUNT=\$(tail -n +2 ${prefix}_eKLIPse_duplications.csv | grep -c . || true)
    fi

    # ヘテロプラスミー率で層別する。eKLIPse は 1% 前後の背景欠失も拾うため、
    # 件数だけを見ると加齢性の反復配列介在欠失を病的と誤読しかねない。
    #   >=10% : 病的 SLSMD の可能性あり（Pearson/KSS/CPEO は通常 20-90%）
    #   3-10% : 判定保留。組織・年齢・臨床像と併せて評価
    #   <3%   : 加齢性の背景欠失として矛盾しない
    # 注: awk の printf は必ず改行で終えること。改行が無いと read が EOF で
    # 非ゼロを返し、set -e によってここでプロセスが落ちる。
    HIGH=0; MID=0; LOW=0
    if [ "\$DEL_COUNT" -gt 0 ]; then
        STRAT=\$(tail -n +2 ${prefix}_eKLIPse_deletions.csv \\
          | awk -F';' '{f=\$4; gsub(/"/,"",f); gsub(/,/,".",f); f=f+0;
                        if(f>=10)h++; else if(f>=3)m++; else l++}
                       END{printf "%d %d %d\\n", h+0, m+0, l+0}')
        HIGH=\$(echo "\$STRAT" | cut -d' ' -f1)
        MID=\$(echo "\$STRAT" | cut -d' ' -f2)
        LOW=\$(echo "\$STRAT" | cut -d' ' -f3)
    fi

    {
        echo "eKLIPse deletion analysis: ${prefix}"
        echo "Sample: ${meta.id}"
        echo "Status: OK (analysis completed, CSV verified)"
        echo "chrM reads: \$READS"
        echo "Deletions detected: \$DEL_COUNT  (>=10%: \$HIGH / 3-10%: \$MID / <3%: \$LOW)"
        echo "Duplications detected: \$DUP_COUNT"
        if [ "\$HIGH" -gt 0 ]; then
            echo ""
            echo "*** 要確認: ヘテロプラスミー10%以上の欠失が \$HIGH 件 ***"
        fi
        if [ "\$DEL_COUNT" -gt 0 ]; then
            echo ""
            echo "Deletions (';' separated, Freq は小数点がカンマ表記):"
            head -11 ${prefix}_eKLIPse_deletions.csv
        fi
        if [ "\$DUP_COUNT" -gt 0 ]; then
            echo ""
            echo "Top duplications:"
            head -6 ${prefix}_eKLIPse_duplications.csv
        fi
        echo ""
        echo "解釈上の注意:"
        echo " - 病的な単一大欠失(SLSMD)は Pearson/KSS/CPEO で通常 20-90% のヘテロプラスミー。"
        echo "   数%以下かつ直接反復に挟まれる欠失は加齢性の背景として矛盾しない。"
        echo " - 血液検体での陰性は CPEO/KSS を否定しない（骨格筋が標的組織）。"
        echo "   Pearson 症候群は血液が適切な組織のため陰性の解釈価値が高い。"
        echo " - WES の chrM はオフターゲット由来で深度が浅い。低ヘテロプラスミーの"
        echo "   欠失は検出限界以下となりうる（深度と併せて判断すること）。"
    } > ${prefix}_eklipse_summary.txt

    rm -f ${prefix}_bam_list.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eklipse: "2.1"
        circos: \$(circos -v 2>&1 | sed -n 's/.*v \\([0-9.-]*\\).*/\\1/p' | head -1)
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "eKLIPse stub" > ${prefix}_eklipse_summary.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eklipse: stub
    END_VERSIONS
    """
}
