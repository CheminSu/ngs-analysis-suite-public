/*
 * EXPANSION_HUNTER — 既知リピート伸長座位のショートリード・ジェノタイピング
 *
 * ── 2026-08-21 改修 ──
 *  1. カタログ: 既定を stranger 同梱 variant_catalog_hg38.json (51座位; FGF14/NOTCH2NLC/
 *     BEAN1/SAMD12 等を含む) に変更。EH 付属カタログ (31座位) は病的閾値を持たず、
 *     Stranger 注釈とも噛み合わなかった。params.expansion_hunter_catalog で上書き可。
 *  2. 性別: サンプルシートが unknown の場合、従来は無条件に female として X 連鎖座位
 *     (AR/FMR1/AFF2/ARX/SOX3/ZIC3) を二倍体でコールしていた。SEX_CHECK の推定性別
 *     (Inferred_sex) を受け取り、それを優先して使う。使用した性別と根拠は
 *     *_expansion_hunter.sex.txt に残す。
 *  3. REViewer 可視化のため、EH のリアライン BAM をソート+index して出力する。
 */
process EXPANSION_HUNTER {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_expansion_hunter'
    publishDir "${params.outdir}/repeat/expansion_hunter", mode: 'copy',
        pattern: "*{_expansion_hunter.vcf.gz,_expansion_hunter.json,.sex.txt,versions.yml}"

    input:
    tuple val(meta), path(bam), path(bai), path(sex_check)   // sex_check: SEX_CHECK 出力 or NO_SEX_CHECK
    path  fasta
    path  catalog                                            // NO_FILE なら stranger 同梱カタログ

    output:
    tuple val(meta), path("*_expansion_hunter.vcf.gz"),                               emit: vcf
    tuple val(meta), path("*_expansion_hunter.json"),                                 emit: json
    tuple val(meta), path("*_expansion_hunter.realigned.sorted.bam"),
                     path("*_expansion_hunter.realigned.sorted.bam.bai"),             emit: realigned_bam
    tuple val(meta), path("*_expansion_hunter.sex.txt"),                              emit: sex
    path "versions.yml",                                                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def meta_sex = (meta.sex in ['male', 'female']) ? meta.sex : ''
    def eh_bin   = params.expansion_hunter_bin ?: '/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter'
    def samtools = '/home/user/miniconda3/envs/wes/bin/samtools'
    def bgzip    = '/home/user/miniconda3/envs/wes/bin/bgzip'
    """
    set -euo pipefail

    # BAI インデックスが見つかるようにシンボリックリンクを作成
    if [ ! -f "${bam}.bai" ] && [ -f "${bai}" ]; then
        ln -sf ${bai} ${bam}.bai
    fi

    # ── カタログ解決 (明示指定 > stranger 同梱 hg38) ──
    CATALOG="${catalog}"
    if [ "\$CATALOG" = "NO_FILE" ] || [ ! -s "\$CATALOG" ]; then
        CATALOG=\$(/home/user/miniconda3/envs/wes/bin/python3 -c "import stranger,os;print(os.path.join(os.path.dirname(stranger.__file__),'resources','variant_catalog_hg38.json'))")
    fi
    [ -s "\$CATALOG" ] || { echo "[ERROR] リピートカタログが見つかりません: \$CATALOG" >&2; exit 1; }

    # ── 性別解決 (サンプルシート > SEX_CHECK 推定 > female) ──
    SEX="${meta_sex}"
    SOURCE="samplesheet"
    if [ -z "\$SEX" ] && [ -s "${sex_check}" ] && [ "${sex_check}" != "NO_SEX_CHECK" ]; then
        INF=\$(awk -F'\\t' '\$1=="Inferred_sex"{print toupper(\$2)}' "${sex_check}" | head -1)
        CONF=\$(awk -F'\\t' '\$1=="Confidence"{print \$2}' "${sex_check}" | head -1)
        case "\$INF" in
            MALE)   SEX=male;   SOURCE="sex_check_inferred(MALE, \${CONF:-NA})" ;;
            FEMALE) SEX=female; SOURCE="sex_check_inferred(FEMALE, \${CONF:-NA})" ;;
        esac
    fi
    if [ -z "\$SEX" ]; then
        SEX=female
        SOURCE="default(female; 性別不明・推定不能)"
    fi
    printf 'used_sex=%s\\nsource=%s\\ncatalog=%s\\n' "\$SEX" "\$SOURCE" "\$(basename \$CATALOG)" > ${prefix}_expansion_hunter.sex.txt

    # ExpansionHunter v5 は output-prefix に非 ASCII を許さない
    SAFE_PREFIX=\$(echo "${prefix}" | sed 's/[^a-zA-Z0-9._-]/_/g')

    ${eh_bin} \\
        --reads ${bam} \\
        --reference ${fasta} \\
        --variant-catalog "\$CATALOG" \\
        --output-prefix \${SAFE_PREFIX}_expansion_hunter \\
        --sex \$SEX \\
        --threads ${task.cpus}

    if [ "\${SAFE_PREFIX}" != "${prefix}" ]; then
        for f in \${SAFE_PREFIX}_expansion_hunter.*; do
            mv "\$f" "${prefix}_expansion_hunter.\${f#\${SAFE_PREFIX}_expansion_hunter.}"
        done
        # リアライン BAM は "_realigned.bam" サフィックスで別名
        mv \${SAFE_PREFIX}_expansion_hunter_realigned.bam ${prefix}_expansion_hunter_realigned.bam
    fi

    # 出力実在チェック (空の VCF は解析不成立)
    [ -s ${prefix}_expansion_hunter.vcf ] || { echo "[ERROR] ExpansionHunter が VCF を出力しませんでした" >&2; exit 1; }
    N_REC=\$(grep -vc '^#' ${prefix}_expansion_hunter.vcf || true)
    [ "\$N_REC" -gt 0 ] || { echo "[ERROR] ExpansionHunter VCF にレコードがありません" >&2; exit 1; }

    ${bgzip} -c ${prefix}_expansion_hunter.vcf > ${prefix}_expansion_hunter.vcf.gz

    # REViewer 用: リアライン BAM をソート + index
    ${samtools} sort -@ ${task.cpus} -o ${prefix}_expansion_hunter.realigned.sorted.bam ${prefix}_expansion_hunter_realigned.bam
    ${samtools} index ${prefix}_expansion_hunter.realigned.sorted.bam
    rm -f ${prefix}_expansion_hunter_realigned.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        expansionhunter: \$(${eh_bin} --version 2>&1 | grep -oP 'v\\K[0-9.]+' || echo 'unknown')
        catalog: \$(basename \$CATALOG)
        sex_used: \$SEX
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_expansion_hunter.vcf.gz
    echo '{}' > ${prefix}_expansion_hunter.json
    touch ${prefix}_expansion_hunter.realigned.sorted.bam ${prefix}_expansion_hunter.realigned.sorted.bam.bai
    printf 'used_sex=female\\nsource=stub\\n' > ${prefix}_expansion_hunter.sex.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        expansionhunter: stub
    END_VERSIONS
    """
}
