/*
 * ClinCNV: 臨床向けCNV検出 (second opinion) + リファレンスパネル対応
 *
 * ステージ1 (COVERAGE): サンプルごとのカバレッジテーブル生成（並列実行）
 * ステージ2 (CALL): 全サンプルを統合したコホートベースのCNV検出
 *
 * v6.3改善: pre-computed multicov BEDファイルのリファレンスパネルを取り込み可能。
 *           100サンプルパネルでシングルトンでも高精度なCNV検出が可能。
 *
 * 公式推奨: 10例超で意味あり、40例推奨、同じkit/ほぼ同じdepth。
 * scoreG閾値: 30=感度寄り, 40=バランス(default), 50=バランス, 100=高特異度
 * GATK gCNVのsecond opinionとして使用。
 */

process CLINCNV_COVERAGE {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_wes'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  target_bed

    output:
    tuple val(meta), path("${prefix}.cov"), emit: cov
    path "gc_annotated.bed",                emit: gc_bed
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def has_targets = target_bed.name != 'NO_TARGET_BED' && target_bed.name != 'NO_INTERVALS'
    """
    # ステップ1: BED領域の作成または使用
    if [ "${has_targets}" = "true" ]; then
        # WESモード: ターゲットBEDを使用（最初の3カラムのみ抽出）
        awk 'OFS="\\t" {print \$1,\$2,\$3}' ${target_bed} > bins.bed
    else
        # WGSモード: ゲノム全体に1kbビンを作成
        bedtools makewindows -g ${fasta_fai} -w 1000 > bins.bed
    fi

    # ステップ2: BEDにGC含量を付加
    bedtools nuc -fi ${fasta} -bed bins.bed | \\
        awk 'BEGIN{OFS="\\t"} NR>1 {print \$1,\$2,\$3,\$5,"bin_"NR}' > gc_annotated.bed

    # ステップ3: samtools bedcovでサンプルごとのカバレッジを算出
    echo -e "#chr\\tstart\\tend\\t${prefix}" > ${prefix}.cov
    samtools bedcov bins.bed ${bam} -Q 3 | \\
        awk 'BEGIN{OFS="\\t"} {
            len = \$3 - \$2;
            avg = (len > 0) ? \$4 / len : 0;
            print \$1, \$2, \$3, avg
        }' >> ${prefix}.cov

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
        bedtools: \$(bedtools --version | sed 's/bedtools v//')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "#chr\\tstart\\tend\\t${prefix}" > ${prefix}.cov
    echo -e "chr1\\t0\\t1000\\t0.0\\tbin_1" > gc_annotated.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
        bedtools: stub
    END_VERSIONS
    """
}


process CLINCNV_CALL {
    tag "cohort_clincnv"
    label 'process_high'
    label 'conda_clincnv'
    publishDir "${params.outdir}/cnv/clincnv", mode: 'copy'

    input:
    val   sample_ids       // サンプルIDの順序付きリスト
    path  cov_files        // 全サンプルの.covファイル（ステージング済み）
    path  gc_bed           // COVERAGEステージからのGC付加BED
    val   clincnv_path     // ClinCNVインストールパス
    path  ref_panel_dir    // リファレンスパネルmulticov BEDディレクトリ (or NO_FILE)
    path  target_bed       // ターゲットBED (interval_list用)

    output:
    tuple val(meta), path("clincnv_results/"), emit: results
    path "clincnv_results/normal/**/*.tsv",     emit: cnv_calls, optional: true
    path "versions.yml",                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def n_samples = sample_ids.size()
    def sample_list = sample_ids.join(' ')
    meta = [id: 'clincnv_cohort']
    def has_ref_panel = ref_panel_dir.name != 'NO_FILE'
    def has_targets = target_bed.name != 'NO_TARGET_BED' && target_bed.name != 'NO_INTERVALS'
    """
    N_SAMPLES=${n_samples}
    SAMPLES=(${sample_list})
    HAS_REF_PANEL=${has_ref_panel}

    # ── ステップ1: BED領域の作成 ──
    if [ "${has_targets}" = "true" ]; then
        awk 'OFS="\\t" {print \$1,\$2,\$3}' ${target_bed} > target_bins.bed
    else
        # interval_listから座標を抽出
        if [ -f "${target_bed}" ] && file "${target_bed}" | grep -q "text"; then
            grep -v "^@" ${target_bed} | awk 'OFS="\\t" {split(\$1,a,":"); split(a[2],b,"-"); print a[1],b[1],b[2]}' > target_bins.bed 2>/dev/null || true
        fi
        # 空の場合はgc_bedから座標を取得
        if [ ! -s target_bins.bed ]; then
            awk 'OFS="\\t" {print \$1,\$2,\$3}' ${gc_bed} > target_bins.bed
        fi
    fi

    # ── ステップ2: リファレンスパネルの.multicov.bedまたは.covを読み込み ──
    REF_SAMPLE_COUNT=0
    # ── Leave-family-out: 解析検体・同一家系のPoNファイルを除外 ──
    # 名前正規化(記号除去+大文字化)し先頭の英字+数字ブロック=家系ルートで一致判定
    norm_root() { echo "\$1" | tr -d '._-' | tr '[:lower:]' '[:upper:]' | sed -E 's/^([A-Z]+[0-9]+).*/\\1/'; }
    EXCL_ROOTS=""
    for s in \${SAMPLES[@]}; do EXCL_ROOTS="\$EXCL_ROOTS \$(norm_root "\$s")"; done
    # 2026-09-07: 数字だけの検体名 (099) は PoN 名の末尾数字ブロックとも比較 (PoN に検体本人が別名で入っていた例がある)
    num_tail() { echo "\$1" | tr -d '._-' | sed -E 's/^.*[^0-9]//'; }
    EXCL_DIGITS=""
    for s in \${SAMPLES[@]}; do d=\$(echo "\$s" | tr -d '._-'); [[ "\$d" =~ ^[0-9]+\$ ]] && EXCL_DIGITS="\$EXCL_DIGITS \$d"; done
    is_excluded() {  # \$1=PoNサンプル名 → 家系ルート一致 or 末尾数字一致なら0
        local r=\$(norm_root "\$1") t=\$(num_tail "\$1")
        for er in \$EXCL_ROOTS; do [ "\$r" = "\$er" ] && return 0; done
        for ed in \$EXCL_DIGITS; do [ -n "\$t" ] && [ "\$t" = "\$ed" ] && return 0; done
        return 1
    }
    if [ "\$HAS_REF_PANEL" = "true" ]; then
        echo "INFO: リファレンスパネルファイルを変換中..." >&2
        # First try .multicov.bed files
        for mcbed in ${ref_panel_dir}/*.multicov.bed; do
            if [ -f "\$mcbed" ]; then
                basename=\$(basename "\$mcbed" .multicov.bed)
                if is_excluded "\$basename"; then
                    echo "INFO: PoN EXCLUSION (case/family match): \$basename" >&2
                    continue
                fi
                echo -e "#chr\\tstart\\tend\\t\${basename}" > \${basename}.cov
                awk 'BEGIN{OFS="\\t"} {
                    len = \$3 - \$2;
                    avg = (len > 0) ? \$4 / len : 0;
                    print \$1, \$2, \$3, avg
                }' "\$mcbed" >> \${basename}.cov
                REF_SAMPLE_COUNT=\$((REF_SAMPLE_COUNT + 1))
            fi
        done
        # Then try .cov files (already in correct format)
        if [ \$REF_SAMPLE_COUNT -eq 0 ]; then
            for covfile in ${ref_panel_dir}/*.cov; do
                if [ -f "\$covfile" ]; then
                    basename=\$(basename "\$covfile" .cov)
                    # Skip if it's the sample itself or same-family (leave-family-out)
                    if is_excluded "\$basename"; then
                        echo "INFO: PoN EXCLUSION (case/family match): \$basename" >&2
                        continue
                    fi
                    # .cov files: may have header (#chr) or not; ensure consistent format
                    if head -1 "\$covfile" | grep -q "^#"; then
                        cp "\$covfile" \${basename}.cov
                    else
                        echo -e "#chr\\tstart\\tend\\t\${basename}" > \${basename}.cov
                        cat "\$covfile" >> \${basename}.cov
                    fi
                    REF_SAMPLE_COUNT=\$((REF_SAMPLE_COUNT + 1))
                fi
            done
        fi
        echo "INFO: リファレンスパネル \$REF_SAMPLE_COUNT サンプルを変換完了" >&2
    fi

    # ── ステップ3: 個別.covファイルを単一カバレッジ行列に統合 ──
    # 解析対象サンプル
    FIRST_COV=\${SAMPLES[0]}.cov
    awk 'NR > 1 {OFS="\\t"; print \$1,\$2,\$3}' \$FIRST_COV > coords.tmp

    HEADER="#chr\\tstart\\tend"
    for name in \${SAMPLES[@]}; do
        HEADER="\${HEADER}\\t\${name}"
    done

    # リファレンスパネルサンプルも追加
    REF_NAMES=()
    if [ "\$HAS_REF_PANEL" = "true" ] && [ \$REF_SAMPLE_COUNT -gt 0 ]; then
        # Find all ref panel .cov files in work dir (already copied/converted)
        for refcov in *.cov; do
            basename=\$(basename "\$refcov" .cov)
            # Skip sample .cov files
            is_sample=false
            for s in \${SAMPLES[@]}; do
                if [ "\$basename" = "\$s" ]; then is_sample=true; break; fi
            done
            if [ "\$is_sample" = "true" ]; then continue; fi
            HEADER="\${HEADER}\\t\${basename}"
            REF_NAMES+=("\$basename")
        done
    fi

    echo -e "\$HEADER" > merged_normal.cov

    # 各サンプルからカバレッジ列（第4列）を抽出
    for name in \${SAMPLES[@]}; do
        awk 'NR > 1 {print \$4}' \${name}.cov > \${name}_col.tmp
    done

    # リファレンスパネルからも抽出
    if [ \${#REF_NAMES[@]} -gt 0 ]; then
        for name in \${REF_NAMES[@]}; do
            awk 'NR > 1 {print \$4}' \${name}.cov > \${name}_col.tmp
        done
    fi

    # 全列を結合
    ALL_COLS=""
    for name in \${SAMPLES[@]}; do
        ALL_COLS="\${ALL_COLS} \${name}_col.tmp"
    done
    for name in \${REF_NAMES[@]}; do
        ALL_COLS="\${ALL_COLS} \${name}_col.tmp"
    done
    paste coords.tmp \$ALL_COLS >> merged_normal.cov

    rm -f coords.tmp *_col.tmp

    TOTAL_IN_COV=\$((N_SAMPLES + REF_SAMPLE_COUNT))
    echo "INFO: ClinCNV実行 - 解析対象: \$N_SAMPLES, リファレンス: \$REF_SAMPLE_COUNT, 合計: \$TOTAL_IN_COV" >&2

    # ── ステップ4: ClinCNVを生殖細胞系列モードで実行 ──
    mkdir -p clincnv_results

    set +e
    # Determine number of neighbors for UMAP clustering (must be < total samples)
    UMAP_NEIGHBORS=\$(( TOTAL_IN_COV < 15 ? TOTAL_IN_COV - 1 : 15 ))
    if [ \$UMAP_NEIGHBORS -lt 2 ]; then UMAP_NEIGHBORS=2; fi

    Rscript ${clincnv_path}/clinCNV.R \\
        --normal \$(pwd)/merged_normal.cov \\
        --bed \$(pwd)/${gc_bed} \\
        --out \$(pwd)/clincnv_results \\
        --folderWithScript ${clincnv_path} \\
        --colNum 4 \\
        --numberOfThreads ${task.cpus} \\
        --hg38 \\
        --scoreG ${params.clincnv_scoreG ?: 40} \\
        --lengthG ${params.clincnv_lengthG ?: 3} \\
        --maxNumGermCNVs 10000 \\
        --minimumNumOfElemsInCluster \$UMAP_NEIGHBORS
    CLINCNV_EXIT=\$?
    set -e

    if [ \$CLINCNV_EXIT -ne 0 ]; then
        echo "警告: ClinCNVが終了コード\$CLINCNV_EXITで終了しました。出力が不完全な可能性があります。" >&2
    fi

    mkdir -p clincnv_results
    touch clincnv_results/.done

    # ── ステップ4b: ClinCNV post-filter (loglikelihood≥MIN_LL AND no_of_regions≥MIN_REG) ──
    MIN_LL=${params.clincnv_min_loglikelihood ?: 100}
    MIN_REG=${params.clincnv_min_regions ?: 5}
    if [ -d clincnv_results/normal ]; then
        for tsv in clincnv_results/normal/*/*.tsv; do
            if [ -f "\$tsv" ] && [ -s "\$tsv" ]; then
                BEFORE=\$(grep -v "^#" "\$tsv" | wc -l)
                awk -F'\\t' -v min_ll="\$MIN_LL" -v min_reg="\$MIN_REG" \\
                    '/^#/{print; next} {if (\$5+0 >= min_ll && \$6+0 >= min_reg) print}' \\
                    "\$tsv" > "\${tsv}.tmp" && mv "\${tsv}.tmp" "\$tsv"
                AFTER=\$(grep -v "^#" "\$tsv" | wc -l)
                echo "INFO: ClinCNV post-filter \$(basename \$tsv): \$BEFORE -> \$AFTER calls (loglikelihood>=\$MIN_LL, regions>=\$MIN_REG)" >&2
            fi
        done
    fi

    # ── ステップ5: リファレンスパネルのサンプル結果を除外（解析対象のみ残す） ──
    if [ -d clincnv_results/normal ] && [ \${#REF_NAMES[@]} -gt 0 ]; then
        for refname in \${REF_NAMES[@]}; do
            rm -f clincnv_results/normal/\${refname}*.tsv 2>/dev/null || true
        done
        echo "INFO: リファレンスパネルサンプルの結果ファイルを除外しました" >&2
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clincnv: \$(grep 'clincnvVersion' ${clincnv_path}/clinCNV.R | head -1 | sed 's/.*v//' | sed 's/".*//' || echo '1.19.1')
        ref_panel_size: \$REF_SAMPLE_COUNT
    END_VERSIONS
    """

    stub:
    meta = [id: 'clincnv_cohort']
    """
    mkdir -p clincnv_results
    touch clincnv_results/.done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clincnv: stub
    END_VERSIONS
    """
}
