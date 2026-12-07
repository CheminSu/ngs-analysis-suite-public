/*
 * GATK gCNV: Primary CNV caller (コホート + CASEモード対応)
 *
 * 3モード:
 *   1. COHORT: リファレンスパネルからモデル構築 → gcnv-model/ + ploidy-calls/ を保存
 *   2. CASE:   保存済みモデルを再利用 → 新サンプルのみ数分で完了
 *   3. Singleton fallback: パネルなし → DenoiseReadCounts + ModelSegments
 *
 * v6.4改善: CASEモード追加。2回目以降はモデル再利用で数分で完了。
 *
 * ベストプラクティス (GATK gCNV 論文 + 2025ベンチマーク):
 *   - QSフィルタ: DEL>=100, DUP>=50, HomDEL>=400
 *   - sample outlier: raw CNV>200 or QS>20 CNV>35 → poor quality
 */

process GATK_GCNV_COUNTS {
    tag "$meta.id"
    label 'process_medium'
    container 'broadinstitute/gatk:4.5.0.0'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  intervals
    path  segdup_bed

    output:
    tuple val(meta), path("${prefix}_counts.hdf5"),  emit: counts
    path "preprocessed_intervals.interval_list",      emit: preprocessed_intervals
    path "annotated_intervals.tsv",                   emit: annotated_intervals
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def has_intervals = intervals.name != 'NO_TARGET_BED' && intervals.name != 'NO_INTERVALS'
    def has_segdup = !segdup_bed.name.startsWith('NO_FILE')
    // CASEモード優先: 保存済みモデルが存在する場合は、モデル本体の intervals を使用。
    // GermlineCNVCaller(CASE) は --model gcnv-model 内の interval_list.tsv の
    // intervals を要求するため、ここで完全一致させないと exit 3 になる。
    // 優先順位:
    //   1. ${gcnv_saved_model_dir}/interval_list.tsv  (CASE mode: model gold)
    //   2. ${gcnv_model_dir}/gcnv-model/interval_list.tsv
    //   3. ${gcnv_model_dir}/filtered_intervals.interval_list
    //   4. ${gcnv_preprocessed_intervals} param
    //   5. PreprocessIntervals from target BED
    def saved_model = params.gcnv_saved_model_dir ?: ''
    def model_dir = params.gcnv_model_dir ?: ''
    def saved_model_tsv  = saved_model ? "${saved_model}/interval_list.tsv" : ''
    def nested_model_tsv = model_dir ? "${model_dir}/gcnv-model/interval_list.tsv" : ''
    def model_filtered   = model_dir ? "${model_dir}/filtered_intervals.interval_list" : ''
    def fallback_param   = params.gcnv_preprocessed_intervals ?: ''
    def model_tsv = (saved_model_tsv && new File(saved_model_tsv).exists()) ? saved_model_tsv
                   : (nested_model_tsv && new File(nested_model_tsv).exists()) ? nested_model_tsv
                   : ''
    def precomputed_picard = (model_filtered && new File(model_filtered).exists())
        ? model_filtered : fallback_param
    def has_model_tsv = model_tsv != ''
    def has_precomputed = precomputed_picard && new File(precomputed_picard).exists()
    def bin_length = has_intervals ? '0' : '1000'
    // Mappability track (Umap k100) → AnnotateIntervals/FilterIntervals so
    // low-mappability repeat intervals are excluded BEFORE calling (root-cause
    // fix for read-depth deletion artifacts). Empirical ALT-multimapping
    // artifacts that k100 misses are additionally caught downstream by the
    // post-process MAPQ filter + cnv_problematic_bed (-XL below).
    def map_track = params.containsKey('gcnv_mappability_track') ? (params.gcnv_mappability_track ?: '') : ''
    def has_map_track = map_track && new File(map_track).exists()
    def map_anno_arg = has_map_track ? "--mappability-track ${map_track}" : ''
    def min_map = params.containsKey('gcnv_minimum_mappability') ? params.gcnv_minimum_mappability : '0.9'
    def prob_bed = params.containsKey('cnv_problematic_bed') ? (params.cnv_problematic_bed ?: '') : ''
    def has_prob_bed = prob_bed && new File(prob_bed).exists()
    def padding = has_intervals ? '250' : '0'
    def interval_arg = has_intervals ? "-L ${intervals}" : ''
    def has_segdup_use = !segdup_bed.name.startsWith('NO_FILE')
    // segdup の扱い (GATK公式の落とし穴回避): 'annotate' では segdup を AnnotateIntervals の
    // covariate にし、ハード除外は ENCODE blacklist のみ。低MAPQ由来アーティファクトは
    // min-mappability(0.9)+後段MAPQ down-tier で抑制し、高mappability segdup 内の真CNVは残す。
    // 'exclude' は従来動作(segdup∪problematic を -XL でビンから除外)。
    def segdup_mode = params.containsKey('gcnv_segdup_mode') ? params.gcnv_segdup_mode : 'annotate'
    def encode_bl = params.containsKey('cnv_encode_blacklist') ? (params.cnv_encode_blacklist ?: '') : ''
    def has_encode = encode_bl && new File(encode_bl).exists()
    def emp_bl = params.containsKey('cnv_empirical_lowmapq_bed') ? (params.cnv_empirical_lowmapq_bed ?: '') : ''
    def has_emp = emp_bl && new File(emp_bl).exists()
    def seg_anno_arg = ''
    def exclude_arg = ''
    if (segdup_mode == 'exclude') {
        exclude_arg = (has_segdup_use ? "-XL ${segdup_bed}" : '') + (has_prob_bed ? " -XL ${prob_bed}" : '')
    } else {
        // annotate: segdup を注釈に。除外は「真アーティファクト」= 経験的低MAPQ ∪ ENCODE のみ。
        // (segdup≠低mappability。126/129偽DELは経験的低MAPQ層で捕捉されるため再燃しない)
        // AnnotateIntervals はトラックにランダムアクセス(=索引)を要求するため、ソート済み
        // ローカルコピー segdup_sorted.bed を索引付きで使う。
        seg_anno_arg = has_segdup_use ? "--segmental-duplication-track segdup_sorted.bed" : ''
        exclude_arg = (has_emp ? "-XL ${emp_bl}" : '') + (has_encode ? ' -XL encode_blacklist.bed' : '')
    }
    def prep_encode = (segdup_mode != 'exclude' && has_encode) \
        ? "zcat -f ${encode_bl} | cut -f1-3 | grep -v '^#' > encode_blacklist.bed" \
        : "true"
    // segdup トラックをソート+索引化 (GATK: 'must support random access ... index it')
    def prep_segdup = "true"
    if ( segdup_mode != 'exclude' && has_segdup_use ) {
        prep_segdup = "zcat -f ${segdup_bed} | grep -v '^#' | cut -f1-3 | sort -k1,1 -k2,2n > segdup_sorted.bed\n    gatk IndexFeatureFile -I segdup_sorted.bed"
    }
    """
    # segdup='annotate' モード: ENCODE blacklist を -XL 用 .bed に展開（segdupは除外しない）
    ${prep_encode}

    # segdup トラックをソート+索引化（AnnotateIntervals のランダムアクセス要件を満たす）
    ${prep_segdup}

    if [ -n "${model_tsv}" ] && [ -f "${model_tsv}" ]; then
        # Convert gcnv-model/interval_list.tsv (4-col GATK format) to Picard
        # interval_list so CollectReadCounts emits exactly the bins the model
        # was trained on (CASE mode requires byte-for-byte interval match).
        echo "INFO: using saved gCNV model intervals: ${model_tsv}" >&2
        # Copy SAM-style header lines verbatim from the fasta dict, then emit
        # one CONTIG\\tSTART\\tEND\\t+\\t. row per non-header/non-CONTIG line.
        awk 'BEGIN{OFS="\\t"}
             /^@/ {print; next}
             /^CONTIG/ {next}
             {print \$1, \$2, \$3, "+", "."}' "${model_tsv}" > preprocessed_intervals.interval_list
    elif [ -n "${precomputed_picard}" ] && [ -f "${precomputed_picard}" ]; then
        # Use pre-computed Picard interval_list (filtered_intervals from PoN)
        echo "INFO: using precomputed Picard intervals: ${precomputed_picard}" >&2
        cp "${precomputed_picard}" preprocessed_intervals.interval_list
    else
        gatk PreprocessIntervals \\
            -R ${fasta} \\
            ${interval_arg} \\
            ${exclude_arg} \\
            --bin-length ${bin_length} \\
            --padding ${padding} \\
            --interval-merging-rule OVERLAPPING_ONLY \\
            -O preprocessed_intervals.interval_list
    fi

    gatk AnnotateIntervals \\
        -R ${fasta} \\
        -L preprocessed_intervals.interval_list \\
        ${map_anno_arg} \\
        ${seg_anno_arg} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        -O annotated_intervals.tsv

    gatk CollectReadCounts \\
        -I ${bam} \\
        -R ${fasta} \\
        -L preprocessed_intervals.interval_list \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --format HDF5 \\
        -O ${prefix}_counts.hdf5

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_counts.hdf5 preprocessed_intervals.interval_list annotated_intervals.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
    END_VERSIONS
    """
}


process GATK_GCNV_COHORT {
    tag "cohort_gcnv"
    label 'process_high'
    container 'broadinstitute/gatk:4.5.0.0'
    containerOptions '--env THEANO_FLAGS=base_compiledir=/tmp/theano_compile --env HOME=/tmp'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/cnv/gatk_gcnv", mode: 'copy'
    // モデルを永続保存（次回CASEモードで再利用）
    publishDir "${params.gcnv_model_dir ?: params.outdir + '/cnv/gatk_gcnv/saved_model'}", mode: 'copy', pattern: 'gcnv-model/**'
    publishDir "${params.gcnv_model_dir ?: params.outdir + '/cnv/gatk_gcnv/saved_model'}", mode: 'copy', pattern: 'ploidy-calls/**'
    publishDir "${params.gcnv_model_dir ?: params.outdir + '/cnv/gatk_gcnv/saved_model'}", mode: 'copy', pattern: 'ploidy-model/**'
    publishDir "${params.gcnv_model_dir ?: params.outdir + '/cnv/gatk_gcnv/saved_model'}", mode: 'copy', pattern: 'filtered_intervals.interval_list'

    input:
    val   sample_ids
    path  counts
    path  preprocessed_intervals
    path  annotated_intervals
    path  fasta
    path  fasta_fai
    path  fasta_dict
    path  ploidy_priors
    path  ref_panel_counts         // リファレンスパネルHDF5ディレクトリ (or NO_FILE)
    path  saved_model              // 保存済みgcnv-modelディレクトリ (or NO_FILE) → CASEモード
    path  saved_ploidy             // 保存済みploidy-callsディレクトリ (or NO_FILE) → CASEモード

    output:
    path "*_gcnv_segments.vcf.gz",          emit: vcfs
    path "*_gcnv_segments.vcf.gz.tbi",      emit: vcf_tbi, optional: true
    path "*_gcnv_denoised_cr.tsv",          emit: denoised_cr, optional: true
    path "*.denoisedCR.tsv",                emit: denoised_cr_singleton, optional: true
    path "*_gcnv_qc.tsv",                   emit: qc, optional: true
    path "gcnv-model/**",                   emit: model, optional: true
    path "ploidy-calls/**",                 emit: ploidy, optional: true
    path "ploidy-model/**",                emit: ploidy_model, optional: true
    path "filtered_intervals.interval_list", emit: filtered_intervals, optional: true
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def n_samples = sample_ids.size()
    def sample_list = sample_ids.join(' ')
    def qs_del_threshold = params.gcnv_qs_del ?: 100
    def qs_dup_threshold = params.gcnv_qs_dup ?: 50
    def min_exons = params.gcnv_min_exons ?: 3
    def has_ref_panel = !ref_panel_counts.name.startsWith('NO_FILE')
    def has_saved_model = !saved_model.name.startsWith('NO_FILE')
    def has_saved_ploidy = !saved_ploidy.name.startsWith('NO_FILE')
    // FilterIntervals minimum mappability — only effective when annotated_intervals
    // carries a MAPPABILITY column (i.e. AnnotateIntervals was run with the Umap
    // --mappability-track). Excludes low-mappability bins from the PoN model.
    def min_map = params.containsKey('gcnv_minimum_mappability') ? params.gcnv_minimum_mappability : '0.9'
    """
    N_SAMPLES=${n_samples}
    SAMPLES=(${sample_list})
    HAS_REF_PANEL=${has_ref_panel}
    HAS_SAVED_MODEL=${has_saved_model}
    HAS_SAVED_PLOIDY=${has_saved_ploidy}

    # Nextflowステージング問題回避: gcnv-modelが欠落する場合にシンボリックリンクを作成
    if [ "\$HAS_SAVED_MODEL" = "true" ] && [ ! -d "${saved_model}" ]; then
        ln -sf "${saved_model.toRealPath()}" "${saved_model.name}"
        echo "INFO: gcnv-model symlink created: ${saved_model.name} -> ${saved_model.toRealPath()}" >&2
    fi

    # ── リファレンスパネルのHDF5を列挙 ──
    REF_COUNT_ARGS=""
    REF_SAMPLE_IDS=()
    if [ "\$HAS_REF_PANEL" = "true" ]; then
        for hdf in ${ref_panel_counts}/*.counts.hdf5; do
            if [ -f "\$hdf" ]; then
                REF_COUNT_ARGS="\${REF_COUNT_ARGS} -I \$hdf"
                basename=\$(basename "\$hdf" .counts.hdf5)
                REF_SAMPLE_IDS+=("\$basename")
            fi
        done
        echo "INFO: リファレンスパネル \${#REF_SAMPLE_IDS[@]} サンプルを検出" >&2
    fi

    # ── Sample name dedup ──
    # When the case set contains multiple counts HDF5s derived from the same
    # BAM (e.g. joint_dv_counts.hdf5 + joint_gatk_counts.hdf5 — both are the
    # same CTRL_K1 BAM, just labeled by SNV caller), they share an internal
    # sample_name. gCNV's case-mode python kernel raises
    # SampleAlreadyInCollectionException on the duplicate. Patch each HDF5
    # in-place to a unique sample_name based on the file basename before
    # passing to GATK.
    SAMPLE_COUNT_ARGS=""
    for name in \${SAMPLES[@]}; do
        HDF=\${name}_counts.hdf5
        if [ -f "\$HDF" ]; then
            python3 - "\$HDF" "\$name" <<'PY' 2>/dev/null || true
import sys, h5py
path, label = sys.argv[1], sys.argv[2]
with h5py.File(path, 'r+') as h:
    if '/sample_metadata/sample_name' in h:
        cur = h['/sample_metadata/sample_name'][()]
        # Force unique name = label (e.g., joint_dv, joint_gatk)
        del h['/sample_metadata/sample_name']
        h.create_dataset('/sample_metadata/sample_name',
                         data=[label.encode()])
PY
        fi
        SAMPLE_COUNT_ARGS="\${SAMPLE_COUNT_ARGS} -I \${HDF}"
    done

    ALL_COUNT_ARGS="\${SAMPLE_COUNT_ARGS} \${REF_COUNT_ARGS}"
    TOTAL_SAMPLES=\$((N_SAMPLES + \${#REF_SAMPLE_IDS[@]}))

    # ═══════════════════════════════════════════════════════════════════
    # CASEモード: 保存済みモデルがある場合 (数分で完了)
    # ═══════════════════════════════════════════════════════════════════
    if [ "\$HAS_SAVED_MODEL" = "true" ] && [ "\$HAS_SAVED_PLOIDY" = "true" ]; then
        echo "INFO: CASEモードで実行 (保存済みモデル再利用、解析対象: \$N_SAMPLES サンプル)" >&2

        # Step 1: DetermineGermlineContigPloidy for new sample(s)
        # Check if ploidy-model exists (saved from COHORT mode).
        # NOTE: \${saved_ploidy} stringifies to the staged basename ("ploidy-calls"),
        # so dirname would return ".". Use the original real path on disk so we
        # find the sibling ploidy-model/ directory in the saved model location.
        PLOIDY_MODEL_DIR=\$(dirname "${saved_ploidy.toRealPath()}")/ploidy-model
        if [ -d "\${PLOIDY_MODEL_DIR}" ]; then
            echo "INFO: ploidy-model found, running CASE mode ploidy determination" >&2
            # GATK 4.5+: --model指定でCASEモード自動判別
            gatk DetermineGermlineContigPloidy \\
                \${SAMPLE_COUNT_ARGS} \\
                --model \${PLOIDY_MODEL_DIR} \\
                --output . \\
                --output-prefix ploidy_case
            PLOIDY_CALLS=ploidy_case-calls
        else
            echo "INFO: ploidy-model not found, running COHORT ploidy with ref panel + new samples" >&2

            # Filter intervals to only include contigs in ploidy priors
            gatk FilterIntervals \\
                -L ${preprocessed_intervals} \\
                --annotated-intervals ${annotated_intervals} \\
                \${ALL_COUNT_ARGS} \\
                --minimum-mappability ${min_map} \\
                --interval-merging-rule OVERLAPPING_ONLY \\
                -O filtered_intervals_all.interval_list

            grep "^@" filtered_intervals_all.interval_list > filtered_intervals_ploidy.interval_list
            tail -n +2 ${ploidy_priors} | cut -f1 > allowed_contigs_ploidy.txt
            grep -v "^@" filtered_intervals_all.interval_list | grep -wFf allowed_contigs_ploidy.txt >> filtered_intervals_ploidy.interval_list

            gatk DetermineGermlineContigPloidy \\
                -L filtered_intervals_ploidy.interval_list \\
                --interval-merging-rule OVERLAPPING_ONLY \\
                \${ALL_COUNT_ARGS} \\
                --contig-ploidy-priors ${ploidy_priors} \\
                --output . \\
                --output-prefix ploidy_case
            PLOIDY_CALLS=ploidy_case-calls
            # Save ploidy-model for future CASE runs
            if [ -d "ploidy_case-model" ]; then
                cp -r ploidy_case-model \${PLOIDY_MODEL_DIR} 2>/dev/null || true
                echo "INFO: ploidy-model saved for future CASE runs" >&2
            fi
        fi

        # Step 2: GermlineCNVCaller CASEモード
        gatk GermlineCNVCaller \\
            --run-mode CASE \\
            \${SAMPLE_COUNT_ARGS} \\
            --contig-ploidy-calls \${PLOIDY_CALLS} \\
            --model ${saved_model} \\
            --output . \\
            --output-prefix gcnv_case

        for i in \$(seq 0 \$((N_SAMPLES - 1))); do
            SAMPLE_NAME=\${SAMPLES[\$i]}

            gatk PostprocessGermlineCNVCalls \\
                --calls-shard-path gcnv_case-calls \\
                --model-shard-path ${saved_model} \\
                --contig-ploidy-calls \${PLOIDY_CALLS} \\
                --sample-index \$i \\
                --output-genotyped-segments \${SAMPLE_NAME}_gcnv_raw.vcf.gz \\
                --output-genotyped-intervals \${SAMPLE_NAME}_gcnv_intervals.vcf.gz \\
                --output-denoised-copy-ratios \${SAMPLE_NAME}_gcnv_denoised_cr.tsv

            python3 /home/user/NGS/scripts/gcnv_qs_filter.py \\
                --input \${SAMPLE_NAME}_gcnv_raw.vcf.gz \\
                --output \${SAMPLE_NAME}_gcnv_segments.vcf.gz \\
                --qc-output \${SAMPLE_NAME}_gcnv_qc.tsv \\
                --sample \${SAMPLE_NAME} \\
                --qs-del ${qs_del_threshold} --qs-dup ${qs_dup_threshold} \\
                --min-exons ${min_exons} --ref-panel-size \${#REF_SAMPLE_IDS[@]}
        done

    # ═══════════════════════════════════════════════════════════════════
    # COHORTモード: モデル構築 + 保存 (初回のみ、数時間)
    # ═══════════════════════════════════════════════════════════════════
    elif [ \$TOTAL_SAMPLES -ge 2 ]; then
        echo "INFO: COHORTモードで実行 (モデル構築+保存, 解析: \$N_SAMPLES, リファレンス: \${#REF_SAMPLE_IDS[@]}, 合計: \$TOTAL_SAMPLES)" >&2

        gatk FilterIntervals \\
            -L ${preprocessed_intervals} \\
            --annotated-intervals ${annotated_intervals} \\
            \${ALL_COUNT_ARGS} \\
            --minimum-mappability ${min_map} \\
            --interval-merging-rule OVERLAPPING_ONLY \\
            -O filtered_intervals_all.interval_list

        grep "^@" filtered_intervals_all.interval_list > filtered_intervals.interval_list
        tail -n +2 ${ploidy_priors} | cut -f1 > allowed_contigs.txt
        grep -v "^@" filtered_intervals_all.interval_list | grep -wFf allowed_contigs.txt >> filtered_intervals.interval_list

        gatk DetermineGermlineContigPloidy \\
            -L filtered_intervals.interval_list \\
            --interval-merging-rule OVERLAPPING_ONLY \\
            \${ALL_COUNT_ARGS} \\
            --contig-ploidy-priors ${ploidy_priors} \\
            --output . \\
            --output-prefix ploidy

        # COHORTモード
        gatk GermlineCNVCaller \\
            --run-mode COHORT \\
            -L filtered_intervals.interval_list \\
            --interval-merging-rule OVERLAPPING_ONLY \\
            \${ALL_COUNT_ARGS} \\
            --contig-ploidy-calls ploidy-calls \\
            --annotated-intervals ${annotated_intervals} \\
            --output . \\
            --output-prefix gcnv

        # Rename ploidy-model for future CASE mode runs
        if [ -d "ploidy-model" ]; then
            echo "INFO: ploidy-model/ saved for future CASE mode" >&2
        fi
        echo "INFO: モデル保存完了 → gcnv-model/, ploidy-calls/, ploidy-model/" >&2

        for i in \$(seq 0 \$((N_SAMPLES - 1))); do
            SAMPLE_NAME=\${SAMPLES[\$i]}

            gatk PostprocessGermlineCNVCalls \\
                --calls-shard-path gcnv-calls \\
                --model-shard-path gcnv-model \\
                --contig-ploidy-calls ploidy-calls \\
                --sample-index \$i \\
                --output-genotyped-segments \${SAMPLE_NAME}_gcnv_raw.vcf.gz \\
                --output-genotyped-intervals \${SAMPLE_NAME}_gcnv_intervals.vcf.gz \\
                --output-denoised-copy-ratios \${SAMPLE_NAME}_gcnv_denoised_cr.tsv

            python3 /home/user/NGS/scripts/gcnv_qs_filter.py \\
                --input \${SAMPLE_NAME}_gcnv_raw.vcf.gz \\
                --output \${SAMPLE_NAME}_gcnv_segments.vcf.gz \\
                --qc-output \${SAMPLE_NAME}_gcnv_qc.tsv \\
                --sample \${SAMPLE_NAME} \\
                --qs-del ${qs_del_threshold} --qs-dup ${qs_dup_threshold} \\
                --min-exons ${min_exons} --ref-panel-size \${#REF_SAMPLE_IDS[@]}
        done

    # ═══════════════════════════════════════════════════════════════════
    # Singleton fallback: パネルなし
    # ═══════════════════════════════════════════════════════════════════
    else
        echo "INFO: Singleton fallback (DenoiseReadCounts + ModelSegments)" >&2
        SAMPLE_NAME=\${SAMPLES[0]}

        gatk DenoiseReadCounts \\
            -I \${SAMPLE_NAME}_counts.hdf5 \\
            --standardized-copy-ratios \${SAMPLE_NAME}.standardizedCR.tsv \\
            --denoised-copy-ratios \${SAMPLE_NAME}.denoisedCR.tsv

        gatk ModelSegments \\
            --denoised-copy-ratios \${SAMPLE_NAME}.denoisedCR.tsv \\
            --output . --output-prefix \${SAMPLE_NAME}

        gatk CallCopyRatioSegments \\
            -I \${SAMPLE_NAME}.cr.seg \\
            -O \${SAMPLE_NAME}.called.seg

        python3 /home/user/NGS/scripts/gcnv_singleton_to_vcf.py \\
            --input \${SAMPLE_NAME}.called.seg \\
            --output \${SAMPLE_NAME}_gcnv_segments.vcf.gz \\
            --qc-output \${SAMPLE_NAME}_gcnv_qc.tsv \\
            --sample \${SAMPLE_NAME}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: \$(gatk --version 2>&1 | grep 'GATK' | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    """
    for name in ${sample_ids.join(' ')}; do
        echo "" | gzip > \${name}_gcnv_segments.vcf.gz
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk: stub
    END_VERSIONS
    """
}
