/*
 * CNV解析サブワークフロー: ステップ 10, 12, 12a-12d
 * CNVkit + GATK gCNV + ClinCNV + ExomeDepth + Excavator2 → CNV Ensemble → ClassifyCNV
 * 各CNVコーラーは並列実行し、アンサンブルで結果を統合する。
 *
 * WES/WGSモード: target_bed により各ツールのモードを制御。
 * target_bed 指定時(WES): CNVkit は --method hybrid、GATK gCNV はターゲット区間を使用。
 * target_bed 未指定時(WGS): 1000bpビンまたはゲノム全体ビンで動作。
 *
 * v6.2 改善:
 *   - CNVkit: Panel of Normals (PoN) 参照をサポート → 偽陽性を大幅削減
 *   - GATK gCNV: セグメンタル重複領域を除外 → マッピング品質の低い領域のノイズ低減
 *   - CNV Ensemble: 最小サイズフィルタ（1kb未満除外）+ 品質スコア追加
 *   - Excavator2: 認識対象に追加（ensemble統合）
 */

include { CNVKIT        } from '../modules/local/cnvkit'
include { GATK_GCNV_COUNTS } from '../modules/local/gatk_gcnv'
include { GATK_GCNV_COHORT } from '../modules/local/gatk_gcnv'
include { GATK_GCNV_CASE_SCATTERED } from '../modules/local/gatk_gcnv_case_scattered'
include { CLINCNV_COVERAGE } from '../modules/local/clincnv'
include { CLINCNV_CALL     } from '../modules/local/clincnv'
include { EXOMEDEPTH    } from '../modules/local/exomedepth'
include { EXCAVATOR2    } from '../modules/local/excavator2'
include { XHMM          } from '../modules/local/xhmm'
include { CNV_ENSEMBLE  } from '../modules/local/cnv_ensemble'
include { CLASSIFYCNV                      } from '../modules/local/classifycnv'
include { CLASSIFYCNV as CLASSIFYCNV_CNVKIT } from '../modules/local/classifycnv'
include { ANNOTSV as ANNOTSV_CNVKIT    } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_GCNV      } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_CLINCNV   } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_EXOMEDEPTH } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_ENSEMBLE    } from '../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_EXCAVATOR2  } from '../modules/local/annotsv'
include { CNV_SV_POPULATION_AF           } from '../modules/local/cnv_sv_population_af'
include { CNV_POSTPROCESS_REFINE         } from '../modules/local/cnv_postprocess_refine'
include { CNV_TARGET_QC                  } from '../modules/local/cnv_target_qc'
include { CNV_RARE_IMPACTFUL_FILTER      } from '../modules/local/cnv_rare_impactful_filter'
include { CNV_NOTABLE_REPORT             } from '../modules/local/cnv_notable_report'
include { CNV_IGV_SESSION               } from '../modules/local/cnv_igv_session'

workflow CNV_ANALYSIS {
    take:
    bam_bai    // チャネル: [ val(meta), bam, bai ]
    fasta      // パス: リファレンスFASTA
    fasta_fai  // パス: リファレンスFASTAインデックス
    fasta_dict // パス: リファレンス配列辞書
    target_bed // パス: WESターゲットBED（またはNO_TARGET_BEDプレースホルダー）

    main:
    ch_versions = Channel.empty()
    ch_cnv_vcfs = Channel.empty()

    // ツールごとのターゲットBED解決（ツール固有設定 > 共通target_bed）
    def cnvkit_bed = params.cnvkit_target_bed ? file(params.cnvkit_target_bed) : target_bed
    def gcnv_intervals = params.gcnv_intervals_bed ? file(params.gcnv_intervals_bed) : target_bed

    // CNVkit Panel of Normals: 利用可能な場合はPoNリファレンスを使用
    def cnvkit_pon = params.cnvkit_pon_reference ? file(params.cnvkit_pon_reference) : file('NO_FILE')

    // セグメンタル重複BED: GATK gCNVでの偽陽性低減
    def segdup = params.segdup_bed ? file(params.segdup_bed) : file('NO_FILE')

    // gCNV リファレンスパネル: pre-computed HDF5カウントファイルのディレクトリ
    def gcnv_ref_panel = params.gcnv_ref_panel_dir ? file(params.gcnv_ref_panel_dir) : file('NO_FILE')

    // ClinCNV リファレンスパネル: pre-computed multicov BEDファイルのディレクトリ
    def clincnv_ref_panel = params.clincnv_ref_panel_dir ? file(params.clincnv_ref_panel_dir) : file('NO_FILE')

    // ステップ10: CNVkit（並列、PoNサポート付き）
    ch_cnvkit_cns = Channel.empty()
    if ( params.run_cnvkit ) {
        CNVKIT( bam_bai, fasta, cnvkit_bed, cnvkit_pon )
        ch_versions = ch_versions.mix( CNVKIT.out.versions )
        ch_cnvkit_cns = CNVKIT.out.call.map { meta, cns -> [ meta, cns ] }
        ch_cnv_vcfs = ch_cnv_vcfs.mix( ch_cnvkit_cns )

        if ( params.run_annotsv ) {
            ANNOTSV_CNVKIT( ch_cnvkit_cns, 'cnvkit' )
        }

        // ClassifyCNV on individual CNVkit results (ACMG/ClinGen classification)
        if ( params.run_classifycnv ) {
            CLASSIFYCNV_CNVKIT( CNVKIT.out.cnv_bed )
            ch_versions = ch_versions.mix( CLASSIFYCNV_CNVKIT.out.versions )
        }
    }

    // ステップ12: GATK gCNV（2段階: サンプルごとのカウント → コホート検出）
    // gcnv_seg_vcfs: COHORT/scattered-CASE どちらのパスでも「segment VCFファイル群」を
    //   出す統一チャネル。下流(denoised_cr導出/レポート/IGV)はこれを参照する。
    if ( params.run_gatk_gcnv ) {
        // SCATTERED モデル(mappability/低MAPQ-aware 再構築PoN)が指定されていれば
        // CASEをシャードループで実行(既存COUNTS+COHORTパスは未設定時=従来どおり)。
        def use_scattered = params.containsKey('gcnv_scattered_model_dir') &&
            params.gcnv_scattered_model_dir &&
            new File("${params.gcnv_scattered_model_dir}/filtered_intervals.interval_list").exists()

        if ( use_scattered ) {
            // 全メンバー(singleton=1, trio=proband/mother/father)それぞれCASEで実行
            // (trio de novo CNV のため母父も必要)。プロセスはサンプル毎に並列実行。
            GATK_GCNV_CASE_SCATTERED(
                bam_bai, fasta, fasta_fai, fasta_dict,
                params.gcnv_scattered_model_dir
            )
            ch_versions = ch_versions.mix( GATK_GCNV_CASE_SCATTERED.out.versions )
            gcnv_seg_vcfs = GATK_GCNV_CASE_SCATTERED.out.vcf.map { meta, vcf -> vcf }
        } else {
            // ステージ1: サンプルごとのリードカウント収集（並列）+ SegDup除外
            GATK_GCNV_COUNTS( bam_bai, fasta, fasta_fai, fasta_dict, gcnv_intervals, segdup )
            ch_versions = ch_versions.mix( GATK_GCNV_COUNTS.out.versions )

            // IDとファイルの一貫した順序を保証するためソートして収集
            ch_gcnv_collected = GATK_GCNV_COUNTS.out.counts
                .toSortedList { a, b -> a[0].id <=> b[0].id }

            ch_sample_ids    = ch_gcnv_collected.map { list -> list.collect { it[0].id } }
            ch_counts_sorted = ch_gcnv_collected.map { list -> list.collect { it[1] } }

            // ステージ2: コホート結合検出（プロイディ事前確率 + リファレンスパネルを渡す）
            def gcnv_priors = file(params.gcnv_ploidy_priors)
            def saved_model  = params.gcnv_saved_model_dir  ? file(params.gcnv_saved_model_dir)  : file('NO_FILE')
            def saved_ploidy = params.gcnv_saved_ploidy_dir ? file(params.gcnv_saved_ploidy_dir) : file('NO_FILE')
            GATK_GCNV_COHORT(
                ch_sample_ids,
                ch_counts_sorted,
                GATK_GCNV_COUNTS.out.preprocessed_intervals.first(),
                GATK_GCNV_COUNTS.out.annotated_intervals.first(),
                fasta,
                fasta_fai,
                fasta_dict,
                gcnv_priors,
                gcnv_ref_panel,
                saved_model, saved_ploidy
            )
            ch_versions = ch_versions.mix( GATK_GCNV_COHORT.out.versions )
            gcnv_seg_vcfs = GATK_GCNV_COHORT.out.vcfs.flatten()
        }

        // 出力VCFをサンプルごとのタプルに再マッピング
        ch_gcnv_vcfs = gcnv_seg_vcfs
            .map { vcf ->
                def sample_id = vcf.name.replaceAll('_gcnv_segments\\.vcf\\.gz$', '')
                def meta = [id: sample_id]
                [ meta, vcf ]
            }
        ch_cnv_vcfs = ch_cnv_vcfs.mix( ch_gcnv_vcfs )

        if ( params.run_annotsv ) {
            ANNOTSV_GCNV( ch_gcnv_vcfs, 'gatk_gcnv' )
        }
    }

    // ステップ12a: ClinCNV（2段階: サンプルごとのカバレッジ → コホート検出）
    if ( params.run_clincnv ) {
        // ステージ1: サンプルごとのカバレッジテーブル生成（並列）
        CLINCNV_COVERAGE( bam_bai, fasta, fasta_fai, target_bed )
        ch_versions = ch_versions.mix( CLINCNV_COVERAGE.out.versions )

        // 一貫した順序を保証するためソートして収集
        ch_clincnv_collected = CLINCNV_COVERAGE.out.cov
            .toSortedList { a, b -> a[0].id <=> b[0].id }

        ch_clincnv_ids  = ch_clincnv_collected.map { list -> list.collect { it[0].id } }
        ch_clincnv_covs = ch_clincnv_collected.map { list -> list.collect { it[1] } }

        // ステージ2: コホートCNV検出（リファレンスパネル付き）
        CLINCNV_CALL(
            ch_clincnv_ids,
            ch_clincnv_covs,
            CLINCNV_COVERAGE.out.gc_bed.first(),
            params.clincnv_path,
            clincnv_ref_panel,
            target_bed
        )
        ch_versions = ch_versions.mix( CLINCNV_CALL.out.versions )

        // ClinCNVはresults/normal/にサンプルごとのTSVファイルを出力
        ch_clincnv_tsv = CLINCNV_CALL.out.cnv_calls
            .flatten()
            .filter { it.size() > 0 }
            .map { tsv ->
                def sample_id = tsv.name.replaceAll('_CNVs\\.tsv$', '').replaceAll('\\.tsv$', '')
                def meta_item = [id: sample_id]
                [ meta_item, tsv ]
            }
        // ClinCNV TSV → Ensemble統合（TSVはcnv_ensembleモジュールでパース対応）
        ch_cnv_vcfs = ch_cnv_vcfs.mix( ch_clincnv_tsv )

        if ( params.run_annotsv ) {
            // AnnotSVはVCF入力を期待するため、ClinCNVのTSV出力では実行しない
            // ANNOTSV_CLINCNV( ch_clincnv_tsv, 'clincnv' )
        }
    }

    // ステップ12c: ExomeDepth（WES特化、並列）
    if ( params.run_exomedepth ) {
        ch_exomedepth_ref = params.exomedepth_ref_counts ? file(params.exomedepth_ref_counts) : file('NO_FILE')
        EXOMEDEPTH( bam_bai, fasta, fasta_fai, target_bed, ch_exomedepth_ref )
        ch_versions = ch_versions.mix( EXOMEDEPTH.out.versions )
        ch_cnv_vcfs = ch_cnv_vcfs.mix( EXOMEDEPTH.out.vcf )

        if ( params.run_annotsv ) {
            ANNOTSV_EXOMEDEPTH( EXOMEDEPTH.out.vcf, 'exomedepth' )
        }
    }

    // ステップ12c2: Excavator2（WES特化、並列）
    if ( params.run_excavator2 ) {
        EXCAVATOR2( bam_bai, fasta, fasta_fai, target_bed )
        ch_versions = ch_versions.mix( EXCAVATOR2.out.versions )
        ch_cnv_vcfs = ch_cnv_vcfs.mix( EXCAVATOR2.out.vcf )

        if ( params.run_annotsv ) {
            ANNOTSV_EXCAVATOR2( EXCAVATOR2.out.vcf, 'excavator2' )
        }
    }

    // ステップ12c3: xHMM（PCA + HMM、PoN必須）
    if ( params.run_xhmm && params.xhmm_pon_depth_matrix ) {
        def xhmm_pon = file(params.xhmm_pon_depth_matrix)
        def xhmm_panel_bed = (params.gene_panel_dir && params.gene_panel)
            ? file("${params.gene_panel_dir}/combined_panel_genes.bed")
            : file('NO_FILE')
        def xhmm_intervals = params.target_interval_list ? file(params.target_interval_list) : target_bed
        XHMM( bam_bai, fasta, fasta_fai, fasta_dict, xhmm_intervals, xhmm_pon, xhmm_panel_bed )
        ch_versions = ch_versions.mix( XHMM.out.versions )
        ch_cnv_vcfs = ch_cnv_vcfs.mix( XHMM.out.vcf )
    }

    // ステップ12d: CNVアンサンブル（2つ以上のコーラーの結果を統合）
    if ( params.run_cnv_ensemble ) {
        // サンプルごとの全CNV VCFを収集して統合
        ch_ensemble_input = ch_cnv_vcfs
            .map { meta, vcf -> vcf }
            .collect()
            .map { vcfs ->
                def meta = [id: 'cnv_ensemble']
                [ meta, vcfs ]
            }

        CNV_ENSEMBLE( ch_ensemble_input )
        ch_versions = ch_versions.mix( CNV_ENSEMBLE.out.versions )

        if ( params.run_annotsv ) {
            ANNOTSV_ENSEMBLE( CNV_ENSEMBLE.out.vcf, 'cnv_ensemble' )

            // ステップ12d2: gnomAD-SV / ToMMo JCNV 集団頻度アノテーション
            // 入力: AnnotSV TSV + ensemble BED → 出力: cnv_ensemble_final.tsv + annotsv_pop_af.tsv
            // Note: tommo_jcnv_vcf is the ORIGINAL VCF (correct CN1=DEL / CN3..CN5=DUP frequencies);
            //       tommo_jcnv_bed is a misleading legacy file (col5 = CN2 ref freq) — kept as fallback.
            // Each optional input needs a UNIQUE NO_FILE_* name to avoid Nextflow
            // input-staging collisions ("multiple input files for each of the
            // following file names: NO_FILE"). The module checks name.startsWith('NO_FILE').
            def gnomad_sv = params.gnomad_sv_bed ? file(params.gnomad_sv_bed) : file('NO_FILE_gnomad_sv')
            def gnomad_sv_tbi = params.gnomad_sv_bed ? file("${params.gnomad_sv_bed}.tbi") : file('NO_FILE_gnomad_sv_tbi')
            def tommo_jcnv = params.tommo_jcnv_bed ? file(params.tommo_jcnv_bed) : file('NO_FILE_tommo_jcnv')
            def tommo_jcnv_tbi = params.tommo_jcnv_bed ? file("${params.tommo_jcnv_bed}.tbi") : file('NO_FILE_tommo_jcnv_tbi')
            def tommo_vcf = params.tommo_jcnv_vcf ? file(params.tommo_jcnv_vcf) : file('NO_FILE_tommo_vcf')
            def tommo_vcf_tbi = params.tommo_jcnv_vcf ? file("${params.tommo_jcnv_vcf}.tbi") : file('NO_FILE_tommo_vcf_tbi')
            def dgv_bl = params.dgv_blacklist_bed ? file(params.dgv_blacklist_bed) : file('NO_FILE_dgv_bl')
            def encode_bl = params.encode_blacklist_bed ? file(params.encode_blacklist_bed) : file('NO_FILE_encode_bl')
            def jsv1_bed = params.jsv1_sv_bed ? file(params.jsv1_sv_bed) : file('NO_FILE_jsv1')
            def jsv1_tbi = params.jsv1_sv_bed ? file("${params.jsv1_sv_bed}.tbi") : file('NO_FILE_jsv1_tbi')

            CNV_SV_POPULATION_AF(
                ANNOTSV_ENSEMBLE.out.tsv,
                CNV_ENSEMBLE.out.bed,
                gnomad_sv,
                gnomad_sv_tbi,
                tommo_jcnv,
                tommo_jcnv_tbi,
                tommo_vcf,
                tommo_vcf_tbi,
                dgv_bl,
                encode_bl,
                file('NO_FILE_classifycnv_scoresheet'),   // Populated downstream once ClassifyCNV runs
                file('NO_FILE_gcnv_qc'),
                jsv1_bed, jsv1_tbi,
                (params.target_bed ? file(params.target_bed) : file('NO_FILE_TARGET_BED')),
                file('NO_FILE_CNVKIT'),
                file('NO_FILE_DENOISED_CR'),
                (params.kjpn83_sv_bed ? file(params.kjpn83_sv_bed) : file('NO_FILE_KJPN83')),
                (params.kjpn83_sv_bed ? file("${params.kjpn83_sv_bed}.tbi") : file('NO_FILE_KJPN83_TBI')),
                (params.containsKey('proband_hpo') ? params.proband_hpo : ''),
                (params.hpo_genemap ? file(params.hpo_genemap) : file('NO_FILE_HPO_GENEMAP')),
                file('NO_FILE_SNV_VCF')
            )
            ch_versions = ch_versions.mix( CNV_SV_POPULATION_AF.out.versions )

            // ステップ12d3: Rare-Impactful Filter + Region/MAPQ artifact risk
            //   gnomAD/ToMMo carrier=0 AND (HI/TS OR Gene_count>=N) でフィルタ
            //   AnnotSV由来のregion artifact + BAMからのMAPQ artifact をスコア化
            //   NAHR-mediated 既知症候群領域 (17q12, 22q11.2, 16p11.2 等) は MAPQ減点
            ch_proband_bam_for_filter = bam_bai
                .filter { meta, bam, bai -> meta.role == 'proband' || meta.role == null }
                .map { meta, bam, bai -> tuple(bam, bai) }
                .first()
            CNV_RARE_IMPACTFUL_FILTER(
                CNV_SV_POPULATION_AF.out.final_tsv,
                ANNOTSV_ENSEMBLE.out.tsv,
                ch_proband_bam_for_filter.map { bam, bai -> bam },
                ch_proband_bam_for_filter.map { bam, bai -> bai }
            )
            ch_versions = ch_versions.mix( CNV_RARE_IMPACTFUL_FILTER.out.versions )

            // ステップ12d4: Post-process Refine (2026 standard) ─ depth/mappability
            //   re-tiering of cnv_ensemble_final.tsv. Fixes caller CN_change=0
            //   over-call, masks low-mappability (MAPQ<10) read-depth artifacts,
            //   refutes depth-discordant calls, and splits out an INDETERMINATE
            //   (disease-gene, needs MLPA/CMA) shortlist. Runs on the proband.
            ch_proband_cr = ( params.run_gatk_gcnv
                ? gcnv_seg_vcfs
                    .map { vcf ->
                        def sid = vcf.name.replaceAll('_gcnv_segments\\.vcf\\.gz$', '')
                        file("${vcf.parent}/${sid}_gcnv_denoised_cr.tsv")
                    }
                    .filter { cr -> cr.exists() }
                    .first()
                : Channel.value(file('NO_FILE_DENOISED_CR')) )
            def cnv_problematic_bed = params.containsKey('cnv_problematic_bed') && params.cnv_problematic_bed
                ? file(params.cnv_problematic_bed) : file('NO_FILE_PROBLEMATIC')
            // per-target QC (mosdepth 2回) を proband BAM から生成し、refine の
            // unreliable-target down-tier overlay に渡す。
            CNV_TARGET_QC(
                bam_bai.filter { meta, bam, bai -> meta.role == 'proband' },
                target_bed
            )
            ch_versions = ch_versions.mix( CNV_TARGET_QC.out.versions )
            CNV_POSTPROCESS_REFINE(
                CNV_SV_POPULATION_AF.out.final_tsv,
                ch_proband_bam_for_filter.map { bam, bai -> bam },
                ch_proband_bam_for_filter.map { bam, bai -> bai },
                ch_proband_cr,
                cnv_problematic_bed,
                CNV_TARGET_QC.out.qc.map { meta, qc -> qc }.ifEmpty( file('NO_FILE_TARGET_QC') )
            )
            ch_versions = ch_versions.mix( CNV_POSTPROCESS_REFINE.out.versions )
        }

        // ステップ12e: ClassifyCNV（アンサンブル結果のACMG分類）
        if ( params.run_classifycnv ) {
            CLASSIFYCNV( CNV_ENSEMBLE.out.bed )
            ch_versions = ch_versions.mix( CLASSIFYCNV.out.versions )
        }
    }

    // ステップ13: CNV Notable Calls HTML レポート（Trio対応）
    ch_cnv_report = Channel.empty()
    ch_has_proband = bam_bai.filter { meta, bam, bai -> meta.role == 'proband' }.count()
    ch_has_mother  = bam_bai.filter { meta, bam, bai -> meta.role == 'mother'  }.count()
    ch_has_father  = bam_bai.filter { meta, bam, bai -> meta.role == 'father'  }.count()

    // Trio構成の場合のみレポート生成
    ch_proband = bam_bai.filter { meta, bam, bai -> meta.role == 'proband' }.map { meta, bam, bai -> meta }
    ch_mother  = bam_bai.filter { meta, bam, bai -> meta.role == 'mother'  }.map { meta, bam, bai -> meta }
    ch_father  = bam_bai.filter { meta, bam, bai -> meta.role == 'father'  }.map { meta, bam, bai -> meta }

    // CNVkit call.cns ファイルを収集
    ch_cnvkit_for_report = params.run_cnvkit
        ? CNVKIT.out.call.map { meta, cns -> cns }.collect()
        : Channel.of(file('NO_FILE_cnvkit'))

    // GATK gCNV VCF ファイルを収集
    ch_gcnv_for_report = params.run_gatk_gcnv
        ? gcnv_seg_vcfs.collect()
        : Channel.of(file('NO_FILE_gcnv'))

    // ClassifyCNV 結果ディレクトリ（ensemble優先、CNVkit単体をフォールバック）
    if ( params.run_cnv_ensemble && params.run_classifycnv ) {
        ch_classifycnv_for_report = CLASSIFYCNV.out.results.map { meta, dir -> dir }
    } else if ( params.run_cnvkit && params.run_classifycnv ) {
        ch_classifycnv_for_report = CLASSIFYCNV_CNVKIT.out.results.map { meta, dir -> dir }.first()
    } else {
        ch_classifycnv_for_report = Channel.of(file('NO_FILE_classifycnv'))
    }

    // Only run CNV_NOTABLE_REPORT if at least one CNV tool is enabled
    ch_cnv_report = Channel.empty()
    if ( params.run_cnvkit || params.run_gatk_gcnv ) {
        CNV_NOTABLE_REPORT(
            ch_cnvkit_for_report,
            ch_gcnv_for_report,
            ch_classifycnv_for_report,
            ch_proband.map { it.id }.first(),
            ch_mother.map { it.id }.first(),
            ch_father.map { it.id }.first(),
            ch_proband.map { it.sex ?: 'unknown' }.first(),
            ch_proband.map { it.family_id ?: 'FAM001' }.first()
        )
        ch_versions = ch_versions.mix( CNV_NOTABLE_REPORT.out.versions )
        ch_cnv_report = CNV_NOTABLE_REPORT.out.html
    }

    // ═════════════════════════════════════════════════════════════════════════
    // Step 14: IGVセッション生成 (7トラック構成)
    //   [Alignment] [CNV Ensemble] [Sample CN] [Control Median] [Q25] [Q75] [Z-score]
    //
    // Sample CN: GATK gCNV denoised_cr.tsv (優先) or CNVkit .cnr
    // Control:   リファレンスパネルの denoised_cr.tsv 群 or 事前計算済みパネル統計
    // ═════════════════════════════════════════════════════════════════════════
    if ( params.run_cnv_igv_session ) {
        // Sample CN ソース: GATK gCNV denoised_cr.tsv を優先、なければ CNVkit .cnr
        ch_sample_cr = Channel.empty()
        if ( params.run_gatk_gcnv ) {
            // GATK gCNV COHORT mode: PostprocessGermlineCNVCalls の denoised_cr.tsv
            // vcfsと同じパターンで denoised_cr.tsv を取得
            ch_sample_cr = gcnv_seg_vcfs
                .map { vcf ->
                    def sample_id = vcf.name.replaceAll('_gcnv_segments\\.vcf\\.gz$', '')
                    // denoised_cr.tsv は同じディレクトリにある
                    def cr_file = file("${vcf.parent}/${sample_id}_gcnv_denoised_cr.tsv")
                    def meta_item = [id: sample_id]
                    [ meta_item, cr_file ]
                }
                .filter { meta, cr -> cr.exists() }
        }
        // フォールバック: CNVkit .cnr
        if ( params.run_cnvkit && !params.run_gatk_gcnv ) {
            ch_sample_cr = CNVKIT.out.cnr
        }

        // Ensemble BED (存在すれば)
        ch_ensemble_bed = params.run_cnv_ensemble
            ? CNV_ENSEMBLE.out.bed.map { meta, bed -> bed }
            : Channel.of(file('NO_FILE'))

        // コントロールパネル: GATK gCNV ref panel の denoised_cr ディレクトリ
        def igv_control_dir = params.gcnv_ref_panel_denoised_cr_dir
            ? file(params.gcnv_ref_panel_denoised_cr_dir) : file('NO_CTRL_DIR')
        def igv_panel_stats = params.cnv_igv_panel_stats
            ? file(params.cnv_igv_panel_stats) : file('NO_PANEL_STATS')

        // [meta, sample_cr] + [meta, bam, bai] + ensemble_bed を結合
        ch_igv_input = ch_sample_cr
            .join( bam_bai )  // → [meta, sample_cr, bam, bai]
            .combine( ch_ensemble_bed.first() )  // → [meta, sample_cr, bam, bai, ensemble_bed]

        CNV_IGV_SESSION(
            ch_igv_input,
            igv_control_dir,
            igv_panel_stats
        )
        ch_versions = ch_versions.mix( CNV_IGV_SESSION.out.versions )
    }

    emit:
    versions   = ch_versions
    cnv_report = ch_cnv_report
}
