#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * =============================================================================
 * Singleton Pipeline v2.1 - シングルトン特化パイプライン
 * =============================================================================
 * ref: nf-core/raredisease v2.6.0
 *
 * 入力モード:
 *   fastq   → QC → Alignment → Variant Calling → 全解析
 *   bam     → Variant Calling → 全解析
 *   vcf     → Downstream解析のみ（CNV/SV/Repeat/mtDNA はBAM列が必要）
 *
 * ┌─────────────────────────────────────────────────────────────────────┐
 * │                     PIPELINE OVERVIEW (v2.1)                       │
 * ├─────────────────────────────────────────────────────────────────────┤
 * │                                                                     │
 * │  FASTQ ─→ [QC] ─→ [Alignment] ─→ BAM                              │
 * │                                    │                                │
 * │  ┌────────────────────────────────┘                                │
 * │  │                                                                  │
 * │  │  ┌── SNV ──────────────────────────────────────────┐            │
 * │  ├──┤  DeepVariant ─┐                                 │            │
 * │  │  │  GATK HC ─────┤→ VEP → AF → Exomiser → Excel   │            │
 * │  │  │               └→ Merge (BOTH/DV/GATK)           │            │
 * │  │  │  ClinVar P/LP | ACMG SF | VUS Watchlist         │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── CNV ──────────────────────────────────────────┐            │
 * │  ├──┤  GATK gCNV (100ref) ─┐                         │            │
 * │  │  │  ClinCNV  (100ref) ──┤→ Ensemble → ClassifyCNV │            │
 * │  │  │                      └→ AnnotSV                 │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── SV ───────────────────────────────────────────┐            │
 * │  ├──┤  Manta ──┐                                     │            │
 * │  │  │  Delly ──┤→ SURVIVOR merge → AnnotSV           │            │
 * │  │  │  Smoove ─┘                                     │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── Repeat / STR ─────────────────────────────────┐            │
 * │  ├──┤  ExpansionHunter → Stranger (疾患アノテーション)│            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── mtDNA ────────────────────────────────────────┐            │
 * │  ├──┤  Mutect2 (chrM) → gnomAD/MITOMAP/APOGEE2      │            │
 * │  │  │  Haplogrep3 (haplogroup)                        │            │
 * │  │  │  eKLIPse (large deletions)                      │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── QC / Coverage ────────────────────────────────┐            │
 * │  ├──┤  Mosdepth (depth統計)                           │            │
 * │  │  │  bcftools roh + PLINK ROH (ROH検出+FROH)        │            │
 * │  │  │  VerifyBamID2 (コンタミ検出)                     │            │
 * │  │  │  Sex Check (X/Auto比)                           │            │
 * │  │  │  Somalier (祖先推定)                             │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── Phasing ──────────────────────────────────────┐            │
 * │  ├──┤  WhatsHap (リードベースフェージング)             │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  │  ┌── Clinical ─────────────────────────────────────┐            │
 * │  ├──┤  HLA-LA (HLA型判定)                             │            │
 * │  │  │  PharmCAT (薬理ゲノミクス)                       │            │
 * │  │  └─────────────────────────────────────────────────┘            │
 * │  │                                                                  │
 * │  └──→ [Unified SV/CNV Report] → [Pipeline Summary]                │
 * │                                                                     │
 * └─────────────────────────────────────────────────────────────────────┘
 *
 * v2.1 新機能 (nf-core/raredisease v2.6.0 参考):
 *   + Mosdepth: カバレッジ深度・均一性統計
 *   + bcftools roh: Runs of Homozygosity検出
 *   + Stranger: ExpansionHunter結果への疾患リピートアノテーション
 *   + Mosaic Mutect2 → optional (デフォルト off)
 *
 * BEDファイル: Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed (固定)
 *
 * 使い方:
 *   # FASTQから
 *   nextflow run main.nf --input samplesheet.csv --input_type fastq
 *
 *   # BAMから
 *   nextflow run main.nf --input samplesheet.csv --input_type bam
 *
 *   # VCFから (CNV/SVにはBAMも必要)
 *   nextflow run main.nf --input samplesheet.csv --input_type vcf
 *
 * サンプルシート形式:
 *   fastq: sample,fastq_1,fastq_2,sex,hpo_terms
 *   bam:   sample,bam,bai,sex,hpo_terms
 *   vcf:   sample,dv_vcf,gatk_vcf,bam,bai,sex,hpo_terms
 * =============================================================================
 */

// ─── パラメータ ─────────────────────────────────────────────────────────────
params.input       = null
params.input_type  = 'fastq'   // 'fastq', 'bam', 'vcf'
params.outdir      = 'results'
params.sample_id   = null      // 自動検出（samplesheetから）

// ─── 固定BEDファイル ────────────────────────────────────────────────────────
params.target_bed  = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed'
params.target_interval_list = '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.interval_list'

// ─── リファレンスパネル (100サンプル) ───────────────────────────────────────
params.gcnv_ref_panel_dir    = '/data/extradrive3/reference/20260318_ReadCount/gCNV_hdf'
params.clincnv_ref_panel_dir = '/data/extradrive3/reference/20260318_ReadCount/ClinCNV_bed'

// ── ALT 整合ガード (2026-09-05) ──────────────────────────────────────────────
// CNV PoN が alt-rescue 済み (PoN ディレクトリに ALT_RESCUED マーカー) なら患者側も rescue する。
//   患者だけ非rescue → ALT帯 (~9,500 ターゲット) が偽DEL / 患者だけ rescue → 偽DUP。
// 旧 S001-100 (20260318_ReadCount) は非rescue整列なので、rescue 患者と組む gCNV/ClinCNV は OFF にする。
def _has_alt_marker(p) {
    if (!p) return false
    def d = new File(p.toString()).parentFile
    for (int i = 0; i < 3 && d != null; i++) {
        if (new File(d, 'ALT_RESCUED').exists()) return true
        d = d.parentFile
    }
    return false
}
def _pon_rescued = [params.exomedepth_ref_counts, params.xhmm_pon_depth_matrix, params.cnvkit_pon_reference]
                       .any { _has_alt_marker(it) }
def _rescue_on = (params.run_alt_rescue == true || params.run_alt_rescue == 'true')
if (_pon_rescued && !_rescue_on) {
    params.run_alt_rescue = true
    _rescue_on = true
    log.warn "[alt_guard] CNV PoN が ALT_RESCUED 済み → run_alt_rescue=true に自動設定 (患者だけ非rescueだと ALT帯が偽DEL)"
}
if (_rescue_on) {
    [['gatk_gcnv', params.gcnv_saved_model_dir], ['clincnv', params.clincnv_ref_panel_dir]].each { caller, ref ->
        def rk = "run_${caller}".toString()   // GString キーは String と一致しないため toString
        def on = params[rk]
        if ((on == true || on == 'true') && ref && ref.toString().contains('20260318_ReadCount')) {
            params[rk] = false
            log.warn "[alt_guard] run_${caller}=false: 参照 ${ref} は非rescue の旧 S001-100 — rescue済み患者と組むと ALT帯が偽DUP"
        }
    }
}

// ─── Include modules & subworkflows ─────────────────────────────────────────
include { QC                  } from '../../subworkflows/qc'
include { ALIGNMENT           } from '../../subworkflows/alignment'
include { VARIANT_CALLING     } from '../../subworkflows/variant_calling'
include { DOWNSTREAM_ANALYSIS as DV_DOWNSTREAM   } from '../../subworkflows/downstream_analysis'
include { DOWNSTREAM_ANALYSIS as GATK_DOWNSTREAM } from '../../subworkflows/downstream_analysis'
include { SV_ANALYSIS         } from '../../subworkflows/sv_analysis'
include { MOSAIC_MTDNA        } from '../../subworkflows/mosaic_mtdna'
include { REPORTING           } from '../../subworkflows/reporting'
include { GATK_HARD_FILTER      } from '../../modules/local/gatk_hard_filter'
include { GATK_GCNV_COUNTS      } from '../../modules/local/gatk_gcnv'
include { GATK_GCNV_COHORT      } from '../../modules/local/gatk_gcnv'
include { CLINCNV_COVERAGE       } from '../../modules/local/clincnv'
include { CLINCNV_CALL           } from '../../modules/local/clincnv'
include { CLASSIFYCNV            } from '../../modules/local/classifycnv'
include { ANNOTSV as ANNOTSV_GCNV     } from '../../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_CLINCNV  } from '../../modules/local/annotsv'
include { ANNOTSV as ANNOTSV_ENSEMBLE } from '../../modules/local/annotsv'
include { MERGE_GATK_DV         } from '../../modules/local/merge_callers'
include { CLINICAL_SHEET        } from '../../modules/local/clinical_sheet'
include { EXOMEDEPTH            } from '../../modules/local/exomedepth'
include { PREP_CNV_WES          } from '../../modules/local/cnv_wes_advanced'
include { CNV_WES_ADVANCED      } from '../../modules/local/cnv_wes_advanced'
include { CNV_METHOD_EVAL       } from '../../modules/local/cnv_method_eval'
include { EXPANSION_HUNTER      } from '../../modules/local/expansion_hunter'
include { STRANGER              } from '../../modules/local/stranger'
include { MOSDEPTH              } from '../../modules/local/mosdepth'
include { CNV_TARGET_QC         } from '../../modules/local/cnv_target_qc'
include { AUTO_DOWNSAMPLE       } from '../../modules/local/auto_downsample'
include { CNVKIT                } from '../../modules/local/cnvkit'
include { XHMM                 } from '../../modules/local/xhmm'
include { SCRAMBLE              } from '../../modules/local/scramble'
include { PROMOTERAI            } from '../../modules/local/promoterai'
include { SPLICEAI_LOCAL        } from '../../modules/local/spliceai_local'
include { BCFTOOLS_ROH          } from '../../modules/local/bcftools_roh'
include { PLINK_ROH              } from '../../modules/local/plink_roh'
include { WHATSHAP               } from '../../modules/local/whatshap'
include { VERIFYBAMID            } from '../../modules/local/verifybamid'
include { SEX_CHECK              } from '../../modules/local/sex_check'
include { ANCESTRY_ESTIMATION    } from '../../modules/local/ancestry_estimation'
include { HLA_TYPING             } from '../../modules/local/hla_typing'
include { HLA_LA_DOWNLOAD_GRAPH  } from '../../modules/local/hla_la_download_graph'
include { PHARMCAT               } from '../../modules/local/pharmcat'
include { PHARMCAT_PREP_VCF      } from '../../modules/local/pharmcat_prep_vcf'
include { UNIFIED_SV_CNV_REPORT    } from '../../modules/local/unified_sv_cnv_report'
include { CNV_IGV_SESSION          } from '../../modules/local/cnv_igv_session'
include { CNV_ENSEMBLE_VISUALIZE   } from '../../modules/local/cnv_ensemble_visualize'
include { CNV_SV_POPULATION_AF     } from '../../modules/local/cnv_sv_population_af'
include { PIPELINE_SUMMARY        } from '../../modules/local/pipeline_summary'
include { CLINICAL_MASTER         } from '../../modules/local/clinical_master'
include { RANKVAR                 } from '../../modules/local/rankvar'

// ─── CNV Ensemble (inline process) ──────────────────────────────────────────
process CNV_FREEC_VIEWER {
    // Control-FREEC Viewer型 全ゲノムCNVビュー (Mastrorosa et al. 2024, Fig.2)
    // A: 染色体色分けWhole Genome View / B: マーカーサイズ / C: Customize Colors
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv", mode: 'copy'

    input:
    tuple val(meta), path(cnr)
    path call_cns
    path ensemble_bed
    path case_counts     // 患者CollectReadCounts TSV (③Gene/Exon・④Read-depth用, or NO_FILE)
    path pon_matrix      // XHMM PoN深度行列 (④XHMM Fig.10型用, or NO_FILE)
    tuple val(meta_bam), path(bam), path(bai)   // ④のMAPQ≥0重ね描き用 (q0 countsをインライン生成)
    path ensemble_tsv    // cnv_ensemble_final.tsv (並べ替え/絞り込みラベル用, or NO_FILE)
    path segments_tsv    // standalone cnv_wes_pipeline の cnv_segments.tsv (⓪Summary/③④ 候補, or NO_FILE) 2026-09-05
    path single_exon_tsv // single_exon_check.tsv (注目遺伝子の単一エクソン点検, or NO_FILE)
    path callab_json     // callability_summary.json (⓪Summary の評価可能範囲, or NO_FILE)
    path sexcheck_tsv    // sex_check.tsv (⓪Summary の性別整合, or NO_FILE)
    path snv_vcf         // 品質フィルタ済 SNV VCF (het-SNP BAF を ②③④ に描く, or NO_FILE) 2026-09-05
    path sample_qc_tsv   // sample_qc.tsv (検体ノイズ σ / 同性参照数 / QC 状態, or NO_FILE)
    path bait_json       // bait_check.json (捕捉キット / 参照 BED / PoN の整合, or NO_FILE) 2026-09-06
    path excluded_tsv    // standalone excluded_targets.tsv (低マッピング性ターゲット → ensemble 行の降格, or NO_FILE) 2026-09-06
    path me_results, stageAs: 'me_results/*'   // CNV_METHOD_EVAL の method_eval/<method> (status.json / calls.bed) 2026-09-06
    path normalized_bins  // standalone normalized_bins.tsv (standalone が呼ばなかった行にも区間の log2/z を出す, or NO_FILE) 2026-09-08

    output:
    path "*_freec_style_viewer.html", emit: html
    path "baf_het_snps.tsv", emit: baf, optional: true
    path "versions.yml",              emit: versions

    script:
    def cns_arg = call_cns.name.startsWith('NO_FILE') ? '' : "--cns ${call_cns}"
    def ens_arg = ensemble_bed.name.startsWith('NO_FILE') ? '' : "--ensemble ${ensemble_bed}"
    def cc_arg  = case_counts.name.startsWith('NO_FILE') ? '' : "--case-counts ${case_counts}"
    def pm_arg  = pon_matrix.name.startsWith('NO_FILE') ? '' : "--pon-matrix ${pon_matrix}"
    def has_cc  = !case_counts.name.startsWith('NO_FILE')
    def seg_arg = segments_tsv.name.startsWith('NO_FILE') ? '' : "--segments ${segments_tsv} --segments-confidence High,ReviewRequired,LowConfidence"
    def se_arg  = single_exon_tsv.name.startsWith('NO_FILE') ? '' : "--single-exon ${single_exon_tsv}"
    def cj_arg  = callab_json.name.startsWith('NO_FILE') ? '' : "--callability-json ${callab_json}"
    def sx_arg  = sexcheck_tsv.name.startsWith('NO_FILE') ? '' : "--sex-check ${sexcheck_tsv}"
    def qc_arg  = sample_qc_tsv.name.startsWith('NO_FILE') ? '' : "--sample-qc ${sample_qc_tsv}"
    def bait_arg = bait_json.name.startsWith('NO_FILE') ? '' : "--bait-check ${bait_json}"
    def cg_arg  = (params.containsKey('cnv_wes_clingen_dosage') && params.cnv_wes_clingen_dosage) ? "--clingen-dosage ${params.cnv_wes_clingen_dosage}" : ''   // ensemble 行の太字 (2026-09-07)
    def exc_arg  = excluded_tsv.name.startsWith('NO_FILE') ? '' : "--excluded-targets ${excluded_tsv}"
    def nb_arg   = normalized_bins.name.startsWith('NO_FILE') ? '' : "--normalized-bins ${normalized_bins}"
    def rescue_counts = params.cnv_viewer_rescue_counts ?: ''
    """
    # ── MAPQ≥0 (全リード) の患者深度: ④で橙破線として重ね描き ──
    # 赤線(MAPQ≥20)が深度0でも全リードで0.5〜1へ回復するなら ALT/multi-mapping
    # アーティファクト、全リードでも0なら真の欠失を支持、という判定を深度で行う。
    CC0_ARG=""
    if [ "${has_cc}" = "true" ] && [ -s "${bam}" ]; then
        awk -F'\t' '/^[^@#]/ && \$1!="CONTIG" && NF>=3 {print \$1"\t"(\$2-1)"\t"\$3}' ${case_counts} > _targets_q0.bed
        if [ -s _targets_q0.bed ]; then
            bedtools multicov -q 0 -bams ${bam} -bed _targets_q0.bed > case_counts_q0.bed || true
            [ -s case_counts_q0.bed ] && CC0_ARG="--case-counts-q0 case_counts_q0.bed"
        fi
    fi
    # ── ALT-rescue後 MAPQ≥20 (緑線, 修復結果): 事前計算した counts を params で供給 ──
    # run_alt_rescue=true の本番では赤線自体が rescue 済みのため不要 (遡及診断用)
    CCR_ARG=""
    [ -s "${rescue_counts}" ] && CCR_ARG="--case-counts-rescue ${rescue_counts}"
    # params 未指定でも alignment/ に *_fixed.altrescue.bam があれば q20 counts を自動生成 (遡及診断)
    if [ -z "\$CCR_ARG" ] && [ -s _targets_q0.bed ]; then
        RB=\$(ls ${params.outdir}/alignment/*_fixed.altrescue.bam 2>/dev/null | head -1)
        if [ -n "\$RB" ]; then
            bedtools multicov -q 20 -bams "\$RB" -bed _targets_q0.bed > case_counts_rescue.bed || true
            [ -s case_counts_rescue.bed ] && CCR_ARG="--case-counts-rescue case_counts_rescue.bed"
        fi
    fi

    # hg38 ALT コンティグ被覆区間 (2026-08-21): <fasta>.alt (bwa ALT SAM) の CIGAR から算出し、
    # ビューア②③④で紫帯として表示する (非alt-aware整列では MAPQ0 → 深度0 = 偽ホモ欠失に見える領域)
    ALT_ARG=""
    ALT_FILE="${params.fasta}.alt"; [ -s "\$ALT_FILE" ] || ALT_FILE="${params.fasta}.64.alt"
    if [ -s "\$ALT_FILE" ]; then
        awk -F'\\t' '!/^@/ && \$3!="*" {cig=\$6; len=0; while(match(cig,/[0-9]+[MDN=X]/)){len+=substr(cig,RSTART,RLENGTH-1); cig=substr(cig,RSTART+RLENGTH)} print \$3"\\t"\$4-1"\\t"\$4-1+len}' "\$ALT_FILE" \\
          | sort -k1,1 -k2,2n | awk 'BEGIN{OFS="\\t"} NR==1{c=\$1;s=\$2;e=\$3;next} \$1==c && \$2<=e {if(\$3>e)e=\$3; next} {print c,s,e; c=\$1;s=\$2;e=\$3} END{if(c!="")print c,s,e}' > alt_regions.bed
        [ -s alt_regions.bed ] && ALT_ARG="--alt-bed alt_regions.bed"
    fi
    # ── het-SNP BAF (2026-09-05): SNV VCF から PASS/biallelic SNP, DP>=15, GQ>=20, het のアレル比を作り、②③④ の下段に描く ──
    BAF_ARG=""
    if [ -s "${snv_vcf}" ] && [ "${snv_vcf}" != "NO_FILE_SNV_VCF" ] && command -v bcftools >/dev/null 2>&1; then
        bcftools query -i 'TYPE="snp" && N_ALT=1 && FMT/DP>=15 && FMT/GQ>=20 && (GT="het" || GT="AA")' -f '%CHROM\\t%POS[\\t%AD]\\n' ${snv_vcf} 2>/dev/null \\
          | awk -F'\\t' 'BEGIN{OFS="\\t"; print "sample_id","chrom","pos","baf"} {split(\$3,a,","); t=a[1]+a[2]; if(t>=15) print "${meta.id}",\$1,\$2,sprintf("%.4f",a[2]/t)}' > baf_het_snps.tsv || true
        [ \$(wc -l < baf_het_snps.tsv) -gt 1 ] && BAF_ARG="--baf baf_het_snps.tsv"
    fi
    # 新規法の評価結果 (status.json / calls.bed) — 走った / 走らなかった (理由) と候補ごとの一致を ⓪ Summary に出す (2026-09-06)
    ME_ARG=""
    if [ -d me_results ] && ls me_results/*/status.json >/dev/null 2>&1; then ME_ARG="--method-eval-dir me_results"; fi
    # ラベル付き ensemble TSV (ACMG/Priority/EXCLUDE → 候補の並べ替え/絞り込み)
    ETSV_ARG=""
    if [ -s "${ensemble_tsv}" ] && [[ "${ensemble_tsv}" != NO_FILE* ]]; then
        ETSV_ARG="--ensemble-tsv ${ensemble_tsv}"
    elif [ -s "${params.outdir}/cnv/ensemble/cnv_ensemble_final.tsv" ]; then
        ETSV_ARG="--ensemble-tsv ${params.outdir}/cnv/ensemble/cnv_ensemble_final.tsv"
    fi
    python3 ${params.freec_viewer_script} \\
        --cnr ${cnr} ${cns_arg} ${ens_arg} ${cc_arg} ${pm_arg} \$ALT_ARG \$CC0_ARG \$CCR_ARG \$ETSV_ARG ${seg_arg} ${se_arg} ${cj_arg} ${sx_arg} ${qc_arg} ${bait_arg} ${cg_arg} ${exc_arg} ${nb_arg} \$ME_ARG \$BAF_ARG \\
        --igv-gallery igv_captures/index.html \\
        --sample ${meta.id} \\
        -o ${meta.id}_freec_style_viewer.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process CNV_ENSEMBLE_V2 {
    tag "cnv_ensemble"
    label 'process_low'
    label 'conda_wes'
    publishDir "${params.outdir}/cnv/ensemble", mode: 'copy'

    input:
    path gcnv_vcf
    path clincnv_tsv
    path exomedepth_vcf
    path cnvkit_cns
    path xhmm_tsv
    path standalone_tsv   // cnv_wes_pipeline の cnv_segments.tsv (caller "standalone", or NO_FILE) 2026-09-06
    path me_results, stageAs: 'ens_me/*'   // CNV_METHOD_EVAL の method_eval/<method> (calls.bed を caller として追加; params.cnv_method_eval_in_ensemble) 2026-09-06
    val  sample_id

    output:
    path "cnv_ensemble_v2.bed",       emit: bed
    path "cnv_ensemble_v2.vcf.gz",    emit: vcf
    path "cnv_ensemble_v2_stats.txt", emit: stats
    path "versions.yml",              emit: versions

    script:
    def gcnv_arg = gcnv_vcf.name.startsWith('NO_FILE') ? '' : "--gcnv-vcf ${gcnv_vcf}"
    def clincnv_arg = clincnv_tsv.name.startsWith('NO_FILE') ? '' : "--clincnv-tsv ${clincnv_tsv}"
    def exomedepth_arg = exomedepth_vcf.name.startsWith('NO_FILE') ? '' : "--exomedepth-vcf ${exomedepth_vcf}"
    def cnvkit_arg = cnvkit_cns.name.startsWith('NO_FILE') ? '' : "--cnvkit-cns ${cnvkit_cns}"
    def xhmm_arg = xhmm_tsv.name.startsWith('NO_FILE') ? '' : "--xhmm-tsv ${xhmm_tsv}"
    def sa_arg   = standalone_tsv.name.startsWith('NO_FILE') ? '' : "--standalone-tsv ${standalone_tsv} --standalone-confidence ${params.cnv_ensemble_standalone_confidence ?: 'High,ReviewRequired'}"
    def use_me   = (params.containsKey('cnv_method_eval_in_ensemble') && params.cnv_method_eval_in_ensemble) ? 'yes' : ''
    """
    # 2026-09-06: 新規法 (研究用) の calls.bed を caller として加えるのは params.cnv_method_eval_in_ensemble=true のときだけ
    #             (OFF-PEAK は 1 時間級なので既定では ensemble を待たせない)
    EXTRA=""
    if [ -n "${use_me}" ] && [ -d ens_me ]; then
        for d in ens_me/*/; do n=\$(basename "\$d"); [ -s "\$d/calls.bed" ] && EXTRA="\$EXTRA --extra-bed \$n=\$d/calls.bed"; done
    fi
    python3 ${params.cnv_ensemble_script} \\
        ${gcnv_arg} \\
        ${clincnv_arg} \\
        ${exomedepth_arg} \\
        ${cnvkit_arg} \\
        ${xhmm_arg} ${sa_arg} \$EXTRA \\
        --sample-id ${sample_id} \\
        --outdir . \\
        --min-size 1000 \\
        --min-callers 2 \\
        --overlap-frac 0.5

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}


// ═════════════════════════════════════════════════════════════════════════════
// MAIN WORKFLOW
// ═════════════════════════════════════════════════════════════════════════════
workflow {
    ch_versions = Channel.empty()

    // ─── Reference files ────────────────────────────────────────────────────
    ch_fasta       = file( params.fasta, checkIfExists: true )
    ch_fasta_fai   = file( "${params.fasta}.fai", checkIfExists: true )
    ch_fasta_dict  = file( params.fasta.replaceAll(/\.fasta$/, '.dict'), checkIfExists: true )
    ch_known_sites     = file( params.known_sites, checkIfExists: true )
    ch_known_sites_idx = file( "${params.known_sites}.idx", checkIfExists: true )
    ch_vep_cache   = file( params.vep_cache, checkIfExists: true )
    ch_dbnsfp      = file( params.dbnsfp, checkIfExists: true )
    ch_dbnsfp_gene = file( params.dbnsfp_gene, checkIfExists: true )
    ch_spliceai_snv   = file( params.spliceai_snv, checkIfExists: true )
    ch_spliceai_indel = file( params.spliceai_indel, checkIfExists: true )
    ch_clinvar_vcf = file( params.clinvar_vcf, checkIfExists: true )
    ch_hgmd_vcf    = file( params.hgmd_vcf, checkIfExists: true )
    ch_cadd_snv    = file( params.cadd_snv, checkIfExists: true )
    ch_cadd_indel  = file( params.cadd_indel, checkIfExists: true )
    ch_slivar_gnomad = file( params.slivar_gnomad, checkIfExists: true )
    ch_slivar_js   = file( params.slivar_js, checkIfExists: true )
    ch_delly_exclude = params.delly_exclude ? file( params.delly_exclude ) : []
    ch_target_bed  = file( params.target_bed, checkIfExists: true )
    ch_ped = file('NO_PED')

    // mtDNA databases
    ch_gnomad_mt_vcf = params.gnomad_mt_vcf ? file( params.gnomad_mt_vcf, checkIfExists: true ) : []
    ch_gnomad_mt_tbi = params.gnomad_mt_vcf ? file( "${params.gnomad_mt_vcf}.tbi", checkIfExists: true ) : []
    ch_mitomap_vcf   = params.mitomap_vcf ? file( params.mitomap_vcf, checkIfExists: true ) : []
    ch_mitomap_tbi   = params.mitomap_vcf ? file( "${params.mitomap_vcf}.tbi", checkIfExists: true ) : []
    ch_apogee2_vcf   = params.apogee2_vcf ? file( params.apogee2_vcf, checkIfExists: true ) : []
    ch_apogee2_tbi   = params.apogee2_vcf ? file( "${params.apogee2_vcf}.tbi", checkIfExists: true ) : []

    // CNV references (checkIfExists only when the caller is enabled)
    def _cnv_mode_ref = params.cnv_mode ?: 'pon'
    def gcnv_ref_panel = (_cnv_mode_ref != 'no_pon' && params.run_gatk_gcnv != false)
        ? file( params.gcnv_ref_panel_dir, checkIfExists: true )
        : file('NO_FILE_GCNV_REF')
    def clincnv_ref_panel = (_cnv_mode_ref != 'no_pon' && params.run_clincnv != false)
        ? file( params.clincnv_ref_panel_dir, checkIfExists: true )
        : file('NO_FILE_CLINCNV_REF')
    def gcnv_priors = file( params.gcnv_ploidy_priors, checkIfExists: true )
    def segdup = params.segdup_bed ? file( params.segdup_bed ) : file('NO_FILE')

    // ─── Parse samplesheet ──────────────────────────────────────────────────
    // quote:'"' → hpo_terms などカンマを含むフィールドを正しく解釈
    // strip:true → CRLF(\r) や前後空白を除去
    ch_input = Channel.fromPath( params.input ).splitCsv( header: true, quote: '"', strip: true )

    if ( params.input_type == 'fastq' ) {
        // ═════════════════════════════════════════════════════════════════════
        // FASTQ入力: QC → Alignment → Variant Calling → 全解析
        // ═════════════════════════════════════════════════════════════════════
        ch_reads = ch_input.map { row ->
            def meta = [
                id: row.sample, sex: row.sex ?: 'unknown',
                proband_id: row.sample, role: 'proband',
                family_id: 'FAM001', hpo: row.hpo_terms ?: ''
            ]
            [ meta, [ file(row.fastq_1), file(row.fastq_2) ] ]
        }

        // Step 1: QC
        QC( ch_reads )
        ch_versions = ch_versions.mix( QC.out.versions )

        // Step 2: Alignment
        ALIGNMENT( QC.out.clean_reads, ch_fasta, ch_known_sites )
        ch_versions = ch_versions.mix( ALIGNMENT.out.versions )

        ch_bam_bai = ALIGNMENT.out.bam.join( ALIGNMENT.out.bai )

        // Step 3: Variant Calling
        VARIANT_CALLING( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_known_sites, ch_known_sites_idx )
        ch_versions = ch_versions.mix( VARIANT_CALLING.out.versions )

        ch_dv_vcf   = VARIANT_CALLING.out.dv_vcf
        ch_gatk_vcf = VARIANT_CALLING.out.gatk_vcf

        // MultiQC input
        ch_multiqc = Channel.empty()
        ch_multiqc = ch_multiqc.mix( QC.out.fastqc_raw_zip.map { meta, zip -> zip } )
        ch_multiqc = ch_multiqc.mix( QC.out.fastp_json.map { meta, json -> json } )
        ch_multiqc = ch_multiqc.mix( QC.out.fastqc_clean_zip.map { meta, zip -> zip } )
        REPORTING( ch_multiqc.collect() )
        ch_versions = ch_versions.mix( REPORTING.out.versions )

    } else if ( params.input_type == 'bam' ) {
        // ═════════════════════════════════════════════════════════════════════
        // BAM入力: Variant Calling → 全解析
        // ═════════════════════════════════════════════════════════════════════
        ch_bam_bai = ch_input.map { row ->
            def meta = [
                id: row.sample, sex: row.sex ?: 'unknown',
                proband_id: row.sample, role: 'proband',
                family_id: 'FAM001', hpo: row.hpo_terms ?: ''
            ]
            [ meta, file(row.bam), file(row.bai) ]
        }

        VARIANT_CALLING( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict, ch_known_sites, ch_known_sites_idx )
        ch_versions = ch_versions.mix( VARIANT_CALLING.out.versions )

        ch_dv_vcf   = VARIANT_CALLING.out.dv_vcf
        ch_gatk_vcf = VARIANT_CALLING.out.gatk_vcf

    } else if ( params.input_type == 'vcf' ) {
        // ═════════════════════════════════════════════════════════════════════
        // VCF入力: Downstream解析のみ（BAM指定時はCNV/SV/Repeat/mtDNAも実行）
        // DV/GATK/両方に対応: NAのcallerはスキップ
        // ═════════════════════════════════════════════════════════════════════
        ch_vcf_input = ch_input.map { row ->
            def meta = [
                id: row.sample, sex: row.sex ?: 'unknown',
                proband_id: row.sample, role: 'proband',
                family_id: 'FAM001', hpo: row.hpo_terms ?: ''
            ]
            [ meta, row ]
        }

        // DV VCF: NAでないもののみ
        ch_dv_vcf = ch_vcf_input
            .filter { meta, row -> row.dv_vcf && row.dv_vcf != 'NA' && row.dv_vcf != '' }
            .map { meta, row -> [ meta, file(row.dv_vcf) ] }

        // GATK VCF: NAでないもののみ
        ch_gatk_vcf = ch_vcf_input
            .filter { meta, row -> row.gatk_vcf && row.gatk_vcf != 'NA' && row.gatk_vcf != '' }
            .map { meta, row -> [ meta, file(row.gatk_vcf) ] }

        // BAM: NAでないもののみ
        ch_bam_bai = ch_vcf_input
            .filter { meta, row -> row.bam && row.bam != '' && row.bam != 'NA' }
            .map { meta, row -> [ meta, file(row.bam), file(row.bai) ] }

        // どのcallerが有効かフラグ
        has_dv   = ch_dv_vcf.count().map { it > 0 }
        has_gatk = ch_gatk_vcf.count().map { it > 0 }
    }

    // ═════════════════════════════════════════════════════════════════════════
    // Step 4-5: Downstream Analysis (有効なcallerのみ実行)
    // ═════════════════════════════════════════════════════════════════════════

    // --- DeepVariant downstream ---
    // ch_dv_vcf が空なら DV_DOWNSTREAM は自動的にスキップされる（入力チャネルが空）
    ch_dv_vcf_tbi = ch_dv_vcf.map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }

    DV_DOWNSTREAM(
        ch_dv_vcf_tbi,
        ch_fasta, ch_vep_cache, ch_dbnsfp, ch_dbnsfp_gene,
        ch_spliceai_snv, ch_spliceai_indel,
        ch_clinvar_vcf, ch_hgmd_vcf,
        ch_cadd_snv, ch_cadd_indel,
        ch_ped, ch_slivar_gnomad, ch_slivar_js
    )
    ch_versions = ch_versions.mix( DV_DOWNSTREAM.out.versions )

    // --- GATK downstream ---
    // GATK Hard Filter (ch_gatk_vcf が空なら自動スキップ)
    if ( params.run_gatk_hard_filter ) {
        GATK_HARD_FILTER( ch_gatk_vcf, ch_fasta, ch_fasta_fai, ch_fasta_dict )
        ch_versions = ch_versions.mix( GATK_HARD_FILTER.out.versions )
        ch_gatk_vcf_tbi = GATK_HARD_FILTER.out.vcf.join( GATK_HARD_FILTER.out.vcf_tbi )
    } else {
        ch_gatk_vcf_tbi = ch_gatk_vcf.map { meta, vcf -> [ meta, vcf, file("${vcf}.tbi") ] }
    }

    GATK_DOWNSTREAM(
        ch_gatk_vcf_tbi,
        ch_fasta, ch_vep_cache, ch_dbnsfp, ch_dbnsfp_gene,
        ch_spliceai_snv, ch_spliceai_indel,
        ch_clinvar_vcf, ch_hgmd_vcf,
        ch_cadd_snv, ch_cadd_indel,
        ch_ped, ch_slivar_gnomad, ch_slivar_js
    )
    ch_versions = ch_versions.mix( GATK_DOWNSTREAM.out.versions )

    // ═════════════════════════════════════════════════════════════════════════
    // Step 6: GATK + DeepVariant 統合バリアントリスト (両方ある場合のみ)
    // ═════════════════════════════════════════════════════════════════════════
    // DV/GATKの両方のaf_filtered_vcfをsample IDでjoin → 両方存在する場合のみ実行
    ch_dv_for_merge   = DV_DOWNSTREAM.out.af_filtered_vcf
    ch_gatk_for_merge = GATK_DOWNSTREAM.out.af_filtered_vcf

    // join: 両方のチャネルにmeta.idが一致するエントリがある場合のみ結合される
    // → DVがNA(空チャネル)の場合はjoin結果も空 → MERGE_GATK_DVはスキップ
    ch_both = ch_dv_for_merge
        .join( ch_gatk_for_merge )
        .multiMap { meta, dv_vcf, gatk_vcf ->
            dv:   [ meta, dv_vcf ]
            gatk: [ meta, gatk_vcf ]
        }

    MERGE_GATK_DV( ch_both.dv, ch_both.gatk )
    ch_versions = ch_versions.mix( MERGE_GATK_DV.out.versions )

    // ── Clinical_sheet: exon +/-10bp simplified Excel, DV+GATK combined ──────
    // Uses the FULL VEP VCFs (pre-AF-filter) of both callers so no rare
    // pathogenic variant is dropped; Caller column marks DV/GATK/BOTH. ToMMo
    // 61KJPN AF is filled by tabix lookup when VEP lacks the ToMMo custom field.
    //
    // NOTE: DV and GATK carry DIFFERENT meta.id ('joint_dv' vs 'joint_gatk'),
    // so a meta-keyed .join() yields an EMPTY channel and the process never runs
    // (this is also why MERGE_GATK_DV silently skips on singletons). Singleton v2
    // has exactly one proband per run, so .combine() correctly pairs the single
    // DV tuple with the single GATK tuple regardless of meta.
    if ( params.run_clinical_sheet ) {
        ch_cs_dv   = DV_DOWNSTREAM.out.vep_vcf.join( DV_DOWNSTREAM.out.vep_vcf_tbi )
        ch_cs_gatk = GATK_DOWNSTREAM.out.vep_vcf.join( GATK_DOWNSTREAM.out.vep_vcf_tbi )
        ch_cs_in = ch_cs_dv
            .combine( ch_cs_gatk )
            .map { meta, dv_vcf, dv_tbi, gmeta, gatk_vcf, gatk_tbi ->
                   [ meta, dv_vcf, dv_tbi, gatk_vcf, gatk_tbi ] }
        def cs_tommo     = params.tommo_vcf ? file(params.tommo_vcf)          : file('NO_FILE_TOMMO')
        def cs_tommo_tbi = params.tommo_vcf ? file("${params.tommo_vcf}.tbi") : file('NO_FILE_TOMMO_TBI')
        CLINICAL_SHEET( ch_cs_in, cs_tommo, cs_tommo_tbi )
        ch_versions = ch_versions.mix( CLINICAL_SHEET.out.versions )
    }

    // ═════════════════════════════════════════════════════════════════════════
    // Step 7-8: CNV解析
    // cnv_mode = 'pon': gCNV+ClinCNV+ExomeDepth (100ref PoN 必須)
    // cnv_mode = 'no_pon': CNVkit (flat reference) + ExomeDepth (matched ref) のみ
    // ═════════════════════════════════════════════════════════════════════════
    if ( params.input_type != 'vcf' || ch_bam_bai ) {

        // ── Pre-CNV: MOSDEPTH (depth metrics) → AUTO_DOWNSAMPLE if needed ──
        MOSDEPTH( ch_bam_bai, ch_target_bed )
        ch_versions = ch_versions.mix( MOSDEPTH.out.versions )

        // ── per-target QC track: カバレッジ + MAPQ0割合 (低マッパビリティ対策ガイド①) ──
        CNV_TARGET_QC( ch_bam_bai, ch_target_bed )
        ch_versions = ch_versions.mix( CNV_TARGET_QC.out.versions )

        if ( params.enable_auto_downsample != false ) {
            AUTO_DOWNSAMPLE( ch_bam_bai, MOSDEPTH.out.summary.map { meta, f -> f }.first() )
            ch_versions = ch_versions.mix( AUTO_DOWNSAMPLE.out.versions )
            ch_bam_for_cnv = AUTO_DOWNSAMPLE.out.bam
        } else {
            ch_bam_for_cnv = ch_bam_bai
        }

        // ══════════════════════════════════════════════════════════════
        // CNV Callers: 各Callerを独立制御
        // ── Phase 1: Individual CNV Callers ──
        // cnv_mode: 'pon' (全Caller + Nanbyome PoN)
        //           'twist_pon' (gCNV/ClinCNV + Twist PoN, ExomeDepth/CNVkit/XHMM)
        //           'no_pon' (CNVkit flat ref only)
        // ══════════════════════════════════════════════════════════════
        def _cnv_mode = params.cnv_mode ?: 'pon'
        def _run_gcnv = false
        def _run_clincnv = false
        def _run_exomedepth = false
        def _run_cnvkit = false

        // ── CNVkit: 常時実行 (PoN有→.cnn使用, 無→flat reference) ──
        if ( params.run_cnvkit == true || params.run_cnvkit == 'true' || _cnv_mode == 'no_pon' ) {
            def cnvkit_pon = params.cnvkit_pon_reference ? file(params.cnvkit_pon_reference) : file('NO_FILE')
            CNVKIT( ch_bam_for_cnv, ch_fasta, ch_target_bed, cnvkit_pon )
            ch_versions = ch_versions.mix( CNVKIT.out.versions )
            _run_cnvkit = true
        }

        // ── GATK gCNV (pon/twist_pon mode + saved model or ref panel available) ──
        if ( _cnv_mode != 'no_pon' && params.run_gatk_gcnv != false && params.run_gatk_gcnv != 'false' ) {
            GATK_GCNV_COUNTS(
                ch_bam_for_cnv, ch_fasta, ch_fasta_fai, ch_fasta_dict,
                file(params.target_interval_list), segdup
            )
            ch_versions = ch_versions.mix( GATK_GCNV_COUNTS.out.versions )

            ch_gcnv_collected = GATK_GCNV_COUNTS.out.counts
                .toSortedList { a, b -> a[0].id <=> b[0].id }
            ch_sample_ids    = ch_gcnv_collected.map { list -> list.collect { it[0].id } }
            ch_counts_sorted = ch_gcnv_collected.map { list -> list.collect { it[1] } }

            def saved_model  = params.gcnv_saved_model_dir  ? file(params.gcnv_saved_model_dir)  : file('NO_FILE_GCNV_MODEL')
            def saved_ploidy = params.gcnv_saved_ploidy_dir ? file(params.gcnv_saved_ploidy_dir) : file('NO_FILE_GCNV_PLOIDY')

            GATK_GCNV_COHORT(
                ch_sample_ids, ch_counts_sorted,
                GATK_GCNV_COUNTS.out.preprocessed_intervals.first(),
                GATK_GCNV_COUNTS.out.annotated_intervals.first(),
                ch_fasta, ch_fasta_fai, ch_fasta_dict,
                gcnv_priors, gcnv_ref_panel,
                saved_model, saved_ploidy
            )
            ch_versions = ch_versions.mix( GATK_GCNV_COHORT.out.versions )
            _run_gcnv = true
        }

        // ── ClinCNV (pon/twist_pon mode + ref panel available) ──
        if ( _cnv_mode != 'no_pon' && params.run_clincnv != false && params.run_clincnv != 'false' ) {
            CLINCNV_COVERAGE( ch_bam_for_cnv, ch_fasta, ch_fasta_fai, ch_target_bed )
            ch_versions = ch_versions.mix( CLINCNV_COVERAGE.out.versions )

            ch_clincnv_collected = CLINCNV_COVERAGE.out.cov
                .toSortedList { a, b -> a[0].id <=> b[0].id }
            ch_clincnv_ids  = ch_clincnv_collected.map { list -> list.collect { it[0].id } }
            ch_clincnv_covs = ch_clincnv_collected.map { list -> list.collect { it[1] } }

            CLINCNV_CALL(
                ch_clincnv_ids, ch_clincnv_covs,
                CLINCNV_COVERAGE.out.gc_bed.first(),
                params.clincnv_path,
                clincnv_ref_panel, ch_target_bed
            )
            ch_versions = ch_versions.mix( CLINCNV_CALL.out.versions )
            _run_clincnv = true
        }

        // ── ExomeDepth (any mode with ref counts available) ──
        ch_exomedepth_vcf = Channel.empty()
        if ( params.run_exomedepth && params.exomedepth_ref_counts ) {
            def exomedepth_ref = file(params.exomedepth_ref_counts)
            EXOMEDEPTH( ch_bam_for_cnv, ch_fasta, ch_fasta_fai, ch_target_bed, exomedepth_ref )
            ch_versions = ch_versions.mix( EXOMEDEPTH.out.versions )
            ch_exomedepth_vcf = EXOMEDEPTH.out.vcf.map { meta, vcf -> vcf }
            _run_exomedepth = true
        }

        // ── XHMM (any mode with PoN depth matrix available, パネル遺伝子限定) ──
        if ( params.run_xhmm && params.xhmm_pon_depth_matrix ) {
            def xhmm_pon_matrix = file(params.xhmm_pon_depth_matrix)
            // Panel gene BED for restricting XHMM targets (combines all selected panels)
            def xhmm_panel_bed = params.gene_panel_dir && params.gene_panel
                ? file("${params.gene_panel_dir}/combined_panel_genes.bed")
                : file('NO_FILE_XHMM_BED')
            XHMM( ch_bam_for_cnv, ch_fasta, ch_fasta_fai, ch_fasta_dict, file(params.target_interval_list), xhmm_pon_matrix, xhmm_panel_bed )
            ch_versions = ch_versions.mix( XHMM.out.versions )
        }

        // ── Advanced CNV read-depth refinement (cnv_wes_pipeline, opt-in OFF既定) ──
        // SVD/PCA denoise + significance gate + BAF/ECOLE/ACMG + refined chromosome
        // view, on the ExomeDepth panel + proband counts. Gated so production runs
        // are unaffected unless the GUI enables it.
        if ( params.run_cnv_wes_advanced && params.exomedepth_ref_counts ) {
            def cnvwes_ann = ( params.containsKey('cnv_wes_annotated_intervals') && params.cnv_wes_annotated_intervals )
                ? file(params.cnv_wes_annotated_intervals) : file('NO_FILE_ANN')
            PREP_CNV_WES(
                ch_bam_for_cnv, ch_fasta_fai, ch_target_bed,
                file(params.exomedepth_ref_counts), cnvwes_ann, params.cnv_wes_pipeline_dir
            )
            def cnvwes_baf = ( params.cnv_wes_baf && params.containsKey('cnv_wes_baf_path') && params.cnv_wes_baf_path )
                ? file(params.cnv_wes_baf_path) : file('NO_FILE_BAF')
            // 2026-09-06: BAF は DV 品質フィルタ済 VCF から生成 (cnv_wes_baf_path が無いとき)、bait/BED 点検 JSON で High を自動降格
            def ch_adv_vcf  = DV_DOWNSTREAM.out.quality_filtered_vcf.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_ADV_VCF')).first()
            def ch_adv_bait = PREP_CNV_WES.out.bait_check.ifEmpty(file('NO_FILE_BAIT')).first()
            CNV_WES_ADVANCED( PREP_CNV_WES.out.inputs, cnvwes_baf, file('NO_FILE_ECOLE'),
                              PREP_CNV_WES.out.inputs_dir, ch_target_bed, ch_bam_for_cnv, ch_adv_vcf, ch_adv_bait )
        }

        // ── 新規 CNV 法の研究評価 (ガイド §14-E; 本番判定には使わない) ──
        if ( params.containsKey('cnv_method_eval') && params.cnv_method_eval ) {
            def _methods = params.cnv_method_eval.toString().split(',').collect { it.trim() }.findAll { it }
            def _ctl = file('NO_FILE_CTL')
            if ( params.containsKey('cnv_method_eval_controls') && params.cnv_method_eval_controls ) {
                _ctl = file(params.cnv_method_eval_controls)
            } else if ( params.exomedepth_ref_counts ) {
                // 2026-09-06: 対照 BAM を PoN から自動で探す (099 では rescued_bam しか見ておらず対照 0 本 → OFF-PEAK が停止)
                //   PoN dir = exomedepth/ の親 (例 twist/pon_v3_altrescue, bml_pon_v2)。候補: rescued_bam / input_bam_10 / bam / ../altrescue/bam
                def _p1 = new File(params.exomedepth_ref_counts.toString()).parentFile   // bml_pon_v2 (行列直下) or <pon>/exomedepth
                def _p2 = _p1.parentFile
                def _cands = [ new File(_p1, 'rescued_bam'), new File(_p1, 'input_bam_10'), new File(_p1, 'bam'),
                               new File(_p2, 'rescued_bam'), new File(_p2, 'input_bam_10'), new File(_p2, 'bam'),
                               new File(_p2.parentFile, 'altrescue/bam') ]
                if ( params.containsKey('cnv_method_eval_pon_bam_dir') && params.cnv_method_eval_pon_bam_dir ) _cands.add(0, new File(params.cnv_method_eval_pon_bam_dir.toString()))
                def _rb = _cands.find { it.isDirectory() && it.listFiles().any { f -> f.name.endsWith('.bam') } }
                if (_rb) {
                    // 2026-09-06: <bamdir>/../vcf/<id>.vcf.gz があれば 4 列目 (VCF) に入れる (ML-ExonCNV は対照 VCF 必須; 性別は BAM から推定)
                    def _vdir = new File(_rb.parentFile, 'vcf')
                    def _txt = _rb.listFiles().findAll { it.name.endsWith('.bam') }.sort { it.name }
                                   .collect { f -> [f.canonicalPath, f.name.replace('.bam','').replace('.altrescue','').replace('_fixed','')] }    → CASE06
                                   .collect { pr -> "${pr[0]}\t${pr[1]}\t\t${new File(_vdir, pr[1] + '.vcf.gz').isFile() ? new File(_vdir, pr[1] + '.vcf.gz').canonicalPath : ''}" }.join('\n') + '\n'
                    // ファイル名を内容の hash で決める: runName 入りだと毎回別入力になり 8 法全部が -resume でも再実行されていた (2026-09-06)
                    def _tsv = new File(workflow.workDir.toString(), "method_eval_controls_${_txt.md5().take(10)}.tsv")
                    if (!_tsv.isFile() || _tsv.text != _txt) _tsv.text = _txt
                    _ctl = file(_tsv.absolutePath)
                    log.info "CNV_METHOD_EVAL: controls = ${_rb} (${_tsv.text.readLines().size()} BAM)"
                } else {
                    log.warn "CNV_METHOD_EVAL: 同一キットの対照 BAM ディレクトリが見つからない (OFF-PEAK / ML-ExonCNV は not_run になる): ${_cands}"
                }
            }
            // 2026-09-06: XHMM .xcnv (DECoNT / CNV-espresso)、DV VCF (ML-ExonCNV)、standalone normalized_bins (ECOLE) を配線
            def _xcnv = (params.run_xhmm && params.xhmm_pon_depth_matrix)
                ? XHMM.out.cnv_tsv.map { m, t -> t }.ifEmpty(file('NO_FILE_XCNV')).first() : Channel.value(file('NO_FILE_XCNV'))
            // 2026-09-07: ML-ExonCNV は VCF の INFO/MQ を読む (GATK/bcftools 形式)。DeepVariant の VCF には MQ が無く KeyError → GATK 側を優先
            //   (mix + first は到着順で DV が選ばれ得るので使わない。GATK が無い run では NO_FILE → ML-ExonCNV は理由付き not_run)
            def _mevcf = GATK_DOWNSTREAM.out.quality_filtered_vcf.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_ME_VCF')).first()
            def _menb  = (params.run_cnv_wes_advanced && params.exomedepth_ref_counts)
                ? CNV_WES_ADVANCED.out.normalized_bins.ifEmpty(file('NO_FILE_NB')).first() : Channel.value(file('NO_FILE_NB'))
            // 省略入力は別名にする (同名 NO_FILE が複数あると Nextflow の input file name collision で落ちる)
            def _mesa  = (params.run_cnv_wes_advanced && params.exomedepth_ref_counts)
                ? CNV_WES_ADVANCED.out.segments.map { m, f -> f }.ifEmpty(file('NO_FILE_ME_SA')).first() : Channel.value(file('NO_FILE_ME_SA'))
            CNV_METHOD_EVAL( ch_bam_for_cnv, _methods, ch_fasta, ch_fasta_fai, ch_target_bed, _mevcf, _ctl, _xcnv, _menb, _mesa )
        }

        // ══════════════════════════════════════════════════════════════
        // ── Phase 2: CNV Ensemble + Downstream (常に実行) ──
        // Build channels with NO_FILE fallback for missing callers
        // ══════════════════════════════════════════════════════════════
        ch_sample_id = ch_bam_bai.map { meta, bam, bai -> meta.id }.first()

        // gCNV VCF: from GATK_GCNV_COHORT or NO_FILE (ifEmpty for errorStrategy=ignore)
        ch_gcnv_for_ensemble = _run_gcnv
            ? GATK_GCNV_COHORT.out.vcfs.flatten().map { it }.ifEmpty(file('NO_FILE_GCNV')).first()
            : Channel.value(file('NO_FILE_GCNV'))

        // ClinCNV TSV: from CLINCNV_CALL (cohort run emits all samples;
        // pick the proband's TSV by matching the sample id, falling back to
        // any non-PoN sample if no exact match).
        ch_clincnv_for_ensemble = _run_clincnv
            ? CLINCNV_CALL.out.cnv_calls.flatten()
                .filter { tsv -> !tsv.name.matches(/^S\d{3}_.*/) }
                .combine( ch_sample_id )
                .map { tsv, sid -> [tsv, sid, tsv.name.startsWith("${sid}_") ? 0 : 1] }
                .toSortedList { a, b -> a[2] <=> b[2] }
                .map { lst -> lst ? lst[0][0] : file('NO_FILE_CLINCNV') }
                .ifEmpty(file('NO_FILE_CLINCNV'))
            : Channel.value(file('NO_FILE_CLINCNV'))

        // ExomeDepth VCF
        ch_exomedepth_for_ensemble = _run_exomedepth
            ? ch_exomedepth_vcf.ifEmpty(file('NO_FILE_EXOMEDEPTH')).first()
            : Channel.value(file('NO_FILE_EXOMEDEPTH'))

        // CNVkit call.cns
        ch_cnvkit_for_ensemble = _run_cnvkit
            ? CNVKIT.out.call.map { meta, cns -> cns }.ifEmpty(file('NO_FILE_CNVKIT')).first()
            : Channel.value(file('NO_FILE_CNVKIT'))

        // XHMM TSV
        ch_xhmm_for_ensemble = (params.run_xhmm && params.xhmm_pon_depth_matrix)
            ? XHMM.out.cnv_tsv.map { meta, tsv -> tsv }.ifEmpty(file('NO_FILE_XHMM')).first()
            : Channel.value(file('NO_FILE_XHMM'))

        // 2026-09-06: 新しい read-depth 解析 (CNV_WES_ADVANCED の standalone) を ensemble の 1 caller として加える。
        //             新規法 (CNV_METHOD_EVAL) は params.cnv_method_eval_in_ensemble=true のときだけ (既定 false; OFF-PEAK が長い)
        def _ens_adv = params.run_cnv_wes_advanced && params.exomedepth_ref_counts
        def ch_ens_standalone = _ens_adv ? CNV_WES_ADVANCED.out.segments.map { m, f -> f }.ifEmpty(file('NO_FILE_ENS_SA')).first() : Channel.value(file('NO_FILE_ENS_SA'))
        def _ens_me_on = params.containsKey('cnv_method_eval_in_ensemble') && params.cnv_method_eval_in_ensemble && params.containsKey('cnv_method_eval') && params.cnv_method_eval
        def ch_ens_me = _ens_me_on ? CNV_METHOD_EVAL.out.results.collect().ifEmpty([file('NO_FILE_ENS_ME')]) : Channel.value([file('NO_FILE_ENS_ME')])
        CNV_ENSEMBLE_V2( ch_gcnv_for_ensemble, ch_clincnv_for_ensemble, ch_exomedepth_for_ensemble, ch_cnvkit_for_ensemble, ch_xhmm_for_ensemble, ch_ens_standalone, ch_ens_me, ch_sample_id )
        ch_versions = ch_versions.mix( CNV_ENSEMBLE_V2.out.versions )

        // ── ClassifyCNV (ACMG classification) ──
        CLASSIFYCNV( CNV_ENSEMBLE_V2.out.bed.map { bed -> [[id: 'cnv_ensemble_v2'], bed] } )
        ch_versions = ch_versions.mix( CLASSIFYCNV.out.versions )

        // ── CNV Ensemble Visualization (karyotype, ideogram, log2ratio, etc.) ──
        CNV_ENSEMBLE_VISUALIZE( CNV_ENSEMBLE_V2.out.bed )
        ch_versions = ch_versions.mix( CNV_ENSEMBLE_VISUALIZE.out.versions )

        // ── Control-FREEC Viewer型 全ゲノムCNVビュー (Mastrorosa et al. 2024) ──
        if ( _run_cnvkit ) {
            // def を外しワークフロースコープへ (2026-08-25: ビューア呼び出しを後段へ移したため)
            ch_case_counts = (params.run_xhmm && params.xhmm_pon_depth_matrix)
                ? XHMM.out.readcounts.map { m, f -> f }.ifEmpty(file('NO_FILE_RC')).first()
                : Channel.value(file('NO_FILE_RC'))
            ch_pon_matrix = params.xhmm_pon_depth_matrix
                ? Channel.value(file(params.xhmm_pon_depth_matrix))
                : Channel.value(file('NO_FILE_PM'))
            // CNV_FREEC_VIEWER は AnnotSV/集団頻度の後に移動 (2026-08-25): ラベル付き final TSV を待つ
        }

        // ── AnnotSV ──
        if ( params.run_annotsv ) {
            // gCNV AnnotSV (only if gCNV ran)
            if ( _run_gcnv ) {
                ch_gcnv_for_annotsv = GATK_GCNV_COHORT.out.vcfs.flatten()
                    .map { vcf ->
                        def sid = vcf.name.replaceAll('_gcnv_segments\\.vcf\\.gz$', '')
                        [[id: sid], vcf]
                    }
                ANNOTSV_GCNV( ch_gcnv_for_annotsv, 'gatk_gcnv_v2' )
            }

            // Ensemble AnnotSV (always)
            ch_ensemble_for_annotsv = CNV_ENSEMBLE_V2.out.bed.map { bed -> [[id: 'cnv_ensemble_v2'], bed] }
            ANNOTSV_ENSEMBLE( ch_ensemble_for_annotsv, 'cnv_ensemble_v2' )

            // ── gnomAD-SV / ToMMo JCNV 集団頻度アノテーション ──
            def gnomad_sv     = params.gnomad_sv_bed ? file(params.gnomad_sv_bed) : file('NO_FILE_GNOMAD_SV')
            def gnomad_sv_tbi = params.gnomad_sv_bed ? file("${params.gnomad_sv_bed}.tbi") : file('NO_FILE_GNOMAD_SV_TBI')
            def tommo_jcnv     = params.tommo_jcnv_bed ? file(params.tommo_jcnv_bed) : file('NO_FILE_TOMMO_JCNV')
            def tommo_jcnv_tbi = params.tommo_jcnv_bed ? file("${params.tommo_jcnv_bed}.tbi") : file('NO_FILE_TOMMO_JCNV_TBI')
            // Original ToMMo CNV VCF for correct CN1/CN3+ allele frequencies
            // (the legacy "typed" BED stores CN2/CN4 freqs which are NOT the same as AF_DEL/AF_DUP)
            def tommo_vcf      = params.tommo_jcnv_vcf ? file(params.tommo_jcnv_vcf) : file('NO_FILE_TOMMO_VCF')
            def tommo_vcf_tbi  = params.tommo_jcnv_vcf ? file("${params.tommo_jcnv_vcf}.tbi") : file('NO_FILE_TOMMO_VCF_TBI')
            def dgv_bl     = params.dgv_blacklist_bed   ? file(params.dgv_blacklist_bed)   : file('NO_FILE_DGV_BL')
            def encode_bl  = params.encode_blacklist_bed ? file(params.encode_blacklist_bed) : file('NO_FILE_ENCODE_BL')
            // JSV1 (Japanese long-read WGS SV) population frequency — optional
            def jsv1_bed   = params.jsv1_sv_bed ? file(params.jsv1_sv_bed) : file('NO_FILE_JSV1')
            def jsv1_tbi   = params.jsv1_sv_bed ? file("${params.jsv1_sv_bed}.tbi") : file('NO_FILE_JSV1_TBI')
            // 8.3KJPN-SV (Japanese short-read WGS SV, jMorp) — optional
            def kjpn83_bed = params.kjpn83_sv_bed ? file(params.kjpn83_sv_bed) : file('NO_FILE_KJPN83')
            def kjpn83_tbi = params.kjpn83_sv_bed ? file("${params.kjpn83_sv_bed}.tbi") : file('NO_FILE_KJPN83_TBI')
            // gCNV per-sample QC (is_outlier) — tightens the single-caller Tier-C gate when outlier
            // 2026-09-07: gCNV を走らせない run (BML: alt_guard で S001-100 モデルを使わない) では .out にアクセスできない
            ch_gcnv_qc = _run_gcnv ? GATK_GCNV_COHORT.out.qc.ifEmpty(file('NO_FILE_GCNV_QC')).first() : Channel.value(file('NO_FILE_GCNV_QC'))

            // Pass ClassifyCNV Scoresheet (downstream of CLASSIFYCNV step) for ACMG class lookup.
            ch_ccnv_scoresheet = CLASSIFYCNV.out.results
                .map { meta_x, dir -> file("${dir}/Scoresheet.txt") }
                .filter { it.exists() }
                .ifEmpty(file('NO_FILE_CCNV_SCORESHEET'))
                .first()

            CNV_SV_POPULATION_AF(
                ANNOTSV_ENSEMBLE.out.tsv,
                ch_ensemble_for_annotsv,
                gnomad_sv, gnomad_sv_tbi,
                tommo_jcnv, tommo_jcnv_tbi,
                tommo_vcf, tommo_vcf_tbi,
                dgv_bl, encode_bl,
                ch_ccnv_scoresheet,
                ch_gcnv_qc,
                jsv1_bed, jsv1_tbi,
                (params.target_bed ? file(params.target_bed) : file('NO_FILE_TARGET_BED')),
                ch_cnvkit_for_ensemble,
                (_run_gcnv ? GATK_GCNV_COHORT.out.denoised_cr.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_DENOISED_CR')).first() : Channel.value(file('NO_FILE_DENOISED_CR'))),
                kjpn83_bed, kjpn83_tbi,
                ch_input.map { it.hpo_terms ?: '' }.first(),
                (params.hpo_genemap ? file(params.hpo_genemap) : file('NO_FILE_HPO_GENEMAP')),
                DV_DOWNSTREAM.out.quality_filtered_vcf.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_SNV_VCF')).first()
            )
            ch_versions = ch_versions.mix( CNV_SV_POPULATION_AF.out.versions )
        }

        // ── CNV 4段階ビューア (2026-08-25 移動: cnv_ensemble_final.tsv のラベルを待ってから生成) ──
        if ( _run_cnvkit ) {
            // standalone (CNV_WES_ADVANCED) の結果を ⓪Summary/③④ に載せる (2026-09-05)
            def _adv_for_viewer = params.run_cnv_wes_advanced && params.exomedepth_ref_counts
            ch_viewer_seg = _adv_for_viewer ? CNV_WES_ADVANCED.out.segments.map { m, f -> f }.ifEmpty(file('NO_FILE_SEG')).first() : Channel.value(file('NO_FILE_SEG'))
            ch_viewer_se  = _adv_for_viewer ? CNV_WES_ADVANCED.out.single_exon.ifEmpty(file('NO_FILE_SE')).first() : Channel.value(file('NO_FILE_SE'))
            ch_viewer_cj  = _adv_for_viewer ? CNV_WES_ADVANCED.out.callability_json.ifEmpty(file('NO_FILE_CJ')).first() : Channel.value(file('NO_FILE_CJ'))
            ch_viewer_sx  = _adv_for_viewer ? PREP_CNV_WES.out.sex_check.ifEmpty(file('NO_FILE_SX')).first() : Channel.value(file('NO_FILE_SX'))
            ch_viewer_vcf = DV_DOWNSTREAM.out.quality_filtered_vcf.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_SNV_VCF')).first()
            ch_viewer_qc  = _adv_for_viewer ? CNV_WES_ADVANCED.out.sample_qc.ifEmpty(file('NO_FILE_QC')).first() : Channel.value(file('NO_FILE_QC'))
            ch_viewer_bait = _adv_for_viewer ? PREP_CNV_WES.out.bait_check.ifEmpty(file('NO_FILE_VBAIT')).first() : Channel.value(file('NO_FILE_VBAIT'))
            ch_viewer_exc  = _adv_for_viewer ? CNV_WES_ADVANCED.out.excluded.ifEmpty(file('NO_FILE_EXC')).first() : Channel.value(file('NO_FILE_EXC'))
            // 新規法の評価 (CNV_METHOD_EVAL) の method_eval/<method> を全部集めて渡す (無ければ placeholder 1 つ)
            ch_viewer_me   = (params.containsKey('cnv_method_eval') && params.cnv_method_eval)
                ? CNV_METHOD_EVAL.out.results.collect().ifEmpty([file('NO_FILE_ME')]) : Channel.value([file('NO_FILE_ME')])
            ch_viewer_etsv = params.run_annotsv \
                ? CNV_SV_POPULATION_AF.out.final_tsv.map { it instanceof List ? it[1] : it }.ifEmpty(file('NO_FILE_ETSV')).first() \
                : Channel.value(file('NO_FILE_ETSV'))
            CNV_FREEC_VIEWER(
                CNVKIT.out.cnr,
                ch_cnvkit_for_ensemble,
                CNV_ENSEMBLE_V2.out.bed.first(),
                ch_case_counts,
                ch_pon_matrix,
                ch_bam_for_cnv.first(),
                ch_viewer_etsv,
                ch_viewer_seg, ch_viewer_se, ch_viewer_cj, ch_viewer_sx,
                ch_viewer_vcf,
                ch_viewer_qc,
                ch_viewer_bait,
                ch_viewer_exc,
                ch_viewer_me,
                ((params.run_cnv_wes_advanced && params.exomedepth_ref_counts) ? CNV_WES_ADVANCED.out.normalized_bins.ifEmpty(file('NO_FILE_VNB')).first() : Channel.value(file('NO_FILE_VNB')))
            )
            ch_versions = ch_versions.mix( CNV_FREEC_VIEWER.out.versions )
        }

        // ── RankVar 第2ランカー (WGLab/RankVar, 既定OFF; install_rankvar.sh 導入後に有効) ──
        if ( params.run_rankvar ) {
            RANKVAR(
                DV_DOWNSTREAM.out.quality_filtered_vcf.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_SNV_VCF')).first(),
                GATK_DOWNSTREAM.out.quality_filtered_vcf.map { it instanceof List ? it[-1] : it }.ifEmpty(file('NO_FILE_SNV_VCF_GATK')).first(),
                ch_input.map { it.hpo_terms ?: '' }.first()
            )
            ch_versions = ch_versions.mix( RANKVAR.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 8b: CNV IGV Session (gCNV必須 - denoised_cr依存)
        // ═══════════════════════════════════════════════════════════════════
        if ( _run_gcnv && params.run_cnv_igv_session != false ) {
            ch_denoised_cr = GATK_GCNV_COHORT.out.denoised_cr
                .flatten()
                .map { cr ->
                    def sid = cr.name.replaceAll('_gcnv_denoised_cr\\.tsv$', '')
                    [[id: sid], cr]
                }

            ch_igv_cr_bam = ch_denoised_cr.join( ch_bam_bai )
            ch_igv_input = ch_igv_cr_bam
                .combine( CNV_ENSEMBLE_V2.out.bed.first() )

            def igv_ctrl_dir = params.gcnv_ref_panel_denoised_cr_dir
                ? file(params.gcnv_ref_panel_denoised_cr_dir) : file('NO_CTRL_DIR')
            def igv_panel_stats = params.cnv_igv_panel_stats
                ? file(params.cnv_igv_panel_stats) : file('NO_PANEL_STATS')

            CNV_IGV_SESSION( ch_igv_input, igv_ctrl_dir, igv_panel_stats )
            ch_versions = ch_versions.mix( CNV_IGV_SESSION.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 9: SV解析 (Manta + Delly + Smoove → SURVIVOR)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_sv_analysis ) {
            SV_ANALYSIS( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_delly_exclude )
            ch_versions = ch_versions.mix( SV_ANALYSIS.out.versions )
        }

        // Step 10: ExpansionHunter + Stranger は SEX_CHECK の後 (Step 10h) に移動
        //   (推定性別を EH に渡すため。SEX_CHECK.out を参照するには宣言順が必要)

        // ═══════════════════════════════════════════════════════════════════
        // Step 10b: SCRAMble (Mobile Element Insertion Detection)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_scramble != false ) {
            SCRAMBLE( ch_bam_bai, ch_fasta )
            ch_versions = ch_versions.mix( SCRAMBLE.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 10c: PromoterAI (Promoter Variant Expression Impact - GPU)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_promoterai == true || params.run_promoterai == 'true' ) {
            def promoter_bed = file(params.promoter_bed)
            def panel_dir = params.gene_panel_dir ?: '/data/extradrive3/reference/gene_panels'
            // Honor ALL GUI-checked panels: concatenate their gene lists.
            // If none checked → skip PromoterAI (avoid implicit DDG2P default
            // that runs on 2,196 genes the user never selected).
            def panel_gene_file = file('NO_FILE_PANEL')
            def run_promoterai_now = true
            if ( params.gene_panel ) {
                def panels = params.gene_panel.toString().split(',').collect { it.trim() }.findAll { it }
                def all_genes = [] as Set
                def header = null
                panels.each { p ->
                    def fpath = file("${panel_dir}/${p}.tsv")
                    if ( fpath.exists() ) {
                        fpath.eachLine { line, idx ->
                            if ( idx == 1 ) { header = line }
                            else { all_genes.add(line.split('\t')[0].trim()) }
                        }
                    } else {
                        log.warn "Panel file not found: ${fpath}"
                    }
                }
                if ( all_genes.size() > 0 ) {
                    def combined = file("${workDir}/promoterai_panel_combined.tsv")
                    combined.text = (header ?: 'Gene') + '\n' + all_genes.sort().join('\n') + '\n'
                    panel_gene_file = combined
                    log.info "PromoterAI: filtering by ${panels.size()} panel(s) = ${all_genes.size()} genes"
                } else {
                    log.warn "PromoterAI: no genes found in selected panels — skipping PromoterAI"
                    run_promoterai_now = false
                }
            } else {
                log.warn "PromoterAI: no gene panel checked in GUI — skipping (was implicitly DDG2P before)"
                run_promoterai_now = false
            }
            if ( run_promoterai_now ) {
                ch_promoterai_input = DV_DOWNSTREAM.out.vep_vcf
                    .join( DV_DOWNSTREAM.out.vep_vcf_tbi )
                PROMOTERAI( ch_promoterai_input, ch_fasta, promoter_bed, panel_gene_file )
                ch_versions = ch_versions.mix( PROMOTERAI.out.versions )
            }
        }

        // ── SpliceAI Local: re-score panel gene variants (CPU) ──
        // Same union-of-checked-panels logic as PromoterAI (above).
        if ( params.run_spliceai_local == true || params.run_spliceai_local == 'true' ) {
            def panel_gene_file_sa = file('NO_FILE_PANEL')
            def run_spliceai_now = true
            if ( params.gene_panel ) {
                def panel_dir_sa = params.gene_panel_dir ?: '/data/extradrive3/reference/gene_panels'
                def panels_sa = params.gene_panel.toString().split(',').collect { it.trim() }.findAll { it }
                def all_genes_sa = [] as Set
                def header_sa = null
                panels_sa.each { p ->
                    def fpath = file("${panel_dir_sa}/${p}.tsv")
                    if ( fpath.exists() ) {
                        fpath.eachLine { line, idx ->
                            if ( idx == 1 ) { header_sa = line }
                            else { all_genes_sa.add(line.split('\t')[0].trim()) }
                        }
                    }
                }
                if ( all_genes_sa.size() > 0 ) {
                    def combined_sa = file("${workDir}/spliceai_panel_combined.tsv")
                    combined_sa.text = (header_sa ?: 'Gene') + '\n' + all_genes_sa.sort().join('\n') + '\n'
                    panel_gene_file_sa = combined_sa
                    log.info "SpliceAI Local: filtering by ${panels_sa.size()} panel(s) = ${all_genes_sa.size()} genes"
                } else {
                    log.warn "SpliceAI Local: no genes in panels — skipping"
                    run_spliceai_now = false
                }
            } else {
                log.warn "SpliceAI Local: no gene panel checked — skipping"
                run_spliceai_now = false
            }
            if ( run_spliceai_now ) {
                SPLICEAI_LOCAL( DV_DOWNSTREAM.out.af_filtered_vcf, ch_fasta, panel_gene_file_sa )
                ch_versions = ch_versions.mix( SPLICEAI_LOCAL.out.versions )
            }
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 10d: Mosdepth — already executed in Step 7-8 prerequisites
        // (See AUTO_DOWNSAMPLE block above; MOSDEPTH output is reused.)
        // ═══════════════════════════════════════════════════════════════════

        // ═══════════════════════════════════════════════════════════════════
        // Step 10e: bcftools roh (Runs of Homozygosity)
        // ═══════════════════════════════════════════════════════════════════
        // GATK VCFからROH検出 (AF_FILTER後のVCFを使用)
        ch_roh_vcf = GATK_DOWNSTREAM.out.af_filtered_vcf
        BCFTOOLS_ROH( ch_roh_vcf, ch_fasta )
        ch_versions = ch_versions.mix( BCFTOOLS_ROH.out.versions )

        // ═══════════════════════════════════════════════════════════════════
        // Step 10f: PLINK ROH (ROH統計 + FROH)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_plink_roh != false ) {
            // PLINK requires ref/ref sites; use quality-filtered VCF (before AF filter)
            PLINK_ROH( GATK_DOWNSTREAM.out.quality_filtered_vcf )
            ch_versions = ch_versions.mix( PLINK_ROH.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 10g: WhatsHap Phasing (リードベースフェージング)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_whatshap != false ) {
            WHATSHAP(
                GATK_DOWNSTREAM.out.af_filtered_vcf,
                ch_bam_bai,
                ch_fasta,
                ch_fasta_fai
            )
            ch_versions = ch_versions.mix( WHATSHAP.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 10h: QC — VerifyBamID + Sex Check + Ancestry
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_verifybamid != false ) {
            ch_svd_prefix = params.verifybamid_svd_prefix ?
                Channel.fromPath(params.verifybamid_svd_prefix) :
                Channel.value(file('NO_FILE'))
            VERIFYBAMID( ch_bam_bai, ch_fasta, ch_svd_prefix )
            ch_versions = ch_versions.mix( VERIFYBAMID.out.versions )
        }

        // Sex Check (mosdepth outputを利用)
        // Sex Check: multi-evidence (mosdepth + BAM + VCF)
        SEX_CHECK(
            MOSDEPTH.out.summary,
            ch_bam_bai,
            GATK_DOWNSTREAM.out.af_filtered_vcf
        )
        ch_versions = ch_versions.mix( SEX_CHECK.out.versions )

        // ═══════════════════════════════════════════════════════════════════
        // Step 10 (SEX_CHECK 後に移動): ExpansionHunter (STRリピート伸長) + Stranger
        //   - サンプルシート sex=unknown でも SEX_CHECK の推定性別で X 連鎖座位を
        //     正しい倍数性でコールする
        //   - カタログ既定 = stranger 同梱 hg38 (51座位, 病的閾値つき)。EH/Stranger で共有
        //   - Stranger は判定 TSV (深度・リード支持・評価可否) + REViewer 図を出力
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_expansion_hunter != false ) {
            ch_repeat_catalog = params.expansion_hunter_catalog
                ? Channel.value(file(params.expansion_hunter_catalog))
                : Channel.value(file('NO_FILE'))
            ch_eh_input = ch_bam_bai
                .join( SEX_CHECK.out.result, remainder: true )
                .map { meta, bam, bai, sex -> [ meta, bam, bai, sex ?: file('NO_SEX_CHECK') ] }
            EXPANSION_HUNTER( ch_eh_input, ch_fasta, ch_repeat_catalog )
            ch_versions = ch_versions.mix( EXPANSION_HUNTER.out.versions )

            if ( params.run_stranger != false ) {
                ch_stranger_input = EXPANSION_HUNTER.out.vcf
                    .join( EXPANSION_HUNTER.out.json )
                    .join( EXPANSION_HUNTER.out.realigned_bam )
                    .join( EXPANSION_HUNTER.out.sex )
                STRANGER( ch_stranger_input, ch_fasta, ch_repeat_catalog )
                ch_versions = ch_versions.mix( STRANGER.out.versions )
            }
        }

        // Ancestry Estimation (somalier)
        if ( params.run_ancestry ) {
            ch_somalier_sites = params.somalier_sites ?
                Channel.fromPath(params.somalier_sites) :
                Channel.value(file('NO_FILE'))
            ANCESTRY_ESTIMATION( ch_bam_bai, ch_fasta, ch_fasta_fai, ch_somalier_sites )
            ch_versions = ch_versions.mix( ANCESTRY_ESTIMATION.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 10i: HLA Typing (with optional one-time graph auto-download)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_hla ) {
            if ( params.hla_auto_download ) {
                HLA_LA_DOWNLOAD_GRAPH()
                ch_versions = ch_versions.mix( HLA_LA_DOWNLOAD_GRAPH.out.versions )
                // Gate HLA_TYPING on the download marker so it only runs after graph is ready
                ch_hla_graph = HLA_LA_DOWNLOAD_GRAPH.out.marker
                    .map { marker -> file(params.hla_graph_dir) }
            } else {
                ch_hla_graph = params.hla_graph_dir ?
                    Channel.fromPath(params.hla_graph_dir) :
                    Channel.value(file('NO_FILE'))
            }
            HLA_TYPING( ch_bam_bai, ch_hla_graph )
            ch_versions = ch_versions.mix( HLA_TYPING.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 10j: PharmCAT (薬理ゲノミクス)
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_pharmcat ) {
            // Optionally left-merge missing PGx positions as reference calls
            // so PharmCAT can genotype the full PGx locus set even when
            // capture didn't cover them (typical for clinical exomes).
            // Use the QUALITY-filtered (pre-AF) VCF: PharmCAT star alleles depend
            // on COMMON PGx variants (e.g. CYP2C19*2), which the AF filter strips.
            // Feeding af_filtered would leave nearly all PGx loci absent → the
            // prep fills them with 0/0 → every gene wrongly called *1/*1 reference.
            if ( params.pharmcat_merge_pgx_bed && params.pharmcat_pgx_bed ) {
                PHARMCAT_PREP_VCF(
                    GATK_DOWNSTREAM.out.quality_filtered_vcf,
                    ch_fasta,
                    ch_fasta_fai,
                    file(params.pharmcat_pgx_bed)
                )
                ch_versions = ch_versions.mix( PHARMCAT_PREP_VCF.out.versions )
                // PHARMCAT_PREP_VCF emits (meta, vcf, tbi); PHARMCAT input is (meta, vcf)
                PHARMCAT( PHARMCAT_PREP_VCF.out.vcf.map { meta, vcf, tbi -> tuple(meta, vcf) }, ch_fasta )
            } else {
                PHARMCAT( GATK_DOWNSTREAM.out.quality_filtered_vcf, ch_fasta )
            }
            ch_versions = ch_versions.mix( PHARMCAT.out.versions )
        }

        // ═══════════════════════════════════════════════════════════════════
        // Step 11: mtDNA解析 (Mosaic Mutect2 はオプション)
        // ═══════════════════════════════════════════════════════════════════
        MOSAIC_MTDNA(
            ch_bam_bai, ch_fasta, ch_fasta_fai, ch_fasta_dict,
            ch_gnomad_mt_vcf, ch_gnomad_mt_tbi,
            ch_mitomap_vcf, ch_mitomap_tbi,
            ch_apogee2_vcf, ch_apogee2_tbi
        )
        ch_versions = ch_versions.mix( MOSAIC_MTDNA.out.versions )

        // ═══════════════════════════════════════════════════════════════════
        // Step 12: 統合レポート
        // ═══════════════════════════════════════════════════════════════════
        if ( params.run_unified_sv_cnv_report ) {
            ch_unified_trigger = ch_versions.collect()
                .map { items -> items.size() }
            ch_sid = ch_bam_bai.map { meta, bam, bai -> meta.id }.first()
            UNIFIED_SV_CNV_REPORT(
                ch_unified_trigger, ch_sid,
                Channel.value('NA'), Channel.value('NA'),
                Channel.value('Singleton')
            )
            ch_versions = ch_versions.mix( UNIFIED_SV_CNV_REPORT.out.versions )
        }
    }

    // ═════════════════════════════════════════════════════════════════════════
    // Final: Pipeline Summary
    // ═════════════════════════════════════════════════════════════════════════
    ch_summary_trigger = ch_versions.collect()
        .map { items -> [ [id: 'pipeline'], items.size() ] }
    PIPELINE_SUMMARY( ch_summary_trigger )

    // ── clinical_master.xlsx: integrated + unified_pathogenic を統合 (旧bash Step21 相当) ──
    // PIPELINE_SUMMARY 完了後に走らせ、両レポートが出揃ってから unify する。
    CLINICAL_MASTER( PIPELINE_SUMMARY.out.html.map { meta, html -> html } )
}
