#!/usr/bin/env nextflow

/*
 * ═══════════════════════════════════════════════════════════════════════════════
 * NGS Pipeline v6.1 — Nextflow DSL2 Entry Point
 * ═══════════════════════════════════════════════════════════════════════════════
 *
 * Clinical WGS/WES analysis pipeline supporting Trio and Singleton modes.
 *
 * Usage:
 *   nextflow run main.nf -profile conda,local --input samplesheet.csv --mode trio
 *   nextflow run main.nf -profile test,conda               # CI test
 *   nextflow run main.nf -profile docker,gpu --mode singleton --input samples.csv
 *
 * Modes:
 *   trio          - Family-based analysis (proband + parents), 23 steps
 *   singleton     - Single sample analysis, 20 steps
 *   vcf_trio      - VCF-start trio analysis (skip QC/Alignment/Calling)
 *   vcf_singleton - VCF-start singleton analysis (skip QC/Alignment/Calling)
 *
 * Profiles:
 *   conda           - Use existing conda environments
 *   docker          - Use Docker containers
 *   singularity     - Use Singularity containers
 *   gpu             - Enable GPU acceleration
 *   local           - Local workstation resources
 *   test            - Minimal test profile for CI
 *   clinical_minimal - Clinical essentials only
 *
 * ═══════════════════════════════════════════════════════════════════════════════
 */

nextflow.enable.dsl = 2

// ─── Capture kit (Bait) 自動判定 ──────────────────────────────────────────────
// 命名規則: t2m/Twist → Twist Exome ／ v6 → SureSelect V6 ／ BML → Nanbyome
// params.capture_kit='auto' のとき samplesheet の中身から判定し、target_bed と
// CNV参照 (gCNVモデル/ExomeDepth ref/ClinCNV ref) を「既定値のままの項目だけ」
// キット一致のものへ差し替える（CLIで明示指定した値は上書きしない）。
def _detect_capture_kit() {
    def kit = (params.capture_kit ?: 'auto').toString().toLowerCase()
    if (kit in ['twist', 'ssv6', 'nanbyome', 'off']) return kit
    try {
        def txt = new File(params.input.toString()).text
        def hits = [twist: 0, ssv6: 0, nanbyome: 0]
        txt.readLines().drop(1).each { line ->
            def l = line.toLowerCase()
            if (l =~ /t2m|twist/)      hits.twist++
            else if (l =~ /(^|[_\W])v6([_\W]|$)|_v6_/) hits.ssv6++
            else if (l =~ /bml/)       hits.nanbyome++
        }
        def nonzero = hits.findAll { it.value > 0 }
        if (nonzero.size() == 1) return nonzero.keySet().first()
        if (nonzero.size() > 1) {
            log.warn "[capture_kit] サンプルシートに複数キットの命名が混在: ${hits} — 自動差し替えを停止 (既定targetのまま)"
            return 'off'
        }
    } catch (Exception e) {
        log.warn "[capture_kit] 自動判定不可 (${e.message}) — 既定targetのまま"
    }
    return 'off'
}

def _NANBYOME_DEFAULTS = [
    target_bed:            '/data/extradrive3/reference/20260318_ReadCount/Target_CoveredRegion_hg38_Nanbyome_Sep2024_hg38.bed',
    gcnv_saved_model_dir:  '/data/extradrive3/reference/20260318_ReadCount/gcnv_model/gcnv-model',
    gcnv_saved_ploidy_dir: '/data/extradrive3/reference/20260318_ReadCount/gcnv_model/ploidy-calls',
    exomedepth_ref_counts: '/data/extradrive3/reference/20260318_ReadCount/exomedepth_reference_counts.tsv',
    clincnv_ref_panel_dir: '/data/extradrive3/reference/20260318_ReadCount/ClinCNV_bed',
    // conf/references.config の既定 (旧 10-normals) — kit 差し替え対象として登録
    cnvkit_pon_reference:  '/data/extradrive3/reference/cnv_pon/cnvkit_reference_10normals.cnn',
]

def _resolved_kit = _detect_capture_kit()
// 2026-09-05: nanbyome も差し替え対象 (既定の S001-100 legacy → BML PoN v2 alt-rescue)。
// CLI で既定値から変更済みの項目は尊重する (_NANBYOME_DEFAULTS と一致する項目だけ差し替え)。
if (_resolved_kit != 'off') {
    def assets = params.kit_assets[_resolved_kit]
    def applied = []
    def disabled = (assets.disable_callers ?: []) as List
    def kitmap = [target_bed: 'bed', gcnv_saved_model_dir: 'gcnv_model',
                  gcnv_saved_ploidy_dir: 'gcnv_ploidy',
                  exomedepth_ref_counts: 'exomedepth_ref',
                  clincnv_ref_panel_dir: 'clincnv_ref_dir',
                  xhmm_pon_depth_matrix: 'xhmm_matrix',
                  cnvkit_pon_reference: 'cnvkit_ref']
    def pkey_caller = [gcnv_saved_model_dir: 'gatk_gcnv', gcnv_saved_ploidy_dir: 'gatk_gcnv',
                       clincnv_ref_panel_dir: 'clincnv']
    kitmap.each { pkey, akey ->
        def newval = assets[akey]
        // CLI明示指定(=既定値から変更済み)は尊重。既定値のままの項目だけ差し替え
        if (params[pkey] == _NANBYOME_DEFAULTS[pkey]) {
            if (newval) {
                params[pkey] = newval
                applied << pkey
            } else if (!disabled.contains(pkey_caller[pkey])) {
                log.warn "[capture_kit=${_resolved_kit}] ${pkey} のキット一致アセット未整備 — " +
                         "既定(Nanbyome)のまま実行するとBait不一致で偽陽性CNVが増えます (kit_assets を整備してください)"
            }
        }
    }
    // PoN 側に対応モデルが無い caller は OFF (旧参照と組むと整列方式不一致で偽CNV)
    disabled.each { c ->
        def rk = "run_${c}".toString()   // GString キーは String と一致しないため toString
        if (params[rk] != false && params[rk] != 'false') {
            params[rk] = false
            applied << "run_${c}=false"
        }
    }
    // 計数法 / MAPQ 閾値は PoN と必ず一致させる (xhmm.nf / cnvkit.nf が参照)
    ['xhmm_count_method', 'cnvkit_min_mapq'].each { k ->
        if (assets[k] != null) { params[k] = assets[k]; applied << k }
    }
    // PoN が alt-rescue 版なら患者側も ALT_RESCUE を有効化 (整列方式の不一致 = ALT 領域の偽 DUP を防ぐ)
    if (assets.alt_rescue && !params.run_alt_rescue) {
        params.run_alt_rescue = true
        applied << 'run_alt_rescue'
    }
    log.info "[capture_kit] 判定=${_resolved_kit}  差し替え: ${applied ?: 'なし'}"
} else {
    log.info "[capture_kit] 判定=${_resolved_kit} (差し替えなし)"
}

// ─── Validate parameters ─────────────────────────────────────────────────────

def helpMessage() {
    log.info """
    ═══════════════════════════════════════════════════════════════════════════
    NGS Pipeline v${workflow.manifest.version}
    ═══════════════════════════════════════════════════════════════════════════

    Usage:
      nextflow run main.nf --input <samplesheet.csv> --mode <mode> -profile <profile>

    Required:
      --input         Path to samplesheet CSV
      --mode          Analysis mode (default: trio)
                      trio          - Full pipeline from FASTQ (family)
                      singleton     - Full pipeline from FASTQ (single)
                      vcf_trio      - Start from VCF (family)
                      vcf_singleton - Start from VCF (single)

    Samplesheet format - FASTQ mode (CSV):
      sample,fastq_1,fastq_2,family_id,role,sex
      proband,/path/to/R1.fq.gz,/path/to/R2.fq.gz,FAM001,proband,male
      father,/path/to/R1.fq.gz,/path/to/R2.fq.gz,FAM001,father,male
      mother,/path/to/R1.fq.gz,/path/to/R2.fq.gz,FAM001,mother,female

    Samplesheet format - VCF mode (CSV):
      sample,vcf,bam,bai,family_id,role,sex
      proband,/path/to/proband.vcf.gz,/path/to/proband.bam,/path/to/proband.bai,FAM001,proband,male
      father,/path/to/father.vcf.gz,,,,father,male
      mother,/path/to/mother.vcf.gz,,,,mother,female
      (BAM/BAI optional: if provided, SV/CNV/Repeat/ME analyses run too)

    Options:
      --outdir        Output directory (default: results)
      --ped           PED file for inheritance analysis
      --help          Show this help message

    Profiles:
      -profile conda            Use conda environments
      -profile docker           Use Docker containers
      -profile singularity      Use Singularity containers
      -profile gpu              Enable GPU acceleration
      -profile test,conda       CI test with minimal data
      -profile clinical_minimal Clinical essentials only

    ═══════════════════════════════════════════════════════════════════════════
    """.stripIndent()
}

if ( params.containsKey('help') ) {
    helpMessage()
    exit 0
}

if ( !params.input ) {
    log.error "ERROR: --input samplesheet is required"
    helpMessage()
    exit 1
}

// ─── Validate critical reference files ──────────────────────────────────────

def validateRefFile(path, name) {
    // -stub-run (CI) では実ファイルを使わないので参照ファイルの存在確認を省く
    if ( workflow.stubRun ) return
    if ( path && !file(path).exists() ) {
        log.error "ERROR: ${name} not found: ${path}"
        exit 1
    }
}

validateRefFile( params.fasta,       'Reference FASTA' )
validateRefFile( params.fasta_fai,   'Reference FASTA index' )
validateRefFile( params.known_sites, 'Known sites VCF' )
validateRefFile( params.vep_cache,   'VEP cache directory' )

// ─── Include workflows ───────────────────────────────────────────────────────

include { TRIO      } from './workflows/trio'
include { SINGLETON } from './workflows/singleton'
include { VCF_START } from './workflows/vcf_start'
include { DUMP_SOFTWARE_VERSIONS } from './modules/local/dump_versions'

// ─── Main entry point ────────────────────────────────────────────────────────

workflow {
    // Parse samplesheet
    ch_input = Channel.fromPath( params.input, checkIfExists: true )
        .splitCsv( header: true, strip: true )

    // Print pipeline info
    def is_vcf_mode = params.mode.startsWith('vcf_')
    log.info """
    ═══════════════════════════════════════════════════════════════════════════
    NGS Pipeline v${workflow.manifest.version}
    ═══════════════════════════════════════════════════════════════════════════
    Mode        : ${params.mode}${is_vcf_mode ? ' (VCF start - skip QC/Align/Call)' : ''}
    Input       : ${params.input}
    Output      : ${params.outdir}
    Reference   : ${params.fasta}
    Profile     : ${workflow.profile}
    ───────────────────────────────────────────────────────────────────────────
    ${is_vcf_mode ? 'VEP Annotate: true' : 'DeepVariant : ' + params.run_deepvariant}
    ${is_vcf_mode ? 'Slivar      : true' : 'GATK        : ' + params.run_gatk}
    SV Analysis : ${params.run_sv_analysis}
    CNVkit      : ${params.run_cnvkit}
    Exomiser    : ${params.run_exomiser}
    WhatsHap    : ${params.run_whatshap}
    MEGAnE      : ${params.run_megane}
    PromoterAI  : ${params.run_promoterai}
    ═══════════════════════════════════════════════════════════════════════════
    """.stripIndent()

    // Route to appropriate workflow
    if ( params.mode == 'trio' ) {
        TRIO( ch_input )
        ch_versions = TRIO.out.versions
    } else if ( params.mode == 'singleton' ) {
        SINGLETON( ch_input )
        ch_versions = SINGLETON.out.versions
    } else if ( params.mode == 'vcf_trio' || params.mode == 'vcf_singleton' ) {
        VCF_START( ch_input )
        ch_versions = VCF_START.out.versions
    } else {
        log.error "ERROR: Unknown mode '${params.mode}'. Use 'trio', 'singleton', 'vcf_trio', or 'vcf_singleton'."
        exit 1
    }

    // Aggregate all software versions into a single file
    DUMP_SOFTWARE_VERSIONS(
        ch_versions.unique().collectFile( name: 'collated_versions.yml', newLine: true )
    )
}

// ─── Completion handler ──────────────────────────────────────────────────────

workflow.onComplete {
    log.info """
    ═══════════════════════════════════════════════════════════════════════════
    Pipeline completed ${workflow.success ? 'successfully' : 'with errors'}
    ───────────────────────────────────────────────────────────────────────────
    Duration    : ${workflow.duration}
    CPU hours   : ${workflow.stats?.computeTimeFmt ?: '-'}
    Peak memory : ${workflow.stats?.peakMemory ? String.format('%.1f GB', workflow.stats.peakMemory / 1073741824.0) : '-'}
    Exit status : ${workflow.exitStatus}
    Output      : ${params.outdir}
    Timeline    : ${params.tracedir}/timeline.html
    Report      : ${params.tracedir}/report.html
    ═══════════════════════════════════════════════════════════════════════════
    """.stripIndent()
}
