// ─────────────────────────────────────────────────────────────────────────────
// CNV_WES_ADVANCED — optional read-depth refinement via the standalone
// scripts/cnv_wes_pipeline package (decoupled from the 5-caller ensemble).
//
// Adds, on top of the existing ensemble: SVD/PCA denoise (CoNIFER/XHMM, made
// CNV-signal-aware), per-sample significance gate (FP control), BAF integration
// (VizCNV), optional ECOLE transformer confirmation (Mandiracioglu 2024), ACMG/
// ClinGen + StrVCTVRE annotation, and a publication-grade chromosome view.
//
// OFF by default (params.run_cnv_wes_advanced=false) — opt-in from the GUI.
//
// INPUT CONTRACT: the four standalone TSVs must be prepared upstream from the
// cohort read counts (CollectReadCounts) + AnnotateIntervals (GC/mappability):
//   counts.tsv            sample_id,chrom,start,end,target_id,gene,raw_count   (proband + PoN)
//   target_annotation.tsv chrom,start,end,target_id,gc,mappability,exon_length
//   sample_metadata.tsv   sample_id,batch,sex,affected_status
//   chrom_sizes.tsv       chrom,size
// See cnv_wes_pipeline/README.md for the schema. A PREP_CNV_WES process (TODO,
// validate against real GATK count format) should emit this tuple.
// ─────────────────────────────────────────────────────────────────────────────
// PREP_CNV_WES — build the four standalone input TSVs from existing pipeline
// artefacts: ExomeDepth reference matrix (panel) + proband bedtools multicov.
process PREP_CNV_WES {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/${meta.id}/cnv_wes_advanced", mode: 'copy', pattern: 'cnv_wes_inputs/sex_check.tsv'
    publishDir "${params.outdir}/${meta.id}/cnv_wes_advanced", mode: 'copy', pattern: 'cnv_wes_inputs/bait_check.*'
    publishDir "${params.outdir}/${meta.id}/cnv_wes_advanced", mode: 'copy', pattern: 'cnv_wes_inputs/ref_excluded_samples.txt'

    when:
    params.run_cnv_wes_advanced

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta_fai
    path target_bed
    path ref_counts          // ExomeDepth reference panel matrix
    path annotated_intervals // GATK AnnotateIntervals (GC/MAPPABILITY) or NO_FILE — mappability フィルタに必須
    val  cnv_wes_dir

    output:
    tuple val(meta), path("cnv_wes_inputs/counts.tsv"),
                     path("cnv_wes_inputs/target_annotation.tsv"),
                     path("cnv_wes_inputs/sample_metadata.tsv"),
                     path("cnv_wes_inputs/chrom_sizes.tsv"), emit: inputs
    path "cnv_wes_inputs/sex_check.tsv", emit: sex_check, optional: true
    path "cnv_wes_inputs/bait_check.json", emit: bait_check, optional: true
    path "cnv_wes_inputs/ref_excluded_samples.txt", emit: ref_excluded, optional: true   // 参照から除いた検体本人/同一家系 (2026-09-07)
    path "cnv_wes_inputs", emit: inputs_dir

    script:
    def sex = (meta.sex ?: 'unknown')
    def ann = !annotated_intervals.name.startsWith('NO_FILE') ? "--annotated-intervals ${annotated_intervals}" : ''
    // 2026-09-05: 1bp SNP プローブ密集ターゲットの統合 (偽 High DEL / 偽 Pathogenic の原因) — 0 で無効
    def merge = "--merge-gap ${params.cnv_wes_merge_gap ?: 0} --min-target-size ${params.cnv_wes_min_target_size ?: 0}"
    // 2026-09-06: Twist 等の 3 列 BED は遺伝子名が無く dosage 判定 (TSC2 等) が空振りする → GENCODE exon BED で付与
    def gene_bed = params.cnv_wes_gene_bed ?: ''
    // 2026-09-06: 捕捉キット / 参照 BED / PoN の整合を自動点検 (params.cnv_kit_beds = 'twist=/..bed,nanbyome=/..bed,ssv6=/..bed')
    def kit_args = (params.cnv_kit_beds ?: '').toString().split(',').collect { it.trim() }.findAll { it && it.contains('=') }
        .collect { "--kit ${it}" }.join(' ')
    """
    # -q 20: PoN 側の参照行列 (script_memo: bedtools multicov -q 20) とカウント条件を揃える。
    # 揃えないと低 MAPQ 領域で proband だけ過大カウントになり系統的な偽 CNV を生む。
    bedtools multicov -q 20 -bams ${bam} -bed ${target_bed} > proband_counts.bed
    GB_ARG=""; GB="${gene_bed}"; [ -n "\$GB" ] && [ -s "\$GB" ] && GB_ARG="--gene-bed \$GB"
    python ${cnv_wes_dir}/prep_cnv_wes.py \\
        --ref-counts ${ref_counts} \\
        --proband-counts proband_counts.bed \\
        --proband-id ${meta.id} \\
        --proband-sex ${sex} \\
        --target-bed ${target_bed} \\
        --fai ${fasta_fai} ${ann} ${merge} \$GB_ARG \\
        --outdir cnv_wes_inputs

    # ── 捕捉キット (bait) と参照 BED / PoN の整合 (ガイド §5; 2026-09-06) ──
    #   A. target BED = 既知キットのどれか  B. PoN 行列の区間 = target BED  C. BAM のキット固有領域の深度からキット推定
    #   FAIL (キット不一致 / PoN 不一致) は cnv_wes_pipeline.py --bait-check で High → ReviewRequired に降格される
    if [ -n "${kit_args}" ]; then
        python ${cnv_wes_dir}/cnv_bait_check.py --bam ${bam} --target-bed ${target_bed} ${kit_args} \\
            --ref-counts ${ref_counts} --sample ${meta.id} --out-prefix cnv_wes_inputs/bait_check || echo "bait check warning (non-fatal)"
    fi
    """

    stub:
    """
    mkdir -p cnv_wes_inputs
    for f in counts target_annotation sample_metadata chrom_sizes; do touch cnv_wes_inputs/\$f.tsv; done
    """
}


process CNV_WES_ADVANCED {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/${meta.id}/cnv_wes_advanced", mode: 'copy'

    when:
    params.run_cnv_wes_advanced

    input:
    tuple val(meta), path(counts), path(target_annotation), path(sample_metadata), path(chrom_sizes)
    path baf            // optional het-SNP BAF TSV ('NO_FILE' when unused)
    path ecole_calls    // optional ECOLE per-exon output ('NO_FILE' when unused)
    path inputs_dir     // cnv_wes_inputs/ (callability 用に counts.tsv の gene 列を参照)
    path target_bed     // 元ターゲット BED (統合前処理で落ちた極小ターゲットの把握)
    tuple val(meta2), path(bam), path(bai)   // provenance 用 (BAM ヘッダ hash)
    path snv_vcf        // 品質フィルタ済 SNV VCF (het/hom-alt SNP の BAF を区間ごとに評価, or NO_FILE) 2026-09-06
    path bait_json      // PREP の bait_check.json (キット/BED/PoN 整合; FAIL なら High を降格, or NO_FILE) 2026-09-06

    output:
    tuple val(meta), path("cnv_wes_out/cnv_segments.tsv"), emit: segments
    path "cnv_wes_out/*.chromosome_view.png", emit: views, optional: true
    path "cnv_wes_out/excluded_targets.tsv",  emit: excluded, optional: true
    path "cnv_wes_out/normalized_bins.tsv",   emit: normalized_bins, optional: true   // ECOLE (CNV_METHOD_EVAL) 用 2026-09-06
    path "cnv_wes_out/callability_genes.tsv", emit: callability, optional: true
    path "cnv_wes_out/callability_summary.json", emit: callability_json, optional: true
    path "cnv_wes_out/single_exon_check.tsv", emit: single_exon, optional: true
    path "cnv_wes_out/sample_qc.tsv", emit: sample_qc, optional: true
    path "cnv_wes_out/baf_snps.tsv", emit: baf, optional: true
    path "cnv_wes_out/provenance.json", emit: provenance, optional: true
    path "cnv_wes_out", emit: outdir

    script:
    def pdir   = params.cnv_wes_pipeline_dir
    def denoise = params.cnv_wes_pca_denoise ? '' : '--no-pca-denoise'
    def sig     = "--min-significance ${params.cnv_wes_min_significance}"
    def baf_arg = (!baf.name.startsWith('NO_FILE')) ? "--baf ${baf}" : ''
    def bait_arg = (!bait_json.name.startsWith('NO_FILE')) ? "--bait-check ${bait_json}" : ''
    def clingen = params.cnv_wes_clingen_dosage ?: ''
    def ecole_arg = (params.cnv_wes_ecole && !ecole_calls.name.startsWith('NO_FILE')) ? "--ecole-calls ${ecole_calls}" : ''
    def genes_arg = (params.gene_panel_dir && params.gene_panel) ? "--genes ${params.gene_panel_dir}/combined_panel_genes.bed" : ''
    def pon_dir   = params.exomedepth_ref_counts ? new File(params.exomedepth_ref_counts.toString()).parent : ''
    def pon_arg   = pon_dir ? "--pon-dir ${pon_dir}" : ''
    """
    # ── BAF (2026-09-06): --baf が無ければ SNV VCF から biallelic SNP (DP>=15, GQ>=20, het + hom-alt) のアレル比を作る
    #    (CNV_FREEC_VIEWER と同じ抽出条件)。区間内 het の分布で DUP_supported / DEL_contradicted / CNN-LOH を判定する。
    BAF_ARG="${baf_arg}"
    if [ -z "\$BAF_ARG" ] && [ -s "${snv_vcf}" ] && [[ "${snv_vcf}" != NO_FILE* ]] && command -v bcftools >/dev/null 2>&1; then
        bcftools query -i 'TYPE="snp" && N_ALT=1 && FMT/DP>=15 && FMT/GQ>=20 && (GT="het" || GT="AA")' -f '%CHROM\\t%POS[\\t%AD]\\n' ${snv_vcf} 2>/dev/null \\
          | awk -F'\\t' 'BEGIN{OFS="\\t"; print "sample_id","chrom","pos","baf"} {split(\$3,a,","); t=a[1]+a[2]; if(t>=15) print "${meta.id}",\$1,\$2,sprintf("%.4f",a[2]/t)}' > cnv_wes_out_baf.tsv || true
        if [ \$(wc -l < cnv_wes_out_baf.tsv) -gt 1 ]; then mkdir -p cnv_wes_out; mv cnv_wes_out_baf.tsv cnv_wes_out/baf_snps.tsv; BAF_ARG="--baf cnv_wes_out/baf_snps.tsv"; fi
    fi
    # ── ClinGen dosage (2026-09-06): HI=3 / TS=3 の遺伝子を dosage 感受性集合に加える (内蔵 34 遺伝子だけでは TSC2 等が漏れる)
    CG_ARG=""; CG="${clingen}"; [ -n "\$CG" ] && [ -s "\$CG" ] && CG_ARG="--clingen-dosage \$CG"
    python ${pdir}/cnv_wes_pipeline.py \\
        --counts ${counts} \\
        --target-annotation ${target_annotation} \\
        --sample-metadata ${sample_metadata} \\
        --chrom-sizes ${chrom_sizes} \\
        ${denoise} ${sig} \$BAF_ARG ${ecole_arg} ${bait_arg} \$CG_ARG \\
        --query-samples ${meta.id} \\
        --outdir cnv_wes_out

    # ── callable / no-call (ガイド §1/§5/§12): 「呼び出しなし」と「評価できた」を区別して報告書へ ──
    GB_ARG=""; GB="${params.cnv_wes_gene_bed ?: ''}"; [ -n "\$GB" ] && [ -s "\$GB" ] && GB_ARG="--gene-bed \$GB"
    python ${pdir}/cnv_callability.py --inputs ${inputs_dir} --outdir cnv_wes_out --sample ${meta.id} \\
        --target-bed ${target_bed} ${genes_arg} \$GB_ARG || echo "callability warning (non-fatal)"

    # ── 注目遺伝子の単一エクソン点検 (2026-09-05): CBS (最小 3 ターゲット) が拾えない 1 ターゲット事象を
    #    パネル遺伝子に限って根拠付きで表にする (呼び出しではなく点検; 候補は MLPA/qPCR で確認) ──
    if [ -n "${genes_arg}" ]; then
        python ${pdir}/cnv_single_exon_check.py --bins cnv_wes_out/normalized_bins.tsv --segments cnv_wes_out/cnv_segments.tsv \\
            ${genes_arg} --out cnv_wes_out/single_exon_check.tsv || echo "single-exon check warning (non-fatal)"
    fi

    # ── provenance (ガイド §15): 入力 hash・PoN 版・ツール版・パラメータ・コード commit ──
    python ${pdir}/../cnv_provenance.py --out cnv_wes_out/provenance.json --sample ${meta.id} \\
        --file bam=\$(readlink -f ${bam}) --file counts=\$(readlink -f ${counts}) --file target_bed=\$(readlink -f ${target_bed}) \\
        ${pon_arg} --param merge_gap=${params.cnv_wes_merge_gap ?: 0} --param min_target_size=${params.cnv_wes_min_target_size ?: 0} \\
        --param min_significance=${params.cnv_wes_min_significance} --param pca_denoise=${params.cnv_wes_pca_denoise} \\
        --param mappability_threshold=0.9 --tool python=python --tool bedtools=bedtools --tool samtools=samtools \\
        --git-dir ${pdir}/../.. --note "nextflow ${workflow.manifest.version ?: ''} run=${workflow.runName}" || echo "provenance warning (non-fatal)"
    # 2026-09-07: 参照パネルから除いた検体本人/同一家系 (prep が書く) を cnv_wes_out にも置く (PREP 側の publishDir は pattern が効かず publish されない)
    [ -f ${inputs_dir}/ref_excluded_samples.txt ] && cp -f ${inputs_dir}/ref_excluded_samples.txt cnv_wes_out/ref_excluded_samples.txt || true
    """

    stub:
    """
    mkdir -p cnv_wes_out
    echo -e "sample_id\\tchrom\\tstart\\tend\\tcnv_type\\tcn_integer\\tconfidence" > cnv_wes_out/cnv_segments.tsv
    touch cnv_wes_out/excluded_targets.tsv
    """
}
