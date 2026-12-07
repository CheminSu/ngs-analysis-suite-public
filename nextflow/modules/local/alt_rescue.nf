/*
 * ALT_RESCUE — 非alt-aware整列 BAM の ALT 該当リードを bwa-mem2 (alt-aware) で部分再整列
 *
 * 背景 (2026-08-21):
 *   Parabricks fq2bam は hg38 の .alt を無視する (ALT-aware 非対応)。ALT コンティグと
 *   重複する領域ではリードの 97〜100% が MAPQ 0 になり、Twist では 5,314 ターゲット (2.5%) /
 *   857 遺伝子 / OMIM 疾患遺伝子 152 (SYNGAP1, SMARCB1, CHRNA7, CYP21A2, GBA1, HNF1B ...) が
 *   CNV の偽ホモ欠失・SNV の盲点になっていた。
 *   本プロセスは scripts/alt_rescue_realign.sh を呼び、ALT 被覆領域 ∪ ALT コンティグ上 ∪
 *   未マップのリード (~2%) だけを再整列してマージする (FAM01: 5 分, 91% のターゲット回復)。
 *
 * 注意: CNV 参照 (PoN) も同方式で揃えること (pon_v3_altrescue)。患者だけ直すと ALT 領域が
 *       一斉に偽 DUP になる。params.run_alt_rescue は PoN と一緒に切り替える。
 *
 * 出力名は SAMTOOLS_FIXMATE と同じ *_fixed.bam (下流の命名互換のため)。
 * 有効時は SAMTOOLS_FIXMATE 側の publishDir を無効化し、こちらが alignment/ に公開する。
 */
process ALT_RESCUE {
    tag "$meta.id"
    label 'process_high'
    label 'conda_wes'
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    // stageAs で入力を別名に: 出力 *_fixed.bam が「ステージ済み入力と同名」になると
    // Nextflow は出力マッチングから除外してしまう (Missing output file エラー, 2026-08-24)
    tuple val(meta), path(bam, stageAs: 'input_raw.bam'), path(bai, stageAs: 'input_raw.bam.bai')
    path  fasta

    output:
    tuple val(meta), path("*_fixed.bam"),               emit: bam
    tuple val(meta), path("*_fixed.bam.bai"),           emit: bai
    path "*_fixed.bam.alt_rescue.txt",                  emit: stats
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def script = params.alt_rescue_script ?: '/home/user/NGS/scripts/alt_rescue_realign.sh'
    """
    set -euo pipefail
    # Nextflow がステージするのは fasta 本体のみ。.alt / bwa-mem2 index (.0123 等) は
    # 実体ディレクトリにあるので、実パスを解決して渡す
    REAL_FASTA=\$(readlink -f ${fasta})
    bash ${script} -i input_raw.bam -o ${prefix}_fixed.bam -r "\$REAL_FASTA" -t ${task.cpus} -w ./alt_rescue_work
    [ -s ${prefix}_fixed.bam.bai ] || { echo "[ERROR] ALT_RESCUE が BAM を出力しませんでした" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>/dev/null | head -1 || echo unknown)
        samtools: \$(samtools --version | head -1 | awk '{print \$2}')
        alt_file: \$(basename \$(readlink -f ${fasta}.alt 2>/dev/null || echo none))
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_fixed.bam ${prefix}_fixed.bam.bai ${prefix}_fixed.bam.alt_rescue.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: stub
    END_VERSIONS
    """
}
