#!/usr/bin/env python3
"""trio_layout_adapter.py — bashトリオパイプライン出力を統合レポート互換レイアウトへ橋渡しする。

run_trio_pipeline_v6 は deepvariant/・gatk/・cnvkit/・expansion_hunter/ 等の
トリオ独自レイアウトで出力するが、generate_integrated_report.py は Nextflow
レイアウト (annotation/vep/, inheritance/slivar/, cnv/cnvkit/, repeat/expansion_hunter/ 等)
の glob パターンでしか読まない。ここで相対シンボリックリンクの互換ビューを作り、
トリオ出力でも統合レポート (integrated_clinical_report.xlsx / clinical_dashboard.html)
が空にならないようにする。

リンク名は generate_integrated_report.py 側の glob と対応させてある:
  *dv* / *gatk*      … caller 判別 (joint_dv_… / joint_gatk_… で両方を満たす)
  *trio*             … Overview の Trio Inheritance カウント
  *slivar_<mode>*    … Inheritance シート (denovo/recessive/compound_het/x_denovo/x_recessive)

使い方: python3 trio_layout_adapter.py <OUTPUT_DIR>
冪等: 既存リンクは張り直し、実ファイルがある場合は触らない。
"""
import os
import sys
import glob


def link(src, dst):
    """dst → src の相対シンボリックリンク。src が無い/dst が実ファイルなら何もしない。"""
    if not os.path.exists(src):
        return False
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.islink(dst):
        os.unlink(dst)
    elif os.path.exists(dst):  # 実ファイルは尊重
        return False
    rel = os.path.relpath(src, os.path.dirname(dst))
    os.symlink(rel, dst)
    return True


def main():
    if len(sys.argv) < 2 or not os.path.isdir(sys.argv[1]):
        print(f"Usage: {sys.argv[0]} <OUTPUT_DIR>")
        sys.exit(1)
    out = os.path.abspath(sys.argv[1])
    n = 0

    # ── alignment/: サンプル列挙の起点 (bam/<s>.bam → alignment/<s>.bam) ──
    for bam in glob.glob(os.path.join(out, 'bam', '*.bam')):
        s = os.path.basename(bam)
        n += link(bam, os.path.join(out, 'alignment', s))
        bai = bam + '.bai'
        n += link(bai, os.path.join(out, 'alignment', s + '.bai'))

    # ── caller 別 (deepvariant→dv / gatk→gatk) ──
    for caller_dir, key in (('deepvariant', 'dv'), ('gatk', 'gatk')):
        c = os.path.join(out, caller_dir)
        if not os.path.isdir(c):
            continue
        pre = f'joint_{key}'

        n += link(os.path.join(c, 'vep', 'trio_vep_full.vcf.gz'),
                  os.path.join(out, 'annotation', 'vep', f'{pre}_trio_vep_full.vcf.gz'))
        n += link(os.path.join(c, 'vep', 'trio_af_filtered.vcf.gz'),
                  os.path.join(out, 'filtering', 'af', f'{pre}_trio_af_filtered.vcf.gz'))
        n += link(os.path.join(c, 'clinvar', 'trio_clinvar_PLP.vcf.gz'),
                  os.path.join(out, 'clinvar', f'{pre}_trio_clinvar_PLP.vcf.gz'))
        n += link(os.path.join(c, 'excel', 'trio_clinvar_PLP.xlsx'),
                  os.path.join(out, 'clinvar', f'{pre}_trio_clinvar_PLP.xlsx'))

        # high_damage: HIGH/spliceai/alphamissense/revel/cadd/hgmd/popeve
        for hd in glob.glob(os.path.join(c, 'high_damage', 'trio_*.vcf.gz')):
            n += link(hd, os.path.join(out, 'high_damage',
                                       f'{pre}_{os.path.basename(hd)}'))
        n += link(os.path.join(c, 'excel', 'trio_HIGH_impact.xlsx'),
                  os.path.join(out, 'high_damage', f'{pre}_trio_HIGH_impact.xlsx'))
        n += link(os.path.join(c, 'excel', 'trio_clinvar_PLP.xlsx'),
                  os.path.join(out, 'high_damage', f'{pre}_trio_clinvar_PLP.xlsx'))

        # excel/: joint_* があると generate_excel が joint(トリオ)モードになる
        for xl in glob.glob(os.path.join(c, 'excel', '*.xlsx')):
            n += link(xl, os.path.join(out, 'excel', f'{pre}_{os.path.basename(xl)}'))

        # exomiser
        for suffix in ('genes.tsv', 'variants.tsv', 'html'):
            for f in glob.glob(os.path.join(c, 'exomiser', f'*_exomiser.{suffix}')):
                n += link(f, os.path.join(out, 'exomiser', f'{pre}_exomiser.{suffix}'))

        # ACMG SF (二次的所見): レポートTSV + VCF
        for suffix, dst_suffix in (('_acmg_sf_report.tsv', '_acmg_sf_report.tsv'),
                                   ('_acmg_sf.vcf.gz', '_acmg_sf.vcf.gz'),
                                   ('_acmg_sf_PLP.vcf.gz', '_acmg_sf_PLP.vcf.gz')):
            for f in glob.glob(os.path.join(c, 'acmg_sf', f'*{suffix}')):
                n += link(f, os.path.join(out, 'acmg_sf', f'{pre}{dst_suffix}'))

        # slivar: トリオ命名 → *_slivar_<mode> 命名
        mode_map = {
            'denovo': ['*_trio.denovo.vcf.gz'],
            'recessive': ['*_trio.ar_homo.vcf.gz'],
            'compound_het': ['*_trio.compound_het.vcf.gz', '*_trio.comphet_candidates.vcf.gz'],
            'x_denovo': ['*_trio.xl_denovo.vcf.gz', '*_trio.xl_denovo_full.vcf.gz'],
            'x_recessive': ['*_trio.xl_recessive.vcf.gz'],
        }
        for mode, pats in mode_map.items():
            for pat in pats:
                hits = glob.glob(os.path.join(c, 'slivar', pat))
                if hits:
                    n += link(hits[0], os.path.join(out, 'inheritance', 'slivar',
                                                    f'{pre}_trio_slivar_{mode}.vcf.gz'))
                    break

    # ── CNVkit ──
    for cns in glob.glob(os.path.join(out, 'cnvkit', 'segments', '*.call.cns')):
        base = os.path.basename(cns)
        if base.endswith('.call.call.cns') or base.endswith('.bintest.call.cns'):
            continue
        n += link(cns, os.path.join(out, 'cnv', 'cnvkit', base))
    for pdf in glob.glob(os.path.join(out, 'cnvkit', 'plots', '*.diagram.pdf')):
        base = os.path.basename(pdf)
        if '.call.' in base or '.bintest.' in base:
            continue
        n += link(pdf, os.path.join(out, 'cnv', 'cnvkit',
                                    base.replace('.diagram.pdf', '-diagram.pdf')))

    # ── ClinCNV (結果 TSV があるときのみ) ──
    for f in glob.glob(os.path.join(out, 'clincnv', 'results', '*')):
        n += link(f, os.path.join(out, 'cnv', 'clincnv', os.path.basename(f)))

    # ── ExpansionHunter ──
    for j in glob.glob(os.path.join(out, 'expansion_hunter', '*.json')):
        s = os.path.basename(j)[:-len('.json')]
        n += link(j, os.path.join(out, 'repeat', 'expansion_hunter',
                                  f'{s}_expansion_hunter.json'))

    # ── mtDNA: <s>.mtdna.*.vcf.gz → <s>_mtdna*.vcf.gz (同ディレクトリ内の別名リンク) ──
    for v in glob.glob(os.path.join(out, 'mtdna', '*.mtdna.vcf.gz')):
        s = os.path.basename(v)[:-len('.mtdna.vcf.gz')]
        n += link(v, os.path.join(out, 'mtdna', f'{s}_mtdna.vcf.gz'))
    for v in glob.glob(os.path.join(out, 'mtdna', '*.mtdna.annotated.vcf.gz')):
        s = os.path.basename(v)[:-len('.mtdna.annotated.vcf.gz')]
        n += link(v, os.path.join(out, 'mtdna', f'{s}_mtdna_annotated.vcf.gz'))

    print(f'[trio_layout_adapter] {n} links created/updated in {out}')


if __name__ == '__main__':
    main()
