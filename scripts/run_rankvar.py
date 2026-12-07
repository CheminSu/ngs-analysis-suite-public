#!/usr/bin/env python3
"""run_rankvar.py — WGLab/RankVar を本パイプラインから呼ぶオーケストレータ。

RankVar は VCF直入力ではなく、以下3入力を取る (README準拠):
  ① ANNOVAR 注釈 (myanno.hg38_multianno.txt)
  ② Phen2Gene スコア (phen2gene_out/output_file.associated_gene_list)
  ③ HPO id ファイル (1行1 HP:)
RankVar.py CLI:
  python RankVar.py --annovar <multianno.txt> --phen2gene <score> --hpo_ids <hpo.txt>
      --output <out/> [--gq 20] [--ad 15] [--gnomad 0.0001]
  → <out>/rank_var.tsv (列: ... Gene.refGene ... rank)

本スクリプトは VCF + HPO から ① ② を(可能なら)生成し ③ を書き出して RankVar.py を実行する。
ANNOVAR/Phen2Gene が未導入でも、事前生成物 (--annovar-txt / --phen2gene-txt) を渡せば
RankVar.py だけ回せる。前提ツールの導入は install_rankvar.sh とそのREADME参照。

使い方(全自動: ANNOVAR+Phen2Gene 導入済み):
  python3 run_rankvar.py --rankvar-dir <dir> --vcf s.vcf.gz --hpo 'HP:0001250,HP:0000252' \
      --out-dir out --annovar-dir <annovar> --humandb <humandb> --phen2gene-dir <phen2gene>
使い方(事前生成物を渡す):
  python3 run_rankvar.py --rankvar-dir <dir> --hpo 'HP:...' --out-dir out \
      --annovar-txt myanno.hg38_multianno.txt --phen2gene-txt output_file.associated_gene_list
"""
import os
import sys
import glob
import argparse
import subprocess


def sh(cmd, cwd=None):
    print('$ ' + ' '.join(str(c) for c in cmd), flush=True)
    return subprocess.run([str(c) for c in cmd], cwd=cwd).returncode


def write_hpo_file(hpo, path):
    terms = [t.strip() for t in hpo.replace(';', ',').replace(' ', ',').split(',') if t.strip().startswith('HP:')]
    with open(path, 'w') as fh:
        fh.write('\n'.join(terms) + '\n')
    return path, terms


def caller_sources(vcfs, labels):
    """各VCFのサイト集合を読み、(chrom,pos) -> "DV"/"GATK"/"DV+GATK" を返す。

    和集合をとると、どのランク行がどちらの caller 由来か分からなくなる。
    caller 専用コールは取りこぼしを防ぐ一方で偽陽性も混じる（実測では
    GATK 専用14件のうち10件が ALT contig 由来のノイズだった）ので、
    由来を列として残し、判断できるようにする。
    """
    import subprocess as _sp
    src = {}
    for v, lab in zip(vcfs, labels):
        if not v or not os.path.exists(v):
            continue
        try:
            o = _sp.run(['bcftools', 'query', '-f', '%CHROM\t%POS\n', v],
                        capture_output=True, text=True, timeout=1200)
            lines = o.stdout.splitlines()
        except Exception:
            continue
        for ln in lines:
            p = ln.split('\t')
            if len(p) < 2:
                continue
            k = (p[0], p[1])
            src[k] = lab if k not in src else (src[k] + '+' + lab)
    return src


def _annotate_caller(tsv, src_map):
    """rank_var.tsv に Caller 列（DV / GATK / DV+GATK）を追記する。

    RankVar は ANNOVAR 座標(1-based)で出力するため VCF の POS と一致する。
    indel は ANNOVAR が左寄せで座標をずらすことがあり、その場合は
    ±5bp の範囲で一致を探し、それでも見つからなければ空欄にする。
    """
    rows = [ln.rstrip('\n').split('\t') for ln in open(tsv, encoding='utf-8')]
    if not rows:
        return
    hdr = rows[0]
    if 'Caller' in hdr:
        return
    try:
        ic, ip = hdr.index('Chr'), hdr.index('Start')
    except ValueError:
        return
    hdr.append('Caller')
    for r in rows[1:]:
        if len(r) <= max(ic, ip):
            r.append('')
            continue
        c, p = r[ic], r[ip]
        lab = src_map.get((c, p), '')
        if not lab and p.isdigit():
            for d in (1, -1, 2, -2, 3, -3, 4, -4, 5, -5):
                lab = src_map.get((c, str(int(p) + d)), '')
                if lab:
                    break
        r.append(lab)
    with open(tsv, 'w', encoding='utf-8') as fh:
        for r in rows:
            fh.write('\t'.join(r) + '\n')


def _record_gq(cols):
    """VCF行の先頭サンプルの GQ を返す (無ければ -1)。"""
    try:
        fmt = cols[8].split(':')
        vals = cols[9].split(':')
        i = fmt.index('GQ')
        return float(vals[i]) if i < len(vals) and vals[i] not in ('.', '') else -1.0
    except (IndexError, ValueError):
        return -1.0


def merge_vcfs(vcfs, out_vcf):
    """複数VCF(DV+GATK等)の変異サイト和集合を作る。caller専用コール(例 GATK専用SH2D1A)を
    取りこぼさないため。

    重複サイトは **GQ が最も高いレコードを採用** する。以前は bcftools norm -d exact
    (先勝ち) だったため、DV版(低GQ)が採用されると RankVar の GQ>20 フィルタで
    両caller確実コールの変異が脱落することがあった (DV 低GQ / GATK 高GQ のとき)。"""
    vcfs = [v for v in vcfs if v and os.path.exists(v)]
    if not vcfs:
        return ''
    if len(vcfs) == 1:
        return vcfs[0]
    import gzip as _gzip
    best = {}   # (chrom,pos,ref,alt) -> (gq, line)
    order = {}  # key -> 出現順 (安定ソート用)
    hdr = []
    for vi, v in enumerate(vcfs):
        opener = _gzip.open if v.endswith('.gz') else open
        with opener(v, 'rt') as fh:
            for line in fh:
                if line.startswith('#'):
                    if vi == 0:
                        hdr.append(line)
                    continue
                c = line.rstrip('\n').split('\t')
                if len(c) < 8:
                    continue
                key = (c[0], c[1], c[3], c[4])
                gq = _record_gq(c)
                if key not in best:
                    best[key] = (gq, line)
                    order.setdefault(key, len(order))
                elif gq > best[key][0]:
                    best[key] = (gq, line)
    if not best:
        return ''

    def _chrom_order(chrom):
        c = chrom.replace('chr', '')
        return (0, int(c)) if c.isdigit() else (1, {'X': 23, 'Y': 24, 'M': 25, 'MT': 25}.get(c, 99))

    with open(out_vcf, 'w') as out:
        out.writelines(hdr)
        for key in sorted(best, key=lambda k: (_chrom_order(k[0]), int(k[1]) if k[1].isdigit() else 0)):
            out.write(best[key][1])
    return out_vcf


def run_annovar(annovar_dir, humandb, vcf, out_prefix, buildver='hg38'):
    """ANNOVAR table_annovar.pl を README のプロトコルで実行 → <out_prefix>.<build>_multianno.txt"""
    tav = os.path.join(annovar_dir, 'table_annovar.pl')
    if not os.path.isfile(tav):
        return ''
    protocol = ('refGene,cytoBand,exac03,avsnp147,dbnsfp47a,gnomad41_exome,'
                'gnomad41_genome,clinvar_20260728,GTEx_v8_eQTL,GTEx_v8_sQTL')
    operation = 'gx,r,f,f,f,f,f,f,f,f'
    rc = sh(['perl', tav, vcf, humandb, '-buildver', buildver, '-out', out_prefix,
             '-remove', '-protocol', protocol, '-operation', operation,
             '-nastring', '.', '-vcfinput', '-polish'])
    txt = f'{out_prefix}.{buildver}_multianno.txt'
    return txt if (rc == 0 and os.path.isfile(txt)) else ''


def run_phen2gene(phen2gene_dir, hpo_file, out_dir, python='python3'):
    """Phen2Gene 実行 → <out_dir>/output_file.associated_gene_list"""
    p2g = _first([os.path.join(phen2gene_dir, 'phen2gene.py'),
                  os.path.join(phen2gene_dir, 'Phen2Gene.py')])
    if not p2g:
        return ''
    # Phen2Gene は自身のディレクトリ(lib/ と KB を相対参照)を cwd にして実行するため、
    # 入出力パスを絶対化しないと相対 out-dir(例 nextflow の rankvar_out)は cwd 変更後に
    # 解決できず "hpo_list.txt not found" で落ちる。→ RankVar 全体が失敗し reanalysis Excel 欠落。
    hpo_file = os.path.abspath(hpo_file)
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)   # Phen2Gene は出力dirを自動作成しない
    rc = sh([python, p2g, '-f', hpo_file, '-out', out_dir], cwd=phen2gene_dir)
    res = os.path.join(out_dir, 'output_file.associated_gene_list')
    return res if (rc == 0 and os.path.isfile(res)) else ''


def _first(paths):
    for p in paths:
        if p and os.path.exists(p):
            return p
    return ''


def main():
    ap = argparse.ArgumentParser(description='RankVar orchestrator (ANNOVAR→Phen2Gene→RankVar.py)')
    ap.add_argument('--rankvar-dir', required=True)
    ap.add_argument('--out-dir', default='rankvar_out')
    ap.add_argument('--vcf', action='append', default=[],
                    help='検体VCF。複数指定可(--vcf dv --vcf gatk)で和集合をとる(caller専用コール対策)')
    ap.add_argument('--hpo', default='', help='カンマ区切り HP: (例 HP:0001250,HP:0000252)')
    ap.add_argument('--sample', default='', help='検体名 (RankVar Excel のタイトル/ファイル名)')
    ap.add_argument('--python', default=sys.executable, help='RankVar 実行 python (env: rankvar)')
    ap.add_argument('--buildver', default='hg38')
    # ANNOVAR / Phen2Gene: 導入済みなら自動実行、無ければ事前生成物を受け取る
    ap.add_argument('--annovar-dir', default='')
    ap.add_argument('--humandb', default='')
    ap.add_argument('--annovar-txt', default='', help='事前生成の *_multianno.txt')
    ap.add_argument('--phen2gene-dir', default='')
    ap.add_argument('--phen2gene-txt', default='', help='事前生成の associated_gene_list')
    ap.add_argument('--gq', default='20')
    ap.add_argument('--ad', default='15')
    ap.add_argument('--gnomad', default='0.0001')
    ap.add_argument('--list', action='store_true', help='RankVar 構成/CLIを表示して終了')
    args = ap.parse_args()

    rankvar_py = _first([os.path.join(args.rankvar_dir, 'RankVar.py'),
                         os.path.join(args.rankvar_dir, 'rankvar.py')])
    if args.list or not args.hpo:
        print('RankVar dir:', args.rankvar_dir)
        print('RankVar.py :', rankvar_py or '(見つからない — install_rankvar.sh で導入)')
        print('必須入力: --annovar(multianno.txt) + --phen2gene(score) + --hpo_ids')
        print('前提ツール: ANNOVAR(+humandb) と Phen2Gene')
        return
    if not rankvar_py:
        sys.exit(f'ERROR: RankVar.py が {args.rankvar_dir} に無い。install_rankvar.sh で導入してください。')

    os.makedirs(args.out_dir, exist_ok=True)
    hpo_file, terms = write_hpo_file(args.hpo, os.path.join(args.out_dir, 'hpo_list.txt'))
    if not terms:
        sys.exit('ERROR: 有効な HP: 用語がありません (--hpo)')

    # ① ANNOVAR (複数VCFは和集合をとってから注釈: caller専用コールを取りこぼさない)
    annovar_txt = args.annovar_txt
    vcf_in = ''
    if not annovar_txt and args.vcf:
        vcf_in = merge_vcfs(args.vcf, os.path.join(args.out_dir, 'merged_input.vcf'))
        if len(args.vcf) > 1:
            print(f'[run_rankvar] merged {len(args.vcf)} VCFs → {vcf_in}')
    if not annovar_txt and vcf_in and args.annovar_dir and args.humandb:
        annovar_txt = run_annovar(args.annovar_dir, args.humandb, vcf_in,
                                  os.path.join(args.out_dir, 'myanno'), args.buildver)
    if not annovar_txt or not os.path.isfile(annovar_txt):
        sys.exit('ERROR: ANNOVAR 注釈(multianno.txt)がありません。\n'
                 '  --annovar-dir/--humandb で自動実行するか、--annovar-txt で事前生成物を渡してください。')

    # ② Phen2Gene
    p2g_txt = args.phen2gene_txt
    if not p2g_txt and args.phen2gene_dir:
        p2g_txt = run_phen2gene(args.phen2gene_dir, hpo_file,
                                os.path.join(args.out_dir, 'phen2gene_out'), args.python)
    if not p2g_txt or not os.path.isfile(p2g_txt):
        sys.exit('ERROR: Phen2Gene スコアがありません。\n'
                 '  --phen2gene-dir で自動実行するか、--phen2gene-txt で事前生成物を渡してください。')

    # ③ RankVar
    rc = sh([args.python, rankvar_py, '--annovar', annovar_txt, '--phen2gene', p2g_txt,
             '--hpo_ids', hpo_file, '--output', args.out_dir + os.sep,
             '--gq', args.gq, '--ad', args.ad, '--gnomad', args.gnomad])
    out_tsv = os.path.join(args.out_dir, 'rank_var.tsv')
    if rc == 0 and os.path.isfile(out_tsv):
        print(f'✔ RankVar 完了 → {out_tsv}')

        # caller 由来(DV / GATK / DV+GATK)を列として付与する。
        # 和集合をとった時点で由来が失われ、GATK 専用コールが
        # 「DV の結果」として読まれてしまうため。
        src_map = {}
        if len(args.vcf) > 1:
            labels = []
            for v in args.vcf:
                b = os.path.basename(v).lower()
                labels.append('GATK' if 'gatk' in b else ('DV' if 'dv' in b or 'deepvariant' in b else 'VCF'))
            src_map = caller_sources(args.vcf, labels)
            if src_map:
                _annotate_caller(out_tsv, src_map)
                print(f'[run_rankvar] caller 由来を付与 ({len(src_map)} サイト)')

        # 整形Excel も併せて生成 (OMIM/MOI付き)
        try:
            xls = os.path.join(os.path.dirname(__file__), 'rankvar_to_excel.py')
            if os.path.isfile(xls):
                cmd = [sys.executable, xls, out_tsv]
                if args.sample:
                    cmd += ['--sample', args.sample]
                subprocess.run(cmd, check=False)
        except Exception as e:  # noqa: BLE001
            print(f'  (RankVar Excel 生成スキップ: {e})')
    else:
        sys.exit(f'ERROR: RankVar.py が失敗 (exit {rc}) / 出力 {out_tsv} 無し')


if __name__ == '__main__':
    main()
