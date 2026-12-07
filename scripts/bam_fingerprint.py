#!/usr/bin/env python3
"""bam_fingerprint.py — BAM の整列条件フィンガープリントを抽出して JSON/TSV 行で出力。

背景: 患者(Parabricks 非alt-aware)と旧S001-100 PoN で
ALT処理が異なり、ALT帯9,546ターゲットで患者/PoN深度比0.05の偽ホモ欠失が量産された。
患者と PoN の「reference FASTA・aligner・ALT処理・重複処理」の一致を機械検証し、
不一致の組み合わせでの CNV 正規化を事前に止めるための記録を残す。

出力フィールド: sample, aligner, aligner_version, aligner_cl_hash, reference,
n_sq, n_alt_contigs, sq_md5_hash (SN:LN:M5 連結のsha256), has_dup_marks, path
"""
import argparse
import hashlib
import json
import subprocess
import sys

SAMTOOLS = '/home/user/miniconda3/envs/wes/bin/samtools'


def fingerprint(bam, samtools=SAMTOOLS, check_dup=True):
    hdr = subprocess.run([samtools, 'view', '-H', bam], capture_output=True, text=True, check=True).stdout
    sq, pg = [], []
    for line in hdr.splitlines():
        if line.startswith('@SQ'):
            sq.append(line)
        elif line.startswith('@PG'):
            pg.append(dict(f.split(':', 1) for f in line.split('\t')[1:] if ':' in f))
    aligner = pg[0] if pg else {}
    cl = aligner.get('CL', '')
    ref = ''
    for tok in cl.split():
        if tok.endswith(('.fasta', '.fa', '.fna')):
            ref = tok
    sq_key = '\n'.join(sorted(
        ':'.join(dict(f.split(':', 1) for f in s.split('\t')[1:] if ':' in f).get(k, '')
                 for k in ('SN', 'LN', 'M5'))
        for s in sq))
    has_dup = None
    if check_dup:
        # 先頭10万リード中に duplicate flag (0x400) があるか
        out = subprocess.run(
            f"{samtools} view -f 1024 {bam} 2>/dev/null | head -1 | wc -l",
            shell=True, capture_output=True, text=True).stdout.strip()
        has_dup = out == '1'
    return {
        'sample': aligner.get('CL', '').split('SM:')[-1].split('\\t')[0].split()[0] if 'SM:' in cl else bam,
        'aligner': aligner.get('PN', ''),
        'aligner_version': aligner.get('VN', ''),
        'aligner_cl_hash': hashlib.sha256(cl.encode()).hexdigest()[:12],
        'reference': ref,
        'n_sq': len(sq),
        'n_alt_contigs': sum(1 for s in sq if '_alt' in s),
        'sq_md5_hash': hashlib.sha256(sq_key.encode()).hexdigest()[:16],
        'has_dup_marks': has_dup,
        'path': bam,
    }


def main():
    ap = argparse.ArgumentParser(description='BAM 整列条件フィンガープリント')
    ap.add_argument('bams', nargs='+')
    ap.add_argument('--tsv', action='store_true', help='TSV 1行/検体で出力 (既定: JSON lines)')
    ap.add_argument('--samtools', default=SAMTOOLS)
    a = ap.parse_args()
    rows = [fingerprint(b, a.samtools) for b in a.bams]
    keys = ['sample', 'aligner', 'aligner_version', 'aligner_cl_hash', 'reference',
            'n_sq', 'n_alt_contigs', 'sq_md5_hash', 'has_dup_marks', 'path']
    if a.tsv:
        print('\t'.join(keys))
        for r in rows:
            print('\t'.join(str(r[k]) for k in keys))
    else:
        for r in rows:
            print(json.dumps(r, ensure_ascii=False))
    # 整合チェック: reference/@SQ/aligner が混在していれば非ゼロ終了
    diverged = {k: {str(r[k]) for r in rows} for k in ('reference', 'sq_md5_hash', 'aligner', 'aligner_version')}
    bad = {k: v for k, v in diverged.items() if len(v) > 1}
    if bad:
        print(f'[bam_fingerprint] WARNING: 整列条件が混在: {bad}', file=sys.stderr)
        sys.exit(2)


if __name__ == '__main__':
    main()
