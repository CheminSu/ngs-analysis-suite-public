#!/usr/bin/env python3
"""cnv_provenance.py — CNV 解析の来歴 (provenance) を JSON に固定する。

Exome CNV 解析更新ガイド 2026-09 §15「最終 VCF だけを残さない」に対応:
  入力 (BAM/FASTA/BED/PoN) の同一性、参照モデルの版、ツール版、パラメータ、コードの commit を
  1 ファイルにまとめ、5 年後に「前回は見えなかった理由」を説明できるようにする。

使い方:
  cnv_provenance.py --out provenance.json --sample SID \
     --file bam=/path/x.bam --file fasta=/path/ref.fa --file target_bed=/path/t.bed \
     --pon-dir /path/bml_pon_v2 --param merge_gap=50 --param min_target_size=10 \
     --tool cnvkit=/path/cnvkit.py --tool bedtools=bedtools --git-dir /path/repo
ファイルは sha256 (200 MB 超は先頭 64 MB + サイズ)、BAM/CRAM はヘッダの sha256 を記録する。
"""
import argparse, datetime, hashlib, json, os, subprocess


def sha256_file(path, limit=200 * 1024 ** 2, head=64 * 1024 ** 2):
    h = hashlib.sha256(); size = os.path.getsize(path); partial = size > limit
    with open(path, 'rb') as fh:
        n = 0
        while True:
            b = fh.read(1024 ** 2)
            if not b:
                break
            h.update(b); n += len(b)
            if partial and n >= head:
                break
    return ('head64MB:' if partial else '') + h.hexdigest()


def bam_header_sha(path):
    try:
        out = subprocess.run(['samtools', 'view', '-H', path], capture_output=True, text=True, timeout=120).stdout
        return 'header:' + hashlib.sha256(out.encode()).hexdigest()
    except Exception as e:  # noqa
        return f'unavailable:{e}'


def describe(path):
    d = {'path': os.path.abspath(path), 'exists': os.path.exists(path)}
    if not d['exists']:
        return d
    st = os.stat(path)
    d['size'] = st.st_size
    d['mtime'] = datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec='seconds')
    if os.path.isdir(path):
        d['n_entries'] = len(os.listdir(path))
    elif path.endswith(('.bam', '.cram')):
        d['sha256'] = bam_header_sha(path)
    else:
        d['sha256'] = sha256_file(path)
    if os.path.islink(path):
        d['symlink_target'] = os.path.realpath(path)
    return d


def tool_version(name, exe):
    cmds = {
        'cnvkit': [exe, 'version'], 'bedtools': [exe, '--version'], 'samtools': [exe, '--version'],
        'gatk': [exe, '--version'], 'python': [exe, '--version'], 'Rscript': [exe, '--version'],
        'xhmm': [exe, '--version'], 'mosdepth': [exe, '--version'], 'docker': [exe, '--version'],
    }
    cmd = cmds.get(name, [exe, '--version'])
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        txt = (r.stdout or r.stderr).strip().splitlines()
        return txt[0][:120] if txt else 'unknown'
    except Exception as e:  # noqa
        return f'unavailable:{e}'


def r_package_version(pkg):
    try:
        r = subprocess.run(['Rscript', '-e', f'cat(as.character(packageVersion("{pkg}")))'], capture_output=True, text=True, timeout=120)
        return r.stdout.strip() or f'unavailable:{r.stderr.strip()[:80]}'
    except Exception as e:  # noqa
        return f'unavailable:{e}'


def git_info(d):
    try:
        h = subprocess.run(['git', '-C', d, 'rev-parse', 'HEAD'], capture_output=True, text=True, timeout=30).stdout.strip()
        dirty = subprocess.run(['git', '-C', d, 'status', '--porcelain'], capture_output=True, text=True, timeout=30).stdout.strip()
        return {'dir': d, 'commit': h, 'dirty': bool(dirty)}
    except Exception as e:  # noqa
        return {'dir': d, 'error': str(e)}


def pon_info(pon_dir):
    info = {'dir': os.path.abspath(pon_dir), 'exists': os.path.isdir(pon_dir)}
    if not info['exists']:
        return info
    for marker in ('ALT_RESCUED', 'COUNT_METHOD', 'README.md', 'build.log'):
        p = os.path.join(pon_dir, marker)
        if os.path.exists(p) and os.path.getsize(p) < 20000:
            with open(p, errors='replace') as fh:
                info[marker] = fh.read().strip()[:2000]
    for f in ('pon_depth_matrix.txt', 'reference_counts_0based.tsv', 'cnvkit/pon_reference.cnn', 'target_callability.tsv'):
        p = os.path.join(pon_dir, f)
        if os.path.exists(p):
            info[f] = {'size': os.path.getsize(p), 'sha256': sha256_file(p),
                       'mtime': datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec='seconds')}
    mat = os.path.join(pon_dir, 'pon_depth_matrix.txt')
    if os.path.exists(mat):
        with open(mat) as fh:
            info['samples'] = fh.readline().rstrip('\n').split('\t')[1:]
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--file', action='append', default=[], help='label=path (bam, fasta, target_bed, vcf, counts ...)')
    ap.add_argument('--pon-dir', default=None)
    ap.add_argument('--param', action='append', default=[], help='key=value')
    ap.add_argument('--tool', action='append', default=[], help='name=executable')
    ap.add_argument('--r-package', action='append', default=[], help='R package name (e.g. ExomeDepth)')
    ap.add_argument('--git-dir', action='append', default=[])
    ap.add_argument('--note', action='append', default=[])
    a = ap.parse_args()
    prov = {
        'schema': 'cnv_provenance/1.0', 'created': datetime.datetime.now().isoformat(timespec='seconds'),
        'sample': a.sample, 'host': os.uname().nodename, 'user': os.environ.get('USER', ''),
        'files': {}, 'params': {}, 'tools': {}, 'code': [], 'notes': a.note,
    }
    for kv in a.file:
        k, v = kv.split('=', 1); prov['files'][k] = describe(v)
    if a.pon_dir:
        prov['pon'] = pon_info(a.pon_dir)
    for kv in a.param:
        k, v = kv.split('=', 1); prov['params'][k] = v
    for kv in a.tool:
        k, v = kv.split('=', 1); prov['tools'][k] = {'exe': v, 'version': tool_version(k, v)}
    for pkg in a.r_package:
        prov['tools'][f'R:{pkg}'] = {'version': r_package_version(pkg)}
    for d in a.git_dir:
        prov['code'].append(git_info(d))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w') as fh:
        json.dump(prov, fh, ensure_ascii=False, indent=1)
    print(f'[provenance] {a.out}: files={len(prov["files"])} tools={len(prov["tools"])} code={[c.get("commit","")[:8] for c in prov["code"]]}')


if __name__ == '__main__':
    main()
