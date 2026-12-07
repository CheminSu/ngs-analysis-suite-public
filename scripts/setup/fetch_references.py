#!/usr/bin/env python3
"""fetch_references.py — 参照DBの取得・更新・バージョン固定 (references.lock)。

「参照DBもDL先に置き、適宜更新することで最新化する」ための統一ダウンローダ。
assets/references.manifest.tsv を読み、ライセンス区分に応じて:
  open       → 自動DL + checksum(sha256)算出
  academic   → 既定ではスキップ（--include-academic で取得試行, 利用規約は各自確認）
  restricted → 常にスキップ（HGMD/OMIM等; 取得手順を表示）
取得後 $ref_base/references.lock に {key, filename, version, sha256, size, fetched_utc}
を記録し、結果の再現性を担保する（出力の "Database Versions" と突合可能）。

使い方:
    python3 scripts/setup/fetch_references.py --ref-base /path/to/reference
    python3 scripts/setup/fetch_references.py --ref-base REF --tier essential
    python3 scripts/setup/fetch_references.py --ref-base REF --check      # 存在/バージョン点検のみ
    python3 scripts/setup/fetch_references.py --ref-base REF --include-academic
    python3 scripts/setup/fetch_references.py --ref-base REF --only clinvar_vcf,gnomad_mtdna
"""
import os, sys, csv, json, hashlib, shutil, subprocess, argparse, time


def load_manifest(path):
    rows = []
    with open(path) as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = None
        for r in reader:
            if not r or r[0].startswith('#'):
                continue
            if header is None:
                header = r
                continue
            rows.append({header[i]: (r[i] if i < len(r) else '') for i in range(len(header))})
    return rows


def sha256(path, block=1 << 20):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(block), b''):
            h.update(chunk)
    return h.hexdigest()


def human(n):
    for u in ('B', 'KB', 'MB', 'GB', 'TB'):
        if n < 1024:
            return f'{n:.1f}{u}'
        n /= 1024
    return f'{n:.1f}PB'


def download(url, dest):
    """wget → curl フォールバック。resume 対応。成功で True。"""
    tmp = dest + '.part'
    if shutil.which('wget'):
        cmd = ['wget', '-c', '-q', '--show-progress', url, '-O', tmp]
    elif shutil.which('curl'):
        cmd = ['curl', '-fL', '-C', '-', url, '-o', tmp]
    else:
        print('  ! wget/curl が無いためDL不可'); return False
    try:
        subprocess.run(cmd, check=True)
        os.replace(tmp, dest)
        return True
    except subprocess.CalledProcessError as e:
        print(f'  ! DL失敗: {e}')
        return False


def load_lock(ref_base):
    p = os.path.join(ref_base, 'references.lock')
    if os.path.exists(p):
        try:
            return json.load(open(p))
        except Exception:
            return {}
    return {}


def save_lock(ref_base, lock):
    p = os.path.join(ref_base, 'references.lock')
    json.dump(lock, open(p, 'w'), ensure_ascii=False, indent=2)
    return p


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    default_manifest = os.path.normpath(os.path.join(here, '..', '..', 'assets', 'references.manifest.tsv'))
    ap = argparse.ArgumentParser(description='参照DB取得/更新/バージョン固定')
    ap.add_argument('--ref-base', required=True, help='参照DBのルート (nextflow の params.ref_base)')
    ap.add_argument('--manifest', default=default_manifest)
    ap.add_argument('--tier', choices=['essential', 'full', 'all'], default='essential')
    ap.add_argument('--only', help='カンマ区切りの key のみ処理')
    ap.add_argument('--include-academic', action='store_true', help='academic ライセンスも取得試行')
    ap.add_argument('--check', action='store_true', help='DLせず存在/バージョン点検のみ')
    args = ap.parse_args()

    if not os.path.exists(args.manifest):
        print(f'manifest 不在: {args.manifest}'); sys.exit(1)
    os.makedirs(args.ref_base, exist_ok=True)
    rows = load_manifest(args.manifest)
    only = set(s.strip() for s in args.only.split(',')) if args.only else None
    lock = load_lock(args.ref_base)

    n_ok = n_skip = n_miss = n_manual = 0
    for row in rows:
        key = row.get('key', '')
        if only and key not in only:
            continue
        if args.tier != 'all' and row.get('tier') != args.tier and args.tier == 'essential' and row.get('tier') == 'full':
            continue
        fname = row.get('filename', '')
        dest = os.path.join(args.ref_base, fname)
        lic = row.get('license', 'open')
        url = row.get('url', '-')
        exists = os.path.exists(dest)

        tag = f'[{key}] {fname} ({lic}, {row.get("tier")})'
        if args.check:
            if exists:
                sz = os.path.getsize(dest)
                print(f'  ✓ {tag} — {human(sz)}')
                n_ok += 1
            else:
                print(f'  ✗ {tag} — 未取得')
                n_miss += 1
            continue

        if exists:
            print(f'  = {tag} — 既存 (skip)')
            n_ok += 1
            continue
        if lic == 'restricted' or url in ('', '-'):
            print(f'  ⚠ {tag} — 手動配置が必要: {row.get("notes","")}')
            n_manual += 1
            continue
        if lic == 'academic' and not args.include_academic:
            print(f'  ⏭ {tag} — academic (--include-academic で取得): {url}')
            n_skip += 1
            continue

        print(f'  ↓ {tag} ← {url}')
        if download(url, dest):
            digest = sha256(dest)
            lock[key] = {
                'filename': fname, 'version': row.get('version', ''),
                'sha256': digest, 'size': os.path.getsize(dest),
                'license': lic, 'source': url,
                'fetched_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
            }
            print(f'    sha256={digest[:16]}…  {human(lock[key]["size"])}')
            n_ok += 1
        else:
            n_miss += 1

    if not args.check:
        p = save_lock(args.ref_base, lock)
        print(f'\nreferences.lock 更新: {p}')
    print(f'\n=== 集計: OK/既存={n_ok}  academic保留={n_skip}  手動必要={n_manual}  失敗={n_miss} ===')
    if n_manual:
        print('  restricted (HGMD/OMIM等) は各自ライセンスで取得し ref-base に配置してください。')


if __name__ == '__main__':
    main()
