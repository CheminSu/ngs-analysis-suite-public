#!/usr/bin/env python3
"""cnv_bait_check.py — 捕捉キット (bait) と CNV 参照 BED / PoN の整合を自動点検する (2026-09-06)。

read-depth CNV は「検体の捕捉キット = ターゲット BED = PoN のキット」が前提。ずれると
キット固有領域が一斉に DEL/DUP に見え、候補が数百件に膨れる。ここでは 3 つを独立に点検する。

  A. BED 同一性     : CNV に使った target BED が、既知キット BED のどれか (md5 / 区間 Jaccard) → expected_kit
  B. PoN 整合       : PoN 参照行列 (reference_counts) の区間集合が target BED と一致するか (0/1-based ずれも吸収)
  C. 深度によるキット推定 : BAM の深度を「全キット共通領域」と「各キット固有領域 (他キットを ±pad で除いた区間)」で
                      比べ、固有領域が共通領域の何割の深度を持つか (r_k) からキットを推定 → inferred_kit
                      固有領域が小さい (部分集合) キットは、そのキット全体の深度比 (c_k) で判定する。

判定:  PASS = expected_kit と inferred_kit が一致し PoN も一致
       WARN = 推定できない (固有領域なし・深度不足) / target BED が既知キットでない
       FAIL = キット不一致 (例: Twist 検体を Nanbyome BED + Nanbyome PoN で解析) / PoN 区間不一致

依存: samtools (bedcov), bedtools。深度は各区間集合から最大 --max-regions 区間を無作為抽出して測る (数十秒)。
出力: <prefix>.tsv (キットごとの行) と <prefix>.json (status / expected_kit / inferred_kit / message_ja)。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from typing import Dict, List, Optional, Tuple

PAD_OTHER = 300          # 他キット区間の ±pad (bp): 隣接ターゲットのリードが「固有領域」に漏れないように
MIN_EXCL_BP = 500_000    # 固有領域がこれ未満のキットは「部分集合キット」扱い (c_k で判定)
MIN_REGION_BP = 100      # 固有領域の断片はこれ以上だけ使う
R_SUPPORTED = 0.5        # 固有領域の深度比 r_k がこれ以上 → そのキットの領域は捕捉されている
R_ABSENT = 0.2           # これ未満 → 捕捉されていない
C_SUPPORTED = 0.8        # 部分集合キット / target BED 全体の深度比 c がこれ以上 → 捕捉されている
JACCARD_SAME = 0.95      # target BED と既知キット BED の区間 Jaccard がこれ以上 → 同一キット


def _norm_chrom(c: str) -> str:
    c = c.strip()
    if not c.lower().startswith('chr'):
        c = 'chr' + c
    return c


def _md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_bed(path: str) -> List[Tuple[str, int, int]]:
    """BED (3 列以上, # / track / browser 行は無視, chr 接頭辞を統一) → [(chrom, start, end)]。"""
    out = []
    opener = open
    if path.endswith('.gz'):
        import gzip
        opener = gzip.open
    with opener(path, 'rt') as fh:
        for line in fh:
            if not line.strip() or line[0] == '#' or line.startswith(('track', 'browser')):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 3:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            if e > s:
                out.append((_norm_chrom(f[0]), s, e))
    return out


def merge_intervals(iv: List[Tuple[str, int, int]], pad: int = 0) -> List[Tuple[str, int, int]]:
    iv = sorted((c, max(0, s - pad), e + pad) for c, s, e in iv)
    out: List[Tuple[str, int, int]] = []
    for c, s, e in iv:
        if out and out[-1][0] == c and s <= out[-1][2]:
            if e > out[-1][2]:
                out[-1] = (c, out[-1][1], e)
        else:
            out.append((c, s, e))
    return out


def total_bp(iv: List[Tuple[str, int, int]]) -> int:
    return sum(e - s for _, s, e in iv)


def intersect(a: List[Tuple[str, int, int]], b: List[Tuple[str, int, int]]) -> List[Tuple[str, int, int]]:
    """a ∩ b (両方 merge 済み前提)。"""
    out = []
    by_c: Dict[str, List[Tuple[int, int]]] = {}
    for c, s, e in b:
        by_c.setdefault(c, []).append((s, e))
    for c, s, e in a:
        bl = by_c.get(c)
        if not bl:
            continue
        import bisect
        i = bisect.bisect_left(bl, (s, -1))
        if i > 0 and bl[i - 1][1] > s:
            i -= 1
        while i < len(bl) and bl[i][0] < e:
            ss, ee = max(s, bl[i][0]), min(e, bl[i][1])
            if ee > ss:
                out.append((c, ss, ee))
            i += 1
    return out


def subtract(a: List[Tuple[str, int, int]], b: List[Tuple[str, int, int]]) -> List[Tuple[str, int, int]]:
    """a − b (両方 merge 済み前提)。"""
    out = []
    by_c: Dict[str, List[Tuple[int, int]]] = {}
    for c, s, e in b:
        by_c.setdefault(c, []).append((s, e))
    import bisect
    for c, s, e in a:
        bl = by_c.get(c, [])
        i = bisect.bisect_left(bl, (s, -1))
        if i > 0 and bl[i - 1][1] > s:
            i -= 1
        cur = s
        while i < len(bl) and bl[i][0] < e:
            if bl[i][0] > cur:
                out.append((c, cur, bl[i][0]))
            cur = max(cur, bl[i][1])
            i += 1
        if cur < e:
            out.append((c, cur, e))
    return out


def jaccard(a: List[Tuple[str, int, int]], b: List[Tuple[str, int, int]]) -> float:
    ia = total_bp(intersect(a, b))
    ua = total_bp(a) + total_bp(b) - ia
    return ia / ua if ua else 0.0


# ─────────────────────────── B. PoN 区間整合 ───────────────────────────
def pon_interval_match(target: List[Tuple[str, int, int]], ref_counts: Optional[str]) -> Optional[dict]:
    """reference_counts.tsv (chrom/start/end 列 or 先頭 3 列) の区間集合と target BED の一致率。
    1-based 参照 (start+1) も試し、良い方を採る。"""
    if not ref_counts or not os.path.exists(ref_counts):
        return None
    ref = set()
    opener = open
    if ref_counts.endswith('.gz'):
        import gzip
        opener = gzip.open
    with opener(ref_counts, 'rt') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        low = [h.lower() for h in header]
        ci = low.index('chrom') if 'chrom' in low else (low.index('chromosome') if 'chromosome' in low else 0)
        si = low.index('start') if 'start' in low else 1
        ei = low.index('end') if 'end' in low else 2
        try:
            int(header[si]); int(header[ei])
            ref.add((_norm_chrom(header[ci]), int(header[si]), int(header[ei])))   # ヘッダ無し
        except ValueError:
            pass
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) <= max(ci, si, ei):
                continue
            try:
                ref.add((_norm_chrom(f[ci]), int(f[si]), int(f[ei])))
            except ValueError:
                continue
    tset = set(target)
    if not tset or not ref:
        return {'n_target': len(tset), 'n_ref': len(ref), 'match_fraction': 0.0, 'offset': 0}
    as_is = len(tset & ref)
    shifted = len({(c, s + 1, e) for c, s, e in tset} & ref)
    best, off = (shifted, 1) if shifted > as_is else (as_is, 0)
    return {'n_target': len(tset), 'n_ref': len(ref), 'match_fraction': round(best / len(tset), 4), 'offset': off}


# ─────────────────────────── C. 深度によるキット推定 ───────────────────────────
def _write_bed(iv: List[Tuple[str, int, int]], path: str) -> None:
    with open(path, 'w') as fh:
        for c, s, e in iv:
            fh.write(f'{c}\t{s}\t{e}\n')


def mean_depth(bam: str, iv: List[Tuple[str, int, int]], workdir: str, tag: str,
               max_regions: int, min_mapq: int, seed: int, samtools: str = 'samtools') -> Tuple[float, int, int]:
    """区間集合から最大 max_regions を無作為抽出し samtools bedcov で平均深度 (Σ塩基被覆 / Σ長) を測る。
    戻り値: (mean_depth, n_regions_used, bp_used)。区間が無ければ (nan, 0, 0)。"""
    iv = [x for x in iv if x[2] - x[1] >= MIN_REGION_BP]
    if not iv:
        return float('nan'), 0, 0
    rnd = random.Random(seed)
    if len(iv) > max_regions:
        iv = rnd.sample(iv, max_regions)
    iv.sort()
    bed = os.path.join(workdir, f'{tag}.bed')
    _write_bed(iv, bed)
    cmd = [samtools, 'bedcov', '-Q', str(min_mapq), '-G', 'UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY', '-j', bed, bam]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f'samtools bedcov failed: {res.stderr.strip()[:300]}')
    cov = 0.0
    bp = 0
    n = 0
    for line in res.stdout.splitlines():
        f = line.split('\t')
        if len(f) < 4:
            continue
        try:
            s, e, c = int(f[1]), int(f[2]), float(f[3])
        except ValueError:
            continue
        cov += c
        bp += (e - s)
        n += 1
    return (cov / bp if bp else float('nan')), n, bp


def infer_kit(bam: str, kits: Dict[str, List[Tuple[str, int, int]]], target: List[Tuple[str, int, int]],
              workdir: str, max_regions: int = 3000, min_mapq: int = 20, seed: int = 20260906,
              depth_fn=None) -> dict:
    """キットごとの固有領域深度比 r_k / 全体深度比 c_k を測り、キットを推定する。
    depth_fn(iv, tag) を差し替えられる (テスト用)。"""
    depth_fn = depth_fn or (lambda iv, tag: mean_depth(bam, iv, workdir, tag, max_regions, min_mapq, seed))
    names = list(kits)
    merged = {k: merge_intervals(v) for k, v in kits.items()}
    shared = None
    for k in names:
        shared = merged[k] if shared is None else intersect(shared, merged[k])
    shared = merge_intervals(shared or [])
    d_shared, n_sh, bp_sh = depth_fn(shared, 'shared')
    rows = []
    supported = []
    for k in names:
        others = merge_intervals([x for o in names if o != k for x in merged[o]], pad=PAD_OTHER)
        excl = merge_intervals(subtract(merged[k], others))
        excl_bp = total_bp(excl)
        d_excl, n_ex, bp_ex = depth_fn(excl, f'excl_{k}') if excl_bp >= MIN_REGION_BP else (float('nan'), 0, 0)
        d_kit, n_k, bp_k = depth_fn(merged[k], f'kit_{k}')
        r = d_excl / d_shared if d_shared and d_shared == d_shared and d_excl == d_excl else float('nan')
        c = d_kit / d_shared if d_shared and d_shared == d_shared and d_kit == d_kit else float('nan')
        if excl_bp >= MIN_EXCL_BP and r == r:
            verdict = 'captured' if r >= R_SUPPORTED else ('not_captured' if r < R_ABSENT else 'partial')
            basis = 'exclusive_regions'
        elif c == c:
            verdict = 'captured' if c >= C_SUPPORTED else ('not_captured' if c < 0.5 else 'partial')
            basis = 'subset_kit_whole'
        else:
            verdict, basis = 'unknown', 'no_depth'
        if verdict == 'captured':
            supported.append(k)
        rows.append({'kit': k, 'kit_bp': total_bp(merged[k]), 'exclusive_bp': excl_bp,
                     'exclusive_regions_used': n_ex, 'depth_exclusive': round(d_excl, 3) if d_excl == d_excl else '',
                     'depth_kit': round(d_kit, 3) if d_kit == d_kit else '',
                     'ratio_exclusive_vs_shared': round(r, 3) if r == r else '',
                     'ratio_kit_vs_shared': round(c, 3) if c == c else '',
                     'verdict': verdict, 'basis': basis})
    # 推定: 捕捉されているキットのうち最大のもの (部分集合キットは上位キットが捕捉されていれば説明される)
    inferred = max(supported, key=lambda k: total_bp(merged[k])) if supported else 'unknown'
    d_target, n_t, bp_t = depth_fn(merge_intervals(target), 'target') if target else (float('nan'), 0, 0)
    c_target = d_target / d_shared if d_shared and d_shared == d_shared and d_target == d_target else float('nan')
    return {'depth_shared': round(d_shared, 3) if d_shared == d_shared else None, 'shared_bp': bp_sh,
            'shared_regions_used': n_sh, 'kits': rows, 'supported': supported, 'inferred_kit': inferred,
            'depth_target': round(d_target, 3) if d_target == d_target else None,
            'ratio_target_vs_shared': round(c_target, 3) if c_target == c_target else None}


# ─────────────────────────── 総合判定 ───────────────────────────
def decide(expected: str, pon: Optional[dict], inf: dict) -> Tuple[str, str]:
    """(status, message_ja)。"""
    msgs = []
    status = 'PASS'
    if pon is not None:
        if pon['match_fraction'] < 0.99:
            status = 'FAIL'
            msgs.append(f"PoN 参照行列の区間が target BED と一致しません (一致 {pon['match_fraction']*100:.1f}%, "
                        f"target {pon['n_target']:,} / PoN {pon['n_ref']:,})。PoN と BED を同じキット・同じ版に揃えてください")
        else:
            msgs.append(f"PoN 区間は target BED と一致 ({pon['match_fraction']*100:.1f}%"
                        f"{', 参照は 1-based (prep で補正)' if pon.get('offset') else ''})")
    inferred = inf.get('inferred_kit', 'unknown')
    supported = inf.get('supported', [])
    ct = inf.get('ratio_target_vs_shared')
    if expected == 'custom':
        if ct is None:
            status = 'WARN' if status != 'FAIL' else status
            msgs.append('target BED は既知キットに一致せず、深度も測れませんでした')
        elif ct >= C_SUPPORTED:
            msgs.append(f'target BED は既知キットに一致しません (custom) が、BED 全体の深度は共通領域の {ct*100:.0f}% で捕捉されています')
        else:
            status = 'FAIL'
            msgs.append(f'target BED (custom) の深度が共通領域の {ct*100:.0f}% しかなく、この BAM の捕捉キットと合っていません')
        if inferred != 'unknown':
            msgs.append(f'深度から推定したキット: {inferred}')
    elif inferred == 'unknown':
        status = 'WARN' if status != 'FAIL' else status
        msgs.append(f'深度からキットを推定できませんでした (expected={expected})。固有領域の深度が中間値か、BAM が小さすぎます')
    elif inferred == expected:
        msgs.append(f'BAM の深度パターンは {expected} と整合 (捕捉されているキット: {", ".join(supported)})')
    else:
        status = 'FAIL'
        msgs.append(f'キット不一致: target BED / PoN は {expected} ですが、BAM の深度は {inferred} の捕捉パターンです '
                    f'(捕捉されているキット: {", ".join(supported)})。{expected} 固有の領域が一斉に欠失に見えるため、'
                    f'この CNV 結果は使えません。{inferred} の BED と PoN で再解析してください')
    if status == 'FAIL':
        msgs.append('自動対応: standalone の High は ReviewRequired に降格 (bait_bed_mismatch)')
    return status, '。'.join(m.rstrip('。') for m in msgs) + '。'


def run(bam: str, target_bed: str, kit_specs: List[str], out_prefix: str, ref_counts: Optional[str] = None,
        max_regions: int = 3000, min_mapq: int = 20, seed: int = 20260906, sample: str = '') -> dict:
    kits: Dict[str, str] = {}
    for spec in kit_specs:
        if '=' not in spec:
            print(f'[bait_check] WARN: --kit は name=path 形式 ({spec} を無視)', file=sys.stderr)
            continue
        n, p = spec.split('=', 1)
        if os.path.exists(p):
            kits[n.strip()] = p
        else:
            print(f'[bait_check] WARN: kit BED が無い: {p}', file=sys.stderr)
    target = read_bed(target_bed)
    t_md5 = _md5(target_bed)
    t_merged = merge_intervals(target)
    kit_iv = {k: read_bed(p) for k, p in kits.items()}
    # A. expected kit
    expected, best_j, kit_md5 = 'custom', 0.0, {}
    for k, p in kits.items():
        kit_md5[k] = _md5(p)
        j = jaccard(t_merged, merge_intervals(kit_iv[k]))
        if kit_md5[k] == t_md5:
            expected, best_j = k, 1.0
            break
        if j > best_j:
            best_j = j
            if j >= JACCARD_SAME:
                expected = k
    # B. PoN
    pon = pon_interval_match(target, ref_counts)
    # C. depth
    workdir = tempfile.mkdtemp(prefix='bait_check_')
    try:
        inf = infer_kit(bam, kit_iv, target, workdir, max_regions=max_regions, min_mapq=min_mapq, seed=seed) \
            if kit_iv and os.path.exists(bam) else {'kits': [], 'supported': [], 'inferred_kit': 'unknown',
                                                    'ratio_target_vs_shared': None}
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    status, msg = decide(expected, pon, inf)
    res = {'sample': sample, 'status': status, 'expected_kit': expected, 'target_bed': os.path.abspath(target_bed),
           'target_bed_md5': t_md5, 'target_bed_bp': total_bp(t_merged), 'best_jaccard': round(best_j, 4),
           'inferred_kit': inf.get('inferred_kit'), 'supported_kits': inf.get('supported'),
           'pon': pon, 'depth': {k: v for k, v in inf.items() if k != 'kits'}, 'kits': inf.get('kits', []),
           'message_ja': msg}
    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)) or '.', exist_ok=True)
    with open(out_prefix + '.json', 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    cols = ['sample', 'status', 'expected_kit', 'inferred_kit', 'kit', 'kit_bp', 'exclusive_bp', 'exclusive_regions_used',
            'depth_exclusive', 'depth_kit', 'ratio_exclusive_vs_shared', 'ratio_kit_vs_shared', 'verdict', 'basis',
            'depth_shared', 'ratio_target_vs_shared', 'pon_match_fraction']
    with open(out_prefix + '.tsv', 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        rows = res['kits'] or [{}]
        for r in rows:
            vals = {**r, 'sample': sample, 'status': status, 'expected_kit': expected, 'inferred_kit': res['inferred_kit'],
                    'depth_shared': inf.get('depth_shared', ''), 'ratio_target_vs_shared': inf.get('ratio_target_vs_shared', ''),
                    'pon_match_fraction': pon['match_fraction'] if pon else ''}
            fh.write('\t'.join('' if vals.get(c) is None else str(vals.get(c, '')) for c in cols) + '\n')
    print(f'[bait_check] {sample} status={status} expected={expected} inferred={res["inferred_kit"]} — {msg}')
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bam', required=True)
    ap.add_argument('--target-bed', required=True, help='CNV 解析に使った target BED')
    ap.add_argument('--kit', action='append', default=[], help='name=path (既知キット BED)。複数指定')
    ap.add_argument('--ref-counts', default=None, help='PoN 参照行列 (reference_counts.tsv) — 区間一致を点検')
    ap.add_argument('--out-prefix', required=True, help='<prefix>.tsv / <prefix>.json')
    ap.add_argument('--sample', default='')
    ap.add_argument('--max-regions', type=int, default=3000, help='各区間集合から深度を測る区間数の上限 (無作為抽出)')
    ap.add_argument('--min-mapq', type=int, default=20)
    ap.add_argument('--seed', type=int, default=20260906)
    a = ap.parse_args()
    run(a.bam, a.target_bed, a.kit, a.out_prefix, ref_counts=a.ref_counts, max_regions=a.max_regions,
        min_mapq=a.min_mapq, seed=a.seed, sample=a.sample)


if __name__ == '__main__':
    main()
