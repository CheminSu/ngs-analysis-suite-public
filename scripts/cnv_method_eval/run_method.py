#!/usr/bin/env python3
"""run_method.py — 新規 CNV 法のアダプタ (check / run / --dry-run)。

  run_method.py list
  run_method.py check [--json]
  run_method.py run --method ml_exoncnv --sample SID --bam BAM --sex male --vcf VCF.gz \
        --fasta REF --target-bed BED --controls controls.txt --outdir OUT [--threads N] [--dry-run]

各アダプタは「導入済みなら実行、未導入なら必要手順を出力して終了コード 2」。
結果は OUT/<method>/ に置き、可能なら OUT/<method>/calls.bed (chrom,start,end,type,sample,score) に正規化する。
研究評価用 (ガイド §13/§14-E): 本番の High/ReviewRequired 判定には使わない。"""
import argparse, json, os, re, shlex, subprocess, sys, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from registry import METHODS, TOOLS, CONDA, status_table  # noqa

MOSDEPTH = f'{CONDA}/envs/clincnv_r36/bin/mosdepth'
RSCRIPT = f'{CONDA}/bin/Rscript'


def sh(cmd, dry, cwd=None, env=None, cpu_only=False):
    """cpu_only=True: CUDA_VISIBLE_DEVICES を空にして TF を CPU で走らせる (2026-09-06: RTX 5090 (sm_120) では
    TF 2.18 の GPU カーネルが cuLaunchKernel で落ちる。DECoNT (TF 1.14) / CNV-Espresso / CN-RNN は CPU で十分)。"""
    print('$', cmd if isinstance(cmd, str) else ' '.join(shlex.quote(c) for c in cmd), flush=True)
    if dry:
        return 0
    if cpu_only:
        env = dict(env or os.environ); env['CUDA_VISIBLE_DEVICES'] = ''; env['TF_CPP_MIN_LOG_LEVEL'] = '2'
    # shell=True の既定 /bin/sh (dash) では 'source conda.sh' が使えず 127 になる (2026-09-06 099: CNV-Espresso / CN-RNN) → bash で実行
    return subprocess.run(cmd, shell=isinstance(cmd, str), cwd=cwd, env=env, executable='/bin/bash' if isinstance(cmd, str) else None).returncode


def need(status, ok=('installed', 'inhouse')):
    return any(status.startswith(o) for o in ok)


LAST_REASON = ''   # アダプタが「実行できない理由」を残す (status.json に書く; 2026-09-06)


def not_run(msg, dry=False):
    """必要入力が無い等で実行しない: 理由を出力し、status.json 用に記録して 2 を返す (dry-run は 0)。"""
    global LAST_REASON
    print('NEED: ' + msg)
    LAST_REASON = msg
    return 0 if dry else 2


CONTROLS_HASH = ''   # main() で対照 TSV から設定; write_status が <method>/controls.md5 に残す
CONTROLS_EXCLUDED = None   # [(id, reason)] 検体本人/同一家系として除いた対照 (main() で設定)
CONTROLS_N = 0
ECOLE_MODEL = ''   # main() で realpath を設定 (ecole の再利用可否 marker)


def write_status(outdir, method, status, reason='', calls=None, extra=None):
    """<outdir>/<method>/status.json — ran / not_run / not_installed / failed と理由。
    2026-09-06: 099 で 8 法すべてが無言で not run になり、統合レポートにも Summary にも痕跡が残らなかった。
    ビューア (--method-eval-dir) と統合レポートはこのファイルで「走った / 走らなかった (理由)」を必ず表示する。"""
    d = os.path.join(outdir, method); os.makedirs(d, exist_ok=True)
    rec = {'method': method, 'status': status, 'reason': reason, 'calls': calls or '',
           'n_calls': (sum(1 for _ in open(calls)) if calls and os.path.exists(calls) else None)}
    if extra:
        rec.update(extra)
    if CONTROLS_HASH:
        rec['controls_hash'] = CONTROLS_HASH
        open(os.path.join(d, 'controls.md5'), 'w').write(CONTROLS_HASH + '\n')   # 再利用可否の指紋 (2026-09-07)
    if method == 'ecole' and ECOLE_MODEL:
        rec['ecole_model'] = ECOLE_MODEL
        open(os.path.join(d, 'ecole_model.txt'), 'w').write(ECOLE_MODEL + '\n')   # 再利用可否 (2026-09-07)
    if CONTROLS_EXCLUDED is not None:
        rec['controls_excluded'] = [{'id': sid, 'reason': why} for sid, why in CONTROLS_EXCLUDED]
        rec['n_controls'] = CONTROLS_N
        with open(os.path.join(d, 'controls.excluded.tsv'), 'w') as fh:   # publish される <method>/ 配下にも残す (2026-09-07)
            for sid, why in CONTROLS_EXCLUDED:
                fh.write(f'{sid}\t{why}\n')
    with open(os.path.join(d, 'status.json'), 'w') as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=1)
    print(f'[{method}] status={status}' + (f' reason={reason}' if reason else '') + (f' calls={calls}' if calls else ''))


def remove_dangling_symlinks(root):
    """出力ディレクトリ内の切れた symlink を消す (2026-09-06: ML-ExonCNV が対照 VCF へ張った dangling link で
    Nextflow の publishDir copy が 'Failed to publish file' になりパイプライン全体が停止した)。"""
    n = 0
    for dp, dn, fn in os.walk(root):
        for name in fn + dn:
            p_ = os.path.join(dp, name)
            if os.path.islink(p_) and not os.path.exists(p_):
                os.unlink(p_); n += 1
    if n:
        print(f'[cleanup] dangling symlink {n} 個を削除 ({root})')
    return n


def _offpeak_merged(d, sample):
    """OFF-PEAK の <calls>/<sid>/<sid>-merged.tsv を探す。R の make.names で '099' → 'X099' になるので候補を順に試す。"""
    for sid in (sample, f'X{sample}', sample.replace('-', '.'), f'X{sample.replace("-", ".")}'):
        f = os.path.join(d, 'calls', sid, f'{sid}-merged.tsv')
        if os.path.exists(f):
            return f
    cdir = os.path.join(d, 'calls')
    if os.path.isdir(cdir):
        for sid in os.listdir(cdir):
            if sid.endswith(sample):
                f = os.path.join(cdir, sid, f'{sid}-merged.tsv')
                if os.path.exists(f):
                    return f
    return None


# 各法の「実行が完了した印」(再利用判定; 2026-09-06)。前回 publish された method_eval/<method> にこれがあれば再実行しない
FINAL_OUTPUT = {
    'offpeak': lambda d, s: _offpeak_merged(d, s),
    'decont': lambda d, s: (os.path.join(d, 'DECoNT_XHMM_polished_cnvs.txt') if os.path.exists(os.path.join(d, 'DECoNT_XHMM_polished_cnvs.txt')) else None),
    'cnv_espresso': lambda d, s: (os.path.join(d, 'predictions.csv') if os.path.exists(os.path.join(d, 'predictions.csv')) else None),
    'cnrnn': lambda d, s: (os.path.join(d, 'predictions', 'Final_CNV_Predictions.csv') if os.path.exists(os.path.join(d, 'predictions', 'Final_CNV_Predictions.csv')) else None),
    'ml_exoncnv': lambda d, s: (os.path.join(d, s, 'ExonResultV3', 'format_gene_info.txt') if os.path.exists(os.path.join(d, s, 'ExonResultV3', 'format_gene_info.txt')) else None),
    'ecole': lambda d, s: (os.path.join(d, 'ecole_calls.tsv') if os.path.exists(os.path.join(d, 'ecole_calls.tsv')) else None),
    'savvycnv': lambda d, s: (os.path.join(d, 'cnvs.tsv') if os.path.exists(os.path.join(d, 'cnvs.tsv')) else None),
}


def _polish_marker_ok(d, a):
    """decont / cnv_espresso: 前回出力が同じ確認対象 (standalone / xhmm) で作られたときだけ再利用する。"""
    p = os.path.join(d, 'polish_source.txt')
    want = getattr(a, 'polish_source', 'standalone')
    return os.path.exists(p) and open(p).read().strip() == want


def try_reuse(method, outdir, sample, reuse_dir, a=None):
    """前回の publish 出力 (reuse_dir = <outdir>/cnv/method_eval/method_eval/<method>) に最終出力があれば、
    それを今回の outdir/<method> にコピーして再実行を省く (OFF-PEAK 2 時間・DECoNT 30 分の再計算を避ける)。"""
    if not reuse_dir or not os.path.isdir(reuse_dir) or method not in FINAL_OUTPUT:
        return False
    if not FINAL_OUTPUT[method](reuse_dir, sample):
        return False
    if method in ('decont', 'cnv_espresso') and a is not None and not _polish_marker_ok(reuse_dir, a):
        print(f'[{method}] 前回出力は確認対象が違う (polish_source) → 再実行'); return False
    if method == 'ecole' and a is not None:
        # 2026-09-07: モデルが変わっていれば前回出力は使わない (BML は検体ごとの leave-one-out モデル)
        mk = os.path.join(reuse_dir, 'ecole_model.txt'); want = os.path.realpath(a.ecole_model) if a.ecole_model else ''
        have = open(mk).read().strip() if os.path.exists(mk) else ''
        if have != want:
            print(f'[ecole] 前回出力はモデルが違う ({have or "無し"} ≠ {want}) → 再実行'); return False
    if a is not None and getattr(a, 'controls', ''):
        # 2026-09-07: 対照集合が変わっていれば (本人除外など) 前回出力は使わない。marker が無い旧出力も再計算
        mk = os.path.join(reuse_dir, 'controls.md5'); want = controls_hash(a.controls)
        have = open(mk).read().strip() if os.path.exists(mk) else ''
        if have != want:
            print(f'[{method}] 前回出力は対照集合が違う (controls.md5 {have or "無し"} ≠ {want}) → 再実行'); return False
    import shutil
    dst = os.path.join(outdir, method)
    if os.path.isdir(dst):
        shutil.rmtree(dst)
    shutil.copytree(reuse_dir, dst, symlinks=False, ignore=shutil.ignore_patterns('status.json', 'calls.bed'), dirs_exist_ok=True)
    print(f'[{method}] 前回の出力を再利用: {reuse_dir} → {dst} (再実行しない; 再計算するには --no-reuse / params.cnv_method_eval_reuse=false)')
    return True


def normalize_calls(method, outdir, sample):
    """各法の出力を calls.bed (chrom, start, end, type, sample, score, n_targets) に正規化。
    OFF-PEAK: <calls>/<sid>/<sid>-merged.tsv を HQ (|Z|>5, Ploidy!=2, PQ>2, CQ>2.5, QUAL>3; 03_OFF-PEAK.R と同じ) で絞る。
    ECOLE: ecole_calls.tsv (sample_id, chrom, start, end, cnv_type, verdict, prob)。
    ML-ExonCNV: <sid>/ExonResultV3/format_gene_info.txt (列名が版で変わるため chrom/start/end/type らしい列を探す)。
    戻り値: calls.bed のパス or None。"""
    import csv
    d = os.path.join(outdir, method); out = os.path.join(d, 'calls.bed'); rows = []
    try:
        if method == 'offpeak':
            f = _offpeak_merged(d, sample)   # R (make.names) は数字始まりの検体名を X099 にする (2026-09-06)
            if not f:
                return None
            with open(f) as fh:
                for r in csv.DictReader(fh, delimiter='\t'):
                    try:
                        z = abs(float(r.get('Z-score_cor') or 0)); pq = float(r.get('PQ') or r.get('Ploidy-qual') or 0)
                        cq = float(r.get('CQ') or r.get('CNV-qual') or 0); q = float(r.get('QUAL') or 0)
                    except ValueError:
                        continue
                    if z > 5 and str(r.get('Ploidy')) != '2' and pq > 2 and cq > 2.5 and q > 3:
                        t = {'deletion': 'DEL', 'duplication': 'DUP'}.get(str(r.get('Type', '')).lower(), str(r.get('Type', '')).upper())
                        c = str(r['Chromosome']); c = c if c.startswith('chr') else 'chr' + c
                        rows.append((c, int(r['Begin']), int(r['End']), t, sample, f'{q:.1f}', r.get('Nb_targets', '')))
        elif method == 'savvycnv':
            f = os.path.join(d, 'cnvs.tsv')   # chr start end type informative_buckets cnv_size_buckets quality quality_per_size relative_dosage sample
            if not os.path.exists(f):
                return None
            cols = ['chr', 'start', 'end', 'type', 'informative_buckets', 'cnv_size_buckets', 'quality', 'quality_per_size', 'relative_dosage', 'sample']
            with open(f) as fh:
                first = fh.readline()
                rd = csv.DictReader(fh, delimiter='\t', fieldnames=cols) if not first.startswith('chr\tstart') else csv.DictReader(fh, delimiter='\t')
                lines = ([] if first.startswith('chr\tstart') else [dict(zip(cols, first.rstrip('\n').split('\t')))]) + list(rd)
                for r in lines:   # SavvyCNV はヘッダ無しで全検体 (パネル含む) の CNV を出す → 検体列 (coverageBinner パス) で絞る
                    t = str(r.get('type') or '').upper()
                    t = 'DEL' if t.startswith('DEL') else ('DUP' if t.startswith('DUP') else '')
                    sid = str(r.get('sample') or '').split('/')[-1].replace('.coverageBinner', '')
                    if not t or sid != sample:
                        continue
                    try:
                        c = str(r['chr']); c = c if c.startswith('chr') else 'chr' + c
                        rows.append((c, int(r['start']), int(r['end']), t, sample, r.get('quality', ''), r.get('cnv_size_buckets', '')))
                    except (ValueError, KeyError, TypeError):
                        continue
        elif method == 'decont':
            f = os.path.join(d, 'DECoNT_XHMM_polished_cnvs.txt')   # Sample Name / Chromosome / CNV Start Index / CNV End Index / XHMM Prediction / DECoNT Polished Prediction
            if not os.path.exists(f):
                return None
            with open(f) as fh:
                for r in csv.DictReader(fh, delimiter='\t'):
                    if str(r.get('Sample Name', '')).strip() not in (sample, decont_name(sample)):
                        continue
                    t = str(r.get('DECoNT Polished Prediction', '')).upper().strip()
                    if t not in ('DEL', 'DUP'):
                        continue   # NO-CALL = DECoNT が XHMM のコールを棄却
                    try:
                        c = str(r['Chromosome']); c = c if c.startswith('chr') else 'chr' + c
                        rows.append((c, int(r['CNV Start Index']), int(r['CNV End Index']), t, sample, r.get('XHMM Prediction', ''), ''))
                    except (ValueError, KeyError):
                        continue
        elif method == 'cnv_espresso':
            f = os.path.join(d, 'predictions.csv')   # 入力 CNV 表 (XHMM 由来) + Prediction / Prob / Prob_DEL / Prob_DUP
            if not os.path.exists(f):
                return None
            with open(f) as fh:
                rd = csv.DictReader(fh)
                low = {c.lower(): c for c in (rd.fieldnames or [])}
                pick = lambda *ks: next((low[k] for k in ks if k in low), None)
                ck, sk, ek, tk = pick('chr', 'chrom', 'chromosome'), pick('pred_start', 'start', 'cnv_start'), pick('pred_end', 'end', 'cnv_end'), pick('type', 'cnv_type', 'cnv', 'svtype')
                ik = pick('interval'); sid = pick('sample', 'sample_id', 'sampleid')
                if not ((ck and sk and ek) or ik):
                    print(f'[cnv_espresso] calls.bed 正規化: 列名を特定できず ({rd.fieldnames})'); return None
                for r in rd:
                    if sid and str(r.get(sid, '')).strip() not in ('', sample, espresso_sample_name(sample)):
                        continue
                    pred = str(r.get('Prediction', '')).upper()
                    t = 'DEL' if 'DEL' in pred else ('DUP' if 'DUP' in pred else '')
                    if not t:
                        continue   # Artifact / '-' = CNN が偽陽性と判定
                    # 2026-09-07: CNV-Espresso は「入力コールの確認器」として使う → 入力の型 (CNV 列) と予測が一致した行だけ残す
                    #   (099 では DEL 入力 23 件のうち 13 件が Rare_dup と出た; 型違いの予測を別 caller の DUP として ensemble に入れない)
                    in_t = str(r.get(tk, '') if tk else '').upper()
                    if in_t in ('DEL', 'DUP') and in_t != t:
                        continue
                    try:
                        if ck and sk and ek and r.get(sk) not in (None, ''):
                            c = str(r[ck]); s0, e0 = int(float(r[sk])), int(float(r[ek]))
                        else:   # XHMM 形式の入力では INTERVAL (chr2:95891665-95916052) しか無い
                            c, pos = str(r[ik]).split(':'); s0, e0 = (int(x) for x in pos.split('-'))
                        c = c if c.startswith('chr') else 'chr' + c
                        rows.append((c, s0, e0, t, sample, r.get('Prob', ''), ''))
                    except (ValueError, KeyError):
                        continue
        elif method == 'cnrnn':
            f = os.path.join(d, 'predictions', 'Final_CNV_Predictions.csv')   # sample_id, chrom, start, end, type(del/dup), pred_prob, final_label, prediction_status
            if not os.path.exists(f):
                return None
            with open(f) as fh:
                for r in csv.DictReader(fh):
                    if str(r.get('sample_id', '')).strip() not in ('', sample):
                        continue
                    lab = str(r.get('final_label', '')).strip(); st = str(r.get('prediction_status', '')).lower()
                    if not (lab in ('1', '1.0', 'True') or 'accept' in st):
                        continue
                    t = str(r.get('type', '')).upper()
                    t = 'DEL' if t.startswith('DEL') else ('DUP' if t.startswith('DUP') else '')
                    if not t:
                        continue
                    try:
                        c = str(r['chrom']); c = c if c.startswith('chr') else 'chr' + c
                        rows.append((c, int(float(r['start'])), int(float(r['end'])), t, sample, r.get('pred_prob', ''), r.get('num_markers', '')))
                    except (ValueError, KeyError):
                        continue
        elif method == 'ecole':
            f = os.path.join(d, 'ecole_calls.tsv')
            if not os.path.exists(f):
                return None
            with open(f) as fh:
                for r in csv.DictReader(fh, delimiter='\t'):
                    if r.get('verdict', 'keep') == 'keep' and r.get('cnv_type') in ('DEL', 'DUP'):
                        rows.append((r['chrom'], int(r['start']), int(r['end']), r['cnv_type'], sample, r.get('prob', ''), ''))
        elif method == 'ml_exoncnv':
            # format_gene_info.txt: '##' コメント 2 行 + '#chr start end gene_name ... <sid>_exon <sid>_tag <sid>_result' のエクソン単位表 (2026-09-07)
            #   tag = loss1/loss2/gain1/gain2/normal、result = reliable / relatively_reliable / unreliable、all_freq = 対照での出現頻度
            f = os.path.join(d, sample, 'ExonResultV3', 'format_gene_info.txt')
            if not os.path.exists(f):
                return None
            with open(f) as fh:
                lines = [ln for ln in fh if not ln.startswith('##')]
            if not lines:
                return None
            header = lines[0].lstrip('#').rstrip('\n').split('\t')
            tag_col = next((c for c in header if c.endswith('_tag')), None)
            res_col = next((c for c in header if c.endswith('_result')), None)
            if not tag_col:
                print(f'[ml_exoncnv] calls.bed 正規化: _tag 列が無い ({header[:12]})'); return None
            ex = []
            for ln in lines[1:]:
                r = dict(zip(header, ln.rstrip('\n').split('\t')))
                tag = str(r.get(tag_col, '')).lower(); res = str(r.get(res_col, '')).lower() if res_col else 'reliable'
                t = 'DEL' if tag.startswith('loss') else ('DUP' if tag.startswith('gain') else '')
                if not t or 'unreliable' in res:
                    continue
                try:
                    if float(r.get('all_freq') or 0) >= 0.5:
                        continue   # 対照の過半数にある = 捕捉/整列の癖 (ツールの freq 列)
                    c = str(r['chr']); c = c if c.startswith('chr') else 'chr' + c
                    ex.append((c, int(float(r['start'])), int(float(r['end'])), t, r.get('gene_name', ''), res))
                except (ValueError, KeyError):
                    continue
            # 同じ遺伝子・同じ種別の連続エクソン (間隔 ≤ 100 kb) を 1 区間にまとめる (ensemble との 50% 相互重複に乗せるため)
            ex.sort()
            for c, s0, e0, t, g, res in ex:
                if rows and rows[-1][0] == c and rows[-1][3] == t and rows[-1][6] == g and s0 - rows[-1][2] <= 100_000:
                    prev = rows[-1]; rows[-1] = (c, prev[1], max(prev[2], e0), t, sample, prev[5], g)
                else:
                    rows.append((c, s0, e0, t, sample, res, g))
        else:
            return None
    except Exception as e:  # noqa
        print(f'[{method}] calls.bed 正規化に失敗: {e}'); return None
    with open(out, 'w') as fh:
        for r in sorted(rows):
            fh.write('\t'.join(str(x) for x in r) + '\n')
    print(f'[{method}] calls.bed: {len(rows)} calls → {out}')
    return out


def norm_root(name):
    """Leave-family-out の家系ルート (xhmm.nf / clincnv.nf / exomedepth.nf と同じ規則): 記号除去 + 先頭の英字+数字ブロック。"""
    x = re.sub(r'[._-]', '', str(name))
    m = re.match(r'^[A-Za-z]+[0-9]+', x)
    return (m.group(0) if m else x).upper()


def num_tail(name):
    x = re.sub(r'[._-]', '', str(name))
    m = re.search(r'([0-9]+)$', x)
    return m.group(1) if m else ''


def same_individual_by_name(case, ctrl):
    """検体名から同一人物/同一家系と判断する。家系ルート一致に加え、数字だけの検体名 (099) は対照名の末尾数字ブロックと比較する
    (PoN に検体本人が別名で入っていることがある)。"""
    if norm_root(case) == norm_root(ctrl):
        return True
    cx, kx = re.sub(r'[._-]', '', str(case)), re.sub(r'[._-]', '', str(ctrl))
    if cx.isdigit() and num_tail(ctrl) == cx:
        return True
    if kx.isdigit() and num_tail(case) == kx:
        return True
    return False


def _read_names(bam, region, n=300):
    try:
        out = subprocess.run(f'samtools view {bam} {region} | head -{n} | cut -f1', shell=True, capture_output=True, text=True, timeout=120).stdout
        return set(out.split())
    except Exception:
        return set()


def same_library(case_bam, ctrl_bam, region='chr1:1000000-2000000', min_jaccard=0.3):
    """2 つの BAM が同じシーケンスライブラリか (read name の一致で判定)。別名で PoN に入っている検体本人を検出する (2026-09-07)。"""
    a = _read_names(case_bam, region)
    if len(a) < 20:
        return False
    b = _read_names(ctrl_bam, region)
    if not b:
        return False
    return len(a & b) / len(a | b) >= min_jaccard


def _identity_region(target_bed):
    """同一ライブラリ判定に使う領域: target BED の 500 行目付近の chr1 区間 (無ければ chr1:1,000,000-2,000,000)。"""
    try:
        with open(target_bed) as fh:
            rows = [l.split('\t') for l in fh if l.startswith('chr1\t')]
        r = rows[min(500, len(rows) - 1)]
        return f'{r[0]}:{max(1, int(r[1]) - 20000)}-{int(r[2]) + 20000}'
    except Exception:
        return 'chr1:1000000-2000000'


def filter_controls(rows, case_bam, case_id, target_bed=''):
    """対照 TSV 行 (list of list) から検体本人/同一家系を除く。戻り値 (kept_rows, excluded[(id, reason)])。"""
    region = _identity_region(target_bed) if target_bed else 'chr1:1000000-2000000'
    kept, excluded = [], []
    for p_ in rows:
        sid = p_[1] if len(p_) > 1 else os.path.basename(p_[0]).split('.')[0]
        if same_individual_by_name(case_id, sid):
            excluded.append((sid, 'name (case/family match)')); continue
        if case_bam and os.path.exists(case_bam) and os.path.exists(p_[0]) and same_library(case_bam, p_[0], region):
            excluded.append((sid, 'same library (read names identical)')); continue
        kept.append(p_)
    return kept, excluded


def controls_hash(path):
    """対照集合の指紋 (ID の sorted md5)。前回出力の再利用可否に使う (対照が変われば再計算)。"""
    import hashlib
    ids = sorted(sid for _, sid in read_controls(path))
    return hashlib.md5('\n'.join(ids).encode()).hexdigest()[:12] if ids else 'none'


def read_controls(path, extra=False):
    """対照 TSV: BAM\\tID[\\tSEX(male/female/XX/XY)\\tVCF] — extra=True で (bam, id, sex, vcf) を返す"""
    if not path or not os.path.exists(path):
        return []
    out = []
    with open(path) as fh:
        for line in fh:
            p = line.strip().split('\t')
            if p and p[0] and not p[0].startswith('#'):
                sid = p[1] if len(p) > 1 else os.path.basename(p[0]).split('.')[0]
                out.append((p[0], sid, p[2] if len(p) > 2 else '', p[3] if len(p) > 3 else '') if extra else (p[0], sid))
    return out


# ── adapters ────────────────────────────────────────────────────────────────
def run_ml_exoncnv(a, m, dry):
    """Docker: control-build (対照) → CNV_calling (検体)。コンテナ内パスはホストと同一にマウント。"""
    img = 'chigenelaby/mlexoncnv:1.0.0'
    out = os.path.abspath(os.path.join(a.outdir, 'ml_exoncnv')); os.makedirs(out, exist_ok=True)   # 出力側のみ作成
    # 2026-09-06: docker -w / -v は絶対パス必須 (Nextflow の作業 dir では相対 'method_eval/ml_exoncnv' で起動失敗していた)
    a.bam, a.fasta = os.path.abspath(a.bam), os.path.abspath(a.fasta)
    if a.vcf:
        a.vcf = os.path.abspath(a.vcf)
    if not a.vcf or not os.path.exists(a.vcf):
        return not_run('--vcf (検体の SNV VCF; ML-ExonCNV は vcf2table に必須)', dry)
    # 2026-09-07: control library は対照集合の指紋 (controls.md5) ごとに分ける。本人除外などで対照が変わったのに
    #   旧 library (本人込み) を .control_build_ok だけで再利用しないため
    ctl_lib = os.path.join(TOOLS, 'ML-ExonCNV', 'controls', f'{a.control_id}_{CONTROLS_HASH}' if CONTROLS_HASH else a.control_id)
    sexcode = {'male': 'XY', 'female': 'XX'}.get(a.sex, '')
    if not sexcode and not dry:   # 申告 unknown → BAM の chrX/chrY 比で推定 (2026-09-06: 099 が XX 扱いになり対照 9 本で not_run になった)
        sexcode = _infer_sex_from_bam(a.bam) or 'XX'
        print(f'[ml_exoncnv] 検体の性別 (申告 {a.sex}) を BAM から推定: {sexcode}')
    sexcode = sexcode or 'XX'
    mounts = sorted({os.path.dirname(os.path.realpath(p)) for p in [a.bam, a.vcf or a.bam, a.fasta]
                     + [c[0] for c in read_controls(a.controls)] + [c[3] for c in read_controls(a.controls, extra=True) if c[3]]} | {out, ctl_lib, TOOLS})
    vol = ' '.join(f'-v {d}:{d}' for d in mounts)
    # 2026-09-06: image 1.0.0 の docs/ には hg38_exons_max_repeat_new.pic が無く hg38 で全検体が落ちる →
    #   image の docs を host にコピーし (docs_image/, 欠けている hg38_ 名を補完) /workspace/ML-exon/docs にマウントして上書き
    docs_host = os.path.join(TOOLS, 'ML-ExonCNV', 'docs_image')
    docs_mount = f'-v {docs_host}:/workspace/ML-exon/docs' if os.path.isdir(docs_host) and os.path.exists(os.path.join(docs_host, 'hg38_exons_max_repeat_new.pic')) else ''
    # 非 root で実行 (root 所有の出力が残ると掃除できない) — HOME はコンテナ内書込可能な /tmp
    base = f'docker run --rm --user {os.getuid()}:{os.getgid()} -e HOME=/tmp {vol} {docs_mount} -w {out} {img} python /workspace/ML-exon/ML-ExonCNV.py'
    # 2026-09-06: control library は「control-build が成功した印 (.control_build_ok)」でのみ完了と判定する。
    #   ディレクトリの有無で判定すると、失敗して途中まで出来た library (099: 対照 VCF 無しで 22 分走って失敗) を
    #   次回「構築済み」と誤認し、毎回同じ失敗を繰り返す。
    marker = os.path.join(ctl_lib, '.control_build_ok')
    ctl_done = os.path.exists(marker)
    if not ctl_done or a.control_build:
        ctl = read_controls(a.controls, extra=True)
        if not ctl:
            return not_run('--controls (BAM\\tID[\\tSEX\\tVCF]) が必要 (control-build 未実施)', dry)
        lines, missing = [], []
        for bam, sid, csex, cvcf in ctl:
            vcf = cvcf or (a.control_vcf_pattern.format(id=sid) if a.control_vcf_pattern else '')
            sx = {'male': 'XY', 'female': 'XX'}.get(csex, csex) or a.control_sex or (_infer_sex_from_bam(bam) if not dry else '') or sexcode
            if not vcf or not os.path.exists(vcf):
                missing.append(sid)
            lines.append(f'{sid}\t{sx}\t{bam}\t{vcf}\n')
        if missing:
            # VCF 無しで control-build を走らせると 20 分以上使って必ず失敗し、壊れた library と dangling symlink を残す
            return not_run(f'対照 {len(missing)}/{len(ctl)} 本に SNV VCF が無い (ML-ExonCNV の control-build は vcf2table に VCF 必須; '
                           f'--controls の 4 列目か --control-vcf-pattern / params.cnv_method_eval_control_vcf_pattern で指定): '
                           f'{", ".join(missing[:5])}{"…" if len(missing) > 5 else ""}', dry)
        # 2026-09-06: ML-ExonCNV は性別ごとに library を作り、同性 11 検体未満だと失敗する (README)。
        #   11 本以上ある性別だけ残し、検体の性別が 11 本未満なら not_run
        MIN_SAME_SEX = 11
        by_sex = {}
        for ln in lines:
            by_sex.setdefault(ln.split('\t')[1], []).append(ln)
        keep_sex = {sx for sx, ls_ in by_sex.items() if len(ls_) >= MIN_SAME_SEX}
        if sexcode not in keep_sex:
            return not_run(f'検体の性別 {sexcode} の対照が {len(by_sex.get(sexcode, []))} 本 (ML-ExonCNV は同性 {MIN_SAME_SEX} 本以上が必要; 対照の性別内訳 '
                           f'{ {k: len(v) for k, v in by_sex.items()} })', dry)
        dropped = [sx for sx in by_sex if sx not in keep_sex]
        if dropped:
            print(f'[ml_exoncnv] 同性 {MIN_SAME_SEX} 本未満の性別 {dropped} の対照を除外 ({ {k: len(v) for k, v in by_sex.items()} })')
            lines = [ln for ln in lines if ln.split('\t')[1] in keep_sex]
        if os.path.isdir(ctl_lib) and not ctl_done and not dry:
            import shutil
            shutil.rmtree(ctl_lib, ignore_errors=True)   # 失敗した前回の残骸を消してから作り直す
        if not dry:
            os.makedirs(ctl_lib, exist_ok=True)
        tsv = os.path.join(ctl_lib, 'controls.tsv')
        if not dry:
            with open(tsv, 'w') as fh:
                fh.writelines(lines)
        rc = sh(f'{base} control-build {tsv} {ctl_lib} hg38 {a.fasta} --max_threads {a.threads} --min_dep {a.ml_min_dep}', dry)
        if rc: return rc
        if not dry:
            # control-build はエラーでも exit 0 で終わる → 頻度 DB (<sex>_freqdb.pic) が実際にできたときだけ完了とみなす (2026-09-06)
            fdb = os.path.join(ctl_lib, f'{sexcode}_freqdb.pic')
            if not (os.path.exists(fdb) and os.path.getsize(fdb) > 1000):
                return not_run(f'control-build が頻度 DB を作れなかった ({fdb}; 対照の深度不足や同性検体数を確認。log 参照)', dry)
            open(marker, 'w').write('ok\n')
    # 2026-09-07: ツールは主要染色体しか扱えず、random/unplaced contig の変異があると KeyError ('chr1_KI270714v1_random') で落ちる
    #   → 検体 VCF を chr1-22/X/Y/M に絞ったコピーを使う (bcftools)
    if not dry:
        main_chr = ','.join([f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY', 'chrM'])
        vcf_main = os.path.join(out, f'{a.sample}.mainchr.vcf.gz')
        rc0 = sh(f'bcftools view -r {main_chr} -Oz -o {vcf_main} {a.vcf} 2>/dev/null || bcftools view -t {main_chr} -Oz -o {vcf_main} {a.vcf}', dry)
        if rc0 == 0 and os.path.exists(vcf_main):
            sh(f'bcftools index -f -t {vcf_main}', dry)
            a.vcf = vcf_main
    # 2026-09-07: 数字だけの検体名 (099) はツール内で int 化されて '99_exon' が見つからず落ちる → 'S099' で走らせ、結果 dir を元の名前に戻す
    name = a.sample if not a.sample.isdigit() else f'S{a.sample}'
    if name != a.sample:
        print(f'[ml_exoncnv] 数字のみの検体名 {a.sample} → ツール内では {name} として実行 (int 化対策)')
    tsv = os.path.join(out, f'{a.sample}.tsv')
    with open(tsv, 'w') as fh:
        fh.write(f'{name}\t{sexcode}\t{a.bam}\t{a.vcf or ""}\n')
    # 2026-09-06: CNV_calling は OUTDIR に control-build の頻度 DB・hg38_Rngc.bed・dep_contrast.db があることを前提にする
    #   (別 dir だと 'XY_freqdb.pic does not exist' で失敗) → ライブラリ dir を OUTDIR にして、検体の結果だけ out/ に移す
    # 2026-09-06: image 内の /workspace/sklearn/bin/python は非 root だと Permission denied (最終の ML 判定段階で落ちる)
    #   → CNV_calling だけ root で走らせ、出来たファイルの所有者を docker 経由で自分に戻す
    base_root = base.replace(f'--user {os.getuid()}:{os.getgid()} ', '')
    rc = sh(f'{base_root} CNV_calling {tsv} {ctl_lib} hg38 {a.fasta} --max_threads {a.threads}', dry)
    if not dry:
        for d_ in (ctl_lib, out):
            sh(f'docker run --rm -v {d_}:{d_} {img} chown -R {os.getuid()}:{os.getgid()} {d_}', dry)
    if not dry:
        import shutil
        src_dir = os.path.join(ctl_lib, name); dst_dir = os.path.join(out, a.sample)
        if os.path.isdir(src_dir):
            if os.path.isdir(dst_dir):
                shutil.rmtree(dst_dir)
            shutil.move(src_dir, dst_dir)
    remove_dangling_symlinks(out)   # ツールが対照 VCF へ張る symlink が切れていると Nextflow の publishDir (copy) が落ちる
    # 正規化 (存在すれば)
    f = os.path.join(out, a.sample, 'ExonResultV3', 'format_gene_info.txt')
    if not dry and os.path.exists(f):
        print(f'[ml_exoncnv] result: {f}')
    return rc


def run_offpeak(a, m, dry):
    """01 targets-processing (--genome hg38 --name <name>; 最終出力 <tool>/data/<name>.bed) →
    02 coverage-count (mosdepth, BAM リスト) → 03 OFF-PEAK.R (LOO-PCA; data-hg38.RData)"""
    tdir = m['tool_dir']; out = os.path.join(a.outdir, 'offpeak'); os.makedirs(out, exist_ok=True)
    bedhash = hashlib.md5(open(a.target_bed, 'rb').read()).hexdigest()[:10]
    name = f'nb_{bedhash}'
    processed = os.path.join(tdir, 'data', f'{name}.bed')   # 01 の最終出力 (on+off-target, GC 列付き)
    # 2026-09-06: 中断した 01 が 0 バイトの BED を残し「加工済み」と誤認 → mosdepth が空 BED で走り R が落ちた (099)。
    #   1,000 行未満は壊れているとみなして作り直す
    if os.path.exists(processed) and not dry:
        try:
            n_lines = sum(1 for _ in open(processed))
        except OSError:
            n_lines = 0
        if n_lines < 1000:
            print(f'[offpeak] 加工済みターゲット BED が不完全 ({n_lines} 行): {processed} → 01 を再実行')
            os.remove(processed)
    if not os.path.exists(processed):
        rc = sh(f'bash {tdir}/01_targets-processing.sh --genome hg38 --name {name} --targets {a.target_bed} --ref {a.fasta}', dry, cwd=tdir)
        if rc: return rc
    ctl = read_controls(a.controls)
    if len(ctl) < 5:   # OFF-PEAK は最低 6 検体 (検体 + 対照 5)。099 では対照 0 本で R が停止していた (2026-09-06)
        return not_run(f'同一キットの対照 BAM が {len(ctl)} 本 (最低 5 本; --controls / params.cnv_method_eval_controls または PoN の BAM ディレクトリ)', dry)
    lst = os.path.join(out, 'list_BAM.txt')
    with open(lst, 'w') as fh:
        fh.write(f'{os.path.abspath(a.bam)}\t{a.sample}\n')
        for bam, sid in ctl:
            fh.write(f'{bam}\t{sid}\n')
    rc = sh(f'bash {tdir}/02_coverage-count.sh --listBAM {lst} --mosdepth {MOSDEPTH} --work {out}/cov --targetsBED {processed}', dry, cwd=tdir)
    if rc: return rc
    data = os.path.join(out, 'cov', 'ALL.target.tsv')
    if not dry and not os.path.exists(data):
        cand = [f for f in os.listdir(os.path.join(out, 'cov')) if f.endswith('.tsv')] if os.path.isdir(os.path.join(out, 'cov')) else []
        data = os.path.join(out, 'cov', cand[0]) if cand else data
    if not dry:
        n_rows = sum(1 for _ in open(data)) - 1 if os.path.exists(data) else -1
        if n_rows < 100:   # mosdepth が失敗すると header だけになり、03 は意味不明なエラー ('from' must be finite) で落ちる
            return not_run(f'02 coverage-count の出力が空 ({n_rows} 行; mosdepth 失敗か加工済み BED の不備) → {data}', dry)
    return sh(f'{RSCRIPT} {tdir}/03_OFF-PEAK.R --output {out}/calls --data {data} --databasefile {tdir}/data/data-hg38.RData --leaveoneout 1', dry, cwd=tdir)


def run_cnrnn(a, m, dry):
    tdir = m['tool_dir']; out = os.path.join(a.outdir, 'cnrnn'); os.makedirs(out, exist_ok=True)
    mapp = a.mappability_bw or os.path.join(TOOLS, 'CN-RNN', 'resources', 'hg38.fa.mappability_100bp.bw')
    if not os.path.exists(mapp):
        rc = not_run(f'mappability BigWig → wget -O {mapp} https://zenodo.org/records/5521424/files/hg38.fa.mappability_100bp.bw', dry)
        if rc: return rc
    mat = os.path.join(out, 'sample_matrix.txt')
    ctl = read_controls(a.controls)
    with open(mat, 'w') as fh:
        fh.write('SampleID\tBamFileName\tType\n'); fh.write(f'{a.sample}\t{a.bam}\tT\n')
        for i, (bam, sid) in enumerate(ctl):
            # 2026-09-06: 04-qc_norm_smooth_segment.R は case (T) が 1 検体だと行列が vector に落ちて
            # 'matrix(nrow=dim(RC_norm1)[1])' で停止する → 対照の 1 本を case にも入れて 2 検体以上にする (結果は検体名で絞る)
            fh.write(f'{sid}\t{bam}\t{"T" if (i == 0 and len(ctl) >= 6) else "C"}\n')
    runner = os.path.join(out, 'run_cnrnn.local.sh')
    src = open(os.path.join(tdir, 'run_cnrnn.sh')).read()
    for k, v in {'TARGET_BED': a.target_bed, 'REF_FASTA': a.fasta, 'MAPP_BW': mapp, 'SAMPLE_MATRIX': mat, 'OUTPUT_DIR': out}.items():
        import re
        src = re.sub(rf'^{k}=.*$', f'{k}="{v}"', src, count=1, flags=re.M)
    # runner を出力側にコピーするため、SCRIPT_DIR (= runner の場所) がツールの scripts/ を指さなくなる (2026-09-06 099: 02-calculate_gc_mapp.sh が無い → 127)
    src = re.sub(r'^SCRIPT_DIR=.*$', f'SCRIPT_DIR="{tdir}"', src, count=1, flags=re.M)
    open(runner, 'w').write(src)
    return sh(f'source {CONDA}/etc/profile.d/conda.sh && conda activate cnrnn_env && cd {tdir} && bash {runner}', dry, cpu_only=True)


XCNV_COLS = ['SAMPLE', 'CNV', 'INTERVAL', 'KB', 'CHR', 'MID_BP', 'TARGETS', 'NUM_TARG', 'Q_EXACT', 'Q_SOME', 'Q_NON_DIPLOID',
             'Q_START', 'Q_STOP', 'MEAN_RD', 'MEAN_ORIG_RD']


def standalone_to_xcnv(seg_tsv, sample, out_path, confidences=('High', 'ReviewRequired')):
    """standalone (cnv_wes_pipeline) の cnv_segments.tsv を XHMM .xcnv 形式に変換する (2026-09-07)。
    DECoNT / CNV-Espresso は「別 caller のコールを in silico で確認する」道具で、既定入力の XHMM が 099 に 1 件も出さないと
    何も確認できない → standalone の High/ReviewRequired を確認対象にする。Q 値は significance を丸めて入れる (上限 99)。"""
    import csv
    n = 0
    with open(seg_tsv) as fh, open(out_path, 'w') as out:
        out.write('\t'.join(XCNV_COLS) + '\n')
        for r in csv.DictReader(fh, delimiter='\t'):
            if str(r.get('sample_id', sample)) != str(sample) or r.get('cnv_type') not in ('DEL', 'DUP') or r.get('confidence') not in confidences:
                continue
            try:
                c, s, e = r['chrom'], int(r['start']), int(r['end']); nt = int(float(r.get('n_targets') or 1))
                q = min(99, int(round(float(r.get('significance') or 0) * 10)))
                l2 = float(r.get('median_log2_ratio') or 0)
            except (KeyError, ValueError):
                continue
            out.write('\t'.join(map(str, [sample, r['cnv_type'], f'{c}:{s}-{e}', f'{(e - s) / 1000:.2f}', c, (s + e) // 2,
                                          '0..0', nt, q, q, q, q, q, f'{l2 * 2:.2f}', '0'])) + '\n')
            n += 1
    print(f'[xcnv] standalone → xcnv: {n} calls ({", ".join(confidences)}) → {out_path}')
    return n


def resolve_polish_input(a, out):
    """DECoNT / CNV-Espresso の確認対象: --polish-source standalone (既定) なら standalone の segments を xcnv 化、xhmm なら XHMM の .xcnv。"""
    if a.polish_source == 'standalone' and a.standalone_tsv and os.path.exists(a.standalone_tsv):
        p = os.path.join(out, 'standalone_as_xcnv.tsv')
        n = standalone_to_xcnv(a.standalone_tsv, a.sample, p)
        if n > 0:
            return p, 'standalone'
        print('[xcnv] standalone に High/ReviewRequired の DEL/DUP が無い → XHMM の .xcnv に切替')
    if a.xhmm_xcnv and os.path.exists(a.xhmm_xcnv):
        return a.xhmm_xcnv, 'xhmm'
    return '', ''


def sambamba_depth(samb, bam, out_path, threads, dry, retries=3):
    """sambamba depth window を tmp → mv で書き、失敗したら再試行する (2026-09-07: 26 本中 20 本目で '[zlib] data error' が一過性に出て
    DECoNT が落ちた; 同じ BAM は単独では通る = I/O 競合)。既に非空の出力があれば再計算しない (再開時の 25 分を省く)。"""
    if os.path.exists(out_path) and os.path.getsize(out_path) > 1000:
        print(f'[decont] 深度あり (再計算しない): {os.path.basename(out_path)}'); return 0
    tmp = out_path + '.tmp'
    for k in range(retries):
        rc = sh(f'{samb} depth window -w 1000 -t {threads} {bam} > {tmp}', dry)
        if dry:
            return 0
        if rc == 0 and os.path.exists(tmp) and os.path.getsize(tmp) > 1000:
            os.replace(tmp, out_path); return 0
        print(f'[decont] sambamba depth 失敗 (rc={rc}, 試行 {k + 1}/{retries}): {bam}')
        # 2026-09-07: 対照 BAM が '[zlib] data error' で 3 回とも失敗したが、ディスク上のデータは正常で
        #   ページキャッシュ上の 1 ページが壊れていた (O_DIRECT 読みと通常読みの md5 が不一致、キャッシュ追い出し後は samtools で全読み可)。
        #   再試行の前にそのファイルのキャッシュを捨てる (root 不要)
        evict_page_cache(bam)
        import time; time.sleep(30)
    return rc or 1


def evict_page_cache(path):
    """posix_fadvise(DONTNEED) でファイルのページキャッシュを捨てる (壊れたキャッシュページを避けて再読込させる)。"""
    try:
        fd = os.open(path, os.O_RDONLY)
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        finally:
            os.close(fd)
        for extra in (path + '.bai', path[:-4] + '.bai' if path.endswith('.bam') else ''):
            if extra and os.path.exists(extra):
                fd = os.open(extra, os.O_RDONLY); os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED); os.close(fd)
        print(f'[decont] ページキャッシュを破棄して再読込: {os.path.basename(path)}')
        return True
    except Exception as e:  # noqa
        print(f'[decont] ページキャッシュ破棄に失敗 ({e})'); return False


def decont_name(sid):
    """DECoNT はファイル名を '_' で分割して検体名を取る (chr1_<name>.txt → split('_')[1]) ので、'_' を含む名前 (例: SAMPLE_1) は
    SAMPLE と誤認して read_depths が見つからず落ちる 。'_' → '-' に置換した名前で走らせる。"""
    return str(sid).replace('_', '-')


def run_decont(a, m, dry):
    tdir = m['tool_dir']; out = os.path.join(a.outdir, 'decont'); os.makedirs(out, exist_ok=True)
    xcnv, src = resolve_polish_input(a, out)
    if xcnv and os.path.exists(xcnv) and decont_name(a.sample) != a.sample and not dry:
        xcnv = rewrite_xcnv_sample(xcnv, a.sample, decont_name(a.sample), os.path.join(out, 'cnv_list_for_decont.tsv'))
    if src:
        print(f'[decont] 確認対象 = {src} ({xcnv})')
        if not dry:
            open(os.path.join(out, 'polish_source.txt'), 'w').write(a.polish_source + '\n')
    if not xcnv or not os.path.exists(xcnv):
        rc = not_run('--xhmm-xcnv (XHMM の .xcnv; パイプラインでは XHMM 出力を配線)', dry)
        if rc: return rc
    rd = os.path.join(out, 'read_depths'); os.makedirs(rd, exist_ok=True)
    samb = os.path.join(tdir, 'DECoNT', 'utils', 'sambamba-0.7.0-linux-static')
    if os.path.exists(samb) and not os.access(samb, os.X_OK):
        os.chmod(samb, 0o755)   # git clone 直後は実行権が無く exit 126 になる (2026-09-06)
    for bam, sid in [(a.bam, a.sample)] + read_controls(a.controls):
        rc = sambamba_depth(samb, bam, f'{rd}/{decont_name(sid)}.read_depths.txt', a.threads, dry)
        if rc: return rc
    # 2026-09-08: DECoNT_polish.py は scripts/ からの相対パス ../tmp ../tmp2 ../tmp3 を作業領域にする (共有)。BML 13 検体を並行実行すると
    #   他検体の chr*_<sample>.txt が残っていて read_depths を見失い 12/13 が失敗した → タスクごとに私有ツリー (outputs/utils は symlink、
    #   scripts はコピー、tmp* は空) を作ってそこで走らせる
    priv = os.path.join(out, 'DECoNT'); sdir = os.path.join(priv, 'scripts')
    if not dry:
        import shutil
        shutil.rmtree(priv, ignore_errors=True); os.makedirs(sdir, exist_ok=True)
        for sub in ('outputs', 'utils'):
            os.symlink(os.path.join(tdir, 'DECoNT', sub), os.path.join(priv, sub))
        shutil.copy2(os.path.join(tdir, 'DECoNT', 'scripts', 'DECoNT_polish.py'), sdir)
    return sh(f'source {CONDA}/etc/profile.d/conda.sh && conda activate DECoNT_linux && cd {sdir} && python DECoNT_polish.py -m pretrained -cn XHMM -i {xcnv} -o {out}/ -s {rd}/', dry, cpu_only=True)


def espresso_sample_name(sid):
    """CNV-Espresso は検体名を pandas で読むため数字だけの名前 (099) は int 化されて落ちる → 'S099' (2026-09-07)。"""
    sid = str(sid)
    return sid if not sid.isdigit() else f'S{sid}'


def rewrite_xcnv_sample(src_path, old, new, out_path):
    """.xcnv 風 TSV の 1 列目 (SAMPLE) が old の行だけを new に書き換えた複製を out_path に作る。"""
    with open(src_path) as fh, open(out_path, 'w') as out:
        for i, line in enumerate(fh):
            f = line.rstrip('\n').split('\t')
            if i > 0 and f and f[0] == str(old):
                f[0] = new
            out.write('\t'.join(f) + '\n')
    return out_path


def run_cnv_espresso(a, m, dry):
    tdir = m['tool_dir']; out = os.path.join(a.outdir, 'cnv_espresso'); os.makedirs(out, exist_ok=True)
    s = f'{tdir}/src/cnv_espresso.py'; py = f'source {CONDA}/etc/profile.d/conda.sh && conda activate cnv_espresso && python'
    cnv_list, src = resolve_polish_input(a, out)
    if not cnv_list:
        return not_run('確認対象の CNV 表が無い (--standalone-tsv の High/ReviewRequired か --xhmm-xcnv)', dry)
    print(f'[cnv_espresso] 確認対象 = {src} ({cnv_list})')
    if not dry:
        open(os.path.join(out, 'polish_source.txt'), 'w').write(a.polish_source + '\n')
    # 2026-09-07: 数字だけの検体名 (099) は pandas が int 化し images 段で str + int64 の TypeError → 'S099' で cov ファイルを作り、
    #   CNV 表の SAMPLE 列も同じ名前に書き換える (結果は normalize_calls で元の名前に戻す)
    name = espresso_sample_name(a.sample)
    if name != a.sample and not dry:
        cnv_list = rewrite_xcnv_sample(cnv_list, a.sample, name, os.path.join(out, 'cnv_list_for_espresso.tsv'))
    win = os.path.join(out, 'windows.bed'); rdd = os.path.join(out, 'rd'); os.makedirs(rdd, exist_ok=True)
    # 2026-09-07: windows.bed (chr,start,end,GC) をそのまま mosdepth --by に渡すと 4 列目が region 名扱いになり出力が 5 列になる →
    #   loadRD (4 列想定) が落ちる。mosdepth には 3 列版を渡す
    win3 = os.path.join(out, 'windows3.bed')
    cmds = [f'{py} {s} windows --target {a.target_bed} --ref {a.fasta} --output {out}',
            f'cut -f1-3 {win} > {win3}']
    for bam, sid in [(a.bam, name)] + [(b, espresso_sample_name(c)) for b, c in read_controls(a.controls)]:
        # README どおり <sid>.regions.bed.gz → <sid>.cov.bed.gz (chr,start,end,RD) に変換する。ツールは <sid>.cov.bed.gz から検体名を取るため、
        # regions 名のままだと 'CTRL_S1regions' という検体名になり reference/predict で自分の参照が見つからない (2026-09-07)
        cmds.append(f'{MOSDEPTH} -n --fasta {a.fasta} --by {win3} --mapq 30 {rdd}/{sid} {bam} && '
                    f'zcat {rdd}/{sid}.regions.bed.gz | cut -f1-4 | bgzip -c > {rdd}/{sid}.cov.bed.gz && tabix -f -p bed {rdd}/{sid}.cov.bed.gz')
    cmds += [f'find {rdd} -maxdepth 1 -name "*.cov.bed.gz" > {out}/sample_raw_rd.txt',
             f'test -s {out}/sample_raw_rd.txt',
             f'mkdir -p {out}/norm && {py} {s} normalization --input_list {out}/sample_raw_rd.txt --windows {win} --output {out}/norm/',   # 末尾 / 必須 (ツールは output_dir + filename と連結する; 2026-09-07)
             f'ls {out}/norm/*.gz > {out}/sample_norm_rd.txt',
             f'{py} {s} reference --project_dir {out} --norm_list {out}/sample_norm_rd.txt --num_ref {max(1, min(100, len(read_controls(a.controls))))} --corr_threshold -1',   # 参照数は対照数以下 (26 検体で 100 だと IndexError; 2026-09-07)
             f'{py} {s} images --rd_norm_dir {out}/norm/ --ref_dir {out}/ref_samples/ --cnv_list {cnv_list} --output {out} --overwrite_img False',
             f'{py} {s} predict --cnv_list {out}/cnv_info_w_img.csv --model {tdir}/model/MobileNet_v1_fine-tuning_3classes_log_transformed.h5 --output {out}/predictions.csv']
    for c in cmds:
        rc = sh(c, dry, cpu_only=True)
        if rc: return rc
    return 0


def run_ecole(a, m, dry):
    out = os.path.join(a.outdir, 'ecole'); os.makedirs(out, exist_ok=True)
    bins = a.normalized_bins
    if not bins or not os.path.exists(bins):
        rc = not_run('--normalized-bins (standalone cnv_wes_out/normalized_bins.tsv; CNV_WES_ADVANCED の出力)', dry)
        if rc: return rc
    ec = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'cnv_wes_pipeline', 'ecole_cnv.py')
    if not a.ecole_model:
        rc = not_run('--ecole-model (ecole_cnv.py train で院内学習した model.pt が未作成。公式重み Zenodo 8202814 は入力形式が異なり未取込)', dry)
        if rc: return rc
    return sh(f'{sys.executable} {ec} predict --bins {bins} --model {a.ecole_model} --out {out}/ecole_calls.tsv', dry)


def run_cnn_att(a, m, dry):
    return not_run('CNN-Att: 公開コードは Notebook.ipynb のみ (CLI 無し)。ECOLE 形式のエクソン窓 (1002 深度トークン) を作る前処理と CLI 化が必要。'
          '論文自身が held-out に Rare 層の真 CNV 窓が無いと明記 → 稀な病的 CNV への適用には院内独立評価が必須 (ガイド §9)。', dry)


def _infer_sex_from_bam(bam):
    """samtools idxstats の chrX/chrY リード比で性別を推定 (対照 TSV に性別が無いときの ML-ExonCNV 用; 2026-09-06)。"""
    try:
        out = subprocess.run(['samtools', 'idxstats', bam], capture_output=True, text=True, timeout=120).stdout
    except Exception:
        return ''
    x = y = 0
    for line in out.splitlines():
        f = line.split('\t')
        if len(f) >= 3 and f[0] in ('chrX', 'X'):
            x = int(f[2])
        elif len(f) >= 3 and f[0] in ('chrY', 'Y'):
            y = int(f[2])
    if x <= 0:
        return ''
    return 'XY' if y / x > 0.05 else 'XX'


def run_savvycnv(a, m, dry):
    """SavvyCNV (Laver 2022): off-target リードを bin (既定 200 kb) にして同一キットのコホート bincounts と SVD 補正 → HMM。
    2026-09-06 実装: --savvy-bincounts (コホートの *.coverageBinner dir) が必要。出力 cnvs.tsv → calls.bed。"""
    tdir = m.get('tool_dir', f'{TOOLS}/SavvySuite'); out = os.path.join(a.outdir, 'savvycnv'); os.makedirs(out, exist_ok=True)
    cp = a.savvy_cp or f'{tdir}:{tdir}/htsjdk-2.24.1.jar:{tdir}/jama-1.0.3.jar'
    if not os.path.exists(os.path.join(tdir, 'SavvyCNV.class')):
        return not_run(f'SavvySuite が未コンパイル ({tdir}; javac -cp htsjdk:jama *.java)', dry)
    bdir = a.savvy_bincounts
    panel = sorted(os.path.join(bdir, f) for f in os.listdir(bdir) if f.endswith('.coverageBinner')) if bdir and os.path.isdir(bdir) else []
    # 2026-09-07: コホート bincounts から検体本人/同一家系を名前規則で除く 
    self_like = [f for f in panel if same_individual_by_name(a.sample, os.path.basename(f).split('.')[0])]
    if self_like:
        print('[savvycnv] コホートから検体本人/同一家系を除外: ' + ', '.join(os.path.basename(f) for f in self_like))
        panel = [f for f in panel if f not in self_like]
    if len(panel) < 5:
        return not_run(f'同一キットのコホート coverageBinner が {len(panel)} 本 (最低 5; --savvy-bincounts / params.savvycnv_cohort_bincounts_dir)', dry)
    probe = os.path.join(out, f'{a.sample}.coverageBinner')
    rc = sh(f'java -XX:ParallelGCThreads=2 -cp {cp} CoverageBinner {a.bam} > {probe}', dry)
    if rc: return rc
    bs = a.savvy_bin_size
    rc = sh(f'java -Xmx16g -cp {cp} SavvyCNV -d {bs} {" ".join(panel)} {probe} > {out}/cnvs.tsv 2> {out}/savvycnv.log', dry)
    if rc: return rc
    return 0


def run_savvycnv_module_note(a, m, dry):
    return not_run('SavvyCNV: Nextflow モジュール modules/local/savvycnv.nf で実行 (params.savvycnv_cohort_bincounts_dir にコホート bin counts が必要; BML v2 では未整備)。', dry)


ADAPTERS = {'ml_exoncnv': run_ml_exoncnv, 'offpeak': run_offpeak, 'cnrnn': run_cnrnn, 'decont': run_decont,
            'cnv_espresso': run_cnv_espresso, 'ecole': run_ecole, 'cnn_att': run_cnn_att, 'savvycnv': run_savvycnv}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('list')
    c = sub.add_parser('check'); c.add_argument('--json', action='store_true')
    r = sub.add_parser('run')
    r.add_argument('--method', required=True, choices=sorted(ADAPTERS))
    r.add_argument('--sample', required=True); r.add_argument('--bam', required=True)
    r.add_argument('--sex', default='unknown'); r.add_argument('--vcf', default='')
    r.add_argument('--fasta', required=True); r.add_argument('--target-bed', required=True)
    r.add_argument('--controls', default='', help='TSV: BAM\\tID (同一キットの対照; BML PoN v2 の rescued BAM)')
    r.add_argument('--outdir', required=True); r.add_argument('--threads', type=int, default=4)
    r.add_argument('--dry-run', action='store_true')
    r.add_argument('--xhmm-xcnv', default=''); r.add_argument('--normalized-bins', default=''); r.add_argument('--ecole-model', default='')
    r.add_argument('--mappability-bw', default=''); r.add_argument('--control-id', default='bml_pon_v2'); r.add_argument('--control-build', action='store_true')
    r.add_argument('--control-vcf-pattern', default='', help='対照 VCF のパスパターン (例 /x/{id}.vcf.gz)'); r.add_argument('--control-sex', default='')
    r.add_argument('--savvy-bincounts', default='', help='SavvyCNV: 同一キットコホートの *.coverageBinner ディレクトリ')
    r.add_argument('--savvy-cp', default='', help='SavvyCNV: java classpath (既定 tools/SavvySuite:htsjdk:jama)')
    r.add_argument('--savvy-bin-size', type=int, default=200000)
    r.add_argument('--reuse-dir', default='', help='前回 publish された method_eval/<method>; 最終出力があれば再実行せず正規化だけ行う')
    r.add_argument('--ml-min-dep', type=int, default=30, help='ML-ExonCNV control-build の --min_dep (既定 50 だと平均深度 49 の対照が落ちる)')
    r.add_argument('--standalone-tsv', default='', help='cnv_wes_pipeline の cnv_segments.tsv (DECoNT / CNV-Espresso の確認対象に使う)')
    r.add_argument('--polish-source', default='standalone', choices=['standalone', 'xhmm'], help='DECoNT / CNV-Espresso が確認する CNV 表 (既定 standalone の High/ReviewRequired)')
    r.add_argument('--no-reuse', action='store_true')
    a = ap.parse_args()
    if a.cmd == 'list':
        for k, m in METHODS.items():
            print(f"{k:13s} {m['name']:22s} {m['year']}  {m['peer']:28s} {m['kind']}")
        return
    if a.cmd == 'check':
        rows = status_table()
        if a.json:
            print(json.dumps(rows, ensure_ascii=False, indent=1)); return
        for x in rows:
            print(f"{x['key']:13s} {x['name']:22s} {x['status']:36s} {x['role'][:70]}")
        return
    # 2026-09-06: アダプタは cwd=tool dir で実行することがある (OFF-PEAK) → 出力/入力を絶対パスに。
    #   docker (ML-ExonCNV) は Nextflow の staging symlink をコンテナ内で辿れない → realpath を渡す。
    a.outdir = os.path.abspath(a.outdir)
    for k in ('bam', 'vcf', 'fasta', 'target_bed', 'controls', 'xhmm_xcnv', 'normalized_bins', 'ecole_model', 'mappability_bw'):
        v = getattr(a, k, '')
        if v and os.path.exists(v):
            setattr(a, k, os.path.realpath(v))
    global ECOLE_MODEL
    ECOLE_MODEL = os.path.realpath(a.ecole_model) if getattr(a, 'ecole_model', '') and os.path.exists(a.ecole_model) else ''
    if a.controls and os.path.exists(a.controls):
        # 対照 TSV 内の BAM/VCF も realpath (symlink の PoN dir を docker にマウントできるように)
        rows = []
        for line in open(a.controls):
            p_ = line.rstrip('\n').split('\t')
            if p_ and p_[0] and not p_[0].startswith('#'):
                p_[0] = os.path.realpath(p_[0]) if os.path.exists(p_[0]) else p_[0]
                if len(p_) > 3 and p_[3] and os.path.exists(p_[3]):
                    p_[3] = os.path.realpath(p_[3])
            rows.append(p_)
        os.makedirs(a.outdir, exist_ok=True)
        # 2026-09-07: 検体本人 (別名で PoN に入っている場合を含む) と同一家系を対照から除く。検体本人が PoN に別名で入っている場合がある。
        #   CNV-Espresso の参照 1 位 (r=0.999) が本人になっていた。名前規則 + read name 一致 (同一ライブラリ) の 2 段で判定し、除外は controls.excluded.tsv に残す
        data_rows = [r for r in rows if r and r[0] and not r[0].startswith('#')]
        kept, excluded = filter_controls(data_rows, a.bam, a.sample, a.target_bed)
        ctl_abs = os.path.join(a.outdir, 'controls.realpath.tsv')
        open(ctl_abs, 'w').writelines('\t'.join(r) + '\n' for r in kept); a.controls = ctl_abs
        with open(os.path.join(a.outdir, 'controls.excluded.tsv'), 'w') as fh:
            for sid, why in excluded:
                fh.write(f'{sid}\t{why}\n')
        if excluded:
            print('[controls] 除外 (検体本人/同一家系): ' + ', '.join(f'{sid} [{why}]' for sid, why in excluded))
        global CONTROLS_HASH, CONTROLS_EXCLUDED, CONTROLS_N
        CONTROLS_HASH = controls_hash(ctl_abs); CONTROLS_EXCLUDED = excluded; CONTROLS_N = len(kept)
        print(f'[controls] 対照 {len(kept)} 本 (除外 {len(excluded)}; hash={CONTROLS_HASH})')
    m = METHODS[a.method]; st = m['check']()
    print(f'[{a.method}] status={st}  license={m.get("license","-")}')
    if not need(st) and not a.dry_run:
        hint = m.get("install", "(see repo)").format(tool_dir=m.get("tool_dir", ""))
        print(f'未導入: install → {hint}\n  repo: {m.get("repo","")}\n  caveat: {m.get("caveat","")}')
        write_status(a.outdir, a.method, 'not_installed', f'未導入 ({st}): {hint}')
        return sys.exit(2)
    if not a.dry_run and not a.no_reuse and try_reuse(a.method, a.outdir, a.sample, os.path.realpath(a.reuse_dir) if a.reuse_dir else '', a):
        calls = normalize_calls(a.method, a.outdir, a.sample)
        write_status(a.outdir, a.method, 'ran' if calls else 'failed', ('前回出力を再利用' if calls else '前回出力を再利用したが正規化できず'), calls, extra={'reused': True})
        sys.exit(0 if calls else 1)
    try:
        rc = ADAPTERS[a.method](a, m, a.dry_run)
    except Exception as e:  # noqa
        write_status(a.outdir, a.method, 'failed', f'{type(e).__name__}: {e}')
        raise
    if a.dry_run:
        sys.exit(rc)
    remove_dangling_symlinks(os.path.join(a.outdir, a.method))
    if rc == 0:
        calls = normalize_calls(a.method, a.outdir, a.sample)
        write_status(a.outdir, a.method, 'ran' if calls else 'failed', '' if calls else '実行したが出力が無い (ツールが exit 0 で失敗; log 参照)', calls)
    else:
        write_status(a.outdir, a.method, 'not_run' if LAST_REASON else 'failed', LAST_REASON or f'exit code {rc} (log 参照)')
    sys.exit(rc)


if __name__ == '__main__':
    main()
