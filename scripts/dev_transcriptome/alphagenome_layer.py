#!/usr/bin/env python3
"""AlphaGenome Atlas layer (PREDICTED molecular impact) — optional plugin.

Queries the precomputed AlphaGenome Atlas (AVI score + per-modality scores: RNA_SEQ,
SPLICE_SITES, SPLICE_JUNCTIONS, SPLICE_SITE_USAGE, ATAC/DNASE, POLYADENYLATION …) for
candidate SNVs. Requires an API key (free, non-commercial) in
  $ALPHAGENOME_API_KEY  or  ~/.alphagenome_api_key
and the `alphagenome` package in its own venv (~/miniconda3/envs/alphagenome_venv —
never install it into the pipeline env; it pins pandas<3).

Design rule: these are PREDICTIONS. They live in the Molecular-Impact block and are
never mixed with OBSERVED expression atlases (GTEx / BrainSpan / evodevo / scRNA).

API:  query(variants, out_dir) → {vid: {'pred_AVI': float|None, 'pred_ag_splice': ..., 'pred_ag_expression': ...,
                                        'pred_ag_chromatin': ..., 'pred_ag_polyA': ..., 'pred_ag_top': str, 'pred_ag_note': str}}
Results are cached in <out_dir>/alphagenome_cache.tsv so re-runs do not re-query.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pandas as pd

VENV_PY = os.path.expanduser('~/miniconda3/envs/alphagenome_venv/bin/python')
KEY_FILE = os.path.expanduser('~/.alphagenome_api_key')
SCORERS = ['AVI', 'RNA_SEQ', 'SPLICE_SITES', 'SPLICE_JUNCTIONS', 'SPLICE_SITE_USAGE', 'ATAC', 'DNASE', 'POLYADENYLATION']
COLS = ['pred_AVI', 'pred_ag_splice', 'pred_ag_expression', 'pred_ag_chromatin', 'pred_ag_polyA', 'pred_ag_top', 'pred_ag_note']

_WORKER = r'''
import json, sys, math
import numpy as np
from alphagenome.atlas import atlas
from alphagenome.data import genome
key = sys.argv[1]; inp = sys.argv[2]; outp = sys.argv[3]
scorers = sys.argv[4].split(',')
client = atlas.create(key)
meta = client.scorer_metadata()
avail = [s for s in scorers if s in meta]
vs = [json.loads(l) for l in open(inp)]
variants = [genome.Variant(chromosome=v['chr'], position=v['pos'], reference_bases=v['ref'], alternate_bases=v['alt'], name=v['vid']) for v in vs]
res = {}
B = 200
for i in range(0, len(variants), B):
    batch = variants[i:i + B]
    try:
        out = client.query_variants(batch, requested_scorers=avail, progress_bar=False)
    except Exception as e:
        for v in batch:
            res.setdefault(v.name, {})['error'] = str(e)[:200]
        continue
    for scorer, ad in out.items():
        names = list(ad.obs.get('variant_name', ad.obs.index)) if hasattr(ad, 'obs') else []
        X = np.asarray(ad.X) if hasattr(ad, 'X') and ad.X is not None else None
        if X is None:
            continue
        for j, nm in enumerate(names):
            row = X[j]
            val = float(np.nanmax(np.abs(row))) if row.size else None
            res.setdefault(nm, {})[scorer] = val
            if scorer == 'AVI' and 'calibrated_scores' in ad.layers:
                res[nm]['AVI_calibrated'] = float(np.nanmax(np.asarray(ad.layers['calibrated_scores'])[j]))
json.dump({'available_scorers': avail, 'all_scorers': list(meta), 'results': res}, open(outp, 'w'))
'''


def api_key():
    k = os.environ.get('ALPHAGENOME_API_KEY', '').strip()
    if not k and os.path.exists(KEY_FILE):
        k = open(KEY_FILE).read().strip()
    return k


def available():
    return bool(api_key()) and os.path.exists(VENV_PY)


def status():
    if not os.path.exists(VENV_PY):
        return 'alphagenome venv 未導入'
    if not api_key():
        return 'API key 未設定 (~/.alphagenome_api_key または $ALPHAGENOME_API_KEY; https://deepmind.google.com/science/alphagenome)'
    return 'ready'


def query(variants, out_dir):
    """variants: iterable of (chr, pos, ref, alt). SNVs only are precomputed; indels are skipped."""
    empty = {c: None for c in COLS}
    if not available():
        return {}
    os.makedirs(out_dir, exist_ok=True)
    cache_p = os.path.join(out_dir, 'alphagenome_cache.tsv')
    cache = {}
    if os.path.exists(cache_p):
        for r in pd.read_csv(cache_p, sep='\t').to_dict('records'):
            cache[r['variant']] = r
    todo = []
    for c, p, ref, alt in variants:
        vid = f'{c}:{p}:{ref}>{alt}'
        if vid in cache or len(ref) != 1 or len(alt) != 1:
            continue
        todo.append({'chr': c, 'pos': int(p), 'ref': ref, 'alt': alt, 'vid': vid})
    if todo:
        inp = os.path.join(out_dir, 'alphagenome_in.jsonl')
        outp = os.path.join(out_dir, 'alphagenome_out.json')
        with open(inp, 'w') as fh:
            for v in todo:
                fh.write(json.dumps(v) + '\n')
        wp = os.path.join(out_dir, 'alphagenome_worker.py')
        with open(wp, 'w') as fh:
            fh.write(_WORKER)
        rc = subprocess.call([VENV_PY, wp, api_key(), inp, outp, ','.join(SCORERS)],
                             stdout=open(os.path.join(out_dir, 'alphagenome.log'), 'w'), stderr=subprocess.STDOUT)
        if rc == 0 and os.path.exists(outp):
            data = json.load(open(outp))
            for v in todo:
                r = data['results'].get(v['vid'], {})
                splice = max([x for x in (r.get('SPLICE_SITES'), r.get('SPLICE_JUNCTIONS'), r.get('SPLICE_SITE_USAGE')) if x is not None] or [float('nan')])
                chrom = max([x for x in (r.get('ATAC'), r.get('DNASE')) if x is not None] or [float('nan')])
                mods = {k: r.get(k) for k in ('RNA_SEQ', 'SPLICE_SITES', 'SPLICE_JUNCTIONS', 'SPLICE_SITE_USAGE', 'ATAC', 'DNASE', 'POLYADENYLATION') if r.get(k) is not None}
                top = max(mods, key=mods.get) if mods else ''
                cache[v['vid']] = {'variant': v['vid'], 'pred_AVI': r.get('AVI_calibrated', r.get('AVI')),
                                   'pred_ag_splice': splice, 'pred_ag_expression': r.get('RNA_SEQ'), 'pred_ag_chromatin': chrom,
                                   'pred_ag_polyA': r.get('POLYADENYLATION'), 'pred_ag_top': top,
                                   'pred_ag_note': r.get('error', '') or f"scorers={','.join(data.get('available_scorers', []))}"}
            pd.DataFrame(list(cache.values())).to_csv(cache_p, sep='\t', index=False)
    out = {}
    for c, p, ref, alt in variants:
        vid = f'{c}:{p}:{ref}>{alt}'
        r = cache.get(vid)
        out[vid] = {k: (r.get(k) if r else None) for k in COLS} if r else dict(empty, pred_ag_note='indel (Atlas は SNV のみ)' if (len(ref) != 1 or len(alt) != 1) else '')
    return out


if __name__ == '__main__':
    print(status())
