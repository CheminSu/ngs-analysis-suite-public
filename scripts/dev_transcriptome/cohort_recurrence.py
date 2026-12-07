#!/usr/bin/env python3
"""Build a cohort recurrence table from existing dev_aware_annotation outputs.

Variants that recur across many unrelated singleton samples (esp. homozygous) are
almost always alignment/reference artifacts or common alleles missing from gnomAD
(e.g. large indels). The annotator uses this table to down-weight V.

  python cohort_recurrence.py /data/extradrive21/BML_WES_Singleton [more dirs...]
    → <RES_DIR>/cohort_recurrence.tsv (variant, n_samples, n_hom, samples)
"""
import glob
import os
import sys
from collections import defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import resources as R  # noqa: E402


def main(dirs):
    seen = defaultdict(set)
    hom = defaultdict(set)
    samples = set()
    for d in dirs:
        for tsv in glob.glob(os.path.join(d, '*', 'dev_transcriptome', '*_dev_aware_annotation.tsv')) + \
                glob.glob(os.path.join(d, '*', 'Result', 'dev_transcriptome', '*_dev_aware_annotation.tsv')):
            sid = os.path.basename(tsv).replace('_dev_aware_annotation.tsv', '')
            samples.add(sid)
            df = pd.read_csv(tsv, sep='\t', usecols=['variant', 'GT', 'zygosity'], low_memory=False)
            for v, gt, zy in df.itertuples(index=False):
                seen[v].add(sid)
                if str(gt) in ('1/1', '1|1') or str(zy).lower().startswith('hom'):
                    hom[v].add(sid)
    rows = [{'variant': v, 'n_samples': len(s), 'n_hom': len(hom.get(v, ())), 'n_cohort': len(samples),
             'samples': ';'.join(sorted(s))} for v, s in seen.items() if len(s) >= 2]
    out = pd.DataFrame(rows).sort_values('n_samples', ascending=False)
    path = os.path.join(R.RES_DIR, 'cohort_recurrence.tsv')
    out.to_csv(path, sep='\t', index=False)
    print(f'{len(samples)} samples, {len(out)} recurrent variants → {path}')
    print(out.head(15).to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1:] or ['/data/extradrive21/BML_WES_Singleton'])
