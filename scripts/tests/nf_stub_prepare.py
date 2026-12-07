#!/usr/bin/env python3
"""Prepare a sandbox for `nextflow run -stub-run` in CI.

Every parameter that holds an absolute path (references, databases, tools) is
re-rooted under SANDBOX and created as an empty placeholder, so the stub run
needs no real reference data.  Writes:
  SANDBOX/params.json      -> pass with  -params-file
  SANDBOX/samplesheet.csv  -> one synthetic sample with empty FASTQ placeholders

Usage: nf_stub_prepare.py SANDBOX [nextflow-binary] [profile]
"""
import json
import re
import subprocess
import sys
from pathlib import Path

SKIP = {'input', 'outdir'}
COMPANIONS = ('.fai', '.idx', '.tbi', '.csi', '.bai', '.crai')


def main() -> None:
    sandbox = Path(sys.argv[1]).resolve()
    nf = sys.argv[2] if len(sys.argv) > 2 else 'nextflow'
    profile = sys.argv[3] if len(sys.argv) > 3 else 'test'
    nf_dir = Path(__file__).resolve().parents[2] / 'nextflow'
    flat = subprocess.run([nf, 'config', '-flat', '-profile', profile, 'main.nf'],
                          cwd=nf_dir, check=True, capture_output=True, text=True).stdout
    paths = {}
    for m in re.finditer(r"^params\.(\S+) = '(/[^']*)'$", flat, re.M):
        name, value = m.groups()
        if name not in SKIP:
            paths[name] = value
    values = set(paths.values())
    params = {}
    for name, value in paths.items():
        target = sandbox / 'root' / value.lstrip('/')
        if any(v != value and v.startswith(value.rstrip('/') + '/') for v in values):
            target.mkdir(parents=True, exist_ok=True)    # prefix of other paths: directory
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.touch()
            # companion index files that workflows open with checkIfExists
            for sfx in COMPANIONS:
                Path(str(target) + sfx).touch()
            if target.suffix in ('.fasta', '.fa'):
                target.with_suffix('.dict').touch()
        params[name] = str(target)
    fq = sandbox / 'fastq'
    fq.mkdir(parents=True, exist_ok=True)
    r1, r2 = fq / 'S1_R1.fastq.gz', fq / 'S1_R2.fastq.gz'
    r1.touch(); r2.touch()
    (sandbox / 'samplesheet.csv').write_text(f'sample,sex,fastq_1,fastq_2\nS1,female,{r1},{r2}\n')
    (sandbox / 'params.json').write_text(json.dumps(params, indent=1))
    print(f'{len(params)} path parameters re-rooted under {sandbox}/root')


if __name__ == '__main__':
    main()
