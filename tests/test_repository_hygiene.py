"""Repository hygiene guard: nothing that must stay private may be committed.

Fails when the tracked tree contains
  * genomic / clinical data files (FASTQ, BAM/CRAM, VCF, …) or office reports,
  * large files (> 5 MB) that are probably data,
  * credentials (private keys, cloud / GitHub / Slack tokens, hard-coded passwords),
  * a concrete IPv4 address used as a connection target (ssh/scp/rsync/HostName/URL),
  * an absolute path under a personal mount (/media/<user>/...).

Run:  pytest tests/test_repository_hygiene.py
Small, synthetic fixtures may be placed under tests/data/ or scripts/tests/data/.
"""
from __future__ import annotations

import ipaddress
import os
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MAX_BYTES = 5 * 1024 * 1024

DATA_SUFFIXES = (
    '.fastq', '.fastq.gz', '.fq', '.fq.gz', '.bam', '.bai', '.cram', '.crai', '.sam',
    '.vcf', '.vcf.gz', '.bcf', '.gvcf', '.g.vcf.gz', '.tbi', '.csi',
    '.xlsx', '.xls', '.pptx', '.docx', '.odt', '.pdf', '.h5', '.hdf5', '.pkl', '.rds',
)
FIXTURE_DIRS = ('tests/data/', 'scripts/tests/data/')

SECRET_PATTERNS = {
    'private key': re.compile(r'-----BEGIN (?:RSA |EC |OPENSSH |DSA )?PRIVATE KEY-----'),
    'AWS access key': re.compile(r'\bAKIA[0-9A-Z]{16}\b'),
    'GitHub token': re.compile(r'\b(?:ghp|gho|ghu|ghs|ghr)_[A-Za-z0-9]{30,}\b|\bgithub_pat_[A-Za-z0-9_]{30,}'),
    'Slack token': re.compile(r'\bxox[abposr]-[A-Za-z0-9-]{10,}'),
    'OpenAI/Anthropic key': re.compile(r'\bsk-(?:ant-)?[A-Za-z0-9_-]{30,}'),
    'Google API key': re.compile(r'\bAIza[0-9A-Za-z_-]{35}\b'),
    'hard-coded password': re.compile(
        r'''(?i)\b(?:password|passwd|api[_-]?key|secret|token)\s*[:=]\s*["'][^"'\s$<{]{8,}["']'''),
}
# A literal IPv4 used as a connection target.
CONNECT_IP = re.compile(
    r'(?i)(?:\bssh\b|\bscp\b|\brsync\b|HostName|https?://|@)[^\n]{0,40}?'
    r'\b((?:\d{1,3}\.){3}\d{1,3})\b')
ALLOWED_IPS = {'127.0.0.1', '0.0.0.0', '192.168.0.1', '192.168.1.1'}  # loopback, router examples
PERSONAL_MOUNT = re.compile(r'/media/(?!usb\b|cdrom\b|\.\.\.)[A-Za-z][A-Za-z0-9_.-]*/')


def tracked_files() -> list[Path]:
    try:
        out = subprocess.run(['git', 'ls-files', '-z'], cwd=ROOT, check=True,
                             capture_output=True).stdout.decode()
        names = [n for n in out.split('\0') if n]
    except (OSError, subprocess.CalledProcessError):
        names = [str(p.relative_to(ROOT)) for p in ROOT.rglob('*')
                 if p.is_file() and '.git' not in p.parts]
    return [ROOT / n for n in names if (ROOT / n).is_file()]


def text_of(path: Path) -> str | None:
    try:
        raw = path.read_bytes()
    except OSError:
        return None
    if b'\0' in raw[:4096]:
        return None
    return raw.decode('utf-8', errors='ignore')


FILES = tracked_files()
THIS = Path(__file__).resolve()


def rel(p: Path) -> str:
    return p.relative_to(ROOT).as_posix()


def test_no_genomic_or_report_files():
    bad = [rel(p) for p in FILES
           if p.name.lower().endswith(DATA_SUFFIXES) and not rel(p).startswith(FIXTURE_DIRS)]
    assert not bad, f'data/report files must not be committed: {bad}'


def test_no_large_files():
    bad = [(rel(p), p.stat().st_size) for p in FILES
           if p.stat().st_size > MAX_BYTES and not rel(p).startswith(FIXTURE_DIRS)]
    assert not bad, f'files over {MAX_BYTES} bytes (data?): {bad}'


def test_no_credentials():
    hits = []
    for p in FILES:
        if p.resolve() == THIS:
            continue
        s = text_of(p)
        if s is None:
            continue
        for label, rx in SECRET_PATTERNS.items():
            for m in rx.finditer(s):
                line = s.count('\n', 0, m.start()) + 1
                hits.append(f'{rel(p)}:{line} {label}')
    assert not hits, 'possible credentials:\n' + '\n'.join(hits)


def test_no_concrete_connection_targets():
    hits = []
    for p in FILES:
        if p.resolve() == THIS:
            continue
        s = text_of(p)
        if s is None:
            continue
        for m in CONNECT_IP.finditer(s):
            ip = m.group(1)
            try:
                ipaddress.IPv4Address(ip)
            except ValueError:
                continue  # version strings such as 4.5.0.0 are not addresses
            if ip in ALLOWED_IPS or ipaddress.IPv4Address(ip) in ipaddress.IPv4Network('192.0.2.0/24'):
                continue
            line = s.count('\n', 0, m.start()) + 1
            hits.append(f'{rel(p)}:{line} {ip}')
    assert not hits, ('use a placeholder such as <server-ip> instead of a real address:\n'
                      + '\n'.join(hits))


def test_no_personal_mount_paths():
    hits = []
    for p in FILES:
        if p.resolve() == THIS:
            continue
        s = text_of(p)
        if s is None:
            continue
        for m in PERSONAL_MOUNT.finditer(s):
            line = s.count('\n', 0, m.start()) + 1
            hits.append(f'{rel(p)}:{line} {m.group(0)}')
    assert not hits, 'use /data/... or a parameter instead of a personal mount:\n' + '\n'.join(hits[:50])


@pytest.mark.parametrize('name', ['README.md', 'LICENSE', 'CITATION.cff', 'requirements.txt',
                                  'Dockerfile', '.gitignore', 'CHANGELOG.md',
                                  'THIRD_PARTY_NOTICES.md'])
def test_release_files_present(name):
    assert (ROOT / name).is_file(), f'{name} is required for a public release'


def test_gitignore_blocks_genomic_data():
    gi = (ROOT / '.gitignore').read_text(encoding='utf-8')
    for pat in ('*.bam', '*.cram', '*.fastq.gz', '*.vcf', '*.vcf.gz', '.env'):
        assert pat in gi.split(), f'.gitignore must contain {pat}'


def test_citation_cff_is_valid_yaml():
    yaml = pytest.importorskip('yaml')
    data = yaml.safe_load((ROOT / 'CITATION.cff').read_text(encoding='utf-8'))
    assert data['cff-version'] and data['title'] and data['authors']
    assert data['license'] == 'MIT'
