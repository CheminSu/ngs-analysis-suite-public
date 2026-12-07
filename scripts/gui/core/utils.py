#!/usr/bin/env python3
"""
NGS GUI ユーティリティ関数
===========================
共通ユーティリティ関数
"""

import os
import re
from pathlib import Path
from typing import Optional, List, Tuple


def extract_sample_id_from_fastq(file_path: str) -> str:
    """FASTQファイル名からサンプルIDを自動抽出"""
    if not file_path:
        return ""

    basename = os.path.basename(file_path)

    # パターン1: sample_R1.fastq.gz, sample-R1.fastq.gz
    match = re.match(r'^(.+?)[-_](?:R[12]|[12])(?:[-_.]|\.fastq)', basename, re.IGNORECASE)
    if match:
        return match.group(1)

    # パターン2: sample.R1.fastq.gz
    match = re.match(r'^(.+?)\.(?:R[12]|[12])(?:\.|\.fastq)', basename, re.IGNORECASE)
    if match:
        return match.group(1)

    # フォールバック: 拡張子を除去
    name = re.sub(r'\.fastq\.gz$|\.fq\.gz$|\.fastq$|\.fq$', '', basename, flags=re.IGNORECASE)
    name = re.sub(r'[-_]?R?[12]$', '', name, flags=re.IGNORECASE)
    return name


def auto_detect_r2(r1_path: str) -> Optional[str]:
    """R1ファイルからR2ファイルを自動検出"""
    if not r1_path or not os.path.exists(r1_path):
        return None

    r1_dir = os.path.dirname(r1_path)
    r1_name = os.path.basename(r1_path)

    # R1 -> R2 の置換パターン
    patterns = [
        (r'_R1([._])', r'_R2\1'),
        (r'_1\.', r'_2.'),
        (r'\.R1\.', r'.R2.'),
        (r'_R1\.', r'_R2.'),
        (r'\.1\.', r'.2.'),
    ]

    for pattern, replacement in patterns:
        r2_name = re.sub(pattern, replacement, r1_name, flags=re.IGNORECASE)
        if r2_name != r1_name:
            r2_path = os.path.join(r1_dir, r2_name)
            if os.path.exists(r2_path):
                return r2_path

    return None


def validate_fastq_pair(r1: str, r2: str) -> Tuple[bool, str]:
    """FASTQペアを検証"""
    if not r1 or not r2:
        return False, "Both R1 and R2 files are required"

    if not os.path.exists(r1):
        return False, f"R1 file not found: {r1}"

    if not os.path.exists(r2):
        return False, f"R2 file not found: {r2}"

    # 基本的なファイル名チェック
    r1_name = os.path.basename(r1).lower()
    r2_name = os.path.basename(r2).lower()

    if r1_name == r2_name:
        return False, "R1 and R2 files have the same name"

    return True, "OK"


def validate_bam_file(bam_path: str) -> Tuple[bool, str]:
    """BAMファイルを検証"""
    if not bam_path:
        return False, "BAM file path is required"

    if not os.path.exists(bam_path):
        return False, f"BAM file not found: {bam_path}"

    # インデックスファイルの確認
    bai_path = bam_path + ".bai"
    if not os.path.exists(bai_path):
        # 別のインデックス形式
        bai_path2 = bam_path.replace(".bam", ".bai")
        if not os.path.exists(bai_path2):
            return False, f"BAM index not found: expected {bai_path} or {bai_path2}"

    return True, "OK"


def sanitize_sample_id(sample_id: str) -> str:
    """サンプルIDをサニタイズ"""
    if not sample_id:
        return ""

    # 全角文字を半角に変換
    fullwidth = "０１２３４５６７８９ＡＢＣＤＥＦＧＨＩＪＫＬＭＮＯＰＱＲＳＴＵＶＷＸＹＺａｂｃｄｅｆｇｈｉｊｋｌｍｎｏｐｑｒｓｔｕｖｗｘｙｚ"
    halfwidth = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    trans_table = str.maketrans(fullwidth, halfwidth)

    result = sample_id.translate(trans_table)
    result = result.replace(' ', '_')
    result = re.sub(r'[^a-zA-Z0-9_.-]', '', result)

    return result


def find_files_by_pattern(directory: str, patterns: List[str]) -> List[str]:
    """パターンに一致するファイルを検索"""
    results = []
    dir_path = Path(directory)

    if not dir_path.exists():
        return results

    for pattern in patterns:
        results.extend(str(p) for p in dir_path.glob(pattern))

    return sorted(set(results))


def get_sample_id_from_bam(bam_path: str) -> str:
    """BAMファイル名からサンプルIDを取得"""
    if not bam_path:
        return ""

    basename = os.path.basename(bam_path)
    # .bam と各種サフィックスを除去
    for suffix in ['.bqsr.bam', '.sorted.bam', '.dedup.bam', '.bam']:
        if basename.endswith(suffix):
            return basename[:-len(suffix)]

    return basename


def format_file_size(size_bytes: int) -> str:
    """ファイルサイズをフォーマット"""
    for unit in ['B', 'KB', 'MB', 'GB', 'TB']:
        if size_bytes < 1024.0:
            return f"{size_bytes:.1f} {unit}"
        size_bytes /= 1024.0
    return f"{size_bytes:.1f} PB"


def create_ped_content(proband_id: str, father_id: str, mother_id: str,
                       proband_sex: int = 0, affected: int = 2,
                       family_id: str = None) -> str:
    """PEDファイルの内容を生成"""
    fam_id = family_id or f"FAM_{proband_id}"

    lines = []

    # Proband
    sex_str = str(proband_sex) if proband_sex in [1, 2] else "0"
    lines.append(f"{fam_id}\t{proband_id}\t{father_id}\t{mother_id}\t{sex_str}\t{affected}")

    # Father
    lines.append(f"{fam_id}\t{father_id}\t0\t0\t1\t1")

    # Mother
    lines.append(f"{fam_id}\t{mother_id}\t0\t0\t2\t1")

    return "\n".join(lines) + "\n"


def parse_hpo_terms(hpo_string: str) -> List[str]:
    """HPO terms文字列をパース"""
    if not hpo_string:
        return []

    # カンマ、スペース、セミコロンで分割
    terms = re.split(r'[,;\s]+', hpo_string.strip())

    # HP:で始まる有効なtermsのみフィルタ
    valid_terms = []
    for term in terms:
        term = term.strip()
        if term.upper().startswith('HP:'):
            # フォーマット正規化
            match = re.match(r'HP:?(\d+)', term, re.IGNORECASE)
            if match:
                valid_terms.append(f"HP:{match.group(1).zfill(7)}")
        elif re.match(r'^\d+$', term):
            # 数字のみの場合
            valid_terms.append(f"HP:{term.zfill(7)}")

    return valid_terms


def detect_system_resources() -> dict:
    """システムリソースを検出"""
    info = {
        'cpu_count': os.cpu_count() or 1,
        'memory_gb': 0,
        'gpu_count': 0,
        'gpu_memory_mb': 0,
    }

    # メモリ検出
    try:
        with open('/proc/meminfo', 'r') as f:
            for line in f:
                if line.startswith('MemTotal:'):
                    mem_kb = int(line.split()[1])
                    info['memory_gb'] = mem_kb // (1024 * 1024)
                    break
    except:
        pass

    # GPU検出
    try:
        import subprocess
        result = subprocess.run(['nvidia-smi', '-L'], capture_output=True, text=True, timeout=10)
        if result.returncode == 0:
            info['gpu_count'] = len(result.stdout.strip().split('\n'))

            # GPUメモリ
            result2 = subprocess.run(
                ['nvidia-smi', '--query-gpu=memory.total', '--format=csv,noheader,nounits'],
                capture_output=True, text=True, timeout=10
            )
            if result2.returncode == 0:
                info['gpu_memory_mb'] = int(result2.stdout.strip().split('\n')[0])
    except:
        pass

    return info
