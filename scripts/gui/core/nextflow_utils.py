#!/usr/bin/env python3
"""
Nextflow ユーティリティ
========================
GUI から Nextflow パイプラインを実行するための補助関数群。

- サンプルシート CSV 生成
- params.yaml 生成
- Nextflow 出力パーサー
- バイナリ検索ヘルパー
"""

import os
import re
import shutil
from datetime import datetime
from typing import Dict, List, Optional, Tuple

# ─── Bash専用キー（params.yaml に含めない） ────────────────────────────────────
BASH_ONLY_KEYS = {
    'excel_vep_full', 'excel_slivar_full', 'excel_high_damage',
    'excel_inheritance', 'excel_ar_candidates', 'excel_adar',
    'filter_mode', 'filter_af_max', 'filter_dp_min',
    'parse_method', 'parse_af_max', 'parse_dp_min',
    'use_parabricks_mutect', 'use_gatk_mutect2',
    'reference_genome',  # GUI内部でのみ使用
}

# ─── Nextflow パラメータとして有効なキー ────────────────────────────────────────
NEXTFLOW_PARAM_KEYS = {
    # ツールフラグ
    'run_deepvariant', 'run_gatk', 'run_sv_analysis',
    'run_manta', 'run_delly', 'run_smoove', 'run_survivor',
    'run_whatshap', 'run_megane', 'run_promoterai',
    'run_cnvkit', 'run_exomiser',
    'run_gatk_gcnv', 'run_expansion_hunter',
    'run_clincnv', 'run_excavator2',
    # CNV PoN / mappability-aware rebuilt scattered model (kit-specific, opt-in)
    'gcnv_scattered_model_dir', 'gcnv_saved_model_dir', 'gcnv_saved_ploidy_dir',
    'cnv_problematic_bed', 'gcnv_mappability_track',
    'run_annotsv', 'run_mosaic', 'run_mtdna',
    'run_kinship_analysis',
    'run_annotsv_manta', 'run_annotsv_delly',
    'run_annotsv_smoove', 'run_annotsv_survivor', 'run_annotsv_gcnv',
    'annotate_cnv',
    'run_high_damage', 'run_clinvar_extract', 'run_acmg_sf', 'run_vus_watchlist',
    # フィルタ閾値
    'min_dp', 'gq_strict', 'gq_loose',
    'ab_min', 'ab_max', 'af_gnomad_max', 'jp_af_max',
    'spliceai_threshold', 'alphamissense_threshold',
    'revel_threshold', 'cadd_threshold', 'popeve_threshold',
    # GATK Hard Filter (Best Practices)
    'run_gatk_hard_filter',
    'gatk_snp_qd', 'gatk_snp_fs', 'gatk_snp_sor',
    'gatk_snp_mq', 'gatk_snp_mqrs', 'gatk_snp_rprs',
    'gatk_indel_qd', 'gatk_indel_fs', 'gatk_indel_sor', 'gatk_indel_rprs',
    # VEP
    'vep_fork', 'vep_buffer_size', 'vep_annotation_preset',
    # VEPプラグイン
    'vep_plugin_dbnsfp', 'vep_plugin_spliceai',
    'vep_plugin_g2p', 'vep_plugin_hgmd',
    'vep_plugin_cadd', 'vep_plugin_clinvar',
    # SURVIVOR
    'survivor_distance', 'survivor_min_callers',
    'survivor_min_size', 'survivor_type',
    # Sequencing type / target BED / capture kit
    'seq_type', 'target_bed', 'capture_kit',
    # Manta / Delly
    'manta_exome_mode', 'delly_exclude',
    # CNVkit / GATK gCNV / ExomeDepth / Ensemble / ClassifyCNV
    'cnvkit_target_bed', 'gcnv_intervals_bed', 'run_exomedepth',
    'run_cnv_ensemble', 'run_classifycnv',
    # Exomiser
    'exomiser_priority', 'exomiser_pathogenicity_sources',
    'hpo_terms',
    # リソース
    'num_gpus', 'cnvkit_threads', 'fastp_threads',
    # QC
    'skip_fastqc', 'skip_multiqc',
    # CNV Control BAM
    'ctr_bam_dir', 'ctr_bam_pattern',
    # Excel
    'excel_mode',
}


# ═══════════════════════════════════════════════════════════════════════════════
#  サンプルシート CSV 生成
# ═══════════════════════════════════════════════════════════════════════════════

def generate_samplesheet_csv(
    mode: str,
    samples: Dict[str, Dict[str, str]],
    output_dir: str,
    family_id: str = "FAM001",
) -> str:
    """GUI入力からnf-core形式のサンプルシートCSVを生成する。

    Parameters
    ----------
    mode : str
        "trio", "singleton", "vcf_trio", "vcf_singleton"
    samples : dict
        キー: "proband" (+ "father", "mother" for trio)
        値:
          FASTQ mode: {"id": str, "r1": str, "r2": str, "sex": str(optional)}
          VCF mode:   {"id": str, "vcf": str, "bam": str(optional), "bai": str(optional), "sex": str(optional)}
    output_dir : str
        出力ディレクトリ
    family_id : str
        家族ID

    Returns
    -------
    str
        生成されたCSVのパス
    """
    config_dir = os.path.join(output_dir, "config")
    os.makedirs(config_dir, exist_ok=True)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    csv_path = os.path.join(config_dir, f"samplesheet_{timestamp}.csv")

    # VCF mode uses different samplesheet format
    if mode.startswith("vcf_"):
        return _generate_vcf_samplesheet(mode, samples, csv_path, family_id)

    header = "sample,fastq_1,fastq_2,family_id,role,sex"

    rows = []
    if mode == "trio":
        for role in ("proband", "father", "mother"):
            s = samples.get(role, {})
            sample_id = s.get("id", role)
            r1 = s.get("r1", "")
            r2 = s.get("r2", "")
            sex = s.get("sex", _default_sex(role))
            rows.append(f"{sample_id},{r1},{r2},{family_id},{role},{sex}")
    else:
        s = samples.get("sample", samples.get("proband", {}))
        sample_id = s.get("id", "sample")
        r1 = s.get("r1", "")
        r2 = s.get("r2", "")
        sex = s.get("sex", "unknown")
        rows.append(f"{sample_id},{r1},{r2},{family_id},proband,{sex}")

    with open(csv_path, "w") as f:
        f.write(header + "\n")
        for row in rows:
            f.write(row + "\n")

    return csv_path


def _generate_vcf_samplesheet(
    mode: str,
    samples: Dict[str, Dict[str, str]],
    csv_path: str,
    family_id: str,
) -> str:
    """VCFモード用サンプルシートCSVを生成する。

    VCFモードでは vcf が必須、bam/bai はオプション（SV/CNV解析に使用）。
    """
    header = "sample,vcf,bam,bai,family_id,role,sex"

    rows = []
    is_trio = mode == "vcf_trio"

    if is_trio:
        for role in ("proband", "father", "mother"):
            s = samples.get(role, {})
            sample_id = s.get("id", role)
            vcf = s.get("vcf", "")
            bam = s.get("bam", "")
            bai = s.get("bai", "")
            sex = s.get("sex", _default_sex(role))
            rows.append(f"{sample_id},{vcf},{bam},{bai},{family_id},{role},{sex}")
    else:
        s = samples.get("sample", samples.get("proband", {}))
        sample_id = s.get("id", "sample")
        vcf = s.get("vcf", "")
        bam = s.get("bam", "")
        bai = s.get("bai", "")
        sex = s.get("sex", "unknown")
        rows.append(f"{sample_id},{vcf},{bam},{bai},{family_id},proband,{sex}")

    with open(csv_path, "w") as f:
        f.write(header + "\n")
        for row in rows:
            f.write(row + "\n")

    return csv_path


def _default_sex(role: str) -> str:
    """ロールからデフォルトの性別を推定"""
    if role == "father":
        return "male"
    elif role == "mother":
        return "female"
    return "unknown"


# ═══════════════════════════════════════════════════════════════════════════════
#  params.yaml 生成
# ═══════════════════════════════════════════════════════════════════════════════

def generate_params_yaml(
    settings: Dict,
    mode: str,
    samplesheet_path: str,
    output_dir: str,
    ped_file: str = "",
    max_cpus: int = 20,
    max_memory: int = 178,
) -> str:
    """GUI設定辞書からNextflow params.yamlを生成する。

    PyYAML非依存。フラット構造のみ対応。

    Parameters
    ----------
    settings : dict
        GUI の PRESETS settings から取得した辞書
    mode : str
        "trio" or "singleton"
    samplesheet_path : str
        generate_samplesheet_csv() の戻り値
    output_dir : str
        Nextflow outdir
    ped_file : str
        PEDファイルパス（空文字で省略）
    max_cpus : int
        最大CPU数
    max_memory : int
        最大メモリ(GB)

    Returns
    -------
    str
        生成されたYAMLファイルのパス
    """
    config_dir = os.path.join(output_dir, "config")
    os.makedirs(config_dir, exist_ok=True)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    yaml_path = os.path.join(config_dir, f"params_{timestamp}.yaml")

    # Nextflow専用パラメータ
    params = {
        "input": samplesheet_path,
        "mode": mode,
        "outdir": output_dir,
        "max_cpus": max_cpus,
        "max_memory": f"{max_memory}.GB",
    }
    if ped_file:
        params["ped"] = ped_file

    # GUI設定からNextflow互換キーのみ抽出
    for key, value in settings.items():
        if key in BASH_ONLY_KEYS:
            continue
        if key in NEXTFLOW_PARAM_KEYS:
            params[key] = value

    with open(yaml_path, "w") as f:
        f.write(f"# Nextflow params - Generated {datetime.now().isoformat()}\n")
        f.write(f"# Mode: {mode}\n\n")
        for key, value in params.items():
            f.write(f"{key}: {_yaml_value(value)}\n")

    return yaml_path


def _yaml_value(value) -> str:
    """PythonオブジェクトをYAML値文字列に変換（PyYAML不要）"""
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    if isinstance(value, list):
        # リスト → YAML フロースタイル [a, b, c] - 各要素を個別にエスケープ
        items = ", ".join(_yaml_value(v) for v in value)
        return f"[{items}]"
    # 文字列
    s = str(value)
    # クォートが必要なケース: YAML予約語、特殊文字、改行を含む場合
    if (not s or s in ("true", "false", "null", "yes", "no", "True", "False")
            or ":" in s or "#" in s or "," in s or "[" in s or "]" in s
            or "{" in s or "}" in s or "\n" in s or "'" in s or '"' in s):
        # シングルクォートでエスケープ（内部の ' は '' に）
        escaped = s.replace("'", "''")
        return f"'{escaped}'"
    return s


# ═══════════════════════════════════════════════════════════════════════════════
#  Nextflow 出力パーサー
# ═══════════════════════════════════════════════════════════════════════════════

class NextflowOutputParser:
    """Nextflow の -ansi-log false 出力をパースして進捗を追跡する。

    パース対象行の例:
        [ab/123456] process > FASTQC (sample1) [100%]
        executor > local (5)
        Pipeline completed successfully
    """

    # [hash] process > PROCESS_NAME (tag) [progress%]
    _PROCESS_RE = re.compile(
        r'\[([0-9a-f]{2}/[0-9a-f]+)\]\s+process\s*>\s*(\S+)'
        r'(?:\s*\(([^)]*)\))?'
        r'(?:\s*\[(\d+)%\])?'
    )
    _COMPLETE_RE = re.compile(r'Pipeline completed', re.IGNORECASE)
    _ERROR_RE = re.compile(r'Pipeline completed with errors|ERROR ~', re.IGNORECASE)

    def __init__(self, estimated_processes: int = 20):
        self.estimated_processes = max(estimated_processes, 1)
        self.completed_processes: Dict[str, int] = {}  # process_name -> completed count
        self.active_processes: Dict[str, str] = {}  # hash -> process_name
        self.pipeline_done = False
        self.pipeline_error = False

    def parse_line(self, line: str) -> Dict:
        """1行をパースして情報辞書を返す。

        Returns
        -------
        dict
            keys: process, tag, progress, hash, completed, error
        """
        result = {
            "process": None,
            "tag": None,
            "progress": None,
            "hash": None,
            "completed": False,
            "error": False,
        }

        m = self._PROCESS_RE.search(line)
        if m:
            result["hash"] = m.group(1)
            result["process"] = m.group(2)
            result["tag"] = m.group(3)
            if m.group(4):
                result["progress"] = int(m.group(4))
                if result["progress"] == 100:
                    name = m.group(2)
                    self.completed_processes[name] = self.completed_processes.get(name, 0) + 1
            self.active_processes[m.group(1)] = m.group(2)

        if self._COMPLETE_RE.search(line):
            result["completed"] = True
            self.pipeline_done = True

        if self._ERROR_RE.search(line):
            result["error"] = True
            self.pipeline_error = True

        return result

    def get_overall_progress(self) -> int:
        """全体の進捗を0-100で返す。"""
        if self.pipeline_done:
            return 100

        total_completed = sum(self.completed_processes.values())
        progress = int((total_completed / self.estimated_processes) * 100)
        return min(progress, 99)  # 完了検出まで99が上限


# ═══════════════════════════════════════════════════════════════════════════════
#  ヘルパー関数
# ═══════════════════════════════════════════════════════════════════════════════

def find_nextflow_binary() -> str:
    """Nextflow バイナリのパスを検索して返す。

    検索順序:
    1. PATH 上の nextflow
    2. ~/miniconda3/bin/nextflow
    3. ~/nextflow
    4. /usr/local/bin/nextflow

    Returns
    -------
    str
        見つかったパス。見つからない場合は空文字列。
    """
    # 1. PATH
    path_nf = shutil.which("nextflow")
    if path_nf:
        return path_nf

    # 2-4. 固定パス候補
    home = os.path.expanduser("~")
    candidates = [
        os.path.join(home, "miniconda3", "bin", "nextflow"),
        os.path.join(home, "nextflow"),
        "/usr/local/bin/nextflow",
    ]
    for candidate in candidates:
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate

    return ""


def estimate_total_processes(settings: Dict, mode: str) -> int:
    """有効化されたモジュール数から予想プロセス数を推定する。

    Parameters
    ----------
    settings : dict
        GUI設定辞書
    mode : str
        "trio" or "singleton"

    Returns
    -------
    int
        推定プロセス数
    """
    # ベースプロセス（FASTP, BWA, SORT, MARKDUP, BQSR, QC）
    sample_count = 3 if mode == "trio" else 1
    base = 6 * sample_count  # サンプルごとの基本ステップ

    # バリアントコーラー
    if settings.get("run_deepvariant", True):
        base += sample_count  # DV
        base += 1  # GLnexus (trio) or single
    if settings.get("run_gatk", False):
        base += sample_count  # HC
        base += 1  # CombineGVCFs / GenotypeGVCFs

    # VEP
    base += 1

    # SV解析
    if settings.get("run_manta", False):
        base += 1
    if settings.get("run_delly", False):
        base += 1
    if settings.get("run_smoove", False):
        base += 1
    if settings.get("run_survivor", False):
        base += 1

    # CNV
    if settings.get("run_cnvkit", False):
        base += 1
    if settings.get("run_gatk_gcnv", False):
        base += 1

    # フェージング
    if settings.get("run_whatshap", False):
        base += sample_count

    # 拡張解析
    if settings.get("run_exomiser", False):
        base += 1
    if settings.get("run_expansion_hunter", False):
        base += sample_count
    if settings.get("run_megane", False):
        base += sample_count
    if settings.get("run_mosaic", False):
        base += 1
    if settings.get("run_mtdna", False):
        base += sample_count
    if settings.get("run_annotsv", False):
        base += 1
    if settings.get("run_high_damage", False):
        base += 1
    if settings.get("run_clinvar_extract", False):
        base += 1
    if settings.get("run_acmg_sf", False):
        base += 1
    if settings.get("run_vus_watchlist", False):
        base += 1

    # Pipeline Summary (always runs last)
    base += 1

    # Trio固有
    if mode in ("trio", "vcf_trio"):
        base += 2  # slivar, PED関連

    return max(base, 5)


def estimate_vcf_processes(settings: Dict, mode: str) -> int:
    """VCFモードの予想プロセス数を推定する。

    VCFモードではQC/Alignment/VariantCallingをスキップするため少ない。
    BAMが提供される場合はSV/CNV/Repeat/ME解析分を加算。

    Parameters
    ----------
    settings : dict
        GUI設定辞書
    mode : str
        "vcf_trio" or "vcf_singleton"

    Returns
    -------
    int
        推定プロセス数
    """
    sample_count = 3 if mode == "vcf_trio" else 1

    # VEP + Quality Filter + AF Filter
    base = 3

    # Slivar (trio)
    if mode == "vcf_trio":
        base += 1

    # Exomiser
    if settings.get("run_exomiser", False):
        base += 1

    # Excel generation
    base += 2  # VCF_TO_EXCEL + SLIVAR_TO_EXCEL

    # Clinical outputs
    if settings.get("run_clinvar_extract", False):
        base += 1
    if settings.get("run_acmg_sf", False):
        base += 1
    if settings.get("run_vus_watchlist", False):
        base += 1
    if settings.get("run_high_damage", False):
        base += 1

    # BAM-dependent analyses (only if BAM expected)
    has_bam = settings.get("vcf_has_bam", False)
    if has_bam:
        # SV
        if settings.get("run_manta", False):
            base += 1
        if settings.get("run_delly", False):
            base += 1
        if settings.get("run_smoove", False):
            base += 1
        if settings.get("run_survivor", False):
            base += 1
        # CNV
        if settings.get("run_cnvkit", False):
            base += 1
        if settings.get("run_gatk_gcnv", False):
            base += 1
        # Repeat/ME
        if settings.get("run_expansion_hunter", False):
            base += sample_count
        if settings.get("run_megane", False):
            base += sample_count
        # Mosaic/mtDNA
        if settings.get("run_mosaic", False):
            base += 1
        if settings.get("run_mtdna", False):
            base += sample_count
        # Phasing
        if settings.get("run_whatshap", False):
            base += sample_count

    # Pipeline Summary
    base += 1

    return max(base, 5)
