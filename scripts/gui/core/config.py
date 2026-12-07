#!/usr/bin/env python3
"""
NGS Pipeline Configuration Manager
===================================
全パイプライン/GUIで使用する統合設定管理
"""

import os
import json
from pathlib import Path
from dataclasses import dataclass, field, asdict
from typing import Optional, List, Dict


@dataclass
class PathConfig:
    """パス設定"""
    ngs_base: str = os.path.expanduser("~/NGS")
    scripts_dir: str = os.path.expanduser("~/NGS/scripts")
    tools_dir: str = os.path.expanduser("~/NGS/tools")
    refs_dir: str = os.path.expanduser("~/NGS/refs")
    results_dir: str = os.path.expanduser("~/NGS/results")

    # リファレンスファイル
    ref_genome: str = ""
    known_sites: str = ""
    dbnsfp: str = ""
    dbnsfp_gene: str = ""
    spliceai_snv: str = ""
    spliceai_indel: str = ""
    hgmd_vcf: str = ""
    cadd_snv: str = ""
    cadd_indel: str = ""
    vep_cache: str = os.path.expanduser("~/.vep")
    g2p_data: str = ""

    # Slivar
    slivar_gnomad: str = ""
    slivar_js: str = ""

    # Somalier
    somalier_sites: str = ""

    def __post_init__(self):
        """デフォルトパスを設定"""
        if not self.ref_genome:
            candidates = [
                f"{self.refs_dir}/Homo_sapiens_assembly38.fasta",
                f"{self.ngs_base}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
            ]
            for c in candidates:
                if os.path.exists(c):
                    self.ref_genome = c
                    break

        if not self.somalier_sites:
            self.somalier_sites = f"{self.refs_dir}/somalier/sites.hg38.vcf.gz"


@dataclass
class ResourceConfig:
    """リソース設定"""
    num_gpus: int = 1
    total_cpus: int = field(default_factory=lambda: os.cpu_count() or 8)
    fastqc_threads: int = 0
    fastp_threads: int = 0
    vep_fork: int = 4
    bgzip_threads: int = 0
    bcftools_threads: int = 0
    cnvkit_threads: int = 0

    def __post_init__(self):
        """CPUベースでスレッド数を自動設定"""
        usable = int(self.total_cpus * 0.85)
        usable = max(usable, 4)

        if self.fastqc_threads == 0:
            self.fastqc_threads = usable * 2 // 3
        if self.fastp_threads == 0:
            self.fastp_threads = usable // 2
        if self.bgzip_threads == 0:
            self.bgzip_threads = usable // 2
        if self.bcftools_threads == 0:
            self.bcftools_threads = usable // 3
        if self.cnvkit_threads == 0:
            self.cnvkit_threads = usable // 2


@dataclass
class ContainerConfig:
    """コンテナ設定"""
    runtime: str = "docker"  # docker, singularity, none
    pb_image: str = "nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1"
    glnexus_image: str = "ghcr.io/dnanexus-rnd/glnexus:v1.4.1"
    singularity_dir: str = os.path.expanduser("~/singularity_images")
    docker_mount_base: str = ""

    def __post_init__(self):
        if not self.docker_mount_base:
            home = os.path.expanduser("~")
            self.docker_mount_base = f"-v {home}:{home} -v /media:/media -v /tmp:/tmp"


@dataclass
class CondaConfig:
    """Conda環境設定"""
    env_qc: str = "wes"
    env_vep: str = "vep115"
    env_exomiser: str = "exomiser"
    env_cnvkit: str = "CNVkit_env"
    env_slivar: str = "slivar_env"
    env_manta: str = "manta_env"           # Manta SV解析
    env_delly: str = "wes"                 # Delly SV解析
    env_phasing: str = "phasing_env"       # WhatsHap Phasing
    env_expansion_hunter: str = "ngs_advanced2"  # ExpansionHunter
    env_megane: str = "megane_env"         # MEGAnE


@dataclass
class FilterConfig:
    """フィルタ閾値設定"""
    min_dp: int = 10
    gq_strict: int = 20
    gq_loose: int = 10
    ab_min: float = 0.25
    ab_max: float = 0.75

    af_gnomad_max: float = 0.01
    af_nhomalt_max: int = 1
    af_regeneron_max: float = 0.01

    spliceai_threshold: float = 0.5
    alphamissense_threshold: float = 0.9
    popeve_threshold: float = 0.5


@dataclass
class ToolConfig:
    """ツール設定"""
    exomiser_dir: str = os.path.expanduser("~/tools/exomiser/exomiser-cli-14.0.2")
    exomiser_jar: str = "exomiser-cli-14.0.2.jar"

    # SV解析ツール
    manta_path: str = ""
    delly_path: str = ""
    smoove_path: str = ""
    survivor_path: str = ""

    # ME解析ツール
    megane_path: str = ""

    # CNV解析
    gatk_path: str = ""


@dataclass
class AnalysisConfig:
    """解析オプション設定"""
    analysis_type: str = "WGS"  # WGS, WES
    run_deepvariant: bool = True
    run_gatk: bool = True
    run_cnvkit: bool = True
    run_exomiser: bool = True

    # SV/CNV/ME解析
    run_manta: bool = True
    run_delly: bool = True
    run_smoove: bool = False
    run_survivor: bool = True
    run_gatk_gcnv: bool = True
    run_megane: bool = True
    run_expansion_hunter: bool = True

    # 高速化オプション
    fast_mode: bool = False
    skip_spliceai: bool = False
    skip_dbnsfp: bool = False
    skip_hgmd: bool = False
    skip_gzip_verify: bool = False
    parallel_samples: bool = True


class NGSConfig:
    """NGS パイプライン統合設定クラス"""

    CONFIG_FILE = os.path.expanduser("~/.ngs_pipeline_config.json")

    def __init__(self, config_file: str = None):
        self.config_file = config_file or self.CONFIG_FILE

        self.paths = PathConfig()
        self.resources = ResourceConfig()
        self.container = ContainerConfig()
        self.conda = CondaConfig()
        self.filters = FilterConfig()
        self.tools = ToolConfig()
        self.analysis = AnalysisConfig()

        self.load()

    def load(self) -> bool:
        """設定ファイルから読み込み"""
        if not os.path.exists(self.config_file):
            return False

        try:
            with open(self.config_file, 'r') as f:
                data = json.load(f)

            self._load_section(self.paths, data.get('paths', {}))
            self._load_section(self.resources, data.get('resources', {}))
            self._load_section(self.container, data.get('container', {}))
            self._load_section(self.conda, data.get('conda', {}))
            self._load_section(self.filters, data.get('filters', {}))
            self._load_section(self.tools, data.get('tools', {}))
            self._load_section(self.analysis, data.get('analysis', {}))

            return True
        except Exception as e:
            print(f"Warning: Failed to load config: {e}")
            return False

    def save(self) -> bool:
        """設定ファイルに保存"""
        try:
            os.makedirs(os.path.dirname(self.config_file), exist_ok=True)

            data = {
                'paths': asdict(self.paths),
                'resources': asdict(self.resources),
                'container': asdict(self.container),
                'conda': asdict(self.conda),
                'filters': asdict(self.filters),
                'tools': asdict(self.tools),
                'analysis': asdict(self.analysis),
            }

            with open(self.config_file, 'w') as f:
                json.dump(data, f, indent=2)

            return True
        except Exception as e:
            print(f"Error: Failed to save config: {e}")
            return False

    def _load_section(self, obj, data: dict):
        """セクションを読み込み"""
        for key, value in data.items():
            if hasattr(obj, key):
                setattr(obj, key, value)

    @staticmethod
    def _shell_escape(value) -> str:
        """シェル変数値を安全にエスケープ"""
        s = str(value)
        # シングルクォートで囲み、既存のシングルクォートをエスケープ
        return "'" + s.replace("'", "'\"'\"'") + "'"

    def export_shell_env(self, output_path: str) -> bool:
        """シェルスクリプト用環境変数をエクスポート"""
        try:
            esc = self._shell_escape
            with open(output_path, 'w') as f:
                f.write("#!/bin/bash\n")
                f.write("# NGS Pipeline Environment Configuration\n")
                f.write(f"# Generated from: {self.config_file}\n\n")

                # パス設定
                f.write("# === Path Settings ===\n")
                f.write(f'export NGS_BASE_DIR={esc(self.paths.ngs_base)}\n')
                f.write(f'export SCRIPTS_DIR={esc(self.paths.scripts_dir)}\n')
                f.write(f'export TOOLS_DIR={esc(self.paths.tools_dir)}\n')
                f.write(f'export REFS_DIR={esc(self.paths.refs_dir)}\n')
                f.write(f'export REF={esc(self.paths.ref_genome)}\n')
                f.write(f'export KNOWN_SITES={esc(self.paths.known_sites)}\n')
                f.write(f'export DBNSFP={esc(self.paths.dbnsfp)}\n')
                f.write(f'export DBNSFP_GENE_FILE={esc(self.paths.dbnsfp_gene)}\n')
                f.write(f'export SPLICEAI_SNV={esc(self.paths.spliceai_snv)}\n')
                f.write(f'export SPLICEAI_INDEL={esc(self.paths.spliceai_indel)}\n')
                f.write(f'export HGMD_VCF={esc(self.paths.hgmd_vcf)}\n')
                f.write(f'export VEP_CACHE={esc(self.paths.vep_cache)}\n')
                f.write(f'export SLIVAR_GNOMAD={esc(self.paths.slivar_gnomad)}\n')
                f.write(f'export SLIVAR_JS={esc(self.paths.slivar_js)}\n\n')

                # リソース設定
                f.write("# === Resource Settings ===\n")
                f.write(f'export NUM_GPUS={esc(self.resources.num_gpus)}\n')
                f.write(f'export FASTQC_THREADS={esc(self.resources.fastqc_threads)}\n')
                f.write(f'export FASTP_THREADS={esc(self.resources.fastp_threads)}\n')
                f.write(f'export VEP_FORK={esc(self.resources.vep_fork)}\n')
                f.write(f'export BGZIP_THREADS={esc(self.resources.bgzip_threads)}\n')
                f.write(f'export BCFTOOLS_THREADS={esc(self.resources.bcftools_threads)}\n')
                f.write(f'export CNVKIT_THREADS={esc(self.resources.cnvkit_threads)}\n\n')

                # コンテナ設定
                f.write("# === Container Settings ===\n")
                f.write(f'export CONTAINER_RUNTIME={esc(self.container.runtime)}\n')
                f.write(f'export PB_IMAGE={esc(self.container.pb_image)}\n')
                f.write(f'export GLNEXUS_IMAGE={esc(self.container.glnexus_image)}\n')
                f.write(f'export DOCKER_MOUNT_PATHS_BASE={esc(self.container.docker_mount_base)}\n\n')

                # Conda環境
                f.write("# === Conda Environments ===\n")
                f.write(f'export CONDA_ENV_QC={esc(self.conda.env_qc)}\n')
                f.write(f'export CONDA_ENV_VEP={esc(self.conda.env_vep)}\n')
                f.write(f'export CONDA_ENV_EXOMISER={esc(self.conda.env_exomiser)}\n')
                f.write(f'export CONDA_ENV_CNVKIT={esc(self.conda.env_cnvkit)}\n')
                f.write(f'export CONDA_ENV_SLIVAR={esc(self.conda.env_slivar)}\n')
                f.write(f'export CONDA_ENV_MANTA={esc(self.conda.env_manta)}\n')
                f.write(f'export CONDA_ENV_DELLY={esc(self.conda.env_delly)}\n')
                f.write(f'export CONDA_ENV_PHASING={esc(self.conda.env_phasing)}\n')
                f.write(f'export CONDA_ENV_EXPANSION_HUNTER={esc(self.conda.env_expansion_hunter)}\n')
                f.write(f'export CONDA_ENV_MEGANE={esc(self.conda.env_megane)}\n\n')

                # フィルタ設定
                f.write("# === Filter Settings ===\n")
                f.write(f'export MIN_DP={esc(self.filters.min_dp)}\n')
                f.write(f'export GQ_STRICT={esc(self.filters.gq_strict)}\n')
                f.write(f'export GQ_LOOSE={esc(self.filters.gq_loose)}\n')
                f.write(f'export AB_MIN={esc(self.filters.ab_min)}\n')
                f.write(f'export AB_MAX={esc(self.filters.ab_max)}\n')
                f.write(f'export AF_GNOMAD_MAX={esc(self.filters.af_gnomad_max)}\n')
                f.write(f'export AF_NHOMALT_MAX={esc(self.filters.af_nhomalt_max)}\n')
                f.write(f'export SPLICEAI_THRESHOLD={esc(self.filters.spliceai_threshold)}\n')
                f.write(f'export ALPHAMISSENSE_THRESHOLD={esc(self.filters.alphamissense_threshold)}\n\n')

                # 解析オプション
                f.write("# === Analysis Options ===\n")
                f.write(f'export ANALYSIS_TYPE={esc(self.analysis.analysis_type)}\n')
                f.write(f'export RUN_DEEPVARIANT={esc(str(self.analysis.run_deepvariant).lower())}\n')
                f.write(f'export RUN_GATK={esc(str(self.analysis.run_gatk).lower())}\n')
                f.write(f'export RUN_CNVKIT={esc(str(self.analysis.run_cnvkit).lower())}\n')
                f.write(f'export RUN_MANTA={esc(str(self.analysis.run_manta).lower())}\n')
                f.write(f'export RUN_DELLY={esc(str(self.analysis.run_delly).lower())}\n')
                f.write(f'export RUN_SURVIVOR={esc(str(self.analysis.run_survivor).lower())}\n')
                f.write(f'export RUN_GATK_GCNV={esc(str(self.analysis.run_gatk_gcnv).lower())}\n')
                f.write(f'export RUN_MEGANE={esc(str(self.analysis.run_megane).lower())}\n')
                f.write(f'export RUN_EXPANSION_HUNTER={esc(str(self.analysis.run_expansion_hunter).lower())}\n\n')

                # ツールパス
                f.write("# === Tool Paths ===\n")
                f.write(f'export EXOMISER_DIR={esc(self.tools.exomiser_dir)}\n')
                f.write(f'export EXOMISER_JAR={esc(self.tools.exomiser_jar)}\n')
                if self.tools.manta_path:
                    f.write(f'export MANTA_PATH={esc(self.tools.manta_path)}\n')
                if self.tools.delly_path:
                    f.write(f'export DELLY_PATH={esc(self.tools.delly_path)}\n')
                if self.tools.megane_path:
                    f.write(f'export MEGANE_PATH={esc(self.tools.megane_path)}\n')

                f.write('\necho "NGS environment loaded"\n')

            os.chmod(output_path, 0o755)
            return True
        except Exception as e:
            print(f"Error: Failed to export shell env: {e}")
            return False

    def validate(self) -> List[str]:
        """設定を検証してエラーリストを返す"""
        errors = []
        warnings = []

        # 必須パスの確認
        if self.paths.ref_genome and not os.path.exists(self.paths.ref_genome):
            errors.append(f"Reference genome not found: {self.paths.ref_genome}")

        if self.paths.vep_cache and not os.path.exists(self.paths.vep_cache):
            warnings.append(f"VEP cache not found: {self.paths.vep_cache}")

        # ツールの確認
        if self.container.runtime == 'docker':
            import shutil
            if not shutil.which('docker'):
                errors.append("Docker not found in PATH")

        return errors + [f"Warning: {w}" for w in warnings]


# グローバルインスタンス（スレッドセーフ）
import threading
_config_lock = threading.Lock()
_config_instance: Optional[NGSConfig] = None

def get_config() -> NGSConfig:
    """グローバル設定インスタンスを取得（スレッドセーフ）"""
    global _config_instance
    if _config_instance is None:
        with _config_lock:
            if _config_instance is None:
                _config_instance = NGSConfig()
    return _config_instance
