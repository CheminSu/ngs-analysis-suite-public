#!/usr/bin/env python3
"""
Nextflow ユーティリティ ユニットテスト
========================================
core/nextflow_utils.py の機能テスト
"""

import os
import sys
import tempfile
import shutil
import pytest

# テスト対象モジュールへのパス追加
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gui'))

from core.nextflow_utils import (
    generate_samplesheet_csv,
    generate_params_yaml,
    NextflowOutputParser,
    find_nextflow_binary,
    estimate_total_processes,
    _yaml_value,
    _default_sex,
    BASH_ONLY_KEYS,
    NEXTFLOW_PARAM_KEYS,
)


# ═══════════════════════════════════════════════════════════════════════════════
#  サンプルシート CSV 生成テスト
# ═══════════════════════════════════════════════════════════════════════════════

class TestGenerateSamplesheetCSV:
    """generate_samplesheet_csv のテスト"""

    def test_trio_samplesheet(self, tmp_path):
        """Trioモードのサンプルシート生成"""
        samples = {
            "proband": {"id": "P001", "r1": "/data/P001_R1.fq.gz", "r2": "/data/P001_R2.fq.gz", "sex": "male"},
            "father": {"id": "F001", "r1": "/data/F001_R1.fq.gz", "r2": "/data/F001_R2.fq.gz"},
            "mother": {"id": "M001", "r1": "/data/M001_R1.fq.gz", "r2": "/data/M001_R2.fq.gz"},
        }
        csv_path = generate_samplesheet_csv("trio", samples, str(tmp_path), "FAM001")

        assert os.path.exists(csv_path)
        assert csv_path.endswith(".csv")
        assert "samplesheet_" in os.path.basename(csv_path)

        with open(csv_path) as f:
            lines = f.read().strip().split("\n")

        assert len(lines) == 4  # header + 3 samples
        assert lines[0] == "sample,fastq_1,fastq_2,family_id,role,sex"
        assert "P001" in lines[1]
        assert "proband" in lines[1]
        assert "male" in lines[1]
        assert "F001" in lines[2]
        assert "father" in lines[2]
        assert "male" in lines[2]  # default sex for father
        assert "M001" in lines[3]
        assert "mother" in lines[3]
        assert "female" in lines[3]  # default sex for mother

    def test_singleton_samplesheet(self, tmp_path):
        """Singletonモードのサンプルシート生成"""
        samples = {
            "sample": {"id": "S001", "r1": "/data/S001_R1.fq.gz", "r2": "/data/S001_R2.fq.gz"},
        }
        csv_path = generate_samplesheet_csv("singleton", samples, str(tmp_path))

        with open(csv_path) as f:
            lines = f.read().strip().split("\n")

        assert len(lines) == 2  # header + 1 sample
        assert "S001" in lines[1]
        assert "proband" in lines[1]  # singleton も proband として記録

    def test_singleton_with_proband_key(self, tmp_path):
        """Singletonモードでprobandキーを使用した場合"""
        samples = {
            "proband": {"id": "S002", "r1": "/data/R1.fq.gz", "r2": "/data/R2.fq.gz"},
        }
        csv_path = generate_samplesheet_csv("singleton", samples, str(tmp_path))

        with open(csv_path) as f:
            content = f.read()
        assert "S002" in content

    def test_config_dir_created(self, tmp_path):
        """config ディレクトリが自動作成される"""
        output_dir = str(tmp_path / "new_output")
        samples = {"sample": {"id": "S", "r1": "/r1", "r2": "/r2"}}
        csv_path = generate_samplesheet_csv("singleton", samples, output_dir)

        assert os.path.exists(os.path.join(output_dir, "config"))
        assert os.path.exists(csv_path)

    def test_default_sex(self):
        """_default_sex ヘルパーのテスト"""
        assert _default_sex("father") == "male"
        assert _default_sex("mother") == "female"
        assert _default_sex("proband") == "unknown"
        assert _default_sex("child") == "unknown"


# ═══════════════════════════════════════════════════════════════════════════════
#  params.yaml 生成テスト
# ═══════════════════════════════════════════════════════════════════════════════

class TestGenerateParamsYaml:
    """generate_params_yaml のテスト"""

    def test_basic_generation(self, tmp_path):
        """基本的なYAML生成"""
        settings = {
            "run_deepvariant": True,
            "run_gatk": False,
            "min_dp": 10,
            "vep_annotation_preset": "STANDARD",
        }
        yaml_path = generate_params_yaml(
            settings, "trio", "/data/samplesheet.csv",
            str(tmp_path), ped_file="/data/family.ped"
        )

        assert os.path.exists(yaml_path)
        assert yaml_path.endswith(".yaml")

        with open(yaml_path) as f:
            content = f.read()

        assert "input: /data/samplesheet.csv" in content
        assert "mode: trio" in content
        assert f"outdir: {str(tmp_path)}" in content
        assert "ped: /data/family.ped" in content
        assert "run_deepvariant: true" in content
        assert "run_gatk: false" in content
        assert "min_dp: 10" in content
        assert "vep_annotation_preset: STANDARD" in content

    def test_bash_only_keys_excluded(self, tmp_path):
        """Bash専用キーがYAMLに含まれない"""
        settings = {
            "run_deepvariant": True,
            "excel_vep_full": True,  # Bash-only
            "parse_method": "pysam",  # Bash-only
            "use_parabricks_mutect": True,  # Bash-only
        }
        yaml_path = generate_params_yaml(
            settings, "singleton", "/data/ss.csv", str(tmp_path)
        )

        with open(yaml_path) as f:
            content = f.read()

        assert "run_deepvariant: true" in content
        assert "excel_vep_full" not in content
        assert "parse_method" not in content
        assert "use_parabricks_mutect" not in content

    def test_no_ped_omitted(self, tmp_path):
        """PEDファイルなしの場合は ped キーが含まれない"""
        settings = {"run_deepvariant": True}
        yaml_path = generate_params_yaml(
            settings, "singleton", "/data/ss.csv", str(tmp_path)
        )

        with open(yaml_path) as f:
            content = f.read()

        assert "ped:" not in content

    def test_resource_limits(self, tmp_path):
        """リソース制限パラメータ"""
        settings = {}
        yaml_path = generate_params_yaml(
            settings, "trio", "/data/ss.csv", str(tmp_path),
            max_cpus=32, max_memory=256
        )

        with open(yaml_path) as f:
            content = f.read()

        assert "max_cpus: 32" in content
        assert "max_memory: 256.GB" in content

    def test_list_values(self, tmp_path):
        """リスト値のYAML出力"""
        settings = {
            "exomiser_pathogenicity_sources": ["REVEL", "MVP", "CADD"],
        }
        yaml_path = generate_params_yaml(
            settings, "trio", "/data/ss.csv", str(tmp_path)
        )

        with open(yaml_path) as f:
            content = f.read()

        assert "exomiser_pathogenicity_sources: [REVEL, MVP, CADD]" in content


class TestYamlValue:
    """_yaml_value ヘルパーのテスト"""

    def test_bool(self):
        assert _yaml_value(True) == "true"
        assert _yaml_value(False) == "false"

    def test_int(self):
        assert _yaml_value(42) == "42"

    def test_float(self):
        assert _yaml_value(0.01) == "0.01"

    def test_none(self):
        assert _yaml_value(None) == "null"

    def test_string(self):
        assert _yaml_value("hello") == "hello"

    def test_string_needs_quoting(self):
        # YAML予約語
        assert _yaml_value("true") == "'true'"
        assert _yaml_value("false") == "'false'"
        assert _yaml_value("null") == "'null'"
        # 特殊文字
        assert _yaml_value("key: value") == "'key: value'"

    def test_list(self):
        assert _yaml_value(["a", "b"]) == "[a, b]"
        assert _yaml_value([1, 2, 3]) == "[1, 2, 3]"

    def test_empty_string(self):
        assert _yaml_value("") == "''"


# ═══════════════════════════════════════════════════════════════════════════════
#  Nextflow 出力パーサーテスト
# ═══════════════════════════════════════════════════════════════════════════════

class TestNextflowOutputParser:
    """NextflowOutputParser のテスト"""

    def test_process_line(self):
        """プロセス行のパース"""
        parser = NextflowOutputParser(estimated_processes=10)
        result = parser.parse_line("[ab/123456] process > FASTQC (sample1) [100%]")

        assert result["hash"] == "ab/123456"
        assert result["process"] == "FASTQC"
        assert result["tag"] == "sample1"
        assert result["progress"] == 100

    def test_process_no_tag(self):
        """タグなしプロセス行"""
        parser = NextflowOutputParser()
        result = parser.parse_line("[cd/789abc] process > VEP_ANNOTATE [50%]")

        assert result["process"] == "VEP_ANNOTATE"
        assert result["tag"] is None
        assert result["progress"] == 50

    def test_completion_detection(self):
        """パイプライン完了検出"""
        parser = NextflowOutputParser()
        result = parser.parse_line("Pipeline completed successfully")

        assert result["completed"] is True
        assert parser.pipeline_done is True

    def test_error_detection(self):
        """エラー検出"""
        parser = NextflowOutputParser()
        result = parser.parse_line("Pipeline completed with errors")

        assert result["error"] is True
        assert parser.pipeline_error is True

    def test_overall_progress(self):
        """全体進捗計算"""
        parser = NextflowOutputParser(estimated_processes=4)

        parser.parse_line("[aa/111111] process > STEP1 (s1) [100%]")
        assert parser.get_overall_progress() == 25

        parser.parse_line("[bb/222222] process > STEP2 (s1) [100%]")
        assert parser.get_overall_progress() == 50

    def test_progress_capped_at_99(self):
        """完了検出前は99%が上限"""
        parser = NextflowOutputParser(estimated_processes=1)
        parser.parse_line("[aa/111111] process > STEP1 (s1) [100%]")
        parser.parse_line("[bb/222222] process > STEP2 (s1) [100%]")
        # 推定1プロセスだが2個完了 → 99%上限
        assert parser.get_overall_progress() == 99

    def test_progress_100_on_completion(self):
        """パイプライン完了時は100%"""
        parser = NextflowOutputParser(estimated_processes=10)
        parser.parse_line("Pipeline completed successfully")
        assert parser.get_overall_progress() == 100

    def test_non_process_line(self):
        """プロセスでない行"""
        parser = NextflowOutputParser()
        result = parser.parse_line("executor > local (5)")

        assert result["process"] is None
        assert result["completed"] is False

    def test_error_re(self):
        """ERROR ~ パターン"""
        parser = NextflowOutputParser()
        result = parser.parse_line("ERROR ~ No such file: input.csv")
        assert result["error"] is True


# ═══════════════════════════════════════════════════════════════════════════════
#  ヘルパー関数テスト
# ═══════════════════════════════════════════════════════════════════════════════

class TestFindNextflowBinary:
    """find_nextflow_binary のテスト"""

    def test_returns_string(self):
        """戻り値が文字列"""
        result = find_nextflow_binary()
        assert isinstance(result, str)

    def test_found_binary_exists(self):
        """見つかった場合はファイルが存在"""
        result = find_nextflow_binary()
        if result:
            assert os.path.isfile(result)


class TestEstimateTotalProcesses:
    """estimate_total_processes のテスト"""

    def test_minimal_singleton(self):
        """最小Singleton設定"""
        settings = {
            "run_deepvariant": True,
            "run_gatk": False,
            "run_manta": False,
            "run_delly": False,
            "run_smoove": False,
            "run_survivor": False,
            "run_cnvkit": False,
            "run_whatshap": False,
            "run_exomiser": False,
            "run_expansion_hunter": False,
            "run_megane": False,
            "run_mosaic": False,
            "run_mtdna": False,
            "run_annotsv": False,
            "run_gatk_gcnv": False,
        }
        count = estimate_total_processes(settings, "singleton")
        assert count >= 5  # 最低保証
        assert count <= 15  # 最小設定なので多すぎない

    def test_comprehensive_trio(self):
        """包括Trio設定"""
        settings = {
            "run_deepvariant": True,
            "run_gatk": True,
            "run_manta": True,
            "run_delly": True,
            "run_smoove": True,
            "run_survivor": True,
            "run_cnvkit": True,
            "run_whatshap": True,
            "run_exomiser": True,
            "run_expansion_hunter": True,
            "run_megane": True,
            "run_mosaic": True,
            "run_mtdna": True,
            "run_annotsv": True,
            "run_gatk_gcnv": True,
        }
        count = estimate_total_processes(settings, "trio")
        assert count > 30  # 包括設定は多い

    def test_trio_more_than_singleton(self):
        """同一設定ではTrio > Singleton"""
        settings = {"run_deepvariant": True, "run_whatshap": True}
        trio = estimate_total_processes(settings, "trio")
        singleton = estimate_total_processes(settings, "singleton")
        assert trio > singleton


# ═══════════════════════════════════════════════════════════════════════════════
#  キー定義テスト
# ═══════════════════════════════════════════════════════════════════════════════

class TestKeyDefinitions:
    """BASH_ONLY_KEYS と NEXTFLOW_PARAM_KEYS の整合性"""

    def test_no_overlap(self):
        """Bash専用キーとNextflowキーに重複がない"""
        overlap = BASH_ONLY_KEYS & NEXTFLOW_PARAM_KEYS
        assert len(overlap) == 0, f"重複キー: {overlap}"

    def test_essential_nextflow_keys(self):
        """重要なNextflowパラメータが含まれている"""
        assert "run_deepvariant" in NEXTFLOW_PARAM_KEYS
        assert "run_gatk" in NEXTFLOW_PARAM_KEYS
        assert "min_dp" in NEXTFLOW_PARAM_KEYS
        assert "vep_annotation_preset" in NEXTFLOW_PARAM_KEYS
        assert "run_manta" in NEXTFLOW_PARAM_KEYS

    def test_bash_only_keys(self):
        """Bash専用キーが正しく除外設定されている"""
        assert "excel_vep_full" in BASH_ONLY_KEYS
        assert "use_parabricks_mutect" in BASH_ONLY_KEYS
