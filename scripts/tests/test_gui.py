#!/usr/bin/env python3
"""
NGS Pipeline - GUIテストスイート
================================
PyQt5 GUIコンポーネントのユニットテスト

実行方法:
    python3 scripts/tests/test_gui.py
    # または (ディスプレイなし環境):
    QT_QPA_PLATFORM=offscreen python3 scripts/tests/test_gui.py
"""

import unittest
import sys
import os
import subprocess
import json
import tempfile
from pathlib import Path

# GUIモジュールのパスを追加
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gui'))

# bashライブラリのパス（リポジトリ相対で解決し、環境非依存にする）
# 子プロセスの bash から $LIB_DIR で参照する
os.environ['LIB_DIR'] = str(Path(__file__).resolve().parents[2] / 'scripts' / 'lib')

# QApplicationは一度だけ作成
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

try:
    from PyQt5.QtWidgets import QApplication
    from PyQt5.QtCore import Qt
    app = QApplication.instance() or QApplication(sys.argv)
    HAS_PYQT5 = True
except ImportError:
    HAS_PYQT5 = False


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestCoreConfig(unittest.TestCase):
    """core.configモジュールのテスト"""

    def test_get_config_singleton(self):
        """設定がシングルトンであること"""
        from core.config import get_config
        config1 = get_config()
        config2 = get_config()
        self.assertIs(config1, config2)

    def test_config_has_resources(self):
        """設定にリソース情報が含まれること"""
        from core.config import get_config
        config = get_config()
        self.assertTrue(hasattr(config, 'resources'))
        self.assertGreater(config.resources.total_cpus, 0)

    def test_config_has_paths(self):
        """設定にパス情報が含まれること"""
        from core.config import get_config
        config = get_config()
        self.assertTrue(hasattr(config, 'paths'))
        self.assertTrue(hasattr(config.paths, 'scripts_dir'))


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestBAMFileSelector(unittest.TestCase):
    """BAMFileSelectorウィジェットのテスト"""

    def setUp(self):
        from core.widgets import BAMFileSelector
        self.selector = BAMFileSelector("Test BAM Files")

    def test_initial_empty(self):
        """初期状態でファイルが空であること"""
        self.assertEqual(self.selector.get_files(), [])

    def test_set_files(self):
        """ファイルリスト設定が正しいこと"""
        test_files = ["/path/to/file1.bam", "/path/to/file2.bam"]
        self.selector.set_files(test_files)
        self.assertEqual(self.selector.get_files(), test_files)

    def test_clear_all(self):
        """クリア後にファイルが空であること"""
        self.selector.set_files(["/path/to/file.bam"])
        self.selector.clear_all()
        self.assertEqual(self.selector.get_files(), [])

    def test_duplicate_prevention(self):
        """重複ファイルの防止"""
        self.selector.set_files(["/path/to/file.bam"])
        # _file_exists で重複チェック
        self.assertTrue(self.selector._file_exists("/path/to/file.bam"))
        self.assertFalse(self.selector._file_exists("/path/to/other.bam"))


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestToolCard(unittest.TestCase):
    """ToolCardウィジェットのテスト"""

    def test_create_tool_card(self):
        """ToolCardの作成"""
        from ngs_launcher import ToolCard
        card = ToolCard("Test Tool", "テスト説明", color="#3498db")
        self.assertEqual(card.tool_name, "Test Tool")

    def test_tool_card_size(self):
        """ToolCardのサイズが可変であること"""
        from ngs_launcher import ToolCard
        card = ToolCard("Test", "Desc")
        self.assertGreaterEqual(card.minimumWidth(), 250)
        self.assertLessEqual(card.maximumWidth(), 350)


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestNGSLauncher(unittest.TestCase):
    """NGSLauncherのテスト"""

    def test_tools_defined(self):
        """全ツールが定義されていること"""
        from ngs_launcher import NGSLauncher
        expected_tools = [
            'trio_pipeline', 'clinical_minimal', 'family_analysis', 'cnv_analysis',
            'sv_analysis', 'repeat_me', 'ped_creator', 'result_summary', 'settings'
        ]
        for tool in expected_tools:
            self.assertIn(tool, NGSLauncher.TOOLS)

    def test_tool_info_structure(self):
        """ツール情報の構造が正しいこと"""
        from ngs_launcher import NGSLauncher
        for tool_id, info in NGSLauncher.TOOLS.items():
            self.assertIn('name', info, f"{tool_id}: 'name'がありません")
            self.assertIn('description', info, f"{tool_id}: 'description'がありません")
            if 'script' in info:
                # 別プロセスで起動するツールは module/class の代わりに script を持つ
                self.assertTrue(info['script'].endswith('.py'), f"{tool_id}: script が .py でない")
                continue
            self.assertIn('module', info, f"{tool_id}: 'module'がありません")
            self.assertIn('class', info, f"{tool_id}: 'class'がありません")


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestBoundaryValues(unittest.TestCase):
    """境界値テスト"""

    def test_empty_sample_id(self):
        """空のサンプルIDのサニタイズ"""
        # pipeline_common.shのsanitize_sample_idに相当するPythonテスト
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && sanitize_sample_id ""'],
            capture_output=True, text=True, timeout=5
        )
        # 空文字列は空文字列として返される
        self.assertEqual(result.stdout.strip(), "")

    def test_unicode_sample_id(self):
        """日本語サンプルIDのサニタイズ"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && sanitize_sample_id "患者０１"'],
            capture_output=True, text=True, timeout=5
        )
        sanitized = result.stdout.strip()
        # 日本語文字は除去、全角数字は半角に変換される
        self.assertRegex(sanitized, r'^[a-zA-Z0-9_.-]*$')

    def test_special_chars_sample_id(self):
        """特殊文字を含むサンプルIDのサニタイズ"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && sanitize_sample_id "test;rm -rf /"'],
            capture_output=True, text=True, timeout=5
        )
        sanitized = result.stdout.strip()
        self.assertNotIn(';', sanitized)
        self.assertNotIn(' ', sanitized)

    def test_format_time_zero(self):
        """0秒のフォーマット"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && format_time 0'],
            capture_output=True, text=True, timeout=5
        )
        self.assertEqual(result.stdout.strip(), "00:00:00")

    def test_format_time_large(self):
        """大きな秒数のフォーマット"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && format_time 86400'],
            capture_output=True, text=True, timeout=5
        )
        self.assertEqual(result.stdout.strip(), "24:00:00")

    def test_should_skip_boundary(self):
        """should_skipの境界値テスト"""
        import subprocess
        # RESUME_FROM=5のとき、ステップ5はスキップされない
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && RESUME_FROM=5 && should_skip 5 && echo SKIP || echo RUN'],
            capture_output=True, text=True, timeout=5
        )
        self.assertEqual(result.stdout.strip(), "RUN")

        # ステップ4はスキップされる
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && RESUME_FROM=5 && should_skip 4 && echo SKIP || echo RUN'],
            capture_output=True, text=True, timeout=5
        )
        self.assertEqual(result.stdout.strip(), "SKIP")


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestToolCardKeyboardNav(unittest.TestCase):
    """ToolCardキーボードナビゲーションのテスト"""

    def test_focus_policy(self):
        """ToolCardがキーボードフォーカスを受け取れること"""
        from ngs_launcher import ToolCard
        card = ToolCard("Test", "Desc")
        self.assertEqual(card.focusPolicy(), Qt.StrongFocus)

    def test_accessible_name(self):
        """ToolCardにアクセシブル名が設定されていること"""
        from ngs_launcher import ToolCard
        card = ToolCard("My Tool", "Description")
        self.assertEqual(card.accessibleName(), "My Tool")

    def test_has_tooltip(self):
        """ToolCardにツールチップが設定されていること"""
        from ngs_launcher import ToolCard
        card = ToolCard("Test Tool", "Tool Description")
        tooltip = card.toolTip()
        self.assertIn("Test Tool", tooltip)
        self.assertIn("Tool Description", tooltip)

    def test_style_sheet_method(self):
        """_style_sheetメソッドが正しいCSSを返すこと"""
        from ngs_launcher import ToolCard
        card = ToolCard("Test", "Desc", color="#3498db")
        normal_css = card._style_sheet(focused=False)
        focused_css = card._style_sheet(focused=True)
        self.assertIn("2px", normal_css)
        self.assertIn("3px", focused_css)
        self.assertIn("#eaf2f8", focused_css)


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestNGSLauncherWindow(unittest.TestCase):
    """NGSLauncherウィンドウのテスト"""

    def setUp(self):
        from ngs_launcher import NGSLauncher
        self.launcher = NGSLauncher()

    def test_window_title(self):
        """ウィンドウタイトルが設定されていること"""
        self.assertIn("NGS", self.launcher.windowTitle())

    def test_minimum_size(self):
        """最小サイズが適切であること"""
        self.assertGreaterEqual(self.launcher.minimumWidth(), 1000)
        self.assertGreaterEqual(self.launcher.minimumHeight(), 700)

    def test_result_summary_tool_defined(self):
        """result_summaryツールが定義されていること"""
        from ngs_launcher import NGSLauncher
        self.assertIn('result_summary', NGSLauncher.TOOLS)

    def test_has_launch_tool_method(self):
        """launch_toolメソッドが存在すること"""
        self.assertTrue(hasattr(self.launcher, 'launch_tool'))
        self.assertTrue(callable(self.launcher.launch_tool))

    def tearDown(self):
        self.launcher.close()


class TestAuditLogFormat(unittest.TestCase):
    """監査ログフォーマットのテスト"""

    def test_audit_log_init_creates_file(self):
        """init_audit_logが正しいヘッダーでファイルを作成すること"""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'init_audit_log "{tmpdir}" && cat "$AUDIT_LOG_FILE"'],
                capture_output=True, text=True, timeout=5
            )
            output = result.stdout
            self.assertIn("TIMESTAMP", output)
            self.assertIn("EVENT", output)
            self.assertIn("ELAPSED_SEC", output)
            self.assertIn("ERROR_CODE", output)
            self.assertIn("PIPELINE_START", output)

    def test_audit_log_permission(self):
        """init_audit_logで作成されたファイルが600パーミッションであること"""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'init_audit_log "{tmpdir}" && stat -c "%a" "$AUDIT_LOG_FILE"'],
                capture_output=True, text=True, timeout=5
            )
            self.assertEqual(result.stdout.strip(), "600")

    def test_finalize_audit_log_readonly(self):
        """finalize_audit_logでファイルが444パーミッションになること"""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'init_audit_log "{tmpdir}" && '
                 f'finalize_audit_log 0 && stat -c "%a" "$AUDIT_LOG_FILE"'],
                capture_output=True, text=True, timeout=5
            )
            # stat出力の最後の行が444（log_info出力がstderrに混入する場合あり）
            lines = result.stdout.strip().split('\n')
            self.assertIn("444", lines[-1])

    def test_audit_step_timing(self):
        """audit_step_start/endでタイミングが記録されること"""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'init_audit_log "{tmpdir}" && '
                 f'audit_step_start "QC" "1" && '
                 f'sleep 1 && '
                 f'audit_step_end "QC" "1" "OK" && '
                 f'cat "$AUDIT_LOG_FILE"'],
                capture_output=True, text=True, timeout=10
            )
            output = result.stdout
            self.assertIn("STEP_START", output)
            self.assertIn("STEP_END", output)


class TestGIABBenchmarkHelpers(unittest.TestCase):
    """GIABベンチマークヘルパー関数のテスト"""

    def test_calc_ratio_normal(self):
        """_calc_ratioが正しい比率を返すこと"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && _calc_ratio 90 100'],
            capture_output=True, text=True, timeout=5
        )
        self.assertAlmostEqual(float(result.stdout.strip()), 0.9, places=2)

    def test_calc_ratio_zero_denom(self):
        """_calc_ratioがゼロ除算でN/Aを返すこと"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && _calc_ratio 0 0'],
            capture_output=True, text=True, timeout=5
        )
        self.assertEqual(result.stdout.strip(), "N/A")

    def test_calc_f1_normal(self):
        """_calc_f1が正しいF1スコアを返すこと"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && _calc_f1 0.9 0.8'],
            capture_output=True, text=True, timeout=5
        )
        f1 = float(result.stdout.strip())
        # F1 = 2 * 0.9 * 0.8 / (0.9 + 0.8) = 1.44 / 1.7 ≈ 0.8471
        self.assertAlmostEqual(f1, 0.8471, places=2)

    def test_calc_f1_na_input(self):
        """_calc_f1がN/A入力でN/Aを返すこと"""
        import subprocess
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && _calc_f1 "N/A" 0.5'],
            capture_output=True, text=True, timeout=5
        )
        self.assertEqual(result.stdout.strip(), "N/A")


class TestManifestGeneration(unittest.TestCase):
    """マニフェスト生成のテスト"""

    def test_manifest_version(self):
        """マニフェストのバージョンがv6.1であること"""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'generate_run_manifest "{tmpdir}" && '
                 f'cat "{tmpdir}/summary/run_manifest.json"'],
                capture_output=True, text=True, timeout=10
            )
            self.assertIn('"v6.1"', result.stdout)

    def test_manifest_json_valid(self):
        """マニフェストが有効なJSON構造であること"""
        import subprocess
        import tempfile
        import json
        with tempfile.TemporaryDirectory() as tmpdir:
            # まずマニフェスト生成（出力は捨てる）
            subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'generate_run_manifest "{tmpdir}" >/dev/null 2>&1'],
                capture_output=True, text=True, timeout=10
            )
            manifest_path = f"{tmpdir}/summary/run_manifest.json"
            self.assertTrue(os.path.exists(manifest_path), "Manifest file not created")
            with open(manifest_path) as f:
                data = json.load(f)
            self.assertEqual(data.get('pipeline_version'), 'v6.1')
            self.assertIn('tool_versions', data)
            self.assertIn('databases', data)


class TestACMGSFGeneList(unittest.TestCase):
    """ACMG SF v3.2遺伝子リストの完全性テスト"""

    def setUp(self):
        """pipeline_common.shからACMG_SF_GENESを読み込む"""
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && echo "$ACMG_SF_GENES"'],
            capture_output=True, text=True, timeout=10
        )
        self.gene_list = [g.strip() for g in result.stdout.strip().split(',') if g.strip()]

    def test_acmg_sf_gene_count(self):
        """ACMG SF遺伝子数が70以上であること（v3.2基準の主要遺伝子）"""
        self.assertGreaterEqual(len(self.gene_list), 70,
                                f"ACMG SF遺伝子数が不足: {len(self.gene_list)}")

    def test_acmg_sf_no_duplicates(self):
        """ACMG SF遺伝子リストに重複がないこと"""
        self.assertEqual(len(self.gene_list), len(set(self.gene_list)),
                         f"重複遺伝子: {[g for g in self.gene_list if self.gene_list.count(g) > 1]}")

    def test_acmg_sf_key_genes_present(self):
        """主要ACMG SF遺伝子が含まれること"""
        key_genes = ['BRCA1', 'BRCA2', 'TP53', 'MLH1', 'MSH2', 'LDLR',
                     'SCN5A', 'MYBPC3', 'MYH7', 'FBN1', 'RB1', 'APC',
                     'RYR1', 'GLA', 'HFE', 'ATP7B', 'PALB2', 'TTR']
        for gene in key_genes:
            self.assertIn(gene, self.gene_list, f"主要遺伝子 {gene} が不足")

    def test_acmg_meta_has_japanese_recommendation(self):
        """ACMG_METAに日本語推奨が含まれること"""
        with tempfile.TemporaryDirectory() as tmpdir:
            report_file = os.path.join(tmpdir, "test_report.tsv")
            # VCFなしでヘッダーのみ生成をテスト
            result = subprocess.run(
                ['bash', '-c',
                 f'source $LIB_DIR/pipeline_common.sh && '
                 f'ACMG_SF_OPT_OUT=false _generate_acmg_sf_report /dev/null "{report_file}" 2>/dev/null && '
                 f'grep "^GENE" "{report_file}" || head -4 "{report_file}" | tail -1'],
                capture_output=True, text=True, timeout=15
            )
            header = result.stdout.strip()
            self.assertIn("RECOMMENDATION_JP", header,
                          f"ACMG SFレポートヘッダーに日本語推奨列がない: {header}")


class TestShouldSkipSubstep(unittest.TestCase):
    """should_skipのサブステップ境界値テスト (RESUME_FROM / SKIP_STEPS)"""

    def _should_skip_resume(self, step, resume_from):
        """RESUME_FROMベースのスキップ判定テスト"""
        result = subprocess.run(
            ['bash', '-c',
             f'source $LIB_DIR/pipeline_common.sh && '
             f'RESUME_FROM="{resume_from}" SKIP_STEPS="" '
             f'should_skip "{step}" && echo "SKIP" || echo "RUN"'],
            capture_output=True, text=True, timeout=5
        )
        return result.stdout.strip()

    def _should_skip_list(self, step, skip_steps):
        """SKIP_STEPSリストベースのスキップ判定テスト"""
        result = subprocess.run(
            ['bash', '-c',
             f'source $LIB_DIR/pipeline_common.sh && '
             f'RESUME_FROM="" SKIP_STEPS="{skip_steps}" '
             f'should_skip "{step}" && echo "SKIP" || echo "RUN"'],
            capture_output=True, text=True, timeout=5
        )
        return result.stdout.strip()

    def test_resume_from_skips_earlier_steps(self):
        """RESUME_FROMより前のステップがSKIPになること"""
        self.assertEqual(self._should_skip_resume("3", "5"), "SKIP")

    def test_resume_from_runs_later_steps(self):
        """RESUME_FROMと同じかそれ以降のステップがRUNになること"""
        self.assertEqual(self._should_skip_resume("5", "5"), "RUN")
        self.assertEqual(self._should_skip_resume("7", "5"), "RUN")

    def test_skip_steps_list_exact_match(self):
        """SKIP_STEPSリストに含まれるステップがSKIPになること"""
        self.assertEqual(self._should_skip_list("3", "3,5,7"), "SKIP")
        self.assertEqual(self._should_skip_list("5", "3,5,7"), "SKIP")

    def test_skip_steps_list_not_in_list(self):
        """SKIP_STEPSリストに含まれないステップがRUNになること"""
        self.assertEqual(self._should_skip_list("4", "3,5,7"), "RUN")
        self.assertEqual(self._should_skip_list("6", "3,5,7"), "RUN")


class TestCalcRatioEdgeCases(unittest.TestCase):
    """_calc_ratio / _calc_f1のエッジケーステスト"""

    def _calc_ratio(self, num, denom):
        result = subprocess.run(
            ['bash', '-c',
             f'source $LIB_DIR/pipeline_common.sh && '
             f'_calc_ratio "{num}" "{denom}"'],
            capture_output=True, text=True, timeout=5
        )
        return result.stdout.strip()

    def test_calc_ratio_large_numbers(self):
        """大きな数値の比率計算"""
        result = self._calc_ratio("999999", "1000000")
        self.assertTrue(result.startswith(".9999") or result.startswith("0.9999"),
                        f"大きな数の比率が不正: {result}")

    def test_calc_ratio_equal_values(self):
        """同一値の比率が1.0になること"""
        result = self._calc_ratio("100", "100")
        self.assertTrue(result.startswith("1.0") or result == "1",
                        f"等値の比率が1でない: {result}")

    def test_calc_f1_perfect_scores(self):
        """完全一致のF1が1.0であること"""
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && '
             '_calc_f1 "1.0000" "1.0000"'],
            capture_output=True, text=True, timeout=5
        )
        self.assertTrue(result.stdout.strip().startswith("1"),
                        f"完全一致のF1が1でない: {result.stdout.strip()}")


class TestJapaneseFreqFilter(unittest.TestCase):
    """日本人集団頻度フィルタリングのテスト"""

    def test_filter_function_exists(self):
        """filter_japanese_frequencies関数が存在すること"""
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/vep_utils.sh && '
             'type filter_japanese_frequencies 2>&1'],
            capture_output=True, text=True, timeout=5
        )
        self.assertTrue("function" in result.stdout or "関数" in result.stdout,
                        f"filter_japanese_frequencies関数が見つからない: {result.stdout[:100]}")

    def test_detect_af_field_exists(self):
        """_detect_af_field関数が存在すること"""
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/vep_utils.sh && '
             'type _detect_af_field 2>&1'],
            capture_output=True, text=True, timeout=5
        )
        self.assertTrue("function" in result.stdout or "関数" in result.stdout,
                        f"_detect_af_field関数が見つからない: {result.stdout[:100]}")

    def test_csq_field_index_function_exists(self):
        """_get_csq_field_index関数が存在すること"""
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/vep_utils.sh && '
             'type _get_csq_field_index 2>&1'],
            capture_output=True, text=True, timeout=5
        )
        self.assertTrue("function" in result.stdout or "関数" in result.stdout,
                        f"_get_csq_field_index関数が見つからない: {result.stdout[:100]}")


class TestCallerConcordance(unittest.TestCase):
    """Caller concordance統計のテスト"""

    def test_concordance_function_exists(self):
        """calc_caller_concordance関数が存在すること"""
        result = subprocess.run(
            ['bash', '-c',
             'source $LIB_DIR/pipeline_common.sh && '
             'type calc_caller_concordance 2>&1'],
            capture_output=True, text=True, timeout=5
        )
        self.assertTrue("function" in result.stdout or "関数" in result.stdout,
                        f"calc_caller_concordance関数が見つからない: {result.stdout[:100]}")


class TestClinicalMinimalPreset(unittest.TestCase):
    """臨床ミニマムプリセットの検証"""

    def setUp(self):
        """テスト準備"""
        sys.path.insert(0, str(Path(__file__).parent.parent / "gui"))

    def test_clinical_minimal_preset_exists(self):
        """clinical_minimalプリセットがPRESETSに存在する"""
        from pipeline_settings_gui import PRESETS
        self.assertIn("clinical_minimal", PRESETS)

    def test_clinical_minimal_has_required_fields(self):
        """プリセットに必須フィールドがある"""
        from pipeline_settings_gui import PRESETS
        preset = PRESETS["clinical_minimal"]
        self.assertIn("name", preset)
        self.assertIn("description", preset)
        self.assertIn("icon", preset)
        self.assertIn("color", preset)
        self.assertIn("settings", preset)

    def test_clinical_minimal_disables_sv(self):
        """SV解析がすべて無効"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertFalse(s.get("run_sv_analysis", True))
        self.assertFalse(s.get("run_manta", True))
        self.assertFalse(s.get("run_delly", True))
        self.assertFalse(s.get("run_smoove", True))
        self.assertFalse(s.get("run_survivor", True))

    def test_clinical_minimal_disables_cnv(self):
        """CNV解析が無効"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertFalse(s.get("run_cnvkit", True))
        self.assertFalse(s.get("run_gatk_gcnv", True))
        self.assertFalse(s.get("run_exomiser", True))

    def test_clinical_minimal_disables_extras(self):
        """追加解析が無効"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertFalse(s.get("run_megane", True))
        self.assertFalse(s.get("run_expansion_hunter", True))
        self.assertFalse(s.get("run_whatshap", True))
        self.assertFalse(s.get("run_promoterai", True))
        self.assertFalse(s.get("run_mosaic", True))
        self.assertFalse(s.get("run_mtdna", True))

    def test_clinical_minimal_keeps_clinvar(self):
        """ClinVar P/LPフィルタは有効"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertTrue(s.get("filter_clinvar_plp", False))
        self.assertTrue(s.get("excel_clinvar_plp", False))

    def test_clinical_minimal_keeps_slivar(self):
        """Slivar遺伝形式解析は有効"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertTrue(s.get("excel_slivar", False))

    def test_clinical_minimal_deepvariant_only(self):
        """DeepVariantのみ有効、GATKは無効"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertTrue(s.get("run_deepvariant", False))
        self.assertFalse(s.get("run_gatk", True))

    def test_clinical_minimal_vep_minimal(self):
        """VEPプリセットがMINIMAL"""
        from pipeline_settings_gui import PRESETS
        s = PRESETS["clinical_minimal"]["settings"]
        self.assertEqual(s.get("vep_annotation_preset"), "MINIMAL")

    def test_preset_count(self):
        """プリセット数が5つ（minimal, standard, comprehensive, clinical_minimal, custom）"""
        from pipeline_settings_gui import PRESETS
        self.assertEqual(len(PRESETS), 5)


class TestClinicalMinimalPresetChange(unittest.TestCase):
    """臨床ミニマルプリセット変更連動テスト"""

    @unittest.skipUnless(HAS_PYQT5, "PyQt5 required")
    def test_presets_contain_expected_keys(self):
        """PRESETSに全必須プリセットキーが存在することを確認"""
        try:
            sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gui'))
            from pipeline_settings_gui import PRESETS
            expected_keys = {"minimal", "standard", "comprehensive", "clinical_minimal", "custom"}
            self.assertEqual(set(PRESETS.keys()), expected_keys)
            for key in expected_keys:
                self.assertIn("name", PRESETS[key])
                self.assertIn("description", PRESETS[key])
                self.assertIn("settings", PRESETS[key])
        except ImportError:
            self.skipTest("pipeline_settings_gui not importable")

    @unittest.skipUnless(HAS_PYQT5, "PyQt5 required")
    def test_clinical_minimal_preset_keys_complete(self):
        """臨床ミニマルプリセットが全必須キーを含むことを確認"""
        try:
            sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gui'))
            from pipeline_settings_gui import PRESETS
            cm = PRESETS["clinical_minimal"]["settings"]
            # SV/CNV/extras が無効 (実際のプリセットキー名に対応)
            self.assertFalse(cm.get("run_sv_analysis", True))
            self.assertFalse(cm.get("run_cnvkit", True))
            self.assertFalse(cm.get("run_expansion_hunter", True))
            self.assertFalse(cm.get("run_megane", True))
            self.assertFalse(cm.get("run_exomiser", True))
            # skip_multiqc は臨床ミニマルではTrue（MultiQC不要）
            self.assertTrue(cm.get("skip_multiqc", False))
            # Slivar Excel出力は有効
            self.assertTrue(cm.get("excel_slivar", False))
            # VEP MINIMAL
            self.assertEqual(cm.get("vep_annotation_preset"), "MINIMAL")
        except ImportError:
            self.skipTest("pipeline_settings_gui not importable")

    @unittest.skipUnless(HAS_PYQT5, "PyQt5 required")
    def test_preset_card_accessibility(self):
        """PresetCardにアクセシビリティ属性があることを確認"""
        try:
            sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gui'))
            from pipeline_settings_gui import PresetCard
            from PyQt5.QtCore import Qt
            preset_data = {"name": "Test", "description": "Description", "color": "#000000", "icon": "T"}
            card = PresetCard("test_key", preset_data)
            self.assertEqual(card.focusPolicy(), Qt.StrongFocus)
            self.assertEqual(card.accessibleName(), "Test")
            card.deleteLater()
        except ImportError:
            self.skipTest("PresetCard not importable")


class TestClinicalMinimalConfigFlag(unittest.TestCase):
    """pipeline_config.shのCLINICAL_MINIMALフラグ検証"""

    def test_clinical_minimal_flag_in_config(self):
        """CLINICAL_MINIMALフラグがpipeline_config.shに存在"""
        config_path = Path(__file__).parent.parent / "lib" / "pipeline_config.sh"
        content = config_path.read_text()
        self.assertIn("CLINICAL_MINIMAL", content)

    def test_clinical_minimal_disables_tools(self):
        """CLINICAL_MINIMAL=true時にSV/CNV/MEGAnE等が無効になるロジックが存在"""
        config_path = Path(__file__).parent.parent / "lib" / "pipeline_config.sh"
        content = config_path.read_text()
        self.assertIn('if [[ "$CLINICAL_MINIMAL" == "true" ]]', content)
        self.assertIn("RUN_SV_ANALYSIS=false", content)
        self.assertIn("RUN_CNVKIT=false", content)
        self.assertIn("RUN_EXOMISER=false", content)
        self.assertIn("RUN_MEGANE=false", content)

    def test_clinical_minimal_gui_flag(self):
        """GUI連動フラグGUI_CLINICAL_MINIMALが存在"""
        config_path = Path(__file__).parent.parent / "lib" / "pipeline_config.sh"
        content = config_path.read_text()
        self.assertIn("GUI_CLINICAL_MINIMAL", content)


class TestLauncherClinicalMinimal(unittest.TestCase):
    """ランチャーの臨床ミニマルToolCard検証"""

    def test_clinical_minimal_in_launcher_tools(self):
        """clinical_minimalがNGSLauncher.TOOLSに存在"""
        sys.path.insert(0, str(Path(__file__).parent.parent / "gui"))
        from ngs_launcher import NGSLauncher
        self.assertIn("clinical_minimal", NGSLauncher.TOOLS)

    def test_clinical_minimal_has_preset_key(self):
        """clinical_minimalにpresetキーが設定されている"""
        sys.path.insert(0, str(Path(__file__).parent.parent / "gui"))
        from ngs_launcher import NGSLauncher
        tool = NGSLauncher.TOOLS["clinical_minimal"]
        self.assertEqual(tool.get("preset"), "clinical_minimal")


@unittest.skipUnless(HAS_PYQT5, "PyQt5が利用できません")
class TestClinicalDisclaimer(unittest.TestCase):
    """臨床免責事項ダイアログのテスト"""

    def test_show_clinical_disclaimer_importable(self):
        """show_clinical_disclaimerがインポートできる"""
        from core.widgets import show_clinical_disclaimer
        self.assertTrue(callable(show_clinical_disclaimer))

    def test_disclaimer_doc_exists(self):
        """CLINICAL_DISCLAIMER.mdが存在"""
        doc_path = Path(__file__).parent.parent.parent / "docs" / "CLINICAL_DISCLAIMER.md"
        self.assertTrue(doc_path.exists(), f"Missing: {doc_path}")

    def test_disclaimer_doc_bilingual(self):
        """免責事項ドキュメントが日英両対応"""
        doc_path = Path(__file__).parent.parent.parent / "docs" / "CLINICAL_DISCLAIMER.md"
        content = doc_path.read_text(encoding="utf-8")
        self.assertIn("Research Use Only", content)
        self.assertIn("研究目的専用", content)
        self.assertIn("PMDA", content)

    def test_disclaimer_in_core_exports(self):
        """core.__init__からエクスポートされている"""
        import core
        self.assertIn("show_clinical_disclaimer", core.__all__)


if __name__ == '__main__':
    unittest.main(verbosity=2)
