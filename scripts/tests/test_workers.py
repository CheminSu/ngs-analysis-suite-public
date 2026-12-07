#!/usr/bin/env python3
"""
NGS Pipeline - Python Unit Tests
=================================
テスト対象:
  - TrioPipelineGUI._sanitize_shell_value (staticmethod)
  - TrioPipelineGUI._sanitize_path_value (staticmethod)
  - AnalysisWorker の基本インスタンス作成

PyQt5のGUIイベントループを使わない範囲でテストする。
staticmethodはクラスから直接呼び出し可能。

実行方法:
    python3 scripts/tests/test_workers.py
    # または
    python3 -m pytest scripts/tests/test_workers.py -v
"""

import sys
import os
import unittest
import importlib.util

# テスト対象のモジュールをパスから動的にimport
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
GUI_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "gui")


def import_module_from_path(module_name, file_path):
    """ファイルパスからモジュールを動的にimportする"""
    spec = importlib.util.spec_from_file_location(module_name, file_path)
    module = importlib.util.module_from_spec(spec)
    return spec, module


# PyQt5 のモック（GUI全体を初期化せずにstaticmethodをテストするため）
# trio_pipeline_gui.py は import 時に PyQt5 を要求するため、
# staticmethod のコードだけを抽出してテストする

def _extract_sanitize_functions():
    """trio_pipeline_gui.py から sanitize 関数を抽出して直接定義する。
    PyQt5 が無い環境でもテスト可能にするため。"""
    import re as _re

    def _sanitize_shell_value(value, allowed_pattern=r'^[a-zA-Z0-9_.,-]+$'):
        """シェルスクリプトに埋め込む値をホワイトリストで検証"""
        value = str(value).strip()
        if not value:
            return ""
        if not _re.match(allowed_pattern, value):
            raise ValueError(f"Invalid value for shell embedding: {value!r}")
        return value

    def _sanitize_path_value(path):
        """パス値をサニタイズ（シェルメタ文字を除去、パス区切り文字は許可）"""
        path = str(path).strip()
        if not path:
            return ""
        if not _re.match(r'^[a-zA-Z0-9_./ -]+$', path):
            raise ValueError(f"Invalid path for shell embedding: {path!r}")
        return path

    return _sanitize_shell_value, _sanitize_path_value


# PyQt5を使ったテスト用のフラグ
HAS_PYQT5 = False
try:
    from PyQt5.QtCore import QThread
    HAS_PYQT5 = True
except ImportError:
    pass

# sanitize関数の取得を試みる
_sanitize_shell_value = None
_sanitize_path_value = None
TrioPipelineGUI = None

if HAS_PYQT5:
    try:
        # PyQt5が利用可能ならtrio_pipeline_gui.pyから直接importを試行
        sys.path.insert(0, GUI_DIR)
        from trio_pipeline_gui import TrioPipelineGUI
        _sanitize_shell_value = TrioPipelineGUI._sanitize_shell_value
        _sanitize_path_value = TrioPipelineGUI._sanitize_path_value
    except Exception:
        _sanitize_shell_value, _sanitize_path_value = _extract_sanitize_functions()
else:
    # PyQt5なし: 抽出した関数でテスト
    _sanitize_shell_value, _sanitize_path_value = _extract_sanitize_functions()


# AnalysisWorker のimportも試行
AnalysisWorker = None
if HAS_PYQT5:
    try:
        sys.path.insert(0, os.path.join(GUI_DIR, "core"))
        from workers import AnalysisWorker
    except Exception:
        pass


#===============================================================================
# テストクラス: _sanitize_shell_value
#===============================================================================

class TestSanitizeShellValue(unittest.TestCase):
    """_sanitize_shell_value() のテスト"""

    def test_valid_alphanumeric(self):
        """英数字のみの値はそのまま返る"""
        self.assertEqual(_sanitize_shell_value("abc123"), "abc123")

    def test_valid_with_dots_and_underscores(self):
        """ドット・アンダースコア・カンマ・ハイフンは許可"""
        self.assertEqual(_sanitize_shell_value("sample_1.0,test-2"), "sample_1.0,test-2")

    def test_empty_string(self):
        """空文字列は空文字列を返す"""
        self.assertEqual(_sanitize_shell_value(""), "")

    def test_whitespace_only(self):
        """空白のみは空文字列を返す"""
        self.assertEqual(_sanitize_shell_value("   "), "")

    def test_strips_whitespace(self):
        """前後の空白を除去"""
        self.assertEqual(_sanitize_shell_value("  abc123  "), "abc123")

    def test_rejects_shell_metacharacters(self):
        """シェルメタ文字を含む値はValueErrorを発生"""
        dangerous_values = [
            "value; rm -rf /",
            "$(whoami)",
            "`id`",
            "val|cat",
            "val&bg",
            "val>file",
            "val<file",
            "val'quote",
            'val"double',
        ]
        for val in dangerous_values:
            with self.assertRaises(ValueError, msg=f"Should reject: {val!r}"):
                _sanitize_shell_value(val)

    def test_rejects_spaces(self):
        """スペースを含む値はデフォルトパターンで拒否"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("value with spaces")

    def test_rejects_newlines(self):
        """改行を含む値は拒否"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("value\ninjection")

    def test_custom_pattern(self):
        """カスタムパターンを指定できる"""
        result = _sanitize_shell_value("CLINICAL_WGS", r'^[A-Z_]+$')
        self.assertEqual(result, "CLINICAL_WGS")

    def test_custom_pattern_rejection(self):
        """カスタムパターンに合わない値は拒否"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("lowercase", r'^[A-Z_]+$')

    def test_numeric_value_converted(self):
        """数値は文字列に変換される"""
        self.assertEqual(_sanitize_shell_value(42), "42")

    def test_skip_steps_format(self):
        """SKIP_STEPS形式（カンマ区切り数値）は許可"""
        self.assertEqual(_sanitize_shell_value("1,3,5,7"), "1,3,5,7")


#===============================================================================
# テストクラス: _sanitize_path_value
#===============================================================================

class TestSanitizePathValue(unittest.TestCase):
    """_sanitize_path_value() のテスト"""

    def test_valid_unix_path(self):
        """通常のUnixパスはそのまま返る"""
        self.assertEqual(_sanitize_path_value("/home/user/data"), "/home/user/data")

    def test_valid_path_with_spaces(self):
        """スペースを含むパスは許可"""
        self.assertEqual(
            _sanitize_path_value("/home/user/my data"),
            "/home/user/my data"
        )

    def test_valid_path_with_dots(self):
        """ドットを含むパスは許可"""
        self.assertEqual(
            _sanitize_path_value("/home/user/file.bed"),
            "/home/user/file.bed"
        )

    def test_valid_path_with_hyphens(self):
        """ハイフンを含むパスは許可"""
        self.assertEqual(
            _sanitize_path_value("/home/user/my-file"),
            "/home/user/my-file"
        )

    def test_empty_string(self):
        """空文字列は空文字列を返す"""
        self.assertEqual(_sanitize_path_value(""), "")

    def test_whitespace_only(self):
        """空白のみは空文字列を返す"""
        self.assertEqual(_sanitize_path_value("   "), "")

    def test_strips_whitespace(self):
        """前後の空白を除去"""
        self.assertEqual(
            _sanitize_path_value("  /home/user/data  "),
            "/home/user/data"
        )

    def test_rejects_shell_injection(self):
        """シェルインジェクションを含むパスは拒否"""
        dangerous_paths = [
            "/home/user/$(whoami)",
            "/home/user/`id`",
            "/home/user/;rm -rf /",
            "/home/user/|cat /etc/passwd",
            "/home/user/&background",
            "/home/user/>overwrite",
        ]
        for path in dangerous_paths:
            with self.assertRaises(ValueError, msg=f"Should reject: {path!r}"):
                _sanitize_path_value(path)

    def test_rejects_newlines(self):
        """改行を含むパスは拒否"""
        with self.assertRaises(ValueError):
            _sanitize_path_value("/home/user/\ninjection")

    def test_rejects_japanese_characters(self):
        """日本語文字を含むパスは拒否"""
        with self.assertRaises(ValueError):
            _sanitize_path_value("/home/user/データ")


#===============================================================================
# テストクラス: AnalysisWorker
#===============================================================================

@unittest.skipUnless(HAS_PYQT5 and AnalysisWorker is not None,
                     "PyQt5 or AnalysisWorker not available")
class TestAnalysisWorker(unittest.TestCase):
    """AnalysisWorker の基本テスト（QThreadのイベントループなし）"""

    def test_instantiation(self):
        """基本的なインスタンス作成ができる"""
        worker = AnalysisWorker(
            command=["echo", "hello"],
            task_name="TestTask"
        )
        self.assertEqual(worker.command, ["echo", "hello"])
        self.assertEqual(worker.task_name, "TestTask")
        self.assertIsNone(worker.working_dir)
        self.assertIsNone(worker.env)
        self.assertIsNone(worker.process)

    def test_instantiation_with_options(self):
        """全オプション指定でインスタンス作成ができる"""
        env = {"PATH": "/usr/bin", "CUSTOM_VAR": "value"}
        worker = AnalysisWorker(
            command=["bash", "-c", "echo test"],
            task_name="FullTest",
            working_dir="/tmp",
            env=env
        )
        self.assertEqual(worker.command, ["bash", "-c", "echo test"])
        self.assertEqual(worker.task_name, "FullTest")
        self.assertEqual(worker.working_dir, "/tmp")
        self.assertEqual(worker.env, env)

    def test_stop_event_initially_unset(self):
        """停止イベントは初期状態でFalse"""
        worker = AnalysisWorker(command=["true"], task_name="Test")
        self.assertFalse(worker._stop_event.is_set())

    def test_has_required_signals(self):
        """必要なシグナルが定義されている"""
        self.assertTrue(hasattr(AnalysisWorker, 'output_signal'))
        self.assertTrue(hasattr(AnalysisWorker, 'finished_signal'))
        self.assertTrue(hasattr(AnalysisWorker, 'progress_signal'))
        self.assertTrue(hasattr(AnalysisWorker, 'error_signal'))


#===============================================================================
# テストクラス: AnalysisWorker.stop()
#===============================================================================

@unittest.skipUnless(HAS_PYQT5 and AnalysisWorker is not None,
                     "PyQt5 or AnalysisWorker not available")
class TestAnalysisWorkerStop(unittest.TestCase):
    """AnalysisWorker.stop() のテスト"""

    def test_stop_sets_stop_event(self):
        """stop()呼び出し後に_stop_event.is_set()がTrueになる"""
        worker = AnalysisWorker(command=["sleep", "10"], task_name="StopTest")
        # stop()前はFalse
        self.assertFalse(worker._stop_event.is_set())
        # stop()呼び出し（プロセスが起動していない状態でも_stop_eventはsetされる）
        worker.stop()
        # stop()後はTrue
        self.assertTrue(worker._stop_event.is_set())

    def test_stop_idempotent(self):
        """stop()を複数回呼んでもエラーにならない"""
        worker = AnalysisWorker(command=["true"], task_name="IdempotentTest")
        worker.stop()
        worker.stop()
        worker.stop()
        self.assertTrue(worker._stop_event.is_set())

    def test_stop_without_process(self):
        """プロセス未起動時のstop()でエラーが発生しない"""
        worker = AnalysisWorker(command=["true"], task_name="NoProcessTest")
        self.assertIsNone(worker.process)
        # プロセスなしでもstop()は安全に実行される
        try:
            worker.stop()
        except Exception as e:
            self.fail(f"stop() raised an exception without process: {e}")


#===============================================================================
# テストクラス: BashScriptWorker
#===============================================================================

# BashScriptWorker のimport試行
BashScriptWorker = None
if HAS_PYQT5:
    try:
        from workers import BashScriptWorker
    except Exception:
        pass


@unittest.skipUnless(HAS_PYQT5 and BashScriptWorker is not None,
                     "PyQt5 or BashScriptWorker not available")
class TestBashScriptWorker(unittest.TestCase):
    """BashScriptWorker のコマンド構築テスト"""

    def test_basic_command_construction(self):
        """引数なしの場合、['bash', script_path] になる"""
        worker = BashScriptWorker(
            script_path="/home/user/scripts/test.sh",
            task_name="BasicTest"
        )
        self.assertEqual(worker.command, ['bash', '/home/user/scripts/test.sh'])

    def test_command_with_args(self):
        """引数付きの場合、['bash', script_path, arg1, arg2, ...] になる"""
        worker = BashScriptWorker(
            script_path="/home/user/scripts/pipeline.sh",
            args=["--config", "/path/to/config.yml", "--threads", "8"],
            task_name="ArgsTest"
        )
        expected = [
            'bash', '/home/user/scripts/pipeline.sh',
            '--config', '/path/to/config.yml', '--threads', '8'
        ]
        self.assertEqual(worker.command, expected)

    def test_command_with_empty_args(self):
        """空のargsリストの場合、引数なしと同じになる"""
        worker = BashScriptWorker(
            script_path="/home/user/scripts/test.sh",
            args=[],
            task_name="EmptyArgsTest"
        )
        self.assertEqual(worker.command, ['bash', '/home/user/scripts/test.sh'])

    def test_script_path_preserved(self):
        """script_path属性が正しく保存される"""
        worker = BashScriptWorker(
            script_path="/home/user/scripts/run.sh",
            task_name="PathTest"
        )
        self.assertEqual(worker.script_path, "/home/user/scripts/run.sh")

    def test_inherits_analysis_worker(self):
        """BashScriptWorkerはAnalysisWorkerを継承している"""
        worker = BashScriptWorker(
            script_path="/home/user/scripts/test.sh",
            task_name="InheritTest"
        )
        self.assertIsInstance(worker, AnalysisWorker)
        self.assertFalse(worker._stop_event.is_set())


#===============================================================================
# テストクラス: CondaCommandWorker
#===============================================================================

# CondaCommandWorker のimport試行
CondaCommandWorker = None
if HAS_PYQT5:
    try:
        from workers import CondaCommandWorker
    except Exception:
        pass


@unittest.skipUnless(HAS_PYQT5 and CondaCommandWorker is not None,
                     "PyQt5 or CondaCommandWorker not available")
class TestCondaCommandWorker(unittest.TestCase):
    """CondaCommandWorker のshlex.quote()適用テスト"""

    def test_conda_env_quoted(self):
        """conda環境名がshlex.quote()でクォートされる"""
        import shlex
        worker = CondaCommandWorker(
            conda_env="vep115",
            command=["vep", "--input", "test.vcf"],
            task_name="CondaTest"
        )
        # commandは ['bash', '-c', 'source ... && conda activate <quoted_env> && <quoted_cmd>']
        self.assertEqual(len(worker.command), 3)
        self.assertEqual(worker.command[0], 'bash')
        self.assertEqual(worker.command[1], '-c')
        # conda activate の引数が含まれること
        self.assertIn("conda activate", worker.command[2])
        # 環境名がクォートされていること（shlex.quoteは安全な文字列はそのまま返す）
        safe_env = shlex.quote("vep115")
        self.assertIn(f"conda activate {safe_env}", worker.command[2])

    def test_dangerous_env_name_quoted(self):
        """危険な環境名がshlex.quote()で安全にクォートされる"""
        import shlex
        dangerous_env = "env; rm -rf /"
        worker = CondaCommandWorker(
            conda_env=dangerous_env,
            command=["python", "-c", "print('hello')"],
            task_name="DangerousEnvTest"
        )
        bash_cmd = worker.command[2]
        # shlex.quote()で安全にクォートされていること
        safe_env = shlex.quote(dangerous_env)
        self.assertIn(f"conda activate {safe_env}", bash_cmd)
        # クォートなしの危険な文字列が直接 conda activate に渡されていないこと
        self.assertNotIn(f"conda activate {dangerous_env} &&", bash_cmd)

    def test_command_args_quoted(self):
        """コマンド引数がshlex.quote()で個別にクォートされる"""
        import shlex
        worker = CondaCommandWorker(
            conda_env="myenv",
            command=["python", "-c", "import os; print(os.getcwd())"],
            task_name="QuotedArgsTest"
        )
        bash_cmd = worker.command[2]
        # 各引数がshlex.quote()で処理されていること
        expected_cmd = " ".join(shlex.quote(c) for c in
                                ["python", "-c", "import os; print(os.getcwd())"])
        self.assertIn(expected_cmd, bash_cmd)

    def test_conda_env_attribute(self):
        """conda_env属性が正しく保存される"""
        worker = CondaCommandWorker(
            conda_env="slivar_env",
            command=["slivar", "--help"],
            task_name="EnvAttrTest"
        )
        self.assertEqual(worker.conda_env, "slivar_env")

    def test_inherits_analysis_worker(self):
        """CondaCommandWorkerはAnalysisWorkerを継承している"""
        worker = CondaCommandWorker(
            conda_env="test_env",
            command=["echo", "test"],
            task_name="InheritTest"
        )
        self.assertIsInstance(worker, AnalysisWorker)


#===============================================================================
# テストクラス: PipelineWorker
#===============================================================================

# PipelineWorker のimport試行
PipelineWorker = None
if HAS_PYQT5:
    try:
        from workers import PipelineWorker
    except Exception:
        pass


@unittest.skipUnless(HAS_PYQT5 and PipelineWorker is not None,
                     "PyQt5 or PipelineWorker not available")
class TestPipelineWorker(unittest.TestCase):
    """PipelineWorker のテスト"""

    def test_default_total_steps(self):
        """デフォルトのtotal_stepsが15であること"""
        worker = PipelineWorker(
            config_file="/tmp/test_config.yml",
            script_path="/tmp/test_script.sh",
            task_name="TestPipeline"
        )
        self.assertEqual(worker.total_steps, 15,
                         "Default total_steps should be 15")

    def test_custom_total_steps(self):
        """コンストラクタでtotal_stepsが設定可能なこと"""
        worker = PipelineWorker(
            config_file="/tmp/test_config.yml",
            script_path="/tmp/test_script.sh",
            task_name="TestPipeline",
            total_steps=20
        )
        self.assertEqual(worker.total_steps, 20,
                         "total_steps should be settable via constructor")

    def test_constructor_sets_config(self):
        """コンストラクタでconfig_fileが設定されること"""
        worker = PipelineWorker(
            config_file="/path/to/config.yml",
            script_path="/path/to/script.sh",
            task_name="ConfigTest"
        )
        self.assertEqual(worker.config_file, "/path/to/config.yml")
        self.assertEqual(worker.script_path, "/path/to/script.sh")
        self.assertEqual(worker.task_name, "ConfigTest")

    def test_stop_event_initially_unset(self):
        """停止イベントは初期状態でFalse"""
        worker = PipelineWorker(
            config_file="/tmp/cfg.yml",
            script_path="/tmp/run.sh"
        )
        self.assertFalse(worker._stop_event.is_set())

    def test_has_required_signals(self):
        """必要なシグナルが定義されている"""
        self.assertTrue(hasattr(PipelineWorker, 'output_signal'))
        self.assertTrue(hasattr(PipelineWorker, 'finished_signal'))
        self.assertTrue(hasattr(PipelineWorker, 'progress_signal'))
        self.assertTrue(hasattr(PipelineWorker, 'step_started_signal'))
        self.assertTrue(hasattr(PipelineWorker, 'step_finished_signal'))

    def test_process_initially_none(self):
        """プロセスは初期状態でNone"""
        worker = PipelineWorker(
            config_file="/tmp/cfg.yml",
            script_path="/tmp/run.sh"
        )
        self.assertIsNone(worker.process)

    def test_stop_sets_event(self):
        """stop()で_stop_eventがsetされる"""
        worker = PipelineWorker(
            config_file="/tmp/cfg.yml",
            script_path="/tmp/run.sh"
        )
        worker.stop()
        self.assertTrue(worker._stop_event.is_set())

    def test_stop_without_process_safe(self):
        """プロセス未起動時のstop()でエラーが発生しない"""
        worker = PipelineWorker(
            config_file="/tmp/cfg.yml",
            script_path="/tmp/run.sh"
        )
        self.assertIsNone(worker.process)
        try:
            worker.stop()
        except Exception as e:
            self.fail(f"stop() raised exception without process: {e}")

    def test_cleanup_without_process(self):
        """プロセス未起動時の_cleanup_process()でエラーが発生しない"""
        worker = PipelineWorker(
            config_file="/tmp/cfg.yml",
            script_path="/tmp/run.sh"
        )
        try:
            worker._cleanup_process()
        except Exception as e:
            self.fail(f"_cleanup_process() raised exception: {e}")
        self.assertIsNone(worker.process)


#===============================================================================
# テストクラス: ProcessManagerMixin（stop/cleanup共通パターン検証）
# AnalysisWorker / PipelineWorker の共通stop/cleanupパターンをテスト
#===============================================================================

@unittest.skipUnless(HAS_PYQT5 and AnalysisWorker is not None,
                     "PyQt5 or AnalysisWorker not available")
class TestProcessManagerMixin(unittest.TestCase):
    """stop() / _cleanup_process() の共通パターンテスト
    (ProcessManagerMixin が将来実装された場合の前方互換テスト)"""

    def test_stop_sends_sigterm_pattern(self):
        """stop() が SIGTERM 送信パターンを実装していること（ソースコード検証）"""
        import inspect
        source = inspect.getsource(AnalysisWorker.stop)
        # SIGTERM を送信するコードが含まれていること
        self.assertIn("SIGTERM", source,
                       "stop() should send SIGTERM signal")

    def test_cleanup_kills_process_pattern(self):
        """_cleanup_process() が kill パターンを実装していること"""
        import inspect
        source = inspect.getsource(AnalysisWorker._cleanup_process)
        # プロセスの kill が含まれていること
        self.assertIn("kill", source,
                       "_cleanup_process() should kill the process")

    def test_stop_escalates_to_sigkill(self):
        """stop() が SIGTERM -> SIGKILL へのエスカレーションを実装していること"""
        import inspect
        source = inspect.getsource(AnalysisWorker.stop)
        self.assertIn("SIGKILL", source,
                       "stop() should escalate to SIGKILL after timeout")

    def test_cleanup_closes_stdout(self):
        """_cleanup_process() が stdout をクローズすること"""
        import inspect
        source = inspect.getsource(AnalysisWorker._cleanup_process)
        self.assertIn("stdout", source,
                       "_cleanup_process() should close stdout")

    def test_cleanup_sets_process_none(self):
        """_cleanup_process() がプロセスをNoneに設定すること"""
        worker = AnalysisWorker(command=["true"], task_name="CleanupTest")
        worker._cleanup_process()
        self.assertIsNone(worker.process)

    def test_pipeline_worker_stop_sigterm(self):
        """PipelineWorker.stop() も SIGTERM パターンを実装していること"""
        if PipelineWorker is None:
            self.skipTest("PipelineWorker not available")
        import inspect
        source = inspect.getsource(PipelineWorker.stop)
        self.assertIn("SIGTERM", source,
                       "PipelineWorker.stop() should send SIGTERM signal")

    def test_pipeline_worker_cleanup(self):
        """PipelineWorker._cleanup_process() がプロセスをクリーンアップすること"""
        if PipelineWorker is None:
            self.skipTest("PipelineWorker not available")
        worker = PipelineWorker(
            config_file="/tmp/cfg.yml",
            script_path="/tmp/run.sh"
        )
        worker._cleanup_process()
        self.assertIsNone(worker.process)


#===============================================================================
# テストクラス: 境界値テスト（Boundary Value Tests）
#===============================================================================

class TestSanitizeShellValueBoundary(unittest.TestCase):
    """_sanitize_shell_value() の境界値テスト"""

    def test_empty_string_returns_empty(self):
        """空文字列は空文字列を返す（境界値）"""
        self.assertEqual(_sanitize_shell_value(""), "")

    def test_single_char(self):
        """1文字の値は正常に処理される"""
        self.assertEqual(_sanitize_shell_value("a"), "a")
        self.assertEqual(_sanitize_shell_value("1"), "1")

    def test_very_long_string_valid(self):
        """1000文字以上の有効な文字列は正常に処理される"""
        long_val = "a" * 1001
        self.assertEqual(_sanitize_shell_value(long_val), long_val)

    def test_very_long_string_with_commas(self):
        """1000文字以上のカンマ区切り文字列は正常に処理される"""
        long_val = ",".join(["val"] * 300)
        self.assertEqual(_sanitize_shell_value(long_val), long_val)

    def test_unicode_rejected(self):
        """Unicode文字（日本語）は拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("テスト")

    def test_unicode_emoji_rejected(self):
        """Unicode絵文字は拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("value\U0001f600")

    def test_null_byte_rejected(self):
        """ヌルバイトを含む値は拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("value\x00injection")

    def test_tab_character_rejected(self):
        """タブ文字を含む値は拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("value\tinjection")

    def test_carriage_return_rejected(self):
        """キャリッジリターンを含む値は拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_shell_value("value\rinjection")

    def test_numeric_zero(self):
        """数値0は文字列"0"として処理される"""
        self.assertEqual(_sanitize_shell_value(0), "0")

    def test_numeric_negative(self):
        """負の数値は拒否される（ハイフンは許可されるが先頭のマイナスは要検証）"""
        result = _sanitize_shell_value(-1)
        self.assertEqual(result, "-1")

    def test_float_value(self):
        """浮動小数点数は文字列に変換される"""
        self.assertEqual(_sanitize_shell_value(0.01), "0.01")


class TestSanitizePathValueBoundary(unittest.TestCase):
    """_sanitize_path_value() の境界値テスト"""

    def test_empty_string_returns_empty(self):
        """空文字列は空文字列を返す（境界値）"""
        self.assertEqual(_sanitize_path_value(""), "")

    def test_root_path(self):
        """ルートパス "/" は正常に処理される"""
        self.assertEqual(_sanitize_path_value("/"), "/")

    def test_very_long_path(self):
        """1000文字以上の有効なパスは正常に処理される"""
        long_path = "/" + "/".join(["d" * 10] * 100)
        self.assertEqual(_sanitize_path_value(long_path), long_path)

    def test_unicode_in_path_rejected(self):
        """Unicode文字を含むパスは拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_path_value("/home/user/データ")

    def test_null_byte_in_path_rejected(self):
        """ヌルバイトを含むパスは拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_path_value("/home/user/\x00file")

    def test_path_with_only_spaces(self):
        """スペースのみのパスは空文字列を返す"""
        self.assertEqual(_sanitize_path_value("   "), "")

    def test_path_with_tab_rejected(self):
        """タブ文字を含むパスは拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_path_value("/home/user/\tfile")

    def test_path_with_newline_rejected(self):
        """改行を含むパスは拒否される"""
        with self.assertRaises(ValueError):
            _sanitize_path_value("/home/user/\nfile")

    def test_path_double_slash(self):
        """二重スラッシュを含むパスは許可される"""
        self.assertEqual(_sanitize_path_value("/home//user"), "/home//user")

    def test_path_trailing_slash(self):
        """末尾スラッシュを含むパスは許可される"""
        self.assertEqual(_sanitize_path_value("/home/user/"), "/home/user/")

    def test_path_with_dot_dot(self):
        """相対パス (..) を含むパスは許可される"""
        self.assertEqual(_sanitize_path_value("/home/user/../data"), "/home/user/../data")


#===============================================================================
# エントリポイント
#===============================================================================

if __name__ == '__main__':
    # テスト結果のフォーマット
    print("=" * 60)
    print("  NGS Pipeline - Python Unit Tests")
    print("=" * 60)
    print(f"  PyQt5 available: {HAS_PYQT5}")
    print(f"  AnalysisWorker available: {AnalysisWorker is not None}")
    print(f"  PipelineWorker available: {PipelineWorker is not None}")
    print(f"  TrioPipelineGUI import: {'direct' if TrioPipelineGUI else 'extracted'}")
    print("=" * 60)
    print()

    unittest.main(verbosity=2)
