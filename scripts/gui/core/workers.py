#!/usr/bin/env python3
"""
NGS GUI ワーカースレッド
=========================
バックグラウンド処理用のワーカースレッド
"""

import os
import signal
import subprocess
import threading
from typing import List, Dict, Optional, Callable
from PyQt5.QtCore import QThread, pyqtSignal


class ProcessManagerMixin:
    """プロセス管理の共通ロジックを提供するミックスイン

    利用するクラスは以下の属性を持つ必要がある:
      - _process_lock: threading.Lock
      - _stop_event: threading.Event
      - process (または current_process): Optional[subprocess.Popen]

    _get_process() / _set_process(val) でプロセス参照を抽象化する。
    """

    def _get_process(self) -> Optional[subprocess.Popen]:
        """現在のプロセス参照を返す"""
        if hasattr(self, 'current_process'):
            return self.current_process
        return getattr(self, 'process', None)

    def _set_process(self, value):
        """プロセス参照を設定する"""
        if hasattr(self, 'current_process'):
            self.current_process = value
        else:
            self.process = value

    def _cleanup_process(self):
        """プロセスリソースを確実にクリーンアップ"""
        with self._process_lock:
            proc = self._get_process()
            if proc:
                try:
                    if proc.stdout:
                        proc.stdout.close()
                    if proc.poll() is None:
                        proc.kill()
                        proc.wait(timeout=3)
                except (OSError, subprocess.TimeoutExpired):
                    pass
                self._set_process(None)

    def stop(self):
        """実行を停止（プロセスグループ全体にシグナル送信）"""
        self._stop_event.set()
        proc = None
        with self._process_lock:
            p = self._get_process()
            if p and p.poll() is None:
                proc = p
                try:
                    # プロセスグループ全体にTERMシグナル送信（子プロセスも含む）
                    pgid = os.getpgid(proc.pid)
                    os.killpg(pgid, signal.SIGTERM)
                except (ProcessLookupError, OSError):
                    proc = None
        # ロック外でwait（GUIスレッドをブロックしない）
        if proc is not None:
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                try:
                    pgid = os.getpgid(proc.pid)
                    os.killpg(pgid, signal.SIGKILL)
                    proc.wait(timeout=3)
                except (ProcessLookupError, OSError, subprocess.TimeoutExpired):
                    pass


class AnalysisWorker(ProcessManagerMixin, QThread):
    """解析実行用の汎用ワーカースレッド"""
    output_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(int, str)  # return_code, task_name
    progress_signal = pyqtSignal(int)
    error_signal = pyqtSignal(str)

    def __init__(self, command: List[str], task_name: str = "Analysis",
                 working_dir: str = None, env: Dict = None):
        super().__init__()
        self.command = command
        self.task_name = task_name
        self.working_dir = working_dir
        self.env = env
        self._process_lock = threading.Lock()
        self.process: Optional[subprocess.Popen] = None
        self._stop_event = threading.Event()

    def run(self):
        """コマンドを実行"""
        try:
            self.output_signal.emit(f"=== {self.task_name} 開始 ===")
            self.output_signal.emit(f"Command: {' '.join(self.command)}\n")

            # 環境変数の設定
            run_env = os.environ.copy()
            if self.env:
                run_env.update(self.env)

            with self._process_lock:
                self.process = subprocess.Popen(
                    self.command,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    bufsize=1,
                    cwd=self.working_dir,
                    env=run_env,
                    start_new_session=True  # プロセスグループ作成（子プロセス全体の停止に必要）
                )

            step_count = 0
            for line in iter(self.process.stdout.readline, ''):
                if self._stop_event.is_set():
                    break

                self.output_signal.emit(line.rstrip())

                # ステップ進捗を検出
                lower_line = line.lower()
                if 'step' in lower_line and 'completed' in lower_line:
                    step_count += 1
                    progress = min(step_count * 9, 100)
                    self.progress_signal.emit(progress)
                elif 'done' in lower_line or 'finished' in lower_line:
                    step_count += 1
                    progress = min(step_count * 5, 100)
                    self.progress_signal.emit(progress)

            self.process.wait()

            if self._stop_event.is_set():
                self.output_signal.emit(f"\n=== {self.task_name} 停止 ===")
                self.finished_signal.emit(-1, self.task_name)
            else:
                self.output_signal.emit(f"\n=== {self.task_name} 終了 (exit code: {self.process.returncode}) ===")
                self.finished_signal.emit(self.process.returncode, self.task_name)

        except Exception as e:
            error_msg = f"Error in {self.task_name}: {str(e)}"
            self.output_signal.emit(error_msg)
            self.error_signal.emit(error_msg)
            self.finished_signal.emit(1, self.task_name)
        finally:
            self._cleanup_process()


class BashScriptWorker(AnalysisWorker):
    """Bashスクリプト実行用ワーカー"""

    def __init__(self, script_path: str, args: List[str] = None,
                 task_name: str = "Script", working_dir: str = None):
        command = ['bash', script_path]
        if args:
            command.extend(args)
        super().__init__(command, task_name, working_dir)
        self.script_path = script_path


class CondaCommandWorker(AnalysisWorker):
    """Conda環境でコマンドを実行するワーカー"""

    def __init__(self, conda_env: str, command: List[str],
                 task_name: str = "Analysis", working_dir: str = None):
        # Conda activate + コマンド実行（シェルインジェクション防止）
        import shlex
        safe_env = shlex.quote(conda_env)
        safe_cmd = " ".join(shlex.quote(c) for c in command)
        conda_cmd = [
            'bash', '-c',
            f'source ~/miniconda3/etc/profile.d/conda.sh && '
            f'conda activate {safe_env} && '
            f'{safe_cmd}'
        ]
        super().__init__(conda_cmd, task_name, working_dir)
        self.conda_env = conda_env


class PipelineWorker(ProcessManagerMixin, QThread):
    """複数ステップのパイプライン実行用ワーカー"""
    output_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(int, str)
    progress_signal = pyqtSignal(int)
    step_started_signal = pyqtSignal(str)
    step_finished_signal = pyqtSignal(str, int)

    def __init__(self, config_file: str, script_path: str,
                 task_name: str = "Pipeline", total_steps: int = 15):
        super().__init__()
        self.config_file = config_file
        self.script_path = script_path
        self.task_name = task_name
        self.total_steps = total_steps
        self._process_lock = threading.Lock()
        self.process: Optional[subprocess.Popen] = None
        self._stop_event = threading.Event()

    def run(self):
        try:
            self.output_signal.emit(f"=== {self.task_name} 開始 ===")
            self.output_signal.emit(f"Config: {self.config_file}")
            self.output_signal.emit(f"Script: {self.script_path}\n")

            with self._process_lock:
                self.process = subprocess.Popen(
                    ['bash', self.script_path, self.config_file],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    bufsize=1,
                    start_new_session=True
                )

            current_step = ""
            step_count = 0

            for line in iter(self.process.stdout.readline, ''):
                if self._stop_event.is_set():
                    break

                self.output_signal.emit(line.rstrip())

                if '=== Step' in line or ('Step ' in line and ':' in line):
                    step_match = line.strip()
                    if current_step:
                        self.step_finished_signal.emit(current_step, 0)
                    current_step = step_match
                    step_count += 1
                    self.step_started_signal.emit(current_step)
                    progress = int((step_count / self.total_steps) * 100)
                    self.progress_signal.emit(min(progress, 99))

                elif 'completed' in line.lower() and 'Step' in line:
                    if current_step:
                        self.step_finished_signal.emit(current_step, 0)

            if self.process.stdout:
                self.process.stdout.close()
            self.process.wait()

            if self._stop_event.is_set():
                self.output_signal.emit(f"\n=== {self.task_name} 停止 ===")
                self.finished_signal.emit(-1, self.task_name)
            else:
                self.progress_signal.emit(100)
                self.finished_signal.emit(self.process.returncode, self.task_name)

        except Exception as e:
            self.output_signal.emit(f"Error: {str(e)}")
            self.finished_signal.emit(1, self.task_name)
        finally:
            self._cleanup_process()


class NextflowWorker(ProcessManagerMixin, QThread):
    """Nextflow パイプライン実行用ワーカー

    PipelineWorker と同じシグナルインターフェースを提供し、
    GUI 側でエンジン切り替え時にそのまま差し替えられるようにする。
    """
    output_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(int, str)  # return_code, task_name
    progress_signal = pyqtSignal(int)

    def __init__(self, nextflow_bin: str, main_nf: str, params_file: str,
                 profiles: List[str] = None, resume: bool = False,
                 work_dir: str = None, task_name: str = "Nextflow Pipeline"):
        super().__init__()
        self.nextflow_bin = nextflow_bin
        self.main_nf = main_nf
        self.params_file = params_file
        self.profiles = profiles or []
        self.resume = resume
        self.work_dir = work_dir
        self.task_name = task_name
        self._process_lock = threading.Lock()
        self.process: Optional[subprocess.Popen] = None
        self._stop_event = threading.Event()

        # Nextflow 出力パーサー（遅延インポート）
        self._parser = None

    def _build_command(self) -> List[str]:
        """Nextflow 実行コマンドを構築"""
        cmd = [self.nextflow_bin, 'run', self.main_nf,
               '-params-file', self.params_file,
               '-ansi-log', 'false']

        if self.profiles:
            cmd.extend(['-profile', ','.join(self.profiles)])
        if self.resume:
            cmd.append('-resume')
        if self.work_dir:
            cmd.extend(['-work-dir', self.work_dir])

        return cmd

    def run(self):
        try:
            from core.nextflow_utils import NextflowOutputParser, estimate_total_processes
        except ImportError:
            from .nextflow_utils import NextflowOutputParser, estimate_total_processes

        try:
            cmd = self._build_command()
            # cwd = main.nf のあるディレクトリ
            cwd = os.path.dirname(os.path.abspath(self.main_nf))

            self.output_signal.emit(f"=== {self.task_name} 開始 ===")
            self.output_signal.emit(f"Command: {' '.join(cmd)}")
            self.output_signal.emit(f"Working dir: {cwd}\n")

            self._parser = NextflowOutputParser(estimated_processes=30)

            with self._process_lock:
                self.process = subprocess.Popen(
                    cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    bufsize=1,
                    cwd=cwd,
                    start_new_session=True,
                )

            for line in iter(self.process.stdout.readline, ''):
                if self._stop_event.is_set():
                    break

                stripped = line.rstrip()
                self.output_signal.emit(stripped)

                info = self._parser.parse_line(stripped)
                progress = self._parser.get_overall_progress()
                self.progress_signal.emit(progress)

            if self.process.stdout:
                self.process.stdout.close()
            self.process.wait()

            if self._stop_event.is_set():
                self.output_signal.emit(f"\n=== {self.task_name} 停止 ===")
                self.finished_signal.emit(-1, self.task_name)
            else:
                self.progress_signal.emit(100)
                self.output_signal.emit(
                    f"\n=== {self.task_name} 終了 (exit code: {self.process.returncode}) ==="
                )
                self.finished_signal.emit(self.process.returncode, self.task_name)

        except Exception as e:
            self.output_signal.emit(f"Error: {str(e)}")
            self.finished_signal.emit(1, self.task_name)
        finally:
            self._cleanup_process()


class MultiStepWorker(ProcessManagerMixin, QThread):
    """複数のコマンドを順次実行するワーカー"""
    output_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(int, str)
    progress_signal = pyqtSignal(int)
    step_started_signal = pyqtSignal(int, str)

    def __init__(self, steps: List[Dict], task_name: str = "Multi-step Analysis"):
        """
        steps: [{'name': 'Step 1', 'command': ['cmd', 'arg1'], 'env': {}}, ...]
        """
        super().__init__()
        self.steps = steps
        self.task_name = task_name
        self._process_lock = threading.Lock()
        self.current_process: Optional[subprocess.Popen] = None
        self._stop_event = threading.Event()

    def run(self):
        total_steps = len(self.steps)
        failed_step = None

        try:
            for i, step in enumerate(self.steps):
                if self._stop_event.is_set():
                    break

                step_name = step.get('name', f'Step {i+1}')
                command = step.get('command', [])
                working_dir = step.get('cwd')
                env = step.get('env')

                self.step_started_signal.emit(i, step_name)
                self.output_signal.emit(f"\n{'='*60}")
                self.output_signal.emit(f"[{i+1}/{total_steps}] {step_name}")
                self.output_signal.emit(f"{'='*60}\n")

                run_env = os.environ.copy()
                if env:
                    run_env.update(env)

                with self._process_lock:
                    self.current_process = subprocess.Popen(
                        command,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                        bufsize=1,
                        cwd=working_dir,
                        env=run_env,
                        start_new_session=True
                    )

                for line in iter(self.current_process.stdout.readline, ''):
                    if self._stop_event.is_set():
                        break
                    self.output_signal.emit(line.rstrip())

                if self.current_process.stdout:
                    self.current_process.stdout.close()
                self.current_process.wait()

                if self.current_process.returncode != 0:
                    failed_step = step_name
                    self.output_signal.emit(f"\n[ERROR] {step_name} failed with exit code {self.current_process.returncode}")
                    break

                progress = int(((i + 1) / total_steps) * 100)
                self.progress_signal.emit(progress)

            if self._stop_event.is_set():
                self.finished_signal.emit(-1, "Stopped by user")
            elif failed_step:
                self.finished_signal.emit(1, f"Failed at: {failed_step}")
            else:
                self.finished_signal.emit(0, self.task_name)

        except Exception as e:
            self.output_signal.emit(f"Error: {str(e)}")
            self.finished_signal.emit(1, self.task_name)
        finally:
            self._cleanup_process()
