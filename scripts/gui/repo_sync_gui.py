#!/usr/bin/env python3
"""
repo_sync_gui.py — GitHub リポジトリ ⇄ ローカル同期 GUI (PyQt5)
==============================================================

「GitHub のパイプラインを修正 → download して実行」ワークフロー用の GUI。
※ 以前は Tkinter 実装だったが、conda の Tk が Xft 非対応で日本語がビットマップ
   (かくかく) 表示になるため、他GUIと同じ PyQt5 に移植（fontconfig でクリスプ描画）。

  取得バージョン : 安定版タグ vX.Y.Z（既定=最新）/ main を選択して checkout。
  ① GitHubから取得 : fetch --tags → 選択バージョンへ checkout（branch なら pull）。
  ② 反映プレビュー : repo → ローカル稼働ツリー の差分を rsync dry-run で表示。
  ③ ローカルへ反映 : repo のコードをローカルへ rsync（--delete しないのでデータは残る）。
  ⟳ 一括同期      : ① → ③ をまとめて実行。

依存: git, rsync, PyQt5。
"""
import sys
import os
import subprocess

from PyQt5.QtWidgets import (
    QApplication, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QLineEdit, QPushButton, QComboBox, QPlainTextEdit,
    QFileDialog, QMessageBox, QFrame, QSizePolicy
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QFontDatabase

DEFAULT_REPO = '/home/user/ngs-analysis-suite'
DEFAULT_LIVE = '/home/user/NGS'
RSYNC_EXCLUDES = ['.git/']

# Catppuccin Mocha 系のダークパレット
C = {
    'bg': '#181825', 'panel': '#1e1e2e', 'card': '#252539', 'edge': '#3a3a52',
    'text': '#eceff4', 'dim': '#a6adc8',
    'accent': '#89b4fa', 'green': '#a6e3a1', 'red': '#f38ba8',
    'orange': '#fab387', 'purple': '#cba6f7', 'grey': '#45475a',
    'input': '#11111b',
}
LOG_COLORS = {
    'info': C['accent'], 'ok': C['green'], 'err': C['red'],
    'warn': C['orange'], 'add': C['green'], 'upd': C['orange'], 'dim': C['dim'],
}


def pick_jp_font():
    """fontconfig 経由でインストール済みの日本語対応フォントを選ぶ（PyQt5はXft/クリスプ）。"""
    fams = set(QFontDatabase().families())
    for c in ['Noto Sans CJK JP', 'Noto Sans JP', 'BIZ UDPGothic', 'BIZ UDGothic',
              'IPAexGothic', 'IPAPGothic', 'IPAGothic', 'VL PGothic',
              'TakaoPGothic', 'Droid Sans Fallback']:
        if c in fams:
            return c
    return 'Sans Serif'


def run_cmd(cmd, emit, cwd=None):
    """コマンド実行し (returncode, 行リスト) を返す。出力は emit(msg, tag) でログへ。"""
    emit('$ ' + ' '.join(cmd), 'info')
    try:
        p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True)
    except FileNotFoundError as e:
        emit(f'  実行できません: {e}', 'err')
        return 127, []
    lines = []
    for line in p.stdout:
        line = line.rstrip('\n')
        lines.append(line)
        emit('  ' + line, None)
    return p.wait(), lines


def rsync_cmd(repo, live, dry):
    cmd = ['rsync', '-a', '--itemize-changes', '--filter=:- .gitignore']
    if dry:
        cmd.append('--dry-run')
    for ex in RSYNC_EXCLUDES:
        cmd += ['--exclude', ex]
    cmd += [repo.rstrip('/') + '/', live.rstrip('/') + '/']
    return cmd


class Worker(QThread):
    """任意の関数 fn(emit) をバックグラウンドで実行し、ログをシグナルで返す。"""
    log = pyqtSignal(str, object)
    done = pyqtSignal()

    def __init__(self, fn):
        super().__init__()
        self._fn = fn

    def run(self):
        try:
            self._fn(lambda m, t=None: self.log.emit(m, t))
        except Exception as e:  # noqa: BLE001
            self.log.emit(f'内部エラー: {e}', 'err')
        finally:
            self.done.emit()


class RepoSyncGUI(QWidget):
    def __init__(self):
        super().__init__()
        self._worker = None
        self._build()
        self._refresh_status()
        self._populate_versions()

    # ── UI ────────────────────────────────────────────────────────────────
    def _build(self):
        self.setWindowTitle('NGS Pipeline — GitHub ⇄ ローカル同期')
        self.resize(1200, 920)
        self.setMinimumSize(960, 700)
        self.setWindowOpacity(0.96)
        self.setStyleSheet(self._stylesheet())

        root = QVBoxLayout(self)
        root.setContentsMargins(26, 22, 26, 22)
        root.setSpacing(12)

        # ヘッダ
        title = QLabel('GitHub – ローカル 同期')
        title.setObjectName('title')
        root.addWidget(title)
        sub = QLabel('ngs-analysis-suite を取得し、ローカル稼働ツリーへ反映します')
        sub.setObjectName('subtitle')
        root.addWidget(sub)
        root.addWidget(self._hline())

        # パス設定
        root.addWidget(self._section('パス設定'))
        grid = QGridLayout()
        grid.setColumnStretch(1, 1)
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)
        self.repo_edit = QLineEdit(DEFAULT_REPO)
        self.live_edit = QLineEdit(DEFAULT_LIVE)
        for r, (lab, ed) in enumerate([('リポジトリ (git clone)', self.repo_edit),
                                       ('ローカル稼働ツリー', self.live_edit)]):
            lbl = QLabel(lab)
            lbl.setMinimumWidth(150)
            grid.addWidget(lbl, r, 0)
            grid.addWidget(ed, r, 1)
            b = QPushButton('…')
            b.setObjectName('ghost')
            b.setFixedWidth(44)
            b.clicked.connect(lambda _, e=ed: self._browse(e))
            grid.addWidget(b, r, 2)
        root.addLayout(grid)

        # バージョン選択
        root.addWidget(self._section('取得バージョン'))
        vrow = QHBoxLayout()
        vrow.setSpacing(10)
        vl = QLabel('バージョン')
        vl.setMinimumWidth(150)
        vrow.addWidget(vl)
        self.version_combo = QComboBox()
        self.version_combo.setMinimumWidth(220)
        self.version_combo.addItem('main')
        vrow.addWidget(self.version_combo)
        hint = QLabel('安定版は vX.Y.Z タグ推奨 / main は最新開発版')
        hint.setObjectName('hint')
        vrow.addWidget(hint)
        vrow.addStretch()
        root.addLayout(vrow)

        # ステータス
        self.status = QLabel('ステータス確認中…')
        self.status.setObjectName('status')
        root.addWidget(self.status)

        # ボタン
        btns = QHBoxLayout()
        btns.setSpacing(8)
        self.btn_pull = self._button('①  GitHubから取得', 'accent', self._do_pull)
        self.btn_preview = self._button('②  反映プレビュー', 'orange', self._do_preview)
        self.btn_apply = self._button('③  ローカルへ反映', 'green', self._do_apply)
        self.btn_all = self._button('⟳  一括同期', 'purple', self._do_all)
        self.btn_refresh = self._button('↻ 状態更新', 'grey', self._refresh_status)
        for b in (self.btn_pull, self.btn_preview, self.btn_apply, self.btn_all):
            btns.addWidget(b)
        btns.addWidget(self.btn_refresh)
        btns.addStretch()
        root.addLayout(btns)

        # ログ
        root.addWidget(self._section('ログ'))
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setObjectName('log')
        self.log.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        root.addWidget(self.log, 1)

    def _section(self, text):
        lb = QLabel(text)
        lb.setObjectName('section')
        return lb

    def _hline(self):
        f = QFrame()
        f.setFrameShape(QFrame.HLine)
        f.setObjectName('hline')
        f.setFixedHeight(1)
        return f

    def _button(self, text, kind, slot):
        b = QPushButton(text)
        b.setObjectName(kind)
        b.setCursor(Qt.PointingHandCursor)
        b.clicked.connect(slot)
        return b

    def _stylesheet(self):
        return f"""
        QWidget {{ background: {C['bg']}; color: {C['text']}; }}
        QLabel#title {{ font-size: 32px; font-weight: 300; color: {C['text']}; }}
        QLabel#subtitle {{ font-size: 17px; color: {C['dim']}; }}
        QLabel#section {{ font-size: 19px; font-weight: 600; color: {C['dim']};
                          margin-top: 8px; }}
        QLabel#hint {{ font-size: 15px; color: {C['dim']}; }}
        QLabel#status {{ font-size: 17px; font-weight: 600; color: {C['dim']};
                         padding: 6px 2px; }}
        QFrame#hline {{ background: {C['edge']}; border: none; }}
        QLineEdit {{ background: {C['input']}; border: 1px solid {C['edge']};
                     border-radius: 6px; padding: 10px 12px; font-size: 17px;
                     selection-background-color: {C['accent']}; }}
        QLineEdit:focus {{ border: 1px solid {C['accent']}; }}
        QComboBox {{ background: {C['grey']}; border: 1px solid {C['edge']};
                     border-radius: 6px; padding: 9px 14px; font-size: 17px; }}
        QComboBox QAbstractItemView {{ background: {C['card']}; color: {C['text']};
                     font-size: 16px; selection-background-color: {C['accent']};
                     selection-color: {C['bg']}; }}
        QPlainTextEdit#log {{ background: {C['input']}; border: 1px solid {C['edge']};
                     border-radius: 8px; padding: 10px; font-size: 15px;
                     font-family: 'Noto Sans Mono CJK JP','Noto Sans CJK JP',monospace; }}
        QPushButton {{ font-size: 17px; font-weight: 600; padding: 13px 22px;
                       border: none; border-radius: 8px; color: {C['bg']}; }}
        QPushButton#accent {{ background: {C['accent']}; }}
        QPushButton#accent:hover {{ background: #a6c8ff; }}
        QPushButton#orange {{ background: {C['orange']}; }}
        QPushButton#orange:hover {{ background: #ffcaa0; }}
        QPushButton#green {{ background: {C['green']}; }}
        QPushButton#green:hover {{ background: #c4f0c0; }}
        QPushButton#purple {{ background: {C['purple']}; }}
        QPushButton#purple:hover {{ background: #dcc4ff; }}
        QPushButton#grey {{ background: {C['grey']}; color: {C['text']}; }}
        QPushButton#grey:hover {{ background: #585b70; }}
        QPushButton#ghost {{ background: {C['grey']}; color: {C['text']};
                             font-size: 19px; padding: 8px; }}
        QPushButton#ghost:hover {{ background: #585b70; }}
        QPushButton:disabled {{ background: {C['grey']}; color: {C['dim']}; }}
        """

    # ── ログ / 状態 ──────────────────────────────────────────────────────
    def _append(self, msg, tag=None):
        color = LOG_COLORS.get(tag, C['text'])
        safe = (msg.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;'))
        self.log.appendHtml(f'<span style="color:{color};white-space:pre">{safe}</span>')
        sb = self.log.verticalScrollBar()
        sb.setValue(sb.maximum())

    def _repo(self):
        return self.repo_edit.text().strip()

    def _live(self):
        return self.live_edit.text().strip()

    def _browse(self, edit):
        d = QFileDialog.getExistingDirectory(self, 'ディレクトリ選択',
                                             edit.text() or '/home/user')
        if d:
            edit.setText(d)
            self._refresh_status()

    def _set_busy(self, busy):
        for b in (self.btn_pull, self.btn_preview, self.btn_apply,
                  self.btn_all, self.btn_refresh):
            b.setEnabled(not busy)

    def _run_worker(self, fn, on_done=None):
        if self._worker and self._worker.isRunning():
            return
        self._set_busy(True)
        self._worker = Worker(fn)
        self._worker.log.connect(self._append)

        def _fin():
            self._set_busy(False)
            if on_done:
                on_done()
        self._worker.done.connect(_fin)
        self._worker.start()

    def _valid_dirs(self):
        if not os.path.isdir(self._repo()):
            QMessageBox.critical(self, 'エラー', f'リポジトリが見つかりません:\n{self._repo()}')
            return False
        if not os.path.isdir(self._live()):
            QMessageBox.critical(self, 'エラー', f'ローカル稼働ツリーが見つかりません:\n{self._live()}')
            return False
        return True

    # ── 状態表示 / バージョン一覧 ────────────────────────────────────────
    def _refresh_status(self):
        repo = self._repo()
        if not os.path.isdir(os.path.join(repo, '.git')):
            self.status.setText(f'⚠ git clone ではありません: {repo}')
            self.status.setStyleSheet(f'color:{C["orange"]};')
            return

        def job(emit):
            try:
                desc = subprocess.check_output(
                    ['git', '-C', repo, 'describe', '--tags', '--always'], text=True).strip()
                subprocess.run(['git', '-C', repo, 'fetch', '--tags', '--quiet'],
                               capture_output=True, text=True, timeout=30)
                tags = [t for t in subprocess.check_output(
                    ['git', '-C', repo, 'tag', '--sort=-v:refname'], text=True).strip().splitlines() if t]
                latest = tags[0] if tags else '(タグなし)'
                uptodate = latest == '(タグなし)' or desc == latest or desc.startswith(latest + '-')
                txt = (f'現在: {desc}    |    最新タグ: {latest}'
                       + ('    （最新）' if uptodate else '    → 更新あり: ① 取得を推奨'))
                col = C['green'] if uptodate else C['orange']
            except Exception as e:  # noqa: BLE001
                txt, col = f'状態取得エラー: {e}', C['red']
            self.status.setText(txt)
            self.status.setStyleSheet(f'color:{col}; font-weight:600; padding:6px 2px;')
        # ステータスは軽量なので専用スレッド（メインボタンは触らない）
        self._status_worker = Worker(job)
        self._status_worker.start()

    def _populate_versions(self):
        repo = self._repo()
        if not os.path.isdir(os.path.join(repo, '.git')):
            return

        def job(emit):
            try:
                subprocess.run(['git', '-C', repo, 'fetch', '--tags', '--quiet'],
                               capture_output=True, text=True, timeout=30)
                tags = [t for t in subprocess.check_output(
                    ['git', '-C', repo, 'tag', '--sort=-v:refname'], text=True).strip().splitlines() if t]
                cur = self.version_combo.currentText()
                self.version_combo.blockSignals(True)
                self.version_combo.clear()
                self.version_combo.addItems(tags + ['main'])
                default = cur if cur in (tags + ['main']) else (tags[0] if tags else 'main')
                self.version_combo.setCurrentText(default)
                self.version_combo.blockSignals(False)
            except Exception:  # noqa: BLE001
                pass
        self._ver_worker = Worker(job)
        self._ver_worker.start()

    def _fetch_checkout(self, repo, emit):
        ref = (self.version_combo.currentText() or 'main').strip()
        rc, _ = run_cmd(['git', '-c', 'http.version=HTTP/1.1', '-C', repo,
                         'fetch', '--all', '--tags', '--prune'], emit)
        if rc != 0:
            return rc
        emit(f'→ checkout {ref}', 'info')
        rc, _ = run_cmd(['git', '-C', repo, 'checkout', ref], emit)
        if rc != 0:
            return rc
        is_branch = subprocess.run(
            ['git', '-C', repo, 'show-ref', '--verify', '--quiet', f'refs/heads/{ref}']
        ).returncode == 0
        if is_branch:
            rc, _ = run_cmd(['git', '-c', 'http.version=HTTP/1.1', '-C', repo,
                             'pull', '--ff-only'], emit)
        return rc

    # ── アクション ────────────────────────────────────────────────────────
    def _do_pull(self):
        repo = self._repo()
        if not os.path.isdir(os.path.join(repo, '.git')):
            QMessageBox.critical(self, 'エラー', f'git clone ではありません:\n{repo}')
            return

        def job(emit):
            emit(f'\n=== ① GitHubから取得 ({self.version_combo.currentText()}) ===', 'info')
            rc = self._fetch_checkout(repo, emit)
            emit('✔ 取得完了' if rc == 0 else f'✘ 取得/checkout 失敗 (exit {rc})',
                 'ok' if rc == 0 else 'err')
        self._run_worker(job, on_done=self._refresh_status)

    def _do_preview(self):
        if not self._valid_dirs():
            return

        def job(emit):
            emit('\n=== ② 反映プレビュー (repo → ローカル, dry-run) ===', 'info')
            rc, lines = run_cmd(rsync_cmd(self._repo(), self._live(), dry=True), emit)
            files = [ln for ln in lines if ln[:1] in ('>', '<', 'c') and ln[1:2] == 'f']
            if not files:
                emit('→ 更新対象なし（ローカルは最新）', 'ok')
            else:
                emit(f'→ {len(files)} ファイルが更新されます:', 'warn')
                for ln in files[:200]:
                    path = ln.split(None, 1)[-1]
                    new = ln[2:3] == '+' or '+++++' in ln
                    emit(('  [新規] ' if new else '  [更新] ') + path, 'add' if new else 'upd')
                if len(files) > 200:
                    emit(f'  … 他 {len(files) - 200} 件', 'dim')
        self._run_worker(job)

    def _do_apply(self, chained=False):
        if not self._valid_dirs():
            return
        if not chained:
            r = QMessageBox.question(
                self, '確認',
                'repo のコードをローカルへ反映します。\n'
                '（--delete しないのでローカルのデータ・結果は削除されません）\n\n実行しますか？',
                QMessageBox.Yes | QMessageBox.No, QMessageBox.Yes)
            if r != QMessageBox.Yes:
                return

        def job(emit):
            emit('\n=== ③ ローカルへ反映 (rsync) ===', 'info')
            rc, lines = run_cmd(rsync_cmd(self._repo(), self._live(), dry=False), emit)
            n = len([ln for ln in lines if ln[:1] in ('>', '<', 'c') and ln[1:2] == 'f'])
            if rc == 0:
                emit(f'✔ 反映完了（{n} ファイル更新）', 'ok')
            else:
                emit(f'✘ rsync 失敗 (exit {rc})', 'err')

        def done():
            self._refresh_status()
            QMessageBox.information(
                self, '完了',
                'ローカルへ反映しました。\n\n⚠ 反映を有効にするにはランチャ/GUIを再起動してください。')
        self._run_worker(job, on_done=done)

    def _do_all(self):
        if not self._valid_dirs():
            return
        r = QMessageBox.question(
            self, '確認', '① GitHubから取得 → ③ ローカルへ反映 を続けて実行します。\n実行しますか？',
            QMessageBox.Yes | QMessageBox.No, QMessageBox.Yes)
        if r != QMessageBox.Yes:
            return

        def job(emit):
            emit(f'\n=== ⟳ 一括同期 ({self.version_combo.currentText()}) ===', 'info')
            rc = self._fetch_checkout(self._repo(), emit)
            if rc != 0:
                emit(f'✘ 取得/checkout 失敗 (exit {rc}) — 反映を中止', 'err')
                return
            emit('✔ 取得完了 → 反映へ', 'ok')
            rc, lines = run_cmd(rsync_cmd(self._repo(), self._live(), dry=False), emit)
            n = len([ln for ln in lines if ln[:1] in ('>', '<', 'c') and ln[1:2] == 'f'])
            emit(f'✔ 反映完了（{n} ファイル更新）' if rc == 0 else f'✘ rsync 失敗 (exit {rc})',
                 'ok' if rc == 0 else 'err')
        self._run_worker(job, on_done=self._refresh_status)


def main():
    app = QApplication.instance() or QApplication(sys.argv)
    fam = pick_jp_font()
    f = QFont(fam)
    f.setPointSize(13)
    app.setFont(f)
    w = RepoSyncGUI()
    w.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
