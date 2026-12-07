#!/usr/bin/env python3
"""
Watch integrated clinical report for changes and auto-refresh Selected sheet.

Usage:
    python3 watch_report.py /path/to/integrated_clinical_report.xlsx

LibreOffice で Excel ファイルを開いて Variant_Findings シートの ✓ 列に
何か入力して保存 (Ctrl+S) すると、自動的に Selected シートが更新されます。
更新後、LibreOffice で Edit > Reload でリロードしてください。
"""
import sys
import os
import time
import subprocess
from pathlib import Path


def watch_and_refresh(xlsx_path):
    script_dir = Path(__file__).parent
    refresh_script = script_dir / 'refresh_selected.py'

    if not Path(xlsx_path).exists():
        print(f"Error: File not found: {xlsx_path}")
        sys.exit(1)
    if not refresh_script.exists():
        print(f"Error: refresh_selected.py not found: {refresh_script}")
        sys.exit(1)

    print(f"Watching: {xlsx_path}")
    print("   LibreOffice で開いて ✓ 列に入力 → Ctrl+S で保存")
    print("   Selected シートが自動更新されます")
    print("   (更新後 Edit > Reload でリロード)")
    print("   Ctrl+C で終了")
    print()

    last_mtime = os.path.getmtime(xlsx_path)
    last_size = os.path.getsize(xlsx_path)

    while True:
        try:
            time.sleep(1)
            current_mtime = os.path.getmtime(xlsx_path)
            current_size = os.path.getsize(xlsx_path)

            if current_mtime != last_mtime or current_size != last_size:
                # File changed - wait for write to complete
                time.sleep(0.5)
                # Verify file is stable (not still being written)
                check_mtime = os.path.getmtime(xlsx_path)
                if check_mtime != current_mtime:
                    continue  # Still writing, wait more

                last_mtime = current_mtime
                last_size = current_size

                ts = time.strftime('%H:%M:%S')
                print(f"{ts} File saved, refreshing Selected sheet...")
                try:
                    result = subprocess.run(
                        [sys.executable, str(refresh_script), xlsx_path],
                        capture_output=True, text=True, timeout=30
                    )
                    if result.stdout:
                        for line in result.stdout.strip().split('\n'):
                            print(f"   {line}")
                    if result.returncode != 0 and result.stderr:
                        print(f"   Error: {result.stderr.strip()}")
                except subprocess.TimeoutExpired:
                    print("   Timeout: refresh took too long")
                print()

        except KeyboardInterrupt:
            print("\nStopped watching.")
            break
        except FileNotFoundError:
            print(f"File removed or moved: {xlsx_path}")
            print("Waiting for file to reappear...")
            while not Path(xlsx_path).exists():
                time.sleep(2)
            last_mtime = os.path.getmtime(xlsx_path)
            last_size = os.path.getsize(xlsx_path)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <integrated_clinical_report.xlsx>")
        sys.exit(1)
    watch_and_refresh(sys.argv[1])
