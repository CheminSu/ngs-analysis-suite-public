#!/usr/bin/env bash
# NGS Gemma Viewer - Launcher
set -euo pipefail
cd "$(dirname "$0")"

# ollama serve check
if ! pgrep -x ollama >/dev/null 2>&1; then
  echo "[+] starting ollama serve..."
  nohup ollama serve >/tmp/ollama.log 2>&1 &
  sleep 2
fi

exec /home/user/miniconda3/bin/python3 ngs_gemma_viewer.py "$@"
