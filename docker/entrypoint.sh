#!/bin/bash
###############################################################################
# NGS Pipeline - Docker Entrypoint
# 臨床データ保護のためumask 077をプロセスレベルで設定
###############################################################################
set -euo pipefail

# 臨床データ保護: 新規ファイルは所有者のみアクセス可能
umask 077

# Conda初期化
if [ -f /opt/miniconda3/etc/profile.d/conda.sh ]; then
    source /opt/miniconda3/etc/profile.d/conda.sh
fi

# 引数をそのまま実行
exec "$@"
