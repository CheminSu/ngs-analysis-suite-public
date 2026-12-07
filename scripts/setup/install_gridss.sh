#!/bin/bash
# GRIDSS2 インストール (WGS SV — 局所アセンブリベース, BP精度最良クラス)
# Cameron DL, et al. Genome Biol 2021;22:202
set -uo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
if ! conda env list | grep -q "^gridss_env "; then
    conda create -y -n gridss_env -c conda-forge -c bioconda gridss || exit 1
fi
conda activate gridss_env
# gridss は --version 非対応 (2.13系) — バイナリ存在で成否判定
command -v gridss >/dev/null && echo "=== GRIDSS install: SUCCESS ($(basename $(dirname $(readlink -f $(which gridss))))) ===" || echo "=== GRIDSS install: FAILED ==="
echo "使い方 (トリオpipeline): RUN_GRIDSS=true で Step 17b が有効化 (WGSのみ, proband)"
