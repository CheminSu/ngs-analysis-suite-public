#!/bin/bash
#===============================================================================
# install_rankvar.sh — WGLab/RankVar を導入し、第2ランカーとして使える状態にする
#
#   RankVar = ML(ランダムフォレスト)による変異ランキング/再解釈 (Genome Medicine 2026,
#   Kai Wang lab)。Exomiser の第2ランカーとして再解析フローに統合する。
#
# 使い方:
#   bash scripts/setup/install_rankvar.sh            # 既定 <NGS>/tools/RankVar へ
#   RANKVAR_DIR=/path bash scripts/setup/install_rankvar.sh
#
# ネットワーク取得を伴うため、対話セッションでは  ! bash scripts/setup/install_rankvar.sh  推奨。
#===============================================================================
set -euo pipefail

RANKVAR_DIR="${RANKVAR_DIR:-/home/user/NGS/tools/RankVar}"
REPO="https://github.com/WGLab/RankVar"
ENV_NAME="${RANKVAR_ENV:-rankvar}"

echo "== RankVar 導入先: ${RANKVAR_DIR}"
mkdir -p "$(dirname "${RANKVAR_DIR}")"

# 1) clone (既存なら pull)
if [ -d "${RANKVAR_DIR}/.git" ]; then
    echo "[1/3] 既存クローンを更新 (git pull)"
    git -C "${RANKVAR_DIR}" pull --ff-only || echo "  pull 失敗(手動確認)"
else
    echo "[1/3] git clone ${REPO}"
    git clone "${REPO}" "${RANKVAR_DIR}"
fi

# 2) conda env 'rankvar' (python 3.10) + 依存 (README 準拠)
echo "[2/3] conda env '${ENV_NAME}' (python=3.10) + 依存"
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda create -y -n "${ENV_NAME}" python=3.10 2>/dev/null || true
    conda activate "${ENV_NAME}"
    pip install 'numpy==1.25' pandas joblib 'scikit-learn==1.3' torch
    ( cd "${RANKVAR_DIR}" && python RankVar.py --help ) || echo "  ⚠ RankVar.py --help に失敗(構成確認要)"
    conda deactivate
    echo "  conda env '${ENV_NAME}' 準備完了 (RankVar実行 python = <base>/envs/${ENV_NAME}/bin/python)"
else
    echo "  ⚠ conda 未検出。README の手順(conda create -n rankvar python=3.10; pip install numpy==1.25 pandas joblib scikit-learn==1.3 torch)を手動で。"
fi

# 3) 前提ツール(ANNOVAR / Phen2Gene)の確認
echo "[3/3] 前提ツール確認 (RankVar は VCF直入力でなく ANNOVAR+Phen2Gene 出力を要求)"
echo "  RankVar.py : $( [ -f "${RANKVAR_DIR}/RankVar.py" ] && echo OK || echo '✗ 無し' )"
echo "  ANNOVAR    : table_annovar.pl を \$RANKVAR_ANNOVAR_DIR に配置 (要 registration + humandb)"
echo "               https://annovar.openbioinformatics.org/"
echo "  Phen2Gene  : https://github.com/WGLab/Phen2Gene (HPO→gene score)"

cat <<EOF

=== 導入後の有効化 ===
  1) 構成確認:  python3 scripts/run_rankvar.py --rankvar-dir "${RANKVAR_DIR}" --list
  2) 前提ツール導入: ANNOVAR(+humandb: refGene,dbnsfp47a,gnomad41_*,clinvar_*,GTEx_v8_* 等)
     と Phen2Gene。RankVar は両者の出力(multianno.txt + associated_gene_list)を入力に取る。
  3) nextflow で有効化:
       --run_rankvar true --rankvar_dir "${RANKVAR_DIR}" \\
       --rankvar_python <base>/envs/${ENV_NAME}/bin/python \\
       --rankvar_annovar_dir <annovar> --rankvar_humandb <humandb> \\
       --rankvar_phen2gene_dir <phen2gene>
     (既定は run_rankvar=false)
EOF
echo "完了。"
