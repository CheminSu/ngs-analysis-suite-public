#!/bin/bash
#===============================================================================
# install_phen2gene.sh — WGLab/Phen2Gene を導入 (RankVar の前提ツール)
#
#   Phen2Gene = HPO(表現型)駆動の遺伝子優先順位付け。RankVar の入力
#   (output_file.associated_gene_list) を生成する。
#   入力: HPO id ファイル (1行1 HP:) / 出力: <out>/output_file.associated_gene_list
#
# 使い方:
#   bash scripts/setup/install_phen2gene.sh
#   PHEN2GENE_DIR=/path bash scripts/setup/install_phen2gene.sh
#
# ネットワーク取得(clone + 知識ベースDL)を伴うため、対話は  ! bash ...  推奨。
#===============================================================================
set -euo pipefail

PHEN2GENE_DIR="${PHEN2GENE_DIR:-/home/user/NGS/tools/Phen2Gene}"
REPO="https://github.com/WGLab/Phen2Gene"
ENV_NAME="${PHEN2GENE_ENV:-rankvar}"   # RankVar と同じ env に相乗り(python 3.10)

echo "== Phen2Gene 導入先: ${PHEN2GENE_DIR}"
mkdir -p "$(dirname "${PHEN2GENE_DIR}")"

# 1) clone (既存なら pull)
if [ -d "${PHEN2GENE_DIR}/.git" ]; then
    echo "[1/4] 既存クローンを更新 (git pull)"
    git -C "${PHEN2GENE_DIR}" pull --ff-only || echo "  pull 失敗(手動確認)"
else
    echo "[1/4] git clone ${REPO}"
    git clone "${REPO}" "${PHEN2GENE_DIR}"
fi

# 2) 依存 (RankVar の conda env rankvar に相乗り; 無ければ pip)
echo "[2/4] 依存導入 (env: ${ENV_NAME})"
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda create -y -n "${ENV_NAME}" python=3.10 2>/dev/null || true
    conda activate "${ENV_NAME}"
    if [ -f "${PHEN2GENE_DIR}/requirements.txt" ]; then
        pip install -r "${PHEN2GENE_DIR}/requirements.txt"
    else
        pip install numpy scipy pandas
    fi
    conda deactivate
else
    echo "  ⚠ conda 未検出。python3 -m pip install numpy scipy pandas を手動で。"
fi

# 3) 知識ベース(knowledgebase)の準備。setup.sh があれば実行、無ければ案内。
echo "[3/4] 知識ベース (lib/) の準備"
if [ -f "${PHEN2GENE_DIR}/setup.sh" ]; then
    ( cd "${PHEN2GENE_DIR}" && bash setup.sh ) || echo "  ⚠ setup.sh に失敗。README の知識ベースDL手順を確認。"
elif [ -d "${PHEN2GENE_DIR}/lib" ]; then
    echo "  lib/ 既存"
else
    echo "  ⚠ 知識ベース(lib/)が無い。README(https://github.com/WGLab/Phen2Gene) の"
    echo "     'Download the required databases' に従い H5 知識ベースを配置してください。"
fi

# 4) 動作確認
echo "[4/4] 動作確認"
P2G="$( [ -f "${PHEN2GENE_DIR}/phen2gene.py" ] && echo "${PHEN2GENE_DIR}/phen2gene.py" || echo "${PHEN2GENE_DIR}/Phen2Gene.py" )"
echo "  entry: ${P2G} $( [ -f "${P2G}" ] && echo OK || echo '✗ 無し' )"
if command -v conda >/dev/null 2>&1 && [ -f "${P2G}" ]; then
    source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${ENV_NAME}"
    printf 'HP:0000252\nHP:0001250\n' > /tmp/_p2g_test_hpo.txt
    ( cd "${PHEN2GENE_DIR}" && python "${P2G}" -f /tmp/_p2g_test_hpo.txt -out /tmp/_p2g_test_out ) \
        && echo "  ✔ テスト実行 OK (/tmp/_p2g_test_out/output_file.associated_gene_list)" \
        || echo "  ⚠ テスト実行に失敗(知識ベース未配置の可能性)"
    conda deactivate
fi

cat <<EOF

=== 導入後 (RankVar から利用) ===
  nextflow ... --run_rankvar true \\
    --rankvar_dir /home/user/NGS/tools/RankVar \\
    --rankvar_python \$(conda info --base)/envs/${ENV_NAME}/bin/python \\
    --rankvar_annovar_dir <annovar> --rankvar_humandb <humandb> \\
    --rankvar_phen2gene_dir "${PHEN2GENE_DIR}"
EOF
echo "完了。"
