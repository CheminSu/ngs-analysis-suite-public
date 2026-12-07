#!/bin/bash
###############################################################################
# install_advanced_tools.sh
# 高度NGS解析ツールの一括インストールスクリプト
#
# フェーズ1: ExpansionHunter + CNVkit + PLINK
# フェーズ2: GRIDSS + SURVIVOR
# フェーズ3: ClinCNV + MToolBox
###############################################################################

set -e

LOG_FILE="/home/user/NGS/logs/tool_installation.log"
mkdir -p /home/user/NGS/logs

echo "========================================================================" | tee "$LOG_FILE"
echo "高度NGS解析ツール インストール開始" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

# Conda環境確認
if [ "$CONDA_DEFAULT_ENV" != "wes" ]; then
    echo "❌ エラー: wes環境がアクティブではありません" | tee -a "$LOG_FILE"
    echo "   以下のコマンドでwes環境をアクティベートしてください:" | tee -a "$LOG_FILE"
    echo "   conda activate wes" | tee -a "$LOG_FILE"
    exit 1
fi

echo "✅ Conda環境: $CONDA_DEFAULT_ENV" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# フェーズ1: ExpansionHunter + CNVkit + PLINK
###############################################################################
echo "========================================================================" | tee -a "$LOG_FILE"
echo "フェーズ1: ExpansionHunter + CNVkit + PLINK" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"

echo "[1/3] ExpansionHunter 5.0.0 をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y expansionhunter=5.0.0 2>&1 | tee -a "$LOG_FILE"
echo "✅ ExpansionHunter インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

echo "[2/3] CNVkit 0.9.10 をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y cnvkit=0.9.10 2>&1 | tee -a "$LOG_FILE"
echo "✅ CNVkit インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

echo "[3/3] PLINK 1.90 をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y plink=1.90b6.21 2>&1 | tee -a "$LOG_FILE"
echo "✅ PLINK インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# フェーズ2: GRIDSS + SURVIVOR
###############################################################################
echo "========================================================================" | tee -a "$LOG_FILE"
echo "フェーズ2: GRIDSS + SURVIVOR" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"

echo "[1/2] GRIDSS 2.13.2 をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y gridss=2.13.2 2>&1 | tee -a "$LOG_FILE"
echo "✅ GRIDSS インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

echo "[2/2] SURVIVOR 1.0.7 をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y survivor=1.0.7 2>&1 | tee -a "$LOG_FILE"
echo "✅ SURVIVOR インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# フェーズ3: ClinCNV + MToolBox
###############################################################################
echo "========================================================================" | tee -a "$LOG_FILE"
echo "フェーズ3: ClinCNV + MToolBox" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"

echo "[1/2] ClinCNV をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y clincnv 2>&1 | tee -a "$LOG_FILE"
echo "✅ ClinCNV インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

echo "[2/2] MToolBox をインストール中..." | tee -a "$LOG_FILE"
conda install -c bioconda -y mtoolbox 2>&1 | tee -a "$LOG_FILE"
echo "✅ MToolBox インストール完了" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# インストール確認
###############################################################################
echo "========================================================================" | tee -a "$LOG_FILE"
echo "インストール確認" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"

declare -A TOOLS=(
    ["ExpansionHunter"]="ExpansionHunter"
    ["CNVkit"]="cnvkit.py"
    ["PLINK"]="plink"
    ["GRIDSS"]="gridss"
    ["SURVIVOR"]="SURVIVOR"
    ["ClinCNV"]="clinCNV"
    ["MToolBox"]="MToolBox.sh"
)

FAILED=0

for tool_name in "${!TOOLS[@]}"; do
    cmd="${TOOLS[$tool_name]}"
    if which "$cmd" >/dev/null 2>&1; then
        version=$(${cmd} --version 2>&1 | head -1 || echo "version unknown")
        echo "✅ $tool_name: $(which $cmd)" | tee -a "$LOG_FILE"
        echo "   Version: $version" | tee -a "$LOG_FILE"
    else
        echo "❌ $tool_name: NOT FOUND" | tee -a "$LOG_FILE"
        FAILED=$((FAILED + 1))
    fi
done

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
if [ $FAILED -eq 0 ]; then
    echo "✅ 全ツールのインストールが完了しました！" | tee -a "$LOG_FILE"
else
    echo "⚠️  $FAILED 個のツールのインストールに失敗しました" | tee -a "$LOG_FILE"
fi
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"

exit $FAILED
