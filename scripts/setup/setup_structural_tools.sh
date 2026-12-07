#!/bin/bash
###############################################################################
# setup_structural_tools.sh
# 構造変異解析ツールの統合セットアップスクリプト
#
# 既存のConda環境を最大限活用し、依存関係の競合を回避
#
# CNV解析: CNVkit, gatkCNV, Excavator2, (clinCNV, xHMM追加)
# SV解析: Manta, (Delly, Smoove追加), SURVIVOR
# リピート/Alu解析: MEGAnE (ライブラリとして活用), (RepeatMasker, MELT追加)
# フェージング解析: (WhatsHap, SHAPEIT4, HapCUT2追加)
#
# 使い方:
#   ./setup_structural_tools.sh [check|install-missing|install-all]
#
###############################################################################

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"
TOOLS_DIR="${NGS_ROOT}/tools"

echo "========================================================================"
echo "構造変異解析ツール統合セットアップ"
echo "========================================================================"
echo "NGS_ROOT: ${NGS_ROOT}"
echo "TOOLS_DIR: ${TOOLS_DIR}"
echo "========================================================================"
echo ""

# Conda初期化
if ! command -v conda &> /dev/null; then
    echo "エラー: Condaがインストールされていません"
    exit 1
fi

source "$(conda info --base)/etc/profile.d/conda.sh" || true

###############################################################################
# 既存環境の確認
###############################################################################
check_existing_envs() {
    echo "========================================================================"
    echo "既存のConda環境とツールの確認"
    echo "========================================================================"
    echo ""

    # CNV解析ツール
    echo "--- CNV解析ツール ---"

    if conda env list | grep -q "^CNVkit_env "; then
        conda activate CNVkit_env
        if command -v cnvkit.py &> /dev/null; then
            echo "✅ CNVkit (v$(cnvkit.py version)) - CNVkit_env"
        else
            echo "⚠️  CNVkit_env exists but cnvkit.py not found"
        fi
        conda deactivate
    else
        echo "❌ CNVkit - 未インストール"
    fi

    if conda env list | grep -q "^gatk_cnv "; then
        conda activate gatk_cnv
        if command -v gatk &> /dev/null; then
            echo "✅ GATK CNV ($(gatk --version 2>&1 | head -1)) - gatk_cnv"
        else
            echo "⚠️  gatk_cnv exists but gatk not found"
        fi
        conda deactivate
    else
        echo "❌ GATK CNV - 未インストール"
    fi

    if conda env list | grep -q "^excavator2_env "; then
        echo "✅ Excavator2 - excavator2_env"
    else
        echo "❌ Excavator2 - 未インストール"
    fi

    if [ -d "${TOOLS_DIR}/xhmm" ] && [ -f "${TOOLS_DIR}/xhmm/xhmm" ]; then
        echo "✅ xHMM - ${TOOLS_DIR}/xhmm/xhmm"
    else
        echo "❌ xHMM - 未インストール"
    fi

    if [ -d "${TOOLS_DIR}/clinCNV" ]; then
        echo "✅ clinCNV - ${TOOLS_DIR}/clinCNV"
    else
        echo "❌ clinCNV - 未インストール"
    fi

    echo ""
    echo "--- SV解析ツール ---"

    if conda env list | grep -q "^manta_env "; then
        conda activate manta_env
        if command -v configManta.py &> /dev/null; then
            echo "✅ Manta - manta_env"
        else
            echo "⚠️  manta_env exists but Manta not found"
        fi
        conda deactivate
    else
        echo "❌ Manta - 未インストール"
    fi

    if conda env list | grep -q "^ngs_advanced2 "; then
        conda activate ngs_advanced2
        if command -v SURVIVOR &> /dev/null; then
            echo "✅ SURVIVOR (v$(SURVIVOR 2>&1 | grep -oP 'Version \K[0-9.]+' | head -1 || echo 'unknown')) - ngs_advanced2"
        else
            echo "⚠️  ngs_advanced2 exists but SURVIVOR not found"
        fi
        conda deactivate
    else
        echo "❌ SURVIVOR - 未インストール"
    fi

    # Delly確認
    conda activate ngs_advanced2 2>/dev/null || true
    if command -v delly &> /dev/null; then
        echo "✅ Delly - ngs_advanced2"
    else
        echo "❌ Delly - 未インストール"
    fi
    conda deactivate 2>/dev/null || true

    # Smoove確認
    conda activate ngs_advanced2 2>/dev/null || true
    if command -v smoove &> /dev/null; then
        echo "✅ Smoove - ngs_advanced2"
    else
        echo "❌ Smoove - 未インストール"
    fi
    conda deactivate 2>/dev/null || true

    echo ""
    echo "--- リピート/Alu解析ツール ---"

    if conda env list | grep -q "^megane_env "; then
        echo "✅ MEGAnE環境 - megane_env"
    else
        echo "❌ MEGAnE環境 - 未インストール"
    fi

    if [ -d "${TOOLS_DIR}/MEGAnE" ]; then
        echo "✅ MEGAnEライブラリ - ${TOOLS_DIR}/MEGAnE"
        if [ -f "${TOOLS_DIR}/MEGAnE/1_indiv_call_genotype.py" ]; then
            echo "   → Alu/ME解析スクリプト利用可能"
        fi
    else
        echo "❌ MEGAnEライブラリ - 未インストール"
    fi

    if command -v RepeatMasker &> /dev/null; then
        echo "✅ RepeatMasker"
    else
        echo "❌ RepeatMasker - 未インストール"
    fi

    if [ -d "${TOOLS_DIR}/melt" ]; then
        echo "✅ MELT - ${TOOLS_DIR}/melt"
    else
        echo "❌ MELT - 未インストール (要ライセンス)"
    fi

    echo ""
    echo "--- フェージング解析ツール ---"

    if command -v whatshap &> /dev/null; then
        echo "✅ WhatsHap"
    else
        echo "❌ WhatsHap - 未インストール"
    fi

    if command -v shapeit4 &> /dev/null; then
        echo "✅ SHAPEIT4"
    else
        echo "❌ SHAPEIT4 - 未インストール"
    fi

    if command -v HAPCUT2 &> /dev/null; then
        echo "✅ HapCUT2"
    else
        echo "❌ HapCUT2 - 未インストール"
    fi

    echo ""
    echo "========================================================================"
}

###############################################################################
# 不足ツールのインストール
###############################################################################
install_missing_cnv_tools() {
    echo ""
    echo "========================================================================"
    echo "不足しているCNV解析ツールのインストール"
    echo "========================================================================"

    # xHMM
    if [ ! -d "${TOOLS_DIR}/xhmm" ]; then
        echo ">>> xHMM のインストール"
        cd "${TOOLS_DIR}"
        git clone https://github.com/statgen/xhmm.git
        cd xhmm
        make
        echo "  xHMM インストール完了: ${TOOLS_DIR}/xhmm/xhmm"
    fi

    # clinCNV
    if [ ! -d "${TOOLS_DIR}/clinCNV" ]; then
        echo ">>> clinCNV のインストール"
        cd "${TOOLS_DIR}"
        git clone https://github.com/imgag/ClinCNV.git clinCNV
        echo "  clinCNV インストール完了: ${TOOLS_DIR}/clinCNV"
        echo "  注意: Rパッケージのインストールが必要な場合があります"
        echo "  詳細: https://github.com/imgag/ClinCNV"
    fi
}

install_missing_sv_tools() {
    echo ""
    echo "========================================================================"
    echo "不足しているSV解析ツールのインストール"
    echo "========================================================================"

    # ngs_advanced2環境が存在しない場合は作成
    if ! conda env list | grep -q "^ngs_advanced2 "; then
        echo ">>> ngs_advanced2環境の作成"
        conda create -n ngs_advanced2 -y python=3.9
    fi

    conda activate ngs_advanced2

    # Delly
    if ! command -v delly &> /dev/null; then
        echo ">>> Delly のインストール"
        conda install -c bioconda -y delly
    fi

    # Smoove
    if ! command -v smoove &> /dev/null; then
        echo ">>> Smoove のインストール"
        conda install -c bioconda -y smoove
    fi

    # SURVIVOR (既にインストール済みの場合はスキップ)
    if ! command -v SURVIVOR &> /dev/null; then
        echo ">>> SURVIVOR のインストール"
        conda install -c bioconda -y survivor
    fi

    conda deactivate
}

install_missing_repeat_tools() {
    echo ""
    echo "========================================================================"
    echo "不足しているリピート解析ツールのインストール"
    echo "========================================================================"

    # RepeatMasker
    if ! command -v RepeatMasker &> /dev/null; then
        echo ">>> RepeatMasker のインストール"
        # 新しい環境を作成（依存関係の競合を避けるため）
        if ! conda env list | grep -q "^repeatmasker_env "; then
            conda create -n repeatmasker_env -y python=3.9
        fi
        conda activate repeatmasker_env
        conda install -c bioconda -y repeatmasker
        conda deactivate
        echo "  RepeatMasker インストール完了 (repeatmasker_env)"
    fi

    # MELT (ライセンス必要)
    if [ ! -d "${TOOLS_DIR}/melt" ]; then
        echo ">>> MELT ディレクトリ作成"
        mkdir -p "${TOOLS_DIR}/melt"
        echo "  注意: MELT は要ライセンス"
        echo "  ダウンロード: https://melt.igs.umaryland.edu/"
        echo "  手動ダウンロード後、${TOOLS_DIR}/melt に配置してください"
    fi

    # MEGAnE確認
    if [ ! -d "${TOOLS_DIR}/MEGAnE" ]; then
        echo ">>> MEGAnE のクローン"
        cd "${TOOLS_DIR}"
        git clone https://github.com/shohei-kojima/MEGAnE.git
        echo "  MEGAnE ライブラリ配置完了"
        echo "  注意: MEGAnEの実行にはDocker/Singularityコンテナ推奨"
    fi
}

install_missing_phasing_tools() {
    echo ""
    echo "========================================================================"
    echo "不足しているフェージング解析ツールのインストール"
    echo "========================================================================"

    # フェージング専用環境作成
    if ! conda env list | grep -q "^phasing_env "; then
        echo ">>> phasing_env環境の作成"
        conda create -n phasing_env -y python=3.9
    fi

    conda activate phasing_env

    # WhatsHap
    if ! command -v whatshap &> /dev/null; then
        echo ">>> WhatsHap のインストール"
        conda install -c bioconda -y whatshap
    fi

    # SHAPEIT4
    if ! command -v shapeit4 &> /dev/null; then
        echo ">>> SHAPEIT4 のインストール"
        conda install -c bioconda -y shapeit4
    fi

    # HapCUT2
    if ! command -v HAPCUT2 &> /dev/null; then
        echo ">>> HapCUT2 のインストール"
        conda install -c bioconda -y hapcut2
    fi

    conda deactivate
}

###############################################################################
# 全ツールの新規インストール
###############################################################################
install_all_tools() {
    echo "全ツールの新規インストールを開始します..."

    # 既存環境の確認
    echo "既存環境をスキップし、不足ツールのみインストールします"

    install_missing_cnv_tools
    install_missing_sv_tools
    install_missing_repeat_tools
    install_missing_phasing_tools
}

###############################################################################
# 環境設定ファイルの生成
###############################################################################
generate_env_config() {
    echo ""
    echo "========================================================================"
    echo "環境設定ファイルの生成"
    echo "========================================================================"

    CONFIG_FILE="${NGS_ROOT}/scripts/lib/structural_tools_env.sh"

    cat > "${CONFIG_FILE}" <<'EOF'
#!/bin/bash
###############################################################################
# structural_tools_env.sh
# 構造変異解析ツールの環境変数設定
#
# 使い方: source ${NGS_ROOT}/scripts/lib/structural_tools_env.sh
###############################################################################

# Conda初期化
source "$(conda info --base)/etc/profile.d/conda.sh"

# CNV解析ツール環境
export CNVKIT_ENV="CNVkit_env"
export GATK_CNV_ENV="gatk_cnv"
export EXCAVATOR2_ENV="excavator2_env"

# SV解析ツール環境
export MANTA_ENV="manta_env"
export SV_TOOLS_ENV="ngs_advanced2"  # Delly, Smoove, SURVIVOR

# リピート解析ツール環境
export MEGANE_ENV="megane_env"
export REPEATMASKER_ENV="repeatmasker_env"

# フェージング解析ツール環境
export PHASING_ENV="phasing_env"

# ツールディレクトリ
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"
export TOOLS_DIR="${NGS_ROOT}/tools"
export XHMM_BIN="${TOOLS_DIR}/xhmm/xhmm"
export CLINCNV_DIR="${TOOLS_DIR}/clinCNV"
export MEGANE_DIR="${TOOLS_DIR}/MEGAnE"
export MELT_DIR="${TOOLS_DIR}/melt"

# 各ツールの有効化関数
activate_cnvkit() {
    conda activate "${CNVKIT_ENV}"
    echo "CNVkit環境をアクティベート: ${CNVKIT_ENV}"
}

activate_gatk_cnv() {
    conda activate "${GATK_CNV_ENV}"
    echo "GATK CNV環境をアクティベート: ${GATK_CNV_ENV}"
}

activate_excavator2() {
    conda activate "${EXCAVATOR2_ENV}"
    echo "Excavator2環境をアクティベート: ${EXCAVATOR2_ENV}"
}

activate_manta() {
    conda activate "${MANTA_ENV}"
    echo "Manta環境をアクティベート: ${MANTA_ENV}"
}

activate_sv_tools() {
    conda activate "${SV_TOOLS_ENV}"
    echo "SV解析ツール環境をアクティベート: ${SV_TOOLS_ENV} (Delly, Smoove, SURVIVOR)"
}

activate_megane() {
    conda activate "${MEGANE_ENV}"
    echo "MEGAnE環境をアクティベート: ${MEGANE_ENV}"
}

activate_repeatmasker() {
    conda activate "${REPEATMASKER_ENV}"
    echo "RepeatMasker環境をアクティベート: ${REPEATMASKER_ENV}"
}

activate_phasing() {
    conda activate "${PHASING_ENV}"
    echo "フェージング解析環境をアクティベート: ${PHASING_ENV}"
}

# ツールのバージョン情報表示
show_tool_versions() {
    echo "=== 構造変異解析ツールバージョン ==="

    conda activate "${CNVKIT_ENV}" 2>/dev/null && cnvkit.py version 2>/dev/null && conda deactivate
    conda activate "${GATK_CNV_ENV}" 2>/dev/null && gatk --version 2>&1 | head -1 && conda deactivate
    conda activate "${MANTA_ENV}" 2>/dev/null && echo "Manta: installed" && conda deactivate
    conda activate "${SV_TOOLS_ENV}" 2>/dev/null && SURVIVOR 2>&1 | head -1 && conda deactivate

    if [ -f "${XHMM_BIN}" ]; then
        echo "xHMM: ${XHMM_BIN}"
    fi

    if [ -d "${MEGANE_DIR}" ]; then
        echo "MEGAnE: ${MEGANE_DIR}"
    fi
}
EOF

    chmod +x "${CONFIG_FILE}"
    echo "環境設定ファイル生成完了: ${CONFIG_FILE}"
}

###############################################################################
# メイン処理
###############################################################################

MODE="${1:-check}"

case "$MODE" in
    check)
        check_existing_envs
        echo ""
        echo "次のステップ:"
        echo "  不足ツールをインストール: $0 install-missing"
        echo "  全ツールを確認してインストール: $0 install-all"
        ;;

    install-missing)
        check_existing_envs
        echo ""
        echo "不足ツールのインストールを開始します..."
        read -p "続行しますか? (y/N): " -n 1 -r
        echo
        if [[ $REPLY =~ ^[Yy]$ ]]; then
            install_missing_cnv_tools
            install_missing_sv_tools
            install_missing_repeat_tools
            install_missing_phasing_tools
            generate_env_config
            echo ""
            echo "インストール完了"
            check_existing_envs
        fi
        ;;

    install-all)
        check_existing_envs
        echo ""
        echo "全ツールの確認とインストールを開始します..."
        read -p "続行しますか? (y/N): " -n 1 -r
        echo
        if [[ $REPLY =~ ^[Yy]$ ]]; then
            install_all_tools
            generate_env_config
            echo ""
            echo "インストール完了"
            check_existing_envs
        fi
        ;;

    *)
        echo "使い方: $0 [check|install-missing|install-all]"
        echo ""
        echo "  check           - 既存ツールの確認のみ"
        echo "  install-missing - 不足ツールのみインストール"
        echo "  install-all     - 全ツールの確認とインストール"
        exit 1
        ;;
esac

echo ""
echo "========================================================================"
echo "セットアップスクリプト完了"
echo "========================================================================"
echo ""
echo "環境設定の使用方法:"
echo "  source ${NGS_ROOT}/scripts/lib/structural_tools_env.sh"
echo "  activate_cnvkit      # CNVkit環境"
echo "  activate_gatk_cnv    # GATK CNV環境"
echo "  activate_manta       # Manta環境"
echo "  activate_sv_tools    # Delly/Smoove/SURVIVOR環境"
echo "  activate_megane      # MEGAnE環境"
echo "  activate_phasing     # フェージング環境"
echo ""
echo "次のステップ:"
echo "  1. structural_common.sh ライブラリの作成"
echo "  2. 各解析スクリプトの実装"
echo "  3. 統合パイプラインの構築"
echo "========================================================================"
