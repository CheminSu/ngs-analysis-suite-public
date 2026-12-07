#!/bin/bash
#===============================================================================
# NGS Analysis Suite - Launcher Script (v6 Unified)
# 統合NGS解析スイートのランチャー
#
# 使用方法:
#   ./launch_ngs_suite.sh           # メインランチャーを起動
#   ./launch_ngs_suite.sh v6        # NGS Pipeline v6 GUI (推奨)
#   ./launch_ngs_suite.sh trio      # Trio Pipeline v6 を直接起動
#   ./launch_ngs_suite.sh singleton # Singleton Pipeline v6 を直接起動
#   ./launch_ngs_suite.sh sv        # SV解析GUIを直接起動
#   ./launch_ngs_suite.sh cnv       # CNV解析GUIを直接起動
#   ./launch_ngs_suite.sh repeat    # Repeat/ME解析GUIを直接起動
#   ./launch_ngs_suite.sh family    # Family解析GUIを直接起動
#   ./launch_ngs_suite.sh ped       # PED Creatorを直接起動
#   ./launch_ngs_suite.sh settings  # 設定ダイアログを直接起動
#
# 更新: 2026-01-11 (v6統合、ngs_pipeline_gui.py使用)
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GUI_DIR="$SCRIPT_DIR"

# Conda環境をアクティベート（PyQt5がインストールされている環境）
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate base 2>/dev/null || true
fi

# 起動するGUIを決定
case "${1:-launcher}" in
    launcher|main|"")
        # 起動時の更新チェック（通知のみ・非破壊）。新しいタグがあれば知らせる。
        # 更新は「GitHub同期」カードから明示的に実行する。NGS_SYNC_NO_CHECK=1 で無効化。
        REPO_DIR="${NGS_REPO_DIR:-$HOME/ngs-analysis-suite}"
        if [ -z "${NGS_SYNC_NO_CHECK:-}" ] && [ -d "$REPO_DIR/.git" ] && command -v git >/dev/null 2>&1; then
            ( git -C "$REPO_DIR" fetch --tags --quiet 2>/dev/null
              CUR=$(git -C "$REPO_DIR" describe --tags --always 2>/dev/null)
              LATEST=$(git -C "$REPO_DIR" tag --sort=-v:refname 2>/dev/null | head -1)
              if [ -n "$LATEST" ] && [ "$CUR" != "$LATEST" ] && ! printf '%s' "$CUR" | grep -q "^${LATEST}-"; then
                  echo "──────────────────────────────────────────────"
                  echo "  🔔 新しいバージョンがあります: $LATEST  (現在: $CUR)"
                  echo "     ランチャの「GitHub同期」カードから更新できます。"
                  echo "──────────────────────────────────────────────"
              fi ) &
        fi
        echo "Starting NGS Analysis Suite Launcher..."
        python3 "$GUI_DIR/ngs_launcher.py"
        ;;
    advanced|dev_transcriptome)
        echo "Starting Advanced Analysis (Age/Tissue/Isoform-aware annotation) GUI..."
        python3 "$GUI_DIR/advanced_analysis_gui.py" "${2:-}"
        ;;
    v6|pipeline|trio|singleton)
        echo "Starting NGS Pipeline v6 GUI (Trio/Singleton)..."
        echo "  - v6 optimized pipeline"
        echo "  - Hardware & Settings tab included"
        python3 "$GUI_DIR/ngs_pipeline_gui.py"
        ;;
    sv|structural)
        echo "Starting SV Analysis GUI..."
        python3 "$GUI_DIR/sv_analysis_gui.py"
        ;;
    cnv|copy)
        echo "Starting CNV Analysis GUI..."
        python3 "$GUI_DIR/cnv_analysis_gui.py"
        ;;
    repeat|me|expansion)
        echo "Starting Repeat/ME Analysis GUI..."
        python3 "$GUI_DIR/repeat_me_gui.py"
        ;;
    family|relatedness)
        echo "Starting Family Analysis GUI..."
        python3 "$GUI_DIR/family_analysis_gui.py"
        ;;
    ped|pedigree)
        echo "Starting PED Creator GUI..."
        python3 "$GUI_DIR/ped_creator_gui.py"
        ;;
    result|summary|results)
        echo "Starting Result Summary GUI..."
        echo "  - ClinVar P/LP TOP 10"
        echo "  - High Damage Variants TOP 10"
        echo "  - SpliceAI High Impact TOP 10"
        echo "  - Exomiser Gene Prioritization TOP 10"
        python3 "$GUI_DIR/result_summary_gui.py"
        ;;
    settings|config|env)
        echo "Starting Environment Settings..."
        python3 "$GUI_DIR/env_settings_dialog.py"
        ;;
    tools|ngs)
        echo "Starting NGS Tools GUI..."
        python3 "$GUI_DIR/ngs_tools_gui.py"
        ;;
    sync|update|repo)
        echo "Starting GitHub <-> Local Sync GUI..."
        python3 "$GUI_DIR/repo_sync_gui.py"
        ;;
    help|--help|-h)
        cat << 'HELP'
NGS Analysis Suite - Launcher (v6 Unified)

Usage: ./launch_ngs_suite.sh [tool]

Available tools:
  launcher, main    - Main launcher (default)
  v6, pipeline      - NGS Pipeline v6 GUI (推奨: Trio/Singleton統合)
  trio              - → v6 GUI (Trio mode)
  singleton         - → v6 GUI (Singleton mode)
  sv, structural    - SV Analysis GUI (Manta/Delly/SURVIVOR)
  cnv, copy         - CNV Analysis GUI (CNVkit/GATK gCNV)
  repeat, me        - Repeat/ME Analysis GUI (ExpansionHunter/MEGAnE)
  family            - Family Analysis GUI (Somalier/Peddy)
  ped, pedigree     - PED File Creator
  result, summary   - Result Summary GUI (ClinVar/Damage/Exomiser TOP10)
  settings, config  - Environment Settings
  tools, ngs        - NGS Tools GUI (combined tools)
  sync, update      - GitHub <-> Local Sync GUI (git pull → repoをローカルへ反映)
  advanced          - Advanced Analysis GUI (発達時期×組織×isoform 対応アノテーション) [results_dir]

Pipeline v6 Features:
  - DeepVariant + GATK HaplotypeCaller (GPU accelerated)
  - VEP + dbNSFP + SpliceAI + HGMD annotation
  - Slivar inheritance filtering
  - Exomiser phenotype analysis
  - Hardware auto-detection & recommended settings
  - Step 1-13 detailed descriptions

Examples:
  ./launch_ngs_suite.sh              # Open main launcher
  ./launch_ngs_suite.sh v6           # Open NGS Pipeline v6 (recommended)
  ./launch_ngs_suite.sh trio         # Same as v6
  ./launch_ngs_suite.sh sv           # Open SV Analysis directly

HELP
        ;;
    *)
        echo "Unknown tool: $1"
        echo "Run with --help for available options"
        exit 1
        ;;
esac
