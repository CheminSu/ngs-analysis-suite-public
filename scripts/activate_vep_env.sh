#!/bin/bash
#############################################################################
# VEP Environment Activation Helper
#
# Source this script to activate the VEP environment
# Usage: source scripts/activate_vep_env.sh
#############################################################################

if [ -n "$BASH_VERSION" ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate vep_full_env

    echo "=========================================="
    echo "VEP環境がアクティベートされました"
    echo "=========================================="
    echo ""
    echo "環境詳細:"
    echo "  環境名: $CONDA_DEFAULT_ENV"
    echo "  Perl: $(which perl)"
    echo "  Perlバージョン: $(perl -v | grep 'This is perl' | head -1 | sed 's/This is perl //')"
    echo "  VEP: /home/user/NGS/tools/ensembl-vep/vep"
    echo ""
    echo "利用可能なコマンド:"
    echo "  - VEPの実行:"
    echo "    perl /home/user/NGS/tools/ensembl-vep/vep --help"
    echo ""
    echo "  - プラグインのテスト:"
    echo "    bash scripts/test_vep_plugins.sh"
    echo ""
    echo "  - 包括的アノテーション（作成予定）:"
    echo "    bash scripts/run_vep_ultimate.sh input.vcf output.txt"
    echo ""
    echo "インストール済みPerlモジュール:"
    perl -MText::CSV -e 'print "  ✓ Text::CSV\n"' 2>/dev/null || echo "  ✗ Text::CSV"
    perl -MGD -e 'print "  ✓ GD\n"' 2>/dev/null || echo "  ✗ GD"
    perl -MDBI -e 'print "  ✓ DBI\n"' 2>/dev/null || echo "  ✗ DBI"
    perl -MBio::Root::Version -e 'print "  ✓ BioPerl\n"' 2>/dev/null || echo "  ✗ BioPerl"
    perl -MXML::LibXML -e 'print "  ✓ XML::LibXML\n"' 2>/dev/null || echo "  ✗ XML::LibXML"
    echo ""
    echo "ドキュメント:"
    echo "  - VEP_SETUP_COMPLETE_GUIDE.md - 完全セットアップガイド"
    echo "  - INSTALLATION_SUMMARY.md - インストールサマリー"
    echo "  - notes_vep_plugin_failures.md - プラグイン失敗原因と対応策"
    echo ""

elif [ -n "$ZSH_VERSION" ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate vep_full_env
    echo "VEP環境がアクティベートされました (zsh)"
else
    echo "Unknown shell. 手動でアクティベートしてください:"
    echo "  conda activate vep_full_env"
fi
