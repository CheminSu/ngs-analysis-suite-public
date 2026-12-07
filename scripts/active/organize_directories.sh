#!/bin/bash
###############################################################################
# organize_directories.sh
# NGSディレクトリ整理スクリプト
#
# 目的: 散在したファイル・ディレクトリを整理し、構造を明確化
#       サンプルとプロジェクトは projects/ に統合
###############################################################################

set -e

NGS_ROOT="/home/user/NGS"
BACKUP_ROOT="$NGS_ROOT/archive"
TIMESTAMP=$(date +%Y%m%d_%H%M%S)

echo "========================================================================"
echo "NGSディレクトリ整理 開始"
echo "開始時刻: $(date)"
echo "========================================================================"
echo ""

# バックアップディレクトリ作成
mkdir -p "$BACKUP_ROOT"
mkdir -p "$NGS_ROOT/projects"  # プロジェクト・サンプル統合ディレクトリ

###############################################################################
# 1. ルートディレクトリの不要ファイルを整理
###############################################################################
echo "[1/6] ルートディレクトリの整理..."

# ODSファイルをarchiveへ
if [ -f "$NGS_ROOT/最終盤_PRF1.ods" ]; then
    echo "  - 最終盤_PRF1.ods → archive/"
    mv "$NGS_ROOT/最終盤_PRF1.ods" "$BACKUP_ROOT/"
fi

# TSVファイルをarchiveへ
if [ -f "$NGS_ROOT/extracted_fields.tsv" ]; then
    echo "  - extracted_fields.tsv → archive/"
    mv "$NGS_ROOT/extracted_fields.tsv" "$BACKUP_ROOT/"
fi

if [ -f "$NGS_ROOT/tsv" ]; then
    echo "  - tsv → archive/"
    mv "$NGS_ROOT/tsv" "$BACKUP_ROOT/"
fi

echo "  ✅ ルートディレクトリ整理完了"
echo ""

###############################################################################
# 2. プロジェクトディレクトリを projects/ へ移動
###############################################################################
echo "[2/6] プロジェクト・サンプルディレクトリの整理..."

# 日付ベースのプロジェクト
for project_dir in "$NGS_ROOT"/202510*; do
    if [ -d "$project_dir" ]; then
        project_name=$(basename "$project_dir")
        echo "  - $project_name → projects/"
        mv "$project_dir" "$NGS_ROOT/projects/"
    fi
done

# project0054
if [ -d "$NGS_ROOT/project0054" ]; then
    echo "  - project0054 → projects/"
    mv "$NGS_ROOT/project0054" "$NGS_ROOT/projects/"
fi

echo "  ✅ プロジェクトディレクトリ整理完了"
echo ""

###############################################################################
# 3. 古い解析結果を archive へ移動
###############################################################################
echo "[3/6] 古い解析結果の整理..."

# analysis_024, 025, 026 は古いため archive へ
for analysis_dir in "$NGS_ROOT"/analysis_02*; do
    if [ -d "$analysis_dir" ]; then
        analysis_name=$(basename "$analysis_dir")
        echo "  - $analysis_name → archive/"
        mv "$analysis_dir" "$BACKUP_ROOT/"
    fi
done

# GenQA_fastq も archive へ
if [ -d "$NGS_ROOT/GenQA_fastq" ]; then
    echo "  - GenQA_fastq → archive/"
    mv "$NGS_ROOT/GenQA_fastq" "$BACKUP_ROOT/"
fi

# input_deepvariant, output_deepvariant は tools/ へ統合
if [ -d "$NGS_ROOT/input_deepvariant" ]; then
    echo "  - input_deepvariant → tools/deepvariant/"
    mkdir -p "$NGS_ROOT/tools/deepvariant/input"
    mv "$NGS_ROOT/input_deepvariant"/* "$NGS_ROOT/tools/deepvariant/input/" 2>/dev/null || true
    rmdir "$NGS_ROOT/input_deepvariant" 2>/dev/null || true
fi

if [ -d "$NGS_ROOT/output_deepvariant" ]; then
    echo "  - output_deepvariant → tools/deepvariant/"
    mkdir -p "$NGS_ROOT/tools/deepvariant/output"
    mv "$NGS_ROOT/output_deepvariant"/* "$NGS_ROOT/tools/deepvariant/output/" 2>/dev/null || true
    rmdir "$NGS_ROOT/output_deepvariant" 2>/dev/null || true
fi

# gvcf は work/ へ
if [ -d "$NGS_ROOT/gvcf" ]; then
    echo "  - gvcf → work/gvcf/"
    mkdir -p "$NGS_ROOT/work/gvcf"
    mv "$NGS_ROOT/gvcf"/* "$NGS_ROOT/work/gvcf/" 2>/dev/null || true
    rmdir "$NGS_ROOT/gvcf" 2>/dev/null || true
fi

echo "  ✅ 古い解析結果整理完了"
echo ""

###############################################################################
# 4. tools/ ディレクトリの整理 - サンプルを projects/ へ
###############################################################################
echo "[4/6] tools/ ディレクトリの整理..."

# analysis_* ディレクトリは projects/ へ移動
for analysis_dir in "$NGS_ROOT/tools"/analysis_*; do
    if [ -d "$analysis_dir" ]; then
        sample_name=$(basename "$analysis_dir" | sed 's/^analysis_//')
        echo "  - $(basename $analysis_dir) → projects/$sample_name/"
        mkdir -p "$NGS_ROOT/projects/$sample_name"
        mv "$analysis_dir" "$NGS_ROOT/projects/$sample_name/analysis"
    fi
done

# *_analysis_* ディレクトリも projects/ へ
for analysis_dir in "$NGS_ROOT/tools"/*_analysis_*; do
    if [ -d "$analysis_dir" ]; then
        dir_name=$(basename "$analysis_dir")
        # aneuploidy_analysis_2025GEXO_01a -> projects/2025GEXO_01a/aneuploidy/
        if [[ "$dir_name" =~ (.+)_analysis_(.+) ]]; then
            analysis_type="${BASH_REMATCH[1]}"
            sample_name="${BASH_REMATCH[2]}"
            echo "  - $dir_name → projects/$sample_name/$analysis_type/"
            mkdir -p "$NGS_ROOT/projects/$sample_name/$analysis_type"
            mv "$analysis_dir" "$NGS_ROOT/projects/$sample_name/$analysis_type/results"
        fi
    fi
done

# comprehensive_analysis_* も projects/ へ
for comp_dir in "$NGS_ROOT/tools"/comprehensive_analysis_*; do
    if [ -d "$comp_dir" ]; then
        sample_name=$(basename "$comp_dir" | sed 's/^comprehensive_analysis_//')
        echo "  - $(basename $comp_dir) → projects/$sample_name/comprehensive/"
        mkdir -p "$NGS_ROOT/projects/$sample_name"
        mv "$comp_dir" "$NGS_ROOT/projects/$sample_name/comprehensive"
    fi
done

# parallel_analysis_logs_* も projects/ へ
for log_dir in "$NGS_ROOT/tools"/parallel_analysis_logs_*; do
    if [ -d "$log_dir" ]; then
        sample_name=$(basename "$log_dir" | sed 's/^parallel_analysis_logs_//')
        echo "  - $(basename $log_dir) → projects/$sample_name/logs/"
        mkdir -p "$NGS_ROOT/projects/$sample_name/logs"
        mv "$log_dir"/* "$NGS_ROOT/projects/$sample_name/logs/" 2>/dev/null || true
        rmdir "$log_dir" 2>/dev/null || true
    fi
done

# deprecated ディレクトリは archive へ
if [ -d "$NGS_ROOT/tools/deprecated" ]; then
    echo "  - tools/deprecated → archive/"
    mv "$NGS_ROOT/tools/deprecated" "$BACKUP_ROOT/tools_deprecated_$TIMESTAMP"
fi

# test_data, tests は archive へ
for test_dir in "$NGS_ROOT/tools"/test*; do
    if [ -d "$test_dir" ]; then
        echo "  - $(basename $test_dir) → archive/"
        mv "$test_dir" "$BACKUP_ROOT/"
    fi
done

echo "  ✅ tools/ ディレクトリ整理完了"
echo ""

###############################################################################
# 5. results/ ディレクトリを projects/ へ統合
###############################################################################
echo "[5/6] results/ ディレクトリの統合..."

if [ -d "$NGS_ROOT/results/2025GEXO_01a" ]; then
    echo "  - results/2025GEXO_01a → projects/2025GEXO_01a/results/"
    mkdir -p "$NGS_ROOT/projects/2025GEXO_01a/results"
    mv "$NGS_ROOT/results/2025GEXO_01a"/* "$NGS_ROOT/projects/2025GEXO_01a/results/" 2>/dev/null || true
    rmdir "$NGS_ROOT/results/2025GEXO_01a" 2>/dev/null || true
fi

# gvcf があれば work/ へ
if [ -d "$NGS_ROOT/results/gvcf" ]; then
    mkdir -p "$NGS_ROOT/work/gvcf"
    mv "$NGS_ROOT/results/gvcf"/* "$NGS_ROOT/work/gvcf/" 2>/dev/null || true
    rmdir "$NGS_ROOT/results/gvcf" 2>/dev/null || true
fi

# results/ が空になったら削除
rmdir "$NGS_ROOT/results" 2>/dev/null || true

echo "  ✅ results/ 統合完了"
echo ""

###############################################################################
# 6. ログファイルの整理
###############################################################################
echo "[6/6] ログファイルの整理..."

# 古いログをアーカイブ
mkdir -p "$NGS_ROOT/logs/archive"

# 30日以上古いログをアーカイブ
find "$NGS_ROOT/logs" -maxdepth 1 -type f -name "*.log" -mtime +30 -exec mv {} "$NGS_ROOT/logs/archive/" \; 2>/dev/null || true

# tools/logs も整理
if [ -d "$NGS_ROOT/tools/logs" ]; then
    find "$NGS_ROOT/tools/logs" -maxdepth 1 -type f -name "*.log" -mtime +30 -exec mv {} "$NGS_ROOT/logs/archive/" \; 2>/dev/null || true
fi

echo "  ✅ ログファイル整理完了"
echo ""

###############################################################################
# 整理後のディレクトリ構造を表示
###############################################################################
echo "========================================================================"
echo "整理完了！新しいディレクトリ構造:"
echo "========================================================================"
echo ""
echo "$NGS_ROOT/"
echo "├── work/          # 作業用ディレクトリ (reference, annotation, gvcf等)"
echo "├── tools/         # ツール類 (deepvariant, ensembl-vep, bin, lib等)"
echo "├── scripts/       # スクリプト"
echo "├── docs/          # ドキュメント"
echo "├── logs/          # ログファイル"
echo "├── projects/      # プロジェクト・サンプル統合ディレクトリ"
echo "│   ├── 2025GEXO_01a/      # サンプル"
echo "│   │   ├── analysis/      # メイン解析"
echo "│   │   ├── comprehensive/ # 統合解析"
echo "│   │   ├── cnv/           # CNV解析"
echo "│   │   ├── aneuploidy/    # 異数性"
echo "│   │   ├── mtdna/         # mtDNA"
echo "│   │   ├── results/       # SV/MEI/STR結果"
echo "│   │   └── logs/          # ログ"
echo "│   ├── 20251021/          # プロジェクト"
echo "│   ├── 20251030/          # プロジェクト"
echo "│   └── project0054/       # プロジェクト"
echo "├── analysis/      # 進行中の解析"
echo "├── archive/       # アーカイブ (古いファイル・解析結果)"
echo "└── data/          # データファイル"
echo ""
echo "========================================================================"
echo "終了時刻: $(date)"
echo "========================================================================"

# サイズ確認
echo ""
echo "主要ディレクトリのサイズ:"
du -sh "$NGS_ROOT"/{work,tools,projects,analysis,archive,logs,data} 2>/dev/null | sort -h

exit 0
