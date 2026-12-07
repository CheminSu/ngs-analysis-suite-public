#!/bin/bash
# ML-ExonCNV インストール (エクソン単位ML CNVコーラー)
#
# ⚠ ライセンス: CC BY-NC 4.0 (非商用限定)。臨床検査等の商用利用・SaaS展開は
#   開発元 (yshbioinfo@126.com) との別途契約が必要。研究利用の範囲で導入する。
#
# 運用形態: Docker前提のワークフロー (control-build → CNV_calling)。
#   1. control-build: 正常コントロールBAM群からコントロールを構築
#   2. CNV_calling: 入力表 (samplename / XX-XY / BAM / VCF) でコール
# 詳細: https://github.com/chigenelaby/ML-ExonCNV
set -uo pipefail
TOOLS_DIR="${TOOLS_DIR:-/home/user/NGS/tools}"
DIR="$TOOLS_DIR/ML-ExonCNV"
if [[ ! -d "$DIR/.git" ]]; then
    git clone https://github.com/chigenelaby/ML-ExonCNV.git "$DIR" || exit 1
else
    (cd "$DIR" && git pull --ff-only) || true
fi
echo "cloned: $DIR"
echo ""
echo "次の手順 (手動):"
echo "  1. README.md に従い Docker イメージ or 依存導入"
echo "  2. Nanbyomeコントロール13検体BAMで control-build を実行"
echo "  3. RUN_MLEXONCNV=true + 入力表を用意して実行 (Step 12i は現状ガイド表示のみ)"
echo "  ⚠ 非商用ライセンス — 商用利用前に必ず契約を確認"
