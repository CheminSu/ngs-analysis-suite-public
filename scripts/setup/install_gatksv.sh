#!/bin/bash
#===============================================================================
# GATK-SV (single-sample mode) セットアップ
#
# GATK-SV (Collins et al. Nature 2020; gnomAD-SV基盤) は本来コホート前提の
# WDL/Cromwellパイプライン。単検体運用は GATKSVPipelineSingleSample WDL を
# Cromwell + Docker で回す。**重量級**: 初回実行で数十のDockerイメージ取得 +
# リファレンスバンドル (~GB) が必要。
#
# 本スクリプトが行うこと:
#   1. broadinstitute/gatk-sv リポジトリ clone
#   2. Cromwell jar のダウンロード
#   3. 単検体実行のための入力テンプレート生成
# 実行本体は scripts/run_gatksv_single.sh (要 Docker + 入力設定完了)
#===============================================================================
set -uo pipefail
TOOLS_DIR="${TOOLS_DIR:-/home/user/NGS/tools}"
GATKSV_DIR="$TOOLS_DIR/gatk-sv"
CROMWELL_VER=86
CROMWELL_JAR="$TOOLS_DIR/cromwell/cromwell-${CROMWELL_VER}.jar"

echo "=== GATK-SV setup ==="
if [[ ! -d "$GATKSV_DIR/.git" ]]; then
    git clone --depth 1 https://github.com/broadinstitute/gatk-sv.git "$GATKSV_DIR" || exit 1
else
    (cd "$GATKSV_DIR" && git pull --ff-only) || true
fi
ls "$GATKSV_DIR/wdl/GATKSVPipelineSingleSample.wdl" >/dev/null 2>&1 && echo "WDL: OK" || echo "WARN: SingleSample WDL が見つからない (リポ構成変更?)"

mkdir -p "$(dirname "$CROMWELL_JAR")"
if [[ ! -f "$CROMWELL_JAR" ]]; then
    wget -q "https://github.com/broadinstitute/cromwell/releases/download/${CROMWELL_VER}/cromwell-${CROMWELL_VER}.jar" \
        -O "$CROMWELL_JAR" || { echo "FAIL: cromwell download"; exit 1; }
fi
echo "Cromwell: $CROMWELL_JAR ($(du -h "$CROMWELL_JAR" | cut -f1))"

cat > "$GATKSV_DIR/single_sample_inputs.README.md" <<'EOF'
# GATK-SV 単検体実行の残り設定 (手動)

1. Docker が必要 (数十イメージを初回pull)
2. リファレンスバンドル: gatk-sv の inputs テンプレート
   (`inputs/templates/test/GATKSVPipelineSingleSample/*.json`) を基に、
   GRCh38リファレンス・PoNリソースのローカルパスを設定
3. 実行: scripts/run_gatksv_single.sh <BAM> <SAMPLE> <OUTDIR>
   (内部で cromwell run wdl/GATKSVPipelineSingleSample.wdl -i inputs.json)

注意: WGS専用・実行数時間〜。WESには適用しない。
単家系WGSの実用構成としては Manta+DELLY+GRIDSS2+CNVpytor の
アンサンブル (設計書§4) を第一選択とし、GATK-SVはコホートが
組めるようになった時点で本領を発揮する。
EOF
echo "=== GATK-SV setup: DONE (実行前に single_sample_inputs.README.md の手動設定が必要) ==="
