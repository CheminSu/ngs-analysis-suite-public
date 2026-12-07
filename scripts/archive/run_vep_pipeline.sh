#!/usr/bin/env bash
###############################################################################
# VEP統合アノテーションパイプライン
# Research版とClinical版の両方に対応
#
# 使い方:
#   ./run_vep_pipeline.sh -i input.vcf.gz -o output_prefix -m research
#
# オプション:
#   -i  入力VCFファイル (必須)
#   -o  出力プレフィックス (必須)
#   -m  モード: research / clinical / both (デフォルト: research)
#   -g  GOアノテーションをスキップ
#   -f  フィルタリングをスキップ
#   -h  ヘルプ表示
###############################################################################

set -Eeuo pipefail

# スクリプトディレクトリ
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# デフォルト設定
MODE="research"
SKIP_GO=false
SKIP_FILTER=false
INPUT_VCF=""
OUTPUT_PREFIX=""

# ヘルプ表示
show_help() {
  cat << EOF
VEP統合アノテーションパイプライン

使い方:
  $0 -i <input.vcf.gz> -o <output_prefix> [options]

必須オプション:
  -i FILE    入力VCFファイル
  -o PREFIX  出力プレフィックス

オプション:
  -m MODE    モード: research / clinical / both (デフォルト: research)
  -g         GOアノテーションをスキップ
  -f         フィルタリングをスキップ
  -h         このヘルプを表示

モード:
  research  - 詳細アノテーション (150+フィールド)
  clinical  - 必要最低限 (30-40フィールド)
  both      - 両方実行

出力ファイル:
  <prefix>.{research|clinical}.vcf.gz        - アノテーション済みVCF
  <prefix>.{research|clinical}.tsv           - 整理済みTSV (Excel用)
  <prefix>.{research|clinical}.pathogenic.tsv - Pathogenic変異のみ
  <prefix>.{research|clinical}.g2p.tsv       - G2P変異のみ
  <prefix>.{research|clinical}.go.tsv        - GO追加版

例:
  # Research版で全解析
  $0 -i input.vcf.gz -o sample01 -m research

  # Clinical版で全解析
  $0 -i input.vcf.gz -o sample01 -m clinical

  # 両方実行
  $0 -i input.vcf.gz -o sample01 -m both

  # GOアノテーションをスキップ
  $0 -i input.vcf.gz -o sample01 -m research -g

EOF
  exit 0
}

# オプション解析
while getopts "i:o:m:gfh" opt; do
  case $opt in
    i) INPUT_VCF="$OPTARG" ;;
    o) OUTPUT_PREFIX="$OPTARG" ;;
    m) MODE="$OPTARG" ;;
    g) SKIP_GO=true ;;
    f) SKIP_FILTER=true ;;
    h) show_help ;;
    *) show_help ;;
  esac
done

# 必須パラメータチェック
if [ -z "$INPUT_VCF" ] || [ -z "$OUTPUT_PREFIX" ]; then
  echo "ERROR: -i and -o are required"
  show_help
fi

if [ ! -f "$INPUT_VCF" ]; then
  echo "ERROR: Input VCF not found: $INPUT_VCF"
  exit 1
fi

# モード確認
if [[ ! "$MODE" =~ ^(research|clinical|both)$ ]]; then
  echo "ERROR: Invalid mode: $MODE"
  echo "Must be: research, clinical, or both"
  exit 1
fi

# ログ関数
log_step() {
  echo ""
  echo "============================================================"
  echo "$1"
  echo "============================================================"
}

# パイプライン実行関数
run_pipeline() {
  local mode=$1
  local input_vcf=$2
  local prefix=$3

  log_step "Starting $mode pipeline for: $(basename $input_vcf)"

  # ステップ1: VEPアノテーション
  log_step "Step 1: VEP Annotation ($mode mode)"
  if [ "$mode" == "research" ]; then
    bash "$SCRIPT_DIR/run_vep_research.sh" "$input_vcf" "$prefix"
    VCF_OUTPUT="${prefix}.research.vcf.gz"
  else
    bash "$SCRIPT_DIR/run_vep_clinical.sh" "$input_vcf" "$prefix"
    VCF_OUTPUT="${prefix}.clinical.vcf.gz"
  fi

  if [ ! -f "$VCF_OUTPUT" ]; then
    echo "ERROR: VEP annotation failed"
    return 1
  fi

  # ステップ2: TSV変換 + カラム整理
  log_step "Step 2: Convert to TSV and reorganize columns"
  TSV_OUTPUT="${prefix}.${mode}.tsv"

  python3 "$SCRIPT_DIR/convert_to_tsv.py" -i "$VCF_OUTPUT" -o "$TSV_OUTPUT" -m "$mode"

  if [ ! -f "$TSV_OUTPUT" ]; then
    echo "ERROR: TSV conversion failed"
    return 1
  fi

  # ステップ3: フィルタリング
  if [ "$SKIP_FILTER" = false ]; then
    log_step "Step 3: Filter variants"

    # Pathogenic変異
    PATHOGENIC_TSV="${prefix}.${mode}.pathogenic.tsv"
    python3 "$SCRIPT_DIR/filter_variants.py" -i "$TSV_OUTPUT" -o "$PATHOGENIC_TSV" -t pathogenic || true

    # G2P変異
    G2P_TSV="${prefix}.${mode}.g2p.tsv"
    python3 "$SCRIPT_DIR/filter_variants.py" -i "$TSV_OUTPUT" -o "$G2P_TSV" -t g2p || true
  else
    echo "Skipping filtering (--skip-filter)"
  fi

  # ステップ4: GO追加アノテーション
  if [ "$SKIP_GO" = false ]; then
    log_step "Step 4: Add GO annotations (online mode)"

    # メインTSVにGO追加
    GO_TSV="${prefix}.${mode}.go.tsv"
    bash "$SCRIPT_DIR/annotate_go_online.sh" "$TSV_OUTPUT" "$GO_TSV"

    # Pathogenic TSVにGO追加 (存在する場合)
    if [ -f "$PATHOGENIC_TSV" ]; then
      PATHOGENIC_GO_TSV="${prefix}.${mode}.pathogenic.go.tsv"
      bash "$SCRIPT_DIR/annotate_go_online.sh" "$PATHOGENIC_TSV" "$PATHOGENIC_GO_TSV"
    fi

    # G2P TSVにGO追加 (存在する場合)
    if [ -f "$G2P_TSV" ]; then
      G2P_GO_TSV="${prefix}.${mode}.g2p.go.tsv"
      bash "$SCRIPT_DIR/annotate_go_online.sh" "$G2P_TSV" "$G2P_GO_TSV"
    fi
  else
    echo "Skipping GO annotation (--skip-go)"
  fi

  log_step "$mode Pipeline Complete!"
  echo "Output files:"
  echo "  VCF:        $VCF_OUTPUT"
  echo "  TSV:        $TSV_OUTPUT"
  if [ "$SKIP_FILTER" = false ]; then
    echo "  Pathogenic: $PATHOGENIC_TSV"
    echo "  G2P:        $G2P_TSV"
  fi
  if [ "$SKIP_GO" = false ]; then
    echo "  With GO:    $GO_TSV"
  fi
  echo ""
}

# メイン処理
log_step "VEP統合アノテーションパイプライン"
echo "Input VCF:       $INPUT_VCF"
echo "Output prefix:   $OUTPUT_PREFIX"
echo "Mode:            $MODE"
echo "Skip GO:         $SKIP_GO"
echo "Skip filtering:  $SKIP_FILTER"
echo ""

START_TIME=$(date +%s)

# モードに応じて実行
if [ "$MODE" == "both" ]; then
  run_pipeline "research" "$INPUT_VCF" "$OUTPUT_PREFIX"
  run_pipeline "clinical" "$INPUT_VCF" "$OUTPUT_PREFIX"
else
  run_pipeline "$MODE" "$INPUT_VCF" "$OUTPUT_PREFIX"
fi

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

log_step "All Done!"
echo "Total time: $((ELAPSED / 60)) minutes $((ELAPSED % 60)) seconds"
echo ""
