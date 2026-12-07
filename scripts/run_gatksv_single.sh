#!/bin/bash
#===============================================================================
# run_gatksv_single.sh — GATK-SV 単検体モード実行ラッパー (WGS専用)
#
# 前提: scripts/setup/install_gatksv.sh 実行済み + Docker + inputs JSON設定済み
#   inputs テンプレート: $GATKSV_DIR/inputs/templates/test/GATKSVPipelineSingleSample/
#   を基にローカルパスを設定した JSON を用意し GATKSV_INPUTS_JSON で指定する。
#
# 使い方:
#   GATKSV_INPUTS_JSON=/path/inputs.json run_gatksv_single.sh <BAM> <SAMPLE> <OUTDIR>
#===============================================================================
set -uo pipefail
BAM="$1"; SAMPLE="$2"; OUTDIR="$3"
GATKSV_DIR="${GATKSV_DIR:-/home/user/NGS/tools/gatk-sv}"
CROMWELL_JAR="${CROMWELL_JAR:-/home/user/NGS/tools/cromwell/cromwell-86.jar}"
WDL="$GATKSV_DIR/wdl/GATKSVPipelineSingleSample.wdl"

[[ -f "$WDL" ]] || { echo "ERROR: GATK-SV WDL無し — install_gatksv.sh を実行"; exit 1; }
[[ -f "$CROMWELL_JAR" ]] || { echo "ERROR: Cromwell無し — install_gatksv.sh を実行"; exit 1; }
command -v docker >/dev/null || { echo "ERROR: Docker が必要 (GATK-SVは数十のDockerイメージで動作)"; exit 1; }
[[ -n "${GATKSV_INPUTS_JSON:-}" && -f "${GATKSV_INPUTS_JSON:-}" ]] || {
    echo "ERROR: GATKSV_INPUTS_JSON 未設定。"
    echo "  $GATKSV_DIR/inputs/templates/test/GATKSVPipelineSingleSample/ を基に"
    echo "  リファレンスバンドルのローカルパスを設定した inputs JSON を作成し、"
    echo "  bam_or_cram_file / sample_id を差し替えて指定してください。"
    echo "  詳細: $GATKSV_DIR/single_sample_inputs.README.md"
    exit 1
}

mkdir -p "$OUTDIR"
# 入力JSONに BAM/サンプルIDを注入
python3 - "$GATKSV_INPUTS_JSON" "$BAM" "$SAMPLE" "$OUTDIR/inputs.json" <<'PYEOF'
import json, sys
src, bam, sample, dst = sys.argv[1:5]
d = json.load(open(src))
for k in list(d):
    lk = k.lower()
    if lk.endswith('bam_or_cram_file'):
        d[k] = bam
    elif lk.endswith('bam_or_cram_index'):
        d[k] = bam + ('.crai' if bam.endswith('.cram') else '.bai')
    elif lk.endswith('.sample_id') or lk.endswith('sample_id'):
        d[k] = sample
json.dump(d, open(dst, 'w'), indent=2)
print('inputs →', dst)
PYEOF

cd "$OUTDIR"
java -Xmx8g -jar "$CROMWELL_JAR" run "$WDL" \
    -i "$OUTDIR/inputs.json" \
    --options <(echo '{"final_workflow_outputs_dir": "'"$OUTDIR"'/outputs"}') \
    2>&1 | tee "$OUTDIR/cromwell.log" | grep -E "WorkflowSucceeded|WorkflowFailed|status" | tail -5
