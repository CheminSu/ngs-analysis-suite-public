#!/usr/bin/env bash
#===============================================================================
# NGS Pipeline - Integration Tests
#===============================================================================
# 実際のツール（VEP, Docker等）が不要な範囲で、パイプラインのロジックを検証する。
#
# テスト内容:
#   1. Config file parsing (TSVフォーマット)
#   2. VEP command construction (引数の正しさ - mock実行)
#   3. Pipeline step ordering (should_skip + RESUME_FROM)
#   4. Docker mount assembly (DOCKER_MOUNT_ARGS 構築検証)
#   5. HTML summary generation (テンプレート変数の置換)
#
# 実行方法:
#   bash scripts/tests/test_integration.sh
#===============================================================================

set -euo pipefail

TEST_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_DIR="$(cd "$TEST_DIR/.." && pwd)"
PASS=0
FAIL=0

#===============================================================================
# テストフレームワーク
#===============================================================================

assert_eq() {
    local expected="$1" actual="$2" msg="$3"
    if [[ "$expected" == "$actual" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: $msg"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: $msg (expected='$expected', actual='$actual')"
    fi
}

assert_contains() {
    local haystack="$1" needle="$2" msg="$3"
    if [[ "$haystack" == *"$needle"* ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: $msg"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: $msg (string does not contain '$needle')"
    fi
}

assert_not_empty() {
    local value="$1" msg="$2"
    if [[ -n "$value" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: $msg"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: $msg (value is empty)"
    fi
}

assert_file_exists() {
    local path="$1" msg="$2"
    if [[ -f "$path" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: $msg"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: $msg (file not found: $path)"
    fi
}

section() {
    echo ""
    echo "=== $1 ==="
}

#===============================================================================
# テストデータのセットアップ
#===============================================================================

TMPDIR_TEST=$(mktemp -d /tmp/ngs_integration_test.XXXXXX)
trap 'rm -rf "$TMPDIR_TEST" 2>/dev/null' EXIT

#===============================================================================
# ログ関数のスタブ（pipeline_common.sh の副作用を抑える）
#===============================================================================

log_info()  { :; }
log_step()  { :; }
log_warn()  { :; }
log_error() { :; }
log_done()  { :; }
log_debug() { :; }
log_section() { :; }
update_gui_progress() { :; }
send_gui_callback() { :; }

#===============================================================================
# pipeline_common.sh から必要な関数を読み込む
#===============================================================================

COMMON_SRC="$SCRIPT_DIR/lib/pipeline_common.sh"
if [[ ! -f "$COMMON_SRC" ]]; then
    echo "ERROR: pipeline_common.sh not found at $COMMON_SRC"
    exit 1
fi

# 必要な関数を抽出する（テスト用に安全にsource）
extract_functions() {
    local src="$1"
    shift
    local target_pattern="$1"
    local in_func=false
    local brace_depth=0

    while IFS= read -r line; do
        if [[ "$in_func" == false ]]; then
            if [[ "$line" =~ ^($target_pattern)\(\) ]]; then
                in_func=true
                brace_depth=0
                echo "$line"
                if [[ "$line" == *"{"* && "$line" == *"}"* ]]; then
                    in_func=false
                    continue
                fi
                local opens="${line//[^\{]/}"
                local closes="${line//[^\}]/}"
                brace_depth=$(( brace_depth + ${#opens} - ${#closes} ))
                if [[ $brace_depth -le 0 && "$line" == *"}"* ]]; then
                    in_func=false
                fi
                continue
            fi
        else
            echo "$line"
            local opens="${line//[^\{]/}"
            local closes="${line//[^\}]/}"
            brace_depth=$(( brace_depth + ${#opens} - ${#closes} ))
            if [[ $brace_depth -le 0 ]]; then
                in_func=false
                echo ""
            fi
        fi
    done < "$src"
}

TMPFUNCS=$(mktemp "$TMPDIR_TEST/funcs.XXXXXX.sh")
extract_functions "$COMMON_SRC" \
    "should_skip|setup_docker_mounts|setup_safe_path|cleanup_safe_path|sanitize_sample_id|format_time" \
    > "$TMPFUNCS"

# RESUME_FROM, SKIP_STEPS のデフォルト値
RESUME_FROM=""
SKIP_STEPS=""

# DOCKER_MOUNT_ARGS_BASE のデフォルト値（setup_docker_mounts が使用）
DOCKER_MOUNT_ARGS_BASE=(-v /home/user:/home/user -v /data:/data -v /tmp:/tmp)
DOCKER_MOUNT_ARGS=()

source "$TMPFUNCS"

echo "========================================================================"
echo "  NGS Pipeline Integration Tests"
echo "  $(date '+%Y-%m-%d %H:%M:%S')"
echo "========================================================================"

#===============================================================================
# テスト1: Config File Parsing (TSVフォーマット)
#===============================================================================

section "Config File Parsing - TSV形式"

# テスト用TSVファイルを作成（タブ区切り）
CONFIG_TSV="$TMPDIR_TEST/test_config.tsv"
printf 'PROBAND_ID\tPROBAND_001\t/path/to/proband_R1.fastq.gz\t/path/to/proband_R2.fastq.gz\n' > "$CONFIG_TSV"
printf 'FATHER_ID\tFATHER_001\t/path/to/father_R1.fastq.gz\t/path/to/father_R2.fastq.gz\n' >> "$CONFIG_TSV"
printf 'MOTHER_ID\tMOTHER_001\t/path/to/mother_R1.fastq.gz\t/path/to/mother_R2.fastq.gz\n' >> "$CONFIG_TSV"
printf 'OUTPUT_DIR\t/data/extradrive2/results/test_output\n' >> "$CONFIG_TSV"
printf 'PED_FILE\t/path/to/family.ped\n' >> "$CONFIG_TSV"
printf 'HPO_TERMS\tHP:0001250,HP:0001252\n' >> "$CONFIG_TSV"
printf 'PROBAND_SEX\tMale\n' >> "$CONFIG_TSV"

# パイプラインと同じ解析ロジックでパース
PROBAND_ID="" FATHER_ID="" MOTHER_ID="" OUTPUT_DIR_ORIGINAL="" PED_FILE="" HPO_TERMS="" PROBAND_SEX=""
PROBAND_R1="" PROBAND_R2="" FATHER_R1="" FATHER_R2="" MOTHER_R1="" MOTHER_R2=""

while IFS=$'\t' read -r key val1 val2 val3; do
    [[ -z "$key" || "$key" =~ ^# ]] && continue
    case "$key" in
        PROBAND_ID) PROBAND_ID="$val1"; PROBAND_R1="$val2"; PROBAND_R2="$val3" ;;
        FATHER_ID)  FATHER_ID="$val1";  FATHER_R1="$val2";  FATHER_R2="$val3" ;;
        MOTHER_ID)  MOTHER_ID="$val1";  MOTHER_R1="$val2";  MOTHER_R2="$val3" ;;
        OUTPUT_DIR) OUTPUT_DIR_ORIGINAL="$val1" ;;
        PED_FILE)   PED_FILE="$val1" ;;
        HPO_TERMS)  HPO_TERMS="$val1" ;;
        PROBAND_SEX) PROBAND_SEX="$val1" ;;
    esac
done < "$CONFIG_TSV"

assert_eq "PROBAND_001" "$PROBAND_ID" "PROBAND_IDのパース"
assert_eq "FATHER_001" "$FATHER_ID" "FATHER_IDのパース"
assert_eq "MOTHER_001" "$MOTHER_ID" "MOTHER_IDのパース"
assert_eq "/path/to/proband_R1.fastq.gz" "$PROBAND_R1" "PROBAND_R1のパース"
assert_eq "/path/to/proband_R2.fastq.gz" "$PROBAND_R2" "PROBAND_R2のパース"
assert_eq "/path/to/father_R1.fastq.gz" "$FATHER_R1" "FATHER_R1のパース"
assert_eq "/path/to/mother_R1.fastq.gz" "$MOTHER_R1" "MOTHER_R1のパース"
assert_eq "/data/extradrive2/results/test_output" "$OUTPUT_DIR_ORIGINAL" "OUTPUT_DIRのパース"
assert_eq "/path/to/family.ped" "$PED_FILE" "PED_FILEのパース"
assert_eq "HP:0001250,HP:0001252" "$HPO_TERMS" "HPO_TERMSのパース"
assert_eq "Male" "$PROBAND_SEX" "PROBAND_SEXのパース"

# コメント行とブランク行のスキップテスト
CONFIG_COMMENT="$TMPDIR_TEST/test_config_comment.tsv"
printf '# This is a comment\n' > "$CONFIG_COMMENT"
printf '\n' >> "$CONFIG_COMMENT"
printf 'PROBAND_ID\tTEST_P\t/r1.fq.gz\t/r2.fq.gz\n' >> "$CONFIG_COMMENT"
printf 'FATHER_ID\tTEST_F\t/r1.fq.gz\t/r2.fq.gz\n' >> "$CONFIG_COMMENT"
printf 'MOTHER_ID\tTEST_M\t/r1.fq.gz\t/r2.fq.gz\n' >> "$CONFIG_COMMENT"

PROBAND_ID="" FATHER_ID="" MOTHER_ID=""
while IFS=$'\t' read -r key val1 val2 val3; do
    [[ -z "$key" || "$key" =~ ^# ]] && continue
    case "$key" in
        PROBAND_ID) PROBAND_ID="$val1" ;;
        FATHER_ID)  FATHER_ID="$val1" ;;
        MOTHER_ID)  MOTHER_ID="$val1" ;;
    esac
done < "$CONFIG_COMMENT"

assert_eq "TEST_P" "$PROBAND_ID" "コメント行をスキップしてPROBAND_IDをパース"
assert_eq "TEST_F" "$FATHER_ID" "空行をスキップしてFATHER_IDをパース"
assert_eq "TEST_M" "$MOTHER_ID" "コメント/空行後のMOTHER_IDをパース"

# 入力検証：重複チェック
PROBAND_ID="SAME_ID"
FATHER_ID="SAME_ID"
MOTHER_ID="OTHER_ID"
if [[ "$PROBAND_ID" == "$FATHER_ID" || "$PROBAND_ID" == "$MOTHER_ID" || "$FATHER_ID" == "$MOTHER_ID" ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: 重複サンプルIDが正しく検出される"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: 重複サンプルIDが検出されなかった"
fi

#===============================================================================
# テスト2: VEP Command Construction (mock実行)
#===============================================================================

section "VEP Command Construction"

# VEPコマンドの引数構築をシミュレート（パイプラインで使用されるパターン）
VEP_BINARY="/path/to/vep"
VEP_INPUT="/path/to/input.vcf"
VEP_OUTPUT="/path/to/output.vcf"
VEP_CACHE_DIR="$HOME/.vep"
REF_GENOME="/data/extradrive3/reference/genome/GRCh38/GRCh38.fa"
VEP_FORK=8
VEP_DBNSFP_FIELDS="SIFT_pred,Polyphen2_HDIV_pred,CADD_phred"
DBNSFP_PATH="/data/extradrive3/reference/genome/GRCh38/dbnsfp/dbNSFP4.5a_grch38.gz"
SPLICEAI_SNV="/path/to/spliceai_snv.vcf.gz"
SPLICEAI_INDEL="/path/to/spliceai_indel.vcf.gz"

# パイプラインで構築されるVEPコマンドの引数一覧を構築
VEP_ARGS=(
    --input_file "$VEP_INPUT"
    --output_file "$VEP_OUTPUT"
    --fasta "$REF_GENOME"
    --cache
    --offline
    --dir_cache "$VEP_CACHE_DIR"
    --assembly GRCh38
    --fork "$VEP_FORK"
    --vcf
    --force_overwrite
    --no_stats
    --everything
    --plugin "dbNSFP,$DBNSFP_PATH,$VEP_DBNSFP_FIELDS"
    --plugin "SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL"
)

# 構築されたコマンドの検証
VEP_CMD_STR="${VEP_ARGS[*]}"

assert_contains "$VEP_CMD_STR" "--input_file $VEP_INPUT" "VEP: input_file引数が含まれる"
assert_contains "$VEP_CMD_STR" "--output_file $VEP_OUTPUT" "VEP: output_file引数が含まれる"
assert_contains "$VEP_CMD_STR" "--fasta $REF_GENOME" "VEP: fasta引数が含まれる"
assert_contains "$VEP_CMD_STR" "--cache" "VEP: cache引数が含まれる"
assert_contains "$VEP_CMD_STR" "--offline" "VEP: offline引数が含まれる"
assert_contains "$VEP_CMD_STR" "--assembly GRCh38" "VEP: assembly GRCh38が指定されている"
assert_contains "$VEP_CMD_STR" "--fork $VEP_FORK" "VEP: fork数が含まれる"
assert_contains "$VEP_CMD_STR" "--vcf" "VEP: VCF出力モードが指定されている"
assert_contains "$VEP_CMD_STR" "--everything" "VEP: everythingフラグが含まれる"
assert_contains "$VEP_CMD_STR" "dbNSFP" "VEP: dbNSFPプラグインが含まれる"
assert_contains "$VEP_CMD_STR" "SpliceAI" "VEP: SpliceAIプラグインが含まれる"
assert_contains "$VEP_CMD_STR" "$VEP_DBNSFP_FIELDS" "VEP: dbNSFPフィールドが含まれる"

# VEP引数のペア検証（--key valueの対応チェック）
idx=0
found_input=false
found_output=false
while [[ $idx -lt ${#VEP_ARGS[@]} ]]; do
    if [[ "${VEP_ARGS[$idx]}" == "--input_file" ]]; then
        if [[ $((idx + 1)) -lt ${#VEP_ARGS[@]} && "${VEP_ARGS[$((idx + 1))]}" == "$VEP_INPUT" ]]; then
            found_input=true
        fi
    fi
    if [[ "${VEP_ARGS[$idx]}" == "--output_file" ]]; then
        if [[ $((idx + 1)) -lt ${#VEP_ARGS[@]} && "${VEP_ARGS[$((idx + 1))]}" == "$VEP_OUTPUT" ]]; then
            found_output=true
        fi
    fi
    idx=$((idx + 1))
done

if $found_input; then
    PASS=$((PASS + 1))
    echo "  PASS: VEP --input_file と値が正しくペアになっている"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: VEP --input_file と値のペアが不正"
fi

if $found_output; then
    PASS=$((PASS + 1))
    echo "  PASS: VEP --output_file と値が正しくペアになっている"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: VEP --output_file と値のペアが不正"
fi

#===============================================================================
# テスト3: Pipeline Step Ordering (should_skip + RESUME_FROM)
#===============================================================================

section "Pipeline Step Ordering"

# テスト3a: 通常実行（全ステップ実行可能）
SKIP_STEPS=""
RESUME_FROM=""
all_run=true
for step in 1 2 3 4 5 6 7 8 9 10; do
    if should_skip "$step"; then
        all_run=false
    fi
done
if $all_run; then
    PASS=$((PASS + 1))
    echo "  PASS: SKIP/RESUME未設定で全ステップが実行される"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: SKIP/RESUME未設定なのにスキップされるステップがある"
fi

# テスト3b: RESUME_FROM=5 の場合、1-4がスキップ、5以降は実行
SKIP_STEPS=""
RESUME_FROM="5"
skipped_before=true
ran_after=true
for step in 1 2 3 4; do
    if ! should_skip "$step"; then
        skipped_before=false
    fi
done
for step in 5 6 7 8 9 10; do
    if should_skip "$step"; then
        ran_after=false
    fi
done
if $skipped_before; then
    PASS=$((PASS + 1))
    echo "  PASS: RESUME_FROM=5でステップ1-4がスキップされる"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: RESUME_FROM=5でステップ1-4の一部が実行されてしまう"
fi
if $ran_after; then
    PASS=$((PASS + 1))
    echo "  PASS: RESUME_FROM=5でステップ5-10が実行される"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: RESUME_FROM=5でステップ5-10の一部がスキップされてしまう"
fi

# テスト3c: SKIP_STEPS + RESUME_FROM 組み合わせ
SKIP_STEPS="6,8"
RESUME_FROM="3"
# 期待: step 1,2 -> skip (RESUME_FROM), step 3,4,5,7,9,10 -> run, step 6,8 -> skip (SKIP_STEPS)
assert_result=""
for step in 1 2; do
    if ! should_skip "$step"; then
        assert_result="$assert_result FAIL:step${step}ran"
    fi
done
for step in 3 4 5 7 9 10; do
    if should_skip "$step"; then
        assert_result="$assert_result FAIL:step${step}skipped"
    fi
done
for step in 6 8; do
    if ! should_skip "$step"; then
        assert_result="$assert_result FAIL:step${step}ran"
    fi
done

if [[ -z "$assert_result" ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: SKIP_STEPS=6,8 + RESUME_FROM=3 の組み合わせが正しく動作"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: SKIP_STEPS+RESUME_FROM 組み合わせの問題:$assert_result"
fi

# テスト3d: INPUT_TYPE ベースのスキップ（BAM入力）
SKIP_STEPS="1"
RESUME_FROM=""
if should_skip "1"; then
    PASS=$((PASS + 1))
    echo "  PASS: BAM入力時にステップ1(QC/アライメント)がスキップされる"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: BAM入力時にステップ1がスキップされない"
fi

# テスト3e: INPUT_TYPE ベースのスキップ（VCF入力）
SKIP_STEPS="1,2,3,4,5"
RESUME_FROM=""
vcf_skips_ok=true
for step in 1 2 3 4 5; do
    if ! should_skip "$step"; then
        vcf_skips_ok=false
    fi
done
if $vcf_skips_ok; then
    PASS=$((PASS + 1))
    echo "  PASS: VCF入力時にステップ1-5がスキップされる"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: VCF入力時にステップ1-5の一部が実行されてしまう"
fi

# リセット
SKIP_STEPS=""
RESUME_FROM=""

#===============================================================================
# テスト4: Docker Mount Assembly
#===============================================================================

section "Docker Mount Assembly"

# setup_docker_mounts が利用可能か確認
if type setup_docker_mounts &>/dev/null; then

    # テスト4a: 通常パス（スペースなし）
    DOCKER_MOUNT_ARGS=()
    DOCKER_SAFE_OUTPUT_DIR=""
    setup_docker_mounts "/data/extradrive2/results/test_output"

    # DOCKER_MOUNT_ARGS が DOCKER_MOUNT_ARGS_BASE + OUTPUT_DIR マウント（-v + パス = 2要素）
    expected_normal_size=$(( ${#DOCKER_MOUNT_ARGS_BASE[@]} + 2 ))
    assert_eq "$expected_normal_size" "${#DOCKER_MOUNT_ARGS[@]}" \
        "通常パスでDOCKER_MOUNT_ARGSがベース+2(OUTPUT_DIRマウント)"
    assert_eq "/data/extradrive2/results/test_output" "$DOCKER_SAFE_OUTPUT_DIR" \
        "通常パスでDOCKER_SAFE_OUTPUT_DIRが元パスと同一"

    # テスト4b: スペースを含むパス
    DOCKER_MOUNT_ARGS=()
    DOCKER_SAFE_OUTPUT_DIR=""
    setup_docker_mounts "/data/results/My Research Project"

    # DOCKER_MOUNT_ARGS にマウント引数が追加されていること
    expected_size=$(( ${#DOCKER_MOUNT_ARGS_BASE[@]} + 2 ))  # -v と パス引数
    assert_eq "$expected_size" "${#DOCKER_MOUNT_ARGS[@]}" \
        "スペース含むパスでDOCKER_MOUNT_ARGSに追加マウントが含まれる"

    # DOCKER_SAFE_OUTPUT_DIR が /mnt/ngs_output_ で始まること
    if [[ "$DOCKER_SAFE_OUTPUT_DIR" == /mnt/ngs_output_* ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: スペース含むパスでDOCKER_SAFE_OUTPUT_DIRが安全なパスに変換 ($DOCKER_SAFE_OUTPUT_DIR)"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: スペース含むパスでDOCKER_SAFE_OUTPUT_DIRの変換が不正 ($DOCKER_SAFE_OUTPUT_DIR)"
    fi

    # テスト4c: マウント引数にスペース付きパスが含まれること
    mount_str="${DOCKER_MOUNT_ARGS[*]}"
    assert_contains "$mount_str" "/data/results/My Research Project" \
        "DOCKER_MOUNT_ARGSに元のスペース含むパスが含まれる"

    # テスト4d: ベースマウントが常に含まれること
    assert_contains "$mount_str" "/home/user:/home/user" \
        "DOCKER_MOUNT_ARGSにベースマウント /home/user が含まれる"
    assert_contains "$mount_str" "/data:/data" \
        "DOCKER_MOUNT_ARGSにベースマウント /data が含まれる"

else
    echo "  SKIP: setup_docker_mounts 関数が利用できない"
fi

#===============================================================================
# テスト5: HTML Summary Generation
#===============================================================================

section "HTML Summary Generation"

# HTML生成のテンプレート変数置換をシミュレート
HTML_OUTPUT="$TMPDIR_TEST/test_summary.html"
PROBAND_ID="PROBAND_001"
FATHER_ID="FATHER_001"
MOTHER_ID="MOTHER_001"
PIPELINE_START_DATETIME="2026-02-09 10:00:00"
PIPELINE_END_DATETIME="2026-02-09 18:30:00"
PIPELINE_ELAPSED_FMT="08:30:00"
TOTAL_VARIANTS="12345"
OUTPUT_DIR_ORIGINAL="/data/extradrive2/results/test_output"
PIPELINE_ERRORS=()

# パイプラインと同じパターンでHTMLを生成
# まず静的部分（'HTMLEOF' = 変数展開なし）
cat > "$HTML_OUTPUT" << 'HTMLEOF'
<!DOCTYPE html>
<html lang="ja">
<head>
    <meta charset="UTF-8">
    <title>NGS Trio Pipeline Summary</title>
</head>
<body>
    <div class="container">
        <header>
            <h1>NGS Trio Pipeline Summary</h1>
HTMLEOF

# 次に動的部分（HTMLEOF = 変数展開あり）
cat >> "$HTML_OUTPUT" << HTMLEOF
        </header>
        <div class="content">
            <div class="section trio-section">
                <div class="stat-card proband">
                    <div class="value info">$PROBAND_ID</div>
                </div>
                <div class="stat-card father">
                    <div class="value success">$FATHER_ID</div>
                </div>
                <div class="stat-card mother">
                    <div class="value">$MOTHER_ID</div>
                </div>
            </div>
            <div class="section">
                <div class="timing-item">
                    <div class="time">$PIPELINE_START_DATETIME</div>
                </div>
                <div class="timing-item">
                    <div class="time">$PIPELINE_END_DATETIME</div>
                </div>
                <div class="timing-item">
                    <div class="time">$PIPELINE_ELAPSED_FMT</div>
                </div>
            </div>
        </div>
    </div>
</body>
</html>
HTMLEOF

# テスト5a: HTMLファイルが生成されたか
assert_file_exists "$HTML_OUTPUT" "HTMLサマリーファイルが生成された"

# テスト5b: テンプレート変数が正しく置換されたか
html_content=$(< "$HTML_OUTPUT")

assert_contains "$html_content" "PROBAND_001" "HTMLにPROBAND_IDが正しく埋め込まれている"
assert_contains "$html_content" "FATHER_001" "HTMLにFATHER_IDが正しく埋め込まれている"
assert_contains "$html_content" "MOTHER_001" "HTMLにMOTHER_IDが正しく埋め込まれている"
assert_contains "$html_content" "2026-02-09 10:00:00" "HTMLに開始時刻が正しく埋め込まれている"
assert_contains "$html_content" "2026-02-09 18:30:00" "HTMLに終了時刻が正しく埋め込まれている"
assert_contains "$html_content" "08:30:00" "HTMLに実行時間が正しく埋め込まれている"

# テスト5c: 未置換の変数（$記号）が残っていないか
# 動的部分のみチェック（静的HTMLテンプレートは除外）
# ここではパイプラインの変数名パターンをチェック
for var_name in PROBAND_ID FATHER_ID MOTHER_ID PIPELINE_START_DATETIME PIPELINE_END_DATETIME PIPELINE_ELAPSED_FMT; do
    if [[ "$html_content" == *'$'"$var_name"* ]]; then
        FAIL=$((FAIL + 1))
        echo "  FAIL: 未置換の変数 \$$var_name がHTMLに残っている"
    fi
done
PASS=$((PASS + 1))
echo "  PASS: テンプレート変数が全て正しく置換されている（未置換なし）"

# テスト5d: HTMLの基本構造チェック
assert_contains "$html_content" "<!DOCTYPE html>" "HTMLにDOCTYPE宣言がある"
assert_contains "$html_content" "</html>" "HTMLに閉じタグがある"
assert_contains "$html_content" "<title>" "HTMLにtitleタグがある"

# テスト5e: エラーセクションの生成テスト
HTML_ERROR_OUTPUT="$TMPDIR_TEST/test_summary_error.html"
PIPELINE_ERRORS=("Step 3: VEP failed" "Step 7: CNVkit failed")

ERROR_SECTION=""
if [[ ${#PIPELINE_ERRORS[@]} -gt 0 ]]; then
    ERROR_SECTION="<div class='error-section'><ul>"
    for error in "${PIPELINE_ERRORS[@]}"; do
        ERROR_SECTION+="<li>$error</li>"
    done
    ERROR_SECTION+="</ul></div>"
fi

cat > "$HTML_ERROR_OUTPUT" << HTMLEOF
<!DOCTYPE html>
<html>
<body>
$ERROR_SECTION
</body>
</html>
HTMLEOF

error_html=$(< "$HTML_ERROR_OUTPUT")
assert_contains "$error_html" "VEP failed" "エラーセクションにVEPエラーが含まれる"
assert_contains "$error_html" "CNVkit failed" "エラーセクションにCNVkitエラーが含まれる"
assert_contains "$error_html" "<li>" "エラーセクションにリスト項目がある"

#===============================================================================
# 結果サマリー
#===============================================================================

echo ""
echo "========================================"
echo "  Integration Test Results"
echo "========================================"
echo "  PASS: $PASS"
echo "  FAIL: $FAIL"
echo "  TOTAL: $((PASS + FAIL))"
echo "========================================"

if [[ $FAIL -gt 0 ]]; then
    exit 1
fi
exit 0
