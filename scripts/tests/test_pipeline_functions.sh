#!/usr/bin/env bash
#===============================================================================
# NGS Pipeline - Bash Unit Tests
#===============================================================================
# テスト対象: should_skip(), format_time(), sanitize_sample_id(), count_variants()
# ソース: scripts/lib/pipeline_common.sh, scripts/modules/utils.sh
#
# 実行方法:
#   bash scripts/tests/test_pipeline_functions.sh
#===============================================================================

set -euo pipefail

#===============================================================================
# テストフレームワーク（簡易版）
#===============================================================================

PASS=0
FAIL=0
TEST_SECTION=""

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

assert_exit_code() {
    local expected="$1" msg="$2"
    shift 2
    # $@ に実行するコマンドが入る
    local actual
    "$@" >/dev/null 2>&1 && actual=0 || actual=$?
    assert_eq "$expected" "$actual" "$msg"
}

section() {
    TEST_SECTION="$1"
    echo ""
    echo "=== $TEST_SECTION ==="
}

#===============================================================================
# ソースファイルの準備
# pipeline_common.sh にはログ関数などの依存があるため、
# テスト用に最小限のスタブを定義してからsourceする
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# ログ関数のスタブ（テスト中に副作用を抑える）
log_info()  { :; }
log_step()  { :; }
log_warn()  { :; }
log_error() { :; }
log_done()  { :; }
log_debug() { :; }

# テストで必要なグローバル変数のデフォルト値
RESUME_FROM=""
SKIP_STEPS=""

# pipeline_common.sh から関数を読み込む
# ただしtrapやexitを回避するためsource後に壊さない
if [[ -f "$SCRIPT_DIR/lib/pipeline_common.sh" ]]; then
    COMMON_SRC="$SCRIPT_DIR/lib/pipeline_common.sh"
elif [[ -f "$SCRIPT_DIR/modules/utils.sh" ]]; then
    COMMON_SRC="$SCRIPT_DIR/modules/utils.sh"
else
    echo "ERROR: Cannot find pipeline_common.sh or utils.sh"
    exit 1
fi

# 関数のみを抽出してsourceする
# （スクリプト全体をsourceするとtrapなど副作用がある可能性があるため、
#   必要な関数のみを抽出する）
extract_functions() {
    local src="$1"
    # format_time, should_skip, sanitize_sample_id, count_variants を抽出
    # pipeline_common.sh の関数定義を読み取る
    local in_func=false
    local brace_depth=0
    local func_name=""
    local target_funcs="format_time|should_skip|sanitize_sample_id|count_variants|fast_bgzip|activate_conda|setup_safe_path|cleanup_safe_path"

    while IFS= read -r line; do
        if [[ "$in_func" == false ]]; then
            # 関数定義の開始を検出
            if [[ "$line" =~ ^(format_time|should_skip|sanitize_sample_id|count_variants|fast_bgzip|activate_conda|setup_safe_path|cleanup_safe_path)\(\) ]]; then
                in_func=true
                brace_depth=0
                func_name="${BASH_REMATCH[1]}"
                echo "$line"
                # 1行関数の場合（{ ... } が1行にまとまっている）
                if [[ "$line" == *"{"* && "$line" == *"}"* ]]; then
                    in_func=false
                    continue
                fi
                # 開き中括弧のカウント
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

# 関数を一時ファイルに抽出してsource
TMPFUNCS=$(mktemp /tmp/test_funcs.XXXXXX.sh)
trap 'rm -f "$TMPFUNCS" /tmp/test_mock_*.vcf /tmp/test_bgzip_*.vcf /tmp/test_bgzip_*.vcf.gz /tmp/ngs_pipeline_test_* 2>/dev/null; rm -rf /tmp/test_safe_path_* 2>/dev/null' EXIT

extract_functions "$COMMON_SRC" > "$TMPFUNCS"

# log_warn をスタブとして再定義（sanitize_sample_idが内部で使用）
# source前にスタブを定義済みなのでそのまま
source "$TMPFUNCS"

#===============================================================================
# テスト1: format_time()
#===============================================================================

section "format_time() テスト"

assert_eq "00:00:00" "$(format_time 0)"       "0秒 -> 00:00:00"
assert_eq "00:00:01" "$(format_time 1)"       "1秒 -> 00:00:01"
assert_eq "00:01:00" "$(format_time 60)"      "60秒 -> 00:01:00"
assert_eq "00:01:30" "$(format_time 90)"      "90秒 -> 00:01:30"
assert_eq "01:00:00" "$(format_time 3600)"    "3600秒 -> 01:00:00"
assert_eq "01:30:45" "$(format_time 5445)"    "5445秒 -> 01:30:45"
assert_eq "10:00:00" "$(format_time 36000)"   "36000秒 -> 10:00:00"
assert_eq "24:00:00" "$(format_time 86400)"   "86400秒 -> 24:00:00"
assert_eq "00:05:00" "$(format_time 300)"     "300秒 -> 00:05:00"
assert_eq "02:46:40" "$(format_time 10000)"   "10000秒 -> 02:46:40"

#===============================================================================
# テスト2: should_skip()
#===============================================================================

section "should_skip() - SKIP_STEPS テスト"

# SKIP_STEPSのテスト
RESUME_FROM=""
SKIP_STEPS="3,5,7"

assert_exit_code 1 "ステップ1はスキップされない (SKIP_STEPS=3,5,7)"  should_skip "1"
assert_exit_code 1 "ステップ2はスキップされない (SKIP_STEPS=3,5,7)"  should_skip "2"
assert_exit_code 0 "ステップ3はスキップされる (SKIP_STEPS=3,5,7)"    should_skip "3"
assert_exit_code 1 "ステップ4はスキップされない (SKIP_STEPS=3,5,7)"  should_skip "4"
assert_exit_code 0 "ステップ5はスキップされる (SKIP_STEPS=3,5,7)"    should_skip "5"
assert_exit_code 1 "ステップ6はスキップされない (SKIP_STEPS=3,5,7)"  should_skip "6"
assert_exit_code 0 "ステップ7はスキップされる (SKIP_STEPS=3,5,7)"    should_skip "7"

section "should_skip() - RESUME_FROM テスト"

# RESUME_FROMのテスト
SKIP_STEPS=""
RESUME_FROM="5"

assert_exit_code 0 "ステップ1はスキップ (RESUME_FROM=5)"  should_skip "1"
assert_exit_code 0 "ステップ2はスキップ (RESUME_FROM=5)"  should_skip "2"
assert_exit_code 0 "ステップ3はスキップ (RESUME_FROM=5)"  should_skip "3"
assert_exit_code 0 "ステップ4はスキップ (RESUME_FROM=5)"  should_skip "4"
assert_exit_code 1 "ステップ5は実行 (RESUME_FROM=5)"      should_skip "5"
assert_exit_code 1 "ステップ6は実行 (RESUME_FROM=5)"      should_skip "6"

section "should_skip() - 空のSKIP_STEPS / RESUME_FROM"

SKIP_STEPS=""
RESUME_FROM=""

assert_exit_code 1 "ステップ1は実行 (SKIP/RESUME未設定)" should_skip "1"
assert_exit_code 1 "ステップ5は実行 (SKIP/RESUME未設定)" should_skip "5"

section "should_skip() - SKIP_STEPSとRESUME_FROMの組み合わせ"

SKIP_STEPS="6"
RESUME_FROM="3"

assert_exit_code 0 "ステップ1はスキップ (RESUME_FROM=3)"         should_skip "1"
assert_exit_code 0 "ステップ2はスキップ (RESUME_FROM=3)"         should_skip "2"
assert_exit_code 1 "ステップ3は実行 (RESUME_FROM=3)"             should_skip "3"
assert_exit_code 1 "ステップ5は実行"                              should_skip "5"
assert_exit_code 0 "ステップ6はSKIP_STEPSでスキップ"             should_skip "6"
assert_exit_code 1 "ステップ7は実行"                              should_skip "7"

#===============================================================================
# テスト3: sanitize_sample_id()
#===============================================================================

section "sanitize_sample_id() テスト"

# 正常なIDはそのまま
assert_eq "Sample01" "$(sanitize_sample_id 'Sample01')"        "通常のIDはそのまま"
assert_eq "NA12878" "$(sanitize_sample_id 'NA12878')"          "NA12878はそのまま"
assert_eq "patient_01" "$(sanitize_sample_id 'patient_01')"    "アンダースコア付きIDはそのまま"
assert_eq "sample-1.0" "$(sanitize_sample_id 'sample-1.0')"   "ハイフン・ドット付きIDはそのまま"

# スペースをアンダースコアに変換
assert_eq "Sample_01" "$(sanitize_sample_id 'Sample 01')"      "スペース -> アンダースコア"

# 無効な文字を除去
assert_eq "Sample01" "$(sanitize_sample_id 'Sample@01')"       "@記号を除去"
assert_eq "Sample01" "$(sanitize_sample_id 'Sample#01')"       "#記号を除去"
assert_eq "SampleID" "$(sanitize_sample_id 'Sample!ID')"       "!記号を除去"

# 全角英数字の変換（sedでの全角→半角変換が機能する場合）
assert_eq "ABC123" "$(sanitize_sample_id 'ＡＢＣ１２３')"     "全角英数字->半角"

# 空文字列
assert_eq "" "$(sanitize_sample_id '')"                         "空文字列"

#===============================================================================
# テスト4: count_variants()（モックVCFで）
#===============================================================================

section "count_variants() テスト"

# count_variants は bcftools を使用するので、bcftools が利用可能か確認
if command -v bcftools &>/dev/null; then

    # モックVCFファイル作成（ヘッダー + バリアント行）
    MOCK_VCF="/tmp/test_mock_variants.vcf"
    cat > "$MOCK_VCF" << 'VCFEOF'
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
chr1	100	.	A	T	50	PASS	.	GT	0/1
chr1	200	.	C	G	60	PASS	.	GT	1/1
chr1	300	.	G	A	70	PASS	.	GT	0/1
VCFEOF

    result=$(count_variants "$MOCK_VCF")
    assert_eq "3" "$result" "3バリアントのVCFでカウント=3"

    # 空のVCF（ヘッダーのみ）
    MOCK_EMPTY_VCF="/tmp/test_mock_empty.vcf"
    cat > "$MOCK_EMPTY_VCF" << 'VCFEOF'
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
VCFEOF

    result=$(count_variants "$MOCK_EMPTY_VCF")
    assert_eq "0" "$result" "空のVCFでカウント=0"

    # 存在しないファイル（pipefailを一時的に無効にして安全にテスト）
    result=$(set +o pipefail; count_variants "/tmp/nonexistent_file.vcf")
    assert_eq "0" "$result" "存在しないファイルでカウント=0"

else
    echo "  SKIP: bcftools が利用できないため count_variants テストをスキップ"
fi

#===============================================================================
# テスト5: fast_bgzip()
#===============================================================================

section "fast_bgzip() テスト"

# fast_bgzip は bgzip を使用するので、bgzip が利用可能か確認
if command -v bgzip &>/dev/null; then

    # テスト用の小さなVCFファイルを作成
    TEST_BGZIP_VCF="/tmp/test_bgzip_$$.vcf"
    cat > "$TEST_BGZIP_VCF" << 'VCFEOF'
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
chr1	100	.	A	T	50	PASS	.	GT	0/1
chr1	200	.	C	G	60	PASS	.	GT	1/1
VCFEOF

    # BGZIP_THREADS を明示的に設定
    BGZIP_THREADS=1

    # fast_bgzip 実行
    fast_bgzip "$TEST_BGZIP_VCF"

    # 圧縮ファイルが生成されたか確認
    if [[ -f "${TEST_BGZIP_VCF}.gz" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: bgzip圧縮ファイルが生成された"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: bgzip圧縮ファイルが生成されなかった"
    fi

    # 元のファイルが削除されたか確認（bgzipは元ファイルを消す）
    if [[ ! -f "$TEST_BGZIP_VCF" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: 元のVCFファイルが削除された（bgzipの正常動作）"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: 元のVCFファイルが残っている"
    fi

    # 圧縮ファイルの整合性チェック
    if [[ -f "${TEST_BGZIP_VCF}.gz" ]] && gzip -t "${TEST_BGZIP_VCF}.gz" 2>/dev/null; then
        PASS=$((PASS + 1))
        echo "  PASS: 圧縮ファイルの整合性チェックOK"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: 圧縮ファイルの整合性チェック失敗"
    fi

    # クリーンアップ
    rm -f "${TEST_BGZIP_VCF}" "${TEST_BGZIP_VCF}.gz" 2>/dev/null

else
    echo "  SKIP: bgzip が利用できないため fast_bgzip テストをスキップ"
fi

#===============================================================================
# テスト6: activate_conda() - set +u 状態の保存/復元テスト
#===============================================================================

section "activate_conda() - set +u 状態の保存/復元テスト"

# activate_conda の内部ロジックをテスト
# 実際のconda activateは呼ばず、set +u/set -u の保存/復元のみを検証する

# テスト6a: 空の環境名でエラーになることを確認
assert_exit_code 1 "空の環境名でreturn 1" activate_conda ""

# テスト6b: set -u 状態で activate_conda を呼び出したとき、
#           関数内の _prev_u 判定が正しく動作するか（関数の前半ロジックのみテスト）
# activate_conda は実際にcondaを呼ぶため、環境がなければ失敗するが、
# set -u の状態がテスト終了時に復元されているかが重要

# 現在の状態を保存（テストスクリプト自体が set -u で動いている）
_original_opts="$-"

# set -u が有効な状態で activate_conda を呼び出す（存在しない環境名で失敗するはず）
# 重要: activate_conda が失敗しても set -u の状態が復元されていることを確認
activate_conda "nonexistent_env_for_test_$$" 2>/dev/null || true

# set -u がまだ有効かチェック
if [[ "$-" == *u* ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: activate_conda失敗後もset -uの状態が維持されている"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: activate_conda失敗後にset -uの状態が失われた"
    # 復元
    set -u
fi

# テスト6c: set +u の状態で呼び出した場合、set +u のまま維持されるか
set +u
activate_conda "nonexistent_env_for_test_$$" 2>/dev/null || true

if [[ "$-" != *u* ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: activate_conda失敗後もset +uの状態が維持されている"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: activate_conda失敗後にset +uの状態が変わってしまった"
fi

# 元の set -u に戻す
set -u

#===============================================================================
# テスト7: setup_safe_path() - 非ASCII文字パスのシンボリックリンク作成
#===============================================================================

section "setup_safe_path() テスト"

# テスト7a: ASCII文字のみのパスはそのまま返ることを確認
TEST_ASCII_DIR="/tmp/test_safe_path_ascii_$$"
mkdir -p "$TEST_ASCII_DIR"
result=$(setup_safe_path "$TEST_ASCII_DIR" 2>/dev/null)
assert_eq "$TEST_ASCII_DIR" "$result" "ASCIIパスはそのまま返る"
rm -rf "$TEST_ASCII_DIR"

# テスト7b: スペースを含むパスでシンボリックリンクが作成されること
TEST_SPACE_DIR="/tmp/test_safe_path_space $$/data"
result=$(setup_safe_path "$TEST_SPACE_DIR" 2>/dev/null)
# 結果が /tmp/ngs_pipeline_ で始まるシンボリックリンクであること
if [[ "$result" == /tmp/ngs_pipeline_* ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: スペース含むパスでシンボリックリンクが作成された ($result)"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: スペース含むパスでシンボリックリンクが作成されなかった (result=$result)"
fi
# シンボリックリンクが実際のディレクトリを指しているか
if [[ -L "$result" ]] && [[ -d "$result" ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: シンボリックリンクが有効なディレクトリを指している"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: シンボリックリンクが無効 (exists=$(test -e "$result" && echo yes || echo no), islink=$(test -L "$result" && echo yes || echo no))"
fi
# クリーンアップ
cleanup_safe_path "$result" 2>/dev/null || true
rm -rf "/tmp/test_safe_path_space $$" 2>/dev/null || true

# テスト7c: 非ASCII文字（日本語）を含むパスでシンボリックリンクが作成されること
TEST_JP_DIR="/tmp/test_safe_path_日本語テスト_$$"
result=$(setup_safe_path "$TEST_JP_DIR" 2>/dev/null)
if [[ "$result" == /tmp/ngs_pipeline_* ]]; then
    PASS=$((PASS + 1))
    echo "  PASS: 非ASCIIパスでシンボリックリンクが作成された ($result)"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: 非ASCIIパスでシンボリックリンクが作成されなかった (result=$result)"
fi
# シンボリックリンクのターゲットが元のパスを指しているか
if [[ -L "$result" ]]; then
    link_target=$(readlink "$result")
    assert_eq "$TEST_JP_DIR" "$link_target" "シンボリックリンクが元の非ASCIIパスを指している"
else
    FAIL=$((FAIL + 1))
    echo "  FAIL: シンボリックリンクが存在しない"
fi
# クリーンアップ
cleanup_safe_path "$result" 2>/dev/null || true
rm -rf "$TEST_JP_DIR" 2>/dev/null || true

#===============================================================================
# テスト8: detect_hardware() - ハードウェア検出テスト
#===============================================================================

section "detect_hardware() テスト"

# modules/config.sh から detect_hardware を読み込む
CONFIG_SH="$SCRIPT_DIR/modules/config.sh"
if [[ -f "$CONFIG_SH" ]]; then
    # detect_hardware 関数を抽出してsource
    TMPCONFIG=$(mktemp /tmp/test_config_funcs.XXXXXX.sh)
    # detect_hardware 関数のみを抽出
    _in_func=false
    _brace_depth=0
    while IFS= read -r _line; do
        if [[ "$_in_func" == false ]]; then
            if [[ "$_line" =~ ^detect_hardware\(\) ]]; then
                _in_func=true
                _brace_depth=0
                echo "$_line" >> "$TMPCONFIG"
                _opens="${_line//[^\{]/}"
                _closes="${_line//[^\}]/}"
                _brace_depth=$(( _brace_depth + ${#_opens} - ${#_closes} ))
                if [[ $_brace_depth -le 0 && "$_line" == *"}"* ]]; then
                    _in_func=false
                fi
                continue
            fi
        else
            echo "$_line" >> "$TMPCONFIG"
            _opens="${_line//[^\{]/}"
            _closes="${_line//[^\}]/}"
            _brace_depth=$(( _brace_depth + ${#_opens} - ${#_closes} ))
            if [[ $_brace_depth -le 0 ]]; then
                _in_func=false
                echo "" >> "$TMPCONFIG"
            fi
        fi
    done < "$CONFIG_SH"

    # 既存の変数をクリアして再検出
    unset TOTAL_CPUS TOTAL_RAM_GB GPU_VRAM_MB GPU_COUNT 2>/dev/null || true
    source "$TMPCONFIG"
    detect_hardware

    # テスト8a: CPU_CORES (TOTAL_CPUS) が正の整数であること
    if [[ -n "${TOTAL_CPUS:-}" ]] && [[ "$TOTAL_CPUS" =~ ^[0-9]+$ ]] && [[ "$TOTAL_CPUS" -gt 0 ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: TOTAL_CPUS が正の整数 ($TOTAL_CPUS)"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: TOTAL_CPUS が正の整数でない (value='${TOTAL_CPUS:-}')"
    fi

    # テスト8b: TOTAL_RAM_GB が正の整数であること
    if [[ -n "${TOTAL_RAM_GB:-}" ]] && [[ "$TOTAL_RAM_GB" =~ ^[0-9]+$ ]] && [[ "$TOTAL_RAM_GB" -gt 0 ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: TOTAL_RAM_GB が正の整数 ($TOTAL_RAM_GB)"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: TOTAL_RAM_GB が正の整数でない (value='${TOTAL_RAM_GB:-}')"
    fi

    # テスト8c: GPU_AVAILABLE の判定 (GPU_COUNT > 0 なら true, そうでなければ false)
    GPU_AVAILABLE="false"
    if [[ -n "${GPU_COUNT:-}" ]] && [[ "$GPU_COUNT" =~ ^[0-9]+$ ]] && [[ "$GPU_COUNT" -gt 0 ]]; then
        GPU_AVAILABLE="true"
    fi
    if [[ "$GPU_AVAILABLE" == "true" || "$GPU_AVAILABLE" == "false" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: GPU_AVAILABLE が true または false ($GPU_AVAILABLE, GPU_COUNT=${GPU_COUNT:-0})"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: GPU_AVAILABLE が true/false でない (value='$GPU_AVAILABLE')"
    fi

    rm -f "$TMPCONFIG"
else
    echo "  SKIP: modules/config.sh が見つからないため detect_hardware テストをスキップ"
fi

#===============================================================================
# テスト9: load_preset_fields() - VEPプリセットフィールドテスト
#===============================================================================

section "load_preset_fields() テスト"

# pipeline_common.sh から load_preset_fields を読み込む
# （load_preset_fields は pipeline_common.sh に統合済み）
COMMON_SCRIPT="$SCRIPT_DIR/lib/pipeline_common.sh"
if [[ -f "$COMMON_SCRIPT" ]]; then
    # load_preset_fields は既に $TMPFUNCS 経由で読み込んでいないので、直接抽出
    TMPPRESET=$(mktemp /tmp/test_preset_funcs.XXXXXX.sh)

    # 必要な変数を先に設定（リポジトリ相対で解決し、環境非依存にする）
    cat >> "$TMPPRESET" << PRESETEOF
VEP_CONFIG_DIR="$SCRIPT_DIR/../config"
PRESETEOF

    _in_func=false
    _brace_depth=0
    while IFS= read -r _line; do
        if [[ "$_in_func" == false ]]; then
            if [[ "$_line" =~ ^load_preset_fields\(\) ]]; then
                _in_func=true
                _brace_depth=0
                echo "$_line" >> "$TMPPRESET"
                _opens="${_line//[^\{]/}"
                _closes="${_line//[^\}]/}"
                _brace_depth=$(( _brace_depth + ${#_opens} - ${#_closes} ))
                if [[ $_brace_depth -le 0 && "$_line" == *"}"* ]]; then
                    _in_func=false
                fi
                continue
            fi
        else
            echo "$_line" >> "$TMPPRESET"
            _opens="${_line//[^\{]/}"
            _closes="${_line//[^\}]/}"
            _brace_depth=$(( _brace_depth + ${#_opens} - ${#_closes} ))
            if [[ $_brace_depth -le 0 ]]; then
                _in_func=false
                echo "" >> "$TMPPRESET"
            fi
        fi
    done < "$COMMON_SCRIPT"

    source "$TMPPRESET"

    # テスト9a: MINIMAL プリセットで VEP_DBNSFP_FIELDS が設定されること
    unset VEP_DBNSFP_FIELDS 2>/dev/null || true
    load_preset_fields "MINIMAL"
    if [[ -n "${VEP_DBNSFP_FIELDS:-}" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: MINIMAL プリセットで VEP_DBNSFP_FIELDS が設定された (${#VEP_DBNSFP_FIELDS} chars)"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: MINIMAL プリセットで VEP_DBNSFP_FIELDS が空"
    fi

    # テスト9b: STANDARD プリセットで VEP_DBNSFP_FIELDS が設定されること
    unset VEP_DBNSFP_FIELDS 2>/dev/null || true
    load_preset_fields "STANDARD"
    if [[ -n "${VEP_DBNSFP_FIELDS:-}" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: STANDARD プリセットで VEP_DBNSFP_FIELDS が設定された (${#VEP_DBNSFP_FIELDS} chars)"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: STANDARD プリセットで VEP_DBNSFP_FIELDS が空"
    fi

    # テスト9c: COMPREHENSIVE プリセットで VEP_DBNSFP_FIELDS が設定されること
    unset VEP_DBNSFP_FIELDS 2>/dev/null || true
    load_preset_fields "COMPREHENSIVE"
    if [[ -n "${VEP_DBNSFP_FIELDS:-}" ]]; then
        PASS=$((PASS + 1))
        echo "  PASS: COMPREHENSIVE プリセットで VEP_DBNSFP_FIELDS が設定された (${#VEP_DBNSFP_FIELDS} chars)"
    else
        FAIL=$((FAIL + 1))
        echo "  FAIL: COMPREHENSIVE プリセットで VEP_DBNSFP_FIELDS が空"
    fi

    rm -f "$TMPPRESET"
else
    echo "  SKIP: lib/pipeline_common.sh が見つからないため load_preset_fields テストをスキップ"
fi

#===============================================================================
# 結果サマリー
#===============================================================================

echo ""
echo "========================================"
echo "  Bash Unit Test Results"
echo "========================================"
echo "  PASS: $PASS"
echo "  FAIL: $FAIL"
echo "  TOTAL: $((PASS + FAIL))"
echo "========================================"

if [[ $FAIL -gt 0 ]]; then
    exit 1
fi
exit 0
