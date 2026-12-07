#!/bin/bash
#===============================================================================
# NGS Pipeline - PromoterAI Analysis Module
# プロモーター変異の発現影響予測
#===============================================================================
#
# PromoterAI: Illuminaが開発した深層学習モデル
# - プロモーター領域の変異が遺伝子発現に与える影響を予測
# - スコア範囲: -1 ~ +1 (負: 発現低下, 正: 発現上昇)
# - 希少疾患のWGS解析で非コード原因を特定するのに有用
#
# ===== 重要: GPU必須 =====
# - NVIDIA GPUが必須です（処理にGPUメモリ約22GBを使用）
# - TensorFlow 2.15.1 + CUDA 12 + cuDNN 8.9を使用
# - RTX 5090等の最新GPUでは初回起動時にJITコンパイル（約30分）が必要
# - 処理時間目安: 約1バリアント/秒 (GPU使用時)
# - GPUなしの場合: 処理が非常に遅くなるためエラーで終了
#
# 必要条件:
# - PromoterAI (pip install promoterai)
# - PromoterAIモデルファイル
# - プロモーター領域BEDファイル (TSS ± 2kb)
# - 参照ゲノムFASTA (hg38)
# - NVIDIA GPU (必須, 22GB以上のVRAM推奨)
#
#===============================================================================

#--- PromoterAI設定 ---
PROMOTERAI_MODEL_DIR="${PROMOTERAI_MODEL_DIR:-/data/extradrive3/reference/promoterai/model/promoterAI_v1_hg38_finetune}"
PROMOTERAI_CONDA_ENV="${PROMOTERAI_CONDA_ENV:-promoterai_env}"
PROMOTERAI_THREADS="${PROMOTERAI_THREADS:-8}"

# プロモーター領域定義
PROMOTER_BED="${PROMOTER_BED:-/data/extradrive3/reference/promoterai/promoters_hg38_TSS2kb.bed}"
GENCODE_GTF="${GENCODE_GTF:-/data/extradrive3/reference/gencode/gencode.v44.annotation.gtf.gz}"

# スコア閾値
PROMOTERAI_THRESHOLD_HIGH="${PROMOTERAI_THRESHOLD_HIGH:-0.5}"    # 強い影響
PROMOTERAI_THRESHOLD_MED="${PROMOTERAI_THRESHOLD_MED:-0.2}"      # 中程度の影響
PROMOTERAI_THRESHOLD_LOW="${PROMOTERAI_THRESHOLD_LOW:-0.1}"      # 弱い影響

#===============================================================================
#                    セットアップ関数
#===============================================================================

setup_promoterai_env() {
    log_info "[PromoterAI] Setting up PromoterAI environment..."

    # Conda環境の確認/作成
    if ! conda info --envs | grep -q "^${PROMOTERAI_CONDA_ENV}"; then
        log_info "[PromoterAI] Creating conda environment: $PROMOTERAI_CONDA_ENV"
        conda create -n "$PROMOTERAI_CONDA_ENV" python=3.10 -y
        # TensorFlow 2.15.1 (Keras 2互換) + GPU用CUDAライブラリをインストール
        log_info "[PromoterAI] Installing TensorFlow 2.15.1 with GPU support..."
        conda run -n "$PROMOTERAI_CONDA_ENV" pip install \
            promoterai \
            tensorflow==2.15.1 \
            nvidia-cudnn-cu12==8.9.7.29 \
            nvidia-cuda-runtime-cu12 \
            nvidia-cublas-cu12 \
            nvidia-cufft-cu12 \
            pysam pandas openpyxl
        log_info "[PromoterAI] GPU-enabled environment created"
    fi

    # モデルディレクトリの確認
    if [[ ! -d "$PROMOTERAI_MODEL_DIR" ]]; then
        log_warn "[PromoterAI] Model directory not found: $PROMOTERAI_MODEL_DIR"
        log_info "[PromoterAI] Please download PromoterAI model from Illumina"
        log_info "[PromoterAI] Download: https://support.illumina.com/clinical_informatics/clinical_informatics_apps/promoterai.html"
        return 1
    fi

    # モデルディレクトリが空かどうか確認
    local model_file_count=$(find "$PROMOTERAI_MODEL_DIR" -type f 2>/dev/null | wc -l)
    if [[ $model_file_count -eq 0 ]]; then
        log_warn "[PromoterAI] Model directory is EMPTY: $PROMOTERAI_MODEL_DIR"
        log_info "[PromoterAI] Please download PromoterAI model files from Illumina"
        log_info "[PromoterAI] Download: https://support.illumina.com/clinical_informatics/clinical_informatics_apps/promoterai.html"
        log_info "[PromoterAI] After downloading, extract model files to: $PROMOTERAI_MODEL_DIR"
        return 1
    fi

    log_info "[PromoterAI] Model directory found with $model_file_count files"

    # プロモーター領域BEDファイルの確認
    if [[ ! -f "$PROMOTER_BED" ]]; then
        log_info "[PromoterAI] Creating promoter region BED file..."
        create_promoter_bed
    fi

    return 0
}

#===============================================================================
#                    プロモーター領域BED作成
#===============================================================================

create_promoter_bed() {
    local output_dir=$(dirname "$PROMOTER_BED")
    mkdir -p "$output_dir"

    if [[ ! -f "$GENCODE_GTF" ]]; then
        log_info "[PromoterAI] Downloading GENCODE GTF..."
        wget -q -O "$GENCODE_GTF" \
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz"
    fi

    log_info "[PromoterAI] Extracting promoter regions (TSS ± 2kb)..."

    # GENCODEからタンパク質コード転写産物のTSS ± 2kb を抽出
    zcat "$GENCODE_GTF" | \
    awk -F'\t' '
    $3 == "transcript" && /protein_coding/ && /transcript_type "protein_coding"/ {
        # gene_nameを抽出
        match($9, /gene_name "([^"]+)"/, gene)
        match($9, /transcript_id "([^"]+)"/, tid)

        if ($7 == "+") {
            # 正鎖: TSSは開始位置
            start = $4 - 2000
            end = $4 + 2000
        } else {
            # 負鎖: TSSは終了位置
            start = $5 - 2000
            end = $5 + 2000
        }

        # 負の値を0に補正
        if (start < 0) start = 0

        # chrプレフィックスを確認
        chr = $1
        if (chr !~ /^chr/) chr = "chr" chr

        print chr "\t" start "\t" end "\t" gene[1] "\t" tid[1] "\t" $7
    }' | \
    sort -k1,1 -k2,2n | \
    uniq > "${PROMOTER_BED}.tmp"

    # 重複領域をマージ（同じ遺伝子の複数転写産物）
    bedtools merge -i "${PROMOTER_BED}.tmp" -c 4,5,6 -o distinct,distinct,distinct > "$PROMOTER_BED"
    rm -f "${PROMOTER_BED}.tmp"

    local count=$(wc -l < "$PROMOTER_BED")
    log_info "[PromoterAI] Created $count promoter regions"
}

#===============================================================================
#                    VCFからプロモーター変異抽出
#===============================================================================

extract_promoter_variants() {
    local input_vcf="$1"
    local output_dir="$2"
    local output_prefix="${3:-promoter_variants}"

    mkdir -p "$output_dir"

    local promoter_vcf="$output_dir/${output_prefix}.vcf.gz"
    local promoter_tsv="$output_dir/${output_prefix}_input.tsv"

    log_info "[PromoterAI] Extracting variants in promoter regions..."

    # 非ASCIIパス対策: パスに日本語等が含まれる場合、一時ディレクトリを使用
    local work_vcf="$input_vcf"
    local work_promoter_vcf="$promoter_vcf"
    local use_temp_path=false

    # パスに非ASCII文字が含まれているかチェック
    if [[ "$output_dir" =~ [^a-zA-Z0-9/_.:=-] ]] || [[ "$input_vcf" =~ [^a-zA-Z0-9/_.:=-] ]]; then
        log_info "[PromoterAI] Non-ASCII path detected, using temp directory for processing"
        use_temp_path=true
        local temp_dir="/tmp/promoterai_$$"
        mkdir -p "$temp_dir"

        # 入力VCFを一時ディレクトリにコピー
        cp "$input_vcf" "$temp_dir/input.vcf.gz" 2>/dev/null || \
            ln -sf "$input_vcf" "$temp_dir/input.vcf.gz"
        [[ -f "${input_vcf}.tbi" ]] && cp "${input_vcf}.tbi" "$temp_dir/input.vcf.gz.tbi" 2>/dev/null || true

        work_vcf="$temp_dir/input.vcf.gz"
        work_promoter_vcf="$temp_dir/promoter.vcf.gz"
    fi

    # プロモーター領域の変異を抽出
    bedtools intersect \
        -a "$work_vcf" \
        -b "$PROMOTER_BED" \
        -wa \
        -header \
    | bgzip -@ ${BGZIP_THREADS:-4} -c > "$work_promoter_vcf"

    tabix -f -p vcf "$work_promoter_vcf"

    local variant_count=$(bcftools view -H "$work_promoter_vcf" 2>/dev/null | wc -l)
    log_info "[PromoterAI] Found $variant_count variants in promoter regions"

    # 結果を元のディレクトリにコピー
    if $use_temp_path; then
        cp "$work_promoter_vcf" "$promoter_vcf"
        cp "${work_promoter_vcf}.tbi" "${promoter_vcf}.tbi" 2>/dev/null || true
    fi

    # PromoterAI入力形式に変換 (TSV: chrom, pos, ref, alt, strand)
    # まず一時BEDファイルを作成（bedtools intersect用）
    local temp_bed="${promoter_tsv%.tsv}_temp.bed"

    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$work_promoter_vcf" 2>/dev/null | \
    awk -F'\t' '{
        # 複数ALTを分割し、BED形式で出力（0-based start）
        n = split($4, alts, ",")
        for (i = 1; i <= n; i++) {
            # BED形式: chr, start(0-based), end, ref, alt
            print $1 "\t" ($2-1) "\t" $2 "\t" $3 "\t" alts[i]
        }
    }' > "$temp_bed"

    # プロモーター情報を用いてstrandを取得
    # ヘッダー行を追加（PromoterAIが必要とする）
    echo -e "chrom\tpos\tref\talt\tstrand" > "$promoter_tsv"

    if [[ -f "$PROMOTER_BED" ]] && [[ -s "$temp_bed" ]]; then
        # bedtools intersectでプロモーター領域のstrand情報を取得
        # 出力: chr, start(0-based), end, ref, alt, p_chr, p_start, p_end, gene, transcript, strand
        bedtools intersect \
            -a "$temp_bed" \
            -b "$PROMOTER_BED" \
            -wa -wb 2>/dev/null | \
        awk -F'\t' '{
            # PromoterAI形式: chr, pos(1-based), ref, alt, strand
            print $1 "\t" $3 "\t" $4 "\t" $5 "\t" $11
        }' | sort >> "$promoter_tsv"
    else
        # プロモーターBEDがない場合はデフォルトで+strand
        awk -F'\t' '{
            # PromoterAI形式: chr, pos(1-based), ref, alt, strand
            print $1 "\t" $3 "\t" $4 "\t" $5 "\t+"
        }' "$temp_bed" | sort >> "$promoter_tsv"
    fi

    # 一時ファイル削除
    rm -f "$temp_bed"

    # 一時ディレクトリのクリーンアップ
    if $use_temp_path && [[ -d "/tmp/promoterai_$$" ]]; then
        rm -rf "/tmp/promoterai_$$"
    fi

    # TSVファイルの内容確認（ヘッダー行を除く）
    local tsv_lines=$(($(wc -l < "$promoter_tsv" 2>/dev/null || echo "1") - 1))
    if [[ $tsv_lines -le 0 ]]; then
        log_warn "[PromoterAI] TSV generation failed or empty"
    else
        log_info "[PromoterAI] Generated TSV with $tsv_lines variants (plus header)"
    fi

    echo "$promoter_tsv"
}

#===============================================================================
#                    PromoterAI実行
#===============================================================================

run_promoterai() {
    local input_tsv="$1"
    local output_dir="$2"
    local ref_fasta="${3:-$REF}"

    local output_tsv="$output_dir/promoterai_scores.tsv"

    if [[ ! -f "$input_tsv" ]] || [[ ! -s "$input_tsv" ]]; then
        log_warn "[PromoterAI] No input variants found"
        return 1
    fi

    local variant_count=$(wc -l < "$input_tsv")
    log_info "[PromoterAI] Running PromoterAI on $variant_count variants..."

    # GPU利用可能性の確認（GPU必須）
    if ! nvidia-smi &>/dev/null; then
        log_error "[PromoterAI] GPU required but not detected!"
        log_error "[PromoterAI] PromoterAI requires NVIDIA GPU for efficient processing."
        log_error "[PromoterAI] Please ensure NVIDIA driver is installed and GPU is available."
        return 1
    fi

    local gpu_name=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)
    local gpu_mem=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader 2>/dev/null | head -1)
    log_info "[PromoterAI] Using GPU: $gpu_name ($gpu_mem)"

    # 処理時間の目安を表示
    local est_time_min=$((variant_count / 60))
    if [[ $est_time_min -lt 1 ]]; then
        est_time_min=1
    fi
    log_info "[PromoterAI] 注意: 処理には約${est_time_min}分かかる見込みです（初回はJITコンパイルのため+30分程度）"

    # PromoterAI実行 (GPU環境変数を設定)
    conda run -n "$PROMOTERAI_CONDA_ENV" bash -c '
        # GPU用CUDAライブラリパスを設定
        export SITE_PACKAGES=$(python -c "import site; print(site.getsitepackages()[0])")
        export CUDNN_PATH="$SITE_PACKAGES/nvidia/cudnn"
        export LD_LIBRARY_PATH="$CUDNN_PATH/lib:$SITE_PACKAGES/nvidia/cublas/lib:$SITE_PACKAGES/nvidia/cuda_runtime/lib:$SITE_PACKAGES/nvidia/cufft/lib:$LD_LIBRARY_PATH"

        promoterai \
            --model_folder "'"$PROMOTERAI_MODEL_DIR"'" \
            --var_file "'"$input_tsv"'" \
            --fasta_file "'"$ref_fasta"'" \
            --input_length 20480
    ' 2>"$output_dir/promoterai.log" || {
            log_error "[PromoterAI] PromoterAI failed. Check $output_dir/promoterai.log"
            return 1
        }

    # 出力ファイルを標準の場所に移動
    local model_name=$(basename "$PROMOTERAI_MODEL_DIR")
    local auto_output="${input_tsv%.tsv}_${model_name}.tsv"
    if [[ -f "$auto_output" ]]; then
        mv "$auto_output" "$output_tsv"
    fi

    log_info "[PromoterAI] Scores saved to $output_tsv"
    echo "$output_tsv"
}

#===============================================================================
#                    結果フィルタリング・優先順位付け
#===============================================================================

filter_promoterai_results() {
    local scores_tsv="$1"
    local output_dir="$2"
    local threshold="${3:-$PROMOTERAI_THRESHOLD_MED}"

    if [[ ! -f "$scores_tsv" ]]; then
        log_warn "[PromoterAI] Scores file not found: $scores_tsv"
        return 1
    fi

    local high_impact="$output_dir/promoterai_high_impact.tsv"
    local summary="$output_dir/promoterai_summary.tsv"

    # ヘッダー作成
    echo -e "CHROM\tPOS\tREF\tALT\tSTRAND\tSCORE\tIMPACT\tDIRECTION" > "$high_impact"

    # スコアでフィルタリング
    awk -v high="$PROMOTERAI_THRESHOLD_HIGH" \
        -v med="$PROMOTERAI_THRESHOLD_MED" \
        -v low="$PROMOTERAI_THRESHOLD_LOW" \
        -F'\t' '
    NR > 1 {
        score = $6  # scoreカラム（6番目と仮定）
        abs_score = (score < 0) ? -score : score

        # 影響レベルの判定
        if (abs_score >= high) {
            impact = "HIGH"
        } else if (abs_score >= med) {
            impact = "MEDIUM"
        } else if (abs_score >= low) {
            impact = "LOW"
        } else {
            next  # 閾値以下はスキップ
        }

        # 発現変化の方向
        direction = (score < 0) ? "DOWN" : "UP"

        print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" score "\t" impact "\t" direction
    }' "$scores_tsv" | sort -t$'\t' -k6 -g -r >> "$high_impact"

    # サマリー統計
    local total=$(tail -n +2 "$scores_tsv" | wc -l)
    local high_count=$(awk -F'\t' '$7=="HIGH"' "$high_impact" | wc -l)
    local med_count=$(awk -F'\t' '$7=="MEDIUM"' "$high_impact" | wc -l)
    local low_count=$(awk -F'\t' '$7=="LOW"' "$high_impact" | wc -l)
    local up_count=$(awk -F'\t' '$8=="UP"' "$high_impact" | wc -l)
    local down_count=$(awk -F'\t' '$8=="DOWN"' "$high_impact" | wc -l)

    cat > "$summary" << EOF
PromoterAI Analysis Summary
===========================
Total variants analyzed: $total
High impact (|score| >= $PROMOTERAI_THRESHOLD_HIGH): $high_count
Medium impact (|score| >= $PROMOTERAI_THRESHOLD_MED): $med_count
Low impact (|score| >= $PROMOTERAI_THRESHOLD_LOW): $low_count

Direction of expression change:
- Upregulation: $up_count
- Downregulation: $down_count

Threshold settings:
- High: $PROMOTERAI_THRESHOLD_HIGH
- Medium: $PROMOTERAI_THRESHOLD_MED
- Low: $PROMOTERAI_THRESHOLD_LOW
EOF

    log_info "[PromoterAI] High impact variants: $high_count"
    log_info "[PromoterAI] Summary saved to $summary"

    echo "$high_impact"
}

#===============================================================================
#                    VCFにPromoterAIスコアを追加
#===============================================================================

annotate_vcf_with_promoterai() {
    local input_vcf="$1"
    local scores_tsv="$2"
    local output_vcf="$3"

    if [[ ! -f "$scores_tsv" ]]; then
        log_warn "[PromoterAI] Scores file not found, copying input VCF"
        cp "$input_vcf" "$output_vcf"
        return 0
    fi

    log_info "[PromoterAI] Annotating VCF with PromoterAI scores..."

    # スコアをBED形式に変換（bcftools annotate用）
    local scores_bed="${scores_tsv%.tsv}.bed.gz"

    awk -F'\t' 'NR > 1 {
        # BED形式: chrom, start (0-based), end, score
        print $1 "\t" ($2-1) "\t" $2 "\t" $6
    }' "$scores_tsv" | \
    sort -k1,1 -k2,2n | \
    bgzip -c > "$scores_bed"

    tabix -f -p bed "$scores_bed"

    # VCFヘッダーにPromoterAI情報を追加
    local header_file="${output_vcf%.vcf.gz}_header.txt"
    echo '##INFO=<ID=PromoterAI,Number=1,Type=Float,Description="PromoterAI score: predicted effect on gene expression (-1 to +1)">' > "$header_file"

    bcftools annotate \
        -a "$scores_bed" \
        -c CHROM,FROM,TO,PromoterAI \
        -h "$header_file" \
        -Oz -o "$output_vcf" \
        "$input_vcf"

    tabix -f -p vcf "$output_vcf"

    rm -f "$header_file" "$scores_bed" "$scores_bed.tbi"

    log_info "[PromoterAI] Annotated VCF: $output_vcf"
}

#===============================================================================
#                    Excel出力
#===============================================================================

promoterai_to_excel() {
    local high_impact_tsv="$1"
    local output_xlsx="$2"

    if [[ ! -f "$high_impact_tsv" ]]; then
        log_warn "[PromoterAI] High impact TSV not found"
        return 1
    fi

    log_info "[PromoterAI] Creating Excel report..."

    conda run -n "$PROMOTERAI_CONDA_ENV" python3 - "$high_impact_tsv" "$output_xlsx" << 'EOF'
import pandas as pd
import sys
from openpyxl.utils import get_column_letter

input_tsv = sys.argv[1]
output_file = sys.argv[2]

df = pd.read_csv(input_tsv, sep='\t')

if len(df) > 0:
    # スコアの絶対値でソート
    df['ABS_SCORE'] = df['SCORE'].abs()
    df = df.sort_values('ABS_SCORE', ascending=False).drop('ABS_SCORE', axis=1)

    with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='PromoterAI_Results', index=False)

        # カラム幅調整
        worksheet = writer.sheets['PromoterAI_Results']
        for i, col in enumerate(df.columns):
            max_length = max(df[col].astype(str).map(len).max(), len(col)) + 2
            worksheet.column_dimensions[get_column_letter(i + 1)].width = min(max_length, 30)

    print(f"Excel report saved: {output_file}")
else:
    print("No high impact variants to export")
EOF

    log_info "[PromoterAI] Excel report: $output_xlsx"
}

#===============================================================================
#                    メイン解析関数
#===============================================================================

step_promoterai_analysis() {
    local input_vcf="$1"
    local output_dir="$2"
    local sample_name="${3:-sample}"

    log_step "PromoterAI Analysis: Promoter Variant Expression Impact Prediction"

    local start=$(start_timer)

    mkdir -p "$output_dir/promoterai"
    local promoterai_dir="$output_dir/promoterai"

    # 1. 環境セットアップ
    if ! setup_promoterai_env; then
        log_error "[PromoterAI] Environment setup failed"
        return 1
    fi

    # 2. プロモーター領域変異の抽出
    local promoter_tsv=$(extract_promoter_variants "$input_vcf" "$promoterai_dir" "${sample_name}_promoter")

    if [[ ! -s "$promoter_tsv" ]]; then
        log_info "[PromoterAI] No promoter variants found, skipping"
        return 0
    fi

    # 3. PromoterAI実行
    local scores_tsv=$(run_promoterai "$promoter_tsv" "$promoterai_dir" "$REF")

    if [[ ! -f "$scores_tsv" ]]; then
        log_error "[PromoterAI] PromoterAI execution failed"
        return 1
    fi

    # 4. 結果フィルタリング
    local high_impact_tsv=$(filter_promoterai_results "$scores_tsv" "$promoterai_dir")

    # 5. VCFアノテーション
    local annotated_vcf="$promoterai_dir/${sample_name}_promoterai_annotated.vcf.gz"
    annotate_vcf_with_promoterai "$input_vcf" "$scores_tsv" "$annotated_vcf"

    # 6. Excel出力
    promoterai_to_excel "$high_impact_tsv" "$promoterai_dir/${sample_name}_promoterai.xlsx"

    local elapsed=$(end_timer $start)
    record_timing "PromoterAI" "Promoter Expression Analysis" "$elapsed"
    log_done "[PromoterAI] Analysis completed in $(format_time $elapsed)"

    return 0
}

#===============================================================================
#                    フォールバックExcel作成（PromoterAIスコアリング失敗時）
#===============================================================================

create_fallback_excel_from_vcf() {
    local promoter_vcf="$1"
    local output_dir="$2"
    local output_prefix="${3:-promoter_variants}"

    local excel_dir="$output_dir/excel"
    mkdir -p "$excel_dir"

    local output_xlsx="$excel_dir/${output_prefix}.xlsx"
    local summary_xlsx="$excel_dir/${output_prefix}_summary.xlsx"

    if [[ ! -f "$promoter_vcf" ]]; then
        log_warn "[PromoterAI] Promoter VCF not found: $promoter_vcf"
        return 1
    fi

    log_info "[PromoterAI] Creating fallback Excel from VCF (PromoterAI scoring not available)..."

    # VCFからTSVを抽出
    local temp_tsv="/tmp/promoterai_fallback_$$.tsv"

    # VEPアノテーションがあるか確認
    local has_vep=$(bcftools view -h "$promoter_vcf" 2>/dev/null | grep -c "CSQ=" || echo "0")

    if [[ $has_vep -gt 0 ]]; then
        # VEPアノテーション付きVCF
        log_info "[PromoterAI] Extracting VEP annotations from VCF..."

        # CSQフィールドの形式を取得
        local csq_format=$(bcftools view -h "$promoter_vcf" 2>/dev/null | grep "^##INFO=<ID=CSQ" | sed 's/.*Format: //' | sed 's/">.*//')

        # CSQフィールドの位置を計算
        IFS='|' read -ra fields <<< "$csq_format"

        local gene_idx=0 impact_idx=0 consequence_idx=0 symbol_idx=0
        for i in "${!fields[@]}"; do
            case "${fields[$i]}" in
                "Gene") gene_idx=$((i+1)) ;;
                "IMPACT") impact_idx=$((i+1)) ;;
                "Consequence") consequence_idx=$((i+1)) ;;
                "SYMBOL") symbol_idx=$((i+1)) ;;
            esac
        done

        # インデックスが見つからない場合の警告
        if [[ $gene_idx -eq 0 ]] && [[ $symbol_idx -eq 0 ]]; then
            log_warn "[PromoterAI] CSQ field indices not found (Gene=$gene_idx, SYMBOL=$symbol_idx)"
            log_warn "[PromoterAI] CSQ format: $csq_format"
        fi

        # bcftools queryでTSV抽出
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ\n' "$promoter_vcf" 2>/dev/null | \
        awk -v limit=100000 -v warnfile="$temp_tsv.truncated" 'NR <= limit; NR == limit+1 { print "TRUNCATED" > warnfile; print "WARNING: Output truncated at 100,000 lines" > "/dev/stderr" }' | \
        awk -F'\t' -v gene_idx="$gene_idx" -v impact_idx="$impact_idx" \
                   -v consequence_idx="$consequence_idx" -v symbol_idx="$symbol_idx" '
        BEGIN {
            print "CHROM\tPOS\tREF\tALT\tGENE\tSYMBOL\tCONSEQUENCE\tIMPACT"
        }
        {
            # CSQフィールドをパイプ区切りレコード境界で分割
            # CSQ内のカンマはconsequence内にも存在するため、単純なカンマ分割は不正確
            # 最初のパイプ区切りレコードを取得（最初の完全なトランスクリプト注釈）
            csq_raw = $5
            # 最初のトランスクリプト注釈のみ取得
            # VEP CSQ: transcript1|field|...,transcript2|field|... のパターン
            # カンマで区切られた最初のトランスクリプトを抽出してからパイプで分割
            comma_idx = index(csq_raw, ",")
            if (comma_idx > 0) {
                first_transcript = substr(csq_raw, 1, comma_idx - 1)
            } else {
                first_transcript = csq_raw
            }
            n = split(first_transcript, csq, "|")

            gene = (gene_idx > 0 && gene_idx <= n) ? csq[gene_idx] : "."
            symbol = (symbol_idx > 0 && symbol_idx <= n) ? csq[symbol_idx] : "."
            consequence = (consequence_idx > 0 && consequence_idx <= n) ? csq[consequence_idx] : "."
            impact = (impact_idx > 0 && impact_idx <= n) ? csq[impact_idx] : "."

            print $1 "\t" $2 "\t" $3 "\t" $4 "\t" gene "\t" symbol "\t" consequence "\t" impact
        }' > "$temp_tsv"
    else
        # VEPアノテーションなしVCF
        log_info "[PromoterAI] Creating basic Excel (no VEP annotations)..."

        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$promoter_vcf" 2>/dev/null | \
        awk -v limit=100000 -v warnfile="$temp_tsv.truncated" 'NR <= limit; NR == limit+1 { print "TRUNCATED" > warnfile; print "WARNING: Output truncated at 100,000 lines" > "/dev/stderr" }' | \
        awk 'BEGIN {print "CHROM\tPOS\tREF\tALT"} {print}' > "$temp_tsv"
    fi

    if [[ -f "$temp_tsv.truncated" ]]; then
        log_warn "[PromoterAI] WARNING: Output was truncated at 100,000 lines. Some variants may be missing."
        rm -f "$temp_tsv.truncated"
    fi

    local variant_count=$(($(wc -l < "$temp_tsv") - 1))
    log_info "[PromoterAI] Processing $variant_count promoter variants..."

    # Python でExcel作成
    python3 - "$temp_tsv" "$output_xlsx" "$summary_xlsx" << 'PYEOF'
import pandas as pd
import sys
from openpyxl.utils import get_column_letter

temp_tsv = sys.argv[1]
output_xlsx = sys.argv[2]
summary_xlsx = sys.argv[3]

try:
    df = pd.read_csv(temp_tsv, sep='\t')

    if len(df) == 0:
        print("No variants found")
        sys.exit(0)

    # メインExcel
    with pd.ExcelWriter(output_xlsx, engine='openpyxl') as writer:
        df.to_excel(writer, sheet_name='Promoter_Variants', index=False)

        worksheet = writer.sheets['Promoter_Variants']
        for i, col in enumerate(df.columns):
            max_len = max(df[col].astype(str).map(len).max(), len(col)) + 2
            worksheet.column_dimensions[get_column_letter(i + 1)].width = min(max_len, 40)

    print(f"Main Excel: {output_xlsx} ({len(df)} variants)")

    # Impact別サマリー
    if 'IMPACT' in df.columns:
        impact_summary = df['IMPACT'].value_counts().reset_index()
        impact_summary.columns = ['IMPACT', 'COUNT']
        impact_summary = impact_summary.sort_values('COUNT', ascending=False)

        # Consequence別サマリー
        if 'CONSEQUENCE' in df.columns:
            conseq_summary = df['CONSEQUENCE'].value_counts().head(20).reset_index()
            conseq_summary.columns = ['CONSEQUENCE', 'COUNT']
        else:
            conseq_summary = pd.DataFrame()

        with pd.ExcelWriter(summary_xlsx, engine='openpyxl') as writer:
            impact_summary.to_excel(writer, sheet_name='Impact_Summary', index=False)
            if len(conseq_summary) > 0:
                conseq_summary.to_excel(writer, sheet_name='Consequence_Summary', index=False)

        print(f"Summary Excel: {summary_xlsx}")

        # HIGH impact数を表示
        high_count = len(df[df['IMPACT'] == 'HIGH']) if 'IMPACT' in df.columns else 0
        print(f"HIGH impact variants: {high_count}")

except (ValueError, KeyError, IOError, pd.errors.EmptyDataError) as e:
    print(f"Error: {e}", file=sys.stderr)
    sys.exit(1)
PYEOF

    rm -f "$temp_tsv"

    if [[ -f "$output_xlsx" ]]; then
        log_info "[PromoterAI] Fallback Excel created: $output_xlsx"
        return 0
    else
        log_warn "[PromoterAI] Failed to create fallback Excel"
        return 1
    fi
}

#===============================================================================
#                    ユーティリティ関数
#===============================================================================

# ログ関数（メインパイプラインに存在しない場合のフォールバック）
# 重要: stderrに出力して、関数の戻り値（stdout）と混在しないようにする
if ! type log_info &>/dev/null; then
    log_info() { echo -e "\033[34m[INFO]\033[0m $1" >&2; }
    log_warn() { echo -e "\033[33m[WARN]\033[0m $1" >&2; }
    log_error() { echo -e "\033[31m[ERROR]\033[0m $1" >&2; }
    log_done() { echo -e "\033[32m[DONE]\033[0m $1" >&2; }
    log_step() { echo -e "\n\033[36m=== $1 ===\033[0m" >&2; }
fi

if ! type start_timer &>/dev/null; then
    start_timer() { date +%s; }
    end_timer() { echo $(( $(date +%s) - $1 )); }
    format_time() { printf '%02d:%02d:%02d' $(($1/3600)) $(($1%3600/60)) $(($1%60)); }
    record_timing() { echo "$1: $2 ($3s)"; }
fi

# エクスポート
export -f setup_promoterai_env
export -f create_promoter_bed
export -f extract_promoter_variants
export -f run_promoterai
export -f filter_promoterai_results
export -f annotate_vcf_with_promoterai
export -f promoterai_to_excel
export -f step_promoterai_analysis
export -f create_fallback_excel_from_vcf
