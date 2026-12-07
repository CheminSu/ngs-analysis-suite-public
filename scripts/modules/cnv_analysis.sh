#!/bin/bash
#===============================================================================
# NGS Pipeline - CNV Analysis Module
# コピー数変異解析モジュール
#
# 対応ツール:
#   - CNVkit (WES/WGS両対応、軽量・高速)
#   - GATK gCNV (GATKスタック統合、高精度)
#   - xHMM (WES特化、推奨)
#   - ClinCNV (臨床向け、WES/WGS対応)
#   - Excavator2 (WES特化、高感度)
#
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh" 2>/dev/null || true
source "${SCRIPT_DIR}/utils.sh" 2>/dev/null || true

#===============================================================================
#                    ログ関数（フォールバック定義）
#===============================================================================
# メインパイプラインから呼び出される場合はそちらの定義が優先される

if ! type log_info &>/dev/null; then
    log_info()  { echo -e "\033[34m[INFO]\033[0m $(date '+%H:%M:%S') $1"; }
fi
if ! type log_warn &>/dev/null; then
    log_warn()  { echo -e "\033[33m[WARN]\033[0m $(date '+%H:%M:%S') $1"; }
fi
if ! type log_error &>/dev/null; then
    log_error() { echo -e "\033[31m[ERROR]\033[0m $(date '+%H:%M:%S') $1"; }
fi
if ! type log_done &>/dev/null; then
    log_done()  { echo -e "\033[32m[DONE]\033[0m $(date '+%H:%M:%S') $1"; }
fi
if ! type log_step &>/dev/null; then
    log_step()  { echo -e "\n\033[36m=== $1 ===\033[0m"; }
fi
if ! type start_timer &>/dev/null; then
    start_timer() { date +%s; }
fi
if ! type end_timer &>/dev/null; then
    end_timer() { echo $(( $(date +%s) - $1 )); }
fi
if ! type format_time &>/dev/null; then
    format_time() { printf '%02d:%02d:%02d' $(($1/3600)) $(($1%3600/60)) $(($1%60)); }
fi
if ! type record_timing &>/dev/null; then
    record_timing() { echo "[TIMING] Step $1: $2 - ${3}s"; }
fi

#===============================================================================
#                    CNVkit (WES/WGS両対応)
#===============================================================================
# 特徴:
#   - WES/WGS両対応
#   - 正常コントロールなしでも実行可能
#   - 視覚化機能が充実
#   - 軽量で高速

run_cnvkit() {
    local tumor_bam="$1"
    local output_dir="$2"
    local ref="$3"
    local mode="${4:-wgs}"           # wgs or wes
    local target_bed="${5:-}"        # WESの場合のターゲットBED
    local normal_bams="${6:-}"       # コントロールBAM (スペース区切り)
    local threads="${7:-$CNVKIT_THREADS}"

    local sample_id=$(basename "$tumor_bam" .bam)
    local cnvkit_dir="$output_dir/cnvkit_${sample_id}"

    log_step "Running CNVkit on $sample_id (mode: $mode)"

    mkdir -p "$cnvkit_dir"

    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_CNVKIT:-CNVkit_env}"

        local cnvkit_opts=(
            "$tumor_bam"
            --output-dir "$cnvkit_dir"
            --fasta "$ref"
            --processes "$threads"
        )

        if [[ "$mode" == "wes" ]] && [[ -n "$target_bed" ]]; then
            cnvkit_opts+=(--targets "$target_bed")
            cnvkit_opts+=(--method hybrid)
        else
            cnvkit_opts+=(--method wgs)
        fi

        if [[ -n "$normal_bams" ]]; then
            # スペース区切りのBAMパスを配列に分割して安全に渡す
            IFS=' ' read -ra normal_bam_array <<< "$normal_bams"
            cnvkit_opts+=(--normal "${normal_bam_array[@]}")
        fi

        cnvkit.py batch "${cnvkit_opts[@]}"

    ) || {
        log_error "CNVkit failed for $sample_id"
        return 1
    }

    # 結果の処理
    local cns_file="$cnvkit_dir/${sample_id}.cns"
    if [[ -f "$cns_file" ]]; then
        # CNVコール
        (
            source ~/miniconda3/etc/profile.d/conda.sh
            conda activate "${CONDA_ENV_CNVKIT:-CNVkit_env}"

            cnvkit.py call "$cns_file" -o "$cnvkit_dir/${sample_id}.call.cns"

            # VCF出力
            cnvkit.py export vcf "$cnvkit_dir/${sample_id}.call.cns" \
                -o "$cnvkit_dir/${sample_id}_cnv.vcf"
            bgzip -f "$cnvkit_dir/${sample_id}_cnv.vcf"
            tabix -p vcf "$cnvkit_dir/${sample_id}_cnv.vcf.gz"

            # プロット生成
            cnvkit.py scatter "$cns_file" \
                -s "$cnvkit_dir/${sample_id}.cns" "$cnvkit_dir/${sample_id}.cnr" \
                -o "$cnvkit_dir/${sample_id}_scatter.png" 2>/dev/null || true

            cnvkit.py diagram "$cns_file" \
                -o "$cnvkit_dir/${sample_id}_diagram.pdf" 2>/dev/null || true
        )

        local cnv_count=$(grep -v "^chromosome" "$cnvkit_dir/${sample_id}.call.cns" 2>/dev/null | wc -l || echo "0")
        log_done "CNVkit completed: $cnv_count segments"
    else
        log_warn "CNVkit completed but no .cns file found"
    fi

    return 0
}

#===============================================================================
#                    GATK gCNV (GATKスタック統合)
#===============================================================================
# 特徴:
#   - GATKスタックとの統合
#   - 機械学習ベースの高精度検出
#   - コホートモード対応
#   - 品質スコアの詳細な出力

run_gatk_gcnv() {
    local bam="$1"
    local output_dir="$2"
    local ref="$3"
    local intervals="$4"        # インターバルリスト
    local ploidy_model="$5"     # 既存のPloidy model (オプション)
    local cnv_model="$6"        # 既存のCNV model (オプション)
    local counts_dir="${7:-}"   # 追加countsファイルのディレクトリ (オプション)

    local sample_id=$(basename "$bam" .bam)
    local gcnv_dir="$output_dir/gatk_gcnv_${sample_id}"

    log_step "Running GATK gCNV on $sample_id"

    mkdir -p "$gcnv_dir"

    # Read counts収集
    local counts_file="$gcnv_dir/${sample_id}.counts.hdf5"
    if [[ ! -f "$counts_file" ]]; then
        log_info "Collecting read counts..."
        gatk CollectReadCounts \
            -I "$bam" \
            -R "$ref" \
            -L "$intervals" \
            --interval-merging-rule OVERLAPPING_ONLY \
            -O "$counts_file" || {
            log_error "CollectReadCounts failed"
            return 1
        }
    fi

    # Ploidy determination (モデルがない場合)
    local ploidy_dir="$gcnv_dir/ploidy"
    if [[ -z "$ploidy_model" ]]; then
        log_info "Determining ploidy..."
        mkdir -p "$ploidy_dir"

        # Ploidy priorsファイルを自動生成（GRCh38標準値）
        local ploidy_priors_file="$gcnv_dir/contig_ploidy_priors.tsv"
        if [[ ! -f "$ploidy_priors_file" ]]; then
            log_info "Generating contig ploidy priors for GRCh38..."
            {
                echo -e "CONTIG_NAME\tPLOIDY_PRIOR_0\tPLOIDY_PRIOR_1\tPLOIDY_PRIOR_2\tPLOIDY_PRIOR_3"
                for chr in $(seq 1 22); do
                    echo -e "chr${chr}\t0.01\t0.01\t0.97\t0.01"
                done
                echo -e "chrX\t0.01\t0.49\t0.49\t0.01"
                echo -e "chrY\t0.50\t0.49\t0.005\t0.005"
            } > "$ploidy_priors_file"
        fi

        gatk DetermineGermlineContigPloidy \
            -I "$counts_file" \
            --contig-ploidy-priors "$ploidy_priors_file" \
            -O "$ploidy_dir" \
            --output-prefix "$sample_id" || {
            log_error "DetermineGermlineContigPloidy failed. gCNV cannot proceed without ploidy model."
            return 1
        }
    fi

    # gCNV calling
    log_info "Running gCNV caller..."
    local gcnv_output="$gcnv_dir/gcnv_calls"
    mkdir -p "$gcnv_output"

    # 複数のcountsファイルが存在する場合はCOHORTモード
    local run_mode="CASE"
    local counts_files_array=("$counts_file")
    # 明示的にcounts_dirが指定された場合、そのディレクトリ内の全countsファイルを検索
    if [[ -n "$counts_dir" ]] && [[ -d "$counts_dir" ]]; then
        local additional_counts
        additional_counts=($(find "$counts_dir" -name "*.counts.hdf5" -type f 2>/dev/null))
        if [[ ${#additional_counts[@]} -gt 1 ]]; then
            run_mode="COHORT"
            counts_files_array=("${additional_counts[@]}")
            log_info "Found ${#additional_counts[@]} count files in $counts_dir, using COHORT mode"
        fi
    else
        log_info "No counts_dir specified, running in CASE mode (single sample)"
    fi

    if [[ "$run_mode" == "CASE" ]] && [[ -z "${cnv_model:-}" ]]; then
        log_warn "gCNV CASE mode requires a pre-trained model (--model). Results may be suboptimal."
    fi

    local gcnv_opts=(
        --run-mode "$run_mode"
    )
    # 全countsファイルを-Iオプションとして追加
    for cf in "${counts_files_array[@]}"; do
        gcnv_opts+=(-I "$cf")
    done
    gcnv_opts+=(
        --contig-ploidy-calls "${ploidy_dir}/${sample_id}-calls"
        --output "$gcnv_output"
        --output-prefix "$sample_id"
    )

    if [[ -n "$cnv_model" ]]; then
        gcnv_opts+=(--model "$cnv_model")
    fi

    gatk GermlineCNVCaller "${gcnv_opts[@]}" || {
        log_error "GermlineCNVCaller failed"
        return 1
    }

    # PostprocessGermlineCNVCalls
    log_info "Postprocessing CNV calls..."
    gatk PostprocessGermlineCNVCalls \
        --model-shard-path "$gcnv_output/${sample_id}-model" \
        --calls-shard-path "$gcnv_output/${sample_id}-calls" \
        --sample-index 0 \
        --autosomal-ref-copy-number 2 \
        --contig-ploidy-calls "${ploidy_dir}/${sample_id}-calls" \
        --output-genotyped-intervals "$gcnv_dir/${sample_id}_intervals.vcf.gz" \
        --output-genotyped-segments "$gcnv_dir/${sample_id}_segments.vcf.gz" || {
        log_warn "PostprocessGermlineCNVCalls failed"
    }

    log_done "GATK gCNV completed"
    return 0
}

#===============================================================================
#                    xHMM (WES特化)
#===============================================================================
# 特徴:
#   - WES (Whole Exome Sequencing) に特化
#   - 複数サンプルのコホート解析
#   - PCA正規化による高精度検出

run_xhmm() {
    local bam_list="$1"         # BAMファイルリスト
    local output_dir="$2"
    local ref="$3"
    local target_bed="$4"
    local sample_id="${5:-cohort}"

    log_step "Running xHMM on $sample_id"

    local xhmm_dir="$output_dir/xhmm_${sample_id}"
    mkdir -p "$xhmm_dir"

    # GATKでDepth of Coverage計算
    log_info "Calculating depth of coverage..."
    while IFS= read -r bam; do
        local bam_id=$(basename "$bam" .bam)
        gatk DepthOfCoverage \
            -I "$bam" \
            -R "$ref" \
            -L "$target_bed" \
            -O "$xhmm_dir/${bam_id}.DATA" \
            --omit-depth-output-at-each-base || continue
    done < "$bam_list"

    # xHMM実行
    log_info "Running xHMM..."
    (
        cd "$xhmm_dir"

        # マトリックス作成
        xhmm --mergeGATKdepths \
            --GATKdepths *.DATA.sample_interval_summary \
            -o merged.RD.txt

        # フィルタリング
        xhmm --matrix -r merged.RD.txt \
            --centerData --centerType target \
            --zScoreData -o merged.filtered.RD.txt \
            --outputExcludedTargets filtered_targets.txt \
            --outputExcludedSamples filtered_samples.txt \
            --maxSdTargetRD 30 --maxMeanTargetRD 500 \
            --minMeanTargetRD 10 --minMeanSampleRD 25 \
            --maxSdSampleRD 150

        # PCA正規化
        xhmm --PCA -r merged.filtered.RD.txt \
            --PCAfiles merged.PCA

        # 正規化
        xhmm --normalize -r merged.filtered.RD.txt \
            --PCAfiles merged.PCA \
            --normalizeOutput merged.normalized.RD.txt \
            --PCnormalizeMethod PVE_mean --PVE_mean_factor 0.7

        # Z-score
        xhmm --matrix -r merged.normalized.RD.txt \
            --zScoreData -o merged.normalized.zscore.RD.txt

        # xHMMパラメータファイルを生成（デフォルト値）
        if [[ ! -f params.txt ]]; then
            cat > params.txt << 'XHMM_PARAMS'
1e-08	6	70	-3	1.00
XHMM_PARAMS
        fi

        # CNVコール
        xhmm --discover -p params.txt \
            -r merged.normalized.zscore.RD.txt \
            -R merged.filtered.RD.txt \
            -c xcnv.txt \
            -a aux_xcnv.txt
    ) || {
        log_error "xHMM failed"
        return 1
    }

    if [[ -f "$xhmm_dir/xcnv.txt" ]]; then
        local cnv_count=$(wc -l < "$xhmm_dir/xcnv.txt")
        log_done "xHMM completed: $((cnv_count - 1)) CNVs detected"
    fi

    return 0
}

#===============================================================================
#                    CNV結果の統合
#===============================================================================

merge_cnv_results() {
    local output_dir="$1"
    local sample_id="$2"

    log_step "Merging CNV results for $sample_id"

    local merged_vcf="$output_dir/${sample_id}_merged_cnv.vcf"
    local vcf_files=()

    # 各ツールのVCFを収集
    for vcf in "$output_dir"/cnvkit_*/*.vcf.gz "$output_dir"/gatk_gcnv_*/*_segments.vcf.gz; do
        [[ -f "$vcf" ]] && vcf_files+=("$vcf")
    done

    if [[ ${#vcf_files[@]} -eq 0 ]]; then
        log_warn "No CNV VCF files found to merge"
        return 1
    fi

    if [[ ${#vcf_files[@]} -eq 1 ]]; then
        cp "${vcf_files[0]}" "$output_dir/${sample_id}_merged_cnv.vcf.gz"
        cp "${vcf_files[0]}.tbi" "$output_dir/${sample_id}_merged_cnv.vcf.gz.tbi" 2>/dev/null || \
            tabix -p vcf "$output_dir/${sample_id}_merged_cnv.vcf.gz"
    else
        bcftools merge --force-samples "${vcf_files[@]}" 2>/dev/null | bcftools sort | bgzip -c > "$output_dir/${sample_id}_merged_cnv.vcf.gz"
        tabix -p vcf "$output_dir/${sample_id}_merged_cnv.vcf.gz"
    fi

    log_done "CNV results merged"
    return 0
}

#===============================================================================
#                    ClinCNV (臨床向けCNV解析)
#===============================================================================
# 特徴:
#   - 臨床グレードの精度
#   - WES/WGS両対応
#   - コホートベースの正規化
#   - 詳細な品質スコア出力
#   - de novo CNV検出に最適化
#
# 必要なファイル:
#   - コホートカバレッジ: /data/extradrive3/ctr/clincnv_cohort/merged/normal_cohort.cov
#   - GC-annotated BED: /data/extradrive3/ctr/clincnv_cohort/bed/regions_gc.bed

# ClinCNV用デフォルトパス
CLINCNV_COHORT_COV="${CLINCNV_COHORT_COV:-/data/extradrive3/ctr/clincnv_cohort/merged/normal_cohort_nochrM.cov}"
CLINCNV_GC_BED="${CLINCNV_GC_BED:-/data/extradrive3/ctr/clincnv_cohort/bed/regions_gc_nochrM.bed}"

run_clincnv() {
    local bam="$1"
    local output_dir="$2"
    local ref="$3"
    local target_bed="${4:-}"          # WESの場合のターゲットBED (オプション)
    local cohort_cov="${5:-$CLINCNV_COHORT_COV}"  # コホートカバレッジファイル
    local threads="${6:-8}"
    local mode="${7:-germline}"        # germline or somatic

    local sample_id=$(basename "$bam" .bam)
    local clincnv_dir="$output_dir/clincnv_${sample_id}"

    log_step "Running ClinCNV on $sample_id (mode: $mode)"

    # コホートカバレッジの確認
    if [[ ! -f "$cohort_cov" ]]; then
        log_error "ClinCNV cohort coverage not found: $cohort_cov"
        log_error "Run setup_clincnv_cohort.sh first to create cohort coverage"
        return 1
    fi

    # GC-annotated BEDの確認
    local gc_bed="${CLINCNV_GC_BED}"
    if [[ -n "$target_bed" ]] && [[ -f "$target_bed" ]]; then
        gc_bed="$target_bed"
    fi
    if [[ ! -f "$gc_bed" ]]; then
        log_error "ClinCNV GC-annotated BED not found: $gc_bed"
        return 1
    fi

    mkdir -p "$clincnv_dir"/{coverage,results}

    # ClinCNV conda環境
    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_CLINCNV:-clincnv_r36}"

        local CLINCNV_PATH="${CLINCNV_PATH:-/home/user/NGS/tools/clincnv}"

        # 1. テストサンプルのカバレッジ計算
        log_info "Calculating coverage for test sample..."
        local sample_cov="$clincnv_dir/coverage/${sample_id}.cov"

        if [[ ! -f "$clincnv_dir/coverage/${sample_id}.regions.bed.gz" ]]; then
            if [[ -n "$target_bed" ]] && [[ -f "$target_bed" ]]; then
                # WESモード
                mosdepth -t "$threads" -b "$target_bed" -n -x \
                    "$clincnv_dir/coverage/${sample_id}" "$bam"
            else
                # WGSモード (1kbウィンドウ - コホートと同じ)
                mosdepth -t "$threads" -n -x --by 1000 \
                    "$clincnv_dir/coverage/${sample_id}" "$bam"
            fi
        fi

        # mosdepth出力をClinCNV形式に変換（標準染色体のみ、chrM除外）
        if [[ -f "$clincnv_dir/coverage/${sample_id}.regions.bed.gz" ]]; then
            zcat "$clincnv_dir/coverage/${sample_id}.regions.bed.gz" | \
                awk -F'\t' 'BEGIN{OFS="\t"} /^chr([1-9]|1[0-9]|2[0-2]|X|Y)\t/ {print $1, $2, $3, $4}' > "$sample_cov"
        else
            log_error "mosdepth failed to generate coverage"
            return 1
        fi

        # サンプルカバレッジの行数確認
        local sample_rows=$(wc -l < "$sample_cov")
        local cohort_rows=$(($(wc -l < "$cohort_cov") - 1))  # ヘッダー除く
        log_info "Sample coverage rows: $sample_rows, Cohort rows: $cohort_rows"

        if [[ "$sample_rows" -ne "$cohort_rows" ]]; then
            log_warn "Row count mismatch: sample=$sample_rows, cohort=$cohort_rows"
        fi

        # 2. サンプルカバレッジをコホートにマージ
        log_info "Merging sample coverage with cohort..."
        local merged_cov="$clincnv_dir/coverage/merged_with_sample.cov"

        # コホートカバレッジのヘッダーを取得してサンプル列を追加
        head -1 "$cohort_cov" | awk -v sample="$sample_id" '{print $0"\t"sample}' > "$merged_cov"

        # データ行をマージ (Python使用 - 確実なマージ)
        python3 - "$cohort_cov" "$sample_cov" "$merged_cov" << 'PYEOF'
import sys

cohort_file = sys.argv[1]
sample_file = sys.argv[2]
output_file = sys.argv[3]

# サンプルカバレッジの4列目を読み込み
sample_vals = []
with open(sample_file, 'r') as f:
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) >= 4:
            sample_vals.append(parts[3])

# コホートファイルを読んでサンプル列を追加
with open(cohort_file, 'r') as fin, open(output_file, 'a') as fout:
    next(fin)  # ヘッダーをスキップ（既に書き込み済み）
    for idx, line in enumerate(fin):
        line = line.rstrip('\n')
        if idx < len(sample_vals):
            fout.write(f"{line}\t{sample_vals[idx]}\n")
        else:
            fout.write(f"{line}\t0.00\n")  # 欠損値は0で埋める
PYEOF

        log_info "Merged coverage: $(wc -l < "$merged_cov") rows, $(head -1 "$merged_cov" | awk '{print NF}') columns"

        # 3. ClinCNV実行
        log_info "Running ClinCNV CNV calling for sample: $sample_id"

        # 小コホート向けにクラスターファイルを自動生成（UMAPエラー回避）
        local cluster_file="$clincnv_dir/cluster.txt"
        head -1 "$merged_cov" | tr '\t' '\n' | tail -n +4 | while read sample_name; do
            echo -e "${sample_name}\t1"
        done > "$cluster_file"
        log_info "Created cluster file with $(wc -l < "$cluster_file") samples"

        Rscript "$CLINCNV_PATH/clinCNV.R" \
            --normal "$merged_cov" \
            --out "$clincnv_dir/results" \
            --bed "$gc_bed" \
            --folderWithScript "$CLINCNV_PATH" \
            --numberOfThreads "$threads" \
            --colNum 4 \
            --normalSample "$sample_id" \
            --hg38 \
            --clusterProvided "$cluster_file" \
            --minimumNumOfElemsInCluster 1 \
            2>"$clincnv_dir/clincnv.log" || {
            log_warn "ClinCNV calling failed, check $clincnv_dir/clincnv.log"
            cat "$clincnv_dir/clincnv.log" | tail -20
        }

    ) || {
        log_error "ClinCNV failed for $sample_id"
        return 1
    }

    # 結果の確認とVCF変換
    local result_file=$(find "$clincnv_dir/results" -name "*${sample_id}*CNV*.tsv" 2>/dev/null | head -1)
    if [[ -z "$result_file" ]]; then
        result_file=$(find "$clincnv_dir/results" -name "*.tsv" 2>/dev/null | head -1)
    fi

    if [[ -f "$result_file" ]]; then
        local cnv_count=$(tail -n +2 "$result_file" | wc -l)
        log_done "ClinCNV completed: $cnv_count CNVs detected"
        log_info "Result file: $result_file"

        # TSVをVCFに変換
        convert_clincnv_to_vcf "$result_file" "$clincnv_dir/${sample_id}_clincnv.vcf" "$sample_id"
        if [[ -f "$clincnv_dir/${sample_id}_clincnv.vcf" ]]; then
            bgzip -f "$clincnv_dir/${sample_id}_clincnv.vcf"
            tabix -p vcf "$clincnv_dir/${sample_id}_clincnv.vcf.gz" 2>/dev/null || true
        fi
    else
        log_warn "ClinCNV completed but no result file found"
        log_info "Check log: $clincnv_dir/clincnv.log"
        ls -la "$clincnv_dir/results/" 2>/dev/null || true
    fi

    return 0
}

# ClinCNV TSVをVCFに変換
convert_clincnv_to_vcf() {
    local input_tsv="$1"
    local output_vcf="$2"
    local sample_id="$3"

    cat > "$output_vcf" << EOF
##fileformat=VCFv4.2
##source=ClinCNV
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the variant">
##INFO=<ID=CN,Number=1,Type=Integer,Description="Copy number">
##INFO=<ID=CLINCNV_SCORE,Number=1,Type=Float,Description="ClinCNV quality score">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	${sample_id}
EOF

    tail -n +2 "$input_tsv" | while IFS=$'\t' read -r chr start end cn score rest; do
        local svlen=$((end - start))
        local svtype="CNV"
        local alt="<CNV>"

        if [[ "$cn" -lt 2 ]]; then
            svtype="DEL"
            alt="<DEL>"
        elif [[ "$cn" -gt 2 ]]; then
            svtype="DUP"
            alt="<DUP>"
        fi

        echo -e "${chr}\t${start}\t.\tN\t${alt}\t${score}\tPASS\tSVTYPE=${svtype};END=${end};SVLEN=${svlen};CN=${cn};CLINCNV_SCORE=${score}\tGT:CN\t./.:${cn}"
    done >> "$output_vcf"
}

#===============================================================================
#                    Excavator2 (WES特化CNV解析)
#===============================================================================
# 特徴:
#   - WES (Exome)に最適化
#   - 高感度・高特異度
#   - シングルサンプル解析対応
#   - 詳細なエクソンレベル解析
#
# 使用スクリプト:
#   - EXCAVATORDataPrepare.pl: ターゲット準備
#   - TargetPerla.pl: カバレッジ計算
#   - EXCAVATORDataAnalysis.pl: CNV解析

# Excavator2のデフォルトパス
EXC2_PATH="${EXC2_PATH:-/home/user/NGS/tools/EXCAVATOR2}"

run_excavator2() {
    local bam="$1"
    local output_dir="$2"
    local ref="$3"
    local target_bed="$4"           # ターゲットBED（必須）
    local normal_bams="${5:-}"      # コントロールBAM (スペース区切り、オプション)
    local threads="${6:-8}"

    local sample_id=$(basename "$bam" .bam)
    local exc2_dir="$output_dir/excavator2_${sample_id}"

    log_step "Running Excavator2 on $sample_id"

    # Excavator2の存在確認
    if [[ ! -d "$EXC2_PATH" ]] || [[ ! -f "$EXC2_PATH/EXCAVATORDataAnalysis.pl" ]]; then
        log_error "Excavator2 not found at $EXC2_PATH"
        log_info "Expected scripts: EXCAVATORDataPrepare.pl, TargetPerla.pl, EXCAVATORDataAnalysis.pl"
        return 1
    fi

    if [[ ! -f "$target_bed" ]]; then
        log_error "Excavator2 requires target BED file for WES analysis"
        return 1
    fi

    mkdir -p "$exc2_dir"/{data,results,targets}

    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_EXCAVATOR2:-excavator2_env}"

        # 1. SourceTarget.txt作成（ターゲット設定ファイル）
        log_info "Preparing Excavator2 target configuration..."
        local source_target="$exc2_dir/SourceTarget.txt"
        local target_name="exome_target"

        # ターゲットディレクトリ準備
        local target_dir="$exc2_dir/targets/$target_name"
        mkdir -p "$target_dir"

        echo "$target_name $target_bed $target_dir" > "$source_target"

        # 2. EXCAVATORDataPrepare.pl (ターゲット準備)
        log_info "Running EXCAVATORDataPrepare.pl..."
        perl "$EXC2_PATH/EXCAVATORDataPrepare.pl" \
            "$source_target" \
            "$ref" \
            --assembly hg38 \
            --target "$target_name" \
            --window 50000 \
            2>"$exc2_dir/dataprepare.log" || {
            log_warn "EXCAVATORDataPrepare failed, check $exc2_dir/dataprepare.log"
        }

        # 3. サンプル設定ファイル作成 (ExperimentalFilePrepare.txt)
        log_info "Creating experimental file configuration..."
        local exp_file="$exc2_dir/ExperimentalFilePrepare.txt"

        # BAMインデックス確認
        if [[ ! -f "${bam}.bai" ]] && [[ ! -f "${bam%.bam}.bai" ]]; then
            log_info "Creating BAM index..."
            samtools index "$bam" 2>/dev/null || true
        fi

        echo -e "$sample_id $bam T $target_name" > "$exp_file"

        # コントロールサンプルを追加
        if [[ -n "$normal_bams" ]]; then
            local ctrl_id=1
            for ctrl_bam in $normal_bams; do
                [[ ! -f "$ctrl_bam" ]] && continue
                local ctrl_name=$(basename "$ctrl_bam" .bam)
                echo -e "$ctrl_name $ctrl_bam C $target_name" >> "$exp_file"
                ((ctrl_id++))
            done
        fi

        # 4. TargetPerla.pl実行（カバレッジ計算）
        log_info "Running TargetPerla.pl (coverage calculation)..."
        perl "$EXC2_PATH/TargetPerla.pl" \
            "$exc2_dir/data" \
            "$exp_file" \
            "$ref" \
            "$threads" \
            2>"$exc2_dir/targetperla.log" || {
            log_warn "TargetPerla failed, check $exc2_dir/targetperla.log"
            cat "$exc2_dir/targetperla.log" | tail -10
        }

        # 5. データ解析設定ファイル作成 (ExperimentalFileAnalysis.txt)
        log_info "Creating analysis configuration..."
        local analysis_file="$exc2_dir/ExperimentalFileAnalysis.txt"
        local data_dir="$exc2_dir/data"

        echo -e "$sample_id $data_dir $target_name T" > "$analysis_file"

        if [[ -n "$normal_bams" ]]; then
            for ctrl_bam in $normal_bams; do
                [[ ! -f "$ctrl_bam" ]] && continue
                local ctrl_name=$(basename "$ctrl_bam" .bam)
                echo -e "$ctrl_name $data_dir $target_name C" >> "$analysis_file"
            done
        fi

        # 6. EXCAVATORDataAnalysis.pl実行（CNV検出）
        log_info "Running EXCAVATORDataAnalysis.pl (CNV calling)..."

        # pooling: 複数コントロールで正規化、somatic: tumor-normal比較
        # コントロールなし = pooling (全サンプルのリードカウントで正規化)
        local analysis_mode="pooling"

        perl "$EXC2_PATH/EXCAVATORDataAnalysis.pl" \
            "$analysis_file" \
            --processors "$threads" \
            --target "$target_name" \
            --mode "$analysis_mode" \
            --output "$exc2_dir/results" \
            --assembly hg38 \
            2>"$exc2_dir/dataanalysis.log" || {
            log_warn "EXCAVATORDataAnalysis failed, check $exc2_dir/dataanalysis.log"
            cat "$exc2_dir/dataanalysis.log" | tail -15
        }

    ) || {
        log_error "Excavator2 failed for $sample_id"
        return 1
    }

    # 結果の確認と変換
    local result_file=""
    for pattern in \
        "$exc2_dir/results/${sample_id}/${sample_id}.cnv" \
        "$exc2_dir/results/${sample_id}/*.cnv" \
        "$exc2_dir/results/*/${sample_id}*.cnv" \
        "$exc2_dir/results/*.cnv"; do
        result_file=$(ls $pattern 2>/dev/null | head -1)
        [[ -f "$result_file" ]] && break
    done

    if [[ -f "$result_file" ]]; then
        local cnv_count=$(tail -n +2 "$result_file" 2>/dev/null | wc -l || echo "0")
        log_done "Excavator2 completed: $cnv_count CNVs detected"
        log_info "Result file: $result_file"

        # CNVをVCFに変換
        convert_excavator2_to_vcf "$result_file" "$exc2_dir/${sample_id}_excavator2.vcf" "$sample_id"
        if [[ -f "$exc2_dir/${sample_id}_excavator2.vcf" ]] && [[ -s "$exc2_dir/${sample_id}_excavator2.vcf" ]]; then
            bgzip -f "$exc2_dir/${sample_id}_excavator2.vcf"
            tabix -p vcf "$exc2_dir/${sample_id}_excavator2.vcf.gz" 2>/dev/null || true
        fi

        # Excel出力
        create_excavator2_excel "$result_file" "$exc2_dir/excel" "$sample_id"
    else
        log_warn "Excavator2 completed but no result file found"
        log_info "Check logs: $exc2_dir/*.log"
        ls -la "$exc2_dir/results/" 2>/dev/null || true
    fi

    return 0
}

# Excavator2結果をVCFに変換
convert_excavator2_to_vcf() {
    local input_file="$1"
    local output_vcf="$2"
    local sample_id="$3"

    cat > "$output_vcf" << EOF
##fileformat=VCFv4.2
##source=Excavator2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the variant">
##INFO=<ID=CN,Number=1,Type=Integer,Description="Copy number">
##INFO=<ID=EXC2_PROB,Number=1,Type=Float,Description="Excavator2 probability">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	${sample_id}
EOF

    tail -n +2 "$input_file" | while IFS=$'\t' read -r chr start end cn prob rest; do
        local svlen=$((end - start))
        local svtype="CNV"
        local alt="<CNV>"
        local qual=$(echo "$prob * 100" | bc -l 2>/dev/null || echo ".")

        if [[ "$cn" -lt 2 ]]; then
            svtype="DEL"
            alt="<DEL>"
        elif [[ "$cn" -gt 2 ]]; then
            svtype="DUP"
            alt="<DUP>"
        fi

        echo -e "${chr}\t${start}\t.\tN\t${alt}\t${qual}\tPASS\tSVTYPE=${svtype};END=${end};SVLEN=${svlen};CN=${cn};EXC2_PROB=${prob}\tGT:CN\t./.:${cn}"
    done >> "$output_vcf"
}

# Excavator2結果をExcelに変換（標準形式）
create_excavator2_excel() {
    local input_file="$1"
    local output_dir="$2"
    local sample_id="$3"

    mkdir -p "$output_dir"

    python3 << PYEOF
import pandas as pd
import os

input_file = "$input_file"
output_dir = "$output_dir"
sample_id = "$sample_id"

# Excavator2の出力形式に応じてカラムを調整
try:
    # ヘッダーを確認
    with open(input_file, 'r') as f:
        first_line = f.readline().strip()

    # タブ区切りで読み込み
    if first_line.startswith('#') or 'chr' in first_line.lower():
        df = pd.read_csv(input_file, sep='\t', comment='#')
    else:
        # ヘッダーなしの場合
        df = pd.read_csv(input_file, sep='\t', header=None,
                         names=['CHROM', 'START', 'END', 'COPY_NUMBER', 'PROBABILITY', 'EXTRA'])

    if len(df) == 0:
        print(f"No CNVs in {input_file}")
        exit(0)

    # カラム名の標準化
    col_map = {
        'chr': 'CHROM', 'chrom': 'CHROM', 'chromosome': 'CHROM',
        'start': 'START', 'begin': 'START',
        'end': 'END', 'stop': 'END',
        'cn': 'COPY_NUMBER', 'copy_number': 'COPY_NUMBER', 'cnv': 'COPY_NUMBER',
        'prob': 'PROBABILITY', 'probability': 'PROBABILITY', 'score': 'PROBABILITY'
    }
    df.columns = [col_map.get(c.lower(), c) for c in df.columns]

    # 標準形式に整形
    results = []
    for _, row in df.iterrows():
        chrom = str(row.get('CHROM', ''))
        start = int(row.get('START', 0))
        end = int(row.get('END', 0))
        cn = int(row.get('COPY_NUMBER', 2))
        prob = float(row.get('PROBABILITY', 0))

        # SV_TYPE判定
        if cn > 2:
            sv_type = 'DUP'
            genotype = f'+{cn - 2}'
        elif cn < 2:
            sv_type = 'DEL'
            genotype = f'-{2 - cn}'
        else:
            continue  # CN=2はスキップ

        sv_length_kb = round((end - start) / 1000, 2)
        fold_change = round(cn / 2, 3)
        log2_ratio = round(cn / 2, 4) if cn > 0 else -10

        results.append({
            'CHROM': chrom,
            'START': start,
            'END': end,
            'SV_TYPE': sv_type,
            'SV_LENGTH_KB': sv_length_kb,
            'COPY_NUMBER': cn,
            'FOLD_CHANGE': fold_change,
            'LOG2_RATIO': log2_ratio,
            'PROBABILITY': prob,
            'GENOTYPE': genotype
        })

    if results:
        result_df = pd.DataFrame(results)
        excel_path = os.path.join(output_dir, f'{sample_id}_excavator2.xlsx')
        result_df.to_excel(excel_path, index=False, sheet_name='CNV_Excavator2')
        print(f"Created Excel: {excel_path} ({len(result_df)} CNVs)")
    else:
        print("No CNVs with CN != 2")

except Exception as e:
    print(f"Excel conversion failed: {e}")
    import traceback
    traceback.print_exc()
PYEOF
}

#===============================================================================
#                    CNV解析の統合実行
#===============================================================================

run_comprehensive_cnv() {
    local bam="$1"
    local output_dir="$2"
    local ref="$3"
    local mode="${4:-wgs}"           # wgs or wes
    local target_bed="${5:-}"        # WESの場合のターゲットBED
    local normal_bams="${6:-}"       # コントロールBAM (スペース区切り)
    local threads="${7:-8}"
    local run_cnvkit="${8:-true}"
    local run_gatk="${9:-true}"
    local run_clincnv="${10:-false}"
    local run_excavator2="${11:-false}"

    local sample_id=$(basename "$bam" .bam)

    log_step "Comprehensive CNV Analysis for $sample_id (mode: $mode)"

    local start=$(start_timer)

    # CNVkit
    if [[ "$run_cnvkit" == "true" ]]; then
        run_cnvkit "$bam" "$output_dir" "$ref" "$mode" "$target_bed" "$normal_bams" "$threads"
    fi

    # GATK gCNV (インターバルリストが必要)
    if [[ "$run_gatk" == "true" ]]; then
        local intervals=""
        if [[ -n "$target_bed" ]] && [[ -f "$target_bed" ]]; then
            intervals="$target_bed"
        fi
        if [[ -n "$intervals" ]]; then
            run_gatk_gcnv "$bam" "$output_dir" "$ref" "$intervals"
        else
            log_warn "Skipping GATK gCNV: no interval list provided"
        fi
    fi

    # ClinCNV
    if [[ "$run_clincnv" == "true" ]]; then
        run_clincnv "$bam" "$output_dir" "$ref" "$target_bed" "" "$threads"
    fi

    # Excavator2 (WESのみ)
    if [[ "$run_excavator2" == "true" ]]; then
        if [[ "$mode" == "wes" ]] && [[ -n "$target_bed" ]]; then
            run_excavator2 "$bam" "$output_dir" "$ref" "$target_bed" "$normal_bams" "$threads"
        else
            log_warn "Skipping Excavator2: WES mode with target BED required"
        fi
    fi

    # 結果の統合
    merge_cnv_results "$output_dir" "$sample_id"

    local elapsed=$(end_timer $start)
    log_done "Comprehensive CNV analysis completed in $(format_time $elapsed)"
}
