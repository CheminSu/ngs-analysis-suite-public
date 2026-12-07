#!/bin/bash
#===============================================================================
# NGS Pipeline - SV Analysis Module
# 構造変異検出モジュール
#
# 対応ツール:
#   - Manta (Illumina公式、高精度)
#   - Delly (Deletion, Duplication, Inversion, Translocation対応)
#   - Smoove (Lumpy wrapper、高速)
#   - SURVIVOR (複数ツール結果の統合)
#
#===============================================================================

# このモジュールの依存関係
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh" 2>/dev/null || true
source "${SCRIPT_DIR}/utils.sh" 2>/dev/null || true

#===============================================================================
#                    Manta (Illumina公式 SV検出)
#===============================================================================
# 特徴:
#   - Illumina推奨の高精度SV検出ツール
#   - DEL, DUP, INS, INV対応
#   - Germline/Somatic両対応
#   - 候補領域の自動検出

run_manta() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local threads="${4:-$BCFTOOLS_THREADS}"
    local mode="${5:-germline}"  # germline or somatic

    local sample_id=$(basename "$bam" .bam)
    local manta_dir="$output_dir/manta_${sample_id}"

    log_step "Running Manta on $sample_id"

    # 既存の結果確認
    if [[ -f "$manta_dir/results/variants/diploidSV.vcf.gz" ]]; then
        log_info "Manta results already exist, skipping"
        return 0
    fi

    mkdir -p "$manta_dir"

    # Conda環境でManta実行
    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_SV:-sv_analysis}"

        # Mantaの設定
        configManta.py \
            --bam "$bam" \
            --referenceFasta "$ref" \
            --runDir "$manta_dir"

        # 実行
        "$manta_dir/runWorkflow.py" -j "$threads"
    ) || {
        log_error "Manta failed for $sample_id"
        return 1
    }

    local result_vcf="$manta_dir/results/variants/diploidSV.vcf.gz"
    if [[ -f "$result_vcf" ]]; then
        local sv_count=$(zcat "$result_vcf" | grep -v "^#" | wc -l)
        log_done "Manta completed: $sv_count SVs detected"
    else
        log_warn "Manta completed but no diploidSV.vcf.gz found"
    fi

    return 0
}

#===============================================================================
#                    Delly (多機能SV検出)
#===============================================================================
# 特徴:
#   - DEL, DUP, INV, TRA (転座) 対応
#   - Split-read と paired-end両方を使用
#   - 高感度な小さなSVの検出

run_delly() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local sv_types="${4:-DEL,DUP,INV,TRA}"

    local sample_id=$(basename "$bam" .bam)
    local delly_dir="$output_dir/delly_${sample_id}"

    log_step "Running Delly on $sample_id"

    mkdir -p "$delly_dir"

    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_SV:-sv_analysis}"

        local all_vcfs=()

        # 各SV typeを個別に実行
        IFS=',' read -ra TYPES <<< "$sv_types"
        for sv_type in "${TYPES[@]}"; do
            local output_vcf="$delly_dir/${sample_id}_delly_${sv_type}.bcf"

            log_info "Running Delly for $sv_type..."
            delly call \
                -t "$sv_type" \
                -g "$ref" \
                -o "$output_vcf" \
                "$bam" || continue

            if [[ -f "$output_vcf" ]]; then
                all_vcfs+=("$output_vcf")
            fi
        done

        # 結果をマージ
        if [[ ${#all_vcfs[@]} -gt 0 ]]; then
            local merged_vcf="$delly_dir/${sample_id}_delly_merged.vcf.gz"
            bcftools concat -a "${all_vcfs[@]}" | bcftools sort | bgzip -c > "$merged_vcf"
            tabix -p vcf "$merged_vcf"
            log_done "Delly completed: $(zcat "$merged_vcf" | grep -v "^#" | wc -l) SVs"
        fi
    ) || {
        log_error "Delly failed for $sample_id"
        return 1
    }

    return 0
}

#===============================================================================
#                    Smoove (Lumpy wrapper, 高速)
#===============================================================================
# 特徴:
#   - Lumpyをベースとした高速SV検出
#   - 低メモリ使用量
#   - Population-scale解析に適している

run_smoove() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local threads="${4:-$BCFTOOLS_THREADS}"

    local sample_id=$(basename "$bam" .bam)
    local smoove_dir="$output_dir/smoove_${sample_id}"

    log_step "Running Smoove on $sample_id"

    mkdir -p "$smoove_dir"

    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_SV:-sv_analysis}"

        smoove call \
            -x \
            --genotype \
            --name "$sample_id" \
            --fasta "$ref" \
            -p "$threads" \
            --outdir "$smoove_dir" \
            "$bam"
    ) || {
        log_error "Smoove failed for $sample_id"
        return 1
    }

    local result_vcf="$smoove_dir/${sample_id}-smoove.genotyped.vcf.gz"
    if [[ -f "$result_vcf" ]]; then
        log_done "Smoove completed: $(zcat "$result_vcf" | grep -v "^#" | wc -l) SVs"
    fi

    return 0
}

#===============================================================================
#                    SURVIVOR (複数ツール結果統合)
#===============================================================================
# 特徴:
#   - 複数のSVコーラーの結果を統合
#   - コンセンサスコールで信頼性向上
#   - フィルタリングオプション豊富

run_survivor_merge() {
    local vcf_list="$1"      # VCFファイルリスト（改行区切りのファイル）
    local output_vcf="$2"
    local max_dist="${3:-1000}"
    local min_support="${4:-2}"
    local min_size="${5:-50}"
    local same_type="${6:-1}"
    local same_strand="${7:-1}"

    log_step "Running SURVIVOR merge"

    if [[ ! -f "$vcf_list" ]]; then
        log_error "VCF list file not found: $vcf_list"
        return 1
    fi

    local vcf_count=$(wc -l < "$vcf_list")
    log_info "Merging $vcf_count VCF files with min_support=$min_support"

    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_SV:-sv_analysis}"

        SURVIVOR merge \
            "$vcf_list" \
            "$max_dist" \
            "$min_support" \
            "$same_type" \
            "$same_strand" \
            0 \
            "$min_size" \
            "${output_vcf%.gz}"

        # 圧縮とインデックス
        if [[ -f "${output_vcf%.gz}" ]]; then
            bgzip -f "${output_vcf%.gz}"
            tabix -p vcf "$output_vcf"
        fi
    ) || {
        log_error "SURVIVOR merge failed"
        return 1
    }

    if [[ -f "$output_vcf" ]]; then
        local merged_count=$(zcat "$output_vcf" | grep -v "^#" | wc -l)
        log_done "SURVIVOR merge completed: $merged_count consensus SVs"
    fi

    return 0
}

#===============================================================================
#                    Delly Trio解析 (フォールバック付き)
#===============================================================================
# Delly Trio解析でgenotyperが失敗した場合のフォールバック処理
# - genotyper失敗時: merged BCFをVCF/BEDに変換してAnnotSV対応
# - VCF形式エラー時: BEDファイルで代替

run_delly_trio() {
    local output_dir="$1"
    local ref="$2"
    local bams=("${@:3}")  # 残りの引数はBAMファイル

    local delly_dir="$output_dir/delly"
    mkdir -p "$delly_dir"/{calls,genotyped,results,annotated,unannotated,excel}

    log_step "Running Delly Trio Analysis"

    # Delly環境を有効化（サブシェルではなく直接activateするためset +uが必要）
    local _prev_u=""
    if [[ "$-" == *u* ]]; then _prev_u=1; set +u; fi
    source ~/miniconda3/etc/profile.d/conda.sh
    local DELLY_BIN="delly"
    if ! conda activate "${CONDA_ENV_DELLY:-delly_env}" 2>/dev/null; then
        if ! command -v delly &>/dev/null; then
            log_warn "Delly not found. Skipping Delly analysis."
            [[ -n "$_prev_u" ]] && set -u
            return 1
        fi
    fi
    [[ -n "$_prev_u" ]] && set -u

    local genotyper_failed=false
    local genotyped_count=0

    # 1. Delly call (各サンプル)
    for bam in "${bams[@]}"; do
        [[ ! -f "$bam" ]] && continue
        local sample=$(basename "$bam" .bam)
        local call_vcf="$delly_dir/calls/${sample}.bcf"

        if [[ ! -f "$call_vcf" ]]; then
            log_info "Running Delly call for $sample"
            local exclude_opt=""
            [[ -f "${DELLY_EXCLUDE:-}" ]] && exclude_opt="-x $DELLY_EXCLUDE"

            $DELLY_BIN call \
                -g "$ref" \
                -o "$call_vcf" \
                $exclude_opt \
                "$bam" 2>/dev/null || {
                log_warn "Delly call failed for $sample"
                continue
            }
        fi
    done

    # 2. Delly merge (全サンプルを統合)
    local merge_bcf="$delly_dir/results/delly_merged.bcf"
    if [[ ! -f "$merge_bcf" ]]; then
        local -a call_files_array
        mapfile -t call_files_array < <(ls "$delly_dir/calls"/*.bcf 2>/dev/null)
        if [[ ${#call_files_array[@]} -gt 0 ]]; then
            log_info "Merging Delly calls"
            $DELLY_BIN merge -o "$merge_bcf" "${call_files_array[@]}" 2>/dev/null || {
                log_warn "Delly merge failed"
                return 1
            }
        else
            log_warn "No Delly call files found"
            return 1
        fi
    fi

    # 3. Delly genotyper (各サンプルにジェノタイプを付与)
    if [[ -f "$merge_bcf" ]]; then
        for bam in "${bams[@]}"; do
            [[ ! -f "$bam" ]] && continue
            local sample=$(basename "$bam" .bam)
            local genotyped_vcf="$delly_dir/genotyped/${sample}.vcf.gz"

            if [[ ! -f "$genotyped_vcf" ]]; then
                log_info "Genotyping Delly calls for $sample"
                local exclude_opt=""
                [[ -f "${DELLY_EXCLUDE:-}" ]] && exclude_opt="-x $DELLY_EXCLUDE"

                $DELLY_BIN genotyper \
                    -g "$ref" \
                    -v "$merge_bcf" \
                    -o "$genotyped_vcf" \
                    $exclude_opt \
                    "$bam" 2>/dev/null || {
                    log_warn "Delly genotyper failed for $sample"
                    genotyper_failed=true
                    continue
                }

                [[ -f "$genotyped_vcf" ]] && {
                    tabix -p vcf "$genotyped_vcf" 2>/dev/null || true
                    ((genotyped_count++))
                }
            else
                ((genotyped_count++))
            fi
        done
    fi

    # 4. フォールバック: genotyperが全て失敗した場合、merged BCFを直接使用
    if [[ $genotyped_count -eq 0 ]] && [[ -f "$merge_bcf" ]]; then
        log_warn "All genotyper failed. Using merged BCF directly for annotation."

        # BCFをVCFに変換
        local merged_vcf="$delly_dir/results/delly_merged.vcf.gz"
        if [[ ! -f "$merged_vcf" ]]; then
            bcftools view "$merge_bcf" -O z -o "$merged_vcf" 2>/dev/null || {
                log_warn "BCF to VCF conversion failed"
            }
            [[ -f "$merged_vcf" ]] && { tabix -p vcf "$merged_vcf" 2>/dev/null || true; }
        fi

        # VCFからBEDファイルを作成（AnnotSV互換）
        local merged_bed="$delly_dir/results/delly_merged.bed"
        if [[ -f "$merged_vcf" ]] && [[ ! -f "$merged_bed" ]]; then
            log_info "Creating BED file from merged VCF for AnnotSV"
            bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\n' "$merged_vcf" 2>/dev/null | \
            awk -F'\t' 'BEGIN {OFS="\t"} {
                # BED形式: chr, start(0-based), end, svtype, svlen
                start = $2 - 1
                end = ($3 != "." && $3 != "") ? $3 : $2 + 1
                svtype = $4
                svlen = $5
                if (svlen < 0) svlen = -svlen
                print $1, start, end, svtype, svlen
            }' > "$merged_bed"

            local bed_count=$(wc -l < "$merged_bed")
            log_info "Created BED file with $bed_count SVs"
        fi

        # SVサマリー（merged BCFから）
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$delly_dir/sv_summary.tsv"
        if [[ -f "$merged_vcf" ]]; then
            bcftools query -f "merged\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
                "$merged_vcf" 2>/dev/null >> "$delly_dir/sv_summary.tsv" || true
        fi

        # AnnotSV実行（BEDファイルを使用）
        if [[ -f "$merged_bed" ]] && command -v AnnotSV &>/dev/null; then
            log_info "Running AnnotSV on merged BED file"
            local annotsv_output="$delly_dir/annotated/delly_merged.annotated"

            AnnotSV \
                -SVinputFile "$merged_bed" \
                -genomeBuild GRCh38 \
                -outputDir "$delly_dir/annotated" \
                -outputFile "delly_merged" \
                -svtBEDcol 4 \
                2>/dev/null || {
                log_warn "AnnotSV failed. Creating fallback annotation."

                # フォールバック: 手動でTSV作成
                _create_delly_fallback_annotation "$merged_vcf" "$delly_dir/annotated/delly_annotated.tsv"
            }
        elif [[ -f "$merged_vcf" ]]; then
            # AnnotSVがない場合のフォールバック
            _create_delly_fallback_annotation "$merged_vcf" "$delly_dir/annotated/delly_annotated.tsv"
        fi
    else
        # genotyperが成功した場合: 通常のサマリー作成
        echo -e "Sample\tSVTYPE\tCHROM\tPOS\tEND\tSVLEN" > "$delly_dir/sv_summary.tsv"
        for bam in "${bams[@]}"; do
            [[ ! -f "$bam" ]] && continue
            local sample=$(basename "$bam" .bam)
            local genotyped_vcf="$delly_dir/genotyped/${sample}.vcf.gz"
            [[ -f "$genotyped_vcf" ]] && \
            bcftools query -f "$sample\t%INFO/SVTYPE\t%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\n" \
                "$genotyped_vcf" 2>/dev/null >> "$delly_dir/sv_summary.tsv" || true
        done
    fi

    # Excel出力
    _create_delly_excel "$delly_dir"

    # SV統計出力
    local sv_count=0
    if [[ -f "$delly_dir/sv_summary.tsv" ]]; then
        sv_count=$(($(wc -l < "$delly_dir/sv_summary.tsv") - 1))
    fi
    log_done "Delly analysis completed: $sv_count SVs detected"

    return 0
}

# フォールバックAnnotation作成
_create_delly_fallback_annotation() {
    local vcf="$1"
    local output_tsv="$2"

    log_info "Creating fallback annotation TSV"

    # ヘッダー
    echo -e "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tQUAL\tFILTER\tSamples" > "$output_tsv"

    # データ
    bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\t%INFO/SVTYPE\t%ID\t%QUAL\t%FILTER\t[%SAMPLE;]\n' \
        "$vcf" 2>/dev/null >> "$output_tsv" || true

    local count=$(($(wc -l < "$output_tsv") - 1))
    log_info "Created fallback annotation with $count SVs"
}

# Delly Excel出力
_create_delly_excel() {
    local delly_dir="$1"

    # AnnotSV結果からExcel
    for tsv_file in "$delly_dir/annotated"/*.tsv "$delly_dir/annotated"/*.annotated.tsv; do
        [[ -f "$tsv_file" ]] || continue
        [[ "$tsv_file" == *.tmp ]] && continue

        local tsv_lines=$(wc -l < "$tsv_file" 2>/dev/null || echo "0")
        [[ $tsv_lines -le 1 ]] && continue

        local basename=$(basename "$tsv_file" .tsv)
        local excel_file="$delly_dir/excel/${basename}.xlsx"

        if [[ ! -f "$excel_file" ]]; then
            python3 -c "
import pandas as pd
import sys
try:
    df = pd.read_csv('$tsv_file', sep='\t', low_memory=False, on_bad_lines='skip')
    df.to_excel('$excel_file', index=False, sheet_name='Delly_SVs')
    print(f'Created Excel: $excel_file ({len(df)} rows)')
except Exception as e:
    print(f'Excel conversion failed: {e}', file=sys.stderr)
" 2>/dev/null || log_warn "Excel generation failed for $basename"
        fi
    done

    # sv_summary.tsvからExcel
    if [[ -f "$delly_dir/sv_summary.tsv" ]]; then
        local summary_excel="$delly_dir/excel/delly_sv_summary.xlsx"
        if [[ ! -f "$summary_excel" ]]; then
            python3 -c "
import pandas as pd
try:
    df = pd.read_csv('$delly_dir/sv_summary.tsv', sep='\t')
    df.to_excel('$summary_excel', index=False, sheet_name='Summary')
    print(f'Created summary Excel: $summary_excel')
except Exception as e:
    print(f'Summary Excel failed: {e}')
" 2>/dev/null || true
        fi
    fi
}

#===============================================================================
#                    統合SV解析パイプライン
#===============================================================================

run_full_sv_analysis() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local threads="${4:-$BCFTOOLS_THREADS}"
    local run_manta_flag="${5:-true}"
    local run_delly_flag="${6:-true}"
    local run_smoove_flag="${7:-false}"
    local min_support="${8:-2}"

    local sample_id=$(basename "$bam" .bam)
    local sv_dir="$output_dir/sv_analysis"

    log_step "Full SV Analysis for $sample_id"
    mkdir -p "$sv_dir"

    local vcf_list_file="$sv_dir/vcf_list.txt"
    > "$vcf_list_file"

    local start=$(start_timer)

    # Manta
    if [[ "$run_manta_flag" == "true" ]]; then
        run_manta "$bam" "$ref" "$sv_dir" "$threads"
        if [[ -f "$sv_dir/manta_${sample_id}/results/variants/diploidSV.vcf.gz" ]]; then
            echo "$sv_dir/manta_${sample_id}/results/variants/diploidSV.vcf.gz" >> "$vcf_list_file"
        fi
    fi

    # Delly
    if [[ "$run_delly_flag" == "true" ]]; then
        run_delly "$bam" "$ref" "$sv_dir"
        if [[ -f "$sv_dir/delly_${sample_id}/${sample_id}_delly_merged.vcf.gz" ]]; then
            echo "$sv_dir/delly_${sample_id}/${sample_id}_delly_merged.vcf.gz" >> "$vcf_list_file"
        fi
    fi

    # Smoove
    if [[ "$run_smoove_flag" == "true" ]]; then
        run_smoove "$bam" "$ref" "$sv_dir" "$threads"
        if [[ -f "$sv_dir/smoove_${sample_id}/${sample_id}-smoove.genotyped.vcf.gz" ]]; then
            echo "$sv_dir/smoove_${sample_id}/${sample_id}-smoove.genotyped.vcf.gz" >> "$vcf_list_file"
        fi
    fi

    # SURVIVOR統合
    local vcf_count=$(wc -l < "$vcf_list_file")
    if [[ $vcf_count -ge 2 ]]; then
        run_survivor_merge \
            "$vcf_list_file" \
            "$sv_dir/${sample_id}_merged_sv.vcf.gz" \
            1000 "$min_support" 50
    elif [[ $vcf_count -eq 1 ]]; then
        log_warn "Only one SV caller succeeded, copying result without merging"
        local single_vcf=$(cat "$vcf_list_file")
        cp "$single_vcf" "$sv_dir/${sample_id}_merged_sv.vcf.gz"
        cp "${single_vcf}.tbi" "$sv_dir/${sample_id}_merged_sv.vcf.gz.tbi" 2>/dev/null || \
            tabix -p vcf "$sv_dir/${sample_id}_merged_sv.vcf.gz"
    fi

    local elapsed=$(end_timer $start)
    log_done "Full SV analysis completed in $(format_time $elapsed)"

    # サマリー出力
    if [[ -f "$sv_dir/${sample_id}_merged_sv.vcf.gz" ]]; then
        echo ""
        echo "SV Analysis Summary for $sample_id:"
        echo "  Total merged SVs: $(zcat "$sv_dir/${sample_id}_merged_sv.vcf.gz" | grep -v "^#" | wc -l)"
        echo "  Output: $sv_dir/${sample_id}_merged_sv.vcf.gz"
    fi
}
