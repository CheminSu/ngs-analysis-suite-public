#!/bin/bash
#===============================================================================
# NGS Pipeline - Repeat/ME Analysis Module
# リピート伸長・移動因子解析モジュール
#
# 対応ツール:
#   - ExpansionHunter (STR/リピート伸長検出)
#   - MEGAnE (Mobile Element Insertion検出)
#   - GangSTR (Population-scale STR解析)
#
#===============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh" 2>/dev/null || true
source "${SCRIPT_DIR}/utils.sh" 2>/dev/null || true

#===============================================================================
#                    ExpansionHunter (リピート伸長検出)
#===============================================================================
# 特徴:
#   - 40以上のリピート伸長疾患に対応
#   - Illumina公式サポート
#   - 臨床グレードの精度
#
# 対象疾患例:
#   - Huntington disease (HTT)
#   - Fragile X syndrome (FMR1)
#   - Friedreich ataxia (FXN)
#   - Myotonic dystrophy 1/2 (DMPK, CNBP)
#   - Spinocerebellar ataxias (ATXN1-10)
#   - ALS/FTD (C9orf72)

run_expansion_hunter() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local variant_catalog="$4"
    local sex="${5:-female}"

    local sample_id=$(basename "$bam" .bam)
    local eh_dir="$output_dir/expansion_hunter_${sample_id}"

    log_step "Running ExpansionHunter on $sample_id"

    # カタログファイルの確認
    if [[ ! -f "$variant_catalog" ]]; then
        log_error "Variant catalog not found: $variant_catalog"
        log_info "Download from: https://github.com/Illumina/ExpansionHunter/tree/master/variant_catalog"
        return 1
    fi

    mkdir -p "$eh_dir"

    local output_prefix="$eh_dir/$sample_id"

    ExpansionHunter \
        --reads "$bam" \
        --reference "$ref" \
        --variant-catalog "$variant_catalog" \
        --output-prefix "$output_prefix" \
        --sex "$sex" || {
        log_error "ExpansionHunter failed for $sample_id"
        return 1
    }

    # 結果の確認
    if [[ -f "${output_prefix}.vcf" ]]; then
        bgzip -f "${output_prefix}.vcf"
        tabix -p vcf "${output_prefix}.vcf.gz"

        local loci_count=$(zcat "${output_prefix}.vcf.gz" | grep -v "^#" | wc -l)
        log_done "ExpansionHunter completed: $loci_count loci analyzed"

        # 異常値のハイライト
        if [[ -f "${output_prefix}.json" ]]; then
            log_info "Checking for pathogenic expansions..."
            python3 - << 'PYTHON_SCRIPT' "$output_prefix.json"
import json
import sys

with open(sys.argv[1]) as f:
    data = json.load(f)

for locus in data.get('LocusResults', {}).values():
    for variant in locus.get('Variants', {}).values():
        repeat_unit = variant.get('RepeatUnit', '')
        genotype = variant.get('Genotype', '')

        # 遺伝子座別の病原性閾値（リピートユニットだけでは不十分なため遺伝子座IDも使用）
        locus_id = locus.get('LocusId', 'Unknown')
        pathogenic_by_locus = {
            'HTT': ('CAG', 36),
            'FMR1': ('CGG', 200),      # 55=premutation, 200=full mutation
            'FMR1_premutation': ('CGG', 55),
            'FXN': ('GAA', 66),
            'DMPK': ('CTG', 50),
            'C9orf72': ('GGGGCC', 30),
            'ATXN1': ('CAG', 39),
            'ATXN2': ('CAG', 33),
            'ATXN3': ('CAG', 55),
            'ATXN7': ('CAG', 37),
        }
        # リピートユニットだけのフォールバック
        pathogenic_by_unit = {
            'CAG': 40,   # 保守的閾値（遺伝子座不明時）
            'CGG': 55,   # premutation
            'GAA': 66,
            'CTG': 50,
            'GGGGCC': 30,
        }

        threshold = None
        if locus_id in pathogenic_by_locus:
            _, threshold = pathogenic_by_locus[locus_id]
        elif repeat_unit in pathogenic_by_unit:
            threshold = pathogenic_by_unit[repeat_unit]

        if threshold is not None:
            try:
                alleles = genotype.split('/')
                for allele in alleles:
                    allele_val = allele.strip()
                    if allele_val.isdigit() and int(allele_val) >= threshold:
                        print(f"  [!] Potential pathogenic: {locus_id} "
                              f"- {repeat_unit} x {allele_val} (threshold: {threshold})")
            except (ValueError, AttributeError):
                pass
PYTHON_SCRIPT
        fi
    else
        log_warn "ExpansionHunter completed but no VCF output found"
    fi

    return 0
}

#===============================================================================
#                    MEGAnE (Mobile Element Insertion検出)
#===============================================================================
# 特徴:
#   - Alu, L1 (LINE-1), SVA, HERV-Kの検出
#   - k-merベースの高感度検出
#   - De novo挿入の検出に特化
#
# 注意:
#   - 初回実行時にk-merデータベース作成が必要（時間とメモリが必要）
#   - WGSデータ推奨（WESでは検出率低下）

run_megane() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local threads="${4:-$BCFTOOLS_THREADS}"
    local me_types="${5:-Alu,L1,SVA}"
    local kmer_size="${6:-25}"
    local min_support="${7:-3}"

    local sample_id=$(basename "$bam" .bam)
    local megane_dir="$output_dir/megane_${sample_id}"

    log_step "Running MEGAnE on $sample_id"

    log_warn "MEGAnE requires significant resources (64GB+ RAM for k-mer database)"

    mkdir -p "$megane_dir"

    (
        source ~/miniconda3/etc/profile.d/conda.sh
        conda activate "${CONDA_ENV_MEGANE:-megane}"

        megane discover \
            --bam "$bam" \
            --reference "$ref" \
            --outdir "$megane_dir" \
            --threads "$threads" \
            --kmer "$kmer_size" \
            --min-support "$min_support" \
            --me-types "$me_types"
    ) || {
        log_error "MEGAnE failed for $sample_id"
        return 1
    }

    # 結果の確認
    local result_vcf="$megane_dir/${sample_id}_mei.vcf"
    if [[ -f "$result_vcf" ]]; then
        bgzip -f "$result_vcf"
        tabix -p vcf "${result_vcf}.gz"

        local mei_count=$(zcat "${result_vcf}.gz" | grep -v "^#" | wc -l)
        log_done "MEGAnE completed: $mei_count MEIs detected"

        # ME typeごとの統計
        log_info "MEI breakdown:"
        zcat "${result_vcf}.gz" | grep -v "^#" | cut -f8 | grep -oP 'METYPE=\K[^;]+' | sort | uniq -c
    else
        log_warn "MEGAnE completed but no VCF output found"
    fi

    return 0
}

#===============================================================================
#                    GangSTR (Population-scale STR解析)
#===============================================================================
# 特徴:
#   - 高スループットSTR genotyping
#   - Population-scale解析に最適化
#   - フルゲノムSTRカタログ対応

run_gangstr() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local str_regions="$4"   # STR領域ファイル

    local sample_id=$(basename "$bam" .bam)
    local gangstr_dir="$output_dir/gangstr_${sample_id}"

    log_step "Running GangSTR on $sample_id"

    if [[ ! -f "$str_regions" ]]; then
        log_error "STR regions file not found: $str_regions"
        return 1
    fi

    mkdir -p "$gangstr_dir"

    GangSTR \
        --bam "$bam" \
        --ref "$ref" \
        --regions "$str_regions" \
        --out "$gangstr_dir/$sample_id" || {
        log_error "GangSTR failed for $sample_id"
        return 1
    }

    if [[ -f "$gangstr_dir/${sample_id}.vcf" ]]; then
        bgzip -f "$gangstr_dir/${sample_id}.vcf"
        tabix -p vcf "$gangstr_dir/${sample_id}.vcf.gz"

        local str_count=$(zcat "$gangstr_dir/${sample_id}.vcf.gz" | grep -v "^#" | wc -l)
        log_done "GangSTR completed: $str_count STRs genotyped"
    fi

    return 0
}

#===============================================================================
#                    統合リピート/ME解析
#===============================================================================

run_full_repeat_analysis() {
    local bam="$1"
    local ref="$2"
    local output_dir="$3"
    local variant_catalog="$4"
    local run_eh="${5:-true}"
    local run_megane="${6:-false}"
    local sex="${7:-female}"
    local threads="${8:-$BCFTOOLS_THREADS}"

    local sample_id=$(basename "$bam" .bam)
    local repeat_dir="$output_dir/repeat_analysis"

    log_step "Full Repeat/ME Analysis for $sample_id"
    mkdir -p "$repeat_dir"

    local start=$(start_timer)

    # ExpansionHunter
    if [[ "$run_eh" == "true" ]]; then
        if [[ -n "$variant_catalog" ]] && [[ -f "$variant_catalog" ]]; then
            run_expansion_hunter "$bam" "$ref" "$repeat_dir" "$variant_catalog" "$sex"
        else
            log_warn "Skipping ExpansionHunter: variant catalog not specified"
        fi
    fi

    # MEGAnE
    if [[ "$run_megane" == "true" ]]; then
        run_megane "$bam" "$ref" "$repeat_dir" "$threads"
    fi

    local elapsed=$(end_timer $start)
    log_done "Full repeat analysis completed in $(format_time $elapsed)"
}
