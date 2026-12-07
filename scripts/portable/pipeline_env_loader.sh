#!/bin/bash
#===============================================================================
# NGS Pipeline v4 - Environment Loader
#===============================================================================
# パイプラインスクリプトの先頭でsourceして使用
#
# 使用方法（パイプラインスクリプト内）:
#   SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
#   source "$SCRIPT_DIR/portable/pipeline_env_loader.sh"
#
#===============================================================================

# 環境変数が設定されていない場合のデフォルト値を定義
# 既存の値があればそちらを優先

#===============================================================================
# 基本パス
#===============================================================================

# NGSベースディレクトリ
: "${NGS_BASE_DIR:=$HOME/NGS}"

# リファレンスファイル
: "${REF:=${REF_GENOME:-$NGS_BASE_DIR/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}}"
: "${KNOWN_SITES:=$NGS_BASE_DIR/work/reference/Homo_sapiens_assembly38.dbsnp138.vcf}"
: "${DBNSFP:=${DBNSFP_DB:-}}"
: "${SPLICEAI_SNV:=$NGS_BASE_DIR/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz}"
: "${SPLICEAI_INDEL:=$NGS_BASE_DIR/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz}"
: "${HGMD_VCF:=}"
: "${VEP_CACHE:=$HOME/.vep}"

# Slivar
: "${SLIVAR_GNOMAD:=$NGS_BASE_DIR/work/slivar/gnomad.hg38.genomes.v3.zip}"
: "${SLIVAR_JS:=$NGS_BASE_DIR/work/slivar/slivar-functions.js}"

# コントロールBAM
: "${CTR_BAM_DIR:=}"
: "${CTR_BAM_PATTERN:=*.bam}"

#===============================================================================
# ツールパス
#===============================================================================

: "${EXOMISER_DIR:=$HOME/tools/exomiser/exomiser-cli-14.0.2}"
: "${EXOMISER_JAR:=exomiser-cli-14.0.2.jar}"

#===============================================================================
# Conda環境
#===============================================================================

: "${CONDA_ENV_QC:=wes}"
: "${CONDA_ENV_VEP:=vep_clean}"
: "${CONDA_ENV_EXOMISER:=exomiser}"
: "${CONDA_ENV_CNVKIT:=cnvkit}"
: "${CONDA_ENV_SLIVAR:=slivar_env}"

#===============================================================================
# Docker/コンテナ設定
#===============================================================================

: "${CONTAINER_RUNTIME:=docker}"
: "${PB_VERSION:=4.6.0-1}"
: "${PB_IMAGE:=nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}}"
: "${GLNEXUS_IMAGE:=ghcr.io/dnanexus-rnd/glnexus:v1.4.1}"
: "${DOCKER_MOUNT_PATHS:=-v $HOME:$HOME}"

#===============================================================================
# リソース設定（自動検出またはマニュアル）
#===============================================================================

# CPU数
if [[ -z "${NUM_CPUS:-}" || "${NUM_CPUS}" == "0" ]]; then
    NUM_CPUS=$(nproc 2>/dev/null || echo 4)
fi

# メモリ（GB）
if [[ -z "${MEMORY_GB:-}" || "${MEMORY_GB}" == "0" ]]; then
    MEMORY_GB=$(free -g 2>/dev/null | awk '/^Mem:/{print $2}' || echo 16)
fi

# GPU数
if [[ -z "${NUM_GPUS:-}" ]]; then
    if command -v nvidia-smi &>/dev/null; then
        NUM_GPUS=$(nvidia-smi -L 2>/dev/null | wc -l || echo 0)
    else
        NUM_GPUS=0
    fi
fi

# スレッド設定（メモリに基づく）
if [[ -z "${VEP_FORK:-}" ]]; then
    if [[ "$MEMORY_GB" -ge 64 ]]; then
        VEP_FORK=4
    else
        VEP_FORK=2
    fi
fi

: "${FASTQC_THREADS:=$((NUM_CPUS / 2))}"
: "${FASTP_THREADS:=$((NUM_CPUS / 2))}"
: "${CNVKIT_THREADS:=$((NUM_CPUS / 4))}"

#===============================================================================
# フィルタ閾値
#===============================================================================

: "${MIN_DP:=10}"
: "${GQ_STRICT:=20}"
: "${GQ_LOOSE:=10}"
: "${AB_MIN:=0.25}"
: "${AB_MAX:=0.75}"

: "${AF_GNOMAD_MAX:=0.01}"
: "${AF_NHOMALT_MAX:=1}"
: "${AF_REGENERON_MAX:=0.01}"

: "${SPLICEAI_THRESHOLD:=0.7}"
: "${ALPHAMISSENSE_THRESHOLD:=0.9}"

#===============================================================================
# VEP dbNSFP フィールド
#===============================================================================

: "${VEP_DBNSFP_FIELDS:=REVEL_score,MVP_score,CADD_phred,CADD_raw,popEVE_score,popEVE_pred,AlphaMissense_score,AlphaMissense_pred,MutPred2_score,BayesDel_addAF_score,clinvar_clnsig,clinvar_trait,clinvar_OMIM_id,gnomAD4.1_joint_POPMAX_AF,gnomAD4.1_joint_nhomalt,RegeneronME_ALL_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred}"

#===============================================================================
# Exomiser設定
#===============================================================================

: "${EXOMISER_FREQ_MAX:=1.0}"
: "${EXOMISER_NUM_GENES:=50}"

#===============================================================================
# Singularity対応（オプション）
#===============================================================================

if [[ "$CONTAINER_RUNTIME" == "singularity" ]]; then
    : "${SINGULARITY_IMAGE_DIR:=$HOME/singularity_images}"

    # Parabricksイメージ変換
    PB_SIF="$SINGULARITY_IMAGE_DIR/parabricks_${PB_VERSION}.sif"
    if [[ ! -f "$PB_SIF" ]]; then
        echo "[WARN] Singularity image not found: $PB_SIF"
        echo "       Convert with: singularity pull $PB_SIF docker://$PB_IMAGE"
    fi

    # Dockerコマンドをsingularityに置き換える関数
    docker() {
        local args=("$@")

        # --rm --gpus all を除去
        args=("${args[@]/--rm/}")
        args=("${args[@]/--gpus all/}")

        # イメージ名をSIFに変換
        for i in "${!args[@]}"; do
            if [[ "${args[$i]}" == "$PB_IMAGE" ]]; then
                args[$i]="$PB_SIF"
            fi
        done

        singularity exec --nv "${args[@]}"
    }
fi

#===============================================================================
# 確認メッセージ
#===============================================================================

if [[ "${NGS_ENV_VERBOSE:-0}" == "1" ]]; then
    echo "==============================================================================="
    echo " NGS Pipeline v4 - Environment Loaded"
    echo "==============================================================================="
    echo "Base Dir:      $NGS_BASE_DIR"
    echo "Reference:     $REF"
    echo "VEP Cache:     $VEP_CACHE"
    echo "CPUs:          $NUM_CPUS"
    echo "Memory:        ${MEMORY_GB}GB"
    echo "GPUs:          $NUM_GPUS"
    echo "VEP Fork:      $VEP_FORK"
    echo "Container:     $CONTAINER_RUNTIME"
    echo "==============================================================================="
fi
