#!/usr/bin/env bash
###############################################################################
# pipeline_config.sh - NGSパイプライン共通設定ライブラリ
# Version: 6.1
#
# 概要:
#   Trio/Singletonパイプラインで共通して使用される設定変数を定義する。
#   VEP fork/buffer計算、GPU最適化、リソース割り当て、リファレンスパス、
#   ツールパス、conda環境名、GUIフラグ橋渡し、フィルタ閾値等を提供する。
#
# 前提条件:
#   - pipeline_common.sh が先にsourceされていること（detect_hardware()が必要）
#   - detect_hardware() が呼び出し済みであること
#     （USABLE_CPUS, USABLE_RAM_GB, GPU_VRAM_MB等が設定済み）
#
# 使い方:
#   source "${SCRIPT_DIR}/lib/pipeline_common.sh"
#   detect_hardware
#   source "${SCRIPT_DIR}/lib/pipeline_config.sh"
#
###############################################################################

# Include guard: 二重読み込み防止
[[ "${_PIPELINE_CONFIG_LOADED:-}" == "true" ]] && return 0
_PIPELINE_CONFIG_LOADED=true

###############################################################################
# リソース設定 (自動最適化)
# CPU割り当て（USABLE_CPUSを基準に分配）
###############################################################################

FASTQC_THREADS=${FASTQC_THREADS:-$((USABLE_CPUS / 3 * 2))}  # ~67% for FastQC (I/O集約的)
FASTP_THREADS=${FASTP_THREADS:-$((USABLE_CPUS / 2))}        # 50% for fastp (CPU集約的)
CNVKIT_THREADS=${CNVKIT_THREADS:-$((USABLE_CPUS / 2))}      # 50% for CNVkit (CPU集約的)
BGZIP_THREADS=${BGZIP_THREADS:-$((USABLE_CPUS / 2))}        # 50% for bgzip (I/O集約的)
BCFTOOLS_THREADS=${BCFTOOLS_THREADS:-$((USABLE_CPUS / 3))}  # 33% for bcftools (メモリ集約的)
SAMTOOLS_THREADS=${SAMTOOLS_THREADS:-$((USABLE_CPUS / 3))}  # 33% for samtools
GATK_THREADS=${GATK_THREADS:-$((USABLE_CPUS / 2))}          # 50% for GATK

###############################################################################
# VEP並列数（RAMとCPU基準で最適化）
# VEPは1フォークあたり約8-12GBのRAMを使用
# CPUコア数も考慮して、CPU集約的処理とI/O待ちのバランスを取る
###############################################################################

if [[ -z "${VEP_FORK:-}" ]]; then
    # RAMベースの最大フォーク数を計算（余裕を持たせて10GB/フォークとして計算）
    RAM_BASED_FORK=$((USABLE_RAM_GB / 10))
    # CPUベースの推奨フォーク数（CPUコア数の50-70%程度）
    CPU_BASED_FORK=$((USABLE_CPUS * 60 / 100))
    # より小さい方を採用（ボトルネックを避ける）
    CALCULATED_FORK=$((RAM_BASED_FORK < CPU_BASED_FORK ? RAM_BASED_FORK : CPU_BASED_FORK))

    # 範囲チェックと調整（高RAM環境では最大20フォークまで許可）
    if [[ $USABLE_RAM_GB -ge 160 ]]; then
        VEP_FORK=$((CALCULATED_FORK > 20 ? 20 : (CALCULATED_FORK < 12 ? 12 : CALCULATED_FORK)))  # 高RAMシステム（160GB+）: 12-20フォーク
    elif [[ $USABLE_RAM_GB -ge 128 ]]; then
        VEP_FORK=$((CALCULATED_FORK > 16 ? 16 : (CALCULATED_FORK < 8 ? 8 : CALCULATED_FORK)))    # 中高RAMシステム（128-159GB）: 8-16フォーク
    elif [[ $USABLE_RAM_GB -ge 64 ]]; then
        VEP_FORK=$((CALCULATED_FORK > 10 ? 10 : (CALCULATED_FORK < 4 ? 4 : CALCULATED_FORK)))    # 中RAMシステム（64-127GB）: 4-10フォーク
    elif [[ $USABLE_RAM_GB -ge 32 ]]; then
        VEP_FORK=$((CALCULATED_FORK > 6 ? 6 : (CALCULATED_FORK < 2 ? 2 : CALCULATED_FORK)))      # 低中RAMシステム（32-63GB）: 2-6フォーク
    else
        VEP_FORK=2   # 低RAMシステム（32GB未満）: 2フォーク
    fi
fi

###############################################################################
# VEPバッファサイズ（RAMとVEP_FORKに基づいて最適化）
# バッファサイズは、VEPが一度に処理するバリアント数を制御
# 大きいほどメモリ使用量が増えるが、I/O効率が向上
###############################################################################

if [[ -z "${VEP_BUFFER_SIZE:-}" ]]; then
    if [[ $USABLE_RAM_GB -ge 160 && $VEP_FORK -ge 6 ]]; then
        VEP_BUFFER_SIZE=15000  # 高RAM: 15,000バリアント
    elif [[ $USABLE_RAM_GB -ge 128 && $VEP_FORK -ge 6 ]]; then
        VEP_BUFFER_SIZE=12000  # 中高RAM: 12,000バリアント
    elif [[ $USABLE_RAM_GB -ge 64 ]]; then
        VEP_BUFFER_SIZE=10000  # 中RAM: 10,000バリアント
    elif [[ $USABLE_RAM_GB -ge 32 ]]; then
        VEP_BUFFER_SIZE=5000   # 低中RAM: 5,000バリアント
    else
        VEP_BUFFER_SIZE=3000   # 低RAM: 3,000バリアント
    fi
fi

###############################################################################
# VEP染色体別並列設定
###############################################################################
# Step 6 で主染色体ごとに VEP を並列実行するためのチューニング
#   VEP_PARALLEL_CHRS: 同時に走る染色体数 (× FORK_PER_CHR がコア消費)
#   VEP_FORK_PER_CHR : 各染色体内の VEP --fork 値
# 既定: 6 chrs × fork=4 = 24 コア (RTX5090 24-core ノートPC前提)

if [[ -z "${VEP_PARALLEL_CHRS:-}" ]]; then
    if   [[ $USABLE_RAM_GB -ge 128 ]] && [[ $USABLE_CPUS -ge 20 ]]; then
        VEP_PARALLEL_CHRS=6
    elif [[ $USABLE_RAM_GB -ge 64  ]] && [[ $USABLE_CPUS -ge 12 ]]; then
        VEP_PARALLEL_CHRS=4
    else
        VEP_PARALLEL_CHRS=2
    fi
fi

if [[ -z "${VEP_FORK_PER_CHR:-}" ]]; then
    # USABLE_CPUS / VEP_PARALLEL_CHRS で割り当て、[1,4] にクランプ
    _vep_cpus_per_chr=$(( USABLE_CPUS / VEP_PARALLEL_CHRS ))
    if   [[ $_vep_cpus_per_chr -ge 4 ]]; then VEP_FORK_PER_CHR=4
    elif [[ $_vep_cpus_per_chr -ge 3 ]]; then VEP_FORK_PER_CHR=3
    elif [[ $_vep_cpus_per_chr -ge 2 ]]; then VEP_FORK_PER_CHR=2
    else                                      VEP_FORK_PER_CHR=1
    fi
    unset _vep_cpus_per_chr
fi

###############################################################################
# GPU設定
###############################################################################

NUM_GPUS=${NUM_GPUS:-${NUM_GPUS_DETECTED:-1}}
[[ $NUM_GPUS -lt 1 ]] && NUM_GPUS=1

#--- GPU メモリ最適化設定（4段階GPUメモリティア）---
if [[ $GPU_VRAM_MB -ge 20000 ]]; then
    GPU_LOW_MEMORY=false
    BWA_NSTREAMS=2           # 高速モード（20GB+ VRAM）
    DEEPVARIANT_BATCH_SIZE=64
elif [[ $GPU_VRAM_MB -ge 12000 ]]; then
    GPU_LOW_MEMORY=false
    BWA_NSTREAMS=2           # 標準モード（12-19GB VRAM）
    DEEPVARIANT_BATCH_SIZE=32
elif [[ $GPU_VRAM_MB -ge 8000 ]]; then
    GPU_LOW_MEMORY=true
    BWA_NSTREAMS=1           # 省メモリモード（8-11GB VRAM）
    DEEPVARIANT_BATCH_SIZE=16
else
    GPU_LOW_MEMORY=true
    BWA_NSTREAMS=1           # 最小メモリモード（8GB未満）
    DEEPVARIANT_BATCH_SIZE=8
fi

###############################################################################
# リソース設定の表示
###############################################################################

echo " Resource Allocation:"
echo "   FastQC Threads:    ${FASTQC_THREADS}"
echo "   fastp Threads:      ${FASTP_THREADS}"
echo "   CNVkit Threads:     ${CNVKIT_THREADS}"
echo "   bgzip Threads:      ${BGZIP_THREADS}"
echo "   bcftools Threads:   ${BCFTOOLS_THREADS}"
echo "   samtools Threads:   ${SAMTOOLS_THREADS}"
echo "   GATK Threads:       ${GATK_THREADS}"
echo "   VEP Forks:          ${VEP_FORK} (buffer_size=${VEP_BUFFER_SIZE})"
echo "   VEP per-chr parallel: ${VEP_PARALLEL_CHRS} chrs × fork=${VEP_FORK_PER_CHR}"
if [[ "$GPU_VRAM_MB" != "0" && "$GPU_VRAM_MB" != "" ]]; then
    echo "   GPU Mode:          ${GPU_LOW_MEMORY:+Low Memory}${GPU_LOW_MEMORY:-High Performance}"
    echo "   BWA Streams:       ${BWA_NSTREAMS}"
    echo "   DeepVariant Batch: ${DEEPVARIANT_BATCH_SIZE}"
fi
echo "==============================================================================="
echo ""

###############################################################################
# 解析モード設定 (WES/WGS)
###############################################################################

ANALYSIS_TYPE="WGS"
TARGET_BED=""
CNVKIT_TARGET=""

###############################################################################
# リファレンスファイル (extradrive3に統一)
###############################################################################

REF_BASE="${REF_BASE:-/data/extradrive3/reference}"
REF="${REF:-${REF_BASE}/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
KNOWN_SITES="${KNOWN_SITES:-${REF_BASE}/dbsnp/resources_broad_hg38_v0_Homo_sapiens_assembly38.dbsnp138.vcf}"
DBNSFP="${DBNSFP:-${REF_BASE}/dbnsfp/dbNSFP5.3.1a_grch38.gz}"
SPLICEAI_SNV="${SPLICEAI_SNV:-${REF_BASE}/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz}"
SPLICEAI_INDEL="${SPLICEAI_INDEL:-${REF_BASE}/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz}"
HGMD_VCF="${HGMD_VCF:-${REF_BASE}/hgmd/HGMD_Pro_2024.3_hg38.vcf.gz}"
CLINVAR_VCF="${CLINVAR_VCF:-${REF_BASE}/clinvar/clinvar.vcf.gz}"
CADD_SNV="${CADD_SNV:-${REF_BASE}/cadd/whole_genome_SNVs.tsv.gz}"
CADD_INDEL="${CADD_INDEL:-${REF_BASE}/cadd/gnomad.genomes.r4.0.indel.tsv.gz}"
VEP_CACHE="${VEP_CACHE:-$HOME/.vep}"

###############################################################################
# VEPキャッシュRAMディスク高速化
# /dev/shm (tmpfs) にVEPキャッシュをコピーしてI/Oを高速化
###############################################################################

VEP_RAMDISK_CACHE="/dev/shm/vep_cache_$(id -u)"
USE_VEP_RAMDISK=${USE_VEP_RAMDISK:-true}
if $USE_VEP_RAMDISK; then
    VEP_CACHE_SIZE_KB=$(du -sk "$HOME/.vep" 2>/dev/null | cut -f1 || echo "0")
    SHM_AVAIL_KB=$(df -k /dev/shm 2>/dev/null | tail -1 | awk '{print $4}' || echo "0")
    # RAMディスクに十分な空き容量があるか確認（キャッシュサイズ + 10GB余裕）
    REQUIRED_KB=$((VEP_CACHE_SIZE_KB + 10485760))
    if [[ $SHM_AVAIL_KB -gt $REQUIRED_KB ]]; then
        if [[ ! -d "$VEP_RAMDISK_CACHE/homo_sapiens" ]]; then
            echo " Copying VEP cache to RAM disk ($((VEP_CACHE_SIZE_KB/1024/1024))GB → /dev/shm)..."
            mkdir -p "$VEP_RAMDISK_CACHE"
            cp -r "$HOME/.vep"/* "$VEP_RAMDISK_CACHE/" 2>/dev/null || true
            echo " VEP cache copied to RAM disk"
        else
            echo " VEP RAM disk cache already exists"
        fi
        VEP_CACHE="$VEP_RAMDISK_CACHE"
        echo " VEP cache: $VEP_CACHE (RAM disk)"
    else
        echo " Insufficient /dev/shm space for VEP cache (need $((REQUIRED_KB/1024/1024))GB, available $((SHM_AVAIL_KB/1024/1024))GB)"
        echo " VEP cache: $VEP_CACHE (disk)"
    fi
fi

###############################################################################
# ツールパス
###############################################################################

EXOMISER_DIR="${EXOMISER_DIR:-/home/user/tools/exomiser/exomiser-cli-14.0.2}"
EXOMISER_JAR="${EXOMISER_JAR:-exomiser-cli-14.0.2.jar}"
EXOMISER_JAVA="${EXOMISER_JAVA:-/home/user/miniconda3/envs/exomiser/bin/java}"
SLIVAR_GNOMAD="${SLIVAR_GNOMAD:-${REF_BASE}/slivar/gnomad.hg38.genomes.v3.zip}"
SLIVAR_JS="${SLIVAR_JS:-${REF_BASE}/slivar/slivar-functions.js}"
# ALT rescue (2026-08-24): Parabricks 整列の hg38 ALT 盲点を bwa-mem2 部分再整列で回復 (Step 2b)
RUN_ALT_RESCUE="${RUN_ALT_RESCUE:-true}"
ALT_RESCUE_SCRIPT="${ALT_RESCUE_SCRIPT:-/home/user/NGS/scripts/alt_rescue_realign.sh}"
CTR_BAM_DIR="${CTR_BAM_DIR:-/data/extradrive3/ctr/bam}"
CTR_BAM_PATTERN="${CTR_BAM_PATTERN:-Macro_t2m_*.bqsr.bam}"
# 患者 BAM を alt-rescue する場合、CNV コントロールも alt-rescue 版で揃える (整列方式の不一致 = ALT 領域の偽 DUP を防ぐ)
if [[ "$RUN_ALT_RESCUE" == "true" ]] && ls /data/extradrive1/reference/twist/altrescue/bam/Macro_t2m_*.bam >/dev/null 2>&1 \
   && [[ "$CTR_BAM_DIR" == "/data/extradrive3/ctr/bam" ]]; then
    CTR_BAM_DIR="/data/extradrive1/reference/twist/altrescue/bam"
    CTR_BAM_PATTERN="Macro_t2m_*.bam"
fi

#--- CNV正常コントロールコホート (bait/プラットフォーム別) -------------------
# CNV_CONTROL_COHORT に config/cnv_control_cohorts.tsv の name を指定すると
# CTR_BAM_DIR/CTR_BAM_PATTERN/CLINCNV_NORMAL_DIR/TARGET_BED を一括解決する。
# 例: CNV_CONTROL_COHORT=twist / macrogen_wgs / nanbyomu
# 未指定("")なら従来どおり上の個別変数をそのまま使う。
# 重要: CNVはbait一致コントロールが大前提 — WES検体にWGSコホート(またはその逆)を
# 使うとread-depth系統誤差で偽陽性/偽陰性が激増する。
CNV_CONTROL_COHORT="${CNV_CONTROL_COHORT:-}"
CNV_COHORT_TSV="${CNV_COHORT_TSV:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." 2>/dev/null && pwd)/config/cnv_control_cohorts.tsv}"
if [[ -n "$CNV_CONTROL_COHORT" && -f "$CNV_COHORT_TSV" ]]; then
    _cohort_line=$(awk -F'\t' -v n="$CNV_CONTROL_COHORT" '!/^#/ && $1==n {print; exit}' "$CNV_COHORT_TSV")
    if [[ -n "$_cohort_line" ]]; then
        _c_glob=$(echo "$_cohort_line" | cut -f3)
        _c_cov=$(echo "$_cohort_line" | cut -f4)
        _c_bed=$(echo "$_cohort_line" | cut -f5)
        if [[ -n "$_c_glob" && "$_c_glob" != "-" ]]; then
            CTR_BAM_DIR=$(dirname "$_c_glob")
            CTR_BAM_PATTERN=$(basename "$_c_glob")
        fi
        [[ -n "$_c_cov" && "$_c_cov" != "-" ]] && CLINCNV_NORMAL_DIR="$_c_cov"
        [[ -n "$_c_bed" && "$_c_bed" != "-" && -z "${TARGET_BED:-}" ]] && TARGET_BED="$_c_bed"
        # 拡張列 (v6.2): 事前構築リファレンス (存在すれば各ツールが優先使用)
        _c_il=$(echo "$_cohort_line" | cut -f8)
        _c_gcnv=$(echo "$_cohort_line" | cut -f9)
        _c_cnn=$(echo "$_cohort_line" | cut -f10)
        _c_ed=$(echo "$_cohort_line" | cut -f11)
        _c_xhmm=$(echo "$_cohort_line" | cut -f12)
        [[ -n "$_c_il" && "$_c_il" != "-" ]] && CNV_INTERVAL_LIST="${CNV_INTERVAL_LIST:-$_c_il}"
        [[ -n "$_c_gcnv" && "$_c_gcnv" != "-" ]] && GCNV_MODEL_DIR="${GCNV_MODEL_DIR:-$_c_gcnv}"
        [[ -n "$_c_cnn" && "$_c_cnn" != "-" ]] && CNVKIT_REFERENCE_CNN="${CNVKIT_REFERENCE_CNN:-$_c_cnn}"
        [[ -n "$_c_ed" && "$_c_ed" != "-" ]] && EXOMEDEPTH_REF_COUNTS="${EXOMEDEPTH_REF_COUNTS:-$_c_ed}"
        [[ -n "$_c_xhmm" && "$_c_xhmm" != "-" ]] && XHMM_PON_MATRIX="${XHMM_PON_MATRIX:-$_c_xhmm}"
        echo "[config] CNV control cohort '$CNV_CONTROL_COHORT': BAM=$CTR_BAM_DIR/$CTR_BAM_PATTERN clincnv_cov=${CLINCNV_NORMAL_DIR:--} bed=${TARGET_BED:--} gcnv_model=${GCNV_MODEL_DIR:--} cnvkit_pon=${CNVKIT_REFERENCE_CNN:--}"
    else
        echo "[config] WARN: CNV_CONTROL_COHORT='$CNV_CONTROL_COHORT' が $CNV_COHORT_TSV に見つかりません — 個別変数の値を使用" >&2
    fi
fi

# ── ALT rescue 整合ガード (2026-08-24) ────────────────────────────────────────
# Nanbyome PoN (100検体) は元 BAM が一部しか残っておらず alt-rescue 版を作れない。
# 患者だけ rescue すると ALT 領域が対照比で一斉に偽 DUP になるため、
# CNV コントロールが alt-rescue 版 (<bam>.alt_rescue.txt が併存) でない場合は自動で無効化する。
if [[ "${RUN_ALT_RESCUE:-true}" == "true" ]]; then
    if ! ls "$CTR_BAM_DIR"/*.alt_rescue.txt >/dev/null 2>&1; then
        echo "[config] RUN_ALT_RESCUE=false に自動変更: CNVコントロール ($CTR_BAM_DIR) が alt-rescue 版ではないため" \
             "(整列方式の不一致は ALT 領域の偽 DUP を生む。Twist の Macro_t2m 対照なら twist/altrescue/bam を使うこと)"
        RUN_ALT_RESCUE=false
    fi
fi
ANNOTSV_BIN="${ANNOTSV_BIN:-/home/user/NGS/tools/AnnotSV/bin/AnnotSV}"
ANNOTSV_DATA="${ANNOTSV_DATA:-/home/user/NGS/tools/AnnotSV/share/AnnotSV}"
PLINK_BIN="${PLINK_BIN:-/home/user/miniconda3/envs/wes/bin/plink}"
VCFTOOLS_BIN="${VCFTOOLS_BIN:-/usr/bin/vcftools}"

###############################################################################
# スクリプトパス
###############################################################################

VCF_TO_EXCEL_SCRIPT="${VCF_TO_EXCEL_SCRIPT:-/home/user/NGS/scripts/vcf_to_excel_pysam.py}"
SLIVAR_TO_EXCEL_SCRIPT="${SLIVAR_TO_EXCEL_SCRIPT:-/home/user/NGS/scripts/slivar_to_excel_pysam.py}"
HIGH_DAMAGE_SCRIPT="${HIGH_DAMAGE_SCRIPT:-/home/user/NGS/scripts/extract_high_damage_variants_pysam.py}"
SPLITVEP_FILTER_SCRIPT="${SPLITVEP_FILTER_SCRIPT:-/home/user/NGS/scripts/vep_filter_splitvep.sh}"
SPLITVEP_PARSE_SCRIPT="${SPLITVEP_PARSE_SCRIPT:-/home/user/NGS/scripts/vep_splitvep_parse.py}"
SORT_SLIVAR_SCRIPT="${SORT_SLIVAR_SCRIPT:-/home/user/NGS/scripts/sort_slivar_results.py}"
SORT_SLIVAR_PYTHON="${SORT_SLIVAR_PYTHON:-$HOME/miniconda3/bin/python}"

###############################################################################
# Docker設定
###############################################################################

PB_VERSION="${PB_VERSION:-4.6.0-1}"
PB_IMAGE="${PB_IMAGE:-nvcr.io/nvidia/clara/clara-parabricks:${PB_VERSION}}"
GLNEXUS_IMAGE="${GLNEXUS_IMAGE:-quay.io/biocontainers/glnexus:1.4.1--h671cb6e_1}"
# セキュリティ: 配列ベースのDocker引数構築（eval排除、シェルインジェクション防止）
DOCKER_MOUNT_ARGS_BASE=(-v /home/user:/home/user -v /data:/data -v /tmp:/tmp)
DOCKER_MOUNT_ARGS=()
DOCKER_ENV_ARGS=(-e TMPDIR=/tmp)

###############################################################################
# Conda環境名
###############################################################################

CONDA_ENV_QC="${CONDA_ENV_QC:-wes}"
CONDA_ENV_VEP="${CONDA_ENV_VEP:-vep115}"
CONDA_ENV_EXOMISER="${CONDA_ENV_EXOMISER:-exomiser}"
CONDA_ENV_CNVKIT="${CONDA_ENV_CNVKIT:-CNVkit_env}"
CONDA_ENV_CLINCNV="${CONDA_ENV_CLINCNV:-clincnv_r36}"
CONDA_ENV_EXCAVATOR2="${CONDA_ENV_EXCAVATOR2:-excavator2_env}"
CONDA_ENV_XHMM="${CONDA_ENV_XHMM:-xhmm_env}"
CONDA_ENV_SLIVAR="${CONDA_ENV_SLIVAR:-slivar_env}"
CONDA_ENV_GATK="${CONDA_ENV_GATK:-wes}"  # GATK is installed in wes environment
CONDA_ENV_MANTA="${CONDA_ENV_MANTA:-manta_env}"
CONDA_ENV_DELLY="${CONDA_ENV_DELLY:-delly_env}"
CONDA_ENV_SMOOVE="${CONDA_ENV_SMOOVE:-smoove_env}"
CONDA_ENV_SURVIVOR="${CONDA_ENV_SURVIVOR:-survivor_env}"
CONDA_ENV_PHASING="${CONDA_ENV_PHASING:-phasing_env}"
CONDA_ENV_MEGANE="${CONDA_ENV_MEGANE:-megane_env}"

###############################################################################
# SV/ME/フェージング解析設定
###############################################################################

RUN_SV_ANALYSIS=${RUN_SV_ANALYSIS:-true}  # SV解析全体のフラグ（falseの場合、すべてのSVツールをスキップ）
RUN_MANTA=${RUN_MANTA:-true}
RUN_DELLY=${RUN_DELLY:-true}
RUN_SMOOVE=${RUN_SMOOVE:-true}
RUN_SURVIVOR=${RUN_SURVIVOR:-true}
RUN_WHATSHAP=${RUN_WHATSHAP:-true}
RUN_MEGANE=${RUN_MEGANE:-true}
RUN_PROMOTERAI=${RUN_PROMOTERAI:-false}  # PromoterAI: プロモーター変異の発現影響予測

###############################################################################
# Manta設定
###############################################################################

MANTA_CONFIG="${MANTA_CONFIG:-/home/user/miniconda3/envs/manta_env/bin/configManta.py}"
MANTA_EXOME_MODE=${MANTA_EXOME_MODE:-false}

###############################################################################
# Delly設定
###############################################################################

DELLY_BIN="${DELLY_BIN:-delly}"
DELLY_EXCLUDE="${DELLY_EXCLUDE:-/data/extradrive3/reference/delly/human.hg38.excl.tsv}"

###############################################################################
# Smoove設定
###############################################################################

SMOOVE_BIN="${SMOOVE_BIN:-smoove}"

###############################################################################
# SURVIVOR設定
###############################################################################

SURVIVOR_BIN="${SURVIVOR_BIN:-SURVIVOR}"
SURVIVOR_DISTANCE=1000  # 統合時の距離閾値（bp）
SURVIVOR_MIN_CALLERS=${SURVIVOR_MIN_CALLERS:-2}  # 最低コーラー数（SV統合に必要な最小ツール数）
SURVIVOR_MIN_SIZE=50    # 最小SVサイズ（bp）
SURVIVOR_TYPE=1         # SVタイプの一致が必要（1=必要、0=不要）

###############################################################################
# MEGAnE設定
###############################################################################

MEGANE_DIR="${MEGANE_DIR:-/home/user/NGS/tools/MEGAnE}"
MEGANE_KMER_DB="${MEGANE_KMER_DB:-/data/extradrive3/reference/megane/kmer_db}"
MEGANE_REF="${MEGANE_REF:-/data/extradrive2/NGS/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
MEGANE_BLAST_DB="${MEGANE_BLAST_DB:-/data/extradrive2/NGS/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta.db}"
MEGANE_REPOUT="${MEGANE_REPOUT:-/data/extradrive2/NGS/reference/hg38.fa.out}"
MEGANE_REP="${MEGANE_REP:-${MEGANE_DIR}/docs/Dfam3.2_human.rep}"
MEGANE_MAINCHR="${MEGANE_MAINCHR:-${MEGANE_DIR}/docs/hg38_human_main_chrs_ucsc_style.txt}"
MEGANE_REPREMOVE="${MEGANE_REPREMOVE:-${MEGANE_DIR}/docs/human_non_ME_rep_headers.txt}"
MEGANE_PAA_ME="${MEGANE_PAA_ME:-${MEGANE_DIR}/docs/human_ME_with_polyA_tail.txt}"

###############################################################################
# PromoterAI設定
###############################################################################

PROMOTERAI_MODEL_DIR="${PROMOTERAI_MODEL_DIR:-/data/extradrive3/reference/promoterai/model}"
PROMOTERAI_CONDA_ENV="${PROMOTERAI_CONDA_ENV:-promoterai_env}"
PROMOTER_BED="${PROMOTER_BED:-/data/extradrive3/reference/promoterai/promoters_hg38_TSS2kb.bed}"
GENCODE_GTF="${GENCODE_GTF:-/data/extradrive3/reference/gencode/gencode.v44.annotation.gtf.gz}"
PROMOTERAI_THRESHOLD_HIGH="${PROMOTERAI_THRESHOLD_HIGH:-0.5}"
PROMOTERAI_THRESHOLD_MED="${PROMOTERAI_THRESHOLD_MED:-0.2}"

###############################################################################
# フィルタ閾値
# Filter thresholds with evidence citations:
###############################################################################

MIN_DP=${MIN_DP:-10}           # Standard clinical minimum depth
GQ_STRICT=${GQ_STRICT:-20}     # 99% genotype confidence (Phred scale)
GQ_LOOSE=${GQ_LOOSE:-10}       # 90% genotype confidence for exploratory
AB_MIN=${AB_MIN:-0.25}         # Het allele balance lower bound (Li 2011, Bioinformatics)
AB_MAX=${AB_MAX:-0.75}         # Het allele balance upper bound

AF_GNOMAD_MAX=${AF_GNOMAD_MAX:-0.01}  # Rare disease threshold (Richards et al. 2015, ACMG Standards)
AF_NHOMALT_MAX=1
AF_REGENERON_MAX=0.01
JP_AF_MAX=0.01        # 日本人集団頻度閾値 (HGVD / jMorp / ToMMo)
ACMG_SF_OPT_OUT="${ACMG_SF_OPT_OUT:-false}"  # 患者opt-out: trueで二次的所見レポートスキップ

SPLICEAI_THRESHOLD=${SPLICEAI_THRESHOLD:-0.5}       # High confidence (Jaganathan et al. 2019, Cell)
ALPHAMISSENSE_THRESHOLD=${ALPHAMISSENSE_THRESHOLD:-0.9}  # Likely pathogenic (Cheng et al. 2023, Science)
POPEVE_THRESHOLD=0.5
REVEL_THRESHOLD=${REVEL_THRESHOLD:-0.5}              # Recommended cutoff (Ioannidis et al. 2016, AJHG)
CADD_THRESHOLD=${CADD_THRESHOLD:-20}                 # Top 1% deleteriousness (Kircher et al. 2014, Nat Genet)

###############################################################################
# フィルタリング設定
# パース方式: pysam (CSQフィールドを完全保持)
###############################################################################

FILTER_CLINVAR_PLP=${FILTER_CLINVAR_PLP:-true}
FILTER_HGMD_DM=${FILTER_HGMD_DM:-true}
FILTER_ALPHAMISSENSE=${FILTER_ALPHAMISSENSE:-true}
FILTER_SPLICEAI=${FILTER_SPLICEAI:-true}
FILTER_POPEVE=${FILTER_POPEVE:-false}

###############################################################################
# Excel出力フラグ
###############################################################################

EXCEL_VEP_FULL=${EXCEL_VEP_FULL:-true}
EXCEL_AF_FILTERED=${EXCEL_AF_FILTERED:-true}
EXCEL_SLIVAR=${EXCEL_SLIVAR:-true}
EXCEL_HIGH_IMPACT=${EXCEL_HIGH_IMPACT:-true}
EXCEL_CLINVAR_PLP=${EXCEL_CLINVAR_PLP:-true}
EXCEL_HGMD_DM=${EXCEL_HGMD_DM:-true}
EXCEL_ALPHAMISSENSE=${EXCEL_ALPHAMISSENSE:-true}
EXCEL_SPLICEAI=${EXCEL_SPLICEAI:-true}
EXCEL_REVEL=${EXCEL_REVEL:-true}
EXCEL_CADD=${EXCEL_CADD:-true}
EXCEL_POPEVE=${EXCEL_POPEVE:-true}
EXCEL_ROW_HIGHLIGHT=${EXCEL_ROW_HIGHLIGHT:-true}
# Excel出力モード: minimal (~50列), standard (~100列, デフォルト), comprehensive (全カラム)
if [[ "${CLINICAL_MINIMAL:-false}" == "true" ]]; then
    EXCEL_MODE=${EXCEL_MODE:-minimal}   # CLINICAL_MINIMAL の既定は minimal
else
    EXCEL_MODE=${EXCEL_MODE:-standard}
fi

###############################################################################
# 高度解析モジュール設定
###############################################################################

RUN_GATK_GCNV=${RUN_GATK_GCNV:-true}
RUN_EXPANSION_HUNTER=${RUN_EXPANSION_HUNTER:-true}
RUN_CLINCNV=${RUN_CLINCNV:-false}        # ClinCNV: 臨床向けCNV解析 (WES/WGS両対応)
RUN_EXCAVATOR2=${RUN_EXCAVATOR2:-false}  # Excavator2: WES特化CNV解析 (WESモードの場合のみ有効)
RUN_XHMM=${RUN_XHMM:-false}              # xHMM: WES特化CNV解析 (コホート解析用)
RUN_ANNOTSV=${RUN_ANNOTSV:-true}  # AnnotSVアノテーション (マスターフラグ)
RUN_ANNOTSV_CNVKIT=${RUN_ANNOTSV_CNVKIT:-true}  # CNVkit結果のAnnotSVアノテーション
RUN_ANNOTSV_CLINCNV=${RUN_ANNOTSV_CLINCNV:-true}  # ClinCNV結果のAnnotSVアノテーション
RUN_ANNOTSV_EXCAVATOR2=${RUN_ANNOTSV_EXCAVATOR2:-true}  # Excavator2結果のAnnotSVアノテーション
RUN_ANNOTSV_MANTA=${RUN_ANNOTSV_MANTA:-true}  # Manta結果のAnnotSVアノテーション
RUN_ANNOTSV_DELLY=${RUN_ANNOTSV_DELLY:-true}  # Delly結果のAnnotSVアノテーション
RUN_ANNOTSV_SMOOVE=${RUN_ANNOTSV_SMOOVE:-true}  # Smoove結果のAnnotSVアノテーション
RUN_ANNOTSV_SURVIVOR=${RUN_ANNOTSV_SURVIVOR:-true}  # SURVIVOR結果のAnnotSVアノテーション
RUN_ANNOTSV_GCNV=${RUN_ANNOTSV_GCNV:-true}  # GATK gCNV結果のAnnotSVアノテーション

###############################################################################
# ClinCNV設定
###############################################################################

CLINCNV_PATH="${CLINCNV_PATH:-/home/user/NGS/tools/clincnv}"
CLINCNV_NORMAL_DIR="${CLINCNV_NORMAL_DIR:-}"  # 正常サンプルのカバレッジディレクトリ（オプション）

###############################################################################
# Excavator2設定
###############################################################################

EXCAVATOR2_PATH="${EXCAVATOR2_PATH:-/home/user/NGS/tools/EXCAVATOR2}"

###############################################################################
# xHMM設定
###############################################################################

XHMM_PATH="${XHMM_PATH:-/home/user/NGS/tools/xhmm}"
XHMM_PARAMS="${XHMM_PARAMS:-/home/user/NGS/tools/xhmm/params.txt}"

###############################################################################
# GUIから自動生成設定
###############################################################################

RUN_CNVKIT=${RUN_CNVKIT:-true}
RUN_EXOMISER=${RUN_EXOMISER:-true}

###############################################################################
# 臨床ミニマムモード
# CLINICAL_MINIMAL=true の場合、臨床必須解析のみ実行:
#   DeepVariant → VEP(MINIMAL) → AFフィルター → ClinVar P/LP → ACMG SF → Slivar
# SV/CNV/MEGAnE/ExpansionHunter/Exomiser/WhatsHap等はスキップ
###############################################################################

CLINICAL_MINIMAL=${CLINICAL_MINIMAL:-false}

if [[ "$CLINICAL_MINIMAL" == "true" ]]; then
    RUN_GATK=false
    RUN_SV_ANALYSIS=false
    RUN_MANTA=false
    RUN_DELLY=false
    RUN_SMOOVE=false
    RUN_SURVIVOR=false
    RUN_WHATSHAP=false
    RUN_MEGANE=false
    RUN_PROMOTERAI=false
    RUN_CNVKIT=false
    RUN_EXOMISER=false
    RUN_GATK_GCNV=false
    RUN_EXPANSION_HUNTER=false
    RUN_CLINCNV=false
    RUN_EXCAVATOR2=false
    RUN_XHMM=false
    RUN_ANNOTSV=false
    RUN_MOSAIC=${RUN_MOSAIC:-false}
    RUN_MTDNA=${RUN_MTDNA:-false}
    VEP_ANNOTATION_PRESET="${VEP_ANNOTATION_PRESET:-MINIMAL}"
    EXCEL_MODE="${EXCEL_MODE:-minimal}"
    echo " CLINICAL MINIMAL MODE: 臨床必須解析のみ実行"
fi

###############################################################################
# GUI統合設定
###############################################################################

GUI_MODE=${GUI_MODE:-false}           # GUIモード（trueの場合、ログをGUI形式で出力）
GUI_PROGRESS_FILE="${GUI_PROGRESS_FILE:-}"  # GUI進捗ファイル
GUI_LOG_FILE="${GUI_LOG_FILE:-}"      # GUIログファイル
GUI_CALLBACK_URL="${GUI_CALLBACK_URL:-}"  # GUI完了コールバックURL

###############################################################################
# GUI詳細設定 - ツール制御フラグ
# これらのフラグはGUIから動的に設定可能
# 環境変数で上書きされた場合、その値を優先
###############################################################################

#---------------------------------------------------------------------------
# [詳細設定] > [CNV解析] タブ
#---------------------------------------------------------------------------
GUI_CNV_ENABLE_CNVKIT=${GUI_CNV_ENABLE_CNVKIT:-}
GUI_CNV_ENABLE_GATK_GCNV=${GUI_CNV_ENABLE_GATK_GCNV:-}
GUI_CNV_ENABLE_CLINCNV=${GUI_CNV_ENABLE_CLINCNV:-}
GUI_CNV_ENABLE_EXCAVATOR2=${GUI_CNV_ENABLE_EXCAVATOR2:-}

#---------------------------------------------------------------------------
# [詳細設定] > [SV解析] タブ
#---------------------------------------------------------------------------
GUI_SV_ENABLE_MANTA=${GUI_SV_ENABLE_MANTA:-}
GUI_SV_ENABLE_DELLY=${GUI_SV_ENABLE_DELLY:-}
GUI_SV_ENABLE_SMOOVE=${GUI_SV_ENABLE_SMOOVE:-}

#---------------------------------------------------------------------------
# [詳細設定] > [リピート・ME解析] タブ
#---------------------------------------------------------------------------
GUI_REPEAT_ENABLE_EXPANSION_HUNTER=${GUI_REPEAT_ENABLE_EXPANSION_HUNTER:-}
GUI_REPEAT_ENABLE_MEGANE=${GUI_REPEAT_ENABLE_MEGANE:-}

#---------------------------------------------------------------------------
# [詳細設定] > [発現予測] タブ
#---------------------------------------------------------------------------
GUI_EXPR_ENABLE_PROMOTERAI=${GUI_EXPR_ENABLE_PROMOTERAI:-}

#---------------------------------------------------------------------------
# [臨床ミニマムモード] フラグ
#---------------------------------------------------------------------------
GUI_CLINICAL_MINIMAL=${GUI_CLINICAL_MINIMAL:-}

###############################################################################
# GUIフラグ → パイプラインフラグ連動
###############################################################################

# CNV解析
[[ -n "$GUI_CNV_ENABLE_CNVKIT" ]] && RUN_CNVKIT="$GUI_CNV_ENABLE_CNVKIT"
[[ -n "$GUI_CNV_ENABLE_GATK_GCNV" ]] && RUN_GATK_GCNV="$GUI_CNV_ENABLE_GATK_GCNV"
[[ -n "$GUI_CNV_ENABLE_CLINCNV" ]] && RUN_CLINCNV="$GUI_CNV_ENABLE_CLINCNV"
[[ -n "$GUI_CNV_ENABLE_EXCAVATOR2" ]] && RUN_EXCAVATOR2="$GUI_CNV_ENABLE_EXCAVATOR2"

# SV解析
[[ -n "$GUI_SV_ENABLE_MANTA" ]] && RUN_MANTA="$GUI_SV_ENABLE_MANTA"
[[ -n "$GUI_SV_ENABLE_DELLY" ]] && RUN_DELLY="$GUI_SV_ENABLE_DELLY"
[[ -n "$GUI_SV_ENABLE_SMOOVE" ]] && RUN_SMOOVE="$GUI_SV_ENABLE_SMOOVE"

# リピート・ME解析
[[ -n "$GUI_REPEAT_ENABLE_EXPANSION_HUNTER" ]] && RUN_EXPANSION_HUNTER="$GUI_REPEAT_ENABLE_EXPANSION_HUNTER"
[[ -n "$GUI_REPEAT_ENABLE_MEGANE" ]] && RUN_MEGANE="$GUI_REPEAT_ENABLE_MEGANE"

# 発現予測
[[ -n "$GUI_EXPR_ENABLE_PROMOTERAI" ]] && RUN_PROMOTERAI="$GUI_EXPR_ENABLE_PROMOTERAI"

# 臨床ミニマムモード
[[ -n "$GUI_CLINICAL_MINIMAL" ]] && CLINICAL_MINIMAL="$GUI_CLINICAL_MINIMAL"

###############################################################################
# 解析モード設定
###############################################################################

ANALYSIS_MODE=${ANALYSIS_MODE:-wgs}   # wgs または wes
TARGET_BED=${TARGET_BED:-}            # WESモード用ターゲットBED（WESモードで必須）

# WESモードの場合、Excavator2を自動的に有効化
if [[ "$ANALYSIS_MODE" == "wes" ]] && [[ -n "$TARGET_BED" ]]; then
    : ${RUN_EXCAVATOR2:=true}
    : ${RUN_XHMM:=false}
fi

###############################################################################
# 高度解析モジュール読み込み
###############################################################################

ADVANCED_MODULES="${ADVANCED_MODULES:-/home/user/NGS/scripts/advanced_analysis_modules.sh}"
if [[ -f "$ADVANCED_MODULES" ]]; then
    source "$ADVANCED_MODULES"
fi

###############################################################################
# VEP dbNSFP アノテーションプリセット
###############################################################################

VEP_ANNOTATION_PRESET="${VEP_ANNOTATION_PRESET:-STANDARD}"
VEP_CONFIG_DIR="${VEP_CONFIG_DIR:-/home/user/NGS/config}"
DBNSFP_GENE_FILE="${REF_BASE}/dbnsfp/dbNSFP5.3_gene.gz"

# load_preset_fields は pipeline_common.sh から提供
load_preset_fields "$VEP_ANNOTATION_PRESET"

###############################################################################
# G2P データファイル
# G2Pプラグインは適切にクオートされたCSV形式を期待
###############################################################################

G2P_DATA="${REF_BASE}/g2p/G2P_Panels_All.csv"

###############################################################################
# VEP高速化設定
###############################################################################

VEP_BUFFER_SIZE=${VEP_BUFFER_SIZE:-15000}
VEP_NO_STATS=${VEP_NO_STATS:-true}

###############################################################################
# Exomiser設定
###############################################################################

EXOMISER_FREQ_MAX=1.0
EXOMISER_NUM_GENES=50
EXOMISER_VARIANT_EFFECT_FILTER=${EXOMISER_VARIANT_EFFECT_FILTER:-true}

###############################################################################
# 日本人集団データベース設定 (HGVD / jMorp / ToMMo)
###############################################################################

HGVD_VCF="${HGVD_VCF:-${REF_BASE}/hgvd/HGVD_v3.0_GRCh38.vcf.gz}"
JMORP_DIR="${JMORP_DIR:-${REF_BASE}/jmorp}"
JMORP_VCF="${JMORP_VCF:-${JMORP_DIR}/jmorp_v3_GRCh38.vcf.gz}"
TOMMO_VCF="${TOMMO_VCF:-${REF_BASE}/tommo/tommo_54KJPN_GRCh38.vcf.gz}"
