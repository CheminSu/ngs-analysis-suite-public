#!/usr/bin/env bash
#
# detect_hardware.sh - ハードウェア自動検出 & 最適パイプライン設定の提案
#
# Usage:
#   ./bin/detect_hardware.sh              # 検出結果と推奨設定を表示
#   ./bin/detect_hardware.sh --generate   # conf/local.config を自動生成
#   ./bin/detect_hardware.sh --json       # JSON形式で出力（GUI連携用）

set -euo pipefail

# ═══════════════════════════════════════════════════════════════════════════════
# Hardware Detection
# ═══════════════════════════════════════════════════════════════════════════════

# CPU
CPU_CORES=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)
CPU_MODEL=$(grep "model name" /proc/cpuinfo 2>/dev/null | head -1 | sed 's/.*: //' || lscpu 2>/dev/null | grep "^Model name:" | sed 's/Model name:\s*//' || echo "unknown")

# Memory (GB)
if command -v free &>/dev/null; then
    TOTAL_MEM_GB=$(free -g | awk '/^Mem:/{print $2}')
elif [[ "$(uname)" == "Darwin" ]]; then
    TOTAL_MEM_GB=$(( $(sysctl -n hw.memsize 2>/dev/null || echo 8589934592) / 1073741824 ))
else
    TOTAL_MEM_GB=8
fi

# GPU
GPU_AVAILABLE=false
GPU_NAME="none"
GPU_MEM_MB=0
if command -v nvidia-smi &>/dev/null; then
    GPU_INFO=$(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true)
    if [[ -n "$GPU_INFO" ]]; then
        GPU_AVAILABLE=true
        GPU_NAME=$(echo "$GPU_INFO" | cut -d',' -f1 | xargs)
        GPU_MEM_MB=$(echo "$GPU_INFO" | cut -d',' -f2 | sed 's/[^0-9]//g')
    fi
fi

# Disk - find largest available mount
BEST_DISK_PATH="./work"
BEST_DISK_AVAIL_GB=0
for mount_point in / /data /scratch /tmp /media/*/extradrive* /mnt/*; do
    if [[ -d "$mount_point" ]]; then
        avail=$(df -BG "$mount_point" 2>/dev/null | awk 'NR==2{gsub(/G/,"",$4); print $4}' || echo 0)
        if (( avail > BEST_DISK_AVAIL_GB )); then
            BEST_DISK_AVAIL_GB=$avail
            BEST_DISK_PATH="$mount_point"
        fi
    fi
done

# ═══════════════════════════════════════════════════════════════════════════════
# Optimal Settings Calculation
# ═══════════════════════════════════════════════════════════════════════════════

# CPU: パイプライン用に80%確保（OS用に余裕を残す）
RECOMMENDED_CPUS=$(( CPU_CORES * 80 / 100 ))
(( RECOMMENDED_CPUS < 2 )) && RECOMMENDED_CPUS=2

# Memory: 85%確保（OS/バッファキャッシュ用に15%残す）
RECOMMENDED_MEM_GB=$(( TOTAL_MEM_GB * 85 / 100 ))
(( RECOMMENDED_MEM_GB < 4 )) && RECOMMENDED_MEM_GB=4

# VEP fork数: CPUの60%（VEPは各forkがメモリを消費するため）
VEP_FORK=$(( RECOMMENDED_CPUS * 60 / 100 ))
(( VEP_FORK < 1 )) && VEP_FORK=1
(( VEP_FORK > 20 )) && VEP_FORK=20

# GPU設定
USE_GPU_GATK=false
RUN_PROMOTERAI=false
if [[ "$GPU_AVAILABLE" == "true" ]]; then
    # VRAM 8GB以上でGATK GPU有効化
    if (( GPU_MEM_MB >= 8000 )); then
        USE_GPU_GATK=true
    fi
    # VRAM 12GB以上でPromoterAI有効化
    if (( GPU_MEM_MB >= 12000 )); then
        RUN_PROMOTERAI=true
    fi
fi

# パフォーマンスティア判定
if (( RECOMMENDED_CPUS >= 16 && RECOMMENDED_MEM_GB >= 96 )); then
    TIER="high"
    TIER_DESC="Full pipeline (全解析有効)"
    RUN_SV=true
    RUN_MEGANE=true
    RUN_EXPANSION_HUNTER=true
    RUN_MOSAIC=true
    RUN_MTDNA=true
    VEP_BUFFER=15000
elif (( RECOMMENDED_CPUS >= 8 && RECOMMENDED_MEM_GB >= 32 )); then
    TIER="medium"
    TIER_DESC="Standard pipeline (主要解析有効)"
    RUN_SV=true
    RUN_MEGANE=false
    RUN_EXPANSION_HUNTER=true
    RUN_MOSAIC=true
    RUN_MTDNA=true
    VEP_BUFFER=10000
elif (( RECOMMENDED_CPUS >= 4 && RECOMMENDED_MEM_GB >= 16 )); then
    TIER="low"
    TIER_DESC="Light pipeline (軽量解析のみ)"
    RUN_SV=false
    RUN_MEGANE=false
    RUN_EXPANSION_HUNTER=false
    RUN_MOSAIC=false
    RUN_MTDNA=true
    VEP_BUFFER=5000
else
    TIER="minimal"
    TIER_DESC="Minimal pipeline (VCF annotation only)"
    RUN_SV=false
    RUN_MEGANE=false
    RUN_EXPANSION_HUNTER=false
    RUN_MOSAIC=false
    RUN_MTDNA=false
    VEP_BUFFER=2000
fi

# Work directory
# When best disk is root "/", use $HOME to avoid unwritable /nextflow_work
_WORK_BASE="$BEST_DISK_PATH"
[[ "$_WORK_BASE" == "/" ]] && _WORK_BASE="$HOME"
if (( BEST_DISK_AVAIL_GB >= 500 )); then
    WORK_DIR="${_WORK_BASE}/nextflow_work"
elif (( BEST_DISK_AVAIL_GB >= 100 )); then
    WORK_DIR="${_WORK_BASE}/nextflow_work"
else
    WORK_DIR="./work"
    echo "WARNING: Largest disk has only ${BEST_DISK_AVAIL_GB}GB free. WGS requires ~200GB+ work space." >&2
fi

# ═══════════════════════════════════════════════════════════════════════════════
# Output
# ═══════════════════════════════════════════════════════════════════════════════

if [[ "${1:-}" == "--json" ]]; then
    cat <<EOF
{
  "hardware": {
    "cpu_cores": ${CPU_CORES},
    "cpu_model": "${CPU_MODEL}",
    "memory_gb": ${TOTAL_MEM_GB},
    "gpu_available": ${GPU_AVAILABLE},
    "gpu_name": "${GPU_NAME}",
    "gpu_memory_mb": ${GPU_MEM_MB},
    "best_disk_path": "${BEST_DISK_PATH}",
    "best_disk_avail_gb": ${BEST_DISK_AVAIL_GB}
  },
  "recommended": {
    "tier": "${TIER}",
    "max_cpus": ${RECOMMENDED_CPUS},
    "max_memory_gb": ${RECOMMENDED_MEM_GB},
    "vep_fork": ${VEP_FORK},
    "vep_buffer_size": ${VEP_BUFFER},
    "use_gpu_gatk": ${USE_GPU_GATK},
    "run_promoterai": ${RUN_PROMOTERAI},
    "run_sv_analysis": ${RUN_SV},
    "run_megane": ${RUN_MEGANE},
    "run_expansion_hunter": ${RUN_EXPANSION_HUNTER},
    "run_mosaic": ${RUN_MOSAIC},
    "run_mtdna": ${RUN_MTDNA},
    "work_dir": "${WORK_DIR}"
  }
}
EOF
    exit 0
fi

# Human-readable output
cat <<EOF
===============================================================================
  NGS Pipeline - Hardware Detection Report
===============================================================================

  [Hardware Detected]
    CPU          : ${CPU_MODEL}
    CPU Cores    : ${CPU_CORES}
    Memory       : ${TOTAL_MEM_GB} GB
    GPU          : ${GPU_AVAILABLE} (${GPU_NAME}, ${GPU_MEM_MB} MB VRAM)
    Best Disk    : ${BEST_DISK_PATH} (${BEST_DISK_AVAIL_GB} GB available)

  [Recommended Settings]  tier: ${TIER} — ${TIER_DESC}
    max_cpus     : ${RECOMMENDED_CPUS}
    max_memory   : ${RECOMMENDED_MEM_GB}.GB
    vep_fork     : ${VEP_FORK}
    vep_buffer   : ${VEP_BUFFER}
    use_gpu_gatk : ${USE_GPU_GATK}
    run_promoterai       : ${RUN_PROMOTERAI}
    run_sv_analysis      : ${RUN_SV}
    run_megane           : ${RUN_MEGANE}
    run_expansion_hunter : ${RUN_EXPANSION_HUNTER}
    run_mosaic           : ${RUN_MOSAIC}
    run_mtdna            : ${RUN_MTDNA}
    workDir              : ${WORK_DIR}

===============================================================================
EOF

# Generate config file
if [[ "${1:-}" == "--generate" ]]; then
    SCRIPT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
    CONFIG_FILE="${SCRIPT_DIR}/conf/local.config"

    cat > "$CONFIG_FILE" <<CONF
/*
 * Auto-generated by detect_hardware.sh
 * $(date '+%Y-%m-%d %H:%M:%S')
 *
 * Hardware: ${CPU_MODEL}, ${CPU_CORES} cores, ${TOTAL_MEM_GB}GB RAM
 * GPU: ${GPU_NAME} (${GPU_MEM_MB}MB VRAM)
 * Tier: ${TIER} — ${TIER_DESC}
 */

workDir = '${WORK_DIR}'

params {
    max_cpus   = ${RECOMMENDED_CPUS}
    max_memory = '${RECOMMENDED_MEM_GB}.GB'
    max_time   = '72.h'

    // VEP
    vep_fork        = ${VEP_FORK}
    vep_buffer_size = ${VEP_BUFFER}

    // GPU
    use_gpu_gatk   = ${USE_GPU_GATK}
    run_promoterai = ${RUN_PROMOTERAI}

    // Analyses (tier: ${TIER})
    run_sv_analysis      = ${RUN_SV}
    run_megane           = ${RUN_MEGANE}
    run_expansion_hunter = ${RUN_EXPANSION_HUNTER}
    run_mosaic           = ${RUN_MOSAIC}
    run_mtdna            = ${RUN_MTDNA}
}

executor {
    name   = 'local'
    cpus   = params.max_cpus
    memory = params.max_memory
}
CONF

    echo "  Generated: ${CONFIG_FILE}"
    echo ""
    echo "  Usage:"
    echo "    nextflow run main.nf -profile conda,local --input samples.csv"
    echo ""
fi
