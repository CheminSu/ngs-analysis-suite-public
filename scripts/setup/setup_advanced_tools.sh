#!/bin/bash
###############################################################################
# setup_advanced_tools.sh
# 高度な解析ツールのセットアップスクリプト
#
# 対象ツール:
#   - Manta (SV検出)
#   - ExpansionHunter Denovo (STR検出)
#   - Mobster (MEI検出)
#   - HaploGrep (mtDNAハプログループ)
#   - TRGT (タンデムリピート)
#   - その他
#
###############################################################################

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$SCRIPT_DIR")"
TOOLS_DIR="${NGS_ROOT}/tools"
mkdir -p "${TOOLS_DIR}"

LOG_FILE="${NGS_ROOT}/logs/setup_advanced_tools.log"
mkdir -p "$(dirname "$LOG_FILE")"

echo "========================================================================" | tee "$LOG_FILE"
echo "高度な解析ツール セットアップ" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

### 1. Manta (SV検出) #######################################################
echo ">>> 1. Manta セットアップ" | tee -a "$LOG_FILE"

if conda list | grep -q "^manta "; then
  echo "  ✓ Manta already installed via conda" | tee -a "$LOG_FILE"
else
  echo "  Installing Manta via conda..." | tee -a "$LOG_FILE"
  conda install -c bioconda manta -y 2>&1 | tee -a "$LOG_FILE" || {
    echo "  ⚠️  conda install failed, trying alternative method" | tee -a "$LOG_FILE"

    cd "$TOOLS_DIR"
    if [ ! -d "manta" ]; then
      wget https://github.com/Illumina/manta/releases/download/v1.6.0/manta-1.6.0.centos6_x86_64.tar.bz2 2>&1 | tee -a "$LOG_FILE"
      tar -xjf manta-1.6.0.centos6_x86_64.tar.bz2
      mv manta-1.6.0.centos6_x86_64 manta
      rm manta-1.6.0.centos6_x86_64.tar.bz2
      echo "  ✓ Manta installed to ${TOOLS_DIR}/manta" | tee -a "$LOG_FILE"
    fi
  }
fi

### 2. ExpansionHunter Denovo (STR検出) #####################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 2. ExpansionHunter Denovo セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -d "ExpansionHunterDenovo" ]; then
  echo "  Downloading ExpansionHunter Denovo..." | tee -a "$LOG_FILE"
  wget https://github.com/Illumina/ExpansionHunterDenovo/releases/download/v0.9.0/ExpansionHunterDenovo-v0.9.0-linux_x86_64.tar.gz 2>&1 | tee -a "$LOG_FILE"
  tar -xzf ExpansionHunterDenovo-v0.9.0-linux_x86_64.tar.gz
  mv ExpansionHunterDenovo-v0.9.0-linux_x86_64 ExpansionHunterDenovo
  rm ExpansionHunterDenovo-v0.9.0-linux_x86_64.tar.gz
  echo "  ✓ ExpansionHunter Denovo installed" | tee -a "$LOG_FILE"
else
  echo "  ✓ ExpansionHunter Denovo already exists" | tee -a "$LOG_FILE"
fi

### 3. Mobster (MEI検出) ####################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 3. Mobster セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -d "mobster" ]; then
  echo "  Cloning Mobster repository..." | tee -a "$LOG_FILE"
  git clone https://github.com/jyhehir/mobster.git 2>&1 | tee -a "$LOG_FILE"
  echo "  ✓ Mobster cloned" | tee -a "$LOG_FILE"
else
  echo "  ✓ Mobster already exists" | tee -a "$LOG_FILE"
fi

### 4. HaploGrep (mtDNA ハプログループ) #####################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 4. HaploGrep セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -f "haplogrep3.jar" ]; then
  echo "  Downloading HaploGrep3..." | tee -a "$LOG_FILE"
  wget https://github.com/genepi/haplogrep3/releases/download/v3.2.1/haplogrep3.jar 2>&1 | tee -a "$LOG_FILE"
  echo "  ✓ HaploGrep3 downloaded" | tee -a "$LOG_FILE"
else
  echo "  ✓ HaploGrep3 already exists" | tee -a "$LOG_FILE"
fi

### 5. TRGT (タンデムリピート) ##############################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 5. TRGT セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -f "trgt" ]; then
  echo "  Downloading TRGT..." | tee -a "$LOG_FILE"
  wget https://github.com/PacificBiosciences/trgt/releases/download/v0.4.0/trgt-0.4.0-x86_64-unknown-linux-gnu.tar.gz 2>&1 | tee -a "$LOG_FILE"
  tar -xzf trgt-0.4.0-x86_64-unknown-linux-gnu.tar.gz
  mv trgt-0.4.0-x86_64-unknown-linux-gnu/trgt .
  rm -rf trgt-0.4.0-x86_64-unknown-linux-gnu trgt-0.4.0-x86_64-unknown-linux-gnu.tar.gz
  chmod +x trgt
  echo "  ✓ TRGT installed" | tee -a "$LOG_FILE"
else
  echo "  ✓ TRGT already exists" | tee -a "$LOG_FILE"
fi

### 6. ClinCNV (CNV検出) ####################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 6. ClinCNV セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -d "ClinCNV" ]; then
  echo "  Cloning ClinCNV repository..." | tee -a "$LOG_FILE"
  git clone https://github.com/imgag/ClinCNV.git 2>&1 | tee -a "$LOG_FILE"
  echo "  ✓ ClinCNV cloned" | tee -a "$LOG_FILE"
else
  echo "  ✓ ClinCNV already exists" | tee -a "$LOG_FILE"
fi

### 7. CoNVaDING (CNV検出) ##################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 7. CoNVaDING セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -d "CoNVaDING" ]; then
  echo "  Cloning CoNVaDING repository..." | tee -a "$LOG_FILE"
  git clone https://github.com/molgenis/CoNVaDING.git 2>&1 | tee -a "$LOG_FILE"
  echo "  ✓ CoNVaDING cloned" | tee -a "$LOG_FILE"
else
  echo "  ✓ CoNVaDING already exists" | tee -a "$LOG_FILE"
fi

### 8. TARDIS (SV検出) ######################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> 8. TARDIS セットアップ" | tee -a "$LOG_FILE"

cd "$TOOLS_DIR"
if [ ! -d "tardis" ]; then
  echo "  Cloning TARDIS repository..." | tee -a "$LOG_FILE"
  git clone https://github.com/BilkentCompGen/tardis.git 2>&1 | tee -a "$LOG_FILE"
  echo "  ✓ TARDIS cloned" | tee -a "$LOG_FILE"
else
  echo "  ✓ TARDIS already exists" | tee -a "$LOG_FILE"
fi

### サマリー ################################################################
echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "セットアップ完了" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

echo "インストール済みツール:" | tee -a "$LOG_FILE"
echo "  1. Manta: $(which manta || echo ${TOOLS_DIR}/manta/bin/configManta.py)" | tee -a "$LOG_FILE"
echo "  2. ExpansionHunter Denovo: ${TOOLS_DIR}/ExpansionHunterDenovo/bin/ExpansionHunterDenovo" | tee -a "$LOG_FILE"
echo "  3. Mobster: ${TOOLS_DIR}/mobster/" | tee -a "$LOG_FILE"
echo "  4. HaploGrep3: ${TOOLS_DIR}/haplogrep3.jar" | tee -a "$LOG_FILE"
echo "  5. TRGT: ${TOOLS_DIR}/trgt" | tee -a "$LOG_FILE"
echo "  6. ClinCNV: ${TOOLS_DIR}/ClinCNV/" | tee -a "$LOG_FILE"
echo "  7. CoNVaDING: ${TOOLS_DIR}/CoNVaDING/" | tee -a "$LOG_FILE"
echo "  8. TARDIS: ${TOOLS_DIR}/tardis/" | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"
echo "実行スクリプトが作成されています:" | tee -a "$LOG_FILE"
echo "  ${NGS_ROOT}/scripts/run_*" | tee -a "$LOG_FILE"
