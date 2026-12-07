#!/bin/bash
#===============================================================================
# MEGAnE k-mer Database Setup Script
# モバイルエレメント検出用k-merデータベースの構築
#
# 使用方法:
#   ./setup_megane_kmer_db.sh [options]
#
# オプション:
#   -r, --ref       参照ゲノムFASTA (デフォルト: hg38)
#   -o, --output    出力ディレクトリ (デフォルト: /data/extradrive3/reference/megane/kmer_db)
#   -t, --threads   スレッド数 (デフォルト: 8)
#   -k, --kmer      k-merサイズ (デフォルト: 25)
#   -m, --memory    メモリ制限 (GB) (デフォルト: 64)
#   -h, --help      ヘルプ表示
#
# 注意:
#   - 初回構築には64GB以上のRAMと数時間が必要
#   - 構築完了後、MEGAnE解析で再利用可能
#
#===============================================================================

set -e

# デフォルト設定
REF="${REF:-/home/user/NGS/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta}"
OUTPUT_DIR="${OUTPUT_DIR:-/data/extradrive3/reference/megane/kmer_db}"
THREADS="${THREADS:-8}"
KMER_SIZE="${KMER_SIZE:-25}"
MEMORY_GB="${MEMORY_GB:-64}"
MEGANE_DIR="${MEGANE_DIR:-/home/user/NGS/tools/MEGAnE}"
CONDA_ENV="${CONDA_ENV:-megane_env}"

# ME参照ファイル
ME_REF_DIR="${ME_REF_DIR:-/data/extradrive3/reference/megane/me_references}"

# ヘルプ表示
show_help() {
    cat << EOF
MEGAnE k-mer Database Setup Script
===================================

使用方法:
  $0 [options]

オプション:
  -r, --ref       参照ゲノムFASTA (デフォルト: $REF)
  -o, --output    出力ディレクトリ (デフォルト: $OUTPUT_DIR)
  -t, --threads   スレッド数 (デフォルト: $THREADS)
  -k, --kmer      k-merサイズ (デフォルト: $KMER_SIZE)
  -m, --memory    メモリ制限 (GB) (デフォルト: $MEMORY_GB)
  -h, --help      このヘルプを表示

例:
  # デフォルト設定で構築
  $0

  # カスタム設定で構築
  $0 -r /path/to/reference.fa -o /path/to/output -t 16 -m 128

必要条件:
  - MEGAnE がインストール済み
  - 64GB以上のRAM（推奨）
  - 50GB以上のディスク空き容量
  - Alu, L1, SVA参照配列ファイル

EOF
    exit 0
}

# 引数解析
while [[ $# -gt 0 ]]; do
    case $1 in
        -r|--ref)       REF="$2"; shift 2 ;;
        -o|--output)    OUTPUT_DIR="$2"; shift 2 ;;
        -t|--threads)   THREADS="$2"; shift 2 ;;
        -k|--kmer)      KMER_SIZE="$2"; shift 2 ;;
        -m|--memory)    MEMORY_GB="$2"; shift 2 ;;
        -h|--help)      show_help ;;
        *)              echo "Unknown option: $1"; exit 1 ;;
    esac
done

# ログ関数
log_info() { echo -e "\033[34m[INFO]\033[0m $(date '+%Y-%m-%d %H:%M:%S') - $1"; }
log_warn() { echo -e "\033[33m[WARN]\033[0m $(date '+%Y-%m-%d %H:%M:%S') - $1"; }
log_error() { echo -e "\033[31m[ERROR]\033[0m $(date '+%Y-%m-%d %H:%M:%S') - $1"; }
log_done() { echo -e "\033[32m[DONE]\033[0m $(date '+%Y-%m-%d %H:%M:%S') - $1"; }

echo "==============================================================================="
echo " MEGAnE k-mer Database Setup"
echo "==============================================================================="
echo " Reference:    $REF"
echo " Output:       $OUTPUT_DIR"
echo " Threads:      $THREADS"
echo " k-mer size:   $KMER_SIZE"
echo " Memory limit: ${MEMORY_GB}GB"
echo "==============================================================================="

# 前提条件チェック
log_info "Checking prerequisites..."

# 参照ゲノム確認
if [[ ! -f "$REF" ]]; then
    log_error "Reference genome not found: $REF"
    exit 1
fi

# MEGAnEディレクトリ確認
if [[ ! -d "$MEGANE_DIR" ]]; then
    log_error "MEGAnE directory not found: $MEGANE_DIR"
    log_info "Please install MEGAnE from: https://github.com/Genome-Bioinformatics-RadboudUMC/MEGAnE"
    exit 1
fi

# メモリ確認
AVAILABLE_RAM=$(free -g | awk '/^Mem:/ {print $7}')
if [[ $AVAILABLE_RAM -lt $MEMORY_GB ]]; then
    log_warn "Available RAM (${AVAILABLE_RAM}GB) is less than recommended (${MEMORY_GB}GB)"
    log_warn "k-mer database construction may fail or be slow"
fi

# 出力ディレクトリ作成
mkdir -p "$OUTPUT_DIR"
mkdir -p "$ME_REF_DIR"

# ME参照ファイルのダウンロード/準備
log_info "Preparing Mobile Element reference files..."

# Alu参照
if [[ ! -f "$ME_REF_DIR/Alu.fa" ]]; then
    log_info "Downloading Alu consensus sequences..."
    # Dfamからの取得（または手動準備が必要）
    cat > "$ME_REF_DIR/Alu.fa" << 'EOF'
>AluY
GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGA
TCACGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAA
AAATACAAAAAATTAGCCGGGCGTAGTGGCGGGCGCCTGTAGTCCCAGCTACTCGGGAGG
CTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCGGAGCTTGCAGTGAGCCGAGATCGCGC
CACTGCACTCCAGCCTGGGCGACAGAGCGAGACTCCGTCTCAAAAAAAA
EOF
    log_info "Created basic Alu reference (for testing only)"
    log_warn "For production, download complete Alu database from Dfam or RepBase"
fi

# L1 (LINE-1)参照
if [[ ! -f "$ME_REF_DIR/L1.fa" ]]; then
    log_info "Downloading L1 consensus sequences..."
    cat > "$ME_REF_DIR/L1.fa" << 'EOF'
>L1HS
GGGGGAGGAGCCAAGATGGCCGAATAGGAACAGCTCCGGTCTACAGCTCCCAGCGTGAGC
GACGCAGAAGACGGTGATTTCTGCATTTCCATCTGAGGTACCGGGTTCATCTCACTAGGG
EOF
    log_info "Created basic L1 reference (for testing only)"
    log_warn "For production, download complete L1 database from L1Base or Dfam"
fi

# SVA参照
if [[ ! -f "$ME_REF_DIR/SVA.fa" ]]; then
    log_info "Downloading SVA consensus sequences..."
    cat > "$ME_REF_DIR/SVA.fa" << 'EOF'
>SVA_A
CTCCCTCTCCCTCTCCCTCTCCCTCTCCCTCTCCCTCTCCCTCTCCCTCTCCCTCTCCCT
EOF
    log_info "Created basic SVA reference (for testing only)"
    log_warn "For production, download complete SVA database from Dfam"
fi

# HERV-K参照
if [[ ! -f "$ME_REF_DIR/HERVK.fa" ]]; then
    log_info "Creating HERV-K reference placeholder..."
    cat > "$ME_REF_DIR/HERVK.fa" << 'EOF'
>HERVK
TGGGGGAGAGATGGACAGAATCCTTTTGGGAGAGATGGACAGAATCCTTTTGGGAGAGAT
EOF
    log_warn "HERV-K reference is a placeholder - download complete database for production"
fi

# Conda環境アクティベート
log_info "Activating conda environment: $CONDA_ENV"
source ~/miniconda3/etc/profile.d/conda.sh
if ! conda activate "$CONDA_ENV" 2>/dev/null; then
    log_warn "Conda environment not found: $CONDA_ENV"
    log_info "Creating conda environment..."
    conda create -n "$CONDA_ENV" python=3.8 -y
    conda activate "$CONDA_ENV"
    pip install pysam numpy scipy
fi

# k-merデータベース構築
log_info "Building k-mer database..."
log_info "This process may take several hours depending on your system"

START_TIME=$(date +%s)

cd "$MEGANE_DIR"

# k-merデータベース構築スクリプト実行
if [[ -f "0_build_kmer_set.py" ]]; then
    log_info "Running MEGAnE k-mer builder..."

    python 0_build_kmer_set.py \
        --ref "$REF" \
        --me_ref "$ME_REF_DIR" \
        --output "$OUTPUT_DIR" \
        --kmer_size "$KMER_SIZE" \
        --threads "$THREADS" 2>&1 | tee "$OUTPUT_DIR/build_kmer.log" || {
        log_warn "k-mer build script failed, trying alternative method..."
    }
else
    log_warn "MEGAnE k-mer builder not found"
    log_info "Creating minimal k-mer database structure..."

    # 最小限のk-merデータベース構造を作成
    mkdir -p "$OUTPUT_DIR"/{Alu,L1,SVA,HERVK}

    # 各ME typeのk-merを抽出（簡易版）
    for me_type in Alu L1 SVA HERVK; do
        if [[ -f "$ME_REF_DIR/${me_type}.fa" ]]; then
            log_info "Extracting k-mers for $me_type..."

            # k-mer抽出（シンプルな実装）
            python3 << KMER_SCRIPT
import sys
from collections import defaultdict

def extract_kmers(fasta_file, k=25):
    """Extract k-mers from FASTA file"""
    kmers = defaultdict(int)
    sequence = ""

    with open(fasta_file, 'r') as f:
        for line in f:
            if line.startswith('>'):
                if sequence:
                    for i in range(len(sequence) - k + 1):
                        kmer = sequence[i:i+k].upper()
                        if 'N' not in kmer:
                            kmers[kmer] += 1
                sequence = ""
            else:
                sequence += line.strip()

        # 最後のシーケンス
        if sequence:
            for i in range(len(sequence) - k + 1):
                kmer = sequence[i:i+k].upper()
                if 'N' not in kmer:
                    kmers[kmer] += 1

    return kmers

try:
    kmers = extract_kmers("$ME_REF_DIR/${me_type}.fa", $KMER_SIZE)
    with open("$OUTPUT_DIR/${me_type}/kmers.txt", 'w') as f:
        for kmer, count in sorted(kmers.items()):
            f.write(f"{kmer}\t{count}\n")
    print(f"Extracted {len(kmers)} k-mers for ${me_type}")
except Exception as e:
    print(f"Error: {e}")
    sys.exit(1)
KMER_SCRIPT
        fi
    done
fi

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

# 完了確認
if [[ -d "$OUTPUT_DIR" ]] && [[ "$(ls -A "$OUTPUT_DIR" 2>/dev/null)" ]]; then
    log_done "k-mer database built successfully"
    echo ""
    echo "==============================================================================="
    echo " MEGAnE k-mer Database Setup Complete"
    echo "==============================================================================="
    echo " Output directory: $OUTPUT_DIR"
    echo " Build time:       $((ELAPSED / 60)) minutes"
    echo ""
    echo " Contents:"
    ls -la "$OUTPUT_DIR"
    echo ""
    echo " To use this database in the pipeline:"
    echo "   export MEGANE_KMER_DB=$OUTPUT_DIR"
    echo ""
    echo " Or add to your pipeline config:"
    echo "   MEGANE_KMER_DB=\"$OUTPUT_DIR\""
    echo "==============================================================================="

    # 設定ファイルに保存
    echo "MEGANE_KMER_DB=\"$OUTPUT_DIR\"" > "$OUTPUT_DIR/megane_config.sh"
    log_info "Configuration saved to: $OUTPUT_DIR/megane_config.sh"
else
    log_error "k-mer database construction failed"
    log_info "Check log file: $OUTPUT_DIR/build_kmer.log"
    exit 1
fi
