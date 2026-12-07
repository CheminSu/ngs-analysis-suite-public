#!/bin/bash
#===============================================================================
# NGS Pipeline v4 - Reference Data Management
#===============================================================================
# 参照配列データのコピー、ダウンロード、検証を行うスクリプト
#
# 使用方法:
#   ./manage_references.sh copy <source_dir> <dest_dir>   # コピー
#   ./manage_references.sh download <dest_dir>            # ダウンロード
#   ./manage_references.sh package <source_dir> <output>  # パッケージ化
#   ./manage_references.sh verify <dir>                   # 検証
#   ./manage_references.sh list                           # 必要ファイル一覧
#
#===============================================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# カラー出力
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

log_info()  { echo -e "${BLUE}[INFO]${NC} $1"; }
log_ok()    { echo -e "${GREEN}[OK]${NC} $1"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC} $1"; }
log_error() { echo -e "${RED}[ERROR]${NC} $1"; }

#===============================================================================
# 必要な参照ファイル定義
#===============================================================================

# カテゴリ別ファイルリスト
declare -A REF_FILES

# 外部ドライブパス（環境変数で上書き可能）
EXTDRIVE_REF="${EXTDRIVE_REF:-/data/extradrive2/NGS/reference}"
EXTDRIVE_CTR="${EXTDRIVE_CTR:-/data/extradrive2/NGS/ctr/bam}"

# リファレンスゲノム（必須）
REF_FILES[genome]="
work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta.fai
work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.dict
"

# Known Sites（BQSR用）
REF_FILES[known_sites]="
work/reference/Homo_sapiens_assembly38.dbsnp138.vcf
work/reference/Homo_sapiens_assembly38.dbsnp138.vcf.idx
work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz
work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz.tbi
work/reference/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
work/reference/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi
"

# SpliceAI（VEP plugin用）
REF_FILES[spliceai]="
work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz
work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz.tbi
work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz
work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz.tbi
"

# Slivar（継承解析用）
REF_FILES[slivar]="
work/slivar/gnomad.hg38.genomes.v3.zip
work/slivar/slivar-functions.js
"

# VEP Cache（別ディレクトリ）
REF_FILES[vep_cache]="
.vep/homo_sapiens/
"

# dbNSFP（オプション、大容量 ~47GB）- 外部ドライブ
REF_FILES[dbnsfp]="
EXTDRIVE:reference/dbNSFP5.3.1a_grch38.gz
EXTDRIVE:reference/dbNSFP5.3.1a_grch38.gz.tbi
"

# HGMD（オプション、ライセンス必要）- 外部ドライブ
REF_FILES[hgmd]="
EXTDRIVE:reference/HGMD_Pro_2024.3_hg38.vcf.gz
EXTDRIVE:reference/HGMD_Pro_2024.3_hg38.vcf.gz.tbi
"

# ClinVar - 外部ドライブ
REF_FILES[clinvar]="
EXTDRIVE:reference/clinvar.vcf.gz
EXTDRIVE:reference/clinvar.vcf.gz.tbi
EXTDRIVE:reference/clinvar_chr.vcf.gz
EXTDRIVE:reference/clinvar_chr.vcf.gz.tbi
"

# CADD Scores - 外部ドライブ (~37GB)
REF_FILES[cadd]="
EXTDRIVE:reference/CADD/whole_genome_SNVs.tsv.gz
EXTDRIVE:reference/CADD/whole_genome_SNVs.tsv.gz.tbi
EXTDRIVE:reference/CADD/gnomad.genomes.r4.0.indel.tsv.gz
EXTDRIVE:reference/CADD/gnomad.genomes.r4.0.indel.tsv.gz.tbi
"

# dbSNP - 外部ドライブ (~24GB)
REF_FILES[dbsnp]="
EXTDRIVE:reference/dbSNP155_hg38.vcf.gz
EXTDRIVE:reference/dbSNP155_hg38.vcf.gz.tbi
"

# コントロールBAM（CNVkit用）- 外部ドライブ (~40GB for 9 samples)
REF_FILES[control_bam]="
EXTDRIVE:ctr/bam/PON_005.bqsr.bam
EXTDRIVE:ctr/bam/PON_005.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_006.bqsr.bam
EXTDRIVE:ctr/bam/PON_006.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_007.bqsr.bam
EXTDRIVE:ctr/bam/PON_007.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_008.bqsr.bam
EXTDRIVE:ctr/bam/PON_008.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_009.bqsr.bam
EXTDRIVE:ctr/bam/PON_009.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_010.bqsr.bam
EXTDRIVE:ctr/bam/PON_010.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_011.bqsr.bam
EXTDRIVE:ctr/bam/PON_011.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_012.bqsr.bam
EXTDRIVE:ctr/bam/PON_012.bqsr.bam.bai
EXTDRIVE:ctr/bam/PON_099.bqsr.bam
EXTDRIVE:ctr/bam/PON_099.bqsr.bam.bai
"

#===============================================================================
# ダウンロードURL定義
#===============================================================================

declare -A DOWNLOAD_URLS

# Broad Institute GATK Resource Bundle
BROAD_BASE="https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0"

DOWNLOAD_URLS[genome_fasta]="$BROAD_BASE/Homo_sapiens_assembly38.fasta"
DOWNLOAD_URLS[genome_fai]="$BROAD_BASE/Homo_sapiens_assembly38.fasta.fai"
DOWNLOAD_URLS[genome_dict]="$BROAD_BASE/Homo_sapiens_assembly38.dict"
DOWNLOAD_URLS[dbsnp]="$BROAD_BASE/Homo_sapiens_assembly38.dbsnp138.vcf"
DOWNLOAD_URLS[known_indels]="$BROAD_BASE/Homo_sapiens_assembly38.known_indels.vcf.gz"
DOWNLOAD_URLS[mills]="$BROAD_BASE/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"

# Slivar
DOWNLOAD_URLS[slivar_gnomad]="https://slivar.s3.amazonaws.com/gnomad.hg38.genomes.v3.zip"
DOWNLOAD_URLS[slivar_js]="https://raw.githubusercontent.com/brentp/slivar/master/js/slivar-functions.js"

#===============================================================================
# ファイル一覧表示
#===============================================================================

list_required_files() {
    echo "==============================================================================="
    echo " NGS Pipeline v4 - Required Reference Files"
    echo "==============================================================================="
    echo ""

    local total_size=0

    echo "=== REQUIRED FILES ==="
    echo ""

    echo "[1] Reference Genome (~15GB)"
    echo "    Location: \$NGS_BASE_DIR/work/reference/"
    for f in ${REF_FILES[genome]}; do
        echo "      - $(basename $f)"
    done
    echo ""

    echo "[2] Known Sites for BQSR (~2GB)"
    echo "    Location: \$NGS_BASE_DIR/work/reference/"
    for f in ${REF_FILES[known_sites]}; do
        echo "      - $(basename $f)"
    done
    echo ""

    echo "[3] SpliceAI Scores (~20GB)"
    echo "    Location: \$NGS_BASE_DIR/work/spliceai/"
    for f in ${REF_FILES[spliceai]}; do
        echo "      - $(basename $f)"
    done
    echo ""

    echo "[4] Slivar Data (~3GB)"
    echo "    Location: \$NGS_BASE_DIR/work/slivar/"
    for f in ${REF_FILES[slivar]}; do
        echo "      - $(basename $f)"
    done
    echo ""

    echo "[5] VEP Cache (~30GB)"
    echo "    Location: ~/.vep/"
    echo "      - homo_sapiens/113_GRCh38/"
    echo ""

    echo "=== OPTIONAL FILES ==="
    echo ""

    echo "[6] dbNSFP (~35GB)"
    echo "    Location: \$DBNSFP_DB path"
    for f in ${REF_FILES[dbnsfp]}; do
        echo "      - $(basename $f)"
    done
    echo ""

    echo "[7] HGMD (License Required)"
    echo "    Location: \$HGMD_VCF path"
    for f in ${REF_FILES[hgmd]}; do
        echo "      - $(basename $f)"
    done
    echo ""

    echo "==============================================================================="
    echo " Total estimated size: ~100GB (required) + ~35GB (dbNSFP optional)"
    echo "==============================================================================="
}

#===============================================================================
# 参照データコピー
#===============================================================================

copy_references() {
    local source_base="$1"
    local dest_base="$2"
    local categories="${3:-genome,known_sites,spliceai,slivar}"

    if [[ -z "$source_base" || -z "$dest_base" ]]; then
        echo "Usage: $0 copy <source_base_dir> <dest_base_dir> [categories]"
        echo ""
        echo "Categories (comma-separated):"
        echo "  genome       - Reference genome FASTA"
        echo "  known_sites  - dbSNP, known indels"
        echo "  spliceai     - SpliceAI scores"
        echo "  slivar       - Slivar gnomAD data"
        echo "  vep_cache    - VEP cache"
        echo "  dbnsfp       - dbNSFP database"
        echo "  hgmd         - HGMD database"
        echo "  all          - All files"
        echo ""
        echo "Example:"
        echo "  $0 copy /home/user/NGS /home/newuser/NGS genome,spliceai,slivar"
        exit 1
    fi

    echo "==============================================================================="
    echo " Copying Reference Data"
    echo "==============================================================================="
    echo "Source: $source_base"
    echo "Dest:   $dest_base"
    echo "Categories: $categories"
    echo ""

    # カテゴリ展開
    if [[ "$categories" == "all" ]]; then
        categories="genome,known_sites,spliceai,slivar,vep_cache,dbnsfp,hgmd"
    fi

    IFS=',' read -ra CATS <<< "$categories"

    local copied=0
    local failed=0
    local skipped=0

    for cat in "${CATS[@]}"; do
        cat=$(echo "$cat" | tr -d ' ')
        log_info "Processing category: $cat"

        if [[ -z "${REF_FILES[$cat]}" ]]; then
            log_warn "Unknown category: $cat"
            continue
        fi

        for rel_path in ${REF_FILES[$cat]}; do
            local src_file="$source_base/$rel_path"
            local dest_file="$dest_base/$rel_path"

            # ディレクトリの場合
            if [[ "$rel_path" == */ ]]; then
                src_file="$source_base/$rel_path"
                dest_file="$dest_base/$rel_path"

                if [[ -d "$src_file" ]]; then
                    log_info "Copying directory: $rel_path"
                    mkdir -p "$(dirname "$dest_file")"
                    rsync -av --progress "$src_file" "$(dirname "$dest_file")/"
                    copied=$((copied + 1))
                else
                    log_warn "Directory not found: $src_file"
                    skipped=$((skipped + 1))
                fi
                continue
            fi

            # ファイルの場合
            if [[ -f "$src_file" ]]; then
                if [[ -f "$dest_file" ]]; then
                    # 既存ファイルのサイズ比較
                    local src_size=$(stat -c%s "$src_file" 2>/dev/null || echo 0)
                    local dest_size=$(stat -c%s "$dest_file" 2>/dev/null || echo 0)

                    if [[ "$src_size" == "$dest_size" ]]; then
                        log_ok "Already exists: $(basename $rel_path)"
                        skipped=$((skipped + 1))
                        continue
                    fi
                fi

                log_info "Copying: $(basename $rel_path)"
                mkdir -p "$(dirname "$dest_file")"

                # 大きいファイルはrsyncで進捗表示
                local size=$(stat -c%s "$src_file" 2>/dev/null || echo 0)
                if [[ $size -gt 1073741824 ]]; then  # 1GB以上
                    rsync -av --progress "$src_file" "$dest_file"
                else
                    cp -v "$src_file" "$dest_file"
                fi
                copied=$((copied + 1))
            else
                log_warn "Not found: $src_file"
                failed=$((failed + 1))
            fi
        done
    done

    echo ""
    echo "==============================================================================="
    echo " Copy Summary"
    echo "==============================================================================="
    echo "Copied:  $copied files"
    echo "Skipped: $skipped files (already exist)"
    echo "Failed:  $failed files (not found)"
    echo "==============================================================================="
}

#===============================================================================
# 参照データダウンロード
#===============================================================================

download_references() {
    local dest_base="$1"
    local categories="${2:-genome,known_sites,slivar}"

    if [[ -z "$dest_base" ]]; then
        echo "Usage: $0 download <dest_base_dir> [categories]"
        echo ""
        echo "Categories:"
        echo "  genome       - Reference genome from Broad"
        echo "  known_sites  - dbSNP, known indels"
        echo "  slivar       - Slivar gnomAD data"
        echo "  vep_cache    - VEP cache (requires vep_install)"
        echo ""
        echo "Note: SpliceAI and dbNSFP require manual download due to size/license"
        exit 1
    fi

    echo "==============================================================================="
    echo " Downloading Reference Data"
    echo "==============================================================================="
    echo "Destination: $dest_base"
    echo ""

    mkdir -p "$dest_base/work/reference"
    mkdir -p "$dest_base/work/spliceai"
    mkdir -p "$dest_base/work/slivar"

    IFS=',' read -ra CATS <<< "$categories"

    for cat in "${CATS[@]}"; do
        cat=$(echo "$cat" | tr -d ' ')

        case "$cat" in
            genome)
                log_info "Downloading reference genome..."
                cd "$dest_base/work/reference"

                for key in genome_fasta genome_fai genome_dict; do
                    local url="${DOWNLOAD_URLS[$key]}"
                    local filename=$(basename "$url")

                    if [[ -f "$filename" ]]; then
                        log_ok "Already exists: $filename"
                    else
                        log_info "Downloading: $filename"
                        wget -c "$url" -O "$filename" || curl -L -C - -o "$filename" "$url"
                    fi
                done

                # ファイル名をパイプライン用に変更
                if [[ -f "Homo_sapiens_assembly38.fasta" && ! -f "resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta" ]]; then
                    ln -sf Homo_sapiens_assembly38.fasta resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
                    ln -sf Homo_sapiens_assembly38.fasta.fai resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta.fai
                    ln -sf Homo_sapiens_assembly38.dict resources_broad_hg38_v0_Homo_sapiens_assembly38.dict
                fi
                ;;

            known_sites)
                log_info "Downloading known sites..."
                cd "$dest_base/work/reference"

                for key in dbsnp known_indels mills; do
                    local url="${DOWNLOAD_URLS[$key]}"
                    local filename=$(basename "$url")

                    if [[ -f "$filename" ]]; then
                        log_ok "Already exists: $filename"
                    else
                        log_info "Downloading: $filename"
                        wget -c "$url" -O "$filename" || curl -L -C - -o "$filename" "$url"
                    fi
                done
                ;;

            slivar)
                log_info "Downloading Slivar data..."
                cd "$dest_base/work/slivar"

                for key in slivar_gnomad slivar_js; do
                    local url="${DOWNLOAD_URLS[$key]}"
                    local filename=$(basename "$url")

                    if [[ -f "$filename" ]]; then
                        log_ok "Already exists: $filename"
                    else
                        log_info "Downloading: $filename"
                        wget -c "$url" -O "$filename" || curl -L -C - -o "$filename" "$url"
                    fi
                done
                ;;

            vep_cache)
                log_info "Installing VEP cache..."

                if command -v vep_install &>/dev/null; then
                    vep_install -a cf -s homo_sapiens -y GRCh38 --CACHEDIR "$dest_base/.vep"
                elif command -v vep &>/dev/null; then
                    # vepコマンドから
                    log_info "Run: vep_install -a cf -s homo_sapiens -y GRCh38"
                else
                    log_warn "VEP not found. Install with: conda install -c bioconda ensembl-vep"
                    log_warn "Then run: vep_install -a cf -s homo_sapiens -y GRCh38"
                fi
                ;;

            *)
                log_warn "Unknown/unsupported category for download: $cat"
                ;;
        esac
    done

    echo ""
    log_ok "Download completed!"
    echo ""
    echo "Manual downloads required:"
    echo "  - SpliceAI: https://basespace.illumina.com/s/otSPW8hnhaZR"
    echo "  - dbNSFP:   https://sites.google.com/site/jpaboratorio/dbNSFP"
    echo "  - HGMD:     License required from HGMD"
}

#===============================================================================
# パッケージ化（tarball作成）
#===============================================================================

package_references() {
    local source_base="$1"
    local output_file="${2:-ngs_references.tar.gz}"
    local categories="${3:-genome,known_sites,spliceai,slivar}"

    if [[ -z "$source_base" ]]; then
        echo "Usage: $0 package <source_base_dir> [output.tar.gz] [categories]"
        exit 1
    fi

    echo "==============================================================================="
    echo " Packaging Reference Data"
    echo "==============================================================================="
    echo "Source: $source_base"
    echo "Output: $output_file"
    echo ""

    # ファイルリスト作成
    local file_list=$(mktemp)

    IFS=',' read -ra CATS <<< "$categories"

    for cat in "${CATS[@]}"; do
        cat=$(echo "$cat" | tr -d ' ')
        for rel_path in ${REF_FILES[$cat]}; do
            if [[ -e "$source_base/$rel_path" ]]; then
                echo "$rel_path" >> "$file_list"
            fi
        done
    done

    # サイズ見積もり
    local total_size=$(cd "$source_base" && cat "$file_list" | xargs -I{} du -sb {} 2>/dev/null | awk '{sum+=$1} END {print sum}')
    log_info "Estimated uncompressed size: $(numfmt --to=iec-i --suffix=B $total_size 2>/dev/null || echo "$total_size bytes")"

    # tarball作成
    log_info "Creating archive..."
    cd "$source_base"
    tar -czvf "$output_file" -T "$file_list"

    rm "$file_list"

    local archive_size=$(stat -c%s "$output_file" 2>/dev/null || echo "unknown")
    log_ok "Archive created: $output_file"
    log_info "Archive size: $(numfmt --to=iec-i --suffix=B $archive_size 2>/dev/null || echo "$archive_size bytes")"
}

#===============================================================================
# 検証
#===============================================================================

verify_references() {
    local base_dir="${1:-$NGS_BASE_DIR}"

    if [[ -z "$base_dir" ]]; then
        base_dir="$HOME/NGS"
    fi

    echo "==============================================================================="
    echo " Verifying Reference Data"
    echo "==============================================================================="
    echo "Base directory: $base_dir"
    echo ""

    local found=0
    local missing=0
    local categories=("genome" "known_sites" "spliceai" "slivar")

    for cat in "${categories[@]}"; do
        echo "=== $cat ==="

        for rel_path in ${REF_FILES[$cat]}; do
            local full_path="$base_dir/$rel_path"

            if [[ -e "$full_path" ]]; then
                local size=$(du -h "$full_path" 2>/dev/null | cut -f1)
                log_ok "$(basename $rel_path) ($size)"
                found=$((found + 1))
            else
                log_error "$(basename $rel_path) - NOT FOUND"
                missing=$((missing + 1))
            fi
        done
        echo ""
    done

    # VEP Cache確認
    echo "=== VEP Cache ==="
    local vep_dir="${VEP_CACHE:-$HOME/.vep}"
    if [[ -d "$vep_dir/homo_sapiens" ]]; then
        local vep_size=$(du -sh "$vep_dir/homo_sapiens" 2>/dev/null | cut -f1)
        log_ok "VEP cache found ($vep_size)"
        found=$((found + 1))
    else
        log_error "VEP cache not found at $vep_dir"
        missing=$((missing + 1))
    fi
    echo ""

    # オプショナルファイル
    echo "=== Optional Files ==="

    # dbNSFP
    local dbnsfp="${DBNSFP_DB:-$base_dir/reference/dbNSFP5.3.1a_grch38.gz}"
    if [[ -f "$dbnsfp" ]]; then
        local size=$(du -h "$dbnsfp" 2>/dev/null | cut -f1)
        log_ok "dbNSFP ($size)"
    else
        log_warn "dbNSFP not found (optional)"
    fi

    # HGMD
    local hgmd="${HGMD_VCF:-}"
    if [[ -n "$hgmd" && -f "$hgmd" ]]; then
        log_ok "HGMD found"
    else
        log_warn "HGMD not configured (optional, requires license)"
    fi
    echo ""

    echo "==============================================================================="
    echo " Summary: $found found, $missing missing"
    echo "==============================================================================="

    if [[ $missing -gt 0 ]]; then
        return 1
    fi
    return 0
}

#===============================================================================
# rsyncコマンド生成
#===============================================================================

generate_rsync_command() {
    local source_base="$1"
    local dest_user="$2"
    local dest_host="$3"
    local dest_base="$4"

    if [[ -z "$source_base" || -z "$dest_host" ]]; then
        echo "Usage: $0 rsync-cmd <source_base> <dest_user> <dest_host> <dest_base>"
        echo ""
        echo "Generates rsync commands to copy reference data to remote server"
        exit 1
    fi

    echo "==============================================================================="
    echo " rsync Commands for Reference Data Transfer"
    echo "==============================================================================="
    echo ""
    echo "# Copy these commands to transfer reference data"
    echo ""
    echo "# 1. Reference genome and known sites (~20GB)"
    echo "rsync -avz --progress \\"
    echo "    $source_base/work/reference/ \\"
    echo "    ${dest_user}@${dest_host}:${dest_base}/work/reference/"
    echo ""
    echo "# 2. SpliceAI scores (~20GB)"
    echo "rsync -avz --progress \\"
    echo "    $source_base/work/spliceai/ \\"
    echo "    ${dest_user}@${dest_host}:${dest_base}/work/spliceai/"
    echo ""
    echo "# 3. Slivar data (~3GB)"
    echo "rsync -avz --progress \\"
    echo "    $source_base/work/slivar/ \\"
    echo "    ${dest_user}@${dest_host}:${dest_base}/work/slivar/"
    echo ""
    echo "# 4. VEP cache (~30GB)"
    echo "rsync -avz --progress \\"
    echo "    ~/.vep/ \\"
    echo "    ${dest_user}@${dest_host}:~/.vep/"
    echo ""
    echo "# 5. (Optional) dbNSFP (~35GB)"
    echo "# rsync -avz --progress \\"
    echo "#     /path/to/dbNSFP5.3.1a_grch38.gz* \\"
    echo "#     ${dest_user}@${dest_host}:${dest_base}/reference/"
    echo ""
    echo "==============================================================================="
}

#===============================================================================
# メイン
#===============================================================================

case "${1:-}" in
    list)
        list_required_files
        ;;
    copy)
        copy_references "$2" "$3" "$4"
        ;;
    download)
        download_references "$2" "$3"
        ;;
    package)
        package_references "$2" "$3" "$4"
        ;;
    verify)
        verify_references "$2"
        ;;
    rsync-cmd)
        generate_rsync_command "$2" "$3" "$4" "$5"
        ;;
    *)
        echo "==============================================================================="
        echo " NGS Pipeline v4 - Reference Data Management"
        echo "==============================================================================="
        echo ""
        echo "Usage: $0 <command> [options]"
        echo ""
        echo "Commands:"
        echo "  list                              List required reference files"
        echo "  copy <src> <dest> [categories]    Copy references from source to dest"
        echo "  download <dest> [categories]      Download references from internet"
        echo "  package <src> <output.tar.gz>     Create archive of references"
        echo "  verify [dir]                      Verify reference files exist"
        echo "  rsync-cmd <src> <user> <host> <dest>  Generate rsync commands"
        echo ""
        echo "Categories:"
        echo "  genome, known_sites, spliceai, slivar, vep_cache, dbnsfp, hgmd, all"
        echo ""
        echo "Examples:"
        echo "  $0 list"
        echo "  $0 verify ~/NGS"
        echo "  $0 copy ~/NGS /mnt/data/NGS genome,spliceai,slivar"
        echo "  $0 download ~/NGS genome,slivar"
        echo "  $0 rsync-cmd ~/NGS user remote-server ~/NGS"
        echo ""
        ;;
esac
