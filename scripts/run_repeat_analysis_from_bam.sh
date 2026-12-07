#!/bin/bash
###############################################################################
# run_repeat_analysis_from_bam.sh
# BAMファイルからリピート・モバイルエレメント（ME）関連バリアントを解析
#
# 戦略:
#   1. BAMから高カバレッジ・低マッピング品質領域を抽出（リピート候補）
#   2. リファレンスゲノムのリピートアノテーションを取得
#   3. 検出されたSVとリピート領域のオーバーラップを評価
#
# 使い方:
#   bash run_repeat_analysis_from_bam.sh <サンプル名> <BAMファイル>
#
###############################################################################

set -e

SAMPLE=${1:-""}
BAM_FILE=${2:-""}

if [ -z "$SAMPLE" ] || [ -z "$BAM_FILE" ]; then
    echo "使い方: $0 <サンプル名> <BAMファイル>"
    exit 1
fi

if [ ! -f "$BAM_FILE" ]; then
    echo "エラー: BAMファイルが見つかりません: $BAM_FILE"
    exit 1
fi

# 設定
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NGS_ROOT="$(dirname "$SCRIPT_DIR")"
OUTDIR="${NGS_ROOT}/results/${SAMPLE}/repeat_me"
mkdir -p "${OUTDIR}"

LOG_FILE="${OUTDIR}/${SAMPLE}_repeat_analysis.log"
REF_FASTA="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

echo "========================================================================" | tee "$LOG_FILE"
echo "リピート・モバイルエレメント解析: ${SAMPLE}" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "BAMファイル: ${BAM_FILE}" | tee -a "$LOG_FILE"
echo "出力ディレクトリ: ${OUTDIR}" | tee -a "$LOG_FILE"
echo "開始時刻: $(date)" | tee -a "$LOG_FILE"
echo "" | tee -a "$LOG_FILE"

###############################################################################
# Step 1: ソフトクリップリードの抽出（ME挿入の証拠）
###############################################################################
echo ">>> Step 1: ソフトクリップリードの抽出" | tee -a "$LOG_FILE"

SOFTCLIP_BED="${OUTDIR}/${SAMPLE}_softclipped.bed"

# ソフトクリップリードを抽出（CIGAR文字列にSを含む）
samtools view -F 256 -F 2048 "$BAM_FILE" | \
    awk '$6 ~ /S/ {
        # CIGARからソフトクリップ長を抽出
        soft_len = 0
        if ($6 ~ /^[0-9]+S/) {
            match($6, /^([0-9]+)S/, arr)
            soft_len = arr[1]
        }
        if ($6 ~ /[0-9]+S$/) {
            match($6, /([0-9]+)S$/, arr)
            if (arr[1] > soft_len) soft_len = arr[1]
        }
        # 10bp以上のソフトクリップのみ
        if (soft_len >= 10) {
            print $3 "\t" $4 "\t" ($4 + 1) "\t" soft_len "\t" $1
        }
    }' | sort -k1,1 -k2,2n | uniq > "$SOFTCLIP_BED"

SOFTCLIP_COUNT=$(wc -l < "$SOFTCLIP_BED")
echo "  検出されたソフトクリップ位置: ${SOFTCLIP_COUNT}" | tee -a "$LOG_FILE"

###############################################################################
# Step 2: 異常なペアリード（discordant pairs）の抽出
###############################################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> Step 2: 異常なペアリード抽出" | tee -a "$LOG_FILE"

DISCORDANT_BED="${OUTDIR}/${SAMPLE}_discordant.bed"

# 異なる染色体にマッピングされたペア、または異常な挿入サイズ
samtools view -F 256 -F 2048 -f 1 "$BAM_FILE" | \
    awk '($7 != "=" && $7 != "*") || ($9 > 1000 || $9 < -1000) {
        print $3 "\t" $4 "\t" ($4 + 1) "\t" $9 "\t" $7
    }' | sort -k1,1 -k2,2n | uniq > "$DISCORDANT_BED"

DISCORDANT_COUNT=$(wc -l < "$DISCORDANT_BED")
echo "  検出された異常ペア位置: ${DISCORDANT_COUNT}" | tee -a "$LOG_FILE"

###############################################################################
# Step 3: リピート領域候補のクラスタリング
###############################################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> Step 3: リピート候補領域のクラスタリング" | tee -a "$LOG_FILE"

CLUSTER_BED="${OUTDIR}/${SAMPLE}_repeat_clusters.bed"

# ソフトクリップと異常ペアを統合してクラスタリング（500bp以内を統合）
cat "$SOFTCLIP_BED" "$DISCORDANT_BED" | \
    cut -f1-3 | \
    sort -k1,1 -k2,2n | \
    bedtools merge -d 500 -c 1 -o count > "$CLUSTER_BED"

CLUSTER_COUNT=$(wc -l < "$CLUSTER_BED")
echo "  クラスタ数: ${CLUSTER_COUNT}" | tee -a "$LOG_FILE"

###############################################################################
# Step 4: 既知のリピートアノテーションとの比較
###############################################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> Step 4: 既知リピート領域との比較" | tee -a "$LOG_FILE"

# UCSC RepeatMaskerトラックのダウンロード（キャッシュがあれば使用）
REPEAT_ANNOTATION="${NGS_ROOT}/work/reference/hg38_repeatmasker.bed"

if [ ! -f "$REPEAT_ANNOTATION" ]; then
    echo "  RepeatMaskerアノテーションをダウンロード中..." | tee -a "$LOG_FILE"

    # UCSCからRepeatMaskerデータをダウンロード
    # 注: 実際の環境では事前にダウンロードしておくことを推奨
    echo "  警告: RepeatMaskerアノテーションが見つかりません" | tee -a "$LOG_FILE"
    echo "  以下のコマンドで事前にダウンロードしてください:" | tee -a "$LOG_FILE"
    echo "  mysql --user=genome --host=genome-mysql.cse.ucsc.edu -A -e \\" | tee -a "$LOG_FILE"
    echo "    'SELECT genoName, genoStart, genoEnd, repName, repClass, repFamily FROM rmsk' \\" | tee -a "$LOG_FILE"
    echo "    hg38 > ${REPEAT_ANNOTATION}" | tee -a "$LOG_FILE"

    # 代替: 簡易的なリピート候補レポートのみ作成
    REPEAT_OVERLAP="${OUTDIR}/${SAMPLE}_repeat_summary_basic.tsv"

    cat > "$REPEAT_OVERLAP" <<EOF
# リピート・モバイルエレメント解析サマリー（簡易版）
# サンプル: ${SAMPLE}
# 解析日時: $(date)

[検出されたシグナル]
ソフトクリップ位置数: ${SOFTCLIP_COUNT}
異常ペア数: ${DISCORDANT_COUNT}
クラスタ領域数: ${CLUSTER_COUNT}

[注意]
完全な解析には RepeatMasker アノテーションが必要です。
上記のコマンドでダウンロードしてから再実行してください。

[クラスタ領域（上位20件）]
EOF

    head -20 "$CLUSTER_BED" >> "$REPEAT_OVERLAP"

else
    echo "  RepeatMaskerアノテーション検出: ${REPEAT_ANNOTATION}" | tee -a "$LOG_FILE"

    # クラスタとRepeatMaskerのオーバーラップを計算
    REPEAT_OVERLAP="${OUTDIR}/${SAMPLE}_repeat_overlap.tsv"

    bedtools intersect -a "$CLUSTER_BED" -b "$REPEAT_ANNOTATION" -wa -wb | \
        awk -v OFS='\t' '{
            print $1, $2, $3, $4, $8, $9, $10
        }' > "$REPEAT_OVERLAP"

    OVERLAP_COUNT=$(wc -l < "$REPEAT_OVERLAP")
    echo "  既知リピート領域とのオーバーラップ: ${OVERLAP_COUNT}" | tee -a "$LOG_FILE"

    # リピートクラス別の統計
    echo "" | tee -a "$LOG_FILE"
    echo "  リピートクラス別統計:" | tee -a "$LOG_FILE"
    awk '{print $6}' "$REPEAT_OVERLAP" | sort | uniq -c | sort -rn | head -10 | \
        awk '{print "    "$2": "$1}' | tee -a "$LOG_FILE"
fi

###############################################################################
# Step 5: サマリーレポート作成
###############################################################################
echo "" | tee -a "$LOG_FILE"
echo ">>> Step 5: サマリーレポート作成" | tee -a "$LOG_FILE"

SUMMARY_FILE="${OUTDIR}/${SAMPLE}_repeat_me_summary.txt"

cat > "$SUMMARY_FILE" <<EOF
================================================================================
リピート・モバイルエレメント（ME）解析サマリー: ${SAMPLE}
================================================================================
解析日時: $(date)
BAMファイル: ${BAM_FILE}

[検出シグナル]
  ソフトクリップ位置:     ${SOFTCLIP_COUNT}
  異常ペア位置:           ${DISCORDANT_COUNT}
  クラスタ領域:           ${CLUSTER_COUNT}

[解析手法]
1. ソフトクリップリード抽出
   - ME挿入の典型的なシグナル
   - 10bp以上のソフトクリップを検出

2. 異常ペアリード抽出
   - 異なる染色体へのマッピング
   - 異常な挿入サイズ (>1kb)

3. クラスタリング
   - 500bp以内のシグナルを統合
   - リピート挿入候補領域を特定

[主要なモバイルエレメント]
  - Alu: SINE family, ~300bp, 最も頻度が高い
  - LINE-1 (L1): ~6kb, 自律的転移能力あり
  - SVA: SINE-VNTR-Alu, ~2kb, 進化的に新しい
  - HERV: ヒト内在性レトロウイルス

[出力ファイル]
  ソフトクリップ位置:     ${SOFTCLIP_BED}
  異常ペア位置:           ${DISCORDANT_BED}
  クラスタ領域:           ${CLUSTER_BED}

[推奨される次のステップ]
  1. RepeatMaskerアノテーションとの比較
  2. 特定ME挿入検出ツール (MELT, xTea等) の使用
  3. ロングリードシーケンスによる検証
  4. 既知ME多型データベースとの照合

[参考文献]
  - Gardner EJ, et al. (2017) Nature. Mobile element insertions
  - Burns KH (2017) Nat Rev Genet. Transposable elements in cancer
  - Stewart C, et al. (2011) PLoS Genet. Comprehensive map of ME insertions

================================================================================
EOF

cat "$SUMMARY_FILE" | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
echo "✅ リピート・ME解析完了" | tee -a "$LOG_FILE"
echo "終了時刻: $(date)" | tee -a "$LOG_FILE"
echo "========================================================================" | tee -a "$LOG_FILE"
