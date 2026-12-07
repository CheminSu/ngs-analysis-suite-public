#!/bin/bash
###############################################################################
# パイプライン状態確認スクリプト
# iPhoneからSSHで実行してパイプラインの状態を確認
###############################################################################

echo "=========================================="
echo "パイプライン監視 - $(date '+%Y-%m-%d %H:%M:%S')"
echo "=========================================="
echo ""

# システム情報
echo "=== システム情報 ==="
echo "稼働時間: $(uptime -p)"
echo "メモリ: $(free -h | grep Mem | awk '{print $3 "/" $2 " (使用率: " $3/$2*100 "%)"}')"
echo ""

# 実行中のパイプラインプロセス
echo "=== 実行中のパイプライン ==="
ps aux | grep -E "run.*pipeline|run_complete_trio" | grep -v grep | while read line; do
    PID=$(echo $line | awk '{print $2}')
    TIME=$(ps -p $PID -o etime= 2>/dev/null | tr -d ' ')
    CMD=$(echo $line | awk '{for(i=11;i<=NF;i++) printf "%s ", $i; print ""}')
    echo "PID: $PID | 実行時間: $TIME"
    echo "  コマンド: $CMD"
done
echo ""

# 実行中の解析ツール
echo "=== 実行中の解析ツール ==="
ps aux | grep -E "deepvariant|gatk|bwa|vep|manta" | grep -v grep | awk '{printf "%-8s %-15s %s\n", $2, $11, substr($0, index($0,$11))}' | head -10
echo ""

# 最新のログファイル
echo "=== 最新のログファイル（過去1時間） ==="
find /home/user/NGS/results -name "*.log" -type f -mmin -60 -exec ls -lht {} \; 2>/dev/null | head -5 | awk '{print $9, "(" $5 ")"}'
echo ""

# 各Pedigreeの状態
echo "=== Pedigree別の状態 ==="
for PED in Pedigree1 Pedigree2 Pedigree3; do
    echo "--- $PED ---"
    
    # BAMファイルの存在確認
    BAM_COUNT=$(find /home/user/NGS/results/$PED -name "*.bam" -type f 2>/dev/null | wc -l)
    echo "  BAMファイル数: $BAM_COUNT"
    
    # VCFファイルの存在確認
    VCF_COUNT=$(find /home/user/NGS/results/$PED -name "*.vcf.gz" -type f 2>/dev/null | wc -l)
    echo "  VCFファイル数: $VCF_COUNT"
    
    # 最新のログ更新時刻
    LATEST_LOG=$(find /home/user/NGS/results/$PED/logs -name "*.log" -type f -exec stat -c '%Y %n' {} \; 2>/dev/null | sort -rn | head -1)
    if [ -n "$LATEST_LOG" ]; then
        LOG_TIME=$(echo $LATEST_LOG | awk '{print $1}')
        LOG_FILE=$(echo $LATEST_LOG | awk '{print $2}')
        LOG_DATE=$(date -d "@$LOG_TIME" '+%Y-%m-%d %H:%M:%S' 2>/dev/null || date -r "$LOG_TIME" '+%Y-%m-%d %H:%M:%S' 2>/dev/null)
        echo "  最新ログ: $(basename $LOG_FILE) ($LOG_DATE)"
    fi
    echo ""
done

# エラーログの確認
echo "=== エラーログ（過去1時間） ==="
ERROR_FILES=$(find /home/user/NGS/results -name "*.log" -type f -mmin -60 -exec grep -l -i "error\|failed\|exception" {} \; 2>/dev/null | head -5)
if [ -n "$ERROR_FILES" ]; then
    echo "$ERROR_FILES" | while read file; do
        echo "⚠️  $(basename $file)"
    done
else
    echo "✅ エラーなし"
fi
echo ""

echo "=========================================="
echo "監視完了"
echo "=========================================="




















