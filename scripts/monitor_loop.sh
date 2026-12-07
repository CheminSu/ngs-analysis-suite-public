#!/bin/bash

################################################################################
# DeepTrio 継続監視ループ
# 指定間隔で監視スクリプトを実行し、変更があれば通知
################################################################################

MONITOR_SCRIPT="/home/user/NGS/scripts/monitor_deeptrio.sh"
INTERVAL=30  # 30秒間隔
LOG_FILE="/home/user/NGS/results/deeptrio_monitor.log"

echo ""
echo "════════════════════════════════════════════════════════════════"
echo "  DeepTrio 継続監視開始"
echo "  監視間隔: ${INTERVAL}秒"
echo "  ログファイル: $LOG_FILE"
echo "  Ctrl+C で停止"
echo "════════════════════════════════════════════════════════════════"
echo ""

# 初回実行
$MONITOR_SCRIPT

# 継続監視
while true; do
    sleep $INTERVAL
    
    # 前回のファイル更新時刻を取得
    prev_check=$(stat -c %Y "$LOG_FILE" 2>/dev/null || echo 0)
    
    # 監視実行
    $MONITOR_SCRIPT
    
    # 新しい更新があったかチェック
    curr_check=$(stat -c %Y "$LOG_FILE" 2>/dev/null || echo 0)
    
    if [ $curr_check -gt $prev_check ]; then
        echo ""
        echo "🔔 新しい更新を検出しました！"
        tail -10 "$LOG_FILE" | grep -E "\[(✓|✅)\]" | tail -3
        echo ""
    fi
    
    # すべてのVCFが完了したかチェック
    vcf_count=0
    for ped in Pedigree1 Pedigree2 Pedigree3; do
        for sample in child parent1 parent2; do
            if [ -f "/home/user/NGS/results/$ped/deeptrio/${ped}_${sample}.vcf.gz" ]; then
                ((vcf_count++))
            fi
        done
    done
    
    if [ $vcf_count -eq 9 ]; then
        echo ""
        echo "🎉 すべてのVCF生成が完了しました！ (9/9)"
        echo ""
        break
    fi
done

echo "監視終了"
