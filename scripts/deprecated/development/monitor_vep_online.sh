#!/bin/bash
###############################################################################
# VEP オンラインアノテーション監視スクリプト
#
# 使い方:
#   bash monitor_vep_online.sh <ログファイル> [更新間隔(秒)]
#
# 例:
#   bash monitor_vep_online.sh online_annotation.log 5
#
###############################################################################

LOG_FILE="${1:-}"
UPDATE_INTERVAL="${2:-5}"

if [ -z "$LOG_FILE" ] || [ ! -f "$LOG_FILE" ]; then
    echo "エラー: ログファイルが指定されていないか、存在しません"
    echo "使い方: $0 <ログファイル> [更新間隔(秒)]"
    exit 1
fi

echo "================================================================"
echo "🔍 VEP オンラインアノテーション監視"
echo "================================================================"
echo "ログファイル: $LOG_FILE"
echo "更新間隔: ${UPDATE_INTERVAL}秒"
echo ""

while true; do
    clear
    echo "================================================================"
    echo "📊 VEP オンラインアノテーション監視 - $(date '+%Y-%m-%d %H:%M:%S')"
    echo "================================================================"
    echo ""
    
    # 1. プロセス状態確認
    echo "🔄 プロセス状態:"
    if pgrep -f "perl.*vep.*database" > /dev/null; then
        echo "  ✅ VEPプロセス実行中"
        VEP_PID=$(pgrep -f "perl.*vep.*database" | head -1)
        echo "  PID: $VEP_PID"
        
        # CPU使用率
        CPU_USAGE=$(ps -p "$VEP_PID" -o %cpu --no-headers 2>/dev/null | xargs)
        echo "  CPU使用率: ${CPU_USAGE}%"
        
        # メモリ使用量
        MEM_USAGE=$(ps -p "$VEP_PID" -o rss --no-headers 2>/dev/null | awk '{printf "%.1f MB", $1/1024}')
        echo "  メモリ使用量: $MEM_USAGE"
        
        # 実行時間
        ETIME=$(ps -p "$VEP_PID" -o etime --no-headers 2>/dev/null | xargs)
        echo "  実行時間: $ETIME"
    else
        echo "  ⚠️  VEPプロセスが見つかりません"
    fi
    echo ""
    
    # 2. ログファイルの最後の20行を表示
    echo "📄 ログファイルの最新情報（最後の20行）:"
    echo "----------------------------------------"
    tail -20 "$LOG_FILE" 2>/dev/null || echo "ログファイルが読めません"
    echo ""
    
    # 3. エラーチェック
    echo "⚠️  エラー・警告:"
    ERROR_COUNT=$(grep -i "error\|warning\|failed" "$LOG_FILE" 2>/dev/null | wc -l)
    if [ "$ERROR_COUNT" -gt 0 ]; then
        echo "  エラー/警告数: $ERROR_COUNT"
        echo "  最新のエラー:"
        grep -i "error\|warning\|failed" "$LOG_FILE" 2>/dev/null | tail -3 | sed 's/^/    /'
    else
        echo "  ✅ エラーなし"
    fi
    echo ""
    
    # 4. 出力ファイルの確認
    echo "📁 出力ファイル:"
    OUTPUT_DIR=$(dirname "$LOG_FILE")
    if [ -f "${OUTPUT_DIR}/sample_online.online.vcf.gz" ]; then
        FILE_SIZE=$(ls -lh "${OUTPUT_DIR}/sample_online.online.vcf.gz" 2>/dev/null | awk '{print $5}')
        VARIANT_COUNT=$(zcat "${OUTPUT_DIR}/sample_online.online.vcf.gz" 2>/dev/null | grep -v "^#" | wc -l 2>/dev/null)
        echo "  ✅ VCFファイル存在: ${FILE_SIZE}"
        echo "  アノテーション済みバリアント数: ${VARIANT_COUNT}"
    else
        echo "  ⏳ VCFファイル未生成"
    fi
    echo ""
    
    # 5. ネットワーク接続確認
    echo "🌐 ネットワーク接続:"
    if ping -c 1 -W 2 ensembldb.ensembl.org > /dev/null 2>&1; then
        echo "  ✅ Ensemblサーバー接続可能"
    else
        echo "  ❌ Ensemblサーバー接続不可"
    fi
    echo ""
    
    # 6. 進捗の推定（ログファイルのサイズから）
    echo "📈 進捗推定:"
    LOG_SIZE=$(wc -l < "$LOG_FILE" 2>/dev/null || echo "0")
    echo "  ログ行数: $LOG_SIZE"
    echo ""
    
    echo "================================================================"
    echo "次回更新まで ${UPDATE_INTERVAL}秒... (Ctrl+Cで終了)"
    echo "================================================================"
    
    sleep "$UPDATE_INTERVAL"
done



