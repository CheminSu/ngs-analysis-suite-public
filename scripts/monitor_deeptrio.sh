#!/bin/bash

################################################################################
# DeepTrio パイプライン監視スクリプト
# 各Pedigreeの進捗を監視し、重要な変更があればログに記録
################################################################################

LOG_FILE="/home/user/NGS/results/deeptrio_monitor.log"
TIMESTAMP=$(date '+%Y-%m-%d %H:%M:%S')

echo "[$TIMESTAMP] ========================================" >> "$LOG_FILE"
echo "[$TIMESTAMP] DeepTrio 監視開始" >> "$LOG_FILE"

# 前回の状態を保存するファイル
STATE_FILE="/tmp/deeptrio_state.txt"
touch "$STATE_FILE"

check_progress() {
    local ped=$1
    local int_dir="/home/user/NGS/results/$ped/deeptrio/intermediate"
    local vcf_dir="/home/user/NGS/results/$ped/deeptrio"

    # call_variants の進捗
    for sample in child parent1 parent2; do
        # 統合ファイルの存在確認
        merged_file="$int_dir/call_variants_output_${sample}-00000-of-00001.tfrecord.gz"
        if [ -f "$merged_file" ]; then
            size=$(ls -lh "$merged_file" | awk '{print $5}')
            state_key="${ped}_${sample}_call_variants"

            # 前回の状態と比較
            if ! grep -q "$state_key=$size" "$STATE_FILE"; then
                echo "[$TIMESTAMP] ✓ $ped $sample: call_variants 完了 ($size)" | tee -a "$LOG_FILE"
                sed -i "/$state_key=/d" "$STATE_FILE"
                echo "$state_key=$size" >> "$STATE_FILE"
            fi
        fi

        # VCFファイルの存在確認
        vcf_file="$vcf_dir/${ped}_${sample}.vcf.gz"
        if [ -f "$vcf_file" ]; then
            size=$(ls -lh "$vcf_file" | awk '{print $5}')
            state_key="${ped}_${sample}_vcf"

            if ! grep -q "$state_key=$size" "$STATE_FILE"; then
                echo "[$TIMESTAMP] ✅ $ped $sample: VCF生成完了! ($size)" | tee -a "$LOG_FILE"
                sed -i "/$state_key=/d" "$STATE_FILE"
                echo "$state_key=$size" >> "$STATE_FILE"
            fi
        fi
    done
}

# 各Pedigreeをチェック
for ped in Pedigree1 Pedigree2 Pedigree3; do
    check_progress "$ped"
done

# GPU使用状況
gpu_mem=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null || echo "0")
gpu_util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null || echo "0")

# 実行中プロセス数
deeptrio_count=$(ps aux | grep run_deeptrio | grep -v grep | wc -l)
call_variants_count=$(ps aux | grep call_variants.py | grep -v grep | wc -l)

echo "[$TIMESTAMP] GPU: ${gpu_mem}MB使用, ${gpu_util}% | DeepTrio: $deeptrio_count | call_variants: $call_variants_count" >> "$LOG_FILE"

# 進捗サマリー表示
echo ""
echo "════════════════════════════════════════════════════════════════"
echo "  DeepTrio 進捗監視 - $(date '+%Y/%m/%d %H:%M:%S')"
echo "════════════════════════════════════════════════════════════════"
echo ""

for ped in Pedigree1 Pedigree2 Pedigree3; do
    echo "【$ped】"
    int_dir="/home/user/NGS/results/$ped/deeptrio/intermediate"
    vcf_dir="/home/user/NGS/results/$ped/deeptrio"

    for sample in child parent1 parent2; do
        # call_variants状態
        merged_file="$int_dir/call_variants_output_${sample}-00000-of-00001.tfrecord.gz"
        if [ -f "$merged_file" ]; then
            size=$(ls -lh "$merged_file" | awk '{print $5}')
            cv_status="✓ $size"
        else
            # シャードファイル数をカウント
            shard_count=$(ls -1 "$int_dir/call_variants_output_${sample}"*.tfrecord.gz 2>/dev/null | wc -l)
            if [ $shard_count -gt 0 ]; then
                cv_status="⏳ 実行中 ($shard_count files)"
            else
                cv_status="⏸ 待機"
            fi
        fi

        # VCF状態
        vcf_file="$vcf_dir/${ped}_${sample}.vcf.gz"
        if [ -f "$vcf_file" ]; then
            size=$(ls -lh "$vcf_file" | awk '{print $5}')
            vcf_status="✅ $size"
        else
            vcf_status="⏸"
        fi

        printf "  %-8s: call_variants [%-25s] VCF [%s]\n" "$sample" "$cv_status" "$vcf_status"
    done
    echo ""
done

echo "GPU使用: ${gpu_mem}MB (${gpu_util}%)  |  プロセス: DeepTrio=$deeptrio_count, call_variants=$call_variants_count"
echo "════════════════════════════════════════════════════════════════"
echo ""

# 最新のログエントリを表示
echo "【最近の更新】"
tail -5 "$LOG_FILE" | grep -E "(✓|✅)" || echo "  新しい更新なし"
echo ""
