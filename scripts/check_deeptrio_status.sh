#!/bin/bash

################################################################################
# DeepTrio 状態確認スクリプト（クイックチェック用）
################################################################################

echo "════════════════════════════════════════════════════════════════"
echo "  DeepTrio クイックステータス - $(date '+%H:%M:%S')"
echo "════════════════════════════════════════════════════════════════"

# 各Pedigreeの完了状況を集計
total_vcf=0
total_call_variants=0

for ped in Pedigree1 Pedigree2 Pedigree3; do
    vcf_count=$(ls -1 /home/user/NGS/results/$ped/deeptrio/*.vcf.gz 2>/dev/null | wc -l)
    cv_count=$(ls -1 /home/user/NGS/results/$ped/deeptrio/intermediate/call_variants_output_*-00000-of-00001.tfrecord.gz 2>/dev/null | wc -l)
    
    total_vcf=$((total_vcf + vcf_count))
    total_call_variants=$((total_call_variants + cv_count))
    
    printf "%s: VCF=%d/3  call_variants=%d/3\n" "$ped" "$vcf_count" "$cv_count"
done

echo "────────────────────────────────────────────────────────────────"
printf "合計: VCF=%d/9  call_variants=%d/9\n" "$total_vcf" "$total_call_variants"

# プロセス状況
dt_proc=$(ps aux | grep run_deeptrio | grep -v grep | wc -l)
cv_proc=$(ps aux | grep call_variants.py | grep -v grep | wc -l)
pv_proc=$(ps aux | grep postprocess_variants | grep -v grep | wc -l)

echo ""
echo "実行中プロセス:"
echo "  run_deeptrio: $dt_proc"
echo "  call_variants: $cv_proc"  
echo "  postprocess_variants: $pv_proc"

# GPU状況
if command -v nvidia-smi &> /dev/null; then
    gpu_mem=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits)
    gpu_util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits)
    echo ""
    echo "GPU: ${gpu_mem}MB使用 (利用率: ${gpu_util}%)"
fi

echo "════════════════════════════════════════════════════════════════"
