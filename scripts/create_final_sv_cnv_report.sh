#!/bin/bash
# SV/CNV統合レポート作成スクリプト

SAMPLE="20251107"
MANTA_VCF="/home/user/NGS/scripts/results/${SAMPLE}/manta/${SAMPLE}.manta.diploidSV.vcf.gz"
CNV_VCF="/home/user/NGS/results/${SAMPLE}/cnv/cnvkit/${SAMPLE}.cnv.vcf"
OUTDIR="/home/user/NGS/results/${SAMPLE}_full"

mkdir -p "$OUTDIR"

echo "========================================================================" 
echo "SV/CNV 統合解析レポート: ${SAMPLE}"
echo "========================================================================"
echo "解析日時: $(date)"
echo ""

# 1. Manta SVの統計
echo "【Manta 構造変異】"
echo "Diploid SV総数: $(bcftools view -H "$MANTA_VCF" | wc -l)"
echo ""
echo "SVタイプ別:"
bcftools view -H "$MANTA_VCF" | awk '{print $8}' | grep -oP 'SVTYPE=[^;]+' | cut -d'=' -f2 | sort | uniq -c | awk '{print "  "$2": "$1}'
echo ""

# 2. CNVの統計
echo "【CNVkit コピー数変異】"
echo "CNV総数: $(grep -v "^#" "$CNV_VCF" | wc -l)"
echo ""
echo "CNVタイプ別:"
grep -v "^#" "$CNV_VCF" | awk '{print $8}' | grep -oP 'SVTYPE=[^;]+' | cut -d'=' -f2 | sort | uniq -c | awk '{print "  "$2": "$1}'
echo ""

# 3. 統合TSVの作成
echo "【統合TSVファイル作成中...】"
{
    echo -e "Type\tChromosome\tPosition\tEnd\tSV_Type\tSize\tFilter\tPathogenicity\tScore\tEvidence"
    
    # Manta SV
    bcftools view -H "$MANTA_VCF" | awk -v OFS='\t' '{
        match($8, /SVTYPE=([^;]+)/, svtype)
        match($8, /SVLEN=(-?[0-9]+)/, svlen)
        match($8, /END=([0-9]+)/, end)
        size = (svlen[1] != "" ? svlen[1] : 0)
        if (size < 0) size = -size
        end_pos = (end[1] != "" ? end[1] : $2)
        
        # 病原性評価（簡易版）
        pathogenicity = "VUS"
        score = 2
        evidence = "Structural variant"
        
        if (size > 1000000) {
            pathogenicity = "LIKELY_PATHOGENIC"
            score = 4
            evidence = "Large SV (>" (size/1000000) "Mb)"
        } else if (size > 100000) {
            pathogenicity = "VUS"
            score = 3
            evidence = "Medium SV (" (size/1000) "kb)"
        }
        
        print "SV", $1, $2, end_pos, svtype[1], size, $7, pathogenicity, score, evidence
    }'
    
    # CNVkit CNV
    grep -v "^#" "$CNV_VCF" | awk -v OFS='\t' '{
        match($8, /SVTYPE=([^;]+)/, svtype)
        match($8, /END=([0-9]+)/, end)
        size = end[1] - $2
        
        # 病原性評価（簡易版）
        pathogenicity = "VUS"
        score = 2
        evidence = "Copy number variation"
        
        if (size > 1000000) {
            pathogenicity = "LIKELY_PATHOGENIC"
            score = 4
            evidence = "Large CNV (>" (size/1000000) "Mb)"
        } else if (svtype[1] == "DEL") {
            pathogenicity = "VUS"
            score = 3
            evidence = "Deletion"
        } else if (svtype[1] == "DUP") {
            pathogenicity = "VUS"
            score = 3
            evidence = "Duplication"
        }
        
        print "CNV", $1, $2, end[1], svtype[1], size, $7, pathogenicity, score, evidence
    }'
} > "${OUTDIR}/sv_cnv_integrated_report.tsv"

echo "✓ 統合TSVファイル作成完了: ${OUTDIR}/sv_cnv_integrated_report.tsv"
echo ""

# 4. IGV形式に変換
echo "【IGV互換形式に変換中...】"
python3 /home/user/NGS/scripts/convert_sv_cnv_to_igv.py \
    "${OUTDIR}/sv_cnv_integrated_report.tsv" \
    --sample-name "${SAMPLE}" \
    --all

echo ""
echo "========================================================================"
echo "✅ SV/CNV統合解析完了"
echo "========================================================================"
echo ""
echo "【出力ファイル】"
echo "  統合TSV:  ${OUTDIR}/sv_cnv_integrated_report.tsv"
echo "  IGV VCF:  ${OUTDIR}/sv_cnv_integrated_report.vcf"
echo "  IGV BED:  ${OUTDIR}/sv_cnv_integrated_report.bed"
echo "  IGV SEG:  ${OUTDIR}/sv_cnv_integrated_report.seg"
echo ""
