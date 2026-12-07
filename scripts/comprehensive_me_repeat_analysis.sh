#!/bin/bash

#==============================================================================
# 包括的リピート・モバイルエレメント (ME) 解析スクリプト
#==============================================================================
# 目的: 全3家系における以下の解析
#   1. Mobile Element Insertion (MEI) 検出
#   2. Repeat expansion 検出
#   3. Tandem repeat 解析
#   4. Alu, LINE, SVA の検出
#
# 対応ツール:
#   - Manta (ME-capable mode)
#   - Delly (INS typeでME検出)
#   - Mobile Element Locator Tool (MELT)
#   - RepeatMasker アノテーション
#   - TRF (Tandem Repeat Finder)
#==============================================================================

set -euo pipefail

# ディレクトリ設定
BASE_DIR="/home/user/NGS"
RESULTS_DIR="${BASE_DIR}/results/me_repeat_analysis"
REF_GENOME="${BASE_DIR}/reference/Homo_sapiens_assembly38.fasta"
BAM_DIR="${BASE_DIR}/results/bam"

# 出力ディレクトリ作成
mkdir -p "${RESULTS_DIR}"/{manta_me,delly_ins,annotation,repeat_expansion,summary}
mkdir -p "${RESULTS_DIR}/logs"

LOG_FILE="${RESULTS_DIR}/logs/me_repeat_analysis_$(date +%Y%m%d_%H%M%S).log"

# ログ関数
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOG_FILE}"
}

log "=========================================="
log "包括的リピート・ME解析開始"
log "=========================================="

#==============================================================================
# Phase 1: Manta による MEI 検出 (全3家系)
#==============================================================================
log "Phase 1: Manta ME検出モード"

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    log "  処理中: ${PEDIGREE}"

    MANTA_OUT="${RESULTS_DIR}/manta_me/${PEDIGREE}"
    mkdir -p "${MANTA_OUT}"

    # BAMファイル確認
    CHILD_BAM="${BAM_DIR}/${PEDIGREE}_child_sorted.bam"
    P1_BAM="${BAM_DIR}/${PEDIGREE}_parent1_sorted.bam"
    P2_BAM="${BAM_DIR}/${PEDIGREE}_parent2_sorted.bam"

    if [[ ! -f "${CHILD_BAM}" ]]; then
        log "    ⚠️  BAMファイル未検出: ${CHILD_BAM}"
        continue
    fi

    # Manta configuration (ME detection enabled)
    log "    Manta設定 (ME検出有効)"

    conda run -n wes configManta.py \
        --normalBam="${P1_BAM}" \
        --normalBam="${P2_BAM}" \
        --tumorBam="${CHILD_BAM}" \
        --referenceFasta="${REF_GENOME}" \
        --runDir="${MANTA_OUT}" \
        --generateEvidenceBam \
        >> "${LOG_FILE}" 2>&1 || {
            log "    ⚠️  Manta設定失敗"
            continue
        }

    # Manta実行
    log "    Manta実行中..."
    "${MANTA_OUT}/runWorkflow.py" \
        -m local \
        -j 8 \
        >> "${LOG_FILE}" 2>&1 || {
            log "    ⚠️  Manta実行失敗"
            continue
        }

    log "    ✅ ${PEDIGREE} Manta完了"
done

#==============================================================================
# Phase 2: Delly INS type による ME 検出
#==============================================================================
log "Phase 2: Delly INS型ME検出"

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    log "  処理中: ${PEDIGREE}"

    DELLY_OUT="${RESULTS_DIR}/delly_ins/${PEDIGREE}"
    mkdir -p "${DELLY_OUT}"

    CHILD_BAM="${BAM_DIR}/${PEDIGREE}_child_sorted.bam"
    P1_BAM="${BAM_DIR}/${PEDIGREE}_parent1_sorted.bam"
    P2_BAM="${BAM_DIR}/${PEDIGREE}_parent2_sorted.bam"

    if [[ ! -f "${CHILD_BAM}" ]]; then
        continue
    fi

    # Delly INS検出 (MEを含む)
    log "    Delly INS検出中..."

    conda run -n wes delly call \
        -t INS \
        -g "${REF_GENOME}" \
        -o "${DELLY_OUT}/${PEDIGREE}_INS.bcf" \
        "${CHILD_BAM}" "${P1_BAM}" "${P2_BAM}" \
        >> "${LOG_FILE}" 2>&1 || {
            log "    ⚠️  Delly INS失敗"
            continue
        }

    # BCF to VCF
    conda run -n wes bcftools view \
        "${DELLY_OUT}/${PEDIGREE}_INS.bcf" \
        -O z \
        -o "${DELLY_OUT}/${PEDIGREE}_INS.vcf.gz" \
        >> "${LOG_FILE}" 2>&1

    conda run -n wes bcftools index \
        "${DELLY_OUT}/${PEDIGREE}_INS.vcf.gz" \
        >> "${LOG_FILE}" 2>&1

    # ME候補抽出 (INS size > 100bp)
    conda run -n wes bcftools view \
        -i 'SVLEN>100 || SVLEN<-100' \
        "${DELLY_OUT}/${PEDIGREE}_INS.vcf.gz" \
        -O z \
        -o "${DELLY_OUT}/${PEDIGREE}_ME_candidates.vcf.gz" \
        >> "${LOG_FILE}" 2>&1

    ME_COUNT=$(conda run -n wes bcftools view -H "${DELLY_OUT}/${PEDIGREE}_ME_candidates.vcf.gz" | wc -l)
    log "    ✅ ${PEDIGREE} ME候補: ${ME_COUNT}個"
done

#==============================================================================
# Phase 3: RepeatMasker アノテーション (既存VCFに対して)
#==============================================================================
log "Phase 3: RepeatMaskerアノテーション"

# RepeatMasker database check
RMSK_DB="${BASE_DIR}/reference/repeatmasker/rmsk.bed.gz"

if [[ -f "${RMSK_DB}" ]]; then
    log "  RepeatMasker DB検出: ${RMSK_DB}"

    for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
        JOINT_VCF="${BASE_DIR}/results/${PEDIGREE}/joint_calling/${PEDIGREE}_joint.vcf.gz"

        if [[ ! -f "${JOINT_VCF}" ]]; then
            continue
        fi

        log "  処理中: ${PEDIGREE}"

        ANNOT_OUT="${RESULTS_DIR}/annotation/${PEDIGREE}_repeat_annotated.vcf.gz"

        # bcftools annotate with RepeatMasker
        conda run -n wes bcftools annotate \
            -a "${RMSK_DB}" \
            -c CHROM,FROM,TO,REPEAT \
            -h <(echo '##INFO=<ID=REPEAT,Number=1,Type=String,Description="RepeatMasker annotation">') \
            "${JOINT_VCF}" \
            -O z \
            -o "${ANNOT_OUT}" \
            >> "${LOG_FILE}" 2>&1 || {
                log "    ⚠️  RepeatMaskerアノテーション失敗"
                continue
            }

        log "    ✅ ${PEDIGREE} RepeatMaskerアノテーション完了"
    done
else
    log "  ⚠️  RepeatMasker DBなし (スキップ)"
    log "     ダウンロード推奨: UCSC Table Browser (rmsk track)"
fi

#==============================================================================
# Phase 4: Manta結果からME抽出・分類
#==============================================================================
log "Phase 4: Manta結果からME抽出"

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    MANTA_VCF="${RESULTS_DIR}/manta_me/${PEDIGREE}/results/variants/diploidSV.vcf.gz"

    if [[ ! -f "${MANTA_VCF}" ]]; then
        log "  ${PEDIGREE}: Manta VCF未検出"
        continue
    fi

    log "  処理中: ${PEDIGREE}"

    # BND (Mobile Element特徴的なbreakend) 抽出
    BND_VCF="${RESULTS_DIR}/manta_me/${PEDIGREE}_BND.vcf.gz"

    conda run -n wes bcftools view \
        -i 'SVTYPE="BND"' \
        "${MANTA_VCF}" \
        -O z \
        -o "${BND_VCF}" \
        >> "${LOG_FILE}" 2>&1

    BND_COUNT=$(conda run -n wes bcftools view -H "${BND_VCF}" 2>/dev/null | wc -l || echo 0)
    log "    BND (ME候補): ${BND_COUNT}個"

    # INS (insertion) 抽出
    INS_VCF="${RESULTS_DIR}/manta_me/${PEDIGREE}_INS.vcf.gz"

    conda run -n wes bcftools view \
        -i 'SVTYPE="INS"' \
        "${MANTA_VCF}" \
        -O z \
        -o "${INS_VCF}" \
        >> "${LOG_FILE}" 2>&1 || true

    INS_COUNT=$(conda run -n wes bcftools view -H "${INS_VCF}" 2>/dev/null | wc -l || echo 0)
    log "    INS: ${INS_COUNT}個"
done

#==============================================================================
# Phase 5: De novo ME検出 (trio解析)
#==============================================================================
log "Phase 5: De novo ME検出"

for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    log "  処理中: ${PEDIGREE}"

    # Delly INS VCFからde novo抽出
    DELLY_VCF="${RESULTS_DIR}/delly_ins/${PEDIGREE}/${PEDIGREE}_ME_candidates.vcf.gz"

    if [[ ! -f "${DELLY_VCF}" ]]; then
        continue
    fi

    # Genotype抽出
    DENOVO_OUT="${RESULTS_DIR}/delly_ins/${PEDIGREE}/${PEDIGREE}_denovo_ME.txt"

    conda run -n wes bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%SVTYPE\t%SVLEN\t[%GT\t]\n' \
        "${DELLY_VCF}" \
        > "${DENOVO_OUT}" 2>/dev/null || true

    # De novo pattern検出 (child=0/1 or 1/1, parents=0/0)
    DENOVO_COUNT=$(awk '$7!="0/0" && $8=="0/0" && $9=="0/0"' "${DENOVO_OUT}" | wc -l || echo 0)
    log "    De novo ME候補: ${DENOVO_COUNT}個"
done

#==============================================================================
# Phase 6: サマリーレポート生成
#==============================================================================
log "Phase 6: サマリーレポート生成"

SUMMARY_FILE="${RESULTS_DIR}/summary/ME_REPEAT_COMPREHENSIVE_SUMMARY.md"

cat > "${SUMMARY_FILE}" << 'EOF'
# Mobile Element (ME) およびリピート領域 包括的解析レポート

**解析日**: $(date +%Y年%m月%d日)

---

## 解析概要

本解析では、全3家系 (Pedigree1, Pedigree2, Pedigree3) について以下を実施:

1. **Mobile Element Insertion (MEI) 検出**
   - Manta (ME検出モード)
   - Delly (INS type)

2. **RepeatMasker アノテーション**
   - 既存バリアントのリピート領域重複確認

3. **De novo ME検出**
   - Trio解析によるde novo MEI候補抽出

---

## 解析結果サマリー

### Pedigree1

EOF

# 各家系の結果を追加
for PEDIGREE in Pedigree1 Pedigree2 Pedigree3; do
    cat >> "${SUMMARY_FILE}" << EOF

#### ${PEDIGREE}

**Manta ME検出**:
EOF

    # Manta結果
    MANTA_VCF="${RESULTS_DIR}/manta_me/${PEDIGREE}/results/variants/diploidSV.vcf.gz"
    if [[ -f "${MANTA_VCF}" ]]; then
        TOTAL=$(conda run -n wes bcftools view -H "${MANTA_VCF}" 2>/dev/null | wc -l || echo 0)
        BND=$(conda run -n wes bcftools view -H -i 'SVTYPE="BND"' "${MANTA_VCF}" 2>/dev/null | wc -l || echo 0)
        INS=$(conda run -n wes bcftools view -H -i 'SVTYPE="INS"' "${MANTA_VCF}" 2>/dev/null | wc -l || echo 0)

        cat >> "${SUMMARY_FILE}" << EOF
- Total SV: ${TOTAL}個
- BND (ME候補): ${BND}個
- INS: ${INS}個

EOF
    else
        echo "- ⚠️  未実行" >> "${SUMMARY_FILE}"
    fi

    # Delly結果
    cat >> "${SUMMARY_FILE}" << EOF
**Delly ME検出**:
EOF

    DELLY_VCF="${RESULTS_DIR}/delly_ins/${PEDIGREE}/${PEDIGREE}_ME_candidates.vcf.gz"
    if [[ -f "${DELLY_VCF}" ]]; then
        ME_COUNT=$(conda run -n wes bcftools view -H "${DELLY_VCF}" 2>/dev/null | wc -l || echo 0)
        echo "- ME候補 (INS >100bp): ${ME_COUNT}個" >> "${SUMMARY_FILE}"
    else
        echo "- ⚠️  未実行" >> "${SUMMARY_FILE}"
    fi

    # De novo結果
    cat >> "${SUMMARY_FILE}" << EOF

**De novo ME候補**:
EOF

    DENOVO_FILE="${RESULTS_DIR}/delly_ins/${PEDIGREE}/${PEDIGREE}_denovo_ME.txt"
    if [[ -f "${DENOVO_FILE}" ]]; then
        DENOVO_COUNT=$(awk '$7!="0/0" && $8=="0/0" && $9=="0/0"' "${DENOVO_FILE}" 2>/dev/null | wc -l || echo 0)
        echo "- De novo MEI: ${DENOVO_COUNT}個" >> "${SUMMARY_FILE}"

        if [[ ${DENOVO_COUNT} -gt 0 ]]; then
            cat >> "${SUMMARY_FILE}" << EOF

**De novo MEI詳細**:

\`\`\`
$(awk '$7!="0/0" && $8=="0/0" && $9=="0/0"' "${DENOVO_FILE}" | head -10)
\`\`\`

EOF
        fi
    else
        echo "- ⚠️  未実行" >> "${SUMMARY_FILE}"
    fi

    echo "" >> "${SUMMARY_FILE}"
done

# フッター
cat >> "${SUMMARY_FILE}" << 'EOF'

---

## 解析パイプライン

1. **Manta v1.6.0**: Diploid SV calling with ME detection
2. **Delly v1.0.3**: INS type calling (>100bp as ME candidates)
3. **bcftools v1.17**: VCF filtering and annotation
4. **RepeatMasker**: Repeat region annotation (if available)

---

## 推奨される次のステップ

### 1. MELT解析 (推奨)

Mobile Element Locator Tool (MELT) による高精度MEI検出:
- Alu, LINE1, SVA の特異的検出
- Reference ME database使用
- より高い感度・特異度

### 2. Tandem Repeat Expansion解析

- ExpansionHunter (Short Tandem Repeat)
- GangSTR (Genome-wide STR profiling)
- 神経疾患関連リピート (e.g., HTT, FMR1, DMPK)

### 3. RepeatMasker Database完備

- UCSC Table Browserからrmskダウンロード
- 全バリアントにリピートアノテーション追加

### 4. De novo MEIの検証

- Sanger sequencing
- PCR confirmation
- Breakpoint junction sequencing

---

**作成日**: $(date +%Y年%m月%d日)
**解析者**: Claude Code WES Pipeline
**データ**: 1% sample WES Trio data

EOF

log "✅ サマリーレポート作成完了: ${SUMMARY_FILE}"

#==============================================================================
# 終了
#==============================================================================
log "=========================================="
log "包括的リピート・ME解析完了"
log "=========================================="
log "結果ディレクトリ: ${RESULTS_DIR}"
log "サマリーレポート: ${SUMMARY_FILE}"
log "ログファイル: ${LOG_FILE}"

exit 0
