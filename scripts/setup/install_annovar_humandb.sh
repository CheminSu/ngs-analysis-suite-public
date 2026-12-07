#!/bin/bash
#===============================================================================
# install_annovar_humandb.sh — ANNOVAR humandb を RankVar 用に揃える
#
#   RankVar の ANNOVAR プロトコル(README準拠)に必要なDBを取得する。
#   ANNOVAR 同梱の -downdb は LWP::UserAgent 欠如で失敗することがあるため、
#   本スクリプトは wget で URL を直接取得する(wget があれば確実)。
#
#   ANNOVAR 本体(annotate_variation.pl)は要 registration。事前に取得しておくこと:
#     https://annovar.openbioinformatics.org/  (annovar.latest.tar.gz を展開)
#
# 使い方:
#   ANNOVAR_DIR=/path/to/annovar bash scripts/setup/install_annovar_humandb.sh
#   # オフライン: ネットのある別PCで落とした humandb を外付け経由でコピー/リンク
#   SRC_HUMANDB=/media/usb/humandb ANNOVAR_DIR=/path bash ... install_annovar_humandb.sh
#   # 一部DBだけ: DBS="dbnsfp47a clinvar_20240917" ANNOVAR_DIR=... bash ...
#
# 大容量(dbnsfp47a/gnomad41_* で計 数十〜百GB超, GTEx含む)。ディスクと帯域に注意。
# ネットワーク取得を伴うため、対話は  ! bash ...  推奨。
#===============================================================================
set -uo pipefail

ANNOVAR_DIR="${ANNOVAR_DIR:-/home/user/NGS/tools/annovar}"
HUMANDB="${HUMANDB:-${ANNOVAR_DIR}/humandb}"
BUILDVER="${BUILDVER:-hg38}"
SRC_HUMANDB="${SRC_HUMANDB:-}"                 # 転送済み humandb (コピー元) があれば
LINK="${LINK:-0}"                              # 1 でコピーでなくシンボリックリンク
AV="${ANNOVAR_DIR}/annotate_variation.pl"
ANNOVAR_BASE="http://www.openbioinformatics.org/annovar/download"
UCSC_BASE="http://hgdownload.cse.ucsc.edu/goldenPath/${BUILDVER}/database"

if [ ! -f "${AV}" ]; then
    echo "ERROR: annotate_variation.pl が ${ANNOVAR_DIR} に無い。"
    echo "  ANNOVAR は要 registration。https://annovar.openbioinformatics.org/ で取得し"
    echo "  annovar.latest.tar.gz を ${ANNOVAR_DIR} へ展開してから再実行してください。"
    exit 1
fi
if ! command -v wget >/dev/null 2>&1; then
    echo "ERROR: wget が無い。conda install -c conda-forge wget などで導入してください。"
    exit 1
fi
mkdir -p "${HUMANDB}"
echo "== ANNOVAR: ${ANNOVAR_DIR}  humandb: ${HUMANDB}  build: ${BUILDVER}"
[ -n "${SRC_HUMANDB}" ] && echo "== SRC_HUMANDB(オフライン転送元): ${SRC_HUMANDB}  LINK=${LINK}"

# RankVar プロトコル: refGene(同梱済/後述), cytoBand は UCSC, 残りは webfrom annovar
DBS="${DBS:-exac03 avsnp147 dbnsfp47a gnomad41_exome gnomad41_genome clinvar_20240917 GTEx_v8_eQTL GTEx_v8_sQTL}"

have() { ls "${HUMANDB}/${BUILDVER}_$1".txt >/dev/null 2>&1; }

from_src() {  # $1=db  → SRC_HUMANDB から hg38_<db>* を配置。成功なら0
    local db="$1"
    [ -n "${SRC_HUMANDB}" ] || return 1
    local found=0
    shopt -s nullglob
    for f in "${SRC_HUMANDB}/${BUILDVER}_${db}".txt "${SRC_HUMANDB}/${BUILDVER}_${db}".txt.idx \
             "${SRC_HUMANDB}/${BUILDVER}_${db}".txt.gz "${SRC_HUMANDB}/${BUILDVER}_${db}".txt.idx.gz; do
        [ -e "$f" ] || continue
        found=1
        if [ "${LINK}" = "1" ]; then ln -sf "$f" "${HUMANDB}/"; else cp -n "$f" "${HUMANDB}/"; fi
    done
    shopt -u nullglob
    [ "${found}" = "1" ] || return 1
    gunzip -f "${HUMANDB}/${BUILDVER}_${db}".txt.gz 2>/dev/null || true
    gunzip -f "${HUMANDB}/${BUILDVER}_${db}".txt.idx.gz 2>/dev/null || true
    echo "  ← ${db} を SRC からコピー/リンク"
    return 0
}

get() {  # $1=db  $2=base_url(annovar|ucsc)
    local db="$1" kind="$2"
    if have "${db}"; then echo "  = ${db} 既存 (skip)"; return; fi
    if from_src "${db}"; then return; fi
    echo "  ↓ ${db}"
    if [ "${kind}" = "ucsc" ]; then
        wget -c -O "${HUMANDB}/${BUILDVER}_${db}.txt.gz" "${UCSC_BASE}/${db}.txt.gz" \
            && gunzip -f "${HUMANDB}/${BUILDVER}_${db}.txt.gz" \
            || echo "    ⚠ ${db} DL 失敗"
        return
    fi
    # webfrom annovar: <build>_<db>.txt.gz (+ .txt.idx.gz)
    if wget -c -P "${HUMANDB}" "${ANNOVAR_BASE}/${BUILDVER}_${db}.txt.gz"; then
        wget -c -P "${HUMANDB}" "${ANNOVAR_BASE}/${BUILDVER}_${db}.txt.idx.gz" 2>/dev/null \
            || echo "    (idx なし, 継続)"
        gunzip -f "${HUMANDB}/${BUILDVER}_${db}.txt.gz" 2>/dev/null || true
        [ -f "${HUMANDB}/${BUILDVER}_${db}.txt.idx.gz" ] && gunzip -f "${HUMANDB}/${BUILDVER}_${db}.txt.idx.gz" 2>/dev/null || true
    else
        echo "    ⚠ ${db} DL 失敗 (URL/DB名を確認: ${ANNOVAR_BASE}/${BUILDVER}_${db}.txt.gz)"
    fi
}

# refGene(plain) は RankVar が Gene.refGene 列を要求するため必須。
# ANNOVAR 同梱は refGeneWithVer のみのことが多く、それだと Gene.refGeneWithVer になり
# RankVar が列を見つけられない。gene-based なので .txt + Mrna.fa を取得(idxではない)。
if [ -f "${HUMANDB}/${BUILDVER}_refGene.txt" ] && [ -f "${HUMANDB}/${BUILDVER}_refGeneMrna.fa" ]; then
    echo "[refGene] 取得済 (skip)"
elif from_src refGene && [ -f "${SRC_HUMANDB}/${BUILDVER}_refGeneMrna.fa" ]; then
    [ "${LINK}" = "1" ] && ln -sf "${SRC_HUMANDB}/${BUILDVER}_refGeneMrna.fa" "${HUMANDB}/" || cp -n "${SRC_HUMANDB}/${BUILDVER}_refGeneMrna.fa" "${HUMANDB}/"
    echo "[refGene] SRC から配置"
else
    echo "[refGene] gene-based DB を取得 (txt + Mrna.fa)"
    wget -c -P "${HUMANDB}" "${ANNOVAR_BASE}/${BUILDVER}_refGene.txt.gz" \
      && wget -c -P "${HUMANDB}" "${ANNOVAR_BASE}/${BUILDVER}_refGeneMrna.fa.gz" \
      && gunzip -f "${HUMANDB}/${BUILDVER}_refGene.txt.gz" "${HUMANDB}/${BUILDVER}_refGeneMrna.fa.gz" \
      || echo "  ⚠ refGene 取得失敗 (${ANNOVAR_BASE}/${BUILDVER}_refGene.txt.gz を確認)"
fi

echo "[1/2] webfrom annovar DBs: ${DBS}"
for db in ${DBS}; do get "${db}" annovar; done
echo "[2/2] UCSC: cytoBand"
get cytoBand ucsc

echo
echo "=== 確認 (humandb 内 ${BUILDVER}_*) ==="
ls -la "${HUMANDB}" 2>/dev/null | grep "${BUILDVER}_" | awk '{printf "  %10s  %s\n",$5,$9}' | head -40
cat <<EOF

=== RankVar から利用 ===
  nextflow ... --run_rankvar true \\
    --rankvar_dir /home/user/NGS/tools/RankVar \\
    --rankvar_annovar_dir "${ANNOVAR_DIR}" --rankvar_humandb "${HUMANDB}" \\
    --rankvar_phen2gene_dir /home/user/NGS/tools/Phen2Gene

ヒント:
  - 巨大DB(dbnsfp47a/gnomad41_*)だけ後回しにするなら DBS="clinvar_20240917 avsnp147 exac03" 等で分割。
  - オフライン機なら別PCで本スクリプトを回し、humandb を外付けへ→ SRC_HUMANDB 指定で配置。
EOF
echo "完了。"
