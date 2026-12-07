#!/usr/bin/env python3
"""
アノテーションファイルの再編成とフィルタリング
- カラムをカテゴリ別に整理
- Damaging変異フィルタ
- 低頻度変異フィルタ
- 骨系統疾患関連遺伝子フィルタ
"""

import pandas as pd
import numpy as np
import sys

# 入力ファイル
INPUT_FILE = "/home/user/NGS/results/annotation/20251107.research.tsv"
OUTPUT_DIR = "/home/user/NGS/results/annotation"

# カテゴリ別カラム定義（優先順位順）
COLUMN_CATEGORIES = {
    "01_基本情報": [
        "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
        "SYMBOL", "Gene", "HGNC_ID", "genename"
    ],
    "02_転写産物情報": [
        "Feature", "Feature_type", "BIOTYPE", "CANONICAL",
        "MANE", "MANE_SELECT", "MANE_PLUS_CLINICAL",
        "TSL", "APPRIS", "CCDS", "SOURCE", "STRAND"
    ],
    "03_変異影響": [
        "Consequence", "IMPACT", "VARIANT_CLASS", "Allele",
        "EXON", "INTRON", "DISTANCE", "FLAGS"
    ],
    "04_HGVSアノテーション": [
        "HGVSc", "HGVSp", "HGVSc_VEP", "HGVSp_VEP",
        "cDNA_position", "CDS_position", "Protein_position",
        "Amino_acids", "Codons", "aaref", "aaalt"
    ],
    "05_既存バリアント": [
        "Existing_variation", "rs_dbSNP"
    ],
    "06_病原性予測スコア_主要": [
        "REVEL_score", "REVEL_rankscore",
        "AlphaMissense_score", "AlphaMissense_rankscore", "AlphaMissense_pred",
        "CADD_phred", "CADD_raw", "CADD_raw_rankscore"
    ],
    "07_病原性予測スコア_SIFT_PolyPhen": [
        "SIFT_score", "SIFT_pred", "SIFT_converted_rankscore",
        "SIFT4G_score", "SIFT4G_pred", "SIFT4G_converted_rankscore",
        "PolyPhen", "SIFT"
    ],
    "08_病原性予測スコア_メタ予測": [
        "MetaSVM_score", "MetaSVM_pred", "MetaSVM_rankscore",
        "MetaLR_score", "MetaLR_pred", "MetaLR_rankscore",
        "MetaRNN_score", "MetaRNN_pred", "MetaRNN_rankscore",
        "M-CAP_score", "M-CAP_pred", "M-CAP_rankscore"
    ],
    "09_病原性予測スコア_その他": [
        "Aloft_prob_Dominant", "Aloft_prob_Recessive", "Aloft_pred", "Aloft_Confidence",
        "PrimateAI_score", "PrimateAI_pred",
        "DANN_score", "DANN_rankscore",
        "MutationTaster_model", "fathmm-XF_coding_pred"
    ],
    "10_保存性スコア": [
        "GERP++_RS", "GERP++_RS_rankscore",
        "phyloP100way_vertebrate", "phyloP100way_vertebrate_rankscore",
        "phastCons100way_vertebrate"
    ],
    "11_集団頻度_gnomAD_Exome": [
        "gnomADe_AF", "gnomADe_AFR_AF", "gnomADe_AMR_AF", "gnomADe_ASJ_AF",
        "gnomADe_EAS_AF", "gnomADe_FIN_AF", "gnomADe_MID_AF",
        "gnomADe_NFE_AF", "gnomADe_REMAINING_AF", "gnomADe_SAS_AF"
    ],
    "12_集団頻度_gnomAD_Genome": [
        "gnomADg_AF", "gnomADg_AFR_AF", "gnomADg_AMI_AF", "gnomADg_AMR_AF",
        "gnomADg_ASJ_AF", "gnomADg_EAS_AF", "gnomADg_FIN_AF",
        "gnomADg_MID_AF", "gnomADg_NFE_AF", "gnomADg_REMAINING_AF", "gnomADg_SAS_AF"
    ],
    "13_集団頻度_1000G": [
        "AF", "AFR_AF", "AMR_AF", "EAS_AF", "EUR_AF", "SAS_AF",
        "MAX_AF", "MAX_AF_POPS"
    ],
    "14_臨床アノテーション_ClinVar": [
        "ClinVar", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT", "ClinVar_CLNDN",
        "clinvar_id", "clinvar_clnsig", "clinvar_trait", "clinvar_review", "clinvar_hgvs",
        "CLIN_SIG"
    ],
    "15_臨床アノテーション_その他": [
        "SOMATIC", "PHENO", "PUBMED",
        "G2P_complete", "G2P_flag", "G2P_gene_req", "GENE_PHENO"
    ],
    "16_タンパク質情報": [
        "ENSP", "SWISSPROT", "TREMBL", "UNIPARC", "UNIPROT_ISOFORM"
    ],
    "17_ドメイン_機能情報": [
        "DOMAINS", "Interpro_domain"
    ],
    "18_発現情報": [
        "GTEx_V8_gene", "GTEx_V8_tissue"
    ],
    "19_モチーフ_調節領域": [
        "MOTIF_NAME", "MOTIF_POS", "HIGH_INF_POS", "MOTIF_SCORE_CHANGE",
        "TRANSCRIPTION_FACTORS", "miRNA"
    ],
    "20_スプライシング予測": [
        "SpliceAI_pred_DP_AG", "SpliceAI_pred_DP_AL", "SpliceAI_pred_DP_DG", "SpliceAI_pred_DP_DL",
        "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL", "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL",
        "SpliceAI_pred_SYMBOL",
        "MaxEntScan_alt", "MaxEntScan_diff", "MaxEntScan_ref"
    ],
    "21_AlphaMissense詳細": [
        "am_class", "am_pathogenicity"
    ],
    "22_サンプル情報": [
        "IND", "ZYG", "SYMBOL_SOURCE", "HGVS_OFFSET",
        "alt", "chr", "pos(1-based)", "ref"
    ]
}

# 骨系統疾患関連遺伝子リスト
BONE_RELATED_GENES = [
    # コラーゲン関連
    "COL1A1", "COL1A2", "COL2A1", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2",
    "COL6A1", "COL6A2", "COL6A3", "COL6A5", "COL6A6", "COL7A1", "COL8A1", "COL8A2",
    "COL9A1", "COL9A2", "COL9A3", "COL10A1", "COL11A1", "COL11A2", "COL12A1",
    "COL13A1", "COL14A1", "COL15A1", "COL16A1", "COL17A1", "COL18A1", "COL19A1",
    "COL20A1", "COL21A1", "COL22A1", "COL23A1", "COL24A1", "COL25A1", "COL26A1",
    "COL27A1", "COL28A1",
    # WNTシグナル経路
    "WNT1", "WNT3A", "WNT5A", "WNT7B", "WNT10A", "WNT10B", "WNT16",
    "LRP5", "LRP6", "SOST", "DKK1", "SFRP1", "SFRP4", "WIF1",
    "CTNNB1", "AXIN1", "AXIN2", "GSK3B", "APC",
    # BMP/TGF-βシグナル経路
    "BMP1", "BMP2", "BMP4", "BMP7", "GDF5", "TGFB1", "TGFB2", "TGFB3",
    "SMAD1", "SMAD2", "SMAD3", "SMAD4", "SMAD5", "SMAD6", "SMAD7", "SMAD9",
    "BMPR1A", "BMPR1B", "BMPR2", "ACVR1", "TGFBR1", "TGFBR2",
    # FGFシグナル経路
    "FGF2", "FGF8", "FGF18", "FGF23",
    "FGFR1", "FGFR2", "FGFR3", "FGFR4",
    # Hedgehogシグナル経路
    "SHH", "IHH", "DHH", "PTCH1", "PTCH2", "SMO", "GLI1", "GLI2", "GLI3",
    # 転写因子
    "RUNX2", "SP7", "OSX", "SOX9", "SOX5", "SOX6", "SOX11",
    "ATF4", "DLX3", "DLX5", "DLX6", "MSX1", "MSX2",
    "TWIST1", "TWIST2", "TBX1", "TBX3", "TBX5",
    "SHOX", "SHOX2", "HOXA11", "HOXA13", "HOXD11", "HOXD13",
    "CUX2", "VSX2",
    # 骨形成不全関連
    "CRTAP", "LEPRE1", "P3H1", "PPIB", "FKBP10", "SERPINH1", "SERPINF1",
    "SP7", "WNT1", "CREB3L1", "SPARC", "BMP1", "TMEM38B", "MBTPS2",
    "PLOD2", "SEC24D", "TENT5A",
    # ミネラル代謝
    "PHEX", "DMP1", "ENPP1", "FAM20C", "ALPL", "ANKH",
    "SLC34A1", "SLC34A3", "SLC20A2", "XPR1",
    "VDR", "CYP27B1", "CYP24A1",
    "PTH", "PTH1R", "CASR", "GNAS", "GNA11",
    # 軟骨形成関連
    "COMP", "MATN3", "ACAN", "CHAD", "FMOD", "PRELP", "OPTC",
    "HAPLN1", "HAPLN2", "HAPLN3",
    # 骨格筋関連
    "MYH3", "MYH8", "TNNT3", "TPM2",
    # クラニオチューブラー骨異形成関連
    "SOST", "LRP5", "ANKH", "TMEM53", "TNFRSF11B", "TNFSF11",
    # その他骨疾患関連
    "ALPL", "TNSALP", "CLCN7", "OSTM1", "TCIRG1", "PLEKHM1", "SNX10",
    "CA2", "CTSK", "IKBKG", "NEMO",
    "AMER1", "FAM20A", "GALNS", "ARSB", "GLB1", "GNPTAB", "GNPTG",
    "EXT1", "EXT2", "EXOSC3",
    "FLNB", "FLNA", "TRPV4",
    "THBS1", "EPX", "ARMH3", "PPIC", "KCTD12"
]

def safe_float(val):
    """安全な数値変換"""
    try:
        if pd.isna(val) or val == '' or val == '.':
            return np.nan
        return float(val)
    except (ValueError, TypeError):
        return np.nan

def is_damaging(row):
    """Damaging判定"""
    revel = safe_float(row.get('REVEL_score', np.nan))
    am = safe_float(row.get('AlphaMissense_score', np.nan))
    cadd = safe_float(row.get('CADD_phred', np.nan))

    # REVEL > 0.5 OR AlphaMissense > 0.5 OR CADD > 20
    if (not np.isnan(revel) and revel > 0.5):
        return True
    if (not np.isnan(am) and am > 0.5):
        return True
    if (not np.isnan(cadd) and cadd > 20):
        return True

    # SIFT/PolyPhen判定
    sift_pred = str(row.get('SIFT_pred', '')).upper()
    polyphen = str(row.get('PolyPhen', '')).lower()

    if 'D' in sift_pred:  # Deleterious
        return True
    if 'damaging' in polyphen:
        return True

    return False

def is_rare(row):
    """低頻度判定 (AF < 0.01)"""
    af_columns = [
        'gnomADe_AF', 'gnomADg_AF', 'AF', 'MAX_AF',
        'gnomADe_EAS_AF', 'gnomADg_EAS_AF'
    ]

    for col in af_columns:
        val = safe_float(row.get(col, np.nan))
        if not np.isnan(val):
            if val >= 0.01:
                return False

    # 全て欠損 or 全て < 0.01
    return True

def is_bone_related(row):
    """骨系統疾患関連遺伝子判定"""
    symbol = str(row.get('SYMBOL', '')).upper()
    genename = str(row.get('genename', '')).upper()

    for gene in BONE_RELATED_GENES:
        if gene.upper() == symbol or gene.upper() == genename:
            return True
    return False

def get_ordered_columns(existing_columns):
    """カテゴリ順にカラムを並べ替え"""
    ordered = []
    used = set()

    for category, cols in COLUMN_CATEGORIES.items():
        for col in cols:
            if col in existing_columns and col not in used:
                ordered.append(col)
                used.add(col)

    # 残りのカラムを追加
    for col in existing_columns:
        if col not in used:
            ordered.append(col)

    return ordered

def main():
    print("=== アノテーションファイル再編成 ===")
    print(f"入力ファイル: {INPUT_FILE}")

    # データ読み込み（チャンク処理）
    print("\n1. データ読み込み中...")

    # まずヘッダーを取得
    header = pd.read_csv(INPUT_FILE, sep='\t', nrows=0).columns.tolist()
    print(f"   カラム数: {len(header)}")

    # カラム順序を決定
    ordered_columns = get_ordered_columns(header)
    print(f"   整理後カラム数: {len(ordered_columns)}")

    # チャンクで処理
    chunk_size = 50000
    total_rows = 0
    damaging_rows = []
    rare_rows = []
    bone_rows = []

    first_chunk = True

    print("\n2. データ処理中...")
    for chunk in pd.read_csv(INPUT_FILE, sep='\t', chunksize=chunk_size, low_memory=False):
        total_rows += len(chunk)
        print(f"   処理中: {total_rows}行...", end='\r')

        # カラム並べ替え
        chunk_ordered = chunk[[col for col in ordered_columns if col in chunk.columns]]

        # 総合ファイル出力
        if first_chunk:
            chunk_ordered.to_csv(f"{OUTPUT_DIR}/20251107_COMPREHENSIVE.tsv",
                                sep='\t', index=False, mode='w')
            first_chunk = False
        else:
            chunk_ordered.to_csv(f"{OUTPUT_DIR}/20251107_COMPREHENSIVE.tsv",
                                sep='\t', index=False, mode='a', header=False)

        # フィルタリング
        for idx, row in chunk.iterrows():
            if is_damaging(row):
                damaging_rows.append(row)
            if is_rare(row):
                rare_rows.append(row)
            if is_bone_related(row):
                bone_rows.append(row)

    print(f"\n   総行数: {total_rows}")

    # フィルタリング結果を保存
    print("\n3. フィルタリングファイル作成中...")

    # Damaging変異
    if damaging_rows:
        df_damaging = pd.DataFrame(damaging_rows)
        df_damaging_ordered = df_damaging[[col for col in ordered_columns if col in df_damaging.columns]]
        df_damaging_ordered.to_csv(f"{OUTPUT_DIR}/20251107_DAMAGING.tsv", sep='\t', index=False)
        print(f"   Damaging変異: {len(damaging_rows)}件 -> 20251107_DAMAGING.tsv")

    # 低頻度変異
    if rare_rows:
        df_rare = pd.DataFrame(rare_rows)
        df_rare_ordered = df_rare[[col for col in ordered_columns if col in df_rare.columns]]
        df_rare_ordered.to_csv(f"{OUTPUT_DIR}/20251107_RARE.tsv", sep='\t', index=False)
        print(f"   低頻度変異: {len(rare_rows)}件 -> 20251107_RARE.tsv")

    # 骨系統疾患関連
    if bone_rows:
        df_bone = pd.DataFrame(bone_rows)
        df_bone_ordered = df_bone[[col for col in ordered_columns if col in df_bone.columns]]
        df_bone_ordered.to_csv(f"{OUTPUT_DIR}/20251107_BONE_RELATED.tsv", sep='\t', index=False)
        print(f"   骨系統疾患関連: {len(bone_rows)}件 -> 20251107_BONE_RELATED.tsv")

    # Damaging AND Rare AND Bone (高優先度候補)
    priority_rows = []
    for idx, row in enumerate(damaging_rows):
        row_dict = row.to_dict() if hasattr(row, 'to_dict') else dict(row)
        if is_rare(row_dict) and is_bone_related(row_dict):
            priority_rows.append(row)

    if priority_rows:
        df_priority = pd.DataFrame(priority_rows)
        df_priority_ordered = df_priority[[col for col in ordered_columns if col in df_priority.columns]]
        df_priority_ordered.to_csv(f"{OUTPUT_DIR}/20251107_HIGH_PRIORITY_CANDIDATES.tsv", sep='\t', index=False)
        print(f"   高優先度候補(Damaging+Rare+Bone): {len(priority_rows)}件 -> 20251107_HIGH_PRIORITY_CANDIDATES.tsv")

    print("\n=== 完了 ===")
    print(f"\n出力ファイル:")
    print(f"  1. {OUTPUT_DIR}/20251107_COMPREHENSIVE.tsv (総合・カラム整理済)")
    print(f"  2. {OUTPUT_DIR}/20251107_DAMAGING.tsv (Damaging変異)")
    print(f"  3. {OUTPUT_DIR}/20251107_RARE.tsv (低頻度変異)")
    print(f"  4. {OUTPUT_DIR}/20251107_BONE_RELATED.tsv (骨系統疾患関連)")
    print(f"  5. {OUTPUT_DIR}/20251107_HIGH_PRIORITY_CANDIDATES.tsv (高優先度候補)")

if __name__ == "__main__":
    main()
