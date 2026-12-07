#!/usr/bin/env python3
"""
create_mitochondrial_gene_lists.py
ミトコンドリア関連遺伝子リスト統合スクリプト

データソース:
1. MitoCarta 3.0 (1,136 human genes)
2. MitoMiner (約1,500 genes)
3. 手動キュレーション（臨床的に重要な遺伝子）

出力:
- mitochondrial_genes_all.txt: 全ミトコンドリア関連遺伝子
- mitochondrial_genes_oxphos.txt: OXPHOS関連遺伝子
- mitochondrial_genes_disease.txt: ミトコンドリア病関連遺伝子
- mitochondrial_genes_metabolism.txt: 代謝関連遺伝子
"""

import os
import sys
from pathlib import Path

# ベースディレクトリ
NGS_ROOT = Path("/home/user/NGS")
DB_DIR = NGS_ROOT / "work" / "mitochondrial_databases"
DB_DIR.mkdir(parents=True, exist_ok=True)

# MitoCarta 3.0遺伝子リスト
MITOCARTA_FILE = DB_DIR / "MitoCarta3.0_genes.txt"

# OXPHOS (酸化的リン酸化) 関連遺伝子
# Complex I (NADH dehydrogenase)
COMPLEX_I_GENES = [
    "NDUFA1", "NDUFA2", "NDUFA3", "NDUFA4", "NDUFA5", "NDUFA6", "NDUFA7", "NDUFA8",
    "NDUFA9", "NDUFA10", "NDUFA11", "NDUFA12", "NDUFA13", "NDUFAB1",
    "NDUFB1", "NDUFB2", "NDUFB3", "NDUFB4", "NDUFB5", "NDUFB6", "NDUFB7", "NDUFB8",
    "NDUFB9", "NDUFB10", "NDUFB11",
    "NDUFC1", "NDUFC2",
    "NDUFS1", "NDUFS2", "NDUFS3", "NDUFS4", "NDUFS5", "NDUFS6", "NDUFS7", "NDUFS8",
    "NDUFV1", "NDUFV2", "NDUFV3",
    "NDUFAF1", "NDUFAF2", "NDUFAF3", "NDUFAF4", "NDUFAF5", "NDUFAF6", "NDUFAF7", "NDUFAF8",
]

# Complex II (Succinate dehydrogenase)
COMPLEX_II_GENES = [
    "SDHA", "SDHB", "SDHC", "SDHD",
    "SDHAF1", "SDHAF2", "SDHAF3", "SDHAF4",
]

# Complex III (Cytochrome bc1 complex)
COMPLEX_III_GENES = [
    "UQCRC1", "UQCRC2", "UQCRFS1", "UQCRH", "UQCRQ",
    "UQCRB", "UQCR10", "UQCR11",
    "BCS1L", "TTC19", "UQCC1", "UQCC2", "UQCC3",
    "COQ2", "COQ3", "COQ4", "COQ5", "COQ6", "COQ7", "COQ8A", "COQ8B", "COQ9", "COQ10A", "COQ10B",
]

# Complex IV (Cytochrome c oxidase)
COMPLEX_IV_GENES = [
    "COX4I1", "COX4I2", "COX5A", "COX5B", "COX6A1", "COX6A2", "COX6B1", "COX6B2",
    "COX6C", "COX7A1", "COX7A2", "COX7A2L", "COX7B", "COX7B2", "COX7C", "COX8A",
    "COX10", "COX11", "COX14", "COX15", "COX16", "COX17", "COX18", "COX19", "COX20",
    "COA3", "COA4", "COA5", "COA6", "COA7", "COA8",
    "SURF1", "SURF2", "SCO1", "SCO2", "FASTKD2", "PET100", "PET117",
]

# Complex V (ATP synthase)
COMPLEX_V_GENES = [
    "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E",
    "ATP5PB", "ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5MD", "ATP5ME", "ATP5MF", "ATP5MG",
    "ATP5PD", "ATP5PF", "ATP5PO",
    "ATPAF1", "ATPAF2", "TMEM70",
]

# ミトコンドリア病関連遺伝子（臨床的に重要）
DISEASE_GENES = [
    # Leigh症候群
    "SURF1", "NDUFS1", "NDUFS2", "NDUFS4", "NDUFS7", "NDUFS8", "NDUFV1", "NDUFV2",
    "SDHA", "BCS1L", "COX10", "COX15", "PDHA1", "PDHB", "DLAT", "DLD",
    # MELAS (Mitochondrial Encephalomyopathy, Lactic Acidosis, and Stroke-like episodes)
    "POLG", "POLG2",
    # Kearns-Sayre症候群
    "TYMP", "RRM2B",
    # 進行性外眼筋麻痺 (CPEO)
    "POLG", "TWNK", "RRM2B", "MGME1", "DNA2",
    # ミトコンドリア筋症
    "LRPPRC", "TACO1", "MTO1", "GTPBP3",
    # Barth症候群
    "TAZ",
    # 光学神経萎縮
    "OPA1", "OPA3", "AFG3L2", "SPG7",
    # MERRF (Myoclonic Epilepsy with Ragged Red Fibers)
    # tRNA関連（mtDNAコード）
    # Pearson症候群、Alpers症候群
    "POLG", "TWNK",
    # その他重要な疾患遺伝子
    "FXN",  # Friedreich ataxia
    "SLC25A4", "SLC25A3",  # ANT1, APC (adenine nucleotide translocator)
    "CLPB", "CLPP", "CLPX",  # Protein quality control
]

# ミトコンドリア代謝関連遺伝子
METABOLISM_GENES = [
    # TCAサイクル
    "CS", "ACO2", "IDH2", "IDH3A", "IDH3B", "IDH3G", "OGDH", "DLST", "SUCLA2", "SUCLG1",
    "SUCLG2", "SDHA", "SDHB", "SDHC", "SDHD", "FH", "MDH2",
    # ピルビン酸脱水素酵素複合体
    "PDHA1", "PDHA2", "PDHB", "DLAT", "DLD", "PDHX",
    # ピルビン酸代謝
    "PC", "LDHB", "ME2", "ME3",
    # 脂肪酸β酸化
    "CPT1A", "CPT1B", "CPT1C", "CPT2", "SLC25A20",
    "ACADVL", "ACADM", "ACADS", "ACADL", "ACADSB", "ACAD8", "ACAD9", "ACAD10", "ACAD11",
    "HADHA", "HADHB", "HADH",
    "ACAA2", "ACAT1",
    # アミノ酸代謝
    "BCKDHA", "BCKDHB", "DBT", "DLD",  # 分岐鎖アミノ酸
    "GLUD1", "GLUD2", "GOT2",  # グルタミン酸
    "ALDH4A1", "PRODH",  # プロリン
    "MCCC1", "MCCC2",  # ロイシン
    # ヌクレオチド代謝
    "DHODH", "UMPS",
    # ヘム合成
    "ALAS1", "ALAS2", "FECH",
    # 鉄-硫黄クラスター合成
    "NFS1", "ISCU", "FXN", "LYRM4", "IBA57", "ISCA1", "ISCA2", "NFU1", "BOLA3",
]

# mtDNAコード遺伝子（13個のタンパク質コード遺伝子）
MTDNA_GENES = [
    "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",  # Complex I
    "MT-CYB",  # Complex III
    "MT-CO1", "MT-CO2", "MT-CO3",  # Complex IV
    "MT-ATP6", "MT-ATP8",  # Complex V
]

# mtDNA tRNA遺伝子
MTDNA_TRNA_GENES = [
    "MT-TA", "MT-TC", "MT-TD", "MT-TE", "MT-TF", "MT-TG", "MT-TH", "MT-TI", "MT-TK",
    "MT-TL1", "MT-TL2", "MT-TM", "MT-TN", "MT-TP", "MT-TQ", "MT-TR", "MT-TS1", "MT-TS2",
    "MT-TT", "MT-TV", "MT-TW", "MT-TY",
]

# mtDNA rRNA遺伝子
MTDNA_RRNA_GENES = [
    "MT-RNR1", "MT-RNR2",
]


def load_mitocarta_genes():
    """MitoCarta 3.0遺伝子リストを読み込む"""
    genes = set()
    if MITOCARTA_FILE.exists():
        with open(MITOCARTA_FILE, 'r') as f:
            for line in f:
                gene = line.strip()
                if gene and not gene.startswith('#'):
                    genes.add(gene)
    return genes


def create_gene_lists():
    """各カテゴリの遺伝子リストを作成"""

    print("ミトコンドリア関連遺伝子リストを作成中...")

    # MitoCarta 3.0読み込み
    mitocarta_genes = load_mitocarta_genes()
    print(f"  MitoCarta 3.0: {len(mitocarta_genes)} 遺伝子")

    # OXPHOSリスト作成
    oxphos_genes = set(
        COMPLEX_I_GENES + COMPLEX_II_GENES + COMPLEX_III_GENES +
        COMPLEX_IV_GENES + COMPLEX_V_GENES
    )
    print(f"  OXPHOS: {len(oxphos_genes)} 遺伝子")

    # 疾患関連リスト作成
    disease_genes = set(DISEASE_GENES)
    print(f"  ミトコンドリア病: {len(disease_genes)} 遺伝子")

    # 代謝関連リスト作成
    metabolism_genes = set(METABOLISM_GENES)
    print(f"  代謝: {len(metabolism_genes)} 遺伝子")

    # mtDNA遺伝子
    mtdna_genes = set(MTDNA_GENES + MTDNA_TRNA_GENES + MTDNA_RRNA_GENES)
    print(f"  mtDNA: {len(mtdna_genes)} 遺伝子")

    # 全ミトコンドリア関連遺伝子（統合）
    all_mito_genes = (
        mitocarta_genes | oxphos_genes | disease_genes | metabolism_genes | mtdna_genes
    )
    print(f"  統合合計: {len(all_mito_genes)} 遺伝子")

    # ファイルに保存
    output_files = {
        "mitochondrial_genes_all.txt": sorted(all_mito_genes),
        "mitochondrial_genes_oxphos.txt": sorted(oxphos_genes),
        "mitochondrial_genes_disease.txt": sorted(disease_genes),
        "mitochondrial_genes_metabolism.txt": sorted(metabolism_genes),
        "mitochondrial_genes_mtdna.txt": sorted(mtdna_genes),
    }

    for filename, genes in output_files.items():
        filepath = DB_DIR / filename
        with open(filepath, 'w') as f:
            f.write("# Mitochondrial gene list\n")
            f.write(f"# Total: {len(genes)} genes\n")
            f.write("# Generated by create_mitochondrial_gene_lists.py\n")
            f.write("#\n")
            for gene in genes:
                f.write(f"{gene}\n")
        print(f"  作成: {filepath}")

    # サマリー出力
    summary_file = DB_DIR / "mitochondrial_genes_summary.txt"
    with open(summary_file, 'w') as f:
        f.write("# ミトコンドリア関連遺伝子リスト サマリー\n")
        f.write(f"# 作成日時: {os.popen('date').read().strip()}\n")
        f.write("#\n")
        f.write(f"MitoCarta 3.0遺伝子数: {len(mitocarta_genes)}\n")
        f.write(f"OXPHOS関連遺伝子数: {len(oxphos_genes)}\n")
        f.write(f"ミトコンドリア病関連遺伝子数: {len(disease_genes)}\n")
        f.write(f"代謝関連遺伝子数: {len(metabolism_genes)}\n")
        f.write(f"mtDNA遺伝子数: {len(mtdna_genes)}\n")
        f.write(f"統合合計: {len(all_mito_genes)}\n")
        f.write("#\n")
        f.write("出力ファイル:\n")
        for filename in output_files.keys():
            f.write(f"  - {filename}\n")

    print(f"\nサマリー: {summary_file}")
    print("\n完了!")


if __name__ == "__main__":
    create_gene_lists()
