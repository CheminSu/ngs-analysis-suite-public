#!/usr/bin/env python3
"""
Filter VEP annotation TSV for bone-related genes with AF<0.01 or NA
"""

import sys
import csv

# Comprehensive list of bone-related genes including TMEM53
BONE_GENES = {
    # Core bone formation and mineralization
    'COL1A1', 'COL1A2', 'COL2A1', 'COL10A1', 'COL11A1', 'COL11A2',
    'RUNX2', 'SP7', 'OSX', 'BGLAP', 'ALPL', 'SPP1', 'IBSP', 'DMP1', 'DSPP', 'PHEX',

    # Osteoblast/osteoclast regulation
    'RANKL', 'TNFSF11', 'TNFRSF11A', 'TNFRSF11B', 'OPG', 'SOST', 'LRP5', 'LRP6',
    'WNT1', 'WNT3A', 'WNT5A', 'WNT10B', 'DKK1', 'CTSK', 'ACP5', 'CALCR',

    # Bone development and growth
    'PTH', 'PTH1R', 'PTHLH', 'FGFR1', 'FGFR2', 'FGFR3', 'FGF23', 'SHOX', 'SOX9',
    'IHH', 'PTCH1', 'GNAS', 'PEX7', 'NPPC', 'NPR2', 'NPR3',

    # Skeletal dysplasias and bone disorders
    'COMP', 'MATN3', 'SLC26A2', 'PAPSS2', 'TRIP11', 'SBDS', 'RMRP', 'POP1',
    'IFITM5', 'CRTAP', 'LEPRE1', 'P3H1', 'PPIB', 'CYCLOPHILIN_B', 'SERPINH1',
    'SERPINF1', 'PEDF', 'BMP1', 'PLOD2', 'FKBP10', 'WNT1', 'TMEM38B',

    # Osteogenesis imperfecta and related
    'PLS3', 'CREB3L1', 'MBTPS2', 'SP7', 'MEPE', 'FAM46A', 'KDELR2', 'CCDC134',

    # Calcium/phosphate metabolism
    'VDR', 'CYP27B1', 'CYP24A1', 'SLC34A1', 'SLC34A3', 'CASR', 'PHEX', 'ENPP1',
    'CLCN7', 'OSTM1', 'TCIRG1', 'PLEKHM1', 'SNX10', 'CA2',

    # Bone density and remodeling
    'LRP4', 'LRP5', 'LRP6', 'ZBTB40', 'EN1', 'FAM20C', 'PLS3', 'WNT16',
    'AMER1', 'AXIN1', 'AXIN2',

    # Craniofacial and skeletal development
    'MSX1', 'MSX2', 'TWIST1', 'TCOF1', 'POLR1C', 'POLR1D', 'ALX4', 'ALX3',
    'EFNB1', 'FGFR1', 'FGFR2', 'ERF', 'TCF12', 'RECQL4', 'ROR2',

    # Chondrodysplasias
    'ACAN', 'TRPV4', 'SLC26A2', 'DTDST', 'PAPSS2', 'CHST3', 'CANT1', 'SLC35D1',
    'IMPAD1', 'XYLT1', 'B3GALT6', 'B3GAT3', 'B4GALT7', 'CHSY1',

    # Sclerosing bone disorders
    'SOST', 'LRP5', 'LRP4', 'ANKH', 'ANK', 'ENPEP', 'LEMD3', 'MAN1', 'TGFB1',

    # TMEM53 - nuclear envelope protein affecting bone density
    'TMEM53',

    # Additional important bone genes
    'GDF5', 'BMP2', 'BMP4', 'BMP7', 'BMPR1A', 'BMPR1B', 'BMPR2', 'SMAD1', 'SMAD4',
    'NOGGIN', 'NOG', 'GREM1', 'NOTCH1', 'NOTCH2', 'JAG1', 'DLL3', 'HES1',
    'AMER1', 'FAM111A', 'PBX1', 'SHOX2', 'HOXD13', 'HOXA11', 'HOXA13',
    'FLNB', 'FLNA', 'MED12', 'XYLT2', 'EXT1', 'EXT2', 'GPC3', 'GPC6',
    'LIFR', 'IL6ST', 'STAT3', 'PTPN11', 'SOS1', 'RAF1', 'BRAF',
    'NSDHL', 'EBP', 'SC5D', 'DHCR7', 'DHCR24',
    'P4HB', 'PLOD1', 'PLOD3', 'PCOLCE', 'ADAMTS2', 'ADAMTS10', 'ADAMTS17',
    'SEC24D', 'GORAB', 'PCYT1A', 'TBX15', 'NSD1', 'SRCAP', 'HDAC8',
    'KMT2D', 'KDM6A', 'CREBBP', 'EP300', 'CHD7', 'SATB2',
    'ESCO2', 'NIPBL', 'SMC1A', 'SMC3', 'RAD21', 'HDAC8',
    'EVC', 'EVC2', 'IFT80', 'IFT122', 'IFT140', 'IFT172', 'WDR19', 'WDR34', 'WDR35',
    'DYNC2H1', 'DYNC2LI1', 'TCTEX1D2', 'WDR60',
    'NEK1', 'CSPP1', 'IFT43', 'KIAA0586', 'C2CD3', 'TMEM107', 'TMEM216', 'TMEM231',
}

def parse_af_value(af_str):
    """Parse allele frequency value, return None if NA or empty"""
    if not af_str or af_str == '' or af_str == 'NA' or af_str == '.':
        return None
    try:
        return float(af_str)
    except ValueError:
        return None

def main():
    input_file = '/home/user/NGS/results/annotation/20251107.research.tsv'
    output_file = '/home/user/NGS/results/annotation/20251107.research.bone_genes.tsv'

    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        reader = csv.DictReader(infile, delimiter='\t')
        writer = csv.DictWriter(outfile, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()

        variants_kept = 0
        variants_total = 0

        for row in reader:
            variants_total += 1

            # Check if gene is in bone gene list
            gene_symbol = row.get('SYMBOL', '')
            if gene_symbol not in BONE_GENES:
                continue

            # Check AF filters - multiple AF columns to check
            af_columns = [
                'gnomADe_AF', 'gnomADg_AF', 'AF',
                'gnomADe_AFR_AF', 'gnomADe_AMR_AF', 'gnomADe_ASJ_AF',
                'gnomADe_EAS_AF', 'gnomADe_FIN_AF', 'gnomADe_NFE_AF', 'gnomADe_SAS_AF',
                'gnomADg_AFR_AF', 'gnomADg_AMR_AF', 'gnomADg_ASJ_AF',
                'gnomADg_EAS_AF', 'gnomADg_FIN_AF', 'gnomADg_NFE_AF', 'gnomADg_SAS_AF',
                'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF', 'MAX_AF'
            ]

            # Get all AF values
            af_values = []
            for col in af_columns:
                af = parse_af_value(row.get(col, ''))
                if af is not None:
                    af_values.append(af)

            # Keep if: all AFs are NA (no values) OR all present AFs are < 0.01
            if len(af_values) == 0:  # All NA
                keep = True
            else:
                # Keep only if ALL non-NA frequencies are < 0.01
                keep = all(af < 0.01 for af in af_values)

            if keep:
                writer.writerow(row)
                variants_kept += 1
                if variants_kept % 100 == 0:
                    print(f"Processing: {variants_kept} variants kept from {variants_total} total...", file=sys.stderr)

    print(f"\nFiltering complete!", file=sys.stderr)
    print(f"Total variants processed: {variants_total}", file=sys.stderr)
    print(f"Bone gene variants with AF<0.01 or NA: {variants_kept}", file=sys.stderr)
    print(f"Output written to: {output_file}", file=sys.stderr)

if __name__ == '__main__':
    main()
