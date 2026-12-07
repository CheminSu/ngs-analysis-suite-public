#!/usr/bin/env python3
"""
SV/CNV TSVファイルをIGV互換形式に変換
出力形式: VCF, BED, SEG
"""

import sys
import argparse
from datetime import datetime

def tsv_to_vcf(tsv_file, vcf_file, sample_name="SAMPLE"):
    """TSVをVCF形式に変換"""
    with open(tsv_file, 'r') as f_in, open(vcf_file, 'w') as f_out:
        # VCFヘッダー
        f_out.write("##fileformat=VCFv4.2\n")
        f_out.write(f"##fileDate={datetime.now().strftime('%Y%m%d')}\n")
        f_out.write("##source=SV_CNV_PathogenicityAnalysis\n")
        f_out.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
        f_out.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">\n')
        f_out.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">\n')
        f_out.write('##INFO=<ID=PATHOGENICITY,Number=1,Type=String,Description="Pathogenicity classification">\n')
        f_out.write('##INFO=<ID=SCORE,Number=1,Type=Integer,Description="Pathogenicity score">\n')
        f_out.write('##INFO=<ID=EVIDENCE,Number=1,Type=String,Description="Evidence for pathogenicity">\n')
        f_out.write('##ALT=<ID=DEL,Description="Deletion">\n')
        f_out.write('##ALT=<ID=DUP,Description="Duplication">\n')
        f_out.write('##ALT=<ID=INS,Description="Insertion">\n')
        f_out.write('##ALT=<ID=INV,Description="Inversion">\n')
        f_out.write('##ALT=<ID=BND,Description="Breakend">\n')
        f_out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f_out.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n")

        # データ行を処理
        header = f_in.readline().strip().split('\t')
        for line_num, line in enumerate(f_in, start=2):
            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            var_type, chrom, pos, end, sv_type, size, filter_val, pathogenicity, score, evidence = fields[:10]

            # VCF形式に変換
            chrom = chrom.replace('chr', '')  # IGVは'chr'なしでも動作
            chrom = 'chr' + chrom  # IGVには'chr'付きの方が標準的
            variant_id = f"{var_type}_{line_num}"
            ref = "N"
            alt = f"<{sv_type}>"
            qual = "."
            filter_field = "PASS" if filter_val == "." else filter_val

            # INFOフィールド
            svlen = int(size)
            if sv_type == "DEL":
                svlen = -abs(svlen)

            info_parts = [
                f"SVTYPE={sv_type}",
                f"SVLEN={svlen}",
                f"END={end}",
                f"PATHOGENICITY={pathogenicity}",
                f"SCORE={score}",
                f"EVIDENCE={evidence.replace(' ', '_').replace(';', ',')}"
            ]
            info = ";".join(info_parts)

            format_field = "GT"
            genotype = "0/1"  # ヘテロ接合を仮定

            vcf_line = f"{chrom}\t{pos}\t{variant_id}\t{ref}\t{alt}\t{qual}\t{filter_field}\t{info}\t{format_field}\t{genotype}\n"
            f_out.write(vcf_line)

def tsv_to_bed(tsv_file, bed_file):
    """TSVをBED形式に変換"""
    with open(tsv_file, 'r') as f_in, open(bed_file, 'w') as f_out:
        # BEDヘッダー (オプション)
        f_out.write("#chrom\tstart\tend\tname\tscore\tstrand\tthickStart\tthickEnd\titemRgb\n")

        # データ行を処理
        header = f_in.readline().strip().split('\t')
        for line_num, line in enumerate(f_in, start=2):
            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            var_type, chrom, pos, end, sv_type, size, filter_val, pathogenicity, score, evidence = fields[:10]

            # BED形式 (0-based, half-open)
            start = int(pos) - 1  # VCFは1-based、BEDは0-based
            end_pos = int(end)

            # 名前フィールド
            name = f"{sv_type}_{pathogenicity}_{line_num}"

            # スコア (0-1000)
            bed_score = min(int(score) * 200, 1000)

            # 色設定 (RGB)
            if pathogenicity == "LIKELY_PATHOGENIC":
                color = "255,0,0"  # 赤
            elif pathogenicity == "UNCERTAIN":
                color = "255,165,0"  # オレンジ
            else:
                color = "0,0,255"  # 青

            # DELとDUPで色を変える
            if sv_type == "DEL":
                color = "200,0,0"  # 暗い赤
            elif sv_type == "DUP":
                color = "0,0,200"  # 暗い青

            bed_line = f"{chrom}\t{start}\t{end_pos}\t{name}\t{bed_score}\t.\t{start}\t{end_pos}\t{color}\n"
            f_out.write(bed_line)

def tsv_to_seg(tsv_file, seg_file, sample_name="SAMPLE"):
    """TSVをSEG形式に変換 (CNV専用)"""
    with open(tsv_file, 'r') as f_in, open(seg_file, 'w') as f_out:
        # SEGヘッダー
        f_out.write("ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean\n")

        # データ行を処理
        header = f_in.readline().strip().split('\t')
        for line_num, line in enumerate(f_in, start=2):
            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            var_type, chrom, pos, end, sv_type, size, filter_val, pathogenicity, score, evidence = fields[:10]

            # CNVのみをSEGに出力
            if var_type != "CNV":
                continue

            # SEG形式
            start = int(pos)
            end_pos = int(end)
            num_markers = max(1, (end_pos - start) // 1000)  # 仮のマーカー数

            # seg.mean: DELは負、DUPは正
            if sv_type == "DEL":
                seg_mean = -1.0
            elif sv_type == "DUP":
                seg_mean = 1.0
            else:
                seg_mean = 0.0

            seg_line = f"{sample_name}\t{chrom}\t{start}\t{end_pos}\t{num_markers}\t{seg_mean:.4f}\n"
            f_out.write(seg_line)

def main():
    parser = argparse.ArgumentParser(description='Convert SV/CNV TSV to IGV-compatible formats')
    parser.add_argument('tsv_file', help='Input TSV file')
    parser.add_argument('--output-prefix', '-o', default=None, help='Output file prefix (default: same as input)')
    parser.add_argument('--sample-name', '-s', default='SAMPLE', help='Sample name for VCF/SEG (default: SAMPLE)')
    parser.add_argument('--vcf', action='store_true', help='Generate VCF format')
    parser.add_argument('--bed', action='store_true', help='Generate BED format')
    parser.add_argument('--seg', action='store_true', help='Generate SEG format (CNV only)')
    parser.add_argument('--all', action='store_true', help='Generate all formats')

    args = parser.parse_args()

    # 出力プレフィックス
    if args.output_prefix is None:
        args.output_prefix = args.tsv_file.replace('.tsv', '')

    # フォーマット指定がない場合は全て生成
    if not (args.vcf or args.bed or args.seg or args.all):
        args.all = True

    # VCF生成
    if args.vcf or args.all:
        vcf_file = f"{args.output_prefix}.vcf"
        print(f"Converting to VCF: {vcf_file}")
        tsv_to_vcf(args.tsv_file, vcf_file, args.sample_name)
        print(f"  ✓ VCF created: {vcf_file}")

    # BED生成
    if args.bed or args.all:
        bed_file = f"{args.output_prefix}.bed"
        print(f"Converting to BED: {bed_file}")
        tsv_to_bed(args.tsv_file, bed_file)
        print(f"  ✓ BED created: {bed_file}")

    # SEG生成
    if args.seg or args.all:
        seg_file = f"{args.output_prefix}.seg"
        print(f"Converting to SEG: {seg_file}")
        tsv_to_seg(args.tsv_file, seg_file, args.sample_name)
        print(f"  ✓ SEG created: {seg_file}")

    print("\nIGVでの使い方:")
    print("  1. IGVを起動")
    print("  2. File > Load from File で上記のファイルを読み込み")
    print("  3. VCF: 構造バリアントとして表示")
    print("  4. BED: カラーコード付き領域として表示")
    print("  5. SEG: CNVコピー数プロファイルとして表示")

if __name__ == "__main__":
    main()
