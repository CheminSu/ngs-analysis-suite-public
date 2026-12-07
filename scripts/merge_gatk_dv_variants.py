#!/usr/bin/env python3
"""
GATK + DeepVariant 統合バリアントリスト生成スクリプト

入力: GATK VCF + DeepVariant VCF (VEPアノテーション済み or AF filtered)
出力: 統合Excel/TSVファイル（CALLER列: GATK_ONLY / DV_ONLY / BOTH）

使い方:
    python3 merge_gatk_dv_variants.py \
        --dv-vcf joint_dv_af_filtered.vcf.gz \
        --gatk-vcf joint_gatk_af_filtered.vcf.gz \
        --output-dir /path/to/output \
        --sample-id SAMPLE01
"""

import argparse
import gzip
import os
import sys
from collections import defaultdict

try:
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False


def parse_vcf_variants(vcf_path, caller_name):
    """VCFからバリアント情報を辞書で返す。キー = (CHROM, POS, REF, ALT)"""
    variants = {}
    open_func = gzip.open if vcf_path.endswith('.gz') else open

    with open_func(vcf_path, 'rt') as f:
        header_cols = []
        sample_col_idx = 9  # default

        for line in f:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                header_cols = line.strip().split('\t')
                continue

            cols = line.strip().split('\t')
            if len(cols) < 10:
                continue

            chrom = cols[0]
            pos = cols[1]
            ref = cols[3]
            alt_field = cols[4]
            qual = cols[5]
            filt = cols[6]
            info = cols[7]
            fmt = cols[8]
            sample_data = cols[9] if len(cols) > 9 else '.'

            # 複数ALTの場合は分割
            for alt in alt_field.split(','):
                key = (chrom, pos, ref, alt)

                # GT, DP, GQ等をパース
                fmt_fields = fmt.split(':')
                sample_fields = sample_data.split(':')
                fmt_dict = dict(zip(fmt_fields, sample_fields))

                gt = fmt_dict.get('GT', '.')
                dp = fmt_dict.get('DP', '.')
                gq = fmt_dict.get('GQ', '.')
                ad = fmt_dict.get('AD', '.')

                # INFOフィールドからアノテーション情報を抽出
                info_dict = {}
                for field in info.split(';'):
                    if '=' in field:
                        k, v = field.split('=', 1)
                        info_dict[k] = v
                    else:
                        info_dict[field] = True

                # CSQ (VEP) があればパース
                csq = info_dict.get('CSQ', '')
                gene = ''
                consequence = ''
                hgvsc = ''
                hgvsp = ''
                clinvar_clnsig = ''
                gnomad_af = ''
                revel = ''
                cadd = ''
                spliceai = ''
                alphamissense = ''

                if csq:
                    # 最初のトランスクリプトだけ取得
                    first_csq = csq.split(',')[0]
                    csq_fields = first_csq.split('|')
                    if len(csq_fields) > 3:
                        gene = csq_fields[3] if len(csq_fields) > 3 else ''
                        consequence = csq_fields[1] if len(csq_fields) > 1 else ''
                        hgvsc = csq_fields[10] if len(csq_fields) > 10 else ''
                        hgvsp = csq_fields[11] if len(csq_fields) > 11 else ''

                variants[key] = {
                    'chrom': chrom,
                    'pos': pos,
                    'ref': ref,
                    'alt': alt,
                    'qual': qual,
                    'filter': filt,
                    'gt': gt,
                    'dp': dp,
                    'gq': gq,
                    'ad': ad,
                    'gene': gene,
                    'consequence': consequence,
                    'hgvsc': hgvsc,
                    'hgvsp': hgvsp,
                    'info': info,
                    'caller': caller_name,
                    f'{caller_name}_qual': qual,
                    f'{caller_name}_filter': filt,
                    f'{caller_name}_gt': gt,
                    f'{caller_name}_dp': dp,
                    f'{caller_name}_gq': gq,
                }

    return variants


def merge_variants(dv_variants, gatk_variants):
    """2つのcallerの結果をマージ"""
    merged = []

    all_keys = set(dv_variants.keys()) | set(gatk_variants.keys())
    both_keys = set(dv_variants.keys()) & set(gatk_variants.keys())
    dv_only_keys = set(dv_variants.keys()) - set(gatk_variants.keys())
    gatk_only_keys = set(gatk_variants.keys()) - set(dv_variants.keys())

    print(f"  DeepVariant variants:  {len(dv_variants):,}", file=sys.stderr)
    print(f"  GATK variants:        {len(gatk_variants):,}", file=sys.stderr)
    print(f"  Shared (BOTH):        {len(both_keys):,}", file=sys.stderr)
    print(f"  DV only:              {len(dv_only_keys):,}", file=sys.stderr)
    print(f"  GATK only:            {len(gatk_only_keys):,}", file=sys.stderr)
    print(f"  Total unique:         {len(all_keys):,}", file=sys.stderr)

    # BOTH
    for key in both_keys:
        dv = dv_variants[key]
        gatk = gatk_variants[key]
        row = {
            'chrom': dv['chrom'],
            'pos': dv['pos'],
            'ref': dv['ref'],
            'alt': dv['alt'],
            'caller': 'BOTH',
            'gene': dv['gene'] or gatk['gene'],
            'consequence': dv['consequence'] or gatk['consequence'],
            'hgvsc': dv['hgvsc'] or gatk['hgvsc'],
            'hgvsp': dv['hgvsp'] or gatk['hgvsp'],
            'dv_qual': dv['qual'],
            'dv_filter': dv['filter'],
            'dv_gt': dv['gt'],
            'dv_dp': dv['dp'],
            'dv_gq': dv['gq'],
            'gatk_qual': gatk['qual'],
            'gatk_filter': gatk['filter'],
            'gatk_gt': gatk['gt'],
            'gatk_dp': gatk['dp'],
            'gatk_gq': gatk['gq'],
            'info': dv['info'],
        }
        merged.append(row)

    # DV only
    for key in dv_only_keys:
        dv = dv_variants[key]
        row = {
            'chrom': dv['chrom'],
            'pos': dv['pos'],
            'ref': dv['ref'],
            'alt': dv['alt'],
            'caller': 'DV_ONLY',
            'gene': dv['gene'],
            'consequence': dv['consequence'],
            'hgvsc': dv['hgvsc'],
            'hgvsp': dv['hgvsp'],
            'dv_qual': dv['qual'],
            'dv_filter': dv['filter'],
            'dv_gt': dv['gt'],
            'dv_dp': dv['dp'],
            'dv_gq': dv['gq'],
            'gatk_qual': '.',
            'gatk_filter': '.',
            'gatk_gt': '.',
            'gatk_dp': '.',
            'gatk_gq': '.',
            'info': dv['info'],
        }
        merged.append(row)

    # GATK only
    for key in gatk_only_keys:
        gatk = gatk_variants[key]
        row = {
            'chrom': gatk['chrom'],
            'pos': gatk['pos'],
            'ref': gatk['ref'],
            'alt': gatk['alt'],
            'caller': 'GATK_ONLY',
            'gene': gatk['gene'],
            'consequence': gatk['consequence'],
            'hgvsc': gatk['hgvsc'],
            'hgvsp': gatk['hgvsp'],
            'dv_qual': '.',
            'dv_filter': '.',
            'dv_gt': '.',
            'dv_dp': '.',
            'dv_gq': '.',
            'gatk_qual': gatk['qual'],
            'gatk_filter': gatk['filter'],
            'gatk_gt': gatk['gt'],
            'gatk_dp': gatk['dp'],
            'gatk_gq': gatk['gq'],
            'info': gatk['info'],
        }
        merged.append(row)

    # ソート: chrom (自然順) → pos (数値)
    chrom_order = {f'chr{i}': i for i in range(1, 23)}
    chrom_order['chrX'] = 23
    chrom_order['chrY'] = 24
    chrom_order['chrM'] = 25

    merged.sort(key=lambda x: (
        chrom_order.get(x['chrom'], 99),
        int(x['pos'])
    ))

    return merged


def write_tsv(merged, output_path):
    """TSV出力"""
    columns = [
        'chrom', 'pos', 'ref', 'alt', 'caller', 'gene', 'consequence',
        'hgvsc', 'hgvsp',
        'dv_qual', 'dv_filter', 'dv_gt', 'dv_dp', 'dv_gq',
        'gatk_qual', 'gatk_filter', 'gatk_gt', 'gatk_dp', 'gatk_gq',
    ]

    with open(output_path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in merged:
            f.write('\t'.join(str(row.get(c, '.')) for c in columns) + '\n')

    print(f"  TSV written: {output_path} ({len(merged):,} variants)", file=sys.stderr)


def write_excel(merged, output_path, sample_id):
    """Excel出力（openpyxl使用）"""
    if not HAS_OPENPYXL:
        print("  WARNING: openpyxl not available, skipping Excel output", file=sys.stderr)
        return

    wb = openpyxl.Workbook()

    # ── Summary sheet ──
    ws_summary = wb.active
    ws_summary.title = "Summary"
    ws_summary.append(["GATK + DeepVariant 統合バリアントリスト"])
    ws_summary.append(["Sample", sample_id])
    ws_summary.append([])

    n_both = sum(1 for r in merged if r['caller'] == 'BOTH')
    n_dv = sum(1 for r in merged if r['caller'] == 'DV_ONLY')
    n_gatk = sum(1 for r in merged if r['caller'] == 'GATK_ONLY')

    ws_summary.append(["Category", "Count", "Percentage"])
    ws_summary.append(["BOTH (concordant)", n_both, f"{100*n_both/len(merged):.1f}%" if merged else "0%"])
    ws_summary.append(["DeepVariant only", n_dv, f"{100*n_dv/len(merged):.1f}%" if merged else "0%"])
    ws_summary.append(["GATK only", n_gatk, f"{100*n_gatk/len(merged):.1f}%" if merged else "0%"])
    ws_summary.append(["Total unique", len(merged), "100%"])
    ws_summary.append([])
    ws_summary.append(["Note: BOTHはGATKとDeepVariant両方で検出されたバリアント（高信頼性）"])
    ws_summary.append(["DV_ONLYはDeepVariantのみ、GATK_ONLYはGATKのみで検出"])

    # スタイリング
    title_font = Font(bold=True, size=14)
    header_font = Font(bold=True, color="FFFFFF")
    header_fill = PatternFill(start_color="2C3E50", end_color="2C3E50", fill_type="solid")
    both_fill = PatternFill(start_color="D5F5E3", end_color="D5F5E3", fill_type="solid")
    dv_fill = PatternFill(start_color="D6EAF8", end_color="D6EAF8", fill_type="solid")
    gatk_fill = PatternFill(start_color="F5EEF8", end_color="F5EEF8", fill_type="solid")

    ws_summary['A1'].font = title_font
    for cell in ws_summary[4]:
        cell.font = header_font
        cell.fill = header_fill

    # ── All variants sheet ──
    columns = [
        ('CHROM', 'chrom'), ('POS', 'pos'), ('REF', 'ref'), ('ALT', 'alt'),
        ('CALLER', 'caller'), ('Gene', 'gene'), ('Consequence', 'consequence'),
        ('HGVSc', 'hgvsc'), ('HGVSp', 'hgvsp'),
        ('DV_QUAL', 'dv_qual'), ('DV_FILTER', 'dv_filter'),
        ('DV_GT', 'dv_gt'), ('DV_DP', 'dv_dp'), ('DV_GQ', 'dv_gq'),
        ('GATK_QUAL', 'gatk_qual'), ('GATK_FILTER', 'gatk_filter'),
        ('GATK_GT', 'gatk_gt'), ('GATK_DP', 'gatk_dp'), ('GATK_GQ', 'gatk_gq'),
    ]

    ws_all = wb.create_sheet("All_Variants")
    ws_all.append([c[0] for c in columns])
    for cell in ws_all[1]:
        cell.font = header_font
        cell.fill = header_fill

    for i, row in enumerate(merged, 2):
        for j, (_, key) in enumerate(columns, 1):
            val = row.get(key, '.')
            ws_all.cell(row=i, column=j, value=val)

        # Caller列に応じた色付け
        caller = row.get('caller', '')
        if caller == 'BOTH':
            ws_all.cell(row=i, column=5).fill = both_fill
        elif caller == 'DV_ONLY':
            ws_all.cell(row=i, column=5).fill = dv_fill
        elif caller == 'GATK_ONLY':
            ws_all.cell(row=i, column=5).fill = gatk_fill

    # Auto-filter
    ws_all.auto_filter.ref = f"A1:S{len(merged)+1}"

    # ── BOTH only sheet ──
    ws_both = wb.create_sheet("Concordant_BOTH")
    ws_both.append([c[0] for c in columns])
    for cell in ws_both[1]:
        cell.font = header_font
        cell.fill = header_fill
    row_num = 2
    for row in merged:
        if row['caller'] == 'BOTH':
            for j, (_, key) in enumerate(columns, 1):
                ws_both.cell(row=row_num, column=j, value=row.get(key, '.'))
            ws_both.cell(row=row_num, column=5).fill = both_fill
            row_num += 1

    # ── DV only sheet ──
    ws_dv = wb.create_sheet("DV_Only")
    ws_dv.append([c[0] for c in columns])
    for cell in ws_dv[1]:
        cell.font = header_font
        cell.fill = header_fill
    row_num = 2
    for row in merged:
        if row['caller'] == 'DV_ONLY':
            for j, (_, key) in enumerate(columns, 1):
                ws_dv.cell(row=row_num, column=j, value=row.get(key, '.'))
            ws_dv.cell(row=row_num, column=5).fill = dv_fill
            row_num += 1

    # ── GATK only sheet ──
    ws_gatk = wb.create_sheet("GATK_Only")
    ws_gatk.append([c[0] for c in columns])
    for cell in ws_gatk[1]:
        cell.font = header_font
        cell.fill = header_fill
    row_num = 2
    for row in merged:
        if row['caller'] == 'GATK_ONLY':
            for j, (_, key) in enumerate(columns, 1):
                ws_gatk.cell(row=row_num, column=j, value=row.get(key, '.'))
            ws_gatk.cell(row=row_num, column=5).fill = gatk_fill
            row_num += 1

    # 列幅調整
    for ws in [ws_all, ws_both, ws_dv, ws_gatk]:
        ws.column_dimensions['A'].width = 8
        ws.column_dimensions['B'].width = 12
        ws.column_dimensions['C'].width = 8
        ws.column_dimensions['D'].width = 8
        ws.column_dimensions['E'].width = 12
        ws.column_dimensions['F'].width = 14
        ws.column_dimensions['G'].width = 25
        ws.column_dimensions['H'].width = 22
        ws.column_dimensions['I'].width = 22
        ws.freeze_panes = 'A2'

    wb.save(output_path)
    print(f"  Excel written: {output_path}", file=sys.stderr)


def write_merged_vcf(merged, output_path, sample_id, dv_vcf_path, gatk_vcf_path):
    """統合VCFを出力（CALLER_INFOタグ付き）"""
    open_func = gzip.open if output_path.endswith('.gz') else open

    with open_func(output_path, 'wt') as out:
        # ヘッダー
        out.write('##fileformat=VCFv4.2\n')
        out.write(f'##source=merge_gatk_dv_variants.py\n')
        out.write(f'##DeepVariantVCF={dv_vcf_path}\n')
        out.write(f'##GATK_VCF={gatk_vcf_path}\n')
        out.write('##INFO=<ID=CALLER,Number=1,Type=String,Description="Variant caller: BOTH, DV_ONLY, GATK_ONLY">\n')
        out.write('##INFO=<ID=DV_QUAL,Number=1,Type=Float,Description="DeepVariant quality score">\n')
        out.write('##INFO=<ID=GATK_QUAL,Number=1,Type=Float,Description="GATK HaplotypeCaller quality score">\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        out.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
        out.write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n')

        for i, row in enumerate(merged, 1):
            chrom = row['chrom']
            pos = row['pos']
            ref = row['ref']
            alt = row['alt']
            caller = row['caller']

            # Best quality from available callers
            quals = []
            for q in [row.get('dv_qual', '.'), row.get('gatk_qual', '.')]:
                if q != '.':
                    try:
                        quals.append(float(q))
                    except:
                        pass
            qual = str(max(quals)) if quals else '.'

            # Best filter
            filters = set()
            for f in [row.get('dv_filter', '.'), row.get('gatk_filter', '.')]:
                if f != '.' and f != 'PASS':
                    filters.add(f)
            filt = 'PASS' if not filters or any(f in ['PASS'] for f in [row.get('dv_filter', '.'), row.get('gatk_filter', '.')]) else ';'.join(filters)

            # Info
            info_parts = [f'CALLER={caller}']
            if row.get('dv_qual', '.') != '.':
                info_parts.append(f'DV_QUAL={row["dv_qual"]}')
            if row.get('gatk_qual', '.') != '.':
                info_parts.append(f'GATK_QUAL={row["gatk_qual"]}')
            info = ';'.join(info_parts)

            # Use best GT/DP/GQ
            gt = row.get('dv_gt', '.') if row.get('dv_gt', '.') != '.' else row.get('gatk_gt', '.')
            dp = row.get('dv_dp', '.') if row.get('dv_dp', '.') != '.' else row.get('gatk_dp', '.')
            gq = row.get('dv_gq', '.') if row.get('dv_gq', '.') != '.' else row.get('gatk_gq', '.')

            out.write(f'{chrom}\t{pos}\tMERGED_{i}\t{ref}\t{alt}\t{qual}\t{filt}\t{info}\tGT:DP:GQ\t{gt}:{dp}:{gq}\n')

    print(f"  Merged VCF written: {output_path} ({len(merged):,} variants)", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description='GATK + DeepVariant バリアント統合')
    parser.add_argument('--dv-vcf', required=True, help='DeepVariant VCF (gzipped OK)')
    parser.add_argument('--gatk-vcf', required=True, help='GATK HaplotypeCaller VCF (gzipped OK)')
    parser.add_argument('--output-dir', required=True, help='出力ディレクトリ')
    parser.add_argument('--sample-id', required=True, help='サンプルID')
    parser.add_argument('--prefix', default='merged_gatk_dv', help='出力ファイル名プレフィックス')
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print(f"=== GATK + DeepVariant バリアント統合 ===", file=sys.stderr)
    print(f"  Sample: {args.sample_id}", file=sys.stderr)
    print(f"  DV VCF: {args.dv_vcf}", file=sys.stderr)
    print(f"  GATK VCF: {args.gatk_vcf}", file=sys.stderr)

    # Parse
    print("\n[1/4] DeepVariant VCF読み込み中...", file=sys.stderr)
    dv_variants = parse_vcf_variants(args.dv_vcf, 'DV')

    print("[2/4] GATK VCF読み込み中...", file=sys.stderr)
    gatk_variants = parse_vcf_variants(args.gatk_vcf, 'GATK')

    # Merge
    print("\n[3/4] バリアント統合中...", file=sys.stderr)
    merged = merge_variants(dv_variants, gatk_variants)

    # Output
    print("\n[4/4] 出力中...", file=sys.stderr)
    tsv_path = os.path.join(args.output_dir, f'{args.prefix}.tsv')
    xlsx_path = os.path.join(args.output_dir, f'{args.prefix}.xlsx')
    vcf_path = os.path.join(args.output_dir, f'{args.prefix}.vcf.gz')

    write_tsv(merged, tsv_path)
    write_excel(merged, xlsx_path, args.sample_id)
    write_merged_vcf(merged, vcf_path, args.sample_id, args.dv_vcf, args.gatk_vcf)

    # Summary stats
    n_both = sum(1 for r in merged if r['caller'] == 'BOTH')
    n_dv = sum(1 for r in merged if r['caller'] == 'DV_ONLY')
    n_gatk = sum(1 for r in merged if r['caller'] == 'GATK_ONLY')

    print(f"\n=== 完了 ===", file=sys.stderr)
    print(f"  BOTH:      {n_both:,} ({100*n_both/max(len(merged),1):.1f}%)", file=sys.stderr)
    print(f"  DV_ONLY:   {n_dv:,} ({100*n_dv/max(len(merged),1):.1f}%)", file=sys.stderr)
    print(f"  GATK_ONLY: {n_gatk:,} ({100*n_gatk/max(len(merged),1):.1f}%)", file=sys.stderr)
    print(f"  Total:     {len(merged):,}", file=sys.stderr)

    # Return stats for downstream use
    stats = {
        'total': len(merged),
        'both': n_both,
        'dv_only': n_dv,
        'gatk_only': n_gatk,
        'concordance': 100 * n_both / max(len(merged), 1),
    }
    stats_path = os.path.join(args.output_dir, f'{args.prefix}_stats.txt')
    with open(stats_path, 'w') as f:
        for k, v in stats.items():
            f.write(f'{k}\t{v}\n')


if __name__ == '__main__':
    main()
