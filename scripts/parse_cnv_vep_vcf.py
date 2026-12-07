#!/usr/bin/env python3
"""
CNV VCF with VEP annotations parser for Excel export
VEP付きCNV VCFをExcel用TSV/CSVに変換するスクリプト
"""

import sys
import re
import csv
from collections import defaultdict

def parse_info_field(info_str):
    """Parse INFO field into a dictionary"""
    info_dict = {}
    for item in info_str.split(';'):
        if '=' in item:
            key, value = item.split('=', 1)
            info_dict[key] = value
        else:
            info_dict[item] = True
    return info_dict

def parse_csq_header(header_line):
    """Extract CSQ field format from VCF header"""
    match = re.search(r'Format: ([^"]+)', header_line)
    if match:
        return match.group(1).split('|')
    return []

def parse_csq_annotations(csq_str, csq_fields):
    """Parse CSQ annotations and extract key information"""
    annotations = []
    for ann in csq_str.split(','):
        values = ann.split('|')
        ann_dict = {}
        for i, field in enumerate(csq_fields):
            if i < len(values):
                ann_dict[field] = values[i]
            else:
                ann_dict[field] = ''
        annotations.append(ann_dict)
    return annotations

def summarize_annotations(annotations):
    """Summarize annotations - pick most impactful and canonical transcripts"""
    # Priority for IMPACT
    impact_priority = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}

    # Collect unique genes with their best annotation
    gene_annotations = defaultdict(list)
    for ann in annotations:
        symbol = ann.get('SYMBOL', '')
        if symbol:
            gene_annotations[symbol].append(ann)

    # Get best annotation per gene (prefer CANONICAL, then highest impact)
    best_annotations = []
    for symbol, anns in gene_annotations.items():
        # Sort by: CANONICAL (YES first), then IMPACT priority
        sorted_anns = sorted(anns, key=lambda x: (
            0 if x.get('CANONICAL') == 'YES' else 1,
            impact_priority.get(x.get('IMPACT', ''), 4)
        ))
        best_annotations.append(sorted_anns[0])

    # Separate protein-coding genes
    protein_coding = [a for a in best_annotations if a.get('BIOTYPE') == 'protein_coding']
    other_genes = [a for a in best_annotations if a.get('BIOTYPE') != 'protein_coding']

    return protein_coding, other_genes

def parse_vcf(vcf_file, output_file):
    """Parse VCF and output Excel-friendly TSV"""
    csq_fields = []
    samples = []

    # Output columns
    output_cols = [
        'CHROM', 'POS', 'END', 'SVTYPE', 'SVLEN', 'FOLD_CHANGE', 'FOLD_CHANGE_LOG', 'PROBES',
        'IMPACT', 'PROTEIN_CODING_GENES', 'PROTEIN_CODING_COUNT', 'OTHER_GENES', 'OTHER_GENE_COUNT',
        'TOP_CONSEQUENCE', 'MANE_TRANSCRIPTS', 'CLINVAR', 'gnomAD_AF',
        'SAMPLE_GENOTYPES'
    ]

    rows = []

    with open(vcf_file, 'r') as f:
        for line in f:
            line = line.strip()

            # Parse header lines
            if line.startswith('##'):
                if 'ID=CSQ' in line:
                    csq_fields = parse_csq_header(line)
                continue

            # Parse column header
            if line.startswith('#CHROM'):
                cols = line[1:].split('\t')
                if len(cols) > 9:
                    samples = cols[9:]
                continue

            # Parse data lines
            fields = line.split('\t')
            if len(fields) < 8:
                continue

            chrom, pos, id_, ref, alt, qual, filt, info = fields[:8]

            # Parse INFO
            info_dict = parse_info_field(info)

            # Get basic CNV info
            svtype = info_dict.get('SVTYPE', alt.strip('<>'))
            end = info_dict.get('END', '')
            svlen = info_dict.get('SVLEN', '')
            fold_change = info_dict.get('FOLD_CHANGE', '')
            fold_change_log = info_dict.get('FOLD_CHANGE_LOG', '')
            probes = info_dict.get('PROBES', '')

            # Parse CSQ annotations
            csq_str = info_dict.get('CSQ', '')
            annotations = []
            if csq_str and csq_fields:
                annotations = parse_csq_annotations(csq_str, csq_fields)

            # Summarize annotations
            protein_coding, other_genes = summarize_annotations(annotations)

            # Extract key information
            pc_symbols = sorted(set(a.get('SYMBOL', '') for a in protein_coding if a.get('SYMBOL')))
            other_symbols = sorted(set(a.get('SYMBOL', '') for a in other_genes if a.get('SYMBOL')))

            # Get highest impact
            impacts = set(a.get('IMPACT', '') for a in annotations if a.get('IMPACT'))
            impact_order = ['HIGH', 'MODERATE', 'LOW', 'MODIFIER']
            top_impact = ''
            for imp in impact_order:
                if imp in impacts:
                    top_impact = imp
                    break

            # Get top consequences
            consequences = set()
            for a in annotations:
                if a.get('Consequence'):
                    consequences.update(a.get('Consequence', '').split('&'))
            top_consequence = ','.join(sorted(consequences)[:5])  # Top 5 unique consequences

            # Get MANE transcripts
            mane_transcripts = []
            for a in protein_coding:
                if a.get('MANE_SELECT'):
                    mane_transcripts.append(f"{a.get('SYMBOL')}:{a.get('MANE_SELECT')}")

            # Get ClinVar info
            clinvar = set()
            for a in annotations:
                if a.get('CLIN_SIG'):
                    clinvar.add(a.get('CLIN_SIG'))

            # Get gnomAD AF
            gnomad_af = ''
            for a in annotations:
                if a.get('gnomADg_AF'):
                    gnomad_af = a.get('gnomADg_AF')
                    break

            # Get sample genotypes
            sample_gts = []
            if len(fields) > 9:
                format_field = fields[8].split(':')
                for i, sample in enumerate(samples):
                    if 9 + i < len(fields):
                        gt_values = fields[9 + i].split(':')
                        gt = gt_values[0] if gt_values else '.'
                        cn = ''
                        if 'CN' in format_field:
                            cn_idx = format_field.index('CN')
                            if cn_idx < len(gt_values):
                                cn = gt_values[cn_idx]
                        sample_gts.append(f"{sample}={gt}(CN:{cn})" if cn else f"{sample}={gt}")

            row = {
                'CHROM': chrom,
                'POS': pos,
                'END': end,
                'SVTYPE': svtype,
                'SVLEN': svlen,
                'FOLD_CHANGE': fold_change,
                'FOLD_CHANGE_LOG': fold_change_log,
                'PROBES': probes,
                'IMPACT': top_impact,
                'PROTEIN_CODING_GENES': ';'.join(pc_symbols),
                'PROTEIN_CODING_COUNT': len(pc_symbols),
                'OTHER_GENES': ';'.join(other_symbols[:20]) + ('...' if len(other_symbols) > 20 else ''),
                'OTHER_GENE_COUNT': len(other_symbols),
                'TOP_CONSEQUENCE': top_consequence,
                'MANE_TRANSCRIPTS': ';'.join(mane_transcripts[:10]),
                'CLINVAR': ';'.join(clinvar) if clinvar else '',
                'gnomAD_AF': gnomad_af,
                'SAMPLE_GENOTYPES': ';'.join(sample_gts)
            }
            rows.append(row)

    # Write output
    with open(output_file, 'w', newline='', encoding='utf-8-sig') as f:
        writer = csv.DictWriter(f, fieldnames=output_cols, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

    print(f"Parsed {len(rows)} CNV variants")
    print(f"Output saved to: {output_file}")

    # Also create a detailed gene-level output
    gene_output = output_file.replace('.tsv', '_gene_detail.tsv')
    gene_cols = ['CHROM', 'POS', 'END', 'SVTYPE', 'SVLEN', 'GENE', 'GENE_ID', 'BIOTYPE',
                 'CONSEQUENCE', 'IMPACT', 'CANONICAL', 'MANE_SELECT', 'SAMPLE_GENOTYPES']

    gene_rows = []
    with open(vcf_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('#'):
                if 'ID=CSQ' in line:
                    csq_fields = parse_csq_header(line)
                if line.startswith('#CHROM'):
                    cols = line[1:].split('\t')
                    if len(cols) > 9:
                        samples = cols[9:]
                continue

            fields = line.split('\t')
            if len(fields) < 8:
                continue

            chrom, pos, id_, ref, alt, qual, filt, info = fields[:8]
            info_dict = parse_info_field(info)

            svtype = info_dict.get('SVTYPE', alt.strip('<>'))
            end = info_dict.get('END', '')
            svlen = info_dict.get('SVLEN', '')

            # Sample genotypes
            sample_gts = []
            if len(fields) > 9:
                format_field = fields[8].split(':')
                for i, sample in enumerate(samples):
                    if 9 + i < len(fields):
                        gt_values = fields[9 + i].split(':')
                        gt = gt_values[0] if gt_values else '.'
                        cn = ''
                        if 'CN' in format_field:
                            cn_idx = format_field.index('CN')
                            if cn_idx < len(gt_values):
                                cn = gt_values[cn_idx]
                        sample_gts.append(f"{sample}={gt}(CN:{cn})" if cn else f"{sample}={gt}")

            csq_str = info_dict.get('CSQ', '')
            if csq_str and csq_fields:
                annotations = parse_csq_annotations(csq_str, csq_fields)

                # Only output protein-coding genes
                seen_genes = set()
                for ann in annotations:
                    symbol = ann.get('SYMBOL', '')
                    biotype = ann.get('BIOTYPE', '')

                    if symbol and biotype == 'protein_coding' and symbol not in seen_genes:
                        seen_genes.add(symbol)
                        gene_rows.append({
                            'CHROM': chrom,
                            'POS': pos,
                            'END': end,
                            'SVTYPE': svtype,
                            'SVLEN': svlen,
                            'GENE': symbol,
                            'GENE_ID': ann.get('Gene', ''),
                            'BIOTYPE': biotype,
                            'CONSEQUENCE': ann.get('Consequence', ''),
                            'IMPACT': ann.get('IMPACT', ''),
                            'CANONICAL': ann.get('CANONICAL', ''),
                            'MANE_SELECT': ann.get('MANE_SELECT', ''),
                            'SAMPLE_GENOTYPES': ';'.join(sample_gts)
                        })

    with open(gene_output, 'w', newline='', encoding='utf-8-sig') as f:
        writer = csv.DictWriter(f, fieldnames=gene_cols, delimiter='\t')
        writer.writeheader()
        writer.writerows(gene_rows)

    print(f"Gene-level detail: {len(gene_rows)} entries")
    print(f"Output saved to: {gene_output}")

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: python parse_cnv_vep_vcf.py <input.vcf> [output.tsv]")
        sys.exit(1)

    vcf_file = sys.argv[1]
    if len(sys.argv) >= 3:
        output_file = sys.argv[2]
    else:
        output_file = vcf_file.replace('.vcf', '_parsed.tsv')

    parse_vcf(vcf_file, output_file)
