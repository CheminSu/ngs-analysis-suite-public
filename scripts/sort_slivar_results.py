#!/usr/bin/env python3
"""
Sort SLIVAR results by gene importance and create prioritized output.

Usage:
  python sort_slivar_results.py --denovo denovo.vcf.gz --ar ar.vcf.gz --comphet comphet.vcf.gz \
                                --output-dir output_dir --sample-id sample_id

Creates sorted/prioritized VCF and Excel files for each inheritance pattern.
Sorting criteria:
  1. ClinVar P/LP status
  2. HGMD DM status
  3. AlphaMissense score
  4. CADD score
  5. REVEL score
"""

import sys
import gzip
import re
import argparse
from pathlib import Path


def parse_csq_header(header_line):
    """Parse VEP CSQ header to get field names and indices"""
    match = re.search(r'Format: ([^"]+)', header_line)
    if match:
        fields = match.group(1).split('|')
        return {field: idx for idx, field in enumerate(fields)}
    return {}


def get_score(csq_parts, field_names, csq_fields):
    """Get score from CSQ parts, checking multiple field names"""
    for field_name in field_names:
        if field_name in csq_fields:
            idx = csq_fields[field_name]
            if idx < len(csq_parts):
                val = csq_parts[idx]
                if val and val != '.' and val != '-':
                    try:
                        return float(val)
                    except ValueError:
                        pass
    return 0.0


def get_priority_score(info_str, csq_fields):
    """Calculate priority score for sorting (higher = more important)"""
    csq_match = re.search(r'CSQ=([^;]+)', info_str)
    if not csq_match:
        return 0.0
    
    csq_str = csq_match.group(1)
    max_score = 0.0
    
    for transcript in csq_str.split(','):
        parts = transcript.split('|')
        score = 0.0
        
        # Check ClinVar P/LP (highest priority: +1000)
        clinvar_fields = ['CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig']
        for field in clinvar_fields:
            if field in csq_fields:
                idx = csq_fields[field]
                if idx < len(parts):
                    val = parts[idx].lower()
                    if 'pathogenic' in val and 'conflicting' not in val:
                        score += 1000
                        break
        
        # Check HGMD DM (+500)
        if 'HGMD' in csq_fields or 'HGMD_CLASS' in csq_fields:
            for field in ['HGMD', 'HGMD_CLASS']:
                if field in csq_fields:
                    idx = csq_fields[field]
                    if idx < len(parts):
                        val = parts[idx].upper()
                        if val == 'DM':
                            score += 500
                            break
        
        # AlphaMissense score (0-100 range)
        am_score = get_score(parts, ['AlphaMissense_score', 'AlphaMissense'], csq_fields)
        score += am_score * 100
        
        # CADD phred (0-50 range)
        cadd_score = get_score(parts, ['CADD_phred', 'CADD_raw'], csq_fields)
        score += min(cadd_score, 50)
        
        # REVEL score (0-50 range)
        revel_score = get_score(parts, ['REVEL_score', 'REVEL'], csq_fields)
        score += revel_score * 50
        
        max_score = max(max_score, score)
    
    return max_score


def sort_vcf(input_path, output_path):
    """Sort VCF file by priority score"""
    if not Path(input_path).exists():
        return 0
    
    opener = gzip.open if str(input_path).endswith('.gz') else open
    mode = 'rt' if str(input_path).endswith('.gz') else 'r'
    
    csq_fields = {}
    header_lines = []
    variants = []
    
    with opener(input_path, mode) as f:
        for line in f:
            if line.startswith('##INFO=<ID=CSQ'):
                csq_fields = parse_csq_header(line)
                header_lines.append(line)
            elif line.startswith('#'):
                header_lines.append(line)
            else:
                fields = line.split('\t')
                if len(fields) >= 8:
                    info = fields[7]
                    score = get_priority_score(info, csq_fields)
                    variants.append((score, line))
    
    # Sort by priority score (descending)
    variants.sort(key=lambda x: x[0], reverse=True)
    
    # Write sorted VCF
    out_opener = gzip.open if str(output_path).endswith('.gz') else open
    out_mode = 'wt' if str(output_path).endswith('.gz') else 'w'
    
    with out_opener(output_path, out_mode) as f:
        for line in header_lines:
            f.write(line)
        for score, line in variants:
            f.write(line)
    
    return len(variants)


def main():
    parser = argparse.ArgumentParser(description='Sort SLIVAR results by priority')
    parser.add_argument('--denovo', help='De novo VCF file')
    parser.add_argument('--ar', help='Autosomal recessive VCF file')
    parser.add_argument('--comphet', help='Compound heterozygous VCF file')
    parser.add_argument('--output-dir', required=True, help='Output directory')
    parser.add_argument('--sample-id', required=True, help='Sample ID')
    
    args = parser.parse_args()
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    results = {}
    
    # Process each inheritance pattern
    if args.denovo and Path(args.denovo).exists():
        out_path = output_dir / f"{args.sample_id}_denovo_sorted.vcf.gz"
        count = sort_vcf(args.denovo, str(out_path))
        results['denovo'] = count
        print(f"De novo: {count} variants sorted")
    
    if args.ar and Path(args.ar).exists():
        out_path = output_dir / f"{args.sample_id}_ar_homo_sorted.vcf.gz"
        count = sort_vcf(args.ar, str(out_path))
        results['ar_homo'] = count
        print(f"AR homozygous: {count} variants sorted")
    
    if args.comphet and Path(args.comphet).exists():
        out_path = output_dir / f"{args.sample_id}_compound_het_sorted.vcf.gz"
        count = sort_vcf(args.comphet, str(out_path))
        results['compound_het'] = count
        print(f"Compound het: {count} variants sorted")
    
    print(f"Total: {sum(results.values())} variants across {len(results)} patterns")


if __name__ == '__main__':
    main()
