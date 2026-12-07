#!/usr/bin/env python3
"""
Extract High-Damage Variants from VEP-annotated VCF (pysam version)

Filters:
1. AlphaMissense > threshold (default 0.564, likely pathogenic)
2. SpliceAI > threshold (default 0.5)
3. popEVE pathogenic
4. HGMD DM (Disease-causing mutations)

Usage:
  python extract_high_damage_variants_pysam.py input.vcf.gz output_prefix [options]
"""

import sys
import argparse
import subprocess
import re
from pathlib import Path

try:
    import pysam
except ImportError:
    print("Error: pysam not installed. Run: pip install pysam", file=sys.stderr)
    sys.exit(1)


def get_csq_fields_from_header(vcf_path):
    """Extract CSQ field names from VCF header using bcftools"""
    cmd = f"bcftools view -h '{vcf_path}' 2>/dev/null | grep '##INFO=<ID=CSQ'"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.stdout:
        match = re.search(r'Format: ([^"]+)', result.stdout)
        if match:
            return match.group(1).split('|')
    return []


def get_csq_value(csq_str, csq_fields, field_name):
    """Get value for a specific field from CSQ string (canonical transcript preferred)"""
    if not csq_str or not csq_fields or field_name not in csq_fields:
        return None

    field_idx = csq_fields.index(field_name)
    transcripts = csq_str.split(',')

    # Try canonical first
    canonical_idx = csq_fields.index('CANONICAL') if 'CANONICAL' in csq_fields else None

    for t in transcripts:
        parts = t.split('|')
        if canonical_idx and len(parts) > canonical_idx and parts[canonical_idx] == 'YES':
            if len(parts) > field_idx:
                val = parts[field_idx]
                if val and val != '.' and val != '':
                    return val

    # Fallback to first non-empty value
    for t in transcripts:
        parts = t.split('|')
        if len(parts) > field_idx:
            val = parts[field_idx]
            if val and val != '.' and val != '':
                return val

    return None


def get_max_spliceai(csq_str, csq_fields):
    """Get maximum SpliceAI score from CSQ"""
    max_score = 0.0
    spliceai_fields = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                       'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']
    for field in spliceai_fields:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            try:
                for v in val.split('&'):
                    if v and v != '.':
                        max_score = max(max_score, float(v))
            except ValueError:
                pass
    return max_score


def get_alphamissense(csq_str, csq_fields):
    """Get AlphaMissense score"""
    for field in ['AlphaMissense_score', 'am_pathogenicity']:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            try:
                for v in val.split('&'):
                    if v and v != '.':
                        return float(v)
            except ValueError:
                pass
    return 0.0


def get_popeve(csq_str, csq_fields):
    """Get popEVE score and prediction.

    NB popEVE_score is a log-likelihood ratio where MORE NEGATIVE = more
    pathogenic (range ~[-6, 0]). The previous code aggregated with max() from a
    0.0 start, which collapsed every (negative) score back to 0.0 and made the
    downstream `score > 0.5` filter select nothing. We take the MINIMUM (most
    pathogenic) score and return None when popEVE has no call for the variant."""
    score = None
    pred = ''

    score_val = get_csq_value(csq_str, csq_fields, 'popEVE_score')
    if score_val:
        for v in score_val.split('&'):
            if v and v != '.':
                try:
                    fv = float(v)
                    score = fv if score is None else min(score, fv)
                except ValueError:
                    pass

    pred_val = get_csq_value(csq_str, csq_fields, 'popEVE_pred')
    if pred_val:
        pred = pred_val.lower()

    return score, pred


def get_hgmd_class(csq_str, csq_fields):
    """Get HGMD class - returns True if DM"""
    hgmd_fields = ['HGMD_CLASS', 'HGMDmut_CLASS', 'HGMD']
    for field in hgmd_fields:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            val_upper = val.upper()
            if val_upper in ['DM', 'DM?', 'DM/DM?']:
                return True, val
            for v in val.split('&'):
                if v.upper() in ['DM', 'DM?']:
                    return True, v
    return False, ''


def get_revel(csq_str, csq_fields):
    """Get REVEL score"""
    for field in ['REVEL_score', 'REVEL']:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            try:
                for v in val.split('&'):
                    if v and v != '.':
                        return float(v)
            except ValueError:
                pass
    return 0.0


def get_cadd(csq_str, csq_fields):
    """Get CADD Phred score"""
    for field in ['CADD_phred', 'CADD_PHRED', 'CADD']:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            try:
                for v in val.split('&'):
                    if v and v != '.':
                        return float(v)
            except ValueError:
                pass
    return 0.0


def is_high_impact(csq_str, csq_fields):
    """Check if variant has HIGH impact (LOF)"""
    # HIGH impact consequence types
    high_impact_terms = {
        'frameshift_variant', 'stop_gained', 'stop_lost', 'start_lost',
        'splice_acceptor_variant', 'splice_donor_variant',
        'transcript_ablation', 'transcript_amplification'
    }

    # Check IMPACT field first
    impact = get_csq_value(csq_str, csq_fields, 'IMPACT')
    if impact and impact.upper() == 'HIGH':
        return True

    # Fallback to Consequence field
    consequence = get_csq_value(csq_str, csq_fields, 'Consequence')
    if consequence:
        for term in consequence.split('&'):
            if term.lower() in high_impact_terms or term in high_impact_terms:
                return True

    return False


def is_clinvar_PLP(csq_str, csq_fields):
    """Check if variant is ClinVar Pathogenic/Likely Pathogenic"""
    for field in ['CLIN_SIG', 'ClinVar_CLNSIG', 'clinvar_clnsig']:
        val = get_csq_value(csq_str, csq_fields, field)
        if val:
            val_lower = val.lower()
            if ('pathogenic' in val_lower or 'likely_pathogenic' in val_lower) and 'conflicting' not in val_lower:
                return True
    return False


def process_vcf_pysam(input_vcf, output_prefix, am_threshold=0.564, spliceai_threshold=0.5,
                      popeve_threshold=-1.0, revel_threshold=0.5, cadd_threshold=20.0,
                      extract_high_impact=True, extract_clinvar_PLP=True):
    """Process VCF using pysam and create filtered output files"""

    csq_fields = get_csq_fields_from_header(input_vcf)
    print(f"Processing: {input_vcf}")
    print(f"CSQ fields: {len(csq_fields)}")
    print(f"Thresholds: AlphaMissense>{am_threshold}, SpliceAI>{spliceai_threshold}, popEVE<={popeve_threshold} (negative=pathogenic), REVEL>{revel_threshold}, CADD>{cadd_threshold}")

    # Check if VCF has VEP annotations
    if not csq_fields:
        print("[WARN] VCF does not contain CSQ/VEP annotations.")
        print("[WARN] High-damage variant extraction requires VEP-annotated VCF.")
        print("[WARN] Creating empty output files...")

        # Create empty output files
        output_files = [
            f"{output_prefix}_HIGH_impact.vcf",
            f"{output_prefix}_clinvar_PLP.vcf",
            f"{output_prefix}_alphamissense.vcf",
            f"{output_prefix}_spliceai.vcf",
            f"{output_prefix}_popeve.vcf",
            f"{output_prefix}_hgmd_dm.vcf",
            f"{output_prefix}_revel.vcf",
            f"{output_prefix}_cadd.vcf"
        ]

        for output_file in output_files:
            with open(output_file, 'w') as f:
                f.write("##fileformat=VCFv4.2\n")
                f.write("##INFO=<ID=NOTE,Number=1,Type=String,Description=\"Note\">\n")
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        print(f"\nResults:")
        print(f"  VCF not VEP-annotated - no high-damage variants extracted")
        return {'total': 0, 'high_impact': 0, 'clinvar_PLP': 0, 'alphamissense': 0, 'spliceai': 0, 'popeve': 0, 'hgmd_dm': 0, 'revel': 0, 'cadd': 0}

    try:
        vcf_in = pysam.VariantFile(str(input_vcf))
    except Exception as e:
        print(f"[ERROR] Failed to open VCF file: {e}")
        sys.exit(1)

    header = vcf_in.header

    # Create output files
    high_impact_output = f"{output_prefix}_HIGH_impact.vcf"
    clinvar_PLP_output = f"{output_prefix}_clinvar_PLP.vcf"
    am_output = f"{output_prefix}_alphamissense.vcf"
    spliceai_output = f"{output_prefix}_spliceai.vcf"
    popeve_output = f"{output_prefix}_popeve.vcf"
    hgmd_output = f"{output_prefix}_hgmd_dm.vcf"
    revel_output = f"{output_prefix}_revel.vcf"
    cadd_output = f"{output_prefix}_cadd.vcf"

    vcf_high_impact = pysam.VariantFile(high_impact_output, 'w', header=header) if extract_high_impact else None
    vcf_clinvar_PLP = pysam.VariantFile(clinvar_PLP_output, 'w', header=header) if extract_clinvar_PLP else None
    vcf_am = pysam.VariantFile(am_output, 'w', header=header)
    vcf_spliceai = pysam.VariantFile(spliceai_output, 'w', header=header)
    vcf_popeve = pysam.VariantFile(popeve_output, 'w', header=header)
    vcf_hgmd = pysam.VariantFile(hgmd_output, 'w', header=header)
    vcf_revel = pysam.VariantFile(revel_output, 'w', header=header)
    vcf_cadd = pysam.VariantFile(cadd_output, 'w', header=header)

    stats = {'total': 0, 'high_impact': 0, 'clinvar_PLP': 0, 'alphamissense': 0, 'spliceai': 0, 'popeve': 0, 'hgmd_dm': 0, 'revel': 0, 'cadd': 0}

    for variant in vcf_in:
        stats['total'] += 1

        if stats['total'] % 50000 == 0:
            print(f"  Processed {stats['total']} variants...")

        # Get CSQ string
        csq_str = variant.info.get('CSQ', '')
        if isinstance(csq_str, tuple):
            csq_str = csq_str[0] if csq_str else ''

        # Check HIGH Impact (LOF)
        if vcf_high_impact and is_high_impact(csq_str, csq_fields):
            vcf_high_impact.write(variant)
            stats['high_impact'] += 1

        # Check ClinVar P/LP
        if vcf_clinvar_PLP and is_clinvar_PLP(csq_str, csq_fields):
            vcf_clinvar_PLP.write(variant)
            stats['clinvar_PLP'] += 1

        # Check AlphaMissense
        am_score = get_alphamissense(csq_str, csq_fields)
        if am_score > am_threshold:
            vcf_am.write(variant)
            stats['alphamissense'] += 1

        # Check SpliceAI
        spliceai_score = get_max_spliceai(csq_str, csq_fields)
        if spliceai_score > spliceai_threshold:
            vcf_spliceai.write(variant)
            stats['spliceai'] += 1

        # Check popEVE — pathogenic when the (negative-is-damaging) score is at
        # or below the threshold, or the categorical prediction is damaging.
        popeve_score, popeve_pred = get_popeve(csq_str, csq_fields)
        if (popeve_score is not None and popeve_score <= popeve_threshold) \
                or 'pathogenic' in popeve_pred or popeve_pred.startswith('d'):
            vcf_popeve.write(variant)
            stats['popeve'] += 1

        # Check HGMD DM
        is_dm, _ = get_hgmd_class(csq_str, csq_fields)
        if is_dm:
            vcf_hgmd.write(variant)
            stats['hgmd_dm'] += 1

        # Check REVEL
        revel_score = get_revel(csq_str, csq_fields)
        if revel_score > revel_threshold:
            vcf_revel.write(variant)
            stats['revel'] += 1

        # Check CADD
        cadd_score = get_cadd(csq_str, csq_fields)
        if cadd_score > cadd_threshold:
            vcf_cadd.write(variant)
            stats['cadd'] += 1

    # Close all files
    vcf_in.close()
    if vcf_high_impact:
        vcf_high_impact.close()
    if vcf_clinvar_PLP:
        vcf_clinvar_PLP.close()
    vcf_am.close()
    vcf_spliceai.close()
    vcf_popeve.close()
    vcf_hgmd.close()
    vcf_revel.close()
    vcf_cadd.close()

    print(f"\nResults:")
    print(f"  Total variants processed: {stats['total']}")
    if extract_high_impact:
        print(f"  HIGH Impact (LOF): {stats['high_impact']} variants -> {high_impact_output}")
    if extract_clinvar_PLP:
        print(f"  ClinVar P/LP: {stats['clinvar_PLP']} variants -> {clinvar_PLP_output}")
    print(f"  AlphaMissense > {am_threshold}: {stats['alphamissense']} variants -> {am_output}")
    print(f"  SpliceAI > {spliceai_threshold}: {stats['spliceai']} variants -> {spliceai_output}")
    print(f"  popEVE pathogenic: {stats['popeve']} variants -> {popeve_output}")
    print(f"  HGMD DM: {stats['hgmd_dm']} variants -> {hgmd_output}")
    print(f"  REVEL > {revel_threshold}: {stats['revel']} variants -> {revel_output}")
    print(f"  CADD > {cadd_threshold}: {stats['cadd']} variants -> {cadd_output}")

    return stats


def main():
    parser = argparse.ArgumentParser(description='Extract high-damage variants (pysam version)')
    parser.add_argument('input_vcf', help='Input VEP-annotated VCF file')
    parser.add_argument('output_prefix', help='Output prefix for filtered VCF files')
    parser.add_argument('--am-threshold', type=float, default=0.564,
                        help='AlphaMissense threshold (default: 0.564, likely pathogenic)')
    parser.add_argument('--spliceai-threshold', type=float, default=0.5,
                        help='SpliceAI threshold (default: 0.5)')
    parser.add_argument('--popeve-threshold', type=float, default=-1.0,
                        help='popEVE score cutoff; variant kept when score <= this '
                             '(popEVE is negative-is-pathogenic, default: -1.0)')
    parser.add_argument('--revel-threshold', type=float, default=0.5,
                        help='REVEL score threshold (default: 0.5)')
    parser.add_argument('--cadd-threshold', type=float, default=20.0,
                        help='CADD Phred score threshold (default: 20.0)')
    parser.add_argument('--no-high-impact', action='store_true',
                        help='Skip HIGH Impact (LOF) extraction')
    parser.add_argument('--no-clinvar-plp', action='store_true',
                        help='Skip ClinVar P/LP extraction')

    args = parser.parse_args()

    if not Path(args.input_vcf).exists():
        print(f"Error: Input file not found: {args.input_vcf}")
        sys.exit(1)

    process_vcf_pysam(
        args.input_vcf,
        args.output_prefix,
        am_threshold=args.am_threshold,
        spliceai_threshold=args.spliceai_threshold,
        popeve_threshold=args.popeve_threshold,
        revel_threshold=args.revel_threshold,
        cadd_threshold=args.cadd_threshold,
        extract_high_impact=not args.no_high_impact,
        extract_clinvar_PLP=not args.no_clinvar_plp
    )

    print("\nDone!")


if __name__ == '__main__':
    main()
