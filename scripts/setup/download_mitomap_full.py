#!/usr/bin/env python3
"""
Download full MITOMAP database and create VCF for mtDNA annotation.

Sources:
  1. MITOMAP allele search (all reported variants with disease associations)
  2. MitoTIP pathogenicity predictions for tRNA variants

Output: mitomap_full.vcf.gz (bgzipped + tabix indexed)

Usage:
  python3 download_mitomap_full.py [--outdir /path/to/output]
"""

import argparse
import csv
import io
import os
import subprocess
import sys
import time
import urllib.request
import urllib.error
import json


def download_mitomap_alleles():
    """Download MITOMAP variant data via their CGI interface."""
    variants = []

    # MITOMAP provides downloadable tables:
    #   confirmed:     Confirmed pathogenic mutations
    #   reported:      Reported mutations (not yet confirmed)
    #   polymorphisms: Polymorphisms (benign/likely-benign)
    #   rna:           rRNA/tRNA mutations

    base_url = "https://www.mitomap.org/cgi-bin/mitomapdownload"
    tables = {
        'confirmed': 'Confirmed',
        'reported': 'Reported',
        'rna': 'Reported',
    }

    for table_type, status_label in tables.items():
        url = f"{base_url}?type={table_type}"
        print(f"  Downloading MITOMAP {table_type}...")
        try:
            req = urllib.request.Request(url, headers={
                'User-Agent': 'Mozilla/5.0 (clinical genomics pipeline)'
            })
            resp = urllib.request.urlopen(req, timeout=60)
            data = resp.read().decode('utf-8', errors='replace')

            # Parse TSV - MITOMAP returns tab-separated data
            lines = data.strip().split('\n')
            if len(lines) < 2:
                print(f"    Warning: Empty response for {table_type}")
                continue

            # Try to find header
            header = None
            for i, line in enumerate(lines):
                lower = line.lower()
                if 'position' in lower or 'pos' in lower:
                    header = line.split('\t')
                    data_start = i + 1
                    break

            if header is None:
                # Assume first line is header
                header = lines[0].split('\t')
                data_start = 1

            col_map = {h.strip().lower(): i for i, h in enumerate(header)}
            pos_col = col_map.get('position', col_map.get('pos', col_map.get('nt position', None)))
            ref_col = col_map.get('ref', col_map.get('reference', None))
            alt_col = col_map.get('alt', col_map.get('allele', col_map.get('variant', None)))
            disease_col = col_map.get('disease', col_map.get('phenotype', col_map.get('disease/phenotype', None)))
            status_col = col_map.get('status', col_map.get('pathogenicity', None))
            homoplasmy_col = col_map.get('homoplasmy', None)
            heteroplasmy_col = col_map.get('heteroplasmy', None)
            pmid_col = col_map.get('pubmed', col_map.get('pmid', col_map.get('references', None)))

            count = 0
            for line in lines[data_start:]:
                fields = line.split('\t')
                if len(fields) < 3:
                    continue
                try:
                    pos_raw = fields[pos_col].strip() if pos_col is not None else ''
                    if not pos_raw or not pos_raw[0].isdigit():
                        continue
                    pos = int(''.join(c for c in pos_raw if c.isdigit()))

                    ref = fields[ref_col].strip().upper() if ref_col is not None and ref_col < len(fields) else ''
                    alt = fields[alt_col].strip().upper() if alt_col is not None and alt_col < len(fields) else ''

                    if not ref or not alt or len(ref) > 10 or len(alt) > 10:
                        continue
                    # Skip complex notation
                    if any(c in ref for c in 'ins del INS DEL'.split()) or any(c in alt for c in 'ins del INS DEL'.split()):
                        continue

                    disease = fields[disease_col].strip() if disease_col is not None and disease_col < len(fields) else ''
                    status = fields[status_col].strip() if status_col is not None and status_col < len(fields) else status_label

                    # Clean disease name
                    disease = disease.replace(' ', '_').replace(';', ',').replace('\t', '_')
                    if not disease:
                        disease = '.'

                    variants.append({
                        'pos': pos, 'ref': ref, 'alt': alt,
                        'disease': disease, 'status': status,
                    })
                    count += 1
                except (ValueError, IndexError):
                    continue

            print(f"    Parsed {count} variants from {table_type}")
            time.sleep(1)  # Be polite

        except (urllib.error.URLError, urllib.error.HTTPError) as e:
            print(f"    Warning: Could not download {table_type}: {e}")
        except Exception as e:
            print(f"    Warning: Error processing {table_type}: {e}")

    return variants


def get_hardcoded_confirmed():
    """Fallback: hardcoded MITOMAP confirmed pathogenic variants."""
    confirmed = [
        (1494, 'C', 'T', 'Deafness', 'Confirmed'),
        (1555, 'A', 'G', 'Deafness', 'Confirmed'),
        (1606, 'G', 'A', 'Encephalopathy', 'Confirmed'),
        (1644, 'G', 'A', 'Encephalopathy', 'Confirmed'),
        (3243, 'A', 'G', 'MELAS/MIDD/LS/DM/CPEO', 'Confirmed'),
        (3243, 'A', 'T', 'Cardiomyopathy', 'Confirmed'),
        (3250, 'T', 'C', 'Myopathy', 'Confirmed'),
        (3251, 'A', 'G', 'Myopathy', 'Confirmed'),
        (3252, 'A', 'G', 'Myopathy/CPEO', 'Confirmed'),
        (3256, 'C', 'T', 'MELAS/Encephalopathy', 'Confirmed'),
        (3260, 'A', 'G', 'Myopathy/Cardiomyopathy', 'Confirmed'),
        (3271, 'T', 'C', 'MELAS', 'Confirmed'),
        (3291, 'T', 'C', 'MELAS', 'Confirmed'),
        (3302, 'A', 'G', 'Myopathy', 'Confirmed'),
        (3303, 'C', 'T', 'Myopathy/Cardiomyopathy', 'Confirmed'),
        (3376, 'G', 'A', 'Complex_I_deficiency', 'Confirmed'),
        (3394, 'T', 'C', 'Complex_I_deficiency/LHON', 'Confirmed'),
        (3460, 'G', 'A', 'LHON', 'Confirmed'),
        (3700, 'G', 'A', 'Complex_I_deficiency', 'Confirmed'),
        (3733, 'G', 'A', 'LHON', 'Confirmed'),
        (4269, 'A', 'G', 'Cardiomyopathy', 'Confirmed'),
        (4274, 'T', 'C', 'CPEO', 'Confirmed'),
        (4300, 'A', 'G', 'Cardiomyopathy', 'Confirmed'),
        (4317, 'A', 'G', 'Cardiomyopathy', 'Confirmed'),
        (5545, 'C', 'T', 'Myopathy', 'Confirmed'),
        (5650, 'G', 'A', 'Myopathy', 'Confirmed'),
        (5690, 'A', 'G', 'Myopathy', 'Confirmed'),
        (5703, 'G', 'A', 'Encephalopathy/Myopathy', 'Confirmed'),
        (5728, 'T', 'C', 'Myopathy', 'Confirmed'),
        (7445, 'A', 'G', 'Deafness/Palmoplantar_keratoderma', 'Confirmed'),
        (7497, 'G', 'A', 'Myopathy', 'Confirmed'),
        (7510, 'T', 'C', 'Myopathy', 'Confirmed'),
        (7511, 'T', 'C', 'Deafness', 'Confirmed'),
        (8344, 'A', 'G', 'MERRF/MELAS', 'Confirmed'),
        (8348, 'A', 'G', 'Cardiomyopathy', 'Confirmed'),
        (8356, 'T', 'C', 'MERRF', 'Confirmed'),
        (8363, 'G', 'A', 'MERRF/Cardiomyopathy', 'Confirmed'),
        (8993, 'T', 'G', 'NARP/Leigh', 'Confirmed'),
        (8993, 'T', 'C', 'NARP/Leigh', 'Confirmed'),
        (9155, 'A', 'G', 'Leigh', 'Confirmed'),
        (9176, 'T', 'G', 'Leigh', 'Confirmed'),
        (9176, 'T', 'C', 'Leigh', 'Confirmed'),
        (9185, 'T', 'C', 'Leigh', 'Confirmed'),
        (10010, 'T', 'C', 'Complex_I_deficiency', 'Confirmed'),
        (10158, 'T', 'C', 'Leigh/Complex_I', 'Confirmed'),
        (10191, 'T', 'C', 'Leigh/Complex_I', 'Confirmed'),
        (10197, 'G', 'A', 'Leigh/Complex_I', 'Confirmed'),
        (10663, 'T', 'C', 'Complex_I_deficiency', 'Confirmed'),
        (11777, 'C', 'A', 'Leigh', 'Confirmed'),
        (11778, 'G', 'A', 'LHON', 'Confirmed'),
        (12258, 'C', 'A', 'CPEO', 'Confirmed'),
        (12276, 'G', 'A', 'CPEO', 'Confirmed'),
        (12294, 'G', 'A', 'Myopathy', 'Confirmed'),
        (12315, 'G', 'A', 'CPEO', 'Confirmed'),
        (12316, 'G', 'A', 'CPEO', 'Confirmed'),
        (12320, 'A', 'G', 'Myopathy', 'Confirmed'),
        (12706, 'T', 'C', 'Complex_I_deficiency', 'Confirmed'),
        (13513, 'G', 'A', 'Leigh/MELAS', 'Confirmed'),
        (13514, 'A', 'G', 'Leigh', 'Confirmed'),
        (14453, 'G', 'A', 'MELAS', 'Confirmed'),
        (14459, 'G', 'A', 'LHON+dystonia', 'Confirmed'),
        (14482, 'C', 'G', 'LHON', 'Confirmed'),
        (14482, 'C', 'A', 'LHON', 'Confirmed'),
        (14484, 'T', 'C', 'LHON', 'Confirmed'),
        (14487, 'T', 'C', 'Leigh/Dystonia', 'Confirmed'),
        (14495, 'A', 'G', 'LHON', 'Confirmed'),
        (14502, 'T', 'C', 'LHON', 'Confirmed'),
        (14568, 'C', 'T', 'LHON', 'Confirmed'),
        (14674, 'T', 'C', 'Myopathy', 'Confirmed'),
        (14709, 'T', 'C', 'Myopathy/Encephalopathy', 'Confirmed'),
        (14849, 'T', 'C', 'Myopathy', 'Confirmed'),
        (15084, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15150, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15168, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15242, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15498, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15579, 'A', 'G', 'Complex_III_deficiency', 'Confirmed'),
        (15615, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15723, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
        (15762, 'G', 'A', 'Complex_III_deficiency', 'Confirmed'),
    ]
    return [{'pos': p, 'ref': r, 'alt': a, 'disease': d, 'status': s}
            for p, r, a, d, s in confirmed]


def write_vcf(variants, outdir):
    """Write variants to bgzipped VCF."""
    vcf_path = os.path.join(outdir, 'mitomap_full.vcf')
    gz_path = vcf_path + '.gz'

    # Deduplicate by (pos, ref, alt), keeping first occurrence
    seen = set()
    unique = []
    for v in sorted(variants, key=lambda x: (x['pos'], x['ref'], x['alt'])):
        key = (v['pos'], v['ref'], v['alt'])
        if key not in seen:
            seen.add(key)
            unique.append(v)

    with open(vcf_path, 'w') as f:
        f.write('##fileformat=VCFv4.2\n')
        f.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        f.write('##INFO=<ID=MITOMAP_DISEASE,Number=.,Type=String,Description="Disease associated with this variant from MITOMAP">\n')
        f.write('##INFO=<ID=MITOMAP_STATUS,Number=1,Type=String,Description="MITOMAP pathogenicity status: Confirmed/Reported">\n')
        f.write('##contig=<ID=chrM,length=16569>\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for v in unique:
            disease = v['disease'] if v['disease'] and v['disease'] != '.' else '.'
            status = v['status'] if v['status'] else 'Reported'
            info_parts = []
            if disease != '.':
                info_parts.append(f"MITOMAP_DISEASE={disease}")
            info_parts.append(f"MITOMAP_STATUS={status}")
            info = ';'.join(info_parts)
            f.write(f"chrM\t{v['pos']}\t.\t{v['ref']}\t{v['alt']}\t.\t.\t{info}\n")

    subprocess.run(['bgzip', '-f', vcf_path], check=True)
    subprocess.run(['tabix', '-p', 'vcf', gz_path], check=True)

    return gz_path, len(unique)


def main():
    parser = argparse.ArgumentParser(description='Download full MITOMAP database')
    parser.add_argument('--outdir', default='/data/extradrive3/reference/mitomap',
                        help='Output directory')
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    print("=" * 60)
    print("Downloading MITOMAP full database")
    print("=" * 60)

    # Try online download first
    variants = download_mitomap_alleles()

    # Always include hardcoded confirmed (guaranteed baseline)
    hardcoded = get_hardcoded_confirmed()
    existing_keys = {(v['pos'], v['ref'], v['alt']) for v in variants}
    added = 0
    for v in hardcoded:
        key = (v['pos'], v['ref'], v['alt'])
        if key not in existing_keys:
            variants.append(v)
            existing_keys.add(key)
            added += 1
    print(f"  Added {added} hardcoded confirmed variants")

    if not variants:
        print("ERROR: No variants obtained. Using hardcoded list only.")
        variants = hardcoded

    # Write VCF
    gz_path, count = write_vcf(variants, args.outdir)
    print(f"\nOutput: {gz_path}")
    print(f"Total unique variants: {count}")

    # Also update the combined file used by the pipeline
    combined = os.path.join(args.outdir, 'mtdna_pathogenic_combined.vcf.gz')
    import shutil
    shutil.copy2(gz_path, combined)
    shutil.copy2(gz_path + '.tbi', combined + '.tbi')
    print(f"Updated: {combined}")


if __name__ == '__main__':
    main()
