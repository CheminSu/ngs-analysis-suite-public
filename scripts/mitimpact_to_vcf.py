#!/usr/bin/env python3
"""
Convert MitImpact_db_3.1.3.txt to a bgzipped+tabixed VCF for bcftools annotate.

Extracts APOGEE2 scores and classifications from MitImpact database
and creates a VCF annotation file suitable for use with:
  bcftools annotate -a apogee2_annotation.vcf.gz -c INFO/APOGEE2_score,...

Input:  MitImpact_db_3.1.3.txt (TSV)
Output: apogee2_annotation.vcf.gz + .tbi index
"""

import sys
import os
import tempfile

INPUT_TSV = "/data/extradrive3/reference/mitimpact/MitImpact_db_3.1.3.txt"
OUTPUT_VCF = "/data/extradrive3/reference/mitimpact/apogee2_annotation.vcf.gz"

# Column indices (0-based) from the TSV
COL_CHR = 2          # Col 3: Chr
COL_POS = 3          # Col 4: Start (genomic position)
COL_REF = 4          # Col 5: Ref nucleotide
COL_ALT = 5          # Col 6: Alt nucleotide
COL_GENE = 7         # Col 8: Gene_symbol
COL_APOGEE2_SCORE = 72   # Col 73: APOGEE2_score
COL_APOGEE2_PROB = 73    # Col 74: APOGEE2_probability
COL_APOGEE2_CLASS = 74   # Col 75: APOGEE2 (classification)

MISSING = "."


def parse_float(val):
    """Parse a float value, returning None if missing."""
    if val is None or val.strip() == "" or val.strip() == MISSING:
        return None
    try:
        return float(val.strip())
    except ValueError:
        return None


def parse_string(val):
    """Parse a string value, returning None if missing."""
    if val is None or val.strip() == "" or val.strip() == MISSING:
        return None
    return val.strip()


def build_info(score, prob, cls, gene):
    """Build the INFO field string from parsed values."""
    parts = []
    if score is not None:
        parts.append(f"APOGEE2_score={score:.6f}")
    if prob is not None:
        parts.append(f"APOGEE2_prob={prob:.6f}")
    if cls is not None:
        # Encode spaces as underscores for VCF compatibility
        parts.append(f"APOGEE2_class={cls.replace(' ', '_')}")
    if gene is not None:
        parts.append(f"APOGEE2_gene={gene}")
    if not parts:
        return MISSING
    return ";".join(parts)


def write_vcf_header(fh):
    """Write VCF header lines."""
    lines = [
        "##fileformat=VCFv4.2",
        "##source=MitImpact_db_3.1.3",
        '##INFO=<ID=APOGEE2_score,Number=1,Type=Float,Description="APOGEE2 pathogenicity score for mitochondrial variants">',
        '##INFO=<ID=APOGEE2_prob,Number=1,Type=Float,Description="APOGEE2 pathogenicity probability for mitochondrial variants">',
        '##INFO=<ID=APOGEE2_class,Number=1,Type=String,Description="APOGEE2 classification (pathogenic, neutral, VUS, VUS-, VUS+, etc.)">',
        '##INFO=<ID=APOGEE2_gene,Number=1,Type=String,Description="Mitochondrial gene symbol from MitImpact">',
        "##contig=<ID=chrM,length=16569>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for line in lines:
        fh.write(line + "\n")


def main():
    print(f"Reading MitImpact TSV: {INPUT_TSV}")

    if not os.path.exists(INPUT_TSV):
        print(f"ERROR: Input file not found: {INPUT_TSV}", file=sys.stderr)
        sys.exit(1)

    # Parse all data rows
    records = []
    skipped = 0
    total = 0

    with open(INPUT_TSV, "r", encoding="utf-8") as fh:
        header = fh.readline()  # skip header
        for line_num, line in enumerate(fh, start=2):
            total += 1
            fields = line.rstrip("\n").split("\t")

            # Ensure we have enough columns
            if len(fields) <= COL_APOGEE2_CLASS:
                skipped += 1
                continue

            chrom = parse_string(fields[COL_CHR])
            pos_str = parse_string(fields[COL_POS])
            ref = parse_string(fields[COL_REF])
            alt = parse_string(fields[COL_ALT])
            gene = parse_string(fields[COL_GENE])

            score = parse_float(fields[COL_APOGEE2_SCORE])
            prob = parse_float(fields[COL_APOGEE2_PROB])
            cls = parse_string(fields[COL_APOGEE2_CLASS])

            # Skip rows with missing essential fields
            if not chrom or not pos_str or not ref or not alt:
                skipped += 1
                continue

            # Skip rows where all APOGEE2 fields are missing
            if score is None and prob is None and cls is None:
                skipped += 1
                continue

            try:
                pos = int(pos_str)
            except ValueError:
                skipped += 1
                continue

            info = build_info(score, prob, cls, gene)

            records.append((chrom, pos, ref, alt, info))

    print(f"  Total data rows: {total}")
    print(f"  Valid APOGEE2 records: {len(records)}")
    print(f"  Skipped rows: {skipped}")

    # Sort by chromosome (should all be chrM) then position, then ref, then alt
    records.sort(key=lambda r: (r[0], r[1], r[2], r[3]))

    # Write to a temporary uncompressed VCF, then bgzip + tabix
    output_dir = os.path.dirname(OUTPUT_VCF)
    os.makedirs(output_dir, exist_ok=True)

    # Write uncompressed VCF to temp file
    tmp_vcf = OUTPUT_VCF.replace(".vcf.gz", ".tmp.vcf")
    print(f"Writing temporary VCF: {tmp_vcf}")

    with open(tmp_vcf, "w", encoding="utf-8") as fh:
        write_vcf_header(fh)
        for chrom, pos, ref, alt, info in records:
            vcf_line = f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{info}"
            fh.write(vcf_line + "\n")

    print(f"  Wrote {len(records)} variant records")

    # bgzip and tabix
    try:
        import pysam
        print("Using pysam for bgzip + tabix...")
        pysam.tabix_compress(tmp_vcf, OUTPUT_VCF, force=True)
        pysam.tabix_index(OUTPUT_VCF, preset="vcf", force=True)
        print(f"  Created: {OUTPUT_VCF}")
        print(f"  Created: {OUTPUT_VCF}.tbi")
    except ImportError:
        print("pysam not available, falling back to subprocess...")
        import subprocess
        # Remove existing output if present
        if os.path.exists(OUTPUT_VCF):
            os.remove(OUTPUT_VCF)
        if os.path.exists(OUTPUT_VCF + ".tbi"):
            os.remove(OUTPUT_VCF + ".tbi")

        subprocess.run(["bgzip", "-c", tmp_vcf], stdout=open(OUTPUT_VCF, "wb"), check=True)
        print(f"  Created: {OUTPUT_VCF}")
        subprocess.run(["tabix", "-p", "vcf", OUTPUT_VCF], check=True)
        print(f"  Created: {OUTPUT_VCF}.tbi")

    # Clean up temp file
    if os.path.exists(tmp_vcf):
        os.remove(tmp_vcf)
        print(f"  Removed temp file: {tmp_vcf}")

    print("Done!")


if __name__ == "__main__":
    main()
