#!/usr/bin/env python3
"""
Add popEVE scores from dbNSFP5.3.1a to existing TSV file
"""
import subprocess
import sys
import gzip

def get_popeve_from_dbnsfp(chrom, pos, ref, alt, dbnsfp_file):
    """Query dbNSFP for popEVE scores using tabix"""
    # Remove 'chr' prefix for dbNSFP query
    query_chrom = chrom.replace('chr', '')
    
    try:
        cmd = f"tabix {dbnsfp_file} {query_chrom}:{pos}-{pos}"
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=10)
        
        if result.returncode != 0 or not result.stdout.strip():
            return None, None, None
        
        for line in result.stdout.strip().split('\n'):
            fields = line.split('\t')
            if len(fields) > 3:
                db_ref = fields[2]
                db_alt = fields[3]
                if db_ref == ref and db_alt == alt:
                    # Get popEVE columns (indices from header)
                    # We'll return the values
                    return fields
        return None
    except Exception as e:
        return None

def main():
    input_tsv = sys.argv[1]
    output_tsv = sys.argv[2]
    dbnsfp_file = "/data/extradrive2/NGS/reference/dbNSFP5.3.1a_grch38.gz"
    
    # First, get dbNSFP header to find popEVE column indices
    print("Getting dbNSFP header...")
    cmd = f"zcat {dbnsfp_file} | head -1"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    dbnsfp_header = result.stdout.strip().split('\t')
    
    # Find popEVE column indices
    popeve_score_idx = None
    popeve_pred_idx = None
    popeve_rankscore_idx = None
    
    for i, col in enumerate(dbnsfp_header):
        if col == 'popEVE_score':
            popeve_score_idx = i
        elif col == 'popEVE_pred':
            popeve_pred_idx = i
        elif col == 'popEVE_converted_rankscore':
            popeve_rankscore_idx = i
    
    print(f"popEVE_score index: {popeve_score_idx}")
    print(f"popEVE_pred index: {popeve_pred_idx}")
    print(f"popEVE_rankscore index: {popeve_rankscore_idx}")
    
    # Process input TSV
    print(f"Processing {input_tsv}...")
    
    with open(input_tsv, 'r') as fin, open(output_tsv, 'w') as fout:
        header = fin.readline().strip()
        # Add new columns
        fout.write(header + '\tpopEVE_score\tpopEVE_pred\tpopEVE_rankscore\n')
        
        line_count = 0
        match_count = 0
        
        for line in fin:
            line_count += 1
            if line_count % 500 == 0:
                print(f"Processed {line_count} lines, {match_count} matches...")
            
            fields = line.strip().split('\t')
            chrom = fields[0]
            pos = fields[1]
            ref = fields[3]
            alt = fields[4]
            
            # Query dbNSFP
            db_fields = get_popeve_from_dbnsfp(chrom, pos, ref, alt, dbnsfp_file)
            
            if db_fields and len(db_fields) > max(popeve_score_idx, popeve_pred_idx, popeve_rankscore_idx):
                popeve_score = db_fields[popeve_score_idx] if db_fields[popeve_score_idx] != '.' else ''
                popeve_pred = db_fields[popeve_pred_idx] if db_fields[popeve_pred_idx] != '.' else ''
                popeve_rankscore = db_fields[popeve_rankscore_idx] if db_fields[popeve_rankscore_idx] != '.' else ''
                match_count += 1
            else:
                popeve_score = ''
                popeve_pred = ''
                popeve_rankscore = ''
            
            fout.write(line.strip() + f'\t{popeve_score}\t{popeve_pred}\t{popeve_rankscore}\n')
    
    print(f"Done! Processed {line_count} variants, {match_count} with popEVE scores")
    print(f"Output: {output_tsv}")

if __name__ == '__main__':
    main()
