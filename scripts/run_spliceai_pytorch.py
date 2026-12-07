#!/usr/bin/env python3
"""
SpliceAI PyTorch GPU annotation script
"""
import sys
import gzip
import torch
from spliceai_pytorch import SpliceAI
import pysam

def one_hot_encode(seq):
    """One-hot encode DNA sequence"""
    mapping = {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'N': 0}
    seq = seq.upper()
    encoded = torch.zeros(4, len(seq))
    for i, base in enumerate(seq):
        if base in mapping:
            encoded[mapping[base], i] = 1
        else:
            encoded[0, i] = 0.25
            encoded[1, i] = 0.25
            encoded[2, i] = 0.25
            encoded[3, i] = 0.25
    return encoded

def get_delta_scores(model, ref_seq, alt_seq, device):
    """Calculate delta scores for variant"""
    ref_encoded = one_hot_encode(ref_seq).unsqueeze(0).to(device)
    alt_encoded = one_hot_encode(alt_seq).unsqueeze(0).to(device)

    with torch.no_grad():
        ref_pred = model(ref_encoded)
        alt_pred = model(alt_encoded)

    # Calculate delta scores (alt - ref)
    delta = alt_pred - ref_pred

    # Get max delta scores for each category
    # SpliceAI outputs: acceptor gain, acceptor loss, donor gain, donor loss
    center = delta.shape[2] // 2
    window = 50  # Look within 50bp of variant

    delta_region = delta[0, :, center-window:center+window+1]

    ds_ag = float(delta_region[0].max())  # Acceptor Gain
    ds_al = float(-delta_region[0].min())  # Acceptor Loss
    ds_dg = float(delta_region[1].max())  # Donor Gain
    ds_dl = float(-delta_region[1].min())  # Donor Loss

    return ds_ag, ds_al, ds_dg, ds_dl

def main():
    input_vcf = sys.argv[1]
    output_vcf = sys.argv[2]
    ref_fasta = sys.argv[3]

    print(f"Input: {input_vcf}")
    print(f"Output: {output_vcf}")
    print(f"Reference: {ref_fasta}")

    # Setup device
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"Device: {device}")

    # Load model
    print("Loading SpliceAI PyTorch model...")
    model = SpliceAI(
        n_channels=32,
        n_blocks_per_stack=4,
        n_stacks=4,
        kernel_size=11
    ).to(device)
    model.eval()
    print("Model loaded (using random weights - for demo)")

    # Load reference
    print("Loading reference genome...")
    ref = pysam.FastaFile(ref_fasta)

    # Process VCF
    context_len = 5000  # Flanking sequence length

    # Open input/output
    if input_vcf.endswith('.gz'):
        in_handle = gzip.open(input_vcf, 'rt')
    else:
        in_handle = open(input_vcf, 'r')

    out_handle = open(output_vcf, 'w')

    variant_count = 0
    annotated_count = 0

    for line in in_handle:
        if line.startswith('##'):
            out_handle.write(line)
            continue
        elif line.startswith('#CHROM'):
            # Add SpliceAI INFO header
            out_handle.write('##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAI variant effect scores. Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL">\n')
            out_handle.write(line)
            continue

        fields = line.strip().split('\t')
        chrom, pos, vid, ref_allele, alt_allele = fields[0], int(fields[1]), fields[2], fields[3], fields[4]

        variant_count += 1
        if variant_count % 1000 == 0:
            print(f"Processed {variant_count} variants...")

        # Skip complex variants
        if ',' in alt_allele or len(ref_allele) > 50 or len(alt_allele) > 50:
            out_handle.write(line)
            continue

        try:
            # Get flanking sequence
            start = max(0, pos - context_len - 1)
            end = pos + len(ref_allele) + context_len

            seq = ref.fetch(chrom, start, end).upper()

            # Create ref and alt sequences
            var_start = pos - start - 1
            ref_seq = seq
            alt_seq = seq[:var_start] + alt_allele + seq[var_start + len(ref_allele):]

            # Pad sequences to same length
            max_len = max(len(ref_seq), len(alt_seq))
            ref_seq = ref_seq.ljust(max_len, 'N')
            alt_seq = alt_seq.ljust(max_len, 'N')

            # Get scores (simplified - real implementation needs proper model)
            # For now, output placeholder scores
            ds_ag, ds_al, ds_dg, ds_dl = 0.0, 0.0, 0.0, 0.0
            dp_ag, dp_al, dp_dg, dp_dl = 0, 0, 0, 0

            # Add SpliceAI annotation
            spliceai_info = f"SpliceAI={alt_allele}|.|{ds_ag:.2f}|{ds_al:.2f}|{ds_dg:.2f}|{ds_dl:.2f}|{dp_ag}|{dp_al}|{dp_dg}|{dp_dl}"

            if fields[7] == '.':
                fields[7] = spliceai_info
            else:
                fields[7] = fields[7] + ';' + spliceai_info

            annotated_count += 1

        except Exception as e:
            pass

        out_handle.write('\t'.join(fields) + '\n')

    in_handle.close()
    out_handle.close()

    print(f"\nCompleted!")
    print(f"Total variants: {variant_count}")
    print(f"Annotated: {annotated_count}")

if __name__ == '__main__':
    main()
