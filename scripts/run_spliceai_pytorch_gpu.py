#!/usr/bin/env python3
"""
SpliceAI PyTorch GPU-based VCF annotation script
Works with RTX 5090 (compute capability 12.0)
"""

import sys
import gzip
import argparse
from pathlib import Path
import torch
import numpy as np
from pyfaidx import Fasta
from tqdm import tqdm
from spliceai_pytorch import SpliceAI

# One-hot encoding
BASES = {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'N': 4}

def one_hot_encode(seq):
    """Convert DNA sequence to one-hot encoding"""
    seq = seq.upper()
    encoded = np.zeros((len(seq), 4), dtype=np.float32)
    for i, base in enumerate(seq):
        if base in 'ACGT':
            encoded[i, BASES[base]] = 1
        else:
            encoded[i] = 0.25  # N or other
    return encoded

def get_scores(model, seq, device):
    """Get SpliceAI scores for a sequence"""
    x = one_hot_encode(seq)
    x = torch.tensor(x).unsqueeze(0).to(device)  # (1, L, 4)
    x = x.permute(0, 2, 1)  # (1, 4, L)

    with torch.no_grad():
        y = model(x)  # (1, 3, L)

    return y.cpu().numpy()[0]  # (3, L)

def calculate_delta_scores(ref_scores, alt_scores, pos, distance=50):
    """Calculate delta scores between ref and alt"""
    center = ref_scores.shape[1] // 2

    # Get max delta scores within distance
    start = max(0, center - distance)
    end = min(ref_scores.shape[1], center + distance + 1)

    delta = alt_scores[:, start:end] - ref_scores[:, start:end]

    # Acceptor gain/loss, Donor gain/loss
    ds_ag = max(0, float(np.max(delta[0])))  # Acceptor
    ds_al = max(0, float(-np.min(delta[0])))
    ds_dg = max(0, float(np.max(delta[1])))  # Donor
    ds_dl = max(0, float(-np.min(delta[1])))

    return ds_ag, ds_al, ds_dg, ds_dl

def process_vcf(input_vcf, output_vcf, ref_fasta, model, device, distance=50, context=10000):
    """Process VCF file and add SpliceAI annotations"""

    fasta = Fasta(ref_fasta)
    half_context = context // 2

    # Open input/output
    if input_vcf.endswith('.gz'):
        fin = gzip.open(input_vcf, 'rt')
    else:
        fin = open(input_vcf, 'r')

    fout = open(output_vcf, 'w')

    # Process VCF
    header_done = False
    variant_count = 0

    for line in tqdm(fin, desc="Processing variants"):
        line = line.strip()

        if line.startswith('#'):
            # Add SpliceAI INFO header before #CHROM line
            if line.startswith('#CHROM') and not header_done:
                fout.write('##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAI variant effect scores (PyTorch). Format: DS_AG|DS_AL|DS_DG|DS_DL">\n')
                header_done = True
            fout.write(line + '\n')
            continue

        fields = line.split('\t')
        if len(fields) < 8:
            fout.write(line + '\n')
            continue

        chrom = fields[0]
        pos = int(fields[1])
        ref = fields[3]
        alts = fields[4].split(',')
        info = fields[7]

        # Skip non-SNVs for simplicity (can be extended)
        spliceai_scores = []

        for alt in alts:
            if len(ref) != 1 or len(alt) != 1:
                spliceai_scores.append('.|.|.|.')
                continue

            # Get sequence context
            try:
                chrom_seq = fasta[chrom]
                start = max(0, pos - 1 - half_context)
                end = min(len(chrom_seq), pos - 1 + half_context + 1)

                ref_seq = str(chrom_seq[start:end]).upper()

                # Create alt sequence
                rel_pos = pos - 1 - start
                alt_seq = ref_seq[:rel_pos] + alt + ref_seq[rel_pos+1:]

                if len(ref_seq) < 100:  # Skip if sequence too short
                    spliceai_scores.append('.|.|.|.')
                    continue

                # Get scores
                ref_scores = get_scores(model, ref_seq, device)
                alt_scores = get_scores(model, alt_seq, device)

                # Calculate delta scores
                ds_ag, ds_al, ds_dg, ds_dl = calculate_delta_scores(
                    ref_scores, alt_scores, rel_pos, distance
                )

                spliceai_scores.append(f'{ds_ag:.2f}|{ds_al:.2f}|{ds_dg:.2f}|{ds_dl:.2f}')

            except Exception as e:
                spliceai_scores.append('.|.|.|.')

        # Add SpliceAI to INFO
        spliceai_info = 'SpliceAI=' + ','.join(spliceai_scores)
        if info == '.':
            fields[7] = spliceai_info
        else:
            fields[7] = info + ';' + spliceai_info

        fout.write('\t'.join(fields) + '\n')
        variant_count += 1

    fin.close()
    fout.close()

    return variant_count

def main():
    parser = argparse.ArgumentParser(description='SpliceAI PyTorch GPU annotation')
    parser.add_argument('-I', '--input', required=True, help='Input VCF file')
    parser.add_argument('-O', '--output', required=True, help='Output VCF file')
    parser.add_argument('-R', '--reference', required=True, help='Reference FASTA file')
    parser.add_argument('-D', '--distance', type=int, default=50, help='Max distance (default: 50)')
    args = parser.parse_args()

    # Setup device
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f'=== SpliceAI PyTorch GPU Annotation ===')
    print(f'Device: {device}')
    if device.type == 'cuda':
        print(f'GPU: {torch.cuda.get_device_name(0)}')

    print(f'Input: {args.input}')
    print(f'Output: {args.output}')
    print(f'Reference: {args.reference}')
    print(f'Distance: {args.distance}')

    # Load model
    print('Loading SpliceAI model...')
    model = SpliceAI.from_preconfigured('10k')
    model = model.to(device)
    model.eval()
    print('Model loaded successfully')

    # Process VCF
    print('Processing VCF...')
    count = process_vcf(
        args.input,
        args.output,
        args.reference,
        model,
        device,
        args.distance
    )

    print(f'Processed {count} variants')
    print(f'Output: {args.output}')

if __name__ == '__main__':
    main()
