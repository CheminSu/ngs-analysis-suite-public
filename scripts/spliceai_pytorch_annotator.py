#!/usr/bin/env python3
"""
SpliceAI PyTorch GPU Annotator - Complete Implementation
RTX 5090 (Compute Capability 12.0) 対応

正確なKeras→PyTorch重み変換と高速GPU推論
"""

import os
os.environ['TF_CPP_MIN_LOG_LEVEL'] = '3'
os.environ['CUDA_VISIBLE_DEVICES_TF'] = ''  # TensorFlowはCPUのみ

import sys
import argparse
import numpy as np
import torch
import torch.nn as nn
from pathlib import Path
from pyfaidx import Fasta
import pysam
import h5py
from collections import OrderedDict
import time

# CUDA設定
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')


class ResidualUnit(nn.Module):
    """SpliceAI Residual Unit"""
    def __init__(self, L, W, AR):
        super().__init__()
        self.bn1 = nn.BatchNorm1d(L, eps=0.001, momentum=0.01)
        self.conv1 = nn.Conv1d(L, L, W, padding='same', dilation=AR)
        self.bn2 = nn.BatchNorm1d(L, eps=0.001, momentum=0.01)
        self.conv2 = nn.Conv1d(L, L, W, padding='same', dilation=AR)

    def forward(self, x):
        out = self.conv1(torch.relu(self.bn1(x)))
        out = self.conv2(torch.relu(self.bn2(out)))
        return x + out


class SpliceAINet(nn.Module):
    """SpliceAI Neural Network - PyTorch Implementation"""

    def __init__(self, L=32, W=None, AR=None):
        super().__init__()

        if W is None:
            W = [11, 11, 11, 11, 21, 21, 21, 21, 41, 41, 41, 41]
        if AR is None:
            AR = [1, 1, 1, 1, 4, 4, 4, 4, 10, 10, 10, 10]

        self.CL = 10000  # Context length

        # Initial convolutions
        self.conv_init = nn.Conv1d(4, L, 1, bias=True)
        self.conv_skip = nn.Conv1d(L, L, 1, bias=True)

        # Residual blocks (12 blocks)
        self.blocks = nn.ModuleList()
        for w, ar in zip(W, AR):
            self.blocks.append(ResidualUnit(L, w, ar))

        # Skip connections (after every 4 blocks)
        self.skip_convs = nn.ModuleList([
            nn.Conv1d(L, L, 1, bias=True) for _ in range(3)
        ])

        # Final output
        self.conv_final = nn.Conv1d(L, 3, 1, bias=True)

    def forward(self, x):
        # x: (batch, 4, seq_len)
        conv = self.conv_init(x)
        skip = self.conv_skip(conv)

        for i, block in enumerate(self.blocks):
            conv = block(conv)
            if (i + 1) % 4 == 0:
                skip = skip + self.skip_convs[i // 4](conv)

        # Crop to center
        if x.size(2) > self.CL:
            start = (x.size(2) - self.CL) // 2
            skip = skip[:, :, start:start + self.CL]

        out = self.conv_final(skip)
        out = torch.softmax(out, dim=1)

        return out.transpose(1, 2)


def load_keras_weights_precise(model, keras_h5_path):
    """
    精密なKeras→PyTorch重み変換
    """
    print(f"  Loading weights from: {keras_h5_path}")

    with h5py.File(keras_h5_path, 'r') as f:
        # Get all weights
        weights = {}

        def collect_weights(name, obj):
            if isinstance(obj, h5py.Dataset):
                weights[name] = np.array(obj)

        f.visititems(collect_weights)

    # Helper to find weights by pattern
    def find_weight(pattern):
        for key, val in weights.items():
            if pattern in key:
                return val
        return None

    # Initial convolutions
    # conv1d (first) -> conv_init
    kernel = find_weight('conv1d/conv1d/kernel')
    bias = find_weight('conv1d/conv1d/bias')
    if kernel is not None:
        model.conv_init.weight.data = torch.from_numpy(kernel.transpose(2, 1, 0))
    if bias is not None:
        model.conv_init.bias.data = torch.from_numpy(bias)

    # conv1d_1 -> conv_skip
    kernel = find_weight('conv1d_1/conv1d_1/kernel')
    bias = find_weight('conv1d_1/conv1d_1/bias')
    if kernel is not None:
        model.conv_skip.weight.data = torch.from_numpy(kernel.transpose(2, 1, 0))
    if bias is not None:
        model.conv_skip.bias.data = torch.from_numpy(bias)

    # Residual blocks
    # Each block has 2 BN layers and 2 Conv layers
    # Keras naming: batch_normalization_1, conv1d_2, batch_normalization_2, conv1d_3, ...
    for block_idx in range(12):
        block = model.blocks[block_idx]

        # BN1
        bn1_idx = block_idx * 2 + 1
        gamma = find_weight(f'batch_normalization_{bn1_idx}/batch_normalization_{bn1_idx}/gamma')
        beta = find_weight(f'batch_normalization_{bn1_idx}/batch_normalization_{bn1_idx}/beta')
        mean = find_weight(f'batch_normalization_{bn1_idx}/batch_normalization_{bn1_idx}/moving_mean')
        var = find_weight(f'batch_normalization_{bn1_idx}/batch_normalization_{bn1_idx}/moving_variance')

        if gamma is not None:
            block.bn1.weight.data = torch.from_numpy(gamma)
        if beta is not None:
            block.bn1.bias.data = torch.from_numpy(beta)
        if mean is not None:
            block.bn1.running_mean.data = torch.from_numpy(mean)
        if var is not None:
            block.bn1.running_var.data = torch.from_numpy(var)

        # Conv1
        conv1_idx = block_idx * 2 + 2
        kernel = find_weight(f'conv1d_{conv1_idx}/conv1d_{conv1_idx}/kernel')
        bias = find_weight(f'conv1d_{conv1_idx}/conv1d_{conv1_idx}/bias')
        if kernel is not None:
            block.conv1.weight.data = torch.from_numpy(kernel.transpose(2, 1, 0))
        if bias is not None:
            block.conv1.bias.data = torch.from_numpy(bias)

        # BN2
        bn2_idx = block_idx * 2 + 2
        gamma = find_weight(f'batch_normalization_{bn2_idx}/batch_normalization_{bn2_idx}/gamma')
        beta = find_weight(f'batch_normalization_{bn2_idx}/batch_normalization_{bn2_idx}/beta')
        mean = find_weight(f'batch_normalization_{bn2_idx}/batch_normalization_{bn2_idx}/moving_mean')
        var = find_weight(f'batch_normalization_{bn2_idx}/batch_normalization_{bn2_idx}/moving_variance')

        if gamma is not None:
            block.bn2.weight.data = torch.from_numpy(gamma)
        if beta is not None:
            block.bn2.bias.data = torch.from_numpy(beta)
        if mean is not None:
            block.bn2.running_mean.data = torch.from_numpy(mean)
        if var is not None:
            block.bn2.running_var.data = torch.from_numpy(var)

        # Conv2
        conv2_idx = block_idx * 2 + 3
        kernel = find_weight(f'conv1d_{conv2_idx}/conv1d_{conv2_idx}/kernel')
        bias = find_weight(f'conv1d_{conv2_idx}/conv1d_{conv2_idx}/bias')
        if kernel is not None:
            block.conv2.weight.data = torch.from_numpy(kernel.transpose(2, 1, 0))
        if bias is not None:
            block.conv2.bias.data = torch.from_numpy(bias)

    # Skip convolutions (conv1d_26, conv1d_27, conv1d_28)
    for i, skip_conv in enumerate(model.skip_convs):
        skip_idx = 26 + i
        kernel = find_weight(f'conv1d_{skip_idx}/conv1d_{skip_idx}/kernel')
        bias = find_weight(f'conv1d_{skip_idx}/conv1d_{skip_idx}/bias')
        if kernel is not None:
            skip_conv.weight.data = torch.from_numpy(kernel.transpose(2, 1, 0))
        if bias is not None:
            skip_conv.bias.data = torch.from_numpy(bias)

    # Final convolution (conv1d_29)
    kernel = find_weight('conv1d_29/conv1d_29/kernel')
    bias = find_weight('conv1d_29/conv1d_29/bias')
    if kernel is not None:
        model.conv_final.weight.data = torch.from_numpy(kernel.transpose(2, 1, 0))
    if bias is not None:
        model.conv_final.bias.data = torch.from_numpy(bias)

    return model


def one_hot_encode(seq):
    """DNA to one-hot"""
    mapping = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    seq = seq.upper()
    encoded = np.zeros((4, len(seq)), dtype=np.float32)
    for i, base in enumerate(seq):
        if base in mapping:
            encoded[mapping[base], i] = 1.0
    return encoded


class SpliceAIAnnotator:
    """SpliceAI GPU Annotator"""

    def __init__(self, reference_fasta, annotation='grch38', distance=50):
        self.distance = distance
        self.context = 5000  # Flanking sequence
        self.ref = Fasta(reference_fasta)

        # Load annotation
        self.genes = self._load_annotation(annotation)

        # Initialize models
        print(f"\n{'='*60}")
        print("SpliceAI PyTorch GPU Annotator")
        print(f"{'='*60}")
        print(f"Device: {device}")
        if torch.cuda.is_available():
            print(f"GPU: {torch.cuda.get_device_name(0)}")
            print(f"CUDA Version: {torch.version.cuda}")

        # Load 5 ensemble models
        self.models = []
        keras_model_dir = Path.home() / 'miniconda3/envs/openspliceai/lib/python3.10/site-packages/spliceai/models'

        print(f"\nLoading SpliceAI ensemble models...")
        for i in range(1, 6):
            keras_path = keras_model_dir / f'spliceai{i}.h5'
            if keras_path.exists():
                model = SpliceAINet(L=32).to(device)
                model = load_keras_weights_precise(model, str(keras_path))
                model.eval()
                self.models.append(model)
                print(f"  Model {i}: Loaded")
            else:
                print(f"  Model {i}: Not found at {keras_path}")

        if not self.models:
            raise RuntimeError("No SpliceAI models found!")

        print(f"\nLoaded {len(self.models)} models for ensemble prediction")

    def _load_annotation(self, annotation):
        """Load gene annotation"""
        genes = {}
        ann_paths = [
            Path.home() / f'miniconda3/envs/openspliceai/lib/python3.10/site-packages/spliceai/annotations/{annotation}.txt',
            Path('/home/user/NGS/tools/ensembl-vep/.vep/spliceai') / f'{annotation}.txt',
        ]

        for ann_path in ann_paths:
            if ann_path.exists():
                print(f"Loading annotation: {ann_path}")
                with open(ann_path) as f:
                    for line in f:
                        if line.startswith('#'):
                            continue
                        parts = line.strip().split('\t')
                        if len(parts) >= 6:
                            name, chrom, strand, tx_start, tx_end, _ = parts[:6]
                            genes.setdefault(chrom, []).append({
                                'name': name,
                                'strand': strand,
                                'start': int(tx_start),
                                'end': int(tx_end)
                            })
                break

        return genes

    def get_gene_name(self, chrom, pos):
        """Get gene at position"""
        for c in [chrom, 'chr' + chrom, chrom.replace('chr', '')]:
            if c in self.genes:
                for gene in self.genes[c]:
                    if gene['start'] <= pos <= gene['end']:
                        return gene['name']
        return '.'

    def predict(self, chrom, pos, ref, alt):
        """Predict splice effect with ensemble"""
        try:
            # Handle chromosome naming
            ref_chrom = chrom
            for c in [chrom, chrom.replace('chr', ''), 'chr' + chrom]:
                if c in self.ref:
                    ref_chrom = c
                    break

            # Get sequence
            start = max(0, pos - 1 - self.context)
            end = pos - 1 + len(ref) + self.context

            ref_seq = str(self.ref[ref_chrom][start:end]).upper()

            # Create alt sequence
            var_pos = pos - 1 - start
            alt_seq = ref_seq[:var_pos] + alt + ref_seq[var_pos + len(ref):]

            # Pad to same length
            max_len = max(len(ref_seq), len(alt_seq))
            ref_seq = ref_seq.ljust(max_len, 'N')
            alt_seq = alt_seq.ljust(max_len, 'N')

            # One-hot encode
            ref_enc = torch.from_numpy(one_hot_encode(ref_seq)).unsqueeze(0).to(device)
            alt_enc = torch.from_numpy(one_hot_encode(alt_seq)).unsqueeze(0).to(device)

            # Ensemble prediction
            all_deltas = []
            with torch.no_grad():
                for model in self.models:
                    ref_pred = model(ref_enc)[0].cpu().numpy()
                    alt_pred = model(alt_enc)[0].cpu().numpy()
                    delta = alt_pred - ref_pred
                    all_deltas.append(delta)

            # Average ensemble
            delta = np.mean(all_deltas, axis=0)

            # Calculate delta scores
            center = len(delta) // 2
            start_idx = max(0, center - self.distance)
            end_idx = min(len(delta), center + self.distance + 1)

            # Acceptor (idx 0), Donor (idx 1)
            DS_AG = float(np.max(np.maximum(delta[start_idx:end_idx, 0], 0)))
            DS_AL = float(np.abs(np.min(np.minimum(delta[start_idx:end_idx, 0], 0))))
            DS_DG = float(np.max(np.maximum(delta[start_idx:end_idx, 1], 0)))
            DS_DL = float(np.abs(np.min(np.minimum(delta[start_idx:end_idx, 1], 0))))

            DP_AG = int(np.argmax(delta[start_idx:end_idx, 0]) - self.distance)
            DP_AL = int(np.argmin(delta[start_idx:end_idx, 0]) - self.distance)
            DP_DG = int(np.argmax(delta[start_idx:end_idx, 1]) - self.distance)
            DP_DL = int(np.argmin(delta[start_idx:end_idx, 1]) - self.distance)

            gene = self.get_gene_name(chrom, pos)

            return f"{gene}|{DS_AG:.2f}|{DS_AL:.2f}|{DS_DG:.2f}|{DS_DL:.2f}|{DP_AG}|{DP_AL}|{DP_DG}|{DP_DL}"

        except Exception as e:
            return None


def annotate_vcf(input_vcf, output_vcf, reference, annotation='grch38', distance=50):
    """Main annotation function"""

    start_time = time.time()

    # Initialize
    annotator = SpliceAIAnnotator(reference, annotation, distance)

    # Open VCF
    vcf_in = pysam.VariantFile(input_vcf)

    # Add header
    vcf_in.header.info.add(
        'SpliceAI', '.', 'String',
        'SpliceAI variant effect prediction. '
        'Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL'
    )

    vcf_out = pysam.VariantFile(output_vcf, 'w', header=vcf_in.header)

    total = 0
    annotated = 0

    print(f"\nProcessing: {input_vcf}")
    print(f"Output: {output_vcf}")
    print()

    for record in vcf_in:
        total += 1

        annotations = []
        for alt in record.alts:
            if alt is None:
                continue

            result = annotator.predict(record.chrom, record.pos, record.ref, alt)
            if result:
                annotations.append(f"{alt}|{result}")
                annotated += 1

        if annotations:
            record.info['SpliceAI'] = annotations

        vcf_out.write(record)

        if total % 5000 == 0:
            elapsed = time.time() - start_time
            rate = total / elapsed
            print(f"Processed: {total:,} | Annotated: {annotated:,} | Rate: {rate:.1f} variants/sec")

    vcf_in.close()
    vcf_out.close()

    elapsed = time.time() - start_time
    print(f"\n{'='*60}")
    print(f"Complete!")
    print(f"Total variants: {total:,}")
    print(f"Annotated: {annotated:,}")
    print(f"Time: {elapsed:.1f} seconds ({elapsed/60:.1f} minutes)")
    print(f"Output: {output_vcf}")
    print(f"{'='*60}")


def main():
    parser = argparse.ArgumentParser(description='SpliceAI PyTorch GPU Annotator')
    parser.add_argument('-I', '--input', required=True, help='Input VCF')
    parser.add_argument('-O', '--output', required=True, help='Output VCF')
    parser.add_argument('-R', '--reference', required=True, help='Reference FASTA')
    parser.add_argument('-A', '--annotation', default='grch38', help='Annotation')
    parser.add_argument('-D', '--distance', type=int, default=50, help='Distance')

    args = parser.parse_args()

    annotate_vcf(args.input, args.output, args.reference, args.annotation, args.distance)


if __name__ == '__main__':
    main()
