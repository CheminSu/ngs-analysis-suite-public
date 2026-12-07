#!/usr/bin/env python3
"""
SpliceAI PyTorch GPU - Fixed Weight Conversion
RTX 5090 (Compute Capability 12.0) 対応

正確なKeras→PyTorch重み変換
"""

import os
os.environ['TF_CPP_MIN_LOG_LEVEL'] = '3'
# DO NOT set CUDA_VISIBLE_DEVICES here - it affects PyTorch too

import sys
import argparse
import numpy as np
import torch
import torch.nn as nn
from pathlib import Path
from pyfaidx import Fasta
import pysam
import h5py
import time

# Force CUDA for PyTorch (TensorFlow is not used in this script)
torch_device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')


class ResidualUnit(nn.Module):
    """SpliceAI Residual Unit - 2 BN + 2 Conv"""
    def __init__(self, L, W, AR):
        super().__init__()
        padding = (W - 1) * AR // 2
        self.bn1 = nn.BatchNorm1d(L, eps=0.001, momentum=0.01)
        self.conv1 = nn.Conv1d(L, L, W, padding=padding, dilation=AR)
        self.bn2 = nn.BatchNorm1d(L, eps=0.001, momentum=0.01)
        self.conv2 = nn.Conv1d(L, L, W, padding=padding, dilation=AR)

    def forward(self, x):
        out = self.conv1(torch.relu(self.bn1(x)))
        out = self.conv2(torch.relu(self.bn2(out)))
        return x + out


class SpliceAINet(nn.Module):
    """
    SpliceAI Model - Exact Architecture Match

    Structure:
    - conv1d_1: Input (4 -> 32)
    - conv1d_2: Skip connection init
    - Residual blocks: 4 groups of 4 blocks each
      - Group 1: W=11, AR=1 (conv1d_3-10)
      - Group 2: W=11, AR=4 (conv1d_12-19)
      - Group 3: W=21, AR=10 (conv1d_21-28)
      - Group 4: W=41, AR=25 (conv1d_30-37)
    - Skip convs after each group: conv1d_11, 20, 29, 38
    - Final: conv1d_39 (32 -> 3)
    """
    def __init__(self, L=32):
        super().__init__()

        self.CL = 10000

        # Input convolution (conv1d_1)
        self.conv_input = nn.Conv1d(4, L, 1)
        # Skip init convolution (conv1d_2)
        self.conv_skip_init = nn.Conv1d(L, L, 1)

        # Residual groups
        # Group 1: W=11, AR=1 (4 blocks, each with 2 BN + 2 Conv)
        self.group1 = nn.ModuleList([ResidualUnit(L, 11, 1) for _ in range(4)])
        self.skip1 = nn.Conv1d(L, L, 1)  # conv1d_11

        # Group 2: W=11, AR=4
        self.group2 = nn.ModuleList([ResidualUnit(L, 11, 4) for _ in range(4)])
        self.skip2 = nn.Conv1d(L, L, 1)  # conv1d_20

        # Group 3: W=21, AR=10
        self.group3 = nn.ModuleList([ResidualUnit(L, 21, 10) for _ in range(4)])
        self.skip3 = nn.Conv1d(L, L, 1)  # conv1d_29

        # Group 4: W=41, AR=25
        self.group4 = nn.ModuleList([ResidualUnit(L, 41, 25) for _ in range(4)])
        self.skip4 = nn.Conv1d(L, L, 1)  # conv1d_38

        # Output (conv1d_39)
        self.conv_output = nn.Conv1d(L, 3, 1)

    def forward(self, x):
        # x: (batch, 4, seq_len)
        conv = self.conv_input(x)
        skip = self.conv_skip_init(conv)

        # Group 1
        for block in self.group1:
            conv = block(conv)
        skip = skip + self.skip1(conv)

        # Group 2
        for block in self.group2:
            conv = block(conv)
        skip = skip + self.skip2(conv)

        # Group 3
        for block in self.group3:
            conv = block(conv)
        skip = skip + self.skip3(conv)

        # Group 4
        for block in self.group4:
            conv = block(conv)
        skip = skip + self.skip4(conv)

        # Crop to CL
        if skip.size(2) > self.CL:
            start = (skip.size(2) - self.CL) // 2
            skip = skip[:, :, start:start + self.CL]

        out = self.conv_output(skip)
        out = torch.softmax(out, dim=1)

        return out.transpose(1, 2)


def load_weights_from_keras(model, keras_path):
    """Load Keras weights into PyTorch model with exact mapping"""

    print(f"Loading weights from: {keras_path}")

    with h5py.File(keras_path, 'r') as f:
        # Helper to load weights
        def get_conv_weights(name):
            """Get conv weights and transpose to PyTorch format"""
            kernel_path = f'model_weights/{name}/{name}/kernel:0'
            bias_path = f'model_weights/{name}/{name}/bias:0'
            kernel = np.array(f[kernel_path])
            bias = np.array(f[bias_path])
            # Keras: (kernel_size, in_ch, out_ch) -> PyTorch: (out_ch, in_ch, kernel_size)
            kernel = kernel.transpose(2, 1, 0)
            return torch.from_numpy(kernel.copy()), torch.from_numpy(bias.copy())

        def get_bn_weights(name):
            """Get batch norm weights"""
            gamma = np.array(f[f'model_weights/{name}/{name}/gamma:0'])
            beta = np.array(f[f'model_weights/{name}/{name}/beta:0'])
            mean = np.array(f[f'model_weights/{name}/{name}/moving_mean:0'])
            var = np.array(f[f'model_weights/{name}/{name}/moving_variance:0'])
            return (torch.from_numpy(gamma.copy()),
                    torch.from_numpy(beta.copy()),
                    torch.from_numpy(mean.copy()),
                    torch.from_numpy(var.copy()))

        def load_bn(module, name):
            """Load BN weights into module"""
            gamma, beta, mean, var = get_bn_weights(name)
            module.weight.data = gamma
            module.bias.data = beta
            module.running_mean.data = mean
            module.running_var.data = var

        def load_conv(module, name):
            """Load conv weights into module"""
            kernel, bias = get_conv_weights(name)
            module.weight.data = kernel
            module.bias.data = bias

        # Helper to move tensor to device
        def to_device(t):
            return t.to(torch_device)

        # Load input/skip convolutions
        load_conv(model.conv_input, 'conv1d_1')
        load_conv(model.conv_skip_init, 'conv1d_2')

        # Load residual groups
        # Group 1: conv1d_3-10, bn_1-8
        conv_idx = 3
        bn_idx = 1
        for i, block in enumerate(model.group1):
            load_bn(block.bn1, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv1, f'conv1d_{conv_idx}')
            conv_idx += 1
            load_bn(block.bn2, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv2, f'conv1d_{conv_idx}')
            conv_idx += 1
        load_conv(model.skip1, f'conv1d_{conv_idx}')  # conv1d_11
        conv_idx += 1

        # Group 2: conv1d_12-19, bn_9-16
        for i, block in enumerate(model.group2):
            load_bn(block.bn1, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv1, f'conv1d_{conv_idx}')
            conv_idx += 1
            load_bn(block.bn2, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv2, f'conv1d_{conv_idx}')
            conv_idx += 1
        load_conv(model.skip2, f'conv1d_{conv_idx}')  # conv1d_20
        conv_idx += 1

        # Group 3: conv1d_21-28, bn_17-24
        for i, block in enumerate(model.group3):
            load_bn(block.bn1, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv1, f'conv1d_{conv_idx}')
            conv_idx += 1
            load_bn(block.bn2, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv2, f'conv1d_{conv_idx}')
            conv_idx += 1
        load_conv(model.skip3, f'conv1d_{conv_idx}')  # conv1d_29
        conv_idx += 1

        # Group 4: conv1d_30-37, bn_25-32
        for i, block in enumerate(model.group4):
            load_bn(block.bn1, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv1, f'conv1d_{conv_idx}')
            conv_idx += 1
            load_bn(block.bn2, f'batch_normalization_{bn_idx}')
            bn_idx += 1
            load_conv(block.conv2, f'conv1d_{conv_idx}')
            conv_idx += 1
        load_conv(model.skip4, f'conv1d_{conv_idx}')  # conv1d_38
        conv_idx += 1

        # Output convolution (conv1d_39)
        load_conv(model.conv_output, f'conv1d_{conv_idx}')

    print(f"  Loaded successfully! (conv_idx={conv_idx}, bn_idx={bn_idx-1})")
    # Move model back to GPU after loading CPU weights
    model = model.to(torch_device)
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
    """SpliceAI GPU Annotator with proper weight loading"""

    def __init__(self, reference_fasta, annotation='grch38', distance=50):
        self.distance = distance
        self.context = 5000
        self.ref = Fasta(reference_fasta)
        self.genes = self._load_annotation(annotation)

        print(f"\n{'='*60}")
        print("SpliceAI PyTorch GPU Annotator (Fixed)")
        print(f"{'='*60}")
        print(f"Device: {torch_device}")
        if torch.cuda.is_available():
            print(f"GPU: {torch.cuda.get_device_name(0)}")

        # Load 5 ensemble models
        self.models = []
        keras_dir = Path.home() / 'miniconda3/envs/openspliceai/lib/python3.10/site-packages/spliceai/models'

        print(f"\nLoading ensemble models...")
        for i in range(1, 6):
            keras_path = keras_dir / f'spliceai{i}.h5'
            if keras_path.exists():
                model = SpliceAINet(L=32).to(torch_device)
                model = load_weights_from_keras(model, str(keras_path))
                model.eval()
                self.models.append(model)
            else:
                print(f"  Model {i}: Not found")

        if not self.models:
            raise RuntimeError("No SpliceAI models found!")

        print(f"\nLoaded {len(self.models)} models")

        # Test prediction
        self._test_model()

    def _test_model(self):
        """Test model with dummy input"""
        print("\nTesting model...")
        test_seq = 'A' * 10000
        test_enc = torch.from_numpy(one_hot_encode(test_seq)).unsqueeze(0).to(torch_device)
        with torch.no_grad():
            out = self.models[0](test_enc)
        print(f"  Output shape: {out.shape}")
        print(f"  Output range: [{out.min().item():.4f}, {out.max().item():.4f}]")
        print(f"  Sum of probabilities (should be ~1): {out[0, 0, :].sum().item():.4f}")

    def _load_annotation(self, annotation):
        genes = {}
        ann_paths = [
            Path.home() / f'miniconda3/envs/openspliceai/lib/python3.10/site-packages/spliceai/annotations/{annotation}.txt',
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
                                'name': name, 'start': int(tx_start), 'end': int(tx_end)
                            })
                break
        return genes

    def get_gene_name(self, chrom, pos):
        for c in [chrom, 'chr' + chrom, chrom.replace('chr', '')]:
            if c in self.genes:
                for gene in self.genes[c]:
                    if gene['start'] <= pos <= gene['end']:
                        return gene['name']
        return '.'

    def predict(self, chrom, pos, ref, alt):
        try:
            ref_chrom = chrom
            for c in [chrom, chrom.replace('chr', ''), 'chr' + chrom]:
                if c in self.ref:
                    ref_chrom = c
                    break

            start = max(0, pos - 1 - self.context)
            end = pos - 1 + len(ref) + self.context
            ref_seq = str(self.ref[ref_chrom][start:end]).upper()

            var_pos = pos - 1 - start
            alt_seq = ref_seq[:var_pos] + alt + ref_seq[var_pos + len(ref):]

            max_len = max(len(ref_seq), len(alt_seq))
            ref_seq = ref_seq.ljust(max_len, 'N')
            alt_seq = alt_seq.ljust(max_len, 'N')

            ref_enc = torch.from_numpy(one_hot_encode(ref_seq)).unsqueeze(0).to(torch_device)
            alt_enc = torch.from_numpy(one_hot_encode(alt_seq)).unsqueeze(0).to(torch_device)

            all_deltas = []
            with torch.no_grad():
                for model in self.models:
                    ref_pred = model(ref_enc)[0].cpu().numpy()
                    alt_pred = model(alt_enc)[0].cpu().numpy()
                    delta = alt_pred - ref_pred
                    all_deltas.append(delta)

            delta = np.mean(all_deltas, axis=0)

            center = len(delta) // 2
            start_idx = max(0, center - self.distance)
            end_idx = min(len(delta), center + self.distance + 1)

            DS_AG = float(np.max(np.maximum(delta[start_idx:end_idx, 0], 0)))
            DS_AL = float(np.abs(np.min(np.minimum(delta[start_idx:end_idx, 0], 0))))
            DS_DG = float(np.max(np.maximum(delta[start_idx:end_idx, 1], 0)))
            DS_DL = float(np.abs(np.min(np.minimum(delta[start_idx:end_idx, 1], 0))))

            DP_AG = int(np.argmax(delta[start_idx:end_idx, 0]) - self.distance)
            DP_AL = int(np.argmin(delta[start_idx:end_idx, 0]) - self.distance)
            DP_DG = int(np.argmax(delta[start_idx:end_idx, 1]) - self.distance)
            DP_DL = int(np.argmin(delta[start_idx:end_idx, 1]) - self.distance)

            gene = self.get_gene_name(chrom, pos)

            # Only annotate if there's meaningful delta
            max_delta = max(DS_AG, DS_AL, DS_DG, DS_DL)
            if max_delta > 0.001:  # Threshold for meaningful prediction
                return f"{gene}|{DS_AG:.2f}|{DS_AL:.2f}|{DS_DG:.2f}|{DS_DL:.2f}|{DP_AG}|{DP_AL}|{DP_DG}|{DP_DL}"
            return None

        except Exception as e:
            return None


def annotate_vcf(input_vcf, output_vcf, reference, annotation='grch38', distance=50):
    start_time = time.time()
    annotator = SpliceAIAnnotator(reference, annotation, distance)

    vcf_in = pysam.VariantFile(input_vcf)
    vcf_in.header.info.add('SpliceAI', '.', 'String',
        'SpliceAI variant effect. Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL')
    vcf_out = pysam.VariantFile(output_vcf, 'w', header=vcf_in.header)

    total = 0
    annotated = 0

    print(f"\nProcessing: {input_vcf}")
    print(f"Output: {output_vcf}\n")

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
            print(f"Processed: {total:,} | Annotated: {annotated:,} | Rate: {rate:.1f}/sec")

    vcf_in.close()
    vcf_out.close()

    elapsed = time.time() - start_time
    print(f"\n{'='*60}")
    print(f"Complete!")
    print(f"Total: {total:,} | Annotated: {annotated:,}")
    print(f"Time: {elapsed:.1f}s ({elapsed/60:.1f}m)")
    print(f"{'='*60}")


def main():
    parser = argparse.ArgumentParser(description='SpliceAI PyTorch GPU (Fixed)')
    parser.add_argument('-I', '--input', required=True)
    parser.add_argument('-O', '--output', required=True)
    parser.add_argument('-R', '--reference', required=True)
    parser.add_argument('-A', '--annotation', default='grch38')
    parser.add_argument('-D', '--distance', type=int, default=50)
    args = parser.parse_args()
    annotate_vcf(args.input, args.output, args.reference, args.annotation, args.distance)


if __name__ == '__main__':
    main()
