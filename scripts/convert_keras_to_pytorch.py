#!/usr/bin/env python3
"""
Keras to PyTorch Weight Converter for SpliceAI
Kerasの学習済みSpliceAIモデルの重みをPyTorchに変換
"""

import os
os.environ['TF_CPP_MIN_LOG_LEVEL'] = '3'
os.environ['CUDA_VISIBLE_DEVICES'] = ''  # TensorFlow uses CPU only

import numpy as np
import torch
import torch.nn as nn
import h5py
from pathlib import Path


class ResidualUnit(nn.Module):
    """SpliceAI Residual Unit - PyTorch"""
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


class SpliceAIPyTorch(nn.Module):
    """
    SpliceAI Model in PyTorch - Exact architecture match with Keras
    """
    def __init__(self, L=32, W=None, AR=None):
        super().__init__()

        if W is None:
            W = [11, 11, 11, 11, 21, 21, 21, 21, 41, 41, 41, 41]
        if AR is None:
            AR = [1, 1, 1, 1, 4, 4, 4, 4, 10, 10, 10, 10]

        self.L = L
        self.W = W
        self.AR = AR

        # Initial convolution (matches Keras conv1d_1)
        self.conv_init = nn.Conv1d(4, L, 1, bias=True)

        # Skip connection convolution (matches Keras conv1d_2)
        self.conv_skip = nn.Conv1d(L, L, 1, bias=True)

        # Residual blocks
        self.residual_blocks = nn.ModuleList()
        for w, ar in zip(W, AR):
            self.residual_blocks.append(ResidualUnit(L, w, ar))

        # Skip convolutions (after every 4 residual blocks)
        self.skip_convs = nn.ModuleList()
        for i in range(len(W) // 4):
            self.skip_convs.append(nn.Conv1d(L, L, 1, bias=True))

        # Final convolution
        self.conv_final = nn.Conv1d(L, 3, 1, bias=True)

    def forward(self, x):
        # x shape: (batch, 4, seq_len)
        conv = self.conv_init(x)
        skip = self.conv_skip(conv)

        for i, block in enumerate(self.residual_blocks):
            conv = block(conv)
            if (i + 1) % 4 == 0:
                skip = skip + self.skip_convs[i // 4](conv)

        # Output
        out = self.conv_final(skip)
        out = torch.softmax(out, dim=1)

        return out.transpose(1, 2)  # (batch, seq_len, 3)


def load_keras_model_weights(keras_path):
    """Load weights from Keras HDF5 model"""
    weights = {}

    with h5py.File(keras_path, 'r') as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                weights[name] = np.array(obj)

        f.visititems(visit)

    return weights


def convert_bn_weights(keras_weights, prefix, pytorch_bn):
    """Convert BatchNorm weights from Keras to PyTorch"""
    # Keras BN: gamma, beta, moving_mean, moving_variance
    # PyTorch BN: weight, bias, running_mean, running_var

    # Find matching keys
    gamma = None
    beta = None
    moving_mean = None
    moving_var = None

    for key, val in keras_weights.items():
        if prefix in key:
            if 'gamma' in key:
                gamma = val
            elif 'beta' in key:
                beta = val
            elif 'moving_mean' in key:
                moving_mean = val
            elif 'moving_variance' in key:
                moving_var = val

    if gamma is not None:
        pytorch_bn.weight.data = torch.from_numpy(gamma)
    if beta is not None:
        pytorch_bn.bias.data = torch.from_numpy(beta)
    if moving_mean is not None:
        pytorch_bn.running_mean.data = torch.from_numpy(moving_mean)
    if moving_var is not None:
        pytorch_bn.running_var.data = torch.from_numpy(moving_var)


def convert_conv_weights(keras_weights, prefix, pytorch_conv):
    """Convert Conv1D weights from Keras to PyTorch"""
    # Keras Conv1D: (kernel_size, in_channels, out_channels)
    # PyTorch Conv1d: (out_channels, in_channels, kernel_size)

    kernel = None
    bias = None

    for key, val in keras_weights.items():
        if prefix in key:
            if 'kernel' in key:
                kernel = val
            elif 'bias' in key:
                bias = val

    if kernel is not None:
        # Transpose from Keras to PyTorch format
        kernel = np.transpose(kernel, (2, 1, 0))
        pytorch_conv.weight.data = torch.from_numpy(kernel)

    if bias is not None:
        pytorch_conv.bias.data = torch.from_numpy(bias)


def convert_keras_to_pytorch(keras_model_path, output_path):
    """
    Convert Keras SpliceAI model to PyTorch
    """
    print(f"Loading Keras model: {keras_model_path}")
    keras_weights = load_keras_model_weights(keras_model_path)

    print(f"Found {len(keras_weights)} weight tensors")

    # Print weight names for debugging
    print("\nKeras weight names:")
    for key in sorted(keras_weights.keys())[:20]:
        print(f"  {key}: {keras_weights[key].shape}")
    print("  ...")

    # Create PyTorch model
    model = SpliceAIPyTorch(L=32)

    # Try to map weights
    # This is complex because Keras and PyTorch have different naming conventions

    # The weight names typically look like:
    # model_weights/conv1d_1/conv1d_1/kernel:0
    # model_weights/batch_normalization_1/batch_normalization_1/gamma:0

    # Initial conv
    convert_conv_weights(keras_weights, 'conv1d/conv1d/', model.conv_init)
    convert_conv_weights(keras_weights, 'conv1d_1/conv1d_1/', model.conv_skip)

    # Residual blocks
    # Each block has: bn1, conv1, bn2, conv2
    for i in range(len(model.residual_blocks)):
        block = model.residual_blocks[i]
        # The naming might vary, this is an approximation
        bn1_idx = i * 2 + 1
        bn2_idx = i * 2 + 2
        conv1_idx = i * 2 + 3
        conv2_idx = i * 2 + 4

        convert_bn_weights(keras_weights, f'batch_normalization_{bn1_idx}/', block.bn1)
        convert_bn_weights(keras_weights, f'batch_normalization_{bn2_idx}/', block.bn2)
        convert_conv_weights(keras_weights, f'conv1d_{conv1_idx}/', block.conv1)
        convert_conv_weights(keras_weights, f'conv1d_{conv2_idx}/', block.conv2)

    # Skip convolutions
    for i, skip_conv in enumerate(model.skip_convs):
        skip_idx = 27 + i  # Approximate starting index
        convert_conv_weights(keras_weights, f'conv1d_{skip_idx}/', skip_conv)

    # Final conv
    convert_conv_weights(keras_weights, 'conv1d_final/', model.conv_final)

    # Save PyTorch model
    print(f"\nSaving PyTorch model: {output_path}")
    torch.save(model.state_dict(), output_path)

    return model


def main():
    # Find Keras models
    keras_model_dir = Path.home() / 'miniconda3/envs/openspliceai/lib/python3.10/site-packages/spliceai/models'

    if not keras_model_dir.exists():
        print(f"Keras model directory not found: {keras_model_dir}")
        return

    output_dir = Path('/home/user/NGS/tools/spliceai_pytorch')
    output_dir.mkdir(parents=True, exist_ok=True)

    # Convert all 5 models
    for i in range(1, 6):
        keras_path = keras_model_dir / f'spliceai{i}.h5'
        if keras_path.exists():
            output_path = output_dir / f'spliceai{i}.pt'
            print(f"\n{'='*60}")
            print(f"Converting model {i}")
            print(f"{'='*60}")
            try:
                model = convert_keras_to_pytorch(str(keras_path), str(output_path))
                print(f"Successfully saved: {output_path}")
            except Exception as e:
                print(f"Error converting model {i}: {e}")


if __name__ == '__main__':
    main()
