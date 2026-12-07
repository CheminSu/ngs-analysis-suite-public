#!/usr/bin/env python3
"""SpliceAI PyTorch GPU - exact architecture from weights"""
import sys, gzip, torch, torch.nn as nn, pysam
from pathlib import Path

class ResBlock(nn.Module):
    def __init__(self, ch, k1, k2):
        super().__init__()
        self.bn1 = nn.BatchNorm1d(ch)
        self.conv1 = nn.Conv1d(ch, ch, k1, padding='same')
        self.bn2 = nn.BatchNorm1d(ch)
        self.conv2 = nn.Conv1d(ch, ch, k2, padding='same')
    def forward(self, x):
        return x + self.conv2(torch.relu(self.bn2(self.conv1(torch.relu(self.bn1(x))))))

class SpliceAI(nn.Module):
    def __init__(self):
        super().__init__()
        self.conv_init = nn.Conv1d(4, 32, 1)
        self.conv_skip = nn.Conv1d(4, 32, 1)
        # Match exact kernel sizes from checkpoint
        self.residual_blocks = nn.ModuleList([
            ResBlock(32, 11, 11), ResBlock(32, 11, 11), ResBlock(32, 11, 11), ResBlock(32, 11, 11),  # 0-3
            ResBlock(32, 1, 11),  # 4: special
            ResBlock(32, 11, 11), ResBlock(32, 11, 11), ResBlock(32, 11, 11),  # 5-7
            ResBlock(32, 11, 1),  # 8: special
            ResBlock(32, 21, 21), ResBlock(32, 21, 21), ResBlock(32, 21, 21),  # 9-11
        ])
        self.skip_convs = nn.ModuleList([
            nn.Conv1d(32, 32, 21),  # 0
            nn.Conv1d(32, 32, 21),  # 1
            nn.Conv1d(32, 32, 1),   # 2
        ])
        self.conv_final = nn.Conv1d(32, 3, 1)
    
    def forward(self, x):
        skip = self.conv_skip(x)
        x = self.conv_init(x)
        for i, block in enumerate(self.residual_blocks):
            x = block(x)
            if i == 3:
                skip = skip + nn.functional.pad(self.skip_convs[0](x), (10, 10))
            elif i == 7:
                skip = skip + nn.functional.pad(self.skip_convs[1](x), (10, 10))
            elif i == 11:
                skip = skip + self.skip_convs[2](x)
        return self.conv_final(skip)

def one_hot(seq):
    m = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    e = torch.zeros(4, len(seq))
    for i, b in enumerate(seq.upper()):
        if b in m: e[m[b], i] = 1
        else: e[:, i] = 0.25
    return e

def delta_scores(models, ref_seq, alt_seq, pos, device, dist=200):
    ref_e = one_hot(ref_seq).unsqueeze(0).to(device)
    alt_e = one_hot(alt_seq).unsqueeze(0).to(device)
    with torch.no_grad():
        ref_p = torch.stack([m(ref_e) for m in models]).mean(0)
        alt_p = torch.stack([m(alt_e) for m in models]).mean(0)
    d = (alt_p - ref_p)[0]
    s, e = max(0, pos - dist), min(d.shape[1], pos + dist + 1)
    acc, don = d[0, s:e], d[1, s:e]
    ds = [float(acc.max().clamp(min=0)), float((-acc).max().clamp(min=0)),
          float(don.max().clamp(min=0)), float((-don).max().clamp(min=0))]
    dp = [int((acc.argmax() + s - pos).item()) if ds[0] > 0 else 0,
          int(((-acc).argmax() + s - pos).item()) if ds[1] > 0 else 0,
          int((don.argmax() + s - pos).item()) if ds[2] > 0 else 0,
          int(((-don).argmax() + s - pos).item()) if ds[3] > 0 else 0]
    return ds + dp

def main():
    inp, out, ref_fa = sys.argv[1], sys.argv[2], sys.argv[3]
    dist = int(sys.argv[4]) if len(sys.argv) > 4 else 200
    
    dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"Device: {dev}" + (f" ({torch.cuda.get_device_name(0)})" if dev.type == 'cuda' else ""))
    
    models = []
    for i in range(1, 6):
        mp = Path(f"/home/user/NGS/tools/spliceai_pytorch/spliceai{i}.pt")
        if mp.exists():
            m = SpliceAI().to(dev)
            m.load_state_dict(torch.load(mp, map_location=dev, weights_only=True))
            m.eval()
            models.append(m)
            print(f"Loaded {mp.name}")
    
    ref = pysam.FastaFile(ref_fa)
    in_h = gzip.open(inp, 'rt') if inp.endswith('.gz') else open(inp, 'r')
    out_h = open(out, 'w')
    
    cnt, ann, skip = 0, 0, 0
    ctx = 5000  # context
    
    for line in in_h:
        if line.startswith('##'): out_h.write(line); continue
        if line.startswith('#CHROM'):
            out_h.write('##INFO=<ID=SpliceAI,Number=.,Type=String,Description="ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL">\n')
            out_h.write(line); continue
        
        f = line.strip().split('\t')
        chrom, pos, ref_a, alt_a = f[0], int(f[1]), f[3], f[4]
        cnt += 1
        if cnt % 500 == 0: print(f"Processed {cnt} (ann:{ann}, skip:{skip})")
        
        if ',' in alt_a or len(ref_a) > 50 or len(alt_a) > 50 or '_' in chrom:
            skip += 1; out_h.write(line); continue
        
        try:
            start = max(0, pos - ctx - 1)
            seq = ref.fetch(chrom, start, pos + len(ref_a) + ctx).upper()
            vp = pos - start - 1
            alt_seq = seq[:vp] + alt_a + seq[vp + len(ref_a):]
            ref_seq = seq
            if len(ref_seq) != len(alt_seq):
                ml = max(len(ref_seq), len(alt_seq))
                ref_seq, alt_seq = ref_seq.ljust(ml, 'N'), alt_seq.ljust(ml, 'N')
            
            scores = delta_scores(models, ref_seq, alt_seq, vp, dev, dist)
            si = f"SpliceAI={alt_a}|.|{scores[0]:.2f}|{scores[1]:.2f}|{scores[2]:.2f}|{scores[3]:.2f}|{scores[4]}|{scores[5]}|{scores[6]}|{scores[7]}"
            f[7] = si if f[7] == '.' else f[7] + ';' + si
            ann += 1
        except Exception as e:
            skip += 1
        
        out_h.write('\t'.join(f) + '\n')
    
    in_h.close(); out_h.close()
    print(f"\nDone! Total:{cnt} Annotated:{ann} Skipped:{skip}")

if __name__ == '__main__':
    main()
