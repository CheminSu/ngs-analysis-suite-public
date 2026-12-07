#!/bin/bash
#===============================================================================
# DeNovoSeer インストールスクリプト
#
# DeNovoSeer: コード領域 de novo 変異の病原性予測 (半教師あり CNN+dilated CNN)
#   Qiu R, et al. Briefings in Bioinformatics (2026)
#   https://github.com/dadaxiaoxiao2333/DeNovoSeer
#
# 導入内容:
#   - リポジトリ clone → /home/user/NGS/tools/DeNovoSeer
#     (学習済みチェックポイント best_model_seed42-51.pth ×10 同梱)
#   - conda env `denovoseer` (python3.10 + torch CPU + sklearn)
#   - スモークテスト: チェックポイント読込 + ダミー入力で forward
#
# 注意: 公式実装は notebook ベースで、前処理の MinMaxScaler が保存されていない
# (学習データ上で fit_transform)。新規検体の完全再現推論には特徴量パリティの
# 検証が必要 — scripts/run_denovoseer.py は EXPERIMENTAL モードで動く。
#===============================================================================
set -uo pipefail

TOOLS_DIR="${TOOLS_DIR:-/home/user/NGS/tools}"
DNS_DIR="$TOOLS_DIR/DeNovoSeer"
ENV_NAME="denovoseer"

echo "=== DeNovoSeer install ==="

# 1. clone
if [[ ! -d "$DNS_DIR/.git" ]]; then
    git clone https://github.com/dadaxiaoxiao2333/DeNovoSeer.git "$DNS_DIR" || exit 1
else
    (cd "$DNS_DIR" && git pull --ff-only) || true
fi
ls "$DNS_DIR/best_model/"best_model_seed*.pth >/dev/null 2>&1 || {
    echo "ERROR: 学習済みチェックポイントが見つからない"; exit 1; }

# 2. conda env (CPU torch — 推論には十分)
source ~/miniconda3/etc/profile.d/conda.sh
if ! conda env list | grep -q "^${ENV_NAME} "; then
    conda create -y -n "$ENV_NAME" python=3.10
fi
conda activate "$ENV_NAME"
pip install --quiet numpy==1.26.4 pandas scikit-learn torch --index-url https://download.pytorch.org/whl/cpu \
    --extra-index-url https://pypi.org/simple || exit 1
pip install --quiet openpyxl

# 3. スモークテスト
python3 - "$DNS_DIR" <<'PYEOF'
import sys, glob, torch, torch.nn as nn

class SemiSupervisedHybridCNNIDCNN(nn.Module):
    def __init__(self, input_channels=1, num_classes=2, feature_dim=304):
        super().__init__()
        self.feature_extractor = nn.Sequential(
            nn.Conv1d(input_channels, 64, 3, padding=1), nn.BatchNorm1d(64), nn.ReLU(), nn.MaxPool1d(2),
            nn.Conv1d(64, 128, 3, padding=1), nn.BatchNorm1d(128), nn.ReLU(), nn.MaxPool1d(2),
            nn.Conv1d(128, 256, 3, padding=1, dilation=1), nn.BatchNorm1d(256), nn.ReLU(),
            nn.Conv1d(256, 256, 3, padding=2, dilation=2), nn.BatchNorm1d(256), nn.ReLU(),
            nn.Conv1d(256, 256, 3, padding=4, dilation=4), nn.BatchNorm1d(256), nn.ReLU(),
            nn.Conv1d(256, 256, 3, padding=8, dilation=8), nn.BatchNorm1d(256), nn.ReLU(),
            nn.AdaptiveAvgPool1d(1), nn.Flatten(), nn.Linear(256, 128), nn.ReLU())
        self.classifier = nn.Sequential(nn.Dropout(0.5), nn.Linear(128, 2))
        self.reconstructor = nn.Sequential(nn.Linear(128, 256), nn.ReLU(), nn.Linear(256, 304))
        self.projection_head = nn.Sequential(nn.Linear(128, 128), nn.ReLU(), nn.Linear(128, 64))

    def forward(self, x):
        return self.classifier(self.feature_extractor(x))

ckpts = sorted(glob.glob(sys.argv[1] + '/best_model/best_model_seed*.pth'))
print(f'checkpoints: {len(ckpts)}')
m = SemiSupervisedHybridCNNIDCNN()
sd = torch.load(ckpts[0], map_location='cpu', weights_only=True)
m.load_state_dict(sd)
m.eval()
with torch.no_grad():
    out = torch.softmax(m(torch.randn(2, 1, 304)), dim=1)
print('smoke test OK, dummy probs:', out[:, 1].tolist())
PYEOF
[[ $? -eq 0 ]] && echo "=== DeNovoSeer install: SUCCESS ===" || echo "=== DeNovoSeer install: SMOKE TEST FAILED ==="
