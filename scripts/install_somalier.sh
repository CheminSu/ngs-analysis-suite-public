#!/bin/bash
# Somalier Installation Script
# High-speed relatedness check tool

set -e

TOOLS_DIR="/home/user/NGS/tools"
REFS_DIR="/home/user/NGS/refs"
SOMALIER_VERSION="0.2.19"

echo "=========================================="
echo "  Installing Somalier v${SOMALIER_VERSION}"
echo "=========================================="

# Create directories
mkdir -p "$TOOLS_DIR/somalier"
mkdir -p "$REFS_DIR/somalier"

cd "$TOOLS_DIR/somalier"

# Download somalier binary
echo "Downloading somalier..."
if [ ! -f "somalier" ]; then
    wget -q "https://github.com/brentp/somalier/releases/download/v${SOMALIER_VERSION}/somalier" -O somalier
    chmod +x somalier
    echo "Somalier binary downloaded."
else
    echo "Somalier binary already exists."
fi

# Download sites file for hg38
echo ""
echo "Downloading sites file for hg38..."
cd "$REFS_DIR/somalier"

if [ ! -f "sites.hg38.vcf.gz" ]; then
    wget -q "https://github.com/brentp/somalier/files/3412456/sites.hg38.vcf.gz" -O sites.hg38.vcf.gz
    echo "Sites file downloaded."
else
    echo "Sites file already exists."
fi

# Index sites file
if [ ! -f "sites.hg38.vcf.gz.tbi" ]; then
    echo "Indexing sites file..."
    tabix -p vcf sites.hg38.vcf.gz 2>/dev/null || true
fi

# Verify installation
echo ""
echo "=========================================="
echo "  Verification"
echo "=========================================="

if [ -x "$TOOLS_DIR/somalier/somalier" ]; then
    echo "Somalier binary: OK"
    "$TOOLS_DIR/somalier/somalier" --version 2>&1 || true
else
    echo "Somalier binary: FAILED"
fi

if [ -f "$REFS_DIR/somalier/sites.hg38.vcf.gz" ]; then
    echo "Sites file (hg38): OK"
else
    echo "Sites file (hg38): FAILED"
fi

echo ""
echo "=========================================="
echo "  Installation Complete!"
echo "=========================================="
echo ""
echo "Somalier path: $TOOLS_DIR/somalier/somalier"
echo "Sites file: $REFS_DIR/somalier/sites.hg38.vcf.gz"
echo ""
echo "You can now use the Family Analysis GUI."
