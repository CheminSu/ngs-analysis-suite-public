#!/bin/bash
#===============================================================================
# Install Additional Tools for Trio Analysis Pipeline
# These tools are not available via Conda or require special installation
#===============================================================================

set -e

INSTALL_DIR="${1:-$HOME/tools}"
mkdir -p "$INSTALL_DIR"

echo "=== Installing additional tools to $INSTALL_DIR ==="

#-------------------------------------------------------------------------------
# 1. GATK4
#-------------------------------------------------------------------------------
echo ""
echo "=== Installing GATK4 ==="
GATK_VERSION="4.6.1.0"
GATK_DIR="$INSTALL_DIR/gatk-${GATK_VERSION}"

if [[ ! -d "$GATK_DIR" ]]; then
    cd "$INSTALL_DIR"
    wget -q "https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip"
    unzip -q "gatk-${GATK_VERSION}.zip"
    rm -f "gatk-${GATK_VERSION}.zip"
    echo "GATK installed to $GATK_DIR"
else
    echo "GATK already installed at $GATK_DIR"
fi

#-------------------------------------------------------------------------------
# 2. Exomiser
#-------------------------------------------------------------------------------
echo ""
echo "=== Installing Exomiser ==="
EXOMISER_VERSION="14.0.2"
EXOMISER_DIR="$INSTALL_DIR/exomiser-cli-${EXOMISER_VERSION}"

if [[ ! -d "$EXOMISER_DIR" ]]; then
    cd "$INSTALL_DIR"
    wget -q "https://github.com/exomiser/Exomiser/releases/download/${EXOMISER_VERSION}/exomiser-cli-${EXOMISER_VERSION}-distribution.zip"
    unzip -q "exomiser-cli-${EXOMISER_VERSION}-distribution.zip"
    rm -f "exomiser-cli-${EXOMISER_VERSION}-distribution.zip"
    echo "Exomiser installed to $EXOMISER_DIR"
    echo ""
    echo "NOTE: You need to download Exomiser data files separately:"
    echo "  wget https://data.monarchinitiative.org/exomiser/latest/2402_hg38.zip"
    echo "  unzip 2402_hg38.zip -d $EXOMISER_DIR/data/"
else
    echo "Exomiser already installed at $EXOMISER_DIR"
fi

#-------------------------------------------------------------------------------
# 3. MEGAnE (Mobile Element Genotyping)
#-------------------------------------------------------------------------------
echo ""
echo "=== Installing MEGAnE ==="
MEGANE_DIR="$INSTALL_DIR/MEGAnE"

if [[ ! -d "$MEGANE_DIR" ]]; then
    cd "$INSTALL_DIR"
    git clone https://github.com/Illumina/MEGAnE.git
    cd MEGAnE
    pip install -e .
    echo "MEGAnE installed to $MEGANE_DIR"
else
    echo "MEGAnE already installed at $MEGANE_DIR"
fi

#-------------------------------------------------------------------------------
# 4. EXCAVATOR2
#-------------------------------------------------------------------------------
echo ""
echo "=== Installing EXCAVATOR2 ==="
EXCAVATOR_DIR="$INSTALL_DIR/excavator2"

if [[ ! -d "$EXCAVATOR_DIR" ]]; then
    cd "$INSTALL_DIR"
    git clone https://github.com/HenrichLab/EXCAVATOR2.git excavator2
    echo "EXCAVATOR2 installed to $EXCAVATOR_DIR"
    echo ""
    echo "NOTE: EXCAVATOR2 requires Perl modules. Run:"
    echo "  cpan install Statistics::Descriptive Parallel::ForkManager"
else
    echo "EXCAVATOR2 already installed at $EXCAVATOR_DIR"
fi

#-------------------------------------------------------------------------------
# 5. Create tool paths configuration
#-------------------------------------------------------------------------------
echo ""
echo "=== Creating tool paths configuration ==="

cat > "$INSTALL_DIR/tool_paths.sh" << EOF
#!/bin/bash
# Tool paths configuration for Trio Analysis Pipeline

export GATK_DIR="$GATK_DIR"
export GATK="\$GATK_DIR/gatk"
export EXOMISER_DIR="$EXOMISER_DIR"
export MEGANE_DIR="$MEGANE_DIR"
export EXCAVATOR_DIR="$EXCAVATOR_DIR"

# Add to PATH
export PATH="\$GATK_DIR:\$PATH"
EOF

echo "Tool paths saved to $INSTALL_DIR/tool_paths.sh"
echo ""
echo "=== Installation complete ==="
echo ""
echo "To use these tools, source the configuration:"
echo "  source $INSTALL_DIR/tool_paths.sh"
