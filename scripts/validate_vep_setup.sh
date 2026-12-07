#!/usr/bin/env bash
###############################################################################
# VEP Setup Validation Script
# Validates VEP installation and required resources
###############################################################################

set -Eeuo pipefail

# Script directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="${SCRIPT_DIR}/lib"
CONFIG_DIR="${SCRIPT_DIR}/config"

# Load utilities
if [ -f "${LIB_DIR}/vep_utils.sh" ]; then
    # shellcheck disable=SC1091
    source "${LIB_DIR}/vep_utils.sh"
else
    echo "ERROR: Utility library not found: ${LIB_DIR}/vep_utils.sh" >&2
    exit 1
fi

# Load configuration
if [ -f "${CONFIG_DIR}/vep_config.sh" ]; then
    # shellcheck disable=SC1091
    source "${CONFIG_DIR}/vep_config.sh"
else
    echo "ERROR: Configuration file not found: ${CONFIG_DIR}/vep_config.sh" >&2
    exit 1
fi

###############################################################################
# Validation counters
###############################################################################

ERRORS=0
WARNINGS=0
CHECKS_PASSED=0

###############################################################################
# Validation functions
###############################################################################

check_item() {
    local item="$1"
    local status="$2"
    local message="${3:-}"

    case "$status" in
        pass)
            echo -e "${COLOR_GREEN}✓${COLOR_RESET} $item"
            ((CHECKS_PASSED++))
            ;;
        warn)
            echo -e "${COLOR_YELLOW}⚠${COLOR_RESET} $item${message:+: $message}"
            ((WARNINGS++))
            ;;
        fail)
            echo -e "${COLOR_RED}✗${COLOR_RESET} $item${message:+: $message}"
            ((ERRORS++))
            ;;
    esac
}

###############################################################################
# Main validation
###############################################################################

log_section "VEP Setup Validation"
echo ""

# 1. System commands
log_section "Checking System Commands"

for cmd in vep bcftools tabix bgzip python3 gzip perl; do
    if command -v "$cmd" &> /dev/null; then
        version=$(
            case "$cmd" in
                vep) vep --help 2>&1 | grep -i "ensembl" | head -1 || echo "version unknown" ;;
                bcftools) bcftools --version 2>&1 | head -1 || echo "version unknown" ;;
                python3) python3 --version 2>&1 || echo "version unknown" ;;
                perl) perl --version | grep "This is perl" || echo "version unknown" ;;
                *) echo "" ;;
            esac
        )
        check_item "$cmd" pass "$version"
    else
        check_item "$cmd" fail "not found in PATH"
    fi
done

echo ""

# 2. VEP installation
log_section "Checking VEP Installation"

if [ -d "$VEP_DIR" ]; then
    check_item "VEP directory" pass "$VEP_DIR"
else
    check_item "VEP directory" fail "$VEP_DIR not found"
fi

if [ -d "$CACHE_DIR" ]; then
    check_item "VEP cache directory" pass "$CACHE_DIR"

    # Check cache contents
    cache_count=$(find "$CACHE_DIR" -type d -name "homo_sapiens" 2>/dev/null | wc -l)
    if [ "$cache_count" -gt 0 ]; then
        check_item "VEP cache (homo_sapiens)" pass
    else
        check_item "VEP cache (homo_sapiens)" warn "cache may be incomplete"
    fi
else
    check_item "VEP cache directory" fail "$CACHE_DIR not found"
fi

echo ""

# 3. Reference files
log_section "Checking Reference Files"

if [ -f "$REF_GENOME" ]; then
    size=$(du -h "$REF_GENOME" | cut -f1)
    check_item "Reference genome" pass "$size"

    # Check index files
    if [ -f "${REF_GENOME}.fai" ]; then
        check_item "Reference index (.fai)" pass
    else
        check_item "Reference index (.fai)" warn "not found"
    fi
else
    check_item "Reference genome" fail "$REF_GENOME not found"
fi

echo ""

# 4. Annotation databases (required)
log_section "Checking Required Databases"

# ClinVar
if [ -f "$CLINVAR_VCF" ]; then
    size=$(du -h "$CLINVAR_VCF" | cut -f1)
    check_item "ClinVar" pass "$size"

    if check_file_indexed "$CLINVAR_VCF"; then
        check_item "ClinVar index" pass
    else
        check_item "ClinVar index" warn "not indexed"
    fi
else
    check_item "ClinVar" fail "$CLINVAR_VCF not found"
fi

# dbNSFP
if [ -f "$DBNSFP_GZ" ]; then
    size=$(du -h "$DBNSFP_GZ" | cut -f1)
    check_item "dbNSFP" pass "$size"

    # Check for index
    if [ -f "${DBNSFP_GZ}.tbi" ]; then
        check_item "dbNSFP index" pass
    else
        check_item "dbNSFP index" warn "not indexed"
    fi
else
    check_item "dbNSFP" fail "$DBNSFP_GZ not found"
fi

# G2P
if [ -f "$G2P_CSV" ]; then
    lines=$(wc -l < "$G2P_CSV")
    check_item "G2P database" pass "$lines lines"
else
    check_item "G2P database" fail "$G2P_CSV not found"
fi

echo ""

# 5. Optional databases
log_section "Checking Optional Databases"

if [ -f "$TOMMO_AUT_VCF" ]; then
    size=$(du -h "$TOMMO_AUT_VCF" | cut -f1)
    check_item "ToMMo (Japanese frequencies)" pass "$size"
else
    check_item "ToMMo (Japanese frequencies)" warn "not found (optional)"
fi

if [ -f "$OPENTARGETS_DATA" ]; then
    size=$(du -h "$OPENTARGETS_DATA" | cut -f1)
    check_item "OpenTargets L2G" pass "$size"
else
    check_item "OpenTargets L2G" warn "not found (optional)"
fi

if [ -f "$ENCODE_H3K27AC" ]; then
    size=$(du -h "$ENCODE_H3K27AC" | cut -f1)
    check_item "ENCODE H3K27ac" pass "$size"
else
    check_item "ENCODE H3K27ac" warn "not found (optional)"
fi

if [ -f "$DNASE_DATA" ]; then
    size=$(du -h "$DNASE_DATA" | cut -f1)
    check_item "DNase hypersensitivity" pass "$size"
else
    check_item "DNase hypersensitivity" warn "not found (optional)"
fi

echo ""

# 6. Python modules
log_section "Checking Python Modules"

python_modules=("gzip" "sys" "pathlib" "logging" "typing")
for module in "${python_modules[@]}"; do
    if python3 -c "import $module" 2>/dev/null; then
        check_item "Python module: $module" pass
    else
        check_item "Python module: $module" fail "not available"
    fi
done

echo ""

# 7. Perl modules
log_section "Checking Perl Modules"

perl_modules=("DBI" "Text::CSV" "Archive::Zip")
for module in "${perl_modules[@]}"; do
    if perl -M"$module" -e1 2>/dev/null; then
        check_item "Perl module: $module" pass
    else
        check_item "Perl module: $module" warn "not available (may be optional)"
    fi
done

echo ""

# 8. VEP plugins
log_section "Checking VEP Plugins"

plugin_dir="${CACHE_DIR}/Plugins"
if [ -d "$plugin_dir" ]; then
    check_item "VEP Plugins directory" pass "$plugin_dir"

    required_plugins=("dbNSFP.pm" "G2P.pm")
    optional_plugins=("GO.pm" "SpliceAI.pm" "neXtProt.pm" "MaveDB.pm")

    for plugin in "${required_plugins[@]}"; do
        if [ -f "${plugin_dir}/${plugin}" ]; then
            check_item "Plugin: $plugin" pass
        else
            check_item "Plugin: $plugin" fail "not found"
        fi
    done

    for plugin in "${optional_plugins[@]}"; do
        if [ -f "${plugin_dir}/${plugin}" ]; then
            check_item "Plugin: $plugin" pass
        else
            check_item "Plugin: $plugin" warn "not found (optional)"
        fi
    done
else
    check_item "VEP Plugins directory" fail "$plugin_dir not found"
fi

echo ""

# 9. Disk space
log_section "Checking Disk Space"

check_space() {
    local dir="$1"
    local name="$2"

    if [ -d "$dir" ]; then
        local available=$(df -h "$dir" | tail -1 | awk '{print $4}')
        local used=$(df -h "$dir" | tail -1 | awk '{print $3}')
        local percent=$(df -h "$dir" | tail -1 | awk '{print $5}')

        check_item "$name" pass "Used: $used, Available: $available ($percent full)"

        # Warn if less than 10GB available
        local available_kb=$(df -k "$dir" | tail -1 | awk '{print $4}')
        local available_gb=$((available_kb / 1024 / 1024))

        if [ "$available_gb" -lt 10 ]; then
            check_item "$name space warning" warn "Less than 10GB available"
        fi
    else
        check_item "$name" fail "Directory not found: $dir"
    fi
}

check_space "$NGS_ROOT" "NGS root directory"
check_space "$(dirname "$CACHE_DIR")" "VEP cache location"

echo ""

# 10. Script files
log_section "Checking Pipeline Scripts"

scripts=(
    "active/run_vep_research_improved.sh"
    "active/run_vep_clinical_improved.sh"
    "active/run_vep_pipeline_improved.sh"
    "lib/vep_utils.sh"
    "lib/vep_postprocess.py"
    "config/vep_config.sh"
)

for script in "${scripts[@]}"; do
    script_path="${SCRIPT_DIR}/${script}"
    if [ -f "$script_path" ]; then
        if [ -x "$script_path" ] || [[ "$script" =~ \.py$ ]] || [[ "$script" =~ \.sh$ ]]; then
            check_item "$(basename "$script")" pass
        else
            check_item "$(basename "$script")" warn "not executable"
        fi
    else
        check_item "$(basename "$script")" warn "not found"
    fi
done

echo ""

###############################################################################
# Summary
###############################################################################

log_section "Validation Summary"

echo ""
echo "Checks passed:  $CHECKS_PASSED"
echo "Warnings:       $WARNINGS"
echo "Errors:         $ERRORS"
echo ""

if [ $ERRORS -eq 0 ]; then
    if [ $WARNINGS -eq 0 ]; then
        echo -e "${COLOR_GREEN}✓ All checks passed!${COLOR_RESET}"
        echo "Your VEP pipeline is ready to use."
        exit 0
    else
        echo -e "${COLOR_YELLOW}⚠ Validation passed with warnings${COLOR_RESET}"
        echo "Some optional features may not be available."
        echo "The pipeline should work but may have reduced functionality."
        exit 0
    fi
else
    echo -e "${COLOR_RED}✗ Validation failed with $ERRORS errors${COLOR_RESET}"
    echo "Please fix the errors before running the pipeline."
    exit 1
fi
