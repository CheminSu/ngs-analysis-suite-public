#!/usr/bin/env bash
###############################################################################
# VEP Pipeline Configuration
# Centralized configuration for all VEP annotation scripts
###############################################################################

# Base directories
export NGS_ROOT="${NGS_ROOT:-/home/user/NGS}"
export VEP_DIR="${NGS_ROOT}/tools/ensembl-vep"
export CACHE_DIR="${HOME}/.vep"
export WORK_DIR="${NGS_ROOT}/work"

# Reference base (extradrive3)
export REF_BASE="/data/extradrive3/reference"

# extradrive3マウント確認
if [[ ! -d "$REF_BASE" ]]; then
    echo "FATAL: Reference base not mounted: $REF_BASE" >&2
    echo "Please ensure extradrive3 is mounted before running the pipeline." >&2
    return 1 2>/dev/null || exit 1
fi

# Reference data
export REF_GENOME="${REF_BASE}/genome/GRCh38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
export REF_ASSEMBLY="GRCh38"
export REF_SPECIES="homo_sapiens"

# Annotation databases (extradrive3)
export CLINVAR_VCF="${REF_BASE}/clinvar/clinvar.vcf.gz"
export TOMMO_AUT_VCF="${REF_BASE}/tommo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz"
export DBNSFP_GZ="${REF_BASE}/dbnsfp/dbNSFP5.3.1a_grch38.gz"
export G2P_CSV="${REF_BASE}/g2p/G2P_Panels_All_fixed.csv"

# Optional regulatory data
export OPENTARGETS_DATA="${WORK_DIR}/annotation/regulatory/opentargets_l2g_grch38.tsv.bz2"
export ENCODE_H3K27AC="${WORK_DIR}/annotation/regulatory/ENCODE_H3K27ac_hg38.bed.gz"
export DNASE_DATA="${WORK_DIR}/annotation/regulatory/DNase_hg38.bed.gz"

# VEP parameters
export VEP_BUFFER_SIZE=50000
export VEP_FORK="${VEP_FORK:-$(nproc)}"  # Number of parallel processes
export VEP_ASSEMBLY="GRCh38"

# dbNSFP fields for research mode (comprehensive)
export DBNSFP_FIELDS_RESEARCH="chr,pos(1-based),ref,alt,aaref,aaalt,rs_dbSNP,genename,HGVSc_VEP,HGVSp_VEP,SIFT_score,SIFT_converted_rankscore,SIFT_pred,SIFT4G_score,SIFT4G_converted_rankscore,SIFT4G_pred,MutationTaster_model,MetaSVM_score,MetaSVM_rankscore,MetaSVM_pred,MetaLR_score,MetaLR_rankscore,MetaLR_pred,MetaRNN_score,MetaRNN_rankscore,MetaRNN_pred,M-CAP_score,M-CAP_rankscore,M-CAP_pred,PrimateAI_score,PrimateAI_pred,AlphaMissense_score,AlphaMissense_rankscore,AlphaMissense_pred,REVEL_score,REVEL_rankscore,Aloft_prob_Recessive,Aloft_prob_Dominant,Aloft_pred,Aloft_Confidence,CADD_raw,CADD_raw_rankscore,CADD_phred,DANN_score,DANN_rankscore,fathmm-XF_coding_pred,GERP++_RS,GERP++_RS_rankscore,phyloP100way_vertebrate,phyloP100way_vertebrate_rankscore,phastCons100way_vertebrate,clinvar_id,clinvar_clnsig,clinvar_trait,clinvar_review,clinvar_hgvs,Interpro_domain,GTEx_V8_gene,GTEx_V8_tissue"

# dbNSFP fields for clinical mode (essential only)
export DBNSFP_FIELDS_CLINICAL="chr,pos(1-based),ref,alt,rs_dbSNP,genename,SIFT_pred,SIFT_score,AlphaMissense_pred,AlphaMissense_score,REVEL_score,CADD_phred,MetaSVM_pred,MetaSVM_score,GERP++_RS,phyloP100way_vertebrate,clinvar_id,clinvar_clnsig,clinvar_trait"

# Add VEP to PATH
export PATH="${VEP_DIR}:${PATH}"

# Perl library paths
export PERL5LIB="${HOME}/perl5/lib/perl5${PERL5LIB:+:${PERL5LIB}}"

# Logging
export LOG_DIR="${NGS_ROOT}/logs"
export LOG_LEVEL="INFO"  # DEBUG, INFO, WARN, ERROR

# Validation thresholds
export MIN_REVEL_PATHOGENIC=0.75
export MIN_REVEL_UNCERTAIN=0.5
export MIN_REVEL_BENIGN=0.25
export MAX_GNOMAD_AF=0.01  # Maximum allele frequency for rare variants

# Function to validate configuration
validate_vep_config() {
    local errors=0

    # Check required files
    if [ ! -f "$REF_GENOME" ]; then
        echo "ERROR: Reference genome not found: $REF_GENOME" >&2
        errors=$((errors + 1))
    fi

    if [ ! -f "$CLINVAR_VCF" ]; then
        echo "ERROR: ClinVar VCF not found: $CLINVAR_VCF" >&2
        errors=$((errors + 1))
    fi

    if [ ! -f "$DBNSFP_GZ" ]; then
        echo "ERROR: dbNSFP not found: $DBNSFP_GZ" >&2
        errors=$((errors + 1))
    fi

    if [ ! -f "$G2P_CSV" ]; then
        echo "ERROR: G2P CSV not found: $G2P_CSV" >&2
        errors=$((errors + 1))
    fi

    # Check VEP installation
    if ! command -v vep &> /dev/null; then
        echo "ERROR: VEP not found in PATH" >&2
        errors=$((errors + 1))
    fi

    # Check required tools
    local required_tools=("bcftools" "tabix" "bgzip" "python3")
    for tool in "${required_tools[@]}"; do
        if ! command -v "$tool" &> /dev/null; then
            echo "ERROR: Required tool not found: $tool" >&2
            errors=$((errors + 1))
        fi
    done

    return $errors
}
# 後方互換: validate_config がまだ定義されていない場合のみエイリアス
if ! type validate_config &>/dev/null; then
    validate_config() { validate_vep_config "$@"; }
fi

# Function to check optional resources
check_optional_resources() {
    local resources=()

    [ -f "$OPENTARGETS_DATA" ] && resources+=("OpenTargets L2G")
    [ -f "$ENCODE_H3K27AC" ] && resources+=("ENCODE H3K27ac")
    [ -f "$DNASE_DATA" ] && resources+=("DNase")
    [ -f "$TOMMO_AUT_VCF" ] && resources+=("ToMMo")

    if [ ${#resources[@]} -gt 0 ]; then
        echo "Available optional resources:"
        printf '  - %s\n' "${resources[@]}"
    fi
}

# Function to print configuration summary
print_config_summary() {
    cat << EOF
VEP Pipeline Configuration
==========================
NGS Root:       $NGS_ROOT
VEP Directory:  $VEP_DIR
Cache:          $CACHE_DIR
Reference:      $REF_GENOME ($REF_ASSEMBLY)
Buffer size:    $VEP_BUFFER_SIZE
Fork:           $VEP_FORK
Log directory:  $LOG_DIR
EOF
}
