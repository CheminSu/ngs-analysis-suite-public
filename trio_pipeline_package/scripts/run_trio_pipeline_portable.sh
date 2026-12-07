#!/bin/bash
#===============================================================================
# Portable Trio Analysis Pipeline
#
# Supports: Conda, Singularity, Docker
# Features: FASTQ to Annotated VCF with SV/CNV/Repeat analysis
#
# Usage: ./run_trio_pipeline_portable.sh <config_file>
#===============================================================================

set -e
set -u
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VERSION="1.0.0"

#===============================================================================
# Color output
#===============================================================================
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

log_info()  { echo -e "${GREEN}[$(date +'%Y-%m-%d %H:%M:%S')]${NC} $1"; }
log_step()  { echo -e "${BLUE}[$(date +'%Y-%m-%d %H:%M:%S')] ==>${NC} $1"; }
log_warn()  { echo -e "${YELLOW}[$(date +'%Y-%m-%d %H:%M:%S')] WARNING:${NC} $1"; }
log_error() { echo -e "${RED}[$(date +'%Y-%m-%d %H:%M:%S')] ERROR:${NC} $1"; }

#===============================================================================
# Usage
#===============================================================================
usage() {
    cat << EOF
Portable Trio Analysis Pipeline v${VERSION}

Usage: $0 <config_file> [OPTIONS]

Required:
    config_file         Path to configuration file (TSV format)

Options:
    --runtime RUNTIME   Container runtime: conda, singularity, docker (default: conda)
    --container PATH    Path to Singularity SIF file (for singularity runtime)
    --threads N         Number of threads (default: 32)
    --gpu-variant       Use GPU for variant calling (Parabricks)
    --skip-sv           Skip structural variant analysis
    --skip-cnv          Skip CNV analysis
    --skip-repeat       Skip repeat/ME analysis
    --dry-run           Show commands without executing
    -h, --help          Show this help

Config file format (TSV):
    PROBAND_ID    <sample_name>    <R1.fq.gz>    <R2.fq.gz>
    FATHER_ID     <sample_name>    <R1.fq.gz>    <R2.fq.gz>
    MOTHER_ID     <sample_name>    <R1.fq.gz>    <R2.fq.gz>
    OUTPUT_DIR    <path/to/output>
    REFERENCE     <path/to/reference.fasta>
    VEP_CACHE     <path/to/vep_cache>
    PED_FILE      <path/to/pedigree.ped>
    HPO_TERMS     HP:0001250,HP:0001263

Examples:
    # Using Conda
    $0 my_config.tsv --runtime conda

    # Using Singularity
    $0 my_config.tsv --runtime singularity --container trio_analysis.sif

    # With GPU (Parabricks)
    $0 my_config.tsv --runtime conda --gpu-variant

EOF
    exit 1
}

#===============================================================================
# Default values
#===============================================================================
RUNTIME="conda"
CONTAINER=""
THREADS=32
GPU_VARIANT=0
SKIP_SV=0
SKIP_CNV=0
SKIP_REPEAT=0
DRY_RUN=0

#===============================================================================
# Parse arguments
#===============================================================================
CONFIG_FILE=""

while [[ $# -gt 0 ]]; do
    case $1 in
        --runtime) RUNTIME="$2"; shift 2 ;;
        --container) CONTAINER="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --gpu-variant) GPU_VARIANT=1; shift ;;
        --skip-sv) SKIP_SV=1; shift ;;
        --skip-cnv) SKIP_CNV=1; shift ;;
        --skip-repeat) SKIP_REPEAT=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        -h|--help) usage ;;
        -*) echo "Unknown option: $1"; usage ;;
        *)
            if [[ -z "$CONFIG_FILE" ]]; then
                CONFIG_FILE="$1"
            else
                echo "Unexpected argument: $1"
                usage
            fi
            shift
            ;;
    esac
done

[[ -z "$CONFIG_FILE" ]] && echo "Error: Config file required" && usage
[[ ! -f "$CONFIG_FILE" ]] && echo "Error: Config file not found: $CONFIG_FILE" && exit 1

#===============================================================================
# Parse config file
#===============================================================================
log_info "Parsing config file: $CONFIG_FILE"

get_config() {
    grep "^$1" "$CONFIG_FILE" | cut -f2
}

get_config_field() {
    grep "^$1" "$CONFIG_FILE" | cut -f"$2"
}

PROBAND_ID=$(get_config_field "PROBAND_ID" 2)
PROBAND_FQ1=$(get_config_field "PROBAND_ID" 3)
PROBAND_FQ2=$(get_config_field "PROBAND_ID" 4)

FATHER_ID=$(get_config_field "FATHER_ID" 2)
FATHER_FQ1=$(get_config_field "FATHER_ID" 3)
FATHER_FQ2=$(get_config_field "FATHER_ID" 4)

MOTHER_ID=$(get_config_field "MOTHER_ID" 2)
MOTHER_FQ1=$(get_config_field "MOTHER_ID" 3)
MOTHER_FQ2=$(get_config_field "MOTHER_ID" 4)

OUTPUT_DIR=$(get_config "OUTPUT_DIR")
REFERENCE=$(get_config "REFERENCE")
VEP_CACHE=$(get_config "VEP_CACHE")
PED_FILE=$(get_config "PED_FILE")
HPO_TERMS=$(get_config "HPO_TERMS")

# Optional configs with defaults
DBNSFP=$(get_config "DBNSFP" || echo "")
SPLICEAI_SNV=$(get_config "SPLICEAI_SNV" || echo "")
SPLICEAI_INDEL=$(get_config "SPLICEAI_INDEL" || echo "")
EXOMISER_DIR=$(get_config "EXOMISER_DIR" || echo "")
GATK=$(get_config "GATK" || echo "gatk")

#===============================================================================
# Validate inputs
#===============================================================================
log_info "Validating inputs..."

validate_file() {
    [[ ! -f "$1" ]] && log_error "File not found: $1" && exit 1
}

validate_file "$PROBAND_FQ1"
validate_file "$PROBAND_FQ2"
validate_file "$FATHER_FQ1"
validate_file "$FATHER_FQ2"
validate_file "$MOTHER_FQ1"
validate_file "$MOTHER_FQ2"
validate_file "$REFERENCE"
validate_file "$PED_FILE"

#===============================================================================
# Setup runtime
#===============================================================================
run_cmd() {
    local cmd="$1"
    if [[ $DRY_RUN -eq 1 ]]; then
        echo "[DRY-RUN] $cmd"
    else
        eval "$cmd"
    fi
}

case "$RUNTIME" in
    conda)
        # Assume trio_analysis conda environment
        run_cmd_env() {
            local env="$1"
            shift
            run_cmd "source \$(conda info --base)/etc/profile.d/conda.sh && conda activate $env && $*"
        }
        ;;
    singularity)
        [[ -z "$CONTAINER" ]] && log_error "Singularity container path required" && exit 1
        [[ ! -f "$CONTAINER" ]] && log_error "Container not found: $CONTAINER" && exit 1
        run_cmd_env() {
            local env="$1"  # ignored for singularity
            shift
            run_cmd "singularity exec -B \$(dirname $REFERENCE):\$(dirname $REFERENCE) -B $OUTPUT_DIR:$OUTPUT_DIR $CONTAINER $*"
        }
        ;;
    docker)
        log_error "Docker runtime not yet implemented"
        exit 1
        ;;
    *)
        log_error "Unknown runtime: $RUNTIME"
        exit 1
        ;;
esac

#===============================================================================
# Create output directories
#===============================================================================
mkdir -p "$OUTPUT_DIR"/{fastp,bam,gvcf,merged,vep,sv,cnv,repeat,exomiser,qc/{fastqc,bam,vcf},logs}

log_info "==============================================================================="
log_info " Portable Trio Analysis Pipeline v${VERSION}"
log_info "==============================================================================="
log_info "Proband: $PROBAND_ID"
log_info "Father:  $FATHER_ID"
log_info "Mother:  $MOTHER_ID"
log_info "Output:  $OUTPUT_DIR"
log_info "Runtime: $RUNTIME"
log_info "Threads: $THREADS"
log_info "GPU Variant Calling: $([ $GPU_VARIANT -eq 1 ] && echo 'Yes' || echo 'No')"
log_info "Started: $(date)"
log_info "==============================================================================="

#===============================================================================
# Step 1: QC with fastp
#===============================================================================
log_step "Step 1: Quality Control with fastp"

run_fastp() {
    local ID=$1
    local FQ1=$2
    local FQ2=$3

    log_info "  Processing $ID..."
    run_cmd_env trio_analysis \
        fastp \
        -i "$FQ1" \
        -I "$FQ2" \
        -o "$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz" \
        -O "$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz" \
        -h "$OUTPUT_DIR/fastp/${ID}_fastp.html" \
        -j "$OUTPUT_DIR/fastp/${ID}_fastp.json" \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 40 \
        --length_required 50 \
        --thread "$THREADS"
}

run_fastp "$PROBAND_ID" "$PROBAND_FQ1" "$PROBAND_FQ2"
run_fastp "$FATHER_ID" "$FATHER_FQ1" "$FATHER_FQ2"
run_fastp "$MOTHER_ID" "$MOTHER_FQ1" "$MOTHER_FQ2"

log_info "Step 1 complete"

#===============================================================================
# Step 2: Alignment and Variant Calling
#===============================================================================
log_step "Step 2: Alignment and Variant Calling"

if [[ $GPU_VARIANT -eq 1 ]]; then
    log_info "Using Parabricks DeepVariant (GPU)"

    run_parabricks() {
        local ID=$1
        local FQ1="$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
        local FQ2="$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"

        log_info "  Processing $ID with Parabricks..."

        # Use wrapper script or direct docker command
        if [[ -f "$SCRIPT_DIR/../singularity/parabricks_wrapper.sh" ]]; then
            run_cmd "bash $SCRIPT_DIR/../singularity/parabricks_wrapper.sh \
                --ref $REFERENCE \
                --fq1 $FQ1 \
                --fq2 $FQ2 \
                --sample $ID \
                --output-dir $OUTPUT_DIR/bam \
                --container docker"
            # Move gVCF to correct directory
            run_cmd "mv $OUTPUT_DIR/bam/${ID}.g.vcf.gz $OUTPUT_DIR/gvcf/"
        else
            run_cmd "docker run --rm --gpus all \
                -v $(dirname $REFERENCE):$(dirname $REFERENCE) \
                -v $OUTPUT_DIR:$OUTPUT_DIR \
                nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1 \
                pbrun deepvariant_germline \
                --ref $REFERENCE \
                --in-fq $FQ1 $FQ2 '@RG\tID:${ID}\tSM:${ID}\tPL:ILLUMINA\tPU:${ID}.1\tLB:${ID}' \
                --out-bam $OUTPUT_DIR/bam/${ID}.bam \
                --out-variants $OUTPUT_DIR/gvcf/${ID}.g.vcf.gz \
                --gvcf \
                --num-gpus 1"
        fi
    }

    run_parabricks "$PROBAND_ID"
    run_parabricks "$FATHER_ID"
    run_parabricks "$MOTHER_ID"

else
    log_info "Using BWA-MEM2 + DeepVariant (CPU/GPU)"

    run_alignment() {
        local ID=$1
        local FQ1="$OUTPUT_DIR/fastp/${ID}_clean_R1.fastq.gz"
        local FQ2="$OUTPUT_DIR/fastp/${ID}_clean_R2.fastq.gz"

        log_info "  Aligning $ID..."
        run_cmd_env trio_analysis \
            "bwa-mem2 mem -t $THREADS -R '@RG\tID:${ID}\tSM:${ID}\tPL:ILLUMINA' $REFERENCE $FQ1 $FQ2 | \
             samtools view -@ $THREADS -bS - | \
             samtools sort -@ $THREADS -o $OUTPUT_DIR/bam/${ID}.bam -"

        run_cmd_env trio_analysis "samtools index -@ $THREADS $OUTPUT_DIR/bam/${ID}.bam"
    }

    run_alignment "$PROBAND_ID"
    run_alignment "$FATHER_ID"
    run_alignment "$MOTHER_ID"

    # DeepVariant calling via Docker
    log_info "Running DeepVariant..."
    for ID in "$PROBAND_ID" "$FATHER_ID" "$MOTHER_ID"; do
        run_cmd "docker run --rm --gpus all \
            -v $(dirname $REFERENCE):$(dirname $REFERENCE) \
            -v $OUTPUT_DIR:$OUTPUT_DIR \
            google/deepvariant:1.9.0-gpu \
            /opt/deepvariant/bin/run_deepvariant \
            --model_type=WES \
            --ref=$REFERENCE \
            --reads=$OUTPUT_DIR/bam/${ID}.bam \
            --output_vcf=$OUTPUT_DIR/gvcf/${ID}.vcf.gz \
            --output_gvcf=$OUTPUT_DIR/gvcf/${ID}.g.vcf.gz \
            --num_shards=$THREADS"
    done
fi

log_info "Step 2 complete"

#===============================================================================
# Step 3: Merge VCFs with GLnexus
#===============================================================================
log_step "Step 3: Merge VCFs with GLnexus"

SCRATCH_DIR="$OUTPUT_DIR/merged/glnexus_tmp"
rm -rf "$SCRATCH_DIR" 2>/dev/null || true
mkdir -p "$SCRATCH_DIR"

run_cmd "docker run --rm \
    -v $OUTPUT_DIR:$OUTPUT_DIR \
    ghcr.io/dnanexus-rnd/glnexus:v1.4.1 \
    /usr/local/bin/glnexus_cli \
    --config DeepVariantWGS \
    --dir $SCRATCH_DIR/glnexus_db \
    $OUTPUT_DIR/gvcf/${PROBAND_ID}.g.vcf.gz \
    $OUTPUT_DIR/gvcf/${FATHER_ID}.g.vcf.gz \
    $OUTPUT_DIR/gvcf/${MOTHER_ID}.g.vcf.gz \
    | bcftools view - | bgzip -c > $OUTPUT_DIR/merged/trio_merged.vcf.gz"

run_cmd_env trio_analysis "tabix -p vcf $OUTPUT_DIR/merged/trio_merged.vcf.gz"

log_info "Step 3 complete"

#===============================================================================
# Step 4: Filter and Normalize
#===============================================================================
log_step "Step 4: Normalize and Filter (DP>10, GQ>10)"

run_cmd_env trio_analysis \
    "bcftools norm -m -both -f $REFERENCE $OUTPUT_DIR/merged/trio_merged.vcf.gz | \
     bcftools view -i 'MIN(FMT/DP)>10 && MIN(FMT/GQ)>10' -Oz -o $OUTPUT_DIR/merged/trio_filtered.vcf.gz"

run_cmd_env trio_analysis "tabix -p vcf $OUTPUT_DIR/merged/trio_filtered.vcf.gz"

log_info "Step 4 complete"

#===============================================================================
# Step 5: VEP Annotation
#===============================================================================
log_step "Step 5: VEP Annotation"

VEP_OPTIONS="--cache --offline --dir_cache $VEP_CACHE --assembly GRCh38 --symbol --biotype --numbers --hgvs --mane"

if [[ -n "$DBNSFP" ]]; then
    VEP_OPTIONS="$VEP_OPTIONS --plugin dbNSFP,$DBNSFP,REVEL_score,CADD_phred,AlphaMissense_score,clinvar_clnsig,gnomAD4.1_joint_POPMAX_AF"
fi

if [[ -n "$SPLICEAI_SNV" && -n "$SPLICEAI_INDEL" ]]; then
    VEP_OPTIONS="$VEP_OPTIONS --plugin SpliceAI,snv=$SPLICEAI_SNV,indel=$SPLICEAI_INDEL"
fi

run_cmd_env trio_analysis \
    "vep --input_file $OUTPUT_DIR/merged/trio_filtered.vcf.gz \
         --output_file $OUTPUT_DIR/vep/trio_vep.vcf \
         --vcf \
         --force_overwrite \
         $VEP_OPTIONS \
         --fork 4"

run_cmd_env trio_analysis "bgzip -c $OUTPUT_DIR/vep/trio_vep.vcf > $OUTPUT_DIR/vep/trio_vep.vcf.gz"
run_cmd_env trio_analysis "tabix -p vcf $OUTPUT_DIR/vep/trio_vep.vcf.gz"
run_cmd "rm -f $OUTPUT_DIR/vep/trio_vep.vcf"

log_info "Step 5 complete"

#===============================================================================
# Step 6: Structural Variant Analysis (Manta)
#===============================================================================
if [[ $SKIP_SV -eq 0 ]]; then
    log_step "Step 6: Structural Variant Analysis (Manta)"

    MANTA_DIR="$OUTPUT_DIR/sv/manta"
    mkdir -p "$MANTA_DIR"

    run_cmd_env trio_analysis \
        "configManta.py \
            --bam $OUTPUT_DIR/bam/${PROBAND_ID}.bam \
            --bam $OUTPUT_DIR/bam/${FATHER_ID}.bam \
            --bam $OUTPUT_DIR/bam/${MOTHER_ID}.bam \
            --referenceFasta $REFERENCE \
            --runDir $MANTA_DIR"

    run_cmd_env trio_analysis "$MANTA_DIR/runWorkflow.py -j $THREADS -m local"

    log_info "Step 6 complete"
else
    log_warn "Skipping SV analysis (--skip-sv)"
fi

#===============================================================================
# Step 7: CNV Analysis (CNVkit)
#===============================================================================
if [[ $SKIP_CNV -eq 0 ]]; then
    log_step "Step 7: CNV Analysis (CNVkit)"

    CNVKIT_DIR="$OUTPUT_DIR/cnv/cnvkit"
    mkdir -p "$CNVKIT_DIR"

    run_cmd_env trio_analysis \
        "cnvkit.py batch \
            $OUTPUT_DIR/bam/${PROBAND_ID}.bam \
            $OUTPUT_DIR/bam/${FATHER_ID}.bam \
            $OUTPUT_DIR/bam/${MOTHER_ID}.bam \
            -m wgs \
            -f $REFERENCE \
            -d $CNVKIT_DIR \
            -p $THREADS"

    log_info "Step 7 complete"
else
    log_warn "Skipping CNV analysis (--skip-cnv)"
fi

#===============================================================================
# Step 8: Repeat/ME Analysis
#===============================================================================
if [[ $SKIP_REPEAT -eq 0 ]]; then
    log_step "Step 8: Repeat/Mobile Element Analysis"

    REPEAT_DIR="$OUTPUT_DIR/repeat"
    mkdir -p "$REPEAT_DIR"

    # Extract variant regions for RepeatMasker analysis
    log_info "Extracting variant regions..."
    run_cmd_env trio_analysis \
        "bcftools view -H $OUTPUT_DIR/vep/trio_vep.vcf.gz | \
         awk '{print \$1\":\"\$2-50\"-\"\$2+50}' | head -1000 > $REPEAT_DIR/variant_regions.txt"

    # Note: Full RepeatMasker analysis would require FASTA extraction
    log_info "RepeatMasker analysis requires manual setup for FASTA extraction"

    log_info "Step 8 complete"
else
    log_warn "Skipping Repeat analysis (--skip-repeat)"
fi

#===============================================================================
# Step 9: Exomiser (if configured)
#===============================================================================
if [[ -n "$EXOMISER_DIR" && -d "$EXOMISER_DIR" ]]; then
    log_step "Step 9: Exomiser Analysis"

    mkdir -p "$OUTPUT_DIR/exomiser"

    # Convert HPO terms to YAML format
    HPO_YAML=$(echo "$HPO_TERMS" | sed "s/,/', '/g" | sed "s/^/['/;s/$/']/" )

    cat > "$OUTPUT_DIR/exomiser/analysis.yml" << EXOYML
analysis:
    genomeAssembly: hg38
    vcf: $OUTPUT_DIR/vep/trio_vep.vcf.gz
    ped: $PED_FILE
    proband: $PROBAND_ID
    hpoIds: $HPO_YAML
    analysisMode: PASS_ONLY
    inheritanceModes: {
        AUTOSOMAL_DOMINANT: 0.1,
        AUTOSOMAL_RECESSIVE_COMP_HET: 2.0,
        AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1,
        X_DOMINANT: 0.1,
        X_RECESSIVE_COMP_HET: 2.0,
        X_RECESSIVE_HOM_ALT: 0.1
    }
    frequencySources: [GNOMAD_E_AFR, GNOMAD_E_AMR, GNOMAD_E_EAS, GNOMAD_E_NFE, GNOMAD_E_SAS]
    pathogenicitySources: [REVEL, MVP, POLYPHEN, MUTATION_TASTER, SIFT]
    steps: [
        {frequencyFilter: {maxFrequency: 0.1}},
        {pathogenicityFilter: {keepNonPathogenic: true}},
        {inheritanceFilter: {}},
        {omimPrioritiser: {}},
        {hiPhivePrioritiser: {}}
    ]

outputOptions:
    outputContributingVariantsOnly: false
    numGenes: 50
    outputDirectory: $OUTPUT_DIR/exomiser
    outputFileName: ${PROBAND_ID}_exomiser
    outputFormats: [HTML, JSON, TSV_GENE, TSV_VARIANT, VCF]
EXOYML

    run_cmd "cd $EXOMISER_DIR && java -Xmx8g -jar exomiser-cli-*.jar --analysis $OUTPUT_DIR/exomiser/analysis.yml"

    log_info "Step 9 complete"
else
    log_warn "Skipping Exomiser (not configured)"
fi

#===============================================================================
# Summary
#===============================================================================
log_info "==============================================================================="
log_info " Pipeline Complete"
log_info "==============================================================================="
log_info "Output directory: $OUTPUT_DIR"
log_info ""
log_info "Key output files:"
log_info "  Merged VCF:    $OUTPUT_DIR/merged/trio_merged.vcf.gz"
log_info "  Filtered VCF:  $OUTPUT_DIR/merged/trio_filtered.vcf.gz"
log_info "  VEP annotated: $OUTPUT_DIR/vep/trio_vep.vcf.gz"
[[ $SKIP_SV -eq 0 ]] && log_info "  Manta SV:      $OUTPUT_DIR/sv/manta/results/"
[[ $SKIP_CNV -eq 0 ]] && log_info "  CNVkit:        $OUTPUT_DIR/cnv/cnvkit/"
log_info ""
log_info "Finished: $(date)"
log_info "==============================================================================="
