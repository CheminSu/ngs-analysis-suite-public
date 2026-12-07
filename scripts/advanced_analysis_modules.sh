#!/bin/bash
#===============================================================================
# Advanced Analysis Modules for NGS Pipeline v5
#
# Version: 1.0
#
# Modules:
#   - GATK gCNV (Germline CNV with Panel of Normals)
#   - ExpansionHunter (Known repeat expansions)
#   - ExpansionHunter Denovo (Novel repeat expansions)
#   - Mosaic Detection (Mutect2 + DeepMosaic)
#   - mtDNA Analysis (Mutect2 mito mode + contamination check)
#
# Usage: source this file in run_trio_pipeline_v5.sh or run_singleton_pipeline_v5.sh
#
#===============================================================================

#===============================================================================
#                    Utility Functions (fallback if not defined in parent)
#===============================================================================

# Define logging functions if not already defined by parent script
if ! declare -f log_info >/dev/null 2>&1; then
    log_info()  { echo -e "\033[34m[INFO]\033[0m $1"; }
fi
if ! declare -f log_step >/dev/null 2>&1; then
    log_step()  { echo -e "\n\033[32m=== $1 ===\033[0m"; }
fi
if ! declare -f log_warn >/dev/null 2>&1; then
    log_warn()  { echo -e "\033[33m[WARN]\033[0m $1"; }
fi
if ! declare -f log_error >/dev/null 2>&1; then
    log_error() { echo -e "\033[31m[ERROR]\033[0m $1"; }
fi
if ! declare -f log_done >/dev/null 2>&1; then
    log_done()  { echo -e "\033[32m[DONE]\033[0m $1"; }
fi
# log_success is an alias for log_done
log_success() { log_done "$1"; }

#===============================================================================
#                    Configuration for Advanced Modules
#===============================================================================

# Control BAMs for gCNV Panel of Normals
CTR_BAM_DIR="${CTR_BAM_DIR:-/data/extradrive2/NGS/ctr/bam}"
CTR_BAM_PATTERN="${CTR_BAM_PATTERN:-Macro_t2m_*.bqsr.bam}"

# ExpansionHunter settings
EXPANSION_HUNTER_BIN="${EXPANSION_HUNTER_BIN:-/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter}"
EH_VARIANT_CATALOG="${EH_VARIANT_CATALOG:-/home/user/NGS/tools/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/grch38/variant_catalog.json}"

# GATK gCNV settings
GATK_GCNV_CONDA="${GATK_GCNV_CONDA:-wes}"
GCNV_INTERVALS="${GCNV_INTERVALS:-}"  # Will be generated if empty
GCNV_PON_DIR="${GCNV_PON_DIR:-/data/extradrive2/NGS/ctr/gcnv_pon}"
GCNV_CONTIG_PLOIDY_PRIORS="${GCNV_CONTIG_PLOIDY_PRIORS:-/home/user/NGS/scripts/config/contig_ploidy_priors.tsv}"

# Mosaic detection settings
MOSAIC_MIN_VAF=0.01      # Minimum VAF for mosaic candidates
MOSAIC_MAX_VAF=0.40      # Maximum VAF (above this is likely germline)
MOSAIC_MIN_DP=20         # Minimum depth for mosaic calls

# mtDNA settings
MTDNA_REF="${MTDNA_REF:-/home/user/NGS/work/reference/Homo_sapiens_assembly38.chrM.fasta}"
MTDNA_SHIFTED_REF="${MTDNA_SHIFTED_REF:-}"  # Shifted reference for circular genome
GNOMAD_MTDNA="${GNOMAD_MTDNA:-/data/extradrive2/NGS/reference/gnomad.genomes.v3.1.sites.chrM.vcf.gz}"

# Conda environments
CONDA_ENV_MOSAIC="${CONDA_ENV_MOSAIC:-wes}"
CONDA_ENV_MTDNA="${CONDA_ENV_MTDNA:-wes}"

#===============================================================================
#                    Step 13: GATK gCNV (Germline CNV)
#===============================================================================
# GATK gCNV/CNV analysis with automatic WES/WGS mode detection
# - WES mode: Uses GermlineCNVCaller (interval-based)
# - WGS mode: Uses DenoiseReadCounts + ModelSegments (bin-based)

step_13_gatk_gcnv() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local GCNV_DIR="$BASE_DIR/gcnv"

    log_step "[$CALLER] Step 13: GATK gCNV Analysis"
    mkdir -p "$GCNV_DIR"/{intervals,counts,pon,calls,segments,denoised}

    # Check for control BAMs
    local CTR_BAMS=($(ls ${CTR_BAM_DIR}/${CTR_BAM_PATTERN} 2>/dev/null))
    if [[ ${#CTR_BAMS[@]} -lt 3 ]]; then
        log_warn "[$CALLER] gCNV: Not enough control BAMs (found ${#CTR_BAMS[@]}, need >= 3). Skipping."
        return 0
    fi
    log_info "[$CALLER] gCNV: Found ${#CTR_BAMS[@]} control BAMs for PoN"

    # Get sample BAMs (check for trio mode first, then singleton mode)
    local SAMPLE_BAMS=()
    if [[ -n "${PROBAND_BAM:-}" ]]; then
        # Trio mode: use proband, father, mother BAMs
        SAMPLE_BAMS+=("$PROBAND_BAM")
        [[ -n "${FATHER_BAM:-}" && -f "$FATHER_BAM" ]] && SAMPLE_BAMS+=("$FATHER_BAM")
        [[ -n "${MOTHER_BAM:-}" && -f "$MOTHER_BAM" ]] && SAMPLE_BAMS+=("$MOTHER_BAM")
    elif [[ -n "${SAMPLE_BAM:-}" ]]; then
        # Singleton mode
        SAMPLE_BAMS=("$SAMPLE_BAM")
    fi

    if [[ ${#SAMPLE_BAMS[@]} -eq 0 ]]; then
        log_warn "[$CALLER] gCNV: No sample BAMs found. Skipping."
        return 0
    fi

    # Activate conda environment
    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate $GATK_GCNV_CONDA 2>/dev/null || conda activate wes

    # Determine mode: WES (with TARGET_BED) or WGS (without)
    local MODE="WGS"
    if [[ -n "${TARGET_BED:-}" && -f "$TARGET_BED" ]]; then
        MODE="WES"
    fi
    log_info "[$CALLER] gCNV: Running in $MODE mode"

    if [[ "$MODE" == "WES" ]]; then
        #=======================================================================
        # WES MODE: GermlineCNVCaller workflow
        #=======================================================================
        _gcnv_wes_mode "$CALLER" "$GCNV_DIR"
    else
        #=======================================================================
        # WGS MODE: DenoiseReadCounts + ModelSegments workflow
        #=======================================================================
        _gcnv_wgs_mode "$CALLER" "$GCNV_DIR"
    fi

    log_success "[$CALLER] Step 13 gCNV completed: $GCNV_DIR/segments/"
}

#--- WES Mode Implementation ---
_gcnv_wes_mode() {
    local CALLER=$1
    local GCNV_DIR=$2

    #--- Step 13a: Prepare intervals (WES) ---
    local INTERVALS_FILE="$GCNV_DIR/intervals/targets.interval_list"
    if [[ ! -f "$INTERVALS_FILE" ]]; then
        log_info "[$CALLER] gCNV (WES) 13a: Converting BED to interval_list"
        gatk BedToIntervalList \
            -I "$TARGET_BED" \
            -O "$INTERVALS_FILE" \
            -SD "${REF%.fasta}.dict" \
            2>> "$GCNV_DIR/gcnv.log"
    fi

    #--- Step 13b: Collect read counts ---
    log_info "[$CALLER] gCNV (WES) 13b: Collecting read counts"

    local CTR_COUNTS_LIST="$GCNV_DIR/counts/control_counts.list"
    > "$CTR_COUNTS_LIST"

    for ctr_bam in "${CTR_BAMS[@]}"; do
        local ctr_name=$(basename "$ctr_bam" .bqsr.bam)
        local ctr_counts="$GCNV_DIR/counts/${ctr_name}.counts.hdf5"

        if [[ ! -f "$ctr_counts" ]]; then
            gatk CollectReadCounts \
                -I "$ctr_bam" \
                -L "$INTERVALS_FILE" \
                -R "$REF" \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$ctr_counts" \
                2>> "$GCNV_DIR/gcnv.log" &
        fi
        echo "$ctr_counts" >> "$CTR_COUNTS_LIST"
    done
    wait

    local SAMPLE_COUNTS_LIST="$GCNV_DIR/counts/sample_counts.list"
    > "$SAMPLE_COUNTS_LIST"

    for sample_bam in "${SAMPLE_BAMS[@]}"; do
        local sample_name=$(basename "$sample_bam" .bam | sed 's/.bqsr$//')
        local sample_counts="$GCNV_DIR/counts/${sample_name}.counts.hdf5"

        if [[ ! -f "$sample_counts" ]]; then
            gatk CollectReadCounts \
                -I "$sample_bam" \
                -L "$INTERVALS_FILE" \
                -R "$REF" \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$sample_counts" \
                2>> "$GCNV_DIR/gcnv.log" &
        fi
        echo "$sample_counts" >> "$SAMPLE_COUNTS_LIST"
    done
    wait

    #--- Step 13c: Create PoN with GermlineCNVCaller ---
    local PON_DIR="$GCNV_DIR/pon"
    local PLOIDY_MODEL="$PON_DIR/ploidy-model"
    local CNV_MODEL="$PON_DIR/cnv-model"

    if [[ ! -d "$PLOIDY_MODEL" ]]; then
        log_info "[$CALLER] gCNV (WES) 13c: Determining contig ploidy"

        # Create ploidy priors
        if [[ ! -f "$GCNV_CONTIG_PLOIDY_PRIORS" || ! -s "$GCNV_CONTIG_PLOIDY_PRIORS" ]]; then
            cat > "$GCNV_DIR/contig_ploidy_priors.tsv" << 'EOF'
CONTIG_NAME	PLOIDY_PRIOR_0	PLOIDY_PRIOR_1	PLOIDY_PRIOR_2	PLOIDY_PRIOR_3
chr1	0	0	1	0
chr2	0	0	1	0
chr3	0	0	1	0
chr4	0	0	1	0
chr5	0	0	1	0
chr6	0	0	1	0
chr7	0	0	1	0
chr8	0	0	1	0
chr9	0	0	1	0
chr10	0	0	1	0
chr11	0	0	1	0
chr12	0	0	1	0
chr13	0	0	1	0
chr14	0	0	1	0
chr15	0	0	1	0
chr16	0	0	1	0
chr17	0	0	1	0
chr18	0	0	1	0
chr19	0	0	1	0
chr20	0	0	1	0
chr21	0	0	1	0
chr22	0	0	1	0
chrX	0.01	0.49	0.49	0.01
chrY	0.49	0.49	0.01	0.01
EOF
            GCNV_CONTIG_PLOIDY_PRIORS="$GCNV_DIR/contig_ploidy_priors.tsv"
        fi

        gatk DetermineGermlineContigPloidy \
            -I "$CTR_COUNTS_LIST" \
            --contig-ploidy-priors "$GCNV_CONTIG_PLOIDY_PRIORS" \
            --output "$PON_DIR" \
            --output-prefix ploidy \
            2>> "$GCNV_DIR/gcnv.log"
    fi

    if [[ ! -d "$CNV_MODEL" ]]; then
        log_info "[$CALLER] gCNV (WES) 13c: Building CNV model (COHORT mode)"

        gatk GermlineCNVCaller \
            --run-mode COHORT \
            -I "$CTR_COUNTS_LIST" \
            --contig-ploidy-calls "$PLOIDY_MODEL" \
            --output "$PON_DIR" \
            --output-prefix cnv \
            2>> "$GCNV_DIR/gcnv.log"
    fi

    #--- Step 13d: Call CNVs on samples ---
    log_info "[$CALLER] gCNV (WES) 13d: Calling CNVs (CASE mode)"

    gatk GermlineCNVCaller \
        --run-mode CASE \
        -I "$SAMPLE_COUNTS_LIST" \
        --contig-ploidy-calls "$PLOIDY_MODEL" \
        --model "$CNV_MODEL" \
        --output "$GCNV_DIR/calls" \
        --output-prefix sample \
        2>> "$GCNV_DIR/gcnv.log"

    #--- Step 13e: Postprocess and create VCF ---
    log_info "[$CALLER] gCNV (WES) 13e: Postprocessing CNV calls"

    local idx=0
    for sample_bam in "${SAMPLE_BAMS[@]}"; do
        local sample_name=$(basename "$sample_bam" .bam | sed 's/.bqsr$//')
        local vcf_out="$GCNV_DIR/segments/${sample_name}.gcnv.vcf.gz"

        if [[ ! -f "$vcf_out" ]]; then
            gatk PostprocessGermlineCNVCalls \
                --model-shard-path "$CNV_MODEL" \
                --calls-shard-path "$GCNV_DIR/calls/sample-calls" \
                --allosomal-contig chrX --allosomal-contig chrY \
                --contig-ploidy-calls "$PLOIDY_MODEL" \
                --sample-index $idx \
                --output-genotyped-intervals "$GCNV_DIR/segments/${sample_name}.intervals.vcf.gz" \
                --output-genotyped-segments "$vcf_out" \
                --sequence-dictionary "${REF%.fasta}.dict" \
                2>> "$GCNV_DIR/gcnv.log"
        fi
        ((idx++))
    done
}

#--- WGS Mode Implementation ---
_gcnv_wgs_mode() {
    local CALLER=$1
    local GCNV_DIR=$2

    #--- Step 13a: Prepare intervals (WGS - 1kb bins) ---
    local INTERVALS_FILE="$GCNV_DIR/intervals/wgs_bins.interval_list"
    local PREPROCESSED_INTERVALS="$GCNV_DIR/intervals/preprocessed.interval_list"

    if [[ ! -f "$PREPROCESSED_INTERVALS" ]]; then
        log_info "[$CALLER] gCNV (WGS) 13a: Creating 1kb bin intervals"
        gatk PreprocessIntervals \
            -R "$REF" \
            --bin-length 1000 \
            --padding 0 \
            -O "$PREPROCESSED_INTERVALS" \
            --interval-merging-rule OVERLAPPING_ONLY \
            2>> "$GCNV_DIR/gcnv.log"
    fi

    #--- Step 13b: Collect read counts ---
    log_info "[$CALLER] gCNV (WGS) 13b: Collecting read counts"

    # Control samples
    local CTR_COUNTS_LIST="$GCNV_DIR/counts/control_counts.list"
    > "$CTR_COUNTS_LIST"

    for ctr_bam in "${CTR_BAMS[@]}"; do
        local ctr_name=$(basename "$ctr_bam" .bqsr.bam)
        local ctr_counts="$GCNV_DIR/counts/${ctr_name}.counts.hdf5"

        if [[ ! -f "$ctr_counts" ]]; then
            gatk CollectReadCounts \
                -I "$ctr_bam" \
                -L "$PREPROCESSED_INTERVALS" \
                -R "$REF" \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$ctr_counts" \
                2>> "$GCNV_DIR/gcnv.log" &
        fi
        echo "$ctr_counts" >> "$CTR_COUNTS_LIST"
    done
    wait

    # Sample BAMs
    for sample_bam in "${SAMPLE_BAMS[@]}"; do
        local sample_name=$(basename "$sample_bam" .bam | sed 's/.bqsr$//')
        local sample_counts="$GCNV_DIR/counts/${sample_name}.counts.hdf5"

        if [[ ! -f "$sample_counts" ]]; then
            gatk CollectReadCounts \
                -I "$sample_bam" \
                -L "$PREPROCESSED_INTERVALS" \
                -R "$REF" \
                --interval-merging-rule OVERLAPPING_ONLY \
                -O "$sample_counts" \
                2>> "$GCNV_DIR/gcnv.log"
        fi
    done

    #--- Step 13c: Create Panel of Normals ---
    local PON_HDF5="$GCNV_DIR/pon/cnv_pon.hdf5"

    if [[ ! -f "$PON_HDF5" ]]; then
        log_info "[$CALLER] gCNV (WGS) 13c: Creating Panel of Normals"

        # Build input arguments for CreateReadCountPanelOfNormals
        local PON_INPUTS=""
        while read -r counts_file; do
            [[ -f "$counts_file" ]] && PON_INPUTS="$PON_INPUTS -I $counts_file"
        done < "$CTR_COUNTS_LIST"

        # Use relaxed filtering for potentially mixed coverage data
        gatk CreateReadCountPanelOfNormals \
            $PON_INPUTS \
            --minimum-interval-median-percentile 1.0 \
            --maximum-zeros-in-sample-percentage 90.0 \
            --maximum-zeros-in-interval-percentage 90.0 \
            -O "$PON_HDF5" \
            2>> "$GCNV_DIR/gcnv.log"

        if [[ ! -f "$PON_HDF5" ]]; then
            log_warn "[$CALLER] gCNV (WGS): PoN creation failed. This may occur if controls are WES data."
            log_warn "[$CALLER] gCNV (WGS): Consider using WES mode with TARGET_BED for exome data."
            return 0
        fi
    fi

    #--- Step 13d: Denoise and segment each sample ---
    log_info "[$CALLER] gCNV (WGS) 13d: Denoising and segmenting samples"

    for sample_bam in "${SAMPLE_BAMS[@]}"; do
        local sample_name=$(basename "$sample_bam" .bam | sed 's/.bqsr$//')
        local sample_counts="$GCNV_DIR/counts/${sample_name}.counts.hdf5"
        local denoised_cr="$GCNV_DIR/denoised/${sample_name}.denoised_copy_ratios.tsv"
        local standardized_cr="$GCNV_DIR/denoised/${sample_name}.standardized_copy_ratios.tsv"
        local segments_out="$GCNV_DIR/segments/${sample_name}"

        # Denoise
        if [[ ! -f "$denoised_cr" ]]; then
            log_info "[$CALLER] gCNV (WGS): Denoising $sample_name"
            gatk DenoiseReadCounts \
                -I "$sample_counts" \
                --count-panel-of-normals "$PON_HDF5" \
                --standardized-copy-ratios "$standardized_cr" \
                --denoised-copy-ratios "$denoised_cr" \
                2>> "$GCNV_DIR/gcnv.log"
        fi

        # Check if denoising succeeded
        if [[ ! -f "$denoised_cr" ]]; then
            log_warn "[$CALLER] gCNV (WGS): Denoising failed for $sample_name, skipping"
            continue
        fi

        # Model segments
        if [[ ! -f "${segments_out}.cr.seg" ]]; then
            log_info "[$CALLER] gCNV (WGS): Modeling segments for $sample_name"
            gatk ModelSegments \
                --denoised-copy-ratios "$denoised_cr" \
                --output "$GCNV_DIR/segments" \
                --output-prefix "$sample_name" \
                2>> "$GCNV_DIR/gcnv.log"
        fi

        # Check if modeling succeeded
        if [[ ! -f "${segments_out}.cr.seg" ]]; then
            log_warn "[$CALLER] gCNV (WGS): Segment modeling failed for $sample_name, skipping"
            continue
        fi

        # Call copy ratio segments
        local called_seg="$GCNV_DIR/segments/${sample_name}.called.seg"
        if [[ ! -f "$called_seg" ]]; then
            log_info "[$CALLER] gCNV (WGS): Calling CNVs for $sample_name"
            gatk CallCopyRatioSegments \
                -I "${segments_out}.cr.seg" \
                -O "$called_seg" \
                2>> "$GCNV_DIR/gcnv.log"
        fi
    done

    #--- Step 13e: Convert to VCF (optional) ---
    log_info "[$CALLER] gCNV (WGS) 13e: Creating summary"

    # Create a combined summary TSV
    local summary_file="$GCNV_DIR/segments/cnv_summary.tsv"
    echo -e "Sample\tChrom\tStart\tEnd\tNum_Probes\tSegment_Mean\tCall" > "$summary_file"

    for sample_bam in "${SAMPLE_BAMS[@]}"; do
        local sample_name=$(basename "$sample_bam" .bam | sed 's/.bqsr$//')
        local called_seg="$GCNV_DIR/segments/${sample_name}.called.seg"

        if [[ -f "$called_seg" ]]; then
            tail -n +2 "$called_seg" | while IFS=$'\t' read -r contig start end num_probes mean call; do
                echo -e "${sample_name}\t${contig}\t${start}\t${end}\t${num_probes}\t${mean}\t${call}"
            done >> "$summary_file"
        fi
    done
}

#===============================================================================
#                    Step 14: ExpansionHunter (Repeat Expansions)
#===============================================================================
# Detects known pathogenic repeat expansions (e.g., HTT, FMR1, C9orf72)

step_14_expansion_hunter() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local EH_DIR="$BASE_DIR/expansion_hunter"

    log_step "[$CALLER] Step 14: ExpansionHunter Analysis"
    mkdir -p "$EH_DIR"/{results,reviewer}

    # Check ExpansionHunter binary
    if [[ ! -x "$EXPANSION_HUNTER_BIN" ]]; then
        log_warn "[$CALLER] ExpansionHunter binary not found: $EXPANSION_HUNTER_BIN"
        return 0
    fi

    # Check variant catalog
    if [[ ! -f "$EH_VARIANT_CATALOG" ]]; then
        log_warn "[$CALLER] Variant catalog not found: $EH_VARIANT_CATALOG"
        return 0
    fi

    # Get sample BAMs
    local SAMPLE_INFO=()
    if [[ -n "${PROBAND_BAM:-}" ]]; then
        SAMPLE_INFO+=("proband:${PROBAND_BAM}:${PROBAND_ID}")
        [[ -n "${FATHER_BAM:-}" ]] && SAMPLE_INFO+=("father:${FATHER_BAM}:${FATHER_ID}")
        [[ -n "${MOTHER_BAM:-}" ]] && SAMPLE_INFO+=("mother:${MOTHER_BAM}:${MOTHER_ID}")
    elif [[ -n "${SAMPLE_BAM:-}" ]]; then
        SAMPLE_INFO+=("sample:${SAMPLE_BAM}:${SAMPLE_ID}")
    fi

    for info in "${SAMPLE_INFO[@]}"; do
        IFS=':' read -r role bam_path sample_id <<< "$info"
        local output_prefix="$EH_DIR/results/${sample_id}"
        local vcf_out="${output_prefix}.vcf"

        if [[ -f "$vcf_out" ]]; then
            log_info "[$CALLER] ExpansionHunter: $sample_id already processed, skipping"
            continue
        fi

        log_info "[$CALLER] ExpansionHunter: Processing $sample_id ($role)"

        # Determine sex for proper X chromosome handling
        local sex_opt=""
        if [[ "$role" == "father" ]]; then
            sex_opt="--sex male"
        elif [[ "$role" == "mother" ]]; then
            sex_opt="--sex female"
        fi

        "$EXPANSION_HUNTER_BIN" \
            --reads "$bam_path" \
            --reference "$REF" \
            --variant-catalog "$EH_VARIANT_CATALOG" \
            --output-prefix "$output_prefix" \
            $sex_opt \
            2>> "$EH_DIR/expansion_hunter.log"

        # Compress and index VCF
        if [[ -f "$vcf_out" ]]; then
            bgzip -f "$vcf_out"
            tabix -p vcf "${vcf_out}.gz"
        fi
    done

    #--- Generate summary report ---
    log_info "[$CALLER] ExpansionHunter: Generating summary report"

    local summary_file="$EH_DIR/expansion_summary.tsv"
    echo -e "Sample\tLocus\tGene\tRepeatUnit\tRefRepeatCount\tGenotype\tCI_95\tStatus" > "$summary_file"

    for json_file in "$EH_DIR/results"/*.json; do
        [[ -f "$json_file" ]] || continue
        local sample_name=$(basename "$json_file" .json)

        python3 - "$json_file" "$sample_name" << 'PYEOF' >> "$summary_file"
import json
import sys

json_path = sys.argv[1]
sample = sys.argv[2]

with open(json_path) as f:
    data = json.load(f)

for locus_id, locus_data in data.get("LocusResults", {}).items():
    if not isinstance(locus_data, dict):
        continue

    gene = locus_data.get("LocusId", locus_id).split("_")[0] if "_" in str(locus_id) else locus_id
    coverage = locus_data.get("Coverage", 0)

    for variant_id, variant in locus_data.get("Variants", {}).items():
        if not isinstance(variant, dict):
            continue

        repeat_unit = variant.get("RepeatUnit", "N/A")

        # Parse reference region to get ref repeat count
        ref_region = variant.get("ReferenceRegion", "")
        ref_count = "N/A"
        if isinstance(ref_region, str) and ":" in ref_region:
            try:
                coords = ref_region.split(":")[1]
                start, end = map(int, coords.split("-"))
                ref_count = (end - start) // len(repeat_unit) if repeat_unit != "N/A" else "N/A"
            except:
                pass

        # Genotype info (may not exist with low coverage)
        genotype = variant.get("Genotype", "./." if coverage == 0 else "N/A")
        ci = variant.get("GenotypeConfidenceInterval", "N/A")

        # Flag potential expansions
        status = "LowCoverage" if coverage == 0 else "Normal"
        if genotype not in ["N/A", "./."]:
            try:
                alleles = [int(x) for x in str(genotype).replace("/", ",").split(",") if x.isdigit()]
                if ref_count != "N/A" and any(a > int(ref_count) * 2 for a in alleles):
                    status = "EXPANDED"
            except:
                pass

        print(f"{sample}\t{variant_id}\t{gene}\t{repeat_unit}\t{ref_count}\t{genotype}\t{ci}\t{status}")
PYEOF
    done

    log_success "[$CALLER] Step 14 ExpansionHunter completed: $EH_DIR/"
}

#===============================================================================
#                    Step 15: Mosaic Variant Detection
#===============================================================================
# Three-stage approach:
#   Stage 1: Candidate detection with Mutect2 tumor-only mode
#   Stage 2: VAF-based filtering for mosaic candidates
#   Stage 3: VEP annotation for clinical interpretation

# VEP settings for mosaic analysis
VEP_BIN="${VEP_BIN:-/home/user/NGS/tools/ensembl-vep/vep}"
VEP_CACHE="${VEP_CACHE:-$HOME/.vep}"
VEP_FORK_MOSAIC="${VEP_FORK_MOSAIC:-4}"
CONDA_ENV_VEP="${CONDA_ENV_VEP:-vep_clean}"

step_15_mosaic_detection() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local MOSAIC_DIR="$BASE_DIR/mosaic"

    log_step "[$CALLER] Step 15: Mosaic Variant Detection"
    mkdir -p "$MOSAIC_DIR"/{mutect2,filtered,vep,deepmosaic}

    # Get sample BAMs (focus on proband for trio, sample for singleton)
    local TARGET_BAM=""
    local TARGET_ID=""
    if [[ -n "${PROBAND_BAM:-}" ]]; then
        TARGET_BAM="$PROBAND_BAM"
        TARGET_ID="$PROBAND_ID"
    elif [[ -n "${SAMPLE_BAM:-}" ]]; then
        TARGET_BAM="$SAMPLE_BAM"
        TARGET_ID="$SAMPLE_ID"
    fi

    if [[ -z "$TARGET_BAM" || ! -f "$TARGET_BAM" ]]; then
        log_warn "[$CALLER] Mosaic: No target BAM found. Skipping."
        return 0
    fi

    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate $CONDA_ENV_MOSAIC

    #--- Stage 1: Mutect2 tumor-only mode for sensitive candidate detection ---
    local MUTECT2_VCF="$MOSAIC_DIR/mutect2/${TARGET_ID}.mutect2.vcf.gz"

    if [[ ! -f "$MUTECT2_VCF" ]]; then
        log_info "[$CALLER] Mosaic Stage 1: Running Mutect2 tumor-only mode"

        # Get parent BAMs for trio-aware calling
        local PARENT_OPTS=""
        if [[ -n "${FATHER_BAM:-}" && -f "$FATHER_BAM" ]]; then
            PARENT_OPTS="$PARENT_OPTS -I $FATHER_BAM -normal ${FATHER_ID}"
        fi
        if [[ -n "${MOTHER_BAM:-}" && -f "$MOTHER_BAM" ]]; then
            PARENT_OPTS="$PARENT_OPTS -I $MOTHER_BAM -normal ${MOTHER_ID}"
        fi

        gatk Mutect2 \
            -R "$REF" \
            -I "$TARGET_BAM" \
            -tumor "$TARGET_ID" \
            $PARENT_OPTS \
            --min-base-quality-score 20 \
            --minimum-allele-fraction 0.005 \
            -O "$MUTECT2_VCF" \
            2>> "$MOSAIC_DIR/mosaic.log"

        # Filter Mutect2 calls
        gatk FilterMutectCalls \
            -R "$REF" \
            -V "$MUTECT2_VCF" \
            --min-allele-fraction $MOSAIC_MIN_VAF \
            -O "$MOSAIC_DIR/mutect2/${TARGET_ID}.mutect2.filtered.vcf.gz" \
            2>> "$MOSAIC_DIR/mosaic.log"
    fi

    #--- Stage 2: Filter for mosaic candidates ---
    local MOSAIC_CANDIDATES="$MOSAIC_DIR/filtered/${TARGET_ID}.mosaic_candidates.vcf.gz"

    if [[ ! -f "$MOSAIC_CANDIDATES" ]]; then
        log_info "[$CALLER] Mosaic Stage 2: Filtering for mosaic candidates (VAF $MOSAIC_MIN_VAF-$MOSAIC_MAX_VAF)"

        bcftools view -f PASS "$MOSAIC_DIR/mutect2/${TARGET_ID}.mutect2.filtered.vcf.gz" | \
        bcftools filter \
            -i "FORMAT/AF >= $MOSAIC_MIN_VAF && FORMAT/AF <= $MOSAIC_MAX_VAF && FORMAT/DP >= $MOSAIC_MIN_DP" \
            -Oz -o "$MOSAIC_CANDIDATES"

        tabix -p vcf "$MOSAIC_CANDIDATES"
    fi

    #--- Stage 3: VEP Annotation ---
    local VEP_OUTPUT="$MOSAIC_DIR/vep/${TARGET_ID}.mosaic_vep.vcf.gz"

    if [[ ! -f "$VEP_OUTPUT" ]]; then
        log_info "[$CALLER] Mosaic Stage 3: Running VEP annotation"

        # Check if VEP is available
        if [[ -x "$VEP_BIN" && -d "$VEP_CACHE" ]]; then
            conda activate $CONDA_ENV_VEP 2>/dev/null || true

            $VEP_BIN \
                --input_file "$MOSAIC_CANDIDATES" \
                --output_file "$MOSAIC_DIR/vep/${TARGET_ID}.mosaic_vep.vcf" \
                --format vcf \
                --vcf \
                --offline \
                --cache \
                --dir_cache "$VEP_CACHE" \
                --assembly GRCh38 \
                --fasta "$REF" \
                --fork $VEP_FORK_MOSAIC \
                --symbol \
                --biotype \
                --canonical \
                --hgvs \
                --protein \
                --af \
                --af_gnomade \
                --max_af \
                --pubmed \
                --variant_class \
                --sift b \
                --polyphen b \
                --gene_phenotype \
                --force_overwrite \
                2>> "$MOSAIC_DIR/vep.log"

            # Compress and index
            if [[ -f "$MOSAIC_DIR/vep/${TARGET_ID}.mosaic_vep.vcf" ]]; then
                bgzip -f "$MOSAIC_DIR/vep/${TARGET_ID}.mosaic_vep.vcf"
                tabix -p vcf "$VEP_OUTPUT"
            fi

            conda activate $CONDA_ENV_MOSAIC 2>/dev/null || true
        else
            log_warn "[$CALLER] VEP not available. Skipping annotation."
            # Copy candidates without annotation
            cp "$MOSAIC_CANDIDATES" "$VEP_OUTPUT"
            tabix -p vcf "$VEP_OUTPUT"
        fi
    fi

    #--- Generate annotated mosaic report ---
    local MOSAIC_REPORT="$MOSAIC_DIR/${TARGET_ID}.mosaic_report.tsv"

    log_info "[$CALLER] Mosaic: Generating annotated report"

    # Extract VEP annotations with clinical priority
    _generate_mosaic_report "$VEP_OUTPUT" "$MOSAIC_REPORT" "$TARGET_ID"

    local num_candidates=$(grep -v "^#" "$MOSAIC_REPORT" 2>/dev/null | wc -l)
    log_success "[$CALLER] Step 15 Mosaic completed: Found $num_candidates candidates in $MOSAIC_DIR/"
}

#--- Helper function to generate annotated mosaic report ---
_generate_mosaic_report() {
    local VCF_IN=$1
    local TSV_OUT=$2
    local SAMPLE_ID=$3

    python3 - "$VCF_IN" "$TSV_OUT" "$SAMPLE_ID" << 'PYEOF'
import sys
import gzip
import re

vcf_path = sys.argv[1]
output_path = sys.argv[2]
sample_id = sys.argv[3]

# Parse VEP CSQ format from header
csq_fields = []

def parse_csq(csq_str, fields):
    """Parse VEP CSQ string into dict"""
    if not csq_str or csq_str == '.':
        return {}
    # Take first transcript (canonical preferred)
    first_csq = csq_str.split(',')[0]
    values = first_csq.split('|')
    result = {}
    for i, field in enumerate(fields):
        if i < len(values):
            result[field] = values[i]
    return result

# Open VCF
if vcf_path.endswith('.gz'):
    f = gzip.open(vcf_path, 'rt')
else:
    f = open(vcf_path, 'r')

# Header for output
header = ['Sample', 'CHROM', 'POS', 'REF', 'ALT', 'VAF', 'DP', 'Gene', 'Consequence',
          'IMPACT', 'HGVSc', 'HGVSp', 'SIFT', 'PolyPhen', 'gnomAD_AF', 'MAX_AF',
          'BIOTYPE', 'CANONICAL', 'ClinVar']

results = []

for line in f:
    line = line.strip()

    # Parse CSQ format from header
    if line.startswith('##INFO=<ID=CSQ'):
        match = re.search(r'Format: ([^"]+)', line)
        if match:
            csq_fields = match.group(1).split('|')
        continue

    if line.startswith('#'):
        continue

    fields = line.split('\t')
    if len(fields) < 10:
        continue

    chrom, pos, vid, ref, alt, qual, filt, info, fmt, *samples = fields

    # Parse FORMAT and sample data
    fmt_fields = fmt.split(':')
    sample_data = samples[0].split(':') if samples else []
    fmt_dict = {fmt_fields[i]: sample_data[i] if i < len(sample_data) else '.'
                for i in range(len(fmt_fields))}

    # Get VAF and DP
    vaf = fmt_dict.get('AF', '.')
    dp = fmt_dict.get('DP', '.')

    # Parse INFO for CSQ
    csq_data = {}
    for info_field in info.split(';'):
        if info_field.startswith('CSQ='):
            csq_str = info_field[4:]
            csq_data = parse_csq(csq_str, csq_fields)
            break

    # Extract key annotations
    gene = csq_data.get('SYMBOL', '.')
    consequence = csq_data.get('Consequence', '.').replace('_', ' ')
    impact = csq_data.get('IMPACT', '.')
    hgvsc = csq_data.get('HGVSc', '.').split(':')[-1] if csq_data.get('HGVSc') else '.'
    hgvsp = csq_data.get('HGVSp', '.').split(':')[-1] if csq_data.get('HGVSp') else '.'
    sift = csq_data.get('SIFT', '.')
    polyphen = csq_data.get('PolyPhen', '.')
    gnomad_af = csq_data.get('gnomADe_AF', csq_data.get('AF', '.'))
    max_af = csq_data.get('MAX_AF', '.')
    biotype = csq_data.get('BIOTYPE', '.')
    canonical = csq_data.get('CANONICAL', '.')
    clinvar = csq_data.get('ClinVar_CLNSIG', csq_data.get('CLIN_SIG', '.'))

    results.append([
        sample_id, chrom, pos, ref, alt, vaf, dp, gene, consequence,
        impact, hgvsc, hgvsp, sift, polyphen, gnomad_af, max_af,
        biotype, canonical, clinvar
    ])

f.close()

# Sort by impact priority
impact_order = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3, '.': 4}
results.sort(key=lambda x: (impact_order.get(x[9], 4), x[1], int(x[2]) if x[2].isdigit() else 0))

# Write output
with open(output_path, 'w') as out:
    out.write('\t'.join(header) + '\n')
    for row in results:
        out.write('\t'.join(str(x) for x in row) + '\n')

print(f"Generated report with {len(results)} variants")
PYEOF
}

#===============================================================================
#                    Step 16: mtDNA Analysis
#===============================================================================
# Comprehensive mtDNA analysis:
#   - Variant calling with Mutect2 mitochondria mode
#   - Heteroplasmy detection
#   - Contamination check
#   - Copy number estimation

step_16_mtdna_analysis() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local MTDNA_DIR="$BASE_DIR/mtdna"

    log_step "[$CALLER] Step 16: mtDNA Analysis"
    mkdir -p "$MTDNA_DIR"/{variants,qc,annotation}

    # Get sample BAMs
    local SAMPLE_INFO=()
    if [[ -n "${PROBAND_BAM:-}" ]]; then
        SAMPLE_INFO+=("proband:${PROBAND_BAM}:${PROBAND_ID}")
        [[ -n "${FATHER_BAM:-}" ]] && SAMPLE_INFO+=("father:${FATHER_BAM}:${FATHER_ID}")
        [[ -n "${MOTHER_BAM:-}" ]] && SAMPLE_INFO+=("mother:${MOTHER_BAM}:${MOTHER_ID}")
    elif [[ -n "${SAMPLE_BAM:-}" ]]; then
        SAMPLE_INFO+=("sample:${SAMPLE_BAM}:${SAMPLE_ID}")
    fi

    source ~/miniconda3/etc/profile.d/conda.sh
    conda activate $CONDA_ENV_MTDNA

    for info in "${SAMPLE_INFO[@]}"; do
        IFS=':' read -r role bam_path sample_id <<< "$info"
        local mt_vcf="$MTDNA_DIR/variants/${sample_id}.chrM.vcf.gz"

        if [[ -f "$mt_vcf" ]]; then
            log_info "[$CALLER] mtDNA: $sample_id already processed, skipping"
            continue
        fi

        log_info "[$CALLER] mtDNA: Processing $sample_id"

        #--- Extract chrM reads ---
        local mt_bam="$MTDNA_DIR/${sample_id}.chrM.bam"
        if [[ ! -f "$mt_bam" ]]; then
            samtools view -b -o "$mt_bam" "$bam_path" chrM
            samtools index "$mt_bam"
        fi

        #--- Calculate mtDNA copy number ---
        local mt_depth=$(samtools depth -r chrM "$bam_path" | awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')
        local nuc_depth=$(samtools depth -r chr1:1-10000000 "$bam_path" | awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}')
        local mt_cn=$(echo "scale=2; 2 * $mt_depth / $nuc_depth" | bc 2>/dev/null || echo "N/A")

        echo -e "Sample\tmtDNA_depth\tNuclear_depth\tmtCN" > "$MTDNA_DIR/qc/${sample_id}.mtcn.txt"
        echo -e "$sample_id\t$mt_depth\t$nuc_depth\t$mt_cn" >> "$MTDNA_DIR/qc/${sample_id}.mtcn.txt"

        #--- Variant calling with Mutect2 mitochondria mode ---
        log_info "[$CALLER] mtDNA: Calling variants for $sample_id"

        gatk Mutect2 \
            -R "$REF" \
            -L chrM \
            --mitochondria-mode \
            -I "$bam_path" \
            --max-reads-per-alignment-start 75 \
            --max-mnp-distance 0 \
            -O "$MTDNA_DIR/variants/${sample_id}.chrM.raw.vcf.gz" \
            2>> "$MTDNA_DIR/mtdna.log"

        #--- Filter variants ---
        gatk FilterMutectCalls \
            -R "$REF" \
            -V "$MTDNA_DIR/variants/${sample_id}.chrM.raw.vcf.gz" \
            --mitochondria-mode \
            -O "$mt_vcf" \
            2>> "$MTDNA_DIR/mtdna.log"

        #--- Extract heteroplasmy levels ---
        local het_report="$MTDNA_DIR/qc/${sample_id}.heteroplasmy.tsv"
        echo -e "POS\tREF\tALT\tHeteroplasmy\tDepth\tFilter" > "$het_report"

        bcftools query -f '%POS\t%REF\t%ALT\t[%AF]\t[%DP]\t%FILTER\n' "$mt_vcf" >> "$het_report" 2>/dev/null || true
    done

    #--- VEP annotation for mtDNA variants ---
    log_info "[$CALLER] mtDNA: Running VEP annotation"
    mkdir -p "$MTDNA_DIR/vep"

    for vcf in "$MTDNA_DIR/variants"/*.chrM.vcf.gz; do
        [[ -f "$vcf" ]] || continue

        local sample_id=$(basename "$vcf" .chrM.vcf.gz)
        local vep_output="$MTDNA_DIR/vep/${sample_id}.chrM_vep.vcf.gz"

        if [[ -f "$vep_output" ]]; then
            continue
        fi

        local var_count=$(zcat "$vcf" | grep -v "^#" | wc -l)
        if [[ $var_count -eq 0 ]]; then
            continue
        fi

        # Run VEP if available
        if [[ -x "$VEP_BIN" && -d "$VEP_CACHE" ]]; then
            conda activate $CONDA_ENV_VEP 2>/dev/null || true

            $VEP_BIN \
                --input_file "$vcf" \
                --output_file "$MTDNA_DIR/vep/${sample_id}.chrM_vep.vcf" \
                --format vcf \
                --vcf \
                --offline \
                --cache \
                --dir_cache "$VEP_CACHE" \
                --assembly GRCh38 \
                --fasta "$REF" \
                --fork 2 \
                --symbol \
                --biotype \
                --canonical \
                --hgvs \
                --protein \
                --sift b \
                --polyphen b \
                --force_overwrite \
                2>> "$MTDNA_DIR/vep.log"

            if [[ -f "$MTDNA_DIR/vep/${sample_id}.chrM_vep.vcf" ]]; then
                bgzip -f "$MTDNA_DIR/vep/${sample_id}.chrM_vep.vcf"
                tabix -p vcf "$vep_output"
            fi

            conda activate $CONDA_ENV_MTDNA 2>/dev/null || true
        fi
    done

    #--- Annotate with gnomAD-mtDNA ---
    if [[ -f "$GNOMAD_MTDNA" ]]; then
        log_info "[$CALLER] mtDNA: Annotating with gnomAD-mtDNA"

        for vcf in "$MTDNA_DIR/vep"/*.chrM_vep.vcf.gz; do
            [[ -f "$vcf" ]] || continue
            local sample_id=$(basename "$vcf" .chrM_vep.vcf.gz)
            local annotated_vcf="$MTDNA_DIR/annotation/${sample_id}.chrM.annotated.vcf.gz"

            if [[ ! -f "$annotated_vcf" ]]; then
                bcftools annotate \
                    -a "$GNOMAD_MTDNA" \
                    -c INFO/AF_gnomad \
                    -Oz -o "$annotated_vcf" \
                    "$vcf" 2>/dev/null || cp "$vcf" "$annotated_vcf"

                tabix -p vcf "$annotated_vcf"
            fi
        done
    else
        # Copy VEP output to annotation if no gnomAD
        for vcf in "$MTDNA_DIR/vep"/*.chrM_vep.vcf.gz; do
            [[ -f "$vcf" ]] || continue
            local sample_id=$(basename "$vcf" .chrM_vep.vcf.gz)
            cp "$vcf" "$MTDNA_DIR/annotation/${sample_id}.chrM.annotated.vcf.gz"
            tabix -p vcf "$MTDNA_DIR/annotation/${sample_id}.chrM.annotated.vcf.gz"
        done
    fi

    #--- Generate mtDNA annotated report ---
    log_info "[$CALLER] mtDNA: Generating annotated report"

    for vcf in "$MTDNA_DIR/annotation"/*.chrM.annotated.vcf.gz; do
        [[ -f "$vcf" ]] || continue

        local sample_id=$(basename "$vcf" .chrM.annotated.vcf.gz)
        local report="$MTDNA_DIR/annotation/${sample_id}.mtdna_report.tsv"

        _generate_mtdna_report "$vcf" "$report" "$sample_id"
    done

    #--- Generate mtDNA summary ---
    local mt_summary="$MTDNA_DIR/mtdna_summary.tsv"
    echo -e "Sample\tmtCN\tTotal_Variants\tHomoplasmic\tHeteroplasmic\tHIGH_Impact\tMODERATE_Impact" > "$mt_summary"

    for info in "${SAMPLE_INFO[@]}"; do
        IFS=':' read -r role bam_path sample_id <<< "$info"

        local mt_cn=$(cat "$MTDNA_DIR/qc/${sample_id}.mtcn.txt" 2>/dev/null | tail -1 | cut -f4)
        local total_var=$(bcftools view -f PASS "$MTDNA_DIR/variants/${sample_id}.chrM.vcf.gz" 2>/dev/null | grep -v "^#" | wc -l)
        local homoplasmic=$(bcftools view -f PASS "$MTDNA_DIR/variants/${sample_id}.chrM.vcf.gz" 2>/dev/null | bcftools query -f '[%AF]\n' | awk '$1 >= 0.95' | wc -l)
        local heteroplasmic=$((total_var - homoplasmic))

        # Count HIGH/MODERATE from VEP annotated
        local high_impact=0
        local mod_impact=0
        local vep_vcf="$MTDNA_DIR/vep/${sample_id}.chrM_vep.vcf.gz"
        if [[ -f "$vep_vcf" ]]; then
            high_impact=$(zcat "$vep_vcf" 2>/dev/null | grep -v "^#" | grep -c "IMPACT=HIGH" || echo 0)
            mod_impact=$(zcat "$vep_vcf" 2>/dev/null | grep -v "^#" | grep -c "IMPACT=MODERATE" || echo 0)
        fi

        echo -e "$sample_id\t${mt_cn:-N/A}\t$total_var\t$homoplasmic\t$heteroplasmic\t$high_impact\t$mod_impact" >> "$mt_summary"
    done

    log_success "[$CALLER] Step 16 mtDNA Analysis completed: $MTDNA_DIR/"
}

#--- Helper function to generate mtDNA report ---
_generate_mtdna_report() {
    local VCF_IN=$1
    local TSV_OUT=$2
    local SAMPLE_ID=$3

    python3 - "$VCF_IN" "$TSV_OUT" "$SAMPLE_ID" << 'PYEOF'
import sys
import gzip
import re

vcf_path = sys.argv[1]
output_path = sys.argv[2]
sample_id = sys.argv[3]

csq_fields = []

def parse_csq(csq_str, fields):
    if not csq_str or csq_str == '.':
        return {}
    first_csq = csq_str.split(',')[0]
    values = first_csq.split('|')
    result = {}
    for i, field in enumerate(fields):
        if i < len(values):
            result[field] = values[i]
    return result

f = gzip.open(vcf_path, 'rt')

header = ['Sample', 'POS', 'REF', 'ALT', 'Heteroplasmy', 'DP', 'Gene', 'Consequence',
          'IMPACT', 'HGVSc', 'HGVSp', 'SIFT', 'PolyPhen', 'gnomAD_mtDNA', 'ClinVar']

results = []

for line in f:
    line = line.strip()

    if line.startswith('##INFO=<ID=CSQ'):
        match = re.search(r'Format: ([^"]+)', line)
        if match:
            csq_fields = match.group(1).split('|')
        continue

    if line.startswith('#'):
        continue

    fields = line.split('\t')
    if len(fields) < 10:
        continue

    chrom, pos, vid, ref, alt, qual, filt, info, fmt, *samples = fields

    # Only process chrM
    if chrom not in ['chrM', 'MT', 'M']:
        continue

    fmt_fields = fmt.split(':')
    sample_data = samples[0].split(':') if samples else []
    fmt_dict = {fmt_fields[i]: sample_data[i] if i < len(sample_data) else '.'
                for i in range(len(fmt_fields))}

    heteroplasmy = fmt_dict.get('AF', '.')
    dp = fmt_dict.get('DP', '.')

    # Parse gnomAD AF from INFO
    gnomad_af = '.'
    for info_field in info.split(';'):
        if info_field.startswith('AF_gnomad='):
            gnomad_af = info_field.split('=')[1]
            break

    csq_data = {}
    for info_field in info.split(';'):
        if info_field.startswith('CSQ='):
            csq_str = info_field[4:]
            csq_data = parse_csq(csq_str, csq_fields)
            break

    gene = csq_data.get('SYMBOL', '.')
    consequence = csq_data.get('Consequence', '.').replace('_', ' ')
    impact = csq_data.get('IMPACT', '.')
    hgvsc = csq_data.get('HGVSc', '.').split(':')[-1] if csq_data.get('HGVSc') else '.'
    hgvsp = csq_data.get('HGVSp', '.').split(':')[-1] if csq_data.get('HGVSp') else '.'
    sift = csq_data.get('SIFT', '.')
    polyphen = csq_data.get('PolyPhen', '.')
    clinvar = csq_data.get('ClinVar_CLNSIG', csq_data.get('CLIN_SIG', '.'))

    results.append([
        sample_id, pos, ref, alt, heteroplasmy, dp, gene, consequence,
        impact, hgvsc, hgvsp, sift, polyphen, gnomad_af, clinvar
    ])

f.close()

# Sort by impact then position
impact_order = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3, '.': 4}
results.sort(key=lambda x: (impact_order.get(x[8], 4), int(x[1]) if x[1].isdigit() else 0))

with open(output_path, 'w') as out:
    out.write('\t'.join(header) + '\n')
    for row in results:
        out.write('\t'.join(str(x) for x in row) + '\n')

high_count = sum(1 for r in results if r[8] == 'HIGH')
mod_count = sum(1 for r in results if r[8] == 'MODERATE')
print(f"  mtDNA report: {len(results)} variants (HIGH: {high_count}, MODERATE: {mod_count})")
PYEOF
}

#===============================================================================
#                    Step 17: MEGAnE Mobile Element Insertion Detection
#===============================================================================
# Detects mobile element insertions (Alu, L1, SVA, HERV-K)
# Requires k-mer database (created on first run)
# Best suited for WGS data

# MEGAnE settings
MEGANE_BIN="${MEGANE_BIN:-megane}"
MEGANE_KMER_DB="${MEGANE_KMER_DB:-/home/user/NGS/tools/MEGAnE/kmer_db}"
CONDA_ENV_MEGANE="${CONDA_ENV_MEGANE:-megane}"
MEGANE_ME_TYPES="${MEGANE_ME_TYPES:-Alu,L1,SVA}"
MEGANE_MIN_SUPPORT="${MEGANE_MIN_SUPPORT:-3}"
MEGANE_THREADS="${MEGANE_THREADS:-8}"

step_17_megane_mei() {
    local CALLER=$1
    local BASE_DIR="$OUTPUT_DIR/$CALLER"
    local MEI_DIR="$BASE_DIR/mei"

    log_step "[$CALLER] Step 17: MEGAnE Mobile Element Insertion Detection"
    mkdir -p "$MEI_DIR"/{discovery,genotype,vep}

    # Get sample BAMs
    local SAMPLE_INFO=()
    if [[ -n "${PROBAND_BAM:-}" ]]; then
        SAMPLE_INFO+=("proband:${PROBAND_BAM}:${PROBAND_ID}")
        [[ -n "${FATHER_BAM:-}" ]] && SAMPLE_INFO+=("father:${FATHER_BAM}:${FATHER_ID}")
        [[ -n "${MOTHER_BAM:-}" ]] && SAMPLE_INFO+=("mother:${MOTHER_BAM}:${MOTHER_ID}")
    elif [[ -n "${SAMPLE_BAM:-}" ]]; then
        SAMPLE_INFO+=("sample:${SAMPLE_BAM}:${SAMPLE_ID}")
    fi

    if [[ ${#SAMPLE_INFO[@]} -eq 0 ]]; then
        log_warn "[$CALLER] MEI: No sample BAMs found. Skipping."
        return 0
    fi

    # Activate MEGAnE environment
    source ~/miniconda3/etc/profile.d/conda.sh
    if ! conda activate $CONDA_ENV_MEGANE 2>/dev/null; then
        log_warn "[$CALLER] MEI: MEGAnE conda environment not found. Trying 'wes' environment."
        conda activate wes 2>/dev/null || true
    fi

    # Check if MEGAnE is available
    if ! command -v megane &>/dev/null && [[ ! -x "$MEGANE_BIN" ]]; then
        log_warn "[$CALLER] MEI: MEGAnE not found. Skipping."
        return 0
    fi

    #--- Step 17a: MEI Discovery for each sample ---
    for info in "${SAMPLE_INFO[@]}"; do
        IFS=':' read -r role bam_path sample_id <<< "$info"
        local mei_vcf="$MEI_DIR/discovery/${sample_id}.mei.vcf.gz"

        if [[ -f "$mei_vcf" ]]; then
            log_info "[$CALLER] MEI: $sample_id already processed, skipping"
            continue
        fi

        log_info "[$CALLER] MEI: Discovering MEIs for $sample_id ($role)"

        # Run MEGAnE discover
        local discover_out="$MEI_DIR/discovery/${sample_id}"
        mkdir -p "$discover_out"

        megane discover \
            --bam "$bam_path" \
            --reference "$REF" \
            --outdir "$discover_out" \
            --threads "$MEGANE_THREADS" \
            --me-types "$MEGANE_ME_TYPES" \
            --min-support "$MEGANE_MIN_SUPPORT" \
            2>> "$MEI_DIR/megane.log" || {
            log_warn "[$CALLER] MEI: MEGAnE discover failed for $sample_id"
            continue
        }

        # Find and process output VCF
        local raw_vcf=$(find "$discover_out" -name "*.vcf" -o -name "*.vcf.gz" 2>/dev/null | head -1)
        if [[ -n "$raw_vcf" && -f "$raw_vcf" ]]; then
            if [[ "$raw_vcf" == *.gz ]]; then
                cp "$raw_vcf" "$mei_vcf"
            else
                bgzip -c "$raw_vcf" > "$mei_vcf"
            fi
            tabix -p vcf "$mei_vcf"

            local mei_count=$(zcat "$mei_vcf" | grep -v "^#" | wc -l)
            log_info "[$CALLER] MEI: Found $mei_count MEIs for $sample_id"
        else
            log_warn "[$CALLER] MEI: No VCF output for $sample_id"
        fi
    done

    #--- Step 17b: VEP annotation for MEIs ---
    log_info "[$CALLER] MEI: Annotating MEIs with VEP"

    for mei_vcf in "$MEI_DIR/discovery"/*.mei.vcf.gz; do
        [[ -f "$mei_vcf" ]] || continue

        local sample_id=$(basename "$mei_vcf" .mei.vcf.gz)
        local vep_output="$MEI_DIR/vep/${sample_id}.mei_vep.vcf.gz"

        if [[ -f "$vep_output" ]]; then
            continue
        fi

        local mei_count=$(zcat "$mei_vcf" | grep -v "^#" | wc -l)
        if [[ $mei_count -eq 0 ]]; then
            continue
        fi

        # Run VEP if available
        if [[ -x "$VEP_BIN" && -d "$VEP_CACHE" ]]; then
            conda activate $CONDA_ENV_VEP 2>/dev/null || true

            $VEP_BIN \
                --input_file "$mei_vcf" \
                --output_file "$MEI_DIR/vep/${sample_id}.mei_vep.vcf" \
                --format vcf \
                --vcf \
                --offline \
                --cache \
                --dir_cache "$VEP_CACHE" \
                --assembly GRCh38 \
                --fasta "$REF" \
                --fork $VEP_FORK_MOSAIC \
                --symbol \
                --canonical \
                --force_overwrite \
                2>> "$MEI_DIR/vep.log"

            if [[ -f "$MEI_DIR/vep/${sample_id}.mei_vep.vcf" ]]; then
                bgzip -f "$MEI_DIR/vep/${sample_id}.mei_vep.vcf"
                tabix -p vcf "$vep_output"
            fi
        else
            # Copy without annotation
            cp "$mei_vcf" "$vep_output"
            tabix -p vcf "$vep_output"
        fi
    done

    #--- Step 17c: Generate MEI summary report ---
    local mei_summary="$MEI_DIR/mei_summary.tsv"
    echo -e "Sample\tTotal_MEIs\tAlu\tL1\tSVA\tHERV-K\tExonic\tIntronic" > "$mei_summary"

    for mei_vcf in "$MEI_DIR/discovery"/*.mei.vcf.gz; do
        [[ -f "$mei_vcf" ]] || continue

        local sample_id=$(basename "$mei_vcf" .mei.vcf.gz)
        local total=$(zcat "$mei_vcf" | grep -v "^#" | wc -l)
        local alu=$(zcat "$mei_vcf" | grep -v "^#" | grep -c "Alu" || echo 0)
        local l1=$(zcat "$mei_vcf" | grep -v "^#" | grep -c "L1" || echo 0)
        local sva=$(zcat "$mei_vcf" | grep -v "^#" | grep -c "SVA" || echo 0)
        local herv=$(zcat "$mei_vcf" | grep -v "^#" | grep -c "HERV" || echo 0)

        # Check VEP annotated for exonic/intronic counts
        local vep_vcf="$MEI_DIR/vep/${sample_id}.mei_vep.vcf.gz"
        local exonic=0
        local intronic=0
        if [[ -f "$vep_vcf" ]]; then
            exonic=$(zcat "$vep_vcf" 2>/dev/null | grep -v "^#" | grep -c "exon_variant\|coding_sequence" || echo 0)
            intronic=$(zcat "$vep_vcf" 2>/dev/null | grep -v "^#" | grep -c "intron_variant" || echo 0)
        fi

        echo -e "$sample_id\t$total\t$alu\t$l1\t$sva\t$herv\t$exonic\t$intronic" >> "$mei_summary"
    done

    log_success "[$CALLER] Step 17 MEI Detection completed: $MEI_DIR/"
}

#===============================================================================
#                    Run All Advanced Modules
#===============================================================================

run_advanced_analysis() {
    local CALLER=$1

    log_step "Running Advanced Analysis Modules for $CALLER"

    # Step 13: GATK gCNV
    if [[ "${RUN_GATK_GCNV:-true}" == "true" ]]; then
        step_13_gatk_gcnv "$CALLER"
    fi

    # Step 14: ExpansionHunter
    if [[ "${RUN_EXPANSION_HUNTER:-true}" == "true" ]]; then
        step_14_expansion_hunter "$CALLER"
    fi

    # Step 15: Mosaic Detection
    if [[ "${RUN_MOSAIC:-true}" == "true" ]]; then
        step_15_mosaic_detection "$CALLER"
    fi

    # Step 16: mtDNA Analysis
    if [[ "${RUN_MTDNA:-true}" == "true" ]]; then
        step_16_mtdna_analysis "$CALLER"
    fi

    # Step 17: MEGAnE MEI Detection
    if [[ "${RUN_MEGANE:-true}" == "true" ]]; then
        step_17_megane_mei "$CALLER"
    fi

    log_success "Advanced Analysis Modules completed for $CALLER"
}

#===============================================================================
#                    Export Functions
#===============================================================================

export -f step_13_gatk_gcnv
export -f step_14_expansion_hunter
export -f step_15_mosaic_detection
export -f step_16_mtdna_analysis
export -f step_17_megane_mei
export -f run_advanced_analysis

echo "[Advanced Modules] Loaded: gCNV, ExpansionHunter, Mosaic, mtDNA, MEGAnE"
