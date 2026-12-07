process EXOMEDEPTH {
    tag "$meta.id"
    label 'process_medium'
    errorStrategy 'ignore'
    publishDir "${params.outdir}/cnv/exomedepth", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  fasta
    path  fasta_fai
    path  target_bed
    path  ref_counts  // ExomeDepth reference panel counts TSV (optional: NO_FILE = skip PoN)

    output:
    tuple val(meta), path("*_exomedepth.vcf.gz"),      emit: vcf
    tuple val(meta), path("*_exomedepth.vcf.gz.tbi"),   emit: vcf_tbi, optional: true
    tuple val(meta), path("*_exomedepth_calls.tsv"),     emit: calls
    path "*_exomedepth_sexref.txt",                      emit: sexref, optional: true   // 性染色体の同性参照 (2026-09-08)
    path "versions.yml",                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # ExomeDepth requires target BED; generate 10kb bins for WGS
    if [ "${target_bed.name}" = "NO_TARGET_BED" ]; then
        echo "Generating 10kb genomic bins for WGS ExomeDepth mode..." >&2
        python3 -c "
import sys
with open('${fasta_fai}') as f:
    with open('exomedepth_wgs_bins.bed', 'w') as out:
        for line in f:
            parts = line.strip().split('\\t')
            chrom = parts[0]
            length = int(parts[1])
            # Skip non-standard chromosomes
            if '_' in chrom or chrom.startswith('chrUn') or chrom == 'chrM':
                continue
            for start in range(0, length, 10000):
                end = min(start + 10000, length)
                out.write(f'{chrom}\\t{start}\\t{end}\\n')
"
        TARGET_BED="exomedepth_wgs_bins.bed"
    else
        TARGET_BED="${target_bed}"
    fi
    export TARGET_BED
    if true; then
        Rscript - <<'RSCRIPT'
library(ExomeDepth)

# Read target BED
target_bed_path <- Sys.getenv("TARGET_BED")
targets <- read.table(target_bed_path, header=FALSE, sep="\\t",
                       stringsAsFactors=FALSE)
colnames(targets)[1:3] <- c("chromosome", "start", "end")
if (ncol(targets) >= 4) colnames(targets)[4] <- "name"

# Count reads in target regions
counts <- getBamCounts(
    bed.frame = targets[, 1:3],
    bam.files = "${bam}",
    include.chr = FALSE,
    referenceFasta = "${fasta}"
)

# Convert to data frame
counts_df <- as.data.frame(counts)
sample_col <- ncol(counts_df)
cat(paste("Raw bins:", nrow(counts_df), "\\n"))
cat(paste("Columns:", paste(colnames(counts_df), collapse=", "), "\\n"))

# --- Detect chromosome column name (ExomeDepth version compatibility) ---
# Old ExomeDepth (IRanges): "space", New (GRanges): "seqnames", Current: "chromosome"
chrom_col <- if ("space" %in% colnames(counts_df)) "space" else if ("seqnames" %in% colnames(counts_df)) "seqnames" else if ("chromosome" %in% colnames(counts_df)) "chromosome" else colnames(counts_df)[1]
cat(paste("Using chromosome column:", chrom_col, "\\n"))
cat(paste("Unique chroms (first 30):", paste(head(unique(counts_df[[chrom_col]]), 30), collapse=", "), "\\n"))

# --- Filter to standard chromosomes only (chr1-22, chrX, chrY) ---
# getBamCounts parses ALL BAM contigs (HLA, decoy, etc.)
# but we only want standard chromosomes for CNV calling
# Support both "chr1" and "1" naming conventions
std_chroms_chr <- paste0("chr", c(1:22, "X", "Y"))
std_chroms_num <- c(as.character(1:22), "X", "Y")
actual_chroms <- unique(counts_df[[chrom_col]])
if (any(actual_chroms %in% std_chroms_chr)) {
    std_chroms <- std_chroms_chr
} else {
    std_chroms <- std_chroms_num
}
counts_df <- counts_df[counts_df[[chrom_col]] %in% std_chroms, ]
cat(paste("After std chrom filter:", nrow(counts_df), "\\n"))

# --- Remove bins with 0 counts (causes ExomeDepth beta-binomial issues) ---
if (nrow(counts_df) > 0) {
    counts_df <- counts_df[counts_df[, sample_col] > 0, ]
}
cat(paste("After 0-count filter:", nrow(counts_df), "\\n"))

# Check minimum data (before names column to avoid errors on empty df)
if (nrow(counts_df) < 100) {
    cat("Too few bins with data for CNV calling, writing empty output\\n")
    write.table(data.frame(chromosome=character(), start=integer(),
                           end=integer(), type=character(),
                           nexons=integer(), reads.expected=numeric(),
                           reads.observed=numeric(), reads.ratio=numeric(),
                           BF=numeric()),
                file = "${prefix}_exomedepth_calls.tsv",
                sep = "\\t", row.names = FALSE, quote = FALSE)
    cat("ExomeDepth completed successfully\\n")
    q(save = "no")
}

# Extract filtered counts
test_counts <- counts_df[, sample_col]

# --- Load reference panel if available ---
ref_counts_file <- "${ref_counts}"
has_pon <- file.exists(ref_counts_file) && ref_counts_file != "NO_FILE" && file.size(ref_counts_file) > 100

if (!has_pon) {
    cat("WARNING: No reference panel (PoN) available. ExomeDepth requires reference samples.\\n")
    cat("Skipping ExomeDepth CNV calling. Set exomedepth_ref_counts in config.\\n")
    write.table(data.frame(chromosome=character(), start=integer(),
                           end=integer(), type=character(),
                           nexons=integer(), reads.expected=numeric(),
                           reads.observed=numeric(), reads.ratio=numeric(),
                           BF=numeric()),
                file = "${prefix}_exomedepth_calls.tsv",
                sep = "\\t", row.names = FALSE, quote = FALSE)
    cat("ExomeDepth completed (skipped - no PoN)\\n")
    q(save = "no")
}

# Read reference panel counts (TSV: chromosome, start, end, S001, S002, ...)
cat(paste("Loading reference panel:", ref_counts_file, "\\n"))
ref_data <- read.table(ref_counts_file, header=TRUE, sep="\\t", stringsAsFactors=FALSE, check.names=FALSE)
cat(paste("Reference panel:", ncol(ref_data)-3, "samples,", nrow(ref_data), "bins\\n"))

# ── Leave-family-out: 解析検体および同一家系検体をPoNから除外 ──────────────
# 名前を正規化(記号除去+大文字化)し、先頭の英字+数字ブロックを家系ルートとみなす。
# 例: case FAM01 → PoN列 FAM01Fa/FAM01Mo を除外。case FAM06C → FAM06C/Fa/Mo を除外。
norm_root <- function(x) {
    x2 <- gsub("[._-]", "", x)
    m <- regmatches(x2, regexpr("^[A-Za-z]+[0-9]+", x2))
    if (length(m) == 0 || nchar(m[1]) == 0) return(toupper(x2))
    toupper(m[1])
}
case_root <- norm_root("${prefix}")
pon_sample_cols <- colnames(ref_data)[-(1:3)]
# 2026-09-07: 数字だけの検体名 (099) は PoN 列名の末尾数字ブロックとも比較 (PoN に検体本人が別名で入っていた例がある)
num_tail <- function(x) { x2 <- gsub("[._-]", "", x); m <- regmatches(x2, regexpr("[0-9]+\$", x2)); if (length(m) == 0) "" else m[1] }
is_digits <- function(x) grepl("^[0-9]+\$", gsub("[._-]", "", x))
same_individual <- function(p) {
    cs <- "${prefix}"
    norm_root(p) == case_root ||
        (is_digits(cs) && num_tail(p) == gsub("[._-]", "", cs)) ||
        (is_digits(p) && num_tail(cs) == gsub("[._-]", "", p))
}
excl_cols <- pon_sample_cols[vapply(pon_sample_cols, same_individual, logical(1))]
if (length(excl_cols) > 0) {
    cat(paste("PoN EXCLUSION (case/family match, root=", case_root, "):",
              paste(excl_cols, collapse=", "), "\\n"))
    ref_data <- ref_data[, !(colnames(ref_data) %in% excl_cols), drop=FALSE]
}
if (ncol(ref_data) - 3 < 2) {
    cat("WARNING: PoN除外後の参照検体が2未満 — ExomeDepth結果は信頼できません\\n")
}
cat(paste("Reference panel after exclusion:", ncol(ref_data)-3, "samples\\n"))

# Match bins: use chromosome + start position as key
# Detect ref panel chromosome column name (could be 'chr', 'chromosome', etc.)
ref_chrom_col <- if ("chromosome" %in% colnames(ref_data)) "chromosome" else if ("chr" %in% colnames(ref_data)) "chr" else colnames(ref_data)[1]
cat(paste("Ref chrom column:", ref_chrom_col, "\\n"))
cat(paste("Ref chroms (first 5):", paste(head(unique(ref_data[[ref_chrom_col]]), 5), collapse=", "), "\\n"))
cat(paste("Sample chroms (first 5):", paste(head(unique(counts_df[[chrom_col]]), 5), collapse=", "), "\\n"))

# Normalize chromosome names: ensure both use same convention
sample_has_chr <- any(grepl("^chr", counts_df[[chrom_col]]))
ref_has_chr <- any(grepl("^chr", ref_data[[ref_chrom_col]]))
if (sample_has_chr && !ref_has_chr) {
    ref_data[[ref_chrom_col]] <- paste0("chr", ref_data[[ref_chrom_col]])
} else if (!sample_has_chr && ref_has_chr) {
    ref_data[[ref_chrom_col]] <- sub("^chr", "", ref_data[[ref_chrom_col]])
}

# GRanges uses 1-based starts, BED uses 0-based
# Try exact match first, then offset ±1 for coordinate system mismatch
test_key <- paste0(counts_df[[chrom_col]], ":", counts_df\$start)
ref_key <- paste0(ref_data[[ref_chrom_col]], ":", ref_data\$start)
common_idx_test <- which(test_key %in% ref_key)
if (length(common_idx_test) < 100) {
    cat("Trying 0-based/1-based offset adjustment...\\n")
    # GRanges 1-based → BED 0-based: sample start - 1 = ref start
    test_key_adj <- paste0(counts_df[[chrom_col]], ":", counts_df\$start - 1)
    common_idx_test <- which(test_key_adj %in% ref_key)
    if (length(common_idx_test) >= 100) {
        test_key <- test_key_adj
        cat("Offset -1 worked (GRanges 1-based → BED 0-based)\\n")
    } else {
        # Try +1: ref is 1-based, sample is 0-based
        test_key_adj2 <- paste0(counts_df[[chrom_col]], ":", counts_df\$start + 1)
        common_idx_test2 <- which(test_key_adj2 %in% ref_key)
        if (length(common_idx_test2) >= 100) {
            test_key <- test_key_adj2
            common_idx_test <- common_idx_test2
            cat("Offset +1 worked\\n")
        }
    }
}
common_idx_ref <- match(test_key[common_idx_test], ref_key)
cat(paste("Common bins:", length(common_idx_test), "\\n"))

if (length(common_idx_test) < 100) {
    cat("Too few common bins between sample and reference. Skipping.\\n")
    write.table(data.frame(chromosome=character(), start=integer(),
                           end=integer(), type=character(),
                           nexons=integer(), reads.expected=numeric(),
                           reads.observed=numeric(), reads.ratio=numeric(),
                           BF=numeric()),
                file = "${prefix}_exomedepth_calls.tsv",
                sep = "\\t", row.names = FALSE, quote = FALSE)
    q(save = "no")
}

# Extract matched counts
test_matched <- test_counts[common_idx_test]
ref_matrix <- as.matrix(ref_data[common_idx_ref, 4:ncol(ref_data)])
counts_matched <- counts_df[common_idx_test, ]

# Filter out zero-length bins (causes NAs in correlation)
bin_lengths <- counts_matched\$end - counts_matched\$start
valid_bins <- which(bin_lengths > 0 & test_matched > 0)
cat(paste("Filtering:", length(common_idx_test), "->", length(valid_bins), "bins (removed", length(common_idx_test)-length(valid_bins), "zero-length/zero-count)\\n"))
test_matched <- test_matched[valid_bins]
ref_matrix <- ref_matrix[valid_bins, , drop=FALSE]
counts_matched <- counts_matched[valid_bins, ]
bin_lengths <- bin_lengths[valid_bins]

# Select best reference set using ExomeDepth
cat("Selecting optimal reference set...\\n")
ref_selection <- select.reference.set(
    test.counts = test_matched,
    reference.counts = ref_matrix,
    bin.length = bin_lengths
)
cat(paste("Selected", length(ref_selection\$reference.choice), "reference samples\\n"))

# Build aggregate reference counts
reference_counts <- apply(ref_matrix[, ref_selection\$reference.choice, drop=FALSE], 1, sum)

# ── 2026-09-08: 性染色体は同性参照だけで呼ぶ ─────────────────────────────────
# select.reference.set は常染色体の相関で参照を選ぶため、女性検体に男性中心の参照が付くと chrX 全体が DUP (★P) になる
# (BML v3: 女性 4 検体で chrX に 4〜8 本の偽 DUP)。chrX/chrY のビンは同性参照の合計で別に呼び、同性が 2 本未満なら呼ばない。
chrom_vec <- as.character(counts_matched[[chrom_col]])
is_sex_bin <- chrom_vec %in% c("chrX", "X", "chrY", "Y")
is_x_bin   <- chrom_vec %in% c("chrX", "X")
is_auto    <- !is_sex_bin
x_ratio <- function(v) { a <- median(v[is_auto & bin_lengths > 0] / bin_lengths[is_auto & bin_lengths > 0]); x <- median(v[is_x_bin & bin_lengths > 0] / bin_lengths[is_x_bin & bin_lengths > 0]); if (is.na(a) || a == 0) NA else x / a }
# chrX/常染色体の深度比はキットで絶対値が変わる (Nanbyome では女性でも 0.75 未満になり得る) → 検体+参照全体を 2 群に分けて相対判定 (最大ギャップで分割; 群が 1 つなら 0.75 で判定)
ratios <- c(test = x_ratio(test_matched), vapply(colnames(ref_matrix), function(n) x_ratio(ref_matrix[, n]), numeric(1)))
classify_sex <- function(r) { ok <- !is.na(r); s <- sort(r[ok]); if (length(s) >= 3 && max(s) / min(s) >= 1.3) { g <- which.max(diff(s)); cut <- (s[g] + s[g + 1]) / 2 } else cut <- 0.75; out <- ifelse(r >= cut, "female", "male"); out[!ok] <- "unknown"; names(out) <- names(r); out }
sexes <- classify_sex(ratios)
cat(paste0("chrX/autosome ratio: ", paste(paste0(names(ratios), "=", round(ratios, 3), "(", sexes, ")"), collapse=" "), "\n"))
given_sex <- "${meta.sex ?: 'unknown'}"
inferred_sex <- unname(sexes["test"])
# 2026-09-08: 深度から推定できるときは推定を使う (サンプルシートの性別が誤っていることがある)
sample_sex <- if (inferred_sex %in% c("male", "female")) inferred_sex else given_sex
if (given_sex %in% c("male", "female") && inferred_sex %in% c("male", "female") && given_sex != inferred_sex) cat(paste0("WARNING: sex mismatch — given=", given_sex, " inferred=", inferred_sex, " → inferred を使用 (SEX_CHECK も参照)\n"))
ref_sex <- sexes[colnames(ref_matrix)]
same_sex <- names(ref_sex)[ref_sex == sample_sex]
cat(paste0("Sex-matched reference for chrX/chrY: sample=", sample_sex, " (", ifelse(sample_sex == inferred_sex, "inferred", "given"), "; given=", given_sex, "); same-sex references=", length(same_sex), " [", paste(same_sex, collapse=","), "]\n"))
sexchrom_ok <- length(same_sex) >= 2
if (sexchrom_ok) {
    reference_counts_sex <- apply(ref_matrix[, same_sex, drop=FALSE], 1, sum)
} else {
    cat("WARNING: same-sex references < 2 -> chrX/chrY CNVs are not called (sex_reference_insufficient)\n")
}
writeLines(c(paste0("sample_sex\t", sample_sex), paste0("given_sex\t", given_sex), paste0("inferred_sex\t", inferred_sex), paste0("same_sex_references\t", length(same_sex)), paste0("sexchrom_called\t", sexchrom_ok)), "${prefix}_exomedepth_sexref.txt")

# Update counts_df and test_counts for CNV calling
counts_df <- counts_matched
test_counts <- test_matched

# Ensure names column
if (is.null(counts_df\$names) || all(is.na(counts_df\$names))) {
    counts_df\$names <- paste0(counts_df[[chrom_col]], ":", counts_df\$start, "-", counts_df\$end)
}

# Create ExomeDepth object and call CNVs (with error handling)
tryCatch({
    call_subset <- function(keep, refc) {
        if (sum(keep) < 10) return(NULL)
        EDs <- new("ExomeDepth", test = test_counts[keep], reference = refc[keep], formula = "cbind(test, reference) ~ 1")
        EDs <- CallCNVs(x = EDs, transition.probability = 10^-4,
                        chromosome = counts_df[[chrom_col]][keep], start = counts_df\$start[keep],
                        end = counts_df\$end[keep], name = counts_df\$names[keep])
        EDs@CNV.calls
    }
    calls_auto <- call_subset(is_auto, reference_counts)                      # 常染色体: 相関で選んだ参照
    calls_sex  <- if (sexchrom_ok) call_subset(is_sex_bin, reference_counts_sex) else NULL   # 性染色体: 同性参照
    all_calls <- do.call(rbind, Filter(function(d) !is.null(d) && nrow(d) > 0, list(calls_auto, calls_sex)))
    ED <- new("ExomeDepth", test = test_counts, reference = reference_counts, formula = "cbind(test, reference) ~ 1")
    ED@CNV.calls <- if (is.null(all_calls)) data.frame() else all_calls
    cat(paste("ExomeDepth calls: autosomes", ifelse(is.null(calls_auto), 0, nrow(calls_auto)), "/ sex chromosomes", ifelse(is.null(calls_sex), 0, nrow(calls_sex)), "\n"))

    if (nrow(ED@CNV.calls) > 0) {
        # Apply min exons filter
        min_exons_filter <- ${params.exomedepth_min_exons ?: 1}
        cnv_calls <- ED@CNV.calls
        if (min_exons_filter > 1) {
            cnv_calls <- cnv_calls[cnv_calls\$nexons >= min_exons_filter, ]
            cat(paste("ExomeDepth min_exons filter:", nrow(ED@CNV.calls), "->", nrow(cnv_calls), "(min_exons>=", min_exons_filter, ")\\n"))
        }
        write.table(cnv_calls,
                    file = "${prefix}_exomedepth_calls.tsv",
                    sep = "\\t", row.names = FALSE, quote = FALSE)
        cat(paste("ExomeDepth found", nrow(cnv_calls), "CNV calls\\n"))
    } else {
        write.table(data.frame(chromosome=character(), start=integer(),
                               end=integer(), type=character(),
                               nexons=integer(), reads.expected=numeric(),
                               reads.observed=numeric(), reads.ratio=numeric(),
                               BF=numeric()),
                    file = "${prefix}_exomedepth_calls.tsv",
                    sep = "\\t", row.names = FALSE, quote = FALSE)
        cat("ExomeDepth: no CNVs detected\\n")
    }
}, error = function(e) {
    cat(paste("ExomeDepth CNV calling failed (non-fatal):", conditionMessage(e), "\\n"))
    write.table(data.frame(chromosome=character(), start=integer(),
                           end=integer(), type=character(),
                           nexons=integer(), reads.expected=numeric(),
                           reads.observed=numeric(), reads.ratio=numeric(),
                           BF=numeric()),
                file = "${prefix}_exomedepth_calls.tsv",
                sep = "\\t", row.names = FALSE, quote = FALSE)
})

cat("ExomeDepth completed successfully\\n")
RSCRIPT

        # Convert TSV calls to VCF format
        python3 - <<'PYEOF'
import gzip, sys

calls_file = "${prefix}_exomedepth_calls.tsv"
vcf_file = "${prefix}_exomedepth.vcf.gz"

header = [
    '##fileformat=VCFv4.2',
    '##source=ExomeDepth',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End coordinate">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">',
    '##INFO=<ID=NEXONS,Number=1,Type=Integer,Description="Number of exons">',
    '##INFO=<ID=BF,Number=1,Type=Float,Description="Bayes Factor">',
    '##INFO=<ID=RATIO,Number=1,Type=Float,Description="Reads ratio">',
    '##ALT=<ID=DEL,Description="Deletion">',
    '##ALT=<ID=DUP,Description="Duplication">',
    '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO'
]

with gzip.open(vcf_file, 'wt') as out:
    out.write('\\n'.join(header) + '\\n')
    try:
        with open(calls_file) as f:
            hdr = f.readline().strip().split('\\t')
            if len(hdr) < 3:
                sys.exit(0)
            idx = {h: i for i, h in enumerate(hdr)}
            vid = 0
            for line in f:
                cols = line.strip().split('\\t')
                if len(cols) < 3:
                    continue
                vid += 1
                chrom = cols[idx.get('chromosome', 0)]
                start = cols[idx.get('start', 1)]
                end = cols[idx.get('end', 2)]
                svtype = cols[idx.get('type', 3)] if 'type' in idx else 'CNV'
                svtype = 'DEL' if 'del' in svtype.lower() else 'DUP'
                nexons = cols[idx.get('nexons', -1)] if 'nexons' in idx else '.'
                bf = cols[idx.get('BF', -1)] if 'BF' in idx else '.'
                ratio = cols[idx.get('reads.ratio', -1)] if 'reads.ratio' in idx else '.'
                svlen = int(end) - int(start)
                info = f"SVTYPE={svtype};END={end};SVLEN={svlen}"
                if nexons != '.':
                    info += f";NEXONS={nexons}"
                if bf != '.':
                    info += f";BF={bf}"
                if ratio != '.':
                    info += f";RATIO={ratio}"
                out.write(f"{chrom}\\t{start}\\tExomeDepth_{vid}\\tN\\t<{svtype}>\\t.\\tPASS\\t{info}\\n")
    except Exception as e:
        print(f"Warning: {e}", file=sys.stderr)

print("VCF conversion completed")
PYEOF

        tabix -p vcf ${prefix}_exomedepth.vcf.gz || true
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        exomedepth: \$(R --no-save -e 'cat(as.character(packageVersion("ExomeDepth")))' 2>/dev/null || echo 'unknown')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "chr\\tstart\\tend\\ttype\\tratio\\tBF" > ${prefix}_exomedepth_calls.tsv
    echo '##fileformat=VCFv4.2' | bgzip > ${prefix}_exomedepth.vcf.gz
    tabix -p vcf ${prefix}_exomedepth.vcf.gz || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        exomedepth: stub
    END_VERSIONS
    """
}
