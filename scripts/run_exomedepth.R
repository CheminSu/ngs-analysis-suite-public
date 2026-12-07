#!/usr/bin/env Rscript
# run_exomedepth.R — ExomeDepth 単検体CNVコール (kit一致参照パネル使用)
#
# Nextflow modules/local/exomedepth.nf のロジックをスタンドアロン化したもの。
# 参照パネル (chromosome,start,end,S001..SNNN のcounts TSV) から検体ごとに
# 最適参照サブセットを select.reference.set で選び、beta-binomial でCNVコール。
#
# 使い方:
#   Rscript run_exomedepth.R <BAM> <TARGET_BED> <REF_FASTA> <REF_COUNTS_TSV> <OUT_PREFIX>
# 出力: <OUT_PREFIX>_exomedepth_calls.tsv (chromosome/start/end/type/nexons/BF/reads.ratio)

suppressMessages(library(ExomeDepth))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: run_exomedepth.R <BAM> <TARGET_BED> <REF_FASTA> <REF_COUNTS_TSV> <OUT_PREFIX>")
}
bam <- args[1]; target_bed <- args[2]; fasta <- args[3]
ref_counts_file <- args[4]; prefix <- args[5]

empty_out <- function(msg) {
  cat(msg, "\n")
  write.table(data.frame(chromosome=character(), start=integer(), end=integer(),
                         type=character(), nexons=integer(), reads.expected=numeric(),
                         reads.observed=numeric(), reads.ratio=numeric(), BF=numeric()),
              file = paste0(prefix, "_exomedepth_calls.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  quit(save = "no")
}

targets <- read.table(target_bed, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(targets)[1:3] <- c("chromosome", "start", "end")

cat("Counting reads in", nrow(targets), "targets...\n")
counts <- getBamCounts(bed.frame = targets[, 1:3], bam.files = bam,
                       include.chr = FALSE, referenceFasta = fasta)
counts_df <- as.data.frame(counts)
sample_col <- ncol(counts_df)
chrom_col <- if ("space" %in% colnames(counts_df)) "space" else
             if ("seqnames" %in% colnames(counts_df)) "seqnames" else
             if ("chromosome" %in% colnames(counts_df)) "chromosome" else colnames(counts_df)[1]
std_chroms <- paste0("chr", c(1:22, "X", "Y"))
if (!any(unique(counts_df[[chrom_col]]) %in% std_chroms)) std_chroms <- c(as.character(1:22), "X", "Y")
counts_df <- counts_df[counts_df[[chrom_col]] %in% std_chroms, ]
if (nrow(counts_df) < 100) empty_out("Too few bins with data")

if (!file.exists(ref_counts_file)) empty_out("No reference panel — ExomeDepth requires PoN")
ref_data <- read.table(ref_counts_file, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)
cat("Reference panel:", ncol(ref_data) - 3, "samples,", nrow(ref_data), "bins\n")

# 参照パネルと検体countsを座標でマージ (パネルの区間定義を正とする)
key_case <- paste(counts_df[[chrom_col]], counts_df$start, counts_df$end)
key_ref  <- paste(ref_data[[1]], ref_data[[2]], ref_data[[3]])
common <- intersect(key_case, key_ref)
cat("Common bins:", length(common), "\n")
if (length(common) < 100) empty_out("参照パネルとbin座標が一致しない (bait不一致?)")
counts_df <- counts_df[match(common, key_case), ]
ref_data  <- ref_data[match(common, key_ref), ]

test_counts <- counts_df[, sample_col]
ref_mat <- as.matrix(ref_data[, 4:ncol(ref_data)])

# パネル互換性ガード: 検体depth=0 なのにパネル中央値が高いbinを除外。
# 原因はMAPQ挙動の系統差 (検体=alt/HLA入り参照+parabricksで多重マップ域がMAPQ0、
# パネル構築時は高MAPQ) — 検証: 当該域に生リード92-342本あり全てMAPQ<20。
# 残すと全コーラーが偽DELを量産する 
ref_med <- apply(ref_mat, 1, median)
dropout <- (test_counts == 0) & (ref_med > 20)
if (any(dropout)) {
  cat("bait差ドロップアウト除外:", sum(dropout), "bins (case=0, panel median>20)\n")
  counts_df <- counts_df[!dropout, ]
  test_counts <- test_counts[!dropout]
  ref_mat <- ref_mat[!dropout, , drop = FALSE]
}

# bin.length は正値必須 (1塩基区間で end-start=0 になり select.reference.set が
# 「bin.length contains N zeros」で停止する — 実データで5.9万件)
bin_len <- pmax(1L, counts_df$end - counts_df$start + 1L)
sel <- select.reference.set(test.counts = test_counts, reference.counts = ref_mat,
                            bin.length = bin_len, n.bins.reduced = 10000)
cat("Selected references:", paste(sel$reference.choice, collapse = ","), "\n")
ref_sum <- rowSums(ref_mat[, sel$reference.choice, drop = FALSE])

ed <- new("ExomeDepth", test = test_counts, reference = ref_sum, formula = "cbind(test, reference) ~ 1")
ed <- CallCNVs(x = ed, transition.probability = 1e-4,
               chromosome = counts_df[[chrom_col]],
               start = counts_df$start, end = counts_df$end,
               name = paste0(counts_df[[chrom_col]], ":", counts_df$start, "-", counts_df$end))

calls <- ed@CNV.calls
if (is.null(calls) || nrow(calls) == 0) empty_out("No CNVs called")
calls <- calls[order(-calls$BF), ]
calls$type <- ifelse(calls$type == "deletion", "DEL", "DUP")
out <- data.frame(chromosome = calls$chromosome, start = calls$start, end = calls$end,
                  type = calls$type, nexons = calls$nexons,
                  reads.expected = calls$reads.expected,
                  reads.observed = calls$reads.observed,
                  reads.ratio = calls$reads.ratio, BF = calls$BF)
write.table(out, file = paste0(prefix, "_exomedepth_calls.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Wrote", nrow(out), "CNV calls →", paste0(prefix, "_exomedepth_calls.tsv"), "\n")
