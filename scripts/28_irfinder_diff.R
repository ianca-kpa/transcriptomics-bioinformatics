
#!/usr/bin/env Rscript

# ============================================================
# IRFinder - Differential Intron Retention Analysis
# Method: DESeq2 generalized linear model
#
# Inputs:
#   - filePaths.txt
#   - experiment.txt
#   - DESeq2Constructor.R
#
# Outputs:
#   - All differential IR results
#   - Nominally significant events (p < 0.05)
#   - FDR-significant events (padj < 0.05)
#   - Significant events with |log2FC| >= 1
#   - FDR-significant events with |deltaIR| >= 0.10
# ============================================================

library(DESeq2)

# 1. Read command-line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 5) {
  stop(
    "Usage: Rscript 28_irfinder_diff.R ",
    "filePaths.txt experiment.txt ",
    "DESeq2Constructor.R reference test"
  )
}

paths_file <- args[1]
metadata_file <- args[2]
constructor_file <- args[3]
reference <- args[4]
test <- args[5]

# 2. Define thresholds
P_CUTOFF <- 0.05
FDR_CUTOFF <- 0.05
LOG2FC_CUTOFF <- 1
DELTAIR_CUTOFF <- 0.10

# 3. Check required files
required_files <- c(
  paths_file,
  metadata_file,
  constructor_file
)

if (!all(file.exists(required_files))) {
  stop(
    "Missing input files: ",
    paste(
      required_files[!file.exists(required_files)],
      collapse = ", "
    )
  )
}

# 4. Load IRFinder constructor
source(constructor_file)

# 5. Read input files
paths <- trimws(readLines(paths_file, warn = FALSE))
paths <- paths[nzchar(paths)]

experiment <- read.delim(
  metadata_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# 6. Validate sample information
required_columns <- c("SampleNames", "Condition")

if (!all(required_columns %in% names(experiment))) {
  stop("experiment.txt must contain SampleNames and Condition.")
}

if (length(paths) != nrow(experiment)) {
  stop("The number of paths does not match the metadata.")
}

if (anyNA(experiment[, required_columns])) {
  stop("Sample names and conditions cannot contain missing values.")
}

if (anyDuplicated(experiment$SampleNames)) {
  stop("Duplicate sample names detected.")
}

if (!all(file.exists(paths))) {
  stop(
    "Missing IRFinder results: ",
    paste(paths[!file.exists(paths)], collapse = ", ")
  )
}

# Match file paths to metadata sample names
samples_from_paths <- basename(dirname(paths))

if (!identical(samples_from_paths, experiment$SampleNames)) {
  stop(
    "Sample order mismatch between filePaths.txt ",
    "and experiment.txt."
  )
}

if (reference == test) {
  stop("Reference and test conditions must be different.")
}

if (!all(experiment$Condition %in% c(reference, test))) {
  stop("Unexpected experimental conditions detected.")
}

if (!all(c(reference, test) %in% experiment$Condition)) {
  stop("Both reference and test conditions must be present.")
}

# 7. Set reference condition
experiment$Condition <- factor(
  experiment$Condition,
  levels = c(reference, test)
)

rownames(experiment) <- NULL

cat("Reference condition:", reference, "\n")
cat("Test condition:", test, "\n")
cat("Number of samples:", nrow(experiment), "\n")

# 8. Create DESeq2 dataset
metaList <- DESeqDataSetFromIRFinder(
  filePaths = paths,
  designMatrix = experiment,
  designFormula = ~ 1
)

dds <- metaList$DESeq2Object

# 9. Fit the differential IR model
design(dds) <- ~ Condition + Condition:IRFinder

dds <- DESeq(dds)

# 10. Identify model coefficients
coefficients <- resultsNames(dds)

cat("\nModel coefficients:\n")
print(coefficients)

coef_ref <- paste0(
  "Condition", make.names(reference), ".IRFinderIR"
)

coef_test <- paste0(
  "Condition", make.names(test), ".IRFinderIR"
)

if (!all(c(coef_ref, coef_test) %in% coefficients)) {
  stop(
    "Expected coefficients were not found. ",
    "Check resultsNames(dds)."
  )
}

# 11. Estimate IR ratios for each condition
res_ref <- results(dds, name = coef_ref)
res_test <- results(dds, name = coef_test)

# Convert log2(IR/Splice) to IRratio
to_ir_ratio <- function(log2fc) {
  plogis(log(2) * log2fc)
}

IRratio_reference <- to_ir_ratio(res_ref$log2FoldChange)
IRratio_test <- to_ir_ratio(res_test$log2FoldChange)

# 12. Compare test versus reference
res_diff <- results(
  dds,
  contrast = list(coef_test, coef_ref)
)

# 13. Combine results
df <- as.data.frame(res_diff)

df$IRratio_reference <- IRratio_reference
df$IRratio_test <- IRratio_test

df$deltaIR <- (
  df$IRratio_test - df$IRratio_reference
)

# Preserve intron identifiers as a column
df <- data.frame(
  IntronID = rownames(df),
  df,
  row.names = NULL,
  check.names = FALSE
)

# 14. Apply statistical filters

# Nominally significant events
sig_p <- df[
  !is.na(df$pvalue) &
    df$pvalue < P_CUTOFF,
  ,
  drop = FALSE
]

# FDR-significant events
sig_fdr <- df[
  !is.na(df$padj) &
    df$padj < FDR_CUTOFF,
  ,
  drop = FALSE
]

# Nominal significance and effect size
sig_p_fc <- df[
  !is.na(df$pvalue) &
    df$pvalue < P_CUTOFF &
    !is.na(df$log2FoldChange) &
    abs(df$log2FoldChange) >= LOG2FC_CUTOFF,
  ,
  drop = FALSE
]

# FDR significance and absolute IR change
sig_fdr_delta <- df[
  !is.na(df$padj) &
    df$padj < FDR_CUTOFF &
    !is.na(df$deltaIR) &
    abs(df$deltaIR) >= DELTAIR_CUTOFF,
  ,
  drop = FALSE
]

# 15. Create output directory
outdir <- file.path(
  dirname(normalizePath(paths_file)),
  "Diff"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 16. Export results
write.csv(
  df,
  file.path(outdir, "IR_diff_all.csv"),
  row.names = FALSE
)

write.csv(
  sig_p,
  file.path(outdir, "IR_diff_p05.csv"),
  row.names = FALSE
)

write.csv(
  sig_fdr,
  file.path(outdir, "IR_diff_FDR05.csv"),
  row.names = FALSE
)

write.csv(
  sig_p_fc,
  file.path(outdir, "IR_diff_p05_log2FC1.csv"),
  row.names = FALSE
)

write.csv(
  sig_fdr_delta,
  file.path(outdir, "IR_diff_FDR05_deltaIR10.csv"),
  row.names = FALSE
)

# 17. Print summary
cat("\n====================================\n")
cat("Differential IR analysis completed\n")
cat("====================================\n")

cat("Total introns:", nrow(df), "\n")
cat("p < 0.05:", nrow(sig_p), "\n")
cat("FDR < 0.05:", nrow(sig_fdr), "\n")

cat(
  "p < 0.05 and |log2FC| >= 1:",
  nrow(sig_p_fc), "\n"
)

cat(
  "FDR < 0.05 and |deltaIR| >= 0.10:",
  nrow(sig_fdr_delta), "\n"
)

cat("\nResults saved to:", outdir, "\n")
