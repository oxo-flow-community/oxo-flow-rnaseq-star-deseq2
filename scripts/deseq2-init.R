#!/usr/bin/env Rscript
# Build the DESeq2 dataset, run DESeq and write normalized counts.
#
# Port of deseq2-init.R from snakemake-workflows/rna-seq-star-deseq2 (v3.1.1)
# with identical logic; the snakemake object is replaced by CLI arguments.
# Fail-closed validation is added: the configured samples file and counts
# file must exist and be well formed, the sample sheet must cover exactly
# the count-matrix columns and every configured variable/base level/batch
# effect, and a custom design model must be a parseable `~ ...` formula whose
# variables exist in the sample sheet. Outputs are cleared before the run and
# written atomically only after DESeq succeeds.
#
# Usage: deseq2-init.R <counts.tsv> <samples.tsv> <all.rds> <normcounts.tsv>
#                       <model> <vofs> <base_levels> <batch_effects>
#                       <threads> <log>
#   vofs:         comma-joined variables_of_interest (e.g. treatment_1,treatment_2)
#   base_levels:  comma-joined base level per variable_of_interest (same order)
#   batch_effects: comma-joined batch effects (empty string if none)
#   CSV lists reject leading, trailing, or internal empty entries (trailing
#   commas are preserved as empty fields, matching scripts/deseq2.R).
#   model:        design formula, e.g. "~condition"; empty builds the default
#                 (additive batch effects + all vof interactions)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 10) {
  stop(
    "Usage: deseq2-init.R <counts.tsv> <samples.tsv> <all.rds> ",
    "<normcounts.tsv> <model> <vofs> <base_levels> <batch_effects> ",
    "<threads> <log> (got ", length(args), " arguments)"
  )
}
counts_file <- args[[1]]
samples_file <- args[[2]]
out_rds <- args[[3]]
out_norm <- args[[4]]
design_model <- args[[5]]
vofs_arg <- args[[6]]
base_levels_arg <- args[[7]]
batch_effects_arg <- args[[8]]
threads <- suppressWarnings(as.integer(args[[9]]))
log_file <- args[[10]]

dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
log <- file(log_file, open = "wt")
sink(log)
sink(log, type = "message")

# Clear stale declared outputs before any validation/computation; a failed
# run must never leave a previous run's files looking current.
unlink(c(out_rds, out_norm))

split_preserving_empty <- function(value, sep) {
  # strsplit() drops a trailing empty field; append a sentinel first so a
  # trailing separator (e.g. "a,b,") yields an explicit empty entry. Kept in
  # sync with scripts/deseq2.R so CSV list semantics are identical everywhere.
  marker <- "__OXO_SPLIT_SENTINEL__"
  while (grepl(marker, value, fixed = TRUE)) marker <- paste0(marker, "_")
  parts <- strsplit(paste0(value, marker), sep, fixed = TRUE)[[1]]
  n <- length(parts)
  parts[n] <- substr(parts[n], 1, nchar(parts[n]) - nchar(marker))
  parts
}

split_csv <- function(value, label, allow_empty = FALSE) {
  value <- trimws(value)
  if (!nzchar(value)) {
    if (allow_empty) return(character(0))
    stop(label, " must not be empty")
  }
  parts <- trimws(split_preserving_empty(value, ","))
  if (any(!nzchar(parts))) {
    stop(label, " contains an empty entry: '", value, "'")
  }
  parts
}

write_atomic <- function(path, writer) {
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  on.exit(unlink(tmp), add = TRUE)
  writer(tmp)
  if (!file.exists(tmp) || is.na(file.info(tmp)$size) || file.info(tmp)$size <= 0) {
    stop("failed to write a non-empty output file: ", path)
  }
  if (!file.rename(tmp, path)) {
    stop("failed to move staged output into place: ", path)
  }
}

if (is.na(threads) || threads < 1) {
  stop("threads must be a positive integer, got: '", args[[9]], "'")
}
if (!file.exists(counts_file)) {
  stop("counts file does not exist: ", counts_file)
}
if (!file.exists(samples_file)) {
  stop("samples file does not exist: ", samples_file)
}
if (is.na(file.info(counts_file)$size) || file.info(counts_file)$size == 0) {
  stop("counts file is empty: ", counts_file)
}
if (is.na(file.info(samples_file)$size) || file.info(samples_file)$size == 0) {
  stop("samples file is empty: ", samples_file)
}

counts_data <- read.table(
  counts_file,
  header = TRUE,
  row.names = "gene",
  check.names = FALSE,
  sep = "\t"
)
if (nrow(counts_data) == 0) {
  stop("counts file has no gene rows: ", counts_file)
}
if (ncol(counts_data) == 0) {
  stop("counts file has no sample columns: ", counts_file)
}
if (any(!nzchar(colnames(counts_data)))) {
  stop("counts file has an empty sample column name: ", counts_file)
}
if (!all(vapply(counts_data, is.numeric, logical(1)))) {
  stop("counts file contains non-numeric values: ", counts_file)
}
counts_data <- counts_data[, order(names(counts_data)), drop = FALSE]

col_data <- read.table(
  samples_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  sep = "\t"
)
if (nrow(col_data) == 0) {
  stop("samples file has no rows: ", samples_file)
}
if (!("sample_name" %in% colnames(col_data))) {
  stop("samples file is missing the required 'sample_name' column: ", samples_file)
}
sample_names <- as.character(col_data$sample_name)
if (any(is.na(sample_names) | !nzchar(sample_names))) {
  stop("samples file contains an empty/NA sample_name: ", samples_file)
}
if (anyDuplicated(sample_names) > 0) {
  dup <- unique(sample_names[duplicated(sample_names)])
  stop(
    "samples file has duplicate sample_name values (",
    paste(dup, collapse = ", "), "): ", samples_file
  )
}
rownames(col_data) <- sample_names
col_data$sample_name <- NULL
col_data <- col_data[order(row.names(col_data)), , drop = FALSE]

if (!setequal(rownames(col_data), colnames(counts_data))) {
  missing_in_samples <- setdiff(colnames(counts_data), rownames(col_data))
  missing_in_counts <- setdiff(rownames(col_data), colnames(counts_data))
  stop(
    "samples file sample_name rows must match the count matrix columns; ",
    "missing in samples file: [", paste(missing_in_samples, collapse = ", "),
    "]; missing in count matrix: [", paste(missing_in_counts, collapse = ", "), "]"
  )
}
col_data <- col_data[colnames(counts_data), , drop = FALSE]

vofs <- split_csv(vofs_arg, "diffexp_variables")
base_levels <- split_csv(base_levels_arg, "diffexp_base_levels")
batch_effects <- split_csv(batch_effects_arg, "diffexp_batch_effects", allow_empty = TRUE)
if (length(vofs) == 0) {
  stop("diffexp_variables must name at least one variable of interest")
}
if (length(base_levels) != length(vofs)) {
  stop(
    "diffexp_base_levels has ", length(base_levels),
    " entries but diffexp_variables has ", length(vofs), " entries"
  )
}
if (anyDuplicated(vofs) > 0) {
  stop("diffexp_variables contains duplicate entries: ", vofs_arg)
}
required_cols <- unique(c(vofs, batch_effects))
for (col in required_cols) {
  if (!(col %in% colnames(col_data))) {
    stop(
      "samples file is missing required column '", col, "' (file: ",
      samples_file, "; columns: ", paste(colnames(col_data), collapse = ", "), ")"
    )
  }
}

# properly set the base level to the configuration, avoiding
# the default behaviour of choosing the alphabetical minimum level
for (i in seq_along(vofs)) {
  col_values <- col_data[[vofs[i]]]
  if (anyNA(col_values)) {
    stop("samples file column '", vofs[i], "' contains missing values")
  }
  levels_i <- levels(factor(col_values))
  if (!(base_levels[i] %in% levels_i)) {
    stop(
      "base level '", base_levels[i], "' for variable '", vofs[i],
      "' not found in the samples file (levels: ",
      paste(levels_i, collapse = ", "), ")"
    )
  }
  col_data[[vofs[i]]] <- relevel(factor(col_values), base_levels[i])
}

# properly turn all batch effects into factors, even if they are numeric
for (effect in batch_effects) {
  if (anyNA(col_data[[effect]])) {
    stop("batch effect column '", effect, "' contains missing values")
  }
  col_data[[effect]] <- factor(col_data[[effect]])
}

library(stringr)

# build up formula with additive batch_effects and all interactions between the
# variables_of_interest (unless a custom design model is configured)
design_model <- trimws(design_model)
if (str_length(design_model) == 0) {
  batch_effects_str <- str_flatten(batch_effects, " + ")
  if (str_length(batch_effects_str) > 0) {
    batch_effects_str <- str_c(batch_effects_str, " + ")
  }
  vof_interactions <- str_flatten(vofs, " * ")
  design_model <- str_c("~", batch_effects_str, vof_interactions)
} else {
  if (!grepl("^~", design_model)) {
    stop(
      "diffexp_model must be an R formula starting with '~': '",
      design_model, "'"
    )
  }
}
design_formula <- tryCatch(
  as.formula(design_model),
  error = function(e) {
    stop(
      "invalid diffexp_model formula '", design_model, "': ",
      conditionMessage(e)
    )
  }
)
formula_vars <- all.vars(design_formula)
missing_vars <- setdiff(formula_vars, colnames(col_data))
if (length(missing_vars) > 0) {
  stop(
    "diffexp_model references variables absent from the samples file: ",
    paste(missing_vars, collapse = ", "),
    " (available: ", paste(colnames(col_data), collapse = ", "), ")"
  )
}
message("DESeq2 design model: ", design_model)

library("DESeq2")

parallel <- FALSE
if (threads > 1) {
    library("BiocParallel")
    # setup parallelization
    register(MulticoreParam(threads))
    parallel <- TRUE
}

dds <- DESeqDataSetFromMatrix(
  countData = counts_data,
  colData = col_data,
  design = design_formula
)

# remove uninformative columns
dds <- dds[rowSums(counts(dds)) > 1, ]
if (nrow(dds) == 0) {
  stop("no genes remain after the rowSums(counts(dds)) > 1 filter")
}
# normalization and preprocessing
dds <- DESeq(dds, parallel = parallel)

# Write dds object as RDS (staged + atomic rename)
dir.create(dirname(out_rds), showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(out_norm), showWarnings = FALSE, recursive = TRUE)
write_atomic(out_rds, function(path) saveRDS(dds, file = path))
# Write normalized counts (staged + atomic rename)
norm_counts <- counts(dds, normalized = TRUE)
if (is.null(norm_counts) || nrow(norm_counts) == 0) {
  stop("DESeq2 produced no normalized counts")
}
write_atomic(out_norm, function(path) {
  write.table(
    data.frame(
      "gene" = rownames(norm_counts),
      norm_counts
    ),
    file = path,
    sep = "\t",
    row.names = FALSE
  )
})
