#!/usr/bin/env Rscript
# Preflight the DESeq2 design matrix for a sample sheet (base R only).
#
# Usage:
#   Rscript scripts/check-design.R <samples.tsv> [model] [vofs]
#                                  [base_levels] [batch_effects]
#
# Defaults mirror main.oxoflow: model="" builds the upstream default from
# vofs, base_levels and batch_effects exactly as deseq2-init.R does
# (~<batch_effects> + <vof1> * <vof2>); vofs="treatment_1,treatment_2",
# base_levels="untreated,untreated", batch_effects="jointly_handled".
# Pass "" as batch_effects for no batch terms. A non-empty model must start
# with "~" (same R formula syntax as diffexp_model).
#
# The script relevels vofs to base_levels and factors batch_effects like
# deseq2-init.R, builds model.matrix(), and exits 0 only when the matrix has
# full column rank (rank == ncol, with nrow >= ncol) and no all-zero column.
# On failure it prints diagnostics (sample/column/rank counts, zero columns,
# identical/collinear columns, rank-revealing dependent columns) and
# guidance, then exits 1. It is a manual preflight helper; the workflow
# itself does not invoke it.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || length(args) > 5) {
  stop("Usage: check-design.R <samples.tsv> [model] [vofs] [base_levels] [batch_effects]")
}
samples_file <- args[[1]]
model_arg <- if (length(args) >= 2) args[[2]] else ""
vofs_arg <- if (length(args) >= 3) args[[3]] else "treatment_1,treatment_2"
base_levels_arg <- if (length(args) >= 4) args[[4]] else "untreated,untreated"
batch_effects_arg <- if (length(args) >= 5) args[[5]] else "jointly_handled"

split_preserving_empty <- function(value, sep) {
  # strsplit() drops a trailing empty field; append a sentinel first so a
  # trailing separator (e.g. "a,b,") yields an explicit empty entry. Kept in
  # sync with scripts/deseq2-init.R / scripts/deseq2.R so CSV list semantics
  # are identical between the preflight and the workflow (a design the
  # workflow rejects closed must never pass this preflight).
  marker <- "__OXO_SPLIT_SENTINEL__"
  while (grepl(marker, value, fixed = TRUE)) marker <- paste0(marker, "_")
  parts <- strsplit(paste0(value, marker), sep, fixed = TRUE)[[1]]
  n <- length(parts)
  parts[n] <- substr(parts[n], 1, nchar(parts[n]) - nchar(marker))
  parts
}

split_list <- function(value, label, allow_empty = FALSE) {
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

if (!file.exists(samples_file)) {
  stop("samples file does not exist: ", samples_file)
}
if (is.na(file.info(samples_file)$size) || file.info(samples_file)$size == 0) {
  stop("samples file is empty: ", samples_file)
}
col_data <- read.table(samples_file, header = TRUE, check.names = FALSE,
                       stringsAsFactors = FALSE, sep = "\t")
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
  stop("samples file has duplicate sample_name values: ", samples_file)
}
rownames(col_data) <- sample_names
col_data$sample_name <- NULL

vofs <- split_list(vofs_arg, "diffexp_variables")
base_levels <- split_list(base_levels_arg, "diffexp_base_levels")
batch_effects <- split_list(batch_effects_arg, "diffexp_batch_effects",
                            allow_empty = TRUE)
if (length(vofs) == 0) {
  stop("diffexp_variables must name at least one variable")
}
if (length(base_levels) != length(vofs)) {
  stop("diffexp_base_levels has ", length(base_levels),
       " entries but diffexp_variables has ", length(vofs), " entries")
}
if (anyDuplicated(vofs) > 0) {
  stop("diffexp_variables contains duplicate entries: ", vofs_arg)
}
required_cols <- unique(c(vofs, batch_effects))
for (col in required_cols) {
  if (!(col %in% colnames(col_data))) {
    stop("samples file is missing required column '", col, "' (file: ",
         samples_file, "; columns: ",
         paste(colnames(col_data), collapse = ", "), ")")
  }
}
for (i in seq_along(vofs)) {
  col_values <- col_data[[vofs[[i]]]]
  if (anyNA(col_values)) {
    stop("samples file column '", vofs[[i]], "' contains missing values")
  }
  levels_i <- levels(factor(col_values))
  if (!(base_levels[[i]] %in% levels_i)) {
    stop("base level '", base_levels[[i]], "' for variable '", vofs[[i]],
         "' not found in the samples file (levels: ",
         paste(levels_i, collapse = ", "), ")")
  }
  col_data[[vofs[[i]]]] <- relevel(factor(col_values), base_levels[[i]])
}
for (effect in batch_effects) {
  if (anyNA(col_data[[effect]])) {
    stop("batch effect column '", effect, "' contains missing values")
  }
  col_data[[effect]] <- factor(col_data[[effect]])
}

model_arg <- trimws(model_arg)
if (nzchar(model_arg)) {
  if (!grepl("^~", model_arg)) {
    stop("diffexp_model must be an R formula starting with '~': '",
         model_arg, "'")
  }
  design_model <- model_arg
} else {
  batch_str <- if (length(batch_effects) > 0) {
    paste0(paste(batch_effects, collapse = " + "), " + ")
  } else ""
  design_model <- paste0("~", batch_str, paste(vofs, collapse = " * "))
}
design_formula <- tryCatch(as.formula(design_model), error = function(e) {
  stop("invalid diffexp_model formula '", design_model, "': ",
       conditionMessage(e))
})
formula_vars <- all.vars(design_formula)
missing_vars <- setdiff(formula_vars, colnames(col_data))
if (length(missing_vars) > 0) {
  stop("diffexp_model references variables absent from the samples file: ",
       paste(missing_vars, collapse = ", "), " (available: ",
       paste(colnames(col_data), collapse = ", "), ")")
}
for (v in formula_vars) {
  if (anyNA(col_data[[v]])) {
    stop("samples file column '", v, "' contains missing values")
  }
}

X <- model.matrix(design_formula, data = col_data)
q <- qr(X)
rank <- q$rank
zero_cols <- colnames(X)[colSums(abs(X)) == 0]
identical_pairs <- character(0)
if (ncol(X) > 1) {
  for (i in seq_len(ncol(X) - 1)) {
    for (j in seq(i + 1, ncol(X))) {
      if (identical(as.numeric(X[, i]), as.numeric(X[, j]))) {
        identical_pairs <- c(
          identical_pairs,
          paste0(colnames(X)[i], " == ", colnames(X)[j])
        )
      }
    }
  }
}
# Rank-revealing diagnostics: QR column pivoting names the model columns the
# pivot drops as linearly dependent on earlier ones (catches collinear
# columns that are not byte-identical, e.g. a batch factor duplicated by an
# interaction term).
dependent_cols <- character(0)
if (rank < ncol(X)) {
  dependent_cols <- colnames(X)[sort(q$pivot[(rank + 1):ncol(X)])]
}

cat("design:", design_model, "\n")
cat("samples:", nrow(X), "model columns:", ncol(X), "rank:", rank, "\n")
if (nrow(X) < ncol(X) || rank < ncol(X) || length(zero_cols) > 0) {
  cat("full rank: NO\n")
  if (length(zero_cols) > 0) {
    cat("zero columns:", paste(zero_cols, collapse = ", "), "\n")
  }
  if (length(identical_pairs) > 0) {
    cat("identical/collinear columns:",
        paste(identical_pairs, collapse = "; "), "\n")
  }
  if (length(dependent_cols) > 0) {
    cat("linearly dependent columns (dropped by the rank-revealing pivot):",
        paste(dependent_cols, collapse = ", "), "\n")
  }
  cat("reason: the model matrix is rank-deficient; DESeq2 checkFullRank() ",
      "would reject this design.\n", sep = "")
  cat("guidance: replicate every treatment combination AND keep batch/effect ",
      "variables unconfounded with treatment terms (or set diffexp_model to ",
      "a full-rank formula).\n", sep = "")
  quit(save = "no", status = 1)
}
cat("full rank: yes\n")
