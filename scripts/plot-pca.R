#!/usr/bin/env Rscript
# PCA plot of rlog-transformed counts for one grouping variable.
#
# Port of plot-pca.R from snakemake-workflows/rna-seq-star-deseq2 (v3.1.1)
# with identical logic; the snakemake object is replaced by CLI arguments.
# Fail-closed validation: the RDS input and requested grouping variable must
# exist; the output is cleared before the run and written atomically only
# after the plot completes.
#
# Usage: plot-pca.R <all.rds> <out.svg> <variable> <log>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop(
    "Usage: plot-pca.R <all.rds> <out.svg> <variable> <log> (got ",
    length(args), " arguments)"
  )
}
in_rds <- args[[1]]
out_svg <- args[[2]]
variable <- args[[3]]
log_file <- args[[4]]

dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
log <- file(log_file, open = "wt")
sink(log)
sink(log, type = "message")

# Clear stale declared output before validation/computation; a failed run
# must never leave an earlier plot looking current.
unlink(out_svg)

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

if (!nzchar(trimws(variable))) {
  stop("PCA grouping variable must not be empty")
}
if (!file.exists(in_rds)) {
  stop("DESeq2 RDS input does not exist: ", in_rds)
}
if (is.na(file.info(in_rds)$size) || file.info(in_rds)$size == 0) {
  stop("DESeq2 RDS input is empty: ", in_rds)
}

library("DESeq2")

# load deseq2 data
dds <- readRDS(in_rds)
if (is.null(dds)) {
  stop("readRDS returned NULL for ", in_rds)
}
if (!(variable %in% colnames(colData(dds)))) {
  stop(
    "PCA grouping variable '", variable,
    "' is not present in colData(dds) (available: ",
    paste(colnames(colData(dds)), collapse = ", "), ")"
  )
}

dir.create(dirname(out_svg), showWarnings = FALSE, recursive = TRUE)
# obtain normalized counts
counts <- rlog(dds, blind = FALSE)
tryCatch(
  write_atomic(out_svg, function(path) {
    svg(path)
    tryCatch(
      plotPCA(counts, intgroup = variable),
      error = function(e) {
        dev.off()
        stop(e)
      }
    )
    dev.off()
  }),
  error = function(e) {
    unlink(out_svg)
    stop(e)
  }
)
