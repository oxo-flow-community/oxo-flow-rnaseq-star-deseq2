#!/usr/bin/env Rscript
# DESeq2 results for one contrast with ashr shrinkage + MA plot.
#
# Port of deseq2.R from snakemake-workflows/rna-seq-star-deseq2 (v3.1.1)
# with identical logic; the snakemake object is replaced by CLI arguments.
# The parallel contrast lists (contrast_variables / contrast_levels /
# contrast_exprs) are indexed by this instance's contrast id, so
# multi-contrast configurations select the right variable/level per
# instance. Validation is fail-closed and outputs are cleared before the
# run and written atomically only after success.
#
# Usage: deseq2.R <all.rds> <diffexp.tsv> <ma-plot.svg> <vofs> <base_levels>
#                  <contrast.vofs> <contrast.levels> <contrast_exprs>
#                  <contrasts> <contrast_id> <threads> <log>
#   vofs/base_levels: comma-joined variables_of_interest / base levels
#   contrast.vofs:    comma-joined variable_of_interest per contrast
#   contrast.levels:  comma-joined level_of_interest per contrast
#   contrast_exprs:   semicolon-joined string-form contrast R expressions,
#                     parallel to `contrasts` (empty entry = list-form)
#   contrasts:        comma-joined contrast ids (matched by position)
#   contrast_id:      id of this contrast instance
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 12) {
  stop(
    "Usage: deseq2.R <all.rds> <diffexp.tsv> <ma-plot.svg> <vofs> ",
    "<base_levels> <contrast.vofs> <contrast.levels> <contrast_exprs> ",
    "<contrasts> <contrast_id> <threads> <log> (got ", length(args),
    " arguments)"
  )
}
in_rds <- args[[1]]
out_table <- args[[2]]
out_ma <- args[[3]]
vofs_arg <- args[[4]]
base_levels_arg <- args[[5]]
contrast_vofs_arg <- args[[6]]
contrast_levels_arg <- args[[7]]
contrast_exprs_raw <- args[[8]]
contrasts_arg <- args[[9]]
contrast_id <- args[[10]]
threads <- suppressWarnings(as.integer(args[[11]]))
log_file <- args[[12]]

dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
log <- file(log_file, open = "wt")
sink(log)
sink(log, type = "message")

# Clear stale declared outputs before any validation/computation; a failed
# run must never leave a previous run's files looking current.
unlink(c(out_table, out_ma))

split_preserving_empty <- function(value, sep) {
  # strsplit() drops a trailing empty field; append a sentinel first so a
  # trailing separator (e.g. "expr;" for a list-form following contrast)
  # yields an explicit empty entry.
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
  stop("threads must be a positive integer, got: '", args[[11]], "'")
}
if (!file.exists(in_rds)) {
  stop("DESeq2 RDS input does not exist: ", in_rds)
}
if (is.na(file.info(in_rds)$size) || file.info(in_rds)$size == 0) {
  stop("DESeq2 RDS input is empty: ", in_rds)
}

vofs <- split_csv(vofs_arg, "diffexp_variables")
base_levels <- split_csv(base_levels_arg, "diffexp_base_levels")
contrast_vofs <- split_csv(contrast_vofs_arg, "contrast_variables", allow_empty = TRUE)
contrast_levels <- split_csv(contrast_levels_arg, "contrast_levels", allow_empty = TRUE)
contrasts_all <- split_csv(contrasts_arg, "contrasts")
if (length(vofs) == 0) {
  stop("diffexp_variables must name at least one variable of interest")
}
if (length(base_levels) != length(vofs)) {
  stop(
    "diffexp_base_levels has ", length(base_levels),
    " entries but diffexp_variables has ", length(vofs), " entries"
  )
}
if (length(contrast_vofs) != 0 && length(contrast_vofs) != length(contrasts_all)) {
  stop(
    "contrast_variables has ", length(contrast_vofs),
    " entries but contrasts has ", length(contrasts_all), " entries"
  )
}
if (length(contrast_levels) != 0 && length(contrast_levels) != length(contrasts_all)) {
  stop(
    "contrast_levels has ", length(contrast_levels),
    " entries but contrasts has ", length(contrasts_all), " entries"
  )
}
contrast_exprs <- character(0)
if (nzchar(trimws(contrast_exprs_raw))) {
  contrast_exprs <- split_preserving_empty(trimws(contrast_exprs_raw), ";")
  if (length(contrast_exprs) != length(contrasts_all)) {
    stop(
      "contrast_exprs has ", length(contrast_exprs),
      " entries but contrasts has ", length(contrasts_all), " entries"
    )
  }
}
idx <- match(contrast_id, contrasts_all)
if (is.na(idx)) {
  stop(
    "contrast id '", contrast_id, "' is not present in contrasts: ",
    paste(contrasts_all, collapse = ", ")
  )
}

library("cli")
library("DESeq2")

parallel <- FALSE
if (threads > 1) {
    library("BiocParallel")
    # setup parallelization
    register(MulticoreParam(threads))
    parallel <- TRUE
}

dds <- readRDS(in_rds)
if (is.null(dds)) {
  stop("readRDS returned NULL for ", in_rds)
}

contrast_expr <- if (idx <= length(contrast_exprs)) {
    contrast_exprs[[idx]]
} else {
    ""
}
contrast_expr <- trimws(contrast_expr)
if (nzchar(contrast_expr)) {
    contrast <- tryCatch(
      eval(parse(text = contrast_expr)),
      error = function(e) {
        stop(
          "failed to evaluate contrast_exprs entry for '", contrast_id,
          "': ", conditionMessage(e)
        )
      }
    )
    if (is.null(contrast) || length(contrast) == 0) {
      stop("contrast_exprs entry for '", contrast_id, "' produced an empty contrast")
    }
} else {
    # basic case of contrast specification (upstream list form): check for
    # existence of the contrast's variable_of_interest to provide a useful
    # error message
    if (idx > length(contrast_vofs) || idx > length(contrast_levels)) {
      stop(
        "list-form contrast '", contrast_id,
        "' needs a contrast_variables and contrast_levels entry at position ", idx
      )
    }
    contrast_vof <- contrast_vofs[[idx]]
    contrast_level <- contrast_levels[[idx]]
    if (!(contrast_vof %in% vofs)) {
      cli_abort(
        c(
          "main.oxoflow: All contrast variables must also exist under diffexp_variables.",
          "x" = "Could not find variable_of_interest: {contrast_vof}",
          " " = "It was not among the configured diffexp_variables:",
          " " = "{vofs}",
          "i" = "Are there any typos in the contrasts' variable_of_interest entries?"
        )
      )
    }
    base_level <- base_levels[match(contrast_vof, vofs)]
    if (is.na(base_level)) {
      stop("no base level configured for variable_of_interest '", contrast_vof, "'")
    }
    design_formula <- tryCatch(design(dds), error = function(e) NULL)
    if (!is.null(design_formula)) {
      design_vars <- all.vars(design_formula)
      if (!(contrast_vof %in% design_vars)) {
        stop(
          "contrast variable '", contrast_vof,
          "' is not part of the fitted DESeq2 design (",
          paste(deparse(design_formula), collapse = " "),
          "); add it to diffexp_model or choose a supported contrast"
        )
      }
    }
    contrast <- c(contrast_vof, contrast_level, base_level)
}

res <- results(
  dds,
  contrast = contrast,
  parallel = parallel
)
if (is.null(res) || nrow(res) == 0) {
  stop("DESeq2 results() returned an empty result table for '", contrast_id, "'")
}
# shrink fold changes for lowly expressed genes
# use ashr so we can use `contrast` as conversion to coef is not trivial
res <- lfcShrink(
  dds,
  contrast = contrast,
  res = res,
  type = "ashr"
)

# sort by p-value
res <- res[order(res$padj), ]

dir.create(dirname(out_table), showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(out_ma), showWarnings = FALSE, recursive = TRUE)
tryCatch(
  {
    # store results (staged + atomic rename)
    write_atomic(out_ma, function(path) {
      svg(path)
      tryCatch(
        plotMA(res, ylim = c(-2, 2)),
        error = function(e) {
          dev.off()
          stop(e)
        }
      )
      dev.off()
    })
    write_atomic(out_table, function(path) {
      write.table(
        data.frame(
          "gene" = rownames(res),
          res
        ),
        file = path,
        row.names = FALSE,
        sep = "\t"
      )
    })
  },
  error = function(e) {
    unlink(c(out_table, out_ma))
    stop(e)
  }
)
