#!/usr/bin/env Rscript
# Branch-complete executed tests for the workflow's R scripts using tiny
# deterministic stub packages (stringr, cli, DESeq2, BiocParallel). Runs with
# base R + R CMD INSTALL only (no DESeq2/biomaRt from Bioconda required).
# Real DESeq2/ashr numeric checks live in deseq2_numeric_checks.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: r_stub_checks.R <repo_root>")
root <- normalizePath(args[[1]])
work <- tempfile("oxo-r-stub-")
dir.create(work)
on.exit(unlink(work, recursive = TRUE), add = TRUE)
lib <- file.path(work, "lib")
dir.create(lib)
rbin <- file.path(R.home("bin"), "R")
rscript <- file.path(R.home("bin"), "Rscript")

check <- function(cond, msg) {
  if (!isTRUE(cond)) {
    cat("FAIL: ", msg, "\n", sep = "", file = stderr())
    quit(status = 1)
  }
}

make_pkg <- function(name, namespace, code) {
  pkg <- file.path(work, paste0("pkg-", name))
  dir.create(file.path(pkg, "R"), recursive = TRUE)
  writeLines(c(
    paste0("Package: ", name),
    "Version: 0.0.1",
    "Title: Offline test stub",
    "Description: Deterministic stub package for offline workflow tests.",
    "Author: oxo-flow-community tests",
    "Maintainer: tests <tests@example.invalid>",
    "License: MIT"
  ), file.path(pkg, "DESCRIPTION"))
  writeLines(namespace, file.path(pkg, "NAMESPACE"))
  writeLines(code, file.path(pkg, "R", "stub.R"))
  cmd <- paste(c(
    shQuote(rbin), "CMD", "INSTALL", "--no-docs", "--no-help",
    "--no-byte-compile", "-l", shQuote(lib), shQuote(pkg)
  ), collapse = " ")
  out <- suppressWarnings(system2("bash", c("-c", shQuote(cmd)), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  if (!is.null(st) && st != 0) stop("stub package install failed for ", name, ": ", paste(out, collapse = "\n"))
}

make_pkg("stringr", r"---(export(str_length)
export(str_flatten)
export(str_c))---", r"---(str_length <- function(string) nchar(string)
str_flatten <- function(string, collapse = "") paste(string, collapse = collapse)
str_c <- function(..., sep = "") do.call(paste, c(list(...), sep = sep)))---")

make_pkg("cli", r"---(export(cli_abort))---", r"---(cli_abort <- function(message, ...) {
  txt <- paste(unlist(message), collapse = " ")
  stop(txt, call. = FALSE)
})---")

make_pkg("BiocParallel", r"---(export(MulticoreParam)
export(register))---", r"---(MulticoreParam <- function(workers) workers
register <- function(...) invisible(NULL))---")

make_pkg("tidyverse", r"---(export(str_c)
export(Sys.sleep))---", r"---(str_c <- function(..., sep = "") do.call(paste, c(list(...), sep = sep))
Sys.sleep <- function(time = 0) invisible(NULL))---")

make_pkg("biomaRt", r"---(export(useEnsembl)
export(getBM)
exportClasses(Mart)
import(methods))---", r"---(setClass("Mart", representation(biomart = "character", host = "character", vschema = "character", version = "character", dataset = "character"))
martAttributes <- function(m) character(0)
`martAttributes<-` <- function(m, value) m
martFilters <- function(m) character(0)
`martFilters<-` <- function(m, value) m
.getAttributes <- function(m) character(0)
.getFilters <- function(m) character(0)
.getArchiveList <- function(...) ""
bmRequest <- function(...) ""
.submitQueryXML <- function(...) ""
biomart_log <- function(...) {
  p <- Sys.getenv("STUB_BIOMART_LOG", "")
  if (nzchar(p)) cat(..., "\n", file = p, append = TRUE)
}
useEnsembl <- function(biomart = NULL, dataset = NULL, mirror = NULL, ...) {
  biomart_log("useEnsembl", dataset, mirror)
  if (Sys.getenv("STUB_BIOMART_FAIL_ALL", "0") == "1") stop("all mirrors unavailable")
  if (Sys.getenv("STUB_BIOMART_FAIL_FIRST", "0") == "1") {
    log <- Sys.getenv("STUB_BIOMART_LOG", "")
    marker <- paste0(log, ".first-failed")
    if (nzchar(log) && !file.exists(marker)) {
      file.create(marker)
      stop("mirror unavailable once")
    }
  }
  structure(list(dataset = dataset, mirror = mirror), class = "Mart")
}
getBM <- function(attributes, filters, values, mart, ...) {
  ds <- if (isS4(mart)) mart@dataset else mart$dataset
  biomart_log("getBM", ds, paste(values, collapse = ","))
  ids <- as.character(values)
  keep <- ids[ids %in% c("g1", "g2")]
  data.frame(ensembl_gene_id = keep,
             external_gene_name = ifelse(keep == "g1", "ONLINE1", ""),
             stringsAsFactors = FALSE)
})---")

make_pkg("DESeq2", r"---(export(DESeqDataSetFromMatrix)
export(DESeq)
export(counts)
export(results)
export(lfcShrink)
export(design)
export(colData)
export(plotMA)
export(plotPCA)
export(rlog)
export(svg)
export(dev.off)
S3method("[", StubDDS)
S3method("dim", StubDDS))---", r"---(trace_line <- function(line) {
  p <- Sys.getenv("STUB_DESEQ2_TRACE", "")
  if (nzchar(p)) cat(line, "\n", sep = "", file = p, append = TRUE)
}
DESeqDataSetFromMatrix <- function(countData, colData, design) {
  if (!identical(colnames(countData), rownames(colData))) {
    stop("stub DESeq2: colData rownames must match countData colnames")
  }
  if (!inherits(design, "formula")) stop("stub DESeq2: design must be a formula")
  vars <- all.vars(design)
  missing <- setdiff(vars, colnames(colData))
  if (length(missing) > 0) stop("stub DESeq2: design variables missing: ", paste(missing, collapse = ","))
  # Mirror real DESeq2 checkFullRank(): reject rank-deficient designs such
  # as an interaction column with no samples in a treatment combination.
  mm <- model.matrix(design, data = as.data.frame(colData))
  r <- qr(mm)$rank
  if (r < ncol(mm)) {
    zero <- colnames(mm)[colSums(abs(mm)) == 0]
    stop("stub DESeq2 checkFullRank: the model matrix is not full rank (rank ",
         r, " < ", ncol(mm), " columns",
         if (length(zero) > 0) paste0("; zero columns: ", paste(zero, collapse = ", ")) else "",
         ")")
  }
  trace_line(paste0("INIT design=", paste(deparse(design), collapse = " ")))
  structure(list(counts = as.matrix(countData), colData = colData,
                 design = design, size_factors = rep(1, ncol(countData))),
            class = "StubDDS")
}
`[.StubDDS` <- function(x, i, j, ..., drop = FALSE) {
  if (missing(i)) i <- seq_len(nrow(x$counts))
  if (missing(j)) j <- seq_len(ncol(x$counts))
  x$counts <- x$counts[i, j, drop = FALSE]
  x
}
dim.StubDDS <- function(x) dim(x$counts)
DESeq <- function(object, parallel = FALSE, ...) {
  lib_sizes <- colSums(object$counts)
  gm <- exp(mean(log(lib_sizes)))
  object$size_factors <- if (is.finite(gm) && gm > 0) lib_sizes / gm else rep(1, ncol(object$counts))
  object
}
counts <- function(object, normalized = FALSE) {
  if (normalized) sweep(object$counts, 2, object$size_factors, "/") else object$counts
}
design <- function(object) object$design
colData <- function(object) object$colData
results <- function(object, contrast, parallel = FALSE, ...) {
  if (is.list(contrast)) contrast <- unlist(contrast)
  if (!is.character(contrast) || length(contrast) != 3) {
    stop("stub DESeq2: contrast must be a length-3 character vector")
  }
  trace_line(paste0("RESULTS design=", paste(deparse(object$design), collapse = " "),
                    " contrast=", paste(contrast, collapse = "|")))
  var <- contrast[1]; lvl <- contrast[2]; base <- contrast[3]
  if (!(var %in% colnames(object$colData))) stop("stub DESeq2: contrast variable not in colData: ", var)
  vals <- as.character(object$colData[[var]])
  if (!(lvl %in% vals) || !(base %in% vals)) stop("stub DESeq2: contrast levels missing from colData")
  s_lvl <- rownames(object$colData)[vals == lvl]
  s_base <- rownames(object$colData)[vals == base]
  m_lvl <- rowMeans(object$counts[, s_lvl, drop = FALSE] + 0.5)
  m_base <- rowMeans(object$counts[, s_base, drop = FALSE] + 0.5)
  lfc <- log2(m_lvl / m_base)
  lfcSE <- rep(0.25, length(lfc))
  stat <- lfc / lfcSE
  pvalue <- 2 * pnorm(-abs(stat))
  padj <- p.adjust(pvalue, method = "BH")
  data.frame(baseMean = rowMeans(object$counts), log2FoldChange = lfc,
             lfcSE = lfcSE, pvalue = pvalue, padj = padj,
             row.names = rownames(object$counts))
}
lfcShrink <- function(dds, contrast, res, type, ...) res
svg <- function(filename = "Rplots.svg", ...) {
  d <- dirname(filename)
  if (nzchar(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  writeLines(c("<svg xmlns='http://www.w3.org/2000/svg'>", "</svg>"), filename)
  invisible(NULL)
}
dev.off <- function(which = dev.cur()) invisible(0)
plotMA <- function(x, ylim, ...) invisible(NULL)
rlog <- function(object, blind = FALSE) object
plotPCA <- function(object, intgroup) {
  if (!(intgroup %in% colnames(object$colData))) stop("stub DESeq2: intgroup not found: ", intgroup)
  invisible(NULL)
})---")

# --- helpers ---------------------------------------------------------------
counts_file <- file.path(work, "counts.tsv")
samples_default <- file.path(root, "config", "samples.tsv")
samples_alt <- file.path(root, "test", "fixtures", "samples_alt.tsv")
samples <- c("A", "B", "C", "D", "E", "F", "G", "H")
sd <- read.table(samples_default, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
genes <- sprintf("g%03d", 1:30)
cnt <- matrix(0L, nrow = length(genes), ncol = length(samples), dimnames = list(genes, samples))
for (i in seq_along(genes)) {
  base <- 20 + (i * 11) %% 17
  for (j in seq_along(samples)) {
    s <- samples[j]
    t1 <- sd$treatment_1[sd$sample_name == s]
    t2 <- sd$treatment_2[sd$sample_name == s]
    eff <- 1
    if (i <= 12 && t1 == "treated") eff <- eff * 3
    if (i > 12 && i <= 24 && t1 == "treated") eff <- eff * 0.4
    if (i <= 8 && t2 == "treated") eff <- eff * 1.5
    cnt[i, j] <- max(1L, as.integer(round(base * eff) + ((i * 7 + j * 13) %% 5)))
  }
}
write.table(data.frame(gene = genes, cnt, check.names = FALSE), counts_file,
            sep = "\t", quote = FALSE, row.names = FALSE)

run_r <- function(script, script_args, trace = file.path(work, "trace.txt"), extra_env = list()) {
  unlink(trace)
  env_prefix <- vapply(names(extra_env), function(k) {
    paste0(k, "=", shQuote(as.character(extra_env[[k]])))
  }, character(1))
  cmd <- paste(c(
    "cd", shQuote(work), "&&",
    unname(env_prefix),
    paste0("R_LIBS=", shQuote(lib)),
    "R_LIBS_USER=/nonexistent",
    paste0("STUB_DESEQ2_TRACE=", shQuote(trace)),
    shQuote(rscript), shQuote(script),
    vapply(script_args, shQuote, character(1))
  ), collapse = " ")
  out <- suppressWarnings(system2("bash", c("-c", shQuote(cmd)), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  if (is.null(st)) st <- 0
  tr <- if (file.exists(trace)) readLines(trace, warn = FALSE) else character(0)
  list(status = st, output = out, trace = tr)
}

run_init <- function(model, samples_file, tag, threads = 1,
                    script = file.path(root, "scripts", "deseq2-init.R"),
                    counts = counts_file) {
  outdir <- file.path(work, tag)
  dir.create(outdir, showWarnings = FALSE)
  rds <- file.path(outdir, "all.rds")
  norm <- file.path(outdir, "normcounts.tsv")
  log <- file.path(outdir, "init.log")
  res <- run_r(script, c(counts, samples_file, rds, norm, model,
                         "treatment_1,treatment_2", "untreated,untreated",
                         "jointly_handled", as.character(threads), log))
  res$rds <- rds; res$norm <- norm; res$log <- log; res$outdir <- outdir
  res
}

run_init_csv <- function(vofs, base_levels, batch_effects, tag,
                         script = file.path(root, "scripts", "deseq2-init.R")) {
  outdir <- file.path(work, tag)
  dir.create(outdir, showWarnings = FALSE)
  rds <- file.path(outdir, "all.rds")
  norm <- file.path(outdir, "normcounts.tsv")
  log <- file.path(outdir, "init.log")
  res <- run_r(script, c(counts_file, samples_default, rds, norm, "",
                         vofs, base_levels, batch_effects, "1", log))
  res$rds <- rds; res$norm <- norm; res$log <- log; res$outdir <- outdir
  res
}

run_contrast <- function(rds, contrast_id, tag,
                         contrasts = "treatment_1",
                         cvars = "treatment_1", clevels = "treated",
                         cexprs = "", tag_dir = NULL,
                         script = file.path(root, "scripts", "deseq2.R"),
                         vofs = "treatment_1,treatment_2",
                         base_levels = "untreated,untreated") {
  outdir <- file.path(work, if (is.null(tag_dir)) tag else tag_dir)
  dir.create(outdir, showWarnings = FALSE)
  tab <- file.path(outdir, paste0(contrast_id, ".diffexp.tsv"))
  ma <- file.path(outdir, paste0(contrast_id, ".ma-plot.svg"))
  log <- file.path(outdir, paste0(contrast_id, ".log"))
  res <- run_r(script, c(rds, tab, ma, vofs, base_levels,
                         cvars, clevels, cexprs, contrasts, contrast_id, "1", log))
  res$tab <- tab; res$ma <- ma; res$log <- log; res$outdir <- outdir
  res
}

read_contrast <- function(path) read.delim(path, check.names = FALSE)
log_text <- function(r) {
  if (!is.null(r$log) && file.exists(r$log)) paste(readLines(r$log, warn = FALSE), collapse = "\n") else ""
}
norm_design <- function(x) gsub("[[:space:]]+", " ", trimws(x))

cat("==> deseq2-init default / samples_file / diffexp_model\n")
d_def <- run_init("", samples_default, "def")
check(d_def$status == 0, paste("default init failed:", paste(d_def$output, collapse = "\n")))
check(file.exists(d_def$rds) && file.info(d_def$rds)$size > 0, "default RDS missing/empty")
check(file.exists(d_def$norm) && file.info(d_def$norm)$size > 0, "default normcounts missing/empty")
check(any(grepl("^INIT design=", d_def$trace)), "INIT trace missing")
init_design <- sub("^INIT design=", "", d_def$trace[grepl("^INIT design=", d_def$trace)][1])
check(grepl("jointly_handled", init_design) &&
        grepl("treatment_1 \\* treatment_2", init_design),
      paste("default design wrong:", init_design))
norm_def <- read.delim(d_def$norm, check.names = FALSE)
check(nrow(norm_def) == 30 && ncol(norm_def) == 9, "normcounts shape wrong")
check(all(as.matrix(norm_def[, -1]) > 0), "normcounts not positive")
check(!any(grepl("\\.tmp\\.", list.files(d_def$outdir))), "temp output left behind")

d_alt <- run_init("", samples_alt, "alt")
check(d_alt$status == 0, paste("alt init failed:", paste(d_alt$output, collapse = "\n")))
alt_dds <- readRDS(d_alt$rds)
check(as.character(alt_dds$colData["A", "treatment_1"]) == "treated",
      "alt samplesheet not used by deseq2-init")
def_dds <- readRDS(d_def$rds)
check(as.character(def_dds$colData["A", "treatment_1"]) == "untreated",
      "default samplesheet labels wrong")

d_add <- run_init("~ jointly_handled + treatment_1 + treatment_2", samples_default, "add")
check(d_add$status == 0, paste("additive model init failed:", paste(d_add$output, collapse = "\n")))
add_design <- sub("^INIT design=", "", d_add$trace[grepl("^INIT design=", d_add$trace)][1])
check(norm_design(add_design) == "~jointly_handled + treatment_1 + treatment_2",
      paste("custom additive design not applied:", add_design))
check(!grepl("\\*|:", add_design), paste("additive design still has interaction:", add_design))
check(!identical(norm_design(init_design), norm_design(add_design)), "models did not differ")

d_quoted <- run_init("~ jointly_handled + factor(treatment_1, levels = c('untreated', 'treated')) + treatment_2",
                     samples_default, "quoted")
check(d_quoted$status == 0, paste("quoted model init failed:", paste(d_quoted$output, collapse = "\n")))
quote_design <- sub("^INIT design=", "", d_quoted$trace[grepl("^INIT design=", d_quoted$trace)][1])
check(grepl("factor\\(treatment_1", quote_design), paste("quoted formula not applied:", quote_design))

d_thr <- run_init("", samples_default, "threads2", threads = 2)
check(d_thr$status == 0, paste("threads>1 branch failed:", paste(d_thr$output, collapse = "\n")))

for (bad in list(list(model = "~ not_a_column", tag = "badvar"),
                 list(model = "~ treatment_1 +", tag = "badparse"),
                 list(model = "treatment_1 + treatment_2", tag = "badnotilde"))) {
  r <- run_init(bad$model, samples_default, bad$tag)
  check(r$status != 0, paste("invalid model accepted:", bad$model))
  check(!file.exists(r$rds) && !file.exists(r$norm), paste("outputs left after invalid model:", bad$model))
  check(nzchar(log_text(r)), paste("no error message for invalid model:", bad$model))
}

cat("==> samples file validation\n")
bad_samples <- list(
  missing = file.path(work, "nope.tsv"),
  empty = file.path(work, "empty.tsv"),
  no_col = file.path(work, "no_col.tsv"),
  dup = file.path(work, "dup.tsv"),
  missing_sample = file.path(work, "missing_sample.tsv"),
  extra_sample = file.path(work, "extra_sample.tsv")
)
writeLines(character(0), bad_samples$empty)
writeLines(c("sample_name\ttreatment_2\tjointly_handled",
             "A\tuntreated\t1", "B\ttreated\t1", "C\tuntreated\t1", "D\tuntreated\t2",
             "E\ttreated\t2", "F\tuntreated\t1", "G\ttreated\t1", "H\ttreated\t2"),
           bad_samples$no_col)
tmp_ch <- readLines(samples_default); tmp_ch <- c(tmp_ch, tail(tmp_ch, 1))
writeLines(tmp_ch, bad_samples$dup)
tmp_ch <- readLines(samples_default); writeLines(tmp_ch[1:7], bad_samples$missing_sample)
tmp_ch <- c(readLines(samples_default), "Z\tuntreated\tuntreated\t1")
writeLines(tmp_ch, bad_samples$extra_sample)
for (nm in c("missing", "empty", "no_col", "dup", "missing_sample", "extra_sample")) {
  r <- run_init("", bad_samples[[nm]], paste0("bs-", nm))
  check(r$status != 0, paste("bad samples accepted:", nm))
  check(!file.exists(r$rds) && !file.exists(r$norm), paste("outputs left after bad samples:", nm))
  check(nzchar(log_text(r)), paste("no error message for bad samples:", nm))
}
# Missing base level in base_levels argument
outdir <- file.path(work, "badbase"); dir.create(outdir)
res <- run_r(file.path(root, "scripts", "deseq2-init.R"), c(
  counts_file, samples_default, file.path(outdir, "all.rds"), file.path(outdir, "norm.tsv"),
  "", "treatment_1", "not_a_level", "jointly_handled", "1", file.path(outdir, "log.txt")
))
check(res$status != 0, "missing base level accepted")
check(!file.exists(file.path(outdir, "all.rds")), "outputs left after missing base level")

cat("==> deseq2-init CSV list validation (trailing/leading/internal commas)\n")
init_csv_cases <- list(
  list(tag = "vofs-trailing", vofs = "treatment_1,treatment_2,",
       base = "untreated,untreated", batch = "jointly_handled"),
  list(tag = "vofs-leading", vofs = ",treatment_1,treatment_2",
       base = "untreated,untreated", batch = "jointly_handled"),
  list(tag = "vofs-internal", vofs = "treatment_1,,treatment_2",
       base = "untreated,untreated", batch = "jointly_handled"),
  list(tag = "base-trailing", vofs = "treatment_1,treatment_2",
       base = "untreated,untreated,", batch = "jointly_handled"),
  list(tag = "base-leading", vofs = "treatment_1,treatment_2",
       base = ",untreated,untreated", batch = "jointly_handled"),
  list(tag = "base-internal", vofs = "treatment_1,treatment_2",
       base = "untreated,,untreated", batch = "jointly_handled"),
  list(tag = "batch-trailing", vofs = "treatment_1,treatment_2",
       base = "untreated,untreated", batch = "jointly_handled,"),
  list(tag = "batch-leading", vofs = "treatment_1,treatment_2",
       base = "untreated,untreated", batch = ",jointly_handled"),
  list(tag = "batch-internal", vofs = "treatment_1,treatment_2",
       base = "untreated,untreated", batch = "jointly_handled,,other")
)
for (case in init_csv_cases) {
  r <- run_init_csv(case$vofs, case$base, case$batch, paste0("csv-", case$tag))
  check(r$status != 0, paste("CSV list with empty entry accepted:", case$tag))
  check(!file.exists(r$rds) && !file.exists(r$norm),
        paste("outputs left after rejected CSV list:", case$tag))
  check(grepl("contains an empty entry", log_text(r), fixed = TRUE),
        paste("missing empty-entry error for:", case$tag))
}
# Empty diffexp_batch_effects remains the documented "no batch effects" form.
r_nobatch <- run_init_csv("treatment_1", "untreated", "", "csv-batch-empty")
check(r_nobatch$status == 0,
      paste("empty batch_effects rejected:", paste(r_nobatch$output, collapse = "\n")))

# stale outputs cleared on validation failure
outdir <- file.path(work, "stale-init"); dir.create(outdir)
stale_rds <- file.path(outdir, "all.rds"); stale_norm <- file.path(outdir, "norm.tsv")
writeLines("stale", stale_rds); writeLines("stale", stale_norm)
res <- run_r(file.path(root, "scripts", "deseq2-init.R"), c(
  counts_file, bad_samples$no_col, stale_rds, stale_norm, "", "treatment_1,treatment_2",
  "untreated,untreated", "jointly_handled", "1", file.path(outdir, "log.txt")
))
check(res$status != 0, "stale-output init failure still failed")
check(!file.exists(stale_rds) && !file.exists(stale_norm), "stale outputs not cleared on failure")

cat("==> README example sheets: default design full rank + deseq2-init\n")
readme_tsv_blocks <- function(path) {
  lines <- readLines(path, warn = FALSE)
  blocks <- list()
  in_block <- FALSE
  lang <- ""
  buf <- character(0)
  for (ln in lines) {
    if (!in_block) {
      if (grepl("^```", ln)) {
        in_block <- TRUE
        lang <- sub("^```", "", ln)
        buf <- character(0)
      }
    } else if (grepl("^```[[:space:]]*$", ln)) {
      if (identical(lang, "tsv")) blocks[[length(blocks) + 1]] <- buf
      in_block <- FALSE
    } else {
      buf <- c(buf, ln)
    }
  }
  blocks
}

readme_block_with <- function(blocks, predicate, label) {
  hits <- Filter(function(b) length(b) > 0 && predicate(b[[1]]), blocks)
  check(length(hits) == 1,
        paste0("README must contain exactly one ", label,
               " tsv example block (found ", length(hits), ")"))
  hits[[1]]
}

model_full_rank_check <- function(samples_file, model) {
  d <- read.delim(samples_file, header = TRUE, sep = "\t",
                  check.names = FALSE, stringsAsFactors = FALSE)
  # Mirror deseq2-init.R releveling for the default design variables.
  if ("treatment_1" %in% names(d)) d$treatment_1 <- relevel(factor(d$treatment_1), "untreated")
  if ("treatment_2" %in% names(d)) d$treatment_2 <- relevel(factor(d$treatment_2), "untreated")
  if ("jointly_handled" %in% names(d)) d$jointly_handled <- factor(d$jointly_handled)
  X <- model.matrix(as.formula(model), data = d)
  list(rows = nrow(X), cols = ncol(X), rank = qr(X)$rank,
       zero = colnames(X)[colSums(abs(X)) == 0], X = X, data = d)
}

write_units_counts <- function(units_df, out_file) {
  sample_names <- unique(units_df$sample_name)
  genes <- sprintf("g%02d", 1:12)
  mat <- matrix(0L, nrow = length(genes), ncol = length(sample_names),
                dimnames = list(genes, sample_names))
  for (u in seq_len(nrow(units_df))) {
    s <- units_df$sample_name[[u]]
    for (i in seq_along(genes)) {
      val <- 20L + i * 3L
      if (s %in% c("C", "D", "E", "H")) val <- val + 7L
      if (grepl("-lane2$", units_df$unit_key[[u]])) val <- val + 5L
      mat[i, s] <- mat[i, s] + val
    }
  }
  write.table(data.frame(gene = genes, mat, check.names = FALSE), out_file,
              sep = "\t", quote = FALSE, row.names = FALSE)
  out_file
}

write_counts_for_samples <- function(sample_names, out_file) {
  sample_names <- as.character(sample_names)
  genes <- sprintf("g%02d", 1:12)
  mat <- matrix(0L, nrow = length(genes), ncol = length(sample_names),
                dimnames = list(genes, sample_names))
  for (j in seq_along(sample_names)) {
    for (i in seq_along(genes)) {
      mat[i, j] <- as.integer(20L + i * 3L + j)
    }
  }
  write.table(data.frame(gene = genes, mat, check.names = FALSE), out_file,
              sep = "\t", quote = FALSE, row.names = FALSE)
  out_file
}

blocks <- readme_tsv_blocks(file.path(root, "README.md"))
samples_lines <- readme_block_with(blocks, function(h) startsWith(h, "sample_name\t"),
                                   "samples.tsv")
units_lines <- readme_block_with(blocks, function(h) startsWith(h, "unit_key\t"),
                                 "units.tsv")
cohort_lines <- readme_block_with(blocks, function(h) identical(h, "name\tsamples"),
                                  "cohort.tsv")
readme_samples <- file.path(work, "readme-samples.tsv")
readme_units <- file.path(work, "readme-units.tsv")
readme_cohort <- file.path(work, "readme-cohort.tsv")
writeLines(samples_lines, readme_samples)
writeLines(units_lines, readme_units)
writeLines(cohort_lines, readme_cohort)

sdf <- read.delim(readme_samples, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
udf <- read.delim(readme_units, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
cdf <- read.delim(readme_cohort, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
check(identical(names(cdf), c("name", "samples")),
      "README cohort.tsv header must be name<TAB>samples")
check(identical(cdf$name, "units"), "README cohort.tsv group name must be 'units'")
cohort_units <- trimws(strsplit(cdf$samples[[1]], ",", fixed = TRUE)[[1]])
check(identical(cohort_units, udf$unit_key),
      "README cohort.tsv samples must list every README unit_key in order")
check(setequal(unique(udf$sample_name), sdf$sample_name),
      "README units.tsv sample_name values must match samples.tsv")
check(identical(sdf$sample_name, c("A", "B", "C", "D", "E", "F", "G", "H")),
      "README samples example should be the shipped A-H sheet")
check(length(unique(udf$unit_key)) == nrow(udf),
      "README units.tsv has duplicate unit_key")

default_model <- "~jointly_handled + treatment_1 * treatment_2"
mm <- model_full_rank_check(readme_samples, default_model)
check(mm$rows == nrow(sdf) && mm$cols == 5,
      "README default design matrix shape unexpected")
check(mm$rank == mm$cols,
      paste0("README samples example is rank deficient for the default design: rank ",
             mm$rank, " < ", mm$cols, "; zero columns: ",
             paste(mm$zero, collapse = ", ")))
check(length(mm$zero) == 0,
      paste("README default design has zero column(s):", paste(mm$zero, collapse = ", ")))
combos <- table(mm$data$treatment_1, mm$data$treatment_2)
check(nrow(combos) == 2 && ncol(combos) == 2 && all(combos >= 2),
      "README samples example must replicate all four treatment_1 x treatment_2 combinations")

# Negative control: the former 4-sample A-D sheet is rank deficient (zero
# interaction column); the default-design guard must reject it.
old_min <- file.path(work, "old-minimal-samples.tsv")
writeLines(c("sample_name\ttreatment_1\ttreatment_2\tjointly_handled",
             "A\tuntreated\tuntreated\t1",
             "B\tuntreated\ttreated\t1",
             "C\ttreated\tuntreated\t1",
             "D\ttreated\tuntreated\t2"), old_min)
old_mm <- model_full_rank_check(old_min, default_model)
check(old_mm$rank < old_mm$cols &&
        "treatment_1treated:treatment_2treated" %in% old_mm$zero,
      "default-design guard failed to reject the former A-D example sheet")

# Execute the actual deseq2-init.R against the documented README sheets.
readme_counts <- write_units_counts(udf, file.path(work, "readme-counts.tsv"))
d_readme <- run_init("", readme_samples, "readme", counts = readme_counts)
check(d_readme$status == 0,
      paste("README example deseq2-init failed:", paste(d_readme$output, collapse = "\n")))
check(file.exists(d_readme$rds) && file.info(d_readme$rds)$size > 0,
      "README example RDS missing/empty")
check(file.exists(d_readme$norm) && file.info(d_readme$norm)$size > 0,
      "README example normcounts missing/empty")
norm_readme <- read.delim(d_readme$norm, check.names = FALSE)
check(ncol(norm_readme) == 1 + length(sdf$sample_name),
      "README example normcounts sample columns wrong")
check(any(grepl("^INIT design=~jointly_handled \\+ treatment_1 \\* treatment_2",
                d_readme$trace)),
      "README example deseq2-init did not use the default interaction design")

# Negative control through deseq2-init.R + stub checkFullRank: old A-D sheet
# with its own counts fails closed (rank-deficient, zero interaction column).
old_units <- udf[udf$unit_key %in% c("A-lane1", "A-lane2", "B-lane1", "C-lane1", "D-lane1"), , drop = FALSE]
old_counts <- write_units_counts(old_units, file.path(work, "old-min-counts.tsv"))
d_old <- run_init("", old_min, "readme-old-min", counts = old_counts)
check(d_old$status != 0, "deseq2-init accepted the rank-deficient old A-D example")
check(!file.exists(d_old$rds) && !file.exists(d_old$norm),
      "deseq2-init left outputs after full-rank rejection")
check(grepl("not full rank", log_text(d_old), fixed = TRUE),
      paste("old A-D example did not fail with a full-rank error:", log_text(d_old)))
check(grepl("treatment_1treated:treatment_2treated", log_text(d_old), fixed = TRUE),
      paste("old A-D full-rank error did not name the zero interaction column:", log_text(d_old)))

# Negative control through deseq2-init.R: the former quickstart
# `-t deseq2 --samples first:2` cohort (A-lane1, A-lane2 -> column A) against
# the full default A-H samples_file fails closed on coverage.
first2_units <- udf[udf$unit_key %in% c("A-lane1", "A-lane2"), , drop = FALSE]
first2_counts <- write_units_counts(first2_units, file.path(work, "first2-counts.tsv"))
d_first2 <- run_init("", samples_default, "readme-first2", counts = first2_counts)
check(d_first2$status != 0, "deseq2-init accepted the former first:2 quickstart cohort")
check(!file.exists(d_first2$rds) && !file.exists(d_first2$norm),
      "deseq2-init left outputs after first:2 coverage failure")
check(grepl("missing in count matrix: [B, C, D, E, F, G, H]", log_text(d_first2), fixed = TRUE),
      paste("first:2 coverage error unexpected:", log_text(d_first2)))

# Negative control through deseq2-init.R: the former 3-unit cohort example
# (A-lane1, A-lane2, B-lane1 -> columns A, B) against the README A-H sheet
# fails closed with missing C..H.
cohort3_units <- udf[udf$unit_key %in% c("A-lane1", "A-lane2", "B-lane1"), , drop = FALSE]
cohort3_counts <- write_units_counts(cohort3_units, file.path(work, "cohort3-counts.tsv"))
d_cohort3 <- run_init("", readme_samples, "readme-cohort3", counts = cohort3_counts)
check(d_cohort3$status != 0, "deseq2-init accepted the former 3-unit cohort example")
check(!file.exists(d_cohort3$rds) && !file.exists(d_cohort3$norm),
      "deseq2-init left outputs after cohort coverage failure")
check(grepl("missing in count matrix: [C, D, E, F, G, H]", log_text(d_cohort3), fixed = TRUE),
      paste("former 3-unit cohort coverage error unexpected:", log_text(d_cohort3)))

# Confounded-batch counterexample: 8 samples (two per treatment_1 x
# treatment_2 combination) are still rank deficient when jointly_handled is
# confounded with treatment_1 (no all-zero column, but duplicate columns).
confounded <- file.path(work, "confounded-samples.tsv")
writeLines(c("sample_name\ttreatment_1\ttreatment_2\tjointly_handled",
             "S1\tuntreated\tuntreated\t1",
             "S2\tuntreated\tuntreated\t1",
             "S3\tuntreated\ttreated\t1",
             "S4\tuntreated\ttreated\t1",
             "S5\ttreated\tuntreated\t2",
             "S6\ttreated\tuntreated\t2",
             "S7\ttreated\ttreated\t2",
             "S8\ttreated\ttreated\t2"), confounded)
conf_mm <- model_full_rank_check(confounded, default_model)
check(conf_mm$rows == 8 && conf_mm$cols == 5 && conf_mm$rank == 4,
      paste0("confounded-batch counterexample should be 8 samples / 5 columns / rank 4, got ",
             conf_mm$rows, "/", conf_mm$cols, "/", conf_mm$rank))
check(length(conf_mm$zero) == 0,
      "confounded-batch counterexample should have no all-zero columns")
check(identical(as.numeric(conf_mm$X[, "jointly_handled2"]),
                as.numeric(conf_mm$X[, "treatment_1treated"])),
      "confounded counterexample should make jointly_handled2 == treatment_1treated")
combos_conf <- table(conf_mm$data$treatment_1, conf_mm$data$treatment_2)
check(nrow(combos_conf) == 2 && ncol(combos_conf) == 2 && all(combos_conf >= 2),
      "confounded counterexample should still replicate all four treatment combinations")

# Actual deseq2-init.R rejects the confounded sheet via stub checkFullRank.
conf_counts <- write_counts_for_samples(conf_mm$data$sample_name,
                                        file.path(work, "confounded-counts.tsv"))
d_conf <- run_init("", confounded, "readme-confounded", counts = conf_counts)
check(d_conf$status != 0,
      "deseq2-init accepted the replicated but confounded 8-sample sheet")
check(!file.exists(d_conf$rds) && !file.exists(d_conf$norm),
      "deseq2-init left outputs after confounded-batch rejection")
check(grepl("not full rank", log_text(d_conf), fixed = TRUE),
      paste("confounded sheet did not fail with a full-rank error:", log_text(d_conf)))
check(grepl("rank 4 < 5", log_text(d_conf), fixed = TRUE),
      paste("confounded sheet full-rank error did not report rank 4 < 5:", log_text(d_conf)))

cat("==> design preflight script (scripts/check-design.R)\n")
run_design <- function(args, tag) {
  res <- run_r(file.path(root, "scripts", "check-design.R"), args,
               trace = file.path(work, paste0("design-", tag, ".trace")))
  res$text <- paste(res$output, collapse = "\n")
  res
}
d_ok <- run_design(c(readme_samples), "readme")
check(d_ok$status == 0, paste("check-design.R rejected README sheet:", d_ok$text))
check(grepl("samples: 8 model columns: 5 rank: 5", d_ok$text, fixed = TRUE) &&
        grepl("full rank: yes", d_ok$text, fixed = TRUE),
      paste("check-design.R README output unexpected:", d_ok$text))
d_conf_script <- run_design(c(confounded), "confounded")
check(d_conf_script$status != 0, "check-design.R accepted the confounded batch sheet")
check(grepl("full rank: NO", d_conf_script$text, fixed = TRUE) &&
        grepl("samples: 8 model columns: 5 rank: 4", d_conf_script$text, fixed = TRUE) &&
        grepl("jointly_handled2 == treatment_1treated", d_conf_script$text, fixed = TRUE),
      paste("check-design.R confounded diagnostics unexpected:", d_conf_script$text))
d_old_script <- run_design(c(old_min), "old-min")
check(d_old_script$status != 0, "check-design.R accepted the old A-D sheet")
check(grepl("treatment_1treated:treatment_2treated", d_old_script$text, fixed = TRUE),
      paste("check-design.R old A-D diagnostics unexpected:", d_old_script$text))
d_custom <- run_design(c(old_min, "~ treatment_1 + treatment_2"), "custom-ok")
check(d_custom$status == 0,
      paste("check-design.R rejected full-rank custom model:", d_custom$text))

# Preflight must be as strict as deseq2-init.R for malformed list arguments:
# a trailing comma yields an explicit empty entry (strsplit() would silently
# drop it) and duplicate vofs are rejected, matching split_csv/anyDuplicated.
d_trailing <- run_design(c(readme_samples, "", "treatment_1,treatment_2,",
                           "untreated,untreated", "jointly_handled"),
                         "trailing-comma")
check(d_trailing$status != 0,
      "check-design.R accepted a trailing comma in diffexp_variables (desync with deseq2-init.R)")
check(grepl("contains an empty entry", d_trailing$text, fixed = TRUE),
      paste("trailing-comma rejection message unexpected:", d_trailing$text))
d_trailing_batch <- run_design(c(readme_samples, "", "treatment_1,treatment_2",
                                 "untreated,untreated", "jointly_handled,"),
                               "trailing-comma-batch")
check(d_trailing_batch$status != 0,
      "check-design.R accepted a trailing comma in diffexp_batch_effects")
d_dup_vof <- run_design(c(readme_samples, "", "treatment_1,treatment_1",
                          "untreated,untreated", ""),
                        "duplicate-vofs")
check(d_dup_vof$status != 0,
      "check-design.R accepted duplicate diffexp_variables (desync with deseq2-init.R)")
check(grepl("contains duplicate entries", d_dup_vof$text, fixed = TRUE),
      paste("duplicate-vofs rejection message unexpected:", d_dup_vof$text))

# Rank-revealing diagnostics: the non-identically-collinear counterexample
# (2 replicates per combination, jointly_handled=2 only in untreated/
# untreated -> jointly_handled2 = 1 - treatment_1 - treatment_2 + interaction)
# exits 1 and names the dependent model column even though no two columns
# are identical.
nonident_collinear <- file.path(work, "nonident-collinear-samples.tsv")
writeLines(c("sample_name\ttreatment_1\ttreatment_2\tjointly_handled",
             "S1\tuntreated\tuntreated\t2",
             "S2\tuntreated\tuntreated\t2",
             "S3\tuntreated\ttreated\t1",
             "S4\tuntreated\ttreated\t1",
             "S5\ttreated\tuntreated\t1",
             "S6\ttreated\tuntreated\t1",
             "S7\ttreated\ttreated\t1",
             "S8\ttreated\ttreated\t1"), nonident_collinear)
d_nonident <- run_design(c(nonident_collinear), "nonident-collinear")
check(d_nonident$status != 0,
      "check-design.R accepted the non-identically-collinear sheet")
check(grepl("full rank: NO", d_nonident$text, fixed = TRUE) &&
        grepl("samples: 8 model columns: 5 rank: 4", d_nonident$text, fixed = TRUE),
      paste("non-identical collinear verdict/counters unexpected:", d_nonident$text))
check(!grepl("identical/collinear columns:", d_nonident$text, fixed = TRUE) ||
        !grepl("==", d_nonident$text, fixed = TRUE),
      "non-identical collinear sheet unexpectedly reported identical column pairs")
check(grepl("linearly dependent columns (dropped by the rank-revealing pivot): treatment_1treated:treatment_2treated",
            d_nonident$text, fixed = TRUE),
      paste("rank-revealing diagnostic did not name the dependent column:", d_nonident$text))

cat("==> deseq2.R contrasts (default / alt / multi-contrast / string-form)\n")
r_def <- run_contrast(d_def$rds, "treatment_1", "c-def")
check(r_def$status == 0, paste("default contrast failed:", log_text(r_def)))
check(any(grepl("contrast=treatment_1\\|treated\\|untreated", r_def$trace)), "default contrast trace wrong")
tab_def <- read_contrast(r_def$tab)
check(nrow(tab_def) == 30 && ncol(tab_def) == 6 &&
        identical(colnames(tab_def), c("gene","baseMean","log2FoldChange","lfcSE","pvalue","padj")),
      "default contrast table shape/columns wrong")
check(file.exists(r_def$ma) && file.info(r_def$ma)$size > 0, "MA plot svg missing")

r_alt <- run_contrast(d_alt$rds, "treatment_1", "c-alt")
check(r_alt$status == 0, paste("alt contrast failed:", log_text(r_alt)))
tab_alt <- read_contrast(r_alt$tab)
m <- merge(tab_def, tab_alt, by = "gene", suffixes = c(".def", ".alt"))
diff_lfc <- abs(m$log2FoldChange.def - m$log2FoldChange.alt)
check(max(diff_lfc, na.rm = TRUE) > 1, "alt samplesheet produced identical LFCs")
check(sum(sign(m$log2FoldChange.def) != sign(m$log2FoldChange.alt), na.rm = TRUE) > 0,
      "alt samplesheet produced no LFC sign flips")

# custom model reaches downstream deseq2.R via the saved dds
r_add <- run_contrast(d_add$rds, "treatment_1", "c-add")
check(r_add$status == 0, paste("additive contrast failed:", log_text(r_add)))
check(any(grepl("RESULTS design=~jointly_handled \\+ treatment_1 \\+ treatment_2", r_add$trace)),
      "downstream deseq2.R lost custom design")
tab_add <- read_contrast(r_add$tab)
check(nrow(tab_add) == 30, "additive contrast table rows wrong")

# multi-contrast list indexing by contrast id
multi_args <- list(cvars = "treatment_1,treatment_2", clevels = "treated,treated",
                   contrasts = "treatment_1,treatment_2")
r_m1 <- run_contrast(d_def$rds, "treatment_1", "c-m1", cvars = multi_args$cvars,
                     clevels = multi_args$clevels, contrasts = multi_args$contrasts)
r_m2 <- run_contrast(d_def$rds, "treatment_2", "c-m2", cvars = multi_args$cvars,
                     clevels = multi_args$clevels, contrasts = multi_args$contrasts)
check(r_m1$status == 0 && r_m2$status == 0,
      paste("multi-contrast failed:", log_text(r_m1), log_text(r_m2)))
check(any(grepl("contrast=treatment_2\\|treated\\|untreated", r_m2$trace)),
      "multi-contrast treatment_2 received wrong contrast")
check(any(grepl("contrast=treatment_1\\|treated\\|untreated", r_m1$trace)),
      "multi-contrast treatment_1 received wrong contrast")
tm1 <- read_contrast(r_m1$tab); tm2 <- read_contrast(r_m2$tab)
check(max(abs(tm1$log2FoldChange - tm2$log2FoldChange)) > 0.01,
      "multi-contrast outputs identical")

# string-form contrast expression
r_str <- run_contrast(d_def$rds, "treatment_1", "c-str",
                      cexprs = "c('treatment_1','treated','untreated')")
check(r_str$status == 0, paste("string-form contrast failed:", log_text(r_str)))
tab_str <- read_contrast(r_str$tab)
check(max(abs(tab_str$log2FoldChange - tab_def$log2FoldChange)) < 1e-9,
      "string-form contrast differs from equivalent list-form contrast")

# multi-contrast string-form + trailing empty list-form entry:
# treatment_1 is string-form, treatment_2 is list-form ("expr;").
mix_exprs <- "c('treatment_1','treated','untreated');"
r_mix1 <- run_contrast(d_def$rds, "treatment_1", "c-mix",
                       cvars = multi_args$cvars, clevels = multi_args$clevels,
                       contrasts = multi_args$contrasts, cexprs = mix_exprs)
r_mix2 <- run_contrast(d_def$rds, "treatment_2", "c-mix",
                       cvars = multi_args$cvars, clevels = multi_args$clevels,
                       contrasts = multi_args$contrasts, cexprs = mix_exprs)
check(r_mix1$status == 0 && r_mix2$status == 0,
      paste("mixed string/trailing-empty multi-contrast failed:", log_text(r_mix1), log_text(r_mix2)))
check(any(grepl("contrast=treatment_1\\|treated\\|untreated", r_mix1$trace)),
      "mixed contrast treatment_1 wrong")
check(any(grepl("contrast=treatment_2\\|treated\\|untreated", r_mix2$trace)),
      "mixed contrast treatment_2 (trailing empty entry) wrong")
tab_mix1 <- read_contrast(r_mix1$tab); tab_mix2 <- read_contrast(r_mix2$tab)
check(max(abs(tab_mix1$log2FoldChange - tab_def$log2FoldChange)) < 1e-9,
      "mixed string-form first contrast differs from list-form")
check(max(abs(tab_mix2$log2FoldChange - tm2$log2FoldChange)) < 1e-9,
      "mixed trailing-empty second contrast differs from list-form")

# leading empty + second string-form (list-form first, string second)
lead_exprs <- ";c('treatment_2','treated','untreated')"
r_lead1 <- run_contrast(d_def$rds, "treatment_1", "c-lead",
                        cvars = multi_args$cvars, clevels = multi_args$clevels,
                        contrasts = multi_args$contrasts, cexprs = lead_exprs)
r_lead2 <- run_contrast(d_def$rds, "treatment_2", "c-lead",
                        cvars = multi_args$cvars, clevels = multi_args$clevels,
                        contrasts = multi_args$contrasts, cexprs = lead_exprs)
check(r_lead1$status == 0 && r_lead2$status == 0,
      paste("leading-empty mixed contrast failed:", log_text(r_lead1), log_text(r_lead2)))
check(any(grepl("contrast=treatment_1\\|treated\\|untreated", r_lead1$trace)),
      "leading-empty first contrast wrong")
check(any(grepl("contrast=treatment_2\\|treated\\|untreated", r_lead2$trace)),
      "leading-empty second contrast wrong")

# bad contrast configurations fail closed
r_bad1 <- run_contrast(d_def$rds, "nope", "c-bad1")
check(r_bad1$status != 0, "unknown contrast id accepted")
r_bad2 <- run_contrast(d_def$rds, "treatment_1", "c-bad2",
                       cvars = "treatment_1,treatment_2", contrasts = "treatment_1")
check(r_bad2$status != 0, "contrast_variables length mismatch accepted")
r_bad3 <- run_contrast(d_def$rds, "treatment_1", "c-bad3",
                       cexprs = "c('treatment_1'", contrasts = "treatment_1")
check(r_bad3$status != 0, "malformed contrast_exprs accepted")
r_bad4 <- run_contrast(d_def$rds, "treatment_1", "c-bad4",
                       cexprs = "c('a','b','c')", contrasts = "treatment_1")
# expression result with wrong variable should fail in stub results
check(r_bad4$status != 0, "invalid string-form contrast accepted")
r_bad5 <- run_contrast(d_def$rds, "treatment_1", "c-bad5",
                       cvars = multi_args$cvars, clevels = multi_args$clevels,
                       contrasts = multi_args$contrasts,
                       cexprs = "c('treatment_1','treated','untreated');;")
check(r_bad5$status != 0, "contrast_exprs entry-count mismatch accepted")

cat("==> deseq2.R CSV list validation (trailing/leading/internal commas)\n")
contrast_csv_cases <- list(
  list(tag = "vofs-trailing", args = list(vofs = "treatment_1,treatment_2,")),
  list(tag = "vofs-leading", args = list(vofs = ",treatment_1,treatment_2")),
  list(tag = "vofs-internal", args = list(vofs = "treatment_1,,treatment_2")),
  list(tag = "base-trailing", args = list(base_levels = "untreated,untreated,")),
  list(tag = "base-leading", args = list(base_levels = ",untreated,untreated")),
  list(tag = "base-internal", args = list(base_levels = "untreated,,untreated")),
  list(tag = "cvars-trailing", args = list(cvars = "treatment_1,")),
  list(tag = "cvars-leading", args = list(cvars = ",treatment_1")),
  list(tag = "cvars-internal", args = list(cvars = "treatment_1,,treatment_2")),
  list(tag = "clevels-trailing", args = list(clevels = "treated,")),
  list(tag = "clevels-leading", args = list(clevels = ",treated")),
  list(tag = "clevels-internal", args = list(clevels = "treated,,treated")),
  list(tag = "contrasts-trailing", args = list(contrasts = "treatment_1,")),
  list(tag = "contrasts-leading", args = list(contrasts = ",treatment_1")),
  list(tag = "contrasts-internal", args = list(contrasts = "treatment_1,,treatment_2"))
)
for (case in contrast_csv_cases) {
  r <- do.call(
    run_contrast,
    c(list(rds = d_def$rds, contrast_id = "treatment_1",
           tag = paste0("ccsv-", case$tag)), case$args)
  )
  check(r$status != 0, paste("deseq2 CSV list with empty entry accepted:", case$tag))
  check(!file.exists(r$tab) && !file.exists(r$ma),
        paste("outputs left after rejected contrast CSV list:", case$tag))
  check(grepl("contains an empty entry", log_text(r), fixed = TRUE),
        paste("missing empty-entry error for deseq2:", case$tag))
}

# contrast variable not in custom design
d_omit <- run_init("~ jointly_handled + treatment_1", samples_default, "omit")
check(d_omit$status == 0, paste("single-variable design init failed:", paste(d_omit$output, collapse = "\n")))
r_ok1 <- run_contrast(d_omit$rds, "treatment_1", "c-omit-ok")
check(r_ok1$status == 0, paste("contrast for modeled variable failed:", paste(r_ok1$output, collapse = "\n")))
r_omit <- run_contrast(d_omit$rds, "treatment_2", "c-omit-bad",
                       contrasts = "treatment_2", cvars = "treatment_2", clevels = "treated")
check(r_omit$status != 0, "contrast variable absent from design was accepted")
check(grepl("not part of the fitted DESeq2 design", log_text(r_omit)),
      "missing-designed-variable error is not explicit")

cat("==> plot-pca.R\n")
pca_run <- function(rds, variable, tag) {
  outdir <- file.path(work, tag); dir.create(outdir, showWarnings = FALSE)
  svg <- file.path(outdir, "pca.svg"); log <- file.path(outdir, "pca.log")
  res <- run_r(file.path(root, "scripts", "plot-pca.R"), c(rds, svg, variable, log))
  res$svg <- svg; res$outdir <- outdir; res
}
p_ok <- pca_run(d_def$rds, "treatment_1", "pca-ok")
check(p_ok$status == 0, paste("plot-pca failed:", paste(p_ok$output, collapse = "\n")))
check(file.exists(p_ok$svg) && file.info(p_ok$svg)$size > 0, "PCA svg missing")
p_jh <- pca_run(d_def$rds, "jointly_handled", "pca-jh")
check(p_jh$status == 0, "PCA batch variable failed")
outdir <- file.path(work, "pca-bad"); dir.create(outdir)
stale_svg <- file.path(outdir, "pca.svg"); writeLines("stale", stale_svg)
p_bad <- pca_run(d_def$rds, "not_a_column", "pca-bad")
check(p_bad$status != 0, "PCA accepted unknown variable")
check(!file.exists(p_bad$svg), "PCA left stale/partial svg on failure")

cat("==> gene2symbol.R offline path\n")
g2s_input <- file.path(work, "g2s_in.tsv")
write.table(data.frame(gene = c("g1", "g2", "g3"), A = c(10, 20, 30), B = c(15, 25, 35)),
            g2s_input, sep = "\t", row.names = FALSE, quote = FALSE)
g2s_map <- file.path(work, "map.tsv")
write.table(data.frame(gene_id = c("g1", "g2"), symbol = c("SYN1", "")),
            g2s_map, sep = "\t", row.names = FALSE, quote = FALSE)
run_g2s <- function(inp, map, tag) {
  outdir <- file.path(work, tag); dir.create(outdir, showWarnings = FALSE)
  out <- file.path(outdir, "out.tsv"); log <- file.path(outdir, "log.txt")
  res <- run_r(file.path(root, "scripts", "gene2symbol.R"), c(inp, out, "hsapiens", log, map))
  res$out <- out; res$log <- log; res
}
g_ok <- run_g2s(g2s_input, g2s_map, "g2s-ok")
check(g_ok$status == 0, paste("gene2symbol offline failed:", paste(g_ok$output, collapse = "\n")))
g_tab <- read.delim(g_ok$out, check.names = FALSE)
check(nrow(g_tab) == 2, "gene2symbol row count wrong")
check("SYN1" %in% g_tab$gene && "g2" %in% g_tab$gene, "symbol mapping/fallback wrong")
check(g_tab$A[g_tab$gene == "SYN1"] == 10 && g_tab$B[g_tab$gene == "g2"] == 25,
      "count values not preserved through annotation")
check(!("g3" %in% g_tab$gene), "unmapped gene id should be dropped")
# committed synthetic fixture map
g_fix <- run_g2s(g2s_input, file.path(root, "test", "fixtures", "reference", "gene_symbol_map.tsv"), "g2s-fix")
check(g_fix$status == 0, "gene2symbol fixture map failed")
g_ftab <- read.delim(g_fix$out, check.names = FALSE)
check(all(c("SYN1", "SYN2", "SYN3") %in% g_ftab$gene), "fixture symbol map not applied")
# failure branches
bad_maps <- list(
  missing = file.path(work, "no_map.tsv"),
  dup = file.path(work, "dup_map.tsv"),
  col = file.path(work, "badcol_map.tsv"),
  emptyid = file.path(work, "emptyid_map.tsv")
)
write.table(data.frame(gene_id = c("g1", "g1"), symbol = c("A", "B")), bad_maps$dup,
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene = c("g1"), symbol = c("A")), bad_maps$col,
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene_id = c("", "g1"), symbol = c("A", "B")), bad_maps$emptyid,
            sep = "\t", row.names = FALSE, quote = FALSE)
for (nm in names(bad_maps)) {
  r <- run_g2s(g2s_input, bad_maps[[nm]], paste0("g2s-", nm))
  check(r$status != 0, paste("gene2symbol accepted bad map:", nm))
  check(!file.exists(r$out), paste("gene2symbol left output after bad map:", nm))
}
r_noin <- run_g2s(file.path(work, "nope.tsv"), g2s_map, "g2s-noin")
check(r_noin$status != 0, "gene2symbol accepted missing input")

cat("==> gene2symbol.R online branches (stub biomaRt/tidyverse)\n")
run_g2s_online <- function(tag, extra_env) {
  outdir <- file.path(work, tag); dir.create(outdir, showWarnings = FALSE)
  out <- file.path(outdir, "out.tsv"); log <- file.path(outdir, "log.txt")
  res <- run_r(file.path(root, "scripts", "gene2symbol.R"),
               c(g2s_input, out, "hsapiens", log, ""), extra_env = extra_env)
  res$out <- out; res$log <- log; res
}
b_log1 <- file.path(work, "biomart-retry.log")
o_retry <- run_g2s_online("g2s-online-retry",
                          list(STUB_BIOMART_LOG = b_log1, STUB_BIOMART_FAIL_FIRST = "1"))
check(o_retry$status == 0, paste("online gene2symbol mirror retry failed:", paste(o_retry$output, collapse = "\n")))
o_retry_tab <- read.delim(o_retry$out, check.names = FALSE)
check("ONLINE1" %in% o_retry_tab$gene && "g2" %in% o_retry_tab$gene && !("g3" %in% o_retry_tab$gene),
      "online symbol mapping/fallback wrong")
check(nrow(o_retry_tab) == 2, "online result row count wrong")
b_lines <- readLines(b_log1, warn = FALSE)
check(any(grepl("useEnsembl hsapiens_gene_ensembl useast", b_lines)) &&
        any(grepl("useEnsembl hsapiens_gene_ensembl asia", b_lines)),
      "mirror retry branch did not hop useast -> asia")
check(any(grepl("getBM hsapiens_gene_ensembl g1,g2,g3", b_lines)),
      "online getBM call missing/incorrect")

b_log2 <- file.path(work, "biomart-waf.log")
o_waf <- run_g2s_online("g2s-online-waf",
                        list(STUB_BIOMART_LOG = b_log2, STUB_BIOMART_FAIL_ALL = "1"))
check(o_waf$status == 0, paste("online gene2symbol WAF fallback failed:", paste(o_waf$output, collapse = "\n")))
o_waf_tab <- read.delim(o_waf$out, check.names = FALSE)
check(nrow(o_waf_tab) == 2 && "ONLINE1" %in% o_waf_tab$gene,
      "WAF fallback mapping wrong")
b_lines2 <- readLines(b_log2, warn = FALSE)
check(sum(grepl("^useEnsembl ", b_lines2)) == 9, "WAF exhaustion did not try 9 mirror calls")
check(any(grepl("^getBM hsapiens_gene_ensembl g1,g2,g3", b_lines2)),
      "WAF fallback does not route through getBM")

cat("==> mutation self-tests (R scripts)\n")
# Revert samples_file wiring in deseq2-init.R
mut1 <- file.path(work, "mut-init-samples.R")
txt <- readLines(file.path(root, "scripts", "deseq2-init.R"))
txt <- sub('samples_file <- args\\[\\[2\\]\\]',
           paste0('samples_file <- "', samples_default, '"'), txt)
writeLines(txt, mut1)
m1 <- run_init("", samples_alt, "mut-samples", script = mut1)
check(m1$status == 0, "mutated samples init failed unexpectedly")
m1_dds <- readRDS(m1$rds)
check(as.character(m1_dds$colData["A", "treatment_1"]) == "untreated",
      "samples_file mutation was not observable (test would not catch it)")

# Revert diffexp_model wiring in deseq2-init.R
mut2 <- file.path(work, "mut-init-model.R")
txt <- readLines(file.path(root, "scripts", "deseq2-init.R"))
txt <- sub('design_model <- args\\[\\[5\\]\\]', 'design_model <- ""', txt)
writeLines(txt, mut2)
m2 <- run_init("~ jointly_handled + treatment_1 + treatment_2", samples_default, "mut-model", script = mut2)
check(m2$status == 0, "mutated model init failed unexpectedly")
m2_design <- sub("^INIT design=", "", m2$trace[grepl("^INIT design=", m2$trace)][1])
check(norm_design(m2_design) != "~jointly_handled + treatment_1 + treatment_2",
      "diffexp_model mutation was not observable (test would not catch it)")

# Revert multi-contrast indexing in deseq2.R
mut3 <- file.path(work, "mut-deseq2-index.R")
txt <- readLines(file.path(root, "scripts", "deseq2.R"))
txt <- sub('contrast_vof <- contrast_vofs\\[\\[idx\\]\\]', 'contrast_vof <- contrast_vofs[[1]]', txt)
writeLines(txt, mut3)
m3 <- run_contrast(d_def$rds, "treatment_2", "mut-multi",
                   cvars = "treatment_1,treatment_2", clevels = "treated,treated",
                   contrasts = "treatment_1,treatment_2", script = mut3)
check(m3$status == 0, "mutated multi-contrast contrast failed unexpectedly")
check(!any(grepl("contrast=treatment_2\\|treated\\|untreated", m3$trace)),
      "multi-contrast mutation was not observable (test would not catch it)")

# Revert trailing-comma-preserving CSV parsing in deseq2-init.R
mut4 <- file.path(work, "mut-init-csv.R")
txt <- readLines(file.path(root, "scripts", "deseq2-init.R"))
txt <- sub('parts <- trimws\\(split_preserving_empty\\(value, ","\\)\\)',
           'parts <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])', txt)
writeLines(txt, mut4)
m4 <- run_init_csv("treatment_1,treatment_2,", "untreated,untreated",
                   "jointly_handled", "mut-csv", script = mut4)
check(m4$status == 0,
      "naive CSV mutation did not accept trailing comma (test would not catch it)")

cat("r_stub_checks PASS\n")
