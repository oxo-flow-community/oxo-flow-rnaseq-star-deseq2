#!/usr/bin/env Rscript
# Real DESeq2/ashr numeric checks (skipped by r_checks.sh when DESeq2 is not
# installed). Deterministic 200-gene x 8-sample count matrix; asserts that:
# - default design is the upstream interaction model;
# - a custom diffexp_model changes the fitted design and numeric results;
# - overriding samples_file changes numeric contrast results (LFC/padj);
# - multi-contrast list config resolves each contrast id correctly and
#   yields distinct numeric tables;
# - string-form contrast expression matches the equivalent list-form;
# - PCA consumes both default and custom-model RDS outputs and rejects
#   unknown variables.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: deseq2_numeric_checks.R <repo_root>")
root <- normalizePath(args[[1]])
for (pkg in c("DESeq2", "ashr", "stringr", "cli")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("SKIP: package not installed: ", pkg, "\n", sep = "")
    quit(status = 0)
  }
}
work <- tempfile("oxo-r-numeric-")
dir.create(work)
on.exit(unlink(work, recursive = TRUE), add = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")

check <- function(cond, msg) {
  if (!isTRUE(cond)) {
    cat("FAIL: ", msg, "\n", sep = "", file = stderr())
    quit(status = 1)
  }
}

samples_default <- file.path(root, "config", "samples.tsv")
samples_alt <- file.path(root, "test", "fixtures", "samples_alt.tsv")
sd <- read.table(samples_default, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
samples <- c("A", "B", "C", "D", "E", "F", "G", "H")
genes <- sprintf("g%03d", 1:200)
counts <- matrix(0L, nrow = length(genes), ncol = length(samples),
                 dimnames = list(genes, samples))
for (i in seq_along(genes)) {
  base <- 60 + (i * 17) %% 140
  noise_amp <- 0.15 + (i %% 9) * 0.12
  for (j in seq_along(samples)) {
    s <- samples[j]
    t1 <- sd$treatment_1[sd$sample_name == s]
    t2 <- sd$treatment_2[sd$sample_name == s]
    b <- sd$jointly_handled[sd$sample_name == s]
    eff <- 1
    if (i <= 60 && t1 == "treated") eff <- eff * 2.5
    if (i > 60 && i <= 120 && t1 == "treated") eff <- eff * 0.4
    if (i <= 30 && t2 == "treated") eff <- eff * 4
    if (i > 150 && t1 == "treated" && t2 == "treated") eff <- eff * 3
    if (b == 2) eff <- eff * 1.3
    u <- ((i * 97 + j * 193 + i * j * 17) %% 101) / 100
    noise <- 1 + (u - 0.5) * 2 * noise_amp
    counts[i, j] <- max(1L, as.integer(round(base * eff * noise)))
  }
}
counts_file <- file.path(work, "counts.tsv")
write.table(data.frame(gene = genes, counts, check.names = FALSE),
            counts_file, sep = "\t", row.names = FALSE, quote = FALSE)

run_r <- function(script, script_args) {
  cmd <- paste(c("cd", shQuote(work), "&&", shQuote(rscript), shQuote(script),
                 vapply(script_args, shQuote, character(1))), collapse = " ")
  out <- suppressWarnings(system2("bash", c("-c", shQuote(cmd)), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  if (is.null(st)) st <- 0
  list(status = st, output = out)
}

run_init <- function(model, samples_file, tag, threads = 1) {
  outdir <- file.path(work, tag)
  dir.create(outdir, showWarnings = FALSE)
  rds <- file.path(outdir, "all.rds")
  norm <- file.path(outdir, "normcounts.tsv")
  log <- file.path(outdir, "init.log")
  res <- run_r(file.path(root, "scripts", "deseq2-init.R"), c(
    counts_file, samples_file, rds, norm, model,
    "treatment_1,treatment_2", "untreated,untreated", "jointly_handled",
    as.character(threads), log
  ))
  res$rds <- rds; res$norm <- norm; res$log <- log; res
}

run_contrast <- function(rds, tag, contrast_id = "treatment_1",
                         contrasts = "treatment_1",
                         cvars = "treatment_1", clevels = "treated",
                         cexprs = "") {
  outdir <- file.path(work, tag)
  dir.create(outdir, showWarnings = FALSE)
  tab <- file.path(outdir, paste0(contrast_id, ".diffexp.tsv"))
  ma <- file.path(outdir, paste0(contrast_id, ".ma-plot.svg"))
  log <- file.path(outdir, paste0(contrast_id, ".log"))
  res <- run_r(file.path(root, "scripts", "deseq2.R"), c(
    rds, tab, ma, "treatment_1,treatment_2", "untreated,untreated",
    cvars, clevels, cexprs, contrasts, contrast_id, "1", log
  ))
  res$tab <- tab; res$ma <- ma; res$log <- log; res
}

log_text <- function(r) if (file.exists(r$log)) paste(readLines(r$log, warn = FALSE), collapse = "\n") else ""

cat("==> real DESeq2 init (default/alt/custom models)\n")
d_def <- run_init("", samples_default, "def")
check(d_def$status == 0, paste("default real init failed:", log_text(d_def)))
d_alt <- run_init("", samples_alt, "alt")
check(d_alt$status == 0, paste("alt real init failed:", log_text(d_alt)))
d_add <- run_init("~ jointly_handled + treatment_1 + treatment_2", samples_default, "add")
check(d_add$status == 0, paste("additive real init failed:", log_text(d_add)))
d_quoted <- run_init(
  "~ jointly_handled + factor(treatment_1, levels = c('untreated', 'treated')) + treatment_2",
  samples_default, "quoted")
check(d_quoted$status == 0, paste("quoted-formula real init failed:", log_text(d_quoted)))

library(DESeq2)
dds_def <- readRDS(d_def$rds)
dds_alt <- readRDS(d_alt$rds)
dds_add <- readRDS(d_add$rds)
dds_quoted <- readRDS(d_quoted$rds)
def_terms <- attr(terms(design(dds_def)), "term.labels")
check(all(c("jointly_handled", "treatment_1", "treatment_2", "treatment_1:treatment_2") %in% def_terms),
      paste("default design terms wrong:", paste(def_terms, collapse = ", ")))
add_terms <- attr(terms(design(dds_add)), "term.labels")
check("treatment_1:treatment_2" %in% def_terms && !("treatment_1:treatment_2" %in% add_terms),
      "custom additive model did not drop the interaction term")
check(any(grepl("treatment_1treated.treatment_2treated", resultsNames(dds_def))),
      "default interaction coefficient missing")
check(!any(grepl("treatment_1treated.treatment_2treated", resultsNames(dds_add))),
      "additive model unexpectedly has interaction coefficient")
check(any(grepl("factor.treatment_1", paste(resultsNames(dds_quoted), collapse = " "))),
      "quoted formula factor term missing")
check(as.character(colData(dds_alt)[["treatment_1"]][rownames(colData(dds_alt)) == "A"]) == "treated",
      "alt sample sheet not reflected in DESeq2 colData")
check(as.character(colData(dds_def)[["treatment_1"]][rownames(colData(dds_def)) == "A"]) == "untreated",
      "default sample sheet labels wrong")

norm_def <- read.delim(d_def$norm, check.names = FALSE)
norm_add <- read.delim(d_add$norm, check.names = FALSE)
check(nrow(norm_def) == 200 && ncol(norm_def) == 9, "real normcounts shape wrong")
check(max(abs(as.matrix(norm_def[, -1]) - as.matrix(norm_add[, -1]))) < 1e-9,
      "normalized counts should match across designs (design-independent size factors)")

cat("==> real deseq2.R results (samples_file and model effects)\n")
r_def <- run_contrast(d_def$rds, "c-def")
check(r_def$status == 0, paste("real default contrast failed:", log_text(r_def)))
r_alt <- run_contrast(d_alt$rds, "c-alt")
check(r_alt$status == 0, paste("real alt contrast failed:", log_text(r_alt)))
r_add <- run_contrast(d_add$rds, "c-add")
check(r_add$status == 0, paste("real additive contrast failed:", log_text(r_add)))
t_def <- read.delim(r_def$tab, check.names = FALSE)
t_alt <- read.delim(r_alt$tab, check.names = FALSE)
t_add <- read.delim(r_add$tab, check.names = FALSE)
for (tb in list(t_def, t_alt, t_add)) {
  check(nrow(tb) == 200 && ncol(tb) == 6, "real diffexp table shape wrong")
  check(identical(colnames(tb), c("gene","baseMean","log2FoldChange","lfcSE","pvalue","padj")),
        "real diffexp columns wrong")
}
m_alt <- merge(t_def, t_alt, by = "gene", suffixes = c(".def", ".alt"))
diff_alt <- abs(m_alt$log2FoldChange.def - m_alt$log2FoldChange.alt)
check(max(diff_alt, na.rm = TRUE) > 2, "alt samplesheet did not change numeric LFCs")
check(sum(sign(m_alt$log2FoldChange.def) != sign(m_alt$log2FoldChange.alt), na.rm = TRUE) > 50,
      "alt samplesheet produced too few LFC sign flips")
padj_alt <- abs(m_alt$padj.def - m_alt$padj.alt)
check(max(padj_alt, na.rm = TRUE) > 0.05, "alt samplesheet did not change adjusted p-values")

m_add <- merge(t_def, t_add, by = "gene", suffixes = c(".def", ".add"))
diff_add <- abs(m_add$log2FoldChange.def - m_add$log2FoldChange.add)
check(max(diff_add, na.rm = TRUE) > 0.5, "custom diffexp_model did not change numeric LFCs")
check(sum(diff_add > 0.01, na.rm = TRUE) > 50, "custom model changed too few gene LFCs")
check(max(abs(m_add$padj.def - m_add$padj.add), na.rm = TRUE) > 0.1,
      "custom model did not change adjusted p-values")

cat("==> real multi-contrast and string-form contrasts\n")
m1 <- run_contrast(d_def$rds, "c-multi", "treatment_1",
                   contrasts = "treatment_1,treatment_2",
                   cvars = "treatment_1,treatment_2", clevels = "treated,treated")
m2 <- run_contrast(d_def$rds, "c-multi", "treatment_2",
                   contrasts = "treatment_1,treatment_2",
                   cvars = "treatment_1,treatment_2", clevels = "treated,treated")
check(m1$status == 0 && m2$status == 0,
      paste("real multi-contrast failed:", log_text(m1), log_text(m2)))
tm1 <- read.delim(m1$tab, check.names = FALSE)
tm2 <- read.delim(m2$tab, check.names = FALSE)
check(max(abs(tm1$log2FoldChange - tm2$log2FoldChange)) > 0.5,
      "real multi-contrast outputs not distinct")
# genes g001..g030 carry a treatment_2 effect of 1.7x -> positive LFC in treatment_2
t2_genes <- sprintf("g%03d", 1:30)
check(median(tm2$log2FoldChange[tm2$gene %in% t2_genes], na.rm = TRUE) > 0.2,
      "treatment_2 contrast did not capture the treatment_2 effect")

r_str <- run_contrast(d_def$rds, "c-str", "treatment_1",
                      cexprs = "c('treatment_1','treated','untreated')")
check(r_str$status == 0, paste("real string-form contrast failed:", log_text(r_str)))
t_str <- read.delim(r_str$tab, check.names = FALSE)
check(max(abs(t_str$log2FoldChange - t_def$log2FoldChange), na.rm = TRUE) < 1e-6,
      "string-form contrast LFCs differ from list-form")
check(max(abs(t_str$padj - t_def$padj), na.rm = TRUE) < 1e-6,
      "string-form contrast padj values differ from list-form")

# Real executed mixed multi-contrast: first contrast string-form, second a
# trailing-empty list-form entry ("expr;" must parse as two entries).
mix_expr <- "c('treatment_1','treated','untreated');"
mm1 <- run_contrast(d_def$rds, "c-mix-real", "treatment_1",
                    contrasts = "treatment_1,treatment_2",
                    cvars = "treatment_1,treatment_2", clevels = "treated,treated",
                    cexprs = mix_expr)
mm2 <- run_contrast(d_def$rds, "c-mix-real", "treatment_2",
                    contrasts = "treatment_1,treatment_2",
                    cvars = "treatment_1,treatment_2", clevels = "treated,treated",
                    cexprs = mix_expr)
check(mm1$status == 0 && mm2$status == 0,
      paste("real mixed string/trailing-empty multi-contrast failed:",
            log_text(mm1), log_text(mm2)))
t_mix1 <- read.delim(mm1$tab, check.names = FALSE)
t_mix2 <- read.delim(mm2$tab, check.names = FALSE)
check(max(abs(t_mix1$log2FoldChange - t_def$log2FoldChange), na.rm = TRUE) < 1e-6,
      "real mixed string-form first contrast differs from list-form")
check(max(abs(t_mix2$log2FoldChange - tm2$log2FoldChange), na.rm = TRUE) < 1e-6,
      "real mixed trailing-empty second contrast differs from list-form")

cat("==> real PCA plots\n")
run_pca <- function(rds, variable, tag) {
  outdir <- file.path(work, tag); dir.create(outdir, showWarnings = FALSE)
  svg <- file.path(outdir, "pca.svg"); log <- file.path(outdir, "pca.log")
  res <- run_r(file.path(root, "scripts", "plot-pca.R"), c(rds, svg, variable, log))
  res$svg <- svg; res$log <- log; res
}
p1 <- run_pca(d_def$rds, "treatment_1", "pca-1")
check(p1$status == 0 && file.exists(p1$svg) && file.info(p1$svg)$size > 0,
      paste("real PCA failed:", log_text(p1)))
p2 <- run_pca(d_add$rds, "jointly_handled", "pca-2")
check(p2$status == 0 && file.exists(p2$svg) && file.info(p2$svg)$size > 0,
      paste("real PCA on custom-model RDS failed:", log_text(p2)))
outdir <- file.path(work, "pca-bad"); dir.create(outdir)
stale <- file.path(outdir, "pca.svg"); writeLines("stale", stale)
pbad <- run_pca(d_def$rds, "missing_variable", "pca-bad")
check(pbad$status != 0 && !file.exists(pbad$svg), "real PCA accepted unknown variable/left stale svg")

cat("deseq2_numeric_checks PASS\n")
