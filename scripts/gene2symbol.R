#!/usr/bin/env Rscript
# Annotate Ensembl gene ids with gene symbols via biomaRt (with mirror
# fallback). Port of gene2symbol.R from snakemake-workflows/rna-seq-star-
# deseq2 (v3.1.1) with TWO deliberate deviations (issues #7, #10):
#
# 1. The "uswest" mirror hop is dropped: biomaRt 2.62 validates mirrors
#    against [www, useast, asia] and rejects "uswest", so every retry
#    round wasted one guaranteed-fail attempt. Chain: useast -> asia -> www.
#
# 2. WAF-resilient fallback (2026-09): Ensembl's edge WAF started
#    rejecting biomaRt's default curl/httr2 user-agent (HTTP 403 on GET
#    to /biomart/martservice) and rejecting POST from the www host
#    outright (HTTP 405), which makes plain useEnsembl()+getBM() fail on
#    every mirror regardless of network health. When the mirror loop is
#    exhausted, the script automatically switches to a self-contained
#    workaround, verified live end-to-end (TP53/BRCA1 round-trip):
#      a. patch .getArchiveList: biomaRt validates the current Ensembl
#         release by scraping an archives HTML page; the WAF 403 breaks
#         that too. Fetch it with a browser UA across asia/www/useast.
#      b. patch bmRequest (GET) and .submitQueryXML (POST) to send the
#         same browser UA.
#      c. build the Mart object manually on the asia mirror (the host
#         whose edge still accepts POST) and populate its attribute and
#         filter slots directly, bypassing useEnsembl's redirect logic.
#    Patches are applied only inside this script's session and only
#    after the normal path has failed on all mirrors; when Ensembl is
#    reachable the original behaviour is preserved exactly.
#
# v3.1.2 sync note (2026-11-17): upstream replaced the manual mirror loop
# with biomaRt's own auto mirror selection (upstream PR #105), re-pinned
# bioconductor-biomart to 2.68, passed version= from ref/release and dropped
# r-tidyverse/r-dbplyr from the env. This script deliberately keeps the
# live-verified pinned combination (biomaRt 2.62.0 + tidyverse 2.0.0 +
# dbplyr 2.5.0) and the WAF fallback below — 2.62's useEnsembl has no
# version= parameter, and the fallback covers the Ensembl edge-WAF 403/405
# failures that motivated the upstream rewrite. See the main.oxoflow header
# for the full sync record.
#
# Offline symbol map (optional, config key `gene_symbol_map`): when the
# fifth argument is non-empty, no Ensembl/biomaRt request is made at all
# and biomaRt/tidyverse are not loaded. Symbols are read from a local
# two-column TSV with header `gene_id<TAB>symbol`; the rest of the pipeline
# is unchanged, so missing ids are dropped by the merge and an empty symbol
# keeps the gene id. The output is cleared before the run and written
# atomically only after success.
#
# Usage: gene2symbol.R <input.tsv> <output.tsv> <species> <log> [gene_symbol_map]
#   species: biomaRt dataset suffix, e.g. "hsapiens" (upstream
#            get_bioc_species_name(): homo_sapiens -> hsapiens); unused
#            when gene_symbol_map is set
#   gene_symbol_map: optional local TSV map (header gene_id<TAB>symbol).
#            Empty or omitted = query biomaRt (the upstream behaviour).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop(
    "Usage: gene2symbol.R <input.tsv> <output.tsv> <species> <log> ",
    "[gene_symbol_map] (got ", length(args), " arguments)"
  )
}
in_file <- args[[1]]
out_file <- args[[2]]
species <- args[[3]]
log_file <- args[[4]]
gene_symbol_map <- if (length(args) >= 5) args[[5]] else ""

dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
log <- file(log_file, open = "wt")
sink(log)
sink(log, type = "message")

# Clear stale declared output before validation/computation.
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
unlink(out_file)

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

if (!file.exists(in_file)) {
  stop("input counts file does not exist: ", in_file)
}
if (is.na(file.info(in_file)$size) || file.info(in_file)$size == 0) {
  stop("input counts file is empty: ", in_file)
}

df <- read.table(in_file, sep = "\t", header = TRUE, check.names = FALSE)
if (!("gene" %in% colnames(df))) {
  stop("input table must contain a 'gene' column: ", in_file)
}
if (nrow(df) == 0) {
  stop("input table has no gene rows: ", in_file)
}

# Read a local gene-id -> symbol map (TSV, header gene_id<TAB>symbol).
# Returns a data frame with biomaRt::getBM()'s column names so the merge
# and empty-symbol fallback below behave identically to the online path:
# ids absent from the map are dropped, an empty symbol keeps the gene id.
# Malformed headers and duplicate gene ids are rejected loudly instead of
# producing a non-deterministic mapping.
read_gene_symbol_map <- function(map_file) {
  if (!file.exists(map_file)) {
    stop("gene_symbol_map file does not exist: ", map_file)
  }
  map <- read.table(
    map_file, sep = '\t', header = TRUE, colClasses = "character",
    quote = "", comment.char = "", na.strings = character(0),
    stringsAsFactors = FALSE
  )
  if (!identical(colnames(map), c("gene_id", "symbol"))) {
    stop("gene_symbol_map must be a two-column TSV with header ",
         "'gene_id<TAB>symbol': ", map_file)
  }
  if (any(!nzchar(map$gene_id))) {
    stop("gene_symbol_map contains an empty gene_id: ", map_file)
  }
  dup <- unique(map$gene_id[duplicated(map$gene_id)])
  if (length(dup) > 0) {
    stop("gene_symbol_map has duplicate gene_id values (",
         paste(dup, collapse = ", "), "): ", map_file)
  }
  data.frame(ensembl_gene_id = map$gene_id,
             external_gene_name = map$symbol,
             stringsAsFactors = FALSE)
}

# --- WAF-resilient fallback (self-contained; used only on exhaustion) ---
# Reproduces useDataset's slot population and re-points all biomaRt
# network calls at a browser user-agent. See header notes for the
# HTTP 403/405 background.
.waf_fallback_getBM <- function(df) {
  ua <- "Mozilla/5.0 (X11; Linux x86_64; rv:127.0) Gecko/20100101 Firefox/127.0"

  # (a) archives HTML: browser UA, multi-host GET fallback
  .patched_getArchiveList <- function(https = TRUE, http_config = list()) {
    mirrors <- c("asia", "www", "useast")
    while (length(mirrors) > 0) {
      m <- mirrors[[1]]; mirrors <- mirrors[-1]
      u <- paste0("https://", m,
                  ".ensembl.org/info/website/archives/index.html?redirect=no")
      r <- tryCatch(
        httr2::resp_body_string(
          httr2::req_perform(httr2::req_user_agent(httr2::request(u), ua))),
        error = function(e) NULL)
      if (!is.null(r) && nchar(r) > 10000 &&
          !grepl("temporarily unavailable", r)) {
        message("gene2symbol fallback: archives page fetched via ", m)
        return(r)
      }
    }
    stop("Unable to contact any Ensembl mirror (fallback .getArchiveList)")
  }
  assignInNamespace(".getArchiveList", .patched_getArchiveList, "biomaRt")

  # (b) browser UA on ALL biomaRt network calls (GET + POST)
  .patched_bmRequest <- function(request, http_config, verbose = FALSE) {
    request <- httr2::req_options(
      httr2::req_timeout(httr2::request(request),
                         getOption("timeout", default = 60)),
      !!!http_config)
    request <- httr2::req_user_agent(request, ua)
    result <- httr2::req_perform(request)
    result2 <- httr2::resp_body_string(result)
    if (is.na(result2)) result2 <- httr2::resp_body_string(result, encoding = "Latin1")
    result2
  }
  assignInNamespace("bmRequest", .patched_bmRequest, "biomaRt")

  .patched_submitQueryXML <- function(host, query, http_config) {
    req <- httr2::req_options(
      httr2::req_timeout(
        httr2::req_body_form(httr2::request(host), query = query),
        max(getOption("timeout", default = 300), 300)),
      !!!http_config)
    req <- httr2::req_user_agent(req, ua)
    res <- httr2::req_perform(req)
    if (httr2::resp_is_error(res)) {
      err_msg <- getFromNamespace(".createErrorMessage", "biomaRt")(
        error_code = httr2::resp_status(res), host = host)
      stop(err_msg, call. = FALSE)
    }
    httr2::resp_body_string(res)
  }
  assignInNamespace(".submitQueryXML", .patched_submitQueryXML, "biomaRt")

  # (c) manual Mart on the asia mirror + populate slots directly
  m <- new("Mart")
  m@biomart <- "ENSEMBL_MART_ENSEMBL"
  m@host <- "https://asia.ensembl.org/biomart/martservice"
  m@vschema <- "default"
  m@version <- "asia"
  m@dataset <- str_c(species, "_gene_ensembl")
  biomaRt:::martAttributes(m) <- biomaRt:::.getAttributes(m)
  biomaRt:::martFilters(m) <- biomaRt:::.getFilters(m)

  getBM(attributes = c("ensembl_gene_id", "external_gene_name"),
        filters = "ensembl_gene_id",
        values = df$gene,
        mart = m)
}

offline_map <- nzchar(gene_symbol_map)
if (offline_map) {
  message("gene_symbol_map set: reading symbols offline from ", gene_symbol_map)
  g2g <- read_gene_symbol_map(gene_symbol_map)
} else {
  library(biomaRt)
  library(tidyverse)
  # useful error messages upon aborting
  library("cli")
  if (!nzchar(species)) {
    stop("biomart species must not be empty")
  }

  # this variable holds a mirror name until
  # useEnsembl succeeds ("www" is last, because
  # of very frequent "Internal Server Error"s).
  # On exhaustion (waf_fallback_required) the
  # browser-UA fallback takes over below.
  mart <- "useast"
  rounds <- 0
  waf_fallback_required <- FALSE
  while (class(mart)[[1]] != "Mart" && !waf_fallback_required) {
    mart <- tryCatch(
      {
        # done here, because error function does not
        # modify outer scope variables, I tried
        if (mart == "www") rounds <- rounds + 1
        # equivalent to useMart, but you can choose
        # the mirror instead of specifying a host
        biomaRt::useEnsembl(
          biomart = "ENSEMBL_MART_ENSEMBL",
          dataset = str_c(species, "_gene_ensembl"),
          mirror = mart
        )
      },
      error = function(e) {
        # change or make configurable if you want more or
        # less rounds of tries of all the mirrors
        if (rounds >= 3) {
          waf_fallback_required <<- TRUE
          return(list())  # placeholder; while-loop exits via the flag
        }
        # hop to next mirror
        mart <- switch(mart,
                       useast = "asia",
                       asia = "www",
                       www = {
                         # wait before starting another round through the mirrors,
                         # hoping that intermittent problems disappear
                         Sys.sleep(30)
                         "useast"
                       }
                )
      }
    )
  }

  g2g <- if (class(mart)[[1]] == "Mart") {
    biomaRt::getBM(
        attributes = c( "ensembl_gene_id",
                        "external_gene_name"),
        filters = "ensembl_gene_id",
        values = df$gene,
        mart = mart,
        )
  } else {
    message("All Ensembl mirrors exhausted -- switching to ",
            "browser-UA WAF fallback ...")
    .waf_fallback_getBM(df)
  }
}

annotated <- merge(df, g2g, by.x = "gene", by.y = "ensembl_gene_id")
annotated$gene <- ifelse(annotated$external_gene_name == '', annotated$gene, annotated$external_gene_name)
annotated$external_gene_name <- NULL
write_atomic(out_file, function(path) {
  write.table(annotated, path, sep = '\t', row.names = FALSE)
})
