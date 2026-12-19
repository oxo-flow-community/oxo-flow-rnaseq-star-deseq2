#!/usr/bin/env bash
# R script checks: stub-package branch tests (base R only) + optional real
# DESeq2/ashr numeric checks when those packages are available.
set -euo pipefail
cd "$(dirname "$0")/.."
RSCRIPT=${RSCRIPT:-Rscript}
if ! command -v "$RSCRIPT" >/dev/null 2>&1; then
    echo "==> R script checks: SKIP (Rscript not found)"
    exit 0
fi
echo "==> R stub-package script checks"
"$RSCRIPT" test/r_stub_checks.R "$PWD"
if "$RSCRIPT" -e 'pkgs <- c("DESeq2", "ashr", "stringr", "cli"); quit(status = if (all(vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE), logical(1)))) 0 else 1)' >/dev/null 2>&1; then
    echo "==> DESeq2/ashr numeric checks"
    "$RSCRIPT" test/deseq2_numeric_checks.R "$PWD"
else
    echo "==> DESeq2/ashr numeric checks: SKIP (real DESeq2/ashr/stringr/cli not installed)"
fi
