#!/usr/bin/env bash
# Acceptance test for the oxo-flow-rnaseq-star-deseq2 port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
# Local: OXO=/path/to/oxo-flow PYTHON=python3 ./test/run.sh
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
"$OXO" dry-run main.oxoflow --samples first:1 > "$TMP/dryrun.txt" 2>&1
grep -Eq "would execute|To execute:" "$TMP/dryrun.txt"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > "$TMP/debug.txt" 2>&1
if grep -q '{sample}' "$TMP/debug.txt"; then
    echo "unexpanded wildcards in debug output"; exit 1
fi
if grep -q '{config\.' "$TMP/debug.txt"; then
    echo "unexpanded config placeholders in debug output"; exit 1
fi

echo "==> offline checks (fixtures, fail-closed shells, placeholder expansion)"
"$PYTHON" test/offline_checks.py "$TMP/debug.txt"

echo "PASS"
