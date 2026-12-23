#!/usr/bin/env bash
# Acceptance test suite for the oxo-flow-rnaseq-star-deseq2 port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
# Local: OXO=/path/to/oxo-flow PYTHON=python3 RSCRIPT=Rscript ./test/run.sh
# Optional: PYTHON must have pandas (pinned 2.3.2 in envs/pandas.yaml and
# CI; count-matrix also supports pandas 3) and gffutils for the Python-script
# checks; R script stub checks run with base R only, while real DESeq2/ashr
# numeric checks run only when those packages are available (otherwise
# SKIP). Set STAR=/path/to/STAR to run the optional real tiny-profile STAR
# index check; it SKIPs when STAR is absent. CI installs all four R packages
# and STAR so neither block skips.
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}
export OXO PYTHON
export PYTHONDONTWRITEBYTECODE=1
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
"$OXO" dry-run main.oxoflow --samples first:1 > "$TMP/dryrun.txt" 2>&1
grep -Eq "would execute|To execute:" "$TMP/dryrun.txt"

echo "==> debug: expanded commands contain no literal {placeholders}"
"$OXO" debug main.oxoflow > "$TMP/debug.txt" 2>&1
# Only shell bodies are expanded commands; rule Description text may
# legitimately mention placeholder names as documentation. Use the shared
# test parser (keeps the first shell line on the marker line and does not
# truncate on blank lines or shell text shaped like "  Word: value").
PYTHONPATH=test "$PYTHON" -c 'import sys; from offline_checks import parse_debug_shells; shells = parse_debug_shells(sys.argv[1]); sys.stdout.write("\n".join(shells.values()))' \
    "$TMP/debug.txt" > "$TMP/debug-shells.txt"
if [ ! -s "$TMP/debug-shells.txt" ]; then
    echo "no expanded shell sections found in debug output"; exit 1
fi
if grep -Eq '\{(sample|variable|contrast|config\.|meta\.|input\[|input\}|output\[|output\}|threads\}|effective_threads\}|effective_memory_mb\})' "$TMP/debug-shells.txt"; then
    echo "unexpanded placeholders in expanded shells"; exit 1
fi

echo "==> offline checks (fixtures, fail-closed shells, placeholder expansion)"
"$PYTHON" test/offline_checks.py "$TMP/debug.txt"

echo "==> reference URL derivation / fail-fast / source provenance"
"$PYTHON" test/url_checks.py

echo "==> index/trim/STAR/SRA stub checks"
"$PYTHON" test/index_trim_checks.py

echo "==> RSeQC/MultiQC stub checks"
"$PYTHON" test/qc_checks.py

echo "==> config wiring, gate matrix, env pins, mutations"
"$PYTHON" test/wiring_checks.py

echo "==> tiny-fixture profile + STAR index checks"
"$PYTHON" test/tiny_fixture_checks.py

echo "==> script-field quoting/argument wiring"
"$PYTHON" test/script_wiring_checks.py

echo "==> Python script checks (count-matrix/gtf2bed)"
"$PYTHON" test/python_script_checks.py

echo "==> README example sheets/cohort/quickstart checks"
"$PYTHON" test/readme_example_checks.py

echo "==> R script checks (stub packages; real DESeq2/ashr numeric if available)"
bash test/r_checks.sh

echo "PASS"
