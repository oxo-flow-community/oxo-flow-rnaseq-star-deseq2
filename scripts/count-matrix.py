#!/usr/bin/env python3
"""Build the gene count matrix from STAR ReadsPerGene.out.tab files.

Port of count-matrix.py from snakemake-workflows/rna-seq-star-deseq2
(v3.1.1). Reads each tab, picks the column for the unit's strandedness
using 0-based pandas column indices in STAR's ReadsPerGene.out.tab
(none -> 1 = STAR file column 2 unstranded; yes -> 2 = STAR file column 3
read-1 strand; reverse -> 3 = STAR file column 4 read-2 strand), names
columns by sample, collapses technical replicates (units of the same
sample) by summation, and writes results/counts/all.tsv.

Fail-closed validation: every unit key must exist in the units sheet with a
valid strandedness, every ReadsPerGene tab must exist and contain numeric
non-negative counts for the selected column, and the matrix is written to a
staging file and moved into place atomically (stale output is cleared first).

Usage: count-matrix.py <units.tsv> <output.tsv> <tab...> <log>
"""
import sys
import os

if len(sys.argv) < 4:
    print(
        "Usage: count-matrix.py <units.tsv> <output.tsv> <tab...> <log>",
        file=sys.stderr,
    )
    raise SystemExit(2)

log = sys.argv[-1]
output = sys.argv[2]
# Clear any stale declared output before validation/computation.
if os.path.exists(output):
    os.remove(output)
logdir = os.path.dirname(log)
if logdir:
    os.makedirs(logdir, exist_ok=True)
sys.stderr = open(log, "w")

import pandas as pd

units_file = sys.argv[1]
tabs = sys.argv[3:-1]


def get_column(strandedness):
    if pd.isnull(strandedness) or strandedness == "none":
        return 1  # non stranded protocol
    elif strandedness == "yes":
        return 2  # 3rd column
    elif strandedness == "reverse":
        return 3  # 4th column, usually for Illumina truseq
    else:
        raise ValueError(
            (
                "'strandedness' column should be empty or have the "
                "value 'none', 'yes' or 'reverse', instead has the "
                "value {}"
            ).format(repr(strandedness))
        )


if not tabs:
    raise ValueError("no ReadsPerGene.out.tab input files were provided")
if not os.path.isfile(units_file):
    raise FileNotFoundError("units file does not exist: {}".format(units_file))

units = pd.read_csv(units_file, sep="\t", dtype=str)
required = ["sample_name", "unit_name", "strandedness"]
missing_cols = [c for c in required if c not in units.columns]
if missing_cols:
    raise ValueError(
        "units file {} is missing required column(s): {}".format(
            units_file, ", ".join(missing_cols)
        )
    )
if units["sample_name"].isna().any() or units["unit_name"].isna().any():
    raise ValueError("units file {} has empty sample_name/unit_name".format(units_file))
# unit key convention of this port: <sample_name>-<unit_name> (matches the
# upstream results/star/{sample}-{unit}/ directory naming)
units["unit_key"] = units["sample_name"] + "-" + units["unit_name"].astype(str)
if units["unit_key"].duplicated().any():
    dup = sorted(set(units.loc[units["unit_key"].duplicated(), "unit_key"]))
    raise ValueError(
        "units file {} has duplicate unit keys: {}".format(units_file, ", ".join(dup))
    )
key_to_sample = dict(zip(units["unit_key"], units["sample_name"]))
key_to_strand = dict(zip(units["unit_key"], units["strandedness"]))

counts = []
for f in tabs:
    if not os.path.isfile(f):
        raise FileNotFoundError("ReadsPerGene input does not exist: {}".format(f))
    unit_key = os.path.basename(os.path.dirname(f))
    if unit_key not in key_to_sample:
        raise ValueError(
            "input {} has unit key '{}' absent from units file {}".format(
                f, unit_key, units_file
            )
        )
    sample = key_to_sample[unit_key]
    strandedness = key_to_strand.get(unit_key, None)
    t = pd.read_table(
        f, index_col=0, usecols=[0, get_column(strandedness)], header=None, skiprows=4
    )
    if t.empty or len(t.columns) != 1:
        raise ValueError(
            "ReadsPerGene input {} yielded no data for strandedness {!r}".format(
                f, strandedness
            )
        )
    if t.index.isna().any() or any(str(idx) == "" for idx in t.index):
        raise ValueError("ReadsPerGene input {} has an empty/NA gene id".format(f))
    if t.index.duplicated().any():
        raise ValueError("ReadsPerGene input {} has duplicate gene ids".format(f))
    col = t.iloc[:, 0]
    if not pd.api.types.is_numeric_dtype(col):
        raise ValueError(
            "ReadsPerGene input {} column for strandedness {!r} is not numeric".format(
                f, strandedness
            )
        )
    if (col < 0).any():
        raise ValueError(
            "ReadsPerGene input {} column for strandedness {!r} has negative counts".format(
                f, strandedness
            )
        )
    t.columns = [sample]
    counts.append(t)

matrix = pd.concat(counts, axis=1)
matrix.index.name = "gene"
# Collapse technical replicates. DataFrame.groupby(..., axis=1) was removed
# in pandas 3, so transpose and group the sample-label index instead; this
# is equivalent on pandas 2 and 3 and sort=False keeps first-seen order.
matrix = matrix.T.groupby(level=0, sort=False).sum().T
if matrix.empty or matrix.shape[0] == 0 or matrix.shape[1] == 0:
    raise ValueError("count matrix is empty")

outdir = os.path.dirname(os.path.abspath(output))
if outdir:
    os.makedirs(outdir, exist_ok=True)
tmp = "{}.tmp.{}".format(output, os.getpid())
try:
    matrix.to_csv(tmp, sep="\t")
    if not os.path.isfile(tmp) or os.path.getsize(tmp) == 0:
        raise ValueError("count matrix output is empty: {}".format(output))
    os.replace(tmp, output)
except Exception:
    if os.path.exists(tmp):
        os.remove(tmp)
    raise
