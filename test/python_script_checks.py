#!/usr/bin/env python3
"""Executed checks for the Python scripts (count-matrix.py, gtf2bed.py).

Uses the interpreter in $PYTHON (default: current Python). The count-matrix
checks require pandas in $PYTHON: the workflow pins pandas 2.3.2 in
envs/pandas.yaml and CI installs pandas==2.3.2, while the script's
technical-replicate collapse is also regression-tested for pandas 3
(which removed DataFrame.groupby(axis=...)). When pandas or gffutils is
unavailable the corresponding block prints SKIP; CI installs pinned
pandas==2.3.2 and gffutils==0.13 so both blocks execute.
"""
import ast
import os
import subprocess
import sys
import tempfile

from testlib import ROOT, CheckFailure, check, cleanup, read_text, run_python_checks

PYTHON = os.environ.get("PYTHON", sys.executable)
COUNT_MATRIX = os.path.join(ROOT, "scripts", "count-matrix.py")
NEW_GROUPBY = "matrix = matrix.T.groupby(level=0, sort=False).sum().T"
OLD_GROUPBY = "matrix = matrix.groupby(matrix.columns, axis=1, sort=False).sum()"


def have_module(name):
    p = subprocess.run(
        [PYTHON, "-c", "import " + name],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    return p.returncode == 0


def run_script(script, args, cwd):
    p = subprocess.run(
        [PYTHON, os.path.join(ROOT, script)] + list(args),
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    return p.returncode, p.stdout, p.stderr


def write_reads_per_gene(path, rows, header_cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    lines = [
        "N_unmapped\t10\t10\t10",
        "N_multimapping\t5\t5\t5",
        "N_noFeature\t2\t2\t2",
        "N_ambiguous\t1\t1\t1",
    ]
    for gene, vals in rows:
        lines.append("\t".join([gene] + [str(v) for v in vals]))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def check_count_matrix():
    if not have_module("pandas"):
        print("SKIP: count-matrix.py checks (pandas not installed in %s)" % PYTHON)
        return
    work = tempfile.mkdtemp(prefix="oxo-cm-")
    try:
        units = os.path.join(work, "units.tsv")
        with open(units, "w", encoding="utf-8") as fh:
            fh.write("unit_key\tsample_name\tunit_name\tfq1\tfq2\tsra\tfastp_adapters\tfastp_extra\tstrandedness\n")
            fh.write("A-lane1\tA\tlane1\t\t\t\t\t\tyes\n")
            fh.write("A-lane2\tA\tlane2\t\t\t\t\t\tyes\n")
            fh.write("B-lane1\tB\tlane1\t\t\t\t\t\tnone\n")
            fh.write("C-lane1\tC\tlane1\t\t\t\t\t\treverse\n")
            fh.write("D-lane1\tD\tlane1\t\t\t\t\t\t\n")

        tabs = []
        specs = {
            "A-lane1": [("g1", [10, 11, 12]), ("g2", [1, 2, 3])],
            "A-lane2": [("g1", [20, 21, 22]), ("g2", [5, 6, 7])],
            "B-lane1": [("g1", [30, 31, 32]), ("g2", [9, 10, 11])],
            "C-lane1": [("g1", [40, 41, 42]), ("g2", [13, 14, 15])],
            "D-lane1": [("g1", [50, 51, 52]), ("g2", [17, 18, 19])],
        }
        for unit, rows in specs.items():
            p = os.path.join(work, "star", unit, "ReadsPerGene.out.tab")
            write_reads_per_gene(p, rows)
            tabs.append(p)
        # Feed A-lane1 and A-lane2 non-adjacently so collapse must preserve
        # first-seen sample order (A, B, C, D), not just merge neighbours.
        tabs = [tabs[0], tabs[2], tabs[1], tabs[3], tabs[4]]

        out = os.path.join(work, "all.tsv")
        log = os.path.join(work, "logs", "count.log")
        rc, so, se = run_script("scripts/count-matrix.py", [units, out] + tabs + [log], work)
        check(rc == 0, "count-matrix.py success run failed: " + read_text(log))
        rows = [ln.split("\t") for ln in read_text(out).splitlines()]
        check(rows[0] == ["gene", "A", "B", "C", "D"],
              "count matrix header wrong: {}".format(rows[0]))
        got = {r[0]: [int(x) for x in r[1:]] for r in rows[1:]}
        # A: yes -> STAR column 3 (read-1 strand, 11+21=32); collapsed lanes sum
        # B: none -> unstranded column 2 (30); C: reverse -> read-2 strand (42);
        # D: blank strandedness -> unstranded (50)
        check(got["g1"] == [32, 30, 42, 50],
              "g1 counts wrong (strandedness/collapse): {}".format(got["g1"]))
        check(got["g2"] == [8, 9, 15, 17],
              "g2 counts wrong: {}".format(got["g2"]))
        check(not any(".tmp." in n for n in os.listdir(work)),
              "count-matrix.py left temp output")

        # Failure branches: every case must exit nonzero and leave no stale output.
        def expect_fail(label, unit_file, tab_list, expect_log=None):
            d = os.path.join(work, "fail-" + label)
            os.makedirs(d, exist_ok=True)
            out2 = os.path.join(d, "all.tsv")
            log2 = os.path.join(d, "logs", "count.log")
            with open(out2, "w", encoding="utf-8") as fh:
                fh.write("stale\n")
            rc2, _, _ = run_script("scripts/count-matrix.py", [unit_file, out2] + tab_list + [log2], d)
            check(rc2 != 0, "count-matrix.py accepted " + label)
            check(not os.path.exists(out2), "count-matrix.py left stale/partial output on " + label)
            if expect_log:
                check(expect_log in read_text(log2),
                      "count-matrix.py {} error lacks '{}': {}".format(label, expect_log, read_text(log2)))

        # unknown unit key
        bad_tab = os.path.join(work, "star", "Z-lane1", "ReadsPerGene.out.tab")
        write_reads_per_gene(bad_tab, [("g1", [1, 2, 3, 4])])
        expect_fail("unknown-unit", units, [tabs[0], bad_tab], "absent from units file")
        # invalid strandedness
        bad_units = os.path.join(work, "bad_strand.tsv")
        open(bad_units, "w").write(read_text(units).replace("\tyes\n", "\tweird\n", 1))
        expect_fail("bad-strandedness", bad_units, tabs[:1], "strandedness")
        # missing required column
        no_strand = os.path.join(work, "no_strand.tsv")
        lines = read_text(units).splitlines()
        open(no_strand, "w").write("\n".join("\t".join(l.split("\t")[:8]) for l in lines) + "\n")
        expect_fail("missing-column", no_strand, tabs[:1], "strandedness")
        # duplicate unit key
        dup_units = os.path.join(work, "dup.tsv")
        open(dup_units, "w").write(read_text(units) + "A-lane1\tA\tlane1\t\t\t\t\t\tyes\n")
        expect_fail("duplicate-unit", dup_units, tabs[:1], "duplicate unit keys")
        # nonnumeric count
        nn_tab = os.path.join(work, "star", "B-lane1", "ReadsPerGene_nn.tab")
        os.makedirs(os.path.dirname(nn_tab), exist_ok=True)
        open(nn_tab, "w").write("N_unmapped\t0\t0\t0\nN_multimapping\t0\t0\t0\n"
                                "N_noFeature\t0\t0\t0\nN_ambiguous\t0\t0\t0\ng1\tx\t1\t2\n")
        expect_fail("nonnumeric", units, [nn_tab], "not numeric")
        # negative count
        neg_tab = os.path.join(work, "star", "B-lane1", "ReadsPerGene_neg.tab")
        open(neg_tab, "w").write("N_unmapped\t0\t0\t0\nN_multimapping\t0\t0\t0\n"
                                 "N_noFeature\t0\t0\t0\nN_ambiguous\t0\t0\t0\ng1\t-1\t1\t2\n")
        expect_fail("negative", units, [neg_tab], "negative counts")
        # missing input
        expect_fail("missing-input", units, [os.path.join(work, "nope.tab")], "does not exist")
        # missing units file
        expect_fail("missing-units", os.path.join(work, "no_units.tsv"), tabs[:1], "does not exist")
        # empty ReadsPerGene data
        empty_tab = os.path.join(work, "star", "B-lane1", "ReadsPerGene_empty.tab")
        open(empty_tab, "w").write("\n".join(["N_unmapped\t0\t0\t0"] * 4) + "\n")
        expect_fail("empty-tab", units, [empty_tab])
    finally:
        cleanup(work)


def assert_count_matrix_no_groupby_axis(source):
    tree = ast.parse(source)
    offenders = []
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "groupby"
            and any(kw.arg == "axis" for kw in node.keywords)
        ):
            offenders.append(node.lineno)
    check(
        not offenders,
        "count-matrix.py uses groupby(axis=...), removed in pandas 3 "
        "(line(s) {})".format(offenders),
    )
    check(
        NEW_GROUPBY in source,
        "count-matrix.py must collapse technical replicates via transpose "
        "groupby (pandas 2/3 compatible)",
    )


def check_count_matrix_pandas_compat():
    src = read_text(COUNT_MATRIX)
    assert_count_matrix_no_groupby_axis(src)
    # Mutation: revert the collapse to the pre-fix pandas-2-only call. The
    # static guard must reject it on every interpreter, and on pandas >= 3
    # the reverted script itself must fail at runtime.
    check(NEW_GROUPBY in src, "mutation setup failed: transpose groupby line missing")
    old_src = src.replace(NEW_GROUPBY, OLD_GROUPBY, 1)
    check(old_src != src, "mutation setup failed: old groupby replacement")
    try:
        assert_count_matrix_no_groupby_axis(old_src)
    except CheckFailure:
        pass
    else:
        raise CheckFailure("pandas-3 groupby-axis guard missed reverted old logic")
    if not have_module("pandas"):
        return
    work = tempfile.mkdtemp(prefix="oxo-cm-pandas3-")
    try:
        units = os.path.join(work, "units.tsv")
        with open(units, "w", encoding="utf-8") as fh:
            fh.write(
                "unit_key\tsample_name\tunit_name\tfq1\tfq2\tsra\t"
                "fastp_adapters\tfastp_extra\tstrandedness\n"
            )
            fh.write("A-lane1\tA\tlane1\t\t\t\t\t\tyes\n")
        tab = os.path.join(work, "star", "A-lane1", "ReadsPerGene.out.tab")
        write_reads_per_gene(tab, [("g1", [10, 11, 12])])
        old_script = os.path.join(work, "count-matrix-old.py")
        with open(old_script, "w", encoding="utf-8") as fh:
            fh.write(old_src)
        out = os.path.join(work, "all.tsv")
        log = os.path.join(work, "logs", "count.log")
        p = subprocess.run(
            [PYTHON, old_script, units, out, tab, log],
            cwd=work,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        ver = subprocess.run(
            [PYTHON, "-c", "import pandas as pd; print(pd.__version__)"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        check(ver.returncode == 0, "could not query pandas version: " + ver.stderr)
        major = int(ver.stdout.strip().split(".")[0])
        if major >= 3:
            check(
                p.returncode != 0,
                "pre-fix groupby(axis=1) unexpectedly succeeded under pandas "
                + ver.stdout.strip(),
            )
            log_text = read_text(log) if os.path.exists(log) else ""
            check(
                "axis" in log_text or "axis" in p.stderr,
                "pandas 3 old-logic failure did not report the axis argument: "
                + log_text[-500:]
                + p.stderr[-500:],
            )
        else:
            check(
                p.returncode == 0,
                "pre-fix groupby(axis=1) failed under pandas {} (mutation setup "
                "unexpected): {}".format(ver.stdout.strip(), p.stderr[-500:]),
            )
    finally:
        cleanup(work)


def check_gtf2bed():
    if not have_module("gffutils"):
        print("SKIP: gtf2bed.py checks (gffutils not installed in %s)" % PYTHON)
        return
    work = tempfile.mkdtemp(prefix="oxo-gtf2bed-")
    try:
        gtf = os.path.join(ROOT, "test", "fixtures", "reference", "genes.gtf")
        bed = os.path.join(work, "annotation.bed")
        db = os.path.join(work, "annotation.db")
        rc, so, se = run_script("scripts/gtf2bed.py", [gtf, bed, db], work)
        check(rc == 0, "gtf2bed.py failed on fixture GTF: " + se)
        lines = read_text(bed).splitlines()
        check(len(lines) == 800, "expected 800 transcript BED lines, got {}".format(len(lines)))
        neg_multi = 0
        for ln in lines:
            cols = ln.split("\t")
            check(len(cols) == 12, "BED line does not have 12 columns")
            sizes = [int(x) for x in cols[10].rstrip(",").split(",") if x]
            starts = [int(x) for x in cols[11].rstrip(",").split(",") if x]
            check(len(sizes) == len(starts) and len(sizes) >= 1, "BED blocks malformed")
            check(starts == sorted(starts), "BED block starts not ascending (negative-strand fix lost)")
            if cols[5] == "-" and len(starts) > 1:
                neg_multi += 1
        check(neg_multi > 0, "fixture should contain negative-strand multi-exon transcripts")
        check(not any(n.endswith(".tmp") or ".tmp." in n for n in os.listdir(work)),
              "gtf2bed.py left temp output")

        def expect_fail(label, gtf_in):
            d = os.path.join(work, "fail-" + label)
            os.makedirs(d, exist_ok=True)
            out_bed = os.path.join(d, "a.bed")
            out_db = os.path.join(d, "a.db")
            open(out_bed, "w").write("stale\n")
            rc2, _, _ = run_script("scripts/gtf2bed.py", [gtf_in, out_bed, out_db], d)
            check(rc2 != 0, "gtf2bed.py accepted " + label)
            check(not os.path.exists(out_bed), "gtf2bed.py left stale/partial BED on " + label)

        expect_fail("missing-gtf", os.path.join(work, "nope.gtf"))
        empty = os.path.join(work, "empty.gtf")
        open(empty, "w").close()
        expect_fail("empty-gtf", empty)
        notrans = os.path.join(work, "no_transcript.gtf")
        open(notrans, "w").write('chrA\tsynth\tgene\t1\t100\t.\t+\t.\tgene_id "gX";\n')
        expect_fail("no-transcripts", notrans)
        bad = os.path.join(work, "bad.gtf")
        open(bad, "w").write("not a gtf at all\n")
        expect_fail("malformed-gtf", bad)
    finally:
        cleanup(work)


def main():
    run_python_checks(
        [
            ("count-matrix.py numeric strandedness/collapse + fail-closed", check_count_matrix),
            ("count-matrix.py pandas 2/3 groupby compatibility + mutation", check_count_matrix_pandas_compat),
            ("gtf2bed.py fixture BED12/-strand ordering + fail-closed", check_gtf2bed),
        ]
    )


if __name__ == "__main__":
    main()
