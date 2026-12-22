#!/usr/bin/env python3
"""Executed boundary-stub checks for RSeQC (7 rules) and MultiQC shells.

Uses expanded dry-run commands and deterministic stub tools on PATH. Covers
success paths, tool failure cleanup, stale outputs/logs, zero-junction log
gating, invalid PDF rejection, empty-output rejection, and MultiQC HTML
validation.
"""
import os
import tempfile

from testlib import (
    check,
    cleanup,
    dry_run_json,
    fail,
    plan_by_name,
    read_text,
    run_python_checks,
    run_shell,
    write_executable,
)

RSEQC_STUB = """#!/usr/bin/env python3
import os, sys
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
log = os.environ.get("STUB_RSEQC_LOG")
if log:
    open(log, "a").write(tool + " " + " ".join(args) + "\\n")
prefix = None
i = 0
while i < len(args):
    if args[i] == "-o" and i + 1 < len(args):
        prefix = args[i + 1]
        i += 2
        continue
    i += 1

def mkparent(path):
    d = os.path.dirname(os.path.abspath(path))
    if d:
        os.makedirs(d, exist_ok=True)

if os.environ.get("STUB_RSEQC_FAIL") == "1":
    sys.exit(1)
if os.environ.get("STUB_RSEQC_NO_OUTPUT") == "1":
    sys.exit(0)
if tool == "junction_annotation.py" and os.environ.get("STUB_RSEQC_ZERO_JUNCTION") == "1":
    sys.stderr.write("No splice junction found. total = 0\\n")
    sys.exit(0)
if os.environ.get("STUB_RSEQC_EMPTY") == "1":
    if prefix:
        if tool == "junction_annotation.py":
            out = prefix + ".junction.bed"
        elif tool == "junction_saturation.py":
            out = prefix + ".junctionSaturation_plot.pdf"
        elif tool == "inner_distance.py":
            out = prefix + ".inner_distance_freq.txt"
        elif tool == "read_duplication.py":
            out = prefix + ".DupRate_plot.pdf"
        elif tool == "read_GC.py":
            out = prefix + ".GC_plot.pdf"
        else:
            out = None
        if out:
            mkparent(out)
            open(out, "w").close()
    sys.exit(0)

if tool == "junction_annotation.py":
    out = prefix + ".junction.bed"
    mkparent(out)
    open(out, "w").write("chrA\\t10\\t20\\tj1\\t0\\t+\\t10\\t20\\t0,0,0\\t1\\t10,\\t0,\\n")
elif tool == "junction_saturation.py":
    out = prefix + ".junctionSaturation_plot.pdf"
    mkparent(out)
    open(out, "wb").write(b"notpdf" if os.environ.get("STUB_RSEQC_BAD_PDF") == "1" else b"%PDF-1.4\\n")
elif tool in ("read_duplication.py", "read_GC.py"):
    suffix = ".DupRate_plot.pdf" if tool == "read_duplication.py" else ".GC_plot.pdf"
    out = prefix + suffix
    mkparent(out)
    open(out, "wb").write(b"notpdf" if os.environ.get("STUB_RSEQC_BAD_PDF") == "1" else b"%PDF-1.4\\n")
elif tool == "inner_distance.py":
    out = prefix + ".inner_distance_freq.txt"
    mkparent(out)
    open(out, "w").write("0.0\\t1\\n10.0\\t2\\n")
    # RSeQC also emits the sibling distribution file beside <prefix>.
    open(prefix + ".inner_distance.txt", "w").write("side\\n")
elif tool == "bam_stat.py":
    sys.stdout.write("Total records: 100\\n")
elif tool == "infer_experiment.py":
    sys.stdout.write('Fraction of reads explained by "1++,1--,2+-,2-+": 0.9\\n')
elif tool == "read_distribution.py":
    sys.stdout.write("Total Reads: 100\\n")
else:
    sys.stderr.write("unknown tool " + tool + "\\n")
    sys.exit(2)
sys.exit(0)
"""

MULTIQC_STUB = """#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_MULTIQC_LOG")
if log:
    open(log, "a").write("multiqc " + " ".join(args) + "\\n")
if os.environ.get("STUB_MULTIQC_FAIL") == "1":
    sys.exit(1)
outdir = "results/qc"
filename = "multiqc_report"
i = 0
while i < len(args):
    if args[i] == "--outdir" and i + 1 < len(args):
        outdir = args[i + 1]; i += 2; continue
    if args[i] == "--filename" and i + 1 < len(args):
        filename = args[i + 1]; i += 2; continue
    i += 1
os.makedirs(outdir, exist_ok=True)
path = os.path.join(outdir, filename + ".html")
if os.environ.get("STUB_MULTIQC_NO_OUTPUT") == "1":
    sys.exit(0)
if os.environ.get("STUB_MULTIQC_EMPTY") == "1":
    open(path, "w").close()
elif os.environ.get("STUB_MULTIQC_BAD_HTML") == "1":
    open(path, "w").write("plain text, not html\\n")
else:
    open(path, "w").write("<!DOCTYPE html><html><body>ok</body></html>\\n")
sys.exit(0)
"""

STUB_TOOLS = [
    "junction_annotation.py",
    "junction_saturation.py",
    "bam_stat.py",
    "infer_experiment.py",
    "inner_distance.py",
    "read_distribution.py",
    "read_duplication.py",
    "read_GC.py",
]

RSEQC_RULES = [
    ("rseqc_junction_annotation", "zero-junction-log-gated", False),
    ("rseqc_junction_saturation", "pdf", True),
    ("rseqc_stat", "stdout", False),
    ("rseqc_infer", "stdout", False),
    ("rseqc_innerdis", "prefix-txt", False),
    ("rseqc_readdis", "stdout", False),
    ("rseqc_readdup", "pdf", True),
    ("rseqc_readgc", "pdf", True),
]


def make_stubdir():
    d = tempfile.mkdtemp(prefix="oxo-qc-stubs-")
    for name in STUB_TOOLS:
        write_executable(os.path.join(d, name), RSEQC_STUB)
    write_executable(os.path.join(d, "multiqc"), MULTIQC_STUB)
    return d


def find_cmd(plan, prefix):
    for name in sorted(plan):
        if name == prefix or name.startswith(prefix + "_"):
            return name, plan[name]["command"], plan[name]["outputs_expanded"]
    fail("no plan rule found for prefix " + prefix)


def check_rseqc(plan, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-rseqc-")
    try:
        for prefix, kind, is_pdf in RSEQC_RULES:
            name, cmd, outs = find_cmd(plan, prefix)

            def run_case(label, env):
                d = os.path.join(work, prefix + "-" + label)
                os.makedirs(os.path.join(d, "results", "qc", "rseqc"), exist_ok=True)
                run_env = {"TMPDIR": d}
                run_env.update(env)
                rc, so, se = run_shell(cmd, d, run_env, stubdir)
                return d, rc, so, se

            # success
            d, rc, so, se = run_case("ok", {})
            check(rc == 0, "{} success path failed: {}".format(prefix, se))
            for out in outs:
                p = os.path.join(d, out)
                check(os.path.isfile(p), "{} missing outcome {}".format(prefix, out))
                if is_pdf:
                    check(read_text(p)[:4] == "%PDF", "{} PDF magic missing".format(prefix))
                elif kind == "zero-junction-log-gated":
                    if out.endswith(".junction.bed"):
                        check(os.path.getsize(p) > 0, "junction BED unexpectedly empty")
                elif kind == "prefix-txt":
                    check(os.path.getsize(p) > 0, "inner distance output empty")
                    side = os.path.join(d, "results", "qc", "rseqc",
                                        "A-lane1.inner_distance.txt")
                    check(not os.path.exists(side),
                          "rseqc_innerdis left undeclared side output in results: " + side)
                    leftovers = [n for n in os.listdir(d) if n.startswith("rseqc_innerdis.")]
                    check(not leftovers,
                          "rseqc_innerdis scratch not cleaned: {}".format(leftovers))
                elif kind == "stdout":
                    check(os.path.getsize(p) > 0, "stdout output empty")

            # failure: rc nonzero, stale outputs (and stale zero-junction log removed)
            d = os.path.join(work, prefix + "-fail")
            os.makedirs(os.path.join(d, "results", "qc", "rseqc"), exist_ok=True)
            for out in outs:
                p = os.path.join(d, out)
                os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
                content = "No splice junction found. total = 0\n" if out.endswith(".log") else "stale\n"
                open(p, "w").write(content)
            rc, _, _ = run_shell(cmd, d, {"STUB_RSEQC_FAIL": "1"}, stubdir)
            check(rc != 0, "{} succeeded despite tool failure".format(prefix))
            for out in outs:
                p = os.path.join(d, out)
                if out.endswith(".log"):
                    if os.path.exists(p):
                        check("stale" not in read_text(p),
                              "{} kept stale log content after failure".format(prefix))
                    continue
                check(not os.path.exists(p),
                      "{} left stale/partial output {} after failure".format(prefix, out))

            if kind == "zero-junction-log-gated":
                # Zero-junction message allows an empty BED.
                d, rc, so, se = run_case("zero", {"STUB_RSEQC_ZERO_JUNCTION": "1"})
                check(rc == 0, "junction_annotation zero-junction branch failed: " + se)
                bed = os.path.join(d, "results", "qc", "rseqc", "A-lane1.junctionanno.junction.bed")
                check(os.path.isfile(bed) and os.path.getsize(bed) == 0,
                      "zero-junction branch did not materialise empty BED")
                log = os.path.join(d, "logs", "rseqc", "rseqc_junction_annotation", "A-lane1.log")
                check("No splice junction found" in read_text(log), "zero-junction log missing")
                # Missing output with no zero-junction message fails closed.
                d, rc, so, se = run_case("nooutput", {"STUB_RSEQC_NO_OUTPUT": "1"})
                check(rc != 0, "junction_annotation accepted unexplained missing output")
                check(
                    not os.path.exists(os.path.join(d, "results", "qc", "rseqc", "A-lane1.junctionanno.junction.bed")),
                    "junction_annotation left output on unexplained missing output",
                )
                # Stale zero-junction log from a prior run must not fake success.
                d = os.path.join(work, prefix + "-stalelog")
                os.makedirs(os.path.join(d, "results", "qc", "rseqc"), exist_ok=True)
                log = os.path.join(d, "logs", "rseqc", "rseqc_junction_annotation", "A-lane1.log")
                os.makedirs(os.path.dirname(log), exist_ok=True)
                open(log, "w").write("No splice junction found. total = 0\n")
                rc, _, _ = run_shell(cmd, d, {"STUB_RSEQC_NO_OUTPUT": "1"}, stubdir)
                check(rc != 0, "junction_annotation reused stale zero-junction log")
            else:
                # No output / empty output are hard failures.
                d, rc, so, se = run_case("nooutput", {"STUB_RSEQC_NO_OUTPUT": "1"})
                check(rc != 0, "{} accepted missing output".format(prefix))
                for out in outs:
                    check(not os.path.exists(os.path.join(d, out)),
                          "{} left output after missing output".format(prefix))
                d, rc, so, se = run_case("empty", {"STUB_RSEQC_EMPTY": "1"})
                check(rc != 0, "{} accepted empty output".format(prefix))
                for out in outs:
                    check(not os.path.exists(os.path.join(d, out)),
                          "{} left output after empty output".format(prefix))
                if is_pdf:
                    d, rc, so, se = run_case("badpdf", {"STUB_RSEQC_BAD_PDF": "1"})
                    check(rc != 0, "{} accepted invalid PDF".format(prefix))
                    for out in outs:
                        check(not os.path.exists(os.path.join(d, out)),
                              "{} left output after invalid PDF".format(prefix))
    finally:
        cleanup(work)


def check_multiqc(plan, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-multiqc-")
    try:
        name, cmd, outs = find_cmd(plan, "multiqc")
        report_rel = "results/qc/multiqc_report.html"
        check(report_rel in outs, "multiqc declared report path changed: {}".format(outs))

        d = os.path.join(work, "ok")
        os.makedirs(d)
        log = os.path.join(d, "multiqc.log")
        rc, _, err = run_shell(cmd, d, {"STUB_MULTIQC_LOG": log}, stubdir)
        check(rc == 0, "multiqc success path failed: " + err)
        report = os.path.join(d, report_rel)
        check(os.path.isfile(report) and "<html" in read_text(report).lower(), "multiqc report missing/invalid")
        args = read_text(log)
        check("--no-data-dir" in args and "--outdir results/qc" in args and "--filename multiqc_report" in args,
              "multiqc flags changed: " + args)
        for parent in ("results/star/A-lane1", "results/qc/rseqc", "logs/rseqc/rseqc_junction_annotation"):
            check(parent in args, "multiqc scan dir missing {}: {}".format(parent, args))

        # failure clears stale report
        d = os.path.join(work, "fail")
        os.makedirs(os.path.join(d, "results", "qc"))
        stale = os.path.join(d, report_rel)
        open(stale, "w").write("<html>stale</html>")
        rc, _, _ = run_shell(cmd, d, {"STUB_MULTIQC_FAIL": "1"}, stubdir)
        check(rc != 0, "multiqc succeeded despite tool failure")
        check(not os.path.exists(stale), "multiqc left stale report on failure")

        for flag, label in (
            ("STUB_MULTIQC_NO_OUTPUT", "missing report"),
            ("STUB_MULTIQC_EMPTY", "empty report"),
            ("STUB_MULTIQC_BAD_HTML", "non-HTML report"),
        ):
            d = os.path.join(work, label.replace(" ", "-"))
            os.makedirs(d)
            rc, _, _ = run_shell(cmd, d, {flag: "1"}, stubdir)
            check(rc != 0, "multiqc accepted " + label)
            check(not os.path.exists(os.path.join(d, report_rel)),
                  "multiqc left report after " + label)
    finally:
        cleanup(work)


def main():
    dry = dry_run_json(samples="first:1")
    plan = plan_by_name(dry["plan"])
    stubdir = make_stubdir()
    try:
        run_python_checks(
            [
                ("RSeQC {} rules success/failure/zero-junction/PDF".format(len(RSEQC_RULES)),
                 lambda: check_rseqc(plan, stubdir)),
                ("MultiQC report validation and stale cleanup", lambda: check_multiqc(plan, stubdir)),
            ]
        )
    finally:
        cleanup(stubdir)


if __name__ == "__main__":
    main()
