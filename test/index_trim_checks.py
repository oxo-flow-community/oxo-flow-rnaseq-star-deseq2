#!/usr/bin/env python3
"""Executed boundary-stub checks for index/trim/alignment/SRA shell rules.

Uses the expanded commands produced by `oxo-flow dry-run --json --samples
first:1` (plus source-rendered shells for per-unit metadata branches) and
deterministic stub tools on PATH. No network, no conda environments, no
real aligners/bwa/samtools/fastp/STAR.
"""
import gzip
import json
import os
import sys
import tempfile

from testlib import (
    ROOT,
    CheckFailure,
    check,
    cleanup,
    dry_run_json,
    fail,
    parse_source_rules,
    plan_by_name,
    read_text,
    run_python_checks,
    run_shell,
    write_executable,
)

STUB_BWA = """#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BWA_LOG")
if log:
    open(log, "a").write("bwa " + " ".join(args) + "\\n")
if os.environ.get("STUB_BWA_FAIL") == "1":
    sys.exit(1)
prefix = None
for i, a in enumerate(args):
    if a == "-p" and i + 1 < len(args):
        prefix = args[i + 1]
if not prefix:
    sys.stderr.write("stub bwa: missing -p prefix\\n")
    sys.exit(2)
os.makedirs(os.path.dirname(os.path.abspath(prefix)), exist_ok=True)
for ext in ("amb", "ann", "bwt", "pac", "sa"):
    if os.environ.get("STUB_BWA_PARTIAL") == "1" and ext == "bwt":
        continue
    with open(prefix + "." + ext, "w") as fh:
        fh.write("index-" + ext + "\\n")
sys.exit(0)
"""

STUB_SAMTOOLS = """#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_SAMTOOLS_LOG")
if log:
    open(log, "a").write("samtools " + " ".join(args) + "\\n")
if not args or args[0] != "faidx":
    sys.exit(2)
if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
    sys.exit(1)
out = None
inp = None
i = 1
while i < len(args):
    if args[i] == "-o" and i + 1 < len(args):
        out = args[i + 1]
        i += 2
        continue
    inp = args[i]
    i += 1
if not out:
    out = inp + ".fai"
os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
if os.environ.get("STUB_SAMTOOLS_BAD") == "1":
    open(out, "w").write("bad\\n")
    sys.exit(0)
open(out, "w").write("chrA\\t500\\t6\\t60\\t61\\nchrB\\t120\\t520\\t60\\t61\\n")
sys.exit(0)
"""

STUB_FASTP = """#!/usr/bin/env python3
import gzip, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_FASTP_LOG")
if log:
    open(log, "a").write("fastp " + " ".join(args) + "\\n")
if os.environ.get("STUB_FASTP_FAIL") == "1":
    sys.exit(1)
flags = {}
i = 0
while i < len(args):
    if args[i].startswith("--") and i + 1 < len(args) and not args[i + 1].startswith("--"):
        flags[args[i]] = args[i + 1]
        i += 2
    else:
        i += 1

def mkparent(path):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)

# Primary trimmed reads are written as real gzip streams.
for key in ("--out1", "--out2"):
    path = flags.get(key)
    if not path:
        continue
    mkparent(path)
    if os.environ.get("STUB_FASTP_BAD_GZ") == "1" and key == os.environ.get("STUB_FASTP_BAD_GZ_KEY", "--out1"):
        open(path, "wb").write(b"not-a-gzip-stream")
        continue
    if os.environ.get("STUB_FASTP_PRIMARY_EMPTY") == "1" and key == "--out1":
        open(path, "wb").close()
        continue
    with gzip.open(path, "wb") as fh:
        fh.write(("@SEQ\\nACGT\\n+\\nIIII\\n").encode())

# Real fastp 1.0.1 Writer::init opens --unpaired1/--unpaired2/--failed_out
# with fopen("wb") even when there are no such reads, leaving 0-byte files.
optional = [k for k in ("--unpaired1", "--unpaired2", "--failed_out") if k in flags]
for idx, key in enumerate(optional):
    path = flags[key]
    mkparent(path)
    if os.environ.get("STUB_FASTP_MISSING_OPTIONAL") == "1":
        continue
    if os.environ.get("STUB_FASTP_OPTIONAL_VALID") == "1":
        with gzip.open(path, "wb") as fh:
            fh.write(("@OPT\\nACGT\\n+\\nIIII\\n").encode())
        continue
    if os.environ.get("STUB_FASTP_OPTIONAL_BAD_GZ") == "1" and idx == 0:
        open(path, "wb").write(b"not-a-gzip-optional-stream")
        continue
    open(path, "wb").close()

for key in ("--json", "--html"):
    path = flags.get(key)
    if not path:
        continue
    mkparent(path)
    if os.environ.get("STUB_FASTP_EMPTY_REPORT") == "1" and key == "--html":
        open(path, "w").close()
    else:
        open(path, "w").write("{\\"ok\\": true}" if key == "--json" else "<html>fastp</html>")
sys.exit(0)
"""

STUB_STAR = """#!/usr/bin/env python3
import gzip, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_STAR_LOG")
if log:
    open(log, "a").write("STAR " + " ".join(args) + "\\n")
prefix = None
genome_dir = None
mode = None
reads = []
i = 0
while i < len(args):
    a = args[i]
    if a == "--outFileNamePrefix" and i + 1 < len(args):
        prefix = args[i + 1]; i += 2; continue
    if a == "--genomeDir" and i + 1 < len(args):
        genome_dir = args[i + 1]; i += 2; continue
    if a == "--runMode" and i + 1 < len(args):
        mode = args[i + 1]; i += 2; continue
    if a == "--readFilesIn":
        j = i + 1
        while j < len(args) and not args[j].startswith("--"):
            reads.append(args[j])
            j += 1
        i = j
        continue
    i += 1
if mode == "genomeGenerate":
    if genome_dir:
        os.makedirs(genome_dir, exist_ok=True)
        open(os.path.join(genome_dir, "SA"), "w").write("partial\\n")
    if os.environ.get("STUB_STAR_GENOME_FAIL") == "1":
        sys.exit(1)
    if os.environ.get("STUB_STAR_GENOME_NOSENTINEL") == "1":
        sys.exit(0)
    open(os.path.join(genome_dir, "genomeParameters.txt"), "w").write(
        "genomeParameters version 2.7.11b\\ngenomeSAindexNbases\\t14\\n"
    )
    if os.environ.get("STUB_STAR_GENOME_PARTIAL") == "1":
        sys.exit(0)
    open(os.path.join(genome_dir, "SA"), "w").write("indexed\\n")
    open(os.path.join(genome_dir, "Genome"), "w").write("genome\\n")
    open(os.path.join(genome_dir, "SAindex"), "w").write("saindex\\n")
    open(os.path.join(genome_dir, "chrNameLength.txt"), "w").write("chrA\\t320000\\t0\\n")
    open(os.path.join(genome_dir, "sjdbInfo.txt"), "w").write("sjdb\\n")
    sys.exit(0)
if os.environ.get("STUB_STAR_NO_READS") != "1" and len(reads) not in (1, 2):
    sys.stderr.write("stub STAR: expected 1 or 2 read files, got %r\\n" % reads)
    sys.exit(3)
if prefix:
    os.makedirs(prefix, exist_ok=True)
    if os.environ.get("STUB_STAR_BAD_RPG") == "1":
        open(os.path.join(prefix, "ReadsPerGene.out.tab"), "w").write("gene\\t0\\n")
    else:
        open(os.path.join(prefix, "ReadsPerGene.out.tab"), "w").write(
            "N_unmapped\\t1\\t1\\t1\\nN_multimapping\\t0\\t0\\t0\\n"
            "N_noFeature\\t0\\t0\\t0\\nN_ambiguous\\t0\\t0\\t0\\n"
            "g1\\t10\\t20\\t30\\n"
        )
    open(os.path.join(prefix, "Log.out"), "w").write("star log\\n")
    open(os.path.join(prefix, "Log.final.out"), "w").write(
        "Started job on | t\\nUniquely mapped reads % | 50.00\\n"
    )
    open(os.path.join(prefix, "SJ.out.tab"), "w").write("")
if os.environ.get("STUB_STAR_FAIL") == "1":
    sys.stdout.buffer.write(b"partial-bam-bytes")
    sys.exit(1)
if prefix:
    payload = os.environ.get("STUB_BAM_PAYLOAD")
    if payload and os.path.exists(payload):
        data = open(payload, "rb").read()
    else:
        data = gzip.compress(b"fake-bam\\n")
    open(os.path.join(prefix, "Aligned.sortedByCoord.out.bam"), "wb").write(data)
sys.exit(0)
"""

STUB_FASTERQ = """#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_FASTERQ_LOG")
if log:
    open(log, "a").write("fasterq-dump " + " ".join(args) + "\\n")
out = None
acc = None
for i, a in enumerate(args):
    if a == "--outdir" and i + 1 < len(args):
        out = args[i + 1]
    if not a.startswith("-") and i > 0 and args[i - 1] == "--outdir":
        pass
if "-x" in args:
    acc = args[-1]
if os.environ.get("STUB_FASTERQ_FAIL") == "1":
    sys.exit(1)
if out is None or acc is None:
    sys.exit(2)
os.makedirs(out, exist_ok=True)
r1 = b"@SRR123.1 1/1\\nACGTACGT\\n+\\nJJJJJJJJ\\n"
r2 = b"@SRR123.1 1/2\\nTGCATGCA\\n+\\nJJJJJJJJ\\n"
if os.environ.get("STUB_FASTERQ_BAD_R1") == "1":
    r1 = b"not-fastq\\n"
if os.environ.get("STUB_FASTERQ_BAD_R2") == "1":
    r2 = b"not-fastq\\n"
open(os.path.join(out, acc + "_1.fastq"), "wb").write(r1)
open(os.path.join(out, acc + "_2.fastq"), "wb").write(r2)
sys.exit(0)
"""


def make_stubdir():
    d = tempfile.mkdtemp(prefix="oxo-index-stubs-")
    for name, body in (
        ("bwa", STUB_BWA),
        ("samtools", STUB_SAMTOOLS),
        ("fastp", STUB_FASTP),
        ("STAR", STUB_STAR),
        ("fasterq-dump", STUB_FASTERQ),
        ("sleep", "#!/bin/sh\nexit 0\n"),
    ):
        write_executable(os.path.join(d, name), body)
    return d


def plan_commands():
    dry = dry_run_json(samples="first:1")
    return plan_by_name(dry["plan"])


def find_cmd(plan, prefix):
    for name in sorted(plan):
        if name == prefix or name.startswith(prefix + "_"):
            return name, plan[name]["command"]
    fail("no plan rule found for prefix " + prefix)


def check_bwa_faidx(plan, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-bwa-")
    try:
        def prep_genome(d):
            os.makedirs(os.path.join(d, "resources"), exist_ok=True)
            with open(os.path.join(d, "resources", "genome.fasta"), "w") as fh:
                fh.write(">chrA\nACGT\n")

        # bwa success
        d = os.path.join(work, "bwa-ok")
        os.makedirs(d)
        prep_genome(d)
        name, cmd = find_cmd(plan, "bwa_index")
        log = os.path.join(d, "bwa.log")
        rc, _, err = run_shell(cmd, d, {"STUB_BWA_LOG": log}, stubdir)
        check(rc == 0, "bwa_index success path failed: " + err)
        for ext in ("amb", "ann", "bwt", "pac", "sa"):
            p = os.path.join(d, "resources", "genome.fasta." + ext)
            check(os.path.isfile(p) and os.path.getsize(p) > 0, "bwa output missing: " + p)
        check("-b 10M" in read_text(log), "bwa block size not clamped to 10M: " + read_text(log))
        assert_no_scratch(d, "bwa_index success")

        # bwa failure: no outputs, scratch cleaned
        d = os.path.join(work, "bwa-fail")
        os.makedirs(d)
        prep_genome(d)
        rc, _, _ = run_shell(cmd, d, {"STUB_BWA_FAIL": "1"}, stubdir)
        check(rc != 0, "bwa_index succeeded despite bwa failure")
        for ext in ("amb", "ann", "bwt", "pac", "sa"):
            check(
                not os.path.exists(os.path.join(d, "resources", "genome.fasta." + ext)),
                "bwa_index left output on failure",
            )
        assert_no_scratch(d, "bwa_index failure")

        # bwa partial output: fail closed
        d = os.path.join(work, "bwa-partial")
        os.makedirs(d)
        prep_genome(d)
        rc, _, _ = run_shell(cmd, d, {"STUB_BWA_PARTIAL": "1"}, stubdir)
        check(rc != 0, "bwa_index accepted partial index outputs")
        for ext in ("amb", "ann", "bwt", "pac", "sa"):
            check(
                not os.path.exists(os.path.join(d, "resources", "genome.fasta." + ext)),
                "bwa_index installed partial output",
            )

        # faidx success
        name, cmd = find_cmd(plan, "genome_faidx")
        d = os.path.join(work, "faidx-ok")
        os.makedirs(d)
        log = os.path.join(d, "samtools.log")
        rc, _, err = run_shell(cmd, d, {"STUB_SAMTOOLS_LOG": log}, stubdir)
        check(rc == 0, "genome_faidx success path failed: " + err)
        fai = os.path.join(d, "resources", "genome.fasta.fai")
        check(os.path.isfile(fai) and "chrA\t500\t6\t60\t61" in read_text(fai), "FAI content missing")
        check("faidx -o" in read_text(log), "samtools faidx did not use staged -o: " + read_text(log))
        check(not any(n.endswith(".tmp") for n in os.listdir(os.path.join(d, "resources"))),
              "faidx left temp file after success")

        # faidx failure clears stale output
        d = os.path.join(work, "faidx-fail")
        os.makedirs(os.path.join(d, "resources"))
        stale = os.path.join(d, "resources", "genome.fasta.fai")
        open(stale, "w").write("stale\n")
        rc, _, _ = run_shell(cmd, d, {"STUB_SAMTOOLS_FAIL": "1"}, stubdir)
        check(rc != 0, "genome_faidx succeeded despite samtools failure")
        check(not os.path.exists(stale), "genome_faidx left stale output on failure")

        # faidx malformed output fails closed
        d = os.path.join(work, "faidx-bad")
        os.makedirs(d)
        rc, _, _ = run_shell(cmd, d, {"STUB_SAMTOOLS_BAD": "1"}, stubdir)
        check(rc != 0, "genome_faidx accepted malformed FAI")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta.fai")),
            "genome_faidx installed malformed FAI",
        )
    finally:
        cleanup(work)


def assert_no_scratch(d, label):
    w = os.path.join(d, "work")
    if os.path.isdir(w):
        left = [n for n in os.listdir(w) if n.startswith("bwa_index.")]
        check(not left, "{}: scratch left {}".format(label, left))


def render_fastp_shell(src_rules, rule, sample, meta_adapters, meta_extra, replace_meta=True):
    block = src_rules[rule]["shell"]
    outputs = (
        [
            "results/trimmed/%s/%s_R1.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s_R2.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s.unpaired.R1.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s.unpaired.R2.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s_paired.failed.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s.html" % (sample, sample),
            "results/trimmed/%s/%s.json" % (sample, sample),
        ]
        if rule == "fastp_pe"
        else [
            "results/trimmed/%s/%s_single.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s_single.failed.fastq.gz" % (sample, sample),
            "results/trimmed/%s/%s_single.html" % (sample, sample),
            "results/trimmed/%s/%s_single.json" % (sample, sample),
        ]
    )
    inputs = (
        [
            "test/fixtures/raw/%s_R1.fastq.gz" % sample,
            "test/fixtures/raw/%s_R2.fastq.gz" % sample,
        ]
        if rule == "fastp_pe"
        else ["test/fixtures/raw/%s_R1.fastq.gz" % sample]
    )
    repl = {
        "{config.fastp_adapters}": "--detect_adapter_for_pe",
        "{config.fastp_adapters_se}": "",
        "{config.fastp_extra}": "--trim_poly_x --poly_x_min_len 7 --trim_poly_g --poly_g_min_len 7",
        "{threads}": "4",
        "{sample}": sample,
    }
    for i, p in enumerate(inputs):
        repl["{input[%d]}" % i] = p
    for i, p in enumerate(outputs):
        repl["{output[%d]}" % i] = p
    for k, v in repl.items():
        block = block.replace(k, v)
    if replace_meta:
        block = block.replace("{meta.fastp_adapters}", meta_adapters)
        block = block.replace("{meta.fastp_extra}", meta_extra)
    return block


def check_fastp(plan, src_rules, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-fastp-")
    try:
        for rule in ("fastp_pe", "fastp_se"):
            name, cmd = find_cmd(plan, rule)
            d = os.path.join(work, rule + "-ok")
            os.makedirs(d)
            log = os.path.join(d, "fastp.log")
            rc, _, err = run_shell(cmd, d, {"STUB_FASTP_LOG": log}, stubdir)
            check(rc == 0, "{} success path failed: {}".format(rule, err))
            outs = plan[name]["outputs_expanded"]
            # Primary trimmed reads + reports are non-empty; optional
            # unpaired/failed outputs are 0-byte when unused (real fastp 1.0.1).
            if rule == "fastp_pe":
                primary = outs[:2]
                optional = outs[2:5]
                reports = outs[5:7]
            else:
                primary = outs[:1]
                optional = outs[1:2]
                reports = outs[2:4]
            for out in primary:
                p = os.path.join(d, out)
                check(os.path.isfile(p) and os.path.getsize(p) > 0, "{} missing primary output {}".format(rule, out))
                with gzip.open(p, "rb") as fh:
                    check(fh.read().startswith(b"@"), "{} primary {} not gzip FASTQ".format(rule, out))
            for out in optional:
                p = os.path.join(d, out)
                check(os.path.isfile(p), "{} optional output missing {}".format(rule, out))
                check(os.path.getsize(p) == 0,
                      "{} stub should model fastp 0-byte optional output: {} (size {})".format(
                          rule, out, os.path.getsize(p)))
            for out in reports:
                p = os.path.join(d, out)
                check(os.path.isfile(p) and os.path.getsize(p) > 0, "{} missing report {}".format(rule, out))
            args = read_text(log)
            if rule == "fastp_pe":
                check("--detect_adapter_for_pe" in args, "fastp_pe global adapters missing")
            check("--trim_poly_x" in args, "{} global extra args missing".format(rule))

            # Optional outputs that are non-empty must still be valid gzip.
            d = os.path.join(work, rule + "-opt-valid")
            os.makedirs(d)
            rc, _, err = run_shell(cmd, d, {"STUB_FASTP_OPTIONAL_VALID": "1"}, stubdir)
            check(rc == 0, "{} rejected non-empty valid-gzip optional outputs: {}".format(rule, err))
            for out in optional:
                p = os.path.join(d, out)
                with gzip.open(p, "rb") as fh:
                    check(fh.read().startswith(b"@"), "{} optional valid gzip check failed".format(rule))

            # 0-byte primary trimmed output fails closed.
            d = os.path.join(work, rule + "-primary-empty")
            os.makedirs(d)
            rc, _, _ = run_shell(cmd, d, {"STUB_FASTP_PRIMARY_EMPTY": "1"}, stubdir)
            check(rc != 0, "{} accepted 0-byte primary trimmed output".format(rule))
            for out in outs:
                check(not os.path.exists(os.path.join(d, out)),
                      "{} left output after empty primary".format(rule))

            # Corrupt optional non-empty output fails closed.
            d = os.path.join(work, rule + "-opt-bad")
            os.makedirs(d)
            rc, _, _ = run_shell(cmd, d, {"STUB_FASTP_OPTIONAL_BAD_GZ": "1"}, stubdir)
            check(rc != 0, "{} accepted non-empty corrupt optional output".format(rule))
            for out in outs:
                check(not os.path.exists(os.path.join(d, out)),
                      "{} left output after corrupt optional".format(rule))

            # Missing optional output fails closed (declared output contract).
            d = os.path.join(work, rule + "-opt-missing")
            os.makedirs(d)
            rc, _, _ = run_shell(cmd, d, {"STUB_FASTP_MISSING_OPTIONAL": "1"}, stubdir)
            check(rc != 0, "{} accepted missing optional output".format(rule))
            for out in outs:
                check(not os.path.exists(os.path.join(d, out)),
                      "{} left output after missing optional".format(rule))

            # failure: outputs (including stale) removed
            d = os.path.join(work, rule + "-fail")
            os.makedirs(d)
            for out in outs:
                p = os.path.join(d, out)
                os.makedirs(os.path.dirname(p), exist_ok=True)
                open(p, "w").write("stale\n")
            rc, _, _ = run_shell(cmd, d, {"STUB_FASTP_FAIL": "1"}, stubdir)
            check(rc != 0, "{} succeeded despite fastp failure".format(rule))
            for out in outs:
                check(not os.path.exists(os.path.join(d, out)),
                      "{} left output/stale {} after failure".format(rule, out))

            # corrupt primary gzip output fails closed (both R1 and R2 for PE)
            bad_keys = ["--out1", "--out2"] if rule == "fastp_pe" else ["--out1"]
            for bad_key in bad_keys:
                d = os.path.join(work, rule + "-badgz-" + bad_key.strip("-"))
                os.makedirs(d)
                rc, _, _ = run_shell(
                    cmd, d,
                    {"STUB_FASTP_BAD_GZ": "1", "STUB_FASTP_BAD_GZ_KEY": bad_key},
                    stubdir,
                )
                check(rc != 0, "{} accepted corrupt primary gzip {} output".format(rule, bad_key))
                for out in outs:
                    check(not os.path.exists(os.path.join(d, out)),
                          "{} left output after corrupt gzip {}".format(rule, bad_key))

            # empty report fails closed
            d = os.path.join(work, rule + "-emptyreport")
            os.makedirs(d)
            rc, _, _ = run_shell(cmd, d, {"STUB_FASTP_EMPTY_REPORT": "1"}, stubdir)
            check(rc != 0, "{} accepted empty report".format(rule))
            for out in outs:
                check(not os.path.exists(os.path.join(d, out)),
                      "{} left output after empty report".format(rule, out))

        # Per-unit metadata branches (source shell rendered with metadata values).
        sample = "A-lane1"
        # non-empty metadata values override globals
        sh = render_fastp_shell(
            src_rules, "fastp_pe", sample,
            "--adapter_sequence=CUSTOM_ADAPTER", "--custom_extra_flag",
        )
        d = os.path.join(work, "meta-custom")
        os.makedirs(d)
        log = os.path.join(d, "fastp.log")
        rc, _, err = run_shell(sh, d, {"STUB_FASTP_LOG": log}, stubdir)
        check(rc == 0, "fastp metadata override branch failed: " + err)
        args = read_text(log)
        check("--adapter_sequence=CUSTOM_ADAPTER" in args, "per-unit adapters not used: " + args)
        check("--custom_extra_flag" in args, "per-unit extra not used: " + args)
        check("--detect_adapter_for_pe" not in args, "global adapter leaked into per-unit override")

        # empty metadata cells fall back to global defaults
        sh = render_fastp_shell(src_rules, "fastp_pe", sample, "", "")
        d = os.path.join(work, "meta-empty")
        os.makedirs(d)
        log = os.path.join(d, "fastp.log")
        rc, _, err = run_shell(sh, d, {"STUB_FASTP_LOG": log}, stubdir)
        check(rc == 0, "fastp empty-metadata fallback failed: " + err)
        args = read_text(log)
        check("--detect_adapter_for_pe" in args, "global adapter fallback missing")
        check("--trim_poly_x" in args, "global extra fallback missing")

        # legacy engine leaves the {meta.*} placeholder literal -> fallback
        sh = render_fastp_shell(
            src_rules, "fastp_pe", sample, "", "", replace_meta=False
        )
        d = os.path.join(work, "meta-literal")
        os.makedirs(d)
        log = os.path.join(d, "fastp.log")
        rc, _, err = run_shell(sh, d, {"STUB_FASTP_LOG": log}, stubdir)
        check(rc == 0, "fastp literal-placeholder fallback failed: " + err)
        args = read_text(log)
        check("--detect_adapter_for_pe" in args, "literal placeholder branch did not fall back")
        check("{meta." not in args, "literal {meta.*} placeholder reached fastp command")

        # single-end fallback uses fastp_adapters_se (empty default)
        sh = render_fastp_shell(src_rules, "fastp_se", sample, "", "")
        d = os.path.join(work, "meta-se")
        os.makedirs(d)
        log = os.path.join(d, "fastp.log")
        rc, _, err = run_shell(sh, d, {"STUB_FASTP_LOG": log}, stubdir)
        check(rc == 0, "fastp_se fallback failed: " + err)
        args = read_text(log)
        check("--detect_adapter_for_pe" not in args, "fastp_se used paired-end adapter default")
        check("--trim_poly_x" in args, "fastp_se global extra missing")

        # Mutation: revert fastp_pe to requiring non-empty gzip for all five
        # data outputs; the real-fastp 0-byte optional default must make it fail.
        src = src_rules["fastp_pe"]["shell"]
        start = src.index("# Primary trimmed reads")
        end = src.index('for f in "{output[5]}" "{output[6]}"; do', start)
        old_loop = (
            'for f in "{output[0]}" "{output[1]}" "{output[2]}" "{output[3]}" "{output[4]}"; do\n'
            '    if [ ! -s "$f" ] || ! gzip -t "$f" 2>/dev/null; then\n'
            '        rm -f "{output[0]}" "{output[1]}" "{output[2]}" "{output[3]}" "{output[4]}" "{output[5]}" "{output[6]}"\n'
            '        echo "ERROR: fastp output missing or not valid gzip for {sample}: $f" >&2\n'
            '        exit 1\n'
            '    fi\n'
            'done\n'
        )
        mut_shell = render_fastp_shell(
            {"fastp_pe": {"shell": src[:start] + old_loop + src[end:]}},
            "fastp_pe", sample, "", "",
        )
        fixed_shell = render_fastp_shell(src_rules, "fastp_pe", sample, "", "")
        d = os.path.join(work, "mutation-optional-nonempty")
        os.makedirs(d)
        rc_fixed, _, err_fixed = run_shell(fixed_shell, d, {}, stubdir)
        check(rc_fixed == 0, "fixed fastp_pe rejected real 0-byte optional stub outputs: " + err_fixed)
        d = os.path.join(work, "mutation-optional-nonempty-mut")
        os.makedirs(d)
        rc_mut, _, _ = run_shell(mut_shell, d, {}, stubdir)
        check(rc_mut != 0, "mutation requiring non-empty optional outputs was not caught")
    finally:
        cleanup(work)


def check_star_variants(plan, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-star-")
    try:
        payload = os.path.join(work, "bam.gz")
        with gzip.open(payload, "wb") as fh:
            fh.write(b"fake-bam-payload\n")
        variants = {
            "star_align": 2,
            "star_align_raw": 2,
            "star_align_se": 1,
            "star_align_se_raw": 1,
        }
        for prefix, nreads in variants.items():
            name, cmd = find_cmd(plan, prefix)
            d = os.path.join(work, prefix + "-ok")
            os.makedirs(d)
            log = os.path.join(d, "star.log")
            rc, _, err = run_shell(
                cmd, d, {"STUB_BAM_PAYLOAD": payload, "STUB_STAR_LOG": log}, stubdir
            )
            check(rc == 0, "{} success path failed: {}".format(prefix, err))
            outs = plan[name]["outputs_expanded"]
            for out in outs:
                p = os.path.join(d, out)
                if out.endswith("SJ.out.tab"):
                    check(os.path.isfile(p), "{} missing {}".format(prefix, out))
                else:
                    check(os.path.isfile(p) and os.path.getsize(p) > 0, "{} missing {}".format(prefix, out))
            first_line = read_text(os.path.join(d, outs[1])).splitlines()[0]
            check(first_line.startswith("N_unmapped"), "{} ReadsPerGene header missing".format(prefix))
            star_args = read_text(log)
            # crude readFilesIn argument count: files between --readFilesIn and --readFilesCommand
            seg = star_args.split("--readFilesIn", 1)[1].split("--readFilesCommand", 1)[0].split()
            check(len(seg) == nreads, "{} expected {} read files, got {}: {}".format(prefix, nreads, len(seg), seg))
            left = [n for n in (os.listdir(os.path.join(d, "work")) if os.path.isdir(os.path.join(d, "work")) else []) if n.startswith("star_align")]
            check(not left, "{} left scratch {}".format(prefix, left))

            # failure: stale outputs removed, scratch cleaned
            d = os.path.join(work, prefix + "-fail")
            os.makedirs(d)
            outdir = os.path.join(d, "results", "star", "A-lane1")
            os.makedirs(outdir)
            open(os.path.join(outdir, "Log.final.out"), "w").write("stale\n")
            rc, _, _ = run_shell(cmd, d, {"STUB_STAR_FAIL": "1"}, stubdir)
            check(rc != 0, "{} succeeded despite STAR failure".format(prefix))
            for out in outs:
                check(not os.path.exists(os.path.join(d, out)),
                      "{} left output {} after failure".format(prefix, out))
            left = [n for n in (os.listdir(os.path.join(d, "work")) if os.path.isdir(os.path.join(d, "work")) else []) if n.startswith("star_align")]
            check(not left, "{} left scratch after failure".format(prefix))

        # Bad ReadsPerGene header (not N_unmapped) fails closed.
        name, cmd = find_cmd(plan, "star_align")
        d = os.path.join(work, "bad-rpg")
        os.makedirs(d)
        rc, _, _ = run_shell(cmd, d, {"STUB_STAR_BAD_RPG": "1"}, stubdir)
        check(rc != 0, "star_align accepted ReadsPerGene without N_unmapped header")
        outs = plan[name]["outputs_expanded"]
        for out in outs:
            check(not os.path.exists(os.path.join(d, out)),
                  "star_align left output {} after bad ReadsPerGene".format(out))
    finally:
        cleanup(work)


def render_get_sra_shell(src_rules):
    shell = src_rules["get_sra"]["shell"]
    repl = {
        "{config.raw_dir}": "raw",
        "{threads}": "1",
        "{meta.sra}": "SRR123",
        "{sample}": "S-lane1",
        "{output[0]}": "raw/S-lane1_R1.fastq.gz",
        "{output[1]}": "raw/S-lane1_R2.fastq.gz",
    }
    for k, v in repl.items():
        shell = shell.replace(k, v)
    check("{meta." not in shell and "{config." not in shell, "get_sra placeholders left")
    return shell


def check_get_sra(src_rules, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-sra2-")
    try:
        sh = render_get_sra_shell(src_rules)
        for bad in ("R1", "R2"):
            d = os.path.join(work, "bad-" + bad)
            os.makedirs(d)
            rc, _, _ = run_shell(
                sh, d, {"STUB_FASTERQ_BAD_" + bad: "1"}, stubdir
            )
            check(rc != 0, "get_sra accepted bad FASTQ header in " + bad)
            for mate in ("R1", "R2"):
                check(
                    not os.path.exists(os.path.join(d, "raw", "S-lane1_%s.fastq.gz" % mate)),
                    "get_sra left output after bad " + bad,
                )
        # stale outputs cleared on fasterq failure
        d = os.path.join(work, "stale-fail")
        os.makedirs(os.path.join(d, "raw"))
        for mate in ("R1", "R2"):
            open(os.path.join(d, "raw", "S-lane1_%s.fastq.gz" % mate), "w").write("stale")
        rc, _, _ = run_shell(sh, d, {"STUB_FASTERQ_FAIL": "1"}, stubdir)
        check(rc != 0, "get_sra succeeded despite fasterq failure")
        for mate in ("R1", "R2"):
            check(
                not os.path.exists(os.path.join(d, "raw", "S-lane1_%s.fastq.gz" % mate)),
                "get_sra kept stale output after failure",
            )
    finally:
        cleanup(work)


def main():
    src_rules, _ = parse_source_rules()
    plan = plan_commands()
    stubdir = make_stubdir()
    try:
        run_python_checks(
            [
                ("bwa_index + genome_faidx staged/fail-closed", lambda: check_bwa_faidx(plan, stubdir)),
                ("fastp_pe/fastp_se branches + metadata fallback", lambda: check_fastp(plan, src_rules, stubdir)),
                ("star_align 4 variants success/fail-closed", lambda: check_star_variants(plan, stubdir)),
                ("get_sra header validation + failure cleanup", lambda: check_get_sra(src_rules, stubdir)),
            ]
        )
    finally:
        cleanup(stubdir)


if __name__ == "__main__":
    main()
